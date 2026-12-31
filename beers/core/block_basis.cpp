// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  C1.f, block bases (see block_basis.h).
// -----------------------------------------------------------------------------

#include <beers/core/block_basis.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <memory>
#include <numeric>

#include <beers/core/basis_enclosure.h>
#include <beers/data/aux_lp.h>
#include <beers/data/model_ops.h>
#include <beers/lp/ExactSign.h>
#include <beers/lp_data/Highs.h>
#include <beers/lp_iface/BeersObjectLp.h>

namespace beers
{
  namespace core
  {
    namespace
    {
      // The dual simplex from the slack basis makes a row or a bound tight
      // per iteration.  Where one basis is optimal in the whole box, it gets
      // there with about one iteration per row; an LP that takes more than
      // this many has revised its choices, and the block is refused.  The
      // constant part is for bounds in blocks with few rows.
      constexpr long kIterationsPerRow = 2;
      constexpr long kFreeIterations   = 50;
      // Work units (about one visited entry each) per tick of the LP's own
      // work and per iteration and row or column of the block.
      constexpr double kWorkPerTick = 4.0;
      constexpr double kWorkPerIteration = 0.5;
      // The set-up of an LP on the solver object (about 45 microseconds).
      constexpr long kWorkPerSolve = 40000;
      // A multiplier counts as positive only if it stays positive when the
      // stationarity row of every variable is off by kResidual, the default
      // mip_feasibility_tolerance, and by the rounding of its numbers
      // (kRounding times their size).  The KKT model accepts such a point: a
      // smaller multiplier is a tie to it, and possibly one of the decimal
      // data that the stored doubles break.
      constexpr double kResidual = 1e-6;
      constexpr double kRounding = 0x1.0p-50;

      class BlockSearch
      {
        using Side = BlockBasis::Side;
        using Status = LpBasisStatus;
        using Sparse = BasisEnclosure::Sparse;

      public:
        explicit BlockSearch(const BlockBasisInput& in)
            : in_(in), inf_(::beers::util::hgs_infinity()),
              n_((int) in.lb.size()), m_((int) in.rows.size()),
              local_(n_, -1), x_(n_, 0.0), coef_(n_), used_(n_, 0)
        {
          out_.row.assign(m_, Side::kNone);
          out_.col.assign(n_, Side::kNone);
          out_.lambda_ub.assign(m_, 0.0);
          out_.row_status.assign(m_, 0);
          out_.col_status.assign(n_, 0);
        }

        BlockBasis run()
        {
          if (!lp::ExactSum::exactArithmetic()) return std::move(out_);
          find_blocks();
          for (const Block& b : blocks_)
            count(exhausted() || std::chrono::steady_clock::now() >= in_.deadline
                    ? Verdict::kOutOfWork : solve_block(b));
          return std::move(out_);
        }

      private:
        struct Block { std::vector<int> rows, cols; long size = 0; };
        enum class Verdict { kCertified, kNoRestriction, kNotAffine, kUnproven,
                             kNoBasis, kOutOfWork };

        bool open(int c) const { return c >= in_.n_leader && !in_.constant[c]; }
        bool finite(double b) const { return std::fabs(b) < inf_; }
        bool exhausted() const { return out_.work > in_.work_limit; }

        void count(Verdict v)
        {
          switch (v)
            {
            case Verdict::kCertified:     break;
            case Verdict::kNoRestriction: ++out_.n_no_restriction; break;
            case Verdict::kNotAffine:     ++out_.n_not_affine; break;
            case Verdict::kUnproven:      ++out_.n_unproven; break;
            case Verdict::kNoBasis:       ++out_.n_no_basis; break;
            case Verdict::kOutOfWork:     ++out_.n_out_of_work; break;
            }
        }

        // ---- blocks: rows and open follower variables ----------------------
        // By ascending size, so that the work limit stops the largest ones.
        void find_blocks()
        {
          std::vector<int> parent(n_);
          std::iota(parent.begin(), parent.end(), 0);
          auto root = [&](int c) {
            while (parent[c] != c) c = parent[c] = parent[parent[c]];
            return c;
          };
          std::vector<int> first(m_, -1);
          // Given by an equation without another open variable.
          std::vector<char> given(n_, 0);
          for (int r = 0; r < m_; ++r)
            {
              const LLRow& row = in_.rows[r];
              int n_open = 0;
              for (std::size_t p = 0; p < row.idx.size(); ++p)
                {
                  if (!open(row.idx[p]) || row.val[p] == 0.0) continue;
                  ++n_open;
                  const int c = root(row.idx[p]);
                  if (first[r] < 0) first[r] = row.idx[p];
                  parent[c] = root(first[r]);
                }
              if (row.eq && n_open == 1) given[first[r]] = 1;
              out_.work += (long) row.idx.size();
            }
          // Without a cost that the follower can still change, every feasible
          // y of the block is optimal.
          std::vector<char> costed(n_, 0);
          for (int j = in_.n_leader; j < n_; ++j)
            if (open(j) && !given[j] && std::fabs(in_.dl[j]) > in_.obj_eps)
              costed[root(j)] = 1;
          std::vector<int> id(n_, -1);
          for (int r = 0; r < m_; ++r)
            {
              if (first[r] < 0) continue;
              const int c = root(first[r]);
              if (!costed[c]) continue;
              if (id[c] < 0)
                {
                  id[c] = (int) blocks_.size();
                  blocks_.emplace_back();
                }
              Block& b = blocks_[id[c]];
              b.rows.push_back(r);
              b.size += (long) in_.rows[r].idx.size();
            }
          for (int j = in_.n_leader; j < n_; ++j)
            if (open(j) && id[root(j)] >= 0)
              blocks_[id[root(j)]].cols.push_back(j);
          std::stable_sort(blocks_.begin(), blocks_.end(),
                           [](const Block& a, const Block& b)
                           { return a.size < b.size; });
          out_.n_blocks = (int) blocks_.size();
        }

        // ---- the proposal: an optimal basis at one leader point -------------
        // An inner point of the box: where some dual is optimal at every
        // leader point, any optimal dual at an inner point is.  Close to the
        // lower bounds, by a step that the widest row shares out among its
        // leader columns: a follower is mostly feasible where the leader does
        // little, and at the middle of the box it often is not.
        void choose_point(const Block& b)
        {
          int most = 1;
          for (int r : b.rows)
            {
              int n = 0;
              for (int c : in_.rows[r].idx) n += c < in_.n_leader;
              most = std::max(most, n);
            }
          for (int r : b.rows)
            for (int c : in_.rows[r].idx)
              if (c < in_.n_leader)
                {
                  const double lo = in_.lb[c], hi = in_.ub[c];
                  const double width = finite(lo) && finite(hi) ? hi - lo : 1.0;
                  const double step = (0.25 + 0.5 * draw(c)) * width / most;
                  x_[c] = finite(lo) ? lo + step : finite(hi) ? hi - step : step;
                }
        }

        // A fixed pseudo-random number in [0, 1) per column, against ties.
        static double draw(int c)
        {
          std::uint64_t h = (std::uint64_t(c) + 1) * 0x9E3779B97F4A7C15ull;
          h = (h ^ (h >> 30)) * 0xBF58476D1CE4E5B9ull;
          h = (h ^ (h >> 27)) * 0x94D049BB133111EBull;
          h ^= h >> 31;
          return double(h >> 11) * 0x1.0p-53;
        }

        bool load(const Block& b)
        {
          HighsLp lp;
          lp.num_col_ = (HighsInt) b.cols.size();
          lp.num_row_ = (HighsInt) b.rows.size();
          for (int j : b.cols)
            {
              lp.col_cost_.push_back(-in_.dl[j]);
              lp.col_lower_.push_back(finite(in_.lb[j]) ? in_.lb[j] : -kHighsInf);
              lp.col_upper_.push_back(finite(in_.ub[j]) ? in_.ub[j] : kHighsInf);
            }
          lp.a_matrix_.format_ = MatrixFormat::kRowwise;
          lp.a_matrix_.start_.assign(1, 0);
          for (std::size_t i = 0; i < b.rows.size(); ++i)
            {
              const LLRow& row = in_.rows[b.rows[i]];
              double rhs = row.rhs;
              for (std::size_t p = 0; p < row.idx.size(); ++p)
                if (!open(row.idx[p]))
                  {
                    const int c = row.idx[p];
                    rhs -= row.val[p] * (c < in_.n_leader ? x_[c] : in_.lb[c]);
                  }
              for (const auto& e : entries_[i])
                {
                  lp.a_matrix_.index_.push_back(e.first);
                  lp.a_matrix_.value_.push_back(e.second);
                }
              lp.a_matrix_.start_.push_back(
                (HighsInt) lp.a_matrix_.index_.size());
              lp.row_lower_.push_back(row.eq ? rhs : -kHighsInf);
              lp.row_upper_.push_back(rhs);
            }
          if (!lp_)
            {
              LpSettings settings;
              settings.output = LpToggle::kOff;
              settings.presolve = LpToggle::kOff;
              settings.method = LpMethod::kDualSimplex;
              settings.threads = LpThreads::kFixed;
              settings.num_threads = in_.threads;
              lp_ = util::make_owned_lp(in_.controls,
                                        util::AuxLpOwner::kFollowerCheck);
              if (!lp_ || lp_->configure(settings) == LpReturn::kError)
                return false;
            }
          return util::aux_lp_load(*lp_, lp) != LpReturn::kError;
        }

        // Does the block have an optimal basis at the point, within the
        // limits?
        Verdict propose(const Block& b)
        {
          const double per_iteration =
            kWorkPerIteration * double(b.rows.size() + b.cols.size());
          out_.work += kWorkPerSolve + 4 * b.size;
          const double left = double(in_.work_limit - out_.work);
          const long by_work = (long) std::max(0.0, left / per_iteration);
          // One iteration per row has to fit into the work that is left.
          if (by_work < (long) b.rows.size()) return Verdict::kOutOfWork;
          choose_point(b);
          if (!load(b)) return Verdict::kNoBasis;
          const long by_rows =
            kFreeIterations + kIterationsPerRow * (long) b.rows.size();
          LpSolveRequest request;
          request.hints = util::aux_lp_hints(*lp_);
          request.iteration_limit = std::min(by_rows, by_work);
          request.work_limit = std::max(1.0, left / kWorkPerTick);
          LpSolveResult solved;
          const LpReturn rc = lp_->solve(request, solved);
          const long iterations =
            (long) std::max<LpCount>(0, solved.simplex_iterations);
          out_.work += (long) (kWorkPerTick * solved.work +
                               per_iteration * double(iterations));
          if (solved.status == LpStatus::kWorkLimit ||
              (solved.status == LpStatus::kIterationLimit && by_work < by_rows))
            {
              out_.work = in_.work_limit + 1;
              return Verdict::kOutOfWork;
            }
          if (solved.status == LpStatus::kIterationLimit)
            return Verdict::kNotAffine;
          if (rc == LpReturn::kError || solved.status != LpStatus::kOptimal ||
              !lp_->highs().basisValid())
            return Verdict::kNoBasis;
          lp_->getBasisStatuses(col_status_, row_status_);
          return Verdict::kCertified;
        }

        Verdict solve_block(const Block& b)
        {
          for (std::size_t k = 0; k < b.cols.size(); ++k)
            local_[b.cols[k]] = (int) k;
          entries_.assign(b.rows.size(), {});
          for (std::size_t i = 0; i < b.rows.size(); ++i)
            {
              const LLRow& row = in_.rows[b.rows[i]];
              for (std::size_t p = 0; p < row.idx.size(); ++p)
                if (open(row.idx[p]) && row.val[p] != 0.0)
                  entries_[i].push_back({local_[row.idx[p]], row.val[p]});
            }
          Verdict v = propose(b);
          if (v == Verdict::kCertified) v = prove(b);
          if (v == Verdict::kCertified) record(b);
          return v;
        }

        // ---- the proof ------------------------------------------------------
        // From here on only the basis statuses count.  Everything is enclosed
        // in outward-rounded intervals from the stored doubles, and a sign
        // that an interval leaves open, or that is within the tolerance of the
        // KKT model, refuses the block.
        Verdict prove(const Block& b)
        {
          const int m = (int) b.rows.size();
          // The basis matrix: rows at their right-hand side by basic variables.
          std::vector<int> compact(m, -1);
          tight_.clear();
          basic_.clear();
          for (int i = 0; i < m; ++i)
            if (row_status_[i] != Status::kBasic)
              {
                compact[i] = (int) tight_.size();
                tight_.push_back(i);
              }
          position_.assign(b.cols.size(), -1);
          for (std::size_t k = 0; k < b.cols.size(); ++k)
            if (col_status_[k] == Status::kBasic)
              {
                position_[k] = (int) basic_.size();
                basic_.push_back((int) k);
              }
          if (basic_.size() != tight_.size()) return Verdict::kNoBasis;
          std::vector<std::vector<BasisEnclosure::Entry>> columns(basic_.size());
          for (int i : tight_)
            for (const auto& e : entries_[i])
              if (position_[e.first] >= 0)
                columns[position_[e.first]].push_back({compact[i], e.second});
          if (!basis_.factorize(columns, out_.work, in_.work_limit))
            return exhausted() ? Verdict::kOutOfWork : Verdict::kUnproven;
          if (!prove_multipliers(b)) return Verdict::kUnproven;
          auto open_side = [](Side s)
          { return s == Side::kZero || s == Side::kNone; };
          // Multipliers on equations alone: every feasible y is optimal, as
          // in a block without costs, and the block is left as it is.
          if (std::all_of(row_side_.begin(), row_side_.end(), open_side) &&
              std::all_of(col_side_.begin(), col_side_.end(), open_side))
            return Verdict::kNoRestriction;
          return prove_solution(b);
        }

        // lambda*: M^T lambda = dl on the basic variables, 0 on basic rows.
        // Its signs, and those of the reduced costs, which are the bound
        // multipliers.  Zero is the point zero and nothing else.
        bool prove_multipliers(const Block& b)
        {
          Sparse rhs;
          for (std::size_t q = 0; q < basic_.size(); ++q)
            {
              const double d = in_.dl[b.cols[basic_[q]]];
              if (d != 0.0) rhs.push_back({(int) q, d});
            }
          lambda_ = basis_.solve_transposed(rhs, out_.work);
          row_side_.assign(b.rows.size(), Side::kZero);
          col_side_.assign(b.cols.size(), Side::kZero);
          lambda_ub_.assign(b.rows.size(), 0.0);
          for (std::size_t i = 0; i < b.rows.size(); ++i)
            if (in_.rows[b.rows[i]].eq) row_side_[i] = Side::kNone;
          price_.assign(b.cols.size(), Interval());
          residual_.assign(b.cols.size(), 0.0);
          for (std::size_t k = 0; k < b.cols.size(); ++k)
            {
              price_[k] = in_.dl[b.cols[k]];
              residual_[k] = std::fabs(in_.dl[b.cols[k]]);
            }
          for (const auto& e : lambda_)
            {
              const int i = tight_[e.first];
              lambda_ub_[i] = e.second.hi;
              if (row_side_[i] == Side::kZero)
                {
                  if (!e.second.positive()) return false;
                  row_side_[i] = Side::kUpper;
                }
              const double size = std::max(-e.second.lo, e.second.hi);
              for (const auto& d : entries_[i])
                {
                  residual_[d.first] += size * std::fabs(d.second);
                  if (position_[d.first] < 0)
                    price_[d.first] = price_[d.first] - e.second * d.second;
                }
            }
          for (double& v : residual_) v = kResidual + kRounding * v;
          for (std::size_t k = 0; k < b.cols.size(); ++k)
            {
              if (position_[k] >= 0 || price_[k].zero()) continue;
              const int j = b.cols[k];
              if (price_[k].positive() && col_status_[k] == Status::kUpper &&
                  finite(in_.ub[j]))
                col_side_[k] = Side::kUpper;
              else if (price_[k].negative() && col_status_[k] == Status::kLower &&
                       finite(in_.lb[j]))
                col_side_[k] = Side::kLower;
              else
                return false;
            }
          return true;
        }

        // Does every positive multiplier stay positive when the stationarity
        // row of each variable k is off by residual_[k]?  A residual d of the
        // basic variables moves lambda by M^-T d, so lambda_r by at most
        // shift_[r] = sum_p |rho_pr| residual_p over the rows rho_p of M^-1,
        // and a reduced cost by its own residual and those of lambda.  Only
        // ever a reason to refuse, so plain floating point is enough.
        bool signs_are_stable()
        {
          for (const auto& e : lambda_)
            if (row_side_[tight_[e.first]] == Side::kUpper &&
                !(e.second.lo > shift_[e.first]))
              return false;
          std::vector<double> margin(residual_);
          for (std::size_t t = 0; t < tight_.size(); ++t)
            for (const auto& d : entries_[tight_[t]])
              margin[d.first] += std::fabs(d.second) * shift_[t];
          for (std::size_t k = 0; k < col_side_.size(); ++k)
            if (col_side_[k] != Side::kZero &&
                !(std::max(price_[k].lo, -price_[k].hi) > margin[k]))
              return false;
          return true;
        }

        // Infinite where the status does not name a value.
        double nonbasic_value(const Block& b, int k) const
        {
          const double lo = in_.lb[b.cols[k]], hi = in_.ub[b.cols[k]];
          if (col_status_[k] == Status::kUpper) return hi;
          if (col_status_[k] == Status::kLower) return lo;
          return finite(lo) || finite(hi) ? inf_ : 0.0;
        }

        // Does the basis solution y_B(x) satisfy all rows and bounds of the
        // block for every x of the box at which the block is feasible?  A
        // basic variable is  rho^T (rhs - C x - D_N y_N)  with rho the row of
        // the basis inverse, and the slack of a basic row i the same with
        // rho = e_i - M^-T D_i: affine forms in x.
        Verdict prove_solution(const Block& b)
        {
          const int m = (int) b.rows.size();
          base_.assign(m, Interval());
          for (int i = 0; i < m; ++i)
            {
              const LLRow& row = in_.rows[b.rows[i]];
              base_[i] = row.rhs;
              for (std::size_t p = 0; p < row.idx.size(); ++p)
                {
                  const int c = row.idx[p];
                  if (c < in_.n_leader || row.val[p] == 0.0) continue;
                  double v = in_.lb[c];
                  if (open(c))
                    {
                      if (position_[local_[c]] >= 0) continue;
                      v = nonbasic_value(b, local_[c]);
                    }
                  if (!finite(v)) return Verdict::kUnproven;
                  base_[i] = base_[i] - rounding::product(row.val[p], v);
                }
              out_.work += (long) row.idx.size();
            }
          Sparse rhs;
          shift_.assign(tight_.size(), 0.0);
          for (std::size_t q = 0; q < basic_.size(); ++q)
            {
              const int j = b.cols[basic_[q]];
              rhs.assign(1, {(int) q, 1.0});
              const Sparse& rho = basis_.solve_transposed(rhs, out_.work);
              for (const auto& e : rho)
                shift_[e.first] += residual_[basic_[q]] *
                                   std::max(-e.second.lo, e.second.hi);
              if (finite(in_.lb[j]) || finite(in_.ub[j]))
                {
                  to_rows(rho);
                  if (!holds(b, in_.lb[j], in_.ub[j])) return Verdict::kNotAffine;
                }
              if (exhausted()) return Verdict::kOutOfWork;
            }
          if (!signs_are_stable()) return Verdict::kUnproven;
          for (int i = 0; i < m; ++i)
            {
              if (row_status_[i] != Status::kBasic) continue;
              rhs.clear();
              for (const auto& e : entries_[i])
                if (position_[e.first] >= 0)
                  rhs.push_back({position_[e.first], -e.second});
              to_rows(basis_.solve_transposed(rhs, out_.work));
              rho_.push_back({i, 1.0});
              if (!holds(b, 0.0, in_.rows[b.rows[i]].eq ? 0.0 : inf_))
                return Verdict::kNotAffine;
              if (exhausted()) return Verdict::kOutOfWork;
            }
          return Verdict::kCertified;
        }

        void to_rows(const Sparse& z)
        {
          rho_.clear();
          for (const auto& e : z) rho_.push_back({tight_[e.first], e.second});
        }

        // The form of rho_ stays inside [lo, hi] over the box, or only
        // leaves it where the block is infeasible.
        bool holds(const Block& b, double lo, double hi)
        {
          Interval range;
          for (const auto& e : rho_)
            {
              range = range + e.second * base_[e.first];
              const LLRow& row = in_.rows[b.rows[e.first]];
              for (std::size_t p = 0; p < row.idx.size(); ++p)
                if (row.idx[p] < in_.n_leader)
                  collect(row.idx[p], -(e.second * row.val[p]));
              out_.work += (long) row.idx.size();
            }
          for (int c : touched_)
            {
              range = range + over_box(coef_[c], in_.lb[c], in_.ub[c]);
              used_[c] = 0;
            }
          touched_.clear();
          const bool below = finite(lo) && !(range.lo >= lo);
          const bool above = finite(hi) && !(range.hi <= hi);
          return (!below && !above) || infeasible_beyond(b, below, above);
        }

        void collect(int c, const Interval& v)
        {
          if (!used_[c]) { used_[c] = 1; touched_.push_back(c); coef_[c] = v; }
          else coef_[c] = coef_[c] + v;
        }

        // a x for x in [l, u]; a missing bound gives an infinite end.
        Interval over_box(const Interval& a, double l, double u) const
        {
          if (a.zero()) return 0.0;
          Interval r;
          if (finite(l) && finite(u)) return hull(a * l, a * u);
          const double inf = rounding::kInf;
          r = finite(l) ? a * l : finite(u) ? a * u : Interval(0.0);
          if (!finite(u))
            {
              if (!(a.lo >= 0.0)) r.lo = -inf;
              if (!(a.hi <= 0.0)) r.hi = inf;
            }
          if (!finite(l))
            {
              if (!(a.lo >= 0.0)) r.hi = inf;
              if (!(a.hi <= 0.0)) r.lo = -inf;
            }
          return r;
        }

        // Is the block infeasible at every x where the form of rho_ falls
        // below (rises above) its side?  With v the nonbasic variables (row
        // slacks included) at their values v_N, every solution of the block's
        // equations has
        //   y_p + sum_j alpha_j (v_j - v_N,j) = (y_B(x))_p,
        // alpha = rho^T N.  Where every alpha_j (v_j - v_N,j) >= 0, a
        // feasible y has (y_B(x))_p >= y_p >= lower bound.  This is the dual
        // ratio test without a candidate.
        bool infeasible_beyond(const Block& b, bool below, bool above)
        {
          auto agrees = [&](const Interval& rise) {
            return (!below || rise.nonnegative()) &&
                   (!above || rise.nonpositive());
          };
          bool ok = true;
          for (const auto& e : rho_)
            {
              const int i = e.first;
              if (row_status_[i] != Status::kBasic && !in_.rows[b.rows[i]].eq)
                ok = ok && agrees(e.second);
              if (!ok) break;
              for (const auto& d : entries_[i])
                if (position_[d.first] < 0)
                  collect(b.cols[d.first], e.second * d.second);
              out_.work += (long) entries_[i].size();
            }
          for (int c : touched_)
            {
              used_[c] = 0;
              if (!ok || coef_[c].zero()) continue;
              const Status s = col_status_[local_[c]];
              ok = s == Status::kLower   ? agrees(coef_[c])
                   : s == Status::kUpper ? agrees(-coef_[c])
                                         : false;
            }
          touched_.clear();
          return ok;
        }

        void record(const Block& b)
        {
          for (std::size_t i = 0; i < b.rows.size(); ++i)
            {
              const int r = b.rows[i];
              out_.row[r] = row_side_[i];
              out_.lambda_ub[r] = lambda_ub_[i];
              out_.row_status[r] = row_status_[i] == Status::kBasic ? 'B' : 'N';
            }
          for (std::size_t k = 0; k < b.cols.size(); ++k)
            {
              const Status s = col_status_[k];
              out_.col[b.cols[k]] = col_side_[k];
              out_.col_status[b.cols[k]] = s == Status::kBasic   ? 'B'
                                           : s == Status::kUpper ? 'U'
                                           : s == Status::kLower ? 'L' : 'F';
            }
          out_.n_certified_cols += (int) b.cols.size();
          out_.blocks.push_back({b.rows, b.cols});
        }

        const BlockBasisInput& in_;
        const double           inf_;
        const int              n_, m_;
        std::vector<Block>     blocks_;
        std::vector<int>       local_;   //< a variable's column in its block
        /// Per row of the block, its entries in the block's variables.
        std::vector<std::vector<BasisEnclosure::Entry>> entries_;
        std::vector<double>    x_;       //< the leader point
        std::unique_ptr<BeersObjectLp> lp_;
        // The basis and what is proven of it, by row and column of the block.
        std::vector<Status>    col_status_, row_status_;
        std::vector<int>       tight_, basic_;  //< its rows and variables
        std::vector<int>       position_;       //< of a column in basic_, or -1
        BasisEnclosure         basis_;
        std::vector<Side>      row_side_, col_side_;
        std::vector<double>    lambda_ub_;
        Sparse                 lambda_;  //< by position in tight_
        std::vector<Interval>  price_;   //< reduced costs, nonbasic columns
        std::vector<double>    residual_;  //< per column, see kResidual
        std::vector<double>    shift_;     //< of lambda, see signs_are_stable
        std::vector<Interval>  base_;    //< rhs - D_N y_N
        Sparse                 rho_;
        // An affine form being collected, by variable.
        std::vector<Interval>  coef_;
        std::vector<char>      used_;
        std::vector<int>       touched_;
        BlockBasis             out_;
      };
    }

    BlockBasis
    block_bases(const BlockBasisInput& in)
    {
      return BlockSearch(in).run();
    }

  } // namespace core
} // namespace beers
