// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  C1.a, joint duality fixing (see joint_fixing.h).
// -----------------------------------------------------------------------------

#include <beers/core/joint_fixing.h>

#include <cmath>
#include <deque>

#include <beers/data/model_ops.h>
#include <beers/lp/ExactSign.h>

namespace beers
{
  namespace core
  {
    namespace
    {
      // What gives u_j(x), beside a row index.
      constexpr int kNone  = -2;  // nothing: y_j is not in J
      constexpr int kBound = -1;  // y_j's own bound
      constexpr int kMaxCancel = 2;      // rows subtracted from one side
      constexpr int kMaxCancelRows = 8;  // rows tried per cancelled column

      /// The affine form  sum_c coef(c) * v_c + constant,  kept exactly.
      class Form
      {
      public:
        explicit Form(int n) : coef_(n), used_(n, 0) {}
        void clear()
        {
          for (int c : cols_) { coef_[c].clear(); used_[c] = 0; }
          cols_.clear();
          constant_.clear();
        }
        void add_constant(double a, double b) { constant_.addProduct(a, b); }
        void add(int c, double a, double b)
        {
          if (!used_[c]) { used_[c] = 1; cols_.push_back(c); }
          coef_[c].addProduct(a, b);
        }
        const std::vector<int>& cols() const { return cols_; }
        const lp::ExactSum& coef(int c) const { return coef_[c]; }
        const lp::ExactSum& constant() const { return constant_; }

      private:
        std::vector<lp::ExactSum> coef_;
        std::vector<char>         used_;
        std::vector<int>          cols_;
        lp::ExactSum              constant_;
      };

      class Search
      {
        struct Entry { int row; double val; };

      public:
        explicit Search(const JointFixingInput& in)
            : in_(in), inf_(::beers::util::hgs_infinity()),
              n_((int) in.lb.size()), cols_(n_), n_free_(in.rows.size(), 0),
              source_(n_, Entry{kNone, 0.0}), form_(n_)
        {
          for (int r = 0; r < (int) in_.rows.size(); ++r)
            for (std::size_t p = 0; p < in_.rows[r].idx.size(); ++p)
              {
                const int c = in_.rows[r].idx[p];
                const double a = in_.rows[r].val[p];
                if (a == 0.0) continue;
                cols_[c].push_back({r, a});
                if (is_free(c)) ++n_free_[r];
              }
        }

        JointFixing run()
        {
          for (int j = in_.n_leader; j < n_; ++j) choose_value(j);
          drop_failing();
          return collect();
        }

      private:
        bool in_J(int j) const { return source_[j].row != kNone; }
        // A follower variable the instance leaves open.
        bool is_free(int c) const
        { return c >= in_.n_leader && in_.ub[c] > in_.lb[c]; }
        bool up(int j) const { return in_.dl[j] > 0.0; }
        bool exhausted() const { return work_ > in_.work_limit; }
        double best_bound(int j) const { return up(j) ? in_.ub[j] : in_.lb[j]; }
        // In J, and does moving y_j to u_j push the row's upper side (its
        // lower side when `upper` is false) towards violation?
        bool harmful(int j, double a, bool upper) const
        {
          return in_J(j) && pushes(j, a, upper);
        }
        bool pushes(int j, double a, bool upper) const
        { return a != 0.0 && (a > 0.0) == (up(j) == upper); }

        // ---- u_j(x) ---------------------------------------------------------
        // The minimum (maximum) of the improving bound and of the values at
        // which the rows whose only free follower variable is y_j are tight.
        // It is used where ONE of them respects all others at every leader
        // point.  Past the work limit a variable with such a row gets none.
        void choose_value(int j)
        {
          if (!is_free(j) || !(std::fabs(in_.dl[j]) > in_.obj_eps)) return;
          std::vector<Entry> rows;
          for (const Entry& e : cols_[j])
            if (!in_.rows[e.row].eq && n_free_[e.row] == 1 &&
                pushes(j, e.val, true))
              rows.push_back(e);
          const bool bounded = std::fabs(best_bound(j)) < inf_;
          Entry best{bounded ? kBound : kNone, 0.0};
          for (const Entry& e : rows)
            {
              if (exhausted()) return;
              if (best.row == kNone || !respects_row(j, best, e)) best = e;
            }
          if (best.row == kNone) return;
          for (const Entry& e : rows)
            if (exhausted() ||
                (e.row != best.row && !respects_row(j, best, e)))
              return;
          if (best.row >= 0 && bounded && !respects_bound(j, best)) return;
          source_[j] = best;
        }

        bool respects_row(int j, const Entry& source, const Entry& other)
        {
          load_side(other.row, true, Values::kSource, j);
          substitute(j, other.val, source);
          return holds();
        }
        bool respects_bound(int j, const Entry& source)
        {
          const double s = up(j) ? 1.0 : -1.0;
          form_.clear();
          form_.add_constant(-s, best_bound(j));
          substitute(j, s, source);
          return holds();
        }

        // ---- one row side at the exchanged point, as a form <= 0 ------------
        // A fixed variable enters through its source, or through its box,
        // which holds u_j(x) wherever the follower is feasible.
        enum class Values { kBox, kSource };
        void load_side(int r, bool upper, Values values, int skip = -1)
        {
          const LLRow& row = in_.rows[r];
          const double s = upper ? 1.0 : -1.0;
          form_.clear();
          form_.add_constant(-s, row.rhs);
          for (std::size_t p = 0; p < row.idx.size(); ++p)
            {
              const int c = row.idx[p];
              if (c == skip) continue;
              if (source_[c].row == kBound ||
                  (in_J(c) && values == Values::kSource))
                substitute(c, s * row.val[p], source_[c]);
              else
                form_.add(c, s, row.val[p]);
            }
          work_ += (long) row.idx.size();
        }

        // Adds a * u_j(x).  With the defining row a_i y_j + (rest) = b_i and
        // ANY double q,  a y_j = q (b_i - rest) + (a - q a_i) y_j,  so a
        // rounded quotient only leaves a small multiple of y_j.
        void substitute(int j, double a, const Entry& source)
        {
          if (source.row == kBound)
            {
              form_.add_constant(a, best_bound(j));
              return;
            }
          form_.add(j, a, 1.0);
          add_row(source.row, -(a / source.val));
        }

        // Adds t * (row - rhs).
        void add_row(int r, double t)
        {
          const LLRow& row = in_.rows[r];
          form_.add_constant(-t, row.rhs);
          for (std::size_t p = 0; p < row.idx.size(); ++p)
            form_.add(row.idx[p], t, row.val[p]);
          work_ += (long) row.idx.size();
        }

        // Is the form <= 0 everywhere in the boxes?  If not, `worst` receives
        // the column its maximum over the boxes depends on most: one whose
        // bound is missing, else the one with the largest range (-1: none).
        bool holds(int* worst = nullptr)
        {
          double range = 0.0;
          int widest = -1;
          work_ += (long) form_.cols().size();
          sum_ = form_.constant();
          for (int c : form_.cols())
            {
              const int s = form_.coef(c).sign();
              if (s == 0) continue;
              const double b = s > 0 ? in_.ub[c] : in_.lb[c];
              if (s == 2 || !(std::fabs(b) < inf_))
                {
                  if (worst) *worst = c;
                  return false;
                }
              sum_.addScaled(form_.coef(c), b);
              if (!worst) continue;
              const double w =
                std::fabs(form_.coef(c).value()) * (in_.ub[c] - in_.lb[c]);
              if (w > range) { range = w; widest = c; }
            }
          if (worst) *worst = widest;
          return sum_.sign() <= 0;
        }

        bool side_holds(int r, bool upper)
        {
          load_side(r, upper, Values::kBox);
          int worst = -1;
          if (holds(&worst)) return true;
          for (int c : in_.rows[r].idx)
            if (source_[c].row >= 0)
              {
                load_side(r, upper, Values::kSource);
                if (holds(&worst)) return true;
                break;
              }
          // What is left to show is a bound on the leader point, implied by
          // the follower's feasibility.  Not tried where a follower variable
          // is left: one of J (a rounded quotient leaves it) is u_J(x) here
          // and y_J in the rows cancel() uses, and for the others it proves
          // almost nothing on the benchmark set and costs most of the work.
          // Half of the work limit is kept for the checks above.
          if (worst < 0 || work_ > in_.work_limit / 2) return false;
          for (int c : form_.cols())
            if (is_free(c) && form_.coef(c).sign() != 0) return false;
          return cancel(worst, kMaxCancel);
        }

        // Follower rows hold at every follower-feasible y, so a nonnegative
        // multiple of one may be subtracted.  Cancels column c with each row
        // that can.
        bool cancel(int c, int depth)
        {
          const double a = form_.coef(c).value();
          int tried = 0;
          for (const Entry& e : cols_[c])
            {
              ++work_;
              if (exhausted()) return false;
              const double t = a / e.val;
              if (!(t > 0.0) && !in_.rows[e.row].eq) continue;
              if (++tried > kMaxCancelRows) return false;
              add_row(e.row, -t);
              int worst = -1;
              if (holds(&worst)) return true;
              if (worst >= 0 && worst != c && depth > 1 &&
                  cancel(worst, depth - 1))
                return true;
              add_row(e.row, t);
            }
          return false;
        }

        // ---- the greatest J -------------------------------------------------
        // All variables with a harmful entry in a side that is not proven leave
        // J, and the other rows they are in are checked again.  At the work
        // limit all variables that need any such proof leave at once.
        void drop_failing()
        {
          const int m = (int) in_.rows.size();
          // choose_value has settled the inequalities in one variable.
          auto open = [&](int r) { return n_free_[r] > 1 || in_.rows[r].eq; };
          std::vector<char> queued(m, 0);
          std::deque<int> queue;
          auto push = [&](int r) {
            if (queued[r] || !open(r)) return;
            queued[r] = 1;
            queue.push_back(r);
          };
          for (int r = 0; r < m; ++r) push(r);
          std::vector<int> out;
          auto collect_harmful = [&](int r, bool upper) {
            const LLRow& row = in_.rows[r];
            out.clear();
            for (std::size_t p = 0; p < row.idx.size(); ++p)
              if (harmful(row.idx[p], row.val[p], upper))
                out.push_back(row.idx[p]);
            work_ += (long) row.idx.size();
          };
          while (!queue.empty() && !exhausted())
            {
              const int r = queue.front();
              queue.pop_front();
              queued[r] = 0;
              for (const bool upper : {true, false})
                {
                  if (!upper && !in_.rows[r].eq) break;
                  collect_harmful(r, upper);
                  if (out.empty() || side_holds(r, upper)) continue;
                  for (int j : out)
                    {
                      source_[j].row = kNone;
                      for (const Entry& e : cols_[j]) push(e.row);
                    }
                }
            }
          if (queue.empty()) return;
          for (int r = 0; r < m; ++r)
            for (const bool upper : {true, false})
              if (open(r) && (upper || in_.rows[r].eq))
                {
                  collect_harmful(r, upper);
                  for (int j : out) source_[j].row = kNone;
                }
        }

        JointFixing collect() const
        {
          JointFixing out;
          for (int j = in_.n_leader; j < n_; ++j)
            if (in_J(j)) out.pins.push_back({j, source_[j].row, up(j)});
          out.work = work_;
          out.cut_short = exhausted();
          return out;
        }

        const JointFixingInput&         in_;
        const double                    inf_;
        const int                       n_;
        std::vector<std::vector<Entry>> cols_;
        std::vector<int>                n_free_;  //< per row
        std::vector<Entry>              source_;  //< what gives u_j(x)
        Form                            form_;
        lp::ExactSum                    sum_;
        long                            work_ = 0;
      };
    }

    JointFixing
    joint_duality_fixing(const JointFixingInput& in)
    {
      return Search(in).run();
    }

  } // namespace core
} // namespace beers
