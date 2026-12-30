// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The root's dual lower bounds under the incumbent's cutoff
// (BranchAndBoundData::rootPairDualLowerBounds; docs:
// lambda_bound_tightening.md, "Lower bounds under the cutoff at the root").
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <utility>
#include <vector>

#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/ComplementarityPairCheck.h"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/RootDualBounds.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/util/det_effort.hpp"
#include "beers/util/env_flag.hpp"

namespace {

// The pass ends once the LPs since the last raise at a violated pair (or
// since its start) have taken this many times its unit: before the cut
// loop the first root LP's work, after it the root LP's work since the
// call before the cut loop.  On the instances where a pass raises bounds
// (both relaxations, seed 0) the longest such run before a raise is 2.71
// units before the cut loop (interKP-100-100-1-4, -r mip-lp, a single
// LP).  After it, the longest is 2.75 units (OR10x100-0.50_1.dat-50,
// -r mip-lp) except on K5020W01.KNP (3.40) and interKP-500-100-3-1 (5.59),
// each with a single raise at a violated pair.
constexpr double kRootDualBoundsStallUnits = 3.0;
// The unit is at most this many effort seconds, in both passes.  Where the
// root LP or the cut loop is long, one LP of the pass is as long, and a
// pass that raises nothing would cost three units: 2164 effort-s after the
// cut loop on neos-848589_0_100, 207 before it on square47_0_100, neither
// with a raise.  On the instances where a pass raises a bound the unit is
// at most 2.7 effort-s (interKP-400-100-4-1, -r mip-lp, after the cut
// loop); 5 leaves those passes as they are.
constexpr double kRootDualBoundsUnitCapSecs = 5.0;

// The set-up of one minimisation, in ticks per matrix entry, row and
// column: a solve that takes no simplex iteration costs 2.5 to 4.5 of them
// (nexp-150-20-8-5_0_100, interKP-500-100-2-4, interKP-400-100-4-3; wall
// time at 2.1e8 ticks per second), which its simplex work does not count.
constexpr double kRootDualBoundsSetupTicksPerEntry = 3.0;

}  // namespace

double beers::bnb::proofLowerBound(const HighsLp& lp, HighsInt j,
                                   const std::vector<double>& row_dual,
                                   double tiny, std::vector<double>& y,
                                   std::vector<double>& d) {
  const HighsInt m = lp.num_row_, n = lp.num_col_;
  y.assign(row_dual.begin(), row_dual.begin() + m);
  double v = 0.0;
  for (HighsInt i = 0; i < m; ++i) {
    if (y[i] > 0.0) {
      if (lp.row_lower_[i] <= -kHighsInf) y[i] = 0.0;
      else v += y[i] * lp.row_lower_[i];
    } else if (y[i] < 0.0) {
      if (lp.row_upper_[i] >= kHighsInf) y[i] = 0.0;
      else v += y[i] * lp.row_upper_[i];
    }
  }
  d.assign(n, 0.0);
  d[j] = 1.0;
  const auto& a = lp.a_matrix_;
  for (HighsInt k = 0; k < n; ++k)
    for (HighsInt e = a.start_[k]; e < a.start_[k + 1]; ++e)
      d[k] -= y[a.index_[e]] * a.value_[e];
  for (HighsInt k = 0; k < n; ++k) {
    if (d[k] > 0.0) {
      if (lp.col_lower_[k] <= -kHighsInf) {
        if (d[k] <= tiny) continue;
        return -kHighsInf;
      }
      v += d[k] * lp.col_lower_[k];
    } else if (d[k] < 0.0) {
      if (lp.col_upper_[k] >= kHighsInf) {
        if (-d[k] <= tiny) continue;
        return -kHighsInf;
      }
      v += d[k] * lp.col_upper_[k];
    }
  }
  return v;
}

HighsInt BranchAndBoundData::rootPairDualLowerBounds(bool after_cuts) {
  if (mipsolver.submip || !mipsolver.options_mip_->bilevel_root_dual_bounds)
    return 0;
  LpRelaxation& lp = getLp();
  if (!after_cuts) {
    // Where the cut loop starts from, for the pass after it.
    root_dual_bounds_site_work_ = lp.effort();
    root_dual_bounds_site_objective_ =
        lp.scaledOptimal(lp.getStatus()) ? lp.getObjective() : kHighsInf;
  }
  if ((after_cuts ? root_dual_bounds_cut_done_ : root_dual_bounds_done_) ||
      !(upper_limit < kHighsInf))
    return 0;
  const auto& bilevel = mipsolver.model_->bilevel_;
  if (!bilevel.hasComplementarityPairs()) return 0;
  if (!lp.scaledOptimal(lp.getStatus())) return 0;
  // After the cut loop: its unit is the root LP's work since this root's
  // call before the cut loop, and it runs only where the root LP's
  // objective has risen since then.  Where the cut loop leaves the bound
  // where it was, its rows raise no minimum that matters (xuLarge,
  // -r lp-lp).
  double unit = root_lp_.firstlp_ticks_;
  if (after_cuts) {
    if (!(root_dual_bounds_site_objective_ < kHighsInf)) return 0;
    unit = lp.effort() - root_dual_bounds_site_work_;
    const double base = root_dual_bounds_site_objective_;
    if (!(unit > 0.0) ||
        !(lp.getObjective() > base + feastol * std::max(1.0, std::fabs(base))))
      return 0;
  }
  unit = std::min(unit, kRootDualBoundsUnitCapSecs *
                            ::beers::util::det_ticks_per_sec());
  // A root LP at the cutoff, or with a bound that closes the gap to the
  // incumbent within the tree's optimality tolerances, is pruned: nothing
  // to tighten.
  if (lp.getObjective() >= upper_limit - feastol ||
      lp.getObjective() > optimality_limit)
    return 0;
  VariableDomain& dom = getDomain();
  if (dom.infeasible()) return 0;
  const HighsInt ncol = lp.numCols();
  const HighsInt nmodel = std::min(ncol, mipsolver.numCol());
  // A known point of the polytope bounds the minimum from above by x_k.  A
  // raise needs a proof v with v - feastol * max(1, |v|) above
  // lb + feastol * max(1, |lb|), so a point with x_k within these two
  // margins of the lower bound leaves no raise to find.
  auto atLower = [&](HighsInt k, double xk) {
    const double lb = dom.col_lower_[k];
    return xk - feastol * std::max(1.0, std::fabs(xk)) <=
           lb + feastol * std::max(1.0, std::fabs(lb));
  };
  // The dual side of every pair, unless the root point has it within the
  // margins of its lower bound.  The root point is a known point only while
  // it lies within the domain: the domain can tighten after the root LP
  // solve (first-LP heuristics, reduced-cost and integer propagation).
  // The duals of the pairs the root point violates (both sides positive)
  // come first: a raised bound there forces the primal residual to zero
  // and cuts the root point off.  At a pair the root point satisfies the
  // root point stays feasible; such a bound acts only through propagation
  // and cuts.
  const LpRelaxation::Solution sol = lp.getSolution();
  const std::vector<double>& x = sol.col_value;
  bool root_inside = true;
  for (HighsInt k = 0; k < nmodel && root_inside; ++k) {
    const double lb = dom.col_lower_[k], ub = dom.col_upper_[k];
    root_inside = x[k] >= lb - feastol * std::max(1.0, std::fabs(lb)) &&
                  x[k] <= ub + feastol * std::max(1.0, std::fabs(ub));
  }
  // (violated ? 0 : 1, column): sorted, the violated pairs' duals first.
  std::vector<std::pair<int, HighsInt>> order;
  auto consider = [&](HighsInt j, double residual) {
    if (j >= 0 && j < nmodel && !mipsolver.isColIntegral(j) &&
        dom.col_lower_[j] < dom.col_upper_[j] &&
        !(root_inside && atLower(j, x[j])))
      order.emplace_back(
          beers::bnb::complBothSidesPositive(residual, x[j], feastol) ? 0
                                                                      : 1,
          j);
  };
  for (const auto& p : bilevel.pairs)
    if (p.first >= 0 && p.first < (HighsInt)x.size())
      consider(p.second, beers::bnb::complPairResidual(
                             p.at_upper, p.bound_val, x[p.first]));
  for (const auto& rp : bilevel.row_pairs)
    if (rp.first >= 0 && rp.first < (HighsInt)sol.row_value.size())
      consider(rp.second, beers::bnb::complPairResidual(
                              rp.at_upper, rp.bound_val,
                              sol.row_value[rp.first]));
  std::sort(order.begin(), order.end());
  // A dual in a violated and a satisfied pair keeps its first entry.
  std::vector<HighsInt> cols;
  std::vector<uint8_t> violated;
  std::vector<uint8_t> seen(nmodel, 0);
  for (const auto& e : order)
    if (!seen[e.second]) {
      seen[e.second] = 1;
      cols.push_back(e.second);
      violated.push_back(e.first == 0);
    }
  if (cols.empty()) return 0;

  (after_cuts ? root_dual_bounds_cut_done_ : root_dual_bounds_done_) = true;
  root_dual_bounds_stats_.lp_work.clear();

  // The root LP (with its cut rows, all globally valid) over the global
  // domain's bounds, with a zero objective and the cutoff row c^T x <= U.
  HighsLp aux_lp;
  lp.exportLp(aux_lp);
  for (HighsInt k = 0; k < nmodel; ++k) {
    aux_lp.col_lower_[k] = dom.col_lower_[k];
    aux_lp.col_upper_[k] = dom.col_upper_[k];
  }
  // The model rows' sides likewise (the first rows of the LP).
  const HighsInt nmodelrow =
      std::min<HighsInt>({aux_lp.num_row_, lp.getNumModelRows(),
                          (HighsInt)dom.row_lower_.size()});
  for (HighsInt i = 0; i < nmodelrow; ++i) {
    aux_lp.row_lower_[i] = dom.row_lower_[i];
    aux_lp.row_upper_[i] = dom.row_upper_[i];
  }
  std::vector<LpIndex> cut_start{0}, cut_index;
  std::vector<double> cut_value;
  for (HighsInt k = 0; k < aux_lp.num_col_; ++k)
    if (aux_lp.col_cost_[k] != 0.0) {
      cut_index.push_back((LpIndex)k);
      cut_value.push_back(aux_lp.col_cost_[k]);
    }
  const double cut_lower = -kHighsInf;
  const double cut_upper = upper_limit - aux_lp.offset_;
  std::fill(aux_lp.col_cost_.begin(), aux_lp.col_cost_.end(), 0.0);
  aux_lp.offset_ = 0.0;

  BeersObjectLp aux;
  aux.setWorkAccount(&counters_.solve_work.root_bounds);
  aux.setUpRouted(*mipsolver.options_mip_);
  LpSettings settings = LpRelaxation::relaxationSettings(*mipsolver.options_mip_);
  settings.threads = LpThreads::kSerial;
  settings.output = LpToggle::kOff;
  settings.presolve = LpToggle::kOff;
  if (aux.configure(settings) == LpReturn::kError) return 0;
  if (aux.loadLp(std::move(aux_lp)) != LpReturn::kOk) return 0;
  if (aux.addRows(1, &cut_lower, &cut_upper, (LpIndex)cut_index.size(),
                  cut_start.data(), cut_index.data(),
                  cut_value.data()) != LpReturn::kOk)
    return 0;
  // The root basis with the cutoff row's slack basic.  Each minimisation
  // starts from the previous one's optimum.
  LpBasis basis;
  lp.getBasis(basis);
  if (basis.valid) {
    basis.row_status.push_back(LpBasisStatus::kBasic);
    aux.setBasis(basis);
  }
  // The LP as the proofs read it (column-wise, the cutoff row last).
  HighsLp proof_lp = aux.highs().getLp();
  proof_lp.ensureColwise();
  // The set-up of one LP, which the LP's own work does not count.
  const double setup =
      kRootDualBoundsSetupTicksPerEntry *
      double(proof_lp.a_matrix_.numNz() + proof_lp.num_row_ +
             proof_lp.num_col_);

  // The pass ends once the LPs since the last raise at a violated pair (or
  // since the start) have taken kRootDualBoundsStallUnits times its unit,
  // set-up included.  The satisfied pairs' duals run only after such a
  // raise: where the cutoff raises no violated pair's dual, it is too loose
  // for the others to matter.
  const double stall_work = kRootDualBoundsStallUnits * unit;
  double since_raise = 0.0, spent = 0.0;
  HighsInt raised = 0, raised_violated = 0, solves = 0, skipped = 0,
           refused = 0;
  Highs& h = aux.highs();
  const double time_limit = mipsolver.options_mip_->time_limit;
  std::vector<uint8_t> known_at_lower(cols.size(), 0);
  std::vector<double> y, d;
  for (size_t c = 0; c < cols.size(); ++c) {
    const HighsInt j = cols[c];
    if (known_at_lower[c]) {
      ++skipped;
      continue;
    }
    // An LP whose set-up alone uses up what is left of the allowance is
    // not started.
    if (since_raise + setup >= stall_work ||
        mipsolver.timer_.read() >= time_limit ||
        (!violated[c] && raised_violated == 0))
      break;
    const double one = 1.0, zero = 0.0;
    h.changeColsCost(1, &j, &one);
    LpSolveRequest request;
    const double effort_before = aux.effort();
    request.work_deadline =
        effort_before + std::max(0.0, stall_work - since_raise - setup);
    if (time_limit < kHighsInf)
      request.time_limit =
          std::max(0.0, time_limit - mipsolver.timer_.read());
    LpSolveResult result;
    const LpReturn rs = aux.solve(request, result);
    ++solves;
    h.changeColsCost(1, &j, &zero);
    const double w = aux.effort() - effort_before + setup;
    counters_.solve_work.root_bounds += setup;
    since_raise += w;
    spent += w;
    root_dual_bounds_stats_.lp_work.push_back(w);
    // The root LP with the cutoff row is infeasible: nothing improves.
    if (rs != LpReturn::kError && result.status == LpStatus::kInfeasible)
      break;
    if (rs == LpReturn::kError || result.status != LpStatus::kOptimal)
      continue;
    // The optimum is a known point: every later candidate at its lower
    // bound there is skipped.
    if (result.max_primal_infeasibility <= feastol) {
      const std::vector<double>& xa = aux.colValues();
      for (size_t c2 = c + 1; c2 < cols.size(); ++c2)
        if (!known_at_lower[c2] && atLower(cols[c2], xa[cols[c2]]))
          known_at_lower[c2] = 1;
    }
    // The bound is the one the LP's row duals prove over the rows' sides
    // and the domain's column bounds, less the feasibility tolerance.
    const double v = beers::bnb::proofLowerBound(
        proof_lp, j, aux.rowDuals(),
        mipsolver.options_mip_->dual_feasibility_tolerance, y, d);
    if (!(v > -kHighsInf)) ++refused;
    const double newlb = v - feastol * std::max(1.0, std::fabs(v));
    const double oldlb = dom.col_lower_[j];
    const bool raise = v > -kHighsInf &&
        newlb > oldlb + feastol * std::max(1.0, std::fabs(oldlb));
    if (!raise) continue;
    dom.changeBound({std::min(newlb, dom.col_upper_[j]), j,
                     HighsBoundType::kLower},
                    VariableDomain::Reason::unspecified());
    ++raised;
    if (violated[c]) {
      ++raised_violated;
      since_raise = 0.0;
    }
  }
  root_dual_bounds_stats_.candidates = (HighsInt)cols.size();
  root_dual_bounds_stats_.solves = solves;
  root_dual_bounds_stats_.skipped = skipped;
  root_dual_bounds_stats_.raised = raised;
  root_dual_bounds_stats_.refused = refused;
  root_dual_bounds_stats_.violated =
      (HighsInt)std::count(violated.begin(), violated.end(), 1);
  root_dual_bounds_stats_.raised_violated = raised_violated;
  if (beers::util::beers_verbose())
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "Root dual lower bounds%s: %d candidates (%d at violated "
                 "pairs), %d LPs, %d skipped at a known point, %d proofs "
                 "refused for an infinite bound, %d raised (%d at violated "
                 "pairs), work %.0f (unit %.0f)\n",
                 after_cuts ? " after the cut loop" : "",
                 (int)cols.size(), (int)root_dual_bounds_stats_.violated,
                 (int)solves, (int)skipped, (int)refused, (int)raised,
                 (int)raised_violated, spent, unit);
  return raised;
}
