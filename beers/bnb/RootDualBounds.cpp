// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The root's dual lower bounds under the incumbent's cutoff
// (BranchAndBoundData::rootPairDualLowerBounds; docs:
// lambda_bound_tightening.md, "Lower bounds under the cutoff at the root").
#include <algorithm>
#include <cmath>
#include <vector>

#include "beers/bnb/BranchAndBound.h"
#include "beers/bnb/BranchAndBoundData.h"
#include "beers/bnb/LpRelaxation.h"
#include "beers/bnb/VariableDomain.h"
#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/util/env_flag.hpp"

HighsInt BranchAndBoundData::rootPairDualLowerBounds() {
  if (mipsolver.submip || root_dual_bounds_done_ ||
      !mipsolver.options_mip_->bilevel_root_dual_bounds ||
      !(upper_limit < kHighsInf))
    return 0;
  const auto& bilevel = mipsolver.model_->bilevel_;
  if (!bilevel.hasComplementarityPairs()) return 0;
  LpRelaxation& lp = getLp();
  if (!lp.scaledOptimal(lp.getStatus())) return 0;
  // A root LP at the cutoff is pruned: nothing to tighten.
  if (lp.getObjective() >= upper_limit - feastol) return 0;
  VariableDomain& dom = getDomain();
  if (dom.infeasible()) return 0;
  const HighsInt ncol = lp.numCols();
  const HighsInt nmodel = std::min(ncol, mipsolver.numCol());
  const std::vector<double>& x = lp.colValues();
  // The dual side of every pair whose root value lies above its lower
  // bound: there the minimum can raise the bound.  At its bound the root
  // point already attains it.
  auto above = [&](HighsInt j) {
    const double lb = dom.col_lower_[j];
    return x[j] > lb + feastol * std::max(1.0, std::fabs(lb));
  };
  std::vector<HighsInt> cols;
  auto consider = [&](HighsInt j) {
    if (j >= 0 && j < nmodel && !mipsolver.isColIntegral(j) &&
        dom.col_lower_[j] < dom.col_upper_[j] && above(j))
      cols.push_back(j);
  };
  for (const auto& p : bilevel.pairs) consider(p.second);
  for (const auto& rp : bilevel.row_pairs) consider(rp.second);
  std::sort(cols.begin(), cols.end());
  cols.erase(std::unique(cols.begin(), cols.end()), cols.end());
  if (cols.empty()) return 0;

  root_dual_bounds_done_ = true;

  // The root LP with a zero objective and the cutoff row c^T x <= U.
  HighsLp aux_lp;
  lp.exportLp(aux_lp);
  std::vector<LpIndex> cut_start{0}, cut_index;
  std::vector<double> cut_value;
  for (HighsInt j = 0; j < aux_lp.num_col_; ++j)
    if (aux_lp.col_cost_[j] != 0.0) {
      cut_index.push_back((LpIndex)j);
      cut_value.push_back(aux_lp.col_cost_[j]);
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
  // The root basis with the cutoff row's slack basic: primal feasible
  // (the root point satisfies the cutoff).  Each minimisation starts from
  // the previous one's optimum.
  LpBasis basis;
  lp.getBasis(basis);
  if (basis.valid) {
    basis.row_status.push_back(LpBasisStatus::kBasic);
    aux.setBasis(basis);
  }

  // The work of all the minimisations: at most the solve's work so far.
  const double budget = solveWork().total();
  const double effort0 = aux.effort();
  const double deadline = effort0 + budget;
  HighsInt raised = 0;
  Highs& h = aux.highs();
  HighsInt solves = 0;
  const double time_limit = mipsolver.options_mip_->time_limit;
  // A run of LPs without a raise ends the pass, as in the probe pass: the
  // work of an LP does not count its set-up on a large model, and the
  // columns past such a run rarely move.
  const size_t stall_limit = complProbeStallLimit(cols.size());
  size_t misses = 0;
  for (const HighsInt j : cols) {
    if (aux.effort() >= deadline || mipsolver.timer_.read() >= time_limit ||
        misses >= stall_limit)
      break;
    ++misses;
    const double one = 1.0, zero = 0.0;
    h.changeColsCost(1, &j, &one);
    LpSolveRequest request;
    request.work_deadline = deadline;
    if (time_limit < kHighsInf)
      request.time_limit =
          std::max(0.0, time_limit - mipsolver.timer_.read());
    LpSolveResult result;
    const LpReturn rs = aux.solve(request, result);
    ++solves;
    h.changeColsCost(1, &j, &zero);
    // The root LP with the cutoff row is infeasible: nothing improves.
    if (rs != LpReturn::kError && result.status == LpStatus::kInfeasible)
      break;
    // The minimum is a lower bound by its dual: an answer whose dual is
    // not feasible proves nothing.
    if (rs == LpReturn::kError || result.status != LpStatus::kOptimal ||
        !(result.max_dual_infeasibility <=
          mipsolver.options_mip_->dual_feasibility_tolerance))
      continue;
    // The minimum less the feasibility tolerance.
    const double v = result.objective;
    const double newlb = v - feastol * std::max(1.0, std::fabs(v));
    const double oldlb = dom.col_lower_[j];
    if (!(newlb > oldlb + feastol * std::max(1.0, std::fabs(oldlb)))) continue;
    dom.changeBound({std::min(newlb, dom.col_upper_[j]), j,
                     HighsBoundType::kLower},
                    VariableDomain::Reason::unspecified());
    ++raised;
    misses = 0;
  }
  if (beers::util::beers_verbose())
    highsLogUser(mipsolver.options_mip_->log_options, HighsLogType::kInfo,
                 "Root dual lower bounds: %d candidates, %d LPs, %d raised, "
                 "work %.0f of %.0f\n",
                 (int)cols.size(), (int)solves, (int)raised,
                 aux.effort() - effort0, budget);
  return raised;
}
