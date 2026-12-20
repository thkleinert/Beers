// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The engine's routes (BeersLpRoutes) over a test double of their host: a
// small LP held in memory, a basis store, an identity reduction standing in
// for the LP presolve, and a work clock.  The cold route and the node route
// are driven through it on their main paths (a cold solve with the
// reduction off and on, a reduction that drops a fixed column, an
// infeasible LP with the reduction off and on, a work stop, a warm
// re-solve, row and column events, a basis set from outside, an iterate
// saved and restored),
// and the three owners of an engine-status switch are pinned case by case:
// the simplex solver's own engine (BeersSimplexOwnEngine::answered and
// modelStatusOfEngine), the node route (its answer of an engine result) and
// the cleanup lane (its answer and whether it answers).
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "beers/lp/DualSimplex.h"
#include "beers/lp_iface/BeersHighsConversions.h"
#include "beers/lp_iface/BeersLpColdRoute.h"
#include "beers/lp_iface/BeersLpRoute.h"
#include "beers/lp_iface/BeersLpRoutes.h"
#include "beers/lp_iface/BeersSimplexOwnEngine.h"
#include "beers/lp_iface/LpSolverTypes.h"

#include "TestUtil.hpp"

namespace {

using beers_test::quiet::check;

// The host: the LP (a minimisation, column-wise), the basis store, the
// reduction service (the reduced LP is the LP itself) and the work clock,
// with counters of the calls the routes make.
class FakeHost final : public BeersLpRouteHost {
 public:
  explicit FakeHost(const LpModel& model) : model_(model) {}
  LpModel& model() { return model_; }
  double clock = 0;
  bool reduces = true;
  int reductions = 0, expansions = 0, releases = 0, clears = 0;
  int basis_sets = 0, expansion_errors = 0;

  LpIndex numCols() const override { return model_.num_col; }
  LpIndex numRows() const override { return model_.num_row; }
  LpSense objectiveSense() const override { return model_.sense; }
  LpCount numNonzeros() const override { return LpCount(model_.a_value.size()); }
  const double* colCostData() const override { return model_.col_cost.data(); }
  const double* colLowerData() const override { return model_.col_lower.data(); }
  const double* colUpperData() const override { return model_.col_upper.data(); }
  const double* rowLowerData() const override { return model_.row_lower.data(); }
  const double* rowUpperData() const override { return model_.row_upper.data(); }
  LpReturn getModel(LpModel& model) const override {
    model = model_;
    return LpReturn::kOk;
  }
  LpSolveDefaults solveDefaults() const override {
    LpSolveDefaults d;
    d.primal_feasibility_tolerance = 1e-7;
    d.dual_feasibility_tolerance = 1e-7;
    d.presolve = LpToggle::kOff;
    return d;
  }
  LpMethod resolvedMethod(LpMethod method) const override {
    return method == LpMethod::kDefault ? LpMethod::kDualSimplex : method;
  }
  bool nativeSolveRequired() const override { return false; }
  int nativeStatusCode(LpStatus status) const override {
    return kCodeBase + int(status);
  }
  BeersLpSource kind() const override { return BeersLpSource::kDefault; }
  bool basisValid() const override { return basis_.valid; }
  LpReturn getBasis(LpBasis& basis) const override {
    basis = basis_;
    return LpReturn::kOk;
  }
  LpReturn setBasis(const LpBasis& basis) override {
    if (basis.valid && (basis.col_status.size() != size_t(model_.num_col) ||
                        basis.row_status.size() != size_t(model_.num_row)))
      return LpReturn::kError;
    ++basis_sets;
    basis_ = basis;
    return LpReturn::kOk;
  }
  bool reducesModels() const override { return reduces; }
  // The reduction drops the fixed columns (their value moves into the
  // offset and the row bounds); expandReduced puts them back nonbasic at
  // their value, the other columns' statuses and values at their original
  // indices.  A reduced basis or vector of the wrong size is refused and
  // counted.
  LpReturn reduceModel(double /*time_limit*/, LpReduction& reduction) override {
    ++reductions;
    reduction = LpReduction();
    kept_.clear();
    LpModel& r = reduction.model;
    r.num_row = model_.num_row;
    r.offset = model_.offset;
    r.row_lower = model_.row_lower;
    r.row_upper = model_.row_upper;
    r.a_start.push_back(0);
    for (LpIndex j = 0; j < model_.num_col; ++j) {
      const LpIndex b = model_.a_start[size_t(j)], e = model_.a_start[size_t(j) + 1];
      if (model_.col_lower[size_t(j)] == model_.col_upper[size_t(j)]) {
        const double v = model_.col_lower[size_t(j)];
        r.offset += model_.col_cost[size_t(j)] * v;
        for (LpIndex k = b; k < e; ++k) {
          const size_t i = size_t(model_.a_index[size_t(k)]);
          if (r.row_lower[i] > -kLpInf) r.row_lower[i] -= model_.a_value[size_t(k)] * v;
          if (r.row_upper[i] < kLpInf) r.row_upper[i] -= model_.a_value[size_t(k)] * v;
        }
        continue;
      }
      kept_.push_back(j);
      r.col_cost.push_back(model_.col_cost[size_t(j)]);
      r.col_lower.push_back(model_.col_lower[size_t(j)]);
      r.col_upper.push_back(model_.col_upper[size_t(j)]);
      for (LpIndex k = b; k < e; ++k) {
        r.a_index.push_back(model_.a_index[size_t(k)]);
        r.a_value.push_back(model_.a_value[size_t(k)]);
      }
      r.a_start.push_back(LpIndex(r.a_index.size()));
    }
    r.num_col = LpIndex(kept_.size());
    reduction.changed = true;
    reduction.decided = LpStatus::kNotSolved;
    return LpReturn::kOk;
  }
  LpReturn expandReduced(const LpBasis& reduced_basis,
                         const std::vector<double>& col_value_reduced,
                         const std::vector<double>& /*col_dual_reduced*/,
                         const std::vector<double>& /*row_dual_reduced*/,
                         LpBasis& basis,
                         std::vector<double>& col_value) override {
    ++expansions;
    if (reduced_basis.col_status.size() != kept_.size() ||
        col_value_reduced.size() != kept_.size() ||
        reduced_basis.row_status.size() != size_t(model_.num_row)) {
      ++expansion_errors;
      return LpReturn::kError;
    }
    basis = LpBasis();
    basis.valid = true;
    basis.exact = true;
    basis.col_status.assign(size_t(model_.num_col), LpBasisStatus::kLower);
    col_value.assign(size_t(model_.num_col), 0.0);
    for (LpIndex j = 0; j < model_.num_col; ++j)
      col_value[size_t(j)] = model_.col_lower[size_t(j)];
    for (size_t k = 0; k < kept_.size(); ++k) {
      basis.col_status[size_t(kept_[k])] = reduced_basis.col_status[k];
      col_value[size_t(kept_[k])] = col_value_reduced[k];
    }
    basis.row_status = reduced_basis.row_status;
    return LpReturn::kOk;
  }
  void releaseReduction() override { ++releases; }
  void clearSolverState() override {
    ++clears;
    basis_ = LpBasis();
  }
  // The host's own edits of its LP (the routes are told around them).
  void addRow(const std::vector<LpIndex>& cols,
              const std::vector<double>& values, double lower, double upper) {
    LpModel m;
    m.num_col = model_.num_col;
    m.num_row = model_.num_row + 1;
    m.sense = model_.sense;
    m.offset = model_.offset;
    m.col_cost = model_.col_cost;
    m.col_lower = model_.col_lower;
    m.col_upper = model_.col_upper;
    m.row_lower = model_.row_lower;
    m.row_upper = model_.row_upper;
    m.row_lower.push_back(lower);
    m.row_upper.push_back(upper);
    m.a_start.push_back(0);
    for (LpIndex j = 0; j < model_.num_col; ++j) {
      for (LpIndex k = model_.a_start[size_t(j)]; k < model_.a_start[size_t(j) + 1]; ++k) {
        m.a_index.push_back(model_.a_index[size_t(k)]);
        m.a_value.push_back(model_.a_value[size_t(k)]);
      }
      for (size_t a = 0; a < cols.size(); ++a)
        if (cols[a] == j) {
          m.a_index.push_back(model_.num_row);
          m.a_value.push_back(values[a]);
        }
      m.a_start.push_back(LpIndex(m.a_index.size()));
    }
    model_ = m;
  }
  void addColumn(double cost, double lower, double upper,
                 const std::vector<LpIndex>& rows,
                 const std::vector<double>& values) {
    ++model_.num_col;
    model_.col_cost.push_back(cost);
    model_.col_lower.push_back(lower);
    model_.col_upper.push_back(upper);
    for (size_t a = 0; a < rows.size(); ++a) {
      model_.a_index.push_back(rows[a]);
      model_.a_value.push_back(values[a]);
    }
    model_.a_start.push_back(LpIndex(model_.a_index.size()));
  }
  double effort() const override { return clock; }
  void chargeEngine(double effort) override { clock += effort; }

  static constexpr int kCodeBase = 100;

 private:
  LpModel model_;
  LpBasis basis_;
  std::vector<LpIndex> kept_;  // the reduced LP's columns (original indices)
};

// min x0 + 2 x1, x0 + x1 >= 2 + shift, x0 - x1 <= 1, x in [0, 10]: the
// optimum x = (1.5, 0.5), objective 2.5 (shift 0); with x0 <= 1, x = (1, 1),
// objective 3; with shift 19 the LP is infeasible.
LpModel smallLp(double shift = 0) {
  LpModel md;
  md.num_col = 2;
  md.num_row = 2;
  md.col_cost = {1, 2};
  md.col_lower = {0, 0};
  md.col_upper = {10, 10};
  md.row_lower = {2 + shift, -kLpInf};
  md.row_upper = {kLpInf, 1};
  md.a_start = {0, 2, 4};
  md.a_index = {0, 1, 0, 1};
  md.a_value = {1, 1, 1, -1};
  return md;
}

LpSolveRequest coldRequest(LpToggle presolve) {
  LpSolveRequest r;
  r.method = LpMethod::kDualSimplex;
  r.presolve = presolve;
  r.hints = kLpHintColdStart | kLpHintMipTree;
  return r;
}

LpSolveRequest warmRequest(uint32_t hints = kLpHintMipTree) {
  LpSolveRequest r;
  r.start = LpStart::kWarm;
  r.method = LpMethod::kDualSimplex;
  r.presolve = LpToggle::kOff;
  r.hints = hints;
  return r;
}

BeersLpRoutes::Outcome solve(BeersLpRoutes& routes, FakeHost& host,
                             const LpSolveRequest& request,
                             LpSolveResult& result,
                             double work_stop = kLpInf) {
  BeersLpRoutes::HostSolve host_solve;
  (void)host;
  return routes.solve(request, work_stop, result, host_solve);
}

double objective(const BeersLpRoutes& routes) {
  double value = kLpInf;
  return routes.objectiveValue(value) ? value : kLpInf;
}

// ---- The cold route and the node route through the host ----------------

void testColdSolve(LpToggle presolve) {
  const std::string tag =
      std::string("cold solve, reduction ") + (presolve == LpToggle::kOn ? "on" : "off");
  FakeHost host(smallLp());
  BeersLpRoutes routes(host);
  LpSolveResult result;
  const BeersLpRoutes::Outcome outcome =
      solve(routes, host, coldRequest(presolve), result);
  check(outcome == BeersLpRoutes::Outcome::kAnswered &&
            result.status == LpStatus::kOptimal &&
            result.route == LpSolveRoute::kSpecialised,
        tag + ": answered Optimal (" + lpStatusToString(result.status) + ")");
  check(result.native_status == FakeHost::kCodeBase + int(LpStatus::kOptimal),
        tag + ": the host's native code");
  check(std::fabs(result.objective - 2.5) <= 1e-9 &&
            std::fabs(objective(routes) - 2.5) <= 1e-9,
        tag + ": objective 2.5");
  const std::vector<double>* x = routes.vector(0);
  check(x && x->size() == 2 && std::fabs((*x)[0] - 1.5) <= 1e-9 &&
            std::fabs((*x)[1] - 0.5) <= 1e-9,
        tag + ": x = (1.5, 0.5)");
  check(routes.hasLive() && routes.holdsBasis(), tag + ": live state");
  const BeersLpColdStats& cs = routes.coldStats();
  check(cs.solves == 1 && cs.accepted == 1, tag + ": cold route counters");
  if (presolve == LpToggle::kOn) {
    check(host.reductions == 1 && host.expansions == 1 && host.releases >= 1 &&
              cs.reductions == 1 && cs.reduced_optimal == 1,
          tag + ": the reduction, the reduced optimum and its expansion");
    check(host.basis_sets >= 1, tag + ": the postsolved basis went to the host");
  } else {
    check(host.reductions == 0 && host.expansions == 0 && cs.reductions == 0,
          tag + ": no reduction");
  }

  // ---- Warm re-solve on the node route: x0 <= 1 ----
  const int64_t accepted = routes.nodeStats().accepted;
  const int64_t warm = routes.nodeStats().warm;
  host.model().col_upper[0] = 1;
  const LpIndex col = 0;
  routes.noteBoundEdits(true, 1, &col);
  LpSolveResult again;
  check(solve(routes, host, warmRequest(), again) ==
                BeersLpRoutes::Outcome::kAnswered &&
            again.status == LpStatus::kOptimal &&
            std::fabs(again.objective - 3) <= 1e-9,
        tag + ": warm re-solve Optimal at 3 (" + lpStatusToString(again.status) +
            ")");
  check(routes.nodeStats().accepted == accepted + 1 &&
            routes.nodeStats().warm == warm + 1,
        tag + ": the warm re-solve was the node route's");
  check(routes.coldStats().solves == 1, tag + ": the cold route ran once");
}

// A reduction that removes something: a fixed column first in the LP
// (xf = 1, cost 3, in the first row), so the reduced LP's columns are the
// original columns 1 and 2.  min 3 xf + x0 + 2 x1, xf + x0 + x1 >= 2,
// x0 - x1 <= 1: x = (1, 1, 0), objective 4.  The postsolved basis is the
// optimal one only when expandReduced puts every status at its original
// index, so the clean-up solve from it takes no pivot.
void testFixedColumnReduction() {
  LpModel md;
  md.num_col = 3;
  md.num_row = 2;
  md.col_cost = {3, 1, 2};
  md.col_lower = {1, 0, 0};
  md.col_upper = {1, 10, 10};
  md.row_lower = {2, -kLpInf};
  md.row_upper = {kLpInf, 1};
  md.a_start = {0, 1, 3, 5};
  md.a_index = {0, 0, 1, 0, 1};
  md.a_value = {1, 1, 1, 1, -1};
  FakeHost host(md);
  BeersLpRoutes routes(host);
  LpSolveResult result;
  check(solve(routes, host, coldRequest(LpToggle::kOn), result) ==
                BeersLpRoutes::Outcome::kAnswered &&
            result.status == LpStatus::kOptimal &&
            std::fabs(result.objective - 4) <= 1e-9,
        std::string("fixed column: Optimal at 4 (") +
            lpStatusToString(result.status) + ", " +
            std::to_string(result.objective) + ")");
  const std::vector<double>* x = routes.vector(0);
  check(x && x->size() == 3 && (*x)[0] == 1 && std::fabs((*x)[1] - 1) <= 1e-9 &&
            std::fabs((*x)[2]) <= 1e-9,
        "fixed column: x = (1, 1, 0)");
  const BeersLpColdStats& cs = routes.coldStats();
  check(host.reductions == 1 && host.expansions == 1 &&
            host.expansion_errors == 0 && cs.reduced_optimal == 1,
        "fixed column: one reduction expanded");
  check(cs.cleanup_iterations == 0,
        "fixed column: the postsolved basis is optimal (clean-up pivots " +
            std::to_string(cs.cleanup_iterations) + ")");
}

// Row and column events on the node route's loaded workspace, a basis set
// from outside, and an iterate saved and restored, each followed by a
// warm re-solve.
void testEventsBasesIterates() {
  FakeHost host(smallLp());
  BeersLpRoutes routes(host);
  LpSolveResult result;
  check(solve(routes, host, coldRequest(LpToggle::kOff), result) ==
            BeersLpRoutes::Outcome::kAnswered,
        "events: the first solve");
  auto warmSolve = [&](double want, const std::string& tag) {
    LpSolveResult r;
    const BeersLpRoutes::Outcome o = solve(routes, host, warmRequest(), r);
    check(o == BeersLpRoutes::Outcome::kAnswered &&
              r.status == LpStatus::kOptimal &&
              std::fabs(r.objective - want) <= 1e-9,
          tag + ": warm re-solve Optimal at " + std::to_string(want) + " (" +
              lpStatusToString(r.status) + ", " + std::to_string(r.objective) +
              ")");
  };
  // ---- A row x0 <= 1.2, taken in place: objective 2.8 ----
  {
    const LpIndex start[2] = {0, 1};
    const LpIndex index[1] = {0};
    const double value[1] = {1}, lower[1] = {-kLpInf}, upper[1] = {1.2};
    const bool engine = routes.beforeRowAdd(true, host.numRows(), host.numCols());
    host.addRow({0}, {1}, -kLpInf, 1.2);
    routes.afterRowAdd(engine, true, 1, lower, upper, 1, start, index, value);
    check(engine && routes.nodeStats().rows_appended == 1 &&
              routes.nodeStats().row_event_drops == 0 && routes.hasLive(),
          "row add: appended in place");
    warmSolve(2.8, "row add");
  }
  // ---- A row the host refuses: the event drops the engine state ----
  {
    const LpIndex start[2] = {0, 1};
    const LpIndex index[1] = {1};
    const double value[1] = {1}, lower[1] = {-kLpInf}, upper[1] = {5};
    const int64_t drops = routes.nodeStats().drops_row_add;
    const bool engine = routes.beforeRowAdd(true, host.numRows(), host.numCols());
    routes.afterRowAdd(engine, false, 1, lower, upper, 1, start, index, value);
    check(engine && routes.nodeStats().row_event_drops == 1 &&
              routes.nodeStats().drops_row_add == drops + 1 &&
              !routes.hasLive(),
          "row add refused: one event drop, the engine state gone");
    check(host.basisValid(), "row add refused: the basis went to the host");
    warmSolve(2.8, "row add refused");
  }
  // ---- A column x2 in [0, 1], cost 0.5, in the first row: objective 1.5 ----
  {
    LpBasis carried;
    const double lower[1] = {0}, upper[1] = {1};
    const bool engine =
        routes.beforeColAdd(true, host.numRows(), host.numCols(), carried);
    host.addColumn(0.5, 0, 1, {0}, {1});
    routes.afterColAdd(engine, true, carried, 1, lower, upper);
    check(engine && routes.nodeStats().col_add_events == 1 &&
              routes.nodeStats().cols_appended == 1,
          "column add: the basis carried across");
    warmSolve(1.5, "column add");
  }
  // ---- setBasis of a basis the routes handed out ----
  {
    LpBasis held;
    routes.getBasis(held);
    const LpIndex col = 2;
    host.model().col_upper[2] = 0;
    routes.noteBoundEdits(true, 1, &col);
    warmSolve(2.8, "x2 <= 0");
    host.model().col_upper[2] = 1;
    routes.noteBoundEdits(true, 1, &col);
    auto taken = [&] {
      const BeersLpNodeStats& s = routes.nodeStats();
      return s.hit_self + s.hit_tag + s.hit_same + s.hit_hash + s.cold_restores;
    };
    const int64_t before = taken();
    check(routes.setBasis(held) && taken() == before + 1,
          "setBasis: the node route took the handed-out basis");
    warmSolve(1.5, "setBasis");
  }
  // ---- An iterate saved and restored ----
  {
    check(routes.saveIterate() && routes.hintedIterateSaved(),
          "iterate: saved");
    const std::vector<double> saved_x = *routes.vector(0);
    const LpIndex col = 2;
    host.model().col_upper[2] = 0;
    routes.noteBoundEdits(true, 1, &col);
    warmSolve(2.8, "iterate: x2 <= 0");
    check(routes.restoreIterate(), "iterate: restored");
    BeersLpRoutes::AnswerFlags flags;
    routes.answerFlags(flags);
    check(flags.stale && routes.vector(0) && *routes.vector(0) == saved_x,
          "iterate: the restored state's values, marked stale");
    host.model().col_upper[2] = 1;
    routes.noteBoundEdits(true, 1, &col);
    warmSolve(1.5, "iterate");
  }
}

void testInfeasible() {
  for (const LpToggle presolve : {LpToggle::kOff, LpToggle::kOn}) {
    const std::string tag = std::string("infeasible, reduction ") +
                            (presolve == LpToggle::kOn ? "on" : "off");
    FakeHost host(smallLp(19));
    BeersLpRoutes routes(host);
    LpSolveResult result;
    check(solve(routes, host, coldRequest(presolve), result) ==
                  BeersLpRoutes::Outcome::kAnswered &&
              result.status == LpStatus::kInfeasible,
          tag + ": answered Infeasible (" + lpStatusToString(result.status) + ")");
    check(result.native_status ==
              FakeHost::kCodeBase + int(LpStatus::kInfeasible),
          tag + ": the host's native code");
    // Off: the engine's answer on the original LP, with its Farkas ray.
    // On: the reduced LP's infeasibility, answered without a basis and
    // without a ray (as the host's presolved solve answers it).
    bool has_ray = false;
    LpSparseVector ray;
    if (presolve == LpToggle::kOff) {
      check(routes.getFarkasRay(has_ray, ray) && has_ray,
            tag + ": the answer has a Farkas ray");
    } else {
      check(routes.coldStats().reduced_infeasible == 1 && !routes.hasLive() &&
                !result.basis_valid,
            tag + ": answered from the reduced LP without a basis");
      check(!routes.getFarkasRay(has_ray, ray) || !has_ray,
            tag + ": no ray");
    }
  }
}

void testWorkStop() {
  // An auxiliary LP's first solve that arrives with its work spent: the
  // cold route answers the work limit without a solve.
  {
    FakeHost host(smallLp());
    host.clock = 5;
    BeersLpRoutes routes(host);
    LpSolveRequest r;
    r.method = LpMethod::kDualSimplex;
    r.hints = kLpHintAuxiliary;
    r.work_limit = 1;
    LpSolveResult result;
    check(solve(routes, host, r, result, host.clock) ==
                  BeersLpRoutes::Outcome::kAnswered &&
              result.status == LpStatus::kWorkLimit,
          std::string("work stop: answered the work limit (") +
              lpStatusToString(result.status) + ")");
    check(routes.coldStats().no_basis == 1 && !routes.hasLive(),
          "work stop: answered without a basis");
    check(host.reductions == 0, "work stop: no reduction");
  }
  // A work-limited first solve that is not an auxiliary LP's: not the
  // cold route's; the host solves it.
  {
    FakeHost host(smallLp());
    BeersLpRoutes routes(host);
    LpSolveRequest r = coldRequest(LpToggle::kOff);
    r.work_limit = 1;
    LpSolveResult result;
    check(solve(routes, host, r, result, host.clock + 1) ==
              BeersLpRoutes::Outcome::kNotTaken,
          "work stop: a work-limited cold solve is the host's");
  }
}

// ---- The engine-status switches ------------------------------------------

using beers::lp::Status;

struct EngineCase {
  Status status;
  bool has_ray = false, internal_cap = false, work_stop = false;
  bool bound = true;
};

std::string name(const EngineCase& e) {
  std::string s = beers::lp::statusName(e.status);
  if (e.has_ray) s += "+ray";
  if (e.internal_cap) s += "+internal cap";
  if (e.work_stop) s += "+work stop";
  if (!e.bound) s += "+no bound";
  return s;
}

beers::lp::Result resultOf(const EngineCase& e) {
  beers::lp::Result res;
  res.status = e.status;
  res.hasRay = e.has_ray;
  res.internalCap = e.internal_cap;
  res.workStop = e.work_stop;
  res.objective = 7.0;
  res.objectiveIsBound = e.bound;
  res.iterations = 3;
  return res;
}

// The simplex solver's own engine: whether it reports the answer, and the
// model status it reports.
void testOwnEngineStatuses() {
  struct Case {
    EngineCase engine;
    bool answered;
    HighsModelStatus model_status;
  };
  const Case cases[] = {
      {{Status::kOptimal}, true, HighsModelStatus::kOptimal},
      {{Status::kCutoff}, true, HighsModelStatus::kObjectiveBound},
      {{Status::kInfeasible, true}, true, HighsModelStatus::kInfeasible},
      {{Status::kInfeasible}, false, HighsModelStatus::kInfeasible},
      {{Status::kIterationLimit}, true, HighsModelStatus::kIterationLimit},
      {{Status::kIterationLimit, false, true}, false,
       HighsModelStatus::kIterationLimit},
      {{Status::kTimeLimit}, true, HighsModelStatus::kTimeLimit},
      {{Status::kUnbounded}, true, HighsModelStatus::kUnbounded},
      {{Status::kInterrupted}, true, HighsModelStatus::kInterrupt},
      {{Status::kUnreliable}, false, HighsModelStatus::kUnknown},
      {{Status::kNotSolved}, false, HighsModelStatus::kUnknown},
  };
  for (const Case& c : cases) {
    const beers::lp::Result res = resultOf(c.engine);
    check(BeersSimplexOwnEngine::answered(res) == c.answered,
          "own engine " + name(c.engine) + ": answered");
    check(lp_iface_conversions::modelStatusOfEngine(res.status) ==
              c.model_status,
          "own engine " + name(c.engine) + ": model status");
  }
}

// The answer fields a route gives an engine result.
struct Answer {
  LpStatus status;
  int native;  // the host's code of this status; -1: -1 itself
  LpSolutionStatus primal, dual;
  bool objective_kept;  // else the trivial bound (-inf: a minimisation)
};

void checkAnswer(const std::string& tag, const LpSolveResult& r,
                 const Answer& want) {
  check(r.status == want.status, tag + ": status " + lpStatusToString(r.status));
  check(r.native_status == want.native, tag + ": native code " +
                                            std::to_string(r.native_status));
  check(r.primal_status == want.primal, tag + ": primal status");
  check(r.dual_status == want.dual, tag + ": dual status");
  check(r.objective == (want.objective_kept ? 7.0 : -kLpInf),
        tag + ": objective " + std::to_string(r.objective));
  check(r.call_status == LpReturn::kOk && r.simplex_iterations == 3,
        tag + ": call status and iterations");
}

int code(LpStatus status) { return FakeHost::kCodeBase + int(status); }

// The node route: Infeasible without a ray test, the dual status Feasible
// except for Unbounded, kError with native code -1 for the rest, and the
// trivial bound whenever the engine's objective is no bound.
void testNodeRouteStatuses() {
  FakeHost host(smallLp());
  BeersLpRoutes routes(host);
  LpSolveResult result;
  check(solve(routes, host, coldRequest(LpToggle::kOff), result) ==
            BeersLpRoutes::Outcome::kAnswered,
        "node statuses: a live state to answer on");
  using S = LpSolutionStatus;
  struct Case {
    EngineCase engine;
    Answer answer;
  };
  const Case cases[] = {
      {{Status::kOptimal}, {LpStatus::kOptimal, code(LpStatus::kOptimal), S::kFeasible, S::kFeasible, true}},
      {{Status::kOptimal, false, false, false, false},
       {LpStatus::kOptimal, code(LpStatus::kOptimal), S::kFeasible, S::kFeasible, false}},
      {{Status::kCutoff}, {LpStatus::kObjectiveCutoff, code(LpStatus::kObjectiveCutoff), S::kNone, S::kFeasible, true}},
      {{Status::kInfeasible}, {LpStatus::kInfeasible, code(LpStatus::kInfeasible), S::kInfeasible, S::kFeasible, true}},
      {{Status::kInfeasible, false, false, false, false},
       {LpStatus::kInfeasible, code(LpStatus::kInfeasible), S::kInfeasible, S::kFeasible, false}},
      {{Status::kIterationLimit}, {LpStatus::kIterationLimit, code(LpStatus::kIterationLimit), S::kNone, S::kFeasible, true}},
      {{Status::kTimeLimit}, {LpStatus::kTimeLimit, code(LpStatus::kTimeLimit), S::kNone, S::kFeasible, true}},
      {{Status::kInterrupted}, {LpStatus::kInterrupted, code(LpStatus::kInterrupted), S::kNone, S::kFeasible, true}},
      {{Status::kUnbounded}, {LpStatus::kUnbounded, code(LpStatus::kUnbounded), S::kFeasible, S::kNone, true}},
      {{Status::kUnreliable}, {LpStatus::kError, -1, S::kNone, S::kFeasible, true}},
  };
  for (const Case& c : cases) {
    LpSolveResult r;
    const bool held = routes.nodeAnswerForTesting(resultOf(c.engine), r);
    check(held, "node route " + name(c.engine) + ": no live state");
    if (held) checkAnswer("node route " + name(c.engine), r, c.answer);
  }
}

// The cleanup lane: Infeasible only with a ray, a work stop kWorkLimit with
// the native code of an interrupt, the rest unanswered, the dual status
// Feasible for Optimal and Cutoff and Infeasible for Unbounded, and the
// engine's objective kept for Optimal and Unbounded.
void testCleanupLaneStatuses() {
  FakeHost host(smallLp());
  BeersLpRoutes routes(host);
  LpSolveResult result;
  LpSolveRequest request = warmRequest(kLpHintBilevelCleanup);
  check(solve(routes, host, request, result) ==
                BeersLpRoutes::Outcome::kAnswered &&
            result.status == LpStatus::kOptimal &&
            routes.cleanupStats().answered == 1,
        std::string("lane statuses: the lane answered its solve (") +
            lpStatusToString(result.status) + ")");
  request.hints |= kLpHintNoQualityMeasures;
  using S = LpSolutionStatus;
  struct Case {
    EngineCase engine;
    bool answered;
    Answer answer;
  };
  const Case cases[] = {
      {{Status::kOptimal}, true, {LpStatus::kOptimal, code(LpStatus::kOptimal), S::kFeasible, S::kFeasible, true}},
      {{Status::kOptimal, false, false, false, false}, true,
       {LpStatus::kOptimal, code(LpStatus::kOptimal), S::kFeasible, S::kFeasible, true}},
      {{Status::kCutoff}, true, {LpStatus::kObjectiveCutoff, code(LpStatus::kObjectiveCutoff), S::kNone, S::kFeasible, true}},
      {{Status::kCutoff, false, false, false, false}, true,
       {LpStatus::kObjectiveCutoff, code(LpStatus::kObjectiveCutoff), S::kNone, S::kFeasible, false}},
      {{Status::kInfeasible, true}, true, {LpStatus::kInfeasible, code(LpStatus::kInfeasible), S::kInfeasible, S::kNone, true}},
      {{Status::kInfeasible}, false, {LpStatus::kInfeasible, code(LpStatus::kInfeasible), S::kInfeasible, S::kNone, true}},
      {{Status::kIterationLimit}, true, {LpStatus::kIterationLimit, code(LpStatus::kIterationLimit), S::kNone, S::kNone, true}},
      {{Status::kIterationLimit, false, false, true}, true,
       {LpStatus::kWorkLimit, code(LpStatus::kInterrupted), S::kNone, S::kNone, true}},
      {{Status::kTimeLimit}, true, {LpStatus::kTimeLimit, code(LpStatus::kTimeLimit), S::kNone, S::kNone, true}},
      {{Status::kInterrupted}, true, {LpStatus::kInterrupted, code(LpStatus::kInterrupted), S::kNone, S::kNone, true}},
      {{Status::kUnbounded}, true, {LpStatus::kUnbounded, code(LpStatus::kUnbounded), S::kFeasible, S::kInfeasible, true}},
      {{Status::kUnbounded, false, false, false, false}, true,
       {LpStatus::kUnbounded, code(LpStatus::kUnbounded), S::kFeasible, S::kInfeasible, true}},
  };
  for (const Case& c : cases) {
    LpSolveResult r;
    const bool answered =
        routes.cleanupAnswerForTesting(request, resultOf(c.engine), r);
    check(answered == c.answered, "cleanup lane " + name(c.engine) + ": answered");
    checkAnswer("cleanup lane " + name(c.engine), r, c.answer);
  }
  LpSolveResult r;
  check(!routes.cleanupAnswerForTesting(request, resultOf({Status::kUnreliable}), r),
        "cleanup lane Unreliable: unanswered");
}

}  // namespace

int main() {
  testColdSolve(LpToggle::kOff);
  testColdSolve(LpToggle::kOn);
  testInfeasible();
  testFixedColumnReduction();
  testEventsBasesIterates();
  testWorkStop();
  testOwnEngineStatuses();
  testNodeRouteStatuses();
  testCleanupLaneStatuses();
  std::cout << "failures=" << beers_test::failures << '\n';
  return beers_test::failures ? 1 : 0;
}
