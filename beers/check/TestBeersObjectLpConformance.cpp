// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// An LP on its own solver object (BeersObjectLp): the LP-neutral conformance
// suite.
#include "BeersObjectLpTestSupport.hpp"

// ---- LP-neutral conformance suite -------------------------------------
// Every case below uses the neutral API only and runs over every LP
// compiled into the build.
// It asserts LP-independent truths -- optima, statuses, sign
// conventions, basis and tableau identities, limits -- not bitwise equality
// (bitwise equality with a raw Highs is tested in
// TestBeersObjectLpCalls.cpp and TestBeersObjectLpViews.cpp).

std::vector<BeersLpSource> conformanceBackends() {
  return {BeersLpSource::kDefault};
}

std::unique_ptr<BeersTestLp> conformanceSolver(BeersLpSource) {
  std::unique_ptr<BeersTestLp> be = makeTestLp(true);
  REQUIRE(be != nullptr);
  return be;
}

// Two ranged rows, one active at each end, a '>=' row and a second ranged
// row whose logicals are basic at the optimum, and a free row:
//   min -2x - y + z + 2w,  0 <= x, y, z, w <= 3
//   r0: 1 <= x + y <= 4   (optimum: at upper, nonbasic)
//   r1: 2 <= z + w <= 6   (optimum: at lower, nonbasic)
//   r2: x - z >= -1       (basic)
//   r3: x + y + z + w     (free, basic)
//   r4: -10 <= x - y <= 10 (basic)
// Unique primal (x, y, z, w) = (3, 1, 2, 0) and unique duals.
HighsLp ifaceRangedLp() {
  HighsLp lp;
  lp.num_col_ = 4;
  lp.num_row_ = 5;
  lp.col_cost_ = {-2.0, -1.0, 1.0, 2.0};
  lp.col_lower_ = {0.0, 0.0, 0.0, 0.0};
  lp.col_upper_ = {3.0, 3.0, 3.0, 3.0};
  lp.row_lower_ = {1.0, 2.0, -1.0, -kHighsInf, -10.0};
  lp.row_upper_ = {4.0, 6.0, kHighsInf, kHighsInf, 10.0};
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  // x: r0 r2 r3 r4; y: r0 r3 r4; z: r1 r2 r3; w: r1 r3
  lp.a_matrix_.start_ = {0, 4, 7, 10, 12};
  lp.a_matrix_.index_ = {0, 2, 3, 4, 0, 3, 4, 1, 2, 3, 1, 3};
  lp.a_matrix_.value_ = {1.0, 1.0, 1.0, 1.0, 1.0, 1.0, -1.0,
                         1.0, -1.0, 1.0, 1.0, 1.0};
  return lp;
}

// The same LP as a maximisation (costs negated): optimum 5.
HighsLp ifaceRangedMaxLp() {
  HighsLp lp = ifaceRangedLp();
  lp.sense_ = ObjSense::kMaximize;
  for (double& c : lp.col_cost_) c = -c;
  return lp;
}

// A fixture with its known status and, when optimal, its known optimum:
//  tiny        min x + y, x + y >= 1: 1.
//  avgas       -7.75, as the HiGHS tests pin it for this LP (Avgas.h;
//              TestLpOrientation.cpp, LP-orientation).
//  adlittle    2.2549496316e+05, 25fv47 5.5018458883e+03: the Netlib
//              readme (beers/check/lp_known_optima.txt).
//  rowkinds    min -x - 2 y + z with x - y = 0.5 and x + y + z <= 4: z = 0
//              (cost 1), x + y = 2 y + 0.5 <= 4 gives y = 1.75, x = 2.25:
//              -5.75.
//  ranged      the unique optimum (3, 1, 2, 0): -6 - 1 + 2 + 0 = -5; the
//              maximisation of the negated costs: 5.
struct ConformanceFixture {
  std::string name;
  HighsLp lp;
  LpStatus status;
  double optimum = 0;
};

const double kAdlittleOptimum = 2.2549496316e+05;

std::vector<ConformanceFixture> conformanceFixtures() {
  std::vector<ConformanceFixture> f;
  f.push_back({"tiny", ifaceTinyLp(), LpStatus::kOptimal, 1.0});
  f.push_back({"avgas", ifaceAvgasLp(), LpStatus::kOptimal, -7.75});
  f.push_back({"adlittle", ifaceAdlittle(), LpStatus::kOptimal, kAdlittleOptimum});
  f.push_back({"25fv47", ifaceMpsLp("25fv47"), LpStatus::kOptimal, 5.5018458883e+03});
  f.push_back({"rowkinds", ifaceRowKindsLp(), LpStatus::kOptimal, -5.75});
  f.push_back({"ranged", ifaceRangedLp(), LpStatus::kOptimal, -5.0});
  f.push_back({"ranged-max", ifaceRangedMaxLp(), LpStatus::kOptimal, 5.0});
  f.push_back({"infeasible", ifaceInfeasibleLp(), LpStatus::kInfeasible});
  f.push_back({"unbounded", ifaceUnboundedLp(), LpStatus::kUnbounded});
  return f;
}

bool closeRel(double a, double b, double tol) {
  return std::fabs(a - b) <= tol * std::max(1.0, std::max(std::fabs(a),
                                                          std::fabs(b)));
}

// The last solve's solution is a primal-dual optimal pair of the model the
// instance holds, in the contract's conventions: row values are activities,
// c - A^T y = d, the objective includes the offset, and the dual signs
// match the basis statuses in the model's sense.
void requireOptimalSolution(const BeersTestLp& be, double tol) {
  LpModel model;
  REQUIRE(BeersObjectLp::fromHighsLp(be.highs().getLp(), model) == LpReturn::kOk);
  const LpIndex n = model.num_col, m = model.num_row;
  REQUIRE(be.primalValuesValid());
  REQUIRE(be.dualValuesValid());
  const std::vector<double>& x = be.colValues();
  const std::vector<double>& d = be.colDuals();
  const std::vector<double>& r = be.rowValues();
  const std::vector<double>& y = be.rowDuals();
  REQUIRE(LpIndex(x.size()) == n);
  REQUIRE(LpIndex(d.size()) == n);
  REQUIRE(LpIndex(r.size()) == m);
  REQUIRE(LpIndex(y.size()) == m);
  std::vector<double> activity(m, 0.0), aty(n, 0.0);
  for (LpIndex j = 0; j < n; j++)
    for (LpIndex k = model.a_start[j]; k < model.a_start[j + 1]; k++) {
      activity[model.a_index[k]] += model.a_value[k] * x[j];
      aty[j] += model.a_value[k] * y[model.a_index[k]];
    }
  double cx = model.offset;
  for (LpIndex j = 0; j < n; j++) {
    cx += model.col_cost[j] * x[j];
    REQUIRE(x[j] >= model.col_lower[j] - tol * (1 + std::fabs(x[j])));
    REQUIRE(x[j] <= model.col_upper[j] + tol * (1 + std::fabs(x[j])));
    INFO("col " << j << " d " << d[j] << " c - A^T y "
                << model.col_cost[j] - aty[j]);
    REQUIRE(closeRel(d[j], model.col_cost[j] - aty[j], tol));
  }
  for (LpIndex i = 0; i < m; i++) {
    INFO("row " << i << " value " << r[i] << " activity " << activity[i]);
    REQUIRE(closeRel(r[i], activity[i], tol));
    REQUIRE(r[i] >= model.row_lower[i] - tol * (1 + std::fabs(r[i])));
    REQUIRE(r[i] <= model.row_upper[i] + tol * (1 + std::fabs(r[i])));
  }
  REQUIRE(closeRel(be.objectiveValue(), cx, tol));
  REQUIRE(closeRel(be.lastResult().objective, cx, tol));
  // Dual signs and complementary slackness against the basis statuses.
  if (!be.basisValid()) return;
  const double s = model.sense == LpSense::kMinimize ? 1.0 : -1.0;
  LpIndex num_basic = 0;
  for (LpIndex j = 0; j < n; j++) {
    const LpBasisStatus st = be.colBasisStatus(j);
    INFO("col " << j << " status " << int(st) << " x " << x[j] << " d "
                << d[j]);
    if (st == LpBasisStatus::kBasic) {
      num_basic++;
      REQUIRE(std::fabs(d[j]) <= tol * (1 + std::fabs(model.col_cost[j])));
    } else if (st == LpBasisStatus::kLower) {
      REQUIRE(closeRel(x[j], model.col_lower[j], tol));
      if (model.col_lower[j] != model.col_upper[j]) REQUIRE(s * d[j] >= -tol);
    } else if (st == LpBasisStatus::kUpper) {
      REQUIRE(closeRel(x[j], model.col_upper[j], tol));
      if (model.col_lower[j] != model.col_upper[j]) REQUIRE(s * d[j] <= tol);
    } else if (st == LpBasisStatus::kZero) {
      REQUIRE(std::fabs(x[j]) <= tol);
    }
  }
  for (LpIndex i = 0; i < m; i++) {
    const LpBasisStatus st = be.rowBasisStatus(i);
    INFO("row " << i << " status " << int(st) << " value " << r[i] << " in ["
                << model.row_lower[i] << ", " << model.row_upper[i]
                << "] dual " << y[i]);
    if (st == LpBasisStatus::kBasic) {
      num_basic++;
      REQUIRE(std::fabs(y[i]) <= tol);
    } else if (st == LpBasisStatus::kLower) {
      REQUIRE(closeRel(r[i], model.row_lower[i], tol));
      if (model.row_lower[i] != model.row_upper[i]) REQUIRE(s * y[i] >= -tol);
    } else if (st == LpBasisStatus::kUpper) {
      REQUIRE(closeRel(r[i], model.row_upper[i], tol));
      if (model.row_lower[i] != model.row_upper[i]) REQUIRE(s * y[i] <= tol);
    } else if (st == LpBasisStatus::kZero) {
      REQUIRE(model.row_lower[i] == -kLpInf);
      REQUIRE(model.row_upper[i] == kLpInf);
    }
  }
  REQUIRE(num_basic == m);
}

TEST_CASE("LpIfaceConformanceSolve", "[lp_iface]") {
  const std::vector<ConformanceFixture> fixtures = conformanceFixtures();
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    for (const ConformanceFixture& f : fixtures) {
      INFO("fixture " << f.name);
      const LpToggle presolves[] = {LpToggle::kDefault, LpToggle::kOff,
                                    LpToggle::kOn};
      for (LpToggle presolve : presolves) {
        INFO("presolve " << int(presolve));
        std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
        REQUIRE(be->loadModel(toModel(f.lp)) == LpReturn::kOk);
        LpSolveRequest request;
        request.presolve = presolve;
        LpSolveResult result;
        REQUIRE(be->solve(request, result) == LpReturn::kOk);
        REQUIRE(result.status == f.status);
        REQUIRE(result.call_status == LpReturn::kOk);
        REQUIRE(result.native_status >= 0);
        REQUIRE(result.simplex_iterations >= 0);
        REQUIRE(result.work >= 0.0);
        if (f.status != LpStatus::kOptimal) continue;
        REQUIRE(closeRel(result.objective, f.optimum, 1e-7));
        REQUIRE(result.primal_status == LpSolutionStatus::kFeasible);
        REQUIRE(result.dual_status == LpSolutionStatus::kFeasible);
        REQUIRE(result.basis_valid);
        REQUIRE(result.max_primal_infeasibility <= 1e-6);
        REQUIRE(result.max_dual_infeasibility <= 1e-6);
        requireOptimalSolution(*be, 1e-6);
        // The live state agrees with the snapshot right after the solve.
        LpSolveResult state;
        REQUIRE(be->currentSolveState(state) == LpReturn::kOk);
        REQUIRE(state.status == result.status);
        REQUIRE(state.objective == result.objective);
      }
    }
  }
}

// The ranged fixture has unique primal and dual solutions: every LP
// reports the same values, in both senses.
TEST_CASE("LpIfaceConformanceDualSigns", "[lp_iface]") {
  const HighsLp fixtures[] = {ifaceRangedLp(), ifaceRangedMaxLp()};
  for (const HighsLp& lp : fixtures) {
    Highs h;
    h.setOptionValue("output_flag", false);
    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    REQUIRE(h.run() == HighsStatus::kOk);
    const HighsSolution& ref = h.getSolution();
    for (BeersLpSource kind : conformanceBackends()) {
      INFO("backend " << beersLpSourceName(kind) << " sense " << int(lp.sense_));
      std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(toModel(lp)) == LpReturn::kOk);
      LpSolveResult result;
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      for (LpIndex j = 0; j < be->numCols(); j++) {
        REQUIRE(std::fabs(be->colValues()[j] - ref.col_value[j]) < 1e-9);
        REQUIRE(std::fabs(be->colDuals()[j] - ref.col_dual[j]) < 1e-9);
      }
      for (LpIndex i = 0; i < be->numRows(); i++) {
        REQUIRE(std::fabs(be->rowValues()[i] - ref.row_value[i]) < 1e-9);
        REQUIRE(std::fabs(be->rowDuals()[i] - ref.row_dual[i]) < 1e-9);
      }
      // Both ranged rows are nonbasic, one at each end: the status mapping
      // of ranged rows in both directions.
      REQUIRE(be->rowBasisStatus(0) == LpBasisStatus::kUpper);
      REQUIRE(be->rowBasisStatus(1) == LpBasisStatus::kLower);
      REQUIRE(be->colBasisStatus(0) == LpBasisStatus::kUpper);
      REQUIRE(be->colBasisStatus(3) == LpBasisStatus::kLower);
      requireOptimalSolution(*be, 1e-9);
    }
  }
}

// Statuses agree, where kLower and kUpper of an equality row or a fixed
// column are the same thing (contract, LpBasisStatus: the solver object
// may report either).
void requireSameStatuses(const LpModel& model, const LpBasis& a,
                         const LpBasis& b) {
  REQUIRE(a.col_status.size() == b.col_status.size());
  REQUIRE(a.row_status.size() == b.row_status.size());
  auto same = [](LpBasisStatus x, LpBasisStatus y, bool fixed) {
    if (x == y) return true;
    const bool xb = x == LpBasisStatus::kLower || x == LpBasisStatus::kUpper;
    const bool yb = y == LpBasisStatus::kLower || y == LpBasisStatus::kUpper;
    return fixed && xb && yb;
  };
  for (size_t j = 0; j < a.col_status.size(); j++) {
    INFO("col " << j);
    REQUIRE(same(a.col_status[j], b.col_status[j],
                 model.col_lower[j] == model.col_upper[j]));
  }
  for (size_t i = 0; i < a.row_status.size(); i++) {
    INFO("row " << i);
    REQUIRE(same(a.row_status[i], b.row_status[i],
                 model.row_lower[i] == model.row_upper[i]));
  }
}

// get -> set -> get keeps the statuses; a warm re-solve from the installed
// basis takes 0 iterations, on the same instance, on a fresh one, and on
// every other LP (the basis-status mapping round-trips through each
// LP's native form).
TEST_CASE("LpIfaceConformanceBasisRoundTrip", "[lp_iface]") {
  const HighsLp fixtures[] = {ifaceRangedLp(), ifaceRowKindsLp(),
                              ifaceAvgasLp(), ifaceAdlittle(),
                              ifaceMpsLp("25fv47")};
  const std::vector<BeersLpSource> kinds = conformanceBackends();
  for (const HighsLp& lp : fixtures) {
    const LpModel model = toModel(lp);
    for (BeersLpSource kind : kinds) {
      INFO("backend " << beersLpSourceName(kind) << " rows " << lp.num_row_);
      std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      REQUIRE(!be->basisValid());
      LpSolveResult result;
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      requireOptimalSolution(*be, 1e-6);
      const double objective = result.objective;
      LpBasis basis, again;
      be->getBasis(basis);
      REQUIRE(basis.valid);
      REQUIRE(basis.exact);
      REQUIRE(LpIndex(basis.col_status.size()) == be->numCols());
      REQUIRE(LpIndex(basis.row_status.size()) == be->numRows());
      for (LpIndex j = 0; j < be->numCols(); j++)
        REQUIRE(basis.col_status[j] == be->colBasisStatus(j));
      for (LpIndex i = 0; i < be->numRows(); i++)
        REQUIRE(basis.row_status[i] == be->rowBasisStatus(i));
      REQUIRE(be->setBasis(basis) == LpReturn::kOk);
      REQUIRE(be->basisValid());
      be->getBasis(again);
      REQUIRE(again.col_status == basis.col_status);
      REQUIRE(again.row_status == basis.row_status);
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(result.simplex_iterations == 0);
      REQUIRE(closeRel(result.objective, objective, 1e-9));
      // Into a fresh instance of every LP.
      for (BeersLpSource target : kinds) {
        INFO("target " << beersLpSourceName(target));
        std::unique_ptr<BeersTestLp> other = conformanceSolver(target);
        REQUIRE(other->loadModel(model) == LpReturn::kOk);
        REQUIRE(other->setBasis(basis) == LpReturn::kOk);
        REQUIRE(other->basisValid());
        LpSolveRequest request;
        request.presolve = LpToggle::kOff;
        REQUIRE(other->solve(request, result) == LpReturn::kOk);
        REQUIRE(result.status == LpStatus::kOptimal);
        REQUIRE(result.simplex_iterations == 0);
        REQUIRE(closeRel(result.objective, objective, 1e-7));
        LpBasis installed;
        other->getBasis(installed);
        requireSameStatuses(model, installed, basis);
      }
      // kLower and kUpper swapped on every nonbasic equality row and fixed
      // column: the same basis, accepted by every LP.
      {
        LpBasis swapped = basis;
        swapped.exact = true;
        int num_swapped = 0;
        auto swap = [&num_swapped](LpBasisStatus& st) {
          if (st == LpBasisStatus::kLower) {
            st = LpBasisStatus::kUpper;
            num_swapped++;
          } else if (st == LpBasisStatus::kUpper) {
            st = LpBasisStatus::kLower;
            num_swapped++;
          }
        };
        for (LpIndex j = 0; j < model.num_col; j++)
          if (model.col_lower[j] == model.col_upper[j])
            swap(swapped.col_status[j]);
        for (LpIndex i = 0; i < model.num_row; i++)
          if (model.row_lower[i] == model.row_upper[i])
            swap(swapped.row_status[i]);
        for (BeersLpSource target : kinds) {
          INFO("swapped into " << beersLpSourceName(target) << ", "
                               << num_swapped << " swapped");
          std::unique_ptr<BeersTestLp> other =
              conformanceSolver(target);
          REQUIRE(other->loadModel(model) == LpReturn::kOk);
          REQUIRE(other->setBasis(swapped) == LpReturn::kOk);
          LpSolveRequest request;
          request.presolve = LpToggle::kOff;
          REQUIRE(other->solve(request, result) == LpReturn::kOk);
          REQUIRE(result.status == LpStatus::kOptimal);
          REQUIRE(result.simplex_iterations == 0);
          REQUIRE(closeRel(result.objective, objective, 1e-7));
        }
      }
      // clearSolverState drops the basis: the next solve is cold.
      REQUIRE(be->clearSolverState() == LpReturn::kOk);
      REQUIRE(!be->basisValid());
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(be->basisValid());
    }
  }
}

// Applies one scripted edit to both an instance and an LpModel copy.
struct EditScript {
  BeersTestLp& be;
  LpModel& model;
  void colBounds(LpIndex j, double lo, double up) {
    REQUIRE(be.changeColBounds(1, &j, &lo, &up) == LpReturn::kOk);
    model.col_lower[j] = lo;
    model.col_upper[j] = up;
  }
  void colBoundsRange(LpIndex from, LpIndex to, double lo, double up) {
    std::vector<double> l(to - from + 1, lo), u(to - from + 1, up);
    REQUIRE(be.changeColBoundsRange(from, to, l.data(), u.data()) ==
            LpReturn::kOk);
    for (LpIndex j = from; j <= to; j++) {
      model.col_lower[j] = lo;
      model.col_upper[j] = up;
    }
  }
  void cost(LpIndex j, double c) {
    REQUIRE(be.changeColCosts(1, &j, &c) == LpReturn::kOk);
    model.col_cost[j] = c;
  }
  void costRange(LpIndex from, LpIndex to, double factor) {
    std::vector<double> c(to - from + 1);
    for (LpIndex j = from; j <= to; j++)
      c[j - from] = model.col_cost[j] * factor;
    REQUIRE(be.changeColCostsRange(from, to, c.data()) == LpReturn::kOk);
    for (LpIndex j = from; j <= to; j++) model.col_cost[j] = c[j - from];
  }
  void rowBounds(LpIndex i, double lo, double up) {
    REQUIRE(be.changeRowBounds(1, &i, &lo, &up) == LpReturn::kOk);
    model.row_lower[i] = lo;
    model.row_upper[i] = up;
  }
  void rowBoundsRange(LpIndex from, LpIndex to, const double* lo,
                      const double* up) {
    REQUIRE(be.changeRowBoundsRange(from, to, lo, up) == LpReturn::kOk);
    for (LpIndex i = from; i <= to; i++) {
      model.row_lower[i] = lo[i - from];
      model.row_upper[i] = up[i - from];
    }
  }
};

// The model the instance holds equals `model` exactly (bounds, costs,
// sense, offset; A as a set of entries per column).
void requireHoldsModel(const BeersTestLp& be, const LpModel& model) {
  LpModel held;
  REQUIRE(BeersObjectLp::fromHighsLp(be.highs().getLp(), held) == LpReturn::kOk);
  REQUIRE(held.num_col == model.num_col);
  REQUIRE(held.num_row == model.num_row);
  REQUIRE(held.sense == model.sense);
  REQUIRE(held.offset == model.offset);
  REQUIRE(held.col_cost == model.col_cost);
  REQUIRE(held.col_lower == model.col_lower);
  REQUIRE(held.col_upper == model.col_upper);
  REQUIRE(held.row_lower == model.row_lower);
  REQUIRE(held.row_upper == model.row_upper);
  for (LpIndex j = 0; j < model.num_col; j++) {
    std::vector<std::pair<LpIndex, double>> a, b;
    for (LpIndex k = held.a_start[j]; k < held.a_start[j + 1]; k++)
      a.push_back(std::make_pair(held.a_index[k], held.a_value[k]));
    for (LpIndex k = model.a_start[j]; k < model.a_start[j + 1]; k++)
      if (model.a_value[k] != 0.0)
        b.push_back(std::make_pair(model.a_index[k], model.a_value[k]));
    std::sort(a.begin(), a.end());
    std::sort(b.begin(), b.end());
    REQUIRE(a == b);
  }
}

// A warm re-solve after edits reaches what a fresh instance of the same
// LP reaches on the edited model, solved from scratch.
void requireMatchesScratch(BeersTestLp& be, BeersLpSource kind,
                           const LpModel& model) {
  requireHoldsModel(be, model);
  LpSolveResult warm, cold;
  REQUIRE(be.solve(LpSolveRequest(), warm) == LpReturn::kOk);
  std::unique_ptr<BeersTestLp> scratch = conformanceSolver(kind);
  REQUIRE(scratch->loadModel(model) == LpReturn::kOk);
  REQUIRE(scratch->solve(LpSolveRequest(), cold) == LpReturn::kOk);
  REQUIRE(warm.status == cold.status);
  if (warm.status == LpStatus::kOptimal) {
    REQUIRE(closeRel(warm.objective, cold.objective, 1e-7));
    requireOptimalSolution(be, 1e-6);
  }
}

TEST_CASE("LpIfaceConformanceEdits", "[lp_iface]") {
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    {
      INFO("ranged");
      LpModel model = toModel(ifaceRangedLp());
      std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      LpSolveResult result;
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      EditScript edit{*be, model};
      edit.colBounds(0, 0.5, 2.5);
      requireMatchesScratch(*be, kind, model);
      edit.cost(3, -1.0);
      edit.costRange(0, 1, 2.0);
      requireMatchesScratch(*be, kind, model);
      // Row kinds change: ranged -> one-sided -> equality -> free -> ranged.
      edit.rowBounds(0, -kLpInf, 3.5);
      requireMatchesScratch(*be, kind, model);
      edit.rowBounds(0, 2.0, 2.0);
      requireMatchesScratch(*be, kind, model);
      edit.rowBounds(1, -kLpInf, kLpInf);
      requireMatchesScratch(*be, kind, model);
      const double lo[3] = {0.1, 1.5, -1e30}, up[3] = {0.3, 1e30, 2.0};
      edit.rowBoundsRange(0, 2, lo, up);
      // Bounds at or beyond 1e20 are infinite.
      model.row_upper[1] = kLpInf;
      model.row_lower[2] = -kLpInf;
      requireMatchesScratch(*be, kind, model);
      edit.colBoundsRange(1, 3, -1.0, 1e25);
      model.col_upper[1] = model.col_upper[2] = model.col_upper[3] = kLpInf;
      requireMatchesScratch(*be, kind, model);
      // Sense and offset.
      REQUIRE(be->changeObjectiveOffset(5.0) == LpReturn::kOk);
      model.offset = 5.0;
      requireMatchesScratch(*be, kind, model);
      REQUIRE(be->changeObjectiveSense(LpSense::kMaximize) == LpReturn::kOk);
      model.sense = LpSense::kMaximize;
      edit.colBoundsRange(0, 3, -2.0, 2.0);
      requireMatchesScratch(*be, kind, model);
    }
    {
      INFO("adlittle");
      LpModel model = toModel(ifaceAdlittle());
      std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      LpSolveResult result;
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      EditScript edit{*be, model};
      const LpIndex j = basicColumnAboveLower(*be);
      REQUIRE(j >= 0);
      edit.colBounds(j, model.col_lower[j], be->colValues()[j] * 0.5);
      requireMatchesScratch(*be, kind, model);
      edit.costRange(0, model.num_col / 2, 1.5);
      requireMatchesScratch(*be, kind, model);
      for (LpIndex i = 0; i < model.num_row; i += 5)
        if (model.row_upper[i] < kLpInf)
          edit.rowBounds(i, model.row_lower[i], model.row_upper[i] * 1.1 + 1);
      requireMatchesScratch(*be, kind, model);
      // A nonbasic column whose bound side becomes infinite: the LP
      // relaxation of a pair model drops a domain bound from a column's
      // model-free side, and a column that sat at its derived lower bound
      // then has no lower bound.  Its upper bound is made finite first, so
      // the column moves to it (or the simplex repairs a dual
      // infeasibility); then both sides go infinite.
      {
        LpSolveResult r;
        REQUIRE(be->solve(LpSolveRequest(), r) == LpReturn::kOk);
        const LpIndex k = nonbasicAtLowerPushed(*be, 1e-7);
        REQUIRE(k >= 0);
        const double lk = model.col_lower[k];
        const double uk = model.col_upper[k] < kLpInf ? model.col_upper[k]
                                                      : lk + 10.0;
        edit.colBounds(k, lk, uk);
        requireMatchesScratch(*be, kind, model);
        edit.colBounds(k, -kLpInf, uk);
        requireMatchesScratch(*be, kind, model);
        edit.colBounds(k, -kLpInf, kLpInf);
        requireMatchesScratch(*be, kind, model);
        edit.colBounds(k, lk, uk);
        requireMatchesScratch(*be, kind, model);
      }
      // A coefficient change.
      const LpIndex row = model.a_index[model.a_start[2]];
      REQUIRE(be->changeCoefficient(row, 2, 0.75) == LpReturn::kOk);
      model.a_value[model.a_start[2]] = 0.75;
      requireMatchesScratch(*be, kind, model);
    }
  }
}

TEST_CASE("LpIfaceConformanceAddDelete", "[lp_iface]") {
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    const LpModel base = toModel(ifaceAvgasLp());
    std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
    REQUIRE(be->loadModel(base) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    LpModel model = base;
    // Rows: one '<=', one ranged, one free, one equality, one with no
    // entries.
    {
      const double lo[5] = {-kLpInf, -1.0, -kLpInf, 0.5, -2.0};
      const double up[5] = {1.5, 0.25, kLpInf, 0.5, 2.0};
      const LpIndex start[5] = {0, 2, 4, 6, 8};
      const LpIndex index[8] = {0, 1, 2, 3, 4, 5, 6, 7};
      const double value[8] = {1.0, 1.0, 1.0, -1.0, 1.0, 1.0, 2.0, 1.0};
      REQUIRE(be->addRows(5, lo, up, 8, start, index, value) == LpReturn::kOk);
      // Transpose into the column-wise copy.
      LpModel next = model;
      next.num_row += 5;
      for (LpIndex k = 0; k < 5; k++) {
        next.row_lower.push_back(lo[k]);
        next.row_upper.push_back(up[k]);
      }
      next.a_start.assign(1, 0);
      next.a_index.clear();
      next.a_value.clear();
      for (LpIndex j = 0; j < model.num_col; j++) {
        for (LpIndex k = model.a_start[j]; k < model.a_start[j + 1]; k++) {
          next.a_index.push_back(model.a_index[k]);
          next.a_value.push_back(model.a_value[k]);
        }
        for (LpIndex r = 0; r < 5; r++) {
          const LpIndex end = r == 4 ? 8 : start[r + 1];
          for (LpIndex k = start[r]; k < end; k++)
            if (index[k] == j) {
              next.a_index.push_back(model.num_row + r);
              next.a_value.push_back(value[k]);
            }
        }
        next.a_start.push_back(LpIndex(next.a_index.size()));
      }
      model = next;
    }
    REQUIRE(be->numRows() == model.num_row);
    requireMatchesScratch(*be, kind, model);
    // Columns: one with entries, one without.
    {
      const double cost[2] = {-1.0, 0.5}, lo[2] = {0.0, -kLpInf},
                   up[2] = {1.0, 3.0};
      const LpIndex start[2] = {0, 1};
      const LpIndex index[2] = {0, model.num_row - 1};
      const double value[2] = {1.0, -1.0};
      REQUIRE(be->addCols(2, cost, lo, up, 2, start, index, value) ==
              LpReturn::kOk);
      model.num_col += 2;
      for (int k = 0; k < 2; k++) {
        model.col_cost.push_back(cost[k]);
        model.col_lower.push_back(lo[k]);
        model.col_upper.push_back(up[k]);
      }
      model.a_index.push_back(0);
      model.a_value.push_back(1.0);
      model.a_index.push_back(model.num_row - 1);
      model.a_value.push_back(-1.0);
      model.a_start.push_back(LpIndex(model.a_index.size()) - 1);
      model.a_start.push_back(LpIndex(model.a_index.size()));
    }
    REQUIRE(be->numCols() == model.num_col);
    requireMatchesScratch(*be, kind, model);
    // Deletions, checked against a model rebuilt from the instance's
    // queries before the delete with the same rows/columns removed.
    auto dropRows = [](const LpModel& from, const std::vector<int>& keep) {
      LpModel to = from;
      std::vector<LpIndex> map(from.num_row, -1);
      to.row_lower.clear();
      to.row_upper.clear();
      for (LpIndex i = 0; i < from.num_row; i++)
        if (keep[i]) {
          map[i] = LpIndex(to.row_lower.size());
          to.row_lower.push_back(from.row_lower[i]);
          to.row_upper.push_back(from.row_upper[i]);
        }
      to.num_row = LpIndex(to.row_lower.size());
      to.a_start.assign(1, 0);
      to.a_index.clear();
      to.a_value.clear();
      for (LpIndex j = 0; j < from.num_col; j++) {
        for (LpIndex k = from.a_start[j]; k < from.a_start[j + 1]; k++)
          if (map[from.a_index[k]] >= 0) {
            to.a_index.push_back(map[from.a_index[k]]);
            to.a_value.push_back(from.a_value[k]);
          }
        to.a_start.push_back(LpIndex(to.a_index.size()));
      }
      return to;
    };
    auto dropCols = [](const LpModel& from, const std::vector<int>& keep) {
      LpModel to = from;
      to.col_cost.clear();
      to.col_lower.clear();
      to.col_upper.clear();
      to.a_start.assign(1, 0);
      to.a_index.clear();
      to.a_value.clear();
      for (LpIndex j = 0; j < from.num_col; j++) {
        if (!keep[j]) continue;
        to.col_cost.push_back(from.col_cost[j]);
        to.col_lower.push_back(from.col_lower[j]);
        to.col_upper.push_back(from.col_upper[j]);
        for (LpIndex k = from.a_start[j]; k < from.a_start[j + 1]; k++) {
          to.a_index.push_back(from.a_index[k]);
          to.a_value.push_back(from.a_value[k]);
        }
        to.a_start.push_back(LpIndex(to.a_index.size()));
      }
      to.num_col = LpIndex(to.col_cost.size());
      return to;
    };
    {
      std::vector<int> keep(model.num_row, 1);
      keep[1] = keep[2] = 0;
      REQUIRE(be->deleteRowsRange(1, 2) == LpReturn::kOk);
      model = dropRows(model, keep);
      requireMatchesScratch(*be, kind, model);
    }
    {
      std::vector<LpIndex> mask(model.num_row, 0);
      mask[0] = mask[model.num_row - 2] = 1;
      std::vector<int> keep(model.num_row, 1);
      keep[0] = keep[model.num_row - 2] = 0;
      REQUIRE(be->deleteRowsMask(mask.data()) == LpReturn::kOk);
      LpIndex next = 0;
      for (LpIndex i = 0; i < model.num_row; i++)
        REQUIRE(mask[i] == (keep[i] ? next++ : -1));
      model = dropRows(model, keep);
      requireMatchesScratch(*be, kind, model);
    }
    {
      std::vector<int> keep(model.num_col, 1);
      keep[0] = 0;
      REQUIRE(be->deleteColsRange(0, 0) == LpReturn::kOk);
      model = dropCols(model, keep);
      requireMatchesScratch(*be, kind, model);
    }
    {
      std::vector<LpIndex> mask(model.num_col, 0);
      mask[1] = mask[model.num_col - 1] = 1;
      std::vector<int> keep(model.num_col, 1);
      keep[1] = keep[model.num_col - 1] = 0;
      REQUIRE(be->deleteColsMask(mask.data()) == LpReturn::kOk);
      LpIndex next = 0;
      for (LpIndex j = 0; j < model.num_col; j++)
        REQUIRE(mask[j] == (keep[j] ? next++ : -1));
      model = dropCols(model, keep);
      requireMatchesScratch(*be, kind, model);
    }
  }
}

// (w^T A) x <= sum_i w_i (w_i > 0 ? upper_i : lower_i) has no solution in
// the column box.
void requireFarkasProof(const LpModel& model, const LpSparseVector& w) {
  REQUIRE(w.dim == model.num_row);
  REQUIRE(w.count > 0);
  std::vector<char> listed(model.num_row, 0);
  double rhs = 0.0;
  for (LpIndex k = 0; k < w.count; k++) {
    const LpIndex i = w.index[k];
    listed[i] = 1;
    const double wi = w.array[i];
    if (wi == 0.0) continue;
    const double side = wi > 0 ? model.row_upper[i] : model.row_lower[i];
    REQUIRE(std::fabs(side) < kLpInf);
    rhs += wi * side;
  }
  for (LpIndex i = 0; i < model.num_row; i++)
    if (!listed[i]) REQUIRE(w.array[i] == 0.0);
  double min_lhs = 0.0;
  for (LpIndex j = 0; j < model.num_col; j++) {
    double agg = 0.0;
    for (LpIndex k = model.a_start[j]; k < model.a_start[j + 1]; k++)
      agg += w.array[model.a_index[k]] * model.a_value[k];
    if (std::fabs(agg) < 1e-12) continue;
    const double bound = agg > 0 ? model.col_lower[j] : model.col_upper[j];
    REQUIRE(std::fabs(bound) < kLpInf);
    min_lhs += agg * bound;
  }
  REQUIRE(min_lhs > rhs + 1e-9);
}

TEST_CASE("LpIfaceConformanceFarkas", "[lp_iface]") {
  // Each case: a feasible LP solved warm, then one row edit that makes it
  // infeasible, re-solved warm by dual simplex without presolve.
  struct Case {
    std::string name;
    HighsLp lp;
    LpIndex row;
    double lower, upper;
  };
  std::vector<Case> cases;
  {
    // x + y >= 3 against x + y <= 10 -> <= 1 ('G' / 'L').
    HighsLp lp = ifaceInfeasibleLp();
    lp.row_upper_[1] = 10.0;
    cases.push_back({"G-L", lp, 1, -kHighsInf, 1.0});
  }
  {
    // A ranged row's upper end against a '>=' row.
    HighsLp lp = ifaceInfeasibleLp();
    lp.row_lower_ = {0.0, 0.0};
    lp.row_upper_ = {2.0, kHighsInf};  // r0: 0 <= x + y <= 2 (ranged)
    cases.push_back({"R-G", lp, 1, 6.0, kHighsInf});
  }
  {
    // A ranged row's lower end against an equality.
    HighsLp lp = ifaceInfeasibleLp();
    lp.row_lower_ = {5.0, 0.0};
    lp.row_upper_ = {9.0, 7.0};  // r0: 5 <= x + y <= 9, r1 ranged
    cases.push_back({"R-E", lp, 1, 2.0, 2.0});
  }
  {
    // Ranged rows over the ranged fixture: r1 (z + w) forced above the box.
    cases.push_back({"ranged", ifaceRangedLp(), 1, 7.0, 9.0});
  }
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    for (const Case& c : cases) {
      INFO("case " << c.name);
      std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(toModel(c.lp)) == LpReturn::kOk);
      LpSolveRequest request;
      request.presolve = LpToggle::kOff;
      request.method = LpMethod::kDualSimplex;
      LpSolveResult result;
      REQUIRE(be->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(be->changeRowBounds(1, &c.row, &c.lower, &c.upper) ==
              LpReturn::kOk);
      REQUIRE(be->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kInfeasible);
      bool has_ray = false;
      LpSparseVector w;
      REQUIRE(be->getFarkasRay(has_ray, w) == LpReturn::kOk);
      REQUIRE(has_ray);
      LpModel model;
      REQUIRE(BeersObjectLp::fromHighsLp(be->highs().getLp(), model) == LpReturn::kOk);
      requireFarkasProof(model, w);
    }
    // Cold with presolve: a ray may be absent, never a wrong one.
    std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
    REQUIRE(be->loadModel(toModel(ifaceInfeasibleLp())) == LpReturn::kOk);
    LpSolveRequest request;
    request.presolve = LpToggle::kOn;
    LpSolveResult result;
    REQUIRE(be->solve(request, result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kInfeasible);
    bool has_ray = true;
    LpSparseVector w;
    REQUIRE(be->getFarkasRay(has_ray, w) == LpReturn::kOk);
    REQUIRE(w.dim == be->numRows());
    if (has_ray) {
      LpModel model;
      REQUIRE(BeersObjectLp::fromHighsLp(be->highs().getLp(), model) == LpReturn::kOk);
      requireFarkasProof(model, w);
    } else {
      REQUIRE(w.count == 0);
    }
  }
}

// The sparse vector lists exactly its nonzeros, each once.
void requireSparseConsistent(const LpSparseVector& v, LpIndex dim) {
  REQUIRE(v.dim == dim);
  REQUIRE(LpIndex(v.array.size()) == dim);
  std::vector<char> listed(dim, 0);
  for (LpIndex k = 0; k < v.count; k++) {
    REQUIRE(v.index[k] >= 0);
    REQUIRE(v.index[k] < dim);
    REQUIRE(!listed[v.index[k]]);
    listed[v.index[k]] = 1;
  }
  for (LpIndex i = 0; i < dim; i++)
    if (!listed[i]) REQUIRE(v.array[i] == 0.0);
}

// When the LP holds a factorization it describes the current basis and
// matrix: the header lists the basic variables and B^{-1} B = I with B's
// columns from the current [A I].  Returns whether it held one.
bool requireFactorizationCurrent(BeersTestLp& be) {
  if (!be.hasFactorization()) return false;
  const LpIndex n = be.numCols(), m = be.numRows();
  const LpIndex* header = be.basicHeader();
  REQUIRE(header != nullptr);
  const std::vector<LpIndex> head(header, header + m);
  REQUIRE(be.basisValid());
  for (LpIndex p = 0; p < m; p++) {
    if (head[p] < n)
      REQUIRE(be.colBasisStatus(head[p]) == LpBasisStatus::kBasic);
    else
      REQUIRE(be.rowBasisStatus(head[p] - n) == LpBasisStatus::kBasic);
  }
  LpModel model;
  REQUIRE(BeersObjectLp::fromHighsLp(be.highs().getLp(), model) == LpReturn::kOk);
  LpSparseVector binv;
  for (LpIndex p = 0; p < m; p++) {
    REQUIRE(be.basisInverseRow(p, binv) == LpReturn::kOk);
    for (LpIndex q = 0; q < m; q++) {
      double dot = 0.0;
      const LpIndex var = head[q];
      if (var < n) {
        for (LpIndex k = model.a_start[var]; k < model.a_start[var + 1]; k++)
          dot += binv.array[model.a_index[k]] * model.a_value[k];
      } else {
        dot = binv.array[var - n];
      }
      INFO("p " << p << " q " << q << " variable " << var);
      REQUIRE(std::fabs(dot - (p == q ? 1.0 : 0.0)) < 1e-9);
    }
  }
  return true;
}

TEST_CASE("LpIfaceConformanceTableau", "[lp_iface]") {
  struct Fixture {
    std::string name;
    HighsLp lp;
  };
  const Fixture fixtures[] = {{"ranged", ifaceRangedLp()},
                              {"ranged-max", ifaceRangedMaxLp()},
                              {"rowkinds", ifaceRowKindsLp()},
                              {"avgas", ifaceAvgasLp()},
                              {"adlittle", ifaceAdlittle()}};
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    for (const Fixture& f : fixtures) {
      INFO("fixture " << f.name);
      std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(toModel(f.lp)) == LpReturn::kOk);
      REQUIRE(!be->hasFactorization());
      REQUIRE(be->basicHeader() == nullptr);
      LpSolveRequest request;
      request.method = LpMethod::kDualSimplex;
      request.presolve = LpToggle::kOff;
      LpSolveResult result;
      REQUIRE(be->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(be->hasFactorization());
      const LpIndex n = be->numCols(), m = be->numRows();
      const LpIndex* header = be->basicHeader();
      REQUIRE(header != nullptr);
      const std::vector<LpIndex> head(header, header + m);
      LpModel model;
      REQUIRE(BeersObjectLp::fromHighsLp(be->highs().getLp(), model) == LpReturn::kOk);
      // The header lists the basic variables, each once.
      std::vector<LpIndex> position(n + m, -1);
      for (LpIndex p = 0; p < m; p++) {
        REQUIRE(head[p] >= 0);
        REQUIRE(head[p] < n + m);
        REQUIRE(position[head[p]] == -1);
        position[head[p]] = p;
        if (head[p] < n)
          REQUIRE(be->colBasisStatus(head[p]) == LpBasisStatus::kBasic);
        else
          REQUIRE(be->rowBasisStatus(head[p] - n) == LpBasisStatus::kBasic);
      }
      if (f.name == "ranged" || f.name == "ranged-max") {
        // Basic logicals of a '>=' row (r2), a free row (r3) and a ranged
        // row (r4): the logical's sign in B is exercised for each kind.
        REQUIRE(position[n + 2] >= 0);
        REQUIRE(position[n + 3] >= 0);
        REQUIRE(position[n + 4] >= 0);
      }
      LpSparseVector binv, row, column;
      std::vector<double> dense_binv(m), dense_row(n);
      std::vector<std::vector<double>> tableau(m);
      for (LpIndex p = 0; p < m; p++) {
        INFO("position " << p << " basic variable " << head[p]);
        REQUIRE(be->basisInverseRow(p, binv) == LpReturn::kOk);
        requireSparseConsistent(binv, m);
        REQUIRE(be->basisInverseRowDense(p, dense_binv.data()) ==
                LpReturn::kOk);
        for (LpIndex i = 0; i < m; i++)
          REQUIRE(std::fabs(dense_binv[i] - binv.array[i]) <=
                  1e-12 * (1 + std::fabs(binv.array[i])));
        // B^{-1} B = I with B's columns from [A I]: the logical of row i
        // is +e_i.
        for (LpIndex q = 0; q < m; q++) {
          double dot = 0.0;
          const LpIndex var = head[q];
          if (var < n) {
            for (LpIndex k = model.a_start[var]; k < model.a_start[var + 1];
                 k++)
              dot += binv.array[model.a_index[k]] * model.a_value[k];
          } else {
            dot = binv.array[var - n];
          }
          INFO("q " << q << " variable " << var);
          REQUIRE(std::fabs(dot - (p == q ? 1.0 : 0.0)) < 1e-9);
        }
        // The structural tableau row is B^{-1}_p A.
        for (int pass = 0; pass < 2; pass++) {
          REQUIRE(be->tableauRow(p, row, pass ? &binv : nullptr) ==
                  LpReturn::kOk);
          requireSparseConsistent(row, n);
          for (LpIndex j = 0; j < n; j++) {
            double expect = 0.0;
            for (LpIndex k = model.a_start[j]; k < model.a_start[j + 1]; k++)
              expect += binv.array[model.a_index[k]] * model.a_value[k];
            REQUIRE(std::fabs(row.array[j] - expect) <=
                    1e-9 * (1 + std::fabs(expect)));
          }
        }
        REQUIRE(be->tableauRowDense(p, dense_row.data()) == LpReturn::kOk);
        for (LpIndex j = 0; j < n; j++)
          REQUIRE(std::fabs(dense_row[j] - row.array[j]) <=
                  1e-12 * (1 + std::fabs(row.array[j])));
        tableau[p] = row.array;
      }
      // Tableau columns: the unit vector at a basic structural's position;
      // the column of the tableau rows for every structural.
      for (LpIndex j = 0; j < n; j++) {
        INFO("column " << j);
        REQUIRE(be->tableauColumn(j, column) == LpReturn::kOk);
        requireSparseConsistent(column, m);
        for (LpIndex p = 0; p < m; p++) {
          if (position[j] >= 0)
            REQUIRE(std::fabs(column.array[p] -
                              (p == position[j] ? 1.0 : 0.0)) < 1e-9);
          REQUIRE(std::fabs(column.array[p] - tableau[p][j]) <=
                  1e-9 * (1 + std::fabs(tableau[p][j])));
        }
      }
      {
        const double* weights = be->dualEdgeWeights();
        REQUIRE(weights != nullptr);
        for (LpIndex p = 0; p < m; p++) REQUIRE(weights[p] > 0.0);
      }
      // Out-of-range positions are refused.
      REQUIRE(be->basisInverseRow(m, binv) == LpReturn::kError);
      REQUIRE(be->tableauColumn(n, column) == LpReturn::kError);
      if (f.name != "ranged") continue;
      // After edits the factorization may be gone; if it is still there,
      // it describes the current basis and matrix (the solver object keeps it
      // across bound and cost edits).  r2 (a '>=' row with a basic logical)
      // then changes kind twice.
      INFO("after edits");
      requireFactorizationCurrent(*be);
      const LpIndex c1 = 1;
      const double c1lo = 0.0, c1up = 2.5, cost = -1.5;
      REQUIRE(be->changeColBounds(1, &c1, &c1lo, &c1up) == LpReturn::kOk);
      requireFactorizationCurrent(*be);
      REQUIRE(be->changeColCosts(1, &c1, &cost) == LpReturn::kOk);
      requireFactorizationCurrent(*be);
      // A coefficient of a nonbasic column (w, index 3, at its bound).
      REQUIRE(be->colBasisStatus(3) != LpBasisStatus::kBasic);
      REQUIRE(be->changeCoefficient(1, 3, 2.0) == LpReturn::kOk);
      requireFactorizationCurrent(*be);
      REQUIRE(be->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      requireFactorizationCurrent(*be);
      const LpIndex r2 = 2;
      const double ranged_lo = -1.0, ranged_up = 50.0;
      REQUIRE(be->changeRowBounds(1, &r2, &ranged_lo, &ranged_up) ==
              LpReturn::kOk);
      requireFactorizationCurrent(*be);
      const double less_lo = -kLpInf, less_up = 50.0;
      REQUIRE(be->changeRowBounds(1, &r2, &less_lo, &less_up) ==
              LpReturn::kOk);
      requireFactorizationCurrent(*be);
      // A re-solve always gives one again.
      REQUIRE(be->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(requireFactorizationCurrent(*be));
    }
  }
}

// Work limits, interrupts, iteration and time limits, and the cutoff.
TEST_CASE("LpIfaceConformanceLimits", "[lp_iface]") {
  const LpModel big = toModel(ifaceMpsLp("25fv47"));
  const LpModel small = toModel(ifaceAdlittle());
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    LpSolveRequest cold;
    cold.start = LpStart::kCold;
    cold.presolve = LpToggle::kOff;
    cold.method = LpMethod::kDualSimplex;
    // Work: the full cold solve's work W, then W/4 as a relative limit and
    // as an absolute deadline.
    {
      std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
      if (be->honoursWorkLimit(LpMethod::kDualSimplex)) {
        REQUIRE(be->loadModel(big) == LpReturn::kOk);
        LpSolveResult full;
        REQUIRE(be->solve(cold, full) == LpReturn::kOk);
        REQUIRE(full.status == LpStatus::kOptimal);
        REQUIRE(full.work > 0.0);
        const double quarter = full.work / 4;
        for (int absolute = 0; absolute < 2; absolute++) {
          INFO("absolute " << absolute);
          LpSolveRequest request = cold;
          const double before = be->effort();
          if (absolute)
            request.work_deadline = before + quarter;
          else
            request.work_limit = quarter;
          LpSolveResult result;
          // A stop short of a verdict is a kWarning call outcome.
          REQUIRE(be->solve(request, result) == LpReturn::kWarning);
          REQUIRE(result.status == LpStatus::kWorkLimit);
          REQUIRE(result.work >= quarter * 0.99);
          REQUIRE(result.work < full.work);
          REQUIRE(be->effort() - before == result.work);
        }
        // The limit is per solve: the next unlimited solve finishes.
        LpSolveResult result;
        REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
        REQUIRE(result.status == LpStatus::kOptimal);
      } else {
        REQUIRE(be->loadModel(big) == LpReturn::kOk);
        LpSolveRequest finite = cold;
        finite.work_limit = 1;
        LpSolveResult refused;
        REQUIRE(be->solve(finite, refused) == LpReturn::kError);
        REQUIRE(refused.native_status == -1);
        REQUIRE(be->effort() == 0);
      }
    }
    // Interrupt: a preset flag, alone and with an exhausted work limit.
    for (int with_work = 0; with_work < 2; with_work++) {
      INFO("preset flag, with_work " << with_work);
      std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
      REQUIRE(be->honoursInterrupt(LpMethod::kDualSimplex));
      REQUIRE(be->loadModel(small) == LpReturn::kOk);
      std::atomic<bool> flag(true);
      LpSolveRequest request = cold;
      request.interrupt = &flag;
      if (with_work) request.work_limit = 0.0;
      LpSolveResult result;
      if (with_work && !be->honoursWorkLimit(request.method)) {
        REQUIRE(be->solve(request, result) == LpReturn::kError);
        REQUIRE(result.native_status == -1);
        continue;
      }
      REQUIRE(be->solve(request, result) == LpReturn::kWarning);
      REQUIRE(result.status == LpStatus::kInterrupted);
      // The flag is not kept: the next solve finishes.
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
    }
    // Interrupt raised during the solve, at a fixed point of it: the chained
    // callback raises the flag at the third simplex interrupt point, so the
    // solve is still running and must see the flag at its next point and
    // end Interrupted, within a coarse latency bound of the raise.
    {
      std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(toModel(ifaceMpsLp("greenbea"))) == LpReturn::kOk);
      std::atomic<bool> flag(false);
      LpSolveRequest request = cold;
      request.interrupt = &flag;
      int points = 0;
      std::chrono::steady_clock::time_point raised;
      be->setCallbackChain(
          [&flag, &points, &raised](int callback_type, const std::string&,
                                    const HighsCallbackOutput*,
                                    HighsCallbackInput*, void*) {
            if (callback_type != kCallbackSimplexInterrupt) return;
            if (++points == 3) {
              raised = std::chrono::steady_clock::now();
              flag.store(true);
            }
          },
          nullptr);
      LpSolveResult result;
      be->solve(request, result);
      const std::chrono::steady_clock::time_point done =
          std::chrono::steady_clock::now();
      REQUIRE(points > 3);
      REQUIRE(result.status == LpStatus::kInterrupted);
      REQUIRE(std::chrono::duration<double>(done - raised).count() < 0.5);
    }
    // Iteration and time limits, each restored after its solve.
    {
      std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(small) == LpReturn::kOk);
      LpSolveRequest request = cold;
      request.iteration_limit = 1;
      LpSolveResult result;
      REQUIRE(be->solve(request, result) == LpReturn::kWarning);
      REQUIRE(result.status == LpStatus::kIterationLimit);
      REQUIRE(result.simplex_iterations <= 1);
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      request = cold;
      request.time_limit = 0.0;
      REQUIRE(be->solve(request, result) == LpReturn::kWarning);
      REQUIRE(result.status == LpStatus::kTimeLimit);
      request.time_limit = -1.0;
      REQUIRE(be->solve(request, result) != LpReturn::kError);
      REQUIRE(result.status == LpStatus::kTimeLimit);
      REQUIRE(be->solve(cold, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      // The cutoff (advisory) stops a cold dual simplex solve without
      // presolve once its bound passes a value below the optimum.
      const double optimum = result.objective;
      request = cold;
      request.objective_cutoff = optimum - 0.5 * std::fabs(optimum);
      REQUIRE(be->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kObjectiveCutoff);
      REQUIRE(be->solve(cold, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      // A finite cutoff on a maximisation model is refused before any work.
      REQUIRE(be->changeObjectiveSense(LpSense::kMaximize) == LpReturn::kOk);
      const double effort = be->effort();
      request = cold;
      request.objective_cutoff = 0.0;
      REQUIRE(be->solve(request, result) == LpReturn::kError);
      REQUIRE(result.status == LpStatus::kError);
      REQUIRE(result.native_status == -1);
      REQUIRE(be->effort() == effort);
    }
  }
}

// Alternative methods reach the same optimum.
TEST_CASE("LpIfaceConformanceMethods", "[lp_iface]") {
  const HighsLp lp = ifaceAdlittle();
  const double optimum = kAdlittleOptimum;
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
    REQUIRE(be->loadModel(toModel(lp)) == LpReturn::kOk);
    LpSolveRequest request;
    request.start = LpStart::kCold;
    LpSolveResult result;
    {
      request.method = LpMethod::kPrimalSimplex;
      REQUIRE(be->solve(request, result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(closeRel(result.objective, optimum, 1e-7));
      requireOptimalSolution(*be, 1e-6);
    }
    {
      request.method = LpMethod::kBarrier;
      const LpToggle crossovers[] = {LpToggle::kDefault, LpToggle::kOn,
                                     LpToggle::kOff};
      for (LpToggle crossover : crossovers) {
        INFO("crossover " << int(crossover));
        request.crossover = crossover;
        REQUIRE(be->solve(request, result) == LpReturn::kOk);
        REQUIRE(result.ipm_iterations > 0);
        REQUIRE((result.status == LpStatus::kOptimal ||
                 result.status == LpStatus::kUnknown));
        REQUIRE(closeRel(result.objective, optimum, 1e-6));
        if (crossover == LpToggle::kOn) {
          REQUIRE(result.status == LpStatus::kOptimal);
          REQUIRE(result.basis_valid);
        }
      }
    }
  }
}

TEST_CASE("LpIfaceConformanceClone", "[lp_iface]") {
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
    LpSettings settings;
    settings.presolve = LpToggle::kOff;
    settings.dual_feasibility_tolerance = 1e-8;
    REQUIRE(be->configure(settings) == LpReturn::kOk);
    REQUIRE(be->loadModel(toModel(ifaceAdlittle())) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    if (be->honoursWorkLimit(LpMethod::kDualSimplex))
      REQUIRE(be->effort() > 0.0);
    else
      REQUIRE(be->effort() == 0.0);
    std::unique_ptr<BeersTestLp> copy = be->clone();
    REQUIRE(copy != nullptr);
    REQUIRE(copy->effort() == 0.0);
    REQUIRE(copy->dualFeasibilityTolerance() == 1e-8);
    LpModel a, b;
    REQUIRE(BeersObjectLp::fromHighsLp(be->highs().getLp(), a) == LpReturn::kOk);
    REQUIRE(BeersObjectLp::fromHighsLp(copy->highs().getLp(), b) == LpReturn::kOk);
    requireHoldsModel(*copy, a);
    // Same basis: the clone's warm solve takes no iteration.
    REQUIRE(copy->basisValid());
    LpSolveResult copy_result;
    REQUIRE(copy->solve(LpSolveRequest(), copy_result) == LpReturn::kOk);
    REQUIRE(copy_result.status == LpStatus::kOptimal);
    REQUIRE(copy_result.simplex_iterations == 0);
    REQUIRE(closeRel(copy_result.objective, result.objective, 1e-9));
    // Independent: an edit on the clone leaves the original alone.
    const LpIndex j = 0;
    const double lo = 0.0, up = 0.0;
    REQUIRE(copy->changeColBounds(1, &j, &lo, &up) == LpReturn::kOk);
    REQUIRE(be->colUpperData()[0] == a.col_upper[0]);
    REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.simplex_iterations == 0);
    // The clone may be destroyed first, or outlive the original.
    std::unique_ptr<BeersTestLp> second = copy->clone();
    copy.reset();
    be.reset();
    REQUIRE(second->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
  }
}

// The thread policy applies at solve time, on any thread.
TEST_CASE("LpIfaceConformanceThreads", "[lp_iface]") {
  const LpModel model = toModel(ifaceAdlittle());
  const double optimum = kAdlittleOptimum;
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    for (int fixed = 0; fixed < 2; fixed++) {
      std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
      LpSettings settings;
      settings.threads = fixed ? LpThreads::kFixed : LpThreads::kSerial;
      settings.num_threads = 1;
      REQUIRE(be->configure(settings) == LpReturn::kOk);
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      LpSolveResult result;
      std::thread worker([&be, &result] {
        be->solve(LpSolveRequest(), result);
      });
      worker.join();
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(closeRel(result.objective, optimum, 1e-7));
    }
  }
}

// An LP without columns: optimal iff every row admits 0.
TEST_CASE("LpIfaceConformanceEmptyModel", "[lp_iface]") {
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    for (int infeasible = 0; infeasible < 2; infeasible++) {
      std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
      LpModel model;
      model.num_row = 2;
      model.row_lower = {-1.0, infeasible ? 1.0 : 0.0};
      model.row_upper = {1.0, kLpInf};
      model.a_start = {0};
      model.offset = 2.5;
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      LpSolveResult result;
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status ==
              (infeasible ? LpStatus::kInfeasible : LpStatus::kOptimal));
      // Its objective is the offset.
      if (!infeasible) {
        REQUIRE(result.objective == 2.5);
        REQUIRE(be->objectiveValue() == 2.5);
      }
    }
    // Nothing at all.
    std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
    LpModel nothing;
    nothing.a_start = {0};
    REQUIRE(be->loadModel(nothing) == LpReturn::kOk);
    REQUIRE(be->numCols() == 0);
    REQUIRE(be->numRows() == 0);
  }
}

// Crossed bounds: accepted by every edit and load, reported as given; a
// crossing of at least the primal feasibility tolerance makes the next
// solve kInfeasible with no ray, no iterations and 0 work; uncrossing
// restores the LP.  A crossing far below the tolerance still solves.
TEST_CASE("LpIfaceConformanceCrossedBounds", "[lp_iface]") {
  const LpModel base = toModel(ifaceRangedLp());
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    auto requireCrossedVerdict = [](BeersTestLp& be) {
      const double effort = be.effort();
      LpSolveResult result;
      REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kInfeasible);
      REQUIRE(result.simplex_iterations == 0);
      REQUIRE(result.ipm_iterations == 0);
      REQUIRE(result.work == 0.0);
      REQUIRE(be.effort() == effort + result.work);
      bool has_ray = true;
      LpSparseVector w;
      REQUIRE(be.getFarkasRay(has_ray, w) == LpReturn::kOk);
      REQUIRE(!has_ray);
    };
    std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
    REQUIRE(be->loadModel(base) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    const double optimum = result.objective;
    // Rows, in one batch with an ordinary edit: both land.
    const LpIndex rows[2] = {1, 4};
    const double lo[2] = {5.0, -9.0}, up[2] = {4.0, 9.0};
    REQUIRE(be->changeRowBounds(2, rows, lo, up) != LpReturn::kError);
    REQUIRE(be->rowLowerData()[1] == 5.0);
    REQUIRE(be->rowUpperData()[1] == 4.0);
    REQUIRE(be->rowLowerData()[4] == -9.0);
    requireCrossedVerdict(*be);
    // The verdict holds while the row stays crossed (another edit).
    const LpIndex c0 = 0;
    const double clo = 0.0, cup = 2.5;
    REQUIRE(be->changeColBounds(1, &c0, &clo, &cup) == LpReturn::kOk);
    requireCrossedVerdict(*be);
    // Uncrossed: the LP solves again as from scratch.
    const double rlo = 2.0, rup = 6.0;
    REQUIRE(be->changeRowBounds(1, &rows[0], &rlo, &rup) == LpReturn::kOk);
    LpModel model = base;
    model.row_lower[4] = -9.0;
    model.row_upper[4] = 9.0;
    model.col_upper[0] = 2.5;
    requireMatchesScratch(*be, kind, model);
    // Columns.
    const LpIndex c1 = 1;
    const double xlo = 2.0, xup = 1.0;
    REQUIRE(be->changeColBounds(1, &c1, &xlo, &xup) != LpReturn::kError);
    REQUIRE(be->colLowerData()[1] == 2.0);
    REQUIRE(be->colUpperData()[1] == 1.0);
    requireCrossedVerdict(*be);
    const double ylo = 0.0, yup = 3.0;
    REQUIRE(be->changeColBounds(1, &c1, &ylo, &yup) == LpReturn::kOk);
    requireMatchesScratch(*be, kind, model);
    // Loads and added rows/columns may carry crossed bounds too.
    LpModel crossed = base;
    crossed.col_lower[2] = 3.0;
    crossed.col_upper[2] = 0.0;
    std::unique_ptr<BeersTestLp> fresh = conformanceSolver(kind);
    REQUIRE(fresh->loadModel(crossed) != LpReturn::kError);
    REQUIRE(fresh->colLowerData()[2] == 3.0);
    requireCrossedVerdict(*fresh);
    std::unique_ptr<BeersTestLp> grown = conformanceSolver(kind);
    REQUIRE(grown->loadModel(base) == LpReturn::kOk);
    const LpIndex start = 0, index = 0;
    const double value = 1.0, alo = 1.0, aup = -1.0;
    REQUIRE(grown->addRows(1, &alo, &aup, 1, &start, &index, &value) !=
            LpReturn::kError);
    requireCrossedVerdict(*grown);
    // A crossing far below the tolerance is solved.
    std::unique_ptr<BeersTestLp> tiny = conformanceSolver(kind);
    REQUIRE(tiny->loadModel(base) == LpReturn::kOk);
    const LpIndex r0 = 0;
    const double tlo = 4.0 + 1e-10, tup = 4.0;
    REQUIRE(tiny->changeRowBounds(1, &r0, &tlo, &tup) != LpReturn::kError);
    REQUIRE(tiny->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(closeRel(result.objective, optimum, 1e-8));
    // Both LPs snap it (to the integer end, 4) and show that, so a
    // later, tighter tolerance finds nothing crossed.
    REQUIRE(tiny->rowLowerData()[0] == 4.0);
    REQUIRE(tiny->rowUpperData()[0] == 4.0);
    LpSettings tight;
    tight.primal_feasibility_tolerance = 1e-9;
    REQUIRE(tiny->configure(tight) == LpReturn::kOk);
    REQUIRE(tiny->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
  }
}

// A lower bound of +inf or an upper bound of -inf is invalid: loads, bound
// edits and adds refuse it with kError and the model stays as it was.
TEST_CASE("LpIfaceConformanceInvalidBounds", "[lp_iface]") {
  const LpModel model = toModel(ifaceRangedLp());
  const double pairs[4][2] = {
      {kLpInf, kLpInf}, {kLpInf, -kLpInf}, {1e25, 5.0}, {5.0, -1e20}};
  REQUIRE(lpBoundsValid(-kLpInf, kLpInf));
  REQUIRE(lpBoundsValid(5.0, 4.0));  // crossed but finite: valid input
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    for (const auto& p : pairs) {
      INFO("bounds [" << p[0] << ", " << p[1] << "]");
      REQUIRE(!lpBoundsValid(p[0], p[1]));
      std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      for (int what = 0; what < 2; what++) {
        LpModel bad = model;
        (what ? bad.row_lower[1] : bad.col_lower[1]) = p[0];
        (what ? bad.row_upper[1] : bad.col_upper[1]) = p[1];
        REQUIRE(be->loadModel(bad) == LpReturn::kError);
        requireHoldsModel(*be, model);
      }
      const LpIndex one = 1;
      std::vector<double> lo(2, p[0]), up(2, p[1]);
      REQUIRE(be->changeColBounds(1, &one, &lo[0], &up[0]) ==
              LpReturn::kError);
      REQUIRE(be->changeRowBounds(1, &one, &lo[0], &up[0]) ==
              LpReturn::kError);
      REQUIRE(be->changeColBoundsRange(1, 2, lo.data(), up.data()) ==
              LpReturn::kError);
      REQUIRE(be->changeRowBoundsRange(1, 2, lo.data(), up.data()) ==
              LpReturn::kError);
      const LpIndex start = 0, index = 0;
      const double value = 1.0, cost = 0.0;
      REQUIRE(be->addRows(1, &lo[0], &up[0], 1, &start, &index, &value) ==
              LpReturn::kError);
      REQUIRE(be->addCols(1, &cost, &lo[0], &up[0], 1, &start, &index,
                          &value) == LpReturn::kError);
      requireHoldsModel(*be, model);
      LpSolveResult result;
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(closeRel(result.objective, -5.0, 1e-9));
    }
  }
}

// Out-of-range indices (and a column or row listing an index twice, or a
// coefficient that is not finite or reaches kLpLargeMatrixValue) are
// refused by every indexed call with kError and nothing changed.
TEST_CASE("LpIfaceConformanceIndexRange", "[lp_iface]") {
  const LpModel model = toModel(ifaceRangedLp());
  const LpIndex n = model.num_col, m = model.num_row;
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
    REQUIRE(be->loadModel(model) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
    const double one = 1.0, zero = 0.0;
    const std::vector<double> ones(n + m + 2, 1.0), zeros(n + m + 2, 0.0);
    const LpIndex bad_cols[2] = {-1, n};
    const LpIndex bad_rows[2] = {-1, m};
    for (int k = 0; k < 2; k++) {
      INFO("index " << bad_cols[k] << " / " << bad_rows[k]);
      REQUIRE(be->changeColCosts(1, &bad_cols[k], &one) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->changeColBounds(1, &bad_cols[k], &zero, &one) ==
              LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->changeRowBounds(1, &bad_rows[k], &zero, &one) ==
              LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->changeCoefficient(0, bad_cols[k], 1.0) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->changeCoefficient(bad_rows[k], 0, 1.0) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      // A new row naming a column that does not exist; a new column naming
      // a row that does not exist.
      const LpIndex start = 0;
      REQUIRE(be->addRows(1, &zero, &one, 1, &start, &bad_cols[k], &one) ==
              LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->addCols(1, &one, &zero, &one, 1, &start, &bad_rows[k],
                          &one) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      LpSparseVector v;
      REQUIRE(be->basisInverseRow(bad_rows[k], v) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->tableauRow(bad_rows[k], v) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->tableauColumn(bad_cols[k], v) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    }
    // An index twice in one set-form edit ("no duplicates").
    {
      const LpIndex twice[2] = {1, 1};
      const double a[2] = {0.25, 0.5}, b[2] = {0.75, 1.0};
      REQUIRE(be->changeColCosts(2, twice, a) == LpReturn::kError);
      REQUIRE(be->changeColBounds(2, twice, a, b) == LpReturn::kError);
      REQUIRE(be->changeRowBounds(2, twice, a, b) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    }
    // Ranges reaching past the end.
    REQUIRE(be->changeColCostsRange(0, n, ones.data()) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    REQUIRE(be->changeColBoundsRange(0, n, zeros.data(), ones.data()) ==
            LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    REQUIRE(be->changeRowBoundsRange(0, m, zeros.data(), ones.data()) ==
            LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    REQUIRE(be->deleteRowsRange(0, m) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    REQUIRE(be->deleteColsRange(0, n) == LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    // An index listed twice in one new row or column.
    {
      const LpIndex start = 0, twice[2] = {0, 0};
      const double values[2] = {1.0, 2.0};
      REQUIRE(be->addRows(1, &zero, &one, 2, &start, twice, values) ==
              LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
      REQUIRE(be->addCols(1, &one, &zero, &one, 2, &start, twice, values) ==
              LpReturn::kError);
      REQUIRE((be->numCols() == n && be->numRows() == m));
    }
    // Values that are not finite or reach kLpLargeMatrixValue.
    {
      const LpIndex start = 0, index = 0;
      const double values[3] = {kLpLargeMatrixValue, -2e15, std::nan("")};
      for (double v : values) {
        INFO("value " << v);
        REQUIRE(be->addRows(1, &zero, &one, 1, &start, &index, &v) ==
                LpReturn::kError);
        REQUIRE((be->numCols() == n && be->numRows() == m));
        REQUIRE(be->addCols(1, &one, &zero, &one, 1, &start, &index, &v) ==
                LpReturn::kError);
        REQUIRE((be->numCols() == n && be->numRows() == m));
      }
      // Just below the threshold is accepted (then removed again).
      const double fine = 0.5 * kLpLargeMatrixValue;
      REQUIRE(be->addCols(1, &one, &zero, &one, 1, &start, &index, &fine) ==
              LpReturn::kOk);
      REQUIRE(be->deleteColsRange(n, n) == LpReturn::kOk);
    }
    requireHoldsModel(*be, model);
    // Nothing changed: still the same optimum, warm.
    REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(closeRel(result.objective, -5.0, 1e-9));
  }
}

// A warm re-solve after crossing a column or a row is kInfeasible with no
// iterations, on factory instances of every LP and on the optimizeLp
// entry of the solver object.
void requireWarmCrossedVerdict(BeersTestLp& be, int what) {
  LpSolveRequest request;
  request.presolve = LpToggle::kOff;
  LpSolveResult result;
  REQUIRE(be.solve(request, result) != LpReturn::kError);
  REQUIRE(result.status == LpStatus::kOptimal);
  // Every warm re-solve of the uncrossed LP stays optimal.
  REQUIRE(be.solve(request, result) != LpReturn::kError);
  REQUIRE(result.status == LpStatus::kOptimal);
  const LpIndex index = 0;
  const double lo = 6.0, up = 5.0;  // crossed by 1
  if (what == 0)
    REQUIRE(be.changeColBounds(1, &index, &lo, &up) != LpReturn::kError);
  else
    REQUIRE(be.changeRowBounds(1, &index, &lo, &up) != LpReturn::kError);
  const double effort = be.effort();
  REQUIRE(be.solve(request, result) != LpReturn::kError);
  REQUIRE(result.status == LpStatus::kInfeasible);
  REQUIRE(result.simplex_iterations == 0);
  REQUIRE(result.work == 0.0);
  REQUIRE(be.effort() == effort + result.work);
  bool has_ray = true;
  LpSparseVector w;
  REQUIRE(be.getFarkasRay(has_ray, w) == LpReturn::kOk);
  REQUIRE(!has_ray);
  // Uncrossed again: warm solves are optimal.
  const double ok_lo = 0.0, ok_up = 3.0;
  if (what == 0)
    REQUIRE(be.changeColBounds(1, &index, &ok_lo, &ok_up) == LpReturn::kOk);
  else
    REQUIRE(be.changeRowBounds(1, &index, &ok_lo, &ok_up) == LpReturn::kOk);
  REQUIRE(be.solve(request, result) != LpReturn::kError);
  REQUIRE(result.status == LpStatus::kOptimal);
}

TEST_CASE("LpIfaceConformanceCrossedBoundsWarm", "[lp_iface]") {
  const LpModel model = toModel(ifaceRangedLp());
  for (BeersLpSource kind : conformanceBackends()) {
    for (int what = 0; what < 2; what++) {
      INFO("backend " << beersLpSourceName(kind) << (what ? " row" : " column"));
      std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      requireWarmCrossedVerdict(*be, what);
    }
  }
  // The optimizeLp entry of the solver object, plus a crossing that a deletion
  // and an addition carry.
  for (int what = 0; what < 2; what++) {
    INFO("optimizeLp entry" << (what ? " row" : " column"));
    std::unique_ptr<BeersTestLp> be = makeEntryLp(BeersTestEntry::kOptimizeLp);
    REQUIRE(be->loadModel(model) == LpReturn::kOk);
    requireWarmCrossedVerdict(*be, what);
  }
  {
    std::unique_ptr<BeersTestLp> be = makeEntryLp(BeersTestEntry::kOptimizeLp);
    REQUIRE(be->loadModel(model) == LpReturn::kOk);
    LpSolveRequest request;
    request.presolve = LpToggle::kOff;
    LpSolveResult result;
    REQUIRE(be->solve(request, result) == LpReturn::kOk);
    // A crossed added row, then rows deleted around it, then the crossed
    // row deleted.
    const double lo = 2.0, up = 1.0;
    const LpIndex start = 0, index = 0;
    const double value = 1.0;
    REQUIRE(be->addRows(1, &lo, &up, 1, &start, &index, &value) !=
            LpReturn::kError);
    REQUIRE(be->solve(request, result) != LpReturn::kError);
    REQUIRE(result.status == LpStatus::kInfeasible);
    REQUIRE(be->deleteRowsRange(0, 0) == LpReturn::kOk);
    REQUIRE(be->solve(request, result) != LpReturn::kError);
    REQUIRE(result.status == LpStatus::kInfeasible);
    std::vector<LpIndex> mask(be->numRows(), 0);
    mask.back() = 1;
    REQUIRE(be->deleteRowsMask(mask.data()) == LpReturn::kOk);
    REQUIRE(be->solve(request, result) != LpReturn::kError);
    REQUIRE(result.status == LpStatus::kOptimal);
  }
}

// A row-wise HighsLp built by hand, with the matrix's own num_col_ /
// num_row_ left unset (as the follower recession check builds its direction
// LP): Highs::passModel takes the dimensions from the LP, so every LP's
// load must too: a transposition with the matrix's zero dimensions drops
// every entry.
TEST_CASE("LpIfaceConformanceRowwiseHighsLp", "[lp_iface]") {
  // max x0 + x1  s.t.  x0 + 2 x1 <= 4,  3 x0 + x1 <= 6,  x >= 0:
  // optimum at (8/5, 6/5), objective 14/5.
  HighsLp lp;
  lp.num_col_ = 2;
  lp.num_row_ = 2;
  lp.sense_ = ObjSense::kMaximize;
  lp.col_cost_ = {1.0, 1.0};
  lp.col_lower_ = {0.0, 0.0};
  lp.col_upper_ = {kHighsInf, kHighsInf};
  lp.row_lower_ = {-kHighsInf, -kHighsInf};
  lp.row_upper_ = {4.0, 6.0};
  lp.a_matrix_.format_ = MatrixFormat::kRowwise;
  lp.a_matrix_.start_ = {0, 2, 4};
  lp.a_matrix_.index_ = {0, 1, 0, 1};
  lp.a_matrix_.value_ = {1.0, 2.0, 3.0, 1.0};
  REQUIRE(lp.a_matrix_.num_col_ == 0);
  REQUIRE(lp.a_matrix_.num_row_ == 0);

  LpModel model;
  REQUIRE(BeersObjectLp::fromHighsLp(lp, model) == LpReturn::kOk);
  REQUIRE(model.consistent());
  REQUIRE(model.a_value.size() == 4);
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
    REQUIRE(be->loadLp(lp) != LpReturn::kError);
    REQUIRE(be->numNonzeros() == 4);
    LpSolveResult result;
    be->solve(LpSolveRequest(), result);
    REQUIRE(result.status == LpStatus::kOptimal);
    REQUIRE(std::fabs(result.objective - 14.0 / 5.0) <= 1e-9);
    // The rvalue load takes the same path.
    std::unique_ptr<BeersTestLp> moved = conformanceSolver(kind);
    HighsLp copy = lp;
    REQUIRE(moved->loadLp(std::move(copy)) !=
            LpReturn::kError);
    REQUIRE(moved->numNonzeros() == 4);
  }
}

// An infeasible LP whose barrier iterates diverge: 20 random rows
// a_i x <= b_i on a box and their sum >= sum b_i + 1.  With no cutoff in
// the request, no LP may report kObjectiveCutoff: the barrier solve (with
// and without crossover and presolve) answers kInfeasible,
// kUnboundedOrInfeasible or kUnknown, and dual simplex then proves
// infeasibility.
static LpModel divergingInfeasibleLp() {
  const LpIndex n = 20, m = 20;
  LpModel model;
  model.num_col = n;
  model.num_row = m + 1;
  unsigned state = 7;
  auto next = [&state]() {
    state = state * 1103515245u + 12345u;
    return int((state >> 16) & 0x7fff);
  };
  for (LpIndex j = 0; j < n; j++) {
    model.col_cost.push_back(double(next() % 21) - 10.0);
    model.col_lower.push_back(-10.0);
    model.col_upper.push_back(10.0);
  }
  std::vector<std::vector<double>> a(m + 1, std::vector<double>(n, 0.0));
  double sum_b = 0.0;
  for (LpIndex i = 0; i < m; i++) {
    for (LpIndex j = 0; j < n; j++) {
      a[i][j] = double(next() % 11) - 5.0;
      a[m][j] += a[i][j];
    }
    const double b = double(next() % 7) - 3.0;
    sum_b += b;
    model.row_lower.push_back(-kLpInf);
    model.row_upper.push_back(b);
  }
  model.row_lower.push_back(sum_b + 1.0);
  model.row_upper.push_back(kLpInf);
  model.a_start.assign(1, 0);
  for (LpIndex j = 0; j < n; j++) {
    for (LpIndex i = 0; i <= m; i++)
      if (a[i][j] != 0.0) {
        model.a_index.push_back(i);
        model.a_value.push_back(a[i][j]);
      }
    model.a_start.push_back(LpIndex(model.a_index.size()));
  }
  return model;
}

TEST_CASE("LpIfaceConformanceBarrierNoSpuriousCutoff", "[lp_iface]") {
  const LpToggle crossovers[] = {LpToggle::kOff, LpToggle::kOn};
  const LpToggle presolves[] = {LpToggle::kOff, LpToggle::kOn};
  for (BeersLpSource kind : conformanceBackends()) {
    INFO("backend " << beersLpSourceName(kind));
    for (LpToggle crossover : crossovers)
      for (LpToggle presolve : presolves) {
        INFO("crossover " << int(crossover) << " presolve " << int(presolve));
        std::unique_ptr<BeersTestLp> be = conformanceSolver(kind);
        REQUIRE(be->loadModel(divergingInfeasibleLp()) == LpReturn::kOk);
        LpSolveRequest request;
        request.method = LpMethod::kBarrier;
        request.crossover = crossover;
        request.presolve = presolve;
        LpSolveResult result;
        be->solve(request, result);
        REQUIRE(result.status != LpStatus::kObjectiveCutoff);
        REQUIRE((result.status == LpStatus::kInfeasible ||
                 result.status == LpStatus::kUnboundedOrInfeasible ||
                 result.status == LpStatus::kUnknown));
        // Dual simplex proves it.
        LpSolveRequest dual;
        dual.method = LpMethod::kDualSimplex;
        dual.start = LpStart::kCold;
        be->solve(dual, result);
        REQUIRE(result.status == LpStatus::kInfeasible);
      }
  }
}
