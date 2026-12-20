// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Tests of the cold route of the node-LP engine composite (BeersLpKernel
// over the solver object): a first solve without a basis, behind the LP
// presolve when the solve runs with it (reduction, reduced LP on the
// engine, postsolved basis, clean-up on the original LP) and from the
// slack basis otherwise.  Each answer is checked against the LP's known
// status and optimum (beers/check/lp_known_optima.txt) where the table has
// the LP, and by its certificate (an Optimal answer's KKT conditions, an
// Infeasible answer's Farkas ray) against the model; the comparisons with
// the solver object's own solve on the engine (the solver-object path)
// stay where a case has them.  Also the reduction service of the solver
// object on its own, and the finish of an interior point solve.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "beers/lp_data/FeatureControlTable.h"
#include "beers/lp_data/Highs.h"
#include "beers/check/BeersLpTestKernel.h"
#include "beers/check/LpAnswerChecks.hpp"
#include "beers/check/LpKnownOptima.hpp"
#include "beers/check/LpRouteTestSupport.hpp"
#include "beers/lp_iface/BeersLpRoute.h"
#include "beers/lp_iface/LpRouteTally.h"
#include "beers/lp/Decline.h"

namespace {
using Composite = BeersLpKernel;
using beers_test::throwing::check;
using beers_test::near_relative;
using beers_test::readCheckLp;
using beers_test::setup;
LpSolveResult coldSolve(BeersTestLp& lp,
                        uint32_t hints = kLpHintColdStart | kLpHintMipTree,
                        LpMethod method = LpMethod::kDualSimplex,
                        LpCount iterations = kLpCountInf) {
  LpSolveRequest r;
  r.method = method;
  r.hints = hints;
  r.iteration_limit = iterations;
  LpSolveResult result;
  // A declined request comes back unanswered with call status kError.
  check(lp.solve(r, result) != LpReturn::kError ||
            result.route == LpSolveRoute::kUnanswered,
        "solve call");
  return result;
}
int64_t builtinSimplexSolves();
// The answer of the engine as a caller reads it: a basis with m basic
// variables, a point within the tolerances, the factor's rows.
void checkVertex(BeersLpKernel& b, const LpSolveResult& r,
                 const std::string& label) {
  check(r.basis_valid && b.basisValid(), label + ": basis");
  check(b.primalValuesValid() && b.dualValuesValid(), label + ": solution");
  check(r.max_primal_infeasibility <= 1e-6 && r.max_dual_infeasibility <= 1e-6,
        label + ": residuals");
  LpBasis basis;
  check((b.getBasis(basis), true) && basis.valid, label + ": get");
  LpIndex basic = 0;
  for (LpBasisStatus s : basis.col_status) basic += s == LpBasisStatus::kBasic;
  for (LpBasisStatus s : basis.row_status) basic += s == LpBasisStatus::kBasic;
  check(basic == b.numRows(), label + ": basic count");
  check(int(b.colValues().size()) == b.numCols() &&
            int(b.rowValues().size()) == b.numRows() &&
            int(b.colDuals().size()) == b.numCols() &&
            int(b.rowDuals().size()) == b.numRows(),
        label + ": vector sizes");
  // Row activities and bounds.
  std::vector<double> lower(size_t(b.numRows())), upper(size_t(b.numRows()));
  lower.assign(b.highs().getLp().row_lower_.begin(), b.highs().getLp().row_lower_.end());
  upper.assign(b.highs().getLp().row_upper_.begin(), b.highs().getLp().row_upper_.end());
  for (LpIndex i = 0; i < b.numRows(); ++i) {
    const double v = b.rowValues()[size_t(i)];
    check(v >= lower[size_t(i)] - 1e-6 * (1 + std::fabs(lower[size_t(i)])) &&
              v <= upper[size_t(i)] + 1e-6 * (1 + std::fabs(upper[size_t(i)])),
          label + ": row activity");
  }
  check(b.hasFactorization() && b.basicHeader() != nullptr,
        label + ": factor");
  std::vector<double> row(size_t(b.numRows()));
  check(b.basisInverseRowDense(0, row.data()) == LpReturn::kOk,
        label + ": inverse row");
}

// The known status and optimum of a check LP, or nullptr.
const beers_test::KnownLp* known(const std::string& name) {
  static const std::vector<beers_test::KnownLp> table =
      beers_test::readKnownOptima(BEERS_CHECK_KNOWN_OPTIMA);
  return beers_test::findKnownLp(table, name);
}
// An answer against the LP's known status and optimum (relative 1e-9; the
// values carry eleven significant digits); true when the table has the LP.
bool checkKnown(const std::string& name, const LpSolveResult& a,
                const std::string& label, double offset = 0, double sign = 1) {
  const beers_test::KnownLp* k = known(name);
  if (k == nullptr) return false;
  if (k->status == "optimal")
    check(a.status == LpStatus::kOptimal &&
              near_relative(a.objective, sign * k->objective + offset, 1e-9),
          label + ": known optimum " + std::to_string(sign * k->objective + offset) +
              ", answer " + lpStatusToString(a.status) + " " + std::to_string(a.objective));
  else
    check(a.status == (k->status == "infeasible" ? LpStatus::kInfeasible
                                                 : LpStatus::kUnbounded),
          label + ": known status " + k->status);
  return true;
}
// The Farkas ray of an Infeasible answer proves it on the model:
// w^T A x <= sum_i w_i (w_i > 0 ? upper_i : lower_i) has no solution in the
// column box.
void checkFarkasRay(BeersLpKernel& engine, const std::string& label) {
  LpModel m;
  check(BeersObjectLp::fromHighsLp(engine.highs().getLp(), m) == LpReturn::kOk,
        label + ": model");
  bool has_ray = false;
  LpSparseVector ray;
  check(engine.getFarkasRay(has_ray, ray) == LpReturn::kOk && has_ray,
        label + ": Farkas ray");
  double rhs = 0;
  for (LpIndex i = 0; i < m.num_row; ++i) {
    const double w = ray.array[size_t(i)];
    if (w > 0) rhs += w * m.row_upper[size_t(i)];
    if (w < 0) rhs += w * m.row_lower[size_t(i)];
  }
  double least = 0;
  for (LpIndex j = 0; j < m.num_col; ++j) {
    double a_j = 0;
    for (LpIndex q = m.a_start[size_t(j)]; q < m.a_start[size_t(j) + 1]; ++q)
      a_j += ray.array[size_t(m.a_index[size_t(q)])] * m.a_value[size_t(q)];
    if (std::fabs(a_j) < 1e-9) continue;
    least += a_j * (a_j > 0 ? m.col_lower[size_t(j)] : m.col_upper[size_t(j)]);
  }
  check(std::isfinite(rhs) && least > rhs, label + ": ray proves");
}
// An Optimal answer's certificate against the model (KKT within 1e-6, the
// tolerance of the answers' residuals here).
void checkCertificate(BeersLpKernel& engine, const std::string& label) {
  const std::string why = beers_test::optimalityCertificate(engine, 1e-6);
  check(why.empty(), label + ": optimality certificate: " + why);
}

// The reduction service of the routes' host alone: the reduced LP is
// smaller, has the LP's optimal value, and its optimal basis postsolves to
// a basis from which the original LP needs (next to) no pivot.
void reductionService() {
  const char* names[] = {"adlittle", "25fv47", "greenbea", "80bau3b", "shell"};
  for (const char* name : names) {
    LpModel m;
    check(readCheckLp(name, m), std::string(name) + ": read");
    Composite original;
    BeersTestLp small, plain;
    setup(original, m, false);
    setup(small, m, false);
    setup(plain, m, false);
    BeersLpRouteHost& host = original.routes().host();
    check(host.reducesModels(), "the host reduces models");
    LpReduction reduction;
    check(host.reduceModel(kLpInf, reduction) == LpReturn::kOk &&
              reduction.decided == LpStatus::kNotSolved,
          std::string(name) + ": reduce");
    check(reduction.changed && reduction.model.consistent() &&
              reduction.model.num_row < m.num_row &&
              reduction.model.num_col <= m.num_col &&
              reduction.model.sense == LpSense::kMinimize,
          std::string(name) + ": reduced LP is smaller");
    check(reduction.booked, std::string(name) + ": work booked by the host");
    check(!original.basisValid(),
          std::string(name) + ": the reduction leaves the solver state");
    check(small.loadModel(reduction.model) != LpReturn::kError, "load");
    LpSolveRequest r;
    r.method = LpMethod::kDualSimplex;
    r.presolve = LpToggle::kOff;
    LpSolveResult rs, ps, os;
    small.solve(r, rs);
    plain.solve(r, ps);
    check(rs.status == LpStatus::kOptimal && ps.status == LpStatus::kOptimal,
          std::string(name) + ": solves");
    // The reduced LP has the LP's optimal value: both at the known optimum.
    check(checkKnown(name, rs, std::string(name) + ": reduced LP") &&
              checkKnown(name, ps, std::string(name) + ": original LP"),
          std::string(name) + ": in the table of known optima");
    LpBasis reduced_basis, basis;
    small.getBasis(reduced_basis);
    std::vector<double> x;
    check(host.expandReduced(reduced_basis, small.colValues(),
                             small.colDuals(), small.rowDuals(), basis,
                             x) == LpReturn::kOk,
          std::string(name) + ": expand");
    check(basis.valid && int(basis.col_status.size()) == m.num_col &&
              int(basis.row_status.size()) == m.num_row &&
              int(x.size()) == m.num_col,
          std::string(name) + ": postsolved basis");
    LpIndex basic = 0;
    for (LpBasisStatus st : basis.col_status)
      basic += st == LpBasisStatus::kBasic;
    for (LpBasisStatus st : basis.row_status)
      basic += st == LpBasisStatus::kBasic;
    check(basic == m.num_row, std::string(name) + ": basic count");
    double objective = m.offset;
    for (LpIndex j = 0; j < m.num_col; ++j)
      objective += m.col_cost[size_t(j)] * x[size_t(j)];
    check(near_relative(objective, ps.objective, 1e-7),
          std::string(name) + ": postsolved point");
    check(original.setBasis(basis) != LpReturn::kError, "set basis");
    original.solve(r, os);
    check(os.status == LpStatus::kOptimal &&
              near_relative(os.objective, ps.objective, 1e-9),
          std::string(name) + ": clean-up objective");
    check(os.simplex_iterations <= ps.simplex_iterations / 10,
          std::string(name) + ": the postsolved basis is (nearly) optimal");
    host.releaseReduction();
    check(host.expandReduced(reduced_basis, small.colValues(),
                             small.colDuals(), small.rowDuals(), basis,
                             x) == LpReturn::kError,
          std::string(name) + ": no reduction held");
  }
}

// With LP presolve on: the reduction removes rows and columns, the engine
// solves the reduced LP, the postsolved basis is cleaned up on the original
// LP by the engine, and the answer is the LP's known optimum or status, or,
// for an LP outside the table, optimal by its certificate.
void presolvedColdSolves() {
  const char* names[] = {"adlittle", "afiro",    "25fv47",  "e226",
                         "etamacro", "israel",   "perold",  "scrs8",
                         "shell",    "stair",    "standata", "standmps",
                         "sctest",   "refinery", "forest6", "greenbea",
                         "80bau3b",  "lseu",     "p0548",   "egout",
                         "bell5",    "flugpl",   "gesa2",   "dcmulti",
                         "qap04"};
  int answered = 0, reduced = 0, cleanup_free = 0, certified_only = 0;
  for (const char* name : names) {
    LpModel m;
    check(readCheckLp(name, m), std::string(name) + ": read");
    Composite engine;
    setup(engine, m, true);
    check(!engine.basisValid(), std::string(name) + ": no basis");
    const LpSolveResult a = coldSolve(engine);
    const BeersLpNodeStats& s = engine.nodeStats();
    const BeersLpColdStats& cs = engine.coldStats();
    check(cs.solves == 1 && cs.shaped == 1,
          std::string(name) + ": offered and shaped");
    if (a.route == LpSolveRoute::kUnanswered) {
      // No other simplex stands behind the engine: the request comes back
      // unanswered.
      check(a.status == LpStatus::kUnknown &&
                a.call_status == LpReturn::kError && cs.declined == 1 &&
                !engine.primalValuesValid(),
            std::string(name) + ": a decline is returned unanswered");
      std::cout << "  " << name << ": declined" << std::endl;
      continue;
    }
    const bool in_table = checkKnown(name, a, name);
    if (a.status != LpStatus::kOptimal) {
      std::cout << "  " << name << ": " << lpStatusToString(a.status)
                << (a.route == LpSolveRoute::kSpecialised
                        ? " (engine)"
                        : " (object's own solve)")
                << std::endl;
      // (an LP of the set that is not feasible and bounded)
      check(a.status == LpStatus::kInfeasible ||
                a.status == LpStatus::kUnbounded,
            std::string(name) + ": decided");
      continue;
    }
    if (!in_table) ++certified_only;
    check(a.route == LpSolveRoute::kSpecialised,
          std::string(name) + ": answered by the engine");
    ++answered;
    check(cs.accepted == 1 && cs.reductions == 1,
          std::string(name) + ": one reduction");
    if (cs.reduced_optimal == 1) {
      ++reduced;
      check(s.native_starts == 1 && s.slack_starts == 0,
            std::string(name) + ": clean-up from the postsolved basis");
      if (cs.cleanup_iterations == 0) ++cleanup_free;
      check(a.simplex_iterations ==
                cs.reduced_iterations + cs.cleanup_iterations,
            std::string(name) + ": iterations");
    }
    checkVertex(engine, a, name);
    checkCertificate(engine, name);
    // The LP continues warm on the engine: one column bound tightened.
    const double x0 = engine.colValues()[0];
    double lower = 0, upper = 0;
    lower = engine.highs().getLp().col_lower_[0];
    upper = engine.highs().getLp().col_upper_[0];
    if (x0 > lower + 1e-3) {
      const LpIndex col = 0;
      const double fixed = lower > -kLpInfiniteBound ? lower : x0 - 1.0;
      engine.changeColBounds(1, &col, &lower, &fixed);
      const LpSolveResult c = coldSolve(engine, kLpHintMipTree);
      // The edited LP has no stored optimum: its answer by its certificate.
      check(c.status == LpStatus::kOptimal || c.status == LpStatus::kInfeasible,
            std::string(name) + ": warm status " + lpStatusToString(c.status));
      if (c.status == LpStatus::kOptimal)
        checkCertificate(engine, std::string(name) + " warm");
      else if (c.status == LpStatus::kInfeasible && c.basis_valid)
        checkFarkasRay(engine, std::string(name) + " warm");
    }
  }
  std::cout << "cold route behind presolve: " << answered << " of "
            << sizeof(names) / sizeof(names[0]) << " answered, " << reduced
            << " through a reduced LP, " << cleanup_free
            << " with no clean-up pivot, " << certified_only
            << " optimal by certificate alone (not in the table)" << std::endl;
  check(answered >= 23, "the engine answers almost every cold solve");
  check(reduced >= 15, "presolve reduces most of the LPs");
}


// A maximisation: the reduced LP is the minimisation form, the answer the
// original's.
void maximisation() {
  for (const char* name : {"adlittle", "sctest", "israel", "e226"}) {
    LpModel m;
    check(readCheckLp(name, m), std::string(name) + ": read");
    LpModel max = m;
    max.sense = LpSense::kMaximize;
    for (double& c : max.col_cost) c = -c;
    max.offset = -m.offset + 3.5;
    Composite engine, objectPath, minimise;
    setup(engine, max, true);
    setup(objectPath, max, true);
    setup(minimise, m, true);
    objectPath.enableNodeLp(false);
    minimise.enableNodeLp(false);
    const LpSolveResult a = coldSolve(engine), b = coldSolve(objectPath),
                        c = coldSolve(minimise);
    check(a.status == LpStatus::kOptimal && b.status == LpStatus::kOptimal,
          std::string(name) + ": max status");
    check(near_relative(a.objective, b.objective, 1e-9) &&
              near_relative(a.objective, -c.objective + 3.5, 1e-9),
          std::string(name) + ": max objective");
    check(a.route == LpSolveRoute::kSpecialised,
          std::string(name) + ": max answered by the engine");
    // The known optimum of the maximisation: max -c^T x - offset + 3.5 is
    // 3.5 minus the minimum (with the LP's objective constant).
    checkKnown(name, a, std::string(name) + " max", 3.5, -1.0);
    checkCertificate(engine, std::string(name) + " max");
    check(engine.coldStats().reduced_optimal == 1,
          std::string(name) + ": max through the reduced LP");
    checkVertex(engine, a, std::string(name) + " max");
    // Duals in the model's sense: the dual objective equals the answer.
    double la = max.offset, lb = max.offset;
    std::vector<double> lower(size_t(m.num_row)), upper(size_t(m.num_row));
    lower.assign(engine.highs().getLp().row_lower_.begin(), engine.highs().getLp().row_lower_.end());
    upper.assign(engine.highs().getLp().row_upper_.begin(), engine.highs().getLp().row_upper_.end());
    for (LpIndex i = 0; i < m.num_row; ++i) {
      const double ya = engine.rowDuals()[size_t(i)];
      const double yb = objectPath.rowDuals()[size_t(i)];
      la += ya * engine.rowValues()[size_t(i)];
      lb += yb * objectPath.rowValues()[size_t(i)];
    }
    for (LpIndex j = 0; j < m.num_col; ++j) {
      la += engine.colDuals()[size_t(j)] * engine.colValues()[size_t(j)];
      lb += objectPath.colDuals()[size_t(j)] * objectPath.colValues()[size_t(j)];
    }
    check(near_relative(la, a.objective, 1e-6) && near_relative(lb, b.objective, 1e-6),
          std::string(name) + ": max dual objective");
  }
}

// An infeasible LP: the engine's answer carries a Farkas ray of the
// original LP, except behind presolve when the reduced LP is proven
// infeasible (answered without a basis, as the object's own solve does).
void infeasibleRoot() {
  int answered = 0, no_basis = 0;
  for (const char* name : {"klein1", "woodinfe", "galenet", "bgetam", "box1",
                           "ex72a"}) {
    LpModel m;
    if (!readCheckLp(name, m)) continue;
    for (bool presolve : {true, false}) {
      Composite engine, objectPath;
      setup(engine, m, presolve);
      setup(objectPath, m, false);
      objectPath.enableNodeLp(false);
      const LpSolveResult a = coldSolve(engine), b = coldSolve(objectPath);
      const std::string label =
          std::string(name) + (presolve ? " presolve" : " plain");
      check(b.status == LpStatus::kInfeasible, label + ": solver-object path");
      check(a.status == LpStatus::kInfeasible, label + ": status");
      check(checkKnown(name, a, label), label + ": in the table of known statuses");
      if (a.route != LpSolveRoute::kSpecialised) continue;
      ++answered;
      // An infeasible reduced LP is answered without a basis and without a
      // ray, as the solver object's presolved solve answers it.
      if (!a.basis_valid) {
        check(presolve, label + ": no basis only behind presolve");
        ++no_basis;
        continue;
      }
      bool has_ray = false;
      LpSparseVector ray;
      check(engine.getFarkasRay(has_ray, ray) == LpReturn::kOk && has_ray,
            label + ": Farkas ray");
      // w^T A x <= sum_i w_i (w_i > 0 ? upper_i : lower_i) has no solution
      // in the column box.
      std::vector<double> lower(size_t(m.num_row)), upper(size_t(m.num_row));
      lower.assign(engine.highs().getLp().row_lower_.begin(), engine.highs().getLp().row_lower_.end());
    upper.assign(engine.highs().getLp().row_upper_.begin(), engine.highs().getLp().row_upper_.end());
      double rhs = 0;
      for (LpIndex i = 0; i < m.num_row; ++i) {
        const double w = ray.array[size_t(i)];
        if (w > 0) rhs += w * upper[size_t(i)];
        if (w < 0) rhs += w * lower[size_t(i)];
      }
      double least = 0;
      for (LpIndex j = 0; j < m.num_col; ++j) {
        double a_j = 0;
        for (LpIndex q = m.a_start[size_t(j)]; q < m.a_start[size_t(j) + 1];
             ++q)
          a_j += ray.array[size_t(m.a_index[size_t(q)])] * m.a_value[size_t(q)];
        if (std::fabs(a_j) < 1e-9) continue;
        least += a_j * (a_j > 0 ? m.col_lower[size_t(j)]
                                : m.col_upper[size_t(j)]);
      }
      check(std::isfinite(rhs) && least > rhs, label + ": ray proves");
    }
  }
  std::cout << "cold route, infeasible LPs: " << answered
            << " answered by the engine, " << no_basis
            << " from the reduced LP without a basis" << std::endl;
  check(answered >= 6, "the engine answers infeasible cold solves");
}

// An unbounded LP: the dual path cannot answer it; the primal simplex from
// the slack basis ends with a verified ray.
void unboundedRoot() {
  // min -x - y, x - y <= 1, -x + y <= 2, x, y >= 0 (unbounded along (1, 1)),
  // with two further rows and columns presolve removes.
  LpModel m;
  m.num_col = 4;
  m.num_row = 4;
  m.col_cost = {-1, -1, 1, 0};
  m.col_lower = {0, 0, 0, 1};
  m.col_upper = {kLpInf, kLpInf, 5, 1};
  m.row_lower = {-kLpInf, -kLpInf, 1, -kLpInf};
  m.row_upper = {1, 2, kLpInf, 10};
  // columns: x (rows 0, 1), y (rows 0, 1), z (row 2), t (rows 2, 3)
  m.a_start = {0, 2, 4, 5, 7};
  m.a_index = {0, 1, 0, 1, 2, 2, 3};
  m.a_value = {1, -1, -1, 1, 1, 1, 1};
  check(m.consistent(), "unbounded model");
  for (bool presolve : {true, false}) {
    Composite engine, objectPath;
    setup(engine, m, presolve);
    setup(objectPath, m, false);
    objectPath.enableNodeLp(false);
    const LpSolveResult a = coldSolve(engine), b = coldSolve(objectPath);
    const std::string label = presolve ? "unbounded presolve" : "unbounded";
    check(b.status == LpStatus::kUnbounded, label + ": solver-object path");
    check(a.status == LpStatus::kUnbounded, label + ": status");
    check(a.route == LpSolveRoute::kSpecialised,
          label + ": answered by the engine");
    check(a.primal_status == LpSolutionStatus::kFeasible &&
              engine.primalValuesValid(),
          label + ": feasible point");
    const std::vector<double>& x = engine.colValues();
    check(x[0] - x[1] <= 1 + 1e-7 && -x[0] + x[1] <= 2 + 1e-7 &&
              x[0] >= -1e-7 && x[1] >= -1e-7,
          label + ": point feasible");
  }
}

// Limits and the method: an iteration limit that ends the reduced LP's
// solve is answered without a basis; a primal request is answered from the
// slack basis by the engine's dual simplex, as a dual request; a request on
// an LP that holds a basis is not a cold solve.
void limitsAndShape() {
  LpModel m;
  check(readCheckLp("25fv47", m), "read");
  {
    Composite engine;
    setup(engine, m, true);
    const LpSolveResult a = coldSolve(
        engine, kLpHintColdStart | kLpHintMipTree, LpMethod::kDualSimplex, 20);
    check(a.status == LpStatus::kIterationLimit && !a.basis_valid &&
              a.simplex_iterations == 20,
          "iteration limit in the reduced LP");
    check(a.route == LpSolveRoute::kSpecialised && !engine.basisValid(),
          "answered without a basis");
    LpSolveResult state;
    check(engine.currentSolveState(state) == LpReturn::kOk &&
              state.status == LpStatus::kIterationLimit,
          "solve state of an answer without a basis");
    check(engine.coldStats().no_basis == 1, "counted");
    // The next cold request solves the LP.
    const LpSolveResult c = coldSolve(engine);
    check(c.status == LpStatus::kOptimal &&
              c.route == LpSolveRoute::kSpecialised,
          "solved after the limit");
  }
  {
    Composite engine, objectPath, dual;
    setup(engine, m, true);
    setup(objectPath, m, true);
    setup(dual, m, true);
    objectPath.enableNodeLp(false);
    const LpSolveResult a = coldSolve(engine, kLpHintColdStart | kLpHintMipTree,
                                      LpMethod::kPrimalSimplex),
                        b = coldSolve(objectPath,
                                      kLpHintColdStart | kLpHintMipTree,
                                      LpMethod::kPrimalSimplex),
                        d = coldSolve(dual, kLpHintColdStart | kLpHintMipTree);
    check(a.status == LpStatus::kOptimal && near_relative(a.objective, b.objective, 1e-9),
          "primal request");
    checkKnown("25fv47", a, "primal request");
    check(a.route == LpSolveRoute::kSpecialised, "primal request answered");
    check(engine.coldStats().reduced_iterations > 0 &&
              engine.coldStats().reduced_iterations ==
                  dual.coldStats().reduced_iterations &&
              a.simplex_iterations == d.simplex_iterations,
          "primal request: the dual simplex's solve");
    // A second request with the hint: the LP holds a basis now.
    LpRouteCounts before, after;
    lpRouteTallyRead(before);
    const LpSolveResult c = coldSolve(engine);
    lpRouteTallyRead(after);
    check(c.status == LpStatus::kOptimal, "warm request with the cold hint");
    const int k = int(LpRouteClass::kCold);
    check(after.cls[k].unshaped == before.cls[k].unshaped + 1 &&
              after.refused[k][int(LpRouteRefusal::kStart)] ==
                  before.refused[k][int(LpRouteRefusal::kStart)] + 1,
          "a request with a basis is refused by the start rule");
  }
  {
    // A primal request on an LP without costs (the MIP's request for a
    // cold zero-cost root): the reduced LP is solved by the engine's dual
    // simplex, pivot for pivot the dual request's solve, and any feasible
    // basis is the optimum.
    LpModel z = m;
    std::fill(z.col_cost.begin(), z.col_cost.end(), 0.0);
    Composite primal, dual;
    setup(primal, z, true);
    setup(dual, z, true);
    const LpSolveResult a = coldSolve(primal, kLpHintColdStart | kLpHintMipTree,
                                      LpMethod::kPrimalSimplex),
                        b = coldSolve(dual);
    const BeersLpColdStats &sa = primal.coldStats(), &sb = dual.coldStats();
    check(a.status == LpStatus::kOptimal && a.objective == 0 &&
              a.route == LpSolveRoute::kSpecialised && sa.reductions == 1,
          "zero-cost primal request answered behind presolve");
    check(sa.reduced_iterations > 0 &&
              sa.reduced_iterations == sb.reduced_iterations,
          "zero-cost primal request: the dual simplex's reduced solve");
    checkVertex(primal, a, "zero-cost primal request");
  }
  {
    // Without presolve: the original LP from the slack basis.
    Composite engine, objectPath;
    setup(engine, m, false);
    setup(objectPath, m, false);
    objectPath.enableNodeLp(false);
    const LpSolveResult a = coldSolve(engine), b = coldSolve(objectPath);
    check(a.status == LpStatus::kOptimal && near_relative(a.objective, b.objective, 1e-9),
          "no presolve");
    checkKnown("25fv47", a, "no presolve");
    const BeersLpNodeStats& s = engine.nodeStats();
    const BeersLpColdStats& cs = engine.coldStats();
    check(a.route == LpSolveRoute::kSpecialised && cs.reductions == 0 &&
              s.slack_starts == 1,
          "no presolve: slack start");
  }
  {
    // A pure-pair model's root: the pair-tree hint, then the root route's
    // re-solves continue on the engine's state.
    Composite engine, objectPath;
    setup(engine, m, true);
    setup(objectPath, m, true);
    objectPath.enableNodeLp(false);
    const uint32_t cold = kLpHintColdStart | kLpHintBilevelPairTree;
    const LpSolveResult a = coldSolve(engine, cold), b = coldSolve(objectPath, cold);
    check(a.status == LpStatus::kOptimal && near_relative(a.objective, b.objective, 1e-9),
          "pair model");
    checkKnown("25fv47", a, "pair model");
    check(a.route == LpSolveRoute::kSpecialised, "pair model answered");
    const int64_t loads = engine.nodeStats().loads;
    const LpSolveResult c =
        coldSolve(engine, kLpHintBilevelRoot | kLpHintBilevelPairTree);
    check(c.status == LpStatus::kOptimal &&
              c.route == LpSolveRoute::kSpecialised &&
              c.simplex_iterations == 0 && engine.nodeStats().loads == loads,
          "root re-solve continues the cold solve's state");
  }
  {
    // A raised interrupt and a spent time limit are refused by rule.
    Composite engine;
    setup(engine, m, true);
    std::atomic<bool> stop(true);
    LpSolveRequest r;
    r.method = LpMethod::kDualSimplex;
    r.hints = kLpHintColdStart | kLpHintMipTree;
    r.interrupt = &stop;
    LpSolveResult result;
    engine.solve(r, result);
    check(result.route != LpSolveRoute::kSpecialised, "interrupt refused");
    check(engine.coldStats().shaped == 0, "not shaped");
  }
}
// Declines, by fault injection: a failed reduced solve is answered from
// the slack basis on the original LP; a failed clean-up hands the request
// to the object's own solve, which starts from the postsolved basis; a failed
// solve from slack hands it over whole.  The tally counts each decline by
// stage and reason.
void declines() {
  LpModel m;
  check(readCheckLp("25fv47", m), "read");
  Composite objectPath;
  setup(objectPath, m, true);
  objectPath.enableNodeLp(false);
  const LpSolveResult b = coldSolve(objectPath);
  checkKnown("25fv47", b, "declines: solver-object path");
  const int reduced = 1 << int(LpColdStage::kReduced),
            cleanup = 1 << int(LpColdStage::kCleanup),
            direct = 1 << int(LpColdStage::kDirect);
  const int reason = int(beers::lp::Decline::kPivotRejected);
  const int k = int(LpRouteClass::kCold);
  {
    Composite engine;
    setup(engine, m, true);
    engine.failColdStagesForTesting(reduced);
    LpRouteCounts t0, t1;
    lpRouteTallyRead(t0);
    const LpSolveResult a = coldSolve(engine);
    lpRouteTallyRead(t1);
    const BeersLpNodeStats& s = engine.nodeStats();
    const BeersLpColdStats& cs = engine.coldStats();
    check(a.status == LpStatus::kOptimal && near_relative(a.objective, b.objective, 1e-9),
          "reduced fails: answer");
    check(a.route == LpSolveRoute::kSpecialised && cs.accepted == 1 &&
              cs.reduced_optimal == 0 && s.slack_starts == 1 &&
              cs.unreliable[int(LpColdStage::kReduced)][reason] == 1,
          "reduced fails: answered from the slack basis");
    check(t1.cls[k].answered == t0.cls[k].answered + 1 &&
              t1.cls[k].declined == t0.cls[k].declined,
          "reduced fails: no decline in the tally");
    checkVertex(engine, a, "reduced fails");
  }
  {
    Composite engine;
    setup(engine, m, true);
    engine.failColdStagesForTesting(cleanup);
    LpRouteCounts t0, t1;
    lpRouteTallyRead(t0);
    const int64_t builtin0 = builtinSimplexSolves();
    const LpSolveResult a = coldSolve(engine);
    lpRouteTallyRead(t1);
    const BeersLpColdStats& cs = engine.coldStats();
    check(a.status == LpStatus::kUnknown && a.call_status == LpReturn::kError &&
              !engine.primalValuesValid() && !engine.dualValuesValid(),
          "clean-up fails: unanswered");
    check(a.route == LpSolveRoute::kUnanswered &&
              cs.declined == 1 && cs.reduced_optimal == 1 &&
              builtinSimplexSolves() == builtin0,
          "clean-up fails: no HiGHS simplex after a decline");
    check(t1.cls[k].declined == t0.cls[k].declined + 1 &&
              t1.cold_declines[int(LpColdStage::kCleanup)][reason] ==
                  t0.cold_declines[int(LpColdStage::kCleanup)][reason] + 1,
          "clean-up fails: tally by stage and reason");
    check(std::string(lpRouteColdStageName(LpColdStage::kCleanup)) ==
                  "clean-up" &&
              std::string(lpRouteColdReasonName(reason)) ==
                  beers::lp::declineName(beers::lp::Decline::kPivotRejected),
          "names");
    // The LP continues on the engine afterwards.
    engine.failColdStagesForTesting(0);
    const LpSolveResult c = coldSolve(engine, kLpHintMipTree);
    check(c.status == LpStatus::kOptimal &&
              c.route == LpSolveRoute::kSpecialised &&
              near_relative(c.objective, b.objective, 1e-9),
          "clean-up fails: next solve on the engine");
  }
  {
    Composite engine;
    setup(engine, m, true);
    engine.failColdStagesForTesting(reduced | direct);
    LpRouteCounts t0, t1;
    lpRouteTallyRead(t0);
    const int64_t builtin0 = builtinSimplexSolves();
    const LpSolveResult a = coldSolve(engine);
    lpRouteTallyRead(t1);
    const BeersLpColdStats& cs = engine.coldStats();
    check(a.status == LpStatus::kUnknown && a.call_status == LpReturn::kError &&
              builtinSimplexSolves() == builtin0,
          "all fail: unanswered, no HiGHS simplex");
    check(a.route == LpSolveRoute::kUnanswered &&
              cs.declined == 1 &&
              cs.unreliable[int(LpColdStage::kDirect)][reason] == 2,
          "all fail: dual and primal solve from slack tried");
    check(t1.cold_declines[int(LpColdStage::kDirect)][reason] ==
              t0.cold_declines[int(LpColdStage::kDirect)][reason] + 1 &&
              t1.cls[k].declined_iterations > t0.cls[k].declined_iterations &&
              t1.cls[k].standard_iterations == t0.cls[k].standard_iterations,
          "all fail: tally");
  }
}
// The finish of an interior point solve on the engine: a barrier solve with
// crossover whose clean-up is left to the caller (crossover_cleanup kOff)
// runs no HiGHS simplex and returns the postsolved crossover basis; the
// engine re-solves the LP from it to the optimum of the barrier solve that
// finishes on its own.
int64_t builtinSimplexSolves() {
  LpRouteCounts c;
  lpRouteTallyRead(c);
  return c.builtin_simplex_solves;
}
void crossoverBasisToEngine() {
  const char* names[] = {"adlittle", "afiro", "25fv47", "e226", "israel",
                         "scrs8",    "shell", "stair", "greenbea", "80bau3b"};
  LpSolveRequest barrier;
  barrier.method = LpMethod::kBarrier;
  barrier.crossover = LpToggle::kOn;
  int own_cleanups = 0, unknown = 0;
  for (const char* name : names) {
    const std::string label(name);
    LpModel m;
    check(readCheckLp(name, m), label + ": read");
    BeersTestLp finished, ipm;
    setup(finished, m, true);
    setup(ipm, m, true);
    LpSolveResult r;
    int64_t before = builtinSimplexSolves();
    check(finished.solve(barrier, r) != LpReturn::kError &&
              r.status == LpStatus::kOptimal,
          label + ": barrier solve that finishes on its own");
    const bool own_cleanup = builtinSimplexSolves() > before;
    own_cleanups += own_cleanup;
    check(checkKnown(name, r, label + ": barrier solve"), label + ": in the table of known optima");
    const double optimum = known(name)->objective;
    LpSolveRequest basis_only = barrier;
    basis_only.crossover_cleanup = LpToggle::kOff;
    LpSolveResult a;
    before = builtinSimplexSolves();
    check(ipm.solve(basis_only, a) != LpReturn::kError, label + ": solve");
    check(builtinSimplexSolves() == before, label + ": no HiGHS simplex");
    check(a.status == LpStatus::kOptimal || a.status == LpStatus::kUnknown,
          label + ": status " + lpStatusToString(a.status));
    unknown += a.status == LpStatus::kUnknown;
    LpBasis basis;
    check(a.basis_valid && (ipm.getBasis(basis), true) && basis.valid,
          label + ": crossover basis");
    // The request's setting does not outlive it: the next barrier solve
    // from scratch finishes on its own again.
    LpSolveResult again;
    check(ipm.clearSolverState() != LpReturn::kError, label + ": clear");
    before = builtinSimplexSolves();
    check(ipm.solve(barrier, again) != LpReturn::kError &&
              again.status == LpStatus::kOptimal &&
              near_relative(again.objective, optimum, 1e-9) &&
              (builtinSimplexSolves() > before) == own_cleanup,
          label + ": the next barrier solve finishes on its own");
    // The engine finishes the solve from the crossover basis.
    Composite engine;
    setup(engine, m, false);
    check(engine.setBasis(basis) != LpReturn::kError, label + ": install");
    before = builtinSimplexSolves();
    const LpSolveResult e = coldSolve(engine, kLpHintMipTree);
    check(builtinSimplexSolves() == before,
          label + ": the engine's finish runs no HiGHS simplex");
    check(e.status == LpStatus::kOptimal &&
              e.route == LpSolveRoute::kSpecialised,
          label + ": engine finish " + lpStatusToString(e.status));
    check(near_relative(e.objective, optimum, 1e-7), label + ": objective");
    checkVertex(engine, e, label);
    checkCertificate(engine, label + " engine finish");
  }
  std::cout << "crossover basis to the engine: "
            << sizeof(names) / sizeof(names[0]) << " LPs, " << unknown
            << " handed over unconfirmed, " << own_cleanups
            << " barrier solves with a HiGHS simplex clean-up"
            << std::endl;
  // The instrument is live: the LP's own finish runs the HiGHS simplex
  // simplex after postsolve.
  check(own_cleanups > 0, "HiGHS simplex clean-ups counted");
}
}  // namespace

int main() {
  // The solver objects without routes run the HiGHS simplex: the barrier
  // solve that finishes on its own runs its clean-up (the instrument of
  // crossoverBasisToEngine) and the reduction service's solves use it; no
  // answer is compared with it (known optima and certificates are the
  // checks).  The routes above it are those of beers-lp as configured.
  beers::set_simplex_solver_process_default("highs");
  try {
    reductionService();
    presolvedColdSolves();
    maximisation();
    infeasibleRoot();
    unboundedRoot();
    limitsAndShape();
    declines();
    crossoverBasisToEngine();
  } catch (const std::exception& e) {
    std::cerr << "FAILED: " << e.what() << std::endl;
    return 1;
  }
  std::cout << "Beers LP cold route tests passed\n";
  return 0;
}
