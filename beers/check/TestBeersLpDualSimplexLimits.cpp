// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The limits part of beers-test-lp-dual-simplex (also run with hand): the
// objective sense and the limit statuses.  A maximize LP against its
// negated minimize twin (every export bit for bit, duals against the reference's
// at the same basis, cutoff, iteration limit, cost edits, infeasible with
// its ray), Interrupted, the engine's own iteration cap (iterationCap test
// hook; dual loop and primal phase 2) with a usable basis, and a 0.1 s time
// limit on a slow-iteration LP.
#include "BeersLpDualSimplexTestSupport.hpp"

namespace beers_lp_dual_simplex_test {

// The maximize twin of a minimize model: costs and offset negated.
LpModel maximizeTwin(const LpModel& md) {
  LpModel mx = md;
  mx.sense = LpSense::kMaximize;
  for (double& c : mx.col_cost) c = -c;
  mx.offset = -md.offset;
  return mx;
}

bool sameBasis(const LpBasis& a, const LpBasis& b) {
  return a.valid == b.valid && a.col_status == b.col_status && a.row_status == b.row_status;
}

// Equal statuses, except the side of a fixed variable (lower == upper),
// which the reference takes from its dual's sign.
bool sameBasisUpToFixed(const LpModel& md, const LpBasis& a, const LpBasis& b) {
  if (a.valid != b.valid || a.col_status.size() != b.col_status.size() || a.row_status.size() != b.row_status.size())
    return false;
  auto same = [](LpBasisStatus x, LpBasisStatus y, bool fixed) {
    if (x == y) return true;
    const bool sides = (x == LpBasisStatus::kLower || x == LpBasisStatus::kUpper) &&
                       (y == LpBasisStatus::kLower || y == LpBasisStatus::kUpper);
    return fixed && sides;
  };
  for (size_t j = 0; j < a.col_status.size(); ++j)
    if (!same(a.col_status[j], b.col_status[j], md.col_lower[j] == md.col_upper[j])) return false;
  for (size_t i = 0; i < a.row_status.size(); ++i)
    if (!same(a.row_status[i], b.row_status[i], md.row_lower[i] == md.row_upper[i])) return false;
  return true;
}

// Reference of a model in its own sense, with duals and basis;
// start (optional): the basis the native solve starts from.
struct SenseReference {
  HighsModelStatus status = HighsModelStatus::kNotset;
  double objective = 0;
  std::vector<double> colDual, rowDual;
  LpBasis basis;
};
// The reference: a fresh solver object solved by the HiGHS simplex.
SenseReference senseReference(const LpModel& md, const LpBasis* start = nullptr) {
  Highs h;
  h.setOptionValue("bilevel_simplex_solver", simplexSolverName(ObjectSimplex::kHighs));
  h.setOptionValue("output_flag", false);
  h.setOptionValue("presolve", "off");
  h.setOptionValue("solver", "simplex");
  h.setOptionValue("threads", 1);
  HighsLp lp;
  lp.num_col_ = md.num_col;
  lp.num_row_ = md.num_row;
  lp.sense_ = md.sense == LpSense::kMaximize ? ObjSense::kMaximize : ObjSense::kMinimize;
  lp.offset_ = md.offset;
  lp.col_cost_ = md.col_cost;
  lp.col_lower_ = md.col_lower;
  lp.col_upper_ = md.col_upper;
  lp.row_lower_ = md.row_lower;
  lp.row_upper_ = md.row_upper;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = md.num_col;
  lp.a_matrix_.num_row_ = md.num_row;
  lp.a_matrix_.start_.assign(md.a_start.begin(), md.a_start.end());
  lp.a_matrix_.index_.assign(md.a_index.begin(), md.a_index.end());
  lp.a_matrix_.value_ = md.a_value;
  h.passModel(lp);
  if (start) {
    HighsBasis hb;
    auto map = [](LpBasisStatus s) {
      switch (s) {
        case LpBasisStatus::kBasic:
          return HighsBasisStatus::kBasic;
        case LpBasisStatus::kUpper:
          return HighsBasisStatus::kUpper;
        case LpBasisStatus::kZero:
          return HighsBasisStatus::kZero;
        default:
          return HighsBasisStatus::kLower;
      }
    };
    for (LpBasisStatus s : start->col_status) hb.col_status.push_back(map(s));
    for (LpBasisStatus s : start->row_status) hb.row_status.push_back(map(s));
    hb.valid = true;
    h.setBasis(hb);
  }
  runCounted(h, ObjectSimplex::kHighs);
  SenseReference r;
  r.status = h.getModelStatus();
  r.objective = h.getInfo().objective_function_value;
  if (r.status == HighsModelStatus::kOptimal) {
    r.colDual = h.getSolution().col_dual;
    r.rowDual = h.getSolution().row_dual;
    const HighsBasis& hb = h.getBasis();
    auto map = [](HighsBasisStatus s) {
      switch (s) {
        case HighsBasisStatus::kBasic:
          return LpBasisStatus::kBasic;
        case HighsBasisStatus::kUpper:
          return LpBasisStatus::kUpper;
        case HighsBasisStatus::kZero:
          return LpBasisStatus::kZero;
        default:
          return LpBasisStatus::kLower;
      }
    };
    for (HighsBasisStatus s : hb.col_status) r.basis.col_status.push_back(map(s));
    for (HighsBasisStatus s : hb.row_status) r.basis.row_status.push_back(map(s));
    r.basis.valid = hb.valid;
  }
  return r;
}

// Every export of the maximize engine against its minimize twin: the
// engines run the same internal LP, so values and the basis are equal and
// the objective, bound, duals, reduced costs and costs are the negated
// ones, bit for bit.
void checkTwinExports(const std::string& tag, const LpModel& md, const DualSimplex& lo, const DualSimplex& hi,
                      const Result& rl, const Result& rh) {
  check(rl.status == rh.status, tag + ": status " + statusName(rl.status) + " / " + statusName(rh.status));
  check(rl.iterations == rh.iterations, tag + ": iterations");
  check(rh.objective == -rl.objective, tag + ": objective " + fmt(rl.objective) + " / " + fmt(rh.objective));
  check(rh.objectiveIsBound == rl.objectiveIsBound, tag + ": objectiveIsBound");
  check(rh.dualBound == -rl.dualBound, tag + ": dualBound");
  check(hi.objective() == -lo.objective() && hi.dualBound() == -lo.dualBound(), tag + ": accessors");
  check(rh.hasRay == rl.hasRay, tag + ": hasRay");
  if (!lo.hasState() || !hi.hasState()) {
    check(lo.hasState() == hi.hasState(), tag + ": state");
    return;
  }
  std::vector<double> xl, xh, sl, sh, dl, dh, yl, yh;
  lo.getColValues(xl);
  hi.getColValues(xh);
  lo.getRowValues(sl);
  hi.getRowValues(sh);
  lo.getColDuals(dl);
  hi.getColDuals(dh);
  lo.getRowDuals(yl);
  hi.getRowDuals(yh);
  check(xl == xh && sl == sh, tag + ": primal values");
  bool duals = true;
  for (size_t j = 0; j < dl.size(); ++j) duals = duals && dh[j] == -dl[j];
  for (size_t i = 0; i < yl.size(); ++i) duals = duals && yh[i] == -yl[i];
  check(duals, tag + ": duals negated");
  // The state exports (the tree's path) and the per-index ones.
  std::vector<double> el, eh, fl, fh;
  lo.exportColDuals(lo.state(), el);
  hi.exportColDuals(hi.state(), eh);
  lo.exportRowDuals(lo.state(), fl);
  hi.exportRowDuals(hi.state(), fh);
  bool exports = true;
  for (size_t j = 0; j < el.size(); ++j)
    exports = exports && eh[j] == -el[j] && hi.exportColDual(hi.state(), int(j)) == -lo.exportColDual(lo.state(), int(j));
  for (size_t i = 0; i < fl.size(); ++i)
    exports = exports && fh[i] == -fl[i] && hi.exportRowDual(hi.state(), int(i)) == -lo.exportRowDual(lo.state(), int(i));
  for (int j = 0; j < md.num_col; ++j) exports = exports && hi.colCost(j) == -lo.colCost(j);
  check(exports, tag + ": state exports and costs negated");
  LpBasis bl, bh;
  lo.getBasis(bl);
  hi.getBasis(bh);
  check(sameBasis(bl, bh), tag + ": basis");
  if (rl.status == Status::kInfeasible && rl.hasRay) {
    LpSparseVector wl, wh;
    lo.farkasRay(wl);
    hi.farkasRay(wh);
    bool same = wl.count == wh.count;
    for (int k = 0; same && k < wl.count; ++k) same = wl.index[size_t(k)] == wh.index[size_t(k)];
    for (int k = 0; same && k < wl.count; ++k)
      same = wl.array[size_t(wl.index[size_t(k)])] == wh.array[size_t(wh.index[size_t(k)])];
    check(same, tag + ": Farkas ray unchanged by the sense");
  }
}

// A maximize LP against its negated minimize twin: Optimal (objective,
// primal, duals, reduced costs, basis; and against the reference in
// the maximize sense), a cutoff in the caller's sense, an iteration limit
// with its bound, cost edits in the caller's sense, and an infeasible
// node with its ray.
void testMaximizeTwin() {
  std::mt19937 rng(20261120);
  int optimal = 0, nativeDuals = 0, cutoffs = 0, infeasible = 0, limits = 0;
  for (int trial = 0; trial < 24; ++trial) {
    const int m = 6 + trial % 9, n = 8 + (trial * 5) % 13;
    RandomLp R = makeRandom(rng, m, n, 0.4, trial % 3 == 2);
    const LpModel& md = R.md;
    const LpModel mx = maximizeTwin(md);
    const std::string tag = "max-twin " + std::to_string(trial);
    DualSimplex lo, hi;
    std::string why;
    check(lo.load(md, &why), tag + ": load min " + why);
    check(hi.load(mx, &why) && hi.maximize() && !lo.maximize(), tag + ": load max " + why);
    LpBasis slack;
    Request req;
    const Result rl = lo.solveFromBasis(slack, req);
    const Result rh = hi.solveFromBasis(slack, req);
    checkTwinExports(tag + " cold", md, lo, hi, rl, rh);
    if (rl.status != Status::kOptimal) continue;
    ++optimal;
    {
      const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, lo);
      check(k.ok(1e-7), tag + ": kkt of the twin " + k.str());
    }
    // Independent of the twin: the reference in the maximize sense.
    const SenseReference ref = senseReference(mx);
    check(ref.status == HighsModelStatus::kOptimal &&
              std::fabs(ref.objective - rh.objective) <= 1e-7 * std::max(1.0, std::fabs(ref.objective)),
          tag + ": native maximize objective " + fmt(ref.objective) + " engine " + fmt(rh.objective));
    LpBasis bh;
    hi.getBasis(bh);
    // The native solve started from the engine's optimal basis.
    const SenseReference at = senseReference(mx, &bh);
    if (at.status == HighsModelStatus::kOptimal && sameBasisUpToFixed(mx, bh, at.basis)) {
      // One basis, one dual solution: the sign convention is the reference's.
      std::vector<double> d, y;
      hi.getColDuals(d);
      hi.getRowDuals(y);
      bool ok = true;
      for (int j = 0; j < md.num_col; ++j)
        ok = ok && std::fabs(d[size_t(j)] - at.colDual[size_t(j)]) <= 1e-7 * (1 + std::fabs(at.colDual[size_t(j)]));
      for (int i = 0; i < md.num_row; ++i)
        ok = ok && std::fabs(y[size_t(i)] - at.rowDual[size_t(i)]) <= 1e-7 * (1 + std::fabs(at.rowDual[size_t(i)]));
      check(ok, tag + ": duals as the reference's in the maximize sense");
      ++nativeDuals;
    }
    // Cutoff in the caller's sense: min stops above C, max below -C.
    {
      DualSimplex lo2, hi2;
      lo2.load(md);
      hi2.load(mx);
      Request cl, ch;
      cl.cutoff = rl.objective - 0.5 * (1 + std::fabs(rl.objective));
      ch.cutoff = -cl.cutoff;
      const Result a = lo2.solveFromBasis(slack, cl);
      const Result b = hi2.solveFromBasis(slack, ch);
      checkTwinExports(tag + " cutoff", md, lo2, hi2, a, b);
      if (b.status == Status::kCutoff) {
        ++cutoffs;
        check(b.objective < ch.cutoff && b.objectiveIsBound, tag + ": max cutoff bound below the cutoff");
        check(b.objective >= rh.objective - 1e-7 * (1 + std::fabs(rh.objective)),
              tag + ": max cutoff bound above the optimum");
      }
      // A cutoff the optimum does not pass: Optimal in both senses.
      Request far;
      far.cutoff = -(rl.objective + 1 + std::fabs(rl.objective));
      DualSimplex hi3;
      hi3.load(mx);
      check(hi3.solveFromBasis(slack, far).status == Status::kOptimal, tag + ": max cutoff not passed");
    }
    // Iteration limit: the bound of the limit in the caller's sense.
    if (rl.iterations > 1) {
      DualSimplex lo2, hi2;
      lo2.load(md);
      hi2.load(mx);
      Request lim;
      lim.iterationLimit = 1;
      const Result a = lo2.solveFromBasis(slack, lim);
      const Result b = hi2.solveFromBasis(slack, lim);
      checkTwinExports(tag + " limit", md, lo2, hi2, a, b);
      check(b.status == Status::kIterationLimit && !b.internalCap, tag + ": max iteration limit");
      if (b.objectiveIsBound) {
        ++limits;
        check(b.objective >= rh.objective - 1e-7 * (1 + std::fabs(rh.objective)), tag + ": max limit upper bound");
      }
      const Result a2 = lo2.solve(Edits(), Request());
      const Result b2 = hi2.solve(Edits(), Request());
      checkTwinExports(tag + " limit resumed", md, lo2, hi2, a2, b2);
    }
    // Cost edits in the caller's sense (sparse list and full array), warm.
    {
      Edits el, eh;
      for (int j = 0; j < md.num_col; j += 3) {
        const double c = md.col_cost[size_t(j)] + double((j % 5) - 2);
        el.costs.push_back({j, c});
        eh.costs.push_back({j, -c});
      }
      const Result a = lo.solve(el, req);
      const Result b = hi.solve(eh, req);
      checkTwinExports(tag + " cost edits", md, lo, hi, a, b);
      std::vector<double> cl(md.col_cost), ch(mx.col_cost);
      for (int j = 1; j < md.num_col; j += 2) {
        cl[size_t(j)] -= 1;
        ch[size_t(j)] += 1;
      }
      Edits fl, fh;
      fl.colCost = cl.data();
      fh.colCost = ch.data();
      const Result a2 = lo.solve(fl, req);
      const Result b2 = hi.solve(fh, req);
      checkTwinExports(tag + " full costs", md, lo, hi, a2, b2);
    }
    // Infeasible: the first row's bounds swapped past each other's range.
    {
      LpModel inf0 = md;
      double rowMax = 0, rowMin = 0;
      for (int j = 0; j < md.num_col; ++j)
        for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
          if (md.a_index[size_t(e)] == 0) {
            const double a = md.a_value[size_t(e)];
            const double l = md.col_lower[size_t(j)], u = md.col_upper[size_t(j)];
            rowMax += a > 0 ? a * u : a * l;
            rowMin += a > 0 ? a * l : a * u;
          }
      if (!std::isfinite(rowMax)) continue;
      inf0.row_lower[0] = rowMax + 1 + std::fabs(rowMax);
      inf0.row_upper[0] = inf;
      (void)rowMin;
      const LpModel infMax = maximizeTwin(inf0);
      DualSimplex lo2, hi2;
      lo2.load(inf0);
      hi2.load(infMax);
      const Result a = lo2.solveFromBasis(slack, req);
      const Result b = hi2.solveFromBasis(slack, req);
      checkTwinExports(tag + " infeasible", md, lo2, hi2, a, b);
      check(b.status == Status::kInfeasible && b.objective == -inf && b.objectiveIsBound,
            tag + ": max infeasible is -inf " + statusName(b.status));
      if (b.status == Status::kInfeasible) {
        ++infeasible;
        check(farkasCheck(infMax, infMax.col_lower, infMax.col_upper, infMax.row_lower, infMax.row_upper, hi2),
              tag + ": max Farkas certificate");
      }
    }
  }
  std::cout << "max-twin: optimal=" << optimal << " native_duals=" << nativeDuals << " cutoffs=" << cutoffs
            << " limits=" << limits << " infeasible=" << infeasible << '\n';
  check(optimal >= 12 && nativeDuals >= 12 && cutoffs >= 6 && limits >= 6 && infeasible >= 6, "max-twin: coverage");
}

// A random LP that needs at least minIterations from the slack basis.
LpModel longRandom(uint32_t seed, int m, int n, LpCount minIterations, Result* full) {
  std::mt19937 rng(seed);
  for (int attempt = 0; attempt < 50; ++attempt) {
    RandomLp R = makeRandom(rng, m, n, 0.3, false);
    DualSimplex ds;
    ds.load(R.md);
    const Result r = ds.solveFromBasis(LpBasis(), Request());
    if (r.status == Status::kOptimal && r.iterations >= minIterations) {
      if (full) *full = r;
      return R.md;
    }
  }
  check(false, "longRandom: no LP of the length found");
  return LpModel();
}

// An interrupt is a status: Interrupted with a valid basis and L(y) when
// finite, from which a continued solve reaches the optimum.
void testInterruptStatus() {
  Result full;
  const LpModel md = longRandom(77, 40, 50, 40, &full);
  if (md.num_col == 0) return;
  for (int sense = 0; sense < 2; ++sense) {
    const LpModel model = sense ? maximizeTwin(md) : md;
    const double optimum = sense ? -full.objective : full.objective;
    const std::string tag = std::string("interrupt ") + (sense ? "max" : "min");
    DualSimplex ds;
    ds.load(model);
    std::atomic<bool> flag(true);
    Request req;
    req.interrupt = &flag;
    const Result r = ds.solveFromBasis(LpBasis(), req);
    check(r.status == Status::kInterrupted && r.reason == Decline::kNone,
          tag + ": status " + statusName(r.status) + " (" + declineName(r.reason) + ")");
    check(r.iterations == 15, tag + ": polled every 16 iterations, " + std::to_string(r.iterations));
    LpBasis b;
    ds.getBasis(b);
    check(ds.hasState() && b.valid, tag + ": valid basis");
    if (r.objectiveIsBound)
      check(sense ? r.objective >= optimum - 1e-7 * (1 + std::fabs(optimum))
                  : r.objective <= optimum + 1e-7 * (1 + std::fabs(optimum)),
            tag + ": bound " + fmt(r.objective) + " vs optimum " + fmt(optimum));
    // Continued warm from the interrupted state, and cold from its basis.
    const Result c = ds.solve(Edits(), Request());
    check(c.status == Status::kOptimal &&
              std::fabs(c.objective - optimum) <= 1e-9 * std::max(1.0, std::fabs(optimum)),
          tag + ": continued " + statusName(c.status) + " " + fmt(c.objective) + " vs " + fmt(optimum));
    DualSimplex again;
    again.load(model);
    const Result d = again.solveFromBasis(b, Request());
    check(d.status == Status::kOptimal &&
              std::fabs(d.objective - optimum) <= 1e-9 * std::max(1.0, std::fabs(optimum)),
          tag + ": cold from the interrupted basis " + statusName(d.status));
  }
}

// Request::exactWeightsAfter: an engine with the approximate weight update
// that reaches the count seeds exact weights and continues with the exact
// update.  The weights at the end are then the edge norms (the approximate
// update leaves them off), the optimum is the unlimited solve's, a solve
// that ends before the count and an engine with the exact update are not
// touched (bitwise the solve without the field), and the next solve starts
// with the approximate update again.
void testExactWeightsAfter() {
  Result full;
  const LpModel md = longRandom(123, 60, 90, 60, &full);
  if (md.num_col == 0) return;
  auto solve = [&](int update, LpCount after, DualSimplex& ds) {
    ds.config().weightUpdate = update;
    ds.config().entryPerturb = false;
    ds.load(md);
    Request req;
    req.exactWeightsAfter = after;
    return ds.solveFromBasis(LpBasis(), req);
  };
  DualSimplex approx, switched, late, exact, exactField;
  const Result ra = solve(2, kLpCountInf, approx);
  const LpCount at = ra.iterations / 3;
  const Result rs = solve(2, at, switched);
  const Result rl = solve(2, ra.iterations + 1, late);
  const Result re = solve(1, kLpCountInf, exact);
  const Result rf = solve(1, at, exactField);
  const std::string tag = "exact weights after " + std::to_string((long long)at);
  for (const Result* r : {&ra, &rs, &rl, &re, &rf})
    check(r->status == Status::kOptimal &&
              std::fabs(r->objective - full.objective) <= 1e-9 * std::max(1.0, std::fabs(full.objective)),
          tag + ": optimum " + statusName(r->status) + " " + fmt(r->objective));
  check(at > 0 && approx.counters().exactWeightSwitches == 0 && switched.counters().exactWeightSwitches == 1,
        tag + ": one switch, " + std::to_string((long long)switched.counters().exactWeightSwitches));
  check(late.counters().exactWeightSwitches == 0 && rl.iterations == ra.iterations &&
            statesEqual(late.state(), approx.state()),
        tag + ": a solve that ends before the count is the solve without it");
  check(exactField.counters().exactWeightSwitches == 0 && rf.iterations == re.iterations &&
            statesEqual(exactField.state(), exact.state()),
        tag + ": an engine with the exact update is not touched");
  DualSimplex::WeightAccuracy ws, wa;
  check(switched.weightAccuracy(false, ws) && approx.weightAccuracy(false, wa), tag + ": weights measured");
  check(ws.maxRatio <= 1 + 1e-6 && ws.minRatio >= 1 - 1e-6,
        tag + ": exact weights at the end, ratio " + fmt(ws.minRatio) + " .. " + fmt(ws.maxRatio));
  check(wa.maxRatio > 1 + 1e-6 || wa.minRatio < 1 - 1e-6, tag + ": the approximate update leaves other weights (vacuous)");
  // The next solve of the switched engine: the approximate update again.
  Edits edit;
  edit.cols.push_back({0, md.col_lower[0], md.col_lower[0]});
  const int64_t seeds = switched.counters().weightSeeds;
  const Result next = switched.solve(edit, Request());
  check(next.status != Status::kUnreliable && switched.counters().exactWeightSwitches == 1 &&
            switched.counters().weightSeeds == seeds,
        tag + ": the next solve does not switch");
  std::cout << "exact weights after: iterations approximate " << ra.iterations << ", switched at " << at << " "
            << rs.iterations << ", exact " << re.iterations << '\n';
}

// The engine's own iteration cap (lowered through the test hook) ends the
// solve as IterationLimit with internalCap and a valid basis, from which a
// continued solve, warm and cold, reaches the optimum; the request's limit
// at the same count is not marked.
void testIterationCap() {
  Result full;
  const LpModel md = longRandom(91, 30, 40, 30, &full);
  if (md.num_col == 0) return;
  for (LpCount cap : {LpCount(1), LpCount(7), full.iterations / 2}) {
    const std::string tag = "iteration cap " + std::to_string((long long)cap);
    DualSimplex ds;
    ds.load(md);
    ds.testHooks().iterationCap = cap;
    const Result r = ds.solveFromBasis(LpBasis(), Request());
    check(r.status == Status::kIterationLimit && r.internalCap && r.iterations == cap,
          tag + ": status " + statusName(r.status) + " internal " + std::to_string(int(r.internalCap)) + " iterations " +
              std::to_string((long long)r.iterations));
    LpBasis b;
    ds.getBasis(b);
    check(ds.hasState() && b.valid, tag + ": valid basis");
    if (r.objectiveIsBound)
      check(r.objective <= full.objective + 1e-7 * (1 + std::fabs(full.objective)), tag + ": bound");
    ds.testHooks().iterationCap = -1;
    const Result c = ds.solve(Edits(), Request());
    check(c.status == Status::kOptimal &&
              std::fabs(c.objective - full.objective) <= 1e-9 * std::max(1.0, std::fabs(full.objective)),
          tag + ": continued " + statusName(c.status));
    DualSimplex again;
    again.load(md);
    const Result d = again.solveFromBasis(b, Request());
    check(d.status == Status::kOptimal &&
              std::fabs(d.objective - full.objective) <= 1e-9 * std::max(1.0, std::fabs(full.objective)),
          tag + ": cold from the capped basis " + statusName(d.status));
    // The request's own limit at the same count: not the engine's cap.
    DualSimplex own;
    own.load(md);
    Request lim;
    lim.iterationLimit = cap;
    const Result e = own.solveFromBasis(LpBasis(), lim);
    check(e.status == Status::kIterationLimit && !e.internalCap && e.iterations == cap, tag + ": request limit");
  }
  // Primal phase 2 (a cost-edit solve) under the cap: the same status.
  {
    DualSimplex ds;
    ds.load(md);
    const Result r0 = ds.solveFromBasis(LpBasis(), Request());
    check(r0.status == Status::kOptimal, "iteration cap primal: base solve");
    Edits e;
    for (int j = 0; j < md.num_col; ++j) e.costs.push_back({j, -md.col_cost[size_t(j)]});
    LpModel flipped = md;
    for (double& c : flipped.col_cost) c = -c;
    DualSimplex ref;
    ref.load(flipped);
    const Result rr = ref.solveFromBasis(LpBasis(), Request());
    ds.testHooks().iterationCap = 1;
    Request primal;
    primal.method = Method::kPrimal;
    const int64_t runs0 = ds.counters().primalRuns;
    const Result r = ds.solve(e, primal);
    std::cout << "iteration cap primal: status=" << statusName(r.status) << " internal=" << r.internalCap
              << " primal_runs=" << ds.counters().primalRuns - runs0 << '\n';
    check(ds.counters().primalRuns > runs0, "iteration cap primal: primal phase 2 ran");
    if (rr.status == Status::kOptimal && r.iterations > 0) {
      check(r.status == Status::kIterationLimit && r.internalCap,
            std::string("iteration cap primal: status ") + statusName(r.status));
      ds.testHooks().iterationCap = -1;
      const Result c = ds.solve(Edits(), Request());
      check(c.status == Status::kOptimal &&
                std::fabs(c.objective - rr.objective) <= 1e-9 * std::max(1.0, std::fabs(rr.objective)),
            std::string("iteration cap primal: continued ") + statusName(c.status));
    }
  }
}

// The recovery chain (Config::recoverDeclines), each step forced through the
// decline hook: a warm solve whose own attempt declines is answered by a
// fresh install of the basis it reached; when that restart declines too, by
// a fresh install of the basis the solve started from; when both decline,
// by a standalone solve from the start basis (which leaves the engine's
// configuration as it was); when that declines too the solve ends
// Unreliable with the first reason.  The answers match a solve without
// declines, every attempt's iterations are counted against the request's
// limit, a cold solve takes the first and the third step, the reasons
// outside the basis restarts take the third step only, and engines without
// the setting decline at once.
void testRecoveryChain() {
  Result full;
  const LpModel base = longRandom(123, 30, 40, 30, &full);
  if (base.num_col == 0) return;
  const int fresh = int(Recovery::kFreshBasis), entry = int(Recovery::kEntryBasis);
  const int standalone = int(Recovery::kStandalone);
  for (int sense = 0; sense < 2; ++sense) {
    const LpModel model = sense ? maximizeTwin(base) : base;
    const std::string senseTag = sense ? "recovery max" : "recovery min";
    // A bound edit after which the warm solve needs a few pivots.
    Edits edit;
    Result ref;
    {
      DualSimplex probe;
      probe.load(model);
      probe.solveFromBasis(LpBasis(), Request());
      std::vector<double> x;
      probe.getColValues(x);
      for (int j = 0; j < model.num_col && edit.cols.empty(); ++j) {
        const double lo = model.col_lower[size_t(j)];
        if (!(lo > -kLpInf) || !(x[size_t(j)] > lo + 1e-3)) continue;
        Edits e;
        e.cols.push_back({j, lo, lo + 0.5 * (x[size_t(j)] - lo)});
        DualSimplex a;
        a.load(model);
        a.solveFromBasis(LpBasis(), Request());
        const Result w = a.solve(e, Request());
        if (w.status == Status::kOptimal && w.iterations >= 4) {
          edit = e;
          ref = w;
        }
      }
    }
    check(!edit.cols.empty(), senseTag + ": an edit with a warm solve of several pivots");
    if (edit.cols.empty()) continue;
    auto same = [&](const Result& r) {
      return r.status == Status::kOptimal &&
             std::fabs(r.objective - ref.objective) <= 1e-9 * std::max(1.0, std::fabs(ref.objective));
    };
    struct Run {
      Result r;
      Counters c;
      int left;
    };
    auto warm = [&](DualSimplex& ds, bool recover, int attempts, Decline reason, LpCount after, const Request& req) {
      ds.config().recoverDeclines = recover;
      ds.load(model);
      ds.solveFromBasis(LpBasis(), Request());
      ds.testHooks().resetCounters();
      ds.testHooks().declineAttempts = attempts;
      ds.testHooks().declineReason = reason;
      ds.testHooks().declineAfter = after;
      Run out;
      out.r = ds.solve(edit, req);
      out.c = ds.counters();
      out.left = ds.testHooks().declineAttempts;
      ds.testHooks().declineAttempts = 0;
      return out;
    };
    for (Decline reason : {Decline::kPivotRejected, Decline::kDualInfeasibleAfterShift, Decline::kStall}) {
      const int k = int(reason);
      const std::string tag = senseTag + " " + declineName(reason);
      for (LpCount after : {LpCount(0), LpCount(2)}) {
        const std::string at = tag + " after " + std::to_string((long long)after);
        {
          // Step 1: the basis the declined attempt reached.
          DualSimplex ds;
          const Run a = warm(ds, true, 1, reason, after, Request());
          check(same(a.r) && a.r.recovery == Recovery::kFreshBasis && a.r.recoveredFrom == reason && a.left == 0,
                at + ": fresh basis answers, " + statusName(a.r.status) + " " + recoveryName(a.r.recovery));
          check(a.c.recoveryTried[fresh][k] == 1 && a.c.recoveryAnswered[fresh][k] == 1 &&
                    a.c.recoveryTried[entry][k] == 0 && a.r.iterations >= after &&
                    a.c.recoveryIterations[fresh] == a.r.iterations - after,
                at + ": fresh basis counters");
          // The recovered state is an ordinary one: the next warm solve.
          const Result again = ds.solve(Edits(), Request());
          check(same(again) && again.recovery == Recovery::kNone, at + ": warm solve after the recovery");
        }
        {
          // Step 2: the basis the solve started from.
          DualSimplex ds;
          const Run a = warm(ds, true, 2, reason, after, Request());
          check(same(a.r) && a.r.recovery == Recovery::kEntryBasis && a.r.recoveredFrom == reason && a.left == 0,
                at + ": entry basis answers, " + statusName(a.r.status) + " " + recoveryName(a.r.recovery));
          check(a.c.recoveryTried[fresh][k] == 1 && a.c.recoveryAnswered[fresh][k] == 0 &&
                    a.c.recoveryTried[entry][k] == 1 && a.c.recoveryAnswered[entry][k] == 1 &&
                    a.r.iterations >= 2 * after,
                at + ": entry basis counters");
        }
        {
          // Step 3: the standalone solve from the entry basis.
          DualSimplex ds;
          const bool perturb = ds.config().entryPerturb;
          const Run a = warm(ds, true, 3, reason, after, Request());
          check(same(a.r) && a.r.recovery == Recovery::kStandalone && a.r.recoveredFrom == reason && a.left == 0,
                at + ": standalone solve answers, " + statusName(a.r.status) + " " + recoveryName(a.r.recovery));
          check(a.c.recoveryTried[fresh][k] == 1 && a.c.recoveryTried[entry][k] == 1 &&
                    a.c.recoveryAnswered[fresh][k] + a.c.recoveryAnswered[entry][k] == 0 &&
                    a.c.recoveryTried[standalone][k] == 1 && a.c.recoveryAnswered[standalone][k] == 1 &&
                    a.r.iterations >= 3 * after,
                at + ": standalone counters");
          check(!ds.config().standalone && ds.config().entryPerturb == perturb,
                at + ": configuration restored after the standalone solve");
          const Result again = ds.solve(Edits(), Request());
          check(same(again) && again.recovery == Recovery::kNone, at + ": warm solve after the standalone recovery");
        }
        {
          // Every step declines: Unreliable with the first reason; the
          // caller's cold start still solves the LP.
          DualSimplex ds;
          const Run a = warm(ds, true, 4, reason, after, Request());
          check(a.r.status == Status::kUnreliable && a.r.reason == reason && a.r.recovery == Recovery::kNone &&
                    a.left == 0 && a.r.iterations == 4 * after,
                at + ": declines after every step, " + statusName(a.r.status));
          check(a.c.recoveryTried[fresh][k] == 1 && a.c.recoveryTried[entry][k] == 1 &&
                    a.c.recoveryTried[standalone][k] == 1 &&
                    a.c.recoveryAnswered[fresh][k] + a.c.recoveryAnswered[entry][k] +
                            a.c.recoveryAnswered[standalone][k] ==
                        0 &&
                    !ds.hasState() && !ds.config().standalone,
                at + ": decline counters");
          const Result cold = ds.solveFromBasis(LpBasis(), Request());
          check(same(cold), at + ": cold solve after the decline");
        }
      }
      {
        // The restarts run on what the request's iteration limit has left.
        DualSimplex ds;
        Request lim;
        lim.iterationLimit = 3;
        const Run a = warm(ds, true, 1, reason, 2, lim);
        check((a.r.status == Status::kIterationLimit || same(a.r)) && a.r.iterations <= 3 &&
                  a.r.recovery == Recovery::kFreshBasis,
              tag + ": limit across the attempts, " + statusName(a.r.status) + " at " +
                  std::to_string((long long)a.r.iterations));
      }
      {
        // Without the setting the first decline is the result.
        DualSimplex ds;
        const Run a = warm(ds, false, 1, reason, 0, Request());
        check(a.r.status == Status::kUnreliable && a.r.reason == reason && a.c.recoveryTried[fresh][k] == 0,
              tag + ": no recovery without the setting");
      }
      {
        // A cold solve was installed afresh from its start basis already:
        // the first step, then the standalone solve from the given basis.
        DualSimplex ds;
        ds.config().recoverDeclines = true;
        ds.load(model);
        ds.testHooks().declineReason = reason;
        ds.testHooks().declineAttempts = 1;
        const Result one = ds.solveFromBasis(LpBasis(), Request());
        check(one.status == Status::kOptimal && one.recovery == Recovery::kFreshBasis &&
                  std::fabs(one.objective - (sense ? -full.objective : full.objective)) <=
                      1e-9 * std::max(1.0, std::fabs(full.objective)),
              tag + ": cold solve recovered, " + statusName(one.status));
        ds.testHooks().declineAttempts = 2;
        const Result two = ds.solveFromBasis(LpBasis(), Request());
        check(two.status == Status::kOptimal && two.recovery == Recovery::kStandalone &&
                  std::fabs(two.objective - (sense ? -full.objective : full.objective)) <=
                      1e-9 * std::max(1.0, std::fabs(full.objective)) &&
                  ds.testHooks().declineAttempts == 0 && ds.counters().recoveryTried[entry][k] == 0,
              tag + ": cold solve, standalone step, " + statusName(two.status));
        ds.testHooks().declineAttempts = 3;
        const Result three = ds.solveFromBasis(LpBasis(), Request());
        check(three.status == Status::kUnreliable && three.reason == reason && ds.testHooks().declineAttempts == 0 &&
                  ds.counters().recoveryTried[entry][k] == 0,
              tag + ": cold solve, no entry step");
      }
    }
    for (Decline reason : {Decline::kUnprovenInfeasible, Decline::kAccuracy, Decline::kDrift, Decline::kNoFactor}) {
      // Reasons outside the basis restarts: the standalone solve only.
      const int k = int(reason);
      DualSimplex ds;
      const Run a = warm(ds, true, 1, reason, 0, Request());
      check(same(a.r) && a.r.recovery == Recovery::kStandalone && a.r.recoveredFrom == reason && a.left == 0 &&
                a.c.recoveryTried[fresh][k] == 0 && a.c.recoveryTried[entry][k] == 0 &&
                a.c.recoveryAnswered[standalone][k] == 1,
            senseTag + " " + declineName(reason) + ": answered by the standalone solve");
      DualSimplex twice;
      const Run b = warm(twice, true, 2, reason, 0, Request());
      check(b.r.status == Status::kUnreliable && b.r.reason == reason && b.left == 0 &&
                b.c.recoveryTried[fresh][k] == 0 && b.c.recoveryTried[entry][k] == 0 &&
                b.c.recoveryTried[standalone][k] == 1 && b.c.recoveryAnswered[standalone][k] == 0,
            senseTag + " " + declineName(reason) + ": declines after the standalone solve");
    }
  }
}

// A slow-iteration LP (a few hundred rows, tens of thousands of dense
// columns: every PRICE and ratio test touches millions of entries) under a
// 0.1 s time limit returns TimeLimit with a valid basis, within a bounded
// overrun (the clock is read every 16 iterations).
void testTimeLimitOverrun() {
  const int m = 150, n = 20000;
  std::mt19937 rng(4242);
  std::uniform_real_distribution<double> U(0, 1);
  LpModel md;
  md.num_col = n;
  md.num_row = m;
  md.col_cost.resize(size_t(n));
  md.col_lower.assign(size_t(n), 0.0);
  md.col_upper.assign(size_t(n), 1.0);
  md.a_start.push_back(0);
  for (int j = 0; j < n; ++j) {
    md.col_cost[size_t(j)] = -(1 + std::floor(U(rng) * 100));
    for (int i = 0; i < m; ++i) {
      md.a_index.push_back(i);
      md.a_value.push_back(1 + std::floor(U(rng) * 50));
    }
    md.a_start.push_back(LpIndex(md.a_index.size()));
  }
  md.row_lower.assign(size_t(m), -inf);
  md.row_upper.resize(size_t(m));
  for (int i = 0; i < m; ++i) md.row_upper[size_t(i)] = 10 * n * (0.5 + U(rng));
  DualSimplex ds;
  std::string why;
  check(ds.load(md, &why), "time limit: load " + why);
  Request req;
  req.timeLimit = 0.1;
  const auto t0 = std::chrono::steady_clock::now();
  const Result r = ds.solveFromBasis(LpBasis(), req);
  const double wall = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  LpBasis b;
  ds.getBasis(b);
  std::cout << "time limit: status=" << statusName(r.status) << " iterations=" << r.iterations
            << " seconds=" << r.seconds << " wall=" << wall << '\n';
  check(r.status == Status::kTimeLimit, std::string("time limit: status ") + statusName(r.status));
  check(ds.hasState() && b.valid, "time limit: valid basis");
  check(r.iterations > 0 && wall < req.timeLimit + 0.5, "time limit: overrun bounded, wall " + fmt(wall));
}

}  // namespace beers_lp_dual_simplex_test
