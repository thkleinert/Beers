// Unit tests of the Beers LP dual simplex: the row events and the column
// and coefficient edits (rows, cols) and the engine seed of the hand part;
// TestBeersLpDualSimplex.cpp holds the other parts and main.
#include "BeersLpDualSimplexTestSupport.hpp"

// ---- M9 row events (Addendum G) -------------------------------------------------

// Model of the row-event tests: the dense matrix plus the bounds/costs of
// the LpModel the engine sees (bound edits go through md).
struct RowModel {
  Dense A;
  LpModel md;
  void rebuild() {
    LpModel next = toModel(A, md.col_cost, md.col_lower, md.col_upper, md.row_lower, md.row_upper, md.offset);
    md = next;
  }
};

// Eta-mode configurations of the row-event tests.
struct EtaConfig {
  const char* name;
  int compact;     // TestOverrides::compactEtas
  FtMode ft;       // TestOverrides::ftMode
};
const EtaConfig kEtaConfigs[3] = {{"full", 0, FtMode::kOff}, {"compact", 1, FtMode::kOff}, {"ft", 1, FtMode::kOn}};

void loadWithConfig(DualSimplex& ds, const LpModel& md, const EtaConfig& cfg) {
  // BEERS_TEST_LP_PFI_FT=on|auto replaces the PFI configs' kOff (e.g. auto:
  // the full/compact epochs then run the FT shadow structure).
  FtMode ft = cfg.ft;
  if (const char* pfiFt = std::getenv("BEERS_TEST_LP_PFI_FT"))
    if (ft == FtMode::kOff)
      ft = std::string(pfiFt) == "on" ? FtMode::kOn : std::string(pfiFt) == "auto" ? FtMode::kAuto : FtMode::kOff;
  ds.testHooks().overrides.ftMode = ft;
  ds.testHooks().overrides.compactEtas = cfg.compact;
  ds.load(md);
}

// Appends k random cut rows (violated, loose or equality at the current
// point) to the model and the engine.
void appendCuts(std::mt19937& rng, RowModel& M, DualSimplex& ds, int k) {
  std::uniform_real_distribution<double> U(0, 1);
  std::vector<double> x;
  ds.getColValues(x);
  const int n = M.A.n;
  std::vector<double> lo, up, val;
  std::vector<LpIndex> start{0}, index;
  Dense B{M.A.m + k, n, std::vector<double>(size_t(M.A.m + k) * size_t(n), 0.0)};
  std::copy(M.A.a.begin(), M.A.a.end(), B.a.begin());
  for (int a = 0; a < k; ++a) {
    double act = 0, mag = 0;
    const double dens = 0.1 + 0.5 * U(rng);
    for (int j = 0; j < n; ++j) {
      if (U(rng) >= dens) continue;
      const double v = std::round(U(rng) * 12 - 6);
      if (v == 0) continue;
      index.push_back(j);
      val.push_back(v);
      B.at(M.A.m + a, j) = v;
      act += v * x[size_t(j)];
      mag += std::fabs(v);
    }
    if (index.size() == size_t(start.back())) {  // keep rows nonempty
      const int j = int(U(rng) * n);
      index.push_back(j);
      val.push_back(1.0);
      B.at(M.A.m + a, j) = 1.0;
      act += x[size_t(j)];
      mag += 1;
    }
    start.push_back(LpIndex(index.size()));
    const double kind = U(rng), delta = (0.05 + U(rng)) * (1 + 0.1 * mag);
    double l = -inf, u = inf;
    if (kind < 0.45) u = std::floor(act - delta);         // violated <= cut
    else if (kind < 0.7) l = std::ceil(act + delta);      // violated >= cut
    else if (kind < 0.85) u = act + delta;                // loose
    else if (kind < 0.92) l = u = std::round(act);        // equality
    else { l = act - delta; u = act + delta; }            // boxed, satisfied
    lo.push_back(l);
    up.push_back(u);
  }
  check(ds.appendRows(k, lo.data(), up.data(), start.data(), index.data(), val.data()), "appendRows accepted");
  M.A = B;
  for (int a = 0; a < k; ++a) {
    M.md.row_lower.push_back(lo[size_t(a)]);
    M.md.row_upper.push_back(up[size_t(a)]);
  }
  M.rebuild();
}

// Deletes rows with basic (active = false) or nonbasic (active = true)
// slacks, at most `count`; returns how many.
int deleteSome(std::mt19937& rng, RowModel& M, DualSimplex& ds, bool active, int count, bool* ok = nullptr) {
  std::uniform_real_distribution<double> U(0, 1);
  LpBasis b;
  ds.getBasis(b);
  const int m = M.A.m, n = M.A.n;
  std::vector<uint8_t> del(size_t(m), 0);
  std::vector<int> cand;
  for (int i = 0; i < m; ++i)
    if ((b.row_status[size_t(i)] == LpBasisStatus::kBasic) != active) cand.push_back(i);
  std::shuffle(cand.begin(), cand.end(), rng);
  int k = 0;
  for (int i : cand) {
    if (k >= count || m - k <= 1) break;
    del[size_t(i)] = 1;
    ++k;
  }
  if (k == 0) return 0;
  const bool r = ds.deleteRows(del.data());
  if (ok) *ok = r;
  Dense B{m - k, n, {}};
  B.a.reserve(size_t(m - k) * size_t(n));
  LpModel& md = M.md;
  std::vector<double> rl, ru;
  for (int i = 0; i < m; ++i) {
    if (del[size_t(i)]) continue;
    for (int j = 0; j < n; ++j) B.a.push_back(M.A.at(i, j));
    rl.push_back(md.row_lower[size_t(i)]);
    ru.push_back(md.row_upper[size_t(i)]);
  }
  M.A = B;
  md.row_lower = rl;
  md.row_upper = ru;
  M.rebuild();
  return k;
}

// Exact (scaled) DSE weights of the given positions from the exported rows
// of B^{-1}: w_r = ||e_r^T B'^{-1}||^2, B'^{-1} = diag(1/p) B^{-1} R^{-1}.
double exactWeight(DualSimplex& ds, int r) {
  const int m = ds.numRow(), n = ds.numCol();
  std::vector<double> row(static_cast<size_t>(m));
  if (!ds.basisInverseRow(r, row.data())) return -1;
  const LpData& lp = ds.data();
  const double pr = lp.positionScale(ds.basicHeader()[size_t(r)]);
  double w = 0;
  for (int i = 0; i < m; ++i) {
    const double y = row[size_t(i)] / (pr * lp.rowScale(i));
    w += y * y;
  }
  (void)n;
  return w;
}

struct FreshCompare {
  int compared = 0, optimal = 0, certifiedDisagreements = 0, toleranceLevel = 0, nativeOnly = 0;
  int unboundedTolerance = 0, freshOnly = 0, freshUnboundedTolerance = 0, primalTolerance = 0;
};

// The live engine's answer against a fresh seed of the same model (and the
// certificates / native reference through checkResult).
// A nonbasic variable (column or row activity) whose dual is wrong-signed
// within the 1e-7 tolerance on a side without a bound: an Optimal answer
// that is KKT-clean at 1e-7 may then lie arbitrarily far above the true
// optimum (the M9 fuzz found y = 5.6e-10 on a row whose activity can move by
// 7e9: a 2% objective gap; native and a fresh seed find the lower point).
// A dual-tolerance property of the base engine, not of row events.
bool subTolUnboundedWrongSign(const LpModel& md, const DualSimplex& ds) {
  std::vector<double> d, y;
  ds.getColDuals(d);
  ds.getRowDuals(y);
  LpBasis b;
  ds.getBasis(b);
  for (int j = 0; j < md.num_col; ++j) {
    const LpBasisStatus st = b.col_status[size_t(j)];
    const double dj = d[size_t(j)];
    if ((st == LpBasisStatus::kLower && dj < 0 && md.col_upper[size_t(j)] == inf) ||
        (st == LpBasisStatus::kUpper && dj > 0 && md.col_lower[size_t(j)] == -inf))
      return true;
  }
  for (int i = 0; i < md.num_row; ++i) {
    const LpBasisStatus st = b.row_status[size_t(i)];
    const double yi = y[size_t(i)];
    if ((st == LpBasisStatus::kLower && yi < 0 && md.row_upper[size_t(i)] == inf) ||
        (st == LpBasisStatus::kUpper && yi > 0 && md.row_lower[size_t(i)] == -inf))
      return true;
  }
  return false;
}

// Weak-duality attribution: for the fresh seed's duals (y, d), exact
// and complementary at its optimum x_f, c^T x >= c^T x_f - sum_i |y_i|
// viol_i(A x) - sum_j |d_j| viol_j(x) for any x.  The return value is that
// price of ours' (within-tolerance) bound violations: ours below the fresh
// optimum by at most this much is a primal-tolerance outcome of ours (seed 7
// trial 300: a basic fixed column 9.1e-9 off its value, priced ~9.4e3).
double pricedViolations(const LpModel& md, const DualSimplex& ours, const DualSimplex& fresh) {
  std::vector<double> x, y, d;
  ours.getColValues(x);
  fresh.getRowDuals(y);
  fresh.getColDuals(d);
  std::vector<long double> act(size_t(md.num_row), 0.0L);
  long double price = 0;
  for (int j = 0; j < md.num_col; ++j) {
    const double xj = x[size_t(j)];
    const double viol = std::max(0.0, std::max(md.col_lower[size_t(j)] - xj, xj - md.col_upper[size_t(j)]));
    price += std::fabs(d[size_t(j)]) * viol;
    for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
      act[size_t(md.a_index[size_t(e)])] += static_cast<long double>(md.a_value[size_t(e)]) * xj;
  }
  for (int i = 0; i < md.num_row; ++i) {
    const double a = double(act[size_t(i)]);
    const double viol = std::max(0.0, std::max(md.row_lower[size_t(i)] - a, a - md.row_upper[size_t(i)]));
    price += std::fabs(y[size_t(i)]) * viol;
  }
  return double(price);
}

void compareFresh(const std::string& tag, const RowModel& M, DualSimplex& ds, const Result& r,
                  const EtaConfig& cfg, double cutoff, RandomStats& st, FreshCompare& fc) {
  Reference ref = referenceSolve(M.md);
  Result f;
  bool freshSubTol = false;
  double oursPriced = 0;
  {
    DualSimplex fresh;
    loadWithConfig(fresh, M.md, cfg);
    LpBasis none;
    Request q;
    q.cutoff = cutoff;
    f = fresh.solveFromBasis(none, q);
    freshSubTol = f.status == Status::kOptimal && subTolUnboundedWrongSign(M.md, fresh);
    if (f.status == Status::kOptimal && r.status == Status::kOptimal)
      oursPriced = pricedViolations(M.md, ds, fresh);
    if (std::getenv("BEERS_TEST_LP_ROW_LOG") && f.status == Status::kOptimal)
      std::printf("LOG fresh kkt %s\n", kktCheck(M.md, M.md.col_lower, M.md.col_upper, M.md.row_lower,
                                                  M.md.row_upper, fresh).str().c_str());
  }
  if (std::getenv("BEERS_TEST_LP_ROW_LOG"))
    std::printf("LOG fresh %s: ours %s %.12g fresh %s %.12g\n", tag.c_str(), statusName(r.status), r.objective,
                statusName(f.status), f.objective);
  // The row events must reproduce a fresh seed of the same model.  Where
  // ours and the fresh seed agree on an Optimal objective (1e-9) and native
  // is off by more than its tolerance, the referee for the native check is
  // the fresh seed: a Beers-LP-vs-native tolerance case of that LP, not a row
  // event (both Beers LP answers are KKT-verified by checkResult).
  if (r.status == Status::kOptimal && f.status == Status::kOptimal &&
      ref.status == HighsModelStatus::kOptimal &&
      std::fabs(r.objective - f.objective) <= 1e-9 * std::max(1.0, std::fabs(f.objective)) &&
      std::fabs(ref.objective - f.objective) > 1e-7 * std::max(1.0, std::fabs(ref.objective))) {
    ++fc.nativeOnly;
    ref.objective = f.objective;
  }
  // Ours above native and the fresh seed beyond tolerance level with a
  // sub-tolerance wrong sign on an unbounded side: a dual-tolerance outcome
  // (see subTolUnboundedWrongSign); the KKT check of checkResult still runs.
  bool unboundedTol = false;
  if (r.status == Status::kOptimal && ref.status == HighsModelStatus::kOptimal &&
      r.objective - ref.objective > 1e-6 * std::max(1.0, std::fabs(ref.objective)) &&
      subTolUnboundedWrongSign(M.md, ds)) {
    unboundedTol = true;
    ++fc.unboundedTolerance;
    ref.objective = r.objective;
  }
  checkResult(tag, M.md, ds, r, ref, cutoff, st);
  if (r.status == Status::kUnreliable || f.status == Status::kUnreliable || unboundedTol) return;
  ++fc.compared;
  auto prunes = [&](const Result& x) {
    return x.status == Status::kCutoff || x.status == Status::kInfeasible ||
           (x.status == Status::kOptimal && x.objective > cutoff);
  };
  if (r.status == Status::kOptimal && f.status == Status::kOptimal) {
    ++fc.optimal;
    // Both are verified optima (KKT at 1e-7, checkResult): equal within
    // 1e-9, else at tolerance level (1e-6 relative, as against native).
    // A fresh seed off native by more than its tolerance while ours agrees
    // with native is the fresh seed's tolerance case of that LP.
    const double diff = std::fabs(r.objective - f.objective), scale = std::max(1.0, std::fabs(f.objective));
    const bool oursNative = ref.status == HighsModelStatus::kOptimal &&
                            std::fabs(r.objective - ref.objective) <= 1e-7 * std::max(1.0, std::fabs(ref.objective));
    // Ours below the fresh seed beyond that, with the fresh seed's
    // dual wrong-signed within tolerance on an unbounded side (the
    // subTolUnboundedWrongSign case on the fresh side; seed 13 trial 451:
    // y = 3.4e-10 on a row free to fall, 1.3e-6 relative): the fresh seed's
    // dual-tolerance outcome, ours KKT-verified by checkResult.
    // Ours below the fresh seed by no more than the fresh duals' price of
    // ours' within-tolerance violations (pricedViolations): ours' primal-
    // tolerance outcome, not a row-event error.
    const bool freshTol = r.objective < f.objective && freshSubTol;
    const bool primalTol =
        r.objective < f.objective && f.objective - r.objective <= 1.01 * oursPriced + 1e-9 * scale;
    if (diff > 1e-9 * scale) {
      ++fc.toleranceLevel;
      if (diff > 1e-6 * scale && !oursNative && freshTol)
        ++fc.freshUnboundedTolerance;
      else if (diff > 1e-6 * scale && !oursNative && primalTol)
        ++fc.primalTolerance;
      else
        check(diff <= 1e-6 * scale || oursNative,
              tag + " vs fresh seed: " + fmt(r.objective) + " vs " + fmt(f.objective));
    }
  } else if (!(r.status == f.status || (prunes(r) && prunes(f)))) {
    // A certified Infeasible / Cutoff (checkResult verified its Farkas ray
    // or L(y) independently) against a fresh Optimal is a tolerance edge
    // (the fresh seed's point is feasible within tolP only), as against
    // native (RandomStats::nativeContradicted).
    // Either side certified: ours by checkResult (Farkas ray / L(y)), or
    // the fresh seed's Infeasible (its Farkas check) against our KKT point
    // feasible within 1e-7: a tolerance edge between the two contracts.
    const bool certified = r.status == Status::kInfeasible || r.status == Status::kCutoff ||
                           (r.status == Status::kOptimal && f.status == Status::kInfeasible);
    // Ours Optimal (KKT-verified) and native Optimal at the same objective:
    // the fresh seed's tolerance case.
    const bool oursNative = r.status == Status::kOptimal && ref.status == HighsModelStatus::kOptimal &&
                            std::fabs(r.objective - ref.objective) <= 1e-7 * std::max(1.0, std::fabs(ref.objective));
    if (certified)
      ++fc.certifiedDisagreements;
    else if (oursNative)
      ++fc.freshOnly;
    else
      check(false, tag + " vs fresh seed: " + statusName(r.status) + " vs " + statusName(f.status));
  }
}

// Tableau columns of a few structurals by basic variable (original units).
std::map<int, double> tableauByVar(DualSimplex& ds, int j) {
  std::map<int, double> out;
  const int m = ds.numRow();
  std::vector<double> col(static_cast<size_t>(m));
  if (!ds.basisTableauColumn(j, col.data())) return out;
  for (int r = 0; r < m; ++r) out[ds.basicHeader()[size_t(r)]] = col[size_t(r)];
  return out;
}

struct RowEventStats {
  int appends = 0, deletes = 0, activeDeletes = 0, reconciles = 0, bitwise = 0, compactions = 0;
  int weightChecks = 0, activityChecks = 0;
};

// G5 tests 1-5 on one random LP in one eta mode.
void rowEventTrial(std::mt19937& rng, const EtaConfig& cfg, const std::string& tag, RandomStats& st,
                   FreshCompare& fc, RowEventStats& rs) {
  std::uniform_real_distribution<double> U(0, 1);
  const int m = 3 + int(U(rng) * 30), n = 3 + int(U(rng) * 40);
  RandomLp R = makeRandom(rng, m, n, 0.1 + U(rng) * 0.3, false);
  RowModel M{R.A, R.md};
  DualSimplex ds;
  loadWithConfig(ds, M.md, cfg);
  Request req;
  LpBasis none;
  Result r = ds.solveFromBasis(none, req);
  if (r.status != Status::kOptimal) return;
  const std::vector<double> cl0 = M.md.col_lower, cu0 = M.md.col_upper;
  // Some warm rounds: etas on the factor before the row events.
  for (int k = 0; k < 3; ++k) {
    Edits ed = randomEdits(rng, M.md, ds, cl0, cu0);
    r = ds.solve(ed, req);
    if (r.status == Status::kUnreliable) return;
  }
  if (r.status != Status::kOptimal) {
    // back to a feasible point: release everything
    M.md.col_lower = cl0;
    M.md.col_upper = cu0;
    r = ds.solve(fullEdits(M.md), req);
    if (r.status != Status::kOptimal) return;
  }
  Checkpoint cp0;
  ds.checkpoint(cp0);
  const LpModel md0 = M.md;
  // ---- 1. append ----
  const int m0 = ds.numRow();
  const int k = 1 + int(U(rng) * 5);
  appendCuts(rng, M, ds, k);
  ++rs.appends;
  check(ds.numRow() == m0 + k, tag + " rows after append");
  {
    std::vector<double> x, srow;
    ds.getColValues(x);
    ds.getRowValues(srow);
    for (int i = m0; i < m0 + k; ++i) {
      double act = 0;
      for (int j = 0; j < n; ++j) act += M.A.at(i, j) * x[size_t(j)];
      check(std::fabs(act - srow[size_t(i)]) <= 1e-9 * (1 + std::fabs(act)),
            tag + " appended slack value " + fmt(srow[size_t(i)]) + " activity " + fmt(act));
      ++rs.activityChecks;
    }
    for (int i = m0; i < m0 + k; ++i) {
      const int p = ds.state().pos[size_t(n + i)];
      const double w = ds.state().w[size_t(p)], ex = exactWeight(ds, p);
      check(p >= m0 && std::fabs(w - ex) <= 1e-10 * ex,
            tag + " appended row weight " + fmt(w) + " exact " + fmt(ex));
      ++rs.weightChecks;
    }
  }
  // Bitwise truncation with block rows: checkpoint, edits, restore.
  Checkpoint cp1;
  ds.checkpoint(cp1);
  const LpModel md1 = M.md;
  const int probe = int(U(rng) * n);
  const std::map<int, double> col1 = tableauByVar(ds, probe);
  r = ds.solve(Edits(), req);
  compareFresh(tag + " after append", M, ds, r, cfg, inf, st, fc);
  if (r.status == Status::kUnreliable) return;
  for (int k2 = 0; k2 < 2; ++k2) {
    Edits ed = randomEdits(rng, M.md, ds, cl0, cu0);
    if (ds.solve(ed, req).status == Status::kUnreliable) break;
  }
  check(ds.activate(cp1), tag + " activate block checkpoint");
  check(statesEqual(ds.state(), expanded(ds, cp1)), tag + " block checkpoint restored bitwise");
  check(tableauByVar(ds, probe) == col1, tag + " block checkpoint: tableau column bitwise");
  ++rs.bitwise;
  M.md = md1;
  r = ds.solve(fullEdits(M.md), req);
  compareFresh(tag + " block restore", M, ds, r, cfg, inf, st, fc);
  if (r.status == Status::kUnreliable) return;
  // ---- 2./3. deletes (basic, then active) ----
  bool ok = true;
  const int kb = deleteSome(rng, M, ds, false, 1 + int(U(rng) * 3), &ok);
  if (kb) {
    ++rs.deletes;
    check(ok && ds.state().valid, tag + " basic delete keeps the state");
    check(ds.numRow() == M.A.m, tag + " rows after delete");
    r = ds.solve(Edits(), req);
    compareFresh(tag + " after basic delete", M, ds, r, cfg, inf, st, fc);
    if (r.status == Status::kUnreliable) return;
  }
  // Ghost checkpoint (deleted rows still in the epoch): bitwise restore.
  Checkpoint cp2;
  ds.checkpoint(cp2);
  const LpModel md2 = M.md;
  const std::map<int, double> col2 = tableauByVar(ds, probe);
  const int ka = deleteSome(rng, M, ds, true, 1 + int(U(rng) * 2), &ok);
  if (ka) {
    ++rs.activeDeletes;
    if (ok) {
      r = ds.solve(Edits(), req);
      compareFresh(tag + " after active delete", M, ds, r, cfg, inf, st, fc);
      if (r.status == Status::kUnreliable) return;
    }
  }
  // Reconciling restore across the active delete (cp2 has the rows).
  if (ka && ok) {
    check(ds.activate(cp2), tag + " activate across an active delete");
    r = ds.solve(fullEdits(M.md), req);
    compareFresh(tag + " reconcile (active delete)", M, ds, r, cfg, inf, st, fc);
    ++rs.reconciles;
    if (r.status == Status::kUnreliable) return;
  } else if (!ka) {
    check(ds.activate(cp2), tag + " activate ghost checkpoint");
    check(statesEqual(ds.state(), expanded(ds, cp2)), tag + " ghost checkpoint restored bitwise");
    check(tableauByVar(ds, probe) == col2, tag + " ghost checkpoint: tableau column bitwise");
    ++rs.bitwise;
    M.md = md2;
  }
  // ---- 4. reconcile the pre-append checkpoint onto the current rows ----
  check(ds.activate(cp0), tag + " activate pre-append checkpoint");
  check(ds.numRow() == M.A.m && ds.state().m == M.A.m, tag + " reconciled row count");
  r = ds.solve(fullEdits(M.md), req);
  compareFresh(tag + " reconcile pre-append", M, ds, r, cfg, inf, st, fc);
  ++rs.reconciles;
  if (r.status == Status::kUnreliable) return;
  // ---- 5. compaction refactor: tableau columns before and after agree ----
  appendCuts(rng, M, ds, 1 + int(U(rng) * 2));
  deleteSome(rng, M, ds, false, 1);
  if (ds.factor().epoch().lpv.version() != ds.layoutVersion()) {
    const std::map<int, double> before = tableauByVar(ds, probe);
    LpBasis b;
    ds.getBasis(b);
    check(ds.installBasis(b, WeightMode::kExact), tag + " compaction refactor");
    check(ds.factor().epoch().lpv.version() == ds.layoutVersion(), tag + " refactor compacts the epoch");
    check(ds.testHooks().checkEligible(), tag + " eligible partition after compaction");
    const std::map<int, double> after = tableauByVar(ds, probe);
    bool same = before.size() == after.size();
    for (const auto& kv : before) {
      auto it = after.find(kv.first);
      if (it == after.end() || std::fabs(it->second - kv.second) > 1e-12 * (1 + std::fabs(kv.second))) same = false;
    }
    check(same, tag + " tableau column before/after compaction");
    ++rs.compactions;
    r = ds.solve(fullEdits(M.md), req);
    compareFresh(tag + " after compaction", M, ds, r, cfg, inf, st, fc);
  }
}

// G5 test 6: random interleavings of appends, deletes (basic and active),
// bound edits, checkpoints, restores (same and foreign row sets) and
// refactors; every solve is certified and compared with a fresh seed.
void rowEventFuzzTrial(std::mt19937& rng, const EtaConfig& cfg, const std::string& tag, RandomStats& st,
                       FreshCompare& fc, RowEventStats& rs) {
  std::uniform_real_distribution<double> U(0, 1);
  const int m = 3 + int(U(rng) * 25), n = 3 + int(U(rng) * 35);
  RandomLp R = makeRandom(rng, m, n, 0.1 + U(rng) * 0.3, U(rng) < 0.2);
  RowModel M{R.A, R.md};
  DualSimplex ds;
  loadWithConfig(ds, M.md, cfg);
  // Compaction refactors after deletes (G2 trigger) in 30% of the trials
  // (BEERS_TEST_LP_ROW_NO_GHOST_DRAW: none, and the random sequence of the runs
  // before the trigger existed).
  static const bool noDraw = std::getenv("BEERS_TEST_LP_ROW_NO_GHOST_DRAW") != nullptr;
  if (!noDraw && U(rng) < 0.3) ds.testHooks().overrides.ghostRefactorMin = 0;
  Request req;
  LpBasis none;
  Result r = ds.solveFromBasis(none, req);
  if (r.status == Status::kUnreliable) return;
  const std::vector<double> cl0 = M.md.col_lower, cu0 = M.md.col_upper;
  struct Saved {
    Checkpoint cp;
    LpModel md;
  };
  std::vector<std::unique_ptr<Saved>> saved;
  static const char* logTag = std::getenv("BEERS_TEST_LP_ROW_LOG");
  const bool log = logTag && tag.find(logTag) != std::string::npos;
  auto rowResidual = [&]() {
    std::vector<double> x, sr;
    ds.getColValues(x);
    ds.getRowValues(sr);
    double worst = 0;
    for (int i = 0; i < M.A.m; ++i) {
      double act = 0;
      for (int j = 0; j < M.A.n; ++j) act += M.A.at(i, j) * x[size_t(j)];
      worst = std::max(worst, std::fabs(act - sr[size_t(i)]) / (1 + std::fabs(act)));
    }
    return worst;
  };
  auto basisError = [&]() {
    double worst = 0;
    const int mm = ds.numRow();
    std::vector<double> col(static_cast<size_t>(mm));
    for (int r = 0; r < mm; ++r) {
      const int v = ds.basicHeader()[size_t(r)];
      if (v >= M.A.n) continue;
      if (!ds.basisTableauColumn(v, col.data())) return -1.0;
      for (int k = 0; k < mm; ++k) worst = std::max(worst, std::fabs(col[size_t(k)] - (k == r ? 1.0 : 0.0)));
    }
    return worst;
  };
  // Internal consistency (log mode): nonbasic values at the bound their
  // status names, internal bounds equal to the model's.
  auto stateCheck = [&]() {
    const DualState& st = ds.state();
    const LpData& lp = ds.data();
    const int n = M.A.n, mm = ds.numRow();
    int bad = 0;
    for (int v = 0; v < n + mm; ++v) {
      const double sc = lp.positionScale(v);
      const double lo = st.lower[size_t(v)] * sc, up = st.upper[size_t(v)] * sc;
      const double mlo = v < n ? M.md.col_lower[size_t(v)] : M.md.row_lower[size_t(v - n)];
      const double mup = v < n ? M.md.col_upper[size_t(v)] : M.md.row_upper[size_t(v - n)];
      auto same = [](double a, double b) { return a == b || std::fabs(a - b) <= 1e-9 * (1 + std::fabs(b)); };
      if (!same(lo, mlo) || !same(up, mup)) {
        if (bad++ < 4) std::printf("LOG bound v=%d engine [%g,%g] model [%g,%g]\n", v, lo, up, mlo, mup);
      }
      const uint8_t s0 = st.status[size_t(v)];
      const double x = st.x[size_t(v)];
      if ((s0 == kVarLower && x != st.lower[size_t(v)]) || (s0 == kVarUpper && x != st.upper[size_t(v)])) {
        if (bad++ < 8) std::printf("LOG status v=%d st=%d x=%g lo=%g up=%g\n", v, int(s0), x, st.lower[size_t(v)], st.upper[size_t(v)]);
      }
    }
    return bad;
  };
  for (int step = 0; step < 14; ++step) {
    const double e = U(rng);
    const std::string stag = tag + " step " + std::to_string(step);
    if (log) std::printf("LOG basis error %.3g state issues %d\n", ds.state().valid ? basisError() : -2.0,
                         ds.state().valid ? stateCheck() : -1);
    if (log)
      std::printf("LOG %s e=%.3f valid=%d m=%d t=%d block=%d ghosts=%d resid=%.3g\n", stag.c_str(), e,
                  int(ds.state().valid), ds.numRow(), ds.factor().numUpdates(),
                  ds.state().valid ? const_cast<BasisFactor&>(ds.factor()).blockRows() : -1,
                  ds.state().valid ? const_cast<BasisFactor&>(ds.factor()).ghostRows() : -1,
                  ds.state().valid ? rowResidual() : -1.0);
    if (!ds.state().valid) {
      r = ds.solveFromBasis(none, req);
      if (r.status == Status::kUnreliable) return;
      continue;
    }
    if (e < 0.2) {
      appendCuts(rng, M, ds, 1 + int(U(rng) * 4));
      ++rs.appends;
    } else if (e < 0.32) {
      if (deleteSome(rng, M, ds, false, 1 + int(U(rng) * 3))) ++rs.deletes;
    } else if (e < 0.42) {
      bool ok = true;
      if (deleteSome(rng, M, ds, true, 1 + int(U(rng) * 2), &ok)) ++rs.activeDeletes;
      if (!ok) continue;
    } else if (e < 0.55) {
      saved.emplace_back(new Saved);
      ds.checkpoint(saved.back()->cp);
      // The checkpoint's bound / cost lists are kept incrementally
      // across row events; the expansion must be the live state.
      if (ds.state().valid)
        check(statesEqual(ds.state(), expanded(ds, saved.back()->cp)), stag + " checkpoint round trip");
      saved.back()->md = M.md;
      continue;
    } else if (e < 0.68 && !saved.empty()) {
      const size_t pick = size_t(U(rng) * saved.size());
      Saved& sv = *saved[pick];
      const bool sameRows = sv.cp.lp.sameRows(ds.data());
      if (log)
        std::printf("LOG restore pick=%zu of %zu sameRows=%d cp.m=%d shifted=%zu\n", pick, saved.size(), int(sameRows),
                    sv.cp.state.m, sv.cp.state.shifted.size());
      check(ds.activate(sv.cp), stag + " activate");
      if (sameRows) {
        check(statesEqual(ds.state(), expanded(ds, sv.cp)), stag + " restore bitwise");
        ++rs.bitwise;
      } else {
        ++rs.reconciles;
      }
      r = ds.solve(fullEdits(M.md), req);
      compareFresh(stag + " restore", M, ds, r, cfg, inf, st, fc);
      continue;
    } else if (e < 0.75) {
      LpBasis b;
      ds.getBasis(b);
      check(ds.installBasis(b, WeightMode::kExact), stag + " refactor");
      ++rs.compactions;
    } else {
      Edits ed = randomEdits(rng, M.md, ds, cl0, cu0);
      Request q = req;
      if (U(rng) < 0.2) q.cutoff = -1e3 * U(rng);
      r = ds.solve(ed, q);
      compareFresh(stag + " edit", M, ds, r, cfg, q.cutoff, st, fc);
      continue;
    }
    check(ds.numRow() == M.A.m, stag + " row count");
    r = ds.solve(Edits(), req);
    compareFresh(stag, M, ds, r, cfg, inf, st, fc);
  }
}

// An active-row deletion deliberately changes the basis and resets its
// leaving variable to a bound.  The required primal reconstruction must not
// classify this algebraic displacement as accumulated numerical drift.
void testRestoreActiveDeleteDrift() {
  for (bool inject : {false, true}) {
    Dense A{2, 1, {1.0, 1.0}};
    LpModel md = toModel(A, {-1.0}, {0.0}, {1.0}, {-inf, -inf}, {0.5, 0.75});
    DualSimplex ds;
    check(ds.load(md), "restore-active-delete load");
    Request req;
    LpBasis none;
    check(ds.solveFromBasis(none, req).status == Status::kOptimal,
          "restore-active-delete initial optimal");
    check(ds.state().status[size_t(1)] != kVarBasic,
          "restore-active-delete deleted row active in checkpoint");
    Checkpoint cp;
    ds.checkpoint(cp);
    const uint8_t del[] = {1, 0};
    check(ds.deleteRows(del), "restore-active-delete live row deletion");
    // Test-only corruption of a retained basic value: reconstruction must
    // still measure genuine drift; production sticky policy is untouched.
    if (inject) cp.state.x[size_t(2)] += 0.125;
    ds.testHooks().resetCounters();
    check(ds.activate(cp), "restore-active-delete supported reconcile");
    check(ds.counters().reconciles == 1 && ds.counters().reconcileActive == 1,
          "restore-active-delete reconcile path exercised");
    std::vector<double> x, rows;
    ds.getColValues(x);
    ds.getRowValues(rows);
    const double residual = std::fabs(x[0] - rows[0]);
    check(x.size() == 1 && rows.size() == 1 && residual < 1e-12,
          "restore-active-delete immediate primal equation");
    const double drift = ds.counters().maxDrift;
    check(inject ? drift > 0.01 : drift < 1e-12,
          inject ? "restore-active-delete genuine drift measured"
                 : "restore-active-delete expected displacement is not numerical drift");
    check(ds.solve(Edits(), req).status == Status::kOptimal,
          "restore-active-delete final optimal");
    ds.getColValues(x);
    check(x.size() == 1 && std::fabs(x[0] - 0.75) < 1e-12,
          "restore-active-delete independent known optimum");
    const auto fresh = ds.counters().freshChecks;
    for (int repeat = 0; repeat < 2; ++repeat)
      check(ds.solve(Edits(), req).status == Status::kOptimal,
            "restore-active-delete repeated optimum");
    std::cout << "restore-active-delete inject=" << inject << " residual=" << residual
              << " drift=" << drift << " repeated_fresh=" << ds.counters().freshChecks - fresh << '\n';
  }
}

void testRowEvents() {
  testRestoreActiveDeleteDrift();
  const bool fuzz = std::getenv("BEERS_TEST_LP_FUZZ") != nullptr;
  int trials = fuzz ? 1000 : 60;
  if (const char* t = std::getenv("BEERS_TEST_LP_FUZZ_TRIALS")) trials = std::atoi(t);
  std::vector<uint32_t> seeds = {1};
  if (fuzz) seeds = {1, 2, 3, 4, 5, 6};
  if (const char* sl = std::getenv("BEERS_TEST_LP_FUZZ_SEEDS")) {
    seeds.clear();
    std::stringstream ss(sl);
    std::string it;
    while (std::getline(ss, it, ',')) seeds.push_back(uint32_t(std::atoi(it.c_str())));
  }
  const char* only = std::getenv("BEERS_TEST_LP_ROW_CONFIGS");
  for (const EtaConfig& cfg : kEtaConfigs) {
    if (only && std::string(only).find(cfg.name) == std::string::npos) continue;
    RandomStats st;
    FreshCompare fc;
    RowEventStats rs;
    const int before = beers_test::failures;
    for (uint32_t seed : seeds) {
      std::mt19937 rng(31000u + seed * 7u + uint32_t(cfg.compact) * 101u + uint32_t(cfg.ft == FtMode::kOn ? 'n' : 'f'));
      const int nTests = fuzz ? trials / 4 : trials / 2;
      for (int t = 0; t < nTests; ++t)
        rowEventTrial(rng, cfg, std::string("rows ") + cfg.name + " seed " + std::to_string(seed) + " trial " +
                                    std::to_string(t), st, fc, rs);
      for (int t = 0; t < trials - nTests; ++t)
        rowEventFuzzTrial(rng, cfg, std::string("rowfuzz ") + cfg.name + " seed " + std::to_string(seed) +
                                        " trial " + std::to_string(t), st, fc, rs);
    }
    std::cout << "row events " << cfg.name << ": appends=" << rs.appends << " deletes=" << rs.deletes
              << " active=" << rs.activeDeletes << " reconciles=" << rs.reconciles << " bitwise=" << rs.bitwise
              << " compactions=" << rs.compactions << " weight_checks=" << rs.weightChecks
              << " fresh=" << fc.compared << " (optimal " << fc.optimal << ", certified disagreements "
              << fc.certifiedDisagreements << ", tolerance level " << fc.toleranceLevel << ", native-only "
              << fc.nativeOnly << ", unbounded-side tolerance " << fc.unboundedTolerance << " (fresh side "
              << fc.freshUnboundedTolerance << "), primal-tolerance " << fc.primalTolerance << ", fresh-only "
              << fc.freshOnly
              << ") solves=" << st.solves
              << " optimal=" << st.optimal << " infeasible=" << st.infeasible << " cutoff=" << st.cutoffs
              << " unreliable=" << st.unreliable << " failures=" << beers_test::failures - before << '\n';
  }
}


// ---- column and coefficient edits ----------------------------------------------

// Model edits on the column-wise LpModel.
void appendColumn(LpModel& md, double cost, double lo, double up, const std::vector<std::pair<int, double>>& entries) {
  for (const auto& e : entries) {
    md.a_index.push_back(e.first);
    md.a_value.push_back(e.second);
  }
  md.a_start.push_back(LpIndex(md.a_index.size()));
  md.col_cost.push_back(cost);
  md.col_lower.push_back(lo);
  md.col_upper.push_back(up);
  ++md.num_col;
}

void deleteColumns(LpModel& md, const std::vector<uint8_t>& del) {
  LpModel out = md;
  out.num_col = 0;
  out.col_cost.clear();
  out.col_lower.clear();
  out.col_upper.clear();
  out.a_start.assign(1, 0);
  out.a_index.clear();
  out.a_value.clear();
  for (int j = 0; j < md.num_col; ++j) {
    if (del[size_t(j)]) continue;
    for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e) {
      out.a_index.push_back(md.a_index[size_t(e)]);
      out.a_value.push_back(md.a_value[size_t(e)]);
    }
    out.a_start.push_back(LpIndex(out.a_index.size()));
    out.col_cost.push_back(md.col_cost[size_t(j)]);
    out.col_lower.push_back(md.col_lower[size_t(j)]);
    out.col_upper.push_back(md.col_upper[size_t(j)]);
    ++out.num_col;
  }
  md = std::move(out);
}

// a_ij = v (v = 0 removes the entry).
void setCoefficient(LpModel& md, int i, int j, double v) {
  LpModel out = md;
  out.a_start.assign(1, 0);
  out.a_index.clear();
  out.a_value.clear();
  for (int k = 0; k < md.num_col; ++k) {
    bool placed = k != j;
    for (LpIndex e = md.a_start[size_t(k)]; e < md.a_start[size_t(k) + 1]; ++e) {
      const int r = md.a_index[size_t(e)];
      if (k == j && !placed && r >= i) {
        if (v != 0) {
          out.a_index.push_back(i);
          out.a_value.push_back(v);
        }
        placed = true;
        if (r == i) continue;
      }
      out.a_index.push_back(r);
      out.a_value.push_back(md.a_value[size_t(e)]);
    }
    if (!placed && v != 0) {
      out.a_index.push_back(i);
      out.a_value.push_back(v);
    }
    out.a_start.push_back(LpIndex(out.a_index.size()));
  }
  md = std::move(out);
}

// A column of a random LP's kinds that keeps the LP bounded: boxed (also at
// a nonzero lower bound), lower-bounded with a nonnegative cost, or free
// with a zero cost.
void randomColumn(std::mt19937& rng, LpModel& md, bool degenerate) {
  std::uniform_real_distribution<double> U(0, 1);
  std::vector<std::pair<int, double>> entries;
  for (int i = 0; i < md.num_row; ++i)
    if (U(rng) < 0.4) entries.push_back({i, std::round(U(rng) * 20 - 10)});
  entries.erase(std::remove_if(entries.begin(), entries.end(), [](const std::pair<int, double>& e) { return e.second == 0; }),
                entries.end());
  if (entries.empty()) entries.push_back({int(U(rng) * md.num_row), 1.0});
  double c = degenerate && U(rng) < 0.6 ? 0.0 : std::round(U(rng) * 20 - 10);
  const double kind = U(rng);
  double lo = 0, up = std::ceil(U(rng) * 5);
  if (kind < 0.25) {
    lo = 1;
    up = 1 + std::ceil(U(rng) * 4);
  } else if (kind < 0.45) {
    up = inf;
    c = std::fabs(c);
  } else if (kind < 0.55) {
    lo = -inf;
    up = inf;
    c = 0;
  }
  appendColumn(md, c, lo, up, entries);
}

// The engine side of the node route's column and coefficient events
// (BeersLpRoute::carryBasis): the basis of a solved state is carried onto
// the edited model (appended columns nonbasic at a bound, deleted basic
// columns' positions given to the logicals replacementLogicals names, the
// basis unchanged for a changed coefficient), and an engine loaded with
// the edited model starts from it with kPrimalIfFeasible, as the route's
// first solve after an event does.  Each answer must agree with a cold
// engine solve of the edited model and with the native solver.  A single
// basic column deleted and repaired on the live factor must install
// without a singular column.  Random LPs, every other one degenerate (most
// costs zero, duplicated columns), rounds of one to four mixed edits.
struct ColumnEditStats {
  int64_t rounds = 0, appends = 0, deletes = 0, basicDeletes = 0, repairs = 0, fills = 0, coefficients = 0;
  int64_t singleRepairs = 0, optimal = 0, infeasible = 0, primalEntries = 0, unreliable = 0;
};

void columnEditTrial(std::mt19937& rng, const std::string& tag, ColumnEditStats& st) {
  std::uniform_real_distribution<double> U(0, 1);
  const bool degenerate = U(rng) < 0.5;
  const int m = 3 + int(U(rng) * 10), n = m + int(U(rng) * (m + 4));
  RandomLp R = makeRandom(rng, m, n, 0.45, false);
  LpModel md = R.md;
  if (degenerate) {
    for (int j = 0; j < md.num_col; ++j)
      if (U(rng) < 0.6) md.col_cost[size_t(j)] = 0;
    for (int k = 0; k < 2; ++k) {
      const int j = int(U(rng) * md.num_col);
      std::vector<std::pair<int, double>> entries;
      for (LpIndex e = md.a_start[size_t(j)]; e < md.a_start[size_t(j) + 1]; ++e)
        entries.push_back({md.a_index[size_t(e)], md.a_value[size_t(e)]});
      appendColumn(md, md.col_cost[size_t(j)], md.col_lower[size_t(j)], md.col_upper[size_t(j)], entries);
    }
  }
  std::unique_ptr<DualSimplex> ds(new DualSimplex());
  std::string why;
  check(ds->load(md, &why), tag + ": load " + why);
  Result r = ds->solveFromBasis(LpBasis(), Request());
  for (int round = 0; round < 8; ++round) {
    if (!ds->hasState()) return;
    const std::string rt = tag + " round " + std::to_string(round);
    LpBasis basis;
    ds->getBasis(basis);
    const int edits = 1 + int(U(rng) * 4);
    bool liveFactor = true;  // the model is the one ds solved
    bool singleRepair = false;
    for (int e = 0; e < edits; ++e) {
      const double kind = U(rng);
      if (kind < 0.35) {
        const int k = 1 + int(U(rng) * 3);
        for (int a = 0; a < k; ++a) {
          randomColumn(rng, md, degenerate);
          const double lo = md.col_lower.back(), up = md.col_upper.back();
          basis.col_status.push_back(std::isfinite(lo)   ? LpBasisStatus::kLower
                                     : std::isfinite(up) ? LpBasisStatus::kUpper
                                                         : LpBasisStatus::kZero);
        }
        ++st.appends;
      } else if (kind < 0.7 && md.num_col > 2) {
        std::vector<uint8_t> del(size_t(md.num_col), 0);
        std::vector<int32_t> basic;
        // One column, basic when there is one (two thirds of the deletes),
        // sometimes a second one.
        int j = int(U(rng) * md.num_col);
        if (U(rng) < 0.67)
          for (int t = 0; t < md.num_col; ++t)
            if (basis.col_status[size_t((j + t) % md.num_col)] == LpBasisStatus::kBasic) {
              j = (j + t) % md.num_col;
              break;
            }
        del[size_t(j)] = 1;
        if (U(rng) < 0.3) del[size_t(int(U(rng) * md.num_col))] = 1;
        for (int t = 0; t < md.num_col; ++t)
          if (del[size_t(t)] && basis.col_status[size_t(t)] == LpBasisStatus::kBasic) basic.push_back(t);
        int missing = int(basic.size());
        if (liveFactor && !basic.empty()) {
          std::vector<int32_t> rows(basic.size(), -1);
          check(ds->replacementLogicals(basic.data(), int(basic.size()), rows.data()), rt + ": replacement logicals");
          for (int32_t i : rows)
            if (i >= 0) {
              check(basis.row_status[size_t(i)] != LpBasisStatus::kBasic, rt + ": replacement logical is nonbasic");
              basis.row_status[size_t(i)] = LpBasisStatus::kBasic;
              ++st.repairs;
              --missing;
            }
          singleRepair = basic.size() == 1 && missing == 0 && edits == 1;
        }
        for (int i = 0; i < md.num_row && missing > 0; ++i)
          if (basis.row_status[size_t(i)] != LpBasisStatus::kBasic) {
            basis.row_status[size_t(i)] = LpBasisStatus::kBasic;
            ++st.fills;
            --missing;
          }
        size_t next = 0;
        for (size_t t = 0; t < del.size(); ++t)
          if (!del[t]) basis.col_status[next++] = basis.col_status[t];
        basis.col_status.resize(next);
        deleteColumns(md, del);
        ++st.deletes;
        st.basicDeletes += int64_t(basic.size());
      } else {
        const int i = int(U(rng) * md.num_row);
        int j = int(U(rng) * md.num_col);
        if (U(rng) < 0.5)
          for (int t = 0; t < md.num_col; ++t)
            if (basis.col_status[size_t((j + t) % md.num_col)] == LpBasisStatus::kBasic) {
              j = (j + t) % md.num_col;
              break;
            }
        const double v = U(rng) < 0.15 ? 0.0 : std::round(U(rng) * 20 - 10);
        setCoefficient(md, i, j, v);
        ++st.coefficients;
      }
      liveFactor = false;
    }
    ++st.rounds;
    std::unique_ptr<DualSimplex> next(new DualSimplex());
    check(next->load(md, &why), rt + ": load edited " + why);
    if (singleRepair) {
      // The repaired basis installs as it is: no column was singular.
      DualSimplex probe;
      check(probe.load(md, &why), rt + ": load probe");
      if (probe.installBasis(basis, WeightMode::kExactIfSmall)) {
        LpBasis got;
        probe.getBasis(got);
        bool same = true;
        for (int j = 0; j < md.num_col; ++j)
          same = same && (got.col_status[size_t(j)] == LpBasisStatus::kBasic) ==
                             (basis.col_status[size_t(j)] == LpBasisStatus::kBasic);
        for (int i = 0; i < md.num_row; ++i)
          same = same && (got.row_status[size_t(i)] == LpBasisStatus::kBasic) ==
                             (basis.row_status[size_t(i)] == LpBasisStatus::kBasic);
        check(same, rt + ": repaired basis installs without a replacement");
        ++st.singleRepairs;
      } else {
        check(false, rt + ": repaired basis did not factor");
      }
    }
    Request req;
    req.method = Method::kPrimalIfFeasible;
    const int64_t primal0 = next->counters().primalEntries;
    r = next->solveFromBasis(basis, req);
    st.primalEntries += next->counters().primalEntries - primal0;
    DualSimplex fresh;
    check(fresh.load(md, &why), rt + ": load fresh");
    const Result f = fresh.solveFromBasis(LpBasis(), Request());
    const Reference ref = referenceSolve(md);
    if (r.status == Status::kUnreliable || f.status == Status::kUnreliable) {
      ++st.unreliable;
      check(r.status == f.status || r.status == Status::kUnreliable || f.status == Status::kUnreliable,
            rt + ": status " + statusName(r.status) + " vs fresh " + statusName(f.status));
    } else {
      check(r.status == f.status, rt + ": status " + statusName(r.status) + " vs fresh " + statusName(f.status));
    }
    if (r.status == Status::kOptimal) {
      ++st.optimal;
      const Kkt k = kktCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, *next);
      check(k.ok(), rt + ": kkt " + k.str());
      if (f.status == Status::kOptimal)
        check(std::fabs(r.objective - f.objective) <= 1e-7 * (1 + std::fabs(f.objective)),
              rt + ": objective " + fmt(r.objective) + " vs fresh " + fmt(f.objective));
      check(ref.status == HighsModelStatus::kOptimal &&
                std::fabs(r.objective - ref.objective) <= 1e-7 * (1 + std::fabs(ref.objective)),
            rt + ": objective " + fmt(r.objective) + " vs native " + fmt(ref.objective));
    } else if (r.status == Status::kInfeasible) {
      ++st.infeasible;
      check(farkasCheck(md, md.col_lower, md.col_upper, md.row_lower, md.row_upper, *next),
            rt + ": farkas certificate");
      check(ref.status != HighsModelStatus::kOptimal, rt + ": infeasible but native optimal");
    }
    ds = std::move(next);
  }
}

void testColumnEdits() {
  std::mt19937 rng(20261121);
  const int trials = std::getenv("BEERS_TEST_LP_FUZZ") ? 2000 : 200;
  ColumnEditStats st;
  const int before = beers_test::failures;
  for (int t = 0; t < trials; ++t) columnEditTrial(rng, "cols trial " + std::to_string(t), st);
  check(st.appends > 0 && st.basicDeletes > 0 && st.repairs > 0 && st.coefficients > 0 && st.singleRepairs > 0 &&
            st.primalEntries > 0,
        "cols: every edit kind ran");
  std::cout << "column edits: rounds=" << st.rounds << " appends=" << st.appends << " deletes=" << st.deletes
            << " (basic " << st.basicDeletes << ", repairs " << st.repairs << ", fills " << st.fills
            << ", single repairs installed " << st.singleRepairs << ") coefficients=" << st.coefficients
            << " optimal=" << st.optimal << " infeasible=" << st.infeasible << " primal_entries=" << st.primalEntries
            << " unreliable=" << st.unreliable << " failures=" << beers_test::failures - before << '\n';
}


// Config::seed: the engine's random choices follow the caller's seed.  An
// all-ties assignment LP (every permutation optimal, costs all 1) solved
// cold by a standalone engine with the entry perturbation: seed 0 twice is
// the same solve bit for bit, every seed reaches the same optimum, and the
// seeds reach more than one vertex.
void testEngineSeed() {
  const int k = 6;
  Dense A{2 * k, k * k, std::vector<double>(size_t(2 * k * k * k), 0.0)};
  for (int i = 0; i < k; ++i)
    for (int j = 0; j < k; ++j) {
      A.at(i, i * k + j) = 1;
      A.at(k + j, i * k + j) = 1;
    }
  LpModel md = toModel(A, std::vector<double>(size_t(k * k), 1.0), std::vector<double>(size_t(k * k), 0.0),
                       std::vector<double>(size_t(k * k), 1.0), std::vector<double>(size_t(2 * k), 1.0),
                       std::vector<double>(size_t(2 * k), 1.0));
  auto solveAt = [&](uint64_t seed, std::vector<double>& x, int64_t& iters) {
    DualSimplex ds;
    ds.config().standalone = true;
    ds.config().entryPerturb = true;
    ds.config().perturbColdSolves = true;
    ds.config().seed = seed;
    check(ds.load(md), "engine-seed load");
    Request req;
    const Result r = ds.solveFromBasis(LpBasis(), req);
    check(r.status == Status::kOptimal && std::fabs(r.objective - k) < 1e-9,
          "engine-seed " + std::to_string(seed) + ": " + statusName(r.status) + " " + fmt(r.objective));
    ds.getColValues(x);
    iters = r.iterations;
  };
  std::vector<double> x0, x0b;
  int64_t i0 = 0, i0b = 0;
  solveAt(0, x0, i0);
  solveAt(0, x0b, i0b);
  check(x0 == x0b && i0 == i0b, "engine-seed: seed 0 not reproducible");
  int distinct = 0;
  for (uint64_t seed = 1; seed <= 8; ++seed) {
    std::vector<double> x;
    int64_t it = 0;
    solveAt(seed, x, it);
    if (x != x0) ++distinct;
  }
  check(distinct > 0, "engine-seed: seeds 1-8 all reach seed 0's vertex");
  std::cout << "engine-seed: seeds 1-8 at another vertex than seed 0: " << distinct << '\n';
}
