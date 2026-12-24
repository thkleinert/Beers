// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// An LP on its own solver object (BeersObjectLp): its views against its
// queries, the hand pivot of the dual-vertex search and the primal start.
#include "BeersObjectLpTestSupport.hpp"

// ---- Backend-neutral conformance: views against queries -------------------
// Uses only the neutral API.



// The lambda-cleanup LP's pattern: one persistent LP configured once (log
// off, presolve off, a sticky iteration limit), edited and re-solved warm,
// with a cumulative work deadline on every solve and a cold retry.  The
// factory instance with LpThreads::kSerial and work_deadline must match,
// bitwise, a raw Highs solved through rawSerialRun()
// with a tick-clamp callback installed once.  Run on a thread of a -j 2 scheduler, where a
// hard-coded threads=1 would be refused.
TEST_CASE("LpIfaceAuxiliaryPattern", "[lp_iface]") {
  const int kThreads = 2;
  Highs outer;
  outer.resetGlobalScheduler(true);
  outer.setOptionValue("output_flag", false);
  outer.setOptionValue("threads", kThreads);
  REQUIRE(outer.passModel(ifaceTinyLp()) == HighsStatus::kOk);
  REQUIRE(outer.run() == HighsStatus::kOk);
  REQUIRE(highs::parallel::attached_num_threads() == kThreads);

  const HighsLp lp = ifaceAdlittle();
  double full_ticks = 0;
  {
    RawHighs h;
    REQUIRE(h.passModel(lp) == HighsStatus::kOk);
    REQUIRE(rawSerialRun(h) == HighsStatus::kOk);
    full_ticks = h.cumulativeSyntheticTick();
  }
  REQUIRE(full_ticks > 0);

  // The reference: the raw recipe.
  RawHighs raw;
  raw.setOptionValue("presolve", kHighsOffString);
  raw.setOptionValue("simplex_iteration_limit", HighsInt{10000});
  double stop = 1e300;
  {
    Highs* rp = &raw;
    const double* sp = &stop;
    raw.setCallback(
        [rp, sp](int, const std::string&, const HighsCallbackOutput*,
                 HighsCallbackInput* data_in, void*) {
          data_in->user_interrupt = rp->cumulativeSyntheticTick() > *sp;
        },
        nullptr);
    raw.startCallback(kCallbackSimplexInterrupt);
  }
  REQUIRE(raw.passModel(lp) == HighsStatus::kOk);

  // After: the factory instance with neutral settings.
  std::unique_ptr<BeersTestLp> be = makeTestLp(true);
  REQUIRE(be != nullptr);
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.presolve = LpToggle::kOff;
  settings.threads = LpThreads::kSerial;
  settings.iteration_limit = 10000;
  REQUIRE(be->configure(settings) == LpReturn::kOk);
  BeersTestLp* hb = be.get();
  REQUIRE(hb != nullptr);
  REQUIRE(be->loadModel(toModel(lp)) == LpReturn::kOk);

  auto request = [&](LpStart start) {
    LpSolveRequest r;
    r.start = start;
    r.time_limit = 1e3;
    r.work_deadline = stop;
    return r;
  };
  LpSolveResult result;
  // 1. First solve (cold by construction).
  raw.setOptionValue("time_limit", raw.getRunTime() + 1e3);
  HighsStatus raw_call = rawSerialRun(raw);
  LpReturn be_call = be->solve(request(LpStart::kWarm), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(raw.getOptions().threads == kThreads);
  REQUIRE(hb->highs().getOptions().threads == kThreads);
  REQUIRE(hb->highs().getOptions().parallel == kHighsOffString);

  // 2. Cost and row-bound edits, warm re-solve.
  std::vector<double> cost(lp.col_cost_.begin(), lp.col_cost_.begin() + 10);
  for (double& c : cost) c *= 1.5;
  REQUIRE(raw.changeColsCost(0, 9, cost.data()) == HighsStatus::kOk);
  REQUIRE(be->changeColCostsRange(0, 9, cost.data()) == LpReturn::kOk);
  const LpIndex row = 0;
  const double lo = lp.row_lower_[0] - 1, up = lp.row_upper_[0] + 1;
  REQUIRE(raw.changeRowBounds(row, lo, up) == HighsStatus::kOk);
  REQUIRE(be->changeRowBounds(1, &row, &lo, &up) == LpReturn::kOk);
  raw_call = rawSerialRun(raw);
  be_call = be->solve(request(LpStart::kWarm), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);

  // 3. Cold solve under a deadline that binds.
  stop = raw.cumulativeSyntheticTick() + 0.1 * full_ticks;
  raw.clearSolver();
  raw_call = rawSerialRun(raw);
  REQUIRE(raw.getModelStatus() == HighsModelStatus::kInterrupt);
  be_call = be->solve(request(LpStart::kCold), result);
  requireSameSolve(raw, raw_call, *be, be_call, result, true);

  // 4. Cold retry with the deadline out of reach.
  stop = 1e300;
  raw.clearSolver();
  raw_call = rawSerialRun(raw);
  be_call = be->solve(request(LpStart::kCold), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);
  REQUIRE(result.status == LpStatus::kOptimal);

  // 5. The load.  The cleanup assembles its closure row-wise and
  // transposes it into the column-wise LpModel, each column listing its
  // rows in increasing order.  That must be exactly the matrix the solver
  // object builds from the row-wise HighsLp, and solve the same.
  {
    HighsLp rowwise = lp;
    rowwise.ensureRowwise();
    REQUIRE(rowwise.a_matrix_.isRowwise());
    const HighsInt num_col = rowwise.num_col_, num_row = rowwise.num_row_;
    const std::vector<HighsInt>& rs = rowwise.a_matrix_.start_;
    const std::vector<HighsInt>& ri = rowwise.a_matrix_.index_;
    const std::vector<double>& rv = rowwise.a_matrix_.value_;
    // The cleanup's transpose (buildWorkerLp).
    LpModel model;
    model.num_col = num_col;
    model.num_row = num_row;
    model.col_cost = rowwise.col_cost_;
    model.col_lower = rowwise.col_lower_;
    model.col_upper = rowwise.col_upper_;
    model.row_lower = rowwise.row_lower_;
    model.row_upper = rowwise.row_upper_;
    const LpIndex num_nz = rs[num_row];
    model.a_start.assign(num_col + 1, 0);
    for (LpIndex k = 0; k < num_nz; ++k) ++model.a_start[ri[k] + 1];
    for (HighsInt c = 0; c < num_col; ++c)
      model.a_start[c + 1] += model.a_start[c];
    model.a_index.resize(num_nz);
    model.a_value.resize(num_nz);
    std::vector<LpIndex> fill(model.a_start.begin(), model.a_start.end() - 1);
    for (HighsInt r = 0; r < num_row; ++r)
      for (LpIndex k = rs[r]; k < rs[r + 1]; ++k) {
        const LpIndex pos = fill[ri[k]]++;
        model.a_index[pos] = r;
        model.a_value[pos] = rv[k];
      }

    RawHighs raw_rw;
    raw_rw.setOptionValue("presolve", kHighsOffString);
    REQUIRE(raw_rw.passModel(rowwise) == HighsStatus::kOk);
    std::unique_ptr<BeersTestLp> be_rw =
        makeTestLp(true);
    REQUIRE(be_rw->configure(settings) == LpReturn::kOk);
    REQUIRE(be_rw->loadModel(std::move(model)) == LpReturn::kOk);

    const HighsSparseMatrix& held = raw_rw.getLp().a_matrix_;
    REQUIRE(held.isColwise());
    const HighsSparseMatrix& mine = be_rw->highs().getLp().a_matrix_;
    REQUIRE(mine.isColwise());
    REQUIRE(mine.start_ == held.start_);
    REQUIRE(std::vector<HighsInt>(mine.index_.begin(),
                                  mine.index_.begin() + num_nz) == held.index_);
    REQUIRE(std::vector<double>(mine.value_.begin(),
                                mine.value_.begin() + num_nz) == held.value_);

    const HighsStatus raw_rw_call = rawSerialRun(raw_rw);
    LpSolveRequest plain;
    const LpReturn be_rw_call = be_rw->solve(plain, result);
    requireSameSolve(raw_rw, raw_rw_call, *be_rw, be_rw_call, result);
    REQUIRE(result.status == LpStatus::kOptimal);
  }

  outer.resetGlobalScheduler(true);
}

// The two loads of an object LP: a HighsLp as is (loadLp) and the neutral
// model of it (fromHighsLp + loadModel).  Both hold the same model and
// solve the same; a non-continuous integrality is refused by both, the LP
// untouched.
TEST_CASE("LpIfaceLoadHighsLpInto", "[lp_iface]") {
  const HighsLp lp = ifaceAvgasLp();
  std::unique_ptr<BeersTestLp> native = makeTestLp(true);
  BeersTestLp foreign;
  REQUIRE(native->loadLp(lp) == LpReturn::kOk);
  REQUIRE(foreign.loadModel(toModel(lp)) == LpReturn::kOk);
  LpModel a, b;
  REQUIRE(BeersObjectLp::fromHighsLp(native->highs().getLp(), a) == LpReturn::kOk);
  REQUIRE(BeersObjectLp::fromHighsLp(foreign.highs().getLp(), b) == LpReturn::kOk);
  REQUIRE(a.num_col == b.num_col);
  REQUIRE(a.num_row == b.num_row);
  REQUIRE(a.col_cost == b.col_cost);
  REQUIRE(a.col_lower == b.col_lower);
  REQUIRE(a.col_upper == b.col_upper);
  REQUIRE(a.row_lower == b.row_lower);
  REQUIRE(a.row_upper == b.row_upper);
  REQUIRE(a.a_start == b.a_start);
  REQUIRE(a.a_index == b.a_index);
  REQUIRE(a.a_value == b.a_value);
  LpSolveResult ra, rb;
  REQUIRE(native->solve(LpSolveRequest(), ra) == LpReturn::kOk);
  REQUIRE(foreign.solve(LpSolveRequest(), rb) == LpReturn::kOk);
  REQUIRE(ra.status == LpStatus::kOptimal);
  REQUIRE(rb.status == LpStatus::kOptimal);
  REQUIRE(ra.objective == rb.objective);
  REQUIRE(native->colValues() == foreign.colValues());

  HighsLp integer = ifaceTinyLp();
  integer.integrality_ = {HighsVarType::kInteger, HighsVarType::kContinuous};
  REQUIRE(native->loadLp(integer) ==
          LpReturn::kError);
  REQUIRE(foreign.loadLp(std::move(integer)) ==
          LpReturn::kError);
  REQUIRE(native->numCols() == a.num_col);
  REQUIRE(foreign.numCols() == b.num_col);

  // The solver object's path is loadHighsLp: annotation channels are forwarded
  // (the copy keeps the caller's model, the rvalue overload moves it).
  HighsLp annotated = lp;
  annotated.bilevel_.pairs.emplace_back(0, 1);
  std::unique_ptr<BeersTestLp> copied =
      makeTestLp(true);
  REQUIRE(copied->loadLp(annotated) ==
          LpReturn::kOk);
  REQUIRE(annotated.col_cost_.size() == (size_t)lp.num_col_);
  const HighsLp& held = copied->highs().getLp();
  REQUIRE(held.bilevel_.pairs.size() == 1);
  REQUIRE(held.bilevel_.pairs[0].first == 0);
  REQUIRE(held.bilevel_.pairs[0].second == 1);
  std::unique_ptr<BeersTestLp> moved_in =
      makeTestLp(true);
  REQUIRE(moved_in->loadLp(std::move(annotated)) ==
          LpReturn::kOk);
  REQUIRE(annotated.col_cost_.empty());
  REQUIRE(annotated.bilevel_.pairs.empty());
  const HighsLp& held2 = moved_in->highs().getLp();
  REQUIRE(held2.bilevel_.pairs.size() == 1);
  REQUIRE(held2.col_cost_ == lp.col_cost_);
}

// The certification repair LP's pattern: a fresh instance
// on the optimizeLp entry with the MIP's profiling target; the primal
// feasibility tolerance, dual simplex, presolve left to the LP and the
// serial thread policy as settings; every solve with the remaining wall time
// and, when capped, a work limit relative to its own start.  The reference
// is a raw Highs with the same options but no thread policy, and a
// tick-clamp callback started only for a capped solve.  On the optimizeLp entry the
// thread policy's two option writes change nothing (the simplex reads
// neither), so the two must agree bitwise: cold, then warm after bound
// edits under a binding cap, then warm again uncapped.
TEST_CASE("LpIfaceRepairPattern", "[lp_iface]") {
  const HighsLp lp = ifaceAdlittle();
  const double primal_tol = 1e-6;

  RawHighs raw(BeersTestEntry::kOptimizeLp);
  raw.setOptionValue("primal_feasibility_tolerance", primal_tol);
  raw.setOptionValue("solver", kSimplexString);
  double stop = kHighsInf;
  {
    Highs* rp = &raw;
    const double* sp = &stop;
    raw.setCallback(
        [rp, sp](int, const std::string&, const HighsCallbackOutput*,
                 HighsCallbackInput* data_in, void*) {
          data_in->user_interrupt = rp->cumulativeSyntheticTick() > *sp;
        },
        nullptr);
  }
  REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
  // One raw solve as the site wrote it: time limit on the instance's clock,
  // the callback started only under a finite cap.
  auto raw_solve = [&](double cap) {
    raw.setOptionValue("time_limit", raw.getRunTime() + 1e3);
    stop = raw.cumulativeSyntheticTick() + cap;
    if (cap < kHighsInf) raw.startCallback(kCallbackSimplexInterrupt);
    const HighsStatus call = raw.optimizeLp();
    if (cap < kHighsInf) raw.stopCallback(kCallbackSimplexInterrupt);
    return call;
  };

  BeersProfiledTestLp backend(BeersTestEntry::kOptimizeLp);
  BeersTestLp& be = backend;
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.primal_feasibility_tolerance = primal_tol;
  settings.method = LpMethod::kDualSimplex;
  settings.threads = LpThreads::kSerial;
  REQUIRE(be.configure(settings) == LpReturn::kOk);
  REQUIRE(be.loadLp(lp) == LpReturn::kOk);
  auto request = [](double cap) {
    LpSolveRequest r;
    r.time_limit = 1e3;
    r.work_limit = cap;
    return r;
  };
  LpSolveResult result;

  // 1. Cold, presolved, uncapped.
  HighsStatus raw_call = raw_solve(kHighsInf);
  LpReturn be_call = be.solve(request(kLpInf), result);
  requireSameSolve(raw, raw_call, be, be_call, result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(backend.highs().getOptions().parallel == kHighsOffString);
  REQUIRE(raw.getOptions().parallel == kHighsChooseString);
  const double cold_ticks = result.work;
  REQUIRE(cold_ticks > 0);

  // 2. All bounds reset (the repair writes every column and row bound);
  // columns above their optimum's half are pulled down to it, so the held
  // basis is primal infeasible.  Warm, under a cap that binds.
  std::vector<double> col_lower = lp.col_lower_, col_upper = lp.col_upper_;
  const std::vector<double> x = raw.getSolution().col_value;
  for (HighsInt j = 0; j < lp.num_col_; j++)
    if (x[j] > 0) col_upper[j] = std::max(col_lower[j], 0.5 * x[j]);
  const HighsInt n = lp.num_col_, m = lp.num_row_;
  REQUIRE(raw.changeColsBounds(0, n - 1, col_lower.data(), col_upper.data()) ==
          HighsStatus::kOk);
  REQUIRE(raw.changeRowsBounds(0, m - 1, lp.row_lower_.data(),
                               lp.row_upper_.data()) == HighsStatus::kOk);
  REQUIRE(be.changeColBoundsRange(0, n - 1, col_lower.data(),
                                  col_upper.data()) == LpReturn::kOk);
  REQUIRE(be.changeRowBoundsRange(0, m - 1, lp.row_lower_.data(),
                                  lp.row_upper_.data()) == LpReturn::kOk);
  REQUIRE(be.basisValid());
  const double cap = 1e-3 * cold_ticks;
  raw_call = raw_solve(cap);
  REQUIRE(raw.getModelStatus() == HighsModelStatus::kInterrupt);
  be_call = be.solve(request(cap), result);
  requireSameSolve(raw, raw_call, be, be_call, result, true);

  // 3. Warm again, uncapped.
  raw_call = raw_solve(kHighsInf);
  be_call = be.solve(request(kLpInf), result);
  requireSameSolve(raw, raw_call, be, be_call, result);
  REQUIRE(result.status != LpStatus::kWorkLimit);
}

// The SD extended-formulation LP's pattern: a fresh
// instance with presolve on and the serial thread policy, a loaded base
// model, zero-cost free columns appended without nonzeros, rows appended one
// at a time over old and new columns, one cold solve, row duals read.
// The reference: a raw default Highs with presolve on, addCols with null
// index arrays, addRow per row and rawSerialRun.  Bitwise equal.
TEST_CASE("LpIfaceExtendedFormulationPattern", "[lp_iface]") {
  const HighsLp lp = ifaceAvgasLp();
  const HighsInt n0 = lp.num_col_;
  const HighsInt nz = 3;
  // z_k <= x_k (k < nz) and sum_k z_k >= 1
  struct Row {
    double lo, up;
    std::vector<HighsInt> index;
    std::vector<double> value;
  };
  std::vector<Row> rows;
  for (HighsInt k = 0; k < nz; k++)
    rows.push_back(Row{-kHighsInf, 0.0, {k, n0 + k}, {-1.0, 1.0}});
  rows.push_back(Row{1.0, kHighsInf, {n0, n0 + 1, n0 + 2}, {1.0, 1.0, 1.0}});
  const std::vector<double> zeros(nz, 0.0);
  const std::vector<double> lbs(nz, -kHighsInf), ubs(nz, kHighsInf);

  RawHighs raw;
  raw.setOptionValue("presolve", kHighsOnString);
  REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
  REQUIRE(raw.addCols(nz, zeros.data(), lbs.data(), ubs.data(), 0, nullptr,
                      nullptr, nullptr) == HighsStatus::kOk);
  for (const Row& r : rows)
    REQUIRE(raw.addRow(r.lo, r.up, (HighsInt)r.index.size(), r.index.data(),
                       r.value.data()) == HighsStatus::kOk);
  const HighsStatus raw_call = rawSerialRun(raw);

  std::unique_ptr<BeersTestLp> be = makeTestLp(true);
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.presolve = LpToggle::kOn;
  settings.threads = LpThreads::kSerial;
  REQUIRE(be->configure(settings) == LpReturn::kOk);
  REQUIRE(be->loadLp(lp) == LpReturn::kOk);
  const std::vector<LpIndex> starts(nz, 0);
  REQUIRE(be->addCols(nz, zeros.data(), lbs.data(), ubs.data(), 0,
                      starts.data(), nullptr, nullptr) == LpReturn::kOk);
  const LpIndex row_start = 0;
  for (const Row& r : rows)
    REQUIRE(be->addRows(1, &r.lo, &r.up, (LpIndex)r.index.size(), &row_start,
                        r.index.data(), r.value.data()) == LpReturn::kOk);
  REQUIRE(be->numCols() == n0 + nz);
  REQUIRE(be->numRows() == lp.num_row_ + (HighsInt)rows.size());
  LpSolveResult result;
  const LpReturn be_call = be->solve(LpSolveRequest(), result);
  requireSameSolve(raw, raw_call, *be, be_call, result);
  REQUIRE(result.status == LpStatus::kOptimal);
  REQUIRE(be->rowDuals().size() == (size_t)be->numRows());
}

// The dual-vertex search's hand pivot on its dual polyhedron
// LP (beers/core/dual_vertex_search.cpp).  The walk reads the basis
// statuses and the basic header, takes tableau columns for its own ratio
// test, installs the pivoted basis it builds (an alien basis: a fresh
// HighsBasis) and re-solves.  The interface sequence must be bitwise
// the raw one: same solves, same header, same tableau columns in the same
// order (the ratio test breaks near-ties in that order), same pivots.
TEST_CASE("LpIfaceDualVertexPattern", "[lp_iface]") {
  ensureScheduler();
  size_t unsorted_columns = 0;
  // The engine's sparse columns come from a dense scan, so their indices
  // are always in position order (bilevel_simplex_solver = beers-lp)
  bool builtin_order = true;
  for (const char* name : {"adlittle", "25fv47"}) {
    INFO("fixture " << name);
    const HighsLp lp = ifaceMpsLp(name);
    const HighsInt num_col = lp.num_col_, num_row = lp.num_row_;

    // The reference: the auxiliary LP's preamble (presolve off) plus the walk's scale strategy.
    RawHighs raw;
    raw.setOptionValue("presolve", kHighsOffString);
    raw.setOptionValue("simplex_scale_strategy", HighsInt{0});
    REQUIRE(raw.passModel(lp) == HighsStatus::kOk);

    // After: the factory instance.
    std::unique_ptr<BeersTestLp> be = makeTestLp(true);
    LpSettings settings;
    settings.output = LpToggle::kOff;
    settings.presolve = LpToggle::kOff;
    settings.threads = LpThreads::kSerial;
    REQUIRE(be->configure(settings) == LpReturn::kOk);
    BeersTestLp* hb = be.get();
    REQUIRE(hb != nullptr);
    REQUIRE(hb->setHighsOptionValue("simplex_scale_strategy", HighsInt{0}) ==
            HighsStatus::kOk);
    REQUIRE(be->loadLp(lp) == LpReturn::kOk);
    builtin_order = raw.getOptions().bilevel_simplex_solver == "highs";

    // The start: costs replaced through the set form, then solved.
    std::vector<double> cost(lp.col_cost_);
    std::vector<HighsInt> idx(num_col);
    for (HighsInt j = 0; j < num_col; j++) {
      idx[j] = j;
      cost[j] = std::fabs(cost[j]) + 0.25 * (j % 3);
    }
    REQUIRE(raw.changeColsCost(num_col, idx.data(), cost.data()) ==
            HighsStatus::kOk);
    REQUIRE(be->changeColCosts(num_col, idx.data(), cost.data()) ==
            LpReturn::kOk);
    LpSolveResult result;
    HighsStatus raw_call = rawSerialRun(raw);
    LpReturn be_call = be->solve(LpSolveRequest(), result);
    requireSameSolve(raw, raw_call, *be, be_call, result);
    REQUIRE(result.status == LpStatus::kOptimal);

    std::vector<double> w_raw(num_row), w_raw_again(num_row);
    std::vector<HighsInt> w_raw_index(num_row);
    LpSparseVector w;
    int pivots = 0;
    for (int move = 0; move < 6; move++) {
      // State, as read_dual_state reads it.
      const HighsBasis raw_basis = raw.getBasis();
      REQUIRE(raw_basis.valid);
      REQUIRE(be->basisValid());
      std::vector<HighsInt> raw_basic(num_row);
      REQUIRE(raw.getBasicVariables(raw_basic.data()) == HighsStatus::kOk);
      const LpIndex* header = be->basicHeader();
      REQUIRE(header != nullptr);
      std::vector<HighsInt> basic(num_row);
      for (HighsInt p = 0; p < num_row; p++) {
        basic[p] = header[p] < num_col ? header[p]
                                       : -(1 + header[p] - num_col);
        REQUIRE(basic[p] == raw_basic[p]);
      }
      std::vector<LpBasisStatus> cstat(num_col);
      std::vector<LpBasisStatus> rstat(num_row);
      for (HighsInt j = 0; j < num_col; j++) {
        cstat[j] = be->colBasisStatus(j);
        REQUIRE(static_cast<int>(cstat[j]) ==
                static_cast<int>(raw_basis.col_status[j]));
      }
      for (HighsInt i = 0; i < num_row; i++)
        rstat[i] = be->rowBasisStatus(i);
      const std::vector<double>& lam = be->colValues();
      REQUIRE(lam == raw.getSolution().col_value);

      // Every nonbasic column's tableau column, raw (indexed) and through
      // the interface; the first one with a finite ratio is the move.
      HighsInt enter = -1, leave_pos = -1;
      bool leave_up = false;
      for (HighsInt j = 0; j < num_col; j++) {
        if (cstat[j] == LpBasisStatus::kBasic) continue;
        HighsInt nnz = -1;
        REQUIRE(raw.getReducedColumn(j, w_raw.data(), &nnz,
                                     w_raw_index.data()) == HighsStatus::kOk);
        REQUIRE(be->tableauColumn(j, w) == LpReturn::kOk);
        REQUIRE(w.count == nnz);
        bool sorted = true;
        for (HighsInt k = 0; k < nnz; k++) {
          REQUIRE(w.index[k] == w_raw_index[k]);
          if (k > 0 && w_raw_index[k] < w_raw_index[k - 1]) sorted = false;
        }
        REQUIRE(w.array == w_raw);
        if (!sorted) unsorted_columns++;
        if (enter >= 0) continue;
        // The walk's ratio test (towards the column's other bound).
        const double dir = cstat[j] == LpBasisStatus::kUpper ? -1.0 : 1.0;
        double tbest = kHighsInf, lw = 0.0;
        HighsInt lpos = -1;
        bool lup = false;
        for (HighsInt k = 0; k < nnz; k++) {
          const HighsInt i = w_raw_index[k];
          const double wi = dir * w_raw[i];
          if (std::fabs(wi) < 1e-9) continue;
          const HighsInt v = basic[i];
          if (v < 0) continue;
          double ratio;
          bool to_up = false;
          if (wi > 0) {
            if (!std::isfinite(lp.col_lower_[v])) continue;
            ratio = (lam[v] - lp.col_lower_[v]) / wi;
          } else {
            if (!std::isfinite(lp.col_upper_[v])) continue;
            ratio = (lp.col_upper_[v] - lam[v]) / (-wi);
            to_up = true;
          }
          ratio = std::max(0.0, ratio);
          if (ratio < tbest - 1e-12 ||
              (ratio <= tbest + 1e-12 && lpos >= 0 && std::fabs(wi) > lw)) {
            tbest = ratio;
            lpos = i;
            lup = to_up;
            lw = std::fabs(wi);
          }
        }
        if (lpos >= 0) {
          enter = j;
          leave_pos = lpos;
          leave_up = lup;
        }
      }
      if (enter < 0) break;

      // The pivoted basis: a fresh (alien) HighsBasis for the raw solver,
      // an inexact LpBasis for the interface.
      HighsBasis b;
      b.valid = true;
      b.col_status = raw_basis.col_status;
      b.row_status = raw_basis.row_status;
      LpBasis lb;
      lb.valid = true;
      lb.exact = false;
      lb.col_status = cstat;
      lb.row_status = rstat;
      b.col_status[enter] = HighsBasisStatus::kBasic;
      lb.col_status[enter] = LpBasisStatus::kBasic;
      const HighsInt v = basic[leave_pos];
      b.col_status[v] =
          leave_up ? HighsBasisStatus::kUpper : HighsBasisStatus::kLower;
      lb.col_status[v] = leave_up ? LpBasisStatus::kUpper : LpBasisStatus::kLower;
      const HighsStatus raw_set = raw.setBasis(b);
      REQUIRE(be->setBasis(lb) == R(raw_set));
      raw_call = rawSerialRun(raw);
      be_call = be->solve(LpSolveRequest(), result);
      requireSameSolve(raw, raw_call, *be, be_call, result);
      if (result.status != LpStatus::kOptimal) break;
      pivots++;
    }
    REQUIRE(pivots > 0);
  }
  // The order is exercised: some column's nonzeros are not in position
  // order (the HiGHS simplex's FTRAN order).
  if (builtin_order) REQUIRE(unsorted_columns > 0);
}

// The primal start (kLpCapabilityPrimalStart), greedy's
// opt-in follower warm start.  On the solver object it is exactly
// Highs::setSolution with the column values: a cold solve from the point is
// bitwise the raw recipe, for a point off the optimum and at it, with presolve
// off (the warm start's case) and on.  A wrong size or null pointer is refused
// with the instance untouched.
TEST_CASE("LpIfacePrimalStart", "[lp_iface]") {
  ensureScheduler();
  for (const char* name : {"adlittle", "avgas"}) {
    INFO("fixture " << name);
    const HighsLp lp =
        std::string(name) == "avgas" ? ifaceAvgasLp() : ifaceMpsLp(name);
    // The optimum, for a start at it and a perturbed one.
    std::vector<double> opt;
    {
      RawHighs h;
      REQUIRE(h.passModel(lp) == HighsStatus::kOk);
      REQUIRE(h.run() == HighsStatus::kOk);
      opt = h.getSolution().col_value;
    }
    for (int variant = 0; variant < 4; variant++) {
      const bool at_opt = variant < 2;
      const bool presolve = variant % 2 == 1;
      INFO("at_opt " << at_opt << " presolve " << presolve);
      std::vector<double> point(opt);
      if (!at_opt)
        for (size_t j = 0; j < point.size(); j++)
          point[j] = 0.5 * point[j] + 0.25 * (j % 3);
      RawHighs raw;
      if (!presolve) raw.setOptionValue("presolve", kHighsOffString);
      REQUIRE(raw.passModel(lp) == HighsStatus::kOk);
      HighsSolution start;
      start.col_value = point;
      const HighsStatus raw_set = raw.setSolution(start);
      const HighsStatus raw_call = raw.run();

      BeersTestLp be;
      LpSettings settings;
      if (!presolve) settings.presolve = LpToggle::kOff;
      REQUIRE(be.configure(settings) == LpReturn::kOk);
      REQUIRE(be.loadLp(lp) == LpReturn::kOk);
      REQUIRE(be.setPrimalStart(be.numCols(), point.data()) == R(raw_set));
      LpSolveResult result;
      const LpReturn be_call = be.solve(LpSolveRequest(), result);
      requireSameSolve(raw, raw_call, be, be_call, result);
      REQUIRE(result.status == LpStatus::kOptimal);
    }
    // Refusals leave the instance untouched: its next solve is a warm 0.
    BeersTestLp be;
    REQUIRE(be.loadLp(lp) == LpReturn::kOk);
    LpSolveResult result;
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(be.setPrimalStart(be.numCols() - 1, opt.data()) ==
            LpReturn::kError);
    REQUIRE(be.setPrimalStart(be.numCols(), nullptr) == LpReturn::kError);
    REQUIRE(be.solve(LpSolveRequest(), result) == LpReturn::kOk);
    REQUIRE(result.simplex_iterations == 0);
  }
}

// Conformance (any available LP): a primal start never changes the
// result, only the path -- from the optimum or a perturbed point the solve
// reaches the same optimal objective; without the capability the call is a
// kWarning no-op.
TEST_CASE("LpIfaceConformancePrimalStart", "[lp_iface]") {
  ensureScheduler();
  const BeersLpSource kinds[] = {BeersLpSource::kDefault};
  for (BeersLpSource kind : kinds) {
    INFO("backend " << beersLpSourceName(kind));
    const LpModel model = toModel(ifaceAdlittle());
    std::unique_ptr<BeersTestLp> ref = makeTestLp(true);
    REQUIRE(ref->loadModel(model) == LpReturn::kOk);
    LpSolveResult ref_result;
    REQUIRE(ref->solve(LpSolveRequest(), ref_result) == LpReturn::kOk);
    REQUIRE(ref_result.status == LpStatus::kOptimal);
    const std::vector<double> opt = ref->colValues();
    for (int perturb = 0; perturb < 2; perturb++) {
      std::vector<double> point(opt);
      if (perturb)
        for (size_t j = 0; j < point.size(); j++) point[j] *= 0.5;
      std::unique_ptr<BeersTestLp> be = makeTestLp(true);
      REQUIRE(be->loadModel(model) == LpReturn::kOk);
      const LpReturn set = be->setPrimalStart(be->numCols(), point.data());
      REQUIRE(set != LpReturn::kError);
      LpSolveResult result;
      REQUIRE(be->solve(LpSolveRequest(), result) == LpReturn::kOk);
      REQUIRE(result.status == LpStatus::kOptimal);
      REQUIRE(std::fabs(result.objective - ref_result.objective) <=
              1e-9 * std::max(1.0, std::fabs(ref_result.objective)));
    }
  }
}
