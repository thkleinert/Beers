// pin-lp-bench: tree-LP replay benchmark of the pinlp DualSimplex against a
// resident native solver on a recorded .pinwl workload (milestone M2).
//
//   pin-lp-bench --extract-options FILE.pinwl [-o FILE.pinopt]
//       Replays the node-LP trace named in the .pinwl header natively and
//       writes the per-record options sidecar (objective cutoff, tolerances,
//       full option values; see pin_record_options.h).
//   pin-lp-bench FILE.pinwl [--records N] [--reps R] [--cpu C] [--arms AB]
//                [--unit-restore-weights] [--verbose] [--per-record FILE]
//       Both arms replay the identical record sequence on one pinned CPU,
//       alternating per repetition (A,B / B,A / ...); medians over R reps.
//       A: resident native solver driven like the trace replay (bounds-only
//          edits, setBasis on reinstalls, options from the sidecar, node
//          resolve entry when the record says so); timed region = bound
//          edits + basis install + solve (option passing excluded).
//       B: pinlp resident engine (pin_replay.h): timed region = everything
//          (checkpoint activation / cold restore, edits, solve, checkpoint
//          copies).
//   Reported per record kind: calls, wall, iterations, zero-pivot calls,
//   us/call, us/iteration, status/objective agreement (B vs A and B vs the
//   dump), Unreliable returns by reason, B path histogram.
//
// The comparison arm links HiGHS; pinlp itself (highs/lp_iface/pin) does not.
#include "lp_iface/pin/PinTimers.h"
#include <sched.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "Highs.h"
#include "pin_record_options.h"
#include "pin_replay.h"
#include "pin_workload.h"
#include "util/HighsNodeLpTrace.h"

namespace {

using Clock = std::chrono::steady_clock;

// ---- option extraction -------------------------------------------------------

pinopt::OptionValue valueOf(const OptionRecord* rec) {
  pinopt::OptionValue v;
  v.name = rec->name;
  switch (rec->type) {
    case HighsOptionType::kBool:
      v.type = 0;
      v.i = *static_cast<const OptionRecordBool*>(rec)->value ? 1 : 0;
      break;
    case HighsOptionType::kInt:
      v.type = 1;
      v.i = *static_cast<const OptionRecordInt*>(rec)->value;
      break;
    case HighsOptionType::kDouble:
      v.type = 2;
      v.d = *static_cast<const OptionRecordDouble*>(rec)->value;
      break;
    case HighsOptionType::kString:
      v.type = 3;
      v.s = *static_cast<const OptionRecordString*>(rec)->value;
      break;
  }
  return v;
}

void applyValue(HighsOptions& opts, const pinopt::OptionValue& v) {
  for (OptionRecord* rec : opts.records) {
    if (rec->name != v.name) continue;
    switch (rec->type) {
      case HighsOptionType::kBool: *static_cast<OptionRecordBool*>(rec)->value = v.i != 0; break;
      case HighsOptionType::kInt: *static_cast<OptionRecordInt*>(rec)->value = HighsInt(v.i); break;
      case HighsOptionType::kDouble: *static_cast<OptionRecordDouble*>(rec)->value = v.d; break;
      case HighsOptionType::kString: *static_cast<OptionRecordString*>(rec)->value = v.s; break;
    }
    return;
  }
}

class OptionDumper : public HighsNodeLpReplayObserver {
 public:
  OptionDumper(const std::string& out, const std::string& source) : w_(out, source) {}
  void beforeSolve(const HighsNodeLpReplayRecord& r, Highs& solver) override {
    const HighsOptions& o = solver.getOptions();
    pinopt::RecordOptions ro;
    ro.serial = int64_t(r.serial);
    ro.objective_bound = o.objective_bound;
    ro.primal_tol = o.primal_feasibility_tolerance;
    ro.dual_tol = o.dual_feasibility_tolerance;
    ro.iteration_limit = o.simplex_iteration_limit;
    ro.randvec_latched_off = solver.frozenRandvecLatchedOff() ? 1 : 0;
    std::vector<pinopt::OptionValue> cur;
    for (const OptionRecord* rec : o.records) cur.push_back(valueOf(rec));
    for (size_t k = 0; k < cur.size(); ++k)
      if (prev_.size() != cur.size() || !(prev_[k] == cur[k])) ro.changed.push_back(cur[k]);
    prev_ = cur;
    w_.write(ro);
    ++count;
  }
  void finish() { w_.finish(); }
  uint64_t count = 0;

 private:
  pinopt::Writer w_;
  std::vector<pinopt::OptionValue> prev_;
};

int extractOptions(const std::string& pinwl, std::string out) {
  if (out.empty()) out = pinreplay::optionsPathFor(pinwl);
  std::string trace;
  {
    pinwl::Reader rd(pinwl);
    trace = rd.source();
  }
  OptionDumper dumper(out, trace);
  HighsNodeLpReplayResult result;
  std::ostringstream report;
  const bool ok = replayNodeLpTrace(trace, result, report, false, false, false,
                                    /*ignore_time_limit=*/true, false, false, false, &dumper);
  dumper.finish();
  std::cout << "extract-options trace=" << trace << " records=" << dumper.count
            << " replay_ok=" << ok << " mismatches=" << result.mismatches << " out=" << out << '\n';
  return dumper.count ? 0 : 1;
}

// ---- carried DSE weights of the captured reinstalls --------------------------
// The live tree re-installs the HighsBasis it took with getBasis() after the
// source node's solve, DSE weights included, and the live matrix generation
// accepts them.  The .pinwl keeps statuses only, so the native arm re-solves
// every restore with freshly computed weights (m BTRANs) -- the dominant part
// of the replay's native per-iteration inflation on rndgraph.  The sidecar
// .pinwts holds the traced weights of every non-epoch reinstall:
//   "PINWTS01", per record i64 serial, i32 dse_num_col, u32 n, f64 x n; i64 -1.
struct CarriedWeights {
  int numCol = -1;
  std::vector<double> w;
};
std::unordered_map<int64_t, CarriedWeights> g_weights;

std::string weightsPathFor(const std::string& pinwl) {
  std::string p = pinwl;
  const size_t dot = p.rfind(".pinwl");
  if (dot != std::string::npos) p.resize(dot);
  return p + ".pinwts";
}

class WeightsDumper : public HighsNodeLpReplayObserver {
 public:
  explicit WeightsDumper(const std::string& out) { f_ = std::fopen(out.c_str(), "wb"); if (f_) std::fwrite("PINWTS01", 1, 8, f_); }
  ~WeightsDumper() { if (f_) std::fclose(f_); }
  bool good() const { return f_ != nullptr; }
  void beforeSolve(const HighsNodeLpReplayRecord& r, Highs&) override {
    if (!f_ || r.epoch || !r.reinstalled_basis || !r.reinstalled_basis->valid ||
        r.reinstalled_basis->scattered_dual_edge_weight.empty())
      return;
    const int64_t serial = int64_t(r.serial);
    const int32_t nc = int32_t(r.reinstalled_basis->dse_num_col);
    const uint32_t n = uint32_t(r.reinstalled_basis->scattered_dual_edge_weight.size());
    std::fwrite(&serial, 8, 1, f_);
    std::fwrite(&nc, 4, 1, f_);
    std::fwrite(&n, 4, 1, f_);
    std::fwrite(r.reinstalled_basis->scattered_dual_edge_weight.data(), 8, n, f_);
    ++count;
  }
  void finish() { if (f_) { const int64_t t = -1; std::fwrite(&t, 8, 1, f_); } }
  uint64_t count = 0;

 private:
  FILE* f_ = nullptr;
};

int extractWeights(const std::string& pinwl, std::string out) {
  if (out.empty()) out = weightsPathFor(pinwl);
  std::string trace;
  {
    pinwl::Reader rd(pinwl);
    trace = rd.source();
  }
  WeightsDumper dumper(out);
  if (!dumper.good()) return 1;
  HighsNodeLpReplayResult result;
  std::ostringstream report;
  const bool ok = replayNodeLpTrace(trace, result, report, false, false, false,
                                    /*ignore_time_limit=*/true, false, false, false, &dumper);
  dumper.finish();
  std::cout << "extract-weights trace=" << trace << " records_with_weights=" << dumper.count
            << " replay_ok=" << ok << " out=" << out << '\n';
  return 0;
}

void loadWeights(const std::string& pinwl) {
  g_weights.clear();
  FILE* f = std::fopen(weightsPathFor(pinwl).c_str(), "rb");
  if (!f) return;
  char magic[8];
  if (std::fread(magic, 1, 8, f) == 8 && std::memcmp(magic, "PINWTS01", 8) == 0) {
    for (;;) {
      int64_t serial;
      if (std::fread(&serial, 8, 1, f) != 1 || serial < 0) break;
      CarriedWeights cw;
      uint32_t n = 0;
      if (std::fread(&cw.numCol, 4, 1, f) != 1 || std::fread(&n, 4, 1, f) != 1) break;
      cw.w.resize(n);
      if (std::fread(cw.w.data(), 8, n, f) != n) break;
      g_weights[serial] = std::move(cw);
    }
  }
  std::fclose(f);
}

// ---- benchmark ---------------------------------------------------------------

struct KindStats {
  int64_t calls = 0, iterations = 0, zeroPivot = 0;
  double wall = 0;
};

struct ArmRun {
  KindStats kind[4];
  std::vector<int> status;      // per record (native numbering for A, PinStatus for B)
  std::vector<double> objective;
  std::vector<int64_t> iterations;
  std::vector<double> wall;
  // B only.
  std::vector<int> reason;
  std::vector<int> path;
  std::vector<uint8_t> zero;
  std::vector<std::string> detail;  // per-record counter deltas (B, --per-record)
  pinlp::Counters counters;
  pinlp::BasisFactor::CompactStats compact;
  pinlp::BasisFactor::RefactorProfile refactorProfile;
  pinlp::BasisFactor::EtaProfile etaProfile;
  pinlp::BasisFactor::FtStats ftStats;
  pinlp::MinorWorkspace::BuildProfile minorProfile;
  int64_t cpSaved = 0, cpHits = 0, cpMisses = 0;
  int64_t diffIncremental = 0, diffFull = 0;
  // Deterministic work over the tree records (kinds 0-2): A the native
  // synthetic ticks, B the factor's solve work by class group (0: column,
  // tau, row = the per-iteration solves; 1: flip, other) and refactors.
  double ticks = 0;
  // A: native refactorizations (num_invert deltas), all records / tree.
  int64_t refactors = 0, treeRefactors = 0;
  // A: native ticks / iterations of the epoch-start records (the root-like
  // native solves the M4 charge took its per-iteration rate from).
  double epochTicks = 0;
  int64_t epochIterations = 0;
  pinlp::BasisFactor::SolveWork work[2];
  pinlp::BasisFactor::SolveWork byClass[pinlp::kSolveClassCount];
  int64_t builds = 0, fill = 0;
};

void addWork(pinlp::BasisFactor::SolveWork& to, const pinlp::BasisFactor::SolveWork& a,
             const pinlp::BasisFactor::SolveWork& b, double sign) {
  to.calls += int64_t(sign) * (a.calls - b.calls);
  to.result += int64_t(sign) * (a.result - b.result);
  to.pivots += int64_t(sign) * (a.pivots - b.pivots);
  to.etas += int64_t(sign) * (a.etas - b.etas);
  to.lines += sign * (a.lines - b.lines);
  to.etaEntries += sign * (a.etaEntries - b.etaEntries);
}

HighsLp toHighsLp(const pinwl::Model& m) {
  HighsLp lp;
  lp.num_col_ = HighsInt(m.num_col);
  lp.num_row_ = HighsInt(m.num_row);
  lp.sense_ = m.sense == -1 ? ObjSense::kMaximize : ObjSense::kMinimize;
  lp.offset_ = m.offset;
  lp.col_cost_ = m.col_cost;
  lp.col_lower_ = m.col_lower;
  lp.col_upper_ = m.col_upper;
  lp.row_lower_ = m.row_lower;
  lp.row_upper_ = m.row_upper;
  lp.a_matrix_.format_ = MatrixFormat::kColwise;
  lp.a_matrix_.num_col_ = lp.num_col_;
  lp.a_matrix_.num_row_ = lp.num_row_;
  lp.a_matrix_.start_.assign(m.start.begin(), m.start.end());
  lp.a_matrix_.index_.assign(m.index.begin(), m.index.end());
  lp.a_matrix_.value_ = m.value;
  return lp;
}

HighsBasis toHighsBasis(const std::vector<uint8_t>& col, const std::vector<uint8_t>& row) {
  HighsBasis b;
  b.valid = true;
  b.alien = false;
  b.col_status.resize(col.size());
  b.row_status.resize(row.size());
  for (size_t j = 0; j < col.size(); ++j) b.col_status[j] = HighsBasisStatus(col[j]);
  for (size_t i = 0; i < row.size(); ++i) b.row_status[i] = HighsBasisStatus(row[i]);
  return b;
}

void runNative(const pinreplay::Workload& w, ArmRun& run, int fixOverride = -1) {
  const size_t nr = w.records.size();
  run = ArmRun();
  run.status.resize(nr);
  run.objective.resize(nr);
  run.iterations.resize(nr);
  run.wall.resize(nr);
  Highs h;
  h.setOptionValue("output_flag", false);
  h.setOptionValue("threads", 1);
  h.setOptionValue("parallel", "off");
  h.initializeMultiThreading();
  // As the trace replay: a single-threaded profiling sink is installed.
  HighsProfiling profiling;
  h.initializeSingleThreadedProfiling(&profiling);
  HighsOptions opts;
  std::vector<HighsInt> idx;
  std::vector<double> lo, up;
  // Live fidelity of the native arm (the trace replay and the old bench ran
  // every epoch as clearModel + passModel, which the live solver does not do):
  //  - reset epochs (trace reason 4: the live solver only called
  //    Highs::clearSolver on an unchanged LP) are replayed as
  //    bound refresh + clearSolver when the matrix and costs equal the
  //    previous epoch's (HiGHS bumps its matrix generation only on matrix
  //    changes, so basis-carried DSE weights stay valid across them);
  //  - the live tree re-installs the HighsBasis object it took with
  //    getBasis() after the source node's solve, which carries the DSE
  //    weights; the .pinwl has statuses only, so a reinstall with a
  //    reinstall_source gets that record's post-solve HighsBasis.
  // PIN_BENCH_NATIVE_FIX bits: 1 reset epochs via clearSolver, 2 stored
  // post-solve bases on reinstall 4 traced DSE weights
  // from the .pinwts sidecar.  Default 1: bit 1 keeps iterations and removes
  // the per-epoch model reload cost; bits 2 and 4 are opt-in (the live matrix
  // generation's acceptance of carried weights is not recorded in the trace, and
  // on air05 accepting them doubles the restore iterations).  0 = old behaviour.
  const char* fixEnv = std::getenv("PIN_BENCH_NATIVE_FIX");
  const int fix = fixOverride >= 0 ? fixOverride : (fixEnv ? std::atoi(fixEnv) : 1);
  const bool resetLive = (fix & 1) != 0, dseCarry = (fix & 2) != 0;
  std::unordered_map<int64_t, HighsBasis> stored;
  int prevModel = -1, lastGen = -9, curGen = -9;
  const bool traceWeights = (fix & 4) != 0 && !g_weights.empty();
  double dbgSolve = 0, dbgPre = 0;
  int64_t dbgIt = 0;
  for (size_t k = 0; k < nr; ++k) {
    const pinwl::Record& rec = w.records[k];
    const bool trace = std::getenv("PIN_BENCH_TRACE") != nullptr;
    if (trace) std::fprintf(stderr, "A rec %zu epoch=%d reinst=%d\n", k, int(rec.epoch_start), int(rec.reinstalled));
    if (rec.epoch_start) {
      const int mi = w.modelOf[k];
      const pinwl::Model& cur = w.models[size_t(mi)];
      bool resetOnly = false;
      if (resetLive && prevModel >= 0) {
        const pinwl::Model& pm = w.models[size_t(prevModel)];
        resetOnly = pm.num_col == cur.num_col && pm.num_row == cur.num_row && pm.sense == cur.sense &&
                    pm.offset == cur.offset && pm.col_cost == cur.col_cost && pm.start == cur.start &&
                    pm.index == cur.index && pm.value == cur.value;
      }
      if (resetOnly) {
        std::vector<HighsInt> all(size_t(std::max(cur.num_col, cur.num_row)));
        for (size_t i = 0; i < all.size(); ++i) all[i] = HighsInt(i);
        h.changeColsBounds(HighsInt(cur.num_col), all.data(), cur.col_lower.data(), cur.col_upper.data());
        h.changeRowsBounds(HighsInt(cur.num_row), all.data(), cur.row_lower.data(), cur.row_upper.data());
        h.clearSolver();
      } else {
        h.clearModel();
        h.passModel(toHighsLp(cur));
        stored.clear();
        curGen = -9;
      }
      prevModel = mi;
    }
    const auto t0 = Clock::now();
    if (!rec.epoch_start) {
      for (int pass = 0; pass < 2; ++pass) {
        const auto& ed = pass == 0 ? rec.col_edits : rec.row_edits;
        if (ed.empty()) continue;
        idx.clear();
        lo.clear();
        up.clear();
        for (const auto& e : ed) {
          idx.push_back(e.index);
          lo.push_back(e.lower);
          up.push_back(e.upper);
        }
        if (pass == 0)
          h.changeColsBounds(HighsInt(idx.size()), idx.data(), lo.data(), up.data());
        else
          h.changeRowsBounds(HighsInt(idx.size()), idx.data(), lo.data(), up.data());
      }
    }
    if (rec.reinstalled) {
      const auto st = dseCarry && rec.reinstall_source >= 0 ? stored.find(rec.reinstall_source) : stored.end();
      const auto cw = traceWeights && !rec.epoch_start && curGen >= 0 ? g_weights.find(rec.serial) : g_weights.end();
      if (cw != g_weights.end() && rec.reinstall_valid) {
        HighsBasis hb = toHighsBasis(rec.reinstall_col, rec.reinstall_row);
        hb.scattered_dual_edge_weight = cw->second.w;
        hb.dse_generation = curGen;
        hb.dse_num_col = cw->second.numCol;
        h.setBasis(hb, "pin-lp-bench");
      } else if (st != stored.end())
        h.setBasis(st->second, "pin-lp-bench");
      else if (rec.reinstall_valid)
        h.setBasis(toHighsBasis(rec.reinstall_col, rec.reinstall_row), "pin-lp-bench");
      else
        h.setBasis();
    }
    const auto t1 = Clock::now();
    if (w.haveOptions) {
      const bool optChanged = k == 0 || !w.options[k].changed.empty();
      for (const auto& v : w.options[k].changed) applyValue(opts, v);
      // As the trace replay's getOptions: no output files, log options set.
      opts.output_flag = false;
      opts.log_file.clear();
      opts.solution_file.clear();
      opts.write_model_file.clear();
      opts.write_basis_file.clear();
      opts.write_solution_to_file = false;
      opts.time_limit = kHighsInf;
      opts.setLogOptions();
      if (optChanged || !std::getenv("PIN_BENCH_PASSOPT_ONCHANGE")) h.passOptions(opts);
      if (w.options[k].randvec_latched_off) h.disableFrozenRandvec();
    }
    const auto t2 = Clock::now();
    if (trace) std::fprintf(stderr, "  solve fast=%d\n", int(rec.fast));
    const double tick0 = h.cumulativeSyntheticTick();
    const int64_t inv0 = h.getSimplexStats().valid ? h.getSimplexStats().num_invert : 0;
    const HighsStatus call = rec.fast ? h.optimizeLpNodeResolve() : h.optimizeLp();
    const auto t3 = Clock::now();
    {
      const int64_t inv = (h.getSimplexStats().valid ? h.getSimplexStats().num_invert : 0) - inv0;
      if (inv > 0) {
        run.refactors += inv;
        if ((rec.kind & 3) <= 2) run.treeRefactors += inv;
      }
    }
    if ((rec.kind & 3) <= 2) run.ticks += h.cumulativeSyntheticTick() - tick0;
    if (rec.epoch_start) {
      run.epochTicks += h.cumulativeSyntheticTick() - tick0;
      run.epochIterations += std::max<int64_t>(0, h.getInfo().simplex_iteration_count);
    }
    (void)call;
    const double wall = std::chrono::duration<double>((t1 - t0) + (t3 - t2)).count();
    const int64_t it = h.getInfo().simplex_iteration_count;
    lastGen = h.getBasis().dse_generation;
    if (lastGen >= 0) curGen = lastGen;
    if (dseCarry && w.referenced.count(rec.serial)) stored[rec.serial] = h.getBasis();
    run.status[k] = int(h.getModelStatus());
    run.objective[k] = h.getInfo().objective_function_value;
    run.iterations[k] = it;
    run.wall[k] = wall;
    KindStats& ks = run.kind[rec.kind & 3];
    if ((rec.kind & 3) <= 2) {
      dbgSolve += std::chrono::duration<double>(t3 - t2).count();
      dbgPre += std::chrono::duration<double>(t1 - t0).count();
      dbgIt += std::max<int64_t>(0, it);
    }
    ++ks.calls;
    ks.iterations += std::max<int64_t>(0, it);
    ks.zeroPivot += it == 0;
    ks.wall += wall;
  }
  if (std::getenv("PIN_BENCH_SPLIT"))
    std::fprintf(stderr, "A tree split: solve %.1f ms pre(edits+setBasis) %.1f ms its %lld -> solve %.2f us/it pre %.2f us/it\n",
                 dbgSolve * 1e3, dbgPre * 1e3, (long long)dbgIt, dbgSolve * 1e6 / std::max<int64_t>(1, dbgIt),
                 dbgPre * 1e6 / std::max<int64_t>(1, dbgIt));
}

void runOurs(const pinreplay::Workload& w, ArmRun& run, bool exactRestoreWeights) {
  const size_t nr = w.records.size();
  run = ArmRun();
  run.status.resize(nr);
  run.objective.resize(nr);
  run.iterations.resize(nr);
  run.wall.resize(nr);
  run.reason.resize(nr);
  run.path.resize(nr);
  run.zero.resize(nr);
  pinreplay::Replayer rp(w);
  rp.exactWeightsOnRestore = exactRestoreWeights;
  if (std::getenv("PIN_BENCH_NO_DRIFT_HALVING")) rp.engine().driftHalving = false;
  if (const char* e = std::getenv("PIN_BENCH_DRIFT_THRESHOLD")) rp.engine().driftThreshold = std::atof(e);
  if (const char* e = std::getenv("PIN_BENCH_VERIFY_FRACTION")) rp.engine().verifyFullFraction = std::atof(e);
  if (const char* e = std::getenv("PIN_BENCH_VERIFY_PERIOD")) rp.engine().verifyFullPeriod = std::atoi(e);
  if (std::getenv("PIN_BENCH_FULL_VERIFY")) rp.engine().incrementalVerify = false;
  if (const char* e = std::getenv("PIN_BENCH_SEED_MODE")) rp.engine().seedMode = std::atoi(e);
  if (std::getenv("PIN_BENCH_NO_EXCHANGE")) rp.engine().exchangeRestore = false;
  if (const char* e = std::getenv("PIN_BENCH_WEIGHT_UPDATE")) rp.engine().weightUpdate = std::atoi(e);
  if (std::getenv("PIN_BENCH_NO_CARRY")) rp.engine().carryWeights = false;
  if (const char* e = std::getenv("PIN_BENCH_EXACT_SEED_ROWS")) rp.engine().exactSeedRows = std::atoi(e);
  if (std::getenv("PIN_BENCH_LAZY_ENTRY")) rp.engine().lazyEntryPerturb = true;
  if (const char* e = std::getenv("PIN_BENCH_WORK_TRIGGER")) rp.engine().tolerances().workTrigger = std::atof(e);
  if (const char* e = std::getenv("PIN_BENCH_PERTURB")) {
    rp.engine().perturbScale = std::atof(e);
    rp.engine().perturbTies = rp.engine().perturbScale > 0;
  }
  if (std::getenv("PIN_BENCH_PERTURB_AGAIN")) rp.engine().perturbAgain = true;
  if (const char* e = std::getenv("PIN_BENCH_PERTURB_AFTER")) rp.engine().perturbAfterDegenerate = std::atoi(e);
  if (std::getenv("PIN_BENCH_FULL_SHIFT_REMOVAL")) rp.engine().incrementalShiftRemoval = false;
  run.detail.resize(nr);
  for (size_t k = 0; k < nr; ++k) {
    const pinwl::Record& rec = w.records[k];
    const pinlp::Counters c0 = rp.engine().counters();
    pinlp::BasisFactor::SolveWork w0[pinlp::kSolveClassCount];
    for (int c = 0; c < pinlp::kSolveClassCount; ++c)
      w0[c] = rp.engine().factor().solveWork(pinlp::SolveClass(c));
    const int64_t b0 = rp.engine().factor().refactorBuilds();
    const int64_t f0 = rp.engine().factor().refactorFill();
    const auto t0 = Clock::now();
    const pinreplay::Outcome o = rp.step(k);
    // The wall ends here: the per-record detail below is bench bookkeeping
    // (it was inside the timed span until M4d, about 1 us per call).
    const double wall = std::chrono::duration<double>(Clock::now() - t0).count();
    if (const char* e = std::getenv("PIN_BENCH_DEBUG_SERIAL")) {
      if (std::atoll(e) == (long long)rec.serial) {
        std::fprintf(stderr, "serial %lld status %d obj %.12g path %d it %lld\n", (long long)rec.serial,
                     int(o.result.status), o.result.objective, o.path, (long long)o.result.iterations);
        rp.engine().debugGap(stderr);
      }
    }
    if ((rec.kind & 3) <= 2) {
      for (int c = 0; c < pinlp::kSolveClassCount; ++c) {
        const pinlp::SolveClass cls = pinlp::SolveClass(c);
        const int g = cls == pinlp::SolveClass::kColumn || cls == pinlp::SolveClass::kTau ||
                              cls == pinlp::SolveClass::kRow ? 0 : 1;
        addWork(run.work[g], rp.engine().factor().solveWork(cls), w0[c], 1.0);
        addWork(run.byClass[c], rp.engine().factor().solveWork(cls), w0[c], 1.0);
      }
      run.builds += rp.engine().factor().refactorBuilds() - b0;
      run.fill += rp.engine().factor().refactorFill() - f0;
    }
    {
      const pinlp::Counters& c1 = rp.engine().counters();
      char buf[320];
      std::snprintf(buf, sizeof buf, "cc=%lld ncl=%lld cbl=%lld pIt=%lld shInst=%lld shRatio=%lld shEdit=%lld side=%lld bfrt=%lld rf=%lld pc=%lld polish=%lld obj=%.17g",
                    (long long)(c1.cutoffChecks - c0.cutoffChecks), (long long)(c1.cutoffNoClaim - c0.cutoffNoClaim),
                    (long long)(c1.cutoffBelow - c0.cutoffBelow),
                    (long long)(c1.primalIterations - c0.primalIterations),
                    (long long)(c1.shiftsInstall - c0.shiftsInstall),
                    (long long)(c1.shiftsRatio - c0.shiftsRatio),
                    (long long)(c1.shiftsEdit - c0.shiftsEdit),
                    (long long)(c1.sideFlipsAtStart - c0.sideFlipsAtStart),
                    (long long)(c1.boundFlips - c0.boundFlips), (long long)(c1.refactors - c0.refactors),
                    (long long)(c1.primalCleanups - c0.primalCleanups),
                    (long long)(c1.polishRounds - c0.polishRounds), o.result.objective);
      run.detail[k] = buf;
    }
    run.status[k] = int(o.result.status);
    run.reason[k] = int(o.result.reason);
    run.objective[k] = o.result.objective;
    run.iterations[k] = o.result.iterations;
    run.path[k] = o.path;
    run.zero[k] = o.result.zeroPivot;
    run.wall[k] = wall;
    KindStats& ks = run.kind[rec.kind & 3];
    ++ks.calls;
    ks.iterations += o.result.iterations;
    ks.zeroPivot += o.result.iterations == 0;
    ks.wall += wall;
  }
  run.counters = rp.engine().counters();
  run.compact = rp.engine().factor().compactStats();
  run.refactorProfile = rp.engine().factor().refactorProfile();
  run.etaProfile = rp.engine().factor().etaProfile();
  run.ftStats = rp.engine().factor().ftStats();
  run.minorProfile = rp.engine().factor().minorProfile();
  if (std::getenv("PIN_BENCH_PATHS")) {
    // Triangle-solve paths per solve class (0 column, 1 tau, 2 flip, 3 row,
    // 4 other) and pass (FTRAN: 0 L, 1 U; BTRAN: 2 U^T, 3 L^T).
    for (int cls = 0; cls < 5; ++cls)
      for (int pass = 0; pass < 4; ++pass) {
        const pinlp::PathState& ps = rp.engine().factor().pathState(pinlp::SolveClass(cls), pass);
        if (ps.hyperSolves + ps.denseSolves == 0) continue;
        std::fprintf(stderr, "paths class %d pass %d: hyper %llu dense %llu dfsAborts %llu\n", cls, pass,
                     (unsigned long long)ps.hyperSolves, (unsigned long long)ps.denseSolves,
                     (unsigned long long)ps.dfsAborts);
      }
  }
  run.cpSaved = rp.checkpointsSaved();
  run.cpHits = rp.checkpointHits();
  run.cpMisses = rp.checkpointMisses();
  run.diffIncremental = rp.restoreDiffsIncremental();
  run.diffFull = rp.restoreDiffsFull();
}

double median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  return v.empty() ? 0.0 : v[v.size() / 2];
}

int pinStatusToNative(int s) {
  switch (pinlp::PinStatus(s)) {
    case pinlp::PinStatus::kOptimal: return 7;
    case pinlp::PinStatus::kInfeasible: return 8;
    case pinlp::PinStatus::kCutoff: return 11;
    case pinlp::PinStatus::kIterationLimit: return 14;
    case pinlp::PinStatus::kTimeLimit: return 13;
    default: return 15;
  }
}

}  // namespace

int main(int argc, char** argv) {
  // Kernel cycle counters on for the reports (R4: off by default in the
  // solver); HBS_PIN_TIMERS=0 measures without them.
  {
    const char* e = std::getenv("HBS_PIN_TIMERS");
    pinlp::setPinTimers(e == nullptr || std::atoi(e) != 0);
  }
  std::string file, out, perRecord;
  bool extractW = false, extract = false, verbose = false, exactRestore = true;
  int64_t maxRecords = 0;
  int reps = 3, cpu = -1;
  std::string arms = "AB";
  for (int a = 1; a < argc; ++a) {
    const std::string s = argv[a];
    if (s == "--extract-options") extract = true;
    else if (s == "--extract-weights") extractW = true;
    else if (s == "-o" && a + 1 < argc) out = argv[++a];
    else if (s == "--records" && a + 1 < argc) maxRecords = std::atoll(argv[++a]);
    else if (s == "--reps" && a + 1 < argc) reps = std::atoi(argv[++a]);
    else if (s == "--cpu" && a + 1 < argc) cpu = std::atoi(argv[++a]);
    else if (s == "--arms" && a + 1 < argc) arms = argv[++a];
    else if (s == "--unit-restore-weights") exactRestore = false;
    else if (s == "--verbose") verbose = true;
    else if (s == "--per-record" && a + 1 < argc) perRecord = argv[++a];
    else if (!s.empty() && s[0] != '-') file = s;
    else {
      std::cerr << "unknown argument " << s << '\n';
      return 2;
    }
  }
  if (file.empty()) {
    std::cerr << "usage: pin-lp-bench [--extract-options] FILE.pinwl [options]\n";
    return 2;
  }
  if (extract) return extractOptions(file, out);
  if (extractW) return extractWeights(file, out);
  // Pin to one CPU (the first of the current mask unless --cpu).
  {
    cpu_set_t set;
    CPU_ZERO(&set);
    if (cpu < 0 && sched_getaffinity(0, sizeof set, &set) == 0) {
      for (int c = 0; c < CPU_SETSIZE; ++c)
        if (CPU_ISSET(c, &set)) {
          cpu = c;
          break;
        }
    }
    CPU_ZERO(&set);
    CPU_SET(cpu < 0 ? 0 : cpu, &set);
    sched_setaffinity(0, sizeof set, &set);
  }
  pinreplay::Workload w;
  pinreplay::loadWorkload(file, maxRecords, w);
  loadWeights(file);
  std::cout << "workload=" << file << " records=" << w.records.size()
            << " models=" << w.models.size() << " options=" << w.haveOptions << " cpu=" << cpu
            << " reps=" << reps << '\n';
  const bool doA = arms.find('A') != std::string::npos;
  const bool doB = arms.find('B') != std::string::npos;
  const bool doC = arms.find('C') != std::string::npos;  // native with the live-fidelity fixes (PIN_BENCH_C_FIX, default 1); A is then the old behaviour (0)
  const int cFix = std::getenv("PIN_BENCH_C_FIX") ? std::atoi(std::getenv("PIN_BENCH_C_FIX")) : 1;
  std::vector<ArmRun> A(static_cast<size_t>(reps)), B(static_cast<size_t>(reps)), C(static_cast<size_t>(reps));
  for (int r = 0; r < reps; ++r) {
    // Arms rotate per repetition so every arm sees each position.
    for (int s = 0; s < 3; ++s) {
      const int arm = (s + r) % 3;
      if (arm == 0 && doA) runNative(w, A[size_t(r)], doC ? 0 : -1);
      if (arm == 1 && doB) runOurs(w, B[size_t(r)], exactRestore);
      if (arm == 2 && doC) runNative(w, C[size_t(r)], cFix);
    }
  }
  const size_t nr = w.records.size();
  // Agreement (rep 0): B vs A, B vs dump.
  struct Agree {
    int64_t required = 0, agree = 0, prune = 0, disagree = 0, unreliable = 0, notRequired = 0;
  };
  Agree vsA[4], vsDump[4];
  std::map<int, int64_t> reasons;
  int64_t paths[4][pinreplay::kPathCount] = {};
  int64_t flagged = 0;
  std::vector<double> cl, cu, rl, ru;
  int64_t refereed = 0;
  for (size_t k = 0; k < nr && doB; ++k) {
    const pinwl::Record& rec = w.records[k];
    const int kind = rec.kind & 3;
    if (rec.epoch_start) {
      const pinwl::Model& m = w.models[size_t(w.modelOf[k])];
      cl = m.col_lower;
      cu = m.col_upper;
      rl = m.row_lower;
      ru = m.row_upper;
    }
    for (const auto& e : rec.col_edits) {
      cl[size_t(e.index)] = e.lower;
      cu[size_t(e.index)] = e.upper;
    }
    for (const auto& e : rec.row_edits) {
      rl[size_t(e.index)] = e.lower;
      ru[size_t(e.index)] = e.upper;
    }
    pinlp::PinResult r;
    r.status = pinlp::PinStatus(B[0].status[k]);
    r.reason = pinlp::PinDecline(B[0].reason[k]);
    r.objective = B[0].objective[k];
    paths[kind][B[0].path[k]]++;
    if (r.status == pinlp::PinStatus::kUnreliable) reasons[int(r.reason)]++;
    auto tally = [&](Agree& ag, int nativeStatus, double nativeObj) {
      bool prune = false;
      const int a = pinreplay::agreement(r, nativeStatus, nativeObj, w.cutoff[k], &prune);
      const bool req = nativeStatus == 7 || nativeStatus == 8 || nativeStatus == 11;
      if (!req) {
        ++ag.notRequired;
        return;
      }
      ++ag.required;
      if (r.status == pinlp::PinStatus::kUnreliable) ++ag.unreliable;
      else if (a == pinreplay::kAgree) {
        ++ag.agree;
        ag.prune += prune;
      } else if (a == pinreplay::kDisagree) {
        // Referee: fresh native solve of the same LP (the resident native
        // answer is warm and only tolerance-exact).
        HighsLp lp = toHighsLp(w.models[size_t(w.modelOf[k])]);
        lp.col_lower_ = cl;
        lp.col_upper_ = cu;
        lp.row_lower_ = rl;
        lp.row_upper_ = ru;
        Highs h;
        h.setOptionValue("output_flag", false);
        h.setOptionValue("presolve", "off");
        h.setOptionValue("solver", "simplex");
        h.setOptionValue("threads", 1);
        h.passModel(lp);
        h.run();
        if (pinreplay::agreement(r, int(h.getModelStatus()), h.getInfo().objective_function_value,
                                 w.cutoff[k], nullptr) == pinreplay::kAgree) {
          ++ag.agree;
          ++refereed;
          return;
        }
        ++ag.disagree;
        if (verbose)
          std::cout << std::setprecision(15) << "disagree serial=" << rec.serial << " kind=" << pinwl::kindName(kind)
                    << " ours=" << pinlp::pinStatusName(r.status) << " " << r.objective
                    << " native=" << nativeStatus << " " << nativeObj << " cutoff=" << w.cutoff[k]
                    << " path=" << pinreplay::pathName(B[0].path[k]) << '\n';
      } else {
        ++ag.unreliable;
      }
    };
    if (doA) tally(vsA[kind], A[0].status[k], A[0].objective[k]);
    if (!rec.captured_disagrees) tally(vsDump[kind], rec.model_status, rec.objective);
    else ++flagged;
  }
  // Per-record rows (rep 0): serial kind path statusA statusB itA itB usA usB.
  if (!perRecord.empty()) {
    FILE* f = std::fopen(perRecord.c_str(), "w");
    if (f) {
      std::fprintf(f, "serial kind path stA stB itA itB usA usB\n");
      for (size_t k = 0; k < nr; ++k) {
        const pinwl::Record& rec = w.records[k];
        std::fprintf(f, "%lld %d %d %d %d %lld %lld %.1f %.1f %s\n", (long long)rec.serial, rec.kind & 3,
                     doB ? B[0].path[k] : -1, doA ? A[0].status[k] : -1, doB ? B[0].status[k] : -1,
                     doA ? (long long)A[0].iterations[k] : -1LL, doB ? (long long)B[0].iterations[k] : -1LL,
                     doA ? 1e6 * A[0].wall[k] : -1.0, doB ? 1e6 * B[0].wall[k] : -1.0, doB ? B[0].detail[k].c_str() : "");
      }
      std::fclose(f);
    }
  }
  // Timing table (medians over reps).
  std::printf("\n%-20s %7s | %10s %10s %8s %8s | %10s %10s %8s %8s | %7s\n", "kind", "calls",
              "A_wall_ms", "A_iter", "A_us/c", "A_us/it", "B_wall_ms", "B_iter", "B_us/c",
              "B_us/it", "B/A");
  double treeA = 0, treeB = 0;
  for (int kind = 0; kind < 4; ++kind) {
    std::vector<double> wa, wb;
    for (int r = 0; r < reps; ++r) {
      if (doA) wa.push_back(A[size_t(r)].kind[kind].wall);
      if (doB) wb.push_back(B[size_t(r)].kind[kind].wall);
    }
    const double ma = median(wa), mb = median(wb);
    const KindStats ka = doA ? A[0].kind[kind] : KindStats();
    const KindStats kb = doB ? B[0].kind[kind] : KindStats();
    const int64_t calls = doA ? ka.calls : kb.calls;
    if (!calls) continue;
    if (kind <= 2) {
      treeA += ma;
      treeB += mb;
    }
    std::printf("%-20s %7lld | %10.2f %10lld %8.1f %8.2f | %10.2f %10lld %8.1f %8.2f | %7.3f\n",
                pinwl::kindName(kind), (long long)calls, ma * 1e3, (long long)ka.iterations,
                ka.calls ? ma * 1e6 / ka.calls : 0.0,
                ka.iterations ? ma * 1e6 / ka.iterations : 0.0, mb * 1e3,
                (long long)kb.iterations, kb.calls ? mb * 1e6 / kb.calls : 0.0,
                kb.iterations ? mb * 1e6 / kb.iterations : 0.0, ma > 0 ? mb / ma : 0.0);
  }
  if (doC) {
    double cw = 0;
    int64_t cit = 0, ait = 0;
    std::vector<double> tw[3];
    for (int r = 0; r < reps; ++r) {
      double wc = 0;
      for (int kind = 0; kind < 3; ++kind) wc += C[size_t(r)].kind[kind].wall;
      tw[0].push_back(wc);
    }
    cw = median(tw[0]);
    for (int kind = 0; kind < 3; ++kind) {
      cit += C[0].kind[kind].iterations;
      if (doA) ait += A[0].kind[kind].iterations;
    }
    std::printf("TREE_C_ms=%.2f C_iter=%lld A_iter=%lld C_us/it=%.2f A_us/it=%.2f B/C=%.3f\n", cw * 1e3,
                (long long)cit, (long long)ait, cit ? cw * 1e6 / double(cit) : 0.0,
                ait ? treeA * 1e6 / double(ait) : 0.0, cw > 0 ? treeB / cw : 0.0);
  }
  std::printf("tree(warm+restore+anchor) A_ms=%.2f B_ms=%.2f ratio=%.3f\n", treeA * 1e3,
              treeB * 1e3, treeA > 0 ? treeB / treeA : 0.0);
  std::printf("tree refactors: A=%lld B=%lld (A all records %lld)\n",
              doA ? (long long)A[0].treeRefactors : -1LL, doB ? (long long)B[0].builds : -1LL,
              doA ? (long long)A[0].refactors : -1LL);
  {
    // Deterministic work of the tree records (first repetition).
    int64_t itA = 0, itB = 0;
    for (int kind = 0; kind <= 2; ++kind) {
      if (doA) itA += A[0].kind[kind].iterations;
      if (doB) itB += B[0].kind[kind].iterations;
    }
    int64_t callsB = 0;
    for (int kind = 0; kind <= 2; ++kind)
      if (doB) callsB += B[0].kind[kind].calls;
    std::printf("work A_ticks=%.6g A_it=%lld A_epoch_ticks=%.6g A_epoch_it=%lld B_it=%lld B_calls=%lld",
                doA ? A[0].ticks : 0.0, (long long)itA, doA ? A[0].epochTicks : 0.0,
                doA ? (long long)A[0].epochIterations : 0LL, (long long)itB, (long long)callsB);
    if (doB) {
      const ArmRun& b = B[0];
      for (int g = 0; g < 2; ++g)
        std::printf(" g%d_calls=%lld g%d_result=%lld g%d_pivots=%lld g%d_lines=%.6g g%d_etas=%lld "
                    "g%d_etaE=%.6g",
                    g, (long long)b.work[g].calls, g, (long long)b.work[g].result, g,
                    (long long)b.work[g].pivots, g, b.work[g].lines, g, (long long)b.work[g].etas,
                    g, b.work[g].etaEntries);
      for (int c = 0; c < pinlp::kSolveClassCount; ++c) {
        const pinlp::BasisFactor::SolveWork& w = b.byClass[c];
        std::printf(" c%d_calls=%lld c%d_result=%lld c%d_pivots=%lld c%d_lines=%.6g c%d_etas=%lld c%d_etaE=%.6g",
                    c, (long long)w.calls, c, (long long)w.result, c, (long long)w.pivots, c, w.lines, c,
                    (long long)w.etas, c, w.etaEntries);
      }
      std::printf(" builds=%lld fill=%lld B_units=%.6g", (long long)b.builds, (long long)b.fill,
                  pinlp::BasisFactor::workUnits(b.byClass[0]) + pinlp::BasisFactor::workUnits(b.byClass[1]) +
                      pinlp::BasisFactor::workUnits(b.byClass[3]));
    }
    std::printf("\n");
  }
  std::printf("zero-pivot calls: ");
  for (int kind = 0; kind < 4; ++kind)
    if ((doA ? A[0].kind[kind].calls : B[0].kind[kind].calls))
      std::printf("%s A=%lld B=%lld  ", pinwl::kindName(kind),
                  (long long)(doA ? A[0].kind[kind].zeroPivot : 0),
                  (long long)(doB ? B[0].kind[kind].zeroPivot : 0));
  std::printf("\n");
  if (doB) {
    for (int kind = 0; kind < 4; ++kind) {
      if (!B[0].kind[kind].calls) continue;
      std::printf("agree %-18s vsA: req=%lld agree=%lld (prune-eq %lld) disagree=%lld unreliable=%lld"
                  " | vsDump: req=%lld agree=%lld (prune-eq %lld) disagree=%lld unreliable=%lld\n",
                  pinwl::kindName(kind), (long long)vsA[kind].required, (long long)vsA[kind].agree,
                  (long long)vsA[kind].prune, (long long)vsA[kind].disagree,
                  (long long)vsA[kind].unreliable, (long long)vsDump[kind].required,
                  (long long)vsDump[kind].agree, (long long)vsDump[kind].prune,
                  (long long)vsDump[kind].disagree, (long long)vsDump[kind].unreliable);
      std::printf("paths %-18s", pinwl::kindName(kind));
      for (int p = 0; p < pinreplay::kPathCount; ++p)
        std::printf(" %s=%lld", pinreplay::pathName(p), (long long)paths[kind][p]);
      std::printf("\n");
    }
    {
      double pw[pinreplay::kPathCount] = {};
      int64_t pc[pinreplay::kPathCount] = {}, pi[pinreplay::kPathCount] = {};
      for (size_t k = 0; k < nr; ++k) {
        pw[B[0].path[k]] += B[0].wall[k];
        pc[B[0].path[k]]++;
        pi[B[0].path[k]] += B[0].iterations[k];
      }
      std::printf("B by path (rep 0):");
      for (int p = 0; p < pinreplay::kPathCount; ++p)
        if (pc[p])
          std::printf(" %s calls=%lld us/call=%.1f it/call=%.1f", pinreplay::pathName(p),
                      (long long)pc[p], pw[p] * 1e6 / double(pc[p]), double(pi[p]) / double(pc[p]));
      std::printf("\n");
    }
    double tscGhz = 1;
    {
      // TSC calibration.
      auto t0 = Clock::now();
      unsigned lo, hi;
      __asm__ __volatile__("rdtsc" : "=a"(lo), "=d"(hi));
      const uint64_t c0 = (uint64_t(hi) << 32) | lo;
      while (std::chrono::duration<double>(Clock::now() - t0).count() < 0.05) {
      }
      __asm__ __volatile__("rdtsc" : "=a"(lo), "=d"(hi));
      const double ghz = double(((uint64_t(hi) << 32) | lo) - c0) / 0.05 / 1e9;
      tscGhz = ghz;
      const char* names[] = {"refactor", "chuzr", "btran", "price", "ratio", "ftran", "tau", "verify", "eta", "wseed"};
      double total = 0;
      for (size_t k = 0; k < nr; ++k) total += B[0].wall[k];
      std::printf("B kernels (rep 0, ms; total B wall %.1f ms):", total * 1e3);
      for (int k = 0; k < 10; ++k)
        std::printf(" %s=%.1f", names[k], double(B[0].counters.cycles[k]) / ghz / 1e6);
      std::printf(" (verify full %.1f)\n", double(B[0].counters.fullVerifyCycles) / ghz / 1e6);
      const char* xnames[] = {"removeShifts", "perturbEntry", "primalCleanup", "fixDualInf", "finish",
                              "activate", "checkpoint", "warmEntry", "coldEntry", "wrongSignCleanup",
                              "cutoff", "farkas", "flipFtran", "updates", "marks", "ties",
                              "rf.factor", "rf.primal", "rf.duals", "rf.rest"};
      std::printf("B other (rep 0, ms):");
      for (int k = 0; k < 20; ++k)
        std::printf(" %s=%.1f", xnames[k], double(B[0].counters.extraCycles[k]) / ghz / 1e6);
      std::printf("\n");
      {
        // M7b per-solve pass anatomy (Counters::passCycles / passCalls).
        const char* pnames[] = {"inst.factor+recompute", "inst.elig", "inst.weights", "inst.dualRepair",
                                "exch.solves", "exch.finish", "cutoff.screen", "perturb.price",
                                "unshift.price", "verify.full", "refactor.d", "spare"};
        const pinlp::Counters& pc = B[0].counters;
        std::printf("B passes (rep 0, ms/calls):");
        for (int k = 0; k < 12; ++k)
          std::printf(" %s=%.1f/%lld", pnames[k], double(pc.passCycles[k]) / ghz / 1e6,
                      (long long)pc.passCalls[k]);
        std::printf("\nB cutoff (rep 0): checks=%lld passes=%lld claims=%lld below=%lld noClaim=%lld "
                    "screens=%lld screenSkips=%lld ms=%.1f freshObjErrors=%lld dualPasses rowwise=%lld columnwise=%lld\n",
                    (long long)pc.cutoffChecks, (long long)pc.cutoffPasses, (long long)pc.cutoffClaims,
                    (long long)pc.cutoffBelow, (long long)pc.cutoffNoClaim, (long long)pc.cutoffScreens,
                    (long long)pc.cutoffScreenSkips, double(pc.extraCycles[10]) / ghz / 1e6,
                    (long long)pc.freshObjErrors, (long long)pc.rowwiseDualPasses,
                    (long long)pc.columnwiseDualPasses);
      }
      {
        const pinlp::Counters& uc = B[0].counters;
        std::printf("B update split (rep 0, ms): dual=%.1f primal+weights=%.1f marks=%.1f gather=%.1f entries=%lld "
                    "ns/entry(primal+marks)=%.2f gathers=%lld\n",
                    double(uc.updateCycles[0]) / ghz / 1e6, double(uc.updateCycles[1]) / ghz / 1e6,
                    double(uc.updateCycles[2]) / ghz / 1e6, double(uc.updateCycles[3]) / ghz / 1e6,
                    (long long)uc.updateEntries,
                    uc.updateEntries ? double(uc.updateCycles[1] + uc.updateCycles[2]) / ghz / double(uc.updateEntries) : 0.0,
                    (long long)uc.positionGathers);
      }
      std::printf("B boxed scan (rep 0): scans=%lld hits=%lld flips=%lld ms=%.2f share=%.4f\n",
                  (long long)B[0].counters.boxedScans, (long long)B[0].counters.boxedScanHits,
                  (long long)B[0].counters.boxedScanFlips, double(B[0].counters.boxedScanCycles) / ghz / 1e6,
                  total > 0 ? double(B[0].counters.boxedScanCycles) / ghz / 1e9 / total : 0.0);

    }
    std::printf("flagged(skipped vs dump)=%lld refereed=%lld unreliable:", (long long)flagged,
                (long long)refereed);
    for (auto& kv : reasons)
      std::printf(" %s=%lld", pinlp::pinDeclineName(pinlp::PinDecline(kv.first)), (long long)kv.second);
    const pinlp::Counters& c = B[0].counters;
    std::printf("\nB counters: solves=%lld cold=%lld warm=%lld zero=%lld iters=%lld refactors=%lld "
                "flips=%lld shifts=%lld shiftRemovals=%lld sideFlips=%lld stalls=%lld "
                "accFail=%lld rejected=%lld cutoffChecks=%lld infChecks=%lld edits=%lld moves=%lld "
                "checkpoints=%lld activations=%lld actRefactors=%lld weightSeeds=%lld maxDrift=%.3g maxDualDrift=%.3g "
                "cp_saved=%lld cp_hits=%lld cp_misses=%lld\n",
                (long long)c.solves, (long long)c.coldSolves, (long long)c.warmSolves,
                (long long)c.zeroPivotSolves, (long long)c.iterations, (long long)c.refactors,
                (long long)c.boundFlips, (long long)c.costShifts, (long long)c.shiftRemovals,
                (long long)c.sideFlipsAtStart, (long long)c.stalls, (long long)c.accuracyFailures,
                (long long)c.rejectedRows, (long long)c.cutoffChecks, (long long)c.infeasibleChecks,
                (long long)c.edits, (long long)c.editMoves, (long long)c.checkpoints,
                (long long)c.activations, (long long)c.activationRefactors,
                (long long)c.weightSeeds, c.maxDrift, c.maxDualDrift, (long long)B[0].cpSaved,
                (long long)B[0].cpHits, (long long)B[0].cpMisses);
    std::printf("B counters2: verifications=%lld verifyFailures=%lld primalCleanups=%lld "
                "perturbations=%lld tiePert=%lld entryPert=%lld coldExchanges=%lld exchangeSwaps=%lld full=%lld (nobase %lld period %lld "
                "work %lld shifted %lld)\n",
                (long long)c.verifications, (long long)c.verifyFailures,
                (long long)c.primalCleanups, (long long)c.perturbations,
                (long long)c.tiePerturbations, (long long)c.entryPerturbations,
                (long long)c.coldExchanges, (long long)c.exchangeSwaps,
                (long long)c.fullVerifications, (long long)c.fullVerifyReasons[0],
                (long long)c.fullVerifyReasons[1], (long long)c.fullVerifyReasons[2],
                (long long)c.fullVerifyReasons[3]);
    std::printf("B r5: costShifts=%lld entryShifts=%lld perturbRepairShifts=%lld shiftsRatio=%lld shiftsInstall=%lld "
                "shiftsEdit=%lld shiftRemovals=%lld priceColumnRegime=%lld priceRowsAscending=%lld\n",
                (long long)c.costShifts, (long long)c.entryShifts, (long long)c.perturbRepairShifts,
                (long long)c.shiftsRatio, (long long)c.shiftsInstall, (long long)c.shiftsEdit,
                (long long)c.shiftRemovals, (long long)c.priceColumnPasses, (long long)c.priceRowsAscending);
    std::printf("B r2: tieLadderSolves=%lld tieLadderIters=%lld freeAborts=%lld freeSkips=%lld adaptive=%lld "
                "tiePinnedSkips=%lld tiePinnedLargeTies=%lld\n",
                (long long)c.tieLadderSolves, (long long)c.tieLadderIterations, (long long)c.perturbFreeAborts,
                (long long)c.perturbFreeSkips, (long long)c.adaptPerturbations, (long long)c.tiePinnedSkips, (long long)c.tiePinnedLargeTies);
    std::printf("B phase1: solves=%lld bounds=%lld released=%lld atBound=%lld shifted=%lld primalIters=%lld shiftsInstall=%lld shiftsEdit=%lld aux runs=%lld iters=%lld leftovers=%lld triggers=%lld shiftSamples=%lld p1Samples=%lld freeBoxRuns=%lld resumes=%lld\n",
                (long long)c.artificialSolves, (long long)c.artificialBounds,
                (long long)c.artificialReleases, (long long)c.artificialAtBound,
                (long long)c.artificialShifts, (long long)c.primalIterations,
                (long long)c.shiftsInstall, (long long)c.shiftsEdit,
                (long long)c.phase1Runs, (long long)c.phase1Iterations,
                (long long)c.phase1Leftovers, (long long)c.phase1Triggers,
                (long long)c.phase1ShiftSamples, (long long)c.phase1Samples, (long long)c.phase1FreeBoxRuns, (long long)c.phase1Resumes);
    std::printf("B polish: rounds=%lld aborts=%lld fresh=%lld/%lld activationDiffs=%lld deltaColumns=%lld deltaRefreshes=%lld\n",
                (long long)c.polishRounds, (long long)c.polishAborts, (long long)c.freshChecks,
                (long long)c.freshRepairs, (long long)c.activationDiffs,
                (long long)c.deltaColumns, (long long)c.deltaRefreshes);
    std::printf("B refactor reasons: none %lld count %lld etaWork %lld rowPool %lld accuracy %lld rejected %lld deferred %lld cost %lld memory %lld growth %lld retry %lld\n",
                (long long)c.refactorReasons[0], (long long)c.refactorReasons[1],
                (long long)c.refactorReasons[2], (long long)c.refactorReasons[3],
                (long long)c.refactorReasons[4], (long long)c.refactorReasons[5],
                (long long)c.refactorReasons[6], (long long)c.refactorReasons[7],
                (long long)c.refactorReasons[8], (long long)c.refactorReasons[9],
                (long long)c.refactorReasons[10]);
    std::printf("B refactor policy: ffc=%lld ffcAlpha=%lld ffcOver1=%lld ffcRefactors=%lld ffcMaxDrift=%.3g "
                "pivotRetries=%lld solveEnd=%lld solveEndRepairs=%lld\n",
                (long long)c.ffcRuns, (long long)c.ffcAlpha, (long long)c.ffcOver1,
                (long long)c.ffcRefactors, c.ffcMaxDrift, (long long)c.pivotRetries,
                (long long)c.solveEndRefactors, (long long)c.solveEndRepairs);
    {
      const pinlp::BasisFactor::CompactStats& cs = B[0].compact;
      if (cs.appends)
        std::printf("B compact etas: appends=%lld eta/append=%.1f pattern/append=%.1f ftran=%lld btran=%lld\n",
                    (long long)cs.appends, double(cs.etaEntries) / double(cs.appends),
                    double(cs.patternEntries) / double(cs.appends), (long long)cs.compactColumns,
                    (long long)cs.compactRows);
      const double ghz = tscGhz;
      if (cs.appends)
        std::printf("B compact expand: v/ftran=%.1f a21/ftran=%.1f out/ftran=%.1f denseOut=%lld\n",
                    cs.compactColumns ? double(cs.vCount) / double(cs.compactColumns) : 0.0,
                    cs.compactColumns ? double(cs.termB) / double(cs.compactColumns) : 0.0,
                    cs.compactColumns ? double(cs.exp[0]) / double(cs.compactColumns) : 0.0, (long long)cs.outDense);
      if (cs.appends)
        std::printf("B compact cycles (ms): minorF=%.1f etaF=%.1f expand=%.1f gatherB=%.1f etaB=%.1f minorB=%.1f append=%.1f vDense=%lld\n",
                    cs.cycles[0] / ghz / 1e6, cs.cycles[1] / ghz / 1e6, cs.cycles[2] / ghz / 1e6,
                    cs.cycles[3] / ghz / 1e6, cs.cycles[4] / ghz / 1e6, cs.cycles[5] / ghz / 1e6,
                    cs.cycles[6] / ghz / 1e6, (long long)cs.vDense);
    }
    {
      // M4e profiles: refactor parts, minor build phases, drift.
      const double ghz = tscGhz;
      const pinlp::BasisFactor::RefactorProfile& rp = B[0].refactorProfile;
      const pinlp::MinorWorkspace::BuildProfile& mp = B[0].minorProfile;
      const double nb = mp.builds ? double(mp.builds) : 1.0;
      std::printf("B refactor profile: calls=%lld us/call=%.2f (classify %.2f minor %.2f maps %.2f rest %.2f)\n",
                  (long long)rp.calls,
                  rp.calls ? double(rp.cycles[0] + rp.cycles[1] + rp.cycles[2] + rp.cycles[3]) / ghz / 1e3 / double(rp.calls) : 0.0,
                  rp.calls ? double(rp.cycles[0]) / ghz / 1e3 / double(rp.calls) : 0.0,
                  rp.calls ? double(rp.cycles[1]) / ghz / 1e3 / double(rp.calls) : 0.0,
                  rp.calls ? double(rp.cycles[2]) / ghz / 1e3 / double(rp.calls) : 0.0,
                  rp.calls ? double(rp.cycles[3]) / ghz / 1e3 / double(rp.calls) : 0.0);
      std::printf("B minor build: builds=%lld k=%.1f nnz=%.1f fill=%.1f singletons=%.1f markowitz=%.1f dense=%.1f denseBuilds=%lld denseArea=%.1f us/build: input %.2f phaseA %.2f compact %.2f markowitz %.2f dense %.2f views %.2f\n",
                  (long long)mp.builds, double(mp.dim) / nb, double(mp.inputNnz) / nb,
                  double(mp.fill) / nb, double(mp.singletons) / nb, double(mp.markowitz) / nb,
                  double(mp.densePivots) / nb, (long long)mp.denseBuilds,
                  mp.denseBuilds ? double(mp.denseArea) / double(mp.denseBuilds) : 0.0,
                  double(mp.cycles[0]) / ghz / 1e3 / nb, double(mp.cycles[1]) / ghz / 1e3 / nb,
                  double(mp.cycles[2]) / ghz / 1e3 / nb, double(mp.cycles[3]) / ghz / 1e3 / nb,
                  double(mp.cycles[4]) / ghz / 1e3 / nb, double(mp.cycles[5]) / ghz / 1e3 / nb);
      std::printf("B minor schur: updates/build=%.1f\n", double(mp.schurUpdates) / nb);
      std::printf("B cost parts/refactor: schur=%.1f markowitz=%.2f singletons=%.2f dense=%.2f input=%.1f rows=%.1f "
                  "recompute=%.1f buildR=%.1f | tsc GHz %.4f\n",
                  rp.parts[0] / double(std::max<int64_t>(1, rp.calls)), rp.parts[1] / double(std::max<int64_t>(1, rp.calls)),
                  rp.parts[2] / double(std::max<int64_t>(1, rp.calls)), rp.parts[3] / double(std::max<int64_t>(1, rp.calls)),
                  rp.parts[4] / double(std::max<int64_t>(1, rp.calls)), rp.parts[5] / double(std::max<int64_t>(1, rp.calls)),
                  rp.parts[6] / double(std::max<int64_t>(1, rp.calls)), rp.parts[7] / double(std::max<int64_t>(1, rp.calls)), ghz);
      {
        const pinlp::BasisFactor::EtaProfile& ep = B[0].etaProfile;
        const pinlp::Counters& cc = B[0].counters;
        std::printf("B eta profile: calls=%lld work=%lld cycles=%llu cycles/entry=%.3f | recompute cycles x=%llu d=%llu "
                    "fullVerify cycles=%llu passes=%lld\n",
                    (long long)ep.calls, (long long)ep.work, (unsigned long long)ep.cycles,
                    ep.work ? double(ep.cycles) / double(ep.work) : 0.0,
                    (unsigned long long)cc.extraCycles[17], (unsigned long long)cc.extraCycles[18],
                    (unsigned long long)cc.fullVerifyCycles, (long long)cc.fullVerifications);
        {
          const double gh = 1e6 * tscGhz;
          std::printf("B minor cycles (ms, B0 passes of full-mode solves): L=%.1f U=%.1f expand+eta=%.1f UT=%.1f LT=%.1f\n",
                      ep.minorCycles[0] / gh, ep.minorCycles[1] / gh, ep.minorCycles[2] / gh, ep.minorCycles[3] / gh,
                      ep.minorCycles[4] / gh);
        }
        if (ep.columnSolves || ep.appends)
          std::printf("B eta anatomy: columnFtrans=%lld spikeL/ftran=%.1f xS/ftran=%.1f appends=%lld "
                      "stored/fullAppend=%.1f alphaNnz/append=%.1f\n",
                      (long long)ep.columnSolves, ep.columnSolves ? double(ep.spikeL) / double(ep.columnSolves) : 0.0,
                      ep.columnSolves ? double(ep.spikeU) / double(ep.columnSolves) : 0.0, (long long)ep.appends,
                      ep.appends > B[0].compact.appends ? double(ep.appended) / double(ep.appends - B[0].compact.appends) : 0.0,
                      ep.appends ? double(ep.alphaNnz) / double(ep.appends) : 0.0);
      }
      {
        const pinlp::BasisFactor::FtStats& fs = B[0].ftStats;
        if (fs.updates || fs.epochs) {
          const double u = fs.updates ? double(fs.updates) : 1.0;
          const double gh = 1e6 * tscGhz;
          std::printf("B ft: epochs=%lld ftEpochs=%lld updates=%lld spike/upd=%.1f rho/upd=%.1f links/upd=%.1f "
                      "dead/upd=%.1f ftStored/upd=%.1f pfiStored/upd=%.1f alphaNnz/upd=%.1f ratio=%.1f "
                      "kinds(SS,LbS,SL,LbL)=%lld/%lld/%lld/%lld rejAcc=%lld rejSmall=%lld shadowStops=%lld "
                      "maxRelErr=%.2e spikeSaved=%lld spikeRecomputed=%lld ms(update,ftranU,btranU,spike)=%.1f/%.1f/%.1f/%.1f\n",
                      (long long)fs.epochs, (long long)fs.ftEpochs, (long long)fs.updates, fs.spike / u, fs.rho / u,
                      fs.links / u, fs.dead / u, (fs.spike + fs.rho + fs.links) / u, fs.pfiStored / u, fs.alphaNnz / u,
                      double(fs.pfiStored) / std::max(1.0, double(fs.spike + fs.rho + fs.links)),
                      (long long)fs.kinds[0], (long long)fs.kinds[1], (long long)fs.kinds[2], (long long)fs.kinds[3],
                      (long long)fs.rejectAccuracy, (long long)fs.rejectSmall, (long long)fs.shadowStops, fs.maxRelErr,
                      (long long)fs.spikeSaved, (long long)fs.spikeRecomputed, fs.cycles[0] / gh, fs.cycles[1] / gh,
                      fs.cycles[2] / gh, fs.cycles[3] / gh);
          std::printf("B ft auto: decisions pfi=%lld ft=%lld switchOn=%lld switchOff=%lld meanRatio pfi=%.1f ft=%.1f "
                      "meanShare pfi=%.3f ft=%.3f\n",
                      (long long)fs.decisions[0], (long long)fs.decisions[1], (long long)fs.switchOn,
                      (long long)fs.switchOff, fs.decisions[0] ? fs.ratioSum[0] / fs.decisions[0] : 0.0,
                      fs.decisions[1] ? fs.ratioSum[1] / fs.decisions[1] : 0.0,
                      fs.decisions[0] ? fs.shareSum[0] / fs.decisions[0] : 0.0,
                      fs.decisions[1] ? fs.shareSum[1] / fs.decisions[1] : 0.0);
          std::printf("B ft stability: multMax hist(<1e2,<1e4,<1e6,>=1e6)=%lld/%lld/%lld/%lld smallDeltaRatio=%lld\n",
                      (long long)fs.multHist[0], (long long)fs.multHist[1], (long long)fs.multHist[2],
                      (long long)fs.multHist[3], (long long)fs.smallRatio);
          std::printf("B ft cycles (ms): L=%.1f forward=%.1f U=%.1f map=%.1f expand=%.1f | gather=%.1f UT=%.1f "
                      "backLT=%.1f\n", fs.cycles[4] / gh, fs.cycles[5] / gh, fs.cycles[6] / gh, fs.cycles[7] / gh,
                      fs.cycles[8] / gh, fs.cycles[9] / gh, fs.cycles[10] / gh, fs.cycles[11] / gh);
          std::printf("B ft expand (ms): bound=%.1f expand=%.1f minusB=%.1f clear=%.1f pack=%.1f | solves=%lld denseU=%lld "
                      "denseUOut/solve=%.1f out/solve=%.1f uWork/solve=%.1f\n", fs.expand[0] / gh, fs.expand[1] / gh, fs.expand[2] / gh,
                      fs.expand[3] / gh, fs.expand[4] / gh, (long long)fs.solves, (long long)fs.denseU,
                      fs.denseU ? double(fs.denseUOut) / double(fs.denseU) : 0.0,
                      fs.solves ? double(fs.outCount) / double(fs.solves) : 0.0,
                      fs.solves ? double(fs.uWork) / double(fs.solves) : 0.0);
        }
      }
      std::printf("B restore diffs: incremental=%lld full=%lld\n", (long long)B[0].diffIncremental,
                  (long long)B[0].diffFull);
      const pinlp::Counters& dc = B[0].counters;
      std::printf("B drift: measures=%lld hist(<.01,<.1,<1,<10,>=10)=%lld/%lld/%lld/%lld/%lld net=%lld/%lld/%lld/%lld/%lld "
                  "halvings=%lld regrowths=%lld maxNet=%.3g byClass(unshifted,shifted,logical)=%.3g/%.3g/%.3g\n",
                  (long long)dc.driftMeasures, (long long)dc.driftHist[0], (long long)dc.driftHist[1],
                  (long long)dc.driftHist[2], (long long)dc.driftHist[3], (long long)dc.driftHist[4],
                  (long long)dc.driftNetHist[0], (long long)dc.driftNetHist[1],
                  (long long)dc.driftNetHist[2], (long long)dc.driftNetHist[3],
                  (long long)dc.driftNetHist[4], (long long)dc.driftHalvings,
                  (long long)dc.driftRegrowths, dc.maxNetDrift, dc.driftByClass[0],
                  dc.driftByClass[1], dc.driftByClass[2]);
    }
    std::printf("B exchange declines: state %lld size %lld budget %lld pivot %lld rejected %lld\n",
                (long long)c.exchangeDeclines[0], (long long)c.exchangeDeclines[1],
                (long long)c.exchangeDeclines[2], (long long)c.exchangeDeclines[3],
                (long long)c.exchangeDeclines[4]);
  }
  (void)pinStatusToNative;
  return 0;
}
