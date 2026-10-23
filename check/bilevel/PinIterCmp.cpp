// pin-iter-cmp: record-level iteration comparison of the pinlp DualSimplex
// against the resident native solver FROM THE SAME INCOMING BASIS (R1).
//
//   pin-iter-cmp FILE.pinwl [--records N] [--cpu C] [--out FILE.tsv]
//                [--pivots S1,S2,... --pivot-dir DIR] [--weight-check K]
//                [--no-forced-perturb]
//
// The native arm replays the workload as pin-lp-bench's arm A does (bound
// edits, setBasis on reinstalls, per-record options from the sidecar), so
// it holds exactly the recorded incoming basis at every record (checked:
// column "nin" counts records where it did not).  Our arm is led by it: at
// each record
//  - when our live basis equals the recorded incoming basis (same basic
//    set, same side for every nonbasic not edited by the record), a warm
//    solve with the record's edits (path "warm");
//  - on a restore record whose reinstall source is in our checkpoint cache
//    with a basis equal to the incoming one: activation + full bound diff
//    (path "checkpoint", as the replay);
//  - otherwise a forced install of the incoming basis (solveFromBasis with
//    exact weights; exchange path when it applies), with the entry
//    perturbation of a warm solve when the record is a tree warm record
//    (perturbColdSolves is set for that call, unless --no-forced-perturb),
//    as a cold restore otherwise (path "forced-x" exchange / "forced-f"
//    refactor).
// Iterations of both arms therefore start from the same basis and bounds.
// One TSV row per record (see the header line).  --pivots logs our pivot
// sequence (DualSimplex::pivotLog) and the native one (developer log level
// 3 with the runtime-data analysis level, which prints one line per
// iteration) for the listed serials into DIR/<serial>.{ours,native}.
// --weight-check K: every K-th record, before our solve, the DSE weight
// accuracy of our state (all rows) against exact weights.
//
// The comparison arm links HiGHS; pinlp itself (highs/lp_iface/pin) does not.
#include "lp_iface/pin/PinTimers.h"
#include "pin_bench_platform.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <list>
#include <set>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

#include "Highs.h"
#include "pin_record_options.h"
#include "pin_replay.h"
#include "pin_workload.h"

namespace {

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

// Side class of a status byte: 0 basic, 1 lower, 2 upper, 3 other (zero /
// nonbasic, free or fixed).
inline int sideOf(uint8_t st) {
  switch (st) {
    case pinwl::kBasic: return 0;
    case pinwl::kLower: return 1;
    case pinwl::kUpper: return 2;
    default: return 3;
  }
}

// Our basis equals the incoming one: same basic set; same side for every
// nonbasic with distinct finite bounds that this record does not edit.
bool sameBasis(const LpBasis& ours, const std::vector<uint8_t>& col, const std::vector<uint8_t>& row,
               const std::vector<uint8_t>& edited, const std::vector<double>& lo,
               const std::vector<double>& up) {
  const size_t n = col.size();
  if (ours.col_status.size() != n || ours.row_status.size() != row.size()) return false;
  for (size_t v = 0; v < n + row.size(); ++v) {
    const uint8_t a = v < n ? uint8_t(ours.col_status[v]) : uint8_t(ours.row_status[v - n]);
    const uint8_t b = v < n ? col[v] : row[v - n];
    const int sa = sideOf(a), sb = sideOf(b);
    if ((sa == 0) != (sb == 0)) return false;
    if (sa == 0 || edited[v]) continue;
    if (!(lo[v] > -kHighsInf && up[v] < kHighsInf) || lo[v] == up[v]) continue;
    if (sa != sb) return false;
  }
  return true;
}

struct OursCache {
  struct Entry {
    int64_t serial;
    pinlp::Checkpoint cp;
    LpBasis basis;
  };
  size_t capacity = 128;
  std::list<Entry> lru;
  std::unordered_map<int64_t, std::list<Entry>::iterator> index;
  void clear() {
    lru.clear();
    index.clear();
  }
  void save(int64_t serial, pinlp::DualSimplex& ds) {
    auto it = index.find(serial);
    if (it != index.end()) {
      lru.splice(lru.begin(), lru, it->second);
    } else if (lru.size() >= capacity) {
      auto last = std::prev(lru.end());
      index.erase(last->serial);
      last->serial = serial;
      lru.splice(lru.begin(), lru, last);
      index[serial] = lru.begin();
    } else {
      lru.push_front(Entry{serial, pinlp::Checkpoint(), LpBasis()});
      index[serial] = lru.begin();
    }
    ds.checkpoint(lru.front().cp);
    ds.getBasis(lru.front().basis);
  }
  Entry* find(int64_t serial) {
    auto it = index.find(serial);
    return it == index.end() ? nullptr : &*it->second;
  }
};

// Engine knobs a variant may set (--variants "NAME=knob:value;knob:value,...").
struct Knob {
  const char* name;
  double (*get)(const pinlp::DualSimplex&);
  void (*set)(pinlp::DualSimplex&, double);
};
#define PIN_KNOB(field) \
  Knob{#field, [](const pinlp::DualSimplex& d) { return double(d.field); }, \
       [](pinlp::DualSimplex& d, double v) { d.field = decltype(d.field)(v); }}
const std::vector<Knob>& knobTable() {
  static const std::vector<Knob> t = {
      PIN_KNOB(entryPerturb),          PIN_KNOB(lazyEntryPerturb),   PIN_KNOB(perturbScaled),
      PIN_KNOB(perturbTies),           PIN_KNOB(harrisRamp),         PIN_KNOB(perturbColdSolves),
      PIN_KNOB(exchangeRestore),       PIN_KNOB(perturbZeroCostOnly), PIN_KNOB(entryPerturbMultiplier),
      PIN_KNOB(dualPhase1),            PIN_KNOB(tieBreak),           PIN_KNOB(perturbAfterDegenerate),
      PIN_KNOB(weightUpdate),          PIN_KNOB(perturbMaxRows),     PIN_KNOB(perturbScale),
      PIN_KNOB(perturbRepairShift),    PIN_KNOB(shiftMargin), PIN_KNOB(largeAlphaCap), PIN_KNOB(freeHarris), PIN_KNOB(shiftMarginScale),
      PIN_KNOB(alphaBand), PIN_KNOB(flipKeep), PIN_KNOB(perturbAdapt), PIN_KNOB(perturbAdaptShare),
      PIN_KNOB(perturbAdaptMinIters), PIN_KNOB(perturbAdaptMult), PIN_KNOB(candidateRamp), PIN_KNOB(harrisFixed), PIN_KNOB(perturbSeed), PIN_KNOB(perturbFreeAbort), PIN_KNOB(nearOptimalGate), PIN_KNOB(perturbScaleLarge), PIN_KNOB(perturbFreeShare), PIN_KNOB(perturbFreeMin),
  };
  return t;
}
#undef PIN_KNOB

struct KnobSet {
  std::vector<std::pair<size_t, double>> values;  // knob index, value
  static KnobSet read(const pinlp::DualSimplex& d) {
    KnobSet k;
    for (size_t i = 0; i < knobTable().size(); ++i) k.values.push_back({i, knobTable()[i].get(d)});
    return k;
  }
  void apply(pinlp::DualSimplex& d) const {
    for (const auto& kv : values) knobTable()[kv.first].set(d, kv.second);
  }
};

struct Variant {
  std::string name;
  KnobSet knobs;
  void apply(pinlp::DualSimplex& d) const { knobs.apply(d); }
};

bool parseVariants(const std::string& spec, std::vector<Variant>& out) {
  std::stringstream ss(spec);
  std::string item;
  while (std::getline(ss, item, ',')) {
    const size_t eq = item.find('=');
    Variant v;
    v.name = item.substr(0, eq);
    if (eq != std::string::npos) {
      std::stringstream ks(item.substr(eq + 1));
      std::string kv;
      while (std::getline(ks, kv, ';')) {
        const size_t c = kv.find(':');
        if (c == std::string::npos) return false;
        const std::string kn = kv.substr(0, c);
        size_t i = 0;
        while (i < knobTable().size() && kn != knobTable()[i].name) ++i;
        if (i == knobTable().size()) {
          std::cerr << "unknown knob " << kn << '\n';
          return false;
        }
        v.knobs.values.push_back({i, std::atof(kv.substr(c + 1).c_str())});
      }
    }
    out.push_back(v);
  }
  return true;
}

const char* pinStatusShort(int s) {
  switch (pinlp::PinStatus(s)) {
    case pinlp::PinStatus::kOptimal: return "opt";
    case pinlp::PinStatus::kInfeasible: return "inf";
    case pinlp::PinStatus::kCutoff: return "cut";
    case pinlp::PinStatus::kIterationLimit: return "itl";
    case pinlp::PinStatus::kTimeLimit: return "tml";
    default: return "unr";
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
  std::string file, out, pivotDir;
  std::set<int64_t> pivotSerials;
  int64_t maxRecords = 0;
  int cpu = -1, weightCheck = 0;
  bool forcedPerturb = true;
  std::vector<Variant> variants;
  std::vector<pinopt::OptionValue> nativeOverrides;  // --native-option name=value (double)
  for (int a = 1; a < argc; ++a) {
    const std::string s = argv[a];
    if (s == "--records" && a + 1 < argc) maxRecords = std::atoll(argv[++a]);
    else if (s == "--cpu" && a + 1 < argc) cpu = std::atoi(argv[++a]);
    else if (s == "--out" && a + 1 < argc) out = argv[++a];
    else if (s == "--pivot-dir" && a + 1 < argc) pivotDir = argv[++a];
    else if (s == "--weight-check" && a + 1 < argc) weightCheck = std::atoi(argv[++a]);
    else if (s == "--no-forced-perturb") forcedPerturb = false;
    else if (s == "--native-option" && a + 1 < argc) {
      const std::string nv = argv[++a];
      const size_t eq = nv.find('=');
      pinopt::OptionValue v;
      v.name = nv.substr(0, eq);
      v.type = 2;
      v.d = std::atof(nv.substr(eq + 1).c_str());
      v.i = std::atoll(nv.substr(eq + 1).c_str());
      v.s = nv.substr(eq + 1);  // string options (e.g. presolve=off)
      nativeOverrides.push_back(v);
    }
    else if (s == "--variants" && a + 1 < argc) {
      if (!parseVariants(argv[++a], variants)) return 2;
    }
    else if (s == "--pivots" && a + 1 < argc) {
      std::stringstream ss(argv[++a]);
      std::string t;
      while (std::getline(ss, t, ',')) pivotSerials.insert(std::atoll(t.c_str()));
    } else if (!s.empty() && s[0] != '-') file = s;
    else {
      std::cerr << "unknown argument " << s << '\n';
      return 2;
    }
  }
  if (file.empty()) {
    std::cerr << "usage: pin-iter-cmp FILE.pinwl [--records N] [--cpu C] [--out FILE.tsv] "
                 "[--pivots S1,S2 --pivot-dir DIR] [--weight-check K] [--no-forced-perturb]\n";
    return 2;
  }
  if (!pivotSerials.empty() && pivotDir.empty()) pivotDir = ".";
  if (cpu >= 0 && !pinbench::pinToCpu(cpu))
    std::fprintf(stderr, "--cpu %d: CPU affinity not supported on this platform, ignored\n", cpu);
  pinreplay::Workload w;
  pinreplay::loadWorkload(file, maxRecords, w);
  const size_t nr = w.records.size();
  FILE* tsv = out.empty() ? stdout : std::fopen(out.c_str(), "w");
  if (!tsv) {
    std::cerr << "cannot write " << out << '\n';
    return 2;
  }
  std::fprintf(tsv,
               "serial\tkind\tpath\tnin\titN\titO\tstN\tstO\tobjN\tobjO\tagree\trfN\trfO\tflipsO\tflipItO"
               "\tdualDegO\tprimDegO\tprimalItO\tp1O\tpertO\trepairO\tsideO\tshiftRatioO\tentryInfeasO"
               "\twAccRows\twAccOff2x\twAccMaxR\twAccMinR\twAccMeanLog\ttieO\ttieItO\tstallO\tpfaO\tadaptO");
  for (const Variant& v : variants) std::fprintf(tsv, "\tit_%s", v.name.c_str());
  for (const Variant& v : variants) std::fprintf(tsv, "\tst_%s", v.name.c_str());
  std::fprintf(tsv, "\n");

  // Native solver, driven as pin-lp-bench arm A.
  Highs h;
  h.setOptionValue("output_flag", false);
  h.setOptionValue("threads", 1);
  h.setOptionValue("parallel", "off");
  h.initializeMultiThreading();
  HighsProfiling profiling;
  h.initializeSingleThreadedProfiling(&profiling);
  HighsOptions opts;
  std::vector<HighsInt> idx;
  std::vector<double> lo, up;

  // Ours.
  pinlp::DualSimplex ds;
  OursCache cache;
  std::vector<double> cl, cu, rl, ru, bl, bu;  // bounds after the record's edits (by var: bl/bu)
  std::vector<uint8_t> edited, inCol, inRow;
  pinlp::PinEdits edits;
  LpBasis ourBasis, inBasis;
  int64_t nativeIncomingMismatch = 0;
  int64_t paths[8] = {};
  for (size_t k = 0; k < nr; ++k) {
    const pinwl::Record& rec = w.records[k];
    const pinwl::Model& model = w.models[size_t(w.modelOf[k])];
    const size_t n = size_t(model.num_col), m = size_t(model.num_row);
    const bool logPivots = pivotSerials.count(rec.serial) != 0;
    // ---- native ----
    if (rec.epoch_start) {
      h.clearModel();
      h.passModel(toHighsLp(model));
    } else {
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
      if (rec.reinstall_valid)
        h.setBasis(toHighsBasis(rec.reinstall_col, rec.reinstall_row), "pin-iter-cmp");
      else
        h.setBasis();
    }
    if (w.haveOptions) {
      for (const auto& v : w.options[k].changed) applyValue(opts, v);
      opts.output_flag = false;
      opts.log_file.clear();
      opts.solution_file.clear();
      opts.write_model_file.clear();
      opts.write_basis_file.clear();
      opts.write_solution_to_file = false;
      opts.time_limit = kHighsInf;
      for (pinopt::OptionValue v : nativeOverrides) {
        for (OptionRecord* r : opts.records)
          if (r->name == v.name)
            v.type = r->type == HighsOptionType::kDouble   ? 2
                     : r->type == HighsOptionType::kBool   ? 0
                     : r->type == HighsOptionType::kString ? 3
                                                           : 1;
        applyValue(opts, v);
      }
      HighsOptions o = opts;
      if (logPivots) {
        o.output_flag = true;
        o.log_to_console = false;
        o.log_dev_level = 3;
        o.highs_analysis_level = 4;
      }
      o.setLogOptions();
      h.passOptions(o);
      if (logPivots) {
        // passOptions does not open a log file; setOptionValue does.
        h.setOptionValue("log_file", pivotDir + "/" + std::to_string(rec.serial) + ".native");
        h.setOptionValue("output_flag", true);
        h.setOptionValue("log_to_console", false);
      }
      if (w.options[k].randvec_latched_off) h.disableFrozenRandvec();
    }
    int nin = 0;
    if (rec.incoming_valid) {
      const HighsBasis& hb = h.getBasis();
      if (!hb.valid || hb.col_status.size() != n) nin = 1;
      else {
        for (size_t j = 0; j < n && !nin; ++j)
          nin = (hb.col_status[j] == HighsBasisStatus::kBasic) != (rec.incoming_col[j] == pinwl::kBasic);
        for (size_t i = 0; i < m && !nin; ++i)
          nin = (hb.row_status[i] == HighsBasisStatus::kBasic) != (rec.incoming_row[i] == pinwl::kBasic);
      }
    }
    nativeIncomingMismatch += nin;
    // Our arm follows the basis the native solver actually holds (equal to
    // the recorded one unless the native replay diverged, e.g. under
    // --native-option).
    bool inValid = false;
    {
      const HighsBasis& hb = h.getBasis();
      inValid = hb.valid && hb.col_status.size() == n && hb.row_status.size() == m;
      if (inValid) {
        inCol.resize(n);
        inRow.resize(m);
        for (size_t j = 0; j < n; ++j) inCol[j] = uint8_t(hb.col_status[j]);
        for (size_t i = 0; i < m; ++i) inRow[i] = uint8_t(hb.row_status[i]);
      }
    }
    const int64_t inv0 = h.getSimplexStats().valid ? h.getSimplexStats().num_invert : 0;
    if (rec.fast) h.optimizeLpNodeResolve();
    else h.optimizeLp();
    const int64_t itN = h.getInfo().simplex_iteration_count;
    const int stN = int(h.getModelStatus());
    const double objN = h.getInfo().objective_function_value;
    const int64_t rfN = (h.getSimplexStats().valid ? h.getSimplexStats().num_invert : 0) - inv0;
    if (logPivots && w.haveOptions) {
      // Back to the quiet options (the next record re-passes them anyway).
      HighsOptions o = opts;
      o.setLogOptions();
      h.passOptions(o);
      h.setOptionValue("log_file", "");
      h.setOptionValue("output_flag", false);
    }

    // ---- ours ----
    pinlp::PinRequest req;
    req.cutoff = w.cutoff[k];
    if (w.haveOptions && w.options[k].iteration_limit > 0) req.iterationLimit = w.options[k].iteration_limit;
    if (rec.epoch_start) {
      cache.clear();
      ds.load(pinreplay::toLpModel(model));
      cl = model.col_lower;
      cu = model.col_upper;
      rl = model.row_lower;
      ru = model.row_upper;
    }
    edited.assign(n + m, 0);
    for (const auto& e : rec.col_edits) {
      cl[size_t(e.index)] = e.lower;
      cu[size_t(e.index)] = e.upper;
      edited[size_t(e.index)] = 1;
    }
    for (const auto& e : rec.row_edits) {
      rl[size_t(e.index)] = e.lower;
      ru[size_t(e.index)] = e.upper;
      edited[n + size_t(e.index)] = 1;
    }
    bl.resize(n + m);
    bu.resize(n + m);
    for (size_t j = 0; j < n; ++j) bl[j] = cl[j], bu[j] = cu[j];
    for (size_t i = 0; i < m; ++i) bl[n + i] = rl[i], bu[n + i] = ru[i];
    pinlp::DualSimplex::WeightAccuracy acc;
    bool accDone = false;
    pinlp::PinResult res;
    auto setFull = [&]() {
      edits.clear();
      edits.full = true;
      edits.colLower = cl.data();
      edits.colUpper = cu.data();
      edits.rowLower = rl.data();
      edits.rowUpper = ru.data();
    };
    // Path decision (independent of the knobs of a variant).
    int path = 0;  // 0 warm 1 checkpoint 2 forced-exchange 3 forced-refactor 4 epoch 5 no-incoming
    OursCache::Entry* source = nullptr;
    if (!inValid) {
      path = 5;
    } else {
      pinreplay::toLpBasis(inCol, inRow, inBasis);
      path = 3;
      if (rec.epoch_start) path = 4;
      else if (ds.hasState()) {
        ds.getBasis(ourBasis);
        if (sameBasis(ourBasis, inCol, inRow, edited, bl, bu)) path = 0;
      }
      if (path == 3 && rec.reinstalled && rec.reinstall_source >= 0) {
        source = cache.find(rec.reinstall_source);
        if (source && sameBasis(source->basis, inCol, inRow, edited, bl, bu)) path = 1;
        else source = nullptr;
      }
    }
    auto runOnce = [&](bool measureWeights) -> pinlp::PinResult {
      pinlp::PinResult r;
      switch (path) {
        case 5:
          setFull();
          return ds.solveFromBasis(LpBasis(), req, pinlp::WeightMode::kExactIfSmall, &edits);
        case 0:
          if (measureWeights) accDone = ds.weightAccuracy(false, acc);
          if (rec.reinstalled) {
            setFull();
          } else {
            edits.clear();
            for (const auto& e : rec.col_edits) edits.cols.push_back({e.index, e.lower, e.upper});
            for (const auto& e : rec.row_edits) edits.rows.push_back({e.index, e.lower, e.upper});
          }
          return ds.solve(edits, req);
        case 1:
          if (ds.activate(source->cp)) {
            if (measureWeights) accDone = ds.weightAccuracy(false, acc);
            setFull();
            return ds.solve(edits, req);
          }
          // fall through: forced install
          [[fallthrough]];
        default: {
          setFull();
          const bool warmKind = (rec.kind & 3) == pinwl::kTreeWarm;
          const bool keep = ds.perturbColdSolves;
          if (warmKind && forcedPerturb) ds.perturbColdSolves = true;
          r = ds.solveFromBasis(inBasis, req, pinlp::WeightMode::kExactIfSmall, &edits);
          ds.perturbColdSolves = keep;
          return r;
        }
      }
    };
    // Variants from the same incoming state: checkpoint the live state
    // (warm / forced paths read it), run each variant, restore.
    std::vector<int64_t> itV(variants.size(), -1);
    std::vector<int> stV(variants.size(), -1);
    if (!variants.empty()) {
      pinlp::Checkpoint pre;
      const bool havePre = ds.hasState() && !rec.epoch_start;
      if (havePre) ds.checkpoint(pre);
      for (size_t vi = 0; vi < variants.size(); ++vi) {
        if (rec.epoch_start) ds.load(pinreplay::toLpModel(model));
        if (!havePre && !rec.epoch_start) continue;  // after a decline: no live state to restore
        const KnobSet saved = KnobSet::read(ds);
        variants[vi].apply(ds);
        const pinlp::PinResult rv = runOnce(false);
        itV[vi] = rv.iterations;
        stV[vi] = int(rv.status);
        saved.apply(ds);
        if (havePre) ds.activate(pre);
      }
      if (rec.epoch_start) ds.load(pinreplay::toLpModel(model));
    }
    const pinlp::Counters c0 = ds.counters();
    FILE* plog = nullptr;
    if (logPivots) {
      plog = std::fopen((pivotDir + "/" + std::to_string(rec.serial) + ".ours").c_str(), "w");
      ds.pivotLog = plog;
    }
    res = runOnce(weightCheck > 0 && k % size_t(weightCheck) == 0);
    if (path == 3 && ds.counters().coldExchanges > c0.coldExchanges) path = 2;
    if (path == 1 && ds.counters().activations == c0.activations) path = 3;
    if (plog) {
      std::fclose(plog);
      ds.pivotLog = nullptr;
    }
    ++paths[path];
    const pinlp::Counters& c1 = ds.counters();
    if (ds.hasState() && w.referenced.count(rec.serial)) cache.save(rec.serial, ds);
    bool prune = false;
    int agree = pinreplay::agreement(res, stN, objN, w.cutoff[k], &prune);
    if (agree == pinreplay::kDisagree) {
      // Referee: a fresh native solve of the same LP (the resident answer
      // is warm and only tolerance-exact).  2 = the referee agrees with us.
      HighsLp lp = toHighsLp(model);
      lp.col_lower_ = cl;
      lp.col_upper_ = cu;
      lp.row_lower_ = rl;
      lp.row_upper_ = ru;
      Highs ref;
      ref.setOptionValue("output_flag", false);
      ref.setOptionValue("presolve", "off");
      ref.setOptionValue("solver", "simplex");
      ref.setOptionValue("threads", 1);
      ref.passModel(lp);
      ref.run();
      if (pinreplay::agreement(res, int(ref.getModelStatus()), ref.getInfo().objective_function_value, w.cutoff[k],
                               nullptr) == pinreplay::kAgree)
        agree = 2;
      else
        std::fprintf(stderr, "DISAGREE serial=%lld ours=%s %.12g native=%d %.12g referee=%d %.12g path=%d\n",
                     (long long)rec.serial, pinStatusShort(int(res.status)), res.objective, stN, objN,
                     int(ref.getModelStatus()), ref.getInfo().objective_function_value, path);
    }
    static const char* const pathNames[] = {"warm", "checkpoint", "forced-x", "forced-f", "epoch", "slack"};
    std::fprintf(tsv,
                 "%lld\t%d\t%s\t%d\t%lld\t%lld\t%d\t%s\t%.12g\t%.12g\t%d\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld"
                 "\t%lld\t%lld\t%lld\t%lld\t%lld\t%d\t%d\t%d\t%.4g\t%.4g\t%.4g",
                 (long long)rec.serial, rec.kind & 3, pathNames[path], nin, (long long)itN,
                 (long long)res.iterations, stN, pinStatusShort(int(res.status)), objN, res.objective, agree,
                 (long long)rfN, (long long)(c1.refactors - c0.refactors),
                 (long long)(c1.boundFlips - c0.boundFlips), (long long)(c1.flipIterations - c0.flipIterations),
                 (long long)(c1.dualDegenerate - c0.dualDegenerate),
                 (long long)(c1.primalDegenerate - c0.primalDegenerate),
                 (long long)(c1.primalIterations - c0.primalIterations),
                 (long long)((c1.phase1Runs - c0.phase1Runs) + (c1.artificialSolves - c0.artificialSolves)),
                 (long long)(c1.entryPerturbations - c0.entryPerturbations),
                 (long long)(c1.perturbRepairFlips - c0.perturbRepairFlips + c1.perturbRepairShifts - c0.perturbRepairShifts),
                 (long long)(c1.sideFlipsAtStart - c0.sideFlipsAtStart),
                 (long long)(c1.shiftsRatio - c0.shiftsRatio), ds.logEntryInfeas_, accDone ? acc.rows : -1,
                 accDone ? acc.off2x : -1, accDone ? acc.maxRatio : 0.0, accDone ? acc.minRatio : 0.0,
                 accDone ? acc.meanAbsLog10 : 0.0);
    std::fprintf(tsv, "\t%lld\t%lld\t%lld", (long long)(c1.tiePerturbations - c0.tiePerturbations),
                 (long long)(c1.tieLadderIterations - c0.tieLadderIterations),
                 (long long)(c1.perturbations - c0.perturbations));
    std::fprintf(tsv, "\t%lld\t%lld", (long long)(c1.perturbFreeAborts - c0.perturbFreeAborts),
                 (long long)(c1.adaptPerturbations - c0.adaptPerturbations));
    for (int64_t v : itV) std::fprintf(tsv, "\t%lld", (long long)v);
    for (int v : stV) std::fprintf(tsv, "\t%s", v < 0 ? "-" : pinStatusShort(v));
    std::fprintf(tsv, "\n");
  }
  if (tsv != stdout) std::fclose(tsv);
  std::fprintf(stderr,
               "pin-iter-cmp %s records=%zu native_incoming_mismatch=%lld paths warm=%lld checkpoint=%lld "
               "forced-x=%lld forced-f=%lld epoch=%lld slack=%lld\n",
               file.c_str(), nr, (long long)nativeIncomingMismatch, (long long)paths[0], (long long)paths[1],
               (long long)paths[2], (long long)paths[3], (long long)paths[4], (long long)paths[5]);
  return 0;
}
