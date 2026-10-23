// pin-start-bench: same-start comparison of the pinlp DualSimplex against
// the native dual simplex on warm node-LP solves dumped by a live run
// (R10, HBS_PIN_START_DUMP=FILE).
//
//   pin-start-bench FILE [--opt FILE.pinopt] [--kind all|cut|opt]
//                   [--records N] [--skip N] [--arms AB|A|B] [--native FILE.tsv]
//                   [--out FILE.tsv] [--min-live N]
//
// Each dumped record holds the LP (original units), the start statuses, the
// bounds before and after the solve's edits, the cutoff and the live
// engine's outcome.  Arm A (native): model with the after-edit bounds,
// setBasis(start statuses), objective_bound = cutoff, options of the last
// .pinopt record (when given), solve.  Arm B (ours): a fresh DualSimplex
// loads the model with the before-edit bounds, installs the start statuses
// (exact DSE weights) and runs a warm solve with the after-edit bounds as a
// full edit -- the live warm-solve semantics (entry perturbation, cutoff
// trigger) from a fresh state.  --native FILE reads arm A's results of an
// earlier run (arm B only then; engine knobs are environment variables, so
// variants run as separate processes).  Prints per-kind sums and writes one
// TSV row per record.
//
// The comparison arm links HiGHS; pinlp itself (highs/lp_iface/pin) does not.
#include "pin_bench_platform.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>
#include <vector>

#include "Highs.h"
#include "lp_iface/pin/DualSimplex.h"
#include "pin_record_options.h"

namespace {

using Clock = std::chrono::steady_clock;

struct Model {
  int64_t n = 0, m = 0, nnz = 0;
  double offset = 0;
  std::vector<int32_t> start, index;
  std::vector<double> value;
};

struct Rec {
  int model = -1;
  std::vector<double> cost, lo0, up0, lo1, up1;
  std::vector<uint8_t> st;
  double cutoff = 0;
  int64_t liveStatus = 0, liveIt = 0;
  double liveObj = 0;
};

bool readAll(const std::string& path, std::vector<Model>& models, std::vector<Rec>& recs, int64_t skip,
             int64_t maxRecords, int kind, int64_t minLive) {
  FILE* f = std::fopen(path.c_str(), "rb");
  if (!f) return false;
  auto i64 = [&]() {
    int64_t v = 0;
    if (std::fread(&v, sizeof v, 1, f) != 1) throw 1;
    return v;
  };
  auto f64 = [&]() {
    double v = 0;
    if (std::fread(&v, sizeof v, 1, f) != 1) throw 1;
    return v;
  };
  auto vec = [&](std::vector<double>& v, size_t k) {
    v.resize(k);
    if (k && std::fread(v.data(), sizeof(double), k, f) != k) throw 1;
  };
  int64_t seen = 0;
  try {
    for (;;) {
      const int tag = std::fgetc(f);
      if (tag == EOF) break;
      if (tag == 'M') {
        Model md;
        md.n = i64();
        md.m = i64();
        md.nnz = i64();
        md.offset = f64();
        md.start.resize(size_t(md.n + 1));
        md.index.resize(size_t(md.nnz));
        if (std::fread(md.start.data(), sizeof(int32_t), md.start.size(), f) != md.start.size()) throw 1;
        if (md.nnz && std::fread(md.index.data(), sizeof(int32_t), md.index.size(), f) != md.index.size()) throw 1;
        vec(md.value, size_t(md.nnz));
        models.push_back(std::move(md));
      } else if (tag == 'S') {
        if (models.empty()) throw 1;
        const Model& md = models.back();
        Rec r;
        r.model = int(models.size()) - 1;
        const size_t nm = size_t(md.n + md.m);
        vec(r.cost, size_t(md.n));
        vec(r.lo0, nm);
        vec(r.up0, nm);
        vec(r.lo1, nm);
        vec(r.up1, nm);
        r.st.resize(nm);
        if (std::fread(r.st.data(), 1, nm, f) != nm) throw 1;
        r.cutoff = f64();
        r.liveStatus = i64();
        r.liveIt = i64();
        r.liveObj = f64();
        const bool isCut = r.liveStatus == int64_t(pinlp::PinStatus::kCutoff);
        if ((kind == 1 && !isCut) || (kind == 2 && isCut) || r.liveIt < minLive) continue;
        if (seen++ < skip) continue;
        recs.push_back(std::move(r));
        if (maxRecords > 0 && int64_t(recs.size()) >= maxRecords) break;
      } else {
        throw 1;
      }
    }
  } catch (int) {
    std::fprintf(stderr, "pin-start-bench: truncated or bad dump after %zu records\n", recs.size());
  }
  std::fclose(f);
  return true;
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

struct Out {
  int status = -1;  // native model status / pin status
  int64_t it = 0;
  double obj = 0;
  double us = 0;
};

}  // namespace

int main(int argc, char** argv) {
  std::string file, optFile, outFile, nativeIn;
  std::string arms = "AB";
  int kind = 0;
  int64_t maxRecords = 0, skip = 0, minLive = 0;
  int cpu = -1;
  std::vector<std::string> nativeOverrides;
  for (int a = 1; a < argc; ++a) {
    const std::string s = argv[a];
    auto next = [&]() -> std::string { return a + 1 < argc ? argv[++a] : std::string(); };
    if (s == "--opt") optFile = next();
    else if (s == "--kind") {
      const std::string k = next();
      kind = k == "cut" ? 1 : k == "opt" ? 2 : 0;
    } else if (s == "--records") maxRecords = std::atoll(next().c_str());
    else if (s == "--skip") skip = std::atoll(next().c_str());
    else if (s == "--min-live") minLive = std::atoll(next().c_str());
    else if (s == "--arms") arms = next();
    else if (s == "--native") nativeIn = next();
    else if (s == "--out") outFile = next();
    else if (s == "--cpu") cpu = std::atoi(next().c_str());
    else if (s == "--native-option") nativeOverrides.push_back(next());
    else file = s;
  }
  if (file.empty()) {
    std::fprintf(stderr, "usage: pin-start-bench FILE [--opt F] [--kind all|cut|opt] [--records N] [--skip N] "
                         "[--arms AB|A|B] [--native F.tsv] [--out F.tsv] [--min-live N] [--cpu C]\n");
    return 2;
  }
  if (cpu >= 0 && !pinbench::pinToCpu(cpu))
    std::fprintf(stderr, "--cpu %d: CPU affinity not supported on this platform, ignored\n", cpu);
  std::vector<Model> models;
  std::vector<Rec> recs;
  if (!readAll(file, models, recs, skip, maxRecords, kind, minLive)) {
    std::fprintf(stderr, "cannot read %s\n", file.c_str());
    return 1;
  }
  const bool runA = arms.find('A') != std::string::npos && nativeIn.empty();
  const bool runB = arms.find('B') != std::string::npos;
  std::vector<Out> A(recs.size()), B(recs.size());
  if (!nativeIn.empty()) {
    FILE* f = std::fopen(nativeIn.c_str(), "r");
    char line[4096];
    size_t k = 0;
    if (f && std::fgets(line, sizeof line, f)) {
      while (std::fgets(line, sizeof line, f) && k < recs.size()) {
        long long idx, lst, lit, ast, ait;
        double lobj, cut, aobj, aus;
        if (std::sscanf(line, "%lld %lld %lld %lf %lf %lld %lld %lf %lf", &idx, &lst, &lit, &lobj, &cut, &ast, &ait,
                        &aobj, &aus) == 9) {
          A[k].status = int(ast);
          A[k].it = ait;
          A[k].obj = aobj;
          A[k].us = aus;
          ++k;
        }
      }
    }
    if (f) std::fclose(f);
    if (k != recs.size()) {
      std::fprintf(stderr, "native file has %zu rows for %zu records\n", k, recs.size());
      return 1;
    }
  }
  HighsOptions opts;
  if (!optFile.empty()) {
    pinopt::Reader rd(optFile);
    pinopt::RecordOptions ro;
    while (rd.good() && rd.next(ro))
      for (const auto& v : ro.changed) applyValue(opts, v);
  }
  opts.output_flag = false;
  opts.log_file.clear();
  opts.solution_file.clear();
  opts.write_model_file.clear();
  opts.write_basis_file.clear();
  opts.write_solution_to_file = false;
  opts.time_limit = kHighsInf;
  opts.simplex_iteration_limit = kHighsIInf;
  opts.presolve = "off";
  opts.solver = "simplex";
  opts.simplex_strategy = 1;  // dual
  // --native-option name=value (int / double / string by the option's type).
  for (const auto& nv : nativeOverrides) {
    const size_t eq = nv.find('=');
    if (eq == std::string::npos) continue;
    const std::string name = nv.substr(0, eq), val = nv.substr(eq + 1);
    for (OptionRecord* rec : opts.records) {
      if (rec->name != name) continue;
      switch (rec->type) {
        case HighsOptionType::kBool: *static_cast<OptionRecordBool*>(rec)->value = val == "true" || val == "1"; break;
        case HighsOptionType::kInt: *static_cast<OptionRecordInt*>(rec)->value = HighsInt(std::atoll(val.c_str())); break;
        case HighsOptionType::kDouble: *static_cast<OptionRecordDouble*>(rec)->value = std::atof(val.c_str()); break;
        case HighsOptionType::kString: *static_cast<OptionRecordString*>(rec)->value = val; break;
      }
    }
  }
  Highs h;
  h.setOptionValue("output_flag", false);
  for (size_t k = 0; k < recs.size(); ++k) {
    const Rec& r = recs[k];
    const Model& md = models[size_t(r.model)];
    const size_t n = size_t(md.n), m = size_t(md.m);
    if (runA) {
      HighsLp lp;
      lp.num_col_ = HighsInt(n);
      lp.num_row_ = HighsInt(m);
      lp.sense_ = ObjSense::kMinimize;
      lp.offset_ = md.offset;
      lp.col_cost_ = r.cost;
      lp.col_lower_.assign(r.lo1.begin(), r.lo1.begin() + long(n));
      lp.col_upper_.assign(r.up1.begin(), r.up1.begin() + long(n));
      lp.row_lower_.assign(r.lo1.begin() + long(n), r.lo1.end());
      lp.row_upper_.assign(r.up1.begin() + long(n), r.up1.end());
      lp.a_matrix_.format_ = MatrixFormat::kColwise;
      lp.a_matrix_.num_col_ = lp.num_col_;
      lp.a_matrix_.num_row_ = lp.num_row_;
      lp.a_matrix_.start_.assign(md.start.begin(), md.start.end());
      lp.a_matrix_.index_.assign(md.index.begin(), md.index.end());
      lp.a_matrix_.value_ = md.value;
      h.clearModel();
      h.passModel(std::move(lp));
      HighsOptions o = opts;
      o.objective_bound = r.cutoff;
      h.passOptions(o);
      HighsBasis b;
      b.valid = true;
      b.alien = true;
      b.was_alien = true;
      b.col_status.resize(n);
      b.row_status.resize(m);
      for (size_t j = 0; j < n; ++j) b.col_status[j] = HighsBasisStatus(r.st[j]);
      for (size_t i = 0; i < m; ++i) b.row_status[i] = HighsBasisStatus(r.st[n + i]);
      h.setBasis(b);
      const auto t0 = Clock::now();
      h.run();
      A[k].us = 1e6 * std::chrono::duration<double>(Clock::now() - t0).count();
      A[k].status = int(h.getModelStatus());
      A[k].it = h.getInfo().simplex_iteration_count;
      A[k].obj = h.getInfo().objective_function_value;
    }
    if (runB) {
      LpModel lm;
      lm.num_col = LpIndex(n);
      lm.num_row = LpIndex(m);
      lm.offset = md.offset;
      lm.col_cost = r.cost;
      lm.col_lower.assign(r.lo0.begin(), r.lo0.begin() + long(n));
      lm.col_upper.assign(r.up0.begin(), r.up0.begin() + long(n));
      lm.row_lower.assign(r.lo0.begin() + long(n), r.lo0.end());
      lm.row_upper.assign(r.up0.begin() + long(n), r.up0.end());
      lm.a_start.assign(md.start.begin(), md.start.end());
      lm.a_index.assign(md.index.begin(), md.index.end());
      lm.a_value = md.value;
      pinlp::DualSimplex ds;
      ds.load(lm);
      LpBasis basis;
      basis.valid = true;
      basis.col_status.resize(n);
      basis.row_status.resize(m);
      for (size_t j = 0; j < n; ++j) basis.col_status[j] = LpBasisStatus(r.st[j]);
      for (size_t i = 0; i < m; ++i) basis.row_status[i] = LpBasisStatus(r.st[n + i]);
      pinlp::PinRequest req;
      req.cutoff = r.cutoff;
      const auto t0 = Clock::now();
      if (!ds.installBasis(basis, pinlp::WeightMode::kExactIfSmall)) {
        B[k].status = int(pinlp::PinStatus::kUnreliable);
      } else {
        pinlp::PinEdits e;
        e.full = true;
        e.colLower = r.lo1.data();
        e.colUpper = r.up1.data();
        e.rowLower = r.lo1.data() + n;
        e.rowUpper = r.up1.data() + n;
        const pinlp::PinResult res = ds.solve(e, req);
        B[k].status = int(res.status);
        B[k].it = res.iterations;
        B[k].obj = res.objective;
      }
      B[k].us = 1e6 * std::chrono::duration<double>(Clock::now() - t0).count();
    }
  }
  // Agreement: ours Cutoff vs native (bound reached or objective >= cutoff);
  // ours Optimal vs native Optimal objective.
  auto agree = [&](size_t k) -> int {
    const Out& a = A[k];
    const Out& b = B[k];
    const double cut = recs[k].cutoff;
    const double tol = 1e-6 * (1 + std::fabs(cut));
    const bool nCut = a.status == int(HighsModelStatus::kObjectiveBound) ||
                      (a.status == int(HighsModelStatus::kOptimal) && a.obj > cut - tol);
    if (b.status == int(pinlp::PinStatus::kCutoff))
      return nCut || a.status == int(HighsModelStatus::kInfeasible) ? 1 : 0;
    if (b.status == int(pinlp::PinStatus::kOptimal)) {
      if (a.status == int(HighsModelStatus::kOptimal))
        return std::fabs(a.obj - b.obj) <= 1e-6 * (1 + std::fabs(a.obj)) ? 1 : 0;
      if (nCut) return b.obj > cut - tol ? 1 : 0;
      return 0;
    }
    return -1;  // unreliable etc.
  };
  struct Sum {
    int64_t n = 0, live = 0, a = 0, b = 0, dis = 0, unr = 0, bWorse2 = 0;
    double usA = 0, usB = 0;
  } sum[2];
  FILE* out = outFile.empty() ? nullptr : std::fopen(outFile.c_str(), "w");
  if (out) std::fprintf(out, "idx liveSt liveIt liveObj cutoff aSt aIt aObj aUs bSt bIt bObj bUs agree\n");
  for (size_t k = 0; k < recs.size(); ++k) {
    const Rec& r = recs[k];
    const int c = r.liveStatus == int64_t(pinlp::PinStatus::kCutoff) ? 1 : 0;
    Sum& s = sum[c];
    ++s.n;
    s.live += r.liveIt;
    s.a += A[k].it;
    s.b += B[k].it;
    s.usA += A[k].us;
    s.usB += B[k].us;
    const int ag = (runA || !nativeIn.empty()) && runB ? agree(k) : 1;
    if (ag == 0) ++s.dis;
    if (ag < 0) ++s.unr;
    if (B[k].it + 1 >= 2 * (A[k].it + 1)) ++s.bWorse2;
    if (out)
      std::fprintf(out, "%zu %lld %lld %.12g %.12g %d %lld %.12g %.1f %d %lld %.12g %.1f %d\n", k,
                   (long long)r.liveStatus, (long long)r.liveIt, r.liveObj, r.cutoff, A[k].status,
                   (long long)A[k].it, A[k].obj, A[k].us, B[k].status, (long long)B[k].it, B[k].obj, B[k].us, ag);
  }
  if (out) std::fclose(out);
  for (int c = 0; c < 2; ++c) {
    const Sum& s = sum[c];
    std::printf("%s records=%lld live_it=%lld native_it=%lld ours_it=%lld ratio=%.3f ours>=2x=%lld native_ms=%.1f "
                "ours_ms=%.1f disagree=%lld unreliable=%lld\n",
                c ? "cutoff " : "optimal", (long long)s.n, (long long)s.live, (long long)s.a, (long long)s.b,
                s.a > 0 ? double(s.b) / double(s.a) : 0.0, (long long)s.bWorse2, s.usA / 1e3, s.usB / 1e3,
                (long long)s.dis, (long long)s.unr);
  }
  return 0;
}
