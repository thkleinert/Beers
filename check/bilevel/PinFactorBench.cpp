// pin-factor-bench: pinlp BasisFactor vs HiGHS HFactor on real trace bases.
//
// Usage: pin-factor-bench [--bases N] [--reps R | --alt R] [trace ...]
//   default traces: ~/benchmarks/pin-node-lp-20261018/traces/*.trace
// Per trace it takes the first tree-record basis plus up to N-1 further
// distinct tree reinstall bases (default N = 3), and reports per basis:
// m, k, fill of L and U, build time and mean solve times for FTRAN of a unit
// vector, FTRAN of a nonbasic structural column a_q and BTRAN of a unit
// vector, for pinlp::BasisFactor and for HFactor (comparison only; this tool
// may use HiGHS names, highs/lp_iface/pin/ may not).  Timings: mean over a
// fixed batch of vectors, best of R repetitions, after a warm-up batch.
// --alt R instead runs R alternating single repetitions (ours, HFactor,
// ours, ...) and reports medians, which is robust to drift on a shared box.
// Diagnostics: PIN_BENCH_PATH=hyper|dense forces the triangle solve path;
// PIN_BENCH_PATHS=1 prints minor stats and per-pass path counts (stderr).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <dirent.h>
#include <random>
#include <string>
#include <vector>

#include "PinTraceReader.h"
#include "lp_iface/pin/PinTimers.h"
#include "lp_iface/pin/BasisFactor.h"
#include "lp_iface/pin/LpData.h"
#include "util/HFactor.h"
#include "util/HVector.h"

namespace {

using Clock = std::chrono::steady_clock;

double seconds(Clock::time_point a, Clock::time_point b) {
  return std::chrono::duration<double>(b - a).count();
}

struct Times {
  double build = 0, ftranUnit = 0, ftranCol = 0, btranUnit = 0;
  double fill = 0, lnz = 0, unz = 0;
  int k = 0;
  double densFtranUnit = 0, densFtranCol = 0, densBtran = 0;
};

// Repeats fn(i) over the batch until >= minSeconds; returns seconds per call.
template <typename F>
double timeBatch(int batch, int reps, F fn) {
  for (int i = 0; i < batch; ++i) fn(i);  // warm-up
  double best = 1e300;
  for (int r = 0; r < reps; ++r) {
    int calls = 0;
    const auto t0 = Clock::now();
    double el = 0;
    do {
      for (int i = 0; i < batch; ++i) fn(i);
      calls += batch;
      el = seconds(t0, Clock::now());
    } while (el < 0.02);
    best = std::min(best, el / calls);
  }
  return best;
}

Times benchOurs(const LpModel& model, const std::vector<int32_t>& head0,
                const std::vector<int>& unitRows, const std::vector<int>& cols,
                const std::vector<int>& unitPos, int reps) {
  Times t;
  pinlp::LpData lp;
  lp.load(model);
  pinlp::Tolerances tol;
  pinlp::BasisFactor f;
  f.setup(lp, tol);
  if (const char* path = std::getenv("PIN_BENCH_PATH"))
    f.setSolvePath(path[0] == 'h' ? pinlp::SolvePath::kHyper : path[0] == 'd' ? pinlp::SolvePath::kDense
                                                                            : pinlp::SolvePath::kAuto);
  std::vector<int32_t> head = head0;
  f.refactor(head.data(), nullptr, nullptr);
  // Build: best of reps of (batch of) refactors.
  {
    double best = 1e300;
    for (int r = 0; r < std::max(reps == 1 ? 1 : 3, reps); ++r) {
      int calls = 0;
      const auto t0 = Clock::now();
      double el = 0;
      do {
        std::vector<int32_t> h = head0;
        f.refactor(h.data(), nullptr, nullptr);
        ++calls;
        el = seconds(t0, Clock::now());
      } while (el < 0.02);
      best = std::min(best, el / calls);
    }
    t.build = best;
  }
  const pinlp::FactorEpoch& e = f.epoch();
  t.k = e.k;
  t.lnz = double(e.minor.lowerNnz());
  t.unz = double(e.minor.upperNnz()) + e.k;
  t.fill = t.lnz + t.unz;
  const int m = lp.numRow();
  pinlp::IndexedVector rhs, out, c;
  rhs.setup(m);
  out.setup(m);
  c.setup(m);
  double dens = 0;
  t.ftranUnit = timeBatch(int(unitRows.size()), reps, [&](int i) {
    rhs.set(unitRows[size_t(i)], 1.0);
    f.solveColumn(rhs, out, pinlp::SolveClass::kTau);
    dens += out.indexed() ? out.count() : m;
    rhs.clear();
  });
  dens = 0;
  for (int r : unitRows) {
    rhs.set(r, 1.0);
    f.solveColumn(rhs, out, pinlp::SolveClass::kTau);
    out.reindex();
    dens += double(out.count()) / m;
    rhs.clear();
  }
  t.densFtranUnit = dens / unitRows.size();
  t.ftranCol = timeBatch(int(cols.size()), reps, [&](int i) {
    f.solveVariable(cols[size_t(i)], out, pinlp::SolveClass::kColumn);
  });
  dens = 0;
  for (int j : cols) {
    f.solveVariable(j, out, pinlp::SolveClass::kColumn);
    out.reindex();
    dens += double(out.count()) / m;
  }
  t.densFtranCol = dens / cols.size();
  t.btranUnit = timeBatch(int(unitPos.size()), reps, [&](int i) {
    c.set(unitPos[size_t(i)], 1.0);
    f.solveRow(c, out, pinlp::SolveClass::kRow);
  });
  dens = 0;
  for (int r : unitPos) {
    c.set(r, 1.0);
    f.solveRow(c, out, pinlp::SolveClass::kRow);
    out.reindex();
    dens += double(out.count()) / m;
  }
  t.densBtran = dens / unitPos.size();
  if (std::getenv("PIN_BENCH_PATHS")) {
    const char* names[] = {"col", "tau", "flip", "row", "other"};
    const auto& stt = e.minor.stats();
    std::fprintf(stderr, "  singl=%d mkw=%d dense=%dx%d\n", stt.singletonPivots, stt.markowitzPivots, stt.denseRows,
                 stt.denseCols);
    for (int cls : {0, 1, 3})
      for (int pass = 0; pass < 4; ++pass) {
        const pinlp::PathState& ps = f.pathState(pinlp::SolveClass(cls), pass);
        if (ps.hyperSolves + ps.denseSolves == 0) continue;
        std::fprintf(stderr, "  %s pass%d hyper=%llu dense=%llu abort=%llu predE=%.1f predR=%.1f\n", names[cls],
                     pass, (unsigned long long)ps.hyperSolves, (unsigned long long)ps.denseSolves,
                     (unsigned long long)ps.dfsAborts, ps.predEdges, ps.predReach);
      }
  }
  return t;
}

Times benchHighs(const LpModel& model, const std::vector<int32_t>& head0,
                 const std::vector<int>& unitRows, const std::vector<int>& cols,
                 const std::vector<int>& unitPos, const Times& ours, int reps) {
  Times t;
  const HighsInt n = model.num_col, m = model.num_row;
  std::vector<HighsInt> start(model.a_start.begin(), model.a_start.end());
  std::vector<HighsInt> index(model.a_index.begin(), model.a_index.end());
  std::vector<double> value(model.a_value.begin(), model.a_value.end());
  std::vector<HighsInt> basic(head0.begin(), head0.end());
  HFactor f;
  f.setup(n, m, start.data(), index.data(), value.data(), basic.data());
  f.build();
  {
    double best = 1e300;
    for (int r = 0; r < std::max(reps == 1 ? 1 : 3, reps); ++r) {
      int calls = 0;
      const auto t0 = Clock::now();
      double el = 0;
      do {
        f.build();
        ++calls;
        el = seconds(t0, Clock::now());
      } while (el < 0.02);
      best = std::min(best, el / calls);
    }
    t.build = best;
  }
  t.fill = f.invert_num_el;
  t.k = f.kernel_dim;
  HVector v;
  v.setup(m);
  // Expected densities as the simplex would pass them: measured result
  // densities (ours, same basis).
  t.ftranUnit = timeBatch(int(unitRows.size()), reps, [&](int i) {
    v.clear();
    v.count = 1;
    v.index[0] = unitRows[size_t(i)];
    v.array[size_t(unitRows[size_t(i)])] = 1.0;
    f.ftranCall(v, ours.densFtranUnit);
  });
  t.ftranCol = timeBatch(int(cols.size()), reps, [&](int i) {
    v.clear();
    const int j = cols[size_t(i)];
    for (HighsInt q = start[size_t(j)]; q < start[size_t(j) + 1]; ++q) {
      v.index[size_t(v.count++)] = index[size_t(q)];
      v.array[size_t(index[size_t(q)])] = value[size_t(q)];
    }
    f.ftranCall(v, ours.densFtranCol);
  });
  t.btranUnit = timeBatch(int(unitPos.size()), reps, [&](int i) {
    v.clear();
    v.count = 1;
    v.index[0] = unitPos[size_t(i)];
    v.array[size_t(unitPos[size_t(i)])] = 1.0;
    f.btranCall(v, ours.densBtran);
  });
  return t;
}

double median(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  const size_t n = v.size();
  return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
}

// Field-wise median of the timing fields (structure fields from the first).
Times medianTimes(const std::vector<Times>& all) {
  Times t = all.front();
  auto field = [&](double Times::*f) {
    std::vector<double> v;
    for (const Times& a : all) v.push_back(a.*f);
    t.*f = median(v);
  };
  field(&Times::build);
  field(&Times::ftranUnit);
  field(&Times::ftranCol);
  field(&Times::btranUnit);
  return t;
}

}  // namespace

int main(int argc, char** argv) {
  // Kernel cycle counters on for the reports (R4: off by default in the
  // solver); HBS_PIN_TIMERS=0 measures without them.
  {
    const char* e = std::getenv("HBS_PIN_TIMERS");
    pinlp::setPinTimers(e == nullptr || std::atoi(e) != 0);
  }
  int maxBases = 3, reps = 3, alt = 0;
  std::vector<std::string> files;
  for (int a = 1; a < argc; ++a) {
    const std::string s = argv[a];
    if (s == "--bases" && a + 1 < argc) maxBases = std::atoi(argv[++a]);
    else if (s == "--reps" && a + 1 < argc) reps = std::atoi(argv[++a]);
    else if (s == "--alt" && a + 1 < argc) alt = std::atoi(argv[++a]);
    else files.push_back(s);
  }
  if (files.empty()) {
    const char* home = std::getenv("HOME");
    const std::string dir = std::string(home ? home : ".") + "/benchmarks/pin-node-lp-20261018/traces";
    if (DIR* d = opendir(dir.c_str())) {
      while (dirent* e = readdir(d)) {
        const std::string name = e->d_name;
        if (name.size() > 6 && name.substr(name.size() - 6) == ".trace") files.push_back(dir + "/" + name);
      }
      closedir(d);
    }
    std::sort(files.begin(), files.end());
  }
  std::printf("%-32s %6s %5s %5s %6s %6s %7s | %8s %8s %5s | %7s %7s %5s | %7s %7s %5s | %7s %7s %5s | %5s %5s %5s\n",
              "trace", "rec", "m", "k", "Lnz", "Unz", "hfLU", "build_us", "hf_us", "rat", "fu_us", "hf", "rat",
              "fa_us", "hf", "rat", "bu_us", "hf", "rat", "dFu", "dFa", "dBu");
  double worst = 0;
  bool hyperOk = true;
  for (const std::string& file : files) {
    pintrace::Reader reader;
    std::string error;
    if (!reader.open(file, &error)) {
      std::fprintf(stderr, "%s: %s\n", file.c_str(), error.c_str());
      continue;
    }
    pintrace::Record rec;
    int done = 0;
    std::vector<std::vector<int32_t>> seen;
    while (done < maxBases && reader.next(rec)) {
      if (!rec.tree || !rec.hasBasis) continue;
      const LpModel& model = reader.model();
      std::vector<int32_t> head = pintrace::basisHeader(rec, model.num_col, model.num_row);
      if (head.empty()) continue;
      if (std::find(seen.begin(), seen.end(), head) != seen.end()) continue;
      seen.push_back(head);
      const int n = model.num_col, m = model.num_row;
      std::mt19937 rng(unsigned(rec.serial) + 1);
      std::vector<char> basic(size_t(n + m), 0);
      for (int32_t j : head) basic[size_t(j)] = 1;
      std::vector<int> unitRows, cols, unitPos;
      for (int i = 0; i < 256; ++i) unitRows.push_back(int(rng() % unsigned(m)));
      for (int i = 0; i < 256; ++i) unitPos.push_back(int(rng() % unsigned(m)));
      for (int tries = 0; tries < 100000 && cols.size() < 128; ++tries) {
        const int j = int(rng() % unsigned(n));
        if (!basic[size_t(j)] && model.a_start[size_t(j) + 1] > model.a_start[size_t(j)]) cols.push_back(j);
      }
      if (cols.empty()) cols.push_back(0);
      Times o, h;
      if (alt > 0) {
        std::vector<Times> os, hs;
        for (int r = 0; r < alt; ++r) {
          os.push_back(benchOurs(model, head, unitRows, cols, unitPos, 1));
          hs.push_back(benchHighs(model, head, unitRows, cols, unitPos, os.front(), 1));
        }
        o = medianTimes(os);
        h = medianTimes(hs);
      } else {
        o = benchOurs(model, head, unitRows, cols, unitPos, reps);
        h = benchHighs(model, head, unitRows, cols, unitPos, o, reps);
      }
      const double rb = o.build / h.build, rfu = o.ftranUnit / h.ftranUnit,
                   rfa = o.ftranCol / h.ftranCol, rbu = o.btranUnit / h.btranUnit;
      worst = std::max({worst, rb, rfu, rfa, rbu});
      if (o.densFtranUnit < 0.1 && rfu > 1.0) hyperOk = false;
      if (o.densBtran < 0.1 && rbu > 1.0) hyperOk = false;
      std::string name = file.substr(file.rfind('/') + 1);
      name = name.substr(0, name.size() - 6);
      std::printf("%-32s %6lld %5d %5d %6.0f %6.0f %7.0f | %8.1f %8.1f %5.2f | %7.2f %7.2f %5.2f | %7.2f %7.2f %5.2f | "
                  "%7.2f %7.2f %5.2f | %5.3f %5.3f %5.3f\n",
                  name.c_str(), (long long)rec.serial, m, o.k, o.lnz, o.unz, h.fill, 1e6 * o.build, 1e6 * h.build, rb,
                  1e6 * o.ftranUnit, 1e6 * h.ftranUnit, rfu, 1e6 * o.ftranCol, 1e6 * h.ftranCol, rfa,
                  1e6 * o.btranUnit, 1e6 * h.btranUnit, rbu, o.densFtranUnit, o.densFtranCol, o.densBtran);
      std::fflush(stdout);
      ++done;
    }
  }
  std::printf("worst ratio ours/HFactor = %.2f (gate 1.2); hyper-sparse unit solves not slower: %s\n", worst,
              hyperOk ? "yes" : "no");
  return 0;
}
