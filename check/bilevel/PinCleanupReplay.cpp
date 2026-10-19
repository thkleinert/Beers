// pin-cleanup-replay: open-loop replay of a lambda-cleanup LP trace
// (HBS_LAMBDA_CLEANUP_TRACE, format in highs/mip/HighsLambdaCleanup.cpp)
// against the resident native solver and the pinlp cleanup lane (M6b).
//
//   pin-cleanup-replay FILE.trace [--cpu C] [--arms native,pin] [--reps R]
//                      [--tsv FILE] [--max-calls N]
//
// Each arm is one HighsLpBackend per traced worker LP, configured as
// buildWorkerLp configures it (output off, presolve off, serial, the traced
// iteration limit, carried densities / DSE weights); the pin arm enables
// the cleanup lane (enablePinCleanup), the native arm does not.  Every call
// applies the traced sparse edits and then runs run()'s own solve sequence
// (warm; non-Optimal -> cold retry; Infeasible on a system with mixed rows
// -> cold probe with the mixed rows freed, restored afterwards), so the LP
// at every call is the captured one whatever either solver returned
// (open loop: no output of a call feeds a later input).
//
// Reports per arm: outcomes (cleaned / fallback / prune), iterations, us per
// call (edits + solves; best of --reps passes), charged work; for the
// native arm its agreement with the CAPTURED outcomes (G0: outcome, the
// objective of the final Optimal solve within 1e-7 relative, incoming
// basis hash); between the arms: outcome agreement, objective
// disagreements (1e-7 relative), prunes claimed by one arm only,
// certificates (cleaned points primal feasible within 1e-6 relative,
// prune claims with a verified Farkas ray) and the agreement of the product
// pick argmax |primal| * |cleaned dual| over the raw-violated pairs (the
// tree-impact proxy).
#include <sched.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "Highs.h"
#include "lp_iface/HighsLpBackend.h"
#include "lp_iface/LpSolverInterface.h"

namespace {

struct Model {
  int wid = -1;
  int n = 0, m = 0;
  long long iterlimit = -1;
  bool selfContained = false;
  double feastol = 1e-6;
  LpModel lp;
  std::vector<int> mixed;
};
struct Edit {
  int index;
  double a, b;
};
struct Cand {
  int pair, col;
  double primal, dual;
};
struct Solve {
  char kind;
  int status;
  double objective;
  long long iterations;
  long long ns;
};
struct Call {
  int wid = -1;
  long long id = -1, parent = -1;
  int depth = -1;
  uint64_t hash = 0;
  std::vector<Cand> cand;
  std::vector<Edit> b, o, r;
  std::vector<Solve> solves;
  bool probe = false;
  int result = 0;
  std::vector<double> cleaned;
};
struct Event {
  bool model;
  size_t index;
};

double parseD(const char* s, char** end) { return std::strtod(s, end); }

bool readTrace(const char* path, std::vector<Model>& models, std::vector<Call>& calls,
               std::vector<Event>& events) {
  std::ifstream in(path);
  if (!in) return false;
  std::string line;
  Model* cm = nullptr;
  Call* cc = nullptr;
  auto doubles = [](const std::string& l, std::vector<double>& out) {
    out.clear();
    const char* p = l.c_str() + 1;
    char* end;
    for (;;) {
      while (*p == ' ') ++p;
      if (!*p) break;
      out.push_back(parseD(p, &end));
      if (end == p) break;
      p = end;
    }
  };
  auto ints = [](const std::string& l, std::vector<long long>& out) {
    out.clear();
    const char* p = l.c_str() + 1;
    char* end;
    for (;;) {
      while (*p == ' ') ++p;
      if (!*p) break;
      out.push_back(std::strtoll(p, &end, 10));
      if (end == p) break;
      p = end;
    }
  };
  std::vector<double> dv;
  std::vector<long long> iv;
  while (std::getline(in, line)) {
    if (line.empty()) continue;
    const char t = line[0];
    std::istringstream ss(line.substr(1));
    if (t == 'M') {
      models.emplace_back();
      cm = &models.back();
      long long gen, nnz;
      std::string feastol;
      ss >> cm->wid >> gen >> cm->n >> cm->m >> nnz >> cm->iterlimit;
      int sc;
      ss >> sc >> feastol;
      cm->selfContained = sc != 0;
      cm->feastol = std::strtod(feastol.c_str(), nullptr);
      cm->lp.num_col = cm->n;
      cm->lp.num_row = cm->m;
      events.push_back({true, models.size() - 1});
      cc = nullptr;
    } else if (cm && !cc && t == 'c') {
      doubles(line, cm->lp.col_cost);
    } else if (cm && !cc && t == 'l') {
      doubles(line, cm->lp.col_lower);
    } else if (cm && !cc && t == 'u') {
      doubles(line, cm->lp.col_upper);
    } else if (cm && !cc && t == 'L') {
      doubles(line, cm->lp.row_lower);
    } else if (cm && !cc && t == 'U') {
      doubles(line, cm->lp.row_upper);
    } else if (cm && !cc && t == 's') {
      ints(line, iv);
      cm->lp.a_start.assign(iv.begin(), iv.end());
    } else if (cm && !cc && t == 'i') {
      ints(line, iv);
      cm->lp.a_index.assign(iv.begin(), iv.end());
    } else if (cm && !cc && t == 'v') {
      doubles(line, cm->lp.a_value);
    } else if (cm && !cc && t == 'x') {
      ints(line, iv);
      if (!iv.empty()) cm->mixed.assign(iv.begin() + 1, iv.end());
    } else if (t == 'C') {
      calls.emplace_back();
      cc = &calls.back();
      std::string h;
      ss >> cc->wid >> cc->id >> cc->parent >> cc->depth >> h;
      cc->hash = std::strtoull(h.c_str(), nullptr, 16);
      events.push_back({false, calls.size() - 1});
    } else if (cc && t == 'K') {
      size_t k;
      ss >> k;
      std::string a, b, c, d;
      for (size_t i = 0; i < k; ++i) {
        ss >> a >> b >> c >> d;
        cc->cand.push_back({std::atoi(a.c_str()), std::atoi(b.c_str()),
                            std::strtod(c.c_str(), nullptr), std::strtod(d.c_str(), nullptr)});
      }
    } else if (cc && (t == 'b' || t == 'r' || t == 'o')) {
      size_t k;
      ss >> k;
      std::vector<Edit>& e = t == 'b' ? cc->b : t == 'r' ? cc->r : cc->o;
      std::string a, b, c;
      for (size_t i = 0; i < k; ++i) {
        ss >> a >> b;
        Edit ed{std::atoi(a.c_str()), std::strtod(b.c_str(), nullptr), 0.0};
        if (t != 'o') {
          ss >> c;
          ed.b = std::strtod(c.c_str(), nullptr);
        }
        e.push_back(ed);
      }
    } else if (cc && t == 'S') {
      Solve s;
      std::string kind, obj;
      ss >> kind >> s.status >> obj >> s.iterations >> s.ns;
      s.kind = kind.empty() ? '?' : kind[0];
      s.objective = std::strtod(obj.c_str(), nullptr);
      cc->solves.push_back(s);
    } else if (cc && t == 'P') {
      cc->probe = true;
    } else if (cc && t == 'E') {
      size_t k;
      ss >> cc->result >> k;
      std::string a;
      for (size_t i = 0; i < k; ++i) {
        ss >> a;
        cc->cleaned.push_back(std::strtod(a.c_str(), nullptr));
      }
      cc = nullptr;
    }
  }
  // drop a truncated last call (no E line)
  if (!calls.empty() && cc == &calls.back()) {
    calls.pop_back();
    events.pop_back();
  }
  return true;
}

struct ArmLp {
  std::unique_ptr<LpSolverInterface> lp;
  const Model* model = nullptr;
  std::vector<double> cl, cu, rl, ru;
};

struct CallOut {
  int result = 0;           // 0 fallback, 1 cleaned, 2 prune
  int finalStatus = -1;     // LpStatus of the last solve
  double objective = std::nan("");
  long long iterations = 0;
  int solves = 0;
  double us = 1e300;
  double work = 0;
  uint64_t inHash = 0;
  double maxViol = 0;       // cleaned: max relative bound / row violation
  int farkas = -1;          // prune: 1 verified ray, 0 no / failed
  int pick = -1;
};

uint64_t basisHash(LpSolverInterface& lp) {
  LpBasis basis;
  if (lp.getBasis(basis) == LpReturn::kError || !basis.valid) return 0;
  uint64_t hash = 1469598103934665603ULL;
  for (LpBasisStatus st : basis.col_status) {
    hash ^= (uint64_t)st + 1;
    hash *= 1099511628211ULL;
  }
  for (LpBasisStatus st : basis.row_status) {
    hash ^= (uint64_t)st + 1;
    hash *= 1099511628211ULL;
  }
  return hash;
}

bool buildArm(ArmLp& arm, const Model& model, bool pin) {
  arm.lp = createLpSolver(LpBackendKind::kHiGHS);
  if (!arm.lp) return false;
  LpSettings settings;
  settings.output = LpToggle::kOff;
  settings.presolve = LpToggle::kOff;
  settings.threads = LpThreads::kSerial;
  settings.iteration_limit = model.iterlimit < 0 ? kLpCountInf : LpCount(model.iterlimit);
  if (arm.lp->configure(settings) == LpReturn::kError) return false;
  HighsLpBackend* h = HighsLpBackend::from(arm.lp.get());
  h->setHighsOptionValue("simplex_carry_densities", true);
  h->setHighsOptionValue("simplex_carry_dse_weights", true);
  h->enablePinCleanup(pin);
  if (arm.lp->loadModel(model.lp) == LpReturn::kError) return false;
  h->enablePinCleanup(pin);
  arm.model = &model;
  arm.cl = model.lp.col_lower;
  arm.cu = model.lp.col_upper;
  arm.rl = model.lp.row_lower;
  arm.ru = model.lp.row_upper;
  return true;
}

// Farkas certificate check for the system rl <= A x <= ru, cl <= x <= cu.
bool verifyFarkas(const ArmLp& arm, const LpSparseVector& y) {
  const LpModel& m = arm.model->lp;
  std::vector<double> yd(size_t(m.num_row), 0.0);
  for (LpIndex k = 0; k < y.count; ++k) yd[size_t(y.index[size_t(k)])] = y.array[size_t(y.index[size_t(k)])];
  for (int sign = 1; sign >= -1; sign -= 2) {
    double scale = 0;
    // min over row box of (s y)^T r
    double minYR = 0;
    bool finite = true;
    for (int i = 0; i < m.num_row && finite; ++i) {
      const double v = sign * yd[size_t(i)];
      if (v == 0) continue;
      const double bnd = v > 0 ? arm.rl[size_t(i)] : arm.ru[size_t(i)];
      if (!std::isfinite(bnd)) finite = false;
      minYR += v * bnd;
      scale = std::max(scale, std::fabs(v * bnd));
    }
    if (!finite) continue;
    double maxDX = 0;
    for (int j = 0; j < m.num_col && finite; ++j) {
      double d = 0;
      for (LpIndex k = m.a_start[size_t(j)]; k < m.a_start[size_t(j) + 1]; ++k)
        d += sign * yd[size_t(m.a_index[size_t(k)])] * m.a_value[size_t(k)];
      if (std::fabs(d) <= 1e-14) continue;
      const double bnd = d > 0 ? arm.cu[size_t(j)] : arm.cl[size_t(j)];
      if (!std::isfinite(bnd)) finite = false;
      maxDX += d * bnd;
      scale = std::max(scale, std::fabs(d * bnd));
    }
    if (finite && minYR > maxDX + 1e-9 * std::max(1.0, scale)) return true;
  }
  return false;
}

double maxViolation(const ArmLp& arm, const std::vector<double>& x) {
  const LpModel& m = arm.model->lp;
  double viol = 0;
  for (int j = 0; j < m.num_col; ++j) {
    const double v = x[size_t(j)];
    viol = std::max(viol, (arm.cl[size_t(j)] - v) / std::max(1.0, std::fabs(arm.cl[size_t(j)])));
    viol = std::max(viol, (v - arm.cu[size_t(j)]) / std::max(1.0, std::fabs(arm.cu[size_t(j)])));
  }
  std::vector<double> act(size_t(m.num_row), 0.0);
  for (int j = 0; j < m.num_col; ++j)
    for (LpIndex k = m.a_start[size_t(j)]; k < m.a_start[size_t(j) + 1]; ++k)
      act[size_t(m.a_index[size_t(k)])] += m.a_value[size_t(k)] * x[size_t(j)];
  for (int i = 0; i < m.num_row; ++i) {
    viol = std::max(viol, (arm.rl[size_t(i)] - act[size_t(i)]) / std::max(1.0, std::fabs(arm.rl[size_t(i)])));
    viol = std::max(viol, (act[size_t(i)] - arm.ru[size_t(i)]) / std::max(1.0, std::fabs(arm.ru[size_t(i)])));
  }
  return viol;
}

int productPick(const Call& c, const std::vector<double>* x) {
  int best = -1;
  double bs = -1;
  for (const Cand& k : c.cand) {
    const double d = x && k.col >= 0 && size_t(k.col) < x->size() ? (*x)[size_t(k.col)] : k.dual;
    const double s = std::fabs(k.primal) * std::fabs(d);
    if (s > bs) {
      bs = s;
      best = k.pair;
    }
  }
  return best;
}

// run()'s solve sequence on one arm.  Edits are applied inside the timing.
void runCall(ArmLp& arm, const Call& c, CallOut& out, bool measureOnly) {
  LpSolverInterface& lp = *arm.lp;
  if (!measureOnly) out.inHash = basisHash(lp);
  std::vector<LpIndex> idx;
  std::vector<double> v1, v2;
  const double work0 = lp.effort();
  const auto t0 = std::chrono::steady_clock::now();
  if (!c.b.empty()) {
    idx.clear(); v1.clear(); v2.clear();
    for (const Edit& e : c.b) { idx.push_back(e.index); v1.push_back(e.a); v2.push_back(e.b); }
    lp.changeColBounds(LpIndex(idx.size()), idx.data(), v1.data(), v2.data());
  }
  if (!c.o.empty()) {
    idx.clear(); v1.clear();
    for (const Edit& e : c.o) { idx.push_back(e.index); v1.push_back(e.a); }
    lp.changeColCosts(LpIndex(idx.size()), idx.data(), v1.data());
  }
  if (!c.r.empty()) {
    idx.clear(); v1.clear(); v2.clear();
    for (const Edit& e : c.r) { idx.push_back(e.index); v1.push_back(e.a); v2.push_back(e.b); }
    lp.changeRowBounds(LpIndex(idx.size()), idx.data(), v1.data(), v2.data());
  }
  LpSolveRequest req;
  req.hints = kLpHintBilevelCleanup;
  LpSolveResult res;
  int solves = 0;
  long long iters = 0;
  req.start = LpStart::kWarm;
  lp.solve(req, res);
  ++solves;
  iters += std::max<LpCount>(0, res.simplex_iterations);
  LpReturn rs = LpReturn::kOk;
  if (res.status != LpStatus::kOptimal) {
    req.start = LpStart::kCold;
    rs = lp.solve(req, res);
    ++solves;
    iters += std::max<LpCount>(0, res.simplex_iterations);
  }
  const LpStatus stReal = res.status;
  int result = 0;
  bool probed = false;
  LpSolveResult probeRes;
  if (rs != LpReturn::kError) {
    if (stReal == LpStatus::kOptimal) {
      result = 1;
    } else if (stReal == LpStatus::kInfeasible) {
      if (arm.model->selfContained) {
        result = 2;
      } else if ((int)arm.model->mixed.size() < arm.model->m) {
        for (int r : arm.model->mixed) {
          const LpIndex ri = r;
          const double lo = -kLpInf, up = kLpInf;
          lp.changeRowBounds(1, &ri, &lo, &up);
        }
        req.start = LpStart::kCold;
        const LpReturn ps = lp.solve(req, probeRes);
        ++solves;
        iters += std::max<LpCount>(0, probeRes.simplex_iterations);
        probed = true;
        if (ps != LpReturn::kError && probeRes.status == LpStatus::kInfeasible) result = 2;
      }
    }
  }
  const auto t1 = std::chrono::steady_clock::now();
  const double us = std::chrono::duration<double, std::micro>(t1 - t0).count();
  out.us = std::min(out.us, us);
  // mirrors of the captured LP (after the edits)
  for (const Edit& e : c.b) { arm.cl[size_t(e.index)] = e.a; arm.cu[size_t(e.index)] = e.b; }
  for (const Edit& e : c.r) { arm.rl[size_t(e.index)] = e.a; arm.ru[size_t(e.index)] = e.b; }
  if (measureOnly) {
    if (probed) {
      for (int r : arm.model->mixed) {
        const LpIndex ri = r;
        lp.changeRowBounds(1, &ri, &arm.rl[size_t(r)], &arm.ru[size_t(r)]);
      }
    }
    return;
  }
  out.work = lp.effort() - work0;
  out.result = result;
  out.finalStatus = int(res.status);
  out.solves = solves;
  out.iterations = iters;
  if (result == 1) {
    out.objective = res.objective;
    const std::vector<double> x = lp.colValues();
    out.maxViol = maxViolation(arm, x);
    out.pick = productPick(c, &x);
  } else {
    out.pick = productPick(c, nullptr);
  }
  if (result == 2) {
    // The certificate of the solve that proved it (probe: rows freed).
    bool has = false;
    LpSparseVector y;
    lp.getFarkasRay(has, y);
    if (probed) {
      std::vector<double> rl = arm.rl, ru = arm.ru;
      for (int r : arm.model->mixed) { arm.rl[size_t(r)] = -kLpInf; arm.ru[size_t(r)] = kLpInf; }
      out.farkas = has && verifyFarkas(arm, y) ? 1 : 0;
      arm.rl = rl;
      arm.ru = ru;
    } else {
      out.farkas = has && verifyFarkas(arm, y) ? 1 : 0;
    }
  }
  if (probed) {
    for (int r : arm.model->mixed) {
      const LpIndex ri = r;
      lp.changeRowBounds(1, &ri, &arm.rl[size_t(r)], &arm.ru[size_t(r)]);
    }
  }
}

struct ArmRun {
  std::string name;
  bool pin = false;
  std::vector<CallOut> out;
  HighsLpBackend::PinCleanupStats lane;
  pinlp::Counters ds;
};

void runArm(ArmRun& arm, const std::vector<Model>& models, const std::vector<Call>& calls,
            const std::vector<Event>& events, size_t maxCalls, int reps) {
  arm.out.assign(calls.size(), CallOut());
  for (int rep = 0; rep < reps; ++rep) {
    std::vector<ArmLp> lps;
    auto armOf = [&](int wid) -> ArmLp& {
      if (size_t(wid) >= lps.size()) lps.resize(size_t(wid) + 1);
      return lps[size_t(wid)];
    };
    auto harvest = [&](ArmLp& a) {
      if (!a.lp || rep != 0) return;
      const HighsLpBackend* h = HighsLpBackend::from(a.lp.get());
      const auto& s = h->pinCleanupStats();
      arm.lane.solves += s.solves; arm.lane.warm += s.warm; arm.lane.cold += s.cold;
      arm.lane.answered += s.answered; arm.lane.fallbacks += s.fallbacks;
      arm.lane.not_shaped += s.not_shaped; arm.lane.full_edits += s.full_edits;
      arm.lane.iterations += s.iterations; arm.lane.primal_iterations += s.primal_iterations;
      arm.lane.seconds += s.seconds; arm.lane.fallback_seconds += s.fallback_seconds;
      for (int i = 0; i < 8; ++i) arm.lane.status[i] += s.status[i];
      for (int i = 0; i < 16; ++i) arm.lane.unreliable[i] += s.unreliable[i];
      for (int i = 0; i < 12; ++i) arm.lane.fallback_status[i] += s.fallback_status[i];
      if (const pinlp::DualSimplex* ds = h->pinCleanupEngine()) {
        const pinlp::Counters& c = ds->counters();
        arm.ds.solves += c.solves; arm.ds.coldSolves += c.coldSolves; arm.ds.warmSolves += c.warmSolves;
        arm.ds.zeroPivotSolves += c.zeroPivotSolves; arm.ds.iterations += c.iterations;
        arm.ds.primalEntries += c.primalEntries; arm.ds.primalRuns += c.primalRuns;
        arm.ds.primalPhase2Iterations += c.primalPhase2Iterations;
        arm.ds.costEditSolves += c.costEditSolves; arm.ds.refactors += c.refactors;
        arm.ds.costShifts += c.costShifts; arm.ds.primalCleanups += c.primalCleanups;
        arm.ds.boundPerturbations += c.boundPerturbations; arm.ds.unboundedClaims += c.unboundedClaims;
      }
    };
    size_t done = 0;
    for (const Event& ev : events) {
      if (ev.model) {
        const Model& m = models[ev.index];
        ArmLp& a = armOf(m.wid);
        harvest(a);
        a = ArmLp();
        if (!buildArm(a, m, arm.pin)) {
          std::fprintf(stderr, "arm %s: model %zu refused\n", arm.name.c_str(), ev.index);
          std::exit(2);
        }
        continue;
      }
      if (done >= maxCalls) break;
      ++done;
      const Call& c = calls[ev.index];
      ArmLp& a = armOf(c.wid);
      if (!a.lp) continue;
      runCall(a, c, arm.out[ev.index], rep != 0);
    }
    for (ArmLp& a : lps) harvest(a);
  }
}

bool sameObjective(double a, double b) {
  return std::fabs(a - b) <= 1e-7 * std::max(1.0, std::fabs(b));
}

double median(std::vector<double> v) {
  if (v.empty()) return 0;
  std::sort(v.begin(), v.end());
  return v[v.size() / 2];
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    std::fprintf(stderr, "usage: %s FILE.trace [--cpu C] [--arms native,pin] [--reps R] [--tsv FILE] [--max-calls N]\n", argv[0]);
    return 1;
  }
  const char* path = argv[1];
  int cpu = -1, reps = 1;
  size_t maxCalls = size_t(-1);
  std::string arms = "native,pin", tsv;
  for (int a = 2; a < argc; ++a) {
    const std::string k = argv[a];
    if (k == "--cpu" && a + 1 < argc) cpu = std::atoi(argv[++a]);
    else if (k == "--arms" && a + 1 < argc) arms = argv[++a];
    else if (k == "--reps" && a + 1 < argc) reps = std::max(1, std::atoi(argv[++a]));
    else if (k == "--tsv" && a + 1 < argc) tsv = argv[++a];
    else if (k == "--max-calls" && a + 1 < argc) maxCalls = size_t(std::atoll(argv[++a]));
  }
  if (cpu >= 0) {
    cpu_set_t set;
    CPU_ZERO(&set);
    CPU_SET(cpu, &set);
    sched_setaffinity(0, sizeof(set), &set);
  }
  std::vector<Model> models;
  std::vector<Call> calls;
  std::vector<Event> events;
  if (!readTrace(path, models, calls, events)) {
    std::fprintf(stderr, "cannot read %s\n", path);
    return 1;
  }
  const size_t ncalls = std::min(calls.size(), maxCalls);
  std::printf("trace %s: models=%zu calls=%zu", path, models.size(), calls.size());
  if (!models.empty())
    std::printf(" (n=%d m=%d mixed=%zu selfcontained=%d)", models[0].n, models[0].m,
                models[0].mixed.size(), int(models[0].selfContained));
  std::printf("\n");

  std::vector<ArmRun> runs;
  if (arms.find("native") != std::string::npos) { runs.emplace_back(); runs.back().name = "native"; }
  if (arms.find("pin") != std::string::npos) { runs.emplace_back(); runs.back().name = "pin"; runs.back().pin = true; }
  for (ArmRun& r : runs) runArm(r, models, calls, events, ncalls, reps);

  for (const ArmRun& r : runs) {
    long long cnt[3] = {0, 0, 0}, it = 0, farkasOk = 0, farkasBad = 0, viol = 0;
    double us = 0, work = 0, maxViol = 0;
    std::vector<double> usv;
    for (size_t i = 0; i < ncalls; ++i) {
      const CallOut& o = r.out[i];
      ++cnt[o.result];
      it += o.iterations;
      us += o.us;
      usv.push_back(o.us);
      work += o.work;
      if (o.result == 2) (o.farkas == 1 ? farkasOk : farkasBad)++;
      if (o.result == 1) {
        maxViol = std::max(maxViol, o.maxViol);
        if (o.maxViol > 1e-6) ++viol;
      }
    }
    std::printf("arm %-6s calls=%zu cleaned=%lld fallback=%lld prune=%lld iters=%lld it/call=%.2f us/call=%.1f median=%.1f work/call=%.0f prune_farkas=%lld/%lld cleaned_viol>1e-6=%lld max_viol=%.2e\n",
                r.name.c_str(), ncalls, cnt[1], cnt[0], cnt[2], it, ncalls ? double(it) / ncalls : 0,
                ncalls ? us / ncalls : 0, median(usv), ncalls ? work / ncalls : 0, farkasOk,
                farkasOk + farkasBad, viol, maxViol);
    if (r.pin) {
      const auto& s = r.lane;
      std::printf("  lane solves=%lld warm=%lld cold=%lld answered=%lld fallbacks=%lld not_shaped=%lld full_edits=%lld status=opt:%lld,cutoff:%lld,infeas:%lld,iterlim:%lld,timelim:%lld,unreliable:%lld,unbounded:%lld unreliable=",
                  (long long)s.solves, (long long)s.warm, (long long)s.cold, (long long)s.answered,
                  (long long)s.fallbacks, (long long)s.not_shaped, (long long)s.full_edits,
                  (long long)s.status[1], (long long)s.status[2], (long long)s.status[3],
                  (long long)s.status[4], (long long)s.status[5], (long long)s.status[6],
                  (long long)s.status[7]);
      for (int i = 1; i < int(pinlp::PinDecline::kCount); ++i)
        if (s.unreliable[i]) std::printf("%s:%lld,", pinlp::pinDeclineName(pinlp::PinDecline(i)), (long long)s.unreliable[i]);
      std::printf(" fallback_native=opt:%lld,infeas:%lld\n", (long long)s.fallback_status[int(LpStatus::kOptimal)],
                  (long long)s.fallback_status[int(LpStatus::kInfeasible)]);
      const auto& d = r.ds;
      std::printf("  engine solves=%lld cold=%lld warm=%lld zero_pivot=%lld iters=%lld primal_entries=%lld primal_runs=%lld primal_iters=%lld cost_edit_solves=%lld refactors=%lld shifts=%lld primal_cleanups=%lld bound_perturb=%lld unbounded=%lld\n",
                  (long long)d.solves, (long long)d.coldSolves, (long long)d.warmSolves,
                  (long long)d.zeroPivotSolves, (long long)d.iterations, (long long)d.primalEntries,
                  (long long)d.primalRuns, (long long)d.primalPhase2Iterations,
                  (long long)d.costEditSolves, (long long)d.refactors, (long long)d.costShifts,
                  (long long)d.primalCleanups, (long long)d.boundPerturbations,
                  (long long)d.unboundedClaims);
    }
  }
  // G0: native arm vs the capture.
  const ArmRun* nat = nullptr;
  const ArmRun* pin = nullptr;
  for (const ArmRun& r : runs) (r.pin ? pin : nat) = &r;
  if (nat) {
    long long outcome = 0, obj = 0, objN = 0, hash = 0, pick = 0, pickN = 0;
    double capUs = 0;
    long long capIt = 0;
    for (size_t i = 0; i < ncalls; ++i) {
      const Call& c = calls[i];
      const CallOut& o = nat->out[i];
      if (o.result == c.result) ++outcome;
      if (c.hash == o.inHash) ++hash;
      double capObj = std::nan("");
      for (const Solve& s : c.solves) {
        capUs += s.ns * 1e-3;
        capIt += std::max(0LL, s.iterations);
        if (s.kind != 'p' && s.status == int(LpStatus::kOptimal)) capObj = s.objective;
      }
      if (c.result == 1 && o.result == 1) {
        ++objN;
        if (sameObjective(o.objective, capObj)) ++obj;
        std::vector<double> x;  // the captured cleaned values, by candidate
        int best = -1;
        double bs = -1;
        for (size_t k = 0; k < c.cand.size(); ++k) {
          const double d = c.cand[k].col >= 0 ? c.cleaned[k] : c.cand[k].dual;
          const double s = std::fabs(c.cand[k].primal) * std::fabs(d);
          if (s > bs) { bs = s; best = c.cand[k].pair; }
        }
        ++pickN;
        if (best == o.pick) ++pick;
      }
    }
    std::printf("G0 native-vs-capture: outcome %lld/%zu (%.3f%%) objective %lld/%lld basis_hash %lld/%zu pick %lld/%lld; captured solve us/call=%.1f it/call=%.2f\n",
                outcome, ncalls, ncalls ? 100.0 * outcome / ncalls : 0, obj, objN, hash, ncalls,
                pick, pickN, ncalls ? capUs / ncalls : 0, ncalls ? double(capIt) / ncalls : 0);
  }
  if (nat && pin) {
    long long agree = 0, objDis = 0, objN = 0, falsePrune = 0, missedPrune = 0, pick = 0, pickN = 0;
    long long pinOnlyClean = 0, natOnlyClean = 0;
    std::vector<double> ratio;
    int shown = 0;
    for (size_t i = 0; i < ncalls; ++i) {
      const CallOut& a = nat->out[i];
      const CallOut& b = pin->out[i];
      if (a.result == b.result) ++agree;
      if (b.result == 2 && a.result != 2) ++falsePrune;
      if (a.result == 2 && b.result != 2) ++missedPrune;
      if (b.result == 1 && a.result != 1) ++pinOnlyClean;
      if (a.result == 1 && b.result != 1) ++natOnlyClean;
      if (a.result == 1 && b.result == 1) {
        ++objN;
        if (!sameObjective(b.objective, a.objective)) {
          ++objDis;
          if (shown++ < 10)
            std::printf("  objective disagreement call %zu: native %.12g pin %.12g\n", i, a.objective, b.objective);
        }
        ++pickN;
        if (a.pick == b.pick) ++pick;
      }
    }
    double usA = 0, usB = 0;
    for (size_t i = 0; i < ncalls; ++i) { usA += nat->out[i].us; usB += pin->out[i].us; }
    std::printf("PIN-vs-NATIVE: outcome %lld/%zu objective_disagree %lld/%lld false_prune %lld missed_prune %lld pin_only_cleaned %lld native_only_cleaned %lld pick %lld/%lld (%.1f%%) us/call %.1f vs %.1f ratio %.3f\n",
                agree, ncalls, objDis, objN, falsePrune, missedPrune, pinOnlyClean, natOnlyClean,
                pick, pickN, pickN ? 100.0 * pick / pickN : 0, ncalls ? usB / ncalls : 0,
                ncalls ? usA / ncalls : 0, usA > 0 ? usB / usA : 0);
  }
  if (!tsv.empty()) {
    FILE* f = std::fopen(tsv.c_str(), "w");
    if (f) {
      std::fprintf(f, "call\twid\tid\tparent\tdepth\tcap_result\tcap_it");
      for (const ArmRun& r : runs)
        std::fprintf(f, "\t%s_result\t%s_status\t%s_obj\t%s_it\t%s_solves\t%s_us\t%s_work\t%s_pick",
                     r.name.c_str(), r.name.c_str(), r.name.c_str(), r.name.c_str(),
                     r.name.c_str(), r.name.c_str(), r.name.c_str(), r.name.c_str());
      std::fprintf(f, "\n");
      for (size_t i = 0; i < ncalls; ++i) {
        const Call& c = calls[i];
        long long capIt = 0;
        for (const Solve& s : c.solves) capIt += std::max(0LL, s.iterations);
        std::fprintf(f, "%zu\t%d\t%lld\t%lld\t%d\t%d\t%lld", i, c.wid, c.id, c.parent, c.depth,
                     c.result, capIt);
        for (const ArmRun& r : runs) {
          const CallOut& o = r.out[i];
          std::fprintf(f, "\t%d\t%d\t%.12g\t%lld\t%d\t%.2f\t%.0f\t%d", o.result, o.finalStatus,
                       o.objective, o.iterations, o.solves, o.us, o.work, o.pick);
        }
        std::fprintf(f, "\n");
      }
      std::fclose(f);
    }
  }
  return 0;
}
