/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "mip/HighsBnbAnatomy.h"

#include <chrono>
#include <cstdio>
#include <cstdlib>

#if defined(__x86_64__) || defined(_M_X64)
#include <x86intrin.h>
static inline uint64_t anatomyCycles() { return __rdtsc(); }
#else
static inline uint64_t anatomyCycles() {
  return (uint64_t)std::chrono::steady_clock::now().time_since_epoch().count();
}
#endif

namespace bnb_anatomy {
namespace {

const char* const kNames[kNumBuckets] = {
    "outside",      "driver",       "queue",      "eval",
    "entry_prop",   "node_lp",      "redcost",    "probe_scan",
    "probe_tier1",  "probe_chg",    "probe_shallow", "probe_deep",
    "probe_undo",   "probe_pins",   "probe_other", "branch",
    "branch_select", "cleanup",     "face",       "branch_child",
    "sepa",         "prune",        "plunge",     "heur",
    "backtrack",    "prop_scan",    "prop_apply", "prop_other",
    "probe_prop_scan", "probe_prop_apply", "probe_prop_other", "act_main", "act_obj", "act_pools", "chg_rest", "dochg_rest"};

struct State {
  uint64_t cycles[kNumBuckets] = {};
  uint64_t calls[kNumBuckets] = {};
  int stack[64];
  int depth = 0;
  int cur = kOutside;
  uint64_t last = 0;
  bool started = false;
  uint64_t c0 = 0;
  std::chrono::steady_clock::time_point t0;
  ~State() {
    if (!started) return;
    const uint64_t c1 = anatomyCycles();
    const double secs =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
            .count();
    const double per = c1 > c0 ? secs / (double)(c1 - c0) : 0.0;
    cycles[cur] += c1 - last;
    double inside = 0.0;
    for (int b = 1; b < kNumBuckets; ++b) inside += per * (double)cycles[b];
    fprintf(stderr, "[bnb-anatomy] tree %.4f s\n", inside);
    for (int b = 0; b < kNumBuckets; ++b)
      fprintf(stderr, "[bnb-anatomy] %s %.4f s calls %llu\n", kNames[b],
              per * (double)cycles[b], (unsigned long long)calls[b]);
  }
};

State& state() {
  static State s;
  return s;
}

}  // namespace

bool enabled() {
  static const bool on = [] {
    const char* v = std::getenv("HBS_BNB_ANATOMY");
    return v && *v && *v != '0';
  }();
  return on;
}

void enter(Bucket b) {
  State& s = state();
  const uint64_t now = anatomyCycles();
  if (!s.started) {
    s.started = true;
    s.c0 = now;
    s.t0 = std::chrono::steady_clock::now();
    s.last = now;
  }
  s.cycles[s.cur] += now - s.last;
  s.last = now;
  if (s.depth < 64) s.stack[s.depth] = s.cur;
  ++s.depth;
  s.cur = b;
  ++s.calls[b];
}

void enterProp(Bucket b) {
  const int c = state().cur;
  const bool in_probe = (c >= kProbeScan && c <= kProbeOther) ||
                        (c >= kProbePropScan && c <= kProbePropOther);
  if (in_probe) b = (Bucket)(b - kPropScan + kProbePropScan);
  enter(b);
}

void leave() {
  State& s = state();
  const uint64_t now = anatomyCycles();
  s.cycles[s.cur] += now - s.last;
  s.last = now;
  --s.depth;
  s.cur = s.depth < 64 ? s.stack[s.depth] : kDriver;
}

}  // namespace bnb_anatomy
