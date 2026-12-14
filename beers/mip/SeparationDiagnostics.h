/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/mip/SeparationDiagnostics.h
 * @brief The env-gated statistics of the complementarity cut separator and
 * of the node separation rounds, held once per MIP solve.
 *
 * The separator and the separation loop increment the members; the solve's
 * report (HighsMipSolver::reportSolveDiagnostics) prints them to stderr.  No
 * decision reads them.  A solve's sub-MIPs count into the object of the
 * solve that started them (HighsMipSolver::separation_diagnostics_), so one
 * solve prints one block.
 *
 * Threads: the tree workers and their sub-MIPs separate concurrently.  The
 * atomic members are written without further protection; CutDiag's plain
 * fields are written under the separator's diagnostic mutex, which
 * serialises separation while CutDiag or GlobalizeStats is enabled (see
 * ComplementarityCuts::separateLpSolution).
 */
#ifndef BEERS_MIP_SEPARATION_DIAGNOSTICS_H_
#define BEERS_MIP_SEPARATION_DIAGNOSTICS_H_

#include <atomic>
#include <cstdlib>

namespace beers {
namespace mip {

// BEERS_CUT_DIAG=1: where the cut depth goes.
struct CutDiag {
  const bool enabled = std::getenv("BEERS_CUT_DIAG") != nullptr;
  // apex-shift composition
  long shift_cols = 0, shift_rows = 0;
  double shift_col_abs = 0.0, shift_row_abs = 0.0;
  long shift_lambda_cols = 0;
  double shift_lambda_abs = 0.0;
  long shift_side_flip = 0;      // entities where minshift would pick the
                                 // other side than the status rule
  double shift_flip_saved = 0.0; // |delta| avoided by those
  // margin outcome of the shift
  long g_attempt = 0, g_dead_s = 0, g_dead_l = 0;
  double g_absdvs = 0.0, g_absdvl = 0.0;
  // per-cut geometry (local winning cuts)
  long cuts = 0, bind_l = 0, bind_s = 0, argmin_col_upper = 0,
       argmin_col_lower = 0, argmin_row = 0, argmin_is_lambda = 0;
  double sum_ratio = 0.0;  // min_t / min(s*, l*)
  double sum_mint = 0.0, sum_minmarg = 0.0, sum_score = 0.0;
  // build failures
  long f_needzero = 0, f_minstep = 0, f_dyn = 0, f_viol = 0, f_empty = 0;
  // Abandoned because a coefficient on a free column is not a double.
  long f_unpayable = 0;
  // Abandoned because an entity's rate could not be certified negligible
  // over its full reachable range (see rayStep).
  long f_widerisk = 0;
  // Rays whose rate the margin-scaled eps floor would have written off but
  // the range-aware rule binds -- each of these is a cut the pre-fix code
  // would have published unsoundly.
  long g_eps_rescued = 0;
  void report() const;
};

// TEMPORARY INSTRUMENTATION (BEERS_CANDSTAT=1): node-cut candidate accounting.
// Counts, per non-root separation call in the MAIN solve only (sub-MIPs are
// excluded), how many violated pairs existed, how many candidates were
// actually built, how many the greedy selection accepted, and why the rest
// were dropped.
struct CandStat {
  const bool enabled = std::getenv("BEERS_CANDSTAT") != nullptr;
  std::atomic<long> calls{0}, viol{0}, cand_limit{0}, built{0}, accepted{0},
      rej_par{0}, hit_limit{0}, viol_gt_limit{0}, sub_calls{0}, sub_built{0},
      sub_accepted{0};
  void report() const;
};

// Node-cut per-depth accounting.
//
// BEERS_DEPTHSTAT=1 prints, per log2 depth bucket (depthBucket in
// SeparationHelpers.h), how many node separation calls happened and how
// many cuts they accepted.
struct CutDepthStat {
  const bool enabled = std::getenv("BEERS_DEPTHSTAT") != nullptr;
  std::atomic<long> calls[13];
  std::atomic<long> cuts[13];
  CutDepthStat() {
    for (int i = 0; i < 13; ++i) {
      calls[i].store(0);
      cuts[i].store(0);
    }
  }
  void report() const;
};

// BEERS_FLOORSTAT=1: the add-time efficacy floor on the node cut path
// (kNodeCutMinScoreFactor in ComplementarityCuts.cpp).
struct FloorStat {
  const bool enabled = std::getenv("BEERS_FLOORSTAT") != nullptr;
  std::atomic<long> rounds{0}, cand{0}, passed{0}, tightened{0};
  void report() const;
};

// BEERS_COMPL_GLOBAL_STATS=1: outcome counts of node-cut globalization
// attempts.  Atomic: the increments run unconditionally (only the print is
// env-gated) and separation runs in parallel MIP workers.
struct GlobalizeStats {
  std::atomic<long> attempts{0}, pooled{0}, margin_dead{0}, build_dead{0},
      score_dead{0}, bpc{0};
  // Why a violated pair produced NO bound-product cut (same env gate).  The
  // family is emitted only where BOTH pair sides carry a finite globally
  // valid bound, so "which filter ate them" is the first question whenever a
  // family reports zero of them.
  std::atomic<long> bpc_pass_blocked{0},  // whole pass skipped: pool too full
      bpc_pass_run{0}, bpc_seen{0},       // violated pairs offered to the pass
      bpc_no_lub{0},                      // lambda side has no finite ub
      bpc_no_sub{0},                      // s side residual ub is infinite
      bpc_not_viol{0},                    // finite both sides, but not cut off
      bpc_throttled{0},                   // same bound level as last emission
      bpc_dynamism{0},                    // rejected by the dynamism screen
      bpc_unpayable{0};  // a coefficient on a free column is not a double
  const bool enabled = std::getenv("BEERS_COMPL_GLOBAL_STATS") != nullptr;
  void report() const;
};

// TEMPORARY INSTRUMENTATION (BEERS_DEPTHSTAT=1): where in the tree do node
// separation rounds happen, and where do they actually lift the node LP
// bound?  Bucketed by log2(depth).  Counts main-solve node rounds only.
struct DepthStat {
  const bool enabled = std::getenv("BEERS_DEPTHSTAT") != nullptr;
  std::atomic<long> rounds[13];
  std::atomic<long> improving[13];
  std::atomic<long> maxdepth{0};
  // Round-loop shape: how many separate() calls and how many of them ran
  // more than one separationRound.
  std::atomic<long> calls{0}, multi{0}, looprounds{0};
  DepthStat() {
    for (int i = 0; i < 13; ++i) {
      rounds[i].store(0);
      improving[i].store(0);
    }
  }
  void report() const;
};

struct SeparationDiagnostics {
  CutDiag cut;              // ComplementarityCuts
  CandStat candidates;      // ComplementarityCuts
  CutDepthStat cut_depth;   // ComplementarityCuts
  FloorStat floor;          // ComplementarityCuts
  GlobalizeStats globalize; // ComplementarityCuts
  DepthStat round_depth;    // HighsSeparation::separate / separationRound
  // Prints every enabled member to stderr: the separation-round depth
  // statistics first, then globalization, floor, cut depth, candidates and
  // the cut diagnostics.
  void report() const;
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_SEPARATION_DIAGNOSTICS_H_
