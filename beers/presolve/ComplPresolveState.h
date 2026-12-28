// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/**@file beers/presolve/ComplPresolveState.h
 * @brief The state of one presolve run (one Presolver object) that only the
 * complementarity presolve reads and writes: the progress of the last
 * tighten call, the dry-out latch of its scratch FBBT pass, the free-dual
 * mask, the reused per-call scratch, and the redundancy release's memo.
 *
 * It lives as long as the Presolver that owns it; a MIP restart runs a
 * fresh Presolver, so it starts with fresh state.  The reset points are the
 * owner's: okSetInput (latch, mask), fastPresolveLoop (progress), the
 * index remap of shrinkProblem and the pair drop (memo).
 */
#ifndef BEERS_PRESOLVE_COMPL_PRESOLVE_STATE_H_
#define BEERS_PRESOLVE_COMPL_PRESOLVE_STATE_H_

#include <cstddef>
#include <cstdint>
#include <unordered_map>
#include <vector>

#include "util/HighsInt.h"

namespace presolve {

// Scratch (never committed) bound state of complementarityBoundTighten's
// C2 scratch fixpoint FBBT pass: filled by complScratchFbbt, read only by
// the certificate tests of the same tighten call.  `valid` stays false
// when the pass did not run (K == 0, dry-out latch set, or over budget).
struct ComplScratchBounds {
  bool valid = false;
  // scratch column bounds over ALL non-deleted columns, members included
  std::vector<double> lb, ub;
  // What rounding can have added to each finite bound: the true bound is at
  // least lb - lbErr and at most ub + ubErr.  The certificate tests read the
  // bounds with it.  lb and ub stay as computed, since the finite upper
  // bounds of the duals are committed as they are (kComplMemberUbCap).
  std::vector<double> lbErr, ubErr;
  // Finite-part activity sums per row and the number of infinite
  // contributors per side (standard n_inf trick, so a column whose own
  // contribution is the only infinite one still gets a finite residual
  // and a single infinite bound does not poison the whole row).
  std::vector<double> actLo, actHi;
  // The same for the activity sums.
  std::vector<double> actLoErr, actHiErr;
  std::vector<HighsInt> nInfLo, nInfHi;
};

// --- C5 (complRedundancyRelease) dirty-set memo -------------------------
// The redundancy certificate of a pair reads ONLY: lambda's own column
// state and pair role ("level 1"), plus, for each row lambda appears in,
// that row's bounds/size/member flag and the state of the other columns in
// it ("level 2").  Nothing else can change a DECLINE into a release.  The
// memo below records a decline together with a hash of its level-1 inputs
// and the pass it was taken at; on the next pass the certificate is
// re-derived only when that hash moved or one of lambda's rows was touched
// since.  Only DECLINES are memoized, so a (2^-64) hash collision can at
// worst cost a release, never invent one.
//
// Level-2 dirt is carried by rowTouch (stamped from markChangedRow
// and the raw matrix edits) plus a deferred column channel: a column whose
// own state changed marks every row it appears in at the next pass start
// (a colsize/cost/integrality change is not otherwise announced to the
// rows that read it).  Declines that reached the HELPER arm read rows
// outside this neighbourhood and are deliberately not memoized.
struct ComplRedundancyMemo {
  std::vector<uint64_t> hash;
  std::vector<int64_t> pass;
  std::vector<int64_t> rowTouch;
  std::vector<uint8_t> colDirty;
  std::vector<HighsInt> dirtyCols;
  int64_t passCounter = 0;
  // dense per-column pair-role counts (replace the per-call hash containers)
  std::vector<HighsInt> secondCount;
  std::vector<uint8_t> isFirst;

  void touchRow(HighsInt row) {
    if (static_cast<size_t>(row) < rowTouch.size()) rowTouch[row] = passCounter;
  }
  void touchCol(HighsInt col) {
    if (static_cast<size_t>(col) < colDirty.size() && !colDirty[col]) {
      colDirty[col] = 1;
      dirtyCols.push_back(col);
    }
  }
  // Drop every memo: index remaps (shrinkProblem) and membership rebuilds
  // invalidate the per-index state wholesale.  The arrays are re-sized and
  // re-seeded by the next complRedundancyRelease pass.
  void invalidate() {
    hash.clear();
    pass.clear();
    rowTouch.clear();
    colDirty.clear();
    dirtyCols.clear();
  }
};

struct ComplPresolveState {
  // progress made by the last complementarityBoundTighten call (bound
  // commits + released pairs); keeps fastPresolveLoop iterating so the
  // generic reductions and the complementarity reductions feed each other
  // even when the per-round deletion percentage is small
  HighsInt tightenProgress = 0;

  // Dry-out latch for the scratch FBBT pass of complementarityBoundTighten
  // (spec component C2): set once a scratch-equipped call fires no rule that
  // needed a scratch certificate, so the remaining tighten calls of this
  // presolve run skip the (potentially expensive, e.g. dense xu KKT) pass.
  // The certificates it would produce are monotone in the committed bounds,
  // so a pass that contributed nothing rarely pays on a re-run; a fresh
  // Presolver run (e.g. after a MIP restart) starts re-armed.
  bool fbbtDried = false;

  // ORIGINAL-space mask of BilevelAnnotations::follower_free_duals,
  // built in okSetInput(mipsolver) from orig_model_; empty = pass off.
  std::vector<uint8_t> freeDualOrig;

  // Reused per-call scratch of complementarityBoundTighten (rebuilt/cleared
  // at every call: the same semantics as function-local instances, kept
  // here to avoid the per-call allocations).
  ComplScratchBounds scratch;
  std::unordered_map<HighsInt, double> rowScaleCache;

  ComplRedundancyMemo redundancy;
};

}  // namespace presolve

#endif  // BEERS_PRESOLVE_COMPL_PRESOLVE_STATE_H_
