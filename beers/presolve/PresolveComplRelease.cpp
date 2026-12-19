/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HPresolve written for Beers: the releases of complementarity
// pairs (the vacuous-dual redundancy release, the release of resolved pairs
// and the drop of their flags) and the side tests they use.
#include "beers/presolve/HPresolve.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstring>
#include <functional>
#include <limits>
#include <unordered_map>
#include <unordered_set>

#include "../extern/pdqsort/pdqsort.h"
#include "beers/lp_data/Highs.h"
#include "beers/util/env_flag.hpp"
#include "beers/bnb/SdRootAggregate.h"
#include "io/HighsIO.h"
#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "lp_data/HighsLpUtils.h"
#include "lp_data/HighsSolution.h"
#include "mip/HighsCliqueTable.h"
#include "mip/HighsImplications.h"
#include "beers/bnb/HighsMipSolverData.h"
#include "mip/HighsObjectiveFunction.h"
#include "mip/MipTimer.h"
#include "beers/presolve/HighsPostsolveStack.h"
#include "util/HFactor.h"
#include "util/HighsCDouble.h"
#include "util/HighsIntegers.h"
#include "util/HighsLinearSumBounds.h"
#include "util/HighsMemoryAllocation.h"
#include "util/HighsSplay.h"
#include "util/HighsUtils.h"
#include "beers/presolve/PresolveTiming.h"
#include "beers/presolve/PresolveMembers.h"

using namespace beers::mip;

namespace presolve {

// bilevel_presolve_compl_redundancy (default ON since c5-redundancy-300):
// vacuous-dual pair redundancy release; off restores the pre-C5 behaviour
// for A/B.
//
// Evidence (434 curated, -t 300, -j 1, same binary with the gate toggled):
// 329 vs 328 solved, geomean 0.77 vs 0.78 at both shifts, 0 objective
// disagreements.  Fired on 40 instances, 36 timing-neutral; sorrell3
// 63.5->2.6s and 16.8->1.9s (all pairs released, reaching CPLEX's reduced
// model size), n3seq24_0_100 newly solved.  One known regression:
// cvs16r128-89_0_100 0.5->2.0s, where only 16 of 4,633 pairs are
// certifiable and the certificate scan repeats every fastPresolveLoop
// iteration -- the fix is a dirty-set scan (re-examine only pairs whose
// lambda column/rows changed), NOT a dry-pass latch, which would forfeit
// releases that later bound commits make certifiable.

// Vacuous-dual redundancy release (bilevel_presolve_compl_redundancy, default ON).
//
// CERTIFICATE.  A pair (s, lambda) -- column- or row-based -- is released by
// fixing lambda := 0 when every feasible point P of the CURRENT
// pair-constrained model maps to a feasible point P' with identical values
// on every column except lambda, an optional free helper column z, and one
// designated cost-0 column-singleton absorber w per equality row, such that
// P' has lambda = 0.  Since none of the moved columns carries objective
// cost, P' has the SAME objective value; since lambda = 0 satisfies the
// pair's product trivially and no other pair's member moves, P' satisfies
// every pair; and because P' is primal feasible + dual feasible + fully
// complementary, it is a genuine KKT point -- strong duality holds at P',
// so every SD-derived downstream certificate (lin_sd row, OE rows, z-free
// SD-template cuts) remains valid at P'.  Fixing lambda's upper bound to 0
// therefore preserves the optimal value and at least one optimal solution.
//
// The map is  lambda -> 0,  z -> z - t*lambda  (t >= 0 chosen below), and
// per absorbed equality row w := (rhs - rest)/a_w.  Feasibility of P' is
// certified row-by-row over the union of lambda's and z's rows:
//
//  1. ABSORBED equality row: the row contains a cost-0, continuous,
//     non-member column singleton w whose forced value (rhs - rest)/a_w is
//     interval-certified inside w's bounds over the hard boxes of ALL other
//     columns (margin: complCertMargin/|a_w|).  The row stays satisfied
//     with unchanged activity for ANY values of the other columns --
//     including the mapped ones -- so it is member-safe.  When w itself is
//     FREE the containment test passes unconditionally (a free singleton
//     absorbs anything -- sound); a free NON-singleton column elsewhere in
//     the row makes the residual interval infinite and the test declines,
//     unless a free w covers it (also sound, same absorber argument).
//  2. TWIN-EXEMPT one-sided inequality: another one-sided row K of lambda's
//     column has, after normalizing both rows to <=-form, identical
//     coefficients on every column except lambda (exact fp equality; the
//     rows come from the same generator) and rhs_K <= rhs_E.  At the mapped
//     point lambda = 0, so act(E) = act(K) + (aE - aK)*0 = act(K) <= rhs_K
//     <= rhs_E: E is satisfied whenever K is.  K itself stays in the
//     direction system (3.), so this cannot chain through an unenforced row.
//  3. DIRECTION one-sided inequality (normalized to <=-form, coefficients
//     a'_lam, a'_z): the per-unit activity change is c0 + c1*t with
//     c0 = -a'_lam, c1 = -a'_z, and the certificate demands c0 + c1*t <= 0,
//     i.e. the row only relaxes along the map.  All such conditions are
//     one-sided linear constraints on t; the release fires iff their
//     intersection with t >= 0 is nonempty.  Rows whose activity changes
//     must not be complementarity member rows (their residual feeds another
//     pair) -- absorbed rows are exempt from that requirement because their
//     activity is invariant.
//
// Numerics: the t-conditions are evaluated in plain floating point; a
// binding condition (c0 + c1*t == 0 at the chosen t) can be off by sub-ulp
// rounding, orders of magnitude below primal_feastol.  This is the same
// class of honest, documented gap as the C2 scratch floor (see
// docs/propagation_hardening.md); everything interval-based (absorbers)
// carries the standard scale-aware margin.
//
// WHY the blanket dual-reduction ban (hasComplementarity()) does not apply:
// the generic dominated-column argument is blind to the pairs; this rule
// requires lambda to be the dual side of EXACTLY ONE pair, moves only
// non-member helper columns, and produces a mapped point that satisfies
// every pair -- the mapping preserves the complementarity-feasible set's
// optimal value by construction.
HPresolve::Result HPresolve::complRedundancyRelease(
    HighsPostsolveStack& postsolve_stack, size_t& numFixed) {
  if (!options->bilevel_presolve_compl_redundancy) return Result::kOk;
  // Off under the capacity guard (see capacityGuard()): the release keeps
  // SOME optimal point, and nothing shows that it keeps one at which the
  // representative follower dual of the lazy capacity cuts exists; the
  // helper and absorber columns it moves may be primal columns, so the kept
  // optimum may have a different primal part (issue #417,
  // docs/sd_capacity_bound.md, "The pair features next to the capacity
  // cut").
  if (capacityGuard()) return Result::kOk;
  ++complTiming.redundancyCalls;
  const double eps = primal_feastol;
  const double inf = kHighsInf;

  // Work caps: the certificate only pays on small dual columns; anything
  // bigger is skipped rather than half-checked.
  const HighsInt kMaxLamCol = 32;   // lambda / helper column length
  const HighsInt kMaxRowLen = 64;   // absorbed / twin / helper-scan row length
  const int kMaxHelpers = 4;        // helper candidates tried per lambda

  ComplRedundancyMemo& memo = complState_.redundancy;

  // lambda must be the dual (second) side of exactly one pair and never a
  // primal (first) side.  Dense per-column counts: the hash containers this
  // replaces were rebuilt from scratch on every pass, i.e. O(#pairs) hash
  // inserts per fastPresolveLoop iteration.
  std::vector<HighsInt>& secondCount = memo.secondCount;
  std::vector<uint8_t>& firstCols = memo.isFirst;
  secondCount.assign(model->num_col_, 0);
  firstCols.assign(model->num_col_, 0);
  // Range-guarded exactly like okSetInput's member-flag loops: these are
  // DENSE arrays indexed by raw pair column indices, so an out-of-range
  // index would be a silent heap write here (the unordered_map/set this
  // replaced merely stored a garbage key).  The codebase does not assume
  // pair indices are in range -- do not assume it here either.
  const HighsInt nCol = model->num_col_;
  auto validCol = [nCol](HighsInt c) { return c >= 0 && c < nCol; };
  for (const auto& pair : model->bilevel_.pairs) {
    if (validCol(pair.second)) ++secondCount[pair.second];
    if (validCol(pair.first)) firstCols[pair.first] = 1;
  }
  for (const auto& pair : model->bilevel_.row_pairs)
    if (validCol(pair.second)) ++secondCount[pair.second];

  // --- dirty-set bookkeeping (see the memo contract in ComplPresolveState.h)
  // Propagate the column channel first, stamped at the pass we are leaving,
  // then open the new pass: a memo taken at pass P is valid at pass P+1
  // exactly while every row of its lambda carries a touch stamp < P.
  if (memo.hash.size() != static_cast<size_t>(model->num_col_) ||
      memo.rowTouch.size() != static_cast<size_t>(model->num_row_)) {
    memo.hash.assign(model->num_col_, 0);
    memo.pass.assign(model->num_col_, -1);
    memo.colDirty.assign(model->num_col_, 0);
    memo.dirtyCols.clear();
    memo.rowTouch.assign(model->num_row_, memo.passCounter);
  }
  for (const HighsInt c : memo.dirtyCols) {
    memo.colDirty[c] = 0;
    for (HighsInt pos = colhead[c]; pos != -1; pos = Anext[pos])
      memo.rowTouch[Arow[pos]] = memo.passCounter;
  }
  memo.dirtyCols.clear();
  ++memo.passCounter;

  // Hash of the certificate's level-1 inputs (lambda's own column state, its
  // pair role, and the identity/coefficient/bounds/size/member flag of every
  // row it sits in).  Level-2 inputs are covered by memo.rowTouch.
  auto hashMix = [](uint64_t h, uint64_t v) {
    return h ^ (v + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2));
  };
  auto hashDbl = [&](uint64_t h, double d) {
    uint64_t u;
    std::memcpy(&u, &d, sizeof(u));
    return hashMix(h, u);
  };
  auto levelOneHash = [&](HighsInt lam) {
    uint64_t h = 0xcbf29ce484222325ULL;
    h = hashDbl(h, model->col_lower_[lam]);
    h = hashDbl(h, model->col_upper_[lam]);
    h = hashDbl(h, model->col_cost_[lam]);
    h = hashMix(h, static_cast<uint64_t>(
                       model->integrality_.empty()
                           ? 0
                           : static_cast<int>(model->integrality_[lam])));
    h = hashMix(h, static_cast<uint64_t>(colsize[lam]));
    h = hashMix(h, static_cast<uint64_t>(secondCount[lam]));
    h = hashMix(h, static_cast<uint64_t>(firstCols[lam]));
    for (HighsInt pos = colhead[lam]; pos != -1; pos = Anext[pos]) {
      const HighsInt row = Arow[pos];
      h = hashMix(h, static_cast<uint64_t>(row));
      h = hashDbl(h, Avalue[pos]);
      h = hashMix(h, static_cast<uint64_t>(rowDeleted[row] ? 1 : 0));
      h = hashDbl(h, model->row_lower_[row]);
      h = hashDbl(h, model->row_upper_[row]);
      h = hashMix(h, static_cast<uint64_t>(rowsize[row]));
      h = hashMix(h, static_cast<uint64_t>(isComplRow(row) ? 1 : 0));
    }
    return h;
  };

  std::unordered_map<HighsInt, double>& rowScaleCache =
      complState_.rowScaleCache;

  auto isContinuous = [&](HighsInt col) {
    return model->integrality_.empty() ||
           model->integrality_[col] == HighsVarType::kContinuous;
  };

  // One-sided-inequality normalization to <=-form.  Returns false for
  // equality/ranged rows.  sgn = +1 keeps the row, -1 negates it.
  auto normalizeIneq = [&](HighsInt row, double& sgn, double& rhs) {
    const double rl = model->row_lower_[row];
    const double ru = model->row_upper_[row];
    const bool hasLo = rl != -inf, hasUp = ru != inf;
    if (hasLo == hasUp) return false;  // equality/ranged or free row
    if (hasUp) {
      sgn = 1.0;
      rhs = ru;
    } else {
      sgn = -1.0;
      rhs = -rl;
    }
    return true;
  };

  // Absorber test for an equality row (rl == ru finite): some cost-0
  // continuous non-member column singleton w != lam whose forced value is
  // interval-contained in its bounds (margin complCertMargin/|a_w|).
  auto rowAbsorbable = [&](HighsInt row, HighsInt lam) {
    const double rl = model->row_lower_[row];
    if (rl != model->row_upper_[row] || rl == -inf || rl == inf) return false;
    if (rowsize[row] > kMaxRowLen) return false;
    for (const HighsSliceNonzero& nz : getRowVector(row)) {
      const HighsInt w = nz.index();
      if (w == lam) continue;
      if (colsize[w] != 1) continue;
      if (isComplMember(w)) continue;
      if (model->col_cost_[w] != 0.0) continue;
      if (!isContinuous(w)) continue;
      const double a = nz.value();
      if (a == 0.0) continue;
      const double resLo = impliedRowBounds.getResidualSumLowerOrig(row, w, a);
      const double resHi = impliedRowBounds.getResidualSumUpperOrig(row, w, a);
      double wlo, whi;
      if (a > 0) {
        wlo = resHi >= inf ? -inf : (rl - resHi) / a;
        whi = resLo <= -inf ? inf : (rl - resLo) / a;
      } else {
        wlo = resLo <= -inf ? -inf : (rl - resLo) / a;
        whi = resHi >= inf ? inf : (rl - resHi) / a;
      }
      const double m = complCertMargin(row, rowScaleCache) / std::fabs(a);
      const double wl = model->col_lower_[w], wu = model->col_upper_[w];
      const bool loOk = wl == -inf || (wlo > -inf && wlo >= wl + m);
      const bool hiOk = wu == inf || (whi < inf && whi <= wu - m);
      if (loOk && hiOk) return true;
    }
    return false;
  };

  // Classification of one of lambda's rows, normalized to <=-form.  The
  // scratch vectors live at call scope: they were function-local per lambda
  // and cost four heap allocations per certificate try (millions per pass on
  // pair-dense models).
  struct IneqRow {
    HighsInt row;
    double sgn;    // normalization to <=-form
    double rhs;    // normalized rhs
    double aLam;   // normalized lambda coefficient
    bool exempt;
  };
  std::vector<IneqRow> ineq;
  std::vector<const IneqRow*> kept;
  std::vector<const IneqRow*> blocked;
  std::vector<HighsInt> helpers;

  // The certificate proper: pure (reads only, commits nothing), so its
  // verdict is a function of the inputs the memo tracks.  `memoizable` is
  // cleared as soon as the evaluation reaches the helper arm, which reads
  // rows outside lambda's own neighbourhood.
  auto certify = [&](HighsInt lam, bool& memoizable) -> bool {
    // Classify lambda's rows.
    ineq.clear();
    for (HighsInt pos = colhead[lam]; pos != -1; pos = Anext[pos]) {
      const HighsInt row = Arow[pos];
      if (rowDeleted[row]) continue;
      if (model->row_lower_[row] == -inf && model->row_upper_[row] == inf)
        continue;  // free row constrains nothing
      double sgn, rhs;
      if (normalizeIneq(row, sgn, rhs)) {
        if (isComplRow(row)) return false;  // residual feeds a pair
        ineq.push_back({row, sgn, rhs, sgn * Avalue[pos], false});
      } else {
        // equality (or ranged, which rowAbsorbable rejects): must absorb
        if (!rowAbsorbable(row, lam)) return false;
      }
    }

    // Twin exemption: process in (rhs asc, aLam desc) order so every kept
    // row precedes the rows it can exempt (kept.rhs <= exempt.rhs) and the
    // kept representative of a twin group carries the weakest t-burden.
    std::sort(ineq.begin(), ineq.end(), [](const IneqRow& a, const IneqRow& b) {
      return a.rhs < b.rhs || (a.rhs == b.rhs && a.aLam > b.aLam);
    });
    auto twinOf = [&](const IneqRow& kept, const IneqRow& cand) {
      // identical normalized coefficients on every column except lam
      if (rowsize[kept.row] != rowsize[cand.row]) return false;
      if (rowsize[cand.row] > kMaxRowLen) return false;
      for (const HighsSliceNonzero& nz : getRowVector(cand.row)) {
        const HighsInt c = nz.index();
        if (c == lam) continue;
        const HighsInt kpos = findNonzero(kept.row, c);
        if (kpos == -1) return false;
        if (kept.sgn * Avalue[kpos] != cand.sgn * nz.value()) return false;
      }
      return true;
    };
    for (size_t i = 0; i < ineq.size(); ++i) {
      if (ineq[i].exempt) continue;
      for (size_t k = 0; k < i; ++k) {
        if (ineq[k].exempt) continue;
        if (ineq[k].rhs <= ineq[i].rhs && twinOf(ineq[k], ineq[i])) {
          ineq[i].exempt = true;
          break;
        }
      }
    }

    // Direction system.  First try without a helper (t irrelevant): every
    // kept row must have c0 = -aLam <= 0.
    kept.clear();
    blocked.clear();
    for (const IneqRow& r : ineq) {
      if (r.exempt) continue;
      kept.push_back(&r);
      if (-r.aLam > 0.0) blocked.push_back(&r);
    }
    bool certified = blocked.empty();

    if (!certified) {
      // Helper candidates: free, cost-0, continuous, non-member columns of
      // the blocked rows whose own rows are all one-sided non-member
      // inequalities.
      helpers.clear();
      for (size_t bi = 0; bi < blocked.size() && bi < 2; ++bi) {
        const HighsInt brow = blocked[bi]->row;
        if (rowsize[brow] > kMaxRowLen) continue;
        for (const HighsSliceNonzero& nz : getRowVector(brow)) {
          const HighsInt h = nz.index();
          if ((int)helpers.size() >= kMaxHelpers) break;
          if (h == lam || isComplMember(h)) continue;
          if (model->col_cost_[h] != 0.0) continue;
          if (!isContinuous(h)) continue;
          if (model->col_lower_[h] != -inf || model->col_upper_[h] != inf)
            continue;
          if (colsize[h] > kMaxLamCol) continue;
          if (std::find(helpers.begin(), helpers.end(), h) != helpers.end())
            continue;
          helpers.push_back(h);
        }
      }

      for (const HighsInt h : helpers) {
        // From here the certificate reads the helper's OWN rows, which are
        // not in lambda's tracked neighbourhood: the verdict must not be
        // memoized.
        memoizable = false;
        // z's own rows must all be one-sided non-member inequalities (an
        // equality containing the free z can never absorb it).
        bool hOk = true;
        for (HighsInt pos = colhead[h]; pos != -1 && hOk; pos = Anext[pos]) {
          const HighsInt row = Arow[pos];
          if (rowDeleted[row]) continue;
          if (model->row_lower_[row] == -inf && model->row_upper_[row] == inf)
            continue;  // free row constrains nothing
          double sgn, rhs;
          if (!normalizeIneq(row, sgn, rhs) || isComplRow(row)) hOk = false;
        }
        if (!hOk) continue;

        double tlo = 0.0, thi = inf;
        bool tInfeasible = false;
        auto addCond = [&](double c0, double c1) {
          // condition: c0 + c1 * t <= 0 over t in [tlo, thi]
          if (c1 == 0.0) {
            if (c0 > 0.0) tInfeasible = true;
          } else if (c1 < 0.0) {
            tlo = std::max(tlo, c0 / -c1);
          } else {
            thi = std::min(thi, -c0 / c1);
          }
        };
        // kept lambda-rows (helper coefficient looked up per row)
        for (const IneqRow* r : kept) {
          const HighsInt hpos = findNonzero(r->row, h);
          const double aH = hpos == -1 ? 0.0 : r->sgn * Avalue[hpos];
          addCond(-r->aLam, -aH);
        }
        // helper-only rows (rows of z that do not contain lam; rows that do
        // are already classified above -- kept or twin-exempt)
        for (HighsInt pos = colhead[h]; pos != -1; pos = Anext[pos]) {
          const HighsInt row = Arow[pos];
          if (rowDeleted[row]) continue;
          if (findNonzero(row, lam) != -1) continue;
          double sgn, rhs;
          if (!normalizeIneq(row, sgn, rhs)) continue;  // unreachable (hOk)
          addCond(0.0, -sgn * Avalue[pos]);
        }
        if (!tInfeasible && tlo <= thi) {
          certified = true;
          break;
        }
      }
    }

    return certified;
  };

  // Attempt to certify the release of `lam`; on success commit lam := 0.
  // Returns kOk always except on a propagation error from changeColUpper.
  auto tryRelease = [&](HighsInt lam, HighsInt pairRow) -> Result {
    ++complTiming.redundancyScans;
    if (colDeleted[lam]) return Result::kOk;
    if (model->col_upper_[lam] <= eps) return Result::kOk;  // already resolved
    if (model->col_lower_[lam] > 0.0 || model->col_lower_[lam] < -eps)
      return Result::kOk;
    if (model->col_cost_[lam] != 0.0) return Result::kOk;
    if (!isContinuous(lam)) return Result::kOk;
    if (secondCount[lam] != 1 || firstCols[lam]) return Result::kOk;
    if (colsize[lam] > kMaxLamCol) return Result::kOk;
    ++complTiming.redundancyTries;

    // Dirty-set skip: a memoized DECLINE stands while none of lambda's rows
    // has been touched since it was taken and its level-1 hash is unchanged.
    const uint64_t hash = levelOneHash(lam);
    if (memo.pass[lam] >= 0 && memo.hash[lam] == hash) {
      bool clean = true;
      for (HighsInt pos = colhead[lam]; pos != -1 && clean; pos = Anext[pos])
        if (memo.rowTouch[Arow[pos]] >= memo.pass[lam]) clean = false;
      if (clean) {
        ++complTiming.redundancySkips;
        return Result::kOk;
      }
    }

    bool memoizable = true;
    const bool certified = certify(lam, memoizable);
    if (!certified) {
      // certify() commits nothing, so the hash taken above still describes
      // the state the decline was derived from.
      memo.hash[lam] = hash;
      memo.pass[lam] = memoizable ? memo.passCounter : int64_t{-1};
      return Result::kOk;
    }
    memo.pass[lam] = -1;
    if (complFbbtLog())
      fprintf(stderr, "[compl-redundancy] release origCol=%d origRow=%d\n",
              (int)postsolve_stack.getOrigColIndex(lam),
              pairRow >= 0 ? (int)postsolve_stack.getOrigRowIndex(pairRow)
                           : -1);
    HPRESOLVE_CHECKED_CALL(changeColUpper(lam, 0.0));
    // An OPTIMALITY argument (some optimal dual has lambda = 0), not a
    // feasibility one: mark it so the effective-bounds back-map does not
    // publish [0, 0] as a bound of the original model.
    postsolve_stack.markOptimalityFix(lam);
    ++numFixed;
    return Result::kOk;
  };

  for (const auto& pair : model->bilevel_.row_pairs) {
    if (rowDeleted[pair.first]) continue;
    HPRESOLVE_CHECKED_CALL(tryRelease(pair.second, pair.first));
  }
  for (const auto& pair : model->bilevel_.pairs) {
    if (colDeleted[pair.first]) continue;
    HPRESOLVE_CHECKED_CALL(tryRelease(pair.second, HighsInt{-1}));
  }
  return Result::kOk;
}

bool HPresolve::complSideFixedAtZero(HighsInt col) const {
  const double eps = primal_feastol;
  if (colDeleted[col]) {
    auto it = complColFixValue.find(col);
    return it != complColFixValue.end() && std::fabs(it->second) <= eps;
  }
  return model->col_upper_[col] <= eps && model->col_lower_[col] >= -eps;
}

bool HPresolve::complSidePositive(HighsInt col) const {
  const double eps = primal_feastol;
  if (colDeleted[col]) {
    auto it = complColFixValue.find(col);
    return it != complColFixValue.end() && it->second > eps;
  }
  return model->col_lower_[col] > eps;
}

bool HPresolve::complPrimalSideResolved(
    const HighsLp::ComplementarityPair& pair) const {
  const double eps = primal_feastol;
  const HighsInt col = pair.first;
  const double bv = pair.bound_val;
  if (colDeleted[col]) {
    // removed at a fix value: resolved iff that value sits at the reference
    // bound (residual zero there)
    auto it = complColFixValue.find(col);
    return it != complColFixValue.end() && std::fabs(it->second - bv) <= eps;
  }
  // live: pinned at the reference bound by its model bounds
  return model->col_upper_[col] <= bv + eps &&
         model->col_lower_[col] >= bv - eps;
}

bool HPresolve::complPrimalSidePositive(
    const HighsLp::ComplementarityPair& pair) const {
  const double eps = primal_feastol;
  const HighsInt col = pair.first;
  const double bv = pair.bound_val;
  if (colDeleted[col]) {
    // removed at a fix value strictly away from the reference bound: the
    // residual is committed positive, so the dual partner must be zero
    auto it = complColFixValue.find(col);
    if (it == complColFixValue.end()) return false;
    return pair.at_upper ? it->second < bv - eps : it->second > bv + eps;
  }
  // live: the committed hard bounds keep the column strictly away from the
  // reference bound
  return pair.at_upper ? model->col_upper_[col] < bv - eps
                       : model->col_lower_[col] > bv + eps;
}

HPresolve::Result HPresolve::releaseResolvedComplementarityPairs() {
  // A complementarity pair is resolved once one side is pinned at zero: the
  // product condition then holds for every feasible point, branching on the
  // pair is unnecessary, and -- crucially -- the surviving side no longer
  // needs member protection.  Releasing it re-opens substitution,
  // aggregation, parallel-column detection and implied-bound recording for
  // that column/row, so the generic reductions can cascade (the
  // complementarity analogue of eliminating a redundant SOS1 constraint).
  //
  // Before dropping, commit the forced side of half-decided pairs: a side
  // bounded away from zero by a *committed hard* bound (or removed at a
  // strictly positive fix value) forces the partner to zero.  Soft/implied
  // bounds must not trigger this (see the Phase-2 note above): they are not
  // committed statements about the feasible set.
  for (const auto& pair : model->bilevel_.pairs) {
    const HighsInt s_col = pair.first, lam_col = pair.second;
    // s side measured as its residual from the pair's reference bound; the
    // dual side stays a plain value-at-zero test.
    const bool sPos = complPrimalSidePositive(pair);
    const bool lamPos = complSidePositive(lam_col);
    if (sPos && lamPos) return Result::kPrimalInfeasible;
    if (sPos && !colDeleted[lam_col] && !complSideFixedAtZero(lam_col)) {
      HPRESOLVE_CHECKED_CALL(changeColUpper(lam_col, 0.0));
    } else if (lamPos && !colDeleted[s_col] &&
               !complPrimalSideResolved(pair)) {
      // the primal side must sit AT its reference bound; bounds crossing is
      // caught by checkColBounds inside changeColUpper/Lower
      HPRESOLVE_CHECKED_CALL(pair.at_upper
                                 ? changeColLower(s_col, pair.bound_val)
                                 : changeColUpper(s_col, pair.bound_val));
    }
  }

  // Row pairs: a dual bounded away from zero pins the row active at the
  // pair's reference side (the sound, hard-bound version of the disabled
  // Phase 2) -- the residual is then identically zero and the pair is
  // resolved.
  for (const auto& pair : model->bilevel_.row_pairs) {
    const HighsInt row = pair.first;
    if (rowDeleted[row]) continue;
    if (!complSidePositive(pair.second)) continue;
    // The reference bound is the live bound on the pair's side (see the
    // fixpoint pass); pin the opposite side to it.  Finiteness is validation
    // only -- affine-consistent rewrites preserve it.
    const double bv = pair.at_upper ? model->row_upper_[row]
                                    : model->row_lower_[row];
    if (bv <= -kHighsInf || bv >= kHighsInf) continue;
    // Already pinned at THIS pair's side: nothing to do (the per-pair form
    // of the historic isEquation skip; see the fixpoint pass).
    if (pair.at_upper ? model->row_lower_[row] >= bv - primal_feastol
                      : model->row_upper_[row] <= bv + primal_feastol)
      continue;
    if (pair.at_upper)
      model->row_lower_[row] = bv;
    else
      model->row_upper_[row] = bv;
    // equality now: drop the inequality's dual sign claim (see the fixpoint
    // pass -- freeing both sides is always sound)
    changeRowDualLower(row, -kHighsInf);
    changeRowDualUpper(row, kHighsInf);
    markChangedRow(row);
    // a newly created equation must enter the equation set (reinsertEquation
    // only handles rows that are already in it)
    if (eqiters[row] == equations.end())
      eqiters[row] = equations.emplace(rowsize[row], row).first;
  }

  dropResolvedComplementarityPairs();

  return Result::kOk;
}

void HPresolve::dropResolvedComplementarityPairs() {
  bool anyReleased = false;

  auto& pairs = model->bilevel_.pairs;
  for (size_t k = 0; k < pairs.size();) {
    // s side resolved when pinned AT the pair's reference bound (residual
    // zero); dual side when pinned at zero.  The swap-erase copies the whole
    // struct, so at_upper/bound_val ride along.
    if (complPrimalSideResolved(pairs[k]) ||
        complSideFixedAtZero(pairs[k].second)) {
      pairs[k] = pairs.back();
      pairs.pop_back();
      anyReleased = true;
    } else {
      ++k;
    }
  }

  auto& rowPairs = model->bilevel_.row_pairs;
  for (size_t k = 0; k < rowPairs.size();) {
    const HighsInt row = rowPairs[k].first;
    const HighsInt lam = rowPairs[k].second;
    // Resolved when the dual is pinned at zero, when the row is pinned to
    // equality AT this pair's reference bound (residual identically zero, so
    // the pair holds for ANY dual value -- with one pair per row side every
    // pin in the current pipeline lands at the pair's own side, so the plain
    // isEquation test is that per-pair test; a ranged row's other-side pin
    // is unreachable until two-pair rows exist, see the struct docs), or
    // when the row was removed -- rowPresolve only allows that once the dual
    // is pinned, so a removal that is neither of the first two is the one
    // case that would actually relax the model.
    //
    // The three reasons are distinguished HERE because this is the only place
    // that can tell them apart: removeRow leaves row_lower_/row_upper_ intact,
    // so isEquation still reads the bounds the row had when it was removed;
    // once presolve has finished that information is unrecoverable.
    // (post-hoc-check false-alarm history: docs/internal/misc.md)
    const bool dual_pinned = complSideFixedAtZero(lam);
    // Residual zero means the row is pinned active AT THIS PAIR'S reference
    // side: its far bound has reached the pair's side bound.  For a
    // one-sided row that is exactly isEquation(row) (the historic test); a
    // ranged row pinned at its OTHER side keeps a positive residual here and
    // must NOT be released.  removeRow leaves the bounds readable, so this
    // still evaluates correctly for a removed row.
    const double bv = rowPairs[k].at_upper ? model->row_upper_[row]
                                           : model->row_lower_[row];
    const bool residual_zero =
        bv > -kHighsInf && bv < kHighsInf &&
        (rowPairs[k].at_upper
             ? model->row_lower_[row] >= bv - primal_feastol
             : model->row_upper_[row] <= bv + primal_feastol);
    const bool removed = rowDeleted[row];
    // For a removed row the verdict was recorded at deletion time (2 = the
    // row was still slack with an unpinned dual); anything else is sound.
    const bool removed_unresolved =
        removed && row < (HighsInt)complRowDeletedResolved.size() &&
        complRowDeletedResolved[row] == 2;
    if (dual_pinned || residual_zero || removed) {
      if (removed_unresolved)
        // kError, not kWarning: this is the one release reason that actually
        // relaxes the model, i.e. the solver may go on to report a wrong
        // optimum as "Optimal".  kWarning is routinely filtered in batch
        // runs, which is exactly where a silent wrong answer does the most
        // damage.  The status is deliberately NOT turned into
        // kPrimalInfeasible: the model is RELAXED, not infeasible, so that
        // verdict would be wrong too -- and MEASURED over the 434 curated
        // instances this branch never fires (841291 row-pair releases, 330
        // of them by row removal, verdict 2 exactly 0 times), so changing
        // control flow here would be a change to a path no measurement can
        // exercise.  The diagnostic is the shippable half.
        highsLogUser(options->log_options, HighsLogType::kError,
                     "complementarity row pair (row %d, dual col %d) released "
                     "because the row was removed while its residual could "
                     "still be positive and its dual is not pinned at zero; "
                     "model may be relaxed\n",
                     (int)row, (int)lam);
      rowPairs[k] = rowPairs.back();
      rowPairs.pop_back();
      anyReleased = true;
    } else {
      ++k;
    }
  }

  if (!anyReleased) return;
  colPairIndexValid = false;

  // Rebuild the member flags from the surviving pairs and queue every
  // released column/row (and the rows it appears in) for another pass of the
  // generic reductions, which may now act on it.
  complState_.redundancy.invalidate();
  std::vector<uint8_t> oldColMember = colComplMember;
  std::vector<uint8_t> oldRowMember = rowComplMember;

  std::fill(colComplMember.begin(), colComplMember.end(), uint8_t{0});
  if (!colBoundPairPrimal.empty())
    std::fill(colBoundPairPrimal.begin(), colBoundPairPrimal.end(),
              uint8_t{0});
  std::fill(rowComplMember.begin(), rowComplMember.end(), uint8_t{0});
  std::fill(rowComplDual.begin(), rowComplDual.end(), HighsInt{-1});

  for (const auto& pair : pairs) {
    colComplMember[pair.first] = 1;
    colComplMember[pair.second] = 1;
    if ((pair.at_upper || pair.bound_val != 0.0) &&
        pair.first < (HighsInt)colBoundPairPrimal.size())
      colBoundPairPrimal[pair.first] = 1;
  }
  for (const auto& pair : rowPairs) {
    rowComplMember[pair.first] = 1;
    rowComplDual[pair.first] = pair.second;
    colComplMember[pair.second] = 1;
  }

  for (HighsInt col = 0; col < HighsInt(oldColMember.size()); ++col) {
    if (!oldColMember[col] || colComplMember[col]) continue;
    complColFixValue.erase(col);
    if (colDeleted[col]) continue;
    markChangedCol(col);
    for (const HighsSliceNonzero& nonzero : getColumnVector(col))
      markChangedRow(nonzero.index());
  }
  for (HighsInt row = 0; row < HighsInt(oldRowMember.size()); ++row) {
    if (oldRowMember[row] && !rowComplMember[row] && !rowDeleted[row])
      markChangedRow(row);
  }

  // The last pair is gone: the dual reductions (dualReductionsBanned()) open
  // up on this model.  The implied row-dual bounds were recorded while pairs
  // existed, from the dual constraints of columns whose bounds the
  // complementarity deductions have tightened since (a pin of y at its bound,
  // lambda := 0).  Those tightenings are not implied by the linear rows, so a
  // row-dual bound derived from the looser column box need not hold on the
  // current model.  Example: y0 with an infinite upper bound and cost -6 in
  // row 3 y0 + 3 y4 = 4 implies the row dual is <= -2; once complementarity
  // fixes y0 = 0, that bound makes y4 look weakly dominated, and fixing y4 at
  // its lower bound 0 empties the row.  Drop every implied row-dual bound;
  // resetting marks the row's columns changed, so the column presolve derives
  // them again from the current bounds.
  if (!model->bilevel_.hasComplementarityPairs()) {
    for (HighsInt row = 0; row < model->num_row_; ++row)
      if (!rowDeleted[row]) resetRowDualImpliedBounds(row, -1);
  }
}

}  // namespace presolve
