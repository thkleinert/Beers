// Tolerances and kernel parameters of the pinlp sparse dual simplex.
// Available under the MIT License; see LICENSE.
//
// Values follow the design spec (reports/N-sparse-nla-design.md, sections
// 3, 4.2, 5.4 and 6.4).  All tolerances are absolute and in original
// (unscaled) units.  Parameters marked [CENSUS] are to be re-tuned from the
// workload census; they are plain members so an experiment can override them
// on one solver instance without recompiling.
#ifndef LP_IFACE_PIN_TOLERANCES_H_
#define LP_IFACE_PIN_TOLERANCES_H_

#include <cstdint>

namespace pinlp {

// "Touched, value cancelled" marker stored in an IndexedVector slot whose
// value became exactly zero while its index stays listed (section 4.1).
constexpr double kCancelled = 1e-300;

struct Tolerances {
  // Simplex (section 6.4; used from M2 on).
  double primal = 1e-7;
  double dual = 1e-7;
  double candidate = 1e-9;
  double alphaConsistency = 1e-7;
  double weightMin = 1e-12;

  // Sparse numerical linear algebra.
  double drop = 1e-14;            // entries below are dropped (LU, etas, pack)
  double updatePivot = 1e-9;      // |eta_p| below refuses an update
  double pivotThreshold = 0.1;    // Markowitz threshold u
  double pivotThresholdRaised = 0.5;  // u after an accuracy failure
  double absPivotRelative = 1e-11;    // absPivotTol = this * max(1, max|A11|)
  int searchLimit = 4;            // Markowitz candidates examined
  double denseSwitch = 0.35;      // dense tail when nnzA > this * rA * cA [CENSUS]
  int denseMinSize = 8;           // ... and the active block has >= 8 columns

  // Solve path choice (section 4.2) [CENSUS].
  double hyperRhsDensity = 0.05;  // hyper-sparse only for rhs density below
  double hyperEnter = 0.10;       // enter hyper-sparse when predicted < this
  double hyperLeave = 0.15;       // leave hyper-sparse when predicted > this
  double predictorAlpha = 0.2;    // weight of the newest result density
  double dfsAbortFraction = 0.1;  // DFS aborts after this * nnz(view) edges

  // Indexed vectors switch to dense mode above this fill (section 4.1).
  double indexedFill = 0.3;

  // Eta file and refactor triggers (sections 5.3, 5.4) [CENSUS].
  int maxUpdates = 64;
  double workTrigger = 2.0;       // E > workTrigger * (F + nnz(A[:,S]))
  // row-index pool > this * (F + m) forces a refactor; 16 since the R34
  // panels (4 before: neos-686190 refactored every 40 iterations)
  double rowIndexPoolTrigger = 16.0;
  double rowIndexEtaFactor = 4.0;    // sparse eta BTRAN when E > this * m ...
  int rowIndexMinUpdates = 16;       // ... or t > this
  double rowIndexRhsDensity = 0.05;  // ... and the rhs density is below

  // Refactor policy (spec Addendum E).  0 legacy (sections 5.4/6.5: update
  // cap, work factor, drift halving), 1 cost rule: refactor before the
  // next iteration iff kappa (t S_t - P_t) >= R, t >= refactorMinUpdates;
  // forced at refactorMaxUpdates and by the memory guard (S_t >
  // refactorMemoryFactor (F + nnz(A[:,S])), row-index pool trigger above)
  // and by eta growth > growthLimit.  2 nohalve: legacy triggers (cap 64,
  // work factor, row pool) without the drift halving of maxUpdates; drift
  // is measured and handled by fresh values from the current factor (E2).
  // Env HBS_PIN_REFACTOR=legacy|cost|nohalve.
  int refactorPolicy = 2;  // default nohalve (M4g)
  // R11 (nohalve only): the update cap maxUpdates ends a Forrest-Tomlin or
  // full PFI epoch only once the cost rule is due (kappa (t S_t - P_t) >= R: the
  // update overhead of the epoch has paid a rebuild) or at
  // extendMaxUpdates.  The rule never ends an epoch before maxUpdates, so
  // it only lengthens epochs whose rebuild (R in work units) outweighs
  // their update overhead: large bases.  Compact PFI epochs keep the cap
  // (they pay expansion passes over the dirty positions that the eta work
  // does not count: mushroom 0.88x -> 1.19x when extended).  Env
  // HBS_PIN_REFACTOR_EXTEND=0|1, _EXTEND_MAX.
  int refactorExtend = 2;  // 0 off, 1 FT epochs, 2 FT and full PFI, 3 all
  int extendMaxUpdates = 256;
  // ... on epochs whose build part of R is at least this (work units,
  // ~2.5 cycles each: 3e6 ~ 3 ms).  Below it the cap stays: on mid-size
  // bases longer epochs mostly moved the pivot path (air04 +70%
  // iterations, neos-950242 +20%).  Env HBS_PIN_REFACTOR_EXTEND_MIN.
  double extendMinBuild = 3e6;
  // R67: below extendMinBuild an FT or full PFI epoch still runs past the
  // cap while its update overhead stays small against its build part B
  // (the factor build alone: past the cap the engine recomputes x and d
  // every 64 iterations anyway, so a longer epoch saves B, not R):
  // kappa (t S_t - P_t) < min(1, extendRelative (t / maxUpdates)^2) B, on
  // epochs with B >= extendRelativeFloor.  At the cap this asks for an
  // overhead below B / 16, i.e. a break-even epoch of >= 256 updates under
  // linear eta growth.  The floor keeps every small and mid-size LP on the
  // cap: their builds average <= 2.2e5 units (cap6000 3e4, mod010 2e5,
  // OR10x500 1.6-2.2e5, interKP 1.2-1.7e5), the bases where the rule pays
  // >= 2.9e5 (h80x6320d lane 3.3e5, node 8.3e5; cmflsp50 1.4e6).
  double extendRelative = 1.0 / 16;
  double extendRelativeFloor = 2.5e5;
  int refactorMinUpdates = 4;
  int refactorMaxUpdates = 256;
  double refactorMemoryFactor = 8.0;
  // ... but never below this many stored entries (8 MB): on small dense
  // LPs etas outgrow the factor long before memory matters (enigma: 3.6k
  // guard refactors at S_t ~ 3.5k), and the cost rule decides there.
  double refactorMemoryFloor = double(1 << 20);
  double refactorEndFraction = 0.7;  // solve-end refactor threshold (E3)
  double growthLimit = 1e7;          // max ||eta||_inf / |eta_p| (E2)
  double kappaAlpha = 0.1;           // EWMA weight of the newest sample
  // Unit weights of the build cost R in eta-work units (one unit = one eta
  // entry or slot visited in an eta pass, ~2.5 cycles: median over the 21
  // replay traces).  Calibrated once (M4g, reports/M4g-kernel-log.md
  // section 1) from the refactor/minor-build/recompute/verify cycle
  // counters of a cost-mode run of the 21 traces, then fixed:
  // cycles per counted item / 2.51 cycles per unit, medians over traces;
  // the Markowitz phase as pivots + Schur entries by least squares.
  double refactorWeightEntry = 2.8;      // per Schur entry updated
  double refactorWeightPivot = 270.0;    // per Markowitz pivot
  double refactorWeightSingleton = 40.0; // per singleton pivot
  double refactorWeightDensePivot = 410.0; // per dense-tail pivot
  double refactorWeightInput = 10.5;     // per minor input entry (input, compaction, views)
  double refactorWeightRow = 20.0;       // per row (classification, epoch maps)
  double refactorWeightRecompute = 1.0;  // per recompute / verify entry ...
  double refactorWeightRecomputeRow = 52.0;  // ... plus per row (LS fit)
  // Test knobs (stress extremes): R is scaled by refactorCostScale (0: the
  // rule fires at every t >= refactorMinUpdates); kappa >= 0 overrides the
  // measured hit factor (0: never by the rule, epochs run to the cap).
  double refactorCostScale = 1.0;
  double refactorKappaOverride = -1.0;

  // Forrest-Tomlin epochs (Addendum F4): refactor when the dead base
  // entries exceed ftDeadFraction (F + nnz(A[:,S])), a row-eta multiplier
  // exceeds ftMultLimit, or the running |det(M_t) / det(M_0)| leaves
  // [1 / ftDetRange, ftDetRange]; bordering growth max(32, k0 / 4).
  double ftDeadFraction = 0.5;
  // 1e4, not F4's 1e7: FT eliminates without pivoting, and multipliers in
  // [1e4, 1e7) raised the primal drift at refactor by 1e2-1e4x over PFI
  // (OR30 3.6e-6 vs 8.3e-9; 1e4: 7e-9) for 3-13% more refactors (M5c).
  double ftMultLimit = 1e4;
  double ftDetRange = 1e12;
  // Per-epoch mode selection (F5): FT iff ratio >= ftEnterRatio and eta
  // share >= ftEnterShare; leave iff ratio < ftLeaveRatio or share <
  // ftLeaveShare; decided once >= ftAutoMinUpdates updates were seen.
  double ftEnterRatio = 8.0, ftEnterShare = 0.10;
  double ftLeaveRatio = 4.0, ftLeaveShare = 0.05;
  int ftAutoMinUpdates = 16;
  // R11: auto mode starts epochs in FT while undecided when the minor has
  // at least this many pivots (0: off; co-100 25k, supportcase6 66k;
  // nursesched 13k and square47 13.5k stay sampled: FT there moved the
  // path or stores as much as PFI).  Env HBS_PIN_FT_LARGE.
  int ftLargeMinor = 15000;
  // Weight of the newest epoch in the per-mode moving averages of ratio and
  // share that the rule compares (1: the previous epoch alone, as F5).
  double ftAutoAlpha = 0.25;
};

}  // namespace pinlp

#endif
