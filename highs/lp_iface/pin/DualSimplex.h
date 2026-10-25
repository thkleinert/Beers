// Sparse dual simplex of pinlp (milestone M2): resident engine with
// structure-aware warm solves and copy checkpoints.
// Available under the MIT License; see LICENSE.
//
// Spec: reports/N-sparse-nla-design.md sections 6-7 and Addendum C (C1-C8
// override), S1-structure-design.md sections 2 (pin algebra), 7
// (degeneracy) and 8 (result contract).
//
// Form (spec 2): min c^T x + offset, A x - s = 0, bounds on x and on the
// row activities s; logical column of row i is -e_i, its reduced cost is
// the row dual y_i.  All internal data are in the power-of-two scaled space
// of LpData (C2); tolerances are per variable (tolP / scale, tolD * scale)
// so that every check corresponds to 1e-7 in ORIGINAL units, and every
// export (values, duals, objective, Farkas ray, basis) is in original units.
//
// Entry points (Addendum A seam):
//  - load(model): immutable data, eligible partition, factor workspace.
//  - solveFromBasis(basis, request): cold start: install statuses, factor,
//    recompute x_B and d from scratch, exact DSE weights when m <= 2000
//    (C4; unit weights otherwise or when requested), fix dual infeasibility
//    (flip boxed, shift the rest, C3), iterate.
//  - solve(edits, request): warm start after bound edits (S1 pin algebra):
//    edited nonbasics move to the endpoint their d sign demands (one batched
//    FTRAN for all moves), basic edits only re-mark infeasibility; duals are
//    never reconstructed.  With no infeasibility the solve returns Optimal
//    without pricing (zero-pivot path).  edits.full diffs all bounds
//    against the state (used after a snapshot switch, C1).
//  - cost edits (M6a): PinEdits::costs / colCost change the LP costs of the
//    state (applied before the bound edits): nonbasic d_j moves by the
//    change, basic changes move y (one BTRAN + PRICE).  With the edited
//    state primal feasible and dual infeasible the solve runs primal phase
//    2 (primalPhase2: maintained dual-infeasible candidate set, Devex
//    pricing, Harris ratio test with bound flips, lazy bound perturbation
//    against degeneracy) and ends through the dual loop's Optimal exit
//    (same verification); otherwise the dual path repairs the wrong signs
//    (flip boxed, C3 shift the rest).  PinRequest::method overrides.
//  - checkpoint(cp) / activate(cp): copy of DualState + FactorMark (C1).
//    activate restores the vectors exactly, truncates the eta file when the
//    mark is valid (else refactors the checkpoint's basis; values are kept
//    as copied), and applies the eligible-partition diff.
//
// Results: PinResult (status, reason, objective in original units incl.
// offset, iterations).  Cutoff claims use the exact Lagrangian bound with
// original costs (C5), Infeasible claims a Farkas ray verified exactly with
// a rigorous rounding margin (strictFarkas: with every bound relaxed by
// tolP, C5); the ray is exported negated (w = -ybar).
#ifndef LP_IFACE_PIN_DUAL_SIMPLEX_H_
#define LP_IFACE_PIN_DUAL_SIMPLEX_H_

#include <atomic>
#include <cmath>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <string>
#include <vector>

#include "lp_iface/LpSolverTypes.h"
#include "lp_iface/pin/BasisFactor.h"
#include "lp_iface/pin/DualState.h"
#include "lp_iface/pin/IndexedVector.h"
#include "lp_iface/pin/LpData.h"
#include "lp_iface/pin/PinDecline.h"
#include "lp_iface/pin/RatioTest.h"
#include "lp_iface/pin/Tolerances.h"

namespace pinlp {

struct PinBoundEdit {
  LpIndex index;
  double lower;
  double upper;
};

// Cost edit of a structural column: its new cost, original units, minimize
// sense (M6a).
struct PinCostEdit {
  LpIndex index;
  double cost;
};

// Bound and cost edits since the last solve (original units).  full = true:
// the engine compares all bounds in the four arrays with its state instead.
// colCost != nullptr: the engine compares all n costs with its state (the
// cost analogue of full, after a snapshot switch) and ignores costs.  Cost
// edits are applied before the bound edits.
struct PinEdits {
  std::vector<PinBoundEdit> cols;
  std::vector<PinBoundEdit> rows;
  std::vector<PinCostEdit> costs;
  bool full = false;
  const double* colLower = nullptr;
  const double* colUpper = nullptr;
  const double* rowLower = nullptr;
  const double* rowUpper = nullptr;
  const double* colCost = nullptr;
  bool hasCostEdits() const { return !costs.empty() || colCost != nullptr; }
  void clear() {
    cols.clear();
    rows.clear();
    costs.clear();
    full = false;
    colCost = nullptr;
  }
};

// Simplex method at the entry of a warm solve (M6a).  kAuto: primal phase 2
// when the edited state is primal feasible and its cost edits left a
// wrong-signed reduced cost, else dual.  kDual: dual path always (cost-edit
// wrong signs repaired by flips / C3 shifts).  kPrimal: primal phase 2
// whenever the state is primal feasible and dual infeasible (also without
// cost edits, e.g. a restored state).
enum class PinMethod : uint8_t { kAuto = 0, kDual, kPrimal };

struct PinRequest {
  double cutoff = kLpInf;               // objective_cutoff incl. offset
  LpCount iterationLimit = kLpCountInf; // per solve
  double timeLimit = kLpInf;            // seconds per solve
  const std::atomic<bool>* interrupt = nullptr;
  PinMethod method = PinMethod::kAuto;
  // The Optimal exit measures the dual infeasibility for the caller
  // (PinResult::dualInfeasibility); false: the caller reads no measure.
  bool measureDual = true;
};

// objective (original units, offset included) by status (M2-review MED 6):
//  - Optimal: c^T x + offset recomputed from the verified point; a bound
//    up to the tolerances (objectiveIsBound = true).
//  - Cutoff: the verified Lagrangian bound L(y) > cutoff (C5), shift-free;
//    objectiveIsBound = true, dualBound = objective.
//  - IterationLimit / TimeLimit: L(y) of the current basis (fresh y, the
//    ORIGINAL costs, shifts charged) when finite: objectiveIsBound = true,
//    dualBound = objective.  When some selected bound is infinite there is
//    no bound: objective = -inf, objectiveIsBound = false.  The shifted
//    incremental objective is never exported.
//  - Infeasible: +inf (objectiveIsBound = true).
//  - Unbounded (primal phase 2 only): -inf (objectiveIsBound = false); the
//    point is verified primal feasible and the ray improving and unblocked,
//    in exact arithmetic (R14: primalRay exports it).
//  - Unreliable / NotSolved: not meaningful (objectiveIsBound = false).
// A tree may use objective as the node's dual bound iff objectiveIsBound.
// At Cutoff and at limits with objectiveIsBound, colDual / rowDual export
// the duals of that bound: rowDual = y, colDual = c_j - y^T a_j with the
// original costs (nonzero on basic shifted variables), so that
// L(y) = offset + sum_j min(d_j l_j, d_j u_j) + sum_i min(y_i rl_i, y_i ru_i)
// holds for the exported values.
struct PinResult {
  PinStatus status = PinStatus::kNotSolved;
  PinDecline reason = PinDecline::kNone;
  double objective = kLpInf;  // see above
  bool objectiveIsBound = false;
  double dualBound = -kLpInf;  // L(y) when computed (Cutoff, limits)
  LpCount iterations = 0;
  bool zeroPivot = false;     // returned without pricing
  bool hasRay = false;
  double seconds = 0;
  // Optimal exits measured by the exit scan: the largest wrong-sign
  // reduced cost of a nonbasic (non-fixed) variable, original units (the
  // dual part of infeasibilities() on the returned state); -1 not measured.
  double dualInfeasibility = -1;
};

// kCarry (R39): the DSE weights of variables that stay basic are carried
// from the live state (unit for the others, unit without a live state);
// never seeded exactly.
enum class WeightMode { kExactIfSmall = 0, kExact, kUnit, kCarry };

struct Counters {
  int64_t solves = 0;
  int64_t coldSolves = 0;
  int64_t warmSolves = 0;
  int64_t zeroPivotSolves = 0;
  int64_t iterations = 0;
  int64_t boundFlips = 0;       // BFRT flips
  int64_t refactors = 0;
  int64_t refactorReasons[12] = {};  // by RefactorReason
  // Refactor policy (Addendum E, cost mode): fresh-from-current-factor
  // recomputes (before Optimal, after an alpha mismatch in the 1e-9..1e-7
  // band), their max relative drift and how many exceeded 1 (claims) /
  // 1e3 (refactor), refactor-before-reject retries, solve-end refactors.
  int64_t ffcRuns = 0, ffcAlpha = 0, ffcOver1 = 0, ffcRefactors = 0;
  int64_t driftClears = 0;  // R44: drift marks cleared (driftReset)
  double ffcMaxDrift = 0;
  int64_t pivotRetries = 0;
  int64_t solveEndRefactors = 0, solveEndRepairs = 0;
  int64_t accuracyFailures = 0;
  int64_t rejectedRows = 0;
  int64_t rejectedRowProofs = 0;  // R49 rejectFarkas: rejected rows proven infeasible
  int64_t costShifts = 0;
  int64_t shiftsEdit = 0;        // releases whose d sign wants an infinite side
  int64_t shiftsInstall = 0;     // dual infeasible at install / recompute
  int64_t shiftsRatio = 0;       // wrong-sign entering reduced cost
  int64_t cleanupFlips = 0;      // boxed wrong-sign duals flipped at optimality
  int64_t boxedScans = 0;        // Optimal-exit boxed wrong-sign scans
  int64_t boxedScanHits = 0;     // scans that found an impact wrong sign
  int64_t boxedScanFlips = 0;    // flips made from those scans
  uint64_t boxedScanCycles = 0;  // scan cycles (excluding the flips)
  int64_t unprovenRows = 0;      // rays failing the relaxed Farkas check
  int64_t primalCleanups = 0;    // primal phase-2 runs after shift removal
  int64_t primalIterations = 0;
  // Cost edits and primal phase 2 (M6a): edited columns (basic ones move y:
  // one BTRAN + PRICE per solve), solves with edits, phase-2 runs (entry /
  // cleanup after shift removal), their iterations and bound flips,
  // candidate set rebuilds (O(n + m) scans), zero steps, bound
  // perturbations placed and solves that removed some, unbounded claims.
  int64_t costEdits = 0;
  int64_t costEditsBasic = 0;
  int64_t costEditSolves = 0;
  int64_t primalEntries = 0;
  int64_t primalColdStarts = 0;      // R39: cold primal starts (kPrimal) ...
  int64_t primalColdInfeasible = 0;  // ... whose installed vertex was infeasible
  int64_t primalRuns = 0;
  int64_t primalPhase2Iterations = 0;
  int64_t primalFlips = 0;
  int64_t primalRebuilds = 0;
  int64_t primalZeroSteps = 0;
  int64_t boundPerturbations = 0;
  int64_t boundPerturbRemovals = 0;
  int64_t unboundedClaims = 0;
  // Zero-cost recession rays (R4): unblocked primal directions whose
  // cleaned ray costs nothing (the entering wrong sign is rounding noise of
  // y ~ 1e6-1e7): duals recomputed with iterative refinement (dualRefines),
  // exempted when still wrong-signed within tolD (rayExempts).
  int64_t rayExempts = 0;
  int64_t dualRefines = 0;
  int64_t primalPivotRejects = 0;  // R4: primal entering candidates skipped (|alpha_r| < 1e-7)
  // rdtsc cycles of primal phase 2: 0 pricing, 1 FTRAN a_q, 2 ratio test,
  // 3 BTRAN e_r + PRICE, 4 FTRAN tau, 5 updates + eta, 6 cost-edit entry.
  uint64_t primalCycles[7] = {};
  // R1 iteration anatomy: dual iterations with a zero dual step (dual
  // degenerate), with a zero primal step (primal degenerate), with at
  // least one BFRT flip; boxed columns moved by the entry perturbation's
  // dual-feasibility repair.
  int64_t dualDegenerate = 0;
  int64_t primalDegenerate = 0;
  int64_t flipIterations = 0;
  int64_t perturbRepairFlips = 0;
  int64_t perturbRepairShifts = 0;  // wrong signs after the entry perturbation shifted
  int64_t shiftRemovals = 0;
  int64_t sideFlipsAtStart = 0;  // boxed dual-infeasible nonbasics moved
  // Dual phase 1 by artificial bounds (M4d item 2): bounds placed, released
  // (entered the basis or flipped to the true side), still at the
  // artificial bound when released at the end (moved to the true side,
  // cost shift if wrong-signed beyond tolD), and solves that placed any.
  int64_t artificialBounds = 0;
  int64_t artificialReleases = 0;
  int64_t artificialAtBound = 0;
  int64_t artificialShifts = 0;
  int64_t artificialSolves = 0;
  // Auxiliary-problem dual phase 1 (dualPhase1 = 2): runs, iterations,
  // variables still dual infeasible at its end (shifted), and wrong signs
  // that triggered a run.
  int64_t phase1Runs = 0;
  int64_t phase1Iterations = 0;
  int64_t phase1Leftovers = 0;
  int64_t phase1FreeBoxRuns = 0;  // R21: auxiliary phase-1 runs with every free column boxed
  int64_t phase1Resumes = 0;      // R21: warm solves that resumed a phase 1 cut by the previous limit
  int64_t phase1Triggers = 0;
  int64_t phase1ShiftSamples = 0;  // adaptive: solves measured on the shift path
  int64_t phase1Samples = 0;       // ... on the phase-1 path
  int64_t stalls = 0;
  int64_t perturbations = 0;
  int64_t tiePerturbations = 0;  // lazily perturbed tied candidates
  int64_t tiePinnedSkips = 0;  // R19: ladder iterations skipped as pinned (tieStepPinned)
  int64_t tiePinnedLargeTies = 0;  // R21: pins overruled (tiePinnedMaxFree / tiePinnedMaxShifts)
  int64_t tieLadderIterations = 0;  // dual iterations with the tie ladder active (R2)
  int64_t tieLadderSolves = 0;      // solves in which the tie ladder engaged (R2)
  int64_t positionGathers = 0;     // R17: O(m) gathers of the position arrays
  int64_t tieLadderGated = 0;       // R16: solves run without it (tiePerturbedMinInfeas)
  int64_t adaptPerturbations = 0;   // R2 adaptive perturbations (in-solve + at entry)
  int64_t perturbFreeAborts = 0;    // R2 entry perturbations dropped (free column turned infeasible)
  int64_t perturbFreeSkips = 0;     // R2 solves left unperturbed by the sticky free-column rule
  int64_t entryPerturbations = 0;  // solves perturbed at entry
  int64_t entryShifts = 0;         // ... columns shifted
  int64_t shadowSolves = 0;        // R45: solves that kept the shadow duals (perturbShadow)
  int64_t shadowRemovals = 0;      // ... shift removals that took them (no BTRAN/PRICE)
  int64_t perturbReuses = 0;       // R45: entry perturbations from the kept response (perturbReuse)
  int64_t perturbReuseFixes = 0;   // ... basic columns whose perturbation changed (sparse BTRAN)
  int64_t perturbReuseStale = 0;   // ... columns refreshed after a fixed spell
  int64_t cutoffChecks = 0;
  int64_t cutoffNoClaim = 0;     // ... L(y) not finite (infinite side)
  int64_t cutoffBelow = 0;       // ... finite L(y) at or below the cutoff
  int64_t cutoffClaims = 0;      // ... L(y) above the cutoff (Cutoff claims)
  int64_t cutoffPasses = 0;      // full L(y) passes (fresh y + d~ over all columns)
  int64_t cutoffScreens = 0;     // cheap screens of the maintained bound (M7b)
  int64_t cutoffScreenSkips = 0; // ... that skipped the full check
  int64_t infeasibleChecks = 0;
  int64_t edits = 0;
  int64_t editMoves = 0;         // nonbasic endpoint moves
  int64_t checkpoints = 0;
  int64_t activations = 0;
  int64_t activationRefactors = 0;
  int64_t activationDiffs = 0;    // activations keeping the verification base
  int64_t deltaColumns = 0;       // columns verified through delta updates
  int64_t deltaRefreshes = 0;     // ... recomputed fresh (drift cap)
  int64_t polishRounds = 0;       // primal polish rounds (polishFraction)
  int64_t polishAborts = 0;       // ... ended by an unpivotable row
  int64_t freshChecks = 0;        // fresh x_B / d recomputations before Optimal
  int64_t freshRepairs = 0;       // ... that found an infeasibility
  int64_t freshObjErrors = 0;     // verifications whose objective error asked for fresh values (M7b)
  int64_t rowwisePrices = 0;      // per-solve PRICE passes run row-wise (priceRows, M7b)
  int64_t rowwiseDualPasses = 0;  // full reduced-cost passes run row-wise (sparse y, M7b)
  int64_t columnwiseDualPasses = 0;  // ... column-wise (L(y) and verification only)
  int64_t unboxedCleanups = 0;    // primal cleanups for unboxed wrong signs at Optimal
  int64_t cleanupCapDeclines = 0; // R16: wrong signs left at the cleanup round caps -> Unreliable
  int64_t weightSeeds = 0;
  int64_t priceRowsAscending = 0;  // R5: dense-rho PRICE taken row-wise (bitwise column result)
  int64_t priceColumnPasses = 0;   // R5: PRICE calls in the column regime (rho >= 10% dense)
  int64_t partialSeeds = 0;      // ... of them partial (partialSeedRows)
  int64_t partialSeedRows = 0;   // rows seeded exactly by partial seeds
  int64_t verifications = 0;    // Optimal verifications from fresh values
  int64_t verifyFailures = 0;   // ... that failed (refactor / Drift decline)
  int64_t fullVerifications = 0;  // ... of them the full O(nnz) pass
  // ... by reason: 0 no base (refactor, recompute, restore, failure),
  // 1 period, 2 dirty work above the fraction, 3 shifts outstanding.
  int64_t fullVerifyReasons[4] = {0, 0, 0, 0};
  uint64_t fullVerifyCycles = 0;  // part of cycles[7] spent in full passes
  int64_t coldExchanges = 0;    // cold restores done by eta exchanges (C1)
  int64_t exchangeSwaps = 0;    // ... exchanges appended
  // Exchange attempts declined: 0 state/factor, 1 > exchangeMax, 2 update
  // budget, 3 small pivot, 4 update rejected.
  int64_t exchangeDeclines[5] = {0, 0, 0, 0, 0};
  int64_t status[8] = {0, 0, 0, 0, 0, 0, 0, 0};       // by PinStatus
  int64_t declines[int(PinDecline::kCount)] = {};
  int64_t events[int(PinEvent::kCount)] = {};
  // rdtsc cycles per kernel: 0 refactor+recompute, 1 CHUZR, 2 BTRAN e_r,
  // 3 PRICE, 4 ratio test, 5 FTRAN a_q, 6 FTRAN tau, 7 Optimal
  // verification, 8 eta append, 9 DSE weight seeding.
  uint64_t cycles[10] = {};
  // R17: the update block (extraCycles[13]) split: 0 dual update (verify
  // touches, d over alphaRow, group signs), 1 primal/weight loop, 2 the
  // branch-free mark pass, 3 position-array gathers; 4 entries summed by
  // updateEntries (alphaCol counts).
  uint64_t updateCycles[4] = {};
  int64_t updateEntries = 0;
  // rdtsc cycles outside the kernels: 0 removeShifts, 1 perturbAtEntry,
  // 2 primalCleanup, 3 fixDualInfeasibility, 4 finish, 5 activate,
  // 6 checkpoint, 7 warm-solve entry (edits, before iterate), 8 cold-solve
  // entry, 9 cleanupWrongSign, 10 cutoffProven, 11 farkasProven, 12 flip
  // FTRAN, 13 dual/primal/weight updates, 14 infeasibility marks + clears,
  // 15 tie perturbation (nested scopes count in both).
  // 16-19: refactorAndRecompute parts (factor, x_B, d, objective + marks).
  uint64_t extraCycles[20] = {};
  // M9 row events (Addendum G): append / delete batches and rows, deleted
  // rows whose slack was nonbasic (one exchange each; refactor retries,
  // failures), refactors because a block slack (row appended after the
  // epoch) was chosen to leave, layouts the factor could not serve,
  // checkpoint activations across row sets (reconciliations) with the rows
  // they appended and dropped, and DSE weight BTRANs of appended rows.
  int64_t rowAppendBatches = 0, rowsAppended = 0, rowDeleteBatches = 0, rowsDeleted = 0;
  int64_t activeDeletes = 0, activeDeleteRefactors = 0, activeDeleteFailures = 0;
  int64_t blockRefactors = 0, layoutRefactors = 0, compactionRefactors = 0;
  int64_t reconciles = 0, reconcileAppends = 0, reconcileDrops = 0, reconcileActive = 0;
  int64_t appendWeightSolves = 0;
  // M7b per-solve pass anatomy (rdtsc): 0 install refactor+recompute, 1
  // install eligible partition, 2 install weights, 3 install dual repair,
  // 4 exchange solves, 5 exchange finish (recompute), 6 cutoff screen, 7
  // entry-perturbation BTRAN+PRICE, 8 shift-removal BTRAN+PRICE, 9 full
  // verification, 10 refactor d recompute (iterate only), 11 spare.
  uint64_t passCycles[12] = {};
  int64_t passCalls[12] = {};
  double maxDrift = 0;
  double maxDualDrift = 0;  // in units of the dual tolerance
  // Refactor drift profile (M4e item 1): refactors that measured the dual
  // drift, histogram of their max drift in tolD (< 0.01, < 0.1, < 1, < 10,
  // >= 10), maxUpdates halvings and regrowths, the max drift by the class of
  // the variable carrying it (0 unshifted structural, 1 shifted structural,
  // 2 logical), and the same histogram for the net drift (|d - d_fresh| less
  // the recompute's own rounding bound (nnz_j + 64) u (|c_j| + sum |y_i a_ij|),
  // the verification's allowance; measured when driftMode != 0 or the drift
  // log is on).
  int64_t driftMeasures = 0;
  int64_t driftHist[5] = {};
  int64_t driftNetHist[5] = {};
  int64_t driftHalvings = 0;
  int64_t driftRegrowths = 0;
  double driftByClass[3] = {};
  double maxNetDrift = 0;
};

class DualSimplex {
 public:
  DualSimplex();

  // Loads the LP (bounds of the model become the current bounds).  Bumps
  // the generation; previous checkpoints become foreign.
  bool load(const LpModel& model, std::string* why = nullptr);
  bool loaded() const { return loaded_; }
  int numCol() const { return n_; }
  int numRow() const { return m_; }
  uint64_t generation() const { return generation_; }

  // Cold start from statuses (LpBasis col/row status; an invalid basis
  // means the slack basis).  bounds (optional) are installed first without
  // any pin algebra (the basis is rebuilt anyway).  request.method kPrimal
  // (R39): the install keeps every reduced-cost sign; when the installed
  // vertex is primal feasible, primal phase 2 runs from it and the dual
  // loop finishes (as a warm primal entry); otherwise the dual repair and
  // loop run as for any cold start.
  PinResult solveFromBasis(const LpBasis& basis, const PinRequest& request,
                           WeightMode weights = WeightMode::kExactIfSmall,
                           const PinEdits* bounds = nullptr);
  // Installs a basis without iterating (factor, recompute, weights, dual
  // feasibility fix).  false: not factorable.
  bool installBasis(const LpBasis& basis, WeightMode weights, bool fixDual = true);
  // Warm solve after bound edits.
  PinResult solve(const PinEdits& edits, const PinRequest& request);

  // Checkpoints (C1).
  void checkpoint(Checkpoint& cp);
  bool activate(const Checkpoint& cp);
  // Lean checkpoints (M4f, see DualState.h); env HBS_PIN_LEAN_CHECKPOINT=0
  // stores full copies.
  bool leanCheckpoints = true;
  // R49: a row the ratio test rejects (every candidate pivot below the
  // pivot tolerance) is first offered to the Farkas check, which certifies
  // the multiplier vector it exports in long arithmetic against the true
  // bounds; a proven row ends the solve Infeasible instead of counting
  // towards the pivot_rejected decline.  Env HBS_PIN_REJECT_FARKAS=1.
  bool rejectFarkas = false;
  // out = the full state of cp (lean: rebuilt against this model).
  void expandCheckpoint(const Checkpoint& cp, DualState& out) const;
  // Tests: the eligible partition is consistent and matches the statuses.
  bool checkEligible() const;

  // ---- M9 row events (Addendum G) ----
  // Appends k rows at the end (ORIGINAL units, row-wise: entries
  // [start[a], start[a + 1]) of index / value, bounds lower / upper).  The
  // new slacks are basic with value = row activity, y = 0, DSE weight
  // 1 + ||B^{-T} n_i||^2 (one BTRAN per row); values, duals and the other
  // weights are unchanged (G1); no refactor (the factor eliminates the new
  // rows outside its epoch, BasisFactor M9).  false: invalid data, nothing
  // changed.
  bool appendRows(int k, const double* lower, const double* upper, const LpIndex* start,
                  const LpIndex* index, const double* value);
  // Deletes the rows i with del[i] != 0 (order of the rest kept).  A
  // deleted row whose slack is nonbasic is first made basic by one exchange
  // on the current factor (G2); then the rows and their basic slacks are
  // removed from the state and the LP (the factor keeps them as ghosts
  // until its next refactor).  Values of the remaining variables, duals
  // (unless a removed basic slack carried a cost shift) and weights are
  // unchanged.  false: an active row could not be exchanged; the state is
  // then invalid (the next solve needs a basis) but the LP is updated.
  bool deleteRows(const uint8_t* del);
  // Version of the live LP's row set (checkpoints of another version are
  // reconciled at activation, G3).
  uint64_t layoutVersion() const { return lp_.version(); }
  // Statuses of a checkpoint mapped onto the live rows by row id (rows
  // appended since: basic; rows deleted since: dropped), native-style
  // (kBasic, kLower, kUpper, kZero), for a cold start when activation fails.
  void checkpointBasis(const Checkpoint& cp, LpBasis& out) const;
  const LpData& liveLp() const { return lp_; }

  // ---- exports (original units) ----
  bool hasState() const { return state_.valid; }
  double objective() const { return lastObjective_; }
  // Lagrangian bound L(y) (original units, offset included) of the last
  // Cutoff claim or limit status (-inf when none); see PinResult.
  double dualBound() const { return lastDualBound_; }
  // True when colDual / rowDual currently export the duals of dualBound()
  // (after Cutoff / limits) instead of the basis duals.
  bool boundDualsExported() const { return exportBoundDuals_; }
  double colValue(int j) const;
  double rowValue(int i) const;
  double colDual(int j) const;  // reduced cost c_j - a_j^T y
  // Current LP cost of structural j (original units, cost edits applied,
  // shifts / perturbations excluded).
  double colCost(int j) const { return baseCost_[size_t(j)] / scale_[size_t(j)]; }
  double rowDual(int i) const;  // y_i
  void getColValues(std::vector<double>& out) const;
  void getRowValues(std::vector<double>& out) const;
  void getColDuals(std::vector<double>& out) const;
  void getRowDuals(std::vector<double>& out) const;
  void getBasis(LpBasis& basis) const;
  // Farkas multipliers w = -ybar of the last Infeasible result (sparse,
  // original row space).
  bool farkasRay(LpSparseVector& ray) const;
  // Primal ray of the last Unbounded result (dense, structurals, original
  // units), certified exactly: unblocked, A r towards infinite row bounds,
  // c^T r < 0 (exactRayCertificate).
  bool primalRay(std::vector<double>& ray) const;
  // Diagnostic: the gap c^T x - L(y0) of the current state with its largest
  // charges (wrong-sign duals times range, primal violations).
  void debugGap(FILE* out);
  // Exports of ANY state of this LP (the live one or a checkpoint's), in
  // original units.  Reduced costs of fixed structurals are computed fresh.
  // lp (M9): the state's row set when it is not the live one (a checkpoint
  // taken before a row event: Checkpoint::lp); null = live rows.
  void exportColValues(const DualState& s, std::vector<double>& out) const;
  void exportRowValues(const DualState& s, std::vector<double>& out, const LpData* lp = nullptr) const;
  void exportColDuals(const DualState& s, std::vector<double>& out, const LpData* lp = nullptr) const;
  void exportRowDuals(const DualState& s, std::vector<double>& out, const LpData* lp = nullptr) const;
  double exportColDual(const DualState& s, int j, const LpData* lp = nullptr) const;
  double exportRowDual(const DualState& s, int i, const LpData* lp = nullptr) const;
  // Largest bound violation of a basic variable and largest wrong-sign
  // reduced cost of a nonbasic (non-fixed) variable, original units.
  void infeasibilities(const DualState& s, double& primal, double& dual) const;
  // The primal part of infeasibilities() alone.
  double primalInfeasibility(const DualState& s) const;
  // infeasibilities() of the live state right after the solve that returned
  // res: the dual part from res.dualInfeasibility when the exit measured it.
  void infeasibilitiesAfter(const PinResult& res, double& primal, double& dual) const {
    if (res.dualInfeasibility >= 0 && state_.valid) {
      primal = primalInfeasibility(state_);
      dual = res.dualInfeasibility;
      return;
    }
    infeasibilities(state_, primal, dual);
  }
  // Basis matrix queries on the LIVE state, original units, logical column
  // -e_i (spec 2): row r of B^{-1} (m entries), row r of B^{-1} A (n
  // entries) and B^{-1} a_j by position (m entries).  false: no factored
  // state or index out of range.
  bool basisInverseRow(int r, double* out);
  bool basisTableauRow(int r, double* out);
  bool basisTableauColumn(int j, double* out);
  // Diagnostics (R1): compares the live DSE weights with exact ones
  // (||e_r^T B^{-1}||^2 on the current factor, scaled space) over all rows
  // (infeasibleOnly: the rows CHUZR currently sees).  Ratios w/exact:
  // max and min, mean |log10 ratio|, rows off by more than 2x.  false: no
  // factored state.  Not for hot paths (one BTRAN per row).
  struct WeightAccuracy {
    int rows = 0, off2x = 0;
    double maxRatio = 0, minRatio = 0, meanAbsLog10 = 0;
  };
  bool weightAccuracy(bool infeasibleOnly, WeightAccuracy& out);
  const std::vector<int32_t>& basicHeader() const { return state_.head; }
  const DualState& state() const { return state_; }

  const Counters& counters() const { return counters_; }
  void resetCounters() { counters_ = Counters(); }
  Tolerances& tolerances() { return tol_; }
  const LpData& data() const { return lp_; }
  const BasisFactor& factor() const { return factor_; }
  // R50: explicit dense B^{-1} on LPs with at most rows rows (BasisFactor::
  // setDenseInverse; 0 off).
  void setDenseInverse(int rows, int maxUpdates) { factor_.setDenseInverse(rows, maxUpdates); }

  // Knobs (experiments).
  // Cold restores (solveFromBasis on a live state) whose basic set differs
  // from the live one by at most exchangeMax exchanges replace the basics
  // through eta updates on the current factor, carrying the DSE weights
  // through the exchanges, instead of refactor + seeding (Addendum C1).
  bool exchangeRestore = true;
  // Dual edge weights: exact DSE update (tau FTRAN per iteration) or the
  // Devex-style max rule w_i = max(w_i, (alpha_i / alpha_r)^2 w_r) without
  // the tau FTRAN (the chosen row's weight is recomputed exactly as
  // ||rho||^2 either way).  0 auto: approximate when m > approxWeightRows
  // (where weights are seeded as unit, C4), 1 exact, 2 approximate.
  int weightUpdate = 1;
  // R5 PRICE: at rho density >= 10% (the column-wise regime) take the
  // ascending row-wise pass when its work (eligible lengths of the rho rows
  // plus O(n + m)) is below priceRowsShare times the column pass's
  // (HBS_PIN_PRICE_ROWS=0 off, HBS_PIN_PRICE_ROWS_SHARE).  Bitwise the same
  // alphaRow as the column pass.
  bool priceAscendingRows = true;
  double priceRowsShare = 0.7;
  // C4: exact DSE seeding when m <= exactSeedRows (kExactIfSmall).  M4
  // measured exact seeds (unit BTRANs on a fresh factor) paying at every
  // size: neos-950242 (m 35k) replay 295 -> 129 s, restore iterations
  // 114k -> 21k (native 41k); drayage (m 10k) 36.8 -> 20.7 s.  So no limit
  // by default (the original rule was m <= 2000).
  int exactSeedRows = 1 << 30;
  // Partial exact seeding on cold restores of LPs with m >= partialSeedRows
  // (0 = never; M4e): exact weights for the rows primal infeasible after
  // the install, carried weights (by variable) for the rest.
  int partialSeedRows = 0;
  int approxWeightRows = 2000;
  // Cold restores without exact seeding (m > 2000, C4): a variable basic
  // before and after keeps its current DSE weight (by variable), new basics
  // start at 1, instead of all-unit weights.
  bool carryWeights = true;
  // Exact DSE seeding: 0 automatic (blocked BTRANs when the unit BTRANs
  // run dense, else unit BTRANs; deterministic), 1 blocked, 2 unit.
  int seedMode = 0;
  int exchangeMax = 16;
  // M9 (G2): compaction refactor after a row deletion once the factor's
  // ghost rows exceed max(ghostRefactorMin, ghostRefactorShare * m).
  double ghostRefactorShare = 0.1;
  int ghostRefactorMin = 8;
  // Eta representation (Addendum D): 0 full (position-indexed PFI etas),
  // 1 compact (structural-only etas keyed by variable), 2 auto (compact
  // for epochs whose A21 block holds >= 60% of the basic columns' entries,
  // see EtaMode::kAuto).  Environment HBS_PIN_ETA=full|compact|auto.
  // Applies from the next load().
  int compactEtas = 2;
  bool tieBreak = true;
  bool driftHalving = true;     // halve maxUpdates on dual drift (6.5)
  // Drift measure for the halving (M4e item 1, HBS_PIN_DRIFT_MODE): 0 raw
  // max |d - d_fresh| / tolD (M2-M4d), 1 net of the recompute's rounding
  // bound and relative (driftRelative), 2 net and maxUpdates regrows (doubles, up to tol.maxUpdates)
  // after driftRegrowAfter consecutive refactors below the threshold.
  // -1 (DEFAULT) auto: mode 2 on LPs with m >= driftRegrowMinRows, else 0.
  // Replay (M4e): neos-1337307 (m 7.1k, k 3.9k, sparse etas) tree 88.0 ->
  // 76.5 s with mode 2 (refactors 16157 -> 4555, iterations +1.1%), while
  // longer epochs cost general30 (m 121) +4.6% and enigma +4.5% (dense
  // etas: fixed caps 8/12/16/24 measured 1.08/1.02/1.00/1.00 there).
  int driftMode = -1;
  int driftRegrowMinRows = 2000;
  int driftRegrowAfter = 4;
  // Net drift is relative to tolD_j + driftRelative |d_j|: general30's
  // drift events (M4e drift log, 4212 refactors) are all on reduced costs
  // of magnitude 5-50 with errors ~1e-12 (1e-13 relative), which no
  // ratio-test or sign decision can see.
  double driftRelative = 1e-9;
  bool driftLog = false;        // HBS_PIN_DRIFT_LOG: one stderr line per refactor
  // ... above this fraction of tolD.  0.01 until M4c: OR10x500 (max drift
  // 0.056 tolD) then refactored every ~18 updates, 36% of its replay wall;
  // at 0.1 tree -17% there, neutral (+-1%) on the other traces, whose drift
  // is either below 0.01 or far above 1 (general30 19, enigma 2400).
  double driftThreshold = 0.1;
  bool debugObjective = false;  // tests: compare incremental vs exact objective
  bool exactWeightsOnRestore = false;  // cold restores: exact vs unit weights
  int stallWindowMin = 50;
  // Degeneracy (S1 7, ladder step 3): after PRICE, each ratio-test
  // candidate whose reduced cost is tied at zero (|d_j| <= tolD_j) and not
  // yet shifted gets a seeded cost shift xi_j = (1 + u) * perturbScale *
  // tolD_j in its feasible direction (lazy, local perturbation; scale 100
  // = 1e-5 in original units measured best of 10/30/100/1000/10000 on
  // OR30, general30, interKP).  Shifts
  // are removed before any Optimal (removeShifts + primal cleanup);
  // Cutoff and Farkas certificates do not depend on them (C5).
  // Entry perturbation (see perturbAtEntry / perturbMagEntry): when a
  // solve enters the pivoting loop, structurals get a cost perturbation
  // after Koberstein (2005), section 6.3.1, as a C3 shift (persistent per
  // column, seeded); removed at optimality with every shift; certificates
  // use the original costs.  When / what to perturb (warm solves only,
  // zero-cost structurals, LPs below perturbMaxRows, free-column rule) are
  // this engine's own measured choices, not part of that recipe.
  // DEFAULT (M4b, from the S2 vertex study): on, zero-cost structurals only
  // (perturbZeroCostOnly; the dual block of a KKT model), which brings the
  // pair-tree node counts into the native range (general30 5.1-5.5k vs
  // native 4.9-5.6k, unperturbed 6.9-7.6k; enigma -45% nodes) at 1.1-1.6x
  // replay iterations.  The all-structurals variant (M4: ~2x iterations,
  // no node gain) stays opt-in.
  // Environment: HBS_PIN_PERTURB=0 off, =1 entry form, =2 lazy form
  // (below), =4 post-solve form; HBS_PIN_PERTURB_ZEROCOST=0 perturbs every
  // structural; HBS_PIN_PERTURB_SEED=<k>, HBS_PIN_PERTURB_MULT=<x>,
  // HBS_PIN_PERTURB_SCALED=0|1, HBS_PIN_PERTURB_SIGN=0|1,
  // HBS_PIN_PERTURB_TIES=0 (ladder off).
  bool entryPerturb = true;
  double entryPerturbMultiplier = 1.0;
  // Perturbation units (HBS_PIN_PERTURB_SCALED): 1 (default) the costs as
  // stored, 0 relative to the column scale (see perturbMagEntry).
  int perturbScaled = 1;
  // Sign rule (HBS_PIN_PERTURB_SIGN).  2 (DEFAULT): +1 when the lower
  // bound is finite, -1 otherwise (towards the finite lower bound: at
  // optimality the perturbed objective picks the optimal-face vertex with
  // least multiplier mass, the S2 vertex-study objective).  0: Koberstein's
  // eq. 6.36 (-1 iff the upper bound is finite; it pushes big-M-boxed
  // multipliers up instead).  1: as 0, except that a nonbasic boxed column
  // takes the sign that keeps it dual feasible at its current bound.
  // A3 panel (14 instances x seeds 0-4, B&B shifted geomean vs the removed
  // HiGHS-derived recipe): 0 1.32x, 1 1.28x, 2 1.13x with density weights.
  int perturbSignMode = 2;
  // Koberstein's step 3, the column-density weight w[nu_j]
  // (HBS_PIN_PERTURB_DENSITY=1; DEFAULT off: with sign 2 the A3 panel gave
  // 1.13x with it and 1.06x without, see pin_node_lp.md).
  bool perturbDensityWeight = false;
  // Lazy form: a structural is shifted (status direction, fresh random
  // value, entryPerturbBase) at its first ratio-test candidacy in the solve
  // (O(candidates); replay: OR30 warm iterations 15.0k vs 18.9k without,
  // general30 nodes 7.8-8.8k).
  bool lazyEntryPerturb = false;
  // perturbZeroCostOnly (default, HBS_PIN_PERTURB_ZEROCOST) perturbs only
  // zero-cost structurals (the dual block of a KKT model).
  bool perturbZeroCostOnly = true;
  // Entry perturbation also on cold solves (solveFromBasis: restores by
  // refactor or exchange, epochs).  Off by default (M4b item 4): on OR30
  // the zero-cost perturbation doubled the restore iterations (replay
  // 3000 records: 134.8 vs 64.8 per cold restore, native 48.8; tree wall
  // -15% without it, general30 -3%) while whole-solver node counts were
  // identical with and without it (general30, enigma, interKP, seeds 0-3).
  // HBS_PIN_PERTURB_COLD=1 restores perturbation on cold solves.
  bool perturbColdSolves = false;
  // No entry perturbation on LPs with at least perturbMaxRows rows (M4c
  // item 3, HBS_PIN_PERTURB_MAX_ROWS; 0 = no limit).  On the large KKT LPs
  // it multiplies the warm iterations at 0.7-0.9 ms each (replay, warm
  // iterations perturbed / not / native: neos m=35k 136.8k / 35.0k / 23.1k,
  // tree 108.6 s -> 46.4 s vs native 54.4 s; drayage m=10k 145.6k / 18.0k /
  // 66.8k, 20.0 s -> 16.7 s), and espresso-300 shows no node gain from it
  // at m >= 10k (neos: time limit with it, solved in 101 s without;
  // nursesched-medium 26 vs 87 nodes, co-100 11 vs 13, irp 4968 vs 5509 in
  // 300 s).  The node-count gains (general30, enigma, OR, interKP) are all
  // at m <= 1.3k.
  int perturbMaxRows = 10000;
  // R2 adaptive entry perturbation for the solves the size gate leaves
  // unperturbed (m >= perturbMaxRows; HBS_PIN_PERTURB_ADAPT): 1 = in-solve,
  // once at least perturbAdaptMinIters iterations ran and the share of zero
  // dual steps reaches perturbAdaptShare, the entry perturbation (times
  // perturbAdaptMult) is applied there (same shifts, same removal); 2 = 1
  // plus at entry when the LP's EWMA of that share over solves with at
  // least perturbAdaptMinIters iterations is at or above the threshold.
  int perturbAdapt = 0;
  double perturbAdaptShare = 0.2;    // HBS_PIN_PERTURB_ADAPT_SHARE
  int perturbAdaptMinIters = 100;    // HBS_PIN_PERTURB_ADAPT_MIN
  double perturbAdaptMult = 1.0;     // HBS_PIN_PERTURB_ADAPT_MULT
  // R2 (HBS_PIN_PERTURB_FREE): 1 = no entry perturbation in a solve where
  // it would turn a nonbasic free column dual infeasible (the reference
  // solver's outcome: found-free -> phase 1 unbounded -> perturbation
  // removed); 2 = also no tie ladder in such a solve; 3 = 2, and after
  // the first such solve the LP runs without entry perturbation and tie
  // ladder (sticky until the next load); 4 = 3, and an LP whose free
  // structurals are at least perturbFreeShare of its columns and at least
  // perturbFreeMin is unperturbed from the load on (the reference solver
  // runs air04 / air05 node LPs unperturbed: every sampled record goes
  // found-free -> phase 1 unbounded -> cleanup); 5 = only the structural
  // rule of 4 (no per-solve check: the per-solve drop changed enigma's
  // whole-solver trees, 6 free columns, nodes 26-33k -> 36-51k).
  // DEFAULT 5 (R2 replay tree vs 0: air04 0.64, air05 0.46, every other
  // trace bitwise unchanged; gate-instance trees identical).
  int perturbFreeAbort = 5;
  double perturbFreeShare = 0.025;  // HBS_PIN_PERTURB_FREE_SHARE
  int perturbFreeMin = 100;         // HBS_PIN_PERTURB_FREE_MIN
  // Dual phase 1 (M4d item 2) for nonbasic variables whose reduced cost
  // demands an infinite side (cold restores of bases from other nodes,
  // releases): wrong signs up to phase1ShiftLimit * tolD_j are cost-shifted
  // (C3); larger ones get an ARTIFICIAL finite bound on the demanded side,
  // at distance M = phase1Box * max(1, max_v |x_v|) (scaled units) from the
  // opposite bound (0 for free columns), and the variable moves there (one
  // batched FTRAN).  The basis is then dual feasible for the boxed LP and
  // the ordinary dual simplex (Harris + BFRT) runs on it.  An artificial
  // bound is released as soon as its variable enters the basis or flips to
  // its true side; the remaining ones are released when CHUZR finds no
  // infeasible row (variable moved to its true side, cost shift if its
  // reduced cost is wrong-signed beyond tolD: the M4c path, counted as
  // artificialAtBound).  Certificates always use the TRUE bounds: L(y)
  // selects an infinite bound (no claim) for a variable whose fresh d~
  // points at an artificial side, and a Farkas ray that leans on an
  // artificial bound is not certified (all artificial bounds are then
  // released and the loop continues).  No state with artificial bounds is
  // ever returned (finish releases them) or checkpointed.  Before M4d every
  // such wrong sign was shifted, the dual ran on the distorted costs and a
  // primal cleanup finished (OR5x250 cold restores: median 102 iterations
  // vs the reference's 18).  0: cost shifts only (HBS_PIN_DUAL_PHASE1=0);
  // HBS_PIN_PHASE1_SHIFT, HBS_PIN_PHASE1_BOX override the two constants.
  // 2: auxiliary-problem phase 1 instead of artificial bounds on the
  // original LP: the subproblem approach (Fourer 1994; Koberstein 2005,
  // section 4.2.1, problem 4.7): boxed and fixed [0, 0] (not eligible),
  // lower-only [0, 1], upper-only [-1, 0], free [-F, F] with F =
  // phase1FreeBound (Koberstein's free-variable weight 1e4, eq. 4.8, which
  // favours pivoting free variables into the basis); a free nonbasic with
  // |d| <= tolD stays free; the dual simplex runs on that LP (no cutoff or infeasibility
  // claim: it is feasible at x = 0), minimising the total dual
  // infeasibility; at its optimum the true bounds come back, nonbasics
  // move to the side their d demands (still wrong-signed: cost shift) and
  // the ordinary dual phase 2 continues from a dual-feasible basis with
  // valid L(y) at every check.
  // 3 (DEFAULT): adaptive, per LP, for the solves that meet a large wrong
  // sign.  Neither path wins everywhere (replay iterations warm + restore,
  // shifts / phase 1): OR5x250 cold restores 17.9k / 9.4k, cap6000 279k /
  // 357k, enigma 338k / 385k, general30 84k / 88k.  The shift path is
  // expensive exactly when the shifted columns stay nonbasic and the
  // primal cleanup has to move them after shift removal (OR5x250: ~34
  // cleanup iterations per such solve, general30 ~11, cap6000 / enigma
  // ~0); a phase-1 run costs 4-8 iterations plus a different phase-2
  // start.  The engine keeps an EWMA of the primal-cleanup iterations of
  // shift-path solves; above phase1SwitchIters (after 8 samples) such
  // solves run phase 1 instead, except every 16th, which keeps measuring
  // the shift path.  (An EWMA of whole-solve iterations per path was
  // measured worse: cap6000 324k, enigma 360k, from noisy comparisons.)
  int dualPhase1 = 3;
  double phase1SwitchIters = 16.0;
  double phase1ShiftLimit = 100.0;
  double phase1Box = 1000.0;
  // R21 (HBS_PIN_PHASE1_LARGE_ROWS): on LPs with at least this many rows
  // the adaptive mode 3 runs the auxiliary phase 1 (mode 2) on every large
  // wrong sign (0 = off).  The adaptive choice learns from the primal
  // cleanup after shift-path solves; capped probe sides never reach it
  // (square47: 5 shift samples with 0 cleanup iterations), so it never
  // switched there.
  // R21 (HBS_PIN_PHASE1_FREE_BOX): the auxiliary phase 1 boxes every
  // nonbasic free column to [-F, F] (phase1FreeBound, as problem 4.7 boxes
  // every free variable), also those with |d| <= tolD (placed at -F when
  // d >= 0, at F otherwise) (1 = every LP, 2 = LPs with at least
  // phase1LargeRows rows, 0 = off).  The free columns at +-F make the
  // rows they meet primal infeasible in the auxiliary LP, so CHUZR leaves
  // on those (low DSE weight, sparse BTRAN) and the free columns enter.
  // Without the box the d = 0 free columns sit at 0 and the auxiliary LP
  // leaves on dense rows.  Same-basis ptr-square47 probe records (R21,
  // pin-iter-cmp, rho / alpha-row nonzeros per iteration ours / reference):
  // shift path 1090 / 11851, auxiliary phase 1 1713 / 25404, with the box
  // 375 / 5359 vs 424 / 5048; median leaving weight 177 / 282 / 2 vs 2.
  // DEFAULT on LPs with m >= 10000, with phase1LimitKeep (replay, quiet
  // A/B: ptr-square47 15.3 -> 7.2 s at 1400 iterations, reference 5.5 s;
  // ptr-mushroom 1211 -> 827 iterations, 0.86 -> 0.23 s, reference 0.84 s;
  // no other workload of the 51 runs a phase 1 at that size).
  int phase1LargeRows = 10000;
  int phase1FreeBox = 2;
  // F of the auxiliary phase 1 free box (HBS_PIN_PHASE1_FREE_BOUND).
  double phase1FreeBound = 1e4;
  // R21 (HBS_PIN_PHASE1_LIMIT_KEEP): on LPs with at least phase1LargeRows
  // rows, when an iteration / time limit cuts a solve's phase 1 (its
  // leftover wrong signs are cost-shifted at the exit as before), the next
  // warm solve on that state removes every shift and repairs afresh, so
  // phase 1 runs again, as the reference solver re-enters its dual phase 1.
  // Without it the next solve ran phase 2 on 1.2-1.5k shifted costs with
  // basic values up to 3e8 and the ratio test rejected three rows in a row
  // (ptr-square47: 3 of 7 capped sides Unreliable).  Installs, restores
  // and loads drop the mark.  1 = on (default), 0 = off.
  bool phase1LimitKeep = true;
  // Harris ratio-test tolerance ramp 0.5 -> 0.99 tolD over the first 100
  // updates after a refactor (6.3); false = 0.99 throughout
  // (HBS_PIN_HARRIS_RAMP=0).
  bool harrisRamp = true;
  // Wrong-signed reduced costs created by the entry perturbation (basic
  // perturbed costs move y, hence every d_j) are repaired by cost shifts
  // only, as the reference solver does after its perturbation (it forces
  // phase 2 and never flips a boxed variable there).  DEFAULT (R1,
  // HBS_PIN_PERTURB_REPAIR=0 restores the install repair: flip boxed,
  // shift / phase 1 the rest).  Same-basis record replay (pin-iter-cmp),
  // iterations ours/native before -> after: OR30 3.05 -> 0.88, enigma
  // 2.76 -> 1.17, ic97 6.48 -> 0.35, ns1688347 8.5 -> 1.7, interKP 1.41 ->
  // 0.80: each flip moved a boxed column across its range (big-M bounds
  // on general30: one pinned row became 54 infeasible rows).
  bool perturbRepairShift = true;
  // Target of a repair cost shift (HBS_PIN_SHIFT_MARGIN): 0 d = 0 (C3), 1
  // d = (1 + u) shiftMarginScale tolD on the feasible side for the
  // perturbation repair (reference solver: (1 + u) tolD), 2 also for
  // install / release repairs of unboxed columns.  DEFAULT 1 with scale
  // 0.1 (R1): d = 0 targets are exact dual-degenerate ties (enigma replay
  // 1.17 -> 1.15, OR10x500_10 0.76 -> 0.75); scale 1 iterates least but
  // moved general30-30-10 nodes above the reference range (8 seeds
  // 5588-5877 vs 4923-5769), scale 0.1 keeps them inside (5356-5748).
  int shiftMargin = 1;
  double shiftMarginScale = 0.1;  // HBS_PIN_SHIFT_MARGIN_SCALE
  // R2 BFRT slope reserve (RatioTest::Input::flipKeep, HBS_PIN_FLIP_KEEP;
  // 0 = plain BFRT).
  double flipKeep = 0;
  // harrisFixed (HBS_PIN_HARRIS_FIXED) > 0 = fixed Harris factor instead
  // of the ramp (harrisRamp).
  double harrisFixed = 0;
  // Harris slack for free ratio-test candidates (HBS_PIN_FREE_HARRIS).
  bool freeHarris = false;
  // Diagnostics (R1): one line per dual / primal iteration and per solve
  // event (entry perturbation, refactor, shift removal, phase 1) to this
  // stream when set.  Variables are numbered columns 0..n-1, rows n+i.
  FILE* pivotLog = nullptr;
  bool coldEntry_ = false;  // the running iterate() came from solveFromBasis
  // HBS_PIN_SOLVE_LOG: entry facts of the running solve
  bool logEntryCold_ = false;
  int logEntryInfeas_ = 0;
  int64_t logEntryShifts_ = 0;
  // HBS_PIN_TIE_AVOID_ZEROCOST=1: Harris-group entering choice avoids
  // zero-cost structurals (see RatioTest::Input::avoid).
  bool tieAvoidZeroCost = false;
  // HBS_PIN_PERTURB_UNIFORM=1: entry perturbation with mu_j = 0 (no random
  // component).
  bool perturbUniform = false;
  // HBS_PIN_PERTURB=4 (S2): no entry perturbation; at the first optimal
  // point of a solve apply the same perturbation and walk the optimal face
  // with primal cleanup pivots (post-solve vertex selection), then remove
  // it as usual.
  bool postPerturb = false;
  bool postPerturbDone_ = false;
  std::vector<uint8_t> avoidMask_;
  double entryPerturbBase = 1e-6;
  uint64_t perturbSeed = 0;
  bool perturbTies = true;
  // R28 measurement arms for the per-solve cost of the entry perturbation
  // on small node LPs (tree-changing, default off):
  // HBS_PIN_PERTURB_BASIC=0: perturb only the nonbasic perturbable
  //   structurals at entry (no BTRAN/PRICE of basic cost changes, no y move).
  // HBS_PIN_PERTURB_MININF=<k>: entry perturbation only when the solve
  //   enters with at least k primal infeasibilities.
  // HBS_PIN_PERTURB_LAZY=1: Koberstein (2005), section 6.3.1, second rule
  //   ("if the problem was not perturbed at the start and the objective
  //   function value does not improve for at least maxcycle iterations ...
  //   we perturb only the degenerate positions"): no entry perturbation; at
  //   a stall window (stallWindowMin, the engine's no-gain test) the
  //   degenerate nonbasic positions of the perturbable subset get the
  //   section 6.3.1 magnitudes, signed for dual feasibility (step 2).
  // All three are measured NEGATIVE (R28, 12-instance panel, B&B 1.10x /
  // 1.15x / 1.36x): they save per-solve work but lose the optimal-face
  // vertex the full entry perturbation selects.
  bool perturbBasic = true;
  // R45 (HBS_PIN_PERTURB_SHADOW, default 0): shadow duals of the original
  // costs.  When the entry perturbation is applied to a state without
  // shifts, d is copied (shadowD_) and every dual pivot of the solve also
  // updates the copy with its own step (d_q / alpha_q of the copy).  The
  // shift removal then takes the copy instead of the BTRAN of dc_B and the
  // PRICE, and the rows the perturbation's y move touched are not handed
  // to the incremental verification (the copy's y moved only by the
  // pivots).  Any other change of d (refactor or fresh values, phase 1,
  // primal pivots, basis installs) drops the copy and the removal runs as
  // before.  Same values in exact arithmetic, different rounding.
  bool perturbShadow = false;
  // R45 (HBS_PIN_PERTURB_REUSE=<k>, default 0): keep the entry
  // perturbation's response Delta = d(xi) (the reduced costs of the cost
  // vector xi alone: xi_j - a_j^T B^-T xi_B) through every dual pivot, and
  // at the next solve's entry, when the basis is still the one Delta was
  // carried to, apply it instead of the BTRAN of xi_B and the PRICE: only
  // the perturbation changes since (columns fixed or released by bound
  // edits) are corrected, a basic one by a sparse BTRAN.  At most k
  // consecutive solves reuse it, then it is computed afresh.  Needs the
  // shadow duals (perturbShadow) for the removal.
  int perturbReuse = 0;
  int perturbMinInfeas = 0;
  bool perturbLazyStall = false;
  double perturbScale = 100.0;
  // R2: tie-ladder scale on the LPs the size gate leaves without entry
  // perturbation (m >= perturbMaxRows; HBS_PIN_TIE_SCALE_LARGE; <= 0 =
  // perturbScale).  There the ladder is the only perturbation and 100 tolD
  // shifts reorder real reduced costs.
  // DEFAULT 30 (R2 replay tree vs 100: neos-933966 0.38, neos-950242
  // 0.85, drayage 0.96).
  double perturbScaleLarge = 30;
  bool perturbAgain = false;  // also re-perturb shifted ties
  // R16 (HBS_PIN_TIE_PERTURBED_MININF, default 10): no tie ladder in a
  // solve that took the entry perturbation with at least this many primal
  // infeasibilities at entry (node switches, large bound diffs); the ladder
  // stays in every other solve (cold entries, LPs past the size gate,
  // perturbed solves entering near-feasible).  In the large-diff solves the
  // ladder's 100 tolD shifts on the logicals the zero-cost entry
  // perturbation leaves tied outweigh it: interKP-500-100-1-4 seed 0
  // node-switch solves with 50-100 entry infeasibilities ran 320 dual
  // iterations each, tree 80.5k iterations vs 50-53k without the ladder there
  // (B&B 3.42 -> 2.1 s, OFF 2.44 s); over seeds 0-9 the ladder gave a
  // bimodal B&B (4 seeds 3.2-3.4 s).  A late ladder (after 10 / 30 / 100
  // zero steps) keeps the slow mode, structurals-only ladder fixes it,
  // logicals-only does not.  The near-feasible solves need the ladder:
  // ns1688347's tree warm solves (1-4 entry infeasibilities, ~70 dual
  // iterations each) take 16.3k iterations without it vs 10.7k (replay).
  // 0 = ladder in every solve (old); a huge value has the same effect.
  int tiePerturbedMinInfeas = 10;
  FILE* itLog = nullptr;  // HBS_PIN_ITLOG (R19 diagnostic)
  // R19 (HBS_PIN_TIE_PINNED, HBS_PIN_TIE_PINNED_ROWS): no tie ladder in an
  // iteration whose dual step is pinned at zero by a candidate the ladder
  // does not shift (tieStepPinned: a free column at d_j = 0, or an
  // infinite-range candidate wrong-signed beyond the Harris slack), on LPs
  // with at least tiePinnedMinRows rows (0 = all).  There the ladder cannot
  // make the step positive; it only took the shifted (mostly sparse)
  // candidates out of the Harris group, so the entering column came from
  // the free / previously shifted rest.  Same-basis probe records
  // (pin-iter-cmp, alpha-column nonzeros per iteration, ours / reference):
  // ptr-supportcase6 27.6k -> 13.9k / 7.9k, ptr-co-100 21.2k -> 9.0k / 5.3k
  // (the reference itself takes zero dual steps there: 2378 of 2400 and
  // 1992 of 2000 iterations).  DEFAULT on at m >= 20000; on every LP it
  // cost ns1688347's replay 10.1k -> 16.1k iterations (its warm solves need
  // the ladder, R16); with tieBreakLarge from 10000 rows it took mushroom's
  // root replay (m 12.8k) from 1.6k to 5.2k iterations.
  bool tiePinnedGate = true;
  int tiePinnedMinRows = 20000;
  bool tiePinnedFreeOnly = false;  // HBS_PIN_TIE_PINNED=2: only free columns pin
  // R21 (HBS_PIN_TIE_PINNED_MAX_SHIFTS): a pin skips the ladder only when
  // the ladder would shift at most this many tied candidates (-1: always).
  int tiePinnedMaxShifts = -1;
  // R21 (HBS_PIN_TIE_PINNED_MAX_FREE): ... and only when at most this many
  // free columns pin the step (-1: always).  With many tied free columns at
  // d = 0 the ladder restricts the Harris group to them, a free column
  // enters and stays basic; skipping the ladder there kept them nonbasic
  // and pinning (neos-950242, 35k rows: 44-75 pinning free columns per
  // pinned iteration vs 5-8 on supportcase6 and 9-25 on co-100).  DEFAULT
  // 32: neos-950242 replay 33075 -> 30094 iterations (pre-R19 30110),
  // supportcase6 root / ptr bitwise, co-100 root 60872 -> 60606, ptr-co-100
  // 2000 (5 overrules).  16: neos 27.4k but co-100 62.1k; 40: 29.0k / 61.3k.
  // Shift-count limit (tiePinnedMaxShifts 32..1024): neos 31.8-32.7k,
  // co-100 +3.3%, supportcase6 +2.6% at 128.
  int tiePinnedMaxFree = 32;
  // R19 (HBS_PIN_TIE_BREAK_LARGE): ratio-test tie-break on LPs with at
  // least tiePinnedMinRows rows (HBS_PIN_TIE_PINNED_ROWS; 0 = every LP):
  // -1 as on smaller LPs (tieBreak /
  // tieSparse), 0 the largest |ahat| (lowest index on equal values), 1 the
  // seeded hash within 10% (S1 7(c), the small-LP default), 2 the fewest
  // column entries within 10% of the largest |ahat|, hash on equal counts
  // (a column with few entries tends to give a sparse alpha column).
  // DEFAULT 2, with the pinned gate (R19 replay, ours iterations / wall:
  // supportcase6 root 148.6k / 249 s -> 149.9k / 105 s, nursesched 35.2k /
  // 24.7 s -> 20.9k / 6.0 s, ptr-supportcase6 3.8 s -> 0.7 s, drayage
  // 68.0k -> 58.8k).  Mode 0 with the gate sent a mushroom primal cleanup
  // into 128k iterations (44 s, Unreliable): rejected.
  int tieBreakLarge = 2;
  bool tieSparse = false;  // HBS_PIN_TIE_BREAK=2: mode 2 on every LP
  std::vector<int32_t> colNnz_;
  std::vector<std::pair<int, double>> tieShiftList_;  // R19 fused ladder pass
  int64_t colNnzEntries_ = -1;
  bool tieStepPinned(double sign, double harrisF, double cand) const;
  bool tieLadderOff_ = false;  // the running solve qualifies (see above)
  // R17: position-indexed basic arrays (see posX_ below).  posMirror: 0 off
  // (every update reads through head), 1 on (default), 2 on from the first
  // update column of any length (stress).  posCheck: compare
  // the carried arrays with x/lower/upper/tolP/cost through head at every
  // use and abort on a mismatch (diagnostic).
  int posMirror = 1;
  bool posCheck = false;
  bool posFused = true;  // single update+mark pass on long columns
  // R17: inside a carried run of ordinary iterations posX_ is the only
  // store of the basic values (x[head[r]] stale, written back by
  // flushPositionX before anything else reads x), as the reference solver
  // keeps its basic values by position.  posCheck then poisons the stale
  // x entries with NaN.
  bool posLazy = true;
  // Perturb only after this many zero dual steps (degenerate pivots) in the
  // solve: short solves then never pay the perturbation and its removal.
  int perturbAfterDegenerate = 3;
  // Shift removal by d updates (nonbasic: own d_j; basic: BTRAN of dc_B +
  // PRICE) instead of a full dual recompute.
  bool incrementalShiftRemoval = true;
  // Objective impact |d_j| * range_j above which a boxed wrong-sign dual is
  // flipped at optimality (relative to max(1, |objective|)).
  double cleanupImpact = 1e-9;
  // Optimal exit scan of EVERY boxed nonbasic (structurals and logicals)
  // for a wrong-signed reduced cost with impact above cleanupImpact (flipped,
  // the dual loop finishes).  The verification hands only structurals to the
  // flip cleanup, and primal phase 2 stops at tolD on boxed variables, so a
  // ranged row at a bound with |y_i| < tolD on the wrong side survived:
  // costedit fuzz seed 4 trial 1082 (row 7, y = -3.3e-8, range 4.9e4) was
  // Optimal 2.8e-5 relative ABOVE the optimum; node LPs have the same hole
  // (an objective above the optimum is an unsafe node bound).  1 (default):
  // every Optimal / zero-pivot exit; 0: only solves with cost edits or a
  // primal phase 2 run; -1: off.  HBS_PIN_BOXED_SCAN overrides at load.
  int boxedWrongSignScan = 1;
  // After shift removal, unboxed nonbasics wrong-signed beyond this
  // fraction of tolD are repaired by the primal cleanup (their error is
  // unbounded in objective terms).
  double unboxedCleanupTol = 0.01;
  // R21 (HBS_PIN_UNBOXED_TOL_LARGE): the same fraction on LPs with at least
  // phase1LargeRows rows (0 = unboxedCleanupTol).  The phase-1 paths there
  // (auxiliary phase 1 with the free box) reached a KKT-clean vertex whose
  // only defect was an unboxed row logical wrong-signed by 5.8e-10 (inside
  // 0.01 tolD), 3.4e-6 relative above the optimum (fuzz seed 19 trial 644
  // with the rule forced on every LP); 0.001 sends it to the primal cleanup.
  double unboxedCleanupTolLarge = 0.001;
  // Farkas ray conditioning (the check itself is exact for the chosen
  // vector, so these only affect how often a claim can be certified):
  // one refinement step of ybar on the basic columns, and ray entries
  // below farkasDropRel * max|ybar| (scaled) set to zero.
  int farkasRefineSteps = 1;
  // Infeasible claims: false (default) = exact Farkas inequality with the
  // rigorous rounding margin; true = also infeasible with every bound
  // relaxed by tolP (environment HBS_PIN_NODE_LP_STRICT_FARKAS=1).
  bool strictFarkas = false;
  int boundRefineSteps = 1;  // same for y of the Lagrangian bound (C5)
  // Cutoff claims and limit bounds use L(y) of the LP with every bound
  // relaxed by tolP (see lagrangianBound); HBS_PIN_CUTOFF_EXACT=1 = the
  // exact-LP bound (M2-M4).
  bool relaxedBound = true;
  int cutoffCheckInterval = 32;  // iterations between L(y) cutoff checks (cutoffScreenMode 0)
  // M7b cutoff trigger (HBS_PIN_CUTOFF_SCREEN): 0 the fixed cadence above
  // (full check every cutoffCheckInterval iterations while the objective is
  // above the cutoff); 1 every full check is gated by cutoffScreen() >
  // cutoff + margin; failed screens back off geometrically up to
  // cutoffScreenEvery iterations (1: screen every iteration), failed full
  // checks up to cutoffBackoffCap; 2 as 1, but the first crossing runs the
  // full check unscreened.
  int cutoffScreenMode = 1;
  double cutoffScreenMargin = 1e-9;  // relative to 1 + |cutoff| (HBS_PIN_CUTOFF_MARGIN)
  // R10 diagnostic (HBS_PIN_CUTOFF_EARLY = x, absolute): the cutoff trigger
  // runs once the shifted objective is above cutoff - x (with
  // HBS_PIN_CUTOFF_SCREEN=0 HBS_PIN_CUTOFF_INTERVAL=1 and a large x: the
  // exact L(y) every iteration, i.e. the first iteration it proves).
  double cutoffEarly = 0;
  int cutoffBackoffCap = 32;         // HBS_PIN_CUTOFF_BACKOFF (failed full checks)
  int cutoffScreenEvery = 1;         // cap of the failed-screen back-off (HBS_PIN_CUTOFF_SCREEN_EVERY)
  bool cutoffScreenShadow = false;   // diagnostic: log screen vs exact L(y0) (HBS_PIN_CUTOFF_SHADOW)
  // M7b: install moves only the columns whose eligibility changed when
  // their entries times this cost stay below nnz(A) (else full partition
  // build); <= 0 always builds (HBS_PIN_ELIG_DIFF).
  double eligDiffCost = 3.0;
  // L(y) tries y from the original basic costs first (HBS_PIN_BASE_COST_BOUND=0
  // = the shifted-cost y only, M2-M4b).
  bool baseCostBound = true;
  // L(y) cleans y before computing d~ (M4d item 2): entries below
  // boundDropRel * max |y| and entries pointing at an infinite row side
  // are set to 0 (any y gives a valid bound).  HBS_PIN_BOUND_CLEAN_Y=0 off.
  bool boundCleanY = true;
  double boundDropRel = 1e-14;
  // Test hook (fault injection): when >= 0, the next primal cleanup
  // returns "primal infeasibility appeared" after this many of its
  // iterations, as if a numerical infeasibility had shown up (one-shot).
  int faultPrimalCleanupAfter = -1;
  double farkasDropRel = 1e-12;
  // Optimal verification (M4): incremental after a fully verified Optimal;
  // the full pass runs after any refactor / recompute / restore, when the
  // dirty work exceeds verifyFullFraction * (2 nnz(A) + n + m) (the full
  // pass's work), and on every
  // verifyFullPeriod-th verification.
  bool incrementalVerify = true;
  int verifyFullPeriod = 32;
  // Activations (restore by tag) keep the incremental verification base,
  // marking what differs between the live state and the checkpoint dirty
  // (M4b); false = full pass after every activation (M4 behaviour).
  bool restoreKeepsVerifyBase = true;
  // Primal polish before Optimal (M4b): basics violating a bound by more
  // than polishFraction * tolP are pivoted out (at most 2 rounds per
  // solve); 1 disables it.
  double polishFraction = 0.01;
  // Fresh x_B and duals before Optimal: 0 auto (LPs whose refactor
  // recompute measured primal drift above freshPrimalDrift, relative, or
  // dual drift above freshDualDrift tolD), 1 always, 2 never
  // (HBS_PIN_FRESH_VALUES).
  int freshValues = 0;
  double freshDualDrift = 1.0;
  // Relative x_B drift threshold: general30 drifts 1e-4..4e-4 (the
  // defect), cap6000 7e-7 (no defect; 1e-9 cost it 12.9k extra full
  // verifications).
  double freshPrimalDrift = 1e-5;
  // R44: when the drift mark (fresh values at every Optimal exit) clears
  // (HBS_PIN_DRIFT_RESET): 0 never on the loaded LP; 1 whenever a recompute
  // of x_B from a valid state (refactor or fresh values) measures relative
  // drift within freshPrimalDrift; 2 only when an Optimal exit's fresh
  // values measure it within freshPrimalDrift.  The verification's
  // objective-error test (freshObjError) sets the mark as before.
  int driftReset = 0;
  // M7b: verification-measured objective error sum_i |y_i| |(A x)_i - s_i|
  // over rows at a bound, relative to max(1, |objective|), above which the
  // Optimal exit takes fresh values (HBS_PIN_FRESH_OBJ_ERROR; <= 0 off).
  double freshObjError = 1e-8;
  // M7b: full reduced-cost passes (d recompute, L(y), verification) run
  // row-wise over the rows with y_i != 0 when those hold at most this
  // fraction of nnz(A) (HBS_PIN_ROWWISE_DUALS; <= 0 always column-wise).
  double rowwiseDualFraction = 0.3;
  // M7b: the dense-A passes (row-wise reduced costs, PRICE and Farkas sums,
  // the eligible-partition diff at install, the verification estimate) are
  // used only when nnz(A) >= denseRatio (n + m) (HBS_PIN_DENSE_RATIO; 0 =
  // always): on sparse LPs their gain is small and their different rounding
  // and partition order only move the pivot path (21-trace gate:
  // ns1688347 10061 -> 15798 iterations, air04 +7%).  xuLarge 344,
  // bmilplib 141; general30 9, OR30 9, air04 7.5, drayage 2, cap6000 2.
  double denseRatio = 32.0;
  double verifyFullFraction = 0.5;
  // Incremental verification of the duals by row-wise delta updates of
  // the verified d_j (work = lengths of the rows whose dual moved) instead
  // of recomputing every column meeting them (M4b); a column whose charged
  // update drift exceeds deltaDriftFraction * tolD_j is recomputed fresh.
  // Environment HBS_PIN_DELTA_DUALS=0 restores the M4 rule.
  bool deltaDuals = true;
  double deltaDriftFraction = 0.01;
  // Primal phase 2 (M6a).  Pricing: 1 Devex reference weights (default),
  // 0 Dantzig (|d_j| / tolD_j); both over the maintained candidate set.
  int primalPricing = 1;
  // DSE weight update in primal iterations: exact (one tau FTRAN each, so
  // a following dual solve starts from exact weights) or the max rule (no
  // tau FTRAN, as weightUpdate = 2).  R4: -1 (default) follows the dual
  // loop's update (exact iff weightUpdate == 1, or 0 with m <=
  // approxWeightRows): the lambda-cleanup lane runs approximate weights, so
  // its primal iterations skip the tau FTRAN too; 1 exact, 0 approximate.
  int primalExactWeights = -1;
  // Lazy bound perturbation against primal degeneracy: after
  // primalPerturbAfter zero steps in a run, degenerate blockers get their
  // blocking bound moved outward by (1 + u) primalPerturbScale tolP_v;
  // removed before every exit of the run (env HBS_PIN_PRIMAL_PERTURB=0 off,
  // HBS_PIN_PRIMAL_PERTURB_SCALE).
  bool primalPerturb = true;
  int primalPerturbAfter = 3;
  double primalPerturbScale = 100.0;
  // The C3 cleanup after shift removal uses primal phase 2 also in solves
  // without cost edits (default false: node-LP replays keep the Dantzig
  // primalCleanup bit for bit; env HBS_PIN_CLEANUP_PHASE2=1).
  bool cleanupUsesPhase2 = false;
  // R4: certify zero-cost unblocked rays as noise (HBS_PIN_RAY_EXEMPT=0 off).
  bool rayExemptOn = true;
  double rayZeroFraction = 0.1;
  int maxNoiseRefines = 2;  // refined dual recomputes per solve before exempting

 private:
  // Setup / recompute.
  // M9: sizes every row-dimensioned member for the live LP (between
  // solves; scratch is reset, per-variable data of the structurals kept).
  void resizeRowArrays();
  // Moves the state onto `next` (rows mapped by newOfOld: old row -> new row
  // or -1; rows of next not hit are appended as basic slacks).  Every
  // dropped row's slack must be basic.  Positions keep their order, dropped
  // ones removed, appended ones at the end (the factor's live order).
  void relayout(const LpData& next, const std::vector<int32_t>& newOfOld);
  // G2: makes the slacks of the listed rows (nonbasic) basic, one exchange
  // each; leaving positions avoid the slacks of rows in `del` and block
  // positions.  false: no acceptable pivot (after one refactor).
  bool exchangeInSlacks(const std::vector<int32_t>& rows, const uint8_t* del);
  // G3: activation of a checkpoint taken on another row set (see activate).
  bool reconcileTo(const LpData& live);
  bool activateRows(const Checkpoint& cp);  // activate on the checkpoint's row set
  void buildEligibleFull();
  void setStatusFromBasis(const LpBasis& basis);
  // C1 exchange path: true when the live basis was turned into the basic
  // set of basis by at most exchangeMax eta exchanges (head, pos and DSE
  // weights updated; statuses of the leaving variables not yet placed).
  // false: nothing usable (the caller installs by refactor; head may be
  // partially exchanged and is overwritten then).
  bool exchangeToBasis(const LpBasis& basis);
  // After exchangeToBasis: nonbasic statuses and values from basis,
  // x_B and d recomputed through the current factor, eligibility diff,
  // dual feasibility fix (as installBasis does after its refactor).
  void finishExchangeInstall(const LpBasis& basis);
  bool refactorAndRecompute(bool computeDuals);
  void recomputePrimal();
  void recomputeDuals(bool measureDrift = true);
  void computeExactWeights();
  void rebuildInfeasibility();
  void fixDualInfeasibility(bool allowShift);
  // fixDualInfeasibility restricted to the variables in cand: the same
  // repairs in the same (ascending) order when every violator is in cand.
  void fixDualInfeasibilityIn(const std::vector<int32_t>& cand, bool allowShift);
  void fixDualOne(int v, bool allowShift);
  void rebuildEligible();
  double freshReducedCost(int v) const { return freshReducedCost(state_, v); }
  double freshReducedCost(const DualState& s, int v) const;
  void placeNonbasic(int v);
  void addShift(int v, double amount, int64_t* source);
  // Dual infeasibility of a nonbasic v whose demanded side is infinite
  // (dual phase 1, see dualPhase1): cost shift when small, else an
  // artificial bound with the primal move added to g.
  void repairUnboxed(int v, double dj, int64_t* shiftSource, IndexedVector& g);
  double shiftTarget(int v, uint8_t status);
  void placeArtificial(int v, bool wantUpper, IndexedVector& g);
  // Restores the true (infinite) bound of v; its status and value stay.
  void releaseArtificial(int v);
  // Releases every artificial bound.  move: a variable still at its
  // artificial bound moves to its true side (batched FTRAN) and is shifted
  // when wrong-signed; !move: bounds only (the state is reinstalled or
  // invalid anyway).
  void releaseAllArtificial(bool move);
  // Auxiliary phase 1 (dualPhase1 = 2).
  void startPhase1();
  // move: x_B recomputed for the true bounds (valid state); remaining
  // wrong signs are shifted.  !move: bounds only.
  void endPhase1(bool move);
  // Shifts every unboxed wrong-sign nonbasic beyond tolD (C3).
  void shiftUnboxedWrongSigns();
  // True bounds of v (artificial sides read as infinite).
  double trueLower(int v) const {
    return artCount_ != 0 && artSide_[size_t(v)] == 2 ? -kLpInf : state_.lower[size_t(v)];
  }
  double trueUpper(int v) const {
    return artCount_ != 0 && artSide_[size_t(v)] == 1 ? kLpInf : state_.upper[size_t(v)];
  }
  bool cleanupWrongSign();
  // Collects every boxed nonbasic whose reduced cost is wrong-signed with
  // objective impact above cleanupImpact into wrongSign (O(n + m)).
  bool collectBoxedWrongSign();
  // R44: one pass over the nonbasic variables evaluating, on the same
  // state, collectBoxedWrongSign's block filter (boxed), unboxedWrongSign's
  // block filter without the ray exemptions (unboxed: a hit is confirmed by
  // unboxedWrongSign itself), fixDualInfeasibility's violation test
  // (plain), and the dual part of infeasibilities() (dual).  A clear
  // filter bit implies the function it stands for returns false; the
  // Optimal exits run that function only on a hit.
  struct ExitScan {
    bool boxed = false;
    bool unboxed = false;
    bool plain = false;
    bool measured = false;  // dual computed (measureDual_)
    double dual = 0;
  };
  void exitScan(ExitScan& out) const;
  // finish(kOptimal) right after exitScan with no state change in between:
  // exports out.dual with the result.
  void finishOptimalScanned(PinResult& res, const ExitScan& xs);
  bool measureDual_ = true;  // the current solve's request.measureDual
  bool exitScanned_ = false;
  bool exitScanMeasured_ = false;
  double exitScanDual_ = 0;
  bool exitScanPlain_ = false;
  // The last solve ended Optimal through the exit scan with no nonbasic
  // variable violating fixDualInfeasibility's test (ray exemptions
  // ignored); valid together with dualFeasibleKnown_.
  bool exitDualClean_ = false;
  std::vector<int32_t> fixCand_;
  bool boxedFlip();  // cleanupWrongSign, flips counted as boxedScanFlips
  bool boxedScanActive() const {
    return boxedWrongSignScan > 0 || (boxedWrongSignScan == 0 && (costEditSolve_ || primalPhase2Ran_));
  }
  // Cost edits (M6a): applies edits.costs / edits.colCost to the state
  // (base costs, current costs, d, objective, verification base); the
  // reduced costs that moved are collected as phase-2 candidates.  Returns
  // the number of columns changed.
  int applyCostEdits(const PinEdits& edits);
  // Sets the scaled base cost of structural j (raw: no d update), keeping
  // the edit list and the verification objective consistent.
  void setBaseCost(int j, double scaledCost);
  // Some collected candidate is wrong-signed (phase-2 tolerance rule).
  bool candidatesDualInfeasible();
  bool phase2Violated(int v) const;
  // Primal simplex phase 2 from a primal feasible basis until dual feasible.
  // Codes as primalCleanup plus 4 (unbounded, verified).
  int primalPhase2(const PinRequest& request);
  // The C3 cleanup after shift removal: primalPhase2 in solves with cost
  // edits (or cleanupUsesPhase2), else primalCleanup.
  int cleanupPrimal(const PinRequest& request);
  // Ends the solve for a primal code (1 Unreliable(primalFailReason_), 3
  // IterationLimit, 4 Unbounded, 5 Unreliable(UnprovenUnbounded), 6
  // TimeLimit, 7 Unreliable(Interrupted)): true.  0: false; 2: dual
  // infeasibilities repaired (flip boxed, shift the rest), false.
  bool endPrimal(int code, PinResult& res);
  PinDecline primalFailReason_ = PinDecline::kDualInfeasibleAfterShift;
  // Bound perturbation of the running phase 2: restores the true bounds;
  // nonbasics at a perturbed bound move back (one batched FTRAN), basics
  // are re-marked.
  void removeBoundPerturbation();
  // Unblocked improving ray of entering q (direction dir, alphaCol_ holds
  // B^{-1} a_q): verified in original units together with a fresh primal
  // feasibility check of the current point.
  bool verifyUnbounded(int q, double dir);
  bool exactRayCertificate(int q, double dir);
  // Primal simplex phase 2 from a primal feasible basis until dual feasible
  // (after shift removal, C3).  0 done, 1 numerical trouble, 2 primal
  // infeasibility appeared (back to the dual loop), 3 iteration limit.
  int primalCleanup(const PinRequest& request);
  bool removeShifts();
  // Nonbasic reduced costs have the sign their status demands (tolD).
  bool dualFeasible() const;
  // An unboxed nonbasic wrong-signed beyond unboxedCleanupTol * tolD.
  bool unboxedWrongSign() const;
  // Optimality verification from fresh values (M2-review MED 4): structural
  // values within bounds, row activities A x (recomputed from x) within the
  // row bounds, reduced costs c_j - y^T a_j recomputed from the row duals
  // with the signs their statuses demand, all at 1e-7 in original units;
  // resets the objective to c^T x.  O(nnz(A) + n + m).
  bool verifyOptimal();
  // Incremental form (M4): after a fully verified Optimal, only what moved
  // since is rechecked: structurals whose value, bounds or status changed
  // (value deltas update a persistent A x), rows whose bounds changed or
  // whose activity moved, and every column meeting a row whose dual moved.
  // Unchanged columns keep their verified d_j (y on their rows did not
  // move) and unchanged rows their verified activity.  Returns -1 when the
  // dirty set is too large (caller runs the full pass).
  int verifyIncremental();
  bool verifyFullPass();
  void invalidateVerifyBase() {
    if (!vBaseValid_) return;
    vBaseValid_ = false;
    for (int32_t v : vDirtyVars_) vVarFlag_[size_t(v)] = 0;
    for (int32_t i : vDirtyRows_) vRowFlag_[size_t(i)] = 0;
    vDirtyVars_.clear();
    vDirtyRows_.clear();
  }
  // Records a variable whose value, bounds, status or reduced cost changed.
  void touchVar(int v) {
    if (vBaseValid_ && !vVarFlag_[size_t(v)]) {
      vVarFlag_[size_t(v)] = 1;
      vDirtyVars_.push_back(v);
    }
  }
  // Records a row whose dual y_i changed.
  void touchDualRow(int i) {
    if (vBaseValid_ && !vRowFlag_[size_t(i)]) {
      vRowFlag_[size_t(i)] = 1;
      vDirtyRows_.push_back(i);
    }
  }
  void touchPositions(const IndexedVector& byPosition) {
    if (!vBaseValid_) return;
    const int32_t* const idx = byPosition.index();
    for (int a = 0, c = byPosition.count(); a < c; ++a) touchVar(state_.head[size_t(idx[a])]);
  }
  void applyBound(int v, double lo, double up, IndexedVector& g);
  void setBoundsRaw(const PinEdits& bounds);
  void applyColumnDelta(IndexedVector& g);
  void addColumnTo(int v, double scale, IndexedVector& g) const;

  // Warm solve body (solve() adds the R10 start dump around it).
  PinResult solveWarm(const PinEdits& edits, const PinRequest& request);
  // R10 diagnostic (HBS_PIN_START_DUMP=path): the LP (original units), the
  // start statuses and bounds before / after the edits of every warm solve
  // that pivots, for the offline same-start bench (pin-start-bench).
  void dumpStart(const LpBasis& start, const std::vector<double>& lo0, const std::vector<double>& up0,
                 const PinRequest& request, const PinResult& res);

  // Iteration.
  PinResult iterate(const PinRequest& request, PinResult result);
  void perturbAtEntry(bool repair = true);
  void adaptPerturb();  // R2: perturbAtEntry from the adaptive trigger
  // R17: gathers posX_ .. posCost_ from head (posValid_ afterwards).
  void gatherPositionArrays();
  // R17 diagnostic (posCheck): aborts unless the position arrays equal the
  // variable arrays through head bitwise.
  void checkPositionArrays(const char* where) const;
  int selectLeavingRow();
  void price(const IndexedVector& rho);
  // M7b: row-wise PRICE of a per-solve rho weighted by row lengths; false
  // (nothing done) when its rows hold more than rowwiseDualFraction of A.
  bool priceRows(const IndexedVector& rho);
  std::vector<int32_t> rowList_;  // priceRows scratch
  bool priceRowsCheaper(const IndexedVector& rho) const;
  bool cutoffProven(double cutoff);
  // L(y) with fresh y (current costs) and original costs in d~ (C5); false
  // (bound = -inf) when a selected bound is infinite.  Leaves y and d~ in
  // boundY_ / boundD_ (scaled).
  bool lagrangianBound(double& bound);
  bool lagrangianBoundFrom(bool baseCosts, double& bound);
  double lagrangianTarget_ = kLpInf;  // cutoff of the running check (early accept)
  // M7b cutoff screen: c^T x with the original costs at the current point,
  // the y0 Lagrangian bound before its wrong-sign and relaxed-bound charges
  // (an upper estimate, no matrix pass).  Only a filter: claims are C5's.
  double cutoffScreen();
  std::vector<int32_t> costNz_;   // variables with a nonzero original cost (screen)
  bool costNzDirty_ = true;
  // The cutoff trigger (iterate): screen / full check with geometric
  // back-off; true = Cutoff proven.  atShiftRemoval: the check before the
  // shifts are removed (no cadence, one per iteration).
  bool cutoffTrigger(double cutoff, bool atShiftRemoval);
  // Iterative refinement of a dense row-space solution y of y^T B = target
  // (target by basis position), steps rounds.
  void refineRowSolution(double* y, const double* target, int steps);
  bool farkasProven(int r, double sign);
  void finish(PinResult& result, PinStatus status, PinDecline reason);
  double scaledObjectiveToOriginal() const;
  double trueObjective() const;

  // Data.
  bool loaded_ = false;
  int n_ = 0, m_ = 0;
  uint64_t generation_ = 0;
  // M11b: checkpoint() stamps, per instance (a stamp is only compared with
  // the export cache of this workspace, PinWorkspace::exportStamp), so
  // engines on different threads share no counter.
  uint64_t checkpointStamps_ = 0;
  LpData lp_;
  EligibleRows elig_;
  BasisFactor factor_;
  Tolerances tol_;
  DualState state_;
  DualState expandScratch_;  // activation of lean checkpoints
  std::vector<uint8_t> activateDiff_;  // n + m: activation's per-variable diff flags
  RatioTest ratio_;
  // n + m scaled LP costs (logicals 0): the loaded model's, changed by cost
  // edits (state: checkpointed as a diff list, restored by activate).
  std::vector<double> baseCost_;
  std::vector<uint8_t> costEdited_;   // n: base cost may differ from the model's
  std::vector<int32_t> costEditList_;  // columns flagged in costEdited_
  // Primal phase 2: candidate set (list + flags, n + m), Devex weights,
  // whether the list is complete, whether the state was dual feasible
  // before this solve's edits (an Optimal finish), whether this solve
  // carried cost edits.
  std::vector<int32_t> pCand_;
  std::vector<uint8_t> pInCand_;
  // R4: entering candidates whose ratio-test pivot was below 1e-7, skipped
  // until the next basis change of the run (then the run declines only
  // when every candidate is rejected).
  std::vector<uint8_t> pRej_;
  std::vector<int32_t> pRejList_;
  std::vector<int32_t> prPos_;  // primal ratio test candidates (R4)
  std::vector<double> prT_, prRate_;
  std::vector<double> pWeight_;
  std::vector<uint32_t> pwStamp_;  // pWeight_ valid iff stamp == pwRun_
  uint32_t pwRun_ = 0;
  bool pCandComplete_ = false;
  bool dualFeasibleKnown_ = false;
  bool costEditSolve_ = false;
  bool primalPhase2Ran_ = false;  // in this solve
  // Bound perturbation of the running phase 2: variable, side (1 lower,
  // 2 upper), true bound; flags (n + m).
  std::vector<int32_t> pbVar_;
  std::vector<uint8_t> pbSide_;
  std::vector<double> pbBound_;
  std::vector<uint8_t> pbFlag_;
  std::vector<double> scale_;     // n + m positionScale (power of two)
  std::vector<double> tolP_, tolD_;  // n + m scaled tolerances
  // R17: the basic values, bounds, primal tolerances and costs by basis
  // position (posX_[r] == x[head[r]] etc.), as the reference solver keeps
  // its basic arrays, so the update loop and the infeasibility marks of
  // long update columns read contiguous position arrays instead of five
  // n + m arrays through head (R11: 5-8 ns per entry on 50-80%-dense
  // columns of 63k positions).  x stays the canonical store (the loop
  // writes both).  Valid only across consecutive ordinary dual iterations
  // of one solve (posCarry_): any refactor, repair, cleanup or other
  // non-pivot step in between drops it, and the next long column gathers
  // it afresh (O(m)).
  DoubleArray posX_, posLower_, posUpper_, posTolP_, posCost_;
  bool posValid_ = false;
  bool posCarry_ = false;
  bool xStale_ = false;  // posLazy: x[head[r]] behind posX_[r]
  void flushPositionX() {
    if (!xStale_) return;
    const int32_t* const h = state_.head.data();
    double* const x = state_.x.data();
    const double* const b = posX_.data();
    for (int r = 0; r < m_; ++r) x[h[r]] = b[r];
    xStale_ = false;
  }
  // Scratch.
  IndexedVector rowRhs_;   // dim m: unit vector / cost vector by position
  IndexedVector rho_;      // dim m: BTRAN result by row
  IndexedVector alphaRow_; // dim n + m
  IndexedVector alphaCol_; // dim m by position
  IndexedVector tau_;      // dim m by position
  IndexedVector colRhs_;   // dim m by row (flip / edit columns)
  IndexedVector flipCol_;  // dim m by position
  std::vector<double> denseRow_;  // m scratch
  std::vector<double> rayDense_;  // m scratch (ray under check), zero between uses
  std::vector<double> refineScratch_;  // m scratch (refinement residual by position)
  std::vector<double> actScratch_, actAbsScratch_, yScratch_;  // m scratch (verification)
  std::vector<int32_t> rowNnz_;  // m: entries per row
  // Incremental verification base (valid after a successful full pass):
  // A x and sum |a_ij x_j| per row, structural values and c^T x at the last
  // verification, update counts per row since the full pass.
  bool vBaseValid_ = false;
  int vSinceFull_ = 0;
  std::vector<double> vAct_, vActAbs_, vX_;
  std::vector<int32_t> vUpd_;
  double vObj_ = 0, vObjC_ = 0;
  std::vector<uint8_t> vVarFlag_, vRowFlag_, vColStamp_, vActRow_;
  std::vector<int32_t> vDirtyVars_, vDirtyRows_, vCols_, vRows_;
  // Verified reduced costs d_j^v (structurals), the full pass's rounding
  // allowance at their last fresh computation, the charged drift of the
  // delta updates since, and the verified row duals y^v.
  std::vector<double> vD_, vDAllow_, vDErr_, vY_;
  std::vector<int32_t> vDeltaCols_;
  std::vector<uint8_t> rejected_; // m: rows rejected in this solve
  std::vector<int32_t> rejectedList_;
  std::vector<int32_t> refactorScratch_;
  std::vector<uint8_t> targetBasic_;   // n + m scratch (exchange path)
  std::vector<uint8_t> eligFlags_;     // n scratch (rebuildEligible)
  std::vector<int32_t> eligDiff_;      // changed columns (rebuildEligible diff)
  std::vector<int32_t> enterList_, leavePos_;
  std::vector<int32_t> shiftedScratch_;
  std::vector<double> carriedWeight_;  // n + m, 0 = none (carryWeights)
  std::vector<double> shiftAmountScratch_;
  // Artificial bounds (dual phase 1): side per variable (0 none, 1 upper,
  // 2 lower; the true bound on that side is infinite), the list of placed
  // ones, the number still active, and M of the running solve (0 = not yet
  // computed).
  std::vector<uint8_t> artSide_;
  std::vector<int32_t> artList_;
  int artCount_ = 0;
  double artM_ = 0;
  // Adaptive phase 1 (dualPhase1 = 3): choice of the running solve (-1
  // undecided, 0 shifts, 1 phase 1), primal iterations at its start, EWMA
  // of the cleanup iterations of shift-path solves, their samples, and
  // decisions taken (exploration counter).
  int solvePhase1Choice_ = -1;
  int64_t primalIters0_ = 0;
  double shiftCleanupEwma_ = 0;
  int64_t shiftSamples_ = 0;
  int64_t phase1Choices_ = 0;
  bool needPhase1_ = false;   // a wrong sign was left for the aux phase 1
  bool phase1Active_ = false; // the aux phase 1 bounds are installed
  bool phase1Resume_ = false;  // R21: see phase1LimitKeep
  // Effective unboxedCleanupTol of the loaded LP (R21).
  double unboxedTol() const {
    return phase1LargeRows > 0 && m_ >= phase1LargeRows && unboxedCleanupTolLarge > 0 ? unboxedCleanupTolLarge
                                                                                      : unboxedCleanupTol;
  }
  std::vector<double> p1Lower_, p1Upper_;  // n + m: true bounds during it
  // Per solve.
  int itersSinceRefactor_ = 0;
  int maxUpdates_ = 64;          // own refactor trigger (halved on drift)
  // Cost policy (Addendum E2): iterations since x/d were last recomputed
  // from a factor, last measured relative drift (max of primal and dual),
  // a pending fresh recompute, the per-epoch pivot-rejection retry.
  int itersSinceFresh_ = 0;
  double lastPrimalDrift_ = 0, lastDualDrift_ = 0;
  bool ffcPending_ = false;
  bool pivotRetryUsed_ = false;
  bool legacyCapDue() const {
    if (tol_.refactorPolicy == 1 || itersSinceRefactor_ < maxUpdates_) return false;
    // R11: FT / full PFI epochs past the cap end when the cost rule is due.
    return !factor_.extendPastCap(itersSinceRefactor_);
  }
  // x_B, d and the objective from the current factor (no refactor);
  // returns the measured relative drift (cost mode).
  double freshFromCurrentFactor();
  // Solve end (E3): factor-only refactor when the cost rule is due at
  // refactorEndFraction.
  void refactorAtSolveEnd();
  std::vector<int32_t> endHead_;
  int driftCleanRun_ = 0;        // consecutive refactors below the threshold
  int epochUpdates_ = 0;         // updates of the epoch the last refactor ended
  int cleanupRounds_ = 0;
  int polishRounds_ = 0;
  int freshRounds_ = 0;
  int unboxedRounds_ = 0;
  bool dualsDrifted_ = false;
  bool primalDrifted_ = false;
  double lastRelPrimalDrift_ = 0;  // relative x_B drift of the last measured recompute
  double verifyObjErr_ = 0;  // objective error measured by the last verification
  bool polishing_ = false;
  int accuracyFailuresThisSolve_ = 0;
  int shiftRounds_ = 0;
  // pivotLog diagnostics (R4).
  void logDualViolations(const char* tag, int round) const;
  void logRay(const char* tag, int q, double dir) const;
  // Zero-cost ray exemptions (R4).  A nonbasic q whose primal direction
  // (alphaCol_ = B^{-1} a_q) is unblocked, a recession direction (residual
  // checked) and costs nothing up to 1e-9 relative / rayZeroFraction tolD_q
  // has its wrong-signed d_q certified as noise: for the rest of the solve
  // |d_q| <= rayExemptTol_[q] = tolD_q counts as dual
  // feasible in every predicate (dualFeasible, unboxedWrongSign, shift
  // removal, repairs, phase-2 pricing, verification).  Since the refined
  // dual recompute (noiseRay) came first, exemptions are only granted for
  // |d_q| <= tolD_q, i.e. the exported duals stay within the 1e-7 contract.
  std::vector<double> rayExemptTol_;
  std::vector<int32_t> rayExemptList_;
  // 0 not a ray (blocked / residual), 1 strictly improving, 2 zero-cost.
  int rayCertificate(int q, double dir);
  bool exemptRay(int q, double dir);
  int noiseRay(int q, double dir);
  void refineDuals();
  int dualRefineSteps_ = 0;
  int noiseRefines_ = 0;
  std::vector<double> yRefine_, refineTarget_;
  void clearRayExempt() {
    for (int32_t v : rayExemptList_) rayExemptTol_[size_t(v)] = 0;
    rayExemptList_.clear();
  }
  bool rayExempt(int v, double dj) const {
    return !rayExemptList_.empty() && std::fabs(dj) <= rayExemptTol_[size_t(v)];
  }
  int verifyFailuresThisSolve_ = 0;
  int stallCount_ = 0;
  double shiftObjective_ = 0;
  // Entry-perturbation magnitude bounds (load; Koberstein eq. 6.39-6.40).
  double perturbXiMin_ = 0, perturbXiMax_ = 0;
  // Per structural, |xi_j| of the entry perturbation (perturbMagEntry; 0:
  // not perturbable by cost); the sign is applied at use.  Rebuilt when a
  // parameter of the formula or the matrix changes; a column entry when
  // its base cost changes.
  std::vector<double> perturbMag_;
  bool perturbMagValid_ = false;
  double perturbMagKey_[2] = {0, 0};  // xi_max, multiplier of the cache
  int perturbMagScaled_ = -1;
  bool perturbMagZeroOnly_ = false, perturbMagUniform_ = false;
  uint64_t perturbMagSeed_ = 0;
  int64_t perturbMagNnz_ = -1;
  bool perturbMagDensity_ = false;
  void perturbMagEntry(int j);
  // R45: the structurals with perturbMag_ != 0 in ascending order (the
  // entry perturbation visits only these; shiftOf is 0 elsewhere).
  std::vector<int32_t> perturbCand_;
  bool perturbCandValid_ = false;
  uint64_t perturbCandVersion_ = 0;  // bumped at every rebuild
  // R45 shadow duals (perturbShadow): valid from the entry perturbation to
  // the shift removal while only dual pivots changed d; the rows the
  // perturbation's y move would have marked for the verification wait in
  // shadowRows_ (marked when the copy is dropped).
  DoubleArray shadowD_;
  std::vector<int32_t> shadowRows_;
  bool shadowValid_ = false;
  bool shadowRowsAll_ = false;  // the y move was not recorded (reused Delta)
  void dropShadow() {
    if (!shadowValid_) return;
    shadowValid_ = false;
    if (shadowRowsAll_) invalidateVerifyBase();
    else
      for (int32_t i : shadowRows_) touchDualRow(i);
    shadowRows_.clear();
    shadowRowsAll_ = false;
  }
  // R45 perturbation response (perturbReuse): pdD_ = d(xi) for the basis
  // whose positional hash is pdHash_ (carried by the dual pivots),
  // pdXi_[j] the signed xi_j it belongs to, pdStale_ the structurals that
  // were fixed at some pivot since (not priced, so not carried).
  DoubleArray pdD_;
  std::vector<double> pdXi_;
  std::vector<uint8_t> pdStaleMark_;
  std::vector<int32_t> pdStale_;
  uint64_t pdHash_ = 0;
  uint64_t pdCandVersion_ = 0;
  int pdReuses_ = 0;
  bool pdValid_ = false;
  static uint64_t pdMix(int r, int v) {
    uint64_t h = (uint64_t(uint32_t(r)) << 32 | uint32_t(v)) * 0x9e3779b97f4a7c15ull;
    h ^= h >> 29;
    return h * 0xbf58476d1ce4e5b9ull;
  }
  uint64_t basisHash() const {
    uint64_t h = 0;
    for (int r = 0; r < m_; ++r) h += pdMix(r, state_.head[size_t(r)]);
    return h;
  }
  void pdMarkStale(int j) {
    if (!pdStaleMark_[size_t(j)]) {
      pdStaleMark_[size_t(j)] = 1;
      pdStale_.push_back(j);
    }
  }
  void dropPerturbDelta() { pdValid_ = false; }
  // Carries the shadow duals and the perturbation response through a dual
  // pivot (alphaRow_ of the leaving row); returns the shadow step.
#if defined(__GNUC__)
  __attribute__((noinline))
#endif
  double carryPivot(int p, int q);
  // R45 polish check: the last successful verification followed a polish
  // check that found no basic beyond polishFraction * tolP (polishClean_),
  // so the next check needs only the basics changed since (vDirtyVars_).
  // polishCheckClean_ hands the result of this pass's check to the
  // verification right after it (consumed there).
  bool polishClean_ = false;
  bool polishCheckClean_ = false;
  void perturbMagRefresh();
  int degenerateSteps_ = 0;
  bool tieLadderEngaged_ = false;
  bool perturbFreeAborted_ = false;  // R2: this solve's entry perturbation was dropped
  bool perturbFreeSticky_ = false;      // R2: a per-solve drop happened in this LP (modes 3, 4)
  bool perturbFreeStructural_ = false;  // R2: free-column density rule holds (modes 4, 5)
  int numFreeColumns_ = 0;
  bool adaptPerturbed_ = false;     // R2: adaptive perturbation applied in this solve
  double adaptDegenEwma_ = 0;       // R2: EWMA of the zero-dual-step share (mode 2)
  int64_t adaptSamples_ = 0;  // the tie ladder engaged in this solve (counter)  // objective moved by cost shifts (stall test)
  int64_t lastCutoffCheck_ = -1000000;
  int64_t nextCutoffAt_ = 0;     // M7b: first iteration of the next screen / check
  int cutoffBackoff_ = 1;        // ... current back-off after failed full checks (iterations)
  int screenBackoff_ = 1;        // ... current back-off after failed screens
  bool cutoffCrossed_ = false;   // ... the objective crossed the cutoff in this solve
  int64_t solveIterations_ = 0;
  // Last result (exports).
  double lastObjective_ = kLpInf;
  double lastDualBound_ = -kLpInf;
  bool exportBoundDuals_ = false;
  std::vector<double> boundY_;  // m scaled y of the last L(y)
  std::vector<double> boundD_;  // n scaled d~ (original costs) of the last L(y)
  std::vector<double> boundY0_, boundD0_;  // the y0 bound's vectors while the y' bound runs
  std::vector<double> dRowScratch_, magRowScratch_;  // n: row-wise reduced costs (M7b)
  std::vector<long double> dlRowScratch_;            // n: row-wise L(y) sums (M7b)
  std::vector<double> zeroCost_;                     // n zeros (row-wise Farkas sums)
  bool denseA_ = false;                              // nnz(A) >= denseRatio (n + m) (M7b)
  double rowwiseFraction() const { return denseA_ ? rowwiseDualFraction : 0.0; }
  std::vector<int32_t> rayIndex_;
  std::vector<double> rayValue_;
  bool hasRay_ = false;
  std::vector<double> primalRay_;  // n (exactRayCertificate)
  bool hasPrimalRay_ = false;
  Counters counters_;
  uint64_t rng_ = 0x2545F4914F6CDD1Dull;
  // S2b (HBS_PIN_FROZEN_RANDOM=1): the random factors u of the repair
  // margin (shiftTarget), the tie ladder and the stall perturbation are a
  // hash of (perturbSeed, variable, purpose) instead of draws from the
  // running stream rng_, so a variable gets the same factor at every solve
  // of the epoch (native: simplex_freeze_random_vectors).  The entry
  // perturbation is per-column hashed in either mode.  Measured (S2b,
  // 4 seeds, node-limited): no tree effect beyond seed noise (OR30x100
  // gap at 100k nodes 4.0-6.8% vs 4.8-6.8%, ic97 / panel unchanged), so
  // off; kept as a deterministic knob.
  bool frozenRandom = false;
  double drawUniform(int v, uint64_t purpose);
  std::chrono::steady_clock::time_point solveStart_;

  // ---- M7 census of margin deferral (B.5), HBS_PIN_DEFER_CENSUS=1 ----
  // Shadow simulation: nothing is deferred; per variant (norm inf/1,
  // threshold multiplier c) the deferred set, budgets and heap pops are
  // tracked against the exact values.  Summary on stderr at destruction.
 public:
  ~DualSimplex();
 private:
  struct DeferCensus {
    bool on = false;
    std::vector<double> rowL1, rowLinf;  // scaled row norms
    std::vector<double> ring;            // last dx_inf (structural)
    std::vector<double> ring1;           // last dx_1
    size_t ringPos = 0;
    double Ginf = 0, G1 = 0;
    int64_t iterations = 0, classifications = 0, slackRows = 0, a21Total = 0;
    int64_t hist[6] = {}, histA21[6] = {};  // budget / (mean dx * maxUpd): <.01 <.1 <.25 <1 <4 >=4
    struct Var {
      int norm = 0;  // 0 inf, 1 one-norm
      double c = 4;
      std::vector<uint8_t> on;
      std::vector<double> key;
      std::vector<std::pair<double, int32_t>> heap;
      int64_t pops = 0, redefers = 0, acts = 0, entryActs = 0, deferredRows = 0, viol = 0;
      double lambdaSum = 0;
      int64_t defA21 = 0;  // current deferred A21 nnz
    } var[6];
    int64_t curA21 = 0;
    std::vector<int32_t> a21Row;
    uint64_t epochId = 0;
    // Oracle: deferred from the classification until the first iteration
    // with margin <= 10 tolP (exact values), compact-style activation.
    std::vector<uint8_t> oracle;
    std::vector<int32_t> oracleList;
    int64_t oracleA21 = 0, oracleActs = 0, oracleRows = 0;
    double oracleSum = 0;
    // Split bound: |d act_i| <= |a_i[S0]|_1 max_{S0}|dx| + sum_{movers not in S0} colMax_j |dx_j|.
    std::vector<double> colMax, rowS0;   // n, m
    std::vector<uint8_t> inS0;           // n
    double GS = 0, GN = 0;
    std::vector<uint8_t> son;
    std::vector<double> sKeyS, sKeyN;
    int64_t sA21 = 0, sActs = 0, sRedef = 0, sRows = 0;
    double sSum = 0;
    std::vector<double> dxs;  // all dx_inf samples (median)
  } dc_;
  void censusClassify(bool entry);
  void censusIteration(double dxInf, double dx1);
  double censusMargin(int i) const;
};

}  // namespace pinlp

#endif
