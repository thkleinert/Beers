# Lambda cleanup

Design rationale, experiment results, and decision records migrated from
source comments (2026-08-14). Code keeps the contracts; this file keeps the why.

# Staged from source comments: lambda cleanup

## Default-ON flip: the full-corpus measurement (from HighsLambdaCleanup.cpp, lambdaCleanupEnabled)

HBS_LAMBDA_CLEANUP was flipped to default ON after measuring it on the full
curated set (434 instances, -t 300, -j 1) against the same binary with the
flag off:

- 328 solved vs 320, ZERO instances lost;
- geomean time 0.70 vs 0.80 (-11.8%);
- shifted geomean (+10) 3.15 vs 3.72 (-15.4%);
- 756k nodes against 2035k -- the search tree is cut by 63%.

The eight gains are bab2_0_100, bab6_0_100, ex10_0_100, ex10_50_50,
lseu-0.900000, mod010-0.500000, nursesched-sprint02_0_100 and
satellites2-40_0_100, every one of them a 300s timeout turned into a proof.

## Uniform vs gap weighting (from HighsLambdaCleanup.cpp, objective swap in run)

Default is uniform: w_i = 1.0 per violated-partner pair.
HBS_LAMBDA_CLEANUP_W=gap restores w_i = |partner value|, the true
complementarity gap sum w_i lambda_i, whose optimum 0 certifies that a
complementary point exists at the node.  Uniform gives up that exact-gap
reading -- but an optimum of 0 still means every violated pair's dual can be
driven to zero, which is the property the incumbent overlay and the
load-bearing test actually use, so the soundness contract survives.

Measured over 434 instances at -t 300, uniform is the better weighting under
BOTH ranks, and the effect is independent of the rank:

- veto:    geomean 0.976, nodes 0.963, 73 faster / 47 slower, +1 solved
- product: geomean 0.984, nodes 0.923, 68 faster / 44 slower, +1 solved

The shared gain is satellites2-60-fs_0_100 (~73s against a 300s timeout
under both ranks, so it is the WEIGHTING that wins it, not the rank).  Under
product it additionally recovers biella1_0_100 (37.1s against a timeout) at
the price of mod010-0.500000 (257s of a 300s budget, i.e. the marginal one)
-- a 2-for-1 trade.
# Lambda cleanup — narratives moved from highs/mip (staging)

## Rank-mode measurements and the guarded dead end (from HighsComplementarityBranching.cpp, complBranchCleanupRerank; formerly HighsSearch.cpp)

Two ranking modes over the raw survivors (HBS_LAMBDA_CLEANUP_RANK). Two
independent choices sit behind them: which pairs may WIN (all, or only those
whose cleaned dual stays positive), and which dual enters the SCORE (raw, or
cleaned).

* product (DEFAULT): no filter, score with the CLEANED dual, which replaces
  the arbitrary vertex value in the score.
* veto (HBS_LAMBDA_CLEANUP_RANK=veto): filter on the cleaned dual, score
  with the RAW one. Branch on the most-violated pair, but only among the
  ones stationarity actually forces (load-bearing) -- the property the
  incremental root basis lineage selects for implicitly.

MEASURED, 434 curated instances, -t 300 (see also the older 10-seed paired
sweep whose interKP-1/interKP-2/general20-4 regressions no longer reproduce
-- it predates the bound-pairs merge).

Under the DEFAULT uniform weights product beats veto on every metric with NO
flips in either direction: geomean 0.965, shifted geomean (+10) 0.959, 15%
fewer nodes, 66 faster / 40 slower, both at 328 solved. That is what makes
it defaultable.

Under the OLD gap weights it was a wash and NOT safe to default: 3.5-4.3%
faster on the geomeans with 11% fewer nodes, but at EQUAL solved count (327
each), because its one win (mod010-0.500000, 257s of a 300s budget) was paid
for by one decisive loss -- biella1_0_100, which veto closes in 479 nodes /
33.7s and product did not close in 300s / 16295 nodes, never finding a
primal solution at all. Verified a rank effect and not a build artifact:
veto solved it identically on the pre-fix and post-fix binaries (479 nodes,
33.70s vs 33.76s). Uniform weights remove that loss.

Why it failed there: scoring with the cleaned dual discards the violation
magnitude that says how badly a pair is violated at the CURRENT point, so
the pick is driven by cleanup output instead. Measured on that instance,
product overrides the raw pick at 98.1% of nodes (picks-changed 15299 of
15591 calls) against veto's 12.1% (58 of 478), while the cleanup zeroes
54.5% of duals vs 2.8% -- the zeroed pairs' scores collapse to ~0 and the
argmax turns arbitrary. Cleanup then costs 67.2s of the 300s budget, against
veto's 1.15s.

DEAD END, do not re-try: a third "guarded" mode -- product's score with
veto's positivity filter -- was implemented and measured on the theory that
product was promoting pairs the cleanup had zeroed. It was not. Guarded is
IDENTICAL to product on biella1_0_100 (16319 nodes, 15610 calls, 15312
picks-changed, every digit matching) and on interdiction45-1 /
general20-20-10-20-20-4 / 2AP05-1 / weish10.dat-100, differing only
marginally on enigma-0.500000 (53697 -> 52620 nodes) and mod010-0.500000
(14200 -> 14225). The filter essentially never binds, because product's
picks DO have a positive cleaned dual -- it just orders them badly. The win
and the blowup share one cause, the cleaned dual in the score, and no
admissibility filter separates them.

## Committing the cleaned winner (from HighsComplementarityBranching.cpp, cleaned-winner commit; formerly HighsSearch.cpp)

Committing a different column with the raw winner's pin branches the wrong
bound spec, which makes no-op children (observed as an openNodesToQueue
spin) or an unsound wrong-side pin -- hence the cleaned winner is committed
with EVERY per-winner field the raw loop assigns, including the bound-aware
pin (col_boundtype/col_boundval). Branching points stay the RAW clamped
values: they feed pseudocost observations, which must describe the node the
child was actually cut from -- only the RANKING used cleaned duals.

## The col_value branching-point bug (from HighsComplementarityBranching.cpp, cleaned-winner commit; formerly HighsSearch.cpp)

The branching POINT is the column VALUE, not the residual (pseudocost deltas
are boundval - point). They coincide only for the historic at_upper=false,
bound_val=0 encoding; every bound pair with a finite ub is at_upper=true
with bound_val=ub, where primal = ub - col_value. Storing the residual there
fed every pseudocost observation of a cleanup-overridden pick the wrong
delta (and mis-tested the "branching_point != boundval" skip gate). Same
class as the pin fix in 41bc605d3, which synced col_boundval/col_boundtype
after the bound-pairs merge and missed col_value.

## Re-deriving a user solution's duals (`repairAtFixedPrimal`, `HBS_USERSOL_DUAL_REPAIR`)

The root heuristics solve the follower on *their own* model -- greedy's
completion LP, PADM's second block -- and hand back whichever optimal dual
basis that LP happened to land on.  That basis knows nothing about the KKT
model's dual-side presolve reductions (dead rows, released bounds,
duality-fixed sides, elastic lambda pins, the C1.d dominated-bound skips),
each of which pins a dual column.  `solutionFeasible` then rejects the whole
candidate on a *bound* violation -- and the primal part it threw away was
often the optimum.  Measured cost on `atlanta-ip_0_100` when C1.d merged:
greedy-root produced 81.2482 at 0.5s (the true optimum, and the root dual
bound was already 81.2432), the gate discarded it over `bound = 7.745e-06`,
and the solve then timed out at 300s with **no primal bound at all**.

The repair does not patch the duals rule by rule.  It discards them and
solves for them: with `(x, y)` FIXED, complementarity stops being a
disjunction -- a pair whose primal side is slack forces its dual to the value
closest to zero its model bounds allow, a tight one leaves the dual free, and
both are plain bound fixings.  What is left is an LP over the dual block
(stationarity rows, dual signs, the model's own column bounds, which *are*
the presolve pins), reusing the cleanup's existing closure structure on a
worker of its own.  Feasible => duals consistent with every reduction,
present and future.

### Why min-violation, not feasibility-with-slack

The first cut of this reused `run()`'s per-call row relaxation
(`rl -= shift + feastol`).  `run()` relaxes because for BRANCHING a witness
that satisfies stationarity to within feastol is no worse than the raw dual
vertex, which satisfies it only to tolerance anyway.  For CERTIFICATION that
slack is exactly what the gate measures, and the LP spends all of it -- it
has no reason not to.  Measured on `atlanta-ip_0_100`:

| | bound | row | complementarity |
|---|---|---|---|
| no repair (user-solution gate) | 7.745e-06 | 0 | 6.424e-09 |
| repair, feastol-relaxed rows | 0 | **8e-06** | 6.385e-15 |
| repair, elastic min-violation | 0 | **0** | 0 |

So the mechanism was right and the formulation was wrong: the pinned-mu bound
violation and the complementarity gap both went away, and a fresh
stationarity violation of about feastol took their place.

The fix is to make the miss a *measured number* instead of a baked-in
allowance.  In the elastic build the closure rows keep their EXACT bounds and
every finite side gets a slack column at `[0, inf)` with cost 1, so the LP
minimises the total row violation and each slack's value is that row's own
violation.  L1 rather than L-infinity because min-max needs either a shared
`t` bounded above every per-row slack (more columns, not fewer) or the rows
split one-sided; the sum bounds the max, a sum optimum of 0 gives a max of 0,
and the *max* is what gets reported and tested.  Unit weights, not row-scaled
ones, because `solutionFeasible`'s row test is absolute too.  On
`atlanta-ip_0_100` the achieved residual is exactly 0 -- an exact dual
completion existed all along; the old formulation simply never asked for one.

### One tolerance, and a second gate

Everything in `repairAtFixedPrimal` is measured against
`options_mip_->mip_feasibility_tolerance` -- read from the gate that will
judge the result, not from `mipdata.feastol`, with an assert tying the two.
Both uses depend on it: the complementarity fixings are only correct because
pinning the dual whenever `|primal| > certtol` is what drives
`min(|primal|, |dual|)` to 0 under the gate's own measure, and the residual
test is the same absolute row infeasibility the gate computes.

The reduced-space residual is nevertheless a *proxy*: postsolve reconstructs
eliminated rows and columns from the surviving ones, so a reduced-space miss
is not the original-space miss (which is how a feastol relaxation showed up
as 8e-06 above).  The caller therefore postsolves the repaired point and runs
`solutionFeasible` on the ORIGINAL model -- the identical function, the
identical tolerance, that rejected the candidate a few lines earlier.  The
contract is then exact: **the repair is accepted only if the repaired point
passes the same test the original failed.**  A still-infeasible repair is
dropped rather than handed to `addIncumbent`, so it can never be stored as
the reported solution.

Every attempt reports: accepted at `kInfo` with the residual, over-tolerance
/ still-violating / not-taken-by-the-incumbent-gate at `kWarning`.  None of
those lines is reachable for a candidate that certified on its own, so a
healthy solve stays silent -- but a repaired candidate never vanishes without
a word, which is what an earlier draft did.

### Coverage limits (not defects)

* The cleanup's structure guard (`max_float = max(2*num_seed, num_col/2)`)
  makes the whole structure refuse and stay inert when the closure escapes
  the dual block.  The repair is simply unavailable there and says so.
* A pair whose dual did not make the float set cannot be fixed; it keeps the
  candidate's own value.  A missed repair, never an unsound one -- the
  original-space re-certification is downstream of it.
* An INTEGRALITY violation is on an integer, hence primal, column: out of
  reach of any dual re-derivation, so the LP is not paid for there.

### What it did to the affected instances (-t 300 -j 1, vs results/c1d-dombound-300)

Only 10 of the 434 curated instances ever hit the discard warning, so this is
a narrow path.  On them:

| instance | baseline primal | with the repair |
|---|---|---|
| `atlanta-ip_0_100` | Time limit, **inf** | **Optimal 81.248203246** at 0 nodes |
| `nursesched-medium-hint03_0_100` | Time limit, **inf** | 44254.5333333 (dual bound unchanged) |
| `OR30x250-0.25_9.dat-0` | 50579.4172433 | **48445.5476758** |
| `OR30x500-0.25_2.dat-50` | 99287.1513699 | **98342.1018425** |
| `momentum1_0_100` | Optimal (bound viol. 20.71 discarded) | same optimum, violation repaired to 0 |
| `biella1_0_100`, `tree-50_1-5-5_007` | Optimal | identical |
| `netdiversion_0_100` | Time limit, inf | unchanged |
| `neos-4722843-widden_50_50` | Time limit | identical (see below) |
| `cmflsp50-24-8-8_0_100` | 55226892.4846 | 65240455.2837 (see below) |

Soundness spot-check over 40 instances that solve fast at baseline: 40/40
objectives identical, maximum relative difference 0.0e+00.

`netdiversion_0_100` is a correct non-repair for two reasons at once: the
candidate's bound violation is 1e+05, nothing a dual pin explains, and its
dual block is 214400 pairs, so the auxiliary LP hits its 10000-iteration
limit.  That is reported as "the auxiliary LP reached no verdict", never as a
claim that no completion exists.

`neos-4722843-widden_50_50` and `cmflsp50-24-8-8_0_100` were both A/B'd
deterministically on one binary (`HBS_DETERMINISTIC=1`,
`HBS_USERSOL_DUAL_REPAIR=0/1`), because the wall-clock heuristic budgets make
raw log-to-log comparison unreliable (see docs/determinism.md):

* widden is IDENTICAL both ways.  The repair runs and correctly refuses --
  residual 78.125, far over the tolerance -- so the candidate is discarded
  exactly as before.  An earlier non-deterministic pair that showed 4759 vs
  4107 was heuristic noise, not this change.
* cmflsp is a genuine loss, and the cause is the COMPLEMENTARITY ROOT PROBE,
  not the repair.  The probe already eats 284.74s of the 300s budget on this
  instance.  Accepting an incumbent makes `addIncumbent` fire a second root
  probe (294.39s), leaving the tree 1.90s and 0 nodes instead of 11.64s and
  14 nodes -- and it was in those 14 nodes that the baseline's
  `transformNewIntegerFeasibleSolution` repair LP found the better point.
  The re-derived candidate itself is clean (residual 0, all violations 0).
  Instances where the probe owns the budget will trade like this whenever
  anything hands them an earlier incumbent; the lever is the probe's budget
  share (docs/compl_probe.md), not this path.

## Per-call simplex choice and path-keyed bases

Two opt-in levers for the branching cleanup LP (2026-10-16, ported from
`perf/lambda-cleanup-aux` onto the sparse-update lane; re-ported onto the LP
interface on 2026-10-18, see [below](#on-the-lp-interface)). Every solve is
still the backend's full solve with its final status validation
(`Highs::run()` and its final KKT/status checks on the HiGHS backends).

`HBS_LAMBDA_CLEANUP_CHOOSE_SIMPLEX` sends a warm call whose start is primal
feasible (typically after a weight-only change) to primal simplex instead of
dual phase 1 / cost shifting. `HBS_LAMBDA_CLEANUP_PATH_BASIS` warm-starts a
call that does not continue the previous call's path from the deepest
matching ancestor's stored basis. Both change the returned vertex, so trees
move.

### On the LP interface

The first port (f3fbee463d, on the pre-interface #23 stack) set HiGHS's
`simplex_strategy` = choose on a raw `Highs` and read the variant that ran
through a new raw accessor. On the interface both levers are neutral:

- **Method.** The cleanup decides per warm solve and names the method in
  `LpSolveRequest::method` (`kPrimalSimplex` or `kDualSimplex`); cold
  retries and the mixed-row probe keep `kDefault`, as with the levers off.
  HiGHS's choose rule (primal iff the warm basis has no primal
  infeasibility) is evaluated by the cleanup itself
  (`warmStartPrimalFeasible`): it keeps the column values and row
  activities of the last optimal solve (or of the installed path basis) and
  reads the current statuses and bounds through the interface. The start is
  known feasible when every nonbasic variable still sits at the bound its
  status names and every basic value is within its current bounds
  (tolerance 1e-7, HiGHS's default primal feasibility tolerance). A nonbasic
  variable whose bound moved shifts the basic values in a way only a
  factorization knows; the cleanup then picks dual. This is conservative
  where HiGHS's own test would have found such a start still feasible, and
  costs no factorization.
- **Bases.** The path store holds `LpBasis` values from `getBasis()` and
  installs them with `setBasis()`; the backend payload (the HiGHS backends'
  carried DSE weights) is copied, never read. Under the choice, a slot also
  keeps its basis's start values, so an installed ancestor can be tested; the
  memory budget counts them (about `17 (n + m)` bytes per slot instead of
  `9 (n + m)`).
- **Guard and capability.** The size guard reads the dimensions of the
  `LpModel` the cleanup builds. A backend without
  `kLpCapabilityPrimalSimplex` keeps its default method (counted under
  `guarded`).
- **Stats.** `primal=` / `dual=` split by the requested method; `picks=`
  counts the warm solves sent to primal / dual.

No raw `Highs` accessor and no escape hatch was added (the tagged-cast count
stays 0). Knobs off, the requests are those of the #25 tip: the
[validation](#re-port-validation) is bitwise.

### Size guard derivation (`CHOOSE_SIMPLEX=1`)

One unguarded pass (`=2`) against the default on motherbase (40 s, `-j 1`,
set50 plus OR30x250, air03-0.1, cap6000-0.9, enigma-0.9, mine-166-5,
mitre-0.1; trees differ, so per-call figures are not on identical calls):

| LP | n x m / nnz | nnz/(n+m) | ms/call ratio | primal / dual us per iteration |
|---|---|---:|---:|---|
| nw04-0.1 | 17532 x 8748 / 76294 | 2.90 | 0.42 | 389 / 93 |
| mine-166-5_0_100 | 5256 x 416 / 11056 | 1.95 | 0.56 | 57 / 37 |
| irp_0_100 | 20351 x 10157 / 69823 | 2.29 | 0.62 | 561 / 174 |
| eil33-2_0_100 | 4548 x 2258 / 26845 | 3.94 | 0.62 | 129 / 56 |
| air03-0.1 | 2244 x 1060 / 9429 | 2.85 | 0.69 | 58 / 45 |
| neos-686190_0_100 | 7229 x 1829 / 15841 | 1.75 | 0.91 | 77 / 48 |
| drayage-25-23_0_100 | 14542 x 5545 / 36035 | 1.79 | 1.06 | 83 / 57 |
| mitre-0.1 | 2496 x 1071 / 5939 | 1.66 | 1.07 | 24 / 12 |
| neos-950242_0_100 | 28636 x 2641 / 36124 | 1.15 | 1.07 | 196 / 113 |
| nexp-150-20-8-5_0_100 | 21149 x 10059 / 57926 | 1.86 | 1.07 | 403 / 30 |

All 37 LPs with `n + m < 3000` were at 0.63-1.02 (median 0.93).
Iteration counts fall in every case; what differs is the cost per primal
iteration. Both variants share the FTRAN/BTRAN/PRICE work, which scales with
the nonzeros touched. Primal adds passes over all `n + m` variables (column
choice, dual and weight updates), and on this stack it also maintains the
dual steepest-edge weights (one extra FTRAN per primal iteration;
`HEkkPrimal::updateDualSteepestEdgeWeights`), so a later dual call need not
recompute them. When `n + m` is large and nonzeros per variable are few, the
passes dominate (nexp: 13x per iteration) and outweigh the saved iterations.
The guard therefore allows primal when `n + m < 3000` or
`nnz >= 1.9 (n + m)`, decided once per LP build from the structure (no
clock). It keeps dual on all five losers above and gives up the 0.91 of
neos-686190. The thresholds are calibrated on this single pass. The
loss/gain line is the ratio of per-variable passes to shared sparse work,
not a measured model, so the set50 evaluation is the check.

### Path-basis memory

A stored basis costs one status byte per column and row and, with the
HiGHS backends' payload of carried DSE weights (`simplex_carry_dse_weights`),
one scattered double per column and row: about `9 (n + m)` bytes (drayage
181 KB, mine-166 51 KB, xuLarge1000 12 KB). The original port kept one basis per depth per worker without limit. Each
worker now has a 16 MiB budget. A basis that does not fit evicts slots
deeper than the current call first (deepest first: they belong to paths the
search left), then the shallowest ancestors (backtracks mostly return to
nearby ancestors). A basis larger than the budget is not stored. Slots are
per worker (so `-j N` workers never share state) and are cleared with every
LP rebuild. The stats line reports installs, stores, evictions, refusals and
the largest per-worker store.

### Re-port validation

Mac (arm64, Release, `ALL_TESTS`, `LP_IFACE_UPSTREAM` and `LP_IFACE_CPLEX`
on), port build against a build of the #25 tip c6e59b4ffd with the same
flags, 2026-10-18.

- **Knobs off, bitwise.** Status, primal and dual bound, nodes, LP
  iterations and synthetic ticks are identical on the six node-LP pilot
  cases (`-t 30 -r lp-lp`, 300 nodes), enigma-0.500000, OR30x250-0.25_6
  (2,000 nodes), drayage-25-23 (200 nodes) and T1-6-2 `-r mip-lp`, both
  without and with `HBS_LAMBDA_CLEANUP_STATS=1`; with it, every
  `[lambda-cleanup]` counter the #25 line has is identical too. On the #25
  build the stats line itself changes no trajectory (with = without).
- **Knobs on** (`CHOOSE_SIMPLEX=1`, `PATH_BASIS=1`): every solved run keeps
  its status and objective; the node-limited runs end at their limit. Both
  levers fire on the cleanup-active runs: primal picks on all seven the
  guard admits (1 on bmilplib_410_8 to 12,059 of 22,859 warm solves on
  enigma), path installs on six of eight (up to 7,382). The guard keeps
  drayage (20,087 variables, 1.79 nnz per variable) on dual. Cleanup LP
  iterations per call fall on all eight (enigma 11.9 to 10.1, OR30x250 25.7
  to 19.3 on the same 2,078 calls, drayage 452 to 398 with the path basis
  alone).
- **ctest** `hbs_lambda_cleanup_levers_<backend>` passes on `highs`,
  `highs-upstream` and `cplex` (general20-20-10-20-20-4, bmilplib_110_10,
  T1-6-2 `mip-lp`): explicit `=0` equals the default bit for bit, each lever
  keeps the optimum and fires (primal picks 462 / 413 / 210, installs
  196 / 184 / 202).

### Seed-paired evaluation (2026-10-16, motherbase, unfinalized)

Measured on the pre-interface port (f3fbee463d, HiGHS's own
`simplex_strategy` = choose); the interface re-port is not re-measured here.

set50 (the 50-instance stratified espresso subset of `stack-eval-20261016`),
120 s, `-j 1`, jobs 3, seeds 1-3, GCC pin of f3fbee463d. Each arm is compared
with a control run of the same binary and the same seed; all arms have
`HBS_LAMBDA_CLEANUP_STATS=1`. Ratios below 1 mean the arm is faster. The node
rate is nodes per branch-and-bound second on instances that hit the time
limit in both runs (ratios above 1 are better).

| arm | solved time geo(t+1), pooled (per seed) | TL node rate pooled (per seed) | ms/call | it/call | solved / flags |
|---|---|---|---:|---:|---|
| `CHOOSE_SIMPLEX=1` | 0.999 (1.006 / 0.972 / 1.018) | 1.24 (1.29 / 1.17 / 1.25) | 0.871 | 0.827 | 40 = 40 every seed, 0 |
| `PATH_BASIS=1` | 0.988 (0.993 / 0.956 / 1.008) | 1.04 (1.04 / 1.01 / 1.06) | 0.926 | 0.889 | 40 = 40, 0 |
| both | 0.985 (0.986 / 0.970 / 0.986) | 1.22 (1.26 / 1.14 / 1.26) | 0.818 | 0.749 | 40 = 40, 0 |

ms/call and it/call are geometric means over (instance, seed) of the
per-call ratio against the same-seed control. The control's pooled cost was
0.672 ms and 21.4 iterations per call. On the time-limit instances with both
levers, final gaps were better in 13 cases and worse in 7. The node rate gains
are consistent across seeds: opm2-z10-s4 2.6x, l152lav-0.5 1.41x, nw04-0.1
1.23x, OR30x250 1.18x, drayage 1.13x (path basis only; the guard keeps it on
dual). nexp-150 lost 2%. The guard kept dual on drayage, neos-686190,
neos-950242 and nexp-150. The path-basis store reached the 16 MiB budget (peak
16.8 MB per worker, on drayage), with 30k evictions and no refusals. The
per-call losers were the small interKP LPs under the path basis (1.05-1.07).

curated-espresso at 300 s, seed 0, both levers against a same-binary control:
138 = 138 solved, 0 disagreements, 0 primal-beats-dual. sgeo(1) 1.003 and
sgeo(10) 1.011, 7 faster and 5 slower. The node rate on the 14 instances that
timed out in both runs was 1.07. Large single-seed trajectory movers:
air04-0.1 10.6 -> 20.3 s (261 -> 794 nodes) and ic97_potential 84 -> 108 s,
against faster inter-assig (sgeo 0.954).

Verdict: kept off. Both levers together are a promote candidate: time-limit
throughput is up in every seed, and solved-instance time is slightly lower
(0.985, all seeds below 1). The single-seed espresso run is neutral.
Promotion needs a seeded 434 certification. `CHOOSE_SIMPLEX` carries the
throughput, and `PATH_BASIS` most of the solved-time gain.
