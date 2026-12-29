# Propagation hardening: audit findings and how to work on them

Code keeps the contracts; this file keeps the why.  Everything needed to pick
the subject up cold is here.

The bilevel layer adds propagation that stock HiGHS cannot do, because the
constraint it reasons about is not a linear row: complementarity `s*l = 0` is a
DISJUNCTION. It does not survive into the constraint matrix, so generic row
propagation cannot exploit it. The solver handles it natively (branch on the
disjunction, propagate its implications) rather than reformulating with big-M
binaries -- the same choice commercial solvers make for indicator constraints
and SOS1, and for the same reason: big-M destroys the numerics and weakens the
relaxation.

The cost of that choice is that we own propagation code which makes
IRREVERSIBLE STRUCTURAL DEDUCTIONS ("this dual is zero", "this row binds")
certified by tolerance-laden quantities. This document is the audit of that
code against established practice, plus the rules for working on it. Its
methodology lessons (widen-first interval products, scale-aware margins,
mutation oracles) carry over to any future propagator; the product-link
propagator and separator they were first learned on are not part of the
solver ("Product links: what their hardening measured" below).

## Why tolerances matter more here than they look

Certificates are inequalities on column bounds and row activities. Neither is
exact: column bounds are propagation outputs carrying ~feastol (1e-6) error, and
a row activity is `sum a_j * bound_j`, so a per-column error is amplified by the
row's coefficients. These KKT models carry |a| ~ 1e5 -- inherited from the
INSTANCE's leader constraints, not manufactured by the reformulation, though it
does land on reformulation-authored rows such as `lin_sd`. So 1e-6 of column
error becomes ~1e-1 of activity error, and a bare-feastol certificate can fire
on noise.

Classes 2 and 4 of `propagateComplementarity` guard with
`feastol * max(1, 10 * row_scale)`. Class 1 (column pairs) uses a bare feastol
and that is CORRECT: its certificate is a single structural variable's bound
(for `lb == 0` the pair is literally `y_j >= 0 perp lambda_lb_j >= 0`), so no
summation enters it. SCIP does exactly the same -- `cons_sos1.c`'s
`propConsSOS1` triggers on `SCIPisFeasPositive(SCIPvarGetLbLocal(var))`, a bare
feasibility tolerance with no scale awareness. Do not "fix" class 1; that was
tried and rejected (see the dead ends below).

**Do not confuse this with `Presolver`'s "class-1 analogue" (item 1 below).**
The node-level class 1 above is a genuine single-variable comparison
(`col_lower_[s] > feastol` against the domain's own bound, no row involved) --
that is why bare feastol is correct there. `Presolver::complementarityBoundTighten`'s
column-pair rules LOOK the same shape but are certified by `freshImpliedBounds`,
which computes its `lb`/`ub` via row-sum implied bounds
(`(rowLower - resMax)/val`) -- a real summation, amplified further by dividing
by `val`. The "do not fix class 1" rule does not cover that code; see item 1.

## The no-op-child infinite dive

`NodeSearch::complementarityBranch` (`beers/bnb/ComplementarityBranching.cpp`)
skips a pair whose primal-tight child would not tighten the local domain, and
scores pairs at a point clamped into the local domain.  Both exist because of
the hang described here.

**The loop.**  `VariableDomain::changeBound` ACCEPTS a non-tightening bound
when the reason is `kBranching`, so a child that changes nothing still lands on
the domain change stack, `dive()` sees `kBranched`, and descends again on an
unchanged LP.  Measured on general20-20-10-20-20-4 (`-r lp-lp -R -j 1`, with
the product links registered): row 21 was already pinned to equality by an
ancestor (`dom=[1.53125, 1.53125]`), but the branching code measured the row
residual against the MODEL bounds (`model=[-inf, 1.53125]`) -- correct for the
leaf test, which must certify the original constraint -- and the node LP was
`kUnscaledDualFeasible`, so the point it returned VIOLATED that pin (row
activity -0.5038696832).  The pair looked violated (residual 2.03 against a
dual of 4.8e6), and the same pin was re-issued at every depth from 312 to
>295,000, ~2,000 nodes/s, with the `-t` time limit never firing, even though
`checkLimits` is called on every dive iteration.

`-R` in these setups is the static strong-duality block (the default of the
measured code; the product links belonged to it); its present form is the
default root SD block, and the flag itself is rejected.  `-X` switched it off
for the lazy SD separator, which the solver does not have.

**The guard.**  A pair whose primal-tight child would not tighten the local
domain is not a candidate: the ancestor pin already forces complementarity for
that pair throughout the subtree, so no feasible point is lost, and the
violation is fictitious -- it exists only in a point that violates the node's
own bounds.  The leaf test and `addIncumbent` still use the model bounds.  For
a column pair whose primal side can sit below its reference bound (the one
case the clamp below does not cover: `|value| > feastol` can hold at a value
the standard `col_upper = 0` child does not exclude) the guard flips the pin to
the side that tightens; the dichotomy {column fixed at the reference} or
{lambda = 0} is unchanged.

How rare is the triggering state?  Counters in the branching block, per run:

  | run | block entered | of those, not unscaled-primal-feasible | pairs skipped by the guard |
  |---|---|---|---|
  | `general20-20-10-20-20-4`, default | 807 | 0 | 0 |
  | same + product links registered, product propagator on, product-cut dynamism limit 1e8 | 824 | 2 | 1 |
  | `2AP05-18`, default | 33,600 | 0 | 0 |
  | `2AP05-5`, default | 14,581 | 0 | 0 |

So ONE skip separates "0.4 s, 1570 nodes, at the reference optimum
-201.513513514" from "never returns", and in the default configuration the
guard never fires.  It changes nothing outside the state that provokes it:
`2AP05-18` gives 66699 nodes with and without it, reproducibly on a quiet
machine (an apparent 68173 -> 69071 difference came from runs in different
sittings); `OR30x500-0.25_2.dat-50` hits the 60 s limit, so its node count is
wall-clock dependent by construction.

**The clamp.**  Integer branching is immune to the hazard for a simple
reason: stock HiGHS clamps the candidate value into the LP bounds before
measuring its fractionality (`// for the fractionality we assume that LP
bounds are not violated`), so a column the domain has fixed has `val` at its
bound, fractionality 0, and never becomes a candidate, and for any candidate
`floor(val)` and `ceil(val)` both lie strictly inside the bounds and BOTH
children strictly tighten.  The complementarity path applies the same medicine
to the disjunction: pairs are scored at `PairValuation::value(i, sol,
&localdom)`.

  * column values are clamped into `localdom.col_lower_/col_upper_`;
  * the row activity is accumulated from clamped column values AND THEN clamped
    into `localdom.row_lower_/row_upper_`. That second clamp is the load-bearing
    one: no amount of column clamping makes an activity respect a ROW pin. On
    the hang's row -- local bounds `[1.53125, 1.53125]`, activity
    `-0.5038696832` -- measuring against the local bounds alone still yields
    `min(ru-a, a-rl) = -2.035`, and the test compares MAGNITUDES (deliberately:
    a slightly negative part must not hide a real violation), so the pair still
    looks violated. Clamping the activity makes the residual exactly 0 and the
    pair vanishes from consideration on its own;
  * the residual and the branch bound stay measured against the MODEL row
    bounds. The child must make the ORIGINAL row active -- a node-locally
    tightened row bound is not a value at which the model row binds, and pinning
    to it would assert complementarity where the model row is slack;
  * the recorded branching points (`branching_point`,
    `compl_sibling_branching_point`) use the clamped values too: they feed
    pseudocost observations, which should describe the node the child was
    actually cut from;
  * `addIncumbent` and the leaf test pass NO clamp domain. They certify against
    the model, where a clamp would hide a genuine bound violation.

With the clamp, strict tightening is a consequence rather than a thing to
check: a row pair with residual `> feastol` forces the model bound past the
local one on the opposite side, and a column pair with `|value| > feastol`
forces `col_upper > feastol > 0`.  The guard stays behind it for the case
above and so that no future branching decision shape can silently reintroduce
the loop, since `VariableDomain::changeBound` keeps accepting non-tightening
branching bounds.

Measured with the clamp against the guard alone: the provoking repro is
Optimal at -201.513513514 in 1571 nodes (1570 with the guard alone; the one
node is the scoring difference at the two bad-status nodes), and the guard
fires ZERO times, in the default configuration AND in the provoking one.  A/B
on seven curated instances, `-r lp-lp -R -t 60 -j 1`: identical objectives
everywhere, identical node counts on six (`general20-20-10-20-20-4` 1534,
`K5040W06.KNP` 0, `fast0507_0_100` 1, `2AP05-5` 25535, `K5020W17.KNP` 0,
`2AP05-18` 72544); the seventh, `OR30x500-0.25_2.dat-50`, hits the 60 s limit
(7250 vs 7224, drifting in both directions across pairs of runs with the
binaries unchanged).

Methodology note: **only compare node counts from the same sitting.**
`2AP05-18` reported 66699 for both binaries in one session and 72544 for both
in another; within a pair the numbers agree, across sessions they do not.

### Why the LP looks optimal when it is infeasible

The node LP of the hang, captured and solved standalone, is `Infeasible` in
**15 iterations, 0.00 s** -- it is not pathological. Inside the MIP it comes
back `kUnscaledDualFeasible`, because the simplex solves the SCALED LP and
judges feasibility on scaled residuals; unscaling multiplies them by the scale
factors. `scaledOptimal()` deliberately returns TRUE for
`kUnscaledDualFeasible` (valid for BOUNDING -- a dual-feasible solution still
gives a valid bound), which is fine, but it means callers must not treat such
a node as branchable. `simplex_scale_strategy=0` made the whole run finish in
0.5 s in every configuration tried.  The conditioning came from one big-M
McCormick facet of the product-link separator (see "Product links" below):
removing that row leaves the LP equally infeasible with range `[2e-07, 1e+00]`,
so the cut contributed NOTHING to the logic and ALL of the ill-conditioning.

### Nodes are processed at a point that violates their own bounds (open)

`Status::kUnscaledDualFeasible` is assigned by `LpRelaxation` when
`info.max_dual_infeasibility <= feastol` but `info.max_primal_infeasibility`
is NOT -- the simplex solves the SCALED LP and these residuals are the
UNSCALED ones. `scaledOptimal()` returns true for it, correctly: the objective
is still a valid dual bound. But `evaluateNode` uses `scaledOptimal(status)` to
gate the whole node-processing block and guards only the INCUMBENT path with
`unscaledPrimalFeasible`. Pseudocost observations, the node estimate, and
complementarity candidate scoring all run on a point that violates the node's
own bounds by more than feastol.  The clamp makes the complementarity
machinery robust to it; it does not make the point trustworthy.

  * The obvious lever, if this bites: when pairs are present and the status is
    `kUnscaledDualFeasible`, re-solve that node with
    `simplex_scale_strategy=0` -- justified by the measurement that the setting
    makes the hang instance finish in 0.5 s, and cheap because the status is
    rare (2 nodes in 824).
  * Refusing to branch on such a node and falling through to the fresh-LP
    path (presolve, then primal, then IPM) is the option NOT to take blind:
    that path is unexercised (`column == -1` after the complementarity block
    never happened in any run measured).  `NodeSearch::loadNodeLp` reinstates
    the node's column AND row bounds on the fresh LP.

### The repair block tests complementarity

`LpRelaxation`'s repair block, entered when `fractionalints.empty() &&
!unscaledPrimalFeasible(status)`, clamps the point into the LP's column
bounds, rounds integers, and promotes the status when the repaired point
passes `checkSolution(fixSol)` AND `complementarityFeasible(fixSol)`.  Without
the second test three things go wrong together in a bilevel model:
  1. `fractionalints.empty()` is meant to say "nothing integral is left to fix".
     With a continuous lower level there are ZERO integer columns, so it is
     true at every node and the block is armed whenever the status above shows
     up. It is the "nothing left to branch on" test for the INTEGER mechanism;
     the disjunction needs its own.
  2. `checkSolution()` validates column bounds, integrality and ROWS -- never
     complementarity. A clamped, non-complementary point can pass it.
  3. Passing promotes the STATUS, and the status is read far beyond the
     incumbent path: it feeds `unscaledDualFeasible` -> `lower_bound` updates,
     and the branching code's all-fixed prune, which discards the node's
     remaining subtree when `getStatus() == kOptimal`. That prune, reached with
     a promoted status and no branching candidate, is the one genuinely
     dangerous consequence, and it is the path the "refuse to branch" option
     above would start exercising.

`complementarityFeasible` returns true immediately when no pairs are
registered, so pure MIP is untouched.

**WHERE the test goes is the whole point.** A complementarity term in the
ARMING condition, judging the RAW LP point, was measured false 100,000/100,000
times: it disables the repair outright. That is the expected result, not
evidence against the idea -- a node whose disjunction is still open is the
NORMAL case; that is what branching is for. Gating the PROMOTION on the
REPAIRED point is the targeted version: clamping moves the point, so
complementarity has to be judged after it.

Skipping the block wholesale when pairs are present, matching
`HighsPrimalHeuristics` and `feasibilityJump`, which are disabled for exactly
this reason, would also throw away the case where a repaired point IS
complementary, which is a legitimate incumbent.

Measured, arm / checkSolution-pass counters at that site:
  * default `general20-20-10-20-20-4` and `2AP05-5`: armed **0** times.
  * the provoking configuration of the hang: armed **3** times.
  * a 12-instance sweep (`-r lp-lp -R -t 30 -j 1`): armed on three of them
    (5, 1 and 1 times), zero on the other nine.
  * `checkSolution` passed **0** times anywhere in all of the above.

So the added clause is never even evaluated on these models: it is
behaviour-neutral insurance against the promotion path, not a search change.
A/B on six instances gives identical objectives and identical node counts on
five, the sixth being time-limited (30549 vs 30527).

`checkSolution`'s row check compares against `mipsolver.rowUpper/rowLower`, the
MODEL bounds, so a point violating a node-local row PIN passes it -- the same
model-versus-node bounds confusion that produced the hang. It is not
exploitable through the repair block (the promotion needs complementarity,
which a pin-violating point fails for the pinned pair), but the asymmetry is
there for whoever tightens `checkSolution` next.

### Diagnoses of the hang that measured false

Each was confidently asserted, then measured false:
  1. "The widening fix of the product propagator is unsound / hangs." No --
     the widening is correct; it only stopped masking the loop.
  2. "Big-M coefficients are the mechanism." No -- the mutated config hangs
     with cuts of dynamism **1** (`z - u <= 0`, coefficients +-1).
  3. "The product McCormick separator is the broken component." No -- the cut
     is valid and the resulting LP solves cold in 15 iterations.
  4. "One LP solve never returns" / "stuck in the refactor-error loop" /
     "the branching inner candidate loop spins". All three measured false:
     ~4,000 solves/s complete normally; only 1 of 10 gdb samples touched
     `rebuildRefactor`; instrumenting the two `evaluateNode` self-recursion
     sites gave 1 hit and 0 hits, and the inner loop gave 0.
  5. "Branching returns kBranched with `column == -1`." No -- it branched on
     row 21 every time; the `-1` was the freshly pushed CHILD's default
     decision (`branchingdecision{0.0, -1, HighsBoundType::kLower}`), sampled
     from `nodestack.back()` after the push.

The measurements that HELD were counter deltas sampled twice during the hang
and a runtime backtrace of the actual caller. Every failure came from reading
plausible code and inferring. **Measure the caller; do not deduce it.** What
settled it: printing the decision from INSIDE the branching code, both sides
of `localdom.changeBound`, with the current bound alongside the value being
set. The one number that broke the case open was `moved=0`.

### Instrumentation recipes

  * When `gdb -p` is blocked (`yama/ptrace_scope=1`, no sudo), gdb debugging
    its OWN child works: launch `gdb -batch -ex run -ex "bt 22" -ex continue ...`
    in the background, then `kill -INT <gdb-pid>` repeatedly.
  * Hard call counts: `-ex "set breakpoint pending on" -ex "b <sym>"
    -ex "ignore 1 100000000"`, then `info breakpoints` TWICE separated by ~14 s
    and diff the "already hit" counts. Cumulative totals are worthless for a
    hang -- the normal phase does ~30k solves before it.
  * Do NOT capture by writing the LP on every solve: the I/O changes the
    search path and the hang stops reproducing. A watchdog thread (one atomic
    increment per solve, dump only after ~6 s of no progress) works.
  * Core dumps that route to apport are not usable.

## One complementarity check

The complementarity-violation test lives in one place,
`BranchAndBoundData::complementarityFeasible()` /
`BranchAndBoundData::pairValuation()`, next to `checkSolution()`, and every
consumer calls it:

  | site | purpose |
  |---|---|
  | `NodeSearch::evaluateNode()` | leaf feasibility |
  | `NodeSearch::complementarityBranch()` | branching candidate selection |
  | `BranchAndBoundData::printDisplayLine()` | the `#Viol`/`MaxViol` display |
  | `BranchAndBoundData::addIncumbent()` | incumbent rejection |

(`HighsPrimalHeuristics.cpp` / `HighsFeasibilityJump.cpp` only test whether
pairs are PRESENT, to disable the heuristic wholesale.)

The test is `min(|primal|,|dual|) > feastol` -- deliberately NOT the product,
which is scale-sensitive and falsely trips, wrongly rejecting the optimum. The
pair value carries the row-pair branching data (activity, bound type, bound
value), so the branching code scores column and row pairs in ONE flat sweep
over `PairValuation::numPairs()`. Having one place to reason about is what made
the hang above findable.

Two traps a copied check falls into; the shared helper respects both:
  * **`getSolution().row_value` is NOT reliably populated in the node-LP
    context**; the helper computes row activity by hand from
    `ARstart_/ARindex_/ARvalue_`. A copied check that reads `row_value`
    silently tests garbage.
  * **`checkSolution()` validates bounds, integrality and rows only -- never
    complementarity**; see "The repair block tests complementarity" above.

## Audit findings

Ordered by severity.  Item 1 margins two of its certificates and leaves three
at bare `eps` by design.  Items 2 and 3 concerned the product-link propagator, which the solver
does not have.  Items 4 to 7 describe `propagateComplementarity` as it is.

1. **`Presolver::complementarityBoundTighten` -- same defect, PERMANENT
   fixings.** (`beers/presolve/PresolveComplTighten.cpp`,
   `eps = primal_feastol`.)  The column-pair rules are the class-1 analogue
   (`lb_s > eps` -> fix dual to 0, `ub_l <= eps` -> `changeColUpper(., 0.0)`),
   certified by `freshImpliedBounds` (literally `(rowLower - resMax)/val`) plus
   a 2-round scratch FBBT that chains the amplification un-margined. Worse than
   the node-level version because the fixings are committed into the model and
   cannot be backtracked. NOT implicated in the known wrong answers (sweeping
   `BEERS_COMPL_FBBT_ROUNDS` 0/1/2/3 changed nothing), but it is the same bug
   class in the least recoverable place.

   **Margined certificates.**  A live row-scale margin (`Presolver::complCertMargin`,
   `eps * max(1, 10 * row scale)`, recomputed per call through
   `rowScaleCache`, not read from a stale per-model array -- presolve shrinks
   the matrix as it runs) margins two well-understood, single-row-hop
   certificates: the four `freshImpliedBounds` `Orig` candidates (margin
   `eps*max(1,10*rowScale(row))/|val|`, applied as an OUTWARD widening of the
   candidate -- "widen at the source", so the class-1-style bare-`eps`
   comparisons stay correct because the certificate they read already carries
   the margin), and the row-pairs NONBINDING test's TRACKED half only (the
   exact `getSumUpper/Lower` formula of the node-level twin in
   `VariableDomain::propagateComplementarity`): `ru - margin` / `rl + margin`
   in place of bare `eps`.

   **Three certificates left at bare `eps`, and why.**
   (a) the scratch floor `lb = max(lb, scratchLb[col])` /
   `ub = min(ub, scratchUb[col])` inside `freshImpliedBounds`, AND (same
   underlying quantity) the row-pairs NONBINDING test's SCRATCH half
   (`scratchRowActHi`/`scratchRowActLo`). Both are read outward by their
   rounding error (`ComplScratchBounds`); what they lack is a margin for
   violations within the tolerance. Giving the scratch half the
   same row-scale margin as the tracked half is unsound: both read
   `scratchActHi/Lo`, the output of up to `complFbbtRounds()` rounds of
   chained propagation through DIFFERENT rows each round (the recurrence the
   dead-ends section below found has no fixpoint), and a SINGLE row's scale
   cannot bound what such violations add up to over several rows. Both are
   compared at bare `eps` -- an honest open gap, not a margin that looks
   rigorous but launders an underivable error.
   (b) the row-pairs PIN-ACTIVE test's `getSumLowerOrig`/`getSumUpperOrig`/
   `scratchRowAct*` OR-clause is left at bare `eps`. Margining it the same
   way as nonbinding is WRONG (see the margin-sign rule below) -- pin-active
   proves a near-EQUALITY claim against the row's OWN bound, not a robust-gap
   claim, and mirroring nonbinding's sign makes the trigger EASIER to satisfy
   as the row's coefficient scale grows, i.e. strictly LESS safe than the eps
   it replaces. The correct direction (`ru + margin` / `rl - margin`) is
   derived but not built, because it is not yet ruled out that it is simply
   vacuous on the instances that matter; `lb_l > eps`, the other and more
   general reason to pin (dual provably positive), is already hardened via
   the `freshImpliedBounds` margin above, so this gap is narrower than it looks.
   (c) the tracked half's OWN inputs are not as clean as the node-level
   analogy assumes. `impliedRowBounds`'s `implVarUpper`/`implVarLower` per
   column (consulted inside `getSumUpper`/`getSumLower`) are populated by
   `checkImpliedBound` as `(rowBnd - residualAct)/val` with NO outward margin
   at all -- only a minimum-improvement gate, not an error allowance -- and
   that margin, if one existed, would need to be scaled by the SOURCE row
   feeding that particular column's implied bound, which can differ from the
   CURRENT complementarity row's own scale. This is stock presolve
   infrastructure used far beyond this function, so fixing it here is out of
   scope; it means the "copied verbatim from an already-validated node-level
   formula" argument for the tracked half is weaker than it looks, because the
   node-level formula's inputs (`col_lower_`/`col_upper_`, margined
   propagation outputs) and presolve's `implVarUpper`/`implVarLower` are not
   the same quality of input.

   **Measured effect.**  The margins leave the three named repro instances
   plus `bmilplib_310_10` bit-identical to the unmargined certificates
   (objective and node count) at defaults, single-threaded.  On a
   24-instance stratified sample from `curated-test-set` (2AP05/K50/OR/neos/
   xuLarge/general20/supportcase families) at a 20 s cap, single-threaded,
   sequential, unmargined vs margined: 16/24 bit-identical, 8/24 differed, ALL 8 benign -- 6 are
   `Time limit reached` runs with identical objectives and node counts within
   a few percent (wall-clock timing jitter under a loaded shared machine), 2
   are `Time limit reached` runs with different (both non-optimal) incumbents,
   and one (`xuLarge900-5`) showed two "Optimal" claims 0.0022 apart on an
   objective of ~134, a relative gap of ~1.6e-5, inside the default
   `mip_rel_gap` (1e-4); repeated runs of the unmargined arm ALONE reproduced BOTH
   values depending on machine load.  The margined certificates have not been
   compared against the CPLEX SOS1-KKT validator on the full corpus, so they
   are not validated to the level of the rest of the audit.

2. **No directed rounding in the product propagator** and
3. **product-clamp margin relative to the wrong quantity**: both concerned
   `propagateProductTriples`, which the solver does not have. What their
   investigation measured is in "Product links: what their hardening
   measured".

4. **Dynamism guard on `propagateComplementarity`.**  Refusing rows with
   extreme `max/min |a|` is the standard big-M defence.
   `propagateComplementarity`'s row-pairs classes 2/4 refuse a row exceeding
   dynamism 1e8 (`max_dynamism`, `beers/bnb/VariableDomainComplementarity.cpp`), using
   `BranchAndBoundData::minAbsRowCoef` tracked alongside `maxAbsRowCoef` (no
   row rescan -- see "Row-scale reuse" below).

5. **Inference reasons forfeited.** The bilevel deductions pass
   `Reason::unspecified()`. `kUnknown` is treated like `kBranching` in
   `resolvable()`, `explainBoundChange()` and `explainInfeasibility()`, so
   conflict clauses stay VALID but weaker, and an infeasibility caused by a
   complementarity deduction skips conflict analysis entirely. SCIP requires
   every propagator to supply a reason (`cons_sos1.c` passes the constraint plus
   an `inferinfo` naming the variable that forced the fixing, replayed by
   `consRespropSOS1`). Strength issue, not soundness.

6. **Activity drift** -- no recomputation counter or validity flag (SCIP marks
   activities unreliable after N updates). Mitigated by upstream's
   `HighsCDouble` activities plus `renormalize()` before each pass, and
   `getMin/MaxActivity` return +-inf when infinite contributors exist, which
   fails both certificates in the safe direction. Accepted as inherited design.

7. **Clean, do not "fix":** minimum-improvement thresholds are present where
   they matter; `SdCapBoundCuts` guards `submip`, column-space width, and
   `leader_obj >= lower_obj - feastol`; cap-bound cuts emit with
   `propagate=false`.

## Rules for working on this code

Learned expensively: ignoring them produced five confident-but-false
diagnoses and one bad fix in a single investigation.

* **Prove an instrument can FAIL before trusting its silence.** Every false
  conclusion came from a check that never fired. Construct the broken case,
  show the instrument catches it, then believe a green run.
* **Confirm the feature under test is actually active before drawing ANY
  conclusion.** Look for the log line that shows it registered or fired.  The
  product-link investigation "cleared" a fix with a 10x stress test that had
  switched on the propagator but registered zero links (link registration was
  a second switch), so it tested nothing; the fix hung deterministically the
  moment the links were registered.
* **`DebugSolution` has ways to be silent.**  Activation refuses a solution
  file whose names miss the model, that leaves columns unassigned, or that is
  not feasible (bound, row, integrality, complementarity), so an all-zero or
  half-loaded point does not activate.  Row bound changes, including
  row-active complementarity branchings, are registered in
  `conflictingBounds`, and worker local domains are registered.  The ways it
  can still check nothing, all measured:
  - The window closes early: `newIncumbentFound()` deactivates as soon as an
    incumbent reaches the debug objective, so on instances where a root
    heuristic finds the optimum immediately only a sliver of checks run live
    (measured: **71 of 10693**). Always report the LIVE call count, never just
    the absence of an abort. A usable trick is a debug solution the run will
    never match -- e.g. a better incumbent from a longer run -- which is sound
    because `addInfeasibleConflict` uses a cutoff-free LP-infeasibility ray.
  - Widening the window does not work: with either widening harness
    `nodePruned`'s `assert(!conflictingBounds[&localdomain].empty())` fires
    **with the feature under test switched off**.  It was measured with a
    `nodePruned` that exempted nodes below a row branch; the explanation
    then given, node-local cuts excluding the debug solution, does not fit
    the present separator, which delivers no node-local cut, so the cause is
    open.
* **`assert` is dead in a default build.** The top-level `CMakeLists.txt` adds
  `NDEBUG` whenever `CMAKE_BUILD_TYPE` is Release OR UNSET (it forces Release
  when unset), so `-UNDEBUG` in `CMAKE_CXX_FLAGS` can never win. Use a
  non-Release build type, or `fprintf`.
* **The debug solution is remapped into PRESOLVED space in `runSetup()`,**
  before the domain's first propagation there. Anything reading it earlier
  compares original-space values against presolved indices -- that produced a
  false "the remap is corrupt" diagnosis. A node pruned by a cutoff that the
  debug solution does not beat (its objective above the cutoff) is no false
  prune: the search's prune sites pass their cutoff to `nodePruned`.
* **Do not fix numerics by disabling presolve, disabling restarts, or widening
  global tolerances.** A margin-widening attempt fixed one instance and
  introduced a wrong answer on another at pure defaults.
* **Validation:** `beers/tools/ab_compare.py`; NO-VERDICT (both runs
  time-limited) is NOT agreement; build baselines in a separate worktree and
  `ldd`-verify each binary resolves its own `libbeers.so`; ground truth is the
  CPLEX SOS1-KKT validator, because a 197-instance sweep against it found a
  wrong answer every internal check passed. Two DIFFs that look alarming
  usually are not, and are worth ruling out BEFORE treating them as
  regressions: a `Time limit reached` incumbent that differs between two
  runs is expected search-order noise, not a bug (neither run claims a
  proof); two DIFFERENT "Optimal" values on the same instance can both be
  correct if their gap is within `mip_rel_gap` (default `1e-4`) of the
  objective magnitude -- check that arithmetic before chasing it as a
  soundness bug, and if still suspicious, re-run the SAME unmodified binary
  several times under the SAME (loaded) machine conditions before blaming
  new code, since wall-clock-gated heuristics/restarts can make even
  unmodified code's search path (and which "good enough" incumbent it
  settles on) depend on machine load.
* **When copying a margin formula onto a certificate with a different
  SHAPE, re-derive the sign -- do not copy the shape.** A margin that
  protects a "provably far from the bound" claim (nonbinding: understating
  the best case is the danger, so demand the estimate clear a BIGGER gap)
  and a margin that would protect a "provably AT the bound" claim
  (pin-active: overstating how close activity is forced to be is the danger,
  which needs the OPPOSITE-signed correction) look identical in the code
  (`row_bound +/- something`) but need opposite signs. A pin-active fix that
  copied the nonbinding margin's shape verbatim made the certificate STRICTLY
  WEAKER than the bare `eps` it replaced (easier to satisfy as the row's
  coefficient scale grows) -- the opposite of the intended hardening. When in
  doubt, re-derive from "which direction does this specific estimate's error
  need to be wrong in for a false positive," not from what a nearby,
  differently-shaped fix did.
* **A doc claiming "the code is preserved in git history" is a claim to
  VERIFY, not trust.** `git show <commit> -- <file>` and read the actual diff
  before relying on such a pointer: in the product-link investigation the
  commit said to hold the widen-the-box-first algorithm held the
  single-corner margin instead.
* **When a fix's INPUTS are provably fine (widening only ever loosens a
  bound) but a hang still reproduces, do not stop at "the values must be
  steering the search wrong" -- test whether NO values at all (the
  propagator made a complete no-op) reproduce it too.** In the product-link
  investigation, declining every single tightening the fix would have applied
  (verified via a trace that fired zero times) hung identically to the fix
  running normally. That redirected the investigation: the mechanism was a
  LOSS of an existing propagator's strength, not anything the new code
  introduced or computed. Bisect by forcing the CURRENT, unmodified code to
  no-op (one `continue`, nothing else touched) before concluding a new fix's
  arithmetic is responsible for a hang it reproduces.

## Dead ends -- do not re-walk

* Making class 1's trigger scale-aware. Fixed one instance, INTRODUCED a wrong
  answer on `general20-20-10-20-20-8` at pure defaults, and SCIP uses the same
  bare-feastol trigger. Rejected.
* Deepening the amplification recurrence. It has no fixpoint
  (1e5 -> 5e6 -> 5e11 -> ...) and correctness is NON-MONOTONE in the round
  count, so no truncation is an error bound.

## Product links: what their hardening measured

The product links `z = u*(a'x)` were a BILINEAR constraint handled by a
node-local propagator (`propagateProductTriples`) and a McCormick separator;
the solver has neither, and has no model-resident z columns.  Their
investigation produced these findings, which hold for any interval
propagator or bound-derived cut:

* **Widen first, then take the interval product.**  Standard practice rounds
  derived bounds OUTWARD so a tightening is never tighter than mathematically
  valid (an unrelaxed bound-tightening LP bound cut off the true optimum on
  `miblp_20_20_50`).  Widening BOTH inputs by their errors FIRST (`err_e =
  feastol*L1(expr)`, the per-column feastol amplified by the coefficients;
  `err_u = feastol` for a single structural variable, per the class-1
  reasoning above) and then taking the standard 4-corner interval product is
  exact over whatever box it is given, so a box that contains every value the
  true u and e could take yields a z range containing the true z.  Margining
  only the corner that wins on the UNWIDENED box is not equivalent and is
  unsound when u and e straddle zero, because the widened box's extremum can
  move to a different corner (counterexample `ulo=-1e6, uhi=10, elo~-1e-4,
  ehi=10`: nominal winner ~100, true widened value ~100099, ~900000x past the
  corner-margined bound of ~110).  The error is driven by the expression's
  coefficients, err(e) <= feastol * L1(a), not by |zub|.
* **The anti-churn floor on applying a tightening must be scale-aware;
  correctness is carried by the widening.**  A flat 10*feastol floor needs
  ~1e10 fixpoint rounds to shrink a ~1e5-scale bound in feastol-sized steps,
  which is its own (measured) hang.
* **A valid big-M cut can hang the simplex.**  The McCormick multipliers are
  variable BOUNDS, so a dual column with a huge finite upper bound puts that
  bound into the row as a coefficient.  On general20-20-10-20-20-4
  (`-r lp-lp -R -j 1`, links registered) the separator emitted exactly ONE
  distinct facet, dynamism 7.22e5, carrying a_w = 721836 taken from a lambda
  upper bound, as a node-local cut.  It is valid (plain McCormick from
  (uhi - u)(w - wlo) >= 0), but adding it drove the dual simplex into a
  repeated `factorSolveError` -> `rebuildRefactor` cycle that never returned
  (gdb samples: repeated `HEkkDual` construction and destruction,
  `computeDual`/`computePrimal`, ending in `proofOfPrimalInfeasibility`).
  Dynamism limit swept: 1e8, 1e7, 1e6 hang, 1e5 and below clean -- but at
  every clean threshold the run emitted **0 cuts**, matching the separator
  off exactly (1534 nodes): every facet on this instance had dynamism above
  1e5, so the limit did not filter bad facets from good ones, it disabled the
  separator.  The instance's own matrix range is `[1e0, 1e5]`, so the
  dynamism is inherent.  **Measure the cut count before believing a lower
  dynamism limit keeps a separator's strength.**  On 2AP05-1, K5020W01.KNP,
  bmilplib_310_10 (no facets at either threshold) and 2AP05-13 (6 facets,
  all below 1e5) the 1e5 limit changed no node count.
* **A propagator can mask a bug elsewhere.**  With the propagator's
  un-margined tightenings applied, no McCormick facet was violated and the
  separator emitted nothing (0 cuts in 88 calls): Optimal, 1428 nodes,
  0.46 s.  Any weakening -- the rigorous widen-first margin, or bluntly
  skipping applications, down to a magnitude cap of 1e-7 that declined every
  application -- unmasked the facet and hung; bisecting the affected z columns
  in halves left both halves clean, so no single triple was to blame.  With
  the separator off the run was clean in every configuration (1534 nodes).
  Do not treat "it got slower/less stable when I made this rigorous" as
  evidence the rigour is wrong.  The dynamism guard of item 4 was ruled out
  as the mechanism (threshold raised to 1e300: still hangs; the guard alone at
  thresholds 1e8 and 10: no hang).  Pure CPU busywork (extra `sin()` calls)
  up to 10,000 iterations per triple changed nothing (1428 nodes); 1,000,000
  perturbed the trajectory to a different, still-fine outcome (1349 nodes):
  the search is timing-sensitive, but generic overhead is not a stand-in for
  characterizing a failure.
* **The product propagator was sound.**  A wrong "Optimal" on
  general20-30-10-20-20-4 (525.505655878 against a true 524.806826689)
  whenever it was on came from shifted-apex globalization publishing an
  invalid intersection cut ([intersection_cuts.md](intersection_cuts.md),
  "Shifted-apex certificate"); the propagator only steered the search into
  the basis where that cut got built.  With a debug-solution build carrying
  the true optimum, ZERO of its tightenings in nodes still containing the
  optimum excluded it across ~99k evaluations, and the triples' identity held
  exactly at the optimum in presolved space (0/10 violations).  Its value
  was a performance question: 42 instances across 2AP05 / K50* / bmilplib /
  general20, all registering links and all solving to optimality, geomean
  node ratio 1.03x (7 clearly better, 4 clearly worse, 29 neutral, exactly
  1.00x on every bmilplib instance).

---

# Notes on the presolve and MIP-layer code

## Scratch-floor margin: measured amplification

`Presolver::complementarityBoundTighten` and its `freshImpliedBounds`
(`beers/presolve/PresolveComplTighten.cpp`).

The scratch floor (`lb = max(lb, scratchLb[col])`) carries its rounding error
and no margin of the size of the tolerance.

The rounding error is not optional. A bound on a dual is a residual divided by
the dual's coefficient, so a small coefficient lifts the last place of the
residual above the tolerance: in 5e-8 y <= x with a follower cost of 300 on y,
the "lower bound" 1e-6 of the row's dual is rounding only, and a dual taken for
positive pins the row active, which leaves y = 0 (`synth_dual_rounding`). The
same happens at a cost of 2 with a tolerance of 5e-9. `ComplScratchBounds`
therefore keeps with every scratch bound and activity what rounding can have
added, carried from bound to bound, and the certificate tests read the bounds
outward by it. The committed upper bounds of the duals stay as computed (see
`kComplMemberUbCap`).

The error covers what the call itself rounds. Rounding that is older counts as
the usual last places of the value that is left, whatever it was:

- a column bound committed by an earlier call counts as off by four roundings;
- a row side counts as exact, although taking a fixed column out of the row
  leaves the rounding error of the old side in the new one;
- a coefficient counts as off by one rounding, although coefficient
  strengthening leaves the error of the old coefficient: from 1 down to 2e-6
  that is 5e-17, or 3e-11 of what is left. At a tolerance of 1e-9 this is
  enough for a wrong pin (5e-8 y <= x, y <= 40). To reach 1e-6 one row needs
  an entry about 1e10 times the coefficient of the follower's column, and there
  an allowed error of 1e-6 in the other column already moves y by 1e4.

A margin of the size of the tolerance is left out because
scratchLb/Ub can be the result of up to complFbbtRounds() rounds of chained
propagation through DIFFERENT rows each round, and that recurrence has no
fixpoint: successive rounds' worst-case amplification measured
1e5 -> 5e6 -> 5e11 on the case that motivated it.  There is no derived,
defensible per-round error bound to apply, and inventing one would be exactly
the kind of unverified fix the hardening rules warn against.  Everything else
in the function reads a SINGLE row's activity or one-hop residual, the
well-understood amplification model validated at the node level, and is
margined (feastol * max(1, 10*row_scale), scaled by 1/|val| for per-column
candidates).

## Row-nonbinding certificate: the scratch half has no scale-aware margin

The row-pair rules of `Presolver::complementarityBoundTighten`.

The SCRATCH half of the row-nonbinding test reads the activity outward by its
rounding error and compares it at bare `eps`, deliberately NOT with the
scale-aware margin.  Giving it the same margin is
inconsistent with the function's own policy in `freshImpliedBounds`, which
declines to margin the scratch floor because `scratchActHi/Lo` are the output
of up to `complFbbtRounds()` rounds of chained propagation through DIFFERENT
rows -- the same recurrence that has no fixpoint.  A SINGLE row's coefficient
scale cannot bound what violations within the tolerance add up to over several
rows; using it there would launder that underivable error through a margin that
looks rigorous but is not.  Left at bare `eps` for the same reason the scratch
floor is: an honest open gap, not silently sound.

The TRACKED half is a plain row activity compared against a row bound -- the
same shape as the node-level twin in VariableDomain::propagateComplementarity --
so it gets the same scale-aware margin (item 1): a bare eps chains with the
column-pair deduction into excluding eps-complementary optima on
big-M-coefficient rows exactly as it did at the node level, and unlike there
the presolve fixing is PERMANENT (cannot be backtracked).

## Row-pin-active certificate: why the near-equality half stays at bare eps

The row-pair rules of `Presolver::complementarityBoundTighten`.

The `getSumLowerOrig`/`getSumUpperOrig`/`scratchRowAct*` half of the
pin-active test is deliberately left at bare `eps`, not given the `margin`
used for nonbinding just above, even though it looks like the same shape.  It
is not: nonbinding proves activity can never REACH the bound (a robust-GAP
claim, where understating the best case is the risk a bigger margin protects
against).  Pin-active proves the opposite -- activity can never be anything
BUT AT the bound -- which is a near-EQUALITY claim against a value (`ru`/`rl`)
the row constraint itself already upper/lower-bounds activity by.  Widening
this side the same way would mean requiring the estimate to clear the bound by
a row-scale-amplified margin BEFORE firing, i.e. demanding activity provably
OVERSHOOT its own row limit -- not yet analyzed carefully enough to be
confident it is not simply vacuous on the instances that matter (a wrong
guess that turns out too weak is silent and unmeasured, exactly the failure
mode the hardening rules warn about).  Left as future work alongside the
open scratch-floor gap.

What the test does ask of a residual within `eps` is that it is negligible
(`Presolver::isRowSlackNegligible`).  The equality takes the residual from the
columns of the row, divided by their coefficients: with a coefficient of 0.004
a residual of 8e-7 moves a leader column by 2e-4, which is 16 in the objective
at a cost of 80000.  Such a row keeps its pair for the tree.

## Row-bound harvest poisoning the implication stores

`HighsImplications::computeImplications`.

ROW-bound changes (complementarity row pins from
VariableDomain::propagateComplementarity, and anything else the bilevel
row-branching machinery puts on the stack) are not variable implications and
must not be harvested: every implication store (clique table, VLB/VUB
tables, implications[loc]) is COLUMN-indexed, so a row entry would be
misread as a bound on the column sharing the row's index. Observed on
cclw/interdiction40-7 (-r mip-lp, bound-pair encoding, restarts on): probing
x_39=1 pinned ROW 41 active (lb:=1) and the harvest loop stored it as the
unsound VLB "col41 >= x_39", while a pin of ROW 12 under x_10=1 became the
unsound clique "x10=1 => x12=1" (row index 12 naming a binary column), which
pruned the true optimum and let the solve claim Optimal 335 against a true
150. Stock HiGHS never has row changes on the domain stack; the filter
restores that invariant for the harvest.

## Complementarity backtrack must fix the sibling, never the integer flip

`NodeSearch::openComplementaritySibling` (`beers/bnb/ComplementarityBranching.cpp`).

The second child of a complementarity branch fixes the sibling (dual)
variable -- never the integer-complement flip, which would turn the
disjunction (s = 0 OR lambda = 0) into (s <= 0 OR s >= 1) on a continuous
column and silently lose every solution with s in (0,1). A backtrack variant
without this handling makes whole feasible regions disappear and produced
spurious Infeasible results (e.g. general20-20-10-20-20-4).

## Complementarity propagation masks

`VariableDomain::propagateComplementarity` (`beers/bnb/VariableDomainComplementarity.cpp`).

Deduction classes (bilevel_compl_propagation): 1 = column pairs, 2 = row residual
nonbinding -> dual zero, 4 = dual positive -> pin row active. Default 5
(1+4). With the scale-aware trigger margins, every PAIRWISE combination
(masks 3, 5, 6) is sound: the margins dominate the tolerance amplification
through big-M row coefficients (~1e5 on big-M instances) that, with
bare-feastol margins, let 1+2 chain into excluding every eps-complementary
optimum (observed: no incumbent in 100k+ nodes on general20-20-10-20-20-4
with masks 3/7). Mask 6 (2+4) is a sound alternative (best on
general20-20-20-20-20-8, slightly worse elsewhere). Mask 7 (all three) churns
on general20-20-10-20-20-4 -- the three-way cascade exceeds the pairwise
margins -- and is not recommended. The dual-positive trigger with bit 2
active and a bare-feastol margin re-creates the no-incumbent cascade on the
same instance.

## Row-scale reuse

`VariableDomain::propagateComplementarity` (`beers/bnb/VariableDomainComplementarity.cpp`).

The row inf-norm used in the margins is maintained per model as
maxAbsRowCoef; rescanning the row per certificate repeats that work on every
one of the ~1e6 propagate() calls. Recomputing the dual-column inf-norm bound
(lam_scale) behind a linear search over every row for the pair's known index
dominated the whole solve: O(numRow) per pair per call, 74% of instructions
on interKP-400. Both reuse the precomputed values (lam_scale is the row's own
scale); the max(1.0, .) floor keeps the margin unchanged for rows whose norm
is < 1.

## Row-pair dirty set

`propagateComplementarity` filters the ROW pairs through a dirty set, as it
does the column pairs.  A scan of every row pair on every call costs, on
neos-4722843-widden, 107,867 row pairs per `propagate()`; a propagation-only
probe sweep there spent 99.8 % of its time in that loop (sampled), and every
node propagation paid the same tax.

Mechanism (mirrors the column-pair scheme in `VariableDomain`): the shared
`ComplPairAdjacency` (`beers/bnb/ComplPropagationQueue.h`) also maps
row -> row pairs and col -> row pairs where the column is the dual, plus a
per-column flag "appears in a row that has a pair" (built from the row-wise
matrix; conservative all-set when that is not built yet).  A row pair's rules
read the row's activity bounds, the dual's bounds and the row's own bounds,
so `doChangeBound` marks the dual pairs of the changed column and the pairs
of every row the column appears in (flagged columns only; the walk is the
column's own entries, the same order as the activity update already done
there), and `doChangeRowBound` marks the row's pairs.  The pass is the column
code verbatim: full scan on the first call / adjacency rebuild, dense flag
walk at dirty fractions above 1/8, otherwise an ascending-index heap sweep
with the cursor rule, so visitation order equals the full scan's and
`domchgstack_` is bit-identical.

Knob: `BEERS_COMPL_ROWDIRTY_CHECK=1` re-runs the full scan after the filtered pass and prints `[rowdirty-check]
MISSED n` for any firing the filter skipped.

Verification: 0 missed firings under the check mode on widden, xuLarge800-2,
bmilplib_410_8, bmilplib_460_5 (whose fixings are all row pins),
nursesched, mushroom and co-100 with the recommended probe configuration;
on/off runs bit-identical in nodes, fixings, objective and tree LP
iterations on all 17 of 23 instances that finish (the 6 others are
time-limited and wall-clock dependent by construction).  Speed: widden's
sweep of 8580 evals 3.55 s -> 0.16 s (work meter 467 M -> 15.6 M units);
nursesched wall unchanged within noise (80.6 / 82.4 s on vs 78.4 / 88.0 s
off, identical trajectories).
