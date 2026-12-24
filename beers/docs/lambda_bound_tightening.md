# Lambda bound tightenings

Upper bounds on the lower-level row duals (lambda) come from several
mechanisms. All of them write upper bounds on the same dual columns, and all
are tighten-only. Code keeps the contracts; this file keeps the why.

One mechanism writes lower bounds: the root's minima under the cutoff
([below](#lower-bounds-under-the-cutoff-at-the-root)).

| tightening | where | interface | rounds? | flag |
|---|---|---|---|---|
| `ll_presolve` dual zeroing (C1/C2) | bilevel build (`derive_dual_facts`, facts table) | `DualColumnFacts` | one-off | `bilevel_presolve_lower_level` |
| C3 stationarity FBBT | **`Presolver::complementarityBoundTighten`** (member-ub commit from the scratch pass) and **`Presolver::complFreeDualUbPass`** (free duals of '=' rows, before the initial sweep) | hard bounds on dual members and free duals | **yes** (every tighten call; the free-dual pass once per presolve round) | `BEERS_COMPL_FBBT_ROUNDS` |
| closed form (`lambda_bound_derivation.h`) | bilevel build (`derive_and_apply_lambda_bounds`, inside `derive_dual_facts`), committed to the facts table | `DualBoundProvider` (`ClosedFormLambdaProvider`) behind `LambdaBoundOracle` | **one-off** | `bilevel_derived_dual_bounds` |
| structural providers (`dual_bound_provider.h`: the reachability bound) | registered with the oracle at the build, committed only by `enable_sd_exact_mode()` | `DualBoundProvider::M()` behind `LambdaBoundOracle` | one-off | `bilevel_sd_exact_row` |
| `complementarityBoundTighten`, probing, pair release | **inside `Presolver::fastPresolveLoop`** | in-engine | **yes** | — |

## Two derivations, one contract

The closed form and the structural providers differ in *how* they establish a
bound, not in *what* they deliver:

* **closed form** — per-row algebraic. Header is explicit: "no LPs, no
  structural fingerprint, no benchmark-family knowledge". For a singleton
  leader-coupled row, `M_r := dl_j / a`, valid because some optimal dual
  satisfies it for **every** leader assignment in the box. Guards are per-row,
  never per-family (see the inter-fire note in that header).
* **providers** — whole-instance structural fingerprint (`consensus()`),
  `certified()` then `M(row)`.

Both deliver "a valid upper bound on lambda_r over the whole tree", so they
share one interface. `core/lambda_bound_oracle.hpp` holds the closed form as a
`DualBoundProvider` (`ClosedFormLambdaProvider`); `LambdaBoundOracle` is the
single entry point, min over every certified source whose scope the consumer
meets, tighten-only. The reachability bound of the gated-network fingerprint
is a registered source with the scope "binary linking columns": the exact
strong-duality builder `enable_sd_exact_mode` is its only consumer and
commits it to the dual columns when it builds the rows. The builder's column
bound comes from the oracle (`KktModel::sd_dual_box`, the minimum of the live
column bound and the oracle).

`bilevel_derived_dual_bounds=off` switches the closed form off for every
model; the reachability bound stays a source of the oracle, so the exact
strong-duality rows are built from it alone where it suffices. There is no
split into "mandatory" tightenings that the flag cannot suppress: such a
split would only be free of the harm channel measured below on models
without complementarity pairs, and the exact rows keep the pairs.

## Oracle validity note

The oracle is `LambdaBoundOracle` in `lambda_bound_oracle.hpp`.

Validity is each source's own claim: a source may register
OPTIMALITY-VALID, NOT GLOBALLY VALID bounds, and a consumer that needs
global validity must qualify the sources itself. Registration order is
irrelevant (min is commutative), so sources register without any ordering
contract between them.

## Closed-form singleton bound: the proof

The rule and its guards are in `lambda_bound_derivation.h` (file header).

THE ARGUMENT. Let row r be leader-coupled with D_r = {(j, a)}, a > 0, sense
'<='. Suppose some optimal dual has lambda_r > dl_j / a. Then
a\*lambda_r > dl_j, so stationarity for j forces
lambda_lb_j >= a\*lambda_r - dl_j > 0 PROVIDED every other term on the left is
>= 0 -- that is, provided dl_j >= 0 and every other row containing j has
D_r'j >= 0. Now lower lambda_r to dl_j / a and lower lambda_lb_j by
a\*delta: stationarity for j is preserved, lambda_lb_j stays >= 0, and no
other stationarity constraint mentions lambda_r (the row is a singleton).
The dual objective changes by

    -rhs_eff_r * delta  +  lb_j * a * delta

where rhs_eff_r = b_r - C_r . x. With lb_j = 0 and rhs_eff_r >= 0 that is
<= 0, so the modified solution is feasible and no worse -- still optimal.
Hence SOME optimal dual satisfies lambda_r <= M_r := dl_j / a for EVERY
leader assignment x in the box, which is exactly the property needed to
impose M_r as a hard column bound over the whole branch-and-bound tree: no
(x, y) loses its KKT certificate, so no bilevel-feasible point is cut off.
Complementary slackness is not an obstacle -- it holds for every optimal
dual paired with an optimal primal, including the modified one.

## Why the guards are not optional: trap families

Each guard is load-bearing, and well-known families are traps that violate
exactly one of them (measured):

- singleton (|D_r| == 1): otherwise lambda_r sits in several stationarity
  constraints and lowering it breaks a sibling's. (bcpins' rows are arity-2,
  so the closed form does not apply; only the Slater exists-bounds below
  would bound them, and the solver does not derive those.)
- every OTHER row containing j has D_r'j >= 0: inter-fire's a_v appears at
  -1 in the gate rows, so the forcing step fails. It is a singleton row and
  the rule still must NOT fire -- that family needs the reachability bound
  instead.
- dl_j >= 0: assignment-interdiction has dl in [-19, -1].
- rhs_eff_r >= 0 over the whole leader box, and lb_j == 0: otherwise the
  objective step can go the wrong way (generalized-interdiction's big-M
  rows).

NOTE ON PARTIAL FIRING. Declining a FAMILY is not the same as declining
every row in it. On inter-fire the rule fires on exactly the isolated
single-node components -- those a_v sit in no gate row, so they have no
negative coefficient and the argument does apply -- and it yields
M_v = dl_v = 1, which is precisely what the reachability bound |R(v)| gives
for a singleton component. A negative control that capped ALL 24 coupled
rows at dl_j/a fails; guarded, the rule caps only the 3 that qualify.
Per-row guards, not per-family verdicts.

## Validation

Validated by random-leader sampling against the follower primal (see the
probe methodology in beers/check/TestSdBound.cpp): the rule fires and is
TIGHT on multidimensional-knapsack (halving M breaks 9 of 10 samples), fires
on knapsack-interdiction kp / inter-kp / cclw, and correctly DECLINES on
inter-fire, assignment-interdiction and generalized-interdiction.

## Why the tightenings run at build time

The build-time tightenings run before the dual block exists, because the
block is created with the final boxes of the facts table
(`derive_dual_facts`, then `ModelBuilder::dual_lower_level`). The
strong-duality template is installed later, in the solver's root-cut phase,
because `prepare_sd_corners` snapshots the dual columns' bounds and has to
come after every dual-bound writer.

A hard column bound that presolve commits reaches the root strong-duality
rows without a sync step: `sdLinkBoxes` (`SdRootAggregate.cpp`) reads the
presolved model's column boxes and intersects them with the template's
static bounds by plain max/min, after mapping the box into ORIGINAL lambda
space (`u = u_scale * w[u_col] + u_shift`, or the multi-column u-form). A
post-presolve payload refresh of the template is therefore a provable no-op:
for `u_ub` it would compute the post-presolve bound on `u_col` mapped through
`u_scale`/`u_shift`, which `sdLinkBoxes` computes before taking the min with
`u_ub`; for `expr_lb/ub` it would compute the interval of the column-list
form over post-presolve column bounds plus `expr_shift`, which `sdLinkBoxes`
computes too. The only zero-LP source that would NOT be dominated is
presolve's *implied* column bounds (`implColLower/Upper`), which are never
committed as hard bounds -- but they are deliberately not recorded for
complementarity members, which is exactly what the lambda columns are.
Unexplored for the leader columns of the expr forms; that is a real
candidate, with its own soundness question, not a refresh.

Two contract facts of that consumer:

* **Static bounds compose by max/min only.** No selection, no averaging:
  the box is `max(live lo, static lb)`, `min(live hi, static ub)`, except
  when the two boxes do not intersect (lower above upper + 1e-9): then the
  stored box is used as it is (`intersectBox` in `SdRootAggregate.cpp`). A tighter
  static bound composes safely and monotonically. The one real constraint is
  that a static bound must be valid for the MODEL, not merely "some optimal
  dual satisfies it" -- which holds here only because
  `derive_and_apply_lambda_bounds` also commits it as a hard column bound.
* **`expr_shift` semantics.** `remapSdTemplate` sets it to
  `sum_k val[k] * amap.constant_k`, so `original = presolved form + shift`.
  The consumer applies it consistently to the box and to the assembled row
  constant.


Rows are another matter. The exact strong-duality rows live in `model_`,
which presolve operates on. Adding rows after presolve would mean presolve
reduced a WEAKER model, and a reduction that preserves an optimum of the
weaker model need not preserve one of the tighter model -- presolve may have
fixed a variable on reasoning the added rows invalidate. That is the same
class of trap as the dual-reduction bugs of presolve and needs a real
soundness argument, not just remapping. Bound tightenings may move; model
rows may not.

The template's CONSTRUCTION stays before presolve. `postSolveStack` is
anchored ONCE to the ORIGINAL model (`BranchAndBoundData::init()` calls
`initializeIndexMaps(numRow, numCol)` before any presolve, and captures
`orig_model_` there), and `remapSdTemplate` always transforms FROM
`orig_model_->bilevel_.sd_template` through that cumulative stack, at the root
and at every restart. A template built in root-presolved space would be fed to
`buildAffinePrimalMap` as if its columns were ORIGINAL columns, addressing
unrelated columns at the first restart. It would need its own map anchored at
the root-presolved model, plus a source for the base form (built from
`data_.dl`, `data_.b` and LL var bounds, all reformulation-space). Not a
relocation -- a second mapping layer.

## The closed form stays out of `Presolver::fastPresolveLoop`

Arguments for moving it in:

* It is a per-row algebraic rule -- exactly the shape of what that loop already
  runs.
* Precedent exists: `complementarityBoundTighten` is bilevel-aware, lives in
  the loop, and has a dedicated progress counter (`ComplPresolveState::tightenProgress`) with a written
  rationale for alternating with the generic passes.
* **Two of its guards are bound-dependent** -- `rhs_eff_r >= 0` over the
  leader box, and `lb_j == 0`. Presolve tightening the leader box or fixing
  `lb_j` can flip a declined row into a qualifying one, so later rounds could
  fire on **more** rows. Frozen at build time, that can never happen.

Arguments against:

* The guards reference the LL/UL split, stationarity-row identity, `dl` in the
  maximize convention, and leader-coupling. `Presolver` sees a flat MIP plus
  `bilevel_.pairs`.
* The validity proof is stated over the KKT system **as built** ("no other
  stationarity constraint mentions lambda_r"). After substitution or row
  merging that premise must be re-established, not assumed.
* Empirically, that loop is where the OR30x100 collapse happened: root probing
  pulled lambda from ~499 to ~0.78 (multi-round tightening), then pinned 99 mu
  columns to zero and the instance stopped closing. Adding a bound source there
  needs a paired measurement, not just a soundness argument.
* The closed form is a FOLLOWER-STRUCTURE certificate (singleton
  leader-coupled row, sign guards, free-dual guard, lb_j == 0, rhs over the
  leader box) whose value dl_j/a is box-independent and only
  REPRESENTATIVE-valid, and C1.d's absorption decision is keyed on exactly
  that validity class (the facts table's stamp). Moving it would re-derive
  a follower certificate against a transformed system for no tighter value.

## Why "discretionary": the measured trade

`bilevel_derived_dual_bounds` governs a genuine two-sided trade. In a paired
study on the benchmark set (same binary, `-r lp-lp -V -t 600 -j 1`) each
setting solves instances the other does not, with no objective disagreement.

Among instances both solve, 82-87% are neutral, but the tails are large and
asymmetric: 29 helped >=1.25x (best 292.8x on interKP-200-100-1-4), 11 hurt
(worst 12.9x). The noise floor is +-27% -- 225 of 235 non-gated instances have
**bit-identical node counts** between the two runs -- so only the >=2x buckets
carry signal.

**No a-priori predictor of the sign exists.** Established, not merely
unfound: 13 collision classes have byte-identical derived-bound vectors and 11
are label-mixed. `interKP-300-100-3-1` (solve WIN) and `-3-2`/`-3-3` (solve
LOSSES) differ in **exactly two RHS numbers**. Leave-one-family-out on 48
features gives recall 5/10 at precision 0.15, worse than firing on the whole
gated set.

A structural gate does exist at family scale: `derived == coupled_rows > 0`
fires on 80/434 instances with **100% recall on the solve-losses** and 12.5%
precision, computable offline from the model. Its complement is verified inert.

Mechanisms falsified with controls, so nobody re-treads them: cut-family
effects (disabling BPC or the lambda-tilt changes nothing systematic; mode 3 --
consumers fed, no column bound -- removes losses **and** gains together), pair
loss, redcost tightening, presolve structural reductions, cut dynamism,
restart-driven pair loss, the globalize kill-switch, root-lift, bound
attainment (runs backwards), candidate-ranking scale sensitivity (normalising
made things worse), box inflation for the cut (measured worse), and cut
degradation itself -- helped instances degrade **more** (median ON/OFF cut
score 0.345) than hurt ones (0.830).

What survives: the column bound moves the LP vertex, which simultaneously
tightens the relaxation and shifts the apex of the complementarity intersection
cuts. The two cannot be separated -- a cut is only useful if it cuts off the
*current* LP point, so cuts derived at a differently-bounded vertex would not
bind.

## Complementarity-aware bound-dual bounds: measured inert

A pass that derives finite upper bounds for bound-duals whose ub the
complementarity-BLIND fixpoint necessarily leaves at `+inf` (a sixth channel
inside C3, alternating with the generic fixpoint) fires exactly as designed:
over the 434-instance curated set it committed **601,302** tightenings on
168 instances (up to 116k on `neos-787933_50_50`).  Every one of them was
newly finite, so `committed == derived == newly_finite` on every
instance -- the pass only ever turns `+inf` finite, never sharpens a finite ub.

It is nonetheless **inert**: across two full sweeps the time ratio flips
sign around 1, the median delta is exactly 0 s, and the opt/infeas/TL splits
are identical.  The reason is structural, not statistical:

* **Every tightening is a `mu` (bound-dual), never a `lambda` (row dual).**
  Measured: `mu` ubs 4,229 -> 479,327 with the flag on, `lambda` ubs 156,105 in
  BOTH arms, with **zero** instances changing their lambda count.
* The consumer of a finite dual ub in the measured configuration, the
  coverage gate of the static strong-duality block (the flag `-R` of the
  measured build; the root SD block, `bilevel_sd_root_block`, is its present
  form), needs a finite bound on a **row dual**.  The block's coverage gate,
  `sdLinkCovered` in `SdRootAggregate.cpp`, reads the boxes of the row duals
  that multiply a leader expression; a bound-dual bound never enters it.
  The pass never writes a row-dual bound, so the gate cannot move: the
  block was skipped on the same **154** instances with the flag on and off,
  **zero** flips either way, and the overestimator count was unchanged on
  all 270 instances where the block is built -- despite the pass firing on
  43 of the 154 skipped ones.
* The one consumer that *did* react to the newly finite `mu` ubs was the
  bound-product-cut path, whose shifted-apex globalization pooled a
  non-globally-valid cut and produced a **wrong** `Optimal` on
  `general20-20-10-20-20-4` with the static block switched off in favour
  of the lazy SD separator (`-X`), which the solver does not have
  (-197.361653272 vs the true -201.513513514;
  `bilevel_bound_product_cuts=off` or `bilevel_node_cut_globalization=off`
  restored it).  That failure did not reproduce in the full sweeps under
  the static block, nor on a single seed with the lazy separator after the
  sense of its node-local cuts was corrected; whether that correction cured
  it is unconfirmed.

So a finite bound-dual ub is a liability rather than the "interdiction lever"
it was expected to be: the quantity it produces is not the quantity any
consumer needs, and the only consumer that noticed it was unsound.  The
solver therefore derives no such bounds.  Reviving this idea requires
deriving **row-dual** bounds, which is a different derivation, not a
different flag.

## The loop run inside presolve: measured and ruled out

The loop run was built and measured: a `Presolver` pass called from
`fastPresolveLoop`, with the rules travelling on `HighsLp::bilevel_` and
both bound-dependent guards re-evaluated from live bounds every round,
ADDED alongside the build-time run (non-regressing by construction). Three
independent findings rule it out; any of them alone is sufficient.

**(a) The opportunity does not exist.** A three-way split of the `d_box`
decline counter, over the 109 rule-carrying instances (per-instance maxima
across rounds):

| blocker | rules | instances |
|---|---|---|
| dual or follower column gone | 595 | many |
| leader column SUBSTITUTED out | 182 | 2 |
| `rhs_eff < 0` (box closed, still too wide) | 52 | 7 |
| leader column left only by FIXING | 3 | 1 |
| genuinely INFINITE bound | 8 | 2 |

The split matters because a single `d_box` counter conflates "leader column
deleted" with "leader column unbounded on the needed side", and fixing a
column is the LIMIT CASE of tightening its box -- zero width, maximal shrink
of `max C_r.x`, exactly the state where guard 5 is most likely to pass.
Separated, fixings are 3 rules on one instance. Folding `a_c * v` into `rhs`
instead of dropping the rule was simulated rather than inferred, and would
commit those same 3 rules. Substituted cases are not recoverable by folding
-- the remaining entries no longer span `C_r`, so summing them
under-estimates `max C_r.x` and would pass guard 5 unsoundly.

The decline-reason census over all 434 curated instances says the same:
declines are overwhelmingly STATIC. 109 instances have any candidate row,
only **12** have `candidates > derived` (i.e. any row a tighter box could
add at all), and presolve closes the box enough on only **2**
(`neos-4722843-widden_{0_100,50_50}`, 4 bounds each). On those two, root
dual bound and root LP iteration count are bit-identical with and without
the pass.

**(b) The rules do not survive a restart.** `performRestart()` replaces
`presolvedModel` with the B&B LP relaxation; a payload on `bilevel_`
survives only if the restart restores it explicitly, and the rules were
not restored. The pass is dead after the first restart regardless of what
it would otherwise find.

**(c) It is not free.** The pass ends in `checkLimits`, which polls the time
limit; the poll plus the pass's own wall time perturbs how far presolve
gets. `interKP-200-100-3-1` (`-t 60 -j 1`, same binary, same proven optimum
1287.80610022): **15387 nodes in 4/4 runs with the pass off**, versus
15387/15387/15971/15387 and an earlier 16633 x3 with it on. Up to +8% search
for nothing.

Whether the closed form should re-run at **restarts** is open: `Presolver`
does, the bilevel derivation does not. Restarts are where the OR30x100
damage landed, so the derivation stays build-time-only until measured.
C3 is `Presolver`'s scratch FBBT, committing on dual members (tighten call)
and on the free duals of '=' rows (`complFreeDualUbPass`, before the initial
sweep).

### A unit hazard for anything that re-derives inside presolve

`scaleMIP` does NOT only scale rows. Its second loop calls `transformColumn`
on every CONTINUOUS column, and `transformColumn` rescales the column bounds:

    // replace column x by x = scale * x' + constant
    // scale > 0 --> (lb - constant) / scale <= x' <= (ub - constant) / scale

In `-r lp-lp`, `relax_all_vars()` makes every primal column continuous. A rule
column is transformed on **81 of 106** rule-carrying instances, at scales from
**4 to 1024**. Any consumer that mixes pre-presolve constants (`m = dl_j / a`,
`rhs = b_r`) with live column bounds is therefore mixing units.

The loop pass above escaped it only by an accident of ordering: `scaleMIP`
runs once from `presolveReturn`, after the last `fastPresolveLoop`, and (b)
means nothing reads the rescaled bounds afterward. Three other
`transformColumn` call sites fire mid-loop, two of them with a NONZERO
constant, which shifts the variable and invalidates the stored `rhs` as well
as the coefficients. Reachability was established with a temporary
kill-switch, not by reasoning. Any pass that re-derives a closed-form rule
inside presolve must guard against this first.

## Why there is no lambda-OBBT LP

Where the closed form fires, the lambda-OBBT LP (max lambda_r over the
dual-feasibility relaxation) is REDUNDANT: measured across every family where
the rule fires -- multidimensional-knapsack 100/100, knapsack-interdiction kp
100/100, inter-kp 10/10, cclw 35/35, inter-fire 3/3 -- that LP comes back
UNBOUNDED on the raw polytope, so it can never be tighter. Once the derived
bound is committed to the model, the same LP would merely rediscover the
number already held, at one full solve per row. The solver has no such LP:
the strong-duality corners and the exact rows read the dual column box and
the oracle directly (`KktModel::sd_dual_box`).

`sd_dual_box` takes the minimum of two sources, and both are needed --
neither dominates:

- The oracle knows every certified mechanism, including a structural provider whose scope only the exact strong-duality builder meets. It does NOT know what the model already proves by other means.
- The live column ub is the EFFECTIVE bound: the accumulated min of every mechanism that COMMITTED, so where ll_presolve's dual-side zeroing or the FBBT commit was stronger (a dead row pins the ub to 0) it holds that smaller value. It does not reflect a source that registered without committing.

## Lower bounds under the cutoff at the root

`BranchAndBoundData::rootPairDualLowerBounds` (`bnb/RootDualBounds.cpp`,
switch `bilevel_root_dual_bounds`, off in the `literature` preset) runs
in two passes, each once per solve, in `evaluateRootNode`:

- before the cut loop, after the first-LP heuristics and before
  `evaluateRootLp`, over the root LP without cut rows;
- after the cut loop and the root heuristics, before the last separation
  round, over the root LP with the cut loop's rows, when the root LP's
  objective has risen since the call before the cut loop
  ([after the cut loop](#after-the-cut-loop)).

Each runs only in the main MIP, only when an incumbent exists at that
point (for the first pass: found by the first-LP heuristics, or in an
earlier round before a restart), and only when the root LP lies below the
cutoff, its bound does not close the gap to the incumbent within the
tree's optimality tolerances (the root is pruned then), and some candidate
exists; a pass that has run is not repeated after a restart, and its
bounds survive the restart.  `evaluateRootLp` propagates the raised bounds
and re-solves the root LP; after the second pass, the separation round
that follows does.

The candidates are the continuous dual columns of the complementarity
pairs.  A raised dual bound acts through its pair: it forces the primal
residual to zero.  At a pair the root point violates (both sides
positive), that cuts the root point off.  At a pair the root point
satisfies, the root point stays feasible, and the bound acts only through
propagation and the cuts that read the duals' bounds.  The duals of the
violated pairs therefore come first, and the others run only after a
raise at a violated pair (see the stop rule below).  For each candidate
the pass minimises the column over the root LP (with its cut rows, all
globally valid) with the global domain's column bounds and model row
sides and the cutoff row `c^T x <= upper_limit`.  The domain's bounds and
sides matter at the call before the cut loop: the root LP there has not
yet taken the row pins and column bounds that the first-LP heuristics
and propagation left pending (the `evaluateRootLp` after the pass
flushes them).  With the LP's own row sides the auxiliary LP's minimum
of the root objective is up to 36 % weaker (interKP-200-100-2-3, 98
pinned rows), and on interKP-400-100-4-1 (mip-lp) the pass raises 127
bounds instead of 143.  After the cut loop the LP's sides equal the
domain's.  The bound comes from the LP's row duals `y`, not from its
objective value: with `d = e_j - A^T y` recomputed from the matrix,
`x_j = y^T A x + d^T x` is bounded below by the sum of `y_i` times row
`i`'s side that `y_i`'s sign selects and `d_k` times column `k`'s domain
bound that `d_k`'s sign selects.  This holds for any `y`; a multiplier
on an infinite row side is dropped.  A `d_k` on an infinite column bound
is taken as zero when `|d_k|` is at most the dual feasibility
tolerance, a tolerance-based claim; a larger one leaves no bound, which
the `-V` line counts as a proof refused for an infinite bound.  Without
the tolerance, round-off alone refuses 4686 of the 6587
proofs on nexp-150-20-8-5_0_100 (lp-lp; every offending `|d_k|` below
1e-9), and the kept bounds depend on the simplex path.  The lower bound becomes that value less the
feasibility tolerance.  An LP that ends unbounded (a free dual with no
finite minimum) or stops early gives no bound and the pass goes on.

The LPs run on one auxiliary LP from the root basis (the cutoff row's
slack basic), each from the previous optimum.  A known point of the same
polytope bounds the minimum from above, and a raise needs a proof `v` with
`v - feastol * max(1, |v|)` above `lb + feastol * max(1, |lb|)`.  A
candidate is therefore skipped without an LP when a known point has it
within these two margins of its lower bound: the root point while it lies
within the domain (then it is not a candidate; the domain can tighten
after the root LP solve) or the optimum of an earlier minimisation whose
primal infeasibility is within the feasibility tolerance.  The pass ends
when the cutoff makes the LP infeasible, at the time limit, when it
reaches the satisfied pairs' duals without a raise at a violated pair, or
when the LPs since the last raise at a violated pair (or since the start)
have taken three times the pass's unit of work: the first root LP's work
(`root_lp_.firstlp_ticks_`) before the cut loop, the root LP's work since
the call before the cut loop after it, in both passes at most 5 effort
seconds.
An LP's work counts its own simplex work and a set-up charge of 3 ticks
per matrix entry, row and column, and each LP's work deadline is what is
left of that allowance; an LP whose set-up charge alone uses up what is
left is not started.  The charge is measured:
a solve that takes no simplex iteration costs 2.5 to 4.5 ticks per entry
in wall time (nexp-150-20-8-5_0_100, interKP-500-100-2-4,
interKP-400-100-4-3), and the simplex work counts none of it.  Without it
the 6587 LPs of nexp-150-20-8-5_0_100 (lp-lp) book a third of their wall
time.  The work is booked as "root bounds" in the work report; `-V`
prints, per pass, the candidates and those at violated pairs, the LPs, the
skipped candidates, the refused proofs, the raised bounds and those at
violated pairs, the work and the unit.

Why the satisfied pairs wait for a violated raise: where the cutoff raises
no violated pair's dual, it is too loose for the others to matter.  On the
xuLarge and bmilplib instances the cutoff raises at most one violated
pair's dual.  Without the wait, and with a stall count that any raise
restarts, the pass takes 10 to 14 root LPs there and leaves the trees
about the same.  On nexp-150-20-8-5_0_100 the same pass raises 5858
satisfied pairs' duals over 25 root LPs, and a part of them makes every
node dearer: with 1228 of them the open nodes store 228 domain changes
each instead of 9, and the clean-up LP takes 63 iterations per solve
instead of 6.  On OR30x250-0.50_7.dat-0 (mip-lp) the satisfied pairs'
duals close the root: 57 violated and 91 satisfied raised bounds give a
root bound of 51382 at the incumbent 51386, the violated ones alone 49005.

Why the cap: where the root LP or the cut loop is long, one LP of the
pass is about as long, and a pass that raises nothing costs three units.
Without the cap, the pass after the cut loop on neos-848589_0_100 (both
relaxations) spends 2164 effort seconds in 21 LPs without a raise, while
the root without that pass takes 426 s; the first pass on square47_0_100
(lp-lp) spends 207 effort seconds in one LP, on supportcase12_0_100 86,
both without a raise.  On the instances where a pass raises a bound the
unit is at most 2.7 effort seconds (interKP-400-100-4-1, mip-lp, after
the cut loop); the cap of 5 leaves those passes as they are.
With the cap (root only, 1800 s limit, one job per core next to 17
others), the pass after the cut loop on neos-848589_0_100 (mip-lp) takes
15 effort seconds and the root 674 s, against 681 s with the first pass
alone; the first pass takes 15 effort seconds on square47_0_100 and
supportcase12_0_100 (lp-lp), whose roots take 272 s and 299 s against 304 s
and 402 s uncapped.

The factor three comes from the per-LP traces of the instances on which
the first pass raises bounds (`-r mip-lp` and `-r lp-lp`, seed 0, 134 runs): the
longest run of LPs before a raise at a violated pair takes 2.71 root LPs
of work (interKP-100-100-1-4, mip-lp, one raising LP), at most 2.63 on the
others (OR5x250-0.50_9.dat-50, mip-lp).  Where no bound rises and one LP
is long, the pass ends with its first LP, which the work deadline stops at
three root LPs: eil33-2_0_100, irp_0_100,
nursesched-medium-hint03_0_100 and nw04-0.100000 (both relaxations).  On
opm2-z10-s4_0_100 the root LP is long, so the pass reaches the end of the
violated pairs' duals within 0.5 to 1.3 root LPs and raises none (lp-lp:
1375 of 141075 candidates at violated pairs, 135 LPs; mip-lp: 1376 of
3087, 101 LPs).  On nexp-150-20-8-5_0_100 it runs the 8 violated pairs'
duals, 0.03 root LPs, and raises none.  On the xuLarge and bmilplib
instances it takes 0.2 to 1.6 root LPs where no violated pair's dual
rises and 3.2 to 4.2 where one does.

Why the minimum: the root probe also raises dual lower bounds, through the
dual proofs of its refuted probe LPs (`applyProbeProofFBBT`).  A proof is
the dual the simplex returned at the probe's cutoff exit, so its bound
depends on the solve's path.  On interKP-300-100-5-2 one such bound, on the
dual of the follower knapsack row, comes out at 0.36 or 0.62 depending on
the simplex path, and that one bound moves the root bound between 3402 and
3442: the path-aggregation c-MIR cuts read it.  The LP minimum is the
strongest bound the root LP and the cutoff prove, and the minimum is the
same for every optimal vertex; the proof row recovers it up to the dual
feasibility tolerance.

Why only lower bounds: the duals that matter are basic at an interior
value.  The c-MIR transformation (`HighsTransformedLp`) substitutes a
continuous column by its closer bound; an upper bound tightened to near the
value takes the substitution, and the cut loses the lower bound.  On
interKP-300-100-5-2 tightening both sides gives a root bound of 3371,
upper bounds alone 3374, lower bounds alone 3495.

Root bounds on the interKP instances of the espresso set that do not
close at the root with the minima (mip-lp, `-j 1`, seed 0,
`mip_max_nodes=1`; switch off and on):

| instance | off | on |
|---|---|---|
| interKP-200-100-3-2 | 2245 | 2307 |
| interKP-200-100-4-1 | 961 | 979 |
| interKP-200-100-4-3 | 2513 | 2552 |
| interKP-300-100-2-1 | 1559 | 1584 |
| interKP-300-100-2-2 | 2727 | 2860 |
| interKP-300-100-3-2 | 3497 | 3579 |
| interKP-300-100-3-3 | 4992 | 4998 |
| interKP-300-100-5-2 | 3402 | 3495 |
| interKP-400-100-4-1 | 1974 | 2012 |
| interKP-400-100-4-3 | 4983 | 5299 |
| interKP-400-100-8-3 | 6716 | 6731 |
| interKP-500-100-2-4 | 6453 | 6671 |
| interKP-500-100-4-2 | 4117 | 4645 |
| interKP-500-100-4-3 | 5984 | 6053 |

With the minima interKP-200-100-3-1, interKP-300-100-3-1,
interKP-500-100-1-2 and interKP-500-100-3-1 also close at the root.  The
bounds themselves do not depend on the root LP's vertex, but the root
bound still depends on the rest of the root: the work the root has booked
before the minima changes the later separation rounds.  The minima take
1.2x to 5.7x the work of the root LP on these instances, set-up included.
Seeds 1-3 on interKP-300-100-5-2 give 3495.1 to 3497.3 with the minima
and 3399 to 3402 without.

On a mip-lp seed panel (seeds 0-3, switch on against off)
interKP-200-100-4-1, interKP-300-100-3-2, interKP-300-100-5-2 and
OR30x250-0.50_7.dat-0 solve on every seed with the minima and time out without; the
interKP instances take 0.65x the time.  Under lp-lp xuLarge takes 1.04x
the time and bmilplib 1.03x; the other trees stay about the same.

### After the cut loop

The second pass runs the same LPs over the root LP that the cut loop has
built, once per solve, after the root heuristics and before the last
separation round.  It runs only when the root LP's objective has risen
since the call before the cut loop, by more than the feasibility tolerance
relative to it.  Its unit of work is the root LP's work since that call
(its evaluation, the cut loop's solves and the later re-solves), up to
the cap of 5 effort seconds of both passes.  The objective's rise counts
the first pass's raises and the root heuristics' bound changes along with
the cuts.  The stop rule, the order (the pairs that the post-cut root
point violates first, the others after a raise there) and the
known-point skipping are those of the first pass.

Why it raises what the first pass cannot: the cut loop narrows the slab
between the root LP's bound and the cutoff.  On interKP-300-100-5-2
(`-r mip-lp`) the root LP's objective is 2876 before the cut loop and 3495
after it, at the incumbent 3507; the second pass's 295 LPs raise 160
bounds (21 at violated pairs), and the root bound reaches 3506.7.  The
proofs use both: on the interKP instances (`-r mip-lp`, seed 0) 3432 of
the second pass's 3437 raised bounds have a nonzero multiplier on a cut
row and on the cutoff row.  The bounds at the pairs the post-cut root
point satisfies carry most of the gain: they act through propagation,
which fixes the pairs' primal sides, and through the c-MIR cuts of the
separation round that follows.  On the 37 interKP instances under
`-r mip-lp` (seed 0, against the first pass alone) the second pass takes
the family to 0.83x the time; with the violated pairs' duals only, to
0.95x.

Why the root LP's objective has to rise: where the cut loop leaves the
root bound where it was, the cut rows do not narrow the slab, and the
pass repeats the first pass's work for nothing.  On the xuLarge instances
under `-r lp-lp` it took 5 to 10 LPs, raised no bound at a violated pair,
and cost 1.6 % of the time.  The condition removes it there and keeps the
interKP gains.

The unit is the cut loop's LP work, not the first root LP's: the cut LP is
larger, and its first LP alone can take several first root LPs.  From the
per-LP traces (seed 0, the second pass uncapped, all instances of the
families above in both relaxations), the longest run of LPs before a
raise at a violated pair takes at most 2.75 units under `-r mip-lp`
except on two runs (K5020W01.KNP 3.40, interKP-500-100-3-1 5.59, each
with one such raise).  Six units in place of three change no family's
time by more than 3 %.  Rerunning the pass at every root end, after
restarts too, in place of once, gains nothing either (interKP 0.81x
against 0.83x, one xuLarge instance fewer solved under `-r mip-lp`).

The root bound at the start of the tree (`-r mip-lp`, seed 0), with the
first pass alone and with both passes, at the incumbent:

| instance | first pass | both passes | incumbent |
|---|---|---|---|
| interKP-100-100-1-4 | 1075.6 | 1077.3 | 1079.9 |
| interKP-100-100-2-1 | 523.1 | 524.2 | 524.2 |
| interKP-200-100-1-4 | 2705.0 | 2723.6 | 2744.3 |
| interKP-200-100-3-2 | 2306.7 | 2319.0 | 2319.2 |
| interKP-200-100-4-1 | 978.7 | 982.2 | 990.6 |
| interKP-300-100-2-1 | 1584.1 | 1585.4 | 1585.8 |
| interKP-300-100-2-2 | 2860.2 | 2882.2 | 2947.2 |
| interKP-300-100-3-2 | 3578.8 | 3595.1 | 3604.7 |
| interKP-300-100-5-2 | 3495.2 | 3506.7 | 3507.0 |
| interKP-400-100-4-1 | 2012.1 | 2018.9 | 2037.9 |

On a seed panel (seeds 0-3, both passes against the first pass alone)
the interKP family under `-r mip-lp` takes 0.84x the time and solves 116
of 148 runs against 112 (interKP-300-100-2-2 on every seed); OR, cclw and
xuLarge take 0.97x to 1.00x, and under `-r lp-lp` the four families stay
within 1.003x.  On cclw under `-r mip-lp` the runs take under 2 s and the
family moves between 0.94x and 1.01x across the seeds.

The earlier minima are not used as known points: an optimum of the first
pass's LPs is one of the cut LP only if it satisfies the cut rows, and
checking that saves 1 % of the second pass's LPs under `-r mip-lp`.

## Slater "exists" bounds: valid, but they slow the search

The interdiction-type exists-bounds (Slater) are valid -- gen-10-4 converges
to the exact optimum with them -- and close the coverage gap to 80/80
interdiction duals (magnitudes ~1e5-1.6e6). But they SLOW the
complementarity B&B 3-6x: tighter dual boxes make propagation force duals
positive more often -> more violated pairs -> more branching. Their intended
consumer was a VI/McCormick strong-duality block that needs finite dual
bounds, not the plain B&B, and the solver has no such consumer, so it
derives no exists-bounds.
