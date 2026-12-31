# Lower-Level Presolve — Design & Soundness Spec

The front-end rules (C1) are implemented in `beers/core/ll_presolve.h/.cpp`;
the reformulation-level companions (C2, C3, C5, C6) run in `Presolver`.

## 0. Scope and evidence base

Model-level presolve of the *bilevel instance* before the KKT reformulation,
plus two reformulation-level companions. Evidence from the certificate-ceiling
sweep (`bilevel-solvers/scripts/ll_presolve_sweep_prototype.py`, LP-grade
certificates, 3 BOBILib sets):

- Regime-1 certificates (follower rows + variable boxes only) capture **all**
  observed reductions; regime-2 (leader rows added) contributed **zero**
  additional certificates on every instance measured. We therefore build
  regime 1 only. No leader-row-derived facts are ever imported into the
  follower problem (paper Fig. 1 catch; Kleinert/Manns/Schmidt/Weninger,
  EJCO 2021, doi 10.1016/j.ejco.2021.100020).
- Yields: `xuLarge*` ≈ 500 duality fixings/instance (~1/3 of bound pairs);
  `general*` 27/30 instances with dead rows + elastic bound releases + λ pins;
  tree/rndgraph/K/interdiction: clean zero (do not expect firing there).

### What the solver has of the presolve paper's techniques

The gap analysis of Kleinert, Manns, Schmidt & Weninger (EJCO 2021) against
an earlier code state is kept as a study in
[internal/presolve_paper_analysis.md](internal/presolve_paper_analysis.md).
Of the techniques it maps, the solver has: duality fixing (the paper's
Theorem 2) as the single-variable case of rule C1.a; the never-tight special case of Theorem 3 as rule
C1.b (dead rows, bound releases) plus the primal-direction rule of the
complementarity presolve. Bound releases drop the pair of a bound that can
never be active, but no bound is moved to the leader (the paper's bound
moving). Leader bounds are propagated by the upper-level presolve
(`beers/core/ul_presolve.h`); there is no LP-based OBBT. Complementarity
probing is `Presolver::complementarityProbing`. Finite λ bounds come from
interval FBBT on the stationarity system (rule C3) and from closed forms,
not from a dual OBBT LP
([lambda_bound_tightening.md](lambda_bound_tightening.md), "Why there is no
lambda-OBBT LP"). The follower presolve reports the number of pairs removed
as `pairs_removed`. Parallel rows and columns are not built: they measured
≈0 relevance on the solver's families (section 7). The adaptive presolve
objective, reduced-cost duality fixing and the handling of the optimistic
tie case that the analysis proposes are not built.

### Why not stock Presolver as the oracle

The natural "build a standalone LL LP, run Presolver, read back reductions"
architecture is blocked by two facts: (i) `PostsolveStack` answers
per-column questions about the original columns (`getOrigColsIndex`,
`origColTransformed`, the affine primal map `buildAffinePrimalMap`), but
its reduction records are private — a caller cannot enumerate them as
"col fixed at value / row deleted"; (ii) the always-on rule block
(`kPresolveRuleSingletonRow`, `kPresolveRuleDominatedCol`, …, all before
`kPresolveRuleFirstAllowOff`) cannot be disabled via `presolve_rule_off`,
and column protection exists only via complementarity membership — marking
x-columns as fake pair members flips `hasComplementarity()` and disables all
dual reductions, killing duality fixing itself. Without a read API and a
column-protection mechanism in the stack, the rules below are implemented
directly (they are small; every certificate is explicit).

## 1. Placement and application style

**No structural shrinking of `InstanceData`.** Reductions are applied by
*bound pinning* and *pair-registration skipping*, which need no postsolve:

- Fixed follower variable `y_j := v` — pin `lb_j = ub_j = v` in
  `data_.primal_vars` before `ModelBuilder::hpr` builds columns. The column
  still exists; HiGHS's own presolve removes it internally with its own
  postsolve; every downstream index formula stays valid; the reported
  solution contains the value directly. Its bound pair(s) are not registered:
  the dual-column facts table records ub 0 for the corresponding dual
  columns (`KktModel::derive_dual_facts`, before the dual block is built),
  and the `ub <= 1e-8` guard in `add_complementarity_pairs` then skips
  registration.
- Dead LL row (never binding) — the facts table records ub 0 for its λ
  column; the row pair is skipped by the same guard. The primal
  row remains in the LP (harmless; internal presolve may drop it as
  redundant on its own).
- Row that gives a fixed variable's value (C1.a) — an equation in the KKT
  model, `<=` in the data; the dual keeps its sign, the row pair is skipped.
- Pinned-active LL row (elastic chain) — flip the row's sense to equality in
  `data_.constraint_sense` before `hpr`; equality LL rows get free duals and
  no row pair (existing behaviour in `add_complementarity_pairs`).

Rationale: every downstream consumer (solution handler,
checker, pair indexing) derives offsets from `data_` sizes and the
`ll_var_with_lb/ub_idxs` lists; structural shrinking would require touching
all of them plus a re-expansion pass. Bound pinning delivers the same Δk
(pairs not registered = branching dimensions removed) at ~zero risk.

## 2. Component C1 — `LLPresolve` (`beers/core/ll_presolve.h`)

Runs in `KktModel::run_bilevel_presolve()` on `data_` +
`primal_vars`, after the upper-level presolve and before `hpr` builds the
KKT model. Option `bilevel_presolve_lower_level` (default **on**;
`bilevel_presolve_lower_level=off` disables; sub-gates `bilevel_ll_duality_fixing`,
`bilevel_ll_dead_rows`, `bilevel_ll_elastic_chain`, `bilevel_ll_block_basis` for A/B).

**Rule order matters**: fixings shrink the boxes the FBBT uses.

### C1.a Joint duality fixing

Code: `beers/core/joint_fixing.h/.cpp` (the rule), `LLPresolve::duality_fixing`
(its application). Option `bilevel_ll_duality_fixing`.

**Statement.** Written for a follower that minimizes `d'y` over its `<=` and
`=` rows and its bounds. For a follower variable with `d_j != 0` let
`u_j(x)` be the best value `y_j` can take: its bound in the improving
direction, or the value at which a row whose only free follower variable is
`y_j` is tight, whichever is reached first. Let J be a set of such variables
and K the other follower variables. If for every leader point `x` in the
leader box and every follower-feasible `y` the point `(u_J(x), y_K)`
satisfies every follower row side that an entry of J can push towards
violation, then `y_J = u_J(x)` at every follower optimum, for every `x`.

*Proof.* Let `y` be follower-feasible. `y_j` satisfies its bound and the rows
that define `u_j`, so `d_j u_j(x) <= d_j y_j` for every `j` in J. The point
`(u_J(x), y_K)` is feasible: a side that no entry of J pushes towards
violation holds because it holds at `y` and the exchange only moves it away
from its limit; every other side holds by assumption; the bound of `y_j` in
the improving direction holds by the choice of `u_j`, the other one because
`y_j` satisfies it and `u_j(x)` lies on the far side of `y_j`. Its objective
is lower than that of `y` by `sum_J |d_j| |y_j - u_j(x)|`, so an optimal `y`
has `y_J = u_J(x)`. QED

What the statement rests on:

- **`d_j != 0`.** With `d_j = 0` the exchange does not improve anything and
  the optimistic leader may prefer another value. `|d_j| <= 1e-7` counts as
  zero (`kObjEps`).
- **Equations** have two sides, and every nonzero entry pushes one of them.
  A variable in an equation with another open variable is therefore fixed
  only if the equation holds at the exchanged point for every value of the
  others, which happens when the variables of the equation are fixed
  together at values that satisfy it.
- **`u_j` as a minimum.** The minimum of several bounds is not affine in
  `x`. The rule fixes `y_j` only where one of them respects all others at
  every leader point, so that one bound or one row gives the value.
- **No follower optimum.** Where the follower is infeasible or unbounded for
  some `x`, there is no optimal `y` and the statement says nothing about
  that `x`; no bilevel-feasible point has it.
- **Region.** Only the leader's box and the follower's rows and bounds enter
  (the regime rule of section 0). A leader box that the upper-level presolve
  has tightened contains every leader point of a bilevel-feasible point.
- **Infinite bounds.** A side whose maximum needs a missing bound is not
  proven; a variable without a finite bound in the improving direction and
  without a defining row has no `u_j`.
- **Fixed by the instance.** A follower variable with equal bounds is a
  constant: it is not a member of J and does not count as open.

**Finding J.** Start with every variable that has a value `u_j`. Check every
row side with a harmful entry; where the check fails, all variables with a
harmful entry in that side leave J and the other rows they are in are checked
again. When no check is left, J satisfies the statement. The
single-variable rule (no row blocks the move) is the case without a harmful
entry; those variables never depend on a check. A chain `y_1 <= y_2 <= ...`
whose members all want to grow is fixed in one search, although every member
but the last is blocked by a row of the next.

**Checking a side.** The side is an affine form that must stay `<= 0`. The
form is maximized over the boxes, with a variable of J at its value: first
with its box where a row gives the value, then with that row substituted.
Where only leader columns are left and the maximum is still positive, the
check may subtract up to two follower rows, each chosen to cancel the column
the maximum depends on most: a nonnegative multiple of a follower row holds
at every follower-feasible point. This proves what no box says. In
`z <= x, z <= M w, x - z + M w <= M, w <= 1`, with `z` and `w` both wanting
to grow, `z = x` and `w = 1` needs `x <= M`, which is the sum of the last two
rows (50 such pairs in `neos-3754480-nidda_50_50`).

**Arithmetic.** Every decision is the sign of a sum of products of stored
doubles, computed exactly (`lp::ExactSum`). There is no tolerance: a side
with right-hand side `1e6` that the exchanged point violates by `1e-9` is a
failed check. A quotient of two coefficients may be rounded, because a row
may be added with any multiplier; what the rounding leaves is a small
coefficient that enters the maximum like any other. The price is that a
side which holds only up to rounding of its data is not proven.

**Work.** The search counts the row entries it visits. At
`kFixingWorkLimit` it stops: a variable with a row that could define its
value gets no value, and all variables with a harmful entry in a row with
another open variable, or in an equation, leave J in one pass. What is left
needs no proof from such a row. Subtracting rows may use half of the limit.
The report says when the limit is reached.

**Effect on the model.**

- `u_j` a bound: `lb_j = ub_j = u_j` in `data_.primal_vars`. The multiplier
  of the other bound is 0 at every follower optimum, because `y_j` is not
  at that bound; the multiplier of the fixed side stays free from above
  ([below](#the-fixed-side-mu-stays-free-ranged-fast0507vpphard)).
- `u_j` from row `r`: the row is tight at every follower optimum. The KKT
  model gets it as an equation (`LLPresolve::row_tight`,
  `KktModel::build_model`), so its pair is resolved. The instance data keep
  the `<=`: the multiplier keeps its sign, and the structure detections
  (gated network, implied-binary leader, exact strong duality) read the
  follower as the instance states it.

Both only add facts that hold at every bilevel-feasible point; every
follower multiplier that is valid without the rule is valid with it, so the
rule composes with every rule on the dual side. Rows whose follower
variables are all fixed keep their multipliers; dropping them is sound but
changes nothing the KKT presolve does not do itself
([measured_negatives.md](measured_negatives.md#joint-duality-fixing-variants-not-kept)).

**Sign trap (a wrong sign gives a wrong optimum on T1-6-2):** the code
stores `dl` in MAXIMIZE convention (see "MAX-convention code witnesses"
below), so the improving direction of `y_j` is up when `dl_j > 0`;
`beers/check/TestLLPresolve.cpp` pins the convention, and
`beers/check/TestJointFixing.cpp` the cases above.

### C1.b Fixpoint FBBT + dead rows + elastic releases

One shared **fixpoint** interval propagation over the *LL rows only*, with
variable boxes = leader bounds (integrality relaxed to its box — a
relaxation, so certificates remain sound in both `lp-lp` and `mip-lp`) and
follower bounds (post C1.a pinning). Scratch arrays only; **the model's
follower bounds are never tightened** (a derived y-bound is parametrically
valid and could per paper Obs. 2 even be moved, but committing it would
change follower data consumed by greedy/fathoming/PADM — out of scope; the
scratch bounds serve only as certificates).

The fixpoint is essential: single-round interval arithmetic over raw boxes
provably misses the `general*` reductions (dense-row activities become
finite only after y-ubs propagate in from the `inter` rows). Iterate to
fixpoint with a round cap (default 10) and a work limit.

Deductions, per LL inequality row `r` (≤-form, rhs `b_r`, activity bounds
`[act_lo, act_hi]` from the scratch boxes):

1. **Dead row**: `act_hi < b_r − eps` → row can never bind → `λ_r := 0`,
   row pair skipped. (Safe computable case of paper Thm 3.)
2. **Forced row**: `act_lo > b_r − eps` (with feasibility ⇒ activity = b_r)
   → row always binds → flip sense to equality (free dual, no pair).

Per follower bound (`y_j`, lb side; ub symmetric):

3. **Bound release**: scratch `lb'_j > lb_j + eps` → the bound can never be
   active → `μ^lb_j := 0`, bound pair skipped. (Bound is NOT moved or
   tightened — release only.)

### C1.c Elastic chain (λ pinning; the `general*` mechanism)

After C1.b, build the *stationarity system* from data (λ per LL inequality
row, μ per finite follower bound, all ≥ 0 after sense normalization;
equalities `±D^T λ ∓ μ^lb ± μ^ub = ±d` per the fork's exact stationarity
convention — implementer verifies against `dual_lower_level`). Run interval
FBBT to fixpoint with the C1.b releases applied (`μ := 0`, dead `λ := 0`):

- λ with `ub == lb` (pinned, e.g. the elastic doubleton `λ + μ = d_pen` with
  `μ := 0` → `λ := d_pen`): if pinned **> 0**, its row binds at every KKT
  point → flip that row to equality in `data_` (releases the row pair).
  If pinned at 0 → same as dead row.

Certificate note: this chain is regime-1-sound because every input fact
(release, dead row) was follower-only certified; the stationarity system is
follower data by construction.

### C1.e Empty-D rows (`bilevel_ll_empty_d_rows`)

NAMING NOTE: **C1.d** is the dominated-bounds rule (`apply_dominated`), and
the empty-D rule is **C1.e** everywhere in code, report and
`solver_options.md`.

A lower-level row `p` whose follower block is empty — `D_p == 0`, i.e. the row
reads `C_p x <=/= b_p` and constrains the leader only — has a provably
removable multiplier. Detection is **purely structural** (`view.D[r].empty()`
in `build_ll_structure`): no FBBT, no tolerance, no fixpoint, no LP. The
commit is `λ_p := [0, 0]` in `apply_dual_side`, alongside the dead rows.

Certificate (three independent facts):

1. `λ_p` occurs in **no** stationarity row: its coefficient in column `j` is
   `-D_pj`, which is 0 for every `j` (`ll_stationarity_constraints` scatters
   exactly `data.D`). Pinning it therefore cannot make stationarity
   unsatisfiable.
2. Its contribution to the strong-duality row is identically zero: the base
   form carries `-b_p*λ_p` and the SD link carries `z_p = λ_p*(C_p x)`,
   together `λ_p*(C_p x - b_p) = -λ_p*s_p`, which complementarity forces to 0
   for an inequality row and which vanishes identically for an equality row
   (`s_p == 0` there).
3. In the follower's dual objective the term is `λ_p*(b_p - C_p x) =
   λ_p*s_p >= 0` for an inequality (primal feasibility of the row gives
   `s_p >= 0`, the sign constraint gives `λ_p >= 0`), and identically 0 for an
   equality. Zeroing it therefore weakly **improves** the minimised dual
   objective while preserving dual feasibility.

Follower optimality is certified by the EXISTENCE of a valid multiplier
vector, so from any KKT multiplier vector we reach another one with `λ_p = 0`
and the SAME `(x, y)`: no bilevel-feasible point is discarded.

Two things the rule must get right:

- **BOTH bounds**, not just the ub. An LL equality row's dual column is FREE
  (`ll_dual_variables_for_primal_constraints`), so a ub-only commit would
  leave `[-inf, 0]` — an assertion `λ_p <= 0` that the certificate does not
  make, and which would not trip `add_complementarity_pairs`' `ub <= 1e-8`
  guard in the intended way either. Equality rows are a large share of the
  population (on `square47_0_100`, almost all of it).
- **The row stays enforced.** It constrains `x`, and under the optimistic
  convention `x` must keep the follower feasible. Deleting it changes the
  feasible set; re-tagging it as a leader row would shift
  `ul_num_primal_constraints` and with it every index keyed off the UL/LL
  split (`C_rows_for_primal_var_idxs_`, `build_d_rows`, the dual column
  layout, the SD template). Pinning the dual buys the same reduction with
  none of that blast radius.

Ordering: the commit rides inside `apply_dual_side`, hence **before** C1.d's
`apply_dominated`. Both run in `KktModel::derive_dual_facts()`, which
writes them onto the dual-column facts table (`data/dual_column_facts.hpp`)
before the dual block exists and owns this ordering (and the rule that every
fact precedes pair registration); the closed form is the step between them.
That is required — C1.e is a λ-pin SOURCE, and C1.d is
deliberately last among those because a witness λ pinned to 0 can absorb no μ.
It could not collide with a C1.d witness in any case: a witness row is a
SINGLETON in the follower columns, which an empty-D row is not
(`dominated_bounds` bails on `j < 0`).

An empty-D row contributes nothing to `dcol_idx_`, so its λ column appears in
no stationarity row and no stationarity FBBT reads its interval.

Side effect on the SD template: the λ box is the single point `[0, 0]`, so
the link is folded away (a zero term) at template install and again at the
root (the constant-factor fold) rather than estimated, so it cannot veto
coverage.

### C1.f Block bases (`bilevel_ll_block_basis`)

Code: `beers/core/block_basis.h/.cpp` (the rule),
`beers/core/basis_enclosure.h/.cpp` and `interval.h` (its arithmetic),
`LLPresolve::block_basis` (its application).

**Statement.** A *block* is a connected component of follower rows and open
follower variables, connected through follower columns. Its LP at a leader
point `x` is

    max dl_B' y_B   s.t.   D_B y_B <= / = b_B - C_B x,   l_B <= y_B <= u_B.

Take a basis of this LP. Its dual vector `lambda*` (row multipliers and bound
multipliers) does not depend on `x`, because `dl` does not. Its primal solution
`y_B(x)` is affine in `x`. Suppose `lambda*` is dual feasible, and `y_B(x)`
satisfies all rows and bounds of the block at every `x` of the leader box at
which the block has a feasible `y`. Then `lambda*` is an optimal dual vector at
every such `x`, and the follower-optimal points of the block at `x` are exactly
the feasible `y_B` that are complementary to `lambda*`.

*Proof.* `y_B(x)` and `lambda*` belong to one basis, so they are complementary.
Where `y_B(x)` is feasible, the pair is optimal by LP duality. A feasible `y_B`
is optimal exactly if it is complementary to one, and then to every, optimal
dual vector, so also to `lambda*`. QED

**Checking the basis solution.** Each basic variable, a follower variable or
the slack of a row, is an affine form in `x`, read off a row `rho` of the basis
inverse. For each finite side of it:

1. The form is bounded over the leader box term by term. The box is the one the
   KKT model has. Leader rows do not enter. A term that needs a missing bound
   is no proof.
2. Where that fails, the side is still fine if the block is infeasible at every
   `x` that violates it. With `v` the nonbasic variables (row slacks included)
   at their values `v_N`, all solutions of the block's equations satisfy
   `y_p + sum_j alpha_j (v_j - v_N,j) = (y_B(x))_p` with `alpha = rho' N`. If
   every `alpha_j (v_j - v_N,j)` is nonnegative on the bounds of `v_j`, a
   feasible `y` has `(y_B(x))_p >= y_p`, which is at least the lower bound.
   (This is the dual ratio test without a candidate; the upper side is the
   mirror image.) It settles `0 <= y <= x` with `x` in `[-1, 1]`.

**What is proven, and on which numbers.** An LP solver proposes the basis, that
is, a status for each row and variable. Nothing else of its answer is used. The
statement above is then checked for this basis on the block's data as the
doubles they are stored as (the numbers the KKT model has), in outward-rounded
interval arithmetic:

- Interval Gaussian elimination on the basis matrix. It ends only if every
  pivot interval excludes zero, which proves the matrix regular. Every solution
  with the factors encloses the exact solution.
- The sign pattern of `lambda*`. The KKT facts need the signs of the exact dual
  vector of the basis, not of a rounded one next to it: a multiplier taken as
  zero that is `1e-17` leaves stationarity without a solution. A multiplier
  counts as positive if its interval lies above zero, and as zero only if its
  interval is the point zero. An interval that holds zero and other numbers
  refuses the block.
- The two checks of each basic variable, on the ends of the intervals.

An operation without a rounding error adds no width (its error is computed
exactly, as in `lp::ExactSum`). On data for which the elimination is exact, such
as small integers with a triangular or a `+-1` basis matrix, all intervals are
points: a zero multiplier is a proven zero, and a side that holds with equality
is proven. The price is that a block is refused where rounded coefficients
cancel (20 blocks of `atlanta-ip_50_50` hold up to `1e-16` only).

So the statement is proven for the follower with the stored doubles as its data,
without a tolerance. That alone is not enough for the facts below.

**Near ties are refused.** A positive multiplier becomes a hard statement: the
row is tight, the variable is fixed. The KKT model is softer. It accepts a
stationarity row that is off by `mip_feasibility_tolerance` (`1e-6`), and a
multiplier up to that size counts as zero. To it, a price of `1e-7` is a tie, and
so is one of `1e-16`, which a tie of decimal data leaves in doubles
(`3 * 1.1` against `3.3`, `synth_block_tie`). The leader may then choose among the
tied follower points, and a rule that fixed one of them would lose optima that
the model without the rule finds. A multiplier therefore counts as positive only
if it stays positive when the stationarity row of every block variable `k` is
off by

    delta_k = 1e-6 + 2^-50 (|dl_k| + sum_i |D_ik| lambda*_i).

The first term is the default tolerance of the KKT model (a constant: it does not
follow a changed `mip_feasibility_tolerance`), the second covers the rounding
of the numbers in the row (`2^-53` relative each). With `rho_p` the rows of the
inverse of the basis matrix, such residuals move `lambda*_r` by at most
`shift_r = sum_p |rho_pr| delta_p`, and the price of a nonbasic variable `j` by at
most `delta_j + sum_r |D_rj| shift_r`. A multiplier or price inside this range,
but not the point zero, refuses the block. The sum runs over the basis inverse,
so a multiplier that is a small difference of large terms inside the elimination
carries the residuals of these terms. The rows `rho_p` are the ones the primal
check needs anyway. The test can only refuse, so it is computed in plain
floating point.

A size measure relative to the terms of the last sum alone would not do: a price
of `5e-8` next to costs of 3 is far above rounding and still a tie to the KKT
model.

The primal side has no such margin. Let `y` be a follower optimum of the
unrounded data at a leader point `x`. In the stored data its value may miss the
follower value by some `eta`, and then it has slack of at most
`eta / lambda*_r` in a row that the model makes an equation. The test above gives
`lambda*_r > shift_r >= 1e-6 / max_k |D_rk|`, because
`sum_p D_rp rho_pr = 1`. So the slack, relative to the largest coefficient of the
row, is at most `1e6 eta`.

`eta` is about `1e-16` times a sum `T` of terms, and `T` holds more than the
numbers in one row: by duality, the two follower values differ by the rounding
of the right-hand sides and coefficients times the multipliers of an optimal
basis *of the unrounded follower*. `T` therefore contains
`sum_i |b_i| lambda'_i` with these multipliers `lambda'`, besides the terms
`|dl_j y_j|` and `lambda'_i |D_ij y_j|`. For `T` up to `1e3` the slack is about
`1e-7`, below the feasibility tolerance, and the point stays feasible for the
model. Beyond that nothing is shown. The rule cannot test for it, because
`lambda'` is not the multiplier vector it has: rounding can make another basis
optimal. With `y_0 + 1e-8 y_1 <= 1000.3000000099999057` and `y_0 <= 1000.3`, the
right-hand sides are ordinary, but with costs `1e10` and 1 `lambda'` is `1e8` and
larger, `T` is about `1e13`, and a leader row `y_1 <= 0.999995285` makes the model
infeasible although the written numbers have a solution. (C1.a alone loses it as
well.)

**Very large numbers.** A row with a positive multiplier becomes an equation of
the model, and an equation in doubles can only be met up to rounding. Next to
`7e11` neighbouring doubles are `1.2e-4` apart, far more than the absolute
feasibility tolerance of `1e-6`. A point can stay on the inner side of an
inequality of that size, but it may have no way to meet the equation, and the
model can then be reported infeasible although the follower has a solution. This
was seen under `mip-lp` with right-hand sides up to `7e11`: Infeasible with the
rule, the optimum without it. The rule does not test for such data;
`bilevel_ll_block_basis=off` keeps the inequalities.

In the other direction, a side that holds only up to rounding is not proven, and
the block is refused.

The proof is relative to the model that the other rules leave: the leader box,
the constants of C1.a, and the rows that C1.b and C1.c made equations enter as
the KKT model has them.

**The proposal.** The leader point lies inside the box: if some dual vector is
optimal in the whole box, the follower value is affine there, and then every
dual vector that is optimal at an inner point is optimal in the whole box. The
point is close to the lower bounds, by a step that the widest row shares out
among its leader columns, because a follower is mostly feasible where the leader
does little, and at the middle of the box it often is not. A block without a
feasible `y` there is refused.

**Blocks that restrict nothing.** A block is skipped if every feasible `y_B` is
follower-optimal: all its costs are zero, or equations in one open variable give
every variable with a cost, or `lambda*` is positive on equations alone. The
first two cases are seen without an LP. Dropping the pairs would be sound, but it
only hands the block to the leader
([measured_negatives.md](measured_negatives.md#block-bases-variants-not-kept)).

**Effect on the model.** Only facts of the kinds the other rules commit:

| `lambda*` | commit | as |
|---|---|---|
| `lambda*_r > 0`, row `<=` | the row is an equation in the KKT model, the multiplier keeps its sign, no pair | C1.a, `row_tight` |
| `lambda*_r = 0`, row `<=` | `lambda_r := 0`, no pair; the row stays an inequality | dead row |
| row `=` | nothing: no pair, free multiplier | |
| positive multiplier of a bound | `y_j` fixed at that bound, the other bound's multiplier is 0, the fixed side's stays free from above | C1.a |
| both bound multipliers zero | both are 0, no pairs; the bounds stay | released bounds |

A row with multiplier zero must not become an equation, even if the basis has
it tight: the optimistic leader may want a follower optimum with slack in it
(`synth_block_basis`). Stationarity stays in the model. `data` keeps the
senses and `restore_fixed_boxes` the boxes, so the structure detections (gated
network, exact strong duality) read the follower as the instance states it.

**The model stays exact.** Let M be the KKT model with the facts of C1.a to
C1.c and C1.e, which is exact: its `(x, y)` part is the set of bilevel-feasible
points.

- *No point is added.* The commits only fix variables of M, turn inequalities
  into equations and drop pairs. A dropped pair has either its multiplier at
  zero or its primal side tight, so it holds.
- *No point is lost.* Let `(x, y, lambda)` be a point of M. Replace the part of
  `lambda` in the certified blocks by `lambda*`. (i) *Stationarity*: a column
  of a certified block has entries in rows of its block alone. (ii)
  *Complementarity*: `y` is follower-optimal, so by the statement it is
  complementary to `lambda*`; in particular rows and bounds with a positive
  multiplier are tight. (iii) *The facts of the earlier rules*: below.

**Composition with the other rules.** `lambda*` must survive in the model.
There are two kinds of facts.

- *Facts that hold at every optimal dual vector*: the opposite-side
  multipliers of C1.a, the dead rows, forced rows and bound releases of C1.b,
  the pins of C1.c. `lambda*` is optimal at every leader point with a feasible
  follower, so it meets them if there is any such point (otherwise the problem
  is infeasible and every fact is right). `LLPresolve::block_basis` compares
  `lambda*` with each of these facts all the same and leaves a block with a
  contradiction alone. A row that C1.b or C1.c made an equation enters the
  block's LP as an equation; its multiplier is free in M, so either sign is a
  point of M.
- *Facts that hold only at some optimal dual vector.* These could remove
  `lambda*`, and a model without `lambda*` loses optimal points.
  - C1.d (dominated bounds) moves a bound's multiplier onto a witness row. Every
    variable of a certified block is fixed or has both bounds released, and
    `dominated_bounds` skips such variables.
  - The closed form and the reachability bound are upper bounds on single row
    multipliers. Both reach the model through `KktModel::oracle_ub`, which
    widens them to hold `lambda*_r`. The reachability bound needs this: where a
    leader column is fixed at 1, `lambda*` can price its row above the bound
    (`synth_block_reach`: 6 against 2, and the model is infeasible without the
    widening).
  - The capacity cut `h_v <= w_v + phi max(outdeg(v) / Lambda, 1)`
    ([sd_capacity_bound.md](sd_capacity_bound.md)) holds at `lambda*` and needs
    nothing. The cap row of `v` has one follower column, `a_v`. If its
    multiplier `h_v` is positive, the row is nonbasic, so `a_v` is basic and has
    no bound multipliers. Stationarity of `a_v` gives
    `h_v <= w_v + sum e` over the edge rows leaving `v` (`e >= 0`), and that of a
    gate `g` gives `e <= beta + mu_g`, with `beta` the budget row's multiplier
    and `mu_g` that of the gate's upper bound, which is at least 1. The follower
    value is `phi >= Lambda beta + sum_g mu_g`. So
    `sum e <= outdeg(v) beta + sum_g mu_g <= phi max(outdeg(v) / Lambda, 1)`.

  In the other blocks these rules act as before. Each of them bounds single
  multipliers, so for a fixed `(x, y)` the dual vectors they allow are a product
  over the blocks, and the choice in one block does not restrict another.

Rules that run on the finished model (C2, C3, C5, C6, presolve, cuts) are
statements about the points of that model and need no argument here. The dual
vectors of the heuristics are chosen inside the model's dual box
(`BilevelGreedy::select_duals`, PADM's copy of the column bounds).

**Constants.** A follower variable that the instance fixes connects no rows:
both of its bound multipliers are free from above, so its stationarity row has a
solution for any `lambda`. A variable that C1.a fixed at a bound keeps only the
multiplier of that side. It is a constant only if no row pushes it away from
the bound (`D_rj dl_j <= 0`, no equation): then stationarity gives that
multiplier the right sign for every `lambda >= 0`. Any other variable that C1.a
fixed enters its block with its own bounds.

**Work.** Almost all of the time goes into the LPs; the proof is cheap. An LP is
abandoned after two iterations per row (plus 50): from the slack basis, the dual
simplex makes a row tight per iteration, and where one basis is optimal in the
whole box it has nothing to revise. On the curated instances every certified
block with more than 50 iterations took at most 1.04 per row, and the failing
ones with a long LP took up to 8. A block is not started if one iteration per
row does not fit into what is left of `kBlockWorkLimit`, which counts LP work,
visited entries and a constant for the set-up of each LP, over all blocks.
Blocks are taken by ascending size, and the solve's deadline is looked at between
them.

`BEERS_WRITE_BLOCK_BASES` writes the certified blocks and their bases;
`beers/check/check_block_bases.py` compares them with the instance (rows, senses,
bounds, constants, and the leader box against its own bound propagation) and
checks them in rational arithmetic (ctest `beers_block_bases_rational`;
`beers_block_bases_rejects` for false certificates).

### Records & stats

`LLPresolve::LL_Presolve_Stats` aggregates the counts: duality fixings per
side, dead rows, empty-D rows, forced rows, bound releases per side, the
dominated bounds of C1.d per side, λ pins, pairs removed, wall time and the
follower-unboundedness check. `pairs_removed` (Δk) is the headline number.

## 3. Component C2 — scratch FBBT in `complementarityBoundTighten`

`complFreshImpliedBounds` (`beers/presolve/PresolveComplTighten.cpp`) runs,
on top of the one-level residuals over committed hard bounds, a bounded
**scratch fixpoint FBBT** (local lb/ub arrays over all columns, members
included, seeded from hard bounds; K rounds, default 2,
`BEERS_COMPL_FBBT_ROUNDS`, 0 = one-level residuals only).
Nothing is committed to the model except what the *existing* pair rules
already commit (λ fixings, side fixings, row pinning) — those rules simply
read stronger certificates. This gives the in-solver presolve the
`general*`-class deductions at root and after restarts even when C1 is off
(and catches anything C1's data-level pass can only see post-reformulation).

Guard: the scratch arrays must never leak into `implColLower/Upper` or any
recorded implied bound (the member guard at `changeImplCol*` holds).

## 4. Component C3 — λ-ub FBBT in Presolver

C3 is the stationarity interval FBBT over the dual columns, committing every
finite λ/μ upper bound onto the KKT model.  It is a presolve of the
REFORMULATED model, so it runs in Presolver:
`Presolver::complementarityBoundTighten` commits the finite upper bounds its
scratch FBBT pass (all rows, members included) derives on the pairs' DUAL
members as hard bounds, with C3's cap (1e14) and no margin,
tighten-only, leaving the <= eps band to the existing λ := 0 rule.

Scope: C3 bounds the pairs' dual members and the free row duals, in two places.  The pairs' dual members get their ubs from the
tighten call as above.  The FREE duals of '=' rows -- no pair, so no member
commit -- get theirs from `Presolver::complFreeDualUbPass`, which runs
before `initialRowAndColPresolve`, next to the infeasibility prescan: the
front end publishes them (`bilevel_.follower_free_duals`, original indices,
row duals only), and the pass runs the scratch rounds over the rows they
appear in and commits the finite ubs with the same cap, WITHOUT
the <= eps skip (no pair, so no λ := 0 rule owns that band; on the square
instances every such ub is exactly 0).  The early placement is what lets the
prescan prove a stationarity-infeasible follower Infeasible before the
initial sweep (without -> with the early placement: square47_50_50 25.0 ->
16.0 s, square41_50_50 11.5 -> 7.8 s; SD root finite λ corners 20 -> 43 /
17 -> 37 on the _0_100 variants).  The
fixed-side μ stays unbounded by construction: it is a bound dual, never
listed.  Espresso: identical status, objective and nodes on 155/155; the
pass fires on 8 instances (159 bounds).


### Committed dual bounds carry no margin

Both commit sites (`complFreeDualUbPass` and the member commit in
`complementarityBoundTighten`) commit the scratch bound `s` as computed,
clamped to the column's lower bound, as presolve and domain propagation
commit their implied bounds.

An outward margin (`s + 1e-9 (1 + |s|)`) would be a bound but not a value for
the multiplier.  Presolve fixes a dual at its upper bound (a forcing
stationarity row, a singleton row whose implied lower bound meets it, equal
bounds, dual fixing), substitutes it through a doubleton equation that hands
the bound to another column, or derives further bounds from it.  The
strong-duality template remap folds a removed multiplier with the value
presolve fixed it at, so a margined value misses the exact multiplier by the
margin, the exact identity cancels around it, and the folded strong-duality
row is left with coefficients and a side of size `1e-9`.  Domain propagation
divides by them, and a scaling LP solver scales the row to order one; either
turns a `1e-8` violation into a wrong `Optimal` or a wrong `Infeasible`.

An interval bound carries only the rounding error of its row sums: for a row
`sum_j a_j x_j <= b` the bound on `x_k` is `(b - sum_{j != k} a_j l_j) / a_k`,
with an absolute error below `(n + 2) u (|b| + sum_j |a_j| max(|l_j|, |u_j|))
/ |a_k|` per round (`u` the unit roundoff, `n` the row length), and the
scratch pass runs two rounds.  A committed bound therefore excludes at most
points that violate it by that amount.  Measured as the change of each
committed bound when the scratch rounds run with upward and with downward
rounding: over the 434 curated instances under `lp-lp` and `mip-lp`
(164940 commits on 182 runs) at most `2.1e-13` absolute and `2.3e-14`
relative, against a feasibility tolerance of `1e-6`.  That holds for these
instances only: a small `a_k` lifts the error above the tolerance (300 over
`5e-8` is off by `1e-6`).  The certificate tests therefore read a scratch bound
outward by its error (`ComplScratchBounds`), while the committed value stays
as computed for the reason above.  A margin of
`1e-9 (1 + |s|)` would not cover the case where the error is large either
(cancellation in a row with large terms and a small `s`): it scales with
`s`, not with the terms.

A margin belongs to bounds read off an LP optimum, which carry the LP's
tolerance: the bound-LP refinement of strong-duality cuts in the measured
code (not in the solver) needed it for a McCormick facet exactly tight at
the optimum (`miblp_20_20_50_0110_15_5`).  Interval bounds have no LP error
to cover, and that instance solves to `-285.819983` with the bounds
committed exactly.

Regression: the `beers_synth_sd_fold_tolerance_*`,
`beers_synth_sd_margin_singleton_*` and `beers_synth_sd_margin_doubleton_*`
ctest cases.

## 5. Component C4 — reporting & docs

- `solver.h`: the class header comment has a section ("Lower-level
  presolve") describing C1–C3, the regime rule, and the options.
- Runtime report: the "Lower level" part of the Bilevel Presolve block
  (`ll_presolve.cpp`): fixings, dead/forced rows, releases, λ pins, Δk pairs
  removed, wall time. One quiet line ("no reductions") when every count is
  zero, the full block when something fired.

## 6. Tests (acceptance)

1. Unit: duality-fixing sign convention (both senses, both bound sides,
   `d_j = 0` must NOT fix — the optimism catch); the joint rule's cases
   (chains, values given by rows, ties, equations, a side that needs two
   rows, large right-hand sides, rounded quotients, the work limit).
2. Synthetic ctests (tiny instance + strict known optimum in
   `beers/check/reference_optima.txt`): `synth_dualfix`,
   `synth_deadrow`, `synth_elastic`
   (elastic row whose λ pins positive → row must flip to equality and the
   optimum must be preserved).
3. Full existing `beers_` ctest suite green, gates on AND off.
4. Trigger checks (vendored instances): `general20-*` must report dead rows
   / releases / λ pins consistent with the sweep CSV; optimum identical to
   gate-off run on every vendored instance.
5. External xu check (manual, instances in
   `bilevel-solvers/instances/benchmark-sets/benchmark-mixed-integer/`):
   duality fixings ≈ sweep counts (~477 on xuLarge1000-2), optimum matches
   gate-off baseline.

## 7. Non-goals (documented decisions)

- Parallel row/col crush: measured ≈0 relevance on our families (on an
  earlier prototype: ~8% of instances, 0 on mixed-integer); revisit only with
  new instance sets.
- Regime-2 certificates and the two-tier follower-data guard: sweep measured
  zero incremental coverage; do not build until an instance family demands it.
- Structural `InstanceData` shrinking + bilevel postsolve: only worth it if
  bound-pinning is ever shown to leave measurable performance on the table.

## 8. Backlog

Not built or measured.

- **Strong-duality template of the reduced follower.** With `y_J = u_J(x)`
  the follower's strong-duality condition can be written over K alone. The
  template keeps a link for the multiplier of every tight row instead. On
  `cap6000-0.900000` the template has 156 links and is not protected; on the
  instance with J moved to the leader it has 2 links, is protected, adds two
  corner rows, and the `lp-lp` bound after 60 s is -583434 instead of -596384
  (incumbent -581074).

---

# Rationale of the rules, kept beside the code

## Component overview as run by the solver

Before the KKT reformulation is built, a follower-only presolve (LLPresolve,
beers/core/ll_presolve.h) reduces the bilevel instance:

- C1.a joint duality fixing: a set of follower variables whose objective
  strictly prefers one direction sits at its best values at EVERY follower
  optimum, for every leader decision, when these values satisfy every row
  side they can push towards violation. A value that is a bound pins the
  variable (lb = ub) and skips both of its bound pairs; a value that a row
  gives makes that row an equation. Zero-coefficient variables are never
  fixed (optimistic tie: the leader may prefer a non-bound optimum).
- C1.b fixpoint interval FBBT over the LL rows (scratch boxes only): dead
  rows (never binding -> lambda := 0, row pair skipped), forced rows (always
  binding -> sense flipped to '=', free dual, no pair), and bound releases (a
  follower bound that can never be active -> its mu := 0, bound pair skipped;
  the bound itself is NOT moved).
- C1.c elastic chain: interval FBBT on the KKT stationarity system with the
  C1.b releases applied; a lambda pinned to a positive value means its row
  binds at every KKT point (sense flipped to '='), a lambda pinned at 0 is
  treated like a dead row.
- C1.f block bases: a follower block with one optimal dual
  vector for every leader point loses its pairs.
- C3 lambda-ub FBBT: runs in Presolver (section 4).

Options: bilevel_presolve_lower_level (master, default on; "off" disables),
sub-options bilevel_ll_duality_fixing / bilevel_ll_dead_rows / bilevel_ll_elastic_chain.
The counts appear in the "Lower level" part of the Bilevel Presolve report.

## MAX-convention code witnesses

The follower objective `data.dl` is stored in MAXIMIZE convention. Two
independent witnesses in the code base:

- InstanceLoader::cl_dl() stores dl = -1 * ll_obj_sense * coeff with
  ll_obj_sense == 1 meaning the aux file MINIMIZES -- i.e. an aux-min
  objective arrives NEGATED; and
- ModelBuilder::lower_level() sets the LL model to hgs_maximize().

## C3 rationale

The C3 FBBT is seeded from the model's CURRENT dual column bounds (so it
sees the C1 zeroings and the equality rows' free lambdas). The derived
bounds are master-valid facts: any KKT point's dual block satisfies
stationarity + the dual sign constraints, and the derived bounds are interval
consequences of exactly those -- committing an implied bound never changes
the feasible set, but it feeds the McCormick / OBBT / SD / Balas machinery.

## The fixed-side mu stays free-ranged (fast0507/vpphard)

By construction the fixed-side mu's pair is never registered, so it is not
a complementarity member, and Presolver's member-ub commit (C3) never
touches it; nor does the free-dual pass, whose list holds row duals only
(that mu is a bound dual with lb = 0).  The invariant -- that mu must stay
free-ranged -- is why, and the failure below shows what breaks it.

Do NOT clamp the FIXED-side bound dual of a duality-fixed variable. C1.a
pins y_j at one bound and apply_dual_side deliberately leaves that side's mu
free-ranged [0, inf): stationarity row (*) becomes
mu_fixed = d_j - sum_i D_ij lambda_i, and that mu is the ONLY term left to
absorb the follower reduced cost (the opposite-side mu is zeroed). When
every LL row incident to y_j is dead (lambda_i := 0) the stationarity FBBT
pins mu_fixed to exactly d_j and a C3 commit would be mu_fixed <= d_j. The commit
is *redundant* (stationarity + the committed lambda := 0 already force
mu_fixed = d_j, so no branching lever is lost by skipping it), but NOT
inert: turning that free dual into a finite-ub column flips it from "kept
free" to "clamped" in the downstream complementarity presolve / node
strong-duality handling, which then reports feasible nodes as Infeasible
(measured on fast0507_0_100 / vpphard_50_50 when C3 ran in the front end
and committed it -- the interaction of C1.a duality fixing and C1.b dead
rows, surfaced through C3). Skipping the fixed side
keeps every sound reduction (dead-row lambda := 0, opposite-side mu := 0,
and all non-fixed-side C3 bounds still commit) while honoring
apply_dual_side's free-mu invariant.

## Tolerances

The constants are in `ll_presolve.h`.

- kObjEps is 1e-7 (not 1e-9) so a file-level rounding artifact of an
  intended zero cannot silently violate the optimism catch.
- kCertEps = 1e-6 also matches the certificate-ceiling prototype
  (scripts/ll_presolve_sweep_prototype.py, EPS = 1e-6); kImprEps is
  prototype parity.
- kDivEps guards the divisions of the interval arithmetic.

## C1.b fixpoint necessity + regime-1 proof

The code: `LLPresolve::fbbt_rows_and_bounds()` in `beers/core/ll_presolve.cpp`.

The model's follower bounds are never tightened because a derived y-bound
would change follower data consumed by greedy / fathoming / PADM -- the
scratch bounds serve purely as certificates.

The fixpoint is essential: single-round interval arithmetic provably misses
the general* reductions (dense-row activities become finite only after y-ubs
propagate in).

Regime-1 soundness of using OTHER LL rows in a certificate: a dead/forced/
release fact must hold at every FOLLOWER-FEASIBLE point, and
follower-feasible points satisfy all LL rows simultaneously. Using
C1.a-pinned boxes is sound compositionally: the deductions then hold on the
pinned model, which is the model actually solved (and the pinning itself
preserved the follower optimal set).

## C1.c flip-verification argument

The code: `LLPresolve::elastic_chain()` in `beers/core/ll_presolve.cpp`.

The C1.b results (released mu := 0, dead lambda := 0, fixed vars'
opposite-side mu := 0) all become COMMITTED model facts in apply_dual_side,
so they are valid FBBT inputs regardless of what else changes. A positive
pin flips the row to '=': the flipped model's feasible set only keeps points
every KKT point satisfies anyway.

FLIP VERIFICATION (soundness subtlety beyond the spec's letter): a pin
derived WITH lambda_r's own sign constraint might not survive the flip,
because the flipped model's lambda_r is FREE -- a "flipped-KKT" point could
then carry lambda_r < 0, which does NOT certify follower optimality over the
ORIGINAL (larger) '<=' feasible set. So flip candidates are re-verified with
ALL candidates' lambdas relaxed to free; candidates whose pin does not
survive are dropped (monotone shrink, terminates). The 0-pins and any pin
VALUES reported are taken from the FINAL verification run for the same
reason. (Forced rows from C1.b need no such check: there the '<=' and '='
feasible sets coincide, so any dual sign is certified.)
## Complementarity bound tightening: motivating instances

The code: `Presolver::complementarityBoundTighten`
(`beers/presolve/PresolveComplTighten.cpp`).

Certificate freshness: the rule reads a freshly computed hard-bound
certificate, never HiGHS's soft implied bound `implColLower`, which is a
reasoning bound and not a committed global lower bound on `λ`. With the
trigger `implColLower[λ_i] > ε`, hard-fixing the complementary primal side
turns every instance where it fires from `Optimal` into a spurious
`Infeasible`: the whole bmilplib family, with about 145 column pairs acted
on in `bmilplib_410_8` alone.

The chained fixpoint propagation (every fixing shrinks a hard bound, which
strengthens the residual bounds of the remaining pairs) is what an SOS-aware
presolve does when it "eliminates redundant SOS constraints" wholesale, and
releasing a resolved pair is the complementarity analogue of eliminating a
redundant SOS1 constraint.

The scratch fixpoint (component C2), motivation: one-level residuals
over hard bounds miss every fact that needs two hops of propagation through a
*member* column, because member implied bounds are never recorded (the guard
in changeImplColLower/Upper) and member hard bounds only move when a pair rule
commits.  The general* KKT models are the motivating class: the 'inter' rows
imply finite y-upper bounds, and only with those do the dense follower rows
become provably non-binding / the y-lower bounds provably positive.
Soundness argument: scratch bounds are derived from the row system + hard
bounds by interval arithmetic only, hence valid inequalities for every
feasible point of the relaxation (a fortiori of the complementarity problem);
the deductions COMMITTED are exactly the pre-existing ones.

---

# Component C5 — vacuous-dual redundancy release (bilevel_presolve_compl_redundancy)

Option `bilevel_presolve_compl_redundancy` (default **ON**; `off` disables
it).  On models with published capacity links the capacity-cut guard
switches it off ([sd_capacity_bound.md](sd_capacity_bound.md), "The pair
features next to the capacity cut").  It is a soundness-critical release
rule.  Implemented in
`Presolver::complRedundancyRelease`, called at the end of every
`complementarityBoundTighten` fixpoint, before the release sweep; every fix
is committed via `changeColUpper(lambda, 0)` so
`releaseResolvedComplementarityPairs` drops the pair through the standard
path.

## Motivation (measured)

On `sorrell3_0_100` CPLEX's presolve removes ALL 170,186 complementarity
conditions; waves 1+2 (512 duality fixings + 42,990 dead rows) match our C1,
but the remaining 126,684 SOS fall to an aggregator cascade (209,732
substitutions through the stationarity equalities) that the solver without
C5 has no analogue of: its root LP then grinds 66k simplex iterations (54.6s).  Structural
cause, verified on the model dump: C1.a fixes ALL follower variables, so
every surviving lambda is a zero-cost column whose entries sit only in (i)
stationarity rows of FIXED variables, each carrying a free-ub cost-0
column-singleton mu that absorbs any lambda value, and (ii) the static
strong-duality block of the measured code (lin_sd + OE rows; the `-R` flag,
the default there, which the command line rejects; its present form is the
default root SD block, `bilevel_sd_root_block`), where the move lambda -> 0, z -> z - t*lambda is
feasibility-preserving.  The complementarity conditions constrain nothing;
only member protection keeps the dual block alive.

## The rule

Release pair (s, lambda) — column- or row-based — by fixing lambda := 0 when
lambda is continuous, cost-0, lb in [-eps, 0], the dual (`second`) side of
EXACTLY one pair and no pair's primal side, and a per-row certificate shows
the map

    lambda -> 0,   z -> z - t*lambda   (one optional helper column z),
    w -> (rhs - rest)/a_w              (one absorber per equality row)

turns EVERY feasible point of the current pair-constrained model into a
feasible point with identical values elsewhere.  Row classes over the union
of lambda's and z's rows:

1. **Absorbed equality row**: contains a cost-0 continuous non-member column
   singleton w whose forced value `(rhs - rest)/a_w` is interval-contained
   in w's bounds over the hard boxes of all other columns, with the standard
   scale-aware margin (`complCertMargin/|a_w|`).  Activity is invariant, so
   the row is member-safe.  Rows containing any free column other than w
   fail automatically (infinite residual).
2. **Twin-exempt inequality**: another one-sided row K of lambda's column
   has, in <=-normalized form, exactly identical coefficients everywhere
   except lambda and `rhs_K <= rhs_E`.  At the mapped point lambda = 0, so
   act(E) = act(K) <= rhs_K <= rhs_E.  K stays enforced in class 3
   (exemption cannot chain through an unenforced row); coefficient equality
   is exact fp equality (the rows come from the same generator), no
   tolerance.
3. **Direction inequality** (<=-normalized, coefficients a'_lam, a'_z): the
   per-unit activity change -a'_lam - t*a'_z must be <= 0; all such
   conditions are one-sided linear constraints on t and the release fires
   iff their intersection with t >= 0 is nonempty.  Rows whose activity
   changes must not be complementarity member rows (their residual feeds
   another pair).

## Soundness argument

The mapped point P' preserves the objective (all moved columns are cost-0),
satisfies every remaining pair (no other pair's member moves) and pair p
itself (lambda = 0 zeroes the product).  Because P' is primal feasible, dual
feasible (stationarity rows are absorbed exactly) and fully complementary,
it is a genuine KKT point: strong duality holds at P', so every SD-derived
downstream certificate (lin_sd row, OE rows, z-free sd-template cuts,
compl-probe deductions) remains valid at P'.  Hence fixing lambda's ub to 0
preserves the optimal value and at least one optimal solution, and no
downstream all-KKT-point certificate is endangered.

Why the blanket dual-reduction ban (`hasComplementarity()`) does not apply:
the generic dominated-column rule is blind to the pairs; this rule demands
lambda be the dual side of exactly one pair, moves only non-member columns,
and its mapped point satisfies every pair by construction.

Numerics: interval claims (absorbers) carry the standard scale-aware margin.
The t-direction conditions are exact coefficient arithmetic evaluated in
plain floating point; a binding condition can be off by sub-ulp rounding —
orders of magnitude below primal_feastol — the same class of honest,
documented gap as the C2 scratch floor (docs/propagation_hardening.md).

Work caps: lambda/helper column length <= 32 nonzeros, absorbed/twin/scanned
row length <= 64, <= 4 helper candidates per lambda.  Anything larger is
skipped, never half-checked.

## Rules considered and rejected

- **Always-binding release (candidate a)**: `row provably binding at every
  feasible point => pin row active` already exists (`row-pin-active` in the
  tighten fixpoint); no stronger sound version was found — an implied-bounds
  variant is a near-equality claim against the row's own limit, exactly the
  case propagation_hardening.md documents as unhardenable.
- **Stronger never-binding via multi-round scratch bounds without margin**:
  rejected; violations within the tolerance, chained over several rows, have
  no defensible per-round bound (for the same reason the C2 scratch floor
  carries its rounding error only and is confined).
- **Naive singleton-lambda (candidate c, literal)**: "lambda appears only in
  its own stationarity column" is NOT sufficient on its own — the
  stationarity row is an equality and fixing lambda := 0 shifts it onto the
  other duals; sound only when the row can provably absorb the shift, which
  is exactly the absorber certificate above (class 1).
- **Linear-direction-only rule (no twin exemption)**: fails on rows kept
  redundant by a tighter sibling (sorrell3's UL-UL OE1 vs compl-OE facets);
  the twin rule captures those without any interval arithmetic.
- **Wrapper-level "all follower vars fixed => skip all pair registration"**:
  strictly weaker (fires only in the all-fixed case), bypasses the
  in-presolve release path the task requires, and the Presolver rule
  subsumes it; not built.

## Measured results (option off and on)

- `sorrell3_0_100`: gate OFF 56.9s (root LP ~54s, 66k iters); gate ON all
  126,684 row pairs released in presolve, presolved MIP 43,636 rows x 512
  cols (exactly CPLEX's reduced model), root LP 0.09s, total 2.17s,
  objective -256 (matches).  CPLEX (sos1_kkt): 9.4s.
- `neos-873061_50_50`: all 46,568 row pairs released (its LL presolve also
  fixes all follower vars), objective 258644.419889 (matches), 21.97s vs
  23.93s baseline, root LP 21.2s -> 19.5s — the residual cost is the
  base-LP engine gap, not the pairs.
- 12-instance sweep (2AP05-1, weish10.dat-100, rndgraph-80_3-3-3_002,
  interdiction35-6, K5030W09.KNP, fast0507_0_100, vpphard_50_50,
  bmilplib_310_10, general20-20-20-20-20-10, xuLarge500-1,
  OR10x250-0.75_4.dat-100, tree-80_2-2-2_002): all statuses/objectives match
  the baselines run at the default settings with a 300 s time limit.
  Where duals are genuinely needed the rule stays quiet: bound-dual pairs
  make the stationarity mus members, so no absorber exists and no release
  fires.

### C5 validation coverage

The 12-instance cross-family sweep exercises mostly the DECLINE path (the
rule fires 0 times on 10 of 12).  The firing-path evidence, all
objective-exact against the default settings at a 300 s time limit: sorrell3_0_100 (126,684 releases),
sorrell3_50_50 (63,265), neos-873061_0_100 (87,420), neos-873061_50_50
(46,568), neos8_50_50 (10,342), neos-933966_50_50 (3,059; TL with identical
incumbent 12320).

---

# Component C6 — up-front complementarity infeasibility prescan (bilevel_presolve_compl_prescan)

Default **ON**; with `bilevel_presolve_compl_prescan=off` presolve runs as it does when the
prescan does not fire (Soundness, item 5).
Implemented in `Presolver::complInfeasiblePrescan`, called from
`Presolver::presolve` immediately **before** `initialRowAndColPresolve`.

## Motivation (measured)

Four curated instances are lost to CPLEX without ever entering the search
tree (`Nodes 0`): the verdict is `Infeasible` and it is decided in presolve.
On `square47_50_50` CPLEX spends 0.77s and reports *"Inconsistency between
regular and SOS constraints"* — a fast **abort**, not a fast presolve.  We
reach the *same* verdict, but only after the full scan (21.3s presolve in
`rootdefault-300`).

The reason is placement, not capability.  Without the prescan the verdict
comes from the row infeasibility check inside `rowPresolve`
(`PresolveRowColReductions.cpp`), reached only after `complementarityBoundTighten` has committed `lambda := 0` on a pair
whose primal residual is provably positive, and after that commit has
propagated into some row's activity bounds.  `complementarityBoundTighten`
runs inside `fastPresolveLoop`, i.e. **after** `initialRowAndColPresolve` —
the single most expensive pass on a dense KKT model (measured: 10.95s of
square47's 18.73s).  On `square41_50_50` the verdict lands after 58,430 row
and 104,573 column deletions.

## The rule

For every column pair `(s, lambda)` with reference bound `bv` and side
`at_upper`, compute one-hop fresh implied bounds (`complFreshImpliedBounds`
with an INVALID scratch, i.e. the scale-margined one-hop certificate
without the C2 scratch rounds) and test the **conjunction**

    residual(s) >= r_lb > eps    AND    lambda >= lb_l > eps

where `residual(s) = at_upper ? bv - value(s) : value(s) - bv`.  Row pairs
use the row's tracked activity bounds (`getSumUpper`/`getSumLower` with
`complCertMargin`) as the residual certificate — the same `nonbinding`
certificate the tighten fixpoint uses.  Either conjunction firing returns
`Result::kPrimalInfeasible`.

Cheap side first: `lambda`'s implied lower bound is scanned before the
primal side, so the (much more common) pairs with a vacuous dual bound cost
one column scan instead of two.

## Soundness

1. `complFreshImpliedBounds` derives its bounds from the current hard column
   boxes by one-hop row residual arithmetic carrying the standard
   scale-aware outward margin (`complCertMargin`).  They are therefore valid
   at every feasible point of the linear relaxation, a fortiori at every
   feasible point of the complementarity problem.
2. Complementarity states `residual(s) * lambda == 0` with both factors
   `>= 0`.  If both are provably `> eps` at every feasible point, the
   product is `> 0` there, so no feasible point exists.
3. **Both halves are already-trusted certificates.**  `r_lb > eps` is
   exactly the `col-slack-pos` rule's certificate (which *commits*
   `ub(lambda) := 0` on it) and `lb_l > eps` is exactly the `col-dual-pos`
   rule's (which *commits* a pin of `s` at `bv`).  The prescan only tests
   their conjunction — a strictly weaker action than either commit.  The
   same conjunction is already an in-tree infeasibility proof at
   `releaseResolvedComplementarityPairs` (`if (sPos && lamPos) return
   Result::kPrimalInfeasible;`), there read off committed hard bounds; the
   prescan reads valid implied bounds instead, which is equally sound.
4. The multi-round chained C2 scratch bounds — which carry their rounding
   error but no margin of the size of the tolerance, a documented open gap —
   are **deliberately excluded**: the prescan passes an invalid
   `ComplScratchBounds`.
5. **Read-only by construction.**  No `changeCol*`, no `changeRow*`, no
   postsolve record, no deletion; the only mutable state it touches is a
   function-local `rowScaleCache`.  A run in which the prescan does not fire
   is therefore bit-identical to a run without it, which is what makes
   `bilevel_presolve_compl_prescan=off` an exact A/B and confines the entire risk surface
   to the instances on which it fires.

## Placement note (why not earlier still)

The prescan needs `impliedRowBounds`, which `okSetInput` builds; it cannot
move ahead of `okSetInput` without re-implementing the residual bookkeeping
and the margin outside `Presolver`.  On square47 `okSetInput` is ~2.7s of the
remaining presolve time — a further, separate opportunity, deliberately not
taken here because it would duplicate the certificate machinery.
