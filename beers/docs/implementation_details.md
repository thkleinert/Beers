# Implementation details

## Two kinds of complementarity pair

Lower-level KKT complementarity comes in two forms, handled differently:

- **Column pairs** `(col, λ)` — `HighsLp::bilevel_.pairs`. Used for
  **variable-bound** complementarities `y_j ⊥ λ_lb_j` (and upper bounds). The
  primal side is a *column*: the lower-level variable itself, whose residual is
  its distance from the bound captured at registration
  (`ComplementarityPair::at_upper` / `bound_val`); no slack column is
  built. Branching fixes a **column** to a bound: child A pins the primal
  column at that bound, child B sets `λ→0`.
  A variable bound is a *bound*, not a matrix row, so this is the natural and
  cheapest handling — column-pair branching remains essential (on bmilplib, 460
  of 644 pairs are column pairs).

- **Row pairs** `(row, λ)` — `HighsLp::bilevel_.row_pairs`. Used for
  **constraint** complementarities `λ_i ⊥ (b_i − C_i x − D_i y)`, with no slack
  column. The primal side is a *row*; branching fixes a **row** bound
  (see below).

The complementarity feasibility test compares magnitudes per part —
`min(|part_a|, |part_b|) > feastol` means violated — not the product
`part_a·part_b`, which is scale-sensitive (a tiny residual times a large dual, or
LP-tolerance sign noise, would otherwise trip it). Branch selection scores by the
product (max-product rule, default); pseudocost scoring exists for column pairs
only.

### Complementarity tolerance

There is no dedicated complementarity tolerance: `feastol` above is
`mip_feasibility_tolerance`, the same value that gates column bounds, row
activities and integrality (and that sets the node LPs' primal feasibility
tolerance, `LpRelaxation.cpp`).  This is deliberate.  Each part
of a pair is a bound or row residual — `|λ|` is λ's distance to its bound 0,
`|r|` the primal column's distance to its reference bound or the row's distance
to its rhs — so `min(|r|, |λ|) <= feastol` is exactly the row/bound feasibility
test of the disjunction `r = 0 ∨ λ = 0`, in the same units as every other
constraint.  A separate knob would only matter for loosening complementarity
while keeping rows strict, which no instance has needed.

The tolerance is absolute, as for every other row and bound test: there is no
scale-aware `tau_eff`. The dual of a follower row is weighed first. It enters
the stationarity rows with the coefficients of its row, so it counts as zero
when its product with the largest of them on a follower variable
(`ComplementarityRowPair::dual_weight`, at least 1, set at registration) is
within the tolerance; a dual taken for zero then moves no stationarity row by
more than the tolerance. The weight belongs to the original column, and
`PostsolveStack::columnScale` converts it to the presolved one. Weighed are the
decisions that are final: the registration of the pair, the rules of presolve
that fix the dual or drop its pair or its row (`Presolver::dualZeroTolerance`),
the hand-over to the presolved model (`remapComplementarityPairs`) and the
verdict in the original space (`complPairViolation`). A rule that only skips
work for a small dual, and the tree, use the plain tolerance: a point the tree
accepts for a small dual is rejected in the original space and its pair
branched on. Where the LP itself cannot tell the dual from zero, that ends with
status Unknown, not with a wrong answer. In the original space a dual within
the plain tolerance also counts as zero where dual times slack, the pair's
share of the follower's optimality gap, is within the tolerance: next to
coefficients of 1e10 the activity of a tight row is rounded by more than 1e-6.
A negative dual violates its bound when its weighed value is below minus the
tolerance (`solutionFeasible`). The duals of follower equations belong to no
pair and are not weighed.

In the ORIGINAL space the residual part is judged in
the rounded form of the stock bound test, `!(v < b - tol) && !(v > b + tol)`
(`complResidualWithinTol` / `complPairViolation` in `beers/bnb/ComplementarityPairCheck.h`),
not as `fabs(b - v) <= tol`: where `ulp(b) > tol` (`|b| ~ 1e10`), `b - tol`
rounds to `b - 1 ulp`, so the residual form would reject a 1-ulp miss that
the row-bound test on the same row accepts.  `solutionFeasible` (row and
column pairs), `verifyComplementarityInOriginalSpace` and
`originalSpaceViolatedPairs` all use that form, and all three read row
activities from `calculateRowValuesQuad`, so the incumbent gate and the final
check cannot disagree on a point.  The presolved-space measures
(`PairValuation::value`, the separation gates) keep the residual form:
they steer the search and never decide the reported status.

The one measure (up to the original-space rounding form above) is used at
every gate: incumbent acceptance
(`complementarityFeasible`, `BranchAndBound::solutionFeasible`), leaf test and
branch eligibility (`NodeSearch`, so a pair rejected at a leaf is always a
branching candidate), domain-level "pair resolved" tests (`col_upper[λ] <=
feastol`, primal side pinned within `feastol` of its reference bound), and the
final original-space check (`verifyComplementarityInOriginalSpace`, which
decides `kSolveError` for an accepted incumbent, or for a stored point under a
status that claims a solution; a limit stop that never accepted a point keeps
its status and its rejected candidate is withheld from the caller).  The
product `r·λ` is only a branching **score**; it never decides feasibility.  The separation gate (`hasViolatedComplementarityPair`)
is the one variant: it asks whether *both* signed parts exceed `feastol`, which
is a cut-trigger heuristic, not an acceptance test.

## Row-active complementarity branching

Constraint complementarities `λ_i ⊥ (b_i − C_i x − D_i y)` are modelled *without* a
slack column: the lower-level inequality row is kept as `C_i x + D_i y ≤ b_i` and
the pair is registered as a **row pair** `(row_i, λ_i)`
(`HighsLp::bilevel_.row_pairs`). Branching is:

- **primal-tight child** — force the row active by tightening its node-local
  bound to equality (`row_lower_[i] = row_upper_[i] = b_i`), a *row* bound change
  (`DomainChange::isRow`), propagated and backtracked like a column bound;
- **dual child** — fix `λ_i = 0` (a normal column bound change).

The row residual is computed from the column solution and the row-wise matrix
(`getSolution().row_value` is not reliably populated in the node-LP context).

## Correctness guards for row-active branching

Several HiGHS routines were written assuming complementarity branching is a
**column-bound fix** (`s_k = 0` or `λ_k = 0`). Row-active branching instead
tightens a *row* bound, which those routines cannot represent, so their derived
cuts/conflicts become invalid. The intersection-cut derivation therefore
models row restrictions itself, conflict analysis is guarded, and the
bound-exceeding conflict needs no guard. Each was checked empirically
(bmilplib_110_10/260_9/410_8/460_9, presolve off):

1. **Complementarity intersection cuts** — a Balas intersection-cut
   derivation that assumes every branch restriction on the path is a
   column-bound fix (validity/lifting argument of `intersection_cuts.md`,
   §3.1–3.3) does not model a row forced to equality. With row-active
   branches present such a cut is not valid on the optimum's subtree and
   removes it: on bmilplib_460_9 it gives a wrong, too-high bound (−176.743
   instead of −176.861733). `ComplementarityCuts::separateLpSolution`
   therefore derives the cut row-aware, including the ray-step signs of
   nonbasic rows. Cuts derived at interior nodes use node-local bounds and
   are never delivered as such; node complementarity cuts reach the tree
   only as their globally valid shifted-apex companions (HiGHS has no
   local-cut concept).

2. **Infeasibility conflict analysis** — both `VariableDomain::conflictAnalysis`
   overloads return early when `hasRowChangeOnStack()`. (Note the THIRD entry
   point, `conflictAnalyzeReconvergence`, has no such guard — only its
   pairs/row_pairs early return keeps row literals out, and relaxing that
   would index `increaseConflictScoreUp` with a row index.) Conflicts are resolved
   over column-bound branching literals; a row-active literal cannot be
   represented, so the conflict is invalid.
   The gate is a second guard: storing dual proofs built from node-locally
   pinned row bounds globally prunes the whole tree (every instance reports
   INFEASIBLE), and `LpRelaxation::rowBoundsLocallyModified` already prevents
   that; row literals in the conflict machinery are not what causes it.
   *The real blocker for row-pair conflict work is elsewhere.*
   `LpRelaxation::rowBoundsLocallyModified` refuses to **build**
   a dual proof at all once any complementarity row is node-locally pinned,
   and on row-pair models that is nearly always true — 97–99.999% of proof
   attempts refused (interdiction40-7 394/394; interdiction55-3 105907/105910;
   general20-20-10-20-20-2 394/395). So lifting *this* gate for row pairs
   yields **zero** clauses: there is no proof left to explain. Reworking
   `ConflictSet`'s column-indexed literals would build a road to a bridge that
   is out. Two follow-ups were measured and rejected: tightening the refusal
   to fire only when a pinned row carries nonzero Farkas weight (~100% of
   objective-bound refusals genuinely do, since a pinned row is binding by
   construction), and turning the refused proofs into node-local cuts
   (implemented and swept over 164 instances: geomean node ratio 1.0013 and
   1.0234, i.e. neutral — a subtree cut living 5–10 nodes cannot repay its LP
   row).

3. **Bound-exceeding conflict** (`NodeSearch::addBoundExceedingConflict`,
   which calls `DefaultNodeRelaxation::boundConflict`) — *no guard needed.*
   Its dual proof is built against the **global** domain
   (`computeDualProof(context.globaldom, …)`), so the resulting cut is
   globally valid regardless of node-local row tightenings.
   *Verified:* results stay correct without a guard here.

## Presolve of row pairs

Row-based complementarity pairs register absolute row indices, which presolve
would invalidate by renumbering/removing rows. Two pieces make presolve safe
(the row analogue of the existing column machinery):

- **Protection.** `Presolver` marks each complementarity row (`rowComplMember`,
  with its dual in `rowComplDual`) and its λ-column (`colComplMember`), and skips
  them in the rules that would remove/transform them while the pair is still
  live: singleton-row collapse in `rowPresolve`, free-column substitution (as
  pivot row), forcing rows, and substitution-opportunity seeding. Bound
  tightening is still allowed.
- **Redundant rows.** A complementarity row that provably cannot bind (implied
  max activity strictly below its `≤` bound, or min above its `≥` bound) has
  residual `> 0` everywhere, so `complementarityBoundTighten` fixes `λ_i = 0`.
  Once the dual is fixed, `rowPresolve` is allowed to remove the row as
  redundant and the remap drops the pair — the correct reduction. A row that is
  redundant but can still bind (max activity equal to the bound) is *not*
  removed: the dual stays free and the row is kept for branching.
- **Remap.** `BranchAndBoundData::remapComplementarityPairs` remaps row pairs
  from original to presolved indices (`getOrigRowsIndex` for the row,
  `getOrigColsIndex` for λ), keeping only pairs where both survive.

With this, the default (presolve-on) path is correct. On the bmilplib instances
presolve still removes no rows, because none of the complementarity rows are
provably non-binding (they can all bind) and the λ-containing stationarity rows
are protected; column reductions still apply. Recovering more row shrink would
require aggregating the protected rows/duals, which conflicts with keeping them
branchable — a trade-off inherent to the row-active approach.
