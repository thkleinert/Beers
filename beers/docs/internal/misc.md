# Misc

The reasons and measurements behind code comments that cite this file, grouped
by layer. Each section describes the present code; the code keeps the
contract, this file keeps the why.

## Data layer

### DefaultException must derive from std::exception

`DefaultException` (`beers/data/default_exception.hpp`) derives from
`std::exception`, so every defensive `catch (const std::exception&)` that
guards a bilevel call also catches it. Without the base class those guards are
dead code: a PADM node heuristic whose sub-solve throws then escapes through
the MIP callback and aborts the whole solve (seen on neos-3754480-nidda_0_100)
although `padm_run_node` wraps the call in such a catch. A handler for the
concrete type still matches first, so the base class only adds matches.

### InstanceData in-class initialisers

`InstanceData` (`beers/data/instance_data.h`) has no constructor, and the
loader fills an instance in place, several counters by accumulation
(`+= 1`, for example the integer and binary counts in
`InstanceLoader::vars`). Every size scalar therefore carries an in-class
initialiser; without one a counter starts from indeterminate bytes and its
value varies between runs of the same binary.

### Integral-vertex claim and weighted budgets

`report_structure()` prints "leader optimum is at an integral vertex" only
when, besides the zero-sum certificate, the leader's own budget polytope (box
and a unit-coefficient cardinality row, as the gated-network detector
requires) is integral. The zero-sum check says nothing about the budget row's
shape: a weighted, knapsack-style budget (inter-kp, assignment interdiction,
multidimensional-knapsack interdiction) satisfies zero-sum but has a
fractional LP-relaxed leader optimum, and an LP-LP solve of those families
gives a fractional linking value at the proven optimum.

### Implied-binary concavity derivation

Implied-binary is the mirror of implied-integer detection: there integrality
is shown redundant and relaxed; here a continuous leader is shown integral at
optimum, so integrality could be added. If the upper-level rows hold no
follower variables (B empty), the leader enters the follower only through the
right-hand side (C present), the follower objective has no leader term, and
the leader's objective on the follower (du) is a positive multiple of the
follower objective (dl), so the leader minimizes the follower's value, then
the follower's optimal value phi(x) is concave in x and the leader minimizes
it: the optimum sits at a vertex of the leader polytope, an integral vertex
when that polytope (box and cardinality row) is integral. A continuous
(`-r lp-lp`) leader is then binary at optimum, and the instance is a binary
interdiction.

### Loader: never remove empty rows in the index-conversion map

`InstanceLoader::get_constraint_index_conversion_map` only reads
`mps_model_` and skips empty rows; it does not delete them. Deleting a row
shifts the index of every later row down by one, which desyncs the function's
own later `num_nz` lookups and leaves `mps_model_`'s row layout misaligned
with the original-index keys of `orig_constraint_idx_to_ordered_constraint_idx_`
that `constraints()` and every later consumer read; both show up downstream as
out-of-range intervals and duplicate column indices when the rows are added.
Skipping is sufficient because `constraints()` checks `num_nz == 0` itself and
skips such rows, so they never reach the sparse A, B, C, D matrices or the
model builder.

### Loader: two-pass ordered-index assignment

The same function assigns the ordered indices in two passes over the original
range. Upper-level rows appear both before and after a given lower-level row,
so the final upper-level count is known only after a full scan; pass 1 counts,
pass 2 assigns. Lower-level ordered indices start after all valid upper-level
rows. Starting them from the count before the empty rows are dropped leaves a
gap of that many positions, shifts every lower-level index (and the dual
indices computed from it) too high, and eventually collides with the
lambda-lb dual block.

## Reformulation

### Bound-aware pair encoding

Variable-bound complementarities are bound-aware pairs on the follower
column itself: the residual is measured from the column's own model bound, and
no slack column or defining row exists. On supportcase19_0_100 this encoding
has 714,549 fewer columns and 714,549 fewer rows than an encoding with one
slack column and one defining row per bound pair.

## Presolve

### Dual-redundancy guard: implied bounds on members

`Presolver::isLowerImpliedForDual` / `isUpperImpliedForDual` exclude a
complementarity member explicitly and accept only an infinite hard bound for
it. The exclusion is equivalent to the plain predicates as the code stands:
`changeImplColLower` / `changeImplColUpper` record nothing for a member, so
its `implColLower` / `implColUpper` stay infinite and `isLowerImplied` /
`isUpperImplied` reduce to the infinite-hard-bound test. That equivalence
follows from the recording block, not from anything
`modifyImpliedRowDualBound` does; a change that lets a member carry an implied
bound would make the plain predicates license an unsound dual reduction. The
exclusion is the soundness statement, and the recording block is why it costs
nothing.

### Substituted row side: exposure path and measurement

In `Presolver::checkUpdateColImpliedBounds` the substitution of the opposite
row side is gated by `dualReductionsBanned()`. It is the larger of the two
implied-equation sites: the substituted side flows into
`updateColImpliedBounds` -> `changeImplColUpper` / `changeImplColLower` ->
`implColUpper` / `implColLower`, and `prepareProbing` promotes those to hard
column bounds without a complementarity guard (`changeImplCol*` skips only
member columns, so every other column is exposed). Without the gate, on
co-100_0_100 about 2.5M implied column tightenings come from a substituted row
side, 771 of them promoted to hard bounds.

### Implied-equation conversion: sibling sites and measurement

`rowPresolve`'s conversion of an implied equation is gated by
`dualReductionsBanned()`, like the other dual reductions Presolver.h documents
as unsound under complementarity ("dual-implied bound tightening"):
`dominatedColumns` / `detectDominatedCol`, `dualFixing`,
`singletonColStuffing`, `removeDependentFreeCols` and the non-equation
free-column substitution in `aggregator`. Without the gate, on co-100_0_100
the conversion fires 787 times, 783 of them on rows whose dual is free
(ub = inf), and presolve keeps 1128 of 2011 complementarity pairs; with it,
1808.

### Row-pair release and the remap

`Presolver::dropResolvedComplementarityPairs` decides why a row pair is
released (dual pinned at zero, row pinned to an equality at the pair's side,
or row removed) at the moment of release, while the row's bounds are still
readable (`removeRow` leaves them intact). Only a removal that is neither of
the first two relaxes the model, and only that case is reported. Once presolve
has finished, the reason cannot be recovered: a row pinned to an equality has
residual identically zero, so the pair holds for any dual value, and with the
row gone that case looks like a relaxation. A check at that point
(`BranchAndBoundData::remapComplementarityPairs`, the row-or-dual-gone path)
would fire on sound reductions: 305 times on co-100_0_100, and on
weish10/weish11, where row 16 is pinned to [1,1] and then deleted. The remap
therefore only counts that path.

### removeRow deletion-verdict recording measurement

`Presolver::removeRow` records why a complementarity row is deleted
(`complRowDeletedResolved`) while the answer is knowable.
`dropResolvedComplementarityPairs` runs after a batch of reductions, when the
row's bounds no longer describe its state at deletion; on co-100_0_100,
re-deriving the verdict at release time reports 7 relaxing releases where no
row was deleted in that state.

### Complementarity-probing productivity budget

Complementarity probing in presolve (`Presolver::complementarityProbing`) is
linear in the pair count with a non-trivial cost per probe, since each probe
cascades through the LP rows. On instances whose structure yields nothing it
would grind through every pair for no commit (eilA101: 131664 probes,
0 commits, 35 s); the nonzero budget and the `unproductive()` guard do not fire
there, because each probe is cheap on its own. The fruitless-streak cap
(`kMaxFruitlessPairs`, 2000 pairs since the last commit) stops it. A
productive instance resets the streak on every commit and is never truncated,
small instances finish long before the cap, and truncating probing is always
sound: it only forgoes optional tightenings.

## Tree search

### rowBoundsLocallyModified: dual proofs and pinned rows

`LpRelaxation::rowBoundsLocallyModified` refuses a dual proof (the Farkas
certificate of an infeasible node LP, or the objective-bound proof) built from
row bounds that differ from the global domain's. Row-active pair branching
pins row bounds node-locally, and a proof from such bounds holds only inside
that subtree: used as a global conflict or cut it removes feasible regions,
which shows as a spurious global infeasibility on general20-20-10-20-20-4. The
baseline is the global domain's row bounds, not the model's: pair probing pins
rows globally (valid for every improving solution, cutoff-conditional like
reduced-cost fixing), and proofs under those pins hold for the rest of the
search. Comparing against the model would disable every dual proof after the
first global pin; on interdiction40-9 that costs the 60 s bound 49 -> 35
although the pins are applied at the root.

### propagate() scratch buffer

`VariableDomain::propagate()` takes its scratch space for deduced bound
changes from a per-domain buffer (`changedboundbuf_`, which only grows)
instead of allocating `new DomainChange[changedboundsize]` per call. A
per-call array is a malloc plus a default construction of every element
(`DomainChange` has a user-provided default constructor): with 2 * nnz
entries that is about 150 kB of initialisation per call on interKP-400, where
`propagate()` runs about 1.2M times per solve (about 65 times per node),
about 180 GB of writes for values that are all overwritten before use. The
buffer is per domain, not static: `propagate()` is not re-entrant on one
domain, and the parallel root probe's workers propagate on private copies.
