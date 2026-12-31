# SD capacity bound

This file covers one model class, the gated networks, and what the solver
builds on it: the exact strong-duality rows and their binarization
certificate, the capacity bound on the follower duals the rows multiply,
and the lazy cuts that apply that bound from the incumbent
(`SdCapBoundCuts`). The capacity bound holds only at a representative
follower dual, so most of the file is the soundness argument: the bound
composes with the other representative dual bounds, with HiGHS presolve and
the tree, with the pair features and with the parallel tree, under the
assumptions in [Proof status and assumptions](#proof-status-and-assumptions).
How the rows are built is in [solver_flow.md](solver_flow.md#16-kkt-model)
(1.6, item 5), the dual-bound oracle in
[lambda_bound_tightening.md](lambda_bound_tightening.md), the follower
presolve rules C1.a-C1.f in [ll_presolve_spec.md](ll_presolve_spec.md), and
the controls' verdicts in [solver_options.md](solver_options.md).

## Gated networks

`gated_network::detect` (`beers/core/gated_network_structure.h`) returns the
structure (`Consensus`) or refuses. The lower level holds node columns
`a_v` in `[0, 1]` with follower weight `w_v > 0` (MAX convention) and gate
columns `x_g` in `[0, u_g]`, `u_g >= 1`, without weight, tied by three row
shapes, all `<=` in the model the detector reads:

    edge rows    a_h - a_t - x_g <= 0     (arc t -> h; no leader entry)
    cap rows     a_v + y_v <= 1           (y_v a leader column in [0, 1])
    budget row   sum_g x_g (+ idle columns) <= LAM   (unit coefficients)

Every follower row that touches a node or gate column has one of these
shapes, every gate is in the budget row, and a column is never both node
and gate. Besides the columns of the edge rows, a positive-weight column in
`[0, 1]` whose every follower row is a cap row is a node too (its own
component, without gates). The weights need only be positive (above 1e-9),
not at least 1. The budget row's right-hand side must exceed `1 - 1e-9`,
and `Lambda`, the code's budget (`Consensus::budget`), is
`min(64, floor(LAM + 1e-9))`, so `Lambda >= 1`. `R(v)` is the set of nodes reachable from `v` along
arcs (including `v`), `W(R) = sum_{v in R} w_v`, and `outdeg(v)` counts the
arcs leaving `v`.

### Why the HPR bound is weak: the shield-point minorant

Every row only bounds `a` from above, so the high-point relaxation lets the
follower play an LL-suboptimal `a` (typically 0). Follower optimality gives
linear minorants of the follower value: the follower can shield a region
`R` whose entering arcs are covered by gates (a one-boundary-edge subtree
costs one gate at the head of its entering row; a whole component costs
none), which keeps `a_v = 1 - y(R)` on `R` feasible. Hence for disjoint
regions `R_i` with total gate cost `<= floor(LAM)`, at every
bilevel-feasible point

    sum_v w_v a_v  >=  sum_i W(R_i) (1 - sum_{v in R_i} y_v).

The shield point (`a = 1 - y(R_i)` on `R_i`, 0 elsewhere, gates as needed,
idle columns of the budget row at 0, every other follower column at its
value) is follower-feasible because `y_v <= 1` and no matched row mixes the
other columns with node or gate columns. The strategy-value cuts
(`bilevel_strategy_value_cuts`, off by default,
[solver_flow.md](solver_flow.md#18-strategy-value-root-cuts-bilevel_strategy_value_cuts-off-by-default-gated-network-instances))
are these minorants.

**Idle columns of the budget row.** `detect` accepts a budget-row column
that is neither node nor gate only if it is dominated by 0: lower bound 0,
follower weight `<= 0`, and no follower row besides the budget row. Setting
it to 0 then keeps every follower point feasible (lowering it only frees
budget) without lowering the follower objective, so the shield point is
feasible with every idle column at 0 and the minorant holds at every
follower optimum. Leader rows holding an idle column do not matter: the
minorant uses follower optimality only. Each condition is needed (the
refusal is conservative: a refused column can be harmless): an idle
column with a positive lower bound, a positive weight, or a further
follower row that forces it up can take budget units from the gates at a
follower optimum. The ctests `beers_synth_gatebud_attract`, `_forced` and
`_lb` are one counterexample each (the cuts then return 1, 1 and 3 against
the optima 0, 0 and 1); `beers_synth_gatebud_clean` is the positive
control. The same conditions carry step (iv) of the capacity bound
([below](#why-iv-needs-the-idle-column-conditions)).

### Cyclic-component enumeration instead of a per-round MIP

On a cyclic component the tree dynamic program yields only the whole
component. `build_cyclic_candidates` (`beers/core/strategy_cuts.cpp`)
enumerates instead every region whose entering cut fits the gate budget:
only small regions (`|R| <= 3`) and near-whole ones (at most 3 nodes
excluded) can, so the size-3 subsets and their complements, connected or
not, cover the whole set in `O(N^3)`. Each region is an independently valid
minorant, so the Kelley loop adds every violated one. The enumeration is
deterministic and dominates a per-round HiGHS MIP, whose cost is the fixed
overhead of each run.

## The exact strong-duality rows

`KktModel::enable_sd_exact_mode` (`beers/core/kkt_model.cpp`) is the one
builder. It needs two facts and does not care where they come from: every
linking leader column is binary, and every follower row dual that
multiplies one has a finite box. Each product `lambda_p x_j` (coupling
entry `c = C_pj`, dual box `[lo, hi]`, `range = hi - lo`) gets one column
and one McCormick row:

    c > 0:  u = (lambda_p - lo)(1 - x_j),  u in [0, range],  u - lambda_p + range x_j >= -lo
    c < 0:  w = (lambda_p - lo) x_j,       w in [0, range],  w - lambda_p - range x_j >= -hi

and the strong-duality row `sd_exact_row` is the base form
(`build_sd_base_form`: follower primal objective minus the dual objective
without the coupling terms, bound-dual terms included) plus the coupling
terms with each product replaced through its column. The builder commits
`hi` to the dual column first (tighten only), so the box the row is exact
on is the box the model enforces.

### Why the sd-exact gates are what they are

Binarity is a per-column answer (`sd_exact::linking_binarity`):

- **Declared** (`-r mip-lp` only, since `-r lp-lp` relaxes the model): an
  integer column with a box inside `[0, 1]`.
- **Implied** (either relaxation, for all linking columns or none):
  `leader_binarization_certified()`, the zero-sum certificate, and a gated
  network that is the whole lower level
  (`sd_exact::gated_network_covers_lower_level`). The certificate makes the
  leader polytope projected to the linking columns integral; the zero-sum
  certificate makes the leader's objective a positive multiple of the
  follower value, which is concave in the leader (the value of an LP is
  concave in its right-hand side); so the leader minimizes a concave
  function over an integral polytope and a binary optimum exists, provided
  the follower is feasible at every point of that polytope. A follower row
  outside the network with a leader entry breaks that proviso, hence the
  coverage condition: in `synth_sdcover_llrow` (three nodes, continuous
  `y`, leader row `sum y <= 2`, follower value `8 - 2 sum y`, follower row
  `sum y <= 1.5`) the optimum is 5 at `sum y = 1.5` and the best binary
  point gives 6 (ctests `beers_synth_sdcover_llrow_*`). The builder then
  declares binary the columns that are binary by argument only. Declared
  types in `data_` are never read: under `-r lp-lp` only `model_` is
  relaxed, so they say nothing about the relaxation solved.
- **Dual boxes**: the model's dual columns after the bilevel presolve,
  lowered by the oracle's sources (`sd_dual_box`, `LambdaBoundOracle`).
  The reachability bound `M_v = W(R(v))` is one source (`DualBoundProvider`);
  it needs the fingerprint and binary linking columns (`needs_binary_linking()`:
  its joint validity is proven for this class only), so the oracle hands it
  to this builder alone. It does not need coverage: its proof changes node
  columns only.

The zero-sum certificate belongs to implied binarity only: the rows are
exact at every binary leader point whatever the leader's objective is
((C1) below). The complementarity pairs stay registered next to the rows
([below](#the-rows-next-to-the-pairs)).

### Exact-SD-row validity

At a binary `x_j` and `lambda_p` in `[lo, hi]`, the two lower bounds of a
product column meet the product (`c > 0`: at `x_j = 0` the row gives
`u >= lambda_p - lo`, at `x_j = 1` the bound `u >= 0`), so its least
feasible value is the product exactly, for every dual-feasible
`lambda_p`, not only the optimal one. The replaced coupling term never
exceeds the true term, so the row implies `primal objective >= dual
objective`, which with weak duality is strong duality. For a cap row
(`c = +1`, `lo = 0`, `hi = M_v`) this is the column `u_v = h_v (1 - y_v)`
with the row `u_v - h_v + M_v y_v >= 0`; `M_v` is the oracle's bound, the
minimum of the reachability bound and the closed form. An `M_v` that no
certified source supplies would cut off bilevel-feasible points silently,
so the builder never builds a row on an uncertified box.

Two details are load-bearing:

- The node term of the base form carries the follower weight `w_v`, not 1;
  every tested gated network has unit weights, so a hard-coded 1 would pass
  the tests.
- The bound-dual terms (`+ sum lb_k mu_lb_k - sum ub_k mu_ub_k`) must be in
  the row; without them the LP meets stationarity through an untaxed slack
  (for example a node column's redundant explicit upper bound), and the
  floor certifies nothing (`beers/check/TestSdBound.cpp`).

### Binarization certificate: the guards and their counterexamples

`sd_exact::leader_binarization_certified` (`beers/core/sd_exact_row.cpp`,
called by `KktModel::leader_binarization_certified`) requires:

- every linking column is the cap-row partner of a node (otherwise the
  fingerprint says nothing about it);
- every linking column has the exact box `[0, 1]` (within 1e-9);
- every leader row touching a linking column holds linking columns only,
  with coefficients of magnitude exactly 1 and one sign, and an exactly
  integral right-hand side, and the supports of these rows form a laminar
  family (pairwise nested or disjoint);
- the leader's own budget row `sum y <= Phi` over exactly the linking
  columns (`gated_network::find_leader_budget_row`) exists, with integral
  `Phi <= n`.

A laminar family of unit rows with integral right-hand sides is totally
unimodular, so the projected leader polytope has integral vertices. Any
touching row counts, not only the budget row: a second `sum y <= 0.5` cuts
the box-and-cardinality polytope to fractional vertices, while nested
integer budgets (`sum y <= 1` with `sum y <= 2`) keep them integral.
Overlapping non-nested supports can still be TU (interval matrices);
laminar is the class certifiable cheaply, and refusing outside it is
conservative. A row that mixes in pure-leader or follower columns couples
`y` to coordinates whose vertex values need not be integral.

The coefficient and right-hand-side comparisons are exact: `data_.A` and
`data_.a` come from the MPS parse untouched, and an eps window would admit
rows perturbed by up to `nnz * eps` in aggregate, which past the MIP
feasibility tolerance lets a binding budget row lose one interdiction unit
under a reported Optimal. The box check keeps its eps, because an integer
column's bounds are rounded at the feasibility tolerance.

`Phi` is the leader's budget, not `Consensus::budget` (`Lambda`, the
follower's resource budget); on every tested instance `Lambda` is small
against the number of linking columns, so confusing them would pass the
tests.

Each guard has a counterexample (`beers/check/TestSdCertRefusal.cpp`;
variants of `synth_sdbrute_cont`, each breaking one leg, each a wrong
proven Optimal or a false Infeasible without its guard):
`synth_sdcert_ulrow` (a second leader row `Y1+Y2+Y3 <= 0.5`; optimum 2.5 at
`y = (0.5, 0, 0)`), `synth_sdcert_fracphi` (`Phi = 0.5`; optimum 2.5),
`synth_sdcert_lbbox` (a linking box `[0.4, 1]`: binarizing it makes the
bounds inconsistent and the run reports Infeasible), `synth_sdcert_mixrow`
(a leader row `W1 + Y1 <= 1` with a pure-leader column), and
`synth_sdcert_nonlam` (overlapping supports that happen to be TU: the
refusal is conservative, both arms reach the optimum 1).
`synth_sdbrute_twobud` (nested integer budgets) is the positive twin that
must keep the certificate firing.

## The capacity bound

### Why the static reachability bound is vacuous

The static McCormick row `u_v - h_v + M_v y_v >= 0` uses the bound that
needs no incumbent, the reachability bound `M_v = W(R(v))` (valid at some
optimal follower dual at every leader point, for all nodes at once:
[the seed proof](#the-reachability-bound-is-a-seed-that-survives-c1d-proven)).
It is a weight, not a count: `detect` accepts any positive weight. On the
symmetric graphs of the benchmark family `R(v)` is the whole connected
component, and that makes the block inert: concealing one unit of `h_v`
costs the leader `1/M_v` of budget, so the block is vacuous whenever
`sum_v 1/M_v <= Phi`. On `rndgraph-80_3-3-3_001` that sum is 2.000 against
`Phi = 3`, and the dual bound does not move from the static rows alone; the
capacity bound below takes the sum to 5.414.

The follower dual's flow structure gives the sharper bound

    h_v  <=  w_v + phi(x) max(outdeg(v) / Lambda, 1)

at some optimal follower dual, at every leader point (steps (i)-(iv) of
[the proof](#the-capacity-bound-step-i-is-a-downward-operator-steps-ii-iv-are-universal)).
In outline: at an optimal dual with `h_v > 0` the lower-bound dual of
`a_v` is 0, so `h_v <= w_v + out_v`, the sum of the duals of `v`'s leaving
arcs; each leaving arc's dual is at most `p + t_g` (budget dual plus the
gate's bound dual); and `Lambda p + sum_g t_g <= phi(x)` at optimality.
`w_v` is the follower weight of the node, which `detect` requires to be
positive, not at least 1; the unit-weight form `h_v <= 1 + ...` is the
special case `w_v = 1`.

### Why the capacity bound is applied lazily

Substituting an incumbent's follower value `Z` for `phi(x)` makes the bound
optimality-valid: it holds at every leader point with `phi(x) <= Z`, in
particular at every optimum. No incumbent exists when the model is built,
and `Z` keeps improving, so the separator re-derives the bound at every
improvement and emits a new, strictly stronger row. It never changes the
installed row, whose validity is tied to the `M_v` it was built with; the
cut pool ages and re-selects rows on its own. Building the bound into the
static rows from a hand-supplied `Z` loses to the lazy path and removes the
optimum when `Z` undershoots
([measured_negatives.md](measured_negatives.md#opt-in-paths-without-measured-value-third-set)).

### The lazy separator

**Publication.** `KktModel::publish_capbound_links`, called by the builder
after the rows exist, publishes one link per capacity row
(`BilevelAnnotations::sd_capbound`) when `bilevel_sd_capacity_bounds` is on
(default) and:

- the zero-sum certificate holds with a positive ratio, and the leader
  objective has no own (`cu`) terms, so the MIP objective is exactly
  `obj_ratio * phi` (an overstated `phi` only weakens the bound, an
  understated one removes the optimum);
- the gated network is the whole lower level (step (iv) needs it);
- the cap row carries exactly one product, complemented, with `lo = 0`.

A link holds the columns `u`, `h`, `y`, the installed `M_v` (`m_installed`,
the `hi` of the static row), `outdeg(v)` and `w_v`; the data holds `Lambda`,
`obj_ratio`, the model width it was published for (`published_num_col`)
and the first dual column (`orig_first_dual_col`, which the
[guard](#the-capacity-cut-guard) reads).

**Registration and remap.** `CutSeparation` registers `SdCapBoundCuts`
when the model has links. `BranchAndBoundData::remapCapBoundLinks` carries
them through the initial presolve and every restart presolve, keeping a
link only when its three columns are identity-mapped, and stamps the
mapping generation (`mapped_generation`, the restart count plus one).

**Separation** (`SdCapBoundCuts::separateLpSolution`), in code order:

1. Return in a sub-MIP (its model and its incumbent are local), and refuse
   when the model width differs from the width the links were published or
   remapped for ([below](#why-a-column-space-refusal-is-reported)).
2. Return without an incumbent.
3. `Z = (upper_bound + offset) / obj_ratio`, from the worker's own copy of
   the upper bound (a coherent read: `addIncumbent` pushes each new bound
   to every worker under the lock, while the shared field is written
   during separation), with the presolve offset added back. Return unless
   `0 <= Z < inf` and the leader objective is not below the global lower
   bound minus the feasibility tolerance.
4. Return unless `Z` improves on the last emission's by a relative 1e-9.
5. Per link: `cap = w_v + Z max(outdeg / Lambda, 1)`,
   `m = min(m_installed, cap)`; emit `u - h + m y >= 0` into the cut pool
   (global, no propagation, no clique extraction) when `m` is below both
   the smallest `m` already emitted for the link and `m_installed` by a
   relative 1e-9.

Taking the minimum with `m_installed` is sound because one optimal dual
meets the reachability bound, the capacity bound and the C1.d pins at once,
and in a block of C1.f the one dual that the model keeps does
([joint validity](#joint-validity-of-the-representative-dual-bounds)).

### Why a column-space refusal is reported

The links are raw column indices. A refusal on the width check disables the
separator for the whole solve, which would look exactly like "the feature
never helped". So `reportCapBoundRefusal` reports it once per process
under `BEERS_SD_CAPBOUND_DEBUG` ([What the run reports](#what-the-run-reports)). Comparing `model_` with
`orig_model_` would not work as the check: `Presolver::okSetInput` repoints
`model_` at the presolved model even for a no-op presolve
([presolve_raw_index_contract.md](presolve_raw_index_contract.md)).

### Cache keyed on mapping generation

`emitted_M_` (the smallest `m` per link) and `last_Z_` are reset when the
link count or the mapping generation changes: a restart drops a subset of
the links, so position `i` can denote another node while the count happens
to match. The damage would be bounded (`m` is recomputed from the current
link, so no wrong row is emitted), but useful rows would be suppressed.

## Joint validity of the representative dual bounds

Several follower dual bounds are only representative-valid: at every leader
point some optimal follower dual satisfies them. The code imposes several at
once: the column bound `min(M_v, closed form)` on `h_v` in the exact rows'
builder, `min(m_installed, cap)` in the capacity cut, and the C1.d zero pins
next to both. Two "some optimal dual satisfies ..." claims do not compose
into "some optimal dual satisfies both" for free, and these do meet: on the
gated networks C1.d's witness rows are the cap rows the capacity bound
tightens (all 22 pins on `rndgraph-25_3-3-3_001`). This section proves that
the combinations the code builds combine, which is why
`bilevel_sd_capacity_bounds` runs next to C1.d (`bilevel_ll_dominated_bounds`)
instead of standing it down.

### Setting

Fix a leader point `x` in the box (with the linking `y` binary in the
exact-SD class). The follower LP after the bilevel presolve, in MAX
convention, is

    P(x):  max dl'z  s.t.  D z <= b - C x  (rows r),  l <= z <= u.

Rows that the bilevel presolve flipped to `=` (C1.b forced rows, C1.c
positive pins) keep their original sense `<=` here: the flip certificates
say that this LP has the same optimal value and that its optimal duals
(with `lambda_r >= 0`) are optimal duals of the flipped LP, so every dual
constructed below is admissible in the KKT model. Likewise a variable that
C1.a fixes at a bound keeps its box `l_j < u_j` here, and a row that C1.a
makes tight keeps its `<=`: every optimal `z` of this LP has the fixed value
and satisfies the row with equality, so the LP with the fixings has the same
value, and every optimal dual here, where the multiplier of the other bound
is 0, is an optimal dual there. `L*(x)` is the set of
optimal duals `(lambda, mu_lb, mu_ub)` of `P(x)`:

    sum_r D_rj lambda_r + mu_ub_j - mu_lb_j = dl_j   (every follower column j),
    lambda_r >= 0, mu >= 0,
    (b - Cx)'lambda + u'mu_ub - l'mu_lb = val P(x).

Every restriction the bilevel layer imposes on the dual block is an upper
bound (a zero pin is the upper bound 0), except the C1.e empty-D pin
`lambda_p := [0, 0]`, which also raises the lower bound of a free
equality-row dual to 0; that coordinate occurs in no stationarity row and
contributes 0 to the objective, so it is independent of everything below
and left out. Joint validity at `x` means: `L*(x)` meets the box of all
restrictions at once.

**Penalty characterisation (proven, LP duality).** For `P(x)` feasible and
bounded, `L*(x)` meets `{lambda_r <= U_r, mu_k <= U_k}` iff the LP that
relaxes each bounded row (and variable bound) by an elastic with objective
cost `U_r` (`U_k`) has the value of `P(x)`: its dual is the dual of `P(x)`
intersected with the box. The harness of [Evidence](#evidence) runs this
test.

### Four kinds of restriction

* **Universal (G)**: holds at every dual in `L*(x)` (or in `L*(x)`
  intersected with the other restrictions of this list that hold at the
  final certificate): C1.b dead rows and
  bound releases (slack at every feasible point, so complementary slackness
  forces 0); the C1.a opposite-side zero (`LLPresolve::duality_fixing` fixes
  `z_j` at one bound because every optimal `z` has it there, so the other
  bound is slack at every optimal `z`); the C1.c zero pins (interval FBBT on
  the stationarity system, given the committed pins); steps (ii)-(iv) of the
  capacity bound.
* **Downward operator (D)**: a map `T` from `L*(x)` to `L*(x)` with
  `T(d) <= d` componentwise, changing only its own coordinates, after which
  its bounds hold; it applies to every optimal dual. The closed form
  (`lambda_bound_derivation.h`) and step (i) of the capacity bound.
* **Upward shift (U)**: C1.d (`LLPresolve::apply_dominated`). It moves the
  dual of a bound implied by a singleton witness row into the witness
  (`lambda_w += mu_j/|a|`, `mu_j := 0`); it applies to every optimal dual,
  and different pins use different witness rows and `mu` columns.
* **Existence seed (S)**: a bound proved only at some optimal dual, with no
  operator: the reachability bound `M_v = W(R(v))`.

**Composition lemma (proven).** Start from a dual `d0` in `L*(x)` that
satisfies the seed's bounds and the U pins, and apply the D operators in
any order. Each maps `L*(x)` into itself and applies at every optimal dual.
After `T_k` its bounds hold, and every later operator only lowers
coordinates, so `T_k`'s bounds, the seed's bounds and the U pins (upper
bound 0, kept by the sign constraints) still hold. The final point lies in
`L*(x)`, so the universal restrictions hold too: one optimal dual satisfies
everything. What needs more than bookkeeping is where an upward shift meets
an upper bound: the seed must hold together with the U pins, and no D
operator may need a coordinate that a U pin fixes to be positive.

### The closed form is a downward operator (proven)

For a closed-form row `r` (singleton on column `j`, coefficient `a > 0`,
the guards of `lambda_bound_derivation.h`) and `d` in `L*(x)` with
`a lambda_r > dl_j`: stationarity of `j` and the guards (`D_ij >= 0` on
every row of `j`, no free dual among them, `mu_ub_j >= 0`) give
`mu_lb_j >= a lambda_r - dl_j > 0`. Lower `lambda_r` by
`delta = lambda_r - dl_j/a` and `mu_lb_j` by `a delta`: stationarity of `j`
holds, no other stationarity row holds `lambda_r`, `mu_lb_j` stays `>= 0`,
and the objective changes by `-(b_r - C_r x) delta + l_j a delta <= 0`
(`l_j = 0`, `b_r - C_r x >= 0` on the box). Only `lambda_r` and `mu_lb_j`
move, both down. Several closed-form rows on one column compose by the
lemma.

### The capacity bound: step (i) is a downward operator, steps (ii)-(iv) are universal

On the gated-network class the stationarity row of a node column reads
`h_v + in_v - out_v + mu_ub(a_v) - mu_lb(a_v) = w_v`, with `in_v`, `out_v`
the sums of the edge-row duals where `v` is head or tail.

* **(i) (proven, D).** If `h_v > 0` and `mu_lb(a_v) > 0`, lower both by
  their minimum: stationarity holds, the objective changes by
  `-(1 - y_v) delta <= 0`. Afterwards `h_v <= w_v + out_v`. It never
  touches `mu_ub(a_v)`, the coordinate C1.d pins. Neither column has a
  lower bound above 0 to cross: `detect` refuses a structure whose node or
  gate rows are not `<=` in the instance data, which carry the flips of
  C1.b and C1.c, so no cap row was flipped by them; a cap row that C1.a
  makes tight stays `<=` there and keeps its nonnegative dual. So the
  lower bound of every dual column is its sign constraint, except the C1.e
  pin, which needs a row without follower columns.
* **(ii)-(iii) (proven, G).** A gate `g` occurs only in its edge rows and
  the budget row, so its stationarity gives
  `sum_{e gated by g} q_e <= p + t_g` (`p` the budget dual, `t_g` the gate's
  upper-bound dual). Hence `out_v <= outdeg(v) p + sum_g t_g`, also when
  several arcs of `v` share a gate.
* **(iv) (proven, G).** The budget row's term of the dual objective is
  `LAM p`, and `Lambda <= LAM` (the code's `floor(LAM + 1e-9)` can exceed
  `LAM` by at most 1e-9, which (A1) covers), so every optimal dual has
  `Lambda p + sum_g u_g t_g <= phi(x)`, because every other term of the
  dual objective is `>= 0`: cap rows `h_v (1 - y_v)`, edge rows have
  right-hand side 0, node and gate lower bounds are 0, upper-bound terms
  are `>= 0` (a gate with `u_g = inf` has no `t_g`, so `t_g = 0` in
  (ii)-(iii)), an idle column
  contributes `u_c mu_ub_c >= 0`, and the follower rows outside the network
  (right-hand side 0, no leader entry, objective only on node columns:
  `gated_network_covers_lower_level`, which `publish_capbound_links`
  requires) form a separate block whose optimal dual value is its primal
  value 0. With `u_g >= 1`,
  `out_v <= outdeg(v) p + phi - Lambda p <= max(outdeg(v)/Lambda, 1) phi(x)`.

So at every leader point some optimal dual has
`h_v <= w_v + phi(x) max(outdeg(v)/Lambda, 1)` for every node at once.

### Why (iv) needs the idle-column conditions

An idle column `c` with `l_c > 0` would add `-l_c mu_lb_c` to the dual
objective, and its stationarity (its only follower row is the budget row)
gives `mu_lb_c = p + mu_ub_c - dl_c`. The coefficient of `p` is then
`Lambda - l_c`, not `Lambda`, and (iv) fails; such an instance gives a
wrong optimum through the capacity cut and through the strategy-value
cuts. `detect` accepts an idle column only with `l_c = 0`, a
weight `<= 0` and the budget row as its only follower row; step (iv) uses
the first and the last, the strategy-value cuts the weight. The fuzz
instances on which the capacity cut gave a wrong optimum without these
conditions (`gatedidle{39,45,50,64,84,94,95,111}`) are refused by `detect`
and solve to the brute-force optimum.

### The reachability bound is a seed that survives C1.d (proven)

Let `P'(x)` be `P(x)` without every bound whose `mu` C1.d pins (each is
implied by its witness row, which stays, so the feasible set is
unchanged). Relax every cap row by an elastic `s_v >= 0` with cost
`M_v = W(R(v))`. Given a feasible point `(a, x_g, s)` of the relaxed LP,
set `S_w = sum_{v : w in R(v)} s_v` and `a'_w = max(0, a_w - S_w)`, gates
unchanged. Then:

* edge row `a_h <= a_t + x_g`: an arc `t -> h` puts `h` in every `R(v)`
  that contains `t`, so `S_h >= S_t` and
  `a'_h <= max(0, a_t - S_t) + x_g = a'_t + x_g`;
* cap row of `w`: `S_w >= s_w`, so `a'_w <= max(0, 1 - y_w) = 1 - y_w`
  (as `y_w <= 1`);
* budget and other rows hold no node column, and `0 <= a' <= a`;
* objective loss `sum_w w_w (a_w - a'_w) <= sum_w w_w S_w = sum_v s_v M_v`.

So the relaxed LP has the value of `P'(x)` for all nodes at once, and the
penalty characterisation gives an optimal dual of `P'(x)` with
`h_v <= M_v` for every `v`. An optimal dual of `P'(x)` is an optimal dual
of `P(x)` with every C1.d `mu` at 0: the seed `d0`. The argument is primal
dominance over an unchanged feasible set, which is why it re-derives on
`P'` verbatim; the weight `W`, not the count `|R(v)|`, is what the
objective loss charges.

### C1.f keeps one dual vector per block (proven)

C1.f ([ll_presolve_spec.md](ll_presolve_spec.md#c1f-block-bases-bilevel_ll_block_basis))
is none of the four kinds. In a certified block of the follower it leaves a
single dual vector `lambda*` in the model, the one of a basis of the block that
is optimal at every leader point. No operator may move it, so every other
restriction has to hold at `lambda*` itself. `L*(x)` is a product over the
follower's blocks and each restriction bounds single multipliers, so the other
blocks keep the composition lemma, and only the certified block is looked at.

* **Universal restrictions** hold at `lambda*`, an optimal dual.
* **C1.d** stands down: every variable of the block is fixed or has both bounds
  released, and `dominated_bounds` skips those.
* **Closed form and reachability bound** can lie below `lambda*`.
  `KktModel::oracle_ub` widens them to hold it before they become a column bound
  or `m_installed`. An instance where that is needed is `synth_block_reach`: a
  leader column fixed at 1 lets `h_v` be 6 where `M_v` is 2.
* **Capacity bound**: holds at `lambda*`, so neither the cut nor `m_installed`
  needs a change. Step (i) is empty: the cap row of `v` has the single follower
  column `a_v`, so if `h_v > 0` the row is nonbasic, `a_v` is basic, and
  `mu_lb(a_v) = 0`. Steps (ii)-(iv) hold at every optimal dual with
  `q_e >= 0`, which `lambda*` has: `detect` refuses a structure with a flipped
  row, so every row of the network is `<=` in the block's LP too. They also need
  `Lambda <= LAM`. `detect` takes only a budget row with a right-hand side above
  `1 - 1e-9`, so `Lambda >= 1` is the rounded-down budget itself, and the
  replacement of a budget of 0 by 1 in `publish_capbound_links` is never reached
  (a network with gate budget 0 has no structure and no links).

### The combinations the code builds

| combination | where | verdict |
|---|---|---|
| reachability + closed form on the same `h_v` | `enable_sd_exact_mode` column bound | **proven**: the closed form fires only on cap rows of nodes that are never a tail, where `R(v) = {v}` and both bounds equal `w_v`; the operator covers it anyway |
| reachability + capacity on the same `h_v` | capacity cut, `min(m_installed, cap)` | **proven** (seed, then step (i)); step (iv) uses the idle-column conditions |
| reachability on `h_v` + capacity or closed form on another `h_w` | whole SD block | **proven**: the composition lemma with the seed on `P'` |
| any of the above + C1.d pins on `mu_ub(a_v)` | facts table, SD block | **proven**: the seed is derived on `P'`; step (i) and the closed form never raise a pinned `mu` |
| closed form + closed form on the same column | facts table | **proven** (operator) |
| closed form + C1.d on the same witness row | `apply_dominated`, `absorption_certified` | **proven**: the C1.d shifts first, then the closed-form operator; `absorption_certified` is therefore sufficient, not needed, and stays as a guard for witness bounds the closed form does not stamp representative-valid |
| closed form + C1.d lower-bound side | facts table | **proven** disjoint: a lower-bound witness has a negative coefficient, so the closed form declines every row of that column |
| any + C1.a, C1.b, C1.c, C1.e pins | facts table | **proven** (universal, downward or independent, given each rule's certificate) |
| any + lambda-probe pins, C3 and C5 in Presolver, HiGHS propagation | tree, presolve | **proven**: the lambda-probe pins, C3 and propagation hold at every feasible point of the current model, so at the constructed certificate; C5 maps every feasible point of the model it runs on to one with the released `lambda` at 0, and it runs on a model that already carries every restriction above, so the image of a certificate still satisfies them. Next to the capacity cut no proof covers C5, and the guard switches it off ([pair features](#the-pair-features-next-to-the-capacity-cut)) |
| any + C1.f in a certified block | dual columns, SD block, capacity cut | **proven** ([above](#c1f-keeps-one-dual-vector-per-block-proven)): all of them hold at the one dual vector kept |
| any + strategy-value cuts | root rows | **proven**: primal columns only, valid at every bilevel-feasible point (given the idle-column conditions) |
| capacity cut + the solver's reductions (presolve, symmetry, restarts) | presolve, tree, restarts | **proven** for every reduction that runs on this class, under the assumptions of [Proof status and assumptions](#proof-status-and-assumptions); the rest is switched off: [next section](#the-capacity-cut-composed-with-the-solvers-reductions) |

The verdicts rest on each rule's own certificate (C1.a-C1.f in
`ll_presolve.h` and [ll_presolve_spec.md](ll_presolve_spec.md)), which this
section re-proves only for the closed form, the reachability bound and the
capacity bound.

## The capacity cut composed with the solver's reductions

The capacity cut is optimality-valid: at a leader point with `phi(x) <= Z`
it holds at some optimal follower dual (the one step (i) produces), not at
every one. A HiGHS reduction that keeps only some optimal points by an
objective or dual argument could keep only points at which no such dual
exists. This section proves that the composition holds when every
reduction belongs to one of the classes below, lists which reductions
belong to them, and states what the guard switches off. Arithmetic is
exact throughout; HiGHS's tolerances are not modelled. The argument is
stated for the model without the pair conditions;
[the rows next to the pairs](#the-rows-next-to-the-pairs) shows that it
carries over to the model the solver builds, which keeps its pairs.

### Setting

`M` is the exact-SD KKT model as the bilevel layer builds it (after the
bilevel presolve, with every dual restriction of the previous section, the
static McCormick rows, the strong-duality row and, when
`bilevel_strategy_value_cuts` is on, the strategy-value rows). A point of
`M` is `t = (x, z, d)`: leader columns `x` (linking `y` binary), follower
primal columns `z`, and the dual block `d` (every `lambda` and `mu` column
and the product columns). Its primal part is `pi(t) = (x, z)`. `Opt` is
the set of primal parts of the bilevel optima, and `phi*` the follower
value at an optimal leader point (the same at every one, by (C1)). For a
link `v`, `m_v` is its `m_installed` and
`cap_v(phi) = w_v + phi max(outdeg_v/Lambda, 1)`. For `p` in `Opt` and a
set `L` of links

    Q(p) = { t in M : pi(t) = p,  h_v <= min(m_v, cap_v(phi*)) for every link v in L }.

`L` is the set of links on which the separator can still emit cuts: every
published link, after a presolve the links `remapCapBoundLinks` keeps.
Links are only dropped (the transformed flags of the postsolve stack are
never cleared), and dropping a link only enlarges `Q(p)`.

**(C1) Certificate (proven).** In `M` every point at a binary `y` is an
optimal primal-dual pair of the follower LP: each product column is at
least its product ([validity](#exact-sd-row-validity)), so the
strong-duality row gives `dl'z >=` (dual objective of `d`) `>= val P(x)
>= dl'z` by weak duality for the follower LP as the model writes it (with
the C1.b/C1.c flips), which has the value of `P(x)`. Hence `z` is an optimal response, `d` an optimal
dual, and every product column equals its product. The capacity path is
published only for zero-sum models without leader objective terms, so the
objective of every point of `M` is `obj_ratio * phi(x)`, and a point of
`M` is optimal for `M` exactly when its primal part lies in `Opt`.

**(C2) Every optimal primal part has a representative (proven).** For `p`
in `Opt`, `Q(p)` is nonempty for every `L`. At the leader point of `p` the
previous section gives one optimal dual in `L*(x)` that meets every dual
restriction of `M` and, by steps (i)-(iv) at `phi(x) = phi*`,
`h_v <= min(m_v, cap_v(phi*))`. With every product column at its product
and the `z` of `p` this is a point of `M`: the primal rows hold because `p`
is bilevel feasible; the stationarity rows, sign constraints and pins
involve `d` only; the McCormick rows hold because `h_v <= M_v`; the
strong-duality row has no leader column outside the products (the other
follower rows have no leader entry, `gated_network_covers_lower_level`)
and holds with equality because `dl'z = phi*` equals the optimal dual
objective.

**(C3) Every capacity cut holds on every `Q(p)` (proven).** A cut emitted
at incumbent value `Z` reads `u_v - h_v + m y_v >= 0` with
`m = min(m_v, cap_v(Z))`. `Z` is the follower value of the incumbent, a
point of `M`, so `Z >= phi*` by (C1), and `cap_v` grows with its argument.
At a point of `Q(p)`, `u_v = h_v (1 - y_v)`, so the cut reads
`y_v (m - h_v) >= 0`, which holds because `h_v <= min(m_v, cap_v(phi*)) <=
m`. After a presolve the cut is emitted only on links whose three columns
are identity-mapped, so it constrains the same original columns.

### Reductions as restrictions

A presolve step either transforms the model without changing the set of
original points it represents (substitution through an equation, the
probing substitution of a column by an affine function of a binary,
aggregation, column merges, scaling, removal of a redundant row) or imposes
a restriction, a constraint on the original columns. Let `S` be the set of
points of `M` that the current model represents, and `W` a set of tracked
points inside `S` and inside the union of the `Q(p)`. The property that
carries the argument is

* **(E)** every `p` in `Opt` with a point of `S` above it has a point of
  `Q(p)` in `W`, and
* **(N)** `W` is nonempty.

`M` with `W` = every `Q(p)` has (E) and (N) by (C2). The tracked set is
needed because a presolve reads more than its model: the clique table and
the implications (at a restart, those of the round before, which may derive
from cuts that have left the LP) and the cutoff (`extractObjCliques` under
the upper limit). The search prunes against a limit (`upper_limit`,
`optimality_limit`, `computeNewUpperLimit`) below the incumbent value by
the feasibility tolerance (for an integral objective, by rounding) or by
the gap tolerances `mip_rel_gap` and `mip_abs_gap`. "While the limit is
above the optimum" means: while this limit exceeds the optimal objective
value. A presolve restriction is **safe** if it is of class

* **(V)**: it removes no point of `W`: a reduction valid for every point
  that satisfies what it reads (rows, bounds, cliques, implications), when
  the points of `W` satisfy all of that, and a cutoff-based reduction while
  the limit is above the optimum (the points of `W` have the optimal
  objective by (C1));
* **(P)**: a constraint on primal columns only, after which the reduced
  model still contains an optimal point of the model it read, whatever the
  justification (existence-based ones included).

**Lemma 1 (proven).** If `S`, `W` have (E) and (N), a safe restriction
gives `S'` and `W'` (the points of `W` that satisfy it) with (E) and (N),
and `W'` contains every point of `W` whose primal part satisfies the
restriction. (Within a presolve round `L` is the set of links kept at its
end; (E) for a larger set implies (E) for a smaller one.)

*Proof.* (V): `W' = W` and `S'` lies in `S`. (P): `S'` is `S` intersected
with a set `K` of primal parts, and `W'` is `W` intersected with `K`. If
`p` in `Opt` has a point of `S'` above it, `p` lies in `K` and has a point
of `S` above it; (E) gives a point of `Q(p)` in `W` with primal part `p`,
which lies in `W'`. For (N): the optimal points of `S` are its points above
`Opt` (by (N) and (C1)); the reduced model keeps one of them, above some
`p` in `Opt` and `K`, and (E) for `S'` gives a point of `W'`. ∎

**Lemma 2 (one round of the search, proven).** Let `B` be the model at the
start of a search round (rows and global bounds, without cuts), and `W` a
set of points of the sets `Q(p)` that satisfy every constraint in force at
the start of the round: the rows and bounds of `B`, the cuts and conflicts
in the pools, the clique table and the implications. If every restriction
of the round is of a kind listed in [Tree-side
restrictions](#tree-side-restrictions), then, while the limit is above the
optimum, no restriction of the round removes a point of `W`: the capacity
cuts by (C3); the strategy-value rows because they hold at every
bilevel-feasible point (given the idle-column conditions of `detect`),
which every point of `M` is by (C1); the
restrictions valid for every point of the system they read because the
points of `W` satisfy that system (induction over the round, which covers
the cliques, implications and conflicts the round adds); the cutoff-based
ones because the points of `W` have the optimal objective. Hence a node
that holds a point of `W` is not pruned while the limit is above the
optimum. ∎

No closure condition inside the reduced model is needed: a cut row that a
restart presolve transformed, and every row derived from it, holds on the
tracked points because it is a row of the presolved model that contains
them.

**Theorem (proven, under the assumptions of [Proof status and
assumptions](#proof-status-and-assumptions)).** If every presolve
reduction (initial and at every restart) is safe and every tree-side
restriction is of a listed kind, the search keeps a point of some `Q(p)`,
`p` in `Opt`, in an open node while the limit is above the optimum. So it
does not end before its incumbent is within the gap tolerances and the
feasibility tolerance of the bilevel optimum: the solver's usual guarantee,
not exact optimality when the gap tolerances are positive. This holds with
the capacity cuts in both orders at a restart. The limit never increases
(the incumbent only improves), so a restriction valid under an earlier
limit stays valid; once the limit is at or below the optimum, the incumbent
is already within the tolerances.

*Proof.* Write `B_k`, `W_k` for `B`, `W` of round `k`. Claim: every round
starts with (N') `W_k` nonempty and (E') every `p` in `Opt` with a point of
`B_k` above it has a point of `Q(p)` in `W_k`.

Round 0: the initial presolve reads `M` with `W` = every `Q(p)` (C2); its
other inputs (the clique table and implications it builds from the rows,
and a cutoff if an incumbent exists) are covered by (V). Lemma 1 gives
`B_0`, `W_0` with (E) and (N). The constraints in force besides `B_0` are
that presolve's cliques and implications, derived from what it read while
the limit is above the optimum, and the strategy-value rows, which hold on
every `Q(p)`; so (N') and
(E') hold.

Round `k` to `k+1`: by Lemma 2, `W_k` survives the round while the limit is
above the optimum. At a restart (`BranchAndBoundData::performRestart`) the
restart presolve reads `T_r`: `B_k` with the round's global bound changes
and the cuts in the LP appended as rows (`appendCutsToModel`), with the
carried cliques, implications and cutoff. Each was in force at the start of
the round or applied during it, so `W_k` lies in `T_r` and satisfies all of
them, and `(T_r, W_k)` has (E) (a point of `T_r` above `p` is one of `B_k`)
and (N). Lemma 1 carries (E) and (N) through the restart presolve, which
treats cut rows like any row (cut before reduction), to its result `T''`
with `W''`, and `W''` holds every point of `W_k` whose primal part meets the
presolve's (P) restrictions. The surviving cut rows then leave the matrix
for the new cut pool, in presolved form (`Presolver::run`,
`PostsolveStack::removeCutsFromModel`); the model `B_{k+1}` contains `T''`
and may be larger. Let `p` in `Opt` have a point of `B_{k+1}` above it.
`B_{k+1}` lies in `B_k` (assumption (A4)), so (E') gives a point `q` of
`Q(p)` in `W_k`; `p` meets the (P) restrictions of the restart presolve
(they are bounds of `B_{k+1}`), so `q` lies in `W''`. Hence `q` satisfies
the rows and bounds of `B_{k+1}`, the returned cuts, every constraint
carried over, and the cliques and implications the restart presolve adds
(class (V) on `W''`; the cutoff-based ones while the limit is above the
optimum), so `q` lies in `W_{k+1}`: (E') for round `k+1`. (N') follows from
(E') and the optimal point `T''`, hence `B_{k+1}`, contains. After the
restart the separator re-emits its cuts on the remapped links (reduction
before cut), and (C3) covers them. ∎

### Tree-side restrictions

The restrictions of a search round, taken from the code paths that act on
an exact-SD model with published links (a reading of the main components,
not a trace of every call site: assumption (A5)). The table lists those
that act without pairs; the pair features are classified in [The pair
features next to the capacity cut](#the-pair-features-next-to-the-capacity-cut).

| restriction | where | kind |
|---|---|---|
| branching | `NodeSearch` | on integer columns (the leader's); a partition, not a restriction |
| node and global domain propagation over rows, cut pool, conflict pool, cliques and implications | `VariableDomain`, `HighsCliqueTable`, `HighsImplications` | valid for every point of the system it reads |
| conflict analysis on infeasibility | `HighsConflictPool` | valid for every point |
| objective propagation, reduced-cost fixing, conflicts from the cutoff | `VariableDomain`, `HighsRedcostFixing` | cutoff-based |
| root probing and clique-table work | `BranchAndBoundData` | valid for every point |
| analytic-centre fixing (a column whose analytic centre lies on a bound is fixed there) | `BranchAndBoundData::finishAnalyticCenterComputation` | valid for every point of the LP relaxation in exact arithmetic (the centre lies in the relative interior); it uses a tolerance |
| tableau, path-aggregation and mod-k cuts, clique and implied-bound cuts | `CutSeparation`, `HighsCliqueTable`, `HighsImplications` | valid for every point of the system they read: each aggregation cut is generated with right-hand side 0 through the global slack and column bounds, and the LP's node-local row bounds only choose the aggregation ([Separators and propagators](#separators-and-propagators-on-sd_exact_rows-models)) |
| capacity cuts | `SdCapBoundCuts` | (C3) |
| strategy-value rows | model rows of the bilevel layer | valid at every bilevel-feasible point |
| primal heuristics (HiGHS's rounding, diving, RENS/RINS sub-MIPs; the bilevel completion, rounding, PADM, dual vertex search, root overlay) | `HighsPrimalHeuristics`, `beers/core` | submit solutions through `trySolution`, which lowers the limit; dives and neighbourhood searches add conflicts from infeasible local domains (valid for every point); `rootReducedCost` applies lurking reduced-cost bounds in a local copy of the global domain and, when propagation refutes them at cutoff value `c`, adds the conflict and raises the global objective lower bound to `c` (valid for every point of the system read; cutoff-based where propagation uses the limit); no heuristic changes a global column bound |
| sub-MIPs | `HighsPrimalHeuristics::solveSubMip` | see [Sub-MIPs](#sub-mips) |
| symmetry handling | `HighsSymmetries` | off on this class (guard) |
| pair features | `bilevel_*` features | [classified one by one](#the-pair-features-next-to-the-capacity-cut) |
| parallel tree (`-j > 1`) | `TreeSearchDriver::syncGlobalDomain` and the other channels | **proven** in [The parallel tree next to the capacity cut](#the-parallel-tree-next-to-the-capacity-cut) |

### Which HiGHS presolve reductions are safe

Classified by the support of the restriction, not by the reasoning behind
it:

* **Valid for every point (V)**, the reductions Presolver also runs under
  complementarity: empty, singleton, redundant and forcing rows; doubleton
  and singleton handling of genuine equations; bound tightening from the
  row sides (at a restart also explicit bounds from cut rows); substitution
  of an implied free column through an equation (`singletonCol`,
  `aggregator`); the probing and clique substitutions
  (`applyConflictGraphSubstitutions`); dependent equations; parallel
  rows; the merge of parallel columns; sparsification and equality-row addition; coefficient strengthening
  (`strengthenInequalities`); rounding of integer bounds and of the sides
  of all-integer rows; implied integrality from an equation; probing and
  enumeration. A probing substitution can write a binary into the dual
  rows, and a parallel-row merge can turn two inequalities over both blocks
  into an equation; neither removes a point. Lifting for probing never
  runs: `mip_lifting_for_probing` is not an option and stays at -1.
* **Lock-based fixing of an untransformed primal column (P)**: the
  lock-based part of `dualFixing` at a finite bound, and `emptyCol`, for a
  column that presolve has not transformed (`origColTransformed`: shifted,
  scaled or merged) and whose original column is primal (below
  `orig_first_dual_col`). Its value is that one original column's, so the
  fixing constrains a primal column whatever has been substituted in terms
  of it; the lock-free move keeps every row satisfied without raising the
  objective, so an optimal point stays.
* **Existence-based on primal columns only (P)**: every other Presolver
  reduction (dominated columns, dual fixing with substitution, stuffing,
  parallel-column dominance, implied equations, dual-implied bounds, dual
  detection of implied integers) where the restriction, in original
  columns, involves primal columns only. Whether an application is of this
  kind depends on the substitutions before it, so it is not decided per
  rule.
* **Not shown safe**: the same existence-based rules where the restriction
  involves a dual-block column (`lambda`, `mu`, product columns), and the
  objective-based fixing of a dual-block or transformed column. Such a
  restriction may cut into `Q(p)`, and whether a point of `Q(p)` always
  survives is open. One is a concrete risk: an implied equation of a
  McCormick row, `u_v = h_v - m_v y_v`, forces `h_v >= m_v` at `y_v = 1`,
  against every capacity cut with `m < m_v`; whether Presolver can derive
  that equation on this model is not decided.
* **Symmetry handling: not shown safe.** Orbital fixing
  (`StabilizerOrbits::orbitalFixing`) and orbitopes keep an optimum by an
  argument over the whole tree that HiGHS does not state; they are not
  single restrictions that keep an optimal point of the model they act on,
  so Lemma 1 does not cover them. The generators keep the objective and map
  binaries to binaries, but need not map one link's cut to another's
  (`cap_v` depends on `w_v`, `outdeg_v`, `M_v`).

### The capacity-cut guard

Where capacity links are published, the guard switches off the last two
items and the existence-based (P) rules with them, because the ban sites do
not tell primal from dual columns; what remains is (V) and the lock-based
(P), and the Theorem applies. It is always on, without an option:
`Presolver::capacityGuard` (the main MIP of a model whose original carries
links; never a sub-MIP) and `BranchAndBoundData::bilevelRulesOutSymmetry`
(read by `runSetup`). The sites:

* the dual-reduction ban (`Presolver::dualReductionsBanned`, shared with
  the complementarity ban): `detectDominatedCol`, `dominatedColumns`, the
  implied equations in `rowPresolve` and `checkUpdateColImpliedBounds`,
  `isImpliedIntegral`, `isImpliedInteger`, free-column substitution through
  an inequality (`singletonCol`, `aggregator`), `removeDependentFreeCols`,
  `singletonColStuffing`, and `dualFixing` beyond its lock-based part
  (through `complDualFixExempt`, so `bilevel_presolve_compl_dual_fixing=off`
  also stops the lock-based part);
* the dominance cases of `detectParallelRowsAndCols` (the merge stays), the
  dual detection in `isImpliedInteger`, and the lock-based and empty-column
  fixing of every column but an untransformed primal one
  (`capacityGuardKeepsCol`, which reads `orig_first_dual_col`);
* in a restart presolve, a parallel-row reduction whose surviving row would
  be a cut row (`detectParallelRowsAndCols` skips a cut-row candidate), so a
  cut row never absorbs a model row or becomes an equation (A4);
* symmetry detection;
* the C5 redundant-pair release (`Presolver::complRedundancyRelease`,
  [below](#the-pair-features-next-to-the-capacity-cut)).

Models without published links (an exact-SD model with
`bilevel_sd_capacity_bounds=off`, and every other model) are not affected.
A `-V` run says when the guard is on ([What the run reports](#what-the-run-reports)). With the pairs registered the complementarity ban already covers the
shared sites and symmetry detection, so what the guard adds on this class
is its own items ([the rows next to the pairs](#the-rows-next-to-the-pairs));
on `synth_sd_capguard` the presolved model keeps one row and two columns
more with the guard (`beers_synth_sd_capguard_lplp_guard_on`, `_guard_off`).

### Sub-MIPs

The guard is off in sub-MIPs (`mipsolver->submip`), which receive the links
with their model (the remap runs there) but refuse the separator. Nothing a
sub-MIP decides reaches the main search except its solution:
`solveSubMip` hands the solution to `trySolution` on the main model, so it
enters only as an incumbent, a point of `M` (C1); the clique table and the
implications are copied in (`clqtableinit`, `implicinit`) and not written
back; the pseudocost initialisation is read only; the return value only
steers the fixing rate of the next sub-MIP. No other export path exists in
`HighsPrimalHeuristics.cpp`.

## The rows next to the pairs

A model with the exact rows also registers its complementarity pairs, and
the pair machinery runs on it. What carries over from the argument above:

**The pairs remove no point of `M` at a binary `y` (proven).** By (C1)
every such point is an optimal primal-dual pair of the follower LP, hence
complementary. So every `Q(p)` is unchanged, and (C2) and (C3) hold as
stated. (C1) does not use the zero-sum certificate; the capacity path needs
it for the objective conversion, and implied binarity needs it.

**Restrictions derived from pairs.** A restriction valid for every point of
the system it reads *that satisfies the pair conditions* is, by the
statement above, valid for every point of `M` at a binary `y`: class (V) in
presolve, "valid for every point" in the tree. Which pair features are of
this kind is settled feature by feature below.

**Presolve.** With pairs registered, the ban of dual reductions under
complementarity acts at the sites the guard also uses, and symmetry
detection is off while the model has pairs (`bilevelRulesOutSymmetry`).
The guard adds its own items ([the guard](#the-capacity-cut-guard)) and
keeps the ban when the last pair is released. On `tree-25_1-3-3_001` the presolved model is the same with and
without the guard (152 rows, 222 columns).

**The complementarity-row pins** give a one-sided row a second side, but
never a cut row's, so (A4) holds; a pinned model row is a model row, and
using it as a pivot is of class (V).

## The pair features next to the capacity cut

Every pair feature runs on the model that carries the capacity cuts. The
rule, soundness first: a reduction that cannot be shown to keep an optimum
that the capacity cut also keeps is switched off on models with capacity
links. Each feature removes points for one of three reasons:

* *Valid for every point of the system it reads* (rows, bounds, the domain,
  pools, the pair conditions). It composes with the cut: the points of `W`
  satisfy that system (Lemma 2; in presolve, class (V)) and the pair
  conditions. When the system read holds cutoff-based bounds, it inherits
  the next class.
* *Cutoff-based*: it removes only points whose objective is not below the
  pruning limit. It composes while the limit is above the optimum, because
  every point of `W` has the optimal objective (C1).
* *Existence-based*: it keeps only some feasible or optimal point (a
  dominance, a dual shift, a map of every feasible point to another). Two
  existence arguments do not compose by themselves, so such a feature is
  either proven to keep a point of some `Q(p)` or switched off by the guard.

The inventory (front-end rules as in [ll_presolve_spec.md](ll_presolve_spec.md)):

| feature | where | removes | class | verdict next to the cut |
|---|---|---|---|---|
| C1.a duality fixing, C1.b dead rows and bound releases, elastic chain (C1.c), C1.e empty-D pins | `LLPresolve` (front end) | follower bounds pinned, duals pinned to 0, rows flipped to `=` | universal or downward on the dual ([Four kinds of restriction](#four-kinds-of-restriction)) | **proven** (part of the definition of `M`; the composition lemma; single-rule certificates (A3)) |
| C1.f block bases | `LLPresolve::block_basis` (front end) | every dual vector of a certified block but one; pairs, bounds and row senses as C1.a and C1.b | one representative dual, kept whole | **proven** ([C1.f keeps one dual vector per block](#c1f-keeps-one-dual-vector-per-block-proven)) |
| upper-level presolve: interval bound tightening on the leader rows, rounded for integer leader columns | `ULPresolve::fbbt_leader_boxes` (`bilevel_presolve_upper_level`) | leader values that no point satisfying the leader rows takes | valid for every leader-feasible point; follower boxes are read, never written | **proven**: it acts before `M` is built and removes no bilevel-feasible point |
| C1.d dominated bounds, closed form `M_r`, reachability bound `M_v` | `LLPresolve::apply_dominated`, `lambda_bound_derivation.h`, `gated_network_structure.h` | dual values above the bound | existence-based (representative dual) | **proven** ([The combinations the code builds](#the-combinations-the-code-builds)) |
| complementarity bound tightening: C2 scratch FBBT, C3 member upper bounds, the free-dual pass, the pair rules `col-dual-zero`, `col-slack-zero`, `col-slack-pos`, `col-dual-pos`, `row-dual-zero`, `row-nonbinding`, `row-pin-active` | `Presolver::complementarityBoundTighten`, `complFreeDualUbPass` | dual values above an interval bound; the side of a pair whose partner is provably positive; a row pinned active | valid for every point of the system read | **proven** (V) |
| C6 infeasibility prescan | `Presolver::complInfeasiblePrescan` | the whole model, when both sides of a pair are provably positive | valid for every point (read-only) | **proven** (V) |
| release of resolved pairs and pair drop | `Presolver::releaseResolvedComplementarityPairs`, `dropResolvedComplementarityPairs` | the partner side of a decided pair; a pair that holds for every value | valid for every point; the drop removes no point | **proven** (V); dropping a removed row with a possibly positive residual would relax the model and is logged as an error: a defect detector, not a reduction |
| complementarity probing in presolve | `Presolver::complementarityProbing` | the union of the bounds of both sides of a pair; a refuted side | valid for every point (reads no objective) | **proven** (V) |
| **C5 redundant-pair release** | `Presolver::complRedundancyRelease` (`bilevel_presolve_compl_redundancy`) | the released dual above 0 | existence-based | **guarded**: off on models with capacity links (below) |
| lock-based fixing of a non-member column outside the pair rows | `Presolver::dualFixing` via `complDualFixExempt` (`bilevel_presolve_compl_dual_fixing`) | the column away from its lock-free bound | existence-based | **proven** where the guard lets it run: untransformed primal columns only (`capacityGuardKeepsCol`), class (P) |
| stock dual reductions once the last pair is released | `Presolver::dualReductionsBanned` | dominated columns, dual fixing and the other existence-based HiGHS rules | existence-based | **guarded**: the ban stays true under the guard with no pair left |
| complementarity propagation (member pins, row pins, nonbinding rows) | `VariableDomain`, `beers/bnb/VariableDomainComplementarity.cpp` (`bilevel_compl_propagation`) | pair sides, row slack | valid for every point of the domain read | **proven** (Lemma 2) |
| lambda probe pins | `beers/bnb/LambdaProbe.cpp` (`bilevel_lambda_probing`) | a pinned primal side in the local domain | valid for every point of the local domain (which may hold cutoff-based bounds) | **proven** (Lemma 2) |
| root complementarity probe and its decisions, pair-restart check decisions | `beers/bnb/RootProbe.cpp`, `beers/bnb/BranchAndBoundDataProbe.cpp`, `BranchAndBoundData::incumbentCutoffDecides` (`bilevel_root_probing`, `bilevel_mixed_pair_restarts`) | refuted sides; the whole tree when no improving point exists | cutoff-based | **proven** while the limit is above the optimum |
| root reduced-cost caps in the probe pass: `x <= max(value, lower) + (cutoff - root LP value) / d` on pair members, then propagation | `BranchAndBoundData::applyRootRedcostCaps` | member values above the cap, in the probe's domain | cutoff-based | **proven** |
| FBBT of harvested probe dual proofs on the global domain | `BranchAndBoundData::applyProbeProofFBBT` | column values that violate a dual proof `sum vals x <= rhs` of a refuted probe LP (globalized against the pristine domain) | cutoff-based: each proof holds for every point of the global domain with objective below the cutoff | **proven** |
| improving-solution lower bound of the root probe: the maximum over probed pairs of `min(zA, zB)`, recorded only below the cutoff | `beers::bnb::ComplProbeState::updateImprovingLb`, `updateLowerBound` | no column value; it raises the global dual bound | cutoff-based: an improving point takes one side of each pair, so its objective is at least that side's LP bound | **proven** |
| global bounds from the open nodes: a column bound becomes the loosest bound of that side over all open nodes | `NodeQueue` (`beers/bnb/NodeQueue.cpp`) | values that no open node admits | valid for every point in an open node | **proven**: by Lemma 2 a point of `W` lies in an open node while the limit is above the optimum |
| reduced-cost tightening on pair columns (root replay, node) | `beers/bnb/BranchAndBoundDataProbe.cpp` (`bilevel_reduced_cost_tightening`) | member upper bounds | cutoff-based | **proven** |
| dual clean-up | `beers/bnb/LambdaCleanup.cpp` (`bilevel_dual_cleanup`) | a subtree, when the stationarity system has no dual point in the local domain; otherwise only the dual the branching rule scores | valid for every point of the local domain | **proven** (Lemma 2) |
| branching-point prune at a gap of zero | `beers/bnb/ComplementarityBranching.cpp` | a node whose bound reaches the limit | cutoff-based | **proven** |
| pair branching | `ComplementarityBranching.cpp` | nothing (a partition) | — | **proven** |
| complementarity (intersection) cuts at the root and in the tree, node-cut globalization, bound-product cuts | `beers/bnb/ComplementarityCuts.cpp` (`bilevel_compl_root_cuts`, `bilevel_compl_node_cuts`, `bilevel_node_cut_globalization`, `bilevel_bound_product_cuts`) | points that violate a pair within the domain read | valid for every point of that domain; "optimality-valid" in [intersection_cuts.md](intersection_cuts.md) means they inherit the cutoff-based bounds of the global domain | **proven** (Lemma 2) |
| conflicts | `VariableDomain` conflict analysis returns early on pair models; dual-proof conflicts of the node relaxation | — / points above the limit | cutoff-based | **proven** |
| pair restarts | `BranchAndBoundData::performRestart` | the global domain becomes model bounds; Presolver runs again | the classes of the reductions that run | **proven**: the guard holds in every restart presolve of the main MIP, so C5 stays off there too |
| primal heuristics (CLNS, complementarity RINS, PADM, completion, the stock sub-MIP heuristics) | `beers/bnb/RootPrimal.cpp`, `HighsPrimalHeuristics` | nothing beyond submitted solutions | — | **proven** (as in [Sub-MIPs](#sub-mips)) |
| parallel tree at `-j >= 2` | `TreeSearchDriver::syncGlobalDomain` and the other channels | each change comes from a feature above in a worker | inherits | **proven** ([The parallel tree next to the capacity cut](#the-parallel-tree-next-to-the-capacity-cut)) |

**C5: no composition argument.** C5 fixes a pair's dual `lambda` to 0 when
a certificate shows a map `T` of every feasible point of the current model
to a feasible point with `lambda = 0`: `T` lowers `lambda` to 0, shifts one
free cost-0 non-member helper column by `-t lambda`, and moves one cost-0
non-member column-singleton absorber per equality row of `lambda`. Lemma 1
would need, for every `p` in `Opt` with a point of the reduced model above
it, a point of `Q(p)` with `lambda = 0`. The candidate `T(q)` for `q` in
`Q(p)` keeps the objective and every link's `h_v` (each is a pair member,
moved only when it is the released `lambda`, and then to 0), but not the
primal part: the certificate does not check the block of the helper and
the absorbers. On the KKT model as built they are dual-block columns, but
presolve substitutions can bring columns of both blocks into one row, and a
column presolve eliminated is reconstructed from the moved columns by the
postsolve stack, whatever its block. So `T(q)` can lie above another optimum
`p'`, and (E) can fail for `p`; a later (P) restriction (the lock-based
fixing the guard keeps) could then keep only optima without a
representative dual. Restricting C5 to dual-block helpers and absorbers
with no eliminated column depending on them might close the gap; it would
be a second form of the rule for one class, and no release next to the
capacity links is observed ([Evidence](#evidence)). So C5 is off on
models with capacity links, and the implications a restart could carry
over from a C5 release do not arise.

**What remains assumed.** (A1) exact arithmetic: the C2 scratch bounds
carry no outward margin (a gap of order `1e-13`,
[ll_presolve_spec.md](ll_presolve_spec.md)), and C5, off on this class,
evaluates its direction conditions in floating point. The table was
assembled by reading the code paths that write bounds, cuts or prunes on
pair models; its completeness is part of (A5).

## The parallel tree next to the capacity cut

At `-j >= 2` the tree search runs several workers
(`beers/bnb/TreeSearchDriver.cpp`, `beers/bnb/AsyncTreeSearch.cpp`): the
asynchronous loop on a model with complementarity pairs, which includes
every model with capacity links, and the barrier loop on a model whose
presolve left no pair. The Theorem holds for both loops under (A1)-(A5).

### What the proof quantifies over

Facts of different workers merge because the argument never picks a
representative optimum per derivation. It fixes, per round, the set `W` of
every point of every `Q(p)` that satisfies what is in force at the start
of the round, and no tree-side restriction removes any point of `W`
(Lemma 2). A choice between optima happens only in the (P) restrictions of
a presolve, where (E) absorbs it, again for every `p`. Restrictions that
each preserve every point of `W` preserve it together, in any order and
from any thread, once four things hold:

* **(P0)** the master domain, the master pools, the clique table, the
  implications and mipdata's limits are written only while every worker is
  parked or joined; the workers read them without a lock between pauses
  (node-cut globalization and clique separation read the master domain, a
  worker's domain propagates over the master pools registered with it,
  objective propagation reads mipdata's limit), which is sound only
  because nothing writes them meanwhile;
* **(P1)** every fact a worker publishes (into its copy of the global
  domain, its pools, the lock-free limits, its solution buffer) is of a
  kind of Lemma 2 and derived from inputs every point of `W` satisfies;
* **(P2)** every presolve and every other existence-based reduction runs
  on the main thread with no worker running;
* **(P3)** every limit a worker prunes against is the objective of a point
  of `M` that the final incumbent matches or beats, up to the
  tolerance-sized window (`toleranceSizedGain`: 1e-5, relative to an
  objective above 1); item 1 of
  [(P3)](#p3-the-limits-of-the-workers) names the one case that is bounded
  in practice only.

### (P2): existence-based reductions never run beside the workers

Workers run no presolve of the main MIP. The root presolve runs before any
worker exists. A restart is decided at a pause of the asynchronous loop
(the workers are parked; a confirmed restart sets the stop flag before they
are released, and `tg.taskWait()` joins them before `performRestart`) or
between two rounds of the barrier loop, so the restart presolve and
`runSetup` run on the main thread alone, with the guard as at `-j 1`; the
next driver destroys the old workers (`destroyOldWorkers`) and builds new
ones. No worker holds orbits (symmetry detection is off). A worker's
sub-MIPs presolve their own model and return only solutions
([Sub-MIPs](#sub-mips)). No existence-based tree-side restriction runs on
this class (the pair inventory lists none besides C5, which is off).

### (P3): the limits of the workers

A worker prunes against the minimum of its own limit copy and the lock-free
limits `async_limits_.upper_` / `async_limits_.optimality_` (asynchronous
loop; `NodeSearch::getUpperLimit`, read once per node evaluation), or its
own copy alone (barrier loop). A few steps read mipdata's limit instead
(objective propagation, the complementarity reduced-cost tightening), which
belongs to an accepted incumbent and is never below the worker's. The
values change in three ways:

1. `TreeWorker::lowerLimits` lowers the worker's copies, and in the
   asynchronous loop CAS-mins the lock-free limits, only for a point that
   passes `complementarityFeasible` on the presolved vector,
   `solutionFeasible` on the postsolved vector and the test for a
   tolerance-sized gain (`toleranceSizedGain`): the tests the serial
   acceptance (`BranchAndBoundData::addIncumbent`) applies first, with the
   same postsolve map. Under (A1) such a point is a point of `M`. In the
   asynchronous loop the gain is measured against the best point any worker
   took since the last sync (`async_limits_.incumbent_`, one worker at a
   time), so the points taken form a chain of falling objectives.
   `BranchAndBoundData::syncSolutions` offers the chain in that order and
   before every other buffered point, so each point meets the incumbent it
   was judged against and the serial acceptance takes it (the two objective
   values agree up to roundoff inside the feasibility tolerance). Every
   point taken is buffered (`solutions_`); with candidate one-opt the point
   as given is buffered and the serial acceptance rebuilds the same moved
   point. In two cases the serial acceptance does not record a taken point:
   * The acceptance of an earlier point found a better incumbent (the probe
     after an improvement). A point that is then refused gained at most the
     tolerance-sized window on that incumbent.
   * The worker finds the one-opt moved point infeasible in the original
     space and takes the point as given. The serial acceptance offers the
     moved point first; if its repair succeeds, `addIncumbent` returns
     without offering the point as given. The repaired point is compared
     with the old incumbent only, so it can be worse than the point whose
     limit the worker published. No bound on that loss is proven. It is
     small in practice: the one-opt move leaves the rows a slack of 1e-9
     only, and the repair LP optimizes again over the columns it does not
     fix.
2. The serial acceptance at a sync writes mipdata's limits and every worker
   copy, and `rebaseWorkerLimits` sets the lock-free limits from them.
3. A restart sets the lock-free limits to `+inf` and switches them off
   (`TreeSearchDriver::performRestart`) before the restart presolve; the
   next driver re-bases them.

The buffered solutions are synced at every pause and barrier round, after
the asynchronous loop ends, and at the end of `run`. So every limit `L` any
thread uses is `computeNewUpperLimit` of the objective of a point of `M`
that the final incumbent matches or beats, up to the tolerance-sized
window and the one-opt case of item 1. A cutoff-based fact derived
under `L` above the optimum spares the points of `W` whatever another
worker's limit is, and a later rebase does not invalidate it; if `L` is at
or below the optimum, the point that set it is within the tolerances, and by
the end of the search the incumbent is that point or one as good, up to the
same two exceptions.

### (P1): the channels

Each worker `i` owns a copy `G_i` of the global domain
(`mipdata_->domains`), a cut pool and a conflict pool attached to `G_i`, a
pseudocost object, an LP copy and its node relaxation, a live node queue
and, in the asynchronous loop, a public node queue. Worker 0 is the main
thread; once the tree goes parallel it works on its own copy too
(`constructAdditionalWorkerData`), so the master domain changes only at
syncs. The channels, from a read of the tree driver, the worker, node
search, cut separation, the LP relaxation, the domain, the clique table,
the implications, the heuristics, both pools, the node queue, the
complementarity and capacity separators, the root primal and probe code,
and the node relaxation (`beers/node`):

| channel | where | what moves, in which column space | removes points? | verdict |
|---|---|---|---|---|
| worker global-domain changes up | `TreeSearchDriver::syncGlobalDomain`, at each pause and after each barrier round | the change stack of `G_i` (column bounds, and row bounds that complementarity propagation pushes as `isRow` entries), presolved space of the current model; only tightenings are applied to the master | yes | **proven**: `G_i` changes only by propagation of `G_i` (over its rows, the worker and master cut and conflict pools, cliques and implications; `pruneNode`, conflict analysis) and by the master's changes pushed down; by induction each entry holds at every point of `W` (Lemma 2), so their union does |
| master domain down | `resetGlobalDomain` / `doResetWorkerDomain` | the master's change stack replayed into every `G_i`, workers parked or joined | yes | **proven**: copies of facts that hold on `W` |
| cut pools | `TreeSearchDriver::syncPools`, `HighsCutPool::syncCutPool` | worker cuts that entered an LP, added to the master pool with propagation and clique extraction on | yes | **proven**: every cut a worker pools is global by construction ([Separators and propagators](#separators-and-propagators-on-sd_exact_rows-models): the generic separators through global slack and column bounds; complementarity and bound-product cuts are globalized against the master domain; conflict cuts from dual proofs are refused when the LP's row bounds differ from `G_i`'s, `rowBoundsLocallyModified`); capacity cuts hold on every `Q(p)` by (C3), see the next row. Propagation and clique extraction from a valid cut are valid for every point that satisfies it |
| capacity cuts in a worker | `SdCapBoundCuts::separateLpSolution` | rows `u - h + m y >= 0` over the remapped link columns, `m` from `Z` = the worker's `upper_bound` | yes | **proven**: the worker's `upper_bound` is set only by (P3) item 1 (a point of `M`) or by a rebase from mipdata (an accepted point), so `Z >= phi*` and (C3) holds; the per-worker caches (`last_Z_`, `emitted_M_`) only suppress emissions; links are remapped only at a restart, on the main thread |
| conflict pools | `syncPools`, `HighsConflictPool::syncConflictPool` | conflicts | yes | **proven**: conflict analysis returns early on pair models (`VariableDomain::conflictAnalysis`, both overloads, and `VariableDomain::conflictAnalyzeReconvergence`), so in the asynchronous loop the pools stay empty; in the barrier loop the model has no pairs, hence no row pins, and a conflict is valid for every point of the system read, or cutoff-based |
| clique table, implications | shared `mipdata_->cliquetable`, `mipdata_->implications` | read only under the parallel lock: clique merging, probing, `cleanupVarbounds` and clique extraction are skipped while the lock is on; the worker's clique-neighbourhood query count is deferred to the pause | no (in workers) | **proven**: written only on the main thread (root, pauses, restarts), from valid rows and cuts or under the cutoff (`extractObjCliques` in the serial acceptance), as at `-j 1` |
| incumbents, limits | `TreeWorker::addIncumbent`, `lowerLimits`, `async_limits_.publish`, `syncSolutions`, `rebaseWorkerLimits` | solutions in presolved space, objective values | prunes (cutoff) | **proven**: (P3) |
| node queues | live queue, public queues (`drainLiveToPublic`, `takeNode`, steals), `performBounding` at a pause | open nodes: bound changes and branchings over the presolved columns, relative to the donor's `G_i`, with the donor's lower bound | bounding prunes (cutoff) | **proven**: see "Nodes moved between workers" below |
| global bounds from the open nodes | `NodeQueue::pruneInfeasibleNodes` / `deduceGlobalBounds` (called from `TreeSearchDriver::run`) | a bound every open node shares; none once a node was closed without a proof, which is then missing from the open nodes | yes | **proven**: called only in the barrier loop, after every worker's nodes are flushed into the global queue, so the frontier is complete; the asynchronous loop never calls it (its frontier is spread over the public queues), as `parallel_tree_search.md` requires |
| reduced-cost fixing | node: local domain (`HighsRedcostFixing`); root: `propagateRootRedcost` | local bounds; master bounds | yes | **proven**: the node step writes the worker's local domain only; the root step runs only in the serial acceptance and root separation on the main thread |
| complementarity propagation, row pins | `beers/bnb/VariableDomainComplementarity.cpp`, on `G_i` and local domains | pair sides, row bounds | yes | **proven**: valid for every point of the domain read (Lemma 2); row pins in `G_i` are global facts and move up like column bounds |
| lambda probe pins, dual clean-up, pair branching, node complementarity cuts | per-worker objects (`LambdaProbe.cpp`, `LambdaCleanup.cpp`, `ComplementarityBranching.cpp`) | local domain, subtree prunes | yes (subtree) | **proven**: local only, as at `-j 1`; no pin is stored globally |
| primal heuristics in a worker (randomized rounding, RENS, RINS, dives) | `TreeSearchDriver::runHeuristics`, `HighsPrimalHeuristics` | solutions to the worker's buffer; dual-proof conflict cuts of dives to the worker's cut pool | prunes via limits | **proven**: solutions under (P3); proof cuts against `G_i` under the worker's limit (cutoff-based); a sub-MIP copies the clique table, implications and pseudocosts in (`const`) and writes back none of them |
| node-heuristic hook (node PADM, user `kNode` heuristics) | deferred node points, replayed at the pause (`runDeferredNodeQueries`) | points to the serial acceptance | prunes via limits | **proven**: runs on the main thread with the lock off, as at `-j 1` |
| restart vote, incumbent restart check | worker 0's vote, the pause (`incumbentCutoffDecides`) | a restart decision; the check's probe decisions into the master domain | yes | **proven**: a restart decision removes no point by itself, and the restart runs as at `-j 1` (P2); the probe decisions are cutoff-based (the root probe row of [the pair features](#the-pair-features-next-to-the-capacity-cut)) and are applied on the main thread with the workers parked |
| statistics and steering state | pseudocosts (`syncGlobalPseudoCost`), node, leaf and LP counters, `pruned_treeweight` (under `stats_mx`), the cut-use and globalization phases, the branching-point decision (atomics, a mutex), the node-relaxation counters (`node_recoveries_` and its neighbours are `std::atomic`, `beers/bnb/MipCounters.h`), the parallel capacity-cut counts of the `[async-tree]` line (atomics) | numbers | no | **proven**: they choose what to branch on, which heuristics to run and when to restart, never which points to remove; several counters are read without the lock (`checkLocalLimits`), which affects only those choices |
| warm-start tag of a stolen node | `NodeSearch::installNode` (the node's `LpStartTag`), `BeersLpRoutes::BeersLpRoute::startSerial` | the donor's start tags and a liveness holder into the donor's start store; the recipient matches a tag by payload kind and engine generation, not by store, so a foreign tag can select one of the recipient's own kept starts | no | **proven**: it chooses the starting basis of the node LP only; the LP is solved to its own status whatever the start (the holder is an atomic `shared_ptr` count, `BeersLpStartStore::keep`) |
| dual bound | `updateLowerBound` at pauses and rounds: the minimum over the public queues, the global queue and the bounds of stacks abandoned at a limit; `unsolved_node_lb_` | the reported dual bound | ends the search at the gap tolerance | **proven**: a node's lower bound is valid for every point of `W` in it, and at a pause every worker is parked with its nodes drained into its public queue |
| a worker's global domain proven infeasible | `AsyncTreeSearch::plunge` sets `st.infeasible` | closes the whole tree | yes | **proven**: `G_i` holds only facts satisfied by `W`, so it is infeasible only when `W` is empty, i.e. when some limit is at or below the optimum, and then (P3) records the incumbent |
| parallel root probe (side threads, `bilevel_parallel_root_probe`) | `RootProbe::runParallelPass` (`RootProbe.cpp`), each worker running a `ProbePass`, at the root and inside the serial acceptance | side decisions through a shared bus; proofs globalized against a pristine copy of the master domain at the pass's start, under the pass's cutoff | yes | **proven**: each decision refutes a side for every point of the probe domain, with the decisions it drained before, whose objective is below the cutoff; by induction over the bus order every point of `W` satisfies all of them, as in the serial pass |
| root LP race, PADM lanes, root analytic centre and symmetry tasks | `LpRelaxationRootRace.cpp`, `heuristic_manager.cpp`, `BranchAndBoundData::startAnalyticCenterComputation` / `startSymmetryDetection` and their `finish` counterparts | one LP solution; candidate points through the serial acceptance; the analytic centre | analytic-centre fixing | **proven**: the same results as the serial computations of the table "Tree-side restrictions" (symmetry detection is off under the guard) |

Two points need care; neither is specific to the capacity cut.

* **Temporary node LPs carry a worker.** The fallback LP of an
  all-integer-fixed node (`NodeSearch::branch`) and the recovery LP
  (`recoverWithJointRelaxation`) carry the search's worker, like every
  other worker LP, and a point they find goes to the worker's buffer.
  Without a worker, under the parallel lock such an LP would send the
  point to the serial `addIncumbent` from a worker thread, which writes
  the master domain, the incumbent and the node queue while the other
  workers run: a data race outside every argument here.
* **Mod-k cuts from node-local row pins: not a gap.** The mod-k separator
  reads the LP's own row bounds, which carry the node-local pins of
  row-active branching, and for a row pair one-sided at its lower side a
  pin would become the `<=` side of its mod-k system. That system only
  chooses the weights `w`; the cut is generated from the homogeneous
  aggregation with right-hand side 0 (`HighsModkSeparator.cpp`,
  `foundCut`: `rhs = 0.0` before each `generateCut`) through
  `HighsTransformedLp`'s global slack and column bounds, so it holds at
  every point of the model's rows and global bounds whatever the pins
  are. A census over the gated networks and further interdiction
  instances found no system row whose side differed from the global one;
  the argument, not the census, rules a leak out.

### Separators and propagators on `sd_exact_rows` models

Every component below runs on a model with the exact rows, at `-j 1` and
in every worker. The question for each is whether a global cut or fact can
depend on a node-local bound (a branching bound, a row pin pushed into the
LP by `flushDomain`, a local propagation result).

| component | where | node-local input | global output | why the output is global |
|---|---|---|---|---|
| tableau separator | `HighsTableauSeparator::separateLpSolution` | the node LP's basis and point | cut pool | aggregation of LP rows with slacks, `rhs = 0`, `generateCut` through `HighsTransformedLp` (global slack and column bounds) |
| path separator | `HighsPathSeparator::separateLpSolution` | LP row bounds (pins included) to classify rows as `=`, `<=`, `>=`; the LP point | cut pool | as the tableau separator; the classification only chooses the rows to aggregate |
| mod-k separator | `HighsModkSeparator::separateLpSolution` (the system and its `foundCut` callback) | LP row bounds to set up the GF(k) system that picks the weights | cut pool | the weights only choose the aggregation; the cut is generated with `rhs = 0.0` through `HighsTransformedLp` |
| cMIR, lifted knapsack and mixed covers | `HighsCutGeneration::separateLiftedMixedBinaryCover`, `separateLiftedMixedIntegerCover`, `cmirCutGenerationHeuristic`, `generateCut` | none (they act on the transformed row) | the cut of the calling separator | work on `HighsTransformedLp`'s row, which reads global bounds only; no LP row bound is read (searched) |
| implied-bound cuts | `HighsImplications::separateImpliedBounds` | the LP point | cut pool | cached global implications and the worker's global domain; probing is skipped under the parallel lock |
| clique cuts | `HighsCliqueTable::separateCliques` | the LP point | cut pool | the global clique table; reads the master domain (premise (P0)) |
| complementarity (intersection) cuts | `ComplementarityCuts::separateLpSolution` | at the root, the root LP (local = global); at nodes, the node LP | cut pool | root cuts only at the root evaluation (`root_eval_active_`), node cuts are off by default (`bilevel_compl_node_cuts`); when on, the node-local cut is never pooled and only its companion globalized against the master domain is (`ComplementarityCuts::poolGlobalCut`) |
| bound-product cuts | `ComplementarityCuts::emitBoundProductCuts` | node LP | cut pool | need node cuts (off by default); globalized against the master domain |
| capacity cuts | `SdCapBoundCuts::separateLpSolution` | none (no LP read beyond column counts) | cut pool | `Z` from the worker's incumbent bound, (C3) |
| SD root aggregate, strategy-value cuts | `SdRootAggregate.cpp`, root cuts of the bilevel layer | root only | model rows / cut pool | built at the root on the global domain |
| cut-pool separation | `CutSeparation::separationRound` (`HighsCutPool::separate`) | the LP point | LP rows (selection) | selects existing global cuts |
| domain propagation, complementarity propagation | `VariableDomain`, `VariableDomainComplementarity.cpp` | local domains propagate locally | a worker's global domain | the global domain propagates only over global rows, pools and its own bounds |
| dual proofs, conflicts | `LpRelaxation::computeDualProof`, `LpRelaxation::storeDualInfProof`; `VariableDomain::conflictAnalysis`, `conflictAnalyzeReconvergence` | node LP | conflict cuts | refused when the LP's row bounds differ from the global domain's (`rowBoundsLocallyModified`); conflict analysis returns early on pair models |
| reduced-cost fixing, λ-probe, dual clean-up | `HighsRedcostFixing.cpp`, `LambdaProbe.cpp`, `LambdaCleanup.cpp` | node LP | local domain only | node steps write the local domain; root steps run on the main thread on the master domain |

No zero-half separator exists in this code base. No component turns a
node-local bound into a global cut or fact.

### Nodes moved between workers

A queued node is a list of bound changes and branchings, recorded by the
worker that created it against its copy `G_d`; installed by worker `r`, it
is applied to `G_r`. The region a node stands for is the set of points that
satisfy its changes and the global domain it is installed against. Both
`G_d` and `G_r` hold only facts that every point of `W` satisfies ((P1),
first row of the table), so a point of `W` in the donor's region is in the
recipient's region: moving a node can enlarge or shrink its region only by
points outside `W`. The node's lower bound comes from a relaxation whose
rows, cuts and bounds every point of `W` in the node satisfies, so it is at
most the optimal objective for such a point, and `performBounding` against
a limit above the optimum keeps the node. An open node leaves the queues
only by being installed, bounded or dropped at a limit (then the status is a
limit, not Optimal); at a pause every worker has drained its stack into its
public queue (`plunge`, `drainLiveToPublic`), so the open nodes of the tree
are exactly the nodes of the public queues.

### The parallel round

Write `F(t)` for everything in force at time `t`: the master domain, every
`G_i`, every cut and conflict pool, the clique table and the implications.
Order the events of the parallel search by time (each fact enters a pool or
a domain at one instant; a pause and a barrier round are a single
main-thread step with no worker running). The induction of Lemma 2 runs
over this order: an event of worker `i` reads a subset of `F(t)` (its `G_i`,
its pools, the master pools registered with `G_i`, the shared clique table
and implications) together with its node's local changes; by (P1) the facts
it adds to `F` hold at every point of `W`, and its node-local facts hold at
every point of `W` in that node. So no event removes a point of `W` from
the open nodes while every limit used is above the optimum, and a point of
`W` stays in an open node (installed in some worker's search, in a live or
public queue, or in the global queue). The two ways the asynchronous loop
ends naturally (every entered worker idle with every public queue empty; an
infeasible `G_i` or master domain) and the barrier loop's (an empty global
queue; an infeasible domain) then need some limit at or below the optimum,
and (P3) puts a point within the tolerances of the optimum, up to its
tolerance-sized window, into the final incumbent. A restart ends the round as in the Theorem: the pause or the
barrier round has synced the domains, pools and solutions before it, the
facts a worker had not yet synced are lost (a weaker `B_{k+1}`, which the
Theorem allows), and the round after the restart starts from `B_{k+1}`
with the tracked set the Theorem constructs. The pre-phase of the
asynchronous loop (one worker, until the frontier gate opens) is the serial
round loop. Hence the Theorem, and with it the solver's usual guarantee,
holds at every thread count.

## Proof status and assumptions

* **Proven, under (A1)-(A5):** [the combinations of dual bounds](#the-combinations-the-code-builds),
  [steps (i)-(iv)](#the-capacity-bound-step-i-is-a-downward-operator-steps-ii-iv-are-universal),
  and the capacity cut next to [the solver's reductions](#the-capacity-cut-composed-with-the-solvers-reductions)
  (the Theorem: the solver's usual guarantee), [the pair features](#the-pair-features-next-to-the-capacity-cut)
  and [the parallel tree](#the-parallel-tree-next-to-the-capacity-cut).
* **Switched off, not proven:** what [the guard](#the-capacity-cut-guard) lists.

Assumptions, none re-proven here:

* (A1) exact arithmetic; HiGHS's tolerances are not modelled.
* (A2) HiGHS's presolve contract: each (V) reduction keeps every point of
  the model it reads, and each (P) reduction keeps an optimal point.
* (A3) the single-rule certificates of C1.a-C1.f as stated in
  `ll_presolve.h` and [ll_presolve_spec.md](ll_presolve_spec.md).
* (A4) a restart presolve drops no constraint of the model rows when the
  cut rows leave the matrix: the model after the restart, without its cut
  rows, represents no point the model before it excluded. Shown for the
  guarded models at the sites a reading of Presolver finds: a cut row never
  becomes an equation (the implied-equation conversion is off under the
  guard, and the parallel-row reduction skips a cut-row candidate; the
  complementarity-row pins never sit on a cut row), so
  `equalityRowAddition`, `sparsify`, `removeDependentEquations` and the
  doubleton and singleton substitutions never use one as a pivot; a cut row
  may tighten a model row (a parallel-row merge into a model-row
  candidate), which only shrinks the model; implied column bounds from a
  cut row never make a column implied free (`useImplBound` in
  `Presolver::updateColImpliedBounds`), and explicit bounds from it stay.
  That no other rule lets a cut row remove or loosen a model row rests on
  that reading, not on an audit of every rule.
* (A5) the list of [tree-side restrictions](#tree-side-restrictions), the
  [pair inventory](#the-pair-features-next-to-the-capacity-cut) and the
  [channels of the parallel tree](#p1-the-channels) are complete: they were
  assembled from the main components and the code paths that write bounds,
  cuts or prunes, not by tracing every call site.

## Controls, reports and tests

### Controls

Verdicts and reasons are in [solver_options.md](solver_options.md).

| control | default | role here |
|---|---|---|
| `bilevel_sd_exact_row` | on | builds the exact strong-duality rows |
| `bilevel_sd_capacity_bounds` | on | publishes the capacity links (needs `bilevel_sd_exact_row`); off: no links, no separator, no guard |
| `bilevel_derived_dual_bounds` | on | the closed form, one source of the dual boxes |
| `bilevel_ll_dominated_bounds` | on | C1.d, which runs next to the capacity bound |
| `bilevel_ll_block_basis` | on | C1.f, whose dual vector meets the capacity bound |
| `bilevel_strategy_value_cuts` | off | the shield-point minorants as root rows |
| `bilevel_presolve_compl_redundancy` | on | C5; off under the guard whatever its value |
| `BEERS_SD_CAPBOUND_DEBUG` | off | prints the refusal, the remap survival counts and each emission |
| `BEERS_SD_CAPBOUND_MUT` | 1 | scales the emitted bound; below 1 deliberately unsound, testing only |
| `BEERS_SDTEST_*` | unset | probes of `beers-test-sd-bound` |

There is no option for the guard.

### What the run reports

- Default view, when the rows are built: `Detected implied-binary leader
  with bounded follower duals: adding the exact strong-duality rows (N
  linking vars, P products, complementarity kept)`, or `declared-binary`.
- `-V`: `[sd-exact] not built: ...` with the reason (the first linking
  column without an answer and which leg of the implied source refused, or
  the follower row whose dual has no finite box);
  `[sd-capbound-lazy] published N links (Lambda=L)`, or `[sd-capbound-lazy]
  declined: leader objective has own (cu) terms, ...`;
  `[sd-capbound-guard] on: presolve without existence-based reductions (C5
  pair release off), symmetry detection off` at the first setup; and, at `-j >= 2`, the
  `[async-tree]` line with `capcuts-parallel` (capacity cuts added under
  the parallel lock) and `capcuts-side-workers` (those added by a worker
  other than worker 0).
- The solving report's separator table has the row `SD capacity bound`
  (cuts separated over all workers).
- `BEERS_SD_CAPBOUND_DEBUG`: `[sd-capbound] REFUSED: model has N columns
  but the links were published/remapped against M -- separator disabled
  for this solve`,
  `[sd-capbound-remap] k/n links survive presolve (...)` and
  `[sd-capbound-lazy] Z=... lambda=... -> N tightened McCormick rows`.

### Tests

| test | what it pins |
|---|---|
| `beers_unit_sd_bound_tree25`, `beers_unit_sd_bound_rndgraph25` (`TestSdBound.cpp`) | strong duality (primal = dual) and the validity of `M_v` at sampled leader points of the two vendored gated networks; the probes `BEERS_SDTEST_MCAP` (smallest uniform cap that still passes: how loose `W(R(v))` is), `BEERS_SDTEST_ZPAYOFF` (`sum_v 1/M_v` for the reachability against the capacity bound at a given `Z`), `BEERS_SDTEST_CAPBOUND` / `_CAPSCALE` (the capacity bound in its per-sample form, scalable for mutation) |
| `beers_unit_gated_network_structure` | `detect`: one model per accepted structure, one per refusal condition |
| `beers_unit_sd_bruteforce`, `_cont`, `_twobud` (`TestSdBruteForce.cpp`) | the rows never cut off the brute-forced optimum; the certificate fires on a continuous leader (no declared-type check) and on nested integer budgets. The instance is easy (the run solves it at 0 nodes without the rows), so this is a soundness guard, not evidence that the rows help |
| `beers_unit_sd_cert_refusal_*` (`TestSdCertRefusal.cpp`) | one test per certificate leg ([above](#binarization-certificate-the-guards-and-their-counterexamples)) |
| `beers_sd_exact_tree25`, `beers_sd_exact_rndgraph25` | end to end: the rows prove optimality within the limit, which the run without them does not |
| `beers_synth_sdcover_*`, `beers_tree25_*_sd_exact_*`, `beers_K5050W12.KNP_*_sd_exact_*` | which binarity source and which dual box answers, the coverage counterexample, the option-off arms |
| `beers_synth_block_reach`, `beers_synth_block_capacity` | C1.f next to the reachability bound (6 against 2) and with published capacity links |
| `beers_synth_gatebud_clean`, `_attract`, `_forced`, `_lb` | the idle-column conditions of `detect` |
| `beers_synth_sdjoint`, `_capcuts`, `_capmut0.1` | every representative source fires on one model (optimum 0.5 by brute force); capacity cuts are separated; at a tenth of the bound the run proves the wrong optimum 1, so the case reaches the cut (on this instance only factors up to 0.2 bite: a too-small bound shows only when the cut removes the optimum before an incumbent holds it) |
| `beers_sd_capacity_guard_tree25`, `_nolinks`; `beers_synth_sd_capguard_lplp_guard_on`, `_guard_off` | the guard is on exactly where links are published, and its effect on the presolved size |
| `beers_synth_sd_capguard_lplp_c5_guarded`, `_c5_runs`; `beers_synth_sd_capguard_c5_miplp_guarded`, `_runs` | C5 is never called under the guard, also in a restart presolve where it runs without the guard (no model is known on which it releases a pair there), and is called without the links |
| `beers_sd_capbound_async_j2_rndgraph50_012_lplp`, `_miplp`, `_capoff` | at `-j 2` a worker other than the main thread separates capacity cuts with its own incumbent bound (the channel "capacity cuts in a worker"); the frontier gate opens in the deterministic serial pre-phase, so the asynchronous tree runs every time; the control requires both counts to be 0 |

#### Why the SD-bound test instances are vendored

`tree-25_1-3-3_001` and `rndgraph-25_1-3-3_002` are vendored (about 6 KB).
Read from an external BOBILib checkout, these tests would vanish on a
machine without it, and the only remaining coverage of the rows would be
`beers_unit_sd_bruteforce`, an instance the solver closes at the root
without them.

## Evidence

The validity panels behind the proofs; the instruments are not part of the
code base.

* **Harness.** A dump of the follower LP after the bilevel presolve, the
  final dual column box and the capacity links, checked with the penalty
  characterisation at sampled leader points (`Z = phi(x)` for the capacity
  cut). Multiplying every finite dual bound by 0.7 produces violations on
  15 of the 20 census instances with checkable points and on both synthetic
  instances tried, so the check bites. On the 18 models of the curated
  subset where two or more representative sources fire and 4
  closed-form-only ones, 30 leader points each:
  0 violations. Switching each source off (`bilevel_sd_capacity_bounds`,
  `bilevel_ll_dominated_bounds`, `bilevel_sd_exact_row`,
  `bilevel_derived_dual_bounds`) gives the same optimum wherever two arms
  solve, and no arm's primal bound beats another arm's dual bound.
* **Brute force.** 300 generated gated networks (capacity cuts emitted on
  115, every source together on 57, `synth_sdjoint` among them) and 300
  knapsack interdictions with closed-form rows and C1.d pins: every optimum
  equals the brute force, 0 harness violations. 700 small gated networks
  in both relaxations with the pairs registered, 300 more with every heuristic off, and 24 runs at
  `-j 2`: every optimum equal. With `detect` accepting idle columns at a
  positive value, 8 of 150 optima are wrong with the capacity cut on and
  right with it off: the gap of step (iv) that the idle-column conditions
  close.
* **Mutation.** `BEERS_SD_CAPBOUND_MUT` bites at 0.7 and 0.5. At 0.5 the
  brute-force panel returns a wrong optimum on 23 of 164 instances with
  the heuristics on and on 10 of 164 with them off, so the heuristics do
  not mask the cut, and the panel, not the single `_capmut0.1` control, is
  the instrument with power.
* **C5 next to the links.** Unguarded, C5 releases no pair next to the
  links in any run examined: the network-interdiction/inter-fire instances
  in either relaxation, restarts included; `synth_sd_capguard_c5`, a
  generated network with a decoupled follower block that gives C5 columns
  to release, at seeds 0-199 under mip-lp (with and without the
  heuristics and the root dual bounds) and under lp-lp, 49 of these runs
  calling C5 in a restart presolve; and the seven vendored models with
  links at seeds 0-9 in both relaxations, with and without the heuristics
  (1080 runs). The guard does not rest on these runs: it stays because
  nothing proves that a release keeps an optimum with a representative
  dual.
* **Parallel tree.** All network-interdiction/inter-fire instances in both
  relaxations at `-j 4`, also with seeds 1-4 on the twelve largest trees
  and with the frontier gate forced open (so the
  asynchronous tree runs wherever the root does not close the tree): every
  finished run reports the `-j 1` optimum.

## Variants not kept

- The capacity bound built eagerly into the static rows from a
  hand-supplied incumbent: dominated by the lazy separator and unsafe when
  `Z` undershoots
  ([measured_negatives.md](measured_negatives.md#opt-in-paths-without-measured-value-third-set)).
- A separate builder for the structural case without the pairs, two
  McCormick rows per product, and coverage asked of the reachability bound
  instead of implied binarity
  ([measured_negatives.md](measured_negatives.md#exact-strong-duality-rows-forms-tried)).
- The strategy-value cuts as a default
  ([measured_negatives.md](measured_negatives.md#strategy-value-root-cuts-as-a-default)).
- A form of C5 restricted to dual-block helpers and absorbers, which might
  compose with the capacity cut: not worked out ([C5](#the-pair-features-next-to-the-capacity-cut)).
