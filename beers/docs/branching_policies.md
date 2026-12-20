# Complementarity branching policies

How to add a new rule for choosing **which complementarity pair to branch on**, worked
through on one example: *branch on the violated pair with the smallest index*.

The interface and registry live in
[`beers/bnb/ComplementarityBranching.h`](../bnb/ComplementarityBranching.h);
its header comment is the reference, and this page is the walkthrough. Integer branching
is not affected: it is upstream HiGHS code, and pair branching only runs at a node where
no integer column was selected.

---

## 1. What a policy does, and what it does not

At a node where every integer is integral but some complementarity pairs are violated,
`NodeSearch::branch()` calls the **engine** (`NodeSearch::complementarityBranch`). The
engine:

0. asks the **branching-point strategy** which point to build the candidates from: the
   node LP point, or another point of the node LP's optimal face (section 7);
1. asks the node relaxation for the ranking lambda (`branchingDuals`; the default
   relaxation runs λ-cleanup), which may prune the node or find an incumbent;
2. builds the list of **candidates** at that point: every pair that fails the leaf test
   `min(|s|, |λ|) > feastol` *and* whose primal-side child would strictly tighten the
   local domain (flipping the pin side where only the other side tightens);
3. builds the list of **promoted** pairs: open pairs that root probing found valuable,
   offered only next to at least one candidate;
4. asks the **policy** to pick one entry from one of the two lists;
5. carries out the branch: sets the bound change, the sibling child (`λ := 0`) and the
   branching points the pseudocosts learn from.

The policy only does step 4 (the strategy only step 0). It returns an **index**, never a bound change. So it can't
create a child that changes nothing, can't drop a violated pair, and can't produce an
unsound disjunction. Those guarantees stay with the engine.

If the policy returns nothing usable (it abstains, or the index is out of range) while
candidates exist, the engine branches on the max-product candidate anyway. A broken
policy can make the search slow, but it can't make it wrong.

## 2. What a policy sees

`select()` receives a read-only `ComplBranchContext`:

| Field | Meaning |
|---|---|
| `candidates` | Violated, branchable pairs, in ascending `pair_index` order. Never empty when `select()` is called. |
| `promoted` | Probe-promoted open pairs, best first. Usually empty. |
| `cleaned_dual` | λ-cleanup's canonical duals, indexed by `pair_index`; `nullptr` unless cleanup ran at this node. |
| `pseudocost` | This search's pseudocosts (`nullptr` in unit tests). |
| `localdom` | This search's local domain (`nullptr` in unit tests). |
| `depth` | Branching depth of the node. |
| `feastol` | The tolerance the candidate filter used. |
| `point` | The column values the candidates were built from (`nullptr` in unit tests). |
| `strategy_point` | `point` is the branching-point strategy's point, not the node LP point. Always `false` with strategy `node`. |

Each `ComplBranchCandidate` carries:
- `pair_index`: the flat pair index. Column pairs come first (`[0, #column pairs)`), then
  row pairs.
- `value`: a `ComplementarityPairValue` with the primal and dual values clamped to the
  local domain, the violation, and the pin the engine will impose.
- `pin_flipped`: whether the engine flipped the pin side.
- The local bounds of the primal side (column or row) and of the dual column.

**Stay inside the context.** Its `const` is shallow: `VariableDomain` and `HighsPseudocost`
hold pointers back into the solver. Reaching the global domain, the incumbent or the
pools through them is outside the contract. In the parallel tree it is also an
unsynchronised read of state other workers write.

## 3. The example: smallest index first

The policy scans the candidates and returns the one with the smallest `pair_index`.
Because candidates already arrive in index order this is always entry 0, but the loop
does not rely on that, so the rule keeps its meaning if the order ever changes.
The branching-policy interface lives in namespace `beers::bnb`; the example opens it
with a using-directive.

```cpp
#include "beers/bnb/ComplementarityBranching.h"

using namespace beers::bnb;

class SmallestIndexPolicy : public ComplementarityBranchingPolicy {
 public:
  const char* name() const override { return "smallest-index"; }

  ComplBranchSelection select(
      const ComplBranchContext& ctx) override {
    ComplBranchSelection sel;  // empty = abstain
    for (size_t k = 0; k < ctx.candidates.size(); ++k) {
      const HighsInt pair = ctx.candidates[k].pair_index;
      if (sel.empty() || pair < ctx.candidates[(size_t)sel.index].pair_index) {
        sel.source = ComplBranchSelection::Source::kViolated;
        sel.index = (HighsInt)k;
        sel.score = -(double)pair;  // diagnostic only (BEERS_BRANCH_TRACE)
      }
    }
    return sel;
  }
};

const ComplementarityBranchingPolicyRegistrar kSmallestIndexRegistrar(
    "smallest-index", "branch on the violated pair with the smallest index",
    [] {
      return std::unique_ptr<ComplementarityBranchingPolicy>(
          new SmallestIndexPolicy());
    });
```

This exact code is compiled and run by `beers/check/TestComplementarityBranching.cpp`
(between the `[doc-example-begin]` / `[doc-example-end]` markers, test case
`compl-branching-doc-example-smallest-index`). If you change one, change the other.

Notes on the example:
- **`score`** is only printed by `BEERS_BRANCH_TRACE`; the engine never reads it.
- **No promotion.** The built-in rules end with `complBranchPromote(ctx, sel)`, which
  swaps a non-empty selection for the first promoted pair. A custom rule only promotes if
  it calls that stage itself. Add `complBranchPromote(ctx, sel);` before `return sel;` to
  get the built-ins' behaviour.
- **Reusable stages.** `complBranchArgmax` (with a scorer such as
  `complBranchScoreProduct`), `complBranchCleanupRerank` and `complBranchPromote` are
  public, so a rule can be "built-in X with a different scorer" in a few lines.
  `ComplBranchingScoredPolicy` composes them.
- **State.** A policy object may keep state (counters, per-pair history). One instance
  exists per `NodeSearch`, which means per worker and per heuristic dive. It is created
  on the first pair branch and discarded on every restart, because restarts re-presolve
  and renumber pairs. It is never shared between threads, so its own members need no
  locking.

## 4. Registering it

A rule becomes selectable once it is in the registry under a name. There are two ways.

### a) From application code (out of tree)

Link against `libbeers` and register before `Highs::run()`, with either the static
`ComplementarityBranchingPolicyRegistrar` shown above or an explicit call:

```cpp
ComplementarityBranchingPolicyRegistry::registerPolicy(
    "smallest-index", "branch on the violated pair with the smallest index",
    [] { return std::unique_ptr<ComplementarityBranchingPolicy>(
             new SmallestIndexPolicy()); });
```

Names are case-insensitive and surrounding spaces are ignored: `Highs::setOptionValue`
lowercases string option values, so the registry normalises names the same way.
`"Smallest-Index"` and `"smallest-index"` are one name.

`registerPolicy` returns `false` and changes nothing for an empty name, an empty factory,
or a name already taken (in any case). The four built-ins can't be replaced. A factory must not return
`nullptr`; if it does, the engine warns and uses the int rule's built-in.

### b) As a built-in of the library (in tree, so `beers` can use it)

The stock `beers` binary only knows the rules compiled into it. To ship the rule,
add the class to `beers/bnb/ComplementarityBranching.{h,cpp}` and one entry next to
the four existing ones in `registry()` in the .cpp:

```cpp
r->entries["smallest-index"] = {
    "branch on the violated pair with the smallest index",
    [] { return std::unique_ptr<ComplementarityBranchingPolicy>(
             new SmallestIndexPolicy()); },
    /*seeds_pseudocost_from_probe=*/false};
```

Prefer this over a static registrar object inside the library: when `libbeers` is built
as a static library, the linker drops an object file that nothing references, and a
registrar in it would never run. The `registry()` table cannot be dropped.

Neither way touches `NodeSearch`.

## 5. Selecting it

```cpp
highs.setOptionValue("bilevel_complementarity_branching_policy", "smallest-index");
```

```bash
beers -i model -o bilevel_complementarity_branching_policy=smallest-index
```

- **Empty value (the default):** `max-product`. (Setting the integer option
  `mip_complementarity_branching_rule` stops the run with an error that names this
  option and the four built-ins it numbered 0–3.)
- **Unknown name:** a warning at MIP set-up, once per solve, then `max-product` is used.
- **Checking it took effect:** with `-V`, the `[config]` line prints the resolved
  `policy=`.

`seeds_pseudocost_from_probe` (the last argument of `registerPolicy`) asks the root
probe to warm-start the pseudocosts, as the built-in `probe` rule does. Only set it for
a rule that reads `ctx.pseudocost`.

## 6. Testing a new rule

- **Unit level.** Build a candidate list by hand, wrap it in a
  `ComplBranchContext`, call `select()` and check the index. The `colCand` and
  `rowCand` helpers in `TestComplementarityBranching.cpp` do this.
- **End to end.** Solve a small pair model with the rule selected and compare against an
  optimum enumerated over all pair sides (`enumerateOptimum` in the same file). A rule
  can change the tree, never the optimum.
- **Effect on the tree.** `beers/check/compl_branching_ab.sh <binary> <outdir>` runs
  the vendored benchmark instances for every built-in rule and writes one summary line
  per run (nodes, bounds, a hash of the decision trace). With `EXTRA_POLICY=1` it also
  runs each rule by name through `bilevel_complementarity_branching_policy`; add your rule's
  name to that loop (the `-b` flag only knows the four built-ins) to compare it against
  them. Run with `BEERS_BRANCH_TRACE=1` to see every pair decision.

## 7. Branching-point strategies

The node LP returns one vertex of its optimal face, and on pair models which vertex is
pivot-order luck. A **branching-point strategy** (`ComplementarityBranchingPointStrategy`
in the same header) may replace it, for branching only, by another point. Strategy and
policy are selected independently, so any strategy composes with any policy:

```bash
beers -i model -o bilevel_complementarity_branching_point=face \
               -o bilevel_complementarity_branching_policy=smallest-index
```

| Strategy | Point | λ-cleanup while the point is used |
|---|---|---|
| `node` | the node LP point; no auxiliary LP | ordinary |
| `face` | the face-canonical point at every pair-branching node with an Optimal node LP outside heuristic dives | skipped |
| `auto` | decides once per solve, on the root LP before the root separation loop, between `node` and `face`; `node` on a model with integer columns | skipped when on |

The option `bilevel_complementarity_branching_point` is empty by default, which means `auto`. The `literature` preset sets it to `node` so paper 1 does not use the Beers face-canonical selector.
[solver_options.md](solver_options.md) lists the selector's rules (constants). With `node`, every policy receives exactly the
inputs it would receive without a strategy.

**When `auto` decides.** Once, on the root LP, after the heuristics on the first root LP
and before the root separation loop, in the strategy's root hook (`root()`, below). The
decision holds for the rest of the solve; a restart re-enters the root and keeps it. Nothing
in the tree decides: a root LP that is not Optimal at the hook gives `node`, and a sub-MIP,
whose root does not call the hook, branches on the node point.

**Node relaxations.** The face point is the minimiser of a face LP over the joint LP, so a
node gives one only where its node relaxation returns the joint LP (`NodeRelaxation::jointLp`).
The default node relaxation does at every node. Another one (`bilevel_node_relaxation`) is
built only after the root and may return no joint LP at some or all nodes, so the root hook
gets no LP service under it: `auto` chooses `node` and `face` records no face point, and the
root keeps its complementarity cuts (`complementarityBranchingPointRoot`). With `face`, the
tree nodes where such a relaxation returns the joint LP still branch on the face point.

**When `auto` chooses `face`.** All of: the model has no integer columns, row pairs, no free
column, at least two coupled follower rows (row pairs with at least three nonzeros), a finite
bound on both sides of every pair's dual column in the global domain, an Optimal root LP, an
incumbent, and at least 30 violated pairs at the canonical point of the root LP. No
input depends on which optimal vertex the LP returned: the gates read the model and the bounds presolve and propagation derived for it, and
the canonical point minimises a fixed objective over the
optimal face, which any optimal dual identifies in full. The vertex's own violated pairs are
logged but not used. On multidimensional knapsack interdiction the vertex's count moves with
the vertex the LP returns while the canonical count stays put (OR5x500-0.25_8.dat-50: 163 to
238 at the vertex against 182 to 185 at the canonical point over five seeds; OR30x250-0.50
instances: canonical to vertex ratios from 0.96 to 1.12 between the seeds of one instance), and a run's tree with `face` on
does not follow that ratio, so a test on the ratio decides by the LP's pivot path.

The integer condition reads the column types of the presolved model at the root and counts
every column that is not continuous: implied-integer columns that presolve detected count,
and an implied-binary leader column is already declared integer there (also under
`-r lp-lp`). On a model
with integer columns the tree branches on an integer column first and on a pair only where
none is fractional, so the face point is used at few nodes, and there is no reason to take
the root complementarity cuts off for it. On the 434 set under `-r mip-lp`, a decision taken
at the first pair branching chose `node` on every one of the 171 models with integer columns
that reached one. Network interdiction under `-r lp-lp` (implied-binary leader columns) and
every model under `-r mip-lp` with an integer leader branch on the node point and keep the
root cuts.

The bounded-dual condition separates the two kinds of models on which `face` was measured.
Where a pair dual has no finite bound (the general bilevel models derived from MIPLIB: ic97,
p0548, pg5, p2756), the face extends along dual directions the LP leaves open; the
face objective sets those duals to zero, so the canonical point resolves pairs the vertex
violates rather than exposing new ones, and `face` then ranks a nearly complementary point
without the λ-cleanup and loses. Where every pair dual is boxed (multidimensional knapsack
interdiction: the derived dual bounds box the link duals, propagation through stationarity the
knapsack-row duals), it wins. The coupled-row condition keeps `face` off knapsack
interdiction, whose duals are boxed too: with one follower knapsack row the face rule loses.

The condition reads the domain, not the LP's column bounds, and on the measured models where
`auto` chooses `face` it is true of the set the face LP optimises over. It counts a pair dual
as unbounded when one of its bounds in the domain is infinite. The face LP takes the LP's
column bounds (`LpRelaxation::faceCanonicalPoint`), and until the first restart the LP keeps
every side of a pair dual that is infinite in the model infinite, whatever the domain derived
for it (`LpRelaxation::keepModelFreeSides`); after a restart it takes the domain's bounds. On
multidimensional knapsack interdiction the domain boxes every pair dual while the LP's column
bounds leave many of them free on one side: on all 323 OR instances (`-r lp-lp`) on which
`auto` chooses `face`, the domain count is 0 and the count on the LP's column bounds is
between 102 and 529, so the LP's column bounds cannot serve as the test. On the measured
instances the sides are free in the LP only as column bounds: the LP's rows bound them. On
10 OR instances (9 of which get `face`) and 3 knapsack interdiction instances (which get
`node`), at seed 0 on the root LP before and after root separation, with every such side
maximised over the LP polytope and over its optimal face, each of the 101 to 509 sides per
instance is implied by the LP, with the LP's maximum of the dual at most 65 % of the domain's
bound on the polytope and at most 25 % of it on the optimal face; the root LP value, the face
LP's objective, the canonical point (difference at most 3e-13) and its count of violated
pairs are the same with the domain's bounds passed to the LP. The domain's bounds come from
propagation through the model's rows; on some instances they are tighter than propagation
without the cutoff gives, and those do not bind in the LP either. So on these instances the
face LP optimises over the same set with the LP's column bounds as with the domain's, which
is the change a restart makes to these columns, and a finite domain bound on every pair dual
implies a face bounded in the pair duals: there the condition acts as a sufficient test. It
is not a necessary one: on lseu-0.900000 the domain leaves 152 pair duals unbounded and the
LP bounds all of them, on the polytope and on the optimal face (its canonical point violates
12 pairs, so the count condition keeps `face` off there as well), while on ic97, p0548, pg5
and p2756 every pair dual the domain leaves unbounded is unbounded on the LP's optimal face.
Domain bounds at a later restart (tighter cutoff-dependent bounds under a better incumbent)
and bounds that a node's local domain derives on pair duals are not covered by the
measurement (issue #676).

The incumbent condition is there because
`face` skips the λ-cleanup and with it the overlay incumbent of a node whose cleaned duals
resolve every pair; on models whose incumbents come from that overlay, `face` without an
incumbent finds none. "An incumbent" is read as a finite upper limit, so an objective cutoff
set by the user counts as one. The decision is taken once per solve: an incumbent found later
does not turn `face` on. So a model whose root heuristics on the first root LP find nothing
branches on the node point for the whole solve, even if the overlay delivers an incumbent at
the first branching node, and on models whose root heuristics succeed only on some seeds the
choice varies with the seed. Deferring the decision until an incumbent exists is the
alternative; it is not measured.

**No root cuts under the face point.** While the face point is in use (`face`, or `auto`
when it chose it; `ComplBranchPointSolveState::face_point`), the root separation loop of the
main solve separates no complementarity intersection cuts. A sub-MIP does not run the root
hook: with `face` it keeps its root complementarity cuts and still branches on the face
point (with `auto` it branches on the node point). Under a node relaxation other than the
default, no face point is recorded and the root keeps its cuts (above). With the face point in
use, the root behaves as with `-C none`:
the separator returns at the root, a violated pair does not keep the loop open, and the
root cut lane keeps the loop's 25-round stall limit and its bound-stall exit
(`BranchAndBoundData::rootComplementarityCuts`). The other separators run as before. The
reason (issue #435): on the dual-degenerate root LPs of multidimensional knapsack
interdiction, each intersection cut removes the returned vertex and leaves the bound
unchanged, and the re-solve moves to another vertex of the same optimal face. The cuts stay
tight on that face, so cut ageing does not remove them, and they stay in the LP and the pool
for the whole tree. Every node's optimal face, and with it the canonical point, then depends
on the vertex the root LP returned, and the trees split into seed-dependent modes
(OR5x250-0.25_1 with λ-probing off: 151,556 nodes on every seed without the cuts, 236k to
641k with them). Without the cuts the canonical point is a function of the face again. With
`node` the cuts cost about 4 %: its ranking does not depend on the shape of the face. That
is why `auto` decides before the root separation loop.

Measured on one binary (prototype panel: the 71 OR instances on which `auto` chooses `face`,
seeds 0 to 2, 120 s, `-r lp-lp`, one thread; shifted geometric mean of the seconds over the
runs some arm solves, geometric mean of the nodes over the runs every arm solves, geometric
mean of the final gap over the runs no arm solves):

| arm | seconds | nodes | final gap |
|---|---|---|---|
| `face` with root cuts | 2.99 | 608 | 18.35 % |
| `face`, `-C none` | 2.37 (0.79) | 492 | 16.29 % |
| `node` with root cuts | 3.20 (1.07) | 678 | 18.69 % |
| `node`, `-C none` | 3.08 | 684 | 18.47 % |
| decision before root separation, no root cuts under `face` (the rule) | 2.37 (0.79) | 507 | 16.28 % |

On the OR instances under `-r lp-lp` (810, of which 531 branch), the decision on the root LP
equals one taken at the first pair branching on 526; five tiny OR5x100-0.50 instances get
`node` on the root LP and `face` at the first branching.

Node cuts (`bilevel_compl_node_cuts`, off by default) are not changed by the face point. The
argument above applies to any cut that stays tight on a degenerate face, but node cuts are
an explicit opt-in whose effect with the face point was not measured, and a node cut acts
only on the subtree it was separated in unless it is globalized.

The measurements of the selector and of its variants not kept are in [measured_negatives.md](measured_negatives.md#face-canonical-branching-point-selector-variants-not-kept); ctests
`beers_branching_point_auto_no_incumbent`, `beers_branching_point_auto_incumbent`,
`beers_branching_point_auto_unbounded_duals`, `beers_branching_point_auto_integer_columns`
(the integer condition, with `beers_branching_point_face_no_root_cuts` as its control), and
for the root cuts
`beers_branching_point_face_no_root_cuts` with its control
`beers_branching_point_node_root_cuts`.

**What the strategy decides and what it does not.** `root()` runs on the root LP before the
root separation loop and may record a per-solve decision (for `auto`, its choice; for
`face`, that the face point is in use). `prepare()` returns a point (or none)
and the cleanup behaviour for it (`kRun`, `kSkip`). The engine keeps the
rest:

- It ignores an unusable point (wrong size, a non-finite entry) and builds the candidates
  from the node point.
- A point the strategy reports as resolving every pair is tried as an incumbent:
  `complementarityFeasible` on the point, then `addIncumbent`, which certifies it in the
  original space. If the node bound then reaches the incumbent the engine prunes the node by
  bound; otherwise it branches from the node point.
- Candidates built from a strategy point pass the same leaf test and the same
  strict-tightening guards (with the side-aware pin flip). Each child pair is therefore
  still the original disjunction {primal side pinned at its reference} or {dual := 0}. If
  none is branchable there, the engine rebuilds the candidates from the node point and drops
  the cleanup ranking.
- Rejected-leaf branching always evaluates its pairs at the node point. They
  are the pairs the original-space check rejected at that point, and a strategy point was
  never checked in the original space. A rejected leaf may still branch on strategy-point
  candidates when the strategy point violates pairs: every such pair is a valid dichotomy.
- If the auxiliary solve fails (not Optimal, iteration or time limit, objective check
  failed), the strategy proposes no point and the node takes the ordinary path.

The strategy reaches the LP only through `ComplBranchPointLp`, which the engine
implements over the node relaxation's joint LP (`JointLpPointService`,
`LpRelaxation::faceCanonicalPoint`). A node relaxation without a joint LP
([node_relaxation.md](node_relaxation.md)) gives the strategy no LP service, and the strategy
proposes the node point. The face
LP is an LP on its own solver object built with the MIP's node-LP engine options (`BeersObjectLp::setUpRouted`). Every solve carries the MIP's remaining time, the
relaxation's remaining work deadline and an iteration limit (20000,
a constant passed through `ComplBranchPointLp::faceOptimum`). On `highs` it is hinted so that the backend's Beers LP cleanup lane may answer it.

**The face-canonical point and its tolerances.** The face is identified from the node LP's
approximate duals: every column whose reduced cost exceeds the dual tolerance 1e-7 in
absolute value is fixed at its value, every row whose dual exceeds it is fixed at its
activity, integer columns stay fixed. The face LP minimises a hashed generic objective (pair
duals pushed towards their finite bound, 1e-3 times a hashed weight on
every column; both constants) over those bounds. Its point is accepted only if it solved Optimal and its
node objective is at most `obj0 + 1e-6 (1 + |obj0|)`. Generic weights make ties on the face
unlikely but do not guarantee a unique minimiser. The point is unique only up to the face
identification (a reduced cost near the tolerance may put a column in or out of the face) and up to
the LP tolerances. A temporary invariance check (an instrument the solver does not keep) measured what is achieved: it re-solved every
face LP cold, from a slack basis, and recorded the largest relative point difference and
objective difference between the warm and cold solves in the `[face-canon]` summary
(`BEERS_FACE_CANON_STATS=1`). Measured with it: OR10x250-0.50_2.dat-50
2388 face LPs and OR10x500-0.50_6.dat-0 47, all accepted cold as well, largest relative
point difference 5.35e-12 and face-objective difference 1.16e-14 (native face LP:
1.61e-12 and 5.26e-14); the check left the trees unchanged. This measures agreement within
the identified face, not uniqueness.

**Writing one.** Register a factory with `ComplementarityBranchingPointRegistry::
registerStrategy(name, description, factory)` (same naming rules as policies; the built-ins
cannot be replaced) and select it by name. One instance exists per `NodeSearch`, alongside
the policy. The root hook `root()` is optional (the default does nothing) and runs on an
instance the engine creates for that call, with the root LP as the context's point and LP
service (no LP service under a node relaxation other than the default) and the global domain; a strategy that branches on a point of the optimal face sets
`ctx.solve_state.face_point` there to take the root's complementarity cuts off. A strategy's
per-solve state belongs in `ctx.solve_state`, which every search of
the solve shares. The searches of the parallel tree (the default at `-j >= 2`) run
concurrently, so a strategy reads and writes that state only while holding
`ctx.solve_state.mutex`. The built-in `auto` takes its decision under it, at the root, and
its `prepare()` only reads it. Statistics are the engine's: `outcome()` is informative only, and the face-LP counters are
tallied per node and summed per solve (`BranchAndBoundData::compl_branch_point_stats_`). `beers/check/TestComplementarityBranching.cpp` (`compl-branching-point-*`)
wraps the built-ins to check activation, the root hook (`compl-branching-point-root-hook`),
the point the policy sees, and the fallbacks: a
wrong-size point, a non-finite point, a false "resolves every pair" claim and a failing
(unbounded) face LP.

## 8. Backlog

Not built or measured.

- **Pseudocosts for row pairs.** Row-active branches carry no pseudocost
  history: the `pseudocost` and `probe` rules score a row pair by max-product
  (`complBranchScorePseudocost` in `ComplementarityBranching.cpp`), and
  the pseudocost store is indexed by columns.
