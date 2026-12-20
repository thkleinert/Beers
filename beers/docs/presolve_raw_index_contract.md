# The raw-index / presolve-off contract

Every bilevel publisher is remapped through presolve or read only from the
original model through the postsolve map, and every consumer refuses on a
column-space mismatch; `KktModel::run_mip()` never switches
presolve or restarts off to keep published indices meaningful. This file
states the contract a new publisher must meet, and what the audits of the
publishers measured.

## The problem this solves

A bilevel feature that publishes **raw column indices** onto the solved model
and relies on presolve and restarts being off (an
`if (...) { presolve=off; restarts=off; }` branch in `run_mip()`) to keep
those indices meaningful is fragile. Presolve permutes and removes
columns, so an index published against the original model addresses a
*different* column in the presolved one. The failure is **silent**: the index is
still in range, the row still looks plausible, and the solver reports a wrong
"proven optimal" rather than crashing. An invariant that lives in prose and one
if-statement, not in a type or an assertion, breaks again with any new
publisher or any new option path.

## Publishers

The index-bearing members of `BilevelAnnotations`:

| publisher | published when | remap | presolve | consumer-side guard |
|---|---|---|---|---|
| `bilevel_.pairs`, `bilevel_.row_pairs` | the KKT model's complementarity pairs | `BranchAndBoundData::remapComplementarityPairs()`; a pair whose side did not survive is dropped | **ON** | consumers read the solving model's copy |
| `bilevel_.sd_capbound` | `KktModel::publish_capbound_links()`, under `bilevel_sd_capacity_bounds` | `BranchAndBoundData::remapCapBoundLinks()` | **ON** | `published_num_col` width check + `submip` refusal (`SdCapBoundCuts.cpp`) |
| `bilevel_.sd_template` mapped column-list | `setup_sd_aggregate_root_template`, on every model without the exact strong-duality rows (`solver.cpp`); its consumer, the root SD block, is gated by `bilevel_sd_root_block` | `BranchAndBoundData::remapSdTemplate()` affine transform | **ON** | reads the solving model only; the root delivery validates indices against `presolvedModel.num_col_` |
| `bilevel_.follower_free_duals` | `KktModel::publish_follower_free_duals()`, when a follower `=` row has a free dual | none, by design (cleared off `presolvedModel` in `runMipPresolve`) | **ON** | read from `orig_model_` only, refused on a `published_num_col` mismatch (`Presolver::okSetInput`); each live presolved column is mapped back through the postsolve stack (`Presolver::complFreeDualUbPass`) |

## The contract for new publishers

1. **Publish into `HighsLp::bilevel_`**, not as a loose `HighsLp` field. See the
   comment block above `BilevelAnnotations` in `beers/lp_data/BilevelAnnotations.h`.
   The pairs, the row pairs and the SD template sit there as
   `bilevel_.pairs`, `bilevel_.row_pairs` and `bilevel_.sd_template`.
   Loose per-feature fields each carry their own index-space contract, their
   own remap and their own clear sites; that divergence produces exactly the
   silent bugs the struct prevents: a scalar a remap forgot to copy, and
   annotations riding into a sub-MIP because one clear site listed three
   names out of four.

   Publishing into `bilevel_` also keeps annotations out of sub-MIPs:
   `LpRelaxation::loadModel()` copies `*mipsolver.model_` wholesale and then
   clears `bilevel_`, so annotations cannot ride into a sub-MIP — whose
   incumbent is only a *local* bound — or into `presolvedModel` at a restart;
   `HighsLp::clear()` clears `bilevel_` as well.

2. **Write a remap** next to `remapCapBoundLinks()` /
   `remapSdTemplate()` in `beers/bnb/BranchAndBoundDataRemap.cpp`, and call it
   from `BranchAndBoundData::runMipPresolve()` (`beers/bnb/BranchAndBoundData.cpp`).
   That single call site covers the root presolve, every restart, and the
   presolve-only path.
   * Map **always from `orig_model_`**, never from `presolvedModel`.
     `postSolveStack` is cumulative and initialised exactly once in `init()`;
     after a restart `presolvedModel` holds the *previous* round's indices, so
     re-mapping those composes the map twice.
   * Start with the **identity-only** mapping —
     `postSolveStack.getOrigColsIndex()` for the inverse, plus
     `postSolveStack.origColTransformed(oc)` to reject anything presolve
     substituted, aggregated, complemented, or merged as a duplicate (it flags
     *both* members of a duplicate merge). Copy `remapCapBoundLinks()`'s
     pattern.
   * Only escalate to affine forms via `postSolveStack.buildAffinePrimalMap()`
     if the identity-survival rate is poor. **Instrument the survival rate
     before writing the harder version.** Measured identity survival: 76/77
     for the capacity bound, 25/25 for the product links of the measured
     code (a publisher the solver does not have).
   * **Enforce the round trip, do not assert it.** Release builds are
     `-DNDEBUG`, so an `assert` is compiled out of exactly the builds that run
     the benchmarks — it could never catch the bug it was written for.
     `remapCapBoundLinks()` checks `orig_col[pc] == oc` inline
     (`PresolvedColMap::identityMapped`) and DROPS on mismatch, which it can
     afford because dropping is sound for the capacity links.

   * **Copy the struct, then overwrite only the index-bearing fields.**
     Naming the carried-over fields one by one is how a remap of the capacity
     links silently lost `obj_ratio` when that field was added: the remap kept
     compiling, and the omission surfaced only as a wrong bound. The separator
     then divided the incumbent by a defaulted 1.0 (`Z = leader_obj / ratio`);
     since the zero-sum certificate admits any ratio > 0, a ratio below 1 made
     `Z` too small, `M'` tighter than justified, and could remove the optimum.
     `dst = src; dst.<indexfield>.clear();` makes a newly added field
     carry by default, so forgetting one stops being expressible;
     `remapCapBoundLinks()` uses it.

     Overwrite also every ORIGINAL-space scalar the copy carried over:
     `remapCapBoundLinks()` resets `orig_first_dual_col` to -1 after the
     copy, because that index is meaningful only on the original model.

     `remapSdTemplate()` deliberately does NOT use this idiom, and the
     asymmetry is the point: it carries index-bearing data in
     `base_index`/`base_value` and `links`, which are conditionally dropped
     when their transform fails. Copying first would
     leave ORIGINAL-space data in place on the failure path — trading a
     missing-scalar bug for a stale-index bug, which is strictly worse. Use
     copy-then-overwrite only where the index-bearing fields are few and
     unconditionally rebuilt.

3. **Decide whether dropping one item is sound**, *before* designing the
   fallback. It is for the capacity bound (each link independently strengthens a
   McCormick row that stays installed with its globally valid `M_reach`). It
   is **false** for `bilevel_.sd_template`, whose channels
   partition a single summed identity, so losing one term invalidates the whole
   inequality.

   For a publisher that asserts a **nonlinear** identity the identity-only
   restriction is not a shortcut but a necessity: the product links of the
   measured code asserted `z = u * (a'x)`, which only a pure column renaming
   preserves. No affine escalation is possible even in principle.

4. **Guard on the consuming side. Do not range-check; refuse.**
   * A `published_num_col` stamp compared against the model being read.
   * `mipsolver.submip` where the feature depends on a global bound.
   * A consumer that caches anything derived from an annotation across
     presolve rounds keys it on the round that produced it
     (`sd_capbound.mapped_generation = numRestarts + 1`, read by
     `SdCapBoundCuts::separateLpSolution`), because after a restart
     position i can name a different item while the count matches.
   * **Do NOT use `model_ != orig_model_` as the guard.**
     `Presolver::okSetInput` repoints `model_` at `presolvedModel`
     *unconditionally*, even for a no-op presolve, so that
     test rejects every run and silently disables the feature. The
     product-link consumers of the measured code used exactly this and were
     therefore fail-safe but dead under presolve.
   * **Do NOT fall back to the original model's copy on equal width.** A
     consumer that reads the annotation from `orig_model_` whenever the
     solving model's copy is empty, admitted by a `num_col` **equality**
     check, can read unrelated columns: equal width does not imply an
     identity mapping (presolve can complement or rescale a column in place),
     and an annotation *dropped* by its remap then falls back to raw indices
     instead of doing nothing. Consumers read the solving model's copy.
     The one alternative is the `follower_free_duals` pattern: read from
     `orig_model_`, refuse on a `published_num_col` mismatch, and map each
     live presolved column back through the cumulative postsolve stack,
     never the reverse.

5. **Validate with a mutation test — and calibrate it.** A remap bug is silent,
   so a passing run proves nothing unless a deliberately-wrong map provably
   changes behaviour. Read the calibration notes below before trusting a green
   corpus: a mutation that does not bite proves nothing at all.

## Audit record

### The product links (a channel of the measured code)

Both consumers of the product links (a propagator and a McCormick cut
separator) guarded with `model_ != orig_model_`. That guard is
over-conservative rather than unsound — it refuses every presolved model — so
the feature was fail-safe, not wrong-answer-prone. The real hole was
elsewhere: `loadModel()` cleared the pairs and `bilevel_` but **not** the
loose product field, so the triples rode into sub-MIPs, where `model_ ==
orig_model_` holds again and the guard re-opens. Not exploitable in practice
(a sub-MIP is a bound-tightened copy in the same column space), but a
landmine; keeping the field in `bilevel_` closes it via the existing clear.

Measured, `2AP05` family, `-r lp-lp` with the static strong-duality block
(the `-R` flag of the measured code; its present form is the default root
SD block, `bilevel_sd_root_block`, and the command line rejects the flag), product
propagation on:
* **25/25 triples survive** the identity-only remap, on every instance tried.
* Restarts work: `2AP05-2` shows `gen 2`, a second presolve round
  re-deriving the map from `orig_model_`.
* The feature is live under presolve, not silently disabled: 39870 nodes with
  product propagation and product cuts on vs 54074 with both off
  (`2AP05-1`).

### Mutation-test calibration (read this before trusting a green corpus)

On the product links, the index mutation (a shift, set through an environment
variable of that code) rotated every mapped index; the z-only mutation
rotated only `z_col`, so a *correct* interval
product for `u*(a'x)` gets clamped onto the *wrong* column. Both are applied
**after** the round-trip check, or the check would simply drop them.

Both mutations demonstrably **bite** — node counts swing widely
(`2AP05-1`: ref 39870; MUT 49744 / 54496 / 38364; MUT_Z 26564 / 44909 / 53000),
and MUT=7 degrades to almost exactly the propagator-off count, i.e. a fully
scrambled map is worth nothing. So the map is definitely being read.

But **neither mutation ever produced a wrong answer** — 14/14 `2AP05` and 7/7
under the sharp z-only variant, all proven optimal at the identical objective.
This is structural, not luck: the `z` columns are contiguous
and structurally interchangeable, so a rotated clamp
lands on a near-identical valid range. **The corpus is a weak soundness oracle
for such a feature.** The load-bearing protection is the inline round-trip check
plus the `published_num_col` stamp, not the benchmark sweep.

One trap worth recording: a sweep over `general*` showed two apparent
mismatches where the mutated run reported a *better* "proven optimal" than the
reference. Both were false alarms — the reference had merely **timed out** with a
worse incumbent, and the plain default solver proves optimality at exactly the
mutated values (84.6206428248, 524.806826689). Always compare against a *proven*
optimum, never against a timed-out incumbent.

Contrast the capacity bound, where `BEERS_SD_CAPBOUND_MUT=<scale>` *does* yield
wrong optima, but only once calibrated: at 0.9 the corpus still agrees (the
deployed bound carries real slack), and it only bites at 0.7 and 0.5.

## Soundness of optimality-valid bounds under presolve

Composing an optimality-valid bound with presolve's optimality-valid dual
reductions **is** sound. Both preserve the optimal *value*, and they apply
sequentially: the bound goes on first, then presolve reasons about the
already-bounded model as a plain MIP. The reversed (lazy) order holds too — a cut
that removes only points with `phi(y) > Z` cannot touch an optimum, since every
optimum has `phi = OPT <= Z`. The real preconditions are that `Z` is a valid
**global** upper bound (a sub-MIP's local incumbent is not) and that the mapping
is correct. (Which presolve reductions the capacity cut composes with is
proved in [sd_capacity_bound.md](sd_capacity_bound.md), "The capacity cut
composed with the solver's reductions".)

## Why loadModel clears the bilevel annotations

`LpRelaxation::loadModel` clears `bilevel_` (see the contract, item 1).
Bilevel annotations are indexed against the model that published them. The
loadModel copy feeds sub-MIPs and the restart presolve, whose column spaces
differ, so carrying them over would let a consumer address unrelated
columns. They are dropped with the pairs; the root solve re-derives the
presolved-space copies from `orig_model_` in `runMipPresolve`, and a sub-MIP
must not use them at all (its incumbent is only a LOCAL bound).

This includes the SD template, and its absence from sub-MIPs is
structural. The template is installed on every model without the exact
strong-duality rows (`solver.cpp`), whether or not any pair survives; a
sub-MIP still never sees it: `loadModel` clears it, and its only consumer,
the root SD block (`addSdRootAggregateModelRows`), returns on a sub-MIP and
appends to `presolvedModel` only. A sub-MIP of a model with the exact rows
runs without the generic separators (`genericSeparation` in
`beers/bnb/SeparationHelpers.h`). Clearing is the safe direction: a sub-MIP
without the template is weaker, never wrong.

## Where to look

* `beers/core/kkt_model.h` / `kkt_model.cpp` — `run_mip()`,
  `publish_capbound_links()`.
* `beers/bnb/BranchAndBoundDataRemap.cpp` — `remapCapBoundLinks()`,
  `remapSdTemplate()`, `remapComplementarityPairs()`; the call site in
  `runMipPresolve()` (`beers/bnb/BranchAndBoundData.cpp`).
* `beers/presolve/PostsolveStack.h` — `getOrigColsIndex()`,
  `origColTransformed()`, `buildAffinePrimalMap()`.
* `beers/bnb/SdCapBoundCuts.cpp`, `beers/bnb/SdRootAggregate.cpp` —
  consumer-side guards.
* `beers/lp_data/BilevelAnnotations.h` — `BilevelAnnotations` and its index-space
  contract comment.
