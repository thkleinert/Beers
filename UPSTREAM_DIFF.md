# This fork and upstream HiGHS

A fork of [HiGHS](https://github.com/ERGO-Code/HiGHS) extended into a solver for **linear
bilevel optimization**: the KKT reformulation's complementarity conditions are enforced by
native branch-and-bound rather than by big-M binaries. The solver is **Beers**. Upstream's LP,
QP and MIP solvers are unchanged in behaviour and still build.

Almost every file the fork adds lives under `beers/` or `website/`. The others are the
repository's own `README.md`, `AGENTS.md`, `CLAUDE.md`, `UPSTREAM_DIFF.md`, `README_HiGHS.md`,
`CHANGELOG.md`, `RELEASING.md`, `.agents/`, `.claude/`, `.github/workflows/ci.yml`, and seven
files inside upstream directories:

- `highs/lp_data/HighsSimplex.{h,cpp}` and `highs/lp_data/BeersSimplexSolver.{h,cpp}`, the
  simplex interface of the solver object and its Beers LP implementation,
- `highs/util/HighsCondVarWait.h`,
- `check/TestCAPIPin.cpp`, and one test fixture,
  `check/instances/general20-20-20-20-20-2.kkt.mps`, next to the upstream test that reads it.

Every other path is upstream's, and the ones that differ from the baseline are the fork's
patches; `git diff --diff-filter=M f3f113d230 HEAD -- highs app check cmake examples` lists
exactly those (without `--diff-filter=M` the list also shows the added files).

| | |
|---|---|
| **Upstream baseline** | `04024d701` — ERGO-Code/HiGHS, v1.15.1, merge of PR #3127 |
| **Last upstream sync** | `f3f113d230` — upstream v1.16.0, merged along upstream's history (`git log --first-parent` names each merged point); everything after it is fork work |

```bash
git diff f3f113d230 HEAD     # the fork against the upstream release it is built on
git log  f3f113d230..HEAD    # the fork's commits since that release
git diff 04024d701 HEAD      # the fork plus the upstream changes since v1.15.1
```

That diff is the authoritative answer to "what changed", and it is always current. This file
does not restate it — a prose copy of a diff goes stale at every merge, and this one did.

**Where the explanations live instead**

| | |
|---|---|
| What the fork is, and how to build and run it | [`README.md`](README.md) — the repository's own README; upstream's is preserved at [`README_HiGHS.md`](README_HiGHS.md) |
| The flow through the solver, step by step | [`beers/docs/solver_flow.md`](beers/docs/solver_flow.md) |
| Module map, conventions, and the documentation index | [`beers/README.md`](beers/README.md) |
| The in-tree LP solver against pristine 1.15.1 | [`beers/docs/untuned_lp_side.md`](beers/docs/untuned_lp_side.md) |
| Other changes below the MIP layer, which affect *every* model | [`beers/docs/lp_groundwork.md`](beers/docs/lp_groundwork.md) |
| How bilevel structure reaches the solver | `highs/lp_data/HighsLp.h` — `HighsBilevelAnnotations` |

---

## Fork edits inside upstream files: what the next upstream merge must keep

The diff above is the authority; this list names where the fork's edits sit, so that a merge
that moves or rewrites upstream code knows what has to move with it.  Resolution rule of every
merge so far: start from upstream's new code and re-apply the fork's delta; plain LP and MIP
with `bilevel_simplex_solver=highs` must behave as pristine upstream at the same commit
(instruments: `plain_diff.py`, `beers_plain_mip_identity`), pair-model behaviour is kept.

**Presolve: pair guards, per rule file** (`HPresolve::hasComplementarity()`, `isComplMember`,
`isComplRow`; the member and row marks are set in `okSetupPresolveDataStructures`):

| File | Fork edit |
|---|---|
| `HPresolve.cpp` | `presolve()`: Fourier-Motzkin and dependent free columns off on pair models, the complementarity prescan, free-dual pass, bound tightening, probing and release rounds, the initial sweep call (off on pair models, removed entries booked as matrix edits, the matrix edit limit checked right after it); `fastPresolveLoop` re-runs while the complementarity pass makes progress; `rowPresolve` (singleton and implied-equation handling of complementarity rows, the implied-equation rule and the row dual infeasibility check off on pair models); `singletonCol` (no collapse of a complementarity row, free column substitution only through an equation row and never of a member, the zero-cost singleton rule off on pair models); `emptyCol` (member columns, and the `presolve_rule_off_allow_all` gate); `detectDominatedCol`; `changeImplColLower/Upper`; `removeRow`, `removeFixedCol`, `markRowDeleted`, `markColDeleted` (pair bookkeeping); `moveCutsToPool` (cut sense of `>=` rows); `checkOriginalModelBounds` (no integrality vector on a pair model without integers); `shrinkProblem` (returns a result, remaps the pair data); deferred equation re-keys (`flushEquationReinserts`); all `compl*` routines |
| `HPresolveAggregator.cpp` | no substitution of a member, nor through a complementarity row or a non-equation row on pair models; timing counters |
| `HPresolveColStuffing.cpp` | off on pair models |
| `HPresolveDominatedCols.cpp` | off on pair models; timing counters |
| `HPresolveDualFixing.cpp` | off on pair models except for the columns `complDualFixExempt` allows (`bilevel_presolve_compl_dual_fixing`) |
| `HPresolveImpliedInts.cpp` | dual-implied integrality off on pair models; no conversion of a member |
| `HPresolveParallelRowsAndCols.cpp` | members and complementarity rows skipped, the parallel-column absorb records, the SD template veto, `BEERS_PRC_STATS` |
| `HPresolveProbing.cpp`, `HPresolveProbingUtil.cpp` | dual-fix probing off on pair models; no implication or clique from a complementarity row; clique row normalisation and substitutions skip complementarity rows and members |
| `HPresolveStrengthenIneq.cpp` | complementarity rows skipped; timing counters |
| `HPresolveVarBndAggregation.cpp` | off on pair models |
| `HPresolveSparsify.cpp`, `HPresolveDependent.cpp`, `HPresolveEnumeration.cpp` | timing counters; the enumeration stops at the time limit |
| `HPresolveInitialSweep.cpp` | none left: the empty column's cost reaches the offset as in upstream since `8e1240710a` |
| `HighsPostsolveStack.{h,cpp}` | column-transform tracking (`origColTransformed`, `origColZeroSetChanged`), appended rows that keep their indices (`appendModelRowsToModel`) |
| `HighsSymmetry.{h,cpp}` | row entries of the domain stack skipped; the work-based stop at the time limit beside upstream's per-node checks |
| `PresolveComponent.cpp` | matrix edits booked |

The `BEERS_PRESOLVE_TIMING` counters the rule files share are in
`beers/presolve/HPresolveComplTiming.h`.

**MIP layer.**  `HighsMipSolver::run` hands the tree to `beers/mip/HighsTreeSearchDriver`:
models with complementarity pairs run the fork's asynchronous (or, simulated, barrier) loop,
models without pairs run `runPlainSearch`, upstream's batch loop carried over by hand, so
upstream edits of the search loop in `HighsMipSolver.cpp` must be ported there.
`getMaxNumWorkers` gives a pair model one spare worker.  `HighsDomain`: node-local row bounds
(`row_lower_`/`row_upper_`) for row-active branching, read by `markPropagateUnqueued`, the fused
row propagation and the anchored row scans, which must compare activities with row sides in
the same arithmetic as upstream's `isRow*Redundant`; complementarity propagation; the
flag-based `getReducedDomainChangeStack`, which also covers row entries; the mark of a row
whose activity leaves infinity only on pair models.  `HighsMipSolverData`: pair remapping
across presolve, the strong-duality root rows (`basisTransfer` gives appended rows a basic
slack only on models with pairs or SD root rows), user solution certification (its objective
reaches `addIncumbent` in the reduced space).  `HighsSearch`: the complementarity sibling at
the flip sites.  `HighsLpRelaxation`: the LP is read through the solver object's views.

**LP layer: the simplex interface seam.**  `Highs` owns a simplex solver object (`simplex_`,
`bilevel_simplex_solver = beers-lp | highs`); outside the built-in implementation nothing uses
`ekk_instance_` directly.  Every in-place rewrite of the incumbent LP or basis tells the solver
object (`materialiseSimplexAnswer`, `simplexScansStale`, `simplexLpRewritten`,
`onChangeCoefficient`, `onBoundsRepaired`); `hasInvert`, `getBasicVariablesArray`, the dual
ray and the basis solves are answered by it.  Upstream changes to HEkk, `HighsLpSolverObject`
or the LP edit and basis paths of `Highs` go through this seam.  Further: `suppressLogHeader`
marks the one-shot library header as written; `getMipException` carries an exception that
ended the MIP solve to the bilevel driver; `HSimplexNla::debugCheckData` runs only at a debug
level; the callback's `trySolution` records a certified point as given.

**Further edited upstream files** (the tables above name the presolve, MIP-search and LP-seam
edits; these carry the rest of the fork's delta, so a merge that rewrites them must re-apply it):
`mip/HighsNodeQueue.{h,cpp}` (shared path-tree node storage, node start tags), `mip/HighsCliqueTable.{h,cpp}`
(neighbourhood index, objective clique partition), `mip/HighsSeparation.{h,cpp}`, `mip/HighsSeparator.{h,cpp}`,
`mip/HighsPathSeparator.cpp`, `mip/HighsModkSeparator.cpp`, `mip/HighsTableauSeparator.cpp`,
`mip/HighsMachineSchedSeparator.cpp`, `mip/HighsCutGeneration.{h,cpp}`, `mip/HighsTransformedLp.cpp`,
`mip/HighsLpAggregator.cpp` (the LP read through the relaxation's views, the cut sense),
`mip/HighsPrimalHeuristics.{h,cpp}`, `mip/HighsFeasibilityJump.cpp` (heuristics skipped or restricted on pair
models), `mip/HighsConflictPool.cpp` (row-entry guard), `mip/HighsMipWorker.{h,cpp}` (worker relaxation
clones), `mip/HighsPseudocost.h`, `mip/HighsDomainChange.h` (row entries), `mip/HighsObjectiveFunction.{h,cpp}`,
`lp_data/HighsInterface.cpp`, `lp_data/HighsSolve.cpp`, `lp_data/HighsSolution.cpp`, `lp_data/HighsRanging.{h,cpp}`,
`lp_data/HighsLpUtils.cpp`, `lp_data/HighsModelUtils.cpp`, `lp_data/HighsCallback.{h,cpp}`,
`lp_data/HighsMipSolverObject.h`, `lp_data/HConst.h`, `simplex/HEkkDual.cpp`, `simplex/HEkkPrimal.cpp`,
`simplex/HEkkDualMulti.cpp` (work counters, `untuned_lp_side.md`), `io/HMpsFF.{h,cpp}` and
`util/stringutil.{h,cpp}` (the MPS reader speedups), `util/HighsHash.h`, `parallel/HighsParallel.h`,
`parallel/HighsTaskExecutor.h`, and small edits in `qpsolver/`, `interfaces/highs_csharp_api.cs`,
`lp_data/HighsDeprecated.cpp` and `lp_data/HighsInfoDebug.cpp`.

**Known stale reference.**  The LP agreement tests (`beers/cmake/pristine-lp-reference.cmake`,
off by default) still build pristine 1.15.1 as their reference.

---

## What is bilevel-specific, and what is not

Useful for reviewers, and for deciding what could go upstream.

**Bilevel-gated** — inert unless `HighsLp::bilevel_` is non-empty: everything the
`beers/` tree implements, the complementarity cut separators, λ-cleanup,
complementarity propagation and branching, the complementarity presolve routines, and the pair
remapping. Plain LP and MIP solving is unaffected at run time.

Upstream presolve reductions the pair guards cannot cover are kept off on models with
complementarity pairs (`HPresolve::hasComplementarity()`): the initial sweep, Fourier-Motzkin
elimination, the zero-cost singleton rule, dual fixing inside probing and the variable bound
aggregation; clique row normalisation skips complementarity rows. LPs without pairs that the
bilevel solver presolves (the root LP relaxation, auxiliary LPs) take upstream's LP presolve
unchanged, so upstream changes there move bilevel trees.

Note the *compilation* is not separate: the bodies under `beers/` link into `libhighs`,
so they are built into the `highs` binary too — a change there can break a plain build even
though it cannot change a plain solve.

**Generally applicable, active on every model:**

| Change | Notes |
|---|---|
| Free-format MPS reader speedups | Pure win, no behaviour change |
| `-fno-semantic-interposition` (`highs/CMakeLists.txt`) | Bit-identical results, about 2 % of total time on the 434-instance set |
| LP solver: work counters, three correctness fixes, the NLA debug-level gate | Listed in `untuned_lp_side.md`; checked by the LP agreement tests (reference: pristine 1.15.1) |
| `HighsCutPool` deferred retraction | Fixes a real cut-lifetime bug |
| `HighsCutSense` | Fixes a class of silent wrong-answer bugs |
| `HighsDebugSol` / `HighsImplications` hardening | Catches unsound global facts |
| Postsolve column-transform tracking | Generic mechanism, bilevel-motivated |

The built-in LP solver is upstream's with the changes `untuned_lp_side.md` lists; the LP
agreement tests `beers_untuned_lp_agreement_{run,optimizelp}` compare it with pristine 1.15.1 on
a sequence of LP solves, a reference that predates the v1.16.0 merge. The MIP-layer changes in
this table are argued result-preserving in-source; `beers_plain_mip_identity` compares five
plain MIPs with pristine upstream's node and LP iteration counts, and no CI check compares a
larger MIP set with upstream (see below).

---

## Before this is published

**Blocking**

1. **Licensing and attribution.** One of the 46 `beers/` headers
   (`data/env_flag.hpp`) carries neither the HiGHS MIT header nor an `@author` line. The
   substantive item is that **22 files credit Martin Schmidt** as `@author` — all of `padm/`
   and much of `data/`, including `instance_loader`, `model_builder`, `solution_handler` and
   the container types — and `padm/padm_heuristic.cpp:374` returns the string
   `"(c) Martin Schmidt, Thomas Kleinert"`, a copyright assertion rather than an authorship
   note. Publication needs sign-off covering all of that, and `AUTHORS` lists only upstream's
   five authors.
2. **The CI file misstates the project's intent for an open repo.** `.github/workflows/ci.yml`
   reads "This is a private fork … not for upstream contribution". Branches do get CI when they
   open a PR — `ci.yml`'s `pull_request:` trigger is unrestricted by branch, though
   `paths-ignore` skips documentation-only changes; only push-time coverage is limited to
   `main`.
3. **There is no contribution guidance of the fork's own.** `CONTRIBUTING.md` and
   `FEATURES.md` were deleted rather than left misleading: both were byte-identical to the
   baseline, so every link in them pointed at `ERGO-Code/HiGHS`, the PR instruction named a
   `latest` branch this repository does not have, and the policy paragraph — "open source for
   distribution rather than contribution" — was upstream's stance on upstream's code, read
   here as a refusal of contributions to the bilevel solver itself. `FEATURES.md` likewise
   documented v1.15.1's LP/QP/MIP release notes and nothing of the fork.

   What a published repo still needs, written fresh: whether outside contributions to the
   bilevel solver are wanted at all, a position on AI-generated PRs, which branch a PR targets
   (`main`; there is no `latest` or `master`), what CI runs (push builds only on `main`,
   PRs from any branch), and the fork-specific entry conditions — that `beers/` bodies
   link into `libhighs`, that `ctest -R beers` is the suite, that
   `docs/presolve_raw_index_contract.md` is required reading before `HPresolve.cpp`, that
   `docs/measured_negatives.md` and the documented negatives in `solver_options.md` must be
   read first, and that a performance claim needs a measurement.
   (`README.md` has been rewritten for the fork; upstream's text moved to `README_HiGHS.md`,
   with upstream CI badges and the unsupported Meson build instructions removed.)

**Important**

4. **The environment-variable configuration surface was the main barrier to contribution.**
   Around 207 distinct `BEERS_*` / `HIGHS_*` names used to be read from the environment, not
   discoverable, not validated and not settable by a library user. Since 2026-11-19 every
   feature switch is a `HighsOptions` record named `bilevel_<feature>` (`-o`, options files,
   the C++ API), and a retired variable stops the run with an error. About eighty variables
   remain, all diagnostics, test hooks or determinism controls, documented in
   `beers/docs/solver_options.md`; a misspelled one is still silently ignored.
5. **Some docs reference a layout that no longer exists.** The bulk case is fixed: 189
   mentions across 20 docs named a bilevel module as `*.hpp` when the header-only tree became
   `.h`/`.cpp` pairs, and those are now corrected. The same staleness remains in **source
   comments** — roughly 200 further `*.hpp` mentions under `highs/`, `check/` and `app/`,
   including `beers/check/CMakeLists.txt`'s case commentary — and is a mechanical fix
   whenever it is wanted.

   What is left in the docs needs decisions, not a rename. Three cite the pre-internalization
   wrapper repo's layout — `incl/highs_bilevel/`, `incl/util/model_builder.hpp`,
   `mps_aux_problem.hpp`, `tests/reference_optima.txt` (`internal/bilevel_internalization_plan.md`,
   `intersection_cuts.md`, `presolve_paper_analysis.md`); three cite a `scripts/` directory
   that is not in this repository (`ll_presolve_spec.md`, `presolve_paper_analysis.md`,
   `solver_options.md`). Both groups are historically accurate where they describe past work,
   so the choice is to mark them as history or to vendor what they name. Three further
   references are simply dead: `docs/perf_benchmarking_playbook.md` (never in this
   repository), `beers/docs/env_knob_audit.md` and `beers/core/bilevel_fj.hpp`
   (both deleted), plus `highs/mip/HighsProductMcCormickCuts.cpp` (deleted, cited by
   `presolve_raw_index_contract.md` and `propagation_hardening.md`).
6. **The lab-notebook docs are gone, and their evidence was kept.** The publication roadmap,
   the experiment wishlist, the TODO list, the open-problems note, the two dated triage records
   and the deleted-branch index are deleted: a reader would have taken the first two for
   commitments, and the rest carried internal severity ratings and branch archaeology that mean
   nothing outside the original sessions. Their durable content — what was tried and measured
   worse, inert or unsound, the reductions that must not be re-enabled, the premises that were
   measured false, and the measurement methodology — is consolidated in
   `beers/docs/measured_negatives.md`, dateless and without severities, and the
   bilevel README now points proposers there. What remains of this item: several design docs
   still interleave normative contracts with dated measurement logs.
7. **No CI coverage for the non-bilevel MIP changes.** The LP agreement tests cover the LP
   solver; a regression job against upstream on a MIPLIB subset would turn the MIP layer's
   result-preserving argument into a check.
8. **CMake is the only supported build system.** The inherited Bazel and Meson builds,
   their configuration templates and the Meson-only dependency wrap have been removed.
   Python packaging continues to use CMake through scikit-build-core.

**Minor**

9. In-repo correctness coverage is seven unit-test binaries plus `reference_optima.txt` (21
    instances) over the checked-in models — enough to catch a wrong optimum, not enough to
    substantiate a performance claim. The 434-instance curated set the docs' measurements cite
    is not here, so a published reader cannot reproduce any reported aggregate.
