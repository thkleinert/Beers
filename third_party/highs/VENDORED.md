# Beers and upstream HiGHS

Beers is a solver for **linear bilevel optimization** derived from
[HiGHS](https://github.com/ERGO-Code/HiGHS): the KKT reformulation's
complementarity conditions are enforced by native branch-and-bound rather than
by big-M binaries.  It is a hard fork of HiGHS 1.15.1; upstream releases are
not merged, single upstream fixes are ported.  HiGHS's presolve, MIP framework
and IPX interior point solver run underneath Beers, with the changes this file
points to.  Beers LP (`beers/lp/`), Beers' own dual simplex, solves every
simplex LP by default; the HiGHS simplex is the alternative
`bilevel_simplex_solver=highs`, which the literature preset selects.  The
repository has no PDLP, no QP solver and no `highs` executable, and
`Highs::run` refuses a model with a quadratic objective.

This file is the one record of the fork's relation to upstream: its base, where
upstream's files live, which of the fork's changes are bilevel-specific, and
every patched upstream file.

| | |
|---|---|
| **Base** | HiGHS v1.15.1, `04024d701` (ERGO-Code/HiGHS, merge of PR #3127) |
| **Last upstream sync** | `608932cfb`; every commit after it is fork work |
| **Ports** | single fixes ported from later releases, recorded in [`PORTS.md`](PORTS.md) |
| **Forked files** | the upstream files Beers changed most live in [`beers/lp_data/`](../../beers/lp_data), [`beers/presolve/`](../../beers/presolve) and [`beers/bnb/`](../../beers/bnb) and are Beers code, not patches; "Derived files" below lists them with the other Beers files derived from HiGHS files |

```bash
git diff 04024d701 HEAD      # the fork, exactly: the base is an ancestor of HEAD
git log  04024d701..HEAD     # the fork's commits, none of them upstream's
```

That diff is the authoritative answer to "what changed".  This file does not
restate it in prose; for the vendored block it keeps one diff per patched file
(below).

## Where the files live

Almost every file the fork adds lives under `beers/` or `website/`.  The others
are the repository's meta files at the top level (`README.md`, `AGENTS.md`,
`CLAUDE.md`, `CHANGELOG.md`, `RELEASING.md`, `CONTRIBUTING.md` and the like),
`.agents/`, `.claude/` and `.github/workflows/ci.yml`.

This directory holds upstream HiGHS in upstream's own layout: `highs/` (the
solver sources), `check/` (upstream's unit tests and test instances), `extern/`
(pdqsort, zstr, Catch), `examples/`, and upstream's `README.md`, `AUTHORS`,
`LICENSE.txt`, `THIRD_PARTY_NOTICES.md` and `Version.txt`.  It compiles into
the one library together with `beers/`.

The upstream files the fork changed most are Beers code: the solver object
with its options and model type in `beers/lp_data/`, presolve and the
postsolve stack in `beers/presolve/`, and the MIP solver in `beers/bnb/`, the
directory of the branch-and-bound layer.  Their classes are named by the rule
below.  Next to them are
the simplex interface of the solver object (`beers/lp_data/HighsSimplex.{h,cpp}`
and `BeersSimplexSolver.{h,cpp}`) and the cut helpers that vendored, forked
and Beers files include (`beers/bnb/CutSafety.{h,cpp}` and `CutSense.h`).
The manifest names the place of each.

| Where the explanations live | |
|---|---|
| What Beers is, and how to build and run it | [`README.md`](../../README.md); upstream's README is [`README.md`](README.md) in this directory |
| The flow through the solver, step by step | [`beers/docs/solver_flow.md`](../../beers/docs/solver_flow.md) |
| Module map, conventions, and the documentation index | [`beers/README.md`](../../beers/README.md) |
| The in-tree LP solver against pristine 1.15.1 | [`beers/docs/untuned_lp_side.md`](../../beers/docs/untuned_lp_side.md) |
| Other changes below the MIP layer, which affect *every* model | [`beers/docs/lp_groundwork.md`](../../beers/docs/lp_groundwork.md) |
| How bilevel structure reaches the solver | `beers/lp_data/BilevelAnnotations.h`: `BilevelAnnotations` |

## Names of the classes of HiGHS origin

The rule covers the classes of HiGHS origin whose files Beers owns (class F
in the manifest).  Such a class whose Beers share is 20 % or more drops its
HiGHS prefix ("Highs", or the "H" of `HPresolve`) and takes a name that says
what it is.  A class below the threshold keeps its HiGHS name unless a
decision of its own renames it; the second table records such a rename with
its reason.  The classes of the vendored block keep their upstream names,
patched ones too.  Three of them are at 20 % or more by the same measure
and keep their names by a decision of their own, because each belongs to a
family of HiGHS classes that keeps its names: `HighsCallback`, the callback
type of class `Highs`; `HighsSeparator`, the base class of the HiGHS
separators, which stay in the vendored block under their upstream names;
and `HighsLpSolverObject`, the argument struct of the HiGHS simplex and
interior-point entry points.  The rename map carries the renames (file,
token and include-guard rows), so the vendored files and the patch records
follow it.

The Beers share is (A + M) / (L + M): A is the number of lines added or
rewritten in the class's own files against their v1.15.1 files (the added
lines of `git diff --numstat`), L the number of lines of its own files, and
M the number of lines of its member files, the Beers files that hold its
member functions, each counted whole with its file-local helpers.  A
member function written for Beers counts in A when it is in an own file and
in M when it is in a member file.  The shares were measured at develop
`ad2df4d5b0` against v1.15.1 (that of `HighsDomainChange` at develop
`c986623dce`: 22 of 68 lines); the tables name the files by their names in
this tree.

| HiGHS name | Beers name | own files | member files | share |
|---|---|---|---|---:|
| `HighsMipSolver` | `BranchAndBound` | `beers/bnb/BranchAndBound.{h,cpp}` | `BranchAndBoundReport.cpp` | 77 % |
| `HighsMipSolverData` | `BranchAndBoundData` | `beers/bnb/BranchAndBoundData.{h,cpp}` | the ten `BranchAndBoundData{Certify,External,Memory,Pairs,Probe,Remap,Restart,Root,TreeSnapshot,Work}.cpp` | 69 % |
| `HighsMipWorker` | `TreeWorker` | `beers/bnb/TreeWorker.{h,cpp}` | none | 27 % |
| `HighsSearch` | `NodeSearch` | `beers/bnb/NodeSearch.{h,cpp}` | none | 39 % |
| `HighsNodeQueue` | `NodeQueue` | `beers/bnb/NodeQueue.{h,cpp}` | none | 79 % |
| `HighsDomain` | `VariableDomain` | `beers/bnb/VariableDomain.{h,cpp}` | `VariableDomainComplementarity.cpp`, `VariableDomainRows.cpp` | 35 % |
| `HighsDomainChange` | `DomainChange` | `beers/bnb/DomainChange.h` | none | 32 % |
| `HighsLpRelaxation` | `LpRelaxation` | `beers/bnb/LpRelaxation.{h,cpp}` | `LpRelaxationFace.cpp`, `LpRelaxationRootRace.cpp` | 69 % |
| `HighsSeparation` | `CutSeparation` | `beers/bnb/CutSeparation.{h,cpp}` | none | 50 % |
| `HighsDebugSol` | `DebugSolution` | `beers/bnb/DebugSolution.{h,cpp}` | none | 54 % |
| `presolve::HPresolve` | `presolve::Presolver` | `beers/presolve/Presolver.{h,cpp}` and the fifteen `Presolve{Aggregator,ColStuffing,Dependent,DominatedCols,DualFixing,Enumeration,ImpliedBounds,ImpliedInts,Matrix,ParallelRowsAndCols,Probing,RowColReductions,Sparsify,StrengthenIneq,VarBounds}.cpp` | `PresolverInternal.h`, `PresolveComplTighten.cpp`, `PresolveComplRelease.cpp`, `PresolveComplProbing.cpp`, `PresolveSdTemplateVeto.cpp` | 38 % |
| `presolve::HighsPostsolveStack` | `presolve::PostsolveStack` | `beers/presolve/PostsolveStack.{h,cpp}` | `PostsolveAffineMap.cpp` | 24 % |

Below the threshold:

| HiGHS name | own files | member files | share | name |
|---|---|---|---:|---|
| `Highs` | `beers/lp_data/Highs.h`, `Highs.cpp`, `HighsInterface.cpp` | `HighsBilevel.cpp`, `HighsResolve.cpp` | 19 % | keeps `Highs` |
| `HighsLp` | `beers/lp_data/HighsLp.h` | none | 14 % | keeps `HighsLp` |
| `HighsOptions` (with `OptionRecord*`) | `beers/lp_data/BeersOptions.{h,cpp}` | none | 5 % | `BeersOptions`, with its base `BeersOptionsStruct`, by a decision of its own: it is the solver's one options class, the registered options with the settings history a bilevel solve reads (`Solver::Options`) |

Three notes on the measure: member functions that sit in a file of another
concern are not counted (the five `HighsSearch` members in
`ComplementarityBranching.cpp`, about seven `HighsMipSolverData` members in
`RootPrimal.cpp`, one `HighsLpRelaxation` member in
`BranchAndBoundData.cpp`), which leaves those shares lower; and
`PostsolveAffineMap.cpp` holds one member, `buildAffinePrimalMap`, with its
helpers, counted whole like every member file (without it the share of
`HighsPostsolveStack` is 12 %); and the fifteen files by concern of
`Presolver` hold the members of `HPresolve.cpp` split by concern, so they
count as its own files, measured together against `HPresolve.cpp`.

The value types (`HighsInt`, `HighsStatus`, `HighsModelStatus`,
`HighsSolution`, `HighsBasis`, `HighsInfo`, ...) keep their names, and so do
the unchanged upstream types declared beside a renamed class
(`HighsTerminator`, `HighsPrimaDualIntegral`, and `HighsBoundType` and
`HighsSubstitution` beside `DomainChange`), the option records beside
`BeersOptions` (`OptionRecord`, `OptionRecordBool`, `OptionRecordInt`,
`OptionRecordDouble`, `OptionRecordString`), and the derivation lines of
the renamed files, which name the upstream file
(`highs/mip/HighsMipSolver.cpp`).

## What is bilevel-specific, and what is not

Useful for reviewers, and for deciding what could go upstream.

**Bilevel-gated**, inert unless `HighsLp::bilevel_` is non-empty: everything
the `beers/` tree implements apart from Beers LP, the complementarity cut
separators, lambda-cleanup, complementarity propagation and branching, the
complementarity presolve routines, and the pair remapping.  They do not act on
a model without complementarity pairs.

The *compilation* is not separate: the bodies under `beers/` link into
`libbeers`, so they are built into every program that links it.  A change there
can break the build of every such program, upstream's unit tests included.

**Generally applicable, active on every model:**

| Change | Notes |
|---|---|
| Beers LP (`beers/lp/`, `beers/lp_iface/`) | The simplex solver of every `Highs` object under the default `bilevel_simplex_solver=beers-lp`; upstream's unit tests select the HiGHS simplex (`check/TestMain.cpp`) |
| Free-format MPS reader speedups | Pure win, no behaviour change |
| `-fno-semantic-interposition` (`beers/CMakeLists.txt`) | Bit-identical results, about 2 % of total time on the 434-instance set |
| LP solver: work counters, three correctness fixes, the NLA debug-level gate | Listed in `untuned_lp_side.md`; checked against pristine 1.15.1 by the LP agreement tests |
| `HighsCutPool` deferred retraction | Fixes a real cut-lifetime bug |
| `CutSense` | Fixes a class of silent wrong-answer bugs |
| `DebugSolution` / `HighsImplications` hardening | Catches unsound global facts |
| Postsolve column-transform tracking | Generic mechanism, bilevel-motivated |
| Presolve dependent-equations search: work limit (`PresolveDependent.cpp`, `HFactor`) | Behaviour change on every model: the search's factorization stops after 3.2e9 matrix entries visited (a few seconds) where upstream stops after `max(1, min(0.01 x time limit, 1000))` s of wall clock, 1000 s without a time limit; a time limit inside the search stops presolve.  Rows removed are identical on the 19 `check/instances` models that run the search |

### No CI comparison with upstream on MIP models

The LP solver differs from pristine 1.15.1 only as `untuned_lp_side.md` lists,
and the LP agreement tests `beers_untuned_lp_agreement_{run,optimizelp}`
compare it with pristine 1.15.1 on a sequence of LP solves.  The MIP-layer
changes in the table above are argued result-preserving in-source; no CI check
compares the fork's MIP solver with upstream on non-bilevel models.  A
regression job against upstream on a MIPLIB subset would turn that argument
into a check.

## The vendored block

Every file here is verbatim v1.15.1, carries a patch recorded below, is the
file of a later release (v1.16.0 or the release listed below) or is a
forwarding header (listed below); the forked and
Beers-written headers vendored files include live at the destinations the
manifest names.  [`patches/`](patches) holds one unified diff per patched
file, against the v1.15.1 file of the same upstream path.  The manifest [`beers/tools/split-manifest.tsv`](../../beers/tools/split-manifest.tsv)
lists every file with its class.

Regenerate this file and the patches after changing a vendored file:

```bash
python3 beers/tools/standalone_split.py manifest         # needs the v1.15.1 and v1.16.0 tags (see below for later releases)
python3 beers/tools/standalone_split.py records          # needs the v1.15.1 tag
python3 beers/tools/standalone_split.py check            # what ctest and CI run
```

The check fails when a vendored file no longer matches its recorded patch,
when a patch file has no patched file, when a file of a later release or its
manifest row does not carry the git blob id `LATER_RELEASE_FILES` names, and
when a file under `third_party/highs/`, tracked or not, is missing from the
manifest.  When the release's tag is there, `check` also compares that blob
id with the tag's file.  `records`
keeps the "why" column; a new row starts with the kind of change it can tell
from the tags and is given its reason by hand.

`records` writes this whole file.  The text above the include exceptions is
`VENDORED_HEAD` in `beers/tools/standalone_split.py`: edit it there, then run
`records`.

## Merging develop into the ports branch

Develop has upstream's layout's paths (`highs/...`, `check/...`); the ports
branch has the split layout.  After each develop-to-ports merge:

1. Resolve the conflicts on the moved files: git follows the exact renames,
   so a develop change to `highs/mip/X.cpp` lands in
   `third_party/highs/highs/mip/X.cpp` or `beers/bnb/X.cpp`.
2. Place every file develop adds under `highs/`, `check/`, `extern/` or
   `examples/` by hand: `git mv` it to the place its rule gives
   (`third_party/highs/...`, or the manifest's destination for a new forked
   file), add it to `cmake/sources.cmake` with that path, and add a rule in
   `beers/tools/standalone_split.py` when it is written for Beers.
3. Run `manifest`, then `records`; give each new patched file its reason and
   update the reason of every row whose patch changed.
4. Run `check`, build, and run the tests.

## Includes of Beers headers

A vendored file includes vendored headers and the forked and Beers-written
headers of the manifest (classes F and N), never another `beers/` header,
literally or through a relative path.  The exceptions, kept by the check:

- `check/TestMain.cpp` includes `beers/lp_data/FeatureControlTable.h`

## Derived files

The Beers files derived from a HiGHS file: the files of HiGHS origin that
Beers owns (class F in the manifest; "whole file") and, outside class F,
the files that hold portions of a HiGHS file or are a HiGHS file with
changes (`DERIVED_FILES` in `beers/tools/standalone_split.py`).  Each
opens with the Beers banner, the line "Derived from HiGHS ..." or
"Portions derived from HiGHS ..." that names the HiGHS release and file,
and HiGHS's copyright notice; a class F file keeps the HiGHS banner below
them.  `check` compares these lines.  The class column names the class of
HiGHS origin a file defines under a Beers name.

| HiGHS | HiGHS file | Beers file | class | derived |
|---|---|---|---|---|
| 1.15.1 | `CMakeLists.txt` | `CMakeLists.txt` |  | portions |
| 1.16.0 | `check/TestCallbacks.cpp` | `beers/check/TestSearchStartIpx.cpp` |  | portions |
| 1.16.0 | `check/TestMipSolver.cpp` | `beers/check/TestCutDomainValidity.cpp` |  | portions |
| 1.16.0 | `check/TestMipSolver.cpp` | `beers/check/TestPresolveWrongResults.cpp` |  | portions |
| 1.15.1 | `check/TestQpSolver.cpp` | `beers/check/TestSquareHessian.cpp` |  | portions |
| 1.15.1 | `check/TestRays.cpp` | `beers/check/UpstreamTestHelpers.cpp` |  | portions |
| 1.16.1 | `check/TestSparseGraphUtils.cpp` | `beers/check/TestSparseGraphUtils.cpp` |  | whole file |
| 1.15.1 | `cmake/cpp-highs.cmake` | `cmake/cpp-highs.cmake` |  | portions |
| 1.15.1 | `cmake/set-version.cmake` | `cmake/set-version.cmake` |  | whole file |
| 1.15.1 | `highs/CMakeLists.txt` | `beers/CMakeLists.txt` |  | portions |
| 1.15.1 | `highs/Highs.h` | `beers/lp_data/Highs.h` |  | whole file |
| 1.15.1 | `highs/lp_data/Highs.cpp` | `beers/lp_data/Highs.cpp` |  | whole file |
| 1.15.1 | `highs/lp_data/HighsInterface.cpp` | `beers/lp_data/HighsInterface.cpp` |  | whole file |
| 1.15.1 | `highs/lp_data/HighsLp.h` | `beers/lp_data/HighsLp.h` |  | whole file |
| 1.15.1 | `highs/lp_data/HighsOptions.cpp` | `beers/lp_data/BeersOptions.cpp` | `HighsOptions` -> `BeersOptions` | whole file |
| 1.15.1 | `highs/lp_data/HighsOptions.h` | `beers/lp_data/BeersOptions.h` | `HighsOptions` -> `BeersOptions` | whole file |
| 1.15.1 | `highs/lp_data/HighsSolution.cpp` | `beers/lp_data/HighsSimplex.cpp` |  | portions |
| 1.15.1 | `highs/mip/HighsCliqueTable.cpp` | `beers/check/TestCliquePartition.cpp` |  | portions |
| 1.15.1 | `highs/mip/HighsDebugSol.cpp` | `beers/bnb/DebugSolution.cpp` | `HighsDebugSol` -> `DebugSolution` | whole file |
| 1.15.1 | `highs/mip/HighsDebugSol.h` | `beers/bnb/DebugSolution.h` | `HighsDebugSol` -> `DebugSolution` | whole file |
| 1.15.1 | `highs/mip/HighsDomain.cpp` | `beers/bnb/VariableDomain.cpp` | `HighsDomain` -> `VariableDomain` | whole file |
| 1.15.1 | `highs/mip/HighsDomain.h` | `beers/bnb/VariableDomain.h` | `HighsDomain` -> `VariableDomain` | whole file |
| 1.15.1 | `highs/mip/HighsDomainChange.h` | `beers/bnb/DomainChange.h` | `HighsDomainChange` -> `DomainChange` | whole file |
| 1.15.1 | `highs/mip/HighsLpRelaxation.cpp` | `beers/bnb/LpRelaxation.cpp` | `HighsLpRelaxation` -> `LpRelaxation` | whole file |
| 1.15.1 | `highs/mip/HighsLpRelaxation.h` | `beers/bnb/LpRelaxation.h` | `HighsLpRelaxation` -> `LpRelaxation` | whole file |
| 1.15.1 | `highs/mip/HighsMipSolver.cpp` | `beers/bnb/BranchAndBound.cpp` | `HighsMipSolver` -> `BranchAndBound` | whole file |
| 1.15.1 | `highs/mip/HighsMipSolver.cpp` | `beers/bnb/TreeSearchDriver.cpp` |  | portions |
| 1.15.1 | `highs/mip/HighsMipSolver.h` | `beers/bnb/BranchAndBound.h` | `HighsMipSolver` -> `BranchAndBound` | whole file |
| 1.15.1 | `highs/mip/HighsMipSolverData.cpp` | `beers/bnb/BranchAndBoundData.cpp` | `HighsMipSolverData` -> `BranchAndBoundData` | whole file |
| 1.15.1 | `highs/mip/HighsMipSolverData.cpp` | `beers/bnb/BranchAndBoundDataCertify.cpp` |  | portions |
| 1.15.1 | `highs/mip/HighsMipSolverData.cpp` | `beers/bnb/BranchAndBoundDataRoot.cpp` |  | portions |
| 1.15.1 | `highs/mip/HighsMipSolverData.h` | `beers/bnb/BranchAndBoundData.h` | `HighsMipSolverData` -> `BranchAndBoundData` | whole file |
| 1.15.1 | `highs/mip/HighsMipWorker.cpp` | `beers/bnb/TreeWorker.cpp` | `HighsMipWorker` -> `TreeWorker` | whole file |
| 1.15.1 | `highs/mip/HighsMipWorker.h` | `beers/bnb/TreeWorker.h` | `HighsMipWorker` -> `TreeWorker` | whole file |
| 1.15.1 | `highs/mip/HighsNodeQueue.cpp` | `beers/bnb/NodeQueue.cpp` | `HighsNodeQueue` -> `NodeQueue` | whole file |
| 1.15.1 | `highs/mip/HighsNodeQueue.h` | `beers/bnb/NodeQueue.h` | `HighsNodeQueue` -> `NodeQueue` | whole file |
| 1.15.1 | `highs/mip/HighsSearch.cpp` | `beers/bnb/NodeSearch.cpp` | `HighsSearch` -> `NodeSearch` | whole file |
| 1.15.1 | `highs/mip/HighsSearch.h` | `beers/bnb/NodeSearch.h` | `HighsSearch` -> `NodeSearch` | whole file |
| 1.15.1 | `highs/mip/HighsSeparation.cpp` | `beers/bnb/CutSeparation.cpp` | `HighsSeparation` -> `CutSeparation` | whole file |
| 1.15.1 | `highs/mip/HighsSeparation.h` | `beers/bnb/CutSeparation.h` | `HighsSeparation` -> `CutSeparation` | whole file |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveAggregator.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveColStuffing.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveDependent.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveDominatedCols.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveDualFixing.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveEnumeration.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveImpliedBounds.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveImpliedInts.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveMatrix.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveParallelRowsAndCols.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveProbing.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveRowColReductions.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveSparsify.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveStrengthenIneq.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/PresolveVarBounds.cpp` |  | portions |
| 1.15.1 | `highs/presolve/HPresolve.cpp` | `beers/presolve/Presolver.cpp` | `HPresolve` -> `Presolver` | whole file |
| 1.15.1 | `highs/presolve/HPresolve.h` | `beers/presolve/Presolver.h` | `HPresolve` -> `Presolver` | whole file |
| 1.15.1 | `highs/presolve/HighsPostsolveStack.cpp` | `beers/presolve/PostsolveStack.cpp` | `HighsPostsolveStack` -> `PostsolveStack` | whole file |
| 1.15.1 | `highs/presolve/HighsPostsolveStack.h` | `beers/presolve/PostsolveStack.h` | `HighsPostsolveStack` -> `PostsolveStack` | whole file |
| 1.15.1 | `version.rc.in` | `version.rc.in` |  | portions |

### Unmodified HiGHS files

HiGHS files outside this block that Beers uses unmodified
(`UNMODIFIED_FILES` in `beers/tools/standalone_split.py`).  They carry no
Beers banner; `check` compares each with its HiGHS 1.15.1 file.

- `cmake/CheckAtomic.cmake`: byte-identical to HiGHS 1.15.1 `cmake/CheckAtomic.cmake`; used by `include(CheckAtomic)` in `beers/CMakeLists.txt`, a build script that is not installed.  HiGHS's copy carries no notice of its own.

## Patched files

| file | + | - | why |
|---|---:|---:|---|
| `README.md` | 16 | 212 | retitled with a note that it describes upstream HiGHS, not Beers; badges, Meson and Nix builds, the `highs` executable and the Python, C, C# and Fortran interface sections removed |
| `THIRD_PARTY_NOTICES.md` | 4 | 48 | removed the notices of AMD, CLI11, METIS and RCM, which the tree does not contain; added the notice of the LP file reader in `highs/io/filereaderlp`, which has its own licence |
| `check/CMakeLists.txt` | 48 | 452 | a working directory of its own for unit_tests_all, its pthread link under LTO; every test in the directory depends on unit-test-build; its tests carry the label upstream; removed the instance tests, the Fortran and C API tests and the GPU PDLP branch; removed TestRanging and TestModelProperties with the ranging and ill-conditioning analysis; removed TestCrossover with Highs::crossover; removed the extra unit test build (`BUILD_EXTRA_UNIT_TESTS`), whose `check/highs-unit-tests` is not part of the tree; removed TestDualize with the option it tested (`simplex_dualize_strategy`), which Beers does not register |
| `check/SpecialLps.h` | 0 | 10 | removed blendingMaxLp, used only by the removed ranging test |
| `check/TestBasis.cpp` | 12 | 150 | removed the Basis-file and Basis-read cases with the basis file reader and writer they tested; the restart helpers load the saved basis with setBasis only |
| `check/TestBasisSolves.cpp` | 2 | 7 | 2913 restarts from a saved basis with setBasis instead of a basis file, without the basis writer's status checks |
| `check/TestCallbacks.cpp` | 0 | 12 | removed the HiPO case of the interrupt callback test; removed a dev_run basis write |
| `check/TestCheckSolution.cpp` | 0 | 44 | removed read-lp-file-basis, which tests the basis file reader on a reordered LP file |
| `check/TestFilereader.cpp` | 51 | 96 | removed the matrix-hessian-image case with the PBM image writer it tested; handle-blank-space-names expects the blank-name warning from the solution write that the removed basis write gave; the free-against-fixed reader comparisons (filereader-free-format-parser-qp, filereader-free-format-parser-lp and the fixed read of filereader-integrality-constraints) are removed with the fixed-format MPS reader, and filereader-read-mps-qp reads qjh and qjh_quadobj against stored values; mps-warnings expects an error from the undefined rows R11 to R15 and the undefined column C10 of warnings.mps, and the warning status from a copy with those entries on R1 to R5 and without the bound on C10 |
| `check/TestHighsCDouble.cpp` | 31 | 0 | test case for the division of operands that are not normalised (port) |
| `check/TestHighsGFkSolve.cpp` | 59 | 0 | a case with long solutions: the entries visited, and the end at a limit |
| `check/TestHighsHash.cpp` | 39 | 0 | test case for hash tree common-element search with 16-bit hash collisions |
| `check/TestHighsModel.cpp` | 3 | 1 | test expects an error for quadratic objectives since the QP solver is removed |
| `check/TestHighsVersion.cpp` | 0 | 9 | removed the checks of the compilation date and of the third-party notice |
| `check/TestIO.cpp` | 2 | 7 | removed a commented-out log callback line; console-file-callback-log opens and closes its log file through the option log_file instead of Highs::openLogFile |
| `check/TestInfo.cpp` | 0 | 26 | removed info-md and the info file writes of highs-info |
| `check/TestIpm.cpp` | 58 | 26 | removed the PDLP and HiPO solves of the infeasibility test; test-3397 of v1.16.0: IPX stops on an unbounded LP with free columns and solves an LP whose gap stalls (port) |
| `check/TestIpx.cpp` | 1 | 0 | IPX test sets an unlimited time limit |
| `check/TestLpSolvers.cpp` | 2 | 142 | removed the PDLP and HiPO checks (those solver names are rejected) and the standard-form LP tests; removed the basis file options from highs-files-lp |
| `check/TestMain.cpp` | 30 | 5 | test runner pins the simplex solver and can select the Beers LP engine |
| `check/TestMipSolver.cpp` | 157 | 132 | removed the PDLP and HiPO cases and the mip_ipm_solver option checks; removed a dev_run info write; removed MIP-get-saved-solutions, MIP-get-saved-solutions-presolve and the ZI-round and shifting case with the options they tested, and the setting of `mip_search_simulate_concurrency`; Beers does not register these options; adds MIP-start-off-presolve-fixing, MIP-start-better-than-postsolve and MIP-start-postsolve-infeasible, starts that contradict a presolve fixing |
| `check/TestOptions.cpp` | 43 | 136 | removed the PDLP and HiPO option tests; removed the options file cases (definitions-md, inf-value-options, incomplete-options-file-line) and the options file load and writes of internal-options and highs-options; double option text is a whole number, so `e12` and `12e` are refused; the bool option tests use `use_warm_start` in place of the removed `mps_parser_type_free` |
| `check/TestPresolve.cpp` | 2 | 50 | removed a commented-out call of getPresolveOrigRowsIndex; write-presolved-model passes the presolved model to the second solver object with getPresolvedModel instead of a model file; removed presolve-only-at-root, lifting-for-probing and the `presolve_remove_slacks` half of presolve-slacks with the options they tested, which Beers does not register |
| `check/TestPresolveRules.cpp` | 2 | 7 | removed the HiPDLP solve of the presolve-rules loop; test-col-stuffing runs without setting `presolve_rule_test`, which Beers does not register |
| `check/TestRays.cpp` | 0 | 50 | removed the infeasible-QP ray test |
| `check/TestRunData.cpp` | 0 | 27 | removed run-data-md and the run data file writes of highs-run-data |
| `check/TestSpecialLps.cpp` | 2 | 21 | removed HiPO and PDLP cases from special LP tests |
| `check/TestUserScale.cpp` | 0 | 59 | removed the QP user-scale tests |
| `examples/CMakeLists.txt` | 8 | 14 | builds the Beers user-heuristic example; removed the C and Python example builds |
| `extern/README.md` | 5 | 184 | rewritten for the remaining third-party code: dropped the app, highs_extras and GPU entries, names the users of Catch |
| `highs/HConfig.h.in` | 0 | 4 | removed the PDLP, HiPO and extras-library configuration macros |
| `highs/HighsRun.md` | 6 | 26 | describes the run actions without the removed `highs` executable, IIS writing and multiple objectives |
| `highs/io/FilereaderLp.cpp` | 2 | 0 | logs the message of the LP reader's error |
| `highs/io/FilereaderMps.cpp` | 22 | 52 | reads every MPS file through the free-format reader: removed the fixed-format reader branch, the hand-over to it and the option `mps_parser_type_free`; the writer takes no format argument |
| `highs/io/HMPSIO.cpp` | 5 | 562 | removed the fixed-format MPS reader (readMps, load_mpsLine and their helpers); the writer writes free format only: removed its fixed-format argument and the name-length checks of the fixed format |
| `highs/io/HMPSIO.h` | 2 | 31 | removed the declarations of the fixed-format MPS reader and its field-position constants; the writers take no format argument |
| `highs/io/HMpsFF.cpp` | 388 | 303 | speedup of the free-format MPS reader; reads the clock only every 1024th timeout check; removed allZeroed (no caller); removed the comment stripping behind a switch fixed to false; reads its numbers in the classic locale and refuses a word that is not a number, naming the line, the section and the word (classicStrictNumber), and an infinite cost, matrix, quadratic, cone or SOS value or objective constant; the only MPS reader: no hand-over to a fixed-format reader and no spacing test of COLUMNS lines; an entry of a row that ROWS does not define in COLUMNS, RHS or RANGES is an error naming the line (no warning and no ignored entry); text after a row name or after the last field of a COLUMNS, RHS, RANGES or BOUNDS line, an undefined row followed by a word that is not a number or on a line of the wrong length, a COLUMNS entry without a value and a COLUMNS value that does not start like a number are errors naming the line, with the advice to replace the blanks of a name with a space; a number after an MI, PL, BV or FR column is ignored; an RHS entry of a free row is ignored with a warning naming the line (it set the objective constant); a bound on a column that COLUMNS does not define is an error naming the line (no column is added); the warning flag accumulates over the sections |
| `highs/io/HMpsFF.h` | 35 | 9 | speedup of the free-format MPS reader: clock-read counter member; removed allZeroed (no caller) and the declaration of parseFile, which has no definition; removed mps_comment_chars, read only by that stripping; getValue reports whether the word is a number, finite where the section needs it; line count member; removed the fixed-format return code and parse key; undefinedRow, undefinedColumn, textAfterLastField and noColumnValue |
| `highs/io/HighsIO.cpp` | 3 | 54 | removed external-API and BLAS banner; plain third-party notice line; removed highsReportLogOptions (no caller); removed highsInsertMdEscapes and highsInsertMdId, used only by the removed Markdown writers of options, info and run data |
| `highs/io/HighsIO.h` | 0 | 4 | removed highsReportLogOptions (no caller); removed highsInsertMdEscapes and highsInsertMdId |
| `highs/io/filereaderlp/reader.cpp` | 55 | 10 | the LP reader reads its numbers in the classic locale; a number is a decimal number, or inf or infinity as a whole word (classicNumberLength), and a number directly followed by a period or a comma is an error naming the line; an infinite coefficient or constant of an expression is an error naming its line (tokens carry their line) |
| `highs/ipm/IpxWrapper.cpp` | 23 | 408 | removed the HiPO wrapper; records the IPX centring status; 1.16 port: free-row index bound check and slack columns on the reduced row indices; prices each IPX solve in simplex ticks (ipxWork) and hands it to the solver object (#560) |
| `highs/ipm/IpxWrapper.h` | 11 | 27 | removed the HiPO wrapper declarations; declares ipxWork and its constants and the work out-parameter (#560) |
| `highs/ipm/basiclu/basiclu.h` | 10 | 5 | equal to v1.16.0 (port); removed the includes of basiclu_solve_sparse and of the object solve and update functions (no caller) |
| `highs/ipm/basiclu/basiclu_factorize.h` | 9 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/basiclu_object.c` | 0 | 101 | removed basiclu_obj_solve_dense, basiclu_obj_solve_sparse, basiclu_obj_solve_for_update and basiclu_obj_update (no caller) |
| `highs/ipm/basiclu/lu_build_factors.c` | 1 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_factorize_bump.c` | 4 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_initialize.c` | 2 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_internal.c` | 7 | 1 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_internal.h` | 8 | 7 | equal to v1.16.1 (port); removed lu_solve_sparse (its only caller basiclu_solve_sparse is removed) |
| `highs/ipm/basiclu/lu_setup_bump.c` | 1 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_singletons.c` | 1 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/basiclu_wrapper.cc` | 102 | 4 | v1.16.0 (port); counts the LU operations of factorizations and solves (#560) |
| `highs/ipm/ipx/basiclu_wrapper.h` | 15 | 0 | v1.16.0 (port); counts the LU operations of factorizations and solves (#560) |
| `highs/ipm/ipx/basis.cc` | 84 | 57 | v1.16.1 (port); counts the entries TableauRow visits and reports the LU work (#560) |
| `highs/ipm/ipx/basis.h` | 10 | 15 | v1.16.0 (port); counts the entries TableauRow visits and reports the LU work (#560) |
| `highs/ipm/ipx/control.cc` | 0 | 4 | removed the parameters getter (no caller) |
| `highs/ipm/ipx/control.h` | 1 | 1 | time limit accessor for IPX; removed the parameters getter (no caller) |
| `highs/ipm/ipx/crossover.cc` | 4 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/forrest_tomlin.cc` | 14 | 0 | v1.16.0 (port); the LU work accessor, zero here (unused with lu_kernel 0) (#560) |
| `highs/ipm/ipx/forrest_tomlin.h` | 5 | 0 | v1.16.0 (port); the LU work accessor, zero here (unused with lu_kernel 0) (#560) |
| `highs/ipm/ipx/guess_basis.cc` | 16 | 7 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/guess_basis.h` | 1 | 1 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/info.cc` | 2 | 0 | prints the two work counters (#560) |
| `highs/ipm/ipx/ipm.cc` | 37 | 3 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/ipx_info.h` | 2 | 0 | two work counters, tableau-row entries and LU operations (#560) |
| `highs/ipm/ipx/iterate.cc` | 1 | 1 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/kkt_solver_basis.cc` | 10 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/lp_solver.cc` | 4 | 244 | removed LoadIPMStartingPoint with MakeIPMStartingPointValid, GetParameters, GetIterate, GetBasis, GetKKTMatrix and SymbolicInvert, which only the removed C interface called; removed CrossoverFromStartingPoint, which only Highs::crossover called; fills the work counters at the end of every solve (#560) |
| `highs/ipm/ipx/lp_solver.h` | 2 | 93 | removed LoadIPMStartingPoint, GetParameters, GetIterate, GetBasis, GetKKTMatrix and SymbolicInvert, which only the removed C interface called; removed CrossoverFromStartingPoint, which only Highs::crossover called |
| `highs/ipm/ipx/lu_update.cc` | 12 | 0 | v1.16.0 (port); the LU work accessor (#560) |
| `highs/ipm/ipx/lu_update.h` | 9 | 0 | v1.16.0 (port); the LU work accessor (#560) |
| `highs/ipm/ipx/model.cc` | 0 | 259 | removed PresolveIPMStartingPoint and PresolveStartingPoint with the point scaling and dualization only they used (their callers are removed) |
| `highs/ipm/ipx/model.h` | 0 | 60 | removed PresolveIPMStartingPoint and PresolveStartingPoint with the point scaling and dualization only they used (their callers are removed) |
| `highs/ipm/ipx/splitted_normal_matrix.cc` | 63 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/splitted_normal_matrix.h` | 8 | 2 | equal to v1.16.0 (port) |
| `highs/lp_data/HConst.h` | 19 | 92 | kHighsInvMacheps, centring status enum, memory-stop model status; removed the PDLP, HiPO, QP, IIS, refactor-pivot and model-analysis constants; removed the analysis-level bits for solver time, NLA time, MIP data and presolve time, which nothing reads; removed kRangingValueToStringTolerance |
| `highs/lp_data/HStruct.h` | 0 | 38 | removed RefactorInfo, HotStart and HighsLinearObjective (refactor reuse, hot start, multiple objectives); removed HighsLpMods::isClear (no caller); removed HighsIllConditioning and its record |
| `highs/lp_data/HighsCallback.cpp` | 37 | 0 | resets the Beers callback fields; trySolution through the user-solution certifier; a cloned solver keeps the host's simplex solver |
| `highs/lp_data/HighsCallback.h` | 105 | 2 | Beers callback fields: MIP solution query origins for dives, root rounds and points for the completion, the heuristic hook and the node query frequency, synthetic ticks, the alternative root point, effective bounds, node depth, user-solution certification |
| `highs/lp_data/HighsInfo.cpp` | 2 | 76 | IPM centring status info field; removed writeInfoToFile and reportInfo (the info file writer); removed the PDLP and QP iteration counts, which no solver of the tree sets |
| `highs/lp_data/HighsInfo.h` | 8 | 29 | IPM centring status info record; initialises valid flag; removed writeInfoToFile and reportInfo (the info file writer); removed the PDLP and QP iteration count records, which no solver of the tree sets |
| `highs/lp_data/HighsInfoDebug.cpp` | 1 | 0 | handles the memory-stop model status |
| `highs/lp_data/HighsLp.cpp` | 3 | 15 | bilevel pair data counted in emptiness and cleared with the LP; removed HighsLpMods::isClear (no caller) |
| `highs/lp_data/HighsLpSolverObject.h` | 15 | 2 | solver object carries the Beers simplex solver, the solve kind, the IPM basis clean-up flag and the IPX work of the solve (#560) |
| `highs/lp_data/HighsLpUtils.cpp` | 76 | 254 | accepts all-continuous integrality with complementarity pairs; no presolve reduction summary for bilevel models; removed the LP analysis (analyseLp); removed getLpCosts, getLpColBounds and getLpMatrixCoefficient (no caller); removed removeRowsOfCountOne, called only behind a switch fixed to false; removed readBasisFile (its caller Highs::readBasis is removed); the solution file reader reads its numbers in the classic locale and refuses a value that is not a number, and a count or index that is not an integer |
| `highs/lp_data/HighsLpUtils.h` | 4 | 18 | removed analyseLp; removed getLpCosts, getLpColBounds and getLpMatrixCoefficient (no caller); removed removeRowsOfCountOne; removed readBasisFile; the solution line readers take the log options |
| `highs/lp_data/HighsModelUtils.cpp` | 5 | 126 | memory-stop model status text and return status; removed analyseModelBounds; removed checkedVarHighsNonbasicStatus (no caller); removed hasNamesWithSpaces and maxNameLength of an LP (their callers, the fixed-format MPS reader and writer, are removed) |
| `highs/lp_data/HighsModelUtils.h` | 0 | 12 | removed analyseModelBounds; removed checkedVarHighsNonbasicStatus (no caller); removed hasNamesWithSpaces and maxNameLength of an LP |
| `highs/lp_data/HighsRunData.cpp` | 0 | 83 | removed writeRunDataToFile and reportRunData (the run data file writer) |
| `highs/lp_data/HighsRunData.h` | 0 | 18 | removed writeRunDataToFile and reportRunData (the run data file writer) |
| `highs/lp_data/HighsSolution.cpp` | 6 | 107 | removed the PDLP wording of the solution checks; IPX may solve fewer rows than the LP (assert); formSimplexLpBasisAndFactor lives with the HiGHS simplex adapter (HighsSimplex.cpp); removed lpNoBasisKktCheck (no caller); removed the KKT report behind the switch printf_kkt, fixed to false |
| `highs/lp_data/HighsSolution.h` | 0 | 4 | removed lpNoBasisKktCheck (no caller) |
| `highs/lp_data/HighsSolve.cpp` | 22 | 101 | removed the PDLP and HiPO dispatch; simplex solves go through the object's simplex solver with a solve kind; the IPM clean-up honours the object's clean-up flag |
| `highs/lp_data/HighsSolve.h` | 0 | 4 | removed usePdlp and useHipo |
| `highs/mip/HighsCliqueTable.cpp` | 410 | 124 | several size-two cliques per edge in linked lists; the last active member of an equality clique is fixed before the clique is removed; clique extraction in compensated arithmetic with a scaled bound tolerance; cut rows recognised through the postsolve stack; row-bound changes on the domain stack skipped; clique partition through a neighbourhood index with work accounting and a time-limit stop; clique and variable-bound extraction from the rows stops at the time limit; no open-node pruning on a new edge (the forked node queue keeps no per-column node lists); cuts carry their sense; a probe-thread note; fixSubstitutedCols fixes the other column of a substitution with one fixed column (port); the variable-bound test from the rows skips the compensated division for a continuous column when a product with a safety margin shows that the test fails |
| `highs/mip/HighsCliqueTable.h` | 32 | 5 | size-two clique lists; clique partition with a clique index and a time-limit stop; removed getPresolveFlag and getNumFixings (no caller); fixSubstitutedCols (port) |
| `highs/mip/HighsConflictPool.cpp` | 49 | 1 | conflicts with row entries are not stored or synchronised; debugCheckStoredConflict hook on every stored conflict |
| `highs/mip/HighsConflictPool.h` | 0 | 4 | removed getModificationCount (no caller) |
| `highs/mip/HighsCutGeneration.cpp` | 75 | 65 | exact cut right-hand side (compensated products, transformed right-hand side in HighsCDouble, huge bound products rejected); tiny coefficients dropped through safeDropTinyCoefficients, optionally skipped; cuts carry their sense; counts the row entries it scans for mixed-integer rounding cuts |
| `highs/mip/HighsCutGeneration.h` | 26 | 3 | skipTinyDrop option for cut postprocessing and the finalized cut; counts the row entries it scans for mixed-integer rounding cuts |
| `highs/mip/HighsCutPool.cpp` | 67 | 3 | deferred cut retraction and slot generations; addCut takes the cut's sense (a >= cut is negated); counts of a cut family's additions and deletions |
| `highs/mip/HighsCutPool.h` | 64 | 8 | cut retraction, slot generations and cut-family counters; addCut takes the cut's sense (CutSense); agelim clamped to at least 1 in the ageDistribution resize; removed getRowNormalization (no caller) |
| `highs/mip/HighsFeasibilityJump.cpp` | 22 | 7 | runs on a given model, the solving model or the part of a pair model that its rows connect to the integer columns; there the point goes to the completion instead of the incumbent, and the call books its effort and stops at the heuristic ledger's cap |
| `highs/mip/HighsGFkSolve.h` | 62 | 20 | a back substitution scans the entries of the factor rows against a dense solution instead of searching each solution entry in each row; the caller can count the entries visited and end the solve |
| `highs/mip/HighsImplications.cpp` | 99 | 21 | debug-solution check of probing implications; row entries skipped when harvesting implications; a probe restores both changed lists after its backtrack; best variable bounds from plain LP value and dual vectors; cuts carry their sense |
| `highs/mip/HighsImplications.h` | 21 | 9 | best variable bound lookups take plain LP value/dual vectors; getVarBounds lists the variable bounds of a column (for tests) |
| `highs/mip/HighsLpAggregator.cpp` | 19 | 7 | LP aggregator reads the relaxation's views and drops a term only when it is negligible over the column's global bounds; counts the row entries it handles, the measure of the separators' work; holds the limit of the separators' work and tests it with the time limit |
| `highs/mip/HighsLpAggregator.h` | 30 | 1 | LP aggregator holds the global domain and the count of handled row entries, and the limit of the separators' work |
| `highs/mip/HighsModkSeparator.cpp` | 36 | 26 | mod-k separator reads the LP through relaxation views; it books the solve modulo k and its cut generation as separator work and stops at the work and time limits |
| `highs/mip/HighsObjectiveFunction.cpp` | 3 | 2 | objective function passes the MIP solver to the clique partition (its time-limit stop) |
| `highs/mip/HighsObjectiveFunction.h` | 1 | 0 | objective function stores the MIP solver pointer |
| `highs/mip/HighsPathSeparator.cpp` | 63 | 53 | path separator reads the LP through the relaxation's views; exact cut right-hand sides (HighsCDouble path right-hand sides, multi-row transform, a cut whose untransform fails is dropped); it stops at the work and time limits of the separators |
| `highs/mip/HighsPrimalHeuristics.cpp` | 153 | 77 | a sub-MIP inherits the exact strong-duality rows (`sd_exact_rows`; the callers decide where the heuristics run, `BranchAndBoundData::stockHeuristicsApply`, #559); the heuristic ledger's cap of the calling stock heuristic lowers each sub-MIP's LP iteration limit, the sub-MIP's price is booked on the worker, RENS and RINS stop retrying once the cap is used, and the rounding LPs' iterations are booked for the call's price (#559); the sub-MIP takes its LP by value, inherits the LP iteration limit of a budgeted parent, keeps pair lineage and counts its separation statistics into those of the solve that started it; heuristic LPs set their bounds in one range call and use the Beers LP heuristic and dive contexts; fixing-rate observations under a mutex; row entries on the domain stack skipped; root reduced-cost fixing returns at once on an infeasible global domain, as RENS and RINS do (#459); removed the fixing-rate observation getters (no caller); the depth-first search of RENS and RINS stops after 1000 nodes (port); on a pair model whose points the completion takes, a sub-MIP searches the part of the model its rows connect to the integer columns and its point goes to the completion |
| `highs/mip/HighsPrimalHeuristics.h` | 20 | 12 | mutex for the shared fixing-rate observations; sub-MIP takes its LP by value; declaration of the complementarity LNS; removed the fixing-rate observation getters and getHeuristicRandom (no caller) |
| `highs/mip/HighsPseudocost.h` | 27 | 24 | pseudocost estimate for pushing a column down by a given distance; removed the observation-count, one-sided reliability and conflict-score getters (no caller) |
| `highs/mip/HighsRedcostFixing.cpp` | 37 | 31 | equal to v1.16.0 (port) |
| `highs/mip/HighsSeparator.cpp` | 2 | 1 | separator stores its name |
| `highs/mip/HighsSeparator.h` | 35 | 1 | separator name, node depth pointer, per-kind cut breakdown and counter reset for the solving report; removed getClockIndex (no caller) |
| `highs/mip/HighsTableauSeparator.cpp` | 11 | 10 | tableau separator reads the factorization, basis and edge weights through the relaxation's interface; it stops at the work and time limits of the separators |
| `highs/mip/HighsTransformedLp.cpp` | 111 | 32 | exact right-hand side: transform and untransform carry it in HighsCDouble; a redundant variable bound falls back to the simple bound; same-bound option for the multi-row transform of the path separator; negligible terms by termIsZero; LP point and slack bounds read through the relaxation; integral columns' bounds read after the variable-bound clean-up |
| `highs/mip/HighsTransformedLp.h` | 21 | 1 | exact cut right-hand side (HighsCDouble overloads of transform and untransform); unused bound type and multi-row transform start for the path separator |
| `highs/mip/MipTimer.h` | 0 | 426 | removed the HiPO clocks and the MipTimer class (MIP clock set-up and reports) |
| `highs/mip/feasibilityjump.hh` | 21 | 9 | the v1.16.0 file apart from callbacks passed by value: valid-range bounds for negative coefficients, score-sign fixes, a UINT_MAX loop exit, integer variable index in the row check, equality rows kept |
| `highs/model/HighsHessian.cpp` | 0 | 23 | removed scaleOk and isDiagonal (no caller) |
| `highs/model/HighsHessian.h` | 0 | 3 | removed scaleOk and isDiagonal (no caller) |
| `highs/model/HighsHessianUtils.cpp` | 0 | 66 | removed triangularToSquareHessian (no caller) |
| `highs/model/HighsHessianUtils.h` | 0 | 3 | removed triangularToSquareHessian (no caller) |
| `highs/parallel/HighsBinarySemaphore.h` | 8 | 4 | memory-ordering correctness fix in binary semaphore |
| `highs/parallel/HighsParallel.h` | 22 | 7 | cached default thread count (HIGHS_NO_DEFAULT_THREADS gives one); thread count of the executor the calling thread is attached to |
| `highs/parallel/HighsTaskExecutor.h` | 8 | 0 | query whether the calling thread has an executor |
| `highs/presolve/HPresolveAnalysis.cpp` | 0 | 17 | removed the rule-log reports behind switches fixed to false |
| `highs/presolve/HPresolveAnalysis.h` | 0 | 1 | removed the declaration of presolveReductionTypeToString, which has no definition |
| `highs/presolve/HighsSymmetry.cpp` | 54 | 4 | symmetry detection counts its work and stops on a stop check (empty result, stacks unwound); orbitope branching column on raw-pointer bounds |
| `highs/presolve/HighsSymmetry.h` | 29 | 17 | stop-check callback and raw-pointer bounds for symmetry detection; removed the component getters and the declaration of isomorphicToFirstLeave, which has no definition |
| `highs/presolve/PresolveComponent.cpp` | 4 | 7 | matrix edit limit and count; removed unused dual negation |
| `highs/presolve/PresolveComponent.h` | 4 | 2 | matrix edit counters; removed unused dual negation |
| `highs/simplex/HEkk.cpp` | 53 | 518 | work counters for the deterministic work clock (factor build ticks, price scan work); removed the row-extension option, the refactor-info hot start, the primal phase-1 dual store, the simplex analysis records and the algorithm argument of isBadBasisChange; an added row's basis status may be nonbasic (assert); removed clearEkkControlInfo, clearEkkNlaInfo and setNlaPointersForTrans (no caller); removed the simplex and factor timers, the hand-set debug reports (solve, time, basis, iteration, dual and proof reports), the DSE and rank-deficiency checks behind switches fixed to false, and debugReportInitialBasis; removed unscaleSimplex, used only by the ranging; removed the iterative refinement of the proof row behind a switch fixed to false and the dual-feasibility debug flag of setBasis (kDebugMipNodeDualFeasible, fixed to false) |
| `highs/simplex/HEkk.h` | 27 | 42 | work counters for the deterministic work clock; removed the refactor-info hot start, the primal phase-1 dual store and the algorithm argument of isBadBasisChange; removed clearEkkControlInfo, clearEkkNlaInfo, setNlaPointersForTrans, appendColsToVectors, appendRowsToVectors, getSimplexBasis and debugRowMatrix (no caller) and the declaration of getScalePointer, which has no definition; removed the simplex and factor timers and the debug-report flags and methods (debugReporting, timeReporting, debugComputeDual, debugReportInitialBasis, debugSimplexDualInfeasible); removed unscaleSimplex; removed debug_dual_feasible, set only behind a switch fixed to false |
| `highs/simplex/HEkkDebug.cpp` | 0 | 282 | removed debugRowMatrix (no caller); removed the debug reports (debugReporting, timeReporting, debugComputeDual, debugReportInitialBasis, debugSimplexDualInfeasible); debugInitialise keeps the solve counter |
| `highs/simplex/HEkkDual.cpp` | 65 | 277 | work counters for the deterministic work clock; dual phase 1 clears the free list; CHUZC stops at the time limit; removed the simplex analysis records; removed the simplex and factor timers and the iteration debug reports; removed the dual-feasibility warning read only from debug_dual_feasible |
| `highs/simplex/HEkkDualMulti.cpp` | 7 | 52 | work counters for the deterministic work clock; removed the simplex analysis records; removed the simplex and factor timers |
| `highs/simplex/HEkkDualRHS.cpp` | 1 | 25 | removed the simplex timer and a report switch fixed to false |
| `highs/simplex/HEkkDualRow.cpp` | 2 | 69 | removed the CHUZC analysis counters; removed debugFindInWorkData (no caller); removed the simplex and factor timers, the BFRT reports and the Devex weight report |
| `highs/simplex/HEkkDualRow.h` | 0 | 9 | removed debugFindInWorkData (no caller) and the declarations of reportWorkDataAndGroup and compareWorkDataAndGroup, which have no definition |
| `highs/simplex/HEkkInterface.cpp` | 0 | 13 | removed appendColsToVectors and appendRowsToVectors (no caller) |
| `highs/simplex/HEkkPrimal.cpp` | 38 | 243 | work counters for the deterministic work clock; removed the primal phase-1 dual store and the simplex analysis records; removed the simplex and factor timers, the iteration, hyper-CHUZC, col_aq and phase reports and the local iteration report |
| `highs/simplex/HEkkPrimal.h` | 0 | 4 | removed the hyper-CHUZC report switch and the local iteration report |
| `highs/simplex/HSimplex.cpp` | 0 | 5 | removed unscaleSimplexCost (no caller) |
| `highs/simplex/HSimplex.h` | 0 | 1 | removed unscaleSimplexCost (no caller) |
| `highs/simplex/HSimplexNla.cpp` | 16 | 86 | the per-solve LP check runs only at debug level cheap or higher; removed adding rows to the factorization and the refactor_info_.clear() call; removed setBasicIndexPointers (no caller); removed the simplex and factor timers, the DSE check and reportVector |
| `highs/simplex/HSimplexNla.h` | 4 | 17 | removed addRows; removed setBasicIndexPointers (no caller) and the declarations of passLpPointer and passScalePointer, which have no definition; removed the factor-timer arguments and reportVector |
| `highs/simplex/HighsSimplexAnalysis.cpp` | 2 | 1016 | removed the simplex analysis and reporting (operation, iteration and transformation-stage records); removed the simplex and factor timers |
| `highs/simplex/HighsSimplexAnalysis.h` | 2 | 253 | removed the simplex analysis and reporting (operation, iteration and transformation-stage records); removed the declaration of reportFreeListSize, which has no definition; removed the simplex and factor timers |
| `highs/simplex/SimplexConst.h` | 0 | 36 | removed the crash-strategy and NLA-operation enums; removed kDebugMipNodeDualFeasible, a switch fixed to false |
| `highs/util/HFactor.cpp` | 106 | 294 | work limit and kernel work counter in the factorization build, with the time check by pivot count or work; synthetic tick of the update; basic_index permuted through a buffer; removed the refactor-info reuse; removed the factor timer and the LU, progress, unit, singleton and Markowitz reports behind switches fixed to false |
| `highs/util/HFactor.h` | 52 | 61 | work limit, time limit and kernel work counter in the factorization; a column's minimum pivot respects the absolute pivot tolerance; removed addCols, deleteNonbasicCols, addRows, the refactor info and rebuild; removed getBaseIndex and invalidAMatrixAction (no caller) and the declaration of buildReportRankDeficiency, which has no definition; removed the factor-timer arguments |
| `highs/util/HFactorUtils.cpp` | 0 | 5 | removed refactor-info reuse; removed invalidAMatrixAction (no caller) |
| `highs/util/HVectorBase.h` | 1 | 1 | initialises packFlag |
| `highs/util/HighsComponent.h` | 0 | 2 | removed getData (no caller) and the declaration of setOptions, which has no definition |
| `highs/util/HighsHash.h` | 25 | 25 | precomputable sparse hash index factor; removed sparse_inverse_combine32 (no caller) |
| `highs/util/HighsHashTree.h` | 26 | 25 | common-element search compares every entry with the same 16-bit hash (collision fix); copying a list leaf with one node no longer reads past it; removed set_hash_chunk and get_num_entries (no caller) |
| `highs/util/HighsLinearSumBounds.h` | 160 | 96 | scale replaces sumScaled: a factor that is not a power of two removes the terms of the scaled row or column, scales, and adds them again with the stored coefficients (port) |
| `highs/util/HighsSparseMatrix.cpp` | 4 | 51 | removed createColwise (no caller); productQuad forms each product in compensated arithmetic (port) |
| `highs/util/HighsSparseMatrix.h` | 0 | 3 | removed createColwise (no caller) and the declaration of assessDimensions, which has no definition |
| `highs/util/HighsSparseVectorSum.h` | 4 | 1 | templated value accessor for exact sums |
| `highs/util/HighsTimer.h` | 3 | 35 | removed the HiPO analytic-centre clock (the IPX one takes its number); removed resetHighsTimer and writeAllClocks |
| `highs/util/HighsUtils.cpp` | 9 | 658 | termIsZero (negligible-term test over the column's bounds); the matrix nonzero count read from the column starts (correctness fix); removed the value-distribution, scatter-data, percentage and matrix-sparsity analysis; removed getNorm2 (no caller) |
| `highs/util/HighsUtils.h` | 5 | 83 | termIsZero declaration; removed the value-distribution, scatter-data, percentage and matrix-sparsity analysis; removed getNorm2 (no caller) |
| `highs/util/stringutil.cpp` | 110 | 17 | speedup of the free-format MPS reader: character-set table scanning |
| `highs/util/stringutil.h` | 4 | 20 | first_word helper for single-pass scanning; removed joinString and the text table's numColumns and sortRows (no caller) |

## Mechanical renames

The rename map [`beers/tools/rename-map.tsv`](../../beers/tools/rename-map.tsv)
applies to this block too.  Each patch above is taken against the v1.15.1 file
with the map applied, so it shows only the real changes; a file that differs
from v1.15.1 by the map alone has no patch and is listed below the table.
Generated from the map: the rows that change at least one vendored file.

| kind | old name | new name | flags | vendored files |
|---|---|---|---|---:|
| move | `beers/forked/presolve/HPresolve.h` | `beers/presolve/HPresolve.h` | - | 3 |
| move | `beers/forked/presolve/HighsPostsolveStack.h` | `beers/presolve/HighsPostsolveStack.h` | - | 2 |
| dir | `beers/forked/mip` | `beers/bnb` | - | 21 |
| file | `beers/bnb/HighsMipSolver.h` | `beers/bnb/BranchAndBound.h` | - | 3 |
| file | `beers/bnb/HighsMipSolverData.h` | `beers/bnb/BranchAndBoundData.h` | - | 14 |
| token | `HighsMipSolverData` | `BranchAndBoundData` | strings | 1 |
| token | `HighsMipSolver` | `BranchAndBound` | strings | 22 |
| token | `HighsMipWorker` | `TreeWorker` | strings | 2 |
| file | `beers/bnb/HighsDomain.h` | `beers/bnb/VariableDomain.h` | - | 9 |
| file | `beers/bnb/HighsLpRelaxation.h` | `beers/bnb/LpRelaxation.h` | - | 7 |
| token | `HighsSearch` | `NodeSearch` | strings | 1 |
| token | `HighsDomain` | `VariableDomain` | strings | 19 |
| token | `HighsLpRelaxation` | `LpRelaxation` | strings | 21 |
| file | `beers/presolve/HPresolve.h` | `beers/presolve/Presolver.h` | - | 3 |
| file | `beers/presolve/HPresolve.cpp` | `beers/presolve/Presolver.cpp` | - | 1 |
| file | `beers/presolve/HighsPostsolveStack.h` | `beers/presolve/PostsolveStack.h` | - | 2 |
| token | `HPresolve` | `Presolver` | strings | 4 |
| token | `HighsPostsolveStack` | `PostsolveStack` | strings | 6 |
| fork | `third_party/highs/highs/mip/HighsDomainChange.h` | `beers/bnb/DomainChange.h` | - | 3 |
| token | `HighsDomainChange` | `DomainChange` | strings | 7 |
| token | `HighsOptions` | `BeersOptions` | strings | 55 |

Files verbatim up to the rename map (class R in the manifest):

- `check/TestHighsHessian.cpp`
- `check/TestLpModification.cpp`
- `check/TestLpValidation.cpp`
- `highs/io/Filereader.h`
- `highs/io/FilereaderLp.h`
- `highs/io/FilereaderMps.h`
- `highs/lp_data/HighsInfoDebug.h`
- `highs/lp_data/HighsSolutionDebug.cpp`
- `highs/lp_data/HighsSolutionDebug.h`
- `highs/mip/HighsModkSeparator.h`
- `highs/mip/HighsPathSeparator.h`
- `highs/mip/HighsPseudocost.cpp`
- `highs/mip/HighsRedcostFixing.h`
- `highs/mip/HighsTableauSeparator.h`
- `highs/presolve/HPresolveTest.cpp`
- `highs/simplex/HApp.h`
- `highs/simplex/HSimplexDebug.cpp`
- `highs/simplex/HSimplexDebug.h`
- `highs/simplex/HSimplexNlaDebug.cpp`
- `highs/simplex/SimplexStruct.h`

## Forwarding headers

Files at the upstream path of a forked file whose whole content is one include of the Beers header, so that upstream's spelling of the include keeps working.

- `highs/Highs.h` includes `beers/lp_data/Highs.h`
- `highs/lp_data/HighsLp.h` includes `beers/lp_data/HighsLp.h`
- `highs/lp_data/HighsOptions.h` includes `beers/lp_data/BeersOptions.h`

## Files written for Beers

Beers files that live in this block, because they are generic utilities.

- `highs/util/ClassicLocale.cpp`: numbers in text in the classic locale for the file readers and writers and the option text, and the strict number and integer grammar of the readers
- `highs/util/ClassicLocale.h`: numbers in text in the classic locale for the file readers and writers and the option text, and the strict number and integer grammar of the readers

## Files from v1.16.0

Files with no v1.15.1 counterpart, identical to v1.16.0 (ported test instances).

- `check/instances/3359.mps`
- `check/instances/dominated-cols-container-overflow.mps`
- `check/instances/issue-2300.mps`
- `check/instances/issue-2900.mps`
- `check/instances/issue-3170.mps`
- `check/instances/issue-3171.mps`
- `check/instances/issue-3433.mps`
- `check/instances/issue-3451.mps`
- `check/instances/issue-3461.mps`
- `check/instances/issue-3478.lp`
- `check/instances/large-int-bounds.lp`

## Files from later releases

Files that are the file of the same path in a later upstream
release (`LATER_RELEASE_FILES` in
`beers/tools/standalone_split.py`), which names the release and
the git blob id of each.  They have no patch record.  `check` wants the
file and its manifest row to carry that blob id, and compares it with the
release's tag when the tag is there.

| file | HiGHS | blob |
|---|---|---|
| `check/instances/3768.mps` | 1.16.1 | `ba4ce526e527692e17c559d777608f8113321756` |
| `highs/ipm/basiclu/lu_dfs.c` | 1.16.1 | `4777c563683be84ca35371982ab55c835ec73c26` |
| `highs/ipm/basiclu/lu_pivot.c` | 1.16.1 | `cc92ebfd94baf74a5de4ba0dea09c698176b091c` |
| `highs/ipm/ipx/sparse_utils.cc` | 1.16.1 | `29691fadcf41e795b6f4191cfc09bd9a13e487b0` |
| `highs/ipm/ipx/sparse_utils.h` | 1.16.1 | `fbfe1b5ea213fed21318df9eed5f15ad43c4ae13` |
| `highs/util/HighsCDouble.h` | 1.16.1 | `f063f9960dc43fdefc49f88d13f818f0d027ab20` |

## Upstream files not in the tree

Files of v1.15.1 under `highs/`, `check/`, `extern/` and `examples/` that the fork removed, per directory.

| directory | files |
|---|---:|
| `check/` | 22 |
| `check/hipo_test_option_files/` | 1 |
| `check/instances/` | 15 |
| `examples/` | 20 |
| `extern/` | 8 |
| `extern/amd/` | 17 |
| `extern/blas/` | 2 |
| `extern/cli11/` | 1 |
| `extern/metis/` | 51 |
| `extern/rcm/` | 3 |
| `highs/` | 7 |
| `highs/interfaces/` | 4 |
| `highs/io/` | 2 |
| `highs/ipm/basiclu/` | 7 |
| `highs/ipm/hipo/` | 67 |
| `highs/ipm/ipx/` | 2 |
| `highs/lp_data/` | 7 |
| `highs/parallel/` | 1 |
| `highs/pdlp/` | 5 |
| `highs/pdlp/cupdlp/` | 30 |
| `highs/pdlp/hipdlp/` | 15 |
| `highs/presolve/` | 6 |
| `highs/qpsolver/` | 34 |
| `highs/simplex/` | 1 |
| `highs/test_kkt/` | 4 |
| `highs/util/` | 7 |
