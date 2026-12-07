# Vendored HiGHS

This directory holds upstream [HiGHS](https://github.com/ERGO-Code/HiGHS) in
upstream's own layout: `highs/` (the solver sources), `check/` (upstream's unit
tests and test instances), `extern/` (pdqsort, zstr, Catch), `examples/`, and
upstream's `README.md`, `AUTHORS`, `LICENSE.txt`, `THIRD_PARTY_NOTICES.md` and
`Version.txt`.  It compiles into the one library together with `beers/`.

| | |
|---|---|
| **Base** | HiGHS v1.15.1, `04024d701` (ERGO-Code/HiGHS, merge of PR #3127) |
| **Ports** | single fixes ported from later releases, recorded in [`UPSTREAM_PORTS.md`](../../UPSTREAM_PORTS.md) |
| **Forked files** | the upstream files Beers changed most live in [`beers/forked/`](../../beers/forked) and are Beers code, not patches |

Every file here is verbatim v1.15.1, carries a patch recorded below, or was
added by the fork.  [`patches/`](patches) holds one unified diff per patched
file, against the v1.15.1 file of the same upstream path.  The manifest
[`beers/tools/split-manifest.tsv`](../../beers/tools/split-manifest.tsv) lists
every file with its class.

Regenerate this file and the patches after changing a vendored file:

```bash
python3 beers/tools/standalone_split.py records          # needs the v1.15.1 tag
python3 beers/tools/standalone_split.py check            # what ctest and CI run
```

The check fails when a vendored file no longer matches its recorded patch.
`records` keeps the "why" column; a new row starts with the kind of change it
can tell from the tags and should be given its reason by hand.

A vendored file includes vendored headers and the forked headers of
`beers/forked/`, never another `beers/` header.  The exceptions, kept by the
check:

- `check/TestMain.cpp` includes `beers/core/feature_controls.h`
- `check/TestPresolveRules.cpp` includes `beers/lp_iface/LpSolverTypes.h`
- `highs/mip/HighsCutGeneration.cpp` includes `beers/mip/HighsCutSafety.h`
- `highs/mip/HighsCutPool.h` includes `beers/mip/HighsCutSense.h`

## Patched files

| file | + | - | why |
|---|---:|---:|---|
| `README.md` | 15 | 212 | upstream README retitled and trimmed; says it describes the HiGHS library, not Beers |
| `THIRD_PARTY_NOTICES.md` | 0 | 50 | deletions only |
| `check/CMakeLists.txt` | 68 | 395 | Beers build of the vendored tests |
| `check/TestCallbacks.cpp` | 0 | 11 | deletions only |
| `check/TestHighsHash.cpp` | 39 | 0 | test cases for hash tree common-element search with 16-bit hash collisions |
| `check/TestHighsHessian.cpp` | 37 | 0 | test cases for square Hessian input; QP solves are refused |
| `check/TestHighsModel.cpp` | 3 | 1 | test expects an error for quadratic objectives since the QP solver is removed |
| `check/TestHighsVersion.cpp` | 0 | 9 | deletions only |
| `check/TestIO.cpp` | 0 | 5 | deletions only |
| `check/TestIpm.cpp` | 4 | 26 | removed PDLP/HiPO cases from IPM tests |
| `check/TestIpx.cpp` | 1 | 0 | IPX test sets an unlimited time limit |
| `check/TestLpSolvers.cpp` | 2 | 132 | removed PDLP/HiPO checks; those solver names are rejected; removed unused diagnostics |
| `check/TestMain.cpp` | 30 | 5 | test runner pins the simplex solver and can select the Beers LP engine |
| `check/TestMipSolver.cpp` | 7 | 47 | removed PDLP/HiPO cases from MIP solver option tests; removed unused diagnostics |
| `check/TestOptions.cpp` | 2 | 8 | removed PDLP/HiPO option tests |
| `check/TestPresolve.cpp` | 187 | 0 | Beers test cases for complementarity presolve (scratch bound tightening on a KKT model) |
| `check/TestPresolveRules.cpp` | 51 | 5 | Beers test case keeping integers in complementarity doubletons; removed PDLP/HiPO cases |
| `check/TestRanging.cpp` | 41 | 0 | Beers test case for writing a solution with ranging information |
| `check/TestRays.cpp` | 0 | 50 | deletions only |
| `check/TestSpecialLps.cpp` | 2 | 21 | removed HiPO and PDLP cases from special LP tests |
| `check/TestUserScale.cpp` | 0 | 59 | deletions only |
| `examples/CMakeLists.txt` | 8 | 14 | Beers build of the vendored tests |
| `extern/README.md` | 5 | 184 | rewritten for the remaining third-party code; dropped app, highs_extras and GPU entries |
| `highs/HConfig.h.in` | 0 | 4 | deletions only |
| `highs/HighsRun.md` | 6 | 26 | wording updated; app/RunHighs.cpp references removed; removed unused diagnostics |
| `highs/io/HMpsFF.cpp` | 108 | 62 | speedup of the free-format MPS reader; reads the clock only every 1024th timeout check |
| `highs/io/HMpsFF.h` | 3 | 0 | speedup of the free-format MPS reader: clock-read counter member |
| `highs/io/HighsIO.cpp` | 3 | 8 | removed external-API and BLAS banner; plain third-party notice line |
| `highs/ipm/IpxWrapper.cpp` | 10 | 406 | removed HiPO wrapper; records IPX centring status |
| `highs/ipm/IpxWrapper.h` | 0 | 26 | deletions only |
| `highs/ipm/basiclu/basiclu.h` | 10 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/basiclu_factorize.h` | 9 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_build_factors.c` | 1 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_factorize_bump.c` | 4 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_initialize.c` | 2 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_internal.c` | 7 | 1 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_internal.h` | 4 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_setup_bump.c` | 1 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/basiclu/lu_singletons.c` | 1 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/basiclu_wrapper.cc` | 80 | 4 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/basiclu_wrapper.h` | 6 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/basis.cc` | 61 | 49 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/basis.h` | 7 | 15 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/control.h` | 1 | 0 | time limit accessor for IPX |
| `highs/ipm/ipx/crossover.cc` | 4 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/forrest_tomlin.cc` | 8 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/forrest_tomlin.h` | 4 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/guess_basis.cc` | 16 | 7 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/guess_basis.h` | 1 | 1 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/ipm.cc` | 4 | 2 | infeasibility/unboundedness correctness fix: also require a large residual |
| `highs/ipm/ipx/iterate.cc` | 1 | 1 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/kkt_solver_basis.cc` | 10 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/lu_update.cc` | 8 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/lu_update.h` | 4 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/splitted_normal_matrix.cc` | 63 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/splitted_normal_matrix.h` | 8 | 2 | equal to v1.16.0 (port) |
| `highs/lp_data/HConst.h` | 17 | 83 | centring status enum, memory-stop model status; removed PDLP/HiPO constants; removed unused diagnostics |
| `highs/lp_data/HStruct.h` | 0 | 27 | deletions only |
| `highs/lp_data/HighsCallback.cpp` | 37 | 0 | Beers callback fields; user solution input and certification reset |
| `highs/lp_data/HighsCallback.h` | 96 | 1 | Beers callback fields; extra MIP solution query origins and user solution hooks |
| `highs/lp_data/HighsInfo.cpp` | 2 | 0 | IPM centring status info field |
| `highs/lp_data/HighsInfo.h` | 8 | 1 | IPM centring status info record; initialises valid flag |
| `highs/lp_data/HighsInfoDebug.cpp` | 1 | 0 | handles the memory-stop model status |
| `highs/lp_data/HighsLp.cpp` | 3 | 0 | bilevel pair data counted in emptiness and cleared with the LP |
| `highs/lp_data/HighsLpSolverObject.h` | 13 | 2 | solver object carries the Beers simplex solver and solve kind |
| `highs/lp_data/HighsLpUtils.cpp` | 11 | 70 | accepts all-continuous integrality with complementarity pairs; quieter presolve log for bilevel; removed unused diagnostics |
| `highs/lp_data/HighsLpUtils.h` | 0 | 1 | deletions only |
| `highs/lp_data/HighsModelUtils.cpp` | 5 | 67 | memory-stop model status text and return status; removed unused diagnostics |
| `highs/lp_data/HighsModelUtils.h` | 0 | 4 | deletions only |
| `highs/lp_data/HighsRanging.cpp` | 46 | 23 | ranging takes the simplex instance as argument; Beers ranging path |
| `highs/lp_data/HighsRanging.h` | 38 | 1 | ranging interface for an optimal basis given by the caller |
| `highs/lp_data/HighsSolution.cpp` | 5 | 82 | removed PDLP text and IPX row-count assert in solution checks |
| `highs/lp_data/HighsSolve.cpp` | 22 | 101 | removed PDLP/HiPO dispatch; simplex solves go through the Beers simplex solver |
| `highs/lp_data/HighsSolve.h` | 0 | 4 | deletions only |
| `highs/mip/HighsCliqueTable.cpp` | 317 | 122 | several size-two cliques per edge kept in linked lists; clique partition work accounting |
| `highs/mip/HighsCliqueTable.h` | 28 | 1 | size-two clique lists and partition declarations |
| `highs/mip/HighsConflictPool.cpp` | 49 | 1 | guard against row entries in conflict pool |
| `highs/mip/HighsCutGeneration.cpp` | 73 | 65 | exact cut right-hand side products; optional skipping of tiny coefficient drop |
| `highs/mip/HighsCutGeneration.h` | 21 | 3 | skipTinyDrop option for cut postprocessing |
| `highs/mip/HighsCutPool.cpp` | 67 | 3 | deferred cut retraction and slot generations |
| `highs/mip/HighsCutPool.h` | 64 | 4 | cut retraction marks, slot generations and cut family counters |
| `highs/mip/HighsDomainChange.h` | 22 | 2 | domain change can refer to a row (complementarity row branching) |
| `highs/mip/HighsFeasibilityJump.cpp` | 5 | 0 | skips feasibility jump when complementarity pairs exist |
| `highs/mip/HighsImplications.cpp` | 95 | 18 | debug solution checks; skips row entries when harvesting implications |
| `highs/mip/HighsImplications.h` | 8 | 8 | best variable bound lookups take plain LP value/dual vectors |
| `highs/mip/HighsLpAggregator.cpp` | 11 | 7 | LP aggregator uses the relaxation views and global domain to drop negligible terms |
| `highs/mip/HighsLpAggregator.h` | 5 | 1 | LP aggregator holds the global domain |
| `highs/mip/HighsModkSeparator.cpp` | 26 | 25 | mod-k separator reads the LP through relaxation views |
| `highs/mip/HighsObjectiveFunction.cpp` | 3 | 2 | objective function keeps the MIP solver for clique partition work |
| `highs/mip/HighsObjectiveFunction.h` | 1 | 0 | objective function stores the MIP solver pointer |
| `highs/mip/HighsPathSeparator.cpp` | 61 | 53 | path separator reads the LP through relaxation views |
| `highs/mip/HighsPrimalHeuristics.cpp` | 147 | 52 | heuristics disabled with complementarity pairs; sub-MIP takes LP by value |
| `highs/mip/HighsPrimalHeuristics.h` | 26 | 2 | mutex for shared fixing-rate observations; sub-MIP signature change |
| `highs/mip/HighsPseudocost.h` | 29 | 0 | pseudocost estimate for pushing a column down by a given distance |
| `highs/mip/HighsRedcostFixing.cpp` | 37 | 31 | equal to v1.16.0 (port) |
| `highs/mip/HighsSeparator.cpp` | 2 | 1 | separator stores its name |
| `highs/mip/HighsSeparator.h` | 36 | 0 | separator name and node depth pointer |
| `highs/mip/HighsTableauSeparator.cpp` | 8 | 10 | tableau separator reads factorization through relaxation interface |
| `highs/mip/HighsTransformedLp.cpp` | 104 | 27 | transformed LP reads LP point from relaxation; exact right-hand side handling |
| `highs/mip/HighsTransformedLp.h` | 21 | 1 | exact cut right-hand side in bound substitution |
| `highs/mip/MipTimer.h` | 0 | 426 | removed HiPO clocks and the unused MIP clock reports |
| `highs/mip/feasibilityjump.hh` | 21 | 9 | feasibility jump bound handling correctness fix |
| `highs/parallel/HighsBinarySemaphore.h` | 8 | 4 | memory-ordering correctness fix in binary semaphore |
| `highs/parallel/HighsParallel.h` | 22 | 7 | cached default thread count; optional single-thread default |
| `highs/parallel/HighsTaskExecutor.h` | 8 | 0 | query whether the calling thread has an executor |
| `highs/presolve/HighsSymmetry.cpp` | 54 | 4 | work counting with stop check for symmetry detection; raw-pointer bounds |
| `highs/presolve/HighsSymmetry.h` | 29 | 6 | stop-check callback and raw-pointer bounds for symmetry detection |
| `highs/presolve/ICrashX.cpp` | 1 | 0 | crash passes the options time limit |
| `highs/presolve/PresolveComponent.cpp` | 4 | 7 | matrix edit limit and count; removed unused dual negation |
| `highs/presolve/PresolveComponent.h` | 4 | 2 | matrix edit counters; removed unused dual negation |
| `highs/simplex/HEkk.cpp` | 46 | 98 | work counters for the deterministic work clock; removed row-extension option; removed unused diagnostics |
| `highs/simplex/HEkk.h` | 27 | 8 | work counters for the deterministic work clock |
| `highs/simplex/HEkkDual.cpp` | 57 | 71 | work counters for the deterministic work clock; free-list and time-limit fixes; removed unused diagnostics |
| `highs/simplex/HEkkDualMulti.cpp` | 3 | 33 | work counters for the deterministic work clock; removed unused diagnostics |
| `highs/simplex/HEkkDualRow.cpp` | 0 | 11 | deletions only |
| `highs/simplex/HEkkPrimal.cpp` | 30 | 49 | work counters for the deterministic work clock; removed unused diagnostics |
| `highs/simplex/HSimplexNla.cpp` | 7 | 15 | removed adding rows to the factorization |
| `highs/simplex/HSimplexNla.h` | 0 | 2 | deletions only |
| `highs/simplex/HighsSimplexAnalysis.cpp` | 2 | 881 | removed the unused simplex analysis and reporting |
| `highs/simplex/HighsSimplexAnalysis.h` | 2 | 209 | removed the unused simplex analysis and reporting |
| `highs/simplex/SimplexConst.h` | 0 | 31 | deletions only |
| `highs/util/HFactor.cpp` | 74 | 99 | work limit and kernel work counter in factorization; removed refactor-info reuse; removed unused diagnostics |
| `highs/util/HFactor.h` | 36 | 30 | work limit, time limit and kernel work counter in factorization |
| `highs/util/HFactorUtils.cpp` | 0 | 1 | removed refactor-info reuse |
| `highs/util/HVectorBase.h` | 1 | 1 | initialises packFlag |
| `highs/util/HighsCDouble.h` | 8 | 0 | equal to v1.16.0 (port) |
| `highs/util/HighsHash.h` | 25 | 0 | precomputable sparse hash index factor |
| `highs/util/HighsHashTree.h` | 26 | 17 | hash tree leaf helpers for common-element search; collision fix |
| `highs/util/HighsSparseVectorSum.h` | 4 | 1 | templated value accessor for exact sums |
| `highs/util/HighsTimer.h` | 3 | 6 | removed HiPO analytic centre clock |
| `highs/util/HighsUtils.cpp` | 9 | 651 | negligible-term test; matrix count correctness fix; removed unused diagnostics |
| `highs/util/HighsUtils.h` | 5 | 81 | negligible-term test declaration; removed unused diagnostics |
| `highs/util/stringutil.cpp` | 110 | 17 | speedup of the free-format MPS reader: character-set table scanning |
| `highs/util/stringutil.h` | 4 | 0 | first_word helper for single-pass scanning |

## Files added by the fork

Generic fixes and fixtures that have no upstream file.

- `check/instances/3359.mps` (equal to v1.16.0)
- `check/instances/dominated-cols-container-overflow.mps` (equal to v1.16.0)
- `check/instances/general20-20-20-20-20-2.kkt.mps`
- `check/instances/issue-2300.mps` (equal to v1.16.0)
- `check/instances/issue-2900.mps` (equal to v1.16.0)
- `check/instances/issue-3170.mps` (equal to v1.16.0)
- `check/instances/issue-3171.mps` (equal to v1.16.0)
- `check/instances/issue-3433.mps` (equal to v1.16.0)
- `check/instances/issue-3451.mps` (equal to v1.16.0)
- `check/instances/issue-3461.mps` (equal to v1.16.0)
- `check/instances/issue-3478.lp` (equal to v1.16.0)
- `check/instances/large-int-bounds.lp` (equal to v1.16.0)
- `highs/mip/HighsCutSafety.cpp`
- `highs/mip/HighsCutSafety.h`
- `highs/mip/HighsCutSense.h`
- `highs/util/HighsCondVarWait.h`

## Upstream files not in the tree

Files of v1.15.1 under `highs/`, `check/`, `extern/` and `examples/` that the fork removed, per directory.

| directory | files |
|---|---:|
| `check/` | 17 |
| `check/hipo_test_option_files/` | 1 |
| `check/instances/` | 14 |
| `examples/` | 20 |
| `extern/` | 8 |
| `extern/amd/` | 17 |
| `extern/blas/` | 2 |
| `extern/cli11/` | 1 |
| `extern/metis/` | 51 |
| `extern/rcm/` | 3 |
| `highs/` | 7 |
| `highs/interfaces/` | 4 |
| `highs/ipm/hipo/` | 67 |
| `highs/lp_data/` | 4 |
| `highs/pdlp/` | 5 |
| `highs/pdlp/cupdlp/` | 30 |
| `highs/pdlp/hipdlp/` | 15 |
| `highs/presolve/` | 4 |
| `highs/qpsolver/` | 34 |
| `highs/test_kkt/` | 4 |
| `highs/util/` | 2 |
