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
| `README.md` | 15 | 212 |  |
| `THIRD_PARTY_NOTICES.md` | 0 | 50 | deletions only |
| `check/CMakeLists.txt` | 68 | 392 | Beers build of the vendored tests |
| `check/TestCallbacks.cpp` | 0 | 11 | deletions only |
| `check/TestHighsHash.cpp` | 39 | 0 |  |
| `check/TestHighsHessian.cpp` | 37 | 0 |  |
| `check/TestHighsModel.cpp` | 3 | 1 |  |
| `check/TestHighsVersion.cpp` | 0 | 3 | deletions only |
| `check/TestIpm.cpp` | 4 | 26 |  |
| `check/TestIpx.cpp` | 1 | 0 |  |
| `check/TestLpSolvers.cpp` | 2 | 10 |  |
| `check/TestMain.cpp` | 30 | 5 |  |
| `check/TestMipSolver.cpp` | 10 | 32 |  |
| `check/TestOptions.cpp` | 2 | 8 |  |
| `check/TestPresolve.cpp` | 187 | 0 |  |
| `check/TestPresolveRules.cpp` | 51 | 5 |  |
| `check/TestRanging.cpp` | 41 | 0 |  |
| `check/TestRays.cpp` | 0 | 50 | deletions only |
| `check/TestSpecialLps.cpp` | 2 | 21 |  |
| `check/TestUserScale.cpp` | 0 | 59 | deletions only |
| `examples/CMakeLists.txt` | 8 | 14 | Beers build of the vendored tests |
| `extern/README.md` | 5 | 184 |  |
| `highs/HConfig.h.in` | 0 | 4 | deletions only |
| `highs/HighsRun.md` | 5 | 9 |  |
| `highs/io/HMpsFF.cpp` | 108 | 62 |  |
| `highs/io/HMpsFF.h` | 3 | 0 |  |
| `highs/io/HighsIO.cpp` | 3 | 8 |  |
| `highs/ipm/IpxWrapper.cpp` | 10 | 406 |  |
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
| `highs/ipm/ipx/control.h` | 1 | 0 |  |
| `highs/ipm/ipx/crossover.cc` | 4 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/forrest_tomlin.cc` | 8 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/forrest_tomlin.h` | 4 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/guess_basis.cc` | 16 | 7 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/guess_basis.h` | 1 | 1 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/ipm.cc` | 4 | 2 |  |
| `highs/ipm/ipx/iterate.cc` | 1 | 1 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/kkt_solver_basis.cc` | 10 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/lu_update.cc` | 8 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/lu_update.h` | 4 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/splitted_normal_matrix.cc` | 63 | 0 | equal to v1.16.0 (port) |
| `highs/ipm/ipx/splitted_normal_matrix.h` | 8 | 2 | equal to v1.16.0 (port) |
| `highs/lp_data/HConst.h` | 16 | 52 |  |
| `highs/lp_data/HStruct.h` | 0 | 1 | deletions only |
| `highs/lp_data/HighsCallback.cpp` | 37 | 0 |  |
| `highs/lp_data/HighsCallback.h` | 96 | 1 |  |
| `highs/lp_data/HighsDeprecated.cpp` | 1 | 0 |  |
| `highs/lp_data/HighsInfo.cpp` | 2 | 0 |  |
| `highs/lp_data/HighsInfo.h` | 8 | 1 |  |
| `highs/lp_data/HighsInfoDebug.cpp` | 1 | 0 |  |
| `highs/lp_data/HighsLp.cpp` | 3 | 0 |  |
| `highs/lp_data/HighsLpSolverObject.h` | 13 | 2 |  |
| `highs/lp_data/HighsLpUtils.cpp` | 11 | 1 |  |
| `highs/lp_data/HighsModelUtils.cpp` | 5 | 0 |  |
| `highs/lp_data/HighsRanging.cpp` | 46 | 23 |  |
| `highs/lp_data/HighsRanging.h` | 38 | 1 |  |
| `highs/lp_data/HighsSolution.cpp` | 5 | 82 |  |
| `highs/lp_data/HighsSolve.cpp` | 22 | 101 |  |
| `highs/lp_data/HighsSolve.h` | 0 | 4 | deletions only |
| `highs/mip/HighsCliqueTable.cpp` | 317 | 122 |  |
| `highs/mip/HighsCliqueTable.h` | 28 | 1 |  |
| `highs/mip/HighsConflictPool.cpp` | 49 | 1 |  |
| `highs/mip/HighsCutGeneration.cpp` | 73 | 65 |  |
| `highs/mip/HighsCutGeneration.h` | 21 | 3 |  |
| `highs/mip/HighsCutPool.cpp` | 67 | 3 |  |
| `highs/mip/HighsCutPool.h` | 64 | 4 |  |
| `highs/mip/HighsDomainChange.h` | 22 | 2 |  |
| `highs/mip/HighsFeasibilityJump.cpp` | 5 | 0 |  |
| `highs/mip/HighsImplications.cpp` | 95 | 18 |  |
| `highs/mip/HighsImplications.h` | 8 | 8 |  |
| `highs/mip/HighsLpAggregator.cpp` | 11 | 7 |  |
| `highs/mip/HighsLpAggregator.h` | 5 | 1 |  |
| `highs/mip/HighsModkSeparator.cpp` | 26 | 25 |  |
| `highs/mip/HighsObjectiveFunction.cpp` | 3 | 2 |  |
| `highs/mip/HighsObjectiveFunction.h` | 1 | 0 |  |
| `highs/mip/HighsPathSeparator.cpp` | 61 | 53 |  |
| `highs/mip/HighsPrimalHeuristics.cpp` | 147 | 52 |  |
| `highs/mip/HighsPrimalHeuristics.h` | 26 | 2 |  |
| `highs/mip/HighsPseudocost.h` | 29 | 0 |  |
| `highs/mip/HighsRedcostFixing.cpp` | 37 | 31 | equal to v1.16.0 (port) |
| `highs/mip/HighsSeparator.cpp` | 2 | 1 |  |
| `highs/mip/HighsSeparator.h` | 36 | 0 |  |
| `highs/mip/HighsTableauSeparator.cpp` | 8 | 10 |  |
| `highs/mip/HighsTransformedLp.cpp` | 104 | 27 |  |
| `highs/mip/HighsTransformedLp.h` | 21 | 1 |  |
| `highs/mip/MipTimer.h` | 1 | 9 |  |
| `highs/mip/feasibilityjump.hh` | 21 | 9 |  |
| `highs/parallel/HighsBinarySemaphore.h` | 8 | 4 |  |
| `highs/parallel/HighsParallel.h` | 22 | 7 |  |
| `highs/parallel/HighsTaskExecutor.h` | 8 | 0 |  |
| `highs/presolve/HighsSymmetry.cpp` | 54 | 4 |  |
| `highs/presolve/HighsSymmetry.h` | 29 | 6 |  |
| `highs/presolve/ICrashX.cpp` | 1 | 0 |  |
| `highs/presolve/PresolveComponent.cpp` | 4 | 7 |  |
| `highs/presolve/PresolveComponent.h` | 4 | 2 |  |
| `highs/simplex/HEkk.cpp` | 44 | 21 |  |
| `highs/simplex/HEkk.h` | 26 | 1 |  |
| `highs/simplex/HEkkDual.cpp` | 54 | 1 |  |
| `highs/simplex/HEkkDualMulti.cpp` | 2 | 0 |  |
| `highs/simplex/HEkkPrimal.cpp` | 27 | 0 |  |
| `highs/simplex/HSimplexNla.cpp` | 7 | 14 |  |
| `highs/simplex/HSimplexNla.h` | 0 | 2 | deletions only |
| `highs/util/HFactor.cpp` | 74 | 58 |  |
| `highs/util/HFactor.h` | 38 | 28 |  |
| `highs/util/HFactorUtils.cpp` | 7 | 0 |  |
| `highs/util/HVectorBase.h` | 1 | 1 |  |
| `highs/util/HighsCDouble.h` | 8 | 0 | equal to v1.16.0 (port) |
| `highs/util/HighsHash.h` | 25 | 0 |  |
| `highs/util/HighsHashTree.h` | 26 | 17 |  |
| `highs/util/HighsSparseVectorSum.h` | 4 | 1 |  |
| `highs/util/HighsTimer.h` | 3 | 6 |  |
| `highs/util/HighsUtils.cpp` | 9 | 1 |  |
| `highs/util/HighsUtils.h` | 5 | 0 |  |
| `highs/util/stringutil.cpp` | 110 | 17 |  |
| `highs/util/stringutil.h` | 4 | 0 |  |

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
| `check/` | 14 |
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
| `highs/pdlp/` | 5 |
| `highs/pdlp/cupdlp/` | 30 |
| `highs/pdlp/hipdlp/` | 15 |
| `highs/qpsolver/` | 34 |
| `highs/test_kkt/` | 4 |
| `highs/util/` | 2 |
