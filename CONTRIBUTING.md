# Contributing to Beers

Pull up a stool. Contributions are welcome, from a typo fix to a new branching rule.

## Build and test

```shell
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_BEERS=ON -DBUILD_TESTING=ON -DALL_TESTS=ON
cmake --build build -j
ctest --test-dir build -R beers
```

Run the `beers` suite before you open a pull request; a change to the shared LP, presolve or
MIP code also runs the full `ctest --test-dir build`. A test that fails is a finding: fix the
code or explain the failure, but do not weaken, skip or delete the test to make it pass.

A Release build defines `NDEBUG`, so it compiles no `assert`. CI also builds and tests with
assertions live (job `build-test-assert-linux`); the same build locally:

```shell
cmake -S . -B build-assert -DCMAKE_BUILD_TYPE=Debug -DALL_TESTS=ON \
  -DCMAKE_C_FLAGS_DEBUG=-O2 "-DCMAKE_CXX_FLAGS_DEBUG=-O2 -DBEERS_CHEAP_ASSERTS"
```

`BEERS_CHEAP_ASSERTS` leaves out the assertions that recompute a row activity or the objective's
lower bound from scratch on every bound change; with them a solve on dense rows is several
times slower, and some timed tests run out of time. A Debug build without the define runs them.
In this build `beers_unit_large_int_bounds_presolve_off` fails an assertion of the conflict
explanation on integer bounds near 4e18, a known open defect; CI leaves it out of the assert job.

## Performance changes

Bring numbers. A change that claims to make Beers faster or slower comes with an A/B run of the
same build with only that change switched, on a benchmark subset rather than a single instance,
and with wrong answers checked against known optima. Where trees are noisy, as on pure-pair
models, compare several seeds: a single seed can change node counts a lot. Put the ratios
and the instance set in the pull request.

## File headers

Every source file Beers owns opens with the Beers banner (C and C++ form;
`#` in place of `//` for Python, shell and CMake, below a `#!` line):

```
// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
```

A file derived from a HiGHS file adds, after a blank comment line, the line
`// Derived from HiGHS <release> <file>; modified for Beers.` (or
`// Portions derived from ...`) and HiGHS's copyright notice; such a file is
of class F in `beers/tools/split-manifest.tsv` or listed in `DERIVED_FILES`
of `beers/tools/standalone_split.py`, and `third_party/highs/VENDORED.md`
("Derived files") lists them all.  Files carry no `@author` tags; the
authors are in [`AUTHORS`](AUTHORS).  ctest `beers_banners`
(`beers/check/check_banners.py`) checks this.

## Branches, commits and pull requests

- Branch off `develop` and open the pull request against `develop`. The repository opens on
  `main`, the last release, so GitHub offers `main` as the base; a pull request opened against
  `main` is moved to `develop` automatically.
- Keep one logical change per commit. Commit subjects read `area: summary`, for example
  `presolve: keep pair bounds on column substitution`.
- Pull request titles read `type(scope): summary`, with the scope optional, for example
  `fix(presolve): preserve pair bounds` or `docs: explain the exit codes`.
- Add one line under `Unreleased` in [`CHANGELOG.md`](CHANGELOG.md), in the group that fits
  (`Added`, `Changed`, `Fixed`, `Removed`).

## Bugs, questions and private matters

Beer gone flat? [Open an issue](https://github.com/thkleinert/Beers/issues/new/choose) with the
command line, the instance (or a way to get it) and the log; the answer helps the next guest
too. For what does not belong in public, such as a security problem or a confidential instance,
write to cheers@beers-solver.com.

## Conduct

Everyone at the bar follows the [Code of Conduct](CODE_OF_CONDUCT.md).
