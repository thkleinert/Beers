# Changelog

Notable changes to Beers. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/); versions are the
`beers-vX.Y.Z` tags.

Every pull request into `develop` adds one line under `Unreleased`, in the
group that fits (`Added`, `Changed`, `Fixed`, `Removed`). A release renames
`Unreleased` to its tag and date, `## beers-vX.Y.Z - YYYY-MM-DD`; see
[RELEASING.md](RELEASING.md). The project website shows each released
section as the release's notes.

The first release, `beers-v0.1.0`, lists the notable changes merged since
2026-11-18, one line per pull request; earlier history is in git.

## Unreleased

### Added

- `-r mip-lp` is a user choice next to the default `-r lp-lp` and is listed
  in `--help`; any other `-r` value is a usage error. The environment
  variable `BEERS_ALLOW_MIP_LP` and `KktReformulation::mip_lp_allowed` are
  gone: `BEERS_ALLOW_MIP_LP`, like any `BEERS_*` name that is not a
  setting, now stops the run, so scripts that set it must drop it.
- `bilevel_root_dual_bounds` (default on, off in the `literature` preset):
  once per solve, when an incumbent exists before the root LP evaluation
  and the root LP does not close the gap, continuous dual columns of
  complementarity pairs get the lower bound that the row duals of their
  minimum over the root LP with the cutoff prove over the global domain
  (`root bounds` in the work report); the duals of the pairs the root point
  violates come first, the others only after a raise there. The interKP
  root bounds no longer depend on which dual the root probe's simplex
  returns (interKP-300-100-5-2: root bound 3495 against 3442 on develop).
- `HighsOptions` keeps a settings history: `setOptionValue(name, value[,
  source])` (text, `bool`, `HighsInt`, `double`; `[[nodiscard]]`) writes
  the option and appends the setting, `settings()` lists them with their
  source (`OptionSource::kExplicit`, `kPreset`, `kDedicated`). A typed value
  is kept and replayed as given, so the program's locale plays no part. A
  refused setting (an unknown name, a value out of range, a NaN) returns
  `kError`, writes nothing and is remembered (`refusedSettings()`);
  `Solver::solve` and `usage_error` refuse the object and name every
  refused setting in the executable's wording.
- The option `bilevel_follower_unboundedness_time_limit` (default 1, at
  least 0, finite): the budget of the follower-unboundedness check;
  `--follower-unboundedness-time-limit` is its shorthand.
- The option `bilevel_verbose` (bool, default off): the verbose run log,
  the one verbosity control. `-V` is its shorthand (appended in place), the
  C API's `beers_set_output(p, 1)` and `Options::verbose(true)` set it, and
  `Solver::run_verbose(options)` reads it.
- The option `bilevel_padm_node_frequency` (integer, default 50, at least
  1): node PADM runs at every K-th evaluated open node.
- `beers/tools/standalone_split.py` handles moves: the rename map takes
  `move` rows (a file across directories, its include lines re-spelled),
  `dir` rows and `include` rows; token rows apply in one pass, longest
  first; `records` takes each patch against the v1.15.1 file with the map
  applied, with the new manifest class R (verbatim up to the map) and a
  table of the mechanical renames in VENDORED.md; `check` reads the
  destinations of forked files from the manifest and knows forwarding
  headers (class H); `names --apply-to` rewrites patch files; the
  self-test runs as `beers_split_tool`.
- The test `beers_unit_lp_route_host` drives the cold route and the node
  route through a test double of the routes' host (a small LP in memory)
  and pins, status by status, the engine-status switches of the simplex
  solver's own engine, the node route and the cleanup lane;
  `beers_unit_lp_dual_simplex` calls the dual simplex's Farkas test and
  check directly through the engine's test hooks.
- The website links to the Beers preprint and provides its BibTeX citation.
- `beers/docs/internal/history_squash.md` records the 2026-12-16 squash of
  the HiGHS history, with a map from old to new commit ids.
- `beers/docs/internal/refactoring_backlog.md` lists the open structural
  work by area, with the decisions that wait for the owner.
- A program that uses the library can redirect the run log:
  `beers::util::set_log_stream` (`beers/util/log_layout.hpp`) sets the
  stream that every log line of the Beers layers goes to (`std::cout`
  unless set); the blocks written through the HiGHS log keep following
  the HiGHS log options, and warnings and errors stay on `stderr`.
- A C interface, `beers/c_api/beers_c_api.h`, so that a program can load
  `libbeers` at run time and pass an LP-LP problem from memory, without
  files: `InstanceLoader` and `KktReformulation` gain a constructor from an
  in-memory model (issue #525).
- The test `beers_layers` (`beers/check/check_layers.py`) checks the
  include edges between the directories of `beers/` against a table in
  layer order, with the back edges of today listed one by one; that
  `beers/lp` includes only itself and the standard library; that
  `beers/lp` and the neutral units of `beers/lp_iface` name nothing of
  the built-in solver; and that the `beers/util` headers include only the
  standard library and two vendored leaf headers.
- On a terminal, the banner opens with a cheers emoji (🍻); piped output
  is unchanged.
- Unit tests of the gated network structure detector
  (`beers_unit_gated_network_structure`: one hand-built model per accepted
  structure and per refusal condition) and of the complementarity probe's
  decision-value gate (`beers_unit_probe_value_gate`), whose verdict on a
  base re-solve is a pure function, `beers::mip::probeValueVerdict` (#494).
- Unit tests of the dual-vertex search (`beers_unit_dual_vertex_search`) and
  of the greedy completion with the polish of its points
  (`beers_unit_greedy_completion`), entered from a given point or leader
  on small hand-built models with hand-derived optima, with every stop
  rule of the walk and the budget and gate tolerances at their boundaries
  (#535).
- On the upstream ports branch, `beers/tools/standalone_split.py` and its
  generated manifest `beers/tools/split-manifest.tsv` say which files form
  the vendored HiGHS block and which Beers owns; `third_party/highs/VENDORED.md`
  and `third_party/highs/patches/` record every vendored patch against HiGHS
  v1.15.1; the test `beers_vendored_split` and a CI step check the records
  against the pristine v1.15.1 tree and that no vendored file includes a
  `beers/` header outside the listed exceptions (#310).
- The exact strong-duality rows (`bilevel_sd_exact_row`) have one builder
  for every source of its two conditions: the linking leader variables are
  binary (declared under `-r mip-lp`, or implied by the structure in either
  relaxation), and the linked follower duals are bounded (by the bilevel
  presolve, or by the reachability bound of a gated network). Under
  `-r mip-lp` this covers instances whose linking leader variables are all
  declared binary, without a structural certificate. The rows replace only
  the root strong-duality block: the complementarity pairs stay in every
  case, so presolve, propagation, probing, restarts and the pair heuristics
  work as on any pair model, the tree branches on the leader first, and the
  generic MIP cuts and primal heuristics run as well (not the generic cuts
  inside sub-MIPs).
- A user solution whose length is not the column count of the model is
  declined with a message instead of being read.
- The solving report states the solve's own work (`Work`: the LP work of the
  whole solve with every heuristic's work excluded, at the end of the root
  and of the solve, in effort seconds) and, under `-V`, a Heuristics table
  per engine with calls, effort charged, wall time, points, injections and
  stop reasons; no search decision reads either (#461).
- The test `beers_unit_compl_branching` covers the branching-point root
  hook under a node relaxation other than `default`: no face point is
  recorded, `auto` chooses the node point and the root keeps its
  complementarity cuts (#677).
- The tests `beers_mas76_50_50_infeasible*` pin the Infeasible verdict on
  `mas76_50_50`, which follower optimality alone makes infeasible, under
  both relaxations, with the lower-level presolve off and with every
  presolve off (#690).
- The tests `beers_unit_incumbent_cutoff_check` and
  `beers_unit_parallel_probe_side_workers` drive the restart policy's
  incumbent cutoff check and the parallel root probe's side workers on
  constructed models, at every seed of 0 to 39 (#697).

### Changed

- The dual vertex search's walk from the root LP point stops after 0.03
  instead of 0.1 effort-s without a new best when its last one came early
  (`HeuristicOptions::DvsWalk::dry_min`, also the seeded walk's window).
- No heuristic starts, and none continues past its next check point, once
  the incumbent is optimal within `mip_rel_gap` / `mip_abs_gap` against the
  global dual bound, by the tree's own termination test (integral objectives
  included): the heuristic hook's call points (user heuristics included), the
  user-solution callback, the stock heuristics, and inside a call the root pass, the dual
  vertex search and a PADM run, which starts no improvement round once its
  point or the external incumbent closes the gap. The tree closes on the same
  test, also with nodes open, which the dual bound can close through the
  probe's bound on improving solutions.
- `RELEASING.md` numbers releases by semantic versioning (`X.Y.Z`), and
  `README.md` and `CITATION.cff` cite the Beers preprint (arXiv:2612.26486).
- Beers LP's dual ratio test flips bounds until the dual slope is used up
  instead of stopping after 64 passes, and its passes read only the
  candidates with the smallest ratios; PRICE takes the row-wise pass on LPs
  whose columns presolve reordered. The cold root LP of
  supportcase19_50_50 (10614 rows, 1.18M columns after LP presolve) takes
  6082 instead of 15320 iterations and about 3 s instead of about 130 s.
  The kernel line of the node LP report counts the dual steps above 1e15
  (`huge_steps`).
- The LP request replay tool `beers-lp-replay` names its arms for what
  they run: `native` is `solver-object` and `native-presolve` is
  `solver-object-presolve` (the solver object's own solve by its selected
  simplex, which is Beers LP under the default `bilevel_simplex_solver`),
  `beers-lp` and `presolve-beers-lp` keep their names; the old names are
  unknown arms. Each `LPREPLAY` line names the simplex the arm's solver
  object selects (`simplex=beers-lp|highs`, `-` for `beers-lp`); the
  `LPREPLAY_VERTEX` keys `mass_native` / `positive_native` are
  `mass_solver_object` / `positive_solver_object` and the
  `LPREPLAY_ROUNDTRIP` key `native=` is `solver_object=`; an unknown arm's
  error lists the arms.
- The lambda-cleanup trace replay `beers-lp-cleanup-replay` names its arm
  `native` (the cleanup lane off: the solver object's own solve by its
  selected simplex) `solver-object`; `--arms` takes exact names, an
  unknown one is a usage error that lists the arms. Each arm's summary
  line names the simplex its solver objects select (`simplex=`); the
  comparison lines `G0 native-vs-capture` and `BEERS-LP-vs-NATIVE` are
  `G0 solver-object-vs-capture` and `BEERS-LP-vs-SOLVER-OBJECT`, the key
  `native_only_cleaned` is `solver_object_only_cleaned`, the `--tsv`
  columns `native_*` are `solver-object_*`, and the column of the solver
  object's own iterations `<arm>_nit` is `<arm>_oit`.
- The engine's tests check against certificates and known optima and
  statuses, not a second solver: `beers-test-lp-dual-simplex` and
  `beers-test-lp-primal` solve nothing on a solver object and assert it
  (hand, soundness, targeted and cost-regression LPs carry their known
  optima; generated LPs are checked by certificates and the statuses their
  generators build; a new `instances` part solves 23 check LPs of
  `beers/check/lp_known_optima.txt` to their Netlib optima or known
  statuses); `beers-test-lp-node-lp` and `beers-test-lp-cold-route` name
  their comparison the solver-object path and check known optima and
  certificates in place of the HiGHS simplex's answers; the interface
  conformance cases and the root race test check known optima and
  optimality certificates in place of a reference solve. The dual simplex
  program's KKT check covers complementary slackness, its Farkas check
  follows each claim's proof kind, a checkers part tests the checks on
  corrupted answers, and its fuzz mode runs as
  `beers_unit_lp_dual_simplex_fuzz` in the slow tier.
- Texts name Beers and the HiGHS simplex: the solving report's LP routes
  row `built-in simplex: <n> solves, <n> it` reads `HiGHS simplex: <n>
  solves, <n> it`; the plain-LP report line `HiGHS run time` reads `Beers
  run time`; the descriptions of `threads`, `random_seed` and
  `highs_debug_level` say Beers; the description of `bilevel_simplex_solver`
  and the `--help` text say "the HiGHS simplex"; the basis error texts name
  no HiGHS; the CMake option `STDCALL` reads "Build libbeers with the
  __stdcall convention" and the MinGW message "IPO / LTO not currently
  supported building Beers on MinGW"; the options tables of
  `solver_options.md` are "Beers options" and "General solver options"
  (the website's anchor `#general-solver-options`); option descriptions,
  test messages and docs carry no issue or pull request numbers.
  `check_layers.py` lets a comment of `beers/lp` and the neutral
  `beers/lp_iface` units name the HiGHS simplex by that phrase, and lexes
  raw strings and digit separators.
- The model, solution and auxiliary file readers refuse a number that is
  not one, with an error naming the line (where the reader counts lines),
  the section and the text: in MPS files `1,5`, `1.5abc`, `1.5.2`, `--1`,
  `1e`, `1e+`, `0x10`, `1_000` and `NaN`, which read as 1, 1.5, 1.5, 0,
  1, 1, 16, 1 and NaN, are errors; the Fortran exponent (`1.5D+3`) reads
  in both MPS readers, and `inf`, `infinity` and a number beyond the
  range of double (`1e999`) read only in RHS, RANGES and BOUNDS: as a
  cost, matrix or quadratic coefficient they are errors in the MPS and
  LP readers.  The objective row's right-hand side (the objective constant) must be
  finite.  The fixed-format reader also refuses a value glued to the
  next field, a missing value (except for FR, MI, PL and BV bounds, where
  it read as 0 before), text between the fields (a value starting one or
  two columns early lost its first characters), a tab, a line longer than
  127 characters and text after field 4 without a name in field 5 (old
  card-image sequence numbers in columns 73-80); it reads a value that
  reaches column 40 as the line's one value and skips a blank line, on
  which it looped before.  In LP
  files a number directly followed by a period or a comma (`1.5.2`,
  `1,5`) is an error, `nan` and a name that starts with `inf` or `nan`
  are names, and `0x10` is 0 times `x10`; in `.aux` files `inf`, `nan`
  and `0x10`; in solution files any malformed value, count or index.
  Double option text is a whole number: `12e`, `e12`, `1.5.2`, `1,5` and
  `nan` are refused (scientific notation and `inf` stay valid); integer
  option text and integer flags (`-t`, `-j`, `--seed`) are digits with an
  optional sign in the integer range (`random_seed=4294967296` wrapped to
  0 before; `3.0`, `1e3`, empty or sign-only values are refused); a
  malformed or `nan` double flag value (`--memory-limit 0x10`) is
  refused.
- Every source file Beers owns opens with the Beers banner (project,
  copyright holders, MIT License with a pointer to the top-level
  `LICENSE.txt`, SPDX identifier); it replaces the HiGHS banner that
  Beers-written files carried, the Beers banner boxes and the one-line
  licence notes, and the files carry no `@author` tags (the authors are
  in `AUTHORS`). ctest `beers_banners` (`beers/check/check_banners.py`)
  checks the banner, the notices of the derived files and the absence of
  author tags; `CONTRIBUTING.md` states the headers.
- Code comments on the LP route's declines, the presolve pair release and the
  probe route outcomes say that a declined request is returned unanswered and
  name the functions that release resolved pairs.
- Code comments in the bilevel core, the tests, the build files and the other
  Beers directories describe the code without origin narration ("stock",
  "upstream", "the fork", "vanilla", "HiGHS" for Beers's own components) and
  without Beers issue numbers; citations of HiGHS issues and references to
  real HiGHS components stay.
- The docs state no headline performance numbers: benchmark-set solved
  counts and whole-set time ratios go from the design documents (the option
  verdicts in `solver_options.md` and `measured_negatives.md` keep theirs),
  the `LP routes` block in `beers_lp.md` is described from the report code,
  and source line numbers in three documents are replaced by function names.
- Every Beers file derived from a HiGHS file opens with the Beers
  banner, a line "Derived from HiGHS <release> <file>; modified for
  Beers." or "Portions derived from ..." and HiGHS's copyright notice:
  the 29 files of HiGHS origin Beers owns ("Derived" replaces "Forked";
  they keep the HiGHS banner below), ten C++ files and five build files
  that hold HiGHS text. `standalone_split.py check` compares these lines,
  refuses a derivation line in any other file and checks that
  `cmake/CheckAtomic.cmake` is HiGHS 1.15.1's file unchanged;
  `VENDORED.md` lists the derived files ("Derived files").
- `NOTICE` names HiGHS 1.15.1 as the version Beers derives from, with
  single changes ported from releases up to 1.16.0, says where the HiGHS
  files and the files derived from them are, and quotes the ERGO-Code
  copyright lines of IPX and BASICLU, which are distributed as part of
  HiGHS; the README's licence section points to it.
- The internal notes describe the code as it is: `misc.md` keeps present-tense
  reasons behind the code comments that cite it, and the presolve-ownership
  brief and the user-heuristics plan are deleted, their remaining true content
  moved into `heuristics.md`.
- `measured_negatives.md` states its remaining entries as findings about
  the present solver: entries measured with a code path the solver no
  longer has (the decline fallback to the built-in simplex, the λ-cleanup
  lane's native finish, the 2 % node pool of node PADM, the PADM
  pricing floor) name that setup, the tick-clock entry no longer
  recommends the dropped cap, a wrong commit attribution and the
  duplicate Slater entry are fixed. `beers_lp.md` and `beers_lp_design.md`
  state that a declined request (an internal iteration cap and an
  unverified Unbounded included) has no simplex behind it and when a cold
  entry is perturbed, as the code does; `beers_lp.md` gives the dive
  route's earlier measurement and the strict proof-noise finding;
  `determinism.md` states that the engine charge has no cap;
  `intersection_cuts.md` describes the node cuts' parallelism filter;
  `lambda_cleanup.md` names the incremental pair pass's switch.
- Code comments in the Beers sources state what the code does: they cite
  docs and headings that exist, name files, classes and functions that
  exist, and carry no dates, history wording or internal labels.
- Code comments in the branch-and-bound, presolve, the solver object and the
  LP interface describe the code without origin narration ("stock", "upstream",
  "the fork", "vanilla") and without issue numbers; references to real HiGHS
  components and functions stay.
- `heuristics.md` is consolidated: the schedule, the heuristic ledger, one
  section per engine, the acceptance path, user-defined heuristics, the
  report, controls, tests and known limits, in present tense; campaign
  tables and history are removed, and rejected variants it alone recorded
  move to `measured_negatives.md`.
- The Verdict cells of `solver_options.md` state each control's verdict in
  words (positive, negative, neutral, mixed, not measured in isolation,
  required for correctness) with its reason and a link to the evidence,
  without benchmark numbers; the measurements behind the negative and mixed
  verdicts that only this file held are in `measured_negatives.md`, and the
  passages that repeated `heuristics.md` and `determinism.md` link there.
- `determinism.md` is consolidated to the present-tense contract and work
  measures in the order a solve meets them: what repeats at which thread
  count, on another machine and in another build; how work is counted; one
  table of the work and wall stops; one home for PADM's work measure; what
  each constant is calibrated against; the complete list of controls and
  ctest cases; and one section of known limits. The engine's charge is
  linked from `beers_lp.md`, the rejected pricing floor lives in
  `measured_negatives.md`, the PADM probe fraction in `heuristics.md`, and
  `solver_options.md` no longer says that work budgets reduce a request to
  one thread.
- `sd_capacity_bound.md` is consolidated to the present-tense structure,
  derivations and soundness proofs of the exact strong-duality rows, the
  capacity bound and its lazy separator, in code order, with the controls,
  reports, ctest cases and validity evidence in one place; the measurement
  panels of the guards are removed, and the eager capacity bound is linked
  from `measured_negatives.md`.
- The automatic branching point (`bilevel_complementarity_branching_point`
  `auto`) decides once, on the root LP before the root separation loop, and
  chooses the node point on a model with integer columns (implied-integer
  columns included), in a sub-MIP and under a node relaxation other than
  the default; while pair branching uses the face-canonical point (`face`,
  or `auto` when it chose it) the root of the main solve separates no
  complementarity cuts, as with `-C none` (a sub-MIP under `face` keeps its
  root cuts, and under a node relaxation other than the default the root
  keeps them); branching-point strategies gain an optional root hook
  (`root()`) (#435).
- The domain change type of HiGHS origin, the companion type of
  `VariableDomain`, is a file Beers owns and drops its HiGHS prefix, with no
  compatibility header or alias: `HighsDomainChange` is `DomainChange`, its
  header `third_party/highs/highs/mip/HighsDomainChange.h` is
  `beers/bnb/DomainChange.h`, installed as `include/beers/bnb/DomainChange.h`
  (was `include/highs/mip/HighsDomainChange.h`); `HighsBoundType` and
  `HighsSubstitution` in the same header keep their names. An install over
  an older prefix leaves `include/highs/mip/HighsDomainChange.h` in place;
  remove it. The naming rule of `third_party/highs/VENDORED.md` records why
  `HighsCallback`, `HighsSeparator` and `HighsLpSolverObject` keep theirs.
- Presolve and the solver object keep their member functions in their own
  source files and in files named by concern: the members of
  `PresolveMembers.cpp` merge into `Presolver.cpp` and
  `PresolveComplTighten.cpp`, the internal header `PresolveMembers.h` is
  `PresolverInternal.h`, `SolverBilevelMembers.cpp` is `HighsBilevel.cpp`
  and `SolverSimplexMembers.cpp` is `HighsResolve.cpp`. The function
  bodies are unchanged.
- The members of `presolve::Presolver` are split by concern:
  `Presolver.cpp` keeps the driver, `PresolveMatrix.cpp`,
  `PresolveImpliedBounds.cpp` and `PresolveRowColReductions.cpp` hold the
  matrix storage, the bound bookkeeping and the single-row and
  single-column reductions, and one file per presolve technique holds the
  rest, named as upstream's split of `HPresolve.cpp` without the `H`
  (`PresolveSparsify.cpp`, `PresolveProbing.cpp`, ...). The function
  bodies are unchanged. 28 small accessors and tests (`getColumnVector`,
  `getRowVector`, `isEquation`, `capacityGuard`, `silentLog`, ...) are
  inline private members, defined in `Presolver.h` and
  `PresolverInternal.h`, and the library no longer exports them: a program
  built against an earlier installed `Presolver.h` whose inline members
  call one of them must be rebuilt.
- The branch-and-bound classes of HiGHS origin keep their member functions
  in their own source files and in files named by concern: the member files
  `MipWorkerMembers.cpp`, `SearchMembers.cpp`, `NodeQueueMembers.cpp`,
  `LpRelaxationMembers.cpp`, `SeparationMembers.cpp` and `DebugSolMembers.cpp`
  merge into their class files; `MipSolverMembers.cpp` is
  `BranchAndBoundReport.cpp` (its status members merge into
  `BranchAndBound.cpp`) and `DomainMembers.cpp` is
  `VariableDomainComplementarity.cpp` (its row members are in
  `VariableDomainRows.cpp`). The function bodies are unchanged.
- `Solver::solve`, `usage_error`, `run_verbose` and `print_config_banner`
  take `HighsOptions` (`print_config_banner` with the preset's banner text
  as an optional third argument); an option written directly to a field
  instead of through `setOptionValue` is a usage error that names the
  option, its value and the field.
  The solver resolves the run's settings once (one thread and 3600 s where
  they name neither) for the banner, the usage errors, the model and the
  limits; `KktModel::configure` takes the resolved settings. Runs and
  their logs are unchanged.
- The strong-duality and follower-presolve docs (sd_capacity_bound.md,
  sd_architecture.md, sd_aggregation.md, ll_presolve_spec.md,
  presolve_raw_index_contract.md) describe the solver as it is: dates,
  change narration and provenance tags removed, statements the code no
  longer bears out corrected, measured findings kept with their setup.
  presolve_paper_analysis.md, a study of an earlier code state, moves to
  docs/internal; what the present code relies on from it is in
  ll_presolve_spec.md and compl_probe.md.
- The presolve classes of HiGHS origin drop their HiGHS prefix, with no
  compatibility alias: `presolve::HPresolve` is `presolve::Presolver`
  (`beers/presolve/Presolver.h`, was `HPresolve.h`) and
  `presolve::HighsPostsolveStack` is `presolve::PostsolveStack`
  (`beers/presolve/PostsolveStack.h`, was `HighsPostsolveStack.h`); the
  macro `HPRESOLVE_CHECKED_CALL` is `PRESOLVER_CHECKED_CALL`. The installed
  headers under `include/beers/presolve/` carry the new names; an install
  over an older prefix leaves the old copies in place. Log messages that
  name a class use the new names. `third_party/highs/VENDORED.md` states
  the naming rule (a class of HiGHS origin whose files Beers owns drops its
  HiGHS prefix, "Highs" or the "H" of `HPresolve`, when its Beers share is
  20 % or more), how the share is measured, at which commit and over which
  files, and the tables of names; `Highs`, `HighsLp` and `HighsOptions` are
  below the threshold.
- The options class `HighsOptions` is `BeersOptions`, its base
  `HighsOptionsStruct` is `BeersOptionsStruct`, with no compatibility
  alias: the header `beers/lp_data/HighsOptions.h` is
  `beers/lp_data/BeersOptions.h` (installed under `include/beers/lp_data/`),
  and the upstream spelling `lp_data/HighsOptions.h`
  (`include/highs/lp_data/HighsOptions.h`) forwards to it. C++ code that
  names the type spells `BeersOptions` or `Solver::Options`; an install
  over an older prefix leaves `include/beers/lp_data/HighsOptions.h` in
  place. The usage error for a field written directly and the other
  messages that name the class use the new name. The C API is unchanged.
- The pair-search docs (`compl_probe.md`, `propagation_hardening.md`,
  `restart_policy.md`, `branching_policies.md`, `intersection_cuts.md`)
  describe the solver as it is: dates, change narration and provenance tags
  removed, measured findings kept with their setup, and passages that no
  longer held for the code corrected or removed.
- The heuristics docs (`heuristics.md`, `determinism.md`,
  `parallel_tree_search.md`, `root_lp_racing.md`) describe the solver as it
  is: dates, change narration and provenance tags removed, measured
  findings kept with their setup, and passages that no longer held for the
  code corrected or removed.
- `solver_options.md` lists every option a run can set: the table "HiGHS
  options added by the fork" every Beers setting with a value and the new
  table "Built-in solver options" the 56 built-in options, each with type,
  default, range and a plain description (`TestFeatureControls docs`
  checks both against the option records, every record in exactly one
  table); the website's Tap list and `llms.txt` show them as two more
  lists, and `--help` points to them. The banner's `Compl. cuts` row shows
  the node cut frequency with node cuts on (it always said `freq 1`), and
  frequency 0, which adds no cut separator, shows `off`. The usage text
  says that the root SD block is on by default.
- The lambda docs (`lambda_probe_propagation.md`, `lambda_cleanup.md`,
  `lambda_bound_tightening.md`, `implementation_details.md`) describe the
  solver as it is: dates, change narration and provenance tags removed,
  sections about removed code reduced to their measured findings, stated
  as why the present design does not do that, and names checked against
  the code.
- `solver_options.md` describes the options as they are: dates, "added
  on" notes, audit labels, run labels, campaign ids and change narration
  are gone, measured findings keep their setup, the `Removed options`
  section keeps the rows with a measured result (without a "when" column),
  and the links into `measured_negatives.md`, `heuristics.md` and
  `beers_lp.md` use the real heading anchors, so those files drop their
  kept old anchors.
- The knob tables of `solver_options.md` drop the `Exercised?` column (the
  audit of 157 benchmark runs, not a property of the solver), and the file
  drops the audit's other uses (the table of the CLI configurations of the
  recorded runs and the run counts in the text and in the `Removed options`
  rows, and the matching notes in `measured_negatives.md`, which drops four
  entries that held no measurement); where the column held a measured
  result or the setup of the Verdict's measurement, that moved into the
  Verdict. The website's option list reads the shorter rows
  unchanged. `beers_unit_feature_controls_docs` also checks the old
  environment spellings of the **Old prefixes** paragraph against the code,
  and `beers_feature_controls_cli` the error lines the `-o` and `-P` rows
  quote and the seven `mip_` options the `-o` row lists against the solver.
- The option `time_limit` is the limit of the whole bilevel run: `-o
  time_limit=X` (an options file, the C API's `beers_set_option`) limits the
  run like `-t X` and wins over `-t` and `beers_set_time_limit`; before, it
  limited nothing and only printed an Overrides row. The banner shows it in
  the `Time limit` row. A negative `-t` or `--seed` is a usage error (a
  negative `-t` stopped at once, a negative seed was ignored). `-t`, `-j`,
  `-p`, `--seed`, `-b`, `--memory-limit` and
  `--follower-unboundedness-time-limit` are shorthands of their options
  with unchanged precedence (in front of the option list, `--memory-limit`
  at its end). An explicit `random_seed`, `presolve`, `time_limit`, `threads`,
  branching, tree-memory, node-PADM-frequency, verbosity or follower-budget
  setting has no `Overrides` row: the banner's own rows show it (`-o random_seed=N` gives the `Random seed` row, `presolve`
  has none). A run that sets no thread count has one thread; without a
  time limit the executable and the C++ library run 3600 s and a C API
  solve has no limit (1e9 s), as before. The library refuses the same
  values: `Solver::solve` and `Solver::usage_error` report a negative
  `Options::time_limit` or `random_seed` and a negative or infinite
  `Options::follower_unboundedness_time_limit`, and the command line names
  the flag (`Invalid time limit (-t)`, `Invalid random seed (--seed)`;
  `--follower-unboundedness-time-limit` refused negative and infinite
  values already). A follower budget set while the check is off prints a
  `Notice` that it has no effect.
- The search classes of HiGHS origin drop "Highs" from their names, with
  no compatibility alias: `HighsSearch` is `NodeSearch`
  (`beers/bnb/NodeSearch.h`, was `HighsSearch.h`), `HighsNodeQueue` is
  `NodeQueue` (`NodeQueue.h`, was `HighsNodeQueue.h`), `HighsDomain` is
  `VariableDomain` (`VariableDomain.h`, was `HighsDomain.h`),
  `HighsLpRelaxation` is `LpRelaxation` (`LpRelaxation.h`, was
  `HighsLpRelaxation.h`), `HighsSeparation` is `CutSeparation`
  (`CutSeparation.h`, was `HighsSeparation.h`) and `HighsDebugSol` is
  `DebugSolution` (`DebugSolution.h`, was `HighsDebugSol.h`); nested types
  follow (`VariableDomain::ConflictSet`, `NodeSearch::NodeData`, ...). The
  installed headers under `include/beers/bnb/` carry the new names; an
  install over an older prefix leaves the old copies in place. Log messages
  that name a class use the new names.
- `core::Options::verbose(bool)` appends the option `bilevel_verbose` to
  the settings list (`verbose(false)` appends `off`), so a later setting of
  the option by name wins; `-V` takes its place in the command line's
  order, and the last of `-V` and `-o bilevel_verbose` wins.
- The LP-engine docs (beers_lp.md, beers_lp_design.md, simplex_interface.md,
  untuned_lp_side.md, lp_groundwork.md, lp_request_dump.md, node_relaxation.md,
  solver_flow.md) describe the solver as it is: dates, change narration and
  provenance stamps removed, measured findings kept with their setup.
- `measured_negatives.md` states each measured negative as a finding: dates,
  change narration, round labels and report pointers removed, measured results
  kept with their setup, and entries whose code the solver no longer has say so.
- The branch-and-bound classes of HiGHS origin drop "Highs" from their
  names, with no compatibility alias: `HighsMipSolver` is `BranchAndBound`
  (header `beers/bnb/BranchAndBound.h`, was `beers/bnb/HighsMipSolver.h`),
  `HighsMipSolverData` is `BranchAndBoundData` (`BranchAndBoundData.h`, was
  `HighsMipSolverData.h`) and `HighsMipWorker` is `TreeWorker`
  (`TreeWorker.h`, was `HighsMipWorker.h`); `MipSolverDataTypes.h` and
  `MipSolverHelpers.h` are `BranchAndBoundDataTypes.h` and
  `BranchAndBoundHelpers.h`. The installed headers under
  `include/beers/bnb/` carry the new names; an install over an older prefix
  leaves the old copies in place. Log messages that name a class use the
  new names. The rename map's file rows keep the base name inside an
  upstream path (`highs/mip/HighsMipSolver.cpp`).
- `-P` (`--padm`) values other than `off` and `improve` are a usage error
  (`Invalid -P '<value>': expected off or improve`, exit 1); they were
  accepted and changed nothing.
- The namespace `beers::mip` of the branch-and-bound layer is renamed
  `beers::bnb`, with no compatibility alias. A user extension spells
  `beers::mip::ComplementarityBranchingPolicy` as
  `beers::bnb::ComplementarityBranchingPolicy` (and every other
  `beers::mip::` name of the installed headers likewise, such as the
  `mip::ComplementarityPairValue` of `beers/node/node_relaxation.h`). The
  include guards of the headers of `beers/bnb/` are `BEERS_BNB_*`.
- The PADM heuristic's run inputs are `padm_heuristic::Parameters`
  (`beers/padm/parameters.hpp`, internal); the values every solver run used
  (inner iterations, penalty update and maximum, the strong-duality,
  partial-minimum and objective tolerances, the objective-cut step, the
  stall stop) are named constants, and the unused HPR lower-bound solve
  is gone.
- The MIP files of HiGHS origin (with the cut helpers `CutSafety` and
  `CutSense`) and the Beers files of the branch-and-bound layer form one
  directory, `beers/bnb/`; `beers/forked/` is gone. Installed headers: the
  Beers headers under `include/beers/mip/` move to `include/beers/bnb/`, and
  `CutSafety.h`, `CutSense.h`, `HighsDebugSol.h`, `HighsDomain.h`,
  `HighsLpRelaxation.h`, `HighsMipSolver.h`, `HighsMipSolverData.h`,
  `HighsMipWorker.h`, `HighsNodeQueue.h`, `HighsSearch.h` and
  `HighsSeparation.h` move from `include/highs/mip/` to
  `include/beers/bnb/`; no compatibility headers. A user extension spells
  `beers/mip/ComplementarityBranching.h` as
  `beers/bnb/ComplementarityBranching.h`, `beers/mip/MipHeuristicHook.h` as
  `beers/bnb/MipHeuristicHook.h`, and `mip/HighsMipSolver.h` (and the other
  moved `mip/...` headers) as `beers/bnb/HighsMipSolver.h`. Classes keep
  their names. An install over an older prefix
  leaves the old copies in place, where a program would pick them up
  silently: remove `include/beers/mip/` and the eleven headers listed above
  from `include/highs/mip/` first.
- `AGENTS.md`: agents remove their worktree, local branch and extra build
  directories once their PR is merged or closed.
- The HiGHS files Beers owns of `lp_data` and `presolve` live in
  `beers/lp_data/` and `beers/presolve/` (`beers/forked/` keeps the MIP
  files). Installed headers: `HPresolve.h` and `HighsPostsolveStack.h` move
  from `include/highs/presolve/` to `include/beers/presolve/`,
  `HighsSimplex.h` and `BeersSimplexSolver.h` from `include/highs/lp_data/`
  to `include/beers/lp_data/`; `include/highs/Highs.h`,
  `include/highs/lp_data/HighsLp.h` and `include/highs/lp_data/HighsOptions.h`
  forward to the headers under `include/beers/lp_data/`. A program that
  includes `presolve/HPresolve.h`, `presolve/HighsPostsolveStack.h`,
  `lp_data/HighsSimplex.h` or `lp_data/BeersSimplexSolver.h` spells them
  `beers/presolve/...` and `beers/lp_data/...`.
- The stock HiGHS heuristics draw the heuristic ledger: each call is
  admitted (floor 0.1, cap 1 effort-s as its sub-MIPs' LP iteration limit)
  and charged its sub-MIPs' work, priced as a PADM MIP block solve, plus its
  other LP iterations; the stock LP-iteration rule applies only to a MIP
  solve without the ledger, and under the ledger `mip_heuristic_effort = 0`
  switches the stock heuristics off. The ledger's hook is installed in
  every bilevel solve, so with every bilevel engine off CLNS is admitted by
  the ledger and the Heuristics table prints (issue #559).
- The structural backlog names the dissolution of `beers/forked`, the
  class renames and the single options class as its open items; the Beers
  members of the classes of HiGHS origin stay members (#453).
- `ComplBranchPointLp::faceOptimum` (installed header
  `beers/mip/ComplementarityBranching.h`) and
  `HighsLpRelaxation::faceCanonicalPoint` take the face LP's iteration
  limit: a branching-point strategy that calls `faceOptimum` passes it, and
  an implementation of `ComplBranchPointLp` accepts it.
- The dual simplex unit test program `beers-test-lp-dual-simplex` is one
  file per part (hand, soundness, random, limits, cost edits, row events,
  column edits) with the shared helpers in `BeersLpDualSimplexTestSupport`;
  the program, its tests in ctest and the order of its test functions are
  unchanged.
- The solve's work clock W books the work of IPX and crossover (#560): IPX
  counts its tableau-row entries and LU operations, and with its linear
  solver iterations they price each IPX solve in simplex ticks, so the
  recovery IPM, the analytic centre and an IPX lane that wins the root LP
  race at `-j >= 2` are part of W and of the heuristic ledger's allowance
  q W. In the root LP race only the work of the participant whose answer is
  used is booked: the other lanes, and the dual simplex when a lane's basis
  is used, book nothing into W.
- The run log of the Beers layers (`beers::util::log_out`) follows the log
  options of the solve's solver object (`output_flag`, `log_to_console`,
  `log_file`, the log callbacks) when no stream is set with
  `set_log_stream`, so a library caller directs the whole run log with the
  HiGHS log options; before, it went to `std::cout` unless a stream was set.
  A stream set still wins; `set_log_stream(nullptr)` returns to following
  the solver object, and `log_stream_set()` reads the stream set. A log
  file and a log callback get the lines without the terminal's styling, a
  callback one whole line per call, possibly from several threads at once.
  Lines written outside every solve still go to `std::cout`. Two solves
  that overlap in time in one process share the log routing of the one that
  started first: the second writes its run log to the first's log, and once
  the first returns, to `std::cout`, not to its own log. The `beers`
  executable sets `std::cout`, so its output is unchanged.
- The tree search keeps a queued node's warm start through
  `DefaultNodeRelaxation::startTag`, which gives the tag of a start
  handle's basis, so the search no longer reads the handle's content; the
  branching code hands the lambda clean-up trace its node through
  `LambdaCleanup::traceNode` instead of reaching the default relaxation's
  clean-up worker with a `dynamic_cast`. The body of the default node
  relaxation is `beers/mip/default_node_relaxation.cpp` and its header
  holds the clean-up worker by pointer, so `beers/node` includes nothing
  of `beers/mip`.
- The Beers parts of the solving report and of the log table's lines are
  helpers next to the forked MIP solver: the report's line shapes
  (`ReportRows::num`, `HighsMipSolver::reportRows`), the -V preparation
  times, LP-iteration breakdown and synthetic ticks, and the table's
  terminal styling (`displayHeader`, `displayRowStyle`); the log is
  unchanged.
- The Beers steps of `runSetup`, `queryExternalSolution` and
  `performRestart` are members of the MIP data: the bilevel rules of the
  symmetry gate and the model sentence, the scope of the hook or callback
  invocation (`UserSolutionCallbackScope`) and the certified callback
  incumbent, the bilevel annotations carried across a restart's rebuild
  (`RestartAnnotations`) and the comparison of the rebuild with the model
  it replaces (`RestartRebuildCheck`); behaviour and log are unchanged.
- The Beers steps of `HighsSearch::evaluateNode` and `branch` are members
  of the search: the pinned upper limits (`EvalLimitPin`), the node
  profile's whole-call timer (`NodeProfileTimer`), the node solve through
  the relaxation, the leaf, the closure or recovery of a node left without
  a branching, the node whose LP no method solves and the start kept for
  the child; behaviour is unchanged.
- The Beers steps of `HighsMipSolver::runRootRestartPhase` and
  `finalizeModelStatus` are members of the MIP solver: the root's
  [root-timing] baseline (`rootTimingBaseline`), the work mark at the end of
  the first root evaluation (`noteRootEndWork`), the log's handover from the
  root to the tree (`logRootHandover`), and the bilevel status rules for an
  optimum the search never accepted (`withdrawUnacceptedPairOptimum`) and
  for a node closed without an LP answer (`markIncompleteSearch`);
  behaviour and log are unchanged.
- The Beers steps of a root separation round are member functions of the
  MIP data: the exit of a template-only round that added no cut
  (`templateOnlyRoundAddedNoCut`), the count and the exit of the root cut
  lane's tailing-off rule (`countRootBoundStall`, `rootCutLaneTailedOff`)
  and the separation trace (`traceRootSeparationRound`); behaviour and log
  are unchanged.
- The factory hook of the solver object's simplex solver holds the
  engine's factory `createBeersSimplex` from the start of the program
  (constant-initialised, declared with the interface in
  `BeersSimplexSolver.h`) in place of a registration by a static object in
  `BeersObjectLp.cpp`. `check_layers.py` tells the two layers of
  `beers/lp_iface` apart: the engine adapter (`ENGINE_UNITS`) is included
  outside the directory only by tests and tools, it includes of the client
  side only the shared types, tally and conversions, and a client unit
  includes it only where listed (the request dump).
- The owners of the auxiliary LPs (`AuxLpOwner`), their set-up
  (`set_up_owned_lp`) and the hints of their solves (`aux_lp_hints`) are
  `beers/lp_iface/AuxLpOwner.{h,cpp}`; the lambda clean-up includes it
  instead of `beers/data/aux_lp.h`, so no kernel directory includes
  `beers/data`, and `check_layers.py` places `beers/data` in a layer of its
  own above the kernel. Both model facades reconstruct a row's sense with
  one function (`lp_row_sense`, `model_ops.h`) and its bounds with
  `hgs_sense_to_bounds`.
- Test support: ten more Python checkers take their environment from
  `beers_check_lib.environ_without`; the C++ test programs with a private
  check use the checks of `TestUtil.hpp` (`beers_test::quiet::check` for the
  counting ones, `beers_test::throwing::check`); `TestBeersObjectLpCalls.cpp`
  is split into four source files with the same tests; the Beers LP
  conformance run (label `beers_lp_conformance` with `beers_unit`, working
  directory under `build/beers/check`), the LP agreement tests and the
  `beers/check` directory are registered outside the vendored
  `third_party/highs/check/CMakeLists.txt`, under the same conditions.
- `beers_unit_probe_capout` reads the probe pass's cap-out counters from
  the pass (`ProbePass::testHooks()`) and checks that the census line
  states the same counters.
- `reference_optima.txt` holds infeasible and unbounded answers next to
  optima, and `check_kkt_bounds.py` accepts a run that reports the known
  status, or a limit stop whose report does not contradict it; three
  instance tests (`beers_synth_unbrel_infeasible`,
  `beers_synth_unbrel_plainlp`, `_miplp`) and the checker's self-test
  (`beers_check_kkt_bounds_selftest`) pin them, and the table names the
  nine instance tests without a reference answer and why.
- The ctest kind labels say what a test is for: `beers_instance` marks every
  test whose verdict is about the solve of a bilevel instance of
  `beers/check/instances`, also through the library in a test program (23
  tests that carried `beers_unit`), and the run of upstream's suite under the
  Beers LP engine carries `beers_lp_conformance` without `upstream`;
  `beers_unit_log_stream` and `beers_unit_coupling_stats` are
  `beers_log_stream` and `beers_coupling_stats_per_solve`.
- `ctest -R <name>` of one test no longer runs `unit-test-build` first: the
  tests depend on that build (`DEPENDS`) instead of requiring it as a fixture,
  so a full `ctest` still builds before any test starts, and a selection
  without it tests the tree as last built.
- `beers/util` is a leaf: the bodies of its headers are in `beers/util`
  (`log_layout.cpp`), and its headers declare their contents in
  `beers::util` (`FeatureControlFields` and the cut-lane helpers,
  `det_effort`, `beers::util::memory_probe`). The feature-control table is
  `beers/lp_data/FeatureControlTable.{h,cpp}` in namespace `beers`, the
  banner rows `beers/core/feature_control_banner.{h,cpp}`. The table of
  the `BEERS_*` environment variables, the snapshot of the settings that
  change the search and the count of the entry calls that share it are
  `beers/util/env_settings.{h,cpp}` (namespace `beers::util`), the grammar
  of a `BEERS_LP_DUMP` selection `beers/util/lp_dump_selection.{h,cpp}`,
  and `environment_error`, `env_setting_problem` and `EnvironmentCheck`
  `beers/lp_data/EnvironmentCheck.{h,cpp}` with the retired-environment
  check `beers/lp_data/RetiredEnvironment.{h,cpp}` (namespace `beers`):
  `EnvironmentCheck` is declared in `beers/lp_data/EnvironmentCheck.h` in
  namespace `beers`, no longer in `beers/core/env_settings.h` in
  `beers::core`. `check_layers.py` checks every file of `beers/util` and
  that no file outside it defines a function a `beers/util` header
  declares, without exceptions.
- The `main` of the executable runs named steps (`beers/app/run_steps.h`:
  the command line in `command_line.cpp`, the solve in `solve_run.cpp`);
  its output, exit statuses and error order are unchanged.
- The bilevel annotation types (`ComplementarityPair`, `ComplementarityRowPair`,
  `SdTemplate`, `SdLink`, `SdCapBoundData`, `SdCapBoundLink`,
  `BilevelAnnotations`) are defined in their own installed header,
  `beers/lp_data/BilevelAnnotations.h`, in namespace `beers`; `HighsLp`
  includes it and keeps every name as a member type.
- The node LP route (`BeersLpRoute`) keeps its state private and serves
  the routes facade (`BeersLpRoutes`) through member functions per concern
  (answer views, basis services, iterates, kept starts, structural events,
  per-request scratch, configuration and its report lines).
- The LP side's diagnostics `BEERS_LP_NODE_LP_REPORT`, `BEERS_LP_DUMP`,
  `BEERS_LP_SLOW_LOG` and `BEERS_LP_PROBE_LOG` are read from the engine's
  snapshot of the environment (`beers/lp/Env.cpp`), taken when the first
  engine or adapter LP is built; a program that sets one of them must do
  so before then. The simplex solver's routes host converts its call
  statuses and the reduction's presolve status through named conversions
  (`BeersHighsConversions`).
- The environment settings that change the search (the table's `per
  solve` column in `solver_options.md`: `BEERS_DETERMINISTIC`,
  `BEERS_TICKS_PER_SEC`, `BEERS_SD_GATE_MIX`, `BEERS_COMPL_FBBT_ROUNDS` and
  eight more) are read once per solve, at its entry, into one snapshot
  (`beers/util/env_snapshot.h`) that the solve, its sub-MIPs and its
  threads read; two solves in one process with different values give the
  results of two fresh processes, where some of them were latched for the
  process and `BEERS_SD_GATE_MIX` was read at every call.
- `HighsMipSolverData`, `HighsSearch` and `UserSolutionState` own the
  lambda clean-up structure, the lambda probe structure and their workers
  through pointers, so their headers do not include `LambdaCleanup.h` and
  `LambdaProbe.h` (seen by 17 and 5 translation units instead of 79 and
  77). No change in behaviour.
- The complementarity pair valuation is a type of its own,
  `beers::mip::PairValuation` (`HighsMipSolverData::pairValuation`), and the
  lambda clean-up and the lambda probe read the solver through a view,
  `beers::mip::PairModelView`, instead of the whole `HighsMipSolverData`;
  `TestLambdaCleanupSparse` builds the clean-up without MIP solver data. No
  change in behaviour.
- Every heuristic run measures its point in hand against the dual bound of
  its own hook call (`RoundPoints::of`), not against the bound of the
  latest root heuristic round: node PADM and the user node entries against
  the tree's global dual bound the node call publishes, the user entries of
  a separation round against that round's bound. With the point-in-hand
  test move the ledger account those runs are charged to (P or N), their
  calls, effort and skips in the heuristics report (`pt0` of `PADM
  (nodes)`), and the trees of the instances where the test flips. Node
  runs whose incumbent is within the gap of the tree's bound gain a point
  and draw P instead of N (mip-lp generalized interdiction). With
  `bilevel_root_heuristics=off` and no user heuristic on the root call
  points, node PADM and the user node runs counted as having a point and
  drew P; they measure against the tree's bound, mostly draw N and run
  more often.
- `HeuristicFacts` has one writer per value, and every heuristic run takes
  the points of its round (`RoundPoints`) as an argument for its
  point-in-hand test, so the facts hold no function of the root pass. No
  change in behaviour.
- **Behaviour change:** a plain LP or MIP solved with the library
  (`Highs::run`) refuses a malformed or out-of-range value and an unknown
  `BEERS_*` name as a pair model does (error log lines, `kError`, model
  status a solve error, solution invalid), where it ignored the
  environment; `Highs::presolve`, `Highs::postsolve` and the solve of a
  ray request return `kError` with the same lines. A solve inside a
  checked entry call (the executable, `Solver::solve`, an outer `Highs`
  entry) does not check again. No environment setting was removed: all 81
  solver settings act on bilevel solves.
- **Behaviour change:** a malformed or unknown environment setting is an
  error. Every `BEERS_*` variable has a kind in one table
  (`beers/util/env_settings.cpp`, printed in `solver_options.md`), and the
  executable (exit 1 before the instance load), `Solver::solve` (an
  exception; `BEERS_ERROR` from the C interface) and a `Highs` solve of a
  pair model (`kError`) refuse a value its kind does not accept, a number
  out of its range and an unknown `BEERS_*` name, where the solver used to
  warn and go on or ignore it. A switch accepts on/off/true/false/yes/no
  (any case) or an integer and nothing else, so `BEERS_X=0` and
  `BEERS_X=off` are off for the 27 diagnostics that were on whenever set,
  `BEERS_COMPL_REDCOST_LOG=on` is on, and `BEERS_CUT_DIAG` and
  `BEERS_SD_ROOT_AGG_DEBUG` are levels 0 to 2. Integer and number settings
  take no words (`BEERS_NODE_HEUR_DRY_MAX=off`, `BEERS_DVS_TIME=off` are
  errors), no value may carry whitespace and a number has no hexadecimal
  form, a negative value is refused where it was clamped, and a malformed
  `BEERS_LP_DUMP` in a library fails the solve instead of ending the
  process. The CMake package hint `BEERS_ROOT` is accepted and not read. The full list is in the pull request.
- Environment settings read through `beers/util/env_flag.hpp`: one read
  (`beers_env_value`) and one parser per kind of value, with the engine's
  own copy of the same syntax; the messages about a value name it as
  `NAME='VALUE'` everywhere. Read frequencies are unchanged.
- The structural backlog's pair model view item states what the lambda
  clean-up and the lambda probe read from the MIP data and what a narrow
  view of it needs first (#573).
- The heuristic drivers and the root heuristic pass take one
  `HeuristicDriverContext` (budget, latches, results, options, facts,
  candidate injector) built once by `KktHeuristics`; the strategy-cut
  diagnostic and its node counter are `strategy_cuts::FamilyCutDiagnostic`
  instead of a part of `HeuristicReport` and a counter on the manager; the
  header comment of `BilevelGreedy::run` states what each of its two paths
  returns. No change in behaviour.
- The complementarity propagation queue of `HighsDomain` (the pair
  adjacency, the dirty sets of column and row pairs, the stack position of
  live marks) is one type, `beers::mip::ComplPropagationQueue`
  (`beers/mip/ComplPropagationQueue.h`), with its copy rule and its stack
  rules written once; no change in behaviour.
- The complementarity presolve's own state on `HPresolve` is one type,
  `presolve::ComplPresolveState` (`beers/presolve/ComplPresolveState.h`),
  and `ComplementarityPresolve.cpp` is split into its member files: the
  bound tightening (`PresolveComplTighten.cpp`), the pair releases
  (`PresolveComplRelease.cpp`), probing (`PresolveComplProbing.cpp`), the
  strong-duality template veto (`PresolveSdTemplateVeto.cpp`) and the
  remaining members with the counters (`PresolveMembers.cpp`); no change in
  behaviour.
- LP engine housekeeping: the ratio test keeps only its seeded tie-break;
  the object's status conversions sit with the other conversions in
  `BeersHighsConversions`, whose model and basis conversions the callers
  use directly; `LpBasis` loses its unused payload values; the Lagrangian
  bound and the full verification pass get direct unit tests.
- "The model has complementarity pairs" is one predicate,
  `HighsLp::BilevelAnnotations::hasComplementarityPairs`, at every place
  that tested both pair lists of one model; the barrier tree loop closes its
  tree in `TreeSearchDriver::closeTree`. No change in behaviour (#569).
- The node route's cold route is its own unit, `BeersLpColdRoute`
  (`beers/lp_iface/BeersLpColdRoute.{h,cpp}`), with its counters and its
  stage fault hook; the engine's two primal retries after a decline are
  named functions with their start basis and condition; seven facade
  functions without a caller are deleted (`answersSolveState`,
  `solveStateStale`, `holdsVector`, `currentSolveState`,
  `primalValuesValid`, `dualValuesValid`, the sparse `tableauRow`).
- The root heuristic pass hands its lanes to the drivers: the root-LP
  dual-vertex lane with its early no-point fallback is
  `DvsDriver::dvs_rootlp_lane`, the user heuristics' root slots are
  `UserHeuristicHost::root_slot_user`, the root runs and the
  separation-round lane share one completion
  (`GreedyDriver::run_completion`), and the pass takes the drivers and the
  state it reads instead of the whole `HeuristicManager`; no change in
  behaviour. Closes the backlog item (#567).
- `KktModel` keeps each column-based complementarity pair as one record
  (`beers/core/kkt_pair.h`: columns, kind, reference bound) instead of four parallel vectors, and `BilevelRounding` reads the
  records; `KktView` exposes the five accessors of the lower-level presolve
  the heuristics read instead of the object, and `kkt_model.h` includes
  `beers/padm/relaxation_mode.h` instead of the PADM reformulation header;
  no change in behaviour (#568).
- Heuristic ledger wrap-up (#461): the ledger line of the heuristics report
  ends with the root's no-point spend above N that the tree does not count
  (`N forgiven`), so that left = max(0, allowance - spent + forgiven) holds
  on it; `measured_negatives.md` records presolve reuse, a gap stop and a
  larger penalty step for PADM block solves as measured and not built;
  trees identical.
- The heuristics read every setting from `HeuristicOptions`, resolved once
  per solve: `BEERS_NODE_HEUR_DRY_MAX`, `BEERS_PADM_PROBE` and
  `BEERS_TEST_PADM_LANES_SEQUENTIAL` are read in `HeuristicOptions::resolve`,
  and the dual-vertex search's walk parameters are `HeuristicOptions::DvsWalk`
  instead of fields of `RootPrimalConfig`; no change in behaviour.
- The user heuristic host is split into its units: the context and sink of a
  call (`beers/core/user_heuristic_call.{h,cpp}`), the services
  (`user_heuristic_services.cpp`) and the scheduling
  (`user_heuristic_host.cpp`), with unchanged function bodies; the root and
  node certification stay separate, their stop and charge rules differ.
  Closes the backlog item (#562).
- The engine implementation of the simplex solver (`BeersSimplex`) is split
  into an own-engine part (`BeersSimplexOwnEngine`) and a routes-host part
  (`BeersSimplexRoutesHost`), and delegates each service to one of them;
  the engine-to-interface conventions of both (basis status of a fixed
  variable, sign of the logical column, basis condition) are in
  `beers/lp_iface/LpEngineConventions.h`, the three status maps side by
  side in `BeersHighsConversions.h`; no change in behaviour.
- The certification repair LP of a new integer-feasible point runs in its
  own member of the MIP solver data with one owned state, and the
  asynchronous incumbent limits and the root-LP flags are one owned type
  each; no change in behaviour.
- The Beers blocks of the upstream functions `solvingReport`,
  `printDisplayLine`, `runSetup` and `queryExternalSolution` are member
  functions in the Beers member files, each called once at the block's
  place; no change in behaviour.
- The lambda probe's tally of the node solve and its pin round in
  `HighsSearch::evaluateNode`, and the pairs offered at a node LP the
  engine left unanswered in `HighsSearch::branch`, are member functions
  of `HighsSearch`, each called once at the block's place; no change in
  behaviour.
- The node route's engine solve takes its mode (cold route, primal
  simplex, auxiliary LP, work left) as a `SolveMode` parameter instead of
  member flags set before the call and reset after it; no change in
  behaviour.
- `HighsLpRelaxation` keeps its Beers state in owned types of `beers/mip`
  (solve settings, scratch, free-side rule, shared-write rules, root LP
  report, solve purposes, probe chain, face lane), each with the rule of
  what a copy keeps, and the solve-purpose flags are set by a scoped guard
  (`HighsLpRelaxation::PurposeScope`) instead of set/clear pairs; no change
  in behaviour.
- The refactoring backlog no longer lists the reduced-LP engine of the cold
  route: it stays without the recovery restarts before a decline, and the
  solve of the original LP takes a reduced LP it gives up on.
- Website (from `main`, #544, #548): a sitemap, `robots.txt`, canonical
  links, a link preview card, structured data and page titles that name
  each page's subject; Brewing history's tasting notes are hand-written
  per release (`website/src/data/notes.js`), solver changes only, with a
  link to this changelog, and its runs link to their commits on `main`.
- CI on a pull request leaves out the slow tier (`ctest -LE beers_slow`:
  ten tests that need a long run or run alone on the wall clock); pushes
  to `develop` and `main` still run every test. Six cases end their trees
  earlier, and the names and layers checks take 1 s and 4 s instead of
  22 s and 16 s.
- `bilevel_heuristic.h` says which pairs `column_pairs()` and `row_pairs()`
  return: every pair of the reformulation, including the trivially satisfied
  ones the MIP does not branch on.
- Node PADM runs through the shared PADM run path (`padm_run_core`) as a
  run specification, and one function chooses the opening PADM penalty;
  trees and output identical.
- The public problem type `KktReformulation` (`beers/core/kkt_reformulation.h`)
  declares what a library user calls: the constructor, `mip_lp_allowed`,
  `relaxation_refusal`, `instance_data` and `relaxation_mode`; the KKT model
  and its pipeline are the internal class `KktModel` (`kkt_model.h`, not
  installed). The header reaches 7 headers instead of 84, and twenty support
  headers are no longer installed; trees and output identical.
- One heuristic ledger per solve (#461): every built-in heuristic is admitted
  at its call boundary against an account sized from the solve's own work W
  (with a point in hand: 5 effort-s plus 5 % of W, the unused offset lapsing
  at the end of the root; without one: 45 effort-s in the root, then the
  root's spend of it, at least 5, plus 5 % of W) and charged when
  it ends; the per-pass root pool, the node pools, the node warm-up and the
  separate no-point caps of PADM and DVS are gone, and the user heuristics
  get a ledger of their own.
- `KktHeuristics` is the thin dispatcher of the heuristic drivers: it
  decides what runs at which call point and builds the drivers, and
  `RootHeuristicPass` has its own header and calls the drivers; trees and
  output identical.
- The host of the user-defined heuristics is a class of its own,
  `UserHeuristicHost`; trees and output identical.
- PADM in the KKT heuristics (instance build, root runs and lanes, node
  PADM) is a driver class of its own, `PadmDriver`, which reads the
  completion's point through `GreedySeed`; trees and output identical.
- The greedy seed of the root heuristic round, the completion's point that
  PADM's root runs start from and cut below, is state of the round
  (`RootHeuristicPass`) handed to each root PADM run, and its unread dual
  vector is gone; trees and output identical.
- The dual-vertex search of the KKT heuristics, with its root-LP lane and
  no-point fallback, is a driver class of its own, `DvsDriver`; trees and
  output identical.
- The greedy completion of the KKT heuristics, with the polish of its
  points and the per-separation-round lane, is a driver class of its own,
  `GreedyDriver`; trees and output identical.
- The KKT heuristics' shared units are classes of their own:
  `HeuristicFacts` (effective bounds, leader twins, root dual bound, the
  point-in-hand test), `CandidateInjector` (try, inject, KKT point
  assembly) and `HeuristicReport` (table, attribution, heuristics report);
  trees and output identical.
- The heuristic driver files include the headers they use (the forked
  `mip/HighsMipSolverData.h` only in the two that use its solution-source
  values), `PadmDriver`'s internal functions are private, the end-of-root
  entry has no forwarder, the generic primal-dual injection is
  `inject_primal_dual`, and comments describing removed orderings and
  callbacks are corrected; trees and output identical.
- A pull request opened against `main`, the stable branch, is moved to
  `develop` by the `retarget-pr` workflow, except a `release/*` or
  `hotfix/*` branch and the owner's own; `CONTRIBUTING.md`, `RELEASING.md`
  and `AGENTS.md` describe `main` as the default branch.
- No machine name or home-directory path in the tree: the docs say machine A
  and machine B for the two measurement machines, `sd_capacity_bound.md`
  names its run in the evaluation records, and the provenance string of 11 LP dumps in
  `beers/check/lp_dumps/` keeps `benchmarks/...` without the home directory.
- The instance tests compare their answer with the instance's optimum for
  their relaxation: `beers/check/reference_optima.txt` has a relaxation
  column, holds the mip-lp optima the registrations wrote as literals and
  the optima of the most-used test instances, and `check_kkt_bounds.py`
  fails an Optimal, Infeasible or Unbounded answer it cannot judge; its
  unused `--solver-backend` is gone.
- The banner and `beers --version` read "Beers <version>", without the
  HiGHS version; the README and the website credit HiGHS.
- Website: the Tap list lists the exit codes in numeric order and opens
  with "Pour your own", three commands that set switches with `-o`, an
  options file and a preset.
- The public pair branching header `beers/mip/ComplementarityBranching.h`
  reaches 4 headers instead of 100: the pair value struct has its own header,
  `beers/mip/ComplementarityPairValue.h`, and the branching header no longer
  includes the MIP solver data header; trees identical (#514).
- The engine's bound and cost edits from an edit log are built by one
  function, `editsFromLog` (`beers/lp_iface/BeersLpEditLog.{h,cpp}`), for
  the engine implementation's own engine, the node route and the cleanup
  lane; trees identical (#510).
- The simplex solve interface `BeersSimplexSolver` carries only what every
  implementation answers; the engine's retained states, own basis form,
  services answered from a retained state and own paths for hinted requests
  form the separate interface `BeersSimplexRetainedState`, reached through
  `BeersSimplexSolver::retained()` (null for the built-in), and each call
  site in the object states its answer without one. The own basis form is
  the neutral `LpBasis` passed by reference (`Highs::getSimplexOwnBasis`,
  `setSimplexOwnBasis` lose the form id and the untyped pointer), and `bind`
  hands the LP read only; trees identical (#503).
- The state types of the MIP data own their behaviour: the complementarity cut
  regimes are a `CutPhase` enum with their transitions on `CutGlobalizeState`,
  the memory-stop latches are methods of `MipLimits`, the deferred node-query
  queue operations are methods of `UserSolutionState`, and `init()` no longer
  assigns the Beers counters the values they start with. Behaviour unchanged.
- The complementarity pair check is written once in
  `beers/mip/ComplementarityPairCheck.h`: the pair residual, the plain measure,
  the named verdicts of the presolved gate, the incumbent gate, the rejected-leaf
  branching and the separation trigger, and one walk over the original-space
  pairs shared by the final check and the rejected-leaf scan; the strong-duality
  link coverage rule is one function used by the root gate and the stored-box
  policy. Behaviour unchanged.
- `beers_floor_during_submip` becomes `beers_submip_call_starting_stopped`:
  the test helper trips the free-memory floor at a guessed-cutoff call's start
  and holds the call until a worker has latched it, so the test checks without
  a clock race that a call starting with the tree's stop set ends at once
  (#473); `beers_floor_during_submip_root`, the floor tripping while the call
  works, keeps its wall-clock bound and its `beers_timing` label. The other
  tests with a wall-clock bound among their checks carry `beers_timing`, and
  the interrupt-latency case of the unit tests raises the flag at a fixed
  simplex interrupt point of the solve and requires Interrupted.
- `BEERS_NODE_HEUR_START` is read once per solve with the other heuristic
  options, so the warning for a non-numeric value prints once, during
  preparation, also in a solve where no node heuristic runs; the
  complementarity probe pass loses a value it computed and never read and
  an unused parameter.
- The asynchronous tree search of pair models at two or more threads is the
  class `beers::mip::AsyncTreeSearch` (`beers/mip/AsyncTreeSearch.{h,cpp}`),
  out of `TreeSearchDriver::run`: its shared state is data of the class, with
  a statement of which thread uses each member, its lambdas are member
  functions, and the driver keeps the serial loop and the incumbent restart
  check; serial trees identical, parallel runs reach the same results (#489).
- The complementarity root probe is the class `beers::mip::RootProbe`
  (`beers/mip/RootProbe.{h,cpp}`), whose `run()` reads as its phases
  (admission, the serial or parallel pass, booking, applying the decisions),
  and every probe pass is run as `beers::mip::ProbePass(...).run()`; the
  forwarding member `HighsMipSolverData::probePass` is removed.
- The public headers include what their declarations need: `beers/core/solver.h`
  includes only `options.hpp`, `status_codes.hpp` and
  `beers/padm/relaxation_mode.h` (the `RelaxationMode` enum, now in a header of
  its own, included by `padm_reformulation.h`) and forward-declares
  `KktReformulation` and `BilevelHeuristic`; it no longer pulls in
  `kkt_reformulation.h`, `bilevel_heuristic.h`, `env_flag.hpp`, `pbc.hpp`,
  `mip_solver_exit_codes.hpp` or `<unistd.h>` (a translation unit that includes
  only `solver.h` reads 4 project headers instead of 100, 1.0 MB preprocessed
  instead of 4.3 MB). Code that includes `solver.h` and constructs or uses a
  `KktReformulation` must include `beers/core/kkt_reformulation.h`, and code
  that derives from or names the members of `BilevelHeuristic` and its context
  and sink types must include `beers/core/bilevel_heuristic.h`, as the example
  does. `kkt_reformulation.h`, `instance_data.h` and `options.hpp` drop the
  headers and standard headers their declarations do not use. The install step
  installs the HiGHS-side headers as before and only a named list of Beers
  headers (`beers_public_headers`, `beers_support_headers` in
  `cmake/sources.cmake`): 63 instead of 119, `beers/padm/relaxation_mode.h` and
  `beers/util/log_layout.hpp` (the live display of a host program) among the
  public ones; these internal headers are no longer installed:
  core/bilevel_rounding.h, core/dual_vertex_search.h, core/heuristic_budget.h,
  core/heuristic_engine_state.h, core/heuristic_latches.h,
  core/heuristic_manager.h, core/heuristic_options.h, core/heuristic_results.h,
  core/kkt_heuristics.h, core/solver_heuristics.h, core/strategy_cuts.h,
  data/aux_file_parser.h, data/aux_lp.h, data/instance_loader.h,
  lp/BasisFactor.h, lp/BasisFactorImpl.h, lp/Bits.h, lp/Config.h, lp/Decline.h,
  lp/DualSimplex.h, lp/DualState.h, lp/Engine.h, lp/Env.h, lp/EtaFile.h,
  lp/ExactSign.h, lp/IndexedVector.h, lp/LpData.h, lp/MinorFactor.h,
  lp/MinorUpdate.h, lp/RatioTest.h, lp/SolvePathModel.h, lp/Timers.h,
  lp/Tolerances.h, lp_iface/BeersLpCleanupLane.h, lp_iface/BeersLpEditLog.h,
  lp_iface/BeersLpNodeState.h, lp_iface/BeersLpRoute.h,
  lp_iface/BeersLpRoutes.h, lp_iface/BeersLpStartStore.h,
  lp_iface/BeersSimplex.h, lp_iface/LpEnginePresets.h, lp_iface/LpRequestDump.h,
  mip/ComplProbeSettings.h, mip/ComplementarityCuts.h, mip/LambdaCleanupTrace.h,
  mip/ProbePass.h, mip/SdRootAggregate.h, mip/TreeSearchDriver.h,
  mip/root_primal.hpp, node/cut_handover.h, padm/default_terminator.hpp,
  padm/options.hpp, padm/padm_heuristic.h, padm/status_codes.hpp,
  padm/time_traits.hpp, util/CondVarWait.h, util/MemoryProbe.h,
  util/det_effort.hpp (#490).
- The live terminal footer, its redraw thread, its exit handler and its
  handlers for SIGINT, SIGTERM, SIGHUP and SIGQUIT belong to the `beers`
  executable (`beers/app/TerminalFooter.cpp`); the library keeps the progress
  state and exposes it to a host program through `util::LiveDisplay` and
  `util::live_frame` (part of #463). For library users: a program that calls
  `Solver::solve` with stdout on a terminal no longer gets the footer, the
  redraw thread or the signal handlers, and with `BEERS_BNB_PLOT=1` it no
  longer gets the chart under the tree view's final table; the table stays,
  as in a piped log, not cut to the terminal width. The command-line program
  is unchanged.
- The complementarity separator's statistics (`BEERS_CUT_DIAG`,
  `BEERS_CANDSTAT`, `BEERS_FLOORSTAT`, `BEERS_COMPL_GLOBAL_STATS` and the
  `[depthstat-cut]` lines of `BEERS_DEPTHSTAT`) belong to the MIP solve, its
  sub-MIPs included, and print at the end of each top-level solve of a model
  with pairs instead of once at process exit: two such solves in one process
  print one block each, not one accumulated block; nothing is printed for a
  pair model that the bilevel driver closes without entering the MIP solver,
  for a solve that leaves by an exception, or by a process that solves no
  pair model; and the `[depthstat-round]`/`[depthstat-loop]` lines, still
  printed at exit, now follow them.  The five switches and
  `BEERS_NODE_PROFILE` are each read once, at their first use, and fixed for
  the process (`BEERS_NODE_PROFILE` through `beers_node_profile()`) (#485).
- The complementarity probe pass is the class `beers::mip::ProbePass`
  (`beers/mip/ProbePass.{h,cpp}`): the state its lambdas shared is data
  members, the lambdas are member functions, and `run()` is the sequence of
  the pass's phases; `ProbeProof`, `ProbeShare`, `ProbePassConfig` and
  `ProbePassOutputs` live in its header; trees and probe outcomes identical
  (#484).
- The heuristics read the KKT reformulation through a const view
  (`KktView`) instead of a friend declaration, and their state, hook and
  setup live on `SolverHeuristics`, which the `Solver` owns; node PADM and the
  user node heuristics share one node cadence type (part of #463). For library
  users: `KktReformulation` no longer has `add_user_heuristic`,
  `num_user_heuristics`, `user_heuristic_names`, `setup_root_heuristics`,
  `set_heuristic_time_budget`, `install_greedy`, `greedy_dom_shift` (now on
  `KktView`) or the `PadmRootOptions`/`HeurResult` aliases (now on
  `SolverHeuristics`); user heuristics are registered through
  `Solver::add_heuristic` as before. `KktReformulation::run_mip()` called
  directly prints no heuristics summary (the solver passes it as the
  `after_solve` callback). The heuristic state (registered user heuristics,
  latches, results, engines, budgets) belongs to one `Solver`: a second
  `Solver` on the same reformulation starts clean instead of inheriting the
  first one's registrations, and destroying the `Solver` takes the heuristic
  hook off the KKT model.
- The Beers memory limits, reported tallies and log display state of
  `HighsMipSolverData` are held in three Beers structs, `MipLimits`,
  `MipCounters` and `MipDisplay` under `beers/mip` (#478).
- The heuristic state on `HeuristicManager` is held in parts: the budget
  (`HeuristicBudget`), the one-shot latches (`HeuristicLatches`), the root
  heuristics table (`HeuristicResults`) and one state struct per engine
  (PADM, greedy, rounding, DVS, user heuristics); the heuristic options (the
  PADM options, the feature controls, the KKT model's feasibility tolerance,
  gap tolerances and value limit) are resolved once at the heuristic setup
  into `HeuristicOptions` instead of being read from the model at each call
  (#487).
- The C++ test programs under `beers/check` share their support code (check
  styles, tolerance compares, check-LP reading, scheduler attach, output
  capture) through `TestUtil.hpp`, `LpRouteTestSupport.hpp` and
  `SolveTestSupport.hpp`, and the Python checkers share theirs (reference
  optima, report parsing, arguments) through `beers_check_lib.py` (#483).
- The Beers test registration is split into one file per subject under
  `beers/check/registration/`, every test registered through helpers that
  take its command and properties in one call; tests carry the labels
  `beers_unit`, `beers_instance`, `beers_timing` or `upstream`. The test list
  is unchanged (#480).
- The state of the complementarity pair probe that `HighsMipSolverData` keeps
  across probe passes (pass gate, budget trackers, report tallies, probe LP,
  improving-solution bound, pseudocost harvest, leverage pairs) is one
  `beers::mip::ComplProbeState` member in `beers/mip/ComplProbeState.h`;
  trees identical (#477).
- The state of the restart policy of pair models that `HighsMipSolverData`
  keeps across tree searches (stall flag, incumbent-restart count,
  guessed-cutoff restart request, incumbent cutoff check results) is one
  `beers::mip::PairRestartState` member in `beers/mip/PairRestartState.h`,
  which also holds the test whether the incumbent cutoff check applies;
  trees identical (#482).
- The remaining Beers state of `HighsMipSolverData` outside the asynchronous
  tree is held in four Beers structs under `beers/mip`: `RootPrimalState`
  (guessed-cutoff sub-MIP, candidate one-opt, complementarity LNS effort),
  `UserSolutionState` (node cadence, deferred node queries, effective boxes,
  user-solution certification), `SdRootState` (strong-duality root rows and
  the first LP's seed) and `CutGlobalizeState` (node-cut globalization and
  cut-usefulness regime); the unread `clns_time_` is removed; trees
  identical (#488).
- No environment variable carries data between layers of the solver: the
  node cadence of the heuristic hook is a setting of the solver object,
  `Highs::setMipNodeQueryFrequency`, instead of `BEERS_USERSOL_NODE_FREQ`
  (#470, #472), and the verbosity is set once per solve from
  `Options::verbose` (or `BEERS_VERBOSE` for a library caller) and read through
  `beers_verbose()`, so two solves of one process each keep their own (#470).
- The Beers LP dual simplex unit `beers/lp/DualSimplex.cpp` is split into files of the same class
  by concern (model, basis, shifts, verification, recovery, checkpoints, bound, certificates,
  exports, `PrimalPhase2.cpp`); the dual loop and its inlined steps stay in `DualSimplex.cpp`,
  function bodies are unchanged and trees identical (#464).
- The Beers LP engine holds the incremental verification base of `DualSimplex` in an owned struct
  `VerifyState` with its own sizing for a load and a row event (#495).
- The Beers LP engine holds the Lagrangian bound and cutoff-check state of `DualSimplex` in an
  owned struct `BoundState` with its own sizing for a load and a row event (#496).
- The Beers LP engine holds the primal simplex state of `DualSimplex` (candidates, rejections,
  ratio-test scratch, Devex weights, bound perturbation) in an owned struct `PrimalState` (#497).
- The Beers LP engine holds the entry perturbation's bounds and cache of `DualSimplex` in an owned
  struct `PerturbCache` (#498).
- The Beers LP engine holds the Farkas check results and the tolerance-mix scratch of
  `DualSimplex` in an owned struct `FarkasScratch` (#499).
- The test fault hooks and test-only reads of the Beers LP `DualSimplex` are reached through
  `testHooks()`; the engine's public surface carries no test-only members (#500).
- The Beers LP engine's settings that no caller changes are constants in `beers/lp/Config.h`, the
  modes no caller selects are gone, the recovery's standalone attempts restore the settings by a
  scope guard, `beers/lp_iface/LpEnginePresets.h` names the engine configurations of the adapter, and
  the weight-update rule, the iteration cap and the Devex restamp are written once; trees identical (#471).
- The conversions between the solver object's LP types and the engine's neutral model, basis,
  basis-status and sense types are written once in `beers/lp_iface/BeersHighsConversions.{h,cpp}`,
  with compile-time checks of the basis-status value correspondence; `BeersObjectLp`,
  `BeersSimplex`, the request dump and the replay tool (all but its model conversion from the
  object's LP) use them; the simplex interface
  `BeersSimplexSolver` is a solve interface over the retained-state interface
  `BeersSimplexRetainedState`; trees identical (#479).
- The heuristic driver `beers/core/kkt_heuristics.cpp` is split into one source
  file per concern (dispatch, bounds, root pass, DVS, node schedule, candidates,
  PADM, greedy, report, user heuristics) with unchanged function bodies; the
  unused `HGSOptions`, `SolutionHandler` and the empty `public:` block of
  `KktReformulation` are deleted; trees are unchanged (#466).
- Eight leaf headers sit in the directory of their users: `env_flag.hpp`,
  `log_layout.hpp`, `det_effort.hpp` and `feature_controls.h` in `beers/util`,
  `root_primal.hpp` in `beers/mip`, `time_traits.hpp` in `beers/padm`,
  `AuxiliarySolve.h` in `beers/lp_iface`, and the engine's model, basis and
  sparse-vector types in `beers/lp/LpTypes.h`, which `LpSolverTypes.h`
  includes; `beers/core`, `beers/padm`, `beers/lp` and `beers/app` leave the
  directory include cycle and `beers/lp` includes nothing outside itself (#465).
- The members of `HighsMipSolverData` written for Beers are in files named
  after their concern: `MipSolverDataPairs.cpp`, `MipSolverDataRestart.cpp`,
  `MipSolverDataRoot.cpp`, `MipSolverDataMemory.cpp`, `MipSolverDataExternal.cpp`,
  `MipSolverDataCertify.cpp` and `MipSolverDataTreeSnapshot.cpp` next to
  `MipSolverDataProbe.cpp` and `MipSolverDataRemap.cpp`; two write-only
  CLNS ladder fields are gone, and the node-cut and separation-round depth
  statistics share one depth-bucket helper (#467).
- PADM declares a partial minimum without the confirming alternation once the 1st block's
  next costs equal its last ones, one rule for LP and MIP blocks: under `-r mip-lp` 4 to 14 of a root
  run's 11 to 30 MIP block solves were such confirmations (89-instance panel: same 59 solved,
  wall time 0.941, bmilplib 0.770; `-r lp-lp` trees unchanged) (#448, #460, #462).
- Website: the home page and How it's brewed say that Beers is a hard fork of
  HiGHS 1.15.1, what it keeps of HiGHS and what Beers added, with the request
  to cite HiGHS; `AUTHORS` and `beers/README.md` point to HiGHS as well.
- `LICENSE.txt` states that Beers contains code derived from HiGHS and points
  to the HiGHS licence notice in `third_party/highs/LICENSE.txt`.
- On the upstream ports branch, names Beers wrote lose the HiGHS prefix: the cut
  helpers (`CutSafety.h`, `CutSense.h`, `CutSense`, `BoxInterval`,
  `roundCutRhs` and the other rounding and dropping functions), the heuristic
  hook (`MipHeuristicHook`, `MipHeuristicCallPoint`), the condition-variable
  wait (`beers/util/CondVarWait.h`), `BEERS_FORCE_INLINE` and the temporary
  MPS file `beers_mps_XXXXXX`; names from HiGHS code keep their names. The
  install tree has no `highs_export.h`, which nothing used (#415).
- Website: How it's brewed and the tap notes describe the exact
  strong-duality rows next to the pairs, and the restarts and sub-MIP that
  they bring to `-r lp-lp` models; `beers_lp.md`, `AGENTS.md` and the
  development skill match the solver as well, and `solver_flow.md` and
  `solver_options.md` say that the dual vertex search, the stock primal
  heuristics and the generic separators run on exact-row models (#455).
- Under the internal `-r mip-lp` the bilevel primal heuristics (completion,
  rounding, dual vertex search, root and node PADM, user heuristics) run
  also when the leader has integer columns, each keeping those columns
  integral; the dual vertex search walks at fixed integer columns instead of
  refusing every model with one (so it also runs on exact strong-duality
  models under `-r lp-lp`), and a MIP first block of PADM is bounded and
  booked by a deterministic work measure and runs without sub-MIPs,
  probing and solution enumeration (#104).
- On the network-interdiction instances with an implied-binary leader
  (`tree-*`, `rndgraph-*`) the exact strong-duality formulation keeps the
  complementarity pairs, where it dropped them before. At `-j 2` and above
  these models now run the asynchronous tree.
- `bilevel_derived_dual_bounds=off` switches the closed-form dual bounds off
  for every model; it was overridden where the structural certificate of
  the exact strong-duality rows held.
- On the upstream ports branch, CI runs for ready pull requests into
  `feat/upstream-1.16-ports`, and CI and the test `beers_split_names` check
  that the rename map is applied (`standalone_split.py names --check`) (#437).
- On the upstream ports branch, the README, the website, `CITATION.cff`,
  `third_party/highs/VENDORED.md` and the CMake build notes present Beers as a
  bilevel solver derived from HiGHS: what HiGHS provides, what Beers adds, and
  that Beers is not a general LP or MIP solver (#431).
- On the upstream ports branch, the second root-heuristic seed is the
  optimum of the plain LP (the presolved model without the strong-duality
  rows) instead of the first root LP's, so greedy and PADM run from a point
  that does not depend on which optimal vertex the root LP returns; one
  extra LP where an aggregated row is appended (#424).
- On the upstream ports branch, the automatic choice of the face-canonical
  branching point is independent of which optimal vertex the node LP
  returns: it requires a finite bound on every pair dual and counts the
  violated pairs at the canonical point only, instead of comparing that
  count with the vertex's (#413).
- On the upstream ports branch, `third_party/highs/VENDORED.md` is the one
  document on the fork's relation to upstream HiGHS: base, which changes are
  bilevel-specific, and every patched upstream file (#422).
- On the upstream ports branch, the member functions written for Beers of
  the forked node queue, search, separation and debug solution move
  to `beers/mip/*Members.cpp`, so the forked files hold the upstream
  members; every solve is unchanged (#406).
- On the upstream ports branch, the member functions written for Beers of
  the forked `HighsMipSolverData` move to `beers/mip/MipSolverDataProbe.cpp`,
  `MipSolverDataRemap.cpp` and `MipSolverDataMembers.cpp`, and the pair value
  and branching-point types of its header become `beers::mip` types; every
  solve is unchanged (#407).
- On the upstream ports branch, the member functions written for Beers of
  the forked `HighsMipSolver` and `HighsDomain` move to
  `beers/mip/MipSolverMembers.cpp` and `beers/mip/DomainMembers.cpp`; every
  solve is unchanged (#408).
- On the upstream ports branch, the member functions written for Beers of
  the forked `HighsLpRelaxation` move to `beers/mip/LpRelaxationMembers.cpp`,
  `LpRelaxationFace.cpp` and `LpRelaxationRootRace.cpp`; every solve is
  unchanged (#409).
- On the upstream ports branch, the member functions written for Beers of
  the forked `HPresolve` and `HighsPostsolveStack` move to
  `beers/presolve/ComplementarityPresolve.cpp` and `PostsolveAffineMap.cpp`,
  with the presolve timing they share in `beers/presolve/PresolveTiming.h`;
  every solve is unchanged (#410).
- On the upstream ports branch, the member functions written for Beers of
  the forked solver object `Highs` move to
  `beers/lp_data/SolverSimplexMembers.cpp` and `SolverBilevelMembers.cpp`,
  with the annotation remap of a deletion from the forked
  `HighsInterface.cpp`; every solve is unchanged (#411).
- On the upstream ports branch, the Beers declarations outside the classes
  of the forked MIP and presolve headers move to Beers headers that those
  headers include, and `HighsMipWorker::resetSearch`, the separation
  destructor and the domain's two-sided row scan, anchored long-row scans
  and upper-bound infeasibility test move to Beers files; every solve is
  unchanged (#454).
- On the upstream ports branch, the free Beers helpers of the forked
  separation, MIP solver and MIP solver data (the generic-separator gate,
  the depth statistics, the status names, the root-timing block, the repair
  LP set-up) and `HighsMipSolverData::publishTreeSnapshot` move to Beers
  files, with their declarations in `beers/mip/SeparationHelpers.h`,
  `MipSolverHelpers.h` and `RepairLp.h`; every solve is unchanged (#451).
- On the upstream ports branch, presolve finds the complementarity pairs of
  an empty member column through a column index instead of scanning every
  pair, with identical reductions: presolve of `neos-873061_0_100` takes
  1.7 s instead of 4.6 s (#326).
- On the upstream ports branch, the MIP presolve gives a continuous column
  with an infinite bound an infinite capacity-threshold range, as the tree
  does: presolve derives the bounds the tree's propagation derives (on
  interdiction models the pair primals' upper bounds) and they are model
  bounds for every later step, the strong-duality root block included.
  Against develop on 10 seeds, mip-lp: generalized interdiction 1.087 and
  148 solved against 154 (general30-20-10-20-20-7 4.35x through its
  first-tree incumbent; without it 0.997; general20-30-20-20-20-8 and
  general30-30-30-20-20-5 solve 1 of 10 each, against 7 and 2, and
  reach develop's tree size when the optimum is known from the start),
  knapsack interdiction 0.948 and 196 solved against 195 (#274).
- On the upstream ports branch, the LP relaxation of a pair model keeps the
  model's free sides of pair duals and of continuous columns outside every
  pair until the first restart (from then on it uses the domain's bounds),
  PADM runs again from the leader-lifted root
  point when its run from the root point misses the root bound, the DVS run
  from the lifted root point comes before the DVS run without a point, and
  an unbounded root LP is checked against the domain's bounds. Against
  develop (10 seeds): lp-lp knapsack interdiction 0.913, satellites 1.033,
  clique interdiction 1.001; mip-lp knapsack interdiction 1.001 (interKP
  0.996), clique interdiction 0.924, generalized interdiction 1.034 (#247).
- Solves that never had complementarity pairs (plain MIPs, bilevel models
  whose pairs the bilevel presolve removes) and their sub-MIPs plunge
  depth-first, as upstream HiGHS 1.16 does: about 9 % less branch-and-bound
  time on the inter-fire family at one thread; solves that start with pairs
  keep their search (#206).
- A solve whose restart leaves a model without complementarity pairs plunges
  depth-first from that restart on, with its sub-MIPs: branch-and-bound time
  0.968 on the 309 affected collection instances (mip-lp, knapsack
  interdiction 0.943); other solves keep identical trees (#235).
- The strong-branching iteration budget is a quarter of the former one until
  the third restart, as in upstream HiGHS 1.16 (#3213): inter-fire
  branch-and-bound time 0.895 at one thread; pair-model trees unchanged
  except a few mip-lp cells (#215).
- The built-in simplex (literature preset, `bilevel_simplex_solver=highs`)
  clears dual phase 2's free-variable list when phase 1 starts, and HFactor
  keeps a column's minimum pivot at the absolute pivot tolerance (upstream
  HiGHS #3353, #3352, #3354); two solve errors of upstream's regression
  models are gone, `beers-lp` trees are unchanged (#220).
- On the upstream ports branch, upstream HiGHS lives in `third_party/highs/`
  in upstream's own layout: the verbatim and patched sources, upstream's unit
  tests and instances, `extern/`, the C++ example, and upstream's README,
  `AUTHORS`, `LICENSE.txt`, `THIRD_PARTY_NOTICES.md` and `Version.txt`. The
  move is generated by `beers/tools/standalone_split.py` and changes no
  source file (#312).
- On the upstream ports branch, the upstream files Beers changed most (the
  `Highs` object with its options and model type, the MIP solver and its data,
  search, domain, LP relaxation, node queue, separation and debug solution,
  presolve and the postsolve stack) and the simplex interface live in
  `beers/forked/` with their HiGHS names; the library is defined in
  `beers/CMakeLists.txt` and the `beers` executable in
  `beers/app/CMakeLists.txt`; `HighsCutSense.h` and `HighsCutSafety.{h,cpp}`,
  written for Beers and included by vendored files, live in the vendored
  block. Generated by `beers/tools/standalone_split.py`; the only source
  edits are the include lines that name those three files (#313).
- On the upstream ports branch, the Beers Catch test cases run in their own
  binary `beers-unit-tests` under `beers/check/`, alone and in any order;
  the upstream test files they lived in are verbatim upstream (#212).
- On the upstream ports branch, the Beers files and types lose the HiGHS-style
  prefix (`beers/mip/ComplementarityBranching.h`, `beers/util/MemoryProbe.h`,
  `beers/data/model_ops.h`, `LambdaCleanup`, `HighsLp::SdTemplate`, ...),
  the Beers MIP features live in `namespace beers::mip`,
  the 116 ctest names ending in `_highs_bnb` drop that suffix, each forked file names its
  upstream file, and the record of upstream ports is
  `third_party/highs/PORTS.md`; `standalone_split.py names` applies
  `beers/tools/rename-map.tsv` to a branch with the old names (#369).
- On the upstream ports branch, the memory probe lives in
  `beers::memory_probe`, the LP relaxation's deferred incumbent writes are
  `DeferredSolution`, the ctest names `beers_rounding_budget_<case>`,
  `beers_user_service_budget` and `beers_deterministic_backend` carry no
  `highs` infix, and `beers/tools/rename-to-beers.py` with its keep markers
  is gone (#377).
- On the upstream ports branch, the seven options Beers added to the MIP
  layer carry the prefix `bilevel_` instead of `mip_`
  (`bilevel_complementarity_branching_policy`,
  `bilevel_complementarity_branching_point`,
  `bilevel_complementarity_cut_limit`, `bilevel_complementarity_cut_frequency`,
  `bilevel_best_bound_node_interval`, `bilevel_max_tree_memory`,
  `bilevel_min_free_memory`); the literature preset sets
  `bilevel_complementarity_branching_point=node`, and an option under the
  `mip_` spelling is a usage error that names the `bilevel_` option (#377).
- On the upstream ports branch, the library is `libbeers` (`libbeers.so`,
  CMake target `beers::beers`, package `beers` with `beers-config.cmake`,
  pkg-config `beers.pc`), versioned from `beers/VERSION` (0.5.2, SOVERSION
  0.5); the install include directory stays `include/highs`, and configure
  removes `libhighs*` files from the library output directory (#377).
- On the upstream ports branch, the help, option errors, the banner row of
  `--no-builtin-root-heur` and the model-status errors name Beers' parts
  instead of HiGHS (`Error: option: unknown option name or invalid value in
  'k=v'.`), the unused solution source `Y` (HiGHS solution) is gone, and the
  flag `--highs-option` is a usage error that names `-o`, which does the
  same (#377).
- On the upstream ports branch, the CMake project is `BEERS` with the
  version of `beers/VERSION`: the documentation installs to
  `share/doc/BEERS`, the CPack vendor is the Beers authors, the exported
  compatibility property is `INTERFACE_BEERS_MAJOR_VERSION`, and
  `beers-config.cmake` sets `BEERS_VERSION` to the Beers version; the
  `HIGHS_*` variables the vendored block reads are set from
  `third_party/highs/Version.txt` (#377).
- On the upstream ports branch, the cut helpers `HighsCutSafety.{h,cpp}` and
  `HighsCutSense.h`, written for Beers, live in `beers/forked/mip/` beside the
  forked MIP files; the vendored files that use them include them as forked
  headers (#327).
- `measured_negatives.md` records three measured dead ends for the instances
  whose strong-duality block is refused for a free link dual: bounds from the
  relaxation, a level-1 RLT lift of the dual system, and a sign split of the
  free duals.
- The test suite holds under machine load: the two load tests run alone and
  load only the CPUs the process may use, multi-thread solver tests declare
  their threads to ctest, clock-bound instance tests end on node limits with
  the time limit as a hang guard, and tests judged by an output pattern also
  check the exit code (#468).
- `BeersLpCleanupReplay.cpp` and `ab_compare.py` live in `beers/tools/` (#469).
- The root reduced-cost snapshot of the complementarity probe is one
  struct, `beers::mip::ComplRootSnapshot`, held as `compl_root_` (#512).
- The incumbent restart check of the tree search of pair models is the
  class `beers::mip::PairRestartCheck` (`beers/mip/PairRestartCheck.{h,cpp}`),
  owned by `TreeSearchDriver` and passed to `AsyncTreeSearch` by reference;
  the predicate of the mixed-model restarts is `mixedPairRestartsApply`
  (#502).
- The gate of the incumbent-triggered restart and the thresholds of the
  incumbent cutoff check of pair models are pure functions over their
  inputs (`beers::mip::incumbentTriggerDue`, `cutoffCheckIntegersDecide`,
  `cutoffCheckPairsDecide`, `cutoffCheckVerdict`), covered branch by branch
  by the unit test `beers_unit_pair_restart_decisions` (#507).
- The LP engine's settings that only the tests change (thresholds lowered
  to reach large-LP paths, switches that force or turn off one path) leave
  `beers::lp::Config` for `beers::lp::TestOverrides`, reached through
  `DualSimplex::testHooks().overrides`; `Config` holds what the adapter
  sets. Defaults, trees and logs are unchanged (#557).
- The website's deploy instructions list as build watch paths the files
  the site build reads, except `CHANGELOG.md` (`website/*`, `beers/docs/solver_options.md`,
  `beers/app/presets.cpp`, `beers/app/command_line.cpp`,
  `beers/app/run_steps.h`), so a pull request that changes none of them
  triggers no site build, and name `develop` as the only preview branch
  (#671).
- `branching_policies.md` states what the face rule's bounded-dual
  condition certifies: on the measured models where the face point is
  chosen, the domain's bounds on the pair duals are implied by the LP, so
  the condition acts there as a sufficient test for a face bounded in the
  pair duals, not as a family proxy (#679).
- The `[padm-sub]` trace line prints the time limit set on the block's
  solver object (`time_limit_set`; `inf` where the engine answered by its
  own path or no limit was set), and `beers_padm_work_wall` asserts that a
  host-solved LP block's limit is offset by its solver object's run clock
  (`run_time0 + time_limit`, less the call's time before the set-up). The
  unreachable LP path of the PADM block's solver-object solve is removed:
  that solve is a MIP block's only (#689).
- The unit test case `BeersObjectLp-engine-takes-time-limit` covers the
  time limit of an LP request the engine answers, on the node route and on
  the cleanup lane: the engine's limit is the request's, less the time the
  call spent before the engine's solve (#695).
- `sd_architecture.md` states the evidence of the SD protection policy as
  measured: paid on every template, the protection gains nothing on the
  espresso set's 46 unprotected templates or on ten seeds of the two
  instances it cited; `measured_negatives.md` holds the numbers (#698).
- The docs match the code before the release: the `bilevel_root_dual_bounds`
  verdict states no numbers (they are in `lambda_bound_tightening.md`), the
  website's root step names the root dual bounds, the `-o` example is a
  HiGHS option, `-i` accepts a plain `.mps` model, RELEASING.md's changelog
  check lists squash merges, and an option change also updates the READMEs
  and the website (#714).

### Removed

- `solver_options.md` drops its "Removed options" section: the file lists
  the options that exist; retired option and environment names are still
  refused at startup.
- The class `beers::core::Options` and its installed header
  `beers/core/options.hpp`: a solve takes the registered options
  (`Solver::Options` is `HighsOptions`), set through
  `HighsOptions::setOptionValue`. Setup code changes as follows:

  | before | after |
  |---|---|
  | `beers::core::Options options;` | `beers::core::Solver::Options options;` |
  | the options class as upstream HiGHS code names it (header `include/highs/lp_data/HighsOptions.h`) | `BeersOptions` (the same header reaches it) |
  | `options.time_limit(60)` | `options.setOptionValue("time_limit", 60.0)` |
  | `options.threads(4)` | `options.setOptionValue("threads", HighsInt(4))` |
  | `options.presolve("off")` | `options.setOptionValue("presolve", "off")` |
  | `options.random_seed(5)` | `options.setOptionValue("random_seed", HighsInt(5))` |
  | `options.branching_policy("pseudocost")` | `options.setOptionValue("bilevel_complementarity_branching_policy", "pseudocost")` |
  | `options.memory_limit_gb(2)` | `options.setOptionValue("bilevel_max_tree_memory", 2048.0)` (the value is in MB) |
  | `options.follower_unboundedness_time_limit(0.5)` | `options.setOptionValue("bilevel_follower_unboundedness_time_limit", 0.5)` |
  | `options.check_follower_unboundedness(false)` | `options.setOptionValue("bilevel_follower_unboundedness_check", false)` |
  | `options.builtin_root_heuristics(false)` | `options.setOptionValue("bilevel_root_heuristics", false)` |
  | `options.verbose(true)` | `options.setOptionValue("bilevel_verbose", true)` |
  | `options.add_highs_option(n, v)` | `options.setOptionValue(n, v)` |
  | `options.add_preset_option(n, v)` | `options.setOptionValue(n, v, OptionSource::kPreset)` |
  | `options.preset(label)` | third argument of `Solver::print_config_banner` |
  | the getters `options.time_limit()`, `threads()`, `memory_limit_gb()` | the fields `options.time_limit`, `options.threads`, `options.bilevel_max_tree_memory` (MB); a field holds the value set, else the registered default `inf`, `0` and `inf`, where the getters returned the effective defaults 3600 s, 1 thread and 0 (no cap); a solve whose settings name neither `threads` nor `time_limit` still runs on one thread with 3600 s |
  | `beers::core::Options::Real`, `Options::Count` | `beers::core::Solver::Real` (`double`), `Solver::Count` (`int`) |
  | `options.highs_options()`, `highs_option_from_preset(i)` | `options.settings()` (each with `name`, `value`, `source`) |
  | a chained `options.time_limit(60).threads(1)` | one `setOptionValue` call per setting; check each status, a refused setting fails the solve |
- The environment variable `BEERS_VERBOSE`: setting it stops the run with
  an error that names the option `bilevel_verbose`. Code outside a solve's
  verbosity scope (a model built before `Solver::solve`, a solver object
  driven directly) is quiet unless the program opens a
  `beers::util::VerboseScope`; the scope's `or_environment` parameter and
  the getter `core::Options::verbose()` are removed.
- `beers::core::Options::padm_node_freq` (installed header
  `beers/core/options.hpp`), the test program
  `beers-test-padm-node-freq` and the test-settings parameter of
  `beers::app::run_main`: the node-PADM frequency is the option
  `bilevel_padm_node_frequency`.
- The command-line values `-P first` and `-P stationary` and the flag
  `-Q` / `--padm-penalty` (usage errors): root PADM always runs the
  objective-cut improvement rounds and opens at the automatic penalty;
  `-P off` and `-P improve` stay. The C++ settings
  `core::Options::padm_mode` and `padm_penalty` are removed with them.
- `beers::core::Options::padm_time_limit` and `padm_max_iteration`, which
  nothing set: a root PADM run's time is what the heuristic ledger grants
  and its iteration limit is 200.
- The guessed-cutoff sub-MIP and its option `bilevel_guessed_cutoff_submip`
  (now an unknown option), with its restart request, its LP-iteration line
  in the solving report and the stop channel of an inline sub-MIP (434
  on/off: mip-lp 266 = 266 solved at 0.996, lp-lp 356 = 356 at 0.999;
  issue #559).
- The environment variable `BEERS_FACE_CANON_ITERS`: the face LP's
  iteration limit of the face branching-point strategy is fixed at 20000
  and passed through `ComplBranchPointLp::faceOptimum`, and setting the name
  stops the run. The test `beers_face_iteration_fallback` sets the limit to
  0 through that call. No change in behaviour at the default.
- The environment variable `BEERS_TEST_PADM_NODE_FREQ`: the checkers that
  ran node PADM at every evaluated open node run the test program
  `beers-test-padm-node-freq`, the executable's steps (`run_main`,
  `beers/app/run_main.cpp`) with `Options::padm_node_freq` set from its first
  argument, and setting the name stops the run. No change in behaviour.
- The environment variable `BEERS_LP_PERTURB_MAX_ROWS`: the row bound of
  the Beers LP entry perturbation is fixed at 5000 (`Config::perturbMaxRows`),
  and setting the name stops the run. Its ctest
  `beers_lp_probe_capout_missrun_neos-1337307`, which raised the bound, and
  that test's fixture are gone. No change in behaviour at the default.
- The dual fallback of the greedy completion, which no input reaches:
  `BilevelGreedy::finish` asserts that the completion's own duals are in
  hand, and `BilevelGreedy::run` takes no incumbent. No change in behaviour.
- The `move` command of `beers/tools/standalone_split.py`, with its edit
  tables and path rewrite: the split it carried out is in the tree; the
  `manifest`, `records`, `names` and `check` commands are unchanged.
- The probe value gate judges re-solves in groups only; the mode that judged
  every re-solve on its own, which no run selected, is gone, and so is the
  test accessor `liveLp()` of the Beers LP engine, a duplicate of `data()`.
- On the upstream ports branch, upstream parts without a bilevel use: the
  documentation site, the examples no build compiles, the NuGet, Julia,
  COIN-OR, Nix, web-demo and vcpkg packaging, the GPU build of PDLP, code
  upstream never calls (`highs/test_kkt`, `HPresolve::debug`, the
  refactorization and INVERT-extension paths of `HFactor`), the Python
  bindings and the C, C# and Fortran interfaces; trees are unchanged (#291).
- On the upstream ports branch, PDLP (cuPDLP-C and HiPDLP, the `pdlp` and
  `hipdlp` values of `solver`, the `pdlp_*` options) and the first-order
  method of the LP interface; trees are unchanged (#292).
- On the upstream ports branch, HiPO with its AMD, METIS, RCM and BLAS
  libraries and the extras library, the `HIPO` build option, the `hipo`
  solver values and `hipo_*` options, and the HiPO lane of the root LP
  race (IPX is the one lane); trees are unchanged (#293).
- On the upstream ports branch, the `highs` executable with CLI11, its
  ctest instance cases and the plain-MIP checks of the Beers suite that ran
  it (`beers_plain_mip_identity`, the plain-MIP arm of
  `beers_lambda_probe_propagation_identity`); trees are unchanged (#294).
- On the upstream ports branch, the QP solver (`qpasm`, the `qp_*`
  options); an instance with a quadratic objective is refused with one
  message by the instance loader and PADM; trees are unchanged (#295).
- On the upstream ports branch, the Beers code that the refusal of quadratic
  instances leaves unreachable: the quadratic blocks of the instance data
  and their loader, model-builder, PADM and solution-handler terms, the
  Hessian helpers, the quadratic-follower stand-downs of the lower-level
  presolve and the follower unboundedness check, and the QP checks of the
  engine's ranging and reduction; trees are unchanged (#297).
- On the upstream ports branch, the check for quadratic constraints of the
  models Beers builds (`hgs_is_qcp`, `constraints_all_linear`), which always
  passed; trees are unchanged (#304).
- On the upstream ports branch, `Highs` API features Beers never calls: the
  IIS and the feasibility relaxation, iCrash, multi-objective solves, the
  standard form LP, the deprecated methods with the hot start record and
  the INVERT pivot recording behind it, and uncalled accessors, with the
  options of the removed features (`iis_strategy`, `iis_time_limit`,
  `write_iis_model_file`, the `icrash*` options, `blend_multi_objectives`)
  and the options no code reads (`simplex_crash_strategy`, `mip_ipm_solver`,
  `write_model_to_file`, `write_presolved_model_to_file`,
  `write_solution_to_file`, `write_presolved_model_file`); trees are
  unchanged (#305).
- On the upstream ports branch, diagnostics no Beers path or test switches
  on: the unused `MipTimer` class, and the built-in simplex's
  transformation-stage density regression, summary-data analysis and
  INVERT form analysis, and the model-data analysis of `highs_analysis_level`,
  with the statistics only their reports read; the debug-level checks stay;
  trees are unchanged (#306).
- On the upstream ports branch, solver functions without a caller in the
  tree (forked and vendored MIP, presolve, postsolve, simplex, factor, model
  and utility helpers, `HighsDynamicLibrary`, `HighsRaceTimer`); trees are
  unchanged (#350).
- On the upstream ports branch, the PBM image writer of the constraint matrix
  and the Hessian (`Highs::matrixImage`, the options `write_matrix_image` and
  `write_hessian_image`); trees are unchanged (#352).
- On the upstream ports branch, debug code behind `const bool` switches fixed
  to false outside the built-in simplex and factorization (reports, dumps and
  asserts of `Highs`, the MIP solver, presolve, postsolve and the MPS reader,
  with `removeRowsOfCountOne`); trees are unchanged (#353).
- On the upstream ports branch, the built-in simplex's debug reports and its
  simplex and factor timers (`SimplexTimer`, `FactorTimer`, the clock calls
  and the factor-timer arguments of `HFactor` and `HSimplexNla`); trees are
  unchanged (#356).
- On the upstream ports branch, the analysis-level bits nothing reads (8 solver
  time, 32 NLA time, 64 MIP data, 256 presolve time); `highs_analysis_level`
  accepts 0 to 150; trees are unchanged (#357).
- On the upstream ports branch, cost and bound ranging (`Highs::getRanging`,
  the option `ranging`, the ranging method of the simplex interface) and the
  ill-conditioning analysis (`Highs::getIllConditioning`), with the tests of
  only these; trees are unchanged (#359).
- On the upstream ports branch, functions of Beers' own code that nothing
  calls (data helpers, LP-interface accessors and conversions, the PADM
  solver-name getters); trees are unchanged (#360).
- On the upstream ports branch, the built-in simplex's iterative refinement
  of the proof row and its dual-feasibility debug check (switches fixed to
  false), the Beers LP statistics nothing reads (the factor's
  Forrest-Tomlin, compact and eta-pass statistics, engine counters without a
  reader, `Engine::lastStatus`) and `PadmHeuristic::copyright`; trees are
  unchanged (#368).
- On the upstream ports branch, interface code Beers never calls: the IPX C
  interface, the IPX helpers without a caller (starting-point loader,
  debugging getters, the BasicLU object solves), `Highs::crossover`, and
  the file input and output for basis, options, info, run data, presolved
  model and log file, with the options `read_basis_file` and
  `write_basis_file` and the upstream tests of only these; trees are
  unchanged (#416).

- The `EXP` CMake block, the `BEERS_PAD` and `BEERS_LINK_REVERSE` build switches, and the Beers LP
  unit-test parts that need a trace or workload fixture nothing produces (the
  `BEERS_LP_FIXTURE_SOURCE` tests, `workload`, `costwl`, the real-trace factor cases) (#469).
- `CoutSilencer`, which pointed the process-wide `std::cout` at a private
  buffer while the root heuristic pass, the separation-round greedy lane,
  node PADM and the user heuristics' separation-round lane ran, and PADM's
  `quiet` option with its plumbing. Every solver called there is silent by
  its own setting; default-mode stdout and trees are unchanged. Debug output
  moved: PADM's progress lines (`[padm] Improvement round ...`, `Iterate
  ignored ...`) print to stderr under `BEERS_PADM_DEBUG` and nowhere else,
  all `BEERS_GREEDY_DEBUG` lines go to stderr, and `BEERS_PADM_SOLVER_LOG`
  now also applies to the root PADM lanes and prints the `[padm-debug]` dump
  of the root-built instance, which the redirect used to swallow. A user
  heuristic's own `std::cout` output now reaches the log (#476).
- The LP engine's behaviour only tests selected: Dantzig pricing in primal
  phase 2, the per-solve form of the free-column rule
  (`perturbFreeAbort` 4), the largest-pivot ratio-test tie-break
  (`Config::tieBreak` off), the entry-perturbation multiplier and the
  never-set objective debug output (`debugObjective`), with the tests of
  those modes (#557).
- 47 built-in solver options are no longer settable: their values are fixed
  at the former defaults, and setting one through `-o`, an options file, the
  C API or `setOptionValue` fails as an unknown option name does. They are
  `kkt_tolerance`, `primal_residual_tolerance`, `dual_residual_tolerance`,
  `optimality_tolerance`, `simplex_dual_edge_weight_strategy`,
  `simplex_primal_edge_weight_strategy`, `simplex_min_concurrency`,
  `simplex_max_concurrency`, `timeless_log`, `write_solution_style`,
  `glpsol_cost_row_location`, `mip_max_start_nodes`, `mip_lp_age_limit`,
  `mip_pool_age_limit`, `mip_pool_soft_limit`, `mip_report_level`,
  `mip_allow_cut_separation_at_nodes`, `mip_min_logging_interval`,
  `log_githash`, `use_implied_bounds_from_presolve`, `keep_n_rows`,
  `cost_scale_factor`, `allowed_cost_scale_factor`, `ipx_dualize_strategy`,
  `simplex_permute_strategy`, `max_dual_simplex_cleanup_level`,
  `max_dual_simplex_phase1_cleanup_level`, `simplex_price_strategy`,
  `simplex_unscaled_solution_strategy`, `no_unnecessary_rebuild_refactor`,
  `rebuild_refactor_solution_error_tolerance`,
  `dual_steepest_edge_weight_error_tolerance`,
  `dual_steepest_edge_weight_log_error_threshold`,
  `dual_simplex_cost_perturbation_multiplier`,
  `dual_simplex_pivot_growth_tolerance`, `presolve_pivot_threshold`,
  `presolve_reduction_limit`, `restart_presolve_reduction_limit`,
  `presolve_substitution_maxfillin`, `factor_pivot_tolerance`,
  `start_crossover_tolerance`, `less_infeasible_DSE_check`,
  `less_infeasible_DSE_choose_row`, `max_centring_steps`,
  `centring_ratio_tolerance`, `mip_pscost_minreliable`,
  `factor_pivot_threshold`. The option `use_original_HFactor_logic`, which
  nothing read, and `mip_search_simulate_concurrency`, the single-thread
  replay of the parallel rounds on models without pairs, are removed
  together with their fields. No change in behaviour at the defaults.
- 12 built-in solver options that only tests set are no longer settable,
  with their values fixed at the former defaults: `highs_analysis_level`,
  `mip_improving_solution_save`, `mip_improving_solution_report_sparse`,
  `mip_improving_solution_file`, `mip_root_presolve_only`,
  `mip_lifting_for_probing`, `mip_min_cliquetable_entries_for_parallelism`,
  `mip_heuristic_run_zi_round`, `mip_heuristic_run_shifting`,
  `simplex_dualize_strategy`, `presolve_rule_test`,
  `presolve_remove_slacks`. The unit tests whose subject was one of them are
  removed: upstream's TestDualize file and its cases
  MIP-get-saved-solutions, MIP-get-saved-solutions-presolve, ZI Round and
  Shifting Heuristics, presolve-only-at-root and lifting-for-probing;
  presolve-slacks keeps only its part that does not set
  `presolve_remove_slacks`, and other tests drop their setting of one of the
  options.
- The special treatment of retired names: the environment check keeps one
  rule for names, a `BEERS_*` name that is not a setting stops the run with
  the error of an unknown name (`BEERS_VERBOSE` and the other retired
  `BEERS_*` names included), and a value its kind does not accept stops it
  as before; a name without the `BEERS_` prefix, such as one under `HBS_`
  or `HIGHS_COMPL_`, is ignored and no longer stops the run. The list of
  retired environment names (`beers/lp_data/RetiredEnvironment.{h,cpp}`),
  the feature controls' replaced names (the `Replaces` column of
  `solver_options.md`) and the old-prefix rule are deleted. The former
  `mip_` spellings of the `bilevel_` options get the error of an unknown
  option, and `--highs-option`, `-Q` / `--padm-penalty` and `-P first` /
  `-P stationary` the usage error of an unknown flag or value; none of them
  names a replacement. Installed headers: `FeatureControl`
  (`beers/lp_data/FeatureControlTable.h`) loses its `replaces` member, and
  `beers/lp_data/RetiredEnvironment.h` is no longer installed. The verbose
  `Env knobs` row lists the `BEERS_*` variables only.
- The fixed-format MPS reader, its option `mps_parser_type_free` and the
  writer's fixed format are removed: one reader reads every MPS file, free
  or in fixed column layout, so `LI`, `UI` and `BV` bounds, a file without
  an RHS section and names over eight characters read as they spell. Errors
  naming the line: text after a ROWS name or after the last field of a
  COLUMNS, RHS, RANGES or BOUNDS line, a row that ROWS does not define
  (COLUMNS, RHS, RANGES), a bound on a column that COLUMNS does not define;
  where a name with a space is the likely cause the error says to replace
  the blanks in the `.mps` and the `.aux` file. The right-hand side of a
  free N row and a range on an N row are ignored with a warning, and a
  warning in any section (duplicate entries, fractional integer bounds) now
  makes the read a warning. The `.aux` parser refuses a variable line of
  more than a name and a coefficient (#700).

### Fixed

- The root completion no longer runs past the `-t` deadline when the root
  LP ends optimal after it: a wall left of zero or less is a passed
  deadline, and the completion declines before its first solve
  (neos-5114902-kasavu_0_100 ran to the harness kill at 420 s on `-t 300`).
- A MIP start that presolve maps to a different point is replaced by that
  point's postsolve when the postsolve is feasible and the start is
  infeasible or worse, so the reported solution and objective describe one
  point; otherwise the start keeps its own objective. The reconvergence
  proof of a degenerate basic column moves the small terms it drops to its
  right-hand side at their bound and is dropped where such a term or a row
  side is unbounded (#705).
- The dual-simplex test program's Farkas check decides the side of a ray
  entry whose sign its own evaluation leaves unresolved by the entry's exact
  sign: an entry on the finite side of a half-bounded column is charged
  against that bound and is no label finding; an entry whose exact sign is
  undetermined (a product outside the exact evaluation's range, or one
  that underflows in double) fails the check. Every run, the fuzz mode
  included, requires zero label findings.
- The cleanup lane takes the time the call spent before its engine's solve
  (the routes before the lane, the lane's workspace load) off the request's
  time limit, as the node route does; before, it passed on the whole limit
  (#695).
- An LP answer with a NaN or an infinity in a vector its consumers read
  is refused where the branch-and-bound layer takes it in: the node LP
  takes the error path of a failed solve (its vectors read as zeros), the
  λ-cleanup keeps the raw values, the face lane and the two repair LPs
  count a failed solve, and a Farkas proof that is not finite is dropped;
  `-V` prints `Refused LP answers` when there is one. The incumbent store
  and the tree workers' limits refuse a point that holds a value or yields
  an objective that is not finite. The violated-pair scans
  of the separation trigger and the complementarity cuts use the shared
  both-sides-positive verdict.
- Component installs and component packages are complete: every install
  rule names its component (`cli`: the `beers` executable; `libs`:
  libbeers with its soname link and namelink, the headers, the CMake
  package files and `beers.pc`), the documentation and the licence and
  notice files go into both components, and
  `cmake --install <build> --component <name>` and
  `cpack -D CPACK_ARCHIVE_COMPONENT_INSTALL=ON` give a `libs` archive with
  the library, headers and licences in place of an empty one (the default
  install component was the single name `cli;libs`, and the library,
  headers, package and documentation files were in no packaged
  component); the full install and the monolithic archive hold the same
  files as before, and ctest `beers_install_consumer` installs each
  component on its own, fails when a file of the full install is in no
  component or a component lacks a licence or notice file, and builds and
  runs its consumers against the `libs` prefix alone.
- The installed package carries the licence of the LP file reader inside
  HiGHS (`third_party/highs/highs/io/filereaderlp/LICENSE`, Copyright (c)
  2020 Michael Feldmeier, MIT) as `LICENSE_filereaderlp.txt`, and `NOTICE`
  and `THIRD_PARTY_NOTICES.md` name it; the licence and notice files are
  one list in CMake (`BEERS_INSTALLED_NOTICES`), and ctest
  `beers_install_consumer` fails when one of them is missing or empty in
  the installed documentation directory (or differs from its source), or
  when a licence file of the source tree is in neither list (the scan finds
  every separately named `LICENSE*`, `LICENCE*`, `COPYING*`, `NOTICE*` and
  `COPYRIGHT*` file outside `.git`, `node_modules` and build trees).
- `standalone_split.py names` settles a token row of a branch when the
  same row (old name, new name and flags) is applied on develop and the
  merge with develop is still open (two branches carrying one rename),
  where it refused a line of the branch spelling the old name; a branch
  merging another branch that holds the same row stays checked;
  the self-test's git configuration also colours the file names of `git
  grep -l`, and an expectation covers a branch row outside a merge where
  develop does not have the new name.

- The readers and writers of model, solution and auxiliary files read and
  print numbers in the classic "C" locale whatever locale the program sets:
  under a comma-decimal C locale (`de_DE.UTF-8`) the MPS readers read a
  cost of 1.5 as 1 and a bound of 4.5 as 4 and reported success, the LP
  reader, the `.aux` parser and numeric `BEERS_*` values refused numbers
  with a decimal point, the solution file reader and the debug solution
  reader followed the global C++ locale, and the MPS, LP and solution
  writers printed decimal commas that no reader accepts. One helper,
  `util/ClassicLocale.h`, serves them and the option text parser. On
  Windows the writers still follow the program's C locale. The `beers`
  executable never sets a locale, so its runs are unchanged.

- `standalone_split.py names` carries a branch across a develop merge that
  brings in lines spelling the old name of a token row the branch added and
  applied itself: while the merge is open or committed, such a row counts
  as applied (no file that `names` rewrites spells its old name on the
  branch's side, and the other side has its new name in no code) and the
  merge check skips it, where it refused with "the two names would merge".
  A row committed but not applied, and a row whose new name develop brings
  in as another thing, stay checked. Every git call of the tool pins the
  settings of a user's git configuration that change the text it reads
  (colour, line numbers, path quoting, pager).

- Option text with a fractional number, such as
  `setOptionValue("mip_rel_gap", "0.5")` or the C API's
  `beers_set_option(p, "mip_rel_gap", "0.5")`, is read with a decimal point
  whatever locale the program sets: under a comma-decimal C locale
  (`de_DE.UTF-8`) it read 0 and reported success. Every text gives the
  value it gave in the classic locale; a decimal comma (`0,5`) stays
  refused.

- `solver_options.md` and `parallel_tree_search.md` said that the parallel
  root probe pass (`bilevel_parallel_root_probe`) and the parallel tree
  run at `-j >= 2` only "in wall mode". Since 2026-11-20 both also run
  with tick budgets, as the row of `bilevel_parallel_tree` already said.
- `beers_free_memory_floor_j1` and `_j2` no longer depend on how the
  machine makes memory resident: their LD_PRELOAD helper no longer touches
  1 GB (on a slow runner the floor saw the block half touched and the solve
  exited before the helper wrote its report), it makes the probe's
  resident-set reading show 1000 MB and then 1200 MB inside the tree, and
  the tests also require that the readings under the 1 GB gate did not stop
  the solve.
- `beers_padm_work_wall` no longer lets machine speed decide whether node
  PADM is admitted: its incumbent case runs only the completion at the root
  and sets the policy rate to 1e7, so the heuristic ledger admits node PADM
  at the first node from tick work alone. Before, it failed on loaded or
  slower machines since PR #603, whose intended tree change left the point
  account below PADM's floor of 1 effort-second within 200 nodes. The root
  must still finish inside the test's 60 s. A third case keeps wall-mode
  root PADM's block solves under the same checks.
- `beers_interKP-400-100-5-5_miplp_j4_incumbent_restart` no longer depends
  on thread timing (issue #491): the test turns off the root probe's
  parallel pass, whose own threads made the trees after each restart vary,
  and runs at seed 17, where the trigger fires at a pause.
- The structural backlog (`beers/docs/internal/refactoring_backlog.md`)
  lists four closed items no more: `beers/data` in the kernel's include
  cycle, the two layers of `beers/lp_iface`, the bilevel types nested in
  `HighsLp.h` and the one-function `main`.
- CI on `main`: documentation- and website-only pull requests report the required check, and the unit tests no longer depend on the order of the cases (the fixes of #545 and #323 on `develop`).
- The two-thread case of `beers_work_report` no longer fails under machine
  load: whether the second tree worker takes a node before a tree restarts
  depends on the schedule, so the test checks that the workers' split adds
  up to W's tree parts and that the second worker's work is in W once it
  took a node, instead of requiring that work in every run (#575).
- The coupling diagnostic (`BEERS_COUPLING_STATS`) and the round depth
  statistics of `BEERS_DEPTHSTAT` belong to one solve: each top-level solve
  of a model with pairs prints its own block at its end, on the lambda
  columns of the model each LP solves. They were process-wide and printed
  at exit, so a second solve in a process, the PADM block MIPs and the
  LPs after a restart counted into one block, against the lambda columns
  of the first LP the process solved.
- The floor tests of the guessed-cutoff sub-MIP no longer assert that the
  call's sub-MIP spent LP iterations before its root probe, which depends
  on where the call lands in the tree; the placing in the probe and the
  probe LP census show the stop inside a working sub-MIP.
- The node profile (`BEERS_NODE_PROFILE`) is gathered only when the tree
  runs at one thread: at two or more threads the tree workers wrote its plain
  counters without protection. Such a solve prints one line saying the
  profile is gathered at one thread only instead of the `[node-profile]`
  lines (#552).
- A free-memory floor (`bilevel_min_free_memory`) that trips during a
  guessed-cutoff sub-MIP call stops the call and the solve also at one
  thread, and at two or more threads whether or not another worker is in
  its loop: the call's sub-MIP reads the floor of the solve that runs it at
  the places where it polls the tree's stop flag (issue #473). The floor
  tests raise the memory in a thread of the call and run at `-j 1` and
  `-j 4`.
- A pull request that changes only documentation or the website no longer
  waits forever for the required `build-test-linux` check: CI starts and
  skips the build, which counts as passed. Pull requests touching the website
  or the files it reads now build the site.
- The library builds on macOS again: the unity build left out
  `reader.cpp` by its path before the HiGHS sources moved to
  `third_party/highs`, so the exclusion matched nothing and the build
  failed on a redefinition of `kHighsInf`. CI compiles the library in the
  same unity batches on Linux, so a collision is caught there.
- `beers --help` lists every branching rule `-b` accepts and says what
  `-Q 0` does; the README and `solver_options.md` count 22 test-program
  variables; the website no longer scrolls sideways on narrow screens and
  names IPX as the root race's interior point lane.
- `LICENSE.txt` is the plain MIT licence, so GitHub recognizes it; the
  note on the code derived from HiGHS moved to `NOTICE`, installed beside
  it. The citation on the website's Bar staff page carries the solver's
  title and year in place of placeholders.
- Root reduced-cost fixing returns at once when an incumbent found since the
  last root LP evaluation (the complementarity LNS ladder's, say) has left the
  global domain infeasible, as RENS and RINS do; it ran on a copy of that
  domain whose backtrack left its row activities stale, which failed the
  activity check of an assert build and started a pointless sub-MIP (#459).
- A heuristic hook installed in place of the bilevel adapter receives node calls
  at the cadence the solve sets, and `MipHeuristicHook` keeps `runHeuristics` as
  its only member; `BEERS_USERSOL_NODE_FREQ` and `HIGHS_USERSOL_NODE_FREQ` stop
  the run as names that are not a setting (#472).
- A MIP solve with `output_flag=false` no longer prints the `-V`
  `[root-timing]` block or `[async-tree]` line, the `BEERS_NODE_PROFILE`
  summary or the `[lambda-cleanup]` diagnostics to `std::cout`. At
  `-j >= 2` under `BEERS_VERBOSE`, the PADM lanes printed the root-timing
  block from their MIP blocks on two threads at once while the root pass
  held `std::cout` on a string buffer, which corrupted the heap; the lanes
  now also start after the root pass redirects `std::cout` (#445).
- PADM's MIP blocks (`-r mip-lp`, or the exact strong-duality rows) no
  longer spend budgets sized for LP blocks: the work clamp of a block solve
  is also its MIP's LP iteration limit, so a block's root LP stops at it; node
  PADM gives a MIP block no 5x safety margin; and a root run's no-point
  allowance ends at its first point (#428).
- At `-j >= 2` the fallback LP of an all-integer-fixed node and the
  recovery LP now carry their search's worker, so a point they find goes
  to the worker's buffer instead of the serial acceptance from a worker
  thread; the audit of the parallel tree next to the SD capacity cut is
  written out in `sd_capacity_bound.md`, and the `-V` `[async-tree]` line
  counts the capacity cuts that workers add (#434).
- A root strong-duality corner row whose coefficient lies below the
  solver's `small_matrix_value` is now refused unless the drop can be paid
  for over the column's box; before, `addRow` dropped the coefficient, the
  row landed without a postsolve index, and the next restart's presolve
  threw `vector::_M_default_append` (random instance lb02104, `-r mip-lp`,
  literature preset) (#104).
- On models with capacity links (`bilevel_sd_capacity_bounds`) the
  capacity-cut guard also switches off the C5 redundant-pair release
  (`bilevel_presolve_compl_redundancy`), the one existence-based pair rule
  without a proof that it keeps an optimum the capacity cuts keep;
  `beers/docs/sd_capacity_bound.md` classifies every pair feature against
  the cut and replaces assumption (A6) (#417).
- On the upstream ports branch, inequality strengthening returns only valid
  rows: it stops at a cover in which a member's coefficient rounds to zero,
  as for a member whose reduced cost is about 1e-9 times the largest one, so
  `1e5 x0 + 5e-5 x1 <= 1e5` with x1 in [0, 1000] is not turned into
  `0.05 x0 <= 0`; its passes are capped at 1000 per row entry, with a time
  check every 1000 passes (#446).
- On the upstream ports branch, the installed package compiles against the
  Beers C++ API (every included header is installed; ctest
  `beers_install_consumer`), carries the HiGHS, pdqsort and zstr licences,
  build-tree binaries have no empty RUNPATH elements, `-DBUILD_CXX_EXE=OFF`
  configures and builds, and the dead `FAST_BUILD=OFF` branch, the extra
  unit test build and the unset PDLP and QP iteration counts are removed
  (#441).
- On the upstream ports branch, two root solves keep to the solve's limits:
  the plain LP behind the second root-heuristic seed is skipped once a limit
  (time, user interrupt, memory) is reached, and its point is dropped at a
  restart, whose presolve can shift or scale the columns it keeps; the
  analytic-centre interior point solve gets the solve's remaining time, and
  a centre it stopped at the limit is not used (#442).
- On the upstream ports branch, Beers LP clears its basis-repair mark at the
  start of every solve: a repair in a solve that ended by primal pivots left
  it set, and the next warm solve then shifted every large wrong sign of its
  own edits instead of choosing dual phase 1 for them (#440).
- On the upstream ports branch, the log lines about a user solution whose
  duals were re-derived print its objective in the original space, as its
  rejection does; the ports ledger describes what the port of #3313 changed,
  and the comment on `HighsDomain::boundRange` states what it returns (#439).
- On the upstream ports branch, inequality strengthening stops at a cover
  whose coefficients all round to zero, which ran without end when the
  remaining violation was about 1e-9 times the smallest cover coefficient,
  and keeps only the valid steps taken before (#438).
- On the upstream ports branch, presolve ends at the time limit in two
  phases that ran past it: inequality strengthening renormalizes a cover's
  remaining violation before dividing by it, so the quotient is exact and
  a cover cannot get zero coefficients, which kept the loop running with a
  step of zero (a restart presolve of `cvs16r128-89_50_50`), and clique
  extraction from the rows stops at the time limit (`bab2_0_100` spent
  300 s there under `-t 120`, #429) (#430).
- Beers LP shifts the wrong signs that follow a basis repair instead of
  starting dual phase 1, which pivoted the removed column back into the
  singular basis and alternated with the next repair; on the root LP of
  `core2536-691_0_100` this alternation cost up to 58 000 iterations (#361).
- On the upstream ports branch, the tests `beers_floor_during_submip` and
  `beers_floor_during_submip_root` run at seed 9, whose tree finds its first
  incumbent before it goes parallel, so the first guessed-cutoff call no
  longer races the process's own growth to 1 GB under load, and the script
  checks that order (#348).
- On the upstream ports branch, when the strong-duality root block appends
  rows, the rebuilt global domain propagates the cut pool and the conflict
  pool again, including the cuts and conflicts the pools already hold when
  the block runs after a restart, as on develop (#272).
- A cut built on a transformed row keeps its right-hand side in double-double
  from the bound substitution to its reversal, with exact products for every
  term that involves a bound: upstream's large-int-bounds.lp with presolve off
  reaches its optimum 9 at every seed on the upstream ports branch (16 or 12
  at some seeds before), and a test checks it (#265).
- When the completion or the DVS root-LP runs miss the root bound on a model
  with leader/follower twin columns, they run again from the root point with
  each follower twin's value moved onto its leader twin: on the six
  satellites instances they reach the root-bound incumbent on 29 of 30 seed
  runs (0 of 30 before) and close the root on 29 of 30 (8 of 30 before);
  models without twins keep identical trees (#241).
- Row and cut activities form each coefficient-times-bound contribution in
  double-double precision (upstream HiGHS #3184): on integer bounds near
  4.4e18 the rounded contributions made propagation prune the optimum, and
  upstream's large-int-bounds model ended Optimal at 1499 or 2903 instead of
  9; inter-fire trees unchanged, lp-lp and mip-lp B&B time 0.963 and 1.000
  (#231).
- Cuts and domain reductions stay valid (upstream HiGHS #3177, #3179, #3267,
  #3220, #3320, #3540, #3574, #3241 with #3474 and #3481, #3525): redundant
  variable bounds and per-path bound substitutions in the cut
  transformation, huge activities in cut rows and explanations, the last
  member of an equality clique, rounded integer bounds, duplicate size-two
  cliques, the cut-pool age histogram, lurking bounds on huge integer
  bounds, and rows holding a column with an infinite bound now propagate;
  wrong optima of upstream's issue-3170, issue-3171 and integer-rounding
  models are gone, mip-lp branch-and-bound time 0.94 (#225).
- Presolve and postsolve no longer produce the wrong results that upstream
  HiGHS fixed in #3234, #3260, #3268, #3276, #3285, #3290, #3332, #3411,
  #3468, #3248 and #3313: inequality strengthening in extended precision and
  with its small terms kept, valid simple-probing substitutions, kept
  integrality, rounded implied and worst-case bounds, reset implied row-dual
  bounds, and correct duals after postsolve of maximisation LPs and duplicate
  rows; upstream's regression models solve correctly, lp-lp pair-model trees
  change on two instances only (#226).
- Dual proofs, cuts and LP aggregations drop a tiny coefficient only when it
  is negligible over the column's global domain, as KKT reformulations' big
  bounds need (upstream HiGHS #3223, #3507); fixes the wrong optimum of
  upstream's issue-3478 model (#219).
- Stored conflicts propagate when a later bound change activates one of
  their literals, not only when they are added (upstream HiGHS #3571); every
  inter-fire tree changes at unchanged time, lp-lp pair-model trees are
  unchanged (#216).
- Learned conflicts stay valid (upstream HiGHS #3443, #3275, #3196, #3149,
  #3439): the conflict frontier keeps the stronger of two relaxed bounds,
  objective explanations with infinite contributions are refused, bound-chain
  walks stop at the chain's end, a reason is dropped only while the
  explanation stays valid, and an empty last conflict syncs between pools;
  two wrong optima of upstream's regression models are gone (#218).
- MIP starts, user solutions, analytic-centre fixings, feasibility jump and
  IPX follow upstream HiGHS 1.16 (#3135, #3492, #3523, #3556, #3408, #3456,
  #3522, #3269, #3310, #3182, #3185, #3319, #3427, IPX parts of #3513, and
  #3228, #3375, #3428, #3430, #3475, #3576): a feasible start of a model
  presolve calls infeasible closes the gap, the start's objective and user
  solutions are compared in the presolved model (a wrong optimum of
  upstream's issue-3510 model is gone), analytic-centre fixings need a
  centred IPX point, and feasibility jump minimises the objective; mip-lp
  branch-and-bound time 0.98 (#228).
- Presolve is more robust, as in upstream HiGHS #3224, #3261, #3270,
  #3358, #3367, #3385, #3392, #3472, #3520, #3554, #3566 and #3580: floored
  tolerances, no unrecorded column merges, no stale row data or erased
  iterators, finite sides for implied equations, and dual infeasibility
  detection in row presolve (off on models with complementarity pairs); no
  measured tree changes (#227).
- A full `ctest -jN` after a change to the library no longer fails the tests that
  start while `unit-test-build` relinks it: every test requires that build as a
  fixture (#469).
- Heuristic candidate objectives include the leader objective constant, as
  the bounds do: PADM's and the greedy completion's objectives left it out,
  so with a nonzero constant the root pass's stop at the dual bound, the
  polish's improvement test and node PADM's objective cut acted off by it
  (#711).

## beers-v0.5.3 - 2026-12-11

### Added

- A random-instance check against an exact brute force (`beers/tools/random_bilevel_check.py`): a fixed panel of 240 small instances in ctest and a 20400-instance panel in the release procedure.

### Changed

- Website: Bar staff drops the Tasters section (benchmark runs and reference machine).
- Website: Brewing history shows the `isdm-benchmark` results of every minor
  release, run on the ISDM cluster, in place of the placeholder `curated-434`
  data, and says where and how its instances were chosen; Bar staff
  acknowledges the support of the Fondation Mathématique Jacques Hadamard
  (program Gaspard Monge).
- The website build checks its exit-code and flag tables against the solver's source, and `beers --help` names the time limit's default (3600 s).
- Website: links that leave the site open in a new tab.
- Website: the Tap list shows the command-line flags first, then the presets and the full option list under its own heading.
- `RELEASING.md` adds a hard-bracket criterion to the acceptance campaign:
  over the instances one release needs 10 s or more for, the time ratio is
  at most 1.05 and no instance is twice as slow, with a five-seed panel when
  the campaign misses it.

### Fixed

- Presolve commits the upper bounds it derives on follower duals exactly.
  It used to add an outward margin, and a fixing, a singleton row, a
  doubleton substitution or a restart could carry that margin into the
  strong-duality root block, which folded the dual into a near-zero row:
  a wrong `Infeasible` or `Optimal`, or a drifted optimum (#367, #397).
- The strong-duality root block keeps the presolved model's matrix
  column-wise when it appends its rows. On a presolved model with fewer
  nonzeros than the appended rows, the matrix turned row-wise and domain
  propagation read it as column-wise: a segmentation fault, or a different
  matrix that could end in a wrong `Infeasible` (#395).
- The serial root probe pass does not start a second pass when one of its
  LPs finds an improving solution. The nested pass re-solved the probe LP
  inside the outer pass's re-solve, which then read a released solution
  vector: a segmentation fault in branch-and-bound (#381).
- Website: exit codes 7 to 9, four tap notes and the root steps of How it's brewed match the solver again; Brewing history names the releases without a benchmark run and folds older release notes.
- Presolve drops the implied row-dual bounds when it releases the last
  complementarity pair, before the dual reductions start. Bounds recorded
  before a complementarity deduction tightened a column could fix a follower
  column wrongly and end in `Infeasible` or a wrong `Optimal` (#367).
- Complementarity propagation measures a row pair against the row's current
  bound. Probing and enumeration inside presolve read the bound the pair was
  registered with, which presolve had moved, and could end in `Infeasible`
  or a wrong `Optimal` (#381).
- Simple probing on an equation reads the implied bounds of its columns before
  it removes the first one. Removing a fixed column reset the implied bounds
  derived from its rows, so a later column was substituted with its weaker
  box, or an infinite one; presolve then cut off the optimum or reported
  `Infeasible` (#381). This also affects plain MIP presolve.
- Presolve keeps complementarity rows out of the integral row scaling with
  rounded sides and of the Chvatal-Gomory strengthening. Both change which
  points leave the row slack; the pair then took a slack row as active and
  the solve ended in `Solve error` with an original pair violated (#381).

## beers-v0.5.2 - 2026-12-10

### Fixed

- A tree node whose LP ends without an optimality or infeasibility verdict,
  and that the re-solves of the node do not decide, is branched on an open
  complementarity pair instead of being closed; both children keep its bound.
  A node with every pair and integer column fixed that the re-solves do not
  decide keeps its bound with every simplex solver, so an exhausted tree
  reports `Unknown` instead of `Optimal` or `Infeasible` unless the incumbent
  is within the optimality limit of that bound.

## beers-v0.5.1 - 2026-12-09

### Changed

- `LICENSE.txt` and `AUTHORS` name the Beers authors, `THIRD_PARTY_NOTICES.md`
  carries the HiGHS licence notice and authors, `CONTRIBUTING.md` describes how to
  contribute, and the documentation names no private paths or machines.

### Removed

- The environment variables `BEERS_CUTUSE_WINDOW`, `BEERS_CUTUSE_MINFRAC`,
  `BEERS_PADM_DUAL_RESOLVE`, `BEERS_HEUR_COMPLETION_UNCAPPED` and
  `BEERS_LP_CACHE_MB` (#339): their default values are fixed in the code,
  and setting one stops the run with an error. Default behaviour is
  unchanged.
- Nineteen internal working notes under `beers/docs/internal/` that hold
  plans, briefs and investigation records without value for an outside
  reader; the references to them are repaired.

## beers-v0.5.0 - 2026-12-09

### Added

- Under `-r mip-lp`, a candidate point is offered first with every costed
  integer column outside the complementarity pairs moved to its cheaper bound
  as far as its rows allow; on the generalized-interdiction family the point
  one relaxed row lower arrives earlier (nine seed-swing instances, ten seeds:
  81 of 90 solved against 76, 0.955 of develop's time; general20-30-10-20-20-7
  1.67). New option `bilevel_candidate_one_opt` (default on, off in the
  literature preset).
- Under `-r mip-lp`, pair models with integer columns run a sub-MIP under a
  guessed cutoff halfway between the dual bound and the incumbent, scheduled
  on the solve's LP work, and restart on a point it finds; seeds whose tree
  found no incumbent below the collapse threshold no longer run for millions
  of nodes (interKP-400-100-4-4, K5050W15.KNP). New option
  `bilevel_guessed_cutoff_submip` (default on, off in the literature
  preset) (#275).

### Changed

- Complementarity RINS takes its pins from the root LP optimum before the
  root cuts instead of the cut-strengthened point, so the cuts no longer
  shrink its agreement with the incumbent; under `-r mip-lp` with root cuts on,
  eight generalized-interdiction instances at five seeds run in 0.71 of the
  time (shifted geomean; median 44 s against 93 s), 40 = 40 solved.
- `measured_negatives.md` records a gate on the root complementarity cuts
  that takes back the root loop's cuts when the loop leaves the root bound
  unmoved: 0.961 of default-on under `-r lp-lp` (121 instances, 5 seeds) and
  1.018 under `-r mip-lp` (96 instances, 3 seeds), with neos-950242_0_100,
  interdiction40-2 and BCPIns_10_9_1.txt_trad.txt_K10 losing what the
  unmoved cuts give them in the tree; it does not ship. The option row of
  `bilevel_compl_root_cuts` cites the 434 census of the cuts on against off.
- `bilevel_strategy_value_cuts` is off by default (the literature preset keeps
  it off): on the 72 instances of network-interdiction/inter-fire (`tree-*`,
  `rndgraph-*`), the family the cuts fire on, the exact strong-duality
  formulation reaches about the same root bound without them; 144 of 144 runs
  solve either way with equal objectives, off/on 0.885 (`tree-*`) and 0.877
  (`rndgraph-*`) in shifted geometric mean (`-r lp-lp` and `-r mip-lp`,
  `-j 1`).
- Under `-r mip-lp`, a guessed-cutoff sub-MIP that ends Infeasible moves the
  next guess above its own, so a refuted guess is not repeated while the
  incumbent and the dual bound stay put; interKP-400-100-4-4 seeds whose
  first guess lies below the optimum solve instead of running into the time
  limit (#296).
- `measured_negatives.md` records two restart rules for the point the
  candidate one-opt improves at node 0 on general20-30-10-20-20-7 (the
  trigger's reference taken before the move, a restart at the end of the
  first root): the cutoff decides nothing new there, the tree size follows
  when a dive finds a point below 300 000, and on 13 trigger instances the
  rules measure 0.985 and 1.062; neither ships.
- Under `-r mip-lp`, once a rebuild has come back unchanged, the incumbent
  restart and the guessed-cutoff restart of a pair model with integer
  columns go ahead only when the better incumbent's cutoff decides
  something (a tenth of the open pairs resolved, counted with one probe
  pass) or the global domain has moved past the model's bounds; otherwise
  the tree keeps the pass's column fixings, and a pass that proves the
  incumbent optimal ends the solve (interdiction45-3 solves 10 of 10 seeds
  instead of 5) (#282).

### Fixed

- The documentation counts the options and `BEERS_*` environment variables
  the code reads, documents `BEERS_PADM_NODE_TRACE` and the test programs'
  `BEERS_TEST_LP_*` variables, and lists every setting of the literature
  preset, including the built-in HiGHS simplex
  (`bilevel_simplex_solver=highs`), on the website as well.
- A start solution given through `read_solution_file` no longer crashes a
  bilevel solve: a complete point that satisfies the bounds, rows and
  integrality is the MIP start, judged on the pairs as well; any other point
  is reported as not used instead of being completed by fixing its discrete
  columns and solving the rest as an LP, which with pairs it is not (#273).
- The complementarity cuts and the strong-duality root rows (aggregated row,
  corners, single-facet projection, McCormick facet sides) sum their
  right-hand sides in double-double with exact bound products and round them
  once, on the side that keeps the row valid; the aggregated row's side also
  pays for the rounding of its coefficients, intersection cuts are scaled by a
  power of two, and the strong-duality link boxes, live and stored, are
  rounded outward. The coefficients of the intersection, bound-product,
  corner and projection rows and of the McCormick facets are rounded to
  nearest (#264).
- The coefficients of the complementarity and strong-duality cuts, of the
  strong-duality template and of coefficient tightening are rounded so the
  row stays valid: each rounding residual is paid on the side over the
  column box, or the coefficient is rounded toward the weaker row, and a row
  whose residual no bound can pay is not built; merged strong-duality links
  require exact proportionality instead of a 1e-9 relative window, and the
  closed-form dual bound is rounded up (#316).
- The strong-duality template keeps a link whose form presolve composes into
  coefficients that are not doubles: the link forms are carried in
  double-double, and each facet, corner and fold rounds its coefficients once
  and pays the residuals over the column box (#316).
- Under `-r mip-lp` at `-j >= 2`, the guessed-cutoff sub-MIP runs on worker 0 only, so no
  pause parks the other workers while a call runs, and a call ends when the tree stops (#278).
- At `-j >= 2` the tree workers test the free-memory floor (`mip_min_free_memory`) after
  each plunge and while idle, so a guessed-cutoff sub-MIP call on worker 0 no longer
  holds the memory-limit stop until it returns (#288).
- At `-j >= 2` a guessed-cutoff sub-MIP call whose presolve or complementarity root probe is
  running when the tree stops (free-memory floor, limits) ends there, within 0.3 s of the floor
  trip on mod010 (#325).
- Presolve of a restart skips the gcd substitution on an integer equation
  with a single column, a complementarity row the singleton-row rule keeps,
  instead of dividing by zero (2AP05-23 under mip-lp at seed 10) (#279).
- At two or more threads a model with integer columns and pairs restarts
  after a large improvement of its incumbent, as it does at one thread:
  checked in the asynchronous tree's pre-phase and at its pauses.  A run
  whose earlier rebuilds came back unchanged no longer stays on the weak
  model for millions of nodes (weish11.dat-50 under mip-lp at four threads)
  (#192).

- When the strong-duality root block appends rows, the rebuilt global
  domain propagates the cut pool and the conflict pool again, including the
  cuts and conflicts the pools already hold when the block runs after a
  restart; it ran without either for the rest of the solve before (#266).
- A cut that complements a column with a bound near 1e10 keeps its right-hand
  side in double-double through the bound substitution and its reversal, so
  rounding no longer makes it cut off feasible points (large-int-bounds.lp
  with presolve off ended at 16 instead of 9) (#233).

- The tests that require the parallel tree to fan out run on instances whose
  trees always reach a second worker at two and four threads, also on a
  loaded machine (#258).
- The four-thread incumbent check test on interdiction45-3 holds the three
  other scheduler threads, so worker 0 processes every node of the
  four-worker asynchronous tree, and the check at a pause no longer depends
  on thread timing; the run is no longer repeated (#299).
- `unit_tests_all` and the LP conformance suite, and the two cut validity
  tests, each run in their own working directory, so `ctest -j` cannot let
  one delete or overwrite the other's files (#321).
- The four-thread incumbent restart test on interKP-400-100-5-5 holds the
  three other scheduler threads like the incumbent check test, so the trigger
  fires at a pause of the four-worker asynchronous tree in every run, without
  depending on thread timing; it runs once (#277, #299).
- The tests of the candidate one-opt (with its off and literature
  controls), the incumbent check, the incumbent trigger, the refuted
  guessed cutoff and the singleton complementarity equation guard (#279)
  run on a constructed model or hand the tree a known point, and show
  their mechanism at 38 to 40 of seeds 0 to 39, where the seed-pinned
  benchmark runs showed it at 1 to 19 (#317).
- The incumbent check and incumbent trigger tests run with the root and
  stock heuristics off, the root route's rebuild after a restart is tested
  on two points handed to the tree, and the refuted guessed-cutoff test and
  its controls run on weish13.dat-50 up to the second call or a count of LP
  iterations; each shows its mechanism at all of seeds 0 to 39 (#317).

## beers-v0.4.0 - 2026-12-04

### Changed

- The strong-duality root block solves its first LP with the corner rows and
  runs the extended formulation only when the aggregated row can add to that
  bound; a single surviving facet per link gives its projection row in closed
  form, and no duplicate aggregated row is added.
- The root LP is re-solved warm across the aggregated strong-duality row,
  from the basis of the block's first LP, instead of solved cold.
- At two or more threads the root LP race also covers the strong-duality
  block's first LP and a root started from its basis when the aggregated
  row was appended after it. Runs with `mip_lp_solver=ipm` and models
  without pairs enter neither race.
- At two or more threads the strong-duality block's extended formulation is
  raced too, after the first LP and before the root; a winning lane's basis
  is re-solved on the formulation's own LP, so the aggregated row can differ
  between runs at two or more threads.
- The solver flow page and the website describe when and how the strategy-value
  cuts are separated, the strong-duality rows in the order the root solves
  them, and the three root LP races.

## beers-v0.3.1 - 2026-12-02

### Changed

- The website's Brewing history shows SGM(10) over all instances, solved
  instances and wrong answers per release, compares any two releases, offers
  every run as JSON and CSV, and checks runs against `website/data/optima.csv`.

### Fixed

- Presolve's dependent-equations search limits its factorization by a
  count of the matrix entries it visits (3.2e9, a few seconds) instead of
  1 % of the time limit in wall-clock seconds (at least 1 s, at most
  1000 s), so the reduced problem no longer depends on machine load or on
  the time limit. This applies to plain HiGHS too: a search that needs more
  than that work, which was allowed up to 1000 s without a time limit and
  36 s at a time limit of 3600 s, now stops and removes no row. When the
  time limit falls inside the search, presolve now stops there instead of
  continuing to its next time check (#229).

## beers-v0.3.0 - 2026-12-02

### Added

- Issue forms, contact addresses on the website and in the README, and a
  `CITATION.cff` that cites Beers.
- The website's Bar staff page names Henri Lefebvre for the benchmark runs.

### Changed

- CI builds a pull request only once it is ready for review and targets
  `develop` or `main`, skips website-only changes, and keeps its compiler
  cache when a test fails.

### Fixed

- Beers LP no longer calls a feasible, badly scaled LP infeasible: before
  its tolerance claim, the recovery chain restarts once from the basis that
  pivots in an entry small only in the scaled LP, with per-column pivot
  tolerances in the factor, and replaces the claim only with a point
  proven feasible at tolP in exact arithmetic; the LP routes report counts
  the restarts (#223).
- The asynchronous restart test repeats its run until a restarted tree has
  fanned out, instead of failing when a restart removes every pair (#234).
- The LP agreement tests against pristine HiGHS 1.15.1 run the built-in
  simplex again; since `beers-lp` became the default simplex solver they had
  compared the Beers LP engine with 1.15.1 and failed.

### Removed

- Superseded switches and code paths (#211, #214): the route controls
  `bilevel_node_lp_cleanup_lane`, `_face_lane`, `_root_resolves`,
  `_mip_trees`, `_dives`, `_heuristic_lps`, `_strategy_cut_lps`,
  `_follower_check`, `_user_duals` and `_repair_lps` (their routes are
  unconditional under `beers-lp`), the HiGHS options
  `presolve_rule_off_allow_all` and `mip_complementarity_branching_rule`
  (the integer selector of the four built-in branching policies; use
  `mip_complementarity_branching_policy` or `-b`, and setting the old name
  stops the run with an error naming them), and the environment variable
  `BEERS_HEUR_ROUND_BUDGETED`, which now stops the run with an error, as
  does `BEERS_HEUR_POOL_FRAC` <= 0. Default behaviour is unchanged.
- `mip_search_simulate_concurrency` no longer takes pair models off the
  asynchronous tree at `-j >= 2`; it keeps its upstream meaning for models
  without pairs. The barrier loop's pair-model ramp deferral, worker cap and
  15-node plunges went with that route (#211, #214).

## beers-v0.2.1 - 2026-12-01

### Changed

- Models with lazy capacity cuts no longer run the existence-based HiGHS
  presolve reductions (except lock-based fixing of untransformed primal
  columns) and symmetry handling; `sd_capacity_bound.md` proves the
  composition for every reduction that still runs at default settings,
  restarts included, under stated assumptions (#187).

## beers-v0.2.0 - 2026-11-30

### Changed

- Pair models with integer columns (`-r mip-lp`): a large incumbent
  improvement restarts the solve while under 0.1 of the tree is pruned (a
  cap chosen on the measuring panel), so the restarted root's
  complementarity probe runs under the new cutoff
  (`bilevel_mixed_pair_restarts`, #186).

## beers-v0.1.1 - 2026-11-30

### Changed

- The release procedure reads the website's hand-written pages against
  the release; the website and `solver_flow.md` now describe Beers LP, the
  `--simplex` flag and its options, and the restarts of the parallel tree
  (#199). No solver source changes.

## beers-v0.1.0 - 2026-11-30

### Added

- Beers LP, the project's own simplex engine, answers the simplex solves of
  the solver object behind a simplex interface (#135).
- Restarts in the asynchronous parallel tree search (#126).
- Node-relaxation interface for the tree search, selected with
  `bilevel_node_relaxation` (#65).
- Every feature switch is a `bilevel_*` solver option; retired environment
  variables stop the run with an error that names the replacement (#63).
- Project website (#97).
- Release procedure in `RELEASING.md`, this changelog, and the website's
  release notes read from it (#167).
- Unit test of the complementarity probe's cap-out miss run on a hand-built
  model, independent of any instance's presolve or tree (#168).
- The version tooling accepts release-candidate tags `beers-vX.Y.Z-rcN`:
  `beers --version` reports `X.Y.Z-rcN`, and CI's version check compares
  `X.Y.Z` with `beers/VERSION` (#174).

### Changed

- The solver is named Beers: files under `beers/`, binary `beers`,
  environment prefix `BEERS_` (#64).
- `UPSTREAM_DIFF.md` names every file the fork adds outside `beers/`
  (#179).
- Solver knobs pruned: dead and duplicate ones deleted, tuning levers folded
  into constants (#62).
- The in-tree LP runs untuned; the LP plugin and the CPLEX backend are
  gone (#60).
- Queued node stacks share one path tree, which cuts memory on deep trees
  (#56).
- Branching and search policy changes, lower propagation and node
  bookkeeping overhead, retired experiment routes removed (#54, #57).
- The literature preset uses node branching (#68) and switches presolve
  complementarity probing off (#84).
- Shorter default output: the preset expansion, implementation budgets and
  synthetic ticks are shown only with `-V` (#70).
- The `mip-lp` relaxation is internal and needs `BEERS_ALLOW_MIP_LP=1`
  (#108).
- The objective clique partition is built faster, with the same result
  (#117, #123).
- `sd_capacity_bound.md` proves that the follower dual bounds the exact
  strong-duality row combines (reachability, closed form, capacity cut,
  C1.d pins) hold at one optimal dual together; the capacity cut after
  presolve dual reductions, symmetry handling and restarts stays an
  unproven sketch. No change in behaviour (#184).

### Fixed

- At `-j >= 2` the log and the solving report state the number of workers the
  asynchronous tree runs (one per thread); they stated one more, the cap of
  the barrier loop (#195).
- At `-j >= 2` every asynchronous tree worker starts under CPU load: the
  scheduler could leave a worker task queued for the whole tree, which then
  ran on one worker; the test `beers_parallel_tree_rule` again requires the
  second worker's nodes in a single two-thread run (#189).
- At `-j >= 2` the asynchronous tree's worker queues count in the solving
  report's `Open nodes` line and in the tree memory limit
  (`mip_max_tree_memory`), which stops such a run as at one thread (#190).
- At `-j >= 2` the nodes a worker hands to its public queue keep the
  prefixes they share instead of a private copy of the whole stack each;
  the asynchronous tree's open-node memory is back to the one-thread
  figure per node (#191).
- Strategy-value cuts no longer remove bilevel-feasible points when the
  gate budget row holds a column that can take budget from the gates: the
  gated-network detector accepts such an idle column only with lower bound 0,
  a follower weight <= 0 and no other follower row (#181).
- Time limit honoured by the SD extended-formulation LP (#79), the objective
  clique partition (#85), symmetry detection (#133), presolve's
  `singletonCol` and `enumerateSolutions` (#139) and `finaliseProbing`
  (#159).
- A node or solution limit is reported as a limit, with bounds (#138).
- SD root rows survive a restart, and postsolve after a restart no longer
  overflows (#72, #75).
- Thread requests are honoured while tick budgets are kept (#73).
- Parallel tree search: the node-heuristic hook runs (#109), the data races
  reported by ThreadSanitizer are fixed (#140), root-probe workers stay out
  of the clique table (#141), each node evaluation uses one upper limit
  (#162), and the loop ends when a worker task was never started instead of
  polling until the time limit (#152).
- Reduced-cost fixing is skipped when the node LP is above the upper limit
  (#134).
- The automatic branching point chooses the face point only with an
  incumbent (#78); the root overlay runs from a root LP of 4 effort seconds
  (#83).
- The mip-lp heuristics are gated on integer leader columns (#115).
- Presolve compares a queued equation re-key with the row's size (#101).
- `writeSolution` with ranging sets up its profiling (#103).
- `HighsHashTree::find_common` fix backported from HiGHS 1.16 (#161).
- Presolve rounds the bounds of integer columns before any reduction reads
  them, and the leader bound tightening rounds the integer bounds it writes;
  three instances were wrongly declared infeasible under `mip-lp` (#166).
- `--help` no longer lists the unreachable exit code 5 (#122).
- An "infeasible or unbounded" verdict is decided on the relaxation before
  the report instead of being reported as Infeasible; new statuses
  "Objective target reached" (exit 9), "Unbounded relaxation" (exit 10)
  and, for a model that solves as a plain LP, "Unbounded" (exit 11)
  (#163).
- Root probe: a forced side the LP refutes within one pivot ends the
  cap-out run and pause instead of counting as a no-op force (#171).
- The cap-out unit test sets the MIP's upper limit to its cutoff, so it no
  longer aborts on a Debug build's assertion (#177).
- The cap-out unit test removes a census file left by an earlier run, so it
  passes on a second run in the same build tree (#178).

### Removed

- The inherited Bazel and Meson builds (#69).
