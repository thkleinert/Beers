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

- Under `-r mip-lp`, feasibility jump, randomized rounding and RENS run at the
  root and propose leaders that the follower's response completes
  (`bilevel_relaxation_heuristics`, on by default, off in the `literature`
  preset) (#766).
- Follower presolve: a follower block with one optimal dual vector for every
  leader decision loses its complementarity pairs (`bilevel_ll_block_basis`, off
  in the `literature` preset) (#764).

### Changed

- `parallel_tree_search.md` and the website page "How it's brewed" show the
  speedup at two and four threads and say that runs repeat only at one
  thread (#767).
- At `-j >= 2` the root waits less for the extra PADM runs beside its
  heuristic chain: once the chain has finished, each goes on only while its
  own effort is below 1.1 times the chain's, and the best point it has
  completed by then is offered as a candidate (#768).

## beers-v1.1.0 - 2026-12-30

### Added

- The log warns once when coefficients of the instance magnify the feasibility
  tolerance to a whole unit of some column, such as a big-M of 1e6 next to a
  coefficient of 1, when a follower objective coefficient is as small as the
  tolerance, or when a coefficient of 1e-9 or less that matters is ignored.
  The warning names the row and the columns and says what to change. It
  replaces the lines "model is scaled poorly!", one per column with a bound
  above 1e6. Factors of 1000 or less are never reported (#753, #761).
- CI builds and runs the test suite with assertions live (job
  `build-test-assert-linux`, a Debug build at `-O2`); a start point whose row
  values disagree with its columns no longer fails an assertion (#736).
- Builds with assertions compare the incremental row activities and the
  objective's lower bound with a recomputation on a sample of the updates,
  so CI checks them; the define `BEERS_CHEAP_ASSERTS` is gone (#754).

### Changed

- The README, the module map and the website match the solver on exit code 4,
  the warning about coefficients and the modules (#760).
- Follower presolve: duality fixing (`bilevel_ll_duality_fixing`) fixes
  variables that depend on each other in one search, and takes a variable's
  value from a follower row as well as from its bound. Every check is exact.
  It fixes more variables on 29 of the 434 curated instances and solves
  neos-3754480-nidda_50_50 (infeasible), neos-957323_0_100,
  neos-631710_0_100 and neos-631710_50_50 under both relaxations, which
  end at the time limit without it. The `literature` preset switches the
  rule off, the single-variable form included (#748).
- MIP presolve negates rows `-x - y >= -1` on binaries before probing, on
  models whose complementarity pairs are all gone, so that clique merging can
  delete them. One instance of the 434 has such rows: sorrell3_50_50 under
  `-r mip-lp` is solved in 106 to 318 s depending on seed and machine;
  without the change seeds 0-3 end at the 300 s limit (#742).
- The upstream ports ledger decides its open presolve and search rows: the
  zero-cost singleton rule, dual fixing in probing, Fourier-Motzkin
  elimination, variable-bound aggregation over cliques, the single-equation
  re-check, the dive cap, the dominated-column restriction and ranged
  dual-implied free rows are skipped, each with its measured reason. The
  unreachable slack removal in presolve and its postsolve record are
  deleted; solver behaviour is unchanged (#743).
- Website: every page links to the others in its footer, so the site can be
  navigated without JavaScript; the menu's links follow its button in the
  tab order; links into a page land below the sticky bar. On the tap list
  each switch has its own link, the list is grouped, and the search and the
  group filter stay in reach and are kept in the address. On phones the
  charts keep a readable text size and wide tables show that they scroll.
  The home page's quick start solves a vendored sample instance and shows
  what the run prints; How it's brewed gives each step one sentence with the
  detail behind it; Brewing history shows wrong answers only when a release
  has one (#741).
- BASICLU's and IPX's depth-first searches and IPX's augmenting path are
  HiGHS 1.16.1's versions, written from the literature, so the tree holds no
  code derived from CSparse (LGPL); IPX's results are unchanged (#733).
- The README names HiGHS once, as the base of the hard fork; the HiGHS
  details stay in `NOTICE` and `third_party/highs/VENDORED.md` (#727).
- `bilevel_root_dual_bounds` runs a second pass after the root cut loop,
  once per solve, over the root LP with the cut rows and the cutoff, when
  the root LP's objective has risen since the pass before the cut loop.
  Each pass's work allowance is three times its unit, the first root LP's
  work before the cut loop and the root LP's work since then after it,
  and in both passes the unit is at most 5 effort seconds. On
  interKP under `-r mip-lp` (seeds 0-3) the family takes 0.84x the time
  and solves 116 of 148 runs against 112; under `-r lp-lp` no family moves
  by more than 0.5 % (#720).
- MIP presolve is faster on rows with many binary and continuous columns:
  clique extraction skips the compensated division of its variable-bound
  test where a product with a safety margin shows that the test fails, and
  the dual-fixing substitution returns at once on a row without an integer
  column. Every decision and every tree is unchanged; under `-r mip-lp`
  n3seq24_50_50 takes 0.63x the time, n3div36_0_100 0.61x and the
  presolve of bab2_0_100 0.68x (#737).

### Fixed

- Presolve no longer takes a rounding error for a positive multiplier of a
  follower row with a small coefficient. The row was then fixed as active: with
  `5e-8 y <= x`, x binary, and a follower cost of 300 on y, the solve ended at 0
  in place of -151 (#758).
- An infeasible instance whose leader rows contradict the boxes of the leader
  variables was reported optimal: bound tightening on the leader rows could
  move a box out of the original one (#757).
- The reported point is checked against the instance as loaded, not only
  against the model built behind presolve.  A point that violates a bound, a
  row or the integrality of the instance ends the solve with "Numerical
  trouble" and a reason, without a primal or dual bound.  A point that violates
  a complementarity ends the same way; its status was "Solve error", with the
  bounds of the refuted point (#757).
- An instance with a ranged leader row is refused, like one with a ranged
  follower row.  The row lost its lower side with a warning, and the answer was
  that of another problem (#757).
- Presolve keeps small costs and coefficients that are no rounding error: a
  column is no longer fixed as weakly dominated where its reduced cost,
  though within the dual tolerance, matters on the column's range; a
  substitution that would drop a cost is skipped where the cost matters on
  that range; rows and columns whose coefficients differ slightly count as
  parallel or dominated unless the difference exceeds the tolerance on the
  finite ranges of the columns, so harmless near-copies are still merged.
  Each could end in a wrong optimum or a wrong `Infeasible` (#755).
- Presolve removes an equation as redundant, and takes the bound of a singleton
  column as implied for the sign of a row dual, only if what is missing within
  the feasibility tolerance is negligible.  Otherwise a follower row could go
  while its multiplier stayed, and a feasible model could be reported
  Infeasible (#756).
- Five presolve rules take a row for tight, or a column for fixed at a bound,
  only if what is missing does not matter for the columns of the row, their
  other rows and the objective: forcing rows, dual fixing on a single
  equation, singleton column stuffing, and the tightening of row pairs and
  column pairs with a residual of zero.  A difference within the feasibility
  tolerance cut off the optimum of models with ordinary data, such as a row
  with coefficients of 0.002 beside a big-M row with M = 10000 (#752).
- A leaf whose point violates the original model no longer closes its node when
  the model has no complementarity pair left, and at the root such a point no
  longer settles the solve at the objective of its repair.  The search branches
  on; a node it cannot settle keeps its bound, and the solve ends `Unknown`
  instead of `Optimal` or `Infeasible` unless the incumbent reaches that bound.
  The report then names the cause and, if presolve was on, suggests `-p off`.
  A heuristic or user point feasible for the original model is no longer lost
  when presolve has fixed a column it uses (#749).
- Five tolerance defects that could cut off the optimum on rows with large or
  nearly cancelling coefficients: presolve fixes a parallel or a dominated
  column only if the rows imply the other column's bound up to the tolerance
  times its coefficient; it skips a substitution that would drop a small
  coefficient as cancelled; propagation no longer moves a bound of a
  continuous column inward to the opposite bound; and the final scaling
  leaves a stationarity row alone where an entry would fall to 1e-7 or below
  (#750).
- The dual of a follower row with large coefficients is no longer taken for
  zero because it is small: it counts as zero when its product with the row's
  largest follower coefficient is within the tolerance. The pair of such a dual
  was dropped, and the solve ended Infeasible or at a value better than the
  optimum. Where the LP cannot tell the dual from zero, the run ends Unknown. A
  point with such a violated pair, or with a negative dual of that size, is no
  longer accepted (#751).
- When presolve deletes a column through an equation of two columns, the other
  column, if it is continuous, takes over a tighter bound also where it is
  tighter by less than the tolerance. With a large coefficient the deleted
  column could otherwise pass its own bound by far, and a solve could end
  Infeasible (#759).
- When a presolve, the first one or that of a restart, reduces the model to
  nothing, its objective settles the solve, as the dual bound, only if the
  original model accepts a solution within the gap tolerances of it and none
  better. Otherwise the model is solved again without presolve. Before, a
  rejected point still set the primal and dual bound, and a repaired one kept
  the objective of the point it replaced (#747).
- The scaling of the final model, which also runs with presolve off, leaves a
  row or column unscaled where the scale would put an entry at or below
  `small_matrix_value`. Such entries were dropped, so models with follower
  coefficients spanning about nine orders of magnitude in one row could be
  reported Infeasible although they are feasible, or Optimal at a wrong value
  (#746).
- Website: the page behind the open menu no longer scrolls. On the tap list,
  fonts that load late no longer pull a reader who has scrolled back to the
  linked switch, the highlight of a switch follows the address, a malformed
  link no longer stops the filter, and on phones the active group is scrolled
  into view (#744).
- Conflict analysis keeps the activities of an explanation in double-double
  precision and rounds each relaxed bound towards the original bound, so a
  stored conflict no longer cuts off feasible points when coefficient times
  bound is too large for the rounding to double to stay within the
  feasibility tolerance (#739).
- Safety nets and robustness fixes of HiGHS are ported: the RENS and RINS
  depth-first search stops after 1000 nodes; IPX ends on a stalled long step
  instead of looping, skips the crash basis's singular value estimate outside
  debug output and returns on a repair error; BASICLU's cancellation mask and
  flop counters no longer overflow; a repair LP whose solve fails is solved
  again without presolve; a postsolved basis with the wrong number of basic
  variables is an error; dual fixing no longer fixes a zero-cost column at an
  infinite bound; and the debug solution's prune check accepts a cutoff it
  does not beat (#735).
- Six presolve and arithmetic fixes of HiGHS after 1.16 and part of a
  seventh are ported: a substitution with scale 0 no longer stores zero
  coefficients, scaling by a factor that is not a power of two rebuilds the
  activity bounds, a relaxed column bound resets the implied bounds derived
  with it, probing applies clique-table substitutions before it removes fixed
  columns, `HighsCDouble` division renormalises its operands, the
  doubleton-equation loop no longer skips a row that shrank, and a row scaled
  by a negative factor gets negated row-dual bounds (#732).
- At `-j >= 2` a tree worker measures the gain of a point against the best
  incumbent any worker found, not its own, so a gain within the feasibility
  tolerances no longer lowers the shared cutoff; the sync accepts the
  workers' points in the order they were found; a point that only the
  candidate one-opt improves reaches the repair LP; and a leaf that is solved
  again at a tight tolerance no longer stops the other workers (#722).
- The root LP is re-solved, and the root cut loop goes on, when the global
  domain changed only row bounds, as a batch of row pins does; such a batch
  no longer waits for the next solve (#723).
- The completion heuristic treats a wall time left of 1e9 s or more as no
  deadline, like an infinite one: a library caller's time limit such as
  1e12 s no longer overflows the deadline's nanosecond count (#730).
- A root completion called after the wall deadline shows in the
  Heuristics table as a skip, not as a run that found nothing (#730).
- A backtracked trial change no longer leaves the rows it pinned pending
  for the LP: a lambda probe trial, a strong-branching trial that its own
  propagation proves infeasible, the analysis of a strong-branching trial
  point, the sibling child a backtrack prunes or queues, the probing of a
  binary column and the enumeration of a presolve row restore both changed
  lists. A node is evaluated again, or its separation re-solves, when only
  row bounds changed, as at the root; the node's re-evaluation follows the
  growth of the domain's change stack. Global row pins found in the tree
  reach the local domains without waiting for a column change. On
  curated-espresso the trees change on 18 of 75 solved instances under
  `-r mip-lp` and 3 of 134 under `-r lp-lp`, because the rows the lambda
  probe's trials left pending are no longer written to the LP; no status or
  objective changes (#731).
- Complementarity RINS charges its budget only for points it takes to the
  original space, not for the rounded LP points that the pair check refuses
  at once; under `mip-lp` such points could use up its budget after a few
  nodes and the ledger's no-point account with it (#726).
- At `-j >= 2` the root PADM lanes draw a heuristic budget of their own, so
  the heuristics after them (complementarity RINS, RENS, RINS, node PADM) are
  no longer refused because of the lanes' effort; the heuristics report shows
  the lanes' ledger on its own line (#724).
- Six domain, presolve, search and cut fixes of HiGHS after 1.15 are
  ported: row sides are compared with activities in double-double, so a row
  at a side of 1e10 or more is no longer called redundant when its activity
  passes the side by more than the tolerance; presolve fixes a column only
  when its bounds meet, so it no longer declares a feasible model
  infeasible by moving rows within the tolerance; a long chain of
  implications of fixed binaries no longer overflows the stack; the root
  enters the node queue with a finite estimate when its LP is not optimal;
  the transformed LP of a cut reads an integral column's bounds after its
  variable-bound clean-up, so a cut no longer gets a NaN right-hand side;
  and with symmetry handling a redundant branching change keeps its mark.
  The activity updates test infeasibility and queue rows against the
  node-local row bounds, so a follower row pinned by row-active branching
  is found infeasible, and propagated again, when its activity moves;
  this changes trees on models with pairs (#734).

## beers-v1.0.0 - 2026-12-24

Beers is now a standalone solver, a hard fork of HiGHS 1.15.1. The major
version marks the fork and the changes to flags, options, the library name
and the C++ interface since `beers-v0.5.3`; "Breaking changes" lists what to
adapt.

### Breaking changes

- Beers is a hard fork of HiGHS 1.15.1: upstream releases are no longer
  merged, single upstream changes are ported one by one. What is left of
  HiGHS lives in `third_party/highs/`; `VENDORED.md` there lists every
  patched file and `PORTS.md` every port (#210).
- The git history was rewritten on 2026-12-16 to drop the HiGHS commits:
  every commit id changed and an existing clone must be cloned again. File
  contents and release tags are the same; the old history stays on
  `history/develop` and the tags `history/beers-v*` (#543).
- Removed flags, now usage errors: `--highs-option` (use `-o`), `-Q` /
  `--padm-penalty`, and the values `first` and `stationary` of `-P`; any `-P`
  value other than `off` and `improve` is refused (#210, #630).
- Seven options carry the prefix `bilevel_` instead of `mip_`; the old names
  are unknown options (#210, #688):
  `bilevel_complementarity_branching_policy`,
  `bilevel_complementarity_branching_point`,
  `bilevel_complementarity_cut_limit`,
  `bilevel_complementarity_cut_frequency`,
  `bilevel_best_bound_node_interval`, `bilevel_max_tree_memory` and
  `bilevel_min_free_memory`.
- The option `bilevel_guessed_cutoff_submip` is removed together with the
  guessed-cutoff sub-MIP, which no longer paid off (#603).
- Options of removed HiGHS features are gone: PDLP (`pdlp_*`,
  `allow_pdlp_cleanup`), HiPO (`hipo_*`), the QP solver (`qp_*`), iCrash
  (`icrash*`), the IIS (`iis_*`, `write_iis_model_file`), ranging
  (`ranging`), multi-objective solves (`blend_multi_objectives`), the matrix
  images (`write_matrix_image`, `write_hessian_image`), basis and model files
  (`read_basis_file`, `write_basis_file`, `write_model_to_file`,
  `write_presolved_model_to_file`, `write_presolved_model_file`,
  `write_solution_to_file`), and `simplex_crash_strategy`, `mip_ipm_solver`,
  `mip_search_simulate_concurrency`, `use_original_HFactor_logic` and
  `mps_parser_type_free`; `solver` and the other solver selectors no longer
  accept `pdlp`, `hipdlp`, `hipo` and `qpasm` (#210, #624, #700).
- 59 tuning and test options of HiGHS origin are no longer settable; their
  values are fixed at the former defaults (#624):
  - tolerances and scaling: `kkt_tolerance`, `primal_residual_tolerance`,
    `dual_residual_tolerance`, `optimality_tolerance`, `cost_scale_factor`,
    `allowed_cost_scale_factor`, `start_crossover_tolerance`,
    `max_centring_steps`, `centring_ratio_tolerance`, `ipx_dualize_strategy`;
  - simplex: `simplex_dual_edge_weight_strategy`,
    `simplex_primal_edge_weight_strategy`, `simplex_min_concurrency`,
    `simplex_max_concurrency`, `simplex_permute_strategy`,
    `simplex_price_strategy`, `simplex_unscaled_solution_strategy`,
    `simplex_dualize_strategy`, `max_dual_simplex_cleanup_level`,
    `max_dual_simplex_phase1_cleanup_level`,
    `no_unnecessary_rebuild_refactor`,
    `rebuild_refactor_solution_error_tolerance`,
    `dual_steepest_edge_weight_error_tolerance`,
    `dual_steepest_edge_weight_log_error_threshold`,
    `dual_simplex_cost_perturbation_multiplier`,
    `dual_simplex_pivot_growth_tolerance`, `factor_pivot_threshold`,
    `factor_pivot_tolerance`, `less_infeasible_DSE_check`,
    `less_infeasible_DSE_choose_row`;
  - presolve: `presolve_pivot_threshold`, `presolve_reduction_limit`,
    `restart_presolve_reduction_limit`, `presolve_substitution_maxfillin`,
    `presolve_rule_test`, `presolve_remove_slacks`,
    `use_implied_bounds_from_presolve`, `keep_n_rows`;
  - branch-and-bound: `mip_max_start_nodes`, `mip_lp_age_limit`,
    `mip_pool_age_limit`, `mip_pool_soft_limit`, `mip_pscost_minreliable`,
    `mip_allow_cut_separation_at_nodes`, `mip_root_presolve_only`,
    `mip_lifting_for_probing`,
    `mip_min_cliquetable_entries_for_parallelism`,
    `mip_heuristic_run_zi_round`, `mip_heuristic_run_shifting`;
  - logging and output: `mip_report_level`, `mip_min_logging_interval`,
    `mip_improving_solution_save`, `mip_improving_solution_report_sparse`,
    `mip_improving_solution_file`, `timeless_log`, `log_githash`,
    `write_solution_style`, `glpsol_cost_row_location`,
    `highs_analysis_level`.
- The option `time_limit` limits the whole bilevel run and wins over `-t`;
  before, it had no effect. A negative `-t` or `--seed` is a usage error
  (#634).
- Environment variables are checked: a `BEERS_*` name that is not a setting,
  or a malformed or out-of-range value, stops the run with an error instead
  of a warning, and a diagnostic set to `0` or `off` is off. Removed
  settings: `BEERS_VERBOSE` (use `-V` or `bilevel_verbose`),
  `BEERS_HEUR_POOL_FRAC`, `BEERS_NODE_HEUR_START`, `BEERS_FACE_CANON_ITERS`,
  `BEERS_LP_PERTURB_MAX_ROWS` and `BEERS_USERSOL_NODE_FREQ`. Names under the
  old prefixes `HBS_` and `HIGHS_COMPL_` are ignored instead of refused
  (#472, #532, #583, #586, #587, #616, #633, #688).
- Model, solution and `.aux` files and option values with a malformed number
  (`1,5`, `1.5abc`, `0x10`, `NaN`) are refused with the line and the text;
  before, such numbers were read in part or as another value (#670).
- One reader reads every MPS file, in free or fixed column layout. Names with
  blanks, trailing text and entries for undefined rows or columns are errors
  that name the line; the `.aux` parser refuses extra fields (#700).
- Instances with a quadratic objective are refused with one message (#210).
- The `highs` executable and the Python, C#, Fortran and HiGHS C interfaces
  are gone, as are the solver features named above, the crossover, ranging
  and ill-conditioning calls of `Highs`, and the CMake options of the removed
  parts (`HIPO`, `FORTRAN`, `CSHARP`, `CUPDLP_GPU`, `FAST_BUILD` and others)
  (#210).
- The library is `libbeers` with SOVERSION 1.0 (`libhighs` before): CMake
  package `beers` with target `beers::beers`, pkg-config `beers.pc`,
  documentation under `share/doc/BEERS`. HiGHS headers still install under
  `include/highs`, Beers headers under `include/beers` (#210).
- C++: `beers::core::Options` and `beers/core/options.hpp` are removed. A
  solve takes `BeersOptions` (`Solver::Options`; `HighsOptions` before), set
  by name (#640, #652, #629, #631):

  | before | after |
  |---|---|
  | `options.time_limit(60)` | `options.setOptionValue("time_limit", 60.0)` |
  | `options.threads(4)` | `options.setOptionValue("threads", HighsInt(4))` |
  | `options.presolve(v)`, `random_seed(n)` | the options `presolve`, `random_seed` |
  | `options.branching_policy(v)` | the option `bilevel_complementarity_branching_policy` |
  | `options.memory_limit_gb(2)` | the option `bilevel_max_tree_memory`, in MB (`2048.0`) |
  | `options.check_follower_unboundedness(b)`, `follower_unboundedness_time_limit(s)` | the options `bilevel_follower_unboundedness_check`, `bilevel_follower_unboundedness_time_limit` |
  | `options.builtin_root_heuristics(b)` | the option `bilevel_root_heuristics` |
  | `options.padm_node_freq` | the option `bilevel_padm_node_frequency` |
  | `options.verbose(b)` | the option `bilevel_verbose` |
  | `options.add_highs_option(n, v)` | `options.setOptionValue(n, v)` |
  | `options.add_preset_option(n, v)` | `options.setOptionValue(n, v, OptionSource::kPreset)` |
  | `options.preset(label)` | the third argument of `Solver::print_config_banner` |
  | `options.highs_options()` | `options.settings()` |
  | the getters `time_limit()`, `threads()`, `memory_limit_gb()` | the fields `time_limit`, `threads`, `bilevel_max_tree_memory`, which hold the registered default when unset |
  | `Options::Real`, `Options::Count` | `Solver::Real`, `Solver::Count` |

  `padm_mode`, `padm_penalty`, `padm_time_limit` and `padm_max_iteration`
  have no replacement. `setOptionValue` returns a status instead of the
  object, and a refused setting, or an option field written directly, fails
  the solve.
- C++: renamed without aliases (#369, #623, #625, #628, #632, #635, #639,
  #647).
  The pair-branching and heuristic-hook types move from the global namespace
  to `beers::bnb` and lose their `Highs` prefix (`HighsComplBranchContext` is
  `beers::bnb::ComplBranchContext`); their headers lose it as well and move
  from `include/beers/mip/` to `include/beers/bnb/`.
  Classes of HiGHS origin that Beers owns drop their prefix and move from
  `include/highs/` to `include/beers/`: `HighsMipSolver` is
  `BranchAndBound`, `HighsMipSolverData` `BranchAndBoundData`,
  `HighsMipWorker` `TreeWorker`, `HighsSearch` `NodeSearch`,
  `HighsNodeQueue` `NodeQueue`, `HighsDomain` `VariableDomain`,
  `HighsDomainChange` `DomainChange`, `HighsLpRelaxation` `LpRelaxation`,
  `HighsSeparation` `CutSeparation`, `HighsDebugSol` `DebugSolution`,
  `HPresolve` `Presolver` and `HighsPostsolveStack` `PostsolveStack`. Install
  into a fresh prefix: an old one keeps the old headers.
- C++: `beers/core/solver.h` no longer includes `kkt_reformulation.h` and
  `bilevel_heuristic.h`; include them where they are used. Internal headers
  are no longer installed, and `KktReformulation` keeps only its public
  calls; user heuristics register through `Solver::add_heuristic` and
  belong to one `Solver`. A branching-point strategy passes the iteration
  limit of the face LP to `ComplBranchPointLp::faceOptimum` (#481, #490,
  #534, #616).
- C++: a program that calls the library gets no terminal footer, redraw
  thread or signal handlers; those belong to the executable. The run log
  follows the log options of the solve (`output_flag`, `log_to_console`,
  `log_file`, callbacks) unless a stream is set (#486, #614).

### Added

- `-r lp-lp|mip-lp` chooses the relaxation: `lp-lp` (default) relaxes the
  leader's integrality, `mip-lp` keeps it. Any other value is a usage error
  (#715).
- A C interface, `beers/c_api/beers_c_api.h`: a program can load `libbeers`
  at run time and pass an LP-LP problem from memory (#540).
- `bilevel_root_dual_bounds` (default on, off in the `literature` preset)
  raises the lower bounds of pair duals once per solve, from the root LP with
  the incumbent's cutoff (#708).
- The options `bilevel_verbose` (`-V`), `bilevel_padm_node_frequency`
  (default 50) and `bilevel_follower_unboundedness_time_limit` (default 1 s)
  (#631, #633, #634).
- Exact strong-duality rows under `-r mip-lp` for every model whose linking
  leader variables are declared binary, without a structural certificate
  (#332).
- `BeersOptions` keeps the history of its settings with their source
  (`settings()`, `refusedSettings()`) (#640).
- `beers::util::set_log_stream` redirects the run log of a program that uses
  the library (#533), and `Highs::setMipNodeQueryFrequency` sets how often a
  heuristic hook is called at nodes (#472).
- The solving report states the work of the solve and, with `-V`, a table of
  the heuristics with calls, effort, points and stop reasons (#492).
- `solver_options.md` and the website's Tap list show every option a run can
  set, with type, default, range and description (#638).
- The banner opens with a cheers emoji on a terminal (#518).
- Website: a link to the preprint with its citation, a sitemap, link previews
  and hand-written tasting notes per release (#544, #548, #588).

### Changed

- Primal heuristics share one budget per solve, sized from the solve's own
  work, instead of separate pools and caps; the MIP heuristics of HiGHS draw
  on it as well, and `mip_heuristic_effort=0` switches them off. User
  heuristics have a budget of their own (#532, #561, #581, #585, #603).
- No heuristic starts or continues once the incumbent is optimal within the
  gap tolerances, and the tree closes on the same test (#706).
- Under `-r mip-lp` the bilevel heuristics (completion, rounding, dual vertex
  search, PADM, user heuristics) also run on models with integer leader
  columns; the dual vertex search now runs on exact strong-duality models
  under `-r lp-lp` too (#210).
- Exact strong-duality models (network interdiction with an implied-binary
  leader) keep their complementarity pairs, so presolve, propagation,
  probing, restarts and the parallel tree work on them (#332).
- The automatic branching point decides once, on the root LP: the face point
  only on models without integer columns whose pair duals are all bounded,
  and then without complementarity cuts at the root (#413, #637).
- PADM and the greedy completion start from the plain LP optimum as their
  second root point, so they no longer depend on the vertex the root LP
  returns (#424).
- `bilevel_derived_dual_bounds=off` switches the closed-form dual bounds off
  on every model (#332).
- A plain LP or MIP solved through the library checks the environment like a
  bilevel solve (#587). `BEERS_*` settings that change the search are read
  once per solve, not once per process (#591).
- The help, banner, log and error texts name Beers and, where it is meant,
  the HiGHS simplex; `beers --version` prints the Beers version only
  (#210, #518, #687).
- `-V` diagnostics of cuts and tree depth print per solve instead of at
  process exit, and the node profile is gathered at one thread only (#485,
  #552, #555).
- `NOTICE` and `AUTHORS` credit HiGHS and the files derived from it,
  `LICENSE.txt` is the plain MIT licence, and `README.md` and `CITATION.cff`
  cite the Beers preprint, arXiv:2612.26486 (#516, #666, #668, #704).

### Performance

Time ratios compare the solver with and without the change at the time it was
made, on the instances named.

- Beers LP solves large cold root LPs much faster through a long-step ratio
  test without a pass limit and row-wise pricing: supportcase19_50_50 takes
  about 3 s instead of 130 s (#703).
- PADM skips the alternation that only confirms a partial minimum: 0.94 of
  the time under `-r mip-lp`, 0.77 on bmilplib (#448, #460, #462).
- Pair models keep free sides of their duals in the LP until the first
  restart, with more PADM and dual-vertex runs at the root: knapsack
  interdiction 0.91 under `-r lp-lp`, clique interdiction 0.92 under
  `-r mip-lp`, generalized interdiction 1.03 (#247).
- Presolve derives the bounds on interdiction models that the tree used to
  derive: knapsack interdiction 0.95, but generalized interdiction 1.09 with
  six fewer of its seed runs solved (#274).
- Models without complementarity pairs, also after a restart, plunge
  depth-first, and strong branching gets a smaller budget: on inter-fire
  about 9 % and 10 % less branch-and-bound time (#206, #215, #235).
- Presolve finds the pairs of an empty column through an index:
  neos-873061_0_100 takes 1.7 s instead of 4.6 s (#326).
- The dual vertex search gives up earlier when its walk from the root LP
  point finds nothing new (#716).

### Fixed

- Wrong answers and invalid reductions that HiGHS fixed up to 1.16 are fixed
  here too: cuts, conflicts, dual proofs, propagation on huge bounds, simple
  probing, implied bounds, inequality strengthening, dual postsolve and MIP
  starts. Several wrong optima of upstream's regression models are gone;
  `third_party/highs/PORTS.md` lists the upstream changes (#216, #218, #219,
  #220, #225, #226, #227, #228, #231).
- Inequality strengthening returns only valid rows and always ends (#430,
  #438, #446).
- A MIP start that presolve maps to another point is reported with one
  consistent solution and objective, and a conflict proof with an unbounded
  term is dropped (#705).
- On models with complementarity pairs, an incumbent is no longer replaced by
  a point that is better only by the feasibility tolerance. A first incumbent
  is taken as before (#718).
- LP answers and incumbents with a NaN or infinite value are refused instead
  of used (#667).
- Heuristic objectives include the leader's objective constant (#711).
- A strong-duality root row with a coefficient below `small_matrix_value` no
  longer crashes the next restart, and the redundant-pair release is off on
  models with capacity cuts, where it is not proven (#104, #417).
- Time, memory and interrupt limits hold in the root completion after the
  root LP, presolve's strengthening and clique extraction, the second root LP,
  the analytic centre, PADM's MIP blocks and the λ-cleanup LPs (#428, #430,
  #442, #695, #713).
- Beers LP no longer alternates between a basis repair and dual phase 1 on
  singular bases (core2536-691_0_100) (#361, #440).
- At `-j >= 2` points of fallback and recovery LPs reach the incumbent
  through their worker, and verbose output of the PADM lanes no longer
  corrupts memory (#434, #445).
- Reduced-cost fixing stops when the incumbent has closed the root (#459).
- When the completion or the dual vertex search misses the root bound on a
  model with leader/follower twin columns, it runs again from the twin point:
  29 of 30 seed runs on the satellites instances reach it, none before
  (#241).
- A user solution of the wrong length is declined with a message (#210).
- `output_flag=false` silences all diagnostics on `std::cout` (#445).
- Files and option values are read and written with a decimal point under
  every locale; under a comma-decimal locale 1.5 was read as 1 (#653, #658).
- Component installs and packages are complete and carry every licence;
  the installed package compiles against the C++ interface (#441, #660,
  #662).
- The library builds on macOS again (#546).
- `beers --help` lists every branching rule `-b` accepts (#515).

### Internal

- The code is reorganized without a change in behaviour: `beers/bnb`,
  `beers/presolve`, `beers/lp_data`, `beers/lp` and `beers/lp_iface` hold one
  concern per file, the state of the search, the heuristics and the LP engine
  sits in owned types, and unused HiGHS code is removed (#210, #463).
- The LP replay tools name their arms for what they run, `solver-object` in
  place of `native`; output keys and columns follow (#701).
- Tests: checks of the layering, licence banners and the vendored files, unit
  tests of the heuristics, probing, restarts and the LP engine against known
  optima and certificates, and a suite that holds under machine load (#468,
  #494, #506, #508, #535, #669, #696, #697).
- The documentation describes the solver as it is, without history;
  `measured_negatives.md` holds the evidence of what was tried and dropped.
- CI: documentation-only pull requests pass without a build, pull requests
  skip the slow tests, and one opened against `main` moves to `develop`
  (#523, #545, #547).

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
- The `mip-lp` relaxation is internal (#108).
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
