# Beers solver options and environment hooks

Maintained reference for every CLI option and environment variable of
`beers` and its library, `libbeers`.  **Keep this list updated**: any
new flag, env var, or bitmask bit lands here in the same commit that
introduces it.

## What the code reads

**Solver options.** 54 feature controls named `bilevel_*`, registered in
`beers/lp_data/FeatureControlTable.cpp` and listed in
[Feature controls](#feature-controls): 50 `bool`, 2 `mask`
(`bilevel_compl_propagation`, default 5; `bilevel_reduced_cost_tightening`,
default 3) and 2 `string` (`bilevel_simplex_solver`, default `beers-lp`;
`bilevel_node_relaxation`, default `default`).  Every `bool` control is on by
default except `bilevel_strategy_value_cuts` and `bilevel_compl_node_cuts`.
The `literature` preset sets 24 of them (the `literature` column of the
table) and the option `bilevel_complementarity_branching_point=node`.

**Environment variables.** The solver reads 78 `BEERS_*` variables and the
test programs 22 more; each has a row in this file, and the table of their
kinds below gives the values each one accepts.  One more name, the CMake
package hint `BEERS_ROOT`, is accepted and not read.

| kind | count | names |
|---|---|---|
| settings | 10 | determinism: `BEERS_DETERMINISTIC`, `BEERS_TICKS_PER_SEC`; the gate of the internal `-r mip-lp`: `BEERS_ALLOW_MIP_LP`; heuristics: `BEERS_NODE_HEUR_DRY_MAX`, `BEERS_PADM_PROBE`, `BEERS_DVS_TIME`; search: `BEERS_BRANCH_LEVERAGE_FRAC`, `BEERS_LAMBDA_CLEANUP_NONCAND_W`, `BEERS_COMPL_FBBT_ROUNDS`, `BEERS_SD_GATE_MIX` |
| diagnostics and reports | 65 | the solver's other names: print, trace, dump and self-check switches that do not change a result |
| test hooks read by the solver | 3 | `BEERS_TEST_PADM_LANES_SEQUENTIAL`, `BEERS_SD_CAPBOUND_MUT`, `BEERS_LAMBDA_CLEANUP_PV_INCR` |
| read by test programs only | 22 | `BEERS_SDTEST_*` (5, `beers-test-sd-bound`), `BEERS_TEST_LP_*` (17, the Beers LP unit tests and replays) |

**Validation.** The environment is checked as a whole, once per entry, in
three places: at the start of the `beers` executable (before the instance
is read; exit 1), in `Solver::solve` (which throws `std::invalid_argument`;
the C interface's `beers_solve` returns `BEERS_ERROR` with the message), and
in a `Highs` call that no other entry call encloses, for an LP, a MIP and
a model with complementarity pairs alike: `Highs::run` (error log lines,
`kError`, the model status a solve error, the solution invalid, the basis
kept), and `Highs::presolve`, `Highs::postsolve` and the solve that
`getDualRay` / `getPrimalRay` start (error log lines and `kError`, the
model status and solution unchanged).  A solve inside an entry call that has passed its check (the
solver's internal LP and MIP solves, a sub-MIP, a nested `Highs` solve) is
not checked again.  Outside every entry call nothing is checked, and a
setting read there with a malformed value takes its default.  Each of
these stops the run with one line per variable (`environment_error`,
`beers/lp_data/EnvironmentCheck.cpp`):

* a retired name.  193 names: the 42 in the Replaces column of the
  feature-control table and the 151 listed after it, 15 of them `BEERS_*`;
  any other name under an old prefix too
  ([Feature controls](#feature-controls));
* a `BEERS_*` name that is not in the table below;
* a value its kind does not accept, a number out of its range included:
  `Error: NAME='VALUE' is not <what the table accepts>.`  The value is shown
  with control characters as `?`; a value longer than 40 characters keeps
  its first and last 18 around `...`.

Other names (`HIGHS_*` outside the old prefixes, `NO_COLOR`, `TERM`, ...) are
not checked.  So a `BEERS_*` variable that is not in the table stops the
solver wherever it is set, a shell that launches a benchmark harness
included; the CMake package hint `BEERS_ROOT` is the one name accepted
without being a setting.

**When a setting is read.** The settings that change the search (the
table's column "read": `per solve`) are read once per solve, by the entry
call whose check passes, into one snapshot (`beers/util/env_snapshot.h`):
the determinism pair, the heuristics' three, the search settings and the
test hooks `BEERS_TEST_PADM_LANES_SEQUENTIAL` and `BEERS_SD_CAPBOUND_MUT`.
The solve, its sub-MIPs and nested solves and its worker threads read them
from that snapshot, so a variable changed during a solve does not change
it, and the next solve in the same process reads the environment again.
Two solves that overlap in time in one process share the snapshot of the
one that started first.  Code run outside every entry call (a model built
before `Solver::solve`) reads them at the call.  The other variables (`at
use`) are read where they are used: the diagnostics, most of them once
per process, `BEERS_ALLOW_MIP_LP` at each model construction, and the
self-check hooks
`BEERS_LAMBDA_CLEANUP_PV_INCR`, `BEERS_LAMBDA_CLEANUP_PV_CHECK` and
`BEERS_PROP_*_SHADOW`, which compute the same result another way, once per
process.

### Kinds of the environment variables

The table `beers/util/env_settings.cpp`, printed (ctest
`beers_unit_environment_settings` compares this table with it, and
`beers_environment_settings_documented` checks that every variable read in
the code is in it, read with its kind and default, a `per solve` variable
only into the snapshot, and has a row in this file).  A switch accepts `on`, `true`, `yes`, `off`, `false`, `no` in any
case, or an integer (`0` is off, any other on), and nothing else: not the
empty string, not surrounding spaces.  An integer is a base-10 integer with
an optional sign, a number a decimal number with an optional sign and
exponent (`inf` and `nan` parse but no range admits them); neither may have
whitespace before or after it, and a number has no hexadecimal form.  Both
must lie in the range shown.  A test program's variable is read by a unit
test or a replay program, never by the solver; the solver accepts any value
of it.  The CMake package hint is described below.

<!-- env-settings-table:begin -->
| variable | kind | accepts | default | read |
|---|---|---|---|---|
| `BEERS_ALLOW_MIP_LP` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_BNB_PLOT` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_BNB_TRACE` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_BRANCH_LEVERAGE_FRAC` | number | a finite number from 0 to 1 | 0.3 | per solve |
| `BEERS_BRANCH_TRACE` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_C1D_ABSORB_STATS` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_CANDSTAT` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_COMPL_ANALYTICS` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_COMPL_CUT_CHECK_SOL` | text | a file name (not empty) | unset | at use |
| `BEERS_COMPL_FBBT_LOG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_COMPL_FBBT_ROUNDS` | integer | an integer >= 0 | 2 | per solve |
| `BEERS_COMPL_GLOBAL_STATS` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_COMPL_PROP_VERBOSE` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_COMPL_REDCOST_LOG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_COMPL_ROWDIRTY_CHECK` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_COUPLING_DIAG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_COUPLING_STATS` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_CUT_DIAG` | integer | an integer from 0 to 2 | 0 | at use |
| `BEERS_DBGSOL_LPSCAN` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_DEBUGSOL_FILE` | text | a file name (not empty) | unset | at use |
| `BEERS_DEBUG_PRESCAN` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_DEPTHSTAT` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_DETERMINISTIC` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | on | per solve |
| `BEERS_DVS_TIME` | number | a finite number >= 0 | 1 | per solve |
| `BEERS_FACE_CANON_STATS` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_FC_DEBUG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_FLOORSTAT` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_GREEDY_DEBUG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_HEUR_ATTR` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_HEUR_INJECT_DEBUG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_LAMBDA_CLEANUP_DIAG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_LAMBDA_CLEANUP_NONCAND_W` | number | a finite number >= 0 | 1.1 | per solve |
| `BEERS_LAMBDA_CLEANUP_PV_CHECK` | integer | an integer from 0 to 2 | 0 | at use |
| `BEERS_LAMBDA_CLEANUP_PV_INCR` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | on | at use |
| `BEERS_LAMBDA_CLEANUP_STATS` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_LAMBDA_CLEANUP_TRACE` | text | a file name (not empty) | unset | at use |
| `BEERS_LAMBDA_PROBE_STATS` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_LAMBDA_PROBE_TRACE` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_LOAD_TIMING` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_LP_DRIFT_LOG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_LP_DUMP` | dump selection | a dump selection DIR,CLASS:OCCURRENCES[,...] (lp_request_dump.md) | unset | at use |
| `BEERS_LP_ITLOG` | text | a file name (not empty) | unset | at use |
| `BEERS_LP_ITLOG_VARS` | integer list | a comma-separated list of integers >= 0 | unset | at use |
| `BEERS_LP_NODE_LP_REPORT` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_LP_PERTURB_LOG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_LP_PROBE_LOG` | text | a file name (not empty) | unset | at use |
| `BEERS_LP_SLOW_LOG` | seconds[,bt] | a number of seconds >= 0, optionally followed by ,bt | unset | at use |
| `BEERS_LP_SOLVE_LOG` | text | a file name (not empty) | unset | at use |
| `BEERS_LP_TIMERS` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_NODE_HEUR_DRY_MAX` | integer | an integer >= 0 | 8 | per solve |
| `BEERS_NODE_PROFILE` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_NODE_STACK_CHECK` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_NODE_STACK_STATS` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_PADM_DEBUG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_PADM_NODE_TRACE` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_PADM_PROBE` | number | a finite number >= 0 | 0.4 | per solve |
| `BEERS_PADM_SOLVER_LOG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_PADM_SUBSOLVE_TRACE` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_PRC_STATS` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_PRESOLVE_TIMING` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_PROBE_TRACE` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_PROBING_TRACE` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_PROP_FUSED_CAPACITY_SHADOW` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_PROP_ROW_ANCHOR_SHADOW` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_PROP_ROW_SKIP_SHADOW` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_ROOT` | CMake hint | any value (a package hint of find_package(beers); not read) | unset | - |
| `BEERS_ROOT_PRIMAL_LOG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_ROUND2_DIFF` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_ROUND_DEBUG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_SDTEST_CAPBOUND` | test program | any value (read by a test program) | unset | - |
| `BEERS_SDTEST_CAPSCALE` | test program | any value (read by a test program) | unset | - |
| `BEERS_SDTEST_DEBUG` | test program | any value (read by a test program) | unset | - |
| `BEERS_SDTEST_MCAP` | test program | any value (read by a test program) | unset | - |
| `BEERS_SDTEST_ZPAYOFF` | test program | any value (read by a test program) | unset | - |
| `BEERS_SD_CAPBOUND_DEBUG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_SD_CAPBOUND_MUT` | number | a finite number > 0 | 1 | per solve |
| `BEERS_SD_GATE_MIX` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | on | per solve |
| `BEERS_SD_ROOT_AGG_DEBUG` | integer | an integer from 0 to 2 | 0 | at use |
| `BEERS_SEP_TRACE` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_STRATCUT_DIAG` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | at use |
| `BEERS_TEST_LP_COST_CAPTURE` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_DUMP_FAIL` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_FULL_VERIFY` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_FUZZ` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_FUZZ_LANE` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_FUZZ_SEEDS` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_FUZZ_TRIALS` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_MIXED_FORCE` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_PARTS` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_PATH_DIAG` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_PFI_FT` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_PRIMAL_ONLY` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_PRIMAL_TRIALS` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_ROW_CONFIGS` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_ROW_LOG` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_ROW_NO_GHOST_DRAW` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_LP_VERIFY_CROSSCHECK` | test program | any value (read by a test program) | unset | - |
| `BEERS_TEST_PADM_LANES_SEQUENTIAL` | switch | a switch: on, true, yes or off, false, no (any case), or an integer (0 is off) | off | per solve |
| `BEERS_TICKS_PER_SEC` | number | a finite number > 0 | 2.1e8 | per solve |
| `BEERS_WRITE_MODEL` | text | a file name (not empty) | unset | at use |
| `BEERS_WRITE_SOL` | text | a file name (not empty) | unset | at use |
<!-- env-settings-table:end -->

### Names that are not settings

| Variable | Meaning |
|---|---|
| `BEERS_ROOT` | A package root hint that CMake's `find_package(beers)` (CMake 3.27 and later) reads from the environment of a program built against the library. Beers does not read it; the environment check accepts it with any value, so building a consumer with it set does not stop the solver. |

## How to read the tables

Every knob row carries three things before the description:

| column | question it answers |
|---|---|
| **Gate** | what configuration must hold for this knob to reach live code (`default path`, `-C node`/`both`, `-j >= 2`, `bilevel_dvs_seeded=on`, `parallel=on`, a `HIGHS_DEBUGSOL` build, ...) |
| **Verdict** | the direction of the measured result for this knob or for the mechanism it gates, its reason at mechanism level, and a link to the evidence |
| Values | the accepted values and the default |

**Verdicts.** A Verdict cell opens with one term: **POSITIVE** (the
mechanism wins where it acts and is on), **NEGATIVE** (it loses, or adds
nothing for its cost), **NEUTRAL** (no effect either way, or an identity),
**MIXED** (it wins on some models and loses on others, and the cell says
which loss is accepted), **not measured in isolation** (no measurement of this
control alone), **required for correctness** (a rule the solver needs to be
right, whatever it costs); a diagnostic or a check says **print-only**,
**test-only** or **soundness instrument** instead, and `--` marks a control
with no verdict of its own. The reason follows in a sentence or two: what the
mechanism does to the search, on which models it matters and why. The cell
states no benchmark numbers: the numbers behind a negative are in
[measured_negatives.md](measured_negatives.md), those behind a design in the
design document the cell links, and campaign archives hold the raw results.

**Setups.** "The 434" is the 434-instance curated benchmark set of the
evaluation repository, "espresso" its 155-instance subset and "lungo" its
264-instance set.

A knob without a row does not exist: this file documents what the code
reads.  The maintained counts of the options and
environment variables are in [What the code reads](#what-the-code-reads).

**Soundness, mutation and ablation instruments:** `BEERS_DEBUGSOL_FILE` (the
executable's only route to the debug-solution machinery), `BEERS_COMPL_CUT_CHECK_SOL`
(cut-validity checking, works in a normal build), `BEERS_SD_CAPBOUND_MUT` and the
`BEERS_SDTEST_*` probes (a bound that cannot be scaled cannot be proven binding),
`BEERS_DETERMINISTIC` and `BEERS_TICKS_PER_SEC` (default-ON; the `=0` arm is the only
way to A/B wall clock against work budgets), and the upper- and lower-level
presolve rule switches (the only ablation that layer has: the options
`bilevel_presolve_upper_level`, `bilevel_presolve_lower_level` and
`bilevel_ll_*`).  They stay for that use.

## Engine choice vs search policy

Two search-policy rules act on the root probe's engine route only and are
inert under `bilevel_simplex_solver=highs`; every other rule of the first table
acts on the engine routes only. With `bilevel_simplex_solver=highs` the
probe-route rules are inert, so the default against
`bilevel_simplex_solver=highs` is the engine comparison. The "alternative"
column gives the value measured against the present rule.

Classes: **(a)** engine-internal, acts only on the Beers LP route (inert under
`bilevel_simplex_solver=highs`); **(b)** search policy that also acts on native LPs;
**(c)** root-probe behaviour on the engine route, split into **semantic**
probing policy (which sides are probed or kept, when the pass pauses or
stops) and **checkpoint mechanics** (which LP state a probe solve starts
from).

### Rules of the engine route

| rule | control, value | class | alternative | evidence | why it is on |
|---|---|---|---|---|---|
| face LP on the Beers LP cleanup lane | none (the lane is unconditional under `beers-lp`) | a | -- | its row; the B&B anatomy of the engine route | engine lane of the face LP |
| probe decision-value gate | none (constant `kProbeValueGate` 5, `ProbePass.cpp`) | c-semantic (engine route only) | off | the probe decision-value gate study and the probe and root loss study of the engine route: the gate removes idle probe batches, and the decided sets stay the same except on ns1688347 | repairs a loss of the engine route. Native passes never have it, so engine-vs-native comparisons under default policy include it |
| probe cap-out counts converged misses | none (constant) | c-semantic (engine route only) | off | the probe and root loss study of the engine route: shorter probe passes with the same decided sets | as above |
| probe route with restore policy `rebase`, rebase iteration cap | none (rebase cap max(10 x `kProbeIterLimit`, 1000) = 2000) | c-mechanics | -- (`bilevel_simplex_solver=highs` turns the route off) | the probe-route study: the probe LP wall well below native's, the same fixings on almost every run | which state a side starts from on the engine |
| pre-sniff copy and parallel side workers on their own engines | none | c-mechanics | -- | the parallel probe-pass study: a shorter probe LP wall of the parallel pass on xu at `-j 4` | start state and solver of those solves only |
| rebase stop after two capped re-solves; 1-pivot engine sides do not reset the cap-out run | none (constants) | c-mechanics | -- | the probe-route study on large MIP-derived LPs | compensates for the checkpoint start; a native chain has no 1-pivot engine sides, so native passes are unchanged |
| capped sides chain on large LPs | none (constant `kProbeChainCappedRows` 10000) | c-mechanics | -- | the supportcase6 overrun and large-LP probe study | start state only |
| IPM recovery honours the MIP time limit | none | b (limit fix) | -- | the supportcase6 overrun and large-LP probe study | prevents a time-limit overrun; changes nothing before the deadline |
| engine routes and kernel (`bilevel_simplex_solver`, the cleanup and face lanes, the separation and probe routes, the kernel's constants) | various | a | -- | their rows | engine |

### Search-policy rules that act on every LP

Six of these rules are constants.

| rule | control, value | class | alternative | evidence | why it is on |
|---|---|---|---|---|---|
| face-canonical branching point, auto selector | option `bilevel_complementarity_branching_point` (default `auto`) | b | `-o bilevel_complementarity_branching_point=node` | its rows; the vertex-independent pair candidate study, the face-canonical selector study, and a campaign on the espresso and lungo sets in four arms (engine on or off, face-canonical point on or off): [measured_negatives.md](measured_negatives.md#face-canonical-branching-point-selector-variants-not-kept) | measured positive in both arms. The branching-point strategy is composed with the pair-selection policy ([branching_policies.md](branching_policies.md#7-branching-point-strategies)) |
| λ-cleanup noncandidate weight | `BEERS_LAMBDA_CLEANUP_NONCAND_W=1.1` | b | `1` | its row; the air04 / ic97 node-count study (seeds 0-4, both arms; [lambda_cleanup.md](lambda_cleanup.md#candidate-preferring-weights-beers_lambda_cleanup_noncand_w)) | positive in both arms |
| λ-cleanup pair values shared with branching | none (constant) | b (trajectory-neutral) | -- | the λ-probe pass and lanes report (bitwise) | saves a pass, changes nothing else |
| dense root intersection cuts refused | none (constant) | b | -- | the dense cut-row report | positive in both arms |
| λ-probe deep-gate share | none (constant) | b | -- | the eil33-2 / OR10x500 loss study, the OR tree study (engine arm against native) | gains on the engine arm, neutral natively. The share is a fraction of node-LP work *ticks*, so the gate's budget depends on the engine's tick charge, which differs from native's per iteration (the eil33-2 / OR10x500 loss study) |
| λ-probe survivor skip | none (constant) | b | -- | the λ-probe pass and lanes report (seeds 0-4) | positive in both arms |
| λ-cleanup back-off after futile calls | none (constant) | b | -- | the seed panel of the cleanup-lane time-limit study: co-100, nursesched-medium, s250r10 and supportcase6 reach many more nodes in the limit on every seed, the other instances and the controls are bitwise unchanged | fires only where every cleanup call falls back; acts on native cleanup LPs too |
| λ-cleanup incremental pair values | `BEERS_LAMBDA_CLEANUP_PV_INCR=1` | a (bitwise: same pair values by construction) | -- (`0` = full pass) | its row; seed panel of the λ-cleanup residuals study: sp98ic and sp97ar reach more nodes in the limit on every seed with less cleanup time; `_PV_CHECK=1` silent, `=2` aborts; no stop-the-line | pair pass of the cleanup lane only; trees identical |
| PADM scan-work measure (PRICE/CHUZC/CHUZR entries charged, plus the block presolve and postsolve) | none (constants 0.25 policy ticks per PRICE/CHUZC/CHUZR entry, 26 per presolve unit and 0.73 per postsolve unit, `BeersObjectLp.h`) | b | a pricing floor per nonzero (no knob) | determinism.md, the scan-charged PADM tick measure; measured_negatives.md (floor, nw04) | PADM block work charged as it is spent (nw04) without overcharging ordinary blocks |
| PADM root probe fraction | `BEERS_PADM_PROBE=0.4` | b | `0.25` | its row; [heuristics.md](heuristics.md#padm-root-stopping-rule-measured) | sized on PADM's scan-charged measure (heuristics.md) |

**Scope of the class (c) rules.** The probe-route rules (`LpRelaxation::beersLpProbeEnabled`) are off whenever the LP's backend does not route probe solves (`Highs::simplexTakesHints`: the HiGHS simplex selected, `bilevel_simplex_solver=highs` or its shorthand `--simplex highs`). Without the engine the pre-sniff copy's extra warm solve, the cap-out miss-run rule and the decision-value gate therefore do not act either: the probe pass is the native one.

## `beers` CLI

Usage: `beers -i <instance> [options]`

| Flag | Long form | Default | Meaning |
|---|---|---|---|
| `-i <path>` | `--instance` | (required) | Instance path without file extension (`.mps.gz` + `.aux`) |
| `-t <secs>` | `--time-limit` | 3600 | Shorthand for the option `time_limit`: the wall-clock limit of the whole run in whole seconds, from the instance load; the branch-and-bound gets what preparation leaves. It sits in front of the option list, so `-o time_limit=X` (an options file, the C API's `beers_set_option`) wins over it and may be fractional or `inf`. Without either, the executable and the C++ library run 3600 s; a C API solve has no limit (1e9 s) unless `beers_set_time_limit` or the option sets one. A negative value is a usage error (exit 1, `Invalid time limit (-t)`) |
| -- | `--check-follower-unboundedness` / `--no-check-follower-unboundedness` | on | Shorthands for `-o bilevel_follower_unboundedness_check=on` / `=off` ([Feature controls](#feature-controls)), appended to the option list in place: when both flags are given, the last one wins. The C++ library sets the option itself (`options.setOptionValue("bilevel_follower_unboundedness_check", false)`) |
| -- | `--follower-unboundedness-time-limit <secs>` | 1 | Shorthand for the option `bilevel_follower_unboundedness_time_limit` ("HiGHS options added by the fork"), in front of the option list, so a `-o` setting of it wins. Nonnegative finite nominal budget for the whole enabled check. In deterministic mode it converts to backend work with a deterministic structural admission charge; only the global wall deadline bounds scans/construction/validation. In wall mode it bounds phase wall time. Both modes retain the total deadline including instance loading. 0 is not an off switch: the check runs with no budget and reports `inconclusive: check budget exhausted` (the off switch is `--no-check-follower-unboundedness`). Exhausting this budget is inconclusive; exhausting the total budget reports Time limit (exit 3). Auxiliary presolve is on and its threads follow the effective main setting, including `-o threads=...` |
| `-b <rule>` | `--branching-rule` | `max-product` | Shorthand for the option `bilevel_complementarity_branching_policy`, in front of the option list (a `-o` setting of it wins). Complementarity branching rule: `max-product` (default; score = `\|s\|·\|λ\|`, the complementarity residual), `pseudocost`, `probe` (probe-seeded pseudocost), `maxminviolation` (argmax over pairs of `min(\|s\|,\|λ\|)`). **Measured negatives:** `pseudocost`, `probe`, and `maxminviolation` all measure *worse* than `max-product` on the interdiction/general family, with rough parity on bmilplib ([measured_negatives.md](measured_negatives.md#branching)). The product rule is the complementarity residual and discriminates finely; `maxminviolation` discards magnitude and ties coarsely, `pseudocost` (seeded or not) is a poorly-matched signal for complementarity. `probe` requires `bilevel_root_probing` on; its seed store is built only when selected. They are opt-in; `max-product` is the default <br>Each rule is a registered `ComplementarityBranchingPolicy` (`beers/bnb/ComplementarityBranching.h`); `-o bilevel_complementarity_branching_policy=<name>` selects any registered policy by name, and `-b` sets that option (empty = `max-product`; an unknown name warns and falls back to `max-product`). Setting the option `mip_complementarity_branching_rule` stops the run with a usage error that names `bilevel_complementarity_branching_policy` and its four rule names (rules 0 to 3) |
| `-C <mode>` | `--cut-mode` | `root` | Shorthand for the two cut options ([Feature controls](#feature-controls)): `none` = `bilevel_compl_root_cuts=off` + `bilevel_compl_node_cuts=off`, `root` = on + off (the defaults), `node` = off + on, `both` = on + on; appended to the option list in place, so a later `-C` or `-o` wins. An unknown value warns and changes nothing |
| `-j <N>` | `--threads` | 1 | Shorthand for the option `threads`, in front of the option list (a `-o threads=N` wins). Thread count for the HiGHS scheduler. `-j` takes counts of at least 1 (smaller values run one thread). **`threads = 0`** (a raw `-o threads=0`, or `setOptionValue("threads", 0)` from the C++ library) is HiGHS's automatic count: it is resolved before anything else is derived from the count, to the size of the scheduler the calling thread already belongs to, else to half the hardware threads rounded up (1 when built with `HIGHS_NO_DEFAULT_THREADS`). The banner prints `Threads  N (automatic)`, and the tree switch, the root lanes and the `Deterministic` row follow N. The count ignores the CPU affinity: under `taskset` give an explicit `-j`. **Raw `threads` overrides are resolved before automatic tree scheduling; explicit raw `parallel` settings take precedence over the automatic tree switch.** **Thread count and budget units are independent: tick budgets remain on by default at every `-j`. At `-j >= 2`, parallel scheduling is enabled and the run is not deterministic. `BEERS_DETERMINISTIC=0` explicitly selects wall budgets; it is not required for parallel execution.** **At `-j >= 2` (default path):** the **parallel tree** (asynchronous loop for pair models, see `bilevel_parallel_tree`), the **parallel root probe** (all `-j` threads whenever the pass is LP-backed, has >= 64 pairs and the branching rule is not `probe`; pass-level effort gates) and the **root LP race** (`bilevel_root_lp_race`: dual simplex vs an IPX lane) are on. There is no in-tree probing at any `-j`. The root heuristic chain is the same serial chain at every thread count (greedy completion, polish, PADM, alternate seed); at `-j >= 2` the **root PADM lanes** (`bilevel_padm_lanes`) run beside it -- one cold PADM twin at `-j 2`, two at `-j >= 3` -- and add their own rows and candidates next to the chain's (inject_best keeps the best). The lanes never write chain state and leave the chain's engines and order unchanged, but its outcome can still move: padm-root's cap through the completion's wall draw under lane contention, `chain_stop`, the DVS (lane) walk and CLNS from a lane point (on 18 check instances the chain's rows were identical). The root probe and the root LP race do not match `-j 1`. **Auxiliary solves at `-j >= 2`:** the SD probe and EF, the λ-cleanup LP and the certification repair LP run on the LP interface with `LpThreads::kSerial`, which the HiGHS backend applies at each solve as `threads` = the calling thread's scheduler size (`auxiliarySolveThreads()`, 1 off-scheduler) and `parallel = off`; an auxiliary `Highs` instance pinned to `threads=1` would be refused by `Highs::run()` under a larger scheduler, and the SD EF row and every λ-cleanup LP would not run. Greedy runs before root PADM: a root PADM that starts with no point in hand while greedy runs on a side lane spends almost all of the time limit on air04-0.1 |
| -- | `--serial-tree` | -- | Shorthand for `-o bilevel_parallel_tree=off` ([Feature controls](#feature-controls)) |
| -- | `--parallel-tree` | -- | Shorthand for `-o bilevel_parallel_tree=on`, the default (see `bilevel_parallel_tree`) |
| -- | `--memory-limit <GB>` | -- (no cap) | Shorthand for the option `bilevel_max_tree_memory` at `G` x 1024 MB (nothing for 0), placed at the END of the option list, so it wins over a `-o bilevel_max_tree_memory` setting: a deterministic cap on the open-node storage estimate (see "HiGHS options added by the fork"); the solve stops with status `Memory limit reached` (exit 7) and reports the incumbent and bounds. Independent of it, the live available-memory check (`bilevel_min_free_memory`) is always on; the normal banner shows an explicit `Tree memory limit`; `-V` also reports the live check. Use the cap for reproducible benchmark runs |
| -- | `--seed <n>` | 0 | Shorthand for the option `random_seed`, in front of the option list (a `-o random_seed=N` wins and shows as the same `Random seed` row); a negative value is a usage error. HiGHS `random_seed` for the main KKT model (0 = HiGHS default, row not printed). On pair models the seed reaches the tree only through the simplex tie-breaking, i.e. which vertex of the degenerate optimal face the node LP returns (with the node-LP engine on, its entry perturbation, ratio-test tie-break and random draws follow the seed too; seed 0 keeps the engine's fixed sequences); that alone spreads node counts widely across seeds, so any A/B on a pure-pair model needs several seeds |
| `-o k=v` | `--option k=v` | -- | One solver option for the main KKT model: a feature control (`bilevel_*`, [Feature controls](#feature-controls)) or any other solver option (the HiGHS option records in `beers/lp_data/BeersOptions.h`; this document does not list them; a HiGHS setting without a record there, such as the simplex and presolve internals, keeps its fixed value and its name is an unknown option). `--highs-option` is a usage error that names `-o` (exit 1, `Error: --highs-option was removed; use -o.`). Repeatable; the settings form one ordered list (the preset's settings first, then the command line's in order, `--options-file` in place), and the last setting of a name wins. The list is applied LAST in `configure()`, so it overrides every driver-set value; the feature controls are resolved from the same list before the bilevel presolve. HiGHS parses the string into the option's type and an unknown name or bad value (a bool other than on/off/true/false/1/0, a mask out of range, a value of `bilevel_simplex_solver` other than `beers-lp` and `highs`) is a usage error (exit 1), reported before the banner and the instance load. The seven options Beers added to the MIP layer (`bilevel_complementarity_branching_policy`, `bilevel_complementarity_branching_point`, `bilevel_complementarity_cut_limit`, `bilevel_complementarity_cut_frequency`, `bilevel_best_bound_node_interval`, `bilevel_max_tree_memory`, `bilevel_min_free_memory`) carry the `bilevel_` prefix; the same name with the prefix `mip_` is a usage error that names the `bilevel_` option (ctest `beers_feature_controls_cli`). A stock option here is a measurement passthrough, not a tuning surface -- e.g. `bilevel_best_bound_node_interval=N`; normal output shows final effective user overrides under `Overrides`, except settings already described by a dedicated row such as `Branching` or `Threads`; `-V` expands options and feature controls |
| -- | `--options-file <path>` | -- | Option settings from a file in the HiGHS options-file format: one `name = value` per line; blank lines and comment lines (`#` as the first character after any spaces or tabs) are skipped. The settings take the file's place in the command-line order, so a later `-o` overrides them and an earlier one is overridden. A malformed line or an unreadable file is a usage error (exit 1) |
| -- | `--simplex <s>` | `beers-lp` | Shorthand for the option `bilevel_simplex_solver` ([Feature controls](#feature-controls)), appended to the option list in place, so a later `-o` wins; any value other than `beers-lp` and `highs` is a usage error (exit 1). `beers-lp` selects the Beers LP engine for the LPs that carry routed hints (the node LP and its copies, the face LP, the λ-cleanup LPs, the root, cold, dive, heuristic, repair and PADM-block LPs and the model build's auxiliary LPs): they are built on the HiGHS adapter with the engine's routes behind its solver object (`BeersLpRoutes` in the engine implementation of the simplex solver, [beers_lp.md](beers_lp.md)). `highs` selects the built-in HiGHS simplex: they are built on the HiGHS LP solver alone. LPs that never carry a routed hint (SD probe and EF, repair LP, the interior-point recovery of an iteration-limited relaxation LP (`LpRelaxation::run`), root race lanes, every bilevel auxiliary LP, the follower recession LP) are built on the HiGHS adapter alone whatever the value, and its solver object's simplex solver is the one the value selects (the engine under `beers-lp`). `--preset literature` selects `highs` unless the simplex solver is given explicitly. There is no LP-backend choice: the in-tree HiGHS LP solver is the only one ([untuned_lp_side.md](untuned_lp_side.md)) |
| -- | `--preset <name>` | -- | A named configuration from `beers/app/presets.cpp`: a list of option settings (one `{"name", "value"}` line each), placed in front of the command line's settings. An explicit setting of the same option (`-o`, a shorthand such as `-C`, an options file) beats the preset, and the banner row `Preset` names it. Normal output omits the preset expansion and shows effective user overrides relative to that preset; `-V` expands it in the `Features` block and marks its controls `(preset)`. Unknown names are a usage error (exit 1). **`literature`** = the literature-only setup: the option settings in the `literature` column of the [feature-control table](#feature-controls) -- root and node PADM as the only heuristics, no complementarity probing in presolve, no root probing (so neither its reduced-cost fixing nor leverage branching), no pair propagation, no reduced-cost tightening, no dual clean-up and no lambda probing, SD corner rows only (no EF row, no exact SD row), no strategy-value cuts, no pair restarts, no restarts on mixed pair models, no candidate one-opt, no complementarity cuts (`-C none`), no user-solution dual repair (a Beers feature on the clean-up structure); every interface LP is solved by the in-tree HiGHS LP solver without the node-LP engine (`bilevel_simplex_solver=highs`; the solver is pristine 1.15.1 plus work counters, three correctness fixes and the bilevel/MIP functionality, [untuned_lp_side.md](untuned_lp_side.md)); the preset also sets `bilevel_complementarity_branching_point=node` to use the node LP point and exclude the Beers face-canonical selector. ctest `beers_presets_documented` requires the preset to match the `literature` column of the feature-control table, in both directions; `beers_general20-20-10-20-20-4_preset_literature` checks the banner and that PADM is the only root heuristic |
| -- | `--no-builtin-root-heur` | off (built-ins on) | Shorthand for `-o bilevel_root_heuristics=off` ([Feature controls](#feature-controls)); the C++ library sets the option itself |
| `-p <mode>` | `--presolve` | `choose` | Shorthand for the option `presolve`, in front of the option list (a `-o presolve=...` wins; neither prints a banner row): HiGHS presolve for the main KKT model: `on` \| `off` \| `choose`. `off` is the supported route to original-column-space debugging (`BEERS_COMPL_CUT_CHECK_SOL`, presolve A/B, `reference_optima.txt` cross-checks). Exercised by `beers_unit_cut_validity` in ctest |
| `-V` | `--verbose` | off | Shorthand for `-o bilevel_verbose=on` ("HiGHS options added by the fork"), appended to the option list in place, so a later `-o bilevel_verbose=off` wins. Enable HiGHS log output for the HOST solve (shows the "Complementarity presolve" kept/dropped tables per presolve round, MIP display lines), PLUS every bracket-tagged `[tag] ...` diagnostic line. The default log carries the phase summaries only (`Read instance in ...` + the two level lines, the two presolve blocks, `KKT model built in ...`, `Extended formulation solved in ...`, root/tree/report), and `-V` is the single switch that puts the per-mechanism detail back: `[structure]`, `[sd-root-agg]` (template, coverage, vacuity margin, EF iteration counts, appended-row census), `[strat-cuts]`, `[greedy-root]`, `[round-node]`, `[padm-root]`, `[lambda-derived]`, `[sd-capbound-lazy]`. One predicate, `util::beers_verbose()`, gates all of them. It does not reach PADM's two block LPs: a HiGHS solve banner per ADM iteration per block repeats one banner line tens of thousands of times on a long run (`exp-1-500-5-5_50_50`) and makes the `-V` logs many times larger. Every other internal solver is silent too (greedy hardwires 0, rounding has its own `debug_` gate). For PADM block logging use `BEERS_PADM_SOLVER_LOG=1`, which is applied in `build_models()` and wins |
| `-P <mode>` | `--padm` | `improve` | PADM: `off` means no PADM, the shorthand for `-o bilevel_padm_root=off -o bilevel_padm_node=off`; `improve` appends `bilevel_padm_root=on` and `bilevel_padm_node=on`. Both are appended to the option list in place, so the last `-P` wins (`-P off -P improve` runs both) and a later `-o bilevel_padm_node=off` still switches node PADM off. Any other value is a usage error (exit 1, `Invalid -P '<value>': expected off or improve` and the usage text). Root PADM always runs the objective-cut improvement rounds (stationary behaviour for a nonlinear UL objective). Its opening penalty is automatic: the ROOT run opens at the standalone value **1** and, if that attempt dies in the penalty-stall give-up without a feasible point (~8 ADM iterations, measured on xuLarge1000-2/-10; heuristics.md "PADM penalty stall"), restarts once from the scale-aware value `64 * max(1,‖cu,du‖∞) / max(1,‖dl‖∞)`; node-level PADM always uses the scale-aware value (node re-seeds are near-complementary, where the low ramp only stalls). Opening low reaches far better basins on interdiction-type models (the rndgraph and tree root gaps) and is neutral to better on mixed-integer models; the scale-aware fallback recovers the stall failures ([heuristics.md](heuristics.md#root-padm-opens-low-scale-aware-is-the-fallback)). The values `-P first` and `-P stationary` and the flag `-Q` / `--padm-penalty` (a pinned opening penalty) stop the run with a usage error (exit 1, `Error: -P (--padm) first was removed; PADM always runs the objective-cut improvement rounds (-P improve).`, `Error: -Q (--padm-penalty) was removed; the PADM opening penalty is automatic.`) |

**The relaxation is `lp-lp`, not a user choice.**
`-r`/`--relaxation` is not in the help or in the table above.  An
explicit `-r lp-lp` is accepted and changes nothing (the evaluation
harness passes it); any other value but `mip-lp` is a usage error (exit 1,
`Invalid relaxation mode (-r): '<value>' (lp-lp is the only relaxation)`).
The last `-r` wins, and it is checked after the whole command line, so
`--help` and `--version` still print.  `-r mip-lp` (the leader keeps its
integrality) is **internal and experimental**: it runs the same primal heuristics as `lp-lp`
(each engine keeps the integer leader columns integral). The solver
refuses it unless `BEERS_ALLOW_MIP_LP=1` is set (the switch:
[Diagnostics and internal transport](#diagnostics-and-internal-transport)).
Without it the command line exits 1 with `Error: -r mip-lp: the mip-lp
relaxation is internal and experimental ...` before the instance load.  The
C++ entry point, the `KktReformulation` constructor, throws a
`DefaultException` with the same message for `RelaxationMode::MIP_LP`, and
refuses `RelaxationMode::NONE` (or any value other than `LP_LP` and
`MIP_LP`) whatever the switch says: the KKT reformulation needs a continuous
follower, and every later test of the mode is `== LP_LP`, so NONE would
otherwise run as `mip-lp`.

### Exit status

The exit status tells a harness the outcome without parsing the report: a
proven optimum, a wall-clock timeout, an infeasible model, a numerical
failure and a run that produced no result each have their own code. `main`
maps the solver's `StatusCode` (`beers/app/solve_run.cpp`, `exit_code_of`;
the codes in `beers/app/run_steps.h`):

| Code | Meaning |
|---|---|
| 0 | proven optimal (also `-h`) |
| 1 | run produced no result: usage error, unreadable/missing instance, exception |
| 2 | proven infeasible — a valid result, not a failure. HiGHS uses the raw option `objective_bound` as a cutoff, so with it code 2 means that no point is better than the bound: `synth_unbrel_finite -o objective_bound=-3` (optimum −2) reports `Infeasible`, code 2 |
| 3 | time limit reached; an incumbent may or may not exist |
| 4 | numerical trouble: HiGHS `kSolveError` (a reported solution fails the original-space complementarity check), `kUnknown` or `kNotset`, or an "infeasible or unbounded" verdict the relaxation solve could not decide (the HiGHS report's status row then reads `Primal infeasible or unbounded`, the Solver API `Numerical trouble`). An objective-target stop (code 9) and a ray (codes 10 and 11) have their own codes |
| 7 | memory limit reached (live available-memory check or `--memory-limit`); the incumbent and bounds are valid, an incumbent may or may not exist |
| 8 | node or solution limit reached: one of the raw HiGHS options `mip_max_nodes`, `mip_max_leaves`, `mip_max_improving_sols` or `mip_max_stall_nodes` stopped the search (status `Solution limit reached`, `StatusCode::SOLUTION_LIMIT`: HiGHS reports all of them as `kSolutionLimit`); the incumbent and bounds are valid, an incumbent may or may not exist. Also a work limit of a model that solves as a plain LP (`simplex_iteration_limit`, or the dual simplex stop on `objective_bound`), with no incumbent and bound `-inf`: the LP's objective at such a stop is no proven bound |
| 9 | objective target reached: the raw HiGHS option `objective_target` stopped the search at an incumbent at least as good as the target (status `Objective target reached`, `StatusCode::OBJECTIVE_TARGET`, HiGHS `kObjectiveTarget`); the incumbent and bounds are valid |
| 10 | unbounded relaxation: the relaxation (complementarity and integrality relaxed) has a ray (status `Unbounded relaxation`, `StatusCode::UNBOUNDED_RELAXATION`, HiGHS `kUnbounded`; the report's `Reason` row reads `bilevel problem not decided, the relaxation is unbounded`). The bilevel problem may be unbounded, have a finite optimum or be infeasible; dual bound `-inf`, an incumbent the solve found is kept. Every model that solves as a MIP (complementarity pairs or integer columns) gets this code for a ray, also a model without lower level but with integer columns under `mip-lp`: a ray of its LP relaxation does not prove the MIP unbounded (the MIP may be infeasible). A model that solves as a plain LP gets code 11 instead. A HiGHS "infeasible or unbounded" verdict (presolve's dual infeasibility, or a root LP ray before any incumbent) is decided before the report by solving the relaxation once more, without presolve, with the run's simplex (the log line `Infeasible or unbounded: the relaxation is ...` gives the verdict): `Infeasible` only with the simplex's infeasibility proof, unbounded only with an unbounded direction from a feasible point. Infeasible gives code 2, unbounded code 10, a stop on the clock code 3, anything else code 4 |
| 11 | unbounded: a model that solves as a plain LP (the lower level fully resolved by presolve and no integer columns: the log reads `Lower level fully resolved by presolve -> KKT model is a plain LP`) has a ray from a feasible point (status `Unbounded`, `StatusCode::UNBOUNDED`, HiGHS `kUnbounded`; the report's `Reason` row reads `the problem is unbounded`). That LP is the whole presolved problem and each of its points is feasible for the problem, so the problem itself is proven unbounded. Presolve's "infeasible or unbounded" verdict on that LP is settled by HiGHS with a primal simplex solve without presolve: infeasible gives code 2, unbounded code 11. Dual bound `-inf` (the problem's value); no point is returned, so the incumbent is `inf` in the Solver API and the report's primal bound reads `inf`, as for every other run without an incumbent. Integrality of follower columns is relaxed in both modes and under `lp-lp` also that of leader columns, so a model whose integer columns are all relaxed also takes this path; the status then refers to that relaxed problem, as `Optimal` does |
| 5, 6 | not currently produced; they exist to keep `exit_code_of` exhaustive (`SUBOPTIMAL` is never assigned, `INPROGRESS` is always overwritten) |

A script that only tests `$? == 0` counts a time-limit run (code 3) as a
failure. Anything reading the
status must therefore treat `{0,2,3,4,7,8,9,10}` as "the solver ran and reported" and
only 1 / 128+n as "no result" — `beers/tools/ab_compare.py` does exactly
that, and a bare `!= 0` there would relabel every time-limit run `EXIT-3`.

## The options object (C++ library)

A program that links `libbeers` passes one object to the solve: the
registered options, `beers::core::Solver::Options` (the class
`BeersOptions`, header `beers/lp_data/BeersOptions.h`, which
`beers/core/solver.h` includes; the upstream spelling of the header,
installed as `include/highs/lp_data/HighsOptions.h`, forwards to it).  No
other name of the class exists: code ported from HiGHS spells its
options class `BeersOptions` or `Solver::Options`.  Every setting goes through
`setOptionValue(name, value)` (overloads for text, `bool`, `HighsInt` and
`double`): it writes the option and appends the setting to the object's
settings history (`settings()`), which is what the solve reads, in order,
the later setting of a name winning, exactly as the command line's `-o`
settings.  A `bool`, integer or `double` is kept as given and replayed as
given, so a number never passes through text and the program's locale
plays no part; text is parsed as the command line parses it, with a
decimal point (`0.5`) whatever locale the program sets: a decimal comma
(`0,5`) is refused under every locale.  A `double` value is, as a whole, a
decimal number with an optional sign and exponent (`1e-6`, `1.5E+3`,
`.5e3`), or `inf` or `infinity` in any case with an optional sign where
the option's range admits it (`time_limit=inf`); `12e`, `e12`, `1.5.2`,
`nan` and trailing characters are refused.  An integer value is an optional
sign and decimal digits; `3.0`, `1e3` and `0x10` are refused, and so is a
value outside the integer range.  A
`log_file` setting is recorded and opened by the solve.

A setting the options refuse (an unknown name, a value out of range, a
NaN) returns `HighsStatus::kError`, writes nothing and is remembered
(`refusedSettings()`: name, value, reason).  The setters are
`[[nodiscard]]`; a program that ignores the status anyway still gets the
refusal: `Solver::solve` throws and `Solver::usage_error` returns the
error, naming every refused setting in the executable's wording
(`Error: option: unknown option name or invalid value in 'name=value'.`).

The registered options are the records the tables below list.  An option
written directly (`options.time_limit = 60`) is not in the history: the
solve refuses an object whose options differ from what its history sets,
and the error names the option, its value and the field.  A plain field of
the class that is no registered option (for example `mip_pool_age_limit`)
is no option at all: the solve does not see a write to it.

An integer given for a `double` option converts exactly (`60` and `60.0`
are the same setting); a `double` given for an integer option is refused.
An integer is set as `HighsInt(4)` or as an `int` literal (`4`),
which is portable: in a build with 64-bit `HighsInt` (`HIGHSINT64`) an
`int` overload forwards to the `HighsInt` one.  Other integer types
(`long`, `unsigned`, `size_t`) can be ambiguous; cast them to `HighsInt`.

The optional third argument is the setting's source (`OptionSource`):
`kExplicit` (the default), `kPreset` (a named configuration's setting) or
`kDedicated` (a front end's dedicated flag or setter, such as `-t` or the C
API's `beers_set_time_limit`).  It decides only how the configuration
banner lists the setting (`Overrides` and `-V` `Options` rows, the preset
marks); precedence is the position in the history alone.  A library caller
normally never passes it.

Defaults: a solve whose history names neither `threads` nor `time_limit`
runs on one thread with a time limit of 3600 s, as the executable does
(the registered defaults 0 and `inf` stay for every internal solver
object, and the fields of a fresh object hold them).  `Solver::print_config_banner(options, relaxation, preset_label)`
takes the preset's banner text as its third argument.  Copies of the
object share the history until one of them appends to it; internal copies
(sub-MIPs, probes) never append, so a copy costs one reference count.

The C API keeps its signatures: `beers_set_time_limit`, `beers_set_threads`
and `beers_set_output` become dedicated settings (`time_limit` capped at
1e9 s, `threads`, `bilevel_verbose`) in front of the `beers_set_option`
settings, which are applied in order when the problem is solved.

Common settings:

| setting | call |
|---|---|
| the object | `beers::core::Solver::Options options;` (type `BeersOptions`; upstream HiGHS code that names the options class through `include/highs/lp_data/HighsOptions.h` reaches the same type) |
| time limit | `options.setOptionValue("time_limit", 60.0)` |
| threads | `options.setOptionValue("threads", HighsInt(4))` |
| presolve | `options.setOptionValue("presolve", "off")` |
| random seed | `options.setOptionValue("random_seed", HighsInt(5))` |
| branching rule | `options.setOptionValue("bilevel_complementarity_branching_policy", "pseudocost")` |
| tree memory cap (MB) | `options.setOptionValue("bilevel_max_tree_memory", 2048.0)` |
| follower-unboundedness budget | `options.setOptionValue("bilevel_follower_unboundedness_time_limit", 0.5)` |
| follower-unboundedness check off | `options.setOptionValue("bilevel_follower_unboundedness_check", false)` |
| built-in root heuristics off | `options.setOptionValue("bilevel_root_heuristics", false)` |
| verbose log | `options.setOptionValue("bilevel_verbose", true)` |
| any other option | `options.setOptionValue(n, v)` |
| a preset's setting | `options.setOptionValue(n, v, OptionSource::kPreset)` |
| the preset's banner label | third argument of `Solver::print_config_banner` |
| reading a value | the fields `options.time_limit`, `options.threads`, `options.bilevel_max_tree_memory` (MB); a field holds the value set, else the registered default (`inf`, `0` and `inf`; the solve itself runs 3600 s and one thread when the history sets neither) |
| number types | `beers::core::Solver::Real` (`double`), `Solver::Count` (`int`) |
| the settings | `options.settings()` (each with `name`, `value`, `source`) |

One `setOptionValue` call per setting; check each status, a refused setting
fails the solve.

## Feature controls

Every feature the solver can switch off has one
control: a solver option named `bilevel_<feature>`, set with
`-o name=value` (`--option`), in an `--options-file`, by a
`--preset`, or through the C++ library (`BeersOptions::setOptionValue`,
see [The options object](#the-options-object-c-library), or
`Highs::setOptionValue` on a solver object). The controls are ordinary HiGHS option records
(`beers/util/feature_controls.h`, a base of `BeersOptionsStruct`, and the table of `beers/lp_data/FeatureControlTable.cpp`),
so every copy of the options carries them: sub-MIPs see the parent's
values, and two solves in one process can differ. A `bool` control accepts
`on` / `off` (or `true` / `false`, `1` / `0`); a `mask` control is an
integer whose bits are listed in its row, `0` = off, other values refused;
a `string` control takes a name: `bilevel_simplex_solver` one of its two
values (`beers-lp`, `highs`; any other is refused),
`bilevel_node_relaxation` a registered name.

Normal output reports the preset once and shows final explicit settings that
change it (or the defaults when no preset is selected) under `Overrides`.
Settings already represented by dedicated rows, such as the branching rule
and branching point, threads, PADM mode and complementarity cuts, are not
repeated as raw options. Inactive defaults and preset features are omitted;
an explicitly enabled feature that cannot act gets a concise `Notice` with
the reason. `-V` retains the expanded `Features` block: nondefault values
with `(preset)` / `(explicit)` sources, `all defaults` when appropriate,
and grouped `no effect (needs X)` / `no effect (one thread)` explanations.
The dependencies are declared in `FeatureControlTable.cpp`; every
`bilevel_node_lp_cold_solves` and `bilevel_node_lp_padm_blocks` need
`bilevel_simplex_solver=beers-lp`.

No control is overridden by instance analysis.
The `Env knobs` row and `[config] features` expansion are verbose-only.

### Normal and verbose reporting

Where the run log goes. The `beers` executable writes its whole run log to
stdout; `-o log_file=...`, `log_to_console` and `output_flag` direct the
blocks written through the HiGHS log only. A library solve (`Solver::solve`,
or a `Highs` solve of a pair model) writes the Beers lines with the same
HiGHS log options of its solver object: `output_flag=false` silences the
whole run log, `log_to_console=false` takes it off stdout, `log_file` gets
all of it (without the terminal's styling), and a log callback receives it
line by line. A stream a host program sets with
`beers::util::set_log_stream` wins over them. A line written outside every
solve goes to stdout. A log callback can be called from several threads of
the solve at once. Two solves that overlap in time in one process share the
log routing of the one that started first: the second writes its run log to
the first's log (silenced with it), and once the first returns, to stdout,
not to its own log.

The normal header prints the thread count (`Threads`: the requested count,
marked `(automatic)` when resolved from `threads = 0`; work budgets never
change it) and `Deterministic yes` or `no` (`yes` exactly when work budgets
are on and the run has one thread). `-V` adds the budget policy (`LP work
budgets` or `wall time budgets`, serial or parallel scheduling).
Repeatability retains the scope in [determinism.md](determinism.md),
including the global wall deadline; the shorter label is not a stronger
guarantee.

The default follower-unboundedness budget is omitted from the normal header.
Disabling the check or choosing a nondefault budget is reported; `-V` also
shows the default allowance. A nominal work second is a policy work budget,
not a wall second: at the default `BEERS_TICKS_PER_SEC` it represents 2.1e8
work units. The presolve `Unboundedness` outcome carries its own elapsed
wall time on the same row, including an early bypass. The auxiliary check's
`LP threads` scheduler diagnostic is verbose-only.

Phase-result rows use a trailing dimmed `(0.06s)` for elapsed wall time.
Root LP iterations remain next to the objective, with their elapsed time in
that separate suffix. SD remap/probe/EF and IPM/crossover timing breakdowns
are verbose-only; the normal SD row shows total remap/derivation wall time.

The final normal report keeps LP iterations, cuts, the solve outcome and the
solve's own work (`Work`: W at the end of the solve and of the first root
evaluation, in effort seconds; determinism.md, "The solve's own work").
Synthetic ticks, nonzero LP-iteration categories, `Refused LP answers` (the
LP answers refused for a NaN or an infinity, printed only when there is
one; beers_lp.md, section 4.6), the parts of W and the
per-engine Heuristics table (calls, effort, wall, points, stop reasons, for the
root, node and user heuristics and the MIP solver's own; heuristics.md,
"Heuristics report") are verbose-only for Beers. Iteration categories follow
`LP iterations`, not `Synthetic ticks`; they are not a partition of the tick
count. The root heuristic objective/time table remains in normal output.
Ordinary HiGHS reporting is preserved.

**Parallel controls in a one-thread run.**  An explicit `on` of a parallel
control when the run has one thread (`-j 1`, the default) is a usage error
(exit 1) that names what would enable it; `off`
is always accepted, so the literature preset's `bilevel_padm_lanes=off` is
fine.  The test hook `BEERS_TEST_PADM_LANES_SEQUENTIAL=1` runs the lanes at
one thread and accepts an explicit `bilevel_padm_lanes=on`.

**Retired environment variables.** The solver does not read the
variables in the Replaces column of the table below: setting one stops the
run at startup (exit 1) with an error that names the option. The variables
listed after the table have no replacement option, because their value is
fixed in the code; setting one stops the run (exit 1) with "removed and its
value is fixed in the code; unset it" (`BEERS_USERSOL_NODE_FREQ` and
`HIGHS_USERSOL_NODE_FREQ`, `BEERS_TEST_PADM_NODE_FREQ` and `BEERS_VERBOSE`
get an error that names what sets the value instead). Any other name under
an old prefix (`HBS_`, `HIGHS_COMPL_`, `PADM_DUAL_RESOLVE`,
`PADM_SOLVER_LOG`) stops the run with an error that names its `BEERS_`
spelling. Both lists are the ones in `FeatureControlTable.cpp` and
`RetiredEnvironment.cpp`, so an old script cannot measure the defaults by
accident. The same check guards a solve that a program starts directly
through `Highs::run`, for an LP, a MIP and a model with complementarity
pairs (added with `Highs::addComplementarityPair` /
`addComplementarityRowPair`) alike: the solve logs the same messages as
errors and returns `HighsStatus::kError` with model status `Solve error`
([What the code reads](#what-the-code-reads)). Names outside `BEERS_*` and
the old prefixes are not checked.

ctest `beers_unit_feature_controls_docs` checks this table against the
registered options (name, type, default and the Replaces column) and the
list of removed variables after it against the registry's list, with its
count, and the old spellings of the **Old prefixes** paragraph below
against `renamed_environment_name`; `beers_presets_documented` checks
the presets' settings against it; `beers_unit_feature_controls_options`,
`_retired`, `_highs` and `beers_feature_controls_cli` test the mechanism;
`beers_feature_controls_cli` also compares the error lines the `-o` and
`-P` rows of the command-line table quote, and the seven `mip_` options the
`-o` row lists, with what the solver prints.

| Option | Type | Default | `literature` | Replaces | Gate | Verdict | Meaning |
|---|---|---|---|---|---|---|---|
| `bilevel_lambda_probing` | bool | on | off | `HBS_LAMBDA_PROBE` | default path, pair models, tree nodes only (not heuristic searches, not sub-MIPs) | **POSITIVE**: a dual side that propagation refutes pins its pair, so the tree loses nodes under `-r lp-lp`, mostly on the lift family and on multidimensional and knapsack interdiction (OR, interKP); on the other families it is neutral. The removed nodes are cheap ones and the simplex work stays, so the gain is their per-node overhead; the work gates keep the probe's cost small where it pins nothing. Gate variants: [measured_negatives.md](measured_negatives.md#λ-probe-gates-no-yield-gate-clock-based-gates) | Probes, at tree nodes, the dual side of the pairs the node LP violates by propagation alone, and pins the pair where that side is refuted. At every tree-node evaluation with an optimal node LP, the dual-side child of every pair the LP violates (primal member slack, dual member nonzero, both sides still open in the node) is probed by DOMAIN PROPAGATION alone: `lambda_i <= 0`, propagate, undo. A probe proved infeasible means every point the node admits has `lambda_i > 0`, so the pair's primal member is pinned node-locally (the pair branching's primal-tight child) and the node is re-evaluated; a domain left infeasible is pruned as bound-exceeding (the local bounds are cutoff-conditional). Pins are applied after the pass's last probe; the re-evaluation does not observe the parent's branching inferences again. Fixed cost controls, each only skipping or stopping probes: tier-1 read-only row check (`VariableDomain::upperBoundChangeInfeasible`); one propagation round per probe, continued to the fixpoint while deep probing pays (decayed deep work per deep refutation at most **8** mean node LPs, decay 0.9998 per deep probe) or is cheap (all deep work so far below **10 %** of the node LPs' work); every 16th evaluation may spend 1.5 node LPs to keep measuring; skip a child of the last fully probed node when no pair dual column changed; yield gate: once the decayed pins/probe falls below **0.01** after **20000** probes while the probe's work exceeds **5 %** of the node LPs' work, probe only every 16th evaluation, an interval that doubles after every gated probe that pins nothing (cap **256**) and returns to 16 on any pin (a gated evaluation probes at most **256** candidates, a window that rotates through the pairs from one gated evaluation to the next) -- the back-off takes most of the probe's time out of instances where it pins nothing and leaves every instance on which the gate never closes unchanged bit for bit ([measured_negatives.md](measured_negatives.md#λ-probe-gates-no-yield-gate-clock-based-gates)). Every gate counts deterministic WORK, never the clock: probe work is `VariableDomain::getScanWork` (the row entries propagation touches: matrix entries of activity updates, application and undo, plus the entries of every row and cut `propagate()` scans, with each complementarity pair examined weighted as 7 entries) plus one unit per pair scanned, node-LP work is simplex synthetic ticks x **0.4** (`LambdaProbeWorker::kWorkPerTick`: the median over the deep-gate study's 13 probe cells of probe work per wall second over native node-LP ticks per wall second). Runs reproduce from the seed: 3 runs of the 36 dev-set runs identical in every probe counter, node count and LP iteration. Soundness: DebugSol-validated with root heuristics off (pins made while the debug solution is live, none excluding it), with a temporary sabotage pin confirming the check fires |
| `bilevel_presolve_upper_level` | bool | on | – | `HBS_UL_PRESOLVE`, `HBS_UL_FBBT` | default path | **not measured in isolation**: a master switch; the layer is covered only by the presolve ablation of the paper baseline | Master switch for the leader (upper-level) presolve; off skips every rule of it. Master gate of the upper-level presolve (`ul_presolve.h`); `=0` early-returns before any rule |
| `bilevel_presolve_lower_level` | bool | on | – | `HBS_LL_PRESOLVE` | default path | **POSITIVE** through its rules: the payoff is recorded per rule, the largest in `bilevel_ll_dominated_bounds` | Master switch for the follower (lower-level) presolve: duality fixing, dead rows, elastic chains, dominated bounds and empty follower rows. Master gate of the whole C1 lower-level presolve (`ll_presolve.h`); `=0` early-returns before any rule. |
| `bilevel_ll_duality_fixing` | bool | on | – | `HBS_LL_DUALITY_FIX` | default path (sub-gate of `bilevel_presolve_lower_level`) | **not measured in isolation** | Fixes follower variables whose dual sign is forced by follower optimality. LL duality fixing (`duality_fixing` in `ll_presolve.h`) |
| `bilevel_ll_dead_rows` | bool | on | – | `HBS_LL_DEADROWS` | default path (sub-gate of `bilevel_presolve_lower_level`) | **not measured in isolation** | Follower presolve rule: interval bound propagation on the follower rows, which finds dead rows (their dual is fixed to zero), forced rows (made equalities) and follower bounds that can never be active (their dual is fixed to zero). LL FBBT rows/bounds rule (`fbbt_rows_and_bounds` in `ll_presolve.h`) |
| `bilevel_ll_elastic_chain` | bool | on | – | `HBS_LL_ELASTIC` | default path (sub-gate of `bilevel_presolve_lower_level`) | **not measured in isolation** | Follower presolve rule: interval propagation over the stationarity rows pins follower duals along elastic chains of follower rows (a dual pinned to zero drops its pair, a dual pinned positive makes its row an equality). LL elastic-chain rule (`elastic_chain` in `ll_presolve.h`) |
| `bilevel_ll_dominated_bounds` | bool | on | – | `HBS_LL_DOMBOUND` | default path (sub-gate of `bilevel_presolve_lower_level`) | **POSITIVE**, one of the largest single wins: a follower bound that one follower row implies over the whole leader box needs no pair, so the model loses that pair's branching and propagation. Most of the gain is the upper-bound side; the lower-bound side adds an instance. Rule: [ll_presolve_spec.md](ll_presolve_spec.md) | Drops the complementarity pair of a follower bound that a single follower row already implies over the whole leader box. LL presolve rule **C1.d**: a follower bound -- **either side** -- that a SINGLETON lower-level row already implies over the whole leader box needs no complementarity pair. The bound stays in the primal; its multiplier column is pinned to 0 so `add_complementarity_pairs`' `ub <= 1e-8` guard skips the pair. LL inequality rows are `<=`-normalized, so ONE row shape covers both: with `a*y_j + C_r x <= rhs` and `t_hi` the largest `rhs - C_r x` over the leader box, `a > 0` gives the weakest implied ub `t_hi/a` (dominated when `t_hi/a <= ub_j`) and `a < 0` gives the weakest implied lb, at the **same** extreme `t_hi` (dominated when `t_hi/a >= lb_j`) -- the flip in the division and the flip in which extreme is the worst case cancel. Soundness is a DUAL SHIFT, not "never active": whenever the bound is active the witness row `r` is tight, and `lambda_r' = lambda_r + mu_ub_j/a` (ub side) or `lambda_r' = lambda_r - mu_lb_j/a` (lb side), multiplier `:= 0`, is an equally optimal dual -- magnitude `mu/|a|` on both sides, and the sign of `a` is what keeps `lambda' >= 0`. So the model keeps ONE representative and discards the others (greedy replays the same dual shift on its own duals and PADM adopts the model's dual column bounds, which aligns both heuristics with it; both cover both sides). A witness row is a singleton in `y`, so it serves at most one variable and, by the sign of `a`, one SIDE of it; the two shifts can never compete for the same `lambda`. Committed LAST of the mutations that can pin a witness lambda to 0, in `apply_dominated`; a witness whose lambda has since been pinned to 0 can absorb nothing and is skipped. The lb side additionally refuses any pin whose witness ub is only representative-valid, because the ub side's `absorption_certified` needs the OPPOSITE sign there and is not a mirror (structurally unreachable: the closed form declines every `a < 0` row). Reported on the `Dominated bnds` line of the lower-level presolve block as `N (lb X, ub Y)` (full rule: `ll_presolve.h`, `dominated_bounds` / `apply_dominated`) |
| `bilevel_ll_empty_d_rows` | bool | on | – | `HBS_LL_EMPTY_D` | default path (sub-gate of `bilevel_presolve_lower_level`) | **not measured in isolation**: the rule is purely structural (no FBBT, no tolerance, no LP) and fires on many links of large instances; node counts move, objectives do not. Rule: [ll_presolve_spec.md](ll_presolve_spec.md#c1e-empty-d-rows-bilevel_ll_empty_d_rows) | Fixes the dual of a follower row without follower variables to zero, so the row needs no complementarity pair. LL presolve rule **C1.e**: a lower-level row whose follower block is EMPTY (`D_p == 0`, i.e. the row reads `C_p x <=/= b_p` and constrains the leader only) has a provably removable multiplier, committed as `lambda_p := [0, 0]` in `apply_dual_side`. Three facts, none of them a tolerance: (i) `lambda_p` occurs in NO stationarity row, since its coefficient in column `j` is `-D_pj == 0`; (ii) its contribution to the strong-duality row is identically zero -- the base form carries `-b_p*lambda_p` and the SD link carries `z_p = lambda_p*(C_p x)`, together `-lambda_p*s_p`, which complementarity forces to 0 (inequality) or which vanishes identically (equality, `s_p == 0`); (iii) the follower dual objective term is `lambda_p*s_p >= 0`, so zeroing it weakly improves the minimised dual while preserving dual feasibility. Follower optimality is certified by the EXISTENCE of a valid multiplier vector, so no bilevel-feasible `(x, y)` is discarded. **BOTH bounds** are committed, not just the ub: an LL equality row's dual column is FREE, and a ub-only pin would leave `[-inf, 0]`, asserting `lambda_p <= 0`. The ROW ITSELF STAYS ENFORCED -- it constrains `x`, and re-tagging it as a leader row would shift `ul_num_primal_constraints` and every index keyed off the UL/LL split. Lands with the dead rows, i.e. BEFORE C1.d, because it is a pin SOURCE (a witness lambda pinned to 0 can absorb no mu); it can never collide with a C1.d witness anyway, since a witness is a singleton in the follower columns and an empty-D row is not. Side effect: the link's lambda box is the single point [0, 0], so the SD template folds it away (a zero term) at install and at the root instead of estimating it, and it cannot veto coverage. Reported on the `Empty-D rows` line of the lower-level presolve block (`ll_presolve.h`, commit in `apply_dual_side`) |
| `bilevel_derived_dual_bounds` | bool | on | – | `HBS_LAMBDA_DERIVED` | default path | **not measured in isolation**: the closed-form bounds are load-bearing (on the declared-binary class the exact strong-duality rows need them), but the option off has no measurement of its own; the soundness guard that declines unproven bounds changes no solved status ([measured_negatives.md](measured_negatives.md#neutral-censuses-behind-two-presolve-defaults)) | Derives closed-form upper bounds on the duals of follower rows with a single follower entry that are coupled to the leader, and applies them to every model. `derive_and_apply_lambda_bounds` (closed-form λ upper bounds), for every model alike. The exact strong-duality rows keep the pairs, so the option is not forced on under them: with the option off they are built from the remaining dual boxes (the reachability bound on a gated network) or not at all. On the declared-binary class under `-r mip-lp` no other source bounds the linked duals, so the option off also removes the exact rows there: an ablation of this option under `-r mip-lp` switches both features off |
| `bilevel_strategy_value_cuts` | bool | off | off | `HBS_STRATEGY_CUTS` | `on` only; fires only where the gated-network fingerprint matches (network-interdiction/inter-fire: `tree-*` and `rndgraph-*`) | **NEGATIVE** as a default: on the network-interdiction instances where it fires, the exact strong-duality rows (`bilevel_sd_exact_row`) reach about the same root bound after separation without these cuts, so they only add rows and time; they raise the root bound only under the pair formulation. Evidence: [measured_negatives.md](measured_negatives.md#strategy-value-root-cuts-as-a-default) | Adds value-function cuts at the root on gated-network instances (network interdiction); off by default. Strategy-value root cuts (`strategy_cuts.h`, `KktReformulation::add_strategy_value_root_cuts`): value-function minorants separated by exact tree DP, Kelley closure capped at `min(30, max(5, 0.1*TL))` s, added as model rows before the MIP presolve. `on` switches them on; detection is a no-op on non-matching families |
| `bilevel_sd_exact_row` | bool | on | off | `HBS_SD_EXACT` | default path; fires where the linking leader columns are binary (declared under `-r mip-lp`, or implied by the structural certificate in either relaxation) and every linked follower dual has a finite box | **POSITIVE** where it fires: at a binary leader the McCormick rows give strong duality exactly, so the tree branches on integer columns and on pairs only where tolerances leave one violated; the gain is under `-r mip-lp` on the declared-binary class, and `-r lp-lp` is unchanged. Forms tried: [measured_negatives.md](measured_negatives.md#exact-strong-duality-rows-forms-tried); where the rows lose: [measured_negatives.md](measured_negatives.md#exact-strong-duality-rows-the-option-off-and-the-cost-per-node) | Adds exact strong-duality rows, one McCormick row per product, where the linking leader columns are binary and the duals they multiply have finite bounds. One builder (`KktModel::enable_sd_exact_mode`) adds them when every linking leader column is binary, declared (an integer column with a box inside `[0,1]`, under `-r mip-lp`) or implied by a structural certificate in either relaxation, and every follower dual they multiply has a finite box from the model's dual columns and the dual-bound oracle; the binarity sources, the certificate with its counterexamples and the dual-box sources are in [sd_capacity_bound.md](sd_capacity_bound.md#why-the-sd-exact-gates-are-what-they-are). With `bilevel_derived_dual_bounds=off` the closed form is not registered, for every model alike, and the rows are built from the remaining boxes or not at all. On the declared-binary class no other source bounds the linked duals, so there `bilevel_derived_dual_bounds=off` also switches the exact rows off (the log reads `[sd-exact] not built: ... (bilevel_derived_dual_bounds=off: no closed form)`): an ablation of that option under `-r mip-lp` measures both features at once. On the gated networks the reachability bound carries the rows alone. **The rows**: each product `lambda_p * x_j` gets one column and one McCormick row, exact at binary `x_j` ([sd_capacity_bound.md](sd_capacity_bound.md#exact-sd-row-validity)). The rows are built only when every product qualifies (a mixed row is not built: no instance of the collection has one; it would need the root block for the linearized rest, a narrower meaning of the mark below and pair branching on the rest, not only another gate) and not when no product would be built (every linked dual has the box `[0,0]`). **What else changes: only the root strong-duality block**, which the rows replace. The complementarity pairs stay registered in every case, and everything that works on pairs works as on any pair model (complementarity presolve and propagation, probing, pair restarts, complementarity cuts, the pair heuristics). The dual vertex search walks with the integer columns fixed at its start point's rounded values (`DualVertexSearch::build`), so it runs on these models in both relaxations. The model is marked (`BilevelAnnotations::sd_exact_rows`), and under that mark the generic MIP separators and the stock primal heuristics, which a pair model switches off, run as well; a sub-MIP of such a model inherits the mark and runs without the generic separators (its budget counts LP iterations, not separation work). The tree branches on integer columns before pairs (`NodeSearch::branch`); at a binary leader the rows give strong duality and with it complementary slackness, so a pair is branched on only where tolerances leave one violated. On the gated-network class the lazy capacity cuts (`bilevel_sd_capacity_bounds`) tighten the McCormick rows from the incumbent. The run prints `Detected implied-binary leader with bounded follower duals: adding the exact strong-duality rows (N linking vars, P products, complementarity kept)`, or the same line with `declared-binary`. Under `-r mip-lp` the Beers heuristics (completion, rounding, dual vertex search, root and node PADM, user heuristics) run with integer leader columns too, in either arm, each keeping those columns integral. A user point must have the width of the built model, product columns included; a point of another width is declined with a message. No cap is put on a finite dual bound: the largest one seen on the benchmark class is 9e3. **Forms measured against this one:** a separate builder for the structural case that drops the pairs (pairs switch the generic separators and the stock heuristics off, which the mark prevents) and runs the stock integer tree, at `-j >= 2` the barrier loop; and two McCormick rows per product for the declared case. Both are in [measured_negatives.md](measured_negatives.md), "Exact strong-duality rows: forms tried". The proof that the capacity cuts compose with presolve and the tree is stated for the model without the pair conditions; [sd_capacity_bound.md](sd_capacity_bound.md#the-rows-next-to-the-pairs) carries it over to the model with its pairs. **Measured** (with the heuristics and the dual vertex search off on these models): on the declared-binary class under `-r mip-lp` the rows solve instances that the option off does not and lose none, while `interKP-500-100-2-4` stays slower than with the option off; on the `rndgraph` networks the pair tree costs work per node, because it calls the separators at more nodes, not tree size, and node separation in the tree is not limited in this mode; models outside both classes run unchanged. The forms measured against this one and the option off, with their numbers: [measured_negatives.md](measured_negatives.md#exact-strong-duality-rows-forms-tried), [measured_negatives.md](measured_negatives.md#exact-strong-duality-rows-the-option-off-and-the-cost-per-node) |
| `bilevel_sd_capacity_bounds` | bool | on | – | `HBS_SD_CAPBOUND_LAZY` | default path; needs the exact strong-duality rows on a gated network that is the whole lower level, a zero-sum objective without leader-own terms, and capacity rows with one complemented product and dual lower bound 0 (`publish_capbound_links`); binarity may be declared or implied | **POSITIVE** on its family: on the `rndgraph-50/80` networks the incumbent-derived bound tightens the McCormick rows that the static reachability bound leaves inert, and runs that time out without it close. Proof: [sd_capacity_bound.md](sd_capacity_bound.md) | Tightens the exact strong-duality rows from the incumbent on gated networks, lazily, as better incumbents arrive. Lazy capacity-bound tightening of the exact-SD McCormick rows (`SdCapBoundCuts`). The reachability bound `M_v = W(R(v))` is the whole connected component on these (symmetric) graphs, large enough that the block is INERT: concealing one unit of `h_v` costs the leader `1/M_v` of budget, so the block is vacuous whenever `sum_v 1/M_v <= Phi` ([sd_capacity_bound.md](sd_capacity_bound.md#why-the-static-reachability-bound-is-vacuous)). The follower dual's flow structure gives the sharper `h_v <= w_v + phi(y)*max(outdeg(v)/Lambda, 1)`; substituting an incumbent Z makes it OPTIMALITY-valid (holds wherever `phi(y) <= Z`, hence at every optimum). Applied lazily because no incumbent exists at build time: the separator re-derives `M'(Z)` whenever `mipdata.upper_bound` improves — the incumbent the existing heuristic stack already produces — and emits a strictly stronger row, never mutating the installed one. Links are remapped through presolve (`BranchAndBoundData::remapCapBoundLinks`), so presolve and restarts stay ON. Where links are published, the capacity-cut guard switches off the presolve reductions and the symmetry handling that the proof does not cover, and also the C5 pair release (`bilevel_presolve_compl_redundancy`); the per-feature list is in [sd_capacity_bound.md](sd_capacity_bound.md). Declines when the leader objective carries its own `cu` terms (the MIP objective is then not a pure multiple of `phi`) |
| `bilevel_follower_unboundedness_check` | bool | on | – | `--check-follower-unboundedness`, `--no-check-follower-unboundedness` | default path (independent of the lower-level presolve) | -- | Checks before the KKT model is built whether the follower can be unbounded, and reports Infeasible when an improving follower direction is certified. Theorem 4.6 recession rule within lower-level presolve, after upper-level presolve and before follower reductions and KKT construction. The `--no-` flag disables it; when both flags are given, the last one wins. The C++ library defaults to on; `setOptionValue("bilevel_follower_unboundedness_check", false)` disables it. Uses original follower rows/bounds only. Bypasses fully boxed followers and exactly zero direction-box objective. A certified improving direction reports Infeasible (exit 2); otherwise follower presolve continues. Included in the lower-level report/timing. It uses none of the presolve's structures and runs on its own option alone; with the reductions off the report row reads `Reductions off (bilevel_presolve_lower_level)`. See [follower_unboundedness.md](follower_unboundedness.md) |
| `bilevel_greedy` | bool | on | off | `HBS_GREEDY` | default path | **POSITIVE**: the completion builds bilevel-feasible points by construction at the root, which gives the tree an early cutoff; it solves instances the solver without it does not and loses none. Design: [heuristics.md](heuristics.md), the completion | The greedy follower completion at the root, which builds bilevel-feasible points by construction. The greedy follower-completion heuristic (`bilevel_greedy.h`) |
| `bilevel_rounding` | bool | on | off | `HBS_ROUND` | default path; needs `bilevel_root_heuristics` and `bilevel_greedy` | **not measured in isolation** | Side-fixes and polishes each greedy root candidate; it has no effect with greedy off. The LP-point rounding heuristic (`bilevel_rounding.h`): side-fix and polish of each greedy root candidate. It polishes nothing else, so with greedy off (or all root heuristics off) it has no effect |
| `bilevel_padm_node` | bool | on | – | `HBS_PADM_NODE` | default path | **POSITIVE**: runs from tree-node LP points improve the incumbent beyond root PADM, mostly on the xuLarge family; the gain needs the root improvement rounds, because node runs cannot act before their first cadence point. Variants: [measured_negatives.md](measured_negatives.md#node-padm-cadence-variants-and-node-runs-without-root-improvement-rounds) | Re-runs PADM from tree-node LP points, at every 50th evaluated open node by default. Node-level PADM: re-run on the persistent instance from the LP point the fork publishes every K-th evaluated open node, K = `bilevel_padm_node_frequency` (default 50, "HiGHS options added by the fork"). Budgets: the heuristic ledger's admission per run ([heuristics.md](heuristics.md#the-heuristic-ledger)), 20-iteration cap per run, exponential backoff (x2, max 64) after two consecutive non-improving runs. The objective cut is pinned to the incumbent so every accepted point improves. Node runs cannot act before their first cadence point, so the early tree depends on the root run's cutoff; the cadence variants measured are in [measured_negatives.md](measured_negatives.md#node-padm-cadence-variants-and-node-runs-without-root-improvement-rounds). Independent of `bilevel_padm_root` |
| `bilevel_padm_lanes` | bool | on | off | `HBS_PADM_LANES` | root portfolio pass, `-j >= 2`; root PADM on; the test hook `BEERS_TEST_PADM_LANES_SEQUENTIAL=1` runs the two lanes one after the other at any `-j` | **POSITIVE** at the root: cold twins with the dual seed or the scale-aware penalty reach basins the greedy-seeded chain does not, so they add root optima, lose none and leave the chain's own rows unchanged; there is no whole-set measurement. Design and measurements: [heuristics.md](heuristics.md#padm-twin-lanes) | Runs extra cold PADM lanes at the root beside the main heuristic chain: one at `-j 2`, two from `-j 3`. `padm-dual-first` (table "PADM (dual seed)": seeds the root duals, so the alternation opens on the primal block, at the low opening penalty) at `-j >= 2`, plus `padm-scale-aware` (table "PADM (penalty)": primal seed, scale-aware opening penalty) at `-j >= 3`, each a cold run on its own instance from the root LP point, without the greedy warm start or its objective cut. Their candidates follow the chain's in a fixed order, so an objective tie goes to the chain; when the best lane point beats the chain's own source, the seeded DVS walks once more from it (row `dvs-lane`, "DVS (lane)"). The lanes never write chain state and leave the chain's engines, order and budget rules unchanged; the chain's outcome can still move under lane contention. Skip reasons print under `-V` (`[padm-lanes] skipped: ...`), as does one line per lane at the join. Mechanism and measurements: [heuristics.md](heuristics.md#padm-twin-lanes), "PADM twin lanes"; a lane's work budget, its block-solve clamp and its wall cap (`kLaneWallFactor`): [determinism.md](determinism.md#auxiliary-lp-stops-and-budget-sizing) |
| `bilevel_root_heuristics` | bool | on | – | `--no-builtin-root-heur` | default path | -- | Master switch for every built-in root heuristic; user heuristics and the MIP solver's own heuristics are not affected. `bilevel_root_heuristics=off`: switches off every built-in bilevel ROOT heuristic -- the root pass engines (completion + polish, DVS root-LP, PADM root, alternate-seed pass, PADM lanes, DVS seeded), the separation-round completion lane, the end-of-root re-run, DVS no-point, and the MIP side's complementarity RINS and root λ-overlay (the MIP side reads the same option). No engine instance is built. Untouched: upstream HiGHS heuristics, node PADM (builds its instance at its first node run) and node rounding, user heuristics (`Solver::add_heuristic`, see `heuristics.md`). The env knobs still apply on top (AND). Banner row `Root heuristics  built-in off (user and MIP heuristics only)`, printed only when off. ctest `beers_user_heur_*_nobuiltin` checks the reference optima with it. On the MIP side `false` skips the bilevel ROOT heuristics: complementarity RINS (`runComplementarityLnsLadder`) and the root λ-overlay (`rootLambdaOverlayAtHook`); ANDed with `bilevel_clns` / `bilevel_root_dual_overlay`. Set to `false` on the KKT model by `Solver` under `--no-builtin-root-heur`; the driver never writes the `true` value, so a `-o` still wins. The gap-zero λ-overlay in the tree (`NodeSearch`) is not a root heuristic and is unaffected  |
| `bilevel_padm_root` | bool | on | – | `-P`, `HBS_PADM` | default path | -- | Runs the penalty alternating direction method (PADM) at the root, with objective-cut improvement rounds. PADM at the root, with the objective-cut improvement rounds. Off also stops the PADM lanes (they are PADM runs). Node PADM is independent of it: with the root run off, node PADM builds its persistent instance at its first node run. `-P off` sets both this option and `bilevel_padm_node` off, `-P improve` sets both on |
| `bilevel_dvs_seeded` | bool | on | off | `HBS_DVS` | root portfolio pass, last engine before `inject_best` | -- | Dual-vertex search from the best integral root candidate. Seeded dual-vertex search from the best integral root candidate (`dual_vertex_search.{h,cpp}`, `DvsDriver::dvs_root`); skipped when its source is the lane's own point and the lane walked out its neighbourhood. Integer columns (an integer leader under `-r mip-lp`, the binarized linking columns of the exact strong-duality rows) are fixed at the start point's rounded values for the walk (`DualVertexSearch::fix_integers`), so it runs on exact-row models too; a model with an integer column inside the dual block is not supported |
| `bilevel_dvs_root_lp` | bool | on | off | `HBS_DVS_ROOTLP` | root portfolio pass, primary seed only | -- | Dual-vertex search from the root LP point, ahead of PADM where the greedy completion does not open the root chain. Root-LP DVS as an independent lane ahead of PADM where the completion does not open the chain (coupling > 0.10 or greedy-first off); its point competes in `inject_best` and, in hand, shrinks PADM's no-point cap.  Skipped when the root LP took more than 4x the lane cap in effort seconds |
| `bilevel_dvs_no_point` | bool | on | off | `HBS_DVS_NOPOINT` | end of root (kRootDone), no point after both portfolio passes | -- | Dual-vertex search in feasibility mode, once per solve, when no point is in hand. Root-LP DVS once per solve in feasibility mode with start presolve + dual-start IPM |
| `bilevel_dual_cleanup` | bool | on | off | `HBS_LAMBDA_CLEANUP` | default path | **POSITIVE**: canonical duals on degenerate faces make the value-based pair scores independent of the pivot path, which shrinks the trees of pair models. Evidence: [lambda_cleanup.md](lambda_cleanup.md#default-on-the-full-corpus-measurement) | Picks a canonical dual on degenerate node LP faces before pair branching (the λ-cleanup). Canonical dual values for complementarity pair branching. The KKT node LPs are structurally degenerate in the dual block (zero-cost λ columns pinned only by stationarity rows), so the λ values at an LP vertex are pivot-order luck and value-based pair scores inherit that arbitrariness. At every pair-branching node with ≥1 raw-violated pair, a small persistent auxiliary LP (per-search instance, warm basis; float set = the pair dual columns closed over the dual-touching model rows, everything else fixed at the node solution; local-domain bounds; NO cuts) minimizes `Σ w_i·λ_i` with uniform weights (1 per pair with a violated partner, `BEERS_LAMBDA_CLEANUP_NONCAND_W` on pairs whose raw dual is already zero; uniform beat the true gap `w_i = \|partner value\|` under both ranks, [lambda_cleanup.md](lambda_cleanup.md#uniform-vs-gap-weighting)). Between calls only the changed bounds, costs and row sides go to the persistent LP, through the LP interface's set-form edits on every backend; each solve is still the backend's full solve with its final status checks. Cleaned duals re-rank the UNCHANGED raw candidate set under branching rule 0 only (the LP itself runs at every pair-branching node regardless of rule, feeding the prune and incumbent paths; all-zero cleaned duals fall back to the raw ranking); a gap-zero optimum with integral, primal-feasible node LP triggers an incumbent attempt with the cleaned overlay (independently re-certified by `addIncumbent`), and the node is pruned only once the certified cutoff has moved to the node's proven LP bound (dual-feasible LP and `objective ≥ upper limit`). Cleaned values are never written into the LP solution, pseudocosts, or domains; branching points stay raw. Structure guard: refuses (stays inert, counted) if the row closure escapes the dual block beyond `max(2·#duals, #cols/2)` columns. When the closure carries no fixed (node-valued) entries the system is the exact dual-completion system of the subtree, and a cold-solve-proven infeasible cleanup LP prunes the node as bound-exceeding; with mixed rows present (the rows of the default root SD block, `bilevel_sd_root_block`), an infeasible full system triggers a second cold probe with the mixed rows freed — infeasibility of the pure-dual subset alone is inherited by every subtree completion, so the prune survives the static SD block — the local dual bounds include cutoff-conditional tightenings, so the claim is "nothing better than the cutoff below here", never plain infeasibility (typical source: dual-bound tightenings the node LP never saw; FBBT cannot refute the row system). Cleanup rows are relaxed by feastol both sides (the node point satisfies them only to tolerance); a failed warm solve is retried once from a cold basis before falling back, except a warm solve stopped by its iteration or time limit, which falls back at once and is a futile call: after k consecutive futile calls (k <= 10) the next 2^k - 1 calls skip the LP (unclamped tree workers only; an Optimal solve resets the streak, a restart resets streak and skips). One `[lambda-cleanup]` stats line at end of solve, gated on `BEERS_LAMBDA_CLEANUP_STATS` (calls, LP iters, time, cold retries, fallbacks incl. infeas/iterlim/timelim breakdown, backoff skips, refused, infeasibility prunes, gap-zero nodes, incumbent attempts/accepted, picks changed, pairs zeroed/violated, and the user-solution dual repair block: attempts, within-tolerance, accepted, over-tolerance, LP failures, max residual) **The clean-up structure is built whenever the clean-up, the root lambda overlay (`bilevel_root_dual_overlay`) or the user-solution dual repair (`bilevel_user_solution_dual_repair`) is on**; this option gates only the clean-up at branching (and its stats line) |
| `bilevel_clns` | bool | on | off | `HBS_CLNS` | top of `runRootHeuristicsPass`, root only, before the first node, not in sub-MIPs | -- | Complementarity RINS: pins the pairs that the incumbent and the root LP point decide alike and searches the rest. Complementarity RINS (`HighsPrimalHeuristics::complementarityLns`, `beers/bnb/RootPrimal.cpp`): pin the pairs both the incumbent and the root LP decide on the same single side, search the restricted pair tree with `NodeSearch` in heuristic mode; a rung stops after 100 nodes without an improving publish |
| `bilevel_root_dual_overlay` | bool | on | off | `HBS_ROOT_OVERLAY` | first-root-LP call point (only after a root LP of >= 4 effort s, see `heuristics.md`) and end-of-root call point (only without an incumbent), not in sub-MIPs | -- | Cleans the duals of the root LP point and offers the result as an incumbent before the root heuristics run. Lambda overlay (`LambdaCleanup::run`, global domain) on the root LP point before the root heuristics, published via `addIncumbent`; its cleanup LP is tick-clamped at 0.02 x the root LP's ticks (floor 2e6), its certification repair at 5x that.  An incumbent at the root bound skips the whole bilevel root portfolio. Needs the clean-up structure, which it builds itself (it does not need `bilevel_dual_cleanup` on) |
| `bilevel_node_cut_globalization` | bool | on | – | `HIGHS_COMPL_GLOBALIZE` | `-C node`/`both` — every read is behind `!atRoot` | **NEGATIVE** with node separation on: the pooled global variants feed a self-amplifying node-cut cascade that slows the tree, worst on plusBCPIns and 2AP05. The default `-C root` never enters the node pass, so the option changes nothing there. Evidence: [measured_negatives.md](measured_negatives.md#node-complementarity-cuts-their-globalization-and-root-bound-product-cuts) | Shifted-apex globalization of node cuts: derive a globally valid variant of each node cut (same basis, apex moved to globally valid bounds) and add it to the global cut pool, only for node cuts the selection accepts (keeps pooling aligned with most-violated-pair targeting; the knob's value 2). There is no mode that pools the variant of every built candidate |
| `bilevel_bound_product_cuts` | bool | on | – | `HIGHS_COMPL_BPC` | `-C node`/`both` — **`emitBoundProductCuts` returns unconditionally at the root** (`ComplementarityCuts.cpp`), so this cannot change anything on the default | **not measured in isolation** where it acts, in the node lane under `-C node` / `both`; at the root the cuts are **NEGATIVE** (separated on many instances, no change of solved status or time), so the root never separates them. Evidence: [measured_negatives.md](measured_negatives.md#node-complementarity-cuts-their-globalization-and-root-bound-product-cuts) | Bound-product cuts are never separated at the root, so under the default `-C root` this option changes nothing; it acts only under `-C node` or `-C both`. The root skip is `if (ctx.atRoot) return;` at the start of `emitBoundProductCuts` (`ComplementarityCuts.cpp`). Bound-product cuts s/s̄ + λ/λ̄ ≤ 1 for violated pairs whose BOTH sides carry finite globally valid upper bounds (dynamic: redcost tightening flips λ bounds finite on incumbents). Row pairs expand the residual through the row. Re-emitted per pair only on >1% bound improvement. Pooling follows the globalization regime decision (buffered while probing, dropped when disabled — the ungated variant re-created the general* churn, [intersection_cuts.md](intersection_cuts.md#bound-product-cuts-follow-the-globalization-regime)); with `bilevel_node_cut_globalization=off` pools directly |
| `bilevel_sd_root_block` | bool | on | – | `HBS_SD_AGGREGATE_ROWS` | default path | **POSITIVE**, the default strong-duality design: the dual-aggregated rows beat aggregation mode 1 on every measured aggregate. Design: [sd_aggregation.md](sd_aggregation.md) | Adds the strong-duality aggregate rows at the root (the default root strong-duality block). `addSdRootAggregateModelRows` (`SdRootAggregate.cpp`) |
| `bilevel_sd_root_corners` | bool | on | – | `HBS_SD_AGGREGATE_CORNERS` | default path | **POSITIVE**: the corner families tighten the root block where it builds; the dual row alone, without corners, solves as many but loses the time gain. Design: [sd_aggregation.md](sd_aggregation.md#why-the-corners-are-needed-and-why-these) | Adds the regime corner rows to the root strong-duality block. Regime corner rows in the SD root block (`SdRootAggregate.cpp`) |
| `bilevel_sd_root_ef` | bool | on | off | `HBS_SD_AGGREGATE_EF` | default path, SD root block built and not a single-facet projection | **not measured in isolation**: it exists for the literature-only comparison arm | Solves an extended formulation for the aggregated strong-duality row; off keeps the corner rows only. `0` delivers the regime CORNER rows only: neither the block's first root LP nor the extended formulation is solved, so there is no aggregated (dual-optimal α) row, no test, no root-basis seed and no second heuristic seed. The root block row reads `EF off (bilevel_sd_root_ef=off), corners only` |
| `bilevel_plain_optimum_seed` | bool | on | – | `HBS_SD_DUAL_SEED` | SD root block on and its EF row on (the seed is the plain LP: the presolved model without the corner rows and the aggregated row) | **not measured in isolation**: the point matters where the root vertex misleads the heuristics (Meaning) | The optimum of the plain LP (the presolved model without the corner rows and the aggregated row) is stored as a second root seed. Which optimal vertex of the root LP is returned depends on the pivot path; the plain LP's optimum does not, and on multidimensional knapsack interdiction under `lp-lp` greedy and PADM from it find the optimum at the root where the root vertex does not. It exists only where an aggregated row was appended, and costs one extra LP there, solved like the first LP; greedy and PADM re-run from it and the better objective is kept. With `bilevel_sd_root_ef=off` there is no seed |
| `bilevel_user_solution_dual_repair` | bool | on | off | `HBS_USERSOL_DUAL_REPAIR` | a heuristic point fails certification only in its dual block; the dual clean-up structure exists (built whenever the clean-up, the root overlay or this repair is on) | -- | Re-derives the duals of a heuristic point that was rejected only for its dual part, at its fixed primal part, and certifies the point again. The duals of a rejected user solution are re-derived at its fixed primal part (`LambdaCleanup::repairAtFixedPrimal`) and the point is certified again; off reports the rejection as `disabled`. The literature preset sets it off |
| `bilevel_leverage_branching` | bool | on | – | `HBS_BRANCH_LEVERAGE_MAX` | default path; needs `bilevel_root_probing` | **POSITIVE**: promoting the pairs whose split the root probe found decisive lets an FBBT cascade close trees that the violated-pair loop does not reach (mushroom-best); elsewhere it moves few trees and changes no solved status. Design: [compl_probe.md](compl_probe.md#leverage-promoted-branching-candidates); the gate: [measured_negatives.md](measured_negatives.md#leverage-promoted-branching-the-gate-at-01-of-the-root-gap) | Lets the tree branch first on pairs the node LP satisfies but whose split the root probe found to have high leverage. **Leverage-promoted branching candidates.** `NodeSearch::complementarityBranch` only offers pairs the node LP VIOLATES, but on a KKT model the highest-value dichotomy is routinely one the LP satisfies (its dual sits at 0 there) while its dual-zero child unlocks a mass FBBT cascade. `complementarityRootProbe` already evaluates both sides of every pair, so it publishes those whose two-sided value `min(zA, zB)` reaches `rootLP + _FRAC * root_gap`, best first, capped at 8 (`kLeverageMax`); the search branches on the first still open in a node. `bilevel_leverage_branching=off` disables it. PRIORITY only -- both children must still strictly tighten the domain, and the promotion only reorders a decision the ordinary loop already made. **`_FRAC` is 0.3, not 0.1**: at 0.1 a single marginally qualifying pair made `lseu-0.900000` much slower, and the gate moved many more instances; the harmful pair drops out between 0.1 and 0.2 while both useful pairs survive to 0.5 ([measured_negatives.md](measured_negatives.md#leverage-promoted-branching-the-gate-at-01-of-the-root-gap)). Ranking by the ONE-SIDED degradation was measured and does NOT work: it promotes the wrong pairs on mushroom and the tree stays as large as without the promotion. Mechanism and safety argument: `compl_probe.md`. At most 8 pairs are promoted (`kLeverageMax`, a constant); the gate fraction `_FRAC` is the environment variable `BEERS_BRANCH_LEVERAGE_FRAC` (its own row). |
| `bilevel_root_probing` | bool | on | off | `HIGHS_COMPL_PROBE` | default path | **POSITIVE**: on interdiction the cutoff-driven probe decides pair sides the root LP leaves open, which closes root gaps (LP-backed probing closes interKP at the root given an optimal start) and makes the solve faster; it loses a few bound races through root-pin tree steering, and it cannot act where the bound sits at 0. Design: [compl_probe.md](compl_probe.md) | Probing on complementarity pairs against the cutoff, on a private domain copy under temporarily applied unfiltered reduced-cost caps: force one side, propagate, optionally re-solve a private LP copy (seeded from the root LP with its cuts) with the cutoff as objective limit; a refuted side applies the opposite side globally. On = column-pair and row-pin decisions, LP-backed (the bits 1 = column pairs, 2 = row pins and 4 = LP-backed of the probe, all set); there is no setting for a subset. With the probe off its reduced-cost fixing and leverage branching do not run either. Passes run only while the tree is empty: initial root processing (one per incumbent improvement found there) and post-restart. LP-backed probing gives CPLEX-parity root closure on interKP (1 node with optimal start; N+1 nodes otherwise). On the tree/rndgraph family, whose root bound is tied at 0, probing cannot act: with the bound at 0 the cutoff refutes nothing |
| `bilevel_compl_propagation` | mask 0-7 | 5 | 0 | `HIGHS_COMPL_PROP` | default path | **not measured in isolation**: the default 5 has no whole-set measurement; mask 7 churns on `general20-20-10-20-20-4` and is not recommended ([intersection_cuts.md](intersection_cuts.md#52-per-node-propagation)) | Pair propagation rules, each a separate propagator and so kept as the bits of a mask (any value 0-7): 1 = primal positive → dual 0, 2 = slack positive → dual 0, 4 = dual positive → pin row active; `0` = off. Pairwise masks (3, 5, 6) are sound with scale-aware margins; mask 7 not recommended (churns on general20-20-10-20-20-4) |
| `bilevel_reduced_cost_tightening` | mask 0-3 | 3 | 0 | `HIGHS_COMPL_REDCOST`, `HBS_PROBE_REDCOST` | default path | **not measured in isolation**: the default 3 has no whole-set sweep; the off arm runs only inside the literature baseline bundle | Cutoff-driven reduced-cost bound tightening for pair members, a mask of its two parts: 1 = at the root (the root replay of global bounds on each new incumbent, and the root probe's reduced-cost fixing from its side optima), 2 = at the nodes (local domain). `0` = off; 3 = both (default). Bit 1 also covers the root probe's reduced-cost fixing (which `HIGHS_COMPL_REDCOST` did not), so `0` and `2` also switch the probe's fixing off. *Weak* inf→finite flips are always rejected (accepting them cost dense propagation at every node for no pruning) |
| `bilevel_pair_restarts` | bool | on | off | `HBS_PAIR_RESTART` | pure-pair model (no integer columns, complementarity pairs present -- every curated instance under `-r lp-lp` unless `bilevel_sd_exact_row` binarized the linking leader columns); serial tree only (the async tree, default at `-j >= 2`, skips it, its single-worker pre-phase included; enabling it there measured mixed, [measured_negatives.md](measured_negatives.md)) | **POSITIVE**, small: it fires only after a large tree improvement, on a few time-limit instances, and there the restarted root's probe decides more sides under the new cutoff and the dual bound improves; every other tree is unchanged. A smaller gap share fires more often and hurts solved instances. Evidence: [restart_policy.md](restart_policy.md#pure-pair-models-restart-only-on-a-large-tree-improvement) | The one restart path for pure-pair models (the stock root/tree triggers stay off, see `restart_policy.md`): restart once the tree has improved the incumbent by 0.25 of the gap at tree start (incumbent and dual bound frozen when the tree starts; internal minimization sense, so both objective senses work), at most 2 times per solve, and not once half of the tree weight is pruned (constants). Presolve then re-runs under the new cutoff, and so does the cutoff-driven root probe when the rebuild changed the model (`compl_probe_.rearm`) and its 5 s budget allows. Logs `[pair-restart] incumbent trigger at node N: a -> b (x% of the tree-start gap to lb)` and, for every pair-model rebuild, `[pair-restart] #n ... cols a->b rows c->d nnz e->f pairs p->q row-pairs r->s` |
| `bilevel_mixed_pair_restarts` | bool | on | off | -- | pair model with integer columns (`-r mip-lp`, `BEERS_ALLOW_MIP_LP=1`; under `-r lp-lp` a model with the exact strong-duality rows of an implied-binary leader), main MIP, in the serial tree and in the asynchronous tree (`-j >= 2`, default): there in its single-worker pre-phase and at each pause, on the synced incumbent (the barrier tree runs only models whose presolved form has no pairs, so the trigger never applies there); the seed panel below measured `-j 1` | **MIXED**: on pair models with integer columns the restart under a better incumbent lets the restarted root's probe decide the sides that close the run, which solves more `-r mip-lp` runs on interKP, K5050 and weish; interdiction45-3 loses, and that loss is accepted (the tree-weight cap was chosen in-sample on it). It never fires without an incumbent; `-r lp-lp` and the literature preset are unchanged. Evidence: [restart_policy.md](restart_policy.md#pair-models-with-integer-columns); variants not kept: [measured_negatives.md](measured_negatives.md#incumbent-restarts-that-the-cutoff-does-not-decide-the-variants-not-kept) | The incumbent trigger of `bilevel_pair_restarts` (restart once the tree has improved the incumbent by a quarter of the tree-start gap, at most 2 per solve) on pair models with integer columns, next to the stock triggers. Unlike the pure-pair trigger it also fires after a byte-identical rebuild (the stall flag, which blocks the stock triggers). While that flag is set and the global domain has tightened the bounds of fewer than a tenth of the columns past the model's, it restarts only when the incumbent's cutoff decides something: a tenth of the open pairs resolved, in the global domain or by one complementarity probe pass under the cutoff on a copy of it, or a tenth of the integer columns fixed (the stock root restart's rate). Otherwise the tree is kept with the pass's column decisions, no restart of the cap is spent, and only a better incumbent checks again; a pass that proves the incumbent optimal closes the tree. The passes run under the probes' cumulative budget and are booked to it. It fires only while under 0.1 of the tree weight is pruned (0.5 for pure-pair models). The new cutoff is what lets the restarted root's complementarity probe decide the sides that close the run, for example all 401 sides of interKP-400-100-4-4. Independent of `bilevel_pair_restarts`. Logs `[pair-restart] incumbent trigger at node N: ...`, after a check with `, k of n open pairs resolved, p of them by the probe pass under the cutoff`, and `[pair-restart] incumbent check at node N: ...; no restart` (`...; tree closed`) for a check that keeps (closes) the tree. A restart hold until the first incumbent was measured and dropped (`measured_negatives.md`). |
| `bilevel_candidate_one_opt` | bool | on | off | -- | pair model, main MIP (sub-MIPs leave it to the main solve), every candidate point of both incumbent funnels (`-j 1` and the workers at `-j >= 2`); acts only where an integer column with an objective cost lies outside every complementarity pair and pair row (offline scan of the 434: 45 generalized-interdiction and 33 MIPLIB-derived instances); no effect under `-r lp-lp` | **POSITIVE**, with one known cost: on generalized interdiction under `-r mip-lp` the moved candidates are better incumbents earlier, which solves more runs; on `general20-30-10-20-20-7` the node-0 move leaves the incumbent restart nothing to fire on and the run is slower. Runs without a move keep their trees. Evidence: [heuristics.md](heuristics.md#mip-lp-heuristics), [measured_negatives.md](measured_negatives.md#an-incumbent-restart-for-a-point-the-candidate-one-opt-improves-at-the-root) | Before a candidate point is offered, every integer column with an objective cost that no complementarity pair holds and that is in no row of a row pair moves towards its cheaper bound as far as its rows (within the feasibility tolerance) and bounds allow. The moved point goes through the ordinary acceptance; when it is rejected the point as given follows (at `-j >= 2` buffered behind it). `-V` logs `[one-opt] objective a -> b at node n` for a moved point that is taken and `[one-opt] ... rejected by the acceptance` for one that is not (`heuristics.md`) |
| `bilevel_root_lp_race` | bool | on | – | `HBS_ROOT_RACE` | pair model, main MIP, `threads >= 2`, simplex root (not `mip_lp_solver=ipm`), independently of the work/wall budget setting: the strong-duality block's first LP and extended formulation, and the first root solve when it starts without a basis or from the first LP's basis with a row appended after it; not after a restart | **POSITIVE**: the IPX lane wins the root LPs on which the dual simplex is slow, and the race takes the first finisher. Evidence: [root_lp_racing.md](root_lp_racing.md#measurements) | Races the dual simplex against the IPX interior point solver on the root LPs from two threads on. Races the dual simplex against an IPX lane started after a 1 s grace, on LPs up to 50e6 nonzeros (constants), one race at a time: first LP, extended formulation, root LP; mechanism and log in `root_lp_racing.md` |
| `bilevel_presolve_compl_redundancy` | bool | on | – | `HBS_COMPL_REDUNDANCY` | default path | **POSITIVE**, and it set the default: releasing the pairs of vacuous duals shrinks the pair set, which speeds the models those pairs dominate (sorrell3) with no objective disagreement; one small instance is slower. Evidence: [ll_presolve_spec.md](ll_presolve_spec.md#measured-results-option-off-and-on) | Lets presolve release complementarity pairs whose dual is vacuous; off runs presolve without this release. The release is rule C5 (`Presolver::complRedundancyRelease`). On models with published capacity links (`bilevel_sd_capacity_bounds`) the capacity-cut guard switches the release off in every presolve of the main MIP whatever this option says: it keeps only some optimal point, and no proof shows that this point admits the representative dual the capacity cuts rely on ([sd_capacity_bound.md](sd_capacity_bound.md#the-pair-features-next-to-the-capacity-cut)). Without the guard it released a pair next to capacity links almost never, and then without a wrong optimum (vendored as `synth_sd_capguard_c5`). ctest `beers_synth_sd_capguard_lplp_c5_guarded` (main presolve) and `beers_synth_sd_capguard_c5_miplp_guarded` (restart presolve) require no C5 call with the links; their controls `beers_synth_sd_capguard_lplp_c5_runs` and `beers_synth_sd_capguard_c5_miplp_runs` require C5 calls without them |
| `bilevel_presolve_compl_prescan` | bool | on | – | `HBS_COMPL_PRESCAN` | default path, presolve of a model with complementarity pairs | **not measured in isolation**: it decides infeasible models in presolve, and it is read-only, so it is exact on every feasible model. Motivation: [ll_presolve_spec.md](ll_presolve_spec.md#component-c6--up-front-complementarity-infeasibility-prescan-bilevel_presolve_compl_prescan) | Scans the model for complementarity infeasibility at the start of presolve. Rule C6: up-front complementarity infeasibility prescan (`PresolveComplTighten.cpp`, `complInfeasiblePrescan`); spec and proof in `ll_presolve_spec.md` |
| `bilevel_presolve_compl_dual_fixing` | bool | on | – | `HBS_COMPL_DUALFIX` | default path (Presolver `dualFixing` on a model with complementarity pairs) | **NEUTRAL**: where the upper-level pure-leader dual fixing fires, this rule alone finds the same fixings, on a few instances more (a smaller presolved model at equal presolve time), and with it on that front-end rule adds nothing ([measured_negatives.md](measured_negatives.md#neutral-censuses-behind-two-presolve-defaults)) | Allows plain dual fixing in presolve on columns that touch no complementarity pair. Exemption from the blanket dual-reduction ban under complementarity (`Presolver::complDualFixExempt`): the plain lock-based fixing of `dualFixing` may fix a column that is no pair member and appears in no pair row. Moving it in its lock-free direction keeps every row feasible, changes no pair member and no pair row residual, and does not worsen the objective, so an optimum survives (optimality-based, class C). Only a fix at a FINITE bound is exempt: a lock-free direction with an infinite bound is left alone (fixing at +-inf reported neos-2746589-doon_0_100 "Primal infeasible or unbounded"; ctest `beers_synth_dualfix_inf`). Substitution, the single-equation extension and bound strengthening stay banned. Counted under `BEERS_PRESOLVE_TIMING` as `[compl-dualfix]` |
| `bilevel_presolve_compl_probing` | bool | on | off | `HBS_PRESOLVE_COMPL_PROBING` | default path, presolve of a model with complementarity pairs | **POSITIVE**: probing pair sides in presolve proves bounds that close several time-limit instances, in the default and under the literature preset's other settings, with no wrong result; it costs time on large one-node models. The literature preset switches it off because the probing is this solver's, not the literature's. Design: [compl_probe.md](compl_probe.md#presolve-complementarity-probing-the-pair-safe-guard) | Tentatively fixes each pair side to zero inside presolve and keeps the bounds that hold in both branches. Complementarity probing INSIDE Presolver (`Presolver::complementarityProbing`, once per presolve run, late in the main loop): each pair side tentatively fixed to zero and propagated, bounds valid in both branches committed, an infeasible branch fixes the opposite side. Distinct from the root probe (`bilevel_root_probing`), which does not gate this pass |
| `bilevel_parallel_tree` | bool | on | – | `--serial-tree`, `--parallel-tree` | `-j >= 2`, with either tick or wall budgets | -- | Runs the branch-and-bound tree in parallel on the `-j` threads; on by default at `-j >= 2` (`--serial-tree` forces the serial tree). It sets the HiGHS option `parallel=on`, which `BranchAndBound::getMaxNumWorkers()` requires in addition to `threads >= 2`. Ignored at `-j 1`. Pair models run the asynchronous loop ([parallel_tree_search.md](parallel_tree_search.md)), plain MIPs upstream's barrier loop. A model with complementarity pairs AND integer columns (in practice `-r mip-lp`) takes the asynchronous tree too: with its restarts it beats the serial tree on every measured instance where the two differ (parallel_tree_search.md, "Pairs with integer columns take the asynchronous tree, not the serial one"). The Configuration row states the setting (`parallel`, `parallel (barrier loop)`, `serial`, or the raw `parallel` that decided it), and the Branch-and-bound block names the tree that runs (`Tree search  parallel, asynchronous, N workers`, `parallel, barrier loop, N workers` or `serial`). **Tree only:** root, presolve and heuristics are the same in either tree mode. The async loop is not deterministic.  It restarts: the stock huge-tree vote is cast at worker 0's dive ends (one vote per 100 nodes of all workers) and confirmed at the next pause; a confirmed restart stops the parked workers and re-enters the root (`-V`: `[async-tree] ... restart`; parallel_tree_search.md, "Tree restarts in the asynchronous tree").  Pure-pair models never take the stock vote, so in the parallel tree they lose only the pure-pair incumbent restart (`bilevel_pair_restarts`, serial tree only). With more than one worker the node-heuristic hook does not run inside the dives: the workers defer their cadence points and the main thread replays them at the asynchronous loop's pauses and at the barrier loop's round tops (the newest 16 points per sync, fewer above 2^22 doubles; `-V` prints a `[node-hook]` line with the counts; parallel_tree_search.md, "The node-heuristic hook"). The C++ API has the same default as the command line: at `threads >= 2` the tree is parallel unless this option is off |
| `bilevel_simplex_solver` | string | beers-lp | highs | -- | which simplex solver answers the LPs that carry routed hints; every engine route needs `beers-lp` | **POSITIVE** for `beers-lp`: the engine's node-LP routes (warm starts from checkpoints, the cleanup and face lanes) make B&B faster than the built-in simplex, with no wrong result. Design: [beers_lp.md](beers_lp.md) | Chooses which simplex solver answers the LPs: `beers-lp`, the Beers LP engine, or `highs`, the built-in HiGHS simplex. `beers-lp` = the Beers LP engine ([beers_lp.md](beers_lp.md)), `highs` = the built-in HiGHS simplex alone; any other value is an options error. The value also selects every solver object's own simplex solver ([simplex_interface.md, Selection](simplex_interface.md#selection)): with `beers-lp` every simplex solve of the run, routed or not (the solves the routes leave to the object, interior point clean-ups, sub-MIPs, auxiliary objects, plain LPs and MIPs through the library), goes to the engine (`BeersSimplex`) or is left unanswered, and the routes block's `built-in simplex` row reads 0; with `highs` every one goes to the built-in. An object built for a host takes the host's value. `--simplex beers-lp` / `highs` is its shorthand. With `highs` the factory builds the HiGHS adapter without a route class, so no LP has an engine, and the two `bilevel_node_lp_*` controls have no effect. The ctest cases with the HiGHS simplex (`beers_lp_simplex_highs_matched_*`) and the benchmark campaigns' HiGHS-simplex arms select `highs`. With `beers-lp`: pair-tree node LPs (`kLpHintBilevelPairTree`), their separation and cut-aging re-solves, every solve of the probe LP copies (the pass base included), the root LP's re-solves, the λ-cleanup and face LPs, the tree node LPs of models with integer columns or without pairs and of sub-MIPs, the node LPs of heuristic searches, the auxiliary LPs of the primal heuristics, the strategy-value cuts, the follower check and the user-heuristic services, the repair LP's re-solves and, through `bilevel_node_lp_padm_blocks`, the PADM block LPs go to the engine when the request is engine-shaped; the engine starts itself from the solver object's basis, or the slack basis without one, with no native solve before it. Every other solve goes to the solver object's own solve; a declined one is returned unanswered (status unknown, no solution), and its caller handles it ([beers_lp.md 4.6](beers_lp.md#46-decline-the-request-is-returned-unanswered)). With `highs`: every LP native, the probe route's mechanics included. It applies to the LPs of a plain MIP as well (`highs` with an options file). The block solvers of PADM take this option and `bilevel_node_lp_padm_blocks` from the solve they work for, so with the HiGHS simplex selected (and under the literature preset) the LPs inside a MIP block, i.e. a binarized leader, stay native (ctest `beers_lp_padm_blocks_rndgraph-50_1-3-3_012`). [Routes](beers_lp.md#13-routes-and-selection) |
| `bilevel_node_lp_cold_solves` | bool | on | – | -- | LPs solved without a basis: the main MIP's root LP after every model load (both relaxations; not when the root starts from a stored basis), the two LPs of the strong-duality root block, the first uncapped solve of a repair LP; needs `bilevel_simplex_solver=beers-lp` | **not measured in isolation**: where the engine's cold solves are slower is recorded in the cold-root study of the evaluation records. The first solve moves the root vertex, so trees move; the ctests whose scenario is tied to the standard solver's root vertex set this option off | Lets Beers LP solve the LPs that start without a basis, such as the root LP and the strong-duality block LPs. A first solve without a basis carries `kLpHintColdStart`. With LP presolve on, the routes reduce the model through the solver object's LP presolve as a service (no simplex runs), solves the reduced LP on an engine of its own in the standalone configuration, installs the postsolved basis and cleans up on the node route's workspace; without a reduction, or when the reduced LP gives no optimal basis, the workspace solves the original LP from the slack basis (dual, then primal). A limit inside the reduced solve is answered without a basis. A decline is returned unanswered. Tally row `cold` of `LP routes` and its `cold declines` line (stage and engine reason); `BEERS_LP_NODE_COLD` line. [Cold route](beers_lp.md#cold-route) |
| `bilevel_node_lp_padm_blocks` | bool | on | – | -- | the continuous linear block LPs of the PADM heuristic (the penalised high-point relaxation and the follower's dual; root and node runs), and the MIP-start completion LP of a MIP block; needs `bilevel_simplex_solver=beers-lp` | **not measured in isolation** on the benchmark set: on a purpose panel the engine answers every block request with no wrong result and a little less PADM time, and the option off reproduces the build without the route; a few root PADM runs lose their point where the engine's cold solve of a block ends on its work clamp (drayage-25-23_0_100) | Lets Beers LP solve the continuous block LPs of PADM. A continuous linear block is an LP-interface instance (`make_lp_from`, `beers/data/aux_lp.h`). With the control on it has the engine's routes and every solve carries `kLpHintAuxiliary`: the first solve takes the cold route (behind the LP presolve), every re-solve after the alternation's cost update, a bound edit, the objective cut or an installed basis is a warm solve on the node route's workspace. PADM's request for the primal simplex is answered by the engine's primal simplex; the tick clamp of a block solve is the engine's work limit, charged in the block's policy ticks. Blocks with integer columns stay whole solver objects (the LPs inside a MIP block take the engine's other routes); the LP that completes an infeasible MIP start with integral discrete values is solved on an engine instance of the block before the MIP solve (on the panel every such LP was answered and no tree changed). Tally row `padm block` of `LP routes`, its declines in `heuristic declines`; the line `padm blocks` counts every continuous and MIP block solve. Off builds the block LPs on the adapter without the routes. [PADM blocks](beers_lp.md#padm-blocks) |
| `bilevel_node_relaxation` | string | default | – | – | tree nodes of pair models (not the root, not sub-MIPs, not models without complementarity pairs, which always use `default`) | -- | The node relaxation of the tree search ([node_relaxation.md](node_relaxation.md)): `default` is the joint LP (`DefaultNodeRelaxation`, `beers/node`), any other value a name registered with `beers::registerNodeRelaxation` before the solve. A name nobody registered warns once and uses `default`, and normal output reports a `Notice` (`not registered; uses default`); `-V` also annotates the `Features` expansion. The product registers no other implementation |
| `bilevel_compl_root_cuts` | bool | on | off | `-C` | pair models | **POSITIVE** against off: the root loop closes the root gap on lotsize and kasai and helps generalized interdiction under `-r lp-lp`; it costs LP iterations per node on small instances whose root bound does not move, and under `-r mip-lp` it sends part of generalized interdiction down slower primal paths. Root plus node separation loses to root only (`bilevel_compl_node_cuts`). Taking the loop's cuts back when the root bound did not move is a measured negative. Evidence: [measured_negatives.md](measured_negatives.md#root-complementarity-cuts-taken-back-when-the-root-loop-leaves-the-bound-unmoved), [intersection_cuts.md](intersection_cuts.md#measured-effect-of-root-cuts-161-instances-x-3-arms) | Complementarity intersection cuts at the root: they enter the global cut pool (efficacy selection, aging) and open the multi-round root separation loop. Not separated while the branching point is the face point (`bilevel_complementarity_branching_point` `face`, or `auto` when it chose it, which it decides before the root separation loop and only on a model without integer columns): the root then behaves as with `-C none` (issue #435: on multidimensional knapsack interdiction the cuts leave the bound unmoved but stay tight on the optimal face, and the face point then depends on the root vertex; [branching_policies.md](branching_policies.md#7-branching-point-strategies)). The root-lane flag the separator reads is `root || !node`: with both options off (`-C none`) separation is off but the flag stays set, so the root loop keeps its 25-round stall limit and the bound-stall exit (`compl_root_cuts_lane`, `feature_controls.h`). A plain MIP (no pairs, not a driver model) keeps the stock 3-round limit whatever the options say. A pair-API user gets the driver's defaults |
| `bilevel_compl_node_cuts` | bool | off | off | `-C` | pair models | **NEGATIVE** as a default: root plus node separation solves no more than root only and is slower on every aggregate; node separation's one structural win (lotsize) is root content the root pass delivers once, and even `-C none` is slightly faster than `-C both`. Evidence: [measured_negatives.md](measured_negatives.md#node-complementarity-cuts-their-globalization-and-root-bound-product-cuts) | Complementarity intersection cuts at the tree nodes, locally valid (their globalized variants: `bilevel_node_cut_globalization`). The face point does not change them (only the root cuts; not measured with the face point). |
| `bilevel_presolve_compl_tightening` | bool | on | – | -- | HiGHS presolve on, pair models | -- | Pair-aware bound tightening inside presolve: finite member bounds and the pair-rule fixpoint. The complementarity bound tightening inside HiGHS presolve (`Presolver::complementarityBoundTighten`): the C2 scratch FBBT pass, the C3 finite member upper bounds, the pair-rule fixpoint, and the free-dual upper bounds (`complFreeDualUbPass`). Off skips them; the C5 redundancy release (`bilevel_presolve_compl_redundancy`) and the release of resolved pairs still run -- the release is bookkeeping that `shrinkProblem` needs, so it has no control. ctest `beers_general20-20-10-20-20-4_compl_tightening_off` keeps the reference optimum |
| `bilevel_parallel_root_probe` | bool | on | – | -- | `-j >= 2`, with either tick or wall budgets; LP-backed pass with >= 64 column pairs, not under `-b probe` | -- | Spreads the root probe over all threads; off runs it serially at any `-j`. The root probe's pass fanned out round-robin over all threads (private domains and LP copies, coupled through the decision bus); off runs the pass serially at any `-j`. ctest `beers_bmilplib_410_8_j2_parallel_probe` (200 column pairs: the side worker's slice must appear in the `BEERS_PROBE_TRACE` output) and `..._off` (no slice, the reference optimum); `beers_bmilplib_410_8_{lplp,miplp}_j4_probe_side_threads` (no side-worker access to shared MIP state while the side workers' proofs and pre-sniff candidates run; [compl_probe.md](compl_probe.md#side-workers-never-touch-shared-mip-state)) |
| `bilevel_cut_use_detector` | bool | on | – | -- | pair models with node separation rounds (`mip_allow_cut_separation_at_nodes`, a fixed setting that is on; the rounds run with node cuts off too, on the global pool's root cuts); it acts with node cuts on (`bilevel_compl_node_cuts`) | **NEUTRAL** under the default, which separates no node cuts; with node cuts on it latches on bound movement only and has no cost term, so node cuts that cost more than they save stay on. Evidence: [measured_negatives.md](measured_negatives.md#node-complementarity-cuts-their-globalization-and-root-bound-product-cuts) | Watches the node separation rounds and stops the node cuts once they do not lift the bound often enough. The cut-usefulness latch (`CutSeparation::separationRound`): after 50 node separation rounds it decides once whether at least 15 % of them lifted the bound. "No" (phase 2) stops the node cuts; "yes" (phase 1) changes nothing (pair models take the asynchronous tree, which plunges 100 nodes). Off never decides (phase 0): node cuts run to the end. With node cuts off it has no effect; the banner does not say so, because it declares no dependency. ctest `beers_general20-20-10-20-20-4_cut_use_detector_off` (`-C both`) |

**Removed, no replacement.** These 152 variables stop the run (exit 1);
their value is fixed in the code or the code that read them does not exist (the two
`*_USERSOL_NODE_FREQ` names are not a setting: the solver sets the node
cadence on the KKT model itself, code that drives a solver object sets it
with `Highs::setMipNodeQueryFrequency`, and their error says so;
`BEERS_TEST_PADM_NODE_FREQ` is the option `bilevel_padm_node_frequency`
and `BEERS_VERBOSE` the option `bilevel_verbose`, and the error of each
names its option); `git log -S<name>` finds the reason for each:
`BEERS_CUTUSE_MINFRAC`, `BEERS_CUTUSE_WINDOW`, `BEERS_FACE_CANON_ITERS`,
`BEERS_HEUR_COMPLETION_UNCAPPED`, `BEERS_HEUR_POOL_FRAC`,
`BEERS_HEUR_ROUND_BUDGETED`,
`BEERS_LP_CACHE_MB`, `BEERS_LP_PERTURB_MAX_ROWS`, `BEERS_LP_PROBE_GUARD_FLOOR_US`,
`BEERS_LP_PROBE_GUARD_ITERS`, `BEERS_LP_PROBE_GUARD_RATIO`,
`BEERS_NODE_HEUR_START`, `BEERS_PADM_DUAL_RESOLVE`, `BEERS_TEST_PADM_NODE_FREQ`, `BEERS_USERSOL_NODE_FREQ`, `BEERS_VERBOSE`, `HBS_CLNS_LADDER`, `HBS_CLNS_NODES`, `HBS_CLNS_TIME`,
`HBS_COMPL_PROBE_MAXFRUITLESS`, `HBS_COMPL_PROBE_PAIRSAFE`,
`HBS_COMPL_ROWDIRTY`, `HBS_CUT_ANCHOR_MINSHIFT`, `HBS_CUT_MINSCORE`,
`HBS_CUT_MINSCORE_DEPTH`, `HBS_CUT_MINSCORE_F0`, `HBS_CUT_MINSCORE_LOW`,
`HBS_CUT_ROOT_LIMIT`, `HBS_CUT_TILT_BESTOF`, `HBS_DVS_DRY`,
`HBS_DVS_EARLY_NOPOINT`, `HBS_DVS_MAX_NNZ`, `HBS_DVS_NOPOINT_TIME`,
`HBS_DVS_ROOTLP_DRY_MIN`, `HBS_DVS_SEEDED_DRY`, `HBS_EQ_DEFER`,
`HBS_FACE_CANON`, `HBS_FBBT_INFMARK`, `HBS_FC_HPR_SEED`,
`HBS_GREEDY_COUPLING_GATES_COMPLETION`, `HBS_GREEDY_COUPLING_MAX`,
`HBS_GREEDY_CUMULATIVE_CLOCK`, `HBS_GREEDY_DOMBOUND_SHIFT`,
`HBS_GREEDY_FOLL_PRESOLVE`, `HBS_HEUR_POOL_K`, `HBS_HEUR_SKIP_GAP`,
`HBS_HEUR_WALL_CLAMP`, `HBS_HEUR_WALL_STOP`, `HBS_LAMBDA_CLEANUP_RANK`,
`HBS_NODE_HEUR_POOL_FRAC`, `HBS_PADM_DUAL_BOUNDS`, `HBS_PADM_LANES_MAX_NNZ`,
`HBS_PADM_NOPOINT_CAP`, `HBS_PADM_PROBE_MAX`, `HBS_PADM_SEED`,
`HBS_PAIR_RESTART_GAPFRAC`, `HBS_PAIR_RESTART_MAX`,
`HBS_PAIR_RESTART_TREEWT`, `HBS_PARALLEL_START_NODES`,
`HBS_PARALLEL_START_SECS`, `HBS_PIN_CACHE_ENTRIES`, `HBS_PIN_CLEANUP_CAP`,
`HBS_PIN_CLEANUP_CAP_MIN`, `HBS_PIN_CLEANUP_PERTURB_ROWS`,
`HBS_PIN_CUTOFF_BACKOFF`, `HBS_PIN_CUTOFF_MARGIN`,
`HBS_PIN_CUTOFF_SCREEN_EVERY`, `HBS_PIN_DENSE_RATIO`, `HBS_PIN_ELIG_DIFF`,
`HBS_PIN_ETA_SHARE`, `HBS_PIN_FRESH_OBJ_ERROR`, `HBS_PIN_FT_LARGE`,
`HBS_PIN_FT_MULT`, `HBS_PIN_MAX_UPDATES`, `HBS_PIN_NOISE_REFINES`,
`HBS_PIN_PERTURB`, `HBS_PIN_PERTURB_FREE_MIN`, `HBS_PIN_PERTURB_FREE_SHARE`,
`HBS_PIN_PHASE1_FREE_BOUND`, `HBS_PIN_PHASE1_FREE_BOX`,
`HBS_PIN_PHASE1_LARGE_ROWS`, `HBS_PIN_POLISH`, `HBS_PIN_PRIMAL_PERTURB`,
`HBS_PIN_PROBE_CHAIN_CAPPED_ROWS`, `HBS_PIN_PROBE_COPIES`,
`HBS_PIN_PROBE_NATIVE_NNZ`, `HBS_PIN_PROBE_NATIVE_ROWS`,
`HBS_PIN_PROBE_REBASE_CAP`, `HBS_PIN_PROBE_ROUTE`, `HBS_PIN_RAY_EXEMPT`,
`HBS_PIN_REFACTOR_EXTEND_MAX`, `HBS_PIN_REFACTOR_EXTEND_MIN`,
`HBS_PIN_ROWWISE_DUALS`, `HBS_PIN_SCALE_DENSE`,
`HBS_PIN_SCALE_DENSE_MAXSHARE`, `HBS_PIN_SCALE_DENSE_MIN`,
`HBS_PIN_SCALE_DENSE_MINNZ`, `HBS_PIN_SCALE_DENSE_ROWMAX`,
`HBS_PIN_SEPA_ROUTE`, `HBS_PIN_SHIFT_MARGIN_SCALE`, `HBS_PIN_TIE_AFTER`,
`HBS_PIN_TIE_BREAK`, `HBS_PIN_TIE_BREAK_LARGE`,
`HBS_PIN_TIE_PERTURBED_MININF`, `HBS_PIN_TIE_PINNED`,
`HBS_PIN_TIE_PINNED_MAX_FREE`, `HBS_PIN_TIE_PINNED_ROWS`,
`HBS_PIN_TIE_SCALE`, `HBS_PIN_TIE_SCALE_LARGE`, `HBS_PIN_UNBOXED_TOL`,
`HBS_PIN_UNBOXED_TOL_LARGE`, `HBS_PLUNGE`, `HBS_PROBE_CAPOUT`,
`HBS_PROBE_CAPOUT_MISSRUN`, `HBS_PROBE_ITERLIMIT`, `HBS_PROBE_PROPSWEEP`,
`HBS_PROBE_PROPSWEEP_WORK`, `HBS_PROBE_TAIL_MIN`, `HBS_PROBE_VALUE_GATE`,
`HBS_REPAIR_PERSIST`, `HBS_ROOT_PRIMAL`, `HBS_ROOT_RACE_GRACE`,
`HBS_ROOT_RACE_LANES`, `HBS_ROOT_RACE_MAX_NNZ`, `HBS_ROUND_SECS`,
`HBS_ROUND_TRIES`, `HBS_R_COMPL_OES`, `HBS_SD_ONEFACET_MIN_NNZ`,
`HBS_SD_ONEFACET_SHORTCUT`, `HBS_SD_ROOT_AGG_ONLY_FAM`,
`HBS_SD_VACUOUS_SEED`, `HBS_SEP_BOUND_STALL_K`, `HBS_TREE_ASYNC`,
`HBS_TREE_ASYNC_HEARTBEAT`, `HBS_TREE_ASYNC_MIN_OPEN`, `HBS_TREE_WORKERS`,
`HBS_USERSOL_REPAIR_ITERS`, `HIGHS_COMPL_CAND_MULT`, `HIGHS_COMPL_DYN`,
`HIGHS_COMPL_FBBT_BUDGET`, `HIGHS_COMPL_GLOBALIZE_MAXDEAD`,
`HIGHS_COMPL_GLOBALIZE_MINREL`, `HIGHS_COMPL_PAR`,
`HIGHS_COMPL_PROBE_MIN_FOLLOWUP`, `HIGHS_COMPL_PROBE_STALL_FRAC`,
`HIGHS_COMPL_PROBE_STALL_MAX`, `HIGHS_COMPL_PROBE_STALL_MIN`,
`HIGHS_COMPL_PROBE_TIME`, `HIGHS_COMPL_PROP_DYN`, `HIGHS_COMPL_TILT`,
`HIGHS_COMPL_TILT_L`, `HIGHS_USERSOL_NODE_FREQ`.

Five names in the Replaces column, `HBS_UL_FBBT`, `HBS_PADM`,
`HBS_SD_DUAL_SEED`, `HBS_USERSOL_DUAL_REPAIR` and `HBS_PROBE_REDCOST`, name
settings whose value is fixed in the code; they are refused with the name
of the option that holds their feature. 53 of the names above are the
node-LP engine's kernel, lane and probe-route settings, fixed at their
defaults or deleted.
The error for `HBS_PADM` also names `-P off`, and the one
for `HBS_PADM_NODE` says that node PADM runs at every 50th evaluated open
node, and that the option `bilevel_padm_node_frequency` sets another
frequency.

**Old prefixes.** The solver's environment variables use the prefix
`BEERS_`. The old prefixes are `HBS_*` (the solver), `HIGHS_COMPL_*` (the
MIP layer) and PADM's two `PADM_DUAL_RESOLVE` and `PADM_SOLVER_LOG`
(`HBS_X` is `BEERS_X`, `HBS_PIN_X` is `BEERS_LP_X`, `HIGHS_COMPL_X` is
`BEERS_COMPL_X`, `PADM_SOLVER_LOG` is `BEERS_PADM_SOLVER_LOG`).  No other `PADM_*` name is read, and none is
refused.  The retired names in the table above
and in this list keep their old spelling, because that is the name an old
script sets.  Any variable with an old prefix stops the run (exit 1), with
one of three messages: a name in the table's replaces column, "no longer
read; use the solver option ..."; a name in this list, "was removed"; any
other, "no longer read: environment variables now use the prefix BEERS_;
X would be BEERS_Y" (`retired_environment_error`,
`renamed_environment_name` in `beers/lp_data/RetiredEnvironment.cpp`).

## `BEERS_*` environment variables (solver wrapper, `beers/`)

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_NODE_PROFILE` | default path, tree at one thread (`MipCounters` fields) | **print-only**; its finding, that skipping the entry propagation does not pay, is in [measured_negatives.md](measured_negatives.md#skipping-the-entry-propagation-at-tree-nodes) | switch | **Scope:** the instrument spans MIP-side sites only — driver-loop segments, in-eval bookkeeping, entry propagation, the node-LP solve and its `resolveLp` sub-splits — not just the FBBT-vs-node-LP split described below (it has no simplex-internal timers). Every gated site has a symmetric untimed arm, so no decision reads it. Per-node cost breakdown to stdout at cleanup, only for a solve with `output_flag` on (a silenced solve, such as a PADM block MIP on a lane thread, prints nothing): entry FBBT propagation vs node LP resolve (ms/node, prop/lp ratio), propagation yield (bound-changes/node, % of nodes it prunes pre-LP), and the complementarity-propagate share of that. Gathered only when the tree runs at one thread (`-j 1`, or `--serial-tree`; one rule, `MipCounters::node_profile_`, decided per solve): a solve whose tree runs at two or more threads prints the line `Node profile: not reported, it is gathered at one thread only` and no `[node-profile]` lines, and the parallel root probe's side workers never add to it. Its finding (do not re-propose trimming): the entry propagation prunes almost nothing directly but tightens the LP relaxation and pays for itself ([measured_negatives.md](measured_negatives.md#skipping-the-entry-propagation-at-tree-nodes)) |
| `BEERS_WRITE_SOL` | default path | print-only dump | file path | Dump the full KKT-space solution (17-digit precision) after the solve |
| `BEERS_WRITE_MODEL` | default path | print-only dump | file path | Write the KKT model (MPS) before solving |
| `BEERS_PADM_DEBUG` | default path | print-only | switch, default off | PADM's own progress lines of every run (root, lanes, nodes), `[padm] Improvement round ...`, `[padm] Iterate ignored ...`, `[padm] Improvement phase ended ...`, the objective-cut and suboptimal-block warnings (stderr; without the switch they are not printed at all). One line per node-origin user-solution query (published point size) and one `[padm-node-dbg] run=... incumbent=0\|1 clamp=Fx clamp_hits=... budget_ticks=... ticks_used=... iters=... limit=... charged=... wall=...` line per node-PADM run (stdout: the incumbent gate, the block-solve clamp factor -- 1x under deterministic budgets, with or without an incumbent, 0x in wall mode --, block solves the clamp interrupted, the work budget and what the run used, the limit that ended the run, the charge to the heuristic ledger and the wall time); also one `[padm-root-dbg]` line after the serial root run (iterations, penalty updates, improvement rounds, exit status -- shows whether the penalty-1 attempt or the scale-aware fallback produced the point), and the same line per root PADM lane as `[padm-dual-first-dbg]` / `[padm-scale-aware-dbg]` (stderr; also the lanes' stall-rescue line, and one `mip_1st=0\|1 budget=... wall_cap=...` line per lane before its run). After the root greedy completion, one `[greedy-budget] cap=...s ledger_left=...s tick_limit=... ticks_used=... work=...s wall=...s found=0\|1 foll=... hpr=... dual=...` line (stderr): the completion's cap in effort seconds, what its heuristic-ledger account has left, its tick limit (0 in wall mode), the work it booked in ticks and in seconds at the policy rate, its wall time (print-only), whether it found a point, and per LP (follower, HPR, dual LP) solves / iterations / ticks / seconds / work stops. Before the PADM (alt) run, `[padm-alt-warm] installed=0\|1` (stderr) says whether the main run's warm-state record was installed on both blocks ([heuristics](heuristics.md), "PADM (alt) warm start"). The `iters=...` line ends with `limit=ticks\|wall\|stop\|other\|none`, the limit that ended the run; it and the `[padm-node-dbg]` line end with `confirmations_skipped=...`, the confirming alternations the run counted as made without solving them ([heuristics](heuristics.md), "Partial minimum without the confirming alternation"). Two dual-pin diagnostics ride the same gate: `[padm-dbg] adopted N of M KKT dual column bound(s) in the 2nd block (K of them LL-presolve zero pins)` (stderr, once per PADM instance built) and a `dual-bound check` line per injection attempt, counting the candidate's dual columns outside the KKT model's column bounds and splitting off how many of those are LL-presolve pins |
| `BEERS_C1D_ABSORB_STATS` | default path | print-only audit of the C1.d dual shift | switch | Audit of the C1.d dual shift, off by default and deliberately OUTSIDE `apply_dominated`'s loop. Prints two `[c1d-absorb]` lines: how many committed pins sit on a witness lambda whose committed ub is only REPRESENTATIVE-valid (i.e. supplied by the closed form, `lambda_bound_derivation.h`, and not undercut by a globally valid source), the smallest such `M_r`, and how many of those fall in one of the two configurations where the composition proof fails (`lb_j == ub_j`; the follower column is touched by a GENUINE instance `=` row, with presolve-flipped-only reported separately); plus the closed form's own exposure to the same free-dual configuration. A non-zero proof-hole count prints a WARNING. Setup-only runs are enough -- everything is decided in `build_model` |
| `BEERS_SD_CAPBOUND_DEBUG` | capbound links published | print-only | switch | Per-call capacity-bound diagnostics: link publication, presolve-remap survival counts, and each `Z -> N tightened rows` firing |
| `BEERS_SD_CAPBOUND_MUT` | capbound links published | **soundness instrument**: it bites at the scales 0.7 and 0.5, not at 0.9. Do not delete: a bound that cannot be scaled cannot be proven binding | float, default 1 | **Testing only, deliberately unsound below 1.** Scales the emitted bound for mutation checking; a too-tight bound must corrupt the proven optimum, else the remap is not exercised. Bites at 0.7/0.5, NOT at 0.9 (the deployed bound has slack because `Z` exceeds `phi(y)` at most `y`). Warns loudly on stderr when != 1 |
| `BEERS_SDTEST_CAPBOUND` / `BEERS_SDTEST_CAPSCALE` / `BEERS_SDTEST_MCAP` / `BEERS_SDTEST_ZPAYOFF` | `beers-test-sd-bound` binary (ctest) | test-only probes; `BEERS_SDTEST_MCAP` established that `W(R(v))` is exactly tight as a static bound (even 75 fails on `rndgraph-80`) | test-only | `TestSdBound` probes: validate the capacity bound in its cutoff-free per-sample form; scale it for the mutation check (0.9x must fail); clamp all `M_v` to a uniform cap to measure how loose the bound really is (even 75 fails on `rndgraph-80`, so `W(R(v))` is exactly tight as a static bound); and print the vacuity diagnostic `sum_v 1/M_v` against `Phi` |

### PADM root heuristic

With `--padm` ≠ `off` (LP-LP mode only), the solver registers a HiGHS
user-solution callback. At the end of root-node evaluation
(`kExternalMipSolutionQueryOriginEvaluateRootNode4`) the fork publishes the
root LP point postsolved to the original KKT space; the callback warm-starts
PADM from its dual block (`warmstart_2nd`, skipping PADM's cold initial
solve), runs it within the heuristic ledger's budget
([heuristics.md](heuristics.md#the-heuristic-ledger)) and at most 200 ADM
iterations, and hands a bilevel feasible point back as the first
incumbent. The (x, y) and dual blocks map 1:1 between the PADM models and
the KKT model; explicit slack columns are reconstructed from their
defining rows (the model carries no other auxiliary column). PADM accepts a
point at a strong-duality error of at most 1e-8 (`kStrongDualityErrorTol`,
`beers/padm/parameters.hpp`) since `addIncumbent` tests each
pair side against the MIP feasibility tolerance.
Caveat: dual column bounds that are a model restriction ("some optimal
dual complies") may be violated by a PADM dual, in which case the
injection is safely rejected by the feasibility check.

## `HIGHS_*` / `BEERS_*` environment variables (fork, `beers/bnb/`, `beers/presolve/`, `beers/lp_data/Highs.cpp`)

The diagnostics below are cached on first read (one value per process);
`BEERS_BRANCH_LEVERAGE_FRAC` and `BEERS_LAMBDA_CLEANUP_NONCAND_W` are read
once per solve
([when a setting is read](#what-the-code-reads)).

### Reduced-cost tightening (`beers/bnb/BranchAndBoundData.cpp`)

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_COMPL_REDCOST_LOG` | default path | **print-only**; the row notes that it costs node throughput | switch | One line per triggering call (root/node, count, gap) + root snapshot max pair reduced cost + probe summaries. Costs node throughput — off for benchmarks |

### Cutoff-driven pair probing (`beers/bnb/BranchAndBoundData.cpp`)

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_BRANCH_LEVERAGE_FRAC` | default path | **POSITIVE** at 0.3: the gate promotes the pairs whose split pays and leaves out marginal ones, which at a lower gate cost nodes. Evidence: [measured_negatives.md](measured_negatives.md#leverage-promoted-branching-the-gate-at-01-of-the-root-gap) | fraction, default **0.3** (the count is fixed at 8; the feature is `bilevel_leverage_branching`) | The gate fraction of leverage-promoted branching (`bilevel_leverage_branching`; mechanism, safety argument and the reason the fraction is 0.3, not 0.1, are in that row): the root probe promotes a pair when its two-sided value `min(zA, zB)` reaches `rootLP + FRAC * root_gap` |

### Complementarity propagation (`beers/bnb/VariableDomain.cpp`)

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_COMPL_PROP_VERBOSE` | default path | print-only | switch | Propagation call/change counters (sampled) |

### Complementarity cuts (`beers/bnb/ComplementarityCuts.cpp`)

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_COMPL_GLOBAL_STATS` | `-C node`/`both` for its counters (all counted events are node-only) | **print-only**; under the default (`-C root`) it prints nothing | switch | End-of-solve one-liner with globalization outcome counts (attempts / pooled / margin-dead / build-dead / score-dead / bpc) |
| `BEERS_COMPL_ANALYTICS` | fires on the ROOT pass — live on the default path | print-only | switch | One-shot pair/bound analytics at the first separation call |
| `BEERS_COMPL_CUT_CHECK_SOL` | any cut pass; works in a NORMAL build | **soundness instrument**, do not delete; covers root and node cuts | file path | Reference solution for cut-validity checks (each cut is tested against it; violations by global/root cuts are only flagged VIOLATED when the reference still lies inside the current global domain, else reported as excluded-by-domain) |

### Pair-branching λ-cleanup (`beers/bnb/LambdaCleanup.cpp`)

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_LAMBDA_CLEANUP_NONCAND_W` | default path, the cleanup objective's weights | **POSITIVE** in both arms (native and Beers LP node LPs): keeping the residual gap on branching candidates stops the cleanup from falling back to the raw pick, which shrinks the trees of air04, air05 and ic97. The weight 1.1 is a trade, not a tie-break: it lets the cleanup accept a little more total gap, which costs pg5. Evidence: [lambda_cleanup.md](lambda_cleanup.md#the-weight-is-a-trade-the-default-is-11), [measured_negatives.md](measured_negatives.md#branching) | float, **default 1.1**; `1` gives the uniform objective | Weight of a pair whose partner is nonzero but whose raw node-LP dual is already <= feastol (not a branching candidate). With equal weights the residual gap of the min-gap face can sit on candidates or on these satisfied pairs at equal cost and the solver's pivot history decides; when all of it lands on satisfied pairs every candidate's cleaned dual is 0 and the product rank falls back to the raw pick (often on air04 and ic97 with the warm Beers LP cleanup, less often with native node LPs). A weight above 1 keeps the residual on the candidates among equal-gap optima and also lets a point with up to (w - 1) more total gap win if that moves mass onto candidates; at 1.1 that trade is what buys ic97 and sprint02 and costs pg5. Gap zero still means every weighted dual is zero, so the overlay and the infeasibility prune are unchanged |
| `BEERS_FACE_CANON_STATS` | the `face` and `auto` branching-point strategies (option `bilevel_complementarity_branching_point`, default `auto`) | **print-only**; the `auto` strategy it reports on is **POSITIVE**: the face point branches on a point the pivot path does not choose, which wins on multidimensional knapsack interdiction; every other family is unchanged because the selector does not fire. Evidence and the variants not kept: [measured_negatives.md](measured_negatives.md#face-canonical-branching-point-selector-variants-not-kept) | switch; the face LP's iteration limit is 20000, a constant (ctest `beers_face_iteration_fallback` sets 0 through the strategy's LP service) | Reports on the face-canonical branching point (`bilevel_complementarity_branching_point` `face`, or `auto` when it chooses it): the tree branches on a canonical point of the node's optimal face (minimiser of a hashed generic dual-side pair-gap objective over the face) instead of the LP vertex, and the λ-cleanup LP is skipped while the face point is used. When `auto` decides, on which conditions (all constants) and why, and the engine contract, fallbacks and tolerances: [branching_policies.md](branching_policies.md#7-branching-point-strategies); the selector variants measured and not kept: [measured_negatives.md](measured_negatives.md#face-canonical-branching-point-selector-variants-not-kept). `BEERS_FACE_CANON_STATS` is process-latched and prints an end-of-solve `[face-canon]` line through the log (face LPs, points used / resolving / incumbents / prunes / fallbacks, face-LP ticks; and the face lane's `[face-canon-lane]` line: iterations per face solve in buckets 0/1/2/3-5/6-10/11-20/21-50/>50, bound edits sent, node-bound changes and fix-status flips since the previous call, points equal to the node point, seconds for face bounds / edit send / solve / extraction, node starts and switches of the lane to the standard solver). The strategy itself is chosen by the HiGHS option (`node` turns the face point off) |
| `BEERS_LAMBDA_CLEANUP_PV_INCR` / `BEERS_LAMBDA_CLEANUP_PV_CHECK` | cleanup pair pass | **POSITIVE**: the same values as a full pass, bitwise (ctest `beers_lambda_sparse_identity`, default and `BEERS_LAMBDA_CLEANUP_NONCAND_W=1.3`), at less cleanup time (the λ-cleanup residuals study, engine table) | incrementality defaults on; check defaults off | `PV_INCR=0` (a full pass) is kept only as the reference arm of `check_lambda_sparse.py`. `PV_CHECK=1` compares every pass with a full pass and aborts on a bit difference; `2` is its failing control (one cached value perturbed by one ulp, the check must abort; asserted by the same ctest). |
| `BEERS_LAMBDA_CLEANUP_STATS` | default path | print-only | switch | Emit the end-of-solve `[lambda-cleanup]` stats line, only for a solve with `output_flag` on. Gated because the feature is default-on and the line would otherwise ignore `output_flag`/`log_options` |
| `BEERS_LAMBDA_CLEANUP_DIAG` | default path | print-only | switch | One-shot `[lambda-cleanup-build]` closure report (float cols, seeds, rows, fixed support, unmapped pairs) at structure build, only for a solve with `output_flag` on |
| `BEERS_LAMBDA_CLEANUP_TRACE` | branching cleanup LP (`LambdaCleanup::run`, FASTLANE route; elastic repair LPs not traced) | print-only | `<path>` writes the trace, **default unset** | Open-loop capture for `beers-lp-cleanup-replay`: one model block per worker LP build (costs, bounds, matrix, mixed rows), per call the depth-path parent key, the incoming basis hash, the raw-violated pairs, the sparse bound/cost/row edits, every solve (warm / cold / probe: status, objective, iterations, ns) and the cleaned values, an `N` record per call (node LP iterations of the served evaluation, weighted columns) and a `Q` record from the branching caller (pick changed by the cleaned duals, candidate count); the replay's `--tsv` carries per-call dual / primal phase-2 iterations. Format in `LambdaCleanupTrace.h`. Tracing adds one `getBasis` per call |

### Lambda-side node probing (`beers/bnb/LambdaProbe.cpp`)

**Constants, no knob.** The cheap deep-probing work share is
0.1 of the node LPs' work (`LambdaProbeWorker::kDeepShare`; against 0.05 an
eight-seed bisect showed no robust effect, measured with the node-LP engine
only). The survivor skip (a candidate that survived its shallow probe at an
ancestor is not probed again in the descendants while the mean deep work per
deep probe is at least 700 work units, for up to 250 generations; `kSurvivorMaxAge`,
`kSurvivorMinDeepWork`) is always on; `[lambda-probe-stats]` counts it as
`survivor-skips`, and ctest `beers_policy_gate_survivor` requires it to fire.

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_LAMBDA_PROBE_STATS` | `bilevel_lambda_probing` on; every probed tree-node evaluation | print-only, no decision reads it | nonzero enables, **unset/0 = off** | Prints one `[lambda-probe-stats]` line at exit: evaluations reaching the probe after the incremental skip, probed evaluations, candidates, tier-1 pins, shallow and deep probes, refutations, pins applied, the gates' probe work (`getScanWork` deltas plus one unit per pair scanned), an FNV fingerprint over each probed evaluation's candidate count, propagation work and pinned pairs in call order, the wall time inside `lambdaProbeNode`, and `prefiltered`, the pairs the dual-side pre-filter ruled out without evaluating them (the clamped dual value, the dual column's upper bound and the open primal side are tested before `PairValuation::value`; [contract](lambda_probe_propagation.md)), then `gated` (evaluations probed while the yield gate is closed), `gated-capped` (those whose candidates `kGatedCandCap` cut to 256) and `gated-found-max` / `gated-probed-max` (the largest candidate count of one gated evaluation before and after the cap; asserted by `beers_policy_gate_gated-cap`). The counts and fingerprint compare runs bit for bit at `-j 1`; at `-j >= 2` they are process totals of every search and the fingerprint mixes threads in arrival order. The wall time and `prefiltered` are the only fields excluded from identity comparisons; the wall time is the only clock and no gate reads it. |
| `BEERS_LAMBDA_PROBE_TRACE` | `bilevel_lambda_probing` on; every probed evaluation | print-only, no decision reads it | nonzero enables, **unset/0 = off** | One `[lambda-probe-trace]` stderr line per probed evaluation: index, depth, gate open at entry, exploring, yield-gated, candidates, tier-1 pins, shallow/deep refutations, deep probes, pins, mean node-LP work, deep work spent, node-LP work, decayed deep hits. |

### Other fork hooks

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_BNB_TRACE` | default path | **soundness instrument**: an assertion channel, not a performance lever | switch | **It is not a trace.** All three uses (in `NodeSearch.cpp`) print one anomaly warning, `[bnb] !!! int-flip cont col ...`, when a branching integrality flip lands on a continuous column. It is an integrality-flip assertion channel and prints nothing on a healthy run |
| `BEERS_NODE_STACK_CHECK`, `BEERS_NODE_STACK_STATS` | default path, every node queue (`beers/bnb/NodeQueue.*`; plain MIP and sub-MIPs included) | **soundness instrument**: diagnostics, not performance levers; the self-check ran on the beers ctest suite and on node-limited trees of many instances, and no check failed | `BEERS_NODE_STACK_CHECK`: an on word or nonzero number enables, unset or `0` / `off` / `no` / `false` leave it off (the shared parser); `BEERS_NODE_STACK_STATS`: switch | An open node's domain-change stack is stored in the queue's path tree: the search's raw stack goes into a tree of segments (compacted stretches of the stack, split where a later stack leaves one), a queued node references only its last segment, siblings share every common segment, and the reduced stack is materialised on pop. The per-column index keeps one record per stored entry; the counts (`numNodesUp`/`numNodesDown`), the global-bound prune and the global-bound deduction read it exactly. The solving report's `Open nodes` line counts the distinct stored entries, their index records as keys, and segment headers in its bytes. `BEERS_NODE_STACK_CHECK=1` compares every node the search queues against `VariableDomain::getReducedDomainChangeStack`, every pop against the stack the node was queued with, and, on every emplace while fewer than 256 nodes are queued and on every 256th after, the per-column index (counts, histograms, record sums) against the open nodes' materialised stacks; it aborts on a mismatch. It is a runtime check (no assert build needed) and costs O(stack) per emplace plus the index scans; ctest `beers_node_queue_self_check` runs it on a 1,400-node tree. `BEERS_NODE_STACK_STATS` prints the queue's heap bytes per open node when a non-empty queue is destroyed. |
| `BEERS_PRESOLVE_TIMING` | default path, `-j 1` (file-static) | **print-only**; it is the instrument the presolve performance work was measured with | switch | Per-phase presolve timing to stderr after each `Presolver::presolve` call, reported as DELTAS since the previous report so the upper-level / lower-level / KKT / restart presolves read independently (`presolve/Presolver.cpp`). Five lines: `compl-timing` (whole call, tighten fixpoint, C2 scratch FBBT, pair release, complementarity probing), `c5-timing` (vacuous-dual release: scans / certificate tries / dirty-set memo skips / releases), `generic-timing` (fastPresolveLoop with call+iteration counts, aggregator, parallel rows/cols, sparsify, strengthen), `fastloop-timing` (the loop's own generic sub-passes) and `maploop-timing` (everything else, including `initialRowCol` and `mainLoop`, which together account for the whole call). Two further lines: `work-counters` (per-primitive totals -- `link`/`unlink`, `storeRow` calls and nonzeros walked, `updateColImpliedBounds` rows and nonzeros, `findNonzero`, and `reinsertEquation` calls vs re-keys actually performed) and one `phase-yield` line per phase that consumed measurable time, giving its wall clock, call count and the rows/columns/nonzeros it actually removed -- the column that shows which families are doing no work at all. `set-input` and `shrink+CSC` print `-` for the yield columns: the first reduces nothing by construction and the second resets the deleted counters inside its own scope |
| `BEERS_PRC_STATS` | default path, `-j 1` (file-static) | **print-only**; it found the hash-zero degeneracy of the parallel-row detection (one bucket holding most rows, every comparison in it refused) | switch | Per-call `detectParallelRowsAndCols` statistics to stderr: time split (hash build, itself split into alloc / step-1 scan / index-power table / step-2 mixing, then column side / row side), live and member counts, candidates visited, largest bucket, refusals by rule, parallel checks and reductions achieved, for each of the up-to-5 calls. A third `CHANGE` line gives the nonzero count (and how much of it sits in complementarity rows / member columns) plus a change witness against the previous call on the same `Presolver` object: how many live rows/columns have a bit-identical hash, how many nonzeros sit in the rows that changed, and how many rows/columns the call as a whole deleted. Used to find the hash-zero degeneracy (every row whose nonzeros all sit in singleton columns hashed to 0, giving one bucket that holds most rows, whose all-pairs comparisons are all refused) and to establish that repeat calls re-hash an essentially unchanged matrix. File-static like `BEERS_PRESOLVE_TIMING`, so only meaningful at `-j 1`; the witness keeps two hash vectors alive across calls, so it also costs memory |
| `BEERS_PROBING_TRACE` | default path | print-only | switch | Presolve probing trace (`presolve/Presolver.cpp`) |

## Environment variables by subsystem

The variables below are grouped by subsystem and follow the same column
convention.

### Complementarity presolve rules (`presolve/PresolveComplTighten.cpp`)

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_DEBUG_PRESCAN` | whenever the C6 prescan fires | print-only | switch | Prints the prescan's infeasibility certificate |
| `BEERS_COMPL_FBBT_ROUNDS` | default path | **not measured in isolation**: no whole-set A/B; [propagation_hardening.md](propagation_hardening.md) records that sweeping it did not implicate it in the known wrong answers | int, **default 2**; `0` restores one-level certificates | Scratch (C2) FBBT rounds run before the pair rules of each tighten call (`complFbbtRounds` in `PresolveComplTighten.cpp`) |
| `BEERS_COMPL_FBBT_LOG` | default path | print-only | switch | Per-fixing evidence log, in ORIGINAL indices, for the complementarity tighten rules (`complFbbtLog` in `PresolveComplTighten.cpp`) |

### Heuristics: greedy, rounding, node budgets (`beers/core/*`, `kkt_heuristics.h` and the drivers)

Everything in this section runs in both relaxations: under the internal
`-r mip-lp` (`BEERS_ALLOW_MIP_LP=1`) greedy/completion, rounding, root and
node PADM, DVS and the user heuristics run also when the leader has integer
columns ([heuristics.md](heuristics.md#mip-lp-heuristics)).

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_GREEDY_DEBUG` | default path | print-only | `0`/`1`, default 0 | `[greedy-dbg]` seed / move / C1.d / follower-status traces on **stderr**, plus the per-seed budget (`phase / n_seeds / time_cap / remaining`) and each follower solve's `limit=` vs actual wall -- the pair that diagnosed the cumulative-clock bug above (`bilevel_greedy.h`) |
| `BEERS_FC_DEBUG` | default path | print-only | `0`/`1`, default 0 | Per-run `[greedy-root]` completion trace on **stderr**: which leader seed won, the number of coupling rows, and the tie-break's own accounting -- `seed=`, `coupling_rows=`, `hpr=`, `total=` (the `lp2_*` counters went with LP2) |
| `BEERS_ROUND_DEBUG` | default path | print-only | `0`/`1`, default 0 | `[round-dbg]` traces (the polish line prints status, objective, simplex iterations, LP-interface work and the `wall_limit` the solve got, all from the `LpSolveResult`/`LpSolveRequest`, so on every backend; `polish skipped: fire deadline reached` when a fire's wall deadline has passed before a solve) plus polish-model `output_flag` (`bilevel_rounding.cpp`) |
| `BEERS_ROUND2_DIFF` | default path | print-only | `0`/`1`, default 0 | `[round2-diff]` on **stderr**: one line per rounding fire with FNV-1a fingerprints of its input point, its output point, and -- the direct instrument -- the polished candidate's PRODUCER (`src=`) and in/out point fingerprints. Comparing OUTPUTS is the wrong instrument and this was learned by running it: on `general30-20-10-20-20-10` the control arm's two fires agree on input but their objectives differ at 1e-13 and the output fingerprints differ, because `polish_` is a persistent `Highs` and the second solve warm-starts from a basis the intervening `round-cand` fires moved. That is path dependence, not information. `src=` answers the actual question |
| `BEERS_HEUR_ATTR` | default path | print-only | `0`/`1`, default 0 (**implied by `BEERS_HEUR_INJECT_DEBUG`**) | `[heur-attr]` on **stderr** (the B&B table goes to `cout`, so the two never interleave): **one line per ENGINE per instance**, fixed field order and fixed field count, so a 400-instance sweep aggregates with one `awk`. `BEERS_HEUR_INJECT_DEBUG` alone answers "who won the injection" -- one line per PASS, which cannot say what the engines that did NOT win were worth, and that is exactly what a diminishing-returns rule has to know. Fields: `phase=` (`root` \| `sepa`), `engine=`, `secs=`, `found=`, `obj=`, `verdict=`, `entry=`, `best_before=`, `d_entry=`, `d_best=`; undefined objectives print `inf`. **TWO reference points, deliberately.** `entry` is the incumbent as the PASS started and decides `verdict` (`NONE` \| `CREATED` \| `IMPROVED` \| `DOMINATED`). `best_before` is the best objective in hand when THAT engine started -- entry plus every earlier engine's find -- and it is what makes re-derivation legible: on `tbfp-network_0_100` every engine reports `CREATED 67.9797` against `entry=inf`, and only `d_best=0` says that `greedy-sweep` spent its time re-deriving `greedy-root`'s own answer. No instance field: a sweep writes one log per instance, so prefix with the filename (`for f in *.log; do sed -n 's/^\[heur-attr\] /'"${f%.log}"' /p' $f; done`) (`heuristic_report.h`, `emit_attribution`) |
| `BEERS_HEUR_INJECT_DEBUG` | default path | print-only | `0`/`1`, default 0 | `[heur-inject]` on **stderr**: which candidate won the injection, its objective, and whether the win **CREATED** the first feasible point (entry bound infinite) or **IMPROVED** one that already existed, with the delta. Not cosmetic: both complementarity probes are hard-gated on an incumbent existing (`BranchAndBoundData.cpp`) and `upper_limit` only ever drops in `addIncumbent`, so a better incumbent is a tighter cutoff and refutes strictly more pairs. Any rule that skips a producer has to know which of the two it is skipping . **Implies `BEERS_HEUR_ATTR`**, so one knob turns on the whole picture: the winner line plus one line per engine |
| `BEERS_NODE_HEUR_DRY_MAX` | default path | **not measured in isolation** | int, **default 8** | Consecutive dry Dive callbacks after which the built-in node heuristics latch off (`heuristic_latches.h`; read once per solve, from the solve's snapshot, in `HeuristicOptions::resolve`); the `[node-heur]` status message requires `-V`. User-defined node heuristics keep their own budgets and continue running |
| `BEERS_PADM_PROBE` | default path | **POSITIVE** at 0.4: the smallest probed fraction that lets a slow first alternation finish (nursesched-sprint02) and changes no incumbent where the probe fires. Evidence: [heuristics.md](heuristics.md#padm-root-stopping-rule-measured), [measured_negatives.md](measured_negatives.md#root-padm-probe-fractions-below-04) | float, **default 0.4**; `0` disarms | Fraction of padm-root's budget after which a run that has closed zero ADM alternations is aborted (`padm_driver.h`, `padm_run_root`; read once per solve, from the solve's snapshot, in `HeuristicOptions::resolve`) |
| `BEERS_COUPLING_DIAG` | default path | print-only | `0`/`1`, default 0 | Prints the greedy coupling-gate numbers (`ul_rows`, rows with LL vars, `coupling_frac`) (`heuristic_manager.cpp`) |
| `BEERS_STRATCUT_DIAG` | default path, with or without `bilevel_strategy_value_cuts` (it separates the family at the published LP point itself) | print-only | `0`/`1`, default 0 | `[stratcut-diag]`: strategy-value family-cut violation at the root LP and up to 20 node LPs (`strategy_cuts.cpp`) |
| `BEERS_PADM_NODE_TRACE` | `bilevel_padm_node` on; every node PADM run | print-only | `0`/`1`, default 0 | One `[padm-node-trace]` line per node PADM run on **stderr**: run number, node count and depth, incumbent bound, the start point's objective and complementarity census (pairs, pairs with both sides nonzero, nonzero duals and slacks, dual mass, largest product), budget and starting penalty, then the run's iterations, status, stop limit, penalty updates, best bound, ticks, effort and wall time (`padm_driver.cpp`) |

### Deterministic effort (`beers/util/det_effort.hpp`)

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_DETERMINISTIC` | bilevel driver and budgets | **not measured in isolation**: it gives backend-local repeatability; the `=0` arm is the instrument for an A/B of wall clock against work budgets ([determinism.md](determinism.md)) | `0` uses wall budgets, **default 1 at every thread count** | Selects LP work budgets independently of thread count. Single-thread runs use serial scheduling; parallel runs retain work budgets but are not deterministic. Backend work caps and the heuristic ledger's accounts independent of preparation/phase wall time. Single-thread runs with fixed build/backend/seed/settings repeat before the global hard wall deadline binds. User callbacks must themselves be deterministic. [Contract](determinism.md#current-contract) |
| `BEERS_TICKS_PER_SEC` | deterministic budgets | **not measured in isolation**: the default is a calibration on the HiGHS simplex (HEkk), and work budgets are not comparable across backends ([determinism.md](determinism.md#calibration)) | finite positive float, **default 2.1e8** | Policy work units per nominal budget second, in HiGHS ticks. |

### Root complementarity probe internals (`beers/bnb/BranchAndBoundData.cpp`, `ProbeEnvConfig`)

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_PROBE_TRACE` | default path | print-only (the `probeEnv().trace` sites plus the `trace_time` accumulators) | switch | Stderr probe traces (`ProbeEnvConfig` in `BranchAndBoundData.cpp`) |
| `BEERS_SEP_TRACE` | default path | **print-only** diagnostic of the probe-efficiency work; it showed why no separation stall fires (the bound creeps up a little every round, so neither the direction stall nor the bound stall triggers) | switch | Stderr trace of the root separation loop |
| `BEERS_COMPL_ROWDIRTY_CHECK` | default path (row-pair propagation) | **soundness instrument**: recomputes the full scan and asserts the dirty set found the same pairs. Expensive; diagnostic only | switch | Validates the row-pair dirty set against a full rescan (`VariableDomain.cpp`) |

#### Probe efficiency configuration

The configuration of the probe pass -- dead-tail abort,
propagation-only sweep, probe reduced-cost fixing, iteration cap 200,
cap-out pause after 3 capped solves -- is fixed in code
(`kProbeTailMin`, `kPropsweepWork`, `kProbeCapout` in `ProbePass.cpp`,
`kProbeIterLimit` in `ComplProbeSettings.h`; the sweep and the reduced-cost
fixing always run with the probe).  **POSITIVE**: the configuration shortens
the probe passes without changing a solved status or an objective; the
iteration cap carries most of the gain, and the rest pays on the instances
that run a real probe pass (many instances never do: solved at the root,
infeasible, or without pairs after presolve).  The choice of each constant:
[compl_probe.md](compl_probe.md#cap-out-pause-measured-on-434-default-3),
[compl_probe.md](compl_probe.md#probe-iteration-limit-200).

### Root primal stack: dual-vertex search, complementarity RINS

Three root primal heuristics, all default
ON (`beers/bnb/root_primal.hpp`).  Mechanisms, measurements and the dead ends are in `heuristics.md`
("Root primal stack").  **Budgets:** every budget of the stack is in the
unit every heuristic budget uses -- EFFORT seconds under
`BEERS_DETERMINISTIC` (default on at every thread count: backend work at the calibrated tick
rate, every LP tick-clamped, the `-t` wall only a safety net), wall seconds
with `BEERS_DETERMINISTIC=0`.  The work models were calibrated on an M2
laptop; backend-local work budgets are not comparable across engines.  DVS points
publish under `Src` letter **`W`** ("Dual vertex search" in the Src
legend; "DVS (seeded)", "DVS (root LP)", "DVS (no point)" in the root
heuristics table -- the suffix names WHAT THE WALK IS SEEDED FROM, which
is the real difference between the three: an existing bilevel-feasible
point, the root LP vertex, or nothing at all (feasibility phase first).
"DVS (lane)" (`dvs-lane`) is the seeded walk once more, from a root PADM
lane's point (`bilevel_padm_lanes`) when that beats the chain's own source.
It deliberately does not name the call site: `dvs-fallback`'s early call
point fires inside the lane, ahead of PADM, so a position-based name
would be wrong for it).  CLNS publishes under **`N`** ("Complementarity RINS"; row
"CLNS").  It has its own letter because it publishes through a
`NodeSearch` dive, which under the generic **`H`** would make it
indistinguishable from a stock HiGHS heuristic, which also publishes node-0
incumbents under `H`.  Its table row is
printed by the ladder itself, so it sits where the ladder RUNS: after the
root chain's table, before the complementarity probe.

**The stack is DEFAULT ON.**  Its switches are the options
`bilevel_dvs_seeded`, `bilevel_dvs_root_lp`, `bilevel_dvs_no_point`,
`bilevel_clns` and `bilevel_root_dual_overlay` ([Feature
controls](#feature-controls); the umbrella `bilevel_root_heuristics` turns
off the whole root chain): `bilevel_clns=off` is the stack without CLNS,
`bilevel_dvs_seeded=off` without the seeded walk.  The remaining
configuration is read in one place, `beers/bnb/root_primal.hpp`, where
each default is the value the solver runs ([heuristics.md](heuristics.md),
"Root primal stack").

The per-call cost lines print with `-V` or
`BEERS_ROOT_PRIMAL_LOG=1` only, like every other bracket-tagged diagnostic.

**POSITIVE**: the stack finds the root optimum on many instances where the
chain without it misses it, at no change of solved status or run time
([heuristics.md](heuristics.md), "Root primal stack").

| Variable | Gate | Values | Meaning |
|---|---|---|---|
| `BEERS_ROOT_PRIMAL_LOG` | any part | `0`/`1`, default 0 (`-V` implies it) | One line per call with the heuristic's own cost: `[dvs-seeded]`, `[dvs-rootlp]`, `[dvs-nopoint]` (LPs, LP iterations, simplex ticks, `eff=` effort, `time=` wall), `[clns]`, `[root-overlay]`, `[root-stack]` |
| `BEERS_DVS_TIME` | seeded, root-LP, lifted and lane DVS | effort s, **default 1.0** (`0`/`off` gives a zero cap) | Cap per call: the heuristic ledger's per-call cap C of DVS, read once per solve, from the solve's snapshot (`HeuristicOptions::resolve`) |

Fixed values (no knob):
DVS walk parameters (tabu patience 300, 30 fresh LPs per move scanned in
residual order with first improvement, 3 degenerate moves, 5000 moves;
the dry window checked per candidate), the lane's relative dry window and
its expensive-root-LP skip (4x), the fallback's start presolve / dual-start
IPM, CLNS strict pinning and its 100-node dry stop, the overlay clamp
(0.02) and minimum root LP (4 effort s), and the wall safety factor
(`kHeurWallFactor` = 5, `root_primal.hpp`).  The measurements behind them
are in `heuristics.md`.

### Complementarity-cut diagnostics

`BEERS_CANDSTAT` and `BEERS_FLOORSTAT` count node separation only, so under
the default `-C root` they print zeros; `BEERS_CUT_DIAG`, the round and loop
histograms of `BEERS_DEPTHSTAT` and `BEERS_DBGSOL_LPSCAN` also act at the
root.  The mechanism they tune carries an explicit negative: node
separation costs about what it saves, and no cuts at all beat root and node
separation ([measured_negatives.md](measured_negatives.md#node-complementarity-cuts-their-globalization-and-root-bound-product-cuts)).

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_CUT_DIAG` | counters fire on both passes; print-only | print-only | level 0-2: `1` the statistics, `2` also per-cut `[cutrow]` lines; default 0 | `[cutdiag]` end-of-solve summary (`ComplementarityCuts.cpp`) |
| `BEERS_CANDSTAT` | `-C node`/`both` — **every increment is `!atRoot`** | print-only, and under the default it prints an all-zero line | switch | `[candstat]` candidate accounting (`ComplementarityCuts.cpp`) |
| `BEERS_FLOORSTAT` | `-C node`/`both` — incremented only inside `selectNodeCuts` | print-only; nothing prints under the default | switch | `[floorstat]` score-floor accounting at the end of the solve: node rounds, candidates, the share that cleared the floor, rounds where all passed |
| `BEERS_DEPTHSTAT` | `[depthstat-cut]` is node-only; **`[depthstat-round]`/`[depthstat-loop]` DO fill on the default path** (`CutSeparation.cpp`) | print-only | switch | Two histograms: `[depthstat-cut]` (`ComplementarityCuts.cpp`) per top-level solve of a model with pairs, at the end of that solve; `[depthstat-round]`/`[depthstat-loop]` (`CutSeparation.cpp`) of the same solve, after it; the variable is read when a solve starts |
| `BEERS_DBGSOL_LPSCAN` | **`HIGHS_DEBUGSOL` build** AND `debugSolActive`; root and node separation (`separateLpSolution`) | soundness instrument | `0`/`off` disables, **default off** (shared word parser, latched once in a `static`) | Scans all LP cut rows against the DebugSol reference (`ComplementarityCuts.cpp`) |

### Node LP, propagation and simplex (`beers/bnb/LpRelaxation.cpp`, `VariableDomain.cpp`, `simplex/`)

The in-tree LP solver is pristine HiGHS 1.15.1 plus work counters, three
correctness fixes, a debug-level gate and the bilevel code
([untuned_lp_side.md](untuned_lp_side.md)); it has no tuning switches. The
`BEERS_PROP_*_SHADOW` diagnostics below are MIP-domain code.

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_PROP_ROW_SKIP_SHADOW` | every entry the pre-test examines | **soundness instrument**: a shadow computation, no speedup | nonzero enables, **unset/0 = off** | Evaluates the row pre-test of `VariableDomain::propagateRowUpper/Lower` without skipping and prints `[prop-row-skip-shadow] tests / would-skip / mismatches` at exit (and `[prop-row-inf-skip-shadow]` for the one-infinity pre-test); a mismatch is a would-skip entry the full computation accepted. The pre-test skips an entry whose possible bound move `slack / \|a\|` covers the column's whole range and exceeds `epsilon` (plus the relative-improvement clause and the one-infinity side's infinite entry), with a `1e-12` relative margin, so deductions, their order and `prop_work_` are those of the full loop ([contract and measurements](lambda_probe_propagation.md)). While a shadow runs, a row whose two sides both propagate is scanned per side instead of once (`propagateRowBoth`), so the shadows also check the one-scan path. The identity oracle of ctest `beers_lambda_probe_propagation_identity`. |
| `BEERS_PROP_FUSED_CAPACITY_SHADOW` | every fused scan | **soundness instrument**: a shadow computation, no speedup | nonzero enables, **unset/0 = off** | Recomputes the capacity threshold in `recomputeCapacityThreshold` after every fused propagation scan (`VariableDomain::propagate()` computes it inside the first full scan of a model row), keeps the recomputed value and prints `[prop-fused-capacity-shadow] checks / mismatches` (bitwise) at exit ([contract](lambda_probe_propagation.md)). The identity oracle of ctest `beers_lambda_probe_propagation_identity`. |
| `BEERS_PROP_ROW_ANCHOR_SHADOW` | every anchored long-row lookup (`VariableDomain::anchoredRowScan`: model rows of >= 1024 entries whose scanned sides each have one infinite contribution) | **soundness instrument**: a shadow computation, no speedup; assert-enabled builds always run the check; ctest `beers_policy_gate_anchor` (nexp-150-20-8-5_0_100) compares the lookups and finds no mismatch | nonzero enables, **unset/0 = off** | Compares every anchored lookup with a full scan of its row (capacity threshold and the single infinite entry of each scanned side) and prints `[prop-row-anchor-shadow] lookups / mismatches` at exit. The anchored scan itself has no switch: it is bitwise the full scan by construction, see [lambda_probe_propagation.md](lambda_probe_propagation.md) |
| `BEERS_COUPLING_STATS` | default path | print-only | switch | Per-node-LP Schur-border coupling histograms (`LpRelaxation.cpp`) per top-level solve of a model with pairs, its sub-MIPs included, at the end of that solve; the variable is read when a solve starts |

### Node-LP engine (`BEERS_LP_*`)

The engine's design, the measured reason for each default and the report
lines are in [beers_lp.md](beers_lp.md); its contract in
[beers_lp_design.md](beers_lp_design.md). The engine and its routes are
feature controls (`bilevel_simplex_solver`, `bilevel_node_lp_cold_solves`,
`bilevel_node_lp_padm_blocks`; see [Feature controls](#feature-controls)); the variables below are its
diagnostics. Every name below is read once
per process (`beers::lp::Config::defaults()` for the engine, `BeersLpAdapterConfig::get()`
for the adapter, the probe and face configs of the relaxation), so it must
be set before the solver starts. Each is read with its kind from the
[table of kinds](#kinds-of-the-environment-variables); the engine, which
includes nothing outside `beers/lp`, parses with its own copy of the same
syntax (`beers/lp/Env.cpp`), and the entry points refuse a value that does
not parse before any solve.
The engine and adapter names are inert when the HiGHS simplex is selected
(`bilevel_simplex_solver=highs`); `BEERS_LP_PROBE_LOG` (a census of every
probe pass) and `BEERS_LP_DUMP` (LP request dumps) act on every backend.
A malformed `BEERS_LP_DUMP` is refused like any malformed value (exit 1 at
startup, the solve's error in a library). The engine has one control per route
and no tuning knobs: its numbers are constants at their measured or
documented defaults.
The engine has no build option: its two call-path settings, the
`-Bsymbolic-functions` link of the shared `highs` target (Linux, GNU /
Clang) and the forced-inline `iterate()` steps (`BEERS_LP_LOOP_STEP`), are
unconditional and bitwise (the timing recovery study, [beers_lp.md](beers_lp.md);
[beers_lp.md, section 10](beers_lp.md#10-invariants-and-the-tests-that-pin-them)).

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_LP_NODE_LP_REPORT` | every backend that used a route | print-only | switch | Each backend prints its `BEERS_LP_*` lines once. [Report lines](beers_lp.md#6-report-lines) |
| `BEERS_LP_TIMERS` | engine kernels | print-only | switch; default off in the solver, on in the engine unit tests (`TestBeersLpNodeLp`, `TestBeersLpDualSimplex`, `TestBeersLpFactor`) and `beers-lp-cleanup-replay`, which report the counters; the same parse everywhere | Kernel cycle counters (x86-64 builds); the `*gcycles` report fields. |
| `BEERS_LP_SOLVE_LOG` | engine solves | print-only | `<path>` | One line per solve: cold entry, entry infeasibilities, perturbed columns, iterations, status. |
| `BEERS_LP_ITLOG` (`BEERS_LP_ITLOG_VARS`) | engine dual iterations | print-only | `<path>`, appended; `v1,v2,...` | One line per dual iteration (rho / alpha densities, leaving weight and violation, ratio-test outcome) and per solve entry; `_VARS` adds those variables' state at each entry. |
| `BEERS_LP_DRIFT_LOG` | engine refactors | print-only | switch | One stderr line per refactor with the measured drift. |
| `BEERS_LP_PERTURB_LOG` | engine loads | print-only | switch | The entry perturbation's magnitude range per load. |
| `BEERS_LP_PROBE_LOG` | probe passes | print-only | `<path>` | `PROBELP` per probe LP solve, `PROBEPASS` per pass, `PROBEDEC` with the pass's sorted decided sides (compare runs as sets). |
| `BEERS_LP_DUMP` | every LP solve request of an LP on its solver object (`BeersObjectLp::solve`: every LP of the MIP and bilevel layers), either simplex solver, any preset | print-only (the ctest checks status, bounds, nodes, LP iterations and ticks against a run without it) | `<dir>,<class>:<occurrences>[,...][,stop:before\|stop:after]`; classes `root`, `tree`, `probe`, `cleanup`, `face`, `other`, `any`; occurrences `N`, `N-M`, `%K`, `all` | Writes each selected request (model as the backend holds it, start basis, request fields, native option deviations, then the outcome) to `<dir>/<class>-<occurrence>.blpd`; `stop:` ends the process once every (finite) selection is written. Replayed by `beers-lp-replay`. [LP request dumps](lp_request_dump.md) |

### SD root aggregation (`beers/bnb/SdRootAggregate.cpp`)

`addSdRootAggregateModelRows` is called unconditionally from
`finalizeRootModel()`, self-gating only on `submip` and `tmpl.aggregate_root`,
so the first four rows below tune the LIVE DEFAULT path.

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_SD_ROOT_AGG_DEBUG` | default path | print-only | level 0-2: `0` silent, `1` the debug lines, `2` also the full support | Corner-row dumps and `runSetup` infeasibility dumps (`SdRootAggregate.cpp`, plus two sites in `BranchAndBoundData::runSetup`) |
| `BEERS_SD_GATE_MIX` | default path (the SD block coverage gate) | **NEUTRAL**: `0` (the classic gate alone) is sound, only weaker. A classic gate demands a classic overestimator (OE1/OE2, both needing a finite `C_p x` box) per link, so it discards the whole root SD block (`bilevel_sd_root_block`) whenever a link's `C_p x` box is open but its `D_p y` box closed, although the template carries and `SdRootAggregate` emits the compl-substituted C1/C2 forms for exactly that link. On the benchmark set the rule is inert by construction: without a lambda range every newly acceptable link has a free dual, so C1/C2 (which need a finite lambda corner) decline too. It changes the verdict only where a link has an open `C_p x` box, a closed `D_p y` box and a finite lambda corner (`synth_gatemix`; neos-1122047 under an oracle that supplied finite lambda boxes, a measurement hook not in the code, where the classic gate skipped every compl-only link) | `0` uses the classic-only (OE1/OE2) gate; **default 1** | A link is covered when ANY of the four families covers it: classic OE1/OE2 (finite `C_p x` box) or the compl-substituted C1/C2 the template always carries (finite `D_p y` box). Applied by the root gate in `deriveSdBlockAndCorners` (`SdRootAggregate.cpp`), the only coverage gate, and by the stored-box protection policy (`sdTemplateCoveredOnStoredBoxes`); each accepted link then really gets an emitted facet, so no term is silently dropped |

### Diagnostics and internal transport

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_ALLOW_MIP_LP` | `-r mip-lp` (CLI) and `RelaxationMode::MIP_LP` (`KktReformulation` constructor) | -- (an internal switch, no feature control: `mip-lp` is experimental and not offered to users) | **fails closed** (`beers_env_switch`): on = `1`, `on`, `true`, `yes` (any case) or any nonzero integer; off = unset, `0`, `off`, `false`, `no`; anything else -- the empty string, whitespace before or after a value, trailing characters, an integer outside the range of `long` -- is not a switch: the entry points refuse it as any malformed value, and the constructor, which a library caller reaches before `Solver::solve`, refuses with `BEERS_ALLOW_MIP_LP='<value>' is not understood` in front of the refusal (the value shown as every value is) | Admits the internal `mip-lp` relaxation for development and tests (`KktReformulation::mip_lp_allowed`). Without an on-value the CLI refuses `-r mip-lp` with exit 1 before the instance load and the constructor throws |
| `BEERS_TEST_PADM_LANES_SEQUENTIAL` | `bilevel_padm_lanes` on, root PADM on | no feature control | `1` = on, unset = off | Runs the two PADM twin lanes one after the other on the root pass's timeline, at any `-j`, with the budgets they have in parallel |
| `BEERS_LOAD_TIMING` | default path | print-only, but it is the instrument that found the MPS-reader load front | `0`/`1`, **default 0** | Per-step `[load]` wall-time lines: aux parse / MPS parse / post-processing (`instance_loader.cpp`) |
| `BEERS_LP_SLOW_LOG` | every solve of an LP on its solver object (`BeersObjectLp::solve`: every LP of the MIP and bilevel layers) | **print-only**; it locates the time-limit overruns of long solves (in the large-LP probe study, the supportcase6 overrun from an unlimited IPM recovery) | `S` or `S,bt` (seconds; unset: off) | One stderr line `LPSLOW s= hints= tlim= ilim= status= it=` plus `LPSLOW+ method= ipm= xo= start= presolve=` per solve longer than S seconds, on every exit of the solve (request hints, time limit handed in, outcome, method, iterations, start and presolve choice); the suffix `,bt` adds the caller's backtrace where the C library has `backtrace_symbols_fd` (glibc, macOS; ignored elsewhere). |
| `BEERS_BRANCH_TRACE` | every complementarity branching decision | print-only | switch | One stderr `[btrace]` line per pair-branching decision (`ComplementarityBranching.cpp`; see `branching_policies.md`) |
| `BEERS_BNB_PLOT` | live log rows enabled (interactive terminal) | print-only | `1`/`on` enables, **default off** | Live tree chart of dual and primal bound pinned above the log footer once the tree starts (`log_layout.cpp`, drawn by `beers/app/TerminalFooter.cpp`) |
| `BEERS_DEBUGSOL_FILE` | **`HIGHS_DEBUGSOL` build** | **soundness instrument**, do not delete: the binary's only plumbing to the debug-solution machinery, the primary soundness instrument | file path | Supplies `mip_debug_solution_file` in `HIGHS_DEBUGSOL` builds (`DebugSolution.cpp`) |
| `BEERS_SDTEST_DEBUG` | `beers-test-sd-bound` binary (ctest) | test-only | switch | Per-sample primal/dual LP status + objective to stderr in `TestSdBound` (`beers/check/TestSdBound.cpp`). Omitted from the grouped `BEERS_SDTEST_*` row above |
| `BEERS_TEST_LP_COST_CAPTURE`, `BEERS_TEST_LP_DUMP_FAIL`, `BEERS_TEST_LP_FULL_VERIFY`, `BEERS_TEST_LP_FUZZ`, `BEERS_TEST_LP_FUZZ_LANE`, `BEERS_TEST_LP_FUZZ_SEEDS`, `BEERS_TEST_LP_FUZZ_TRIALS`, `BEERS_TEST_LP_MIXED_FORCE`, `BEERS_TEST_LP_PARTS`, `BEERS_TEST_LP_PATH_DIAG`, `BEERS_TEST_LP_PFI_FT`, `BEERS_TEST_LP_PRIMAL_ONLY`, `BEERS_TEST_LP_PRIMAL_TRIALS`, `BEERS_TEST_LP_ROW_CONFIGS`, `BEERS_TEST_LP_ROW_LOG`, `BEERS_TEST_LP_ROW_NO_GHOST_DRAW`, `BEERS_TEST_LP_VERIFY_CROSSCHECK` | the Beers LP unit-test programs (`TestBeersLpDualSimplex`, `TestBeersLpFactor`, `TestBeersLpPrimal`); the solver does not read them | test-only | per name: switches, counts, seeds, paths | Select test parts, fuzz trials and seeds, stricter verification and diagnostic output of the engine's unit tests ([beers_lp.md](beers_lp.md)) |

## HiGHS options added by the fork

Every option Beers adds to the registered options that is not a feature control. `-o name=value`, an options file and the C API set them like any other option. (`TestFeatureControls docs` checks this table against the option records: one row per record, with its type, default and range.)

| option | type | default | range | meaning |
|---|---|---|---|---|
| `bilevel_complementarity_branching_policy` | string | `""` | -- | The rule that scores the complementarity pairs a node can branch on: `max-product` (also the empty default), `pseudocost`, `probe`, `maxminviolation`, or a rule the application registered. `-b` is its shorthand, in front of the option list; the banner's `Branching` row shows it; the registry is in `beers/bnb/ComplementarityBranching.h`. |
| `bilevel_complementarity_branching_point` | string | `""` | -- | The point the branching candidates are built from: `node` (the node LP point), `face` (a canonical point of the node LP's optimal face) or `auto` (also the empty default: decided once per solve, on the root LP before the root separation loop; `node` on a model with integer columns, in a sub-MIP and under a `bilevel_node_relaxation` other than `default`). `node` needs no auxiliary LP and gives every policy exactly the node LP's values; `face` computes the face-canonical point at every pair-branching node outside heuristic dives (dual-side objective, λ-cleanup skipped while used); `auto` chooses between the two as described under `BEERS_FACE_CANON_STATS`. While the face point is in use (`face`, or `auto` when it chose it) the root of the main solve separates no complementarity cuts (`bilevel_compl_root_cuts`); `node` keeps them, a sub-MIP keeps them (it runs no root hook), and so does the root under a `bilevel_node_relaxation` other than `default`. The decision of `auto` is the run log's `Branching point` row, printed in the root block before the `Separation` row (`face solution (automatic), no root compl. cuts` when root cuts are selected); with `face` the banner's `Compl. cuts` row says `no root cuts: face point`; a strategy the application registered (`ComplementarityBranchingPointRegistry`) is accepted by name. The `literature` preset sets `node`. An unknown name warns at MIP set-up and resolves as empty. `-V`'s `[config]` line prints the resolved `point=`. ctest `beers_unit_compl_branching` (`compl-branching-point-*`) |
| `bilevel_complementarity_cut_limit` | integer | `10` | [0, inf] | The largest number of complementarity intersection cuts one separation round adds, 0 meaning the default of 10. The pairs are taken in order of their violation s_i λ_i, the most violated first. |
| `bilevel_complementarity_cut_frequency` | integer | `1` | [0, inf] | How often node separation adds complementarity intersection cuts: at every k-th branch-and-bound node (1 at every node), and 0 switches the cuts off. Root separation adds them whenever k is at least 1. The banner's `Compl. cuts` row shows k when node cuts are on (`-C node`, `-C both`). |
| `bilevel_best_bound_node_interval` | integer | `0` | [0, inf] | How often the search takes the best-bound node from the queue to raise the dual bound: at every k-th pop (1 always), 0 meaning the default of 10. |
| `bilevel_max_tree_memory` | double | `inf` | [0, inf] | A deterministic cap, in MB, on the estimated memory of the open nodes: the solve stops with `Memory limit reached` (exit 7) when the estimate reaches it, and `inf` sets no cap. `--memory-limit <GB>` is its shorthand (at the end of the option list). The estimate (`NodeQueue::estimatedBytes()`) counts 72 B per stored domain change plus one `OpenNode` slot per node; it depends on the queue's contents only, so the stop is deterministic, and it runs about 1.6x above the queue's resident size: a conservative cap, not a bound on the resident set. In the asynchronous parallel tree (`-j >= 2` on a pair model) it also counts the workers' live and public queues, which hold the open nodes there: a worker that sees the estimate reach the cap stops at its next limit check, and the run ends with the same status, warning and frontier in the report as at one thread; which node the stop comes at depends on timing at `-j >= 2`. The status and exit code are those of `bilevel_min_free_memory`. |
| `bilevel_min_free_memory` | double | `-1` | [-1, inf] | A floor, in MB, on the memory still available to the process, -1 (the default) meaning automatic and 0 switching the check off. The solve stops with `Memory limit reached` (exit 7) when less is available while the process holds at least 1 GB; the automatic floor is max(2048 MB, 3% of the total). The available memory is `min(MemAvailable, cgroup headroom)`, cgroup v1 and v2 both read (`beers/util/MemoryProbe.h`); `checkLimits` stops the MIP with `HighsModelStatus::kMemoryStop`, and the 1 GB gate makes the process that grew the one that stops. It is read at most once per 0.25 s of solve time; sub-MIPs do not test it. In the asynchronous tree every worker tests it at each pass of its loop (after each plunge, at each idle poll), so the stop does not wait for worker 0's next pause (ctests `beers_free_memory_floor_j1` and `_j2`, in which an LD_PRELOAD helper makes the probe's resident-set reading (`/proc/self/statm`) show first 1000 MB, under the gate, then 1200 MB inside the tree, and which require the memory status and one floor warning naming the 1200 MB). **Not deterministic**: the stop depends on what else runs on the machine, so benchmark runs that need reproducibility also pass `--memory-limit`. It guards runs such as `tree-25_3-3-3_002` under `--preset literature`, whose open-node storage grows by about 15 MB/s. |
| `bilevel_padm_node_frequency` | integer | `50` | [1, inf] | How often node PADM runs: at every k-th evaluated open node, k at least 1. The switch of node PADM is the feature control `bilevel_padm_node`; the banner's PADM row shows the frequency (`nodes every k`), and without node PADM a setting prints a `Notice` that it has no effect. The node query frequency of the MIP (`Highs::setMipNodeQueryFrequency`) is k whenever the built-in node engines run ([heuristics](heuristics.md), "Node cadence"). |
| `bilevel_verbose` | bool | `false` | -- | Writes the verbose run log: the expanded configuration banner and every diagnostic line in brackets, besides the default log. `-V` is its shorthand and the C API's `beers_set_output(p, 1)` sets it. The verbose log adds the raw run banner, the root-timing block, the `[async-tree]` line, the `Src:` legend and the instance-structure diagnostics. It is the one verbosity control: `Solver::solve` and `Solver::print_config_banner` open a `beers::util::VerboseScope` with it (`Solver::run_verbose`) for their own duration, the executable one from the banner through the end of the solve, read alike by every thread (the reader is `beers::util::beers_verbose()`). Code outside every scope (a model built before `Solver::solve`, a HiGHS object driven directly) is quiet; a program that wants it verbose opens a `VerboseScope` itself. The banner, the root-timing block and the `[async-tree]` line print only for a solve with `output_flag` on: a silenced solve writes nothing to `std::cout` (the PADM lanes solve their MIP blocks silenced on their own threads). The environment variable `BEERS_VERBOSE` is a removed variable: setting it stops the run with an error that names this option |
| `bilevel_follower_unboundedness_time_limit` | double | `1` | [0, inf) | The budget, in seconds, of the follower-unboundedness check (`bilevel_follower_unboundedness_check`), a finite value of at least 0: 0 gives the check no budget, so it ends as "check budget exhausted". The seconds are work seconds under deterministic budgets, wall seconds otherwise. An infinite value is a usage error, and with the check off a setting other than 1 prints a `Notice` that it has no effect. `--follower-unboundedness-time-limit` is its shorthand (in front of the option list); the banner's `Follower check` row shows it when it is not 1 or under `-V` |

## Built-in solver options

The options of the solver Beers is built on that a run can set, by the same
routes as every option (`-o name=value`, an options file, the C API,
`setOptionValue`): limits, tolerances, logging and output files.  The
feature controls and the Beers settings with a value are in the two tables
above.  (`TestFeatureControls docs` checks this table against the option
records, as the one above; `mip_debug_solution_file`, a record of builds with
`HIGHS_DEBUGSOL` only, is in neither.)

| option | type | default | range | meaning |
|---|---|---|---|---|
| `presolve` | string | `choose` | -- | Whether the solver's presolve runs on the KKT model: `off`, `choose` (the solver decides) or `on`. `-p` is its shorthand. |
| `solver` | string | `choose` | -- | The method for LPs: `choose`, `simplex`, `ipm` or `ipx`. |
| `parallel` | string | `choose` | -- | Whether the branch-and-bound tree may run in parallel: `off`, `choose` or `on`. The feature control `bilevel_parallel_tree` sets it for a run with two or more threads. |
| `threads` | integer | `0` | [0, inf] | The number of threads, 0 meaning automatic. `-j` is its shorthand, and a run that sets neither has one thread. |
| `run_crossover` | string | `on` | -- | Whether an interior-point solve ends with a crossover to a basic solution: `off`, `choose` or `on`. |
| `time_limit` | double | `inf` | [0, inf] | The limit of the whole run in seconds, from the instance load; the branch-and-bound gets what preparation leaves. `-t` is its shorthand, and a run of the executable or the C++ library that sets neither has 3600 s. |
| `infinite_cost` | double | `1e+20` | [1e+15, inf] | Cost coefficients of at least this absolute value count as infinite. |
| `infinite_bound` | double | `1e+20` | [1e+15, inf] | Bounds of at least this absolute value count as infinite. |
| `small_matrix_value` | double | `1e-09` | [1e-12, inf] | Matrix entries of at most this absolute value count as zero. |
| `large_matrix_value` | double | `1e+15` | [1, inf] | Matrix entries of at least this absolute value count as infinite. |
| `primal_feasibility_tolerance` | double | `1e-07` | [1e-10, inf] | The tolerance on primal feasibility of an LP solution. |
| `dual_feasibility_tolerance` | double | `1e-07` | [1e-10, inf] | The tolerance on dual feasibility of an LP solution. |
| `objective_bound` | double | `inf` | [-inf, inf] | The dual simplex stops once the objective passes this bound. |
| `objective_target` | double | `-inf` | [-inf, inf] | The branch-and-bound stops once an incumbent reaches this objective (exit 9). |
| `random_seed` | integer | `0` | [0, inf] | The random seed of the solve. `--seed` is its shorthand. |
| `user_objective_scale` | integer | `0` | [-inf, inf] | Scales the objective by this power of two before the solve. |
| `user_bound_scale` | integer | `0` | [-inf, inf] | Scales the bounds by this power of two before the solve. |
| `highs_debug_level` | integer | `0` | [0, 3] | The level of the underlying solver's internal debugging checks, 0 meaning none. |
| `simplex_strategy` | integer | `1` | [0, 4] | The simplex variant for LPs: 0 choose, 1 dual (serial), 2 dual (SIP), 3 dual (PAMI), 4 primal. |
| `simplex_scale_strategy` | integer | `2` | [0, 4] | How the simplex scales the LP: 0 off, 1 choose, 2 equilibration, 3 forced equilibration, 4 max value. |
| `simplex_iteration_limit` | integer | `2147483647` | [0, inf] | The iteration limit of a simplex solve of an LP outside the branch-and-bound. |
| `simplex_update_limit` | integer | `5000` | [0, inf] | The number of basis updates after which the simplex refactorizes. |
| `output_flag` | bool | `true` | -- | Whether the solver writes any output at all. |
| `log_to_console` | bool | `true` | -- | Whether the run log goes to the console. |
| `log_file` | string | `""` | -- | The file the run log is also written to, empty for none. |
| `read_solution_file` | string | `""` | -- | A solution file the solver reads, empty for none. |
| `write_model_file` | string | `""` | -- | The file the solver writes the model to, empty for none. |
| `solution_file` | string | `""` | -- | The file the solver writes the solution to, empty for none. |
| `mip_detect_symmetry` | bool | `true` | -- | Whether the branch-and-bound detects symmetry in the model. |
| `mip_allow_restart` | bool | `true` | -- | Whether the branch-and-bound may restart from the root after a presolve with what it learned. |
| `mip_max_nodes` | integer | `2147483647` | [0, inf] | The branch-and-bound stops after this many nodes (exit 8). |
| `mip_max_stall_nodes` | integer | `2147483647` | [0, inf] | The branch-and-bound stops after this many nodes whose estimate is above the cutoff bound. |
| `mip_max_leaves` | integer | `2147483647` | [0, inf] | The branch-and-bound stops after this many leaf nodes. |
| `mip_max_improving_sols` | integer | `2147483647` | [1, inf] | The branch-and-bound stops after this many improving solutions. |
| `mip_feasibility_tolerance` | double | `1e-06` | [1e-10, inf] | The tolerance on integrality and on the feasibility of a branch-and-bound solution. |
| `mip_heuristic_effort` | double | `0.05` | [0, 1] | In the main solve of a bilevel model only `0` has an effect: it switches the branch-and-bound's own (stock) primal heuristics off. With any other value the heuristic ledger admits and charges each stock heuristic call (`StockHeuristicScope`). In a solve without the ledger (a sub-MIP, a PADM block solve, a solve without the bilevel hook) it is the stock rule's share of LP iterations the heuristics may take (`BranchAndBoundData::moreHeuristicsAllowed`). |
| `mip_heuristic_run_feasibility_jump` | bool | `true` | -- | Whether the branch-and-bound runs the feasibility jump heuristic. |
| `mip_heuristic_run_rins` | bool | `true` | -- | Whether the branch-and-bound runs the RINS heuristic. |
| `mip_heuristic_run_rens` | bool | `true` | -- | Whether the branch-and-bound runs the RENS heuristic. |
| `mip_heuristic_run_root_reduced_cost` | bool | `true` | -- | Whether the branch-and-bound runs the root reduced-cost heuristic. |
| `mip_rel_gap` | double | `0.0001` | [0, inf] | The solve stops as optimal once the relative gap between incumbent and bound, \|ub-lb\|/\|ub\|, is at most this value. |
| `mip_abs_gap` | double | `1e-06` | [0, inf] | The solve stops as optimal once the absolute gap between incumbent and bound, \|ub-lb\|, is at most this value. |
| `mip_lp_solver` | string | `choose` | -- | The method for the branch-and-bound's LPs: `choose`, `simplex`, `ipm` or `ipx`. |
| `ipm_optimality_tolerance` | double | `1e-08` | [1e-12, inf] | The optimality tolerance of an interior-point solve. |
| `ipm_iteration_limit` | integer | `2147483647` | [0, inf] | The iteration limit of an interior-point solve. |
| `log_dev_level` | integer | `0` | [0, 3] | The level of the underlying solver's development messages: 0 none, 1 info, 2 detailed, 3 verbose. |
| `solve_relaxation` | bool | `false` | -- | Whether the solver solves the relaxation of the integer parts of a model. |
| `allow_unbounded_or_infeasible` | bool | `false` | -- | Whether a solve may end with the status "unbounded or infeasible" without deciding which. |
| `lp_presolve_requires_basis_postsolve` | bool | `true` | -- | Whether LP presolve skips the reductions after which postsolve cannot restore a basis. |
| `mps_parser_type_free` | bool | `true` | -- | Whether MPS files are read in free format. |
| `use_warm_start` | bool | `true` | -- | Whether a solve starts from a warm start when one is available. |
| `allowed_matrix_scale_factor` | integer | `20` | [0, 30] | The largest power-of-two factor the scaling of the constraint matrix may use. |
| `primal_simplex_bound_perturbation_multiplier` | double | `1` | [0, inf] | The scale of the primal simplex's bound perturbation, 0 meaning none. |
| `presolve_rule_off` | integer | `0` | [0, inf] | A bit mask of presolve rules that may not run. |
| `presolve_rule_logging` | bool | `false` | -- | Whether LP presolve logs how much each rule reduced. |
| `run_centring` | bool | `false` | -- | Whether an interior-point solve runs centring steps. |

## `BEERS_PADM_*` environment variables (`beers/padm/`)

| Variable | Gate | Verdict | Values | Meaning |
|---|---|---|---|---|
| `BEERS_PADM_SOLVER_LOG` | PADM sub-solves run | print-only | `0`/`1`, default 0 | Enable solver logging in the PADM sub-solves. **This is the only route to it**: `-V` does not reach the PADM blocks. Applied in `build_models()`, after `configure_models()` has set the flag off, so it overrides. Expect a full HiGHS banner per ADM iteration per block: ~60 banners on a 20 s 2AP05-13 run, tens of thousands on a 600 s run with node-level PADM. Every PADM instance takes it, the root PADM lanes (`bilevel_padm_lanes`) included: each built instance prints the `[padm-debug]` split and matrix dump to `std::cout` and turns both models' output on. A lane writes from its own thread; nothing redirects `std::cout`, so the lines may interleave but do not race |
| `BEERS_PADM_SUBSOLVE_TRACE` | PADM LP block solves | print-only | switch | One stderr `[padm-sub]` line per LP block solve: block size, status, iterations, wall, update and build (already / 64) ticks, raw scan entries (PRICE/CHUZC/CHUZR), raw LP presolve and postsolve units and the charged work update + build + 0.25 x scan + 26 x presolve + 0.73 x postsolve (the measure `synthetic_ticks()` and the clamp use), the solve's time limit `time_limit` and the limit set on the block's solver object `time_limit_set` (its run clock `run_time0` plus `time_limit`, less the call's time before the set-up; `inf` where no limit was set on the solver object: the request set none, or the engine answered by its own path, which reads the request's relative limit). A MIP block solve prints one `[padm-subsolve] block=... mip status=...` line |

## Appendix A -- parsing

Every variable is read with the parser of its kind
([table of kinds](#kinds-of-the-environment-variables)), and the entry
points refuse a value that does not parse, a number out of its range and an
unknown `BEERS_*` name before any solve; no reader warns.  A switch has one
vocabulary everywhere, so `BEERS_X=0` and `BEERS_X=off` are off for every
switch.  `BEERS_TICKS_PER_SEC` is read as a number; a component driven
without an entry point (a unit test of `BilevelRounding`) refuses a rate
that is not finite and positive itself.

`BEERS_DBGSOL_LPSCAN` is read once per process, not on every node that
contains the reference point.

## Appendix B -- statements elsewhere that this file contradicts

| site | says | why it is stale |
|---|---|---|
| [`internal/presolve_paper_analysis.md`](internal/presolve_paper_analysis.md) (four places) | a separate solution verification (once an environment switch) is the presolve regression check | that file studies an earlier code state; the check is the native `compl. viol.` line in the Solution status block |

## Appendix C -- what could not be established

1. **Cut-usefulness detector reachability.**  The detector genuinely
   runs on the default path (`CutSeparation::separationRound` needs only `compl_mode &&
   num_nodes != 0 && scaledOptimal`; node separation ROUNDS still happen under
   `-C root` because they are gated by `mip_allow_cut_separation_at_nodes`, not
   by the cut mode), so `cutuse_phase_` can latch.  Its one consumer, the
   node-cut stop in `ComplementarityCuts.cpp`, is inert at the default, where node
   cuts are already off.  It could not be
   ruled out **by reading** that a sub-MIP or restart path re-reads the phase.

## The static strong-duality block and the retired flags `-R` and `-X`

The root SD block (`bilevel_sd_root_block`, default on) is the static
strong-duality block that the retired flag `-R` selected in the measured
code; `-R` and `-X` are rejected as invalid options.  The block beats the
lazy SD separator that `-X` switched to, and the solver has no lazy SD
separator ([measured_negatives.md](measured_negatives.md#the-lazy-strong-duality-separator)).
