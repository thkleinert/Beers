# `beers` — Beers, the bilevel solver

Beers is a hard fork of [HiGHS](https://github.com/ERGO-Code/HiGHS) 1.15.1: HiGHS's presolve,
MIP framework, HiGHS simplex and IPX interior point solver run underneath, extended for
complementarity. This directory holds what Beers added and the HiGHS files Beers changed most:
the solver object with its options and model type in `lp_data/`, presolve and the postsolve
stack in `presolve/`, and the MIP solver in `bnb/`.

This directory is Beers, the bilevel solver. Its bodies compile into `libbeers`
together with the HiGHS code in `../third_party/highs/` (so a change here can break the build
of every program that links the library, upstream's unit tests included), and the driver is
`beers/app/RunBeers.cpp`, whose `main` runs the steps of `beers/app/run_steps.h`. The complementarity machinery it depends on lives in Beers' own MIP
layer — see
[Where the rest of the solver lives](#where-the-rest-of-the-solver-lives).

New here? Read [`docs/solver_flow.md`](docs/solver_flow.md) first — the flow through the
solver, in the order it runs.
[`../README.md`](../README.md) is the repository's README: what the solver does, how to
build and run it. [`../third_party/highs/VENDORED.md`](../third_party/highs/VENDORED.md) states Beers'
relation to HiGHS. This file is the map of *this* directory: one line per module, so you
can find the code that owns a given concern.

---

## The 60-second version

Given a bilevel problem — the leader minimizes `c'x + d'y` subject to `Ax + By ≥ a`, where
`y` must be optimal for the follower's LP `min { f'y : Cx + Dy ≤ b, ly ≤ y ≤ uy }` — the
solver replaces follower optimality by its KKT conditions and hands the resulting
single-level model to the MIP layer: HiGHS's MIP solver, extended for complementarity.

The KKT system is linear except for **complementarity**: for each follower row,
`λ_i · (b_i − C_i x − D_i y) = 0`. Rather than linearizing that with binary indicators and
big-M constants, the solver **registers each condition as a pair on the model** and lets the
fork's branch-and-bound enforce it: one child forces the primal side to zero, the other
forces the dual to zero. No binaries, no big-M, no M-dependent numerics.

With `k` registered pairs the tree is worst-case `2^k`, so the currency of every reduction
here is **pairs eliminated (Δk)**, not rows and columns removed.

## Pipeline

```
  .mps(.gz) + .aux
        │
        ▼
  instance_loader ──► InstanceData        data/instance_loader.h
        │                                 data/aux_file_parser.h
        ▼
  LLPresolve  +  ULPresolve               core/ll_presolve.h
    (bilevel-model presolve: exploits     core/ul_presolve.h
     follower optimality — pins bounds,
     skips pairs; never shrinks)
        │
        ▼
  KktModel::build_model                   core/kkt_model.h
    (KKT rows, dual columns, λ bounds,    data/model_builder.h
     pair registration, SD block)
        │
        ▼
  Solver::solve               core/solver.h
        │
        ▼
  Highs::run()  ──►  the fork's MIP stack
    complementarity presolve / branching / cuts / heuristics
```

---

## `core/` — reformulation, presolve, heuristics

| Module | What it owns |
|---|---|
| `kkt_reformulation.h` | The public problem type `KktReformulation`: the constructor from the instance files and the relaxation mode (`LP_LP` or `MIP_LP`), the refusal of any other mode, and the instance. It holds its `KktModel` by pointer. |
| **`kkt_model.h`** | The centre of the solver (`KktModel`, internal, not installed). Builds the KKT LP relaxation from the instance, derives the dual-column facts the dual block is created with, registers the complementarity pairs, owns the SD template, and owns the solve: `run_mip()` is what reaches `Highs::run()`. Start here. |
| `kkt_pair.h` | The record of one column pair of the KKT model: a follower variable at one of its bounds and the dual of that bound. |
| `solver.h` | Thin driver (`Solver::solve`, taking the registered options `BeersOptions` with their settings history): sequences the phases, resolves the run's settings once, owns phase timing, and calls `KktModel::run_mip()`. Holds no model state of its own; owns the heuristic state through `SolverHeuristics`. |
| `instance_check.h` | The final check of the reported point against the instance as loaded: the boxes, rows and integrality from before the bilevel presolve. |
| `status_codes.hpp` | Exit statuses. |
| **Presolve** | |
| `block_basis.h` | The search behind the follower presolve's block bases: which follower blocks have one optimal dual vector for every leader point. An LP proposes a basis, the proof is exact or outward rounded |
| `basis_enclosure.h` | Interval Gaussian elimination: enclosures of the solutions of a sparse linear system, with `interval.h` for the outward-rounded arithmetic |
| `joint_fixing.h` | The search behind the follower presolve's duality fixing: which follower variables sit at their best value at every follower optimum, decided in exact arithmetic |
| `ll_presolve.h` | Lower-level (follower) presolve: duality fixing, follower-row FBBT, the elastic chain, dominated bounds, block bases and empty-D duals. The reduction layer stock HiGHS presolve cannot reproduce, because it exploits *follower optimality*. Results land in the dual-facts table, not on a built model. Spec: [`docs/ll_presolve_spec.md`](docs/ll_presolve_spec.md). |
| `ul_presolve.h` | Leader-side dual fixing for columns fully decoupled from the follower — the one reduction generic presolve must forgo under complementarity. |
| **λ bounds** | |
| `lambda_bound_derivation.h` | Closed-form upper bounds on follower row duals. |
| `lambda_bound_oracle.hpp` | The single place that answers "what is the tightest *certified* λ upper bound", so callers cannot disagree. |
| **Strong duality (SD)** | |
| `dual_bound_provider.h` | Generic interface the SD machinery queries for dual bounds. |
| `gated_network_structure.h` | Structural fingerprint detecting the "gated network" shape (network interdiction), which unlocks the capacity-bound cuts. |
| `strategy_cuts.h` | Strategy-value root cuts for that gated-network structure (`bilevel_strategy_value_cuts`, off by default), and the family-cut diagnostic `BEERS_STRATCUT_DIAG`. |
| **Heuristics** | |
| `kkt_heuristics.h` | `KktHeuristics`, the dispatcher behind the solver-driven heuristic hook: which engines run at which call point (first root LP, separation rounds, end of root, nodes), the adoption of the effective bounds, the node warm-up and dry streak. See [`docs/heuristics.md`](docs/heuristics.md). |
| `root_heuristic_pass.h` | `RootHeuristicPass`, one root heuristic round: the engines in their fixed order with the between-engine budget checks, the PADM lanes, the user heuristics' root slots, the injection and the round's table. |
| `greedy_driver.h` | `GreedyDriver`: the greedy completion at the root and on separation rounds, the polish of its points, the rounding instance both use. |
| `padm_driver.h` | `PadmDriver`: PADM instance build on the KKT model's facts, the root runs and lanes, node PADM and its node scaffold. |
| `dvs_driver.h` | `DvsDriver`: the seeded dual-vertex search, the walks from the root LP point, the no-point fallback. |
| `user_heuristic_host.h` | `UserHeuristicHost`: the calls of the registered user heuristics at the root slots, the separation rounds and the nodes, and the services a call uses (`user_heuristic_services.cpp`). |
| `user_heuristic_call.h` | `UserHeurContext` and `UserHeurSink`: the context and the sink of one user heuristic call. |
| `candidate_injector.h` | `HeurCandidate` and `CandidateInjector`: integrality pre-gate, acceptance gate (`try_candidate`, `inject_best`), KKT point assembly. |
| `heuristic_report.h` | `HeuristicReport`: the root heuristics table, the attribution lines, the heuristics report (-V), display names and source letters. |
| `bilevel_greedy.h` | Follower-response heuristic. For a fixed leader `x`, solve the true follower LP; `(x, y(x))` is bilevel feasible *by construction*. |
| `bilevel_rounding.h` | LP-point rounding: decode a side per pair, round integers, re-solve. A feasible polish is an *exact* bilevel point. |
| `dual_vertex_search.h` | Dual-vertex search (`bilevel_dvs_seeded`): walks the vertices of the follower's dual polyhedron, each giving a pinned KKT LP whose optimum is bilevel feasible, so a simplex pivot there is the coordinated two-pair move single flips cannot make. |
| `solver_heuristics.h` | `SolverHeuristics`, owned by `Solver`: holds the heuristic state (`HeuristicManager`) and the hook the MIP core calls, sets the heuristics up on the KKT model, re-bases their budget and prints their summary. The heuristics read the reformulation only through its const `KktView`. |
| `heuristic_manager.h` | Every piece of root/node heuristic state; one per `SolverHeuristics`, so one per `Solver`. The reformulation keeps none. Holds the parts below as members; each driver gets references to its own engine state and the shared parts only. |
| `heuristic_driver_context.h` | `HeuristicDriverContext`: the references every driver and the root heuristic pass share (budget, latches, results, options, facts, candidate injector), built once by `KktHeuristics`. |
| `heuristic_facts.h` | `HeuristicFacts`: the effective KKT bounds, the leader twins and the leader lift, each with one writer; `RoundPoints`, the points and the dual bound of the call a heuristic run belongs to, with the point-in-hand test and the root-bound test on them. |
| `heuristic_options.h` | `HeuristicOptions`: the options the heuristics run with, resolved once at their setup: the PADM options, the run's feature controls, the KKT model's tolerances and value limit. |
| `heuristic_budget.h` | `HeuristicBudget`: the time/effort budget of the heuristics (the heuristic ledgers of the built-in engines, the root PADM lanes and the user heuristics, branch-and-bound time limit, hard wall allowance, the cap formula). |
| `heuristic_latches.h` | `HeuristicLatches`: which engines are on, which root passes and once-per-solve lanes have run, the node kill switch. |
| `heuristic_results.h` | `HeuristicResults`: the root heuristics table, the live row of running engines, the injected row. |
| `heuristic_engine_state.h` | The state each engine keeps between runs: `PadmState`, `GreedyState`, `RoundingState`, `DvsState`, `UserHeuristicState` (registered user heuristics and their services), plus `NodeCadence` and `ServiceThread`. |
| `bilevel_heuristic.h` | **Public interface for user-defined heuristics**: derive from `BilevelHeuristic`, register with `Solver::add_heuristic` before `solve()`. A read-only call-scoped context (instance with minimize-convention helpers, KKT layout, LP seeds, search state, budget, `follower_response`) and a sink whose every submission goes through the solver's certification gate. Root slots `kFirst`/`kLast`, node dispatch, own per-call cap. The option `bilevel_root_heuristics=off` (`--no-builtin-root-heur`) leaves only user and HiGHS heuristics at the root. Guide: [`docs/heuristics.md`](docs/heuristics.md#user-defined-heuristics); example: [`examples/bilevel_user_heuristic.cpp`](examples/bilevel_user_heuristic.cpp). |
| `sd_exact_row.h` | Who says the linking leader columns are binary, for the exact strong-duality rows: the per-column binarity answer (declared types, implied-binary certificate) and the gated-network facts. |

## `data/` — instance representation and model construction

| Module | What it owns |
|---|---|
| `instance_loader.h` | Loads MPS + `.aux` straight into `InstanceData`. Normalizes follower `≥` rows to `≤` (every downstream sign test assumes this). |
| `aux_file_parser.h` | `.aux` parsing — the MibS/BOBILib convention naming the follower's rows, columns and objective. |
| `instance_data.h` | The bilevel instance struct. Note `dl` (follower objective) is stored in **maximize** convention. |
| `model_builder.h` | Builds the HPR and the lower-level dual/KKT blocks. |
| `model_ops.h` | Free functions over a fork-native `Highs`/`HighsLp`. |
| `aux_lp.h` | The auxiliary LPs, each on its own solver object (`BeersObjectLp`, `beers/lp_iface/`): the preset (`aux_lp_settings`, `make_aux_lp`), the block LPs of PADM (`make_lp_from`), the `hgs_*` edit mirrors and the LP outcome mapping (the owners of the auxiliary LPs, their set-up and the hints of their solves are `lp_iface/AuxLpOwner.h`, which the lambda clean-up of the MIP layer uses too); see [simplex_interface.md, LPs on their solver objects](docs/simplex_interface.md#lps-on-their-solver-objects). |
| `ll_row_view.hpp` | Shared per-follower-row view of the `C` (leader) and `D` (follower) blocks. |
| `model_sanity_checker.hpp` | Structural checks on the built model. |
| `sparse_matrix.hpp` · `sparse_vector.hpp` · `variable_vector.hpp` | Small container types used by the builder. |
| `solver_parameters.hpp` | Parameter names. |
| `dual_column_facts.hpp` | The per-dual-column facts table (bounds, each upper bound's validity class and source) that the bilevel presolve fills and the dual block is created from. |
| `file_handling.hpp` · `default_exception.hpp` · `pbc.hpp` · `mip_solver_exit_codes.hpp` | Paths, exceptions, contract macros, normalized exit codes. |

## `padm/` — the penalty alternating direction heuristic

| Module | What it owns |
|---|---|
| `padm_reformulation.h` | Builds the two alternating (primal / dual) blocks from the shared instance. |
| `padm_block.h` | One block: its model, edits and solves. A continuous linear block runs on the LP interface, a MIP block in a solver object; a quadratic objective is refused. |
| `padm_heuristic.h` | The PADM solve loop: alternate, update penalties, run improvement rounds. |
| `relaxation_mode.h` | The relaxation mode of the solve (`-r`). |
| `parameters.hpp` | PADM run parameters and fixed values. |
| `default_terminator.hpp` | Termination criteria (tick and wall budgets). |
| `status_codes.hpp` | PADM exit codes. |
| `time_traits.hpp` | Clock traits used by the time budgets. |

> **Authors.** The authors of Beers are listed in the top-level [`AUTHORS`](../AUTHORS) file.

## `c_api/` — the C interface

| Module | What it owns |
|---|---|
| `beers_c_api.h` | The C interface of `libbeers`: an LP-LP problem passed from memory (the model in compressed sparse column form, then the follower's columns, objective and rows), the solver settings, the solve and its results. For a program that loads the library at run time; it reaches the solver through `InstanceLoader`'s in-memory constructor. Test: `check/TestCApi.c`. |

## `util/` — leaf headers every layer includes

The files here include only the standard library, two vendored HiGHS leaf headers and each
other, so the forked, MIP, bilevel and PADM code can all include them, and the bodies of their
headers are here as well (`log_layout.cpp`, `env_settings.cpp`). The headers are C++11, as everything a C++11 unit
includes; the library builds the `.cpp` files here as C++17, like `core/`, `data/` and `padm/`.

| Module | What it owns |
|---|---|
| `env_flag.hpp` | The one parser for boolean `BEERS_*` environment gates. |
| `env_settings.h` | The table of the `BEERS_*` environment variables (kind, accepted values, default, when the solver reads each), and the count of the entry calls whose check of the environment passed, with the snapshot they share; the check itself is `lp_data/EnvironmentCheck.{h,cpp}`, which also reads the LP dump selection's grammar (`lp_dump_selection.h`). |
| `lp_dump_selection.h` | The grammar of a `BEERS_LP_DUMP` selection, which the entry check validates and the request dumps (`lp_iface/LpRequestDump.cpp`) select with. |
| `env_snapshot.h` | The settings that change the search, read once per solve at its entry (`env_snapshot()`; built and held in `env_settings.cpp`). |
| `log_layout.hpp` | The report block/row layout shared by every phase's output; also used by the MIP layer's reports. The run's progress state for a host program's live display (`LiveDisplay`, `live_frame`); the library draws nothing itself. The stream of the library's run log (`log_out`, `log_printf`): the stream a host program sets (`set_log_stream`; the executable sets `std::cout`), else, while a solve runs, the log of the solve's solver object (`RunLogSink`, installed by `Solver::solve`, `Highs::run` and `Highs::presolve` through `lp_data/SolverLogSink.h`), so its HiGHS log options (`log_to_console`, `log_file`, `output_flag`, the log callbacks) direct the whole run log, else `std::cout`; process-wide (two solves running at once in one process share it); with a stream other than `std::cout` set, styling is off, also for the rows written through the HiGHS log and the live display's frame; warnings and errors go to `stderr`. |
| `det_effort.hpp` | Deterministic effort accounting (`BEERS_DETERMINISTIC`, default on): budgets denominated in simplex ticks rather than wall clock. |
| `feature_controls.h` | The feature controls: one `bilevel_*` option per feature, a base of the solver options (the table and its option records are in `lp_data/FeatureControlTable.cpp`, the banner rows in `core/feature_control_banner.cpp`). |
| `CondVarWait.h` · `MemoryProbe.h` | A `condition_variable::wait_for` that ThreadSanitizer can follow, and the memory readings of the MIP memory stop. |

---

## Where the rest of the solver lives

The complementarity machinery sits in the fork's own MIP-layer units under `bnb/` (the
branch-and-bound layer) and `lp_iface/` here, and in the upstream files Beers owns under
`bnb/`, `presolve/` and `lp_data/`. The classes of HiGHS origin under `bnb/` (the node
queue, search, separation, worker, debug solution, MIP solver, MIP solver data, domain and LP
relaxation) define their member functions, those written for Beers included, in their own source
files and in files named after a concern beside them (`BranchAndBoundReport.cpp`,
`BranchAndBoundDataPairs.cpp`, `BranchAndBoundDataRestart.cpp`, `BranchAndBoundDataRoot.cpp`,
`BranchAndBoundDataMemory.cpp`, `BranchAndBoundDataExternal.cpp`, `BranchAndBoundDataCertify.cpp`,
`BranchAndBoundDataTreeSnapshot.cpp`, `BranchAndBoundDataProbe.cpp`, `BranchAndBoundDataRemap.cpp`,
`BranchAndBoundDataWork.cpp`, `RootPrimal.cpp`, `VariableDomainComplementarity.cpp`,
`VariableDomainRows.cpp`, `LpRelaxationFace.cpp`, `LpRelaxationRootRace.cpp`). So do presolve
and the postsolve stack under `presolve/` (`PresolveComplTighten.cpp`, `PresolveComplRelease.cpp`,
`PresolveComplProbing.cpp` and `PresolveSdTemplateVeto.cpp` beside `Presolver.cpp`, with the
header they share, `PresolverInternal.h`; the members of HiGHS origin are split by concern:
`Presolver.cpp` holds the driver, `PresolveMatrix.cpp` the matrix storage and the elementary
edits, `PresolveImpliedBounds.cpp` the bound tests and implied bounds,
`PresolveRowColReductions.cpp` the reductions of a single row or column, and one file per
technique the rest: `PresolveAggregator.cpp`, `PresolveColStuffing.cpp`, `PresolveDependent.cpp`,
`PresolveDominatedCols.cpp`, `PresolveDualFixing.cpp`, `PresolveEnumeration.cpp`,
`PresolveImpliedInts.cpp`, `PresolveParallelRowsAndCols.cpp`, `PresolveProbing.cpp`,
`PresolveSparsify.cpp`, `PresolveStrengthenIneq.cpp`, `PresolveVarBounds.cpp`; `PostsolveAffineMap.cpp` beside `PostsolveStack.cpp`)
and the solver object under `lp_data/` (`HighsResolve.cpp` and `HighsBilevel.cpp` beside
`Highs.cpp` and `HighsInterface.cpp`). The table of the feature controls, from which the solver options register
the `bilevel_*` option records, is `lp_data/FeatureControlTable.{h,cpp}`; the check of the environment at the solver object's entries and the other entry points is `lp_data/EnvironmentCheck.{h,cpp}`. The free Beers helpers that the forked MIP files call are declared in `bnb/SeparationHelpers.h`,
`bnb/BranchAndBoundHelpers.h`, `bnb/RepairLp.h` (also the state of the certification repair LP) and `bnb/PropagationPreTests.h`. The Beers types and
declarations that the forked headers need outside their classes are in `bnb/ComplementarityPairCheck.h`,
`bnb/DeferredSolution.h`, `bnb/BranchAndBoundDataTypes.h`, `bnb/PairValuation.h` (the pair valuation
over the row-wise matrix, a view), `bnb/ProbeSideThread.h`, `bnb/Forward.h`,
`bnb/ComplProbeState.h` (the state of the complementarity probe), `bnb/MipLimits.h` (the
memory limits and their latches), `bnb/MipCounters.h` (the reported tallies), `bnb/SeparationDiagnostics.h` (the
complementarity separator statistics, which `MipCounters.h` includes), `bnb/MipDisplay.h`
(the state of the log display), `bnb/PairRestartState.h` (the state of the restart policy of
pair models), `bnb/CutGlobalizeState.h` (the shared regime of the complementarity node cuts),
`bnb/RootPrimalState.h` (the state of the Beers primal heuristics), `bnb/UserSolutionState.h` (the
state of the user-solution path), `bnb/SdRootState.h` (the state of the strong-duality root rows) and
`presolve/ComplementarityPresolveCounts.h` and `presolve/ComplPresolveState.h` (the state of the complementarity presolve), which those headers include. The smaller changes to
upstream files are patches recorded in `../third_party/highs/VENDORED.md`. If you are looking
for it, it is here:

| Concern | Files |
|---|---|
| **The annotations** that carry bilevel structure into the solver | `beers/lp_data/BilevelAnnotations.h` — `BilevelAnnotations`, held by `HighsLp` (`beers/lp_data/HighsLp.h`) as `bilevel_`; set on the solver object in `beers/lp_data/HighsBilevel.cpp` |
| **Complementarity presolve** | `beers/presolve/PresolveComplTighten.cpp` (bound tightening), `PresolveComplRelease.cpp` (pair releases), `PresolveComplProbing.cpp` (probing) — the `Presolver::compl*` routines, called from `beers/presolve/Presolver.cpp`; their state in `beers/presolve/ComplPresolveState.h`, their counters in `PresolveComplTighten.cpp`; the shared presolve timing in `beers/presolve/PresolveTiming.h` |
| **Propagation and row-active branching** | `beers/bnb/VariableDomain.{h,cpp}`, `beers/bnb/DomainChange.h` (`DomainChange`); complementarity propagation in `beers/bnb/VariableDomainComplementarity.cpp`, row-bound changes and the row scans of propagation in `beers/bnb/VariableDomainRows.cpp`, its queue of pairs to examine in `beers/bnb/ComplPropagationQueue.h` |
| **Pair branching** | `beers/bnb/ComplementarityBranching.{h,cpp}` — the engine step, the `ComplementarityBranchingPolicy` registry and the `ComplementarityBranchingPointStrategy` registry (`node` / `face` / `auto`, option `bilevel_complementarity_branching_point`; `auto` decides on the root LP (`node` on a model with integer columns), and a face point takes the root's complementarity cuts off; how to add either: [`docs/branching_policies.md`](docs/branching_policies.md)); `NodeSearch.cpp` only calls it; the face LP is `LpRelaxation::faceCanonicalPoint` |
| **Cuts** | `beers/bnb/ComplementarityCuts`, `SdCapBoundCuts`, `SdRootAggregate`; the cut helpers `beers/bnb/CutSafety.{h,cpp}` and `CutSense.h` |
| **Tree search** after the root | `beers/bnb/TreeSearchDriver.{h,cpp}` — `TreeSearchDriver`: the workers, the per-node steps, the synchronisation steps, the restart vote and the serial (barrier) loop; `beers/bnb/AsyncTreeSearch.{h,cpp}` — `AsyncTreeSearch`, the asynchronous tree of a model with complementarity pairs at two or more threads, with the threads statement of its members — see [`docs/parallel_tree_search.md`](docs/parallel_tree_search.md) |
| **Node relaxation** of the tree search (what solves a node; how to plug in your own) | `beers/node/` — see [`docs/node_relaxation.md`](docs/node_relaxation.md) |
| **Complementarity root probe** | `beers/bnb/RootProbe.{h,cpp}` — `RootProbe` (budgets, order, the parallel pass and what it leaves for the bound and branching); `beers/bnb/ProbePass.{h,cpp}` — `ProbePass`, one probe pass, with its settings, sinks, dual proofs and the decision bus of the parallel pass; `beers/bnb/ComplProbeSettings.h` — the iteration cap, environment snapshot and census file the two share; `beers/bnb/ComplProbeState.h` — the probe state kept across passes — see [`docs/compl_probe.md`](docs/compl_probe.md) |
| **Root dual lower bounds** | `beers/bnb/RootDualBounds.{h,cpp}` — lower bounds of the pair duals from their minima over the root LP under the cutoff (`bilevel_root_dual_bounds`) |
| **Dual degeneracy** | `beers/bnb/LambdaCleanup.{h,cpp}`; it and the lambda probe (`beers/bnb/LambdaProbe.{h,cpp}`) read the solver through `beers/bnb/PairModelView.h` |
| **MIP-layer primal heuristics** (complementarity RINS, the candidate one-opt) | `beers/bnb/RootPrimal.cpp`, configured in `beers/bnb/root_primal.hpp` — see [`docs/heuristics.md`](docs/heuristics.md) |
| **Stock heuristics on pair models** (points that violate a pair go to the completion) | `beers/bnb/RelaxationPoints.{h,cpp}` — see [`docs/heuristics.md`](docs/heuristics.md), "Stock heuristics" |
| **Pair remapping across presolve** | `beers/bnb/BranchAndBoundDataRemap.cpp` — `BranchAndBoundData::remap*` |
| **Final check of the reported point** | `beers/core/instance_check.{h,cpp}`, called through `beers/bnb/InstancePointCheck.h`; the test of a value against its two sides, shared with the incumbent gate, in `beers/bnb/SideViolation.h` |
| **LP / simplex groundwork** | see [`docs/lp_groundwork.md`](docs/lp_groundwork.md) |
| **LPs on their solver objects** (every LP of the MIP and bilevel layers) | `beers/lp_iface/` — `BeersObjectLp` (the per-solve recipe: set-up and restore, refusals, status mapping, work clocks, checked loads and adds, basis in the tree's form), `LpSolverTypes.h` (the neutral request and result types, request hints; it includes the engine's `beers/lp/LpTypes.h`), `BeersHighsConversions` (the conversions between the object's model, basis, basis-status and sense types and the neutral ones, with the compile-time check of the basis-status values; also used by the replay tool), `AuxiliarySolve.h` (the `threads` value of a serial auxiliary solve), `LpRequestDump` (the `BEERS_LP_DUMP` request dumps, replayed by `beers/check/BeersLpReplay.cpp`, [`docs/lp_request_dump.md`](docs/lp_request_dump.md)); see [`docs/simplex_interface.md`](docs/simplex_interface.md#lps-on-their-solver-objects) |
| **Independent node-LP engine** (the simplex solver of the solver objects; in `beers/lp_iface` the engine adapter, `ENGINE_UNITS` of `check/check_layers.py`, which the rest of the library reaches through the solver object only) | `beers/lp_iface/BeersSimplex.{h,cpp}` (the engine implementation of the solver object's simplex solver) and `beers/lp_iface/BeersLpRoutes.{h,cpp}` (the engine's routes over the object: routing, the unanswered contract, edit forwarding) with their private units `BeersLpRoute` (node route, bootstrap, accounting), `BeersLpRoutesReport.cpp` (report lines), `LpRouteTally` (solving-report tally), `BeersLpNodeState.h` (one engine state), `BeersLpStartStore` (checkpoint cache, kept starts), `BeersLpCleanupLane` (cleanup lane), `BeersLpEditLog` (edit log), and `beers/lp/` for the engine: `Config` (settings), `Engine` (workspace, checkpoints), `DualSimplex` (dual / primal simplex, certificates), `BasisFactor` (+ `Compact`, `Ft`, `Layout` units) + `MinorFactor` + `MinorUpdate` + `EtaFile` (LU, PFI and Forrest-Tomlin updates), `SolvePathModel.h` (the triangular-solve path model both factor files share), `RatioTest`, `LpTypes.h` (the neutral model, basis and sparse vector), `LpData` (scaled model), `DualState`, `IndexedVector`, `Tolerances.h`, `ExactSign.h`, `Decline.h`, `Timers.h`; see [`docs/beers_lp.md`](docs/beers_lp.md) and the engine design [`docs/beers_lp_design.md`](docs/beers_lp_design.md) |
| **Driver presets** | `beers/app/presets.{h,cpp}` (`--preset literature`; documented in [`docs/solver_options.md`](docs/solver_options.md)) |
| **Terminal footer** | `beers/app/TerminalFooter.{h,cpp}`: the executable's live status line, its redraw thread, exit handler and signal handlers; it draws the library's progress state through `util::LiveDisplay` and `util::live_frame` (`beers/util/log_layout.hpp`) |

---

## Documentation index

Reference material — read these before changing the corresponding subsystem. Maintainers'
briefs, plans and records of removed code are in [`docs/internal/`](docs/internal/README.md).

**Reference**

| Doc | Covers |
|---|---|
| [`solver_options.md`](docs/solver_options.md) | Every CLI flag, solver option and environment variable, with defaults and verdicts |
| [`measured_negatives.md`](docs/measured_negatives.md) | **What has already been tried and measured worse, inert, or unsound** — plus the measurement methodology that keeps a sweep from producing a false conclusion |
| [`random_bilevel_check.md`](docs/random_bilevel_check.md) | Small random instances against an exact brute force: the tool, its reference, the suite panel in ctest and the release panel |

**Specifications and contracts** — normative; changing the code means changing these.

| Doc | Covers |
|---|---|
| [`ll_presolve_spec.md`](docs/ll_presolve_spec.md) | Lower-level presolve rules C1–C6, sign conventions, the regime rule |
| [`presolve_raw_index_contract.md`](docs/presolve_raw_index_contract.md) | **Read before touching `beers/presolve/`.** How each annotation channel survives presolve |
| [`implementation_details.md`](docs/implementation_details.md) | The two pair kinds, row-active branching, and its correctness guards |
| [`follower_unboundedness.md`](docs/follower_unboundedness.md) | The follower-unboundedness check of lower-level presolve: the auxiliary LP, its scope and budget |

**Extending the solver**

| Doc | Covers |
|---|---|
| [`branching_policies.md`](docs/branching_policies.md) | How to add a complementarity branching rule, worked through on "smallest index first" |
| [`node_relaxation.md`](docs/node_relaxation.md) | How to write, register and select your own relaxation of a tree node, and the search rules that keep a weaker one correct |
| [`heuristics.md`](docs/heuristics.md) | The heuristic portfolio and its scheduling; how to add your own (user-defined heuristics) |

**Presolve and dual bounds**

| Doc | Covers |
|---|---|
| [`internal/presolve_paper_analysis.md`](docs/internal/presolve_paper_analysis.md) | A study of an earlier code state: Kleinert–Manns–Schmidt–Weninger (EJCO 2021) mapped onto that code; which of its techniques the solver has is in `ll_presolve_spec.md` |
| [`lambda_bound_tightening.md`](docs/lambda_bound_tightening.md) | Finite λ bounds: the closed form, the oracle and the presolve tightenings |
| [`propagation_hardening.md`](docs/propagation_hardening.md) | Soundness of complementarity propagation and presolve: audit findings, fixed bugs, rules for working on the code |

**Strong duality and cuts**

| Doc | Covers |
|---|---|
| [`sd_architecture.md`](docs/sd_architecture.md) | The SD root design and why it has this shape |
| [`sd_aggregation.md`](docs/sd_aggregation.md) | The root-aggregated SD rows and corners, and their measurement history |
| [`sd_capacity_bound.md`](docs/sd_capacity_bound.md) | Gated networks: the capacity bound, the exact SD row and its binarization certificate |
| [`intersection_cuts.md`](docs/intersection_cuts.md) | Balas intersection cuts for complementarity pairs |

**Tree search**

| Doc | Covers |
|---|---|
| [`compl_probe.md`](docs/compl_probe.md) | The root complementarity probe: budgets, scan order, and the decisions behind its defaults |
| [`lambda_probe_propagation.md`](docs/lambda_probe_propagation.md) | Where the lambda-side probe spends its propagation time, and the trajectory-identical shortcuts it takes |
| [`lambda_cleanup.md`](docs/lambda_cleanup.md) | Canonical duals for branching: the clean-up LP of the default node relaxation |
| [`restart_policy.md`](docs/restart_policy.md) | When the search restarts: after a large incumbent improvement, on pair models with integer columns only when the better incumbent's cutoff decides something, and why |
| [`parallel_tree_search.md`](docs/parallel_tree_search.md) | The parallel tree at `-j >= 2`: workers, queues, and which models keep the serial tree |
| [`determinism.md`](docs/determinism.md) | Reproducibility: work budgets in simplex ticks, and what can still change a trajectory |

**LP layer**

| Doc | Covers |
|---|---|
| [`lp_groundwork.md`](docs/lp_groundwork.md) | Fork changes below the MIP layer other than the LP solver's: tick counter, debug gate, cut lifetime, build flag, MPS reader |
| [`untuned_lp_side.md`](docs/untuned_lp_side.md) | The in-tree HiGHS LP solver: pristine 1.15.1 plus work counters, correctness fixes and bilevel code; the pristine agreement check |
| [`simplex_interface.md`](docs/simplex_interface.md) | The simplex interface inside the `Highs` object: methods, ownership, what is routed through it; the LPs on their solver objects (`BeersObjectLp`: per-solve recipe, clocks, refusals, status mapping) |
| [`beers_lp.md`](docs/beers_lp.md) | Node-LP engine behind the solver objects (the default simplex solver, `bilevel_simplex_solver=beers-lp`; `-o bilevel_simplex_solver=highs`, shorthand `--simplex highs`, selects the HiGHS simplex and disables every route): architecture and file map, design choices with their evidence, adapter routes, kept starts and memory bounds, report lines, knobs, threading, invariants and tests |
| [`beers_lp_design.md`](docs/beers_lp_design.md) | Contract of the Beers LP sparse dual simplex: result statuses, LP form, minor LU, updates and epochs, dual iteration, shifts, phase 1, certificates, edits, checkpoints, memory accounting, engine files |
| [`lp_request_dump.md`](docs/lp_request_dump.md) | The `BEERS_LP_DUMP` diagnostic: LP solve requests written to files and replayed with both simplex solvers |
| [`root_lp_racing.md`](docs/root_lp_racing.md) | The root LP's solver choice: racing the LP algorithms at `-j >= 2` |

> **A note on how these are written.** Most docs are development records: they carry measured
> results, and they record *negative* results deliberately. Before proposing a change, read
> [`measured_negatives.md`](docs/measured_negatives.md) and the verdicts in
> `solver_options.md` — several obvious-looking improvements are already-measured losses, and a
> few are measured *unsound*.

---

## Building and running

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release   # BUILD_BEERS defaults ON
cmake --build build -j
./build/bin/beers -i path/to/instance -t 300
```

The instance path is given **without** file extension; the solver reads
`<path>.mps` (or `<path>.mps.gz` when there is no `.mps` file) and
`<path>.aux`. A number in either file that is not one
(`1,5`, `1.5abc`, `NaN`) is an error naming the line, the section and the
text; the run exits with code 1. One reader reads the MPS file, in free
format or in the fixed column layout; a name contains no space, and a name
with a space in the ROWS, COLUMNS, RHS, RANGES or BOUNDS section is an
error naming the line, with the advice to replace the blanks (for example
with `_`) in both files. An entry of a row that ROWS does not define, and a
bound on a column that COLUMNS does not define, is an error too;
"MPS reading" in [docs/lp_groundwork.md](docs/lp_groundwork.md) lists each
case, with the two kinds of spaced names that read wrongly without a
message.

CMake is the only build system; there is no Bazel or Meson build.

```bash
cmake --build build -j                 # ctest runs the programs as last built
ctest --test-dir build -R beers        # the bilevel test cases
ctest --test-dir build -R '^beers_unit_lp_factor$'   # one test
```

A Release build defines `NDEBUG` and compiles no `assert`. The build with
assertions live, as CI's `build-test-assert-linux` job configures it:
`-DCMAKE_BUILD_TYPE=Debug -DCMAKE_C_FLAGS_DEBUG=-O2
-DCMAKE_CXX_FLAGS_DEBUG=-O2`. The from-scratch activity checks of the domain
run on a sample of the updates ([CONTRIBUTING.md](../CONTRIBUTING.md)).

The test `unit-test-build` builds the test programs; every other test
depends on it, so a run that selects it (a plain `ctest`) builds first and
starts no test while the build relinks the library. A run that leaves it
out (`-R`, `-L`) builds nothing and tests the tree as last built, so build
before it.

Tests live in [`check`](check), every case named `beers_*`. They are registered in
[`check/registration`](check/registration), one file per subject, through the helpers in
`helpers.cmake`. Each case carries the label of what it is for: `beers_instance` (its verdict is about the solve
of a bilevel instance from `check/instances`, through the `beers` executable or through the
library in a test program) or `beers_unit` (a test program on models it builds, on LP or MPS
files or on one component, also one that solves an instance on the way to a unit check, a
checker's self-test, a repository check). `beers_timing` marks the
cases that run alone, the user-heuristic cases under the wall-clock lock, the named checks
of a wall-clock limit, and the programs and scripts with a wall-clock bound among their
checks. `beers_lp_conformance` marks the runs of a test suite under the Beers LP engine:
upstream's suite (`beers_lp_conformance_highs_suite`) and the Beers Catch suite
(`beers_unit_tests_beers_lp`). Upstream's suite under its own simplex and its build carry
`upstream`. `ctest -L beers_unit`, `ctest -LE upstream`, `ctest -L beers_lp_conformance`
and `ctest -L beers_timing` select by them.

- **Unit-test binaries** (`beers_test_executable` in `check/registration/`), among them `TestUserHeuristics`
  (user-defined heuristics: registration order and slots, node dispatch, the per-call cap,
  exception isolation, accepted / rejected / invalid candidates, an unchanged built-in log
  with no-op registrations; `beers_user_heur_*`),
  `TestLLPresolve` (the presolve sign conventions and rules C1.b
  through C1.e, plus `ULPresolve`), `TestJointFixing` (which follower variables joint duality
  fixing fixes, and what stops it), `TestSdBound` (strong duality and M-validity on two real
  gated-network instances), `TestSdCertRefusal` (five near-miss variants that must make the
  binarization certificate *refuse*), `TestSdBruteForce`, `TestCutValidity` (cuts checked
  against verified bilevel-feasible points, with a vacuity guard),
  `TestSdRootAggDelivery`, and `TestComplementarityBranching` (the branching-policy
  registry, the built-in rules, the engine's candidate contract and the branching-point
  strategies).
- **Catch cases** — `beers-unit-tests` (`BeersTestMain.cpp`): the LP interface of the solver
  objects (`TestBeersObjectLp`, `TestBeersObjectLpCalls`), the engine behind the simplex
  interface (`TestBeersSimplex*`), the HiGHS simplex's warm re-solve (`TestSimplexResolve`),
  auxiliary solves on threads, presolve with complementarity pairs and the refusal of a
  quadratic model; under both simplex solvers (`beers_unit_tests`,
  `beers_unit_tests_beers_lp`), alone and in any order.
- **Beers LP tests** — `TestBeersLpNodeLp` (routes at the seam, neutral route surface, fallback
  accounting), `TestBeersLpDualSimplex`, `TestBeersLpFactor`, `TestBeersLpThreads`; the probe tests (`beers_lp_probe_*`) require proven optima and the route's
  trace lines. The bench tool `BeersLpCleanupReplay` takes CPU pinning and cycle
  counters from `beers/check/lp_bench_platform.h` (Linux / x86-64 / AArch64 guards).
- **End-to-end solves** on instances from four benchmark families (interdiction, network
  interdiction, pure-integer, mixed-integer) and on hand-built synthetic ones. Every solve's
  bounds are checked for consistency; where `reference_optima.txt` holds the instance's
  optimum, the objective must match it (the synthetic optima are *derived* in that file's and
  the tests' comments). Plus malformed `.aux` and `.mps` files that must be refused rather than
  silently reinterpreted.
- **Off-arms.** Most reductions run a second time with their gate off (`_llpoff`, `_sdoff`,
  `_classicgate`, `rootprimal_off`), so a reduction is proven to change no optimum rather than
  merely to not crash. Several arms also `--require` a log pattern, so they cannot pass
  vacuously if the feature silently stops running.

## Conventions worth knowing before you write code

- **Follower rows are internally `≤`.** The loader negates `≥` rows. Every sign test taken
  from the literature must be flipped accordingly.
- **The follower objective `dl` is stored in maximize convention.** Duality-fixing signs are
  the mirror of the minimize-convention statements in Kleinert, Manns, Schmidt and
  Weninger, *Presolving linear bilevel optimization problems* (EJCO 2021). Pinned by
  `beers/check/TestLLPresolve.cpp`.
- **Bilevel presolve never shrinks the instance.** Reductions pin bounds and skip pair
  registration only, so every downstream index formula stays valid and no bilevel postsolve
  exists.
- **Leader rows never enter a follower certificate** (the regime rule). Leader variable
  *boxes* are admissible; leader *rows* are not.
- **Configuration is solver options, plus environment variables for diagnostics.** Every
  feature switch is a solver option (`-o bilevel_*=...`, 55 of them), and so is the verbosity
  of a run (`bilevel_verbose`, `-V`); the solver reads 77 `BEERS_*` environment variables:
  9 settings (among them the determinism controls), 65 diagnostics and 3 test hooks.
  Both are documented in `solver_options.md`. A program sets the options with
  `setOptionValue(name, value)` on `Solver::Options` (the class `BeersOptions`; section "The options object") or the C
  API's `beers_set_option`; a number given as text takes a decimal point whatever the
  program's locale and is a whole number (`1e-6`, `inf`; `12e` and `1.5.2` are refused; an integer is digits with an optional sign in the integer range). An unknown option name stops the run with an error, for a program
  too (the options remember a refused setting and the solve names it), and so does a
  `BEERS_*` environment variable the solver does not read or a value its kind does not
  accept.
