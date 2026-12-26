# Determinism

Code keeps the contracts; this file keeps the why. It owns the
determinism contract and the work measures the budgets are written in;
[heuristics.md](heuristics.md) owns the heuristic budgets themselves (the
heuristic ledger, its floors and caps) and
[beers_lp.md](beers_lp.md) the engine's own charge.

The sections follow the order in which a solve meets them:

1. [Current contract](#current-contract): what repeats, where.
2. [Why budgets are work](#why-budgets-are-work).
3. [How work is counted](#how-work-is-counted): W, IPX and crossover
   work, the auxiliary-LP clock, the engine's charge, the heuristics' work
   models.
4. [Stops on work and on the wall](#stops-on-work-and-on-the-wall).
5. [PADM work measure](#padm-work-measure), with the node and root clamps.
6. [Calibration](#calibration): what each constant is fitted against.
7. [Controls and tests](#controls-and-tests).
8. [Known limits](#known-limits).

## Current contract

Budget units and execution scheduling are independent.
`BEERS_DETERMINISTIC=1` (the default) selects LP work budgets at every
thread count; `=0` selects wall budgets. Neither setting changes the
requested number of threads (`-j`, the option `threads`); this holds for
the standalone driver and for library callers, raw `threads` overrides
included.

**One thread.** A run at `-j 1` with work budgets runs a serial schedule
and its banner reports `Deterministic yes` (`solver.cpp`: work budgets and
one thread). For a fixed binary, instance, settings and seed such a run is
repeatable until the **global hard wall deadline** (`-t`) binds; where that
deadline truncates the run depends on machine speed and load. Preparation
(reading, bilevel presolve) reduces only that hard wall allowance; the
nominal budgets do not depend on measured preparation time
(`HeuristicBudget::set_budget_after_preparation`).

**Two or more threads.** At `-j >= 2` the parallel phases run (the
parallel tree, the parallel root probe, the root LP race, the PADM lanes)
and work budgets stay on, but the banner reports `Deterministic no`:
worker completion and incumbent injection order can change the
trajectory, and where a restart fires in the asynchronous tree depends on
timing. `--serial-tree` (`bilevel_parallel_tree=off`) serializes only the
tree; the parallel root phases still run, so it does not make a
multithreaded run deterministic. Under `-j >= 2` the work budgets bound
how much each heuristic may do, not the order in which results arrive.

**Another machine, same binary.** No budget reads a clock: every work
measure below counts operations, so a single-thread run on another machine
takes the same budget decisions as long as the binary computes the same
floating-point results there and the global deadline does not bind. The
build does not use `-march=native` (`beers/CMakeLists.txt`). Beers neither
claims nor tests identity across machines. The wall time a budget takes
does change with the machine ([Calibration](#calibration)), and with it
where the global deadline cuts.

**Another build.** A different compiler, flags or standard library can
change floating-point results and with them the tree. Object layout enters
too: the LP start store bounds its kept states and checkpoint cache by
byte budgets (`BeersLpStartStore::trimKept`, `cacheByteLimit`) that count
`sizeof` of the engine objects and the capacities of their buffers
(`lp::Engine::startBytes`, `BasisFactor`, `EtaFile`, `LpData`), so a
change of a struct's layout alone can change which starts are kept and
move trees on long runs. No identity across builds is claimed.

**Wall mode.** Under `BEERS_DETERMINISTIC=0` the heuristic budgets are
wall seconds and no run is claimed repeatable. The relative wall safety
nets (`kHeurWallFactor`, `kLaneWallFactor`; "Auxiliary-LP stops" below)
act in wall mode only; under work budgets the only wall stop of a budgeted
site is the `-t` deadline.

**User heuristics.** A callback is inside the contract only when it is
itself deterministic and stops through the supplied services
(`ctx.should_stop()`, work-limited LP services); wall-dependent user code
is outside it ([heuristics.md](heuristics.md), "Budget"). Ordinary HiGHS
outside the bilevel driver keeps its own options and behaviour.

## Why budgets are work

A heuristic budget in wall clock -- allowances in seconds, deadlines
against `steady_clock` -- makes the solve irreproducible: machine speed
decides how often a heuristic runs and how much it does per run, every run
can move the incumbent, and the tree diverges from there. With ASLR off, a
pinned CPU and an idle machine, 2AP05-1 in wall mode explores 2-3 distinct
trees; without node PADM it is bit-reproducible. Work budgets keep every
budget constant and denominate it in work: one effort second is
`BEERS_TICKS_PER_SEC` work units (2.1e8), so each constant keeps its
meaning on the machine that calibrated it.

The unit is the simplex's synthetic tick (`HighsCallbackOutput::synthetic_ticks`;
HFactor counts `count_pivot*20 + count_entry*10` per solve), not the LP
iteration: over 8 instances of 100 to 1800 rows the wall time per LP
iteration spans 39.5x (CV 0.65), per tick 3.0x (CV 0.40), so ticks are
about 13x the better proxy. The residual spread is a tolerance: a budget
calibrated to T seconds lands within roughly 3x of T across model classes.

Two consequences shape every budget below:

- A budget charges measured work, never a flat amount per run: a nominal
  1 s per node-PADM run (whose real cost is about 5e-4 s) drains a budget
  after a handful of runs and changes the search far more than the
  nondeterminism it removes.
- A time limit is replaced by its work equivalent, not dropped: node PADM's
  `max_iteration(20)` alone is not the binding stop; without the time
  limit, interdiction45-3 takes 24 % more time and 72 % more nodes.

## How work is counted

Every clock below is a cumulative count on a solver object, read in LP
work units. `BeersObjectLp::effort()` chooses the clock by the object's
`BeersLpWorkClock`: `kTicks` (the synthetic ticks, which include the
engine's charge where the engine answered), `kAuxiliary` (the auxiliary-LP
clock) or `kBlock` (PADM's block measure).

### The solve's own work

W is the solve's own work so far, every heuristic's work excluded, in LP
work units: `BeersObjectLp::effort()` (the simplex ticks) plus the IPX and
crossover work ("IPX and crossover work" below). It is the reference of
the heuristic ledger, whose allowances contain the share q W
([heuristics.md](heuristics.md), "The heuristic ledger"), and the solving
report prints it (its `Work` row, its parts under `-V`). The heuristic
budgets' clock `heur_clock()` reads `HighsCallbackOutput::synthetic_ticks`,
the master joint LP alone (`BranchAndBoundData::setCallbackDataOut`).

**How it is booked.** An LP that counts as the solve's own work has a work
account (`BeersObjectLp::setWorkAccount`); at the end of each solve and
before each model load it adds the growth of its `accountWork()`
(`effort()` plus the object's IPX work, `Highs::cumulativeIpxWork`) since
its last booking (`BeersObjectLp::bookWork`). Nothing is added per simplex
iteration, and a read of W sums a handful of doubles
(`BranchAndBoundData::solveWork`, `beers/bnb/BranchAndBoundDataWork.cpp`).
A new LP and an LP copy start without an account, so an LP is in W only
where its owner attaches it; the heuristics' LP copies never are.

**Inventory** (by file and function):

| Work | Where it is booked | Unit | Deterministic at `-j 1` | In W |
|---|---|---|---|---|
| Joint LP of the master worker: root LP, separation re-solves, strong branching, node LPs, lambda-probe re-solves | `lps[0]`, attached in the `BranchAndBoundData` constructor; its effort is also `synthetic_ticks` and the `-V` row `Synthetic ticks` | ticks | yes | yes, `joint` |
| Joint LPs of the other tree workers | `TreeSearchDriver::createNewWorkers` | ticks | (`-j >= 2` only) | yes, `joint` |
| Face LPs | `LpRelaxation` face lane (`LpRelaxationFace.cpp`, where `face_.lp` is created) | ticks | yes | yes, `face` |
| Node lambda clean-up LPs | `DefaultNodeRelaxation::branchingDuals` (attach), `buildWorkerLp` (`LambdaCleanup.cpp`) | ticks | yes | yes, `cleanup` |
| Leaf lambda completions (relaxations without joint duals) | `NodeSearch::completeLeafLambda` | ticks | yes | yes, `completion` |
| Fallback node LPs (unsolved node, recovery evaluation) | `NodeSearch::branch`'s fresh-LP fallback, `NodeSearch::recoverWithJointRelaxation` | ticks | yes | yes, `joint` |
| Recovery IPM of an iteration-limited LP | `LpRelaxation::run`'s IPM recovery | ticks and IPX work | yes | yes, `joint` |
| Analytic centre (a MIP without complementarity pairs; in the driver's MIP only when presolve or a restart removed them all) | `BranchAndBoundData::finishAnalyticCenterComputation`, `bookAnalyticCenterWork` | IPX work | yes | yes, `joint` |
| Complementarity probe LPs (serial, restart check, sniff copies, parallel side workers) | `compl_probe_.lp` (`BranchAndBoundDataProbe.cpp`), the side workers' tallies after their join (`RootProbe::runParallelPass`), the sniff copy in `ProbePass`; the probe's admission meter `compl_probe_.total_effort` (`RootProbe::bookEffortAndTime`) adds propagation work, under work budgets only | ticks | yes | yes, `probe` |
| Strong-duality root block LPs (first LP, EF, plain optimum) | `addSdRootAggregateModelRows`; `sd_first_lp_ticks` / `root_seed_ticks_` (`BranchAndBoundDataRoot.cpp`) | ticks | yes | yes, `sd_root` |
| Follower-policy cuts (the row source of a vacuous root block) | `addSdVacuousFallbackRows` (`SdRootAggregate.cpp`) books the work the source returns (`policy_cuts::find_root_cuts`: its LPs' auxiliary clocks and its own scans) | auxiliary clock | yes | yes, `sd_root` |
| Root dual lower-bound LPs | `rootPairDualLowerBounds` (`RootDualBounds.cpp`) | ticks | yes | yes, `root_bounds` |
| Root LP race | `LpRelaxation::raceLp`, `bookRaceWork` (called by `runRootRace` and `addSdRootAggregateModelRows`): only the participant whose answer is used is booked, the winning lane's work to `root_race`, the dual's to its own account | ticks and IPX work | (raced at `-j >= 2`) | the used answer's only |
| Completion (greedy) | `BilevelGreedy::ticks_used` | auxiliary clock | yes | no (heuristic) |
| Polish | `BilevelRounding::effort_used` | auxiliary clock | yes | no |
| PADM blocks | the block clock (`padm_block.cpp`, `BeersLpWorkClock::kBlock`) | block measure | yes | no |
| DVS | its work model (`DualVertexSearch::effort`) | model | yes | no |
| CLNS | its work model (`HighsPrimalHeuristics::complementarityLns`, `clns_effort_`) | model | yes | no |
| User heuristics and their services | their accounts, `kUserCertFixedTicks` (`user_heuristic_host.h`) | ticks + fixed | when the callback is | no |
| Root lambda overlay | its clean-up worker's and repair LP's ticks (`BranchAndBoundData::rootLambdaOverlay`) | ticks, booked nowhere | yes | no |
| Stock dives (RENS/RINS dives, CLNS's search) on LP copies | the dive route's `dive_work_charged` (`BeersLpRoute.cpp`) | ticks | yes | no |
| Stock heuristics | the ledger's charge per call (`StockHeuristicScope`, `MipCounters.h`): each sub-MIP's `mip_solve_work` (`beers/util/det_effort.hpp`) and the call's other LP iterations at the same rate | ticks (a fit) | yes | no |
| Repair LPs of the acceptance gate | `repair_.ticks_` (`BranchAndBoundData::runCertificationRepair`) | ticks | yes | no |

**Outside W by design.** The repair LPs of the acceptance gate and the
user-solution dual repair serve whichever producer offered the point,
heuristics above all. The bilevel presolve's LPs run before the MIP solve,
where W starts. The relaxation verdict LP of `decideUnboundedOrInfeasible`
runs after the search. A node relaxation without a joint LP books only the
LPs it attaches (the interface's `cumulativeWork()` is not added).

**Units.** W is LP work in both modes: the report prints it divided by
`BEERS_TICKS_PER_SEC`, in effort seconds, also under
`BEERS_DETERMINISTIC=0`. Only the heuristics' own charges change unit in
wall mode (the Heuristics table's `budget-s` column;
[heuristics.md](heuristics.md), "Heuristics report").

**One solve per `Solver`.** W starts at zero with each MIP solve (its
accounts live in the MIP solver's data). The heuristics report's tallies
and the heuristic ledgers live in `SolverHeuristics` as long as the
`Solver`; the ledgers start fresh at every `Solver::solve`
(`setup_root_heuristics`), the report rows are not reset, so a second
solve on one object adds to the first one's rows.

**The ledger reads W.** The MIP solver hands W to the heuristics before
every heuristic call. At `-j 1` under work budgets W is deterministic at
every read, so the ledger's decisions are too; the ledger's constants do
not involve `-t`, so a solved instance's tree does not depend on the time
limit as long as no grant reaches the deadline clamp.

**When the workers' work becomes visible.** The master worker's tally and
the solving thread's accounts are current at every read. The other tree
workers' tallies are copied at sync points
(`BranchAndBoundData::syncSolveWork`): at each pause of the asynchronous
tree, before the deferred node heuristics run
(`AsyncTreeSearch::pauseAndSync`), at its end (`AsyncTreeSearch::finish`),
at the end of each round of the parallel round loop
(`TreeSearchDriver::runTask`) and before workers are destroyed
(`TreeSearchDriver::destroyOldWorkers`, where their tallies retire). Under
`-V` the Work rows split the tree workers' part into master, others (as of
the last sync point) and retired. The probe's side workers and the race
lanes are added after their join. At `-j 1` there are no other workers,
so W at a read is exact.

### IPX and crossover work

IPX counts its work, and every IPX solve on an LP with a work account
books it. `ipxWork` (`third_party/highs/highs/ipm/IpxWrapper.cpp`), in
simplex ticks:

- 0.37 per linear solver iteration (`kktiter1 + kktiter2`) times the
  entries, rows and columns of the model IPX solves
  (`kIpxTicksPerKktEntry`);
- 0.30 per entry visited computing a tableau row (`ipx::Basis::TableauRow`:
  crossover's pushes, the maxvolume basis updates, the basis
  preconditioner; `kIpxTicksPerTableauRowEntry`);
- 1.2 per LU operation (`ipx::BasicLu`: BASICLU's flops per factorization
  plus the matrix entries, its flops in sparse solves, and nnz(L) + nnz(U)
  + nnz(R) + dim per dense solve; `kIpxTicksPerLuOperation`).

The last two are counters added to IPX (`ipx::Info::work_tableau_row`,
`work_lu`), filled at the end of every solve, stopped or not.
`Highs::cumulativeIpxWork` sums an instance's solves and
`BeersObjectLp::accountWork` adds it for the work account; `effort()`
itself stays the simplex clock: work limits stop on it, IPX does not poll
it, and the heuristics that run IPX price it in their own work models
(DVS's `kIpm`).

The counts are deterministic: two IPX solves of the same LP book the same
work. At `-j 1` no race runs and the IPX solves inside W (the analytic
centre, the recovery IPM, a root solved with `mip_lp_solver=ipm`) run to
their end. At `-j >= 2` each IPX lane of the root LP race runs beside the
dual simplex, and only the participant whose answer is used is booked:
the others' work would grow the ledger's allowance q W with work that
produced no answer (`-V` prints it on the `[root-race] ... answer used;
others' work ... not in W` line). The winner runs to its end, so the
amount booked for a given winner does not depend on the schedule, but
which approach wins does. In the strong-duality block's first LP and EF a
lane can be declared winner while the dual reaches its optimum before it
polls the stop flag; `sdBlockLpRaceAnswer` then keeps the dual's answer
and W holds the dual's work. In the main root LP (`runRootRace`) a
winning lane's basis is always installed.

### Auxiliary-LP clock: presolve, postsolve, scans and model loads

The auxiliary LPs (the greedy completion, DVS, the polish, strategy cuts,
the follower-policy cuts,
the user dual completion: everything `make_aux_lp` builds, on the
`BeersLpWorkClock::kAuxiliary` clock, `BeersObjectLp::setWorkClock`)
are budgeted in their `effort()`. The synthetic ticks count FTRAN / BTRAN /
DSE update work only; presolve, postsolve, PRICE / CHUZC / CHUZR and model
loads book nothing on them, and on the follower LPs of square47 and
square41 they are most of the wall. The clock adds:

- **Scans:** `kAuxTicksPerScanEntry` = 0.36 per entry the simplex kernels
  visit (`Highs::cumulativeScanWork`, the counter of
  "PADM block solves: PRICE/CHUZC/CHUZR scan work" below).
- **Presolve:** `kAuxTicksPerPresolveWork` = 39 per presolve unit
  (`Highs::cumulativePresolveWork`: per LP presolve run the matrix edits,
  every link / unlink of an entry into presolve's row and column
  structures, the loading included, plus the incoming nonzeros and 4 per
  row and column).
- **Postsolve:** `kAuxTicksPerPostsolveWork` = 0.85 per postsolve unit
  (`Highs::cumulativePostsolveWork`: the reductions undone, the 8-byte
  words of reduction data read back and the nonzeros of the row-activity
  recompute).
- **Model loads:** `kAuxTicksPerLoadEntry` = 15 per nonzero, row and
  column handed over and `kAuxTicksPerLoadCall` = 980 per call, for every
  `passModel`, `addRows`, `addCols` and `clone` (`BeersObjectLp::noteLoad`,
  `loadWork()`).

The counters are counted, never timed, and no HiGHS decision reads them:
`cumulativeSyntheticTick()` contains none of them, so a consumer sees them
only where its clock reads them. A request with a work stop hands the
presolve what is left of it (`Highs::setPresolveWorkLimit`); the presolve
stops at its next limit check past it and the partially reduced LP then
stops on work in the simplex.

A load happens between solves, so no solve's own work changes; a budget
sees a load where its baseline predates it: the polish (its first fire's
baseline is 0, before the lazy build), the root completion (`BilevelGreedy`
builds the follower LP in its constructor and the HPR and dual-selection
LPs lazily; under a tick budget the first `run()` books the follower LP's
load and each lazy build its own, `charge_build`), and strategy cuts (the
Kelley loop's cut rows). DVS reads only its solve windows, and the user
dual completion's single build is outside its fixed admission charge.

Instances not built by `make_aux_lp` -- the MIP's node-LP route, the
λ-cleanup lane, setup LPs -- keep the synthetic ticks: a PRICE term on the
node route would move every node budget.

### The engine's charge

Where the Beers LP engine answers a solve (`bilevel_simplex_solver=beers-lp`,
the default), it adds its own iteration work, scaled by `kBeersLpTickScale`,
to the object's synthetic tick counter; every clock above reads it there
once. The charge, its scale and why it has no floor and no cap:
[beers_lp.md](beers_lp.md), "4.8 Effort charge".

### The heuristics' own work models

DVS prices its LPs with a fitted model (`dual_vertex_search.cpp`: `kTick`
x the LP's effort + per-solve size + iterations x rows + presolved size;
"DVS tick weight" below). CLNS counts its own model (`clns_effort_`). A
MIP solve a heuristic runs (a PADM MIP block, a stock sub-MIP) is charged
`mip_solve_work`: the larger of its joint-LP work and its LP iterations at
max(`kMipTicksPerIterationFloor` = 42 000, `kMipTicksPerIterationNnz` =
1.26 x nonzeros) ticks each ([heuristics.md](heuristics.md), "PADM with
MIP blocks", has the fit). User services and callback admissions charge a
fixed `kUserCertFixedTicks` = 5000 units, so zero-pivot calls still
advance their accounts. The follower recession check charges a structural
admission of 1 + 8 x (follower columns, rows and matrix and objective
entries) (`follower_unboundedness.cpp`) and caps the remaining LP work;
running out of it is inconclusive, never a certificate, and its scans and
exact verification also keep the global deadline.

## Stops on work and on the wall

### Auxiliary-LP stops and budget sizing

Under work budgets a site that can run into its budget stops on work, its
solver object's `effort()` against a per-solve stop. Its wall limit is a
safety net, and every site clamps it to the `-t` wall left
(`HeuristicBudget::wall_left` where the site reads a callback snapshot;
CLNS reads the MIP timer against `-t`, the greedy its own deadline). The
relative nets (a factor x cap) act in wall mode only:

| Site | Work stop (`BEERS_DETERMINISTIC=1`) | Wall stop, work budgets | Wall stop, wall mode |
|---|---|---|---|
| DVS (`dvs_budget_mode`, `DualVertexSearch::run_lp`) | its work model's cap; without a point the ledger's fixed no-point cap (`LedgerLimits::dvs_nopoint_cap`, 30) | the `-t` wall left | per call min(`-t` left, max(1, `kHeurWallFactor` x cap) + 0.05 s) |
| Polish (`BilevelRounding::run`) | each solve: `work_deadline` = the polish LP's `effort()` + max(1, the fire's remaining effort x `BEERS_TICKS_PER_SEC`) | one deadline per fire, the `-t` wall left, shared by its solves | per solve min(fire deadline, effort left in wall s) |
| Greedy follower LPs (`BilevelGreedy::solve_time_limit`) | the tick budget | the `-t` wall left | min(budget, `-t` left) |
| User dual completion (`user_complete_duals`) | the service's account | the `-t` wall left | min(`-t` left, the budget) |
| User follower response (`user_follower_response`) | the service's account | the `-t` wall left | min(`-t` left, the cap) |
| Root PADM, serial (`padm_run_root`) | the run's budget; every LP block solve clamped ("Root-PADM work budget") | the `-t` wall left | the budget in wall s |
| PADM lanes (`padm_run_lane`, `bilevel_padm_lanes`) | the lane ledger's grant at launch; every LP block solve clamped | the `-t` wall left | min(budget, max(1, `kLaneWallFactor` x budget) - time since the lane's start, build and stall rescue included) |
| Node PADM (`padm_run_node`) | the ledger's grant; every LP block solve clamped ("Node-PADM work budget") | the `-t` wall left | the budget in wall s |
| Strategy cuts (the Kelley loop, `strategy_cuts.cpp`) | `work_deadline` = the Kelley LP's `effort()` at the start + cap x `BEERS_TICKS_PER_SEC` (auxiliary clock) | the `-t` wall left | min(`-t` left, the cap in wall s) |
| Follower-policy cuts (`policy_cuts.cpp`) | the step's work (its LPs' auxiliary clocks plus its own scans) against the cap x `BEERS_TICKS_PER_SEC`, and the first rule search against one effort second; each solve's `work_deadline` is the nearer of the two | the `-t` wall left | min(`-t` left, the cap in wall s); the first-search stop stays in work |
| LP presolve of an auxiliary LP | the request's work stop (`Highs::setPresolveWorkLimit`) | the site's net | the site's net |
| CLNS (`complementarityLns`) | its work model; each dive's LPs carry a work deadline | the `-t` deadline | its budget in wall s, checked between dives, and the `-t` deadline |

`kHeurWallFactor` is 5 (`root_primal.hpp`), `kLaneWallFactor` 2
(`padm_driver.h`). A wall-stopped solve ends at a different point from run
to run (neos-933966_0_100's first wall-stopped polish ends at 8,282 or
8,368 iterations).

Every `LpSolveRequest` limit is relative to that solve: `Highs::time_limit`
is read against the instance's cumulative run clock, and the solver object
offsets it by `getRunTime()` and restores it, so a persistent auxiliary LP
cannot turn one solve's cap into a budget over all its solves. PADM's
persistent block models do the same (`padm_block.cpp`); without the offset,
once a model's solves add up to the per-call budget every later solve is
refused near iteration 0.

### Size effort budgets from deterministic quantities only

A budget is sized from deterministic quantities: W, the ledger's
constants, fixed caps. `HeuristicBudget::bnb_time_limit` is `-t` under
work budgets; in wall mode it is `-t` minus the wall preparation time
(`set_budget_after_preparation`), so a budget sized from it carries
load-dependent digits, visible where a heuristic runs to the cap and the
stop of its last LP moves with them. Sized from it in wall mode:
`bnb_time_left()` (every `heur_budget()` clamp near the end of the effort
budget) and the greedy completion's uncapped budget. The no-point DVS cap
is a constant (30), not a share of the time limit; a cap sized from the
wall preparation time makes mine-90-10_50_50's no-point DVS stop its last
LP at a load-dependent iteration (`beers_dvs_nopoint_repro`).

A budget is sized against one clock. When the clock changes, a cap keeps
its meaning only if it is rescaled by what the change does to the work it
caps, measured once, as one constant, never per instance. One cap is
rescaled this way for the auxiliary-LP clock, the polish's: 5 x 1.086
effort seconds ([heuristics.md](heuristics.md), "The polish cap on the
honest clock"). No other budget's decision depends on the clock; node
PADM is charged in PADM's own measure, which the auxiliary-LP clock does
not touch; one
global factor on all budgets measures worse
([measured_negatives.md](measured_negatives.md#pools-on-the-honest-auxiliary-lp-clock-what-was-measured-and-not-kept)).

A polish at its 5 effort-s cap takes 1.8-5.6 s of wall across eilA101-2,
nw04-0.5, tbfp-network, s250r10 and square41.

### PADM's hard wall stop

PADM's wall limit is a hard stop, checked whether or not a work budget is
set (`DefaultTerminator::terminate`, `beers/padm/padm_heuristic.h`): it is
the deadline of the solve the heuristic runs inside. Disabling it under a
work budget would let PADM run unbounded in wall time wherever the
calibration is optimistic: the run overshoots the caller's `-t`, or hands
a block solve a time limit of about 0, which aborts at iteration 0
(`PadmReformulation` returns `TIME_LIMIT` on such an input). The stop is
truncate-only: it only shortens a budget, so runs stay repeatable wherever
it does not bite.

## PADM work measure

Every LP block solve of PADM, root and node, is charged ONE quantity, by
the per-solve clamp callback and by `PadmReformulation::synthetic_ticks()`
(the run budgets) alike (`BeersObjectLp::blockWorkOf`, the
`BeersLpWorkClock::kBlock` clock of a block LP):

    work = update + build / 64 + 0.25 x scan
           + 26 x presolve units + 0.73 x postsolve units

`update` is the synthetic ticks (with the engine's charge where the engine
answered the block, `bilevel_node_lp_padm_blocks`); the other terms
follow. A continuous linear block is an LP on its own solver object
(`make_lp_from`); a MIP block is a raw `Highs` model charged
`mip_solve_work`. The clamp stops within one iteration (or one
refactorization) of its cap; on a block the engine answered it can pass
the cap by up to one engine iteration's charge (`engine_max_step`).
`BEERS_PADM_SUBSOLVE_TRACE` prints one `[padm-sub]` line per LP block
solve with every term, the clamp, the solve's own time limit
(`time_limit`) and the limit set on the block's persistent solver object
(`time_limit_set`). Where the solver object's own solve runs (the host
solve; under `bilevel_simplex_solver=highs` every block solve), the set-up
deducts the call's time before it from `time_limit`
(`BeersObjectLp::setUpOf`) and adds the run clock before the solve
(`run_time0`, `BeersObjectLp::applyRequest`). `time_limit_set` is `inf`
where no limit was set on the solver object: the request set none, or the
engine answered by its own path, which reads the request's relative limit
(under the default `bilevel_simplex_solver=beers-lp` and
`bilevel_node_lp_padm_blocks=true`, every solve the engine answers).

### PADM block solves: PRICE/CHUZC/CHUZR scan work

Native ticks count factor solves only; PRICE and CHUZC are free, so
without a scan term a wide block is almost uncharged (nw04-0.100000's 1st
block, 37 rows by 87482 columns, books 2950 ticks per primal iteration
against 1.65 ms of wall). HEkk keeps a third monotone counter,
`cumulative_scan_work_` (`Highs::cumulativeScanWork()`), of the matrix and
vector entries the simplex kernels visit (PRICE, `HEkk::priceScanWork`;
CHUZR, CHUZC and the updates of the dual and primal simplex), charged once
per kernel call from counts the call already holds (no timer, no
per-entry increment).

The counter feeds no reinversion decision, so plain HiGHS behaves bitwise
as without it. The block measure weighs it by `kPolicyTicksPerScanEntry` =
0.25.

### PADM block presolve and postsolve

A block's cold first solve presolves (nw04-0.1's 1st block spends 0.46 s
of its 0.96 s there). The block measure adds `kPolicyTicksPerPresolveWork`
= 26 per presolve unit and `kPolicyTicksPerPostsolveWork` = 0.73 per
postsolve unit (the auxiliary-LP clock's units, priced at the policy
rate), and a clamped block hands its presolve the clamp as a presolve work
limit (`Highs::setPresolveWorkLimit`, reset on disarm).

### The INVERT term

HEkk keeps the factorization work apart, `cumulative_build_synthetic_tick_`
(the sum of `HFactor::build_synthetic_tick`); the tick counter itself does
not include it. The block measure adds it divided by
`kBuildTicksPerPolicyTick` = 64: eight node-PADM instances with measurable
INVERT time book 0.7-2.0e10 build ticks per second of INVERT, against the
policy rate of 2.1e8. Ordinary runs have about equal build and update
ticks (HiGHS reinverts when the two balance), so the term adds about 1.5 %
to their work; a solve stuck in a refactorization loop is charged its
INVERT at about the policy rate.

### Node-PADM work budget inside block solves

Node PADM's budget is the heuristic ledger's grant, converted to work
units. Three things together make a budget alone miss an expensive run:

1. Under work budgets node PADM's wall limit is the global deadline.
2. The terminator (`DefaultTerminator`) reads the run's work budget only
   between ADM block solves, so without a per-solve clamp one solve can
   run until the deadline.
3. The update ticks miss INVERT: neos-1337307_0_100's node-PADM 1st block
   is a primal simplex that refactorizes every ~3.4 iterations
   (`kRebuildReasonPossiblySingularBasis`); one such solve spends about
   half its wall in INVERT and its update ticks cover a few percent of
   its wall.

So under work budgets node PADM clamps every LP block solve
(`clamp_every_solve`) at 1x the run's remaining budget, for every block
type, with or without an incumbent, and the measure counts INVERT. A run
without a point draws the ledger's no-point account, which bounds such
runs together. A safety factor above 1 buys nothing for a normal solve: no
node-PADM block solve uses more than 0.066 of its run's remaining budget,
so a factor 5 sits about 75x above any normal solve, and on the
pathological solve it lets the solve run 5x its budget. A MIP 1st block
(`-r mip-lp` with integer leader columns, or the exact strong-duality rows)
is clamped through the block MIP's LP iteration limit
([heuristics.md](heuristics.md), "PADM with MIP blocks"). Wall mode has no
tick clamp: the run's wall limit is its budget.

### Root-PADM work budget inside block solves

Under work budgets `padm_run_root` sets `clamp_every_solve` too: every LP
block solve of padm-root, padm-alt and their stall rescues is clamped at
1x the run's remaining budget, as on the lanes. A solve that finishes
inside the budget finishes exactly as without the clamp; only a solve that
crosses the budget is cut, and that run is over budget anyway. The
serial root path otherwise has only the `-t` deadline as its wall limit,
and the terminator reads the budget only between solves: a 1st-block
re-solve at extreme penalty costs (7e6-2e10) can stay in a
possibly-singular-basis refactorization loop, one refactorization per 2.3
pivots, for the rest of the time limit. In such a solve INVERT is charged
at about the policy rate; the rest of each rebuild and the failed
iterations are what the measure misses (0.58 of the wall), which the
clamp bounds without a per-rebuild charge
([measured_negatives.md](measured_negatives.md#root-padm-clamp-a-2x-safety-factor-a-per-rebuild-charge)).
A stalled run stops when its iterate ignores three penalty updates
([heuristics.md](heuristics.md), "PADM penalty stall"), and PADM (alt)
starts from the main run's state after its first ADM iteration
([heuristics.md](heuristics.md), "PADM (alt) warm start"); both read the
iterate and a fixed iteration count, never a clock.

The root progress probe, which aborts a root run that has closed no ADM
alternation, is a budget fraction ([heuristics.md](heuristics.md), "PADM
root stopping rule (measured)").

### Partial minimum without the confirming alternation

The PADM loop declares a partial minimum without the confirming
alternation once the 1st block's next costs equal its last ones
([heuristics.md](heuristics.md), "Partial minimum without the confirming
alternation"). The decision compares the 1st block's costs exactly, built
from the 2nd block's point and the penalty, never a clock, so it is
deterministic. The confirmation it counts without solving charges no
work, so every budget the run reads is reached later or not at all.

## Calibration

The conversion constants are calibrated on the machine that measured
them. A budget is a fixed amount of work, so on slower hardware it takes
proportionally more wall clock -- a larger share of a wall-clock time
limit than it is sized for. No per-budget wall cap exists: even a
truncate-only one would change behaviour on the reference machine too.
The wall caps on top of the work budgets are the global `-t` deadline and
PADM's hard wall stop.

Each work term is priced so that one effort second is about one wall
second of the work it counts, on the reference machine:

| Constant (where) | Calibrated against |
|---|---|
| `BEERS_TICKS_PER_SEC` (`det_ticks_per_sec()`) | the policy rate: the nominal budgets' seconds in simplex ticks of the HEkk simplex |
| `kIpxTicksPer*` (`IpxWrapper.h`) | least squares on the relative error of every IPX solve over 50 ms of 70 runs with `mip_lp_solver=ipm` (root LPs with crossover, recovery IPMs, analytic centres) at the policy rate; effort / wall median 0.99, p10-p90 0.79-1.27. Iteration counts alone do not track IPX: crossover's time goes into dense tableau rows on one instance and into LU solves on another, which the per-entry and per-flop counters see |
| `kAuxTicksPer*` (`BeersObjectLp.h`) | the rate the auxiliary simplex ticks already book, 3.6e8 per wall second (median over the measured auxiliary LPs): presolve 109 ns per unit, postsolve 2.35 ns, scans 0.95-1.09 ns per entry (follower LPs without presolve), loads 41.45 ns per entry and 2.715 us per call (fit over 178 builds of at least 2 ms, predicted / wall median 1.01, p10-p90 0.82-1.09) |
| `kPolicyTicksPerScanEntry` (`BeersObjectLp.h`) | the policy rate: the scan-bound nw04 block costs 0.26-0.28 and sprint02's 1st block 0.31 policy ticks per entry; over all blocks of seven instances the work / wall log-sd falls from 1.71 (factor only) to 0.91 and is flat for 0.25-0.5 |
| `kPolicyTicksPerPresolveWork`, `kPolicyTicksPerPostsolveWork` | 126 ns per presolve unit over 68 presolving block solves, 3.5 ns per postsolve unit over 48, at the policy rate |
| `kBuildTicksPerPolicyTick` | build ticks per second of INVERT time ("The INVERT term") |
| `kTick` (`dual_vertex_search.cpp`) | "DVS tick weight" below |
| `kMipTicksPerIteration*` (`det_effort.hpp`) | wall per LP iteration of PADM MIP block solves on ten instances ([heuristics.md](heuristics.md), "PADM with MIP blocks") |
| `kBeersLpTickScale` (`BeersLpEditLog.h`) | native ticks per wall second on the same trees ([beers_lp.md](beers_lp.md), "4.8 Effort charge") |
| `LambdaProbeWorker::kWorkPerTick` (`LambdaProbe.h`) | probe scan work per wall second over native node-LP ticks per wall second: 0.4 is the median over the deep-gate study's 13 probe cells, per cell 0.22-0.88 |

The tick-based measures hold within a tolerance per model class, not
exactly: the ticks per wall second of the simplex span 3.0x over the unit
choice's eight instances and 18x over the node-LP traces (cap6000
3.6e7/s, OR30 6.6e8/s), since the ticks count update and hyper-sparse
work only. A wall-calibrated work model in place of the ticks tracks wall
better per instance but loses at seed-panel scale
([measured_negatives.md](measured_negatives.md#wall-calibrated-work-clock-for-the-heuristics),
[tick calibration](measured_negatives.md#tick-calibration-engine-work-model-and-padm-floor)).

### DVS tick weight

DVS's work model is a fit against the synthetic ticks; the scan term of
the auxiliary-LP clock adds to every DVS LP's effort, which the model's
per-solve and per-iteration terms had absorbed: over 191 root DVS calls
the booking with the scans runs a median 1.108x the tick-only one (p10
1.033, p90 1.150). `kTick` = 0.23 instead of the tick-only fit's 0.26
centres it back (the all-call median of with-scans / tick-only is 1.00 at
0.227). DVS's own model loads stay outside its work model, whose fit is a
wall fit of whole calls, builds included.

## Controls and tests

| Control | What it sets |
|---|---|
| `BEERS_DETERMINISTIC` | `1` (default): work budgets at every thread count; `0`: wall budgets |
| `BEERS_TICKS_PER_SEC` | the policy conversion of a nominal budget second into work units (2.1e8) |
| `-j` / `threads` | the thread count; only a one-thread run under work budgets is deterministic (`Deterministic yes`) |
| `--serial-tree` / `bilevel_parallel_tree=off` | the serial tree at `-j >= 2`; the parallel root phases still run |
| `bilevel_parallel_root_probe`, `bilevel_root_lp_race`, `bilevel_padm_lanes` | the parallel root phases at `-j >= 2` (`off`: the probe runs serially, no race, no lanes) |
| `-t` / `time_limit` | the global hard wall deadline, the one wall stop under work budgets |
| `bilevel_follower_unboundedness_time_limit` | the follower recession check's budget: nominal work seconds under work budgets, wall seconds otherwise (the banner prints `nominal work s` or `s wall time`) |
| `BEERS_DVS_TIME` | DVS's per-call cap in effort seconds (1.0), the ledger's DVS cap C; a test hook |
| `BEERS_PADM_PROBE` | the root PADM probe fraction (0.4; `0` disarms) |
| `BEERS_TEST_PADM_LANES_SEQUENTIAL` | test hook: the PADM lanes run one after the other at any `-j`, with their parallel budgets on the lane ledger, so a one-thread run exercises them deterministically |
| `BEERS_PADM_SUBSOLVE_TRACE` | one `[padm-sub]` line per PADM LP block solve ("PADM work measure") |

Their full rows are in [solver_options.md](solver_options.md). The ctest
cases that guard this file's statements:

| Case | What it checks |
|---|---|
| `beers_deterministic_backend` (`check_deterministic_backend.py`) | the core contract: four `-j 1` runs per relaxation (`lp-lp` with a binding work budget, `mip-lp`) give the same status, bounds, nodes, LP iterations, synthetic ticks, repair LPs and cuts, also with the sequential PADM lanes, whose two ledger lines repeat too; `Threads`, `Deterministic` and the budget policy rows at `-j` 1, 2, 4 with `BEERS_DETERMINISTIC` unset, `0` and `1`; work budgets binding at `-j 2`; `-j 2` finds the `-j 1` optimum |
| `beers_unit_solve_work`, `beers_work_report` | the booking of one LP, `copyFrom` keeping the target's account, a copied relaxation booking nothing; W > 0, the root's W no larger than the end's, W's joint part equal to `Synthetic ticks` at `-j 1`, two `-j 1` runs printing the same W, at `-j 2` master, others and retired adding up to W's tree parts |
| `beers_heuristic_ledger_time_limits` | a solved tree does not depend on `-t` while no grant reaches the deadline clamp |
| `beers_heuristic_nominal_budget` | nominal allowances do not depend on measured preparation time; INVERT work is counted apart from the update ticks |
| `beers_aux_lp_work` | presolve, postsolve and scans booked on an auxiliary-clock instance and only ticks elsewhere; a work stop inside the presolve; scans booked without presolve |
| `beers_rounding_budget_*` | the polish's per-call budgets: work stops, retry budget, deadline, invalid policy rates, wall mode |
| `beers_unit_root_race` | with a grace of 0: a lane's win installs its basis, a dual that reaches its optimum after a lane's win keeps its answer |
| `beers_user_heur_flooddet` | user certification in deterministic mode: the per-call certification limit |
| `beers_dvs_nopoint_repro` | four runs of mine-90-10_50_50 at `-t 12` with `BEERS_DVS_TIME=0.005` give the same no-point DVS fingerprint (LP iterations, ticks, effort) while its last LP stops on work |
| `beers_rootprimal_alive` | two runs of the root primal stack give the same fingerprint |
| `beers_user_service_budget`, `beers_user_heur_det` | user services under work budgets: same admission and verdict counts on repeat, independent of load |
| `beers_padm_work_measure`, `beers_padm_scan_work`, `beers_padm_work_wall` | PADM's one measure (every traced solve obeys the formula, callback and charge agree, an INVERT-bound solve occurs), a pricing-dominated solve charged and stopped by its scan work, wall mode without a clamp |
| `beers_node_padm_work_budget`, `beers_node_padm_load_independent` | the node-PADM clamp at 1x with and without an incumbent at a tiny policy rate; two runs, one with every core busy, agree on every node-PADM run's work and the tree (on Linux x86-64 the run's 100 nodes do not reach the INVERT-heavy solve, so there it checks plain repeatability) |
| `beers_padm_root_work_budget` | every root run ends within one block-solve step of its limit, the stall stop, the alternate seed, and the clamp at a tiny policy rate |
| `LpIfaceIpxWorkBooked` (in `beers_unit_tests`) | a barrier solve books the same non-zero work in two runs |

## Known limits

**`-j >= 2`.** Not deterministic (see the contract). W itself is
schedule-dependent there: the root race's winner, and the other workers'
work as of the last sync point. A worker other than the master is admitted
by the ledger on the W of the last hand-over, which may be stale, and the
order in which the workers' admissions and charges reach the ledger
depends on the schedule. The `-V` split of W into master, others and
retired is a readout consistency check: both sides come from the same
tallies in one `solveWork()`, so it does not prove that no worker work is
lost or counted twice, and whether others or retired is positive depends
on the schedule (a worker can start after its tree closed or restarted).

**The global deadline.** Every work-budgeted run can be truncated by `-t`,
and where it is depends on the machine and its load.

### Known remaining wall stops

In wall mode a DVS call whose work model underestimates its LPs by more
than `kHeurWallFactor` ends on the wall net, max(1, 5 x cap) + 0.05 s
(`DVS (no point)` ends at 150.05 s = 5 x 30 + 0.05 on
neos-5049753-cuanza_50_50), and is load-dependent there by construction.
Under work budgets that net is not applied: a DVS call stops on its work
model's cap or on the `-t` deadline, and CLNS checks only the `-t`
deadline. A mis-rated work model therefore overruns its cap in wall time
without bound: `DVS (no point)` runs 141-217 s of wall against its 30
effort-s cap on kasavu_50_50, cuanza_50_50 and cygnet_50_50 at `-t 300`.

The root completion is uncapped (bounded by the wall deadline and the
effort left): a cap costs square47, jarama and supportcase12 their only
incumbent on every seed.

### Work no clock counts

- Per-iteration simplex overhead the ticks miss on some LPs:
  neos-5049753-cuanza's follower LP books 1.1e8 work units per wall second
  with the scan term, a third of the median auxiliary LP's rate; jarama's
  PADM block simplex runs 1.6-4.0 wall seconds per work second.
- INVERT is counted only by PADM. The other tick-stopped LPs (DVS, the
  polish, greedy follower LPs, the user dual completion, λ-cleanup, the
  tree's own clocks) do not add the term: it would move every one of their
  budgets, and their INVERT share is 0.3-3 % (the tree LP 1.4-4.3 %), no
  single solve above 0.13x.
- The node-LP route and the λ-cleanup lane book the synthetic ticks (and
  the engine's charge) only, no scans.
- MIP presolve and the separators' own work (cut generation, aggregation,
  tableau rows outside a solve) book nothing anywhere; domain propagation
  counts its own units (`VariableDomain::getPropWork`, `getScanWork`),
  which no calibration ties to ticks.
- A MIP 1st block of PADM is bounded through its LP iteration limit, a
  fitted charge per iteration, not a count of its work.
