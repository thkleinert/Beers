# Heuristics

The heuristics build bilevel-feasible points for the KKT model's branch and
bound. Every point they produce is a candidate: it ends in the MIP solver's
own acceptance (`trySolution`, `addIncumbent`), which re-checks it, so a
heuristic can cost time or a point but never a wrong answer. Code keeps the
contracts; this file keeps the design and the reasons for it.

Reading map:

- [One path for every relaxation, mode and block
  type](#one-path-for-every-relaxation-mode-and-block-type)
- [Schedule](#schedule): the call points, the root pass in order, separation
  rounds, the end of the root, restarts, nodes, `-j >= 2`
- [The heuristic ledger](#the-heuristic-ledger): the one budget, and the
  stock HiGHS heuristics on it
- The engines, one section each: [completion](#completion),
  [polish](#rounding-integer-columns-and-the-lpcc-framing), [PADM](#padm),
  [dual vertex search](#dual-vertex-search),
  [leader-lifted second seed](#leader-lifted-second-seed),
  [complementarity RINS and the root
  overlay](#root-primal-stack-complementarity-rins-and-the-root-overlay),
  [candidate one-opt](#candidate-one-opt)
- [Candidates, certification and the
  incumbent](#candidates-certification-and-the-incumbent)
- [`mip-lp` heuristics](#mip-lp-heuristics)
- [User-defined heuristics](#user-defined-heuristics)
- [Heuristics report](#heuristics-report)
- [Controls](#controls), [Tests](#tests), [Known limits](#known-limits)

The work measure, the stops on work and on the wall, the clamps of auxiliary
LPs and PADM's work measure are [determinism.md](determinism.md)'s; option
semantics are [solver_options.md](solver_options.md)'s; where a heuristic LP
is solved is [beers_lp.md](beers_lp.md)'s.

## One path for every relaxation, mode and block type

A heuristic has one code path. Budgets may differ by block type; the code
and the behaviour of an engine do not differ by block type, by relaxation
(`lp-lp`, `mip-lp`) or by mode (work budgets, wall mode). The code keeps it
so:

- **Relaxations.** The same engines run in `lp-lp` and `mip-lp`
  (`SolverHeuristics::setup_root_heuristics`). Each engine keeps the integer
  columns integral by itself (["`mip-lp` heuristics"](#mip-lp-heuristics)),
  and every candidate passes the same acceptance, which checks integrality.
- **Modes.** Every budget is read through one clock,
  `HeuristicBudget::heur_clock` (work under `BEERS_DETERMINISTIC`, the
  default; wall seconds otherwise), and every cap is clamped by one
  definition of the wall left (`HeuristicBudget::wall_left`). The engines
  run the same steps in both modes.
- **Block types.** A PADM first block is an LP or a MIP; both are clamped at
  the same factor of the run's budget, and the MIP block's clamp reaches it
  through its LP iteration limit (["PADM with MIP
  blocks"](#padm-with-mip-blocks)).
  The ledger's floors and caps (`HeuristicOptions::LedgerLimits`) are one
  set for every block type.
- **Presets.** The literature preset switches engines off through their
  feature controls; it adds no path of its own.

## Schedule

The MIP solver drives the bilevel heuristics through its heuristic hook
(`MipHeuristicHook`, installed by `SolverHeuristics::setup_root_heuristics`)
at five call points (`MipHeuristicCallPoint`, mapped from the external
solution query's origins in `BranchAndBoundData::queryExternalSolution`).
`KktHeuristics::run_heuristics` dispatches them; on every call it first
anchors the wall clock (`HeuristicBudget::note_callback_entry`) and adopts
the effective bounds once (["Effective KKT
bounds"](#effective-kkt-bounds-for-every-heuristic-lp)).
The MIP solver runs its own primal heuristics around them.

| call point | when | what runs |
|---|---|---|
| before the root | after setup, before the root evaluation (`runRootRestartPhase`) | feasibility jump, on a model without complementarity pairs only; the trivial heuristics, on a model without continuous columns only (`trivialHeuristics`) |
| `kFirstRootLp` | the first root LP point, before separation; once per solve | the root lambda overlay (after a root LP of at least 4 effort seconds), then the root pass |
| after `kFirstRootLp` | on a pair model with integer columns whose completion is available, at every root; feasibility jump at the first one | feasibility jump and randomized rounding (["Stock heuristics"](#stock-heuristics)) |
| `kRelaxationPoint` | after each stock heuristic of a pair model that left a point violating a pair | the completion from that point |
| `kRootSepaRound` | after a root separation round, while no incumbent exists | the completion on the round's point (a pattern already tried is skipped) and the user heuristics of that call point, with one candidate vector and one `inject_best` |
| root heuristics pass of `evaluateRootNode` | after separation, at every root (also a restarted one) | complementarity RINS when an incumbent exists, then the stock root heuristics (`runRootHeuristicsPass`) |
| `kRootDone` | the end of the root | without an incumbent, the root overlay on the end-of-root point; if the first pass never ran, that pass, late; else, without an incumbent and from a different root point, a second pass; then the no-point dual vertex search |
| `kNode` | every K-th evaluated open node | node PADM, then the user node heuristics |
| tree | node evaluation, dives | the stock heuristics where they apply (["Stock heuristics"](#stock-heuristics)) |

The root pass runs once per solve: a restarted root does not repeat it
(`HeuristicLatches::heur_root_done_`), while complementarity RINS and the
stock root heuristics run at every root. Nothing in the ledger is reset at a
restart.

### The root pass

`RootHeuristicPass::run` runs the root engines as one chain, in this order:

1. the leader-lifted root point is computed (`HeuristicFacts::leader_lift`;
   none on a model without twins);
2. at `-j >= 2`, the PADM lanes start on their own threads
   (["PADM twin lanes"](#padm-twin-lanes));
3. the user heuristics of slot `kFirst`;
4. the completion from the root LP point, its second seed from the lifted
   point, and the polish of the better completion;
5. the root-LP dual vertex search lane, only where the completion is off
   (and from the lifted point); with no point after it, the early no-point
   walk;
6. root PADM, then root PADM from the lifted point;
7. the alternate-seed pass: the completion and PADM again from the
   alternate root point (the plain LP's optimum without the strong-duality
   rows);
8. the user heuristics of slot `kLast`;
9. the lanes join, limited to 1.1 times the chain's effort; the seeded dual
   vertex search from the chain's best candidate, and once more from the best
   lane point when that is strictly better;
10. `CandidateInjector::inject_best` offers the candidates, best objective
    first.

**An engine is never truncated mid-run.** The ledger admits each engine at
its start; between engines the pass stops only on the `-t` wall deadline
(`RootHeuristicPass::budget_check`) or at the root bound
(`heur_proves_optimal`, on an accepted point). A partial follower LP yields
nothing, so the completions are uncapped and charged what they used.

**The closed-gap stop.** No heuristic starts, and none continues past its
next check point, once the incumbent is optimal within the solver's gap
tolerances against the global dual bound. The test is the tree's own
termination test: the bound lies above the optimality limit of the
incumbent (`mipNewUpperLimit`, which `computeNewUpperLimit` is), with
`mip_rel_gap`, `mip_abs_gap`, the feasibility tolerance and, for an
integral objective, its rounding (`heuristicGapClosed`, `MipHeuristicHook.h`;
the tolerances reach the hook's engines with every call,
`noteGapTolerances`). The solving side applies it to its own state
(`BranchAndBoundData::gapClosed`: `lower_bound > optimality_limit`) before
every call of the heuristic hook (all call points, the user heuristics included) and of the
user-solution callback, before every
stock heuristic call (`StockHeuristicScope`; another tree worker tests its
own incumbent against the solve's dual bound, which moves only between the
workers' parallel phases), before and inside the CLNS
ladder and before the root lambda overlay. The tree closes on the same test:
the global dual bound includes the probe's bound on improving solutions,
which no node carries, so it can close the gap while nodes are open; the
tree then drops them (`noteGapClosedTree` logs how many). Inside a hook call the dual bound
is the one the call publishes: the solving thread is inside the call, so the
global bound does not move until it returns. There the same test ends the
root pass between engines (`RoundPoints::at_bound`, `heur_proves_optimal`),
the dual vertex search walk at its next step (`DualVertexSearch::Params::
stop_obj`), and a PADM run before its next improvement round
(`padm_heuristic::Parameters::gap_closed`, on the run's best point or the
external incumbent). Every heuristic objective, a candidate's, PADM's
objective and its objective cut's right-hand side included, is in the
original space: it includes the leader objective constant, as the bounds
do. The bound is
always the global one, never a node's: PADM's first block is the whole
problem's relaxation, so only a global bound bounds what a run can find.
Stopped at a check point, not inside a call: a completion or polish (one
call), a PADM block solve (the run ends at the alternation's decision), a
stock heuristic's sub-MIP (it ends on its own cutoff, the incumbent's
upper limit) and a user heuristic's `run()`.

**A point must be good enough.** A point counts as "in hand" only within
`kHeuristicPointGap` = 0.5 of the dual bound of the run's own call,
`(best - bound) / max(1, |best|) <= 0.5` (`heuristicPointInHand`,
`MipHeuristicHook.h`; `RoundPoints`), where `best` is the smallest
objective in hand (the tree's incumbent and the pass's accepted
candidates). Without a finite bound a point counts by its existence. A
point in hand moves an engine from the no-point account to the point
account of the ledger; a weak point must not take the no-point allowance
from the PADM run that finds the real one.

### Separation rounds and the end of the root

While no incumbent exists, each root separation round offers its LP point
to the completion (`GreedyDriver::sepa_round_builtin`) and to the user
heuristics of `kRootSepaRound`; patterns already tried are skipped. At the
end of the root (`KktHeuristics::root_done_heuristics`), a root without an
incumbent gets the root overlay on its end-of-root point and, when that
point moved since the first pass, a second pass; the no-point dual vertex
search runs once per solve when still no point exists
(`DvsDriver::end_of_root_nopoint_due`).

### Node cadence

The MIP publishes a node LP point every K-th evaluated open node (the node
query frequency, `Highs::setMipNodeQueryFrequency`). With node PADM on
(`bilevel_padm_node`), K = `bilevel_padm_node_frequency`; otherwise the
user `kNode` heuristics own the cadence (["Where it runs"](#where-it-runs)).
`setup_root_heuristics` sets K on the KKT model, whichever hook is
installed. Node PADM is the only built-in node heuristic; on top of its
ledger admission, a dry-streak latch switches it off after
`BEERS_NODE_HEUR_DRY_MAX` (default 8) consecutive node passes that ran and
did not improve the incumbent; passes without an incumbent neither count
nor reset the streak (`KktHeuristics::node_heuristics`).

Under the parallel tree with more than one worker the cadence counts the
open nodes of all workers; the workers defer their points and the main
thread replays them at the next sync, newest first. The queue keeps the
newest 16 points, fewer when 16 would exceed 2^22 doubles
(`UserSolutionState::kMaxDeferredNodeQueries`, `kMaxDeferredNodeDoubles`);
an evicted or never-replayed point does not count toward the cadence
([parallel_tree_search.md](parallel_tree_search.md), "The node-heuristic hook").

### `-j >= 2`

The bilevel engines run on the MIP's main thread at every thread count. At
`-j >= 2` two things differ: the root pass starts the PADM lanes beside its
chain, on a ledger of their own, and the stock heuristics of the tree
workers draw the built-in ledger from their threads. What repeats at which
thread count is [determinism.md](determinism.md)'s ("Current contract").

## The heuristic ledger

Every built-in heuristic engine draws its effort from one ledger per solve
(`HeuristicLedger`, `beers/core/heuristic_budget.h`). It is the only budget
of the built-in engines, at the root and in the tree, except for the root
PADM lanes, which draw a ledger of their own (below). The same rule holds
for `lp-lp` and `mip-lp`, with and without the exact strong-duality rows,
and for every block type. Nothing in it depends on the
time limit (only the final clamp of a grant to the effort and wall left
does), so under `BEERS_DETERMINISTIC` a solved instance's tree is the same
at two `-t` whose deadline no heuristic reaches.

**Unit and reference.** The ledger counts effort seconds, what the engines
charge (work units / `BEERS_TICKS_PER_SEC` under `BEERS_DETERMINISTIC`, wall
seconds in wall mode). Its reference is W, the solve's own work with every
heuristic excluded, summed over the tree workers
([determinism.md](determinism.md), "The solve's own work"). The MIP solver
hands W over before every heuristic call (`MipHeuristicHook::noteSolveWork`)
and marks the end of the first root evaluation (`noteRootEnd`). W is in
effort seconds of ticks in both modes; in wall mode the share q W therefore
grows in ticks while the engines charge wall seconds, so admissions there
depend on machine speed and load.

**Two accounts.** With O = 5, q = 0.05 and N = 45 effort seconds
(`HeuristicLedger::kOffset`, `kShare`, `kNoPoint`):

- P, a point in hand (["A point must be good enough"](#the-root-pass)):
  O + q W during the root, min(O, P spent at the end of the root) + q W in
  the tree. The unused part of the offset lapses at the end of the root; a
  root that spent more than O pays the excess back out of the tree's share.
- N, no point in hand: N during the root, min(N, max(N spent at the end of
  the root, O)) + q W in the tree. It covers every run that starts without
  a point: root PADM and its lifted, alternate and rescue runs,
  the no-point dual vertex search, node PADM before a good incumbent, a
  completion or polish without a point. The root keeps the whole N for the
  run that finds the first point; in the tree the floor O keeps a no-point
  node run alive where the root spent little of N (root heuristics off, the
  user ledger).

The lapse and the floor are measured choices: a constant N for the whole
solve let node PADM without a good point draw what the root left of 45, and
without the floor node PADM and the user node heuristics stopped running on
short solves; a no-point account growing with W cut the root's first-point
run ([measured_negatives.md](measured_negatives.md),
"The no-point offset lapsing to the root's spend alone" and "A no-point
account growing with W; a completion capped at its account").

**Admission at call boundaries.** A call starts only if its account has at
least the engine's floor F left; its cap is min(C, left), fixed at the
start, and the effort it used is charged when it ends
(`HeuristicLedger::admit`, `charge`). Nothing pauses or resumes. A call
without a point draws N while N has F left, and P otherwise. A run that
starts without a point and finds one moves to P for the rest of it: PADM's
`point_tick_limit` (work budgets) and `point_time_limit` (wall mode) count
from the run's first point and are set to what P had left at the start; the
charge splits at the first point (`HeuristicLedger::charge`).

**Overshoot.** A call is charged what it used, also past its cap: the
completion has no cap, and complementarity RINS and PADM's block solves stop
only at their next limit check. On P the excess is paid back out of the
tree's share. On N the root's spend counts at most N when the tree's account
is sized (`HeuristicLedger::n_forgiven`): on large models one root run
overdraws N by tens of effort seconds at any thread count, and that debt
would close the no-point account for the rest of the solve and push the
no-point node runs onto the point account.

| engine | F | C |
|---|---|---|
| completion (root, alternate, lifted, separation round) | 1 | none (may overdraw its account) |
| polish | 0.1 | 5.43 (["The polish cap on the honest clock"](#the-polish-cap-on-the-honest-clock)) |
| PADM (root, alternate, lifted with the stall rescue, node) | 1 | none |
| PADM lanes (lane ledger) | 1 | none |
| dual vertex search (seeded, root LP, lifted, lane) | 0.05 | 1 |
| dual vertex search without a point | 0.05 | 30 |
| complementarity RINS (one admission per ladder) | 0.1 | 1 |
| stock HiGHS heuristics (one admission per call) | 0.1 | 1 (the call's sub-MIP LP iteration limit) |
| user heuristics (user ledger) | 0.05 | `time_cap`, else none |

The floors and caps have one home, `HeuristicOptions::LedgerLimits`,
resolved once per solve (`BEERS_DVS_TIME` sets the dual vertex search's cap,
a test hook). Every grant is then clamped to the effort left, and in wall
mode to the wall left, never below the engine's floor
(`HeuristicBudget::heur_budget`); the `-t` wall deadline reaches each engine
as its own stop.

**What stays outside.** The root lambda overlay keeps its own clamp and
books nothing. Outside the ledger as well: the polish's cap, the dual
vertex search's dry windows and its root-LP-cost skip, complementarity
RINS's dry-node stop and node limit, PADM's progress probe,
`bilevel_padm_node_frequency`, the node dry-streak latch, and PADM's
per-run parameters.

**No reset.** Nothing in the ledger is reset per pass or at a restart: the
alternate-seed pass draws it after the primary one, the end-of-root pass
after the first-root-LP pass, and a restarted root after the root before.

**Node PADM** is admitted at each cadence fire (`node_heur_scaffold`) and
charged at its end. Its point-in-hand test measures the incumbent against
the tree's global dual bound, which rises during the search: a run is
charged to P once the incumbent is within `kHeuristicPointGap` of it, and
to N before. Its block solves are clamped at the run's budget (factor 1)
with or without an incumbent; the N account, not a safety factor, bounds a
run without one. Node PADM has no warm-up: the tree's accounts grow with W,
so an easy instance finishes before q W buys a run.

**PADM lanes** (`-j >= 2`) have a ledger of their own
(`HeuristicBudget::lane_ledger`) with the same rule and the same W. They run
on threads the serial chain does not use, so they do not spend its budget:
the join leaves the chain's ledger as it is, and what follows it (the seeded
and lane dual vertex searches, complementarity RINS, the stock heuristics,
node PADM) is admitted on what the chain itself has left, as at `-j 1`. Both
lanes of a pass are admitted together at their launch, each with what the
account of the lane ledger has left (P or N, by the point in hand at the
launch), and charged at the join in their fixed order. Two lanes can
therefore spend up to about twice what the account had left, on N up to about
2 N. The rule above treats that excess as any other: on P it is paid back
out of the lane ledger's share in the tree, on N the part above N is forgiven
at the end of the root. Either way it touches only the lanes of a later root
pass. Charging the lanes to the chain's ledger, in full or as the longest
lane only, is a measured negative
([measured_negatives.md](measured_negatives.md), "PADM lanes charged to the
serial chain's ledger").

**User heuristics** have a ledger of their own (`HeuristicBudget::
user_ledger`) with the same rule and the same W (["Budget"](#budget)).

**What a call charges when it fails.** An engine that throws is charged the
effort its counters hold: the completion and the polish catch the throw on
their lane and charge the follower LP's and the polish LP's ticks, a dual
vertex search walk charges its effort model, and a PADM run that throws
inside a block solve charges its run ticks up to its budget
(`padm_run_core`). The uncharged cases are in ["Known limits"](#known-limits).

### Stock heuristics

Every call of a stock HiGHS heuristic (randomized rounding, shifting, ZI
round, root reduced cost, RENS, RINS, feasibility pump, central rounding,
feasibility jump) is admitted at its start and charged at its end like the
bilevel engines (`StockHeuristicScope`, `beers/bnb/MipCounters.h`;
`MipHeuristicHook::admitHeuristic`, which also admits the complementarity
RINS ladder). Its point in hand is the incumbent against the dual bound at
the call.

- **Pair models.** The stock heuristics are blind to complementarity pairs.
  `BranchAndBoundData::stockHeuristicsApply` is the one test of where they
  run: on a model without pairs; on a model with the exact strong-duality
  rows, where a point with an integral leader that satisfies the rows is
  complementary (feasibility jump and the trivial heuristics stay off there);
  and at the root of any other pair model with integer columns whose
  completion is available, where their points go to the completion (next
  item). A model without pairs solved by Beers has the hook and draws the
  ledger like an exact-row model.
- **Points that violate a pair** (`bilevel_relaxation_heuristics`,
  `beers/bnb/RelaxationPoints.cpp`). On a pair model with integer columns, as
  `-r mip-lp` builds it, a stock heuristic can find an integral leader that
  the bilevel heuristics miss, together with a follower part that is not
  optimal. Such a point is no incumbent and its value is no cutoff. The best
  one of a call is kept, points of the LPs the call itself solves included,
  and the completion computes the follower's response to its leader
  (`kRelaxationPoint`, table row `Completion (stock)`) right after the call;
  the result passes the same acceptance as every candidate. Points of other LP
  solves do not enter. Without the completion nobody could take the points, so
  none of the heuristics runs then: with `bilevel_greedy` or
  `bilevel_root_heuristics` off, and where the coupling gate switches the
  completion off (`MipHeuristicHook::completionAvailable`). Three heuristics
  take part, at the root only: feasibility jump, randomized rounding of the
  first root LP point, and RENS. They run after the bilevel root pass, which
  starts as it does without them. In the separation rounds no stock heuristic
  runs on such a model, since the completion itself runs on each round's LP
  point (`kRootSepaRound`).
- **The leader part.** Feasibility jump and the sub-MIPs of RENS search a part
  of the model without pairs (`BranchAndBoundData::dropDualBlock`): the
  columns that the rows connect to the integer columns, where a row with the
  dual of a pair does not count. All other columns are fixed: the duals, and
  on a few models also blocks of primal columns that no row without such a
  dual joins to an integer column. Every row with an entry in a fixed column
  is free: the stationarity rows, a corner row of the strong-duality root
  block, and a cut that holds a dual. Nothing that is fixed can therefore rule
  out a leader; the completion checks the result. The mark
  `BilevelAnnotations::leader_part` keeps presolve from comparing the columns
  of the part for dominance, which the pairs prevent on the model itself and
  which can take minutes on dense rows. The other stock heuristics and the
  calls in the tree are measured without value there
  ([measured_negatives.md](measured_negatives.md#stock-heuristics-on-pair-models-the-forms-not-kept)).
- **Price.** A heuristic sub-MIP's work does not enter W; it is the call's
  charge. Each sub-MIP is priced as a PADM MIP block solve is
  (`mip_solve_work`, `beers/util/det_effort.hpp`: the larger of its joint-LP
  ticks and its LP iterations at max(42 000, 1.26 nnz) ticks each), and every
  other LP iteration of the call (the RINS and RENS dives, a rounding's
  completion LP in `tryRoundedPoint` and `randomizedRounding`) at the same
  rate on the model's size. The cap is each sub-MIP's LP iteration limit
  (`mip_iteration_limit` of what the call has left); a dive is charged what it
  used. On the leader part of a pair model the cap is also the work deadline
  of the LPs of the RENS search, over all its retries, and a search that
  reaches it ends the call; no other dive is capped. Such a RENS call can
  still book more than its grant, for three reasons. The work of a search that
  ends below the cap is not deducted before the sub-MIP gets its limits. The
  LPs and the feasibility jump of a sub-MIP each get all that the call has
  left. The work deadline counts the ticks of the LPs, while the charge prices
  their iterations at the rate above. At a cap of 1 effort-s, calls of 2.0
  (co-100_50_50, the jump on top of the sub-MIP's LPs), 3.5 (sing326_0_100)
  and 3.7 effort-s (ex10_0_100) are measured. Feasibility jump solves no LP:
  on the leader part of a pair model, at the root and in the sub-MIPs of RENS,
  it books one tick per matrix entry it visits and stops at the call's cap and
  at the time limit; on a model without pairs it books nothing. Small LPs are
  overpriced by the rate's floor, and a sub-MIP's presolve books nothing
  (["Known limits"](#known-limits)).
- **Wall mode.** A call charges its wall time, less the wall of node-PADM
  runs that a serial dive's node query started inside it; its cap still
  becomes the sub-MIPs' LP iteration limit at the calibrated tick rate, so
  the limit does not follow the machine's speed.
- **Points.** On the master worker a call's `found` and `acc` count the
  improving incumbents of the stock sources (letters `C`, `F`, `H`, `I`,
  `J`, `L`, `R`, `S`, `Z`; `S` is a roundable point of an LP the call solves,
  `LpRelaxation::run`) during the call: a serial RENS or RINS dive queries
  the heuristic hook at its nodes, and a node PADM run started there
  publishes under `A`. On another tree worker a call counts an improvement
  of that worker's incumbent. At `-j >= 2` on a model without pairs, a
  point worker 0 finds waits in its buffer until the next sync, so the call
  that found it reports `found` 0.
- **`mip_heuristic_effort` = 0** switches the stock heuristics off in a
  solve with the ledger.
- **The stock rule.** `BranchAndBoundData::moreHeuristicsAllowed` (an
  LP-iteration share of 5 % with an offset of 10 000 iterations and an
  extrapolation by the pruned tree weight) returns true in a solve with the
  ledger, so the root's re-solve and second separation round after the root
  heuristics run whenever the root's bounds changed, and in the tree the
  first node of each plunge goes through the heuristic step. The rule
  decides only for a MIP solve without a ledger: a heuristic sub-MIP (its
  whole work is one charge of its caller), a PADM block solve (bounded by
  PADM's clamp; it runs no sub-MIPs) and a solve without the bilevel hook
  (`MipHeuristicHook::hasLedger`). A bilevel solve always has the hook: with
  every bilevel engine off it carries only the ledger
  (`MipHeuristicHook::runsEngines` false), the MIP solver treats its call
  points as without a hook, and complementarity RINS and the stock
  heuristics still draw the ledger. Inside a RENS or RINS call the stock
  rule's own retry stop (heuristic LP iterations against 100 000 plus half
  the node LP iterations) stays as the heuristic's own end; a call that has
  used up its cap starts no further sub-MIP.
- **Threads.** At `-j >= 2` the stock heuristics of the tree workers draw
  the ledger while the bilevel engines draw it on the solving thread; the
  ledger takes a lock. A tree worker other than the master is admitted on
  the W of the last hand-over and tests its own incumbent against no bound
  (a point in hand whenever it has one).

## The engines

Each engine section says what the engine does, what it starts from, how it
is bounded, what it reports and how it is tested. The ledger account of
every engine is in the ledger's table; the controls and tests are collected
in [Controls](#controls) and [Tests](#tests).

### Completion

The completion (`BilevelGreedy`, `beers/core/bilevel_greedy.h`; table rows
`Completion`, letter `G`) fixes a leader point and solves the follower LP
there: a follower optimum at a feasible leader is bilevel feasible, and the
follower LP's duals complete the KKT point. It is one engine with one
follower LP (`solve_follower` on the persistent follower model); primal and
duals come from that one solve.

- **Seeds.** The supplied LP point's leader (the root LP point, the
  alternate or lifted point, a separation round's point), with the whole
  cap; the HPR fallback seed (`try_hpr_fallback`) is solved and run only
  when that seed found nothing. Both round every integer leader column to
  the nearest integer and clamp to the box (`BilevelGreedy::leader_seed`);
  the response is checked against the leader rows.
- **Uncapped.** A completion is bounded only by the wall deadline and the
  effort left, and charged what it used, including the follower LP's
  presolve and the build of its LPs. A follower LP stopped part-way yields
  nothing.
- **Coupling gate.** The completion does not run when more than 10 % of all
  rows are leader rows that contain follower columns (`coupling_max` 0.10,
  `HeuristicManager::configure_root_engines`): there an arbitrary follower
  response rarely satisfies the leader rows, and PADM opens the chain. The
  gate is the chain's one order; PADM never runs before the completion
  ([measured_negatives.md](measured_negatives.md), "Root heuristics:
  variants not kept").
- **The polished point seeds PADM.** The completion's candidate is polished
  at once (next section); PADM's warm start and objective cut are the
  round's greedy seed (`GreedySeed`), set from the raw completion only when
  it improves the point in hand (`RootHeuristicPass::hand_greedy_seed`).
- **Duals.** The follower LP carries the effective bounds, so its reduced
  costs can leave the effective dual box. `BilevelGreedy::finish_duals`
  checks them beyond the gate's tolerance, and `select_duals` solves the dual
  LP of the original follower LP at the candidate's leader over the
  effective dual box (complementarity-restricted, zero objective, guarded by
  an exact check of its value against the follower LP's optimum). Any
  follower-optimal y and any optimal dual are complementary, so the selected
  dual ships with the solve's y. Where the box holds no optimal dual at that
  leader, the selection fails and the unselected duals ship; the gate's
  repair LP then decides.

A second LP over the follower's optimal face (a tie-break by the leader
objective) and a second follower solve for the duals are not part of the
engine: the tie-break changed no candidate, and a re-solve can land on
another optimal vertex of a degenerate follower that then needs repair
([measured_negatives.md](measured_negatives.md), "Root heuristics: variants
not kept").

#### C1.d in greedy: one dual aggregation, both sides

LL presolve rule C1.d aggregates duals: a dominated follower bound and its
witness row, a singleton in `y_j`, constrain `y_j` from the same side, so
their duals are one degree of freedom in column `j`'s stationarity row. The
KKT model pins `mu_j := 0` and keeps `lambda_r` as the representative (mass
can move `mu -> lambda` because bound-tight implies row-tight, never back).
PADM's second block adopts the model's dual column bounds and so solves the
aggregated dual from the start. The completion reads duals off a primal LP,
so it solves the disaggregated dual and aggregates afterwards, in one loop
over both sides (`BilevelGreedy::package_duals`):

    lambda_r' = lambda_r + mu_j / |a| ,   mu_j := 0

The single form is derived, not assumed: with stationarity
`D^T lambda - mu_lb + mu_ub = d_l` the two sides enter with opposite signs,
and the witness coefficient `a` has the opposite sign on the two sides, so
the flips cancel; `build_follower` drops a witness whose sign disagrees with
the block its dual index names. The shift is exact: no other column's row
moves (the witness is a singleton in `y`), `lambda_r' >= lambda_r >= 0`, and
a positive shift needs `mu_j > 0`, which pins `y_j` to the dominated bound
and makes row `r` tight. Room under the model's own `lambda` upper bound is
`apply_dominated`'s: a representative-valid bound is admitted on the upper
side behind `absorption_certified()` and refused on the lower side.
Releasing the dominated bound in the completion's LP instead is sound but
moves the vertex the simplex lands on
([measured_negatives.md](measured_negatives.md), "Root heuristics: variants
not kept").

The completion's duals reach the tree even when its candidate is not
injected: the polish decodes a side per pair from the candidate's dual
entries, so the dual it returns can change the polish's point and the tree.

### Rounding: integer columns and the LPCC framing

The polish (`BilevelRounding`, `beers/core/bilevel_rounding.h`; rows
`Polish`, letter `O`) re-optimises the leader objective over a candidate's
own complementarity pattern: it decodes a side for every pair from the
candidate (the side with the smaller value is fixed to zero; a row pair
chooses between `lambda = 0` and forcing the row active), rounds every
integer column to the nearest in-bounds integer, and solves the KKT LP
under those fixings with the leader objective. A feasible polish LP is an
exact bilevel-feasible point; an infeasible one is discarded. With the
integer columns relaxed the polish would return the fractional LP point,
which the acceptance rejects. The engine is the relaxation-driven recovery
step of LPCC branch-and-cut (Yu-Mitchell-Pang) recast as a root heuristic.

**It polishes completions only, at once.** `RootHeuristicPass::
polish_and_push` hands it the completion candidate just built, at both
sites that build one (the primary and the alternate-seed pass); there is no
end-of-chain polish and no scan over the candidate vector. A PADM point is
already leader-optimal on its pattern (PADM's first block optimises the
leader objective over (x, y) with the duals fixed), so the polish would
re-solve an LP whose answer is its input. A completion at the root bound is
not polished. Running before PADM, the polished point decides which account
PADM draws (`have_point`); PADM itself still runs and is stopped only at the
root bound or the deadline.

#### The polish cap on the honest clock

The polish's per-call cap is 5 effort seconds times 1.086, 5.43
(`HeuristicOptions::LedgerLimits::polish_cap`). The polish LP runs with
presolve off and books its PRICE / CHUZC / CHUZR scans on the
auxiliary-LP clock ([determinism.md](determinism.md), "Auxiliary-LP clock"),
so the same solve books more than its update ticks; 1.086 is the polish's
median ratio of the two over 189 root polish runs (p10 1.038, p90 1.150).
At 5.0 air04_0_100's polish (4.66-4.98 work seconds on the ticks alone) stops
short and the root incumbent is lost; at 5.43 it completes on four seeds of
five.

### PADM

PADM, the penalty alternating direction method (`beers/padm`, driven by
`PadmDriver`, `beers/core/padm_driver.cpp`; letter `A`), alternates between
two blocks: the first is the high-point relaxation's primal block (x, y)
(`ModelBuilder::hpr`, exactly the primal columns and rows), the second the
follower's dual block. The first block minimises the leader objective plus
a penalty times the strong-duality gap at the second block's duals; the
second re-solves the dual block at the first block's point. A point where
both blocks agree is bilevel feasible. The runs:

| run | row | start | budget |
|---|---|---|---|
| root (`padm_run_root`) | `PADM` | the root LP point, or the greedy seed with its objective cut | ledger; at most `kRootPadmMaxIteration` = 200 ADM iterations |
| lifted | `PADM (lift)` | the leader-lifted point, from the root run's recorded warm state | ledger |
| alternate | `PADM (alt)` | the alternate root point, from the root run's recorded warm state | ledger |
| lanes (`-j >= 2`) | `PADM (dual seed)`, `PADM (penalty)` | the root LP point, cold, own instance | lane ledger, admitted at launch |
| node (`padm_run_node`) | `PADM (nodes)` | the node LP point, objective cut at the incumbent | ledger per cadence fire; 20 ADM iterations |

The root, lifted, alternate and node runs share one persistent PADM
instance; node PADM inherits it as PADM (alt) leaves it, and builds it at its
first run when no root run did (a build that fails is not retried,
`padm_lazy_failed_`). Every block solve is clamped at the run's budget
(factor 1); the clamp, the scan-charged work measure and the wall stops are
[determinism.md](determinism.md)'s ("PADM work measure", "Root-PADM work
budget", "Node-PADM work budget"). The objective cut of a node run sits at
the incumbent minus 1e-4 relative, so every point it finds improves. With a
second run in the pass, PADM (alt)'s improvement rounds cut below the best
point of the pass (`PadmHeuristic::set_external_incumbent`).

#### Root PADM opens LOW; scale-aware is the fallback

The root run opens at penalty 1; the scale-aware penalty,
`64 * max(1, ||cu, du||_inf) / max(1, ||dl||_inf)`
(`PadmDriver::padm_penalty_auto`), is the fallback. The scale-aware penalty
buys fast feasibility by crushing the complementarity products at once, and
freezes the basin the warm seed sits in; opening low reaches better basins on
interdiction-type models (rndgraph root gaps from hundreds of percent to
under 15 %) and is neutral or better on mixed-integer models. Its failure
mode is a cheap, detectable stall. Node runs, whose seeds are near
complementary, open at the scale-aware value.

**Low-open stall rescue.** When the low-open run stalls without a point
(`MAX_PENALTY_PARAM_REACHED`; xuLarge1000-2 and -10 after about 8
iterations), PADM rebuilds the instance and runs once more from the
scale-aware penalty: re-solving on the failed instance reproduces the stall
or runs into numerical trouble. A run that ran out of budget is not rescued:
a model that completes no ADM iteration inside the cap completes none at
another penalty either, and the rescue would spend a second budget
([measured_negatives.md](measured_negatives.md), "Root heuristics: variants
not kept"). Under work budgets, and on a lane, the rescue gets what the
first attempt left of the run's budget; in wall mode the serial rescue gets
the full original cap, clamped to the effort left, since a rebuild and a
first cold MIP solve exceed typical leftovers. Either way it runs only when
that is at least one effort second (`padm_run_core`).

#### PADM root stopping rule (measured)

Root PADM runs the objective-cut improvement rounds: after a bilevel
feasible point it adds a cut below it and continues. Points at the first
feasible iterate are barely feasible and rarely prune; stopping at the
partial minimum lands within a few percent of the optimum; the improvement
rounds re-solve off warm bases and get within a fraction of a percent at the
same wall cost. A run starts no improvement round once its point or the
external incumbent closes the gap against the call's dual bound (the
closed-gap stop above): any point the round could find is within the gap
the solver accepts, and with the default gaps the round's cut even lies
below that bound, so the round could only end infeasible.

A progress probe aborts a root run that has closed no ADM alternation after
min(0.4 x the run's budget, 10 effort seconds) (`padm_root_options`,
`HeuristicOptions::padm_probe`, `BEERS_PADM_PROBE`; `0` disarms it). Whether
a model can close an alternation is a property of the model, hence the
absolute ceiling. The fraction is sized on PADM's scan-charged block
measure: of 0.25, 0.33, 0.4 and 0.5, 0.4 is the smallest that lets
nursesched-sprint02_0_100's first alternation finish on every seed, and on
the instances whose probe fires it changes no incumbent.

#### PADM penalty stall

When the first-block iterate ignores `kStalledPenaltyStop` (3) consecutive
penalty updates, the run stops at the stall (`PadmHeuristic::stalled_out`,
reported as `MAX_PENALTY_PARAM_REACHED`, so the low-open rescue still
fires), with or without a point of its own. Root, alternate, lane and node
runs use the same rule.

Why the alternation stalls: the first block minimises F + mu x (gap) with
the second block's duals fixed. When the duals do not change between
updates, its cost vector is c(mu) = c_F - mu g for a fixed g, and once
mu g dominates a larger mu only rescales a direction whose minimiser
already stands. On neos-1337307_0_100 the leader objective is the
follower's: for every mu > 1 the first block's costs are exactly (1 - mu)
times one vector, the iterate is a partial minimum at every penalty, and no
penalty schedule moves it; the alternate-seed run starts feasible and finds
a point.

Why the stall stops instead of jumping to the maximum penalty
(`kMaxPenaltyParameter` 1e6): at 1e6 the first block's costs reach about
1e10 against the simplex's absolute dual feasibility tolerance 1e-7, the
reduced costs carry rounding noise above the tolerance, and the unscaled
cleanup chases it (a sign disagreement between updated and recomputed duals
forces a reinversion every few pivots) until the clamp stops the solve. A
jump is followed by a new point in none of the root runs measured. Scaling
the penalised costs and a dual re-solve after the jump are recorded in
[measured_negatives.md](measured_negatives.md), "PADM penalty stall: cost
scaling, a dual re-solve, an unconditional stop".

#### PADM (alt) warm start

PADM (alt) runs on the persistent instance after the root run; of the root
run's tail only the blocks' bases would reach it (each run is a fresh
`PadmSolver`, and the cut rhs moves only when a point is found). So the root
run records both bases after its first ADM iteration
(`Parameters::record_warm_state`, `PadmReformulation::save_warm_state`), and
PADM (alt) and the lifted run reinstall that record before they start (rows
added since the record, the objective cut, enter basic); the lifted run
leaves the record in place for PADM (alt). The recorded start reads nothing
past the root run's first iteration, so a stall stop in the root run does
not move PADM (alt). On the few instances where PADM (alt) lands on one of
several partial minima depending on the basis, no start dominates; the
other starts measured are in [measured_negatives.md](measured_negatives.md),
"PADM (alt) start states not kept". `BEERS_PADM_DEBUG` prints
`[padm-alt-warm] installed=0|1`.

#### Partial minimum without the confirming alternation

PADM declares a partial minimum, and updates the penalty (or, on a bilevel
feasible point, starts an improvement round or ends), when two alternations
at one penalty end at the same point (`eval_partial_minimum`, distance at
most `kPartialMinimumTol` = 1e-6 in both blocks). The first block's costs
are the leader objective minus the penalty times the second block's duals,
and nothing else edits a block or the penalty inside a run except where the
loop acts on an iterate. Once the costs the first block would get from the
second block's point are exactly the costs it was just solved with, its
next model is its last one, and the confirming alternation would return
what is known.

After a pass in which both blocks were solved and the loop did not act, the
loop checks that equality (`PadmReformulation::first_costs_repeat`: the
next costs built as `update_1st` builds them, compared exactly). If it
holds, the loop runs the checks it runs before an alternation
(`terminator_`: iteration limit, stop, tick and wall limits), counts the
confirming alternation as made without solving it, and acts on the partial
minimum at once (`confirmations_skipped`). Costs rather than the second
block's point: a change in duals that do not enter the first block's costs
leaves its model unchanged. With a MIP first block a real confirming solve
could return another of several optima from another MIP start; the rule
takes the last one. The rule is symmetric in effect: when the first block's
point does not change, the second block re-solves on its last model, returns
its last point, and the same check fires. One code path serves LP and MIP
blocks, every run, both relaxations and both modes. A counted confirmation
solves nothing and charges no work. `BEERS_PADM_DEBUG` prints the count at
the end of the `[padm-root-dbg]` and `[padm-node-dbg]` lines.

#### PADM 1st-block integrality: always on

The first block keeps the integrality of the certified integer primal
columns (`PadmDriver::apply_padm_integrality`), the integer leader under
`mip-lp` and the binarized linking columns of the exact strong-duality rows
included. Implied binarity of the leader's budget polytope does not survive
into the first block's polytope (the HPR couples x to the follower rows, and
the objective cut cuts it further), so explicit integrality is the only way
to deliver integer linking values, at the price of a MIP per first-block
solve. The MIP start stays feasible across the alternation: the only edits
between solves are to the objective (`update_1st`) and to the cut's rhs,
which moves only below a point the previous iterate already satisfies, so
every re-solve opens with an incumbent.

#### PADM with MIP blocks

A MIP first block spends whatever margin it is given, where an LP block
stops long before. Three rules bound it; none adds a constant or an option,
and LP blocks are unaffected by them.

- **The work clamp binds inside the block.** The clamp is read in the MIP
  interrupt callback at the MIP solver's limit checks, which a block's root
  LP can run through. So the clamp is also the block MIP's LP iteration
  limit, the clamp over the charge per LP iteration (`mip_iteration_limit`,
  `beers/util/det_effort.hpp`); the MIP caps each simplex solve at the
  iterations left (`Highs::setMipLpIterationLimit`) and at the limit stops
  instead of running the interior-point recovery of an unbudgeted MIP. The
  limit is exact at the block's root; after node 0 the count of iterations
  left trails tree, separation and dive iterations, and there the interrupt
  callback is the stop.
- **No node safety margin.** Node PADM clamps a block solve at factor 1 with
  or without an incumbent; a margin above 1 is reached by a MIP block in
  every run.
- **The no-point allowance buys the first point.** A root run without a
  point draws N; once it holds a point of its own it continues on what P has
  left (`point_tick_limit`, `point_time_limit`; ["The heuristic
  ledger"](#the-heuristic-ledger)). With MIP blocks, improvement rounds
  after the first point rarely improve it.

A block solve is charged `mip_solve_work` (the larger of the MIP's joint-LP
work and max(42 000, 1.26 x block nonzeros) ticks per LP iteration). The
charge is a fit: on ten instances of 2 000 to 1.45 million block nonzeros
the wall per LP iteration is flat up to about 55 000 nonzeros and grows
above, and the fit lies within 0.4x to 2.6x of the wall on all ten, while
the joint LP's own work reads only 0.03 to 0.34 of it
([determinism.md](determinism.md), "Calibration"). A block solve does only
what the callback can stop and the charge counts: it runs without sub-MIPs
(RINS, RENS, the root reduced-cost heuristic) and feasibility jump, whose
limit checks do not call back (`padm_block.cpp`), and its presolve runs
without probing and solution enumeration. A rule that skips a first-block
solve by a size estimate would leave PADM without its MIP block where it
finds the only point ([measured_negatives.md](measured_negatives.md), "Root
heuristics: variants not kept"). Other budget forms for MIP blocks
are in [measured_negatives.md](measured_negatives.md), "PADM budgets for MIP
blocks" and "Cheaper and fewer PADM MIP block solves".

#### PADM's 2nd block adopts the KKT model's dual column bounds

The second block is the follower's dual block (`dual_lower_level_native`),
built free-ranged, while the KKT model carries committed dual-column facts:
LL presolve's dual-side zero pins (`apply_dual_side`), C1.d's dominated
bounds on both sides (`apply_dominated`), and finite upper bounds
(`derive_and_apply_lambda_bounds`, the oracle bound of
`enable_sd_exact_mode`). Each keeps one dual representative and drops the
others; a free block converges to whichever its own LP lands on, and the
candidate then fails the gate on a dual bound, where the repair LP cannot
always rebuild it. `PadmDriver::apply_padm_dual_bounds` copies the bounds
wholesale at build time, as an intersection, so it never loosens a bound
(in particular it never clamps an `=`-row `lambda` the model leaves free).
Every source runs in `build_model()` or the setup phases, before any PADM
instance is built. A replay of the presolve appliers instead would cover
only the zero pins and re-decide C1.d against the other model's bounds.
`BEERS_PADM_DEBUG` prints `[padm-dbg] adopted N of M KKT dual column
bound(s) in the 2nd block`.

Soundness scope: the capacity / SD-exact bound `M_v` is optimality-valid,
not globally valid: it keeps an optimum, not every KKT point. The copy is
acceptable only because PADM's output is a candidate that the acceptance
re-certifies; it must not be reused where the duals have to be valid at
every KKT point. Restricting the dual block can cost PADM a point; it does
not change the alternation's path, only which dual representative it
reaches.

#### PADM improvement rounds do not localize

An improvement round, and a node run, do not restrict the first block
around the incumbent: a box around the leader and the incumbent's
complementarity pattern fixed into both blocks are a no-op or a loss
([measured_negatives.md](measured_negatives.md), "Root heuristics: variants
not kept"). In a KKT reformulation the pattern is the decision, so fixing
it leaves only degenerate slack to search. Without localization nothing a
node run does leaves the shared persistent instance restricted
(`PadmDriver::padm_run_node`).

**eps-optimality certificate.** When an improvement round's cut makes the
first block infeasible, the cut's rhs is a valid lower bound and the
incumbent is eps-optimal (`kObjectiveCutRelEps` 1e-2). Three preconditions,
each checked: the infeasibility comes from the first solve
(`infeasible_from_1st_`; the second block's infeasibility says nothing about
the HPR); the first model is a relaxation of the bilevel feasible set (it
has no dual columns, so the KKT model's strong-duality block cannot appear
in it, and its only restriction, `apply_padm_integrality`, removes no
bilevel feasible point); and a cut is in force (`improvement_rounds_ > 0`).
Any later restriction of the first block that only helps the heuristic (a
node bound fixing, a heuristic-only cut) would invalidate the bound. The
bound is reported in the PADM log line only. It fires rarely: the incumbent
must already be within 1 % of the HPR optimum, which is looser than the
tree's root bound.

#### Node PADM

Node PADM re-runs PADM from the node LP point the MIP publishes at the node
cadence (["Node cadence"](#node-cadence)), at most 20 ADM iterations per run
(`padm_run_node`), on the persistent instance, with the objective cut at
the incumbent. Each fire is admitted by the ledger
(`node_heur_scaffold`); after two consecutive runs without an improvement
the skip cadence doubles, up to 64, and an improvement resets it
(`NodeCadence`). The dry-streak latch switches node PADM off for the solve
(["Node cadence"](#node-cadence)). `BEERS_PADM_DEBUG` prints one
`[padm-node-dbg]` line per run.

#### PADM twin lanes

At `-j >= 2` the root pass runs cold PADM lanes beside its serial chain
(`bilevel_padm_lanes`; `RootHeuristicPass::start_padm_lanes`,
`PadmDriver::padm_run_lane`): `padm-dual-first` ("PADM (dual seed)") at
`-j >= 2` and `padm-scale-aware` ("PADM (penalty)") as well at `-j >= 3`.
Both start from the published root LP point, never the alternate point,
without the greedy warm start or its cut. `padm-dual-first` seeds the root
duals (the alternation opens on the primal block) at the low opening
penalty, with the stall rescue; `padm-scale-aware` seeds the root primal at
the scale-aware penalty. The lanes exist because the greedy seed is neutral
for PADM's basin while the dual-first and scale-aware starts reach root
optima the seeded run misses.

- **Launch.** At pass entry, after the at-bound check and before the
  completion, each on its own `std::async` thread, with no lanes when the
  KKT model has more than 5e6 nonzeros (each lane holds a copy of the
  instance data and two models). Each lane builds its own instance with
  `threads = 1` from build inputs snapshotted on the MIP thread and
  destroys it when the run returns. Nothing is cached across passes:
  `PadmReformulation` cannot remove an objective cut, and a reused instance
  would carry warm bases. `padm_run_lane` touches no manager state (the MIP
  thread records the charge, the row and the candidate at the join), writes
  nothing to `std::cout`, and turns every exception into an empty
  candidate.
- **Budget.** Admitted at launch and charged at the join, on the lane ledger
  (["The heuristic ledger"](#the-heuristic-ledger)): the chain and what
  follows the join keep their budget. The `-V` line of each lane prints what
  both ledgers have left after its charge (`ledger_left`,
  `lane_ledger_left`, each P/N) and its `effort_limit`. A lane cut short is
  charged what it used up to the cut. Every LP block solve is clamped to the
  run's remaining budget, a MIP first block through its LP iteration limit,
  and the stall rescue gets what the first attempt left of the one budget.
  The wall stops (`kLaneWallFactor` = 2 in wall mode) are
  [determinism.md](determinism.md)'s; a lane cut by a wall stop keeps its
  table row without objective and its candidate is dropped. A lane that ends
  on a sub-solve's other limit (iteration limit, cutoff, out of memory,
  `PadmHeuristic::stop_limit`) keeps the point of its last completed
  iteration.
- **Effort limit.** When the chain has finished, after the alternate-seed
  pass and the `kLast` slot, its effort in this pass is known: what the
  built-in engines charged to the built-in ledger since the lanes started, P
  and N together (user heuristics have a ledger of their own and do not
  count). From then on a lane goes on only while its own effort, the stall
  rescue included, is below `kLaneEffortFactor` = 1.1 times that
  (`RootHeuristicPass::limit_lanes_to_chain`); its grant on the lane ledger
  stays in force, whichever comes first. So the root waits for work in
  proportion to the chain's, not for the rest of a lane's budget. In wall
  mode both efforts are wall seconds. The factor is the same for every block
  type, relaxation and thread count: on the root passes of the 434 benchmark
  set every lane point that beats the chain's under `lp-lp` (39 cells), and
  35 of 39 under `mip-lp`, is found within 1.1 times the chain's effort; 1.5
  doubles the wait under `mip-lp` and keeps no further point.
  The limit lowers the run's tick budget (`PadmHeuristic::tick_budget`), so
  the checks between block solves and the clamp of every later solve obey it.
  A MIP first block that is already running asks for it at the MIP solver's
  limit checks. An LP block solve that is already running keeps the clamp it
  started with and runs to its end, and a presolve is not interrupted
  (["Known limits"](#known-limits)). No stall rescue starts past the limit. A
  lane cut at the limit offers its best point up to its last completed
  iteration; the iteration the limit interrupts is never evaluated.
- **At-bound stop.** Once the chain attains the root bound, a stop flag
  (`PadmReformulation::set_stop_flag`) interrupts each lane's running block
  LP within its next simplex iterations and a MIP first block at the MIP solver's
  next limit check; a lane still building its instance ends without a run.
  Every lane's row is then kept and its candidate dropped: at the bound it
  could sort first and take the injection.
- **Join.** The pass waits for the lanes to end; the lane
  candidates are appended after the chain's in the fixed order dual-first,
  scale-aware, whatever the finish order; `inject_best`'s stable sort gives
  a tie to the chain, then to the first lane. The seeded dual vertex search
  runs first from the chain's own best candidate, exactly as without lanes,
  and once more from the best lane point when that is strictly better (row
  `DVS (lane)`): a better objective is not a better walk seed.
- **Guarantee.** The lanes never write chain state; the chain's outcome can
  still move in wall mode (the completion's wall charge under contention,
  the pass's wall stop) and after the pass, through DVS (lane) and
  complementarity RINS.
- **Test hook.** `BEERS_TEST_PADM_LANES_SEQUENTIAL=1` runs the same two lanes
  with the same budgets, on the lane ledger, one after the other after the
  alternate pass, at any `-j`.

<a id="pair-aware-feasibility-jump-and-a-padm-portfolio-measured-out"></a>
The lanes are the solver's only parallel root heuristic: a pair-aware
feasibility jump, a parallel PADM portfolio and completion side lanes are
measured negatives ([measured_negatives.md](measured_negatives.md), "Root
heuristics: variants not kept").

### Dual vertex search

The dual vertex search (`DualVertexSearch`, `beers/core/dual_vertex_search.h`,
driven by `DvsDriver`; letter `W`) walks the follower's dual polyhedron D,
which does not depend on the leader. Each vertex support S of D gives a
pinned KKT LP V(S) whose optimum is bilevel feasible, so the optimum is the
minimum of V over the vertices, and a simplex pivot on D is a coordinated
two-pair move that single pair flips cannot make. PADM's points are 1-opt
over their own pattern (most single flips make the pinned LP infeasible), so
this is the move that leaves them.

**Walk.** Start at the min-gap vertex of D at a point; the neighbours are
pivots of the nonbasic duals ranked by the entering side's primal residual,
each evaluated as a warm pinned LP; take the first improving neighbour in
that order (the best of the scan when none improves), with a tabu set of
visited bases (300 moves without a new best), a dry window, a
degenerate-plateau exit, and a stop at the call's bound within the solver's
gap (`stop_gap` = `mip_rel_gap`, `stop_abs_gap` = `mip_abs_gap`). From the
root LP point the min-gap vertex is the follower's dual optimum at the root
leader; when its pinned LP is infeasible an elastic-gap feasibility phase
walks D to a feasible pattern first. Under `mip-lp` every integer column is
fixed at the start point's rounded value (`DualVertexSearch::fix_integers`;
the `-V` line ends in `int_fixed=<n>`).

**Runs.**

| run | control | when | cap |
|---|---|---|---|
| seeded (`DVS (seeded)`) | `bilevel_dvs_seeded` | last engine of the root pass, from the chain's best candidate; skipped above 10 000 presolved nonzeros (`HeuristicOptions::DvsWalk::max_nnz`), where it makes no pivot | 1 |
| lane (`DVS (lane)`) | `bilevel_dvs_seeded` | after the seeded walk, from the best lane point when strictly better | 1 |
| root LP (`DVS (root LP)`), lifted (`DVS (lifted LP)`) | `bilevel_dvs_root_lp` | in the pass where the completion is off, before PADM; skipped after a root LP of more than 4 caps of effort | 1 |
| no point (`DVS (no point)`, `DVS (lift, no pt)`) | `bilevel_dvs_no_point` | once per solve: early in the pass when the root-LP lane left no point because its cold start failed or the root LP was too expensive, else at the end of the root when no point exists; with start presolve and a dual-start interior-point solve | 30 |

The walk parameters are `HeuristicOptions::DvsWalk`: the dry window `dry` =
0.3 of the root-LP and no-point walks, relative on the root-LP lane (min(0.3,
max(0.03, time of the last new best))), and 0.03 on the seeded walk, checked
per candidate LP; `dry_min` = 0.03 is both the seeded window and the root-LP
lane's floor (the measurement against a floor of 0.1:
[measured_negatives.md](measured_negatives.md), "Root heuristics: variants
not kept"). Every LP of a walk is clamped by a simplex interrupt
callback; the walk's effort is its work model (simplex ticks at weight
`kTick` 0.23 plus charges per solve, per iteration row, per FTRAN, per
presolve and per interior-point iteration, scaled by the model size;
[determinism.md](determinism.md), "DVS tick weight"). In wall mode a
last-resort wall clamp sits behind each call (`kHeurWallFactor`;
[determinism.md](determinism.md), "Known remaining wall stops"; the factor:
[measured_negatives.md](measured_negatives.md), "Root heuristics: variants
not kept"). The walk variants not kept are in the same entry. A clamped
candidate LP
ends the walk as `move-infeasible` or `gap-lp-fail`, not `time`. With
`-V` or `BEERS_ROOT_PRIMAL_LOG=1` each call prints a `[dvs-*]` cost line.

### Leader-lifted second seed

**Twins.** A leader primal column x and a follower primal column y are
twins when their KKT columns are identical (the same rows, bitwise the same
coefficients, at least one row), they have the same leader cost and
integrality type, and the follower cost of y is 0; the roles come from the
instance layout, never from names. `HeuristicFacts::leader_lift` finds the
twin classes once per solve by an order-independent hash of the cost-free
follower columns, with an exact comparison of each matching pair; nothing
more happens on a model without them.

**The lifted point.** Each follower twin's value moves onto the leader twins
of its class, as far as the effective boxes allow (y down to its effective
lower bound, x up to its effective upper bound); moves within the
feasibility tolerance are skipped, and without a move there is no lifted
point. Every KKT row and the objective read x and y only through
a (x + y), so the lifted point satisfies every KKT row and the effective box
with the root point's objective. It is not the root LP: the root LP's own
bounds and its added rows can cut it off. It is only a seed; every
candidate built from it goes through the acceptance.

**Why toward the leader.** At a fixed leader the follower re-optimises its
own columns, so a value a follower twin carries in the root point is not
the leader's to keep; held by the leader twin it is a leader decision the
follower responds to. Which twin carries the value is decided by the root
LP's presolve, whose weak domination removes one of the two.

**A second seed, not a replacement.** The runs from the root LP point come
first; only when they miss the root bound do they run again from the lifted
point:

- the completion: a second completion before the polish; the better of the
  two gets the one polish, the other is kept as it is
  (`RootHeuristicPass::run_greedy`);
- the root-LP dual vertex search, right after the lane from the root point;
  a lifted lane that finds a point skips the no-point walk, which repeats
  from the lifted point only if it ran and left no point. The lifted lane's
  walk-out record replaces the root lane's only when it found a strictly
  better point;
- PADM: a second root run right after the first, when that run missed the
  root bound and was seeded at the root point (with a completion in hand
  both runs are seeded at the completion, and the second would repeat the
  first), from the root run's recorded warm state
  (`RootHeuristicPass::run_padm_lifted`). It draws the ledger like every
  root PADM run. Under the literature preset PADM is the only root
  heuristic, so this is the lift's only run there.

Complementarity RINS, the alternate-seed pass and the seeded walk keep their
seeds. The table shows `Completion (lift)`, `DVS (lifted LP)`,
`DVS (lift, no pt)` and `PADM (lift)`; with `-V` or `BEERS_ROOT_PRIMAL_LOG=1`
a `[leader-lift]` line reports the twin classes and the moves. On a model
without twins the lift is a no-op by construction.

### Root primal stack: complementarity RINS and the root overlay

The MIP layer runs two bilevel root heuristics of its own
(`beers/bnb/RootPrimal.cpp`, configured in `beers/bnb/root_primal.hpp`).

**Complementarity RINS** (`HighsPrimalHeuristics::complementarityLns`,
`BranchAndBoundData::runComplementarityLnsLadder`; `bilevel_clns`; row
`CLNS`, letter `N`). It pins every pair that the incumbent and the root LP
point decide the same way on exactly one side (a doubly-zero pair is
degenerate and not pinned), searches the rest with `NodeSearch` in heuristic
mode (pair branching, propagation, the lambda overlay), and retries a
neighbourhood searched out with the least confident pins dropped: the
ladder `clns_ladder` {0, 0.1, 0.25, 0.5} of unpin fractions, at most
`clns_nodes` = 2000 nodes per rung, a rung ending after 100 nodes without an
improving publish. One ledger admission covers the ladder (cap 1,
`LedgerLimits::clns_cap`; `RootPrimalConfig::clns_time` without a ledger).
It runs at every root, before the stock root heuristics, when an incumbent
exists. The LP point is the root LP optimum before any cut (`firstlpsol`):
the complementarity intersection cuts cut off that vertex, and a re-solved
point agrees with the incumbent on fewer pairs, so the neighbourhood would
grow and end at the dry-node stop instead of being searched out; the search
LP keeps the cuts. Its publishes trigger neither the nested probe pass nor
the node-cadence query. Under work budgets it is bounded by search-LP and
repair-LP ticks plus a charge per node and per point taken to the original
space (postsolve and feasibility check), with the search LP and its
lambda-cleanup LPs tick-clamped. A point that the acceptance refuses before
that, because it violates a pair or does not improve, is not charged: under
`mip-lp` every node LP whose fractional columns can be rounded offers its
rounded point, and the pair check refuses it in microseconds while pairs are
open. The optimum of a root miss differs
from the root incumbent in few pairs, so the budget, not the mechanism,
limits it on large models. The variants not kept are in
[measured_negatives.md](measured_negatives.md), "Root heuristics: variants
not kept".

**Root lambda overlay** (`BranchAndBoundData::rootLambdaOverlayAtHook`;
`bilevel_root_dual_overlay`; letter `D`). The tree's gap-zero overlay
(`LambdaCleanup::run`) applied to the root LP point before the root pass,
when that point is integral on the integer columns: it cleans the duals and
offers the result through `addIncumbent`; the cleaned point keeps the root
LP objective, so where the root bound is the optimum it closes the root. At
the first root LP it runs only after a root LP of at
least 4 effort seconds (below that the root pass finds such points cheaply);
at the end of the root it runs whenever no incumbent exists, ahead of the
no-point walk. Its cleanup LP is clamped at 0.02 x the root LP's ticks
(floor 2e6) and its repair at five times that; it charges no ledger account
(its row shows `(LP work, not booked)`). An incumbent at the root bound
skips the root pass.

#### Persistent certification repair LP

A publish that fails `solutionFeasible` on the raw point (heuristic points
meet rows only to the feasibility tolerance) gets a repair LP: the original
model as a pure LP, one side of every pair pinned, integers fixed at their
rounded values (`transformNewIntegerFeasibleSolution`). In a pair model, so
does a point that passes but improves the incumbent by at most 1e-5 (relative
to an objective above 1) and fails the check at a thousandth of the tolerance
(`toleranceSizedGain`): the cutoff lies only `mip_feasibility_tolerance` below
the incumbent, so a point can pass it by using the tolerances of its rows and
pairs. It becomes the incumbent only if the repaired point is still better.
Without a repaired point it is dropped, and a tree leaf that offered it is
re-solved once at a tight tolerance. A tree worker at `-j >= 2` cannot run the
repair. It measures the gain against the best incumbent any worker took
(`async_limits_`, [parallel_tree_search.md](parallel_tree_search.md)): a point
with a tolerance-sized gain does not move the cutoff, and its leaf is
re-solved the same way. That solve proves that the node holds nothing better
or offers a point again, so the leaf's first point is not buffered. Every
other point of such a gain (a heuristic's, the re-solved leaf's, or one that
gains only through the candidate one-opt's move) is buffered for the
acceptance at the sync, which runs the repair. Each
`BranchAndBoundData` keeps one such LP (`repair_.lp_`, `beers/bnb/RepairLp.h`),
built on the first repair; each later repair sets all column and row bounds
and re-solves warm from the held basis. It is safe to keep: the original
model is set once in `init()`, restarts re-presolve the working model only,
and a sub-MIP has its own `BranchAndBoundData`. It stays resident for the
solve (a copy of the original model plus its simplex data). Options are the
fresh LP's (simplex, primal feasibility tolerance =
`mip_feasibility_tolerance`, capped at 1e-7 with row pairs, presolve on);
the time limit is set per solve on the run clock.

Cold solves presolve on a freshly built LP: the first repair, and any repair
that finds the LP without a basis. HiGHS skips presolve whenever the LP holds
a basis, so warm solves never presolve; an unpresolved cold solve is faster
on some models but fails repairs a presolved one certifies. A warm solve is
clamped at `kRepairWarmTickFactor` = 2 times the last optimal cold solve's
ticks (floor `kRepairWarmTickFloor` = 1e6); a lost warm solve is redone cold
on a rebuilt LP, which becomes the next warm start, unless the caller's tick
cap (`repair_.tick_cap_`, the root overlay) has no room left. The caller's
cap and `repair_.ticks_` cover both solves. The warm path depends on ticks
and the publish sequence only, so it is deterministic; a warm solve can end
on another optimal vertex, so a repaired objective can differ in its last
bits and move the tree, not the optimum.

A cold solve that ends in an error (of the solve, its presolve or its
postsolve) is solved once more without presolve, under what is left of the
cap. A repaired point takes the LP's column values, with the pinned pair
sides snapped to their values, and its row values are recomputed from them in
compensated arithmetic (`calculateRowValuesQuad`), for every model.

### Candidate one-opt

The candidate one-opt (`bilevel_candidate_one_opt`, `setupCandidateOneOpt`,
`candidateOneOpt`, `beers/bnb/RootPrimal.cpp`) moves a candidate point
before it is offered. On the generalized-interdiction family each leader
row has its own binary that relaxes it (coefficient -1e5, cost 1e5), so the
objective counts relaxed rows in units of 1e5; a leaf that holds a relaxing
binary at 1 its row does not need arrives a whole unit too high.

- **The step.** Before any candidate point is offered (both incumbent
  funnels, every source), each integer column with an objective cost that no
  complementarity pair holds and that is in no row of a row pair moves by
  whole units towards its cheaper bound as far as its rows and bounds
  allow, up to a rounding slack of 1e-9 (a move onto the feasibility
  tolerance fails the original-space check); a column within the
  feasibility tolerance of an integer counts as that integer. The column
  list comes from the presolved
  model at every setup; a sub-MIP has an empty list, and its points are
  moved where the main solve receives them. Every `-r lp-lp` model, and
  every run with the option off or under the literature preset, gets an
  empty list.
- **Soundness.** The moved point keeps the follower's problem and every pair
  as they are, so it stays feasible for the single-level model when its rows
  hold; it is offered through `addIncumbent`, which re-checks it. When the
  acceptance rejects it, the point as given is offered after it (`-V` logs
  `[one-opt] ... rejected by the acceptance`); at `-j >= 2` a worker lowers
  its limits by the moved point and buffers the point as given, from which the
  acceptance at the sync rebuilds the moved one. `-V` logs a moved point
  that is taken as `[one-opt] objective a -> b at node n`.
- **Known cost.** A move at node 0 can hold an incumbent from which the
  incumbent restart trigger has no improvement to fire on
  ([restart_policy.md](restart_policy.md);
  general20-30-10-20-20-7); a restart for the root point does not bring the
  early dive back ([measured_negatives.md](measured_negatives.md), "An
  incumbent restart for a point the candidate one-opt improves at the root").

## Candidates, certification and the incumbent

A bilevel engine returns a candidate (`HeurCandidate`): a primal point with
duals, or a full KKT vector. The path from candidate to incumbent is the same
for every engine, call point and relaxation.

### Effective KKT bounds for every heuristic LP

The heuristics build their LPs in the original KKT space, which knows
nothing presolve proved. At the first hook call of a solve the MIP core maps
the presolved column boxes back to every original column through the affine
postsolve map (`BranchAndBoundData::computeEffectiveOrigBounds`) and
publishes them (`HighsCallbackOutput::effective_col_lower/upper`) while
complementarity pairs are alive; `KktHeuristics::adopt_effective_bounds`
intersects them with the KKT model's bounds once. PADM (both blocks), the
dual vertex search, the completion (leader box, follower LP, HPR seed model)
and the polish build from that effective box; `ctx.follower_response` of
the user heuristics does not (["Candidates"](#candidates)).

- Only forced recoveries become pins: a removed fixed column and the
  equality substitutions. A chosen fixing (fixed at a bound or at zero by
  cost sign, such as a retired pair's `mu`) is not a bound of the original
  feasible set and keeps the original bound; so does an expression composed
  from a chosen column (`AffinePrimalMap::Expr::chosen`), a column with an
  optimality-based fixing on the postsolve stack (`markOptimalityFix`), and a
  forcing row's fixings. Treating chosen fixings as pins produces false dual
  pins that accepted points violate.
- Bounds propagated from an optimality-based fixing, parallel-column
  dominance fixings of non-members and implied-integer rounding are still
  published. They can cost a heuristic a point, never a wrong answer: every
  candidate is re-certified.
- The effective box intersects with the model's bounds, which may carry the
  optimality-valid `M_v` (["PADM's 2nd block adopts the KKT model's dual
  column bounds"](#padms-2nd-block-adopts-the-kkt-models-dual-column-bounds)).

### Injection acceptance: the verdict, not the receipt

`CandidateInjector::inject_best` (`beers/core/candidate_injector.cpp`) sorts
a round's candidates by objective (a stable sort, so ties keep their order)
and offers them best first. A fractional point on the model's integer
columns is skipped before it is offered (the integrality pre-gate,
`candidate_integral`). Each offer asks the MIP solver for its verdict
through `HighsCallbackInput::trySolution`: the solver installs a
certification hook for the duration of a user-solution query, so the
callback puts the candidate to the real gate (`solutionFeasible`, then
`repairAtFixedPrimal` when only the dual block is wrong) while it can still
act on the answer. The first accepted candidate is armed and the round
ends; a rejected one is disarmed, costs nothing more, and the next one gets
its turn. `RootHeuristicPass::heur_proves_optimal` reads the same verdict, so
the root pass stops at the root bound only on an accepted point.

`setSolution` only records a point; reading its `kOk` as acceptance would
spend the round's one injection on a point the gate later discards and stop
the root pass on a point that is thrown away. The verdict covers
certification (feasibility and dual re-derivation); the incumbent gate
still runs afterwards and may decline a certified point that does not
improve, which no later candidate could change. Nothing predicts the
verdict by checking bounds and rows up front: that would discard exactly
the candidates `repairAtFixedPrimal` rescues (a heuristic that solves the
follower on its own returns whichever dual basis its LP landed on).

A rejection is final for the round (`CandidateInjector::try_candidate`); an
acceptance is re-offered when the winner must be re-armed, which is cheap
while the MIP side's one-entry verdict cache holds the point.

**At the incumbent store.** `BranchAndBoundData::addIncumbent` refuses a
point whose objective or values are not finite (`lpValuesFinite`) before any
other check, then a point that violates complementarity (column and row
pairs); the candidate one-opt's moved point is offered first (["Candidate
one-opt"](#candidate-one-opt)). A certified point is checked and stored as
the original point itself, not through its image in the presolved model:
presolve keeps some optimal solution, not every feasible point, so the image
can be infeasible (a point on a dominated column that presolve fixed). A
point whose transformed objective is not finite reaches neither the solution
callback nor the store, and an incumbent's objective is finite and below the
upper bound. A user submission with a NaN, an infinite entry or a value at or
beyond the model's `infinite_bound` is `kInvalid` before it reaches the MIP.

The tree table's `Src` column names the source of every incumbent: `G` the
completion, `O` the polish, `A` PADM, `W` the dual vertex search, `N`
complementarity RINS, `D` the lambda overlay, a user heuristic's own letter
(default `E`), and the stock HiGHS letters.

## `mip-lp` heuristics

Under `-r mip-lp` ([solver_options.md](solver_options.md)) the leader keeps its integer
columns, and the built-in and user heuristics run as under `lp-lp`: each
engine keeps the integer columns integral itself, and every candidate passes
the integrality pre-gate of `inject_best` and the MIP's acceptance. Where
each engine does it: the completion's seeds
([Completion](#completion)), the polish's fixings
([Rounding](#rounding-integer-columns-and-the-lpcc-framing)), the dual vertex
search's fixed start ([Dual vertex search](#dual-vertex-search)), PADM's MIP
first block ([PADM 1st-block
integrality](#padm-1st-block-integrality-always-on),
["PADM with MIP blocks"](#padm-with-mip-blocks)) and the user candidates
([Coexistence](#coexistence)). With the integer leader fixed at the
candidate's values the polish re-optimises only the follower's face and the
continuous leader columns, so under `mip-lp` it rarely improves a point; a
dual vertex search whose rounded start breaks a leader row mostly finds
nothing, and skipping it is a measured negative
([measured_negatives.md](measured_negatives.md), "Root heuristics: variants
not kept"). The stock heuristics add leaders of their own at the root
(["Stock heuristics"](#stock-heuristics)). Under `-V` the solve prints
`[heuristics] enabled under mip-lp: <n> integer leader columns`.

## User-defined heuristics

A caller can add its own primal heuristic to the bilevel solver without touching
`KktHeuristics` or the MIP search: derive from `BilevelHeuristic`
(`core/bilevel_heuristic.h`), register it with `Solver::add_heuristic` before
`solve()`, and the solver runs it at the call points its schedule names,
next to the built-in
portfolio. C++ library only. A complete program is
[`examples/bilevel_user_heuristic.cpp`](../examples/bilevel_user_heuristic.cpp);
the
interface's reference comments are in `core/bilevel_heuristic.h`, and the
files that run it
are listed in the [module map](../README.md).

```cpp
class MyHeuristic : public beers::BilevelHeuristic {
 public:
  std::string name() const override { return "my-heur"; }        // table row
  beers::HeuristicSchedule schedule() const override {
    beers::HeuristicSchedule s;
    s.call_points = beers::HeuristicCallPoint::kRoot
                    | beers::HeuristicCallPoint::kNode;
    s.root_slot = beers::RootSlot::kLast;                 // or kFirst
    s.time_cap = 2.0;  // budget s per call (effort s under
                       // BEERS_DETERMINISTIC); 0 = the account left
    s.source_letter = 'K';       // tree-table Src letter (default 'E')
    return s;
  }
  void run(const beers::BilevelHeuristicContext& ctx,
           beers::BilevelCandidateSink& sink) override {
    while (!ctx.should_stop()) { /* ... */ sink.submit_leader(x); }
  }
};
solver.add_heuristic(std::make_shared<MyHeuristic>());
solver.solve(options);
```

### Where it runs

| Call point | When | Default |
|---|---|---|
| `kRoot` | inside the root pass (`RootHeuristicPass::run`) on the first root LP point, once per solve. `RootSlot::kFirst` runs before every built-in engine of the chain (after the PADM lanes start at `-j >= 2`); `kLast` runs after the alternate-seed pass and its deadline check, before the lanes join and before the seeded dual vertex search. Several heuristics in one slot run in registration order. | on |
| `kRootDone` | inside the end-of-root second pass, which runs only when root separation moved the root point and no incumbent exists (same slots). If the first-LP call point never fired, the late first pass takes both bits. | off |
| `kRootSepaRound` | after a root separation round while no incumbent exists, sharing the round's one candidate vector and one `inject_best` with the completion (neither can overwrite or disarm the other's point); each call is admitted and charged by the user ledger, and none starts once the `-t` wall deadline has passed. | off |
| `kNode` | at published node LP points, after node PADM, on the heuristic's own node budget: `node_freq`, `node_min_depth`, an optional exponential `backoff` after two dry runs, and its own warm-up `node_start`. | off |

After a `kFirst` slot that ran, the pass takes its deadline check; the user
heuristics are not charged to the built-ins' ledger, so that check stops the
pass only on the wall deadline.

**Node cadence for user heuristics.** With node PADM on, K is
`bilevel_padm_node_frequency` and `node_freq` counts those publications:
the heuristic fires on every `node_freq`-th one. Otherwise the `kNode` user
heuristics own the cadence: K is the smallest `node_freq` among them, and
`node_freq` counts evaluated open nodes, each heuristic firing once at least
`node_freq` nodes have passed since its last fire (`node_freq` 3 and 6 fire
every 3rd and 6th node). The parallel tree's deferred points are
["Node cadence"](#node-cadence)'s.

**Node budget.** A user heuristic's node runs are admitted by the user
ledger and have their own backoff. They are not charged to or gated by the
built-ins' ledger, do not count toward the dry-streak latch
(`BEERS_NODE_HEUR_DRY_MAX`), and keep running after it has switched node
PADM off. Warm-up: `schedule().node_start` seconds of the solver's budget
clock (effort seconds under `BEERS_DETERMINISTIC`) before the first node fire
when it is positive; the default `-1` sets none. The built-in node path is
exactly as without registrations.

`run()` is always called serially on the MIP main thread (under the parallel
tree, node hooks fire at the serial sync on the points the workers
deferred). A heuristic may start threads but must join them before it
returns. `on_solve_start(ctx)` is called once per solve, at the first
heuristic call point, before any `run()`: the place to reset per-solve
state; its context reports `kRoot`, and its LP seeds may be empty.
`std::cout` carries the solver's log at every call point: log to
`std::cerr`.

The schedule's defaults are `kRoot`, slot `kLast`, `node_freq` 1,
`node_min_depth` 0 (nodes shallower than it neither fire nor count) and
`backoff` on (an accepted point resets it). Beyond what is named below, the
context gives `is_integer(kkt_col)` and `num_leader()`, `num_follower()`,
`num_primal()`. `ctx.follower_response(x)` returns a `FollowerResponse`:
`status` `kOk` (y is an optimal response), `kFailed` (no response: the
follower LP is infeasible, unbounded or timed out, or the response violates
the leader rows) or `kUnavailable` (bad input, no lower level), with
`leader` (x rounded and clamped), `y`, `duals` (the KKT dual block) and
`leader_objective`.

### Budget

The user heuristics share the user ledger (`HeuristicBudget::user_ledger`):
the built-in engines' rule (["The heuristic ledger"](#the-heuristic-ledger))
on accounts of their own, against the same W. A call starts only if its
account has 0.05 left; its cap is `schedule().time_cap` when set, else the
account left, always clamped to the `-t` wall deadline; it is charged what
it used when it returns. There is no default `time_cap` share of the limit.
A user heuristic is never charged to the built-ins' ledger, and the
built-ins' spend never suppresses it: a `kFirst` heuristic cannot starve the
built-ins, and a spent built-in account cannot silence a user heuristic. A
root user heuristic is also skipped when the round is already at the root
bound or the wall deadline has passed.

The cap is cooperative: the solver cannot preempt user code, so poll
`ctx.should_stop()`, which also checks the global hard wall deadline. Under
`BEERS_DETERMINISTIC`, `ctx.time_left()` returns remaining work seconds, not
wall seconds (an auxiliary LP's work includes its scans, presolve, postsolve
and model loads; [determinism.md](determinism.md), "Auxiliary-LP clock").
The solver's LP and certification services debit the allowance, with a
fixed admission charge for zero-pivot calls; computation outside them must
use deterministic iteration limits of its own. One-thread reproducibility
assumes the callback itself is deterministic and the global deadline does
not bind ([determinism.md](determinism.md), "Current contract").

The context and sink are not thread-safe: call services and submissions only
from the thread running `run()`. In wall mode, `follower_response` uses the
actual remaining allowance and fails immediately below 1 ms.

### Candidates

| Sink call | Input | Route |
|---|---|---|
| `submit_kkt(full)` | a full KKT vector (`ctx.num_kkt_cols()`) | certified as given. On a model with the exact strong-duality rows (`bilevel_sd_exact_row`) the vector includes their product columns, one per product of a follower dual and a leader column, appended to the model by the build: a full point must fill them (each is `(lambda_p - lo) * (1 - x_j)` or `(lambda_p - lo) * x_j` at the point, see the option's row in [solver_options.md](solver_options.md)); a point of another width is declined with a message. `submit_primal` and `submit_leader` fill them for the caller |
| `submit_primal(x, y)` | leader + follower values | the duals are completed by an LP over the dual block at the fixed primal point (every dual whose primal side is slack pinned to 0) -- independent of the certifier's pair-based dual repair -- and the completed vector is certified; a `y` that is not a follower optimum has no KKT completion and is **rejected** at once. The completion never starts at or past the `-t` deadline and its wall stop is clamped to it (in deterministic mode too, where its budget is otherwise ticks) |
| `submit_leader(x)` | leader values only | the follower's response at `x` (`ctx.follower_response`), assembled and certified |

Every format ends in the solver's own gate (`trySolution` ->
`certifyUserSolution`: bounds, rows, integrality and complementarity on the
full KKT vector, with dual re-derivation), after the integrality pre-gate. A
wrong size, a NaN or infinite entry, or a value at or beyond the model's
`infinite_bound` is `kInvalid` and never reaches the MIP;
`sink.last_reason()` says why. A candidate's objective is the KKT model's
linear objective plus its offset.

- **At the root** a submission is buffered (`kQueued`) and certified when
  the call returns, best objective first, until the first acceptance (that
  point stays armed; `inject_best` re-offers it first and certifies at most
  64 unexamined user points, `CandidateInjector::kUserMaxCertifications`),
  64 certifications per call, the certification's own allowance (one cap of
  wall measured from the end of `run()`, or the call's effort account under
  `BEERS_DETERMINISTIC`) or the `-t` deadline; the best point is always
  tried unless the deadline is gone. The certification is charged to the
  heuristic. Verdicts are memoised.
- **Only accepted user points count** in the round's decisions (`have_point`,
  which picks the ledger account; the at-bound stop; the pass-found flag
  that gates the no-point dual vertex search); a rejected one stays out of
  everything. User points never seed a built-in engine: the greedy seed bar
  (`seed_improves`), the polish and the dual vertex search's source skip
  them, so PADM is seeded exactly as without registrations. The table row
  shows the best accepted objective.
- **At a node** each submission is certified at once (`kAccepted` =
  certified and better than the incumbent, `kRejected` otherwise); the best
  accepted point stays armed for the MIP. A point that does not beat the
  incumbent and the armed point by 1e-9 relative is rejected before it is
  certified; the per-call count is the root's; the budget is the call's own
  time or, under `BEERS_DETERMINISTIC`, its effort account (no first-point
  exemption, no separate allowance); a rejection that re-arms the earlier
  point is charged a second certification floor.
- **The certification charge.** Under `BEERS_DETERMINISTIC` a certification
  is charged its repair LP's ticks plus a floor of 5000 + (nonzeros + columns
  + rows of the KKT model) ticks (`UserHeuristicHost::user_cert_floor`,
  `kUserCertFixedTicks` = 5000), so points that never reach a repair LP
  still use up the account.

`ctx.follower_response(x)` is the greedy completion's follower LP on a private
`BilevelGreedy` (built on the first request; its HPR fallback seed, which
would answer with a
*different* leader, is off). It rounds integer leader columns, clamps `x` to
its box, and
reports `kFailed` when the follower LP fails or its response violates the
leader's rows. Its
follower LP carries the follower's own rows and the model's bounds, never
the presolve-derived
*effective* bounds the built-in completion adopts: those are consequences of
the whole KKT
model, leader rows included, valid only where a bilevel-feasible point
exists, and at another
leader they can cut off the follower's optimum. A built-in candidate is
re-certified anyway; a
response is handed straight to your code, so it must be the optimum itself.

### The context, and the conventions it hides

The context is read-only and valid for one call: never keep a reference to
it or to anything
it returns by reference. It carries the instance **as stored**
(`ctx.instance()`) -- follower
rows `<=` (the loader negates `>=`), follower objective `dl` in **maximize**
convention -- and
helpers that hide both: `follower_objective_min()`,
`follower_objective_value_min(xy)`,
`leader_objective_value(xy)` (the value the solver minimises and reports),
`follower_row_activity(xy)` / `follower_rhs()` / `follower_row_sense(r)`.
The primal vector
is `[x | y]`, leader first; these are also the first KKT columns. Also: the
KKT layout
(`first_dual_col()`, `num_duals()`, the column and row complementarity
pairs, original
indices only), the published LP point split into `lp_leader()` /
`lp_follower()` /
`lp_duals()` and the alternate SD-free root point, the incumbent, the dual
bound, and the
effective column bounds when the MIP published them (`has_valid_bounds()`).
`call_point()` and
`node_depth()` (0 at the root) say where the call is; `effort_budget()` is
the call's budget in
the solver's budget seconds (effort seconds when `deterministic()`), for a
heuristic that sizes
its own work reproducibly.

### Reporting

A root call leaves a row named `name()` in the root Heuristics table (star =
the injected
point) and a `[heur-attr]` line under `BEERS_HEUR_ATTR`. Under `-V` the
solving report's
Heuristics table has one row per heuristic and call point, `name`, `name
(sepa)` and
`name (nodes)`, with calls, effort, wall, points and stop reasons
(["Heuristics report"](#heuristics-report)). Incumbents a heuristic produces
carry `schedule().source_letter`
in the tree table's Src column -- default `E` (external). It must be an
ASCII letter or digit
that no built-in source prints; `A B C D F G H I J L N O P R S T U W X Y Z l
p u z` are taken
and fall back to `E` with a warning. The `-V` "Src:" key lists built-in
sources only. The banner prints the registered names as one `User
heuristics` row.

### Failure isolation

An exception from `run()` (or `on_solve_start`) is caught **per heuristic**,
logged on
stderr (`[user-heur] <name> threw: ...`), and the rest of the portfolio
carries on; points it
submitted before throwing are still judged. After **three consecutive**
throws the
heuristic is disabled for the rest of the solve.


### Running only user heuristics at the root

The option `bilevel_root_heuristics=off` (CLI `--no-builtin-root-heur`)
switches off every built-in bilevel root heuristic: the root pass engines
(completion and polish, the root-LP dual vertex search, root PADM, the
alternate-seed pass, the PADM lanes, the seeded walk), the separation-round
completion, the end-of-root pass, the no-point dual vertex search, and the
MIP side's complementarity RINS and root overlay (which read the same option
on the KKT model). None of their engine instances is built. Untouched: the
stock HiGHS heuristics, node PADM (which then builds its persistent instance
at its first node run) and the user heuristics. The other controls
(`bilevel_greedy`, `bilevel_clns`, ...) still apply on top. The banner shows
a `Root heuristics  built-in off` row.

### Coexistence

`Highs::setMipHeuristicHook` on the KKT model replaces the bilevel adapter:
built-in and user heuristics then all go silent; the registry is the
supported path. The replacement receives the `kNode` call at the node query
frequency `setup_root_heuristics` set on the model and implements
`runHeuristics` only. The `kCallbackMipUserSolution` callback is bypassed at
the hook's call points while the adapter is installed. User heuristics run
in both relaxations: under `mip-lp` the KKT layout is the same,
`follower_response` rounds the integer leader columns, and a point with a
fractional integer column is refused by the integrality pre-gate
(["`mip-lp` heuristics"](#mip-lp-heuristics)).

Every user-heuristic path is guarded on a registration (or on the option
being off): with no registration the log of a default run, the heuristics
table included, is the log of a run without the registry
(`beers_user_heur_portfolio_*` checks that two no-op registrations leave the
built-in log unchanged).

## Heuristics report

After the root pass the log prints the root Heuristics table: one row per
engine run of the pass (objective, or `--` without a point, and time), the
injected row starred (`HeuristicReport`). The solving report carries what
the heuristics have to be judged against. At default verbosity it adds one
row, `Work`: the solve's own work W at the end of the solve and of the first
root evaluation, in effort seconds ([determinism.md](determinism.md), "The
solve's own work"). Under `-V` the parts of W follow, and at the end of the
report one Heuristics table (`HeuristicReport::print_heuristics_report`;
here rndgraph-80_3-3-3_002, `-r lp-lp -t 300 -j 1 -V`, a network with exact
strong-duality rows, where the stock heuristics run):

```
  Work               18.852 effort-s (root 0.548)
                     18.131 joint LP, 0.000 face, 0.000 clean-up, 0.000 completion
                     0.721 probe, 0.000 SD root, 0.000 root bounds, 0.000 root race
                     tree workers: 18.131 master, 0.000 others, 0.000 retired
...
  Heuristics         12 runs, 4.497 effort-s booked, 2.509 s wall
                     W 18.852 effort-s at the end, 0.548 at the end of the root
                         calls  pt0 found  acc  effort-s   wall-s  own/allowance/cap/clamp/probe/deadline/skipped  charges
    Completion               1    0     1    0     0.006    0.000  1/0/0/0/0/0/0  ledger
    Polish                   1    0     0    0     0.001    0.004  1/0/0/0/0/0/0  ledger
    PADM                     1    0     1    1     0.171    0.044  1/0/0/0/0/0/0  ledger
    DVS (seeded)             1    0     0    0     0.033    0.043  1/0/0/0/0/0/0  ledger
    PADM (nodes)             0    0     0    0     0.000    0.000  0/0/0/0/0/0/14  ledger
    Randomized rounding      1    0     1    1     0.003    0.105  1/0/0/0/0/0/0  ledger, 0 LP it.
    CLNS                     1    0     1    1     0.889    0.415  1/0/0/0/0/0/0  ledger
    Root reduced cost        1    0     0    0     0.000    0.000  1/0/0/0/0/0/0  ledger, 0 LP it.
    RENS                     1    0     1    1     1.209    0.706  0/0/1/0/0/0/0  ledger, 5871 LP it.
    RINS                     4    3     1    1     2.185    1.191  0/3/1/0/0/0/75  ledger, 10717 LP it.
                     final incumbent (by letter and objective) T: no heuristic row matches
                     incumbents by source L 2 R 1 T 2 A 1 N 7
                     ledger at the end of the root: P 5.027378 / spent 0.135000, N 45.000000 / spent 2.176801; at the end: P 1.063353 / spent 1.229800 / left 0.000000, N 5.928353 / spent 3.267001 / left 2.661351 (rows 1.229800 + 3.267001); N forgiven 0.000000
```

One row per engine, cumulative over the solve, in the order the rows first
ran: the bilevel engines (`HeuristicResults::tally_run`) and then the
engines the MIP solver runs itself (`MipCounters::bookHeuristicRun`). The
header line sums the runs, the booked effort and the wall. The columns:

- `calls`: runs. A call its budget refused is not a run; it counts under
  `skipped`.
- `pt0`: runs that started with a point in hand (`RoundPoints::point_in_hand`,
  ["A point must be good enough"](#the-root-pass)).
- `found`: runs that produced a point; `acc`: runs whose point the acceptance
  took when it was offered (the injected root candidate, a node PADM point,
  a complementarity RINS or overlay incumbent). `acc` counts runs, while
  "incumbents by source" counts improvements of the incumbent: a
  complementarity RINS run can improve it several times. For the stock
  heuristics `found` and `acc` mean a call during which a stock source
  improved the incumbent (["Stock heuristics"](#stock-heuristics)).
- `effort-s` (under `BEERS_DETERMINISTIC`, the default) or `budget-s` (in
  wall mode): what the engine charges its account, in the account's unit:
  the completion's and the polish's LP work on the auxiliary-LP clock,
  PADM's block measure, the dual vertex search's and complementarity RINS's
  work models, the user heuristics' charges, the stock heuristics' sub-MIP
  and LP prices; wall seconds in wall mode. `-` where the engine books
  nothing.
- `wall-s`: wall seconds.
- the stop reasons: `own` (the engine's own end: converged, dry, found, the
  penalty stall, an exception), `allowance` (the ledger account its cap came
  from; for a PADM lane also the cut at its effort limit), `cap` (its own
  per-call cap: the polish's 5.43, the dual vertex search's cap,
  complementarity RINS's ladder budget or node limit, a user heuristic's
  `time_cap`, a stock call whose sub-MIPs used up its cap), `clamp` (a PADM
  block solve or the overlay's cleanup LP cut at its tick clamp; for a PADM
  lane also a block solve cut at its effort limit), `probe` (PADM's progress
  probe), `deadline` (the `-t` wall, or for the uncapped completion a work
  stop at the effort the whole limit had left), `skipped` (due, and refused:
  the ledger's admission below the engine's floor, or the root pass's
  deadline stop).
- `charges`: the ledger the engine draws (`ledger`, `lane ledger`,
  `user ledger` or `none`); a row that books nothing adds
  `(books no effort)`, or `(LP work, not booked)` when it shows LP work it does not charge (the root
  overlay); the stock rows add their LP iterations (`LP it.`), and the row
  credited with the final incumbent ends in `final incumbent`.

Rows: the serial runs' stall rescue has its own row, `PADM (rescue)`; a
lane's rescue is inside its lane row.

Below the rows: the final incumbent's tree-table letter and the row credited
with it, "by letter and objective": the first row of that letter whose best
accepted objective equals the final objective (relative 1e-6), and
`no heuristic row matches` when none does. It cannot tell apart two engines
of one letter that accepted the same objective, and a point whose objective
moves between the engine and the final report (an offset after a restart)
is credited to nobody. Then the improving incumbents by letter, and one line
per ledger that a row charges: P and N at the end of the root and of the
solve, the check that the rows charging it add up to what it was charged (`rows` P part + N part),
in its units in both modes, and the root's N spend above N that the tree
does not count (`N forgiven`, 0 below N), so that
left = max(0, allowance - spent + forgiven) holds on the line for both
accounts.

Under `BEERS_HEUR_ATTR` every engine of a root pass or separation round
writes one `[heur-attr] phase=... engine=... verdict=...` line on stderr
(`HeuristicReport::emit_attribution`), user heuristics included.

## Controls

Every option and environment setting is defined in
[solver_options.md](solver_options.md); this table says which engine each
one reaches. Every engine switch defaults to on.

| control | reaches |
|---|---|
| `bilevel_root_heuristics` (`--no-builtin-root-heur`) | every built-in root heuristic, MIP side included (["Running only user heuristics at the root"](#running-only-user-heuristics-at-the-root)) |
| `bilevel_greedy` | the completion (root, alternate, lifted, separation rounds) |
| `bilevel_rounding` | the polish |
| `bilevel_padm_root`, `bilevel_padm_node` | root PADM (with its lifted, alternate and rescue runs), node PADM; `-P off` / `-P improve` set both |
| `bilevel_padm_node_frequency` | the node cadence K (default 50) |
| `bilevel_padm_lanes` | the PADM lanes at `-j >= 2` |
| `bilevel_dvs_seeded`, `bilevel_dvs_root_lp`, `bilevel_dvs_no_point` | the dual vertex search's seeded and lane walks, root-LP and lifted walks, no-point walks |
| `bilevel_clns` | complementarity RINS |
| `bilevel_root_dual_overlay` | the root lambda overlay |
| `bilevel_candidate_one_opt` | the candidate one-opt |
| `bilevel_plain_optimum_seed` | the alternate root point (the plain LP's optimum) that the alternate-seed pass starts from |
| `bilevel_user_solution_dual_repair` | the `repairAtFixedPrimal` step of the acceptance |
| `bilevel_node_lp_padm_blocks` | which LP engine solves PADM's continuous block LPs ([beers_lp.md](beers_lp.md)) |
| `bilevel_relaxation_heuristics` | the stock heuristics on pair models with integer columns, and the completion from their points |
| `mip_heuristic_effort` | 0 switches the stock heuristics off |
| `-j` / `threads` | the PADM lanes (one at `-j 2`, two from `-j 3`) and the tree workers' stock heuristics |
| `BEERS_DETERMINISTIC` | the clock of every budget: work (default) or wall |
| `BEERS_DVS_TIME` | the dual vertex search's per-call cap (default 1; a test hook) |
| `BEERS_NODE_HEUR_DRY_MAX` | the node dry-streak latch (default 8; 0 never latches) |
| `BEERS_PADM_PROBE` | root PADM's progress probe fraction (default 0.4; 0 disarms) |
| `BEERS_TEST_PADM_LANES_SEQUENTIAL` | runs the two lanes one after the other at any `-j` (a test hook) |
| `BEERS_PADM_DEBUG`, `BEERS_PADM_NODE_TRACE`, `BEERS_ROOT_PRIMAL_LOG`, `BEERS_HEUR_ATTR`, `BEERS_HEUR_INJECT_DEBUG`, `BEERS_GREEDY_DEBUG`, `BEERS_COUPLING_DIAG`, `BEERS_PADM_SUBSOLVE_TRACE`, `BEERS_PADM_SOLVER_LOG`, `BEERS_ROUND_DEBUG`, `BEERS_ROUND2_DIFF` | diagnostic output only |

The ledger's constants (`HeuristicLedger`), its floors and caps
(`HeuristicOptions::LedgerLimits`), the dual vertex search's walk
(`HeuristicOptions::DvsWalk`), complementarity RINS's ladder
(`RootPrimalConfig`) and PADM's parameters (`beers/padm/parameters.hpp`)
are fixed: no option sets them.

## Tests

| test | checks |
|---|---|
| `beers_heuristic_ledger_time_limits`, `beers_heuristic_ledger_no_point`, `beers_heuristic_ledger_stock`, `beers_heuristic_ledger_lanes` | a solved instance has the same tree at two time limits under work budgets; on a bilevel-infeasible instance the no-point runs stop at N; the stock heuristics are charged and can be refused; the PADM lanes charge the lane ledger, the chain's ledger and the rows before the join are those of a run without lanes, both ledgers' rows add up, and beside the chain the lanes' effort limit is 1.1 times the chain's rows and cuts a lane that wants far more; the heuristics table shows the objective of every lane point that was not dropped, and no other (`check_heuristic_ledger.py`) |
| `beers_deterministic_backend` | single-thread repeatability under work budgets (bounded by nodes and work), including the PADM lanes run one after the other with `BEERS_TEST_PADM_LANES_SEQUENTIAL` (`check_deterministic_backend.py`) |
| `beers_heuristic_nominal_budget` | the ledger's arithmetic, admission and concurrent charges, and the lane ledger beside it (`TestHeuristicBudget.cpp`) |
| `beers_work_report` | W and the Heuristics report: the ledger-charging rows add up to the ledger's charges; two `-j 1` runs print the same effort columns |
| `beers_rounding_budget_*` | the polish's budget in both modes, its deadline, integer columns, invalid tick rates |
| `beers_unit_greedy_completion`, `beers_unit_dual_vertex_search` | the completion, the polish and the dual vertex search on small hand-built models: responses, fallback seed, rounding, dual gate, every stop rule of the walk, the lane gates |
| `beers_general20-20-10-20-20-4_rootprimal`, `beers_rootprimal_alive`, `beers_rootprimal_off` | the root primal stack: the reference optimum with it on; the root-LP lane and complementarity RINS run, the optimum is held on the first B&B row and two runs give the same fingerprint; with every part off nothing of it runs |
| `beers_dvs_nopoint_repro` | the no-point walk on a bilevel-infeasible instance stops on work: four runs give the same fingerprint |
| `beers_leader_lift_root`, `beers_leader_lift_root_padm` | the lifted completion's point is the injected one; under the literature preset the lifted PADM run closes the root |
| `beers_padm_block`, `beers_padm_root_work_budget`, `beers_node_padm_work_budget`, `beers_node_padm_load_independent`, `beers_padm_work_measure`, `beers_padm_scan_work`, `beers_padm_work_wall` | PADM's blocks, clamps and work measure ([determinism.md](determinism.md), "Controls and tests"); the block case also checks that a run cut from outside keeps the point of its last completed iteration and that an effort limit gives the run of that tick budget; the root case also checks the penalty-stall stop and the alternate run's point |
| `beers_policy_gate_root-padm` | root PADM on nursesched-sprint02_0_100 passes its blocks' first solves and returns a point (the probe fraction) |
| `beers_h80x6320d_0_100_miplp_heuristics_on`, `beers_T1-6-2_miplp_heuristic_completion`, `beers_K5050W12.KNP_miplp_heuristic_padm`, `beers_bmilplib_410_8_miplp_heuristic_dvs` | under `mip-lp`: the heuristics run on a continuous and on integer leaders, and the completion's, PADM's and the dual vertex search's points are the injected ones |
| `beers_unit_relaxation_points` | a stock heuristic's point that violates a pair reaches `kRelaxationPoint` and never becomes an incumbent; with the option off the call point is not used (`TestRelaxationPoints.cpp`) |
| `beers_unit_root_relaxation_points` | RENS on a root LP with cut rows and a row that joins the duals to the leader frees exactly the rows with a dual; a point enters only during a stock heuristic call, and there is none without the completion; a point of another column space is not published, and a restart drops the point; feasibility jump stops at the cap of the call and at the time limit, also in a sub-MIP, whose jump the call is charged; the cap also ends the LP search of RENS, and no search outside the leader part; presolve keeps the dominated columns of a leader part (`TestRootRelaxationPoints.cpp`) |
| `beers_miblp_20_20_50_0110_15_5_miplp_stock_heuristics` and its `_off`, `_literature` controls | the stock heuristics of a pair model with integer columns run and are charged, and the completion of their points is accepted; without the option and under the literature preset they do not run |
| `beers_general20-20-20-20-20-2_miplp_stock_heuristics_gated` | they do not run where the coupling gate switches the completion off |
| `beers_general20-20-20-20-20-2_miplp_candidate_one_opt` and its `_off`, `_literature` controls | the one-opt moves an offered point one unit down; without it no move |
| `beers_user_heur_*` (`TestUserHeuristics.cpp`) | registration order and slots, the node, separation-round and end-of-root call points, node verdicts and re-arming, the per-call cap and `should_stop`, failure isolation, accepted, rejected and invalid submissions, `submit_primal`'s dual completion and deadline, `follower_response` against an independent follower LP, the certification limits in both modes (`flood`, `flooddet`), the node budget and cadence, the load independence of the services (`det`), the built-in root heuristics off (`*_nobuiltin`), the example program, and the unchanged built-in log with no-op registrations (`portfolio_*`) |
| `beers_user_service_budget` | the user services' charges |
| `beers_unit_tests` (`TestHeuristicHookCadence.cpp`) | the node query cadence of the hook |

## Known limits

The limits stated where their mechanism is described (wall-mode admissions,
the lanes' overdraw of the lane ledger, a point without a finite bound, the report's credit
rule, the cooperative user cap) are not repeated here.

- **Uninterruptible work.** A tick clamp stops a simplex only at an
  iteration, so an uninterruptible cold factorization is not bounded by an
  effort budget (a root-LP lane of 1.2 effort seconds can take several
  seconds of wall). The PADM lanes can keep the root waiting in the same way.
  Their effort limit and stop flag are not read inside the presolve of a
  block's first LP or of its MIP (1.4 s on eil33-2_0_100 under `lp-lp`). The
  presolve of a MIP block also books no work, so a lane that spends its time
  there keeps the root waiting longer than its effort says (34 s on
  nw04-0.100000 under `mip-lp`). An LP block solve that is running when the
  chain ends does not read the effort limit (up to 0.7 s on
  neos-950242_0_100), and neither does the LP that completes a MIP block's
  start point. A lane that is still building its instance finishes the build
  first.
- **A chain that books nothing.** The lanes' effort limit is a multiple of
  what the chain charged, so a chain that charged nothing leaves the lanes no
  effort after its end.
- **Uncharged work.** A PADM lane that throws while building its own
  instance charges nothing (no instance, no ticks to read); node PADM's lazy
  build of the persistent instance books nothing; a dual vertex search walk
  that throws outside an LP solve (such as `std::bad_alloc`) charges 0, since
  it sets its effort only in `finish()`. A stock sub-MIP's presolve books
  nothing (its price reads about 0.05 of the wall where presolve dominates),
  and small sub-MIP LPs are overpriced by the rate's floor (up to about 10x
  on sub-MIPs of a few hundred rows). The root overlay books nothing.
- **Node PADM on slivers.** Where a node run needs more than the tree's
  account holds, it is admitted on a sliver and stops on its clamp, and the
  next run starts on a sliver again. Instances whose only first point comes
  from a long no-point node run, after a root that spent 11-24 of N on
  no-point runs that found nothing, end without an incumbent. A node
  admission floor of 5 repairs them and stops the cheap node runs
  everywhere else ([measured_negatives.md](measured_negatives.md), "A
  node-PADM admission floor of 5 effort-s").
- **MIP blocks.** The charge per LP iteration is a fit within about 0.4x to
  2.6x of the wall; it does not see the restarts inside a block MIP or the
  separators' own work (the mod-k separator's GF(k) solve can take 40-50 % of
  a block's wall). Clique extraction in a block's presolve
  (`HighsCliqueTable::extractCliques`) checks neither the time limit nor a
  work limit: on a model with tens of thousands of binary leader columns one
  block presolve can sit in it for most of a minute, and the solve ends past
  `-t`.
