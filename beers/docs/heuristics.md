# Heuristics

The heuristics build bilevel-feasible points for the KKT model's branch and
bound. Every point they produce is a candidate: it ends in the MIP solver's
own acceptance (`trySolution`, `addIncumbent`), which re-checks it, so a
heuristic can cost time or a point but never a wrong answer. Code keeps the
contracts; this file keeps the design and the reasons for it.

Reading map:

- [One path for every relaxation, mode and block type](#one-path-for-every-relaxation-mode-and-block-type)
- [Schedule](#schedule): the call points, the root pass in order, separation
  rounds, the end of the root, restarts, nodes, `-j >= 2`
- [The heuristic ledger](#the-heuristic-ledger): the one budget, and the
  stock HiGHS heuristics on it
- The engines, one section each: [completion](#completion),
  [polish](#rounding-integer-columns-and-the-lpcc-framing), [PADM](#padm),
  [dual vertex search](#dual-vertex-search),
  [leader-lifted second seed](#leader-lifted-second-seed),
  [complementarity RINS and the root overlay](#root-primal-stack-complementarity-rins-and-the-root-overlay),
  [candidate one-opt](#candidate-one-opt)
- [Candidates, certification and the incumbent](#candidates-certification-and-the-incumbent)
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
  through its LP iteration limit (["PADM with MIP blocks"](#padm-with-mip-blocks)).
  The ledger's floors and caps (`HeuristicOptions::LedgerLimits`) are one
  set for every block type.
- **Presets.** The literature preset switches engines off through their
  feature controls; it adds no path of its own.

## Schedule

The MIP solver drives the bilevel heuristics through its heuristic hook
(`MipHeuristicHook`, installed by `SolverHeuristics::setup_root_heuristics`)
at four call points (`MipHeuristicCallPoint`, mapped from the external
solution query's origins in `BranchAndBoundData::queryExternalSolution`).
`KktHeuristics::run_heuristics` dispatches them; on every call it first
anchors the wall clock (`HeuristicBudget::note_callback_entry`) and adopts
the effective bounds once (["Effective KKT bounds"](#effective-kkt-bounds-for-every-heuristic-lp)).
The MIP solver runs its own primal heuristics around them.

| call point | when | what runs |
|---|---|---|
| before the root | after setup, before the root evaluation (`runRootRestartPhase`) | the trivial heuristics and feasibility jump, on a model without complementarity pairs only |
| `kFirstRootLp` | the first root LP point, before separation; once per solve | the root lambda overlay (after a root LP of at least 4 effort seconds), then the root pass |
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
9. the lanes join; the seeded dual vertex search from the chain's best
   candidate, and once more from the best lane point when that is strictly
   better;
10. `CandidateInjector::inject_best` offers the candidates, best objective
    first.

**An engine is never truncated mid-run.** The ledger admits each engine at
its start; between engines the pass stops only on the `-t` wall deadline
(`RootHeuristicPass::budget_check`) or at the root bound
(`heur_proves_optimal`, on an accepted point). A partial follower LP yields
nothing, so the completions are uncapped and charged what they used.

**A point must be good enough.** A point counts as "in hand" only within
`kHeuristicPointGap` = 0.5 of the dual bound of the run's own call,
`(best - bound) / max(1, |best|) <= 0.5` (`heuristicPointInHand`,
`MipHeuristicHook.h`; `RoundPoints`), where `best` is the smallest
objective in hand (the tree's incumbent and the pass's accepted
candidates). Without a finite bound a point counts by its existence. A
point in hand moves an engine from the no-point account to the point
account of the ledger; a weak point (a completion at a 99.93 % gap on
neos-933966_50_50) must not take the no-point allowance from the PADM run
that finds the real one.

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
an evicted point does not count toward the cadence
([parallel_tree_search.md](parallel_tree_search.md), "The node-heuristic hook").

### `-j >= 2`

The bilevel engines run on the MIP's main thread at every thread count. At
`-j >= 2` two things differ: the root pass starts the PADM lanes beside its
chain, and the stock heuristics of the tree workers draw the ledger from
their threads. What repeats at which thread count is
[determinism.md](determinism.md)'s ("Current contract").

# The heuristic ledger

Every built-in heuristic engine draws its effort from one ledger per solve
(`HeuristicLedger`, `beers/core/heuristic_budget.h`). It is the only budget:
no pool per pass, no node pool, no warm-up, no no-point cap per engine. The
same rule holds for `lp-lp` and `mip-lp`, with and without the exact
strong-duality rows, and for every block type. Nothing in it depends on the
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
  a point: root PADM and its lifted, alternate and rescue runs and lanes,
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
charge splits at the first point (`PadmDriver::charge_ledger`,
`HeuristicLedger::charge_split`).

| engine | F | C |
|---|---|---|
| completion (root, alternate, lifted, separation round) | 1 | none (may overdraw its account) |
| polish | 0.1 | 5.43 (["The polish cap on the honest clock"](#the-polish-cap-on-the-honest-clock)) |
| PADM (root, alternate, lifted with the stall rescue, lanes, node) | 1 | none |
| dual vertex search (seeded, root LP, lifted, lane) | 0.05 | 1 |
| dual vertex search without a point | 0.05 | 30 |
| complementarity RINS (one admission per ladder) | 0.1 | 1 |
| stock HiGHS heuristics (one admission per call) | 0.1 | 1 (the call's sub-MIP LP iteration limit) |
| user heuristics (user ledger) | 0.05 | `time_cap`, else none |

The floors and caps have one home, `HeuristicOptions::LedgerLimits`,
resolved once per solve (`BEERS_DVS_TIME` sets the dual vertex search's cap,
a test hook). Every grant is then clamped to the effort and the `-t` wall
left (`HeuristicBudget::heur_budget`).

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

**PADM lanes** (`-j >= 2`) are admitted at their launch on the account the
pass is on then and charged at the join in their fixed order, so the root
can overdraw by the lanes' running caps: on N up to about 3 N (the serial
run and two lanes, each admitted with what N had left at its launch). The
root's no-point spend counts at most N when the tree's account is sized
(`HeuristicLedger::n_forgiven`), so the overdraw does not carry into the
tree as a debt. At `-j 1` the root runs one engine at a time, each capped at
what N has left, so the spend exceeds N only by one run's overshoot past its
clamp (a block solve between two clamp checks), and only that is forgiven.

**User heuristics** have a ledger of their own (`HeuristicBudget::
user_ledger`) with the same rule and the same W (["Budget"](#budget)).

**What a call charges when it fails.** An engine that throws is charged the
effort its counters hold: the completion and the polish catch the throw on
their lane and charge the follower LP's and the polish LP's ticks, a dual
vertex search walk charges its effort model, and a PADM run that throws
inside a block solve charges its run ticks up to its budget
(`padm_run_core`). The uncharged cases are in ["Known limits"](#known-limits).

## Stock heuristics

Every call of a stock HiGHS heuristic (randomized rounding, shifting, ZI
round, root reduced cost, RENS, RINS, feasibility pump, central rounding,
feasibility jump) is admitted at its start and charged at its end like the
bilevel engines (`StockHeuristicScope`, `beers/bnb/MipCounters.h`;
`MipHeuristicHook::admitHeuristic`, which also admits the complementarity
RINS ladder). Its point in hand is the incumbent against the dual bound at
the call.

- **Pair models.** The stock heuristics are blind to complementarity pairs.
  They run only on a model without pairs and on a model with the exact
  strong-duality rows (`BranchAndBoundData::stockHeuristicsApply`, the one
  pair test), where a point with an integral leader that satisfies the rows
  is complementary. Feasibility jump runs on no pair model, exact rows or
  not (`BranchAndBound::runRootRestartPhase`). A model without pairs solved
  by Beers has the hook and draws the ledger like an exact-row model.
- **Price.** A heuristic sub-MIP's work does not enter W; it is the call's
  charge. Each sub-MIP is priced as a PADM MIP block solve is
  (`mip_solve_work`, `beers/util/det_effort.hpp`: the larger of its
  joint-LP ticks and its LP iterations at max(42 000, 1.26 nnz) ticks each),
  and every other LP iteration of the call (the RINS and RENS dives, a
  rounding's completion LP in `tryRoundedPoint` and `randomizedRounding`)
  at the same rate on the model's size. The cap is each sub-MIP's LP
  iteration limit (`mip_iteration_limit` of what the call has left); a dive
  is not capped and is charged what it used. Feasibility jump solves no LP
  and books nothing. Small LPs are overpriced by the rate's floor, and a
  sub-MIP's presolve books nothing (["Known limits"](#known-limits)).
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

# The engines

Each engine section says what the engine does, what it starts from, how it
is bounded, what it reports and how it is tested. The ledger account of
every engine is in the ledger's table; the controls and tests are collected
in [Controls](#controls) and [Tests](#tests).

## Completion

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
  gate is the chain's one order; PADM never runs before the completion.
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

### C1.d in greedy: one dual aggregation, both sides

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

With stationarity `D^T lambda - mu_lb + mu_ub = d_l`, the two sides enter
with opposite signs, and the witness coefficient `a` has the opposite sign
on the two sides (a `<=` row bounds `y_j` from below only when `a < 0`, from
above only when `a > 0`); the two flips cancel. `build_follower` checks each
witness coefficient's sign against the block its dual index names and drops
a disagreement instead of aggregating it. The shift is exact: column `j`'s
row is unchanged by construction, no other column's row moves (the witness
is a singleton in `y`), `lambda_r' >= lambda_r >= 0`, and a positive shift
needs `mu_j > 0`, which pins `y_j` to the dominated bound and makes row `r`
tight. The one asymmetry is room under the model's own `lambda` upper bound:
a representative-valid bound is admitted on the upper side behind
`absorption_certified()`, and `apply_dominated` refuses representative-valid
witnesses on the lower side. Releasing the dominated bound in the
completion's LP instead is sound but moves the vertex the simplex lands on,
on the lower side at a large cost
([measured_negatives.md](measured_negatives.md), "Root heuristics: variants
not kept").

The completion's duals reach the tree even when its candidate is not
injected: the polish decodes a side per pair from the candidate's dual
entries, so the dual it returns can change the polish's point and the tree.

## Rounding: integer columns and the LPCC framing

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

### The polish cap on the honest clock

The polish's per-call cap is 5 effort seconds times 1.086, 5.43
(`HeuristicOptions::LedgerLimits::polish_cap`). The polish LP runs with
presolve off and books its PRICE / CHUZC / CHUZR scans on the
auxiliary-LP clock ([determinism.md](determinism.md), "Auxiliary-LP clock"),
so the same solve books more than its update ticks; 1.086 is the polish's
median ratio of the two over 189 root polish runs (p10 1.038, p90 1.150).
At 5.0 air04_0_100's polish (4.66-4.98 work seconds on the ticks alone) stops
short and the root incumbent is lost; at 5.43 it completes on four seeds of
five.

## PADM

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
| lanes (`-j >= 2`) | `PADM (dual seed)`, `PADM (penalty)` | the root LP point, cold, own instance | ledger, admitted at launch |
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

### Root PADM opens LOW; scale-aware is the fallback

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
another penalty either, and the rescue would spend a second budget. Under
work budgets, and on a lane, the rescue gets what the first attempt left of
the run's budget, at least one effort second (`padm_run_core`); in wall mode
the serial rescue gets the full original cap, clamped to the effort left,
since a rebuild and a first cold MIP solve exceed typical leftovers.

### PADM root stopping rule (measured)

Root PADM runs the objective-cut improvement rounds: after a bilevel
feasible point it adds a cut below it and continues. Points at the first
feasible iterate are barely feasible and rarely prune; stopping at the
partial minimum lands within a few percent of the optimum; the improvement
rounds re-solve off warm bases and get within a fraction of a percent at the
same wall cost.

A progress probe aborts a root run that has closed no ADM alternation after
min(0.4 x the run's budget, 10 effort seconds) (`padm_root_options`,
`HeuristicOptions::padm_probe`, `BEERS_PADM_PROBE`; `0` disarms it). Whether
a model can close an alternation is a property of the model, hence the
absolute ceiling. The fraction is sized on PADM's scan-charged block
measure: of 0.25, 0.33, 0.4 and 0.5, 0.4 is the smallest that lets
nursesched-sprint02_0_100's first alternation finish on every seed, and on
the instances whose probe fires it changes no incumbent.

### PADM penalty stall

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
-201272.

Why the stall stops instead of jumping to the maximum penalty
(`kMaxPenaltyParameter` 1e6): at 1e6 the first block's costs reach about
1e10 against the simplex's absolute dual feasibility tolerance 1e-7, the
reduced costs carry rounding noise above the tolerance, and the unscaled
cleanup chases it (a sign disagreement between updated and recomputed duals
forces a reinversion every few pivots) until the clamp stops the solve. A
jump was followed by a new point in none of the root runs measured. Scaling
the penalised costs and a dual re-solve after the jump are recorded in
[measured_negatives.md](measured_negatives.md), "PADM penalty stall: cost
scaling, a dual re-solve, an unconditional stop".

### PADM (alt) warm start

PADM (alt) runs on the persistent instance after the root run. Without a
start of its own it would inherit both blocks' bases (and the MIP start of a
MIP first block), the objective-cut row with its rhs, and the primal
simplex setting; the penalty state does not carry over (each run is a fresh
`PadmSolver`), and the cut rhs moves only when a point is found. So the
root run records both bases after its first ADM iteration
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

### Partial minimum without the confirming alternation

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

### PADM 1st-block integrality: always on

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

### PADM with MIP blocks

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
without probing and solution enumeration. Other budget forms for MIP blocks
are in [measured_negatives.md](measured_negatives.md), "PADM budgets for MIP
blocks" and "Cheaper and fewer PADM MIP block solves".

### PADM's 2nd block adopts the KKT model's dual column bounds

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

### PADM improvement rounds do not localize

An improvement round, and a node run, do not restrict the first block
around the incumbent: a box around the leader and the incumbent's
complementarity pattern fixed into both blocks were a no-op or a loss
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

### Node PADM

Node PADM re-runs PADM from the node LP point the MIP publishes at the node
cadence (["Node cadence"](#node-cadence)), at most 20 ADM iterations per run
(`padm_run_node`), on the persistent instance, with the objective cut at
the incumbent. Each fire is admitted by the ledger
(`node_heur_scaffold`); after two consecutive runs without an improvement
the skip cadence doubles, up to 64, and an improvement resets it
(`NodeCadence`). The dry-streak latch switches node PADM off for the solve
(["Node cadence"](#node-cadence)). `BEERS_PADM_DEBUG` prints one
`[padm-node-dbg]` line per run.

### PADM twin lanes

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
  destroys it when the run returns; nothing is cached across passes, so a
  lane is cold on the second pass too.
- **Isolation.** `padm_run_lane` touches no manager state: no ledger
  charge, no table row, no injection; the MIP thread records them at the
  join. A lane writes nothing to `std::cout`; every exception becomes an
  empty candidate.
- **Budget.** Admitted at launch and charged at the join (["The heuristic
  ledger"](#the-heuristic-ledger)). A lane's result is a function of its
  tick budget only: every LP block solve is clamped to the run's remaining
  budget, a MIP first block through its LP iteration limit, and the stall
  rescue gets what the first attempt left of the one budget. The wall
  stops (`kLaneWallFactor` = 2 in wall mode) are
  [determinism.md](determinism.md)'s; a lane cut by a wall stop keeps its
  table row without objective and its candidate is dropped. A lane that
  ends on a sub-solve's other limit (iteration limit, cutoff, out of memory,
  `PadmHeuristic::stop_limit`) keeps the point of its last completed
  iteration.
- **At-bound stop.** Once the chain attains the root bound, a stop flag
  (`PadmReformulation::set_stop_flag`) interrupts each lane's running block
  LP at its next simplex iteration (a MIP first block when its solve
  returns). A stopped lane's row is kept and its candidate dropped: the
  point depends on when the flag landed, and at the bound it would sort
  first and could take the injection.
- **Join.** After the alternate-seed pass and the `kLast` slot, the lane
  candidates are appended after the chain's in the fixed order dual-first,
  scale-aware, whatever the finish order; `inject_best`'s stable sort gives
  a tie to the chain, then to the first lane. The seeded dual vertex search
  runs first from the chain's own best candidate, exactly as without lanes,
  and once more from the best lane point when that is strictly better (row
  `DVS (lane)`): a better objective is not a better walk seed.
- **Guarantee.** The lanes never write chain state, and the chain's engines,
  order and budget rules are as without lanes. The chain's outcome can
  still move: in wall mode through the completion's wall charge under lane
  contention and through the pass's wall stop, and after the pass through
  DVS (lane) and complementarity RINS, which start from the best lane point
  or incumbent. Under work budgets the chain's charges are work, and the
  lanes are charged only at the join.
- **Test hook.** `BEERS_TEST_PADM_LANES_SEQUENTIAL=1` runs the same two lanes
  with the same budgets one after the other after the alternate pass, at any
  `-j`.

## Pair-aware feasibility jump and a PADM portfolio: measured out

The solver has no pair-aware feasibility jump engine, no parallel PADM
portfolio, no bus between them and no completion side lanes at `-j >= 2`.
A jump on the continuous KKT coordinates only reaches patterns adjacent to
its seed's, the 1-opt neighbourhood that PADM's points already dominate;
its wins duplicated complementarity RINS at many times the cost
([measured_negatives.md](measured_negatives.md), "Root heuristics: variants
not kept").

## Dual vertex search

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

The walk parameters are `HeuristicOptions::DvsWalk`: the dry window 0.3 of
the root-LP and no-point walks, relative on the root-LP lane (min(0.3,
max(0.1, time of the last new best))), and 0.03 on the seeded walk, checked
per candidate LP. Every LP of a walk is clamped by a simplex interrupt
callback; the walk's effort is its work model (simplex ticks at weight
`kTick` 0.23 plus charges per solve, per iteration row, per FTRAN, per
presolve and per interior-point iteration, scaled by the model size;
[determinism.md](determinism.md), "DVS tick weight"). In wall mode a
last-resort wall clamp of max(1, 5 x the cap) + 0.05 s sits behind each call
(`kHeurWallFactor`, `beers/bnb/root_primal.hpp`). A clamped candidate LP
ends the walk as `move-infeasible` or `gap-lp-fail`, not `time`. With
`-V` or `BEERS_ROOT_PRIMAL_LOG=1` each call prints a `[dvs-*]` cost line.

## Leader-lifted second seed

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
the leader's to keep. On satellites the follower minimises the slack the
leader maximises: with the twins' value on the follower side the completion
sets it to 0 and reaches -1 or -2 against the optimum -20 or -30. Which twin
carries the value is decided by the LP presolve of the root LP, whose weak
domination removes one of the two.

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
a `[leader-lift]` line reports the twin classes and the moves. Twins occur
on the satellites instances, neos-787933_50_50 and supportcase12_0_100; on
every other model the lift is a no-op by construction. The price of trying
the root point first is the first attempt's own cost.

## Root primal stack: complementarity RINS and the root overlay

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
repair-LP ticks plus a charge per node and per publish, with the search LP
and its lambda-cleanup LPs tick-clamped. The optimum of a root miss differs
from the root incumbent in few pairs, so the budget, not the mechanism,
limits it on large models.

**Root lambda overlay** (`BranchAndBoundData::rootLambdaOverlayAtHook`;
`bilevel_root_dual_overlay`; letter `D`). The tree's gap-zero overlay
(`LambdaCleanup::run`) applied to the root LP point before the root pass:
when the root LP bound is the optimum and the LP point is integral on the
integer columns, it cleans the duals and offers the result through
`addIncumbent`. At the first root LP it runs only after a root LP of at
least 4 effort seconds (below that the root pass finds such points cheaply);
at the end of the root it runs whenever no incumbent exists, ahead of the
no-point walk. Its cleanup LP is clamped at 0.02 x the root LP's ticks
(floor 2e6) and its repair at five times that; it charges no ledger account
(its row shows `(LP work, not booked)`). An incumbent at the root bound
skips the root pass.

### Persistent certification repair LP

A publish that fails `solutionFeasible` on the raw point (heuristic points
meet rows only to the feasibility tolerance) gets a repair LP: the original
model as a pure LP, one side of every pair pinned, integers fixed at their
rounded values (`transformNewIntegerFeasibleSolution`). Each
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

## Candidate one-opt

The candidate one-opt (`bilevel_candidate_one_opt`, `setupCandidateOneOpt`,
`candidateOneOpt`, `beers/bnb/RootPrimal.cpp`) moves a candidate point
before it is offered. On the generalized-interdiction family each leader
row has its own binary that relaxes it (coefficient -1e5, cost 1e5), so the
objective counts relaxed rows in units of 1e5; a leaf that holds a relaxing
binary at 1 its row does not need arrives a whole unit too high.

- **The step.** Before any candidate point is offered (both incumbent
  funnels, every source), each integer column with an objective cost that no
  complementarity pair holds and that is in no row of a row pair moves
  towards its cheaper bound as far as its rows (within the feasibility
  tolerance) and its bounds allow. The column list comes from the presolved
  model at every setup; a sub-MIP has an empty list, and its points are
  moved where the main solve receives them. Every `-r lp-lp` model, and
  every run with the option off or under the literature preset, gets an
  empty list.
- **Soundness.** The moved point keeps the follower's problem and every pair
  as they are, so it stays feasible for the single-level model when its rows
  hold; it is offered through `addIncumbent`, which re-checks it. When the
  acceptance rejects it, the point as given is offered after it (`-V` logs
  `[one-opt] ... rejected by the acceptance`); at `-j >= 2` a worker buffers
  the moved point and the point as given behind it. `-V` logs a moved point
  that is taken as `[one-opt] objective a -> b at node n`.
- **Known cost.** A move at node 0 can hold an incumbent from which the
  incumbent restart trigger has no improvement to fire on
  ([restart_policy.md](restart_policy.md);
  general20-30-10-20-20-7); a restart for the root point does not bring the
  early dive back ([measured_negatives.md](measured_negatives.md), "An
  incumbent restart for a point the candidate one-opt improves at the root").

# User-defined heuristics

A caller can add its own primal heuristic to the bilevel solver without touching
`KktHeuristics` or the MIP search: derive from `BilevelHeuristic`
(`core/bilevel_heuristic.h`), register it with `Solver::add_heuristic` before
`solve()`, and the solver runs it at the call points its schedule names, next to the built-in
portfolio. C++ library only. A complete program is
[`examples/bilevel_user_heuristic.cpp`](../examples/bilevel_user_heuristic.cpp); the
interface's reference comments are in `core/bilevel_heuristic.h`, and the files that run it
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
    s.time_cap = 2.0;            // wall s per call; 0 = 5 % of the time limit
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

## Where it runs

| Call point | When | Default |
|---|---|---|
| `kRoot` | inside the root heuristic pass (`RootHeuristicPass::run`) on the first root LP point, once per solve. `RootSlot::kFirst` runs **before every built-in engine** (ahead of the completion); `kLast` runs **after the alternate-seed pass and its budget check, before the PADM lanes join** (and so before DVS seeded). Several heuristics in one slot run in **registration order**. | on |
| `kRootDone` | inside the end-of-root **second** pass, which only runs when root separation moved the root point and no incumbent exists (same slots). If the first-LP call point never fired, the late first pass takes both bits. | off |
| `kRootSepaRound` | after a root separation round, while no incumbent exists, sharing the round's ONE candidate vector and ONE `inject_best` with the built-in completion lane (so neither can overwrite or disarm the other's point); each call is admitted and charged by the user ledger ("Budget"), and none starts once the `-t` wall deadline has passed. | off |
| `kNode` | at published node LP points, after node PADM, on the heuristic's **own** node budget (see below): `node_freq`, `node_min_depth`, optional exponential `backoff` after two dry runs, its own warm-up `node_start`. | off |

At `-j >= 2` the PADM lanes start before the `kFirst` slot and run concurrently with it
(`RootHeuristicPass::run`). After a `kFirst` slot that ran, the pass takes its budget check;
since the user heuristics are not charged to the built-ins' ledger, that check can stop the
pass only on the wall deadline.

**Node cadence.** The MIP publishes a node LP point every K-th evaluated open node
(the node query frequency, `Highs::setMipNodeQueryFrequency`). *Built-in cadence:* when the built-in node engines are on
(`bilevel_padm_node` on, with PADM or node rounding on), K = `bilevel_padm_node_frequency` and `node_freq`
counts those publications -- the heuristic fires on every `node_freq`-th one. *User cadence:*
otherwise the kNode user heuristics own it: K = the smallest `node_freq` among them, and
`node_freq` counts evaluated open nodes -- each heuristic fires once at least `node_freq`
nodes have passed since its last fire (so `node_freq` 3 and 6 fire every 3rd and 6th node).
Under the parallel tree with more than one worker the cadence counts the open nodes of all
workers; the workers defer their points and the main thread replays them at the next sync
(the asynchronous loop's pauses, the barrier loop's round tops), newest first. The queue keeps
the newest 16 points (fewer when 16 would exceed 2^22 doubles); an evicted or never-replayed
point does not count toward `node_freq`
([parallel_tree_search.md](parallel_tree_search.md), "The node-heuristic hook"). The cadence belongs to the
solve: `setup_root_heuristics` sets it on the KKT model, whichever hook is installed there.

**Node budget.** A user heuristic's node runs are admitted by the user ledger ("Budget" below)
and have their own backoff. They are **not** charged to or gated by the built-ins' ledger, do
**not** count toward the dry-streak kill switch (`BEERS_NODE_HEUR_DRY_MAX`), and keep running
after that switch has latched the built-in node heuristics off. Warm-up: `schedule().node_start`
seconds of the solver's budget clock (effort seconds under `BEERS_DETERMINISTIC`) before the
first node fire when it is positive; the default `-1` sets none. The built-in node path is
exactly as without registrations.

`run()` is always called **serially on the MIP main thread** (also under the parallel tree,
where node hooks fire at the serial sync on the points the workers deferred). A heuristic may start threads but must join them
before it returns. `on_solve_start(ctx)` is called once per solve, at the first heuristic
call point, before any `run()` -- the place to reset per-solve state. `std::cout` carries the
solver's log at every call point, so a heuristic's own output lands in it: log to `std::cerr`.

## Budget

The user heuristics share **the user ledger**: the built-in engines' rule ("The heuristic
ledger") on accounts of their own, against the same W. A call starts only if its account has
0.05 left; its cap is `schedule().time_cap` when set, else the account left, always clamped to
the `-t` wall deadline; it is charged what it used when it returns. A user heuristic is
**never charged to the built-ins' ledger**, and the built-ins' spend never suppresses it -- a
`kFirst` heuristic cannot starve the built-ins, and a spent built-in account cannot silence a
user heuristic. A root user heuristic is also skipped when the round is already at the root
bound or the wall deadline has passed.

The cap is cooperative: the solver cannot preempt user code, so poll
`ctx.should_stop()`. In deterministic mode, `ctx.time_left()` returns remaining
work seconds, not elapsed wall seconds (an auxiliary LP's work includes its
scans, presolve, postsolve and model loads; docs/determinism.md,
"Auxiliary-LP clock"). Solver LP/certification services
debit this allowance, with a fixed admission charge for zero-pivot calls. `should_stop()` also checks the
global hard wall deadline. Callbacks must use deterministic own iteration limits
for computation outside those services. Single-thread, fixed-backend reproducibility assumes
the callback itself is deterministic and the global deadline does not bind.

What repeats at which thread count, and the work units:
[determinism.md](determinism.md), "Current contract".

The context and sink are **not thread-safe**: call services and submissions
only from the thread running `run()`. In wall mode, `follower_response` uses
the actual remaining allowance and fails immediately below 1 ms.

## Candidates

| Sink call | Input | Route |
|---|---|---|
| `submit_kkt(full)` | a full KKT vector (`ctx.num_kkt_cols()`) | certified as given. On a model with the exact strong-duality rows (`bilevel_sd_exact_row`) the vector includes their product columns, one per product of a follower dual and a leader column, appended to the model by the build: a full point must fill them (each is `(lambda_p - lo) * (1 - x_j)` or `(lambda_p - lo) * x_j` at the point, see the option's row in [solver_options.md](solver_options.md)); a point of another width is declined with a message. `submit_primal` and `submit_leader` fill them for the caller |
| `submit_primal(x, y)` | leader + follower values | the duals are completed by an LP over the dual block at the fixed primal point (every dual whose primal side is slack pinned to 0) -- independent of the certifier's pair-based dual repair -- and the completed vector is certified; a `y` that is not a follower optimum has no KKT completion and is **rejected** at once. The completion never starts at or past the `-t` deadline and its wall stop is clamped to it (in deterministic mode too, where its budget is otherwise ticks) |
| `submit_leader(x)` | leader values only | the follower's response at `x` (`ctx.follower_response`), assembled and certified |

Every format ends in the solver's own gate (`trySolution` -> `certifyUserSolution`: bounds,
rows, integrality and complementarity on the full KKT vector, with dual re-derivation), after
the integrality pre-gate. A wrong size, a NaN/inf entry, or a value at or beyond the model's `infinite_bound`
is `kInvalid` and never reaches the MIP; `sink.last_reason()` says why. At the **root** a submission is buffered (`kQueued`): it
joins the round's candidates as `Producer::kUser` and is **certified when the call returns**:
best objective first, stopping at the first acceptance (that point stays armed; the worse
ones are left to `inject_best`, which re-offers the accepted one first, and certifies at most
64 unexamined user points per injection), after **64 certifications** (a hard per-call
limit, both modes), and once the certification's own allowance is spent -- one cap of wall
time measured from the end of `run()` (so a call takes at most ~2x its cap), or the call's
effort account under `BEERS_DETERMINISTIC` -- or the `-t` deadline has passed (the best point
is always tried unless the deadline is gone; points not reached are dropped). The certification time is the heuristic's own (its table
row's time, its user-ledger charge). Verdicts are memoised. Only ACCEPTED user points count in the round's decisions
-- the stop rules (`have_point`, which picks the ledger account; the at-bound
short-circuit; the pass-found flag that gates the no-point DVS walk) -- and a rejected one stays out of
everything; accepted ones then compete in the one `inject_best` (best objective first). The
table row shows the best accepted objective. User points **never seed a built-in engine** -- the greedy
seed bar (`seed_improves`), the polish bar and the DVS source all skip them, so PADM is seeded
exactly as without registrations. At a **node** each submission is certified at once
(`kAccepted` = certified and better than the incumbent, `kRejected` otherwise); the best
accepted point stays armed for the MIP. The node's certification has its own rules: a point
that does not beat the incumbent and the armed point by 1e-9 relative is rejected before it
is certified; the per-call count is the root's; the budget is the call's own time or, under
`BEERS_DETERMINISTIC`, effort account (no first-point exemption, no separate allowance); and a
rejection that re-arms the earlier point is charged a second certification floor. Under
`BEERS_DETERMINISTIC` a certification is charged its repair LP's ticks plus that floor,
5000 + (nonzeros + columns + rows of the KKT model) ticks (`UserHeuristicHost::user_cert_floor`),
so points that never reach a repair LP still use up the account. A candidate's objective is
the KKT model's linear objective plus its offset.

`ctx.follower_response(x)` is the greedy completion's follower LP on a private
`BilevelGreedy` (built on the first request; its HPR fallback seed, which would answer with a
*different* leader, is off). It rounds integer leader columns, clamps `x` to its box, and
reports `kFailed` when the follower LP fails or its response violates the leader's rows. Its
follower LP carries the follower's own rows and the model's bounds, never the presolve-derived
*effective* bounds the built-in completion adopts: those are consequences of the whole KKT
model, leader rows included, valid only where a bilevel-feasible point exists, and at another
leader they can cut off the follower's optimum. A built-in candidate is re-certified anyway; a
response is handed straight to your code, so it must be the optimum itself.

## The context, and the conventions it hides

The context is read-only and valid for one call: never keep a reference to it or to anything
it returns by reference. It carries the instance **as stored** (`ctx.instance()`) -- follower
rows `<=` (the loader negates `>=`), follower objective `dl` in **maximize** convention -- and
helpers that hide both: `follower_objective_min()`, `follower_objective_value_min(xy)`,
`leader_objective_value(xy)` (the value the solver minimises and reports),
`follower_row_activity(xy)` / `follower_rhs()` / `follower_row_sense(r)`. The primal vector
is `[x | y]`, leader first; these are also the first KKT columns. Also: the KKT layout
(`first_dual_col()`, `num_duals()`, the column and row complementarity pairs, original
indices only), the published LP point split into `lp_leader()` / `lp_follower()` /
`lp_duals()` and the alternate SD-free root point, the incumbent, the dual bound, and the
effective column bounds when the MIP published them (`has_valid_bounds()`). `call_point()` and
`node_depth()` (0 at the root) say where the call is; `effort_budget()` is the call's budget in
the solver's budget seconds (effort seconds when `deterministic()`), for a heuristic that sizes
its own work reproducibly.

## Reporting

A root call leaves a row named `name()` in the root Heuristics table (star = the injected
point) and a `[heur-attr]` line under `BEERS_HEUR_ATTR`. Under `-V` the solving report's
Heuristics table has one row per heuristic and call point, `name`, `name (sepa)` and
`name (nodes)`, with calls, effort, wall, points and stop reasons (see "Heuristics report"
below). Incumbents a heuristic produces carry `schedule().source_letter`
in the tree table's Src column -- default `E` (external). It must be an ASCII letter or digit
that no built-in source prints; `A B C D F G H I J L N O P R S T U W X Y Z l p u z` are taken
and fall back to `E` with a warning. The `-V` "Src:" key lists built-in sources only. The registered names print as one `User heuristics` row.

## Failure isolation

An exception from `run()` (or `on_solve_start`) is caught **per heuristic**, logged on
stderr (`[user-heur] <name> threw: ...`), and the rest of the portfolio carries on; points it
submitted before throwing are still judged. After **three consecutive** throws the
heuristic is disabled for the rest of the solve.

## Running only user heuristics at the root

The option `bilevel_root_heuristics=off` (CLI `--no-builtin-root-heur`) switches off every
built-in bilevel **root** heuristic: the root pass engines (completion + polish, DVS root-LP,
PADM root, the alternate-seed pass, the PADM lanes, DVS seeded), the separation-round
completion lane, the end-of-root re-run, DVS no-point, and the MIP-side complementarity RINS
and root λ-overlay (through the HiGHS option `bilevel_root_heuristics`, so no environment
is mutated). None of their engine instances is built. Untouched: upstream HiGHS heuristics,
node PADM (which then builds its persistent instance at its first node run; a build that
fails is not tried again) and node rounding,
and user heuristics. The env knobs (`bilevel_greedy`, `bilevel_clns`, ...) keep working on top (AND).
The banner shows a `Root heuristics  built-in off` row.

## Coexistence

`Highs::setMipHeuristicHook` on the KKT model replaces the bilevel adapter: built-in and user
heuristics then all go silent -- the registry is the supported path. The replacement receives
the kNode call at the node query frequency `setup_root_heuristics` set on the model (see
"Node cadence" above); it implements `runHeuristics` only. The
`kCallbackMipUserSolution` callback is unchanged (bypassed at the hook's call points while the
adapter is installed). User heuristics run in both relaxations, as the built-ins do: under the
internal `mip-lp` (`BEERS_ALLOW_MIP_LP=1`, [solver_options.md](solver_options.md)) the KKT
layout is the same, `follower_response` rounds the integer leader columns, and a point with a
fractional integer column is refused by the integrality pre-gate
([`mip-lp` heuristics](#mip-lp-heuristics)).

## Zero registrations change nothing

Every user-heuristic path is guarded on a registration (or on the option being off): `beers`
output with default options -- objective, nodes, the heuristics table, the whole log up to
timing figures -- is identical to a build without the registry on all 36 vendored instances,
with and without `-V`; ctest `beers_user_heur_portfolio_*` re-checks that two no-op
registrations leave the built-in log unchanged.

## Tests

The ctest cases `beers_user_heur_*` (`beers/check/registration/heuristics.cmake`, driver
`TestUserHeuristics.cpp`) run each solve in a child process and check what the heuristics
observed and the log: registration order and slots, the node, separation-round and
end-of-root call points, node verdicts and re-arming, the per-call cap and `should_stop`,
failure isolation, accepted, rejected and invalid submissions, the dual completion of
`submit_primal` and its deadline, `follower_response` against an independently solved
follower LP, the certification limits in both modes (`flood`, `flooddet`), the node budget
and cadence, the load independence of the deterministic services (`det`), and runs with the
built-in root heuristics off (`*_nobuiltin`).


# Heuristics report

The solving report carries what a heuristic budget per solve has to be judged
against. At default verbosity it adds one row, `Work`: the solve's own work W
at the end of the solve and of the first root evaluation, in effort seconds
([determinism.md](determinism.md), "The solve's own work"). Under `-V` the
parts of W follow, and at the end of the report one Heuristics table
(rndgraph-80_3-3-3_002, `-r lp-lp -t 300 -j 1 -V`,
a network with exact strong-duality rows, where the stock heuristics run):

```
  Work               18.852 effort-s (root 0.548)
                     18.131 joint LP, 0.000 face, 0.000 clean-up, 0.000 completion
                     0.721 probe, 0.000 SD root, 0.000 root race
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

One row per engine, cumulative over the solve, in the order the rows first ran:
the bilevel engines (`HeuristicResults::tally_run`, booked where each engine
records its root-table row) and then the engines the MIP solver runs itself
(`MipCounters::bookHeuristicRun`). The columns:

- `calls`: runs. A call its budget refused is not a run; it counts under `skipped`.
- `pt0`: runs that started with a point in hand (`RoundPoints::point_in_hand`:
  the best point within `kHeuristicPointGap` = 0.5 (`MipHeuristicHook.h`) of the
  dual bound of the run's own call, relative to max(1, |best|)). In a root pass
  the best point is over the tree's incumbent and the pass's candidates
  (`have_point`); outside a pass it is the tree's incumbent, and at a node the
  bound is the tree's global dual bound the node call publishes.
- `found`: runs that produced a point; `acc`: runs whose point the acceptance
  gate took when it was offered (the injected root candidate, a node PADM point,
  a CLNS or overlay incumbent). `acc` counts runs, while "incumbents by source"
  below counts improvements of the incumbent: a CLNS run publishes through
  `addIncumbent` and can improve it several times, so `N 2` there next to
  `acc 1` on a CLNS row is consistent.
- `effort-s` (under `BEERS_DETERMINISTIC`, the default) or `budget-s` (in wall
  mode): what the engine charges its account, in the account's unit -- effort
  seconds (`BEERS_TICKS_PER_SEC` work units each: the completion's and the
  polish's LP work on the auxiliary-LP clock, PADM's block measure, DVS's and
  CLNS's work models, the user heuristics' accounts, the stock heuristics'
  sub-MIP and LP prices) in deterministic mode,
  the wall seconds its budget is charged in wall mode. An engine that charges
  no account books what it would charge. `-` where the engine books nothing.
- `wall-s`: wall seconds.
- the stop reasons: `own` (the engine's own end: converged, dry, found, the
  penalty stall, an exception), `allowance` (the ledger account its cap came
  from), `cap` (its own per-call cap: the
  polish's 5.43, DVS's per-call cap, CLNS's ladder budget or node limit, a user
  heuristic's `time_cap`, a stock call whose sub-MIPs used up its cap of
  1),
  `clamp` (a PADM block solve or the overlay's clean-up LP cut at its tick
  clamp), `probe` (PADM's progress probe), `deadline` (the `-t` wall, or for the
  uncapped completion a work stop at the effort the whole limit had left),
  `skipped` (the engine was due and a budget refused it: the ledger's
  admission below the engine's floor, the root chain's deadline stop).
- `charges`: the account the engine draws, passed by the engine itself with
  each run (`tally_run`, `bookHeuristicRun`): `ledger`, `user ledger` or
  `none`. The stock rows add their LP iterations (`LP it.`: what a stock
  call added to the heuristic LP count).
- For the stock heuristics, `found` and `acc` are a call during which a
  stock source improved the incumbent ("Stock heuristics" above).

Below the rows: the final incumbent's tree-table letter and the row credited
with it, "by letter and objective". The rule is an approximation: the first
row of that letter whose best accepted objective equals the final objective
(relative 1e-6), and nobody when no row matches. It cannot tell two engines of
one letter apart that accepted the same objective, and a point whose
objective moves between the engine and the final report (an offset after a
restart) is credited to nobody. Then the improving incumbents by letter, and
one line per ledger: P and N at the end of the root and of the solve, the
check that the rows charging it add up to what it was charged (P part + N
part), in its units in both modes, and the root's N spend above N that the
tree forgives (left = max(0, allowance - spent + forgiven)).

What the engines do not book, reported as such and not modelled here:

- The root lambda overlay charges no account: its row shows the LP work of its
  clean-up and repair LPs, marked "not booked".
- A lane's stall rescue is inside its lane row (the serial runs' rescue has
  its own row).

# Root and node heuristics: design and measurements

## `mip-lp` heuristics

Under the internal `-r mip-lp` (`BEERS_ALLOW_MIP_LP=1`) the follower is continuous too, so the
two models differ only in the leader columns `mip-lp` keeps integer. The built-in and user
heuristics run in both relaxations. Each engine keeps the integer columns
integral itself:

- **Completion (greedy).** It fixes a leader point and solves the follower LP. Both of its
  seeds, the supplied LP point and the HPR fallback point, round every integer leader column to
  the nearest integer and clamp to the box (`BilevelGreedy::leader_seed`); the follower response
  at an integral leader is checked against the leader rows.
- **Rounding (the polish).** It fixes the pair sides of a candidate and every integer column at
  its rounded value, then solves the KKT LP under the leader objective, as for the binarized
  linking columns of the exact strong-duality rows.
- **Dual vertex search.** The walk moves on the follower's dual polyhedron, which does not read
  the leader. Each run fixes every integer column of the KKT model at the start point's value
  rounded into its box (`DualVertexSearch::fix_integers`; a seeded start is an incumbent and
  integral already), so every pinned LP optimum is integral there. The `-V` line of a call
  ends in `int_fixed=<n>`.
- **PADM.** The first block keeps the integrality of the certified integer primal columns, the
  integer leader included, so it is a MIP. Such a block solve is bounded deterministically: the
  run's tick clamp is the MIP's LP iteration limit (the clamp over the charge per iteration
  below), which caps every simplex solve of the MIP at the iterations left, and a MIP interrupt
  callback reads its work at the MIP solver's limit checks; the work is booked into the run's
  budget (`mip_solve_work` in
  `beers/util/det_effort.hpp`: the larger of the MIP's joint-LP work and a charge per LP iteration of
  max(42 000, 1.26 x block nonzeros) ticks). The charge is fitted, not modelled: on ten instances
  of 2 000 to 1 454 686 block nonzeros the wall time per LP iteration of a block solve was
  0.8e-4 to 3.4e-4 s up to about 55 000 nonzeros and grew with the size above (1.3e-3 s at
  189 338, 4.7e-3 s at 1 454 686); max(2e-4 s, 6e-9 s x nonzeros) lies within 0.4x to 2.6x of
  the wall time on all ten, while the joint LP's own work read only 0.03 to 0.34 of it. The
  constants are a fit tied to the LP engine, the MIP solver's internals and the machine that
  measured them; see [determinism.md](determinism.md), "Calibration". A block
  solve does only what the callback can
  stop and the charge counts: it runs without sub-MIPs (RINS, RENS, the root reduced-cost
  heuristic) and without feasibility jump, all four switched off in the block
  (`padm_block.cpp`; the feasibility-jump option defaults to on, and on the main model the
  heuristic returns at once because the model has complementarity pairs), whose limit checks do not call back
  (exp-1-500-5-5_0_100: 6.4 of 7.3 s of a one-node block solve in 85 sub-MIP calls), and its
  presolve runs without probing and solution enumeration. Both start with clique extraction
  (`Presolver::prepareProbing`, `HighsCliqueTable::extractCliques`), which checks neither the
  time limit nor a work limit: on bab6_0_100 (57 120 binary leader columns) one block presolve
  sat 51 s in it, every stack sample inside `extractCliques`, and the solve ended 44 s past
  `-t`. Without it that block solve takes 2.5 s and stops at the clamp, and the run ends at
  `-t`. Separation inside a block is charged through its LP iterations only.
- **User heuristics.** The candidate layout is the same in both relaxations; see
  [Coexistence](#coexistence).

Every candidate ends in the MIP's acceptance (`trySolution`), which checks integrality on the
full KKT vector after the integrality pre-gate of `inject_best`. Under `-V` the solve prints
`[heuristics] enabled under mip-lp: <n> integer leader columns`.

**Measured.** `-r mip-lp -j 1 -t 120`, seed 0, a stratified panel of
63 instances with integer leader columns (interKP 8, xuLarge 5, OR 6, K50xx 4, general 5, weish 2,
rndgraph 4, tree 2, 2AP05 4, bmilplib 3, interdiction 2, miblp 2, MIPLIB-derived 16): a gate that
switches completion, rounding, root and node PADM, DVS, the heuristic hook and the user
heuristics off under `mip-lp` whenever the leader has integer columns (ca24b79f70) against the
heuristics on. The gate, PADM and all-engine arms of an instance ran at the same time on three cores of an otherwise idle
machine, on the final build; the completion and dual vertex search arms (the other engines'
controls off) come from a first campaign whose runs shared the machine with up to two more of
these runs, so their times are coarser.

| arm | solved | time (sgm, shift 1) | root incumbent | mean root primal gap | engine time (s, all runs) |
|---|---|---|---|---|---|
| gate (heuristics off) | 32 | 1.000 | 26 | 0.570 | -- |
| completion (first campaign) | 33 | 0.930 | 39 | 0.380 | 6.1 |
| completion + polish (first campaign) | 33 | 0.929 | 39 | 0.380 | 6.3 |
| dual vertex search (first campaign) | 34 | 0.935 | 46 | 0.340 | 28.5 |
| PADM (root and node) | 34 | 0.953 | 47 | 0.208 | 214.8 |
| all | 34 | 0.952 | 53 | 0.177 | 240.1 |

The root primal gap is |root incumbent - best known| / max(|.|), 1 without a root incumbent. The
two instances that only the arms with heuristics solve are general20-30-20-20-20-8 (101 s) and
biella1_0_100 (1.1 s); xuLarge1000-1 solved at 118 s in the first campaign and is at the limit
in the paired run, so it is not counted. No run of any arm reports an optimum that differs from
another arm's by more than the gap tolerance, and no Optimal/Infeasible disagreement. On the 29
instances no arm solves, the incumbent at the limit with all engines on is better on 10, worse on
4 (OR5x500-0.25_2.dat-100 by 0.13 %, cap6000-0.900000 by 0.005 %, xuLarge1000-10 -88.84 against
-96, xuLarge1000-3 -94.78 against -99), equal or absent on 15; in the first campaign two other
"worse" cases (eil33-2_0_100, cap6000) were machine load, the paired runs show eil33-2 equal.
On xuLarge1000-10 the root-LP dual vertex search point triggers the first pair restart at node 0
(columns 2454 -> 1654) where the gate arm restarts at node 505 (-> 1475); the restart sequences
differ and the gate arm's -96 is never found. neos-950242_50_50 (`-t 300`; no incumbent in 300 s
with the gate):
root PADM finds the optimum 24 in 0.7 s and the run is Optimal in 1.7 s; neos-950242_0_100 stays
without an incumbent.

**Where an incumbent does not help under `mip-lp`.** Measured with every heuristic off under
`-r mip-lp` whenever the leader has integer columns (434 instances, `-r mip-lp -t 300 -j 1`,
build 86aacff8c0, against a matched `lp-lp` reference): 213 runs end unsolved; 63 of them run
the tree without an incumbent and 8 find the first one after 150 s. An incumbent would not close
them. The 38 instances without integer leader columns, where the `mip-lp` model is the `lp-lp`
model, are a natural experiment: `lp-lp` with heuristics solves the same 19 as `mip-lp` without
them. 60 of the 63 incumbent-less runs are MIPLIB-derived leaders with thousands of binaries, and
for 9 of them the `lp-lp` optimum already lies above the run's dual bound. The 129 runs with an
early incumbent and a large gap sit in families `lp-lp` solves outright: the blocker there is the
tree that leader integrality adds, not the heuristics. On the incumbent-less runs, `lp-lp`'s first
incumbent comes from completion in 22, PADM in 15 and dual vertex search in 9.

What PADM costs with MIP blocks, measured with budgets sized for LP blocks (the root run without
an incumbent got a no-point cap of 45 effort seconds at `-t 120`, node PADM a clamp of 5x its
remaining budget without an incumbent). Under `mip-lp` root PADM without an incumbent spent the
cap on about 30 first-block MIP solves of 1-2 s each, which the work charge counts close to their
wall time (32.6 effort seconds for 37 s on bmilplib_360_4); gate -> PADM arm: bmilplib_210_2 2.5 -> 13.6 s,
bmilplib_310_10 3.2 -> 20.7 s, bmilplib_360_4 20.2 -> 65.7 s, where the gate arm's tree finds the
incumbent quickly; on the bmilplib instances 67-92 % of the run is PADM. Over the 65
all-engine runs (the panel and both neos-950242) PADM takes 9.0 % of the run time. The solver
has no margins sized for LP blocks; see [PADM with MIP blocks](#padm-with-mip-blocks). Its gains are the root incumbents (47 against
26), the generalized-interdiction family (general20-20-10-20-20-3 32.5 -> 3.8 s,
general20-30-20-20-20-8 solved) and neos-950242_50_50. No run of the PADM or all-engine arms
ends more than 2 s past `-t`; bab2_0_100 ends 98-102 s past it in all three arms, the gate arm
included, outside the heuristics. A rule "skip a first-block solve whose quadratic size
estimate exceeds the clamp" leaves PADM without its MIP block on 15 of the 63 instances and on
both neos-950242; PADM has no such rule.

The dual vertex search from a fractional start (the root-LP and no-point lanes) fixes the integer
columns at rounded values: in 14 of 21 such runs on the panel that broke a row without a dual
column (`int_row_viol` > 0), and 13 of those 14 found nothing, for 16.8 s of the panel's DVS time;
of the 7 runs whose rounded start broke no row, 6 found a point. A check that skips the walk on
a broken row would save that time and lose one point; it is not built. tree-50_1-5-5_007
(1.6 s with the heuristics against 0.6 s with the gate): with PADM's root point (28) the root's
stock sub-MIP finds 25 where the gate arm's finds the optimum 24, which the tree then reaches only at node 297. The polish never improved a root point
under `mip-lp` (about 25 runs): with the integer leader columns fixed at the candidate's values it
re-optimizes only the follower's face and the continuous leader columns, and the completion's
point is already the follower's response there, so it measured neutral at negligible cost and
runs as under `lp-lp`. interKP on a three-seed same-binary panel (8 instances, seeds 0-2, first
campaign): 12 of 24 solved in both arms, time 0.911.

Under `-r lp-lp` a model without integer columns has the same tree with and without the
heuristics on integer leaders: every solved vendored test instance outside the gated networks
keeps status, nodes and objective against 5ad81a86d6 (time-limited runs differ in the nodes
reached). The trees of models with binarized linking columns differ: their exact strong-duality
rows make PADM's first block a MIP, which runs without sub-MIPs, probing and enumeration and
under the work charge, and the dual vertex search walks on them (2.2 s on the 72 gated networks
in total, the seeded walk pivoting until its dry window, without an improvement). On the 72
gated networks (`tree-*`, `rndgraph-*`, `-r lp-lp -t 120`) all 72 stay solved with the same
optima, and 46 have other node counts; time 0.965 against 5ad81a86d6 (0.947 in a second run).

A whole-model sub-MIP under a cutoff guess between the dual bound and the incumbent is a
measured negative ([measured_negatives.md](measured_negatives.md)).


## Effective KKT bounds for every heuristic LP; greedy dual selection

The heuristics build their LPs in the ORIGINAL KKT space, which knows
nothing presolve proved.  At the first hook call of a solve, the MIP
core maps the presolved column boxes back to every original column through
the affine postsolve map (`BranchAndBoundData::computeEffectiveOrigBounds`)
and publishes them (`HighsCallbackOutput::effective_col_lower/upper`) while
complementarity pairs are alive; `KktHeuristics::adopt_effective_bounds`
intersects them with `model_`'s bounds once.  PADM (both blocks), DVS (plp_,
dlp_, elp_), greedy (leader box, follower LP, HPR seed model) and the rounding
polish build from that EFFECTIVE box.

* Only FORCED recoveries become pins: removedFixedCol and the equality
  substitutions.  A CHOSEN fixing (fixedColAtLower/Upper/Zero -- e.g. a
  retired pair's mu, emptied of its row and fixed at 0 by cost sign) is NOT a
  bound of the original feasible set and keeps the original bound.  Getting
  this wrong produced 12795 false dual pins on sing44_0_100, violated by up to
  3.1e5 by gate-accepted points. An expression composed from a chosen column is
  chosen too (`AffinePrimalMap::Expr::chosen`), and so is a column with an
  optimality-based fixing the postsolve stack records (`markOptimalityFix`, the
  C5 release's λ := 0). A forcing row's fixings are recorded like chosen ones
  and lose their pins: conservative, nothing measurable is lost. Bounds
  propagated from an optimality-based fixing, including parallel-column
  dominance fixings of non-members, and implied-integer rounding are still
  published; every candidate is re-certified, so they can cost a heuristic a
  point but never a wrong answer (the comment above
  `BranchAndBoundData::computeEffectiveOrigBounds`).
* Greedy ships its own follower LP's reduced costs as KKT duals.  With the
  effective follower bounds in that LP those reduced costs can leave the
  effective dual box, so `BilevelGreedy::finish_duals` checks them (beyond the
  gate's own tolerance) and `select_duals` solves the dual LP of the ORIGINAL
  follower LP at the candidate's leader over the effective dual box --
  complementarity-restricted, zero objective, guarded by an exact value check
  against the follower LP's optimum.  Any follower-optimal y and any optimal
  dual are complementary, so the selected dual ships with LP1's y.  Measured
  on espresso: 4 candidates violate, 3 selected, 1 numerical fallback
  (atlanta-ip, 2.3e-5), 0.25 s of selection LPs in total.
* The M_v caveat below still binds: the effective box intersects with
  `model_`'s bounds, which may carry the optimality-valid M_v; every
  heuristic output stays a candidate that the gate re-certifies.

## Injection acceptance: the verdict, not the receipt

`CandidateInjector::inject_best` (`beers/core/candidate_injector.cpp`) and `RootHeuristicPass::heur_proves_optimal` (`beers/core/root_heuristic_pass.cpp`) act on the verdict.
`setSolution` only RECORDS a point. The verdict -- `solutionFeasible`, then
`repairAtFixedPrimal` if only the dual block is wrong, then `addIncumbent` --
runs in `BranchAndBoundData` AFTER the callback has returned, with no
signal back. Reading `setSolution`'s `kOk` as "accepted" costs two things:

* `inject_best` stops at the first candidate it offered. If that one is
  later discarded, the single injection is spent and every better candidate
  behind it is lost -- and the report table's `*` claims it was used.
* `heur_proves_optimal` short-circuits the remaining root heuristics on a
  candidate that merely REPORTED an objective at the root dual bound. On
  `biella1_0_100` the "(root bound attained: remaining root heuristics
  skipped)" line printed immediately before the rejection warning for that
  very point: PADM, the greedy sweep and the polish were abandoned for a
  point that was then thrown away.

So the callback asks for the verdict: `HighsCallbackInput::trySolution` -- the solver installs a certification
hook for the duration of a user-solution query, so the callback can put a
candidate to the REAL gate while it can still act on the answer. A rejected
point is disarmed and costs nothing; the next candidate still gets its turn.
The verdict covers certification (feasibility + dual re-derivation); the
incumbent gate still runs afterwards and may decline a certified point for
not improving, which no later candidate could fix anyway.

What the fix deliberately does NOT do is PREDICT the answer by checking the
candidate's bounds and rows here. That would discard exactly the candidates
`repairAtFixedPrimal` exists to rescue: a heuristic that solves the follower
on its own returns whichever dual basis its LP landed on, which need not
respect this model's dual-side pins, and is accepted after re-derivation.
The two gates that ARE applied up front -- integrality and the `lin_sd`
exactness check -- are primal, out of any repair's reach.

Measured (receipt -> verdict; `BEERS_DETERMINISTIC=1`, sequential, pinned binary + .so):

* `biella1_0_100`: reading the receipt skipped padm/greedy-sweep/round-cand
  and starred a `greedy-root` point the gate then rejected. With the verdict
  the rejection is seen first, the short-circuit does not fire, all five
  lanes run, and no lane is starred -- because none was taken. Same optimum,
  same 489 nodes, 7.3 s -> 8.1 s (the cost of the work the receipt skipped
  for nothing).
* `tree-50_1-5-5_007` with PADM's 2nd block left free-ranged (a
  measurement setting; the solver always applies the block's dual bounds),
  so PADM's duals violate the model and the closure guard refuses the
  repair: the receipt starred the rejected `padm-root` 30.0 and stopped.
  With the verdict `padm-root` is rejected and `round-relax` 49.0 is
  offered and certified -- the second candidate gets the turn a burned slot
  denies it. Same optimum 24, same 547 nodes.
* Exposure is small by design: on the 434-instance curated set only
  `biella1_0_100` produces a user-solution rejection at all, the repair having
  absorbed the rest. This is graceful degradation for a bug class that has
  bitten four times, not throughput.
