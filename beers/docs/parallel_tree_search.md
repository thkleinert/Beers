# Parallel tree search

Code keeps the contracts; this file keeps the why.

## The asynchronous loop (pair models)

Engaged at `-j N >= 2` (option `bilevel_parallel_tree`, on by default) on a
model with complementarity pairs, with or without integer columns; models
whose presolved form has no pairs keep upstream's barrier loop (the exact
strong-duality rows keep the pairs, so the models they binarize run the
asynchronous tree too; a bilevel model reaches the barrier loop only when
the presolve resolves every pair and integer columns remain).  The option
sets the HiGHS option `parallel=on`, which `BranchAndBound::getMaxNumWorkers()`
requires besides two or more threads; `-j N` alone sets `threads` only.  Code: `TreeSearchDriver::run` (`beers/bnb/TreeSearchDriver.cpp`:
workers, per-node steps, sync primitives, restart vote and the barrier loop;
the driver hands a pair model's tree to the async loop, the class
`AsyncTreeSearch` in `beers/bnb/AsyncTreeSearch.cpp`, whose header states
which thread uses each of its members; `BranchAndBound::run` only
constructs the driver), plus `async_limits_.upper_` / `async_limits_.publish` in
`BranchAndBoundData`, the publish in `TreeWorker::addIncumbent`, and the
`min` in `NodeSearch::getUpperLimit` / `getOptimalityLimit`.

**What is shared, and how often.**

| tier | what | mechanism |
|---|---|---|
| every node, lock-free | the incumbent OBJECTIVE (upper limit, optimality limit) | the accepting worker CAS-mins two atomics the moment its `addIncumbent` accepts a point that `complementarityFeasible` (the serial acceptance's test) also passes. One worker at a time judges a point (`async_limits_.offer_mutex_`), against the best incumbent any worker took (`async_limits_.incumbent_`), so a gain that is only tolerance-sized against another worker's newer incumbent moves no limit ([heuristics.md](heuristics.md), "Persistent certification repair LP"); every worker's `getUpperLimit()` returns the min of its own copy and the atomic. Inside one `NodeSearch::evaluateNode` the atomics are read once, at its start: the node's solve cutoff, prunes, reduced-cost step and conflicts see one limit, and a publication during the evaluation reaches the worker's next node; the worker's own copy stays live, so its own incumbent tightens the rest of the evaluation at once. At every sync the atomics and all worker copies are re-based from mipdata's accepted limits (`rebaseWorkerLimits`), which also covers the restart offset re-basing |
| on demand | open nodes | each worker has a LIVE queue (`worker.nodequeue`, written by `NodeSearch` during a plunge, owner-only) and a PUBLIC queue it drains into at every plunge end; refill from the own public queue by estimate, every `bilevel_best_bound_node_interval` refills the node with the smallest lower bound over ALL public queues, idle workers steal the best-bound node of the fullest public queue.  ONE mutex for all public-queue traffic and the idle count -- a few operations per 100-node plunge |
| at a pause (rare) | the solutions themselves (`BranchAndBoundData::syncSolutions`: serial `addIncumbent`, broadcast, root reduced-cost tightenings; first the points a worker took, in the order of falling objectives in which they were taken, so that each meets the incumbent it was judged against, then the points that need the repair LP), cut pools, pseudocosts, worker global-domain copies (`syncGlobalDomain` up, `resetGlobalDomain` down), bounding of every public queue against the new cutoff, display, limits, the bilevel node-heuristic hook on the node points deferred since the last pause | triggered by a buffered solution or a 5 s heartbeat; workers park at their next plunge end, the main thread (worker 0) does the serial work with the parallel lock off, then releases them |
| never | conflict clauses (analysis is disabled on pair models, the pool is empty), λ-cleanup state, node estimates, reliability counters, subroot solution, dual proofs under row-active pins (subtree-valid), any private tightening of a worker's global-domain copy | -- |

**Node relaxations.** Every worker's search owns its node relaxation
([node_relaxation.md](node_relaxation.md)). A new worker clones the master's, and when the
tree goes parallel the master's recreated search clones its old one; the default's clone is
a fresh wrap of the worker's LP copy with a fresh λ-cleanup worker, so no LP is shared.

**Soundness invariant.** Every fact in a worker's global-domain copy is
globally cutoff-valid: copies receive only the master's changes (at a pause)
and propagation over globally valid cuts.  A queued node is bounds plus
branch marks *relative to the donor's copy*; installed against a copy that
differs by such facts it decodes to a subproblem that is larger or smaller
by a region containing no improving solution -- wasted work at worst, never
a lost optimum.  Pauses re-equalise the copies.  Next to the SD capacity
cut, whose bound holds only at a representative follower dual, the same
invariant carries over: every channel between workers is listed and proven
in [sd_capacity_bound.md](sd_capacity_bound.md#the-parallel-tree-next-to-the-capacity-cut),
"The parallel tree next to the capacity cut".

**Frontier gate.** The workers spawn only once the serial search has
opened 8 nodes per thread; until then the
run IS the `-j 1` run.  Without it, trees the serial search closes in
100-400 nodes by finding one incumbent early grew 1.6-2.7x under four
workers diving elsewhere (xuLarge1000-1: 4.6 s serial, 6.1 s without the
gate).  With it xu1000
stays serial (100 nodes, 1.05x) and the wide trees arm within their first
plunges (kp500 at node 223 of 9800, enigma at 307 of 35k).  Gated sweep,
same binary and identical root as `-j 1`, B&B seconds, medians over 4
seeds (2 at `-j 2`): kp500 7.15 / 3.85 / 2.42 (2.96x), assig 1.85 / 0.94 /
0.59 (3.14x), enigma 4.18 / 2.81 / 1.43 (2.94x), or10x250 32.9 / 16.9 /
9.93 (3.31x), air04 5.74 / 5.38 / 4.22 (1.36x, erratic across seeds),
xu1000 4.62 / 4.32 / 4.41 (1.05x); or30x250 at 120 s 3.2x the nodes, dual
bound 61747 at `-j 1` and 64202 at `-j 4`.

A lower threshold is neutral over the benchmark set and costs memory,
because every worker holds a copy of the LP.  One open node per thread
against eight, `-j 4`, one seed:

| cells | time | peak memory |
|---|---|---|
| all, `-r lp-lp` (364) | 0.98 | 1.04 |
| all, `-r mip-lp` (289) | 1.00 | 1.03 |
| parallel only with the lower threshold, `-r lp-lp` (54) | 0.91 | 1.30 |
| parallel only with the lower threshold, `-r mip-lp` (15) | 0.83 | 1.40 |

It helps narrow trees with expensive nodes: neos-4722843-widden_0_100 takes
0.69 and _50_50 0.67 of the time (eight seeds each), with 10 to 12 GB
instead of 5 GB.  It costs time where the earlier start grows the tree:
general20-20-10-20-20-8 takes 1.38 (eight seeds) and general20-30-20-20-20-9
1.20 (five seeds) under `-r mip-lp`.

**Frontier-dependent operations are forbidden on the global queue.**
`NodeQueue::pruneInfeasibleNodes` lifts a column bound into the
global domain when every queued node shares it -- valid only over the
complete frontier, which in this mode lives in the per-worker public
queues.  Called at a pause on the leftover global queue (with the root
probe running in the background and its results applied at the pause), it
lifted `col 261 ub := 0.044` against an optimal value of 1 on
OR10x250-0.50_1.dat-50: wrong optima on three instances, found by the
DebugSolution assert build with the serial optimum as debug solution.
Anything that reasons over "all open nodes" must aggregate over the public
queues or not run at all in this mode.

**Memory accounting of the frontier.**  The open nodes of
this loop live in the workers' live and public queues, which the main queue's
accounting does not see.  For the loop's duration every worker queue is
attached to one shared tally in `BranchAndBoundData`
(`NodeQueue::SharedTally`): after each change a queue adds the change of
its storage estimate and of its footprint to the tally, one relaxed atomic add
each, by the thread that owns the queue at that moment (the worker for its
live queue, the holder of the public-queue mutex for a public queue).  The
tree memory limit (`bilevel_max_tree_memory`) adds the tally to the main queue's
estimate: `NodeSearch::checkLocalLimits` compares the tally plus the LP
solver state recounted at the last pause with the limit, a worker that sees
it reached latches the stop and leaves at its next limit check, and
`memoryStop` on the main thread then sets `Memory limit reached` and prints
the one-thread warning, also when the stacks the workers dropped at the stop
brought the estimate back below the limit.  The free-memory floor
(`bilevel_min_free_memory`) is tested by every worker at each pass of its loop,
after each plunge and at each idle poll
(`BranchAndBoundData::freeMemoryFloorReached`): worker 0 runs the pauses,
where `memoryStop` tests it.  A worker that sees available memory below the
floor latches the reading and stops the tree; `memoryStop` then sets the
status and prints the warning.  One reading per 0.25 s of
solve time over all callers (a compare-exchange on the next reading time
picks the reader); between readings a test is one clock read.  At a limit
stop the frontier
stays in the public queues; the solving report's `Open nodes` line adds their
footprint (and the dropped stacks as nodes without storage) to the main
queue's, and its peak is the largest tally seen.  The handed-over nodes are
stored unshared (`NodeQueue::emplaceNode` gives each public node a
parentless chain of its whole reduced stack), so per open node they hold
several times what the one-thread queue holds on a deep pair tree.

**Termination** is exact: a worker that finds nothing to pop or steal marks
itself idle under the same mutex; when every worker inside the loop is idle
and every public queue is empty the tree is exhausted (nothing can be pushed
by an idle worker).  The count is of the workers that have entered the loop,
not of `k`: workers 1..k-1 are scheduler tasks, and the main thread runs
worker 0 instead of joining them, so a task the scheduler never hands to a
thread stays queued until the final `taskWait`.  HiGHS hands a pushed task to
an idle thread only if the push finds that thread on the sleeper stack; a
thread that is not on it yet (just started, or between its last failed steal
and going to sleep) misses the push and then sleeps with the task still
queued, and nothing but a later push or the spawner's own sync delivers
it.  Waiting for all `k` let such a run, under CPU oversubscription, poll
with the tree finished until its time limit.  A worker that has
not entered holds no node; one that enters after the stop leaves at once.  A
stop request (time limit, infeasible domain) makes workers leave at their
next plunge end; the pause waits for `parked >= running`, which also counts
only entered workers.

**Worker start.**  The loop makes that later push itself:
until every spawned worker has entered, worker 0 pushes an empty task at the
top of each pass of its loop (once per plunge, or per 200 µs poll while it
is idle) and joins it at once.  The push hands the oldest queued task -- a
worker task, since the empty task is the newest -- to every thread on the
sleeper stack by then.  A thread that missed the spawn's push therefore
picks its worker up within one worker-0 plunge of going to sleep; without
this, worker 0 ran the whole tree alone (`steals=0`, `w1=0s` in the `-V`
lines) in about 1 % of two-thread runs under threefold CPU
oversubscription (measured on a HiGHS 1.16 base; rarer on 1.15).  Only a tree that ends
before the thread goes to sleep, or a thread that is busy with another task
for the whole tree, still leaves a worker unstarted; the count of entered
workers keeps such a tree's end exact.  Once all workers have entered the
check is one atomic load per pass.

**Not in this mode:** determinism (who steals what depends on timing --
measure with several seeds; so does where a tree restart fires, next
paragraph and "Tree restarts in the asynchronous tree" below).  The heuristic
hook's node call point does not run inside a dive either: the points are
deferred to the next pause (next section).  Nor does the pure-pair
incumbent restart (`bilevel_pair_restarts`, serial tree only, its
single-worker pre-phase included; measured mixed here, measured_negatives.md),
so a pure-pair model never restarts in this mode.  A model with pairs and
integer columns restarts through the stock huge-tree vote and through the
incumbent trigger of `bilevel_mixed_pair_restarts`, checked in the
pre-phase and at each pause ("Tree restarts in the asynchronous tree"
below).

**The node-heuristic hook.**  The hook (node PADM,
user `kNode` heuristics) is main-thread-only: it reads and writes the shared
solver data, and its incumbents must enter through the serial `addIncumbent`.
With more than one worker every dive -- worker 0's included -- runs under the
parallel lock, in this loop and in the barrier loop.  The lock-off
main-thread calls (this loop's pause, the top of each barrier-loop round)
use the `BeforeDive` origin, which the dispatcher does not map to a hook
call point.  A node query that simply returns under the lock therefore
leaves the hook only the node points of the serial pre-phase, measured
without the deferral below: `enigma-0.500000` (no node warm-up, `-t 30`)
427 node calls at `-j 1`, 1 at `-j 2`; `rndgraph-80_3-3-3_002` (barrier
loop) 13 against 0.

The cadence (the node query frequency, `Highs::setMipNodeQueryFrequency`, every K-th evaluated open node)
counts the open nodes of ALL workers, as one tree.  A worker that hits it
under the lock copies its own node LP point and depth (a heuristic dive: its
own LP's column values; the serial search publishes the master LP's point
there, which differs only for a RENS/RINS dive on a copy of the LP)
into a queue in `BranchAndBoundData` (one mutex, taken once per K nodes,
after the copy), and the main thread replays the queue, newest first,
through the ordinary `Dive` origin (`runDeferredNodeQueries`): at every
pause of this loop, right after the buffered solutions (the hook's
objective cut is then the synced incumbent, and an incumbent it finds is
bounded into the public queues and broadcast in the same pause), and at the
top of every barrier-loop round.  The hook's own gates -- the
publication cadence, the heuristic ledger, backoff, dry streak, a user
heuristic's warm-up -- decide what runs, as at `-j 1`; a candidate is
certified and accepted serially.  Without a hook installed (a plain user
solution callback) the node query is skipped under the lock.

**Bound on the work per sync.**  Each replayed point costs a full
`undoPrimal` and a hook entry before the hook's gates can refuse it, and
every worker waits meanwhile.  So the queue keeps only the NEWEST 16 points
(`kMaxDeferredNodeQueries`; fewer when 16 would exceed 2^22 doubles,
`kMaxDeferredNodeDoubles`: one point above 4M columns); an arriving point
evicts the oldest, which is the stalest anyway.  One sync therefore replays
at most 16 points, and never more than the cadence hits since the previous
sync: per evaluated node the parallel path never makes more hook calls than
`-j 1`, and per sync at most 16 whatever the worker count or the pause
interval.  A queue of 1024 points let enigma-0.500000 `-j 4` at cadence 1
replay 15360 points in 15 full queues (a run under TSan).  Measured counts
with a queue of 1024 points and of 16:

| run (no node warm-up, `-j 4`) | node calls | replayed | syncs | largest replay of one sync | node-PADM runs |
|---|---|---|---|---|---|
| enigma-0.500000, cadence 1, `-t 30`: 1024 points | 1090 | 1024 | 1 pause | 1024 | 8 |
| same, 16 points | 82 | 16 | 1 | 16 | 8 |
| OR30x250-0.25_9.dat-0, `-t 60`: 1024 points | 441 | 438 | 8 pauses | ~55 on average | 10 |
| same, 16 points | 115 | 112 | 7 | 16 | 9 |

(Four runs at once on the reference machine, beside a build: counts, not timings.  The
OR30x250 runs found 4 and 2 improving incumbents through node PADM; one run
each, so that difference is not a measurement.)

**What is never replayed.**  Points still queued when the tree ends: the
async loop's last pause interval, and in the barrier loop the points of the
last round before the loop exits (a limit, or the queue running empty).
A limit reached during a replay ends it (`discarded`), and a restart
discards the queue (other column space).  `-V` prints `[node-hook] deferred
node points: buffered= evicted= replayed= discarded= unreplayed= syncs=
max-per-sync=` (`buffered` = the sum of the other four); ctest
`beers_node_hook_parallel_async`.

*The barrier loop's replay.*  The loop is chosen from the pairs of the
PRESOLVED model (`TreeSearchDriver`), and the hook is installed whether or
not pairs remain.  A bilevel model that uses it needs all of: at least two
threads, a node heuristic installed, integer columns, and no pair left
after presolve (the exact strong-duality rows keep their pairs).  That is
a leader with integer columns over a lower level that the bilevel presolve
resolves completely.  The case uses a constructed model,
`synthetic/synth_barrier_mkp`: 70 binary leader columns in five correlated
knapsack rows over a follower without rows (a scan of the 434 curated
instances under `-r mip-lp`, 8 s each, found no pair-free presolved model
with a tree small enough for a test).  ctest
`beers_node_hook_parallel_barrier` runs it at `-j 2` with the root
heuristics off (root PADM's MIP first block is the whole leader problem
there and closes the root) under a 2000-node limit and requires the
barrier loop, at least three syncs and at least 32 replayed points, with
a `-j 1` control (measured: 6 syncs, 82 replayed).

What the hook sees: the node point of whichever worker hit the cadence, up
to one pause interval old (its node may have branched or been pruned since:
a warm start only).  The pauses come with a buffered worker solution or the
5 s wall heartbeat, so an asynchronous tree that ends before its first
pause replays nothing (2AP05-6 at `-j 2`: 207 points deferred, 0
replayed).  Kept as a known limit: an earlier replay needs a pause the
tree does not otherwise take.

Rejected: mapping `BeforeDive` to the node call point at the pause.  There
is no node LP point at a pause (the master LP holds worker 0's last
relaxation), it gives one call per pause instead of one per K nodes, and in
the barrier loop it would fire at every round top regardless of the
cadence.  Rejected: requesting a pause whenever points are queued.  It would
reproduce the serial latency but turn the rare pause into a per-K-nodes
barrier on every pair model with node PADM on (the default).  Rejected: running the hook on
the worker that hit the cadence -- not thread-safe against the shared data,
and its incumbents would bypass the serial acceptance.  Not done: asking
the hook whether it would act before paying the postsolve.  Its backoff
counts every published point, so a query would have to replicate (and
advance) the gate state of node PADM and of every user `kNode` heuristic;
the 16-point cap bounds the same work without a second copy of the gates.

**Tree restarts in the asynchronous tree.**  The
serial tree restarts through two triggers: the stock huge-tree vote
(`checkRestart`, after every round; only on models with integer columns,
since `restartAllowed()` is false on a pure-pair model) and the pure-pair
incumbent trigger (`pairIncumbentRestartDue`, `bilevel_pair_restarts`).

*Which restarts matter, per relaxation.*  Under `-r lp-lp` every
model with pairs is pure-pair, except a model the exact strong-duality
rows binarize, which keeps its pairs and is a model with integer columns
in the asynchronous tree: on a pure-pair model the stock vote and the root
restarts never fire, and the incumbent trigger is the only restart that
matters.  In a 434-instance `-j 1` run at 300 s it fired on 7 instances,
6 of them at the time limit (cmflsp50-24-8-8_0_100, drayage-25-23_0_100, mod010-0.500000,
nw04-0.100000, opm2-z10-s4_0_100, opm2-z7-s2_0_100), l152lav-0.500000 solved
in 228 s; a 40-instance sample at 60 s found it on 6 (eilB101_0_100 solved,
the others at the limit) and no other tree or root restart.  Enabling it in
the asynchronous tree measured mixed (measured_negatives.md), so it stays
off there.  Under `-r mip-lp` (pairs and integer columns) the
stock vote is what the serial tree solves with; an asynchronous tree
without it (`--parallel-tree`, 60 s) loses those solves: K5050W12.KNP 0.69 s at `-j 1` and unsolved at
`-j 2` / `-j 4`; OR30x100-0.75_4.dat-0 3.6 s and unsolved;
weish10.dat-100 1.4 s against 14.9 / 9.2 s; plusBCPIns_8_7_1 3.5 s against
21.1 / 11.3 s.

Design (`AsyncTreeSearch`, the asynchronous loop; only on a model
where `restartAllowed()` holds when the loop starts -- it never turns true
later -- so on a pure-pair model the loop is unchanged):

1. *Vote.*  Worker 0 (the main thread) casts the stock vote after each of
   its plunges, with the master worker as voter: its own statistics are
   flushed by then, and `mipdata`'s node, leaf and tree-weight totals
   (which every worker flushes at its plunge end under `stats_mx`) are read
   under the same lock.  The fixing rate is the one cached at the last
   pause: `percentageInactiveIntegers()` reads the master domain and the
   integer column set, which only a pause changes.  A vote weighs one per
   100 nodes of all workers since the previous vote: the serial tree votes
   about once per 100 nodes, and the huge-tree threshold grows with the leaf
   count (`10 + leaves / 1000` votes, times `1.5^restarts`), so at one vote
   per worker-0 plunge it fell behind by the worker count.  Measured with
   weight 1: plusBCPIns_8_7_1 `-j 4 --parallel-tree` restarted once and
   then ran 250k nodes without a second restart (the serial tree restarts 3
   times and solves in 3.5 s).
2. *Pause.*  A restart verdict asks for a pause.  The pause syncs as always
   (solutions, the hook's deferred points, pools, domains, bounding of the
   public queues, limits) and then casts the vote again with the same
   weight on the synced state: an incumbent the pause accepted can retract
   it.  Nothing restarts when a limit fired, the tree is exhausted or a
   worker abandoned nodes.
3. *Stop.*  A confirmed restart sets the stop flag before the parked
   workers are released, so they leave their loops without another plunge;
   worker 0 leaves after the pause.  `tg.taskWait()` joins them; from then
   on nothing touches worker state.  The buffered solutions are collected
   (`syncSolutions`, still in the old presolved space; the incumbent itself
   is kept in the original space), the public queues are cleared (the
   serial restart discards the global queue the same way), the open-node
   display override is reset, and `performRestart()` runs.
4. *Restart.*  `run()` returns true and `BranchAndBound::run` takes the
   existing path: root evaluation (root restarts included), a new driver,
   whose constructor destroys the old workers (`destroyOldWorkers`, as after
   a barrier-loop restart) and re-bases the lock-free incumbent limits, the
   serial pre-phase, the frontier gate, a new fan-out.
   `TreeSearchDriver::performRestart` switches the lock-free limits off
   (and to +inf) before the re-presolve, on every restart path: they are in
   the old presolved space, and nothing after the restart may prune against
   them before the next driver re-bases them.  The heuristic hook's deferred
   node points are discarded in `runSetup` (`discarded=` in the
   `[node-hook]` line); the heartbeat timer and every other piece of async
   state live in the loop's own scope.

*The incumbent trigger of a model with integer columns.*
Under `bilevel_mixed_pair_restarts` the asynchronous tree also restarts
through `pairIncumbentRestartDue`, checked against the incumbent and dual
bound at tree start, as in the serial tree.  It is checked in the
single-worker pre-phase, which runs the serial round loop, and at each
pause, after the stock vote.  At a pause it decides on the incumbent the
pause synced and the public queues bounded against it: when the
external-solution query after the bounding improves the incumbent, the
trigger waits for the next pause (a buffered solution or the 5 s heartbeat
brings one), so the restart never fires on a frontier that was not
bounded against the incumbent that fired it.  A trigger that fires sets the restart and stop
flags like a confirmed vote, and steps 3 and 4 follow.  Nothing fires
when a limit fired, the tree is exhausted or a worker abandoned nodes.
The trigger passes the stall flag that blocks the stock vote after a
byte-identical rebuild, so a model whose rebuilds came back unchanged
still restarts once the tree finds a far better incumbent (weish11.dat-50
under `-r mip-lp -j 4` otherwise stays on the weak model for millions of
nodes), provided the incumbent's cutoff decides something.  That check
runs at the pause on the main thread, with the other workers parked: one
complementarity probe pass on a copy of the global domain, whose column
decisions enter the master domain when the tree is kept (the workers'
copies are reset again before they resume), and a pass that proves the
incumbent optimal ends the tree like an infeasible domain
([restart_policy.md](restart_policy.md)).  Its log line says
`at a pause`.  Pure-pair models stay without it here (rejected list below).
ctest `beers_interKP-400-100-5-5_miplp_j4_incumbent_restart`.
`-V` marks a tree that ended in a restart: `[async-tree] workers=... restart`.
The restarts of the asynchronous tree leave the serial tree and the
barrier loop as they are: on 16 instances at `-j 1` (11 `-r lp-lp`, 5
`-r mip-lp`; restarts on 7 of them) status, bounds, nodes and LP
iterations are the same with and without them, and so are three
barrier-loop runs (one with 3 restarts).

Measured (the reference machine, one solver process at a time, 300 s limit, seeds 1-3;
median time in seconds over the 3 seeds, all solved unless marked;
without = the asynchronous tree without restarts, with = with them,
serial = the serial tree):

| instance (`-r mip-lp`) | `-j 2` without | `-j 2` with | `-j 2` serial | `-j 4` without | `-j 4` with | `-j 4` serial |
|---|---|---|---|---|---|---|
| K5050W12.KNP | 0/3 | 3.21 | 2.58 | 241 | 1.63 | 2.58 |
| OR30x100-0.75_4.dat-0 | 0/3 | 1.62 | 3.24 | 0/3 | 1.20 | 3.23 |
| weish10.dat-100 | 14.0 | 1.31 | 1.46 | 8.02 | 1.02 | 1.46 |
| plusBCPIns_8_7_1 | 18.3 | 2.20 | 32.0 | 9.01 | 8.88 | 32.1 |
| 2AP05-6 | 8.07 | 8.48 | 20.2 | 4.15 | 4.45 | 20.2 |
| general20-20-20-20-20-2 | 14.0 | 9.49 | 15.5 | 8.24 | 7.14 | 15.5 |
| hp1.dat-100 (no restart) | 0.89 | 0.63 | 0.86 | 0.48 | 0.49 | 0.86 |

The spread over seeds is wide (K5050W12 with restarts 1.0-10.4 s at `-j 2`, serial
1.5-37.5 s; plusBCPIns with restarts 1.8-17.9 s at `-j 2`, 1.6-11.4 s at `-j 4`).
Under `-r lp-lp` the stock vote is inert by construction (no vote on a
pure-pair model); the panel's 14 `-r lp-lp` instances measured the
pure-pair incumbent trigger in this loop instead (measured_negatives.md).

Rejected:
* *Votes from every worker* (the barrier loop's per-worker votes with its
  25% forcing rule): the vote state would be written from k threads, and the
  rule assumes voters that finished a round together.  One voter on the
  joint statistics needs no new shared state.
* *Voting at pauses only:* pauses come with solutions or the 5 s heartbeat,
  so a stalled tree (no incumbents, the case the vote exists for) would vote
  every 5 s instead of every 100 nodes.
* *Keeping the frontier across the restart:* a queued node is a domain
  change stack over the old presolved columns; the serial restart discards
  its tree for the same reason.
* *The pure-pair incumbent trigger in this loop* (its pre-phase and its
  pauses): measured mixed, measured_negatives.md.

ctest `beers_async_tree_restart_stock` (K5050W12.KNP, `-r mip-lp -j 2`,
the parallel tree by default: at least one asynchronous tree must end in a restart and
the run must find the `-j 1` optimum; control: `mip_allow_restart=false`
fans out and never restarts).  30 runs on the reference machine, 15 of them three at a
time: 30 passed, every run restarted the asynchronous tree at least twice.
ctest `beers_node_relaxation_seam_restart_parallel` runs the same instance
at two threads through the node-relaxation seam with every handicap of the
test-only relaxation (node_relaxation.md, section 8).

**Pairs with integer columns take the asynchronous tree, not the serial
one.**  A model with complementarity pairs AND integer columns (in
practice `-r mip-lp`) gets the asynchronous tree at `-j >= 2` like every
pair model; `--serial-tree` keeps the serial tree, `--parallel-tree` names
the default.  With the restarts above, the asynchronous tree beats the
serial tree on every measured instance where the two differ (table above:
the serial column), and on a 40-instance `-r mip-lp` sweep (`-j 4`, seeds
1-2, 60 s, one solver process at a time): 30 solved runs against 28 (bmilplib_360_4
twice in 36.7 s, unsolved at 60 s in the serial tree), every instance
solved by both no slower in the asynchronous tree (2AP05-22 3.2 against
13.3 s, general20-20-20-20-20-8 14.3 against 36.5 s, plusBCPIns_8_7_1 5.0
against 19.3 s, xuLarge500-4 33.4 against 49.1 s; equal on the instances
without restarts), and at the time limit a better or equal dual bound on
every instance except mine-90-10_0_100 (one seed each way) -- interKP-500-
100-4-3 5956 / 5964 against 4212 / 4212, general30-30-20-20-20-9 and
l152lav-0.500000 better on both seeds.

**Measured** (4 P-cores, `-j 4`, B&B seconds; serial = 4-seed campaign
median; barrier = the barrier loop on the same binary):

| instance | serial | barrier | async | async speedup |
|---|---|---|---|---|
| kp500 | 6.97 | 4.62 | 2.29 | 3.0x |
| enigma | 4.17 | 3.42 | 1.47 | 2.8x |
| assig | 1.81 | 1.67 | 0.45 | 4.0x |
| or10x250 | 31.8 | 23.0 | 8.24 | 3.9x |
| or30x250 (120 s) | 139k nodes, dual 62049 | 188k, 62626 | 458k, 64687 | 3.3x nodes |

Worker busy fraction 99.6-100% on or30x250 (barrier: 46%).  Hardware
ceiling from four concurrent serial solves: 3.4x / 3.8x / 4.0x.  A
per-queue best-bound cadence measured the same node rate and an or30x250
dual bound of 62427 instead of 64687 -- the global minimum sat unprocessed
in one queue.

## Speedup at 2 and 4 threads

Set: the 50 cells (7 `-r lp-lp`, 43 `-r mip-lp`) of the 434 benchmark
instances that one thread solves in 10 s or more, with at least 70 % of the
time in the tree and at least 1000 nodes, selected on seed 0.  Beers 1.1.0,
seeds 1-3, 600 s limit, one job per group of six cores with a shared L3
cache (EPYC 7413).  Geometric means of the per-run ratios to `-j 1`; a run
at the limit counts as 600 s.  Three `-r mip-lp` cells (sorrell3_0_100,
sorrell3_50_50, OR5x250-0.75_9.dat-100) have no pairs left when the tree
starts and run the barrier loop; all others run the asynchronous tree.
Nodes/s is nodes over branch-and-bound seconds and mostly reflects the
parallel search itself (a different tree also has nodes of a different
cost); solve time also contains the changed tree and everything outside the
tree.

| cells | nodes/s `-j 2` | nodes/s `-j 4` | solve time speedup `-j 2` | solve time speedup `-j 4` | nodes `-j 2` | nodes `-j 4` |
|---|---|---|---|---|---|---|
| all (50) | 1.77 | 3.14 | 1.48 | 2.41 | 1.15 | 1.19 |
| `-r lp-lp` (7) | 1.65 | 2.44 | 1.61 | 2.34 | 1.00 | 0.99 |
| `-r mip-lp` (43) | 1.79 | 3.27 | 1.46 | 2.43 | 1.17 | 1.23 |
| 50,000 nodes or more at `-j 1` (34) | 1.87 | 3.57 | 1.63 | 3.04 | 1.11 | 1.09 |
| fewer nodes (16) | 1.57 | 2.39 | 1.21 | 1.48 | 1.23 | 1.44 |

By family (`-r mip-lp` unless noted):

| family | nodes/s `-j 4` | solve time speedup `-j 4` | nodes `-j 4` |
|---|---|---|---|
| 2AP05 (7) | 3.75 | 3.19 | 1.15 |
| general (17) | 3.72 | 3.21 | 1.09 |
| plusBCP (2) | 3.66 | 4.06 | 0.89 |
| interKP (2) | 3.53 | 1.87 | 1.83 |
| xuLarge (5) | 2.92 | 1.50 | 1.14 |
| OR (2) | 2.63 | 2.74 | 0.90 |
| all `-r lp-lp` cells (7) | 2.44 | 2.34 | 0.99 |
| other, mostly MIPLIB-based (8) | 2.40 | 1.29 | 1.86 |

The two neos-4722843-widden cells (`-r lp-lp`) rarely open the 32 nodes that
the frontier gate asks for at `-j 4` and stay serial in most runs (nodes/s
1.10, solve time 0.93 at `-j 4`); the other five `-r lp-lp` cells reach 3.35
and 3.38.

Solve time gains less than nodes/s for two reasons.

* **The tree changes.**  Workers dive in several subtrees before the
  incumbent that would have pruned them exists, and restarts fire at other
  nodes than at `-j 1`.  A few cells carry most of it: the two
  lectsched-5-obj cells and neos-2746589-doon_0_100 take 3.2 to 5.5 times
  the nodes at `-j 4` and are slower than at `-j 1` (0.56, 0.59, 0.75) with
  2.4 to 2.9 times the nodes/s.  Without these three the smaller trees grow
  by 1.11, like the large ones (1.09), and their solve time speedup is 1.81
  instead of 1.48.  It can also go the other way: enigma-0.900000 and
  neos-686190_0_100 run 5.0 and 6.3 times as fast with 4.2 times the
  nodes/s.
* **Work outside the tree gains nothing on average.**  The chain of root
  heuristics is serial at every thread count.  In the measured runs the work
  outside the tree ran at 0.92 of its `-j 1` speed at `-j 4`, and at 0.97
  without xuLarge500-1, xuLarge500-2 and xuLarge800-6.  Beers 1.1.0 runs the
  extra PADM lanes of these three to the end of their own budget.  With the
  lanes limited to 1.1 times the chain's effort
  ([heuristics.md](heuristics.md#padm-twin-lanes)) their root heuristics take
  7-22 s instead of 38-63 s at `-j 4`, and the three solve in 0.71 of the
  time (geometric mean, seeds 0-2), so the xuLarge row above understates the
  speedup.

Runs at two or more threads do not repeat ([determinism.md](determinism.md),
"Current contract"); a run that has to repeat needs `-j 1`.

## Checking for data races (ThreadSanitizer)

A separate build directory, configured with the repository's sanitizer
switch (`RelWithDebInfo` adds `-fsanitize=thread,undefined`):

```bash
cmake -S . -B build-tsan -DCMAKE_BUILD_TYPE=RelWithDebInfo \
  -DCMAKE_CXX_FLAGS_RELWITHDEBINFO="-O1 -g" \
  -DCMAKE_C_FLAGS_RELWITHDEBINFO="-O1 -g" \
  -DDEBUG_MEMORY=Thread -DBUILD_BEERS=ON -DBUILD_TESTING=ON
cmake --build build-tsan -j 4
export TSAN_OPTIONS="suppressions=$PWD/beers/check/tsan.supp \
  log_path=/tmp/tsan halt_on_error=0 history_size=7 suppress_equal_addresses=0"
```

These runs, each at `-j 4`, cover the root LP race, the PADM
lanes, the asynchronous tree and its restarts:

```bash
C=<bobilib>/collection/interdiction
build-tsan/bin/beers-test-node-relaxation-seam child kkt default \
  $C/multidimensional-knapsack-interdiction/imkp/hp1.dat-100 mip-lp 4
build-tsan/bin/beers -r mip-lp -j 4 --parallel-tree \
  -i $C/generalized-interdiction/generalized/general20-20-20-20-20-8
build-tsan/bin/beers -r lp-lp -j 4 --parallel-tree \
  -i $C/knapsack-interdiction/cclw/interdiction40-2
build-tsan/bin/beers -r mip-lp -j 4 --parallel-tree \
  -i $C/knapsack-interdiction/inter-kp/K5050W12.KNP     # restarts the async tree
```

A clean run writes no `/tmp/tsan.<pid>` file; the exit code is 66 when
TSan reported anything.  `history_size=7` keeps the stack of the earlier
access (the default often prints "failed to restore the stack"), and
`suppress_equal_addresses=0` reports every reader of a raced variable, not
only the first.  `beers/check/tsan.supp` holds one toolchain false
positive with its evidence: UBSan's vptr check calls `pipe()` inside the
sanitizer runtime.  With it the four runs above report nothing.  In a `DEBUG_MEMORY=Thread` build `ctest -R beers_tsan_smoke`
runs the K5050W12.KNP command with the suppression file and a node limit
(`mip_max_nodes=8000`: the tree at `-j 4` has a long tail under the
sanitizer) through `beers/check/check_tsan_smoke.py`, with
`halt_on_error=1:exitcode=66`.  The test passes only if all three hold:
the exit code is 0 or 8 (8 = node limit, `Solution limit reached`), the
status line reads `Optimal` or `Solution limit reached`, and no line of
stdout or stderr names `ThreadSanitizer`; a failure names the conditions
that failed and prints the tail of both streams.  The script stops a run
itself after 570 s, below the test's timeout of 600 s, so that a hang
leaves its log too.  The script judges the run, not CTest pass and fail
expressions: a pass expression makes CTest ignore the exit code, so a run
that printed the status line and then left with a nonzero code (66 among
them) would pass.  `beers_tsan_smoke_selftest` checks the judge itself in every build, on
stand-in commands with canned logs (exit 66, SIGABRT, SIGSEGV, a report
on either stream, a missing status line).

Timed condition-variable waits go through `beers::util::condVarWaitFor`
(`beers/util/CondVarWait.h`), never `wait_for` directly: libstdc++
waits on `steady_clock` with `pthread_cond_clockwait`, which gcc 11's
libtsan does not intercept, so every such wait shows up as a "double lock"
of its mutex and a race on its predicate.  The helper waits on
`system_clock` (`pthread_cond_timedwait`, intercepted) in ThreadSanitizer
builds only; release builds call `wait_for` unchanged.


# Parallel tree search — notes on the MIP-layer code

## Sticky per-worker subtrees: measured out

Sticky per-worker queues (a worker keeps its own subtree, steals from the
global pool when idle, with a per-worker best-bound cadence) on top of the
barrier loop, measured with the parallel tree at `-j 4`, seeds 1-2: on
OR10x250-0.50_1.dat-50 the mode **livelocked** -- from 37 s on the node
counter climbed to 3.1M while LP iterations (174132), the open-node count
(522) and both bounds stayed frozen until the 400 s limit; the serial
solve takes 40k nodes / 32 s.  Combined with the deferred start off and 4
workers the same run reached 2.1M nodes at the limit.  On OR30x250 (120 s
limit) its node rate was 1.33x serial against 1.42x for plain plunge mode
with the deferred start off.  On enigma-0.5 it matched plunge mode.

The idea -- keep a worker on its own subtree so the warm basis survives --
is not wrong (cold installs cost 1.3-2.6x the LP iterations per node,
measured with the plunge length forced to 1), but it belongs in a design
without the per-plunge global barrier, not bolted onto it.

## Work stealing and dual proofs

Moving a mid-search node between workers does not leak the donor
subtree's local dual or complementarity proofs into the global domain.  The
wrong-optimal result once cited for that is `3ebda5916e`, a SERIAL bug
(dual proofs built under node-local row pins pooled globally), guarded by
`rowBoundsLocallyModified`.  Nodes move between workers through the global
queue at every barrier, safely, because `resetGlobalDomain` first makes
every worker's global-domain copy identical (`TreeSearchDriver::run`).  The real requirement for any transfer is that
every fact in every worker's global-domain copy is globally cutoff-valid;
then two copies that differ decode a moved node into a subproblem that is
larger or smaller by a region containing no improving solution -- wasted
work at worst, never a lost optimum.

## Deferred parallelization

Parallel tree search loses on instances that finish in about a second
(setup, speculation and cut fragmentation never amortize), so a pair model
stays serial (one worker, full plunges) until the frontier gate arms ("The
asynchronous loop" above: 8 open nodes per thread; `TreeSearchDriver::
parallelArmed`).  Deferral is a pair-model tuning: the barrier loop of a
model without pairs ramps at once, as upstream.  Both loops plunge 100
nodes (the barrier loop in `TreeSearchDriver::run`, the asynchronous one
by `async_plunge` in `AsyncTreeSearch.cpp`).

## Why pair models leave the barrier loop: its measured cost structure

The barrier loop on pair models (sequential campaign, 4 seeds, 4
performance cores, `-j 4` with the parallel tree on, 5 workers), against
solo serial:

| instance | tree growth (simulated concurrency / serial) | node-rate ratio | B&B speedup |
|---|---|---|---|
| kp500 | 1.00 | 1.51 | 1.51 |
| enigma | 1.01 | 1.23 | 1.22 |
| or10x250 | 1.04 | 1.44 | 1.38 |
| or30x250 (TL) | 0.91 | 1.36 | -- |

Hardware ceiling from four concurrent independent serial solves: 3.4x
(enigma), 3.8x (or10x250), 4.0x (or30x250).  Tree growth is 1.0, so the
whole loss is node rate.  Even with the deferred start off the busiest
worker is inside node processing for only 40-46% of the B&B wall
(or10x250: 8.8 s of 21 s; or30x250: 54 s of 118 s): the rest is the main
thread's serial barrier -- spill, pool/domain sync, prune of the open
frontier, per-worker domain reset, refill.  Cold re-installs add 1.0-1.6x
LP iterations per node.  Seed racing is dead on the enumeration class
(median/min wall over 4 seeds 1.00-1.24).

## Probe policy at j >= 2: why a background-only probe loses, measured

Question: with k tree workers, the serial-first root probe idles k-1 cores
for its whole duration (xu1000 5.3 s of 14, air04 2.6 of 11).  Why not
start the tree during the probe and drop whatever the probe later proves
redundant?  Measured at `-j 4` with the parallel tree on, background-only
= the root probe run only in the background with the serial root probe
skipped:

* **The pause already deletes everything the probe proves dead.**  Every
  open node gets the fixings propagated; a node whose branching contradicts
  one dies, a node whose branching is now implied continues with its
  sibling dead.  What remains is a valid partition of the fixed region,
  which the serial tree has to cover too.  There is no open node "the
  serial tree would skip".
* **No frontier damage either.**  xu1000: 94 nodes explored unfixed before
  the 353 fixings arrived (17.2 s), then ~100 more to finish -- the whole
  serial-first tree is 100 nodes.  xu800: 128 unfixed, then 104 more vs
  138 serial-first.  The frontier left at the pause is as good as a fresh
  tree; a restart-from-root would buy nothing.
* **The pre-fixing tree is worthless, and it slows the probe.**  Unfixed
  xu1000 nodes cost ~270 LP iterations each vs 31 fixed (25.4k iterations
  for 94 nodes, 3.1k for the whole serial-first tree), made zero bound
  progress and found no incumbent.  Meanwhile the probe took ~9 s in the
  background against 5.9 s serial: three tree workers on the same memory.
  So the fixings arrive later and the tree waits longer for the only input
  that matters.
* **Enumeration class: core theft, not tree damage.**  kp500 node counts
  are within seed noise (9796 vs 10366) but B&B time is 2.01 s
  serial-first against 2.88 s background-only: the background probe re-sweeps on each of 13 incumbent improvements and
  holds a core for the whole run (2.01 x 4/3 = 2.68).  kp500 also starts
  from root bound 4211 instead of the 6282 the applied fixings give.

Consequence: the root probe runs serial-first, and the lever is a faster
probe, not tree surgery.  The parallel root probe (`compl_probe.md`)
gives ~2x on 4 workers where the LP is small and ~1.05x on xu, where the
1.8M-nz LP is memory-bandwidth-bound -- exactly the class where the probe
is the largest share of wall.  On xu the serial probe with idle cores is
the best measured option; the remaining lever there is making the probe
itself cheaper, not parallelism.

Branching does not use pseudocosts by default (rule 0 = max product
|s|*|lambda|, rules 1/2 are the pseudocost rules), so "pseudocost
pollution" by the unfixed pre-tree is not a mechanism here.

