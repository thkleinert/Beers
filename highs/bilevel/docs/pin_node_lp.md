# Independent warm-node LP engine

The `highs` LP backend (`HighsLpBackend`) contains an independent
bounded-variable dual simplex (`pinlp`, engine `sparse`, below) that answers
warm, pin-heavy LPs of the bilevel KKT workload: the pair tree's node LPs,
their separation re-solves, the root complementarity probe and the λ-cleanup
and face LPs. It is on by default (`HBS_PIN_NODE_LP=0` disables every route;
decision campaigns 2026-10-20 on `9dfb38f8b`: espresso total 0.91x, lungo
0.95x of native, 0 wrong results; historical: measured before the probe
route, the face strategy and the audit changes existed. The later campaigns
on `a5029c652`, `b2a2a57c7` and `efe0803e9` ran native arms that still
carried the probe route's mechanics; see
[the completion report](pin_node_lp_completion.md)). Cold
bootstrap and unsupported or numerically doubtful episodes use native HiGHS
inside the adapter. Native node-trace capture also uses the native path so
its recorded state and solve events remain complete.

## Architecture and selection controls

**Interface boundary.** The engine is internal to `HighsLpBackend`; it is
not a separate backend kind (it needs the adapter's native solver for its
bootstrap, fallback and checkpoints). Callers reach it only through request
hints and the neutral route surface of `LpSolverInterface`
(`LpSolveResult::route`, `saveIterateForHints`, `hintedIterateSaved`,
`leaveHintedRoute`); no caller downcasts to seed, inspect or release it.
Selecting another `lp_backend` (`highs-upstream`, `cplex`) removes it from
every site, the face LP included. Contract, bootstrap, fallback and budget
rules: [lp_solver_interface.md](lp_solver_interface.md#independent-node-engine-inside-the-highs-backend).

**Routes.** The MIP layer marks each solve with a hint; the adapter decides
whether the engine answers.

| Solve | Hint | Switch | Default |
|---|---|---|---|
| pair-tree node LPs (continuous complementarity models, main tree) | `kLpHintBilevelPairTree` | `HBS_PIN_NODE_LP` | on |
| node separation and aging re-solves under a tree route | tree hint | `HBS_PIN_SEPA_ROUTE` | on |
| root complementarity probe, after each pass's first (native) solve | `kLpHintComplProbe` | `HBS_PIN_PROBE_ROUTE` | on |
| pre-sniff copy and parallel probe workers | `kLpHintComplProbe` | `HBS_PIN_PROBE_COPIES` | on |
| λ-cleanup LP | `kLpHintBilevelCleanup` | `HBS_PIN_CLEANUP` | on |
| face LP of the `face` / `auto` branching-point strategy | `kLpHintBilevelCleanup` | `HBS_PIN_FACE_LP` | on |

Every switch is inert when `HBS_PIN_NODE_LP` is not `1` (unset counts as
`1`). The existing `kLpHintNodeResolve` keeps its native fast-lane meaning.
Direct backend controls and tree-record replays must set the hint bits
explicitly.

**Engine vs search policy.** The branch also changed search-policy defaults
that act on native LPs too (branching point, λ-cleanup weights, dense-cut
rule, λ-probe effort, probe gates, PADM work measure, two native-simplex
gates). They are inventoried, with their knobs and evidence, in
[solver_options.md](solver_options.md#engine-choice-vs-search-policy-audit-item-7-2026-10-23).
`--preset legacy-search` restores the pre-feature policy, so an engine-only
comparison is that preset with and without `HBS_PIN_NODE_LP=0`, and a
policy-only comparison is `HBS_PIN_NODE_LP=0` with and without the preset.
The face-canonical branching point is a branching-point strategy
(`mip_complementarity_branching_point`,
[branching_policies.md](branching_policies.md#7-branching-point-strategies)),
not part of the engine; only its face LP may be answered by the engine's
cleanup lane.

**What still lives in the relaxation.** The hint selection per solve context
(`setPin*Context`, the `HBS_PIN_*` route switches) and the probe pass's
checkpoint policy (rebase, the cap-out and chain rules, the wall-mode route
guard). These are expressed on the neutral surface: on a backend without a
hinted route no checkpoint is saved and the pass chains warm. The probe
policy is *not* unchanged from the pre-feature solver: the engine route has
its own semantic gates (`HBS_PROBE_VALUE_GATE`, `HBS_PROBE_CAPOUT_MISSRUN`)
and checkpoint mechanics, listed in the inventory as class (c).

**Sources.** Which parts of engine `sparse` are textbook methods, literature
recipes, adaptations, behaviour-modelled choices or removed reproductions of
native recipes is stated in
[Algorithmic sources](#algorithmic-sources-of-engine-sparse-audit-item-4-2026-10-23).

The engine is `sparse` (below). The packed and revised prototype engines,
their selector `HBS_PIN_NODE_LP_ENGINE` and the `PIN_NODE_LAPACK` build
option were removed in R96 (2026-11-10; see
[Removed prototype engines](#removed-prototype-engines-packed-and-revised-r96)).

## Integer-branching trees, strong branching and dives (M8, M8b; routes removed in R55)

Tree nodes of models with integer columns or without pairs, sub-MIP tree
nodes (`HBS_PIN_MIP_NODES`, M8), strong-branching trials under that route
(`HBS_PIN_STRONG`, M8b) and heuristic dive node solves (`HBS_PIN_DIVE`,
M8b / R27) stay native: the routes were opt-in, measured neutral at campaign
scale (2026-10-24) and removed in R55 (solver_options' Removed options,
measured_negatives' R55 section). The hints `kLpHintStrongTrial` /
`kLpHintHeurDive` still mark those solves for the report line `PIN_NODE_AUX`
(solves, iterations, wall); `HBS_PIN_SB_LOG=<path>` writes the main tree's
strong-branching outcomes and decisions. The workspace settings of the M8
route (no zero-cost entry perturbation, R5) remain for the probe and root
re-solves of models outside the pair-tree route; `PIN_NODE_MIP` reports the
structural epochs (drops, row adds / deletes, loads, seeds, native starts).

### Root re-solves (M10; route removed in R55)

The warm re-solves of the main MIP's root LP stay native: `HBS_PIN_ROOT_ROUTE`
(M10: root seconds geo 1.002 on 10 instances x 2 seeds, the root cut loop
following another degenerate vertex) was removed in R55 (solver_options'
Removed options). The diagnostic `HBS_PIN_ROOT_LOG=<path>` stays: one
`ROOTLP` line per solve of any LP object of the main MIP during the root
evaluation (main / aux, first, warm, rows added / deleted since that
object's previous solve, changed column / row bounds and costs, hints,
status, iterations, wall, three caller frames). M10's census: the main LP's
root re-solves are 5-15 per root and a few ms to 0.2 s in total except where
the separation LP itself is large (neos-933966: 8.8-11.5 s); the rest of the
root's LP time is on other objects (complementarity probe, heuristic dives).

### Complementarity probe (M11, `HBS_PIN_PROBE_ROUTE`, default on)

The root complementarity probe (`HighsMipSolverData::probePass`) solves its
own LP copy (`complprobelp`, copied from the root relaxation) once per
forced pair side: a column bound (`lambda <= 0`, `s` at its bound) or a row
pin, under the probe's cutoff (the incumbent) and its iteration cap
(`HBS_PROBE_ITERLIMIT`, 200), and reads back the status, the objective, the
dual-feasibility / infeasibility maxima, the iteration-limit status, dual
proofs and, for decided sides, the solution and basis statuses. With the
route on (unset or `1`; `0` keeps every probe solve native; inert when
`HBS_PIN_NODE_LP=0`) every solve of that copy after its first one carries
`kLpHintComplProbe` (plus `kLpHintBilevelPairTree` on a pure-pair model,
MIP-node workspace settings otherwise) and is answered by that copy's own
engine, with the tree's statuses (Cutoff as `kObjectiveCutoff` with a
verified bound, Infeasible with a Farkas ray), exports, work charge and
decline path. The first (warm) solve of each pass stays native; at its
Optimal end the pass base is checkpointed through the neutral
`saveIterateForHints(kLpHintComplProbe | ...)`, which seeds the engine from
that native basis inside the adapter; the relaxation checks
`hintedIterateSaved()` before each restore and reads the engine outcome of
a solve from `LpSolveResult::route` (see
[lp_solver_interface.md](lp_solver_interface.md#independent-node-engine-inside-the-highs-backend)). Each forced side restores the checkpoint
(`restoreIterate`) and replays the bound edits since it; once sides have
been decided, the next LP-backed side first re-solves the base from the
checkpoint and checkpoints it again (`rebase`, its effort kept off the
probe's gate clock), so a side never replays a growing list of decisions.
M11 left the probe policy (order, stalls, gates, decisions) as it was; later
milestones added engine-route rules to it (the R9 rebase stop and no-op rule
below, R18/R24 `HBS_PROBE_VALUE_GATE`, R24 `HBS_PROBE_CAPOUT_MISSRUN`, R25
capped-side chaining), all listed as class (c) in the
[inventory](solver_options.md#engine-choice-vs-search-policy-audit-item-7-2026-10-23).
Since M11b (`f75d6363f`, `HBS_PIN_PROBE_COPIES`, default on) the pre-sniff
copy (after one native warm solve against the pass base, whose optimum seeds
its engine and becomes its checkpoint) and the parallel pass's side workers
(`setSideThreadMode` copies) run their probe solves on engines too; each
copy has its own backend and engine, so no engine state is shared
(`hbs_unit_pin_threads`). Until `27bb8cd58` that extra warm solve and the
probe hints also ran at `HBS_PIN_NODE_LP=0`.
`HBS_PIN_PROBE_RESTORE=chain|base|optimal|rebase` (diagnostic, default
`rebase`): chain = each solve warm from the previous one's end (as native);
base = from the pass-base checkpoint without re-basing; optimal =
checkpoint at every Optimal solve, restored after other outcomes. Report
lines `PIN_NODE_PROBE` (solves, shaped, accepted, declined, engine pivots,
native starts, engine / native wall, accepted by status) and
`PIN_NODE_PROBE_CUTOFF` (the probe workspace's cutoff checks / claims /
screens). Census `HBS_PIN_PROBE_LOG=<path>`: one `PROBELP` line per probe LP
solve (kind warm / colU / colL / rowU / rowL / rebase / base / sniff,
statuses, iterations, wall, bound, refuted, proof, engine outcome), one
`PROBEPASS` per pass and one `PROBEDEC` with the pass's sorted decided sides
(compare two runs as sets).

Measured (M11, `~/benchmarks/pin-node-lp-20261018/reports/M11-seam-log.md`):
chain restore costs 1.4-1.6x native probe LP wall on xuLarge1000-1 (3.4x
iterations from degraded warm starts, late cutoff claims, 13 fixings lost to
limit-outs); base restore replays every decision (xu 112 iterations per
side); optimal restore limit-outs on OR5x250 (36 of 43 fixings); rebase keeps
every fixing. Panel (8 instances x 2 seeds, -t 300 / OR30 120): probe LP
wall geo 0.39-0.43x of native, root 0.68-0.74x, total of solved runs 0.90x;
fixings identical in 15 of 16 runs (OR30x100-10 seed 0: one more, a native
limit-out), objectives identical, 0 declines.

Large MIP-derived LPs (R9, `~/benchmarks/pin-node-lp-20261018/reports/R9-probe-route-large-lps.md`).
On square47, supportcase6, co-100, irp, nursesched and mushroom the route
made the probe slower than native (probe 1.1-2x). Causes, from the census:
(1) a capped engine side costs 1.4-6.5x a capped native side (same 200
iterations; the engine refactors every ~60 updates, native far less, which
dominates on dense or very large bases); (2) the base re-solve (`rebase`,
10x cap) never converges on co-100 / supportcase6 / irp (2000-iteration
re-solves, 3-6 s each, native solves no base at all); (3) on the pre-sniff
the engine's restored 1-pivot sides reset the cap-out run that native's
chain completes (square47: 8 instead of 4 solves of up to 1000 iterations);
(4) on nursesched and mushroom the restored sides converge where native's
chain caps out and pauses its LP, so the engine runs more LP solves for the
same (zero) decisions. Remedies: after two consecutive capped base
re-solves the pass stops re-solving the base (sides restore the carried
checkpoint; a converging continuation resets the count, as on
neos-686190), and an engine side that needs at most one pivot leaves the
cap-out run unchanged (M11b's no-op rule, one pivot = the forced basic
column leaving). Both are deterministic and on by default. The
like-for-like fix for (1) and (4) is a wall-rate guard
(`HBS_PIN_PROBE_GUARD`), on by default only in wall mode
(`HBS_DETERMINISTIC=0`) because its verdict reads the clock: once an engine
solve of the probe LP caps out, the following probe solves run natively
(the engine is released without handing its basis over
(`leaveHintedRoute()`), so native continues from its own iterate; native's first solve, its one-time start,
is not counted) until a native solve caps out; if the engine's wall per
capped iteration exceeds 1.2x native's the LP stays native for the rest of
the run, else the engine resumes from its checkpoint. The pre-sniff copies
keep their own guard on the main LP, and a native verdict there carries
over to the pass LP (the 1000-iteration solves amortise the engine's
per-solve start better than the pass's 200-iteration sides). Engine samples
below 200 us per capped iteration keep the engine without a native sample.
Report line `PIN_NODE_PROBE_GUARD` (verdict, sampled iterations and wall
per iteration of both solvers, ratio).

Large-LP size gate (R33, `reports/R33-probe-large-lp.md`, default on since
the R33 merge): `HBS_PIN_PROBE_NATIVE_NNZ=N` (default 500000, 0 = off) with
`HBS_PIN_PROBE_NATIVE_ROWS` (10000) runs every probe pass on an LP with at
least N nonzeros and that many rows natively, with the pre-feature
mechanics (no checkpoint, rebase, sniff engine or cap-out miss run); the
pass is then the `HBS_PIN_NODE_LP=0` pass. The deterministic counterpart of
the wall-mode guard: R33's census found the remaining engine probe losses
on such LPs to be path and mechanics (base restarts with dense first
pivots, capped base re-solves, more LP solves than native's cap-out
pauses, the engine bootstrap per probe copy), not kernel cost per
iteration; supportcase6 and nursesched-medium iterate faster on the engine
than natively.

Probe policy on the engine route that was measured and rejected (R35,
`reports/R35-probe-policy.md`, [measured negatives](measured_negatives.md)):
a decision-yield floor on the LP loops (nursesched-sprint02's extra LP
refutations come at 18-27 per effort-second, OR10x500's at 6-8, and both
sets carry the tree), and suspending base re-solves after a capped one
until the pass's first LP refutation (irp saves one 2000-iteration
re-solve, neos-686190 loses all 2693 LP refutations and its solve). The
engine's extra decisions on these instances are the information the
native pass's capped chain never reaches, so the remaining probe-time
differences are a price, not a waste.

## Engine `sparse` (pinlp, default)

`pinlp::DualSimplex` (`highs/lp_iface/pin/`) is our own sparse dual simplex:
sparse LU of the structural basis minor, product-form eta file with
truncation, exact dual steepest edge, Harris + bound-flipping ratio test,
power-of-two scaling, every check and export in original units. Design:
the campaign's `N-sparse-nla-design.md` (Addenda A, C) and
`S1-structure-design.md`. `pinlp::PinEngine` puts it behind the seam:

- One resident workspace per adapter (the model loaded once per structural
  epoch). Engines in the adapter's state slot and checkpoint cache are
  *pending* (a basis to install by a cold start: refactor, recompute,
  exact DSE weights when m <= 2000), *live* (their state is the
  workspace's) or *snapshots* (a private checkpoint copy plus factor mark).
  A live engine that is still referenced (cache, saved iterate) copies its
  state only when another engine is about to overwrite the workspace.
- Seeding: after a native Optimal pair-tree solve the engine cold-starts
  from the native basis (accepted only if Optimal with the same objective
  within 1e-6 relative); with no engine, a pair-tree solve cold-starts from
  the current native basis.
- Bounds: `changeColBounds`/`changeRowBounds` (and the range forms) fill an
  edit log, so a warm solve touches only the edited indices. A state
  reached by a restore, or one older than the log (any other solve, a
  native solve, a log longer than (n+m)/4), takes a full O(n+m) bound diff.
- Checkpoints: `getBasis()` tags the basis with `{serial, generation}`
  (carried in the HiGHS payload slot, so it survives the tree's
  `HighsBasis` round trip; native ignores it). `setBasis()` resolves the
  tag to the engine holding that state, then the status hash, else
  installs the basis for a cold start in the engine (no native work).
  `saveIterate`/`restoreIterate` keep and reinstate the engine.
  Checkpoint cache (M4d, `~/benchmarks/pin-node-lp-20261018/reports/M4d-seam-log.md`):
  byte bound max(64 MiB, min(1 GiB, 256 x the largest entry's bytes))
  (M4f; `HBS_PIN_CACHE_MB` fixes it), applied since R96 to the honest
  bytes of the entries (`pinlp::PinMemoryTally`: every engine, checkpoint,
  factor epoch and LP table once, however many entries share it; recounted
  every max(64, entries / 4) records + keeps, the count bound acting alone in between); tier 0 is an LRU of 128 entries; protected tiers hold
  the first checkpoint of each workspace generation (root, 2 entries), the
  first record after a far restore (a cold start, or a hit on a checkpoint
  more than 64 records old: the plunge start that `openNodesToQueue`
  reinstalls at the end of the plunge, 4 entries) and checkpoints the tree
  requested twice (16 entries). Measured access pattern: DFS backtracks
  re-request at LRU distance <= 128 (mostly <= 32); every evicted miss was
  a plunge start re-requested after a 130-250-record dive (OR5x500: the
  root 240 times; OR30: 475 misses). The byte bound evicts recent,
  frequent, path, plunge, then root entries. The plain-LRU A/B arm
  (`HBS_PIN_CACHE_POLICY=lru`) was removed in R96 and an ancestor-path
  class (`HBS_PIN_CACHE_PATH`) in R55; `HBS_PIN_CACHE_LOG=1|2|3` traces
  the cache.
  Shared checkpoints (M4): a state reached from its base only by zero-pivot
  solves shares the base and is restored by a full bound diff
  (`HBS_PIN_SHARE_INEXACT=0` copies it instead). R3 verified the seam with
  `HBS_PIN_DERIVE_CHECK` (below): exact restores are bitwise the handed-out
  state on every exact restore checked (interKP-500, air04, enigma, general30,
  cap6000: ~80k restores); shared restores differ only in bounds, nonbasic
  values/statuses before the diff, and sharing on/off gives identical trees
  and iterations on the deterministic instances, while copying instead
  costs 1.2-2.2x checkpoint bytes (cap6000 60 s: 1.8 -> 4.0 GB, -33% nodes).
  Lean checkpoints (M4f, `HBS_PIN_LEAN_CHECKPOINT=0` stores full copies):
  a checkpoint keeps head, statuses, x, d, DSE weights, the shift and
  wrong-sign lists and the infeasibility list with its values; positions
  are rebuilt from the head, bounds and costs from the loaded model plus
  sparse diffs (the tree's pins and branchings, cost shifts). 17 (n+m) +
  12 m bytes instead of 45 (n+m) + 21 m; the restored state is bitwise the
  saved one. A lean snapshot whose duals are exported is expanded into the
  workspace's export buffer first.
- Results returned to the tree: Optimal, ObjectiveCutoff (verified
  Lagrangian bound), Infeasible (Farkas ray verified with every bound
  relaxed by the primal tolerance; `getFarkasRay` returns w = -ybar, the
  sign `storeDualInfProof` expects), IterationLimit and TimeLimit, all with
  `basis_valid`. `Unreliable` (and the interrupt) declines to native with
  the attempted pivots and elapsed time deducted from the request; a later
  native Optimal reseeds.
- Status mapping equals native's (a fixed nonbasic reports kLower/kUpper by
  its dual sign as HEkk does), so bases from either side hash alike.
  `basicHeader`, `basisInverseRow`, `tableauRow`, `tableauColumn` use the
  engine's factor with native's logical sign (+e_i). No edge weights are
  exported.
- Mutable `mutableColValues`/`mutableColDuals` hand out an export buffer
  (overlay until the next solve); the engine's own x and d are untouched.
- Row additions and deletions (cuts, aging) go to the loaded workspace in
  place (M9, `HBS_PIN_ROW_EVENTS`, default on; `=0` restores the drop):
  appended rows get basic slacks (value = activity, exact DSE weight
  `1 + ||B^-T n_i||^2`), deleted rows with a nonbasic slack are first
  exchanged into the basis, and the factor keeps its epoch (rows appended
  since are eliminated outside it, deleted rows stay as ghosts until the
  next refactor). Checkpoints keep the row set they were taken on and are
  reconciled by row id when activated (appended rows basic, deleted rows
  dropped). The report line `PIN_NODE_ROWS` counts batches, rows, the
  events that still dropped, active deletes, refactors forced by a block
  slack leaving and reconciliations. The re-solves of a tree node's
  separation rounds and of cut aging run on the engine under the tree route
  (`HBS_PIN_SEPA_ROUTE`, default on; before, they were native and evicted
  the engine after most cut rounds); the remaining evictions are
  `recoverBasis` on backtracks (`HBS_PIN_ABANDON_LOG=1` names the callers).
  Column, coefficient, cost, tolerance and option
  changes, mutable raw access and `notifyExternalChange` drop the engines
  and the workspace.

The diagnostic `HBS_PIN_NODE_LP_SPARSE_OPTIMAL_ONLY=1` (every non-Optimal
engine outcome to native) answered whether returned Cutoff/Infeasible
claims change trees (M3, STOP-air04: they do not); removed in R56.

`HBS_PIN_NODE_LP_REPORT` adds `PIN_NODE_SPARSE` (seeds, native starts,
cold/warm solves, full diffs, zero-pivot solves, logged edits, solves by
status, iterations), `PIN_NODE_SPARSE_CACHE` (hits by tag / same basis /
hash, cold restores, derives, snapshots and their MiB, activations),
`PIN_NODE_SPARSE_TIME` (warm, cold, declined, native, seed, load, derive,
snapshot, activation seconds, Unreliable by reason) and
`PIN_NODE_SPARSE_KERNEL` (refactors, bound flips, cost shifts, primal
cleanups, stalls, accuracy failures, kernel rdtsc giga-cycles) and
`PIN_NODE_SPARSE_BOXED` (Optimal-exit boxed wrong-sign scans, scans that
found one, flips, scan giga-cycles; the scan runs at every Optimal exit,
its narrower and off modes were removed in R96). Lines are
printed only by adapters that attempted a pair-tree solve.

## B&B outside the engine (R38, 2026-10-24)

`HBS_BNB_ANATOMY` (removed in R54; the instrument lives on as a patch
with the round scripts) split the whole B&B into disjoint self-time buckets
(report
`~/benchmarks/pin-node-lp-20261018/reports/R38-bnb-outside-lp.md`).  At
`e5f699ecd` (seed 0, `-r lp-lp -j 1`) the R23 "other B&B" (B&B minus engine,
cleanup lane, face LP, propagation outside the probe and separation) is
18-40 % of B&B on the ten pair-tree instances.  On OR it is the lambda probe's
node pass (OR10x250-0.50_2 2.26 of 8.87 s, OR30x100-0.50_10 19.0 of 64.0 s,
OR5x500-0.50_2 1.19 of 3.50 s), and 97-98 % of that is `HighsDomain` work
in the probe: row scans 44-57 %, applying deductions 22-32 %, undo 16-20 %.
The candidate scan, tier 1, pins and the gates are below 3 % of the probe.  On
the small-LP instances the probe is 2-11 %; their "other" is the adapter
outside the engine (ic97 8 %, 2AP05 / enigma 6 %), evaluateNode / branch /
driver bookkeeping (7-10 %) and node selection, plunging and backtracking
(lseu, enigma 6-7 %).  The cleanup lane (11-22 % on the small-LP instances)
and the face LP (OR 5-15 %) are engine work and outside this split.

R38 made the probe's propagation cheaper without changing a deduction:
`HBS_PROP_ROW_SKIP_REL`, `HBS_PROP_ROW_BOTH` and per-column activity updates
([lambda_probe_propagation.md](lambda_probe_propagation.md)).  Gates that
skip deep probes, survivor carry-over by column and a restoring undo were
measured and dropped ([measured negatives](measured_negatives.md)).

R41 (`~/benchmarks/pin-node-lp-20261018/reports/R41-dual-block-propagation.md`)
counted what the probe scans.  On OR it is the stationarity equalities
(OR30x100-0.50_10, seed 0: 80.7M scans of 17-entry rows, half of them
rescans of a row already scanned in the same probe, 51 % without a
deduction).  Their upper side has no infinite contribution and yields about
one deduction per scan (the range pre-test passes almost exactly the
accepted entries); their lower side has one infinite contribution, whose
candidate was evaluated 72M times for 68k deductions.
`HBS_PROP_ROW_INF_SKIP` pre-tests that candidate in double (bitwise; probe
time OR 0.91-0.96, B&B 0.97-0.99 over 5 seeds).  A PC-sampling profile puts
the rest of the scan on the gathered column bounds, the capacity maximum
and the necessary HighsCDouble quotients, and the activity updates on their
HighsCDouble arithmetic; seven bitwise rewrites of those loops measured
neutral or slower ([measured negatives](measured_negatives.md)).

## Face-canonical LP lane (R39, 2026-10-24)

Anatomy at `4183e98d8` (seed 0, `-r lp-lp -j 1`, `HBS_FACE_CANON_STATS`
line `[face-canon-lane]`, report
`~/benchmarks/pin-node-lp-20261018/reports/R39-face-lane.md`): the face LP
is 15.5 % of B&B on OR30x100-0.50_10 (71456 solves, 9.7 iterations, 146 us
each), 3-7 % on the other OR cells, 31 % on OR10x500-0.50_6.dat-0 (47 solves
of 136 iterations) and 39 % on neos-933966_0_100 (1.4 s per solve).  The lane
solve is 83 % of the face bucket; face bounds, edit send, extraction and the
strategy's own work (objective build, pair scan) the rest.  The iteration
count is set by the tree move: dives (92 % of the OR30x100 solves) take 3
dual iterations from the previous face optimum, while backtracks and queue
pops (8 %) take 81 and carry 59 % of the lane time.  From the node's own
basis with primal simplex those take 31 iterations (the node vertex lies on
the face, so it is primal feasible); for dives that start is 10x worse.

Shipped: the strategy keeps its objective across nodes and its pair scan
stops at the first violated pair (bitwise, face bucket OR30x100 10.2 ->
9.3 s), and `HBS_PIN_FACE_START=1` (default since the R39 merge; `0` = old start): jumps start
from the node basis with primal simplex; on the cleanup lane this is the
engine's cold primal start (`solveFromBasis` with `PinMethod::kPrimal`,
weights carried by `WeightMode::kCarry`).  Rejected ideas are in
[measured negatives](measured_negatives.md).

R58 (2026-10-25, report
`~/benchmarks/pin-node-lp-20261018/reports/R58-face-lane-2.md`): every
face solve's point is consumed (branching point, or incumbent/prune when
it resolves all pairs) except one: the auto selector solved the first
branching node's face LP and the strategy solved it again, a zero-edit
"jump" that the start rule sent to primal simplex (227-619 iterations on
the OR cells; on neos-933966_0_100 1000 iterations, after which the rule
switched itself off and the next call rebuilt the lane with a 15 s dual
solve).  The selector's point is now the strategy's point.  Dives whose
face bound edits cover more than a quarter of the columns and rows start
from the node basis like jumps (OR30x500-0.50_5.dat-0 475 -> 107
iterations on those dives); a failed node start restores the previous
face optimum and finishes the call with dual simplex; and a face lane
whose engine solves are declined by the cleanup lane's iteration cap
(at least 3, covering a quarter of its solves) sends the face LP to the
native solver for the rest of the relaxation (neos-933966: 27k-row face
LPs, engine 3-4 ms per iteration against native 1 ms).  The relaxation's
first face solve (the selector's) runs cold on the native solver: from the
node basis dual simplex starts against every dual-degenerate nonbasic of
the face (neos-933966: 17350 iterations, 14 s, on every seed although the
selector turns the rule off on four of five; cold 11917, 7 s).  Seeds 0-4
against the same base, arms concurrent: OR face cells B&B 0.985 (85 runs,
trees identical on 80), OR10x500-0.50_6.dat-0 0.80, OR30x500-0.50_5.dat-0
0.89, controls identical; the cold first solve on top: OR 0.999 (trees 84
of 85 identical), neos-933966 at a 25-node cap 0.88 (seeds 1-4 -10 to -31
%, seed 0 +18 % on a moved tree); neos-933966 nodes and gap at the 300 s
limit unchanged throughout.  The face LP requests no quality measures
(bitwise).

## Per-node overhead on small-LP trees (R40, 2026-10-25)

Anatomy at `2777858a8` (seed 0, `-r lp-lp -j 1`, `HBS_BNB_ANATOMY` plus a
throw-away split of the node-LP bucket, report
`~/benchmarks/pin-node-lp-20261018/reports/R40-small-lp-node-overhead.md`)
on eight trees of 10k-1.4M nodes with 60-1300 rows (2AP05-25, enigma-0.5 /
0.9, lseu-0.9, ic97_potential, general30-30-20-20-20-2, plusBCPIns_8_7_3,
cap6000-0.9): 79-324 us per node, of which the engine kernel 38-175 us.
Outside it, per node: the lambda-cleanup lane 15-56 us (its LP solve plus
an O(float columns) update), node queue / plunge / driver 4-60 us (the
per-column bound sets of every queued node and an O(columns) prune check
per driver round), the adapter outside the kernel 11-51 us (checkpoint
activation and snapshot O(n + m), solution and dual export O(n + m) plus
O(nnz) per fixed column, basis statuses O(n + m), the checkpoint cache's
byte sum O(entries), the integral-column scan of `resolveLp`), the lambda
probe 2-51 us and evaluateNode bookkeeping 2-10 us.

Shipped (no knob; trees, LP iterations and the probe fingerprint are
bitwise identical, checked over seeds 0-4 on the eight trees and six
controls, and on plain-MIP and `mip-lp` runs):
- node queue: an O(1) exit of the global-bound prune check when no open
  node can be pruned for the column, and inserts into the per-column bound
  sets hinted at the end of the set (about half the keys go there);
- checkpoint cache: the byte bound is checked against a running upper
  bound of every engine's `bytes()` (checkpoint, export-buffer and pending
  maxima kept by the workspace) when entries x bound fits the smallest byte
  limit, instead of visiting every entry on each insert (R96 replaced it:
  the periodic honest recount; see the parent-start paragraph; R97 deleted
  the maxima);
- basis statuses in one pass with a status table (the dual sign still
  decides fixed variables);
- activation's verification-base diff as a branch-free flag pass followed
  by the touches in the same order, and the lean checkpoint's bound / cost
  diff in a column loop and a row loop;
- `resolveLp`'s integral-column scan tests "LP has cut rows" and the
  global-bound distance before the backend's basis status;
- the cleanup lane's per-call update in one pass, with the equivalent
  bit-identical-and-not-NaN compare and a branch-free weight sum.

Effect, 5 seeds x 14 instances against the tip: B&B shifted geomean 0.962,
48 wins / 0 losses beyond 2 %; cap6000-0.9 (300k-node cap) 0.874,
enigma-0.9 (cap) 0.931, lseu-0.9 0.938, ic97 0.953 (0.931 under a 300k-node
cap), the other small-LP trees 0.95-0.98, the controls 0.96-1.00.  Rejected
ideas are in [measured negatives](measured_negatives.md).

## Lambda-cleanup lane on small-LP trees (R42, 2026-10-25)

Anatomy at `1ab45af2a` (seed 0, `-r lp-lp -j 1`, a throw-away per-call
instrument; report
`~/benchmarks/pin-node-lp-20261018/reports/R42-cleanup-lane-small-lp.md`)
on the R40 trees plus sp98ic / sp97ar: the lane is 12-32 % of B&B, one
solved call per two nodes, 31-114 us per call on the small trees (cleanup
LPs of 26-365 rows) and 580-850 us on sp98ic / sp97ar (5-7k rows, 11-15k
columns).  The engine solve is 60-90 % of a small-tree call (4-21
iterations, about 5 us each plus a 4-7 us fixed part); the rest is the
LP-interface edits (3.3-4.6 us, HiGHS's set-form edit calls), the update
compares, the pair pass and the extraction.  By solve path, the solves
with cost-edit shifts (primal and dual infeasible after the edits) are
21-51 % of the solves and 47-76 % of the engine time; jump calls (the
previous call served another branch) are 17-32 % of the calls and 36-49 %
of the time.  The lane's refactors are eta-work triggered (one per 15-48
iterations).  On sp98ic / sp97ar most of a call is outside the engine: the
pair pass, O(pairs) loops over the pair records, the row-side update and
the infeasibility measures.

Shipped (no knob; bitwise identical trees, LP and cleanup iterations and
probe fingerprint on 80 seed pairs, `mip-lp` checks identical):
- the violated-pair count and the weight pass from the incremental pair
  pass (only the columns of re-evaluated pairs are re-summed, over their
  pairs in ascending order, and compared);
- extraction in place: no copy of the column values
  (`HighsLambdaCleanup::cleanedFloat`), pair records read only for pairs
  without a dual column;
- `kLpHintNoQualityMeasures`: the lane skips its O(n + m) infeasibility
  measures for `run()`'s solves;
- the row-side update recomputes only rows whose fixed-entry values or
  row-pair bounds changed.

Effect (5 seeds x 16 instances, against `1ab45af2a`): lane time sp98ic
0.780, sp97ar 0.756, cap6000-0.9 0.915, ic97 0.932, small cleanup LPs
unchanged; B&B sp98ic 0.975, sp97ar 0.973, all 80 runs 1.001 (noise; a
re-run of the small ones in swapped order gives 1.000).  Skipping the
solve with one violated pair (`HBS_LAMBDA_CLEANUP_SKIP_SINGLE`) was not
seed-robust and was removed in R54; see [measured negatives](measured_negatives.md#lambda-cleanup-lane-on-small-lp-trees-r42-2026-10-25).
Measured negative (measured_negatives): bound edits before cost edits
(dual, then primal phase 2), a higher eta-work refactor trigger, dual-only
method, parent-basis jump starts, and the edit-API ceiling (B&B 0.975-1.006
with HiGHS's edit calls removed outright), which does not pay for a
deferred-edit layer in the backend.

## Engine per-solve fixed costs (R44, 2026-10-25)

Anatomy at `aced153ac` (seed 0, `-r lp-lp -j 1`, a throw-away rdtsc
instrument per route; report
`~/benchmarks/pin-node-lp-20261018/reports/R44-engine-solve-fixed-costs.md`):
outside the pivot loop a solve spends 6-14 us on the small trees (22-35 %
of a 29-42 us node solve; 6-12 us of a 19-39 us lane solve), and on
sp97ar / sp98ic (node LPs of 9.4k / 6.6k rows, about one iteration per
solve) 61-65 % of the node solve (630-830 us).  The items: the entry
perturbation and its removal (two BTRAN + PRICE passes and O(n + m) loops;
sp9x 190-300 us each, small trees 3-6 us), the Optimal verification
(incremental passes made dirty by those BTRANs; sp9x 214-286 us), the
O(n + m) scans (dual repair after cost edits, polish, final
dualFeasible(), boxed / unboxed wrong-sign scans, the caller's
infeasibility measures; sp9x node 170-235 us, ic97 19 us, small 1-2.5 us),
the edits (0.4-3 us) and the fresh values at Optimal exits on LPs carrying
the drift mark (lseu / enigma / general30: 4-7 us per solve).

Shipped (no knob; bitwise identical status, nodes, LP and cleanup
iterations, primal bound and probe fingerprint on 79 of 80 seed pairs, the
80th a time-limited ic97 seed identical under a node cap; `mip-lp` checks
identical):
- one exit scan evaluates the boxed and unboxed wrong-sign filters, the
  dual-repair test and the dual infeasibility measure on the Optimal exit
  state; the two wrong-sign functions run only on a filter hit and the
  measure travels with the result (`PinResult::dualInfeasibility`), so the
  callers measure only the primal side;
- the dual repair after cost edits visits the cost-edit candidates when
  the previous exit's scan found no violator and nothing changed the state
  since (lane: sp97ar / sp98ic 36 -> 2 us per solve);
- the final dualFeasible() is skipped when a clean shift removal in the
  previous pass implies it (sp9x node 29-37 -> 1-2 us);
- the cleanup lane's exit scan skips the measure it does not read
  (`PinRequest::measureDual`).

Effect (5 seeds x 16 instances against `aced153ac`): B&B 0.997, total
0.998, 12 / 3 runs beyond 2 %; paired anatomy (same CPUs, swapped): lane
engine us per solve sp98ic 0.74, sp97ar 0.89, ic97 0.92; node scans
-16 to -18 % on sp9x, node engine 0.95-0.98.  The trees whose node LP is
only fixed costs (sp9x) are bounded by the perturbation and the
verification, not by the scans.

A drift-mark reset (`HBS_PIN_DRIFT_RESET`, R44) was not seed-robust and was
removed in R54; see [measured negatives](measured_negatives.md#engine-per-solve-fixed-costs-r44-2026-10-25).

## Node queue and per-node bookkeeping (R46, 2026-10-25)

Profiles split by anatomy bucket at `bfc20eab9` (seed 0, `-r lp-lp -j 1`,
300k-node cap; report
`~/benchmarks/pin-node-lp-20261018/reports/R46-probe-apply-undo-node-queue.md`):
after R40, queue / plunge / driver / backtrack of cap6000-0.9 still cost
about 29 us per node (enigma-0.9 18 us), and the largest single item was
the per-column bound sets of the queued nodes: `link_domchgs` inserts every
domain change of a queued node's stack into a red-black tree keyed by
(bound value, node), whose search walks nodes scattered over the heap (8 %
of the cap6000-0.9 run, 5 % of enigma-0.9).  Two more per-node costs showed
up outside the queue: 4 % of cap6000-0.9 zeroed hash-bucket arrays (every
Highs modifier of the node-LP sync clears the presolved model, and
`unordered_map::clear()` zeroes the whole bucket array of the empty column
and row name hashes, which keep the bucket count of the last hash formed),
and the redcost block copied the shared engine at every node because
`computeBasicDegenerateDuals` took mutable access to the solution before
looking for a candidate (none was found in any call on the five trees
checked).

Shipped (no knob; bitwise identical status, nodes, LP and cleanup
iterations, primal bound and probe fingerprint on 75 seed pairs -- seeds
0-4 of cap6000-0.9, enigma-0.9 and ic97 (300k-node cap), lseu-0.9,
enigma-0.5, 2AP05-25, plusBCPIns_8_7_3, general30, four OR cells,
interKP-500-100-2-2, air04-0.1, eilB101, xuLarge1000-6 -- and on plain
HiGHS MIP (six models, node cap) and `mip-lp` (six instances, 40k-node
cap)):
- `HighsNameHash::clear()` leaves an empty map alone;
- the node queue keeps the (bound value, node) keys of a column side in
  per-value buckets of unordered node lists while the side holds at most 16
  distinct values (keys of further values, and -0.0, in the ordered set as
  before).  Inserts are a search over the side's few values and a push;
  erases a swap-remove that fixes the moved entry's link.  Every query is
  order-free (the global-bound prune collects node ids into an ordered set,
  counts are sums, the extreme keys break value ties as the set did) or
  reads a sorted copy (the clique table's range scan);
- `computeBasicDegenerateDuals` collects its candidates before taking
  mutable access to the duals.  The engine copy then happens where the next
  mutation needs it, without the redcost block's extra exports.

Effect against `bfc20eab9`: B&B shifted geomean 0.983 over the 75 pairs,
18 wins / 0 losses beyond 2 %; cap6000-0.9 0.903, enigma-0.9 0.947,
lseu-0.9 0.962, ic97 0.983, enigma-0.5 0.986, the OR cells and the other
controls 0.99-1.00.  Queue / plunge / backtrack / driver per node (seed 0):
cap6000-0.9 29 -> 18 us, enigma-0.9 18 -> 10 us; redcost block on
cap6000-0.9 3.6 -> 0.9 s (the engine copy it no longer makes moves to the
next node LP, +1.7 s).  What remains of plunge is the domain backtrack's
activity updates and the continuous-value keys beyond 16 per column side.
## Node-queue bound keys and the reduced domain stack (R62, 2026-10-30)

Throw-away rdtsc anatomy at `a967ac06b` (seed 0, `-r lp-lp -j 1`, node
caps where both arms would hit the time limit; report
`~/benchmarks/pin-node-lp-20261018/reports/R62-node-queue-keys.md`).  The
R60 sampler had put the node queue at 31 % of nw04-0.1's B&B and 12-17 % of
neos-686190, l152lav-0.5, mod010-0.5 and cap6000-0.9, inside
`std::set<pair<double, long>>`.  The cause is the KKT trees' continuous
keys: every queued node links one (bound value, node) key per column side
of its reduced domain-change stack, and the stacks are long (nw04 6970 keys
per B&B node, neos-686190 575, l152lav 407, mod010 374, cap6000 47) with
values that overflow R46's 16 per-value buckets (69-82 % of the keys of
nw04, neos-686190, l152lav, mod010 and OR30x100-0.50_10 in the ordered sets;
nw04 5.5k column sides with more than 256 distinct values).  An insert cost
0.7-0.9 us (a red-black-tree search over heap-scattered nodes; the
end-of-set hint missed 65-79 %): `link_domchgs` was 17 % of nw04's B&B,
11 % of l152lav, 9.5 % of mod010, 7.6 % of neos-686190 and 5 % of
cap6000-0.9.  The second item was `getReducedDomainChangeStack`: on nw04
the local stack holds ~221k entries per call for ~7.8k kept, and the walk
along `prevboundval_` that looks for a branching in each kept entry's chain
took 858M steps (2.5 ms per queued node, 11 % of B&B).  No query of the
per-column keys needs order: `numNodesUp/Down(col)` are sizes, the
`(col, val)` overloads have no callers, `sortedUpNodes / sortedDownNodes`
were not called on these runs (the clique table's range scan is dead
upstream code, R46) and now sort a copy, the global-bound prune collects node ids into an ordered set, and the
global-bound deduction reads one extreme key per side.

Shipped (no knob; each commit bitwise identical in status, nodes, LP and
cleanup iterations, primal and dual bound and probe fingerprint):
- the per-column keys are unordered vectors (insert = push, erase =
  swap-remove fixing the moved key's link), with a bound on the value at
  the prune end (widened by inserts, left by erases, made exact by a scan
  before it would trigger the prune) and the exact key at the other end
  (kept on insert, rescanned only after the key holding it is erased: nw04
  57k rescans over 78M keys in a 4500-node run).  Replaces the ordered sets,
  their pooled allocator and R46's buckets.  `estimatedBytes` keeps its
  measured 72 B per change, so `mip_max_tree_memory` stops at the same
  queue (the layout now holds 28 B per key);
- every domain-stack entry carries two bits set on push -- superseded (a
  later entry changed the same column or row side; cleared when that entry
  is backtracked) and branch-in-chain (the entry or an earlier change of its
  side is a branching) -- and `getReducedDomainChangeStack` reads them
  sequentially and sizes its result exactly.

Effect against `a967ac06b` (seeds 0-4, the three arms of the final panel
run concurrently; ten instances, 50/50 trees identical): B&B shifted
geomean 0.917, total 0.926, 34 wins / 1 loss beyond 2 % (a 1.85 s 2AP05
run); nw04-0.1 0.734 (total 0.786), neos-686190 0.872, l152lav-0.5 0.862,
mod010-0.5 0.888, cap6000-0.9 0.942, OR30x100-0.50_10 0.973, enigma-0.9
0.977, lseu-0.9 0.972, OR10x500-0.50_10 0.989 (the extra flag write on
every probe push does not show), 2AP05-25 1.000.  The flat keys alone
(first panel): 0.920 over nine instances, nw04 0.821.  Queue cost per B&B
node (keys, node trees, reduced stack, per-round prune; seed 0, instrumented
both sides): nw04 7619 -> 650 us (28.9 % -> 3.3 % of B&B), neos-686190
693 -> 164 us (14.6 % -> 3.9 %), l152lav 427 -> 50 us (13.5 % -> 1.8 %),
mod010 370 -> 35 us (11.4 % -> 1.2 %), cap6000 9.8 -> 3.7 us (6.9 % ->
2.7 %).  Identical also on `-r mip-lp` (six instances, 2000-node cap) and
plain HiGHS (eight `check/instances` models and eight HPR models of the
bilevel set under a 5000-node cap; eilB101's 120 s time-limited run differs
by load only and is identical under a 2000-node cap).  What remains is the
per-round prune (neos-686190 2.2 %, most of it the global domain's own
propagation and deductions; visiting only columns with keys measured
neutral), the swap-remove's back-pointer writes (unlink 0.5-1.2 %), and on
nw04 the domain backtrack of `openNodesToQueue` (2.3 %, propagation
territory).

## Fixed-column dual export on large KKT node LPs (R63, 2026-10-30)

Census at `63398772b` (seed 0, `-r lp-lp -j 1`, node caps; throw-away rdtsc
census and the R60 anatomy instrument; report
`~/benchmarks/pin-node-lp-20261018/reports/R63-large-kkt-fixed-costs.md`).
R60 had put the column-dual export at 14-16 % of sp97ar's and sp98ic's B&B,
two thirds of it the fresh reduced costs of the fixed columns
(`exportColDual` -> `freshReducedCost`: c_j - sum_e y_{r_e} a_e over every
entry of each column with equal bounds; sp97ar 12.4k fixed columns and
291k nonzeros per export).  Nearly every node fills the export: 5000 of
5113 fills on a 5000-node sp97ar run come from `getBasis` (the fixed
columns' statuses take the sign of that reduced cost, R47), and the export
is read again by reduced-cost fixing, `complementarityRedcostTighten`,
`computeBasicDegenerateDuals`, `computeLPDegneracy` and the face point, of
which `computeLPDegneracy` and `complementarityRedcostTighten` read the
fixed entries' values (LP-fixed columns are always domain-fixed, but those
two test the value before the bounds).  So the fixed entries must stay
complete and exact; what changed is how they are summed.  On the KKT LPs
only 13-19 % of the rows carry a nonzero dual (sp98ic: those rows hold 9 %
of the fixed columns' nonzeros, sp97ar 14 %).

Shipped (no knob; every export entry bit for bit the previous one):
- the fixed columns' sums run row-wise over the rows with y_i != 0 when the
  fixed columns hold at least twice those rows' nonzeros
  (`exportFixedRowwise`, `fixedRowwiseShare` = 2).  Ascending rows give
  every column its terms in CSC order; a skipped term with y_i = +-0 is a
  signed zero that leaves the running sum unchanged unless the sum is -0,
  which needs c_j = -0 with only +0 terms before -- such columns are summed
  column-wise (a unit test fails with "-0 vs 0" without that rule).  The
  scatter adds into every column of those rows from a copy of the costs
  without a status branch (the branch cost 3.8 ns per entry);
- the row-wise sums are tried only when the last export's fixed columns
  held at least `fixedRowwiseTry` (4) m nonzeros, so LPs with small fixed
  parts keep the plain pass without its O(m) dual scan;
- the column- and row-dual exports multiply by the inverse scales: the
  scales are powers of two, so x / 2^k and x * 2^-k round to the same
  double whenever 2^-k is one (checked per LP; otherwise they divide).

Shadow checks against the pre-R63 formulas (every column- and row-dual
export entry, 12 instances, ~140k exports and 150M row-dual entries) and
`hbs_unit_pin_dual_simplex` (`testExportRowwiseBitwise`, 1350 forced
row-wise exports with 1626 c_j = -0 fixed entries) found no difference.
Export per 8000 nodes (anatomy, seeds 0 / 1): sp97ar 3.36 / 3.15 s ->
1.77 / 2.04 s, sp98ic 3.20 / 3.11 s -> 0.99 / 1.36 s; the try gate takes
h80x6320d's and pg5_34's export bucket down 21 % and 19 % (the row-wise
attempt's O(m) dual scan had cost them ~1 % of B&B).  Effect of the tip
against `63398772b` (seeds 0-4, arms concurrent; 60 / 60 trees identical
under node caps, `-r mip-lp` and plain HiGHS 28 / 28): at the 300 s limit
sp97ar reaches 1.085x the nodes (5 / 5 seeds, LP iterations 1.075x),
sp98ic 1.180x (5 / 5, 1.170x), h80x6320d 1.004x (5 / 5); under node caps
B&B shifted geomean 0.981 (13 wins / 4 losses beyond 2 %), sp98ic 0.855,
mod010 0.956, enigma-0.9 0.983, neos-686190 1.017, the rest 0.990-1.003
(sp97ar 0.994 in this panel, 0.96 in the two earlier ones: its capped runs
spread 41-68 s across placements for the same code).

Not changed, with the numbers: the Optimal verification after one pivot
is the pivot's own y move (285 us per call on sp97ar, 173 us on sp98ic;
8-9 % of their B&B; R45 / R48 closed it as bitwise work) and a row-wise
reduced-cost pass in the full verification on sparse A gave nothing
(pg5_34 5.42 -> 5.46 G cycles); h80x6320d's refactors (15.6 % of its B&B)
are all the 64-update trigger (5097 of 5101; 0 activation refactors), so
none is restore-driven (R67 below changed the trigger).

## Lambda-cleanup lane after its iteration cap (R64, 2026-10-31)

Behaviour round on the solves the lane hands to the native solver at its
cap (max(1000, 3 x EWMA of its Optimal iterations), R6); report
`~/benchmarks/pin-node-lp-20261018/reports/R64-cleanup-lane-cap.md`.
R60 had put 39 % of nursesched-medium's B&B and 31 % of cmflsp50's in
the native finish after the cap.

Census (tip `bf29ab001`, seed 0, 300 s, a throw-away per-call record of
the lane and the native finish): the capped calls are two populations.
W1, the huge LPs (nursesched-medium, s250r10, supportcase6, part of
co-100): cold starts (slack, or the native basis after a fallback) whose
native finish runs into the 10000-iteration limit -- 67 s of 284 s B&B
on nursesched (11 calls, no pick ever changed), 116 s of 177 s on
s250r10; the back-off (R31) then skips the next 2^k - 1 calls.  W2, the
medium-hard LPs (air05-0.5, cmflsp50, eilB101, OR30x250-0.25): the native
finish reaches Optimal (median 643-1102 iterations on cmflsp / air05, 68
on OR30x250), 57 s / 81 s of B&B, and the cleaned duals change the pick
on 97-98 % of those calls (OR30x250: 4 / 491).  On cmflsp50 each finish
also made the next call a cold restart from the native basis (452 cold
restarts, 281 of them capped again).  The lane's iteration is 0.4-0.5x
the native one there (cmflsp 0.105 vs 0.227 ms, air05 0.096 vs 0.19 ms).
co-100 mixes both: 6 futile finishes (61 s) and 7 Optimal ones (48 s,
5-7k native iterations) that give it the overlay incumbent.

Shipped (no knob): warm lambda-cleanup solves get the floor 5000 instead
of 1000; cold starts and the face LP (`kLpHintFaceLp`, a class marker
with `kLpHintBilevelCleanup`) keep 1000.  The lane then finishes the W2
re-solves itself (lane-only screen: cmflsp 242 / 252 of the > 1000-
iteration warm calls Optimal, mean 2400-2900 iterations; air05 456 / 461,
~2000), and W1 is untouched (its capped calls are all cold starts).
Seed panel (8 time-limited big-LP instances x seeds 0-4, arms
concurrent, 300 s): air05-0.5 nodes 1.16, gap 8.27 -> 7.90 % (4 / 1);
cmflsp50 nodes 1.33 (4 / 1); co-100 gap unchanged on 5 / 5; eilB101
(solved) B&B 0.976 (1 / 1); OR30x250 nodes 1.008; nursesched-medium,
s250r10, supportcase6 same trees; 14 wins / 4 losses of 40 runs, no
instance losing on a majority of seeds.  Controls: the cap fires on
mod010 / l152lav / nw04 only (first calls and a few warm ones): B&B
0.995 / 1.008 / 1.015 at their node caps (5 seeds, 7 / 15 identical);
cap6000-0.9, enigma-0.9, OR10x500, 2AP05, lseu-0.9 bitwise.

Rejected ([measured negatives](measured_negatives.md)): capped = futile
(always, or after k consecutive futile calls), a higher floor for every
solve (3000, 10000), other warm floors; not built: ranking from the
lane's point at the cap (it stops in the dual phase on most capped
calls), bounding the native finish by the node LP's work (R31 / R34).
The lane's primal phase 2 (43 % of its iterations on air05, 50 %
mod010, 84 % nw04) is mostly cost-edit shift removal after a dual phase
(air05, mod010) or primal entries (nw04); every lever there moves the
returned vertex (R52 / R53), so R76 made its kernels cheaper bitwise
(below).

## Refactor trigger on large LPs (R67, 2026-10-31)

Behaviour round on the 64-update cap; report
`~/benchmarks/pin-node-lp-20261018/reports/R67-refactor-trigger.md`.
Census at `877c09eb4` (seed 0, 300 s, throw-away rdtsc instrument per
engine: refactors by reason, build and recompute cycles, cycles per
iteration and per solve binned by the eta count): on h80x6320d (m =
9137) the cap ends 29285 node epochs at 1.43 ms each and 127189 lambda-
cleanup epochs at 0.43 ms each -- 14 % and 19 % of B&B -- while an
iteration costs 50k (node) and 5.4k (lane) cycles and grows by 29 and 6
cycles per accumulated update.  With the cap at 256 the measured break-
even epochs are 518 (node) and 630 (lane) updates.  Everywhere else the
measured break-even epoch is short: 77-115 updates on mod010, neos-686190
and nw04 (gain at most 1-3 % of an iteration), <= 70 on OR10x500's node,
OR30x100, cap6000's FT lane, enigma, pg5_34, eilB101; FT epochs grow
their U pass per update (mod010 lane 4.56 -> 5.70 M cycles per solve from
t < 16 to t >= 128).

Two findings shaped the rule.  First, past the cap the engine still runs
fresh values (x and d from the factor, then a full verification) every
64 iterations (E2), so a longer epoch saves the factor build B, not the
whole R the cost rule charges (B is 45-90 % of a refactor).  Second, an
activation set `itersSinceFresh_` to the restored epoch's update count,
so with epochs past the cap every solve after a restore ran fresh values:
on sp97ar / sp98ic (one iteration per node) that cost more than the
saved builds (sp98ic profile: `recomputeDuals` 1.1 -> 4.9 % of the
samples, `verifyFullPass` 1.4 -> 3.8 %).

Shipped (no knob; `Tolerances::extendRelative` = 1/16,
`extendRelativeFloor` = 2.5e5 units):
- `BasisFactor::extendPastCap`: below the R11 gate (build >= 3e6, cost
  rule against R, unchanged) an FT or full PFI epoch with B >= 2.5e5 runs
  past the cap while kappa (t S_t - P_t) < min(1, (t / 64)^2 / 16) B, up
  to 256 updates.  At the cap the overhead must be below B / 16 (a
  break-even epoch of >= 256 updates under linear eta growth); the bound
  then grows with t^2, i.e. the epoch stays on the overhead track it
  started on.  The floor keeps the small and mid-size LPs on the cap
  (their builds average <= 2.2e5 units: cap6000 3e4, mod010 2e5,
  OR10x500 1.6-2.2e5, interKP 1.2-1.7e5; the paying bases >= 2.9e5); the
  B / 16 gate keeps the large bases whose overhead grows fast there
  (neos-686190, air04/air05, eilB101: 0 % of their cap refactors pass).
- `Checkpoint::sinceFresh`: `activateRows` counts the checkpoint's own
  iterations since fresh values for an epoch past the cap (at or below
  the cap the old count, so nothing else changes).

Where it fires (share of cap refactors passing the gate, seed 0): h80x
node 79 %, lane 99 %, probe 63 %; cmflsp50 lane 69 %; nursesched-medium
node 60 %, lane 26 %; sp97ar lane 65 %, probe 80 %, node 8 %; sp98ic lane;
nw04 lane 11 %.  (With a floor of 1e5 it also passed on OR10x500 2-7 % and
interKP-500-100-2-2 node 12 %, which only moved their trees.)
Seed panel (17 instances x seeds 0-4, arms base / R67 / base again as the
control, concurrent per instance and seed, 300 s): nodes at the limit
h80x6320d 1.230 (5 / 5 seeds, gap better on 5 / 5), cmflsp50 1.184
(5 / 5), nursesched-medium 1.113 (5 / 5), nw04 1.029 (gap better 3 / 2);
sp97ar 0.984 (2 of 5 seeds beyond 2 %), sp98ic 0.989 (its lane extends;
0.4-1.8 % fewer nodes on every seed at an identical gap), mod010 0.991 and
co-100 0.920 (one moved seed each), air05-0.5 0.993; solved instances B&B
0.998-1.013; trees identical on cap6000-0.9, enigma-0.9, OR30x100, pg5_34,
eilB101 (and, under node caps, lseu, 2AP05, air04-0.1, l152lav,
interKP-500-100-3-1, mod010, neos-686190).  This panel ran the floor at
1e5; against it 2.5e5 (five seeds, arms concurrent) keeps the gains
(h80x 1.239, cmflsp50 1.160, nursesched 1.125 vs base, 5 / 5 each), makes
interKP-500-100-2-2 bitwise again (5 / 5) and leaves OR10x500 (B&B 1.001)
and mod010 (0.999) neutral.
Plain HiGHS and `-r mip-lp` are identical on the standard check models.
The h80x lane's solve time per call drops 2.28 -> 1.32 ms (refactors
126k -> 41k at seed 0).

Measured and not kept ([measured negatives](measured_negatives.md)): a
256-update cap, the gate against R without a floor (q = 1/8, 1/4: air05,
nw04, sp97ar seed-robust losses; it also moves cap6000, pg5_34, air04),
the B gate at q = 1/8, the gate without the checkpoint fresh count, and
kappa including the non-iteration solves.  The lane-only opt-in
`HBS_PIN_CLEANUP_EXTEND_MIN` (R34) is removed: its h80x gain is now the
default (lane time per call 2.28 -> 1.32 ms) and air04-0.1, its seed-
robust loss, stays on the cap.

## Node-route cutoff proofs (R77, 2026-10-31)

Tree-changing round (c-mechanics) on the cutoff proofs of the node route
(`cutoffTrigger` -> `cutoffProven` -> `lagrangianBound`); report
`~/benchmarks/pin-node-lp-20261018/reports/R77-node-cutoff-proofs.md`.
Census at `dc8515f92` (14 instances, seed 0, throw-away rdtsc instrument
with one record per proof, `r77/scripts/mkcen77.py`; trees identical to the
uninstrumented binary): the proofs are 11.6 % of B&B on h80x6320d, 4.3 %
cap6000, 3.8 % general30, 3.2 % 2AP05, 2.1-2.3 % OR30x100 / pb6 / sento1,
1.4-1.5 % OR5x100 / lseu, about 1 % mod010 / neos-686190 / interKP.  Per
proof: refinement 39 %, the long-double column pass 38 %, the BTRAN 14 %
(h80x).  The c^T x screen passes on every check on h80x (11269 / 11269);
6085 of the 11269 proofs fail, all with a finite bound below the cutoff,
never for lack of a claim.  What fails them is the relaxed-bound charge
tolP (sum |d~| + sum |y|): about 18.5 on h80x (cutoff 37418) against
screen margins of 0.1-17; the raw L(y) sits within ~1e-6 of c^T x.  A
failing check with a cost-shifted basic variable also runs the second
pass from the shifted costs; over 300k census proofs that pass claimed
171 times (pb6 83, sento1 82, OR5x100 3, OR30x100 1).

Shipped (knob-free, tree-changing):
- **Unrefined bound first** (`lagrangianBoundFrom`, `lagrangianBoundOfY`):
  a check against a finite target takes L(y) of the BTRAN y as it is (any
  y is a valid multiplier vector) and refines only when that y has no
  finite bound (an infinite-side d~_j above its rounding threshold), from
  the same BTRAN y.  In the census the unrefined bound decided every proof
  where it was finite exactly as the refined one (no claim lost, none
  gained); refinement mattered only through the infinite-side test (OR30x100
  962 of 60925 claims, lseu 859 of 5719, OR5x100 999, sento1 294, 2AP05
  169).  Claims are the same; their bound and exported duals differ in
  the last bits, and the duals feed the dual-bound proof, so trees move on
  some instances.  The limit bound (no target) still refines.
- **Failure estimate before the full check** (`cutoffPredictedBelow`):
  c^T x less the wrong-sign and relaxed-bound charges of the maintained
  reduced costs net of the cost edits, O(n + m), no BTRAN or matrix pass.
  The full check is skipped (and backs off as a failed one) when the
  estimate is below the cutoff by 5 % of its charges and the wrong-sign
  part is at most 5 % of the relaxed-bound part; it runs only where the
  last full check's charge (screen less bound) was at least half the
  screen's margin, so claim-only LPs never pay for it.  Shadow (proof run
  anyway, seed 0, 14 instances): h80x 2596 skipped checks, neos-686190
  1515, mod010 713, general30 497, lseu 113, all failures; pb6 1 / 335 and
  sento1 2 / 371 would have claimed (a cost-shifted basic makes the
  maintained duals differ from y0).  Not bitwise even where the estimate is
  exact: a skipped BTRAN changes the factor's solve-path history of later
  solves of the same class.
- `HBS_PIN_NODE_LP_REPORT` prints `PIN_NODE_CUTOFF` (checks, claims,
  screens, skipped checks, refined bounds) for the node backend.

Panel (`r77/tbl-P3.md`; `dc8515f92` vs the two levers, 14 instances x
seeds 0-4, same-L3 CPU pairs, both launch orders, node caps): B&B 0.987,
0 wrong statuses or objectives (native route `HBS_PIN_NODE_LP=0` 0 / 140);
h80x6320d **0.897** (0.878-0.917, 5 / 5 trees identical), neos-686190 0.971,
general30 0.985, cap6000 0.986, 2AP05 / OR30x100 0.987, OR5x100 0.990, pb6
0.991, sento1 0.994, interKP-500-100-2-2 0.997, mod010 0.998, lseu 1.044
(trees move: 0.848-1.286 per seed, nodes 1.051), sp98ic 0.990, OR10x500
1.003.  The unrefined bound alone: 0.990 (h80x 0.950); the estimate on top
of it: h80x 0.957, general30 0.991, others within noise.  `-r mip-lp` and
plain HiGHS are identical on the standard check models.

Not kept ([measured negatives](measured_negatives.md#cutoff-proof-passes-r77-2026-10-31)):
the row-wise d~ pass on row-sorted sparse A (bitwise; at most 0.25 % of
B&B, h80x slower when forced), a branch-free gather of the nonzero-y terms
(bitwise; slower everywhere), split charge sums and a branch-free side
select in the column pass (neutral).

## Refactor cost per build (R71, 2026-10-31)

Bitwise round on the cost of each refactorisation on the bases that stay
on the 64-update cap; report
`~/benchmarks/pin-node-lp-20261018/reports/R71-refactor-cost.md`.
Census at `6cb9c47a1` (seed 0, 300 s, throw-away rdtsc instrument per
engine, `r71/scripts/q71d.patch`): the refactor block (factor build plus
the recompute of x and d) is 11.2 % of B&B on mod010-0.5 (node 7.1, lane
4.0), 10.7 % on neos-686190 (node 7.0, probe 2.2, lane 1.5), 14.0 % on
OR10x500, 12.7 % on h80x6320d, 1-6 % elsewhere.  Per build on mod010's
node route (238 us build + 112 us recompute) it splits into the input
files of the minor 15 %, the singleton phase 13 %, Markowitz search and
eliminations 14 %, the four factor views 11 %, maps, classification and
allocation 9 %, compaction 4 %, and on the recompute side PRICE 9 %, the
x FTRAN 6 %, the y BTRAN 7 %, the rhs of x 3 %, logicals, objective and
infeasibility list 6 %.  The DSE weights are carried by position across a
rule refactor (nothing to reset); the eta file reset is < 1.2 %.
Consecutive factors differ in 2-4 % of their columns (mod010 51 of 1435,
neos-686190 40 of 2001, h80x 179 of 8867), 91-99 % of the (column, row)
pivot pairs recur, but the identical pivot prefix is only 2-15 % of k:
the Markowitz order is not reproducible from the previous factor.

Shipped (bitwise, no knob):
- **Epoch pool** (`BasisFactor::EpochPool`): an epoch held only by
  checkpoint marks was freed when the marks went, so 40 % of mod010's
  node builds (28 % neos-686190, 73 % h80x) ran on a newly allocated
  epoch (mod010 257 vs 205 us per build, neos-686190 337 vs 258).
  Released epochs return to a per-factor pool of 8 and the next build
  takes one from there (`epochAllocations()`, test `pool`).
- **Input prefetch**: the input pass of a build gathers the basic
  columns from the CSC, their first touch since the previous build; the
  column eight ahead is requested (`kInputPrefetch`).

Panel (12 instances x seeds 0-4, same-L3 CPU pairs, both launch orders,
node caps on the time-limited ones): B&B 0.994, 60 / 60 runs identical;
2AP05 0.983, enigma-0.9 0.987, OR10x500 0.989, mod010 0.991 (5 / 5
seeds below 1), neos-686190 0.994, nw04 0.995, h80x 0.996, eilB101
0.996, cap6000 0.997, lseu 0.997, interKP-500-100-2-2 0.999, sp97ar
1.002 (noisy); same-binary control 1.000 (instances 0.994-1.005, sp97ar
1.014).  Builds on a new epoch after the pool: mod010 node 40 -> 5 %,
neos-686190 28 -> 3 %, h80x 73 -> 6 %.  Plain HiGHS and `-r mip-lp` are
identical on the standard check models.

Not kept ([measured negatives](measured_negatives.md)): a label-space
singleton phase over a row file kept between builds and patched by the
changed positions (bitwise, but the build got slower: the phase read the
CSC and the row file cold instead of the freshly written compact copies).
Ceilings below 1 % of B&B on mod010 and neos-686190, not built: PRICE
memoisation by unchanged dual rows (0.23 / 0.81 %), an incremental rhs
of x (0.12 / 0.23 %), symbolic reuse of the Markowitz search (0.37 /
0.28 %; not provably bitwise).

## Refactor build (R86, 2026-11-01)

Bitwise round on the factor build itself; report
`~/benchmarks/pin-node-lp-20261018/reports/R86-refactor-build.md`.
Census at `a84dfdf89` (R71's rdtsc instrument `r71/scripts/qt71.patch`,
seed 0, 150 s), build components as % of B&B summed over the node, lane
and probe routes: the singleton phase 1.2-2.9 % on six instances
(cmflsp50 2.88, mod010 1.78, h80x6320d 1.75, air03 1.52, interKP-2-2
1.21, neos-686190 1.17), the input files 1.5-4.0 % on six, the Markowitz
eliminations 1.0-4.5 % on five (interKP 4.48, OR30x250-0.25_9 3.39,
cmflsp50 2.54, OR10x500-0.50_10 1.71, mod010 1.02), the Markowitz search
1.6-2.7 % on three (interKP, OR10x500, cmflsp50), the four views 1.2-2.5 %
on two.  A replay lab (`r86/lab/`: 2261 builds dumped from eight runs,
the base builder in its own namespace beside the new one, every output
compared bit for bit, cycles per phase) split the Markowitz work: on
OR10x500 the Schur update marked ~170 entries of each updated column for
~1.3 L rows, and every search rescanned ~40 row singletons whose entry
fails the threshold test; every build zero-filled the L and U entry files
(24 bytes per input entry, 2 MB on cmflsp50) before phase A overwrote
them.

Shipped (bitwise, no knob; `MinorFactor.cpp`):
- **Grow-only L / U entry files**: the build counts its own entries
  (`pushL` / `pushU`); the files are never cleared or re-zeroed.
- **Schur update by vector search**: for a column of >= 32 entries and a
  short L column (nL (len / 4 + 16) < 1.5 len) each L row is located with
  `findIndex` instead of scattering the column into the position map;
  rows are unique in a column and fills belong to other L rows, so the
  positions are the same.  `findIndex` resolves the lane of a hit and the
  tail below 16 entries with 4-entry compares instead of a scalar rescan.
- **Markowitz row scan**: a candidate whose column is longer than the
  best merit allows (merit (count - 1)(len - 1) needs no value) is
  skipped before its column is searched, and a row singleton whose entry
  failed the threshold test is remembered with its column's change count
  (`colVersion`, `rowFailCol`) and not tested again while that column is
  unchanged.  `colMax` is a cache of the current column, so leaving it
  stale changes no later value.

Replayed builds (kcycles per build, base -> shipped): OR10x500 894 -> 545,
OR30x250 376 -> 234, interKP 294 -> 236, neos-686190 899 -> 776,
cmflsp50 5081 -> 4716, mod010 410 -> 387, air03 444 -> 419, h80x 688 ->
659.  In situ (census on one CPU, same trees) the build fell from 9.19 to 6.93 %
of B&B on OR10x500 (node 514 -> 402 kcycles per build, probe 1359 -> 750),
6.64 -> 4.82 % OR30x250, 14.6 -> 12.2 % interKP, 6.69 -> 6.19 % air03,
13.2 -> 12.5 % cmflsp50, 7.41 -> 7.05 % neos-686190, 8.55 -> 8.33 %
mod010, 7.44 -> 7.26 % h80x; the input files, views and maps are colder
in situ than in the lab, and the singleton phase, input files and views
of the singleton-dominated bases kept their cost (no bitwise lever found,
see below).  Panel (8 instances x seeds 0-4, same-L3 CPU pair, both
launch orders, node caps on the time-limited ones): B&B 0.993, 40 / 40
runs identical (status, nodes, LP iterations, bounds, probe fingerprint,
engine and lane counters); OR30x250 0.984, OR10x500 0.986, interKP-2-2
0.991, air03 0.993, cmflsp50 0.993, h80x 0.997, mod010 0.998,
neos-686190 1.002; same-binary control 0.999 (instances 0.995-1.003).
Plain HiGHS and `-r mip-lp` are identical on the standard check models.

Verification: a shadow build ran the base builder beside the new one on
every refactor and compared rank, pivot maps, diagonal and reciprocals,
all four views, dependents, stats, the absolute pivot tolerance and the
A21 spill bit for bit: 0 mismatches over 177354 builds (the eight
instances node-capped, seeds 0 and 1) and the `hbs-test-pin-factor`
suite (2382 builds); a mutated tie
rule (`>=`) is caught on 1275 of the 2261 lab builds.

Not kept ([measured negatives](measured_negatives.md)): branch-free
singleton-phase loops, a branch-free input copy, prefetching the scatter
targets of the views and the row file, a row file of column positions
instead of values, and a branch-free compaction.

## Lean checkpoint copies on large KKT node LPs (R69, 2026-10-31)

Census at `80df8f89e` (seed 0, `-r lp-lp -j 1`, node caps; throw-away rdtsc
instrument in `DualSimplex::checkpoint` and `PinEngine`; report
`~/benchmarks/pin-node-lp-20261018/reports/R69-node-lp-checkpoints.md`).
The copy-before-mutate snapshot (`PinEngine::detach` ->
`DualSimplex::checkpoint`, lean form) cost 155 us per copy on sp97ar_0_100
(800 KB, 5.2 % of B&B) and 109 us on sp98ic_0_100 (590 KB, 5.7 %);
h80x6320d 2.2 %, cap6000-0.9 2.1 %, nw04-0.1 1.8 % (2 MB per copy), mod010 /
neos-686190 0.8-0.9 %, OR10x500 0.1 %.  50-66 % of every copy was the
O(n + m) scan for the bounds and costs that differ from the loaded model;
the copies of x and d were 11-17 % each, w 2-5 %, head + status 3-5 %; the
factor mark is a handle (its release frees old epochs: 5-17 % on h80x /
mod010).  Between two consecutive copies on sp9x only 0.03-0.08 % of head,
status and x and 0.3 % of w change, d 6-8 % (the pivot row), the bound
list 1.4-2.8 %; 97-99 % of the sp9x copies are destroyed without ever being
read (sp97ar 12106 of 12426, sp98ic 13052 of 13135; cap6000 52 %, h80x 69 %),
and every component is read by an activation.

Shipped (bitwise, no knob):
- **incremental difference lists** (`648a7faf5`): the engine keeps the
  bound / cost lists of the last checkpoint or activation and the variables
  any bound or cost writer touched since (`noteBoundCost`).  The next
  checkpoint re-compares only those (sorted, or put in order by a scan of
  their flags when long) and appends the kept runs between them: exactly
  the full scan's lists in the same ascending order, since a variable
  outside the dirty set has the bits the kept lists say.  Cost shifts and
  entry perturbations are not noted: their removal writes the base cost
  back, so a shift that starts from the base's bits changes nothing once
  undone (one that starts from other bits is noted; shifts outstanding at
  a checkpoint are re-compared and stay dirty for the next one).  Noting
  every shift made cap6000-0.9's checkpoints 1.9x slower (its entry
  perturbation touches every perturbed column at each solve).  Wholesale
  writers (load, phase 1, cold full bounds, row events through the table
  version) drop the lists; the next checkpoint scans in full;
- **streamed large copies** (`45d783e49`): head, status, x, d and w of a lean
  copy of at least 256 KB go out with non-temporal stores (no
  read-for-ownership of the recycled, cold destination; the live state
  stays cached).  Smaller copies stay cached: cap6000-0.9 activates most of
  its snapshots within a few nodes.

Checkpoint cycles (`HBS_PIN_TIMERS`, seed 0, same caps; base -> lists ->
lists + stream, G cycles): sp97ar 4.89 -> 2.26 -> 1.60, sp98ic 3.59 -> 1.68 ->
1.02, h80x6320d 2.25 -> 1.46 -> 1.17, nw04 2.19 -> 1.29 -> 1.03, mod010 1.16 ->
1.04 -> 1.00, cap6000-0.9 0.69 -> 0.48-0.59.  Same-L3 pair panels (both
launch orders, seeds 0-4, R60 node caps, 40 / 40 trees identical in each):
lists vs base B&B 0.992 (sp98ic 0.969, sp97ar 0.987, nw04 0.990, h80x6320d
0.995, cap6000-0.9 / OR10x500 0.996, neos-686190 1.000, mod010 1.003);
stream vs lists 0.995 (sp98ic 0.985, sp97ar 0.990, neos-686190 0.995,
h80x6320d 0.996, nw04 0.998; the unstreamed cap6000 / OR10x500 1.000 /
1.002, mod010 0.995); a same-binary control pair 0.999 (one sp98ic seed
0.973).  Bitwise: a shadow build compares the kept lists with the full
scan at every checkpoint (551k checkpoints on 33 runs, 0 mismatches); 12
instances x seeds 0-4 with probe fingerprints, cleanup iterations, pivots
and snapshot counts 60 / 60, `-r mip-lp` and plain HiGHS 36 / 36;
`hbs_unit_pin_dual_simplex` checks the checkpoint round trip after every
cost-edit round and in the row-event fuzz.

Not built: the delta of the remaining copy.  Against a mirror of the
previous copy (no hooks in the engine) the compare alone costs 1.7-2.9x the
streamed copy (sp97ar 165k vs 93k cycles per copy, sp98ic 99k vs 56k, h80x
134k vs 77k, nw04 667k vs 256k, neos-686190 107k vs 37k).  An undo log fed
by the writers of x, d, w, head and status (about 140 sites in the kernels)
would bound it by the streamed copy: 1.4 % of sp97ar's B&B, 1.3 % sp98ic,
under 0.5 % elsewhere, before its own cost (3357 changed entries per copy
on sp97ar, the pivot row of d) and the chains' materialisation at the
activations and snapshot exports.

## Lane primal phase 2 kernels (R76, 2026-10-31)

Bitwise kernel pass on the cleanup lane's primal phase 2
(`DualSimplex::primalPhase2`), the dual side's R57 counterpart; report
`~/benchmarks/pin-node-lp-20261018/reports/R76-lane-primal-kernels.md`.
Census at `a80ce2db4` (seed 0, node caps, throw-away rdtsc laps per
kernel, `r76/scripts/mkq76.py`): the phase is 37 % of B&B on air05-0.5,
16-17 % on mod010-0.5 and eilB101, 11 % OR30x250, 10 % nw04, 7-8 % air03,
cmflsp50, enigma-0.9 and l152lav, 3-5 % on lseu, 2AP05 and neos-686190.
Its alpha columns are dense: 55-99 % of m on 9 of the 12 lane LPs (air05
3100 of 3578 positions per iteration, nw04 5783 of 7919).  Of the phase,
50-68 % is factor work shared with the dual loop (FTRAN of a_q 16-39 %,
refactor and recompute 7-21 %, BTRAN 2-15 %, eta append 3-10 %, PRICE
0.4-5 %); the primal-own kernels are the rest: ratio test 9-23 %,
updates, marks, verification touches and DSE weights 8-24 %, dual update
0.5-9 %, bound flips 0.4-4 %, pricing 0.3-6 %, candidate rebuild 0.3-5 %.

Shipped (bitwise, no knob):
- **Ratio test pass 1 in two forms.**  On the dense columns the rate's
  sign, the tiny-rate test and the bound's finiteness decided a branch per
  entry; where those outcomes change often along alpha (0.43-0.50 sign
  changes per entry on OR30x250, air05, eilB101, lseu, 2AP05) the
  branches mispredict.  There two out-of-line loops (`primalRatioCandidates`,
  `primalRatioBound`): A keeps the blocking candidates through masks
  ((x - up) - tol computed as (x - up) + (-tol), the same IEEE operation)
  and lists the degenerate candidates the lazy perturbation moves, which
  are perturbed afterwards in scan order (each variable occurs once: same
  draws, same bounds); B divides.  Where the pattern is regular the
  branching scan is cheaper and stays (0.13-0.37 changes per entry on
  nw04, cmflsp50, mod010, neos-686190, l152lav, air03, enigma-0.9).
  The branch-free form counts the sign changes; it runs while they
  exceed 0.4 per entry and on every 16th scan to re-measure.
- **One pass over alpha per pivot** for the primal update, the
  verification touches (same list order), the infeasibility marks that
  used to follow the factor update (position r with q at x_q + step, as
  those marks saw it) and the DSE weights, every array through a local
  pointer (stores through member arrays forced their pointers to be
  reloaded per entry); the bound-flip loop likewise.
- **Dual update and pricing without data-dependent branches**: the Devex
  weight is stored as max(new, current) (what weight() would return
  anyway) and the candidate test is `Phase2Test` (phase2Violated over
  hoisted arrays with `kWrongSideMask`, while no ray exemption exists);
  the candidate rebuild tests only the variables `wrongSignBits` flags,
  in ascending order (same list).

Verification: a shadow build recomputed every kernel with the old code on
copies (ratio candidates, exact ratios, the Harris bound, perturbation
draws and bounds; x, objective, marks, touch lists, DSE weights; reduced
costs, Devex weights, candidate lists; the pricing pick; the rebuild
list): 0 mismatches on 12 instances (a mutation build with three
deliberate rounding / logic changes is flagged in every kernel touched).
Lane replay (11 traces captured at the base, best of 3 x 3 passes): us
per call 0.969-0.984, geomean 0.977, identical iterations; per kernel
(census replay): ratio 0.64-0.98, updates 0.78-0.97, dual update
0.54-0.70, rebuild 0.21-0.36, flips 0.79-0.89, the phase 0.89-0.98.
Paired panel (pair 21:22, both launch orders, seeds 0-4, node caps): B&B
0.995 over 50 pairs, 100 / 100 runs identical (status, nodes, LP and
lane iterations, bounds); air05-0.5 0.983, eilB101 0.984 (5 / 5 seeds
each), air03 0.990, OR30x250 0.992, nw04 0.993, mod010 0.997, l152lav
0.998, enigma-0.9 1.001; the two OR controls without a lane 1.007 /
1.009: the node route's `primalCleanup` is byte-identical but moved by 16
bytes modulo 64, and its CHUZC loop runs 9 % slower there (sampler, same
code; a layout effect that the next change to the file may undo).
Same-binary control (seeds 0-1): 1.003, the two OR controls 1.001 /
1.002.
Plain HiGHS and `-r mip-lp` identical on the standard check models.

## Node-route primal cleanup after shift removal (R75, 2026-10-31)

R73 found `DualSimplex::primalCleanup` (the primal simplex that repairs the
dual infeasibilities left when the cost shifts are removed at the end of a
node solve without cost edits; Dantzig pricing over all n + m columns) at
18-28 % of B&B on the OR5x500-0.50 / OR10x500-0.50 cells and 12 % on
OR10x250-0.50 (report
`~/benchmarks/pin-node-lp-20261018/reports/R75-node-primal-cleanup.md`).

Why the cleanups occur (census at `a80ce2db4`, OR5x500-0.50_3 seed 0): 350
of 3407 node solves end in a cleanup of 190 primal iterations after about
100 dual ones; their violators are wrong signs of 1e9-1e10 tolD, not
perturbation-sized ones.  About 13 % of the warm node solves start with a
dual phase 1 pending: bound edits that unfix columns give them fresh
reduced costs far on the wrong side, and the adaptive phase-1 choice
(mode 3) leaves those to its phase 1.  The entry perturbation's repair pass
then shifts every wrong sign, those included, so the phase 1 finds nothing
to do and the primal cleanup does its work.  Making the repair respect the
pending phase 1 (and, as a second variant, using the artificial box as the
phase-1 side) cuts the node cleanups tenfold and the LP iterations by 20-30
%, but the phase-1 paths cost most of it back and the trees move: neither
passed the five-seed panels (OR geomean 0.970 / 0.924 with seed-robust
losses on OR10x500-0.50_8 and OR10x250-0.50_1, mod010 1.119 / 1.035; see
[measured negatives](measured_negatives.md#node-route-primal-cleanup-after-shift-removal-r75-2026-10-31)).

Nothing shipped.  The bitwise alternative, CHUZC over a maintained
violation list (same maximum, ties to the lowest index, rebuilt after every
recompute), is identical on 57 / 57 panel pairs and 1.69M shadow-checked
CHUZC calls but buys nothing (B&B 1.001): the pivot rows of these LPs are
dense, so re-testing the columns a pivot touches costs what the full scan
did.  Open: the phase-1 path itself (cold restores and per-iteration cost
after the artificial box on OR10x500-0.50_8; the auxiliary phase 1's
start / end passes), which is what a cleanup-free route has to beat.

## Nearer start and the artificial-box phase 1 on pair-tree node LPs (R79, 2026-11-01)

Report: `~/benchmarks/pin-node-lp-20261018/reports/R79-or-phase1.md`.
R75 traced the OR cleanups to warm node solves that start with a dual
phase 1 pending.  Where those come from (census at `d44dba5d1`,
OR10x500-0.50_8 seed 0, `HBS_PIN_START_LOG` plus a throw-away class
census): a node taken from the queue keeps no basis (`installNode` pushes
it without one) and `openNodesToQueue` reinstalls the basis of the
highest stack node, so the node is solved from the previous plunge start,
a checkpoint restored by tag and diffed against the node in full.  That
state carries pair fixings the node does not have: 2313 such solves unfix
110 pair rows each (equality -> one-sided), 102 of them with a fresh
reduced cost beyond 100 tolD on the side the freed bound left infinite,
and take 679k of the 907k node-route iterations.  The unfixed reduced
costs are not stale: they are the true reduced costs of that basis, so
no repair at the edit can avoid the work; only a different start can.

**Nearer start** (replaced in R88 by the parent start, see the next
section; this paragraph records what R79 built) (`HighsLpBackend::pinNearerStart`, before
`makePinUnique` on every pair-tree node solve that does not continue the
edit log; not on probe solves): the start's wrong-signed unfixes are
counted from its fixedness and the node's bounds
(`PinEngine::startDistance`; the reduced costs recomputed from the
state's logical duals by `DualSimplex::freshReducedCostRatio`, as
`applyBound` will compute them; boxed node bounds do not count, they are
placed by sign).  When there is at least one, every cached checkpoint of
the same generation and row set is scored by wrong-signed unfixes plus
fixings the node adds (popcount over fixedness bits, cached per snapshot)
and the lowest score below the start's becomes the start (a tag hit on
that entry).  Cold restores keep the basis the tree asked for (it is
installed at the node's own bounds).  Solves without a wrong-signed unfix
are untouched, so trees without them stay bitwise (mod010, nexp, cap6000
in the panels).  On OR10x500-0.50_8 seed 0: 1881 triggers, 1816 starts
moved, wrong-signed unfixes 229k -> 14k, node-route cycles 68 -> 36 G,
B&B 37.2 -> 25.1 s.  Reported in `PIN_NODE_SPARSE_CACHE` as
`nearer=moved/triggers wrong_unfix=before->after`.

Measured and rejected scores (seed-0 screens, 21 instances): the
fixedness Hamming distance (unfix + extra) chooses starts that cost more
where the unfixes are right-signed (interKP-500-100-2-2: 108 unfixes per
restore, 9 wrong-signed in all; restore iterations 48.5k -> 70.7k, B&B
1.24); lexicographic (unfix, extra) picks fixing-free ancestors with many
fixings to add (OR10x250-0.50_1 1.22); the wrong-sign score on every
non-incremental solve, not only those with a wrong-signed unfix, moves
trees without a pending phase 1 (lseu 1.68, cap6000 1.15 with 38k
moves); moving cold restores too was neutral (geomean 0.898 vs 0.895).

**Artificial box as the adaptive phase-1 side** (R75's L3, here
`DualSimplex::phase1ArtificialBox`, set only by the pair-tree node
workspace): below `phase1LargeRows` mode 3 places artificial bounds where
it ran the auxiliary problem.  After the nearer start the wrong signs
that still reach a phase 1 are few per solve (OR10x500-0.50_8: 14), and
the box finishes those solves in 111 iterations at 58k cycles where the
auxiliary phase 1, the cost shifts and the primal cleanup after shift
removal took 265 at 63k (B&B 25.1 -> 20.9 s).  Without the nearer start
the same change only traded iterations for cost (254 iterations at 114k
cycles vs 372 at 75k: the box's M = 1000 max|x| on ~119 placed bounds per
solve made the alpha rows 2.5x denser) and its cold restores ran 2x
longer, which is why R75's L3 failed on OR10x500-0.50_8.  The cleanup
lane keeps the auxiliary problem (on mod010 every lane solve runs a phase
1; the box took the same lane cycles and moved the tree at the node cap,
R75's mod010 1.035) and so does the MIP workspace (`-r mip-lp`
identical).  R75's L1 (the repair leaves pending wrong signs to the phase
1) is not needed: below `phase1LargeRows` nothing is left pending any
more.

Paired both-orders panel, seeds 0-4, 13 OR cells + 8 controls
(`r79/tbl-P2.md`, base `d44dba5d1` vs both levers `919b24236`): all
instances 0.842, OR cells geomean 0.762 (OR10x500-0.50 0.58-0.77,
OR10x250-0.50 0.69 / 0.72, OR5x500-0.50 0.79-0.93), h80x6320d 0.912
(LP iterations 0.59), 2AP05 0.984, interKP 0.997, cap6000 0.995, mod010
and nexp identical on all seeds, enigma-0.9 1.018, lseu-0.9 1.011 (seeds
0.52-2.64 at equal node totals); 0 objective disagreements, 320 Optimal
runs equal to the native route's optimum.  The nearer start alone
(`tbl-P1.md`): all 0.893, OR 0.84.  The box on top of it (`tbl-P4.md`,
paired against the nearer start alone): OR 0.908, every OR cell faster
(0.84-0.99), the controls identical on 5 / 5 seeds (lseu, 2AP05 4 / 5);
same-binary control pair 1.001 (42 / 42 identical).

## Parent start for queued pair-tree nodes (R88, 2026-11-10)

Report: `~/benchmarks/pin-node-lp-20261018/reports/R88-h80x-repair.md`.
R79's nearer start cost h80x6320d_0_100 a quarter of its gap at the
time limit (R84: worse on 10 / 10 seeds, same incumbent, weaker dual
bound).  Census at `dff206879` (seed 0, start logs with a hash of the
primal values and of the basis per solve): 1409 starts would leave a
wrong-signed unfix and 1378 moved, at 5.6 -> 4.1 wrong signs but 225 -> 81
fixings to add per move, so the score's second term chose them (605
moves left as many wrong signs or more).  The first moved start returns
the same primal point and objective on another basis of the degenerate
optimal face; 39 continuation solves later the plunge below it reaches
another alternative optimum at the same objective, and from there the
branching differs.  With the nearer start switched off in the same
binary the ten-seed gap is the old binary's (0.695 vs 0.698 %, tip
0.868 %), so the whole loss is the start choice; the artificial box is
not involved.  Two effects: the moved trees prune more by bound in
plunges (cutoff claims 0.36 vs 0.28 per node on seed 0, 43.7k vs 21.6k)
and close less bound; and on the seeds whose root rounds append 14-16
dense cut rows (5, 6, 9: factor Markowitz 700 vs 70) the moved trees run
rho rows 6-7x denser per iteration (BTRAN 31.6 vs 5.0 k cycles,
PRICE 38 vs 5.5 on seed 5), 1.6-2.1 ms per solve against 1.0.

**Parent start** (`HighsLpBackend::pinParentStart`, where the nearer
start ran): the search records with every queued node the state its
parent's basis came from (`LpStartTag` in `HighsNodeQueue::OpenNode`;
`LpSolverInterface::keepStart` at branching and queueing,
`releaseStart` when the node's stack entry goes, `preferStart` when
`installNode` takes the node up; no-ops by default).  The pin backend
holds those states outside the checkpoint cache, at most 512 MB /
`PinEngine::startBytes()` of them (R97; R88-R96 divided by
`PinEngine::bytesBound()`, a full checkpoint plus full export buffers per
state), the oldest keep evicted first.  R96
(R91 S1, S8): the 512 MB also bound the honest bytes of the kept states
(the budget was 256 MB while the count was the only bound; the honest
256 MB held a third of the parent starts on h80x6320d and cost 3 % of
its gap, so the constant is 512 MB, about the state the accepted
campaign `19e130bd7` held: `measured_negatives.md`)
(each checkpoint, factor epoch -- L/U, eta file, maps, A21 copies -- and
LP table once, `pinlp::PinMemoryTally`; the bound is on what the kept
states add beyond the cache; one recount every max(64, entries / 4)
records + keeps, about 1 ms per 4000 entries), and a
kept state is released once no node names it any more: `keepStart` sets
the tag's holder (`LpStartTag::holder`), every copy of the tag (the open
node, the node on the search stack, a child that inherited it) keeps it,
`HighsNodeQueue` drops the tag of a node it prunes, and each recount
sweeps the states whose holders are all gone before it evicts a live one
(the state named for the next solve is never evicted).  Before, a keep
of a node pruned in the queue, closed with its subtree or taken up by
another worker was never released, and the bound counted
`PinEngine::bytes()` only, which charges neither the factor epoch a
checkpoint keeps alive nor its LP version.  The cache, the kept states and
the live states are tallied together (every shared object once) into
`HighsLpBackend::retainedBytes()` (`LpSolverInterface::retainedBytes`, 0
by default), which `HighsMipSolverData::memoryStop` adds, over the
workers' LPs, to the open-node estimate it compares with
`mip_max_tree_memory`.  `PIN_NODE_SPARSE_CACHE` reports `retained_mb`
(last recount), `retained_peak_mb`, `cache_peak_mb`, `kept_peak_mb`,
the epochs and tables of the peak, `kept_dead` (released, no holder),
`kept_evicted` (live, by the bounds) and `cache_byte_evictions`.
R97: on LPs of a few hundred rows a kept state was ~90 % factor epoch
(sento1.dat-50, 177 rows with its cuts: 228 KiB per state, of which the
epoch 207 KiB -- eta file 425 KiB of capacity per epoch, 2.4 kept states
per epoch --, the lean checkpoint 11.6 KiB, export buffers 7 KiB; RSS 600 MB
against a 556 MB tally, so the bytes were real; R99 puts that capacity of
the retired epochs to sleep, bitwise: see the R99 section), and 512 MB held 2336
states where the count bound alone had held 6742.  Over the byte bound
every kept state that no cache entry or live slot shares now first gives
up its factor mark and export buffers (`PinEngine::releaseForStart`,
`HighsLpBackend::pinReleaseKept`, a stamp cursor skipping the records
already released); a released start is claimed through
`DualSimplex::activate`'s invalid-mark path (refactor from the
checkpoint's basis, its values kept), so it is still the parent's vertex.
The recount splits the kept bytes into released states and the rest, and
the same round evicts the excess left at the released states' average
size (one verifying recount, as before R97).  The count bound is 512 MB /
`PinEngine::startBytes()` (a released lean state: engine, checkpoint and
its status / value arrays): `bytesBound()` charged every state a full
checkpoint and full exports and held pg5_34_50_50 at 4700 states; the
R40 maxima it read are deleted.  The tally reads a checkpoint's bytes from
`Checkpoint::heldBytes`, stored by `DualSimplex::checkpoint` next to the
tally mark (one cache line per kept state; cap6000's recount 0.97 s per
60 s at 15.6k states).  A pooled checkpoint drops its mark too (it pinned
its epoch until reused).  `PIN_NODE_SPARSE_CACHE` adds `kept_released`.
Measured on the R97 seed panel: `R97-kept-budget.md`.  When
a node solve off the edit log would leave a wrong-signed unfix
(`PinEngine::wrongSignedUnfixes`, R79's count) and the named parent is
still held (kept or cached), it is the start; else the start stays.  The
parent carries no fixing the node lacks, and its basis continues the
node's lineage as the continuation solves of a plunge do.  Starts
without a wrong-signed unfix are untouched, so trees that never need
one stay bitwise (cap6000 seed 0, mod010, nexp, nw04, sp98ic); `-r
mip-lp` and plain HiGHS hold no pin states (identical).  Counter:
`PIN_NODE_SPARSE_CACHE parent=starts/triggers/held/named kept_peak
wrong_unfix`.  OR10x500-0.50_8 seed 0: 1928 parent starts of 1928
triggers; h80x6320d: 121-133 of 1366-1582 (kept_peak 228 at 1.1 MB per
state), the rest keep the old start.

h80x6320d_0_100, 300 s, seeds 0-9 (gap %, old = `d44dba5d1`, tip =
`dff206879`): old 0.675-0.726 (geomean 0.698), tip 0.821-0.911 (0.868),
parent start 0.638-0.699 (0.666), every seed below old; the dual bound
at the limit 37169 on average against old 37157 and tip 37094.  Paired
panel against the tip (seeds 0-4, both orders, `r88/tbl-P1.md`): OR
0.50 cells 0.695-0.948, geomean 0.859 (every cell faster; 51 / 55
seeds faster by more than 2 %, 3 slower), cap6000 1.012 (trees moved on 4 / 5 seeds by
rare triggers), interKP 0.990, lseu 0.728 (its lottery, nodes 0.755),
mod010 / sp98ic / nw04 / nexp identical on 5 / 5 seeds at 0.98-0.99;
0 objective disagreements (260 Optimal runs vs the native route).

Measured and dropped (`r88/NOTES.md`; h80x 300 s seeds 0-2 gap %, OR
11 cells seed 0 B&B vs the tip): the nearer start accepted only when
it halves the wrong signs (0.72-0.76 %, OR 1.021), or only when it
reduces them (0.81-0.87 %); the parent also when it is nearer than a
start without wrong signs (R85's form: 0.74-0.79 %, OR 0.893; with no
scored fallback 0.67-0.68 %, OR 0.954); the parent first and the
halving nearer start as the fallback (0.647-0.649 % on seeds 0-2, OR
0.836, but seeds 5 / 6 / 9 0.790 / 0.747 / 0.790 against old 0.72:
the fallback's 1300 moves still lead those seeds into the dense-rho
regime); keeps only from the first trigger on (nodes queued before it
lose their parents: OR10x250-0.50_1 815 held of 1037, OR 0.949, h80x
0.738 %); restoring tag misses of `setBasis` from kept states (rare,
62-69 per OR10x500 run, but it moved cap6000's tree).

**Parent starts on dual-degenerate node LPs (R98, 2026-11-12).** On ic97_potential 81-90 % of the
nonbasic finite-range variables of a node LP have a zero reduced cost: every start (parent, stay, even the
same basis refactored) lands on another optimal vertex at the same objective, and the parent's vertex
keeps the parent's violated pairs (9.3 candidates at the next branching against 6.6-8.0 after a stay
start). Which start a trigger takes therefore moves the tree, not its cost (parent starts 13.6
iterations per solve against 38-43 for staying; the R97 rise from 4.05 to 4.93 iterations per node sits
in the continuation and restore classes of the moved tree). The face lane is off there (auto) and, when
forced, aligns the branching point but not the tree. No rule was found that keeps the parent's gains
elsewhere and the stay start's gains on ic97 without a loss (enigma-0.9 for the degeneracy gate):
`measured_negatives.md`, R98 entry. Note for old-vs-new checks: a worktree checked out to a new commit
without a rebuild keeps its old library (the R97 seed check on seeds 1-5 ran a pre-R96 build).

## Sleeping retired factor epochs (R99, 2026-11-12)

A factor epoch (`FactorEpoch`: the minor LU, the epoch maps, the eta file
and its row index) is recycled through the spare list and the epoch pool
(R71), and a recycled epoch keeps the capacity of the largest eta pool and
row pool it ever held.  The row pool never compacts (a growing row list
moves to the pool's end, R57), so on small LPs it holds 6-7x its live
entries.  At the retained peak of the tip (`f62aad5a1`, seed 0) the eta
and row pools of the tallied epochs held, capacity / live: sento1.dat-50
65 / 35 + 352 / 49 MB of 491 MB of epochs (943 epochs), pb6.dat-50 71 / 35
+ 320 / 51 of 474, OR30x100-0.50_9 42 / 22 + 205 / 32 of 307; air05-0.1
39 MB over the live entries, OR5x100-0.25_7 31, nw04-0.1 25, h80x6320d 8,
pg5_34 7, mod010-0.5 and cap6000-0.9 2.  The tally counts capacities and
those are resident (R97), so most of the 512 MB kept-state budget on the
small-LP cells was that overcapacity.

An epoch that is no factor's current one (`retireEpoch`: a refactor or a
restore replaced it) and is still pinned by checkpoints sleeps when the
adapter's memory check (`pinRecount`, with `PinMemoryTally::sleepRetired`)
meets it, if its eta pools hold more than twice their live entries and at
least 16 KB more (`FactorEpoch::trySleep`).  Sleeping keeps the eta pool's
live prefix and the row lists of the rows touched since the reset (packed
in that order), drops the BTRAN accumulators, and records every buffer's
capacity and size (`EtaFile::sleep`, `CompactEtaFile::sleep`).  A restore
wakes the epoch with its entries back at their places, a reuse by the next
build without them (the build resets the files); either way the buffers
come back at exactly the recorded capacities and sizes, unfilled
(`UninitAllocator`, `DoubleArray::resizeUninitialized`: every entry past
the live ones is written before it is read), so every later growth,
solve and byte count is that of an epoch that never slept, and the
untouched pages stay unresident.  Only the slot serials and counts are
read while asleep (mark validity).

The change is bitwise.  The kept-state byte bound binds on 9 of the 10
panel instances and the cache byte bound on air05-0.1 (40 byte
evictions) and mod010-0.5 (520), so a tally that shrank with the sleeps
would move trees; `FactorEpoch::bytes()`, which the bounds and
`retainedBytes()` read, therefore stays the figure from before (a
sleeping file at its awake bytes, the epoch object without its sleep
fields), and `residentBytes()` / `PinMemoryTally::resident()` are what is
held.  On the R99 panel (seeds 0-1; the time-limited cells node-limited at
about 0.75x their 300 s nodes) every run equals the tip in status, bounds,
nodes, LP iterations, ticks and every count of every `PIN_NODE_*` line.
Max RSS, tip / R99: sento1 587 / 342 and 575 / 315 MB, pb6 531 / 293 and
560 / 297, OR30x100-0.50_9 730 / 582 and 795 / 665, OR5x100-0.25_7
1009 / 943 and 1153 / 1033, air05-0.1 228 / 213 and 221 / 205; the large
LPs within 1-3 % (their epochs are mostly live LU and maps).  B&B on the
11 solved cells 1.002 (paired repeats at rotated CPUs: OR5 s0 0.996-0.998,
pg5_34 at 250k nodes 0.98-1.00); the sleeps cost 17-19 us each and the
wakes 14-25 us (0.13-0.47 % of B&B on sento1, OR30 and h80x, timers on),
booked in `mem_s` (sento1 0.21 -> 0.42 s, pg5 2.3 -> 2.8-3.1 s of 300).
Sleeping at retirement instead, and waking a reused epoch with its
entries and filled buffers, cost 1-2 % on sento1 and pb6
(`measured_negatives.md`).  `PIN_NODE_SPARSE_CACHE` appends
`resident_peak_mb`, `cache_resident_peak_mb`, `epoch_sleeps`,
`epoch_wakes`, `sleep_released_mb` and `sleep_gcycles` / `wake_gcycles`
(`HBS_PIN_TIMERS=1`).  Report:
`~/benchmarks/pin-node-lp-20261018/reports/R99-epoch-shrink.md`.

## Strict Farkas test on every lane (R94, 2026-11-10)

Until R94 the node lane and the probe route claimed Infeasible on the
exact Farkas inequality with the rigorous rounding margin only
(`strictFarkas = false`, "coordinator decision B"), while the cleanup lane,
the engine's cutoff proofs and native HiGHS require infeasibility with
every bound relaxed by the primal tolerance.  A node LP infeasible by 1e-8
but tolerance-feasible was then pruned by the engine where native solves
it, and the probe route turned the same claim into a fixing (review R91,
item S2).  R94 makes the relaxed test the only rule and removes the
member: with multipliers ybar fixed first, z = ybar^T A in long double and
the bound b_j each z_j pairs with, the claim needs
M + errM + tolP sum_j |z_j| / scale_j < 0 (M = sum z_j b_j, errM the
rigorous rounding bound of M; tolP / scale_j is tolP in scaled units), so
every bound, structural and row, may move by tolP in original units, as
in L(y) with `relaxedBound`.  A ray that fails it is not a claim: the row
is rejected for the solve, and when no other row resolves the solve ends
`Unreliable(unproven_infeasible)`, which the adapter declines to the
native route (never Infeasible).  `PIN_NODE_SPARSE_DECLINE` reports the
native statuses of those declines (`unproven_native=opt:..`).  Unit test
`testFarkasWithinTolerance` (hbs_unit_pin_dual_simplex): sum x_j >= k
with x_j <= 1 - eps is declined at k eps = 5e-7 (k = 10, 50; tolP 1e-7)
and claimed with a certified ray at eps = 1e-5 / 1e-6.

Seed-paired panel (15 instances, seeds 0-4, both launch orders, same-L3
pairs, 300 s): B&B 1.013 strict / base over 150 pairs, statuses and
objectives identical (0 wrong).  Unproven declines 338 -> 297125, 99.4 % of
them native Infeasible; 32 came back Optimal from native (all enigma-0.9,
0-7 per run), i.e. nodes the old rule pruned although they were
tolerance-feasible.  The cost sits on enigma-0.5 (B&B 1.199, 3513 declines
per run, about 1 s of decline path per run), every other instance within
0.990-1.005.  Report: `~/benchmarks/pin-node-lp-20261018/reports/R94-strict-farkas.md`.

## Per-solve costs on large KKT node LPs (R45, 2026-10-25)

Anatomy at `bfc20eab9` (seed 0, node caps, throw-away rdtsc instrument;
report `~/benchmarks/pin-node-lp-20261018/reports/R45-large-kkt-solve-costs.md`)
of the 5k-10k-row node LPs: sp98ic / sp97ar (6.6k / 9.4k rows, 1.0-1.2
iterations per solve, 1.1-1.6 ms) spend 80 % of a node solve outside the
pivots -- the entry perturbation 245-337 us (shift loop 67-93, BTRAN +
PRICE of the basic cost changes 123-171, repair scan 37-51), the shift
removal 206-279 us (BTRAN + PRICE 114-147, wrong-sign scan 57-83), the
incremental verification 278-381 us, the exit scan 106-152 us, the polish
check 38-48 us; h80x6320d (9.1k rows, 23 iterations) 40 %, nw04 (7.7k rows,
10 iterations) 38 % (its verification alone 1.1 ms: the pivots move y on
rows of thousands of entries), neos-686190 (5.5k rows, 20 iterations) 18 %.
The verification is not made dirty by the perturbation: 86 % of the rows
the two BTRANs mark come back with dy = 0 exactly and are skipped; its cost
is the pivot's own y move (sp98ic about 720 rows of rho, 1300 delta
columns per pass), the same with or without a perturbation.

Shipped without a knob (bitwise: status, nodes, LP and cleanup
iterations, primal / dual bound, probe fingerprint identical on 85 / 85
seed pairs of the 17-instance check set, seeds 0-4, and `-r mip-lp` 6 / 6;
the tip again on seeds 0-1, 34 / 34):
- the entry perturbation visits only the columns with a nonzero magnitude
  (the candidate list is kept with the magnitude cache), in the same
  order;
- the polish check, after a clean check that was followed by a successful
  verification, visits only the basics among the verification's dirty
  variables and runs the marking pass only when one of them is beyond the
  polish tolerance (sp98ic 38 -> 7 us, sp97ar 49 -> 10 us per solve);
- the two opt-in carries below run out of line behind one test in the
  dual update (inline they cost 0.5-1.5 % on the small trees when off).

Paired B&B on identical trees (three rotated rounds): sp97ar 0.980,
sp98ic 0.989, h80x6320d 0.997, ic97 0.989, lseu 0.993, the other small
trees within 0.5 %.

Removed in R51 (see below; the record is in measured_negatives), formerly
opt-in as the campaign candidate (`HBS_PIN_PERTURB_SHADOW=1
HBS_PIN_PERTURB_REUSE=32`): shadow duals of the original
costs (a copy of d at the perturbation, updated by each dual pivot with its
own step) replace the BTRAN + PRICE of the shift removal and keep the
perturbation's rows out of the verification; the perturbation's response
Delta = d(xi) is carried by the pivots and applied at the next entry
instead of the BTRAN + PRICE while the basis is unchanged (0.86 of the
sp98ic solves).  Paired anatomy: node solve sp98ic 1056 -> 788 us, sp97ar
1553 -> 1201 us, h80x6320d 2073 -> 1876 us; B&B at a fixed node count
sp98ic 0.91, sp97ar 0.91, h80x6320d 0.95.  13 instances x 5 seeds:
solved B&B 0.951, time-limited nodes 1.068 (21 / 0 runs beyond 2 %), gap at
the limit equal or smaller, 0 disagreements.  The trees change (rounding of
the restored duals), so both stay off pending the campaign.

## Adapter per-node costs (R47, 2026-10-25)

Anatomy at `e51d6a6fa` (seed 0, `-r lp-lp -j 1`, cap6000-0.9 / enigma-0.9 /
ic97 under a 300k-node cap; rdtsc census and PC samples split by anatomy
bucket; report
`~/benchmarks/pin-node-lp-20261018/reports/R47-adapter-per-node-costs.md`).
On cap6000-0.9 (50 s of B&B) the adapter's per-node O(n + m) work was:
snapshot copies 0.92 s (0.28 copy + 0.64 bound / cost diff against the
model), activations 1.53 s (0.43 expansion, 0.89 verification-base flags,
0.17 eligibility), exports 1.83 s (column duals 1.21: 67.5M fixed-column
reduced costs), getBasis 1.08 s (the same fixed-column reduced costs and
the fixed rows' duals again), the zero fill of new engines' export buffers
(0.65 %), and `resolveLp`'s objective sum (the integral-column scan is empty
on these continuous models: the time is a HighsCDouble chain over all 1240
columns, plus a hash table built per call).

The copy-before-mutate copy (spec C1) at the next node LP is the lean
checkpoint of the cached live state (head, statuses, x, d, DSE weights,
lists, and the bound / cost differences to the model): `rememberPin` puts
every stored node basis into the checkpoint cache, so the next derive
snapshots it before the workspace is overwritten, and a tag-addressed
`setBasis` can later reinstall it bit for bit.  Only 44 % of the copies on
cap6000-0.9 are ever activated (enigma-0.9 39 %, ic97 57 %, lseu 51 %,
OR30x100 78 %, 2AP05 86 %): pruned leaves and re-evaluated nodes are
recorded too.  Skipping the rest needs the tree's basis lifetimes (not
visible to the backend) and is still not bitwise (an untagged `setBasis`
may hit any cached entry by its status hash); its ceiling is the unused
copies' time, 0.4-1.0 % of B&B.  Full instead of lean checkpoints
(`HBS_PIN_LEAN_CHECKPOINT=0`) leaves the trees identical and B&B at
0.996: the copy volume is not the cost.

Shipped (no knob; bitwise by construction; identical status, nodes, LP
and cleanup iterations, primal bound and probe fingerprint on 45 seed pairs
-- seeds 0-4 of cap6000-0.9, enigma-0.9 and ic97 (300k-node cap), lseu-0.9,
2AP05-25, plusBCPIns_8_7_3, general30, OR30x100-0.50_10,
interKP-500-100-2-2 -- on plain HiGHS MIP (six models, 1500-node cap) and
`mip-lp` (six instances, 40k-node cap)):
- `getBasis` maps a fixed variable to kLower / kUpper from the fresh plain
  dual export of a live engine (the same export of the same state) instead
  of recomputing its reduced cost; bound duals and duals handed out
  mutably are not plain;
- `resolveLp` sums the objective over the nonzero-cost columns (list
  rebuilt when the costs change): x_i * 0 = +-0 leaves a HighsCDouble sum
  unchanged bit for bit while its high part is finite (it is never -0), a
  non-finite value or result takes the full sum; the fractional-column
  hash table is built at the first fractional column;
- a destroyed engine's export buffers go to a workspace pool and an empty
  buffer takes one of exactly its fresh capacity (no allocation and zero
  fill per node; every export overwrites the whole buffer);
- the activation's verification-base flags take two variables per SSE2
  step (`_mm_cmpneq_pd` is C's `!=`); other targets keep the scalar loop.

Effect against `e51d6a6fa` (seed-paired, interleaved, CPUs 9-11): B&B
shifted geomean 0.988 over the 45 pairs, 14 wins / 0 losses beyond 2 %;
cap6000-0.9 0.974, lseu-0.9 0.984, enigma-0.9 0.986, ic97 0.986, 2AP05
0.986, general30 / interKP 0.991, plusBCP 0.993, OR30x100 0.994.  Per
item on cap6000-0.9: getBasis 1.08 -> 0.50 s, the objective sum about
-0.8 s, export buffers -0.06 s, activation flags -0.17 s.

## Deferred dual export and engine declines (R49, 2026-10-25)

Census at `0351b829d` (seed 0, `-r lp-lp -j 1`, rdtsc scopes keyed by the
caller's stack; report
`~/benchmarks/pin-node-lp-20261018/reports/R49-export-cache-enigma.md`):
every export fill of the node engine came from `HighsLpRelaxation::
getSolution()` in `resolveLp`, which reads only the column and row values
but made the engine export all four vectors at every node.  The column-dual
fill (a fresh reduced cost per fixed column) was 2.3 % of B&B on
cap6000-0.9 (100k nodes), 1.6 % on ic97, 0.9 % on enigma-0.9, and only
57-81 % of those nodes are recorded by `getBasis` afterwards (the others
are pruned and never read a dual).

Shipped (no knob; bitwise by construction):
- `resolveLp` reads the primal vectors and marks the dual export as owed
  (`LpSolverInterface::deferDualExport`, a no-op for the native and CPLEX
  backends).  An owed export is filled by its first reader as before, by
  `getBasis` when the state is recorded (whose fixed signs then come from
  it, R47), and in any case before the engine stops being live (`detach`),
  so every dual vector anyone reads is the export of the live state the
  eager fill read.  That last rule matters: a snapshot sharing an inexact
  base (zero-pivot solves since; a bound edit can make a column fixed) or
  one exported after a row event (other row scales) would export other
  bits.
- `rememberPin` skips its scan of the checkpoint cache when the live
  engine is held by `pin_` alone (each entry holds a reference; 287665 of
  287666 records on cap6000-0.9) and otherwise scans from the recent end.

Effect against `0351b829d` (9 instances x seeds 0-4, interleaved, CPUs
9-11): 45/45 identical (status, nodes, LP iterations, primal bound, probe
fingerprint, cleanup iterations), B&B shifted geomean 0.994, 3 wins / 0
losses beyond 2 %; ic97 0.988, cap6000-0.9 0.990, OR30x100 0.992,
enigma-0.9 / lseu 0.993, plusBCP 0.994, 2AP05 0.996, interKP 0.997,
general30 0.999.

The rest of the checkpoint cache's per-record time is the eviction (on
cap6000-0.9 0.42 s of 0.55 s per 300k nodes, most of it destroying the
evicted engines: checkpoint and factor-epoch frees) and the class count
(0.08 s); a `std::deque` for the LRU order cut the eviction to 0.36 s but
made the count, the tag scan and the hit 2x slower (net loss, see
[measured negatives](measured_negatives.md)).

Engine declines on enigma-0.9 (the campaign's only instance with more than
a few): all `pivot_rejected` (three rows, or every violated row, rejected
by the ratio test for pivots below tolerance), 150 per 300 s run until
`HBS_PIN_ROW_POOL_TRIGGER=16` became the default and about 1090 since
(longer eta files); native proves 1095 of 1102 infeasible, and the
declines cost 0.2 % of the run (engine, native re-solve and next solve
0.66 s of 300 s).  Every rejected row a census offered to the Farkas check
verified (197 / 197).  Making that the rule (`HBS_PIN_REJECT_FARKAS`)
was neutral and was removed in R54; see
[measured negatives](measured_negatives.md#adapter-exports-checkpoint-cache-and-enigma-declines-r49-2026-10-25).

The lambda-cleanup lane, 33 % of enigma-0.9's B&B, is engine solve time
(92 %): 167.7k calls per 300k nodes, 21 iterations per call on an 89-row,
199-column LP at about 5.2 us per iteration.  The refactor interval does
not move that cost (`HBS_PIN_MAX_UPDATES=32` / `16`,
`HBS_PIN_ROW_POOL_TRIGGER=4`: 5.1-5.4 us per iteration, trees change).
## Engine iteration cost on small LPs (R50, 2026-10-25)

Anatomy at `94fb65eb7` (seed 0; report
`~/benchmarks/pin-node-lp-20261018/reports/R50-engine-iteration-small-lp.md`;
throw-away rdtsc scopes plus the engine's own `HBS_PIN_TIMERS`; TSC
2.645 GHz).  A dual pivot of the cleanup lane costs 5.4-9.2k TSC cycles
(2.0-3.5 us) on the 26-89-row lane LPs and a primal phase-2 iteration
4.8-11k; a node-route dual pivot (61-123 rows, exact DSE) 12-17k with the
refactor amortised.  The factor solves dominate: BTRAN of e_r 1.5-2.3k
(eta backward pass 0.7-1.2k, U^T and L^T 0.2-0.9k each, gather / scatter /
pack 0.3-0.7k), FTRAN 1.0-2.2k, the DSE FTRAN 2.2-3.6k (node route), the
eta append 0.5-2.2k (the per-row index); CHUZR, PRICE, the ratio test and
the updates are 0.2-0.9k each.  The cost is nearly independent of m: at
m = 26 a pivot still costs 5.4k, i.e. most of it is the fixed cost of the
sparse machinery (several index-maintaining passes, path decisions and
eta bookkeeping per solve), not arithmetic.

Shipped bitwise (no knob; identical status, nodes, LP iterations, primal /
dual bound, probe fingerprint and cleanup iterations on 80 / 80 seed pairs
with SR off and 80 / 80 with `HBS_PIN_PERTURB_SHADOW=1
HBS_PIN_PERTURB_REUSE=32`, 16 instances x seeds 0-4 at node caps):
- the eta BTRAN skips a slot whose pivot component and accumulated row
  terms are both zero before the division (its result is +-0 and changes
  nothing);
- the eta file's slot arrays keep their size across epochs (every append
  grew six vectors by one element);
- the primal and flip update loops accumulate the objective in a register
  (the x stores forced a store / reload per entry).
Lane replay us/call 0.984-0.999; 13-instance panel B&B 0.995 (cap6000-0.9
0.980, enigma-0.9 0.974, general30 0.977).

A dense explicit inverse for the lane's small LPs (R50, `HBS_PIN_CLEANUP_DENSE`;
removed in R53): B^{-1} kept column-major on LPs up to 200 rows, formed
after each refactor, FTRAN / BTRAN as column sums / row gathers, an update
as a rank-one row operation, a refactor every 64 updates.  Lane replay
us/call 0.65-0.83 (2AP05 0.66, enigma-0.5 0.65, enigma-0.9 0.73, lseu
0.77, cap6000-0.9 0.83), but its summation order returns other points of
the degenerate min-gap face and moves the trees (panel B&B 0.997, nodes
1.022); no tie-break makes it tree-preserving without costing more than
it saves (next section), so it is not kept.

The same cache on the node route (B0^{-1} per epoch, the etas kept as the
factor of record, the cache rebuilt from B0^{-1} plus an eta replay after a
restore) was measured negative on lseu (rebuild per restore ~40k cycles
against ~17k saved per solve) and mixed on enigma-0.9; not shipped
([measured negatives](measured_negatives.md)).

## Engine iteration leftovers (R57, 2026-10-25)

R50's open bitwise items on every route (node, cleanup lane, probe); report
`~/benchmarks/pin-node-lp-20261018/reports/R57-engine-iteration-leftovers.md`.
Ceilings first (R50's rdtsc anatomy at `22060655a`, a finer split of the
update, the PC sampler): the eta append is 1.0-3.6k TSC cycles per node
pivot on the small LPs, about half of it the per-row index pushes (each
loads the separately allocated row tail: cache misses), and the factor
kernels together are ~23 % of an lseu run.  Shipped, bitwise (no knob):

- **Flat eta row index**: the per-row lists of the eta file's row index
  are segments of one 64-byte aligned pool of 16-byte entries (capacities
  of 4 doubling, a full segment moves to the pool end, segments keep
  their place across resets as the vectors kept their capacity); the
  entry carries a 32-bit generation of its append (counter per epoch, a
  wrap rebuilds the live lists) instead of the 64-bit slot serial.  Same
  liveness, dead-tail popping, traversal order and work counts.
- **Fused clears and drop**: the full-mode BTRAN zeroes the consumed rhs
  while gathering it and the pivot-space vector while scattering it, and
  drops tiny entries of y as they are written (each y entry is written
  once: R2 logical rows in the gather, R1 pivot rows in the scatter; the
  unfused form's appends are counted, and beyond y's index capacity its
  non-indexed pack by position is repeated); the full-mode FTRAN zeroes
  the pivot-space vector during the expansion.

Node-route anatomy per dual pivot (seed 0): eta update 0.49-0.85x on the
small LPs (enigma-0.9 2630 -> 1296 cycles, cap6000-0.9 1700 -> 1091,
2AP05 1883 -> 1550), BTRAN 0.88-0.96x, the whole pivot 0.89-0.97x;
cleanup lane BTRAN 0.93-0.98x.  85 / 85 lp-lp seed pairs (17 instances x
seeds 0-4 at node caps), 12 / 12 mip-lp and 16 / 16 plain-MIP runs
identical; 12 x 5 seed-paired panel B&B 0.991 (13 / 2 beyond 2 %;
2AP05 0.954, enigma-0.9 0.973, plusBCP 0.976, general30 0.979, the large
controls 0.99-1.01).

Measured and not kept ([measured negatives](measured_negatives.md)): a
nonzero bit mask in the dense triangular loop, a pool emptied per epoch,
the column FTRAN and the DSE FTRAN in one pass, zero-term skipping in the
dot-path eta BTRAN, a lazily built row index.  The DSE FTRAN's result is
needed on every iteration, the last of a solve included: the weights are
carried into checkpoints and the next warm solve.

## Engine solve paths outside full mode (R59, 2026-10-25)

Which representation serves the solves, per route and instance class, and
what the compact and Forrest-Tomlin (FT) paths cost; report
`~/benchmarks/pin-node-lp-20261018/reports/R59-engine-epoch-paths.md`.
rdtsc anatomy at `a9a67f5d0` (seed 0, 25 instances): a dual iteration is
classified by the epoch serving it, B0 (t = 0: the epoch's own kernels,
any representation), full (product-form, t > 0), compact (t > 0) or FT
(t > 0).

- **Small LPs are full mode**: 2AP05, enigma-0.5 / 0.9, lseu, plusBCP,
  general30, ic97, cap6000 (node), h80x6320d, sp97ar / sp98ic, air04,
  nursesched: 97-99 % of the node and cleanup-lane iterations full, B0
  1-5 %, compact and FT below 0.5 % (general30 never builds a compact
  epoch).  R57's full-mode work covers them.
- **FT-dominated**: mod010 (96 % of the node iterations), neos-686190
  (97 %), nw04 (98 %), neos-933966 (98 % node, 94 % face lane), eilB101
  (97 % node, 91 % cleanup lane), the cap6000 cleanup lane (66 %),
  interKP-500-100-3-1 (12 %).
- **Compact-dominated**: OR30x100 (78 % of the node iterations; the
  compact solves are ~20 % of its run), interKP-500-100-2-2 (67 %),
  neos-1337307 (55 %, FT 43 %), OR10x250 (45 %), xuLarge1000-6 (25 %).

Cost per mode: the FT FTRAN is dominated by the U pass over base and
spike columns (mod010 73 % of 18k cycles, nw04 83-86 % of 87-125k,
eilB101 77 %; `MinorUpdate::solveU` is 17-21 % of the mod010 and eilB101
runs), i.e. arithmetic plus the per-entry zero test of the dense pass;
the compact FTRAN splits into the minor solve (1.8k on OR30x100), the
eta forward pass (3.2k: per-slot division and scatter chain) and the
expansion (4.0k); the compact BTRAN's eta pass (2.8k) is the in-order
dot-product chain.  The copy layers around them were 2-6 %.

Shipped, bitwise (no knob):

- the compact FTRAN / BTRAN clear their pivot-space and structural
  vectors in the copy loops (pivots -> v, tv -> pivots, pivots -> y; the
  copies into a clear vector use addFresh), and the FTRAN expansion runs
  one loop per mode (indexed adds or raw accumulation) with its
  statistics counted in registers;
- the FT BTRAN clears its pivot-space vector while scattering it into y,
  the FT FTRAN during the expansion where that visits every entry, and the
  FT expansion runs one loop per mode instead of a mode test per term
  (expansion 0.80-0.95x per call on mod010, eilB101, neos-686190,
  neos-933966, nw04);
- the FT update counts the nonzeros of B^{-1} a_q and the F5 structural
  count in one pass, branch-free over a dense column: FT update
  0.73-0.85x per call on neos-933966 (m = 27k).

106 / 106 lp-lp seed pairs (22 instances x seeds 0-4 at node caps) and
28 / 28 mip-lp and plain-MIP runs identical; 16 x 5 seed-paired panel
B&B 0.998 (2 / 0 beyond 2 %; mod010 0.990, neos-686190 0.988, the small
LPs 0.996-1.005).

Measured and not kept ([measured negatives](measured_negatives.md)): an
SSE2 select form of the indexed add (no data-dependent branch) in the
compact eta forward pass and the expansions, a nonzero bit mask driving
the FT dense U pass, A21 terms added to every target with the
appended-pivot positions restored afterwards, and skipping refactors
that rebuild the current epoch (t = 0, same header and LP: 0-2.7 % of the
refactors, ceiling about 0.1 %).  The refactor policy between modes is
left as it is: a switch changes which representation solves, and with it
the rounding.

## Engine mode choice (R61, 2026-10-30)

Which representation solves after which event, measured as a behaviour
lever with seed panels; report
`~/benchmarks/pin-node-lp-20261018/reports/R61-engine-mode-choice.md`.

The policy as found is one rule set for every engine (node pair tree,
probe, face lane and lambda-cleanup lane each own a factor, so each
learns its own F5 decision): at each refactor an epoch is compact iff
the basic structural columns hold >= 60 % of their entries on basic-slack
rows, otherwise full product form; Forrest-Tomlin (F5) replaces either
when the per-mode moving averages of the storage ratio and the eta share
say so (enter at ratio >= 8 and share >= 0.10, leave below 4 or 0.05,
decided after 16 updates and 16 shadow samples) or, before the first
decision, when k >= 15000.  Epochs end at 64 updates (FT and full epochs
may run on to 256 while their build part of R is >= 3e6 units and the
cost rule is not due; since R67 also smaller builds >= 2.5e5 units whose
overhead stays below (t / 64)^2 / 16 of the build), at eta work > 2 (F + nnz(A[:,S])), at a row-index
pool > 16 (F + m) (full epochs) and at the FT stability limits.

Forced-mode anatomy (seed 0, 15 instances, every route, `HBS_PIN_ETA`
and `HBS_PIN_FT` forced engine-wide; both environment overrides were
removed in R96, the modes stay test setters) showed that the in-run per-mode
averages mislead: compact epochs are picked on different LPs than full
ones.  Forcing full etas cut the node route's cycles per iteration on
every compact instance (OR30x100 49.9k -> 40.7k, OR10x250 71.3k -> 62.2k,
interKP-500-100-2-2 50.4k -> 44.6k, neos-1337307 341k -> 306k, its probe
753k -> 609k): the compact FTRAN (minor solve, compact eta pass, five
expansion passes) costs more per call than a full one, and the node,
probe and face engines run an exact-DSE tau FTRAN every iteration
(OR30x100: the tau, variable and row solves alone 35.7 -> 22.8 Gcycles).
The cleanup lane runs approximate weights (no tau FTRAN) and its compact
epochs stay ahead (OR30x100 lane 16.5k vs 20.1k).  Node-LP workload
replays (`pin-lp-bench`, same LP sequence): full etas OR30x250 0.849,
neos-1337307 0.879, neos-950242 0.902, xuLarge1000-1 0.929, bmilplib
0.974, OR10x500 1.029.

Shipped default (no knob): the auto rule requests compact epochs only on
engines without the exact-DSE tau FTRAN, i.e. the lambda-cleanup lane;
the other engines take full product-form epochs.  Seed panel (22
instances x seeds 0-4, arms concurrent, 300 s): B&B 0.986 (22 / 10 runs
beyond 2 %), OR30x100 0.883, OR10x250 0.926, interKP-500-100-2-2 0.904
(5 / 0 each), neos-950242 0.953; time-limited OR30x250 nodes +17 % and
gap 1.86 -> 1.36 % (5 / 0), OR30x500 nodes +6.5 %, gap better 5 / 0;
56 of 110 pairs identical (B&B 1.002 on those, the batch noise), the
moved pairs 0.971; no status or bound disagreement.  The same rule
applied to the lane as well (`HBS_PIN_ETA=full`) lost seed-robustly on
cap6000-0.9 (1.070), ic97 (1.163) and mod010 (solved 2 -> 0 of 5),
which never build a compact node epoch: the lane's compact epochs (and
the F5 ratio they feed) are what the lane-side rule keeps.

Measured and not kept ([measured negatives](measured_negatives.md)):
full etas on the lane too (above), compact epochs everywhere
(`HBS_PIN_ETA=compact`: OR10x250 B&B 1.22, enigma-0.9 1.29 at seed 0),
FT forced on or off (`HBS_PIN_FT=on` loses on the small LPs: enigma-0.9
1.21, ic97 1.75 with 1.8x nodes; `off` loses on every FT instance:
neos-686190 1.16), a 128-update cap for every epoch (cap6000-0.9 1.041,
OR30x100 1.031, 0 / 2 each) and FT epochs past the 64-update cap
without the 3e6 build-cost gate (neos-686190 0.933, but mod010 gap
worse on 5 / 5 seeds and solved 2 -> 0).

## Cleanup-lane vertex determinism (R52 / R53, 2026-10-25)

R50's dense lane factor returned other points of the degenerate min-gap
face than the sparse factor (0-4.2 % of the replayed picks, 0 objective
disagreements; closed loop 30 / 60 node-capped trees).  R52 added a
generic tie-break (hashed weight factors 1 + eps (1 + u_c) / 2 and a
tolerance in the rerank), under which the dense factor was a pure speed
gain (B&B 0.975, 30 / 0, same trees) but the tie-break alone moved the
trees (B&B 1.038).  R53 looked for a tree-neutral variant: factors
anchored to the previous cleaned point's support (only the weighted
coordinates, which are unique; spread x4 / x32 outside the anchor; anchor
cut-off 23.6 feastol so feastol-wide sliver residues do not flip it),
rerank tolerance 1.3 / 3.7, pair-order or max-|primal| order in the
window.  All of them make the lanes agree (replay 0 / 10 traces differ;
closed loop 59 / 60 at 1.3, 20 / 20 enigma-0.9 + cap6000 at 3.7) and
none is tree-neutral: on five small-LP instances x seeds 0-19 they grow
the trees by 5-8 % (B&B 1.037-1.052, every 95 % CI above 1), against
nodes 1.017 / B&B 0.979 for the dense factor without a tie-break.  The
warm lane's pivot-history point (the vertex reached from the previous
call's basis) is systematically better than any fixed generic choice.
Both knobs were removed ([lambda_cleanup.md](lambda_cleanup.md),
[measured negatives](measured_negatives.md)); report
`~/benchmarks/pin-node-lp-20261018/reports/R53-tree-neutral-tiebreak.md`.

## Verification and exit scans on large KKT node LPs (R48, 2026-10-25)

Anatomy at `b7cc39aef` (seed 0, node caps, throw-away rdtsc instrument;
report `~/benchmarks/pin-node-lp-20261018/reports/R48-large-kkt-verification-exit-scan.md`),
with `HBS_PIN_PERTURB_SHADOW=1 HBS_PIN_PERTURB_REUSE=32` ("SR", removed in
R51) off and on:
under SR an sp98ic node solve (one iteration) is 720 us, of which the
incremental verification 178 (the delta updates of the pivot's y move:
24.4k row entries over 714 rows, 1317 columns per pass, 14 cycles per
entry), the entry perturbation 116 (shift loop 56, reuse pass 40), the
exit scan 103, the removal 77 (its wrong-sign scan 55).  The O(n + m)
scans read up to six arrays per variable (41 bytes) for 29k-103k
variables per solve, 3.5-4.5 ns per variable.

Shipped (no knob; bitwise identical status, nodes, LP and cleanup
iterations, primal / dual bound and probe fingerprint on 80 / 80 seed
pairs with SR off and 80 / 80 with SR on (16 instances x seeds 0-4),
neos-933966 on idle CPUs 4 / 4, `-r mip-lp` 6 / 6):
- a wrong-sign prefilter for the O(n + m) reduced-cost scans: every test
  of the exit scan (boxed / unboxed filters, plain wrong sign, the dual
  infeasibility measure), the removal scan, the perturbation repair, the
  dual repair after cost edits, `dualFeasible`, the unboxed / boxed
  wrong-sign scans and `infeasibilities` implies that a nonbasic reduced
  cost has the wrong sign against 0 when its threshold is non-negative, so
  each block of 64 variables is first reduced to those candidates from the
  status byte and d (SSE2 compares and byte movemasks; a portable loop
  elsewhere) and the full test runs on the candidates in ascending order.
  A negative threshold (knob values) scans everything as before.  Paired
  anatomy (three rotated rounds): exit scan sp98ic 112 -> 20 us, sp97ar
  157 -> 34, h80x6320d 110 -> 12, nw04 368 -> 62; removal scan 58 -> 19,
  82 -> 27, 74 -> 14, 113 -> 35; perturbation repair 33 -> 18;
- the verification's row-wise delta updates through local array pointers
  (the column-stamp byte stores made the compiler reload every member
  pointer per entry): delta pass nw04 1062 -> 931 us, sp9x -1 to -5 %.

Effect (B&B on identical trees at a node cap, three rotated rounds,
non-instrumented): SR off sp98ic 0.941, sp97ar 0.928, h80x6320d 0.942,
ic97 0.917, neos-686190 0.972, nw04 0.984, the small trees (lseu,
enigma-0.5, 2AP05, OR30x100) 0.976-0.985; SR on sp98ic 0.926, sp97ar
0.917, h80x6320d 0.943, ic97 0.917, neos-686190 0.973, nw04 0.975, small
0.979-0.985.  Under SR the sp98ic node solve is 810 us against 940 us
(instrumented).

The cleanup lane's extra iterations under SR (R45: sp98ic +30 % at 2000
nodes) are not a systematic cost: an open-loop `pin-cleanup-replay` of one
SR-off trace with `HBS_PIN_PERTURB_SHADOW=1` in the lane engine alone gives
sp98ic +25 % (seed 0) but +13 % over perturbation seeds 0-4 with seed 1
lower, sp97ar -8 % (all three seeds lower), neos-686190 +0.6 %, the lanes
below 1000 rows (no lane perturbation) identical.  The first divergence is
the removal's wrong-sign list at the first lane Optimal after a
perturbation (identical pivots and basis; the shadow restores exact
reduced costs where the BTRAN + PRICE removal leaves 1e-20 noise), after
which ratio-test ties on the degenerate cleanup LPs break differently and
the calls' optimal bases differ.

The reuse limit of `HBS_PIN_PERTURB_REUSE` (12 instances x 5 seeds, SR):
8 against 32 solved B&B 1.016 (air04 1.200), time-limited nodes 0.996;
128 against 32 0.998 / 1.001 with most runs identical (the limit rarely
binds: the other rebuilds are basis changes outside the tracked pivots);
32 stays.  Measured negative (measured_negatives): locals in the entry
shift loop, the reuse pass writing into the swapped buffer, a branch-free
delta loop.

## Perturbation size gate and the shadow duals at campaign scale (R51, 2026-10-25)

The b7cc39aef campaigns rated `PERT5K` (`HBS_PIN_PERTURB_MAX_ROWS=5000`)
and `SR` (R45's shadow duals and response reuse) as mixed: lungo total
0.976 / 0.969, espresso 1.018 / 1.021.  Report
`~/benchmarks/pin-node-lp-20261018/reports/R51-perturbation-gates.md`.

**The mixed verdict is environment drift between sequential arms.**  The
campaign runs one arm after the other; the solver phases no engine touches
(Preparation, Presolve) are 0.8-1.9 % slower in the espresso PERT5K / SR
arms than in ON and 0.6-1.7 % faster in the lungo ones, and on the
instances whose nodes and LP iterations are identical to ON the arms still
differ by the same amount (espresso PERT5K 1.020 on 134 instances, SR 1.021
on 96; lungo 0.978 on 242 and 0.972 on 157).  `PERT5K` can only act on
LPs with 5000 <= m < 10000: 3 of the 155 espresso instances (neos-686190,
nursesched-sprint02, nw04) and 10 of the 264 lungo ones; the other
instances run bitwise as ON.  The named espresso losses are noise or
misread: nursesched-medium-hint03's node LP has m = 24428 (no entry
perturbation in any arm); sorrell3 and sing326 solve at the root without a
single engine LP (their slower SR runs are Preparation and Presolve);
xuLarge1000-10 is bitwise identical across the arms; neos-686190 under
`PERT5K` was faster (Optimal in 115 s against 184 s, with fewer nodes).
Arms of one campaign therefore need interleaving or an environment control
before a 2 % verdict.

Controlled panels (seed-paired, arms of one instance and seed run
concurrently on CPUs 1, 2, 7-11, 300 s, seeds 0-4, 0 status / objective
disagreements): `HBS_PIN_PERTURB_MAX_ROWS=5000` against 10000 on the 15
campaign-moved instances: all runs B&B 0.969, solved 0.943, time-limited
nodes 1.112 (sp97ar 1.30, sp98ic 1.24, h80x6320d 1.19, nw04 1.00),
neos-686190 B&B 0.626 (5 / 5 seeds faster); on the 6 large-LP instances
plus controls: B&B 0.945, solved 0.873, W/L 7 / 1, time-limited nodes
1.140, neos-1337307 nodes 1.10 with gap 0.863 -> 0.886 %; on the 14 other
campaign instances where it acts: B&B 0.952, solved 0.914, W/L 11 / 1
(ns1688347 0.458), time-limited nodes 0.879 (cmflsp50-24-8-8: its 7686-row
cleanup lane needs 1.8x the iterations unperturbed, nodes 0.673, gap 0.314
-> 0.308 %; neos-1337307_50_50's probe no longer caps out, total +1 s).
Per node solve
(the same panels, summed over seeds): sp97ar 1190 -> 657 us, sp98ic 869 ->
475, h80x6320d 1784 -> 1209, nw04 5379 -> 4944 (its cleanup lane, m =
8748, 3047 -> 3933), neos-686190 1640 -> 1887 us with half the nodes.
**Recommended default: `HBS_PIN_PERTURB_MAX_ROWS=5000`** (the fixture
`hbs_pin_probe_capout_missrun_neos-1337307` pins 10000, its probe stops
capping out without the perturbation).

R45's shadow duals and response reuse are removed.  On the large LPs they
save per-solve work (node solve sp98ic 869 -> 687 us, sp97ar 1190 ->
1066) that the size gate saves more of by not perturbing; with the gate at
5000 they act only on LPs below 5000 rows, where `SR` on top of
`MAX_ROWS=5000` measured B&B 1.006, W/L 0 / 7, time-limited nodes 1.004.
Below 2000 rows their effect is the exact removal's different ratio-test
ties (node-capped iterations l152lav 1.19, neos-686190 1.23, OR30x100
1.03, ic97 0.88, 2AP05 0.93; per iteration they are 3-8 % cheaper), and a
row gate at 2000 alone gave B&B 0.987, time-limited nodes 1.067.  The
gates built to answer the brief (`HBS_PIN_PERTURB_SHADOW_MIN_ROWS`,
`HBS_PIN_PERTURB_SHADOW_ROUTE`, a cleanup-lane `MAX_ROWS`) and the tie
ladder variants are recorded in measured_negatives with their numbers.

## Algorithmic sources of engine `sparse` (audit item 4, 2026-10-23)

No HiGHS source, type or member naming is used in `highs/lp_iface/pin/`.
Earlier milestones did, however, deliberately reproduce some HiGHS-specific
*recipes* (constants and rules read from `HEkk*`, `HEkkDualRow`); those were
replaced or removed on 2026-10-23 (details and measurements:
`~/benchmarks/pin-node-lp-20261018/reports/A3-provenance-portability.md`).
This section separates standard methods, adaptations and the engine's own
work. It is a statement of sources, not a clean-room claim: the engine was
tuned throughout by comparing its pivot paths and iteration counts with the
native solver on the same records.

**Standard methods (textbook / literature).** Bounded dual simplex with
logical columns (basis `[A_S, -I_L]`); dual steepest
edge pricing (Forrest and Goldfarb 1992) with exact weight recomputation of
the leaving row; Harris two-pass ratio test (Harris 1973) with bound-flipping
(long-step) ratio test (Fourer 1994; Maros 2003; Koberstein 2005, sections
3.2, 6.2.2); cost shifting of wrong-signed reduced costs (Koberstein 2005,
section 4.4 eq. 4.36 and section 6.2.2.3); dual phase 1 by the subproblem
approach (Fourer 1994; Koberstein 2005, section 4.2.1, problem 4.7) and by
artificial bounding; primal simplex clean-up after shift/perturbation removal
(Koberstein 2005, section 6.3.1); Markowitz threshold LU with singleton
phases and a dense tail (Duff, Erisman and Reid; threshold u = 0.1 and a
small Markowitz search are textbook values); hyper-sparse triangular solves
by depth-first reach (Gilbert and Peierls 1988; Hall and McKinnon 2005);
product-form eta file (Dantzig and Orchard-Hays 1954) and a Forrest-Tomlin
update (Forrest and Tomlin 1972); power-of-two geometric-mean scaling
(Fulkerson and Wolfe 1962; Curtis and Reid 1972); Farkas-ray and Lagrangian
cutoff certificates checked in original units.

**Literature recipes adopted as such.**
- Entry cost perturbation magnitude: Koberstein (2005), "The dual simplex
  method, techniques for a fast and stable implementation", PhD thesis,
  Universitaet Paderborn, section 6.3.1, steps 1, 2 and 4 (p. 83): magnitude
  `100 eps_D + psi |c_j|` (psi = 1e-5), randomised to `0.5 (1 + mu_j)`, and
  clamped by powers of 10 into `[min(1e-2 eps_D, psi), max(1e3 eps_D,
  10 psi mean|c|)]` (eq. 6.36, 6.39, 6.40). Step 3 (column-density weights,
  eq. 6.37-6.38) was measured (1.13x B&B against 1.056x without) and
  removed in R96 with its knob `HBS_PIN_PERTURB_DENSITY`.
  Default: steps 1, 2 and 4 with the sign below. Measured against the
  removed HiGHS-derived recipe on 14 instances x seeds 0-4: B&B 1.056x
  (re-seeding the removed recipe alone moves it 1.03-1.05x), replay
  iterations 1.005x over 40 workloads, 0 disagreements; see
  [measured negatives](measured_negatives.md).
- Auxiliary dual phase 1 free box: Koberstein's free-variable weight 1e4
  (section 4.2.1, eq. 4.8), `HBS_PIN_PHASE1_FREE_BOUND`.

**Adaptations (literature idea, own parameters or scope).** Sign of the
perturbation: towards the finite lower bound (the only rule since R96; the
`HBS_PIN_PERTURB_SIGN` alternatives are in Removed options), chosen because at optimality the perturbed objective selects the
optimal-face vertex minimising `sum xi_j x_j`, i.e. least multiplier mass on
the KKT dual block (S2 vertex study), where Koberstein's eq. 6.36 sign
(negative whenever the upper bound is finite) flips it for big-M-boxed
multipliers (measured: B&B 1.32x over the panel; with sign 2, density
weights 1.13x, without 1.056x). What and when to perturb
(zero-cost structurals only, warm solves only, below 10000 rows, not on
LPs with many free columns), the shift margin `(1 + u) 0.1 tolD`, the
adaptive phase-1 choice, the Harris tolerance ramp and the refactor cost
rule are this engine's own measured choices.

**When to perturb (R28, 2026-10-23).** Koberstein's section 6.3.1 (p. 82)
perturbs at the start only when fewer than a quarter of the structural costs
are distinct ("significantly dual degenerate"; always true on the KKT node
LPs, whose dual block has zero cost), and otherwise "if the problem was not
perturbed at the start and the objective function value does not improve for
at least maxcycle iterations [...], then we perturb only the degenerate
positions of the above subset of the cost vector" (maxcycle = 3 phi, phi the
refactorization frequency). That second
rule was measured (R28, `HBS_PIN_PERTURB_LAZY=1`, with the engine's stall
window in place of maxcycle) and is negative, as are two cheaper entry forms
of our own (nonbasic columns only, `HBS_PIN_PERTURB_BASIC=0`; only solves
entering with at least k infeasibilities, `HBS_PIN_PERTURB_MININF`; all three
removed in R56): each
saves per-solve work but loses the optimal-face vertex the full entry
perturbation selects, and the pair trees grow (12-instance panel B&B 1.10x
to 1.36x; general30, lseu and ic97 nodes 1.3x to 4x;
`~/benchmarks/pin-node-lp-20261018/reports/R28-small-lp-fixed-cost.md`). The
default stays the unconditional entry perturbation of warm solves.

**Ideas taken from observing the reference solver's behaviour (no code).**
Kept, identified for the owner: repairing the wrong signs that the entry
perturbation creates by cost shifts only, never by flipping boxed columns
(`HBS_PIN_PERTURB_REPAIR`, R1); dropping the entry perturbation and tie
ladder on LPs with many free structurals (`HBS_PIN_PERTURB_FREE=5`, R2:
modelled on the native outcome found-free -> phase 1 -> unperturbed); and
re-entering phase 1 after a limit cut it short (`HBS_PIN_PHASE1_LIMIT_KEEP`).
Each has an independent justification in its knob row, and none reproduces a
native constant.

**Removed reproductions.** The HiGHS cost-perturbation base (`5e-7 *
max|c|`, fourth root above 100, cap 1 below 1 % boxed variables) and
magnitude/sign rule (`(1 + r)(1 + |c|) base`, sign of `c` for boxed
columns); the near-optimal perturbation gate (`HBS_PIN_PERTURB=3`); the
large-alpha final entering fallback (`finalCompare = min(0.1 max|alpha|, 1)`,
`HBS_PIN_LARGE_ALPHA`, `HBS_PIN_ALPHA_BAND`); the candidate threshold ramp
1e-9 / 3e-8 / 1e-6 (`HBS_PIN_CAND_RAMP`); the six-pass, 2^±20 geometric
scaling replica (`HBS_PIN_SCALE_MODE=1`); the phase-1 free box 1000; the
method name `chooseRow` (now `selectLeavingRow`). All but the perturbation
and the free box were default-off measurement arms.

## Removed prototype engines `packed` and `revised` (R96)

Two prototype warm-node engines preceded engine `sparse` and stayed
selectable for A/B comparisons until R96 (2026-11-10), when they were
deleted under the no-dead-opt-in rule (review R91, S4):

- `packed` (`PinNodeLp`): a row-major `B^-1 [A I]` tableau with exact
  unscaled DSE norms and an equilibrated two-pass Harris ratio test,
  capped at 512 thousand tableau entries, 1500 rows and 12000 variables.
  The earlier large-tableau prototype spent 42.2 seconds constructing 17
  1303-by-2394 node tableaus and lost heavily against tuned HiGHS; see
  [dense_kernel.md](dense_kernel.md) for the historical dense-inverse
  experiment.
- `revised` (`PinNodeRevisedLp`, build option `PIN_NODE_LAPACK`): a
  structural-minor LP64 LAPACK anchor with a bounded eta chain,
  reference-frame dual Devex and CSR/dense pricing crossovers; limits 4000
  rows, 24000 variables, 16 million matrix entries. It needed a
  controllable serial BLAS (Accelerate on macOS, OpenBLAS on Unix) and was
  never built in CI.

Both were measured slower than engine `sparse`, which `auto` had selected
since M3; no follow-up round needs them. Git history (before R96) holds
the code, its tests (`TestPinNodeCsrPricing`, `TestPinNodeAnchorProducts`,
the packed/revised cases of `TestPinNodeLp`) and the `PIN_NODE_ANCHOR` /
`PIN_NODE_FACTORS` report lines.

### Adapter contract shared with engine `sparse`

All basis, solution and factor queries serve the active independent state.
Raw native access synchronizes and solves natively when needed, so native
information is never presented as current while stale. Taking mutable raw
`Highs` access discards independent saved iterates and basis checkpoints
before a caller can mutate costs, structure or options. Const raw access
synchronizes native state and retains those checkpoints. Callers still
report external mutations through `notifyExternalChange()`.
`saveIterate` / `restoreIterate` use the same ownership. Matrix, cost and
feasibility-tolerance generations invalidate checkpoints. Reapplying
unchanged settings preserves them.

Finite simplex iteration limits are honored: a finite request overrides the
sticky configured limit; otherwise the configured limit applies. The independent
repair receives that budget, attempted pivots are deducted before native
fallback, and reported iterations include both parts. This matters for live
tree LPs, which normally have a sticky 10000-or-larger cap. Interrupts and wall
limits are checked during preparation and repair; attempted time is deducted
before fallback. Finite work-budget requests remain native. Engine `sparse`
charges the deterministic work clock (`effort()`, synthetic ticks: heuristic
warm-up, pools and tick budgets) with its own iteration solve work (M4f,
`BasisFactor::iterationWork`: 2.5 per factor line entry reached, 7.5 per
eta, 1.25 per live eta entry, 3.75 per result entry over the column, DSE and
row solves; basis installs are not charged, as native's INVERT is not),
calibrated on the 13 replay traces: engine/native ticks over the same records
0.46-2.43 (native's tick counts only update and hyper-sparse reach work, so
no linear model of real work matches it closer than ~4x across classes). The
M4 charge (`HBS_PIN_TICKS=rate`, removed in R56: (iterations+1) x native
ticks per iteration of this adapter's native solves) was 0.03-1.3 and under-charged
neos-1337307 enough that node PADM kept its full budget. Against wall at
the 2.1e8/s policy rate (R36, 15 instances x node and cleanup lanes on one
pinned metalgearray CPU) the M4f charge is 0.01-5.4x: the factor terms
over-charge mid-size and dense LPs 3-5x (OR10x250, eilB101, nw04,
xuLarge, bmilplib), and solves of a few iterations on a large LP pay
per-solve passes the units never see (sp98ic, h80x6320d 0.08-0.28x).
A minimax-fitted wall model (R36, `HBS_PIN_TICKS_MODEL`, 1.0-2.0x of wall)
lost at seed-panel scale and was removed in R54 with R37's gate-clock split;
see [measured negatives](measured_negatives.md#tick-calibration-engine-work-model-and-padm-floor-r36-2026-10-24).
Wall time including initialization, fallback and checkpoint cost is the
performance criterion.

`HBS_PIN_NODE_LP_REPORT` prints the `PIN_NODE_LP` summary (attempts,
acceptances, declines, seeds, pivots, model size and seconds; `density`,
`prepare` and `verify` are 0 since R96, they belonged to the removed
engines) and `PIN_NODE_DETAIL` at destruction: cache hits/misses, state
copies, seed size refusals and failures, `accepted_pivots` buckets (0, 1,
2-4, 5-16, 17+), `no_state_declines` (declines with no engine state loaded)
and `finite_iter` (attempts under a finite iteration cap), followed by the
`PIN_NODE_SPARSE*` lines. Diagnostic timings intentionally vary; omit
REPORT in exact-log tests.

`hbs-test-pin-node-lp` compares supported repairs/refusals with native
controls (bootstrap, cached parents, snapshots, crossed bounds, structural
edits, sticky and request iteration caps, fixed-variable releases, routing
hints, raw access), the checkpoint-cache tiers and the neutral route
surface. `--benchmark ROWS REPETITIONS` is a controlled repeated-bound-edit
helper; authentic traces and full tree solves are still needed for
application performance claims.

### Engine `sparse` tests, fixtures and platform notes

`hbs_unit_pin_factor` and `hbs_unit_pin_dual_simplex` run synthetic cases
everywhere; their real-trace and workload cases read the campaign's
machine-local `~/benchmarks/pin-node-lp-20261018/{traces,workloads}` (or
`HBS_PIN_TRACE_DIR` / `HBS_PIN_WORKLOAD_DIR`) and print `OPTIONAL ...
skipped` when those are absent. The reproducible real-data coverage is the
fixture chain `hbs_pin_fixture_*`: it captures a native node-LP trace of
`bmilplib_110_10` at test time, converts it with `pin-trace-bases`, and runs
`hbs_unit_pin_factor_traces_{traces,compact,ft}` and
`hbs_unit_pin_dual_simplex_workload` on it with `HBS_PIN_FIXTURE_REQUIRED=1`
(a missing fixture or zero tested bases fails).

The hyper-sparse vs dense triangular-solve comparison checks the normwise
backward difference `||B (x_hyper - x_dense)|| / (||B|| ||x||) <= 2e-14` and
the forward difference against `1e-13 * max(1, kappa_est)`, `kappa_est =
||B|| ||x|| / ||b||` (a lower bound on the condition number): both paths are
backward-stable solves that sum in different orders, so their forward
difference scales with conditioning. Measured forward maxima: macOS ARM64
1.08e-13, x86-64 8.9e-14, x86-64 with `-mfma -ffp-contract=fast` 5.8e-14,
all at `kappa_est >= 166`; backward maxima <= 3e-15. `HBS_PIN_PATH_DIAG=1`
prints every case at full precision.

Probe-decision counts follow the LP pivot path, which moves with last-bit
differences (an x86-64 build with FMA contraction reproduces the macOS
ARM64 counts: ns1688347 16 decided with 0 gate-aborts, neos-1337307_50_50 4
instead of 6 sides, in both the gated and the control arm). The value-gate and
cap-out miss-run tests therefore compare against the same binary with the
gate off (`check_probe_matched.py`). The bench tools (`pin-lp-bench`,
`pin-iter-cmp`, `pin-start-bench`, `pin-cleanup-replay`) pin CPUs only on
Linux and use `check/bilevel/pin_bench_platform.h` for the cycle counter.
The library's forced Apple unity build (batch 8) is exercised on Linux
with `-DCMAKE_UNITY_BUILD=ON -DCMAKE_UNITY_BUILD_BATCH_SIZE=8`.
