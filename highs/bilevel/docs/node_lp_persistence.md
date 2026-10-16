# Persistent HEkk state across warm node re-solves

This is the "specialize incrementally inside HiGHS" step of the
[node-LP performance plan](node_lp_performance_plan.md): fixed per-solve work
in `HEkk` that a bounds-only warm re-solve of the resident node LP repeats
although its inputs have not changed. Each mechanism has a separate environment gate; [solver options](solver_options.md) has the
rows. Measurements are local (2026-10-15, Mac, heavily loaded by other jobs)
and are not a curated-benchmark result.

## What was repeated

Profiles of the serial tree attributed large shares to `computeDual`,
`initialiseForSolve`, `HEkkDual::rebuild` and `createRowwisePartitioned`.
The replay counters (`<group>_ekk` lines, see [node_lp_trace.md](node_lp_trace.md))
separate the causes:

- The fresh-dual reuse (`HBS_EKK_DUAL_REUSE`, default on) already removes
  the duplicate unperturbed `computeDual()` calls. The largest remaining
  avoidable call is the perturbed-cost one: a warm re-solve with a basic
  variable infeasible by more than 1e-3 perturbs its costs and recomputes the
  duals (dense BTRAN of `c_B`, measured 58-75% dense, and a full PRICE).
- `computePrimal()` runs in `initialiseForSolve()` and again in the first
  rebuild of the same solve, and also repeats the previous solve's final
  computation when the branching bound change fell on a basic variable.
- `factorSolveError()` re-checks, on the first rebuild of a warm re-solve,
  the factor that passed the same check at the end of the previous solve
  (62% of the calls on the enigma-0.9 replay).
- Every basis reinstall (about a third of tree solves) rebuilds the
  partitioned row-wise matrix, and, before PR #17, an infeasible node's unscaled proof check
  built an unscaled row-wise matrix just to read row maxima.
- The frozen random vectors are normally not frozen in the tree: the HEkk
  backstop guard samples the resident LP's root re-solves and latched
  freezing off at the 16th resident solve on 4 of 5 traces. Regeneration was
  18% of `HEkk::solve` samples on the cap6000 replay, and it makes every
  perturbed cost vector differ from the previous solve's.

Identical-status basis reinstalls, which could keep the factor, are rare:
495 of 11,260 reinstalls on cap6000, 135 of 28,664 on enigma, none on the
other traces. No mechanism was added for them.

## Validity tokens

`HEkk::factor_generation_` is bumped by every INVERT, factor update, pivot,
iterate restore and NLA reset and is never reset. `PersistentWorkKey` adds the
matrix generation, dimensions, nonzero count and scaling space (the unscaled
cleanup solve keeps the scaled factor but moves the unscaled LP in).
Factor-based results are reused only for an equal key, an equal basic index
and the explicit inputs compared by value. `lp_matrix_epoch_` is bumped by
`clear()`, `clearEkkData()`, (un)dualization, `invalidateBasisMatrix()`, a
direct `invalidateBasisArtifacts()` and every matrix-changing `LpAction`; only
a basis-only invalidation (`invalidateBasis()`, `setBasis`, iterate restore,
backtracking) keeps a retained row-wise matrix.

Released fixed columns need no special path: `workDual_` is computed for every
nonbasic column, the dual infeasibilities are recomputed from current bounds
on every solve, and `HEkkDual`'s ordinary flip/shift/phase-1 recovery handles
a wrong sign.

`HBS_EKK_PERSIST_CHECK=1` recomputes every reused value and compares it
bitwise;
`HBS_EKK_PERSIST_CHECK_CORRUPT=1` offsets each reused value before the
comparison so that every check must fail.

## Gates

| Gate | Mechanism | Pivots |
|---|---|---|
| `HBS_EKK_SOLVE_ERROR_CACHE` | reuse the last `factorSolveError()` value for an unchanged key, basic index and expected density | identical |
| `HBS_EKK_PRIMAL_REUSE` | reuse the last `computePrimal()` result for an unchanged key, basic index and nonbasic values | identical in every control |
| `HBS_EKK_AR_REPARTITION` | keep the row-wise matrix through partition-only invalidations; rewrite only reordered or repartitioned rows from a canonical copy | identical (bitwise equal to a fresh build) |
| `HBS_FREEZE_GUARD_TREE` | sample the freeze guard on warm tree solves only; no backstop on the resident LP | tie-breaking differs |

Two further gates of the original branch, `HBS_EKK_PRIMAL_DELTA` (update
`x_B -= B^{-1} sum a_j dx_j` with one FTRAN when only nonbasic values
changed) and `HBS_EKK_DUAL_PERTURBED_REUSE` (reuse or update the previous
final rebuild's perturbed duals), changed rounding and were removed on
2026-10-16 after a seed-paired set50 evaluation found them neutral or inert
(pooled 0.997 and 1.001; the latter left 40/40 trees identical). The
measurements below still name them as historical evidence; see
[measured negatives](measured_negatives.md#node-lp-matrix-bookkeeping).

Rate-limiting `factorSolveError()` was rejected: on enigma-0.9 the check
triggers 164 refactors in 189k calls, at update counts from 2 upward, so
skipping it would change refactor decisions. Caching the identical repeat
keeps every decision.

## Integration changes after branch review

The integration into `perf/node-lp-integration` also contains PR #17. Its
proof-local row-max scan remains the sole owner of proof-only column maxima;
`HBS_EKK_AR_REPARTITION` only retains and repartitions row coefficient storage.
Turning `HBS_EKK_INFEAS_ROWMAX=0` independently restores the original proof
accessor. A canonical row copy costs `nnz * (sizeof(HighsInt) + sizeof(double))`
for column indices and coefficients, plus one byte per column and row and
a dirty-row index list (up to `num_row * sizeof(HighsInt)`, excluding allocator
capacity). It shares the resident row starts. With 32-bit indices, the
coefficient copy adds approximately 12 bytes per matrix nonzero per HEkk.

Persistence checks reject nonfinite values and compare exact reuse bitwise,
including signed zero. (Incremental comparisons used finite-aware relative
errors until the incremental gates were removed.) The checker uses independent scratch reconstruction and preserves the
production caches and update chains. Exact primal reuse additionally guards
the FTRAN traversal selected by the input density. Version 8 of the trace
records persistence gates and native work counters alongside PR #17 metrics.

Measurements below describe the original persistence branch before these
integration changes. They do not establish performance of the combined build.
The original checker also refreshed delta chains and used arithmetic equality;
its reported checks are historical evidence, not validation of the hardened
instrument or of accumulated production delta chains.

## Replay measurements

Five traces captured with the pre-change binary (`-j 1`, 60 s), replayed with
`--no-time-limit`. Ratios are thread CPU time of the tree groups against the
gate-off replay of the same repetition (xuLarge1000-5: mean of 5
repetitions; others: 1-2). Single-run noise is about 5%.

| Trace | Warm solves | exact bundle warm / restore | `HBS_FREEZE_GUARD_TREE` warm | all gates warm / restore |
|---|---:|---|---|---|
| xuLarge1000-5 | 48 | 1.03 / 0.73 | 0.96 | 0.80 / 0.85 |
| cap6000-0.9 | 30,847 | 0.96 / 0.95 | 0.78 | 0.70 / 0.82 |
| enigma-0.9 | 81,134 | 0.93 / 0.96 | 0.89 | 0.84 / 0.92 |
| mine-166-5_0_100 | 2,904 | 0.94 / 0.97 | 0.87 | 0.82 / 0.93 |
| mitre-0.1 | 3,863 | 0.97 / 0.92 | 0.84 | 0.85 / 0.84 |

The exact bundle is `SOLVE_ERROR_CACHE + PRIMAL_REUSE + AR_REPARTITION`; its
outcome digests equal the gate-off replay on all five traces. Replay with
`HBS_FREEZE_GUARD_TREE` keeps the vectors frozen for every record, so it
overstates freezing where the full solver's tree guard still latches
(mitre-0.1).

Applicability (warm / restore solves): solve-error cache 66-82% / 49-52% of
checks; primal reuse 53-74% / 30-35% of computations, 61-78% warm with the
delta; repartition 95-100% of restore builds; perturbed dual reuse 69-100% of
warm perturbed solves (0% after a reinstall), cutting warm `computeDual()`
calls by 23-43%.

## Full-solver measurements

Nine instances, 60 s, `-j 1`, each gate run concurrently with a gate-off
control so both share the machine's load; the ratio is nodes per second of
branch-and-bound time. Concurrent off-vs-off pairs agree within 1.3% except
mine-166-5_0_100 (7.8%), whose gate-off trajectory itself is not
reproducible between runs. Where a gate changes pivots, the trees differ
(different LP iteration counts and, on OR30x250, mine-166, air03 and
drayage, different incumbents), so those ratios are not pure speed.

| Instance | exact bundle | `FREEZE_GUARD_TREE` | `+ DUAL_PERTURBED_REUSE` | all gates |
|---|---:|---:|---:|---:|
| xuLarge1000-5 | 1.15 | 1.02 | 1.05 | 1.16 |
| xuLarge800-1 | 1.11 | 1.00 | 1.04 | 1.12 |
| cap6000-0.9 | 1.06 | 1.20 | 1.20 | 1.29 |
| enigma-0.9 | 1.04 | 1.02 | 1.00 | 1.12 |
| OR30x250-0.25_9.dat-0 | 1.04 | 1.07 | 1.08 | 1.12 |
| mine-166-5_0_100 | 1.04 | 1.03 | 1.03 | 1.03 |
| mitre-0.1 | 1.06 | 1.18 | 1.20 | 1.17 |
| air03-0.1 | 1.02 | 1.03 | 1.02 | 0.98 |
| drayage-25-23_0_100 | 1.00 | 1.16 | 0.97 | 1.42 |

Individually (paired, same protocol): solve-error cache 0.98-1.05, primal
reuse 0.96-1.03, primal delta 0.96-1.03, repartition 1.14 and 1.19 on the two
xuLarge instances and 1.00-1.01 elsewhere. The exact bundle reproduced node
and LP-iteration counts on both completed xuLarge runs.

Time to optimality on ten xuLarge instances (500-1000 columns, two paired
repetitions each): branch-and-bound time geomean 0.957 with the exact bundle
(identical node and LP-iteration counts in 20 of 20 pairs) and 0.949 with all
gates (same node counts, LP iterations differ in 12 of 20); total time 0.983
and 0.964, since root work dominates these runs.

A fixed 20 s `sample` window of the cap6000-0.9 tree evaluated 36.3k nodes
gate-off, 38.5k with the exact bundle and 42.8k with all gates. Inclusive
shares of tree samples moved: `initialiseForSolve` 24.7% -> 16.1% (all),
`factorSolveError` 4.4% -> 2.3% (exact), `createRowwisePartitioned` 1.4% -> 0,
random-vector regeneration 2.3% -> 0.4% (all). On xuLarge1000-5 the tree took
17% fewer samples with the exact bundle (`createRowwisePartitioned` 10.6% ->
0.1%, the replacement repartition 2.1%); `computeDual` keeps its absolute
cost there because restore solves dominate that tree.

## Correctness

- 25 solved instances (10 xuLarge, enigma-0.5, 2AP05-1, interdiction40-7,
  interdiction35-1, bmilplib_410_8, general20-20-20-20-20-2, T1-6-2 and
  tree-25_1-3-3_001 in `mip-lp`, 7 plain MIPs) agree on status and objective
  with every gate on; the exact bundle reproduces node and LP-iteration counts
  on all 25.
- About 1.9 million full-solver `HBS_EKK_PERSIST_CHECK` comparisons over 10
  instances with every gate on (two builds): no failure; the largest deviation of an
  incremental update was 9.4e-7 absolute (mitre-0.1, within 1e-9 relative).
- Bilevel CTest suite green with gates off and with every gate on; the HiGHS
  `[highs_lp_solver]` unit cases with every gate on are a registered test
  (`hbs_ekk_persist_lp_unit`), which caught a retained row-wise matrix reused
  after a direct `invalidateBasisArtifacts()` during development.

## Recommendation

Default on (since 2026-10-15; `=0` disables each): the exact bundle (`HBS_EKK_SOLVE_ERROR_CACHE`,
`HBS_EKK_PRIMAL_REUSE`, `HBS_EKK_AR_REPARTITION`). The original controls matched final nodes and LP iterations
and reported 1-15% higher nodes per second on 8 of 9 instances. This is
historical local evidence; the combined build needs separate evaluation.
The 2026-10-16 seed-paired set50 evaluation (campaign `stack-eval-20261016`
in the evaluation scratchpad) removed `HBS_EKK_DUAL_PERTURBED_REUSE` (inert:
1.001, 40/40 identical trees) and `HBS_EKK_PRIMAL_DELTA` (0.997, within
noise). `HBS_FREEZE_GUARD_TREE` measured a pooled time-limit node-rate gain
of 7.8% with solved-instance time neutral (1.001) and stays off pending a
time-limit-heavy throughput check.

## Not done

- Actual unscaled cleanup solves (as distinct from proof-only row maxima)
  can still rebuild the row-wise matrix twice (about 3,000
  builds on the enigma-0.9 replay); retaining one matrix per scaling space
  would remove them.
- Restore solves cannot reuse duals or primals: the reinstalled basis is
  refactorized and differs from the resident one.
- The freeze guard's threshold (a windowed mean of 24 iterations) still
  latches on instances whose warm solves take many iterations whatever the
  vectors are (mitre-0.1).

## `HBS_FREEZE_GUARD_TREE` follow-up (2026-10-16, motherbase, unfinalized)

**Mechanism (from `HBS_FREEZE_GUARD_STATS`).** Without the knob, the
relaxation guard also samples root re-solves. On most instances it therefore
latches at about the 16th resident solve, after only about 6-10 tree solves,
and the whole tree regenerates the random vectors. With the knob, the guard
samples only warm tree solves, with two outcomes:

- *Instances whose warm solves stay cheap* never latch, or latch late, and
  keep frozen vectors for most of the tree. In a 60 s census these were
  enigma-0.9, exp-1-500-5-5, p0201-0.5, neos-957323, neos-1445765 and nexp-150
  (never), and ic97, cap6000-0.9, OR30x250 and nidda (after thousands of
  samples). ic97 is the clearest case: restore solves take 7.8 iterations
  frozen against 17.7 regenerated. This is where the knob gains throughput.
- *Instances whose warm solves are always expensive* latch anyway, but only
  at the 16th tree sample. That is later than the default guard, so they
  freeze more early tree solves.

**neos-950242** (about 100-150 iterations per warm solve) is in the second
class: the default latches after 10 tree solves, the knob after 16. After the
latch both arms regenerate, yet the knob's tree takes more LP iterations
(the same 47 nodes on most seeds). Branch-and-bound time over seeds 1-6 was
+5.5%, +14%, +21%, +20%, +14% and -13%; seeds 1-3 reproduce the
stack-eval-20261016 numbers exactly. These are trajectory effects of the
later latch, not slower frozen solves.

**Fix (same knob).** Trip as soon as the 16-sample decision is certain. The
window sum exceeding `24 * 16` before the 16th sample guarantees the latch.
This changes when the guard latches, never whether. neos-950242 now latches
after 4-8 tree solves. Its B&B time against the default is 0.91, 0.93, 1.00,
1.03, 0.92 and 0.86 (geo 0.94), against 1.10 for the unfixed knob.

**Time-limit throughput.** The set is 43 instances: 40 drawn from the 60
TL-with-tree instances of `fbbt-dualfix2-300`, stratified by family, plus the
3 set50 TL instances not already among them. Runs used 120 s, `-j 1`, seeds
1-3, against same-binary controls. Every run hit the time limit, with 0
correctness flags.

| arm | TL node rate pooled (per seed) | gap better / worse | dual better / worse |
|---|---|---|---|
| `HBS_FREEZE_GUARD_TREE=1` | 1.019 (1.075 / 0.994 / 0.990) | 36 / 27 | 33 / 20 |
| + fix (seeds 1-2) | 1.003 (1.030 / 0.977) | 26 / 16 | 22 / 14 |
| unfixed, seeds 1-2 only | 1.034 (1.075 / 0.994) | 26 / 17 | 24 / 13 |

The instances that gained on every seed are the persistent-freeze class:
ic97 1.18, cap6000-0.9 1.10, neos-957323 1.06, enigma-0.9 1.05, drayage 1.06.
The others scatter around 1 with trajectory noise (irp 2.50 / 0.96 / 0.98,
neos-934278 3.29 / 0.78 / 1.46). Fixed against unfixed is 0.970 on two seeds:
the early trip leaves the persistent class unchanged (ic97 0.998, cap6000
0.997) and moves only noisy instances.

**Verdict.** Keep both off. The set-level gain (+1.9%) is inside the
time-limit seed noise (about 1.5-5%). The real gain is confined to instances
where the tree stays frozen. The early trip removes the neos-950242 slowdown,
but shows no set-level benefit.
