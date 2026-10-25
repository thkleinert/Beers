# Lambda-probe propagation cost

The lambda-side node probe (`HBS_LAMBDA_PROBE`, `mip/HighsLambdaProbe.cpp`)
tentatively sets `lambda_i <= 0` for each candidate pair, propagates, and
backtracks. Its gates (deep gate, yield gate, exploration backoff) count
deterministic work: `HighsDomain::getPropWork` (rows propagated plus matrix
entries of activity updates) and one unit per pair scanned. Any change to the
deductions, their order, the rows queued or the work counted can therefore
move a gate decision, a pin and the whole tree. The changes recorded here
remove only work whose result is known in advance; deductions, domain stack
contents, capacity thresholds, queues and every work counter stay bit for
bit those of the original code.  The one exception is the opt-in
`HBS_PROP_ROW_STALE_CAP` (R43), which keeps a threshold the original code
would have recomputed and so changes queue decisions.

## Where the probe's time went (2026-10-15, Mac, `-j 1 -r lp-lp`, 300-node cap)

Temporary counters around the probe phases and inside `propagate()` (not
committed), plus macOS `sample` of the whole run. Times are probe-internal
shares; absolute values were taken under heavy machine load.

| | xuLarge1000-1 | OR30x250-0.25_6.dat-50 | interKP-300-100-2-1 |
|---|---|---|---|
| probe share of `evaluateNode` (sample) | 17 % | 42 % | 6 % of B&B |
| candidates / tier-1 / shallow / deep / pins | 561 / 0 / 561 / 501 / 4 | 21305 / 0 / 21305 / 20893 / 0 | 32378 / 7598 / 24780 / 3865 / 13015 |
| row propagation (`propagateRowUpper/Lower`) | 64 % | 56 % | 16 % |
| applying deductions (`changeBound` activity updates) | 6 % | 23 % | 45 % |
| backtrack (undo activity updates) | 5 % | 17 % | 13 % |
| candidate scan (`complementarityPairValue`) | 11 % | 1 % | 13 % |
| rows propagated / avg row length | 93.5k / 365 | 1.14M / 17 | 90k / 3 |
| rows with at least one deduction | 31 % | 50 % | 55 % |

Findings:

- Every propagated row is a dual-block row (stationarity, dual boxes, SD):
  the probe changes only dual columns, so primal rows are never queued.
- The cascade is two levels deep: `lambda_i <= 0` queues the stationarity
  rows of its column (a star: one shared dual feeds hundreds of rows), their
  deductions queue one more round, and that round deduces nothing further.
  About 90 % of the OR30 candidates queue no row at all and cost almost
  nothing.
- Inside a propagated row almost no entry can move: of the entries examined
  with no infinite contribution, 93 % (OR30) to 99.6 % (xuLarge1000-1) have a
  range smaller than the row's slack, so `adjustedUb/Lb` rejects them after
  the double-double arithmetic.
- `recomputeCapacityThreshold` rescans every propagated row after the
  propagation scan (inlined into `propagate()`; 19 % of the probe on OR30
  once the pre-test removed the arithmetic).
- On xuLarge1000-1 the scan computed the row activity of every row pair
  before testing the dual value, which rules most pairs out.
- One-off: the first `propagate()` of a fresh `HighsSearch` domain
  value-initializes the `2 * nnz` deduction buffer (7 % of xuLarge1000-1's
  probe samples). It is paid once per domain and was left alone.
- Backtrack is the reverse activity update of every deduction. Restoring
  saved activities instead would not be bitwise identical (HighsCDouble
  `a + d - d` need not return `a`, and the reverse update raises capacity
  thresholds that a restore would not), so it was not pursued.

## The changes

### `HBS_PROP_ROW_SKIP`: range pre-test in `propagateRowUpper/Lower`

With no infinite contribution, entry `j` of a row with slack `S` (rhs minus
minimal activity, or maximal activity minus lhs) can only move its column's
bound by `S / |a_j|`, starting from the bound that gives its extreme
contribution. When that move covers the whole range (`ceil(ub) - floor(lb)`
for integral columns), the candidate bound lands on or beyond the opposite
bound: `adjustedUb` gives `floor(bound + feastol) >= ub` (integral) or
`bound >= ub` (continuous) and rejects it; `adjustedLb` symmetrically. A
continuous move must also exceed `epsilon`, so the snap to the old bound
cannot turn it into an accepted change. The test runs in double with a
margin of `1e-12` times the magnitudes involved (rhs, activity,
`|a_j| (|lb| + |ub| + 1)`), three orders of magnitude above the rounding of
any step of the double and HighsCDouble paths, and rejects NaN and inverted
bounds. A skipped entry is one the full loop would not have emitted, so the
output array is identical in content and order. `prop_work_` counts rows,
not entries, and is unchanged. The function is shared by model rows and cut
rows, inside and outside the probe, and by plain MIPs.

`HBS_PROP_ROW_SKIP_SHADOW=1` evaluates the test without skipping and counts
entries it would have skipped that the full computation accepted.

### `HBS_PROP_ROW_SKIP_REL`: the relative-improvement clause (R38)

For a continuous column with two finite bounds `adjustedUb` / `adjustedLb`
accept a candidate only if it improves the bound by at least 30 % of the
range: `(ub - bound) / (ub - lb) >= 0.3` (upper) or
`(bound - lb) / (ub - lb) >= 0.3` (lower).  The candidate sits
`slack / |a_j|` from the opposite bound, so a move above `0.7 (ub - lb)`
leaves less than 30 %.  The clause skips an entry when the margin-reduced
slack `s` (the same `s` as above) satisfies `s > |a_j| epsilon` (no snap to
the opposite bound) and `s > 0.7 (1 + 1e-9) |a_j| (ub - lb)`: the true
relative improvement is then below `0.3 - 7e-10`, far outside the rounding
of the double quotient that `adjustedUb/Lb` compare against 0.3.  Integral
columns and columns with an infinite bound keep the range test only.  On
OR10x250-0.50_2.dat-50 (seed 0) it cut the probe's entries that reach the
HighsCDouble path from 17.4M to 12.5M; the shadow (which evaluates the whole
test) found 0 mismatches in 1.12G tests over the R38 instances.

### `HBS_PROP_ROW_INF_SKIP`: the infinite entry of a one-infinity side (R41)

A side with exactly one infinite contribution can only deduce on that
entry: its column's bound on the side of the infinite contribution is
infinite, and the candidate `c = (side - finite activity) / a_j` tightens the
opposite bound.  On the stationarity rows of the pair model this is the
dominant case (OR30x100-0.50_10.dat-50, seed 0: 72M one-infinity sides per
solve, almost all on the lower side, against 67.6k accepted deductions), and
each candidate paid the full HighsCDouble quotient plus `adjustedLb/Ub`.
The pre-test skips the candidate when an upper-bound candidate satisfies
`c >= ub - 1000 feastol` (continuous; the column's lower bound is `-inf`, so
neither the snap nor the relative rule applies first and `adjustedUb` rejects
`bound + 1000 feastol >= ub`) or `c >= ceil(ub) - feastol` (integral:
`floor(c + feastol) >= ub`), and a lower-bound candidate symmetrically with
`c <= lb + 1000 feastol` or `c <= floor(lb) + feastol`.  `c` is evaluated in
double from the renormalized activity; the margin is `1e-12` times
`(|side| + |activity|) / |a_j| + |c| + |bound| + 1`, orders above the
rounding of that evaluation, of the HighsCDouble quotient and of the
comparisons in `adjustedUb/Lb`.  A side's single deduction is therefore
emitted exactly when it was before.  The test follows `HBS_PROP_ROW_SKIP`
(off when the range pre-test is off) and is shadowed with it:
`HBS_PROP_ROW_SKIP_SHADOW=1` also prints
`[prop-row-inf-skip-shadow] tests / would-skip / mismatches`.  R41 shadow,
seed 0: 0 mismatches; it skips 98.9 % (OR10x250-0.50_2), 98.4 % (OR5x500),
88.9 % (OR10x500-0.50_6), 93.3 % (general30-30-20-20-20-2) and all of
interKP-500-100-2-2's tested candidates.  5-seed panel (6 instances, 30
seed pairs, all trees identical): probe time OR 0.91-0.96, B&B sgm 0.989.

### Activity updates: per-column parts evaluated once (R38, no knob)

`updateActivityLbChange` / `updateActivityUbChange` evaluated
`computeDelta` and `updateThreshold*Change` per matrix entry, although only
the entry's coefficient varies: the case split on infinite bounds, the
HighsCDouble difference `newbound - oldbound` and `boundRange` of the
column's new range are now evaluated once per call (`BoundMoveDelta`,
`movethreshold`).  Per entry the same counter step, the same product
`base * val` and the same `max(threshold, |val| * range, feastol)` are
computed, so every activity and threshold is bitwise the old one.  Forward
updates and the probe's backtracking both run through these loops.

### `HBS_PROP_FUSED_CAPACITY`: capacity threshold in the propagation scan

After `propagateRowUpper/Lower`, `propagate()` called
`recomputeCapacityThreshold(row)`, a second scan of the same row with the
same column bounds (the scans are const; deductions are applied afterwards).
The first full scan now evaluates the same expression
(`max({cap, |a| * boundRange(ub, lb, feastol, type), feastol})` over unfixed
columns, starting at `-feastol`) in the same entry order, so the stored
value is bitwise the recomputed one. Rows where both sides have more than one
infinite contribution are not scanned and keep the separate pass. Cut rows
are unchanged.

`HBS_PROP_FUSED_CAPACITY_SHADOW=1` recomputes after every fused scan, keeps
the recomputed value and counts bitwise differences.

### `HBS_PROP_ROW_BOTH`: both sides of a row in one scan (R38)

The dual-block rows are mostly equalities (stationarity), and a queued
equality usually propagates both sides: `propagate()` then read the row
twice, once per side.  `propagateRowBoth` reads it once and runs both sides'
per-entry code on the same column bounds.  The deductions of a scan are only
applied after the whole round's scan, so neither side sees the other's
output; the upper side writes to `boundchgs[0, nup)`, the lower side to
`boundchgs[Rlen, Rlen + nlo)`, moved down to `nup` afterwards, which is
where `propagateRowLower` would have written them.  The capacity threshold
is requested exactly when the separate upper call would have requested it
(at most one infinite contribution on the minimal-activity side) and is the
same expression over the same entries in the same order.  The activity
renormalizations and side conditions are evaluated in the original order.
Rows with more than one infinite contribution on a side, and every row while
a shadow runs, keep the separate calls.

### `HBS_LAMBDA_PROBE_DUAL_FIRST`: activity-free candidate pre-filter

The candidate scan now tests the conditions that need no row activity first:
the clamped dual value, the dual column's upper bound and whether the pair's
primal side is still open in the node. It calls
`complementarityPairValue` (for a row pair, a pass over the row) only for
pairs that pass. Every condition is a skip in the original loop, so the
candidate list and its order are unchanged, and the work counter still adds
one unit per pair.

### `HBS_PROP_ROW_FIXPOINT`: a row side at its fixpoint (R43, opt-in)

R41 found that half of the probe's row scans on OR rescan a row already
scanned in the same probe, and that no scan can be dropped bit for bit
because each one recomputes the row's capacity threshold.  The scan's two
outputs separate, though: the deductions of a side depend only on that
side's inputs, and the threshold can be computed by whichever scan of the
row still runs, or by `recomputeCapacityThreshold`.

The upper side (`rhs >= a x`, minimal activity) reads the minimal activity
and its infinity count, the bound of each entry that gives its minimal
contribution, and per entry the opposite bound, which is the one it
deduces.  Every change of a minimal-contribution bound passes
`updateActivity*Change`, which now sets a per-row flag
(`propDirtyMin_`, maximal contributions `propDirtyMax_`); an upper-side scan
clears the flag and records the domain's epoch, which advances on every
loosened column bound (`doChangeBound`), every row-side change, every bound
change on an infeasible domain (whose activity updates are skipped or
reverted) and every activity reset.  While the flag is clear and the epoch
current, only the deduced bounds can have changed, and only by tightening:

- a candidate the last scan accepted was applied (or something tighter was),
  so the same candidate now meets a bound at or below `adjustedUb`'s value
  for it and is not an improvement;
- a candidate it rejected is rejected again, because every rejection rule is
  monotone in the deduced bound: `bound < ub` and `ub - bound > 1000 feastol
  |bound|` (integers) and `bound + 1000 feastol < ub` (continuous) exactly;
  the 30 % relative rule `(ub - bound) / (ub - lb) >= 0.3` (or over
  `max(|ub|, |bound|)` when `lb` is infinite) only up to the rounding of its
  quotient, so a scan that rejected a candidate with a computed ratio within
  `1e-12` of 0.3 (`propRejectNearTie`) leaves no record.

The lower side is symmetric.  Level 2 also skips a one-infinity side whose
infinite entry -- its position cached from the side's last scan and
re-verified -- fails the `HBS_PROP_ROW_INF_SKIP` test: that side's only
candidate is rejected by an absolute rule, so the side is recorded as a
fixpoint as well.  A skipped side is still dequeued and counted in
`prop_work_`, and the row's threshold is still computed (fused into the other
side's scan, or by `recomputeCapacityThreshold` when no side runs), so
deductions, their order, thresholds, queues and work counters are those of the
full scan.  The fixpoint path calls its own instantiation of the scans
(`propagateRow*Impl<true>`, which report the near-tie and the infinite
entry); the default scans are `<false>` and keep their code.  Two cheaper
attempts at reporting this through the default scans (a mutable member, an
extra pointer argument) slowed the default path's scan by 8-13 % on
OR30x100-0.50_10.

`HBS_PROP_ROW_FIXPOINT_SHADOW=1``HBS_PROP_ROW_FIXPOINT_SHADOW=1` evaluates both tests at level 2, scans
anyway and prints `[prop-row-fixpoint-shadow]` counters; a mismatch is a
side the tests would skip that deduced something.  The registered test
`hbs_lambda_probe_propagation_identity` runs levels 1 and 2 and the shadow
(identical outcomes and probe counters, 0 mismatches).

### `HBS_PROP_ROW_STALE_CAP`: no threshold recompute without a scan (R43, opt-in)

With the fixpoint test on, 44 % of the dequeued rows on OR30x100-0.50_10
need no scan of either side and only recompute their threshold.  The knob
keeps the stored threshold instead, when no bound has been loosened since it
was last computed exactly (`PropRowFix::capEpoch`): bounds have only
tightened since, which only lowers the true capacity, so the kept threshold
is at least the recomputed one and `markPropagate` queues at least what it
would have queued.  Deductions never read the threshold.  More queueing
means more dequeued rows, more `prop_work_` and different gate decisions, so
the tree changes (class b; `--preset legacy-search` sets it to 0).

### Applying and undoing deductions (R46, measured, nothing shipped)

On the OR cells the probe's deductions fall mostly on dual columns that
appear in every stationarity row: on OR10x500-0.50_10 (seed 0) 88.9M forward
activity updates in probes touch 561M matrix entries, 72.6M of the updates
on length-1 columns and 0.84M on the dual columns of the follower rows
(about 500 entries each), which carry three quarters of the entries; OR30x100-0.50_10 43.0M updates /
247M entries.  Every probe update is a tightening; 384M entries call
`markPropagate` (155M queue the row, 113M find it queued), 33M touch a side
that cannot propagate.  47 % (OR10x500) and 29 % (OR30x100) of the forward
entries are undone before any scan of their row reads them.  By profile
(samples split by anatomy bucket), applying is 63 % activity updates (of
which the HighsCDouble arithmetic is about a sixth), 12 % `markPropagate`,
8 % `changeBound`, 6 % the apply loop, 4 % `doChangeBound`, 2 %
complementarity marks, 1 % objective propagation; undoing is 68 % activity
updates, 14 % `doChangeBound`, 7 % `backtrack`, 5 % complementarity marks.
No bitwise restructuring of the update loop moved it (two passes, a
branch-free side select), and a plain-double activity bounds what a
cheaper arithmetic can save at 1.2-1.8 % of B&B; see
[measured negatives](measured_negatives.md) (R46).

## Evidence

All on a Mac (arm64, 8 cores) on 2026-10-15/16, `-t 300 -j 1 -r lp-lp
--highs-option mip_max_nodes=300` unless noted, one solver process at a time.
The machine was shared with other jobs (load average 14-150 during the
runs), so the timings below are local diagnostics, not a benchmark claim.

**Identity.** Arms: all gates on (default), all three off, row-skip shadow,
fused-capacity shadow. Compared: status, primal and dual bound, nodes, LP
iterations, synthetic ticks and every `HBS_LAMBDA_PROBE_STATS` counter
including the order-sensitive probe fingerprint.

| instance | outcome (on) | probe candidates / pins | row-skip shadow: tests / would-skip / mismatches | fused shadow: checks / mismatches | arms |
|---|---|---|---|---|---|
| xuLarge1000-1 | Optimal, 72 nodes, 3794 LP it. | 561 / 4 | 14.66M / 14.40M / 0 | 112036 / 0 | identical |
| xuLarge600-1 | Optimal, 15 nodes | 50 / 0 | 1.02M / 0.90M / 0 | 6367 / 0 | identical |
| OR30x250-0.25_6.dat-50 | node limit, 9147 LP it. | 21305 / 0 | 14.95M / 14.14M / 0 | 1.30M / 0 | identical |
| interKP-300-100-2-1 | node limit, 36419 LP it. | 32195 / 12844 | 2.21M / 1.37M / 0 | 386958 / 0 | identical |
| general20-20-10-20-20-4 | node limit | 1990 / 28 | 295292 / 276852 / 0 | 25636 / 0 | identical |
| bmilplib_410_8 | Optimal, 5 nodes | 14 / 0 | 209732 / 136142 / 0 | 1150 / 0 | identical |
| rndgraph-25_1-3-3_002 | Optimal, 5 nodes | (no candidates) | 19494 / 13447 / 0 | 1649 / 0 | identical |
| interdiction55-10 | Optimal, root | (no tree) | -- | 55 / 0 | identical |
| enigma-0.500000 | node limit | 1310 / 0 | 14447 / 11073 / 0 | 430 / 0 | identical |
| T1-6-2 (`-r mip-lp`) | Optimal, 112 nodes | 104 / 0 | 27341 / 22969 / 0 | 1369 / 0 | identical |
| drayage-25-23_0_100 | node limit | 418451 / 0 | 113193 / 0 / 0 | 84649 / 0 | identical except total LP iterations |

drayage's total LP iterations differ between every pair of runs, including
three runs of the all-off arm (114050, 115243, 114551): its heuristics run on
wall budgets. Bounds, nodes, synthetic ticks and all probe counters,
fingerprint included, are equal in all of its runs. xuLarge1000-1 likewise
drifts under heavy load (its root heuristics and complementarity probe have
deadlines; one all-off run at load ~80 ended with 76 nodes, two reruns with
72), so identity comparisons on it need matched load or a same-arm control.
The plain MIP `bell5` (`highs` binary) is identical in all arms (316 nodes,
1936 LP iterations). The registered test `hbs_lambda_probe_propagation_identity`
repeats the comparison on general20-20-10-20-20-4, bmilplib_110_10, T1-6-2
(`mip-lp`) and bell5, with each gate off individually; it fails when the
pre-test is weakened to half the range or the fused threshold is perturbed by
one part in 10^15 (both checked once by hand).

`-j 4` full solves (no node cap) agree on status and bounds: xuLarge1000-1
Optimal, 72 nodes in both arms; interKP-300-100-2-1 Optimal 1585.58553719 in
both; OR30x250 reaches the 300 s limit in both with the same incumbent and
dual bounds 34666.8 (on) / 34668.6 (off), node counts load-dominated.

**Timing.** Five alternating pairs per instance (order flipped each round),
wall time inside `lambdaProbeNode` (`HBS_LAMBDA_PROBE_STATS`) and the
reported branch-and-bound time; median [range]. Every run of an instance had
the same outcome and probe counters.

| instance | probe off | probe on | ratio | tree off | tree on | ratio |
|---|---|---|---|---|---|---|
| xuLarge1000-1 | 0.338 [0.318-0.348] s | 0.225 [0.201-0.228] s | 0.67 | 2.48 [2.46-2.54] s | 2.38 [2.34-2.46] s | 0.96 |
| OR30x250-0.25_6.dat-50 | 0.326 [0.304-0.335] s | 0.228 [0.227-0.232] s | 0.70 | 1.04 [1.00-1.07] s | 0.94 [0.92-1.01] s | 0.90 |
| interKP-300-100-2-1 | 0.048 [0.048-0.054] s | 0.042 [0.041-0.046] s | 0.87 | 0.75 [0.74-0.81] s | 0.73 [0.72-0.75] s | 0.97 |

The tree saving includes node propagation outside the probe, which uses the
same row scan. Earlier single-gate pairs (row skip alone, three pairs) gave
probe ratios of about 0.75 on both xuLarge1000-1 and OR30x250.

What is left: applying deductions and backtracking them (the forward and
reverse activity updates, about 40 % of the remaining OR30 probe and most of
interKP's) and the pre-test itself. The pre-test leaves little to a stronger
test: on OR30x250 only 0.2M of 14.95M examined entries were neither skipped
nor accepted, so a test that also used `adjustedUb/Lb`'s 30 % relative
improvement rule could skip at most 1.4 % more entries.

## R43 evidence (metalgearray, 2026-10-25)

`~/benchmarks/pin-node-lp-20261018/reports/R43-probe-propagation-levers.md`;
`-r lp-lp -j 1 -t 300`, one single-thread solver per CPU.

**Shadow** (`HBS_PROP_ROW_FIXPOINT_SHADOW=1`, seed 0): 0 mismatches and 0
one-infinity mismatches on 14 instances; probe fingerprints equal to the tip.

| instance | side tests | fixpoint skips | one-infinity skips | dequeued rows / needing no scan |
|---|---|---|---|---|
| OR30x100-0.50_10.dat-50 | 131.4M | 39.8M | 41.0M | 84.8M / 37.1M |
| OR30x100-0.50_5.dat-50 | 230.1M | 69.4M | 67.8M | 147.0M / 61.9M |
| OR10x500-0.50_10.dat-50 | 317.4M | 94.5M | 55.0M | 182.6M / 46.8M |
| OR5x100-0.25_7.dat-0 | 405.6M | 105.9M | 87.6M | 241.8M / 74.4M |
| OR10x250-0.50_2.dat-50 | 20.2M | 5.9M | 4.4M | 11.8M / 3.5M |
| general30-30-20-20-20-2 | 2.41M | 0.21M | 1.51M | 1.29M / 0.75M |
| interKP-500-100-2-2 | 2.18M | 0.51M | 0.03M | 1.11M / 0 |

**Buckets** (OR30x100-0.50_10, seed 0, two runs per arm): probe row scans
8.65 s (tip) -> 7.3 s (`=2`) -> 6.3 s (`=2` + `HBS_PROP_ROW_STALE_CAP`);
applying deductions +0.15 s and undo +0.06 s (the dirty flags).

**Panel** (seeds 0-4, 14 instances: five lungo/espresso OR cells, OR10x250,
OR5x500, OR10x500-0.50_6, interKP-500-100-2-2, general30, eilB101, air04,
2AP05-25, xuLarge1000-6; all arms interleaved in one batch): B&B shifted
geomean against the frozen tip / the same binary with the knobs off --
knobs off 1.003 / --, `HBS_PROP_ROW_FIXPOINT=2` 1.001 / 0.998 (trees
identical), with `HBS_PROP_ROW_STALE_CAP` 0.999 / 0.996 (OR30x100-0.50_10
0.980, OR30x100-0.50_5 0.989, general30 0.986 against knobs off).  Earlier
batches put the same arms anywhere from 0.991 to 1.006 against the tip: the
long OR runs drift by up to +-3 % between batches, so only the interleaved
batch is evidence.  Both knobs stay opt-in.
