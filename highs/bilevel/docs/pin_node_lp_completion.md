# `feat/pin-node-lp`: audit completion report

This report answers the owner's audit of `feat/pin-node-lp` (received
2026-10-22, audited snapshot `5c32dbef01`). It covers the nine audit items:
which commits settle each one, the final architecture and its selection
controls, the evidence behind each change, the build and test results, and
what is still open.

Every measurement below carries the revision it was taken on. Three labels
mark where a number comes from:

- **audit**: reproduced during the audit work (A1-A4, 2026-10-22/23) on the
  stated revision;
- **historical**: from the branch's development campaigns and reports before
  the audit (`STATE.md`, reports M*/R*/S*/T*). These ran on earlier revisions;
- **pending**: the whole-solver campaign on `e27aef395` that is running now.

The working reports are machine-local:
`~/benchmarks/pin-node-lp-20261018/reports/{AUDIT-5c32dbef0,A1-reconcile,A2-strategy-interface,A3-provenance-portability,A4-native-gates-policy}.md`.

## 1. Revisions

| role | revision |
|---|---|
| audited snapshot | `5c32dbef01ce3c7316a5027636a6f9c8137707c5` |
| feature input to the reconciliation (superset of the snapshot) | `432914f20080fb2db63f6893663887e3c11618cb` |
| integration reference (`origin/bilevel`, merge of PR #25) | `237ecd43d21fa7e1f49e7c8d08e6169f49041238` |
| merge bases of feature and integration | `dbf42dfa8` (PR #30), `6fa840ce5` (PR #31) |
| reconciliation merge | `e7708faf71ac63af4cbea0f78b1c70b3ac8099e3` |
| tip with A1-A4 merged (the campaign binary) | `e27aef3953dba41bf61d456181a7fb8686cc0c97` |
| this report and the documentation reconciliation (A5) | the `docs:` commits on top of `e27aef395` |

Commits per audit item (`git log 237ecd43d..e27aef395`, first-parent; each
is one logical change):

| item | commit(s) | subject |
|---|---|---|
| 1 reconcile with integration | `e7708faf7` | merge: bring origin/bilevel 237ecd43d (PR #25 final, #32-#47, #34) into pin-node-lp |
| 2 face canonicalization as a branching strategy | `e360dcef2` | mip: make face canonicalization a selectable branching-point strategy |
| 3 LP-interface boundary | `65bd26339` | lp_iface: keep the pin engine behind LpSolverInterface |
| 4 provenance | `e27aef395` | pin: replace HiGHS-derived engine recipes with literature or remove them |
| 5 PADM accounting | `632b2bdf4` | padm: charge block solves max(factor work, pricing floor) in clamp and ticks |
| 6 native-simplex gates | `744f0fefa` | simplex: verify noise-only infeasibility proofs on a refined ray |
| 7 engine vs policy | `27bb8cd58`, `6ea01765d` | mip: keep the probe route off when HBS_PIN_NODE_LP=0; app: add --preset legacy-search for the pre-pin search policy |
| 8 portability and tests | `87f5c7b1e`, `409a6b1fb`, `6c5b4aac2`, `78969b7ae` | pin: share the solve-path model between minor factor and update; check: guard CPU affinity and cycle counters in the pin bench tools; check: make the pin factor, trace and probe tests platform-robust; build: link the upstream LP conformance test with Threads |
| 9 documentation | A5 `docs:` commits | this report; solver_options, pin_node_lp, lp_solver_interface, branching_policies, measured_negatives, module map |

**Imported vs new.** The merge `e7708faf7` brings exactly the 55 commits of
`git log 432914f20..237ecd43d --no-merges`. These are PR #25's final tail and
PRs #32-#47, including #34's PADM work budget. Before the merge, the feature
branch already contained the rounding, DVS, #27 and #31 fixes through its
merges of `dbf42dfa8` and `6fa840ce5`. Those fixes are imported work, not Pin
changes. A1 checked that no integration line was lost: of the integration
commits' added lines, exactly 3 are missing from the merged tree, and all 3
are intentional. The deviations, resolved by behaviour:

- **Rejected-leaf pairs (#37).** They are evaluated on the LP point that the
  original-space check judged (`rawsol`). A2 confirmed this choice.
- **Node PADM clamp.** The feature's trailing `.clamp_every_solve(true)` was
  removed so that #34's rule stands.
- **Replay signature.** `replayNodeLpTrace` keeps the feature's observer
  argument.
- **PADM pricing floor.** The feature's floor (`c9b89b8bb`) was withdrawn in
  the merge and re-applied on top of #34 as its own commit, `632b2bdf4`.

## 2. Final architecture and selection controls

**Engine.** `pinlp` (engine `sparse`, `highs/lp_iface/pin/`) is an
independent sparse bounded dual simplex. It is an internal hybrid of the
`highs` backend (`HighsLpBackend`), not a separate backend kind: it depends
on that adapter's native solver for its bootstrap, fallback and checkpoints.
The two parts work as follows:

- **Callers.** They reach the engine only through request hints and the
  neutral route surface of `LpSolverInterface`: `LpSolveResult::route`,
  `saveIterateForHints`, `hintedIterateSaved` and `leaveHintedRoute`. Since
  `65bd26339` no caller downcasts to seed, inspect or release the engine.
- **Face LP.** The face LP of the branching-point strategy is always an
  `LpSolverInterface` instance of the selected backend. It gets the MIP's
  remaining time and the relaxation's remaining work deadline.

The production MIP and bilevel LP paths have no raw-`Highs` solve left. The
one tagged hatch is the opt-in diagnostic `HBS_S2_SHADOW`, in
`mip/HighsLpRelaxationDiagnostics.cpp`. Details:

- [lp_solver_interface.md](lp_solver_interface.md#independent-node-engine-inside-the-highs-backend)
  covers bootstrap, routes, results, fallback, limits, capabilities, state
  and backend selection;
- [pin_node_lp.md](pin_node_lp.md#architecture-and-selection-controls) has
  the route table.

**Selection controls.**

| control | what it selects | default |
|---|---|---|
| `HBS_PIN_NODE_LP` | the engine on every route of the `highs` backend; any value other than `1` makes every LP native (since `27bb8cd58` including the probe route's mechanics) | on |
| `lp_backend` / `--lp-backend` | `highs`, `highs-upstream` (pristine 1.15.1, optional build) or `cplex` (optional build); the engine exists only in `highs` | `highs` |
| `HBS_PIN_*` route switches | per-context routes: `HBS_PIN_SEPA_ROUTE`, `_PROBE_ROUTE`, `_PROBE_COPIES`, `_CLEANUP`, `_FACE_LP` (on); `_MIP_NODES`, `_ROOT_ROUTE`, `_DIVE` (off) | see [solver_options.md](solver_options.md) |
| HiGHS option `mip_complementarity_branching_point` | branching-point strategy `node`, `face`, `auto` or a registered one, composed with any pair-selection policy (`mip_complementarity_branching_policy`); empty reads `HBS_FACE_CANON` (unset = `auto`) | empty = `auto` |
| `--preset legacy-search` | the 11 class (b) and (c-semantic) policy knobs at their `237ecd43d` values; leaves the engine, cut mode and backend alone | off |

**Comparison recipes.**

| comparison | arms | what is held fixed |
|---|---|---|
| engine only | `--preset legacy-search` with vs without `HBS_PIN_NODE_LP=0` | search policy at the pre-feature values |
| policy only | `HBS_PIN_NODE_LP=0` with vs without `--preset legacy-search` | native LPs in both arms |
| engine at today's default policy | default vs `HBS_PIN_NODE_LP=0` | includes the two engine-route probe gates (class c-semantic), which only act on the engine route |
| whole feature vs integration | default vs `HBS_PIN_NODE_LP=0 --preset legacy-search` | the second arm reproduces `237ecd43d` (below) |

**Equivalence of the legacy arm (audit, A4).** The integration build
`237ecd43d` was run against tip + `--preset legacy-search` +
`HBS_PIN_NODE_LP=0` on 12 instances at `-t 120 -j 1`: 2AP05-25,
OR10x500-0.50_6.dat-0, air04-0.1, eil33-2, eilB101, enigma-0.5,
general30-30-20-20-20-2, interKP-500-100-4-2, lseu-0.9, ns1688347,
rndgraph-50 and xuLarge1000-1. Status, objective, node count and LP
iterations were identical on all 12. A2 then showed its own changes to be
bitwise-preserving at `65bd26339`. Its identity runs on 11 instances in three
modes matched `6ea01765d` exactly.

## 3. PADM work measure (item 5)

One quantity is used both by the clamp callback (every simplex iteration,
`HEkk::bailout`) and by the post-solve charge (`charge_solve`,
`synthetic_ticks()`):

    work(solve) = max( update ticks + build ticks / 64,
                       iterations x HBS_PADM_TICKS_PER_NZ x nnz(A) )      HBS_PADM_TICKS_PER_NZ = 0.5

- **Maximum, not sum.** The floor was calibrated against whole-iteration wall
  time, which already includes the factor solves, so a sum would charge them
  twice.
- **Scope of the iteration count.** It is the per-run counter, which
  `Highs::run` zeroes, on persistent block models too.
- **Kept from PR #34:** the cumulative-clock `time_limit` offsets,
  factorization-work accounting, deterministic in-solve enforcement, the clamp
  factor (1x with an incumbent, 5x without; lanes 1x; serial root unclamped)
  and wall mode without a tick clamp.
- **Explicit limitations:** a MIP first block (its internal LPs are neither
  seen nor clamped) and barrier iterations get no floor.
- **Control.** `HBS_PADM_TICKS_PER_NZ=0` is exactly the PR #34 measure.

Evidence (audit, A1, on `632b2bdf4`):

- **INVERT-bound case.** An INVERT-bound first-block solve on
  neos-1337307_0_100 was stopped by the 1x clamp at its budget: build/64
  3.76e8 against a floor of 1.42e8.
- **Pricing-bound cases.** Pricing-bound solves occur on ns1688347,
  mine-90 and bmilplib_110.
- **`hbs_padm_work_measure` (new, deterministic).** It requires both kinds of
  solve. Every traced solve must obey the formula, and the callback's reading
  must equal the charge at an iteration boundary.
- **`hbs_padm_work_wall` (new).** It covers wall mode with and without an
  incumbent.
- **`hbs_node_padm_work_budget`.** It checks the same measure in its two
  clamped runs.
- **Live instrument.** Dropping the floor from the callback only fails
  `hbs_node_padm_work_budget`.

Design text: [determinism.md](determinism.md#padm-work-measure-factor-work-and-pricing-floor-2026-10-22).

## 4. Native certificate validation (item 6)

**`HBS_EKK_PROOF_BASIC_NOISE` (default on).** A4 followed the proof through
the whole downstream path:

1. `proofOfPrimalInfeasibility`;
2. HApp's re-check on the unscaled LP;
3. the exported ray, a fresh BTRAN;
4. `HighsLpRelaxation::run`, which prunes on the LP status alone, as
   pristine upstream does;
5. `storeDualInfProof`, which rebuilds and re-verifies the conflict row.

Node pruning therefore trusts the HEkk verdict. The original rule
(`8ac723ae0`) dropped every small basic entry and judged the rest, and it
accepted invalid certificates in two hand-made cases that must be refused:

- **Wrong ray on a feasible LP.** The row `1e-6 x0 + 1e4 x1 >= 2e4`, with
  multipliers `e_0`, was accepted.
- **Noise on a large finite bound.** An entry of -1e-8 on `x0 >= -1e12` turned
  a gap of 1000 negative, and the proof was still accepted.

The rule since `744f0fefa` (the refined-ray rule):

1. **Reference criterion.** Apply it to the ray as passed (infinite-bound
   mass <= 1e-9 and gap > tolP). If it passes, accept.
2. **What counts as noise.** Only entries on basic, non-leaving columns with
   an infinite bound in the entry's direction and
   |v| <= 1e-9 * max(1, max|proof|). Finite-bound entries always count.
3. **Refinement.** If the criterion fails only through noise, refine the ray
   once (`y += B^-T (e_p - B^T y)`) and re-assess it. Accept if the refined
   ray meets the reference criterion, or if it fails only through basic noise
   of mass D <= 1e-9 x its gap G. Refuse otherwise.
4. **What this certifies.** Any point within the row and column bounds needs
   some noise column with |x_j| >= G/D >= 1e9. The reference criterion's own
   worst case certifies only |x_j| >= 100.

The strict variant (the refined ray must pass the unmodified criterion) is a
measured negative. It refused 924 of 1030 noise-only proofs on enigma, because
products rounded to double keep 2e-9..7e-9 absolute
([measured_negatives.md](measured_negatives.md#native-proof-noise-verification-the-strict-variant-a4-2026-10-23)).

Tests (audit, A4): `check/bilevel/TestEkkGates.cpp` is registered as
`hbs_unit_ekk_gates`, `..._noise_off` and `..._samestate_off`. It builds a bare
HEkk on hand-made LPs and checks every case against a separate solve of the
true status. Cases that must be refused:

- an extra non-noise entry;
- the wrong ray on a feasible LP;
- noise on a finite bound.

Cases that must be proved:

- noise on a free basic column, proved through the refined ray;
- rows 1e6 / 1e-3;
- two free basic columns, proved by the mass bound.

Live-instrument controls also fail:

- accepting noise-only proofs unverified fails cases 1, 1b and 2;
- setting finite-bound entries aside fails case 3.

Panel (18 instances, both engine arms, `-t 60`): noise-only proofs occur on
enigma-0.5 native (196: 187 accepted, 128 of them by the mass bound, 9
refused), general30-30-20 native (33) and eil33-2 (1 per arm). The gate's
whole-solver effect is within seed noise (enigma 34105 vs 36418 nodes). The
R8 eil33-2 spiral, which motivated the gate, does not occur at this tip in
either arm. The gate stays on because of R8's trigger (historical) and its
now-tested soundness.

**`HBS_EKK_OBJBOUND_SAMESTATE` (default on).** Its state lives in the
`HEkkDual` of one solve and is reset by `initialiseSolve()`. Every edit,
restore, `setBasis` or new run therefore starts without it. A skip only
defers a cutoff, and `kObjectiveBound` still requires an exact check. The test
is e226 with `simplex_update_limit=1` over this sequence:

1. fresh solve;
2. warm re-solves with the bound below and above the optimum;
3. logical-basis restore;
4. cost edit;
5. bound edit;
6. row add;
7. row delete.

Every status matches an unbounded reference. The skip counter is > 0 with the
gate and 0 without it.

**Pristine backend.** The pristine `highs-upstream` sources are untouched:
`git diff 237ecd43d -- cmake/upstream-lp cmake/lp-iface-upstream.cmake` is
empty. They passed the upstream-enabled suites listed in section 6.

## 5. Provenance disposition (item 4)

**Search scope.** A3 compared `pin/` with `HEkk*`, `HEkkDualRow`, `HFactor*`
and the HiGHS scaling code. Identifier overlap with the HiGHS headers is
limited to generic words and `chooseRow`, which is renamed
`selectLeavingRow`.

**Replaced by literature.**

- **Entry cost perturbation (default on).** It had reproduced
  `HEkk::initialiseCost`: base `5e-7 max|c|`, fourth root above 100, cap 1
  below 1 % boxed, `(1+r)(1+|c|) base`, sign of `c` for boxed columns. It is
  now Koberstein (2005), *The dual simplex method, techniques for a fast and
  stable implementation*, PhD thesis, Universität Paderborn, section 6.3.1,
  steps 1, 2 and 4: magnitude `100 eps_D + psi |c_j|` with psi = 1e-5,
  randomised `0.5 (1 + mu_j)`, clamped by powers of 10 (eq. 6.36, 6.39,
  6.40). Step 3, the density weights, is selectable through
  `HBS_PIN_PERTURB_DENSITY`. The sign rule is the engine's own: towards the
  finite lower bound (`HBS_PIN_PERTURB_SIGN=2`).
- **Auxiliary dual phase-1 free box.** It was 1000, a HiGHS value. It is now
  1e4, Koberstein section 4.2.1, eq. 4.8.

**Removed** (all default-off measurement arms):

- the final entering fallback `finalCompare = min(0.1 max|alpha|, 1)`
  (`HBS_PIN_LARGE_ALPHA`, `HBS_PIN_ALPHA_BAND`);
- the candidate threshold ramp 1e-9 / 3e-8 / 1e-6 (`HBS_PIN_CAND_RAMP`);
- the near-optimal perturbation gate (`HBS_PIN_PERTURB=3`);
- the six-pass, 2^±20 geometric scaling replica (`HBS_PIN_SCALE_MODE=1`).

**Behaviour-modelled exceptions.** Three choices are kept and identified for
the owner. Each was modelled on the native solver's observed *outcome*, with
no code or constant taken over:

- shift-only repair of perturbation-created wrong signs
  (`HBS_PIN_PERTURB_REPAIR`, R1);
- the free-column rule (`HBS_PIN_PERTURB_FREE=5`, R2);
- phase-1 re-entry after a limit (`HBS_PIN_PHASE1_LIMIT_KEEP`).

The documentation makes no clean-room claim: the engine was tuned throughout
against native pivot paths. The source statement is in
[pin_node_lp.md](pin_node_lp.md#algorithmic-sources-of-engine-sparse-audit-item-4-2026-10-23).

**Measured cost (audit, A3, on the `632b2bdf4` code base).** The panel was
14 instances x seeds 0-4, `-t 300 -j 1`, B&B shifted geomean against
`632b2bdf4`:

| arm | B&B ratio |
|---|---|
| shipped form, perturbation seed 0 | **1.056x** |
| shipped form, perturbation seed 1 | 1.069x |
| re-seeding the removed recipe alone (seeds 1 / 2) | 1.031x / 1.053x |
| Koberstein's published sign, with density weights | 1.316x (measured negative) |
| Koberstein's published sign, status-aware variant | 1.284x |
| lower-bound-first sign with density weights | 1.128x |

The shipped cost is about 2-3 % beyond the noise floor of re-seeding. It
concentrates in eilB101 (1.50x / 1.69x against 1.19x / 1.41x from
re-seeding). ic97 times out at 3 of 5 seeds in every arm. Other checks:

- **Replay.** 40 standard workloads: iterations 1.007x, wall 1.004x,
  0 disagreements.
- **Fuzz.** 140 runs with about 1.1M checks each: no new failure class.

## 6. Build and test results

All results are on Linux x86-64 (metalgearray, glibc 2.31, Release builds,
`BUILD_BILEVEL=ON`, `BUILD_TESTING=ON`, fresh build directories with
`CMAKE_HOME_DIRECTORY` checked).

| report | revision | configuration | result |
|---|---|---|---|
| A1 | merge `e7708faf7` | `ctest -R hbs`: default / `HBS_PIN_NODE_LP=0` / `HBS_FACE_CANON=0` | 158/158 each |
| A1 | `632b2bdf4` | same three modes | 160/160 each |
| A1 | `e7708faf7` | `ALL_TESTS=ON`, `ctest -E hbs` (ordinary HiGHS) | 168/168 incl. `unit_tests_all` |
| A1 | `632b2bdf4` vs `432914f20` | lp-lp vs `reference_optima.txt` (9 instances, `-t 120`); mip-lp vs baseline (9) | all optima match; mip-lp identical (general20-4 time limit in both) |
| A4 | `6ea01765d` | `LP_IFACE_UPSTREAM=ON` + `ALL_TESTS=ON`; `ctest -R hbs` default / `NODE_LP=0` / `FACE_CANON=0` / all legacy knobs | 183/183 each (incl. 9 `hbs_upstream_lp_*` on the pristine backend) |
| A4 | `6ea01765d` | `ctest -E hbs` incl. `test_upstream_lp` and the upstream conformance cases | 168/168 |
| A2 | `65bd26339` | `ctest -R hbs`: default / `HBS_PIN_NODE_LP=0` / `HBS_FACE_CANON=0` | 164/164 each |
| A2 | `65bd26339` | upstream build, `ctest -R hbs` | 183/183 |
| A2 | item-3 commit before the rebase | `ctest -E hbs` | 168/168 |
| A2 | `65bd26339` vs `6ea01765d` | identity (status, primal, nodes, LP iterations, ticks): 11 instances x default / `NODE_LP=0` / `FACE_CANON=2`; lp-lp and mip-lp 9 instances | identical |
| A3 | `e27aef395` | `ctest -R hbs`: default / `HBS_PIN_NODE_LP=0` / `HBS_FACE_CANON=0` | 172/172 each |
| A3 | `e27aef395` | `ALL_TESTS=ON` unity build, `ctest -E hbs` | 168/168 |
| A3 | `e27aef395` | Apple's forced unity settings (`CMAKE_UNITY_BUILD=ON`, batch 8) + pin units and fixtures | builds; 12/12 |
| A3 | `e27aef395` | x86-64 with `-mfma -ffp-contract=fast` (macOS arithmetic emulation): the three macOS failures | reproduced as last-bit pivot-path differences; the rewritten tests pass on plain and FMA builds |
| A3 | `e27aef395` | lp-lp / mip-lp spot checks (T1-6-2, bmilplib_110_10, bmilplib_410_8, miblp_20_20_50_0110_15_5) | match reference optima / A1's mip-lp values |
| A5 | `docs:` commits | `ctest -R hbs_presets_documented` (doc consistency); relative-link check over `highs/bilevel`, `check/bilevel`, `.agents` and the top-level guides | pass; 0 broken links |

The counts grow with the revision (158 -> 160 -> 164 -> 172 on the standard
build). The additions are the PADM measure tests, the branching-point and
gate tests, and the pin fixture chain. Under heavy load, three
timing-sensitive cases failed once and passed alone:

- `hbs_pin_probe_keeps_idle_fixings_h80x6320d`;
- `hbs_dvs_nopoint_repro`;
- `hbs_padm_work_wall`.

`hbs_upstream_lp_sequence_agreement` likewise failed once under load.

**Item 8 diagnosis (audit, A3).**

- **macOS failures.** All three are platform effects, neither stale
  expectations nor regressions:
  - `hbs_unit_pin_factor`: summation-order noise. The check is now normwise
    backward (<= 2e-14) plus a condition-scaled forward bound.
  - The two probe tests: last-bit pivot paths. They now compare against the
    same binary with the gate off (`check_probe_matched.py`).
- **Unity build.** The anonymous-namespace collision is resolved by
  `pin/SolvePathModel.h`.
- **Bench tools.** They are portable through
  `check/bilevel/pin_bench_platform.h`.
- **Trace fixtures.** Real-trace coverage is reproducible through the
  `hbs_pin_fixture_*` chain, which captures a trace at test time.

**Not verified:**

- **macOS ARM64.** No Mac was reachable. The FMA emulation is the only
  evidence that the macOS failures are resolved.
- **CPLEX backend.** Not installed on the build machine. The CPLEX face-LP
  test case compiles only where the backend exists.
- **`-j >= 2` runs.** None in A1-A4. The parallel probe workers' engines are
  covered by `hbs_unit_pin_threads` only, and the parallel tree's `auto`
  strategy decision is unsynchronised.
- **HiPO builds.**
- **`highs-upstream` at the final tip.** Its 183/183 results are from
  `6ea01765d` and `65bd26339`. A3's later commits touch only `pin/` and the
  tests, which that backend does not use.

## 7. Policy changes that remain default-on

The full table, with commits, knobs, legacy values, evidence and reasons, is
[solver_options.md, "Engine choice vs search policy"](solver_options.md#engine-choice-vs-search-policy-audit-item-7-2026-10-23).
In summary, every item stays on because its record shows a positive or
neutral result *in both the engine and the native arm*:

| class | items |
|---|---|
| (b), acts on native LPs too | branching point `auto`; λ-cleanup noncandidate weight 1.1 (R13); λ-cleanup shared pair values (bitwise, R26); dense root intersection cuts refused (R12); λ-probe deep share 0.1 (R8, R15); λ-probe survivor skip (R26); PADM pricing floor (T1, A1); the two native-simplex gates (R8, A4) |
| (c-semantic), engine route only | `HBS_PROBE_VALUE_GATE=5`, `HBS_PROBE_CAPOUT_MISSRUN=1`: repairs of losses the engine route caused (R18, R24) |
| (c-mechanics) | rebase restore, rebase stop, no-op rule, capped-side chaining, probe copies, wall-rate guard: which state and solver a probe solve uses |

The evidence for these defaults is historical, except the A4 gate panel and
the A1/A3 panels. Most of it was measured before `27bb8cd58`, against native
arms that still carried the probe route's mechanics. The pending campaign
re-measures the policy-only contrast on a pure native arm.

## 8. Unresolved limitations

- **`HBS_PIN_NODE_LP=0` was not pure native from `f75d6363f` to
  `27bb8cd58`.** The pre-sniff copy took an extra native warm solve and the
  probe hints were set. This changed native trees (eilB101_0_100 617 -> 1288
  nodes). Every native arm of the campaigns on `a5029c652`, `b2a2a57c7` and
  `efe0803e9` was affected: `OFF`, `OFF-legacy` and `OFF-FACE`. So were the
  native arms of the reports run on revisions in that range. ON/OFF ratios
  from them use a slightly different native solver. The campaigns on
  `9dfb38f8b` and `b51999777` predate `f75d6363f`.
- **The probe-route rules are keyed on the environment, not on the backend.**
  `pinProbeMode()`, `pinProbeCopiesEnabled()` and the probe pass's
  `rebase_mode` read `HBS_PIN_NODE_LP` / `HBS_PIN_PROBE_ROUTE` only. On
  `--lp-backend highs-upstream` or `cplex` with the default environment,
  there is no engine and no checkpoint is saved, but two pre-feature
  differences remain:
  - the pre-sniff copy still takes its extra native warm solve, the same
    mechanism that changed eilB101's native tree;
  - `HBS_PROBE_CAPOUT_MISSRUN` still acts.

  A pre-feature probe pass on those backends needs `HBS_PIN_NODE_LP=0` as
  well. This is documented, not fixed: it is a code question for the owner
  (section 9).
- **Probe checkpoint policy and the wall-mode route guard still live in
  `HighsLpRelaxation`.** They use only the neutral surface, but the
  separation of probing policy from the engine's checkpoint mechanics (audit
  item 7) is not complete. The hint selection per solve context
  (`setPin*Context`, `HBS_PIN_*` route switches) is also still in the
  relaxation.
- **eilB101 λ-cleanup cost.** The cleanup is 54 % of eilB101's B&B time
  (R23, historical), and the literature perturbation costs it 1.50x /
  1.69x B&B (A3).
- **Large-LP probe.** On square47 the probe is still slower than native: R25
  measured 25.1 s against 18.5 s (historical), from colL sides and the
  pre-sniff. On mushroom the engine's cost per iteration is 2.2x native's,
  and its tick charge is low.
- **ic97 perturbation cost.** Entry perturbation and its removal are 46 % of
  per-solve cost on ic97's small LPs (R23). ic97 times out at 3 of 5 seeds in
  every A3 arm.
- **λ-probe survivor marks** are kept per probed ancestor, not per open node
  (R26 open item).
- **The face LP's work** is not charged to the MIP's deterministic clock,
  like the λ-cleanup LP's. This is unchanged.
- **`pin-cleanup-replay`** does not model #41's full-widening re-check
  (trace kind `f`).
- **Unverified configurations:** macOS, CPLEX, `-j >= 2` and HiPO
  (section 6).
- **Engine selection** is an internal hybrid of `highs`, not a separately
  selectable backend kind (decision in A2). `HBS_PIN_NODE_LP` stays its
  switch.

## 9. Documentation versus code: open questions for the owner

The documentation now describes the code as it is. One point looks like a
code defect rather than a documentation gap: the probe-route rules ignore the
selected backend (section 8). A backend-aware gate would make
`--lp-backend highs-upstream` / `cplex` reproduce the pre-feature probe pass
without extra environment settings. For example, the probe route could be
turned off when the relaxation's solver reports no hinted route. No code was
changed here: this report's scope was documentation only.

## 10. Whole-solver results on `e27aef395`

> **PLACEHOLDER: to be filled from the campaign that is running now.** Do not
> quote numbers from this section until it is filled.

The campaign runs on the pinned binary of `e27aef395`. The A5 commits change
documentation only, so this binary is also the documented tip. It runs four
arms on espresso (155 instances) and lungo (264 instances), 300 s, `-j 1`:

| arm | configuration | role |
|---|---|---|
| A `OFF` | `HBS_PIN_NODE_LP=0` | native LPs, current policy (pure native since `27bb8cd58`) |
| B `ON` | default | the branch as shipped |
| L0 `LEGACY-OFF` | `--preset legacy-search` knobs + `HBS_PIN_NODE_LP=0` | the pre-feature integration (`237ecd43d`) |
| L1 `LEGACY-ON` | `--preset legacy-search` knobs | engine with the pre-feature policy |

Contrasts to report (whole-solver wall time and correctness: solved counts,
objective disagreements, stop-the-line flags):

- engine only: L1 / L0;
- policy only: A / L0;
- engine at today's default policy: B / A;
- whole feature against the integration: B / L0.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B | solved | disagreements |
|---|---|---|---|---|---|---|
| L1 / L0 (engine only) | _pending_ | _pending_ | _pending_ | _pending_ | _pending_ | _pending_ |
| A / L0 (policy only) | _pending_ | _pending_ | _pending_ | _pending_ | _pending_ | _pending_ |
| B / A | _pending_ | _pending_ | _pending_ | _pending_ | _pending_ | _pending_ |
| B / L0 | _pending_ | _pending_ | _pending_ | _pending_ | _pending_ | _pending_ |

**Historical numbers are not comparable.** The figures in `STATE.md` and in
earlier reports were measured on earlier revisions:

- `9dfb38f8b` and `b51999777`: espresso 0.91x, lungo 0.95x;
- `a5029c652`, `b2a2a57c7` and `efe0803e9`: ON/OFF total about 0.83 espresso
  and 0.85 lungo.

The last three were measured against a native (OFF) arm that was not the
pure native solver. None of them includes:

- the reconciliation with `237ecd43d`;
- the PADM measure;
- the refined-ray proof rule;
- the literature perturbation, which costs about 1.06x on A3's panel;
- the branching-strategy and interface refactors (bitwise-preserving).

This section supersedes them for any statement about the audited branch.
