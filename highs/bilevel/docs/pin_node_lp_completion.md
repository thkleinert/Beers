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
- **campaign**: the whole-solver campaign of 2026-10-23 on `e27aef395` /
  `977280876` (section 10).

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

The production MIP and bilevel LP paths have no raw-`Highs` solve left, and
no tagged hatch remains (the opt-in diagnostic `HBS_S2_SHADOW` and its
`mip/HighsLpRelaxationDiagnostics.cpp` were deleted in R96). Details:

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
| `HBS_PIN_*` route switches | per-context routes: `HBS_PIN_SEPA_ROUTE`, `_PROBE_ROUTE`, `_PROBE_COPIES`, `_CLEANUP`, `_FACE_LP` (on); `_MIP_NODES`, `_ROOT_ROUTE`, `_DIVE` removed in R55 | see [solver_options.md](solver_options.md) |
| HiGHS option `mip_complementarity_branching_point` | branching-point strategy `node`, `face`, `auto` or a registered one, composed with any pair-selection policy (`mip_complementarity_branching_policy`); empty reads `HBS_FACE_CANON` (unset = `auto`) | empty = `auto` |
| `--preset legacy-search` | the 12 class (b) and (c-semantic) policy knobs (11 of the audit plus `HBS_LAMBDA_CLEANUP_BACKOFF` since the R31 merge) at their `237ecd43d` values; leaves the engine, cut mode and backend alone | off |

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
  6.40). Step 3, the density weights, was selectable through
  `HBS_PIN_PERTURB_DENSITY` (removed in R96). The sign rule is the engine's
  own: towards the finite lower bound (the former `HBS_PIN_PERTURB_SIGN=2`).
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
arms that still carried the probe route's mechanics. Section 10 re-measures
the policy-only contrast on a pure native arm (A / L0): 0.97x espresso and
0.93x lungo total time, with a 5-6 % loss on pure-integer general bilevel.

## 8. Unresolved limitations

- **`HBS_PIN_NODE_LP=0` was not pure native from `f75d6363f` to
  `27bb8cd58`.** The pre-sniff copy took an extra native warm solve and the
  probe hints were set. This changed native trees (eilB101_0_100 617 -> 1288
  nodes). Every native arm of the campaigns on `a5029c652`, `b2a2a57c7` and
  `efe0803e9` was affected: `OFF`, `OFF-legacy` and `OFF-FACE`. So were the
  native arms of the reports run on revisions in that range. ON/OFF ratios
  from them use a slightly different native solver. The campaigns on
  `9dfb38f8b` and `b51999777` predate `f75d6363f`.
- **The probe-route rules were keyed on the environment, not on the
  backend** (found by the A5 docs pass, fixed after it): on
  `--lp-backend highs-upstream` or `cplex` with the default environment the
  pre-sniff copy still took its extra native warm solve and
  `HBS_PROBE_CAPOUT_MISSRUN` still acted. `pinProbeMode`,
  `pinProbeEnabled` and `pinProbeCopiesEnabled` now take the MIP options and
  return "off" unless `lpBackendFromOptions` selects the HiGHS hybrid, so
  those backends run the pre-feature probe pass without any environment
  setting. Verified on eilB101_0_100: `--lp-backend highs-upstream` with the
  default environment and with `HBS_PIN_NODE_LP=0` now give the same tree
  (see the commit message of the fix).
- **Probe checkpoint policy and the wall-mode route guard still live in
  `HighsLpRelaxation`.** They use only the neutral surface, but the
  separation of probing policy from the engine's checkpoint mechanics (audit
  item 7) is not complete. The hint selection per solve context
  (`setPin*Context`, `HBS_PIN_*` route switches) is also still in the
  relaxation.
- **eilB101 λ-cleanup cost.** The cleanup is 54 % of eilB101's B&B time
  (R23, historical), and the literature perturbation costs it 1.50x /
  1.69x B&B (A3).
- **Large-LP probe.** R33 (`reports/R33-probe-large-lp.md`) found that the
  remaining engine probe losses on large LPs are path and route mechanics,
  not kernel cost per iteration. On square47, sides restart from the pass
  base with dense rho: column-wise PRICE costs 6.7 vs 3.3 ms per capped
  iteration. On co-100 and supportcase6 the base re-solves cap out. On
  supportcase6 and nursesched-medium there are more LP solves than native's
  cap-out pauses allow. Each probe copy also pays the engine bootstrap. The
  gate `HBS_PIN_PROBE_NATIVE_NNZ` / `_ROWS` (default 500000 / 10000 since
  the R33 merge) runs those passes natively. Seed panel 0-4:
  - it reproduces the `HBS_PIN_NODE_LP=0` pass exactly (evals, LP solves,
    iterations, decided sides) on square47, co-100, supportcase6,
    nursesched-medium-hint03 and s250r10 at 25/25 instance-seeds;
  - probe time is 0.85x / 0.82x / 0.92x / 1.10x / 0.69x of the engine's
    on those instances;
  - final gaps are unchanged (all time-limited);
  - the 9 control instances below the gate are untouched (decided sides
    45/45, solved trees identical);
  - there are 0 stop-the-line entries.

  Recommended default: 500000 nonzeros with 10000 rows (not yet the code
  default). Still open: on mushroom the engine costs 2.3x native per
  iteration (205k nonzeros, path effect), and on nursesched-sprint02 with
  a good PADM start the engine probe decides 423 more sides at 11x the LP
  solves (a probe-policy question).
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

The documentation now describes the code as it is. The one code defect the
docs pass found, the probe-route rules ignoring the selected backend, is
fixed (section 8): the gate reads `lpBackendFromOptions` first. No other
open question remains from the docs reconciliation.

## 10. Whole-solver results on `e27aef395` / `977280876`

Campaign of 2026-10-23 on metalgearray, 300 s, `-j 1`, single pinned binary
per family, arms differing only by environment. Espresso (155 instances, 12
affined slots) ran the pin of `e27aef395`; lungo (264 instances, 4 affined
slots) ran the pin of `977280876`. The five commits between the two pins are
four documentation commits and the probe-route backend gate, which only
changes behaviour on a non-HiGHS LP backend, so both pins are the audited
branch for every arm here. Results:
`~/benchmarks/pin-node-lp-espresso-20261019/reports/RESULTS-e27aef395.md` and
`~/benchmarks/pin-node-lp-lungo-20261019/reports/RESULTS-977280876.md`.

| arm | configuration | role |
|---|---|---|
| A `OFF` | `HBS_PIN_NODE_LP=0` | native LPs, current policy (pure native since `27bb8cd58`) |
| B `ON` | default | the branch as shipped |
| L0 `LEGACY-OFF` | `--preset legacy-search` knobs + `HBS_PIN_NODE_LP=0` | the pre-feature integration (`237ecd43d`) |
| L1 `LEGACY-ON` | `--preset legacy-search` knobs | engine with the pre-feature policy |

### 10.1 Correctness

- Stop-the-line (primal beyond another arm's proven dual bound by more than
  1e-6 relative, Infeasible against Optimal, crashes), all six arm pairs:
  **none** on either family.
- Within-gap primal differences (both arms Optimal, objectives differ, all
  below `mip_rel_gap` 1e-4): espresso 1 instance (xuLarge1000-10, 6.5e-5);
  lungo 13 instances, largest 8.5e-5 (OR10x250-0.50_1). These are different
  incumbents inside the accepted gap, not disagreements.
- Engine declines (B arm): espresso 157 of 4.78 M node LPs (144 on
  enigma-0.9); lungo 161 of 8.23 M (97 on general30-30-20-20-20-9). Every
  decline fell back to the native solver.

### 10.2 Contrasts (shifted geometric means, all instances, time limit counted at 300 s)

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| L1 / L0 (engine only, legacy policy) | 0.860 | 0.884 | 0.867 | 0.901 |
| A / L0 (policy only, native engine) | 0.971 | 0.983 | 0.927 | 0.915 |
| B / L1 (policy only, pin engine) | 0.942 | 0.933 | 0.881 | 0.863 |
| B / A (engine only, current policy) | 0.835 | 0.839 | 0.825 | 0.850 |
| B / L0 (whole feature vs integration) | 0.810 | 0.825 | 0.764 | 0.777 |

Solved counts (A / B / L0 / L1): espresso 138 / 139 / 138 / 139 of 155; lungo 240 / 243 / 239 / 236 of 264.

Per family, total time, shifted geometric mean ratio:

| family | n (esp/lun) | esp B/A | esp L1/L0 | esp A/L0 | lun B/A | lun L1/L0 | lun A/L0 |
|---|---|---|---|---|---|---|---|
| overall, solved by all | 138/236 | 0.802 | 0.836 | 0.965 | 0.800 | 0.840 | 0.932 |
| general-bilevel/mixed-integer | 51/82 | 0.906 | 0.904 | 0.958 | 0.882 | 0.893 | 0.960 |
| general-bilevel/pure-integer | 45/60 | 0.917 | 0.986 | 1.060 | 0.920 | 0.978 | 1.048 |
| interdiction/assignment-interdiction | 17/16 | 0.514 | 0.523 | 0.992 | 0.510 | 0.526 | 1.001 |
| interdiction/clique-interdiction | 3/5 | 0.754 | 0.830 | 1.073 | 0.762 | 0.808 | 1.034 |
| interdiction/generalized-interdiction | 3/3 | 0.755 | 0.768 | 0.999 | 0.805 | 0.813 | 0.992 |
| interdiction/knapsack-interdiction | 22/34 | 0.577 | 0.640 | 0.761 | 0.572 | 0.608 | 0.756 |
| interdiction/multidimensional-knapsack-interdiction | 7/39 | 0.802 | 0.834 | 0.890 | 0.775 | 0.916 | 0.763 |
| interdiction/network-interdiction | 7/25 | 1.006 | 1.005 | 0.999 | 1.000 | 1.000 | 0.999 |

Per family, B&B time:

| family | n (esp/lun) | esp B/A | esp L1/L0 | esp A/L0 | lun B/A | lun L1/L0 | lun A/L0 |
|---|---|---|---|---|---|---|---|
| overall, solved by all | 138/236 | 0.757 | 0.832 | 0.975 | 0.808 | 0.865 | 0.912 |
| general-bilevel/mixed-integer | 51/82 | 0.951 | 0.945 | 0.936 | 0.941 | 0.949 | 0.957 |
| general-bilevel/pure-integer | 45/60 | 0.880 | 0.992 | 1.113 | 0.891 | 0.982 | 1.088 |
| interdiction/assignment-interdiction | 17/16 | 0.488 | 0.497 | 0.990 | 0.483 | 0.499 | 1.001 |
| interdiction/clique-interdiction | 3/5 | 0.717 | 0.811 | 1.110 | 0.783 | 0.884 | 1.051 |
| interdiction/generalized-interdiction | 3/3 | 0.737 | 0.751 | 0.997 | 0.803 | 0.810 | 0.988 |
| interdiction/knapsack-interdiction | 22/34 | 0.626 | 0.715 | 0.715 | 0.614 | 0.639 | 0.692 |
| interdiction/multidimensional-knapsack-interdiction | 7/39 | 0.951 | 1.022 | 0.855 | 0.848 | 1.011 | 0.731 |
| interdiction/network-interdiction | 7/25 | 1.006 | 1.005 | 0.999 | 1.000 | 1.000 | 1.000 |

### 10.3 Time-limited instances (limited in all four arms)

Espresso 14 instances, lungo 20. Node throughput (nodes per B&B second) and
nodes reached, ratio geometric mean:

| pair | esp node rate | esp nodes | esp gap ratio | lun node rate | lun nodes | lun gap ratio |
|---|---|---|---|---|---|---|
| B / A | 1.708 | 1.687 | 0.771 (6 better, 2 worse, 8 equal) | 1.760 | 1.762 | 0.893 (8 / 4 / 9) |
| L1 / A | 1.573 | 1.564 | 0.842 (4 / 3 / 9) | 1.649 | 1.650 | 1.110 (8 / 4 / 9) |
| L0 / A | 1.010 | 1.003 | 1.053 (2 / 2 / 12) | 0.970 | 0.969 | 1.197 (6 / 6 / 9) |

Median gap at the limit: espresso A 2.40 %, B 1.54 %, L0 1.86 %, L1 1.73 %;
lungo A 0.88 %, B 0.84 %, L0 0.97 %, L1 0.86 %.

### 10.4 Reading

- **Engine only** (L1 / L0, same pre-feature policy, same trees up to LP
  ties): 0.86x total on both families, 0.88x / 0.90x B&B. Assignment
  interdiction halves, knapsack interdiction 0.61-0.64x, clique and
  generalized interdiction about 0.8x, mixed-integer general bilevel 0.9x.
  Pure-integer general bilevel and network interdiction are unchanged because
  the engine rarely or never runs there (no complementarity pairs, or LPs
  outside its acceptance window).
- **Policy only on the native engine** (A / L0): 0.97x espresso, 0.93x lungo.
  The policy is a net win from knapsack interdiction (0.76x) and
  multidimensional knapsack interdiction (lungo 0.76x) and costs 5-6 % on
  pure-integer general bilevel (1.05-1.06x total, 1.09-1.11x B&B). R30
  (`~/benchmarks/pin-node-lp-20261018/reports/R30-policy-cost-pure-integer.md`,
  one-knob reverts on both engines, seeds 0-4) attributes that loss to one
  instance: on the native engine the PADM tick floor
  (`HBS_PADM_TICKS_PER_NZ`) makes the root PADM abort on
  nursesched-sprint02_0_100 at seed 0 (85 s and 1375 nodes against 5.4 s and
  1 node), and the effect reverses at seed 4. Without that instance the
  policy is neutral on the native engine (1.002 total) and a win on the pin
  engine; the λ-cleanup non-candidate weight is a seed-validated win on
  pure-integer (air04 1.8-2.4x worse without it). The probe-gate knobs do
  nothing on the native engine. The clique interdiction difference is
  per-seed noise on the one instance with a tree. All 11 defaults stay.
- **Policy only on the pin engine** (B / L1): 0.94x espresso, 0.88x lungo. The
  policy helps more on the new engine than on the native one; the extra
  λ-cleanup and probe work it schedules is cheaper there.
- **Engine at today's default policy** (B / A): 0.835x espresso, 0.825x lungo
  total; 0.839x / 0.850x B&B. Node throughput on the time-limited instances
  is 1.71x / 1.76x and the median gap at the limit drops on both families.
  B solves one more espresso instance and three more lungo instances than A.
- **Whole feature against the integration** (B / L0): 0.81x espresso, 0.76x
  lungo total.

**Historical numbers are not comparable.** The figures in `STATE.md` and in
earlier reports were measured on earlier revisions:

- `9dfb38f8b` and `b51999777`: espresso 0.91x, lungo 0.95x;
- `a5029c652`, `b2a2a57c7` and `efe0803e9`: ON/OFF total about 0.83 espresso
  and 0.85 lungo.

The last three were measured against a native (OFF) arm that was not the
pure native solver (the probe-route bug fixed in `27bb8cd58`). None of them
includes the reconciliation with `237ecd43d`, the PADM measure, the
refined-ray proof rule, the literature perturbation (about 1.06x on A3's
panel) or the branching-strategy and interface refactors. This section
supersedes them for any statement about the audited branch.

## 11. Candidates measured after the audit (campaign of 2026-10-24)

Six arms of the `64a9de5ec` binary (the audited branch plus the opt-in
knobs of R27 and R28), espresso 155 and lungo 264 at 300 s, `-j 1`, arms
differing only by environment; results in
`~/benchmarks/pin-node-lp-{espresso,lungo}-20261019/reports/RESULTS-64a9de5ec.md`.
No stop-the-line flags on any pair. The engine contrast reproduces section
10 (OFF / ON total 1.202 espresso, 1.209 lungo, i.e. ON / OFF 0.832 / 0.827).

| arm (vs ON) | knobs | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|---|
| ON-DIVE | `HBS_PIN_DIVE=2 HBS_PIN_WORK_CAP=1` | 1.008 | 1.011 | 0.994 | 0.998 |
| ON-EXACT | `HBS_PIN_CLEANUP_EXACT_ROWS=500` | 1.006 | 1.005 | 0.995 | 0.998 |
| ON-EXACT-POOL | `... + HBS_LAMBDA_CLEANUP_BASIS_POOL=32` | 1.008 | 1.002 | 0.992 | 0.994 |
| ON-MIPNODES | `HBS_PIN_MIP_NODES=1` | 0.999 | 0.995 | 0.997 | 1.000 |

Solved counts are identical to ON in every arm. None of the four moves
either family beyond 1 %, so all four stay off (code removed in R55, end
of section 12). Family detail: the CLNS
route costs clique interdiction 1.17 / 1.08 (sub-second instances paying
the copy load) and is neutral on mixed-integer general bilevel; the two
cleanup knobs are neutral everywhere; the MIP-node route on network
interdiction is 0.92 on espresso's 7 instances and 1.05 on lungo's 25, with
per-instance trees reseeding in both directions, so the R23 / R27 estimate
of 0.97 was within that noise. The follow-up rounds R30 (policy cost,
no change), R31 (cleanup lane on time-limited trees) and R33 (probe route
on large LPs) are reported in `~/benchmarks/pin-node-lp-20261018/reports/`.


## 12. Defaults changed after the audit (R31, R33 seed panels of 2026-10-24)

Seven knobs that were opt-in (or did not exist) on the audited tip are
default-on since the merges `13c8f5207` (R31), `02ab813ba` (R33),
`0b0f8109e` (R34), `8a561f740` (R39), the R34 panel 2 flip of the
row-pool trigger (`e04411b34`), `9bad86440` (R41) and the R51 merge
(perturbation row gate); the audit's engine and policy contrasts of
section 10 were measured without them. All seven decisions rest on
five-seed panels at 300 s (`-j 1`, timing grade), reported in
`~/benchmarks/pin-node-lp-20261018/reports/R31-cleanup-lane-tl.md` (section
5), `R33-probe-large-lp.md` (section 6), `R34-cleanup-residuals.md`
(panel sections), `R39-face-lane.md`, `R41-dual-block-propagation.md`
and `R51-perturbation-gates.md`; no stop-the-line entry in any
(350 + 275 + 79 + 150 + 30 + 190 runs). R38's propagation speedups (`4183e98d8`) carry no
knob decision: their deductions are bitwise the old ones.

| knob, new default | class | where it acts | seed-panel evidence |
|---|---|---|---|
| `HBS_LAMBDA_CLEANUP_BACKOFF=1` (`ccc65885a`) | b (also native cleanup LPs; `--preset legacy-search` sets `0`) | a cleanup worker whose warm solve hit its iteration or time limit skips the cold retry and its next `2^k - 1` calls | co-100 / nursesched-medium / s250r10 / supportcase6: nodes reached 16.7x / 29.6x / 8.1x / 3.8x on every seed, cleanup seconds 210 -> 137 / 277 -> 76 / 158 -> 127 / 118 -> 42, co-100 gap better 5/5 seeds, the other three gaps equal; W2 (eilB101, air04/05, l152lav, mod010) and the controls bitwise identical at seed 0; air04_0_100 nodes 0.975x with the gap alternating between the default's own two seed values |
| `HBS_PIN_PROBE_NATIVE_NNZ=500000` with `_ROWS=10000` (`80ce27442`) | c-mechanics (engine route only) | a root probe pass on an LP of at least that size runs natively with the pre-feature mechanics | gate = the `HBS_PIN_NODE_LP=0` pass (evals, LP solves, iterations, decided sides) at 25/25 instance-seeds on square47, co-100, s250r10, supportcase6, nursesched-medium-hint03; probe time vs the engine 0.85 / 0.82 / 0.69 / 0.92 / 1.10 (the last at most 2.5 s); final gaps unchanged; the 9 controls below the gate never trigger it (decided sides 45/45, solved trees identical) |
| `HBS_LAMBDA_CLEANUP_PV_INCR=1` (after the R34 merge) | a (bitwise; no preset entry) | the cleanup lane's pair-value pass re-evaluates only the pairs whose clamped inputs changed since the worker's last call | sp98ic / sp97ar (10.9k / 14k pairs, dense row pairs): nodes reached 1.074x / 1.084x, more on 5/5 seeds each, cleanup 49.4 -> 35.2 / 48.9 -> 34.8 s; `_PV_CHECK=1` (full recompute, abort on any bit difference) silent; 0 stop-the-line in 275 runs; the other R34 knobs (`_GIVEUP`, `HBS_PIN_CLEANUP_EXTEND_MIN`, `HBS_PIN_ROW_POOL_TRIGGER`) stay opt-in (`measured_negatives.md`, R34 report) |
| `HBS_PIN_FACE_START=1` (after the R39 merge) | c-mechanics (face lane start basis; no preset entry) | a face solve after a backtrack or queue pop starts from the node LP's optimal basis with primal simplex instead of the previous face optimum with dual simplex (dives unchanged; sticky off after one 1000-iteration failure) | 79 face-fired seed runs on 17 OR cells: B&B 0.985 / 0.990, nodes 1.000, all primal bounds equal, 70/79 trees identical, 20 wins / 4 losses beyond 2 %, OR30x100-0.50_10 0.93; controls never fire the face rule (identical); neos-933966 neutral |
| `HBS_PIN_ROW_POOL_TRIGGER=16` (after the R34 panel 2; constant in `Tolerances.h`) | c-mechanics (engine refactor trigger, every pinlp lane; no preset entry) | the row-index pool forces a refactor at 16x (F + m) instead of 4x | R34 panel (8 inst): neos-686190 total 0.905 on 5/5 seeds, l152lav gap better 5/5; espresso campaign `a37cab53d` RP16/ON 0.987 total, time-limited gap 5 better / 1 worse; panel 2 (`r34/panel2`, 15 inst x 5 seeds, 150 runs, 0 stop-the-line, 7 primal differences all inside the 1e-4 gap): total 0.983, ic97 0.80 (4/0), enigma-0.5 0.87 (3/1), 2AP05-25 0.90 (4/0), 2AP05-18 0.93 (4/1); eilB101 1.12 (2/3, trees 550-1760 nodes), lseu 1.07 (1/3), general30 1.05 (0/2) are seed-mixed, no instance loses on 4 or more seeds |
| `HBS_PROP_ROW_INF_SKIP=1` (new in R41, `8fd60c080`) | a (bitwise; no preset entry) | `HighsDomain` row propagation: on a row side with exactly one infinite contribution the single candidate bound is pre-tested in double (1e-12 relative margin) before the double-double evaluation; skips only candidates the acceptance check rejects | R41 anatomy: on OR the λ-probe scans the stationarity equalities (OR30x100-0.50_10: 80.7M scans, the one-infinity side evaluated 72M times for 68k deductions); shadow 0 mismatches on 6 instances (skips 89-100 % of tested candidates); 30 seed pairs identical in status, bound, nodes, LP iterations and probe fingerprint; B&B 0.989, probe time OR 0.91-0.96; seven other bitwise rewrites of the scan and update loops neutral or slower (`measured_negatives.md`) |
| `HBS_PIN_PERTURB_MAX_ROWS=5000` (R51; constant `perturbMaxRows` in `DualSimplex.h`, was 10000) | c-mechanics (engine entry perturbation gate; no preset entry) | no entry perturbation on node LPs with 5000 or more rows (the large KKT LPs: sp97ar, sp98ic, h80x6320d, neos-686190, cmflsp50, neos-1337307 among the campaign sets; LPs below the gate and above the old one are bitwise unchanged) | node solves 33-45 % faster on sp97ar / sp98ic / h80x6320d; three five-seed panels with the arms run concurrently (15 campaign-moved instances: B&B 0.969, time-limited nodes 1.112, sp97ar 1.30, sp98ic 1.24; 6 large-LP + 3 controls: 0.945, 7 / 1; 14 other changeable instances: 0.952, 11 / 1, neos-686190 0.626 on 5 / 5 seeds, ns1688347 0.458); losses cmflsp50 (cleanup lane 1.8x iterations, nodes 0.673, gap 0.314 -> 0.308 %) and neos-1337307 (gap 0.863 -> 0.886 % on one usable seed); 0 disagreements. The two campaigns' "mixed" `PERT5K` verdict was arm-order drift (identical runs moved 2 %, correlation -0.51 between families); R45's shadow duals / response reuse were removed (nothing on top of the gate: B&B 1.006) |

Knob-free since the R40 merge (branch `feat/pin-node-lp-r40`, ten
commits `5123aa629`..`b741d2037`, report
`R40-small-lp-node-overhead.md`): per-node overhead outside the engine
kernel on small-LP trees (node-queue prune check O(1) exit and end-hinted
bound-set inserts, checkpoint-cache byte bound kept incrementally,
one-pass basis-status export, cheap-first integral-column scan, two-pass
activation diff, split checkpoint bound diff, one-pass branch-free
cleanup-lane update). Trees bitwise identical on 70 seed pairs (status,
nodes, LP iterations, bound, probe fingerprint, cleanup iterations; the
three ic97 exceptions are the tip's time limit, identical under a node
cap), plain MIP and `-r mip-lp` identical; B&B 0.962, 48 wins / 0 losses
beyond 2 % (cap6000-0.9 0.874, enigma-0.9 0.931, lseu-0.9 0.938,
enigma-0.5 0.950, ic97 0.953, plusBCP 0.956, 2AP05-25 0.960, controls
0.963-0.998).

Knob-free since the R42 and R44 merges (reports
`R42-cleanup-lane-small-lp.md`, `R44-engine-solve-fixed-costs.md`):
the cleanup lane's pair-value, extraction and row-side passes visit only
changed inputs and skip the infeasibility measures nobody reads
(sp98ic / sp97ar lane time 0.78 / 0.76, B&B 0.975 / 0.973, small trees
unchanged; 79 / 80 seed pairs identical), and the engine's Optimal-exit
scans are one fused pass, the dual repair after cost edits visits only
the edit candidates when the previous exit was clean, and the final
dual-feasibility check is implied by a clean shift removal (sp98ic lane
solve 0.74, panel B&B 0.997, 79 / 80 identical). Opt-in and off on the
same evidence: `HBS_LAMBDA_CLEANUP_SKIP_SINGLE` (enigma-0.5 1.10 with 10 %
more nodes) and `HBS_PIN_DRIFT_RESET` (enigma-0.5 1.10 on 4 / 5 seeds,
lseu 1.03-1.06). R43 (`R43-probe-propagation-levers.md`) added the
probe-propagation levers `HBS_PROP_ROW_FIXPOINT` (a row side at its
fixpoint is not rescanned; trajectory-identical, shadow 0 mismatches on
14 instances) and `HBS_PROP_ROW_STALE_CAP` (class b, preset entry), both
sound and both opt-in: panel B&B 0.996 against the same binary with the
knobs off, inside the +-3 % batch drift of the long OR runs; the next
campaign carries them as an arm: on espresso (`a6138a399` pin,
`RESULTS-a6138a399.md`) the `FIXSTALE` arm (`FIXPOINT=2`,
`STALE_CAP=1`) is 1.047 total / 1.028 B&B against ON with 11 % fewer
nodes at the time limit (OR 1.028, xuLarge 1.116, neos 1.079), so both
stay opt-in and are recorded in `measured_negatives.md`.
R46 (`R46-probe-apply-undo-node-queue.md`, knob-free, merged after the
campaign pin): the node queue keeps the bound keys of open nodes in
per-value buckets (up to 16 distinct values per column side; the ordered
set keeps the rest, every order-dependent reader sorts a copy), an empty
name hash is no longer cleared on every model edit, and the degenerate-
dual search no longer copies the shared engine before finding a
candidate. 75 / 75 seed pairs identical (plain MIP and `-r mip-lp`
identical too); B&B 0.983, 18 wins / 0 losses (cap6000-0.9 0.903,
enigma-0.9 0.947, lseu-0.9 0.962, ic97 0.983). The probe's apply / undo
of deductions (10 % + 5 % of B&B on OR10x500) is measured dead: the
double-double arithmetic is a sixth of the update time and an unsound
plain-double build bounds the saving at 1.2-1.8 %.
R45 (`R45-large-kkt-solve-costs.md`): on the large KKT node LPs
(sp97ar / sp98ic, 9.4k / 6.6k rows, about one iteration per solve) 80 %
of a node solve is outside the pivots (entry perturbation 245-337 µs,
its removal 206-279 µs, verification 278-381 µs). Knob-free: the entry
perturbation visits only the columns it can perturb and the polish
check only the basics changed since the last clean one (85 / 85 seed
pairs identical; sp97ar 0.980, sp98ic 0.989 B&B on identical trees).
Opt-in until R51 removed it (pin_node_lp.md, R51), campaign arm `SR`: `HBS_PIN_PERTURB_SHADOW=1` (shadow duals
replace the removal's BTRAN and PRICE) with `HBS_PIN_PERTURB_REUSE=32`
(the perturbation's dual response is carried through the pivots and
reused at the next solve; 86 % of sp98ic solves reuse it): panel of 13
instances x 5 seeds, solved runs B&B 0.951 (18 / 5), time-limited runs
nodes 1.068 (21 better / 0 worse; sp97ar 1.092, sp98ic 1.086, nw04 gap
2.37 -> 1.10 %), 0 disagreements.
R47 (`R47-adapter-per-node-costs.md`, knob-free): basis statuses read
the fixed variables' dual signs from the dual export `resolveLp` just
made, `resolveLp` sums the objective over the nonzero-cost columns
(exact by the two-sum argument in the code; full sum on any non-finite
value) and builds its fractional-column table only when a fractional
column appears, export buffers of destroyed engines are recycled, and
the activation's change flags compare two variables per SSE2 step.
45 / 45 seed pairs identical, plain MIP and `-r mip-lp` identical;
B&B 0.988, 14 wins / 0 losses (cap6000-0.9 0.974, lseu 0.984). The
copy-before-mutate snapshot (spec C1) is measured not worth avoiding:
only 39-86 % of the copies are ever restored, but skipping the rest
needs basis lifetimes the backend cannot see and is bounded at
0.4-1.0 % of B&B.
R49 (`R49-export-cache-enigma.md`, knob-free part): the node resolve
reads only the primal vectors and owes the dual export to its first
reader (filled at the latest before the engine is detached, which keeps
it bitwise), and the checkpoint-cache record skips its entry scan for an
unshared engine (287,665 of 287,666 records on cap6000-0.9). 45 / 45
seed pairs identical; B&B 0.994 (ic97 0.988, cap6000-0.9 0.990). The
enigma-0.9 decline rise (150 to about 1090 since the row-pool trigger
16) is `pivot_rejected` in the node lane, costs 0.2 % of the run, and
every rejected row offered to a Farkas check was proven: opt-in
`HBS_PIN_REJECT_FARKAS=1` cuts the declines 30x at B&B 1.000 (35 seed
pairs, bounds identical); a robustness arm, not a speed lever. The
unused checkpoint snapshots have no bitwise skip (the open sibling still
holds the parent's basis when the copy is made).
R48 (`R48-large-kkt-verification-exit-scan.md`, knob-free): the engine's
full-length reduced-cost scans (exit scan, shift removal, perturbation
and dual repair, `dualFeasible`, the boxed / unboxed scans and the
infeasibility measures) first pick out the nonbasic variables whose
reduced cost has the wrong sign and run the full test only on those
(sp98ic exit scan 112 -> 20 µs, nw04 368 -> 62 µs), and the
verification's delta loop works through local array pointers. 80 / 80
seed pairs identical with the `SR` knobs off and 80 / 80 with them on;
B&B on identical trees sp97ar 0.928, sp98ic 0.941, ic97 0.917, small
trees 0.976-0.985. The reuse limit stays 32 (8: air04 1.200; 128:
identical runs). R45's "30 % more cleanup-lane iterations under
`SHADOW`" is a perturbation-seed draw, not systematic (sp97ar -8 %,
sp98ic +13 % over seeds, the others identical): the shadow's exact
reduced costs break the degenerate cleanup LPs' ties differently.

**Campaign `b7cc39aef` (2026-10-25; R40-R46 merged).** Four arms (ON,
OFF, `PERT5K`, `SR` = `HBS_PIN_PERTURB_SHADOW=1 HBS_PIN_PERTURB_REUSE=32`)
on both families against the `a6138a399` archive (reports
`RESULTS-b7cc39aef.md`; the first espresso run of this pin was
load-contaminated and set aside under
`archive/results-300-b7cc39aef-loaded`, the rerun below ran on an
otherwise idle box). No stop-the-line entry in any pair; solved espresso
139 / 138, lungo 244 / 240.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.250 | 1.226 | 1.219 | 1.185 |
| old ON / new ON | 1.017 | 1.010 | 0.995 | 1.000 |
| `PERT5K` / ON | 1.018 | 1.008 | 0.976 | 0.983 |
| `SR` / ON | 1.021 | 1.013 | 0.969 | 0.977 |

Time-limited nodes (new / arm): `PERT5K` 0.943 espresso, 1.059 lungo;
`SR` 0.941 espresso (l152lav gap 0.08 -> 0.21 %, nursesched 3602 ->
3141 nodes), 1.086 lungo (sp97ar 70k -> 81k, sp98ic 88k -> 95k, nw04
gap 1.04 -> 0.95 %). Both candidates win 2-3 % on lungo's large KKT
trees and lose 2 % on espresso (`SR` also on root-only runs through the
probe route: sorrell3 4.6 -> 5.9 s, sing326 9.0 -> 9.8 s), so neither is
a default; R51 looks for a size / route gate that keeps the lungo gain.
R51 then showed that verdict was arm-order drift (identical runs moved
2 %, in opposite directions on the two families) and flipped the row
gate on concurrent-arm panels (section 12 table).

**Campaign `fc78ff64e` (2026-10-25; pruned tip: R40-R54 merged,
`HBS_PIN_PERTURB_MAX_ROWS=5000` default, SR / tie-break / dense inverse
and eight dead knob groups removed).** Two arms (ON, OFF) on both
families against the `b7cc39aef` archive (its clean espresso rerun;
reports `RESULTS-fc78ff64e.md`): no stop-the-line entry; solved
espresso 139 / 138, lungo 244 / 241.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.237 | 1.228 | 1.242 | 1.210 |
| old ON / new ON | 1.014 | 1.017 | 1.036 | 1.033 |

Time-limited nodes old / new 0.952 espresso (gaps 3 better / 0 worse)
and 0.868 lungo (7 better / 1 worse, median gap 0.85 -> 0.79 %). The
row gate acts where R51 said: neos-686190 Optimal in 108 s instead of
184 s, ns1688347 4.8 -> 3.0 s, sp97ar 70k -> 119k and sp98ic 88k ->
141k nodes at the limit, h80x6320d 46k -> 65k (gap 0.84 -> 0.73 %),
nw04 gap 1.04 -> 0.85 %; the predicted loss cmflsp50 (2472 -> 1547
nodes, gap equal) is the one worse gap pair. Everything outside the
5000-9999-row band is bitwise the b7cc39aef binary, so the rest of the
old / new contrast is the environment (about +-2 %).

**Campaign `04694e586` (2026-10-25; R55-R58 merged: two pruning passes,
R57's eta index, R58's six face-lane defaults).** Two arms (ON, OFF) on
both families against the `fc78ff64e` archive (reports
`RESULTS-04694e586.md`): no stop-the-line entry; solved espresso
139 / 138, lungo 244 / 241.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.253 | 1.238 | 1.259 | 1.216 |
| old ON / new ON | 1.003 | 1.005 | 1.001 | 0.999 |

Neutral at scale, as the face-lane flips only act on the OR face cells
(OR30x500-0.50_5 B&B 4.03 -> 3.33 s, espresso OR family 1.024) and on
neos-933966 (83 -> 101 nodes at the limit, gap equal); time-limited
gaps espresso 4 better / 1 worse, lungo 4 / 3. Engine OFF / ON stands
at 1.25 on both families against 1.20 at the audit tip.

**Campaign `54298fd40` (2026-10-30; R61 engine mode rule, R62 flat
node-queue keys merged; R59 / R60 bitwise or measurement-only).** Two
arms (ON, OFF) on both families against the `04694e586` archive
(reports `RESULTS-54298fd40.md`): no stop-the-line entry; solved
espresso 139 / 138, lungo 245 / 241. The first espresso pass and the
first lungo ON arm were load-contaminated (an R63 anatomy batch sat on
8 of the 12 campaign CPUs for the ON arm's first 3.5 minutes, then its
panels ran during lungo's ON arm: same-tree instances 1.5-2x and
5-9 % slower); both were rerun on a box with at most 7 other busy CPUs
and the loaded sets are archived as `results-300-54298fd40-loaded`.

**Campaign `b8f29fa7c` (2026-10-31; R63 row-wise fixed export, R64 warm
cleanup-lane cap floor 5000; `RESULTS-b8f29fa7c.md` in both campaign
dirs; archive for comparison `results-300-54298fd40`).** Clean runs on
both families (espresso loads 10-17 with R66's six solvers on other
cores; lungo same-tree 152 instances 1.001, espresso 73 at 0.986):
0 stop-the-line, solved 139 / 138 (espresso ON / OFF) and 245 / 241
(lungo), as before.

| family | OFF/ON total | OFF/ON B&B | ON-OLD/ON total | ON-OLD/ON B&B | OFF-OLD/OFF |
|---|---|---|---|---|---|
| espresso (155) | 1.244 | 1.232 | 1.006 | 1.004 | 1.001 |
| lungo (264) | 1.244 | 1.215 | 0.994 | 0.997 | 1.002 |

Neutral at scale on the geomeans (inside the +-2 % drift), with R64's
targets moving as its panel predicted at timeout: air05-0.5 nodes
2542 -> 3382 and gap 7.49 -> 6.94 %, cmflsp50 1588 -> 2484 (gap flat),
air04 497 -> 1006, air03-0.1 gap 6.17 -> 4.83 %, nursesched-medium
3575 -> 3857 (lungo) and 3047 -> 3669 (espresso), co-100 206 -> 287
(gap flat), mod010 gap 0.14 -> 0.12 / 0.13, l152lav-0.5 0.05 -> 0.02,
enigma 20.05 -> 18.62; R63's sp98ic nodes +14 %, sp97ar -12 % (gap
flat; capped big-LP node counts resolve 2-4 % only with more seeds).
Watch items: nexp-150-20-8-5 nodes 36782 -> 28248 (lungo) and
33433 -> 27423 (espresso) at gap 0.01 % in both families; eilB101
B&B 1.333 on a moved tree (1041 -> 1465 nodes; R64's panel had it at
0.976, 1 / 1); s250r10 91 -> 54 nodes on espresso at the same gap.
ACCEPTED; R66 (bitwise) is in the tip since `877c09eb4` and rides
along with the next tree-changing merge.

**Campaign `f4b8597a8` (2026-11-12; binary `3ed49d198`: R99 retired
factor epochs sleep at the memory check, R100 dead perturbation knobs
deleted, both bitwise; `f4b8597a8` adds R98's docs only;
`RESULTS-f4b8597a8.md` in both campaign dirs; archive for comparison
`results-300-1f54cae28`).** ACCEPTED, bitwise confirmed at scale. 0
stop-the-line, no status change (solved 139 / 243 as before), within-gap
primal differences only between ON and OFF arms. Every solved cell has
the old node count (ic97_potential_0_100 423741 both), nodes at the
limit old / new 1.000 in both families (median 1.000), node rate 1.003
espresso / 1.000 lungo.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.234 | 1.224 | 1.286 | 1.260 |
| old ON / new ON | 0.993 | 0.996 | 0.998 | 0.998 |
| old ON / new ON, solved by all | 0.991 | 0.993 | 0.998 | 0.998 |

Families 0.994-1.006 except xuLarge espresso 0.973 (23 sub-second
cells, 0.995 on lungo's 30): timing noise on identical trees, the
sleep / wake cost measured on the panel is 0.13-0.47 % of B&B. Gaps at
the limit: equal on every cell but l152lav-0.5 (lungo 0.06 -> 0.09 %, the
300 s incumbent lottery of that cell; espresso 0.09 -> 0.10) and nw04
0.50 -> 0.51 % espresso (rounding); h80x6320d 0.58 -> 0.59, pg5_34 3.10
-> 3.11, mod010, cap6000, enigma-0.9, sp97ar / sp98ic equal. What
changed is the memory held, read from the new `PIN_NODE_SPARSE_CACHE`
fields of the lungo ON logs (retained peak counted awake / resident
peak, MB): sento1.dat-50 555 / 233, pb6.dat-50 529 / 226,
OR30x100-0.50_9 545 / 398, h80x6320d 804 / 794, pg5_34 644 / 637,
air05-0.1 109 / 75; sento1 slept 11239 epochs and woke 6449 in 300 s
(`mem_s` 0.33 s).

The ic97_potential pair is closed by R98 (section 12, R98 paragraph in
`pin_node_lp.md`): the campaign-1f54cae28 seed check on seeds 1-5 had
run a stale pre-R96 library as its old arm (a worktree checked out to
`5efb511aa` without a rebuild); clean builds on seeds 0-9 give `_0_100`
new / old 1.104 (5 worse, 2 better), `_50_50` seeds 0 and 4 Optimal ->
limit, against a same-binary perturbation control that moves single
seeds by 0.58-1.10. The node LPs are 81-90 % dual degenerate, every
start lands on another optimal vertex at the same objective, and the
trees split on 16th-digit branching-score ties; the parent start is the
cheapest start there (13.6 iterations per solve against 38-43 for
keeping the current one). The only gate that singles ic97 out (keep the
current start when at least 78 % of the nonbasic variables have zero
reduced cost) loses enigma-0.9 one unit of dual bound and is not
seed-robust on `_50_50`, so nothing shipped (`measured_negatives.md`,
R98 entry). Accepted as a lottery tree.

**R99 epoch sleep (2026-11-12; bitwise, not yet in a campaign).** A
recycled factor epoch kept the capacity of the largest eta and row pool
it ever held (sento1.dat-50: 334 MB of its 491 MB of pinned epochs at the
retained peak, pb6.dat-50 305 of 474, OR30x100-0.50_9 194 of 307). A
retired epoch still pinned by checkpoints now sleeps at the memory check
(live entries only) and wakes into buffers of exactly its old capacities,
and the bounds keep reading the awake bytes, so every decision is the
tip's: the kept-state byte bound binds on 9 of the 10 panel instances and
the cache byte bound on air05 and mod010. Panel (seeds 0-1, time-limited
cells node-limited): all runs identical to `f62aad5a1`; max RSS sento1
587 -> 342 MB, pb6 531 -> 293, OR30x100-0.50_9 730 -> 582, OR5x100-0.25_7
1009 -> 943, air05 228 -> 213, large LPs within 1-3 %; B&B 1.002 on the
11 solved cells (sleep / wake 0.13-0.47 % of B&B, booked in `mem_s`).
The tree-changing form (bounds on the resident bytes: more kept states
in the same 512 MB) was measured on three cells as a note and moved
trees at B&B 1.009-1.022 with no parent start to win back
(`measured_negatives.md`; `R99-epoch-shrink.md`). Rides with the next
campaign.

**Campaign `1f54cae28` (2026-11-11; R97 lean kept starts: over the
512 MB kept-state budget a parent state releases its factor epoch and
export buffers before any is evicted and refactors from its own basis
when claimed, count bound = budget / released size; tree-changing where
the budget binds; `RESULTS-1f54cae28.md` in both campaign dirs; archive
for comparison `results-300-5efb511aa`).** ACCEPTED. 0 stop-the-line;
one status change (ic97_potential_50_50 lungo, Optimal 230 s ->
time limit at 0.35 %, below); within-gap primal differences only
between ON and OFF arms (the OR5x100-0.25_7 ON-vs-old-ON difference of
the last two campaigns is gone).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.240 | 1.227 | 1.286 | 1.260 |
| old ON / new ON | 1.004 | 1.001 | 1.003 | 1.002 |
| old ON / new ON, solved by all | 1.005 | 1.001 | 1.003 | 1.003 |

What the campaign of `5efb511aa` had lost where the honest budget bound
is back, as the R97 panel said: OR family 1.024 (OR30x100-0.50_7 1.20,
OR5x100-0.25_7 1.19, OR30x100-0.50_9 1.18, OR30x100-0.50_5 1.09,
OR5x100-0.25_5 1.09, sento1.dat-50 1.075, pb6.dat-50 1.066; every
parent trigger served, `kept_released` in the ON logs), xuLarge 1.026
espresso / 1.001 lungo, the other families 0.98-1.01. Gaps at the limit:
espresso (14 finite) new better 3 / worse 1 / equal 12, lungo (19) 4 /
4 / 12; h80x6320d 0.64 -> 0.58 % (861 kept states instead of 317),
nw04 0.53 -> 0.47 % (0.55 -> 0.50 espresso), air05-0.5 7.03 -> 6.97 %,
pg5_34 2.99 -> 3.10 % (the panel's tree move, 3 of 3 seeds there),
l152lav-0.5 0.03 -> 0.06 % (0.06 -> 0.09 espresso), mod010, cap6000,
enigma-0.9, sp97ar / sp98ic equal; node rate at the limit old / new
0.969 espresso / 1.012 lungo.

Watch: the ic97_potential pair. Seed 0 (both families) `_0_100`
320215 -> 423741 nodes (B&B 0.685) and `_50_50` 1122380 nodes solved ->
1541635 at the limit; served parent starts 6858 of 10183 -> 11965 of
12102 on `_0_100`, so this is the parent-vertex start steering the tree,
not overhead. Seeds 1-5 against a `5efb511aa` build
(`~/benchmarks/pin-node-lp-20261018/seed97b/`): `_0_100` 1.066 /
0.813 / 0.829 / 0.944 and one time-limited pair 1.15 -> 1.37 % gap;
`_50_50` 0.724 / 1.13 / 1.00 (identical tree) and two time-limited
pairs, 0.878 % equal and 0.502 -> 0.677 %. Worse on 6 of 10 pairs,
better on 2, equal on 2: a weak seed-robust lean (about 0.91 on the
solved pairs) inside a family whose seed swings reach 2.7x, taken
against the OR cells and h80x. The open question is R88's, not R97's:
on ic97 the parent's vertex is a worse start than the cache's nearest
checkpoint, and R97 only serves more of them.

**Campaign `5efb511aa` (2026-11-11; R96, the #49 review fix list:
honest kept-state bytes at a 512 MB budget with dead-keep release,
dead opt-in paths and 41 knobs deleted, build-system sources, three
tests; everything but the byte accounting bitwise; `RESULTS-5efb511aa.md`
in both campaign dirs; archive for comparison `results-300-b4f11afab`).**
ACCEPTED, neutral at scale. 0 stop-the-line; no instance changed status
(139 / 138 / 139 / 138 espresso, 244 / 241 / 244 / 241 lungo);
within-gap primal differences only between ON and OFF arms plus the
same OR5x100-0.25_7 cell as before (4.8e-5 relative).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.237 | 1.228 | 1.285 | 1.258 |
| old ON / new ON | 0.999 | 1.000 | 0.998 | 0.998 |
| old ON / new ON, solved by all | 0.998 | 0.999 | 1.001 | 1.001 |

Families 0.986-1.02 everywhere that matters (OR 0.994 / 0.996, interKP
0.994 / 0.998, xuLarge 0.986 / 1.010, neos 1.012 / 1.004; satellites
1.38 / 1.11 at 0.016 s). Gaps at the limit are noise both ways:
espresso (14 finite) new better 2 / worse 2 / equal 12, lungo (19) new
better 3 / worse 5 / equal 12, geomean 1.02 / 1.05 in the new tip's
favour; h80x6320d 0.62 -> 0.64 %, pg5_34 2.93 -> 2.99 %, l152lav-0.5
0.06 -> 0.03 %, mod010 0.07 -> 0.07 / 0.08 %, enigma-0.9 14.29 % equal,
cap6000 node rate 1.000. Nodes at the limit old / new 1.045 espresso /
0.971 lungo.

What the honest bytes changed. The 512 MB budget now binds where the
old count did not: sento1.dat-50 held 6742 kept states before and 2336
now (parent-start hits 8161 of 8161 -> 2679 of 8166) at 1.73 GB -> 0.59
GB RSS and B&B 66.2 -> 70.9 s; OR30x100-0.50_9 8598 -> 7128 states,
1.14 -> 0.75 GB, 112.9 -> 119.7 s; pb6, OR5x100-0.25_7 and
OR30x100-0.50_5 the same 5-6 % at equal node counts. The honest count
charges about 220 KB per kept state on a 90-row model (1006 factor
epochs pinned at sento1's retained peak), which R97 sizes and repairs;
the large-LP instances hold more states than before (h80x 317 vs 230,
pg5 4706 vs 2353) with `mem_s` 0.4-4.6 s of 300. ic97_potential_50_50's
0.611 is a tree change on seed 0 (seeds 1-3: 0.92-1.00 at equal
nodes, one TL pair 0.956 vs 0.878 % gap); neos-1337307's +30 % nodes
at the limit is seed noise (seed 3: 31717 vs 29842, gap equal; seeds
1-2 never leave the root in either binary).

**Campaign `b4f11afab` (2026-11-10; R94 relaxed Farkas test on every
lane, the trust-unproven opt-in deleted; `RESULTS-b4f11afab.md` in
both campaign dirs; archive for comparison `results-300-19e130bd7`).**
ACCEPTED. 0 stop-the-line; no instance changed status (139 / 138 / 139
/ 138 espresso, 244 / 241 / 244 / 241 lungo); within-gap primal
differences only between ON and OFF arms plus one OR5x100 cell
(4.8e-5 relative, inside the 1e-4 gap).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.242 | 1.232 | 1.289 | 1.263 |
| old ON / new ON | 1.011 | 1.004 | 1.010 | 1.004 |
| old ON / new ON, solved by all | 1.014 | 1.007 | 1.011 | 1.005 |

The only measured cost is the one the panel showed: enigma-0.5's B&B
2.86 -> 3.33 s (0.861, the unproven-decline path; every lane family
else 0.97-1.04, OR 1.005, interKP 1.011, xuLarge 1.001, general 1.03,
ex 1.04, rndgraph / tree identical trees). Gaps at the limit: espresso
(14 finite) new better 4 / worse 0 / equal 12, geomean 1.070;
enigma-0.9 28.57 -> 14.29 % (the tolerance-feasible nodes the exact
rule pruned are the ones it now keeps), mod010 0.09 -> 0.07 %,
l152lav-0.5 0.10 -> 0.09 %, co-100 equal; lungo (19 finite) new
better 4 / worse 1 / equal 15, geomean 1.025, h80x6320d 0.63 -> 0.62
%, pg5_34 2.94 -> 2.93 %, l152lav-0.5 0.10 -> 0.06 %, the one loss
below the report's display resolution. Nodes at the limit old / new
0.926 espresso / 0.980 lungo. The 32 Optimal answers to unproven
declines on the panel are now the normal case; the engine's declines
at campaign scale are in the `PIN_NODE_SPARSE_DECLINE` lines of the ON
logs.

**Campaign `19e130bd7` (2026-11-10; R88 parent start for queued node
solves replacing R79's scored nearer start, tree-changing;
`RESULTS-19e130bd7.md` in both campaign dirs; archive for comparison
`results-300-811832d2a`).** 0 stop-the-line; no instance changed
status (139 / 138 / 139 / 138 espresso, 244 / 241 / 244 / 241 lungo);
within-gap primal differences only on two OR cells (3.5e-5 relative,
inside the 1e-4 gap).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.238 | 1.231 | 1.284 | 1.261 |
| old ON / new ON | 1.005 | 1.002 | 1.008 | 1.014 |
| old ON / new ON, solved by all | 1.006 | 1.002 | 1.013 | 1.023 |

Espresso is flat (its six OR instances 1.040, nodes at the limit
1.007). Lungo carries the targets: the OR family (35) 1.082 total /
1.103 B&B, the 19 OR 0.50 cells 1.187 raw (OR5x500-0.50_10 2.05, _2
1.65, _9 1.52, _6 1.40, OR10x500-0.50_9 1.43, OR30x500-0.50_5 1.21,
OR30x100-0.50_7 1.12, OR10x500-0.50_10 0.89 and OR30x100-0.50_10 0.96
the only losses), general 1.042, xuLarge 1.015, interKP 0.997,
rndgraph / tree 1.013-1.020 (identical trees, drift band). Gaps at the
limit (19 finite): new better 4 / worse 2 / equal 14, median 0.63
against 0.73 %: h80x6320d 0.84 -> 0.63 % with 130469 -> 91721 nodes,
below the 0.66 % of `4a2e77516` (the R84 loss is repaired at campaign
scale); pg5_34 4.01 -> 2.94 %; l152lav-0.5 0.06 -> 0.10 % (the cap
edge lottery of R83); neos-1337307 and nw04 within 0.01 points.
R88's open item on lungo's larger OR cells (fewer parents held) does
not show: OR30x100-0.50_5 1.078, _7 1.123, _9 1.011. ACCEPTED.

**Campaign `811832d2a` (2026-11-01; R79 nearer start for queued node
solves and the artificial-box phase 1 on the node workspace,
tree-changing; R78 lane bookkeeping riding along as a bitwise change;
`RESULTS-811832d2a.md` in both campaign dirs; archive for comparison
`results-300-4a2e77516`).** 0 stop-the-line; no instance changed
status (139 / 138 / 139 / 138 espresso, 244 / 241 / 244 / 241 lungo).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.224 | 1.226 | 1.270 | 1.243 |
| old ON / new ON | 0.987 | 0.993 | 1.006 | 1.013 |
| old ON / new ON, solved by all | - | 0.989 | - | 1.021 |

Espresso holds only five small OR instances, so it is flat within the
drift band. Lungo carries R79's targets: the 19 OR 0.50 cells 1.235
(OR10x500-0.50_2 1.89, _8 1.73, _10 1.50, OR10x250-0.50_1 1.51, _2
1.37, OR30x100-0.50_5 1.64, _9 1.36, OR5x500 cells 1.18-1.24 with one
at 0.87), the whole OR family (35) 1.119, interKP 1.002, xu 0.984,
2AP05 1.014; pb6 1.08-1.10, general30 1.05-1.09; R78's sp98ic nodes at
the limit 222479 -> 261515 and sp97ar 146883 -> 159731 (gap flat),
cmflsp50 2839 -> 3299, neos-1337307 31233 -> 39669. Gaps at the limit:
better 3 / worse 2 (espresso), better 4 / worse 2 (lungo). Watch
items: h80x6320d nodes 92831 -> 130469 but gap 0.66 -> 0.84 %: R84 (ten
seeds, old vs new with verified libraries) shows a seed-robust loss,
the new gap worse on 10 / 10 seeds by 20-34 % (0.669-0.708 vs
0.812-0.896 %) with the same incumbent, so the dual bound weakens;
node solves run 4-12 LP iterations instead of 21; handed to R85 as a
repair of the nearer start, not a revert (the OR gains stay); ic97_potential 0.61 / 0.65 on moved trees (R82: ten
seeds, geomean 0.967 in the new binary's favour, tree noise);
lseu-0.5 0.76 against lseu-0.9 1.12 (lottery); s250r10 91 -> 62 nodes
at the same gap; enigma-0.9 gap 14.3 -> 28.6 % on espresso (its usual
lottery). ACCEPTED.

**Campaign `945089d74` (2026-10-31; R67 relative epoch extension past
the update cap with the last engine opt-in removed, R66 probe
bookkeeping and R68 anchored long-row scans riding along as bitwise
changes; `RESULTS-945089d74.md` in both campaign dirs; archive for
comparison `results-300-b8f29fa7c`).** Clean runs on both families
(only campaign solvers on the box; same-tree 71 espresso / 153 lungo
instances at 0.980 / 0.982, which is R66 + R68's work removal on
identical trees): 0 stop-the-line, solved 140 / 138 (espresso ON / OFF,
l152lav-0.5 now Optimal at 293.6 s) and 245 / 241 (lungo).

| family | OFF/ON total | OFF/ON B&B | ON-OLD/ON total | ON-OLD/ON B&B | OFF-OLD/OFF |
|---|---|---|---|---|---|
| espresso (155) | 1.237 | 1.228 | 1.010 | 1.003 | 1.015 |
| lungo (264) | 1.252 | 1.217 | 1.015 | 1.008 | 1.009 |

OFF moves too because R66 and R68 act in the native arm. At timeout
every gap is equal or better (espresso enigma 18.62 -> 14.29 %, nw04
0.71 -> 0.61 / 0.69 -> 0.58 %, irp 0.44 -> 0.40 %, l152lav-0.5 0.02 ->
0.01 %, h80x 0.74 -> 0.69 %) and the large-base node counts move as
R67's panel predicted: h80x 62528 -> 79757, sp98ic 164800 -> 209002,
sp97ar 113081 -> 139265, nursesched-medium 3857 -> 4261 / 3669 -> 3936,
cmflsp50 2484 -> 2717, co-100 287 -> 336, cap6000 +3 %. Watch items:
neos-1337307 nodes 35024 -> 30703 at the same gap (lungo);
nursesched-sprint02 (solved) moved from 47 to 250 nodes and B&B 6.3 ->
11.4 s in both families (seed 0 only; R67 fires on its base, no seed
panel covered it; still 7x faster than OFF). ACCEPTED.

**Campaign `4a2e77516` (2026-10-31/11-01; R77 node cutoff proofs
taking the unrefined bound first and skipping checks predicted to
fail, tree-changing; R69 checkpoint lists and streamed copies, R71
epoch pool, R73 sortSetData and R76 lane primal phase-2 kernels riding
along as bitwise changes; `RESULTS-4a2e77516.md` in both campaign dirs;
archive for comparison `results-300-945089d74`).** Clean runs (only
campaign solvers on the campaign CPUs; R78 / R79 agents on the other
L3 groups). 0 stop-the-line; solved 139 / 138 / 140 / 138 (espresso
ON / OFF / ON-OLD / OFF-OLD) and 244 / 241 / 245 / 241 (lungo).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.239 | 1.233 | 1.266 | 1.228 |
| old ON / new ON | 1.002 | 1.007 | 1.009 | 1.011 |
| old ON / new ON, solved by all | - | 1.011 | - | 1.014 |

Gaps at the time limit are never worse: better on 2 / equal 13
(espresso, 15 capped instances) and better on 4 / equal 15 (lungo,
19), median 0.69 -> 0.66 % on lungo. R77's target moved as its panel
predicted: h80x6320d nodes at the limit 79757 -> 92831 and gap 0.69 ->
0.66 %; nw04 nodes 19654 -> 21087 / 20672 -> 22534 with gap 0.61 ->
0.56 / 0.58 -> 0.53 %, mod010 gap 0.13 -> 0.08 %, nexp +5-9 % nodes,
cmflsp50 +4 %, sp98ic +6 %, sp97ar +5 %, cap6000 +2 % (gap flat),
lseu-0.9 1.19-1.20 on a smaller tree (47962 -> 41077 nodes), 2AP05
+1-4 %; the OR 0.50 cells 1.027-1.036. Watch item: l152lav-0.5, the
cap-edge instance, solved at 293.55 / 280.72 s before and now reaches
the cap at gap 0.10 / 0.06 % in both families. R80's seed check of it
was void: it ran the bare `.real` binaries, whose RUNPATH points into
the worktree they were built in, so both arms loaded R77 code (near
identical trees). R83 (seeds 0-9, `r77/bin/base` vs `r79/bin/base`
with per-arm LD_LIBRARY_PATH verified in /proc maps, so R77 is the
only tree-changing difference): old solves seeds 0, 3, 9 at 284-296 s,
new only seed 9 (289 s); on the seven seeds capped in both, new's gap
is larger by more than 5 % on 4 and smaller on 2; nodes per second
equal (geomean 1.009, 0.94-1.05). Not a seed-robust loss at n = 10, a
mild slowdown near the cap cannot be excluded: watch item. Nothing
else changed status. ACCEPTED; R78 (bitwise, sp98ic 0.848 on its panel) is in the
tip since `ea91b726b` and rides along with the next tree-changing
merge.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.237 | 1.231 | 1.254 | 1.219 |
| old ON / new ON | 0.987 | 0.993 | 1.004 | 1.008 |

Neutral at the geomean and inside the sequential-arm drift band
(same-tree solved instances: espresso 77 at 0.992, lungo 155 at 1.005).
R62 shows where its queue cost was: nw04 nodes at the limit 11194 ->
16695 espresso and 12039 -> 19424 lungo (gap 1.03 -> 0.77 / 0.98 ->
0.68), mod010 +6-11 %, l152lav +7-8 %, sp98ic +13 %, neos-686190 solved
in 0.87x. R61's moved trees are a net gain on the OR family (lungo 35
instances 1.031; OR30x100-6 1.36, -7 1.21, OR10x500-2 1.23 against
OR30x100-5 0.80, OR10x500-9 0.89) and cost neos-950242 (51 -> 49 nodes,
0.87x) and nursesched-medium (nodes at the limit 3842 -> 3047 / 3911
-> 3575, gap equal; handed to R64's cleanup-lane census).

R50 (`R50-engine-iteration-small-lp.md`): a dual pivot on the small
lane LPs costs 5.4-9.2k cycles regardless of size (26 rows as much as
200): fixed sparse-machinery overhead, the factor solves dominating
(BTRAN 1.5-2.3k, FTRAN 1.0-2.2k, DSE FTRAN 2.2-3.6k on the node route).
Knob-free: the eta BTRAN skips slots whose result stays zero, the eta
slot arrays keep their size across epochs, and the primal / flip updates
accumulate the objective in a register (160 / 160 seed pairs identical
in both `SR` settings; B&B 0.995, enigma-0.9 0.974, cap6000-0.9 0.980).
`HBS_PIN_CLEANUP_DENSE=200` (opt-in, removed in R53) (explicit inverse by column for lane
LPs up to 200 rows): lane call time 0.65-0.77 in replay, but the
different summation order returns other optimal vertices of the
degenerate cleanup LPs and the trees move (panel B&B 0.997, nodes
1.022; enigma-0.9 0.927 5 / 0, general30 0.965 5 / 0, against enigma-0.5
1.034, lseu 1.027, cap6000 1.039); a vertex tie-break that makes both
paths agree is the open item.
R57 (`R57-engine-iteration-leftovers.md`, knob-free): the eta file's
per-row index is one aligned pool with 16-byte entries and per-epoch
generations instead of a vector per row, and the full-mode solves fold
the clear and drop passes into their copy loops. Eta update 0.49-0.85x
per pivot on the small LPs (enigma-0.9 2630 -> 1296 cycles), BTRAN
0.88-0.96x, whole pivot 0.89-0.97x; 85 / 85 seed pairs identical, plain
MIP and `-r mip-lp` identical; panel B&B 0.991 (13 / 2). The shared
DSE / column FTRAN pass was built bitwise and measured 1.000, so it was
dropped; no bitwise hot spot above about 3 % of a pivot remains in the
full-mode kernels.
R58 (`R58-face-lane-2.md`): six face-lane defaults, no new knob
(`HBS_PIN_FACE_START=0` still restores the pre-R39 rule). The auto
selector's face point is reused as the first face-branching node's
point instead of being solved again (that second, zero-edit call was
counted as a jump and ran 227-619 primal iterations on OR, and on
neos-933966 hit the 1000-iteration cap and switched the start rule off);
dives whose bound edits exceed (n + m) / 4 start from the node basis
like jumps (OR30x500-0.50_5 475 -> 107 iterations); a failed node start
restores the previous face basis and finishes with dual simplex; a face
lane whose engine solves keep being declined goes native for that
relaxation (only neos-933966 triggers it: 49.6 of its 71.9 face seconds
were native finishes after the cap); face requests skip the quality
measures (bitwise, 102 / 102); and the first face solve of a relaxation
runs cold on the standard solver (neos 14 -> 7 s). Concurrent-arm
panels, seeds 0-4: all instances B&B 0.989 (9 / 1), the 17 OR face
cells 0.985 with 80 / 85 trees identical (OR10x500-0.50_6 0.80 on
5 / 5 seeds, OR30x500-0.50_5 0.89), controls identical 25 / 25;
neos-933966 face seconds 45 -> 26 at a node cap but nodes and gap at
300 s unchanged (the node LPs absorb the time).
R59 (`R59-engine-epoch-paths.md`, knob-free): a mode census shows the
small LPs run 97-99 % of their iterations in full mode (R57's work
already covers them), while mod010, neos-686190, nw04, neos-933966 and
eilB101 run 96-98 % in Forrest-Tomlin epochs and OR30x100, interKP and
neos-1337307 45-78 % in compact epochs. The compact and FT solves fold
their clears into the copy loops, the FT update counts nonzeros in one
pass, and each mode has one expansion loop (FT clear + pack 0.70x, FT
update 0.73-0.85x on neos-933966). 106 / 106 seed pairs identical, plain
MIP and `-r mip-lp` identical; panel B&B 0.998 (2 / 0), replays
drayage 0.982, nw04 0.988. Every mode is now at its bitwise floor
(full about 3 % above; FT's U pass and compact's eta chains are
order-fixed arithmetic); the mode choice itself (compact 35.8k vs full
31.2k cycles per iteration on OR30x100, FT 67k vs full 87k on mod010)
changes trees and is the open item.
R62 (`R62-node-queue-keys.md`, knob-free, outside the node-LP path):
the node queue's per-column bound-key sets were the largest remaining
bucket (R60: nw04 31 % of B&B). Each queued node links one (value,
node) key per column side, and the stacks are long (nw04 6970 keys per
node, neos-686190 575, l152lav 407, mod010 374); 69-82 % of those keys
missed R46's 16 value buckets and paid 0.7-0.9 us per ordered-set
insert, and `getReducedDomainChangeStack` (invisible to the sampler as
`openNodesToQueue` self time) walked 858M chain steps on nw04 to keep
7.8k of 221k entries per call. Nothing per column needs order: the
counts are sizes, the global-bound prune collects node ids into its own
ordered set, the deduction reads one extreme key per side, and the
sorted accessors had no callers. Each side is now an unordered vector
(push / swap-remove) with a conservative prune-end bound and a cached
exact extreme key; the domain stack carries two bits per entry
(superseded, branch-in-chain) set on push and cleared on backtrack, so
the reduced stack is one flag pass sized exactly. `estimatedBytes`
keeps 72 B per change, so `mip_max_tree_memory` stops at the same
queue. 145 / 145 seed pairs identical, `-r mip-lp` and plain MIP
identical; concurrent-arm panel, seeds 0-4: B&B 0.917 (34 / 1), nw04
0.734, l152lav 0.862, neos-686190 0.872, mod010 0.888, cap6000 0.942;
queue cost per node nw04 7619 -> 650 us (28.9 -> 3.3 % of B&B),
neos-686190 693 -> 164 us. Rejected (bitwise, neutral): one struct per
column side (0.994), visiting only key-holding columns in the per-round
prune (1.000, 3 / 7). The queue is now 1-4 % of B&B.
R61 (`R61-engine-mode-choice.md`, c-mechanics, knob-free): R59's
in-run mode averages mislead because compact and full epochs are chosen
on different LPs; forcing modes on the same instance shows a compact
FTRAN costs more per call than a full one (minor solve, eta pass, five
expansion passes), and the node, probe and face engines pay an extra
one per iteration for the exact-DSE tau FTRAN (10.2k vs 6.0k cycles on
OR30x100). Full product form cut the node route's cycles per iteration
on every compact instance (OR30x100 49.9k -> 40.7k, OR10x250 71.3k ->
62.2k, interKP-2-2 50.4k -> 44.6k, neos-1337307 341k -> 306k; replays
0.85-0.93 on OR30x250, neos-1337307, neos-950242, xuLarge1000-1). The
auto rule now picks compact epochs only on engines without the tau
FTRAN, i.e. the cleanup lane (approximate weights, compact 16.5k vs
20.1k there); `HBS_PIN_ETA=full|compact` forced a mode on every engine
(removed in R96). Concurrent-arm panel, 22 instances x seeds 0-4: B&B 0.986
(22 / 10), OR30x100 0.883, OR10x250 0.926, interKP-500-100-2-2 0.904
(5 / 0 each), neos-950242 0.953; OR30x250 nodes +17 % and gap 1.86 ->
1.36 % (5 / 5), OR30x500 nodes +6.5 %; 56 / 110 pairs identical at
1.002, moved pairs 0.971, no status or bound disagreements. Rejected:
full etas on the lane too (cap6000 1.070, ic97 1.163, mod010 solved
2 -> 0 of 5), compact everywhere (OR10x250 1.22, enigma 1.29), FT
forced on (ic97 1.75) or off (neos-686190 1.16), a 128-update cap
(cap6000 1.041), FT epochs past the cap without the 3e6 build-cost
gate (neos-686190 0.933 but mod010's gap worse 5 / 5). Open: FT on
neos-686190's probe (2.2 % ceiling, needs a route or size gate) and a
U-growth gate for the FT refactor cap on neos-1337307.
R63 (`R63-large-kkt-fixed-costs.md`, knob-free, bitwise): the census
of the fixed-column dual export on the pin route found that nearly
every node fills it (5000 of 5113 fills on sp97ar: the basis export
needs each fixed column's reduced-cost sign) and that two per-node
readers (`computeLPDegneracy`, `complementarityRedcostTighten`) read
the fixed entries' values without a bound check, so neither a deferral
nor sign-only certificates would be bitwise. Instead the fixed sums run
row-wise over the rows with a nonzero dual (13-19 % of the rows, holding
9-14 % of the fixed columns' nonzeros), in ascending row order so each
column meets its terms in the old order (a column with cost -0 stays
column-wise), scattered branch-free, tried only after an export whose
fixed part held at least 4m nonzeros; both dual exports multiply by
the inverse scales, exact because the scales are powers of two. Export
per 8000 nodes sp97ar 3.36 -> 1.77 s, sp98ic 3.20 -> 0.99 s; 240 / 240
seed pairs identical (15 / 15 capped), `-r mip-lp` + plain MIP 28 / 28,
a shadow check against the old formulas 0 mismatches over ~140k
exports, unit test 1350 forced row-wise exports. Concurrent panel,
seeds 0-4: time-limited sp97ar nodes 1.085x (5 / 5), sp98ic 1.180x
(5 / 5), h80x 1.004x; capped / solved B&B 0.981 (13 / 4), sp98ic
0.855, mod010 0.956. Rejected: an exact memo of the fixed sums (export
slower, 3.2 -> 4.2 s) and row-wise reduced costs in the full
verification (no gain). No bitwise lever for the other two targets:
sp9x's verification (12 % / 9 % of B&B) is the incremental pass after
one pivot, which rewrites the exported reduced costs, and pg5_34's full
passes have no base to verify against; h80x's 5101 refactors are 5097
64-update triggers (none restore-driven) -- the refactor trigger on
m ~ 9k LPs (h80x 15.6 %, OR10x500 7.2 %) is a trigger-policy item for a
seed panel. Also noted: checkpoint copies on sp9x ~4-5 % of B&B.
R65 (`R65-probe-row-layout.md`, measured, not built): a recorder
captured 78-200 real λ-probe passes per instance (OR10x500, OR5x500,
OR5x250, OR30x500: 2.3k-19k updates over 14k-178k entries per pass on
200-570 distinct rows, plus 354-980 node row-bound changes per pass
that R46's census had not counted) and a replay reproduces the
solver's end state bit for bit under seven row-state layouts (556 /
556 passes). The struct-of-row premise of R46 / R60 is false: the row
state is 40-82 KB and sits in L1 / L2 (a cache flush before each pass
moves timings 1-2 %), and the best 128-byte record runs the entry loop
at 0.85-0.90 of the current layout only in the most favourable
inlining (0.93-0.95 with the solver's call structure), i.e. 3-10 % of
apply + undo, 0.8-2.5 % of B&B, under the 25 % threshold. An entry
costs 19-33 cycles on apply and 15-18 on undo with the data in cache:
the time is the double-double arithmetic, the checks and the
`markPropagate` call. What is left above the noise is work removal:
the per-call bookkeeping (`changeBound`, `doChangeBound`, `backtrack`,
the complementarity marks: 37-47 % of apply + undo, 6-13 % of OR B&B)
and R46's non-bitwise ideas (1.2-1.8 %). The recordings (441 MB under
`r65/rec/`) and `replay.cpp` time any future update-loop change on
real passes in seconds.
R64 (`R64-cleanup-lane-cap.md`, merged `12c2a0821`, behaviour lever
on seed panels): the cleanup lane's capped solves are two populations.
On the huge LPs (nursesched-medium, s250r10, supportcase6, co-100)
every capped call is a cold start whose native finish runs into the
10000-iteration limit and never changes the pick (nursesched 24 %,
s250r10 65 % of B&B), except co-100's seven long native finishes,
which give it its overlay incumbent; on the medium-hard LPs (air05-0.5,
cmflsp50) the native finish reaches Optimal, the pick changes on nearly
every call, and each fallback makes the next call a cold restart
(cmflsp50: 452 cold restarts, 281 capped again), while a lane iteration
costs 0.4-0.5x a native one. Shipped: warm lambda-cleanup solves get a
cap floor of 5000 (cold starts and the face LP, now marked
`kLpHintFaceLp`, keep 1000; no knob). Five seeds, eight time-limited
instances: air05-0.5 nodes 1.158 and gap 8.27 -> 7.90 % (4 / 1),
cmflsp50 nodes 1.330 (4 / 1), co-100 gap unchanged 5 / 5, OR30x250
1.008, the huge-LP trees unchanged; 14 wins / 4 losses of 40 runs.
Controls: cap never fires on cap6000-0.9, enigma-0.9, OR10x500, 2AP05,
lseu-0.9 (10 / 10 bitwise); mod010 / l152lav / nw04 at node caps B&B
1.006 over 15 runs; plain MIP 8 / 8 and mip-lp 6 / 6 identical.
Rejected (measured negatives): counting a capped call as futile
(always or after 1-2 futile calls in a row) and floors of 3000 / 10000
for every solve, each losing co-100's incumbent (gap 0.07 -> 0.21 %);
nursesched's node loss from the 54298fd40 campaign does not reproduce
(old / new tip concurrent: 3179 -> 3243 and 3567 -> 3568 nodes, lane
and node-engine time unchanged, seed spread 10 %). Open: the futile
native finishes on the huge LPs (no per-call signal separates them
from co-100's successful ones; nodes only, gaps never moved), the warm
floor on the face LP (unmeasured), OR30x250's tree-jump caps (4 % of
B&B, pick almost never changes).
R66 (`R66-probe-call-bookkeeping.md`, merged, bitwise): the per-call
bookkeeping around each probe bound change (R65's leftover) was 5.7-10.1 %
of OR B&B: the queue test `markPropagate` 1.5-2.9 %, the per-call setup
of the activity updates 1.6-2.4 %, `changeBound` 1.2-1.6 %, the
complementarity marks 0.9-2.2 %, `doChangeBound` 0.8-1.0 %, `backtrack`
0.5 %, objective propagation 0.3-0.5 %. Five changes, no knobs: the queue
test forced inline into the four activity-update loops with the moved
side evaluated first; no objective-propagation call for zero-cost
columns and the threshold range computed on first use (a tightening
never needs it); a column's row pairs marked from one precomputed list
(`markStart` / `markEntry`, same pairs in the same order); backtrack's
complementarity re-marks skipped for entries pushed after the last
flag-clearing call (`complMarksLivePos_`, lowered with the stack).
Apply + undo 0.896-0.923 of base on the OR cells, 0.937-0.962 on
sento1 / pb6 / general30 / sp98ic; panel B&B 0.988 (OR cells 0.978,
interKP 0.977, controls 0.995), 150 / 150 identical trees, mip-lp 12 /
12 and plain MIP 16 / 16 identical, replay 678 / 678 passes bitwise,
shadow checks 156M skipped undos and 1.29G mark calls with 0
mismatches. Premise measured false: undo re-marks are not always
redundant (`propagateComplementarity` runs inside deep passes and
34-91 % of undone entries set a new mark), hence the position rule
rather than an unconditional skip. Not built (ceilings under 1 % of
B&B): folding `doChangeBound` into its callers, trimming `changeBound`,
a probe-local skip of R62's stack flags, the `markPropagateCut` loop,
the undo's changed-column test, caching the queue test (not monotone).
Open: the queue test is still 1.2-2.4 % of OR B&B over 40-418M
evaluations; sp98ic's probe time is in the row scans (15-16 % of B&B);
panels on this box need the CPU rotation with same-code control arms
(the CPUs differ in speed by up to 9 %).
R68 (`R68-probe-row-scans.md`, merged, bitwise): the "row scans" that
were 16 % of sp98ic's B&B are one 11405-entry reformulation row
(`>= 0`): 681k probe scans and 190k tree scans over 7.77G entries that
never deduced anything, because its scanned side always has exactly one
infinite contribution, so only that entry can deduce, while two thirds
of each scan recomputed a capacity threshold that only 5.8 columns per
pass could move and never the one attaining it. Two levers, no knobs:
(1) anchored scans of model rows with >= 1024 entries whose scanned
sides each have one infinite contribution: the domain keeps, per anchor
state (stack size just below the last branching), the row's threshold,
a witness column and its infinite entries, and a later scan extends the
threshold maximum by the columns of the stack delta and hands the single
infinite entry to the one-entry row code of the full scan; anything else
(witness changed, more than two infinite entries, delta over a quarter
of the row, stack below the anchor) rescans and re-anchors; (2) the
lambda probe's candidate scan revisits only the pairs the last scan did
not rule out by a rule a tighter domain keeps true (primal side at its
bound, dual column upper bound <= feastol), guarded by a stack watch on
the domain (void on backtrack below it or a stack rewrite); 99.5 % of
probed nodes are children of the previous one. sp98ic B&B 212.8 ->
173.8 s (probe 42.4 -> 12.2 s, row scans 31.4 -> 4.1 s, candidate scan
7.1 -> 2.8 s), sp97ar candidate scan 10.2 -> 7.1 s. Paired panel (L3
cache pairs, both launch orders, seeds 0-4): sp98ic 0.780 (5 / 5),
sp97ar 0.974 (4 / 0), OR10x500 / h80x / mod010 / nw04 / neos-686190
0.998-1.003, same-binary control 1.001, 35 / 35 identical trees.
Shadows: 860k anchored scans against the full rescan 0 mismatches,
3.7M scans and 73k deductions with the length threshold lowered to 8
on 19 instances 0 mismatches, 1.7G skipped pairs 0 mismatches; lp-lp
with probe fingerprints 55 / 55, mip-lp and plain check models 30 / 30.
Rejected (measured negatives): anchored short rows (re-anchors rival
the hits), long rows without an infinite entry (< 0.1 %), compact pair
copies (0.8 %), LP-dual-zero skips (no exact rule), memoised rescans
(0.3 %), stale-capacity skips (state-changing, R43). Lesson: the
rotated four-binary panel is unreliable on this box (a binary against
its own copy 1.025 by slot); effects under 5 % need the paired
both-orders design (`r68/scripts/panel68pair.py`). Open: sp98ic's probe
is now 7 % of B&B (short-row arithmetic, the remaining candidate scan,
apply / undo); sp97ar has no bitwise item above 1 % left; the open-pair
list lives on the worker and the watch on the domain, so a worker must
keep its domain (single-thread default; a domain copy resets the watch).
R70 (`R70-nexp-node-loss.md`, diagnosis, no code): the nexp-150-20-8-5
node loss of campaign `b8f29fa7c` is R64's warm cap floor, seed-robust
(paired panel seeds 0-4, old vs shipped R64 binary: nodes 0.63-0.77,
geomean 0.71) and free at 300 s: primal 7817 / dual 7816 / gap 0.0128 %
identical in all ten panel runs and all four campaign logs, both bounds
in place after 6-7 s and never moving. Mechanism: cleanup solves per
node (0.845 / 0.847) and LP iterations per node (1.88 / 2.00) are
unchanged, so the returned vertices do not change the branching; the
loss is cleanup-lane time (140 -> 182 s of B&B): the old code capped
~950 solves (3 %) at 1000 iterations and finished them natively for
~41 s, the new code caps ~150 but doubles the lane iterations per solve
(52 -> 114, +80 s lane time, -39 s native), at a similar per-iteration
cost (58 vs 68 us). nexp is the instance where the native finish beats
the lane past 1000 iterations, the inverse of air05 / cmflsp50. R63 is
cleared (the old binary contains it and reproduces the old node count).
Option, not run: a floor applied only where the native finish is
expensive (needs a census against air05 / cmflsp50 first); accepted for
now as the price of R64's gains there.
R67 (`R67-refactor-trigger.md`, merged `318194b3f`, c-mechanics on seed
panels, knob-free): the 64-update cap refactors far too early on the
large bases: h80x6320d's node engine refactors 29.3k times at 1.43 ms
(14.2 % of B&B) and its cleanup lane 127k times at 0.43 ms (18.6 %),
while an iteration costs 50k / 5.4k cycles and grows by only 29 / 6
cycles per accumulated update; the measured break-even epoch is 518
(node) and 630 (lane) updates there, 38-224 on every other engine. Why
the old cost rule overestimated the gain: past the cap the engine still
recomputes x and d every 64 iterations, so a longer epoch saves only the
build part B (45-90 % of a refactor), and an activation of a checkpoint
whose epoch ran past the cap counted all its updates as stale, so every
later solve on sp97ar / sp98ic recomputed and fully verified. Shipped:
(1) activation keeps the checkpoint's own iterations-since-fresh count
for epochs past the cap; (2) `BasisFactor::extendPastCap`: below the
3e6 build-cost floor an FT or full-PFI epoch with B >= 2.5e5 units runs
on past 64 updates while the update overhead stays below
min(1, (t / 64)^2 / 16) B, up to 256 (at the cap: overhead under B / 16);
(3) `HBS_PIN_CLEANUP_EXTEND_MIN`, the engine's last opt-in, removed (its
h80x lane gain is now the default, air04-0.1 stays on the cap). Bitwise
on the controls at node caps (cap6000, enigma, OR30x100, lseu, 2AP05,
air04, eilB101, l152lav, pg5_34, interKP x2, mod010, neos-686190: 26 of
28 pairs, OR10x500 moved by a few nodes), plain MIP 16 / 16, mip-lp 12 /
12. Seed panel (5 seeds, base / new / same-code control, concurrent):
h80x nodes 1.239 with a better gap on every seed, cmflsp50 1.16 (5 / 5),
nursesched-medium 1.125 (5 / 5), nw04 1.03 (mixed), sp97ar 0.995 (10
seeds), sp98ic 0.989 (10 seeds, same gap); solved instances 0.998-1.013
against a control at 0.995-1.012; no majority-of-seeds loss. The 1e5
floor moved interKP-2-2 and leaned mod010 to 0.988, hence 2.5e5.
Rejected (measured negatives): 256-update cap everywhere; the gate
against the full refactor cost without a floor (air05 0.83, nw04 0.89,
sp97ar 0.96, every seed); the build-part gate at 1/8 (air05 0.84); the
gate without the restore fix (sp97ar 0.973); 512 / 1024-update maxima
(+1 % on h80x). Open: sp98ic's lane still extends (1 % of nodes);
mod010 / neos-686190 / OR10x500 stay on the cap, what is left there is
the cost per refactor; the 64-iteration recompute bounds what longer
epochs can gain on h80x; the Harris tolerance ramp saturates inside long
epochs (unmeasured).
R72 (`R72-r67-moved-trees.md`, diagnosis, no code): the two watch items
of campaign `945089d74` are tree noise, not R67 losses, though R67 fires
on both (the cost refactor reason appears 2-12 times on
nursesched-sprint02 and 1063 times on neos-1337307, absent before).
nursesched-sprint02, old vs new binary paired on seeds 0-14 (seeds 5-14
added because 0-4 was dominated by seed 2: 1 -> 1835 nodes): nodes
geomean 1.23, B&B 1.04, slower by > 10 % on 5 seeds, faster by > 10 %
on 5, equal on 5; time per node LP equal (the loss is search, i.e.
more pair-branching nodes and their cleanup solves); base trees range
1-526 nodes, new 1-1835, so a heavier tail would need > 15 seeds to
show. neos-1337307, eight valid seeds (seeds 1 and 2 spend 167 of 300 s
in the root heuristic chain in both arms and build no tree): nodes
geomean 0.978, 4 seeds below 0.98 and 3 above 1.02, gap better on 4 /
worse on 3 / tied on 1, same incumbent everywhere; base alone ranges
21157-37540 nodes, so the campaign's -12 % is one seed's spread. Kept
as is. Owner note: the root heuristic chain exhausting 167 s of the
300 s on neos-1337307 (seeds 1, 2) is the CLNS booking question of
section 12 again.
R71 (`R71-refactor-cost.md`, bitwise, no knobs): what one
refactorisation costs on mid-size bases and what of it is removable
without changing a bit. Census (seed 0, 300 s): the refactor block
(factor build plus the recompute of x and d after it) is 11.2 % of B&B
on mod010-0.5, 10.7 % on neos-686190, 14.0 % on OR10x500, 12.7 % on
h80x6320d and 1.6-5.6 % elsewhere; per refactor on mod010's node route
238 us build + 112 us recompute with no dominant component (minor input
files 15 %, singleton phase 13 %, Markowitz search and eliminations
14 %, factor views 11 %; recompute PRICE 9 %, y BTRAN 7 %, x FTRAN
6 %). DSE weights are carried across a refactor at zero cost; the
eta-file and row-index reset is at most 1.2 %. Consecutive factors
differ in only 2-4 % of their columns and 91-99 % of the pivot pairs
recur, but the identical pivot prefix is 2-15 % of the minor, so the
previous Markowitz order cannot be replayed bitwise. The removable
part found: 40 % of mod010's node builds (28 % neos-686190, 73 % h80x)
ran on a newly allocated epoch because the previous ones were held by
checkpoint marks and freed when the marks went (build 257 vs 205 us).
Shipped: (1) released epochs return to a per-factor pool of 8 and are
reused (fresh-epoch builds now 3-6 %; unit test `hbs-test-pin-factor
pool`); (2) the minor's input pass prefetches the basic column 8 ahead
from A's column storage (code constant). Panel (12 instances, seeds
0-4, same-L3 CPU pairs, both launch orders): B&B 0.994, 60/60
identical; mod010 0.991 (5/5 seeds below 1), neos-686190 0.994,
OR10x500 0.989, enigma-0.9 0.987, 2AP05 0.983, h80x 0.996, sp97ar 1.002
(noisy); same-binary control 1.000, 24/24 identical. Plain HiGHS and
`-r mip-lp` 30/30 identical. Rejected: the singleton phase run
directly on A's columns with a row file kept between builds and
patched by the changed positions (the one candidate with a ceiling
above 1 %): bitwise (shadow build 0 mismatches over 2302 builds) but
slower on every base except nw04 (mod010 node build 572 -> 619
kcycles, neos-686190 681 -> 1029, h80x 2370 -> 3765) because it reads
A and the row file cold instead of the compact copies the input pass
had just written. Not built (ceiling under 1 % on mod010 and
neos-686190): PRICE memoisation where the dual rows are unchanged
(h80x 1.0 %), incremental rhs for the x recompute, Markowitz search
reuse (OR10x500 3.5 %, not provably bitwise). Open: singleton phase
plus input files (about 3.5 % on mod010, any rework must keep the warm
compact copies); the Markowitz search itself on OR10x500; the full
verification after each refactor (out of bitwise scope).
R69 (`R69-node-lp-checkpoints.md`, bitwise, no knobs): the per-node
checkpoint copy of the engine state on the large KKT node LPs. Census
(seed 0): a copy costs 155 us and 800 KB on sp97ar (5.2 % of B&B) and
109 us on sp98ic (5.7 %), 1.8-2.2 % on h80x6320d, cap6000 and nw04,
0.9 % on mod010 and neos-686190, 0.1 % on OR10x500; 50-66 % of every
copy was the O(n + m) scan for bounds and costs that differ from the
model, x and d 11-17 % each, w 2-5 %, head and status 3-5 %; 97-99 % of
the sp9x copies are destroyed unread (the node LP restores 40 of 12426
on sp97ar), yet nothing can be dropped since a restore reads every
component. Shipped: (1) the bound and cost difference lists are kept
from the last checkpoint or activation and each new checkpoint
re-compares only the variables a bound or cost writer touched since
(cost shifts whose removal writes the base bits back are not noted;
load, phase 1, cold full bounds and row events drop the lists), which
yields exactly the full scan's lists in the same order; (2) copies of
at least 256 KB use streaming stores (sp9x, h80x, nw04, neos-686190),
smaller copies stay cached because they are often restored (cap6000
restores 88 % of its copies). Checkpoint cycles sp97ar 4.89 -> 2.26 ->
1.60 G, sp98ic 3.59 -> 1.68 -> 1.02 G. Panel (same-L3 pairs, both
orders, seeds 0-4): lists vs base B&B 0.992 overall, sp98ic 0.969,
sp97ar 0.987, nw04 0.990, h80x 0.995; streaming vs lists 0.995
overall, sp98ic 0.985, sp97ar 0.990; same-binary control 0.999; all
96 panel trees identical. Bitwise: shadow build of the full scan
against the kept lists at 551486 checkpoints over 33 runs, 0
mismatches; base vs final 60/60 identical; `-r mip-lp` 14/14, plain
HiGHS 22/22; the unit test checks the checkpoint round trip after
every cost-edit round and in the row-event fuzz. Rejected:
candidate-set lists (bitwise, 3x slower than the kept lists), noting
every cost shift (cap6000 checkpoints 1.9x slower), streaming every
copy, and a delta against a mirror of the previous copy (the
comparison costs 1.7-2.9x the streamed copy). Not built: an undo log
of the state writes (ceiling 1.4 % sp97ar / 1.3 % sp98ic, about 140
write sites, expected net under 1 % and a loss on the small-LP
families). Open: the remaining copy 1.3-1.4 % on sp9x; on h80x and
mod010 5-17 % of each copy is freeing old factor memory through the
recycled checkpoint; the cache holds hundreds of MB of sp9x copies
that are almost never restored (capping it changes cache hits, a
behaviour round).
R73 (`R73-anatomy-tip.md`, anatomy + one bitwise lever): where B&B
goes at the tip (R40-R71 merged), with R60's method and the campaign
945089d74 weights. Node engine 36 / 42 % (espresso / lungo,
geomean-weighted) and 39 / 46 % (seconds-weighted); cleanup lane 11 /
7 % (geo) and 31 / 21 % (sec), grown from R60's 19.4 % espresso-sec
to 24.1 % because R64's warm floor and R67's lane epochs buy nodes on
air05 / cmflsp50 / eilB101; node queue halved on the seconds
weighting (11.4 -> 6.3 % espresso, R62); lambda probe 5 / 12 %, CLNS
booked as B&B 21 / 15 % (geo), unchanged. Three findings R60 missed:
(1) the node route's shift-removal primal cleanup (Dantzig pricing
over all n + m columns, 170-250 primal iterations on 10-15 % of the
node solves) is 18-28 % of B&B on every OR5x500-0.50 and
OR10x500-0.50 cell, 12 % on OR10x250, 6 % OR30x500, 2-4 % on
general30 / OR5x250 / pb6 / sento1; R60's composition table had
dropped one counter index, so the bucket was invisible; (2) node
cutoff proofs (BTRAN + iterative refinement + an O(nnz) long-double
pass) are 11-12 % of h80x6320d's B&B with 54 % of the proofs failing
after the objective screen passed, 3.4-4.5 % on cap6000 / 2AP05 /
general30; (3) the native model's bound sync on every domain flush
heap-sorted the same set twice (changeColsBounds, then
changeColBoundsInterface on the sorted set), 3.3-5.4 % of B&B on
nexp, nw04, h80x, cap6000, l152lav, enigma-0.9, mod010 and the
OR5x500-0.25 / OR10x500-0.25 cells. Built (3), knob-free and bitwise:
sortSetData copies an already strictly increasing set and std::sorts
(entry, position) pairs otherwise; sets with repeated entries keep
the heap sort. Paired both-orders panel at 14de1f572, seeds 0-4: B&B
0.979 with no loss (nexp 0.946, OR5x500-0.25_2 0.959, OR10x500-0.25_2
0.966, OR5x500-0.50_3 0.974, nw04 0.983, h80x 0.984, cap6000 / enigma
0.987); same-binary control 0.998; 60/60 panel runs and 43/43 further
seed pairs identical, plain HiGHS and `-r mip-lp` 30/30 identical,
heap-sort shadow 0 mismatches over 6.4M calls, new Catch test
HiGHS_sort_set_data. Checkpoint copies after R69: 0.8-2.2 % of B&B,
not a lever. Ranked levers left (ceiling >= 1 % on >= 3 instances):
(1) node cleanup by primal phase 2 with a candidate list and weights
(the never-measured M6a idea), c-mechanics, 12-28 % on 13 OR cells,
with a bitwise sub-lever (CHUZC over a maintained violation list)
worth 1.5-5 %; (2) the lane's primal phase-2 kernels, class a, bucket
37 % air05, 16-17 % mod010 / eilB101, 12 % OR30x250, 10-12 % nw04,
never had R57's bitwise pass; (3) node cutoff proofs on h80x
(c-mechanics, 11 %; a cheap exact failure pre-test would be class a);
then the remaining native sync 1-2 %, the lane's native finish after
the cap (nursesched 42 %, s250r10, class b, R64 open), lane
bookkeeping outside the engine (sp98ic 17.6 %: the 11405-entry row's
activity sum), branch selection recompute avoidance (sp98ic 6.5 %),
and the R71 / R67 refactor items (h80x's recompute past the cap at
most 5 %). Re-measured open items: R61 FT on neos-686190's probe is
a root-probe total-time item (about 2 % of total); R66's queue
predicate is inside the probe apply bucket; sp98ic's probe is 7.6 %
(row scans 3.5, candidate scan 1.5).
R74 (`R74-probe-scan-arithmetic.md`, bitwise, measured neutral, code
not merged): the probe's remaining row-scan cost on sp98ic / sp97ar.
Census at the tip (seed 0, 80k / 60k nodes): probe 7.4 / 6.8 % of B&B;
row scans 2.7 / 1.6 % of which HighsCDouble arithmetic 1.15 / 0.48 s;
candidate scan 1.5 / 1.9 %; complementarity propagation 0.6 / 0.7 %;
apply / undo 0.6 / 0.8 %; R66's queue predicate 0.1 % here (it matters
only on OR). No scanned column is integral. Of the entries reaching
the HighsCDouble path, 93 % (sp98ic, 70.2M) and 78 % (sp97ar, 19.7M)
were then rejected by adjustedUb / adjustedLb's 1000-feastol window.
Built: the range pre-test also proves that window rejection for
continuous columns with finite range (including the snap to the
opposite bound), skipping only entries the full computation rejects.
Shadow 0 mismatches on 21 instances; 75/75 lp-lp, 14/14 mip-lp, 22/22
plain HiGHS identical; scan time sp98ic 3.34 -> 2.07 s (1 % of B&B).
Paired both-orders panel: sp98ic 1.000 over 20 seeds, sp97ar 1.005,
OR10x500 0.990, all 60 instance-seeds 1.000, control 0.999, 60/60
trees identical. Wall-neutral, so under the value rule the code stays
on branch `feat/pin-node-lp-r74` (pushed) and only the census and
verdict are merged into `lambda_probe_propagation.md` and
`measured_negatives.md`. Lesson: sampler shares overstate what
removing arithmetic buys in load-bound loops (the double-double work
overlapped the column-bound loads); check such ceilings with a small
paired panel before building. Not built (ceilings under 1 %): compact
open-pair records 0.4-0.5 %, a coefficient map for the anchored long
row 0.3 %, the complementarity-propagation heap 0.2-0.3 %, fused
capacity threshold, one-infinity-side entry tests, tier-1 test. Open:
the candidate scan (1.5-1.9 %, random-load bound) is now the largest
probe item on sp9x; skipping whole rows needs the incremental capacity
threshold R68 measured as losing on short rows; markPropagate on OR.
R77 (`R77-node-cutoff-proofs.md`, c-mechanics, no knobs): the node
route's cutoff proofs. Census (14 instances, 300k proofs, instrumented
trees identical to base): on h80x6320d the objective screen passes on
every check and 6085 of 11269 proofs fail with a finite bound, because
the relaxed-bound charge (about 18.5) exceeds the screen margins
(0.1-17); the iterative refinement never changed an outcome where the
unrefined bound was finite, it mattered only where the unrefined y had
no finite bound (OR / lseu / 2AP05 / sento); the shifted-cost second
pass of a failing check claimed 171 times in 300k proofs. Shipped as
defaults: (1) a cutoff check takes L(y) of the unrefined BTRAN y first
(any y is a valid multiplier vector) and refines only when that y gives
no claim; (2) an O(n + m) estimate of L(y) from the screen value and
the maintained reduced costs net of cost edits skips full checks
predicted to fail, backing off like a failed check, and runs only where
the last check's charge was at least half the screen margin. Claims
stayed identical in the census; trees still move because claimed duals
now come from the unrefined y and a skipped BTRAN changes the factor's
solve-path history. Panel (14 instances x seeds 0-4, both orders):
B&B 0.987, 0 wrong; h80x 0.897 (10 seeds 0.878-0.924, 0.92 after the
same-binary control's 0.982 on h80x), neos-686190 0.971, cap6000 /
general30 / 2AP05 / OR30x100 / OR5x100 0.985-0.990 with every seed
below 1, pb6 / sento1 / interKP / mod010 0.991-0.998, lseu 1.044 (tree
lottery 0.85-1.29), controls sp98ic 0.990, OR10x500 1.003; U alone
0.990 (h80x 0.950). The brief's bar (0.97 on the targets) was missed on
the geomean, merged because no target loses robustly and the campaign
is the judge. Predictor shadow: skipped checks that would have claimed
pb6 1/335, sento1 2/371, 0 elsewhere. The native route agrees on all
140 runs; plain HiGHS and `-r mip-lp` 30/30 identical. Rejected
(nothing class a reached 0.3 %): the row-wise d~ pass (bitwise, under
0.3 %, forced it made h80x slower), a branch-free gather of the
nonzero-y terms (slower), split charge sums and a branch-free side
select (neutral); the estimate as a class-a pre-test is impossible
since a skipped BTRAN changes later solves. Open: dropping the
shifted-cost second pass; an exact estimate under shifted basic costs
(under 1 %); the claims' column pass (about 3 % on cap6000 after U);
h80x panels need a same-binary control copy (1.8 % by binary placement).
R76 (`R76-lane-primal-kernels.md`, bitwise, no knobs): the cleanup
lane's primal phase 2 gets the kernel pass the dual side had in R57.
Census: the phase is 37 % of B&B on air05, 16-17 % on mod010 and
eilB101, 11 % OR30x250, 10 % nw04, 7-8 % on air03 / cmflsp50 /
enigma-0.9 / l152lav; alpha columns are dense (55-99 % of the
iterations have alpha at 60 % of m or more on 9 of 12 lane LPs), and
50-68 % of the phase is factor work shared with the dual loop (FTRAN
of a_q 16-39 %, refactor + recompute 7-21 %, BTRAN 2-15 %) already at
its bitwise floor; the phase's own kernels are the ratio test 9-23 %,
update / marks / touches / DSE weights 8-24 %, dual update 0.5-9 %,
flips 0.4-4 %, pricing 0.3-6 %, candidate rebuild 0.3-5 % (ceiling if
they vanished: air05 17.9 %, eilB101 7.4 %, mod010 6.5 %, nw04 5.0 %).
Shipped in one commit: (1) the ratio test's first pass runs two
out-of-line branch-free loops where the rate's sign changes often
along alpha (more than 0.4 changes per entry, re-measured every 16th
scan) and keeps the branching scan elsewhere; (2) one pass over alpha
per pivot does the x update, verification touches, infeasibility marks
and DSE weights through local pointers, the bound-flip loop fused the
same way; (3) the Devex weight and the candidate test no longer branch
on data, and the rebuild tests only the flagged variables. Replay on
9-11 traces: whole phase 0.89-0.98, us per lane call 0.977 geomean,
iterations identical. Panel (10 instances x seeds 0-4, both orders on
one same-L3 pair): B&B 0.995, 100/100 runs identical incl. lane
solves / iterations / primal iterations and node pivots; air05 0.983,
eilB101 0.984, air03 0.990, OR30x250 0.992, nw04 0.993 (each 5/5
seeds faster), mod010 0.997, l152lav 0.998, enigma 1.001; the OR
controls 1.007 / 1.009 (0/5) against a same-binary control of 1.003:
a code-layout effect, `primalCleanup` is byte-identical but moved from
48 to 0 mod 64 and its CHUZC loop takes 9 % more samples (+1.06 % of
the run); R75's rewrite of that routine reshuffles it anyway, so the
OR family is the campaign watch item. Shadow comparator 0 mismatches
in 2.87M kernel checks on 12 instances, mutation build flagged in
every kernel; seed pairs 36/36 identical; plain HiGHS and `-r mip-lp`
15/15. Rejected: the branch-free first pass on every column (1.05-1.30
on regular patterns, 1.4-1.7 inlined), counting sign changes inside
the branching scan (+8-11 %), the fused update through member arrays
(1.01-1.10, pointer reloads). Not built: indexed FTRAN of a_q and
ratios from one reciprocal (not bitwise), position-indexed basic
arrays (under 1.5 %). Trap recorded: `pin-cleanup-replay` has a RUNPATH
into the build tree, replay A/Bs must set LD_LIBRARY_PATH per arm.
R75 (`R75-node-primal-cleanup.md`, measured negative, no code
shipped): the node route's shift-removal primal cleanup that R73
found at 18-28 % of B&B on the OR5x500-0.50 / OR10x500-0.50 cells.
Why it happens: about 13 % of the warm node solves on these LPs start
with a dual phase 1 pending because bound edits that unfix columns
leave reduced costs 1e8-1e10 tolerances on the wrong side; the
adaptive phase-1 choice leaves them to its phase 1, but the entry
perturbation's repair pass cost-shifts them first, the phase 1 then
finds nothing, the dual runs on costs shifted by up to 7e9 tolerances,
and the primal cleanup does the phase 1's work (60-100 large
violators, 190-250 iterations per cleanup): two shipped mechanisms
colliding. Panels (13 OR cells + 6 controls, seeds 0-4, both orders):
L1 (the repair leaves pending phase-1 wrong signs to the phase 1) OR
geomean 0.970 but OR10x500-0.50_8 1.135 (5/5) and mod010 1.119 (5/5);
L3 (L1 plus the artificial box as the phase-1 side below
`phase1LargeRows`) OR 0.924, all 19 instances 0.942, OR5x500 cells
0.75-0.94, lseu 0.906, enigma 0.968, but OR10x500-0.50_8 1.097 (5/5,
cold restores 128 -> 310, warm cycles per iteration +40 %),
OR10x250-0.50_1 1.073, OR10x500-0.50_9 1.045 and mod010 1.035 above
the control limit, so the ship rule fails; lever 2 (Dantzig CHUZC over
a maintained violation list) bitwise (57/57 identical, shadow 1.69M
CHUZC calls 0 mismatches) but B&B 1.001 since the pivot rows are
dense, not shipped under the value rule. Single-seed only: routing
the cleanup through primal phase 2 cut cleanup iterations by 25 %
(B&B 0.90-0.99); entry perturbation off on OR5x500-0.50_3 0.77 at the
same node count. Code kept on branches `feat/pin-node-lp-r75-l1`,
`-c2` and `r75/scripts/l3-on-l1.diff`. Open: the real lever is the
cost of the phase-1 solves (L3 removes 25-30 % of LP iterations, the
extra cold restores and per-iteration cost cancel it on two cells); a
per-iteration census of the artificial-box solves; keeping the
reduced costs of unfixed columns meaningful or restoring from a nearer
checkpoint would remove the phase 1 altogether; gating the entry
perturbation per LP on these cells needs its own panel.
R78 (`R78-lane-bookkeeping.md`, bitwise, no knobs): the lane's
bookkeeping outside the engine and the branch selection, R73's levers
6 and 7 (sp98ic 17.6 % + 6.5 % of B&B). Four levers in `highs/mip`:
(1) the complementarity verdict, when asked only for yes / no, skips a
row pair's activity sum when |dual| <= feastol since the pair cannot
be violated whatever its activity (this test was 9.3 % of sp98ic's
B&B); (2) the branching candidate loop reads one flag byte per pair
from the cleanup's incremental pass with the loop's own test (NaN
cases included) instead of copying every pair value; (3) the row-pair
activity sums of the pair pass restart at the first changed 64-entry
block and add only the nonzero terms in row order (a zero term cannot
change a sum that starts at +0.0, so the result is the old sum bit for
bit; 6.9 % on sp98ic; the referenced columns are kept ascending);
(4) the per-call column scan and bound compare test two consecutive
columns at a time with SSE2, any pair with a difference goes through
the old scalar code in order. Panel (11 instances, seeds 0-4, both
orders on one same-L3 pair): B&B 0.979 over 55 pairs, 55/55 identical
(status, nodes, LP iterations, bounds, probe fingerprint, every PIN and
lambda-cleanup report field); sp98ic 0.848 and sp97ar 0.933 (5/5 seeds
each), ic97 0.987, cap6000 0.995, enigma-0.9 0.997, 2AP05 / OR5x100
1.000, h80x 1.003, mod010 1.003, lseu-0.9 1.005, OR10x500 1.011 (5/5,
a code-layout effect: no lane bookkeeping runs there, the untouched
HEkkPrimal::chooseColumn got 21 % slower after moving in the binary);
same-binary control 1.003; nexp about 0.97 on 2 seeds. Shadow
comparison 0 mismatches over 12 instances (2.5M activity sums, 394k
verdicts, 200M candidate flags, 330k scan passes), a build with
deliberate mistakes was caught; plain HiGHS and `-r mip-lp` 30/30
identical. Not built (under the 1 %-on-three bar): sorting the columns
alone 1.000, anchoring the cleanup rows' fixed-entry sums 1.25 % on
sp9x only, cleaned duals only for candidates 0.8-1.0 %, the weight
pass 1.8 % on 2AP05, the native mirror of the lane's edits about 1 %
on small LPs (R73 lever 4, adapter). Open: nexp 5-seed panel; a lazy
native sync of the lane's edits; the sp9x leftovers each under 1.3 %.
R79 (`R79-or-phase1.md`, c-mechanics, no knobs): R75's phase-1 routing
made to ship. Why the phase-1 solves happen: a node taken from the
queue keeps no basis (installNode pushes none, openNodesToQueue
reinstalls the previous plunge start), so every queued node starts
from an unrelated deep state; on OR10x500-0.50_8 (seed 0) 2313 such
restores each unfix about 110 pair rows, 102 of them with a reduced
cost more than 100 tolerances on the wrong side, and they account for
679k of the 907k node iterations. Those reduced costs are the true
ones of that basis, so only a different start avoids the phase 1. Why
L3 alone lost: its phase-1 solves cost the same cycles (254 iterations
at 114k instead of 372 at 75k, the box's 119 artificial bounds make
rho and the alpha rows 2.5x denser), cold restores rose from 127 to
310 (fewer missed tags find a hash match) at twice the cost each, and
mod010 was moved through the cleanup lane's phase 1 to different
vertices. Shipped: (1) the nearer start: before a pair-tree node solve
that does not continue from the previous solve's edits (and is not a
probe solve), count the bound changes that would leave a wrong-signed
reduced cost; if there is at least one, start from the cached
checkpoint with the lowest score (wrong-signed unfixes plus fixings to
add) when it beats the current start; cold restores keep their basis
(OR10x500-0.50_8 wrong-signed unfixes 229k -> 14k, node-route cycles
68 -> 36 G); (2) the artificial box as the adaptive phase-1 side on
the node workspace only (the few phase-1 solves left take 111
iterations at 58k cycles instead of 265 at 63k); the cleanup lane and
the MIP workspace keep the auxiliary problem, and R75's L1 is not
needed since nothing stays pending below `phase1LargeRows`. Panels
(same-L3 pairs, both orders, seeds 0-4): base vs both levers B&B
0.842 over all instances, OR cells 0.762 with every cell <= 0.93
(OR10x500 0.58-0.77, OR10x250 0.69 / 0.72, OR5x500 0.79-0.93);
controls mod010 and nexp identical trees 5/5, cap6000 0.995, interKP
0.997, 2AP05 0.984, h80x 0.912 (LP iterations 0.59), enigma-0.9 1.018,
lseu-0.9 1.011 (seeds 0.52-2.64 at an equal node ratio); nearer start
alone 0.893 (OR 0.839), the box on top 0.944 (OR 0.908); same-binary
control 1.001, 42/42 identical. 0 wrong results, 320 Optimal runs per
panel match the native route; `-r mip-lp` and plain HiGHS identical.
Rejected: start choice by plain fixedness distance (interKP 1.24),
lexicographic fewest-unfixes-first (OR10x250 1.22), the score on
every solve (lseu 1.68, cap6000 1.15), moving cold restores too
(neutral), scanning every candidate on every solve (4-6 G cycles on
cap6000 / enigma / h80x). Open: queued nodes could keep their parent's
checkpoint tag (the remaining 14k wrong-signed unfixes are restores
whose parent was evicted; tree-side); moved starts are denser bases
that need a refactor on activation (OR5x500 refactor cycles 0.33 ->
1.06 G); the plunge-start checkpoint keeps getting evicted (one missed
273 of 449 requests), a cache-policy round; node LPs at or above
`phase1LargeRows` keep the auxiliary phase 1 with R75's collision.
R86 (`R86-refactor-build.md`, bitwise, no knobs): the refactorisation
build itself, after R71's census. Shipped: (1) the L and U entry
files of the minor build are grow-only instead of cleared and
re-zeroed every build (24 bytes per input entry, 2 MB per build on
cmflsp50); (2) when a long column meets a short L column, the Schur
update finds the L rows with the SSE2 search instead of scattering the
whole column, and findIndex resolves the hit lane and the tail with
4-entry compares; (3) the Markowitz row scan skips candidates whose
column is too long to win and remembers a row singleton whose
threshold test failed, with its column's change count, so it is not
re-tested on every search (OR10x500 re-tested about 40 such rows per
search). Replayed build cost base -> tip: OR10x500 0.61, OR30x250
0.62, interKP 0.80, neos-686190 0.86, cmflsp50 / mod010 / air03
0.93-0.94, h80x 0.96; the build's share of B&B fell from 9.19 to
6.93 % on OR10x500, 6.64 to 4.82 % on OR30x250, 14.6 to 12.2 % on
interKP. Panel (8 instances, seeds 0-4, both orders on one same-L3
pair): B&B 0.993 over 40 pairs, 40/40 identical; OR30x250 0.984,
OR10x500 0.986, interKP 0.991, air03 / cmflsp50 0.993, h80x 0.997,
mod010 0.998, neos-686190 1.002; same-binary control 0.999. Shadow
build of the old builder next to the new one on every refactor: 0
mismatches over 177354 builds plus 2382 in the unit tests; a replay
lab of 2261 dumped builds compares every output bit for bit and
caught a deliberately broken tie rule on 1275 of them; plain HiGHS and
`-r mip-lp` 30/30 identical. Rejected: branch-free singleton loops,
a branch-free input copy, prefetching the scatter targets (all
slower), column positions instead of values in the row file (within
1.6 %), a branch-free compaction (no component worth 1 %), the
per-entry form of the row-scan skip (lost 9 % on OR10x500 to code
layout). Open: the singleton phase, input pass and factor views on
the singleton-heavy bases are memory-bound at 6-14 cycles per entry
(structural change only); the OR10x500 search still walks the
remembered-failed rows through the bucket list (1.7 %); cmflsp50's
eliminations 2.1 % with no single waste; classification, pivot maps
and the row-wise A21 copy (interKP 2.1 %); code placement moves a
build phase by up to 10 % in the lab, a loop-alignment flag for the
pin sources was not tried. The lab and shadow patches are in
`r86/lab/` and `r86/scripts/`.
R97 (`R97-kept-budget.md`, three commits, tree-changing, no knobs):
the honest 512 MB of R96 held 2336 kept parent states on sento1.dat-50
(6742 before R96; parent starts 2679 of 8166 triggers instead of all),
because a kept state of a 177-row LP was 228 KiB: factor epoch 207 KiB
(eta file 425 KiB of capacity per epoch for ~132 KiB of entries, 2.4
states per epoch), lean checkpoint 11.6 KiB, exports 7 KiB. The tally is not wrong (no
double counting; RSS 600 MB against a 556 MB peak tally). Over the bound
every kept state no cache entry shares now gives up its factor mark and
export buffers (`PinEngine::releaseForStart`) and refactors from its
checkpoint's basis when claimed; states are evicted at the released size
only after that. The count bound divides by a released state's bytes
(`PinEngine::startBytes`; the R40 maxima behind `bytesBound` are
deleted), a checkpoint caches its bytes next to its tally mark, a pooled
checkpoint drops its mark. Seed panel (seeds 0-2, 300 s, 5efb511aa vs
tip): B&B sento1 0.947, pb6 0.945, OR30x100-0.50_5 0.917, OR30x100-0.50_9
0.859, OR5x100-0.25_7 0.854 (3 of 3 seeds each, all parent triggers
served); h80x6320d gap 0.640 -> 0.582 % on 3 of 3 (861 kept instead of
317, RSS 0.925); mod010 and cap6000 gaps equal; pg5_34_50_50 gap
3.06 -> 3.12 % (3 of 3, reproduced, the same direction with the release
switched off: a tree move); neos-1337307 seed 0 0.86 of the nodes at the
same dual bound (reproduced; the no-release control moves its tree by
+15 %). mem_s falls everywhere (OR5x100 2.9 -> 1.0 s, pg5 4.5 -> 2.2);
RSS within 5 % except OR5x100 +13 % (32k lean states). Open: retired
epochs keep their largest eta capacity (3-6x the live entries), which
the cache still pays.
R96 (`R96-pr49-fixes.md`, the R91 fix list for PR #49, owner
decision 2026-11-10; eight commits plus the manager's budget commit):
Meson and Bazel source lists and the `execinfo` guard (R91 S6, S7;
neither tool is installed here, so the lists are untested); the dead
opt-in paths deleted (S4: the packed and revised prototype engines
with their LAPACK option, the engine-internal and lane modes, the
probe-restore modes, face trial and forced modes, the S2 shadow
tooling; -3828 / +550 lines, 41 environment knobs no longer read,
`libhighs.so` 9.69 -> 9.54 MB; the FT / eta / solve-path / phase
modes survive only as fields the fuzz tests set); a `solver_options.md`
row for every engine and face-canonical knob (S5: 39 rows, five more
dead levers deleted instead); three tests (S9: `parentStartWrongSign`
for the R88 trigger, `hbs_unit_pin_verify_cache` against a full
verification, 0 mismatches in 28701 comparisons, and the
engine-off matched arms); the R91 nits (claim result, non-finite cost
edit, the 2u|L| rounding term on the Lagrangian bound, infinite-bound
assert, the queue estimate back to 144 B per node for plain MIP). All
of that is bitwise: 59 runs, same status, bounds, nodes and LP
iterations, engine on and off, `-r mip-lp` and plain HiGHS. The one
tree-changing commit (S1, S8): the checkpoint cache and the kept
parent states are bounded by honest bytes (`PinMemoryTally`, each
engine, checkpoint, factor epoch and LP table once; recount every
max(64, entries / 4) records + keeps), the retained total is published
to `HighsMipSolverData::memoryStop` against `mip_max_tree_memory`, and
a kept state whose node was pruned, closed with its subtree or taken
up elsewhere is released before any live one is evicted. RSS at 60 s:
OR10x500-0.50_8 431 -> 390 MB, mod010 951 -> 733, h80x6320d 1359 ->
1150, nw04 flat. Seed panel (70 pairs): B&B 0.989, mod010 solved 6 of
10 instead of 4, OR5x500 / interKP / sprint02 / OR10x500 identical
(the last releases 6564 dead keeps instead of evicting live ones),
cap6000 node rate 0.966 (the recount). h80x6320d at the honest 256 MB
held 194 parents instead of 230 and lost 3 % of its gap on 5 of 5
seeds, so the kept budget is 512 MB of honest bytes (manager
decision; what the accepted campaign held: parent starts 1410 vs
1308, RSS 1.41 vs 1.36 GB, gap 0.662 vs 0.650). Open: the stale #49
description and the rebase (owner's landing order), the R95 scan
measure and 0.4 probe to carry onto #49 at that rebase, the enigma-0.5
decline cost, `HBS_FACE_CANON_ITERS` (its test lives on #53).
R100 (2026-11-12, owner decision) deleted the measured-dead
`HBS_PIN_PERTURB_FREE` modes 1-3 (only 4 and 5 are read; 0 stays the
lane's programmatic off) and `HBS_PIN_PERTURB_SEED`; default behaviour
bitwise.
R94 (`R94-strict-farkas.md`, tree-changing, no knobs; owner decision
2026-11-10): the relaxed Farkas test (infeasible even with every bound
relaxed by tolP, the rule the cleanup lane already used) is now the
engine's only Infeasible rule, on the node lane and the probe route as
well; the `strictFarkas` field is gone. The old exact rule pruned node
LPs that native then solved to Optimal: 32 such nodes on the panel,
all on enigma-0.9. A ray that fails the test rejects its row and, when
no other row resolves, the solve ends as an `unproven_infeasible`
decline to native, never as Infeasible. The `PIN_NODE_SPARSE_DECLINE`
report line now shows native's status for those declines. Panel (15
instances, seeds 0-4, both orders, 300 s): B&B 1.013 over 150 pairs,
all of it enigma-0.5 (2.50 -> 3.20 s, 10 of 10 pairs, 3513 declines a
run at about 1 s in the decline path), every other instance within
0.990-1.005; unproven declines 338 -> 297125, native answers 99.4 %
Infeasible, 186 Cutoff, 32 Optimal; 0 wrong statuses or objectives,
same-binary control 0.999. Regression test
`testFarkasWithinTolerance` in `hbs_unit_pin_dual_simplex`: a row
violated by 5e-7 at a vertex whose relaxed boxes still reach it must
decline, and the old rule fails that case. In the same step the
`HBS_PIN_NODE_LP_SPARSE_TRUST_UNPROVEN` opt-in (an unproven decline
returned as Infeasible, R91 S3) is deleted and Unbounded / NotSolved
on the node route decline instead of erroring. Open: the enigma-0.5
decline cost (a native re-solve from the engine's basis, or a second
ray before declining); a margin census of the rays native still
proves; the campaign confirms the result at scale.
R88 (`R88-h80x-repair.md`, tree-changing, no knobs): the repair of
R79's h80x6320d loss (R84: gap at 300 s worse on 10 of 10 seeds).
Census on seed 0: the nearer start moved 1378 solves, chosen mostly
by the fixings-to-add term (wrong signs only 5.6 -> 4.1 per move,
605 moves reduced none); the first moved solve returns the same point
on another basis, a later continuation lands on another optimum of
the same objective and the trees diverge; the moved trees prune more
by bound inside plunges, and on the seeds with 14-16 dense root cut
rows their bases make BTRAN and PRICE 6-7x dearer per iteration.
Switching the start choice off in the same binary gives the old gap
exactly, so the artificial box played no part. Shipped: the scored
scan over the checkpoint cache is deleted; every queued node records
the state its parent's basis came from (`LpStartTag` in `OpenNode`,
`keepStart` / `releaseStart` / `preferStart` on the interface, no-ops
by default) and the pin adapter keeps those states outside the
checkpoint cache, at most 256 MB per pair-tree LP (512 MB of honest
bytes since R96), oldest keep first.
When a node solve off the edit log would start with a wrong-signed
unfix and the parent is still held, the parent becomes the start;
otherwise the start stays. h80x6320d_0_100 seeds 0-9: gap geomean
0.666 % (old `d44dba5d1` 0.698, tip 0.868), below the old binary on
every seed, incumbent identical, dual bound stronger. OR 0.50 cells
(11 cells, seeds 0-4, both orders): 0.859 against the tip, every cell
faster, 51 of 55 seeds by more than 2 %; 0.640 against the pre-R79
base (R79's panel had 0.762). Controls: mod010 / sp98ic / nw04 / nexp
identical trees, interKP 0.990, cap6000 1.012 (tree moves on 4 of 5
seeds from rare triggers), same-binary control 1.001 with 36 of 36
identical; 0 wrong statuses or objectives in 584 Optimal runs, `-r
mip-lp` and plain HiGHS identical. Rejected: the nearer start gated on
halving (h80x 0.72-0.76 %) or on reducing (0.81-0.87 %) the wrong
signs, R85's parent switch without a trigger (0.74-0.79 %, OR 0.893),
parent first with the halving nearer start as fallback, keeping
parents only after the first trigger (OR 0.949), and restoring kept
states on `setBasis` tag misses (moved cap6000). Open: h80x holds
only about 230 parents at 1.1 MB each, so about 90 % of its triggers
still keep the old start (leaner kept states); the dense-basis effect
on the cut-heavy seeds is avoided, not explained; larger lungo OR
cells may hold fewer parents than the panel's (the campaign checks
them against the `811832d2a` archive).
R52 (`R52-cleanup-vertex-determinism.md`): the lane's status and
objective are unique but the point it reads at the candidates' dual
columns is not (dense vs sparse picks differ on 0-4.2 % of calls, pinlp
vs native on 0-16 %, always other points of the same optimal face).
Opt-in `HBS_LAMBDA_CLEANUP_TIEBREAK=1` (class b, preset entry: a fixed
hashed factor 1 + eps (1 + u_c) / 2 on every cleanup weight plus a
tolerant rerank) makes the picks vertex-independent: dense vs sparse 0
disagreements in replay on 10 / 10 traces and the same tree on 51 / 52
panel runs, pinlp vs native 19 / 24 trees identical (5 / 24 without).
With it the dense inverse is a pure gain (tie-break + dense vs tie-break
0.975, 30 / 0), but the tie-break alone moves the trees (1.038, ic97
1.32, plusBCP 1.24, eilB101 0.82), so the pair is 1.012 against the
knobs off and nothing flips; a tree-neutral tie-break is the open item.
New ctest `hbs_lambda_tiebreak_lane_agree_interKP-400-100-4-3`.
1.034, lseu 1.027, cap6000 1.039); R52 / R53 found no tree-neutral vertex
tie-break that would make both paths agree, so both were removed.

**Campaign `a6138a399` (2026-10-25; R40-R44 merged, R41 `INF_SKIP`
default).** Four arms (ON, OFF, `PERT5K` = `HBS_PIN_PERTURB_MAX_ROWS=5000`,
`FIXSTALE`) on both families against the `e04411b34` archive (reports
`RESULTS-a6138a399.md` in the campaign dirs): no stop-the-line entry in
any pair; solved espresso 139 / 138, lungo 244 / 241 (ON / OFF).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.197 | 1.195 | 1.223 | 1.183 |
| old ON / new ON | 1.010 | 1.012 | 0.993 | 0.997 |
| `PERT5K` / ON | 0.990 | 0.992 | 0.990 | 0.990 |
| `FIXSTALE` / ON | 1.047 | 1.028 | 0.990 | 0.991 |

The knob-free rounds are worth 1 % on espresso (9 % more nodes at the
time limit, gaps 5 better / 0 worse) and nothing measurable on lungo.
`PERT5K` is 1 % on both families with +18-37 % nodes on sp97ar, sp98ic
and h80x6320d at the limit (gaps 0.04 % equal, h80x6320d 0.86 -> 0.77 %)
but gives up a little progress elsewhere (espresso l152lav 0.08 ->
0.11 %, lungo 3 better / 5 worse); it stays an arm until the `SR`
alternative (R45) is measured. `FIXSTALE` is a loss on espresso and a
1 % gain on lungo (time-limited nodes 1.028, gaps 5 better / 1 worse):
opt-in.

Dropped on the same evidence: `HBS_LAMBDA_CLEANUP_ITER_CAP` (code removed
in `1a02c19c7`; air04-0.1 total 1.73x slower on 5/5 seeds, l152lav gap
0.45 -> 1.75 %, and it cancels the back-off's co-100 gain because a capped
call returns before the futility check), recorded in
`measured_negatives.md`. The campaign binary that carries both defaults is
the next whole-solver measurement; only instances with huge LPs can move.

**Confirmation campaign (`177665647`, 2026-10-24).** Two arms (ON, OFF)
on both families, compared against the archived `64a9de5ec` arms of the
same campaign dirs (same box, same CPUs; reports
`RESULTS-177665647.md` in `~/benchmarks/pin-node-lp-{espresso,lungo}-20261019/reports/`).
No stop-the-line entry across the four arms; solved counts unchanged
(espresso 139 / 138, lungo 243 / 240).

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON (new tip) | 1.213 | 1.197 | 1.215 | 1.177 |
| old ON / new ON | 1.002 | 1.002 | 1.001 | 1.002 |
| old OFF / new OFF | 0.993 | 0.995 | 0.996 | 0.997 |

The two defaults are neutral on every solved instance (as the panels
predicted: only time-limited huge-LP trees can move). At the time limit the
new ON reaches more nodes (old / new node geomean 0.62 espresso over 14
instances, 0.74 lungo over 20, median 0.98 / 1.00, i.e. the back-off
instances) with gaps equal on 13 / 14 of them and the rest within seed
noise (espresso 3 better, lungo 4 better / 3 worse).

**Campaign `a37cab53d` (2026-10-24/25; binary `4183e98d8` = R34
`PV_INCR` and R38 propagation defaults).** Espresso ran four arms (ON,
OFF, `RP16` = `HBS_PIN_ROW_POOL_TRIGGER=16`, `CX0` =
`HBS_PIN_CLEANUP_EXTEND_MIN=0`), lungo two (ON, OFF), each compared
against the archived `177665647` arms (reports `RESULTS-a37cab53d.md` in
the two campaign dirs). No stop-the-line entry in any pair (six arms on
espresso, four on lungo); solved counts espresso 139 / 138 (ON / OFF),
lungo 243 / 241.

| contrast | espresso total | espresso B&B | lungo total | lungo B&B |
|---|---|---|---|---|
| OFF / ON | 1.124 (solved by all 1.215) | 1.122 (1.431) | 1.206 (1.240) | 1.174 (1.226) |
| old ON / new ON | 0.990 | 0.998 | 1.001 | 1.007 |
| `RP16` / ON | 0.987 | 0.994 | - | - |
| `CX0` / ON | 0.985 | 0.991 | - | - |

The two bitwise flips are neutral at campaign scale, as expected (the
lane they speed up is a few percent of the total on most trees). The
espresso OFF / ON of 1.124 against 1.213 on `177665647` is the ON arm
of this campaign being slower on `ex10_50_50` (root-only, 77 to 105 s
across identical binaries) and on the time-limited air cells; the
solved-by-all contrast is unchanged (1.215 vs 1.197 B&B before). `RP16`
is the only candidate that wins on both the campaign and a seed panel
(section 12 table, `r34/panel2`), hence the default in `e04411b34`;
`CX0` wins 1.5 % on the campaign but loses air04 on 4 / 5 seeds and
stays opt-in. The confirmation campaign of `e04411b34` (`FACE_START` and
the trigger as defaults) runs against this campaign's archive.

**Confirmation campaign `e04411b34` (2026-10-25; `FACE_START` and the
row-pool trigger as defaults), lungo.** Two arms against the
`a37cab53d` archive (report `RESULTS-e04411b34.md` in the lungo campaign
dir): no stop-the-line entry; solved 244 / 240 (ON / OFF) against
243 / 241 before; OFF / ON 1.225 total (solved by all 1.257), 1.185 B&B;
old ON / new ON 1.015 total, 1.010 B&B (solved by all 1.013 / 1.006);
time-limited node geomean old / new 0.997, gaps 3 better / 5 worse /
12 equal. Espresso (five arms: the archive's `RP16` arm isolates the
`FACE_START` flip): no stop-the-line entry; solved 139 / 138 as before;
OFF / ON 1.191 total (solved by all 1.238), 1.184 B&B; old ON / new ON
1.001 / 1.000; `RP16` (old) / new ON 0.982 total, 0.990 B&B, of which
satellites (five root-only runs, B&B 0.02-0.04 s) and the root-only
`ex10_50_50` are the movers while the OR, interKP and xuLarge families
are within 1 %; time-limited gaps 1.54 % (ON) vs 2.40 % (OFF) median,
old / new equal on 11 of 14. The `FACE_START` flip is therefore neutral
on espresso and worth 1.5 % on lungo, as the R39 panel's face-fired
cells predicted.

**Pruning round R54 (2026-10-25; no default changes).** Opt-in paths with
a measured neutral or negative verdict were deleted from the code; the
numbers stay in measured_negatives.md and solver_options' `Removed
options`: `HBS_PIN_DRIFT_RESET` (R44), `HBS_PIN_REJECT_FARKAS` (R49),
`HBS_PADM_FLOOR_MODEL` with HEkk's PRICE / sweep / auxiliary-solve
counters (R36), `HBS_PROP_ROW_FIXPOINT` (+ shadow) and
`HBS_PROP_ROW_STALE_CAP` (R43, also the preset entry),
`HBS_PIN_TICKS_MODEL`, `HBS_PIN_TICKS_SPLIT`, `HBS_PIN_TICK_TRACE` and
`gateEffort()` (R36 / R37), `HBS_LAMBDA_CLEANUP_GIVEUP` (R34),
`HBS_LAMBDA_CLEANUP_SKIP_SINGLE` (R42) and the diagnostic
`HBS_BNB_ANATOMY` (R38). Defaults bitwise unchanged against `8c26e8e88`
(report `R54-pruning.md`).

**Pruning round R55 (2026-10-25; no default changes).** The second pass
deleted the opt-in paths whose documented verdicts are neutral or negative:
the four campaign arms of section 11 (`HBS_PIN_DIVE` with
`HBS_PIN_WORK_CAP`, `HBS_PIN_CLEANUP_EXACT_ROWS`,
`HBS_LAMBDA_CLEANUP_BASIS_POOL`, `HBS_PIN_MIP_NODES` with the knobs that
only acted through it, `HBS_PIN_STRONG`, `HBS_PIN_MIP_PERTURB`,
`HBS_PIN_SB_SHADOW`), the pre-audit opt-ins `HBS_PIN_PERTURB_COLD` (M4b),
`HBS_PIN_ROOT_ROUTE` (M10), `HBS_PIN_CACHE_PATH` (M4d),
`HBS_PIN_CLEANUP_CLAMP` (R6), and the R15 deep-gate variants
`HBS_LAMBDA_PROBE_EXPLORE_ROTATE`, `_DEEP_EXPLORE_GROW`, `_DEEP_UNTIL_HIT`.
The hints `kLpHintMipTreeNode` and `kLpHintRootResolve` are gone; the
engine routes are now the pair tree (with its separation re-solves), the
complementarity probe and the cleanup lane. Numbers in measured_negatives.md
(R55 section) and solver_options' `Removed options`; defaults bitwise
unchanged against `fc78ff64e` (report `R55-pruning-2.md`).

**Pruning round R56 (2026-10-25; no default changes).** The third pass
took the remaining 41 opt-in names of R55's surface table. Removed: the
engine arms `HBS_PIN_PERTURB_ADAPT` (with `_SHARE`, `_MIN`, `_MULT`),
`HBS_PIN_PERTURB_BASIC`, `_MININF`, `_LAZY`, `HBS_PIN_TIE_AVOID_ZEROCOST`,
`HBS_PIN_FLIP_KEEP`, `HBS_PIN_HARRIS_FIXED`, `HBS_PIN_FROZEN_RANDOM`,
`HBS_PIN_PERTURB_AGAIN`, `HBS_PIN_FREE_HARRIS`, `HBS_PIN_PARTIAL_SEED_ROWS`,
`HBS_PIN_CLEANUP_PHASE2`, `HBS_PIN_NODE_LP_STRICT_FARKAS`,
`HBS_PIN_CUTOFF_EXACT`, the A/B values `HBS_PIN_SCALE=0`,
`HBS_PIN_PERTURB=2|4` and `HBS_PIN_TICKS=rate`; on the lanes
`HBS_PIN_CLEANUP_SECONDARY` (with `_TOL`, `_EPS`), `HBS_PIN_CLEANUP_WEIGHTS`
and `HBS_PIN_NODE_LP_SPARSE_OPTIMAL_ONLY`; outside the programme the cut,
node-LP, heuristic and PADM opt-ins (`HBS_CCUT_NO_BTRAN_REUSE`,
`HBS_CUT_DEPTH`, `_DEPTH_STEP`, `HBS_CUT_LIMIT`, `HBS_NODE_EDGEWT`,
`HBS_NODE_NO_PERTURB`, `HBS_SD_CAPBOUND`, the greedy corner knobs,
`HBS_GREEDY_FOLL_WARMSTART`, `HBS_HEUR_ALL`, `HBS_HEUR_POOL_FULL`,
`HBS_ROUND_NODES`, `HBS_SLATER` with its pipeline, `HBS_PADM_IPM`,
`HBS_PADM_NODE_DEPTH`, `HBS_PADM_PENALTY`). Kept with a reason:
`HBS_PIN_CLEANUP_EXTEND_MIN` (campaign `a37cab53d` arm `CX0` 0.985 total,
one seed-robust loss on air04-0.1: a default candidate once a row gate
exists); the `HBS_PIN_REFACTOR` policies and the prototype engines behind
`HBS_PIN_NODE_LP_ENGINE=packed|revised` (with the `PIN_NODE_LAPACK` build
option) were kept then and removed in R96 (2026-11-10, R91 review S4; rows
in solver_options' `Removed options`, refactor numbers in measured_negatives.md). The
six undocumented names have rows. Numbers in measured_negatives.md (R56
section) and solver_options' `Removed options`; defaults bitwise unchanged
against `6cfe10732` (report `R56-pruning-3.md`).

## Recovery evidence after the audit (2026-11-07)

**Supported active-row restoration.** On `50d1142f639f`, an active-row
exchange changed the basis and leaving bound without updating the other basic
primal values. Reconstruction was then compared with those stale values, so a
supported delete/reconcile could classify the expected displacement as
numerical drift and set sticky verification.
The repair in `9d69becb125e` applies the G2 primal exchange update before
factor update or refactor fallback; it does not clear sticky state or relax
the drift checks. The baseline reproducer reported false drift 0.5. The
final exact-data test produced zero clean drift and residual, and a retained
basic-value perturbation of 0.125 produced measured drift 0.125 with zero
post-reconstruction residual. Thus the error path remained live.

A fresh Release build of the actual repair source, with `PIN_NODE_LAPACK=ON`,
`FAST_BUILD=ON` and `HIPO=OFF`, passed the three focused PIN units and all
166 registered `hbs` tests. Four ordinary LP/MIP comparisons and seven
bilevel `lp-lp`/`mip-lp` base/candidate/native comparisons were Optimal and
matched at relative `1e-7`, absolute `1e-6`; the known slow general20
`mip-lp` baseline case was excluded after its retained timeout. The frozen
candidate includes the complete patch, build cache, compiler flags, library
hashes and private loader records. Evidence paths in this section are local
paths under the session workspace's `recovery/` directory, not repository
links: `recovery/r85/restore-validation/VALIDATION.md` describes this check.
These checks establish the tested correctness behavior, not a whole-solver
performance win.

**Historical parent-cache diagnosis.** A retained `49c696a6c` + p6 source
composite reproduced the false reconciliation transition on cap6000 seed 1:
control set sticky drift while an independent live-row residual remained
small; the repaired engine did not make that transition and preserved the
residual. Its 20 uninstrumented, CPU-3, 150,000-node runs over seeds 0–4 in
both orders gave fix/control B&B shifted geometric means 0.9456/0.9570
(shifts 1/10). LP work changed, so this is an end-to-end comparison, not a
per-verification cost estimate. The exact historical pA source overlay was
not retained; its binary and wrapper are anchors, not a reconstructed source
baseline. See `recovery/r85/parent-restore/DIAGNOSTIC_RESULT.md` and
`recovery/r85/parent-restore/matched-cap/REPORT.md` in that workspace.

**H-only evidence remains unaccepted.** A same-binary 12-run comparison
of the `50d1142f639f` H-only diagnostic, H off/on, used both orders and the
same private executable and libraries; both modes include shared diagnostic
code and neither is byte-identical to the original BASE. At co-100 seed 1,
the current 10-node prefix matched in both orders: 25,434 LP iterations,
identical reported bounds and 78 cleanup trace records after removing only
solve elapsed nanoseconds; H did not fire. This is a checked prefix, not an
all-tree proof. The older instrumented incumbent event was not reproduced by
the fresh current baseline and remains unresolved context, not a failed
current-prefix test.

For supportcase6 seed 0, both orders reached the 300-second limit with equal
bounds, two nodes and 64,141 LP iterations; H fired once and reduced measured
native cleanup by about 16.2 seconds without an endpoint improvement. For
s250r10 seed 1, both orders had equal final bounds at the 300-second limit;
H fired twice and the on/off counts were 21/9 nodes and 216,635/212,392 LP
iterations. Actual wall time remained about 300.44 seconds for support and
301.42 seconds for s250; more nodes do not establish a useful speedup.
Matching the benchmark's guard context does not establish identical full LP
inputs. A separate live adapter fixture exercised phase-1 refusal and native
fallback; removing only that guard caused the fixture to fail, providing a
live negative control. H reduces native cleanup effort in these checks but remains unaccepted,
with no automatic broader campaign or new tuning justified by these results.
See `recovery/r81/finish-comparison/runs/CRITICAL_REVIEW.md` and
`recovery/r81/guard-diagnostic/validation-removed/WITNESS.json`.

The h80x gap regression was repaired by R88's parent start (section 12:
campaign `19e130bd7`, h80x 0.63 % against 0.84 % on ON-OLD; R88's 10-seed
geomean 0.666 against 0.698 old and 0.868 for the previous tip). The
original all-family 0.5x native replay goal is a programme goal, not
measured at the tip. R96 (R91 S1/S8) bounds the cache and the kept states
by their honest bytes (each checkpoint, factor epoch and LP table once),
releases kept states no node names any more, and charges the total to
`mip_max_tree_memory` (pin_node_lp.md, parent start); ordinary-MIP
layout/memory costs and `estimatedBytes` calibration remain open.

## Queue estimate: backing-capacity audit (2026-11-08)

The existing `estimatedBytes()` is a deterministic linked-content proxy:
`72 * linked_domain_changes + (sizeof(OpenNode) + 48) * linked_nodes`.
Linked nodes include suboptimal nodes and exclude free slots. A finite
`mip_max_tree_memory` checks this estimate after division by 1,048,576
(MiB); the default is infinite. This describes current stopping behavior,
not a strict queue-allocation or process-memory cap.

A queue-only diagnostic at `a93aead8e` enumerated unique vector backing
capacities in four deterministic 64-column profiles, each repeated twice.
On that ABI `sizeof(OpenNode)` was 144: five linked nodes with no domain
changes had estimate 960 bytes but node backing capacity 1,152 bytes above
the empty-column baseline. After pruning all nodes, the estimate was zero
while queue-owned backing buffers remained. Requested backing capacity here
means `capacity * sizeof(element)`, not a measured malloc request, allocator
usable size, arena footprint or RSS. Clear returned queue backing capacity to
the fresh empty-column baseline; it did not establish that memory returned to
the operating system. See local session-workspace evidence
`recovery/estimated-bytes/diagnostic/REPORT.md` and
`recovery/estimated-bytes/diagnostic/REVIEW.md`.

No 72/+48 coefficient or default was changed. Merely changing those linked
content coefficients cannot represent retained capacity when there are zero
linked nodes. A future recalibration must first distinguish an empirical
prediction of the existing logical-content budget from a policy that accounts
for queue-owned capacity; they have different finite-limit behavior. This
small experiment does not calibrate a real-workload predictor or select a new
memory-limit contract.
The existing CLNS accounting remains in the reported B&B remainder.
