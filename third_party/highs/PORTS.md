# Upstream ports

Beers is a hard fork of HiGHS 1.15.1 since 2026-11-30 (owner decision). Upstream
releases are no longer merged. An upstream change that Beers wants is ported on its own: one
upstream pull request (or one tightly coupled group) per Beers pull request, each with its own
measurement. Ports of HiGHS 1.16 land on the collection branch `feat/upstream-1.16-ports`
through their own pull requests, and reach `develop` together after an acceptance
campaign.

Ports are rewritten against the fork's sources, not cherry-picked, so git cannot tell which
upstream changes were looked at or why one was left out. This file records that.
[`VENDORED.md`](VENDORED.md) describes the fork's base and its own changes.

## Examined range

| | |
|---|---|
| **Base** | `04024d701`, ERGO-Code/HiGHS v1.15.1 (merge of upstream #3127) |
| **Examined up to** | `v1.16.0` (`f3f113d230`, merge of upstream #3608), examined 2026-11-30 |
| **After v1.16.0** | not examined; single pull requests from after it are ported on their own and have rows below (#3719 with #3811, whose files are those of `v1.16.1`; #3687, #3714, #3729 (its IPX and BASICLU parts), #3772, #3786, #3819 and #3840, which are in `v1.16.1`; #3838, #3883, #3889 and #3985, which are in no release yet) |

Pull requests from after v1.16.0 that a measurement on the curated 434 settled, with their
follow-ups, have rows below as well: #3640, #3698, #3716 and #3812, which are in `v1.16.1`;
#3807, #3854, #3861, #3895, #3974 and #3984, which are in no release yet. Unless a row says
otherwise, those measurements are seed 0, `-j 1`, `-t 300`.

To triage a later upstream release, fetch its tag and list what is new since the examined
commit:

```bash
git log --oneline --merges v1.16.0..<new tag>   # upstream's merged pull requests
git diff M^1 M                                  # one pull request, M = its merge commit
```

The 1.16 range has 267 merged pull requests (`git log --merges v1.15.1..v1.16.0`); upstream's
`master` only records four commits for it, so use `--merges`, not `--first-parent`. Then add
one row per pull request below and move the "Examined up to" line.

## Status values

| Status | Meaning |
|---|---|
| `ported` | Ported; in this branch |
| `port` | Worth porting; not started |
| `open` | Needs a measurement before deciding |
| `present` | `develop` already has the change or its own fix of the same defect |
| `not applicable` | Changes code the fork replaced or does not build, or code that only exists in 1.16 |
| `skip` | No benefit for Beers |

"Bug on develop" says, for bug fixes, whether the defect exists on `develop` (checked by reading
`develop`'s code at the time of the survey). "Pairless" means models without complementarity
pairs: plain MIPs, bilevel models whose pairs presolve removes, and sub-MIPs; upstream's
heuristics, symmetry handling and several presolve rules run only there.

## Open items of the ports branch

Measured effects of the ports as a whole that are not decided yet. Figures are 10-seed shifted geometric means of
the total time against develop, `-t 300 -j 1`.

- **general30-20-10-20-20-7 under mip-lp** is 4.35x develop on 10 seeds. The MIP presolve uses the tree's
  bound range, derives the pair primals' and pair duals' bounds, and its follow-on reductions change the first tree:
  it finds a 5-unit incumbent instead of a 3-unit one, and the root CLNS reaches the optimum only from the 3-unit
  point. With that point as a start, or with the optimal cutoff, the tree has develop's size. The generalized
  interdiction family is 1.087 with it and 0.997 without it, and solves 148 of 170 against develop's 154 (the alternative below: 157).
  The solve deficit is not this instance (10 of 10 in every arm) but general20-30-20-20-20-8 (1 of 10 against
  develop's 7) and general30-30-30-20-20-5 (1 against 2), both at the time limit with the gap at 0.03-0.09 %; with
  the optimal cutoff from the start both solve in 0.43M-0.49M nodes, no more than with that alternative (0.41M-0.77M), so the
  deficit is when the optimum is found, not the bound. Knapsack interdiction 0.948, 196 against 195 solved. The
  alternative that keeps
  the NaN range of HiGHS 1.15.1 inside presolve and propagates the strong-duality box separately is in
  `beers/docs/measured_negatives.md`.
- **lseu-0.900000 under mip-lp**, measured with the NaN range inside presolve and the strong-duality box propagated
  separately (that alternative), is 1.16x develop on 30 seeds (95 % interval [0.90, 1.50], 29 vs 30 solved; on
  10 seeds 1.6x, one seed at the time limit). The tree changes at the tiny-coefficients merge (#3507 with #3223) and
  again at the cut and domain validity merge (#3525 among others), while each tiny-coefficients commit alone keeps
  develop's tree; without the #3525 port it is 1.27x on 10 seeds. Within seed noise on 30 seeds; not pursued
  further.
- **weish11.dat-50 under mip-lp**, measured on the same build as lseu-0.900000 above, is 1.29x develop on 30 seeds
  ([0.86, 2.05], 30 vs 30 solved; median nodes 77k against 59k, third quartile 357k against 128k): more slow seeds
  than develop, within the interval. With the presolve-derived bounds it is 1.71x on 10 seeds, the same as with the
  separate propagation (the multidimensional-knapsack family 1.045 against 1.044). Not diagnosed further.
- **interKP-500-100-3-1 under the literature preset** is 2.06x develop: the derived upper bounds of the pair primals
  (#3525) move the root LP vertex (534 instead of 563 iterations at the same value), and the tree finds its optimum
  later on six of ten seeds. Leaving those bounds out of the LP gives 1.09x on this instance, but costs the
  knapsack-interdiction trees under lp-lp, and the interKP family under literature is 0.984 with them in against
  0.995 without.

## Pull requests, one row each

Every `port`, `open`, `present` and bug-fix row is listed here. Areas: `presolve`, `postsolve`,
`domain` (bound propagation, conflicts, cliques, implications), `cuts`, `search`, `heuristics`,
`simplex` (the HiGHS simplex, used only under `bilevel_simplex_solver=highs` and the
literature preset), `factor` (`HFactor`), `ipx`, `lp` (LP and model infrastructure),
`scheduler`, `util` (`HighsCDouble` and other arithmetic helpers).

| Upstream | Area | What it does | Bug on develop | Status | Fork PR | Reason |
|---|---|---|---|---|---|---|
| #2962 | presolve | New rule: remove a zero-cost continuous singleton column from a ranged row; dual fixing fixes a column without locks in one direction at an infinite bound only when its cost is beyond the dual feasibility tolerance | yes (dual fixing) | skip (rule) / ported (dual fixing) | #735 (dual fixing) | Rule: sound under pairs only for a column that is no pair member in a row that is no pair row. On curated-espresso (seed 0, end of the first MIP presolve) that is 13,054 columns in 21 instances under mip-lp, all slacks of equations, and 7,332 in 19 under lp-lp, all but lectsched-5-obj's 4,192 slacks of equations; the other candidates (4,676,799 under lp-lp and 4,650,438 under mip-lp in all) are pair members, mostly stationarity duals, or lie in pair rows. In the root LP presolve, which has no pairs, it reaches 208k columns in 100-104 instances, 96-98 % slacks of equations. An equation with a bounded slack is the same polyhedron as the ranged row, so the rule adds no strength; upstream's author measured no gain. Dual fixing: a zero-cost column was fixed at an infinite bound, and presolve reported a bounded model unbounded or infeasible. The fork already refused that fix under pairs; the forcing-column rule removes such a column first, so only a run with that rule off (`presolve_rule_off`) reaches it. Test: `beers_unit_presolve_wrong_results` |
| #3135 | search | Keep a feasible MIP start when presolve declares the model infeasible | yes | ported | #228 | Beers passes MIP starts (KKT MIP, PADM blocks); about 40 lines in heavily patched files |
| #3139 | presolve | Singleton-list loops cannot run past a shrinking list | no | present | | Already on develop (#166) |
| #3149 | domain | Conflict analysis keeps a bound in an explanation unless the explanation stays valid without it; extended precision in several sums | yes | ported | #218 | Invalid conflicts can cut off optimal solutions, on every model; about 60 lines of the diff matter |
| #3162 | lp | Quotes in an option error message | yes | skip | | Message text only |
| #3169 | lp | Drop tiny values before the duplicate-entry test of an input matrix | yes | skip | | User-supplied matrices only |
| #3177 | cuts | Cut transformation stops using a variable bound that was just found redundant | yes | ported | #225 | Invalid cuts possible on any model with variable bounds; about 10 lines |
| #3179 | cuts | Path-aggregation cuts use the same bound substitution for a column in every aggregated row | yes | ported | #225 | Invalid path cuts possible; about 60 lines, the fork only renamed APIs there |
| #3181 | heuristics | Repair LP retries without presolve after a solve error | yes | ported | #735 | The fork's repair LP (`runCertificationRepair`) is a rewrite: a held LP re-solved warm, a cold redo under a tick cap. Its cold solve that ends in an error (of the solve, its presolve or its postsolve) is solved once more without presolve, on the same routed LP. The row values in compensated arithmetic were already recomputed for models with pairs; they now are for every model |
| #3182 | domain | Symmetry detection rolls back its search state when a refinement aborts | yes | ported | #228 | Corrupted state or crash in symmetry detection (pairless); 12 lines |
| #3184 | domain | Activity contributions (coefficient times bound) in double-double precision during propagation | yes | ported | #231 | Rounded products on bounds near 4e18 left errors of hundreds in recomputed activities, and propagation cut off the optimum of upstream's large-int-bounds model (Optimal 1499 instead of 9). Measured on the ports branch: inter-fire trees identical, lp-lp 0.963 and mip-lp 1.000 with 8 and 12 of the runs' trees changed (3 seeds). An earlier measurement on develop had shown mip-lp 1.15 on the instances whose trees change |
| #3185 | ipx | IPX honours the time limit while building its first basis and in LU factorisation | yes | ported | #228 | IPX runs the analytic centre and the root race; clean apply |
| #3186 | lp | Scale the objective offset with user cost/bound scaling | yes | skip | | Beers does not use user scaling |
| #3192 | search | Parallel MIP redesign; in `backtrackPlunge`, no longer postpone the deepest ancestor's sibling | | ported | #206, #235 | Only the plunge hunk, for solves that never had pairs: inter-fire branch-and-bound time 0.906 of develop; the worker redesign is replaced by the fork's tree |
| #3196 | domain | Conflict analysis stops at the end of a bound-change chain instead of reading position -1 | yes | ported | #218 | Out-of-bounds read or hang; about 40 lines |
| #3202 | lp | Record solve time in run data when presolve does nothing | yes | skip | | Reporting only |
| #3208 | lp | Run data and dispatch when presolve is off | yes | skip | | Reporting; the fork rewrote the dispatch |
| #3209 | domain | Keep probing implications across restarts | | skip | | Probing in restart presolves is 0.50 % of the time on the curated 434 under mip-lp and 3.87 % on xuLarge (69 % of its restart presolve), but the change keeps implication values, not probing work: `rebuild()` still clears `hasProbed`, so a restart probes every binary again. On xuLarge, generalized interdiction and bmilplib the store holds no implication when a restart starts. Skipping the restart probing altogether is time-neutral on xuLarge (0.999) and loses neos-2746589-doon (179 s to the time limit). About 400 lines |
| #3212 | presolve | Two new techniques: dual fixing inside probing, generalised dual fixing | | skip | | Merged upstream into a side branch: its dual fixing inside probing reached the release as #3244 (see there); the generalised dual fixing is in no release |
| #3213 | search | Strong-branching budget divided by four until the third restart | | ported | #215 | Measured on develop: inter-fire branch-and-bound time 0.965 (15 instances, 3 seeds), lp-lp trees unchanged, mip-lp one tree of 55 changes (mod010, mixed over seeds); 1 line |
| #3220 | domain | Fix the last free member of an equality clique before removing the clique | yes | ported | #225 | Wrong-result bug (the equality is lost) on every model with binary equality rows; about 15 lines |
| #3223 | cuts | Drop tiny coefficients from dual proofs and cuts only when coefficient times bound is negligible; double-double in clique extraction and propagation | yes | ported | #219 | Invalid proofs and cuts on columns with huge bounds, which KKT reformulations have; about 80 lines, port with #3507 |
| #3224 | presolve | Floor three scaled presolve tolerances at machine epsilon | yes | ported | #227 | Zero tolerances on huge coefficients; 8 lines |
| #3226 | simplex | Cost perturbation of a zero-cost LP when output is off | yes | skip | | Every HiGHS simplex solve in Beers runs with output off, so the inconsistency never shows; measured on its own branch: literature preset neutral, 30 instances with `bilevel_simplex_solver=highs` 1.044 slower and one solve lost |
| #3228 | search | Worker destructor out of the header (Xcode 26.6) | yes | ported | #228 | Build fix for macOS; 6 lines |
| #3232 | presolve | Re-check single-equation dual fixing when a column of the row changes | yes | skip | | Under pairs the single-equation extension never runs (lock-based dual fixing only), and under pairs a form whose moved columns lie outside every pair and pair row finds 0 equations on curated-espresso (seed 0, both modes); in the pairless root LP presolve it finds 7 in one instance, none of them flagged as checked: no checked equation is left fixable at the end of the first MIP presolve or of the root LP presolve. The rule reaches the LP presolve of every root LP and the presolve of pairless MIPs, where every column change walks the column: alone it takes the MIP presolve of bab2 from 4 s to 50 s with identical reductions. With upstream's remedy #3860 (after v1.16.0, in no release yet), which marks the changed columns lazily, the root LP presolve is still 31x slower on bab2_0_100 (0.99 s to 31.1 s) and 10x on n3seq24_0_100 (1.40 s to 13.9 s), with 0 extra fixings on the 5 instances timed: the long stationarity equations re-arm long columns over and over |
| #3234 | presolve | Inequality strengthening in extended precision | yes | ported | #226 | Wrong optimum upstream; same code on develop |
| #3237 | heuristics | RENS/RINS retry checks limits in parallel workers | no | not applicable | | Needs upstream's worker loop (#3124) |
| #3241 | domain | Reduced-cost lurking bounds without stalls or overflow on huge integer bounds | yes | ported | #225 | Port with #3474 and #3481 as the 1.16 function; file untouched by the fork |
| #3244 | presolve | Dual fixing embedded in presolve probing (includes #3212) | | skip | | Sound under pairs only for columns in no pair and no pair row (the exemption of the lock-based dual fixing), with the capacity guard, and only if the implications it derives, which are optimality-valid only, stay out of the clique table and the implication store. Under that gate a one-step probe without propagation would fix, inside the probe only, on curated-espresso (seed 0, end of the first MIP presolve), 15,696 columns in 59 mip-lp instances (7,200 of them the exact strong-duality product columns of the 20 interKP instances, 200-500 each, whose values in the probe the McCormick rows already force; leader set-partitioning blocks: air04-0.100000 1,211, neos-950242 1,056 in each variant) and 430 in 7 lp-lp instances (inter-fire); pair members 0. About 900 lines into `VariableDomain` and the implication store; upstream measured 1.5 % time on MIPLIB |
| #3248 | postsolve | Negate row duals too after postsolve of a maximisation LP | yes | ported | #226 | Wrong row duals after postsolve of a max LP |
| #3250 | presolve | Parallel-row detection never lets a cut absorb a model row | no | not applicable | | Needs 1.16's appended-row layout; on develop cuts are always the last rows |
| #3252 | lp | Option error messages | yes | skip | | Message text only |
| #3255 | presolve | Fourier-Motzkin elimination of continuous columns | | skip | | Sound under pairs only for a column that is no pair member and lies in no pair row: on curated-espresso (seed 0, end of the first MIP presolve) 3,364 columns in 7 lp-lp instances (satellites, neos8, lectsched-5-obj) and 31 in 3 mip-lp instances, at most 3 % of an instance's columns. A projection adds no LP strength; a large port with its own postsolve step |
| #3260 | presolve | Simple-probing substitutions use the implied bounds that justified them | yes | ported | #226 | Invalid substitutions in MIP presolve |
| #3261 | presolve | Skip a parallel-column merge that postsolve refuses | yes | ported | #227 | The merge happens unrecorded unless debug reporting is on; 5 lines |
| #3264 | presolve | Aggregate variable-bound rows whose binaries form a clique | | skip | | Sound under pairs when no origin row is a pair row: on curated-espresso (seed 0, end of the first MIP presolve) 122 groups in 4 mip-lp instances (ex10_50_50 79, neos-2746589-doon 38), none under lp-lp. On pair rows the removed rows' duals lose their pairs; an exact form would rebuild the KKT dual side (531 groups in 5 mip-lp instances) |
| #3267 | cuts | Reject cut rows and explanations with activity above 2^52 | yes | ported | #225 | Only at huge magnitudes; about 15 lines |
| #3268 | presolve | Substituting an integer column by an implied-integer one makes the latter integer | yes | ported | #226 | Lost integrality; develop guards only the doubleton path |
| #3269 | heuristics | Feasibility jump stops instead of using an invalid index | yes | ported | #228 | Crash in release builds (pairless); port with #3310 |
| #3270 | presolve | Reset row-dual implied bounds when an inequality becomes an equation | yes | ported | #227 | Missed unboundedness in LP presolve (pairless); port the core, about 20 lines |
| #3272 | presolve | Round integer bounds and check trivial infeasibility before presolve | no | present | | Core fix on develop (#166); the reduced-to-empty status guard is an optional follow-up |
| #3275 | domain | No objective explanation when two or more contributions are infinite | yes | ported | #218 | Invalid conflicts in release builds; 3 lines |
| #3276 | presolve | Tighten to implied bounds before rounding when a column becomes implied integer | yes | ported | #226 | Wrong result upstream |
| #3284 | ipx | Keep HiPO's status if IPX refinement fails | | not applicable | | Beers has no HiPO |
| #3285 | presolve | Dominated columns ignore infinite bounds; duplicate-column postsolve rounds integers the right way | yes | ported | #226 | Wrong bounds and wrong postsolved values; port with #3290 |
| #3286 | presolve | Stronger clique extraction from rows | | ported | #732 (part), #742 (part) | #732: `scaleStoredRow` negates the explicit row-dual bounds on a negative scale (the two `copysign` lines), which the activity rebuild of #3883 needs. #742: of the normalisation of all-binary rows before the first probing pass, only the negation of rows `-x - y - ... >= -1`, in the top-level solve of a model without pairs: clique extraction records a row as the origin of its clique only as `x + y + ... <= 1`, and clique merging deletes only origin rows. Not ported: scaling, side rounding, fixings and equations, because on the curated 434 (seed 0, both modes) every row the full normalisation rewrites under this gate is only negated; the negation of rows with complemented binaries, which are no origin rows in either form; complemented rows as origin rows. The rule reaches one instance of the 434: sorrell3_50_50 under mip-lp is solved in 106 to 318 s depending on seed and machine, against the 300 s limit on seeds 0-3 without it. Models with pairs are excluded: on the 18 `_50_50` instances with pairs where the full form rewrites rows under mip-lp it only negates them, gains no solve, and neos-3216931-puriri loses 2 of 4. Sub-MIPs are excluded: the full form changed no solve, node count or time there |
| #3290 | presolve | Dominated-column analysis returns after fixing the column | yes | ported | #226 | Double fixing corrupts presolve |
| #3291 | lp | C API errors when no solution or basis exists | yes | skip | | C API only |
| #3306 | postsolve | Thread-safe aliases in zero-cost-singleton undo | | not applicable | | Code from #2962 |
| #3310 | heuristics | Feasibility jump: objective sign, ranges for negative coefficients, equality bounds | yes | ported | #228 | Feasibility jump pushed the objective the wrong way (pairless); about 30 lines |
| #3312 | domain | Keep the clique table consistent through presolve | | skip | | With its follow-ups #3698, #3716 and #3861. Rebuilding the clique table after presolve loses 2.0 % of the cliques (3.7M of 189M) and 1,202 equality flags on the curated 434 under mip-lp, an upper bound for what the series keeps (deleted columns are counted too); the interdiction families lose at most 16 cliques (knapsack interdiction 16, generalized interdiction and OR none), bmilplib 25k (11.3 %), xuLarge 2.1 %, and neither bmilplib nor xuLarge loses an equality clique. Clique-table time is 0.45 % of the mip-lp time (xuLarge 0.36 %). Large overlap with fork patches |
| #3313 | postsolve | Dual value and basis status of a removed duplicate row: the dual multiplied by the row scale, the row nonbasic at the side that did the tightening | yes | ported | #226 | Used by the reduce/expand route of Beers LP; about 25 lines |
| #3318 | presolve | Implied-bound bookkeeping on coefficient changes | no | not applicable | | Fixes code from #3270 and #3286; the part of #3286 it corrects, the coefficient rewrite, is not ported |
| #3319 | ipx | IPX with free rows: mapped slack indices, no read past the end | yes | ported | #228 | Wrong model handed to IPX; 3 lines |
| #3320 | domain | Round new bounds of integer columns | yes | ported | #225 | Fractional integer bounds; about 6 lines in a hot function |
| #3324 | postsolve | Sparsify records original row indices for dual postsolve | yes | skip | | Only LPs solved by IPM without crossover or by PDLP, which Beers never postsolves |
| #3325 | qp | Convex QPs no longer reported non-convex | yes | skip | | Beers has no QP solver |
| #3327 | domain | Hash tree `findCommonInLeaf` misses common elements | no | present | | Backported on develop |
| #3332 | presolve | Clear implied row-dual bounds when a column bound changes | yes | ported | #226, #247 | Wrong optimum upstream (pairless); about 60 lines. It moves the satellites twins' value onto the follower in the root LP; #241 and #247 run Completion, DVS and PADM again from the leader-lifted point |
| #3336 | search | Cap a dive at 10000 nodes; faster reduction of long domain stacks | | skip | | A dive is one root-to-leaf path, bounded by the pair count plus the integer branchings, and the time limit is checked at every node; the plunge stops at 100 nodes and the depth-first heuristics at 1000. Curated-espresso, both modes, seed 0, `-t 120`: 5.2M dives in the main trees, one over 1000 nodes (nexp-150-20-8-5_0_100 under lp-lp, 5,484 nodes, a pure-pair model with 21,095 pairs; still its longest at 1200 s), none over 10000. A finite serial node limit in the fork's driver also switches off the plunge's heuristics and restart vote, so a cap belongs on the dive's own limit. The stack part is superseded by the fork's reduction (per-entry flags in `VariableDomain`) |
| #3342 | presolve | No dual fixing when an LP needs primal-dual postsolve | yes | skip | | Path Beers never takes |
| #3343 | io | LP reader rejects some invalid files | yes | skip | | Beers reads MPS only |
| #3348 | presolve | No dominated-column rule when an LP needs basis postsolve | yes (clean-up pivots only) | skip | | A column the rule fixes is postsolved nonbasic with a reduced cost of possibly the wrong sign: the basis count stays right, the basis is dual infeasible. Every Beers LP presolve asks for basis postsolve: the request is dropped only for an IPM solve without crossover, and the only such solve, the analytic centre, runs with presolve off. Every postsolved basis starts a simplex on the original LP (the cold route's clean-up, the HiGHS object's clean-up simplex), so the defect costs clean-up pivots, never an answer. Curated-espresso, both modes, seed 0, `-t 120`: the rule fixes 0.97M (lp-lp) and 1.22M (mip-lp) columns in 315 of 581 and 600 of 4,168 LP presolves; 2 of 478 and 12 of 2,489 postsolved bases need clean-up pivots (34 and 1,185); no postsolved basis is inconsistent. With the rule off, clean-up pivots fall to 1 and 1,060, reduced-LP pivots rise 4.6 % and 4.0 %, and 24 and 29 root LPs end on another vertex |
| #3349 | cuts | 64-bit hash in the cut-pool duplicate check | no | skip | | 64-bit builds only |
| #3350 | lp | Basis consistency check after LP postsolve | yes | ported (the check) | #735 | Beers postsolves a basis in the solver object's own presolved solve (`Highs::runPostsolve`): the cold route's declines, the IPX lane of the root LP race, auxiliary LPs the routes do not take, and every presolved LP under `bilevel_simplex_solver=highs`. A postsolved basis with the wrong number of basic variables was installed as valid; in the HiGHS simplex that corrupts the heap (upstream issue #3323, whose postsolve cause #3313 is ported). It is now a postsolve error, which also drops the simplex data of the presolved LP, as Beers's routes already refuse an inconsistent exact basis. The rest of the pull request (effective-cost logging and its tests) is not ported. No Beers model is known that reaches it |
| #3351 | simplex | Log string for the "excessive primal value" rebuild | yes | skip | | Debug builds of the HiGHS simplex only |
| #3352 | factor | Minimum pivot of a column is at least the absolute pivot tolerance | yes | ported | #220 | False rank deficiency in `HFactor` (presolve, basis repair, HiGHS simplex); port with #3354 |
| #3353 | simplex | Clear the free-variable list when the HiGHS simplex enters dual phase 1 | yes | ported | #220 | Stale list; 3 lines; changes the literature arm |
| #3354 | factor | Companion of #3352 in `colFixMax` and the `zeroCol` assert | yes | ported | #220 | With #3352, about 15 lines |
| #3357 | domain | With symmetry, keep redundant branching changes as reasons | yes | ported | #734 | Pairless only: symmetry detection is off on every model with pairs. A branching change implied by an earlier local change lost its branching mark on develop (domain test). On the six instances with symmetry under mip-lp (cod105_0_100, seymour-0.1, seymour-0.5, seymour1_0_100, seymour1_50_50, stein45-0.5; orbitopes found on seymour-0.1, seymour-0.5 and stein45-0.5) the trees are identical to develop's at seeds 0, 1 and 2, seymour-0.1 under a node cap. No curated-espresso tree moves: the code differs only when `detectSymmetries` is true, which no pair model reaches |
| #3358 | presolve | Stop the parallel-row scan after a row addition | yes | ported | #227 | Stale row data; runs on pair models; 2 lines, with #3367 |
| #3363 | domain | Build the first relaxation and domain in place | no | not applicable | | Dangling pointer of dual-fix probing (#3244) |
| #3367 | presolve | Re-key the equation set and skip deleted candidates after a row addition | yes | ported | #227 | Port the small fixes (about 30 lines), not the singleton counter |
| #3370 | lp | Feasibility relaxation minimises violation for max models | yes | skip | | Beers never calls it |
| #3371 | domain | Set the solver pointer of dual-fix probing propagation | | not applicable | | Code from #3244 |
| #3375 | lp | Remove `HighsOptions` move constructor that leaves dangling records | yes | ported | #228 | Latent; no caller moves options today |
| #3376 | ipx | HiPO slack values of empty rows | | not applicable | | Beers has no HiPO |
| #3379 | io | LP writer checks the file can be opened | yes | skip | | LP writing only |
| #3380 | io | LP writer handles semi-integer variables | yes | skip | | No semi-variables in Beers |
| #3382 | lp | Matrix assessment independent of entry order | no | not applicable | | Order dependence came with #3169 |
| #3384 | io | Fix a merge mistake in #3379 | no | not applicable | | Repairs 1.16 code |
| #3385 | presolve | A row with an infinite side is not an implied equation | yes | ported | #227 | Assert only in release builds (pairless) |
| #3386 | lp | No partial model change when added data is rejected | yes | skip | | Error path Beers treats as fatal |
| #3390 | io | MPS writer and semi-variables with equal bounds | yes | skip | | No semi-variables |
| #3392 | presolve | Row presolve detects dual infeasibility | yes | ported | #227 | Must be gated off for pair models; about 15 lines |
| #3401 | ipx | IPX detects stalled long steps | yes | ported | #735 | A long step that hardly reduces a residual still above its tolerance, or the complementarity gap, counts as a bad iteration, so IPX ends on an infeasible or unbounded LP and on a stalled gap instead of looping. IPX runs the analytic centre of pairless MIPs (zero costs, no presolve, 200 iterations) and the IPX lane of the root LP race at `-j` of 2 or more. `ipm.cc` is the file of `v1.16.0`, together with the ported #3513 |
| #3404 | presolve | Row-size caps of 1000 in column stuffing and dual-fixing substitution; the substitution returns on a row without an integer column | | ported (the early exit) | #737 | Stuffing reaches the LP presolve of every root LP (the relaxation's LP carries no pairs, so its presolve runs every dual rule), pair models included; the substitution, which is MIP-only, reaches pairless MIPs (sub-MIPs, PADM blocks). The substitution only takes a binary column of the row, so on a row without one (`rowsizeInteger[row] == 0`) it returns before scanning the row; trees are unchanged, and neos-873061, where it shows, is 0.91-0.95 of develop under both modes. The caps and the activity-range test are not ported: they drop reductions and change trees, for 27 s over the curated 434 (stuffing on rows above 1000 nonzeros 0.9 s under mip-lp and 0.4 s under lp-lp; the substitution on such rows 26 s, all in PADM block presolves of instances at the time limit, at most 4.5 % of any instance) |
| #3408 | domain | Analytic-centre fixings use a tighter tolerance, none with presolve off | yes | ported | #228 | Port with #3456 and #3522 |
| #3411 | presolve | Round implied and worst-case integer bounds with a scaled tolerance | yes | ported | #226 | Wrong optimum upstream (pairless) |
| #3421 | lp | Return "unbounded or infeasible" when the follow-up simplex hits a limit | no | present | | The fork fixed the same assert itself |
| #3427 | ipx | IPX gap test without the objective offset | yes | ported | #228 | Early stop on LPs with a large offset; 1 line |
| #3428 | lp | Faster opposite-format matrices; transpose counts non-zeros from the start array | yes | ported | #228 | Port only the one-line latent fix |
| #3430 | lp | Initialise three members read before they are set | yes | ported | #228 | Uninitialised reads; 3 one-word changes |
| #3435 | lp | Ray computation re-solves with simplex under an IPM option | yes | skip | | Beers uses a different ray path |
| #3437 | presolve | Ranged rows can become dual-implied free | | skip | | A strengthening, not a fix: upstream flags a row as newly dual-implied free from the sign of its implied row dual; the fork's test asks the implied bound to imply the row's own row-dual bound, which a ranged row (both infinite) never does, so a ranged row reaches the aggregator only through the initial candidate list or the singleton-column path. Curated-espresso, both modes, seed 0, `-t 120`: the upstream test admits a row the fork's does not on 2 of 155 instances (ic97_potential_0_100, lectsched-5-obj_0_100) and adds a substitution only in lectsched-5-obj under mip-lp (4 columns in the root LP presolve, root value unchanged; seeds 0-3 1.23x slower, a tree lottery). Under pairs the aggregator's pivot gate drops the new candidates. Sound where it acts: no dual value of a presolved LP is used without a solve of the original LP |
| #3439 | domain | Conflict-pool sync of an empty last conflict reads past the end | yes | ported | #218 | Used by the parallel tree at two or more threads; 1 line |
| #3442 | presolve | Initial sweep does not take an address past the matrix end | no | not applicable | | Initial sweep is 1.16 code (#3300) |
| #3443 | domain | Conflict frontier keeps the stronger of two bounds | yes | ported | #218 | Invalid conflict, wrong optimum upstream; about 30 lines |
| #3445 | heuristics | Node limit of 1000 in the RENS/RINS depth-first search | yes | ported | #735 | A work limit: the search could run to the time limit on wide general-integer models. Stock RENS and RINS run on pairless models, on models with the exact strong-duality rows (pairs included) and in their sub-MIPs; the heuristic ledger prices a call afterwards and caps only the sub-MIPs' LP iterations, not this search. Upstream's follow-up #3970 (in a sub-MIP with an improving solution, recurse instead of searching depth-first when the fixing rate is 0.6 or more) is not ported: a search-policy change tuned on one upstream instance, not a safety net |
| #3448 | ipx | Small HiPO fixes | | not applicable | | Beers has no HiPO |
| #3450 | pdlp | cuPDLP-C uses the remaining time limit | yes | skip | | Beers has no PDLP |
| #3456 | domain | Analytic-centre fixings only from a centred IPX point | yes | ported | #228 | Fixings at an uncentred point gave wrong optima upstream; applies to pair models; with #3408 and #3522 |
| #3458 | qp | QP factor resize for row-less QPs | yes | skip | | Beers has no QP solver |
| #3468 | presolve | Coefficient strengthening keeps small terms instead of dropping them | yes | ported | #226 | Invalid coefficient, wrong optimum upstream; runs on non-pair rows of pair models; about 45 lines |
| #3469 | pdlp | HiPDLP handles maximisation | yes | skip | | Beers has no PDLP |
| #3472 | presolve | Dominated-column row check without the shared buffer a fix can overwrite | yes | ported | #227 | Memory-safety bug (pairless); about 15 lines |
| #3474 | domain | Sanitizer fixes, including lurking-bound arithmetic | yes | ported | #225 | Only the reduced-cost part, with #3241 |
| #3475 | scheduler | Binary semaphore acquire ordering | yes | ported | #228 | Data race on ARM (macOS); 8 lines |
| #3481 | domain | Lurking-bound computation robust to huge bounds | yes | ported | #225 | With #3241 |
| #3492 | search | User and heuristic solutions compared in the presolved objective space | yes | ported | #228 | Improving KKT-heuristic seeds can be rejected with an offset or a max model; about 5 lines |
| #3498 | presolve | Zero-cost-singleton rule off when dual postsolve may be needed | no | not applicable | | Code from #2962's rule and 1.16's rule gating |
| #3504 | io | Truncated solution file returns an error | yes | skip | | Beers reads no solution files |
| #3505 | search | Debug-solution prune check accepts ties with the cutoff | yes | ported | #735 | Debug builds only. The fork's `DebugSolution::nodePruned` takes the cutoff at the search's prune sites, the complementarity-branching and lambda-probe prune sites included; the propagation sites in the domain keep no cutoff, as upstream. The re-derivation of the debug solution in the presolved space moves before the first propagation of `runSetup` |
| #3507 | cuts | Keep small terms on big domains in the LP aggregator | yes | ported | #219 | With #3223 |
| #3513 | ipx | IPX does not claim infeasible or unbounded while residuals are small | yes | ported | #228 | False claims; port the IPX parts only (about 90 lines), not the global objective precision change |
| #3515 | simplex | Debug-level gate on a simplex check | no | present | | The fork has its own gate |
| #3520 | presolve | Parallel-row merge keeps a slightly ranged row | yes | ported | #227 | Runs on pair models; 2 lines |
| #3521 | search | Primal-dual integral bounded by the solve time | no | skip | | Reporting only |
| #3522 | domain | Analytic centre always by IPX | yes | ported | #228 | Only with `mip_ipm_solver=hipo`; with #3456 |
| #3523 | search | MIP-start objective taken from the presolved incumbent | yes | ported | #228 | Upper bound can be set below the incumbent's value; about 40 lines |
| #3525 | domain | Bound range of a column with an infinite bound is not NaN | yes | ported | #225, #247 | Rows that could bound free duals are not propagated; changes pair-model trees. #247: in the LP of a pair model, pair duals and continuous columns outside every pair keep their model-infinite sides (pair primals keep the derived bounds). #274: the MIP presolve uses the same range as the tree |
| #3529 | presolve | 64-bit signatures and a tighter filter in enumeration presolve | | skip | | Enumeration is 2.22 % of the time on the curated 434 under mip-lp, but 90-99 % of it is the clique table's `extractCliques`, which enumeration calls first; `removeSimilarRows`, the part the change speeds up, takes 2.1 s in a 60 s run of the 252 instances with enumeration (0.04 %), at most 0.25 s (neos8) |
| #3535 | domain | Symmetry detection stops at the time limit | no | present | | The fork has its own stop check |
| #3540 | domain | Removing one of two identical two-cliques keeps the other's edge | yes | ported | #225 | Lost implications; about 60 lines |
| #3548 | presolve | Initial sweep adds an empty column's cost to the offset | no | not applicable | | Initial sweep is 1.16 code (#3300) |
| #3554 | presolve | Precision order in the column-stuffing test | yes | ported | #227 | Pairless; 2 lines |
| #3556 | lp | MIP-start completion does not fix integers outside their bounds | yes | ported | #228 | Port the 2-line check, also in the fork's copy in `beers/padm` |
| #3562 | presolve | Tighten bounds from variable bounds before aggregating implications | no | not applicable | | Code from #3264 |
| #3566 | presolve | Doubleton-equation loop continues from a copy of the key | yes | ported | #227 | Iterator used after erase; 4 lines |
| #3571 | domain | Conflict watch lists: set the list head when the list is empty | yes | ported | #216 | On develop no conflict is ever watched, so stored conflicts propagate only when added; 7 lines. Measured on develop: inter-fire time 0.998 (every tree changes), pair models' trees unchanged except three mip-lp cells that lose all pairs at a restart |
| #3574 | cuts | Cut pool age limit 0 writes past the histogram | yes | ported | #225 | 2 lines |
| #3575 | domain | Consistent rounding in redundancy and infeasibility tests | yes | ported | #734 | Row sides are compared with activities in double-double, the difference formed before the tolerance: at a side of 1e10 develop called a row redundant that its maximal activity passed by 1.9e-6 and did not propagate it (domain test). On curated-espresso (5000-node cap, both relaxations) the old and new forms never disagree (3.5e9 marking, 5.8e8 propagation and 5.1e6 redundancy tests), so the trees do not move. `isRedundantRow` keeps the model's sides: it runs only on presolve's global domain, which holds no row pins, and must agree with the probing lift's value, which reads the model's sides. With the port the activity updates test infeasibility and queue rows against the node-local row bounds, as propagation does: row-active branching pins a follower row's lower side, and develop, reading the model's side, neither found such a row infeasible nor propagated it again when its maximal activity fell. The conflict explanations keep the model's sides; conflict analysis runs only on solves without row bound changes, where the two agree. That moves trees on pair models only (curated-espresso, -t 300: lp-lp 31 of 141 solved, node ratio 0.999; mip-lp 38 of 89, 0.992; no objective disagreement) |
| #3576 | lp | Inward integer rounding asserts allow the tolerance | yes | ported | #228 | Debug builds; 2 lines |
| #3578 | presolve | Row-wise matrix may keep small values | no | not applicable | | The assert came with #3372 |
| #3580 | postsolve | Duplicate-column basis postsolve warns instead of `assert(111 == 679)` | yes | ported | #227 | Aborts assert builds; 4 lines |
| #3591 | cuts | Machine-scheduling separator merges coefficients | | not applicable | | Separator from #2990 |
| #3592 | ipx | HiPO log output | | not applicable | | Beers has no HiPO |
| #3596 | presolve | Variable-bound cliques only for sides with an origin row | no | not applicable | | Code from #3264 |
| #3640 | domain | Clique partition with fewer neighbourhood queries | | skip | | Clique-table work outside the variable-bound loop of `extractCliques` (merging, partition, separation) is 0.45 % of the time on the curated 434 under mip-lp (MIPLIB-pure 1.18 %, xuLarge 0.36 %, the bilevel families at most 0.04 %). A faster clique table would not let PADM blocks probe again: with probing and enumeration on in the blocks, xuLarge is 1.17x slower and solves 10 instead of 12, bmilplib 1.53x, almost all of it probing and the variable-bound loop, which neither this change nor #3861 touches |
| #3687 | util | The division of `HighsCDouble` renormalises both operands; the time check of inequality strengthening runs every 100 rows | yes | ported | #732 | Without renormalisation repeated divisions lose all precision (0.375 / 0.9167 gave -0.097), which made inequality strengthening derive wrong coefficients or loop upstream. The fork renormalised the dividend of strengthening's cover step but not the divisor; that local call is dropped, since the division now renormalises both. `HighsCDouble.h` is the file of `v1.16.1`, recorded in `LATER_RELEASE_FILES` |
| #3698 | presolve | Integer cast when the presolve clique table extends its fixing queue | | not applicable | | Code from #3312 |
| #3714 | presolve | A substitution with scale 0 fixes the column instead of storing zero coefficients | yes | ported | #732 | Follow-up of the ported #3260, whose implied-bound snapshot lets simple probing substitute with scale 0; the zeros made a row's dynamism NaN, a forcing row then fixed columns wrongly (wrong Infeasible) or the column-wise copy crashed. The fork's `substitute` has no row argument and does not delete the column (upstream moved that into `substitute` with #3312): the column leaves every row, and the caller's doubleton-equation postsolve record restores its value. The guard only skips the zero entries, the cost transfer and the integrality upgrade |
| #3716 | presolve | Implied changes from the presolve clique table are collected and applied after a reduction | | skip | | Follow-up of #3312; measured with it |
| #3729 | ipx | Automatic LP solver selection; inside it, IPX's crash basis skips the minimum singular value estimate outside debug output and returns on a repair error, the repair checks the time limit, BASICLU's cancellation mask is unsigned and its flop counters are doubles | yes | ported (IPX and BASICLU parts) | #735 | The estimate has no time check and ran on every crash basis, so a large root LP paid for it in the IPX lane of the root LP race; a repair error was ignored; `(int64_t) 1 << 63` is undefined behaviour; the cumulative flop counts overflowed `lu_int`. The solver selection is not ported (Beers chooses its LP solvers itself), nor the HiPO parts (Beers has no HiPO). Skipping the estimate lowers the IPX work booked into the work account W for every IPX solve that builds a starting basis: the estimate's dense solves count in the LU work that becomes IPX ticks, and W sets the heuristic ledger's allowance. `lu_pivot.c` is the file of `v1.16.1`, recorded in `LATER_RELEASE_FILES` |
| #3772 | presolve | Presolve fixes a column only when its bounds meet: no fixing of a column whose bounds are apart by up to the tolerance in the column-bound check, and no snap of a singleton row's bound onto the other | yes | ported | #734 | Fixing such columns at one bound moves their rows by up to the tolerance each, and the moves add up: develop's presolve declares upstream's issue-3768 model infeasible (optimum 127.1998728), the port alone solves it. On curated-espresso (5000-node cap) the old rules fire on atlanta-ip_0_100 under lp-lp (416 fixings, 855 snaps; its tree stays identical) and on three instances under mip-lp (8 snaps). The upstream pull request's `writeSolution` and log-format changes (`Highs.cpp`, `HighsModelUtils.cpp`, cosmetic) are not ported |
| #3786 | presolve | A relaxed column bound resets the implied bounds of the other columns derived from the affected row side; implied-bound resets run after the activities are updated | yes | ported | #732 | Stale implied column bounds cut off feasible points upstream; the fork relaxes column bounds in the same places (redundant-bound release of column singletons). Ported: the row-side reset in `changeColLower`/`changeColUpper`, the order of the resets in those and in `changeImplCol*`/`changeImplRowDual*`, the loop guards of the reset cascades, the reset of both rows before the row-dual swap of parallel rows, and in `scaleStoredRow` the tiny coefficients removed after the scaling. The fork has no `changeRowLower`/`changeRowUpper` and no `matrixNonZeroChanged` (its `addToMatrix` resets before it changes the activities, which is consistent); `scaleStoredRow` resets the implied column bounds of the row when rounding relaxes a side instead. The reset on a lost implied equation runs only while dual reductions are allowed, the only case in which `checkUpdateColImpliedBounds` derives bounds from an implied equation. No Beers model is known that reaches the defect; upstream's model solves correctly before the fix as well, in its eight sign variants and with wider ranges |
| #3807 | presolve | Knapsack presolve: coefficient tightening, redundant rows and fixings on knapsack rows | | skip | | A dry run of upstream's helper (with #3984) at its call site on the curated 434: no pair row is eligible; the first main presolve under mip-lp changes 286 rows in 10 instances (MIPLIB 6, 2AP 4) and never makes a row redundant or fixes a column; sub-MIP and PADM block presolves change 2,227 rows in 92 instances (knapsack interdiction 29, OR 15), coefficient tightenings only; on knapsack interdiction and OR, sub-MIP presolve and PADM MIP time together are below 1 % of the family time; lp-lp: none. About 1,000 lines |
| #3812 | search | Root separation also counts as stalled when the dual bound moves by less than an absolute amount | | skip | | The new stop trips 6 times in 68,134 root rounds on the curated 434 under mip-lp and once under lp-lp; root separation after a trip takes 2.8 s in all (0.01 %) |
| #3819 | presolve | Probing and enumeration apply clique-table substitutions before they remove fixed columns, and fix the other column of a substitution with one fixed column | yes | ported | #732 | Wrong Infeasible or an infeasible point returned as optimal on small 0-1 models, also in 1.15.1: clique merging deletes rows that rely on a substitution, which was skipped once one of its columns was fixed and removed. Runs on leader binaries under mip-lp and in sub-MIPs. `fixSubstitutedCols` is written without 1.16's `isFixedToVal`; the fork's refusal of substitutions that would delete a pair member stays (clique substitutions are between binaries, which are not pair members). Not ported: the assert that a deleted column extends no clique, which needs #3312's clique-table removal in `markColDeleted` |
| #3838 | domain | The consequences of a fixed binary (cliques, implications) are applied without recursing along the whole chain | yes | ported | #734 | Stack overflow: fixing the head of a chain of 50 000 two-literal cliques, and upstream's issue-3709 model with 20 000 links, crash develop on a 1 MiB stack (about 9 000 nested `changeBound` frames); past a depth of 256 the binaries are queued and applied in a loop |
| #3840 | search | The root enters the node queue with a finite estimate when its LP is not optimal | yes | ported | #734 | An estimate of +inf is the queue's mark of a node in its suboptimal tree, which the root never entered. Upstream's issue-3817 model (its options, 100 s) runs to the time limit on develop and on the port alike (22 291 and 22 411 nodes, no hang): the defect is not triggered here; the change keeps the queue's invariant |
| #3854 | presolve | Doubleton equations with integer columns go on to the integer-row presolve; gcd reductions independent of the column order | | skip | | On the curated 434 no doubleton equation that the doubleton rule keeps has two integer columns (all pair an integer with a continuous column, KKT rows of the pair model), and the new gcd reductions find nothing (the current code finds one in the first main presolves and 9 in sub-MIP and PADM block presolves) |
| #3861 | domain | Faster clique merging and extension | | skip | | Part of the #3312 series and a speed change like #3640; see those rows |
| #3883 | presolve | Scaling a row or column by a factor that is not a power of two rebuilds its activity bounds from the scaled coefficients | yes | ported | #732 | Scaling the activity sum as a whole left a residue against the separately rounded coefficients, proportional to the bounds; upstream it cut off the optimum or declared a feasible model infeasible. KKT models carry huge derived bounds, which amplify the residue. `HighsLinearSumBounds::scale` replaces `sumScaled` in the fork's `transformColumn` and `scaleStoredRow`; the flip of a complementarity row pair's reference side on a negative scale stays outside the scaling. Not ported: upstream's `TestHighsLinearSumBounds.cpp` unit test, a file from after v1.16.0 that the vendored block has no class for; its two reproducer models are in `beers_unit_presolve_wrong_results` |
| #3889 | presolve | The doubleton-equation loop starts again from the first equation when the row it presolved shrank below its key | yes | ported | #732 | Follow-up of the ported #3566: a row that shrank to one nonzero was skipped, and sparsify crashed on it upstream. No Beers model is known that reaches it; upstream's model (with the doubleton-equation rule off) solves correctly before the fix as well |
| #3895 | domain | Implications on integer columns are rounded when they are carried across a restart | | not applicable | | Code from #3209 |
| #3974 | presolve | The dual-fixing substitution also takes a binary whose value 1 makes the row redundant, and skips unchanged rows without a candidate | | skip | | New substitutions change trees; the dual-fixing substitution takes 33 s over the curated 434 under mip-lp, 26 s of it on rows above 1000 nonzeros in PADM block presolves of instances at the time limit (see #3404) |
| #3984 | presolve | Knapsack presolve follow-ups | | not applicable | | Code from #3807, measured with it |
| #3985 | cuts | The transformed LP reads an integral column's bounds after the clean-up of its variable bounds | yes | ported | #734 | Upstream's issue-3980 test gives a right-hand side of NaN on develop: a free integer column whose variable-bound clean-up found a finite lower bound was complemented with its stale infinite one |

## Pull requests, grouped

Features, refactors, logging, build, CI and documentation without a correctness fix in code
Beers uses.

| Upstream | What they do | Status | Reason |
|---|---|---|---|
| #3124, #3406 | Upstream's parallel MIP worker loop: early termination, parallel MIP on by default | not applicable | The fork has its own asynchronous tree |
| #3167, #3210, #3300, #3308, #3536, #3341 | `presolve_light` / `presolve_mode` and the presolve initial sweep | skip / not applicable | Off by default upstream at first; the follow-ups change 1.16-only code |
| #3218, #3246, #3309, #3311, #3334, #3420, #3426, #3347 | Presolve infrastructure: appended rows and columns, rule switches, helper predicates, timers, dead code | skip | Refactors; no ported change needs them |
| #3398 | Split `HPresolve.cpp` into 15 files by technique | skip | Behaviour-neutral; `beers/presolve` has its own split of `Presolver.cpp` by the same techniques, most named as upstream's files without the `H` (`HPresolveSparsify.cpp` is `PresolveSparsify.cpp`), so a later presolve port is applied by hand, function by function, in the file of its technique |
| #3455 | Zero-cost-singleton rule for implied-integer columns | skip | Follows #2962's rule (skip); 24 candidates in one instance on curated-espresso (neos-950242_50_50 under mip-lp) |
| #2990 | Single-machine-scheduling cut separator | skip | No such structure in bilevel benchmarks |
| #3219, #3299, #3329 | Postsolve debug logging, effective LP costs, weakly-dominated switch | skip | Developer or LP-analysis tooling |
| #3197, #3143, #3215, #3230, #3263, #3377, #3410, #3479, #3217, #3240, #3412, #3206 | `std::vector<bool>` replacement, clang-tidy, warnings, deduplication | skip / not applicable | No behaviour change; large mechanical conflicts |
| #3137, #3281, #3416, #3449 | Thread count from the affinity mask, scheduler constants, log line, scheduler docs | skip | The fork sets threads explicitly |
| #3153, #3214 | QP Hessian oracle, QP callbacks | skip | Beers has no QP solver |
| #3066, #3159, #3175, #3187, #3200, #3402, #3547 | HiPO: C interface, factorisation, parallel solves, OpenBLAS threads, extras loading | not applicable / skip | Beers has no HiPO |
| #3083, #3378, #3388 | PDLP on AMD and CUDA GPUs | skip | Beers has no PDLP |
| #3355, #3446, #3283, #3340, #3431, #3321 | LP reader rewrite, file precision, solution-file contents | skip / not applicable | Beers reads MPS models and writes no HiGHS solution files |
| #3165, #3243, #3372, #3335, #3477, #3466, #3168, #3432, #3496, #3517 | Model validation messages, name hashes, integrality setter, crossover from a user point, exception wrappers, tolerance getters, log header | skip | API and logging; Beers builds its models internally |
| #3330, #3485 | Debug-only objective check; transpose without a copy | skip | No hot path in Beers |
| #3141, #3148, #3403, #3495 | C API scheduler calls, enum constants, docs | skip | Beers has no C API |
| #3238, #3247, #3254, #3436, #3555, #3605 | Logging, typos, option description, Windows DLL docs, version bump | skip | Text only |
| #3423, #3447, #3572, #3242, #3399, #3409, #3480, #3482, #3483, #3486, #3489, #3501, #3530, #3541, #3567, #3577 | Windows ARM64, Intel compiler, pkg-config, BLAS lookup, METIS, clang-cl, ROCm | skip | Packaging and platforms Beers does not build |
| #3085, #3130, #3136, #3158, #3161, #3222, #3229, #3337, #3338, #3502, #3526, #3527, #3532, #3533, #3534, #3539, #3542 | Upstream CI workflows, issue templates, Julia, Python and Rust tests, documentation build | not applicable | The fork deleted upstream's CI |
| #3147 | Bazel fix-up | not applicable | The fork deleted the Bazel build |
| #3211, #3277, #3488, #3503, #3598, #3142, #3506 | `CONTRIBUTING.md`, `FEATURES.md`, documentation typos | not applicable | The fork deleted these files; upstream user docs |
| #3257, #3266, #3346 | highspy improvements and tests | skip | Beers ships no Python package |
| #3231, #3415, #3425, #3441, #3484 | Upstream unit tests | skip | Tests of upstream behaviour only; port a test together with its fix |
| #3608, `b279159dd3`, `252ef77233` | Release merge into `master`, CI and `CONTRIBUTING.md` commits on `master` | not applicable | Merge bookkeeping |
| `da0ddfbe5e` (direct commit) | No missing-row-names warning for models without rows | skip | Warning text only |
| #3719, #3811 | Depth-first search of BASICLU and IPX and IPX's augmenting path written from the literature instead of CSparse (LGPL), with property tests; cuPDLP-C's CSparse routines and HiPO's QDLDL-derived kernels replaced, and the third-party notices | ported (BASICLU and IPX, #733) / not applicable | Licence: an MIT tree without LGPL code. The routines visit the nodes in the order of the code they replace, so IPX's results are unchanged. The test is `beers/check/TestSparseGraphUtils.cpp`. Beers has no cuPDLP-C, HiPO or extras library |
