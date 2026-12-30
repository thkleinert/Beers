// Tasting notes on Brewing history: per release, what changed in the solver
// itself, in plain words. Algorithms, defaults, performance, and the fixes that
// change what the solver returns (a wrong answer, a crash). Not the website,
// documentation, tests, tooling or log output; those stay in CHANGELOG.md, which
// the page links to. An empty list means the release did not change the solver.
// The build fails unless every released tag in CHANGELOG.md has an entry here
// (scripts/prepare.mjs); RELEASING.md adds the entry with the release.
// Items are HTML (<code> for option names).

export const notes = {
  "beers-v1.1.0": [
    "Fewer wrong answers on models with large, small or nearly cancelling coefficients. Presolve and the final scaling no longer drop a small cost, coefficient, slack or follower dual that matters, and propagation no longer moves a bound of a continuous column inward. Each of these could end in a wrong optimum or a wrong <code>Infeasible</code>; harp2-0.500000, for example, is no longer reported infeasible.",
    "The reported point is checked against the instance as loaded, not only against the model behind presolve. A point that fails ends the solve with \"Numerical trouble\", without a bound.",
    "A leaf whose point violates the original model no longer closes its node when no complementarity pair is left; if the search cannot settle it, the solve ends <code>Unknown</code> instead of <code>Optimal</code> or <code>Infeasible</code>.",
    "When presolve reduces a model to nothing, the solve ends there only if the original model accepts the solution; otherwise the model is solved again without presolve. Before, a rejected point could set the reported optimum.",
    "An infeasible instance whose leader rows contradict the leader's boxes is no longer reported optimal, and an instance with a ranged leader row is refused instead of solved without the row's lower side.",
    "Follower presolve fixes variables that depend on each other in one search (<code>bilevel_ll_duality_fixing</code>). neos-3754480-nidda_50_50, neos-957323_0_100, neos-631710_0_100 and neos-631710_50_50 are solved under both relaxations; before, they ran into the time limit. The <code>literature</code> preset switches the whole rule off, its older single-variable form included.",
    "Once the root cuts have raised the root bound, the bounds for follower duals are computed a second time (<code>bilevel_root_dual_bounds</code>): 0.84 of the time on interKP under <code>-r mip-lp</code>.",
    "MIP presolve is faster on rows with many binary and continuous columns (n3seq24_50_50 under <code>-r mip-lp</code>: 0.63 of the time). It also merges more cliques once no pair is left, so sorrell3_50_50 under <code>-r mip-lp</code> now solves in about 2 to 5 minutes.",
    "At two or more threads, tree workers measure a new point against the best incumbent of all workers, and the parallel root PADM runs have a budget of their own, so the heuristics after them are no longer refused.",
    "When branching makes a follower row active, propagation uses that at once, so a node that cannot be feasible is found earlier. This changes the trees of models with pairs, in both directions: under <code>-r mip-lp</code>, general30-20-10-20-20-5 and general30-30-10-20-20-9 no longer finish within 300 s.",
    "Presolve, search, cut and robustness fixes made in HiGHS after 1.15 are ported.",
  ],
  "beers-v1.0.0": [
    "Beers stands on its own: a hard fork of HiGHS 1.15.1 without the general LP, MIP and QP parts a bilevel solver does not need. Fixes for wrong optima, invalid cuts and presolve errors from HiGHS up to 1.16 are ported.",
    "<code>-r mip-lp</code> keeps the leader's integer variables integer; the default <code>-r lp-lp</code> relaxes them. Under it the bilevel heuristics also run with integer leader columns, and models whose linking leader variables are binary get exact strong-duality rows.",
    "All built-in primal heuristics share one budget sized from the solve's own work, and none runs on once the incumbent is optimal within the gap. The guessed-cutoff sub-MIP is gone.",
    "New root bounds for follower duals: with an incumbent at hand, the root LP raises the lower bounds of the pair duals once per solve (<code>bilevel_root_dual_bounds</code>).",
    "Beers LP solves large cold root LPs much faster with a long-step ratio test and row-wise pricing (supportcase19_50_50: about 3 s instead of 130 s).",
    "PADM no longer repeats a round that only confirms its point: 0.94 of the time under <code>-r mip-lp</code>, 0.77 on bmilplib.",
    "Network-interdiction models with exact strong-duality rows keep their complementarity pairs, so probing, restarts and the parallel tree work on them. Models without pairs are searched depth-first.",
    "The branching point is chosen once, on the root LP; where the canonical point of the optimal face is used, the root skips the complementarity cuts.",
    "An incumbent is no longer replaced by a point that is better only by the feasibility tolerance, LP answers and incumbents with a NaN or infinite value are refused, a MIP start is reported with a matching solution and objective, and the time limit holds in the root heuristics and presolve steps that ran past it.",
    "Model files with malformed numbers or undefined rows and columns are refused with the line, and one reader handles free and fixed MPS files alike.",
  ],
  "beers-v0.5.3": [
    "Presolve no longer turns certain models with complementarity pairs into a wrong <code>Infeasible</code> or <code>Optimal</code>: derived bounds on follower duals are kept exact, implied row-dual bounds are dropped once the last pair is released, pair propagation reads the row's current bound, simple probing reads implied bounds before it removes a column, and complementarity rows stay out of integral scaling and Chvátal-Gomory strengthening.",
    "The strong-duality root block keeps the presolved matrix column-wise when it appends its rows, and the serial root probe no longer starts a nested pass; both could crash the solve, the first also end in a wrong <code>Infeasible</code>.",
  ],
  "beers-v0.5.2": [
    "A tree node whose LP the solver cannot decide is branched on instead of closed, and keeps its bound; an exhausted tree then reports <code>Unknown</code> rather than an unproven <code>Optimal</code> or <code>Infeasible</code>.",
  ],
  "beers-v0.5.1": [],
  "beers-v0.5.0": [
    "New candidate one-opt under <code>-r mip-lp</code>: integer columns outside the pairs move to their cheaper bound before a point is offered. On generalized interdiction 81 of 90 seed runs solve instead of 76, in 0.955 of the time (<code>bilevel_candidate_one_opt</code>).",
    "New guessed-cutoff sub-MIP for pair models with integer columns: it searches below a cutoff halfway between the dual bound and the incumbent and never repeats a refuted guess, so trees that found no good incumbent no longer run for millions of nodes (<code>bilevel_guessed_cutoff_submip</code>).",
    "Complementarity RINS takes its pins from the root LP before the cuts: 0.71 of the time on generalized interdiction with root cuts on.",
    "Strategy-value cuts are off by default: on network interdiction, the family they fire on, 0.88 of the time with the same results.",
    "Incumbent restarts of pair models with integer columns happen only when the better incumbent decides something, and at two or more threads as at one (interdiction45-3: 10 of 10 seeds solved instead of 5).",
    "Complementarity and strong-duality cuts are computed in double-double and rounded so that every row stays valid, including cuts on columns with bounds near 1e10; before, rounding could cut off feasible points.",
  ],
  "beers-v0.4.0": [
    "The strong-duality root block solves its first LP with the corner rows and builds the extended formulation only when the aggregated row can improve that bound; the root LP is re-solved warm across the aggregated row instead of cold.",
    "At two or more threads the root LP race also covers the strong-duality block's first LP and its extended formulation.",
  ],
  "beers-v0.3.1": [
    "Presolve's dependent-equations search stops after a fixed amount of work instead of a share of the time limit, so the reduced model no longer depends on machine load or the time limit.",
  ],
  "beers-v0.3.0": [
    "Beers LP no longer calls a feasible, badly scaled LP infeasible: it restarts once from a better basis and accepts a point only when it is proven feasible in exact arithmetic.",
  ],
  "beers-v0.2.1": [
    "Models with lazy capacity cuts skip the presolve reductions and the symmetry handling that are not proven sound together with those cuts.",
  ],
  "beers-v0.2.0": [
    "Pair models with integer columns restart after a large incumbent improvement, so the restarted root's complementarity probe works under the new cutoff (<code>bilevel_mixed_pair_restarts</code>).",
  ],
  "beers-v0.1.1": [],
  "beers-v0.1.0": [
    "First release: complementarity branch-and-bound on the KKT reformulation with strong-duality rows, complementarity cuts, probing, PADM and further primal heuristics, on top of HiGHS.",
    "Beers LP, the project's own simplex engine, solves the LPs of the solver; restarts and parallel tree search at two or more threads.",
    "Queued nodes share one path tree, which cuts the memory of deep and parallel trees.",
    "Fixed wrong answers: strategy-value cuts that removed feasible points, integer bounds rounded late in presolve (three instances wrongly infeasible), and \"infeasible or unbounded\" decided on the relaxation instead of reported as infeasible.",
  ],
};
