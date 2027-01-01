// Short, reader-facing notes for the tap list. The option list itself (names, types,
// defaults, literature-preset values) is parsed from beers/docs/solver_options.md at
// build time; an option without a note here still appears, under "More taps", with the
// first sentence of its documentation. A note for an option the docs no longer list
// fails the build (scripts/prepare.mjs).
//
// group: Presolve | Bounds | Cuts | Propagation | Heuristics | Tree | Beers LP
export const taps = {
  bilevel_presolve_lower_level: {
    group: "Presolve",
    what: "Master switch for the follower presolve: duality fixing, dead rows, elastic chains, dominated bounds and block bases.",
  },
  bilevel_presolve_upper_level: { group: "Presolve", what: "Master switch for the leader presolve." },
  bilevel_ll_duality_fixing: {
    group: "Presolve",
    what: "Fixes follower variables that sit at their best value at every follower optimum, several at a time where they depend on each other.",
  },
  bilevel_follower_unboundedness_check: {
    group: "Presolve",
    what: "A recession test that catches an unbounded follower before the KKT model is built.",
  },
  bilevel_presolve_compl_probing: {
    group: "Presolve",
    what: "Tentatively fixes each pair side to zero inside presolve and keeps the bounds valid in both branches.",
  },
  bilevel_presolve_compl_tightening: {
    group: "Presolve",
    what: "Pair-aware bound tightening in HiGHS presolve: finite member bounds and the pair-rule fixpoint.",
  },
  bilevel_derived_dual_bounds: { group: "Bounds", what: "Closed-form upper bounds on the duals λ of singleton follower rows coupled to the leader." },
  bilevel_sd_root_block: { group: "Bounds", what: "Strong-duality aggregate rows added at the root." },
  bilevel_sd_root_ef: {
    group: "Bounds",
    what: "Solves an extended formulation for the aggregated strong-duality row; off keeps the corner rows only.",
  },
  bilevel_strategy_value_cuts: {
    group: "Cuts",
    what: "Value-function minorants for gated-network instances, separated by exact tree dynamic programming on the high-point relaxation and added as model rows before the MIP presolve. Off by default: on the network-interdiction instances they fire on, the exact strong-duality formulation reaches about the same root bound without them, and the runs are faster.",
  },
  bilevel_compl_root_cuts: {
    group: "Cuts",
    what: "Complementarity intersection cuts at the root, skipped while pair branching uses the face-canonical point (the automatic branching point chooses it only on models without integer columns). The -C flag sets this and the next one together.",
  },
  bilevel_compl_node_cuts: { group: "Cuts", what: "Locally valid intersection cuts at tree nodes." },
  bilevel_compl_propagation: {
    group: "Propagation",
    what: "Pair propagation rules as bits: 1 primal > 0 ⇒ dual 0, 2 slack > 0 ⇒ dual 0, 4 dual > 0 ⇒ row active.",
  },
  bilevel_lambda_probing: {
    group: "Propagation",
    what: "At tree nodes, probes the dual-side child of the pairs the node LP violates by propagation alone and pins what it refutes.",
  },
  bilevel_root_probing: {
    group: "Propagation",
    what: "Probes pair sides against the cutoff at the root, with reduced-cost fixing from the side optima.",
  },
  bilevel_root_dual_bounds: {
    group: "Propagation",
    what: "At the first root with an incumbent, raises pair duals' lower bounds to their minima over the root LP with the cutoff: violated pairs first, the others after a raise there. Once before the cut loop, and once after it over the cut rows when the root bound has risen since.",
  },
  bilevel_reduced_cost_tightening: {
    group: "Propagation",
    what: "Cutoff-driven reduced-cost tightening of pair members: 1 at the root, 2 in the tree.",
  },
  bilevel_greedy: { group: "Heuristics", what: "Greedy follower completion: bilevel-feasible points by construction." },
  bilevel_padm_root: {
    group: "Heuristics",
    what: "Penalty alternating direction method at the root, with objective-cut improvement rounds; -P off switches it and node PADM off.",
  },
  bilevel_padm_node: { group: "Heuristics", what: "PADM re-run from tree-node LP points every 50th node (the option bilevel_padm_node_frequency sets another frequency). In the parallel tree the workers defer their points and the main thread runs it at the next sync." },
  bilevel_dvs_seeded: { group: "Heuristics", what: "Dual-vertex search seeded from the best integral root candidate." },
  bilevel_clns: {
    group: "Heuristics",
    what: "Complementarity RINS: pin the pairs the incumbent and the root LP point before the cuts agree on, search the rest.",
  },
  bilevel_relaxation_heuristics: {
    group: "Heuristics",
    what: "Under -r mip-lp, on pair models with integer columns: feasibility jump, randomized rounding and RENS at the root. Their points ignore the follower's optimality, so each leader they find is completed with the follower's response before it can become an incumbent.",
  },
  bilevel_candidate_one_opt: {
    group: "Heuristics",
    what: "Under -r mip-lp, on pair models with integer columns: before a candidate point is offered, each costed integer column outside every pair moves to its cheaper bound as far as its rows allow.",
  },
  bilevel_dual_cleanup: {
    group: "Tree",
    what: "λ-cleanup: picks a canonical dual on degenerate faces before pair branching.",
  },
  bilevel_leverage_branching: {
    group: "Tree",
    what: "Also offers pairs the LP satisfies but whose split has high leverage.",
  },
  bilevel_pair_restarts: {
    group: "Tree",
    what: "Restarts a pure-pair model once the incumbent has improved by a quarter of the gap at tree start; at most twice, serial tree only.",
  },
  bilevel_parallel_tree: { group: "Tree", what: "Parallel tree search on the -j threads (asynchronous on models with complementarity pairs), on by default at -j ≥ 2." },
  bilevel_root_lp_race: {
    group: "Tree",
    what: "From two threads up, races dual simplex against the IPX interior point solver on the root's LPs: the first LP, the extended formulation and the root LP.",
  },
  bilevel_node_relaxation: {
    group: "Tree",
    what: "Which relaxation solves a tree node; the joint LP by default, or one you register yourself.",
  },
  bilevel_ll_dead_rows: { group: "Presolve", what: "Follower presolve: bound propagation over follower rows and bounds." },
  bilevel_ll_elastic_chain: { group: "Presolve", what: "Follower presolve: the elastic-chain rule." },
  bilevel_ll_dominated_bounds: {
    group: "Presolve",
    what: "Follower presolve: drops the complementarity pair of a follower bound that a single row already implies.",
  },
  bilevel_ll_empty_d_rows: {
    group: "Presolve",
    what: "Follower presolve: a follower row without follower variables gets its dual fixed to zero.",
  },
  bilevel_ll_block_basis: {
    group: "Presolve",
    what: "Follower presolve: a follower block with one optimal dual vector for every leader decision loses its complementarity pairs.",
  },
  bilevel_presolve_compl_redundancy: { group: "Presolve", what: "Releases pairs whose dual is provably vacuous." },
  bilevel_presolve_compl_prescan: { group: "Presolve", what: "An up-front scan for complementarity infeasibility." },
  bilevel_presolve_compl_dual_fixing: {
    group: "Presolve",
    what: "Allows plain dual fixing on columns that touch no pair.",
  },
  bilevel_sd_exact_row: {
    group: "Bounds",
    what: "Where the linking leader columns are binary (declared, or implied by the structure) and the duals they multiply have finite boxes: exact strong-duality rows next to the pairs, one McCormick row per product, in place of the root strong-duality block.",
  },
  bilevel_sd_capacity_bounds: {
    group: "Bounds",
    what: "Lazy tightening of the exact strong-duality McCormick rows.",
  },
  bilevel_sd_root_corners: { group: "Bounds", what: "Regime corner rows in the strong-duality root block." },
  bilevel_node_cut_globalization: {
    group: "Cuts",
    what: "Derives a globally valid variant of each accepted node cut for the global cut pool.",
  },
  bilevel_bound_product_cuts: {
    group: "Cuts",
    what: "Bound-product cuts. They are skipped at the root, so on the default path this switch changes nothing.",
  },
  bilevel_cut_use_detector: {
    group: "Cuts",
    what: "Watches the node separation rounds and stops the node cuts once they do not lift the bound often enough.",
  },
  bilevel_parallel_root_probe: { group: "Propagation", what: "Spreads the root probe over all threads." },
  bilevel_root_heuristics: { group: "Heuristics", what: "Master switch for every built-in root heuristic." },
  bilevel_rounding: {
    group: "Heuristics",
    what: "Side-fixes and polishes each greedy root candidate; no effect with greedy off.",
  },
  bilevel_padm_lanes: {
    group: "Heuristics",
    what: "Extra cold PADM runs at the root, beside the main chain, each seeded differently: one lane at -j 2, two from -j 3. Once the main chain has finished, a lane goes on only while its own effort is below 1.1 times the chain's.",
  },
  bilevel_dvs_root_lp: {
    group: "Heuristics",
    what: "Dual-vertex search from the root LP point, ahead of PADM where the greedy follower response does not open the chain.",
  },
  bilevel_dvs_no_point: {
    group: "Heuristics",
    what: "Dual-vertex search in feasibility mode, once per solve.",
  },
  bilevel_root_dual_overlay: {
    group: "Heuristics",
    what: "After a root LP of at least 4 s, cleans the duals at the root point and offers the result as an incumbent; again at the end of the root if there is still none.",
  },
  bilevel_plain_optimum_seed: {
    group: "Heuristics",
    what: "A second greedy and PADM pass from the optimum of the strong-duality block's first LP, where an appended row moved the root vertex.",
  },
  bilevel_user_solution_dual_repair: {
    group: "Heuristics",
    what: "Re-derives the duals of a heuristic point that was rejected only for its dual part, at its fixed primal part, and certifies the point again.",
  },
  bilevel_simplex_solver: {
    group: "Beers LP",
    what: "Which simplex solver answers the LPs: beers-lp, the project's own dual simplex, or highs, the HiGHS simplex.",
  },
  bilevel_node_lp_cold_solves: {
    group: "Beers LP",
    what: "Beers LP solves the LPs that start without a basis: the root LP and the strong-duality block LPs.",
  },
  bilevel_node_lp_padm_blocks: {
    group: "Beers LP",
    what: "Beers LP solves PADM's continuous block LPs.",
  },
  bilevel_mixed_pair_restarts: {
    group: "Tree",
    what: "On pair models with integer columns (-r mip-lp, or exact strong-duality rows): the same incumbent restart, while under a tenth of the tree is pruned, also in the parallel tree. After an unchanged rebuild it restarts only when the better incumbent's cutoff settles a tenth of the open pairs or integer columns.",
  },
};

export const groups = ["Presolve", "Bounds", "Cuts", "Propagation", "Heuristics", "Tree", "Beers LP", "More taps"];
