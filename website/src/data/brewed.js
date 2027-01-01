// "How it's brewed": the solver's flow, condensed. The full, step-by-step version
// lives in beers/docs/solver_flow.md; keep the two in agreement.
// Each step has `sum`, the one sentence the page shows, and optionally `gist`, the
// detail a reader opens. Strings may contain inline HTML.

const repo = "https://github.com/thkleinert/Beers/blob/main/beers/docs/";
export const flowDoc = `${repo}solver_flow.md`;
const doc = (label, file, anchor = "") => [label, `${repo}${file}${anchor}`];

export const intro = [
  "The kettle is <a href=\"https://github.com/ERGO-Code/HiGHS\">HiGHS</a>: Beers is a hard fork of HiGHS 1.15.1. Its presolve, MIP search (propagation, cuts, the node queue) and IPX interior point solver run underneath every stage, extended for complementarity; Beers LP, Beers' own dual simplex, answers the simplex LPs, and the HiGHS simplex is the alternative (<code>--simplex highs</code>). The bilevel parts below (the reformulation and its pairs, bilevel presolve, complementarity branching and cuts, the strong-duality rows, the heuristics and Beers LP) are Beers' own.",
  "Beers replaces the follower's optimality by its KKT conditions. Everything in them is linear except complementarity, and that is not linearized: each condition becomes a pair on the model, and branch-and-bound enforces it. With k pairs the tree has up to 2<sup>k</sup> leaves, so every stage below is judged by how many pairs it settles.",
];

export const phases = [
  {
    id: "milling",
    stage: "Milling",
    real: "Front end",
    steps: [
      {
        name: "Read and check",
        sum: "Options and preset are resolved and validated, and the instance is loaded (BOBILib format).",
        gist: "The run writes one warning if coefficients are so far apart, or so small, that an error within the feasibility tolerance, or ignoring a coefficient, can change the answer. It names them and says what to change; the warning does not change the solve.",
      },
      {
        name: "Presolve both levels",
        sum: "Both levels are tightened before the model is built, the follower's with rules that use its optimality.",
        gist: "Bound propagation tightens the leader's boxes, and a recession LP rules out a follower that some leader choice leaves unbounded. A follower presolve then uses follower optimality, which no generic presolve can see, to pin bounds and zero duals. It never deletes anything, so no bilevel postsolve is needed.",
      },
      {
        name: "Build the KKT model",
        sum: "The follower's optimality becomes primal rows, a dual block and one complementarity pair per condition that is not already satisfied.",
        gist: "Primal rows with the follower's integrality relaxed, and the leader's under -r lp-lp (the default), the dual block created at its derived bounds, then the pairs; a pair that is already satisfied is never created. Where the linking leader columns are binary and the duals they multiply bounded, exact strong-duality rows go in next to the pairs: one McCormick row per product of a dual and a leader column, exact at binary values. Switched on (off by default), value-function cuts are separated in a loop on the high-point relaxation of gated-network instances and added as rows. The strong-duality recipe and the heuristic hook are installed, and the model goes to the MIP solver.",
      },
    ],
    docs: [doc("Solver flow, section 1", "solver_flow.md", "#1-front-end-before-the-mip-solver"), doc("Follower presolve rules", "ll_presolve_spec.md")],
  },
  {
    id: "mashing",
    stage: "Mashing",
    real: "MIP presolve",
    steps: [
      {
        name: "Pair-aware presolve",
        sum: "The stock presolve runs with complementarity tightening interleaved, and keeps looping while pairs are being settled.",
        gist: "Stock rules that would be unsound with pairs are switched off or made pair-aware.",
      },
      {
        name: "Strong-duality rows",
        sum: "Rows of the strong-duality condition are added to the root model and stay for the whole solve.",
        gist: "The corner rows of the strong-duality condition are derived without an LP, and the first root LP is solved with them. Only if a test at its optimum shows that an aggregated row can add something, one more LP picks the strongest one. All rows are permanent. A model with the exact strong-duality rows skips this block.",
      },
    ],
    docs: [doc("Solver flow, section 2", "solver_flow.md", "#2-mip-presolve-and-the-root-model"), doc("Strong-duality rows", "sd_architecture.md")],
  },
  {
    id: "boiling",
    stage: "Boiling",
    real: "Root node",
    steps: [
      {
        name: "Root LP",
        sum: "The root LP is solved by dual simplex, by default Beers LP, the project's own simplex solver.",
        gist: "Dual simplex, by default Beers LP, the project's own simplex solver, which answers every simplex solve of the run (<code>bilevel_simplex_solver</code>). From two threads up, the root's from-scratch LPs (the strong-duality block's first LP with the corner rows, then its extended formulation) race the dual simplex against the IPX interior point solver once the dual takes longer than a second. When that first LP was solved, the root LP starts warm from its basis and is raced only when a row was appended after it.",
      },
      {
        name: "Find a first solution",
        sum: "Bilevel heuristics look for a first feasible point, and every candidate is re-certified.",
        gist: "On a pair model the stock MIP heuristics cannot satisfy complementarity, so bilevel ones take over: greedy follower response, PADM and dual-vertex search. With integer columns, feasibility jump, randomized rounding and RENS propose further leaders, and the greedy response completes them (<code>bilevel_relaxation_heuristics</code>). With the exact strong-duality rows, a point with an integral leader that satisfies the rows satisfies complementarity, so the stock heuristics run as well. Every candidate is re-certified.",
      },
      {
        name: "Tighten the root",
        sum: "Bounds on the duals, a probe and rounds of complementarity cuts tighten the root.",
        gist: "With an incumbent, the duals of the pairs get lower bounds that the root LP and the cutoff prove: their minima over the root LP. Once a cutoff exists, a probe fixes pair sides the cutoff refutes. Rounds of complementarity intersection cuts follow until the bound stops moving; with the exact strong-duality rows the generic MIP cuts join them. Once an incumbent exists, complementarity RINS pins the pairs that the incumbent and the root LP point, taken before the cuts, decide the same way and searches the rest.",
      },
    ],
    docs: [doc("Solver flow, section 3", "solver_flow.md", "#3-root-node"), doc("Beers LP", "beers_lp.md"), doc("Heuristics", "heuristics.md"), doc("Intersection cuts", "intersection_cuts.md")],
  },
  {
    id: "fermenting",
    stage: "Fermenting",
    real: "Tree search",
    steps: [
      {
        name: "Evaluate a node",
        sum: "Each node propagates the pair rules, solves its LP warm from the parent and probes the violated pairs.",
        gist: "Propagate the pair rules, solve the node LP warm from the parent, then probe violated pairs: a refuted λ<sub>i</sub> ≤ 0 pins the primal side. A point that satisfies every pair becomes the incumbent. Under <code>-r mip-lp</code>, which keeps integer columns, a costed integer column outside every pair first moves to its cheaper bound where the rows allow.",
      },
      {
        name: "Branch",
        sum: "The tree branches on the pair with the largest product |s|·|λ|, after any fractional integer column.",
        gist: "Fractional integer columns go first, with the stock rules. Otherwise a small cleanup LP fixes the λ values, so pairs are not scored on pivot noise. The pair with the largest |s|·|λ| is split: pin the primal side, or set λ := 0.",
      },
      {
        name: "Restart or go parallel",
        sum: "The tree can restart once the incumbent has improved enough, and from two threads up it hands over to asynchronous workers.",
        gist: "A pure-pair model restarts once the incumbent has improved by a quarter of the gap the tree started with (at most twice, serial tree only). On pair models with integer columns (<code>-r mip-lp</code>, or exact strong-duality rows), the same trigger can restart the tree, after an unchanged rebuild only when the incumbent's cutoff settles enough pairs. From two threads up, the search hands over to asynchronous workers once enough nodes are open; there a pure-pair model restarts only through the stock huge-tree restart.",
      },
    ],
    docs: [doc("Solver flow, section 4", "solver_flow.md", "#4-tree-search"), doc("Pair branching", "branching_policies.md"), doc("Parallel tree", "parallel_tree_search.md")],
  },
  {
    id: "bottling",
    stage: "Bottling",
    real: "Finish",
    steps: [
      {
        name: "Check and report",
        sum: "The answer is mapped back and checked against the original model; a point that fails is never reported. The exit code says what happened.",
      },
    ],
    docs: [doc("Solver flow, section 5", "solver_flow.md", "#5-finish")],
  },
];

// What more threads bring; the measurement and the results per family are in
// beers/docs/parallel_tree_search.md, "Speedup at 2 and 4 threads".
export const threads = {
  text: [
    "One thread is the default. With <code>-j 4</code>, four workers usually search the tree at the same time: each has its own queue of open nodes, takes work from the others when it runs out, and prunes with the best solution any of them has found.",
    "How much that helps depends on the tree. On large trees four threads process 3.6 times as many nodes per second and solve three times as fast. Small trees gain less: four threads process only 2.4 times as many nodes per second there. The other workers start once eight nodes per thread are open, which narrow trees may never reach, and workers can also explore parts that one thread would have pruned. The work before the tree does not get faster on average. On 5 of the 50 cases below, four threads were slower than one.",
    "<strong>If you need runs that repeat, use <code>-j 1</code>.</strong> With two or more threads Beers is not deterministic: which worker finishes first changes the search, so node counts and times differ from run to run, and the reported optimal value and solution can differ within the tolerances. With one thread, the same binary, instance, options and seed give the same run every time on the same machine, unless the time limit or low memory cuts it off.",
  ],
  caption: "Speedup over one thread on tree-heavy instances, geometric means over three seeds",
  // [cases, nodes per second at -j 2, at -j 4, solve time at -j 2, at -j 4]
  rows: [
    ["All (50)", "1.8×", "3.1×", "1.5×", "2.4×"],
    ["Large (34)", "1.9×", "3.6×", "1.6×", "3.0×"],
    ["Small (16)", "1.6×", "2.4×", "1.2×", "1.5×"],
  ],
  note: "A case is an instance under one relaxation that one thread solves in about 10 seconds or more, mostly inside the tree; 7 cases with <code>-r lp-lp</code>, 43 with <code>-r mip-lp</code>. A tree counts as large from 50,000 nodes at one thread.",
  doc: doc("Results per instance family and how they were measured", "parallel_tree_search.md", "#speedup-at-2-and-4-threads"),
};
