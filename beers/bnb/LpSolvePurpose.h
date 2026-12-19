/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/LpSolvePurpose.h
 * @brief What the coming solves of an LP relaxation (HighsLpRelaxation) are
 * for: the flags that HighsLpRelaxation::solveLpWith turns into the route
 * hints of a solve, and the scope that sets one of them.
 *
 * The scoped purposes are set by a HighsLpRelaxation::PurposeScope around
 * the solves they describe and restored when the scope ends; the roles are
 * set once on the LP they describe and stay.  A copy of a relaxation starts
 * with none of them (keptByCopy).
 */
#ifndef BEERS_BNB_LP_SOLVE_PURPOSE_H_
#define BEERS_BNB_LP_SOLVE_PURPOSE_H_

namespace beers {
namespace mip {

struct LpSolvePurpose {
  // ---- Scoped purposes (HighsLpRelaxation::PurposeScope) -------------------
  // A tree node's main solve (the default node relaxation's resolveLp, when
  // its request asks for the tree trace).  Root, probing and heuristic
  // solves never carry it.
  bool tree_trace = false;
  // The separation route: the re-solves of a tree node's separation rounds
  // (resolveLp after addCuts, the re-solve inside performAging /
  // removeCuts) under the tree route of the model, so the engine absorbs
  // the row events instead of being evicted by a native solve.  Set by the
  // tree search around node separation and the conflict-path aging; roots,
  // probes and heuristics stay native.
  bool separation = false;
  // The integer-tree route: the node LPs of trees the pair-tree route does
  // not cover (a model with integer columns or without complementarity
  // pairs, any sub-MIP's tree), their separation, aging and conflict
  // re-solves and, inside a trial purpose, their strong-branching trials and
  // the re-solve that restores the node (kLpHintMipTree, kLpHintTrial).  Set
  // by the tree search around a node's evaluation (mip_tree) and around its
  // strong branching (trial); roots, probes and heuristic searches stay off
  // the route.
  bool mip_tree = false;
  bool trial = false;
  // The dive route: the node LPs of a heuristic search on this LP, a private
  // copy of a relaxation's LP (the dives of the root and node heuristics,
  // the complementarity neighbourhood search), and those nodes' conflict
  // re-solves.  Under it solveLpWith sets kLpHintDive with the hint the
  // model's tree nodes carry; the request keeps its work deadline
  // (setWorkDeadline).  Set by the heuristic search around a node
  // evaluation and a conflict, and by RENS and RINS around the re-solve
  // after their row aging.
  bool dive = false;
  // The root route: the warm solves of a root LP that holds a basis
  // (separation rounds, cut aging, re-solves after propagated or
  // reduced-cost-fixed bounds, and a first solve after loadModel from a
  // basis), so the engine absorbs the cut rows in place.  The main MIP's
  // root of a pure-pair model runs under the pair-tree route's settings
  // (kLpHintBilevelRoot with kLpHintBilevelPairTree); the root of a model
  // with integer columns or without pairs and every sub-MIP's root under the
  // integer-tree route's (kLpHintBilevelRoot with kLpHintMipTree).  Set by
  // evaluateRootNode on the root LP for the whole root evaluation.
  bool root = false;
  // A genuine node re-solve: true only inside resolveLp's run() call (only
  // the BEERS_NODE_PROFILE timers read it).
  bool node_resolve = false;

  // ---- Roles (set once, never cleared) -------------------------------------
  // The complementarity probe's LP (compl_probe_.lp, the pre-sniff copy and
  // the parallel pass's side-worker copies; setBeersLpProbeContext): the
  // probe route, kLpHintComplProbe.
  bool probe = false;
  // A primal heuristic's own LP (setBeersLpHeuristicLp): every solve is an
  // auxiliary request.
  bool heuristic_lp = false;

  // What a copy of the relaxation keeps: nothing.  A copy is an LP of its
  // own; its owner sets the purposes and roles it needs.
  static LpSolvePurpose keptByCopy(const LpSolvePurpose&) {
    return LpSolvePurpose();
  }
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_BNB_LP_SOLVE_PURPOSE_H_
