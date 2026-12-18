/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of HighsSearch written for Beers: the node relaxation it solves
// through, the node LP load and the leaf completion, the conflict context,
// the local queue of open nodes, and the Beers steps of evaluateNode (the
// lambda probe's tally of the node solve and its pin round) and of branch
// (the pairs of a node LP the engine left unanswered).  The forked
// beers/forked/mip/HighsSearch.cpp keeps the upstream members.
#include <chrono>
#include <cmath>
#include <cstring>
#include <numeric>

#include "beers/util/feature_controls.h"
#include "beers/mip/LambdaCleanup.h"
#include "beers/mip/LambdaProbe.h"
#include "beers/node/default_node_relaxation.h"
#include "lp_data/HConst.h"
#include "mip/HighsCutGeneration.h"
#include "mip/HighsDomainChange.h"
#include "mip/HighsMipSolverData.h"
#include "mip/HighsSearch.h"

using namespace beers::mip;

void HighsSearch::setRelaxation(
    std::unique_ptr<beers::NodeRelaxation> relaxation) {
  relaxation_ = std::move(relaxation);
  lp = relaxation_ ? relaxation_->jointLp() : nullptr;
}

void HighsSearch::syncRelaxation() {
  relaxation_->syncDomain(localdom);
  localdom.clearChangedCols();
  localdom.clearChangedRows();
}

void HighsSearch::setLpRelaxation(HighsLpRelaxation* lp) {
  setRelaxation(std::unique_ptr<beers::NodeRelaxation>(
      new beers::DefaultNodeRelaxation(*lp)));
}

beers::ConflictContext HighsSearch::conflictContext() {
  return beers::ConflictContext{localdom,          mipworker.getGlobalDomain(),
                                getConflictPool(), pseudocost,
                                getCutPool(),      getUpperLimit()};
}

double HighsSearch::queueLocalNode(HighsNodeQueue& nodequeue,
                                   double lower_bound, double estimate,
                                   HighsInt depth, const LpStartTag& start) {
  return nodequeue.emplaceLocalNode(localdom, queuePathCache_,
                                    queueFrozenBranchings_, lower_bound,
                                    estimate, depth, start);
}

// openNodesToQueue costs O(depth) per open node -- a re-propagation on every
// backtrack plus a reduced domain-change stack per queued node -- so a stack
// of depth d costs O(d^2) time and memory.  Pair models dive that deep: on
// nexp-150-20-8-5_0_100 (pure LP-LP, 21k pairs) each pair branch costs one
// degenerate pivot on a flat bound, so a dive runs ~1000 levels before the
// bound reaches the cutoff, every level leaving an open sibling; queueing
// such a stack re-propagates all 21k pairs per level and took 10+ s past -t
// on a development machine (40 s on the reference machine at -t 300).  On a limit stop those
// nodes are never processed, so only their bound matters: every open subtree
// hangs below a stack entry whose lower bound it inherits, and the minimum
// over those entries is a valid (if slightly weaker) dual bound.
double HighsSearch::abandonOpenNodes(int64_t& num_open) {
  double lb = kHighsInf;
  num_open = 0;
  for (const NodeData& nodeData : nodestack) {
    if (nodeData.opensubtrees == 0) continue;
    lb = std::min(lb, nodeData.lower_bound);
    ++num_open;  // one queued node per entry, as openNodesToQueue makes
  }
  if (nodestack.empty()) return lb;
  for (NodeData& nodeData : nodestack) releaseKept(nodeData);
  nodestack.clear();
  localdom.backtrackToGlobal();
  syncRelaxation();
  return lb;
}

LpStartTag HighsSearch::queuedStart(const beers::NodeStartHandle& start,
                                    NodeData* parent) {
  if (parent && parent->opensubtrees == 0 &&
      parent->kept.source != BeersLpSource::kNone) {
    LpStartTag tag = parent->kept;
    parent->kept = LpStartTag();
    return tag;
  }
  LpStartTag tag;
  if (!lp || !beers::DefaultNodeRelaxation::startTag(start, tag))
    return LpStartTag();
  lp->keepStart(tag);
  return tag;
}

void HighsSearch::keepNodeStart(NodeData& node) {
  LpStartTag tag;
  if (!lp || !beers::DefaultNodeRelaxation::startTag(node.nodeStart, tag))
    return;
  releaseKept(node);
  node.kept = tag;
  lp->keepStart(node.kept);
}

void HighsSearch::releaseKept(NodeData& node) {
  if (node.kept.source == BeersLpSource::kNone) return;
  if (lp) lp->releaseStart(node.kept);
  node.kept = LpStartTag();
}

void HighsSearch::loadNodeLp(HighsLpRelaxation& lpCopy) const {
  lpCopy.setProfiling(mipsolver.profiling_);
  lpCopy.loadModel();
  lpCopy.changeColBoundsRange(0, mipsolver.numCol() - 1,
                              localdom.col_lower_.data(),
                              localdom.col_upper_.data());
  // ... and the node's ROW bounds.  A row-active complementarity branching
  // pins a model row, and loadModel() copies the model's bounds, so without
  // this the fresh LP is a RELAXATION of the node being re-evaluated:
  // evaluateNode() calls flushDomain(localdom), but changedrows_ was already
  // consumed by the earlier flush, so nothing replays the pin.  The bound
  // direction is safe, but currnode.lower_bound, the estimate and any
  // pseudocost observation would then describe a different node.
  // Same NOT OBSERVED caveat as the all-fixed prune in branch() -- this
  // block was reached zero times on 45 curated instances.
  if (mipsolver.numRow() > 0 &&
      (HighsInt)localdom.row_lower_.size() >= mipsolver.numRow())
    lpCopy.changeRowBoundsRange(0, mipsolver.numRow() - 1,
                                localdom.row_lower_.data(),
                                localdom.row_upper_.data());
}

const std::vector<double>* HighsSearch::completeLeafLambda(
    const beers::NodeSolveOutcome& outcome, double& objective) {
  objective = outcome.objective;
  if (outcome.duals == beers::DualMeaning::kJointFeasible) return outcome.point;
  // Lambda completion before a leaf claim: the point's lambda says nothing
  // about joint feasibility, so it is re-derived at the point's fixed
  // primal part (model bounds, minimal violation) before the point may be
  // claimed as a leaf.
  HighsMipSolverData& mipdata = *mipsolver.mipdata_;
  LambdaCleanup& lc = *mipdata.lambda_cleanup_;
  if (lc.built) {
    if (!completionWorker_)
      completionWorker_.reset(new LambdaCleanupWorker());
    // A tree worker's completions are the solve's own work; a heuristic
    // search's LP books nothing.
    LpWorkTally* tally = lp ? lp->workTally() : nullptr;
    completionWorker_->attachWork(tally ? &tally->completion : nullptr);
    completedLeaf_ = *outcome.point;
    double residual;
    if (lc.repairAtFixedPrimal(mipdata.pairModelView(), *outcome.point,
                               *completionWorker_, completedLeaf_, residual)) {
      ++mipdata.counters_.node_lambda_completions_;
      bool integerfeasible;
      objective = checkSol(completedLeaf_, integerfeasible);
      return &completedLeaf_;
    }
  }
  ++mipdata.counters_.node_lambda_completion_failures_;
  return nullptr;
}

HighsSearch::NodeResult HighsSearch::recoverWithJointRelaxation() {
  ++mipsolver.mipdata_->counters_.node_recoveries_;
  HighsLpRelaxation lpCopy(mipsolver);
  // The temporary LP belongs to this search's worker, as every other
  // worker LP: under the parallel lock a candidate it finds goes to the
  // worker's buffer and a dual proof uses the worker's global domain.
  // Without a worker, the LP would call the serial addIncumbent from a
  // worker thread, which writes the master domain while the other
  // workers run.  Set before loadNodeLp, so that loadModel takes the
  // worker's global bounds (the master's at -j 1, where they agree).
  lpCopy.setMipWorker(mipworker);
  // It books where the search's LP books (SolveWork.h).
  lpCopy.setWorkTally(lp ? lp->workTally() : nullptr);
  loadNodeLp(lpCopy);
  const size_t stack_size = nodestack.size();
  std::unique_ptr<beers::NodeRelaxation> outerRelaxation =
      std::move(relaxation_);
  setLpRelaxation(&lpCopy);
  recoveryEvaluation_ = true;
  NodeResult result = evaluateNode();
  if (result == NodeResult::kOpen) result = branch();
  recoveryEvaluation_ = false;
  setRelaxation(std::move(outerRelaxation));
  // The temporary relaxation consumed the changed lists of everything the
  // evaluation and the branching did to the domain (propagation, reduced-
  // cost fixing, the branching itself), so the search's relaxation is
  // handed the whole domain again.
  localdom.markAllChanged();
  syncRelaxation();
  // The starts the temporary relaxation left on the stack describe its LP,
  // not the search's relaxation.
  for (size_t i = stack_size - 1; i < nodestack.size(); ++i)
    nodestack[i].nodeStart = beers::NodeStartHandle();
  return result;
}

// bilevel_lambda_probing: the node solves' work is the probe gates'
// yardstick; the first solve of each evaluation is kept apart from the
// re-solves after a pin round.  The node solve's outcome is booked to
// lambdaProbeWorker_: its work in every evaluation, and in the first
// evaluation of the node only (not in a re-evaluation after pins,
// lprobe_reeval) its work and a call; with the probe statistics on
// (_lpp_stats) also the solve's route and its time since _lpp_c0.
void HighsSearch::tallyLambdaProbeLpWork(
    const beers::NodeSolveOutcome& outcome, const bool lprobe_reeval,
    const bool _lpp_stats,
    const std::chrono::steady_clock::time_point _lpp_c0) {
  lambdaProbeWorker_->lp_ticks_all += outcome.work;
  if (_lpp_stats) {
    const LpSolveRoute r =
        lp ? lp->lastSolveRoute() : LpSolveRoute::kObject;
    lambdaProbeStatsLp(
        r == LpSolveRoute::kSpecialised            ? 1
        : r == LpSolveRoute::kUnanswered ? 2
                                                   : 0,
        !lprobe_reeval, outcome.work,
        std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                      _lpp_c0)
            .count());
  }
  if (!lprobe_reeval) {
    lambdaProbeWorker_->lp_ticks += outcome.work;
    ++lambdaProbeWorker_->lp_calls;
  }
}

// evaluateNode's lambda-probe pin round on the node solve's point (see
// the comment at the call).  kPruned: the pins left the domain infeasible
// and the node is closed (debug-solution check, tree weight, no open
// subtree), the caller returns kBoundExceeding; kReevaluate: pins were
// applied and the caller evaluates the node again; kContinue: no pin.
HighsSearch::PinRoundExit HighsSearch::lambdaProbePinRound(
    const std::vector<double>& point, NodeData& currnode) {
  const bool clean_before = localdom.getChangedCols().empty();
  const HighsMipSolverData& mipdata = *mipsolver.mipdata_;
  const HighsInt npin = lambdaProbeNode(
      *mipdata.lambda_probe_, mipdata.pairModelView(), *lambdaProbeWorker_,
      localdom, point, currnode.domgchgStackPos);
  // The probes' bound changes are undone, but their columns stay on the
  // changed list, which evaluateNode's redcost section reads as
  // "re-evaluate" -- an endless loop.  Nothing is pending unless a pin was
  // applied.
  if (npin == 0 && clean_before && !localdom.infeasible())
    localdom.clearChangedCols();
  if (localdom.infeasible()) {
    mipsolver.mipdata_->debugSolution.nodePruned(localdom);
    localdom.clearChangedCols();
    treeweight += std::ldexp(1.0, 1 - getCurrentDepth());
    currnode.opensubtrees = 0;
    return PinRoundExit::kPruned;
  }
  if (npin > 0) {
    lambdaProbeWorker_->reeval_pending = true;
    return PinRoundExit::kReevaluate;
  }
  return PinRoundExit::kContinue;
}

// A node LP left without an answer (kNotSolved under
// bilevel_simplex_solver=beers-lp: the engine declined it, or a time
// limit, a work limit or an interrupt ended the solve) has no point to
// select a pair from: every branchable pair is offered
// as a rejected-leaf pair, so the node is branched on one of them, which
// loses no solution, instead of being closed.
void HighsSearch::offerPairsOfUnansweredNode(const NodeData& currnode) {
  const bool engine_lp =
      ::beers::util::beers_lp_selected(*mipsolver.options_mip_);
  if (engine_lp && currnode.branchingdecision.column == -1 &&
      relaxation_->lastOutcome().status == beers::NodeSolveStatus::kNotSolved &&
      relaxation_->lastOutcome().point) {
    const HighsInt numpairs =
        mipsolver.mipdata_->pairValuation().numPairs();
    rejectedLeafPairs_.resize(size_t(numpairs));
    std::iota(rejectedLeafPairs_.begin(), rejectedLeafPairs_.end(), 0);
    filterBranchableRejectedPairs(*relaxation_->lastOutcome().point);
  }
}
