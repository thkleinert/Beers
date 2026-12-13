/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Node-relaxation interface of the Beers solver                      */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "beers/node/cut_handover.h"

#include <cstdint>
#include <vector>

#include "beers/node/node_relaxation.h"
#include "mip/BeersCutPool.h"
#include "mip/BeersMipSolverData.h"
#include "mip/BeersMipWorker.h"

using namespace beers::mip;

namespace beers {

// Neither pairs nor the optional cleanup closure classify every dual. A free
// equality multiplier can be disconnected from all paired multipliers, and
// presolve can transform columns. Until there is a complete classification
// for the current model, every column must be treated as possibly dual.
std::vector<uint8_t> nodeCutDualMask(const BeersLp& model,
                                     const LambdaCleanup&) {
  return std::vector<uint8_t>(model.num_col_, 1);
}

namespace {

// Keeps the rows of `cuts` without an entry on a masked column, releases the
// pool reference of every other row; returns the number released.
BeersInt dropRowsOnColumns(BeersCutSet& cuts, const std::vector<uint8_t>& mask,
                           std::deque<BeersCutPool>& cutpools,
                           bool thread_safe) {
  const BeersInt numcuts = cuts.numCuts();
  BeersInt kept = 0, released = 0;
  BeersInt nnz = 0;
  for (BeersInt i = 0; i != numcuts; ++i) {
    bool on_mask = false;
    for (BeersInt k = cuts.ARstart_[i]; k != cuts.ARstart_[i + 1]; ++k)
      if (mask[cuts.ARindex_[k]]) {
        on_mask = true;
        break;
      }
    if (on_mask) {
      cutpools[cuts.cutpools[i]].lpCutRemoved(cuts.cutindices[i], thread_safe);
      ++released;
      continue;
    }
    const BeersInt start = cuts.ARstart_[i];
    const BeersInt end = cuts.ARstart_[i + 1];
    cuts.cutindices[kept] = cuts.cutindices[i];
    cuts.cutpools[kept] = cuts.cutpools[i];
    cuts.lower_[kept] = cuts.lower_[i];
    cuts.upper_[kept] = cuts.upper_[i];
    cuts.ARstart_[kept] = nnz;
    for (BeersInt k = start; k != end; ++k, ++nnz) {
      cuts.ARindex_[nnz] = cuts.ARindex_[k];
      cuts.ARvalue_[nnz] = cuts.ARvalue_[k];
    }
    ++kept;
  }
  cuts.cutindices.resize(kept);
  cuts.cutpools.resize(kept);
  cuts.lower_.resize(kept);
  cuts.upper_.resize(kept);
  cuts.ARstart_.resize(kept + 1);
  cuts.ARstart_[kept] = nnz;
  cuts.ARindex_.resize(nnz);
  cuts.ARvalue_.resize(nnz);
  return released;
}

}  // namespace

void separateCutsForRelaxation(BeersMipWorker& worker, BeersDomain& localdom,
                               NodeRelaxation& relaxation) {
  BeersMipSolverData& mipdata = *worker.getMipSolver().mipdata_;
  const NodeSolveOutcome& outcome = relaxation.lastOutcome();
  const CutRowSupport support = relaxation.cutRowSupport();
  if (support != CutRowSupport::kNone && solved(outcome.status) &&
      outcome.point != nullptr) {
    ++mipdata.node_pool_separations_;
    BeersCutSet cuts;
    worker.getCutPool().separate(*outcome.point, localdom, cuts,
                                 mipdata.feastol, mipdata.cutpools);
    if (&worker.getCutPool() != &mipdata.getCutPool())
      mipdata.getCutPool().separate(*outcome.point, localdom, cuts,
                                    mipdata.feastol, mipdata.cutpools, true);
    if (support == CutRowSupport::kWithoutDualColumns && !cuts.empty())
      mipdata.node_refused_cut_rows_ +=
          dropRowsOnColumns(cuts,
                            nodeCutDualMask(*mipdata.mipsolver.model_,
                                            mipdata.lambda_cleanup_),
                            mipdata.cutpools,
                            mipdata.parallelLockActive());
    if (!cuts.empty()) relaxation.acceptCuts(cuts);
  }
  worker.getCutPool().performAging();
}

}  // namespace beers
