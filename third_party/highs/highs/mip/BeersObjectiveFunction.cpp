/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#include "mip/BeersObjectiveFunction.h"

#include <numeric>

#include "../extern/pdqsort/pdqsort.h"
#include "lp_data/BeersLp.h"
#include "mip/BeersCliqueTable.h"
#include "mip/BeersDomain.h"
#include "mip/BeersMipSolverData.h"
#include "util/BeersIntegers.h"

BeersObjectiveFunction::BeersObjectiveFunction(const BeersMipSolver& mipsolver)
    : mipsolver(&mipsolver), model(mipsolver.model_) {
  objectiveNonzeros.reserve(model->num_col_);

  for (BeersInt i = 0; i < model->num_col_; ++i) {
    if (model->col_cost_[i] != 0.0) {
      objectiveNonzeros.push_back(i);
    }
  }

  colToPartition.resize(model->num_col_, -1);
  cliquePartitionStart.resize(1);

  if (objectiveNonzeros.empty()) {
    numBinary = 0;
    numIntegral = 0;
    objIntScale = 1.0;
    return;
  }

  numIntegral = std::partition(
                    objectiveNonzeros.begin(), objectiveNonzeros.end(),
                    [&](BeersInt i) { return !mipsolver.isColContinuous(i); }) -
                objectiveNonzeros.begin();

  if (numIntegral == 0)
    numBinary = 0;
  else
    numBinary =
        std::partition(objectiveNonzeros.begin(),
                       objectiveNonzeros.begin() + numIntegral,
                       [&](BeersInt i) {
                         return mipsolver.model_->col_lower_[i] == 0.0 &&
                                mipsolver.model_->col_upper_[i] == 1.0;
                       }) -
        objectiveNonzeros.begin();

  objectiveVals.reserve(objectiveNonzeros.size());
  for (BeersInt i : objectiveNonzeros)
    objectiveVals.push_back(model->col_cost_[i]);

  objIntScale = 0.0;
}

void BeersObjectiveFunction::setupCliquePartition(
    const BeersDomain& globaldom, BeersCliqueTable& cliqueTable) {
  // skip if not more than 1 binary column is present
  if (numBinary <= 1) return;

  std::vector<BeersCliqueTable::CliqueVar> clqvars;

  auto binaryEnd = objectiveNonzeros.begin() + numBinary;

  for (auto it = objectiveNonzeros.begin(); it != binaryEnd; ++it) {
    BeersInt col = *it;
    clqvars.emplace_back(col, model->col_cost_[col] < 0.0);
  }

  cliqueTable.cliquePartition(model->col_cost_, clqvars, cliquePartitionStart,
                              mipsolver);
  BeersInt numPartitions = cliquePartitionStart.size() - 1;
  if (numPartitions == numBinary)
    cliquePartitionStart.resize(1);
  else {
    BeersInt p = 0;
    BeersInt k = 0;

    for (BeersInt i = 0; i < numPartitions; ++i) {
      if (cliquePartitionStart[i + 1] - cliquePartitionStart[i] == 1) continue;

      cliquePartitionStart[p] = k;

      for (BeersInt j = cliquePartitionStart[i];
           j < cliquePartitionStart[i + 1]; ++j) {
        colToPartition[clqvars[j].col] = k++;
      }

      ++p;
    }

    cliquePartitionStart[p] = k;
    cliquePartitionStart.resize(p + 1);

    pdqsort(objectiveNonzeros.begin(), objectiveNonzeros.begin() + numBinary,
            [&](BeersInt i, BeersInt j) {
              return std::make_pair((BeersUInt)colToPartition[i],
                                    BeersHashHelpers::hash(i)) <
                     std::make_pair((BeersUInt)colToPartition[j],
                                    BeersHashHelpers::hash(j));
            });

    for (BeersInt i = 0; i < numBinary; ++i)
      objectiveVals[i] = model->col_cost_[objectiveNonzeros[i]];
  }
}

void BeersObjectiveFunction::checkIntegrality(double epsilon) {
  if (numIntegral == (BeersInt)objectiveNonzeros.size()) {
    if (numIntegral) {
      objIntScale =
          BeersIntegers::integralScale(objectiveVals, epsilon, epsilon);
      if (objIntScale * kBeersTiny > epsilon) objIntScale = 0.0;
    } else
      objIntScale = 1.0;
  }
}
