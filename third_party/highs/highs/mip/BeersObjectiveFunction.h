/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_OBJECTIVE_FUNCTION_H_
#define BEERS_OBJECTIVE_FUNCTION_H_

#include <algorithm>
#include <cassert>
#include <vector>

#include "util/BeersInt.h"

class BeersCliqueTable;
class BeersDomain;
class BeersLp;
class BeersMipSolver;

class BeersObjectiveFunction {
  const BeersMipSolver* mipsolver;
  const BeersLp* model;
  double objIntScale;
  BeersInt numIntegral;
  BeersInt numBinary;
  std::vector<BeersInt> objectiveNonzeros;
  std::vector<double> objectiveVals;
  std::vector<BeersInt> cliquePartitionStart;
  std::vector<BeersInt> colToPartition;

 public:
  BeersObjectiveFunction(const BeersMipSolver& mipsolver);

  void setupCliquePartition(const BeersDomain& globaldom,
                            BeersCliqueTable& cliqueTable);

  void checkIntegrality(double epsilon);

  /// returns the vector of column indices with nonzero objective value
  /// They will be ordered so that binary columns come first
  const std::vector<BeersInt>& getObjectiveNonzeros() const {
    return objectiveNonzeros;
  }

  const std::vector<double>& getObjectiveValuesPacked() const {
    return objectiveVals;
  }

  BeersInt getNumBinariesInObjective() const { return numBinary; }

  const std::vector<BeersInt>& getCliquePartitionStarts() const {
    return cliquePartitionStart;
  }

  BeersInt getNumCliquePartitions() const {
    return cliquePartitionStart.size() - 1;
  }

  BeersInt getColCliquePartition(BeersInt col) const {
    return colToPartition[col];
  }

  double integralScale() const { return objIntScale; }

  bool isIntegral() const { return objIntScale != 0.0; }

  bool isZero() const { return objectiveNonzeros.empty(); }
};

#endif
