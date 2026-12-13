/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file util/BeersLinearSumBounds.h
 * @brief Data structure to compute and update bounds on a linear sum of
 * variables with finite or infinite bounds
 */

#ifndef BEERS_LINEAR_SUM_BOUNDS_H_
#define BEERS_LINEAR_SUM_BOUNDS_H_

#include <vector>

#include "lp_data/HConst.h"
#include "util/BeersCDouble.h"

class BeersLinearSumBounds {
  std::vector<BeersCDouble> sumLowerOrig;
  std::vector<BeersCDouble> sumUpperOrig;
  std::vector<BeersInt> numInfSumLowerOrig;
  std::vector<BeersInt> numInfSumUpperOrig;
  std::vector<BeersCDouble> sumLower;
  std::vector<BeersCDouble> sumUpper;
  std::vector<BeersInt> numInfSumLower;
  std::vector<BeersInt> numInfSumUpper;
  const double* varLower;
  const double* varUpper;
  const double* implVarLower;
  const double* implVarUpper;
  const BeersInt* implVarLowerSource;
  const BeersInt* implVarUpperSource;

 public:
  void setNumSums(BeersInt numSums) {
    numInfSumLower.resize(numSums);
    numInfSumUpper.resize(numSums);
    sumLower.resize(numSums);
    sumUpper.resize(numSums);
    numInfSumLowerOrig.resize(numSums);
    numInfSumUpperOrig.resize(numSums);
    sumLowerOrig.resize(numSums);
    sumUpperOrig.resize(numSums);
  }

  void setBoundArrays(const double* varLower, const double* varUpper,
                      const double* implVarLower, const double* implVarUpper,
                      const BeersInt* implVarLowerSource,
                      const BeersInt* implVarUpperSource) {
    this->varLower = varLower;
    this->varUpper = varUpper;
    this->implVarLower = implVarLower;
    this->implVarUpper = implVarUpper;
    this->implVarLowerSource = implVarLowerSource;
    this->implVarUpperSource = implVarUpperSource;
  }

  void sumScaled(BeersInt sum, double scale) {
    sumLowerOrig[sum] *= scale;
    sumUpperOrig[sum] *= scale;
    sumLower[sum] *= scale;
    sumUpper[sum] *= scale;

    if (scale < 0) {
      std::swap(sumLower[sum], sumUpper[sum]);
      std::swap(sumLowerOrig[sum], sumUpperOrig[sum]);
      std::swap(numInfSumLower[sum], numInfSumUpper[sum]);
      std::swap(numInfSumLowerOrig[sum], numInfSumUpperOrig[sum]);
    }
  }

  void add(BeersInt sum, BeersInt var, double coefficient);

  void remove(BeersInt sum, BeersInt var, double coefficient);

  void updatedVarUpper(BeersInt sum, BeersInt var, double coefficient,
                       double oldVarUpper);

  void updatedVarLower(BeersInt sum, BeersInt var, double coefficient,
                       double oldVarLower);

  void updatedImplVarUpper(BeersInt sum, BeersInt var, double coefficient,
                           double oldImplVarUpper,
                           BeersInt oldImplVarUpperSource);

  void updatedImplVarLower(BeersInt sum, BeersInt var, double coefficient,
                           double oldImplVarLower,
                           BeersInt oldImplVarLowerSource);

  double getResidualSumLower(BeersInt sum, BeersInt var, double coefficient,
                             BeersInt boundVar = -1,
                             double boundVarCoefficient = -kBeersInf,
                             double boundVarValue = -kBeersInf) const;

  double getResidualSumUpper(BeersInt sum, BeersInt var, double coefficient,
                             BeersInt boundVar = -1,
                             double boundVarCoefficient = -kBeersInf,
                             double boundVarValue = -kBeersInf) const;

  double getResidualSumLowerOrig(BeersInt sum, BeersInt var, double coefficient,
                                 BeersInt boundVar = -1,
                                 double boundVarCoefficient = -kBeersInf,
                                 double boundVarValue = -kBeersInf) const;

  double getResidualSumUpperOrig(BeersInt sum, BeersInt var, double coefficient,
                                 BeersInt boundVar = -1,
                                 double boundVarCoefficient = -kBeersInf,
                                 double boundVarValue = -kBeersInf) const;

  template <typename T = double>
  double getSumLowerOrig(BeersInt sum, T offset = T()) const {
    return numInfSumLowerOrig[sum] == 0
               ? static_cast<double>(sumLowerOrig[sum] +
                                     static_cast<BeersCDouble>(offset))
               : -kBeersInf;
  }

  template <typename T = double>
  double getSumUpperOrig(BeersInt sum, T offset = T()) const {
    return numInfSumUpperOrig[sum] == 0
               ? static_cast<double>(sumUpperOrig[sum] +
                                     static_cast<BeersCDouble>(offset))
               : kBeersInf;
  }

  template <typename T = double>
  double getSumLower(BeersInt sum, T offset = T()) const {
    return numInfSumLower[sum] == 0
               ? static_cast<double>(sumLower[sum] +
                                     static_cast<BeersCDouble>(offset))
               : -kBeersInf;
  }

  template <typename T = double>
  double getSumUpper(BeersInt sum, T offset = T()) const {
    return numInfSumUpper[sum] == 0
               ? static_cast<double>(sumUpper[sum] +
                                     static_cast<BeersCDouble>(offset))
               : kBeersInf;
  }

  BeersInt getNumInfSumLower(BeersInt sum) const { return numInfSumLower[sum]; }

  BeersInt getNumInfSumUpper(BeersInt sum) const { return numInfSumUpper[sum]; }

  BeersInt getNumInfSumLowerOrig(BeersInt sum) const {
    return numInfSumLowerOrig[sum];
  }

  BeersInt getNumInfSumUpperOrig(BeersInt sum) const {
    return numInfSumUpperOrig[sum];
  }

  void shrink(const std::vector<BeersInt>& newIndices, BeersInt newSize);

  double getImplVarUpper(BeersInt sum, BeersInt var) const;

  double getImplVarLower(BeersInt sum, BeersInt var) const;

 private:
  double getImplVarUpper(BeersInt sum, double myVarUpper, double myImplVarUpper,
                         BeersInt myImplVarUpperSource) const;

  double getImplVarLower(BeersInt sum, double myVarLower, double myImplVarLower,
                         BeersInt myImplVarLowerSource) const;

  void update(BeersInt& numInf, BeersCDouble& activity, BeersInt direction,
              double bound, double coefficient) const;

  void update(BeersInt& numInfs, BeersCDouble& activity, double oldBound,
              double newBound, double coefficient) const;

  void residual(BeersInt& numInfs, BeersCDouble& activity, double oldVarBound,
                double coefficient, BeersInt boundVar = -1,
                double boundVarCoefficient = kBeersInf,
                double oldBoundVarBound = kBeersInf,
                double newBoundVarBound = kBeersInf) const;

  void handleVarUpper(BeersInt sum, double coefficient, double myVarUpper,
                      BeersInt direction);

  void handleVarLower(BeersInt sum, double coefficient, double myVarLower,
                      BeersInt direction);

  void handleImplVarUpper(BeersInt sum, double coefficient,
                          double myImplVarUpper, BeersInt direction);

  void handleImplVarLower(BeersInt sum, double coefficient,
                          double myImplVarLower, BeersInt direction);

  void updatedImplVarUpper(BeersInt sum, BeersInt var, double coefficient,
                           double oldVarUpper, double oldImplVarUpper,
                           BeersInt oldImplVarUpperSource);

  void updatedImplVarLower(BeersInt sum, BeersInt var, double coefficient,
                           double oldVarLower, double oldImplVarLower,
                           BeersInt oldImplVarLowerSource);
};

#endif
