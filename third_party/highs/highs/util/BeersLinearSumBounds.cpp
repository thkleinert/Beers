/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#include "util/BeersLinearSumBounds.h"

#include <algorithm>

void BeersLinearSumBounds::add(BeersInt sum, BeersInt var, double coefficient) {
  handleVarUpper(sum, coefficient, varUpper[var], BeersInt{1});
  handleVarLower(sum, coefficient, varLower[var], BeersInt{1});
  handleImplVarUpper(sum, coefficient, getImplVarUpper(sum, var), BeersInt{1});
  handleImplVarLower(sum, coefficient, getImplVarLower(sum, var), BeersInt{1});
}

void BeersLinearSumBounds::remove(BeersInt sum, BeersInt var,
                                  double coefficient) {
  handleVarUpper(sum, coefficient, varUpper[var], BeersInt{-1});
  handleVarLower(sum, coefficient, varLower[var], BeersInt{-1});
  handleImplVarUpper(sum, coefficient, getImplVarUpper(sum, var), BeersInt{-1});
  handleImplVarLower(sum, coefficient, getImplVarLower(sum, var), BeersInt{-1});
}

void BeersLinearSumBounds::updatedVarUpper(BeersInt sum, BeersInt var,
                                           double coefficient,
                                           double oldVarUpper) {
  handleVarUpper(sum, coefficient, oldVarUpper, BeersInt{-1});
  handleVarUpper(sum, coefficient, varUpper[var], BeersInt{1});
  updatedImplVarUpper(sum, var, coefficient, oldVarUpper, implVarUpper[var],
                      implVarUpperSource[var]);
}

void BeersLinearSumBounds::updatedVarLower(BeersInt sum, BeersInt var,
                                           double coefficient,
                                           double oldVarLower) {
  handleVarLower(sum, coefficient, oldVarLower, BeersInt{-1});
  handleVarLower(sum, coefficient, varLower[var], BeersInt{1});
  updatedImplVarLower(sum, var, coefficient, oldVarLower, implVarLower[var],
                      implVarLowerSource[var]);
}

void BeersLinearSumBounds::updatedImplVarUpper(BeersInt sum, BeersInt var,
                                               double coefficient,
                                               double oldImplVarUpper,
                                               BeersInt oldImplVarUpperSource) {
  updatedImplVarUpper(sum, var, coefficient, varUpper[var], oldImplVarUpper,
                      oldImplVarUpperSource);
}

void BeersLinearSumBounds::updatedImplVarLower(BeersInt sum, BeersInt var,
                                               double coefficient,
                                               double oldImplVarLower,
                                               BeersInt oldImplVarLowerSource) {
  updatedImplVarLower(sum, var, coefficient, varLower[var], oldImplVarLower,
                      oldImplVarLowerSource);
}

double BeersLinearSumBounds::getResidualSumLower(BeersInt sum, BeersInt var,
                                                 double coefficient,
                                                 BeersInt boundVar,
                                                 double boundVarCoefficient,
                                                 double boundVarValue) const {
  BeersCDouble activity = sumLower[sum];
  BeersInt numInfs = numInfSumLower[sum];
  residual(
      numInfs, activity,
      (coefficient > 0 ? getImplVarLower(sum, var) : getImplVarUpper(sum, var)),
      coefficient, boundVar, boundVarCoefficient,
      (boundVar != -1
           ? (boundVarCoefficient > 0 ? getImplVarLower(sum, boundVar)
                                      : getImplVarUpper(sum, boundVar))
           : kBeersInf),
      boundVarValue);
  return (numInfs == 0 ? static_cast<double>(activity) : -kBeersInf);
}

double BeersLinearSumBounds::getResidualSumUpper(BeersInt sum, BeersInt var,
                                                 double coefficient,
                                                 BeersInt boundVar,
                                                 double boundVarCoefficient,
                                                 double boundVarValue) const {
  BeersCDouble activity = sumUpper[sum];
  BeersInt numInfs = numInfSumUpper[sum];
  residual(
      numInfs, activity,
      (coefficient < 0 ? getImplVarLower(sum, var) : getImplVarUpper(sum, var)),
      coefficient, boundVar, boundVarCoefficient,
      (boundVar != -1
           ? (boundVarCoefficient < 0 ? getImplVarLower(sum, boundVar)
                                      : getImplVarUpper(sum, boundVar))
           : kBeersInf),
      boundVarValue);
  return (numInfs == 0 ? static_cast<double>(activity) : kBeersInf);
}

double BeersLinearSumBounds::getResidualSumLowerOrig(
    BeersInt sum, BeersInt var, double coefficient, BeersInt boundVar,
    double boundVarCoefficient, double boundVarValue) const {
  BeersCDouble activity = sumLowerOrig[sum];
  BeersInt numInfs = numInfSumLowerOrig[sum];
  residual(numInfs, activity, (coefficient > 0 ? varLower[var] : varUpper[var]),
           coefficient, boundVar, boundVarCoefficient,
           (boundVar != -1 ? (boundVarCoefficient > 0 ? varLower[boundVar]
                                                      : varUpper[boundVar])
                           : kBeersInf),
           boundVarValue);
  return (numInfs == 0 ? static_cast<double>(activity) : -kBeersInf);
}

double BeersLinearSumBounds::getResidualSumUpperOrig(
    BeersInt sum, BeersInt var, double coefficient, BeersInt boundVar,
    double boundVarCoefficient, double boundVarValue) const {
  BeersCDouble activity = sumUpperOrig[sum];
  BeersInt numInfs = numInfSumUpperOrig[sum];
  residual(numInfs, activity, (coefficient < 0 ? varLower[var] : varUpper[var]),
           coefficient, boundVar, boundVarCoefficient,
           (boundVar != -1 ? (boundVarCoefficient < 0 ? varLower[boundVar]
                                                      : varUpper[boundVar])
                           : kBeersInf),
           boundVarValue);
  return (numInfs == 0 ? static_cast<double>(activity) : kBeersInf);
}

void BeersLinearSumBounds::shrink(const std::vector<BeersInt>& newIndices,
                                  BeersInt newSize) {
  for (size_t i = 0; i != newIndices.size(); ++i) {
    if (newIndices[i] != -1) {
      sumLower[newIndices[i]] = sumLower[i];
      sumUpper[newIndices[i]] = sumUpper[i];
      numInfSumLower[newIndices[i]] = numInfSumLower[i];
      numInfSumUpper[newIndices[i]] = numInfSumUpper[i];
      sumLowerOrig[newIndices[i]] = sumLowerOrig[i];
      sumUpperOrig[newIndices[i]] = sumUpperOrig[i];
      numInfSumLowerOrig[newIndices[i]] = numInfSumLowerOrig[i];
      numInfSumUpperOrig[newIndices[i]] = numInfSumUpperOrig[i];
    }
  }

  sumLower.resize(newSize);
  sumUpper.resize(newSize);
  numInfSumLower.resize(newSize);
  numInfSumUpper.resize(newSize);
  sumLowerOrig.resize(newSize);
  sumUpperOrig.resize(newSize);
  numInfSumLowerOrig.resize(newSize);
  numInfSumUpperOrig.resize(newSize);
}

double BeersLinearSumBounds::getImplVarUpper(BeersInt sum, BeersInt var) const {
  return getImplVarUpper(sum, varUpper[var], implVarUpper[var],
                         implVarUpperSource[var]);
}

double BeersLinearSumBounds::getImplVarLower(BeersInt sum, BeersInt var) const {
  return getImplVarLower(sum, varLower[var], implVarLower[var],
                         implVarLowerSource[var]);
}

double BeersLinearSumBounds::getImplVarUpper(
    BeersInt sum, double myVarUpper, double myImplVarUpper,
    BeersInt myImplVarUpperSource) const {
  return (myImplVarUpperSource == sum ? myVarUpper
                                      : std::min(myImplVarUpper, myVarUpper));
}

double BeersLinearSumBounds::getImplVarLower(
    BeersInt sum, double myVarLower, double myImplVarLower,
    BeersInt myImplVarLowerSource) const {
  return (myImplVarLowerSource == sum ? myVarLower
                                      : std::max(myImplVarLower, myVarLower));
}

void BeersLinearSumBounds::update(BeersInt& numInfs, BeersCDouble& activity,
                                  BeersInt direction, double bound,
                                  double coefficient) const {
  if (std::abs(bound) != kBeersInf)
    activity += direction * static_cast<BeersCDouble>(bound) * coefficient;
  else
    numInfs += direction;
}

void BeersLinearSumBounds::update(BeersInt& numInfs, BeersCDouble& activity,
                                  double oldBound, double newBound,
                                  double coefficient) const {
  if (oldBound == newBound) return;
  update(numInfs, activity, BeersInt{-1}, oldBound, coefficient);
  update(numInfs, activity, BeersInt{1}, newBound, coefficient);
}

void BeersLinearSumBounds::residual(BeersInt& numInfs, BeersCDouble& activity,
                                    double varBound, double coefficient,
                                    BeersInt boundVar,
                                    double boundVarCoefficient,
                                    double oldBoundVarBound,
                                    double newBoundVarBound) const {
  // remove contribution of 'var'
  update(numInfs, activity, BeersInt{-1}, varBound, coefficient);
  // update contribution of 'boundVar'
  if (boundVar != -1)
    update(numInfs, activity, oldBoundVarBound, newBoundVarBound,
           boundVarCoefficient);
}

void BeersLinearSumBounds::handleVarUpper(BeersInt sum, double coefficient,
                                          double myVarUpper,
                                          BeersInt direction) {
  update(coefficient > 0 ? numInfSumUpperOrig[sum] : numInfSumLowerOrig[sum],
         coefficient > 0 ? sumUpperOrig[sum] : sumLowerOrig[sum], direction,
         myVarUpper, coefficient);
}

void BeersLinearSumBounds::handleVarLower(BeersInt sum, double coefficient,
                                          double myVarLower,
                                          BeersInt direction) {
  update(coefficient > 0 ? numInfSumLowerOrig[sum] : numInfSumUpperOrig[sum],
         coefficient > 0 ? sumLowerOrig[sum] : sumUpperOrig[sum], direction,
         myVarLower, coefficient);
}

void BeersLinearSumBounds::handleImplVarUpper(BeersInt sum, double coefficient,
                                              double myImplVarUpper,
                                              BeersInt direction) {
  update(coefficient > 0 ? numInfSumUpper[sum] : numInfSumLower[sum],
         coefficient > 0 ? sumUpper[sum] : sumLower[sum], direction,
         myImplVarUpper, coefficient);
}

void BeersLinearSumBounds::handleImplVarLower(BeersInt sum, double coefficient,
                                              double myImplVarLower,
                                              BeersInt direction) {
  update(coefficient > 0 ? numInfSumLower[sum] : numInfSumUpper[sum],
         coefficient > 0 ? sumLower[sum] : sumUpper[sum], direction,
         myImplVarLower, coefficient);
}

void BeersLinearSumBounds::updatedImplVarUpper(BeersInt sum, BeersInt var,
                                               double coefficient,
                                               double oldVarUpper,
                                               double oldImplVarUpper,
                                               BeersInt oldImplVarUpperSource) {
  double oldVUpper =
      getImplVarUpper(sum, oldVarUpper, oldImplVarUpper, oldImplVarUpperSource);
  double vUpper = getImplVarUpper(sum, var);

  if (vUpper == oldVUpper) return;

  handleImplVarUpper(sum, coefficient, oldVUpper, BeersInt{-1});
  handleImplVarUpper(sum, coefficient, vUpper, BeersInt{1});
}

void BeersLinearSumBounds::updatedImplVarLower(BeersInt sum, BeersInt var,
                                               double coefficient,
                                               double oldVarLower,
                                               double oldImplVarLower,
                                               BeersInt oldImplVarLowerSource) {
  double oldVLower =
      getImplVarLower(sum, oldVarLower, oldImplVarLower, oldImplVarLowerSource);
  double vLower = getImplVarLower(sum, var);

  if (vLower == oldVLower) return;

  handleImplVarLower(sum, coefficient, oldVLower, BeersInt{-1});
  handleImplVarLower(sum, coefficient, vLower, BeersInt{1});
}
