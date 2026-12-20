// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The services of BeersSimplex beyond its solves (see BeersSimplex.h):
// what the object reads of an optimal basis after a solve. Each is the
// routes-host part's while the routes hold the live factor, else the
// own-engine part's.
#include <cstdint>
#include <vector>

#include "beers/lp_data/Highs.h"
#include "beers/lp_iface/BeersSimplex.h"

bool BeersSimplex::hasInvert() const {
  // The routes' live state, while they hold one
  bool has = false;
  if (routes_host_.hasFactorization(has)) return has;
  return engine_.ownInvert();
}

const HighsInt* BeersSimplex::basicIndex() const {
  if (routes_host_.hasLive()) return routes_host_.basicIndex();
  return engine_.basicIndex();
}

bool BeersSimplex::isNonbasic(const HighsInt var) const {
  if (routes_host_.hasLive()) return routes_host_.isNonbasic(var);
  return engine_.isNonbasic(var);
}

void BeersSimplex::basisSolve(const HighsLp& lp, HVector& vector,
                              const bool transpose) {
  engine_.basisSolve(lp, vector, transpose);
}

void BeersSimplex::basisInverseRow(const HighsLp& lp, const HighsInt row,
                                   const double value, HVector& row_ep) {
  row_ep.clear();
  if (routes_host_.hasLive()) {
    routes_host_.basisInverseRow(row, value, row_ep);
    return;
  }
  engine_.basisInverseRow(lp, row, value, row_ep);
}

HighsRayRecord& BeersSimplex::dualRayRecord() {
  routes_host_.readRouteRay(dual_ray_);
  return dual_ray_;
}

void BeersSimplex::dualRaySparse(const HighsLp& lp, HVector& row_ep) {
  const HighsInt m = lp.num_row_;
  row_ep.clear();
  if (routes_host_.routeRayHeld()) {
    routes_host_.dualRaySparse(row_ep);
    return;
  }
  if (dual_ray_.value.size() != size_t(m)) return;
  for (HighsInt i = 0; i < m; ++i)
    if (dual_ray_.value[size_t(i)] != 0) {
      row_ep.array[size_t(i)] = dual_ray_.value[size_t(i)];
      row_ep.index[size_t(row_ep.count++)] = i;
    }
}

double BeersSimplex::basisCondition(const HighsLp& lp, const bool exact,
                                    const bool /*report*/) const {
  // The routes' live factor, while they hold one (as hasInvert); the two
  // forms of the condition differ (LpEngineConventions.h)
  bool routes_factor = false;
  if (routes_host_.hasFactorization(routes_factor))
    return routes_factor ? routes_host_.basisCondition(lp) : kHighsInf;
  return engine_.basisCondition(lp, exact);
}

void BeersSimplex::clearRayRecords() {
  dual_ray_.clear();
  primal_ray_.clear();
}

bool BeersSimplex::hasIterateToGet() const {
  return routes_host_.hintedIterateSaved() || engine_.hasSaved();
}

void BeersSimplex::putIterate() {
  // The routes keep their live state as the saved one
  if (routes_host_.saveIterate()) return;
  engine_.putIterate();
}

HighsStatus BeersSimplex::getIterate(HighsLp& lp, HighsBasis& basis) {
  // The saved state is live again: the object's basis is its (pending)
  if (routes_host_.restoreIterate()) return HighsStatus::kOk;
  return engine_.getIterate(lp, basis);
}

void BeersSimplex::reportStats(FILE* file) const {
  if (file) engine_.stats().report(file, "Beers LP engine");
}

bool BeersSimplex::retainedDataOk(const HighsLp& /*lp*/) const { return true; }

bool BeersSimplex::factorRowCompatible(const HighsInt num_row) const {
  return engine_.factorRowCompatible(num_row);
}

// The dual steepest-edge weights of the factor the other services serve
// (as hasInvert and basicIndex: the routes' live state while they hold
// one, else the engine's own state), by basis position. They are the
// engine's weights as its last solve left them: in the engine's scaled
// units (power-of-two equilibration of its own), exact or updated as its
// weight rule keeps them, as the HiGHS simplex's weights are its own scaled
// ones.
const double* BeersSimplex::dualEdgeWeights() const {
  const double* weights = nullptr;
  if (routes_host_.dualEdgeWeights(weights)) return weights;
  return engine_.dualEdgeWeights();
}

bool BeersSimplex::hasIterateToPut() const {
  return routes_host_.hasLive() || hasInvert();
}

bool BeersSimplex::basisInverseRowDense(const HighsLp& lp, const HighsInt row,
                                        double* row_vector,
                                        HighsStatus& status) {
  return routes_host_.basisInverseRowDense(lp, row, row_vector, status);
}

bool BeersSimplex::reducedRow(const HighsLp& lp, const HighsInt row,
                              const double* basis_inverse_row,
                              double* row_vector, HighsInt* num_nz,
                              HighsInt* indices, HighsStatus& status) {
  return routes_host_.reducedRow(lp, row, basis_inverse_row, row_vector,
                                 num_nz, indices, status);
}

bool BeersSimplex::reducedColumn(const HighsLp& lp, const HighsInt col,
                                 double* col_vector, HighsInt* num_nz,
                                 HighsInt* indices, HighsStatus& status) {
  return routes_host_.reducedColumn(lp, col, col_vector, num_nz, indices,
                                    status);
}
