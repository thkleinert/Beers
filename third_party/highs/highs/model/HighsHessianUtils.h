/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file model/HighsHessianUtils.h
 * @brief Class-independent utilities for HiGHS
 */
#ifndef MODEL_HIGHSHESSIANUTILS_H_
#define MODEL_HIGHSHESSIANUTILS_H_

#include <vector>

#include "lp_data/HighsOptions.h"
#include "lp_data/HighsStatus.h"
#include "model/HighsHessian.h"

// class HighsHessian;
// class BeersOptions;

using std::vector;

HighsStatus assessHessian(HighsHessian& hessian, const BeersOptions& options);
HighsStatus assessHessianDimensions(const BeersOptions& options,
                                    HighsHessian& hessian);
void completeHessianDiagonal(const BeersOptions& options,
                             HighsHessian& hessian);
bool okHessianDiagonal(const BeersOptions& options, HighsHessian& hessian,
                       const ObjSense sense = ObjSense::kMinimize);
HighsStatus normaliseHessian(const BeersOptions& options,
                             HighsHessian& hessian);
HighsStatus extractTriangularHessian(const BeersOptions& options,
                                     HighsHessian& hessian);
void completeHessian(const HighsInt full_dim, HighsHessian& hessian);

void reportHessian(const HighsLogOptions& log_options, const HighsInt dim,
                   const HighsInt num_nz, const HighsInt* start,
                   const HighsInt* index, const double* value);

void userScaleHessian(HighsHessian& hessian, HighsUserScaleData& data,
                      const bool apply = true);
#endif  // MODEL_HIGHSHESSIANUTILS_H_
