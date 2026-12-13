/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file model/BeersHessianUtils.h
 * @brief Class-independent utilities for HiGHS
 */
#ifndef MODEL_BEERSHESSIANUTILS_H_
#define MODEL_BEERSHESSIANUTILS_H_

#include <vector>

#include "lp_data/BeersOptions.h"
#include "lp_data/BeersStatus.h"
#include "model/BeersHessian.h"

// class BeersHessian;
// class BeersOptions;

using std::vector;

BeersStatus assessHessian(BeersHessian& hessian, const BeersOptions& options);
BeersStatus assessHessianDimensions(const BeersOptions& options,
                                    BeersHessian& hessian);
void completeHessianDiagonal(const BeersOptions& options,
                             BeersHessian& hessian);
bool okHessianDiagonal(const BeersOptions& options, BeersHessian& hessian,
                       const ObjSense sense = ObjSense::kMinimize);
BeersStatus normaliseHessian(const BeersOptions& options,
                             BeersHessian& hessian);
BeersStatus extractTriangularHessian(const BeersOptions& options,
                                     BeersHessian& hessian);
void completeHessian(const BeersInt full_dim, BeersHessian& hessian);

void reportHessian(const BeersLogOptions& log_options, const BeersInt dim,
                   const BeersInt num_nz, const BeersInt* start,
                   const BeersInt* index, const double* value);

void userScaleHessian(BeersHessian& hessian, BeersUserScaleData& data,
                      const bool apply = true);
#endif  // MODEL_BEERSHESSIANUTILS_H_
