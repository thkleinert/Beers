/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file ipm/IpxWrapper.h
 * @brief
 */
#ifndef IPM_IPX_WRAPPER_H_
#define IPM_IPX_WRAPPER_H_

#include <algorithm>
#include <cassert>

#include "ipm/IpxSolution.h"
#include "ipm/ipx/ipx_status.h"
#include "ipm/ipx/lp_solver.h"
#include "lp_data/BeersSolution.h"

BeersStatus solveLpIpx(BeersLpSolverObject& solver_object);

BeersStatus solveLpIpx(const BeersOptions& options, BeersTimer& timer,
                       const BeersLp& lp, BeersBasis& beers_basis,
                       BeersSolution& beers_solution,
                       BeersModelStatus& model_status, BeersInfo& beers_info,
                       BeersCallback& callback);

void fillInIpxData(const BeersLp& lp, ipx::Int& num_col, ipx::Int& num_row,
                   double& offset, std::vector<double>& obj,
                   std::vector<double>& col_lb, std::vector<double>& col_ub,
                   std::vector<ipx::Int>& Ap, std::vector<ipx::Int>& Ai,
                   std::vector<double>& Ax, std::vector<double>& rhs,
                   std::vector<char>& constraint_type);

void fillInRhsAndConstraints(const BeersLp& lp, std::vector<double>& rhs,
                             std::vector<char>& constraint_type);

BeersStatus reportIpxSolveStatus(const BeersOptions& options,
                                 const ipx::Int solve_status,
                                 const ipx::Int error_flag);

BeersStatus reportIpxIpmCrossoverStatus(const BeersOptions& options,
                                        const ipx::Int status,
                                        const bool ipm_status);

bool ipxStatusError(const bool status_error, const BeersOptions& options,
                    const std::string& solver, const std::string& message,
                    const int value = -1);

bool illegalIpxSolvedStatus(const ipx::Info& ipx_info,
                            const BeersOptions& options);

bool illegalIpxStoppedIpmStatus(const ipx::Info& ipx_info,
                                const BeersOptions& options);

bool illegalIpxStoppedCrossoverStatus(const ipx::Info& ipx_info,
                                      const BeersOptions& options);

void reportIpmNoProgress(const BeersOptions& options,
                         const ipx::Info& ipx_info);

void getBeersNonVertexSolution(const BeersOptions& options, const BeersLp& lp,
                               const ipx::Int num_col, const ipx::Int num_row,
                               const std::vector<double>& rhs,
                               const std::vector<char>& constraint_type,
                               const ipx::LpSolver& lps,
                               const BeersModelStatus model_status,
                               BeersSolution& beers_solution);

void reportSolveData(const BeersLogOptions& log_options,
                     const ipx::Info& ipx_info);
#endif
