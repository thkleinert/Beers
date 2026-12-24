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
#include "lp_data/HighsSolution.h"

// The deterministic work of an IPX solve (interior point and crossover), in
// simplex ticks: per linear solver iteration and entry, row and column of
// the model IPX solves, per entry visited computing a tableau row, and per
// LU operation (beers/docs/determinism.md, "IPX and crossover work").
constexpr double kIpxTicksPerKktEntry = 0.37;
constexpr double kIpxTicksPerTableauRowEntry = 0.30;
constexpr double kIpxTicksPerLuOperation = 1.2;
double ipxWork(const ipx::Info& info);

HighsStatus solveLpIpx(HighsLpSolverObject& solver_object);

// Adds the solve's work (ipxWork) to `ipx_work`.
HighsStatus solveLpIpx(const BeersOptions& options, HighsTimer& timer,
                       const HighsLp& lp, HighsBasis& highs_basis,
                       HighsSolution& highs_solution,
                       HighsModelStatus& model_status, HighsInfo& highs_info,
                       HighsCallback& callback, double& ipx_work);

void fillInIpxData(const HighsLp& lp, ipx::Int& num_col, ipx::Int& num_row,
                   double& offset, std::vector<double>& obj,
                   std::vector<double>& col_lb, std::vector<double>& col_ub,
                   std::vector<ipx::Int>& Ap, std::vector<ipx::Int>& Ai,
                   std::vector<double>& Ax, std::vector<double>& rhs,
                   std::vector<char>& constraint_type);

void fillInRhsAndConstraints(const HighsLp& lp, std::vector<double>& rhs,
                             std::vector<char>& constraint_type);

HighsStatus reportIpxSolveStatus(const BeersOptions& options,
                                 const ipx::Int solve_status,
                                 const ipx::Int error_flag);

HighsStatus reportIpxIpmCrossoverStatus(const BeersOptions& options,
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

void getHighsNonVertexSolution(const BeersOptions& options, const HighsLp& lp,
                               const ipx::Int num_col, const ipx::Int num_row,
                               const std::vector<double>& rhs,
                               const std::vector<char>& constraint_type,
                               const ipx::LpSolver& lps,
                               const HighsModelStatus model_status,
                               HighsSolution& highs_solution);

void reportSolveData(const HighsLogOptions& log_options,
                     const ipx::Info& ipx_info);
#endif
