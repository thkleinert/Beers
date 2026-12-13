/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_data/BeersSolution.h
 * @brief Class-independent utilities for HiGHS
 */
#ifndef LP_DATA_BEERSSOLUTION_H_
#define LP_DATA_BEERSSOLUTION_H_

#include <string>
#include <vector>

#include "io/BeersIO.h"
#include "lp_data/HStruct.h"
#include "lp_data/BeersInfo.h"
#include "lp_data/BeersLpSolverObject.h"
#include "lp_data/BeersStatus.h"
#include "model/BeersModel.h"

class BeersLp;
struct IpxSolution;
class BeersOptions;

using std::string;

// Collecting absolute and relative errors, and the corresponding
// indices is required for Glpsol output
struct BeersError {
  double absolute_value;
  BeersInt absolute_index;
  double relative_value;
  BeersInt relative_index;
  void print(std::string message);
  void reset();
  void invalidate();
};

// These are values used for BeersSolutionDebug, or for Glpsol output,
// so not worthy of being in BeersInfo
struct BeersPrimalDualErrors {
  BeersInt num_nonzero_basic_duals;
  double max_nonzero_basic_dual;
  double sum_nonzero_basic_duals;
  BeersInt num_off_bound_nonbasic;
  double max_off_bound_nonbasic;
  double sum_off_bound_nonbasic;
  BeersInt glpsol_num_primal_residual_errors;
  BeersInt glpsol_num_dual_residual_errors;
  BeersError glpsol_max_primal_residual;
  BeersError glpsol_max_primal_infeasibility;
  BeersError glpsol_max_dual_residual;
  BeersError glpsol_max_dual_infeasibility;
};

void getKktFailures(const BeersOptions& options, const BeersModel& model,
                    const BeersSolution& solution, const BeersBasis& basis,
                    BeersInfo& beers_info);

void getKktFailures(const BeersOptions& options, const BeersModel& model,
                    const BeersSolution& solution, const BeersBasis& basis,
                    BeersInfo& beers_info,
                    BeersPrimalDualErrors& primal_dual_errors,
                    const bool get_residuals = false);

void getLpKktFailures(const BeersOptions& options, const BeersLp& lp,
                      const BeersSolution& solution, const BeersBasis& basis,
                      BeersInfo& beers_info);

void getLpKktFailures(const BeersOptions& options, const BeersLp& lp,
                      const BeersSolution& solution, const BeersBasis& basis,
                      BeersInfo& beers_info,
                      BeersPrimalDualErrors& primal_dual_errors,
                      const bool get_residuals = false);

// Inner getKktFailures
void getKktFailures(const BeersOptions& options, const bool is_qp,
                    const BeersLp& lp, const std::vector<double>& gradient,
                    const BeersSolution& solution, BeersInfo& beers_info,
                    const bool get_residuals = false);

void getVariableKktFailures(const double primal_feasibility_tolerance,
                            const double dual_feasibility_tolerance,
                            const double mip_feasibility_tolerance,
                            const double lower, const double upper,
                            const double value, const double dual,
                            const BeersVarType integrality,
                            double& primal_infeasibility,
                            double& dual_infeasibility,
                            double& semi_infeasibility, uint8_t& at_status,
                            uint8_t& mid_status, const BeersInt index = 0);

void lpKktCheck(BeersModelStatus& model_status, BeersInfo& info,
                const BeersLp& lp, const BeersSolution& solution,
                const BeersBasis& basis, const BeersOptions& options,
                const std::string& message);

void getPrimalDualGlpsolErrors(const BeersOptions& options, const BeersLp& lp,
                               const std::vector<double>& gradient,
                               const BeersSolution& solution,
                               BeersPrimalDualErrors& primal_dual_errors);

void getPrimalDualBasisErrors(const BeersOptions& options, const BeersLp& lp,
                              const BeersSolution& solution,
                              const BeersBasis& basis,
                              BeersPrimalDualErrors& primal_dual_errors);

bool getComplementarityViolations(const BeersLp& lp,
                                  const BeersSolution& solution,
                                  const double optimality_tolerance,
                                  BeersInt& num_complementarity_violations,
                                  double& max_complementarity_violation);

bool computeDualObjectiveValue(const BeersModel& model,
                               const BeersSolution& solution,
                               double& dual_objective_value);

bool computeDualObjectiveValue(const double* gradient, const BeersLp& lp,
                               const BeersSolution& solution,
                               double& dual_objective_value);

double computeObjectiveValue(const BeersLp& lp, const BeersSolution& solution);

void refineBasis(const BeersLp& lp, const BeersSolution& solution,
                 BeersBasis& basis);

BeersStatus ipxSolutionToBeersSolution(
    const BeersOptions& options, const BeersLp& lp,
    const std::vector<double>& rhs, const std::vector<char>& constraint_type,
    const BeersInt ipx_num_col, const BeersInt ipx_num_row,
    const std::vector<double>& ipx_x, const std::vector<double>& ipx_slack_vars,
    const std::vector<double>& ipx_y, const std::vector<double>& ipx_zl,
    const std::vector<double>& ipx_zu, BeersSolution& beers_solution);

BeersStatus ipxBasicSolutionToBeersBasicSolution(
    const BeersLogOptions& log_options, const BeersLp& lp,
    const std::vector<double>& rhs, const std::vector<char>& constraint_type,
    const IpxSolution& ipx_solution, BeersBasis& beers_basis,
    BeersSolution& beers_solution);

BeersStatus formSimplexLpBasisAndFactorReturn(
    const BeersStatus return_status, BeersLpSolverObject& solver_object);
BeersStatus formSimplexLpBasisAndFactor(
    BeersLpSolverObject& solver_object,
    const bool only_from_known_basis = false);

void accommodateAlienBasis(BeersLpSolverObject& solver_object);

void resetModelStatusAndBeersInfo(BeersLpSolverObject& solver_object);
void resetModelStatusAndBeersInfo(BeersModelStatus& model_status,
                                  BeersInfo& beers_info);
bool isBasisConsistent(const BeersLp& lp, const BeersBasis& basis);

bool isColPrimalSolutionRightSize(const BeersLp& lp,
                                  const BeersSolution& solution);
bool isRowPrimalSolutionRightSize(const BeersLp& lp,
                                  const BeersSolution& solution);
bool isPrimalSolutionRightSize(const BeersLp& lp,
                               const BeersSolution& solution);

bool isColDualSolutionRightSize(const BeersLp& lp,
                                const BeersSolution& solution);
bool isRowDualSolutionRightSize(const BeersLp& lp,
                                const BeersSolution& solution);
bool isDualSolutionRightSize(const BeersLp& lp, const BeersSolution& solution);

bool isSolutionRightSize(const BeersLp& lp, const BeersSolution& solution);
bool isBasisRightSize(const BeersLp& lp, const BeersBasis& basis);

bool reportKktFailures(const BeersLp& lp, const BeersOptions& options,
                       const BeersInfo& beers_info,
                       const std::string& message = "");

#endif  // LP_DATA_BEERSSOLUTION_H_
