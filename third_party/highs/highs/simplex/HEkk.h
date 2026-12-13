/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file simplex/HEkk.h
 * @brief Primal simplex solver for HiGHS
 */
#ifndef SIMPLEX_HEKK_H_
#define SIMPLEX_HEKK_H_

#include "lp_data/BeersCallback.h"
#include "simplex/HSimplexNla.h"
#include "simplex/BeersSimplexAnalysis.h"
#include "util/HSet.h"
#include "util/BeersHash.h"
#include "util/BeersRandom.h"

class BeersLpSolverObject;

class HEkk {
 public:
  HEkk()
      : callback_(nullptr),
        options_(nullptr),
        timer_(nullptr),
        lp_name_(""),
        model_status_(BeersModelStatus::kNotset),
        simplex_in_scaled_space_(false),
        cost_scale_(1.0),
        cost_perturbation_base_(0.0),
        cost_perturbation_max_abs_cost_(0.0),
        iteration_count_(0),
        dual_simplex_cleanup_level_(0),
        dual_simplex_phase1_cleanup_level_(0),
        previous_iteration_cycling_detected(-kBeersIInf),
        solve_bailout_(false),
        called_return_from_solve_(false),
        exit_algorithm_(SimplexAlgorithm::kNone),
        return_primal_solution_status_(0),
        return_dual_solution_status_(0),
        original_num_col_(0),
        original_num_row_(0),
        original_num_nz_(0),
        original_offset_(0.0),
        edge_weight_error_(0.0),
        build_synthetic_tick_(0.0),
        total_synthetic_tick_(0.0),
        debug_solve_call_num_(0),
        debug_basis_id_(0),
        debug_initial_build_synthetic_tick_(0),
        debug_max_relative_dual_steepest_edge_weight_error(0) {}
  /**
   * @brief Interface to simplex solvers
   */
  void clear();
  void clearEkkLp();
  void clearEkkData();
  void clearEkkDualize();
  void clearEkkDualEdgeWeightData();
  void clearEkkPointers();
  void clearEkkDataInfo();
  void clearEkkAllStatus();
  void clearEkkDataStatus();
  void clearNlaStatus();
  void clearNlaInvertStatus();
  void clearRayRecords();

  void invalidate();
  void invalidateBasisMatrix();
  void invalidateBasis();
  void invalidateBasisArtifacts();

  void updateStatus(LpAction action);
  void setNlaPointersForLpAndScale(const BeersLp& lp);
  void btran(HVector& rhs, const double expected_density);
  void ftran(HVector& rhs, const double expected_density);

  void moveLp(BeersLpSolverObject& solver_object);
  void setPointers(BeersCallback* callback, BeersOptions* options,
                   BeersTimer* timer);
  BeersSparseMatrix* getScaledAMatrixPointer();

  void initialiseEkk();
  BeersStatus dualize();
  BeersStatus undualize();
  BeersStatus permute();
  BeersStatus unpermute();
  BeersStatus solve(const bool force_phase2 = false);
  BeersStatus setBasis();
  BeersStatus setBasis(const BeersBasis& beers_basis);

  void putIterate();
  BeersStatus getIterate();

  void addCols(const BeersLp& lp, const BeersSparseMatrix& scaled_a_matrix);
  void addRows(const BeersLp& lp, const BeersSparseMatrix& scaled_ar_matrix);
  void deleteCols(const BeersIndexCollection& index_collection);
  void deleteRows(const BeersIndexCollection& index_collection);
  double factorSolveError();

  bool proofOfPrimalInfeasibility();
  bool proofOfPrimalInfeasibility(HVector& row_ep, const BeersInt move_out,
                                  const BeersInt row_out);

  double getValueScale(const BeersInt count, const vector<double>& value) const;
  double getMaxAbsRowValue(BeersInt row);

  void unitBtranIterativeRefinement(const BeersInt row_out, HVector& row_ep);
  void unitBtranResidual(const BeersInt row_out, const HVector& row_ep,
                         HVector& residual, double& residual_norm);

  BeersSolution getSolution();
  BeersBasis getBeersBasis(BeersLp& use_lp) const;

  double computeBasisCondition(const BeersLp& lp, const bool exact = false,
                               const bool report = false) const;
  double computeBasisCondition() const {
    return computeBasisCondition(this->lp_, false, false);
  }

  BeersStatus initialiseSimplexLpBasisAndFactor(
      const bool only_from_known_basis = false);
  void handleRankDeficiency();
  void initialisePartitionedRowwiseMatrix();
  bool lpFactorRowCompatible() const;
  bool lpFactorRowCompatible(const BeersInt expectedNumRow) const;
  std::string simplexStrategyToString(const BeersInt simplex_strategy) const;

  void zeroBasicDuals();

  const BeersSimplexStats& getSimplexStats() const { return simplex_stats_; }
  // Fork (work counters the solver reads): cumulative
  // FTRAN/BTRAN/update ticks (pristine's total_synthetic_tick_ without its
  // reset at every INVERT), INVERT ticks, and PRICE/CHUZC/CHUZR scan work.
  double cumulativeSyntheticTick() const { return cumulative_synthetic_tick_; }
  double cumulativeBuildSyntheticTick() const {
    return cumulative_build_synthetic_tick_;
  }
  double cumulativeScanWork() const { return cumulative_scan_work_; }
  // Charge PRICE/CHUZC/CHUZR work (entries visited) to cumulative_scan_work_.
  void addScanWork(const double entries) { cumulative_scan_work_ += entries; }
  // Entries a PRICE of column into result visits: column-wise, every entry
  // of matrix plus the passes over its columns; row-wise, the (partition
  // prefix of the) rows in column's support plus the result.
  static double priceScanWork(const bool col_price,
                              const BeersSparseMatrix& matrix,
                              const HVector& column, const HVector& result);
  void initialiseSimplexStats() { simplex_stats_.initialise(iteration_count_); }
  void reportSimplexStats(FILE* file, const std::string message = "") const {
    simplex_stats_.report(file, message);
  }

  // Make this private later
  void chooseSimplexStrategyThreads(const BeersOptions& options,
                                    BeersSimplexInfo& info);
  // Debug methods
  void debugInitialise();
  BeersDebugStatus debugRetainedDataOk(const BeersLp& lp) const;
  BeersDebugStatus debugNlaCheckInvert(
      const std::string message, const BeersInt alt_debug_level = -1) const;
  bool debugNlaScalingOk(const BeersLp& lp) const;

  // Data members
  BeersCallback* callback_;
  BeersOptions* options_;
  BeersTimer* timer_;
  BeersSimplexAnalysis analysis_;

  BeersLp lp_;
  std::string lp_name_;
  BeersSimplexStatus status_;
  BeersSimplexInfo info_;
  BeersModelStatus model_status_;
  SimplexBasis basis_;
  BeersHashTable<uint64_t> visited_basis_;
  BeersRandom random_;
  std::vector<double> dual_edge_weight_;
  std::vector<double> scattered_dual_edge_weight_;

  bool simplex_in_scaled_space_;
  BeersSparseMatrix ar_matrix_;
  BeersSparseMatrix scaled_a_matrix_;
  HSimplexNla simplex_nla_;

  double cost_scale_;
  double cost_perturbation_base_;
  double cost_perturbation_max_abs_cost_;
  BeersInt iteration_count_;
  BeersInt dual_simplex_cleanup_level_;
  BeersInt dual_simplex_phase1_cleanup_level_;

  BeersInt previous_iteration_cycling_detected;

  bool solve_bailout_;
  bool called_return_from_solve_;
  SimplexAlgorithm exit_algorithm_;
  BeersInt return_primal_solution_status_;
  BeersInt return_dual_solution_status_;

  // Data to be retained after proving primal infeasibility
  vector<BeersInt> proof_index_;
  vector<double> proof_value_;

  // Data to be retained after computing primal or dual ray
  BeersRayRecord dual_ray_record_;
  BeersRayRecord primal_ray_record_;

  // Data to be retained when dualizing
  BeersInt original_num_col_;
  BeersInt original_num_row_;
  BeersInt original_num_nz_;
  double original_offset_;
  vector<double> original_col_cost_;
  vector<double> original_col_lower_;
  vector<double> original_col_upper_;
  vector<double> original_row_lower_;
  vector<double> original_row_upper_;
  //
  // The upper_bound_col vector accumulates the indices of boxed
  // variables, whose upper bounds are treated as additional
  // constraints.
  //
  // The upper_bound_row vector accumulates the indices of boxed
  // constraints, whose upper bounds are treated as additional
  // constraints.
  vector<BeersInt> upper_bound_col_;
  vector<BeersInt> upper_bound_row_;

  double edge_weight_error_;

  double build_synthetic_tick_;
  double total_synthetic_tick_;
  // Fork work counters (see cumulativeSyntheticTick): only ever added to.
  // The unit (HFactor: count_pivot*20 + count_entry*10) is work, so ticks
  // are a deterministic stand-in for seconds.
  double cumulative_synthetic_tick_ = 0.0;
  // INVERT work: HFactor::build_synthetic_tick summed over every
  // factorization, apart from cumulative_synthetic_tick_.
  double cumulative_build_synthetic_tick_ = 0.0;
  // PRICE, CHUZC and CHUZR entries visited, which the ticks do not see;
  // charged once per kernel call with a count the call knows.
  double cumulative_scan_work_ = 0.0;
  BeersInt debug_solve_call_num_;
  BeersInt debug_basis_id_;
  BeersInt debug_initial_build_synthetic_tick_;
  double debug_max_relative_dual_steepest_edge_weight_error;

  std::vector<BeersSimplexBadBasisChangeRecord> bad_basis_change_;

  BeersSimplexStats simplex_stats_;

 private:
  bool isUnconstrainedLp() const;
  void initialiseForSolve();
  void setSimplexOptions();
  void updateSimplexOptions();
  void initialiseSimplexLpRandomVectors();
  void setNonbasicMove();
  bool getNonsingularInverse(const BeersInt solve_phase = 0);
  bool getBacktrackingBasis();
  void putBacktrackingBasis();
  void putBacktrackingBasis(
      const vector<BeersInt>& basicIndex_before_compute_factor);
  void computePrimalObjectiveValue();
  void computeDualObjectiveValue(const BeersInt phase = 2);
  bool rebuildRefactor(BeersInt rebuild_reason);
  BeersInt computeFactor();
  void computeDualSteepestEdgeWeights(const bool initial = false);
  double computeDualSteepestEdgeWeight(const BeersInt iRow, HVector& row_ep);
  void updateDualSteepestEdgeWeights(const BeersInt row_out,
                                     const BeersInt variable_in,
                                     const HVector* column,
                                     const double new_pivotal_edge_weight,
                                     const double Kai,
                                     const double* dual_steepest_edge_array);
  void updateDualDevexWeights(const HVector* column,
                              const double new_pivotal_edge_weight);
  void resetSyntheticClock();
  void allocateWorkAndBaseArrays();
  void initialiseCost(const SimplexAlgorithm algorithm,
                      const BeersInt solve_phase, const bool perturb = false);
  void initialiseBound(const SimplexAlgorithm algorithm,
                       const BeersInt solve_phase, const bool perturb = false);
  void initialiseLpColCost();
  void initialiseLpRowCost();
  void initialiseLpColBound();
  void initialiseLpRowBound();
  void initialiseNonbasicValueAndMove();
  void pivotColumnFtran(const BeersInt iCol, HVector& col_aq);
  void unitBtran(const BeersInt iRow, HVector& row_ep);
  void fullBtran(HVector& buffer);
  void choosePriceTechnique(const BeersInt price_strategy,
                            const double row_ep_density, bool& use_col_price,
                            bool& use_row_price_w_switch) const;
  void tableauRowPrice(const bool quad_precision, const HVector& row_ep,
                       HVector& row_ap,
                       const BeersInt debug_report = kDebugReportOff);
  void fullPrice(const HVector& full_col, HVector& full_row);
  void computePrimal();
  void computeDual();
  double computeDualForTableauColumn(const BeersInt iVar,
                                     const HVector& tableau_column) const;
  bool reinvertOnNumericalTrouble(const std::string method_name,
                                  double& numerical_trouble_measure,
                                  const double alpha_from_col,
                                  const double alpha_from_row,
                                  const double numerical_trouble_tolerance);

  void flipBound(const BeersInt iCol);
  void updateFactor(HVector* column, HVector* row_ep, BeersInt* iRow,
                    BeersInt* hint);

  void transformForUpdate(HVector* column, HVector* row_ep,
                          const BeersInt variable_in, BeersInt* row_out);

  void updatePivots(const BeersInt variable_in, const BeersInt row_out,
                    const BeersInt move_out);
  bool isBadBasisChange(const BeersInt variable_in, const BeersInt row_out,
                        const BeersInt rebuild_reason);
  void updateMatrix(const BeersInt variable_in, const BeersInt variable_out);

  void computeInfeasibilitiesForReporting(
      const SimplexAlgorithm algorithm,
      const BeersInt solve_phase = kSolvePhase2);
  void computeSimplexInfeasible();
  void computeSimplexPrimalInfeasible();
  void computeSimplexDualInfeasible();
  void computeSimplexLpDualInfeasible();

  void invalidatePrimalInfeasibilityRecord();
  void invalidatePrimalMaxSumInfeasibilityRecord();
  void invalidateDualInfeasibilityRecord();
  void invalidateDualMaxSumInfeasibilityRecord();
  bool bailout();
  BeersStatus returnFromEkkSolve(const BeersStatus return_status);
  BeersStatus returnFromSolve(const BeersStatus return_status);

  void initialiseAnalysis();
  std::string rebuildReason(const BeersInt rebuild_reason) const;

  void clearBadBasisChange(
      const BadBasisChangeReason reason = BadBasisChangeReason::kAll);
  void updateBadBasisChange(const HVector& col_aq, double theta_primal);

  BeersInt addBadBasisChange(const BeersInt row_out,
                             const BeersInt variable_out,
                             const BeersInt variable_in,
                             const BadBasisChangeReason reason,
                             const bool taboo = false);
  void clearBadBasisChangeTabooFlag();
  bool tabooBadBasisChange() const;
  void applyTabooRowOut(vector<double>& values, const double overwrite_with);
  void unapplyTabooRowOut(vector<double>& values);
  void applyTabooVariableIn(vector<double>& values,
                            const double overwrite_with);
  void unapplyTabooVariableIn(vector<double>& values);
  bool logicalBasis() const;
  // Methods in HEkkControl
  void initialiseControl();
  void assessDSEWeightError(const double computed_edge_weight,
                            const double updated_edge_weight);
  void updateOperationResultDensity(const double local_density,
                                    double& density) const;
  bool switchToDevex();

  // private debug methods
  BeersDebugStatus debugSimplex(const std::string message,
                                const SimplexAlgorithm algorithm,
                                const BeersInt phase,
                                const bool initialise = false) const;
  void debugReportReinvertOnNumericalTrouble(
      const std::string method_name, const double numerical_trouble_measure,
      const double alpha_from_col, const double alpha_from_row,
      const double numerical_trouble_tolerance, const bool reinvert) const;

  BeersDebugStatus debugUpdatedDual(const double updated_dual,
                                    const double computed_dual) const;

  BeersDebugStatus debugBasisCorrect(const BeersLp* lp = NULL) const;
  BeersDebugStatus debugBasisConsistent() const;
  BeersDebugStatus debugNonbasicFlagConsistent() const;
  BeersDebugStatus debugNonbasicMove(const BeersLp* lp = NULL) const;
  BeersDebugStatus debugOkForSolve(const SimplexAlgorithm algorithm,
                                   const BeersInt phase) const;
  bool debugWorkArraysOk(const SimplexAlgorithm algorithm,
                         const BeersInt phase) const;
  bool debugOneNonbasicMoveVsWorkArraysOk(const BeersInt var) const;

  BeersDebugStatus debugNonbasicFreeColumnSet(
      const BeersInt num_free_col, const HSet nonbasic_free_col_set) const;
  BeersDebugStatus devDebugDualSteepestEdgeWeights(const std::string message);
  BeersDebugStatus debugDualSteepestEdgeWeights(
      const BeersInt alt_debug_level = -1);
  bool debugNoShiftsOrPerturbations() const;
  friend class HEkkPrimal;
  friend class HEkkDual;
  friend class HEkkDualRow;
  friend class HEkkDualRHS;  // For  HEkkDualRHS::assessOptimality
};

#endif /* SIMPLEX_HEKK_H_ */
