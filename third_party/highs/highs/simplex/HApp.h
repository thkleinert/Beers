/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef SIMPLEX_HAPP_H_
#define SIMPLEX_HAPP_H_

#include <cmath>
// todo: clear includes.
// #include <cstring>
// #include <fstream>
// #include <iomanip>
// #include <iostream>
// #include <map>
// #include <set>
// #include <vector>

#include "lp_data/BeersLpSolverObject.h"
#include "lp_data/BeersLpUtils.h"
#include "lp_data/BeersSolution.h"
#include "lp_data/BeersSolve.h"
#include "parallel/BeersParallel.h"
#include "simplex/HEkk.h"
#include "simplex/HSimplex.h"

// Single method to solve an LP with the simplex method. Solves the
// scaled LP then analyses the unscaled solution. If it doesn't satisfy
// the required tolerances, tolerances for the scaled LP are
// identified which, if used, might yield an unscaled solution that
// satisfies the required tolerances.
//
// If possible, it sets the HiGHS basis and solution

inline BeersStatus returnFromSolveLpSimplex(BeersLpSolverObject& solver_object,
                                            BeersStatus return_status) {
  BeersOptions& options = solver_object.options_;
  HEkk& ekk_instance = solver_object.ekk_instance_;
  BeersLp& incumbent_lp = solver_object.lp_;
  // Copy the simplex iteration count to beers_info_ from ekk_instance
  solver_object.beers_info_.simplex_iteration_count =
      ekk_instance.iteration_count_;
  // Stop whichever clock was running
  if (solver_object.profiling_->sub_solver_) {
    BeersInt profiling_clock = -1;
    BeersProfilingRecord* thread_record =
        solver_object.profiling_->getBeersProfilingRecord();
    if (std::signbit(thread_record->start_time[kSubSolverDuSimplexBasis]))
      profiling_clock = kSubSolverDuSimplexBasis;
    if (std::signbit(thread_record->start_time[kSubSolverDuSimplexNoBasis]))
      profiling_clock = kSubSolverDuSimplexNoBasis;
    if (std::signbit(thread_record->start_time[kSubSolverPrSimplexBasis]))
      profiling_clock = kSubSolverPrSimplexBasis;
    if (std::signbit(thread_record->start_time[kSubSolverPrSimplexNoBasis]))
      profiling_clock = kSubSolverPrSimplexNoBasis;
    solver_object.profiling_->stop(profiling_clock);
  }
  // Ensure that the incumbent LP is neither moved, nor scaled
  assert(!incumbent_lp.is_moved_);
  assert(!incumbent_lp.is_scaled_);
  // Cannot expect any more with an error return, and safer to clear
  // HEkk than try to retain any data
  if (return_status == BeersStatus::kError) {
    ekk_instance.clear();
    return return_status;
  }
  //
  // Ensure that there is an invert for the current LP
  assert(ekk_instance.status_.has_invert);
  // Ensure that simplex NLA is set up
  assert(ekk_instance.status_.has_nla);
  // Set the simplex NLA scaling
  ekk_instance.setNlaPointersForLpAndScale(incumbent_lp);
  assert(ekk_instance.debugNlaScalingOk(incumbent_lp));
  BeersInt alt_debug_level = -1;
  // Forced expensive debug for development work
  //  alt_debug_level = kBeersDebugLevelExpensive;
  if (ekk_instance.debugNlaCheckInvert("HApp: returnFromSolveLpSimplex",
                                       alt_debug_level) ==
      BeersDebugStatus::kError) {
    beersLogUser(options.log_options, BeersLogType::kError,
                 "Error in basis matrix inverse after solving the LP\n");
    return_status = BeersStatus::kError;
  }
  if (solver_object.model_status_ == BeersModelStatus::kOptimal) {
    solver_object.beers_info_.num_complementarity_violations = 0;
    solver_object.beers_info_.max_complementarity_violation = 0;
  }
  return return_status;
}

inline BeersStatus solveLpSimplex(BeersLpSolverObject& solver_object) {
  BeersStatus return_status = BeersStatus::kOk;
  BeersStatus call_status;
  BeersOptions& options = solver_object.options_;
  BeersLp& incumbent_lp = solver_object.lp_;
  BeersSolution& solution = solver_object.solution_;
  BeersModelStatus& model_status = solver_object.model_status_;
  BeersModelStatus scaled_model_status = BeersModelStatus::kUnknown;
  BeersInfo& beers_info = solver_object.beers_info_;
  BeersBasis& basis = solver_object.basis_;

  HEkk& ekk_instance = solver_object.ekk_instance_;
  BeersLp& ekk_lp = ekk_instance.lp_;
  BeersSimplexInfo& ekk_info = ekk_instance.info_;
  SimplexBasis& ekk_basis = ekk_instance.basis_;
  BeersSimplexStatus& status = ekk_instance.status_;

  // Check that any retained Ekk data - basis and NLA - are OK on entry
  bool retained_ekk_data_ok = ekk_instance.debugRetainedDataOk(incumbent_lp) !=
                              BeersDebugStatus::kLogicalError;
  if (!retained_ekk_data_ok) {
    beersLogUser(options.log_options, BeersLogType::kError,
                 "solveLpSimplex: Retained Ekk data not OK on entry\n");
    assert(retained_ekk_data_ok);
    return_status = BeersStatus::kError;
  }
  if (solver_object.profiling_) {
    BeersInt profiling_clock = -1;
    if (options.simplex_strategy == kSimplexStrategyPrimal) {
      if (basis.valid) {
        profiling_clock = kSubSolverPrSimplexBasis;
      } else {
        profiling_clock = kSubSolverPrSimplexNoBasis;
      }
    } else {
      if (basis.valid) {
        profiling_clock = kSubSolverDuSimplexBasis;
      } else {
        profiling_clock = kSubSolverDuSimplexNoBasis;
      }
    }
    assert(profiling_clock >= 0);
    //    if (solver_object.profiling_->isSubMip()) { printf("solveLpSimplex:
    //    sub-MIP on thread %d\n", int(solver_object.profiling_->myThread())); }
    solver_object.profiling_->start(profiling_clock);
  }
  // Copy the simplex iteration count from beers_info_ to ekk_instance, just for
  // convenience
  ekk_instance.iteration_count_ = beers_info.simplex_iteration_count;

  // Reset the model status and BeersInfo values in case of premature
  // return
  resetModelStatusAndBeersInfo(solver_object);

  // Initialise the simplex stats
  ekk_instance.initialiseSimplexStats();

  // Assumes that the LP has a positive number of rows, since
  // unconstrained LPs should be solved in solveLp
  bool positive_num_row = solver_object.lp_.num_row_ > 0;
  assert(positive_num_row);
  if (!positive_num_row) {
    beersLogUser(
        options.log_options, BeersLogType::kError,
        "solveLpSimplex called for LP with non-positive (%" BEERSINT_FORMAT
        ") "
        "number of constraints\n",
        incumbent_lp.num_row_);
    return returnFromSolveLpSimplex(solver_object, BeersStatus::kError);
  }
  // On entry to solveLpSimplex, the incumbent LP is assumed to be
  // unscaled and not moved
  assert(!incumbent_lp.is_scaled_);
  assert(!incumbent_lp.is_moved_);
  // Consider scaling the LP - either with any existing scaling, or by
  // considering computing scaling factors if there are none - and
  // then move to EKK
  considerScaling(options, incumbent_lp);
  //
  const bool was_scaled = incumbent_lp.is_scaled_;
  if (!status.has_basis && !basis.valid && basis.useful) {
    // There is no simplex basis, but there is a useful HiGHS basis
    // that is not validated
    assert(basis.col_status.size() ==
           static_cast<size_t>(incumbent_lp.num_col_));
    assert(basis.row_status.size() ==
           static_cast<size_t>(incumbent_lp.num_row_));
    BeersStatus return_status = formSimplexLpBasisAndFactor(solver_object);
    if (return_status != BeersStatus::kOk)
      return returnFromSolveLpSimplex(solver_object, BeersStatus::kError);
    // formSimplexLpBasisAndFactor may introduce variables with
    // BeersBasisStatus::kNonbasic, so refine it
    refineBasis(incumbent_lp, solution, basis);
    basis.valid = true;
  }
  // Check that scaling has not been removed
  assert(incumbent_lp.is_scaled_ == was_scaled);
  // Move the LP to EKK, updating other EKK pointers and any simplex
  // NLA pointers, since they may have moved if the LP has been
  // modified
  ekk_instance.moveLp(solver_object);
  if (!status.has_basis) {
    // There is no simplex basis, so use any HiGHS basis
    if (basis.valid) {
      call_status = ekk_instance.setBasis(basis);
      if (call_status == BeersStatus::kError) {
        incumbent_lp.moveBackLpAndUnapplyScaling(ekk_lp);
        return returnFromSolveLpSimplex(solver_object, call_status);
      }
    } else {
      // Starting from a logical basis, so consider dualizing and/or
      // permuting the LP
      if (options.simplex_dualize_strategy == kBeersOptionChoose ||
          options.simplex_dualize_strategy == kBeersOptionOn) {
        // Dualize unless we choose not to
        bool dualize_lp = true;
        if (options.simplex_dualize_strategy == kBeersOptionChoose) {
          if (incumbent_lp.num_row_ < 10 * incumbent_lp.num_col_)
            dualize_lp = false;
        }
        if (dualize_lp) ekk_instance.dualize();
      }
      if (options.simplex_permute_strategy == kBeersOptionChoose ||
          options.simplex_permute_strategy == kBeersOptionOn) {
        // Permute the LP
        ekk_instance.permute();
      }
    }
  }
  // These local illegal values are over-written with correct values
  // if the scaled LP is solved in order to take correct algorithmic
  // decisions if the unscaled LP is solved later
  BeersInt num_unscaled_primal_infeasibilities =
      kBeersIllegalInfeasibilityCount;
  BeersInt num_unscaled_dual_infeasibilities = kBeersIllegalInfeasibilityCount;
  // Record whether the unscaled LP is to be solved, and has been
  // solved. It's not solved if it's proved to be infeasible using the
  // ray from the scaled LP, in which case the solution (FWIW) and
  // basis are taken from the unscaled solution of the scaled LP.
  bool solve_unscaled_lp = false;
  bool solved_unscaled_lp = false;
  if (!incumbent_lp.scale_.has_scaling) {
    //
    // Solve the unscaled LP with unscaled NLA
    //
    solve_unscaled_lp = true;
    return_status = ekk_instance.solve();
    solved_unscaled_lp = true;
    ekk_instance.unpermute();
    ekk_instance.undualize();
    assert(!ekk_instance.status_.is_permuted &&
           !ekk_instance.status_.is_dualized);
    if (options.cost_scale_factor) {
      double cost_scale_factor = pow(2.0, -options.cost_scale_factor);
      beersLogDev(options.log_options, BeersLogType::kInfo,
                  "Objective = %11.4g\n",
                  cost_scale_factor * ekk_instance.info_.dual_objective_value);
      ekk_instance.model_status_ = BeersModelStatus::kNotset;
      return_status = BeersStatus::kError;
    }
    //
  } else {
    // Indicate that there is no (current) need to refine the solution
    // by solving the unscaled LP with scaled NLA
    bool refine_solution = false;
    if (options.simplex_unscaled_solution_strategy ==
            kSimplexUnscaledSolutionStrategyNone ||
        options.simplex_unscaled_solution_strategy ==
            kSimplexUnscaledSolutionStrategyRefine) {
      // Check that the incumbent LP has scaling and is scaled
      assert(incumbent_lp.scale_.has_scaling);
      assert(incumbent_lp.is_scaled_);
      //
      // Solve the scaled LP!
      //
      return_status = ekk_instance.solve();
      ekk_instance.unpermute();
      ekk_instance.undualize();
      assert(!ekk_instance.status_.is_permuted &&
             !ekk_instance.status_.is_dualized);
      //
      if (options.cost_scale_factor) {
        double cost_scale_factor = pow(2.0, -options.cost_scale_factor);
        beersLogDev(
            options.log_options, BeersLogType::kInfo, "Objective = %11.4g\n",
            cost_scale_factor * ekk_instance.info_.dual_objective_value);
        ekk_instance.model_status_ = BeersModelStatus::kNotset;
        return_status = BeersStatus::kError;
      }
      if (return_status == BeersStatus::kError) {
        incumbent_lp.moveBackLpAndUnapplyScaling(ekk_lp);
        return returnFromSolveLpSimplex(solver_object, return_status);
      }
      // Copy solution data from the EKK instance
      scaled_model_status = ekk_instance.model_status_;
      beers_info.objective_function_value = ekk_info.primal_objective_value;
      beers_info.simplex_iteration_count = ekk_instance.iteration_count_;
      solution = ekk_instance.getSolution();
      basis = ekk_instance.getBeersBasis(ekk_lp);
      assert(basis.valid);
      beers_info.basis_validity = kBasisValidityValid;
      incumbent_lp.moveBackLpAndUnapplyScaling(ekk_lp);
      // Now that the incumbent LP is unscaled, to use the simplex NLA
      // requires scaling to be applied
      ekk_instance.setNlaPointersForLpAndScale(incumbent_lp);
      unscaleSolution(solution, incumbent_lp.scale_);
      // Determine whether the unscaled LP has been solved
      getUnscaledInfeasibilities(options, incumbent_lp.scale_, ekk_basis,
                                 ekk_info, beers_info);
      num_unscaled_primal_infeasibilities =
          beers_info.num_primal_infeasibilities;
      num_unscaled_dual_infeasibilities = beers_info.num_dual_infeasibilities;
      // Determine whether the unscaled solution has infeasibilities
      // after the scaled LP has been solved to optimality
      const bool scaled_optimality_but_unscaled_infeasibilities =
          scaled_model_status == BeersModelStatus::kOptimal &&
          (num_unscaled_primal_infeasibilities ||
           num_unscaled_dual_infeasibilities);
      // Determine whether the unscaled solution has primal
      // infeasibilities after the scaled LP has been solved to the
      // objective target
      const bool scaled_objective_target_but_unscaled_primal_infeasibilities =
          scaled_model_status == BeersModelStatus::kObjectiveTarget &&
          beers_info.num_primal_infeasibilities > 0;
      // Determine whether the unscaled solution has dual
      // infeasibilities after the scaled LP has been solved to the
      // objective bound
      const bool scaled_objective_bound_but_unscaled_dual_infeasibilities =
          scaled_model_status == BeersModelStatus::kObjectiveBound &&
          beers_info.num_dual_infeasibilities > 0;
      if (scaled_optimality_but_unscaled_infeasibilities ||
          scaled_objective_target_but_unscaled_primal_infeasibilities ||
          scaled_objective_bound_but_unscaled_dual_infeasibilities)
        beersLogDev(options.log_options, BeersLogType::kInfo,
                    "After unscaling with status %s, have num/max/sum primal "
                    "(%" BEERSINT_FORMAT "/%g/%g) and dual (%" BEERSINT_FORMAT
                    "/%g/%g) "
                    "unscaled infeasibilities\n",
                    utilModelStatusToString(scaled_model_status).c_str(),
                    beers_info.num_primal_infeasibilities,
                    beers_info.max_primal_infeasibility,
                    beers_info.sum_primal_infeasibilities,
                    beers_info.num_dual_infeasibilities,
                    beers_info.max_dual_infeasibility,
                    beers_info.sum_dual_infeasibilities);
      // Determine whether refinement will take place
      refine_solution =
          options.simplex_unscaled_solution_strategy ==
              kSimplexUnscaledSolutionStrategyRefine &&
          (scaled_optimality_but_unscaled_infeasibilities ||
           scaled_model_status == BeersModelStatus::kInfeasible ||
           scaled_model_status == BeersModelStatus::kUnboundedOrInfeasible ||
           scaled_model_status == BeersModelStatus::kUnbounded ||
           scaled_objective_bound_but_unscaled_dual_infeasibilities ||
           scaled_objective_target_but_unscaled_primal_infeasibilities ||
           scaled_model_status == BeersModelStatus::kUnknown);
      // Handle the case when refinement will not take place
      if (!refine_solution) {
        model_status = scaled_model_status;
        return_status = beersStatusFromBeersModelStatus(model_status);
        return returnFromSolveLpSimplex(solver_object, return_status);
      }
    } else {
      // LP is scaled, but simplex_unscaled_solution_strategy is
      // kSimplexUnscaledSolutionStrategyDirect, so have to move back
      // the LP and unscale it
      assert(options.simplex_unscaled_solution_strategy ==
             kSimplexUnscaledSolutionStrategyDirect);
      incumbent_lp.moveBackLpAndUnapplyScaling(ekk_lp);
    }
    assert(options.simplex_unscaled_solution_strategy ==
               kSimplexUnscaledSolutionStrategyDirect ||
           refine_solution);
    // Solve the unscaled LP using scaled NLA. This requires pointers of
    // a scaled matrix to be passed to the HFactor instance. Use the
    // incumbent LP for this.
    //
    // Check that the incumbent LP has been moved back and is unscaled
    assert(!incumbent_lp.is_moved_);
    assert(!incumbent_lp.is_scaled_);
    // Move the incumbent LP
    ekk_instance.moveLp(solver_object);
    // If refining after proving primal infeasibility of the scaled
    // LP, see whether the proof still holds for the unscaled LP. If
    // it does, then there's no need to solve the unscaled LP
    solve_unscaled_lp = true;
    // ToDo: ekk_instance.dual_ray_record_.index != kNoRayIndex should
    // now be true if scaled_model_status ==
    // BeersModelStatus::kInfeasible and dual simplex was the exit
    // algorithm since this model status depends on the infeasibility
    // proof being true
    if (scaled_model_status == BeersModelStatus::kInfeasible &&
        ekk_instance.exit_algorithm_ == SimplexAlgorithm::kDual)
      assert(ekk_instance.dual_ray_record_.index != kNoRayIndex);
    if (scaled_model_status == BeersModelStatus::kInfeasible &&
        ekk_instance.dual_ray_record_.index != kNoRayIndex) {
      ekk_instance.setNlaPointersForLpAndScale(ekk_lp);
      if (ekk_instance.proofOfPrimalInfeasibility()) solve_unscaled_lp = false;
    }
    if (solve_unscaled_lp) {
      // Save options/strategies that may be changed
      BeersInt simplex_strategy = options.simplex_strategy;
      double dual_simplex_cost_perturbation_multiplier =
          options.dual_simplex_cost_perturbation_multiplier;
      BeersInt simplex_dual_edge_weight_strategy =
          ekk_info.dual_edge_weight_strategy;
      // #1865 exposed that this should not be
      // BeersModelStatus::kObjectiveBound, but
      // BeersModelStatus::kObjectiveTarget, since if the latter is
      // the model status for the scaled LP, any primal
      // infeasibilities should be small, but must be cleaned up
      // before (hopefully) a few phase 2 primal simplex iterations
      // are required to attain the target for the unscaled LP
      //
      // In #1865, phase 2 primal simplex was forced with large primal
      // infeasibilities
      if (num_unscaled_primal_infeasibilities == 0 ||
          scaled_model_status == BeersModelStatus::kObjectiveTarget) {
        // Only dual infeasibilities, or objective target reached (in
        // primal phase 2) - so primal infeasibilities should be small
        // - so use primal simplex phase 2
        options.simplex_strategy = kSimplexStrategyPrimal;
        if (scaled_model_status == BeersModelStatus::kObjectiveTarget) {
          beersLogDev(options.log_options, BeersLogType::kInfo,
                      "solveLpSimplex: Calling primal simplex after "
                      "scaled_model_status == "
                      "HighsModelStatus::kObjectiveTarget: solve "
                      "= %d; tick = %d; iter = %d\n",
                      (int)ekk_instance.debug_solve_call_num_,
                      (int)ekk_instance.debug_initial_build_synthetic_tick_,
                      (int)ekk_instance.iteration_count_);
        }
      } else {
        // There are unscaled primal infeasibilities, so use dual
        // simplex
        assert(num_unscaled_primal_infeasibilities > 0);
        if (options.simplex_strategy != kSimplexStrategyDual)
          beersLogDev(
              options.log_options, BeersLogType::kInfo,
              "Forcing change from %s to %s\n",
              ekk_instance.simplexStrategyToString(options.simplex_strategy)
                  .c_str(),
              ekk_instance.simplexStrategyToString(kSimplexStrategyDual)
                  .c_str());

        options.simplex_strategy = kSimplexStrategyDual;
        // Using dual simplex, so force Devex if starting from an advanced
        // basis with no steepest edge weights
        if ((status.has_basis || basis.valid) &&
            !status.has_dual_steepest_edge_weights) {
          ekk_info.dual_edge_weight_strategy = kSimplexEdgeWeightStrategyDevex;
        }
      }
      //
      // Solve the unscaled LP with scaled NLA
      //
      // Force the simplex solver to start in phase 1 if solving the
      // LP directly as unscaled, or using primal simplex to clean up
      // small dual infeasibilities after the scaled LP yielded model
      // status BeersModelStatus::kObjectiveTarget. Otherwise force
      // the simplex solver to start in phase 2
      //
      const bool force_phase1 =
          (options.simplex_unscaled_solution_strategy ==
           kSimplexUnscaledSolutionStrategyDirect) ||
          (scaled_model_status == BeersModelStatus::kObjectiveTarget);
      const bool force_phase2 =
          (options.simplex_unscaled_solution_strategy !=
           kSimplexUnscaledSolutionStrategyDirect) &&
          (scaled_model_status != BeersModelStatus::kObjectiveTarget);
      assert(force_phase2 == !force_phase1);
      return_status = ekk_instance.solve(force_phase2);
      solved_unscaled_lp = true;
      if (scaled_model_status != BeersModelStatus::kObjectiveBound &&
          ekk_instance.model_status_ == BeersModelStatus::kObjectiveBound) {
        // it may happen that the unscaled LP detected status kObjectiveBound
        // for the first time in which case we again call solve with primal
        // simplex if not dual feasible
        const bool objective_bound_refinement =
            ekk_info.num_dual_infeasibilities > 0;
        if (objective_bound_refinement) {
          options.simplex_strategy = kSimplexStrategyPrimal;
          return_status = ekk_instance.solve(force_phase2);
        }
      }
      // Restore the options/strategies that may have been changed
      options.simplex_strategy = simplex_strategy;
      options.dual_simplex_cost_perturbation_multiplier =
          dual_simplex_cost_perturbation_multiplier;
      ekk_info.dual_edge_weight_strategy = simplex_dual_edge_weight_strategy;
    }
  }
  if (solved_unscaled_lp) {
    // Copy solution data from the EKK istance
    scaled_model_status = ekk_instance.model_status_;
    beers_info.objective_function_value = ekk_info.primal_objective_value;
    beers_info.simplex_iteration_count = ekk_instance.iteration_count_;
    solution = ekk_instance.getSolution();
    basis = ekk_instance.getBeersBasis(ekk_lp);
    assert(basis.valid);
    beers_info.basis_validity = kBasisValidityValid;
  }
  // Move the incumbent LP back from Ekk
  incumbent_lp = std::move(ekk_lp);
  incumbent_lp.is_moved_ = false;
  ekk_instance.setNlaPointersForLpAndScale(incumbent_lp);
  if (return_status == BeersStatus::kError) {
    // Error return, so make sure that the unscaled and scaled model
    // status values are the same, and that they correspond to an
    // error return
    model_status = scaled_model_status;
    return_status = beersStatusFromBeersModelStatus(model_status);
    assert(return_status == BeersStatus::kError);
    return returnFromSolveLpSimplex(solver_object, BeersStatus::kError);
  }
  if (solved_unscaled_lp) {
    // The unscaled LP has been solved - either directly, or because
    // there was no scaling. Copy values into BeersInfo from solving
    // the scaled LP.
    assert(solve_unscaled_lp);
    beers_info.num_primal_infeasibilities = ekk_info.num_primal_infeasibilities;
    beers_info.max_primal_infeasibility = ekk_info.max_primal_infeasibility;
    beers_info.sum_primal_infeasibilities = ekk_info.sum_primal_infeasibilities;
    beers_info.num_dual_infeasibilities = ekk_info.num_dual_infeasibilities;
    beers_info.max_dual_infeasibility = ekk_info.max_dual_infeasibility;
    beers_info.sum_dual_infeasibilities = ekk_info.sum_dual_infeasibilities;
  } else {
    // The unscaled LP has not been solved because the scaled LP was
    // infeasible and the proof of infeasibility held for the unscaled
    // LP. Hence the values in BeersInfo that are set (above) by the
    // call to getUnscaledInfeasibilities are correct
    assert(!solve_unscaled_lp);
    assert(scaled_model_status == BeersModelStatus::kInfeasible);
  }
  setSolutionStatus(beers_info);
  model_status = scaled_model_status;
  return_status = beersStatusFromBeersModelStatus(model_status);
  return returnFromSolveLpSimplex(solver_object, return_status);
}
#endif
