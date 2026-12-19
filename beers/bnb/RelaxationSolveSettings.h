/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/RelaxationSolveSettings.h
 * @brief The sticky solve configuration an LP relaxation owns: the LP
 * settings written into its solver object's options (applySettings), the
 * per-solve request fields run() passes to every solve (makeRequest), and
 * whether run() may enter its recovery re-solves.
 */
#ifndef BEERS_BNB_RELAXATION_SOLVE_SETTINGS_H_
#define BEERS_BNB_RELAXATION_SOLVE_SETTINGS_H_

#include "beers/lp_iface/LpSolverTypes.h"
#include "lp_data/HConst.h"

namespace beers {
namespace bnb {

struct RelaxationSolveSettings {
  // Sticky LP configuration, written into the solver object's options
  // (HighsLpRelaxation::applySettings).
  LpSettings lp;
  // The simplex variant of every simplex solve (setSimplexMethod).
  LpMethod simplex_method = LpMethod::kDualSimplex;
  // Objective cutoff of every solve (setObjectiveLimit), in the LP's
  // (minimisation) sense.
  double objective_cutoff = kHighsInf;
  // Absolute stop on effort() for simplex solves (setWorkDeadline).  Not
  // kept by a copy: a copy starts without one, as a copied Highs started
  // without the owner's interrupt callback.
  double work_deadline = kHighsInf;
  // When false, iteration-limit/error exits in run() return kError instead
  // of the IPM / from-scratch-presolve recovery re-solves. Probe LPs set
  // this: a recovery solve costs orders of magnitude more than the probe LP
  // itself and replaces the warm basis wholesale; "no valid bound" is the
  // correct probe semantics for a limit-out.  Not kept by a copy.
  bool recovery_resolve = true;

  // What a copy of the relaxation keeps: the LP settings, the simplex
  // variant and the cutoff (the options a copied Highs inherited); the work
  // deadline and the recovery switch start at their defaults.
  static RelaxationSolveSettings keptByCopy(
      const RelaxationSolveSettings& other) {
    RelaxationSolveSettings kept;
    kept.lp = other.lp;
    kept.simplex_method = other.simplex_method;
    kept.objective_cutoff = other.objective_cutoff;
    return kept;
  }
};

}  // namespace bnb
}  // namespace beers

#endif  // BEERS_BNB_RELAXATION_SOLVE_SETTINGS_H_
