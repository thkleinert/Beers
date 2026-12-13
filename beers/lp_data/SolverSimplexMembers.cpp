/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
// Members of Beers written for Beers: the simplex solver's class and shared
// data, its solution vectors, basis tags and kept starts, the crossed bounds
// of its last solve, and the re-solve path with its request and answer.  The
// forked beers/forked/lp_data/Beers.cpp keeps the upstream members and
// selectSimplexSolver, the one place outside the simplex interface that
// constructs a simplex solver on ekk_instance_ (test
// beers_simplex_interface_access).
#include "Beers.h"

#include <algorithm>
#include <cassert>
#include <csignal>
#include <functional>
#include <iostream>
#include <memory>
#include <sstream>

#include "beers/data/env_flag.hpp"
#include "io/Filereader.h"
#include "ipm/IpxWrapper.h"
#include "lp_data/BeersCallbackStruct.h"
#include "lp_data/BeersInfoDebug.h"
#include "lp_data/BeersLpSolverObject.h"
#include "lp_data/BuiltinSimplex.h"
#include "lp_data/BeersSolve.h"
#include "mip/BeersMipSolver.h"
#include "model/BeersHessianUtils.h"
#include "parallel/BeersParallel.h"
#include "simplex/HSimplex.h"
#include "simplex/HSimplexDebug.h"
#include "util/BeersSort.h"

void Beers::setSimplexClass(const BeersSimplexClass& cls) {
  if (cls == simplex_class_) return;
  simplex_class_ = cls;
  simplex_->setClass(simplex_class_);
}

void Beers::shareSimplexDataFrom(Beers& source) {
  selectSimplexSolver();
  source.selectSimplexSolver();
  setSimplexClass(source.simplex_class_);
  simplex_->shareFrom(*source.simplex_);
}

const std::vector<double>& Beers::getSolutionVector(
    const BeersSimplexVector which) const {
  const uint8_t part = which == BeersSimplexVector::kColValue ||
                               which == BeersSimplexVector::kRowValue
                           ? kBeersSimplexPartPrimal
                           : kBeersSimplexPartDual;
  if (simplex_pending_ & part) {
    const std::vector<double>* view = simplex_->answerVector(int(which));
    if (view) return *view;
    exportSimplexAnswer(part);
  }
  switch (which) {
    case BeersSimplexVector::kColValue:
      return solution_.col_value;
    case BeersSimplexVector::kColDual:
      return solution_.col_dual;
    case BeersSimplexVector::kRowValue:
      return solution_.row_value;
    default:
      return solution_.row_dual;
  }
}

std::vector<double>& Beers::mutableSolutionVector(
    const BeersSimplexVector which) {
  const uint8_t part = which == BeersSimplexVector::kColValue ||
                               which == BeersSimplexVector::kRowValue
                           ? kBeersSimplexPartPrimal
                           : kBeersSimplexPartDual;
  if (simplex_pending_ & part) {
    std::vector<double>* own = simplex_->mutableAnswerVector(int(which));
    if (own) return *own;
  }
  materialiseSimplexAnswer(part);
  switch (which) {
    case BeersSimplexVector::kColValue:
      return solution_.col_value;
    case BeersSimplexVector::kColDual:
      return solution_.col_dual;
    case BeersSimplexVector::kRowValue:
      return solution_.row_value;
    default:
      return solution_.row_dual;
  }
}

bool Beers::getBasisTag(BeersSimplexStartTag& tag, bool& held) {
  tag = BeersSimplexStartTag();
  held = false;
  return simplex_->basisTag(tag, held);
}

BeersStatus Beers::setBasis(const BeersBasis& basis,
                            const BeersSimplexStartTag& tag) {
  selectSimplexSolver();
  simplex_->beginBasisOffer(tag, basis);
  const BeersStatus status = setBasis(basis);
  // An unconsumed tag (a refused basis) is not carried to a later one
  simplex_->endBasisOffer();
  return status;
}

void Beers::keepSimplexStart(BeersSimplexStartTag& tag) {
  simplex_->keepStart(tag);
}

void Beers::releaseSimplexStart(const BeersSimplexStartTag& tag) {
  simplex_->releaseStart(tag);
}

void Beers::preferSimplexStart(const BeersSimplexStartTag& tag) {
  simplex_->preferStart(tag);
}

BeersStatus Beers::putRetainedIterate(const uint32_t hints) {
  return simplex_->putRetainedIterate(hints);
}

BeersInt Beers::simplexCrossedAmong(
    const BeersIndexCollection& index_collection, const bool cols) const {
  const BeersLp& lp = model_.lp_;
  const std::vector<double>& lower = cols ? lp.col_lower_ : lp.row_lower_;
  const std::vector<double>& upper = cols ? lp.col_upper_ : lp.row_upper_;
  const BeersInt dim = BeersInt(lower.size());
  BeersInt count = 0;
  const auto test = [&](BeersInt i) {
    if (i >= 0 && i < dim && lower[i] > upper[i]) ++count;
  };
  if (index_collection.is_interval_) {
    for (BeersInt i = index_collection.from_; i <= index_collection.to_; ++i)
      test(i);
  } else if (index_collection.is_set_) {
    for (BeersInt k = 0; k < index_collection.set_num_entries_; ++k)
      test(index_collection.set_[k]);
  } else if (index_collection.is_mask_) {
    for (BeersInt i = 0; i < BeersInt(index_collection.mask_.size()); ++i)
      if (index_collection.mask_[i]) test(i);
  } else {
    for (BeersInt i = 0; i < dim; ++i) test(i);
  }
  return count;
}

bool Beers::simplexCrossedBounds() const {
  if (simplex_crossed_ < 0) {
    const BeersLp& lp = model_.lp_;
    BeersInt count = 0;
    for (BeersInt iCol = 0; iCol < lp.num_col_; iCol++)
      if (lp.col_lower_[iCol] > lp.col_upper_[iCol]) ++count;
    for (BeersInt iRow = 0; iRow < lp.num_row_; iRow++)
      if (lp.row_lower_[iRow] > lp.row_upper_[iRow]) ++count;
    simplex_crossed_ = count;
  }
  return simplex_crossed_ > 0;
}

BeersStatus Beers::resolve(const BeersSimplexRequest& request) {
  // A rebuild that waited (option changed during a solve, or an engine
  // registered after this object was built)
  selectSimplexSolver();
  // An implementation that takes the request's hints answers them by its
  // own paths and sets up only a solve that reads the options; it decides
  // on the direct path itself where its paths leave the request
  // (directSimplexPathAdmissible), so neither path decision is made here
  const bool hinted = simplex_->takesHints(request.hints);
  // The caller's option set-up, here unless the implementation takes the
  // request's hints
  struct SetUpScope {
    const BeersSimplexRequest& request;
    bool begun;
    explicit SetUpScope(const BeersSimplexRequest& r) : request(r), begun(false) {}
    ~SetUpScope() {
      if (begun) request.set_up(request.set_up_data, false);
    }
  } set_up(request);
  if (request.set_up && !hinted) {
    if (!request.set_up(request.set_up_data, true)) return BeersStatus::kError;
    set_up.begun = true;
  }
  const BeersSimplexRequest effective = effectiveSimplexRequest(request);
  const bool own_path = !hinted && simplex_->mayAnswerDirectly() &&
                        ownSimplexPathAdmissible(effective.entry);
  BeersSimplexResolveState state{
      *this,
      model_.lp_,
      options_,
      timer_,
      callback_,
      model_status_,
      info_,
      solution_,
      basis_,
      simplex_pending_,
      own_path && directSimplexPathAdmissible(effective.entry),
      own_path,
      request,
      request.set_up == nullptr || set_up.begun,
      false};
  BeersStatus status;
  {
    SimplexBusy busy(*this);
    status = simplex_->resolve(state, effective);
  }
  if (state.answered_directly) {
    // The skeleton's duties after the solve that stay the object's (an
    // implementation with paths of its own for the request's class may
    // answer also where the object would not skip its skeleton, so
    // own_path_admissible need not hold here)
    invalidateRunData();
    if (effective.entry == BeersSimplexEntry::kRun) run_data_.valid = true;
    called_return_from_optimize_model = true;
    if (simplex_->answerNote().path == BeersSimplexAnswerNote::kGeneric) {
      status = returnFromBeers(status);
    } else {
      // An answer from the implementation's retained states touches
      // neither the incumbent LP nor the object's basis statuses (they stay
      // pending with that state), so returnFromBeers' debug basis check and
      // retained-data check do not apply; the sizes, the run clock, the
      // LP's dimensions and the factor's row count are checked as there.
      forceBeersSolutionBasisSize();
      if (timer_.running()) timer_.stop();
      static const std::string kReturnFromBeers = "returnFromHighs";
      if (!lpDimensionsOk(kReturnFromBeers, model_.lp_, options_.log_options))
        status = BeersStatus::kError;
      if (!simplex_->factorRowCompatible(model_.lp_.num_row_)) {
        materialiseSimplexAnswer(kBeersSimplexPartAll);
        simplex_->clear();
      }
    }
  }
  return status;
}

BeersSimplexRequest Beers::effectiveSimplexRequest(
    const BeersSimplexRequest& request) const {
  BeersSimplexRequest effective = request;
  // time_limit is on the object's run time (the built-in's bailout test)
  if (options_.time_limit < kBeersInf)
    effective.time_limit = std::min(
        effective.time_limit, std::max(0.0, options_.time_limit - timer_.read()));
  if (options_.simplex_iteration_limit < kBeersIInf)
    effective.iteration_limit =
        std::min(effective.iteration_limit,
                 int64_t{options_.simplex_iteration_limit});
  // The tighter cutoff in the model's sense: the smaller one when
  // minimising, the larger one when maximising
  const double bound = options_.objective_bound;
  if (bound < kBeersInf) {
    if (effective.objective_cutoff >= kBeersInf)
      effective.objective_cutoff = bound;
    else
      effective.objective_cutoff =
          model_.lp_.sense_ == ObjSense::kMinimize
              ? std::min(effective.objective_cutoff, bound)
              : std::max(effective.objective_cutoff, bound);
  }
  return effective;
}

// The direct path is admissible when the skeleton of entry (run() /
// optimizeLp() reaching calledOptimizeModel) would do nothing on this
// call but solve the incumbent LP from its useful basis by simplex and
// check the answer. Each condition names a skeleton duty it excludes:
bool Beers::ownSimplexPathAdmissible(const BeersSimplexEntry entry) const {
  const BeersLp& lp = model_.lp_;
  // Log lines: model statistics, solve reports and every skeleton
  // message are written only with output on
  if (options_.output_flag) return false;
  // run() alone: file actions and user objective and bound scaling
  if (entry == BeersSimplexEntry::kRun &&
      (!options_.read_solution_file.empty() ||
       !options_.write_model_file.empty() || !options_.solution_file.empty() ||
       options_.user_objective_scale || options_.user_bound_scale))
    return false;
  // run() alone: a thread count the scheduler this thread is attached to
  // cannot serve is the skeleton's error (initializeMultiThreading)
  if (entry == BeersSimplexEntry::kRun && options_.threads != 0) {
    const int attached = beers::parallel::attached_num_threads();
    if (attached != 0 && attached != options_.threads) return false;
  }
  // The solver would be cleared first
  if (!options_.use_warm_start) return false;
  // Debug-level assessment of the LP and the options
  if (options_.beers_debug_level > kBeersDebugLevelMin) return false;
  // Infinite costs are removed and restored around the solve
  if (lp.has_infinite_cost_) return false;
  // QP, MIP and semi-variables take another route
  if (model_.isQp() || lp.isMip()) return false;
  // Not excluded: the method (an implementation's own path tests the
  // method it is asked for itself), an empty model, the basis and the
  // bounds (its own path answers those as the skeleton would).
  return true;
}

// The direct path is admissible when, in addition, the skeleton would
// solve the incumbent LP by simplex from its useful basis (no presolve,
// no basis built from a solution) and has nothing to repair or refuse.
bool Beers::directSimplexPathAdmissible(const BeersSimplexEntry entry) {
  if (!ownSimplexPathAdmissible(entry)) return false;
  const BeersLp& lp = model_.lp_;
  // Another method: interior point, centring
  if (options_.solver != kSimplexString &&
      options_.solver != kBeersChooseString)
    return false;
  if (options_.run_centring) return false;
  // An empty model is answered without a solve
  if (lp.num_col_ == 0) return false;
  // Orientation is ensured by the skeleton
  if (!lp.a_matrix_.isColwise()) return false;
  // Presolve, or a basis built from a solution, when there is no
  // useful basis
  if (!basis_.valid || !basis_.useful) return false;
  // Crossed bounds are fixed or answered infeasible by the skeleton
  // (infeasibleBoundsOk); the count is kept across bound edits
  if (simplexCrossedBounds()) return false;
  // A matrix value too large for the current option is an error; the
  // scan is kept until the matrix or the option changes
  if (simplex_large_ < 0 ||
      simplex_large_value_ != options_.large_matrix_value) {
    simplex_large_ =
        model_.lp_.a_matrix_.hasLargeValue(options_.large_matrix_value) ? 1
                                                                        : 0;
    simplex_large_value_ = options_.large_matrix_value;
  }
  if (simplex_large_) return false;
  // Not excluded, because the direct path does not need them: the
  // model's vectors are kept at their exact sizes by every load and
  // edit (exactResizeModel), and no task scheduler or profiling is set
  // up (an implementation that needs either takes the skeleton).
  return true;
}

void Beers::exportSimplexAnswer(const uint8_t parts) const {
  // The parts are the object's own state, held back by its simplex
  // solver: a const reader still sees them written
  Beers& self = const_cast<Beers&>(*this);
  const uint8_t pending = simplex_pending_ & parts;
  simplex_->exportParts(pending, self.solution_, self.basis_);
  simplex_pending_ &= static_cast<uint8_t>(~pending);
}
