// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The conversions between the solver object's LP types (HighsLp,
// HighsBasis, HighsBasisStatus, ObjSense) and the engine's neutral ones
// (beers/lp/LpTypes.h: LpModel, LpBasis, LpBasisStatus, LpSense), the
// engine's and the routes' statuses as the object's model status, and the
// object's statuses as the neutral ones, used by the units that hold a
// solver object (lp_iface, data, padm, mip, core), the replay tool and the
// lp_iface tests.  The engine and the neutral lp_iface units name neither
// them nor the object's types; the engine's test programs build their
// models by hand.
//
// The two basis-status enums have the same values, so a status converts
// by a cast; the static_asserts below state the correspondence.
#ifndef LP_IFACE_BEERS_HIGHS_CONVERSIONS_H_
#define LP_IFACE_BEERS_HIGHS_CONVERSIONS_H_

#include <type_traits>

#include "beers/lp/LpTypes.h"
#include "beers/lp_iface/LpSolverTypes.h"
#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"
#include "beers/lp_data/HighsLp.h"
#include "lp_data/HighsStatus.h"

namespace beers {
namespace lp {
// The engine's status (beers/lp/Decline.h).
enum class Status : int;
}  // namespace lp
}  // namespace beers

namespace lp_iface_conversions {

static_assert(std::is_same<std::underlying_type<LpBasisStatus>::type,
                           std::underlying_type<HighsBasisStatus>::type>::value,
              "basis statuses: same underlying type");
static_assert(static_cast<int>(LpBasisStatus::kLower) ==
                  static_cast<int>(HighsBasisStatus::kLower),
              "basis statuses: kLower");
static_assert(static_cast<int>(LpBasisStatus::kBasic) ==
                  static_cast<int>(HighsBasisStatus::kBasic),
              "basis statuses: kBasic");
static_assert(static_cast<int>(LpBasisStatus::kUpper) ==
                  static_cast<int>(HighsBasisStatus::kUpper),
              "basis statuses: kUpper");
static_assert(static_cast<int>(LpBasisStatus::kZero) ==
                  static_cast<int>(HighsBasisStatus::kZero),
              "basis statuses: kZero");
static_assert(static_cast<int>(LpBasisStatus::kNonbasic) ==
                  static_cast<int>(HighsBasisStatus::kNonbasic),
              "basis statuses: kNonbasic");

// One basis status (same value on both sides).
inline LpBasisStatus lpBasisStatus(const HighsBasisStatus status) {
  return static_cast<LpBasisStatus>(status);
}
inline HighsBasisStatus highsBasisStatus(const LpBasisStatus status) {
  return static_cast<HighsBasisStatus>(status);
}

// The objective sense (the two enums have different values).
inline LpSense lpSense(const ObjSense sense) {
  return sense == ObjSense::kMaximize ? LpSense::kMaximize
                                      : LpSense::kMinimize;
}
inline ObjSense objSense(const LpSense sense) {
  return sense == LpSense::kMaximize ? ObjSense::kMaximize
                                     : ObjSense::kMinimize;
}

// The LP's matrix column-wise: the LP's own when it is, else a transpose
// into `scratch` with the LP's dimensions (a HighsLp built by hand may
// leave the matrix's own num_col_ / num_row_ unset, and the transpose
// would then drop every entry).
const HighsSparseMatrix& colwiseMatrix(const HighsLp& lp,
                                       HighsSparseMatrix& scratch);

// The neutral model of a HighsLp.  The integrality is not read: an LP
// solve has none.  The object may keep entries past start_[num_col] after
// a column deletion; the model holds exactly the matrix's entries
// (LpModel::consistent).
void lpModelOf(const HighsLp& from, LpModel& to);
// The HighsLp of a neutral model (column-wise); the rvalue form moves the
// vectors and leaves `from` cleared.
void highsLpOf(const LpModel& from, HighsLp& to);
void highsLpOf(LpModel&& from, HighsLp& to);

// The object's basis as the neutral one: valid as the object's, exact
// unless alien, no payload.
void basisFromObject(const HighsBasis& from, LpBasis& to);
// A caller's basis handed to a solve as the neutral start: valid when the
// basis is valid or only useful, exact when valid and not alien (an alien
// or only useful basis may be singular or have the wrong number of basic
// variables; the engine repairs it), no payload.
void basisFromCaller(const HighsBasis& from, LpBasis& to);
// The neutral basis as the object's: valid as the neutral one, alien
// unless exact (any payload dropped; `useful` and the debug fields of `to`
// are left as they are).
void basisToObject(const LpBasis& from, HighsBasis& to);
// The statuses alone (the flags of `to` are left as they are).
void basisStatusesToObject(const LpBasis& from, HighsBasis& to);

// The engine's and the routes' statuses as the object's model status:
// three maps, one per source, that differ and stay apart.
//  - modelStatusOfEngine: the engine's own status (beers::lp::Status), as
//    the engine implementation's own engine reports it; read only for an
//    answer the object may report. The engine has no work limit and no
//    error status; kNotSolved and kUnreliable give kUnknown.
//  - modelStatusOfRoute: the routes' answer (LpStatus): a work limit is an
//    interrupt, an error a solve error; kNotSolved, kUnboundedOrInfeasible
//    and kUnknown give kUnknown.
//  - nativeStatusCodeOfRoute: the routes' host's code of a status
//    (BeersLpRouteHost::nativeStatusCode): the model status of
//    modelStatusOfRoute as an int, except -1 for a work limit and for every
//    status that gives kUnknown there.
// The other entries are the same: Optimal, Cutoff (kObjectiveBound),
// Infeasible, Unbounded, IterationLimit, TimeLimit, Interrupted (kInterrupt).
HighsModelStatus modelStatusOfEngine(beers::lp::Status status);

inline HighsModelStatus modelStatusOfRoute(const LpStatus status) {
  switch (status) {
    case LpStatus::kOptimal:
      return HighsModelStatus::kOptimal;
    case LpStatus::kObjectiveCutoff:
      return HighsModelStatus::kObjectiveBound;
    case LpStatus::kInfeasible:
      return HighsModelStatus::kInfeasible;
    case LpStatus::kUnbounded:
      return HighsModelStatus::kUnbounded;
    case LpStatus::kIterationLimit:
      return HighsModelStatus::kIterationLimit;
    case LpStatus::kTimeLimit:
      return HighsModelStatus::kTimeLimit;
    case LpStatus::kInterrupted:
    case LpStatus::kWorkLimit:
      return HighsModelStatus::kInterrupt;
    case LpStatus::kError:
      return HighsModelStatus::kSolveError;
    default:
      return HighsModelStatus::kUnknown;
  }
}

inline int nativeStatusCodeOfRoute(const LpStatus status) {
  switch (status) {
    case LpStatus::kOptimal:
      return static_cast<int>(HighsModelStatus::kOptimal);
    case LpStatus::kInfeasible:
      return static_cast<int>(HighsModelStatus::kInfeasible);
    case LpStatus::kUnbounded:
      return static_cast<int>(HighsModelStatus::kUnbounded);
    case LpStatus::kObjectiveCutoff:
      return static_cast<int>(HighsModelStatus::kObjectiveBound);
    case LpStatus::kIterationLimit:
      return static_cast<int>(HighsModelStatus::kIterationLimit);
    case LpStatus::kTimeLimit:
      return static_cast<int>(HighsModelStatus::kTimeLimit);
    case LpStatus::kInterrupted:
      return static_cast<int>(HighsModelStatus::kInterrupt);
    case LpStatus::kError:
      return static_cast<int>(HighsModelStatus::kSolveError);
    default:
      return -1;
  }
}

// highsStatusFromHighsModelStatus(modelStatusOfRoute(status)) without the
// call (once per routes answer)
inline HighsStatus callStatusOfRoute(const LpStatus status) {
  switch (status) {
    case LpStatus::kOptimal:
    case LpStatus::kObjectiveCutoff:
    case LpStatus::kInfeasible:
    case LpStatus::kUnbounded:
      return HighsStatus::kOk;
    case LpStatus::kError:
      return HighsStatus::kError;
    default:
      return HighsStatus::kWarning;
  }
}

// The status of an object call that a routes call answers (the simplex
// solver's putRetainedIterate and its tableau queries): kOk, kWarning and
// kError keep their meaning, as lpReturnOf maps them the other way.  The
// routes answer each call from a part of the three: the iterate save kOk or
// kWarning (nothing held, nothing saved: the call's documented answer, not
// a failure), the tableau queries kOk or kError (the live state's factor
// gave no row or column).
inline HighsStatus callStatusOf(const LpReturn status) {
  switch (status) {
    case LpReturn::kOk:
      return HighsStatus::kOk;
    case LpReturn::kWarning:
      return HighsStatus::kWarning;
    default:
      return HighsStatus::kError;
  }
}

// What a presolve run of the cold route's reduction decides
// (LpReduction::decided): Infeasible, UnboundedOrInfeasible and a time
// limit decide the LP; a reduced LP, one reduced to empty and one presolve
// did not reduce leave it to the solve of the reduced LP (kNotSolved);
// every other status is an error of the reduction.
LpStatus reductionStatusOf(HighsPresolveStatus status);

// The object's statuses as the neutral ones (the other direction of the
// maps above).
//  - lpStatusOfModelStatus: the object's model status as the neutral
//    status.  Not the inverse of modelStatusOfRoute: kNotset gives
//    kNotSolved, kModelEmpty kUnknown (the caller decides it by the row
//    bounds), kInterrupt and kHighsInterrupt kInterrupted (the caller tells
//    a work limit apart by its own work stop), kObjectiveTarget kUnknown,
//    every error and the memory and solution limits kError.
//  - lpSolutionStatusOf: a solution status of the object's info
//    (kSolutionStatus*): feasible, infeasible, anything else none.
//  - lpReturnOf: the status of an object call: kOk, kWarning, anything
//    else kError (callStatusOfRoute maps the routes' answer the other way,
//    from a different set of statuses).
LpStatus lpStatusOfModelStatus(HighsModelStatus status);
LpSolutionStatus lpSolutionStatusOf(HighsInt status);
LpReturn lpReturnOf(HighsStatus status);

}  // namespace lp_iface_conversions

#endif  // LP_IFACE_BEERS_HIGHS_CONVERSIONS_H_
