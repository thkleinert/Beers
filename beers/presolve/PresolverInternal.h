// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/**@file beers/presolve/PresolverInternal.h
 * @brief What the source files of Presolver by concern share: the
 * return-on-failure wrapper of a presolve call, the evidence log switch
 * of the complementarity rules, and the inline members that need types the
 * installed header Presolver.h does not include.
 */
#ifndef BEERS_PRESOLVE_PRESOLVER_INTERNAL_H_
#define BEERS_PRESOLVE_PRESOLVER_INTERNAL_H_

#include "beers/bnb/BranchAndBoundData.h"
#include "beers/presolve/Presolver.h"

// Sparsification of pure LP models: off (presolve and the parallel rows and
// columns read it).
#define ENABLE_SPARSIFY_FOR_LP 0

// The return-on-failure wrapper of a presolve call, as Presolver.cpp
// defines it.
#define PRESOLVER_CHECKED_CALL(presolveCall)                           \
  do {                                                                 \
    Presolver::Result __result = presolveCall;                         \
    if (__result != presolve::Presolver::Result::kOk) return __result; \
  } while (0)

namespace presolve {

// Per-fixing evidence log (stderr, original model indices via the postsolve
// stack) for the complementarity tighten rules; acceptance tooling for the
// scratch-FBBT certificates.
bool complFbbtLog();

inline bool Presolver::silentLog() const {
  return mipsolver && mipsolver->mipdata_->numRestarts > 0;
}

}  // namespace presolve

#endif  // BEERS_PRESOLVE_PRESOLVER_INTERNAL_H_
