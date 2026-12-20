// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

/**@file beers/presolve/PresolverInternal.h
 * @brief What the source files of Presolver by concern share: the
 * return-on-failure wrapper of a presolve call and the evidence log switch
 * of the complementarity rules.
 */
#ifndef BEERS_PRESOLVE_PRESOLVER_INTERNAL_H_
#define BEERS_PRESOLVE_PRESOLVER_INTERNAL_H_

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

}  // namespace presolve

#endif  // BEERS_PRESOLVE_PRESOLVER_INTERNAL_H_
