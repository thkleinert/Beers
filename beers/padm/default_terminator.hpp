// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Termination criterion of MIQP-QP bilevel heuristics.
// -----------------------------------------------------------------------------

#ifndef PADM_HEURISTIC_DEFAULT_TERMINATOR_CCT
#define PADM_HEURISTIC_DEFAULT_TERMINATOR_CCT 1

// ----------------------------------------------------------------------------
// inclcudes
// ----------------------------------------------------------------------------

#include <algorithm>
#include <chrono>
#include <beers/padm/status_codes.hpp>


// ----------------------------------------------------------------------------
// class definitions
// ----------------------------------------------------------------------------

namespace beers
{
  namespace padm_heuristic
  {
    class PadmHeuristic;   // definition: padm_heuristic.h
    class Parameters;      // definition: parameters.hpp

    struct DefaultTerminator
    {
      /**
       * @brief  Empty constructor.
       */
      DefaultTerminator() { }

      /**
       * @brief  Checking the termination criterion.
       */
      // Concrete: PadmHeuristic is incomplete
      // where this header is included, so the definition lives at the bottom
      // of padm_heuristic.h.
      bool
      terminate(StatusCode& status_code,
		const PadmHeuristic& heuristic,
		const Parameters& parameters);

    }; // class DefaultTerminator

  } // namespace heuristics

} // namespace miqp_qp_bilevel

#endif // PADM_HEURISTIC_DEFAULT_TERMINATOR_CCT

  // Local Variables:
  // mode:C++
  // End:
