/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/lp_iface/LpSolverTypes.cpp
 * @brief Value-type helpers of the solver-neutral LP interface.
 */
#include "beers/lp_iface/LpSolverTypes.h"

#include <cmath>
#include <cstddef>

#if defined(__SSE2__)
#include <emmintrin.h>
#endif

bool lpBoundsValid(double lower, double upper) {
  return lower < kLpInfiniteBound && upper > -kLpInfiniteBound;
}

bool lpBoundsValid(LpIndex num, const double* lower, const double* upper) {
  if (num <= 0) return true;
  if (lower == nullptr || upper == nullptr) return false;
  for (LpIndex k = 0; k < num; k++)
    if (!lpBoundsValid(lower[k], upper[k])) return false;
  return true;
}

bool lpValuesFinite(const std::vector<double>& values) {
  // An entry is finite iff |v| <= max: the compare is false for NaN and for
  // an infinity.  Branch-free, four entries per step where SSE2 is there.
  const double* const v = values.data();
  const size_t n = values.size();
  size_t i = 0;
#if defined(__SSE2__)
  const __m128d abs_mask =
      _mm_castsi128_pd(_mm_set1_epi64x(0x7fffffffffffffffLL));
  const __m128d max = _mm_set1_pd(std::numeric_limits<double>::max());
  __m128d ok0 = _mm_cmpeq_pd(max, max);
  __m128d ok1 = ok0;
  for (; i + 4 <= n; i += 4) {
    ok0 = _mm_and_pd(
        ok0, _mm_cmple_pd(_mm_and_pd(_mm_loadu_pd(v + i), abs_mask), max));
    ok1 = _mm_and_pd(
        ok1, _mm_cmple_pd(_mm_and_pd(_mm_loadu_pd(v + i + 2), abs_mask), max));
  }
  bool finite = _mm_movemask_pd(_mm_and_pd(ok0, ok1)) == 3;
#else
  bool finite = true;
#endif
  for (; i < n; ++i)
    finite &= std::fabs(v[i]) <= std::numeric_limits<double>::max();
  return finite;
}

const char* lpStatusToString(LpStatus status) {
  switch (status) {
    case LpStatus::kNotSolved:
      return "Not solved";
    case LpStatus::kOptimal:
      return "Optimal";
    case LpStatus::kInfeasible:
      return "Infeasible";
    case LpStatus::kUnbounded:
      return "Unbounded";
    case LpStatus::kUnboundedOrInfeasible:
      return "Unbounded or infeasible";
    case LpStatus::kObjectiveCutoff:
      return "Objective cutoff";
    case LpStatus::kIterationLimit:
      return "Iteration limit";
    case LpStatus::kTimeLimit:
      return "Time limit";
    case LpStatus::kWorkLimit:
      return "Work limit";
    case LpStatus::kInterrupted:
      return "Interrupted";
    case LpStatus::kUnknown:
      return "Unknown";
    case LpStatus::kError:
      return "Error";
  }
  return "Unrecognised LP status";
}

const char* beersLpSourceName(BeersLpSource kind) {
  switch (kind) {
    case BeersLpSource::kNone:
      return "none";
    case BeersLpSource::kDefault:
      return "default";
    case BeersLpSource::kBeersLp:
      return "beers-lp";
  }
  return "unknown";
}



