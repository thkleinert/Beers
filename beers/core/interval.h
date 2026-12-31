// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Outward-rounded interval arithmetic on doubles: every result holds
///         the exact result for all real numbers in the operands.
///
///         An operation whose rounding error is zero adds no width (the error
///         is read off exactly, as in lp/ExactSign.h).  So a computation on
///         numbers that doubles represent throughout, such as small integers,
///         gives points, and a zero that comes out as [0, 0] is a proven zero.
///         Overflow and underflow widen.  Valid under round-to-nearest only:
///         callers check lp::ExactSum::exactArithmetic() first.
// -----------------------------------------------------------------------------

#ifndef BEERS_INTERVAL_H
#define BEERS_INTERVAL_H 1

#include <algorithm>
#include <cmath>
#include <limits>

namespace beers
{
  namespace core
  {

    struct Interval
    {
      double lo = 0.0;
      double hi = 0.0;

      Interval() = default;
      Interval(double v) : lo(v), hi(v) {}
      Interval(double l, double h) : lo(l), hi(h) {}

      bool zero() const { return lo == 0.0 && hi == 0.0; }
      bool positive() const { return lo > 0.0; }
      bool negative() const { return hi < 0.0; }
      bool nonnegative() const { return lo >= 0.0; }
      bool nonpositive() const { return hi <= 0.0; }

      Interval operator-() const { return {-hi, -lo}; }
    };

    namespace rounding
    {
      constexpr double kInf = std::numeric_limits<double>::infinity();
      // From here on the error of a product or quotient is a double.
      constexpr double kErrorFree = 0x1.0p-960;

      /// The double at or below r + error, for the sign of the error alone.
      inline double below(double r, double error)
      {
        if (!std::isfinite(r)) return -kInf;
        return error >= 0.0 ? r : std::nextafter(r, -kInf);
      }
      inline double above(double r, double error)
      {
        if (!std::isfinite(r)) return kInf;
        return error <= 0.0 ? r : std::nextafter(r, kInf);
      }
      inline double sum_error(double a, double b, double s)
      {
        const double v = s - a;
        return (a - (s - v)) + (b - v);
      }
      /// a * b and a / b with both neighbours where the error is not known.
      inline Interval product(double a, double b)
      {
        if (a == 0.0 || b == 0.0) return 0.0;
        const double p = a * b;
        if (std::fabs(a) == 1.0 || std::fabs(b) == 1.0) return p;
        if (!(std::fabs(p) >= kErrorFree))
          return {std::nextafter(p, -kInf), std::nextafter(p, kInf)};
        const double e = std::fma(a, b, -p);
        return {below(p, e), above(p, e)};
      }
      inline Interval quotient(double a, double b)   // b != 0
      {
        if (a == 0.0) return 0.0;
        const double q = a / b;
        if (std::fabs(b) == 1.0) return q;
        if (!(std::fabs(q) >= kErrorFree) || !(std::fabs(a) >= kErrorFree))
          return {std::nextafter(q, -kInf), std::nextafter(q, kInf)};
        const double r = std::fma(-q, b, a);   // a - q b, exactly
        const double e = b > 0.0 ? r : -r;
        return {below(q, e), above(q, e)};
      }
    } // namespace rounding

    inline Interval operator+(const Interval& a, const Interval& b)
    {
      const double l = a.lo + b.lo, h = a.hi + b.hi;
      return {rounding::below(l, rounding::sum_error(a.lo, b.lo, l)),
              rounding::above(h, rounding::sum_error(a.hi, b.hi, h))};
    }
    inline Interval operator-(const Interval& a, const Interval& b)
    { return a + (-b); }

    inline Interval hull(const Interval& a, const Interval& b)
    { return {std::min(a.lo, b.lo), std::max(a.hi, b.hi)}; }

    /// Finite operands; an overflow gives an infinite end.
    inline Interval operator*(const Interval& a, const Interval& b)
    {
      const Interval p = rounding::product(a.lo, b.lo);
      if (a.lo == a.hi && b.lo == b.hi) return p;
      return hull(hull(p, rounding::product(a.lo, b.hi)),
                  hull(rounding::product(a.hi, b.lo),
                       rounding::product(a.hi, b.hi)));
    }

    /// The divisor must not hold zero.  The whole line where an end is
    /// infinite.
    inline Interval operator/(const Interval& a, const Interval& b)
    {
      if (!std::isfinite(a.lo) || !std::isfinite(a.hi) ||
          !std::isfinite(b.lo) || !std::isfinite(b.hi))
        return {-rounding::kInf, rounding::kInf};
      const Interval p = rounding::quotient(a.lo, b.lo);
      if (a.lo == a.hi && b.lo == b.hi) return p;
      return hull(hull(p, rounding::quotient(a.lo, b.hi)),
                  hull(rounding::quotient(a.hi, b.lo),
                       rounding::quotient(a.hi, b.hi)));
    }

  } // namespace core
} // namespace beers

#endif // BEERS_INTERVAL_H
