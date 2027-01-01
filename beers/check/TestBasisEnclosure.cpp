// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Unit tests of the outward-rounded arithmetic (core/interval.h) and
///         of the interval elimination on it (core/basis_enclosure.h): exact
///         results stay points, rounded ones are enclosed, and a matrix that
///         rounding cannot tell from a singular one is refused.
// -----------------------------------------------------------------------------

#include <cmath>
#include <limits>
#include <random>
#include <utility>
#include <vector>

#include <beers/core/basis_enclosure.h>
#include <beers/core/interval.h>
#include <beers/lp/ExactSign.h>

#include "TestUtil.hpp"

namespace
{
  using beers::core::BasisEnclosure;
  using beers::core::Interval;
  using beers_test::check;

  bool point(const Interval& a, double v) { return a.lo == v && a.hi == v; }
  bool width_of_one_ulp(const Interval& a)
  { return a.lo < a.hi && std::nextafter(a.lo, a.hi) == a.hi; }

  void arithmetic()
  {
    const double inf = std::numeric_limits<double>::infinity();
    check(point(Interval(3.0) * Interval(7.0), 21.0), "exact product");
    check(point(Interval(21.0) / Interval(7.0), 3.0), "exact quotient");
    check(point(Interval(0.5) - Interval(0.5), 0.0), "exact difference");
    const Interval third = Interval(1.0) / Interval(3.0);
    check(width_of_one_ulp(third), "1/3 lies between two neighbours");
    // 3 * lo < 1 < 3 * hi, decided exactly
    beers::lp::ExactSum below, above;
    below.addProduct(3.0, third.lo);
    below.add(-1.0);
    above.addProduct(3.0, third.hi);
    above.add(-1.0);
    check(below.sign() < 0 && above.sign() > 0, "and holds 1/3");
    const Interval sum = Interval(0.1) + Interval(0.2);
    check(width_of_one_ulp(sum), "0.1 + 0.2 is rounded");
    const Interval zero = sum - sum;
    check(zero.lo < 0.0 && zero.hi > 0.0, "a rounded zero is not a zero");
    check(!zero.zero() && !zero.positive() && !zero.nonnegative(),
          "and has no sign");
    const Interval tiny = Interval(1e-200) * Interval(1e-200);
    check(tiny.lo <= 0.0 && tiny.hi > 0.0, "underflow keeps the product");
    const Interval huge = Interval(1e200) * Interval(1e200);
    check(huge.hi == inf && huge.lo < inf,
          "overflow keeps the product");
    const Interval ratio = Interval(1.0, inf) / Interval(1.0, inf);
    check(ratio.lo == -inf && ratio.hi == inf, "no quotient of infinite ends");
    const Interval mixed = Interval(-1.0, 2.0) * Interval(-3.0, 5.0);
    check(mixed.lo == -6.0 && mixed.hi == 10.0, "all four end products");
    check(point(Interval(-1.0, 2.0) * Interval(0.0), 0.0), "times zero");
  }

  using Columns = std::vector<std::vector<BasisEnclosure::Entry>>;

  bool factorize(BasisEnclosure& basis, const Columns& m)
  {
    long work = 0;
    return basis.factorize(m, work, 1000000);
  }

  // M^T z = b row by row, on the enclosure of z.
  bool satisfies(const Columns& m, const BasisEnclosure::Sparse& z,
                 const std::vector<double>& b, bool exact)
  {
    std::vector<Interval> dense(m.size());
    for (const auto& e : z) dense[e.first] = e.second;
    for (std::size_t j = 0; j < m.size(); ++j)
      {
        Interval sum = -Interval(b[j]);
        for (const auto& e : m[j]) sum = sum + dense[e.first] * e.second;
        if (exact ? !sum.zero() : !(sum.lo <= 0.0 && sum.hi >= 0.0))
          return false;
      }
    return true;
  }

  void elimination()
  {
    BasisEnclosure basis;
    long work = 0;
    // columns (2, 1, 0), (1, 3, 1), (0, 1, 4): determinant 18, no singleton
    const Columns m = {{{0, 2.0}, {1, 1.0}},
                       {{0, 1.0}, {1, 3.0}, {2, 1.0}},
                       {{1, 1.0}, {2, 4.0}}};
    check(factorize(basis, m), "a regular matrix");
    check(satisfies(m, basis.solve_transposed({{0, 1.0}, {2, 5.0}}, work),
                    {1.0, 0.0, 5.0}, false), "its solution is enclosed");
    // the same solution twice: the scratch space is clean
    check(satisfies(m, basis.solve_transposed({{1, 1.0}}, work),
                    {0.0, 1.0, 0.0}, false), "and so is the next one");

    check(!factorize(basis, {{{0, 1.0}, {1, 2.0}}, {{0, 2.0}, {1, 4.0}}}),
          "a singular matrix");
    // 0.1 * 3 and 0.3 differ in the last place only: regular as stored
    check(!factorize(basis, {{{0, 0.1}, {1, 1.0}}, {{0, 0.3}, {1, 3.0}}}),
          "a matrix that rounding cannot tell from a singular one");
    check(!factorize(basis, {{{0, 1.0}}, {}}), "an empty column");
    long limited = 0;
    check(!basis.factorize(m, limited, 1), "the work limit");
  }

  // Random sparse matrices with entries -1, 0, 1 on a permuted triangle:
  // everything is exact.  With entries n / 10 the solutions are enclosed.
  void random_matrices()
  {
    std::mt19937 rng(7);
    int exact = 0, enclosed = 0, regular = 0;
    for (int trial = 0; trial < 300; ++trial)
      {
        const int n = 2 + int(rng() % 12);
        std::vector<int> order(n);
        for (int i = 0; i < n; ++i) order[i] = i;
        for (int i = n - 1; i > 0; --i) std::swap(order[i], order[rng() % (i + 1)]);
        Columns triangle(n), general(n);
        for (int j = 0; j < n; ++j)
          for (int i = 0; i < n; ++i)
            {
              const double v = i == j ? 1.0 : double(int(rng() % 5)) - 2.0;
              if (i == j || (i < j && std::fabs(v) == 1.0))
                triangle[j].push_back({order[i], v});
              if (i == j || rng() % 3 == 0)
                general[j].push_back({order[i], (double(rng() % 19) - 9.0) / 10.0});
            }
        std::vector<double> b(n);
        BasisEnclosure::Sparse rhs;
        for (int j = 0; j < n; ++j)
          {
            b[j] = double(int(rng() % 7)) - 3.0;
            if (b[j] != 0.0) rhs.push_back({j, b[j]});
          }
        BasisEnclosure basis;
        long work = 0;
        if (factorize(basis, triangle))
          exact += satisfies(triangle, basis.solve_transposed(rhs, work), b, true);
        if (!factorize(basis, general)) continue;
        ++regular;
        enclosed += satisfies(general, basis.solve_transposed(rhs, work), b, false);
      }
    check(exact == 300, "triangular +-1 systems are solved exactly");
    check(regular > 100 && enclosed == regular, "the others are enclosed");
  }
} // namespace

int
main()
{
  arithmetic();
  elimination();
  random_matrices();
  if (beers_test::failures)
    {
      std::fprintf(stderr, "%d check(s) FAILED\n", beers_test::failures);
      return 1;
    }
  std::printf("all checks passed\n");
  return 0;
}
