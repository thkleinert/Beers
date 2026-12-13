/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

/**@file util/BeersCDouble.h
 * @brief Quad precision type implemented with two standard double precision
 *        representing the value and a compensation term
 */
#ifndef UTIL_BEERSCDOUBLE_H_
#define UTIL_BEERSCDOUBLE_H_

#include <cmath>
#include <cstdint>

/// A compensated double number achieving roughly quad precision on the
/// supported operations

class BeersCDouble {
 private:
  double hi;
  double lo;

  // The following functions are implemented as described in:
  // Rump, Siegfried M. "High precision evaluation of nonlinear functions."
  // Proceedings of. 2005.

  /// performs an exact transformation such that x + y = a + b
  /// and x = double(a + b). The operation uses 6 flops (addition/subtraction).
  static void two_sum(double& x, double& y, double a, double b) {
    x = a + b;
    double z = x - a;
    y = (a - (x - z)) + (b - z);
  }

  /// splits a 53 bit double precision number into two 26 bit parts
  /// such that x + y = a holds exactly
  static void split(double& x, double& y, double a) {
    constexpr double factor = double((1 << 27) + 1);
    double c = factor * a;
    x = c - (c - a);
    y = a - x;
  }

  /// performs an exact transformation such that x + y = a * b
  /// and x = double(a * b). The operation uses 10 flops for
  /// addition/subtraction and 7 flops for multiplication.
  static void two_product(double& x, double& y, double a, double b) {
    x = a * b;
    double a1, a2, b1, b2;
    split(a1, a2, a);
    split(b1, b2, b);
    y = a2 * b2 - (((x - a1 * b1) - a2 * b1) - a1 * b2);
  }

  BeersCDouble(double hi_, double lo_) : hi(hi_), lo(lo_) {}

 public:
  BeersCDouble() = default;

  BeersCDouble(double val) : hi(val), lo(0.0) {}

  explicit operator double() const { return hi + lo; }

  BeersCDouble& operator+=(double v) {
    double c;
    two_sum(hi, c, v, hi);
    lo += c;
    return *this;
  }

  BeersCDouble& operator+=(const BeersCDouble& v) {
    (*this) += v.hi;
    lo += v.lo;
    return *this;
  }

  BeersCDouble& operator-=(double v) {
    (*this) += -v;
    return *this;
  }

  BeersCDouble& operator-=(const BeersCDouble& v) {
    (*this) -= v.hi;
    lo -= v.lo;
    return *this;
  }

  BeersCDouble& operator*=(double v) {
    double c = lo * v;
    two_product(hi, lo, hi, v);
    *this += c;
    return *this;
  }

  BeersCDouble& operator*=(const BeersCDouble& v) {
    double c1 = hi * v.lo;
    double c2 = lo * v.hi;
    two_product(hi, lo, hi, v.hi);
    *this += c1;
    *this += c2;
    return *this;
  }

  BeersCDouble& operator/=(double v) {
    BeersCDouble d(hi / v, lo / v);
    BeersCDouble c = d * v - (*this);
    c.hi /= v;
    c.lo /= v;
    *this = d - c;
    return *this;
  }

  BeersCDouble& operator/=(const BeersCDouble& v) {
    double vdbl = v.hi + v.lo;
    BeersCDouble d(hi / vdbl, lo / vdbl);
    BeersCDouble c = d * v - (*this);
    c.hi /= vdbl;
    c.lo /= vdbl;
    *this = d - c;
    return *this;
  }

  BeersCDouble operator-() const { return BeersCDouble(-hi, -lo); }

  BeersCDouble operator+(double v) const {
    BeersCDouble res;

    two_sum(res.hi, res.lo, hi, v);
    res.lo += lo;

    return res;
  }

  BeersCDouble operator+(const BeersCDouble& v) const {
    BeersCDouble res = (*this) + v.hi;
    res.lo += v.lo;

    return res;
  }

  friend BeersCDouble operator+(double a, const BeersCDouble& b) {
    return b + a;
  }

  BeersCDouble operator-(double v) const {
    BeersCDouble res;

    two_sum(res.hi, res.lo, hi, -v);
    res.lo += lo;

    return res;
  }

  BeersCDouble operator-(const BeersCDouble& v) const {
    BeersCDouble res = (*this) - v.hi;
    res.lo -= v.lo;

    return res;
  }

  friend BeersCDouble operator-(double a, const BeersCDouble& b) {
    return -b + a;
  }

  BeersCDouble operator*(double v) const {
    BeersCDouble res;

    two_product(res.hi, res.lo, hi, v);
    res += lo * v;

    return res;
  }

  BeersCDouble operator*(const BeersCDouble& v) const {
    BeersCDouble res = (*this) * v.hi;
    res += hi * v.lo;

    return res;
  }

  friend BeersCDouble operator*(double a, const BeersCDouble& b) {
    return b * a;
  }

  BeersCDouble operator/(double v) const {
    BeersCDouble res = *this;

    res /= v;

    return res;
  }

  BeersCDouble operator/(const BeersCDouble& v) const {
    BeersCDouble res = (*this);

    res /= v;

    return res;
  }

  friend BeersCDouble operator/(double a, const BeersCDouble& b) {
    return BeersCDouble(a) / b;
  }

  bool operator>(const BeersCDouble& other) const {
    return double(*this) > double(other);
  }

  bool operator>(double other) const { return double(*this) > other; }

  friend bool operator>(double a, const BeersCDouble& b) {
    return a > double(b);
  }

  bool operator<(const BeersCDouble& other) const {
    return double(*this) < double(other);
  }

  bool operator<(double other) const { return double(*this) < other; }

  friend bool operator<(double a, const BeersCDouble& b) {
    return a < double(b);
  }

  bool operator>=(const BeersCDouble& other) const {
    return double(*this) >= double(other);
  }

  bool operator>=(double other) const { return double(*this) >= other; }

  friend bool operator>=(double a, const BeersCDouble& b) {
    return a >= double(b);
  }

  bool operator<=(const BeersCDouble& other) const {
    return double(*this) <= double(other);
  }

  bool operator<=(double other) const { return double(*this) <= other; }

  friend bool operator<=(double a, const BeersCDouble& b) {
    return a <= double(b);
  }

  bool operator==(const BeersCDouble& other) const {
    return double(*this) == double(other);
  }

  bool operator==(double other) const { return double(*this) == other; }

  friend bool operator==(double a, const BeersCDouble& b) {
    return a == double(b);
  }

  bool operator!=(const BeersCDouble& other) const {
    return double(*this) != double(other);
  }

  bool operator!=(double other) const { return double(*this) != other; }

  friend bool operator!=(double a, const BeersCDouble& b) {
    return a != double(b);
  }

  void renormalize() { two_sum(hi, lo, hi, lo); }

  friend BeersCDouble abs(const BeersCDouble& v) { return v < 0 ? -v : v; }

  friend BeersCDouble sqrt(const BeersCDouble& v) {
    double c = std::sqrt(v.hi + v.lo);

    // guard against division by zero
    if (c == 0.0) return 0.0;

    // calculate precise square root by newton step
    BeersCDouble res = v / c;
    res += c;
    // multiplication by 0.5 is exact
    res.hi *= 0.5;
    res.lo *= 0.5;
    return res;
  }

  friend BeersCDouble floor(const BeersCDouble& x) {
    // Treat |x| < 1 as special case, as per (for example)
    // https://github.com/shibatch/tlfloat: see #2041
    if (abs(x) < 1) {
      if (x == 0 || x > 0) return BeersCDouble(0.0);
      return BeersCDouble(-1.0);
    }
    double floor_x = std::floor(double(x));
    BeersCDouble res;

    two_sum(res.hi, res.lo, floor_x, std::floor(double(x - floor_x)));
    return res;
  }

  friend BeersCDouble ceil(const BeersCDouble& x) {
    // Treat |x| < 1 as special case, as per (for example)
    // https://github.com/shibatch/tlfloat: see #2041
    if (abs(x) < 1) {
      if (x == 0 || x < 0) return BeersCDouble(0.0);
      return BeersCDouble(1.0);
    }
    double ceil_x = std::ceil(double(x));
    BeersCDouble res;

    two_sum(res.hi, res.lo, ceil_x, std::ceil(double(x - ceil_x)));
    return res;
  }

  friend BeersCDouble round(const BeersCDouble& x) { return floor(x + 0.5); }

  friend BeersCDouble ldexp(const BeersCDouble& v, int exp) {
    return BeersCDouble(std::ldexp(v.hi, exp), std::ldexp(v.lo, exp));
  }

  friend const BeersCDouble& min(const BeersCDouble& a, const BeersCDouble& b) {
    return a < b ? a : b;
  }

  friend const BeersCDouble& max(const BeersCDouble& a, const BeersCDouble& b) {
    return a > b ? a : b;
  }
};

#endif
