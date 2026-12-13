/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */

#ifndef BEERS_DOMAIN_CHANGE_H_
#define BEERS_DOMAIN_CHANGE_H_

#include "util/BeersInt.h"

enum class BeersBoundType { kLower, kUpper };

struct BeersDomainChange {
  double boundval;
  // Index of the affected entity: a column index normally, or a row index when
  // isRow is true (used for complementarity "row-active" branching, where one
  // child forces an inequality row to equality by tightening its slack side).
  BeersInt column;
  BeersBoundType boundtype;
  bool isRow;

  // C++11 has no aggregate init with default member initializers, so provide
  // constructors.  The 3-argument form keeps every existing
  // {boundval, column, boundtype} brace-init working with isRow == false.
  BeersDomainChange()
      : boundval(0.0),
        column(-1),
        boundtype(BeersBoundType::kLower),
        isRow(false) {}
  BeersDomainChange(double boundval_, BeersInt column_,
                    BeersBoundType boundtype_, bool isRow_ = false)
      : boundval(boundval_),
        column(column_),
        boundtype(boundtype_),
        isRow(isRow_) {}

  bool operator<(const BeersDomainChange& other) const {
    if ((int)isRow != (int)other.isRow) return (int)isRow < (int)other.isRow;
    if (column < other.column) return true;
    if (other.column < column) return false;
    if ((BeersInt)boundtype < (BeersInt)other.boundtype) return true;
    if ((BeersInt)other.boundtype < (BeersInt)boundtype) return false;
    if (boundval < other.boundval) return true;
    return false;
  }

  bool operator==(const BeersDomainChange& other) const {
    return boundtype == other.boundtype && column == other.column &&
           boundval == other.boundval && isRow == other.isRow;
  }

  bool operator!=(const BeersDomainChange& other) const {
    return boundtype != other.boundtype || column != other.column ||
           boundval != other.boundval || isRow != other.isRow;
  }
};

struct BeersSubstitution {
  BeersInt substcol;
  BeersInt staycol;
  double scale;
  double offset;
};

#endif
