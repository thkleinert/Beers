// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT
//
// Derived from HiGHS 1.15.1 highs/mip/HighsDomainChange.h; modified for Beers.
// HiGHS: Copyright (c) 2026 HiGHS. Available under the MIT License;
// see third_party/highs/LICENSE.txt.
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_BNB_DOMAIN_CHANGE_H_
#define BEERS_BNB_DOMAIN_CHANGE_H_

#include "util/HighsInt.h"

enum class HighsBoundType { kLower, kUpper };

struct DomainChange {
  double boundval;
  // Index of the affected entity: a column index normally, or a row index when
  // isRow is true (used for complementarity "row-active" branching, where one
  // child forces an inequality row to equality by tightening its slack side).
  HighsInt column;
  HighsBoundType boundtype;
  bool isRow;

  // C++11 has no aggregate init with default member initializers, so provide
  // constructors.  The 3-argument form keeps every existing
  // {boundval, column, boundtype} brace-init working with isRow == false.
  DomainChange()
      : boundval(0.0),
        column(-1),
        boundtype(HighsBoundType::kLower),
        isRow(false) {}
  DomainChange(double boundval_, HighsInt column_,
                    HighsBoundType boundtype_, bool isRow_ = false)
      : boundval(boundval_),
        column(column_),
        boundtype(boundtype_),
        isRow(isRow_) {}

  bool operator<(const DomainChange& other) const {
    if ((int)isRow != (int)other.isRow) return (int)isRow < (int)other.isRow;
    if (column < other.column) return true;
    if (other.column < column) return false;
    if ((HighsInt)boundtype < (HighsInt)other.boundtype) return true;
    if ((HighsInt)other.boundtype < (HighsInt)boundtype) return false;
    if (boundval < other.boundval) return true;
    return false;
  }

  bool operator==(const DomainChange& other) const {
    return boundtype == other.boundtype && column == other.column &&
           boundval == other.boundval && isRow == other.isRow;
  }

  bool operator!=(const DomainChange& other) const {
    return boundtype != other.boundtype || column != other.column ||
           boundval != other.boundval || isRow != other.isRow;
  }
};

struct HighsSubstitution {
  HighsInt substcol;
  HighsInt staycol;
  double scale;
  double offset;
};

#endif
