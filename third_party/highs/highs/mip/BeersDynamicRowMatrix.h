/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_DYNAMIC_ROW_MATRIX_H_
#define BEERS_DYNAMIC_ROW_MATRIX_H_

#include <set>
#include <utility>
#include <vector>

#include "util/BeersInt.h"

class BeersDynamicRowMatrix {
 private:
  /// vector of index ranges in the index and value arrays of AR for each row
  std::vector<std::pair<BeersInt, BeersInt>> ARrange_;

  /// column indices for each nonzero in AR
  std::vector<BeersInt> ARindex_;
  /// values for each nonzero in AR
  std::vector<double> ARvalue_;

  std::vector<BeersInt> ARrowindex_;
  std::vector<BeersInt> AnextPos_;
  std::vector<BeersInt> AprevPos_;
  std::vector<BeersInt> AnextNeg_;
  std::vector<BeersInt> AprevNeg_;

  /// vector of pointers to the head/tail of the nonzero block list for each
  /// column
  std::vector<BeersInt> AheadPos_;
  std::vector<BeersInt> AheadNeg_;

  std::vector<uint8_t> colsLinked;

  /// vector of column sizes

  /// keep an ordered set of free spaces in the row arrays so that they can be
  /// reused efficiently
  std::set<std::pair<BeersInt, BeersInt>> freespaces_;

  /// vector of deleted rows so that their indices can be reused
  std::vector<BeersInt> deletedrows_;

 public:
  BeersDynamicRowMatrix(BeersInt ncols);

  bool columnsLinked(BeersInt rowindex) const {
    return (colsLinked[rowindex] != 0);
  }

  void unlinkColumns(BeersInt rowindex);

  /// adds a row to the matrix with the given values and returns its index
  BeersInt addRow(BeersInt* Rindex, double* Rvalue, BeersInt Rlen,
                  bool linkCols = true);

  /// removes the row with the given index from the matrix, afterwards the index
  /// can be reused for new rows
  void removeRow(BeersInt rowindex);

  std::size_t nonzeroCapacity() const { return ARvalue_.size(); }

  /// calls the given function object for each entry in the given column.
  /// The function object should accept the row index as first argument and
  /// the nonzero value of the column in that row as the second argument.
  template <typename Func>
  void forEachPositiveColumnEntry(BeersInt col, Func&& f) const {
    BeersInt iter = AheadPos_[col];

    while (iter != -1) {
      if (!f(ARrowindex_[iter], ARvalue_[iter])) break;
      iter = AnextPos_[iter];
    }
  }

  template <typename Func>
  void forEachNegativeColumnEntry(BeersInt col, Func&& f) const {
    BeersInt iter = AheadNeg_[col];

    while (iter != -1) {
      if (!f(ARrowindex_[iter], ARvalue_[iter])) break;
      iter = AnextNeg_[iter];
    }
  }

  BeersInt getNumRows() const { return ARrange_.size(); }

  BeersInt getNumDelRows() const { return deletedrows_.size(); }

  BeersInt getRowStart(BeersInt row) const { return ARrange_[row].first; }

  BeersInt getRowEnd(BeersInt row) const { return ARrange_[row].second; }

  const BeersInt* getARindex() const { return ARindex_.data(); }

  const double* getARvalue() const { return ARvalue_.data(); }
};

#endif
