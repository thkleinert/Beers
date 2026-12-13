/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file util/BeersSparseMatrix.h
 * @brief
 */
#ifndef LP_DATA_BEERS_SPARSE_MATRIX_H_
#define LP_DATA_BEERS_SPARSE_MATRIX_H_

#include <vector>

#include "lp_data/HConst.h"
#include "lp_data/HStruct.h"  //For  BeersScale
#include "lp_data/BeersStatus.h"
#include "simplex/SimplexStruct.h"  //For SimplexScale until scaling is BeersScale
#include "util/HVector.h"
#include "util/HVectorBase.h"
#include "util/BeersSparseVectorSum.h"
#include "util/BeersUtils.h"

const double kHyperPriceDensity = 0.1;
const BeersInt kDebugReportOff = -2;
const BeersInt kDebugReportAll = -1;

class BeersSparseMatrix {
 public:
  BeersSparseMatrix() { clear(); }
  MatrixFormat format_;
  BeersInt num_col_;
  BeersInt num_row_;
  std::vector<BeersInt> start_;
  std::vector<BeersInt> p_end_;
  std::vector<BeersInt> index_;
  std::vector<double> value_;

  bool operator==(const BeersSparseMatrix& matrix) const;
  bool equivalent(const BeersSparseMatrix& matrix) const;
  void clear();
  void exactResize();
  bool formatOk() const { return (this->isColwise() || this->isRowwise()); };
  bool isRowwise() const;
  bool isColwise() const;
  BeersInt numNz() const;
  void range(double& min_value, double& max_value) const;
  void setFormat(const MatrixFormat desired_format);
  void ensureColwise();
  void ensureRowwise();

  void addVec(const BeersInt num_nz, const BeersInt* index, const double* value,
              const double multiple = 1);
  void addCols(const BeersSparseMatrix new_cols,
               const int8_t* in_partition = NULL);
  void addRows(const BeersSparseMatrix new_rows,
               const int8_t* in_partition = NULL);
  void getRow(const BeersInt iRow, BeersInt& num_nz, BeersInt* index,
              double* value) const;
  void getCol(const BeersInt iCol, BeersInt& num_nz, BeersInt* index,
              double* value) const;
  void deleteCols(const BeersIndexCollection& index_collection);
  void deleteRows(const BeersIndexCollection& index_collection);
  BeersStatus assessStart(const BeersLogOptions& log_options);
  BeersStatus assessIndexBounds(const BeersLogOptions& log_options);

  BeersStatus assess(const BeersLogOptions& log_options,
                     const std::string matrix_name,
                     const double small_matrix_value,
                     const double large_matrix_value);
  void assessSmallValues(const BeersLogOptions& log_options,
                         const double small_matrix_value);
  bool hasLargeValue(const double large_matrix_value);
  void considerColScaling(const BeersInt max_scale_factor_exponent,
                          double* col_scale);
  void considerRowScaling(const BeersInt max_scale_factor_exponent,
                          double* row_scale);
  void scaleCol(const BeersInt col, const double colScale);
  void scaleRow(const BeersInt row, const double rowScale);
  void applyScale(const BeersScale& scale);
  void applyRowScale(const BeersScale& scale);
  void applyColScale(const BeersScale& scale);
  void unapplyScale(const BeersScale& scale);
  void createSlice(const BeersSparseMatrix& matrix, const BeersInt from_col,
                   const BeersInt to_col);
  void createRowwise(const BeersSparseMatrix& matrix);
  void alphaProductPlusY(const double alpha, const std::vector<double>& x,
                         std::vector<double>& y,
                         const bool transpose = false) const;
  void product(vector<double>& result, const vector<double>& x) const;
  void productTranspose(vector<double>& result, const vector<double>& x) const;
  void productQuad(vector<double>& result, const vector<double>& x,
                   const BeersInt debug_report = kDebugReportOff) const;
  void productTransposeQuad(
      vector<double>& result_value, const vector<double>& x,
      const BeersInt debug_report = kDebugReportOff) const;
  void productTransposeQuad(
      vector<double>& result_value, vector<BeersInt>& result_index,
      const HVector& x, const BeersInt debug_report = kDebugReportOff) const;
  // Methods for PRICE, including the creation and updating of the
  // partitioned row-wise matrix
  void createRowwisePartitioned(const BeersSparseMatrix& matrix,
                                const int8_t* in_partition = NULL);
  bool debugPartitionOk(const int8_t* in_partition) const;
  void priceByColumn(const bool quad_precision, HVector& result,
                     const HVector& column,
                     const BeersInt debug_report = kDebugReportOff) const;
  void priceByRow(const bool quad_precision, HVector& result,
                  const HVector& column,
                  const BeersInt debug_report = kDebugReportOff) const;
  void priceByRowWithSwitch(
      const bool quad_precision, HVector& result, const HVector& column,
      const double expected_density, const BeersInt from_index,
      const double switch_density,
      const BeersInt debug_report = kDebugReportOff) const;
  void update(const BeersInt var_in, const BeersInt var_out,
              const BeersSparseMatrix& matrix);
  double computeDot(const HVector& column, const BeersInt use_col) const {
    return computeDot(column.array, use_col);
  }

  double computeDot(const std::vector<double>& array,
                    const BeersInt use_col) const;
  void collectAj(HVector& column, const BeersInt use_col,
                 const double multiplier) const;

 private:
  void priceByRowDenseResult(
      std::vector<double>& result, const HVector& column,
      const BeersInt from_index,
      const BeersInt debug_report = kDebugReportOff) const;
  void priceByRowDenseResult(
      std::vector<BeersCDouble>& result, const HVector& column,
      const BeersInt from_index,
      const BeersInt debug_report = kDebugReportOff) const;
  void debugReportRowPrice(const BeersInt iRow, const double multiplier,
                           const BeersInt to_iEl,
                           const vector<double>& result) const;
  void debugReportRowPrice(const BeersInt iRow, const double multiplier,
                           const BeersInt to_iEl,
                           const vector<BeersCDouble>& result) const;
  void debugReportRowPrice(const BeersInt iRow, const double multiplier,
                           const BeersInt to_iEl,
                           BeersSparseVectorSum& sum) const;
};

#endif
