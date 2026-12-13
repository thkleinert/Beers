/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file simplex/HSimplexNla.h
 *
 * @brief Interface to HFactor allowing non-HFactor updates, NLA-only
 * scaling and shifting of NLA analysis below simplex level.
 */
#ifndef HSIMPLEXNLA_H_
#define HSIMPLEXNLA_H_

#include "lp_data/BeersDebug.h"
#include "simplex/BeersSimplexAnalysis.h"
#include "simplex/SimplexStruct.h"
#include "util/HFactor.h"

const BeersInt kReportItemLimit = 25;
const double kDensityForIndexing = 0.4;

struct ProductFormUpdate {
  bool valid_ = false;
  BeersInt num_row_;
  BeersInt update_count_;
  vector<BeersInt> pivot_index_;
  vector<double> pivot_value_;
  vector<BeersInt> start_;
  vector<BeersInt> index_;
  vector<double> value_;
  void clear();
  void setup(const BeersInt num_row, const double expected_density);
  BeersInt update(HVector* aq, BeersInt* iRow);
  void btran(HVector& rhs) const;
  void ftran(HVector& rhs) const;
};

struct SimplexIterate {
  bool valid_ = false;
  SimplexBasis basis_;
  InvertibleRepresentation invert_;
  std::vector<double> dual_edge_weight_;
  void clear();
};

class HSimplexNla {
 private:
  void setup(const BeersLp* lp, BeersInt* basic_index,
             const BeersOptions* options, BeersTimer* timer,
             BeersSimplexAnalysis* analysis,
             const BeersSparseMatrix* factor_a_matrix,
             const double factor_pivot_threshold);

  void setLpAndScalePointers(const BeersLp* lp);
  void setPointers(const BeersLp* for_lp,
                   const BeersSparseMatrix* factor_a_matrix = NULL,
                   BeersInt* basic_index = NULL,
                   const BeersOptions* options = NULL, BeersTimer* timer = NULL,
                   BeersSimplexAnalysis* analysis = NULL);
  void clear();
  BeersInt invert();
  void btran(HVector& rhs, const double expected_density) const;
  void ftran(HVector& rhs, const double expected_density) const;
  void btranInScaledSpace(
      HVector& rhs, const double expected_density) const;
  void ftranInScaledSpace(
      HVector& rhs, const double expected_density) const;
  void update(HVector* aq, HVector* ep, BeersInt* iRow, BeersInt* hint);

  void putInvert();
  void getInvert();

  void transformForUpdate(HVector* column, HVector* row_ep,
                          const BeersInt variable_in, const BeersInt row_out);
  double variableScaleFactor(const BeersInt iVar) const;
  double basicColScaleFactor(const BeersInt iCol) const;
  double pivotInScaledSpace(const HVector* aq, const BeersInt variable_in,
                            const BeersInt row_out) const;
  void setPivotThreshold(const double new_pivot_threshold);

  void applyBasisMatrixColScale(HVector& rhs) const;
  void applyBasisMatrixRowScale(HVector& rhs) const;
  void unapplyBasisMatrixRowScale(HVector& rhs) const;
  double rowEp2NormInScaledSpace(const BeersInt iRow,
                                 const HVector& row_ep) const;
  void addCols(const BeersLp* updated_lp);
  bool sparseLoopStyle(const BeersInt count, const BeersInt dim,
                       BeersInt& to_entry) const;
  void reportArray(const std::string message, const HVector* vector,
                   const bool force = false) const;
  void reportArray(const std::string message, const BeersInt offset,
                   const HVector* vector, const bool force = false) const;
  void reportArraySparse(const std::string message, const HVector* vector,
                         const bool force = false) const;
  void reportArraySparse(const std::string message, const BeersInt offset,
                         const HVector* vector, const bool force = false) const;
  void reportPackValue(const std::string message, const HVector* vector,
                       const bool force = false) const;
  // Debug methods
  BeersDebugStatus debugCheckData(const std::string message = "") const;
  BeersDebugStatus debugCheckInvert(const std::string message,
                                    const BeersInt alt_debug_level = -1) const;
  double debugInvertResidualError(const bool transposed,
                                  const HVector& solution,
                                  HVector& residual) const;
  BeersDebugStatus debugReportInvertSolutionError(const bool transposed,
                                                  const HVector& true_solution,
                                                  const HVector& solution,
                                                  HVector& residual,
                                                  const bool force) const;
  BeersDebugStatus debugReportInvertSolutionError(
      const std::string source, const bool transposed,
      const double solve_error_norm, const double residual_error_norm,
      const bool force) const;

  // References:
  //
  // Pointers:

  // Class data members
  const BeersLp* lp_;
  const BeersScale* scale_;
  BeersInt* basic_index_;
  const BeersOptions* options_;
  BeersTimer* timer_;
  BeersSimplexAnalysis* analysis_;

  HFactor factor_;

  bool report_;
  double build_synthetic_tick_;

  ProductFormUpdate update_;

  // Simplex iterate data
  SimplexIterate simplex_iterate_;

  friend class HEkk;
  friend class HEkkPrimal;
  friend class HEkkDual;
};

#endif /* HSIMPLEXNLA_H_ */
