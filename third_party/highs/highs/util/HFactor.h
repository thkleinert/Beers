/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file util/HFactor.h
 * @brief Basis matrix factorization, update and solves for HiGHS
 */
#ifndef HFACTOR_H_
#define HFACTOR_H_

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <memory>
#include <vector>

#include "io/BeersIO.h"
#include "lp_data/HConst.h"
#include "util/BeersTimer.h"
#include "util/HVector.h"
#include "util/BeersSparseMatrix.h"

// Uses max and min for local in-line functions
using std::max;
// using std::min;
using std::vector;

// Returned by HFactor::build when its kernel stops at the work limit
// or the time limit
const BeersInt kBuildKernelReturnTimeout = -1;

struct InvertibleRepresentation {
  // Factor L
  std::vector<BeersInt> l_pivot_index;
  std::vector<BeersInt> l_pivot_lookup;
  std::vector<BeersInt> l_start;
  std::vector<BeersInt> l_index;
  std::vector<double> l_value;
  std::vector<BeersInt> lr_start;
  std::vector<BeersInt> lr_index;
  std::vector<double> lr_value;

  // Factor U
  std::vector<BeersInt> u_pivot_lookup;
  std::vector<BeersInt> u_pivot_index;
  std::vector<double> u_pivot_value;

  //  BeersInt u_total_x;
  std::vector<BeersInt> u_start;
  std::vector<BeersInt> u_last_p;
  std::vector<BeersInt> u_index;
  std::vector<double> u_value;

  std::vector<BeersInt> ur_start;
  std::vector<BeersInt> ur_lastp;
  std::vector<BeersInt> ur_space;
  std::vector<BeersInt> ur_index;
  std::vector<double> ur_value;
  std::vector<BeersInt> pf_start;
  std::vector<BeersInt> pf_index;
  std::vector<double> pf_value;
  std::vector<BeersInt> pf_pivot_index;
  std::vector<double> pf_pivot_value;
  void clear();
};

/**
 * @brief Basis matrix factorization, update and solves for HiGHS
 *
 * Class for the following
 *
 * Basis matrix factorization \f$PBQ=LU\f$
 *
 * Update according to \f$B'=B+(\mathbf{a}_q-B\mathbf{e}_p)\mathbf{e}_p^T\f$
 *
 * Solves \f$B\mathbf{x}=\mathbf{b}\f$ (FTRAN) and
 * \f$B^T\mathbf{x}=\mathbf{b}\f$ (BTRAN)
 *
 * HFactor is initialised using HFactor::setup, which takes copies of
 * the pointers to the constraint matrix starts, indices, values and
 * basic column indices.
 *
 * Forming \f$PBQ=LU\f$ (INVERT) is performed using HFactor::build
 *
 * Solving \f$B\mathbf{x}=\mathbf{b}\f$ (FTRAN) is performed using
 * HFactor::ftran
 *
 * Solving \f$B^T\mathbf{x}=\mathbf{b}\f$ (BTRAN) is performed using
 * HFactor::btran
 *
 * Updating the invertible representation of the basis matrix
 * according to \f$B'=B+(\mathbf{a}_q-B\mathbf{e}_p)\mathbf{e}_p^T\f$
 * is performed by HFactor::update. UPDATE requires vectors
 * \f$B^{-1}\mathbf{a}_q\f$ and \f$B^{-T}\mathbf{e}_q\f$, together
 * with the index of the pivotal row.
 *
 * HFactor assumes that the basic column indices are kept up-to-date
 * externally as basis changes take place. INVERT permutes the basic
 * column indices, since these define the order of the solution values
 * after FTRAN, and the assumed order of the RHS before BTRAN
 *
 */
class HFactor {
 public:
  HFactor()
      : build_realTick(0.0),
        build_synthetic_tick(0.0),
        build_kernel_work(0.0),
        rank_deficiency(0),
        basis_matrix_num_el(0),
        invert_num_el(0),
        kernel_dim(0),
        kernel_num_el(0),
        num_row(0),
        num_col(0),
        num_basic(0),
        a_matrix_valid(false),
        a_start(nullptr),
        a_index(nullptr),
        a_value(nullptr),
        basic_index(nullptr),
        pivot_threshold(0.0),
        pivot_tolerance(0.0),
        beers_debug_level(0),
        time_limit_(kBeersInf),
        work_limit_(kBeersInf),
        use_original_HFactor_logic(false),
        debug_report_(false),
        basis_matrix_limit_size(0),
        update_method(0),
        build_timer_(nullptr),
        nwork(0),
        u_merit_x(0),
        // clang-format off
        u_total_x(0) {};
  // clang-format on

  /**
   * @brief Copy problem size and pointers of constraint matrix, and set
   * up space for INVERT
   *
   * Copy problem size and pointers to coefficient matrix, allocate
   * working buffer for INVERT, allocate space for basis matrix, L, U
   * factor and Update buffer, allocated space for Markowitz matrices,
   * count-link-list, L factor and U factor
   */

  void setup(const BeersSparseMatrix& a_matrix,
             std::vector<BeersInt>& basic_index,
             const double pivot_threshold = kDefaultPivotThreshold,
             const double pivot_tolerance = kDefaultPivotTolerance,
             const BeersInt beers_debug_level = kBeersDebugLevelMin,
             const BeersLogOptions* log_options = NULL);

  void setupGeneral(const BeersSparseMatrix* a_matrix, BeersInt num_basic,
                    BeersInt* basic_index,
                    const double pivot_threshold = kDefaultPivotThreshold,
                    const double pivot_tolerance = kDefaultPivotTolerance,
                    const BeersInt beers_debug_level = kBeersDebugLevelMin,
                    const BeersLogOptions* log_options = NULL);

  void setup(const BeersInt num_col,   //!< Number of columns
             const BeersInt num_row,   //!< Number of rows
             const BeersInt* a_start,  //!< Column starts of constraint matrix
             const BeersInt* a_index,  //!< Row indices of constraint matrix
             const double* a_value,    //!< Row values of constraint matrix
             BeersInt* basic_index,    //!< Indices of basic variables
             const double pivot_threshold =
                 kDefaultPivotThreshold,  //!< Pivoting threshold
             const double pivot_tolerance =
                 kDefaultPivotTolerance,  //!< Min absolute pivot
             const BeersInt beers_debug_level = kBeersDebugLevelMin,
             const BeersLogOptions* log_options = NULL,
             const bool use_original_HFactor_logic = true,
             const BeersInt update_method = kUpdateMethodFt);

  void setupGeneral(
      const BeersInt num_col,    //!< Number of columns
      const BeersInt num_row,    //!< Number of rows
      const BeersInt num_basic,  //!< Number of indices in basic_index
      const BeersInt* a_start,   //!< Column starts of constraint matrix
      const BeersInt* a_index,   //!< Row indices of constraint matrix
      const double* a_value,     //!< Row values of constraint matrix
      BeersInt* basic_index,     //!< Indices of "basic" variables
      const double pivot_threshold =
          kDefaultPivotThreshold,  //!< Pivoting threshold
      const double pivot_tolerance =
          kDefaultPivotTolerance,  //!< Min absolute pivot
      const BeersInt beers_debug_level = kBeersDebugLevelMin,
      const BeersLogOptions* log_options = NULL,
      const bool use_original_HFactor_logic = true,
      const BeersInt update_method = kUpdateMethodFt);

  void setupMatrix(
      const BeersInt* a_start,  //!< Column starts of constraint matrix
      const BeersInt* a_index,  //!< Row indices of constraint matrix
      const double* a_value);   //!< Row values of constraint matrix
  void setupMatrix(const BeersSparseMatrix* a_matrix);
  /**
   * @brief Form \f$PBQ=LU\f$ for basis matrix \f$B\f$ or report degree of rank
   * deficiency.
   *
   * @return 0 if successful, otherwise rank_deficiency>0
   *
   */
  BeersInt build();

  /**
   * @brief Solve \f$B\mathbf{x}=\mathbf{b}\f$ (FTRAN)
   */
  void ftranCall(
      HVector& vector,               //!< RHS vector \f$\mathbf{b}\f$
      const double expected_density  //!< Expected density of the result
      ) const;

  void ftranCall(std::vector<double>& vector);

  /**
   * @brief Solve \f$B^T\mathbf{x}=\mathbf{b}\f$ (BTRAN)
   */
  void btranCall(
      HVector& vector,               //!< RHS vector \f$\mathbf{b}\f$
      const double expected_density  //!< Expected density of the result
      ) const;

  void btranCall(std::vector<double>& vector);

  /**
   * @brief Update according to
   * \f$B'=B+(\mathbf{a}_q-B\mathbf{e}_p)\mathbf{e}_p^T\f$
   */
  void update(HVector* aq,     //!< Vector \f$B^{-1}\mathbf{a}_q\f$
              HVector* ep,     //!< Vector \f$B^{-T}\mathbf{e}_p\f$
              BeersInt* iRow,  //!< Index of pivotal row
              BeersInt* hint   //!< Reinversion status
  );

  /**
   * @brief Sets pivoting threshold
   */
  bool setPivotThreshold(
      const double new_pivot_threshold = kDefaultPivotThreshold);

  /**
   * @brief Sets a wall-clock limit in seconds on build: its kernel
   * stops once build has run that long
   */
  void setTimeLimit(const double time_limit);

  /**
   * @brief Sets a limit on the work of build's kernel, counted in
   * matrix entries visited: the kernel stops once its work exceeds
   * the limit. Unlike the time limit, the outcome does not depend on
   * the machine or its load
   */
  void setWorkLimit(const double work_limit);

  /**
   * @brief Wall clock time for INVERT
   */
  double build_realTick;

  /**
   * @brief The synthetic clock for INVERT
   */
  double build_synthetic_tick;

  /**
   * @brief Work of the last build's kernel, in matrix entries visited
   */
  double build_kernel_work;

  // Rank deficiency information

  /**
   * @brief Degree of rank deficiency in \f$B\f$
   */
  BeersInt rank_deficiency;

  /**
   * @brief Rows not pivoted on
   */
  vector<BeersInt> row_with_no_pivot;

  /**
   * @brief (Basis matrix) columns not pivoted on
   */
  vector<BeersInt> col_with_no_pivot;

  /**
   * @brief Variables not pivoted on
   */
  vector<BeersInt> var_with_no_pivot;

  /**
   * @brief Gets a_start since it is private
   */
  const BeersInt* getAstart() const { return a_start; }

  /**
   * @brief Gets a_index since it is private
   */
  const BeersInt* getAindex() const { return a_index; }

  /**
   * @brief Gets a_value since it is private
   */
  const double* getAvalue() const { return a_value; }

  void reportLu(const BeersInt l_u_or_both = kReportLuBoth,
                const bool full = true) const;
  void reportAsm() const;

  InvertibleRepresentation getInvert() const;
  void setInvert(const InvertibleRepresentation& invert);

  void setDebugReport(const bool debug_report) {
    this->debug_report_ = debug_report;
  }

  // Properties of data held in HFactor.h
  BeersInt basis_matrix_num_el;
  BeersInt invert_num_el;
  BeersInt kernel_dim;
  BeersInt kernel_num_el;

  /**
   * Data of the factor
   */

  // private:
  // Problem size, coefficient matrix and update method
  BeersInt num_row;
  BeersInt num_col;
  BeersInt num_basic;
  double inv_num_row;  // 1.0/num_row

 private:
  bool a_matrix_valid;
  const BeersInt* a_start;
  const BeersInt* a_index;
  const double* a_value;
  BeersInt* basic_index;
  double pivot_threshold;
  double pivot_tolerance;
  BeersInt beers_debug_level;
  double time_limit_;
  double work_limit_;

  struct LogData {
    bool output_flag;
    bool log_to_console;
    BeersInt log_dev_level;
  };
  std::unique_ptr<LogData> log_data;
  BeersLogOptions log_options;

  bool use_original_HFactor_logic;
  bool debug_report_;
  BeersInt basis_matrix_limit_size;
  BeersInt update_method;

  // Internal timing
  BeersTimer* build_timer_;

  // Working buffer
  BeersInt nwork;
  vector<BeersInt> iwork;
  vector<double> dwork;

  // Basis matrix
  vector<BeersInt> b_var;  // Temp
  vector<BeersInt> b_start;
  vector<BeersInt> b_index;
  vector<double> b_value;

  // Permutation
  vector<BeersInt> permute;

  // Kernel matrix
  vector<BeersInt> mc_var;  // Temp
  vector<BeersInt> mc_start;
  vector<BeersInt> mc_count_a;
  vector<BeersInt> mc_count_n;
  vector<BeersInt> mc_space;
  vector<BeersInt> mc_index;
  vector<double> mc_value;
  vector<double> mc_min_pivot;

  // Row wise kernel matrix
  vector<BeersInt> mr_start;
  vector<BeersInt> mr_count;
  vector<BeersInt> mr_space;
  vector<BeersInt> mr_count_before;
  vector<BeersInt> mr_index;

  // Kernel column buffer
  vector<BeersInt> mwz_column_index;
  vector<char> mwz_column_mark;
  vector<double> mwz_column_array;

  // Count link list
  vector<BeersInt> col_link_first;
  vector<BeersInt> col_link_next;
  vector<BeersInt> col_link_last;

  vector<BeersInt> row_link_first;
  vector<BeersInt> row_link_next;
  vector<BeersInt> row_link_last;

  // Factor L
  vector<BeersInt> l_pivot_lookup;
  vector<BeersInt> l_pivot_index;

  vector<BeersInt> l_start;
  vector<BeersInt> l_index;
  vector<double> l_value;
  vector<BeersInt> lr_start;
  vector<BeersInt> lr_index;
  vector<double> lr_value;

  // Factor U
  vector<BeersInt> u_pivot_lookup;
  vector<BeersInt> u_pivot_index;
  vector<double> u_pivot_value;

  BeersInt u_merit_x;  // Only in PF and MPF
  BeersInt u_total_x;  // Only in PF and MPF
  vector<BeersInt> u_start;
  vector<BeersInt> u_last_p;
  vector<BeersInt> u_index;
  vector<double> u_value;
  vector<BeersInt> ur_start;
  vector<BeersInt> ur_lastp;
  vector<BeersInt> ur_space;
  vector<BeersInt> ur_index;
  vector<double> ur_value;

  // Update buffer
  vector<double> pf_pivot_value;
  vector<BeersInt> pf_pivot_index;
  vector<BeersInt> pf_start;
  vector<BeersInt> pf_index;
  vector<double> pf_value;

  HVector rhs_;

  // Implementation
  void buildSimple();
  //    void buildKernel();
  BeersInt buildKernel();
  void buildHandleRankDeficiency();
  void buildMarkSingC();
  void buildFinish();
  void zeroCol(const BeersInt iCol, const double pivot_multiplier,
               int64_t& work);
  void luClear();

  void reportIntVector(const std::string name,
                       const vector<BeersInt> entry) const;
  void reportDoubleVector(const std::string name,
                          const vector<double> entry) const;

  void ftranL(HVector& vector, const double expected_density) const;
  void btranL(HVector& vector, const double expected_density) const;
  void ftranU(HVector& vector, const double expected_density) const;
  void btranU(HVector& vector, const double expected_density) const;

  void ftranFT(HVector& vector) const;
  void btranFT(HVector& vector) const;
  void ftranPF(HVector& vector) const;
  void btranPF(HVector& vector) const;
  void ftranMPF(HVector& vector) const;
  void btranMPF(HVector& vector) const;
  void ftranAPF(HVector& vector) const;
  void btranAPF(HVector& vector) const;

  void updateCFT(HVector* aq, HVector* ep, BeersInt* iRow);
  void updateFT(HVector* aq, HVector* ep, BeersInt iRow);
  void updatePF(HVector* aq, BeersInt iRow, BeersInt* hint);
  void updateMPF(HVector* aq, HVector* ep, BeersInt iRow, BeersInt* hint);
  void updateAPF(HVector* aq, HVector* ep, BeersInt iRow);

  /**
   * Local in-line functions
   */
  void colInsert(const BeersInt iCol, const BeersInt iRow, const double value) {
    const BeersInt iput = mc_start[iCol] + mc_count_a[iCol]++;
    mc_index[iput] = iRow;
    mc_value[iput] = value;
  }
  void colStoreN(const BeersInt iCol, const BeersInt iRow, const double value) {
    const BeersInt iput =
        mc_start[iCol] + mc_space[iCol] - (++mc_count_n[iCol]);
    mc_index[iput] = iRow;
    mc_value[iput] = value;
  }
  void colFixMax(const BeersInt iCol) {
    double max_value = 0;
    for (BeersInt k = mc_start[iCol]; k < mc_start[iCol] + mc_count_a[iCol];
         k++)
      max_value = max(max_value, fabs(mc_value[k]));
    // Record the minimum value for an acceptable pivot in this column. It
    // cannot just be max_value * pivot_threshold, since this may be less
    // than pivot_tolerance, which would allow a pivot below pivot_tolerance
    // to be chosen rather than a larger entry that satisfies the tolerance.
    // Such a pivot is then deferred as singular and zeroCol discards the
    // larger entry, a false rank deficiency.
    mc_min_pivot[iCol] = max(max_value * pivot_threshold, pivot_tolerance);
  }

  // The delete functions add the number of entries they scan to work
  double colDelete(const BeersInt iCol, const BeersInt iRow, int64_t& work) {
    BeersInt idel = mc_start[iCol];
    BeersInt imov = idel + (--mc_count_a[iCol]);
    while (mc_index[idel] != iRow) idel++;
    work += idel - mc_start[iCol] + 1;
    double pivot_multiplier = mc_value[idel];
    mc_index[idel] = mc_index[imov];
    mc_value[idel] = mc_value[imov];
    return pivot_multiplier;
  }

  void rowInsert(const BeersInt iCol, const BeersInt iRow) {
    BeersInt iput = mr_start[iRow] + mr_count[iRow]++;
    mr_index[iput] = iCol;
  }

  void rowDelete(const BeersInt iCol, const BeersInt iRow, int64_t& work) {
    BeersInt idel = mr_start[iRow];
    BeersInt imov = idel + (--mr_count[iRow]);
    while (mr_index[idel] != iCol) idel++;
    work += idel - mr_start[iRow] + 1;
    mr_index[idel] = mr_index[imov];
  }

  void clinkAdd(const BeersInt index, const BeersInt count) {
    const BeersInt mover = col_link_first[count];
    col_link_last[index] = -2 - count;
    col_link_next[index] = mover;
    col_link_first[count] = index;
    if (mover >= 0) col_link_last[mover] = index;
  }

  void clinkDel(const BeersInt index) {
    const BeersInt xlast = col_link_last[index];
    const BeersInt xnext = col_link_next[index];
    if (xlast >= 0)
      col_link_next[xlast] = xnext;
    else
      col_link_first[-xlast - 2] = xnext;
    if (xnext >= 0) col_link_last[xnext] = xlast;
  }

  void rlinkAdd(const BeersInt index, const BeersInt count) {
    const BeersInt mover = row_link_first[count];
    row_link_last[index] = -2 - count;
    row_link_next[index] = mover;
    row_link_first[count] = index;
    if (mover >= 0) row_link_last[mover] = index;
  }

  void rlinkDel(const BeersInt index) {
    const BeersInt xlast = row_link_last[index];
    const BeersInt xnext = row_link_next[index];
    if (xlast >= 0)
      row_link_next[xlast] = xnext;
    else
      row_link_first[-xlast - 2] = xnext;
    if (xnext >= 0) row_link_last[xnext] = xlast;
  }
  friend class HSimplexNla;
};

#endif /* HFACTOR_H_ */
