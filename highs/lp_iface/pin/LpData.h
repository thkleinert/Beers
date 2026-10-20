// Immutable LP data of pinlp: CSC and CSR of A, costs, bounds, norms.
// Available under the MIT License; see LICENSE.
//
// Spec sections 2 and 7.  Form: min c^T x + offset s.t. A x - s = 0,
// rowLower <= s <= rowUpper, colLower <= x <= colUpper; s is the row
// activity and the logical column of row i is -e_i.  A maximize model is
// loaded with c negated (sense() remembers it; callers negate exported
// objective and duals).  Bounds with |v| >= kLpInfiniteBound become +-inf.
// Explicit zeros are dropped and duplicate (row, column) entries are summed
// at load (simplest well-defined choice; the neutral LpModel allows both).
// Index and value arrays are separate (SoA); double arrays are 64-byte
// aligned.  The cross maps cscToCsr / csrToCsc serve EligibleRows (6.1).
//
// The load declines (returns false) when nnz(A) >= 2^31 - 1, a coefficient
// or cost is not finite, a bound is NaN or an index is out of range.
//
// Scaling (Addendum C2, mandatory by default): A' = R A C with R_i, C_j
// powers of two from geometric equilibration (rows then columns per pass;
// 2 passes minimum, 4 maximum, stopping early when the worst row max/min
// ratio improves by less than 10%; exponents clamped to [-30, 30]).  Every
// array of this class holds SCALED data only: a'_ij = a_ij R_i C_j,
// c'_j = C_j c_j, l'_j = l_j / C_j, u'_j = u_j / C_j, row bounds times R_i.
// Scaling by powers of two is exact, so originals are recovered bitwise by
// dividing by the scales (originalValue()).  Internal variables: x'_j =
// x_j / C_j, s'_i = R_i s_i; logical columns stay -e_i, so y = R y' and
// d_j = d'_j / C_j.  positionScale(v) = C_j for structural v = j and
// 1 / R_i for the logical v = n + i: B' = R B diag(positionScale(head)).
// The log2 of |a| used by the equilibration comes from frexp (exact
// exponent plus mantissa), so the scales are deterministic.
#ifndef LP_IFACE_PIN_LP_DATA_H_
#define LP_IFACE_PIN_LP_DATA_H_

#include <cstdint>
#include <string>
#include <vector>

#include "lp_iface/LpSolverTypes.h"
#include "lp_iface/pin/IndexedVector.h"

namespace pinlp {

class LpData {
 public:
  // scale = false keeps R = C = I (tests and A/B only).
  bool load(const LpModel& model, std::string* why = nullptr, bool scale = true);

  int numCol() const { return n_; }
  int numRow() const { return m_; }
  int64_t numNz() const { return int64_t(rowIndex_.size()); }
  bool maximize() const { return maximize_; }
  double offset() const { return offset_; }

  // CSC: column j holds rowIndex/colValue [colStart[j], colStart[j+1]).
  const int32_t* colStart() const { return colStart_.data(); }
  const int32_t* rowIndex() const { return rowIndex_.data(); }
  const double* colValue() const { return colValue_.data(); }
  // Every column lists its rows in ascending order (R5: a row-wise pass in
  // ascending rows then sums each column in the CSC order).
  bool rowSortedColumns() const { return rowSortedColumns_; }
  // CSR: row i holds colIndex/rowValue [rowStart[i], rowStart[i+1]).
  const int32_t* rowStart() const { return rowStart_.data(); }
  const int32_t* colIndex() const { return colIndex_.data(); }
  const double* rowValue() const { return rowValue_.data(); }
  // Entry e of the CSC sits at cscToCsr[e] in the CSR, and back.
  const int32_t* cscToCsr() const { return cscToCsr_.data(); }
  const int32_t* csrToCsc() const { return csrToCsc_.data(); }

  // Cost in minimize convention.
  const double* cost() const { return cost_.data(); }
  const double* colLower() const { return colLower_.data(); }
  const double* colUpper() const { return colUpper_.data(); }
  const double* rowLower() const { return rowLower_.data(); }
  const double* rowUpper() const { return rowUpper_.data(); }
  // ||a_j||^2 for structurals (logicals have norm 1).
  const double* colNorm2() const { return colNorm2_.data(); }

  // Of the scaled matrix.
  double maxAbsValue() const { return maxAbs_; }
  double minAbsValue() const { return minAbs_; }

  // Scale factors (powers of two) and their exponents.
  double rowScale(int i) const { return rowScale_[size_t(i)]; }
  double colScale(int j) const { return colScale_[size_t(j)]; }
  int rowScaleExp(int i) const { return rowExp_[size_t(i)]; }
  int colScaleExp(int j) const { return colExp_[size_t(j)]; }
  // C_j for a structural, 1 / R_i for the logical n + i.
  double positionScale(int var) const {
    return var < n_ ? colScale_[size_t(var)] : 1.0 / rowScale_[size_t(var - n_)];
  }
  // Original coefficient of CSC entry e (exact).
  double originalValue(int32_t e, int col) const;
  int scalePasses() const { return scalePasses_; }

 private:
  void computeScaling(bool scale);
  int n_ = 0;
  int m_ = 0;
  bool maximize_ = false;
  double offset_ = 0;
  std::vector<int32_t> colStart_, rowIndex_;
  bool rowSortedColumns_ = true;
  DoubleArray colValue_;
  std::vector<int32_t> rowStart_, colIndex_;
  DoubleArray rowValue_;
  std::vector<int32_t> cscToCsr_, csrToCsc_;
  DoubleArray cost_, colLower_, colUpper_, rowLower_, rowUpper_, colNorm2_;
  double maxAbs_ = 0;
  double minAbs_ = 0;
  std::vector<int32_t> rowExp_, colExp_;
  std::vector<double> rowScale_, colScale_;
  int scalePasses_ = 0;
};

// Partitioned row-wise copy of the structural columns (spec 6.1/7).  The
// eligible entries of row i are [rowStart[i], eligEnd[i]); setEligible
// moves a column's entries across the boundary in O(nnz(a_j)).  Logical
// columns are priced separately (spec 6.2 step 3) and are not stored here.
class EligibleRows {
 public:
  // eligible[j] != 0 marks structural j eligible (nullptr: all eligible).
  void build(const LpData& lp, const uint8_t* eligible);
  void setEligible(int j, bool on);
  bool isEligible(int j) const { return eligible_[j] != 0; }
  // Applies a list of (column, on) changes (S1 restore diffs).
  void applyStatusDiff(const int32_t* cols, const uint8_t* on, int count);

  const int32_t* rowStart() const { return rowStart_.data(); }
  const int32_t* eligEnd() const { return eligEnd_.data(); }
  const int32_t* colOf() const { return colOf_.data(); }
  const double* value() const { return val_.data(); }
  // Consistency check of the partition and cross pointers (tests).
  bool check(const LpData& lp) const;

 private:
  const LpData* lp_ = nullptr;
  std::vector<int32_t> rowStart_, eligEnd_, colOf_;
  DoubleArray val_;
  std::vector<int32_t> cscToRow_, rowToCsc_;
  std::vector<uint8_t> eligible_;
  std::vector<int32_t> front_, back_;  // build scratch (fill pointers per row)
};

}  // namespace pinlp

#endif
