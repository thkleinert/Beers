/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/BeersTransformedLp.h
 * @brief LP transformations useful for cutting plane separation. This includes
 * bound substitution with simple and variable bounds, handling of slack
 * variables, flipping the complementation of integers.
 */

#ifndef MIP_BEERS_TRANSFORMED_LP_H_
#define MIP_BEERS_TRANSFORMED_LP_H_

#include <vector>

#include "lp_data/HConst.h"
#include "mip/BeersImplications.h"
#include "util/BeersCDouble.h"
#include "util/BeersInt.h"
#include "util/BeersSparseVectorSum.h"

class BeersLpRelaxation;

/// Helper class to compute single-row relaxations from the current LP
/// relaxation by substituting bounds and aggregating rows
class BeersTransformedLp {
 private:
  const BeersLpRelaxation& lprelaxation;
  const BeersDomain& globaldom_;

  std::vector<std::pair<BeersInt, BeersImplications::VarBound>> bestVub;
  std::vector<std::pair<BeersInt, BeersImplications::VarBound>> bestVlb;
  std::vector<double> simpleLbDist;
  std::vector<double> simpleUbDist;
  std::vector<double> lbDist;
  std::vector<double> ubDist;
  std::vector<double> boundDist;
  enum class BoundType : uint8_t {
    kUnused,
    kSimpleUb,
    kSimpleLb,
    kVariableUb,
    kVariableLb,
  };
  std::vector<BoundType> boundTypes;
  BeersSparseVectorSum vectorsum;

 public:
  BeersTransformedLp(const BeersLpRelaxation& lprelaxation,
                     BeersImplications& implications,
                     const BeersDomain& globaldom);

  double boundDistance(BeersInt col) const { return boundDist[col]; }

  // The bound substitution and its reversal.  The right-hand side is kept
  // in double-double and every substitution term (a coefficient times a
  // bound) is formed as an exact product: with a bound of order 1e10 the
  // substituted right-hand side is of that order, and rounding it to double
  // between transform() and untransform() would leave an absolute error of
  // up to half an ulp there (about 1e-6) in the right-hand side of a cut
  // whose substitution terms cancel again.  The double overloads round once,
  // at the end.
  bool transform(std::vector<double>& vals, std::vector<double>& upper,
                 std::vector<double>& solval, std::vector<BeersInt>& inds,
                 BeersCDouble& rhs, bool& integralPositive,
                 bool preferVbds = false, bool enforceSameBds = false);
  bool transform(std::vector<double>& vals, std::vector<double>& upper,
                 std::vector<double>& solval, std::vector<BeersInt>& inds,
                 double& rhs, bool& integralPositive, bool preferVbds = false,
                 bool enforceSameBds = false);

  bool untransform(std::vector<double>& vals, std::vector<BeersInt>& inds,
                   BeersCDouble& rhs, bool integral = false);
  bool untransform(std::vector<double>& vals, std::vector<BeersInt>& inds,
                   double& rhs, bool integral = false);

  const BeersDomain& getGlobaldom() const { return globaldom_; }

  void initMultiRowTransform() {
    boundTypes.assign(boundTypes.size(), BoundType::kUnused);
  }
};

#endif
