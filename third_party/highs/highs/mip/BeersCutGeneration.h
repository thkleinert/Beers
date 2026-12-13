/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file mip/BeersCutGeneration.h
 * @brief Class that generates cuts from single row relaxations
 *
 *
 */

#ifndef MIP_BEERS_CUT_GENERATION_H_
#define MIP_BEERS_CUT_GENERATION_H_

#include <cstdint>
#include <vector>

#include "lp_data/HConst.h"
#include "util/BeersCDouble.h"
#include "util/BeersInt.h"
#include "util/BeersRandom.h"

class BeersLpRelaxation;
class BeersTransformedLp;
class BeersCutPool;
class BeersDomain;

/// Helper class to compute single-row relaxations from the current LP
/// relaxation by substituting bounds and aggregating rows
class BeersCutGeneration {
 private:
  const BeersLpRelaxation& lpRelaxation;
  BeersCutPool& cutpool;
  BeersRandom randgen;
  std::vector<BeersInt> cover;
  BeersCDouble coverweight;
  BeersCDouble lambda;
  std::vector<double> upper;
  std::vector<double> solval;
  std::vector<uint8_t> complementation;
  std::vector<uint8_t> isintegral;
  const double feastol;
  const double epsilon;

  double* vals;
  BeersInt* inds;
  BeersCDouble rhs;
  bool integralSupport;
  bool integralCoefficients;
  BeersInt rowlen;
  double initialScale;

  std::vector<BeersInt> integerinds;
  std::vector<double> deltas;

  std::vector<double> tmpVals;
  std::vector<BeersInt> tmpInds;
  std::vector<uint8_t> tmpComplementation;
  std::vector<double> tmpSolval;

  bool determineCover(bool lpSol = true);

  void separateLiftedKnapsackCover();

  bool separateLiftedMixedBinaryCover();

  bool separateLiftedMixedIntegerCover();

  bool cmirCutGenerationHeuristic(double minEfficacy,
                                  bool onlyInitialCMIRScale = false);

  double scale(double val);

  /// \p skipTinyDrop is a per-call policy, NOT solver state: one
  /// BeersCutGeneration object is reused across generateCut /
  /// generateConflict / finalizeAndAddCut (BeersPathSeparator does exactly
  /// that), so a sticky member would let one entry point inherit another's
  /// setting.
  bool postprocessCut(const BeersDomain& globaldom, bool skipTinyDrop);

  bool preprocessBaseInequality(bool& hasUnboundedInts, bool& hasGeneralInts,
                                bool& hasContinuous);

  void flipComplementation(BeersInt index);

  void removeComplementation();

  void updateViolationAndNorm(BeersInt index, double aj, double& violation,
                              double& norm) const;

  bool tryGenerateCut(std::vector<BeersInt>& inds, std::vector<double>& vals,
                      bool hasUnboundedInts, bool hasGeneralInts,
                      bool hasContinuous, double minEfficacy,
                      bool onlyInitialCMIRScale = false,
                      bool allowRejectCut = true, bool lpSol = true);

 public:
  BeersCutGeneration(const BeersLpRelaxation& lpRelaxation,
                     BeersCutPool& cutpool);

  /// separates the LP solution for the given single row relaxation
  bool generateCut(BeersTransformedLp& transLp, std::vector<BeersInt>& inds,
                   std::vector<double>& vals, double& rhs,
                   bool onlyInitialCMIRScale = false);

  /// generate a conflict from the given proof constraint which cuts of the
  /// given local domain
  bool generateConflict(const BeersDomain& localdom,
                        const BeersDomain& globaldom,
                        std::vector<BeersInt>& proofinds,
                        std::vector<double>& proofvals, double& proofrhs);

  /// applies postprocessing to an externally generated cut and adds it to the
  /// cutpool if it is violated enough.
  ///
  /// skipTinyDrop controls the tiny-coefficient cleanup; see
  /// beersSafeDropTinyCoefficients and its use in postprocessCut.  It
  /// defaults to the historical behaviour.
  ///
  /// propagate / extractCliques are forwarded verbatim to
  /// BeersCutPool::addCut; their defaults are addCut's own, so a caller that
  /// does not care (BeersPathSeparator) keeps the upstream behaviour.  A
  /// caller whose cuts have no clique structure -- e.g. continuous cuts over
  /// KKT variables -- should pass extractCliques = false explicitly rather
  /// than pay the (fruitless) clique extraction.
  bool finalizeAndAddCut(const BeersDomain& globaldom,
                         std::vector<BeersInt>& inds, std::vector<double>& vals,
                         double& rhs, bool skipTinyDrop = false,
                         bool propagate = true, bool extractCliques = true);
};

#endif
