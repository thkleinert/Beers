/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
#ifndef BEERS_IMPLICATIONS_H_
#define BEERS_IMPLICATIONS_H_

#include <algorithm>
#include <cassert>
#include <utility>
#include <vector>

#include "mip/BeersDomain.h"
#include "mip/BeersDomainChange.h"
#include "util/BeersHashTree.h"

class BeersCliqueTable;
class BeersLpRelaxation;

class BeersImplications {
  BeersInt nextCleanupCall;

  struct Implics {
    std::vector<BeersDomainChange> implics;
    bool computed = false;
  };
  std::vector<Implics> implications;
  int64_t numImplications;
  int64_t numVarBounds;
  int64_t maxVarBounds;

  bool computeImplications(BeersInt col, bool val);

 public:
  struct VarBound {
    double coef;
    double constant;

    double minValue() const {
      return static_cast<double>(static_cast<BeersCDouble>(constant) +
                                 std::min(coef, 0.0));
    }
    double maxValue() const {
      return static_cast<double>(static_cast<BeersCDouble>(constant) +
                                 std::max(coef, 0.0));
    }
  };

 private:
  std::vector<BeersHashTree<BeersInt, VarBound>> vubs;
  std::vector<BeersHashTree<BeersInt, VarBound>> vlbs;

 public:
  const BeersMipSolver& mipsolver;
  std::vector<BeersSubstitution> substitutions;
  std::vector<uint8_t> colsubstituted;
  BeersImplications(const BeersMipSolver& mipsolver) : mipsolver(mipsolver) {
    BeersInt numcol = mipsolver.numCol();
    implications.resize(2 * static_cast<size_t>(numcol));
    colsubstituted.resize(numcol);
    vubs.resize(numcol);
    vlbs.resize(numcol);
    nextCleanupCall = mipsolver.numNonzero();
    numImplications = 0;
    numVarBounds = 0;
    maxVarBounds = calcMaxVarBounds(numcol);
  }

  std::function<void(BeersInt, BeersInt, BeersInt, double)>
      storeLiftingOpportunity;

  void reset() {
    colsubstituted.clear();
    colsubstituted.shrink_to_fit();
    implications.clear();
    implications.shrink_to_fit();

    BeersInt numcol = mipsolver.numCol();
    implications.resize(2 * static_cast<size_t>(numcol));
    colsubstituted.resize(numcol);
    numImplications = 0;
    vubs.clear();
    vubs.shrink_to_fit();
    vubs.resize(numcol);
    vlbs.clear();
    vlbs.shrink_to_fit();
    vlbs.resize(numcol);
    numVarBounds = 0;
    maxVarBounds = calcMaxVarBounds(numcol);

    nextCleanupCall = mipsolver.numNonzero();
  }

  constexpr static int64_t calcMaxVarBounds(BeersInt numcol) {
    return int64_t{5000000} + 10 * static_cast<int64_t>(numcol);
  };

  BeersInt getNumImplications() const {
    return static_cast<BeersInt>(numImplications);
  }

  const std::vector<BeersDomainChange>& getImplications(BeersInt col, bool val,
                                                        bool& infeasible) {
    BeersInt loc = 2 * col + val;
    if (!implications[loc].computed)
      infeasible = computeImplications(col, val);
    else
      infeasible = false;

    assert(implications[loc].computed);

    return implications[loc].implics;
  }

  bool implicationsCached(BeersInt col, bool val) {
    BeersInt loc = 2 * col + val;
    return implications[loc].computed;
  }

  bool tooManyVarBounds() const { return numVarBounds >= maxVarBounds; }

  void strengthenVarBound(VarBound& vbnd, BeersInt multiplier) const;

  void addVUB(BeersInt col, BeersInt vubcol, double vubcoef,
              double vubconstant);

  void addVUB(BeersInt col, BeersInt vubcol, double vubcoef, double vubconstant,
              double colupperbound, bool colisinteger);

  void addVLB(BeersInt col, BeersInt vlbcol, double vlbcoef,
              double vlbconstant);

  void addVLB(BeersInt col, BeersInt vlbcol, double vlbcoef, double vlbconstant,
              double collowerbound, bool colisinteger);

  void columnTransformed(BeersInt col, double scale, double constant) {
    // Update variable bounds affected by transformation
    if (scale < 0) std::swap(vubs[col], vlbs[col]);

    auto transformVbd = [&](BeersInt, VarBound& vbd) {
      vbd.constant -= constant;
      vbd.constant /= scale;
      vbd.coef /= scale;
    };

    vlbs[col].for_each(transformVbd);
    vubs[col].for_each(transformVbd);

    // Update substitutions affected by transformation
    for (auto& substitution : substitutions) {
      if (substitution.substcol == col) {
        substitution.offset -= constant;
        substitution.offset /= scale;
        substitution.scale /= scale;
      }
    }
  }

  std::pair<BeersInt, VarBound> getBestVub(
      BeersInt col, const std::vector<double>& lpColValue,
      const std::vector<double>& lpColDual, double& bestUb,
      const BeersDomain& globaldom) const;

  std::pair<BeersInt, VarBound> getBestVlb(
      BeersInt col, const std::vector<double>& lpColValue,
      const std::vector<double>& lpColDual, double& bestLb,
      const BeersDomain& globaldom) const;

  bool runProbing(BeersInt col, BeersInt& numReductions);

  void rebuild(BeersInt ncols, const std::vector<BeersInt>& cIndex,
               const std::vector<BeersInt>& rIndex);

  void buildFrom(const BeersImplications& init);

  void separateImpliedBounds(const BeersLpRelaxation& lpRelaxation,
                             const std::vector<double>& sol,
                             BeersCutPool& cutpool, double feastol,
                             BeersDomain& globaldom, bool thread_safe);

  void cleanupVarbounds(BeersInt col);

  void cleanupVlb(BeersInt col, BeersInt vlbCol,
                  BeersImplications::VarBound& vlb, double lb, bool& redundant,
                  bool& infeasible, bool allowBoundChanges = true) const;

  void cleanupVub(BeersInt col, BeersInt vubCol,
                  BeersImplications::VarBound& vub, double ub, bool& redundant,
                  bool& infeasible, bool allowBoundChanges = true) const;

  void applyImplications(BeersDomain& domain, BeersInt col, BeersInt val);
};

#endif
