/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file model/BeersHessian.h
 * @brief
 */
#ifndef MODEL_BEERS_HESSIAN_H_
#define MODEL_BEERS_HESSIAN_H_

#include <vector>

#include "lp_data/HConst.h"
#include "util/BeersCDouble.h"
#include "util/BeersUtils.h"

// class BeersHessian;

class BeersHessian {
 public:
  BeersHessian() { clear(); }
  BeersInt dim_;
  HessianFormat format_;
  std::vector<BeersInt> start_;
  std::vector<BeersInt> index_;
  std::vector<double> value_;
  bool operator==(const BeersHessian& hessian) const;
  void product(const std::vector<double>& solution,
               std::vector<double>& product) const;
  void alphaProductPlusY(const double alpha, const std::vector<double>& x,
                         std::vector<double>& y) const;
  double objectiveValue(const std::vector<double>& solution) const;
  BeersCDouble objectiveCDoubleValue(const std::vector<double>& solution) const;
  void exactResize();
  void deleteCols(const BeersIndexCollection& index_collection);
  void clear();
  bool formatOk() const {
    return (this->format_ == HessianFormat::kTriangular ||
            this->format_ == HessianFormat::kSquare);
  };
  BeersInt numNz() const;
  bool empty() const;
  double diag(BeersInt i) const;
  BeersHessian toSquare() const;
  void print(const std::string& message = "") const;
};

#endif
