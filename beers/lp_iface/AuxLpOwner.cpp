/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/AuxLpOwner.cpp
 * @brief The set-up of an auxiliary LP of an owner (see AuxLpOwner.h).
 */
#include "beers/lp_iface/AuxLpOwner.h"

#include "beers/lp_iface/BeersObjectLp.h"
#include "beers/util/feature_controls.h"

namespace beers {
namespace util {

LpRouteClass aux_lp_owner_class(AuxLpOwner owner) {
  switch (owner) {
    case AuxLpOwner::kDvs: return LpRouteClass::kDvs;
    case AuxLpOwner::kCompletion: return LpRouteClass::kCompletion;
    case AuxLpOwner::kPolish: return LpRouteClass::kPolish;
    case AuxLpOwner::kStrategyCuts: return LpRouteClass::kStrategyCuts;
    case AuxLpOwner::kFollowerCheck: return LpRouteClass::kFollowerCheck;
    case AuxLpOwner::kUserDuals: return LpRouteClass::kUserDuals;
  }
  return LpRouteClass::kDvs;
}

void set_up_owned_lp(BeersObjectLp& lp, const FeatureControlFields& controls,
                     AuxLpOwner owner) {
  if (beers_lp_selected(controls)) lp.takeEngineRoutes();
  lp.setAuxiliaryRoutes(aux_lp_owner_class(owner));
  lp.selectSimplexSolver(controls);
}

uint32_t aux_lp_hints(const BeersObjectLp& lp) {
  return lp.routesHints(kLpHintAuxiliary) ? uint32_t(kLpHintAuxiliary)
                                          : uint32_t(kLpHintNone);
}

}  // namespace util
}  // namespace beers
