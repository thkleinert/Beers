/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/AuxLpOwner.h
 * @brief The owners of the auxiliary LPs the node-LP engine answers, and
 * the set-up of an LP of an owner on its solver object: its routes, its
 * tally class and its simplex solver (beers/lp_iface/AuxLpOwner.cpp).
 * The preset and the factories of the auxiliary LPs build on it
 * (beers/data/aux_lp.h); the lambda clean-up sets up its elastic repair
 * LP with it (beers/mip/LambdaCleanup.cpp).
 */
#ifndef LP_IFACE_AUX_LP_OWNER_H_
#define LP_IFACE_AUX_LP_OWNER_H_

#include <cstdint>

#include "beers/lp_iface/LpRouteTally.h"

class BeersObjectLp;

namespace beers {
namespace util {

struct FeatureControlFields;

// The auxiliary LPs the node-LP engine answers, by owner: the owner of
// an LP selects its row in the LP-route tally (the three primal
// heuristics, the Kelley LP of the strategy-value root cuts, the
// direction LP of the follower unboundedness check, the dual completion
// LP of the user-heuristic services).  (PADM's block LPs have a control
// and a factory of their own: make_lp_from, beers/data/aux_lp.h.)
enum class AuxLpOwner {
  kDvs,
  kCompletion,
  kPolish,
  kStrategyCuts,
  kFollowerCheck,
  kUserDuals
};

// The tally class of an LP of `owner`.
LpRouteClass aux_lp_owner_class(AuxLpOwner owner);

// The set-up of an LP of `owner` that is not built with the auxiliary
// preset (the site configures it): with the engine's routes (no cleanup
// lane, the owner's tally class) when the node-LP engine is selected in
// `controls`, the plain LP otherwise.  Solves carry aux_lp_hints.
void set_up_owned_lp(BeersObjectLp& lp, const FeatureControlFields& controls,
                     AuxLpOwner owner);

// The hints of a solve on `lp`: kLpHintAuxiliary on an instance that
// routes it, none on any other.
uint32_t aux_lp_hints(const BeersObjectLp& lp);

}  // namespace util
}  // namespace beers

#endif  // LP_IFACE_AUX_LP_OWNER_H_
