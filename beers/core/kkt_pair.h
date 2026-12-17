// -----------------------------------------------------------------------------
/// @file
/// @brief  The record of one column-based complementarity pair of the KKT
///         model: a follower variable at one of its bounds, complementary to
///         that bound's dual.  KktModel builds one record per pair in
///         add_complementarity_pairs and states there whether it handed the
///         pair to the MIP; the heuristics read the records through KktView.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_CORE_KKT_PAIR_H
#define BEERS_CORE_KKT_PAIR_H 1

namespace beers
{
  namespace core
  {
    // Kind of a complementarity pair.  Column-based pairs are VAR_LB or
    // VAR_UB; the constraint pairs are KktModel's row pairs.
    enum class ComplKind { CONSTRAINT, VAR_LB, VAR_UB };

    // A column-based complementarity pair: y_j at its lower bound (VAR_LB)
    // or at its upper bound (VAR_UB), complementary to that bound's dual
    // column.  The pair's primal residual is measured from bound_val, the
    // model bound of y_j on the pair's side when the pair was built.
    struct ComplColPair
    {
      int primal_col;    // y_j
      int dual_col;      // lambda_lb_j or lambda_ub_j
      ComplKind kind;    // VAR_LB or VAR_UB
      double bound_val;  // reference bound of the primal residual
      // The pair is registered with the MIP (Highs::addComplementarityPair).
      // False for a trivially satisfied pair: dual side fixed at 0, or the
      // primal side pinned to its reference bound.
      bool registered;

      // The residual is measured from the upper bound (VAR_UB).
      bool at_upper() const { return kind == ComplKind::VAR_UB; }
    };
  } // namespace core
} // namespace beers

#endif // BEERS_CORE_KKT_PAIR_H
