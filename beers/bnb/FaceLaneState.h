/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    This file is part of the HiGHS linear optimization suite           */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file beers/bnb/FaceLaneState.h
 * @brief The face lane's state on an LP relaxation
 * (HighsLpRelaxation::faceCanonicalPoint, beers/bnb/LpRelaxationFace.cpp):
 * the face LP, its edit buffers, its rebuild signature, its bounds, the
 * previous call's anatomy marks and the start rule's state.
 */
#ifndef BEERS_MIP_FACE_LANE_STATE_H_
#define BEERS_MIP_FACE_LANE_STATE_H_

#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

#include "beers/lp_iface/BeersObjectLp.h"

namespace beers {
namespace mip {

struct FaceLaneState {
  // faceCanonicalPoint's own LP (a copy of the node LP with face bounds) and
  // its warm-start state: an LP on its own solver object (with the MIP's
  // node-LP engine options, BeersObjectLp::setUpRouted), created on first
  // use and kept across nodes.  Solved under kLpHintBilevelCleanup, so the
  // solver object's resident Beers LP cleanup lane answers it
  // (bilevel_simplex_solver=beers-lp); the built-in simplex solves it
  // otherwise.  No raw solver is involved.
  std::unique_ptr<BeersObjectLp> lp;
  std::vector<LpIndex> edit_index, redit_index;
  std::vector<double> edit_lower, edit_upper;
  std::vector<double> redit_lower, redit_upper;
  // Rebuild signature of the face LP: each row's origin and cut-pool slot,
  // the slot's occupancy generation (a recycled slot holds another cut), the
  // restart count (model rows change) and the total nonzero count.
  std::vector<std::pair<HighsInt, HighsInt>> sig_rows;
  std::vector<uint32_t> sig_gen;
  HighsInt sig_restarts = -1;
  int64_t sig_nnz = -1;
  std::vector<double> col_lower, col_upper, row_lower, row_upper;
  // Anatomy only (BEERS_FACE_CANON_STATS): the previous call's node
  // bounds and fix marks.
  std::vector<double> prev_lo, prev_up;
  std::vector<uint8_t> prev_fix, prev_rfix;
  // Depth of the previous face solve (-1 none) and the node-basis scratch
  // of the start rule.
  HighsInt prev_depth = -1;
  bool start_off = false;  // a node start failed: rule off (sticky)
  LpBasis node_basis;
  LpBasis prev_basis;  // the face optimum before a node start

  // A model load (a restart's presolved model) starts the lane afresh: its
  // first face solve is cold again and its sticky start / lane decisions
  // are re-learned on the new model.  The face LP and its signature stay;
  // the signature decides whether the LP is rebuilt.
  void restartStarts() {
    prev_depth = -1;
    start_off = false;
  }

  // What a copy of the relaxation keeps: nothing.  A copy builds its own
  // face LP on first use.
  static FaceLaneState keptByCopy(const FaceLaneState&) {
    return FaceLaneState();
  }
};

}  // namespace mip
}  // namespace beers

#endif  // BEERS_MIP_FACE_LANE_STATE_H_
