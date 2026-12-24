// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// Dual ratio test of Beers LP: Harris two-pass with bound flipping.
//
// Leaving row r with primal violation delta (sign +1: leaves to its upper
// bound) and pivotal row alphaRow (over nonbasic variables).  With
// ahat_j = sign * alphaRow_j a candidate is AtLower/Free with ahat_j > cand
// or AtUpper/Free with ahat_j < -cand.  Ratio r_j = d_j / ahat_j, relaxed
// ratio rr_j = (d_j + sgn_j tolH_j) / ahat_j (sgn = +1 AtLower, -1 AtUpper,
// tolH = 0 for free variables).  Passes: tMax = min rr over the remaining
// candidates Q, group G = {r_j <= tMax}; when the slope |delta| exceeds the
// group capacity sum |ahat_j| range_j by more than a tolerance (see
// Input::primalTol), the whole group is flipped (BFRT) and the slope reduced; otherwise the entering variable is the
// largest |ahat| in G (ties within 10% broken by a seeded hash), step t = max(r_q, 0).  Every flipping pass
// removes its group from Q, so the passes end.  Q exhausted: no candidate (dual unbounded ray).
// A pass reads only a window of Q, the candidates with the smallest ratios,
// grown when it cannot decide the pass and sorted by ratio once it has
// served a few passes; tMax and G are those of a scan of all of Q, and G
// keeps the order of the pivotal row's index.  One run costs
// O(|Q| log |Q|) at worst.
//
// Pivot acceptance: |ahat_q| >= max(1e-7, 1e-9 * max_j |ahat_j|) over the
// initial candidates; failing that the row is rejected (kRejected), or,
// with Input::passSmall, the members of G below that threshold leave Q
// without a flip and the passes go on (passed()): the step then runs past
// their breakpoints, and the caller repairs the wrong signs it leaves on
// them.  A Q emptied that way is still kRejected.
//
// All quantities are in the solver's scaled space; tolH_j is the Harris
// tolerance of variable j (the caller passes the scaled dual tolerances and
// the ramp factor).
#ifndef BEERS_LP_RATIO_TEST_H_
#define BEERS_LP_RATIO_TEST_H_

#include <cstdint>
#include <cstdio>
#include <vector>

#include "beers/lp/IndexedVector.h"

namespace beers { namespace lp {

class RatioTest {
 public:
  enum Result { kEntering = 0, kNoCandidate, kRejected };

  struct Input {
    const IndexedVector* alphaRow = nullptr;  // complete index list
    const uint8_t* status = nullptr;
    const double* d = nullptr;
    const double* lower = nullptr;
    const double* upper = nullptr;
    const double* dualTol = nullptr;  // scaled dual tolerance per variable
    double sign = 1;                  // sign(delta)
    double slope = 0;                 // |delta|
    // A group is flipped only while the slope left after it exceeds
    // primalTol * (1 + sum_j |ahat_j|): a remainder within the (relaxed)
    // primal tolerance is not an infeasibility we could certify, so the
    // entering variable is chosen in that group instead.
    double primalTol = 0;
    double harrisFactor = 0.5;  // tolH_j = harrisFactor * dualTol[j]
    double candidateTol = 1e-9;
    double pivotAbs = 1e-7;
    double pivotRel = 1e-9;
    uint64_t seed = 0;  // tie-break seed
    // When set (the large-LP tie-break mode 2), the seeded tie-break among the
    // members within 10% of the largest |ahat| prefers the fewest entries
    // of the constraint column (colNnz[j]; logicals 1), hash on equal
    // counts.
    const int32_t* colNnz = nullptr;
    // Pass the candidates below the pivot threshold that end the step
    // instead of rejecting the row (see above).
    bool passSmall = false;
  };

  Result run(const Input& in);

  // Output of kEntering.
  int entering() const { return entering_; }
  double step() const { return step_; }    // t >= 0
  double ratio() const { return ratio_; }  // r_q (may be < 0)
  double pivot() const { return pivot_; }  // ahat_q
  // Variables to flip (kEntering and kNoCandidate).
  const std::vector<int32_t>& flips() const { return flips_; }
  // Members of the final group (without the entering variable) whose ratio
  // is below the step (kEntering): exactly the variables whose reduced
  // cost turns (or already is) wrong-signed, within tolH.
  const std::vector<int32_t>& group() const { return group_; }
  // Candidates passed below the pivot threshold (Input::passSmall;
  // kEntering and kNoCandidate): on kEntering their reduced costs may turn
  // wrong-signed by the step.
  const std::vector<int32_t>& passed() const { return passed_; }
  int passes() const { return passes_; }
  int candidates() const { return numCandidates_; }

 private:
  // Window of the passes (see run()): at least kWindowMin candidates, and
  // every remaining one while at most kWindowFactor times the window size
  // remain; sorted after kSortAfter passes.
  static constexpr size_t kWindowMin = 128;
  static constexpr size_t kWindowFactor = 4;
  static constexpr size_t kSortAfter = 8;
  std::vector<int32_t> qIdx_;
  std::vector<double> qAhat_, qRatio_, qRelaxed_;
  std::vector<int32_t> flips_;
  std::vector<int32_t> group_;
  std::vector<int32_t> passed_;
  std::vector<int32_t> win_;     // candidate positions of the window
  std::vector<uint8_t> removed_;  // per candidate: flipped or passed
  std::vector<double> scratch_;   // ratios for the window threshold
  std::vector<double> sufMin_;    // sorted window: suffix minima of the relaxed ratios
  int entering_ = -1;
  double step_ = 0, ratio_ = 0, pivot_ = 0;
  int passes_ = 0;
  int numCandidates_ = 0;
};

}}  // namespace beers::lp

#endif
