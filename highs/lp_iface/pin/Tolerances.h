// Tolerances and kernel parameters of the pinlp sparse dual simplex.
// Available under the MIT License; see LICENSE.
//
// Values follow the design spec (reports/N-sparse-nla-design.md, sections
// 3, 4.2, 5.4 and 6.4).  All tolerances are absolute and in original
// (unscaled) units.  Parameters marked [CENSUS] are to be re-tuned from the
// workload census; they are plain members so an experiment can override them
// on one solver instance without recompiling.
#ifndef LP_IFACE_PIN_TOLERANCES_H_
#define LP_IFACE_PIN_TOLERANCES_H_

#include <cstdint>

namespace pinlp {

// "Touched, value cancelled" marker stored in an IndexedVector slot whose
// value became exactly zero while its index stays listed (section 4.1).
constexpr double kCancelled = 1e-300;

struct Tolerances {
  // Simplex (section 6.4; used from M2 on).
  double primal = 1e-7;
  double dual = 1e-7;
  double candidate = 1e-9;
  double alphaConsistency = 1e-7;
  double weightMin = 1e-12;

  // Sparse numerical linear algebra.
  double drop = 1e-14;            // entries below are dropped (LU, etas, pack)
  double updatePivot = 1e-9;      // |eta_p| below refuses an update
  double pivotThreshold = 0.1;    // Markowitz threshold u
  double pivotThresholdRaised = 0.5;  // u after an accuracy failure
  double absPivotRelative = 1e-11;    // absPivotTol = this * max(1, max|A11|)
  int searchLimit = 4;            // Markowitz candidates examined
  double denseSwitch = 0.35;      // dense tail when nnzA > this * rA * cA [CENSUS]
  int denseMinSize = 8;           // ... and the active block has >= 8 columns

  // Solve path choice (section 4.2) [CENSUS].
  double hyperRhsDensity = 0.05;  // hyper-sparse only for rhs density below
  double hyperEnter = 0.10;       // enter hyper-sparse when predicted < this
  double hyperLeave = 0.15;       // leave hyper-sparse when predicted > this
  double predictorAlpha = 0.2;    // weight of the newest result density
  double dfsAbortFraction = 0.1;  // DFS aborts after this * nnz(view) edges

  // Indexed vectors switch to dense mode above this fill (section 4.1).
  double indexedFill = 0.3;

  // Eta file and refactor triggers (sections 5.3, 5.4) [CENSUS].
  int maxUpdates = 64;
  double workTrigger = 2.0;       // E > workTrigger * (F + nnz(A[:,S]))
  double rowIndexPoolTrigger = 4.0;  // row-index pool > this * (F + m)
  double rowIndexEtaFactor = 4.0;    // sparse eta BTRAN when E > this * m ...
  int rowIndexMinUpdates = 16;       // ... or t > this
  double rowIndexRhsDensity = 0.05;  // ... and the rhs density is below
};

}  // namespace pinlp

#endif
