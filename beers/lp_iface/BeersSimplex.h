// The Beers LP engine as the simplex solver of a Highs object
// Available under the MIT License; see LICENSE.
//
// BeersSimplex implements BeersSimplexSolver and its retained-state
// interface BeersSimplexRetainedState (beers/forked/lp_data/
// BeersSimplexSolver.h) over the engine (beers/lp): a Highs object whose
// bilevel_simplex_solver is beers-lp builds one (Highs::selectSimplexSolver,
// through the factory BeersObjectLp.cpp registers), and every simplex
// solve of the object then goes to the engine. It is the translating
// adapter between the object's types (HighsLp, HighsBasis, HighsSolution,
// HighsInfo, HighsOptions) and the engine's neutral ones; the engine and
// the neutral lp_iface units name none of them.
//
// What it answers (beers/docs/simplex_interface.md, "The engine
// implementation"):
//  - solve(kind) for every kind of the object's skeleton: the incumbent
//    LP (warm from its own state after bound and cost edits, or from the
//    object's basis, or from the slack basis), the presolved LP, the
//    clean-up after postsolve and after an interior point solve (primal
//    phase 2 from a primal feasible start, else the dual path) and the
//    primal settle of presolve's unbounded-or-infeasible verdict (primal
//    phase 1 and 2). A dual path that gives up is tried once more by the
//    primal simplex; what is still not answered comes back unanswered
//    (model status kUnknown), never from another solver.
//  - resolve: a hinted request of an LP object whose class takes it goes
//    to the engine's routes (BeersLpRoutes: the node route with its kept
//    states, start store and edit log, the cleanup lane, the cold route
//    behind the LP presolve), which answer it from their retained states
//    or leave it unanswered; any other request takes the direct path when
//    the object admits it (a lean wrapper that holds every part of the
//    answer back, exported on demand), else the object's skeleton.
//  - basis install and repair (an alien or inexact basis is repaired by
//    the engine's factor), basis solves, rows of B^-1, the basis
//    condition, Farkas and primal rays, the saved iterate, work clocks
//    (BeersSimplexServices.cpp).
//  - the statistics record of the last solve (its iterations, factor
//    builds, last fill and basis matrix entries; densities are not
//    measured).
//  - the dual steepest-edge weights of the live factor.
// Unavailable (answered as such, see the doc): primal phase 1 duals, the
// hot start record.
//
// Two parts answer, and BeersSimplex delegates each service to one of
// them: the own-engine part (BeersSimplexOwnEngine.h: the engine's solves
// of the object's LP, the direct path, basis installs and the services of
// its own factor) and the routes-host part (BeersSimplexRoutesHost.h: the
// routes over the object, the services of their live state, the retained
// states). The conventions both serve are in LpEngineConventions.h and,
// where they name the object's types, BeersHighsConversions.h.
#ifndef LP_IFACE_BEERS_SIMPLEX_H_
#define LP_IFACE_BEERS_SIMPLEX_H_

#include <cstdint>
#include <memory>
#include <vector>

#include "beers/lp_iface/BeersLpRoutes.h"
#include "beers/lp_iface/BeersSimplexOwnEngine.h"
#include "beers/lp_iface/BeersSimplexRoutesHost.h"
#include "beers/lp_iface/LpSolverTypes.h"
#include "lp_data/BeersSimplexSolver.h"
#include "lp_data/HStruct.h"
#include "simplex/SimplexStruct.h"

class BeersSimplex : public BeersSimplexSolver,
                     public BeersSimplexRetainedState {
 public:
  BeersSimplex();
  ~BeersSimplex() override;

  BeersSimplexRetainedState* retained() override { return this; }

  HighsStatus solve(HighsLpSolverObject& solver_object,
                    BeersSimplexSolveKind kind) override;
  bool mayAnswerDirectly() const override { return true; }
  HighsStatus resolve(BeersSimplexResolveState& state,
                      const BeersSimplexRequest& request) override;
  void exportParts(uint8_t parts, HighsSolution& solution,
                   HighsBasis& basis) override;

  void clear() override;
  void invalidate() override;
  void setLpName(const std::string& name) override;
  bool pivotThresholdAfterSolve(double& threshold) const override;

  void onAddCols(const HighsLp& lp, const HighsBasis& basis,
                 const HighsSparseMatrix& new_cols) override;
  void onAddRows(const HighsLp& lp, const HighsBasis& basis,
                 const HighsSparseMatrix& new_rows) override;
  void onDeleteCols(const HighsLp& lp,
                    const HighsIndexCollection& deleted) override;
  void onDeleteRows(const HighsLp& lp,
                    const HighsIndexCollection& deleted) override;
  void onChangeCosts(const HighsLp& lp, const HighsIndexCollection& changed,
                     const HighsInt* order) override;
  void onChangeColBounds(const HighsLp& lp, const HighsBasis& basis,
                         const HighsIndexCollection& changed,
                         const HighsInt* order) override;
  void onChangeRowBounds(const HighsLp& lp, const HighsBasis& basis,
                         const HighsIndexCollection& changed,
                         const HighsInt* order) override;
  void onChangeCoefficient(const HighsLp& lp, HighsInt row, HighsInt col,
                           double value) override;
  void onScaleCol(const HighsLp& lp, HighsInt col,
                  double scale_value) override;
  void onScaleRow(const HighsLp& lp, HighsInt row,
                  double scale_value) override;
  void onNewBasis() override;
  void onLpRewritten() override;

  HighsStatus formBasisAndFactor(HighsLpSolverObject& solver_object,
                                 bool only_from_known_basis) override;
  bool hasInvert() const override;
  const HighsInt* basicIndex() const override;
  bool isNonbasic(HighsInt var) const override;
  void basisSolve(const HighsLp& lp, HVector& vector, bool transpose) override;
  void basisInverseRow(const HighsLp& lp, HighsInt row, double value,
                       HVector& row_ep) override;
  void dualRaySparse(const HighsLp& lp, HVector& row_ep) override;
  double basisCondition(const HighsLp& lp, bool exact,
                        bool report) const override;

  HighsRayRecord& dualRayRecord() override;
  HighsRayRecord& primalRayRecord() override { return primal_ray_; }
  void clearRayRecords() override;

  bool hasIterateToGet() const override;
  void putIterate() override;
  HighsStatus getIterate(HighsLp& lp, HighsBasis& basis) override;
  // The dual steepest-edge weights of the live factor (the routes', else
  // the engine's own), by basis position, in the engine's scaled units
  // (BeersSimplexServices.cpp)
  const double* dualEdgeWeights() const override;

  double cumulativeSyntheticTick() const override {
    return engine_.ticks() + routes_host_.ticks();
  }
  double cumulativeBuildSyntheticTick() const override {
    return engine_.buildTicks();
  }
  double cumulativeScanWork() const override { return 0; }
  const HighsSimplexStats& stats() const override { return engine_.stats(); }
  void reportStats(FILE* file) const override;

  bool retainedDataOk(const HighsLp& lp) const override;
  bool factorRowCompatible(HighsInt num_row) const override;

  void bind(const BeersSimplexObject& object) override;
  void setClass(const BeersSimplexClass& cls) override;
  bool takesHints(uint32_t hints) const override;
  const BeersSimplexAnswerNote& answerNote() const override { return note_; }
  const std::vector<double>* answerVector(int which) const override;
  bool answerObjective(double& value) const override;
  std::vector<double>* mutableAnswerVector(int which) override;
  bool basisTag(BeersSimplexStartTag& tag, bool& held) override;
  void beginBasisOffer(const BeersSimplexStartTag& tag,
                       const HighsBasis& basis) override;
  void endBasisOffer() override;
  // The own basis form is the neutral LpBasis, which the routes keep their
  // states in.
  bool readOwnBasis(LpBasis& basis, bool handed_out) override;
  bool ownBasisStatus(HighsInt var, HighsBasisStatus& status) const override;
  bool ownBasisBasic(HighsInt var, bool& basic) const override;
  bool beginOwnBasisOffer(const LpBasis& basis, HighsBasis& converted,
                          bool& consistent) override;
  void keepStart(BeersSimplexStartTag& tag) override;
  void releaseStart(const BeersSimplexStartTag& tag) override;
  void preferStart(const BeersSimplexStartTag& tag) override;
  size_t retainedBytes() const override;
  HighsStatus putRetainedIterate(uint32_t hints) override;
  bool retainedIterateSaved() const override;
  void deferDualExport() override;
  void shareFrom(BeersSimplexRetainedState& source) override;
  void dropRetainedStates() override;
  bool hasIterateToPut() const override;
  uint8_t partsKeptAcrossEdits() const override {
    return routes_host_.pending();
  }
  bool basisInverseRowDense(const HighsLp& lp, HighsInt row,
                            double* row_vector, HighsStatus& status) override;
  bool reducedRow(const HighsLp& lp, HighsInt row,
                  const double* basis_inverse_row, double* row_vector,
                  HighsInt* num_nz, HighsInt* indices,
                  HighsStatus& status) override;
  bool reducedColumn(const HighsLp& lp, HighsInt col, double* col_vector,
                     HighsInt* num_nz, HighsInt* indices,
                     HighsStatus& status) override;

  // The engine's routes of this LP object (null while its class takes no
  // hinted request); for the adapter's reports, the request dump and
  // tests.
  BeersLpRoutes* routes() { return routes_host_.routes(); }
  const BeersLpRoutes* routes() const { return routes_host_.routes(); }

  // For inspection (tests and the route tally): what this implementation
  // did so far.
  using Counts = BeersSimplexCounts;
  const Counts& counts() const { return counts_; }

  void onBoundsRepaired(const HighsLp& lp, const HighsBasis& basis,
                        const std::vector<HighsInt>& cols,
                        const std::vector<HighsInt>& rows) override;

 private:
  friend class BeersSimplexRoutesHost;
  // A basis the direct path holds back takes the object's rule for the
  // new bounds, as the object's own basis would (it leaves a pending basis
  // to this implementation)
  void heldBoundEdit(const HighsIndexCollection& changed, bool cols);
  // The object's members (bind).
  Highs* highs_ = nullptr;
  const HighsLp* lp_ = nullptr;
  const HighsOptions* options_ = nullptr;
  HighsModelStatus* model_status_ = nullptr;
  HighsSolution* solution_ = nullptr;
  HighsBasis* basis_ = nullptr;
  uint8_t* pending_ = nullptr;
  double* presolve_work_ = nullptr;
  BeersSimplexClass class_;
  BeersSimplexAnswerNote note_;
  Counts counts_;
  HighsRayRecord dual_ray_, primal_ray_;
  // The two parts (the routes' destroyed after the own engine's).
  BeersSimplexRoutesHost routes_host_;
  BeersSimplexOwnEngine engine_;
};

// A new BeersSimplex: the factory the object builds its simplex solver
// with under bilevel_simplex_solver = beers-lp (registered with the object
// by BeersObjectLp.cpp, see setBeersSimplexFactory).
BeersSimplexSolver* createBeersSimplex();

#endif  // LP_IFACE_BEERS_SIMPLEX_H_
