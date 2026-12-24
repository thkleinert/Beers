// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// The routes-host part of the engine implementation of the simplex solver
// (BeersSimplex.h)
//
// The engine's routes (BeersLpRoutes) over the solver object: their host
// (the object's incumbent LP as views, its options, the basis store, the
// LP presolve as a service, the caller's work clock), the hinted requests
// they answer or leave to the object's own solve, the object's edits as
// they follow them, the basis store and offers, the routes' answer as the
// object's parts (pending until exported), and the services the routes
// serve from their live state (basic variables, rows of B^-1 and of the
// tableau, the Farkas ray, the basis condition, the dual steepest-edge
// weights, the saved iterate, kept starts). The own-engine part
// (BeersSimplexOwnEngine.h) answers the rest; BeersSimplex delegates each
// service to one of the two. A request the routes leave goes to the
// own-engine part's direct path or to the object's skeleton.
#ifndef LP_IFACE_BEERS_SIMPLEX_ROUTES_HOST_H_
#define LP_IFACE_BEERS_SIMPLEX_ROUTES_HOST_H_

#include <cstdint>
#include <memory>
#include <vector>

#include "beers/lp_iface/BeersLpRoutes.h"
#include "beers/lp_iface/LpSolverTypes.h"
#include "beers/lp_data/BeersSimplexSolver.h"
#include "lp_data/HStruct.h"

class BeersSimplex;

namespace beers_simplex_detail {
// The object's rule for the nonbasic statuses of entries whose bounds
// changed, applied to a basis the object does not hold itself.
void nonbasicStatusRule(const HighsLp& lp,
                        const HighsIndexCollection& changed, bool cols,
                        HighsBasis& basis);
}  // namespace beers_simplex_detail

class BeersSimplexRoutesHost {
 public:
  explicit BeersSimplexRoutesHost(BeersSimplex& simplex);
  ~BeersSimplexRoutesHost();
  BeersSimplexRoutesHost(const BeersSimplexRoutesHost&) = delete;
  BeersSimplexRoutesHost& operator=(const BeersSimplexRoutesHost&) = delete;

  // The engine's routes of this LP object (null while its class takes no
  // hinted request).
  BeersLpRoutes* routes() { return routes_.get(); }
  const BeersLpRoutes* routes() const { return routes_.get(); }
  // The routes hold a live state.
  bool hasLive() const { return routes_ && routes_->hasLive(); }
  // Parts pending because the routes answer them.
  uint8_t pending() const { return routes_pending_; }
  // The engine's charge for the routes' work (part of the tick clock).
  double ticks() const { return route_ticks_; }

  // ---- Solves ----
  // A skeleton solve outside resolve on an LP whose routes hold a state:
  // they hand it over first (as for any request they do not take).
  void handOverLive();
  // resolve of an LP object with routes: they see every request first.
  HighsStatus resolve(BeersSimplexResolveState& state,
                      const BeersSimplexRequest& request);
  // The parts of exportParts the routes answer, exported; the parts left
  // for the own-engine part's held answer are returned.
  uint8_t exportRouted(uint8_t parts, HighsSolution& solution,
                       HighsBasis& basis);

  // ---- The object's edits, after the own-engine part followed them ----
  void afterAddCols(const HighsLp& lp, const HighsSparseMatrix& new_cols);
  void afterAddRows(const HighsLp& lp, const HighsSparseMatrix& new_rows);
  void afterDeleteCols(const HighsLp& lp, const HighsIndexCollection& deleted);
  void afterDeleteRows(const HighsLp& lp, const HighsIndexCollection& deleted);
  void afterChangeCoefficient(const HighsLp& lp, HighsInt row, HighsInt col);
  void afterScale();
  void afterChangeCosts(const HighsLp& lp, const HighsIndexCollection& changed,
                        const HighsInt* order);
  void afterChangeBounds(const HighsLp& lp, const HighsIndexCollection& changed,
                         const HighsInt* order, bool cols);
  void afterLpRewritten();
  void afterNewBasis();
  // formBasisAndFactor: an alien basis set from outside offered to the
  // routes first; true when they took it.
  bool offerForFactor(const HighsBasis& basis, bool only_from_known_basis);

  // ---- Services of the routes' live state ----
  // hasInvert: true when the routes answer the question (has: their
  // answer).
  bool hasFactorization(bool& has) const {
    return routes_ && routes_->hasFactorization(has);
  }
  // While hasLive():
  const HighsInt* basicIndex() const;
  bool isNonbasic(HighsInt var) const;
  void basisInverseRow(HighsInt row, double value, HVector& row_ep);
  // The routes' Farkas multipliers read into the dual ray record (true
  // when the routes answer the query).
  bool readRouteRay(HighsRayRecord& dual_ray);
  bool routeRayHeld() const { return route_ray_held_; }
  void dualRaySparse(HVector& row_ep) const;
  // basisCondition of the routes' live factor: ||B^-1||_1 exactly, from
  // every row of B^-1 (the routes serve rows, not solves with B), times
  // ||B||_1 (LpEngineConventions.h)
  double basisCondition(const HighsLp& lp) const;
  bool dualEdgeWeights(const double*& weights) const {
    return routes_ && routes_->dualEdgeWeights(weights);
  }
  // putIterate / getIterate: true when the routes saved or restored it.
  bool saveIterate();
  bool restoreIterate();
  bool hintedIterateSaved() const {
    return routes_ && routes_->hintedIterateSaved();
  }

  // ---- The retained-state services (BeersSimplexRetainedState) ----
  void setClass(const BeersSimplexClass& cls);
  bool takesHints(uint32_t hints) const;
  std::vector<double>* mutableAnswerVector(int which);
  bool answerObjective(double& value) const;
  bool basisTag(BeersSimplexStartTag& tag, bool& held);
  void beginBasisOffer(const BeersSimplexStartTag& tag,
                       const HighsBasis& basis);
  void endBasisOffer();
  bool readOwnBasis(LpBasis& basis, bool handed_out);
  bool ownBasisStatus(HighsInt var, HighsBasisStatus& status) const;
  bool ownBasisBasic(HighsInt var, bool& basic) const;
  bool beginOwnBasisOffer(const LpBasis& basis, HighsBasis& converted,
                          bool& consistent);
  void keepStart(BeersSimplexStartTag& tag);
  void releaseStart(const BeersSimplexStartTag& tag);
  void preferStart(const BeersSimplexStartTag& tag);
  size_t retainedBytes() const;
  HighsStatus putRetainedIterate(uint32_t hints);
  void deferDualExport();
  void dropRetainedStates();
  bool basisInverseRowDense(const HighsLp& lp, HighsInt row,
                            double* row_vector, HighsStatus& status);
  bool reducedRow(const HighsLp& lp, HighsInt row,
                  const double* basis_inverse_row, double* row_vector,
                  HighsInt* num_nz, HighsInt* indices, HighsStatus& status);
  bool reducedColumn(const HighsLp& lp, HighsInt col, double* col_vector,
                     HighsInt* num_nz, HighsInt* indices,
                     HighsStatus& status);

 private:
  // The routes' host over the object (BeersLpRouteHost).
  class Host;
  friend class Host;
  // The routes' tolerance bookkeeping: a change of the object's
  // feasibility tolerances since the last call is a settings change
  // (BeersLpRoutes::noteTolerances), applied before the next routed work.
  void syncTolerances();
  // The object's parts follow the routes' state: the basis the routes
  // hold is pending (the host's store kept apart, store_), the vectors and
  // validity flags they answer are pending; what they let go of is the
  // object's own again (the store written back into the basis).
  void syncObject();
  // The routes answered or declined: the object's model status, info and
  // flags from their result.
  void writeRouteAnswer(BeersLpRoutes::Outcome outcome,
                        const LpSolveResult& result,
                        BeersSimplexResolveState& state);
  // The host's basis store: the object's basis, or store_ while the routes
  // hold the object's basis.
  const HighsBasis& storeBasis() const;
  LpReturn setStoreBasis(const LpBasis& basis);
  // The rules by which the solver object's edits change a basis, applied
  // to store_ while it is kept apart (the object applies them to its own
  // basis).
  void storeBoundEdit(const HighsIndexCollection& changed, bool cols);
  // The object's skeleton or direct path for a request the routes did not
  // take (the host's own solve), with its tallies.
  HighsStatus hostSolve(BeersSimplexResolveState& state,
                        const BeersSimplexRequest& request,
                        const BeersLpRoutes::HostSolve& host_solve);
  // A basis set from outside offered to the routes (the object installs
  // it when they do not take it).
  bool offerBasisToRoutes(const HighsBasis& basis);
  // The offer itself, of a neutral basis that carries its tag.
  bool offerToRoutes(const LpBasis& offered);
  // Export the routes' vectors of the last answer into the object before
  // a drop of their states the object announces.
  void keepRoutedAnswer();
  // A structural edit hook in progress: the dimensions before the edit
  // (-1: none) and a basis the routes handed over meanwhile, which waits
  // for the edit's basis rule (beginEdit / endEdit)
  void beginEdit(HighsInt rows, HighsInt cols);
  template <class Rule>
  void endEdit(Rule rule);

  BeersSimplex& s_;
  std::unique_ptr<Host> host_;
  std::unique_ptr<BeersLpRoutes> routes_;
  // The completed request of the resolve in progress (its work clock),
  // and whether the last request's caller needs its callback to see every
  // iteration.
  const BeersSimplexRequest* request_ = nullptr;
  bool callback_required_ = false;
  HighsInt edit_rows_ = -1, edit_cols_ = -1;
  bool handed_in_edit_ = false;
  LpBasis handed_;
  // The engine's charge for the routes' work (part of the tick clock).
  double route_ticks_ = 0;
  double seen_primal_tolerance_ = -1, seen_dual_tolerance_ = -1;
  // The routes hold the object's basis (it is pending); the host's store
  // is store_ then.
  bool routes_hold_basis_ = false;
  HighsBasis store_;
  // The neutral form of a basis offered to the routes (capacity kept
  // between offers)
  LpBasis offered_;
  // basisInverseRow's row of the live state.
  LpSparseVector inverse_row_scratch_;
  // The routes' basis on its way to the object's (exportParts; capacity
  // kept between exports)
  LpBasis exported_;
  // Parts pending because the routes answer them (the others pending are
  // the direct path's held parts).
  uint8_t routes_pending_ = 0;
  // A setBasis in progress: the tag that came with it, whether the routes
  // were offered the basis already (an alien basis's install), and the
  // store as it was before the object replaced its basis.
  BeersSimplexStartTag offered_tag_;
  bool basis_offered_ = false;
  bool basis_taken_ = false;
  // Basis writes into the host's store are void (they are superseded by
  // the object's own: a basis set from outside, a cleared solver).
  bool store_writes_void_ = false;
  // Retained states are kept through a clear this implementation makes
  // itself (a cold start of the host's own solve).
  bool keep_retained_ = false;
  // The cold route's LP presolve (BeersLpRouteHost::reduceModel).
  struct Reduction;
  std::unique_ptr<Reduction> reduction_;
  // The Farkas multipliers of the routes' answer, read once per ray
  // query (dualRayRecord / dualRaySparse).
  LpSparseVector route_ray_;
  bool route_ray_held_ = false;
};

#endif  // LP_IFACE_BEERS_SIMPLEX_ROUTES_HOST_H_
