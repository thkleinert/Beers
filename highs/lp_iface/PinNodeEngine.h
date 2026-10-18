// Shared adapter boundary for independent warm-node engines. MIT License.
#ifndef LP_IFACE_PIN_NODE_ENGINE_H_
#define LP_IFACE_PIN_NODE_ENGINE_H_

#include <memory>
#include "lp_iface/PinNodeLp.h"
#include "lp_iface/PinNodeRevisedLp.h"

// A checkpoint copies only mutable vectors/update history. The concrete
// engines share their immutable matrix and factor/tableau anchor blocks.
class PinNodeEngine {
 public:
  explicit PinNodeEngine(bool revised=false) {
    if (revised) revised_.reset(new PinNodeRevisedLp);
    else packed_.reset(new PinNodeLp);
  }
  PinNodeEngine(const PinNodeEngine& other) {
    if (other.packed_) packed_.reset(new PinNodeLp(*other.packed_));
    else revised_.reset(new PinNodeRevisedLp(*other.revised_));
  }
  bool isRevised() const { return bool(revised_); }
  bool initialize(const LpModel& model,const LpBasis& basis,const LpIndex* header,
      const std::vector<double>& inverse,const std::vector<double>& col_value,
      const std::vector<double>& row_value,const std::vector<double>& col_dual,
      const std::vector<double>& row_dual,double ptol,double dtol,double seconds,
      const std::atomic<bool>* interrupt) {
    return packed_ ? packed_->initialize(model,basis,header,inverse,col_value,row_value,
        col_dual,row_dual,ptol,dtol,seconds,interrupt) :
        revised_->initialize(model,basis,header,col_value,row_value,col_dual,row_dual,
            ptol,dtol,seconds,interrupt);
  }
  bool repair(const double* cl,const double* cu,const double* rl,const double* ru,
              const LpSolveRequest& request,LpSolveResult& result) {
    return packed_ ? packed_->repair(cl,cu,rl,ru,request,result) :
        revised_->repair(cl,cu,rl,ru,request,result);
  }
  void getBasis(LpBasis& basis) const { if(packed_) packed_->getBasis(basis); else revised_->getBasis(basis); }
  bool sameBasis(const LpBasis& basis) const { return packed_ ? packed_->sameBasis(basis) : revised_->sameBasis(basis); }
  uint64_t basisHash() const {
    if(packed_) return packed_->basisHash();
    uint64_t hash=1469598103934665603ULL;
    for(int j=0;j<numCols();++j) { hash^=static_cast<unsigned>(colStatus(j))+1; hash*=1099511628211ULL; }
    for(int i=0;i<numRows();++i) { hash^=static_cast<unsigned>(rowStatus(i))+1; hash*=1099511628211ULL; }
    return hash;
  }
  LpBasisStatus colStatus(int j) const { return packed_ ? packed_->colStatus(j) : revised_->colStatus(j); }
  LpBasisStatus rowStatus(int i) const { return packed_ ? packed_->rowStatus(i) : revised_->rowStatus(i); }
  const LpIndex* header() const { return packed_ ? packed_->header() : revised_->header(); }
  int numCols() const { return packed_ ? packed_->numCols() : revised_->numCols(); }
  int numRows() const { return packed_ ? packed_->numRows() : revised_->numRows(); }
  bool factorsUsable() const { return packed_ ? packed_->factorsUsable() : revised_->factorsUsable(); }
  bool inverseRow(int i,double* out) const { return packed_ ? packed_->inverseRow(i,out) : revised_->inverseRow(i,out); }
  bool tableauRow(int i,double* out,const double* inverse=nullptr) const { return packed_ ? packed_->tableauRow(i,out,inverse) : revised_->tableauRow(i,out,inverse); }
  bool tableauColumn(int j,double* out) const { return packed_ ? packed_->tableauColumn(j,out) : revised_->tableauColumn(j,out); }
  const std::vector<double>& colValues() const { return packed_ ? packed_->colValues() : revised_->colValues(); }
  const std::vector<double>& rowValues() const { return packed_ ? packed_->rowValues() : revised_->rowValues(); }
  const std::vector<double>& colDuals() const { return packed_ ? packed_->colDuals() : revised_->colDuals(); }
  const std::vector<double>& rowDuals() const { return packed_ ? packed_->rowDuals() : revised_->rowDuals(); }
  std::vector<double>& mutableColValues() { return packed_ ? packed_->mutableColValues() : revised_->mutableColValues(); }
  std::vector<double>& mutableColDuals() { return packed_ ? packed_->mutableColDuals() : revised_->mutableColDuals(); }
  const std::vector<double>& edgeWeights() const { return packed_ ? packed_->edgeWeights() : revised_->edgeWeights(); }
  double objective() const { return packed_ ? packed_->objective() : revised_->objective(); }
  double density() const { return packed_ ? packed_->density() : revised_->density(); }
  size_t bytes() const { return packed_ ? packed_->bytes() : revised_->bytes(); }
  double operations() const { return packed_ ? packed_->operations() : revised_->operations(); }
  double verificationSeconds() const { return packed_ ? packed_->verificationSeconds() : revised_->verificationSeconds(); }
  LpCount pivots() const { return packed_ ? packed_->pivots() : revised_->pivots(); }
  LpCount certificateReuses() const { return packed_ ? packed_->certificateReuses() : revised_->certificateReuses(); }
  LpCount fullVerifications() const { return packed_ ? packed_->fullVerifications() : revised_->fullVerifications(); }
  PinNodeLp::Decline lastDecline() const { return packed_ ? packed_->lastDecline() : PinNodeLp::kVerification; }
  size_t tableauCopyBytes() const { return packed_ ? packed_->tableauCopyBytes() : 0; }
  double tableauCopySeconds() const { return packed_ ? packed_->tableauCopySeconds() : 0; }
  LpCount factorizations() const { return revised_ ? revised_->factorizations() : 0; }
  LpCount devexResets() const { return revised_ ? revised_->devexResets() : 0; }
  LpCount pricedRowNonzeros() const { return revised_ ? revised_->pricedRowNonzeros() : 0; }
  LpCount pricedRowPositions() const { return revised_ ? revised_->pricedRowPositions() : 0; }
  LpCount pricedTileEntries() const { return revised_ ? revised_->pricedTileEntries() : 0; }
  LpCount pricedCsrEntries() const { return revised_ ? revised_->pricedCsrEntries() : 0; }
  LpCount pricedDenseEntries() const { return revised_ ? revised_->pricedDenseEntries() : 0; }
  LpCount pricedCandidateCsrEntries() const { return revised_ ? revised_->pricedCandidateCsrEntries() : 0; }
  LpCount csrPricingCalls() const { return revised_ ? revised_->csrPricingCalls() : 0; }
  LpCount densePricingCalls() const { return revised_ ? revised_->densePricingCalls() : 0; }
  LpCount pricedFullEntries() const { return revised_ ? revised_->pricedFullEntries() : 0; }
  LpCount anchorProductInputNonzeros(bool transpose) const { return revised_ ? revised_->anchorProductInputNonzeros(transpose) : 0; }
  LpCount anchorProductInputPositions(bool transpose) const { return revised_ ? revised_->anchorProductInputPositions(transpose) : 0; }
  LpCount anchorProductCandidateEntries(bool transpose) const { return revised_ ? revised_->anchorProductCandidateEntries(transpose) : 0; }
  LpCount anchorProductEntries(bool transpose) const { return revised_ ? revised_->anchorProductEntries(transpose) : 0; }
  LpCount anchorProductFullEntries(bool transpose) const { return revised_ ? revised_->anchorProductFullEntries(transpose) : 0; }
  LpCount anchorProductSparseCalls(bool transpose) const { return revised_ ? revised_->anchorProductSparseCalls(transpose) : 0; }
  LpCount anchorProductDenseCalls(bool transpose) const { return revised_ ? revised_->anchorProductDenseCalls(transpose) : 0; }
  LpCount factorLowerNonzeros() const { return revised_ ? revised_->factorLowerNonzeros() : 0; }
  LpCount factorUpperNonzeros() const { return revised_ ? revised_->factorUpperNonzeros() : 0; }
  LpCount factorLowerPositions() const { return revised_ ? revised_->factorLowerPositions() : 0; }
  LpCount factorUpperPositions() const { return revised_ ? revised_->factorUpperPositions() : 0; }
  int anchorRank() const { return revised_ ? revised_->anchorRank() : 0; }
 private:
  std::unique_ptr<PinNodeLp> packed_;
  std::unique_ptr<PinNodeRevisedLp> revised_;
};
#endif
