// Shared adapter boundary for independent warm-node engines. MIT License.
#ifndef LP_IFACE_PIN_NODE_ENGINE_H_
#define LP_IFACE_PIN_NODE_ENGINE_H_

#include <memory>
#include "lp_iface/PinNodeLp.h"
#include "lp_iface/PinNodeRevisedLp.h"
#include "lp_iface/pin/PinEngine.h"

// A checkpoint copies only mutable vectors/update history. The concrete
// engines share their immutable matrix and factor/tableau anchor blocks.
//
// Third variant `sparse` (pinlp::PinEngine, milestone M3): the backend
// drives it through sparse() (solve, derive, tags); the generic accessors
// below forward to it.  Its status mapping matches the native one (a fixed
// nonbasic reports kLower/kUpper by the sign of its dual exactly as HEkk
// does, rows with the flipped row-dual sign), so bases from either side hash
// alike.  Basis-matrix exports use the native logical column +e_i: rows and
// entries of logical positions are negated relative to pinlp's -e_i.
class PinNodeEngine {
 public:
  explicit PinNodeEngine(bool revised=false) {
    if (revised) revised_.reset(new PinNodeRevisedLp);
    else packed_.reset(new PinNodeLp);
  }
  explicit PinNodeEngine(std::unique_ptr<pinlp::PinEngine> sparse) : sparse_(std::move(sparse)) {}
  PinNodeEngine(const PinNodeEngine& other) {
    if (other.packed_) packed_.reset(new PinNodeLp(*other.packed_));
    else if (other.revised_) revised_.reset(new PinNodeRevisedLp(*other.revised_));
    else sparse_.reset(new pinlp::PinEngine(other.sparse_->workspace(),*other.sparse_));
  }
  bool isRevised() const { return bool(revised_); }
  bool isSparse() const { return bool(sparse_); }
  pinlp::PinEngine* sparse() const { return sparse_.get(); }
  bool initialize(const LpModel& model,const LpBasis& basis,const LpIndex* header,
      const std::vector<double>& inverse,const std::vector<double>& col_value,
      const std::vector<double>& row_value,const std::vector<double>& col_dual,
      const std::vector<double>& row_dual,double ptol,double dtol,double seconds,
      const std::atomic<bool>* interrupt) {
    if (sparse_) return false;
    return packed_ ? packed_->initialize(model,basis,header,inverse,col_value,row_value,
        col_dual,row_dual,ptol,dtol,seconds,interrupt) :
        revised_->initialize(model,basis,header,col_value,row_value,col_dual,row_dual,
            ptol,dtol,seconds,interrupt);
  }
  bool repair(const double* cl,const double* cu,const double* rl,const double* ru,
              const LpSolveRequest& request,LpSolveResult& result) {
    if (sparse_) return false;
    return packed_ ? packed_->repair(cl,cu,rl,ru,request,result) :
        revised_->repair(cl,cu,rl,ru,request,result);
  }
  void getBasis(LpBasis& basis) const {
    if (sparse_) { sparseBasis(basis); return; }
    if(packed_) packed_->getBasis(basis); else revised_->getBasis(basis);
  }
  bool sameBasis(const LpBasis& basis) const {
    if (sparse_) {
      if (!basis.valid || basis.col_status.size()!=size_t(numCols()) ||
          basis.row_status.size()!=size_t(numRows())) return false;
      for (int j=0;j<numCols();++j) if (basis.col_status[j]!=colStatus(j)) return false;
      for (int i=0;i<numRows();++i) if (basis.row_status[i]!=rowStatus(i)) return false;
      return true;
    }
    return packed_ ? packed_->sameBasis(basis) : revised_->sameBasis(basis);
  }
  uint64_t basisHash() const {
    if(packed_) return packed_->basisHash();
    if (sparse_ && sparse_->hashKnown) return sparse_->hash;
    uint64_t hash=1469598103934665603ULL;
    for(int j=0;j<numCols();++j) { hash^=static_cast<unsigned>(colStatus(j))+1; hash*=1099511628211ULL; }
    for(int i=0;i<numRows();++i) { hash^=static_cast<unsigned>(rowStatus(i))+1; hash*=1099511628211ULL; }
    if (sparse_ && sparse_->kind()!=pinlp::PinEngine::kPending) { sparse_->hash=hash; sparse_->hashKnown=true; }
    return hash;
  }
  LpBasisStatus colStatus(int j) const { return sparse_ ? sparseStatus(j) : packed_ ? packed_->colStatus(j) : revised_->colStatus(j); }
  LpBasisStatus rowStatus(int i) const { return sparse_ ? sparseStatus(numCols()+i) : packed_ ? packed_->rowStatus(i) : revised_->rowStatus(i); }
  const LpIndex* header() const {
    if (sparse_) { const pinlp::DualState* s=sparse_->state(); return s ? reinterpret_cast<const LpIndex*>(s->head.data()) : nullptr; }
    return packed_ ? packed_->header() : revised_->header();
  }
  int numCols() const { return sparse_ ? sparse_->numCol() : packed_ ? packed_->numCols() : revised_->numCols(); }
  int numRows() const { return sparse_ ? sparse_->numRow() : packed_ ? packed_->numRows() : revised_->numRows(); }
  bool factorsUsable() const { return sparse_ ? sparse_->hasState() : packed_ ? packed_->factorsUsable() : revised_->factorsUsable(); }
  bool inverseRow(int i,double* out) const {
    if (sparse_) return sparseQuery(0,i,out);
    return packed_ ? packed_->inverseRow(i,out) : revised_->inverseRow(i,out);
  }
  bool tableauRow(int i,double* out,const double* inverse=nullptr) const {
    if (sparse_) return sparseQuery(1,i,out);
    return packed_ ? packed_->tableauRow(i,out,inverse) : revised_->tableauRow(i,out,inverse);
  }
  bool tableauColumn(int j,double* out) const {
    if (sparse_) return sparseQuery(2,j,out);
    return packed_ ? packed_->tableauColumn(j,out) : revised_->tableauColumn(j,out);
  }
  const std::vector<double>& colValues() const { return sparse_ ? sparse_->colValues() : packed_ ? packed_->colValues() : revised_->colValues(); }
  const std::vector<double>& rowValues() const { return sparse_ ? sparse_->rowValues() : packed_ ? packed_->rowValues() : revised_->rowValues(); }
  const std::vector<double>& colDuals() const { return sparse_ ? sparse_->colDuals() : packed_ ? packed_->colDuals() : revised_->colDuals(); }
  const std::vector<double>& rowDuals() const { return sparse_ ? sparse_->rowDuals() : packed_ ? packed_->rowDuals() : revised_->rowDuals(); }
  std::vector<double>& mutableColValues() { return sparse_ ? sparse_->mutableColValues() : packed_ ? packed_->mutableColValues() : revised_->mutableColValues(); }
  std::vector<double>& mutableColDuals() { return sparse_ ? sparse_->mutableColDuals() : packed_ ? packed_->mutableColDuals() : revised_->mutableColDuals(); }
  const std::vector<double>& edgeWeights() const {
    static const std::vector<double> none;
    if (sparse_) return none;
    return packed_ ? packed_->edgeWeights() : revised_->edgeWeights();
  }
  double objective() const { return sparse_ ? sparse_->objective() : packed_ ? packed_->objective() : revised_->objective(); }
  double density() const { return sparse_ ? 0.0 : packed_ ? packed_->density() : revised_->density(); }
  size_t bytes() const { return sparse_ ? sparse_->bytes() : packed_ ? packed_->bytes() : revised_->bytes(); }
  double operations() const { return sparse_ ? 0.0 : packed_ ? packed_->operations() : revised_->operations(); }
  double verificationSeconds() const { return sparse_ ? 0.0 : packed_ ? packed_->verificationSeconds() : revised_->verificationSeconds(); }
  LpCount pivots() const { return sparse_ ? 0 : packed_ ? packed_->pivots() : revised_->pivots(); }
  LpCount certificateReuses() const { return sparse_ ? 0 : packed_ ? packed_->certificateReuses() : revised_->certificateReuses(); }
  LpCount fullVerifications() const { return sparse_ ? 0 : packed_ ? packed_->fullVerifications() : revised_->fullVerifications(); }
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
  // Native status of variable v (v >= numCols(): row v - numCols()).
  LpBasisStatus sparseStatus(int v) const {
    const int n=numCols();
    if (sparse_->kind()==pinlp::PinEngine::kPending) {
      const LpBasis& b=sparse_->pendingBasis();
      if (v<n) return size_t(v)<b.col_status.size() ? b.col_status[v] : LpBasisStatus::kLower;
      return size_t(v-n)<b.row_status.size() ? b.row_status[v-n] : LpBasisStatus::kBasic;
    }
    const pinlp::DualState& s=*sparse_->state();
    switch (s.status[size_t(v)]) {
      case pinlp::kVarBasic: return LpBasisStatus::kBasic;
      case pinlp::kVarUpper: return LpBasisStatus::kUpper;
      case pinlp::kVarFree: return LpBasisStatus::kZero;
      case pinlp::kVarFixed:
        // HEkk::getHighsBasis: dual >= 0 -> kLower, with the row dual
        // reported negated for rows.
        if (v<n) return sparse_->colDual(v)>=0 ? LpBasisStatus::kLower : LpBasisStatus::kUpper;
        return sparse_->rowDual(v-n)<=0 ? LpBasisStatus::kLower : LpBasisStatus::kUpper;
      default: return LpBasisStatus::kLower;
    }
  }
  void sparseBasis(LpBasis& basis) const {
    basis.clear();
    const int n=numCols(), m=numRows();
    basis.col_status.resize(size_t(n)); basis.row_status.resize(size_t(m));
    if (sparse_->kind()==pinlp::PinEngine::kPending) {
      for (int j=0;j<n;++j) basis.col_status[j]=sparseStatus(j);
      for (int i=0;i<m;++i) basis.row_status[i]=sparseStatus(n+i);
    } else {
      // sparseStatus with the state and dimensions read once (R40: the
      // per-index form was ~4 ns per variable on 3400-variable LPs).
      // A table for the non-fixed statuses (the switch's branches
      // mispredicted on mixed statuses), the dual sign for fixed ones.
      static const struct StatusTable {
        LpBasisStatus t[256];
        StatusTable() {
          for (int k=0;k<256;++k) t[k]=LpBasisStatus::kLower;
          t[pinlp::kVarBasic]=LpBasisStatus::kBasic;
          t[pinlp::kVarUpper]=LpBasisStatus::kUpper;
          t[pinlp::kVarFree]=LpBasisStatus::kZero;
        }
      } table;
      // R49: an owed dual export (PinEngine::deferDualExport) is filled
      // here: a recorded state is detached later, which would fill it
      // anyway, and the fixed signs below then come from it.
      if (sparse_->dualExportOwed()) sparse_->colDuals();
      const uint8_t* const st=sparse_->state()->status.data();
      // R47: a fixed variable's sign from the fresh plain dual export
      // when there is one (bitwise the value colDual / rowDual recompute;
      // the column's is an O(column) reduced cost per fixed column).
      const double* const cd=sparse_->plainColDuals();
      const double* const rd=sparse_->plainRowDuals();
      auto map=[&](int v) -> LpBasisStatus {
        const uint8_t k=st[size_t(v)];
        if (k!=pinlp::kVarFixed) return table.t[k];
        if (v<n) return (cd ? cd[v] : sparse_->colDual(v))>=0 ? LpBasisStatus::kLower : LpBasisStatus::kUpper;
        return (rd ? rd[v-n] : sparse_->rowDual(v-n))<=0 ? LpBasisStatus::kLower : LpBasisStatus::kUpper;
      };
      LpBasisStatus* const cs=basis.col_status.data();
      LpBasisStatus* const rs=basis.row_status.data();
      for (int j=0;j<n;++j) cs[j]=map(j);
      for (int i=0;i<m;++i) rs[i]=map(n+i);
    }
    basis.valid=true;
    basis.exact=sparse_->kind()==pinlp::PinEngine::kPending ? sparse_->pendingBasis().exact : sparse_->hasState();
    // Checkpoint tag (spec C1): {serial, generation}.  The tag rides in the
    // HiGHS payload slot (HighsBasis dse_generation / dse_num_col survive
    // the tree's HighsBasis round trip); a negative dse_generation never
    // matches a native matrix generation, so native ignores it.
    basis.payload_backend=LpBackendKind::kHiGHS;
    basis.payload_tags[0]=-2-static_cast<int64_t>(sparse_->serial());
    basis.payload_tags[1]=static_cast<int64_t>(sparse_->generation());
  }
  // kind 0 inverse row, 1 tableau row, 2 tableau column.
  bool sparseQuery(int kind,int index,double* out) const {
    if (!sparse_->hasState() || !sparse_->claim()) return false;
    pinlp::DualSimplex& ds=sparse_->workspace()->ds;
    const int n=numCols(), m=numRows();
    bool ok=kind==0 ? ds.basisInverseRow(index,out) : kind==1 ? ds.basisTableauRow(index,out) :
        ds.basisTableauColumn(index,out);
    if (!ok) return false;
    const std::vector<int32_t>& head=ds.basicHeader();
    if (kind<2) {
      if (head[size_t(index)]>=n) { const int len=kind==0 ? m : n; for (int k=0;k<len;++k) out[k]=-out[k]; }
    } else {
      for (int r=0;r<m;++r) if (head[size_t(r)]>=n) out[r]=-out[r];
    }
    return true;
  }
  std::unique_ptr<PinNodeLp> packed_;
  std::unique_ptr<PinNodeRevisedLp> revised_;
  std::unique_ptr<pinlp::PinEngine> sparse_;
};
#endif
