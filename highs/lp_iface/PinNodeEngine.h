// Adapter boundary of the independent warm-node engine (pinlp::PinEngine,
// the `sparse` engine of milestone M3; the packed and revised prototype
// engines were removed in R96). MIT License.
#ifndef LP_IFACE_PIN_NODE_ENGINE_H_
#define LP_IFACE_PIN_NODE_ENGINE_H_

#include <memory>
#include "lp_iface/LpSolverTypes.h"
#include "lp_iface/pin/PinEngine.h"

// The backend drives the engine through sparse() (solve, derive, tags);
// the generic accessors below forward to it.  Its status mapping matches
// the native one (a fixed nonbasic reports kLower/kUpper by the sign of its
// dual exactly as HEkk does, rows with the flipped row-dual sign), so bases
// from either side hash alike.  Basis-matrix exports use the native logical
// column +e_i: rows and entries of logical positions are negated relative
// to pinlp's -e_i.
class PinNodeEngine {
 public:
  explicit PinNodeEngine(std::unique_ptr<pinlp::PinEngine> sparse) : sparse_(std::move(sparse)) {}
  PinNodeEngine(const PinNodeEngine& other)
      : sparse_(new pinlp::PinEngine(other.sparse_->workspace(),*other.sparse_)) {}
  pinlp::PinEngine* sparse() const { return sparse_.get(); }
  void getBasis(LpBasis& basis) const { sparseBasis(basis); }
  bool sameBasis(const LpBasis& basis) const {
    if (!basis.valid || basis.col_status.size()!=size_t(numCols()) ||
        basis.row_status.size()!=size_t(numRows())) return false;
    for (int j=0;j<numCols();++j) if (basis.col_status[j]!=colStatus(j)) return false;
    for (int i=0;i<numRows();++i) if (basis.row_status[i]!=rowStatus(i)) return false;
    return true;
  }
  uint64_t basisHash() const {
    if (sparse_->hashKnown) return sparse_->hash;
    uint64_t hash=1469598103934665603ULL;
    for(int j=0;j<numCols();++j) { hash^=static_cast<unsigned>(colStatus(j))+1; hash*=1099511628211ULL; }
    for(int i=0;i<numRows();++i) { hash^=static_cast<unsigned>(rowStatus(i))+1; hash*=1099511628211ULL; }
    if (sparse_->kind()!=pinlp::PinEngine::kPending) { sparse_->hash=hash; sparse_->hashKnown=true; }
    return hash;
  }
  LpBasisStatus colStatus(int j) const { return sparseStatus(j); }
  LpBasisStatus rowStatus(int i) const { return sparseStatus(numCols()+i); }
  const LpIndex* header() const {
    const pinlp::DualState* s=sparse_->state(); return s ? reinterpret_cast<const LpIndex*>(s->head.data()) : nullptr;
  }
  int numCols() const { return sparse_->numCol(); }
  int numRows() const { return sparse_->numRow(); }
  bool factorsUsable() const { return sparse_->hasState(); }
  bool inverseRow(int i,double* out) const { return sparseQuery(0,i,out); }
  bool tableauRow(int i,double* out,const double* /*inverse*/=nullptr) const { return sparseQuery(1,i,out); }
  bool tableauColumn(int j,double* out) const { return sparseQuery(2,j,out); }
  const std::vector<double>& colValues() const { return sparse_->colValues(); }
  const std::vector<double>& rowValues() const { return sparse_->rowValues(); }
  const std::vector<double>& colDuals() const { return sparse_->colDuals(); }
  const std::vector<double>& rowDuals() const { return sparse_->rowDuals(); }
  std::vector<double>& mutableColValues() { return sparse_->mutableColValues(); }
  std::vector<double>& mutableColDuals() { return sparse_->mutableColDuals(); }
  double objective() const { return sparse_->objective(); }
  size_t bytes() const { return sparse_->bytes(); }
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
  std::unique_ptr<pinlp::PinEngine> sparse_;
};
#endif
