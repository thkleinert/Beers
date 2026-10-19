// Available under the MIT License; see LICENSE.
#include "lp_iface/pin/PinEngine.h"

#include <algorithm>
#include <chrono>

namespace pinlp {

namespace {
double since(std::chrono::steady_clock::time_point t0) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
}
}  // namespace

void PinEditHistory::reset(uint64_t epoch) {
  for (uint64_t e = first_; e < next_; ++e) {
    Epoch& x = ring_[size_t(e % kMaxEpochs)];
    x.cols.clear();
    x.rows.clear();
  }
  first_ = next_ = epoch;
  entries_ = 0;
}

void PinEditHistory::push(uint64_t epoch, const std::vector<LpIndex>& cols,
                          const std::vector<LpIndex>& rows, bool overflow, size_t cap) {
  if (overflow || epoch != next_) {
    reset(epoch + 1);
    return;
  }
  if (ring_.size() != kMaxEpochs) ring_.resize(kMaxEpochs);
  if (next_ - first_ == kMaxEpochs) {
    Epoch& old = ring_[size_t(first_ % kMaxEpochs)];
    entries_ -= old.cols.size() + old.rows.size();
    old.cols.clear();
    old.rows.clear();
    ++first_;
  }
  Epoch& x = ring_[size_t(epoch % kMaxEpochs)];
  x.epoch = epoch;
  x.cols.assign(cols.begin(), cols.end());
  x.rows.assign(rows.begin(), rows.end());
  entries_ += cols.size() + rows.size();
  next_ = epoch + 1;
  while (entries_ > cap && first_ < next_) {
    Epoch& old = ring_[size_t(first_ % kMaxEpochs)];
    entries_ -= old.cols.size() + old.rows.size();
    old.cols.clear();
    old.rows.clear();
    ++first_;
  }
}

bool PinEditHistory::collect(uint64_t since, uint64_t current,
                             const std::vector<LpIndex>& curCols,
                             const std::vector<LpIndex>& curRows, int numCol, int numRow,
                             size_t cap, std::vector<LpIndex>& cols,
                             std::vector<LpIndex>& rows) {
  cols.clear();
  rows.clear();
  // Covered: every epoch in [since, current) is recorded.
  if (current != next_ || since < first_ || since > current) {
    ++declines;
    return false;
  }
  if (markCol_.size() != size_t(numCol)) markCol_.assign(size_t(numCol), 0);
  if (markRow_.size() != size_t(numRow)) markRow_.assign(size_t(numRow), 0);
  bool ok = true;
  auto add = [&](const std::vector<LpIndex>& c, const std::vector<LpIndex>& r) {
    for (LpIndex j : c)
      if (unsigned(j) < unsigned(numCol) && !markCol_[size_t(j)]) {
        markCol_[size_t(j)] = 1;
        cols.push_back(j);
      }
    for (LpIndex i : r)
      if (unsigned(i) < unsigned(numRow) && !markRow_[size_t(i)]) {
        markRow_[size_t(i)] = 1;
        rows.push_back(i);
      }
    if (cols.size() + rows.size() > cap) ok = false;
  };
  for (uint64_t e = since; ok && e < current; ++e) {
    const Epoch& x = ring_[size_t(e % kMaxEpochs)];
    add(x.cols, x.rows);
  }
  if (ok) add(curCols, curRows);
  for (LpIndex j : cols) markCol_[size_t(j)] = 0;
  for (LpIndex i : rows) markRow_[size_t(i)] = 0;
  if (!ok) {
    cols.clear();
    rows.clear();
    ++declines;
    return false;
  }
  std::sort(cols.begin(), cols.end());
  std::sort(rows.begin(), rows.end());
  ++replays;
  return true;
}

PinEngine::PinEngine(std::shared_ptr<PinWorkspace> ws, const LpBasis& basis)
    : ws_(std::move(ws)), kind_(kPending), pending_(basis) {
  serial_ = ++ws_->nextSerial;
}

PinEngine::PinEngine(std::shared_ptr<PinWorkspace> ws, PinEngine& source)
    : ws_(std::move(ws)) {
  serial_ = source.serial_;
  logEpoch = source.logEpoch;
  anchor = source.anchor;
  lastStatus_ = source.lastStatus_;
  objective_ = source.objective_;
  objectiveIsBound_ = source.objectiveIsBound_;
  primalInf_ = source.primalInf_;
  dualInf_ = source.dualInf_;
  if (source.kind_ == kPending) {
    kind_ = kPending;
    pending_ = source.pending_;
    return;
  }
  if (ws_->owner == &source) {
    if (source.kind_ == kLive) {
      // The workspace state stays as it is: this engine's state is the
      // source's, whose base (if any) carries over.
      base_ = source.base_;
      baseExact_ = source.baseExact_;
      source.detach();
      if (!base_) {
        // source copied itself: its checkpoint is this state exactly.
        base_ = source.cp_;
        baseExact_ = true;
      }
    } else {
      // A snapshot that owns the workspace (activated earlier, unsolved
      // since): the workspace holds its checkpoint exactly.
      base_ = source.cp_;
      baseExact_ = true;
    }
  } else if (!source.claim()) {
    // The checkpoint no longer installs: fall back to a cold start from
    // its statuses.
    kind_ = kPending;
    pending_.clear();
    const DualState& s = source.cp_->state;
    pending_.valid = true;
    pending_.exact = true;
    pending_.col_status.resize(size_t(s.n));
    pending_.row_status.resize(size_t(s.m));
    for (int v = 0; v < s.n + s.m; ++v) {
      const uint8_t st = s.status[size_t(v)];
      const LpBasisStatus bs = st == kVarBasic   ? LpBasisStatus::kBasic
                               : st == kVarUpper ? LpBasisStatus::kUpper
                               : st == kVarFree  ? LpBasisStatus::kZero
                                                 : LpBasisStatus::kLower;
      if (v < s.n) pending_.col_status[size_t(v)] = bs;
      else pending_.row_status[size_t(v - s.n)] = bs;
    }
    logEpoch = 0;
    return;
  } else {
    // Activated from source's checkpoint: exactly its state.
    base_ = source.cp_;
    baseExact_ = true;
  }
  // The workspace holds source's state now; take it over.
  kind_ = kLive;
  ws_->owner = this;
  hasRay_ = source.hasRay_;
  rayIndex_ = source.rayIndex_;
  rayValue_ = source.rayValue_;
}

PinEngine::~PinEngine() {
  if (ws_ && ws_->owner == this) ws_->owner = nullptr;
  base_.reset();
  if (ws_ && cp_ && cp_.use_count() == 1 && ws_->pool.size() < 8)
    ws_->pool.push_back(std::move(*cp_));
}

const DualState* PinEngine::state() const {
  switch (kind_) {
    case kLive: return &ws_->ds.state();
    case kSnapshot: return &cp_->state;
    default: return nullptr;
  }
}

const DualState* PinEngine::fullState() const {
  if (kind_ != kSnapshot || !cp_->lean) return state();
  if (ws_->exportStamp != cp_->stamp) {
    ws_->ds.expandCheckpoint(*cp_, ws_->exportState);
    ws_->exportStamp = cp_->stamp;
  }
  return &ws_->exportState;
}

bool PinEngine::copyFullState(DualState& out) const {
  if (kind_ == kLive) {
    out = ws_->ds.state();
    return true;
  }
  if (kind_ != kSnapshot) return false;
  ws_->ds.expandCheckpoint(*cp_, out);
  return true;
}

std::shared_ptr<Checkpoint> PinEngine::newCheckpoint() {
  if (ws_->pool.empty()) return std::make_shared<Checkpoint>();
  std::shared_ptr<Checkpoint> cp = std::make_shared<Checkpoint>(std::move(ws_->pool.back()));
  ws_->pool.pop_back();
  return cp;
}

void PinEngine::detach() {
  if (kind_ != kLive) return;
  if (base_ && base_->generation == ws_->ds.generation() && (baseExact_ || ws_->shareInexact)) {
    // Share the base instead of copying (see "Shared checkpoints").
    cp_ = std::move(base_);
    kind_ = kSnapshot;
    inexact_ = !baseExact_;
    if (inexact_) ++ws_->sharedInexact;
    if (!baseExact_) logEpoch = 0;
    baseExact_ = false;
    ++ws_->sharedSnapshots;
    ws_->sharedBytes += cp_->bytes();
    return;
  }
  base_.reset();
  const auto t0 = std::chrono::steady_clock::now();
  cp_ = newCheckpoint();
  ws_->ds.checkpoint(*cp_);
  kind_ = kSnapshot;
  inexact_ = false;
  ++ws_->snapshots;
  ws_->snapshotBytes += cp_->bytes();
  ws_->snapshotSeconds += since(t0);
}

void PinEngine::evictOwner() {
  PinEngine* owner = ws_->owner;
  if (owner && owner != this && owner->kind_ == kLive) owner->detach();
  ws_->owner = nullptr;
}

bool PinEngine::claim() {
  if (ws_->owner == this) return true;
  if (kind_ == kPending) {
    evictOwner();
    ws_->owner = this;
    return true;
  }
  if (kind_ != kSnapshot) return false;
  evictOwner();
  const auto t0 = std::chrono::steady_clock::now();
  const bool ok = ws_->ds.activate(*cp_);
  ws_->activationSeconds += since(t0);
  ++ws_->activations;
  if (!ok) {
    ++ws_->activationFailures;
    return false;
  }
  ws_->owner = this;
  return true;
}

PinResult PinEngine::solve(const PinEdits& edits, const PinRequest& request) {
  PinResult res;
  lastCold_ = false;
  hasRay_ = false;
  if (kind_ == kSnapshot) {
    // Callers derive a live engine first; serve it anyway.
    if (!claim()) {
      res.status = PinStatus::kUnreliable;
      res.reason = PinDecline::kNoFactor;
      return res;
    }
    kind_ = kLive;
    base_ = std::move(cp_);
    baseExact_ = true;
  }
  if (kind_ == kPending) {
    claim();
    PinEdits full;
    full.full = true;
    full.colLower = edits.colLower;
    full.colUpper = edits.colUpper;
    full.rowLower = edits.rowLower;
    full.rowUpper = edits.rowUpper;
    full.costs = edits.costs;      // M6a: costs ride along (set raw)
    full.colCost = edits.colCost;
    res = ws_->ds.solveFromBasis(pending_, request, WeightMode::kExactIfSmall, &full);
    lastCold_ = true;
    kind_ = kLive;
    pending_.clear();
    base_.reset();
  } else {
    if (ws_->owner != this) claim();
    res = ws_->ds.solve(edits, request);
    // Only a zero-pivot Optimal keeps the state equal to the base up to
    // bounds (no pivot, refactor, shift or flip) -- and only without cost
    // edits: a checkpoint carries its costs (M6a), which the full bound
    // diff of a shared base would not re-apply.
    if (res.zeroPivot && res.status == PinStatus::kOptimal && !edits.hasCostEdits()) baseExact_ = false;
    else base_.reset();
  }
  serial_ = ++ws_->nextSerial;
  hashKnown = false;
  invalidateExports();
  lastStatus_ = res.status;
  objective_ = res.objective;
  objectiveIsBound_ = res.objectiveIsBound;
  if (ws_->ds.boundDualsExported()) {
    // Cutoff / limits: the duals of the verified bound L(y) (original
    // costs), not the basis duals of the shifted problem.
    ws_->ds.getColDuals(colDual_);
    ws_->ds.getRowDuals(rowDual_);
    dualFresh_ = true;
  }
  if (res.status == PinStatus::kInfeasible && res.hasRay) {
    LpSparseVector ray;
    if (ws_->ds.farkasRay(ray)) {
      rayIndex_.assign(ray.index.begin(), ray.index.begin() + ray.count);
      rayValue_.resize(size_t(ray.count));
      for (int a = 0; a < ray.count; ++a) rayValue_[size_t(a)] = ray.array[size_t(ray.index[size_t(a)])];
      hasRay_ = true;
    }
  }
  if (res.status == PinStatus::kOptimal)
    ws_->ds.infeasibilities(ws_->ds.state(), primalInf_, dualInf_);
  else
    primalInf_ = dualInf_ = kLpInf;
  return res;
}

const std::vector<double>& PinEngine::colValues() const {
  if (!primalFresh_) {
    const DualState* s = state();
    if (s) {
      ws_->ds.exportColValues(*s, colValue_);
      ws_->ds.exportRowValues(*s, rowValue_);
    } else {
      colValue_.assign(size_t(numCol()), 0.0);
      rowValue_.assign(size_t(numRow()), 0.0);
    }
    primalFresh_ = true;
  }
  return colValue_;
}

const std::vector<double>& PinEngine::rowValues() const {
  colValues();
  return rowValue_;
}

const std::vector<double>& PinEngine::colDuals() const {
  if (!dualFresh_) {
    const DualState* s = fullState();
    if (s) {
      ws_->ds.exportColDuals(*s, colDual_);
      ws_->ds.exportRowDuals(*s, rowDual_);
    } else {
      colDual_.assign(size_t(numCol()), 0.0);
      rowDual_.assign(size_t(numRow()), 0.0);
    }
    dualFresh_ = true;
  }
  return colDual_;
}

const std::vector<double>& PinEngine::rowDuals() const {
  colDuals();
  return rowDual_;
}

std::vector<double>& PinEngine::mutableColValues() {
  colValues();
  return colValue_;
}

std::vector<double>& PinEngine::mutableColDuals() {
  colDuals();
  return colDual_;
}

double PinEngine::colDual(int j) const {
  const DualState* s = fullState();
  return s ? ws_->ds.exportColDual(*s, j) : 0.0;
}

double PinEngine::rowDual(int i) const {
  const DualState* s = fullState();
  return s ? ws_->ds.exportRowDual(*s, i) : 0.0;
}

bool PinEngine::farkasRay(LpSparseVector& ray) const {
  if (!hasRay_) return false;
  for (size_t a = 0; a < rayIndex_.size(); ++a) {
    const int32_t i = rayIndex_[a];
    if (i < 0 || i >= ray.dim) continue;
    ray.array[size_t(i)] = rayValue_[a];
    ray.index[size_t(ray.count++)] = i;
  }
  return true;
}

size_t PinEngine::bytes() const {
  size_t b = sizeof(*this) + 8 * (colValue_.capacity() + rowValue_.capacity() +
                                  colDual_.capacity() + rowDual_.capacity());
  // A shared checkpoint is charged to its holders in equal parts.
  if (kind_ == kSnapshot && cp_) b += cp_->bytes() / size_t(cp_.use_count());
  if (kind_ == kPending) b += pending_.col_status.size() + pending_.row_status.size();
  return b;
}

}  // namespace pinlp
