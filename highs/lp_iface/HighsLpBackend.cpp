/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/*                                                                       */
/*    Solver-neutral LP interface of the bilevel solver                  */
/*                                                                       */
/*    Available as open-source under the MIT License                     */
/*                                                                       */
/* * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * */
/**@file lp_iface/HighsLpBackend.cpp
 * @brief HiGHS adapter: every neutral call forwards to the Highs method the
 * call sites use today (forwarding table: lp_solver_interface.md), plus the
 * neutral <-> HiGHS conversions and the status mapping.
 */
#include "lp_iface/HighsLpBackend.h"

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <deque>
#include <execinfo.h>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <type_traits>
#include <utility>

#include "mip/HighsAuxiliarySolve.h"
#include "simplex/SimplexConst.h"
#include "util/HighsNodeLpTrace.h"

// R3 diagnostic state (HBS_PIN_DERIVE_CHECK); see pinCheckHandout.
static uint64_t pinCheckStatusHash(const LpBasis& basis) {
  uint64_t h = 1469598103934665603ULL;
  for (auto st : basis.col_status) { h ^= static_cast<unsigned>(st) + 1; h *= 1099511628211ULL; }
  for (auto st : basis.row_status) { h ^= static_cast<unsigned>(st) + 1; h *= 1099511628211ULL; }
  return h;
}

struct HighsLpBackend::PinDeriveCheck {
  int level = 1;
  static constexpr size_t kCap = 4096;  // handed-out states kept (FIFO)
  std::unordered_map<uint64_t, pinlp::DualState> handed;
  std::deque<uint64_t> order;
  uint64_t ws = ~uint64_t(0);  // workspace generation the serials belong to
  // Start kinds: 0 continuation (live owner), 1 restore of an exact
  // checkpoint, 2 restore of an inexact (shared-base) checkpoint, 3 cold
  // (pending: native start or cache miss).
  static constexpr int kKinds = 4;
  int64_t solves[kKinds] = {}, iters[kKinds] = {}, zero[kKinds] = {};
  int64_t big[kKinds] = {};  // solves with >= 64 iterations
  // Native lane (engine off): pair-tree solves after a setBasis (restore)
  // and without one (continuation).
  bool native_restore = false;
  int64_t shared_inexact = 0;  // accumulated from finished workspaces
  // Level 5: native shadow solve of every engine solve from the engine's
  // start statuses (same LP, bounds and cutoff), per start kind.
  int64_t shadow_solves[kKinds] = {}, shadow_ours[kKinds] = {}, shadow_native[kKinds] = {};
  LpBasis shadow_start;
  // Level 3: one line per handed-out state and per restore solve.
  uint64_t restore_hash = 0;  // status hash of the last setBasis
  int64_t restore_seq = 0;
  std::unordered_set<uint64_t> native_seen;  // native handouts printed
  void sync(uint64_t generation) {  // serials are per workspace generation
    if (ws == generation) return;
    handed.clear(); order.clear(); ws = generation;
  }
  int64_t nsolves[2] = {}, niters[2] = {}, nbig[2] = {};
  int64_t ncut[2] = {}, ncutiters[2] = {};  // R7: ... of them objective cutoffs
  // Restore comparisons, per restore kind (1 exact, 2 inexact).
  int64_t checked[3] = {}, missing[3] = {}, clean[3] = {};
  // Mismatch kinds: head/pos, nonbasic status, nonbasic x, basic x, bounds,
  // d, w, cost, shifted, wrongSign, infeasList, objective.
  static constexpr int kItems = 12;
  int64_t mism[3][kItems] = {};   // restores with >= 1 mismatch of the item
  int64_t count[3][kItems] = {};  // mismatching entries
};

// ---- Layout compatibility of the neutral types ------------------------------
static_assert(sizeof(LpBasisStatus) == sizeof(HighsBasisStatus),
              "LpBasisStatus must have HighsBasisStatus's size");
static_assert(static_cast<int>(LpBasisStatus::kLower) ==
                      static_cast<int>(HighsBasisStatus::kLower) &&
                  static_cast<int>(LpBasisStatus::kBasic) ==
                      static_cast<int>(HighsBasisStatus::kBasic) &&
                  static_cast<int>(LpBasisStatus::kUpper) ==
                      static_cast<int>(HighsBasisStatus::kUpper) &&
                  static_cast<int>(LpBasisStatus::kZero) ==
                      static_cast<int>(HighsBasisStatus::kZero) &&
                  static_cast<int>(LpBasisStatus::kNonbasic) ==
                      static_cast<int>(HighsBasisStatus::kNonbasic),
              "LpBasisStatus must mirror HighsBasisStatus");
// LpIndex is never wider than HighsInt: LpIndex -> HighsInt is exact, and
// HighsInt -> LpIndex is exact for every value a model of LpIndex size has.
static_assert(sizeof(LpIndex) <= sizeof(HighsInt),
              "LpIndex must not be wider than HighsInt");

// Named, not anonymous: the library is built as a unity build, where an
// anonymous namespace is shared with neighbouring files.
namespace lp_iface_highs {

const bool kSameIndex = std::is_same<LpIndex, HighsInt>::value;

const std::string& toggleString(LpToggle toggle) {
  return toggle == LpToggle::kOn ? kHighsOnString : kHighsOffString;
}

LpSolutionStatus solutionStatusFromHighs(HighsInt status) {
  if (status == kSolutionStatusFeasible) return LpSolutionStatus::kFeasible;
  if (status == kSolutionStatusInfeasible)
    return LpSolutionStatus::kInfeasible;
  return LpSolutionStatus::kNone;
}

ObjSense senseToHighs(LpSense sense) {
  return sense == LpSense::kMaximize ? ObjSense::kMaximize
                                     : ObjSense::kMinimize;
}

LpSense senseFromHighs(ObjSense sense) {
  return sense == ObjSense::kMaximize ? LpSense::kMaximize
                                      : LpSense::kMinimize;
}

HighsInt countToHighs(LpCount count) {
  return count >= static_cast<LpCount>(kHighsIInf)
             ? kHighsIInf
             : static_cast<HighsInt>(count);
}

// HiGHS's passModel refuses a lower bound of +inf or an upper bound of
// -inf with kError but keeps the model; the backend refuses it first.
bool boundsValid(const HighsLp& lp) {
  const LpIndex n = static_cast<LpIndex>(lp.col_lower_.size());
  const LpIndex m = static_cast<LpIndex>(lp.row_lower_.size());
  return n == static_cast<LpIndex>(lp.col_upper_.size()) &&
         m == static_cast<LpIndex>(lp.row_upper_.size()) &&
         lpBoundsValid(n, lp.col_lower_.data(), lp.col_upper_.data()) &&
         lpBoundsValid(m, lp.row_lower_.data(), lp.row_upper_.data());
}

bool hasNonContinuous(const HighsLp& lp) {
  for (size_t j = 0; j < lp.integrality_.size(); j++)
    if (lp.integrality_[j] != HighsVarType::kContinuous) return true;
  return false;
}

void prepareDense(LpIndex dim, LpSparseVector& v) {
  if (v.dim != dim || static_cast<LpIndex>(v.array.size()) != dim)
    v.setup(dim);
  else
    v.clear();
}

// Copy an HVector's listed nonzeros into `to`, preserving their order.
void copySparse(const HVector& from, LpIndex dim, double sign,
                LpSparseVector& to) {
  prepareDense(dim, to);
  for (HighsInt k = 0; k < from.count; k++) {
    const HighsInt i = from.index[k];
    to.index[k] = static_cast<LpIndex>(i);
    to.array[i] = sign * from.array[i];
  }
  to.count = static_cast<LpIndex>(from.count);
}

template <typename To, typename From>
void convertVector(const std::vector<From>& from, std::vector<To>& to) {
  to.resize(from.size());
  for (size_t k = 0; k < from.size(); k++) to[k] = static_cast<To>(from[k]);
}

// Move when the element types coincide, convert otherwise.
void takeIndices(std::vector<LpIndex>&& from, std::vector<HighsInt>& to,
                 std::true_type) {
  to.swap(reinterpret_cast<std::vector<HighsInt>&>(from));
}
void takeIndices(std::vector<LpIndex>&& from, std::vector<HighsInt>& to,
                 std::false_type) {
  convertVector(from, to);
}

}  // namespace lp_iface_highs

// ---- Mappings -----------------------------------------------------------------

LpStatus HighsLpBackend::statusFromHighs(HighsModelStatus model_status) {
  switch (model_status) {
    case HighsModelStatus::kNotset:
      return LpStatus::kNotSolved;
    case HighsModelStatus::kOptimal:
      return LpStatus::kOptimal;
    // An LP without columns: optimal or infeasible depending on its row
    // bounds, which this mapping does not see (fillResult decides).
    case HighsModelStatus::kModelEmpty:
      return LpStatus::kUnknown;
    case HighsModelStatus::kInfeasible:
      return LpStatus::kInfeasible;
    case HighsModelStatus::kUnbounded:
      return LpStatus::kUnbounded;
    case HighsModelStatus::kUnboundedOrInfeasible:
      return LpStatus::kUnboundedOrInfeasible;
    case HighsModelStatus::kObjectiveBound:
      return LpStatus::kObjectiveCutoff;
    case HighsModelStatus::kIterationLimit:
      return LpStatus::kIterationLimit;
    case HighsModelStatus::kTimeLimit:
      return LpStatus::kTimeLimit;
    // kWorkLimit is told apart by the backend, which knows whether its own
    // work stop fired.
    case HighsModelStatus::kInterrupt:
    case HighsModelStatus::kHighsInterrupt:
      return LpStatus::kInterrupted;
    case HighsModelStatus::kUnknown:
    case HighsModelStatus::kObjectiveTarget:
      return LpStatus::kUnknown;
    case HighsModelStatus::kLoadError:
    case HighsModelStatus::kModelError:
    case HighsModelStatus::kPresolveError:
    case HighsModelStatus::kSolveError:
    case HighsModelStatus::kPostsolveError:
    case HighsModelStatus::kMemoryLimit:
    case HighsModelStatus::kSolutionLimit:
    // A MIP-only stop (the open-node memory check); no LP solve reports it.
    case HighsModelStatus::kMemoryStop:
      return LpStatus::kError;
  }
  return LpStatus::kError;
}

LpReturn HighsLpBackend::returnFromHighs(HighsStatus status) {
  if (status == HighsStatus::kOk) return LpReturn::kOk;
  if (status == HighsStatus::kWarning) return LpReturn::kWarning;
  return LpReturn::kError;
}

const HighsInt* HighsLpBackend::highsIndex(const LpIndex* data, LpIndex num,
                                           std::vector<HighsInt>& buffer) const {
  if (!convert_index_ || data == nullptr)
    return reinterpret_cast<const HighsInt*>(data);
  buffer.resize(num > 0 ? num : 0);
  for (LpIndex k = 0; k < num; k++) buffer[k] = data[k];
  return buffer.data();
}

LpReturn HighsLpBackend::fromHighsLp(const HighsLp& from, LpModel& to) {
  if (lp_iface_highs::hasNonContinuous(from)) return LpReturn::kError;
  const HighsSparseMatrix* matrix = &from.a_matrix_;
  HighsSparseMatrix colwise;
  if (!from.a_matrix_.isColwise()) {
    colwise = from.a_matrix_;
    // The LP's dimensions, as Highs::passModel takes them: a HighsLp built
    // by hand may leave the matrix's own num_col_ / num_row_ unset (the
    // follower recession check's row-wise LP does), and the transpose would
    // then drop every entry.
    colwise.num_col_ = from.num_col_;
    colwise.num_row_ = from.num_row_;
    colwise.ensureColwise();
    matrix = &colwise;
  }
  to.num_col = static_cast<LpIndex>(from.num_col_);
  to.num_row = static_cast<LpIndex>(from.num_row_);
  to.sense = lp_iface_highs::senseFromHighs(from.sense_);
  to.offset = from.offset_;
  to.col_cost = from.col_cost_;
  to.col_lower = from.col_lower_;
  to.col_upper = from.col_upper_;
  to.row_lower = from.row_lower_;
  to.row_upper = from.row_upper_;
  lp_iface_highs::convertVector(matrix->start_, to.a_start);
  if (to.a_start.empty()) to.a_start.assign(1, 0);
  lp_iface_highs::convertVector(matrix->index_, to.a_index);
  to.a_value = matrix->value_;
  return LpReturn::kOk;
}

void HighsLpBackend::toHighsLp(const LpModel& from, HighsLp& to) {
  to.clear();
  to.num_col_ = from.num_col;
  to.num_row_ = from.num_row;
  to.sense_ = lp_iface_highs::senseToHighs(from.sense);
  to.offset_ = from.offset;
  to.col_cost_ = from.col_cost;
  to.col_lower_ = from.col_lower;
  to.col_upper_ = from.col_upper;
  to.row_lower_ = from.row_lower;
  to.row_upper_ = from.row_upper;
  to.a_matrix_.format_ = MatrixFormat::kColwise;
  to.a_matrix_.num_col_ = from.num_col;
  to.a_matrix_.num_row_ = from.num_row;
  lp_iface_highs::convertVector(from.a_start, to.a_matrix_.start_);
  lp_iface_highs::convertVector(from.a_index, to.a_matrix_.index_);
  to.a_matrix_.value_ = from.a_value;
}

void HighsLpBackend::toHighsLp(LpModel&& from, HighsLp& to) {
  to.clear();
  to.num_col_ = from.num_col;
  to.num_row_ = from.num_row;
  to.sense_ = lp_iface_highs::senseToHighs(from.sense);
  to.offset_ = from.offset;
  to.col_cost_.swap(from.col_cost);
  to.col_lower_.swap(from.col_lower);
  to.col_upper_.swap(from.col_upper);
  to.row_lower_.swap(from.row_lower);
  to.row_upper_.swap(from.row_upper);
  to.a_matrix_.format_ = MatrixFormat::kColwise;
  to.a_matrix_.num_col_ = from.num_col;
  to.a_matrix_.num_row_ = from.num_row;
  const std::integral_constant<bool, std::is_same<LpIndex, HighsInt>::value>
      same;
  lp_iface_highs::takeIndices(std::move(from.a_start), to.a_matrix_.start_, same);
  lp_iface_highs::takeIndices(std::move(from.a_index), to.a_matrix_.index_, same);
  to.a_matrix_.value_.swap(from.a_value);
  from.clear();
}

void HighsLpBackend::fromHighsBasis(const HighsBasis& from, LpBasis& to) {
  to.valid = from.valid;
  to.exact = !from.alien;
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); j++)
    to.col_status[j] = static_cast<LpBasisStatus>(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); i++)
    to.row_status[i] = static_cast<LpBasisStatus>(from.row_status[i]);
  // HiGHS payload layout: payload_values = HighsBasis's scattered dual
  // edge weights, payload_tags = {dse_generation, dse_num_col}.
  to.payload_backend = LpBackendKind::kHiGHS;
  to.payload_values = from.scattered_dual_edge_weight;
  to.payload_tags[0] = from.dse_generation;
  to.payload_tags[1] = from.dse_num_col;
}

void HighsLpBackend::toHighsBasis(const LpBasis& from, HighsBasis& to) {
  to.valid = from.valid;
  to.alien = !from.exact;
  // was_alien only feeds a debug assertion in HEkk::setBasis; an exact
  // basis from getBasis() after a solve has was_alien = false.
  to.was_alien = !from.exact;
  to.col_status.resize(from.col_status.size());
  for (size_t j = 0; j < from.col_status.size(); j++)
    to.col_status[j] = static_cast<HighsBasisStatus>(from.col_status[j]);
  to.row_status.resize(from.row_status.size());
  for (size_t i = 0; i < from.row_status.size(); i++)
    to.row_status[i] = static_cast<HighsBasisStatus>(from.row_status[i]);
  if (from.payload_backend == LpBackendKind::kHiGHS) {
    to.scattered_dual_edge_weight = from.payload_values;
    to.dse_generation = static_cast<HighsInt>(from.payload_tags[0]);
    to.dse_num_col = static_cast<HighsInt>(from.payload_tags[1]);
  } else {
    to.scattered_dual_edge_weight.clear();
    to.dse_generation = -1;
    to.dse_num_col = -1;
  }
}

// ---- Lifecycle ------------------------------------------------------------------

HighsLpBackend::HighsLpBackend(const HighsLpBackendConfig& config)
    : config_(config), convert_index_(!lp_iface_highs::kSameIndex) {
  // Both are +infinity (numeric_limits); not a constant expression in C++11.
  assert(kLpInf == kHighsInf);
  assert(kHighsIllegalInfeasibilityMeasure == kLpInf);
  if (config_.silent) highs_.setOptionValue("output_flag", false);
  if (config_.options) highs_.passOptions(*config_.options);
  construction_status_ = enforceInfiniteBound();
  if (config_.profiling) highs_.setProfiling(config_.profiling);
  // Used at construction only; do not keep a pointer the owner may free.
  config_.options = nullptr;
  // HVector's default constructor leaves `size` uninitialised, and the
  // queries below compare it with num_row before calling setup().
  scratch_.setup(0);
  // Both lanes are on by default on this branch (decision campaigns of
  // 2026-10-20: espresso total 0.91x / lungo 0.95x of native, 0 wrong
  // results).  HBS_PIN_NODE_LP=0 restores native node LPs; HBS_PIN_CLEANUP=0
  // keeps the native lambda-cleanup solver.
  const char* pin_env = std::getenv("HBS_PIN_NODE_LP");
  pin_enabled_ = !pin_env || std::string(pin_env) == "1";
  const char* clean_env = std::getenv("HBS_PIN_CLEANUP");
  clean_enabled_ = pin_enabled_ && (!clean_env || std::string(clean_env) == "1");
  if (const char* sec_env = std::getenv("HBS_PIN_CLEANUP_SECONDARY"))
    clean_secondary_ = std::atoi(sec_env);
  if (const char* e = std::getenv("HBS_PIN_CLEANUP_CAP")) clean_cap_mult_ = std::atof(e);
  if (const char* e = std::getenv("HBS_PIN_CLEANUP_CAP_MIN")) clean_cap_min_ = std::atof(e);
  if (const char* e = std::getenv("HBS_PIN_CLEANUP_CLAMP")) clean_clamp_route_ = std::atoi(e);
  if (const char* trace_env = std::getenv("HBS_PIN_CACHE_LOG")) pin_trace_.level = std::atoi(trace_env);
  if (const char* check_env = std::getenv("HBS_PIN_DERIVE_CHECK"))
    if (std::atoi(check_env) > 0) {
      pin_check_ = std::make_shared<PinDeriveCheck>();
      pin_check_->level = std::atoi(check_env);
    }
  if (const char* policy_env = std::getenv("HBS_PIN_CACHE_POLICY"))
    pin_cache_policy_ = std::string(policy_env) == "lru" ? 0 : 1;
  if (const char* path_env = std::getenv("HBS_PIN_CACHE_PATH"))
    pin_cache_path_ = std::string(path_env) == "1";
  if (const char* len_env = std::getenv("HBS_PIN_CACHE_PATH_LEN"))
    pin_cache_path_len_ = std::max<size_t>(1, size_t(std::atoll(len_env)));
  if (const char* entries_env = std::getenv("HBS_PIN_CACHE_ENTRIES"))
    pin_cache_recent_ = std::max<size_t>(1, size_t(std::atoll(entries_env)));
  if (const char* mb_env = std::getenv("HBS_PIN_CACHE_MB"))
    pin_cache_bytes_fixed_ = size_t(std::max(1.0, std::atof(mb_env)) * 1048576.0);
  if (const char* tick_env = std::getenv("HBS_PIN_TICKS"))
    pin_tick_rate_ = std::string(tick_env) == "rate";
  if (const char* cap_env = std::getenv("HBS_PIN_TICKS_CAP"))
    pin_tick_cap_ = std::max(0.0, std::atof(cap_env));
  if (const char* min_env = std::getenv("HBS_PIN_TICKS_CAP_MIN_ITERS"))
    pin_tick_cap_min_iters_ = std::max(0.0, std::atof(min_env));
  if (const char* floor_env = std::getenv("HBS_PIN_TICKS_FLOOR"))
    pin_tick_floor_ = std::max(0.0, std::atof(floor_env));
  if (const char* e = std::getenv("HBS_PIN_WORK_CAP"))
    pin_work_cap_ = std::string(e) == "1";
  if (const char* e = std::getenv("HBS_PIN_TICKS_MODEL"))
    pin_ticks_model_ = std::atoi(e);
  if (const char* e = std::getenv("HBS_PIN_TICKS_SPLIT"))
    pin_ticks_split_ = std::atoi(e) >= 1;  // 2: see the heuristic clock (HighsMipSolverData)
  const char* engine_env = std::getenv("HBS_PIN_NODE_LP_ENGINE");
  if (engine_env) {
    const std::string engine(engine_env);
    if (engine=="packed") pin_engine_=PinEngineChoice::kPacked;
    else if (engine=="revised") pin_engine_=PinEngineChoice::kRevised;
    else if (engine=="sparse") pin_engine_=PinEngineChoice::kSparse;
    else if (engine!="auto") pin_engine_=PinEngineChoice::kInvalid;
  }
}

HighsLpBackend::~HighsLpBackend() {
  if (std::getenv("HBS_PIN_NODE_LP_REPORT") &&
      (pin_stats_.aux_solves[0] > 0 || pin_stats_.aux_solves[1] > 0)) {
    const auto& s = pin_stats_;
    std::fprintf(stderr, "PIN_NODE_AUX level=%d sb_solves=%lld sb_shaped=%lld sb_accepted=%lld sb_declined=%lld sb_iters=%lld sb_s=%.6f sb_engine_s=%.6f dive_solves=%lld dive_shaped=%lld dive_accepted=%lld dive_declined=%lld dive_iters=%lld dive_s=%.6f dive_engine_s=%.6f native_starts=%lld\n",
      pin_report_level_, (long long)s.aux_solves[0], (long long)s.aux_shaped[0],
      (long long)s.aux_accepted[0], (long long)s.aux_declined[0], (long long)s.aux_iterations[0],
      s.aux_seconds[0], s.aux_engine_seconds[0],
      (long long)s.aux_solves[1], (long long)s.aux_shaped[1], (long long)s.aux_accepted[1],
      (long long)s.aux_declined[1], (long long)s.aux_iterations[1], s.aux_seconds[1],
      s.aux_engine_seconds[1], (long long)s.sparse_native_starts);
    if (s.sb_shadow[0] > 0)
      std::fprintf(stderr, "PIN_NODE_SB_SHADOW level=%d compared=%lld same_class=%lld both_optimal=%lld same_objective=%lld same_vertex=%lld native_iters=%lld\n",
        pin_report_level_, (long long)s.sb_shadow[0], (long long)s.sb_shadow[1],
        (long long)s.sb_shadow[2], (long long)s.sb_shadow[3], (long long)s.sb_shadow[4],
        (long long)s.sb_shadow[5]);
  }
  if (!pin_enabled_ && pin_check_ && (pin_check_->nsolves[0] || pin_check_->nsolves[1]))
    reportPinCheck();
  if (clean_stats_.solves > 0 && std::getenv("HBS_PIN_NODE_LP_REPORT")) {
    reportCleanLane();
    reportWorkTally(clean_tally_, "PIN_CLEANUP_WORK");
  }
  if (pin_enabled_ && std::getenv("HBS_PIN_NODE_LP_REPORT") &&
      (pin_stats_.attempts > 0 || pin_stats_.seeds > 0)) {
    std::fprintf(stderr, "PIN_NODE_LP attempts=%lld accepted=%lld declined=%lld seeds=%lld pivots=%lld rows=%d cols=%d density=%.4f prepare=%.6f repair=%.6f verify=%.6f sync=%.6f native=%.6f\n",
      (long long)pin_stats_.attempts, (long long)pin_stats_.accepted,
      (long long)pin_stats_.declined, (long long)pin_stats_.seeds,
      (long long)pin_stats_.pivots, pin_stats_.rows, pin_stats_.cols,
      pin_stats_.density, pin_stats_.prepare_seconds, pin_stats_.repair_seconds,
      pin_stats_.verify_seconds, pin_stats_.synchronize_seconds,pin_stats_.fallback_seconds);
    std::fprintf(stderr,"PIN_NODE_DETAIL reused=%lld verified=%lld cache_hit=%lld cache_miss=%lld state_copies=%lld state_copy_s=%.6f table_copy_s=%.6f table_copy_bytes=%zu size_refused=%lld seed_failed=%lld accepted_pivots=%lld,%lld,%lld,%lld,%lld decline_reason=",
      (long long)pin_stats_.certificate_reuses,(long long)pin_stats_.full_verifications,
      (long long)pin_stats_.cache_hits,(long long)pin_stats_.cache_misses,
      (long long)pin_stats_.state_copies,pin_stats_.state_copy_seconds,
      pin_stats_.tableau_copy_seconds,pin_stats_.tableau_copy_bytes,
      (long long)pin_stats_.seed_size_refusals,(long long)pin_stats_.seed_failures,
      (long long)pin_stats_.accepted_pivots[0],(long long)pin_stats_.accepted_pivots[1],
      (long long)pin_stats_.accepted_pivots[2],(long long)pin_stats_.accepted_pivots[3],
      (long long)pin_stats_.accepted_pivots[4]);
    for (int i=0;i<=PinNodeLp::kNumDeclines;++i)
      std::fprintf(stderr,"%s%lld",i ? "," : "",(long long)pin_stats_.decline_reason[i]);
    const char* engine=pin_engine_==PinEngineChoice::kAuto ? "auto" :
        pin_engine_==PinEngineChoice::kPacked ? "packed" :
        pin_engine_==PinEngineChoice::kRevised ? "revised" :
        pin_engine_==PinEngineChoice::kSparse ? "sparse" : "invalid";
    std::fprintf(stderr," revised_seeds=%lld revised_accept=%lld revised_pivots=%lld revised_refactors=%lld anchor_rank=%d finite_iter=%lld engine=%s devex_resets=%lld price_row_nnz=%lld price_row_positions=%lld price_tile_entries=%lld price_full_entries=%lld price_csr_entries=%lld price_dense_entries=%lld price_candidate_csr_entries=%lld price_csr_calls=%lld price_dense_calls=%lld\n",
      (long long)pin_stats_.revised_seeds,(long long)pin_stats_.revised_accepted,
      (long long)pin_stats_.revised_pivots,(long long)pin_stats_.revised_refactors,
      pin_stats_.anchor_rank,(long long)pin_stats_.finite_iteration_attempts,engine,
      (long long)pin_stats_.revised_devex_resets,
      (long long)pin_stats_.priced_row_nonzeros,(long long)pin_stats_.priced_row_positions,
      (long long)pin_stats_.priced_tile_entries,(long long)pin_stats_.priced_full_entries,
      (long long)pin_stats_.priced_csr_entries,(long long)pin_stats_.priced_dense_entries,
      (long long)pin_stats_.priced_candidate_csr_entries,
      (long long)pin_stats_.csr_pricing_calls,(long long)pin_stats_.dense_pricing_calls);
    for (int d=0;d<2;++d) {
      std::fprintf(stderr,"PIN_NODE_ANCHOR direction=%s input_nonzeros=%lld input_positions=%lld candidate_entries=%lld entries=%lld full_entries=%lld sparse_calls=%lld dense_calls=%lld\n",
        d ? "btran" : "ftran",
        (long long)pin_stats_.anchor_input_nonzeros[d],
        (long long)pin_stats_.anchor_input_positions[d],
        (long long)pin_stats_.anchor_candidate_entries[d],
        (long long)pin_stats_.anchor_entries[d],
        (long long)pin_stats_.anchor_full_entries[d],
        (long long)pin_stats_.anchor_sparse_calls[d],
        (long long)pin_stats_.anchor_dense_calls[d]);
    }
    if (pin_stats_.root_solves > 0)
      std::fprintf(stderr,"PIN_NODE_ROOT level=%d solves=%lld shaped=%lld accepted=%lld declined=%lld iters=%lld native_starts=%lld engine_s=%.6f native_s=%.6f\n",
        pin_report_level_,(long long)pin_stats_.root_solves,(long long)pin_stats_.root_shaped,
        (long long)pin_stats_.root_accepted,(long long)pin_stats_.root_declined,
        (long long)pin_stats_.root_iterations,(long long)pin_stats_.root_native_starts,
        pin_stats_.root_engine_seconds,pin_stats_.root_native_seconds);
    if (pin_stats_.probe_solves > 0 && pin_ws_) {
      // The probe backend's workspace serves only probe solves: its cutoff
      // trigger counters (checks, claims, screens, screens that skipped).
      const auto& c = pin_ws_->ds.counters();
      std::fprintf(stderr,"PIN_NODE_PROBE_CUTOFF level=%d checks=%lld below=%lld noclaim=%lld claims=%lld screens=%lld screen_skips=%lld\n",
        pin_report_level_,(long long)c.cutoffChecks,(long long)c.cutoffBelow,(long long)c.cutoffNoClaim,
        (long long)c.cutoffClaims,(long long)c.cutoffScreens,(long long)c.cutoffScreenSkips);
    }
    if (pin_stats_.probe_solves > 0)
      std::fprintf(stderr,"PIN_NODE_PROBE level=%d solves=%lld shaped=%lld accepted=%lld declined=%lld iters=%lld native_starts=%lld engine_s=%.6f native_s=%.6f optimal=%lld cutoff=%lld infeasible=%lld limit=%lld other=%lld\n",
        pin_report_level_,(long long)pin_stats_.probe_solves,(long long)pin_stats_.probe_shaped,
        (long long)pin_stats_.probe_accepted,(long long)pin_stats_.probe_declined,
        (long long)pin_stats_.probe_iterations,(long long)pin_stats_.probe_native_starts,
        pin_stats_.probe_engine_seconds,pin_stats_.probe_native_seconds,
        (long long)pin_stats_.probe_status[0],(long long)pin_stats_.probe_status[1],
        (long long)pin_stats_.probe_status[2],(long long)pin_stats_.probe_status[3],
        (long long)pin_stats_.probe_status[4]);
    std::fprintf(stderr,"PIN_NODE_EXPORTS level=%d engine_calls=%lld engine_s=%.6f native_calls=%lld native_s=%.6f\n",
      pin_report_level_,(long long)pin_stats_.export_calls[0],pin_stats_.export_seconds[0],
      (long long)pin_stats_.export_calls[1],pin_stats_.export_seconds[1]);
    if (pin_stats_.work_capped > 0)
      std::fprintf(stderr,"PIN_NODE_WORKCAP level=%d capped=%lld cap_declines=%lld native=%lld ticks_per_iter=%.1f\n",
        pin_report_level_,(long long)pin_stats_.work_capped,(long long)pin_stats_.work_cap_declines,
        (long long)pin_stats_.work_cap_native,
        pin_work_cap_iters_ > 0 ? pin_work_cap_ticks_ / pin_work_cap_iters_ : 0.0);
    std::fprintf(stderr,"PIN_NODE_MIP level=%d mip_attempts=%lld mip_accepted=%lld engine_s=%.6f native_s=%.6f drops=%lld row_add=%lld row_delete=%lld loads=%lld seeds=%lld native_starts=%lld\n",
      pin_report_level_,(long long)pin_stats_.mip_attempts,(long long)pin_stats_.mip_accepted,
      pin_stats_.mip_engine_seconds,pin_stats_.mip_native_seconds,
      (long long)pin_stats_.drops_all,(long long)pin_stats_.drops_row_add,
      (long long)pin_stats_.drops_row_delete,(long long)pin_stats_.sparse_loads,
      (long long)pin_stats_.sparse_seeds,(long long)pin_stats_.sparse_native_starts);

    if (pinSparse()) {
      const_cast<HighsLpBackend*>(this)->accumulatePinWorkspace();
      const auto& s=pin_stats_;
      std::fprintf(stderr,"PIN_NODE_ROWS append_batches=%lld rows_appended=%lld delete_batches=%lld rows_deleted=%lld event_drops=%lld active_deletes=%lld block_refactors=%lld reconciles=%lld reconcile_appends=%lld reconcile_drops=%lld reconcile_active=%lld\n",
        (long long)s.row_append_batches,(long long)s.rows_appended,
        (long long)s.row_delete_batches,(long long)s.rows_deleted,
        (long long)s.row_event_drops,(long long)s.row_active_deletes,
        (long long)s.row_block_refactors,(long long)s.row_reconciles,
        (long long)s.row_reconcile_appends,(long long)s.row_reconcile_drops,
        (long long)s.row_reconcile_active);
      std::fprintf(stderr,"PIN_NODE_ROWS_LAYOUT builds=%lld ftran=%lld btran=%lld block_entries=%lld compaction_refactors=%lld\n",
        (long long)s.row_layout_builds,(long long)s.row_layout_columns,(long long)s.row_layout_rows,
        (long long)s.row_layout_block_entries,(long long)s.row_compaction_refactors);
      std::fprintf(stderr,"PIN_NODE_SPARSE loads=%lld seeds=%lld seed_failed=%lld native_starts=%lld cold=%lld warm=%lld full_diffs=%lld zero_pivot=%lld edits=%lld status=opt:%lld,cutoff:%lld,infeas:%lld,iterlim:%lld,timelim:%lld,unreliable:%lld iters=%lld declined_iters=%lld log_replays=%lld\n",
        (long long)s.sparse_loads,(long long)s.sparse_seeds,(long long)s.sparse_seed_failures,
        (long long)s.sparse_native_starts,(long long)s.sparse_cold,(long long)s.sparse_warm,
        (long long)s.sparse_full_diffs,(long long)s.sparse_zero_pivot,(long long)s.sparse_edits,
        (long long)s.sparse_status[1],(long long)s.sparse_status[2],(long long)s.sparse_status[3],
        (long long)s.sparse_status[4],(long long)s.sparse_status[5],(long long)s.sparse_status[6],
        (long long)s.sparse_iterations,(long long)s.sparse_declined_iterations,
        (long long)s.sparse_log_replays);
      std::fprintf(stderr,"PIN_NODE_SPARSE_CACHE hit_self=%lld hit_tag=%lld hit_same=%lld hit_hash=%lld cold_restore=%lld derives=%lld snapshots=%lld snapshot_mb=%.1f shared_snapshots=%lld shared_mb=%.1f activations=%lld activation_failed=%lld\n",
        (long long)s.sparse_hit_self,(long long)s.sparse_hit_tag,(long long)s.sparse_hit_same,
        (long long)s.sparse_hit_hash,(long long)s.sparse_cold_restores,(long long)s.sparse_derives,
        (long long)s.sparse_snapshots,s.sparse_snapshot_mb,
        (long long)s.sparse_shared_snapshots,s.sparse_shared_mb,
        (long long)s.sparse_activations,(long long)s.sparse_activation_failures);
      std::fprintf(stderr,"PIN_NODE_SPARSE_DECLINE trusted_unproven=%lld engine=%.6f sync=%.6f native=%.6f native_iters=%lld next_solves=%lld next_cold=%lld next_activation_refactors=%lld next_seconds=%.6f\n",
        (long long)s.sparse_trusted_unproven,
        s.sparse_decline_seconds,s.sparse_decline_sync_seconds,s.sparse_decline_native_seconds,
        (long long)s.sparse_decline_native_iterations,(long long)s.sparse_post_decline,
        (long long)s.sparse_post_decline_cold,(long long)s.sparse_post_decline_refactors,
        s.sparse_post_decline_seconds);
      reportPinTrace();
      reportPinCheck();
      reportWorkTally(pin_tally_, "PIN_NODE_SPARSE_WORK");
      std::fprintf(stderr,"PIN_NODE_SPARSE_TICKS charged=%.0f uncapped=%.0f native_iters=%.0f native_rate=%.1f\n",s.sparse_ticks,pin_charge_uncapped_,native_iteration_sum_,
        native_iteration_sum_>0 ? native_tick_sum_/native_iteration_sum_ : 0.0);
      std::fprintf(stderr,"PIN_NODE_SPARSE_TIME warm=%.6f cold=%.6f declined=%.6f native=%.6f seed=%.6f load=%.6f derive=%.6f snapshot=%.6f activation=%.6f sync=%.6f unreliable=",
        s.sparse_warm_seconds,s.sparse_cold_seconds,s.sparse_decline_seconds,s.fallback_seconds,
        s.sparse_seed_seconds,s.sparse_load_seconds,s.sparse_derive_seconds,
        s.sparse_snapshot_seconds,s.sparse_activation_seconds,s.synchronize_seconds);
      std::fprintf(stderr,"native_after_decline=opt:%lld,infeas:%lld,cutoff:%lld,other:%lld ",
        (long long)s.sparse_decline_native[int(LpStatus::kOptimal)],
        (long long)s.sparse_decline_native[int(LpStatus::kInfeasible)],
        (long long)s.sparse_decline_native[int(LpStatus::kObjectiveCutoff)],
        (long long)(s.attempts-s.accepted-s.sparse_decline_native[int(LpStatus::kOptimal)]-
                    s.sparse_decline_native[int(LpStatus::kInfeasible)]-
                    s.sparse_decline_native[int(LpStatus::kObjectiveCutoff)]));
      for (int i=1;i<int(pinlp::PinDecline::kCount);++i)
        std::fprintf(stderr,"%s%s:%lld",i>1 ? "," : "",pinlp::pinDeclineName(pinlp::PinDecline(i)),
                     (long long)s.sparse_unreliable[i]);
      std::fprintf(stderr,"\n");
      const double ghz=1e9;
      std::fprintf(stderr,"PIN_NODE_SPARSE_KERNEL refactors=%lld bound_flips=%lld shifts=%lld primal_cleanups=%lld stalls=%lld accuracy=%lld weight_seeds=%lld gcycles=refactor:%.3f,chuzr:%.3f,btran:%.3f,price:%.3f,ratio:%.3f,ftran:%.3f,tau:%.3f,verify:%.3f,eta:%.3f rejected_rows=%lld rejected_proofs=%lld\n",
        (long long)s.sparse_refactors,(long long)s.sparse_bound_flips,(long long)s.sparse_shifts,
        (long long)s.sparse_primal_cleanups,(long long)s.sparse_stalls,(long long)s.sparse_accuracy,
        (long long)s.sparse_weight_seeds,s.sparse_cycles[0]/ghz,s.sparse_cycles[1]/ghz,
        s.sparse_cycles[2]/ghz,s.sparse_cycles[3]/ghz,s.sparse_cycles[4]/ghz,s.sparse_cycles[5]/ghz,
        s.sparse_cycles[6]/ghz,s.sparse_cycles[7]/ghz,s.sparse_cycles[8]/ghz,
        (long long)s.sparse_rejected_rows,(long long)s.sparse_rejected_proofs);
      std::fprintf(stderr,"PIN_NODE_SPARSE_REFACTORS solve_end=%lld reasons=",(long long)s.sparse_solve_end_refactors);
      for (int k = 0; k < 12; ++k) std::fprintf(stderr,"%s%lld",k?",":"",(long long)s.sparse_refactor_reasons[k]);
      std::fprintf(stderr," extra_gcycles=");
      for (int k = 0; k < 20; ++k) std::fprintf(stderr,"%s%.3f",k?",":"",s.sparse_extra_cycles[k]/ghz);
      std::fprintf(stderr," pass_gcycles=");
      for (int k = 0; k < 12; ++k) std::fprintf(stderr,"%s%.3f",k?",":"",s.sparse_pass_cycles[k]/ghz);
      std::fprintf(stderr,"\n");
      {
        const double nb = s.sparse_minor[0] > 0 ? s.sparse_minor[0] : 1.0;
        std::fprintf(stderr,"PIN_NODE_SPARSE_FACTOR refactor_calls=%lld gcycles=classify:%.3f,minor:%.3f,maps:%.3f,rest:%.3f builds=%.0f k=%.1f nnz=%.1f fill=%.1f singletons=%.1f markowitz=%.1f dense=%.1f dense_builds=%.0f dense_area=%.1f schur=%.1f\n",
          (long long)s.sparse_rprof_calls,s.sparse_rprof_cycles[0]/ghz,s.sparse_rprof_cycles[1]/ghz,
          s.sparse_rprof_cycles[2]/ghz,s.sparse_rprof_cycles[3]/ghz,s.sparse_minor[0],s.sparse_minor[1]/nb,
          s.sparse_minor[2]/nb,s.sparse_minor[3]/nb,s.sparse_minor[4]/nb,s.sparse_minor[5]/nb,s.sparse_minor[6]/nb,
          s.sparse_minor[7],s.sparse_minor[7]>0?s.sparse_minor[8]/s.sparse_minor[7]:0.0,s.sparse_minor[9]/nb);
      }
      std::fprintf(stderr,"PIN_NODE_SPARSE_BOXED scans=%lld hits=%lld flips=%lld gcycles=%.3f\n",
        (long long)s.sparse_boxed_scans,(long long)s.sparse_boxed_hits,(long long)s.sparse_boxed_flips,
        s.sparse_boxed_cycles/ghz);
    }
    std::fprintf(stderr,"PIN_NODE_FACTORS lower_nonzeros=%lld upper_nonzeros=%lld lower_positions=%lld upper_positions=%lld\n",
      (long long)pin_stats_.factor_lower_nonzeros,
      (long long)pin_stats_.factor_upper_nonzeros,
      (long long)pin_stats_.factor_lower_positions,
      (long long)pin_stats_.factor_upper_positions);
  }
}

void HighsLpBackend::makePinUnique() {
  if (pin_ && pin_->isSparse()) {
    // Copy before mutate (spec C1): a shared or snapshot engine is replaced
    // by a live engine with its state; a live source that is still
    // referenced keeps a snapshot copy, a snapshot source is activated.
    pinlp::PinEngine* engine = pin_->sparse();
    if (pin_.unique() && engine->kind() != pinlp::PinEngine::kSnapshot) return;
    const auto start=std::chrono::steady_clock::now();
    std::unique_ptr<pinlp::PinEngine> next(new pinlp::PinEngine(engine->workspace(), *engine));
    pin_ = std::make_shared<PinNodeEngine>(std::move(next));
    ++pin_stats_.sparse_derives;
    pin_stats_.sparse_derive_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    return;
  }
  if (!pin_ || pin_.unique()) return;
  const auto start=std::chrono::steady_clock::now();
  pin_.reset(new PinNodeEngine(*pin_));
  ++pin_stats_.state_copies;
  pin_stats_.state_copy_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
}

// ---- Derive/restore check (HBS_PIN_DERIVE_CHECK, R3) ---------------------------
// Level 1: every state handed out with a tag (getBasis) is copied in full;
// every restore (activation of a checkpoint) is compared with it bitwise,
// by item, and the engine iterations are split by start kind (continuation,
// exact restore, restore of a shared inexact checkpoint, cold).  The native
// lane splits its pair-tree iterations by "after setBasis" or not.  Level 2:
// one line per mismatching restore.  Level 3: one line per handout and per
// restore solve (status hashes).  Level 5: a native shadow solve from the
// engine's start statuses after every warm engine solve (ticks taken off
// the effort clock).  Bookkeeping only below level 5.

static const char* const kPinCheckItem[12] = {
    "head", "status", "x_nonbasic", "x_basic", "bounds", "d", "w", "cost",
    "shifted", "wrongSign", "infeasList", "objective"};

void HighsLpBackend::pinCheckHandout() const {
  PinDeriveCheck& c = *pin_check_;
  const pinlp::PinEngine* engine = pin_->sparse();
  if (!engine->hasState()) return;
  c.sync(pin_ws_->ds.generation());
  const uint64_t serial = engine->serial();
  if (c.handed.count(serial)) return;
  if (!engine->copyFullState(c.handed[serial])) { c.handed.erase(serial); return; }
  c.order.push_back(serial);
  while (c.order.size() > PinDeriveCheck::kCap) { c.handed.erase(c.order.front()); c.order.pop_front(); }
}

void HighsLpBackend::pinCheckRestore(int kind) const {
  PinDeriveCheck& c = *pin_check_;
  const pinlp::PinEngine* engine = pin_->sparse();
  const auto it = c.ws == pin_ws_->ds.generation() ? c.handed.find(engine->serial()) : c.handed.end();
  if (it == c.handed.end()) { ++c.missing[kind]; return; }
  ++c.checked[kind];
  const pinlp::DualState& a = it->second;      // handed out with the tag
  const pinlp::DualState& b = pin_ws_->ds.state();  // installed by the restore
  int64_t n[PinDeriveCheck::kItems] = {};
  const int nm = a.n + a.m;
  for (int r = 0; r < a.m; ++r) if (a.head[size_t(r)] != b.head[size_t(r)]) ++n[0];
  for (int v = 0; v < nm; ++v) {
    const size_t k = size_t(v);
    const bool basic = a.status[k] == pinlp::kVarBasic;
    if (a.status[k] != b.status[k]) ++n[basic || b.status[k] == pinlp::kVarBasic ? 0 : 1];
    if (a.x[k] != b.x[k]) ++n[basic ? 3 : 2];
    if (a.lower[k] != b.lower[k] || a.upper[k] != b.upper[k]) ++n[4];
    if (a.d[k] != b.d[k]) ++n[5];
    if (a.cost[k] != b.cost[k]) ++n[7];
  }
  for (int r = 0; r < a.m; ++r) if (a.w[size_t(r)] != b.w[size_t(r)]) ++n[6];
  if (a.shifted != b.shifted) n[8] = 1 + int64_t(std::max(a.shifted.size(), b.shifted.size()));
  if (a.wrongSign != b.wrongSign) n[9] = 1 + int64_t(std::max(a.wrongSign.size(), b.wrongSign.size()));
  if (a.infeasList.size() != b.infeasList.size()) n[10] = 1 + int64_t(std::max(a.infeasList.size(), b.infeasList.size()));
  if (a.objective != b.objective) n[11] = 1;
  bool any = false;
  for (int q = 0; q < PinDeriveCheck::kItems; ++q)
    if (n[q]) { any = true; ++c.mism[kind][q]; c.count[kind][q] += n[q]; }
  if (!any) ++c.clean[kind];
  if (any && c.level >= 2) {
    std::fprintf(stderr, "PIN_DERIVE_MISMATCH serial=%llu kind=%s", (unsigned long long)engine->serial(),
                 kind == 1 ? "exact" : "inexact");
    for (int q = 0; q < PinDeriveCheck::kItems; ++q)
      if (n[q]) std::fprintf(stderr, " %s=%lld", kPinCheckItem[q], (long long)n[q]);
    std::fprintf(stderr, " obj=%.12g/%.12g\n", a.objective, b.objective);
  }
}

void HighsLpBackend::reportPinCheck() const {
  if (!pin_check_) return;
  const PinDeriveCheck& c = *pin_check_;
  static const char* const kKind[PinDeriveCheck::kKinds] = {"continue", "restore_exact", "restore_inexact", "cold"};
  for (int k = 0; k < PinDeriveCheck::kKinds; ++k)
    std::fprintf(stderr, "PIN_DERIVE_START kind=%s solves=%lld iters=%lld zero=%lld ge64=%lld it_per_solve=%.1f\n",
                 kKind[k], (long long)c.solves[k], (long long)c.iters[k], (long long)c.zero[k],
                 (long long)c.big[k], c.solves[k] ? double(c.iters[k]) / double(c.solves[k]) : 0.0);
  for (int k = 0; k < PinDeriveCheck::kKinds; ++k)
    if (c.shadow_solves[k])
      std::fprintf(stderr, "PIN_DERIVE_SHADOW kind=%s solves=%lld ours=%lld native_same_start=%lld ratio=%.3f\n",
                   kKind[k], (long long)c.shadow_solves[k], (long long)c.shadow_ours[k],
                   (long long)c.shadow_native[k], double(c.shadow_ours[k] + 1) / double(c.shadow_native[k] + 1));
  std::fprintf(stderr, "PIN_DERIVE_SHARES shared_inexact=%lld\n",
               (long long)c.shared_inexact);
  for (int k = 0; k < 2; ++k)
    std::fprintf(stderr, "PIN_DERIVE_NATIVE kind=%s solves=%lld iters=%lld ge64=%lld it_per_solve=%.1f cutoffs=%lld cutoff_iters=%lld\n",
                 k ? "after_setbasis" : "continue", (long long)c.nsolves[k], (long long)c.niters[k],
                 (long long)c.nbig[k], c.nsolves[k] ? double(c.niters[k]) / double(c.nsolves[k]) : 0.0,
                 (long long)c.ncut[k], (long long)c.ncutiters[k]);
  for (int k = 1; k <= 2; ++k) {
    std::fprintf(stderr, "PIN_DERIVE_CHECK kind=%s checked=%lld missing=%lld clean=%lld", kKind[k],
                 (long long)c.checked[k], (long long)c.missing[k], (long long)c.clean[k]);
    for (int q = 0; q < PinDeriveCheck::kItems; ++q)
      std::fprintf(stderr, " %s=%lld/%lld", kPinCheckItem[q], (long long)c.mism[k][q], (long long)c.count[k][q]);
    std::fprintf(stderr, "\n");
  }
}

// ---- Checkpoint-cache trace (HBS_PIN_CACHE_LOG) ------------------------------

int HighsLpBackend::PinCacheTrace::bucket(int64_t age) {
  static const int64_t edge[7] = {32, 64, 128, 256, 512, 1024, 4096};
  for (int k = 0; k < 7; ++k) if (age <= edge[k]) return k;
  return 7;
}

void HighsLpBackend::PinCacheTrace::mark(int64_t t, int delta) {
  for (size_t i = size_t(t) + 1; i <= fenwick.size(); i += i & (~i + 1)) fenwick[i - 1] += delta;
}

int64_t HighsLpBackend::PinCacheTrace::after(int64_t t) const {
  auto prefix = [&](size_t n) { int64_t v = 0; for (size_t i = n; i > 0; i -= i & (~i + 1)) v += fenwick[i - 1]; return v; };
  return prefix(std::min(size_t(touches), fenwick.size())) - prefix(std::min(size_t(t) + 1, fenwick.size()));
}

void HighsLpBackend::PinCacheTrace::touch(uint64_t serial) {
  if (fenwick.empty()) fenwick.assign(size_t(1) << 22, 0);
  Info& in = info[serial];
  if (in.touch >= 0 && size_t(in.touch) < fenwick.size()) mark(in.touch, -1);
  in.touch = touches++;
  if (size_t(in.touch) < fenwick.size()) mark(in.touch, 1);
}

// outcome: 0 self, 1 tag, 2 same, 3 hash, 4 cold restore.
void HighsLpBackend::tracePinLookup(bool tagged, uint64_t serial, int outcome) const {
  PinCacheTrace& t = pin_trace_;
  ++t.lookups;
  if (!tagged) { ++t.untagged; return; }
  auto it = t.info.find(serial);
  PinCacheTrace::Info* in = it == t.info.end() ? nullptr : &it->second;
  if (in) ++in->requests;
  if (in && in->touch >= 0 && size_t(in->touch) < t.fenwick.size())
    ++t.distance[PinCacheTrace::bucket(t.after(in->touch))];
  else ++t.distance[8];
  const int64_t age = in && in->stored >= 0 ? t.records - in->stored : -1;
  if (outcome <= 1) { if (age >= 0) ++t.hit_age[PinCacheTrace::bucket(age)]; return; }
  // A tagged request the tag did not serve.
  if (!in || in->stored < 0) ++t.miss_never;
  else if (in->evicted == -2) ++t.miss_cleared;
  else ++t.miss_evicted;
  if (in) ++in->misses;
  if (age >= 0) ++t.miss_age[PinCacheTrace::bucket(age)];
  if (t.level >= 2)
    std::fprintf(stderr, "PIN_CACHE_MISS serial=%llu outcome=%s stored=%lld age=%lld evicted_ago=%lld requests=%d cache=%zu records=%lld\n",
                 (unsigned long long)serial, outcome == 2 ? "same" : outcome == 3 ? "hash" : "cold",
                 in ? (long long)in->stored : -1LL, (long long)age,
                 in && in->evicted >= 0 ? (long long)(t.records - in->evicted) : -1LL,
                 in ? in->requests : 0, pin_cache_.size(), (long long)t.records);
}

void HighsLpBackend::tracePinEvict(const PinCheckpoint& entry, bool by_bytes, int cls) const {
  PinCacheTrace& t = pin_trace_;
  ++t.evictions; if (by_bytes) ++t.evictions_by_bytes;
  if (t.level >= 3)
    std::fprintf(stderr, "PIN_CACHE_EVICT serial=%llu class=%d tier=%d hits=%d kb=%.0f by_bytes=%d cache=%zu records=%lld\n",
                 (unsigned long long)entry.serial, cls, int(entry.tier), entry.hits,
                 entry.state->bytes() / 1024.0, int(by_bytes), pin_cache_.size(), (long long)t.records);
  if (entry.state->isSparse()) {
    auto it = t.info.find(entry.state->sparse()->serial());
    if (it != t.info.end()) it->second.evicted = t.records;
  }
}

void HighsLpBackend::reportPinTrace() const {
  const PinCacheTrace& t = pin_trace_;
  if (!t.level) return;
  int64_t requested = 0, missed = 0, top = 0, multi = 0, max_requests = 0; uint64_t top_serial = 0; int64_t top_stored = -1;
  for (const auto& kv : t.info) {
    if (kv.second.requests) ++requested;
    if (kv.second.requests >= 2) ++multi;
    max_requests = std::max<int64_t>(max_requests, kv.second.requests);
    if (kv.second.misses) ++missed;
    if (kv.second.misses > top) { top = kv.second.misses; top_serial = kv.first; top_stored = kv.second.stored; }
  }
  auto hist = [](const int64_t* h, int n) {
    std::string out;
    for (int k = 0; k < n; ++k) out += (k ? "," : "") + std::to_string(h[k]);
    return out;
  };
  std::fprintf(stderr, "PIN_CACHE_TRACE get_basis=%lld records=%lld lookups=%lld untagged=%lld stale_generation=%lld miss_evicted=%lld miss_never=%lld miss_cleared=%lld evictions=%lld by_bytes=%lld clears=%lld record_kb=%.1f max_record_kb=%.1f peak_cache_mb=%.1f max_entries=%zu max_path=%zu serials_requested=%lld multi_requested=%lld max_requests=%lld serials_missed=%lld top_missed=%lld(serial %llu stored %lld)\n",
               (long long)t.get_basis, (long long)t.records, (long long)t.lookups, (long long)t.untagged,
               (long long)t.stale_generation, (long long)t.miss_evicted, (long long)t.miss_never,
               (long long)t.miss_cleared, (long long)t.evictions, (long long)t.evictions_by_bytes,
               (long long)t.clears, t.records ? t.record_bytes / t.records / 1024 : 0.0,
               t.max_record_bytes / 1024.0, t.peak_cache_bytes / 1048576.0, t.max_entries, t.max_path, (long long)requested,
               (long long)multi, (long long)max_requests, (long long)missed, (long long)top, (unsigned long long)top_serial, (long long)top_stored);
  std::fprintf(stderr, "PIN_CACHE_AGES buckets=<=32,64,128,256,512,1k,4k,more hit_age=%s miss_age=%s lru_distance=%s,untouched:%lld\n",
               hist(t.hit_age, 8).c_str(), hist(t.miss_age, 8).c_str(), hist(t.distance, 8).c_str(),
               (long long)t.distance[8]);
}

void HighsLpBackend::pinCacheInsert(uint64_t hash) const {
  uint8_t tier=0;
  uint64_t serial=0;
  if (pin_->isSparse()) {
    pinlp::PinEngine* engine=pin_->sparse();
    serial=engine->serial();
    if (pin_cache_policy_) {
      if (engine->generation()!=pin_cache_generation_) {
        tier=2; pin_cache_generation_=engine->generation();
      }
      if (pin_cache_path_ && engine->anchor!=serial) {
        if (pin_parent_.size()>(size_t(1)<<20)) { pin_parent_.clear(); pinCacheResetChain(); }  // memory bound
        pin_parent_[serial]=engine->anchor;
      }
    }
    engine->anchor=serial;
    // A buffer handed out mutably may have been replaced (R40 bound).
    engine->noteExportBytes();
  }
  if (pin_cache_policy_ && pin_plunge_next_ && tier==0) tier=3;
  pin_plunge_next_=false;
  pin_cache_.push_back(PinCheckpoint{hash,pin_,serial,tier,0,pin_records_++,false});
  if (pin_trace_.level && serial) {
    PinCacheTrace& t=pin_trace_;
    t.touch(serial);
    PinCacheTrace::Info& in=t.info[serial];
    in.stored=t.records++; in.evicted=-1;
    const size_t b=pin_->bytes();
    t.record_bytes+=double(b);
    t.max_record_bytes=std::max(t.max_record_bytes,b);
  }
  pinCacheTrim();
}

void HighsLpBackend::pinCacheHit(size_t i) const {
  PinCheckpoint entry=pin_cache_[i];
  ++entry.hits;
  pin_cache_.erase(pin_cache_.begin()+i);
  if (pin_cache_policy_ && entry.tier==0 && entry.hits>=2) {
    // Promotion; an over-full frequent tier demotes its least recent entry
    // (it keeps its LRU position; the count is unchanged, so no eviction).
    entry.tier=1;
    size_t frequent=0, oldest=pin_cache_.size();
    for (size_t k=0;k<pin_cache_.size();++k)
      if (pin_cache_[k].tier==1) { if (!frequent++) oldest=k; }
    if (frequent>=kPinCacheFrequent) pin_cache_[oldest].tier=0;
  }
  pin_cache_.push_back(entry);
}

void HighsLpBackend::pinChainFlags(const std::vector<uint64_t>& serials, bool on) const {
  if (serials.empty()) return;
  if (serials.size()==1) {  // usually the newest entry: scan from the back
    for (size_t i=pin_cache_.size();i>0;--i)
      if (pin_cache_[i-1].serial==serials[0]) { pin_cache_[i-1].path=on; break; }
    return;
  }
  pin_chain_scratch_=serials;
  std::sort(pin_chain_scratch_.begin(),pin_chain_scratch_.end());
  for (auto& e:pin_cache_)
    if (e.serial && std::binary_search(pin_chain_scratch_.begin(),pin_chain_scratch_.end(),e.serial))
      e.path=on;
}

void HighsLpBackend::pinChainUpdate() const {
  if (!pin_cache_path_) return;
  const uint64_t a=pin_cache_policy_ && pin_ && pin_->isSparse() ? pin_->sparse()->anchor : 0;
  std::vector<uint64_t>& chain=pin_chain_;
  if (!chain.empty() && a==chain.back()) return;
  // Cut back to `to` (an element of the chain), clearing the flags.
  auto cut=[&](std::vector<uint64_t>::iterator to) {
    std::vector<uint64_t> gone(to+1,chain.end());
    chain.erase(to+1,chain.end());
    pinChainFlags(gone,false);
  };
  auto push=[&](uint64_t s) {
    chain.push_back(s); pinChainFlags({s},true);
    if (chain.size()>pin_cache_path_len_) {
      pinChainFlags({chain.front()},false); chain.erase(chain.begin());
    }
  };
  if (!a) { pinChainFlags(chain,false); chain.clear(); return; }
  auto it=std::find(chain.rbegin(),chain.rend(),a);
  if (it!=chain.rend()) { cut(it.base()-1); return; }  // back at an ancestor
  const auto p=pin_parent_.find(a);
  if (p!=pin_parent_.end() && p->second) {
    auto q=std::find(chain.rbegin(),chain.rend(),p->second);
    if (q!=chain.rend()) { cut(q.base()-1); push(a); return; }  // one record deeper
  }
  // Rebuild from the parent links.
  std::vector<uint64_t> fresh;
  for (uint64_t b=a; b && fresh.size()<pin_cache_path_len_;) {
    fresh.push_back(b);
    const auto f=pin_parent_.find(b);
    if (f==pin_parent_.end()) break;
    b=f->second;
  }
  std::reverse(fresh.begin(),fresh.end());
  for (auto& e:pin_cache_) e.path=false;
  chain.swap(fresh);
  pinChainFlags(chain,true);
}

size_t HighsLpBackend::pinCacheByteLimit(size_t largest) const {
  if (pin_cache_bytes_fixed_) return pin_cache_bytes_fixed_;
  // M4f: scaled with the LP: room for kPinCacheScale checkpoints of the
  // largest entry's size (a live entry charges no copy yet), at least
  // kPinCacheBytes, at most kPinCacheMaxBytes.
  const size_t lo=kPinCacheBytes, hi=kPinCacheMaxBytes, scaled=kPinCacheScale*largest;
  return std::max(lo,std::min(hi,scaled));
}

void HighsLpBackend::pinCacheTrim() const {
  pinChainUpdate();
  // Classes: 0 recent, 1 frequent, 2 root, 3 plunge (tiers), 4 path
  // (ancestors of the live state in tier 0 or 1).
  auto cls=[](const PinCheckpoint& e) -> int { return e.tier<2 && e.path ? 4 : e.tier; };
  // Over-full root and plunge tiers demote their least recent entry to
  // tier 0 (it keeps its LRU position: the next tier-0 victim).
  const size_t cap[4]={0,0,kPinCacheRoot,kPinCachePlunge};
  auto demote=[&](size_t* count) {
    for (int tier=2;tier<=3;++tier)
      for (size_t i=0;count[tier]>cap[tier] && i<pin_cache_.size();++i)
        if (pin_cache_[i].tier==tier) {
          pin_cache_[i].tier=0; --count[tier]; ++count[cls(pin_cache_[i])];
        }
  };
  // R40: when the entries' bytes provably fit the smallest byte bound
  // (every engine's bytes() <= the workspace's running bound, and the
  // limit is never below kPinCacheBytes), the byte bound cannot evict and
  // the per-entry visit (a pointer chase per entry, ~6 us per insert on
  // 100-row LPs) is skipped; the count bound evicts exactly as below.
  if (!pin_trace_.level && !pin_cache_bytes_fixed_ && pinSparse() && pin_ws_ &&
      pin_cache_.size() <= kPinCacheBytes/pinlp::PinEngine::bytesBound(*pin_ws_)) {
    size_t count[5]={0,0,0,0,0};
    for (const auto& item:pin_cache_) ++count[cls(item)];
    demote(count);
    while (count[0]>pin_cache_recent_) {
      size_t victim=pin_cache_.size();
      for (size_t i=0;i<pin_cache_.size();++i)
        if (cls(pin_cache_[i])==0) { victim=i; break; }
      if (victim==pin_cache_.size()) break;
      --count[0];
      pin_cache_.erase(pin_cache_.begin()+victim);
    }
    return;
  }
  size_t count[5]={0,0,0,0,0}, bytes=0;
  size_t largest=0;
  for (const auto& item:pin_cache_) {
    ++count[cls(item)];
    const size_t b=item.state->bytes();
    bytes+=b; largest=std::max(largest,b);
  }
  if (pin_trace_.level) {
    PinCacheTrace& t=pin_trace_;
    t.peak_cache_bytes=std::max(t.peak_cache_bytes,bytes);
    t.max_path=std::max(t.max_path,count[4]);
    t.max_entries=std::max(t.max_entries,pin_cache_.size());
  }
  demote(count);
  // Count bound: tier 0 only.  Byte bound: recent, frequent, path, plunge, root.
  static const int kByteOrder[5]={0,1,4,3,2};
  const size_t limit=pinCacheByteLimit(largest);
  while (count[0]>pin_cache_recent_ || bytes>limit) {
    size_t victim=pin_cache_.size();
    for (int k=0;k<5 && victim==pin_cache_.size();++k) {
      const int c=kByteOrder[k];
      if (!count[c] || (c>0 && bytes<=limit)) continue;
      for (size_t i=0;i<pin_cache_.size();++i)
        if (cls(pin_cache_[i])==c) { victim=i; break; }
    }
    if (victim==pin_cache_.size()) break;
    const PinCheckpoint& entry=pin_cache_[victim];
    if (pin_trace_.level) tracePinEvict(entry,count[0]<=pin_cache_recent_,cls(entry));
    --count[cls(entry)]; bytes-=entry.state->bytes();
    pin_cache_.erase(pin_cache_.begin()+victim);
  }
}

void HighsLpBackend::rememberPin() const {
  if (!pin_ || !pin_->factorsUsable()) return;
  if (pin_->isSparse()) {
    // Keyed by serial (the basis tag); the status hash is computed only
    // when a setBasis without a matching tag needs it.  No copy here: a
    // live engine is copied only when the workspace is next overwritten.
    // R49: an engine held by pin_ alone is in no entry (each entry holds a
    // reference); otherwise its entry (entries are distinct) is searched
    // from the most recent end, where a restored or recorded one sits.
    if (pin_.use_count()>1)
      for (size_t i=pin_cache_.size();i>0;--i)
        if (pin_cache_[i-1].state==pin_) {
          if (pin_trace_.level) pin_trace_.touch(pin_->sparse()->serial());
          if (i<pin_cache_.size()) {
            const auto entry=pin_cache_[i-1];
            pin_cache_.erase(pin_cache_.begin()+(i-1)); pin_cache_.push_back(entry);
          }
          return;
        }
    pinCacheInsert(0);
    return;
  }
  const uint64_t hash=pin_->basisHash();
  for (size_t i=0;i<pin_cache_.size();++i) {
    if (pin_cache_[i].state==pin_) return;
    if (pin_cache_[i].hash==hash) { pin_cache_.erase(pin_cache_.begin()+i); break; }
  }
  pinCacheInsert(hash);
}

namespace {
// Diagnostic (HBS_PIN_ABANDON_LOG=1): callers of abandonPin with a loaded
// sparse engine, aggregated by the three frames above it, printed at exit.
struct AbandonLog {
  std::unordered_map<std::string, int64_t> count;
  ~AbandonLog() {
    for (const auto& kv : count) std::fprintf(stderr, "PIN_ABANDON %lld %s\n", (long long)kv.second, kv.first.c_str());
  }
};
void noteAbandon() {
  static const bool on = std::getenv("HBS_PIN_ABANDON_LOG") != nullptr;
  if (!on) return;
  static AbandonLog log;
  void* frames[6];
  const int n = backtrace(frames, 6);
  char** names = backtrace_symbols(frames, n);
  std::string key;
  for (int k = 2; k < n && k < 6; ++k) {
    std::string f = names ? names[k] : "?";
    const size_t a = f.find('('), b = f.find('+', a == std::string::npos ? 0 : a);
    if (a != std::string::npos && b != std::string::npos) f = f.substr(a + 1, b - a - 1);
    key += (k > 2 ? " < " : "") + f;
  }
  std::free(names);
  ++log.count[key];
}
}  // namespace

void HighsLpBackend::abandonPin() {
  if (!pin_) return;
  if (pin_->isSparse()) noteAbandon();
  const auto start = std::chrono::steady_clock::now();
  LpBasis basis;
  pin_->getBasis(basis);
  LpBasis native_basis;
  fromHighsBasis(highs_.getBasis(), native_basis);
  // A prepared-but-unmodified tableau must not invalidate a native invert
  // or alter its warm-start trajectory merely because a caller reconfigures.
  if (!pin_->sameBasis(native_basis)) {
    toHighsBasis(basis, basis_scratch_);
    highs_.setBasis(basis_scratch_);
  }
  pin_.reset(); pin_current_ = false;
  pin_stats_.synchronize_seconds += std::chrono::duration<double>(
      std::chrono::steady_clock::now()-start).count();
}

void HighsLpBackend::accumulatePinWorkspace() {
  if (!pin_ws_) return;
  PinNodeStats& t = pin_stats_;
  const pinlp::PinWorkspace& w = *pin_ws_;
  t.sparse_snapshots += w.snapshots;
  t.sparse_activations += w.activations;
  t.sparse_activation_failures += w.activationFailures;
  t.sparse_snapshot_seconds += w.snapshotSeconds;
  t.sparse_activation_seconds += w.activationSeconds;
  t.sparse_snapshot_mb += w.snapshotBytes / 1048576.0;
  t.sparse_shared_snapshots += w.sharedSnapshots;
  if (pin_check_) pin_check_->shared_inexact += w.sharedInexact;
  t.sparse_shared_mb += w.sharedBytes / 1048576.0;
  const pinlp::Counters& c = w.ds.counters();
  t.sparse_refactors += c.refactors;
  t.sparse_bound_flips += c.boundFlips;
  t.sparse_shifts += c.costShifts;
  t.sparse_primal_cleanups += c.primalCleanups;
  t.sparse_boxed_scans += c.boxedScans;
  t.sparse_boxed_hits += c.boxedScanHits;
  t.sparse_boxed_flips += c.boxedScanFlips;
  t.sparse_boxed_cycles += double(c.boxedScanCycles);
  t.sparse_stalls += c.stalls;
  t.sparse_accuracy += c.accuracyFailures;
  t.sparse_rejected_rows += c.rejectedRows;
  t.sparse_rejected_proofs += c.rejectedRowProofs;
  t.sparse_weight_seeds += c.weightSeeds;
  t.row_active_deletes += c.activeDeletes;
  t.row_block_refactors += c.blockRefactors;
  t.row_reconciles += c.reconciles;
  t.row_reconcile_appends += c.reconcileAppends;
  t.row_reconcile_drops += c.reconcileDrops;
  t.row_reconcile_active += c.reconcileActive;
  {
    const pinlp::BasisFactor::LayoutStats& ls = w.ds.factor().layoutStats();
    t.row_layout_columns += ls.columnSolves;
    t.row_layout_rows += ls.rowSolves;
    t.row_layout_block_entries += ls.blockEntries;
    t.row_layout_builds += ls.builds;
    t.row_compaction_refactors += c.compactionRefactors;
  }
  for (int k = 0; k < 10; ++k) t.sparse_cycles[k] += double(c.cycles[k]);
  for (int k = 0; k < 12; ++k) t.sparse_refactor_reasons[k] += c.refactorReasons[k];
  t.sparse_solve_end_refactors += c.solveEndRefactors;
  for (int k = 0; k < 20; ++k) t.sparse_extra_cycles[k] += double(c.extraCycles[k]);
  for (int k = 0; k < 12; ++k) t.sparse_pass_cycles[k] += double(c.passCycles[k]);
  {
    const pinlp::BasisFactor::RefactorProfile& rp = w.ds.factor().refactorProfile();
    for (int k = 0; k < 4; ++k) t.sparse_rprof_cycles[k] += double(rp.cycles[k]);
    t.sparse_rprof_calls += rp.calls;
    const pinlp::MinorWorkspace::BuildProfile& mp = w.ds.factor().minorProfile();
    const double v[10] = {double(mp.builds), double(mp.dim), double(mp.inputNnz), double(mp.fill),
                          double(mp.singletons), double(mp.markowitz), double(mp.densePivots),
                          double(mp.denseBuilds), double(mp.denseArea), double(mp.schurUpdates)};
    for (int k = 0; k < 10; ++k) t.sparse_minor[k] += v[k];
  }
}

void HighsLpBackend::dropPinState() {
  dropNodePinState();
  dropCleanLane();
}

void HighsLpBackend::dropNodePinState() {
  notePinStructuralDrop(&PinNodeStats::drops_all);
  abandonPin();
  saved_pin_.reset();
  pin_parent_.clear();
  pinCacheResetChain();
  if (pin_trace_.level && !pin_cache_.empty()) {
    ++pin_trace_.clears;
    pin_trace_.info.clear();
    pin_trace_.fenwick.clear(); pin_trace_.touches=0;
  }
  pin_cache_.clear();
  accumulatePinWorkspace();
  pin_ws_.reset();
  pin_ws_refused_ = false;
  clearPinEditLog();
}

void HighsLpBackend::notePinEdits(bool cols, LpIndex num, const LpIndex* set) {
  if (!pin_enabled_ || !pinSparse() || !pin_ws_ || pin_log_overflow_ || !set) return;
  const int k = cols ? 0 : 1;
  const LpIndex dim = cols ? numCols() : numRows();
  std::vector<uint8_t>& mark = pin_dirty_mark_[k];
  if (mark.size() != size_t(dim)) mark.assign(size_t(dim), 0);
  for (LpIndex a = 0; a < num; ++a) {
    const LpIndex i = set[a];
    if (i < 0 || i >= dim || mark[size_t(i)]) continue;
    mark[size_t(i)] = 1;
    pin_dirty_[k].push_back(i);
  }
  if (4 * (pin_dirty_[0].size() + pin_dirty_[1].size()) > size_t(numCols() + numRows()))
    pin_log_overflow_ = true;
}

void HighsLpBackend::notePinEditRange(bool cols, LpIndex from, LpIndex to) {
  if (!pin_enabled_ || !pinSparse() || !pin_ws_ || pin_log_overflow_) return;
  if (4 * size_t(std::max<LpIndex>(0, to - from + 1)) > size_t(numCols() + numRows())) {
    pin_log_overflow_ = true;
    return;
  }
  for (LpIndex i = std::max<LpIndex>(from, 0); i <= to; ++i) notePinEdits(cols, 1, &i);
}

void HighsLpBackend::clearPinEditLog(bool keepHistory) {
  if (pin_ws_) {
    if (keepHistory)
      pin_ws_->editHistory.push(pin_log_epoch_, pin_dirty_[0], pin_dirty_[1], pin_log_overflow_,
                                size_t(numCols() + numRows()) / 4);
    else
      pin_ws_->editHistory.reset(pin_log_epoch_ + 1);
  }
  for (int k = 0; k < 2; ++k) {
    for (LpIndex i : pin_dirty_[k])
      if (size_t(i) < pin_dirty_mark_[k].size()) pin_dirty_mark_[k][size_t(i)] = 0;
    pin_dirty_[k].clear();
  }
  pin_log_overflow_ = false;
  ++pin_log_epoch_;
}

void HighsLpBackend::buildPinEdits(bool incremental) {
  const HighsLp& lp = highs_.getLp();
  pin_edits_.clear();
  pin_edits_.colLower = lp.col_lower_.data();
  pin_edits_.colUpper = lp.col_upper_.data();
  pin_edits_.rowLower = lp.row_lower_.data();
  pin_edits_.rowUpper = lp.row_upper_.data();
  if (!incremental) {
    pin_edits_.full = true;
    return;
  }
  for (LpIndex j : pin_dirty_[0])
    pin_edits_.cols.push_back({j, lp.col_lower_[size_t(j)], lp.col_upper_[size_t(j)]});
  for (LpIndex i : pin_dirty_[1])
    pin_edits_.rows.push_back({i, lp.row_lower_[size_t(i)], lp.row_upper_[size_t(i)]});
}

bool HighsLpBackend::buildPinEditsSince(uint64_t epoch) {
  if (!pin_ws_ || epoch == 0 || pin_log_overflow_) return false;
  std::vector<LpIndex>& cols = pin_since_[0];
  std::vector<LpIndex>& rows = pin_since_[1];
  if (!pin_ws_->editHistory.collect(epoch, pin_log_epoch_, pin_dirty_[0], pin_dirty_[1],
                                    numCols(), numRows(), size_t(numCols() + numRows()) / 4,
                                    cols, rows))
    return false;
  const HighsLp& lp = highs_.getLp();
  buildPinEdits(true);
  pin_edits_.cols.clear();
  pin_edits_.rows.clear();
  for (LpIndex j : cols)
    pin_edits_.cols.push_back({j, lp.col_lower_[size_t(j)], lp.col_upper_[size_t(j)]});
  for (LpIndex i : rows)
    pin_edits_.rows.push_back({i, lp.row_lower_[size_t(i)], lp.row_upper_[size_t(i)]});
  return true;
}

bool HighsLpBackend::sparseWorkspace() {
  if (pin_ws_) return true;
  if (pin_ws_refused_) return false;
  const auto start = std::chrono::steady_clock::now();
  const HighsLp& lp = highs_.getLp();
  if (lp.num_col_ <= 0 || lp.num_row_ <= 0 || lp.sense_ == ObjSense::kMaximize ||
      lp.num_col_ + lp.num_row_ >= (1 << 30)) {
    pin_ws_refused_ = true;
    ++pin_stats_.seed_size_refusals;
    return false;
  }
  std::shared_ptr<pinlp::PinWorkspace> ws = std::make_shared<pinlp::PinWorkspace>();
  const auto& options = highs_.getOptions();
  ws->ds.tolerances().primal = options.primal_feasibility_tolerance;
  ws->ds.tolerances().dual = options.dual_feasibility_tolerance;
  LpModel model;
  fromHighsLp(lp, model);
  if (!ws->ds.load(model)) {
    pin_ws_refused_ = true;
    ++pin_stats_.seed_failures;
    return false;
  }
  if (const char* share_env = std::getenv("HBS_PIN_SHARE_INEXACT"))
    ws->shareInexact = std::atoi(share_env) != 0;
  // R5: integer-branching node LPs (binarized-leader rndgraph/tree, sub-MIP
  // trees) run without the zero-cost entry perturbation.  It was tuned for
  // the pair trees' vertex choice (M4b); here it moved the trees off the
  // reference solver's: 6 seeds x 4 instances, engine ON vs OFF, nodes /
  // LP iterations with it 1.01-1.25 / 1.02-1.37, without 0.86-1.01 /
  // 0.93-0.98 (rndgraph-80: 1.25 / 1.37 -> 1.01 / 0.98), B&B geomean 1.23
  // -> 1.10.  HBS_PIN_MIP_PERTURB=1 keeps the engine default.
  if (pin_mip_lp_) {
    static const bool keep = [] {
      const char* e = std::getenv("HBS_PIN_MIP_PERTURB");
      return e != nullptr && std::atoi(e) != 0;
    }();
    if (!keep) ws->ds.entryPerturb = false;
  }
  pin_ws_ = std::move(ws);
  pin_work_seen_ = 0;
  clearPinEditLog();
  ++pin_stats_.sparse_loads;
  pin_stats_.rows = lp.num_row_;
  pin_stats_.cols = lp.num_col_;
  pin_stats_.sparse_load_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  return true;
}

void HighsLpBackend::fillSparseResult(const pinlp::PinResult& res, LpSolveResult& result) const {
  const pinlp::PinEngine& engine = *pin_->sparse();
  result.call_status = LpReturn::kOk;
  result.objective = res.objective;
  result.basis_valid = true;
  result.simplex_iterations = res.iterations;
  result.ipm_iterations = 0;
  result.crossover_iterations = 0;
  result.primal_status = LpSolutionStatus::kNone;
  result.dual_status = LpSolutionStatus::kFeasible;
  result.max_primal_infeasibility = kLpInf;
  result.max_dual_infeasibility = engine.maxDualInfeasibility();
  switch (res.status) {
    case pinlp::PinStatus::kOptimal:
      result.status = LpStatus::kOptimal;
      result.native_status = static_cast<int>(HighsModelStatus::kOptimal);
      result.primal_status = LpSolutionStatus::kFeasible;
      result.max_primal_infeasibility = engine.maxPrimalInfeasibility();
      break;
    case pinlp::PinStatus::kCutoff:
      result.status = LpStatus::kObjectiveCutoff;
      result.native_status = static_cast<int>(HighsModelStatus::kObjectiveBound);
      break;
    case pinlp::PinStatus::kInfeasible:
      result.status = LpStatus::kInfeasible;
      result.native_status = static_cast<int>(HighsModelStatus::kInfeasible);
      result.primal_status = LpSolutionStatus::kInfeasible;
      break;
    case pinlp::PinStatus::kIterationLimit:
      result.status = LpStatus::kIterationLimit;
      result.native_status = static_cast<int>(HighsModelStatus::kIterationLimit);
      break;
    case pinlp::PinStatus::kTimeLimit:
      result.status = LpStatus::kTimeLimit;
      result.native_status = static_cast<int>(HighsModelStatus::kTimeLimit);
      break;
    default:
      result.status = LpStatus::kError;
      result.native_status = -1;
      break;
  }
  if (res.status != pinlp::PinStatus::kOptimal) result.max_dual_infeasibility = kLpInf;
  // The engine's objective is the node's dual bound only when it says so
  // (Cutoff: verified L(y); limits: L(y) with original costs when finite).
  if (!res.objectiveIsBound) result.objective = -kLpInf;
}

bool HighsLpBackend::solveSparsePin(const LpSolveRequest& request, LpCount iteration_limit,
                                    std::chrono::steady_clock::time_point whole_start,
                                    LpSolveResult& result, LpCount& attempted) {
  if (!pin_post_decline_) return solveSparsePinOnce(request, iteration_limit, whole_start, result, attempted);
  // The first engine solve after a decline: what it costs to get going again.
  pin_post_decline_ = false;
  const bool cold = !pin_ || pin_->sparse()->kind() == pinlp::PinEngine::kPending;
  const int64_t refactors = pin_ws_ ? pin_ws_->ds.counters().activationRefactors : 0;
  const auto start = std::chrono::steady_clock::now();
  const bool ok = solveSparsePinOnce(request, iteration_limit, whole_start, result, attempted);
  ++pin_stats_.sparse_post_decline;
  if (cold) ++pin_stats_.sparse_post_decline_cold;
  if (pin_ws_) pin_stats_.sparse_post_decline_refactors += pin_ws_->ds.counters().activationRefactors - refactors;
  pin_stats_.sparse_post_decline_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  return ok;
}

bool HighsLpBackend::solveSparsePinOnce(const LpSolveRequest& request, LpCount iteration_limit,
                                        std::chrono::steady_clock::time_point whole_start,
                                        LpSolveResult& result, LpCount& attempted) {
  if (!pin_) {
    // No engine (first node, or after a decline / foreign native solve):
    // cold start from the native basis.
    if (!sparseWorkspace() || !highs_.getBasis().valid) return false;
    LpBasis basis;
    fromHighsBasis(highs_.getBasis(), basis);
    pin_ = std::make_shared<PinNodeEngine>(
        std::unique_ptr<pinlp::PinEngine>(new pinlp::PinEngine(pin_ws_, basis)));
    ++pin_stats_.sparse_native_starts;
    ++pin_stats_.seeds;
  }
  int check_kind = 0;
  if (pin_check_) {
    const pinlp::PinEngine* e = pin_->sparse();
    check_kind = e->kind() == pinlp::PinEngine::kPending ? 3
               : e->kind() == pinlp::PinEngine::kSnapshot && pin_ws_->owner != e
                   ? (e->inexactSnapshot() ? 2 : 1) : 0;
  }
  makePinUnique();
  pinlp::PinEngine& engine = *pin_->sparse();
  if (pin_check_ && (check_kind == 1 || check_kind == 2) && engine.kind() == pinlp::PinEngine::kLive)
    pinCheckRestore(check_kind);
  const uint64_t check_serial = engine.serial();
  const bool cold = engine.kind() == pinlp::PinEngine::kPending;
  const bool shadow = pin_check_ && pin_check_->level >= 5 && !cold;
  if (shadow) pin_->getBasis(pin_check_->shadow_start);
  static const bool sb_shadow_on = [] {
    const char* v = std::getenv("HBS_PIN_SB_SHADOW");
    return v && std::string(v) == "1";
  }();
  const bool sb_shadow = sb_shadow_on && !shadow && !cold && (request.hints & kLpHintStrongTrial);
  LpBasis sb_shadow_start;
  if (sb_shadow) pin_->getBasis(sb_shadow_start);
  const bool incremental = !cold && engine.logEpoch == pin_log_epoch_ && !pin_log_overflow_;
  if (incremental) {
    buildPinEdits(true);
  } else if (!cold && buildPinEditsSince(engine.logEpoch)) {
    // A restored state: the edits since its epoch from the history.
    ++pin_stats_.sparse_log_replays;
  } else {
    buildPinEdits(false);
    if (!cold) ++pin_stats_.sparse_full_diffs;
  }
  pin_stats_.sparse_edits += LpCount(pin_edits_.cols.size() + pin_edits_.rows.size());
  pinlp::PinRequest pin_request;
  pin_request.cutoff = request.objective_cutoff;
  pin_request.iterationLimit = iteration_limit;
  pin_request.timeLimit = request.time_limit < kLpInf
      ? std::max(0.0, request.time_limit -
                 std::chrono::duration<double>(std::chrono::steady_clock::now() - whole_start).count())
      : kLpInf;
  pin_request.interrupt = request.interrupt;
  static FILE* start_log = [] {
    const char* path = std::getenv("HBS_PIN_START_LOG");
    return path ? std::fopen(path, "w") : nullptr;
  }();
  const size_t log_cols = pin_edits_.cols.size(), log_rows = pin_edits_.rows.size();
  const int log_lookup = pin_last_lookup_;
  const int64_t log_age = pin_last_lookup_age_;
  pin_last_lookup_ = 0; pin_last_lookup_age_ = -1;
  const auto start = std::chrono::steady_clock::now();
  pinlp::PinResult res = engine.solve(pin_edits_, pin_request);
  if (start_log)
    std::fprintf(start_log, "ws=%p lookup=%d age=%lld cold=%d incremental=%d cols=%zu rows=%zu full=%d it=%lld st=%d obj=%.10g cutoff=%.10g us=%.0f\n",
                 (const void*)pin_ws_.get(), log_lookup, (long long)log_age, int(cold), int(incremental), log_cols, log_rows,
                 int(pin_edits_.full), (long long)res.iterations, int(res.status), res.objective,
                 request.objective_cutoff,
                 1e6 * std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
  const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  clearPinEditLog(true);
  engine.logEpoch = pin_log_epoch_;
  chargeSparseEffort(res.iterations, seconds);
  if (shadow && res.status != pinlp::PinStatus::kUnreliable) {
    // Native from the same statuses on the same LP; its ticks are taken off
    // the effort clock so the search does not see the shadow.
    PinDeriveCheck& c = *pin_check_;
    SavedOptions saved;
    if (applyRequest(request, saved) != LpReturn::kError) {
      toHighsBasis(c.shadow_start, basis_scratch_);
      highs_.setBasis(basis_scratch_);
      const double ticks0 = highs_.cumulativeSyntheticTick();
      highs_.optimizeLp();
      { const double shadow_ticks = highs_.cumulativeSyntheticTick() - ticks0;
        pin_effort_ -= shadow_ticks; pin_gate_effort_ -= shadow_ticks; }
      ++c.shadow_solves[check_kind]; c.shadow_ours[check_kind] += res.iterations;
      c.shadow_native[check_kind] += highs_.getInfo().simplex_iteration_count;
      if (c.level >= 8 && res.iterations > 300 && res.status == pinlp::PinStatus::kCutoff) {
        // R7 diagnostic: native trajectory from the same start (objective at
        // iteration limits), joined with HBS_PIN_TRAJ lines by ds/solve.
        const HighsInt keep_limit = highs_.getOptions().simplex_iteration_limit;
        for (int lim = 25; lim <= 600; lim += 25) {
          toHighsBasis(c.shadow_start, basis_scratch_);
          highs_.setBasis(basis_scratch_);
          highs_.setOptionValue("simplex_iteration_limit", lim);
          highs_.optimizeLp();
          std::fprintf(stderr, "PIN_NATIVE_TRAJ ds=%p solve=%lld lim=%d it=%lld status=%d obj-c=%.6g\n",
                       (const void*)&pin_ws_->ds, (long long)pin_ws_->ds.counters().solves, lim,
                       (long long)highs_.getInfo().simplex_iteration_count, int(highs_.getModelStatus()),
                       highs_.getInfo().objective_function_value - request.objective_cutoff);
          if (highs_.getModelStatus() != HighsModelStatus::kIterationLimit) break;
        }
        highs_.setOptionValue("simplex_iteration_limit", keep_limit);
      }
      long long ours_cold = -1;
      int ours_cold_status = -1;
      if (c.level >= 7) {
        // R7 diagnostic: our engine cold from the same start statuses (exact
        // weights, fresh perturbation); the live engine is snapshotted by
        // the eviction and reactivated by its next solve.
        pinlp::PinEngine tmp(pin_ws_, c.shadow_start);
        buildPinEdits(false);
        pinlp::PinResult r2 = tmp.solve(pin_edits_, pin_request);
        ours_cold = (long long)r2.iterations;
        ours_cold_status = int(r2.status);
      }
      // R27: max column difference of the two optimal vertices (-1 unless
      // both are Optimal), and how many basic statuses differ.
      double xdiff = -1;
      long long basis_diff = -1;
      if (c.level >= 6 && res.status == pinlp::PinStatus::kOptimal &&
          highs_.getModelStatus() == HighsModelStatus::kOptimal) {
        const std::vector<double>& xn = highs_.getSolution().col_value;
        const double* xp = engine.colValues().data();
        xdiff = 0;
        for (size_t j = 0; j < xn.size(); ++j) xdiff = std::max(xdiff, std::fabs(xn[j] - xp[j]));
        LpBasis ours;
        pin_->getBasis(ours);
        const HighsBasis& nb = highs_.getBasis();
        basis_diff = 0;
        for (size_t j = 0; j < nb.col_status.size() && j < ours.col_status.size(); ++j)
          if ((nb.col_status[j] == HighsBasisStatus::kBasic) != (ours.col_status[j] == LpBasisStatus::kBasic)) ++basis_diff;
      }
      if (c.level >= 6)
        std::fprintf(stderr, "PIN_SHADOW_SOLVE ours_cold=%lld ours_cold_status=%d kind=%d ours=%lld native=%lld status=%d native_status=%d edit_cols=%zu edit_rows=%zu costs=%zu cutoff=%.10g obj=%.10g native_obj=%.10g xdiff=%.3g basis_diff=%lld\n",
                     ours_cold, ours_cold_status, check_kind, (long long)res.iterations, (long long)highs_.getInfo().simplex_iteration_count,
                     int(res.status), int(highs_.getModelStatus()), pin_edits_.cols.size(), pin_edits_.rows.size(),
                     pin_edits_.costs.size(), request.objective_cutoff, res.objective,
                     highs_.getInfo().objective_function_value, xdiff, basis_diff);
      restoreRequest(saved);
    }
  }
  if (sb_shadow && res.status != pinlp::PinStatus::kUnreliable) {
    // M8b diagnostic: the trial natively from the same start statuses; its
    // ticks are taken off the effort clock.
    SavedOptions saved;
    if (applyRequest(request, saved) != LpReturn::kError) {
      toHighsBasis(sb_shadow_start, basis_scratch_);
      highs_.setBasis(basis_scratch_);
      const double ticks0 = highs_.cumulativeSyntheticTick();
      highs_.optimizeLp();
      { const double shadow_ticks = highs_.cumulativeSyntheticTick() - ticks0;
        pin_effort_ -= shadow_ticks; pin_gate_effort_ -= shadow_ticks; }
      const HighsModelStatus ns = highs_.getModelStatus();
      const int native_cls = ns == HighsModelStatus::kOptimal ? 1
          : (ns == HighsModelStatus::kObjectiveBound || ns == HighsModelStatus::kInfeasible) ? 0 : 2;
      const int pin_cls = res.status == pinlp::PinStatus::kOptimal ? 1
          : (res.status == pinlp::PinStatus::kCutoff || res.status == pinlp::PinStatus::kInfeasible) ? 0 : 2;
      ++pin_stats_.sb_shadow[0];
      pin_stats_.sb_shadow[5] += highs_.getInfo().simplex_iteration_count;
      if (native_cls == pin_cls) {
        ++pin_stats_.sb_shadow[1];
        if (pin_cls == 1) {
          ++pin_stats_.sb_shadow[2];
          const double a = res.objective, b = highs_.getInfo().objective_function_value;
          if (std::fabs(a - b) <= 1e-9 * std::max(1.0, std::fabs(b))) ++pin_stats_.sb_shadow[3];
          const std::vector<double>& xn = highs_.getSolution().col_value;
          const double* xp = engine.colValues().data();
          double d = 0;
          for (size_t j = 0; j < xn.size(); ++j) d = std::max(d, std::fabs(xn[j] - xp[j]));
          if (d <= 1e-7) ++pin_stats_.sb_shadow[4];
        }
      }
      restoreRequest(saved);
    }
  }
  if (pin_check_) {
    PinDeriveCheck& c = *pin_check_;
    ++c.solves[check_kind]; c.iters[check_kind] += res.iterations;
    if (check_kind && c.level >= 3)
      std::fprintf(stderr, "PIN_RESTORE seq=%lld hash=%016llx it=%lld obj=%.10g kind=%d serial=%llu edits=%zu\n",
                   (long long)c.restore_seq++, (unsigned long long)c.restore_hash, (long long)res.iterations,
                   res.objective, check_kind, (unsigned long long)check_serial,
                   pin_edits_.full ? size_t(-1) : pin_edits_.cols.size() + pin_edits_.rows.size());
    if (res.iterations == 0) ++c.zero[check_kind];
    if (res.iterations >= 64) ++c.big[check_kind];
  }
  // Experiment (HBS_PIN_NODE_LP_SPARSE_TRUST_UNPROVEN=1, default off): an
  // unproven_infeasible decline (dual ray found, but its margin does not
  // survive the tolP relaxation of spec C5) is returned as Infeasible
  // without a ray, i.e. with native's verdict semantics instead of a
  // native re-solve.  Measures the decline path's share; NOT spec C5.
  static const bool trust_unproven = [] {
    const char* v = std::getenv("HBS_PIN_NODE_LP_SPARSE_TRUST_UNPROVEN");
    return v && std::string(v) == "1";
  }();
  if (trust_unproven && res.status == pinlp::PinStatus::kUnreliable &&
      res.reason == pinlp::PinDecline::kUnprovenInfeasible) {
    res.status = pinlp::PinStatus::kInfeasible;
    res.hasRay = false;
    res.objectiveIsBound = false;
    ++pin_stats_.sparse_trusted_unproven;
  }
  ++pin_stats_.sparse_status[int(res.status) & 7];
  pin_stats_.pivots += res.iterations;
  if (cold) ++pin_stats_.sparse_cold; else ++pin_stats_.sparse_warm;
  if (res.zeroPivot) ++pin_stats_.sparse_zero_pivot;
  // Diagnostic (HBS_PIN_NODE_LP_SPARSE_OPTIMAL_ONLY=1): every non-Optimal
  // outcome is answered by native, as the prototype engines did.
  static const bool optimal_only = [] {
    const char* v = std::getenv("HBS_PIN_NODE_LP_SPARSE_OPTIMAL_ONLY");
    return v && std::string(v) == "1";
  }();
  if (res.status == pinlp::PinStatus::kUnreliable ||
      (optimal_only && res.status != pinlp::PinStatus::kOptimal)) {
    ++pin_stats_.sparse_unreliable[int(res.reason) & 15];
    pin_stats_.sparse_declined_iterations += res.iterations;
    pin_stats_.sparse_decline_seconds += seconds;
    attempted = res.iterations;
    return false;
  }
  pin_stats_.sparse_iterations += res.iterations;
  if (cold) pin_stats_.sparse_cold_seconds += seconds;
  else pin_stats_.sparse_warm_seconds += seconds;
  pin_stats_.repair_seconds += seconds;
  ++pin_stats_.accepted;
  ++pin_stats_.accepted_pivots[res.iterations == 0 ? 0 : res.iterations == 1 ? 1 :
                               res.iterations <= 4 ? 2 : res.iterations <= 16 ? 3 : 4];
  fillSparseResult(res, result);
  result.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - whole_start).count();
  pin_current_ = true;
  pin_result_ = result;
  return true;
}

pinlp::BasisFactor::WorkParts HighsLpBackend::tallyDelta(PinWorkTally& t,
                                                        const pinlp::BasisFactor& f) {
  pinlp::BasisFactor::WorkParts now = f.workParts(), d;
  // A new workspace restarts the cumulative counters.
  if (now.lines < t.seen.lines || now.calls < t.seen.calls || now.outer < t.seen.outer)
    t.seen = pinlp::BasisFactor::WorkParts();
  d.calls = now.calls - t.seen.calls;
  d.result = now.result - t.seen.result;
  d.lines = now.lines - t.seen.lines;
  d.etas = now.etas - t.seen.etas;
  d.etaEntries = now.etaEntries - t.seen.etaEntries;
  d.outer = now.outer - t.seen.outer;
  d.builds = now.builds - t.seen.builds;
  d.fill = now.fill - t.seen.fill;
  d.scan = now.scan - t.seen.scan;
  t.seen = now;
  return d;
}

// R36 wall-calibrated charge of one engine solve (HBS_PIN_TICKS_MODEL=1).
// The M4f work units were fitted to the native solver's ticks, which count
// update work and hyper-sparse reach only; against wall at the policy rate
// they over-charge 3-5x on mid-size LPs (factor lines, OR10x250 / eilB101 /
// xuLarge / nw04) and under-charge 7-12x where a solve is a few iterations
// on a large LP (per-solve passes: sp98ic, h80x6320d).  This model charges
// the factor solves at a lower rate per entry plus the work the M4f units
// leave out: PRICE entries (the pivot row and the per-solve pricing
// passes), the CHUZR / ratio-test sweeps, one O(m) pass per iteration and a
// per-solve cost in m + n.  Coefficients: minimax fit over 15 instances x
// two lanes on metalgearray (ticks/wall spread 457x -> 2.0x), scaled so
// that the small sparse anchors (lseu, 2AP05) keep their charge
// (~/benchmarks/pin-node-lp-20261018/reports/R36-tick-calibration.md).
double HighsLpBackend::modelTicks(const pinlp::BasisFactor::WorkParts& d,
                                  LpCount iterations) const {
  const double m = double(numRows()), n = double(numCols());
  return kTm.lines * d.lines + kTm.etas * d.etas + kTm.etaEntries * d.etaEntries +
         kTm.result * d.result + kTm.price * d.outer + kTm.scan * d.scan +
         kTm.solve + kTm.solveRowCol * (m + n) + kTm.iterationRow * double(iterations) * m;
}

void HighsLpBackend::tallySolve(PinWorkTally& t, const pinlp::BasisFactor::WorkParts& d,
                                LpCount iterations, double seconds, double ticks,
                                double model_ticks, const char* lane) {
  t.sum.calls += d.calls;
  t.sum.result += d.result;
  t.sum.lines += d.lines;
  t.sum.etas += d.etas;
  t.sum.etaEntries += d.etaEntries;
  t.sum.outer += d.outer;
  t.sum.builds += d.builds;
  t.sum.fill += d.fill;
  t.sum.scan += d.scan;
  t.iterations += double(iterations);
  t.solves += 1;
  if (seconds > 0) t.seconds += seconds;
  t.ticks += ticks;
  t.model_ticks += model_ticks;
  static const bool trace = std::getenv("HBS_PIN_TICK_TRACE") != nullptr;
  if (trace)
    std::fprintf(stderr,
                 "PIN_TICK lane=%s m=%d n=%d it=%lld calls=%.0f result=%.0f lines=%.0f etas=%.0f "
                 "eta_entries=%.0f price=%.0f builds=%.0f fill=%.0f scan=%.0f nz=%lld ticks=%.0f model=%.0f us=%.1f\n",
                 lane, int(numRows()), int(numCols()), (long long)iterations, d.calls, d.result,
                 d.lines, d.etas, d.etaEntries, d.outer, d.builds, d.fill, d.scan,
                 (long long)highs_.getLp().a_matrix_.numNz(), ticks, model_ticks, seconds * 1e6);
}

void HighsLpBackend::reportWorkTally(const PinWorkTally& t, const char* label) const {
  if (t.solves <= 0) return;
  std::fprintf(stderr,
               "%s solves=%.0f iters=%.0f calls=%.0f result=%.0f lines=%.0f etas=%.0f "
               "eta_entries=%.0f price=%.0f builds=%.0f fill=%.0f scan=%.0f ticks=%.0f model_ticks=%.0f "
               "charged=%.0f seconds=%.6f m=%d n=%d model_charged=%d\n",
               label, t.solves, t.iterations, t.sum.calls, t.sum.result, t.sum.lines, t.sum.etas,
               t.sum.etaEntries, t.sum.outer, t.sum.builds, t.sum.fill, t.sum.scan, t.ticks,
               t.model_ticks, t.charged, t.seconds, int(numRows()), int(numCols()),
               int(std::fabs(t.charged - t.model_ticks) <= 1e-9 * std::max(1.0, t.model_ticks)));
}

void HighsLpBackend::chargeSparseEffort(LpCount iterations, double seconds) {
  double ticks;
  if (pin_tick_rate_) {
    // M4 charge (HBS_PIN_TICKS=rate): native ticks per iteration; before
    // any native simplex iteration, one tick per row and column.
    const double rate = native_iteration_sum_ > 0
        ? native_tick_sum_ / native_iteration_sum_
        : double(numRows() + numCols());
    ticks = rate * double(iterations + 1);
  } else {
    // M4f: the engine's own iteration solve work since the last charge
    // (work units of BasisFactor::iterationWork, calibrated to native
    // synthetic ticks on the replay panel).
    const double work = pin_ws_ ? pin_ws_->ds.factor().iterationWork() : pin_work_seen_;
    if (work < pin_work_seen_) pin_work_seen_ = 0;  // a new workspace
    ticks = kPinTicksPerWorkUnit * (work - pin_work_seen_);
    pin_work_seen_ = work;
  }
  // R37 split: the effort clock takes the model, the gate clock keeps the
  // default charge (M4f, band) bit for bit.
  double gate_ticks = ticks;
  // (TICKS_MODEL alone skips the band on every charge, as R36 shipped it.)
  bool modelled = pin_ticks_model_ == 1 && !pin_ticks_split_;
  if (pin_ws_) {
    const pinlp::BasisFactor::WorkParts d = tallyDelta(pin_tally_, pin_ws_->ds.factor());
    const double model = modelTicks(d, iterations);
    tallySolve(pin_tally_, d, iterations, seconds, ticks, model, "node");
    if ((pin_ticks_model_ == 1 || pin_ticks_split_) && !pin_tick_rate_) {
      ticks = model;
      modelled = true;
    }
  }
  // Cap at pin_tick_cap_ x the running native ticks-per-iteration mean (seed
  // and native fallback solves on this backend); no estimate, no cap.
  pin_charge_uncapped_ += ticks;
  ticks = bandSparseCharge(ticks, iterations, modelled);
  // (read only under the split; without it nativeGateEffort() is nativeEffort())
  if (pin_ticks_split_) pin_gate_effort_ += bandSparseCharge(gate_ticks, iterations, false);
  pin_effort_ += ticks;
  pin_stats_.sparse_ticks += ticks;
  if (pin_ws_) pin_tally_.charged += ticks;
}

double HighsLpBackend::bandSparseCharge(double ticks, LpCount iterations, bool modelled) const {
  // Symmetric floor at pin_tick_floor_ x the same rate (same sample rule):
  // the work counter under-charges ~2-3x on some trees (M8b).
  if (pin_charge_work_capped_ && native_iteration_sum_ > 0) {
    // R27: a work-capped solve (a budgeted heuristic search) is charged at
    // most the native rate per iteration, so the engine never spends the
    // caller's budget faster than the native solver would.
    const double unit = (native_tick_sum_ / native_iteration_sum_) * double(iterations + 1);
    ticks = std::min(ticks, unit);
    if (pin_tick_floor_ > 0) ticks = std::max(ticks, pin_tick_floor_ * unit);
  } else if (!modelled && native_iteration_sum_ > 0 &&
             native_iteration_sum_ >= pin_tick_cap_min_iters_) {
    // (R36: the density-aware model tracks wall itself; the band would pull
    // it back towards native's ticks, which are no wall measure either.)
    const double unit = (native_tick_sum_ / native_iteration_sum_) * double(iterations + 1);
    if (pin_tick_floor_ > 0) ticks = std::max(ticks, pin_tick_floor_ * unit);
    if (pin_tick_cap_ > 0) ticks = std::min(ticks, pin_tick_cap_ * unit);
  }
  return ticks;
}

void HighsLpBackend::seedSparse(const LpSolveResult& native, double seconds,
                                const std::atomic<bool>* interrupt) {
  if (pin_ || !highs_.getBasis().valid || !sparseWorkspace()) return;
  const auto start = std::chrono::steady_clock::now();
  LpBasis basis;
  fromHighsBasis(highs_.getBasis(), basis);
  pin_ = std::make_shared<PinNodeEngine>(
      std::unique_ptr<pinlp::PinEngine>(new pinlp::PinEngine(pin_ws_, basis)));
  buildPinEdits(false);
  pinlp::PinRequest pin_request;
  pin_request.timeLimit = seconds;
  pin_request.interrupt = interrupt;
  const pinlp::PinResult res = pin_->sparse()->solve(pin_edits_, pin_request);
  clearPinEditLog(true);
  pin_->sparse()->logEpoch = pin_log_epoch_;
  chargeSparseEffort(res.iterations,
                     std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count());
  pin_stats_.sparse_seed_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  const double tolerance = 1e-6 * std::max(1.0, std::fabs(native.objective));
  if (res.status != pinlp::PinStatus::kOptimal ||
      !(std::fabs(res.objective - native.objective) <= tolerance)) {
    ++pin_stats_.sparse_seed_failures;
    pin_.reset();
    return;
  }
  ++pin_stats_.sparse_seeds;
  ++pin_stats_.seeds;
  pin_current_ = true;
  pin_result_ = native;
  pin_result_.objective = res.objective;
  pin_result_.max_primal_infeasibility = pin_->sparse()->maxPrimalInfeasibility();
  pin_result_.max_dual_infeasibility = pin_->sparse()->maxDualInfeasibility();
}

void HighsLpBackend::synchronizePinForRawAccess() {
  const bool solved = pin_ && pin_current_;
  abandonPin();
  // Native factors and scalar statuses must be truthful on the raw escape
  // hatch too. This uncommon path pays for a native warm solve.
  if (solved) {
    native_pin_iterations_=0;
    if (config_.entry == HighsLpEntry::kRun) highs_.run();
    else highs_.optimizeLp();
  }
}
Highs& HighsLpBackend::highs() {
  synchronizePinForRawAccess();
  // The caller may mutate the model or options before notifying the
  // interface. No independent state may survive that mutable escape.
  dropPinState();
  return highs_;
}
const Highs& HighsLpBackend::highs() const {
  const_cast<HighsLpBackend*>(this)->synchronizePinForRawAccess(); return highs_;
}

void HighsLpBackend::seedPin(double seconds, const std::atomic<bool>* interrupt) {
  if (pinSparse()) return;  // engine `sparse`: seedSparse / solveSparsePin
  if (!pin_enabled_ || pin_ || !highs_.hasInvert() ||
      highs_.getModelStatus()!=HighsModelStatus::kOptimal ||
      !highs_.getSolution().value_valid || !highs_.getSolution().dual_valid) return;
  const int n=numCols(), m=numRows();
  const bool revised=pin_engine_==PinEngineChoice::kRevised ||
      (pin_engine_==PinEngineChoice::kAuto && size_t(m)*(n+m)>512*1024);
  if (m<=0 || n<=0 || pin_engine_==PinEngineChoice::kInvalid ||
      (!revised && (m>1500 || n+m>12000 || size_t(m)*(n+m)>512*1024)) ||
      (revised && (!PinNodeRevisedLp::available() ||
      m>4000 || n+m>24000 || size_t(m)*n>16*1024*1024))) {
    ++pin_stats_.seed_size_refusals; return;
  }
  const auto start=std::chrono::steady_clock::now();
  std::vector<double> inverse;
  if (!revised) {
    inverse.resize(size_t(m)*m);
    for (int i=0;i<m;++i) {
      if ((interrupt && interrupt->load(std::memory_order_relaxed)) ||
          std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>=seconds) return;
      if (highs_.getBasisInverseRow(i,&inverse[size_t(i)*m],nullptr,nullptr)!=HighsStatus::kOk) return;
    }
  }
  LpModel model; fromHighsLp(highs_.getLp(),model);
  LpBasis basis; fromHighsBasis(highs_.getBasis(),basis);
  std::vector<LpIndex> header(m);
  const HighsInt* native_header=highs_.getBasicVariablesArray();
  for (int i=0;i<m;++i) header[i]=static_cast<LpIndex>(native_header[i]);
  std::shared_ptr<PinNodeEngine> next(new PinNodeEngine(revised));
  const auto& solution=highs_.getSolution();
  const auto& options=highs_.getOptions();
  bool ok=next->initialize(model,basis,header.data(),inverse,
      solution.col_value,solution.row_value,solution.col_dual,solution.row_dual,
      options.primal_feasibility_tolerance,options.dual_feasibility_tolerance,
      std::max(0.0,seconds-std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()),interrupt);
  pin_effort_+=next->operations();
  pin_gate_effort_+=next->operations();
  pin_stats_.prepare_seconds+=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
  pin_stats_.full_verifications+=next->fullVerifications();
  pin_stats_.priced_row_nonzeros+=next->pricedRowNonzeros();
  pin_stats_.priced_row_positions+=next->pricedRowPositions();
  pin_stats_.priced_tile_entries+=next->pricedTileEntries();
  pin_stats_.priced_full_entries+=next->pricedFullEntries();
  pin_stats_.priced_csr_entries+=next->pricedCsrEntries();
  pin_stats_.priced_dense_entries+=next->pricedDenseEntries();
  pin_stats_.priced_candidate_csr_entries+=next->pricedCandidateCsrEntries();
  pin_stats_.csr_pricing_calls+=next->csrPricingCalls();
  pin_stats_.dense_pricing_calls+=next->densePricingCalls();
  for (int d=0;d<2;++d) {
    pin_stats_.anchor_input_nonzeros[d]+=next->anchorProductInputNonzeros(d==1);
    pin_stats_.anchor_input_positions[d]+=next->anchorProductInputPositions(d==1);
    pin_stats_.anchor_candidate_entries[d]+=next->anchorProductCandidateEntries(d==1);
    pin_stats_.anchor_entries[d]+=next->anchorProductEntries(d==1);
    pin_stats_.anchor_full_entries[d]+=next->anchorProductFullEntries(d==1);
    pin_stats_.anchor_sparse_calls[d]+=next->anchorProductSparseCalls(d==1);
    pin_stats_.anchor_dense_calls[d]+=next->anchorProductDenseCalls(d==1);
  }
  pin_stats_.factor_lower_nonzeros+=next->factorLowerNonzeros();
  pin_stats_.factor_upper_nonzeros+=next->factorUpperNonzeros();
  pin_stats_.factor_lower_positions+=next->factorLowerPositions();
  pin_stats_.factor_upper_positions+=next->factorUpperPositions();
  if (!ok) { ++pin_stats_.seed_failures; return; }
  ++pin_stats_.seeds; pin_stats_.rows=m; pin_stats_.cols=n;
  if (revised) { ++pin_stats_.revised_seeds; pin_stats_.revised_refactors+=next->factorizations(); pin_stats_.anchor_rank=next->anchorRank(); }
  pin_stats_.density=next->density();
  pin_=std::move(next); pin_current_=false;
}

uint32_t HighsLpBackend::capabilities() const {
  return kLpCapabilityFarkasRay | kLpCapabilityTableau |
         kLpCapabilityIterateSnapshot | kLpCapabilityDualEdgeWeights |
         kLpCapabilityBasisEdgeWeights | kLpCapabilityPrimalSimplex |
         kLpCapabilityBarrier | kLpCapabilityCrossover |
         kLpCapabilityFirstOrder | kLpCapabilityPrimalStart;
}

std::unique_ptr<LpSolverInterface> HighsLpBackend::clone() const {
  HighsLpBackendConfig config = config_;
  config.options = nullptr;
  // The new backend runs its constructor (silent, profiling); the recipe
  // below is then the HighsLpRelaxation copy constructor's, unconditional.
  HighsLpBackend* copy = new HighsLpBackend(config);
  copy->highs_.setOptionValue("output_flag", false);
  copy->highs_.passOptions(highs_.getOptions());
  copy->highs_.passModel(highs_.getLp());
  LpBasis cloned_basis;
  getBasis(cloned_basis);
  toHighsBasis(cloned_basis, copy->basis_scratch_);
  copy->highs_.setBasis(copy->basis_scratch_);
  copy->pin_enabled_ = pin_enabled_;
  // The cleanup lane switch too (the constructor derives it from the
  // environment; an enablePinNodeLp/enablePinCleanup override must carry).
  copy->clean_enabled_ = clean_enabled_;
  copy->pin_report_level_ = pin_report_level_;
  copy->settings_ = settings_;
  copy->convert_index_ = convert_index_;
  copy->recountCrossed();
  return std::unique_ptr<LpSolverInterface>(copy);
}

LpReturn HighsLpBackend::configure(const LpSettings& settings) {
  // The node owner reapplies its sticky recipe on every solve. Bounds,
  // methods, logging and thread policy do not invalidate packed arithmetic;
  // changed tolerances do, including any saved numerical snapshot.
  const auto& old_options=highs_.getOptions();
  if ((settings.primal_feasibility_tolerance>=0 &&
       settings.primal_feasibility_tolerance!=old_options.primal_feasibility_tolerance) ||
      (settings.dual_feasibility_tolerance>=0 &&
       settings.dual_feasibility_tolerance!=old_options.dual_feasibility_tolerance)) {
    dropPinState();
  }
  settings_ = settings;
  HighsStatus status = HighsStatus::kOk;
  if (settings.primal_feasibility_tolerance >= 0)
    status = worseStatus(
        status, highs_.setOptionValue("primal_feasibility_tolerance",
                                      settings.primal_feasibility_tolerance));
  if (settings.dual_feasibility_tolerance >= 0)
    status = worseStatus(
        status, highs_.setOptionValue("dual_feasibility_tolerance",
                                      settings.dual_feasibility_tolerance));
  if (settings.random_seed >= 0)
    status = worseStatus(
        status, highs_.setOptionValue("random_seed",
                                      HighsInt{settings.random_seed}));
  if (settings.output != LpToggle::kDefault)
    status = worseStatus(
        status, highs_.setOptionValue("output_flag",
                                      settings.output == LpToggle::kOn));
  if (settings.presolve != LpToggle::kDefault)
    status = worseStatus(
        status,
        highs_.setOptionValue("presolve", lp_iface_highs::toggleString(settings.presolve)));
  if (settings.parallel != LpToggle::kDefault)
    status = worseStatus(
        status, highs_.setOptionValue("parallel", lp_iface_highs::toggleString(
                                                      settings.parallel)));
  if (settings.iteration_limit >= 0)
    status = worseStatus(
        status,
        highs_.setOptionValue(
            "simplex_iteration_limit",
            lp_iface_highs::countToHighs(settings.iteration_limit)));
  switch (settings.method) {
    case LpMethod::kDefault:
      break;
    case LpMethod::kDualSimplex:
      status = worseStatus(status,
                           highs_.setOptionValue("solver", kSimplexString));
      status = worseStatus(
          status, highs_.setOptionValue("simplex_strategy",
                                        HighsInt{kSimplexStrategyDual}));
      break;
    case LpMethod::kPrimalSimplex:
      status = worseStatus(status,
                           highs_.setOptionValue("solver", kSimplexString));
      status = worseStatus(
          status, highs_.setOptionValue("simplex_strategy",
                                        HighsInt{kSimplexStrategyPrimal}));
      break;
    case LpMethod::kBarrier:
      status = worseStatus(
          status, highs_.setOptionValue("solver", config_.barrier_solver));
      break;
    case LpMethod::kFirstOrder:
      status =
          worseStatus(status, highs_.setOptionValue("solver", kPdlpString));
      break;
  }
  return returnFromHighs(status);
}

LpMethod HighsLpBackend::effectiveMethod(LpMethod method) const {
  const HighsOptions& options = highs_.getOptions();
  // Options that override any method choice, explicit ones included (a
  // request's method only sets `solver`):
  //  icrash        calledOptimizeModel runs ICrash first, which polls no
  //                callback and counts no ticks: honours nothing
  //  run_centring  solveLp runs IPX (HighsSolve.cpp, use_only_ipm)
  if (options.icrash) return LpMethod::kDefault;
  if (options.run_centring) return LpMethod::kBarrier;
  if (method != LpMethod::kDefault) return method;
  const std::string& solver = options.solver;
  if (solver == kSimplexString || solver == kHighsChooseString)
    return options.simplex_strategy == kSimplexStrategyPrimal
               ? LpMethod::kPrimalSimplex
               : LpMethod::kDualSimplex;
  if (solver == kIpmString || solver == kIpxString || solver == kHipoString)
    return LpMethod::kBarrier;
  if (solver == kPdlpString) return LpMethod::kFirstOrder;
  return LpMethod::kDefault;  // unknown: honours nothing
}

bool HighsLpBackend::honoursWorkLimit(LpMethod method,
                                      LpToggle crossover) const {
  const HighsOptions& options = highs_.getOptions();
  // The analytic centre runs no crossover clean-up worth a limit.
  if (options.run_centring) return false;
  const LpMethod m = effectiveMethod(method);
  if (m == LpMethod::kDualSimplex || m == LpMethod::kPrimalSimplex)
    return true;
  if (m != LpMethod::kBarrier) return false;
  // Barrier counts only the simplex clean-up after crossover.
  if (crossover == LpToggle::kOn) return true;
  if (crossover == LpToggle::kOff) return false;
  return options.run_crossover != kHighsOffString;
}

bool HighsLpBackend::countsAllWork(LpMethod method, LpToggle) const {
  if (highs_.getOptions().run_centring) return false;
  const LpMethod m = effectiveMethod(method);
  return m == LpMethod::kDualSimplex || m == LpMethod::kPrimalSimplex;
}

bool HighsLpBackend::honoursInterrupt(LpMethod method) const {
  const LpMethod m = effectiveMethod(method);
  return m == LpMethod::kDualSimplex || m == LpMethod::kPrimalSimplex ||
         m == LpMethod::kBarrier;
}

// ---- Model ----------------------------------------------------------------------

LpReturn HighsLpBackend::loadModel(const LpModel& model) {
  if (!model.consistent() ||
      !lpBoundsValid(model.num_col, model.col_lower.data(),
                     model.col_upper.data()) ||
      !lpBoundsValid(model.num_row, model.row_lower.data(),
                     model.row_upper.data()))
    return LpReturn::kError;
  dropPinState();
  HighsLp lp;
  toHighsLp(model, lp);
  dropEmulatedIterate();
  const LpReturn status = returnFromHighs(highs_.passModel(std::move(lp)));
  recountCrossed();
  return status;
}

LpReturn HighsLpBackend::loadModel(LpModel&& model) {
  if (!model.consistent() ||
      !lpBoundsValid(model.num_col, model.col_lower.data(),
                     model.col_upper.data()) ||
      !lpBoundsValid(model.num_row, model.row_lower.data(),
                     model.row_upper.data()))
    return LpReturn::kError;
  dropPinState();
  HighsLp lp;
  if (convert_index_ && lp_iface_highs::kSameIndex) {
    // forceIndexConversionForTesting(): take the converting copy a HIGHSINT64 build
    // takes for the index vectors.
    toHighsLp(static_cast<const LpModel&>(model), lp);
    model.clear();
  } else {
    toHighsLp(std::move(model), lp);
  }
  dropEmulatedIterate();
  const LpReturn status = returnFromHighs(highs_.passModel(std::move(lp)));
  recountCrossed();
  return status;
}

LpReturn HighsLpBackend::loadHighsLp(const HighsLp& lp) {
  if (lp_iface_highs::hasNonContinuous(lp) || !lp_iface_highs::boundsValid(lp))
    return LpReturn::kError;
  dropPinState();
  dropEmulatedIterate();
  const LpReturn status = returnFromHighs(highs_.passModel(lp));
  recountCrossed();
  return status;
}

LpReturn HighsLpBackend::loadHighsLp(HighsLp&& lp) {
  if (lp_iface_highs::hasNonContinuous(lp) || !lp_iface_highs::boundsValid(lp))
    return LpReturn::kError;
  dropPinState();
  dropEmulatedIterate();
  const LpReturn status = returnFromHighs(highs_.passModel(std::move(lp)));
  recountCrossed();
  return status;
}

LpReturn HighsLpBackend::loadHighsLpInto(LpSolverInterface& solver,
                                         const HighsLp& lp) {
  if (HighsLpBackend* backend = from(&solver)) return backend->loadHighsLp(lp);
  LpModel model;
  if (fromHighsLp(lp, model) == LpReturn::kError) return LpReturn::kError;
  return solver.loadModel(std::move(model));
}

LpReturn HighsLpBackend::loadHighsLpInto(LpSolverInterface& solver,
                                         HighsLp&& lp) {
  if (HighsLpBackend* backend = from(&solver))
    return backend->loadHighsLp(std::move(lp));
  LpModel model;
  if (fromHighsLp(lp, model) == LpReturn::kError) return LpReturn::kError;
  return solver.loadModel(std::move(model));
}

LpIndex HighsLpBackend::numCols() const {
  return static_cast<LpIndex>(highs_.getLp().num_col_);
}

LpIndex HighsLpBackend::numRows() const {
  return static_cast<LpIndex>(highs_.getLp().num_row_);
}

LpSense HighsLpBackend::objectiveSense() const {
  return lp_iface_highs::senseFromHighs(highs_.getLp().sense_);
}

double HighsLpBackend::objectiveOffset() const {
  return highs_.getLp().offset_;
}

LpReturn HighsLpBackend::getColCosts(LpIndex from, LpIndex to,
                                     double* cost) const {
  const HighsLp& lp = highs_.getLp();
  if (from < 0 || to >= lp.num_col_ || (from <= to && cost == nullptr))
    return LpReturn::kError;
  for (LpIndex j = from; j <= to; j++) cost[j - from] = lp.col_cost_[j];
  return LpReturn::kOk;
}

LpReturn HighsLpBackend::getColBounds(LpIndex from, LpIndex to, double* lower,
                                      double* upper) const {
  const HighsLp& lp = highs_.getLp();
  if (from < 0 || to >= lp.num_col_) return LpReturn::kError;
  for (LpIndex j = from; j <= to; j++) {
    if (lower) lower[j - from] = lp.col_lower_[j];
    if (upper) upper[j - from] = lp.col_upper_[j];
  }
  return LpReturn::kOk;
}

LpReturn HighsLpBackend::getRowBounds(LpIndex from, LpIndex to, double* lower,
                                      double* upper) const {
  const HighsLp& lp = highs_.getLp();
  if (from < 0 || to >= lp.num_row_) return LpReturn::kError;
  for (LpIndex i = from; i <= to; i++) {
    if (lower) lower[i - from] = lp.row_lower_[i];
    if (upper) upper[i - from] = lp.row_upper_[i];
  }
  return LpReturn::kOk;
}

LpReturn HighsLpBackend::getColumn(LpIndex col, std::vector<LpIndex>& index,
                                   std::vector<double>& value) const {
  const HighsLp& lp = highs_.getLp();
  index.clear();
  value.clear();
  if (col < 0 || col >= lp.num_col_) return LpReturn::kError;
  const HighsSparseMatrix& a = lp.a_matrix_;
  if (a.isColwise()) {
    for (HighsInt el = a.start_[col]; el < a.start_[col + 1]; el++) {
      index.push_back(static_cast<LpIndex>(a.index_[el]));
      value.push_back(a.value_[el]);
    }
  } else {
    for (HighsInt i = 0; i < lp.num_row_; i++)
      for (HighsInt el = a.start_[i]; el < a.start_[i + 1]; el++)
        if (a.index_[el] == col) {
          index.push_back(static_cast<LpIndex>(i));
          value.push_back(a.value_[el]);
        }
  }
  return LpReturn::kOk;
}

LpReturn HighsLpBackend::getRow(LpIndex row, std::vector<LpIndex>& index,
                                std::vector<double>& value) const {
  const HighsLp& lp = highs_.getLp();
  index.clear();
  value.clear();
  if (row < 0 || row >= lp.num_row_) return LpReturn::kError;
  const HighsSparseMatrix& a = lp.a_matrix_;
  if (a.isColwise()) {
    for (HighsInt j = 0; j < lp.num_col_; j++)
      for (HighsInt el = a.start_[j]; el < a.start_[j + 1]; el++)
        if (a.index_[el] == row) {
          index.push_back(static_cast<LpIndex>(j));
          value.push_back(a.value_[el]);
        }
  } else {
    for (HighsInt el = a.start_[row]; el < a.start_[row + 1]; el++) {
      index.push_back(static_cast<LpIndex>(a.index_[el]));
      value.push_back(a.value_[el]);
    }
  }
  return LpReturn::kOk;
}

LpCount HighsLpBackend::numNonzeros() const {
  return static_cast<LpCount>(highs_.getLp().a_matrix_.numNz());
}

const double* HighsLpBackend::colCostData() const {
  return highs_.getLp().col_cost_.data();
}

const double* HighsLpBackend::colLowerData() const {
  return highs_.getLp().col_lower_.data();
}

const double* HighsLpBackend::colUpperData() const {
  return highs_.getLp().col_upper_.data();
}

const double* HighsLpBackend::rowLowerData() const {
  return highs_.getLp().row_lower_.data();
}

const double* HighsLpBackend::rowUpperData() const {
  return highs_.getLp().row_upper_.data();
}

bool HighsLpBackend::colwiseMatrixData(const LpIndex*& start,
                                       const LpIndex*& index,
                                       const double*& value) const {
  const HighsSparseMatrix& a = highs_.getLp().a_matrix_;
  if (!a.isColwise()) {
    // HiGHS keeps the incumbent column-wise; should it not, serve a
    // converted copy rather than fail.
    LpModel copy;
    if (fromHighsLp(highs_.getLp(), copy) != LpReturn::kOk) return false;
    matrix_start_scratch_.swap(copy.a_start);
    matrix_index_scratch_.swap(copy.a_index);
    matrix_value_scratch_.swap(copy.a_value);
    start = matrix_start_scratch_.data();
    index = matrix_index_scratch_.data();
    value = matrix_value_scratch_.data();
    return true;
  }
  if (!convert_index_) {
    start = reinterpret_cast<const LpIndex*>(a.start_.data());
    index = reinterpret_cast<const LpIndex*>(a.index_.data());
  } else {
    lp_iface_highs::convertVector(a.start_, matrix_start_scratch_);
    lp_iface_highs::convertVector(a.index_, matrix_index_scratch_);
    start = matrix_start_scratch_.data();
    index = matrix_index_scratch_.data();
  }
  value = a.value_.data();
  return true;
}

LpReturn HighsLpBackend::getModel(LpModel& model) const {
  model.clear();
  return fromHighsLp(highs_.getLp(), model);
}

// ---- Edits ----------------------------------------------------------------------

LpReturn HighsLpBackend::changeObjectiveSense(LpSense sense) {
  dropPinState();
  return returnFromHighs(highs_.changeObjectiveSense(lp_iface_highs::senseToHighs(sense)));
}

LpReturn HighsLpBackend::changeObjectiveOffset(double offset) {
  dropPinState();
  return returnFromHighs(highs_.changeObjectiveOffset(offset));
}

LpReturn HighsLpBackend::changeColCosts(LpIndex num, const LpIndex* cols,
                                        const double* cost) {
  dropNodePinState();
  noteCleanEdits(2, num, cols);
  return returnFromHighs(highs_.changeColsCost(
      num, highsIndex(cols, num, index_scratch_), cost));
}

LpReturn HighsLpBackend::changeColCostsRange(LpIndex from, LpIndex to,
                                             const double* cost) {
  dropNodePinState();
  noteCleanEditRange(2, from, to);
  return returnFromHighs(highs_.changeColsCost(HighsInt{from}, HighsInt{to},
                                               cost));
}

// ---- Crossed-bound tracker ----------------------------------------------------
// num_crossed_ counts columns and rows with lower > upper in the incumbent
// HighsLp.  Bound edits update it for the entries they touch, O(k);
// loads, structural edits that can add or remove a crossed entry,
// external changes and a solve while any crossing exists recount, O(n + m).

HighsInt HighsLpBackend::crossedAmong(bool cols, LpIndex num,
                                      const LpIndex* set) const {
  const HighsLp& lp = highs_.getLp();
  const std::vector<double>& lo = cols ? lp.col_lower_ : lp.row_lower_;
  const std::vector<double>& up = cols ? lp.col_upper_ : lp.row_upper_;
  const LpIndex size = static_cast<LpIndex>(lo.size());
  HighsInt count = 0;
  for (LpIndex k = 0; k < num; k++) {
    const LpIndex i = set[k];
    if (i >= 0 && i < size && lo[i] > up[i]) count++;
  }
  return count;
}

HighsInt HighsLpBackend::crossedInRange(bool cols, LpIndex from,
                                        LpIndex to) const {
  const HighsLp& lp = highs_.getLp();
  const std::vector<double>& lo = cols ? lp.col_lower_ : lp.row_lower_;
  const std::vector<double>& up = cols ? lp.col_upper_ : lp.row_upper_;
  const LpIndex size = static_cast<LpIndex>(lo.size());
  HighsInt count = 0;
  for (LpIndex i = std::max(from, LpIndex{0}); i <= to && i < size; i++)
    if (lo[i] > up[i]) count++;
  return count;
}

void HighsLpBackend::recountCrossed() {
  num_crossed_ = crossedInRange(true, 0, numCols() - 1) +
                 crossedInRange(false, 0, numRows() - 1);
}

LpReturn HighsLpBackend::changeColBounds(LpIndex num, const LpIndex* cols,
                                         const double* lower,
                                         const double* upper) {
  invalidatePinResult();
  notePinEdits(true, num, cols);
  noteCleanEdits(0, num, cols);
  const HighsInt before = crossedAmong(true, num, cols);
  const LpReturn status = returnFromHighs(highs_.changeColsBounds(
      num, highsIndex(cols, num, index_scratch_), lower, upper));
  num_crossed_ += crossedAmong(true, num, cols) - before;
  return status;
}

LpReturn HighsLpBackend::changeColBoundsRange(LpIndex from, LpIndex to,
                                              const double* lower,
                                              const double* upper) {
  invalidatePinResult();
  notePinEditRange(true, from, to);
  noteCleanEditRange(0, from, to);
  const HighsInt before = crossedInRange(true, from, to);
  const LpReturn status = returnFromHighs(highs_.changeColsBounds(
      HighsInt{from}, HighsInt{to}, lower, upper));
  num_crossed_ += crossedInRange(true, from, to) - before;
  return status;
}

LpReturn HighsLpBackend::changeRowBounds(LpIndex num, const LpIndex* rows,
                                         const double* lower,
                                         const double* upper) {
  invalidatePinResult();
  notePinEdits(false, num, rows);
  noteCleanEdits(1, num, rows);
  const HighsInt before = crossedAmong(false, num, rows);
  const LpReturn status = returnFromHighs(highs_.changeRowsBounds(
      num, highsIndex(rows, num, index_scratch_), lower, upper));
  num_crossed_ += crossedAmong(false, num, rows) - before;
  return status;
}

LpReturn HighsLpBackend::changeRowBoundsRange(LpIndex from, LpIndex to,
                                              const double* lower,
                                              const double* upper) {
  invalidatePinResult();
  notePinEditRange(false, from, to);
  noteCleanEditRange(1, from, to);
  const HighsInt before = crossedInRange(false, from, to);
  const LpReturn status = returnFromHighs(highs_.changeRowsBounds(
      HighsInt{from}, HighsInt{to}, lower, upper));
  num_crossed_ += crossedInRange(false, from, to) - before;
  return status;
}

LpReturn HighsLpBackend::changeCoefficient(LpIndex row, LpIndex col,
                                           double value) {
  dropPinState();
  dropEmulatedIterate();
  return returnFromHighs(highs_.changeCoeff(row, col, value));
}

LpReturn HighsLpBackend::addRows(LpIndex num, const double* lower,
                                 const double* upper, LpIndex num_nz,
                                 const LpIndex* start, const LpIndex* index,
                                 const double* value) {
  // Checked here: HiGHS can refuse a bad call after appending part of it
  // (the cost and bounds of an addCols refused for a duplicate index or a
  // value >= large_matrix_value stayed in col_cost_ etc.).
  const bool valid = validAddVectors(num, num_nz, start, index, value, numCols());
  // M9: a loaded engine workspace takes the rows in place (G1).
  const bool engine = valid && pinRowEventReady();
  if (engine) {
    pinPrepareRowEvent();
  } else {
    notePinStructuralDrop(&PinNodeStats::drops_row_add);
    dropPinState();
  }
  if (!valid) return LpReturn::kError;
  dropEmulatedIterate();
  const LpIndex m0 = numRows();
  const LpReturn status = returnFromHighs(highs_.addRows(
      num, lower, upper, num_nz, highsIndex(start, num, index_scratch_),
      highsIndex(index, num_nz, index_scratch2_), value));
  num_crossed_ += crossedInRange(false, m0, numRows() - 1);
  if (engine && (status == LpReturn::kError || numRows() != m0 + num ||
                 !pinAppendRows(num, lower, upper, num_nz, start, index, value))) {
    ++pin_stats_.row_event_drops;
    notePinStructuralDrop(&PinNodeStats::drops_row_add);
    dropPinState();
  }
  return status;
}

LpReturn HighsLpBackend::addCols(LpIndex num, const double* cost,
                                 const double* lower, const double* upper,
                                 LpIndex num_nz, const LpIndex* start,
                                 const LpIndex* index, const double* value) {
  dropPinState();
  if (!validAddVectors(num, num_nz, start, index, value, numRows()))
    return LpReturn::kError;
  dropEmulatedIterate();
  const LpIndex n0 = numCols();
  const LpReturn status = returnFromHighs(highs_.addCols(
      num, cost, lower, upper, num_nz, highsIndex(start, num, index_scratch_),
      highsIndex(index, num_nz, index_scratch2_), value));
  num_crossed_ += crossedInRange(true, n0, numCols() - 1);
  return status;
}

LpReturn HighsLpBackend::deleteRowsRange(LpIndex from, LpIndex to) {
  const LpIndex m0 = numRows();
  // M9: a loaded engine workspace deletes the rows in place (G2).
  const bool engine = pinRowEventReady() && from >= 0 && to < m0 && from <= to;
  if (engine) {
    pinPrepareRowEvent();
    pin_row_del_.assign(size_t(m0), 0);
    for (LpIndex i = from; i <= to; ++i) pin_row_del_[size_t(i)] = 1;
  } else {
    notePinStructuralDrop(&PinNodeStats::drops_row_delete);
    dropPinState();
  }
  dropEmulatedIterate();
  const LpReturn status =
      returnFromHighs(highs_.deleteRows(HighsInt{from}, HighsInt{to}));
  if (num_crossed_ > 0) recountCrossed();
  if (engine && (status == LpReturn::kError || numRows() != m0 - (to - from + 1) ||
                 !pinDeleteRows(pin_row_del_))) {
    ++pin_stats_.row_event_drops;
    notePinStructuralDrop(&PinNodeStats::drops_row_delete);
    dropPinState();
  }
  return status;
}

LpReturn HighsLpBackend::deleteRowsMask(LpIndex* mask) {
  const LpIndex m0 = numRows();
  const bool engine = pinRowEventReady();
  LpIndex deleted = 0;
  if (engine) {
    pinPrepareRowEvent();
    pin_row_del_.assign(size_t(m0), 0);
    for (LpIndex i = 0; i < m0; ++i)
      if (mask[i]) {
        pin_row_del_[size_t(i)] = 1;
        ++deleted;
      }
  } else {
    notePinStructuralDrop(&PinNodeStats::drops_row_delete);
    dropPinState();
  }
  dropEmulatedIterate();
  struct Recount {
    HighsLpBackend& self;
    ~Recount() {
      if (self.num_crossed_ > 0) self.recountCrossed();
    }
  } recount{*this};
  LpReturn status;
  if (!convert_index_) {
    status = returnFromHighs(
        highs_.deleteRows(reinterpret_cast<HighsInt*>(mask)));
  } else {
    const LpIndex num = numRows();
    lp_iface_highs::convertVector(std::vector<LpIndex>(mask, mask + num), index_scratch_);
    const HighsStatus hs = highs_.deleteRows(index_scratch_.data());
    for (LpIndex i = 0; i < num; i++)
      mask[i] = static_cast<LpIndex>(index_scratch_[i]);
    status = returnFromHighs(hs);
  }
  if (engine && (status == LpReturn::kError || numRows() != m0 - deleted ||
                 !pinDeleteRows(pin_row_del_))) {
    ++pin_stats_.row_event_drops;
    notePinStructuralDrop(&PinNodeStats::drops_row_delete);
    dropPinState();
  }
  return status;
}

// ---- M9 row events on the engine (Addendum G) ------------------------------
// Default on; HBS_PIN_ROW_EVENTS=0 restores the drop (reseed at the next
// tree solve).  The workspace's model, the live owner's state (in place)
// and the edit log follow the event; snapshots keep their row set and are
// reconciled at activation; a pending engine (a basis to install) is
// abandoned first (its statuses go to the native basis, which HiGHS then
// extends / shrinks itself).

bool HighsLpBackend::pinRowEventReady() const {
  static const bool on = [] {
    const char* e = std::getenv("HBS_PIN_ROW_EVENTS");
    return e == nullptr || std::atoi(e) != 0;
  }();
  return on && pin_enabled_ && pinSparse() && pin_ws_ && pin_ws_->ds.loaded() &&
         pin_ws_->ds.numRow() == numRows() && pin_ws_->ds.numCol() == numCols();
}

void HighsLpBackend::pinPrepareRowEvent() {
  invalidatePinResult();
  if (pin_ && pin_->isSparse() && pin_->sparse()->kind() == pinlp::PinEngine::kPending) abandonPin();
  // The cleanup lane runs on its own model (dropped as before).
  dropCleanLane();
}

bool HighsLpBackend::pinAppendRows(LpIndex num, const double* lower, const double* upper,
                                   LpIndex num_nz, const LpIndex* start, const LpIndex* index,
                                   const double* value) {
  pinlp::DualSimplex& ds = pin_ws_->ds;
  // Row-wise with an end entry; entries HiGHS drops as small are dropped.
  const double small = highs_.getOptions().small_matrix_value;
  std::vector<LpIndex> st(size_t(num) + 1, 0), idx;
  std::vector<double> val;
  idx.reserve(size_t(num_nz));
  val.reserve(size_t(num_nz));
  for (LpIndex a = 0; a < num; ++a) {
    const LpIndex end = a + 1 < num ? start[a + 1] : num_nz;
    for (LpIndex q = start[a]; q < end; ++q)
      if (std::fabs(value[q]) > small) {
        idx.push_back(index[q]);
        val.push_back(value[q]);
      }
    st[size_t(a) + 1] = LpIndex(idx.size());
  }
  if (!ds.appendRows(int(num), lower, upper, st.data(), idx.data(), val.data())) return false;
  if (ds.numRow() != numRows()) return false;
  if (pin_ws_->owner) pin_ws_->owner->noteRowEvent();
  ++pin_stats_.row_append_batches;
  pin_stats_.rows_appended += num;
  return true;
}

bool HighsLpBackend::pinDeleteRows(const std::vector<uint8_t>& del) {
  pinlp::DualSimplex& ds = pin_ws_->ds;
  const bool ok = ds.deleteRows(del.data());
  if (ds.numRow() != numRows() || !ok) return false;
  if (pin_ws_->owner) pin_ws_->owner->noteRowEvent();
  // Edit log: row indices shift (the current epoch's set is remapped; the
  // history of older epochs is no longer covered: their restores diff).
  {
    std::vector<LpIndex> newIndex(del.size());
    LpIndex next = 0;
    for (size_t i = 0; i < del.size(); ++i) newIndex[i] = del[i] ? -1 : next++;
    std::vector<LpIndex>& dirty = pin_dirty_[1];
    std::vector<uint8_t>& mark = pin_dirty_mark_[1];
    for (LpIndex i : dirty)
      if (size_t(i) < mark.size()) mark[size_t(i)] = 0;
    size_t k = 0;
    for (LpIndex i : dirty)
      if (size_t(i) < newIndex.size() && newIndex[size_t(i)] >= 0) dirty[k++] = newIndex[size_t(i)];
    dirty.resize(k);
    mark.assign(size_t(numRows()), 0);
    for (LpIndex i : dirty) mark[size_t(i)] = 1;
    pin_ws_->editHistory.reset(pin_log_epoch_);
  }
  int64_t count = 0;
  for (uint8_t d : del) count += d != 0;
  ++pin_stats_.row_delete_batches;
  pin_stats_.rows_deleted += count;
  return true;
}

LpReturn HighsLpBackend::deleteColsRange(LpIndex from, LpIndex to) {
  dropPinState();
  dropEmulatedIterate();
  const LpReturn status =
      returnFromHighs(highs_.deleteCols(HighsInt{from}, HighsInt{to}));
  if (num_crossed_ > 0) recountCrossed();
  return status;
}

LpReturn HighsLpBackend::deleteColsMask(LpIndex* mask) {
  dropPinState();
  dropEmulatedIterate();
  struct Recount {
    HighsLpBackend& self;
    ~Recount() {
      if (self.num_crossed_ > 0) self.recountCrossed();
    }
  } recount{*this};
  if (!convert_index_)
    return returnFromHighs(
        highs_.deleteCols(reinterpret_cast<HighsInt*>(mask)));
  const LpIndex num = numCols();
  lp_iface_highs::convertVector(std::vector<LpIndex>(mask, mask + num), index_scratch_);
  const HighsStatus status = highs_.deleteCols(index_scratch_.data());
  for (LpIndex j = 0; j < num; j++)
    mask[j] = static_cast<LpIndex>(index_scratch_[j]);
  return returnFromHighs(status);
}

// ---- Basis --------------------------------------------------------------------

LpReturn HighsLpBackend::getBasis(LpBasis& basis) const {
  if (clean_current_ && clean_ds_ && clean_ds_->hasState()) {
    clean_ds_->getBasis(basis);
    return LpReturn::kOk;
  }
  if (pin_) {
    ++pin_trace_.get_basis; pin_->getBasis(basis);
    if (pin_check_ && pin_->isSparse()) {
      pin_check_->sync(pin_ws_->ds.generation());
      const pinlp::PinEngine* e = pin_->sparse();
      if (pin_check_->level >= 3 && !pin_check_->handed.count(e->serial()))
        std::fprintf(stderr, "PIN_HANDOUT serial=%llu gen=%llu hash=%016llx kind=%d status=%d obj=%.10g seq=%lld\n",
                     (unsigned long long)e->serial(), (unsigned long long)e->generation(),
                     (unsigned long long)pinCheckStatusHash(basis), int(e->kind()), int(e->lastStatus()),
                     e->objective(), (long long)pin_check_->restore_seq);
      pinCheckHandout();
    }
    rememberPin();
  } else {
    fromHighsBasis(highs_.getBasis(), basis);
    if (pin_check_ && pin_check_->level >= 3) {
      const uint64_t h = pinCheckStatusHash(basis);
      if (pin_check_->native_seen.insert(h).second)
        std::fprintf(stderr, "PIN_HANDOUT native hash=%016llx obj=%.10g seq=%lld\n", (unsigned long long)h,
                     highs_.getInfo().objective_function_value, (long long)pin_check_->restore_seq);
    }
  }
  return LpReturn::kOk;
}

LpReturn HighsLpBackend::setBasis(const LpBasis& basis) {
  if (pin_check_ && pin_check_->level >= 3 && basis.valid)
    pin_check_->restore_hash = pinCheckStatusHash(basis);
  clean_need_cold_ = true;
  clean_current_ = false;
  if (pin_enabled_ && pinSparse() && pin_ws_ && basis.valid &&
      basis.col_status.size()==size_t(numCols()) && basis.row_status.size()==size_t(numRows())) {
    // Spec C1: tag -> checkpoint, then the status hash, else a cold start.
    // A restore far back (an old checkpoint, or a cold start) is the tree
    // reinstalling a plunge start; the next record starts the next plunge.
    pin_plunge_next_=false;
    const bool tagged = basis.payload_backend==LpBackendKind::kHiGHS &&
        basis.payload_tags[0]<=-2 &&
        basis.payload_tags[1]==static_cast<int64_t>(pin_ws_->ds.generation());
    const uint64_t serial = tagged ? static_cast<uint64_t>(-2-basis.payload_tags[0]) : 0;
    if (pin_trace_.level && !tagged && basis.payload_backend==LpBackendKind::kHiGHS &&
        basis.payload_tags[0]<=-2) ++pin_trace_.stale_generation;
    if (tagged && pin_ && pin_->isSparse() && pin_->sparse()->serial()==serial) {
      if (pin_trace_.level) tracePinLookup(true,serial,0);
      pin_last_lookup_=1; pin_last_lookup_age_=0; invalidatePinResult(); ++pin_stats_.sparse_hit_self; return LpReturn::kOk;
    }
    if (tagged) {
      for (size_t i=pin_cache_.size();i>0;--i) {
        if (pin_cache_[i-1].state->isSparse() && pin_cache_[i-1].state->sparse()->serial()==serial) {
          pin_=pin_cache_[i-1].state; invalidatePinResult();
          pin_->sparse()->invalidateExports();
          pin_plunge_next_=pin_records_-pin_cache_[i-1].record>kPinCacheFar;
          pin_last_lookup_=2; pin_last_lookup_age_=pin_records_-pin_cache_[i-1].record;
          pinCacheHit(i-1);
          if (pin_trace_.level) { tracePinLookup(true,serial,1); pin_trace_.touch(serial); }
          ++pin_stats_.sparse_hit_tag; ++pin_stats_.cache_hits; return LpReturn::kOk;
        }
      }
    }
    if (pin_ && pin_->isSparse() && pin_->sameBasis(basis)) {
      if (pin_trace_.level) tracePinLookup(tagged,serial,2);
      pin_last_lookup_=3; pin_last_lookup_age_=0; invalidatePinResult(); ++pin_stats_.sparse_hit_same; return LpReturn::kOk;
    }
    uint64_t hash=1469598103934665603ULL;
    for (auto status:basis.col_status) { hash^=static_cast<unsigned>(status)+1; hash*=1099511628211ULL; }
    for (auto status:basis.row_status) { hash^=static_cast<unsigned>(status)+1; hash*=1099511628211ULL; }
    for (size_t i=pin_cache_.size();i>0;--i) {
      const auto& state=pin_cache_[i-1].state;
      if (state->isSparse() && state->basisHash()==hash && state->sameBasis(basis)) {
        pin_=state; invalidatePinResult();
        pin_->sparse()->invalidateExports();
        pin_plunge_next_=pin_records_-pin_cache_[i-1].record>kPinCacheFar;
        pin_last_lookup_=4; pin_last_lookup_age_=pin_records_-pin_cache_[i-1].record;
        pinCacheHit(i-1);
        if (pin_trace_.level) { tracePinLookup(tagged,serial,3); pin_trace_.touch(pin_->sparse()->serial()); }
        ++pin_stats_.sparse_hit_hash; ++pin_stats_.cache_hits; return LpReturn::kOk;
      }
    }
    // Miss: install with a cold start at the next solve.  The native basis
    // follows on abandonPin (which syncs from the engine's statuses).
    pin_=std::make_shared<PinNodeEngine>(
        std::unique_ptr<pinlp::PinEngine>(new pinlp::PinEngine(pin_ws_, basis)));
    // Its ancestry is the requested checkpoint's (kept in pin_parent_).
    if (tagged) pin_->sparse()->anchor=serial;
    pin_plunge_next_=true;
    invalidatePinResult();
    if (pin_trace_.level) tracePinLookup(tagged,serial,4);
    pin_last_lookup_=5; pin_last_lookup_age_=-1;
    ++pin_stats_.sparse_cold_restores; ++pin_stats_.cache_misses;
    return LpReturn::kOk;
  }
  if (pin_ && pin_->sameBasis(basis)) { invalidatePinResult(); return LpReturn::kOk; }
  if (pin_enabled_ && basis.valid) {
    rememberPin();
    uint64_t hash=1469598103934665603ULL;
    for (auto status:basis.col_status) { hash^=static_cast<unsigned>(status)+1; hash*=1099511628211ULL; }
    for (auto status:basis.row_status) { hash^=static_cast<unsigned>(status)+1; hash*=1099511628211ULL; }
    for (size_t i=pin_cache_.size();i>0;--i) {
      if (pin_cache_[i-1].hash==hash && pin_cache_[i-1].state->sameBasis(basis) &&
          pin_cache_[i-1].state->factorsUsable()) {
        pin_=pin_cache_[i-1].state; invalidatePinResult();
        const auto entry=pin_cache_[i-1]; pin_cache_.erase(pin_cache_.begin()+i-1); pin_cache_.push_back(entry);
        ++pin_stats_.cache_hits; return LpReturn::kOk;
      }
    }
    ++pin_stats_.cache_misses;
  }
  abandonPin();
  if (pin_check_) pin_check_->native_restore = true;
  // A member scratch keeps its capacity, so installing a stored basis (once
  // per backtrack) allocates nothing; Highs::setBasis copies it in.
  toHighsBasis(basis, basis_scratch_);
  return returnFromHighs(highs_.setBasis(basis_scratch_));
}

bool HighsLpBackend::basisValid() const { return pin_ || highs_.getBasis().valid; }

LpBasisStatus HighsLpBackend::colBasisStatus(LpIndex col) const {
  return pin_ ? pin_->colStatus(col) : static_cast<LpBasisStatus>(highs_.getBasis().col_status[col]);
}

LpBasisStatus HighsLpBackend::rowBasisStatus(LpIndex row) const {
  return pin_ ? pin_->rowStatus(row) : static_cast<LpBasisStatus>(highs_.getBasis().row_status[row]);
}

LpReturn HighsLpBackend::clearSolverState() {
  dropPinState();
  return returnFromHighs(highs_.clearSolver());
}

// ---- Solve ----------------------------------------------------------------------

LpReturn HighsLpBackend::applyRequest(const LpSolveRequest& request,
                                      SavedOptions& saved) {
  const HighsOptions& options = highs_.getOptions();
  HighsStatus status = HighsStatus::kOk;
  saved.time_limit_set = false;
  saved.objective_bound_set = false;
  saved.simplex_iteration_limit_set = false;
  saved.ipm_iteration_limit_set = false;
  saved.simplex_strategy_set = false;
  saved.solver_set = false;
  saved.presolve_set = false;
  saved.run_crossover_set = false;

  if (request.time_limit < kLpInf) {
    saved.time_limit = options.time_limit;
    saved.time_limit_set = true;
    // Never negative: IPX and HiPO read a negative limit as "none".
    highs_.setTimeLimitFast(
        std::max(highs_.getRunTime() + request.time_limit, 0.0));
  }
  if (request.objective_cutoff < kLpInf) {
    saved.objective_bound = options.objective_bound;
    saved.objective_bound_set = true;
    highs_.setObjectiveBoundFast(request.objective_cutoff);
  }
  if (request.iteration_limit < kLpCountInf) {
    saved.simplex_iteration_limit = options.simplex_iteration_limit;
    saved.simplex_iteration_limit_set = true;
    status = worseStatus(
        status, highs_.setOptionValue("simplex_iteration_limit",
                                      lp_iface_highs::countToHighs(request.iteration_limit)));
  }
  if (request.ipm_iteration_limit < kLpCountInf) {
    saved.ipm_iteration_limit = options.ipm_iteration_limit;
    saved.ipm_iteration_limit_set = true;
    status = worseStatus(
        status,
        highs_.setOptionValue("ipm_iteration_limit",
                              lp_iface_highs::countToHighs(request.ipm_iteration_limit)));
  }
  if (request.presolve != LpToggle::kDefault) {
    saved.presolve = options.presolve;
    saved.presolve_set = true;
    status = worseStatus(
        status,
        highs_.setOptionValue("presolve", lp_iface_highs::toggleString(request.presolve)));
  }
  if (request.crossover != LpToggle::kDefault) {
    saved.run_crossover = options.run_crossover;
    saved.run_crossover_set = true;
    status = worseStatus(
        status, highs_.setOptionValue("run_crossover",
                                      lp_iface_highs::toggleString(request.crossover)));
  }
  if (request.method != LpMethod::kDefault) {
    saved.solver = options.solver;
    saved.solver_set = true;
    switch (request.method) {
      case LpMethod::kDefault:
        break;
      case LpMethod::kDualSimplex:
      case LpMethod::kPrimalSimplex: {
        highs_.setSolverFast(kSimplexString);
        const HighsInt strategy = request.method == LpMethod::kDualSimplex
                                      ? kSimplexStrategyDual
                                      : kSimplexStrategyPrimal;
        // Only an actual change is written (and restored): setOptionValue
        // is a linear option-name scan, and a node LP passes its method on
        // every re-solve.
        if (options.simplex_strategy != strategy) {
          saved.simplex_strategy = options.simplex_strategy;
          saved.simplex_strategy_set = true;
          status = worseStatus(
              status, highs_.setOptionValue("simplex_strategy", strategy));
        }
        break;
      }
      case LpMethod::kBarrier:
        highs_.setSolverFast(config_.barrier_solver);
        break;
      case LpMethod::kFirstOrder:
        highs_.setSolverFast(kPdlpString);
        break;
    }
  }
  // Thread policy: applied at solve time, not restored (the next solve sets
  // it again; mip/HighsAuxiliarySolve.h).  Only an actual change is written:
  // setOptionValue is a linear option-name scan, and the λ-cleanup and DVS
  // LPs pass this policy on every one of their many tiny re-solves.
  if (settings_.threads == LpThreads::kSerial) {
    const HighsInt threads = auxiliarySolveThreads();
    if (options.threads != threads)
      status =
          worseStatus(status, highs_.setOptionValue("threads", threads));
    if (options.parallel != kHighsOffString)
      status = worseStatus(status,
                           highs_.setOptionValue("parallel", kHighsOffString));
  } else if (settings_.threads == LpThreads::kFixed) {
    if (options.threads != HighsInt{settings_.num_threads})
      status = worseStatus(
          status,
          highs_.setOptionValue("threads", HighsInt{settings_.num_threads}));
  }
  return returnFromHighs(status);
}

void HighsLpBackend::restoreRequest(const SavedOptions& saved) {
  if (saved.time_limit_set) highs_.setTimeLimitFast(saved.time_limit);
  if (saved.objective_bound_set)
    highs_.setObjectiveBoundFast(saved.objective_bound);
  if (saved.simplex_iteration_limit_set)
    highs_.setOptionValue("simplex_iteration_limit",
                          saved.simplex_iteration_limit);
  if (saved.ipm_iteration_limit_set)
    highs_.setOptionValue("ipm_iteration_limit", saved.ipm_iteration_limit);
  if (saved.presolve_set) highs_.setOptionValue("presolve", saved.presolve);
  if (saved.run_crossover_set)
    highs_.setOptionValue("run_crossover", saved.run_crossover);
  if (saved.simplex_strategy_set)
    highs_.setOptionValue("simplex_strategy", saved.simplex_strategy);
  if (saved.solver_set) highs_.setSolverFast(saved.solver);
}

void HighsLpBackend::armCallback(const LpSolveRequest& request,
                                 double native_work_stop) {
  work_stop_ = native_work_stop;
  interrupt_ = request.interrupt;
  work_stop_fired_ = false;
  interrupt_fired_ = false;
  const bool needed =
      native_work_stop < kLpInf || interrupt_ != nullptr || bool(chain_);
  if (!needed) {
    disarmCallback();
    return;
  }
  if (!callback_installed_) {
    HighsLpBackend* self = this;
    highs_.setCallback(
        [self](int callback_type, const std::string& message,
               const HighsCallbackOutput* data_out,
               HighsCallbackInput* data_in, void* user_data) {
          const bool fired =
              callback_type == kCallbackSimplexInterrupt &&
              self->nativeEffort() > self->work_stop_;
          const bool flag =
              self->interrupt_ != nullptr &&
              self->interrupt_->load(std::memory_order_relaxed);
          const bool ours = fired || flag;
          if (flag) {
            self->interrupt_fired_ = true;
          } else if (fired && !self->interrupt_fired_) {
            self->work_stop_fired_ = true;
          }
          data_in->user_interrupt = ours;
          if (self->chain_) {
            self->chain_(callback_type, message, data_out, data_in,
                         self->chain_data_);
            if (data_in->user_interrupt && !ours)
              self->interrupt_fired_ = true;
            data_in->user_interrupt = data_in->user_interrupt || ours;
          }
          (void)user_data;
        },
        nullptr);
    callback_installed_ = true;
  }
  highs_.startCallback(kCallbackSimplexInterrupt);
  // The IPM interrupt point serves the flag and the chain; the work stop is
  // simplex-only (IPM counts no ticks).
  if (interrupt_ != nullptr || bool(chain_))
    highs_.startCallback(kCallbackIpmInterrupt);
  else
    highs_.stopCallback(kCallbackIpmInterrupt);
  callback_started_ = true;
}

void HighsLpBackend::disarmCallback() {
  if (!callback_started_) return;
  highs_.stopCallback(kCallbackSimplexInterrupt);
  highs_.stopCallback(kCallbackIpmInterrupt);
  callback_started_ = false;
}

void HighsLpBackend::fillResult(HighsStatus call_status,
                                LpSolveResult& result) const {
  const HighsModelStatus model_status = highs_.getModelStatus();
  const HighsInfo& info = highs_.getInfo();
  result.call_status = returnFromHighs(call_status);
  result.native_status = static_cast<int>(model_status);
  result.status = statusFromHighs(model_status);
  if (model_status == HighsModelStatus::kModelEmpty) {
    // No columns, so every row activity is 0: infeasible iff some row's
    // bounds exclude 0 (beyond the primal feasibility tolerance).
    const HighsLp& lp = highs_.getLp();
    const double tol = highs_.getOptions().primal_feasibility_tolerance;
    result.status = LpStatus::kOptimal;
    for (HighsInt i = 0; i < lp.num_row_; i++)
      if (lp.row_lower_[i] > tol || lp.row_upper_[i] < -tol) {
        result.status = LpStatus::kInfeasible;
        break;
      }
  }
  if (model_status == HighsModelStatus::kInterrupt && work_stop_fired_ &&
      !interrupt_fired_)
    result.status = LpStatus::kWorkLimit;
  result.objective = info.objective_function_value;
  // An LP without columns: its objective is the offset (HiGHS invalidates
  // its info and reports 0).
  if (model_status == HighsModelStatus::kModelEmpty)
    result.objective = highs_.getLp().offset_;
  result.primal_status = lp_iface_highs::solutionStatusFromHighs(info.primal_solution_status);
  result.dual_status = lp_iface_highs::solutionStatusFromHighs(info.dual_solution_status);
  result.basis_valid = info.basis_validity == kBasisValidityValid;
  // HiGHS reports an unknown measure as kHighsIllegalInfeasibilityMeasure,
  // which is +infinity: the neutral kLpInf (asserted at construction).
  result.max_primal_infeasibility = info.max_primal_infeasibility;
  result.max_dual_infeasibility = info.max_dual_infeasibility;
  result.simplex_iterations = info.simplex_iteration_count+native_pin_iterations_;
  result.ipm_iterations = info.ipm_iteration_count;
  result.crossover_iterations = info.crossover_iteration_count;
  if (call_status == HighsStatus::kError) {
    // run() can fail before solving (a kFixed thread mismatch), leaving the
    // previous solve's model status and info in place: report none of it.
    // native_status keeps the raw model status for diagnostics.
    result.status = LpStatus::kError;
    result.objective = kLpInf;
    result.primal_status = LpSolutionStatus::kNone;
    result.dual_status = LpSolutionStatus::kNone;
    result.max_primal_infeasibility = kLpInf;
    result.max_dual_infeasibility = kLpInf;
    result.simplex_iterations = -1;
    result.ipm_iterations = -1;
    result.crossover_iterations = -1;
  }
}

LpReturn HighsLpBackend::solveNative(const LpSolveRequest& request,
                                     double native_work_stop,
                                     LpSolveResult& result) {
  // Refusals come first, so a refused request has no side effect at all
  // (not even the kCold clear).
  bool refuse = request.objective_cutoff < kLpInf &&
                highs_.getLp().sense_ == ObjSense::kMaximize;
  uint32_t needed = 0;
  if (request.method == LpMethod::kPrimalSimplex)
    needed = kLpCapabilityPrimalSimplex;
  else if (request.method == LpMethod::kBarrier)
    needed = kLpCapabilityBarrier;
  else if (request.method == LpMethod::kFirstOrder)
    needed = kLpCapabilityFirstOrder;
  if (request.crossover != LpToggle::kDefault)
    needed |= kLpCapabilityCrossover;
  if ((capabilities() & needed) != needed) refuse = true;
  if (refuse) {
    result.status = LpStatus::kError;
    result.call_status = LpReturn::kError;
    result.native_status = -1;
    return LpReturn::kError;
  }

  // HBS_PIN_DERIVE_CHECK: native pair-tree iterations by start kind.
  struct NativeCheckScope {
    PinDeriveCheck* c; const LpSolveResult& r;
    ~NativeCheckScope() {
      if (!c) return;
      const int k = c->native_restore ? 1 : 0;
      c->native_restore = false;
      if (k && c->level >= 3)
        std::fprintf(stderr, "PIN_RESTORE seq=%lld hash=%016llx it=%lld obj=%.10g\n", (long long)c->restore_seq++,
                     (unsigned long long)c->restore_hash, (long long)r.simplex_iterations, r.objective);
      ++c->nsolves[k]; c->niters[k] += std::max<LpCount>(0, r.simplex_iterations);
      if (r.simplex_iterations >= 64) ++c->nbig[k];
      if (r.status == LpStatus::kObjectiveCutoff) {
        ++c->ncut[k];
        c->ncutiters[k] += std::max<LpCount>(0, r.simplex_iterations);
      }
    }
  } native_check{pin_check_ && !pin_enabled_ && (request.hints & kLpHintBilevelPairTree) &&
                 request.start == LpStart::kWarm ? pin_check_.get() : nullptr, result};
  const auto whole_start=std::chrono::steady_clock::now();
  // HBS_LP_SLOW_LOG=S (diagnostic, R25): one stderr line per solve taking
  // more than S seconds (hints, time limit handed in, outcome, which lane
  // answered, method / IPM / crossover iterations); HBS_LP_SLOW_BT adds the
  // caller's backtrace.
  static const double slow_log = [] {
    const char* e = std::getenv("HBS_LP_SLOW_LOG");
    return e ? std::atof(e) : -1.0;
  }();
  struct SlowScope {
    const LpSolveRequest& q; const LpSolveResult& r; const int64_t& acc; const int64_t& cl;
    std::chrono::steady_clock::time_point t0; int64_t acc0, clean0;
    ~SlowScope() {
      if (slow_log < 0) return;
      const double w = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      if (w <= slow_log) return;
      std::fprintf(stderr, "LPSLOW s=%.3f hints=0x%x tlim=%.3f ilim=%lld status=%d it=%lld engine=%d clean=%d\n",
                   w, unsigned(q.hints), q.time_limit, (long long)q.iteration_limit, int(r.status),
                   (long long)r.simplex_iterations, int(acc - acc0), int(cl - clean0));
      std::fprintf(stderr, "LPSLOW+ method=%d ipm=%lld xo=%lld start=%d presolve=%d\n", int(q.method),
                   (long long)r.ipm_iterations, (long long)r.crossover_iterations, int(q.start), int(q.presolve));
      static const bool bt_on = std::getenv("HBS_LP_SLOW_BT") != nullptr;
      if (bt_on) {
        void* bt[24];
        const int nb = backtrace(bt, 24);
        backtrace_symbols_fd(bt, nb, 2);
      }
    }
  } slow_scope{request, result, pin_stats_.accepted, clean_stats_.answered, whole_start,
                         pin_stats_.accepted, clean_stats_.answered};
  // M8b: wall and iterations of strong-branching trials / dive solves.
  const int aux_class = (request.hints & kLpHintStrongTrial) ? 0
                      : (request.hints & kLpHintHeurDive) ? 1 : -1;
  struct AuxScope {
    PinNodeStats* s; int k; const LpSolveResult& r;
    std::chrono::steady_clock::time_point t0;
    ~AuxScope() {
      if (k < 0) return;
      ++s->aux_solves[k];
      s->aux_iterations[k] += std::max<LpCount>(0, r.simplex_iterations);
      s->aux_seconds[k] += std::chrono::duration<double>(
          std::chrono::steady_clock::now() - t0).count();
    }
  } aux_scope{&pin_stats_, aux_class, result, whole_start};
  native_pin_iterations_=0;
  const LpCount configured_iteration_limit=highs_.getOptions().simplex_iteration_limit>=kHighsIInf ?
      kLpCountInf : static_cast<LpCount>(highs_.getOptions().simplex_iteration_limit);
  const LpCount effective_iteration_limit=request.iteration_limit<kLpCountInf ?
      request.iteration_limit : configured_iteration_limit;
  bool clean_declined = false;
  if (clean_enabled_ && (request.hints & kLpHintBilevelCleanup)) {
    clean_current_ = false;
    ++clean_stats_.solves;
    if (!cleanLaneShaped(request, effective_iteration_limit)) {
      ++clean_stats_.not_shaped;
      clean_need_cold_ = true;
    } else if (solveCleanLane(request, native_work_stop, effective_iteration_limit, result)) {
      result.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-whole_start).count();
      result.route = LpSolveRoute::kSpecialised;
      return LpReturn::kOk;
    } else {
      ++clean_stats_.fallbacks;
      clean_declined = true;
    }
  }
  const bool clean_fallback = clean_enabled_ && (request.hints & kLpHintBilevelCleanup);
  LpCount attempted_pin_pivots=0;
  bool sparse_declined = false, packed_declined = false;
  bool pin_shape = pin_enabled_ && !node_lp_trace_ &&
      (request.hints & (kLpHintBilevelPairTree | kLpHintMipTreeNode | kLpHintRootResolve |
                        kLpHintComplProbe)) &&
      request.start == LpStart::kWarm && num_crossed_ == 0 &&
      effectiveMethod(request.method) == LpMethod::kDualSimplex &&
      request.presolve != LpToggle::kOn && !chain_ &&
      ((request.work_limit == kLpInf && request.work_deadline == kLpInf) ||
       (pin_work_cap_ && pinSparse() && native_work_stop < kLpInf)) &&
      effective_iteration_limit>0 &&
      (request.time_limit < kLpInf || highs_.getOptions().time_limit == kHighsInf) &&
      request.time_limit > 0 &&
      (!request.interrupt || !request.interrupt->load(std::memory_order_relaxed));
  // R12 diagnostic (HBS_PIN_TREE_ROUTE=0): pair-tree node solves stay
  // native while root re-solves and probe re-solves keep the engine route
  // (separates the root the probe route builds from the tree engine).
  static const bool tree_route = [] {
    const char* e = std::getenv("HBS_PIN_TREE_ROUTE");
    return e == nullptr || std::atoi(e) != 0;
  }();
  if (!tree_route && pin_shape && (request.hints & kLpHintBilevelPairTree) &&
      !(request.hints & (kLpHintRootResolve | kLpHintComplProbe)))
    pin_shape = false;
  const bool mip_node = pin_shape && (request.hints & kLpHintMipTreeNode);
  // M10: a root re-solve without the pair-tree hint is a MIP-model root
  // (MIP-node workspace settings).
  const bool root_solve = (request.hints & kLpHintRootResolve) != 0;
  // M11: a complementarity probe re-solve (its own LP object); without the
  // pair-tree hint it runs with the MIP-node workspace settings, as M10's
  // root re-solves.
  const bool probe_solve = (request.hints & kLpHintComplProbe) != 0;
  const bool mip_workspace = mip_node ||
      (pin_shape && (root_solve || probe_solve) &&
       !(request.hints & kLpHintBilevelPairTree));
  struct RootScope {
    PinNodeStats* s; bool on; bool accepted;
    std::chrono::steady_clock::time_point t0;
    ~RootScope() {
      if (!on) return;
      const double w = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      if (accepted) s->root_engine_seconds += w; else s->root_native_seconds += w;
    }
  } root_scope{&pin_stats_, root_solve, false, whole_start};
  struct ProbeScope {
    PinNodeStats* s; bool on; bool accepted;
    std::chrono::steady_clock::time_point t0;
    ~ProbeScope() {
      if (!on) return;
      const double w = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
      if (accepted) s->probe_engine_seconds += w; else s->probe_native_seconds += w;
    }
  } probe_scope{&pin_stats_, probe_solve, false, whole_start};
  if (probe_solve) {
    ++pin_stats_.probe_solves;
    if (pin_shape) ++pin_stats_.probe_shaped;
  }
  if (root_solve) {
    ++pin_stats_.root_solves;
    if (pin_shape) ++pin_stats_.root_shaped;
  }
  if (mip_node) ++pin_stats_.mip_attempts;
  if (mip_workspace) {
    // The routing of a backend does not change (a relaxation is either a
    // pair tree or a MIP tree); a workspace built before the first MIP-node
    // request is rebuilt with the MIP-node settings.
    if (!pin_mip_lp_) {
      pin_mip_lp_ = true;
      if (pin_ws_) dropNodePinState();
    }
  }
  if (pin_shape && pinSparse()) {
    pin_seen_node_=true;
    ++pin_stats_.attempts;
    if (aux_class >= 0) ++pin_stats_.aux_shaped[aux_class];
    if(effective_iteration_limit<kLpCountInf) ++pin_stats_.finite_iteration_attempts;
    const int64_t native_starts_before = pin_stats_.sparse_native_starts;
    // R27 (HBS_PIN_WORK_CAP): the remaining work as an iteration cap at the
    // engine's mean charge per iteration on this backend (before any
    // sample: one tick per row and column).  No budget left: native.
    LpCount pin_limit = effective_iteration_limit;
    LpCount work_cap = kLpCountInf;
    bool work_native = false;
    if (native_work_stop < kLpInf) {
      ++pin_stats_.work_capped;
      const double remaining = native_work_stop - nativeEffort();
      const double rate = pin_work_cap_iters_ > 0 ? pin_work_cap_ticks_ / pin_work_cap_iters_
                                                  : double(numRows() + numCols());
      const double cap = remaining > 0 && rate > 0 ? std::floor(remaining / rate) : 0.0;
      // The first work-capped solves stay native until this backend has a
      // native sample of kWorkCapSample warm iterations: the reference rate
      // the engine is charged against (a root's cold rate overstates it
      // several-fold).
      if (cap < 1.0 || native_iteration_sum_ < kWorkCapSample) work_native = true;
      else if (cap < double(pin_limit)) pin_limit = work_cap = LpCount(cap);
    }
    const double effort_before = pin_effort_;
    pin_charge_work_capped_ = native_work_stop < kLpInf;
    bool sparse_ok = !work_native && solveSparsePin(request, pin_limit, whole_start,
                                                     result, attempted_pin_pivots);
    pin_charge_work_capped_ = false;
    if (sparse_ok && native_work_stop < kLpInf && result.simplex_iterations > 0) {
      pin_work_cap_ticks_ += pin_effort_ - effort_before;
      pin_work_cap_iters_ += double(result.simplex_iterations);
    }
    if (sparse_ok && work_cap < kLpCountInf && result.status == LpStatus::kIterationLimit &&
        result.simplex_iterations >= work_cap) {
      // Stopped by the derived cap, not by the caller's limit: native
      // finishes under the request's work stop.
      ++pin_stats_.work_cap_declines;
      --pin_stats_.accepted;
      pin_current_ = false;
      attempted_pin_pivots = result.simplex_iterations;
      sparse_ok = false;
    }
    if (work_native) ++pin_stats_.work_cap_native;
    if (root_solve) {
      pin_stats_.root_native_starts += pin_stats_.sparse_native_starts - native_starts_before;
      if (sparse_ok) {
        root_scope.accepted = true;
        ++pin_stats_.root_accepted;
        pin_stats_.root_iterations += std::max<LpCount>(0, result.simplex_iterations);
      } else {
        ++pin_stats_.root_declined;
      }
    }
    if (probe_solve) {
      pin_stats_.probe_native_starts += pin_stats_.sparse_native_starts - native_starts_before;
      if (sparse_ok) {
        probe_scope.accepted = true;
        ++pin_stats_.probe_accepted;
        pin_stats_.probe_iterations += std::max<LpCount>(0, result.simplex_iterations);
        const int k = result.status == LpStatus::kOptimal ? 0
                    : result.status == LpStatus::kObjectiveCutoff ? 1
                    : result.status == LpStatus::kInfeasible ? 2
                    : (result.status == LpStatus::kIterationLimit ||
                       result.status == LpStatus::kTimeLimit) ? 3 : 4;
        ++pin_stats_.probe_status[k];
      } else {
        ++pin_stats_.probe_declined;
      }
    }
    if (sparse_ok) {
      result.route = LpSolveRoute::kSpecialised;
      if (aux_class >= 0) {
        ++pin_stats_.aux_accepted[aux_class];
        pin_stats_.aux_engine_seconds[aux_class] += std::chrono::duration<double>(
            std::chrono::steady_clock::now() - whole_start).count();
      }
      if (mip_node) {
        ++pin_stats_.mip_accepted;
        pin_stats_.mip_engine_seconds += std::chrono::duration<double>(
            std::chrono::steady_clock::now() - whole_start).count();
      }
      return LpReturn::kOk;
    }
    if (!pin_) ++pin_stats_.decline_reason[PinNodeLp::kNumDeclines];
    ++pin_stats_.declined;
    if (aux_class >= 0) ++pin_stats_.aux_declined[aux_class];
    sparse_declined = true;
  } else if (pin_shape) {
    pin_seen_node_=true;
    ++pin_stats_.attempts;
    if(effective_iteration_limit<kLpCountInf) ++pin_stats_.finite_iteration_attempts;
    if (!pin_) seedPin(request.time_limit, request.interrupt);
    if (pin_) {
      makePinUnique();
      const auto start=std::chrono::steady_clock::now();
      const auto reused=pin_->certificateReuses(), checked=pin_->fullVerifications();
      const auto refactors=pin_->factorizations();
      const auto devex_resets=pin_->devexResets();
      const auto price_nnz=pin_->pricedRowNonzeros(), price_positions=pin_->pricedRowPositions();
      const auto price_entries=pin_->pricedTileEntries(), price_full=pin_->pricedFullEntries();
      const auto price_csr=pin_->pricedCsrEntries(), price_dense=pin_->pricedDenseEntries();
      const auto price_candidate=pin_->pricedCandidateCsrEntries();
      const auto price_csr_calls=pin_->csrPricingCalls(), price_dense_calls=pin_->densePricingCalls();
      const LpCount anchor_before[2][7]={
        {pin_->anchorProductInputNonzeros(false),pin_->anchorProductInputPositions(false),pin_->anchorProductCandidateEntries(false),pin_->anchorProductEntries(false),pin_->anchorProductFullEntries(false),pin_->anchorProductSparseCalls(false),pin_->anchorProductDenseCalls(false)},
        {pin_->anchorProductInputNonzeros(true),pin_->anchorProductInputPositions(true),pin_->anchorProductCandidateEntries(true),pin_->anchorProductEntries(true),pin_->anchorProductFullEntries(true),pin_->anchorProductSparseCalls(true),pin_->anchorProductDenseCalls(true)}};
      const LpCount factor_before[4]={pin_->factorLowerNonzeros(),pin_->factorUpperNonzeros(),pin_->factorLowerPositions(),pin_->factorUpperPositions()};
      const bool revised=pin_->isRevised();
      const auto copied_bytes=pin_->tableauCopyBytes();
      const double copied_seconds=pin_->tableauCopySeconds();
      const double ops=pin_->operations(), verify=pin_->verificationSeconds();
      const LpCount pivots=pin_->pivots();
      const HighsLp& lp=highs_.getLp();
      LpSolveRequest repair_request=request;
      repair_request.iteration_limit=effective_iteration_limit;
      repair_request.time_limit=std::max(0.0,request.time_limit-
          std::chrono::duration<double>(std::chrono::steady_clock::now()-whole_start).count());
      bool ok=pin_->repair(lp.col_lower_.data(),lp.col_upper_.data(),
          lp.row_lower_.data(),lp.row_upper_.data(),repair_request,result);
      pin_effort_+=pin_->operations()-ops;
      pin_gate_effort_+=pin_->operations()-ops;
      const auto episode_pivots=pin_->pivots()-pivots;
      attempted_pin_pivots+=episode_pivots;
      if(revised) { pin_stats_.revised_pivots+=episode_pivots; pin_stats_.revised_refactors+=pin_->factorizations()-refactors; pin_stats_.revised_devex_resets+=pin_->devexResets()-devex_resets; if(ok) ++pin_stats_.revised_accepted; }
      pin_stats_.pivots+=episode_pivots;
      pin_stats_.priced_row_nonzeros+=pin_->pricedRowNonzeros()-price_nnz;
      pin_stats_.priced_row_positions+=pin_->pricedRowPositions()-price_positions;
      pin_stats_.priced_tile_entries+=pin_->pricedTileEntries()-price_entries;
      pin_stats_.priced_full_entries+=pin_->pricedFullEntries()-price_full;
      pin_stats_.priced_csr_entries+=pin_->pricedCsrEntries()-price_csr;
      pin_stats_.priced_dense_entries+=pin_->pricedDenseEntries()-price_dense;
      pin_stats_.priced_candidate_csr_entries+=pin_->pricedCandidateCsrEntries()-price_candidate;
      pin_stats_.csr_pricing_calls+=pin_->csrPricingCalls()-price_csr_calls;
      pin_stats_.dense_pricing_calls+=pin_->densePricingCalls()-price_dense_calls;
      for (int d=0;d<2;++d) {
        pin_stats_.anchor_input_nonzeros[d]+=pin_->anchorProductInputNonzeros(d==1)-anchor_before[d][0];
        pin_stats_.anchor_input_positions[d]+=pin_->anchorProductInputPositions(d==1)-anchor_before[d][1];
        pin_stats_.anchor_candidate_entries[d]+=pin_->anchorProductCandidateEntries(d==1)-anchor_before[d][2];
        pin_stats_.anchor_entries[d]+=pin_->anchorProductEntries(d==1)-anchor_before[d][3];
        pin_stats_.anchor_full_entries[d]+=pin_->anchorProductFullEntries(d==1)-anchor_before[d][4];
        pin_stats_.anchor_sparse_calls[d]+=pin_->anchorProductSparseCalls(d==1)-anchor_before[d][5];
        pin_stats_.anchor_dense_calls[d]+=pin_->anchorProductDenseCalls(d==1)-anchor_before[d][6];
      }
      pin_stats_.factor_lower_nonzeros+=pin_->factorLowerNonzeros()-factor_before[0];
      pin_stats_.factor_upper_nonzeros+=pin_->factorUpperNonzeros()-factor_before[1];
      pin_stats_.factor_lower_positions+=pin_->factorLowerPositions()-factor_before[2];
      pin_stats_.factor_upper_positions+=pin_->factorUpperPositions()-factor_before[3];
      pin_stats_.certificate_reuses+=pin_->certificateReuses()-reused;
      pin_stats_.full_verifications+=pin_->fullVerifications()-checked;
      pin_stats_.tableau_copy_bytes+=pin_->tableauCopyBytes()-copied_bytes;
      pin_stats_.tableau_copy_seconds+=pin_->tableauCopySeconds()-copied_seconds;
      if (ok) ++pin_stats_.accepted_pivots[episode_pivots==0 ? 0 : episode_pivots==1 ? 1 : episode_pivots<=4 ? 2 : episode_pivots<=16 ? 3 : 4];
      else ++pin_stats_.decline_reason[pin_->lastDecline()];
      pin_stats_.verify_seconds+=pin_->verificationSeconds()-verify;
      result.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
      pin_stats_.repair_seconds+=result.seconds;
      if (ok) {
        ++pin_stats_.accepted; pin_current_=true;
        result.native_status=static_cast<int>(HighsModelStatus::kOptimal);
        result.seconds=std::chrono::duration<double>(std::chrono::steady_clock::now()-whole_start).count();
        result.route=LpSolveRoute::kSpecialised;
        pin_result_=result; return LpReturn::kOk;
      }
    }
    if (!pin_) ++pin_stats_.decline_reason[PinNodeLp::kNumDeclines];
    ++pin_stats_.declined;
    packed_declined = true;
  }
  if (sparse_declined) {
    const double sync_before = pin_stats_.synchronize_seconds;
    abandonPin();
    pin_stats_.sparse_decline_sync_seconds += pin_stats_.synchronize_seconds - sync_before;
  } else {
    abandonPin();
  }

  // Restores the request's option overrides, stops the callback and drops
  // the pointer to the caller's flag on every exit, exceptions included.
  struct RequestScope {
    HighsLpBackend& self;
    SavedOptions saved;
    explicit RequestScope(HighsLpBackend& backend) : self(backend) {}
    ~RequestScope() {
      self.disarmCallback();
      self.restoreRequest(saved);
      self.interrupt_ = nullptr;
      self.work_stop_ = kLpInf;
    }
  } scope(*this);

  LpSolveRequest native_request=request;
  if(attempted_pin_pivots>0) native_request.iteration_limit=std::max<LpCount>(0,effective_iteration_limit-attempted_pin_pivots);
  if (native_request.time_limit<kLpInf) native_request.time_limit=std::max(0.0,
      native_request.time_limit-std::chrono::duration<double>(std::chrono::steady_clock::now()-whole_start).count());
  if (applyRequest(native_request, scope.saved) == LpReturn::kError) {
    result.status = LpStatus::kError;
    result.call_status = LpReturn::kError;
    result.native_status = -1;
    return LpReturn::kError;
  }
  // After the options are in, so a refused request leaves the basis alone.
  if (request.start == LpStart::kCold) highs_.clearSolver();
  armCallback(native_request, native_work_stop);

  const std::chrono::steady_clock::time_point start =
      std::chrono::steady_clock::now();
  // The fast lane skips calledOptimizeModel's crossed-bound check
  // (infeasibleBoundsOk); with any crossing the full path answers it.
  const bool node_resolve = config_.entry != HighsLpEntry::kRun &&
                            (request.hints & kLpHintNodeResolve) &&
                            num_crossed_ == 0;
  auto native_call = [&]() {
    if (config_.entry == HighsLpEntry::kRun) return highs_.run();
    return node_resolve ? highs_.optimizeLpNodeResolve()
                        : highs_.optimizeLp();
  };
  const double ticks_before = highs_.cumulativeSyntheticTick();
  HighsStatus call_status;
  if (!node_lp_trace_) {
    call_status = native_call();
  } else {
    // HBS_NODE_LP_TRACE: record the native call with this request's
    // options already applied (they are what a replay must reproduce).
    const bool capture =
        node_lp_trace_->begin(highs_, node_lp_trace_tree_, node_resolve);
    {
      HighsNodeLpTimingScope timing(capture ? &node_lp_trace_->timing()
                                            : nullptr);
      HighsNodeLpTimer timer(&HighsNodeLpTiming::solve_wall);
      call_status = native_call();
    }
    if (capture) node_lp_trace_->end(highs_, call_status);
  }
  const double seconds = std::chrono::duration<double>(
                             std::chrono::steady_clock::now() - start)
                             .count();

  // HiGHS fixes crossings below the primal feasibility tolerance in place.
  if (num_crossed_ > 0) recountCrossed();
  pin_stats_.fallback_seconds+=seconds;
  native_pin_iterations_=attempted_pin_pivots;
  fillResult(call_status, result);
  if (sparse_declined || packed_declined || clean_declined)
    result.route = LpSolveRoute::kStandardAfterDecline;
  if (clean_fallback) {
    // The lane restarts from this native basis with full bounds and costs.
    ++clean_stats_.fallback_status[int(result.status) % 12];
    clean_stats_.fallback_seconds += seconds;
    clean_need_cold_ = true;
    clearCleanEditLog();
  }
  // Native iterations only (result.simplex_iterations includes the engine's
  // declined pivots).
  if (result.simplex_iterations > attempted_pin_pivots) {
    native_tick_sum_ += highs_.cumulativeSyntheticTick() - ticks_before;
    native_iteration_sum_ += double(result.simplex_iterations - attempted_pin_pivots);
  }
  // A native solve may change bounds in place (crossed-bound repair): no
  // engine state stays relative to the edit log across it.
  if (pin_ws_) clearPinEditLog();
  if (pin_shape && pinSparse() && attempted_pin_pivots >= 0 && pin_stats_.attempts > 0)
    ++pin_stats_.sparse_decline_native[int(result.status) % 12];
  if (sparse_declined) {
    pin_stats_.sparse_decline_native_seconds += seconds;
    pin_stats_.sparse_decline_native_iterations += result.simplex_iterations - attempted_pin_pivots;
    pin_post_decline_ = true;
  }
  if (pin_shape && pinSparse()) {
    if (result.status==LpStatus::kOptimal)
      seedSparse(result, std::max(0.0,request.time_limit-
          std::chrono::duration<double>(std::chrono::steady_clock::now()-whole_start).count()),
          request.interrupt);
  } else if (pin_shape && result.status==LpStatus::kOptimal) {
    seedPin(std::max(0.0,request.time_limit-
        std::chrono::duration<double>(std::chrono::steady_clock::now()-whole_start).count()),request.interrupt);
    if (pin_) { pin_current_=true; pin_result_=result; }
  }
  result.seconds = std::chrono::duration<double>(std::chrono::steady_clock::now()-whole_start).count();
  // Declined or not engine-shaped MIP tree solves: their whole wall
  // (engine attempt, sync, native solve, reseed) is the native share.
  if (request.hints & kLpHintMipTreeNode) pin_stats_.mip_native_seconds += result.seconds;
  (void)seconds;
  return result.call_status;
}

LpReturn HighsLpBackend::currentSolveState(LpSolveResult& state) const {
  state = LpSolveResult();
  if (clean_current_) {
    state = clean_result_; state.work = state.seconds = 0; return LpReturn::kOk;
  }
  if (pin_) {
    if (!pin_current_) return LpReturn::kWarning;
    state=pin_result_; state.work=state.seconds=0; return LpReturn::kOk;
  }
  // No solve outcome (nothing loaded, never solved, or invalidated by an
  // edit): report nothing.  This also avoids HighsInfo::valid, which HiGHS
  // leaves uninitialised until the first model load.
  if (highs_.getModelStatus() == HighsModelStatus::kNotset) {
    state.native_status = static_cast<int>(HighsModelStatus::kNotset);
    state.status = LpStatus::kNotSolved;
    return LpReturn::kWarning;
  }
  fillResult(HighsStatus::kOk, state);
  return highs_.getInfo().valid ? LpReturn::kOk : LpReturn::kWarning;
}

// ---- Results --------------------------------------------------------------------

bool HighsLpBackend::primalValuesValid() const {
  if (clean_current_) return true;
  return pin_ ? pin_current_ : highs_.getSolution().value_valid;
}

bool HighsLpBackend::dualValuesValid() const {
  return pin_ ? pin_current_ : highs_.getSolution().dual_valid;
}

const std::vector<double>& HighsLpBackend::colValues() const {
  if (clean_current_) return clean_x_;
  return pin_ ? pin_->colValues() : highs_.getSolution().col_value;
}

const std::vector<double>& HighsLpBackend::colDuals() const {
  return pin_ ? pin_->colDuals() : highs_.getSolution().col_dual;
}

const std::vector<double>& HighsLpBackend::rowValues() const {
  return pin_ ? pin_->rowValues() : highs_.getSolution().row_value;
}

const std::vector<double>& HighsLpBackend::rowDuals() const {
  return pin_ ? pin_->rowDuals() : highs_.getSolution().row_dual;
}

double HighsLpBackend::objectiveValue() const {
  if (clean_current_) return clean_result_.objective;
  if (pin_) return pin_current_ ? pin_->objective() : kLpInf;
  // An LP without columns (kModelEmpty): the offset, as fillResult reports.
  if (highs_.getModelStatus() == HighsModelStatus::kModelEmpty)
    return highs_.getLp().offset_;
  return highs_.getInfo().objective_function_value;
}

std::vector<double>& HighsLpBackend::mutableColValues() {
  if (pin_) { makePinUnique(); return pin_->mutableColValues(); }
  return const_cast<std::vector<double>&>(highs_.getSolution().col_value);
}

void HighsLpBackend::deferDualExport() {
  if (pin_ && pin_->isSparse()) pin_->sparse()->deferDualExport();
}

std::vector<double>& HighsLpBackend::mutableColDuals() {
  if (pin_) { makePinUnique(); return pin_->mutableColDuals(); }
  return const_cast<std::vector<double>&>(highs_.getSolution().col_dual);
}

// ---- Optional queries ---------------------------------------------------------

LpReturn HighsLpBackend::getFarkasRay(bool& has_ray,
                                      LpSparseVector& multipliers) {
  const LpIndex num_row = numRows();
  if (clean_current_) {
    has_ray = false;
    lp_iface_highs::prepareDense(num_row, multipliers);
    if (clean_result_.status == LpStatus::kInfeasible)
      has_ray = clean_ds_->farkasRay(multipliers);
    return LpReturn::kOk;
  }
  if (pin_) {
    has_ray=false; lp_iface_highs::prepareDense(num_row,multipliers);
    // Engine `sparse`: the verified Farkas multipliers w = -ybar (spec C5),
    // the convention of the native branch below (negated dual ray).
    if (pin_->isSparse() && pin_current_ && pin_result_.status==LpStatus::kInfeasible)
      has_ray=pin_->sparse()->farkasRay(multipliers);
    return LpReturn::kOk;
  }
  if (scratch_.size != num_row) scratch_.setup(num_row);
  has_ray = false;
  const HighsStatus status = highs_.getDualRaySparse(has_ray, scratch_);
  if (status == HighsStatus::kError || !has_ray) {
    has_ray = false;
    lp_iface_highs::prepareDense(num_row, multipliers);
    return returnFromHighs(status);
  }
  lp_iface_highs::copySparse(scratch_, num_row, -1.0, multipliers);
  return returnFromHighs(status);
}

bool HighsLpBackend::hasFactorization() const { return pin_ ? pin_->factorsUsable() : highs_.hasInvert(); }

const LpIndex* HighsLpBackend::basicHeader() const {
  if (pin_) return pin_->header();
  if (!highs_.hasInvert()) return nullptr;
  const HighsInt* header = highs_.getBasicVariablesArray();
  if (!convert_index_) return reinterpret_cast<const LpIndex*>(header);
  const LpIndex num_row = numRows();
  header_scratch_.resize(num_row);
  for (LpIndex i = 0; i < num_row; i++)
    header_scratch_[i] = static_cast<LpIndex>(header[i]);
  return header_scratch_.data();
}

namespace {
// M10 diagnostic: wall of one export call, by the side that answers it.
struct ExportTimer {
  int64_t* calls; double* seconds;
  std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  ExportTimer(int64_t* c, double* s) : calls(c), seconds(s) {}
  ~ExportTimer() {
    ++*calls;
    *seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  }
};
}  // namespace

LpReturn HighsLpBackend::basisInverseRow(LpIndex position,
                                         LpSparseVector& row) {
  const int side = pin_ ? 0 : 1;
  ExportTimer timer(&pin_stats_.export_calls[side], &pin_stats_.export_seconds[side]);
  const LpIndex num_row = numRows();
  if (pin_) {
    lp_iface_highs::prepareDense(num_row,row);
    if (!pin_->inverseRow(position,row.array.data())) {
      std::fill(row.array.begin(),row.array.end(),0); return LpReturn::kError;
    }
    for(int i=0;i<num_row;++i) if(row.array[i]!=0) row.index[row.count++]=i;
    return LpReturn::kOk;
  }
  if (!highs_.hasInvert() || position < 0 || position >= num_row) {
    lp_iface_highs::prepareDense(num_row, row);
    return LpReturn::kError;
  }
  if (scratch_.size != num_row) scratch_.setup(num_row);
  const HighsStatus status =
      highs_.getBasisInverseRowSparse(position, scratch_);
  lp_iface_highs::copySparse(scratch_, num_row, 1.0, row);
  return returnFromHighs(status);
}

LpReturn HighsLpBackend::basisInverseRowDense(LpIndex position, double* row) {
  const int side = pin_ ? 0 : 1;
  ExportTimer timer(&pin_stats_.export_calls[side], &pin_stats_.export_seconds[side]);
  if (row == nullptr) return LpReturn::kError;
  if (pin_) return pin_->inverseRow(position,row) ? LpReturn::kOk : LpReturn::kError;
  return returnFromHighs(
      highs_.getBasisInverseRow(position, row, nullptr, nullptr));
}

LpReturn HighsLpBackend::tableauRow(LpIndex position, LpSparseVector& row,
                                    const LpSparseVector* binv_row) {
  const int side = pin_ ? 0 : 1;
  ExportTimer timer(&pin_stats_.export_calls[side], &pin_stats_.export_seconds[side]);
  const LpIndex num_col = numCols();
  if (pin_) {
    lp_iface_highs::prepareDense(num_col,row);
    if (binv_row && (binv_row->dim!=numRows() || binv_row->array.size()!=size_t(numRows()))) return LpReturn::kError;
    if (!pin_->tableauRow(position,row.array.data(),binv_row ? binv_row->array.data() : nullptr)) {
      std::fill(row.array.begin(),row.array.end(),0); return LpReturn::kError;
    }
    for(int j=0;j<num_col;++j) if(row.array[j]!=0) row.index[row.count++]=j;
    return LpReturn::kOk;
  }
  // Cleared first, so an error leaves an empty vector.  On success
  // getReducedRow overwrites every entry of the dense row and lists the
  // nonzeros in column order.
  lp_iface_highs::prepareDense(num_col, row);
  // getReducedRow reads binv_row densely over num_row entries.
  if (binv_row != nullptr &&
      (binv_row->dim != numRows() ||
       static_cast<LpIndex>(binv_row->array.size()) != numRows()))
    return LpReturn::kError;
  const double* binv = binv_row ? binv_row->array.data() : nullptr;
  if (!convert_index_) {
    HighsInt count = 0;
    const HighsStatus status = highs_.getReducedRow(
        position, row.array.data(), &count,
        reinterpret_cast<HighsInt*>(row.index.data()), binv);
    row.count = static_cast<LpIndex>(count);
    return returnFromHighs(status);
  }
  index_scratch_.resize(num_col);
  HighsInt count = 0;
  const HighsStatus status = highs_.getReducedRow(
      position, row.array.data(), &count, index_scratch_.data(), binv);
  for (HighsInt k = 0; k < count; k++)
    row.index[k] = static_cast<LpIndex>(index_scratch_[k]);
  row.count = static_cast<LpIndex>(count);
  return returnFromHighs(status);
}

LpReturn HighsLpBackend::tableauRowDense(LpIndex position, double* row,
                                        const double* binv_row) {
  const int side = pin_ ? 0 : 1;
  ExportTimer timer(&pin_stats_.export_calls[side], &pin_stats_.export_seconds[side]);
  if (row == nullptr) return LpReturn::kError;
  if (pin_) return pin_->tableauRow(position,row,binv_row) ? LpReturn::kOk : LpReturn::kError;
  return returnFromHighs(
      highs_.getReducedRow(position, row, nullptr, nullptr, binv_row));
}

LpReturn HighsLpBackend::tableauColumn(LpIndex col, LpSparseVector& column) {
  const int side = pin_ ? 0 : 1;
  ExportTimer timer(&pin_stats_.export_calls[side], &pin_stats_.export_seconds[side]);
  const LpIndex num_row = numRows();
  lp_iface_highs::prepareDense(num_row, column);
  if (pin_) {
    if (!pin_->tableauColumn(col,column.array.data())) {
      std::fill(column.array.begin(),column.array.end(),0); return LpReturn::kError;
    }
    for(int i=0;i<num_row;++i) if(column.array[i]!=0) column.index[column.count++]=i;
    return LpReturn::kOk;
  }
  // The indexed form, so the nonzeros keep the order the FTRAN produced
  // them in (what a raw getReducedColumn caller with an index buffer reads;
  // the dual-vertex search's ratio test breaks ties in that order).  The
  // dense values are the same either way.  Highs::basisSolveInterface's
  // branch for a result whose nonzeros are "not known" (count > num_row)
  // assigns `solution_num_nz = 0` to the pointer and then dereferences it,
  // but it is unreachable here: basisSolveInterface starts the FTRAN with
  // a known count, and HFactor::ftranCall then reIndex()es, which leaves
  // count <= num_row (kept below 10% density, rebuilt otherwise).
  HighsInt count = 0;
  HighsStatus status;
  if (!convert_index_) {
    status = highs_.getReducedColumn(
        col, column.array.data(), &count,
        reinterpret_cast<HighsInt*>(column.index.data()));
  } else {
    index_scratch_.resize(num_row);
    status = highs_.getReducedColumn(col, column.array.data(), &count,
                                     index_scratch_.data());
    if (status != HighsStatus::kError)
      for (HighsInt k = 0; k < count; k++)
        column.index[k] = static_cast<LpIndex>(index_scratch_[k]);
  }
  if (status == HighsStatus::kError) {
    lp_iface_highs::prepareDense(num_row, column);
    return LpReturn::kError;
  }
  column.count = static_cast<LpIndex>(count);
  return returnFromHighs(status);
}

LpReturn HighsLpBackend::setPrimalStart(LpIndex num,
                                        const double* col_values) {
  if (col_values == nullptr || num != numCols() || num <= 0)
    return LpReturn::kError;
  abandonPin();
  HighsSolution start;
  start.col_value.assign(col_values, col_values + num);
  return returnFromHighs(highs_.setSolution(start));
}

const double* HighsLpBackend::dualEdgeWeights() const {
  if (pin_) return pin_->edgeWeights().empty() ? nullptr : pin_->edgeWeights().data();
  return highs_.getDualEdgeWeights();
}

LpReturn HighsLpBackend::saveIterate() {
  if (pin_) { saved_pin_=pin_; return LpReturn::kOk; }
  saved_pin_.reset();
  return returnFromHighs(highs_.putIterate());
}

bool HighsLpBackend::seedProbeEngine(bool mip_workspace) {
  if (!pin_enabled_ || !pinSparse() || node_lp_trace_ || num_crossed_ != 0)
    return false;
  if (pin_) return pin_current_ && pin_->isSparse();
  if (lastResult().status != LpStatus::kOptimal) return false;
  if (mip_workspace && !pin_mip_lp_) {
    pin_mip_lp_ = true;
    if (pin_ws_) dropNodePinState();
  }
  seedSparse(lastResult(), kLpInf, nullptr);
  return pin_ && pin_current_;
}

LpReturn HighsLpBackend::saveIterateForHints(uint32_t hints) {
  if (!(hints & (kLpHintBilevelPairTree | kLpHintMipTreeNode |
                 kLpHintRootResolve | kLpHintComplProbe)))
    return LpReturn::kWarning;
  if (!seedProbeEngine(!(hints & kLpHintBilevelPairTree)))
    return LpReturn::kWarning;
  if (saveIterate() != LpReturn::kOk || !saved_pin_) return LpReturn::kWarning;
  return LpReturn::kOk;
}

void HighsLpBackend::leaveHintedRoute() {
  if (!pin_) return;
  pin_.reset();
  pin_current_ = false;
}

LpReturn HighsLpBackend::restoreIterate() {
  if (saved_pin_) {
    pin_=saved_pin_; pin_current_=false;
    if (pin_->isSparse()) pin_->sparse()->invalidateExports();
    return LpReturn::kOk;
  }
  abandonPin();
  return returnFromHighs(highs_.getIterate());
}

void HighsLpBackend::notifyExternalChange(uint32_t changes) {
  if (changes) { dropPinState(); }
  LpSolverInterface::notifyExternalChange(changes);
  if (changes & (kLpExternalChangeBounds | kLpExternalChangeStructure))
    recountCrossed();
}

// ---- HiGHS-only set-up ---------------------------------------------------------

HighsStatus HighsLpBackend::passHighsOptions(const HighsOptions& options) {
  dropPinState();
  const HighsStatus status = highs_.passOptions(options);
  return worseStatus(status, enforceInfiniteBound());
}

HighsStatus HighsLpBackend::enforceInfiniteBound() {
  if (highs_.getOptions().infinite_bound == kLpInfiniteBound)
    return HighsStatus::kOk;
  highs_.setOptionValue("infinite_bound", kLpInfiniteBound);
  return HighsStatus::kWarning;
}

void HighsLpBackend::setProfiling(HighsProfiling* profiling) {
  highs_.setProfiling(profiling);
}

void HighsLpBackend::initializeSingleThreadedProfiling(
    HighsProfiling* profiling) {
  highs_.initializeSingleThreadedProfiling(profiling);
}

HighsStatus HighsLpBackend::setHighsOptionValue(const std::string& name,
                                                bool value) {
  if (name == "infinite_bound") return HighsStatus::kError;
  dropPinState();
  return highs_.setOptionValue(name, value);
}

HighsStatus HighsLpBackend::setHighsOptionValue(const std::string& name,
                                                HighsInt value) {
  if (name == "infinite_bound") return HighsStatus::kError;
  dropPinState();
  return highs_.setOptionValue(name, value);
}

HighsStatus HighsLpBackend::setHighsOptionValue(const std::string& name,
                                                double value) {
  if (name == "infinite_bound") return HighsStatus::kError;
  dropPinState();
  return highs_.setOptionValue(name, value);
}

HighsStatus HighsLpBackend::setHighsOptionValue(const std::string& name,
                                                const std::string& value) {
  if (name == "infinite_bound") return HighsStatus::kError;
  dropPinState();
  return highs_.setOptionValue(name, value);
}

HighsStatus HighsLpBackend::setHighsOptionValue(const std::string& name,
                                                const char* value) {
  dropPinState();
  return setHighsOptionValue(name, std::string(value));
}

void HighsLpBackend::sampleNodeResolveIterations(HighsInt iterations) {
  if (freeze_guard_latched_ || highs_.frozenRandvecLatchedOff()) return;
  freeze_guard_sum_ -= freeze_guard_iters_[freeze_guard_pos_];
  freeze_guard_iters_[freeze_guard_pos_] = iterations;
  freeze_guard_sum_ += iterations;
  freeze_guard_pos_ = (freeze_guard_pos_ + 1) % kFreezeGuardWindow;
  if (freeze_guard_count_ < kFreezeGuardWindow) ++freeze_guard_count_;
  if (freeze_guard_count_ >= kFreezeGuardMinSamples &&
      freeze_guard_sum_ >
          static_cast<int64_t>(kFreezeGuardIterMean) * freeze_guard_count_) {
    freeze_guard_latched_ = true;
    highs_.disableFrozenRandvec();
  }
}

bool HighsLpBackend::barrierSolverAvailable(const std::string& solver) {
  Highs probe;
  probe.setOptionValue("output_flag", false);
  return probe.setOptionValue("solver", solver) == HighsStatus::kOk;
}

void HighsLpBackend::setCallbackChain(HighsCallbackFunctionType chain,
                                      void* chain_data) {
  chain_ = chain;
  chain_data_ = chain_data;
}

void HighsLpBackend::forceIndexConversionForTesting() { convert_index_ = true; }

LpBackendKind lpBackendFromOptions(const HighsOptions& options) {
  LpBackendKind kind = defaultLpBackend();
  if (!lpBackendFromString(options.lp_backend, kind))
    kind = defaultLpBackend();
  return kind;
}

// ---- Cleanup lane (M6b, HBS_PIN_CLEANUP) ---------------------------------------
// See enablePinCleanup in the header for the contract.

void HighsLpBackend::accumulateCleanKernel() const {
  if (!clean_ds_) return;
  const auto& c = clean_ds_->counters();
  for (int k = 0; k < 10; ++k) clean_stats_.cycles[k] += double(c.cycles[k]);
  for (int k = 0; k < 7; ++k) clean_stats_.primal_cycles[k] += double(c.primalCycles[k]);
  for (int k = 0; k < 20; ++k) clean_stats_.extra_cycles[k] += double(c.extraCycles[k]);
  clean_stats_.refactors += c.refactors;
}

void HighsLpBackend::dropCleanLane() {
  accumulateCleanKernel();
  clean_ds_.reset();
  clean_current_ = false;
  clean_need_cold_ = true;
  clean_refused_ = false;
  clean_work_seen_ = 0;
  clearCleanEditLog();
}

void HighsLpBackend::clearCleanEditLog() {
  for (int k = 0; k < 3; ++k) {
    for (LpIndex i : clean_dirty_[k])
      if (size_t(i) < clean_mark_[k].size()) clean_mark_[k][size_t(i)] = 0;
    clean_dirty_[k].clear();
  }
  clean_overflow_ = false;
}

void HighsLpBackend::noteCleanEdits(int kind, LpIndex num, const LpIndex* set) {
  if (!clean_enabled_) return;
  clean_current_ = false;
  if (!clean_ds_ || clean_need_cold_ || clean_overflow_ || !set) return;
  const LpIndex dim = kind == 1 ? numRows() : numCols();
  std::vector<uint8_t>& mark = clean_mark_[kind];
  if (mark.size() != size_t(dim)) mark.assign(size_t(dim), 0);
  for (LpIndex a = 0; a < num; ++a) {
    const LpIndex i = set[a];
    if (i < 0 || i >= dim || mark[size_t(i)]) continue;
    mark[size_t(i)] = 1;
    clean_dirty_[kind].push_back(i);
  }
  if (4 * (clean_dirty_[0].size() + clean_dirty_[1].size() + clean_dirty_[2].size()) >
      size_t(numCols() + numRows()))
    clean_overflow_ = true;
}

void HighsLpBackend::noteCleanEditRange(int kind, LpIndex from, LpIndex to) {
  if (!clean_enabled_) return;
  clean_current_ = false;
  if (!clean_ds_ || clean_need_cold_ || clean_overflow_) return;
  if (4 * size_t(std::max<LpIndex>(0, to - from + 1)) > size_t(numCols() + numRows())) {
    clean_overflow_ = true;
    return;
  }
  for (LpIndex i = std::max<LpIndex>(from, 0); i <= to; ++i) noteCleanEdits(kind, 1, &i);
}

bool HighsLpBackend::cleanLaneShaped(const LpSolveRequest& request,
                                     LpCount iteration_limit) const {
  if (clean_refused_ || node_lp_trace_ || chain_ || num_crossed_ != 0) return false;
  // R39: a primal request is the lane's cold primal start from the basis
  // the caller just set (setBasis marks the lane cold); any other primal
  // request stays native.
  const LpMethod method = effectiveMethod(request.method);
  if (method != LpMethod::kDualSimplex &&
      !(method == LpMethod::kPrimalSimplex && clean_ds_ && clean_need_cold_ &&
        request.start != LpStart::kCold && highs_.getBasis().valid))
    return false;
  if (request.presolve == LpToggle::kOn || iteration_limit <= 0 || request.time_limit <= 0)
    return false;
  if (request.interrupt && request.interrupt->load(std::memory_order_relaxed)) return false;
  const HighsLp& lp = highs_.getLp();
  return lp.num_col_ > 0 && lp.num_row_ > 0 && lp.sense_ == ObjSense::kMinimize &&
         lp.num_col_ + lp.num_row_ < (1 << 30);
}

bool HighsLpBackend::solveCleanLane(const LpSolveRequest& request, double native_work_stop,
                                    LpCount iteration_limit, LpSolveResult& result) {
  const auto start = std::chrono::steady_clock::now();
  const HighsLp& lp = highs_.getLp();
  if (!clean_ds_) {
    std::unique_ptr<pinlp::DualSimplex> ds(new pinlp::DualSimplex);
    const HighsOptions& options = highs_.getOptions();
    ds->tolerances().primal = options.primal_feasibility_tolerance;
    ds->tolerances().dual = options.dual_feasibility_tolerance;
    // Prune claims (kInfeasiblePrune) must survive the tolP relaxation: the
    // cleanup rows are already feastol-widened (S3 correctness contract).
    ds->strictFarkas = true;
    // A zero-cost perturbation would act on the unweighted lambdas, i.e.
    // change which point of the optimal face is returned (M6a, S3 item 5).
    ds->entryPerturb = false;
    ds->lazyEntryPerturb = false;
    ds->postPerturb = false;
    // Primal tolerance 1e-9 (M6b replay, 6 traces): at 1e-7 the engine's
    // optimum leaves basic logicals up to tolP outside their (feastol-
    // widened) rows, and these LPs are badly conditioned (row duals ~1e6 on
    // enigma), so the objective fell up to 0.08 below the true optimum on
    // 0.7% of enigma calls (pin_below vs a 1e-9 cold referee); at 1e-9
    // enigma 143 -> 5 disagreements (all <= 4.2e-7 absolute), lseu 9 -> 0,
    // us/call unchanged.  Infeasible claims stay exact with the rounding
    // margin plus the (now 1e-9) strict relaxation.  DSE weights by the
    // approximate update (no tau FTRAN): -5..-10% us/call on all six.
    ds->tolerances().primal = std::min(options.primal_feasibility_tolerance, 1e-9);
    ds->weightUpdate = 2;
    // Experiment knobs of the lane (M6b measurements; defaults above).
    // Entry perturbation (HBS_PIN_CLEANUP_PERTURB): 0 off; 1 the node
    // lane's form (warm solves only, off on LPs with many free structurals);
    // 2 (R6, DEFAULT) on warm and cold solves and with free structurals, on
    // cleanup LPs with >= HBS_PIN_CLEANUP_PERTURB_ROWS (default 1000) rows.
    // The large cleanup LPs (air05 3578 near-equality rows, 7268 columns,
    // 95% of them zero-cost lambdas) are dual degenerate in nearly every
    // ratio test; unperturbed, the dual path crawled (cold from slack: 10000
    // iterations, 2750 of 3578 rows still infeasible; native 5195) and the
    // replay ran 5.8x native per call.  Perturbed + lane cap: 0.49x.
    {
      static const int mode = [] {
        const char* e = std::getenv("HBS_PIN_CLEANUP_PERTURB");
        return e ? std::atoi(e) : 2;
      }();
      static const int min_rows = [] {
        const char* r = std::getenv("HBS_PIN_CLEANUP_PERTURB_ROWS");
        return r ? std::atoi(r) : 1000;
      }();
      if (mode == 1) ds->entryPerturb = true;
      if (mode == 2 && lp.num_row_ >= min_rows) {
        ds->entryPerturb = true;
        ds->perturbColdSolves = true;
        ds->perturbFreeAbort = 0;
      }
    }
    if (const char* e = std::getenv("HBS_PIN_CLEANUP_TOLP")) ds->tolerances().primal = std::atof(e);
    // R28 (HBS_PIN_CLEANUP_EXACT_ROWS=<m>, 0 = never): exact DSE weights on
    // cleanup LPs with at least m rows.  The approximate update saves the
    // tau FTRAN per iteration, which wins on the small cleanup LPs, but on
    // the larger, degenerate ones it costs more iterations than it saves
    // (pin-cleanup-replay, us/call approx -> exact: air05 m=593 3836 ->
    // 2496, eilB101 m=1409 8582 -> 7461, air04 m=680 446 -> 397; OR10x250
    // m=254 120 -> 147, general30 m=52 56 -> 66, lseu 36 -> 40).
    {
      static const int exact_rows = [] {
        const char* e = std::getenv("HBS_PIN_CLEANUP_EXACT_ROWS");
        return e ? std::atoi(e) : 0;
      }();
      if (exact_rows > 0 && lp.num_row_ >= exact_rows) ds->weightUpdate = 1;
    }
    if (const char* e = std::getenv("HBS_PIN_CLEANUP_WEIGHTS"))
      ds->weightUpdate = std::string(e) == "approx" ? 2 : 1;
    // R34 (HBS_PIN_CLEANUP_EXTEND_MIN=<units>, unset = the engine default
    // 3e6): the extension rule's build-cost floor on the lane.  The cleanup
    // LPs are warm re-solved call after call on one factor (bound and cost
    // edits do not refactor), so nearly every refactor of the lane is the
    // 64-update cap's (h80x: 11014 of 11040), and each pays the build plus
    // a full primal and dual recompute that the cost rule's R does not
    // count; the 3e6 floor is never reached on these sparse bases.  At 0
    // every epoch past the cap runs on until the cost rule is due (or 256).
    if (const char* e = std::getenv("HBS_PIN_CLEANUP_EXTEND_MIN"))
      ds->tolerances().extendMinBuild = std::max(0.0, std::atof(e));
    {
      // R50 (HBS_PIN_CLEANUP_DENSE=<rows>, default 0 = off): the lane's
      // engine keeps an explicit dense B^{-1} on LPs with at most that many
      // rows; HBS_PIN_CLEANUP_DENSE_UPDATES (default 64) updates per epoch.
      static const int dense_rows = [] {
        const char* e = std::getenv("HBS_PIN_CLEANUP_DENSE");
        return e ? std::atoi(e) : 0;
      }();
      static const int dense_updates = [] {
        const char* e = std::getenv("HBS_PIN_CLEANUP_DENSE_UPDATES");
        return e ? std::atoi(e) : 64;
      }();
      if (dense_rows > 0) ds->setDenseInverse(dense_rows, dense_updates);
    }
    LpModel model;
    fromHighsLp(lp, model);
    clean_mass_.clear();
    if (clean_secondary_ == 3) {
      // Mode 3: a static mass term on the engine's costs -- the min-gap LP
      // becomes min (w + eps s)^T z with s_j = +1 on columns with lower >= 0,
      // -1 on columns with upper <= 0 (load-time bounds), so the optimum is
      // the minimum-mass point of the min-gap face up to eps x mass, from
      // the same solve; the reported objective removes the term.
      static const double eps = [] {
        const char* e = std::getenv("HBS_PIN_CLEANUP_SECONDARY_EPS");
        return e ? std::atof(e) : 1e-6;
      }();
      clean_mass_.assign(size_t(model.num_col), 0.0);
      for (LpIndex j = 0; j < model.num_col; ++j) {
        const double lo = model.col_lower[size_t(j)], up = model.col_upper[size_t(j)];
        if (lo < up) clean_mass_[size_t(j)] = lo >= 0 ? eps : up <= 0 ? -eps : 0.0;
        model.col_cost[size_t(j)] += clean_mass_[size_t(j)];
      }
    }
    if (!ds->load(model)) {
      clean_refused_ = true;
      return false;
    }
    clean_ds_ = std::move(ds);
    clean_work_seen_ = 0;
    clean_need_cold_ = true;
    clearCleanEditLog();
  }
  pinlp::DualSimplex& ds = *clean_ds_;
  pinlp::PinRequest req;
  req.cutoff = request.objective_cutoff;
  req.iterationLimit = iteration_limit;
  req.timeLimit = request.time_limit;
  req.interrupt = request.interrupt;
  req.measureDual = !(request.hints & kLpHintNoQualityMeasures);
  static const pinlp::PinMethod method = [] {
    const char* e = std::getenv("HBS_PIN_CLEANUP_METHOD");
    if (e && std::string(e) == "dual") return pinlp::PinMethod::kDual;
    if (e && std::string(e) == "primal") return pinlp::PinMethod::kPrimal;
    return pinlp::PinMethod::kAuto;
  }();
  req.method = method;
  bool capped = false;
  auto workLimitResult = [&]() {
    result = LpSolveResult();
    result.call_status = LpReturn::kOk;
    result.status = LpStatus::kWorkLimit;
    result.native_status = static_cast<int>(HighsModelStatus::kInterrupt);
    result.objective = -kLpInf;
    result.simplex_iterations = 0;
    result.ipm_iterations = 0;
    result.crossover_iterations = 0;
    result.basis_valid = ds.hasState();
    result.max_primal_infeasibility = kLpInf;
    result.max_dual_infeasibility = kLpInf;
    ++clean_stats_.clamp_stops;
    ++clean_stats_.answered;
    clean_result_ = result;
    clean_current_ = false;
    return true;
  };
  if (native_work_stop < kLpInf && clean_clamp_route_ == 0) {
    // R6 (HBS_PIN_CLEANUP_CLAMP=1 restores the engine): clamped requests
    // (root overlay, deterministic workers) stay on the native solver; the
    // lane restarts cold afterwards.  Under the derived iteration cap the
    // engine, charged 0.5-0.6x native work per iteration, ran 2.9x native's
    // iterations per clamped call on eilB101 and still stopped short of
    // Optimal on 174 of 191 solves (11.3 s against native's 2.1 s).
    ++clean_stats_.clamp_native;
    clean_need_cold_ = true;
    return false;
  }
  // R6 lane cap: a solve that runs past cap_mult x the iterations of the
  // lane's recent Optimal solves (at least cap_min) is handed to the native
  // solver warm from the engine's basis.  Without it one hard call on a
  // large, dual-degenerate cleanup LP (air05: 3578 near-equality rows)
  // leaves the engine at a far, half-repaired state, the next warm solves
  // inherit it and run to the 10000-iteration limit, and run()'s cold retry
  // restarts from the slack basis -- a cascade of 20000-iteration calls.
  LpCount lane_cap = kLpCountInf;
  if (clean_cap_mult_ > 0 && native_work_stop >= kLpInf) {
    const double cap = std::max(clean_cap_min_, clean_cap_mult_ * clean_it_ewma_);
    if (cap < double(req.iterationLimit)) {
      lane_cap = LpCount(std::ceil(cap));
      req.iterationLimit = lane_cap;
    }
  }
  if (native_work_stop < kLpInf) {
    // Deterministic work deadline: the engine's charged work (pin_effort_,
    // the same iterationWork charge as the node lane, M4f) is the clock,
    // and the remaining budget becomes an iteration cap at twice the
    // observed work per iteration (before any sample: one work unit per
    // row and column).  Deterministic for a deterministic input stream; a
    // solve may overrun its deadline by the per-iteration variance only.
    ++clean_stats_.clamped;
    const double remaining = native_work_stop - nativeEffort();
    if (remaining <= 0) return workLimitResult();
    const double rate = clean_rate_ > 0 ? 2.0 * clean_rate_ : double(numRows() + numCols());
    const double cap = std::floor(remaining / rate);
    if (cap < double(req.iterationLimit)) {
      req.iterationLimit = LpCount(cap);
      capped = true;
    }
    if (req.iterationLimit <= 0) return workLimitResult();
  }
  const bool cold = clean_need_cold_ || request.start == LpStart::kCold || !ds.hasState();
  clean_edits_.clear();
  clean_edits_.colLower = lp.col_lower_.data();
  clean_edits_.colUpper = lp.col_upper_.data();
  clean_edits_.rowLower = lp.row_lower_.data();
  clean_edits_.rowUpper = lp.row_upper_.data();
  const int64_t primal0 = ds.counters().primalPhase2Iterations;
  pinlp::PinResult res;
  if (cold) {
    clean_edits_.full = true;
    clean_edits_.colCost = cleanCosts();
    LpBasis basis;  // invalid: slack basis
    if (request.start != LpStart::kCold && highs_.getBasis().valid)
      fromHighsBasis(highs_.getBasis(), basis);
    const auto slack_start = std::chrono::steady_clock::now();
    // R39 cold primal start (cleanLaneShaped admitted it): primal phase 2
    // from the given basis, DSE weights carried from the live state.
    const bool primal_start =
        effectiveMethod(request.method) == LpMethod::kPrimalSimplex && basis.valid;
    pinlp::PinRequest creq = req;
    if (primal_start) creq.method = pinlp::PinMethod::kPrimal;
    const int64_t infeas0 = ds.counters().primalColdInfeasible;
    res = ds.solveFromBasis(basis, creq,
                            primal_start ? pinlp::WeightMode::kCarry
                                         : pinlp::WeightMode::kExactIfSmall,
                            &clean_edits_);
    if (primal_start) {
      ++clean_stats_.primal_starts;
      clean_stats_.primal_start_iterations += res.iterations;
      clean_stats_.primal_start_infeasible += ds.counters().primalColdInfeasible - infeas0;
    }
    ++clean_stats_.cold;
    if (!basis.valid) {
      ++clean_stats_.cold_slack;
      clean_stats_.cold_slack_iterations += res.iterations;
      clean_stats_.cold_slack_seconds +=
          std::chrono::duration<double>(std::chrono::steady_clock::now() - slack_start).count();
    }
  } else {
    if (clean_overflow_) {
      clean_edits_.full = true;
      clean_edits_.colCost = cleanCosts();
      ++clean_stats_.full_edits;
    } else {
      for (LpIndex j : clean_dirty_[0])
        clean_edits_.cols.push_back({j, lp.col_lower_[size_t(j)], lp.col_upper_[size_t(j)]});
      for (LpIndex i : clean_dirty_[1])
        clean_edits_.rows.push_back({i, lp.row_lower_[size_t(i)], lp.row_upper_[size_t(i)]});
      for (LpIndex j : clean_dirty_[2])
        clean_edits_.costs.push_back(
            {j, lp.col_cost_[size_t(j)] + (clean_mass_.empty() ? 0.0 : clean_mass_[size_t(j)])});
      clean_stats_.edits_col += LpCount(clean_edits_.cols.size());
      clean_stats_.edits_row += LpCount(clean_edits_.rows.size());
      clean_stats_.edits_cost += LpCount(clean_edits_.costs.size());
    }
    res = ds.solve(clean_edits_, req);
    ++clean_stats_.warm;
  }
  clean_need_cold_ = false;
  clearCleanEditLog();
  // Charge the engine's work to the deterministic effort clock.
  const double work = ds.factor().iterationWork();
  if (work < clean_work_seen_) clean_work_seen_ = 0;
  double ticks = kPinTicksPerWorkUnit * (work - clean_work_seen_);
  clean_work_seen_ = work;
  {
    const pinlp::BasisFactor::WorkParts d = tallyDelta(clean_tally_, ds.factor());
    const double model = modelTicks(d, res.iterations);
    tallySolve(clean_tally_, d, res.iterations,
               std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count(),
               ticks, model, "clean");
    pin_gate_effort_ += ticks;  // the default charge (read only under the split)
    if (pin_ticks_model_ == 1 || pin_ticks_split_) ticks = model;
    clean_tally_.charged += ticks;
  }
  pin_effort_ += ticks;
  clean_stats_.ticks += ticks;
  if (res.iterations > 0) {
    const double sample = ticks / double(res.iterations);
    clean_rate_ = clean_rate_ > 0 ? 0.875 * clean_rate_ + 0.125 * sample : sample;
  }
  clean_stats_.iterations += res.iterations;
  clean_stats_.primal_iterations += ds.counters().primalPhase2Iterations - primal0;
  ++clean_stats_.status[int(res.status) & 7];
  clean_stats_.seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();

  result = LpSolveResult();
  result.call_status = LpReturn::kOk;
  result.objective = res.objective;
  result.basis_valid = ds.hasState();
  result.simplex_iterations = res.iterations;
  result.ipm_iterations = 0;
  result.crossover_iterations = 0;
  result.primal_status = LpSolutionStatus::kNone;
  result.dual_status = LpSolutionStatus::kNone;
  result.max_primal_infeasibility = kLpInf;
  result.max_dual_infeasibility = kLpInf;
  bool answered = true;
  switch (res.status) {
    case pinlp::PinStatus::kOptimal: {
      result.status = LpStatus::kOptimal;
      result.native_status = static_cast<int>(HighsModelStatus::kOptimal);
      result.primal_status = LpSolutionStatus::kFeasible;
      result.dual_status = LpSolutionStatus::kFeasible;
      if (!(request.hints & kLpHintNoQualityMeasures))
        ds.infeasibilitiesAfter(res, result.max_primal_infeasibility,
                                result.max_dual_infeasibility);
      break;
    }
    case pinlp::PinStatus::kInfeasible:
      // Only with a verified ray (strictFarkas): anything else is a decline.
      answered = res.hasRay;
      result.status = LpStatus::kInfeasible;
      result.native_status = static_cast<int>(HighsModelStatus::kInfeasible);
      result.primal_status = LpSolutionStatus::kInfeasible;
      break;
    case pinlp::PinStatus::kUnbounded:
      result.status = LpStatus::kUnbounded;
      result.native_status = static_cast<int>(HighsModelStatus::kUnbounded);
      result.primal_status = LpSolutionStatus::kFeasible;
      result.dual_status = LpSolutionStatus::kInfeasible;
      break;
    case pinlp::PinStatus::kCutoff:
      result.status = LpStatus::kObjectiveCutoff;
      result.native_status = static_cast<int>(HighsModelStatus::kObjectiveBound);
      result.dual_status = LpSolutionStatus::kFeasible;
      break;
    case pinlp::PinStatus::kIterationLimit:
      if (lane_cap < kLpCountInf && res.iterations >= lane_cap) {
        // The lane's own cap, not the caller's limit: native finishes.
        ++clean_stats_.cap_declines;
        clean_stats_.cap_iterations += res.iterations;
        answered = false;
        break;
      }
      if (capped && res.iterations >= req.iterationLimit) {
        ++clean_stats_.clamp_stops;
        result.status = LpStatus::kWorkLimit;
        result.native_status = static_cast<int>(HighsModelStatus::kInterrupt);
      } else {
        result.status = LpStatus::kIterationLimit;
        result.native_status = static_cast<int>(HighsModelStatus::kIterationLimit);
      }
      break;
    case pinlp::PinStatus::kTimeLimit:
      result.status = LpStatus::kTimeLimit;
      result.native_status = static_cast<int>(HighsModelStatus::kTimeLimit);
      break;
    default:
      answered = false;
      break;
  }
  if (!res.objectiveIsBound && res.status != pinlp::PinStatus::kOptimal &&
      res.status != pinlp::PinStatus::kUnbounded)
    result.objective = -kLpInf;
  if (res.status == pinlp::PinStatus::kOptimal && res.iterations >= 0)
    clean_it_ewma_ = clean_it_ewma_ > 0 ? 0.875 * clean_it_ewma_ + 0.125 * double(res.iterations)
                                        : double(res.iterations);
  if (!answered) {
    // One native solve, warm from the engine's basis; the lane restarts
    // from the native basis afterwards (solveNative clears clean state).
    if (res.status != pinlp::PinStatus::kIterationLimit) ++clean_stats_.unreliable[int(res.reason) & 15];
    clean_need_cold_ = true;
    if (ds.hasState()) {
      LpBasis basis;
      ds.getBasis(basis);
      HighsBasis hb;
      toHighsBasis(basis, hb);
      highs_.setBasis(hb);
    }
    return false;
  }
  ++clean_stats_.answered;
  if (ds.hasState()) ds.getColValues(clean_x_);
  if (!clean_mass_.empty() && res.status == pinlp::PinStatus::kOptimal &&
      clean_x_.size() == clean_mass_.size()) {
    // Report the min-gap objective (the mass term is the engine's only).
    double mass = 0;
    for (size_t j = 0; j < clean_x_.size(); ++j) mass += clean_mass_[j] * clean_x_[j];
    result.objective -= mass;
  }
  if ((clean_secondary_ == 1 || clean_secondary_ == 2) && res.status == pinlp::PinStatus::kOptimal && !capped &&
      native_work_stop >= kLpInf) {
    pinlp::PinRequest sec = req;
    sec.iterationLimit = req.iterationLimit < kLpCountInf
                             ? std::max<LpCount>(1, req.iterationLimit - res.iterations)
                             : kLpCountInf;
    cleanSecondary(sec);
  }
  clean_result_ = result;
  clean_current_ = true;
  return true;
}

const double* HighsLpBackend::cleanCosts() {
  const HighsLp& lp = highs_.getLp();
  if (clean_mass_.empty() || clean_mass_.size() != size_t(lp.num_col_)) return lp.col_cost_.data();
  clean_cost_buf_.resize(clean_mass_.size());
  for (size_t j = 0; j < clean_mass_.size(); ++j)
    clean_cost_buf_[j] = lp.col_cost_[j] + clean_mass_[j];
  return clean_cost_buf_.data();
}

void HighsLpBackend::markCleanRestore(int kind, LpIndex i) {
  if (clean_need_cold_ || clean_overflow_) return;
  const LpIndex dim = kind == 1 ? numRows() : numCols();
  std::vector<uint8_t>& mark = clean_mark_[kind];
  if (mark.size() != size_t(dim)) mark.assign(size_t(dim), 0);
  if (i < 0 || i >= dim || mark[size_t(i)]) return;
  mark[size_t(i)] = 1;
  clean_dirty_[kind].push_back(i);
  if (4 * (clean_dirty_[0].size() + clean_dirty_[1].size() + clean_dirty_[2].size()) >
      size_t(numCols() + numRows()))
    clean_overflow_ = true;
}

// Lexicographic second stage (R6, HBS_PIN_CLEANUP_SECONDARY=1).  The
// min-gap optimum is a vertex of a large degenerate face; which vertex the
// engine returns is a matter of its pivot path, and the branching rank reads
// it.  Here the face is made explicit -- every nonbasic column / row whose
// reduced cost / dual exceeds 1e-9 is fixed at its bound, so no feasible
// move can change the primary objective by more than 1e-9 per unit -- and
// primal phase 2 minimises the lambda mass sum_j sign_j z_j (sign +1 on
// columns with lower >= 0, -1 on columns with upper <= 0, 0 on the rest)
// from the current vertex, which stays feasible (only nonbasic bounds at
// their values were edited).  The point replaces clean_x_ only if the
// engine certifies Optimal and c^T z did not rise beyond 1e-9 relative;
// the reported objective stays the primary one.  The edited bounds and
// costs are marked dirty, so the next warm solve sends the model's own
// values back (the engine keeps the face vertex as its start).
void HighsLpBackend::cleanSecondary(const pinlp::PinRequest& primary) {
  const auto start = std::chrono::steady_clock::now();
  pinlp::DualSimplex& ds = *clean_ds_;
  const HighsLp& lp = highs_.getLp();
  const LpIndex n = lp.num_col_, m = lp.num_row_;
  ++clean_stats_.sec_runs;
  LpBasis basis;
  ds.getBasis(basis);
  if (!basis.valid || LpIndex(basis.col_status.size()) != n ||
      LpIndex(basis.row_status.size()) != m)
    return;
  ds.getColDuals(clean_sec_d_);
  ds.getRowDuals(clean_sec_y_);
  ds.getRowValues(clean_sec_r_);
  static const double fix_tol = [] {
    const char* e = std::getenv("HBS_PIN_CLEANUP_SECONDARY_TOL");
    return e ? std::atof(e) : 1e-9;
  }();
  // The branching rank reads the weighted (raw-violated) columns only: when
  // each of them is nonbasic with a nonzero reduced cost it is fixed on the
  // whole optimal face, so no face point ranks differently -- skip.
  bool movable = false;
  for (LpIndex j = 0; j < n && !movable; ++j) {
    if (lp.col_cost_[size_t(j)] == 0 || lp.col_lower_[size_t(j)] == lp.col_upper_[size_t(j)]) continue;
    movable = basis.col_status[size_t(j)] == LpBasisStatus::kBasic ||
              !(std::fabs(clean_sec_d_[size_t(j)]) > fix_tol);
  }
  if (!movable) {
    ++clean_stats_.sec_skipped;
    return;
  }
  pinlp::PinEdits& e = clean_sec_edits_;
  e.clear();
  for (LpIndex j = 0; j < n; ++j) {
    const LpBasisStatus st = basis.col_status[size_t(j)];
    if (st == LpBasisStatus::kBasic) continue;
    const double lo = lp.col_lower_[size_t(j)], up = lp.col_upper_[size_t(j)];
    if (lo == up) continue;
    const double d = clean_sec_d_[size_t(j)];
    if (!(std::fabs(d) > fix_tol)) continue;
    const double v = st == LpBasisStatus::kLower ? lo
                     : st == LpBasisStatus::kUpper ? up
                     : d > 0 ? lo : up;
    if (!std::isfinite(v)) continue;
    e.cols.push_back({j, v, v});
  }
  for (LpIndex i = 0; i < m; ++i) {
    if (basis.row_status[size_t(i)] == LpBasisStatus::kBasic) continue;
    const double lo = lp.row_lower_[size_t(i)], up = lp.row_upper_[size_t(i)];
    if (lo == up) continue;
    if (!(std::fabs(clean_sec_y_[size_t(i)]) > fix_tol)) continue;
    const double r = clean_sec_r_[size_t(i)];
    const double v = !std::isfinite(up) ? lo
                     : !std::isfinite(lo) ? up
                     : std::fabs(r - lo) <= std::fabs(r - up) ? lo : up;
    if (!std::isfinite(v)) continue;
    e.rows.push_back({i, v, v});
  }
  // Columns fixed above keep their cost (they cannot move); the cost edits
  // touch the face's free columns only.
  size_t next_fixed = 0;
  for (LpIndex j = 0; j < n; ++j) {
    if (next_fixed < e.cols.size() && e.cols[next_fixed].index == j) {
      ++next_fixed;
      continue;
    }
    const double lo = lp.col_lower_[size_t(j)], up = lp.col_upper_[size_t(j)];
    const double c = lp.col_cost_[size_t(j)];
    double c2 = 0;
    if (lo < up) c2 = lo >= 0 ? 1.0 : up <= 0 ? -1.0 : 0.0;
    // mode 2: mass of the unweighted columns only (weighted ones keep c).
    if (clean_secondary_ == 2 && c != 0) c2 = c;
    if (c2 != c) e.costs.push_back({j, c2});
  }
  clean_stats_.sec_fixed_cols += LpCount(e.cols.size());
  clean_stats_.sec_fixed_rows += LpCount(e.rows.size());
  clean_stats_.sec_costs += LpCount(e.costs.size());
  pinlp::PinRequest req = primary;
  req.method = pinlp::PinMethod::kPrimal;
  req.cutoff = kLpInf;
  const double work0 = ds.factor().iterationWork();
  const pinlp::PinResult res = ds.solve(e, req);
  // The next warm solve sends the model's bounds and costs back.
  for (const pinlp::PinBoundEdit& b : e.cols) markCleanRestore(0, b.index);
  for (const pinlp::PinBoundEdit& b : e.rows) markCleanRestore(1, b.index);
  for (const pinlp::PinCostEdit& c : e.costs) markCleanRestore(2, c.index);
  const double work = ds.factor().iterationWork();
  if (work >= work0) {
    double ticks = kPinTicksPerWorkUnit * (work - work0);
    const pinlp::BasisFactor::WorkParts d = tallyDelta(clean_tally_, ds.factor());
    const double model = modelTicks(d, res.iterations);
    tallySolve(clean_tally_, d, res.iterations, -1, ticks, model, "clean2");
    pin_gate_effort_ += ticks;  // the default charge (read only under the split)
    if (pin_ticks_model_ == 1 || pin_ticks_split_) ticks = model;
    clean_tally_.charged += ticks;
    pin_effort_ += ticks;
    clean_stats_.ticks += ticks;
  }
  clean_work_seen_ = work;
  clean_stats_.sec_iterations += res.iterations;
  clean_stats_.iterations += res.iterations;
  if (res.status != pinlp::PinStatus::kOptimal) {
    ++clean_stats_.sec_not_optimal;
    if (res.status != pinlp::PinStatus::kIterationLimit) clean_need_cold_ = true;
  } else {
    ds.getColValues(clean_sec_x_);
    double c1 = 0, c2 = 0, moved = 0;
    for (LpIndex j = 0; j < n; ++j) {
      c1 += lp.col_cost_[size_t(j)] * clean_x_[size_t(j)];
      c2 += lp.col_cost_[size_t(j)] * clean_sec_x_[size_t(j)];
      moved = std::max(moved, std::fabs(clean_sec_x_[size_t(j)] - clean_x_[size_t(j)]));
    }
    if (c2 <= c1 + 1e-9 * std::max(1.0, std::fabs(c1))) {
      ++clean_stats_.sec_accepted;
      if (moved > 0) ++clean_stats_.sec_moved;
      clean_x_.swap(clean_sec_x_);
    } else {
      ++clean_stats_.sec_objective_rejects;
    }
  }
  clean_stats_.sec_seconds +=
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

void HighsLpBackend::reportCleanLane() const {
  const PinCleanupStats& s = clean_stats_;
  std::fprintf(stderr,
               "PIN_CLEANUP solves=%lld warm=%lld cold=%lld answered=%lld not_shaped=%lld "
               "fallbacks=%lld status=opt:%lld,cutoff:%lld,infeas:%lld,iterlim:%lld,timelim:%lld,"
               "unreliable:%lld,unbounded:%lld clamped=%lld clamp_stops=%lld full_edits=%lld "
               "edits=col:%lld,row:%lld,cost:%lld iters=%lld primal_iters=%lld seconds=%.6f "
               "fallback_seconds=%.6f ticks=%.0f unreliable=",
               (long long)s.solves, (long long)s.warm, (long long)s.cold, (long long)s.answered,
               (long long)s.not_shaped, (long long)s.fallbacks, (long long)s.status[1],
               (long long)s.status[2], (long long)s.status[3], (long long)s.status[4],
               (long long)s.status[5], (long long)s.status[6], (long long)s.status[7],
               (long long)s.clamped, (long long)s.clamp_stops, (long long)s.full_edits,
               (long long)s.edits_col, (long long)s.edits_row, (long long)s.edits_cost,
               (long long)s.iterations, (long long)s.primal_iterations, s.seconds,
               s.fallback_seconds, s.ticks);
  for (int i = 1; i < int(pinlp::PinDecline::kCount); ++i)
    std::fprintf(stderr, "%s%s:%lld", i > 1 ? "," : "",
                 pinlp::pinDeclineName(pinlp::PinDecline(i)), (long long)s.unreliable[i]);
  std::fprintf(stderr, " fallback_status=");
  for (int i = 0; i < 12; ++i)
    std::fprintf(stderr, "%s%lld", i ? "," : "", (long long)s.fallback_status[i]);
  if (s.cap_declines || s.clamp_native)
    std::fprintf(stderr, " lane_cap=declines:%lld,iters:%lld clamp_native=%lld",
                 (long long)s.cap_declines, (long long)s.cap_iterations,
                 (long long)s.clamp_native);
  if (s.cold_slack)
    std::fprintf(stderr, " cold_slack=%lld cold_slack_iters=%lld cold_slack_seconds=%.6f", (long long)s.cold_slack,
                 (long long)s.cold_slack_iterations, s.cold_slack_seconds);
  if (s.primal_starts)
    std::fprintf(stderr, " primal_starts=%lld primal_start_iters=%lld primal_start_infeasible=%lld",
                 (long long)s.primal_starts, (long long)s.primal_start_iterations,
                 (long long)s.primal_start_infeasible);
  if (s.sec_runs)
    std::fprintf(stderr,
                 " secondary=runs:%lld,skipped:%lld,accepted:%lld,moved:%lld,not_optimal:%lld,obj_rejects:%lld,"
                 "iters:%lld,fixed_cols:%lld,fixed_rows:%lld,costs:%lld,seconds:%.6f",
                 (long long)s.sec_runs, (long long)s.sec_skipped, (long long)s.sec_accepted, (long long)s.sec_moved,
                 (long long)s.sec_not_optimal, (long long)s.sec_objective_rejects,
                 (long long)s.sec_iterations, (long long)s.sec_fixed_cols,
                 (long long)s.sec_fixed_rows, (long long)s.sec_costs, s.sec_seconds);
  std::fprintf(stderr, "\n");
  {
    // R23: kernel cycles of the lane engines (zero unless HBS_PIN_TIMERS=1).
    PinCleanupStats k = clean_stats_;
    if (clean_ds_) {
      const auto& c = clean_ds_->counters();
      for (int i = 0; i < 10; ++i) k.cycles[i] += double(c.cycles[i]);
      for (int i = 0; i < 7; ++i) k.primal_cycles[i] += double(c.primalCycles[i]);
      for (int i = 0; i < 20; ++i) k.extra_cycles[i] += double(c.extraCycles[i]);
      k.refactors += c.refactors;
    }
    std::fprintf(stderr, "PIN_CLEANUP_KERNEL refactors=%lld gcycles=", (long long)k.refactors);
    for (int i = 0; i < 10; ++i) std::fprintf(stderr, "%s%.3f", i ? "," : "", k.cycles[i] / 1e9);
    std::fprintf(stderr, " primal_gcycles=");
    for (int i = 0; i < 7; ++i) std::fprintf(stderr, "%s%.3f", i ? "," : "", k.primal_cycles[i] / 1e9);
    std::fprintf(stderr, " extra_gcycles=");
    for (int i = 0; i < 20; ++i) std::fprintf(stderr, "%s%.3f", i ? "," : "", k.extra_cycles[i] / 1e9);
    std::fprintf(stderr, "\n");
  }
}
