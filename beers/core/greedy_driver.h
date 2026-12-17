// -----------------------------------------------------------------------------
/// @file
/// @brief  GreedyDriver: the greedy follower-response completion and the
///         LP-point polish of its points -- the root runs, the
///         per-separation-round completion lane, the polish and the
///         rounding instance the polish and the lane's face dedup share.
///         It holds its own engine state (GreedyState, RoundingState) and
///         the shared parts of the driver context
///         (heuristic_driver_context.h): the budget, latches, results,
///         options and facts, and the candidate injector for the KKT point
///         assembly.
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_GREEDY_DRIVER_H
#define BEERS_GREEDY_DRIVER_H 1

#include <optional>
#include <vector>

#include "Highs.h"

#include <beers/core/candidate_injector.h>
#include <beers/core/heuristic_budget.h>
#include <beers/core/heuristic_driver_context.h>
#include <beers/core/heuristic_engine_state.h>
#include <beers/core/heuristic_facts.h>
#include <beers/core/heuristic_latches.h>
#include <beers/core/heuristic_options.h>
#include <beers/core/heuristic_results.h>
#include <beers/core/kkt_model.h>

namespace beers
{
  namespace core
  {
    class GreedyDriver
    {
    public:
      using Real          = KktModel::Real;
      using Index         = KktModel::Index;
      using Dimension     = KktModel::Dimension;
      using RealVector    = KktModel::RealVector;

      GreedyDriver(const KktView& v, GreedyState& greedy,
                   RoundingState& rounding,
                   const HeuristicDriverContext& ctx)
        : v_(v), greedy_(greedy), rounding_(rounding), budget_(ctx.budget),
          latches_(ctx.latches), results_(ctx.results),
          options_(ctx.options), facts_(ctx.facts), injector_(ctx.injector)
      {}

      // Greedy compute step (thread-safe: reads data_out and data_, solves
      // its own follower LP, writes only into GreedyState::engine; never
      // touches data_in or model_), so it runs on its own async thread.
      // Threshold is the host primal bound only; the final best-of decision
      // against PADM's injected objective happens in the inject step.
      bool
      greedy_compute_root(const HighsCallbackOutput* data_out);

      // The ledger's admission of a completion run (main thread, before
      // its lane starts) on the points of its round: F 1, and its cap is
      // the deadline (the completion is all-or-nothing: a truncated
      // follower LP yields no point), its charge lands on the account it
      // was admitted on and may overdraw it.  False (a skip on `row`): not
      // admitted.
      bool
      admit_completion(const RoundPoints& round, const char* row);


      // Greedy candidate step (main thread, after the compute future):
      // record its result and package the point for the manager.  The duals
      // arrive in the KKT sign convention already -- extract_duals builds
      // them that way -- so nothing is resolved here.  (A strong-duality
      // sign-flip used to live here; deleted under backlog 4.3, where it is
      // shown it could only ever have produced an inadmissible lambda.)
      HeurCandidate
      greedy_candidate(bool found, const char* tag = "[greedy-root]",
                        const char* row = "greedy-root");

      // One completion from `seed`: the ledger's admission here on the
      // main thread (admit_completion on `round`), the compute step on its
      // own thread (an aux solve on the engine thread hits the
      // thread-local scheduler mismatch; see polish_candidate), then the
      // candidate step.  Empty when the ledger refused the run (a skip on
      // `row`, nothing computed).  The one completion of the root runs and
      // of the separation-round lane.
      std::optional<HeurCandidate>
      run_completion(const HighsCallbackOutput* seed, const char* tag,
                     const char* row, const RoundPoints& round);
      // The root pass's completion: run_completion, and a refused run as
      // an empty kGreedy candidate with `tag` (no table row), which the
      // pass keeps like any other.  The separation-round lane keeps
      // nothing for a refused run.
      HeurCandidate
      complete_from(const HighsCallbackOutput* seed, const char* tag,
                    const char* row, const RoundPoints& round);


      // Polish every found candidate: assemble its full KKT vector, decode
      // sigma from it (argmin -- exact on a KKT-consistent point) and solve
      // LP(sigma); keep the best strict improvement over the incumbent
      // candidate set.  Main thread, after all compute futures.
      // Polish ONE candidate -- `src`, which the caller has just produced.
      //
      // This scanned the whole `cands` vector until 2026-09-19, because it
      // originally ran ONCE at the end of the chain, where scanning was the
      // only way to see everything.  Moving it ahead of PADM kept that shape
      // and then needed two pieces of scaffolding to constrain it: index
      // WINDOWS, so a later call would not re-polish an earlier call's
      // candidates, and a PRODUCER GATE, so it would not polish PADM's.
      // Both were artifacts of scanning a vector instead of being handed the
      // point to work on -- and the windows coupled correctness to push
      // ORDER, which is how padm-root landed in a window that never opened on
      // instances with no SD alternate seed, silently voiding an ablation.
      //
      // Called where a greedy candidate is built, on that candidate -- from
      // the primary completion and the alternate-seed completion.
      //
      // NOT from the sepa lane, which also builds [greedy-sepa] candidates
      // with producer == kGreedy and has never polished them.  That predates
      // this design and is left alone deliberately: the lane is load-bearing
      // on biella1_0_100 (deleting it cost 18x there) and wiring a polish
      // into a per-separation-round lane is a behaviour change that wants its
      // own measurement, not a drive-by.
      // PADM's are never passed, so there is nothing to gate; nothing is seen
      // twice, so there is nothing to window.
      //
      // `cands` is read ONLY for the improvement bar: keep the polish when it
      // strictly beats the best INTEGRAL candidate in hand (a fractional one
      // carries a relaxation-grade objective that would block recording the
      // feasible point the polish produces).  `round`: the points of the
      // round, for the ledger's admission.
      HeurCandidate
      polish_candidate(const HeurCandidate& src,
                       const std::vector<HeurCandidate>& cands,
                       const HighsCallbackOutput* data_out,
                       const RoundPoints& round,
                       const char* tag = "[round-cand]");
      // The polish's cap for its ledger grant: min(C, account left), then
      // the effort and wall left; never lifted above the grant.
      Real
      polish_cap(const HeuristicLedger::Grant& grant,
                 const HighsCallbackOutput* data_out) const;


      // The completion lane of kRootSepaRound (KktHeuristics::
      // sepa_round_heuristics; Options::builtin_root_heuristics), in two
      // steps so that the caller records the round's dual bound between
      // them.  sepa_round_due: the lane runs on this round -- the
      // completion is on, a point is published and its face (the pair
      // sides it decodes to) is new; it claims the face.
      // sepa_round_completion: the completion from the published point,
      // admitted on the tree's incumbent alone; its candidate is appended
      // to `cands`, and the caller then runs the round's ONE inject_best.
      bool
      sepa_round_due(const HighsCallbackOutput* data_out);
      void
      sepa_round_completion(const HighsCallbackOutput* data_out,
                            std::vector<HeurCandidate>& cands);


      // Lazy construction of the shared rounding instance.
      void
      ensure_rounding();


      // The effective bounds were adopted (KktHeuristics::
      // adopt_effective_bounds): an existing rounding instance takes them
      // or is reset, the greedy engine's LPs are updated in place.  `log`:
      // the [eff-bounds] line.
      void
      adopt_effective_bounds(bool log);

      // Deterministic fingerprint of a point, for the [round2-diff]
      // diagnostic below: FNV-1a over the raw bit patterns, so "the same
      // point" means bit-identical and nothing weaker.
      static unsigned long long
      vec_fingerprint(const RealVector& v);

      // BEERS_ROUND2_DIFF: one line per rounding FIRE with the fingerprints of
      // its input and output, so fires can be compared without a debugger.
      // This is the diagnostic that produced the producer-attribution the
      // rounding-lane decisions were made on.  stderr.
      static bool
      round2_diff_on();


    private:
      const KktView v_;
      GreedyState& greedy_;
      RoundingState& rounding_;
      HeuristicBudget& budget_;
      HeuristicLatches& latches_;
      HeuristicResults& results_;
      const HeuristicOptions& options_;
      HeuristicFacts& facts_;
      CandidateInjector& injector_;
    }; // class GreedyDriver
  } // namespace core
} // namespace beers

#endif // BEERS_GREEDY_DRIVER_H
