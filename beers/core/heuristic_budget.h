// -----------------------------------------------------------------------------
/// @file
/// @brief  HeuristicBudget: the time and effort budget of the KKT heuristics.
///         The heuristic ledger of the solve (HeuristicLedger: one for the
///         built-in engines, one for the user heuristics), the -t deadline
///         the caps are clamped to, the hard wall allowance after
///         preparation with its callback-entry anchor, and the cap formula
///         every engine uses.  One member of HeuristicManager (`budget`).
///
/// @author  Thomas Kleinert
// -----------------------------------------------------------------------------

#ifndef BEERS_HEURISTIC_BUDGET_H
#define BEERS_HEURISTIC_BUDGET_H 1

#include <chrono>
#include <mutex>

#include "lp_data/HighsCallback.h"

#include <beers/util/det_effort.hpp>

namespace beers { namespace core {
  // ---- The heuristic ledger (issue #461) ---------------------------------
  // One per solve; nothing in it is reset per pass or at a restart.  Unit:
  // effort seconds, what the engines charge (BEERS_TICKS_PER_SEC work units
  // under BEERS_DETERMINISTIC, wall seconds otherwise).  Reference: W, the
  // solve's own work so far with every heuristic excluded (beers/bnb/
  // SolveWork.h), handed over by the MIP solver before every heuristic call
  // (MipHeuristicHook::noteSolveWork), in effort seconds of ticks in both
  // modes.  Two accounts:
  //   P, a point in hand (heuristicPointInHand): O + q W during the root,
  //      min(O, P spent at the end of the root) + q W in the tree -- the
  //      unused offset lapses at the end of the root, and a root that spent
  //      more than O pays the excess back out of the tree's share;
  //   N, no point in hand: the offset N and no share during the root,
  //      min(N, max(N spent at the end of the root, O)) + q W in the tree
  //      -- the root keeps the whole N for the run that finds the first
  //      point; in the tree a no-point run keeps at least O however little
  //      the root spent (root heuristics off, the user ledger).
  // A call is admitted at its start (admit) and charged at its end
  // (charge); nothing pauses or resumes.  Design: docs/heuristics.md, "The
  // heuristic ledger".  Thread-safe: at -j >= 2 the stock heuristics of the
  // tree workers are admitted and charged while the bilevel engines draw
  // the same ledger on the solving thread, so every member takes the lock.
  struct HeuristicLedger
  {
      using Real = double;
      HeuristicLedger() = default;
      HeuristicLedger(const HeuristicLedger& o) { *this = o; }
      HeuristicLedger& operator=(const HeuristicLedger& o);
      enum class Account { kP = 0, kN = 1 };

      // The rule's constants (one value each, no option).
      static constexpr Real kOffset = Real(5);       // O
      static constexpr Real kShare = Real(0.05);     // q
      static constexpr Real kNoPoint = Real(45);     // N

      // What a call is granted at its start: its account, whether it may
      // run, its cap (min(C_h, left), fixed now), and for a run that may
      // find a point on N, what P has left for the rest of it.
      struct Grant
      {
        Account account = Account::kP;
        bool admitted = false;
        Real cap = Real(0);
        Real p_left = Real(0);
      };

      // The last W handed over (effort seconds).
      void note_work(Real w)
      { std::lock_guard<std::mutex> lk(mu_); if (w > work_) work_ = w; }
      Real work() const
      { std::lock_guard<std::mutex> lk(mu_); return work_; }
      // The end of the first root evaluation: the root's P spend is
      // recorded and the tree's allowance takes over.  Once per solve.
      void end_root();
      bool in_tree() const
      { std::lock_guard<std::mutex> lk(mu_); return tree_; }

      Real allowance(Account a) const;
      Real spent(Account a) const
      { std::lock_guard<std::mutex> lk(mu_); return spent_(a); }
      Real left(Account a) const;

      // Admission of a call with `point_in_hand`, its minimum F to start
      // and its per-call cap C (+inf: none): with a point it draws P;
      // without one N while N has F left, else P.  Admitted only if its
      // account has at least F left.
      Grant admit(bool point_in_hand, Real floor, Real per_call_cap) const;
      // The charge of a call when it ends: `effort` in its account, or for
      // a run that started on N and found a point, `to_n` on N and the
      // rest on P.
      void charge(const Grant& g, Real effort);
      void charge_split(Real to_n, Real to_p);

      // Root-end snapshot for the report: allowance, spent, left per
      // account (-1: the root has not ended).
      Real p_spent_at_root_end() const
      { std::lock_guard<std::mutex> lk(mu_); return p_root_spent_; }
      Real n_spent_at_root_end() const
      { std::lock_guard<std::mutex> lk(mu_); return n_root_spent_; }
      Real w_at_root_end() const
      { std::lock_guard<std::mutex> lk(mu_); return w_root_; }
      Real allowance_at_root_end(Account a) const;
      // The root's N spend above N that the tree does not count (left(kN)
      // is max(0, allowance - spent + this)); 0 until the root ends.
      Real n_forgiven() const
      { std::lock_guard<std::mutex> lk(mu_); return n_root_excess_; }

    private:
      // The bodies, with the lock held.
      Real spent_(Account a) const
      { return a == Account::kP ? p_spent_ : n_spent_; }
      Real allowance_(Account a) const;
      Real left_(Account a) const;

      mutable std::mutex mu_;
      Real work_ = Real(0);
      bool tree_ = false;
      Real p_spent_ = Real(0);
      Real n_spent_ = Real(0);
      Real p_root_spent_ = Real(-1);
      Real n_root_spent_ = Real(-1);
      Real n_root_excess_ = Real(0);   // root N spend above N (not carried)
      Real w_root_ = Real(-1);
  };

  struct HeuristicBudget
  {
      using Real = double;

      // The solve-wide heuristic budget, in seconds: -t as given, in every
      // mode.  In wall mode (BEERS_DETERMINISTIC=0) bnb_time_limit is
      // re-based to -t minus the WALL preparation time
      // (set_budget_after_preparation), so a budget sized from it varies
      // with machine load; in deterministic mode it stays -t.
      // SolverHeuristics::setup_root_heuristics sets it from its options.
      Real  bnb_time_limit  = Real(3600);

      // Wall-clock anchor for wall_left(); see note_callback_entry.
      // Hard wall allowance after preparation; distinct from nominal work caps.
      Real wall_budget_ = Real(-1);
      void set_budget_after_preparation(Real remaining_wall)
      {
        wall_budget_ = remaining_wall;
        if (!util::det_effort()) bnb_time_limit = remaining_wall;
      }
      Real heur_wall_at_entry_ = Real(0);
      std::chrono::steady_clock::time_point heur_wall_anchor_{};
      bool heur_wall_valid_ = false;

      // The ledger of the built-in engines and that of the registered user
      // heuristics (same rule, independent accounts).
      HeuristicLedger ledger;
      HeuristicLedger user_ledger;
      // --- Deterministic effort accounting (BEERS_DETERMINISTIC=1) ---------
      // In deterministic mode the wall-clock heuristic budgets are driven by
      // cumulative simplex WORK instead (synthetic_ticks, converted to
      // second-equivalents so every existing constant keeps its meaning).
      // (why ticks, calibration measurements: docs/determinism.md and
      //  det_effort.hpp)
      // "Elapsed", in the seconds every existing budget is written in.
      static Real heur_clock(const HighsCallbackOutput* d);
      // Effort left in the whole B&B budget, in the same seconds every
      // heuristic cap is written in.  ALWAYS via heur_clock, never via
      // d->running_time: under BEERS_DETERMINISTIC (default on) the caps are
      // tick-denominated, and a wall read here lets machine speed decide
      // whether a heuristic fires and thus reshapes the tree.  That is not
      // hypothetical -- backlog 3.3 is a wall-clock quantity clamping a tick
      // budget, and the xu coin-flip was a wall race in exactly this spot.
      Real bnb_time_left(const HighsCallbackOutput* d) const
      { return bnb_time_limit - heur_clock(d); }

      // ---- THE ONE definition of "wall time left" ------------------------
      //
      // d->running_time is written ONCE per callback, at
      // BranchAndBoundData::setCallbackDataOut, immediately before the
      // callback is invoked.  It does NOT advance while the chain runs, and
      // the chain runs for minutes.  Every wall cap of the form
      //   bnb_time_limit - d->running_time
      // is therefore correct for the FIRST engine and stale for every engine
      // after it: the subtrahend is time already spent, so the clamp stops
      // binding exactly when it is needed.
      //
      // Measured shape of the bug (-t 300, callback entry at running_time
      // 20 s): the completion burns 150 s and finds nothing, so nothing
      // latches; padm_run_root is then handed min_cap = bnb_time_left and a
      // wall_cap of 300 - 20 = 280 s, counted from when PADM STARTS -- i.e.
      // PADM begins at wall 170 s holding a 280 s deadline.  Worst-case
      // overrun is one whole bnb_time_limit.
      //
      // The correction already existed as a lambda local to
      // RootHeuristicPass::run and could not be reached from padm_run_root,
      // greedy_compute_root or heur_budget (different function, different
      // class), which is exactly why it was applied once and never
      // propagated.  It lives here now and there is ONE of it.
      //
      // FRAME OF REFERENCE (checked, not assumed): bnb_time_limit is re-based
      // to `-t minus preparation` by set_heuristic_time_budget, and
      // running_time is the HiGHS MIP timer, which starts after prep.  Both
      // sides measure from the same origin, so the subtraction is sound --
      // the defect was only ever the stale read.
      //
      // WALL, deliberately, and NOT via heur_clock: this is the user's
      // -t contract, which is a wall-clock promise.  It is a CLAMP on top of
      // the tick-denominated budgets, never a substitute for them -- it can
      // only ever shorten a cap, so it cannot make a heuristic fire that the
      // deterministic budget would not have fired.
      void note_callback_entry(const HighsCallbackOutput* d);

      Real wall_left(const HighsCallbackOutput* d) const;

      // The heuristic cap formula: an engine's own cap, clamped against the
      // effort left, floored so a nearly-exhausted budget still buys one
      // usable attempt rather than a degenerate zero-length run.  Written out
      // by hand at seven sites before this; the floor is the part that varies
      // (1s everywhere except DVS's 0), so it is a parameter.
      Real heur_budget(Real cap, Real floor,
                       const HighsCallbackOutput* d) const;

  };

}}  // namespace beers::core

#endif  // BEERS_HEURISTIC_BUDGET_H
