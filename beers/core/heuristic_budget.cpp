// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  Out-of-line bodies of HeuristicBudget (see heuristic_budget.h):
///         the heuristic ledger's arithmetic and admission, and the
///         deadline clamp (heur_budget/wall_left/heur_clock, ...).
// -----------------------------------------------------------------------------

#include <beers/core/heuristic_budget.h>

#include <algorithm>


namespace beers::core
{
HeuristicLedger&
HeuristicLedger::operator=(const HeuristicLedger& o)
      {
        if (this == &o) return *this;
        std::scoped_lock lk(mu_, o.mu_);
        work_ = o.work_;
        tree_ = o.tree_;
        p_spent_ = o.p_spent_;
        n_spent_ = o.n_spent_;
        p_root_spent_ = o.p_root_spent_;
        n_root_spent_ = o.n_root_spent_;
        n_root_excess_ = o.n_root_excess_;
        w_root_ = o.w_root_;
        return *this;
      }

void
HeuristicLedger::end_root()
      {
        std::lock_guard<std::mutex> lk(mu_);
        if (tree_) return;
        tree_ = true;
        p_root_spent_ = p_spent_;
        n_root_spent_ = n_spent_;
        // The root's no-point spend counts at most N in the tree: a run is
        // charged what it used, also past its cap (a completion has none, a
        // CLNS ladder and a PADM block solve stop only at their next limit
        // check), and that debt, tens of effort seconds on large models,
        // would close the no-point account for the rest of the solve and
        // push the no-point node runs onto the point account.
        n_root_excess_ = std::max(Real(0), n_spent_ - kNoPoint);
        w_root_ = work_;
      }

HeuristicLedger::Real
HeuristicLedger::allowance(Account a) const
      {
        std::lock_guard<std::mutex> lk(mu_);
        return allowance_(a);
      }

HeuristicLedger::Real
HeuristicLedger::allowance_(Account a) const
      {
        // The root has the offsets O (P) and N (N, no share); in the tree
        // both accounts keep what the root spent of their offset (the rest
        // lapses) plus the share q W, and a root that spent more than its
        // offset pays the excess back out of q W.
        if (a == Account::kN)
          return tree_ ? std::min(kNoPoint, std::max(n_root_spent_, kOffset))
                           + kShare * work_
                       : kNoPoint;
        const Real offset = tree_ ? std::min(kOffset, p_root_spent_)
                                  : kOffset;
        return offset + kShare * work_;
      }

HeuristicLedger::Real
HeuristicLedger::allowance_at_root_end(Account a) const
      {
        std::lock_guard<std::mutex> lk(mu_);
        if (a == Account::kN)
          return kNoPoint;
        return kOffset + kShare * std::max(Real(0), w_root_);
      }

HeuristicLedger::Real
HeuristicLedger::left(Account a) const
      {
        std::lock_guard<std::mutex> lk(mu_);
        return left_(a);
      }

HeuristicLedger::Real
HeuristicLedger::left_(Account a) const
      {
        const Real spent_here = a == Account::kN && tree_
          ? spent_(a) - n_root_excess_ : spent_(a);
        return std::max(Real(0), allowance_(a) - spent_here);
      }

HeuristicLedger::Grant
HeuristicLedger::admit(bool point_in_hand, Real floor,
                       Real per_call_cap) const
      {
        std::lock_guard<std::mutex> lk(mu_);
        Grant g;
        g.account = point_in_hand || left_(Account::kN) < floor
          ? Account::kP : Account::kN;
        const Real l = left_(g.account);
        g.admitted = l >= floor;
        g.cap = std::min(per_call_cap, l);
        g.p_left = left_(Account::kP);
        return g;
      }

HeuristicLedger::Real
HeuristicLedger::charge(const Grant& g, Real effort, Real effort_at_point)
      {
        if (!(effort > Real(0))) return Real(0);
        const Real to_n = g.account == Account::kP ? Real(0)
          : effort_at_point >= Real(0) ? std::min(effort, effort_at_point)
                                       : effort;
        std::lock_guard<std::mutex> lk(mu_);
        n_spent_ += to_n;
        p_spent_ += effort - to_n;
        return to_n;
      }

HeuristicBudget::Real
HeuristicBudget::heur_clock(const HighsCallbackOutput* d)
      {
        return util::det_effort()
          ? Real(d->synthetic_ticks) / util::det_ticks_per_sec()
          : Real(d->running_time);
      }

void
HeuristicBudget::note_callback_entry(const HighsCallbackOutput* d)
      {
        heur_wall_at_entry_ = Real(d->running_time);
        heur_wall_anchor_   = std::chrono::steady_clock::now();
        heur_wall_valid_    = true;
      }

HeuristicBudget::Real
HeuristicBudget::wall_left(const HighsCallbackOutput* d) const
      {
        const Real limit = wall_budget_ >= Real(0)
          ? wall_budget_ : bnb_time_limit;
        if (!heur_wall_valid_)              // no entry recorded: fall back to
          return limit                      // the callback's running_time
                 - Real(d->running_time);   // snapshot
        return limit - heur_wall_at_entry_
          - std::chrono::duration<Real>(
              std::chrono::steady_clock::now() - heur_wall_anchor_).count();
      }

HeuristicBudget::Real
HeuristicBudget::heur_budget(Real cap, Real floor,
                       const HighsCallbackOutput* d) const
      {
        // Keep the nominal work allowance independent of elapsed wall time.
        // Each engine separately receives the live global hard deadline.
        // Wall mode retains its optional phase-cap clamp.
        const Real tick_left = bnb_time_left(d);
        Real left = tick_left;
        if (!util::det_effort())
          {
            left = std::min(left, std::max(Real(0), wall_left(d)));
          }
        return std::max(floor, std::min(cap, left));
      }

} // namespace beers::core
