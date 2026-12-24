// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The context and the sink of ONE user heuristic call
///         (bilevel_heuristic.h): UserHeurContext, what the call reads
///         (model, pairs, bounds, call data, its time and effort account,
///         the follower_response service), and UserHeurSink, where its
///         submissions go (queued as kUser candidates at the root, certified
///         at once at a node).
///
///         Both are plain objects built per CALL by
///         UserHeuristicHost::run_user_heuristic (which reads the
///         reformulation through its view and hands them pointers): they
///         die with the call, which is the "do not retain" contract of the
///         public header.
// -----------------------------------------------------------------------------

#ifndef BEERS_USER_HEURISTIC_CALL_H
#define BEERS_USER_HEURISTIC_CALL_H 1

#include <algorithm>
#include <chrono>
#include <cmath>
#include <functional>
#include <limits>
#include <string>
#include <vector>

#include "beers/lp_data/Highs.h"

#include <beers/core/bilevel_heuristic.h>
#include <beers/core/candidate_injector.h>
#include <beers/core/user_heuristic_host.h>

namespace beers
{
  namespace core
  {
    namespace user_heuristic
    {
      using UserPair = BilevelHeuristicContext::Pair;

      class UserHeurContext final : public BilevelHeuristicContext
      {
      public:
        const InstanceData* data = nullptr;
        const Highs* model = nullptr;
        int n_kkt = 0;
        int first_dual = 0;
        const std::vector<UserPair>* col_pairs = nullptr;
        const std::vector<UserPair>* row_pairs_v = nullptr;
        const std::vector<double>* eff_lb = nullptr;   // null: model bounds
        const std::vector<double>* eff_ub = nullptr;
        const HighsCallbackOutput* d = nullptr;        // null: no call data
        HeuristicCallPoint cp = HeuristicCallPoint::kRoot;
        int depth = 0;
        double cap = 0.0;          // own wall cap, seconds from t0
        double wall_left = 0.0;    // -t deadline, seconds from t0
        double effort = 0.0;
        bool det = false;
        std::chrono::steady_clock::time_point t0;
        // (leader, budget, tick mode, out: effort used)
        std::function<FollowerResponse(const std::vector<double>&, double,
                                       bool, double*)>
          fr;
        // BEERS_DETERMINISTIC: the call's DETERMINISTIC account, in effort
        // seconds -- the cap, drawn down by the solver's own work for this
        // call (follower_response LPs, certification LPs), never by the
        // user's wall time.  Mutable: the services charge it.
        mutable double effort_left = 0.0;

        HeuristicCallPoint call_point() const override { return cp; }
        int node_depth() const override { return depth; }
        const InstanceData& instance() const override { return *data; }
        int num_kkt_cols() const override { return n_kkt; }
        int first_dual_col() const override { return first_dual; }
        const std::vector<UserPair>& column_pairs() const override
        { return *col_pairs; }
        const std::vector<UserPair>& row_pairs() const override
        { return *row_pairs_v; }
        const std::vector<double>& lp_point() const override
        {
          static const std::vector<double> none;
          return d && int(d->mip_solution.size()) == n_kkt
            ? d->mip_solution : none;
        }
        const std::vector<double>& alt_lp_point() const override
        {
          static const std::vector<double> none;
          return d && int(d->mip_solution_alt.size()) == n_kkt
            ? d->mip_solution_alt : none;
        }
        double incumbent_objective() const override
        {
          return d && std::fabs(d->mip_primal_bound) < 1e30
            ? d->mip_primal_bound
            : std::numeric_limits<double>::infinity();
        }
        double dual_bound() const override
        {
          return d && std::fabs(d->mip_dual_bound) < 1e30
            ? d->mip_dual_bound
            : -std::numeric_limits<double>::infinity();
        }
        bool has_valid_bounds() const override { return eff_lb != nullptr; }
        double col_lower(int j) const override
        {
          if (j < 0 || j >= n_kkt) return -kHighsInf;
          return eff_lb ? (*eff_lb)[j] : model->getLp().col_lower_[j];
        }
        double col_upper(int j) const override
        {
          if (j < 0 || j >= n_kkt) return kHighsInf;
          return eff_ub ? (*eff_ub)[j] : model->getLp().col_upper_[j];
        }
        bool is_integer(int j) const override
        {
          const HighsLp& lp = model->getLp();
          return j >= 0 && j < int(lp.integrality_.size())
            && lp.integrality_[j] != HighsVarType::kContinuous;
        }
        double elapsed() const
        {
          return std::chrono::duration<double>(
            std::chrono::steady_clock::now() - t0).count();
        }
        double time_left() const override
        {
          if (det) return std::max(0.0, effort_left);
          return std::max(0.0, std::min(cap, wall_left) - elapsed());
        }
        bool should_stop() const override
        { return time_left() <= 0.0 || deadline_left() <= 0.0; }
        // Wall seconds left before the -t deadline, whatever the cap.
        double deadline_left() const
        {
          return std::max(0.0, wall_left - elapsed());
        }
        double effort_budget() const override { return effort; }
        bool deterministic() const override { return det; }
        FollowerResponse
        follower_response(const std::vector<double>& x) const override
        {
          if (!fr) return FollowerResponse();
          if (det)
            {
              // ticks, against the call's deterministic account
              double used = 0.0;
              FollowerResponse r = fr(x, effort_left, true, &used);
              effort_left -= used;
              return r;
            }
          return fr(x, time_left(), false, nullptr);
        }
      };

      // ROOT mode (buffer != nullptr): every submission is queued as a
      // kUser candidate for the round's inject_best.  NODE mode: every
      // submission is certified at once; the best accepted point is kept
      // ARMED (the callback buffer holds one point, and a rejected offer
      // disarms whatever was armed -- see HighsCallbackInput::trySolution)
      // by re-offering it after a rejection.
      class UserHeurSink final : public BilevelCandidateSink
      {
      public:
        UserHeurSink(UserHeuristicHost& h, CandidateInjector& inj,
                     const UserHeuristicState::UserHeuristic& u,
                     const UserHeurContext& ctx, HighsCallbackInput* in,
                     std::vector<HeurCandidate>* buffer);

        SubmitStatus submit_kkt(const std::vector<double>& full) override;
        SubmitStatus submit_primal(const std::vector<double>& x,
                                   const std::vector<double>& y) override;
        SubmitStatus submit_leader(const std::vector<double>& x) override;

        const std::string& last_reason() const override { return reason_; }

        bool found() const { return found_; }
        double best_obj() const { return best_; }
        int accepted() const { return accepted_; }
        double accepted_obj() const { return accepted_obj_; }

      private:
        // Finite AND below the model's infinite_bound: the solver object reads
        // a value at or beyond it as an infinite bound, so it is never a point.
        bool values_ok(const std::vector<double>& v) const;
        std::string bad_value_text() const;

        SubmitStatus invalid(const std::string& why);
        SubmitStatus reject(const std::string& why);
        // ROOT: queue; NODE: the improvement bar, the per-call
        // certification limit and budget, the gate, the re-arm.
        SubmitStatus offer(std::vector<double> full);

        UserHeuristicHost& h_;
        CandidateInjector& inj_;
        const UserHeuristicState::UserHeuristic& u_;
        const UserHeurContext& ctx_;
        HighsCallbackInput* in_;
        std::vector<HeurCandidate>* buffer_;
        std::string reason_;
        bool found_ = false;
        double best_ = 1e300;
        int accepted_ = 0;
        int certified_ = 0;   // node certifications this call
        double accepted_obj_ = 1e300;
        std::vector<double> armed_;
        double armed_obj_ = 1e300;
        int armed_src_ = -1;
        char armed_letter_ = 0;
      };
    } // namespace user_heuristic
  } // namespace core
} // namespace beers

#endif // BEERS_USER_HEURISTIC_CALL_H
