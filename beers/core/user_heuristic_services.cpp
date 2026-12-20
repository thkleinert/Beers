// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  The services a user heuristic call uses (see
///         user_heuristic_host.h): follower_response through a private
///         BilevelGreedy, submit_primal's dual completion through its own
///         LP, and the model facts the sink and the certification read
///         (objective, column count, value limit, certification floor).
// -----------------------------------------------------------------------------


#include <beers/core/user_heuristic_host.h>

#include <beers/data/aux_lp.h>

#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <utility>
#include <vector>

#include <beers/data/instance_data.h>
#include <beers/data/model_ops.h>
#include <beers/core/bilevel_greedy.h>
#include "beers/util/det_effort.hpp"

namespace beers
{
  namespace core
  {
      double
      UserHeuristicHost::user_cert_floor() const
      {
        const HighsLp& klp = v_.model.getLp();
        return kUserCertFixedTicks
          + double(klp.a_matrix_.numNz() + klp.num_col_ + klp.num_row_);
      }

      double
      UserHeuristicHost::user_value_limit() const
      {
        return double(options_.value_limit);
      }

      bool
      UserHeuristicHost::user_complete_duals(const RealVector& xy, RealVector& full,
                                             Real budget, bool tick_mode,
                                             Real* effort_used, Real wall_limit)
      {
        if (effort_used) *effort_used = tick_mode
          ? Real(kUserCertFixedTicks / util::det_ticks_per_sec()) : Real(0);
        // never start at or past the -t deadline
        if (!(wall_limit > Real(0)))
          return false;
        const InstanceData& d = v_.data;
        const Index n_primal = d.num_primal_vars;
        if (Index(xy.size()) != n_primal || !(budget > Real(0)))
          return false;
        if (!user_.user_dual_lp_)
          {
            HighsLp lp = v_.model.getLp();
            lp.integrality_.clear();
            lp.bilevel_.pairs.clear();
            lp.bilevel_.row_pairs.clear();
            // any completion: the primal block is fixed, so the objective
            // is a constant
            lp.col_cost_.assign(lp.num_col_, 0.0);
            lp.offset_ = 0.0;
            user_.user_dual_lb0_ = lp.col_lower_;
            user_.user_dual_ub0_ = lp.col_upper_;
            // silent, one thread (it is solved on its own thread below),
            // presolve off; with the node-LP engine and its control on in
            // the model's options, the engine answers it
            user_.user_dual_lp_ = ::beers::util::make_aux_lp(
                ::beers::util::aux_lp_settings(1, /*presolve_off=*/true),
                v_.model, ::beers::util::AuxLpOwner::kUserDuals);
            if (!user_.user_dual_lp_ ||
                ::beers::util::aux_lp_load(*user_.user_dual_lp_,
                                                    std::move(lp))
                  == LpReturn::kError)
              {
                user_.user_dual_lp_.reset();
                return false;
              }
          }
        BeersObjectLp& lp = *user_.user_dual_lp_;
        std::vector<double> lb(user_.user_dual_lb0_),
          ub(user_.user_dual_ub0_);
        for (Index j = 0; j < n_primal; ++j)
          lb[j] = ub[j] = xy[j];
        // Complementarity: a dual whose primal side is slack must be 0.
        // Slacks off the instance AS STORED (follower rows <=, its boxes).
        const double tol = 1e-6;
        const Index d0 = v_.first_dual_var_idx;
        const Index ul_rows = d.ul_num_primal_constraints;
        std::vector<double> act(d.ll_num_primal_constraints, 0.0),
          rhs(d.ll_num_primal_constraints, 0.0);
        for (const auto* M : {&d.C, &d.D})
          for (Count p = 0; p < M->num_nonzeros(); ++p)
            {
              const Index r = M->row(p) - ul_rows;
              if (r >= 0 && r < Index(act.size()))
                act[r] += M->value(p) * xy[M->col(p)];
            }
        for (Count p = 0; p < d.b.num_nonzeros(); ++p)
          {
            const Index r = d.b.index(p) - ul_rows;
            if (r >= 0 && r < Index(rhs.size())) rhs[r] = d.b.value(p);
          }
        auto pin = [&](Index col) {
          if (col >= 0 && col < Index(lb.size()))
            lb[col] = ub[col] = 0.0;
        };
        for (Index r = 0; r < Index(act.size()); ++r)
          if (d.constraint_sense[ul_rows + r] != '='
              && rhs[r] - act[r] > tol * std::max(1.0, std::fabs(rhs[r])))
            pin(d0 + r);
        for (Index p = 0; p < Index(d.ll_var_with_lb_idxs.size()); ++p)
          {
            const Index v = d.ll_var_with_lb_idxs[p];
            const double bnd = d.primal_vars.lb(v);
            if (xy[v] - bnd > tol * std::max(1.0, std::fabs(bnd)))
              pin(d0 + d.lb_dual_pos(p));
          }
        for (Index p = 0; p < Index(d.ll_var_with_ub_idxs.size()); ++p)
          {
            const Index v = d.ll_var_with_ub_idxs[p];
            const double bnd = d.primal_vars.ub(v);
            if (bnd - xy[v] > tol * std::max(1.0, std::fabs(bnd)))
              pin(d0 + d.ub_dual_pos(p));
          }
        for (Index j = 0; j < Index(lb.size()); ++j)
          if (lb[j] > ub[j]) return false;   // fixed primal outside its box
        // A refused update leaves the LP at the PREVIOUS request's bounds:
        // solving it would hand back that earlier point as this one.
        if (lp.highs().changeColsBounds(0, HighsInt(lb.size()) - 1, lb.data(),
                                        ub.data()) != HighsStatus::kOk)
          return false;
        // budget: work units (det) with the built-ins' wall safety net, or
        // wall; both per solve
        LpSolveRequest request;
        request.hints = ::beers::util::aux_lp_hints(lp);
        double wall = double(budget);
        const double t0 = lp.effort();
        if (tick_mode)
          {
            request.work_limit =
              std::max(1.0, double(budget) * util::det_ticks_per_sec());
            wall = double(wall_limit);
          }
        request.time_limit = std::min(wall, double(wall_limit));
        LpSolveResult result;
        result.status = LpStatus::kError;
        BeersObjectLp* lpp = &lp;
        // the service thread: never an aux solve on the engine thread
        try { user_.user_service_thread_.run([lpp, &request, &result] {
                lpp->solve(request, result); }); }
        catch (const std::exception&) { result.status = LpStatus::kError; }
        if (tick_mode && effort_used)
          *effort_used = Real((lp.effort() - t0 + kUserCertFixedTicks)
                             / util::det_ticks_per_sec());
        if (result.status != LpStatus::kOptimal)
          return false;
        full = lp.colValues();
        return Index(full.size()) == num_kkt_cols();
      }

      UserHeuristicHost::Index
      UserHeuristicHost::num_kkt_cols() const
      {
        return ::beers::util::hgs_num_vars(v_.model);
      }

      UserHeuristicHost::Real
      UserHeuristicHost::kkt_objective(const RealVector& full) const
      {
        const HighsLp& lp = v_.model.getLp();
        Real v = Real(lp.offset_);
        const Index n = std::min(Index(full.size()), Index(lp.col_cost_.size()));
        for (Index j = 0; j < n; ++j)
          v += Real(lp.col_cost_[j]) * full[j];
        return v;
      }

      FollowerResponse
      UserHeuristicHost::user_follower_response(
        const RealVector& x, const HighsCallbackOutput* data_out,
        Real wall_cap, bool tick_mode, Real* effort_used)
      {
        if (effort_used) *effort_used = tick_mode
          ? Real(kUserCertFixedTicks / util::det_ticks_per_sec()) : Real(0);
        FollowerResponse fr;
        if (Index(x.size()) != v_.data.ul_num_primal_vars)
          return fr;
        for (const Real v : x)
          if (!std::isfinite(v)) return fr;
        if (!(wall_cap > Real(0)))
          {
            // the call's time is up: no LP is started at all
            fr.status = FollowerResponse::Status::kFailed;
            return fr;
          }
        if (!user_.user_greedy_)
          {
            // Built on the first request only: a solve whose heuristics
            // never ask pays nothing.
            user_.user_greedy_.reset(
              new GreedyHeuristic(v_.model, v_.data, v_.greedy_dom_shift()));
            user_.user_greedy_->set_hpr_fallback(false);
            // and never the EFFECTIVE bounds (adopt_effective_bounds): they
            // are consequences of the whole KKT model, leader rows included,
            // valid only where a bilevel-feasible point exists.  At another
            // leader they can cut off the follower's optimum, and this
            // service answers "the follower's optimum at x", certified by
            // nothing downstream -- a built-in candidate is re-certified,
            // a response is handed straight to user code.  The model's own
            // bounds stay: bilevel presolve pins follow the regime rule
            // (follower rows and boxes only).
            const double gate_tol = options_.feasibility_tol;
            user_.user_greedy_->set_gate_tolerance(Real(gate_tol));
          }
        if (!user_.user_greedy_->ok())
          return fr;
        // the time actually left -- no floor: below a usable minimum the
        // LP is not started at all.  TICK mode (BEERS_DETERMINISTIC):
        // `wall_cap` is the call's remaining EFFORT budget, enforced in
        // simplex ticks on every LP the response solves, and the wall limit
        // is only a safety net: the -t wall left.  Wall mode: the smaller
        // of the budget and the -t wall left.
        Real cap = wall_cap;
        double tick_budget = 0.0;
        if (tick_mode)
          {
            tick_budget = double(wall_cap) * util::det_ticks_per_sec();
            if (!(tick_budget >= 1.0))
              {
                fr.status = FollowerResponse::Status::kFailed;
                return fr;
              }
            cap = std::numeric_limits<Real>::infinity();
          }
        if (data_out)
          cap = std::min(cap, budget_.wall_left(data_out));
        if (!(cap >= Real(1e-3)))
          {
            fr.status = FollowerResponse::Status::kFailed;
            return fr;
          }
        user_.user_greedy_->set_wall_deadline(cap);
        user_.user_greedy_->set_tick_budget(tick_budget);
        // the service thread: an aux solve on the engine thread hits the
        // thread-local scheduler mismatch (see polish_candidate)
        GreedyHeuristic* g = user_.user_greedy_.get();
        const Real nominal_cap = tick_mode ? wall_cap : cap;
        bool ok = false;
        try { user_.user_service_thread_.run([g, &x, nominal_cap, &ok] {
                ok = g->run(x, nominal_cap); }); }
        catch (const std::exception&) { ok = false; }
        if (tick_mode && effort_used)
          // A policy admission charge also bounds repeated zero-pivot services.
          // It is not a calibration of wall time or a cross-solver unit.
          *effort_used = Real((g->ticks_used() + kUserCertFixedTicks)
                             / util::det_ticks_per_sec());
        user_.user_greedy_->set_tick_budget(0.0);
        fr.status = FollowerResponse::Status::kFailed;
        if (!ok)
          return fr;
        const RealVector& xy = g->best_primal();
        const Index ul = v_.data.ul_num_primal_vars;
        const Index n = v_.data.num_primal_vars;
        if (Index(xy.size()) < n)
          return fr;
        fr.status = FollowerResponse::Status::kOk;
        fr.leader.assign(xy.begin(), xy.begin() + ul);
        fr.y.assign(xy.begin() + ul, xy.begin() + n);
        fr.duals = g->best_duals();
        // greedy's objective is the linear part only: add the leader
        // objective CONSTANT, as leader_objective_value, the KKT objective
        // and the incumbent do
        fr.leader_objective = double(g->best_obj()) + double(v_.data.ul_obj_const);
        return fr;
      }

  } // namespace core
} // namespace beers
