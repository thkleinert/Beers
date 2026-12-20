// Beers: Bilevel Exact and Extensible Research Solver
// Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
// Available under the MIT License; see the top-level LICENSE.txt.
// SPDX-License-Identifier: MIT

// -----------------------------------------------------------------------------
/// @file
/// @brief  UserHeurSink bodies (see user_heuristic_call.h): the checks of a
///         submission, the dual completion of submit_primal, the follower
///         response of submit_leader, and the offer -- queued at the root,
///         certified at once at a node.
// -----------------------------------------------------------------------------

#include <beers/core/user_heuristic_call.h>

#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "beers/util/det_effort.hpp"

namespace beers
{
  namespace core
  {
    namespace user_heuristic
    {
      namespace
      {
        bool all_finite(const std::vector<double>& v)
        {
          for (const double a : v)
            if (!std::isfinite(a)) return false;
          return true;
        }
      }  // namespace

      UserHeurSink::UserHeurSink(UserHeuristicHost& h, CandidateInjector& inj,
                                 const UserHeuristicState::UserHeuristic& u,
                                 const UserHeurContext& ctx,
                                 HighsCallbackInput* in,
                                 std::vector<HeurCandidate>* buffer)
        : h_(h), inj_(inj), u_(u), ctx_(ctx), in_(in), buffer_(buffer)
      {
        if (!buffer_ && in_ && in_->user_has_solution
            && int(in_->user_solution.size()) == ctx_.n_kkt
            && all_finite(in_->user_solution))
          {
            // A point an earlier node engine armed in this callback:
            // the bar to beat, and the point to restore after a
            // rejection.
            armed_ = in_->user_solution;
            armed_src_ = in_->user_solution_source;
            armed_letter_ = in_->user_solution_letter;
            armed_obj_ = h_.kkt_objective(armed_);
          }
      }

      SubmitStatus
      UserHeurSink::submit_kkt(const std::vector<double>& full)
      {
        if (int(full.size()) != ctx_.n_kkt)
          return invalid("submit_kkt: expected " +
                         std::to_string(ctx_.n_kkt) + " entries, got " +
                         std::to_string(full.size()));
        if (!values_ok(full))
          return invalid("submit_kkt: " + bad_value_text());
        return offer(full);
      }

      SubmitStatus
      UserHeurSink::submit_primal(const std::vector<double>& x,
                                  const std::vector<double>& y)
      {
        const BilevelHeuristicContext::InstanceData& d = *ctx_.data;
        if (int(x.size()) != d.ul_num_primal_vars
            || int(y.size()) != d.ll_num_primal_vars)
          return invalid("submit_primal: expected |x| = " +
                         std::to_string(d.ul_num_primal_vars) +
                         " and |y| = " +
                         std::to_string(d.ll_num_primal_vars));
        if (!values_ok(x) || !values_ok(y))
          return invalid("submit_primal: " + bad_value_text());
        std::vector<double> xy(x);
        xy.insert(xy.end(), y.begin(), y.end());
        // The duals are COMPLETED here, by an LP at the fixed primal
        // point (user_complete_duals), not left to the certifier's dual
        // repair, so a primal-only submission does not depend on that
        // repair finding duals from zeros.  The completed vector still
        // goes through the full certification.
        // The -t deadline binds in both modes: in det mode the tick
        // account alone would let the completion start (or run) past it.
        const double deadline = ctx_.deadline_left();
        if (deadline <= 0.0)
          return reject("submit_primal: no wall time left before the "
                        "time limit");
        if (ctx_.det ? ctx_.effort_left <= 0.0 : ctx_.time_left() <= 0.0)
          return reject("submit_primal: no time left for the dual "
                        "completion");
        std::vector<double> full;
        UserHeuristicHost::Real used = UserHeuristicHost::Real(0);
        const bool ok = h_.user_complete_duals(
          xy, full,
          UserHeuristicHost::Real(ctx_.det ? ctx_.effort_left
                                           : ctx_.time_left()),
          ctx_.det, &used, UserHeuristicHost::Real(deadline));
        if (ctx_.det) ctx_.effort_left -= double(used);
        if (!ok)
          return reject("submit_primal: no KKT completion at this (x, y) "
                        "-- y is not a follower optimum at x, or the point "
                        "violates a row or bound (or the budget ran out)");
        return offer(std::move(full));
      }

      SubmitStatus
      UserHeurSink::submit_leader(const std::vector<double>& x)
      {
        const BilevelHeuristicContext::InstanceData& d = *ctx_.data;
        if (int(x.size()) != d.ul_num_primal_vars)
          return invalid("submit_leader: expected |x| = " +
                         std::to_string(d.ul_num_primal_vars));
        if (!values_ok(x))
          return invalid("submit_leader: " + bad_value_text());
        if (ctx_.det ? ctx_.effort_left <= 0.0 : ctx_.time_left() <= 0.0)
          return reject("submit_leader: no time left for the follower "
                        "response");
        const FollowerResponse fr = ctx_.follower_response(x);
        if (fr.status != FollowerResponse::Status::kOk)
          return reject("submit_leader: no bilevel-feasible follower "
                        "response at this leader");
        // the response's leader: x rounded / clamped to its box
        std::vector<double> xy(fr.leader);
        xy.insert(xy.end(), fr.y.begin(), fr.y.end());
        return offer(inj_.assemble_kkt_solution(xy, fr.duals));
      }

      bool
      UserHeurSink::values_ok(const std::vector<double>& v) const
      {
        const double lim = h_.user_value_limit();
        for (const double a : v)
          if (!std::isfinite(a) || std::fabs(a) >= lim) return false;
        return true;
      }

      std::string
      UserHeurSink::bad_value_text() const
      {
        std::ostringstream o;
        o << "non-finite entry or |value| >= infinite_bound ("
          << h_.user_value_limit() << ")";
        return o.str();
      }

      SubmitStatus
      UserHeurSink::invalid(const std::string& why)
      {
        reason_ = why;
        return SubmitStatus::kInvalid;
      }

      SubmitStatus
      UserHeurSink::reject(const std::string& why)
      {
        reason_ = why;
        return SubmitStatus::kRejected;
      }

      SubmitStatus
      UserHeurSink::offer(std::vector<double> full)
      {
        HeurCandidate c;
        c.producer = HeurCandidate::Producer::kUser;
        c.tag = u_.tag.c_str();
        c.letter = u_.letter;
        c.found = true;
        c.obj = h_.kkt_objective(full);
        c.full = std::move(full);
        found_ = true;
        best_ = std::min(best_, double(c.obj));
        // The integrality pre-gate every candidate passes: a fractional
        // integer column is a PRIMAL fault no repair can reach.
        if (!inj_.point_integral(c.full))
          return reject("fractional on the model's integer columns");
        if (buffer_)
          {
            buffer_->push_back(std::move(c));
            reason_.clear();
            return SubmitStatus::kQueued;
          }
        // NODE: only a point better than everything in hand can become
        // the incumbent (addIncumbent declines the rest anyway).
        double bar = ctx_.incumbent_objective();
        if (!armed_.empty()) bar = std::min(bar, armed_obj_);
        if (std::isfinite(bar)
            && !(c.obj < bar - 1e-9 * std::max(1.0, std::fabs(bar))))
          return reject("does not improve the incumbent");
        // The node's limits: the per-call count is the root's
        // (kUserMaxCertifications); the budget is the call's own --
        // under BEERS_DETERMINISTIC its effort account, charged below
        // with the certification's work (repair LP ticks + the
        // per-certification floor, re-arming included), else the call's
        // time_left(). Unlike the root's slot-end certification
        // (run_user_heuristic) there is no exemption for the first point
        // and no separate allowance for certifying, and the
        // deterministic gate does not look at the -t deadline (the
        // effort account bounds it).
        if (certified_ >= CandidateInjector::kUserMaxCertifications)
          return reject("certification limit reached ("
                        + std::to_string(
                            CandidateInjector::kUserMaxCertifications)
                        + " per call)");
        if (ctx_.det ? ctx_.effort_left <= 0.0 : ctx_.time_left() <= 0.0)
          return reject("no budget left for the certification");
        ++certified_;
        const double cert0 = in_->user_solution_cert_ticks;
        int tries = 1;
        const bool accepted_now = inj_.try_candidate(c, in_);
        if (!accepted_now && !armed_.empty())
          {
            // the rejection disarmed the buffer: restore the best point
            in_->user_solution_source = armed_src_;
            in_->user_solution_letter = armed_letter_;
            in_->trySolution(HighsInt(armed_.size()), armed_.data());
            ++tries;
          }
        if (ctx_.det)
          ctx_.effort_left -=
            (in_->user_solution_cert_ticks - cert0
             + tries * h_.user_cert_floor()) / util::det_ticks_per_sec();
        if (accepted_now)
          {
            armed_ = c.full;
            armed_obj_ = c.obj;
            armed_src_ = in_->user_solution_source;
            armed_letter_ = in_->user_solution_letter;
            ++accepted_;
            accepted_obj_ = c.obj;
            reason_.clear();
            return SubmitStatus::kAccepted;
          }
        return reject("refused by the certification gate "
                      "(bounds, rows, integrality or complementarity)");
      }
    } // namespace user_heuristic
  } // namespace core
} // namespace beers
