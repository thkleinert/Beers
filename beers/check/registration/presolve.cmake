# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

# ---------------------------------------------------------------------------
# Presolve
#
# The bilevel presolve and its lower- and upper-level reductions on
# synthetic instances, under both relaxations.
#
# Included by beers/check/CMakeLists.txt; the helpers are in helpers.cmake.
# ---------------------------------------------------------------------------

# Fractional bounds on integer leader columns.  UL row
# X1 + 11 X2 >= 9 with X1 in [4, 7] and X2 in {0, 1}; the follower row
# X1 + Y <= 5 with Y >= 1 forces X1 = 4, so X2 = 1 and the mip-lp optimum
# of min X1 + X2 is 5.  The X2 lower bound 2/11 comes from the leader FBBT
# (_fbbt) or from the file itself (_frac).  Read unrounded, presolve's
# coefficient strengthening turns the row into X1 + 3 X2 >= 7.545, which
# cuts off (4, 1), and mip-lp reported Infeasible.  The lp-lp control keeps
# the continuous leader: its optimum 4 + 5/11 must not be rounded away.
beers_instance_test(beers_synth_intbound_fbbt_miplp
  "synthetic/synth_intbound_fbbt" 30
  --relaxation mip-lp --threads 1 --require-optimal)
beers_instance_test(beers_synth_intbound_frac_miplp
  "synthetic/synth_intbound_frac" 30
  --relaxation mip-lp --threads 1 --require-optimal)
beers_instance_test(beers_synth_intbound_fbbt_lplp
  "synthetic/synth_intbound_fbbt" 30
  --threads 1 --require-optimal)

# A follower row's dual that is small but not zero (solver_flow.md, section
# 2).  One instance for each place that asks whether such a dual is zero; with
# the plain tolerance at that place the run ends with a wrong answer or none.
#   implied        the bound the stationarity rows imply (tightening)
#   small          the dual side of the pair is resolved; its row may be deleted
#   positive       the dual, deleted at a value of 1e-8, is positive
#   remap          the pair is handed to the presolved model
#   scale          the same, for a column the final scaling changed
#   scale_release  the release after the final scaling
# Duality fixing would settle some of the followers and is off.
foreach(_case "implied lp-lp" "implied mip-lp" "small lp-lp" "small mip-lp"
              "positive lp-lp" "remap lp-lp" "scale lp-lp"
              "scale_release mip-lp")
  separate_arguments(_case)
  list(GET _case 0 _name)
  list(GET _case 1 _relax)
  string(REPLACE "-" "" _suffix ${_relax})
  beers_instance_test(beers_synth_row_dual_${_name}_${_suffix}
    "synthetic/synth_row_dual_${_name}" 30
    --relaxation ${_relax} --threads 1 --require-optimal
    --solver-arg=-o --solver-arg=bilevel_ll_duality_fixing=off)
endforeach()
# tiny: a dual bounded by 3.3e-11 must get its pair at all.  The LP cannot tell
# it from zero, so the run may end undecided, but not Infeasible or at 0.
# Without presolve it ends at the optimum.
beers_instance_test(beers_synth_row_dual_tiny_lplp
  "synthetic/synth_row_dual_tiny" 30
  --threads 1
  --solver-arg=-o --solver-arg=bilevel_ll_duality_fixing=off)
beers_instance_test(beers_synth_row_dual_tiny_lplp_presolve_off
  "synthetic/synth_row_dual_tiny" 30
  --threads 1 --require-optimal
  --solver-arg=-o --solver-arg=bilevel_ll_duality_fixing=off
  --solver-arg=-p --solver-arg=off)

# The stationarity row 2e8 lambda - mu = 1 deletes mu >= 0 and leaves
# lambda >= 5e-9.  Without this bound mu can go to -1, and the solve ends
# Infeasible.  Duality fixing would settle the follower and is off.
beers_instance_test(beers_synth_doubleton_small_bound_lplp
  "synthetic/synth_doubleton_small_bound" 30
  --threads 1 --require-optimal
  --solver-arg=-o --solver-arg=bilevel_ll_duality_fixing=off)
beers_instance_test(beers_synth_doubleton_small_bound_miplp
  "synthetic/synth_doubleton_small_bound" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --solver-arg=-o --solver-arg=bilevel_ll_duality_fixing=off)
# After a substitution an equation gives a column that is fixed at 1 the upper
# bound 1 - 1.6e-9, by rounding.  Bounds left crossed make the next row, with
# 1e4 on the column, infeasible.  The follower presolve would remove the
# equation and is off.
beers_instance_test(beers_synth_doubleton_crossed_bound_lplp
  "synthetic/synth_doubleton_crossed_bound" 30
  --threads 1 --require-optimal
  --solver-arg=-o --solver-arg=bilevel_presolve_lower_level=off)

# Dual reductions after the last complementarity pair is released.
# Presolve resolves every pair of these small binary-leader
# instances, which opens the dual reductions.  The implied row-dual bounds
# recorded before a complementarity pin fixed y0 = 0 (_inf) are stale: used,
# they make y4 look weakly dominated, and fixing it at 0 empties the row
# 3 y0 + 5 y2 + 3 y4 = 4, so Presolve reports Infeasible.  On _opt the same
# stale bounds cut off the optimum (Optimal at 60.33).  The optima are the
# brute-force values (leader enumeration, follower LP, optimistic leader
# LP); presolve off gives the same values under both relaxations.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  beers_instance_test(beers_synth_release_dualred_inf_${_relax}
    "synthetic/synth_release_dualred_inf" 30
    ${_relax_args} --threads 1 --require-optimal)
  beers_instance_test(beers_synth_release_dualred_opt_${_relax}
    "synthetic/synth_release_dualred_opt" 30
    ${_relax_args} --threads 1 --require-optimal)
endforeach()

# Complementarity propagation inside presolve probing reads a row pair's
# reference bound.  Presolve rewrites the member row (on _opt the bound of
# a <= row moves from 2 to 1.25), so the reference
# bound must be the row's current bound, not the value stored when the
# pair was registered: against the stored 2 a maximal activity of 1.25
# looks nonbinding, the row's dual is fixed at 0 in the probe, and the
# probe's verdict cuts off the optimum.  _opt (optimum 34.89, wrong 55.56)
# and _tall (optimum -1.714, wrong 1.6) fail at the default setting; _inf
# (optimum -8.8) ends in a wrong Infeasible with the complementarity
# tightening off.  The optima are brute-force values under mip-lp.
beers_instance_test(beers_synth_presolve_rowpair_live_opt_miplp
  "synthetic/synth_presolve_rowpair_live_opt" 30
  --relaxation mip-lp --threads 1 --require-optimal)
beers_instance_test(beers_synth_presolve_rowpair_live_tall_miplp
  "synthetic/synth_presolve_rowpair_live_tall" 30
  --relaxation mip-lp --threads 1 --require-optimal)
beers_instance_test(beers_synth_presolve_rowpair_live_inf_miplp_tightening_off
  "synthetic/synth_presolve_rowpair_live_inf" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --solver-arg=-o
  --solver-arg=bilevel_presolve_compl_tightening=off)

# Simple probing on an equation substitutes every non-binary column with
# the implied bounds that make the row's activity bounds meet its
# right-hand side.  A fixed column in the row is removed first, and that
# resets the implied bounds derived from the rows it appears in; a later
# column then got its weaker box bound (an infinite one on _nan, where the
# coefficients became NaN) and the substitution cut off the optimum:
# Presolve reported Infeasible on all three.  The fixed column comes from a
# complementarity deduction on _tight (right with the tightening off).  The
# optima are brute-force values under mip-lp (_nan -9, _box 30,
# _tight -24.2); _nan and _box also fail under the literature preset.
beers_instance_test(beers_synth_simple_probing_nan_miplp
  "synthetic/synth_simple_probing_nan" 30
  --relaxation mip-lp --threads 1 --require-optimal)
beers_instance_test(beers_synth_simple_probing_nan_miplp_literature
  "synthetic/synth_simple_probing_nan" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --solver-arg=--preset --solver-arg=literature)
beers_instance_test(beers_synth_simple_probing_box_miplp
  "synthetic/synth_simple_probing_box" 30
  --relaxation mip-lp --threads 1 --require-optimal)
beers_instance_test(beers_synth_simple_probing_box_miplp_literature
  "synthetic/synth_simple_probing_box" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --solver-arg=--preset --solver-arg=literature)
beers_instance_test(beers_synth_simple_probing_tight_miplp
  "synthetic/synth_simple_probing_tight" 30
  --relaxation mip-lp --threads 1 --require-optimal)

# The serial root probe pass adds an improving LP candidate through
# addIncumbent at once.  Its improved-incumbent branch must not start a
# second probe pass while the first one is inside a re-solve of the same
# probe LP: the nested pass checkpoints that LP, and the outer re-solve
# then reads a released solution vector (a segmentation fault on this
# instance, at the default setting and with the tightening off).  The
# optimum -32 is the brute-force value under mip-lp.
beers_instance_test(beers_synth_root_probe_nested_miplp
  "synthetic/synth_root_probe_nested" 30
  --relaxation mip-lp --threads 1 --require-optimal)
beers_instance_test(beers_synth_root_probe_nested_miplp_tightening_off
  "synthetic/synth_root_probe_nested" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --solver-arg=-o
  --solver-arg=bilevel_presolve_compl_tightening=off)

# Integral scaling with rounded sides changes the slack function of a row:
# once presolve has removed the follower columns of a complementarity row,
# -2 x0 + 6 x1 <= -1 (_round) and 6 x1 <= 1 (_scale) are all-integer, and
# the tightened rows -x0 + 3 x1 <= -1 and x1 <= 0 are tight at the leader
# point where the original rows have slack 1.  The pair then took the row
# as active, freed its dual, and the solution violated the original pair:
# Numerical trouble.  The optima are brute-force values under mip-lp (_round -4,
# _scale 2), the same under the literature preset.
foreach(_case round scale)
  beers_instance_test(beers_synth_compl_row_int_${_case}_miplp
    "synthetic/synth_compl_row_int_${_case}" 30
    --relaxation mip-lp --threads 1 --require-optimal)
  beers_instance_test(beers_synth_compl_row_int_${_case}_miplp_literature
    "synthetic/synth_compl_row_int_${_case}" 30
    --relaxation mip-lp --threads 1 --require-optimal
    --solver-arg=--preset --solver-arg=literature)
endforeach()

# The final scaling of the model must not lose an entry: it runs in every
# configuration, with presolve off as well.
#
# _big_follower has follower coefficients of 7.7e8 beside the +-1 entries of
# the bound duals.  The stationarity row of Y5 is
#   lambda_R1 - 766604000 lambda_R2 + (bound duals) = 1330890,
# and a scale of 2^-30 puts the unit entries at 9.3e-10, below
# small_matrix_value.  Without them lambda_R2 is fixed at a nonzero value and
# the root is infeasible.  The follower does not depend on the leader: R2
# (right-hand side 0) forces Y0 = Y3 = Y5 = 0, and the follower minimum is
# then Y2 = Y6 = 1, a unique response, so with X0 = 1 the optimum is
# 31120 - 612209 - 205385 = -786474 under both relaxations.
#
# _tiny_coefficient has the follower row 1e6 X + 0.001 Y <= 1000003, whose
# small entry a scale of 2^-20 puts at 9.5e-10, on a column with the finite
# box [0, 8000].  The follower maximizes Y, the leader minimizes it: at X = 1
# the row gives Y = 3000, the optimum under both relaxations.  Without the
# entry the row never binds and the follower answers Y = 8000.  Under mip-lp
# X is an integer column, which the scale does not regard.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  foreach(_case big_follower tiny_coefficient)
    beers_instance_test(beers_synth_scale_${_case}_${_relax}
      "synthetic/synth_scale_${_case}" 30
      ${_relax_args} --threads 1 --require-optimal)
    beers_instance_test(beers_synth_scale_${_case}_${_relax}_presolve_off
      "synthetic/synth_scale_${_case}" 30
      ${_relax_args} --threads 1 --require-optimal
      --solver-arg=-p --solver-arg=off)
    beers_instance_test(beers_synth_scale_${_case}_${_relax}_literature
      "synthetic/synth_scale_${_case}" 30
      ${_relax_args} --threads 1 --require-optimal
      --solver-arg=--preset --solver-arg=literature)
  endforeach()
endforeach()

# A column that is fixed because a parallel one can take over its part in the
# rows needs the bound of the other column to be implied there.  R0
# (V0 <= V1) and R1 (Z - 5e6 V0 + 5e6 V1 <= 1) imply V0 <= 1 + 2e-7 once
# V1 <= 1 + 2e-7.  Taken as implied within the feasibility tolerance, the
# bound V0 <= 1 allows fixing V1 at 1 + 2e-7; V0 cannot follow, and the
# distance times 5e6 is the unit that Z needs.  The follower (W) is
# independent of the leader; the optimum -2 is at Z = V0 = V1 = 1 under both
# relaxations.  _lower is the same with V0 and V1 negated, where the lower
# bound of V0 is the implied one.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  foreach(_side bound lower)
    beers_instance_test(beers_synth_parallel_implied_${_side}_${_relax}
      "synthetic/synth_parallel_implied_${_side}" 30
      ${_relax_args} --threads 1 --require-optimal)
    beers_instance_test(beers_synth_parallel_implied_${_side}_${_relax}_literature
      "synthetic/synth_parallel_implied_${_side}" 30
      ${_relax_args} --threads 1 --require-optimal
      --solver-arg=--preset --solver-arg=literature)
  endforeach()
endforeach()

# The same for a dominated column: V1 dominates V0, whose entry in R2
# (Z - V0 <= 0) keeps the two from being parallel.  The bound of V0 is
# implied by R0 (V0 <= V1) and R1 (Z - 3e7 V0 + 3e7 V1 <= 1) only up to
# 1 / 3e7, which is again the unit that Z needs.  The optimum -2 is at
# Z = V0 = V1 = 1 under both relaxations.  _lower is the same with V0 and V1
# negated.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  foreach(_side bound lower)
    beers_instance_test(beers_synth_dominated_implied_${_side}_${_relax}
      "synthetic/synth_dominated_implied_${_side}" 30
      ${_relax_args} --threads 1 --require-optimal)
    beers_instance_test(beers_synth_dominated_implied_${_side}_${_relax}_literature
      "synthetic/synth_dominated_implied_${_side}" 30
      ${_relax_args} --threads 1 --require-optimal
      --solver-arg=--preset --solver-arg=literature)
  endforeach()
endforeach()

# A substitution must not lose a coefficient.  RE is Y0 + 0.00495 Y1 = 4950,
# and with Y0 substituted the coefficient of Y1 in RL
# (1e-5 X + 1e-5 Y0 + 5e-8 Y1 <= 0.04952) is 5e-8 - 4.95e-8 = 5e-10.  It is
# no rounding error: at Y1 = 40000 it moves the row by twice the coefficient
# of X.  Dropped as zero it leaves the rows infeasible.  By hand:
# RL is Y1 <= 40000 - 20000 X, the follower maximizes Y1, and the leader
# minimizes 0.001 Y1 - X, so the optimum is 19 at X = 1 under both
# relaxations.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  beers_instance_test(beers_synth_cancelled_coefficient_${_relax}
    "synthetic/synth_cancelled_coefficient" 30
    ${_relax_args} --threads 1 --require-optimal)
  beers_instance_test(beers_synth_cancelled_coefficient_${_relax}_presolve_off
    "synthetic/synth_cancelled_coefficient" 30
    ${_relax_args} --threads 1 --require-optimal
    --solver-arg=-p --solver-arg=off)
  beers_instance_test(beers_synth_cancelled_coefficient_${_relax}_literature
    "synthetic/synth_cancelled_coefficient" 30
    ${_relax_args} --threads 1 --require-optimal
    --solver-arg=--preset --solver-arg=literature)
endforeach()

# Propagation must not move the upper bound of a continuous column down to
# its lower bound because the two are close.  The dual of RL
# (5e6 Y0 + 2.684e10 Y1 <= 4.97e9) is 6 / 2.684e10 = 2.2e-10; its upper bound
# there, moved to 0, leaves the stationarity row of Y1 off by 6 and the root
# infeasible.  The follower (max 2 Y0 + 6 Y1) sets Y0 = 1 first, so the
# optimum of min X + Y0 is 1.
beers_instance_test(beers_synth_narrow_upper_bound_miplp_literature
  "synthetic/synth_narrow_upper_bound" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --solver-arg=--preset --solver-arg=literature)
# With the HiGHS simplex, the presolve of the LPs meets a row that is forcing
# only within the tolerance.  It must not fix the dual there, which made the
# solve Infeasible.  The value 1 is required, not the status: the branching may
# stop at a point that only the presolved model accepts.
beers_instance_test(beers_synth_narrow_upper_bound_miplp_highs_simplex
  "synthetic/synth_narrow_upper_bound" 30
  --relaxation mip-lp --threads 1 --require "Primal bound +1$"
  --solver-arg=--simplex --solver-arg=highs)

# The same loss in the aggregator, which substitutes a column of an equation
# with more than two entries.  RE is X + Y0 + 0.00495 Y1 = 4951 and RL is
# 3e-5 X + 1e-5 Y0 + 5e-8 Y1 <= 0.04954, that is Y1 <= 60000 - 40000 X: the
# optimum is 0.001 * 20000 - 1 = 19 at X = 1.  Y0 has two entries there, a
# column the aggregator substitutes at once.  In _dense the row
# 100 X + Y0 >= 4800 gives it a third, and the fill-in decides first; the row
# allows X = 1 with the same answer and Y1 <= 30505 at X = 0, so the optimum
# is 19 again.
foreach(_case aggregator aggregator_dense)
  beers_instance_test(beers_synth_cancelled_${_case}_miplp
    "synthetic/synth_cancelled_${_case}" 30
    --relaxation mip-lp --threads 1 --require-optimal)
  beers_instance_test(beers_synth_cancelled_${_case}_lplp
    "synthetic/synth_cancelled_${_case}" 30
    --threads 1 --require-optimal)
endforeach()

# The final scaling must leave the rows of the follower's optimality
# conditions readable at the feasibility tolerance.  The follower maximizes
# 3 Y0 subject to 3e7 Y0 <= 4e7, so Y0 = 4/3, the value the leader pays under
# both relaxations.  The stationarity row 3e7 lambda - mu = 3 scaled to
# coefficients of about 1 has the side 9e-8: it holds at lambda = 0 within the
# tolerance, the follower row then counts as inactive, and the leader gets
# Y0 = 0.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  beers_instance_test(beers_synth_scale_row_tolerance_${_relax}
    "synthetic/synth_scale_row_tolerance" 30
    ${_relax_args} --threads 1 --require-optimal)
  beers_instance_test(beers_synth_scale_row_tolerance_${_relax}_presolve_off
    "synthetic/synth_scale_row_tolerance" 30
    ${_relax_args} --threads 1 --require-optimal
    --solver-arg=-p --solver-arg=off)
endforeach()

# The multiplier of a row pair counts like that of a column pair.  The
# follower column y1 is free, so its stationarity row holds multipliers of
# follower rows only, with coefficients of up to 1e8.  The optimum 8 is exact
# under both relaxations (leader enumeration, dual supports, rational LPs);
# with the row scaled the answer is 7.18.
beers_instance_test(beers_synth_scale_row_pair_miplp
  "synthetic/synth_scale_row_pair" 30
  --relaxation mip-lp --threads 1 --require-optimal)
beers_instance_test(beers_synth_scale_row_pair_lplp
  "synthetic/synth_scale_row_pair" 30
  --threads 1 --require-optimal)

# A big-M row has no multiplier and is scaled.  R0 is X <= 1e8 V and RL the
# follower row 2 X + 2 Y >= 4 with Y <= 5, so X = V = 0 is feasible and the
# optimum of min V is 0.  Left unscaled beside RL, the row made the root LP
# return 1 under the literature preset.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  beers_instance_test(beers_synth_scale_big_m_${_relax}
    "synthetic/synth_scale_big_m" 30
    ${_relax_args} --threads 1 --require-optimal)
  beers_instance_test(beers_synth_scale_big_m_${_relax}_literature
    "synthetic/synth_scale_big_m" 30
    ${_relax_args} --threads 1 --require-optimal
    --solver-arg=--preset --solver-arg=literature)
endforeach()

# A smaller small_matrix_value does not bring the lost coefficient back: the
# LPs drop entries at or below 1e-9 whatever the option says.
beers_instance_test(beers_synth_scale_tiny_coefficient_small_option
  "synthetic/synth_scale_tiny_coefficient" 30
  --threads 1 --require-optimal
  --solver-arg=-o --solver-arg=small_matrix_value=1e-12
  --solver-arg=--preset --solver-arg=literature)

# A reduced cost within the dual tolerance does not make a wide column free to
# move.  R0 is V + 9e9 X >= 9e9 with V <= 1e10 and the leader minimizes
# X + 5e-10 V: X = 1, V = 0 costs 1 and X = 0, V = 9e9 costs 4.5.  Fixed at its
# upper bound as weakly dominated, V costs 5.
beers_instance_test(beers_synth_weak_domination_miplp
  "synthetic/synth_weak_domination" 30
  --relaxation mip-lp --threads 1 --require-optimal)

# A substitution must not lose a cost either.  E0 is A + 0.00015 B = 0, and with
# A substituted the cost of B is 2.999934e-5 - 0.2 * 0.00015 = -6.6e-10.  B has
# the upper bound 1e10, so the optimum is -6.6; without the cost it is 0.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  beers_instance_test(beers_synth_cancelled_cost_${_relax}
    "synthetic/synth_cancelled_cost" 30
    ${_relax_args} --threads 1 --require-optimal)
endforeach()

# Coefficients count as equal in presolve only where their difference does not
# matter on the ranges of the columns.  In _rows the follower row E0 is
# 2 Y0 + Y2 + Y4 = 2386330, and N1, times -1, differs from it by 2e-9 in Y0 and
# 5e-10 in Y2, up to 0.002 on their ranges.  The follower minimizes Y4, so
# Y4 = 0 and Y2 = 2386330 - 2 Y0 >= 386330, and the leader pays
# 3 Y2 = 1158990.  In _cols the follower maximizes A + B subject to
# A + 0.9999999996 B <= 234274, so B = 234274 / 0.9999999996 and the leader
# pays 1e-5 B = 2.34274000094.  Taken as parallel, both end Infeasible.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  beers_instance_test(beers_synth_nearly_parallel_rows_${_relax}_literature
    "synthetic/synth_nearly_parallel_rows" 30
    ${_relax_args} --threads 1 --require-optimal
    --solver-arg=--preset --solver-arg=literature)
endforeach()

foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  beers_instance_test(beers_synth_nearly_parallel_cols_${_relax}_literature
    "synthetic/synth_nearly_parallel_cols" 30
    ${_relax_args} --threads 1 --require-optimal
    --solver-arg=--preset --solver-arg=literature)
endforeach()

# The same for a dominated column.  With A + B = 1e6 the row
# A + 1.0000000005 B >= 1000000.0003 is 5e-10 B >= 0.0003, which B = 600000
# satisfies, so the optimum of min Z is 0.  Merged with A, or fixed as dominated
# by it, B cannot, and the answer is 1.
beers_instance_test(beers_synth_nearly_dominated_miplp
  "synthetic/synth_nearly_dominated" 30
  --relaxation mip-lp --threads 1 --require-optimal)

# A difference below 1e-10 counts too.  In R1 and R2 the entries of Y1 are 3 and
# 3.00000000006, which moves the row by up to 6e-4 on Y1 <= 1e7.  The leader
# maximizes 3 X0 with X0 <= 3, and X0 = 3 is feasible: the follower minimizes
# Y0 + 3 Y1 subject to R1, and its optimum 28291551.999 at Y0 = 7291551.999,
# Y1 = 7e6 satisfies the leader's rows.  So the optimum is -9.  With differences
# up to 1e-10 taken as rounding error the solve ends Infeasible.
beers_instance_test(beers_synth_nearly_parallel_tiny_lplp
  "synthetic/synth_nearly_parallel_tiny" 30
  --threads 1 --require-optimal)

# A row is forcing only if its columns cannot leave their bounds by a distance
# that matters elsewhere.  bm gives x0 >= 0.9998, and l1
# (0.002 x0 + 0.003 x1 - 0.003 y1 <= 0.002, y1 = 0) then has a slack of 4e-7:
# within the feasibility tolerance, but x0 can still rise by 2e-4.  That is
# 2 units of bm (y3 <= 10000 x0 - 9998), which y3 = 1 needs, and in _cost 2
# units of the objective -10000 x0.  _cost has l1 as a >= row.  Optima by
# hand: -1 and -10000.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  foreach(_case slack slack_cost)
    beers_instance_test(beers_synth_forcing_row_${_case}_${_relax}
      "synthetic/synth_forcing_row_${_case}" 30
      ${_relax_args} --threads 1 --require-optimal)
    beers_instance_test(beers_synth_forcing_row_${_case}_${_relax}_literature
      "synthetic/synth_forcing_row_${_case}" 30
      ${_relax_args} --threads 1 --require-optimal
      --solver-arg=--preset --solver-arg=literature)
  endforeach()
endforeach()

# Dual fixing on a single equation: columns that only help when moved to a
# bound are fixed there if the rest of the equation can take it.  Here it
# cannot by 1e-6: sm is 0.002 v0 + 0.005 v4 + 0.009 v6 = 0.002, and bm
# (v1 <= 2000 v0 - 1998) with v1 >= 1 gives v0 >= 0.9995.  With v4 or v6 fixed
# too high, sm asks for a v0 that bm or its bound excludes: Infeasible, or in
# _neg, with sm negated and v4 worth 10000, a gain of 1.  Optima by hand: v0 = 1
# leaves v4 = v6 = 0 and v1 = 2, so -2; in _neg v0 = 0.9995 leaves v4 = 0.0002
# and v1 = 1, so -3.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  foreach(_case slack slack_neg)
    beers_instance_test(beers_synth_equation_${_case}_${_relax}
      "synthetic/synth_equation_${_case}" 30
      ${_relax_args} --threads 1 --require-optimal)
    beers_instance_test(beers_synth_equation_${_case}_${_relax}_literature
      "synthetic/synth_equation_${_case}" 30
      ${_relax_args} --threads 1 --require-optimal
      --solver-arg=--preset --solver-arg=literature)
  endforeach()
endforeach()

# Column stuffing fixes the singleton columns of a row at a bound by the
# activity that the row has left.  _excess: bm gives v0 >= 0.9998, and in sm
# (0.004 v0 - 0.004 v5 + 0.004 v6 <= 0.004) v0 and v6 at their upper bounds
# exceed the side by 8e-7, which asks for v5 = 1.0002 > 1 and makes the model
# infeasible.  At v5 = 1 the row leaves v0 + v6 = 2; v6 is worth more than v0,
# so v0 = 0.9998, v6 = 1.0002 and the optimum is -8999.2.  _room: in sm
# (0.002 x0 + 0.003 x2 <= 0.002) x0 >= 0.9998 leaves a room of 4e-7, and x0 at
# its lower bound loses 2 units of the objective -10000 x0.  The optimum is
# -10000.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  foreach(_case excess room)
    beers_instance_test(beers_synth_stuffing_${_case}_${_relax}
      "synthetic/synth_stuffing_${_case}" 30
      ${_relax_args} --threads 1 --require-optimal)
    beers_instance_test(beers_synth_stuffing_${_case}_${_relax}_literature
      "synthetic/synth_stuffing_${_case}" 30
      ${_relax_args} --threads 1 --require-optimal
      --solver-arg=--preset --solver-arg=literature)
  endforeach()
endforeach()

# A follower row with a pair is made an equation when its activity cannot leave
# the side.  bm gives v0 >= 0.9998, so sm (0.004 v0 + 0.008 y3 <= 0.004) can
# leave it by 8e-7, and as an equation it asks for v0 = 1, 2 units more in the
# objective 10000 v0.  The follower keeps y3 = 0 at any v0, so the optimum is
# 9998.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  foreach(_case residual)
    beers_instance_test(beers_synth_pair_row_${_case}_${_relax}
      "synthetic/synth_pair_row_${_case}" 30
      ${_relax_args} --threads 1 --require-optimal)
    beers_instance_test(beers_synth_pair_row_${_case}_${_relax}_literature
      "synthetic/synth_pair_row_${_case}" 30
      ${_relax_args} --threads 1 --require-optimal
      --solver-arg=--preset --solver-arg=literature)
  endforeach()
endforeach()

# A follower column whose bound pair is live is fixed at the bound when it
# cannot leave it.  bm gives v0 >= 0.9995, so ti (v0 + 5000 y0 <= 1) lets y0
# reach 1e-7; fixed at 0 it leaves the follower, who maximizes y0, an optimum
# only at v0 = 1, 5 units more in the objective 10000 v0.  The optimum is 9995.
# _upper is the same for the upper bound of 1 - y0.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  foreach(_case residual residual_upper)
    beers_instance_test(beers_synth_pair_column_${_case}_${_relax}
      "synthetic/synth_pair_column_${_case}" 30
      ${_relax_args} --threads 1 --require-optimal)
    beers_instance_test(beers_synth_pair_column_${_case}_${_relax}_literature
      "synthetic/synth_pair_column_${_case}" 30
      ${_relax_args} --threads 1 --require-optimal
      --solver-arg=--preset --solver-arg=literature)
  endforeach()
endforeach()

# An equation is redundant only if what its activity can still be off by does
# not matter for its columns.  bm gives v0 >= 0.9999, so the follower row sm
# (0.004 v0 + 0.004 y0 + 0.006 y2 <= 0.004) is worth its slack of 4e-7 to the
# follower, who takes it with y0 = 1e-4, and presolve makes sm an equation.
# Dropped as redundant it loses y0 at 0 while its multiplier of 250 stays in
# the strong-duality row, and v1 pays 600 for the difference.  The optimum of
# 10000 v0 + 400 v1 is 9999 at v0 = 0.9999, v1 = 0.
# In the other two only one side of the equation is off.  With y0 in [0.9999, 1]
# and y1 in [0, 1e-4], 0.004 (y0 + y1) lies in [0.0039996, 0.0040004].  _low has
# the upper end as its side, so y0 = 1, and minimizes 10000 y0; _high has the
# lower end, so y0 = 0.9999, and maximizes it.  With an offset of 9990 the optima
# are 10 and -9.  Without the equation y0 goes to its other bound: 9 and -10.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  foreach(_case "" _low _high)
    beers_instance_test(beers_synth_redundant_equation${_case}_${_relax}
      "synthetic/synth_redundant_equation${_case}" 30
      ${_relax_args} --threads 1 --require-optimal)
    beers_instance_test(
      beers_synth_redundant_equation${_case}_${_relax}_literature
      "synthetic/synth_redundant_equation${_case}" 30
      ${_relax_args} --threads 1 --require-optimal
      --solver-arg=--preset --solver-arg=literature)
  endforeach()
endforeach()

# The bound of a singleton column counts as implied for the sign of a row dual
# only if the row can take what is missing.  With v1 = v0 - 4, bm1 gives
# v0 >= 4.99969994, and r2 (6000 v0 - 6000 v2 + 2000 v3 + 6000 v4 = 14000) with
# the upper bound 0.33363343 of v4 implies it but for 4e-8.  Fixing v4 at that
# bound leaves r2 off by 2.4e-4, which was Infeasible.  By r2 the objective is
# v3 / 3 - 7 / 3 + (v3 + v5), at least 7 / 6 by r3 (v3 + v5 >= 3.5).
# _upper is the same model in u0 = 5 - v0, whose upper bound is the implied one;
# its objective is larger by 5.
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  foreach(_case "" _upper)
    beers_instance_test(beers_synth_singleton_implied_bound${_case}_${_relax}
      "synthetic/synth_singleton_implied_bound${_case}" 30
      ${_relax_args} --threads 1 --require-optimal)
    beers_instance_test(
      beers_synth_singleton_implied_bound${_case}_${_relax}_literature
      "synthetic/synth_singleton_implied_bound${_case}" 30
      ${_relax_args} --threads 1 --require-optimal
      --solver-arg=--preset --solver-arg=literature)
  endforeach()
endforeach()

# Strong-duality root rows appended to a nearly empty presolved model.
# Presolve leaves one row with two nonzeros, and the corner rows carry more
# nonzeros than that, so Highs::addRow stores the matrix row-wise; the
# domain propagation read its row starts as column starts.  With fewer rows
# than columns (lb01997, lb02104, mix10714) the transpose read past its
# arrays: a segmentation fault.  With more rows (ub02086, ub03936) it built
# a different matrix whose first row, -0.5 x2 = -0.5 on ub02086, forced a
# column above its upper bound: a wrong Infeasible.  The instances come
# from the random check (beers/tools/random_bilevel_check.py); the optima
# are its brute-force values with integer leaders, which equal the lp-lp
# optima here (presolve off and the literature preset give the same).
foreach(_case lb01997:69 lb02104:13.4 mix10714:47 ub02086:-61 ub03936:-16)
  string(REPLACE ":" ";" _parts "${_case}")
  list(GET _parts 0 _name)
  list(GET _parts 1 _opt)
  beers_instance_test(beers_synth_sd_rowwise_${_name}_lplp
    "synthetic/synth_sd_rowwise_${_name}" 30
    --threads 1 --require-optimal)
endforeach()

# Folded multipliers in the strong-duality root block.  Presolve removes a
# follower dual whose stationarity row it deletes as a forcing row, and
# fixes it at a committed upper bound that carries the bound's outward
# margin, so the fixed value misses the exact multiplier by about 1e-9.
# Folded into the linear strong-duality row, the miss leaves coefficients
# and a side of that size, and domain propagation divides by them: on _opt
# the run ended Optimal at -27.2, on _inf and _lit (under --preset
# literature) it ended Infeasible.  The optima are the brute-force values
# (leader enumeration, follower LP, optimistic leader LP); the lp-lp optima
# equal them on these instances.  Presolve commits dual bounds without a
# margin (beers/docs/ll_presolve_spec.md, component C3).
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  beers_instance_test(beers_synth_sd_fold_tolerance_inf_${_relax}
    "synthetic/synth_sd_fold_tolerance_inf" 30
    ${_relax_args} --threads 1 --require-optimal)
  beers_instance_test(beers_synth_sd_fold_tolerance_lit_${_relax}_preset_literature
    "synthetic/synth_sd_fold_tolerance_lit" 30
    ${_relax_args} --threads 1 --require-optimal
    --solver-arg=--preset --solver-arg=literature)
endforeach()
beers_instance_test(beers_synth_sd_fold_tolerance_opt_miplp
  "synthetic/synth_sd_fold_tolerance_opt" 30
  --relaxation mip-lp --threads 1 --require-optimal)

# The same margined dual bound reached through a singleton row: the row's
# implied lower bound meets the margined upper bound within tolerance, and
# the column is removed at that value.  The folded strong-duality row then
# carries a 1e-9 side, and the optimum drifts to 42.999999994 (_a,
# reference 43) and -2.00000000333 (_b, reference -2).  The reference
# tolerance cannot see that drift, so the printed primal bound is required
# to be the exact value.
beers_instance_test(beers_synth_sd_margin_singleton_a_miplp
  "synthetic/synth_sd_margin_singleton_a" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --require "^  Primal bound +43$")
beers_instance_test(beers_synth_sd_margin_singleton_b_miplp_preset_literature
  "synthetic/synth_sd_margin_singleton_b" 30
  --relaxation mip-lp --threads 1 --require-optimal
  --solver-arg=--preset --solver-arg=literature
  --require "^  Primal bound +-2$")

# The same margined dual bound moved by a doubleton equation:
# the free dual of f0 gets the margined upper bound 1e-9, a doubleton
# equation substitutes it out and gives that bound to the stay column, and
# the stay column is fixed there.  The folded strong-duality row reads
# 2e-9 x0 - 4e-9 x2 - 5e-9 x3 >= 7e-9; the HiGHS simplex scales it to
# order 1 and declares the root LP Infeasible, and the run returns the
# heuristic incumbent: Optimal -35 (lp-lp, optimum -37.571 with presolve
# off) and -14.5 (mip-lp, brute-force optimum -37).
foreach(_relax miplp lplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  beers_instance_test(beers_synth_sd_margin_doubleton_${_relax}_preset_literature
    "synthetic/synth_sd_margin_doubleton" 30
    ${_relax_args} --threads 1 --require-optimal
    --solver-arg=--preset --solver-arg=literature)
endforeach()

# Cut and conflict propagation after a restart.  Under mip-lp the
# strong-duality root block skips at the first root of
# exp-1-500-5-5_0_100 and appends its corner rows only after the first pair
# restart, when presolve has already returned the restart's cuts to the
# pool.  The rebuilt global domain registers the pools again, and its
# propagators must start from the cuts already in the pool.  Without them,
# they read activities past the end of their arrays at the second restart
# (a crash with seed 0) or propagate wrong activities (a false Infeasible
# with seed 2).  No mip-lp optimum is known, so the run is time-limited and
# must neither crash nor claim Infeasible.  The block line after restart #1
# must report a positive count of appended corner rows, so the run reaches
# the case the propagators must handle.
foreach(_seed 0 2)
  beers_instance_test(beers_exp-1-500-5-5_0_100_miplp_restart_pools_s${_seed}
    "benchmark-mixed-integer/exp-1-500-5-5_0_100" 10
    --relaxation mip-lp --threads 1
    ${BEERS_MIPLP_TREE_HEUR_OFF_SA}
    --solver-arg=--seed --solver-arg=${_seed}
    --require "(?s)^.pair-restart. #1 .*. [1-9][0-9]* corner rows? appended "
    --require "^.pair-restart. #2 "
    --forbid "^ *Status +Infeasible")
endforeach()

# ---------------------------------------------------------------------------
# Lower-level presolve (beers/core/ll_presolve.h, spec in
# beers/docs/ll_presolve_spec.md).  Hand-built synthetic instances
# with exactly known optimistic optima (listed in reference_optima.txt), so
# a presolve reduction that changes the optimum fails hard.  Each instance
# runs twice: with the gates at their defaults (LL presolve ON) and with
# bilevel_presolve_lower_level=off — both must return the same known optimum.
#
#  * synth_dualfix: LL min 3*Y1 + Y2 s.t. -X - Y1 + 2*Y2 <= 0, Y in [0,5]^2,
#    X in [0,4]; UL min X - 3*Y2.  Duality fixing pins Y2 := 0 (aux d=+1 > 0,
#    <=-coeff +2 >= 0); every follower optimum is Y = (0,0), so the
#    optimistic optimum is min X = 0.0.
#  * synth_deadrow: LL min Y s.t. X - Y <= 0 (RF1), Y <= 100 (RF2), X in
#    [0,2], Y in [0,3].  RF2's activity ceiling is 3 < 100, so it is a dead
#    row (lambda_RF2 := 0, pair dropped); the follower response is Y = X and
#    UL min X + Y = 2X gives optimum 0.0.
#  * synth_elastic (elastic row whose lambda pins positive):
#      UL  min -X + Y + 2*S,  X in [0,1] (leader)
#      LL  min 0*Y + 10*S  s.t.  RF1: -X + 5*Y - S <= 2,  Y in [1,10], S >= 0.
#    Derivation of the optimum: FBBT over RF1 gives S >= 5*lb(Y) - ub(X) - 2
#    = 2 > 0, so S's lower bound is never active (release: mu_lb_S := 0).
#    The stationarity row for S (max convention, dl_S = -10) is
#    lambda_RF1 + mu_lb_S = 10, so lambda_RF1 pins to 10 > 0: RF1 binds at
#    every KKT point and flips to '='.  Follower response for any x: minimize
#    10*S with S >= 5*Y - x - 2 and Y >= 1 forces the unique optimum Y = 1,
#    S = 3 - x.  UL objective = -x + 1 + 2*(3-x) = 7 - 3x, minimized at
#    x = 1: optimum 4.0.
#  * synth_emptyd (C1.e, LL rows with NO follower variable):
#      UL  min X2 - 2*Y,  X1, X2 in [0,2] (leader), Y in [0,1] (follower)
#      LL  max Y  s.t.  RE1: X1 <= 1,  RE2: X1 + X2 = 1,  RF3: Y - X1 <= 0.
#    RE1 and RE2 carry no follower column, so both lambdas are provably
#    removable -- and the two cover BOTH shapes: RE1 is an inequality (dual
#    [0, inf), a complementarity pair to drop) and RE2 an equality (dual
#    FREE, no pair, so only the [0, 0] pin is left to make).  The follower
#    response is Y = min(1, X1) = X1, and the UL objective is
#    (1 - X1) - 2*X1 = 1 - 3*X1 over X1 in [0,1]: optimum -2.0 at
#    X1 = Y = 1, X2 = 0.  The _llpoff arm is what proves the pins change no
#    optimum.  Side effect this instance also exercises: with the pins the
#    two empty-D rows' links have a stored lambda box of [0, 0] and are
#    folded away when the SD template is installed, so it carries only
#    RF3's link; under _llpoff all 3 links are installed and the root
#    decides coverage on them.
# ---------------------------------------------------------------------------
beers_instance_test(beers_synth_dualfix "synthetic/synth_dualfix" 30)
# Pins the MPS objective CONSTANT: identical to synth_dualfix but with an
# objective-row RHS entry, so its optimum is 7.0 rather than 0.0.  A loader
# that ignores HighsLp::offset_ returns 0.0 here.
beers_instance_test(beers_synth_objconst "synthetic/synth_objconst" 30)
# synth_uh_response (TestUserHeuristics' follower_response regressions):
# UL min Y - Z + 2W - 100, X, Z in [0,1]; LL max Y + W s.t. RF1: Y <= X,
# RF3: Y + X/2 <= 1.5, RF2: W <= Z, RF4: W + Z/2 <= 1.5, Y, W >= 0.  On
# [0,1] X <= 1.5 - X/2, so the follower answers Y = X, W = Z, and the
# leader objective is X + Z - 100: optimum X = Z = 0, -100.
beers_instance_test(beers_synth_uh_response "synthetic/synth_uh_response" 30)
beers_instance_test(beers_synth_deadrow "synthetic/synth_deadrow" 30)
beers_instance_test(beers_synth_elastic "synthetic/synth_elastic" 30)
beers_instance_test(beers_synth_emptyd "synthetic/synth_emptyd" 30)
set(_beers_llpoff --solver-arg=-o --solver-arg=bilevel_presolve_lower_level=off)
beers_instance_test(beers_synth_dualfix_llpoff "synthetic/synth_dualfix" 30
  ${_beers_llpoff}
  ENVIRONMENT "BEERS_COMPL_FBBT_ROUNDS=0")
beers_instance_test(beers_synth_deadrow_llpoff "synthetic/synth_deadrow" 30
  ${_beers_llpoff}
  ENVIRONMENT "BEERS_COMPL_FBBT_ROUNDS=0")
beers_instance_test(beers_synth_elastic_llpoff "synthetic/synth_elastic" 30
  ${_beers_llpoff}
  ENVIRONMENT "BEERS_COMPL_FBBT_ROUNDS=0")
beers_instance_test(beers_synth_emptyd_llpoff "synthetic/synth_emptyd" 30
  ${_beers_llpoff}
  ENVIRONMENT "BEERS_COMPL_FBBT_ROUNDS=0")
# End-to-end optima for three LL-presolve corners (C1.b ub release and
# C1.c elastic flip, pinned by the unit binary above, and the duality fix
# of synth_glstand).
# Derivations in reference_optima.txt; each also runs an _llpoff arm so the
# reduction is proven to change no optimum.
beers_instance_test(beers_synth_release "synthetic/synth_release" 30)
beers_instance_test(beers_synth_c1c     "synthetic/synth_c1c"     30)
beers_instance_test(beers_synth_glstand "synthetic/synth_glstand" 30)
beers_instance_test(beers_synth_release_llpoff "synthetic/synth_release" 30
  ${_beers_llpoff}
  ENVIRONMENT "BEERS_COMPL_FBBT_ROUNDS=0")
beers_instance_test(beers_synth_c1c_llpoff "synthetic/synth_c1c" 30
  ${_beers_llpoff}
  ENVIRONMENT "BEERS_COMPL_FBBT_ROUNDS=0")
beers_instance_test(beers_synth_glstand_llpoff "synthetic/synth_glstand" 30
  ${_beers_llpoff}
  ENVIRONMENT "BEERS_COMPL_FBBT_ROUNDS=0")

# Optimistic ties (synth_optimistic, derivation in reference_optima.txt):
# seven independent blocks, five with a follower TIE the optimistic leader
# must resolve to the "upper" end, each beside a presolve rule that could
# narrow the follower's optimal set if it were wrong -- C1.d alone, the
# closed-form lambda bound alone, both on one row (the absorption case),
# duality fixing next to an f_j = 0 variable (the optimism catch), a dead
# row, an empty-D row.  Optimistic optimum -16.5, pessimistic -2.5; a rule
# that keeps an arbitrary follower optimum lands in between.  Mutation
# check: dropping the f_j = 0 catch from duality_fixing makes the solver
# report the pessimistic -2.5 as Optimal.  The --require lines prove the
# rules fired; the other arms run the same instance through the
# literature preset, with the front-end C1.b/C1.c off (so Presolver's
# pair rules alone must keep the optimistic optimum), and everything off.  The
# block bases keep every follower optimum too, with one dual vector per block;
# they take the variables of C1.d, so the first arm runs without them.
beers_instance_test(beers_synth_optimistic "synthetic/synth_optimistic" 30
  --solver-arg=-o --solver-arg=bilevel_ll_block_basis=off
  --require "Duality fixings +2 [(]lb 1, ub 0, row 1[)]$"
  --require "Dead rows +1$"
  --require "Empty-D rows +1$"
  --require "Dominated bnds +2 ")
beers_instance_test(beers_synth_optimistic_block_basis
  "synthetic/synth_optimistic" 30 --require-optimal
  --require "Block bases +[1-9]")
beers_instance_test(beers_synth_optimistic_preset_literature
  "synthetic/synth_optimistic" 30
  --solver-arg=--preset --solver-arg=literature)
beers_instance_test(beers_synth_optimistic_llbcoff "synthetic/synth_optimistic" 30
  --solver-arg=-o --solver-arg=bilevel_ll_dead_rows=off
  --solver-arg=-o --solver-arg=bilevel_ll_elastic_chain=off)
beers_instance_test(beers_synth_optimistic_alloff "synthetic/synth_optimistic" 30
  --solver-arg=-p --solver-arg=off
  --solver-arg=-o --solver-arg=bilevel_presolve_lower_level=off
  --solver-arg=-o --solver-arg=bilevel_presolve_upper_level=off
  --solver-arg=-o --solver-arg=bilevel_derived_dual_bounds=off)

# bilevel_presolve_compl_dual_fixing (Presolver dualFixing for columns outside every pair):
# synth_ulfix's leader columns XP, XQ sit in two leader rows each and in no
# follower row, so only the lock-based dual fixing can remove them (a
# single-row column would go through the singleton path instead).  The
# [compl-dualfix] counter proves it fired; the optimum is from
# reference_optima.txt.
beers_instance_test(beers_synth_ulfix_dualfix "synthetic/synth_ulfix" 30
  --require "non-member columns fixed by locks: 2$"
  ENVIRONMENT "BEERS_PRESOLVE_TIMING=1")
# The exemption's finite-bound guard: XF is decoupled and lock-free UPWARD
# but has no upper bound, so it must NOT be fixed (fixing it at +inf made
# neos-2746589-doon_0_100 "Primal infeasible or unbounded").  Only XP is.
# Mutation check: without the guard this instance reports exactly that.
beers_instance_test(beers_synth_dualfix_inf "synthetic/synth_dualfix_inf" 30
  --require "non-member columns fixed by locks: 1$"
  ENVIRONMENT "BEERS_PRESOLVE_TIMING=1")

# A restart presolve that empties the model settles the solve only at an
# objective the original model confirms.  On _restart the point fails the
# original-space check and the model is solved again, which the log line
# proves.  _infeasible: the first presolve empties the model, which is
# infeasible, and leaves a point that is not finite.  Derivation:
# reference_optima.txt.
beers_instance_test(beers_synth_settled_restart
  "synthetic/synth_settled_restart" 30 --require-optimal --relaxation mip-lp
  --require "solving again without presolve")
# With gap tolerances of 0 the offset does not loosen the comparison.
beers_instance_test(beers_synth_settled_offset
  "synthetic/synth_settled_offset" 30 --require-optimal --relaxation mip-lp
  --solver-arg=-o --solver-arg=mip_rel_gap=0
  --solver-arg=-o --solver-arg=mip_abs_gap=0
  --require "solving again without presolve")
# The objective of the restart presolve's point closes the gap of the repaired
# one, so the solve ends there, and that objective is the dual bound.
beers_instance_test(beers_synth_settled_gap
  "synthetic/synth_settled_gap" 30 --require-optimal --relaxation mip-lp
  --require "Primal bound +101.6111" --require "Dual bound +101.6035")
# The node limit covers both solves: 34 nodes before the restart and 353 in
# the second solve.
beers_instance_test(beers_synth_settled_node_limit
  "synthetic/synth_settled_restart" 30 --relaxation mip-lp NODE_LIMIT 100
  --expect-exit 8 --require "solving again without presolve"
  --require "Nodes +100$")
beers_instance_test(beers_synth_settled_infeasible
  "synthetic/synth_settled_infeasible" 30 --expect-exit 2
  --relaxation mip-lp --require "solving again without presolve")

# A rounding error is no positive dual (Presolver::complementarityBoundTighten).
# In 5e-8 y <= x, x binary, y <= 40, the row's dual enters the stationarity row
# of y (follower cost 300) with 5e-8: the last place of 300 over 5e-8 exceeds
# the tolerance of 1e-6.  Taken for a lower bound of the dual it pins the row
# active, which leaves only y = 0.  Derivation: reference_optima.txt.
beers_instance_test(beers_synth_dual_rounding
  "synthetic/synth_dual_rounding" 30 --require-optimal --relaxation mip-lp)

# SD link-gate C1/C2 coverage: the one link is covered ONLY by the compl-
# substituted family C1 (open C_p x box, closed D_p y box, finite lambda
# corner), so the classic-only gate discards the whole root SD aggregation
# block while the default gate keeps it.  The gate is the ROOT one
# (SdRootAggregate).  The default arm exercises it AND the
# builder's C1 emission; the _classicgate arm (BEERS_SD_GATE_MIX=0) exercises
# the root's "skipped: link N has no overestimator" path.  BOTH must return
# 2.0 -- i.e. the C1 acceptance changes no optimum.  (Derivation:
# reference_optima.txt.)
beers_instance_test(beers_synth_gatemix "synthetic/synth_gatemix" 30)
beers_instance_test(beers_synth_gatemix_classicgate "synthetic/synth_gatemix" 30
  ENVIRONMENT "BEERS_SD_GATE_MIX=0")

# Gate budget row of the gated-network detector (derivations
# in reference_optima.txt).  All four switch the strategy-value cuts on
# (bilevel_strategy_value_cuts is off by default).  _clean is the positive
# control: a budget row of gates only, detected, and the strategy-value
# cuts must fire.  _attract, _forced and _lb each put an idle column into
# the budget row that takes budget from the gates at a follower optimum
# (positive follower weight, forced up by a leader-coupled follower row,
# lower bound 1).  The detector must refuse those rows; accepting them
# gives a wrong Optimal (1, 1, 3 against 0, 0, 1), and the --forbid
# keeps a refused structure from passing through the cuts again.
beers_instance_test(beers_synth_gatebud_clean "synthetic/synth_gatebud_clean" 30
  --require-optimal --solver-arg=-V
  --solver-arg=-o --solver-arg=bilevel_strategy_value_cuts=on
  --require "[[]strat-cuts[]] root bound .* with [1-9][0-9]* cuts")
foreach(_gb attract forced lb)
  beers_instance_test(beers_synth_gatebud_${_gb} "synthetic/synth_gatebud_${_gb}" 30
    --require-optimal --solver-arg=-V
    --solver-arg=-o --solver-arg=bilevel_strategy_value_cuts=on
    --forbid "[[]strat-cuts[]] consensus structure")
endforeach()

# Joint duality fixing (C1.a): the rule itself on followers written down in
# the test, with the cases it must refuse.
beers_test_executable(beers-test-joint-fixing TestJointFixing.cpp)
beers_test(NAME beers_unit_joint_fixing COMMAND beers-test-joint-fixing)
# End to end (derivations in reference_optima.txt).  _chain: each variable is
# blocked by a row of the next one, and one takes its value from a row.
# _pair and nidda_50_50 (50 such pairs): the pair is fixed because two
# follower rows add up to a bound on the leader.  Every follower row of
# nidda_50_50 is then resolved and the model is infeasible as a plain LP;
# without the fixings the tree search does not finish in 300 s.
foreach(_relax lplp miplp)
  if(_relax STREQUAL "miplp")
    set(_relax_args --relaxation mip-lp)
  else()
    set(_relax_args)
  endif()
  beers_instance_test(beers_synth_joint_chain_${_relax}
    "synthetic/synth_joint_chain" 30 ${_relax_args}
    --require "Duality fixings +7 [(]lb 0, ub 6, row 1[)]$")
  beers_instance_test(beers_synth_joint_chain_off_${_relax}
    "synthetic/synth_joint_chain" 30 ${_relax_args}
    --solver-arg=-o --solver-arg=bilevel_ll_duality_fixing=off
    --forbid "Duality fixings")
  beers_instance_test(beers_synth_joint_chain_${_relax}_preset_literature
    "synthetic/synth_joint_chain" 30 ${_relax_args}
    --solver-arg=--preset --solver-arg=literature
    --forbid "Duality fixings")
  beers_instance_test(beers_synth_joint_pair_${_relax}
    "synthetic/synth_joint_pair" 30 ${_relax_args}
    --require "Duality fixings +4 [(]lb 0, ub 2, row 2[)]$")
  beers_instance_test(beers_nidda_50_50_infeasible_${_relax}
    "benchmark-mixed-integer/neos-3754480-nidda_50_50" 30 ${_relax_args}
    --expect-exit 2
    --require "Duality fixings +126 [(]lb 26, ub 50, row 50[)]$")
endforeach()

# Outward-rounded interval arithmetic and the elimination on it.
beers_test_executable(beers-test-basis-enclosure TestBasisEnclosure.cpp)
beers_test(NAME beers_unit_basis_enclosure COMMAND beers-test-basis-enclosure)

# Block bases (C1.f): the rule on followers written down in the test, with the
# cases it must refuse, and end to end (derivations in reference_optima.txt) an
# instance with one block of each kind.
beers_test_executable(beers-test-block-basis TestBlockBasis.cpp)
beers_test(NAME beers_unit_block_basis COMMAND beers-test-block-basis)
foreach(_relax lp-lp mip-lp)
  beers_instance_test(beers_synth_block_basis_${_relax}
    "synthetic/synth_block_basis" 30 --relaxation ${_relax} --require-optimal
    --require "Block bases +1 of 2, 2 variables")
  beers_instance_test(beers_synth_block_basis_off_${_relax}
    "synthetic/synth_block_basis" 30 --relaxation ${_relax} --require-optimal
    --solver-arg=-o --solver-arg=bilevel_ll_block_basis=off
    --forbid "Block bases")
  beers_instance_test(beers_synth_block_basis_${_relax}_preset_literature
    "synthetic/synth_block_basis" 30 --relaxation ${_relax}
    --solver-arg=--preset --solver-arg=literature
    --forbid "Block bases")
endforeach()
# lambda* next to the bounds that hold only at some optimal dual.  _reach: the
# exact strong-duality rows box a multiplier with the reachability bound 2,
# and lambda* has 6 there; without room for it the model is infeasible.
# (With the dead-row rule on, the row of a leader column fixed at 1 is an
# equation, and the exact rows are not built.)  _capacity: a certified network
# whose capacity links are published.
beers_instance_test(beers_synth_block_reach
  "synthetic/synth_block_reach" 30 --relaxation mip-lp --require-optimal
  --solver-arg=-o --solver-arg=bilevel_ll_dead_rows=off
  --require "Block bases +1 of 1, 8 variables"
  --require "adding the exact strong-duality rows")
beers_instance_test(beers_synth_block_capacity
  "synthetic/synth_block_capacity" 30 --require-optimal --solver-arg=-V
  --require "Block bases +1 of 1, 4 variables"
  --require "sd-capbound-lazy[]] published 2 links")
# _tie, _tie_free: prices that are zero in decimals and about 1e-16 as doubles.
# _constant: a variable that C1.a fixed although a row pushes it off its bound.
foreach(_relax lp-lp mip-lp)
  foreach(_case tie tie_free constant)
    beers_instance_test(beers_synth_block_${_case}_${_relax}
      "synthetic/synth_block_${_case}" 30 --relaxation ${_relax}
      --require-optimal --require "Block bases")
  endforeach()
endforeach()
# The certified blocks once more, in rational arithmetic outside the solver, and
# false certificates, which this check has to reject.
beers_test(NAME beers_block_bases_rejects
  COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/test_check_block_bases.py"
    "${CMAKE_CURRENT_BINARY_DIR}/block_bases_rejects"
    "${BEERS_INSTANCE_ROOT}/synthetic/synth_block_constant")
beers_test(NAME beers_block_bases_rational
  COMMAND ${Python3_EXECUTABLE}
    "${CMAKE_CURRENT_SOURCE_DIR}/check_block_bases.py" "$<TARGET_FILE:beers>"
    "${CMAKE_CURRENT_BINARY_DIR}/block_bases"
    "${BEERS_INSTANCE_ROOT}/synthetic/synth_block_basis"
    "${BEERS_INSTANCE_ROOT}/synthetic/synth_block_constant"
    "${BEERS_INSTANCE_ROOT}/synthetic/synth_optimistic"
    "${BEERS_INSTANCE_ROOT}/benchmark-mixed-integer/nexp-150-20-8-5_0_100")

# The boxes of the leader presolve (TestLeaderBoxes.cpp): a row that asks for a
# value beyond the box of a column never moves the box there.  In
# synth_crossed_leader_box, min -t with 2 t - x = 5 and t, x in [0, 1], a box
# moved to x = -3 satisfies the row, and the infeasible instance gets a solution.
# In synth_leader_box_roundoff the only value of t, 1.2, is the end of its box,
# and round-off in a row with an activity of 7e7 puts the bounds of the row on
# both sides of it.
beers_test_executable(beers-test-leader-boxes TestLeaderBoxes.cpp)
beers_test(NAME beers_unit_leader_boxes COMMAND beers-test-leader-boxes)
foreach(_relax mip-lp lp-lp)
  beers_instance_test(beers_synth_leader_box_roundoff_${_relax}
    "synthetic/synth_leader_box_roundoff" 30
    --relaxation ${_relax} --threads 1 --require-optimal)
endforeach()
foreach(_relax mip-lp lp-lp)
  foreach(_mode default literature nopresolve)
    set(_mode_args)
    if(_mode STREQUAL "literature")
      set(_mode_args --solver-arg=--preset --solver-arg=literature)
    elseif(_mode STREQUAL "nopresolve")
      set(_mode_args --solver-arg=-p --solver-arg=off)
    endif()
    beers_instance_test(beers_synth_crossed_leader_box_${_relax}_${_mode}
      "synthetic/synth_crossed_leader_box" 30
      --relaxation ${_relax} --threads 1 --expect-exit 2 ${_mode_args})
  endforeach()
endforeach()

# The point a solve reports is checked against the instance as loaded
# (TestInstanceCheck.cpp): a model with a wider box, a lost integrality or a
# lost row ends with "Numerical trouble", not Optimal.
beers_test_executable(beers-test-instance-check TestInstanceCheck.cpp)
beers_test(NAME beers_unit_instance_check COMMAND beers-test-instance-check)
# Rows with large sides, where doubles are further apart than the tolerance.
# synth_large_sides: presolve makes the follower row r2 (<= 110000000180) an
# equation, and the optimum is 5e-6 below the side: the row counts as loaded.
# _rounding: the optimum is 3e-5 off a leader row, less than one unit in the
# last place of its side.
foreach(_relax mip-lp lp-lp)
  foreach(_case "" _rounding)
    beers_instance_test(beers_synth_large_sides${_case}_${_relax}
      "synthetic/synth_large_sides${_case}" 30
      --relaxation ${_relax} --threads 1 --require-optimal)
  endforeach()
endforeach()

# Unit test pinning the duality-fixing SIGN CONVENTION (the spec's #1 trap:
# the solver stores the follower objective dl in MAXIMIZE convention).  Plain
# assert-style binary; see TestLLPresolve.cpp for the case table.
beers_test_executable(beers-test-ll-presolve TestLLPresolve.cpp)
beers_test(
  NAME beers_unit_ll_presolve_signs
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_signs"
)
# Same binary, second case table: C1.e (LL rows with D_p == 0).  Separate
# ctest case so a failure names the RULE, not just the file -- and because
# this arm builds the KKT dual block, which the sign arm has no need for.
beers_test(
  NAME beers_unit_ll_presolve_emptyd
  COMMAND beers-test-ll-presolve --emptyd
            "${BEERS_INSTANCE_ROOT}/synthetic/synth_emptyd"
)
# C1.d dominated bounds: ub side, lb side, the slack / non-singleton /
# fixed-side controls, apply_dominated commits + dual-column arithmetic.
beers_test(
  NAME beers_unit_ll_presolve_domb
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_domb"
)
# C1.b forced-row '=' flip beside a dead row, incl. their model lambdas.
beers_test(
  NAME beers_unit_ll_presolve_forced
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_forced"
)
# The dual block C3 tightens in Presolver: no front-end writer commits
# lambda_R1's ub or clamps the fixed-side mu (fast0507 wrong-infeasible
# bug class); elastic gated off.
beers_test(
  NAME beers_unit_ll_presolve_c3
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_c3"
)
# ULPresolve: leader-row FBBT + pure-leader dominated-column fixing.
beers_test(
  NAME beers_unit_ul_presolve
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_ulpre"
)
# ULPresolve on integer leaders: the FBBT bound 2/11 of X2 is rounded to 1
# (and counted as fixed) only when the KKT model keeps the leader
# integrality; the lp-lp arm keeps 2/11.
beers_test(
  NAME beers_unit_ul_presolve_integer
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_intbound_fbbt"
)
# C1.b ub-side bound RELEASE: FBBT tightens Y1's ub below its declared
# bound (release + mu_ub pin), Y2's ub stays attainable (control); the
# bilevel_ll_dead_rows=off arm is the mutation check.
beers_test(
  NAME beers_unit_ll_presolve_release
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_release"
)
# C1.c elastic-chain flip + its relax-and-reverify loop: RF1 pins positive
# (mu_lb_S released) and flips to '=', control row RC is untouched; the
# bilevel_ll_elastic_chain=off arm is the mutation check.  (The verification loop's
# drop branch is documented non-constructible through the loader; see the
# run_c1c header in TestLLPresolve.cpp.)
beers_test(
  NAME beers_unit_ll_presolve_c1c
  COMMAND beers-test-ll-presolve "${BEERS_INSTANCE_ROOT}/synthetic/synth_c1c"
)
