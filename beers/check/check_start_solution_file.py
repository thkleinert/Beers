#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""
CTest helper: a start solution through the option read_solution_file on a
bilevel model, under -r lp-lp and -r mip-lp.

  * the solver writes its optimal point (solution_file); handed back
    through read_solution_file, the MIP solver takes it as a feasible start
    with the same objective, and the run ends Optimal at the same value;
  * the same file with a column moved outside its bounds is not completed
    (that would solve a model with pairs as an LP): one warning says the
    point is not used, and the run ends Optimal at the same value.

synth_row_dual_small (optimum 1) gets a KKT point with objective 0 whose
follower row has slack 1e6 and dual 1e-6: with the row's coefficient of 1e6
that dual is not zero, the pair is violated, and the point is not taken.
It stays rejected when the run stops before another point is found, which is the
final check's verdict on it.
Neither is the optimal point with the dual -9e-7: its reduced cost is -0.9.
Duality fixing would settle the follower and is off.

usage: check_start_solution_file.py <beers> <instance> <synth_row_dual_small>
       <work dir>
"""
import os
import re
import subprocess
import sys

from beers_check_lib import environ_without

solver, instance, small, work = sys.argv[1:5]
os.makedirs(work, exist_ok=True)
ENV = environ_without("BEERS_")
NOT_USED = ("WARNING: User-supplied solution is infeasible and is not used: "
            "a model with complementarity pairs takes only a complete point "
            "that satisfies the bounds, rows and integrality")


def solve(relaxation, *options, instance):
    cmd = [solver, "-i", instance, "-r", relaxation, "-t", "60"]
    for o in options:
        cmd += ["-o", o]
    p = subprocess.run(cmd, env=ENV, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=300)
    return p.returncode, p.stdout


def run(relaxation, *options, instance=instance):
    code, out = solve(relaxation, *options, instance=instance)
    assert code == 0, (relaxation, options, code, out)
    assert re.search(r"^  Status +Optimal$", out, re.M), out
    m = re.search(r"^ +(\S+) [(]objective[)]$", out, re.M)
    assert m, out
    return float(m.group(1)), out


for relaxation in ("lp-lp", "mip-lp"):
    sol = os.path.join(work, "start-%s.sol" % relaxation)
    bad = os.path.join(work, "start-%s-outside.sol" % relaxation)
    for f in (sol, bad):
        if os.path.exists(f):
            os.remove(f)
    opt, _ = run(relaxation, "solution_file=" + sol)
    text = open(sol).read()
    # The first column value of the primal section, moved below any
    # column's lower bound.
    outside, n = re.subn(r"(# Columns \d+\n\S+) \S+\n", r"\1 -1e6\n", text,
                         count=1)
    assert n == 1, text[:400]
    with open(bad, "w") as f:
        f.write(outside)

    obj, out = run(relaxation, "read_solution_file=" + sol)
    m = re.search(r"^MIP start solution is feasible, objective value is "
                  r"(\S+)$", out, re.M)
    assert m, (relaxation, out)
    assert abs(float(m.group(1)) - opt) <= 1e-6 * max(1.0, abs(opt)), (
        relaxation, m.group(1), opt)
    assert abs(obj - opt) <= 1e-6 * max(1.0, abs(opt)), (relaxation, obj, opt)
    assert NOT_USED not in out, (relaxation, out)

    obj, out = run(relaxation, "read_solution_file=" + bad)
    assert out.count(NOT_USED) >= 1, (relaxation, out)
    assert "MIP start solution is" not in out, (relaxation, out)
    assert abs(obj - opt) <= 1e-6 * max(1.0, abs(opt)), (relaxation, obj, opt)
    print("%s: start point taken (objective %.10g), point outside its bounds "
          "not used, Optimal at %.10g both times" % (relaxation, opt, obj))

    # Follower: max y0 + y1 + y2, y0 + 1e6 y1 <= 1e6 + 1.  At y1 = 0 the
    # dual 1e-6 covers the reduced cost of y1.
    wrong = os.path.join(work, "start-%s-pair.sol" % relaxation)
    if os.path.exists(sol):
        os.remove(sol)
    # Both rules would settle the pair and the dual the points violate.
    fixing_off = "bilevel_ll_duality_fixing=off"
    blocks_off = "bilevel_ll_block_basis=off"
    opt, _ = run(relaxation, "solution_file=" + sol, fixing_off, blocks_off,
                 instance=small)
    assert abs(opt - 1) <= 1e-6, (relaxation, opt)
    solved = open(sol).read()
    pair = (("Y0", "1"), ("Y1", "0"), ("lambda_0", "1e-06"),
            ("lambda_ub_Y0", "0.999999"), ("lambda_ub_Y1", "0"),
            ("lower_0", "1"))
    sign = (("Y0", "1"), ("Y1", "1"), ("lambda_0", "-9e-07"),
            ("lambda_ub_Y0", "1.0000009"), ("lambda_ub_Y1", "1.9"),
            ("lower_0", "1000001"))
    for what, values in (("violated row pair", pair), ("negative dual", sign)):
        text = solved
        for name, value in values + (("stationarity_constr_for_var_1", "-1"),
                                     ("stationarity_constr_for_var_2", "-1")):
            text, n = re.subn(r"^%s \S+$" % name, "%s %s" % (name, value),
                              text, count=1, flags=re.M)
            assert n == 1, (name, text)
        with open(wrong, "w") as f:
            f.write(text)
        obj, out = run(relaxation, "read_solution_file=" + wrong, fixing_off,
                       blocks_off, instance=small)
        assert re.search(r"^MIP start solution is infeasible", out, re.M), (
            what, out)
        assert abs(obj - 1) <= 1e-6, (relaxation, what, obj)
        print("%s: start point with a %s not taken" % (relaxation, what))
        if values is pair:
            _, out = solve(relaxation, "read_solution_file=" + wrong,
                           fixing_off, blocks_off, "mip_max_nodes=0",
                           instance=small)
            for line in (r"  Status +Solution limit reached",
                         r"  Primal bound +inf",
                         r" +1 [(]compl[.] viol[.], max 1[)]"):
                assert re.search("^%s$" % line, out, re.M), (line, out)
            print("%s: nor by the final check" % relaxation)
