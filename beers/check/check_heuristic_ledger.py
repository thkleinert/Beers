#!/usr/bin/env python3
"""The heuristic ledger (issue #461, docs/heuristics.md, "The heuristic
ledger").

Mode `limits`: nothing in the ledger depends on the time limit, so under
BEERS_DETERMINISTIC at -j 1 a solved instance has the same tree at two time
limits whose deadline no heuristic reaches: the same status, bounds, nodes,
LP iterations and ticks, and the same ledger line.

Mode `nopoint`: mine-90-10_50_50 is bilevel infeasible, so every heuristic
run starts without a point.  A low policy rate (BEERS_TICKS_PER_SEC) makes
the runs' effort large against the root's no-point offset N = 45.  At the
end of the root N must be spent to within the largest floor (1) and not
beyond it by more than the runs' measured overshoots past their caps (a
DVS walk's effort past its cap, a PADM run's ticks past its tick limit,
from their -V and BEERS_PADM_DEBUG lines).  After the root a no-point run
may draw N only from the tree's share: the tree's N spend is at most
q W (the allowance at the end less the root's spend, counted at most N)
plus overshoot; the point account is never overdrawn beyond overshoot.
The line's forgiven root N excess is the root's N spend above its printed
allowance, and each account's left is max(0, allowance - spent + forgiven).
"""
import os
import re
import subprocess
import sys

from beers_check_lib import solving_report_values

mode, solver, instances = sys.argv[1:4]

LEDGER = re.compile(r"^ +ledger (?:at the end of the root: (?P<root>.*); )?"
                    r"at the end: P (?P<pa>\S+) / spent (?P<ps>\S+) / left "
                    r"(?P<pl>\S+), N (?P<na>\S+) / spent (?P<ns>\S+) / left "
                    r"(?P<nl>\S+) \(rows (?P<pr>\S+) \+ (?P<nr>\S+)\); "
                    r"N forgiven (?P<nf>\S+)$", re.M)
ROW = re.compile(
    r"^    (?P<name>\S.{0,19}?) +(?P<calls>\d+) +(?P<pt0>\d+) +(?P<found>\d+)"
    r" +(?P<acc>\d+) +(?P<effort>[0-9.]+|-) +(?P<wall>[0-9.]+)  "
    r"(?P<stops>\d+(?:/\d+){6})  (?P<rest>.*)$", re.M)


def solve(instance, relaxation, time_limit, extra_env=None):
    env = dict(os.environ, BEERS_DETERMINISTIC="1")
    if relaxation == "mip-lp":
        env["BEERS_ALLOW_MIP_LP"] = "1"  # internal relaxation (solver_options.md)
    env.update(extra_env or {})
    run = subprocess.run([solver, "-i", os.path.join(instances, instance),
                          "-r", relaxation, "-t", str(time_limit), "-j", "1",
                          "-V"], env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=900)
    return run.returncode, run.stdout


if mode == "limits":
    for instance, relaxation, limits in (
            ("benchmark-interdiction/general20-20-10-20-20-4", "lp-lp", (60, 600)),
            ("benchmark-mixed-integer/bmilplib_110_10", "mip-lp", (60, 600))):
        seen = []
        for t in limits:
            rc, out = solve(instance, relaxation, t)
            assert rc == 0, out
            values = solving_report_values(
                out, ("Status", "Primal bound", "Dual bound", "Nodes",
                      "LP iterations", "Synthetic ticks"))
            assert values[0] == "Optimal", out
            ledger = LEDGER.search(out)
            assert ledger, out
            seen.append((tuple(values), ledger.group(0).strip()))
        assert seen[0] == seen[1], (instance, relaxation, seen)
        print(f"{instance} {relaxation}: the same tree at -t {limits}: "
              f"{seen[0]}")
elif mode == "nopoint":
    tps = 2e6
    rc, out = solve("benchmark-pure-integer/mine-90-10_50_50", "lp-lp", 120,
                    {"BEERS_TICKS_PER_SEC": "2e6", "BEERS_PADM_DEBUG": "1"})
    assert rc == 2, out   # bilevel infeasible
    ledger = LEDGER.search(out)
    assert ledger, out
    root = re.search(r"P (\S+) / spent (\S+), N (\S+) / spent (\S+)$",
                     ledger["root"] or "")
    assert root, ("the run must reach the tree", ledger.group(0))
    n_root_alw, n_root = float(root.group(3)), float(root.group(4))
    n_alw, n_spent = float(ledger["na"]), float(ledger["ns"])
    p_alw, p_spent = float(ledger["pa"]), float(ledger["ps"])
    n_left, p_left = float(ledger["nl"]), float(ledger["pl"])
    n_forgiven = float(ledger["nf"])
    # the runs' overshoots past their caps, as measured
    over = [max(0.0, float(e) - float(c)) for c, e in re.findall(
        r"^\[dvs[^\]]*\] .* cap=(\S+) .* eff=(\S+) ", out, re.M)]
    over += [max(0.0, float(u) - float(l)) / tps for u, l in re.findall(
        r"^\[padm-(?:root|alt|lift|node)-dbg\] .*?ticks_used=(\S+) "
        r"tick_limit=(\S+)", out, re.M)]
    over += [max(0.0, float(u) - float(b)) / tps for b, u in re.findall(
        r"^\[padm-node-dbg\] .*?budget_ticks=(\S+) ticks_used=(\S+)",
        out, re.M)]
    slack = sum(over) + 1e-6
    # the root's N allowance as the solver prints it: spent to within the
    # largest floor (1), and not beyond it by more than the overshoots
    assert n_root_alw - 1.0 <= n_root <= n_root_alw + slack, (
        "N at the end of the root", n_root, n_root_alw, slack,
        ledger.group(0))
    tree_share = n_alw - min(n_root_alw, n_root)   # q W at the end
    # the tree does not count the root's N spend above N: the line prints
    # it, and what is left is the allowance less the spend net of it
    assert abs(n_forgiven - max(0.0, n_root - n_root_alw)) <= 2e-6, (
        "N forgiven", ledger.group(0))
    assert abs(n_left - max(0.0, n_alw - n_spent + n_forgiven)) <= 4e-6, (
        "N left", ledger.group(0))
    assert abs(p_left - max(0.0, p_alw - p_spent)) <= 3e-6, (
        "P left", ledger.group(0))
    assert n_spent - n_root <= tree_share + slack, (
        "the tree drew N beyond its share", ledger.group(0), slack)
    assert p_spent <= p_alw + slack, ("P overdrawn", ledger.group(0), slack)
    print(f"mine-90-10_50_50: root N {n_root} of 45 (overshoots {sum(over):.6f}),"
          f" tree N {n_spent - n_root:.6f} of share {tree_share:.6f},"
          f" P {p_spent} of {p_alw}")
else:
    sys.exit(f"unknown mode {mode}")
print("PASS")
