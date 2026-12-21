#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""The heuristic ledger (docs/heuristics.md, "The heuristic ledger").

Mode `limits`: nothing in the ledger depends on the time limit, so under
BEERS_DETERMINISTIC at -j 1 a solved instance has the same tree at two time
limits whose deadline no heuristic reaches: the same status, bounds, nodes,
LP iterations and ticks, and the same ledger line.

Mode `stock`: the stock heuristics draw the ledger.
On a network with exact strong-duality rows under lp-lp, RENS and RINS
run sub-MIPs: their rows charge the ledger a positive effort, RINS is also
refused in the tree (`skipped`), and RENS and RINS calls end on their cap
(it is their sub-MIPs' LP iteration limit); with mip_heuristic_effort = 0
no stock heuristic runs.  The rows add up to the ledger's spend.

Mode `stock-gap`: the closed-gap stop of the stock heuristics
(StockHeuristicScope).  With mip_abs_gap = 1e9 any incumbent closes the gap,
so no stock heuristic call starts with a point (the rows' point-at-start
count is 0), at -j 1 and at -j 2, where other tree workers run them too.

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


def solve(instance, relaxation, time_limit, extra_env=None, extra_args=(),
          threads=1):
    env = dict(os.environ, BEERS_DETERMINISTIC="1")
    if relaxation == "mip-lp":
        env["BEERS_ALLOW_MIP_LP"] = "1"  # internal relaxation (solver_options.md)
    env.update(extra_env or {})
    run = subprocess.run([solver, "-i", os.path.join(instances, instance),
                          "-r", relaxation, "-t", str(time_limit), "-j", str(threads),
                          "-V", *extra_args], env=env, text=True,
                         stdout=subprocess.PIPE,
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
elif mode == "stock":
    def rows_of(out):
        rows = {r["name"].strip(): r for r in ROW.finditer(out)}
        ledger = LEDGER.search(out)
        assert ledger, out
        # the charging rows, the stock ones included, add up to the
        # ledger's spend (printed to 1e-6 each)
        p_rows, n_rows = float(ledger["pr"]), float(ledger["nr"])
        assert abs(float(ledger["ps"]) - p_rows) <= 3e-6, ledger.group(0)
        assert abs(float(ledger["ns"]) - n_rows) <= 3e-6, ledger.group(0)
        return rows

    def stops(r):
        return [int(x) for x in r["stops"].split("/")]

    rc, out = solve("benchmark-network-interdiction/rndgraph-80_3-3-3_002",
                    "lp-lp", 120)
    assert rc == 0, out
    rows = rows_of(out)
    for name in ("RENS", "RINS"):
        r = rows.get(name)
        assert r and int(r["calls"]) > 0, (name, "did not run", out[-4000:])
        assert r["rest"].startswith("ledger") and float(r["effort"]) > 0.0, (
            name, "not charged", r.group(0))
    assert stops(rows["RINS"])[6] > 0, ("RINS never refused",
                                         rows["RINS"].group(0))
    # the per-call cap is the sub-MIPs' LP iteration limit: a RENS and a
    # RINS call end on it (on the account's left or the cap of 1)
    for name in ("RENS", "RINS"):
        st = stops(rows[name])
        assert st[1] + st[2] > 0, (name, "no call ended on its cap",
                                   rows[name].group(0))
    print("rndgraph-80_3-3-3_002 lp-lp:", rows["RENS"].group(0).strip(), "|",
          rows["RINS"].group(0).strip())
    # mip_heuristic_effort = 0 switches the stock heuristics off under the
    # ledger: no stock row, no admission
    rc, out = solve("benchmark-network-interdiction/rndgraph-80_3-3-3_002",
                    "lp-lp", 120,
                    extra_args=("-o", "mip_heuristic_effort=0",
                                "-o", "mip_max_nodes=300"))
    assert rc in (0, 8), (rc, out[-4000:])
    rows = rows_of(out)
    stock = [n for n in ("Randomized rounding", "Shifting", "ZI round",
                         "Root reduced cost", "RENS", "RINS",
                         "Feasibility pump", "Central rounding",
                         "Feasibility jump") if n in rows]
    assert not stock, ("stock rows with mip_heuristic_effort = 0", stock)
    print("rndgraph-80_3-3-3_002 lp-lp, mip_heuristic_effort = 0: no stock row")
elif mode == "stock-gap":
    STOCK = ("Randomized rounding", "Shifting", "ZI round", "Root reduced cost",
             "RENS", "RINS", "Feasibility pump", "Central rounding",
             "Feasibility jump")
    for threads in (1, 2):
        rc, out = solve("benchmark-network-interdiction/rndgraph-80_3-3-3_002",
                        "lp-lp", 120, extra_args=("-o", "mip_abs_gap=1e9"),
                        threads=threads)
        assert rc == 0, out[-4000:]
        rows = {r["name"].strip(): r for r in ROW.finditer(out)}
        stock = {n: rows[n] for n in STOCK if n in rows}
        assert stock, ("no stock row", out[-4000:])
        late = [r.group(0).strip() for r in stock.values()
                if int(r["pt0"]) > 0]
        assert not late, ("stock calls started with a point", late)
        print(f"rndgraph-80_3-3-3_002 lp-lp -j {threads}, mip_abs_gap = 1e9:",
              ", ".join(f"{n} {r['calls']} call(s)" for n, r in stock.items()))
else:
    sys.exit(f"unknown mode {mode}")
print("PASS")
