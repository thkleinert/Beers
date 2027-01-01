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

Mode `lanes`: the root PADM lanes draw a ledger of their own.  With
BEERS_TEST_PADM_LANES_SEQUENTIAL they run at -j 1, so the run is
deterministic: their rows charge the lane ledger, whose rows add up to its
spend, the join leaves the serial chain's ledger as it was (the -V line of
each lane prints what both ledgers have left), and every engine that runs
before the join has the row it has without lanes.  At -j 3 the lanes run
beside the chain; both ledgers' rows add up as well, the lanes' effort limit
is 1.1 times the effort of the chain's rows, and the heuristics table shows
a lane's objective exactly when the lane found a point that was not dropped.
On interKP-400-100-4-4 the penalty lane, which goes on far past the limit when
nothing limits it, ends below half of that effort.
"""
import os
import re
import subprocess
import sys

from beers_check_lib import solving_report_values

mode, solver, instances = sys.argv[1:4]

LEDGER, LANE_LEDGER = (
    re.compile(r"^ +" + name + r" (?:at the end of the root: (?P<root>.*); )?"
               r"at the end: P (?P<pa>\S+) / spent (?P<ps>\S+) / left "
               r"(?P<pl>\S+), N (?P<na>\S+) / spent (?P<ns>\S+) / left "
               r"(?P<nl>\S+) \(rows (?P<pr>\S+) \+ (?P<nr>\S+)\); "
               r"N forgiven (?P<nf>\S+)$", re.M)
    for name in ("ledger", "lane ledger"))
ROW = re.compile(
    r"^    (?P<name>\S.{0,19}?) +(?P<calls>\d+) +(?P<pt0>\d+) +(?P<found>\d+)"
    r" +(?P<acc>\d+) +(?P<effort>[0-9.]+|-) +(?P<wall>[0-9.]+)  "
    r"(?P<stops>\d+(?:/\d+){6})  (?P<rest>.*)$", re.M)


def solve(instance, relaxation, time_limit, extra_env=None, extra_args=(),
          threads=1):
    env = dict(os.environ, BEERS_DETERMINISTIC="1")
    env.update(extra_env or {})
    run = subprocess.run([solver, "-i", os.path.join(instances, instance),
                          "-r", relaxation, "-t", str(time_limit), "-j", str(threads),
                          "-V", *extra_args], env=env, text=True,
                         stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=900)
    return run.returncode, run.stdout


def check_sums(out, pattern, account):
    """The rows charging `account` add up to its ledger's spend, and what is
    left is the allowance less the spend plus the forgiven root N excess
    (each printed to 1e-6).  Returns the ledger line."""
    line = pattern.search(out)
    assert line, (account, out[-4000:])
    v = {k: float(x) for k, x in line.groupdict().items() if k != "root"}
    assert abs(v["ps"] - v["pr"]) <= 3e-6, line.group(0)
    assert abs(v["ns"] - v["nr"]) <= 3e-6, line.group(0)
    assert abs(v["pl"] - max(0.0, v["pa"] - v["ps"])) <= 3e-6, line.group(0)
    assert abs(v["nl"] - max(0.0, v["na"] - v["ns"] + v["nf"])) <= 4e-6, (
        line.group(0))
    charged = sum(float(r["effort"]) for r in ROW.finditer(out)
                  if r["rest"].split("  ")[0].split(",")[0] == account
                  and r["effort"] != "-")
    n_rows = len(ROW.findall(out))
    assert abs(charged - v["ps"] - v["ns"]) <= 0.0005 * n_rows + 3e-6, (
        account, "table rows", charged, line.group(0))
    return line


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
    # joint duality fixing proves the instance infeasible in presolve
    rc, out = solve("benchmark-pure-integer/mine-90-10_50_50", "lp-lp", 120,
                    {"BEERS_TICKS_PER_SEC": "2e6", "BEERS_PADM_DEBUG": "1"},
                    ("-o", "bilevel_ll_duality_fixing=off"))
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
        # the charging rows, the stock ones included, add up to the
        # ledger's spend
        check_sums(out, LEDGER, "ledger")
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
elif mode == "lanes":
    LANES = ("PADM (dual seed)", "PADM (penalty)")
    BEFORE_JOIN = ("Completion", "Polish", "PADM", "PADM (alt)")
    JOIN = re.compile(r"^\[padm-lanes\] \S+ secs=\S+ effort=(\S+) .*"
                      r" ledger_left=(\S+)/(\S+)"
                      r" lane_ledger_left=(\S+)/(\S+)", re.M)
    JOINED = re.compile(r"^\[padm-lanes\] (\S+) secs=.* effort=(\S+)"
                        r" effort_limit=(\S+)"
                        r" found=([01]) obj=(\S+) .*?( dropped)?$", re.M)
    TAGS = dict(zip(("padm-dual-first", "padm-scale-aware"), LANES))

    def row_table(out):
        return {r["name"].strip(): r for r in ROW.finditer(out)}

    def check_table(out):
        # the Heuristics table of the (one) root pass: a lane's objective,
        # or "--" for a lane without a point or with a dropped one
        joined = JOINED.findall(out)
        assert len(joined) == 2, out[-4000:]
        for tag, _, _, found, obj, dropped in joined:
            shown = re.findall(r"^  [* ] " + re.escape(TAGS[tag])
                               + r" +(\S+) +[0-9.]+$", out, re.M)
            want = obj if found == "1" and not dropped else "--"
            assert shown == [want], (tag, shown, want, out[-4000:])
        return joined

    for instance, relaxation, cut in (
            # PADM without a point in hand (account N), a MIP first block
            ("benchmark-mixed-integer/bmilplib_110_10", "mip-lp", False),
            # the completion's point in hand (account P)
            ("benchmark-interdiction/general20-20-10-20-20-4", "lp-lp", False),
            # the penalty lane wants 17 times its effort limit
            ("benchmark-interdiction/interKP-400-100-4-4", "mip-lp", True)):
        # one node: the table is the root's
        args = ("-o", "mip_max_nodes=1")
        rc, plain = solve(instance, relaxation, 120, extra_args=args)
        assert rc in (0, 8), plain[-4000:]
        assert not LANE_LEDGER.search(plain), "a lane ledger without lanes"
        rc, seq = solve(instance, relaxation, 120,
                        {"BEERS_TEST_PADM_LANES_SEQUENTIAL": "1"}, args)
        assert rc in (0, 8), seq[-4000:]
        rows, base = row_table(seq), row_table(plain)
        for name in LANES:
            r = rows.get(name)
            assert r and int(r["calls"]) == 1 and float(r["effort"]) > 0.0, (
                name, "did not run", seq[-4000:])
            assert r["rest"].startswith("lane ledger"), r.group(0)
        check_sums(seq, LEDGER, "ledger")
        lane = check_sums(seq, LANE_LEDGER, "lane ledger")
        # the join: the chain's ledger does not move, the lanes' does
        joins = [tuple(map(float, m)) for m in JOIN.findall(seq)]
        assert len(joins) == 2, seq[-4000:]
        (_, p1, n1, lp1, ln1), (e2, p2, n2, lp2, ln2) = joins
        assert (p1, n1) == (p2, n2), ("a lane charged the chain", joins)
        assert e2 > 0.0 and lp2 + ln2 < lp1 + ln1, joins
        # what ran before the join is what runs without lanes
        for name in BEFORE_JOIN:
            assert (name in rows) == (name in base), name
            if name in rows:
                a, b = rows[name], base[name]
                assert (a["calls"], a["effort"], a["stops"]) == (
                    b["calls"], b["effort"], b["stops"]), (
                        a.group(0), b.group(0))
        rc, par = solve(instance, relaxation, 120, extra_args=args, threads=3)
        assert rc in (0, 8), par[-4000:]
        check_sums(par, LEDGER, "ledger")
        check_sums(par, LANE_LEDGER, "lane ledger")
        joined = check_table(par)
        # the chain's engines: what the built-in ledger was charged between
        # the lanes' start and the chain's end (rows rounded to 1e-3)
        chain = [r for r in ROW.finditer(par)
                 if r["name"].strip() in BEFORE_JOIN + ("DVS (root LP)",)]
        effort = sum(float(r["effort"]) for r in chain)
        for _, _, limit, _, _, _ in joined:
            assert abs(float(limit) - 1.1 * effort) <= 6e-4 * len(chain), (
                limit, effort, par[-4000:])
        # the sequential lanes keep their full budgets
        full = check_table(seq)
        assert [j[2] for j in full] == ["inf", "inf"], seq[-4000:]
        if cut:
            # the limit reaches the lane: it ends far below its full effort
            (_, used, limit, *_), (_, wanted, *_) = joined[1], full[1]
            assert float(wanted) > 10.0 * float(limit), (wanted, limit)
            assert float(used) < 0.5 * float(wanted), (
                used, wanted, limit, par[-4000:])
        print(f"{instance} {relaxation}: chain left {p1}/{n1} at the join;",
              lane.group(0).strip())
else:
    sys.exit(f"unknown mode {mode}")
print("PASS")
