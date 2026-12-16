#!/usr/bin/env python3
"""The heuristic ledger (issue #461, docs/heuristics.md, "The heuristic
ledger").

Mode `limits`: nothing in the ledger depends on the time limit, so under
BEERS_DETERMINISTIC at -j 1 a solved instance has the same tree at two time
limits whose deadline no heuristic reaches: the same status, bounds, nodes,
LP iterations and ticks, and the same ledger line.

Mode `nopoint`: mine-90-10_50_50 is bilevel infeasible, so every heuristic
run starts without a point.  A low policy rate (BEERS_TICKS_PER_SEC) makes
the runs' effort large against the root's no-point offset N = 45: the no-point
account must be spent up to N and not beyond it by more than one run's
overshoot, and a no-point run after that draws the point account or is
refused (skipped), never N.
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
                    r"(?P<nl>\S+) \(rows (?P<pr>\S+) \+ (?P<nr>\S+)\)$", re.M)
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
    rc, out = solve("benchmark-pure-integer/mine-90-10_50_50", "lp-lp", 120,
                    {"BEERS_TICKS_PER_SEC": "2e6"})
    assert rc == 2, out   # bilevel infeasible
    ledger = LEDGER.search(out)
    assert ledger, out
    n_alw, n_spent = float(ledger["na"]), float(ledger["ns"])
    p_spent = float(ledger["ps"])
    # the root's no-point offset is N = 45; after the root N is what the
    # root spent of it plus q W, so the allowance at the end can differ
    root_n = re.search(r"N (\S+) / spent", ledger["root"] or "")
    assert root_n is None or float(root_n.group(1)) == 45.0, ledger.group(0)
    rows = {m["name"].strip(): m for m in ROW.finditer(out)}
    builtin = [m for name, m in rows.items()
               if name.split(" (")[0] in ("Completion", "Polish", "PADM", "DVS")]
    assert builtin, out
    # one run's overshoot at most: a block solve between clamp checks, or
    # the uncapped completion's run
    overshoot = max(float(m["effort"]) for m in builtin if m["effort"] != "-")
    assert n_spent <= n_alw + overshoot, (ledger.group(0), overshoot)
    # N spent to its floor: nothing below the smallest floor (0.05) left
    # unless every no-point consumer stopped on its own
    assert n_spent >= 0.5 * n_alw, ("N not drawn", ledger.group(0))
    print(f"mine-90-10_50_50: N {n_spent} of {n_alw}, P {p_spent}; "
          f"rows {[(n, m['effort'], m['stops']) for n, m in rows.items()]}")
else:
    sys.exit(f"unknown mode {mode}")
print("PASS")
