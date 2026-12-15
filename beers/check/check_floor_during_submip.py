#!/usr/bin/env python3
"""
CTest helper: in the asynchronous tree the workers' test of the free-memory
floor (bilevel_min_free_memory) ends a running guessed-cutoff sub-MIP call
(issue #288), and the call's complementarity root probe sees the stop at
its next poll (issue #325).

Worker 0 runs the pauses and calls the guessed-cutoff sub-MIP inline; the
other workers keep plunging during a call and test the floor at each pass
of their loop.  The floor stops the solve only while the process holds at
least 1 GB, so the run sets the floor above any machine's memory (it holds
from the start) and loads rss_ballast with LD_PRELOAD.  At a point of the
call (the second argument) the ballast raises the resident set to 1.2 GB
in the calling thread and holds that thread until another worker has read
the floor, latched it and set the tree's stop flag (rss_ballast.cpp says
how it sees that).  The call then resumes with the stop set, so the run
does not depend on which comes first, a floor reading or the call's LP
iteration limit, nor on the machine's speed:

  call   the point is the call's start line: the sub-MIP starts with the
         stop set and ends at its first check of the flag (its presolve
         and its limit checks poll it);
  probe  the point is the entry of the sub-MIP's complementarity root
         probe (BEERS_PROBE_TRACE): the pass must end at its first poll,
         before it scans a pair, where a pass that does not poll the
         flag scans until its own limits end it.

Either way:

  * the floor trips during the call: the ballast reports that a worker
    latched it while the call was held;
  * the run stops with "Memory limit reached" and the floor warning;
  * the call ends through the tree's stop flag: it reports fewer sub-MIP LP
    iterations than its limit (allowance minus setup), and neither a better
    point nor a refuted guess (on mod010-0.500000 at seed 9 the first call
    runs to its limit, about 4 000 to 5 000 iterations, and finds nothing);
  * no further call starts.

The solver must not reach 1 GB on its own before the call.  Its resident
set grows with the nodes (the workers' LP start caches), past 1 GB
somewhere between 5 000 and 10 500 nodes, so the call has to start well
before that.  A call needs an incumbent, and on this instance only the tree
finds one: once the tree runs on four workers the node of the first
incumbent depends on their interleaving (at seed 0, from 1 200 to past
10 500 nodes, the later ones under load or after pair restarts).  So the run
uses seed 9, whose tree finds its first incumbent at node 72 while it still
runs serially (the tree goes parallel once 32 nodes are open, at node 104):
that incumbent does not depend on the workers, and the call then starts at
worker 0's first plunge after 50 000 LP iterations, near node 750, with
about 330 MB resident.  The script checks that the first incumbent comes
before the tree goes parallel.  The ctest entry reserves four processors,
so on a smaller machine it runs alone.

usage: check_floor_during_submip.py <beers> <instance-root> <rss_ballast.so>
                                    call|probe
"""
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

solver, root, ballast, point = (sys.argv[1], Path(sys.argv[2]), sys.argv[3],
                                sys.argv[4])
assert point in ("call", "probe"), point
INSTANCE = root / "benchmark-pure-integer/mod010-0.500000"
START = re.compile(r"^\[guessed-cutoff\] start at work ([0-9]+) node "
                   r"([0-9]+): allowance ([0-9]+) setup ([0-9]+) ")
END = re.compile(r"^\[guessed-cutoff\] at work ([0-9]+) node ([0-9]+): "
                 r"allowance ([0-9]+) setup ([0-9]+) sub-MIP LP iterations "
                 r"([0-9]+) guess \S+ lb \S+ ub_before (\S+) ub_after (\S+) "
                 r"time ([0-9.]+)( infeasible)?$")
FLOOR = re.compile(r"Available memory [0-9]+ MB is below the floor of "
                   r"[0-9]+ MB \(this process holds ([0-9]+) MB\): stopping")
PASS = re.compile(r"^\[probe\] pass done: scanned=([0-9]+) ")

with tempfile.TemporaryDirectory() as tmp:
    report_path = os.path.join(tmp, "report")
    err_path = os.path.join(tmp, "stderr")
    env = {k: v for k, v in os.environ.items() if not k.startswith("BEERS_")}
    env["BEERS_ALLOW_MIP_LP"] = "1"
    if point == "probe":
        env["BEERS_PROBE_TRACE"] = "1"
    env["RSS_BALLAST_AT"] = point
    env["RSS_BALLAST_REPORT"] = report_path
    env["LD_PRELOAD"] = ":".join(
        p for p in (env.get("LD_PRELOAD", ""), ballast) if p)
    args = [solver, "-i", str(INSTANCE), "-r", "mip-lp", "-j", "4",
            "-t", "300", "-V", "--seed", "9",
            "-o", "bilevel_min_free_memory=1e12"]
    # The probe trace goes to stderr, apart from the log, so that its lines
    # do not split the log's.
    with open(err_path, "w") as err:
        p = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                           stderr=err, timeout=600)
    code = p.returncode
    lines = p.stdout.splitlines()
    ballast_report = Path(report_path).read_text().splitlines() \
        if os.path.exists(report_path) else []
    err_text = Path(err_path).read_text()

out = "\n".join(lines)
start = next((m for m in map(START.match, lines) if m), None)
# The first incumbent (a row of the node table with a source letter) comes
# while the tree is serial: the node it is found at stays below the node at
# which the first asynchronous tree went parallel.
first_inc = re.search(r"^ [A-Za-z] +([0-9]+) ", out, re.M)
armed = re.search(r"^\[async-tree\] .* armed-at-node=(-?[0-9]+) ", out, re.M)
assert first_inc and armed and \
    0 <= int(first_inc.group(1)) < int(armed.group(1)), (
        "the first incumbent did not come before the tree went parallel",
        first_inc and first_inc.group(1), armed and armed.group(1), out)
assert start, ("no guessed-cutoff call started", out)
report = out.rsplit("Solving report", 1)[-1]
assert re.search(r"^  Tree search +parallel, asynchronous, 4 workers$",
                 out, re.M), out
status = re.search(r"^  Status +(.*)$", report, re.M)
assert status and code == 7 and status.group(1) == "Memory limit reached", (
    code, status and status.group(1), out)
floor = FLOOR.search(out) or FLOOR.search(err_text)
assert floor and int(floor.group(1)) >= 1024, ("no floor warning", out)

# The trigger call's end line carries the same work as its start line.
first = next(i for i, l in enumerate(lines) if START.match(l) is not None
             and START.match(l).group(1) == start.group(1))
end = next((m for m in map(END.match, lines[first + 1:])
            if m and m.group(1) == start.group(1)), None)
assert end, ("the call logged no end", out)
allowance, setup = int(end.group(3)), int(end.group(4))
iters = int(end.group(5))
assert not end.group(9), ("the call refuted its guess before the stop: "
                          "inconclusive", out)
assert float(end.group(7)) == float(end.group(6)), (
    "the call found a better point before the stop: inconclusive", out)
assert iters < allowance - setup, (
    "the call ran to its LP iteration limit: the floor did not stop it",
    iters, allowance - setup, out)
assert not any(START.match(l) for l in lines[first + 1:]), (
    "a call started after the floor tripped", out)
# The floor tripped while the ballast held the call at its point.
assert ballast_report and ballast_report[0].startswith("placed " + point), (
    "the ballast was not placed at the call's " + point, ballast_report, out)
assert len(ballast_report) > 1 and ballast_report[1] == "latched", (
    "no worker latched the floor while the call was held", ballast_report, out)
passes = [m for m in map(PASS.match, ballast_report[2:]) if m]
if point == "probe":
    # The root probe of the call polls the stop flag before each pair it
    # scans: with the stop set at its entry it scans none.
    assert passes, ("the call's root probe logged no pass", ballast_report)
    assert int(passes[0].group(1)) == 0, (
        "the call's root probe scanned pairs after the stop",
        passes[0].group(0))
print("call at work", start.group(1), "node", start.group(2), "stopped after",
      iters, "of", allowance - setup, "sub-MIP LP iterations in",
      end.group(8), "s (node %s at its end);" % end.group(2),
      "ballast:", "; ".join(ballast_report))
