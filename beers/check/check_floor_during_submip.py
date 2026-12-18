#!/usr/bin/env python3
"""
CTest helper: the free-memory floor (bilevel_min_free_memory) and the
guessed-cutoff sub-MIP call.  The call runs inline in the tree (in the
asynchronous tree on worker 0, inside a plunge), and its sub-MIP tests the
floor of the solve that runs it at its own polls (HighsMipSolver::
stopRequested: its presolve, the entry check after presolve, its limit
checks and its complementarity root probe), beside the tree's stop flag,
which exists only at two or more threads.  A call the floor stops ends
interrupted, and the solve then stops with the memory status: at one
thread at the serial tree's next limit check, at two or more at the next
pass of any worker's loop, which sets the tree's stop flag.

The floor stops the solve only while the process holds at least 1 GB, so
the run sets the floor above any machine's memory (it holds from the start)
and loads floor_hold.cpp with LD_PRELOAD (the third argument), which raises
the resident set to 1.2 GB in a thread of the call.  The fourth
argument says when, and what the run tests; the fifth is the thread count
(1 or 4; sweep only at 1):

  entry  At the first call's start line; the helper then holds the calling
         thread 0.5 s, more than the interval between two floor readings
         (0.25 s of solve time), so the call's first floor test finds a
         reading due (which sees the raised resident set) or the floor
         latched.  The call ends at that test, in its presolve or at its
         entry check, before it counts an LP iteration: it reports 0 sub-MIP
         LP iterations, whatever the machine's speed.  At one thread there
         is no other thread that reads the floor and no stop flag, so the
         call's own test is what ends it; at four threads another worker
         may read the floor during the hold and set the stop flag first,
         which ends the call at the same test.
  probe  Inside the first floor reading that a call's sub-MIP makes from
         its complementarity root probe (floor_hold.cpp says how it sees
         it; at four threads the probe runs on several threads, at one on
         the calling thread), before the reading opens the resident-set
         file: that reading
         is the first to see the raised resident set, so the probe's poll
         that made it trips the floor and ends the probe, and the sub-MIP
         ends at its next poll on the latch.  At one thread the run turns
         the probe LP census on (BEERS_LP_PROBE_LOG; floor_hold notes the
         census file's length at the placing), and the script asserts that
         the probe pass in progress solved no further LP after the placing
         and ended: the probe stopped at its own poll, not only the
         sub-MIP at its next limit check.  On mod010 the root probe takes
         about 1.8 s of the call.  Since the reading that trips the floor
         is the call's own, the stop does not depend on any other worker.
         The probe runs after the sub-MIP's presolve and root LP, so the
         stop comes inside a working sub-MIP; how many LP iterations the
         root LP took depends on where the call lands in the tree and is
         not asserted.  What stays on the clock: a reading of the call must
         fall inside its probe, that is the probe must last longer than one
         reading interval and, at four threads, the call must win a reading
         slot against the other workers (one reading per 0.25 s over all
         threads); a slower machine lengthens the probe and makes this
         likelier.  When no reading of the call falls in its probe the
         helper places nothing, the call runs to its LP iteration limit, and
         the test fails with "no floor reading of the call's root probe".
  sweep  As probe at one thread, with the calling thread paused 0.5 s at
         the probe pass's first LP census line (its warm base solve), so
         the poll that trips the floor is one of the propagation-only
         sweep that comes next; the pass's base re-solve and pre-sniff
         solve between the sweep and the scans must not run.  This
         schedule needs no reading to fall inside the probe by chance.

In all cases:

  * the run stops with "Memory limit reached", exit code 7 and one floor
    warning;
  * the call ends through its own stop test: it reports fewer sub-MIP LP
    iterations than its limit (allowance minus setup), and neither a better
    point nor a refuted guess (on mod010-0.500000 at seed 9 the first call
    runs to its limit, about 4 100 iterations, and finds nothing; a call
    that finds a point or refutes its guess before the stop makes the run
    inconclusive and fails it as such);
  * no further call starts.

The solver must not reach 1 GB on its own before the call.  Its resident
set grows with the nodes (the workers' LP start caches), past 1 GB
somewhere between 5 000 and 19 000 nodes, so the call has to start well
before that.  A call needs an incumbent, and on this instance only the tree
finds one: once the tree runs on four workers the node of the first
incumbent depends on their interleaving (at seed 0, from 1 200 to past
10 500 nodes).  So the run uses seed 9, whose tree finds its first
incumbent early, while it still runs serially (at four threads the tree
goes parallel once 32 nodes are open): that incumbent does not depend on
the workers, and the call then starts at worker 0's first plunge after
50 000 LP iterations, some 700 to 900 nodes in, with about 330 MB
resident.  These node numbers move with the tree's work schedule (the
heuristics' budgets, for one), and no assertion reads them: the script
needs one guessed-cutoff call that reaches its root probe and fails with
"no guessed-cutoff call on mod010-0.500000 at seed 9" when none comes.  At
four threads it checks that the first incumbent comes before the tree goes
parallel, the precondition of the call coming early.  The script checks
these preconditions first, each with a message that names it, and the
outcome after them.  The ctest entries reserve as many processors as the
run has threads.

usage: check_floor_during_submip.py <beers> <instance-root> <floor_hold.so>
                                    entry | probe | sweep  <threads: 1 | 4>
"""
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

from beers_check_lib import environ_without

solver, root, helper, mode, threads = (sys.argv[1], Path(sys.argv[2]),
                                       sys.argv[3], sys.argv[4],
                                       int(sys.argv[5]))
assert mode in ("entry", "probe", "sweep"), mode
assert mode != "sweep" or threads == 1, (mode, threads)
assert threads in (1, 4), threads
INSTANCE = root / "benchmark-pure-integer/mod010-0.500000"
START = re.compile(r"^\[guessed-cutoff\] start at work ([0-9]+) node "
                   r"([0-9]+): allowance ([0-9]+) setup ([0-9]+) ")
END = re.compile(r"^\[guessed-cutoff\] at work ([0-9]+) node ([0-9]+): "
                 r"allowance ([0-9]+) setup ([0-9]+) sub-MIP LP iterations "
                 r"([0-9]+) guess \S+ lb \S+ ub_before (\S+) ub_after (\S+) "
                 r"time ([0-9.]+)( infeasible)?$")
FLOOR = re.compile(r"Available memory [0-9]+ MB is below the floor of "
                   r"[0-9]+ MB \(this process holds ([0-9]+) MB\): stopping")

with tempfile.TemporaryDirectory() as tmp:
    env = environ_without("BEERS_")
    env["BEERS_ALLOW_MIP_LP"] = "1"
    env["LD_PRELOAD"] = ":".join(
        p for p in (env.get("LD_PRELOAD", ""), helper) if p)
    report_path = os.path.join(tmp, "report")
    env["FLOOR_HOLD_REPORT"] = report_path
    env["FLOOR_HOLD_AT"] = "start" if mode == "entry" else mode
    census_path = os.path.join(tmp, "census")
    if mode != "entry" and threads == 1:
        env["BEERS_LP_PROBE_LOG"] = census_path
    args = [solver, "-i", str(INSTANCE), "-r", "mip-lp", "-j", str(threads),
            "-t", "300", "-V", "--seed", "9",
            "-o", "bilevel_min_free_memory=1e12"]
    p = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=600)
    code = p.returncode
    lines = p.stdout.splitlines()
    helper_report = Path(report_path).read_text().splitlines() \
        if os.path.exists(report_path) else []
    census = Path(census_path).read_bytes() \
        if os.path.exists(census_path) else b""

out = "\n".join(lines)
if threads > 1:
    # The first incumbent (a row of the node table with a source letter)
    # comes while the tree is serial: the node it is found at stays below
    # the node at which the first asynchronous tree went parallel.
    first_inc = re.search(r"^ [A-Za-z] +([0-9]+) ", out, re.M)
    armed = re.search(r"^\[async-tree\] .* armed-at-node=(-?[0-9]+) ", out,
                      re.M)
    assert first_inc and armed and \
        0 <= int(first_inc.group(1)) < int(armed.group(1)), (
            "the first incumbent did not come before the tree went parallel "
            "(a precondition of this instance and seed: the call must come "
            "before the solver itself holds 1 GB)",
            first_inc and first_inc.group(1), armed and armed.group(1), out)
    assert re.search(r"^  Tree search +parallel, asynchronous, %d workers$"
                     % threads, out, re.M), out
report = out.rsplit("Solving report", 1)[-1]
status = re.search(r"^  Status +(.*)$", report, re.M)
run_status = status.group(1) if status else None

# Preconditions of this instance and seed, checked before the outcome so a
# schedule that does not meet them fails with a message that says so.
start = next((m for m in map(START.match, lines) if m), None)
assert start, (
    "no guessed-cutoff call on mod010-0.500000 at seed 9 before the solve "
    "ended (a precondition of this instance and seed: the test needs one, "
    "and whether it comes depends on the tree's work schedule)",
    "status", run_status, "exit code", code, out)
# The first call's end line carries the same work as its start line.
first = next(i for i, l in enumerate(lines) if START.match(l))
end = next((m for m in map(END.match, lines[first + 1:])
            if m and m.group(1) == start.group(1)), None)
assert end, ("the call logged no end (a precondition of this instance and "
             "seed)", "status", run_status, out)
allowance, setup = int(end.group(3)), int(end.group(4))
iters = int(end.group(5))
assert not end.group(9), (
    "the call refuted its guess before the stop: inconclusive (a "
    "precondition of this instance and seed)", out)
assert float(end.group(7)) == float(end.group(6)), (
    "the call found a better point before the stop: inconclusive (a "
    "precondition of this instance and seed)", out)
# The helper raised the resident set past the floor's 1 GB gate.
placed = next((l.split() for l in helper_report if l.startswith("placed ")),
              [])
where = "start" if mode == "entry" else "probe"
assert placed[:2] == ["placed", where], (
    "no floor reading of the call's root probe: the call did not reach its "
    "probe while a reading was due (a precondition of this instance and "
    "seed), or its sub-MIP does not read the floor" if mode != "entry"
    else "the helper did not see the call's start",
    "status", run_status, helper_report, out)
assert int(placed[-1]) >= 1024, (
    "the helper left the resident set below the floor's 1024 MB gate",
    helper_report)
if mode == "entry":
    # The hold outlasted the interval between two floor readings.
    held = next((m for m in (re.match(r"held ([0-9.]+) s$", l)
                             for l in helper_report) if m), None)
    assert held and float(held.group(1)) > 0.25, ("hold", helper_report)

# The outcome.
assert code == 7 and run_status == "Memory limit reached", (
    code, run_status, helper_report, out)
floors = FLOOR.findall(out)
assert len(floors) == 1 and int(floors[0]) >= 1024, (
    "not exactly one floor warning", floors, out)
assert iters < allowance - setup, (
    "the call ran to its LP iteration limit: the floor did not stop it",
    iters, allowance - setup, helper_report, out)
assert not any(START.match(l) for l in lines[first + 1:]), (
    "a call started after the floor tripped", out)
if mode == "entry" and threads == 1:
    # The one floor reading after the hold is the calling thread's.
    readings = [l for l in helper_report if l.startswith("reading ")]
    assert readings == ["reading caller"], (
        "floor readings after the hold", helper_report, out)
if mode != "entry" and threads == 1:
    assert placed[2] == "caller", ("the probe's reading", helper_report)
    # The probe stopped at the poll that tripped the floor: the probe LP
    # census (one PROBELP line per LP solve of a pass, a PROBEPASS line at
    # the pass's end) has no LP solve of the pass in progress after the
    # placing, and that pass's end line follows.  A probe that read the
    # floor but kept on solving would add PROBELP lines of the pass before
    # the sub-MIP's next limit check ended the call.
    mark = next((int(l.split()[1]) for l in helper_report
                 if l.startswith("census_bytes ")), None)
    assert mark is not None, ("no census mark", helper_report)
    before = census[:mark].decode().splitlines()
    after = census[mark:].decode().splitlines()
    passes = [re.match(r"PROBELP pass=([0-9]+) ", l) for l in before]
    passes = [m.group(1) for m in passes if m]
    assert passes, ("no probe LP solve before the placing", before[-5:])
    current = passes[-1]
    more = [l for l in after if l.startswith("PROBELP pass=%s " % current)]
    assert not more, ("the probe solved LPs after its poll tripped the "
                      "floor", len(more), more[:3])
    assert any(l.startswith("PROBEPASS pass=%s " % current) for l in after), (
        "the probe pass did not end after the placing", after[:5])
    if mode == "sweep":
        # The placing fell between the pass's warm base solve and its next
        # LP solve, in the propagation-only sweep.
        assert "paused at census" in helper_report, helper_report
        lps = [l for l in before if l.startswith("PROBELP pass=%s " % current)]
        assert " kind=warm " in lps[-1], (
            "the placing did not fall in the sweep", lps[-3:])
if mode == "entry":
    # The call's first floor test ends it before its sub-MIP counts an LP
    # iteration (the call's tally adds the sub-MIP's LP iterations).
    assert iters == 0, (
        "the call spent LP iterations although its first floor test was "
        "due", iters, helper_report, out)
# In the probe and sweep cases the stop comes inside a sub-MIP that is
# working: the placing reading has the root probe on its stack, and the
# probe runs after the sub-MIP's presolve and root LP (at one thread the
# census shows probe LP solves before the placing as well).  How many LP
# iterations the sub-MIP spent before its probe depends on where the call
# lands in the tree (its warm-started root LP can take none), so the count
# is not asserted beyond the limit above.
readings = [l for l in helper_report if l.startswith("reading ")]
print("threads", threads, "call at work", start.group(1), "node",
      start.group(2), "stopped after", iters, "of", allowance - setup,
      "sub-MIP LP iterations in", end.group(8),
      "s (node %s at its end);" % end.group(2), "helper:",
      "; ".join(l for l in helper_report if not l.startswith("reading ")),
      "; later floor readings: %d by the caller, %d by others" % (
          readings.count("reading caller"), readings.count("reading other")))
