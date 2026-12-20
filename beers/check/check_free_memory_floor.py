#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""
CTest helper: the free-memory floor (bilevel_min_free_memory) stops the
tree.  The floor stops a solve only while the process holds at least 1 GB,
so the run sets the floor above any machine's memory (it holds from the
start) and loads floor_hold.cpp with LD_PRELOAD (the third argument).  A
few seconds after the root's -V report ("[root-timing]"), when the tree
runs, the helper writes its report and then answers every open of
/proc/self/statm, the probe's resident-set reading, with a set value: 1000
MB (under the gate) for the first three opens, 1200 MB after them.  No
memory is allocated, so the verdict does not depend on how the machine
makes memory resident.  The tree's own floor tests then see the readings:
at one thread the serial tree's limit check, at two the asynchronous
tree's workers at each pass of their loop (worker 0 also at the pauses).

The run (mod010-0.500000, -r mip-lp, seed 9: its tree runs for about a
minute before its real resident set nears 1 GB) must stop with "Memory
limit reached", exit code 7 and exactly one floor warning, which names the
held 1200 MB.  The helper's report must show that the real resident set was
under the gate when the reading was armed, and that the three readings
under the gate did not stop the solve (the gate), while a reading past it
did.  At two threads the tree must be the asynchronous one and have gone
parallel (the `[async-tree]` line's armed-at-node) before the stop; the
helper waits 4 s there, past the hand-over.  No assertion reads a node
number or a time.

usage: check_free_memory_floor.py <beers> <instance-root> <floor_hold.so>
                                  <threads: 1 | 2>
"""
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

from beers_check_lib import environ_without

solver, root, helper, threads = (sys.argv[1], Path(sys.argv[2]), sys.argv[3],
                                 int(sys.argv[4]))
assert threads in (1, 2), threads
INSTANCE = root / "benchmark-pure-integer/mod010-0.500000"
GATE_MB = 1024
BELOW_MB, BELOW_READS, HELD_MB = 1000, 3, 1200
FLOOR = re.compile(r"Available memory [0-9]+ MB is below the floor of "
                   r"[0-9]+ MB \(this process holds ([0-9]+) MB\): stopping")

with tempfile.TemporaryDirectory() as tmp:
    env = environ_without("BEERS_")
    env["BEERS_ALLOW_MIP_LP"] = "1"
    env["LD_PRELOAD"] = ":".join(
        p for p in (env.get("LD_PRELOAD", ""), helper) if p)
    report_path = os.path.join(tmp, "report")
    env["FLOOR_HOLD_REPORT"] = report_path
    env["FLOOR_HOLD_DELAY"] = "2" if threads == 1 else "4"
    env["FLOOR_HOLD_BELOW_MB"] = str(BELOW_MB)
    env["FLOOR_HOLD_BELOW_READS"] = str(BELOW_READS)
    env["FLOOR_HOLD_MB"] = str(HELD_MB)
    args = [solver, "-i", str(INSTANCE), "-r", "mip-lp", "-j", str(threads),
            "-t", "300", "-V", "--seed", "9",
            "-o", "bilevel_min_free_memory=1e12"]
    p = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=600)
    code = p.returncode
    out = p.stdout
    helper_report = Path(report_path).read_text().splitlines() \
        if os.path.exists(report_path) else []

report = out.rsplit("Solving report", 1)[-1]
status = re.search(r"^  Status +(.*)$", report, re.M)
run_status = status.group(1) if status else None

armed = next((l.split() for l in helper_report if l.startswith("armed ")),
             [])
reads = next((l.split() for l in helper_report if l.startswith("reads ")),
             [])
assert armed, ("the solve ended before the helper armed the reading",
               code, run_status, helper_report, out[-3000:])
assert float(armed[2]) < GATE_MB, (
    "the real resident set was past the 1 GB gate before the reading was "
    "armed; this run cannot tell the gate apart", helper_report)
assert code == 7 and run_status == "Memory limit reached", (
    code, run_status, helper_report, out[-3000:])
floors = FLOOR.findall(out)
assert len(floors) == 1 and int(floors[0]) == HELD_MB, (
    "not exactly one floor warning naming the held %d MB" % HELD_MB, floors,
    helper_report, out[-3000:])
assert reads and int(reads[2]) == BELOW_READS and int(reads[4]) >= 1, (
    "the floor did not read %d times under the gate and then past it"
    % BELOW_READS, helper_report)
if threads > 1:
    assert re.search(r"^  Tree search +parallel, asynchronous, %d workers$"
                     % threads, out, re.M), out[-3000:]
    parallel = re.search(r"^\[async-tree\] .* armed-at-node=(-?[0-9]+) ",
                         out, re.M)
    assert parallel and int(parallel.group(1)) >= 0, (
        "the tree did not go parallel before the stop", out[-3000:])
print("threads", threads, "helper:", " | ".join(helper_report), "floor:",
      floors[0], "MB held")
print("PASS")
