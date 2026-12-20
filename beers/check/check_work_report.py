#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""The solve's own work W and the heuristics report (issue #461).

Each case solves one instance twice at -j 1 with -V, node-limited, and
checks:

  * the Work row: W > 0 and W at the end of the root <= W at the end;
  * W's joint part against an independent reading: at -j 1, without
    fallback or recovery LPs, it is the master joint LP's work, which the
    report prints as "Synthetic ticks" (LpRelaxation::effort, read
    directly, not through the work accounts);
  * the Heuristics table: every built-in engine's row charges the heuristic
    ledger, the stock heuristics' included (issue #559), the rows add up
    to what its two accounts were charged (the "ledger" line), what the
    line prints as left is the allowance less the spend plus the forgiven
    root N excess (at least 0), and node PADM ran in at least one case;
  * determinism: both runs print the same Work rows and the same table
    except for the wall column;
  * a stock heuristic ran in one case (a network with exact strong-duality
    rows, issue #559).

The -j 2 cases: rndgraph-50_1-3-3_002 under -r lp-lp (exact strong-duality
rows), where a stock heuristic must run and the ledger rows add up to its
spend; and K5050W12.KNP under -r mip-lp, whose asynchronous tree
restarts (check_async_tree_restart.py), and checks that the tree workers'
split (master, others, retired) reads back as W's four tree parts (a
consistency check of the readout), that the rows charging the ledger
add up to its spend, and that the second worker's work reaches W once
that worker took a node (not repeatable at -j 2: no
two-run comparison).  Whether and in which tree it takes one is
up to the scheduler (issue #575).
"""
import os
import re
import subprocess
import sys

from beers_check_lib import environ_without

solver, instances = sys.argv[1:3]

WORK = re.compile(r"^  Work +([0-9.]+) effort-s(?: \(root ([0-9.]+)\))?$", re.M)
PARTS = re.compile(
    r"^ +([0-9.]+) joint LP, ([0-9.]+) face, ([0-9.]+) clean-up, "
    r"([0-9.]+) completion\n +([0-9.]+) probe, ([0-9.]+) SD root, "
    r"([0-9.]+) root race$", re.M)
ROW = re.compile(
    r"^    (?P<name>\S.{0,19}?) +(?P<calls>\d+) +(?P<pt0>\d+) +(?P<found>\d+)"
    r" +(?P<acc>\d+) +(?P<effort>[0-9.]+|-) +(?P<wall>[0-9.]+)  "
    r"(?P<stops>\d+(?:/\d+){6})  (?P<rest>.*)$", re.M)
SYNTH = re.compile(r"^  Synthetic ticks +([0-9]+)$", re.M)
WORKERS = re.compile(r"tree workers: ([0-9.]+) master, ([0-9.]+) others, "
                     r"([0-9.]+) retired$", re.M)
TREES = re.compile(r"^\[async-tree\] workers=(\d+) steals=(\d+) .*\)( restart)?$",
                   re.M)
BUILTIN = ("Completion", "Polish", "PADM", "DVS", "CLNS",
           # the stock HiGHS heuristics (issue #559)
           "Randomized rounding", "Shifting", "ZI round", "Root reduced cost",
           "RENS", "RINS", "Feasibility pump", "Central rounding",
           "Feasibility jump")
TPS = float(os.environ.get("BEERS_TICKS_PER_SEC", "2.1e8"))
LEDGER = re.compile(r"ledger (?:at the end of the root: .*; )?at the end: "
                    r"P (\S+) / spent (\S+) / left (\S+), "
                    r"N (\S+) / spent (\S+) / left (\S+) "
                    r"\(rows (\S+) \+ (\S+)\); N forgiven (\S+)")


def run(instance, mode, nodes):
    env = dict(os.environ, BEERS_DETERMINISTIC="1")
    if mode == "mip-lp":
        env["BEERS_ALLOW_MIP_LP"] = "1"  # internal relaxation (solver_options.md)
    args = [solver, "-i", os.path.join(instances, instance), "-r", mode,
            "-t", "120", "-j", "1", "-V", "-o", f"mip_max_nodes={nodes}"]
    out = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=300).stdout
    w = WORK.search(out)
    assert w, out
    total = float(w.group(1))
    assert total > 0.0, w.group(0)
    assert w.group(2) is not None, "no root W: " + w.group(0)
    root = float(w.group(2))
    assert 0.0 <= root <= total, w.group(0)
    p = PARTS.search(out)
    assert p, out
    parts = [float(x) for x in p.groups()]
    assert all(x >= 0.0 for x in parts), p.group(0)
    # the joint part is the master LP's own counter (printed to 0.0005)
    synth = SYNTH.search(out)
    assert synth, out
    joint_ticks = parts[0] * TPS
    assert abs(joint_ticks - float(synth.group(1))) <= 0.0005 * TPS + 1, (
        f"joint {parts[0]} effort-s = {joint_ticks:.0f} ticks, "
        f"Synthetic ticks {synth.group(1)}")
    rows = ROW.findall(out)
    assert rows, out
    ledger = LEDGER.search(out)
    assert ledger, out
    (p_alw, p_spent, p_left, n_alw, n_spent, n_left, p_rows, n_rows,
     n_forgiven) = map(float, ledger.groups())
    # printed to 1e-6 each
    assert abs(p_spent - p_rows) <= 3e-6 + 1e-9 * p_spent, ledger.group(0)
    assert abs(n_spent - n_rows) <= 3e-6 + 1e-9 * n_spent, ledger.group(0)
    # what is left is the allowance less the spend, the root's N spend above
    # N that the tree does not count added back, and never below 0
    assert n_forgiven >= 0.0, ledger.group(0)
    assert abs(p_left - max(0.0, p_alw - p_spent)) <= 3e-6, ledger.group(0)
    assert abs(n_left - max(0.0, n_alw - n_spent + n_forgiven)) <= 4e-6, (
        ledger.group(0))
    # every built-in engine's row charges the ledger
    for r in rows:
        if r[0].strip().split(" (")[0] in BUILTIN:
            assert r[8].startswith("ledger"), r
    # A PADM run that started without a point and found one is charged to
    # N up to its first point and to P for the rest: then P was charged
    # more than every run that started with a point (rows whose calls all
    # had one) -- on bmilplib_110_10 under mip-lp the root PADM run does.
    split = [r for r in rows if r[0].strip() == "PADM" and int(r[2]) == 0
             and int(r[3]) > 0]
    if split:
        with_point = sum(float(r[5]) for r in rows
                         if r[5] != "-" and int(r[1]) > 0 and r[2] == r[1]
                         and r[8].startswith("ledger"))
        assert p_spent > with_point + 1e-6, (
            "no N-to-P split of a no-point run that found a point",
            p_spent, with_point, ledger.group(0))
    split_seen.append(bool(split))
    # what is deterministic: every column but the wall
    table = [(r[0].strip(), r[1], r[2], r[3], r[4], r[5], r[7], r[8])
             for r in rows]
    return (w.group(0), p.group(0), tuple(table), ledger.group(0)), out


cases = (
    # PADM with MIP blocks (its stall rescue included), CLNS, node PADM
    ("benchmark-mixed-integer/bmilplib_110_10", "mip-lp", 300),
    # the completion and its polish ahead of PADM, DVS
    ("benchmark-interdiction/general20-20-10-20-20-4", "lp-lp", 300),
    # exact strong-duality rows: the stock heuristics run and charge the
    # ledger (issue #559)
    ("benchmark-network-interdiction/rndgraph-50_1-3-3_002", "lp-lp", 300),
)
STOCK = ("Randomized rounding", "Shifting", "ZI round", "Root reduced cost",
         "RENS", "RINS", "Feasibility pump", "Central rounding",
         "Feasibility jump")
node_padm_seen = False
stock_seen = False
split_seen = []
for instance, mode, nodes in cases:
    a, out = run(instance, mode, nodes)
    b, _ = run(instance, mode, nodes)
    assert a == b, f"{instance} {mode}: not repeatable\n{a}\n{b}"
    stock_seen = stock_seen or any(
        r[0] in STOCK and int(r[1]) > 0 for r in a[2])
    node_padm_seen = node_padm_seen or any(
        r[0] == "PADM (nodes)" and int(r[1]) > 0 for r in a[2])
    print(f"{instance} {mode}: {a[0].strip()}; {len(a[2])} rows; {a[3]}")
assert node_padm_seen, "no case ran node PADM"
assert stock_seen, "no case ran a stock heuristic"
assert any(split_seen), "no case had a PADM run that found a point without one"

# -j 2: the other workers and the destroyed ones (TreeSearchDriver::
# destroyOldWorkers retires their tallies at a restart).  Which of the two
# holds worker 1's work, and whether it did any, depends on the schedule
# (issue #575): worker 1 is a scheduler task that enters its loop when a
# thread picks it up, and a tree can restart or close before then.  Its
# tally is "others" from the end of its tree until the next tree is built,
# and "retired" after that; a run whose trees all ended before worker 1
# took a node prints 0 for both (measured with worker 1 held back for 4 s:
# steals=0 in every tree, the master holds all of W).  So the checks are
# the split adding up to the parts, which holds for every schedule, and
# worker 1's work in W once it took a node.  The split check is a readout
# consistency check: both sides come from the same tallies in one
# BranchAndBoundData::solveWork(), so it does not prove that no worker
# work is lost or counted twice.  The worker checks are per solve, since
# retired is cumulative: a tree before the last one with steals > 0 makes
# retired > 0 (a later tree destroyed its workers); the last tree's
# steals > 0 makes others + retired > 0 (a serial tree after it retires
# its workers too), which the first check already implies once an earlier
# tree had steals > 0.  A run in which every tree shows steals=0 passes
# without checking worker 1 and says so.  With two workers a tree's steal
# count says whether worker 1 took a node in it: worker 0 owns the queue
# the tree starts from, so its steals come from worker 1's queue, which
# holds nodes only after worker 1 solved one, and every other steal is
# worker 1's (a node it takes goes without an LP only if it is pruned on
# entry, which would have to happen to every node it took in that tree).
env = environ_without("BEERS_")
env["BEERS_ALLOW_MIP_LP"] = "1"
off = ("bilevel_sd_exact_row=off", "bilevel_greedy=off",
       "bilevel_padm_root=off", "bilevel_padm_node=off",
       "bilevel_dvs_seeded=off", "bilevel_dvs_root_lp=off",
       "bilevel_dvs_no_point=off")
args = [solver, "-i", os.path.join(instances, "benchmark-interdiction/K5050W12.KNP"),
        "-r", "mip-lp", "-j", "2", "-t", "120", "-V"]
for o in off:
    args += ["-o", o]
out = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                     stderr=subprocess.STDOUT, timeout=600).stdout
w = WORK.search(out)
p = PARTS.search(out)
m = WORKERS.search(out)
assert w and p and m, out
total = float(w.group(1))
tree_parts = sum(float(x) for x in p.groups()[:4])
master, others, retired = map(float, m.groups())
assert master > 0.0 and total >= master, (total, master)
# master + others + retired is joint + face + clean-up + completion (seven
# numbers printed to 0.0005 each): readout consistency, see above
assert abs(master + others + retired - tree_parts) <= 0.0035 + 1e-9, (
    p.group(0), m.group(0))
trees = [(int(k), int(s), bool(r)) for k, s, r in TREES.findall(out)]
assert any(k > 1 and r for k, _, r in trees), (
    "the -j 2 tree did not restart: " + out[-3000:])
# per solve (retired is cumulative): a tree before the last one was
# destroyed when the next one was built
if any(s > 0 for _, s, _ in trees[:-1]):
    assert retired > 0.0, (
        f"destroyed workers' work missing: {trees}, {m.group(0)}")
if trees[-1][1] > 0:
    assert others + retired > 0.0, (
        f"the last tree's other workers' work missing: {trees}, "
        f"{m.group(0)}")
# the ledger line at -j 2 (issue #559: the tree workers' stock calls draw
# it beside the solving thread): the charging rows add up to its spend
ledger = LEDGER.search(out)
assert ledger, out[-3000:]
(p_alw, p_spent, p_left, n_alw, n_spent, n_left, p_rows, n_rows,
 n_forgiven) = map(float, ledger.groups())
assert abs(p_spent - p_rows) <= 3e-6 + 1e-9 * p_spent, ledger.group(0)
assert abs(n_spent - n_rows) <= 3e-6 + 1e-9 * n_spent, ledger.group(0)
steals = [s for _, s, _ in trees]
if not any(steals):
    print("worker 1 took no node: retire path not checked")
print(f"K5050W12.KNP mip-lp -j 2: W {total}; {m.group(0)}; "
      f"steals per tree {steals}")

# -j 2 on a network with exact strong-duality rows, where the stock
# heuristics run (K5050W12.KNP above runs without the exact rows, so none
# does): a stock row ran, and the rows charging the ledger add up to its
# spend.
net = "benchmark-network-interdiction/rndgraph-50_1-3-3_002"
args = [solver, "-i", os.path.join(instances, net), "-r", "lp-lp", "-j", "2",
        "-t", "120", "-V"]
out = subprocess.run(args, env=env, text=True, stdout=subprocess.PIPE,
                     stderr=subprocess.STDOUT, timeout=600).stdout
rows = ROW.findall(out)
assert any(r[0].strip() in STOCK and int(r[1]) > 0 for r in rows), (
    "no stock heuristic ran at -j 2", out[-3000:])
ledger = LEDGER.search(out)
assert ledger, out[-3000:]
(p_alw, p_spent, p_left, n_alw, n_spent, n_left, p_rows, n_rows,
 n_forgiven) = map(float, ledger.groups())
assert abs(p_spent - p_rows) <= 3e-6 + 1e-9 * p_spent, ledger.group(0)
assert abs(n_spent - n_rows) <= 3e-6 + 1e-9 * n_spent, ledger.group(0)
print(f"rndgraph-50_1-3-3_002 lp-lp -j 2: {ledger.group(0)}")
print("PASS")
