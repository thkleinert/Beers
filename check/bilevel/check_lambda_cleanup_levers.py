#!/usr/bin/env python3
"""Lambda-cleanup solve levers: off is the default, on keeps the optimum.

HBS_LAMBDA_CLEANUP_CHOOSE_SIMPLEX (per-call simplex choice) and
HBS_LAMBDA_CLEANUP_PATH_BASIS (path-keyed warm bases) are default off.
With both explicitly 0 a full solve must agree with the default on status,
bounds, nodes, LP iterations, synthetic ticks and every counter of the
[lambda-cleanup] stats line except times.  Each lever on (and both) changes
the warm start, so trees may move, but status and objective must equal the
default's, and each lever must have fired: warm solves sent to primal
simplex under the choice, installed ancestor bases under the path basis.
Both levers act through the LP interface (the request's method, getBasis /
setBasis), so the check runs on any LP backend.

usage: check_lambda_cleanup_levers.py <highs-bilevel> <instance-root> [backend]
"""
import math
import os
import re
import subprocess
import sys
from pathlib import Path

solver, root = sys.argv[1:3]
backend = sys.argv[3] if len(sys.argv) > 3 else None
base_env = {k: v for k, v in os.environ.items()
            if not k.startswith("HBS_LAMBDA_CLEANUP")}
base_env["HBS_LAMBDA_CLEANUP_STATS"] = "1"
OFF = {"HBS_LAMBDA_CLEANUP_CHOOSE_SIMPLEX": "0",
       "HBS_LAMBDA_CLEANUP_PATH_BASIS": "0"}
ARMS = {
    "choose": {"HBS_LAMBDA_CLEANUP_CHOOSE_SIMPLEX": "1"},
    "choose-unguarded": {"HBS_LAMBDA_CLEANUP_CHOOSE_SIMPLEX": "2"},
    "path": {"HBS_LAMBDA_CLEANUP_PATH_BASIS": "1"},
    "both": {"HBS_LAMBDA_CLEANUP_CHOOSE_SIMPLEX": "1",
             "HBS_LAMBDA_CLEANUP_PATH_BASIS": "1"},
}
FIELDS = ("Status", "Primal bound", "Dual bound", "Nodes", "LP iterations",
          "Synthetic ticks")


def run(args, extra):
    proc = subprocess.run(args, env=dict(base_env, **extra), text=True,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          timeout=300)
    if proc.returncode:
        raise AssertionError(f"command failed ({proc.returncode}): "
                             f"{' '.join(args)}\n{proc.stdout}")
    return proc.stdout


def outcome(text):
    out = {}
    for name in FIELDS:
        found = re.findall(rf"^\s*{name}\s+(\S.*?)\s*$", text, re.M)
        assert found, (name, text)
        out[name] = found[-1]
    stats = re.findall(r"^\[lambda-cleanup\] (.*)$", text, re.M)
    assert stats, text
    # every wall time differs between runs
    out["stats"] = re.sub(r"=[0-9.e+-]+s\b", "=<t>s",
                          re.sub(r"/[0-9.e+-]+s\b", "/<t>s", stats[-1]))
    return out, stats[-1]


def field(stats, pattern):
    found = re.search(pattern, stats)
    assert found, (pattern, stats)
    return [int(g) for g in found.groups()]


cases = [
    ("benchmark-interdiction/general20-20-10-20-20-4", "lp-lp"),
    ("benchmark-mixed-integer/bmilplib_110_10", "lp-lp"),
    ("benchmark-pure-integer/T1-6-2", "mip-lp"),
]
fired = {"primal": 0, "picks": 0, "installs": 0, "choose_lps": 0}
for rel, mode in cases:
    args = [solver, "-i", str(Path(root) / rel), "-t", "120", "-j", "1",
            "-r", mode]
    if backend:
        args += ["--lp-backend", backend]
    default, default_stats = outcome(run(args, {}))
    off, _ = outcome(run(args, OFF))
    assert off == default, (rel, default, off)
    assert default["Status"] == "Optimal", (rel, default)
    assert ("choose-simplex=0 (lps=0 guarded=0 picks=0/0) primal=0/"
            in default_stats), default_stats
    assert "path-basis=0 (installs=0 stores=0 " in default_stats
    for name, extra in ARMS.items():
        arm, stats = outcome(run(args, extra))
        assert arm["Status"] == "Optimal", (rel, name, arm)
        assert math.isclose(float(arm["Primal bound"]),
                            float(default["Primal bound"]),
                            rel_tol=1e-6, abs_tol=1e-6), (rel, name, arm)
        if "CHOOSE" in str(extra):
            fired["primal"] += field(stats, r" primal=(\d+)/")[0]
            fired["picks"] += field(stats, r" picks=(\d+)/")[0]
            fired["choose_lps"] += field(stats, r"\(lps=(\d+) ")[0]
        if "PATH" in str(extra):
            fired["installs"] += field(stats, r"\(installs=(\d+) ")[0]
    print(f"{rel} {mode} {backend or 'default'}: off == default, levers keep {default['Primal bound']}")
for name, count in fired.items():
    assert count > 0, (name, fired)
print(f"levers fired: {fired}")
