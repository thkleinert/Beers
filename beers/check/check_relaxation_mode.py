#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""
CTest helper: the relaxation flag -r of the beers command line.

  * without -r the run uses lp-lp;
  * `-r lp-lp` and `-r mip-lp` both run to Optimal with no BEERS_*
    variable set;
  * any other `-r` value, the empty one included, is a usage error: exit 1,
    the message naming both values, and no instance load;
  * BEERS_ALLOW_MIP_LP is not a setting: like any unknown BEERS_* name it
    stops the run with exit 1 before the instance load;
  * the help text lists -r with both values and the default, and --help
    wins over an invalid -r.

usage: check_relaxation_mode.py <beers> <instance>
"""
import re
import subprocess
import sys

from beers_check_lib import environ_without

solver, instance = sys.argv[1], sys.argv[2]
ENV = environ_without("BEERS_")


def run(args, extra_env=None):
    env = dict(ENV)
    env.update(extra_env or {})
    p = subprocess.run([solver, "-i", instance, "-t", "30"] + args,
                       env=env, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=120)
    return p.returncode, p.stdout


def assert_optimal(args, relaxation):
    code, out = run(args)
    assert code == 0, (args, code, out)
    assert re.search(r"^  Relaxation +" + relaxation + r"$", out, re.M), (
        args, out)
    assert re.search(r"^  Status +Optimal$", out, re.M), (args, out)


assert_optimal([], "lp-lp")
assert_optimal(["-r", "lp-lp"], "lp-lp")
assert_optimal(["-r", "mip-lp"], "mip-lp")
assert_optimal(["-r", "lp-lp", "-r", "mip-lp"], "mip-lp")  # the last -r wins
assert_optimal(["-r", "mip-lp", "-r", "lp-lp"], "lp-lp")

for value in ("lp-lpp", "", "MIP-LP", "lp-mip"):
    code, out = run(["-r", value])
    assert code == 1, (value, code, out)
    assert ("Invalid relaxation mode (-r): '%s' (expected lp-lp or mip-lp)"
            % value) in out, (value, out)
    assert "Instance" not in out and "Status" not in out, (value, out)

code, out = run(["-r", "mip-lp"], {"BEERS_ALLOW_MIP_LP": "1"})
assert code == 1, (code, out)
assert ("Error: the environment variable BEERS_ALLOW_MIP_LP is not a "
        "setting of Beers") in out, out
assert "Instance" not in out and "Status" not in out, out

help_text = subprocess.run([solver, "--help"], env=ENV, text=True,
                           stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=30).stdout
assert re.search(r"^  -r, --relaxation <r> +lp-lp \(default\) \| mip-lp",
                 help_text, re.M), help_text
for value in ("mip-lp", "lp-lpp"):
    p = subprocess.run([solver, "-r", value, "--help"], env=ENV, text=True,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                       timeout=30)
    assert p.returncode == 0 and "-i, --instance" in p.stdout, (value,
                                                                p.stdout)
print("relaxation flag: default lp-lp, -r lp-lp and -r mip-lp run without "
      "an environment variable, an unknown value is refused, "
      "BEERS_ALLOW_MIP_LP stops the run, help lists -r and wins over it")
