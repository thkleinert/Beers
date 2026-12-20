#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""
CTest helper: the relaxation gate of the beers command line (issue #105).

  * `-r mip-lp` without BEERS_ALLOW_MIP_LP (unset, and set to 0) is a usage
    error: exit 1, the refusal message, and no instance load;
  * the switch fails closed: the empty string and an unrecognised value
    are not a switch, and the environment check stops the run with exit 1
    and the line naming the value, whatever -r says;
  * the matched control: the same command with BEERS_ALLOW_MIP_LP=1 runs
    the mip-lp relaxation to Optimal;
  * an explicit `-r lp-lp` (the evaluation harness passes it) still runs;
  * an unknown `-r` value, the empty one included, is a usage error, with
    and without the switch (it does not fall back to lp-lp);
  * the help text does not list -r, and --help wins over a refused -r.

usage: check_relaxation_gate.py <beers> <instance>
"""
import re
import subprocess
import sys

from beers_check_lib import environ_without

solver, instance = sys.argv[1], sys.argv[2]
ENV = environ_without("BEERS_")
# The refusal is "Error: -r mip-lp: " + [what was not understood; ] +
# the reason, on one line.
REFUSAL = re.compile(r"^Error: -r mip-lp: (BEERS_ALLOW_MIP_LP='[^']*' is not "
                     r"understood; )?the mip-lp relaxation is internal and "
                     r"experimental; set BEERS_ALLOW_MIP_LP=1 to run it$",
                     re.M)


def run(relaxation, allow=None):
    env = dict(ENV)
    if allow is not None:
        env["BEERS_ALLOW_MIP_LP"] = allow
    p = subprocess.run([solver, "-i", instance, "-r", relaxation, "-t", "30"],
                       env=env, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=120)
    return p.returncode, p.stdout


for allow in (None, "0"):
    code, out = run("mip-lp", allow)
    assert code == 1, (allow, code, out)
    assert REFUSAL.search(out), (allow, out)
    assert "Instance" not in out and "Status" not in out, (allow, out)
    assert "is not understood" not in out, (allow, out)
    assert "Error: BEERS_ALLOW_MIP_LP" not in out, (allow, out)

for allow in ("", "garbage"):
    for relaxation in ("mip-lp", "lp-lp"):
        code, out = run(relaxation, allow)
        assert code == 1, (allow, relaxation, code, out)
        assert ("Error: BEERS_ALLOW_MIP_LP='%s' is not a switch" % allow
                ) in out, (allow, relaxation, out)
        assert "Instance" not in out and "Status" not in out, (allow, out)
        assert len(re.findall(r"^Error:", out, re.M)) == 1, (allow, out)

for value in ("lp-lpp", ""):
    for allow in (None, "1"):
        code, out = run(value, allow)
        assert code == 1, (value, allow, code, out)
        assert ("Invalid relaxation mode (-r): '%s' (lp-lp is the only "
                "relaxation)" % value) in out, (value, allow, out)
        assert "Instance" not in out and "Status" not in out, (value, allow,
                                                               out)

for relaxation, allow in (("mip-lp", "1"), ("lp-lp", None)):
    code, out = run(relaxation, allow)
    assert code == 0, (relaxation, code, out)
    assert re.search(r"^  Relaxation +" + relaxation + r"$", out, re.M), out
    assert re.search(r"^  Status +Optimal$", out, re.M), out

help_text = subprocess.run([solver, "--help"], env=ENV, text=True,
                           stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, timeout=30).stdout
assert "-i, --instance" in help_text, help_text
assert "--relaxation" not in help_text and "mip-lp" not in help_text, help_text
for relaxation in ("mip-lp", "lp-lpp"):
    p = subprocess.run([solver, "-r", relaxation, "--help"], env=ENV,
                       text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=30)
    assert p.returncode == 0 and "-i, --instance" in p.stdout, (relaxation,
                                                                 p.stdout)
print("relaxation gate: refused without the switch (unset, =0), ='' and "
      "=garbage stop the run, unknown value refused, mip-lp runs with it, "
      "-r lp-lp runs, help silent and wins over -r")
