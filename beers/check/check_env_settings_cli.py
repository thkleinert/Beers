#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""
CTest helper: the beers executable checks its environment before the
instance load (environment_error, beers/lp_data/EnvironmentCheck.h).

  * a malformed switch, a malformed number, a number out of its range, an
    empty file name, a malformed dump selection and an unknown BEERS_* name
    (BEERS_HOME and BEERS_VERBOSE among them)
    each stop the run with exit status 1, one `Error:` line naming the
    variable and its value (or, for an unknown name, the name), and no
    instance load;
  * the same command with a well-formed value of each kind runs to Optimal,
    and so does one with the CMake package hint BEERS_ROOT;
  * a name outside BEERS_* (HBS_LAMBDA_PROBE, HIGHS_COMPL_PROP, a foreign
    name) is not checked: the run ends as the run without it, with the same
    status, bounds, node count and LP iterations;
  * the switch words of every case (on/off/true/false/yes/no, any case, or
    an integer) are accepted, and a report switch set to 0 is off.

usage: check_env_settings_cli.py <beers> <instance> <scratch-dir>
"""
import os
import re
import subprocess
import sys

from beers_check_lib import environ_without

solver, instance, scratch = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(scratch, exist_ok=True)
ENV = environ_without("BEERS_")


def run(settings, args=()):
    env = dict(ENV)
    env.update(settings)
    p = subprocess.run([solver, "-i", instance, "-t", "60", *args], env=env,
                       text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, timeout=300)
    return p.returncode, p.stdout


refused = [
    ({"BEERS_PADM_DEBUG": "garbage"},
     "Error: BEERS_PADM_DEBUG='garbage' is not a switch"),
    ({"BEERS_PADM_DEBUG": ""}, "Error: BEERS_PADM_DEBUG='' is not a switch"),
    ({"BEERS_NODE_HEUR_DRY_MAX": "abc"},
     "Error: BEERS_NODE_HEUR_DRY_MAX='abc' is not an integer >= 0."),
    ({"BEERS_NODE_HEUR_DRY_MAX": "-1"},
     "Error: BEERS_NODE_HEUR_DRY_MAX='-1' is not an integer >= 0."),
    ({"BEERS_BRANCH_LEVERAGE_FRAC": "1.5"},
     "Error: BEERS_BRANCH_LEVERAGE_FRAC='1.5' is not a finite number from 0 "
     "to 1."),
    ({"BEERS_TICKS_PER_SEC": "nan"},
     "Error: BEERS_TICKS_PER_SEC='nan' is not a finite number > 0."),
    ({"BEERS_WRITE_MODEL": ""},
     "Error: BEERS_WRITE_MODEL='' is not a file name (not empty)."),
    ({"BEERS_LP_DUMP": os.path.join(scratch, "missing") + ",root:1"},
     "is not a dump selection: "),
    ({"BEERS_NO_SUCH_SETTING": "1"},
     "Error: the environment variable BEERS_NO_SUCH_SETTING is not a setting "
     "of Beers"),
    ({"BEERS_HOME": "/opt/beers"},
     "Error: the environment variable BEERS_HOME is not a setting of Beers"),
    ({"BEERS_VERBOSE": "1"},
     "Error: the environment variable BEERS_VERBOSE is not a setting of "
     "Beers; unset it (solver_options.md lists the settings)."),
]
for settings, line in refused:
    code, out = run(settings)
    assert code == 1, (settings, code, out)
    assert line in out, (settings, line, out)
    assert len(re.findall(r"^Error:", out, re.M)) == 1, (settings, out)
    assert "Instance" not in out and "Status" not in out, (settings, out)

model = os.path.join(scratch, "model.mps")
accepted = [
    {"BEERS_PADM_DEBUG": "off"},
    {"BEERS_PADM_DEBUG": "YES"},
    {"BEERS_SEP_TRACE": "0"},
    {"BEERS_NODE_HEUR_DRY_MAX": "3"},
    {"BEERS_BRANCH_LEVERAGE_FRAC": "0.5"},
    {"BEERS_TICKS_PER_SEC": "1e8"},
    {"BEERS_WRITE_MODEL": model},
    {"BEERS_LP_SLOW_LOG": "100,bt"},
    {"BEERS_CUT_DIAG": "0"},
    {"BEERS_LP_DUMP": scratch + ",root:1"},
    {"BEERS_ROOT": "/opt/beers"},
]
for settings in accepted:
    code, out = run(settings)
    assert code == 0, (settings, code, out)
    assert re.search(r"^  Status +Optimal$", out, re.M), (settings, out)
    assert "Error" not in out, (settings, out)
assert os.path.isfile(model), "BEERS_WRITE_MODEL wrote no file"



def result(out):
    """The report rows a name outside BEERS_* must leave unchanged."""
    rows = []
    for label in ("Status", "Primal bound", "Dual bound", "Nodes",
                  "LP iterations"):
        m = re.search(r"^  " + label + r" +(.*)$", out, re.M)
        assert m, (label, out)
        rows.append(m.group(1))
    return rows


code, plain = run({})
assert code == 0, (code, plain)
ignored = [{"HBS_LAMBDA_PROBE": "0"}, {"HIGHS_COMPL_PROP": "0"},
           {"ENV_SETTINGS_CLI_FOREIGN": "garbage"}]
for settings in ignored:
    code, out = run(settings)
    assert code == 0, (settings, code, out)
    assert "Error" not in out, (settings, out)
    assert result(out) == result(plain), (settings, out, plain)

# A report switch set to 0 is off: BEERS_LP_NODE_LP_REPORT prints
# the engine's BEERS_LP_NODE_* report lines when on.
code, on = run({"BEERS_LP_NODE_LP_REPORT": "1"})
code0, off = run({"BEERS_LP_NODE_LP_REPORT": "0"})
assert code == 0 and code0 == 0, (code, code0)
assert re.search(r"^BEERS_LP_NODE_", on, re.M), on
assert not re.search(r"^BEERS_LP_NODE_", off, re.M), off
print("environment at the command line: %d refused with one error line each, "
      "%d well-formed settings run, %d names outside BEERS_ ignored, =0 is "
      "off" % (len(refused), len(accepted), len(ignored)))
