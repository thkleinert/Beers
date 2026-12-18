#!/usr/bin/env python3
"""
CTest helper: the table of the BEERS_* environment variables
(beers/core/env_settings.cpp) against the code that reads them and against
solver_options.md.

  * every BEERS_* variable a reader of the library, the executable or the
    engine names is in the table, read with the reader of its kind (a switch
    with beers_env_on, beers_env_switch or the engine's envOn, an integer
    with beers_env_integer or envInt, a number with beers_env_number, an
    integer list with envIntList; beers_env_value reads text and serves any
    kind as a presence test), and with the table's default where the call
    gives a literal one;
  * every BEERS_* variable a test program, a tool or a Python checker of
    beers/check reads is in the table too (setting a name outside the table
    stops the solver);
  * every table entry is read: a solver variable by the library, a test
    program's variable by a test program; a CMake package hint is read by
    nothing;
  * solver_options.md has a description row for every table entry outside
    its `Removed options` section and outside the printed table of kinds,
    and no such row for any other BEERS_* name.  (TestEnvironmentSettings
    compares the printed table in that file.)

usage: check_env_settings.py --root <repository>
"""
import argparse
import os
import re
import sys

ap = argparse.ArgumentParser()
ap.add_argument("--root", required=True)
root = ap.parse_args().root

TABLE = os.path.join(root, "beers/core/env_settings.cpp")
DOC = os.path.join(root, "beers/docs/solver_options.md")
entry = re.compile(r'\{"(BEERS_[A-Z0-9_]+)", K::k(\w+), "([^"]*)", ')
table = {m.group(1): (m.group(2), m.group(3))
         for m in entry.finditer(open(TABLE).read())}
assert len(table) > 50, "table not found in " + TABLE

KIND = {"beers_env_on": "Switch", "beers_env_switch": "Switch",
        "envOn": "Switch", "beers_env_integer": "Integer",
        "envInt": "Integer", "beers_env_number": "Number",
        "envIntList": "IntegerList", "beers_env_value": None,
        "envValue": None, "getenv": None}
# A Python checker's read: os.environ.get("X"), os.environ["X"],
# os.getenv("X").
pyread = re.compile(r'(?:environ\.get|environ\[|getenv)\(?\s*["\'](BEERS_[A-Z0-9_]+)["\']')
read = re.compile(r'\b(%s)\s*\(\s*"(BEERS_[A-Z0-9_]+)"\s*(?:,\s*((?:[^()]|\([^()]*\))*?))?\)'
                  % "|".join(KIND))
errors = []
solver_reads, test_reads = {}, set()
for d, _, files in os.walk(os.path.join(root, "beers")):
    rel = os.path.relpath(d, root)
    if rel.startswith("beers/docs"):
        continue
    for f in files:
        if not f.endswith((".cpp", ".h", ".hpp", ".c", ".py")):
            continue
        path = os.path.join(d, f)
        text = open(path, errors="replace").read()
        is_test = rel.startswith(("beers/check", "beers/tools"))
        if f.endswith(".py"):
            for m in pyread.finditer(text):
                name = m.group(1)
                test_reads.add(name)
                if name not in table:
                    errors.append("%s:%d: %s is read but not in the table" % (
                        os.path.relpath(path, root),
                        text.count("\n", 0, m.start()) + 1, name))
            continue
        for m in read.finditer(text):
            fn, name, default = m.group(1), m.group(2), m.group(3)
            where = "%s:%d" % (os.path.relpath(path, root),
                               text.count("\n", 0, m.start()) + 1)
            if is_test:
                test_reads.add(name)
                if name not in table:
                    errors.append("%s: %s is read but not in the table"
                                  % (where, name))
                continue
            if name not in table:
                errors.append("%s: %s is read but not in the table" % (where, name))
                continue
            solver_reads.setdefault(name, []).append(where)
            kind, tdefault = table[name]
            want = KIND[fn]
            if want is not None and want != kind:
                errors.append("%s: %s is read by %s (%s) but the table says %s"
                              % (where, name, fn, want, kind))
            if default is None or want is None:
                continue
            default = default.strip()
            if kind == "Switch" and default in ("true", "false"):
                if (default == "true") != (tdefault == "on"):
                    errors.append("%s: %s default %s, table %s"
                                  % (where, name, default, tdefault))
            elif kind in ("Integer", "Number") and \
                    re.fullmatch(r"[-+0-9.eE]+", default):
                if float(default) != float(tdefault):
                    errors.append("%s: %s default %s, table %s"
                                  % (where, name, default, tdefault))
for name, (kind, _) in sorted(table.items()):
    if kind == "CMakeHint":
        if name in solver_reads or name in test_reads:
            errors.append("%s: a CMake package hint that the code reads" % name)
    elif kind == "TestProgram":
        if name not in test_reads:
            errors.append("%s: a test program's variable no test reads" % name)
    elif name not in solver_reads:
        errors.append("%s: in the table but read nowhere" % name)

section = ""
documented = set()
in_table = False
for line in open(DOC):
    if line.startswith("<!-- env-settings-table:begin -->"):
        in_table = True
    elif line.startswith("<!-- env-settings-table:end -->"):
        in_table = False
    if in_table:
        continue
    if line.startswith("#"):
        section = line
        continue
    if line.startswith("| ") and "Removed options" not in section:
        first = line.split("|")[1]
        documented.update(re.findall(r"`(BEERS_[A-Z0-9_]+)`", first))
for name in sorted(set(table) - documented):
    errors.append("solver_options.md: no description row for %s" % name)
for name in sorted(documented - set(table)):
    errors.append("solver_options.md: a row for %s, which is not in the table"
                  % name)

for e in errors:
    print(e)
if errors:
    sys.exit(1)
print("environment table: %d variables, %d read by the library, every read "
      "of its kind and default, every one documented"
      % (len(table), len(solver_reads)))
