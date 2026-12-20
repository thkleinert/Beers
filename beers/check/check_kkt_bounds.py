#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""
CTest helper: run the solver on one instance and judge its answer against
the instance's known answer under the relaxation (reference_optima.txt, or
--reference-optimum).  Against a known optimum an Optimal run must reach
it, a run that stops early must hold no incumbent better than it and no
dual bound beyond it, and an Infeasible or Unbounded claim fails.  Against
a known "infeasible" or "unbounded" the run must end with that status, or
stop on a limit with a report that does not contradict it (no incumbent of
an infeasible instance, no finite dual bound of an unbounded one);
--self-test checks these verdicts on made-up reports.  A run that ends Optimal, Infeasible or Unbounded fails without
a known answer to judge it; a run that stops early on an instance without
one is judged by its bounds alone.  The bounds must also be consistent with
each other.

Exit 0  — the answer agrees with the optimum and the bounds are consistent.
Exit 1  — otherwise, or the solver failed unexpectedly.

Usage:
  check_kkt_bounds.py --kkt-solver <path> --instance <path>
                      [--time-limit <secs>]
                      [--relaxation <lp-lp|mip-lp>]

mip-lp is internal: the caller sets BEERS_ALLOW_MIP_LP=1 (the ctest
ENVIRONMENT property), else the solver refuses it.
"""

import argparse
import math
import os
import re
import subprocess
import sys

from beers_check_lib import reference_answer

TOL = 1e-6
# Relative tolerance for matching a returned objective to a known reference optimum.
REF_TOL = 1e-4


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--kkt-solver",      required=True)
    p.add_argument("--instance",        required=True)
    p.add_argument("--time-limit",      type=int, default=60)
    p.add_argument("--relaxation",      default="lp-lp")
    p.add_argument("--branching-rule",  default=None)
    # Require a PROVEN optimum, not merely a bound-consistent one. Without this
    # a run that hits the time limit still passes as long as its incumbent does
    # not beat the reference -- which is exactly what a feature regression looks
    # like when the feature's whole job is closing the gap. Use it for configs
    # expected to prove optimality on instances where the default cannot.
    p.add_argument("--require-optimal", action="store_true")
    # Solver thread count (-j).  Unset runs the solver's default, -j 1.
    p.add_argument("--threads", type=int, default=None)
    # Extra solver arguments, e.g. --solver-arg=-V for the verbose trace a
    # --forbid pattern needs.
    p.add_argument("--solver-arg", action="append", default=[])
    # Fail if the solver output matches this regex (repeatable).  For
    # failures that change no objective, only the work done -- an auxiliary
    # solve that errored and fell back, say.
    p.add_argument("--forbid", action="append", default=[])
    # Fail unless the output matches this regex (repeatable): the evidence
    # that the code a --forbid pattern watches actually ran, so the test
    # cannot pass vacuously.
    p.add_argument("--require", action="append", default=[])
    # A value in place of the reference_optima.txt entry: for a mutation
    # control that asserts the wrong optimum of a deliberately unsound run.
    p.add_argument("--reference-optimum", type=float, default=None)
    # Required solver exit code.  Unset accepts any exit code that is not a
    # signal; a mutation control that asserts a wrong optimum sets 0 here so
    # that an error exit cannot pass.
    p.add_argument("--expect-exit", type=int, default=None)
    return p.parse_args()


def obj_sense(instance_base: str) -> str:
    """Return 'min' or 'max' by reading the MPS OBJSENSE section."""
    for ext in (".mps.gz", ".mps"):
        path = instance_base + ext
        if not os.path.exists(path):
            continue
        try:
            if ext.endswith(".gz"):
                import subprocess as sp
                text = sp.check_output(["gunzip", "-c", path], text=True)
            else:
                with open(path) as f:
                    text = f.read()
            for line in text.splitlines():
                l = line.strip().upper()
                if l == "MAXIMIZE" or (l.startswith("OBJSENSE") and "MAX" in l):
                    return "max"
                if l == "MINIMIZE" or (l.startswith("OBJSENSE") and "MIN" in l):
                    return "min"
        except Exception:
            pass
    return "min"


def run_solver(kkt_solver, instance, time_limit, relaxation,
               branching_rule=None, threads=None, extra_args=()):
    cmd = [
        kkt_solver,
        "-r", relaxation,
        "-t", str(time_limit),
        "-i", instance,
    ]
    if branching_rule is not None:
        cmd.extend(["-b", branching_rule])
    if threads is not None:
        cmd.extend(["-j", str(threads)])
    cmd.extend(extra_args)
    try:
        proc = subprocess.run(cmd, capture_output=True, text=True,
                              timeout=time_limit + 30)
        return proc.stdout + proc.stderr, proc.returncode
    except subprocess.TimeoutExpired:
        return None, None


def parse_output(output: str) -> dict:
    # The solver leans on the MIP solver's own "Solving report" as the single
    # solve summary (Status / Primal bound / Dual bound); the wrapper prints no
    # copy of its own. A "Status:/Objective:/Best Bound:" block is accepted
    # as a fallback so the check works against either output style.
    result = {}
    for key, patterns in [
        ("status",     [r"^\s*Status\s+(\S.*?)\s*$", r"^Status:\s+(.+)$"]),
        ("objective",  [r"^\s*Primal bound\s+(\S.*?)\s*$", r"^Objective:\s+(.+)$"]),
        ("best_bound", [r"^\s*Dual bound\s+(\S.*?)\s*$", r"^Best Bound:\s+(.+)$"]),
    ]:
        for pat in patterns:
            m = re.search(pat, output, re.MULTILINE)
            if m:
                result[key] = m.group(1).strip()
                break
    return result


# The statuses of a run that stops before an answer (Solver::exit_msg):
# the limits, and the relaxation's ray, which decides nothing.
STOP_STATUSES = ("time limit reached", "memory limit reached",
                 "solution limit reached", "unbounded relaxation")


def check_status_answer(status, obj_str, bound_str, name, ref):
    """A run against a known "infeasible" or "unbounded" answer: 0 pass,
    1 fail.  The run reports that status, or it stops on a limit with a
    report that does not contradict the answer: no incumbent of an
    infeasible instance, no finite dual bound of an unbounded one."""
    if status.lower() == ref:
        print(f"PASS: matches the known answer {ref}")
        return 0
    if status.lower() not in STOP_STATUSES:
        print(f"FAIL: reported {status}, but {name} is known {ref}")
        return 1
    try:
        primal, dual = float(obj_str), float(bound_str)
        if math.isnan(primal) or math.isnan(dual):
            raise ValueError
    except (ValueError, TypeError):
        print(f"FAIL: stopped ({status}) without a readable primal and dual "
              f"bound")
        return 1
    if ref == "infeasible" and math.isfinite(primal):
        print(f"FAIL: incumbent {obj_str}, but {name} is known infeasible")
        return 1
    if ref == "unbounded" and math.isfinite(dual):
        print(f"FAIL: finite dual bound {bound_str}, but {name} is known "
              f"unbounded")
        return 1
    print(f"PASS: stopped early ({status}) without contradicting the known "
          f"answer {ref}")
    return 0


def check_run(args, output, returncode):
    """Check one solver run on everything but --require: 0 pass, 1 fail."""
    if output is None:
        print("FAIL: subprocess wall-clock timeout")
        return 1
    # A solver killed by a signal (an abort on heap corruption, say) can
    # already have printed a complete, correct solving report.
    if returncode < 0:
        print(f"FAIL: solver killed by signal {-returncode}")
        print(output[-800:])
        return 1

    if args.expect_exit is not None and returncode != args.expect_exit:
        print(f"FAIL: solver exit code {returncode}, expected "
              f"{args.expect_exit}")
        print(output[-800:])
        return 1

    for pat in args.forbid:
        m = re.search(pat, output, re.MULTILINE)
        if m:
            print(f"FAIL: output matches forbidden pattern {pat!r}: "
                  f"{m.group(0)!r}")
            return 1

    parsed = parse_output(output)
    status    = parsed.get("status", "UNKNOWN")
    obj_str   = parsed.get("objective", "")
    bound_str = parsed.get("best_bound", "")

    print(f"Status:    {status}")
    print(f"Objective: {obj_str}")
    print(f"BestBound: {bound_str}")

    if args.require_optimal and status.lower() != "optimal":
        print(f"FAIL: --require-optimal but status={status} "
              f"(the configuration under test is expected to PROVE optimality "
              f"here; a time limit means it regressed to not closing the gap)")
        return 1

    # Correctness check against the known optimum: it catches the
    # silently wrong answers that the bound-consistency check below cannot
    # (a spurious Infeasible, a complementarity-clean but sub- or
    # super-optimal objective, a dual bound past the optimum).
    name = os.path.basename(args.instance)
    ref = args.reference_optimum
    if ref is None:
        ref = reference_answer(args.instance, args.relaxation)
    if ref is None and status.lower() in ("optimal", "infeasible",
                                          "unbounded"):
        print(f"FAIL: reported {status}, but reference_optima.txt has no "
              f"answer of {name} under {args.relaxation} to judge it")
        return 1
    if isinstance(ref, str):
        return check_status_answer(status, obj_str, bound_str, name, ref)
    if status.lower() in ("infeasible", "unbounded"):
        print(f"FAIL: reported {status}, but {name} has known optimum {ref} "
              f"(spurious infeasibility)")
        return 1
    try:
        robj = float(obj_str)
        rbound = float(bound_str)
    except (ValueError, TypeError):
        print("FAIL: could not parse objective/best_bound for the reference check")
        print(output[-800:])
        return 1
    sense = obj_sense(args.instance)
    reltol = REF_TOL * max(1.0, abs(ref)) if ref is not None else 0.0
    if status.lower() == "optimal" and not math.isfinite(robj):
        print(f"FAIL: status=Optimal without a finite objective ({obj_str})")
        return 1
    if ref is not None and math.isfinite(robj):
        if status.lower() == "optimal":
            if abs(robj - ref) > reltol:
                print(f"FAIL: Optimal objective {robj} != known optimum {ref} "
                      f"(diff {robj - ref:.6g})")
                return 1
            print(f"PASS: matches known optimum {ref}")
            return 0
        # Non-optimal (e.g. time limit): the incumbent must not be
        # *better* than the true optimum — that would mean a dropped
        # constraint / super-optimal (infeasible) point.
        beats = ((robj < ref - reltol) if sense == "min"
                 else (robj > ref + reltol))
        if beats:
            print(f"FAIL: incumbent {robj} beats known optimum {ref} "
                  f"(super-optimal -> dropped constraint)")
            return 1
    # The dual bound of a run that stops early must not pass the optimum
    # either: that would mean a cut-off optimal point.
    if ref is not None and math.isfinite(rbound):
        past = ((rbound > ref + reltol) if sense == "min"
                else (rbound < ref - reltol))
        if past:
            print(f"FAIL: dual bound {rbound} is past known optimum {ref} "
                  f"(the optimum was cut off)")
            return 1

    # We need finite objective and best bound
    try:
        obj   = float(obj_str)
        bound = float(bound_str)
    except (ValueError, TypeError):
        print(f"FAIL: could not parse objective/best_bound from output")
        print(output[-800:])
        return 1

    if not (math.isfinite(obj) and math.isfinite(bound)):
        print("PASS: solver hit TL before establishing finite bounds — nothing to verify")
        return 0

    sense = obj_sense(args.instance)
    print(f"ObjSense:  {sense}")

    # Bound consistency: for min, best_bound <= objective; for max, objective <= best_bound
    gap = (obj - bound) if sense == "min" else (bound - obj)
    denom = max(1.0, abs(obj))
    rel_gap = gap / denom

    if rel_gap < -TOL:
        print(f"FAIL: bound violated — gap={gap:.6g}  rel={rel_gap:.6g}")
        return 1

    # If optimal, the gap should be ~0
    if status.lower() == "optimal" and rel_gap > 1e-4:
        print(f"FAIL: status=Optimal but gap={gap:.6g}  rel={rel_gap:.6g}")
        return 1

    print(f"PASS  (gap={gap:.6g}  rel={rel_gap:.6g}  status={status})")
    return 0


def self_test():
    """The verdicts on known infeasible and unbounded answers, on made-up
    reports: exit 0 when each is as expected."""
    from types import SimpleNamespace

    def report(status, primal, dual):
        return (f"Solving report\n  Status             {status}\n"
                f"  Primal bound       {primal}\n"
                f"  Dual bound         {dual}\n")
    cases = [
        # (instance, report, return code, expected verdict)
        ("synth_unbrel_infeasible", report("Infeasible", "inf", "inf"), 2, 0),
        ("synth_unbrel_infeasible", report("Time limit reached", "inf",
                                           "-5"), 7, 0),
        ("synth_unbrel_infeasible", report("Time limit reached", "3",
                                           "-5"), 7, 1),
        ("synth_unbrel_infeasible", report("Optimal", "3", "3"), 0, 1),
        ("synth_unbrel_infeasible", report("Unbounded", "-inf", "-inf"),
         11, 1),
        ("synth_unbrel_infeasible", report("Unknown", "inf", "-inf"), 1, 1),
        ("synth_unbrel_infeasible", "", 1, 1),
        ("synth_unbrel_infeasible", "error: no report\n", 1, 1),
        ("synth_unbrel_plainlp", report("Unbounded", "-inf", "-inf"), 11, 0),
        ("synth_unbrel_plainlp", report("Time limit reached", "-7",
                                        "-inf"), 7, 0),
        ("synth_unbrel_plainlp", report("Time limit reached", "inf",
                                        "-12"), 7, 1),
        ("synth_unbrel_plainlp", report("Solution limit reached", "inf",
                                        "nan"), 8, 1),
        ("synth_unbrel_plainlp", report("Infeasible", "inf", "inf"), 2, 1),
        ("synth_unbrel_plainlp", report("Optimal", "0", "0"), 0, 1),
    ]
    bad = 0
    for inst, out, code, want in cases:
        args = SimpleNamespace(expect_exit=None, forbid=[],
                               require_optimal=False, reference_optimum=None,
                               instance=inst, relaxation="lp-lp")
        got = check_run(args, out, code)
        if got != want:
            bad += 1
            print(f"SELF-TEST FAIL: {inst} {out!r} -> {got}, want {want}")
    print(f"self-test: {len(cases) - bad} of {len(cases)} verdicts as "
          f"expected")
    return 1 if bad else 0


def main():
    if sys.argv[1:] == ["--self-test"]:
        sys.exit(self_test())
    args = parse_args()

    if not os.path.exists(args.kkt_solver):
        print(f"FAIL: kkt_solver not found: {args.kkt_solver}")
        sys.exit(1)

    print(f"Instance:  {os.path.basename(args.instance)}")
    print(f"TL:        {args.time_limit}s  relaxation: {args.relaxation}"
          + (f"  threads: {args.threads}" if args.threads is not None else ""))

    output, returncode = run_solver(args.kkt_solver, args.instance,
                                    args.time_limit, args.relaxation,
                                    branching_rule=args.branching_rule,
                                    threads=args.threads,
                                    extra_args=args.solver_arg)
    if check_run(args, output, returncode) != 0:
        sys.exit(1)
    missing = [pat for pat in args.require
               if not re.search(pat, output, re.MULTILINE)]
    for pat in missing:
        print(f"FAIL: output does not match required pattern {pat!r}")
    sys.exit(1 if missing else 0)


if __name__ == "__main__":
    main()
