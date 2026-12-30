#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""check_block_bases.py has to reject false certificates.

Each case changes one thing in a correct file and names the reason that the
checker has to give.

usage: test_check_block_bases.py <work-dir> <path of synth_block_constant>
"""

import os
import sys

import check_block_bases as checker

# What the solver writes for synth_block_constant.
CONSTANT = """x x0 0 1
const y0 0
block 0
row 0 < N 2 0.5 1 x0 -1 y0 -1 y1 -2 y2 1
row 1 < N 2 1.5 3 x0 -1 y2 1
row 2 < B 1 0 2 x0 2 y0 2 y1 -1
col y1 B 1 1 4
col y2 B 1 -1 4
"""

# (reason, text in the file, its replacement)
CONSTANT_CASES = [
    ("rows, the instance", "row 2 < B 1 0 2 x0 2 y0 2 y1 -1\n", ""),
    ("not a follower row, or written twice",
     "row 2 < B 1 0 2 x0 2 y0 2 y1 -1", "row 1 < N 2 1.5 3 x0 -1 y2 1"),
    ("not a follower row", "row 1 < N 2 1.5 3 x0 -1", "row 1 < N 2 1.5 3 x0 -2"),
    ("not a follower row", "row 1 < N 2 1.5 3 ", "row 1 < N 2 1.5 2 "),
    ("is no equation of the instance", "row 2 < B 1", "row 2 = B 0"),
    ("leader column x0", "x x0 0 1", "x x0 0 0"),
    ("not over the leader columns", "x x0 0 1\n", ""),
    ("not over the leader columns", "x x0 0 1\n", "x x0 0 1\nx x9 0 1\n"),
    ("unknown column", "const y0 0\n", ""),
    ("constant y0", "const y0 0", "const y0 1"),
    ("pushed off its bound", "col y1 B 1 1 4", "const y1 1"),
    ("column y1 bounds", "col y1 B 1 1 4", "col y1 B 1 1 5"),
    ("written bound", "row 0 < N 2 0.5", "row 0 < N 2 0.25"),
    ("written bound", "row 0 < N 2 0.5", "row 0 < N 2 5"),
    ("side", "row 0 < N 2", "row 0 < N 1"),
    ("side", "col y1 B 1", "col y1 B 2"),
    ("not a basis", "row 2 < B", "row 2 < N"),
    ("multiplier", "row 0 < N 2 0.5 1 x0 -1 y0 -1 y1 -2 y2 1\n"
     "row 1 < N 2 1.5 3 x0 -1 y2 1\nrow 2 < B 1",
     "row 0 < B 1 0.5 1 x0 -1 y0 -1 y1 -2 y2 1\n"
     "row 1 < N 2 1.5 3 x0 -1 y2 1\nrow 2 < N 2"),
]

# Follower: max y subject to A: y <= x, B: y <= 1, with x in [0, 3], and the
# leader row C: x <= 0.5 in the second instance. Only there y = x holds.
CHAIN = """NAME {name}
ROWS
 N OBJ
 L A
 L B
 L C
COLUMNS
 X OBJ 1
 X A -1
 X C 2
 Y OBJ -1
 Y A 1
 Y B 1
RHS
 RHS B 1
 RHS C {limit}
BOUNDS
 UP BND X 3
ENDATA
"""
CHAIN_AUX = """@NUMVARS
1
@NUMCONSTRS
2
@VARSBEGIN
Y -1
@VARSEND
@CONSTRSBEGIN
A
B
@CONSTRSEND
@NAME
{name}
@MPS
{name}.mps
"""
CHAIN_BLOCKS = """x X 0 {upper}
block 0
row 0 < N 2 1 0 X -1 Y 1
row 1 < B 1 0 1 Y 1
col Y B 1 0 inf
"""


def main():
    work, constant = sys.argv[1:3]
    os.makedirs(work, exist_ok=True)
    path = os.path.join(work, "case.blocks")

    def run(text, stem):
        with open(path, "w") as f:
            f.write(text)
        try:
            checker.check(path, stem, "lp-lp")
        except checker.Rejected as e:
            return str(e)
        return ""

    failed = []

    def expect(reason, text, stem):
        said = run(text, stem)
        if (reason not in said) if reason else said:
            failed.append((reason, said, text))

    expect("", CONSTANT, constant)
    # An inequality that the certificate itself proves tight (multiplier 1.5)
    # may be written as the equation that an earlier rule made of it.
    expect("", CONSTANT.replace("row 1 < N 2", "row 1 = N 0"), constant)
    for reason, old, new in CONSTANT_CASES:
        assert CONSTANT.count(old) == 1, old
        expect(reason, CONSTANT.replace(old, new), constant)

    for name, limit in (("wide", 6), ("narrow", 1)):
        stem = os.path.join(work, name)
        with open(stem + ".mps", "w") as f:
            f.write(CHAIN.format(name=name, limit=limit))
        with open(stem + ".aux", "w") as f:
            f.write(CHAIN_AUX.format(name=name))
    wide, narrow = (os.path.join(work, n) for n in ("wide", "narrow"))
    full = CHAIN_BLOCKS.format(upper=3)
    # y = x is not optimal at x = 3, where the second row is tight ...
    expect("slack of row 1", full, wide)
    # ... also if the file does not mention that row,
    expect("rows, the instance",
           full.replace("row 1 < B 1 0 1 Y 1\n", ""), wide)
    # or claims a box that no leader row supports.
    expect("leader column X", CHAIN_BLOCKS.format(upper=0.5), wide)
    expect("", CHAIN_BLOCKS.format(upper=0.5), narrow)
    expect("leader column X", CHAIN_BLOCKS.format(upper=0.25), narrow)

    for reason, said, text in failed:
        print("expected '%s', the checker said '%s' for\n%s" % (reason, said,
                                                                text))
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
