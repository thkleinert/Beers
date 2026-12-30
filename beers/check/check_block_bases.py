#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""Check the certified follower blocks of a solve in rational arithmetic.

The follower presolve (rule C1.f, beers/docs/ll_presolve_spec.md) writes its
certified blocks and their bases with BEERS_WRITE_BLOCK_BASES. For each block
this script computes the basis's dual vector and its primal solution, which is
affine in the leader variables, exactly from the numbers as doubles, and
checks

  * that every row of the block is a follower row of the instance,
  * that the multipliers have the signs the solver acted on (zero, or
    positive on the side it fixed),
  * that every basic variable and row slack stays inside its bounds on the
    leader box, or leaves them only where the block is infeasible (dual ratio
    test without a candidate).

usage: check_block_bases.py <beers> <work-dir> <instance-stem>...
       check_block_bases.py --file <blocks> <instance-stem>
"""

import collections
import os
import subprocess
import sys
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "tools"))
from random_bilevel_check import read_instance  # noqa: E402

INF = float("inf")
NO_STATEMENT, ZERO, UPPER, LOWER = 0, 1, 2, 3   # BlockBasis::Side


def number(text):
    v = float(text)
    return v if abs(v) < 1e20 else (INF if v > 0 else -INF)


def read_blocks(path):
    box, constant, blocks = {}, {}, []
    with open(path) as f:
        for line in f:
            p = line.split()
            if p[0] == "x":
                box[p[1]] = (number(p[2]), number(p[3]))
            elif p[0] == "const":
                constant[p[1]] = Fraction(float(p[2]))
            elif p[0] == "block":
                blocks.append(([], []))
            elif p[0] == "row":
                entries = {p[i]: Fraction(float(p[i + 1]))
                           for i in range(7, len(p), 2)}
                blocks[-1][0].append((p[2], p[3], int(p[4]),
                                      Fraction(float(p[6])), entries))
            elif p[0] == "col":
                blocks[-1][1].append((p[1], p[2], int(p[3]), number(p[4]),
                                      number(p[5])))
    return box, constant, blocks


class Elimination:
    """M^T z = b for a sparse square matrix of fractions, by columns."""

    def __init__(self, columns):
        rows = collections.defaultdict(dict)
        in_col = [set(c) for c in columns]
        for j, column in enumerate(columns):
            for i, v in column.items():
                rows[i][j] = v
        self.steps, self.step_of_col, self.targets = [], {}, []
        left = set(range(len(columns)))
        ones = [j for j in left if len(in_col[j]) == 1]
        while left:
            j = ones.pop() if ones else min(left, key=lambda q: len(in_col[q]))
            if j not in left:
                continue
            assert in_col[j], "singular basis"
            i = min(in_col[j], key=lambda q: len(rows[q]))
            pivot_row, targets = rows.pop(i), []
            for k in in_col[j] - {i}:
                f = rows[k][j] / pivot_row[j]
                targets.append((k, f))
                for q, v in pivot_row.items():
                    w = rows[k].get(q, 0) - f * v
                    if w:
                        rows[k][q] = w
                        in_col[q].add(k)
                    else:
                        rows[k].pop(q, None)
                        if q != j:
                            in_col[q].discard(k)
                            if len(in_col[q]) == 1:
                                ones.append(q)
            for q in pivot_row:
                if q != j:
                    in_col[q].discard(i)
                    if len(in_col[q]) == 1:
                        ones.append(q)
            left.discard(j)
            self.step_of_col[j] = len(self.steps)
            self.steps.append((i, j, pivot_row))
            self.targets.append(targets)

    def solve(self, b):
        """{column: value} to {row: value}."""
        w = dict(b)
        value = {}
        todo = {self.step_of_col[j] for j in w}
        while todo:
            t = min(todo)
            todo.discard(t)
            i, j, row = self.steps[t]
            v = w.get(j, 0) / row[j]
            if v:
                value[i] = v
                for q, u in row.items():
                    if q != j:
                        w[q] = w.get(q, 0) - u * v
                        todo.add(self.step_of_col[q])
        for (i, _, _), targets in zip(reversed(self.steps),
                                      reversed(self.targets)):
            shift = sum(f * value[k] for k, f in targets if k in value)
            if shift:
                value[i] = value.get(i, 0) - shift
        return {i: v for i, v in value.items() if v}


def check_block(block, box, constant, follower_cost):
    rows, cols = block
    status = {c: s for c, s, _, _, _ in cols}
    bounds = {c: (lo, hi) for c, _, _, lo, hi in cols}
    cost = {c: follower_cost.get(c, Fraction(0)) for c in status}
    basic = [c for c in status if status[c] == "B"]
    tight = [i for i, r in enumerate(rows) if r[1] != "B"]
    assert len(basic) == len(tight), "not a basis"
    tight_set = set(tight)
    column = {c: {} for c in status}
    for i, r in enumerate(rows):
        for c, v in r[4].items():
            if c in column and v:
                column[c][i] = v
    lu = Elimination([{i: v for i, v in column[c].items() if i in tight_set}
                      for c in basic])
    place = {c: j for j, c in enumerate(basic)}

    lam = lu.solve({place[c]: cost[c] for c in basic if cost[c]})
    for i, (sense, _, side, _, _) in enumerate(rows):
        v = lam.get(i, 0)
        assert (side == NO_STATEMENT if sense == "=" else
                v >= 0 and side == (UPPER if v else ZERO)), ("row", i, v, side)
    value = {}
    for c, s, side, lo, hi in cols:
        price = cost[c] - sum(lam.get(i, 0) * v for i, v in column[c].items())
        assert side == (UPPER if price > 0 else LOWER if price < 0 else ZERO), (
            c, price, side)
        assert not price or s == ("U" if price > 0 else "L"), (c, price, s)
        if s != "B":
            assert s != "F" or (lo == -INF and hi == INF), (c, s)
            value[c] = (Fraction(hi) if s == "U" else
                        Fraction(lo) if s == "L" else Fraction(0))
    base = [rhs - sum(v * (value[c] if c in value else constant[c])
                      for c, v in entries.items() if c in value or c in constant)
            for _, _, _, rhs, entries in rows]

    def check_side(what, rho, lo, hi):
        low = high = sum(v * base[i] for i, v in rho.items())
        form = collections.defaultdict(Fraction)
        for i, v in rho.items():
            for c, a in rows[i][4].items():
                if c in box:
                    form[c] -= v * a
        for c, a in form.items():
            if a:
                l, h = box[c] if a > 0 else box[c][::-1]
                low = low + a * Fraction(l) if abs(l) < INF and low > -INF else -INF
                high = high + a * Fraction(h) if abs(h) < INF and high < INF else INF
        below, above = low < lo, high > hi
        if not below and not above:
            return
        rises = [v for i, v in rho.items()
                 if i in tight_set and rows[i][0] != "="]
        price = collections.defaultdict(Fraction)
        for i, v in rho.items():
            for c, a in rows[i][4].items():
                if c in value:
                    price[c] += v * a
        for c, a in price.items():
            if a:
                assert status[c] in "LU", (what, c)
                rises.append(a if status[c] == "L" else -a)
        assert all((not below or v >= 0) and (not above or v <= 0)
                   for v in rises), (what, low, high, lo, hi)

    for c in basic:
        lo, hi = bounds[c]
        if lo > -INF or hi < INF:
            check_side(c, lu.solve({place[c]: Fraction(1)}), lo, hi)
    for i, r in enumerate(rows):
        if r[1] == "B":
            rho = lu.solve({place[c]: -v for c, v in r[4].items() if c in place})
            rho[i] = Fraction(1)
            check_side(("slack", i), rho, 0, 0 if r[0] == "=" else INF)


def follower_rows(model):
    """The follower rows as doubles in <= form: (entries, rhs) -> senses."""
    entries = {r: {} for r in model.follower_rows}
    for c, column in model.coef.items():
        for r, v in column.items():
            if r in entries and v:
                entries[r][c] = float(v)
    known = {}
    for r, e in entries.items():
        rhs = float(model.rhs.get(r, 0))
        for sign, senses in ((1, "LE"), (-1, "GE")):
            if model.sense[r] in senses:
                known[(frozenset((c, sign * v) for c, v in e.items()),
                       sign * rhs)] = model.sense[r]
    return known


def check(path, stem):
    model = read_instance(stem)
    known = follower_rows(model)
    # the .aux file states the follower objective in minimize convention
    cost = {c: Fraction(-float(v)) for c, v in model.follower_obj.items()}
    box, constant, blocks = read_blocks(path)
    for index, block in enumerate(blocks):
        for _, _, _, rhs, entries in block[0]:
            row = (frozenset((c, float(v)) for c, v in entries.items() if v),
                   float(rhs))
            assert row in known, ("not a follower row", index)
        check_block(block, box, constant, cost)
    print("%s: %d blocks, %d variables proven" % (
        os.path.basename(stem), len(blocks), sum(len(b[1]) for b in blocks)))
    return len(blocks)


def main():
    if sys.argv[1] == "--file":
        check(sys.argv[2], sys.argv[3])
        return
    solver, work = sys.argv[1:3]
    os.makedirs(work, exist_ok=True)
    for stem in sys.argv[3:]:
        path = os.path.join(work, os.path.basename(stem) + ".blocks")
        env = {k: v for k, v in os.environ.items()
               if not k.startswith(("BEERS_", "HIGHS_"))}
        env["BEERS_WRITE_BLOCK_BASES"] = path
        subprocess.run([solver, "-i", stem, "-t", "20", "-o", "mip_max_nodes=0"],
                       env=env, stdout=subprocess.DEVNULL, timeout=300)
        assert check(path, stem) > 0, "no certified block in " + stem


if __name__ == "__main__":
    main()
