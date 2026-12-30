#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""Check the certified follower blocks of a solve in rational arithmetic.

The follower presolve (rule C1.f, beers/docs/ll_presolve_spec.md) writes its
certified blocks and their bases with BEERS_WRITE_BLOCK_BASES. Nothing in that
file is taken on trust except what is listed below. The script checks that the
file describes the instance:

  * a block holds every follower row with a nonzero in one of its columns, with
    the instance's coefficients and right-hand side, and nothing else;
  * every column of a row is a column of the block, a leader column or a listed
    constant; the bounds of the block's columns are the instance's;
  * the box of a leader column contains what bound propagation over the leader
    rows leaves of the instance's box (relative margin 1e-9);
  * a constant is fixed by the instance, or it sits at the bound that its cost
    prefers and no follower row pushes it off that bound;
  * an equation is one of the instance, or an inequality that an earlier rule
    made an equation. The latter enters the proof as the inequality it is in
    the instance, and the certificate has to show that it is tight at every
    follower optimum: its multiplier is positive, or its slack is zero on the
    leader box and depends on nothing that is free at an optimum.

For each block it then computes the basis's dual vector and its primal
solution, which is affine in the leader variables, exactly from the numbers as
doubles, and checks

  * that the multipliers have the signs the solver acted on (zero, or positive
    on the side it fixed) and that the written upper bounds hold them;
  * that every basic variable and row slack stays inside its bounds on the
    leader box, or leaves them only where the block is infeasible (dual ratio
    test without a candidate).

Not checked: the solver's test for near ties, and whether a block is missing.

usage: check_block_bases.py <beers> <work-dir> <instance-stem>...
       check_block_bases.py --file <blocks> <instance-stem> [lp-lp|mip-lp]
"""

import collections
import math
import os
import subprocess
import sys
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "tools"))
from random_bilevel_check import read_instance  # noqa: E402

INF = float("inf")
NO_STATEMENT, ZERO, UPPER, LOWER = 0, 1, 2, 3   # BlockBasis::Side
MARGIN = 1e-9   # relative: how far a leader box may cut into the propagated one
OBJ_EPS = 1e-7  # kObjEps: a smaller follower cost counts as zero


class Rejected(Exception):
    """The file claims something that is not proven."""


def require(ok, *what):
    if not ok:
        raise Rejected(" ".join(str(w) for w in what))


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
                require(2 * len(entries) == len(p) - 7, "column twice in", line)
                blocks[-1][0].append((p[2], p[3], int(p[4]),
                                      Fraction(float(p[6])), entries,
                                      Fraction(float(p[5]))))
            elif p[0] == "col":
                blocks[-1][1].append((p[1], p[2], int(p[3]), number(p[4]),
                                      number(p[5])))
            else:
                raise Rejected("unknown line " + line)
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
            require(in_col[j], "singular basis")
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


class Instance:
    """The instance as doubles, with the follower rows in <= form."""

    def __init__(self, stem, relaxation):
        self.model = m = read_instance(stem)
        self.follower = set(m.follower_cols)
        follower_rows = set(m.follower_rows)
        # The .aux file states the follower objective in minimize convention.
        self.cost = {c: Fraction(-float(v)) for c, v in m.follower_obj.items()}
        self.rows = {}      # follower row -> (entries, rhs, is equation)
        self.rows_of = {}   # follower column -> its follower rows
        entries = {r: {} for r in m.rows}
        for c, column in m.coef.items():
            for r, v in column.items():
                if r in entries and v:
                    entries[r][c] = Fraction(float(v))
        for c in self.follower:
            self.rows_of[c] = [r for r, v in m.coef[c].items()
                               if v and r in follower_rows]
        for r in m.follower_rows:
            sign = -1 if m.sense[r] == "G" else 1
            self.rows[r] = ({c: sign * v for c, v in entries[r].items()},
                            sign * Fraction(float(m.rhs.get(r, 0))),
                            m.sense[r] == "E")
        self.leader_rows = [
            (m.sense[r], Fraction(float(m.rhs.get(r, 0))), entries[r])
            for r in m.rows if r not in follower_rows and entries[r]]
        self.integer = m.integer if relaxation == "mip-lp" else set()

    def bounds(self, c):
        lo, hi = self.model.lb[c], self.model.ub[c]
        return (-INF if lo is None else number(lo),
                INF if hi is None else number(hi))

    def propagated_box(self):
        """Bounds of the leader columns after propagation over the leader rows.

        Four rounds, as many as the solver makes. Every new bound is rounded
        outwards, so the box holds every leader point of a feasible point."""
        box = {c: list(self.bounds(c)) for c in self.model.cols}
        for _ in range(4):
            changed = False
            for sense, rhs, entries in self.leader_rows:
                for sign in ((1,) if sense == "L" else
                             (-1,) if sense == "G" else (1, -1)):
                    changed |= self.propagate(box, sign, rhs, entries)
            if not changed:
                break
        return box

    def propagate(self, box, sign, rhs, entries):
        """sign * (entries) <= sign * rhs"""
        least, unbounded = Fraction(0), []
        for c, v in entries.items():
            end = box[c][0] if sign * v > 0 else box[c][1]
            if abs(end) == INF:
                unbounded.append(c)
                if len(unbounded) > 1:
                    return False
            else:
                least += sign * v * Fraction(end)
        changed = False
        for c in unbounded or entries:
            if c in self.follower:
                continue
            a = sign * entries[c]
            end = box[c][0] if a > 0 else box[c][1]
            rest = least - (0 if unbounded else a * Fraction(end))
            limit = (sign * rhs - rest) / a
            if c in self.integer:
                limit = (Fraction(math.floor(limit)) if a > 0 else
                         Fraction(math.ceil(limit)))
            new = float(limit)
            if a > 0:
                if Fraction(new) < limit:
                    new = new + max(abs(new) * 2.0**-52, 5e-324)
                if box[c][0] <= new < box[c][1]:
                    box[c][1] = new
                    changed = True
            else:
                if Fraction(new) > limit:
                    new = new - max(abs(new) * 2.0**-52, 5e-324)
                if box[c][0] < new <= box[c][1]:
                    box[c][0] = new
                    changed = True
        return changed


def check_box(box, instance):
    own = {c: instance.bounds(c) for c in instance.model.cols
           if c not in instance.follower}
    require(set(box) == set(own), "the box is not over the leader columns:",
            sorted(set(box) ^ set(own))[:3])
    if all(box[c][0] <= lo and hi <= box[c][1] for c, (lo, hi) in own.items()):
        return
    propagated = instance.propagated_box()
    for c, (lo, hi) in box.items():
        low, high = propagated[c]
        require(lo <= low or lo - low <= MARGIN * max(1.0, abs(low)),
                "leader column", c, "lower bound", lo, "proven", low)
        require(hi >= high or high - hi <= MARGIN * max(1.0, abs(high)),
                "leader column", c, "upper bound", hi, "proven", high)


def check_constants(constant, instance):
    for c, value in constant.items():
        require(c in instance.follower, "constant", c, "is no follower column")
        lo, hi = instance.bounds(c)
        if lo == hi == value:
            continue
        cost = instance.cost.get(c, Fraction(0))
        require(abs(cost) > OBJ_EPS and value == (hi if cost > 0 else lo),
                "constant", c, "=", float(value), "bounds", lo, hi)
        for r in instance.rows_of[c]:
            entries, _, equation = instance.rows[r]
            require(not equation and (entries[c] < 0) == (cost > 0),
                    "constant", c, "is pushed off its bound by row", r)


def check_description(block, box, constant, instance, seen):
    """The block is the instance's. Returns per row whether it is an equation
    of the instance."""
    rows, cols = block
    names = {c for c, *_ in cols}
    require(len(names) == len(cols), "column twice")
    require(not names & seen, "column in two blocks", sorted(names & seen)[:3])
    seen |= names
    for c, _, _, lo, hi in cols:
        require(c in instance.follower, "column", c, "is no follower column")
        require(c not in constant, "column", c, "is also a constant")
        require((lo, hi) == instance.bounds(c), "column", c, "bounds", lo, hi,
                "instance", *instance.bounds(c))
    expected = collections.defaultdict(list)
    for r in {r for c in names for r in instance.rows_of[c]}:
        entries, rhs, equation = instance.rows[r]
        expected[frozenset(entries.items()), rhs].append(equation)
        if equation:    # written with either sign
            expected[frozenset((c, -v) for c, v in entries.items()),
                     -rhs].append(None)
    equations = []
    n_rows = len({r for c in names for r in instance.rows_of[c]})
    require(len(rows) == n_rows, "the block has", len(rows), "rows, the "
            "instance", n_rows, "with one of its columns")
    for sense, _, _, rhs, entries, _ in rows:
        for c in entries:
            require(c in names or c in constant or c in box,
                    "unknown column", c)
        found = expected[frozenset((c, v) for c, v in entries.items() if v),
                         rhs]
        require(found, "not a follower row, or written twice:", sense,
                float(rhs), sorted(entries)[:5])
        # Of two rows that differ in the sense only, take the one that fits.
        fits = next((e for e in found if (e is not False) == (sense == "=")),
                    found[0])
        found.remove(fits)
        equation = fits is not False
        require(sense == "=" or not equation, "an equation written as <=")
        equations.append(equation)
    return equations


def check_block(block, equations, box, constant, follower_cost):
    rows, cols = block
    status = {c: s for c, s, _, _, _ in cols}
    bounds = {c: (lo, hi) for c, _, _, lo, hi in cols}
    cost = {c: follower_cost.get(c, Fraction(0)) for c in status}
    require(set(status.values()) <= set("BLUFN"), "unknown column status")
    require(all(r[1] in "BN" for r in rows), "unknown row status")
    basic = [c for c in status if status[c] == "B"]
    tight = [i for i, r in enumerate(rows) if r[1] != "B"]
    require(len(basic) == len(tight), "not a basis")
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
    for i, (sense, _, side, _, _, upper) in enumerate(rows):
        v = lam.get(i, 0)
        if sense == "=":
            require(side == NO_STATEMENT, "side", side, "at an equation")
            require(equations[i] or v > 0 or (v == 0 and i not in tight_set),
                    "row", i, "is no equation of the instance, multiplier",
                    float(v))
        else:
            require(v >= 0 and side == (UPPER if v else ZERO),
                    "row", i, "multiplier", float(v), "side", side)
        if not equations[i]:
            require(v <= upper <= v + Fraction(1e-6) * max(1, v), "row", i,
                    "multiplier", float(v), "written bound", float(upper))
    value = {}
    priced = set()
    for c, s, side, lo, hi in cols:
        price = cost[c] - sum(lam.get(i, 0) * v for i, v in column[c].items())
        require(side == (UPPER if price > 0 else LOWER if price < 0 else ZERO),
                "column", c, "price", float(price), "side", side)
        require(not price or s == ("U" if price > 0 else "L"),
                "column", c, "price", float(price), "status", s)
        if price:
            priced.add(c)
        if s != "B":
            require(s in "UL" or (lo == -INF and hi == INF),
                    "column", c, "status", s, "bounds", lo, hi)
            at = hi if s == "U" else lo if s == "L" else 0
            require(abs(at) < INF, "column", c, "at an infinite bound")
            value[c] = Fraction(at)
    base = [r[3] - sum(v * (value[c] if c in value else constant[c])
                       for c, v in r[4].items() if c in value or c in constant)
            for r in rows]

    def check_side(what, rho, lo, hi):
        """Returns whether the value is zero at every follower optimum."""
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
        price = collections.defaultdict(Fraction)
        for i, v in rho.items():
            for c, a in rows[i][4].items():
                if c in value:
                    price[c] += v * a
        below, above = low < lo, high > hi
        if not below and not above:
            return (low == high == 0 and
                    all(equations[i] or lam.get(i, 0) for i, v in rho.items()
                        if v and i in tight_set) and
                    all(c in priced for c, a in price.items() if a))
        rises = [v for i, v in rho.items()
                 if i in tight_set and not equations[i]]
        for c, a in price.items():
            if a:
                require(status[c] in "LU", what, "with the free column", c)
                rises.append(a if status[c] == "L" else -a)
        require(all((not below or v >= 0) and (not above or v <= 0)
                    for v in rises), what, "takes", float(low), "to",
                float(high), "bounds", lo, hi)
        return False

    for c in basic:
        lo, hi = bounds[c]
        if lo > -INF or hi < INF:
            check_side("column " + c, lu.solve({place[c]: Fraction(1)}), lo, hi)
    for i, r in enumerate(rows):
        if r[1] == "B":
            rho = lu.solve({place[c]: -v for c, v in r[4].items() if c in place})
            rho[i] = Fraction(1)
            zero = check_side("slack of row %d" % i, rho, 0,
                              0 if equations[i] else INF)
            require(zero or equations[i] or r[0] != "=",
                    "row", i, "is no equation of the instance, and not proven "
                    "tight")


def check(path, stem, relaxation):
    instance = Instance(stem, relaxation)
    box, constant, blocks = read_blocks(path)
    if blocks:
        check_box(box, instance)
        check_constants(constant, instance)
    seen = set()
    for index, block in enumerate(blocks):
        try:
            equations = check_description(block, box, constant, instance, seen)
            check_block(block, equations, box, constant, instance.cost)
        except Rejected as e:
            raise Rejected("block %d: %s" % (index, e))
    print("%s: %d blocks, %d variables proven" % (
        os.path.basename(stem), len(blocks), sum(len(b[1]) for b in blocks)))
    return len(blocks)


def main():
    if sys.argv[1] == "--file":
        check(sys.argv[2], sys.argv[3],
              sys.argv[4] if len(sys.argv) > 4 else "lp-lp")
        return
    solver, work = sys.argv[1:3]
    os.makedirs(work, exist_ok=True)
    env = {k: v for k, v in os.environ.items()
           if not k.startswith(("BEERS_", "HIGHS_"))}
    for stem in sys.argv[3:]:
        for relaxation in ("lp-lp", "mip-lp"):
            path = os.path.join(work, "%s_%s.blocks" % (os.path.basename(stem),
                                                        relaxation))
            if os.path.exists(path):
                os.remove(path)
            env["BEERS_WRITE_BLOCK_BASES"] = path
            subprocess.run([solver, "-i", stem, "-r", relaxation, "-t", "20",
                            "-o", "mip_max_nodes=0"],
                           env=env, stdout=subprocess.DEVNULL, timeout=300)
            require(check(path, stem, relaxation) > 0,
                    "no certified block in", stem)


if __name__ == "__main__":
    try:
        main()
    except Rejected as e:
        sys.exit("rejected: %s" % e)
