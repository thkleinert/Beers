#!/usr/bin/env python3
# Beers: Bilevel Exact and Extensible Research Solver
# Copyright (c) 2026 Thomas Kleinert, Henri Lefebvre, Martin Schmidt
# Available under the MIT License; see the top-level LICENSE.txt.
# SPDX-License-Identifier: MIT

"""Node PADM stops on its WORK budget under BEERS_DETERMINISTIC.

usage: check_node_padm_budget.py <mode> <beers> <instance-root>

The runs that need node PADM from the first open node set it at every
evaluated open node (-o bilevel_padm_node_frequency=1), and their banner
must say so (assert_padm_node_freq).

Mode `budget`: the work budget binds inside an LP block solve, not only
between solves: at 1x the remaining budget, with or without an incumbent
(the heuristic ledger's grant, with no safety factor for a run without
one).  A tiny policy rate (BEERS_TICKS_PER_SEC) makes every node-PADM
budget far smaller than the first block solve on neos-1337307_0_100:
unclamped, that solve overshoots it 17-40x; the clamp stops it within one
simplex iteration or refactorization of the cap.

Mode `load`: at the default policy rate a node-PADM 1st block on
neos-1337307_0_100 refactorizes every few iterations, so its update ticks
alone stay far below its budget, and a per-call wall cap would end it, with
the work done depending on machine speed and load.  Counting the
INVERT work makes the tick budget end it.  Two runs, one with every core
busy, must agree on every node-PADM run's work (budget digits excepted,
docs/determinism.md) and on the final tree.

Mode `measure`: every PADM LP block solve (root and node, BEERS_PADM_SUBSOLVE_TRACE)
is charged ONE measure, update + build/64 + 0.25 x scan entries (PRICE,
CHUZC and CHUZR work, HEkk::cumulativeScanWork) + 26 x presolve units +
0.73 x postsolve units, by the clamp callback and
by synthetic_ticks() alike: build and scan work are never dropped, nothing
is counted twice, the callback's last reading is at most the post-solve
charge, synthetic_ticks() grows by exactly the charged work, and the
iteration count is per solve, not cumulative over the persistent model.
An INVERT-dominated solve (build/64 above the update ticks) must occur.

Mode `scan`: on mod010-0.500000, whose 1st PADM block is wide (147 x 2655),
a pricing-dominated block solve (scan term above the factor work) must
occur and be charged.  The control arm then sets the policy rate so that
the root PADM's first-alternation probe clamp falls between that 1st block
solve's factor work and its full work: the factor-only measure would let
it finish, the scan term must stop it, within one iteration of the clamp.
(A per-iteration pricing floor instead measured worse:
docs/measured_negatives.md.)

Mode `root`: the serial root PADM (padm-root, padm-alt) tick-clamps every
LP block solve at 1x the remaining budget under BEERS_DETERMINISTIC, and a
stalled run stops at the penalty stall (also a run holding a point, which
this instance's root runs do not).  A jump to the maximum penalty instead
would put the 1st block re-solve on neos-1337307_0_100 seed 1 (Linux
x86-64) into a possibly-singular-basis refactorization loop; unclamped it
would run to the -t deadline (12x its 15 s pool in work), clamped it would
spend the whole budget for no point.  At the
default rate every root run must end within one block-solve step of its
tick limit, the stalled attempt must stop on the stall well below it
(neos-1337307_0_100 seed 1, standard backend), and the alternate-seed
run must start from the main run's warm-state record ([padm-alt-warm]
installed=1) and find its point.  The alternate seed is the plain LP's
optimum, and it exists only where an aggregated strong-duality row is
appended; on neos-1337307_0_100 none is, so the alternate-seed runs use
OR10x100-0.50_10.dat-50 at seed 3, with the standard backend and with the
defaults.  The clamp arm stays on neos-1337307_0_100.  The clamp arm sets a
policy rate so low that the budget is smaller than the first block solve
(progress probe disarmed): the clamp must stop a run on its ticks.  A run
over its limit must be over by exactly its interrupted last block solve's
overshoot of that solve's clamp, and by at most that solve's own step (not
the largest step of any solve): its mean iteration, or its largest reading
(the interrupt callback's, or on an engine-answered solve the engine's
largest one-iteration charge, engine_max_step).
(docs/heuristics.md, "PADM penalty stall")

Mode `wall`: wall mode (BEERS_DETERMINISTIC=0) PADM block solves: no tick
clamp, the same charged measure, and every block solve's wall limit is
relative to its own start on the persistent model (Highs reads time_limit
against its cumulative run clock): the limit set on the solver object
(time_limit_set) is run_time0 + time_limit less the call's time before the
set-up (time_limit_set_ok), and no solve stops on its time limit before
that limit has elapsed in its own wall time.  The runs pass STANDARD_CLOCK
(bilevel_simplex_solver=highs), so every LP block solve is the host solve
on the solver object, the path that needs the offset; a solve the engine
answers by its own path reads the request's relative limit, needs no
offset and prints time_limit_set=inf.  The checks read the [padm-sub]
lines, LP block solves only; a MIP block's bare limit (the MIP solver's
clock starts at zero in every solve) is TestPadmBlock's mipTimeLimit.
Three cases:
  * root: root PADM and its stall rescue run their block solves in wall
    mode (no tick limit or clamp on the run or on any solve, repeated
    solves on its persistent model); node runs are not needed and not
    judged here.  The rounding polish is off and so is PADM's progress
    probe (see WALL_ROOT_ARGS).
  * incumbent: node PADM with the completion's incumbent (the point
    account).
  * no incumbent: node PADM before any point (the no-point account).
Whether a node run is admitted must not depend on the machine.  What the
point account has left in the tree is q W - max(0, root spend - O) less its
tree spend; the root spend is in wall seconds in wall mode, and W, although
in ticks, includes the root's complementarity probe, whose stop is
wall-gated in wall mode (a slower machine probes fewer ticks).  The
incumbent case therefore lets only the completion run at the root (it finds
the incumbent and charges the no-point account), so the point account's
root spend is 0, and sets a policy rate at which W without the probe already
admits node PADM at the first node (see WALL_RATE).  The no-incumbent case
runs no root heuristics: its account keeps at least O = 5 in the tree.
"""
import multiprocessing
import os
import pathlib
import re
import subprocess
import sys

from beers_check_lib import assert_padm_node_freq

SLACK = 1.05
# policy ticks per scan entry (kPolicyTicksPerScanEntry, BeersObjectLp.h)
SCAN_WEIGHT = 0.25
# policy ticks per LP presolve / postsolve unit (kPolicyTicksPerPresolveWork,
# kPolicyTicksPerPostsolveWork, BeersObjectLp.h)
PRESOLVE_WEIGHT = 26.0
POSTSOLVE_WEIGHT = 0.73

solver = instance = None

# Node PADM at every evaluated open node.
EVERY_NODE = 1

# No incumbent before node PADM: root heuristics, stock heuristics and the
# lambda overlay off, and node PADM at every published node from the start
# (no warm-up, run with freq=EVERY_NODE), so it runs before the tree's first
# feasible leaf (Linux CI found an incumbent first at the default cadence).
NO_INC_ARGS = ['--no-builtin-root-heur', '-o', 'bilevel_dual_cleanup=off',
               '-o', 'mip_heuristic_effort=0',
               '-o', 'mip_heuristic_run_feasibility_jump=false']

SUB_RE = re.compile(r'^\[padm-sub\] (\w+) (.*)$', re.M)
K_TIME_LIMIT = 13
K_INTERRUPT = 17

RUN_RE = re.compile(r'^\[padm-node-dbg\] run=(\d+) incumbent=(\d) clamp=(\S+)x '
                    r'clamp_hits=(\d+) budget_ticks=(\S+) ticks_used=(\S+) '
                    r'iters=(\d+) limit=(\w+) ', re.M)


def solve(extra_env, extra_args, nodes, time_limit=120, inst=None, need_runs=True,
          freq=None):
    # freq: node PADM at every freq-th evaluated open node
    # (bilevel_padm_node_frequency); None: the default 50
    env = dict(os.environ, BEERS_DETERMINISTIC='1', BEERS_PADM_DEBUG='1')
    env.update(extra_env)
    freq_args = ([] if freq is None
                 else ['-o', f'bilevel_padm_node_frequency={freq}'])
    run = subprocess.run([solver, '-i', str(inst or instance), '-r', 'lp-lp',
                          '-t', str(time_limit), '-j', '1',
                          '-o', f'mip_max_nodes={nodes}', '-V']
                         + freq_args + extra_args, env=env, text=True, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, timeout=600)
    # 0 optimal, 3 time limit, 8 the node limit.
    assert run.returncode in (0, 3, 8), run.stdout
    if freq is not None:
        assert_padm_node_freq(run.stdout, freq)
    if env['BEERS_DETERMINISTIC'] == '1':
        assert 'LP work budgets, serial scheduling' in run.stdout, run.stdout
    runs = [dict(run=int(n), inc=inc == '1', factor=float(c), hits=int(h),
                 budget=float(b), used=float(u), iters=int(it), limit=lim)
            for n, inc, c, h, b, u, it, lim in RUN_RE.findall(run.stdout)]
    assert runs or not need_runs, ('no node-PADM run', run.stdout)
    return runs, run.stdout


def subsolves(log):
    out = []
    for block, rest in SUB_RE.findall(log):
        d = dict(kv.split('=', 1) for kv in rest.split())
        r = {k: (v if k == 'inst' else float(v)) for k, v in d.items()}
        r['block'] = block
        out.append(r)
    return out


def clamp_step(s):
    # One iteration's work, its whole INVERT work and a rebuild's scans: the
    # full PRICE of computeDual (every entry and column) and computePrimal,
    # twice for the rebuild after the interrupt.  The iteration is the
    # larger of the solve's mean and the largest step the interrupt
    # callback saw: the simplex's per-iteration work is lumpy, so the last
    # step before the interrupt can exceed the mean.  An engine-answered solve stops at the
    # first iteration that starts with its limit spent (Request::workLimit),
    # so its last iteration can pass the clamp by its own charge: the
    # largest one-iteration charge the engine measured (engine_max_step).
    step = (s['update'] + SCAN_WEIGHT * s['scan'] + s.get('engine', 0.0)) / s['it']
    step = max(step, s.get('cb_max_step', 0.0), s.get('engine_max_step', 0.0))
    return (s['build'] + step
            + SCAN_WEIGHT * 2 * (s['nz'] + s['m'] + s['n']))


def presolve_step(subs):
    # the largest LP presolve + postsolve charge of one block solve
    # (on a routed block the reduction in front of a cold solve is the
    # engine's charge of a solve stopped before its first iteration: the
    # reduction is not interrupted by the clamp and is booked whole)
    return max([PRESOLVE_WEIGHT * s['presolve'] + POSTSOLVE_WEIGHT * s['postsolve']
                + (s.get('engine', 0.0) if s['it'] == 0 else 0.0)
                for s in subs] + [0.0])


def close(a, b, rel=1e-9, abs_=1e-6):
    return abs(a - b) <= max(abs_, rel * max(abs(a), abs(b)))


# The cases that read the built-in simplex's own counters (INVERT- and
# pricing-dominated solves, its run clock) pin the block LPs to the
# standard backend over the built-in simplex (with beers-lp the standard
# backend's solver object answers by the engine, whose work enters the
# update term alone); the budget, root and load cases run with the default
# options, the block LPs on the node-LP engine.
STANDARD_CLOCK = ['-o', 'bilevel_simplex_solver=highs']


def check_measure(subs, label, per_solve_iterations=False, standard_clock=False):
    """The one-measure contract on every traced block solve."""
    assert subs, (label, 'no traced PADM block solve')
    last_total = {}
    per_inst_its = {}
    for s in subs:
        factor = s['update'] + s['build']
        # `engine`: the node-LP engine's charge on a routed block (the
        # trace derives it as the work the standard solver's counters do
        # not account for, so the sum is exact; it must not be negative,
        # and it is 0 on a block the standard backend solves alone)
        engine = s.get('engine', 0.0)
        charged = (factor + SCAN_WEIGHT * s['scan']
                   + PRESOLVE_WEIGHT * s['presolve']
                   + POSTSOLVE_WEIGHT * s['postsolve'] + engine)
        assert close(s['work'], charged), (label, 'work is not factor + scan + presolve + postsolve work + engine charge', s)
        assert engine >= -1e-6 * max(1.0, s['work']), (label, 'negative engine charge', s)
        assert not standard_clock or close(engine, 0.0, abs_=1e-6 * max(1.0, s['work'])), \
            (label, 'engine charge on a block of the standard backend', s)
        if s['cb_it'] >= 0:
            # the callback's last reading is this solve's measure, at most
            # one iteration (or the final refactorization) short
            assert s['cb_it'] <= s['it'] <= s['cb_it'] + 1, (label, 'iterations', s)
            assert s['cb_work'] <= s['work'] * (1 + 1e-12) + 1e-6, (label, 'cb work', s)
            assert s['cb_max_step'] >= 0, (label, 'cb max step', s)
        if s['clamp'] > 0 and s['status'] == K_INTERRUPT and s['it'] > 0:
            # stopped by the clamp: overshoot of at most the last iteration
            # plus a rebuild (bounded generously by the solve's mean
            # iteration, its whole build work and two full PRICE passes)
            step = clamp_step(s)
            assert s['work'] <= s['clamp'] + step + 1e-6, (label, 'clamp overshoot', s)
            # tight part: the reading before the interrupting one was at
            # most the clamp, so the interrupting reading exceeds it by at
            # most the largest single-callback increment
            if s['cb_it'] >= 0:
                assert s['cb_work'] <= s['clamp'] + s['cb_max_step'] + 1e-6, \
                    (label, 'callback overshoot above one step', s)
        prev = last_total.get(s['inst'])
        if prev is not None and s['total'] + 1e-6 >= prev:
            # same live instance: synthetic_ticks() grew by exactly the
            # charged work (an untraced MIP 1st block solve in between adds
            # its factor work, so allow growth, never a shortfall)
            assert s['total'] - prev >= s['work'] * (1 - 1e-9) - 1e-6, \
                (label, 'charged work missing from synthetic_ticks', prev, s)
        else:
            assert s['total'] >= s['work'] * (1 - 1e-9) - 1e-6, (label, s)
        last_total[s['inst']] = s['total']
        per_inst_its.setdefault((s['inst'], s['block']), []).append(s['it'])
    # per-solve iteration counts on a persistent model: a cumulative counter
    # would never decrease
    assert not per_solve_iterations or any(any(b < a for a, b in zip(v, v[1:]))
               for v in per_inst_its.values() if len(v) > 1), \
        (label, 'iteration counts look cumulative', per_inst_its)


# Node PADM at every published node from the start (freq=EVERY_NODE), so
# that 300 nodes see enough node runs (the default cadence first fires after
# ~400 nodes here).
TRACE_ENV = {'BEERS_PADM_SUBSOLVE_TRACE': '1'}


def measure_mode():
    # OR10x500-0.50_6.dat-0: its root and node PADM runs include
    # INVERT-dominated block solves (on neos-1337307_0_100 the only one was
    # in the alternate-seed pass, which needs an appended aggregated row).
    inst = instance.parent.parent / 'benchmark-interdiction' / 'OR10x500-0.50_6.dat-0'
    # a policy rate 10x below the default: the ledger's tree account (q W
    # plus the root's spend up to O, in effort seconds) then admits node
    # runs within the 300 nodes; the measure itself is in ticks
    _, log = solve(dict(TRACE_ENV, BEERS_TICKS_PER_SEC='2.1e7'),
                   STANDARD_CLOCK, 300, 60, inst=inst, freq=EVERY_NODE)
    subs = subsolves(log)
    check_measure(subs, 'default', per_solve_iterations=True, standard_clock=True)
    inv = [s for s in subs if s['build'] > s['update']]
    assert inv, ('no INVERT-dominated block solve', subs)
    print('PADM measure: %d solves, %d INVERT-dominated' % (len(subs), len(inv)))


def factor(s):
    # everything but the scan term: factor work plus the LP presolve and
    # postsolve
    return (s['update'] + s['build'] + PRESOLVE_WEIGHT * s['presolve']
            + POSTSOLVE_WEIGHT * s['postsolve'])


def scan_mode():
    wide = instance.parent / 'mod010-0.500000'
    rate = 1e8
    trace = dict(TRACE_ENV, BEERS_TICKS_PER_SEC=str(int(rate)))
    # the root PADM's solves are the case; node runs are not needed
    _, log = solve(trace, STANDARD_CLOCK, 300, 60, inst=wide, need_runs=False,
                   freq=EVERY_NODE)
    subs = subsolves(log)
    check_measure(subs, 'scan', standard_clock=True)
    priced = [s for s in subs if s['it'] > 0 and SCAN_WEIGHT * s['scan'] > factor(s)]
    assert priced, ('no pricing-dominated block solve', subs)
    # Root PADM: the 2nd block first, then the 1st block under the probe
    # clamp (the probe's remainder).  Neither binds at this rate.
    r2, r1 = subs[0], subs[1]
    assert r2['block'] == '2nd' and r1['block'] == '1st', subs[:2]
    assert r2['status'] != K_INTERRUPT and r1['status'] != K_INTERRUPT, subs[:2]
    assert r1['clamp'] > 0 and r1['scan'] > 0, r1
    probe = r1['clamp'] + r2['work']
    # The probe is linear in the rate, not proportional to it: PADM's cap
    # is what the heuristic ledger's account has left, O + q W less the
    # engines' spend before it, in effort seconds, so its tick count is
    # O x rate plus a rate-independent part (the work before it is
    # rate-independent in ticks).  Fit the line on a second rate.
    rate2 = rate / 2
    _, log = solve(dict(trace, BEERS_TICKS_PER_SEC=str(int(rate2))),
                   STANDARD_CLOCK, 1, 60, inst=wide, need_runs=False,
                   freq=EVERY_NODE)
    cal = subsolves(log)
    assert len(cal) >= 2 and close(cal[0]['work'], r2['work']) \
        and cal[0]['status'] != K_INTERRUPT, (cal[:2], r2)
    probe2 = cal[1]['clamp'] + cal[0]['work']
    slope = (probe - probe2) / (rate - rate2)
    assert slope > 0, (probe, probe2)
    # Control: put the 1st block's clamp midway between its factor work and
    # its full work.
    target = r2['work'] + 0.5 * (factor(r1) + r1['work'])
    ctl_rate = rate2 + (target - probe2) / slope
    _, log = solve(dict(trace, BEERS_TICKS_PER_SEC=str(int(ctl_rate))),
                   STANDARD_CLOCK, 1, 60, inst=wide, need_runs=False,
                   freq=EVERY_NODE)
    ctl = subsolves(log)
    check_measure(ctl, 'scan control', standard_clock=True)
    c2, c1 = ctl[0], ctl[1]
    assert c2['block'] == '2nd' and c1['block'] == '1st', ctl[:2]
    assert close(c2['work'], r2['work']) and c2['it'] == r2['it'], (c2, r2)
    # the factor-only measure would have let the whole solve finish ...
    assert c1['clamp'] > factor(r1), ('clamp not above the factor work', c1, r1)
    # ... the scan term stopped it, within one iteration of the clamp
    assert c1['status'] == K_INTERRUPT and c1['it'] < r1['it'], (c1, r1)
    assert c1['clamp'] <= c1['work'] <= c1['clamp'] + clamp_step(c1) + 1e-6, \
        ('overshoot', c1)
    print('PADM scan work: %d solves, %d pricing-dominated; control rate %.4g '
          'stopped the 1st block at %d of %d iterations (work %.6g, clamp %.6g, '
          'factor-only full solve %.6g)' % (len(subs), len(priced), ctl_rate,
          c1['it'], r1['it'], c1['work'], c1['clamp'], factor(r1)))


# Wall mode, incumbent case.  The completion finds the incumbent (on the
# no-point account); the root engines that would charge the point account
# in wall seconds -- root PADM, the rounding polish and CLNS -- are off, so
# that account's root spend is exactly 0 and its tree allowance is q W.
WALL_INC_ARGS = ['-o', 'bilevel_padm_root=off', '-o', 'bilevel_rounding=off',
                 '-o', 'bilevel_clns=off']
# The policy rate of the incumbent case.  The root's work outside the
# complementarity probe on neos-1337307_0_100 is 3.64e8 ticks in every run
# (root LP, lambda clean-up, SD root block; measured idle and with 3, 6 and
# 12 busy loops on three CPUs), and the probe only
# adds to W.  At 1e7 ticks per effort-second q W at the first node is
# therefore at least 0.05 x 36.4 = 1.82 effort-s, above PADM's floor of 1
# however little the probe did.  At the default 2.1e8 it was 0.09 plus the
# probe's share: node PADM was admitted only once the tree's work and an
# idle machine's probe added up to W = 20 effort-s, which a loaded or slower
# machine missed within 200 nodes (a CI run whose tree reaches that W
# later).  The rate is what carries the case: with these options at
# the default rate only one node run is admitted, on an idle machine.
# What else the rate changes, which no assertion depends on: the root
# lambda overlay fires at the first root LP (its gate, an LP of >= 4
# effort-s, RootPrimal.cpp), and the node runs' wall budgets, a share of W,
# grow with it (the first node block solve's limit 9.2 s instead of 1.0 s
# on an idle machine), so they never bind.
WALL_RATE = '1e7'
# Wall mode, root case: the default options but the rounding polish, and
# PADM's progress probe off.  The polish runs before root PADM and charges
# the point account in wall seconds: under 12 busy loops on three CPUs it
# spent 1.26 s, which left root PADM a cap of 1.5 s, and its first 1st-block
# solve stopped on that limit with no repeated solve.  Without it root PADM
# starts with what that account has at the root, O + q W >= 5 effort-s (the
# completion charges the no-point account).  The progress probe would give
# the first alternation 0.4 of that cap in wall seconds; without it the
# first alternation (0.4 s idle, 1.8 s under 12 busy loops) has the whole
# cap.
WALL_ROOT_ARGS = ['-o', 'bilevel_rounding=off']
WALL_ROOT_ENV = {'BEERS_PADM_PROBE': '0'}
# the heuristics report's ledger line: nothing spent on the point account
# at the end of the root
P_ROOT_SPENT_RE = re.compile(r'ledger at the end of the root: P \S+ / spent 0\.000000,')
# ... and nothing on the no-point account (the no-incumbent case has no root
# heuristics: its tree allowance is then at least O = 5 at every node)
N_ROOT_SPENT_RE = re.compile(r'ledger at the end of the root: P \S+ / spent \S+, '
                             r'N \S+ / spent 0\.000000;')


def time_limit_set_ok(s):
    """An LP block's host solve (STANDARD_CLOCK): its time limit as set on its
    persistent solver object (time_limit_set) is its own limit offset by the
    run clock its earlier solves accumulated (run_time0), less the call's time
    before the set-up, which is part of the solve's wall: run_time0 +
    time_limit - wall <= time_limit_set <= run_time0 + time_limit.  The fields
    print with %.17g (exact doubles), so the tolerance covers only the sum's
    rounding.  A bare limit (no offset) falls below the lower bound wherever
    run_time0 > wall."""
    expect = s['run_time0'] + s['time_limit']
    if expect == float('inf'):
        # no limit: none is set on the solver object
        return s['time_limit_set'] == float('inf')
    tol = 1e-9 * max(1.0, abs(expect))
    return expect - s['wall'] - tol <= s['time_limit_set'] <= expect + tol


def wall_mode():
    env = {'BEERS_DETERMINISTIC': '0', 'BEERS_PADM_SUBSOLVE_TRACE': '1'}
    for label, freq, args, rate in (
            ('root', None, WALL_ROOT_ARGS, None),
            ('incumbent', EVERY_NODE, WALL_INC_ARGS, WALL_RATE),
            ('no incumbent', EVERY_NODE, NO_INC_ARGS, None)):
        run_env = dict(env, BEERS_TICKS_PER_SEC=rate) if rate else dict(env)
        if label == 'root':
            run_env.update(WALL_ROOT_ENV)
        runs, log = solve(run_env, args + STANDARD_CLOCK, 200, 60, freq=freq,
                          need_runs=label != 'root')
        subs = subsolves(log)
        check_measure(subs, 'wall ' + label, standard_clock=True)
        for r in runs:
            assert r['factor'] == 0.0 and r['budget'] == 0.0, (label, r)
        if label == 'root':
            # root PADM ran in wall mode: no tick limit, no clamp, and its
            # block solves (those traced before its last summary line) are
            # there to be judged below
            roots = ROOT_RE.findall(log)
            assert roots, (label, 'no root PADM run', log)
            for *_, tick_limit, clamp in roots:
                assert float(tick_limit) == 0.0 and float(clamp) == 0.0, (label, roots)
            root_subs = subsolves(log[:log.rindex('[padm-root-dbg]')])
            assert any(s['run_time0'] > 0 for s in root_subs), \
                (label, 'no repeated root PADM block solve', root_subs)
        elif rate:
            # the point account with the completion's incumbent
            assert all(r['inc'] for r in runs), (label, runs)
            assert P_ROOT_SPENT_RE.search(log), (label, 'point account spent at the root', log)
        else:
            # the no-point account (its tree floor O = 5, the root spending
            # none of it) before any point
            assert not runs[0]['inc'], (label, runs)
            assert N_ROOT_SPENT_RE.search(log), (label, 'no-point account spent at the root', log)
        for s in subs:
            assert s['clamp'] == 0, (label, 'tick clamp in wall mode', s)
            assert s['time_limit'] > 0, (label, s)
            assert time_limit_set_ok(s), \
                (label, 'LP block time limit is not run_time0 + time_limit: '
                 'set %.17g, run_time0 %.17g, time_limit %.17g, wall %.17g'
                 % (s['time_limit_set'], s['run_time0'], s['time_limit'],
                    s['wall']), s)
            if s['status'] == K_TIME_LIMIT:
                assert s['wall'] >= 0.9 * s['time_limit'], \
                    (label, 'stopped before its own wall limit', s)
        assert any(s['run_time0'] > 0 for s in subs), (label, 'no repeated solve')
        # a solve whose run clock exceeds its wall tells the offset apart
        assert any(s['run_time0'] > s['wall'] for s in subs), \
            (label, 'no solve with run_time0 > wall to check the offset on')
        print('PADM wall mode (%s): %d node runs, %d block solves%s'
              % (label, len(runs), len(subs),
                 ', %d of root PADM' % len(root_subs) if label == 'root' else ''))


ROOT_RE = re.compile(r'^\[padm-root-dbg\] iters=(\d+) .*? exit=(.+?) limit=(\w+) '
                     r'ticks_used=(\S+) tick_limit=(\S+) clamp=(\S+)x ', re.M)
ALT_WARM_RE = re.compile(r'^\[padm-alt-warm\] installed=(\d)$', re.M)
# a heuristics-table row with an objective (the count table below it lists
# the same row with an integer count)
ALT_ROW_RE = re.compile(r'^\s+\*?\s*PADM \(alt\)\s+(-?[0-9]+\.[0-9]+(?:e[+-]?[0-9]+)?)\s', re.M)


def root_runs(env, args=(), standard_clock=None, inst=None, seed='1'):
    _, log = solve(env, ['--seed', seed] + list(args), 1, 120, inst=inst,
                   need_runs=False)
    subs = subsolves(log)
    check_measure(subs, 'root',
                  standard_clock=bool(args) if standard_clock is None else standard_clock)
    runs = [dict(iters=int(i), exit=ex, limit=lim, used=float(u), budget=float(b),
                 factor=float(c)) for i, ex, lim, u, b, c in ROOT_RE.findall(log)]
    assert runs, ('no root PADM run', log)
    for r in runs:
        assert r['factor'] == 1.0 and r['budget'] > 0, ('root run not clamped', r)
        assert root_overshoot_ok(r, subs), ('root run over budget', r)
    return runs, log


def own_step(s):
    # what one block solve may book past its clamp: one iteration and a
    # rebuild (clamp_step), or for a solve stopped before its first
    # iteration its build and two full PRICE passes; plus its LP presolve
    # and postsolve, which stop at their next limit check past the clamp
    # but book their fixed part (one sweep of the matrix, 4 per row and
    # column) whole
    base = (clamp_step(s) if s['it'] > 0 else
            s['build'] + SCAN_WEIGHT * 2 * (s['nz'] + s['m'] + s['n']))
    # (routed block: the reduction's charge of a solve stopped before its
    # first iteration, see presolve_step)
    return (base + PRESOLVE_WEIGHT * s['presolve']
            + POSTSOLVE_WEIGHT * s['postsolve']
            + (s.get('engine', 0.0) if s['it'] == 0 else 0.0))


def root_overshoot_ok(r, subs):
    # A root run's work above its tick limit is its last block solve's work
    # above that solve's clamp (the remaining budget): some interrupted
    # traced solve must carry exactly this overshoot (up to the 6 digits
    # the [padm-root-dbg] line prints), within that solve's own step.
    tol = 1e-5 * max(r['used'], r['budget']) + 1e-6
    over = r['used'] - r['budget']
    if over <= tol:
        return True
    if r['limit'] != 'ticks':
        return False
    return any(s['clamp'] > 0 and s['status'] == K_INTERRUPT
               and abs(s['work'] - s['clamp'] - over) <= tol
               and over <= own_step(s) + tol for s in subs)


def root_mode():
    trace = {'BEERS_PADM_SUBSOLVE_TRACE': '1'}
    # The stall that ends a root run early is a property of the
    # alternation's trajectory on the instance with the standard backend's
    # vertices (with the engine's the same run stalls at a different
    # alternation): that case pins the block LPs to the standard backend.
    # On neos-1337307_0_100 seed 1 the root run without a point stalls.
    runs, log = root_runs(trace, STANDARD_CLOCK)
    stalled = [r for r in runs if r['exit'] == 'Max penalty param reached']
    assert stalled, ('no stalled root PADM run', runs)
    # the stall ends it, not its budget (the ledger's point account left,
    # 3.7 effort-s here: 22 % of it used)
    for r in stalled:
        assert r['limit'] == 'none' and r['used'] < 0.5 * r['budget'], \
            ('stall did not stop the run early', r)
    # The alternate seed needs an appended aggregated row (see the module
    # docstring): an instance where one is derived.
    alt = instance.parent.parent / 'benchmark-interdiction' / 'OR10x100-0.50_10.dat-50'
    runs, log = root_runs(trace, STANDARD_CLOCK, inst=alt, seed='3')
    assert ALT_ROW_RE.search(log), ('alternate-seed PADM found no point', log)
    assert ALT_WARM_RE.findall(log) == ['1'], log
    # Default options (the block LPs on the node-LP engine): within budget,
    # the alternate seed finds a point from the recorded warm state.
    runs, log = root_runs(trace, inst=alt, seed='3')
    assert ALT_ROW_RE.search(log), ('alternate-seed PADM found no point', log)
    # the alternate seed starts from the main run's record after its first
    # ADM iteration, not from the main run's end state
    warm = ALT_WARM_RE.findall(log)
    assert warm == ['1'], ('PADM (alt) did not install the warm-state record',
                           warm, log)
    print('root PADM within budget, stall stops early:', runs)
    # the progress probe (0.4 x the budget) would stop the first
    # alternation before the budget does: disarm it.  The completion runs
    # off: where its cold solve finds a point, the polish that follows spends
    # the tiny pool and the chain stops before PADM, so the case would test
    # nothing (the completion's vertex decides it).
    clamped, _ = root_runs(dict(trace, BEERS_TICKS_PER_SEC='1000000',
                                BEERS_PADM_PROBE='0'),
                           ['-o', 'bilevel_greedy=off'], standard_clock=False)
    assert any(r['limit'] == 'ticks' for r in clamped), ('clamp never bound', clamped)
    print('root PADM clamp at a tiny budget:', clamped)


def budget_mode():
    # With an incumbent (the default root heuristics find one): 1x the budget.
    # The completion runs off: where its cold solve finds the point, the
    # polish after it spends the tiny pool and no node PADM run follows (the
    # completion's vertex decides it); the incumbent then comes from the
    # rest of the chain.
    trace = {'BEERS_PADM_SUBSOLVE_TRACE': '1'}
    with_inc, log = solve(dict(trace, BEERS_TICKS_PER_SEC='1000000'),
                          ['-o', 'bilevel_greedy=off'], 200)
    subs = subsolves(log)
    check_measure(subs, 'budget, incumbent')
    # a block's LP presolve is booked whole past the clamp up to its next
    # limit check (its fixed sweep at least): one presolve of slack
    pre = presolve_step(subs)
    for r in with_inc:
        assert r['inc'] and r['budget'] > 0, with_inc
        assert r['used'] <= SLACK * r['budget'] + pre, ('incumbent run over budget', r, pre)
        assert r['factor'] == 1.0, with_inc
    # Without one: 1x too (the ledger's no-point account).
    no_inc, log = solve(dict(BEERS_TICKS_PER_SEC='1000000', **trace),
                        NO_INC_ARGS, 200, freq=EVERY_NODE)
    subs = subsolves(log)
    check_measure(subs, 'budget, no incumbent')
    pre = presolve_step(subs)
    first = [r for r in no_inc if not r['inc']]
    assert first, ('no node-PADM run without an incumbent', no_inc)
    for r in first:
        assert r['budget'] > 0, no_inc
        assert r['used'] <= SLACK * r['budget'] + pre, \
            ('no-incumbent run over budget', r, pre)
        assert r['factor'] == 1.0, no_inc
    print('node PADM within budget: incumbent', with_inc, 'no incumbent', first)


def burn(stop):
    while not stop.is_set():
        pass


def tree(log):
    nodes = re.search(r'^\s*Nodes\s+(\d+)', log, re.M)
    lpit = re.search(r'^\s*LP iterations\s+(\d+)', log, re.M)
    primal = re.search(r'^\s*Primal bound\s+(\S+)', log, re.M)
    assert nodes and lpit and primal, log
    return nodes.group(1), lpit.group(1), primal.group(1)


def fingerprint(runs):
    # every field but the work numbers, which carry the budget's
    # load-dependent digits (see the module docstring)
    return [(r['run'], r['inc'], r['factor'], r['hits'], r['iters'], r['limit'])
            for r in runs]


# A run that stopped on its budget did the budget's work, and the budget
# carries load-dependent digits (up to ~1e-3 relative on a development machine under
# load): compare its work as a multiple of its budget.  Any other run's work
# must agree outright.  A wall stop under load does a fraction of the idle
# run's work.
def work_agrees(a, b):
    if abs(a['used'] - b['used']) <= 1e-6 * max(a['used'], b['used']):
        return True
    return a['limit'] == 'ticks' and \
        abs(a['used'] / a['budget'] - b['used'] / b['budget']) <= 1e-3


def allowed_cpus():
    # the CPUs this process may run on (taskset, a cpuset), not every CPU of
    # the machine; macOS has no affinity call
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:
        return os.cpu_count() or 2


def load_mode():
    idle_runs, idle_log = solve({}, NO_INC_ARGS, 100, 60, freq=EVERY_NODE)
    stop = multiprocessing.Event()
    burners = [multiprocessing.Process(target=burn, args=(stop,), daemon=True)
               for _ in range(max(2, allowed_cpus()))]
    for b in burners:
        b.start()
    try:
        busy_runs, busy_log = solve({}, NO_INC_ARGS, 100, 60, freq=EVERY_NODE)
    finally:
        stop.set()
        for b in burners:
            b.join()
    print('idle', idle_runs)
    print('busy', busy_runs)
    assert fingerprint(idle_runs) == fingerprint(busy_runs), \
        ('node-PADM runs depend on machine load',
         fingerprint(idle_runs), fingerprint(busy_runs))
    for a, b in zip(idle_runs, busy_runs):
        assert work_agrees(a, b), ('node-PADM work depends on machine load', a, b)
    assert tree(idle_log) == tree(busy_log), (tree(idle_log), tree(busy_log))
    # No run ended on its wall cap.  On macOS arm64 the INVERT-heavy 1st
    # block appears in run 2 and the work clamp stops it from inside
    # (clamp_hits=1, limit=ticks; before: limit=wall and a load-dependent
    # run count).  On Linux x86-64 (CI) these 100 nodes give only cheap
    # runs that end on their own, so there the case is a plain
    # reproducibility check; beers_node_padm_work_budget covers the clamp.
    assert all(r['limit'] != 'wall' for r in idle_runs + busy_runs), \
        ('wall stop', idle_runs, busy_runs)
    print('node PADM load-independent:', fingerprint(idle_runs), tree(idle_log))


if __name__ == '__main__':
    # the burners are spawned processes (macOS): nothing may run on import
    mode, solver, instances = sys.argv[1:4]
    instance = pathlib.Path(instances) / 'benchmark-pure-integer' / 'neos-1337307_0_100'
    {'budget': budget_mode, 'load': load_mode, 'measure': measure_mode,
     'root': root_mode,
     'scan': scan_mode, 'wall': wall_mode}[mode]()
