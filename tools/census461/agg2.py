#!/usr/bin/env python3
"""Aggregate census2.py JSON into the #461 tables.  usage: agg2.py <json> [inst ...]"""
import json
import math
import re
import statistics as st
import sys
from collections import defaultdict, Counter

recs = json.load(open(sys.argv[1]))
only = set(sys.argv[2:])
if only:
    recs = [r for r in recs if r['inst'] in only]


def fam(i):
    for p in ('co-100', 'cvs16r128', 'comp21', '2AP05', 'interKP', 'xuLarge',
              'bmilplib', 'general', 'rndgraph', 'tree-', 'satellites',
              'mushroom', 'nursesched', 'neos', 'mine', 'exp', 'interdiction'):
        if i.startswith(p):
            return p.rstrip('-')
    return 'other'


def is_limit(s):
    return s['type'] == 'mip' and (s['clamped'] == 1 or s['status'] in (13, 14, 17))


def mip_total(s):
    x = s.get('x') or {}
    return x.get('full_wall', s['wall'])


def blk_wall(s):
    return mip_total(s) if s['type'] == 'mip' else s['wall']


def all_solves(r):
    for run in r['runs']:
        for s in run['solves']:
            yield run, s
    for s in r['outside']:
        yield None, s


def solved(r):
    return bool(r["status"]) and (r["status"].startswith("Optimal") or r["status"].startswith("Infeasible"))


def pct(a, b):
    return 100.0 * a / b if b > 0 else float('nan')


def f1(x):
    return '-' if x is None or (isinstance(x, float) and math.isnan(x)) else f'{x:.1f}'


def f0(x):
    return '-' if x is None or (isinstance(x, float) and math.isnan(x)) else f'{x:.0f}'


# ---------------------------------------------------------------- Table 1
print('## T1 share of run wall and effort in PADM block solves')
print('| Family | inst | solved | wall s | block s | block % | root / node block s | MIP / LP block s | MIP solves | LP solves | block effort-s | run effort-s | effort % |')
print('|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|')
groups = defaultdict(list)
def bw(r):
    return sum(blk_wall(s) for run, s in all_solves(r))
for r in recs:
    g = fam(r['inst'])
    if g == 'other' and bw(r) >= 10.0:
        g = r['inst']
    groups[g].append(r)
rows = []
for g, rs in list(groups.items()) + [('all', recs)]:
    wall = sum(r['wall'] or 0 for r in rs)
    b = broot = bnode = bmip = blp = eff = 0.0
    nm = nl = 0
    for r in rs:
        for run, s in all_solves(r):
            w = blk_wall(s)
            b += w
            if run is None or run['kind'] == 'root':
                broot += w
            else:
                bnode += w
            if s['type'] == 'mip':
                bmip += w; nm += 1
            else:
                blp += w; nl += 1
            eff += s['work']
    reff = sum((r['W'] or 0) + (r['heur_effort'] or 0) for r in rs)
    rows.append((g, len(rs), sum(map(solved, rs)), wall, b, pct(b, wall), broot, bnode, bmip, blp, nm, nl, eff, reff, pct(eff, reff)))
rows.sort(key=lambda t: (t[0] == 'all', -t[4]))
for t in rows:
    if t[0] != 'all' and t[4] < 1.0 and t[10] == 0:
        continue
    print(f'| {t[0]} | {t[1]} | {t[2]} | {f0(t[3])} | {f1(t[4])} | {f1(t[5])} | {f1(t[6])} / {f1(t[7])} | {f1(t[8])} / {f1(t[9])} | {t[10]} | {t[11]} | {f1(t[12])} | {f0(t[13])} | {f1(t[14])} |')
print('(families with < 1 s of block time and no MIP block solve folded into all)')

lpw = sum(s['wall'] for r in recs for run, s in all_solves(r) if s['type'] == 'lp')
lpe = sum(s['work'] for r in recs for run, s in all_solves(r) if s['type'] == 'lp')
lpp = sum(s['presolve'] for r in recs for run, s in all_solves(r) if s['type'] == 'lp')
print(f'LP block solves: wall {lpw:.1f} s, work {lpe:.1f} effort-s, of it LP presolve {lpp:.1f} effort-s ({pct(lpp, lpe):.0f} %)')
nout = sum(len(r['outside']) for r in recs)
print(f'block solves outside a PADM run: {nout}')
# ---------------------------------------------------------------- Table 2
print('\n## T2 inside MIP block solves')
kinds = defaultdict(lambda: Counter())
ph = Counter()
nmip = 0
for r in recs:
    for run, s in all_solves(r):
        if s['type'] != 'mip':
            continue
        c = s['census'] or {}
        nmip += 1
        tot = c.get('total', s['wall'])
        p0 = max(0.0, c.get('presolve0', 0.0))
        pr = max(0.0, c.get('presolve', 0.0) - p0)
        rl = c.get('rootlp', 0.0)
        rs_ = c.get('rootsep', 0.0)
        tr = c.get('tree', 0.0)
        comp = max(0.0, mip_total(s) - s['wall'])
        oth = tot - p0 - pr - rl - rs_ - tr
        if s['status'] == 7:
            k = 'optimal'
        elif s['status'] == 8:
            k = 'infeasible'
        elif is_limit(s):
            k = 'effort limit'
        else:
            k = f'other ({s["status"]})'
        start = (s.get('model') or {}).get('start') == '1'
        dist = (s.get('x') or {}).get('dist_to_start', -1)
        if k == 'optimal':
            k = 'optimal, ' + ('no start' if not start else ('returns its start' if dist == 0 else 'moved from its start'))
        if k == 'effort limit':
            k = 'effort limit, ' + ('no start' if not start else 'with a start')
        for kk in (k, 'all'):
            K = kinds[kk]
            K['n'] += 1; K['wall'] += mip_total(s); K['p0'] += p0; K['pr'] += pr
            K['rl'] += rl; K['rs'] += rs_; K['tr'] += tr; K['oth'] += oth; K['comp'] += comp
            K['restarts'] += c.get('restarts', 0); K['nodes'] += c.get('nodes', 0)
            K['work'] += s['work']
print('| Kind | solves | wall s | effort-s | first presolve % | restart presolve % | root LP % | root sep % | tree % | other % | start completion % | restarts/solve | nodes/solve |')
print('|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|')
for k in sorted(kinds, key=lambda k: (k == 'all', k)):
    K = kinds[k]; w = K['wall']
    print(f'| {k} | {K["n"]} | {f1(w)} | {f1(K["work"])} | {f0(pct(K["p0"], w))} | {f0(pct(K["pr"], w))} | {f0(pct(K["rl"], w))} | {f0(pct(K["rs"], w))} | {f0(pct(K["tr"], w))} | {f0(pct(K["oth"], w))} | {f0(pct(K["comp"], w))} | {K["restarts"]/K["n"]:.1f} | {K["nodes"]/K["n"]:.0f} |')

# limit-hit solves: gap at stop and last-half incumbent change
print('\n### MIP block solves stopped at the effort limit')
lim = []
for r in recs:
    for run, s in all_solves(r):
        if is_limit(s):
            lim.append((r['inst'], run['kind'] if run else 'outside', s))
bins = Counter(); binw = Counter(); lasthalf = Counter(); lasthalfw = Counter()
for inst, kind, s in lim:
    c = s['census'] or {}
    ub = c.get('ub', math.inf); lb = c.get('lb', -math.inf)
    if not (ub < 1e30):
        b = 'no point'
    else:
        gap = (ub - lb) / max(1.0, abs(ub)) if lb > -1e30 else math.inf
        b = ('<=1e-2' if gap <= 1e-2 else '1e-2..1e-1' if gap <= 1e-1 else '1e-1..1' if gap <= 1 else '>1')
    bins[b] += 1; binw[b] += mip_total(s)
    if b != 'no point':
        tot = c.get('total', s['wall']); tl = c.get('t_last', -1)
        lh = 'changed in last half' if tl > 0.5 * tot else 'unchanged in last half'
        lasthalf[(b, lh)] += 1; lasthalfw[(b, lh)] += mip_total(s)
tw = sum(mip_total(s) for r in recs for run, s in all_solves(r) if s['type'] == 'mip')
print(f'limit-hit solves {len(lim)}, wall {sum(binw.values()):.1f} s of {tw:.1f} s MIP block wall ({pct(sum(binw.values()), tw):.0f} %)')
print('| gap at the stop | solves | wall s | incumbent changed in the last half (solves / s) | unchanged (solves / s) |')
print('|---|---:|---:|---:|---:|')
for b in ('no point', '<=1e-2', '1e-2..1e-1', '1e-1..1', '>1'):
    if bins[b]:
        a = lasthalf[(b, 'changed in last half')]; aw = lasthalfw[(b, 'changed in last half')]
        u = lasthalf[(b, 'unchanged in last half')]; uw = lasthalfw[(b, 'unchanged in last half')]
        print(f'| {b} | {bins[b]} | {binw[b]:.1f} | {a} / {aw:.1f} | {u} / {uw:.1f} |')

print('\nGap stop on the limit-hit solves (wall after the gap first reached g):')
for k, g in ((0, '1e-1'), (1, '1e-2'), (2, '1e-3')):
    n = 0; sv = 0.0
    for inst, kind, s_ in lim:
        c = s_['census'] or {}
        t = c.get(f'g{k+1}', -1)
        if t is not None and t >= 0:
            n += 1; sv += max(0.0, c.get('total', s_['wall']) - t)
    print(f'  g={g}: {n} solves, {sv:.1f} s')
# gap stop on solves that end optimal
print('\n### Gap stop on solves that end optimal (stop at the first time the gap reaches g)')
print('| g | solves reaching g before the end | wall saved s | of which the returned point has the final objective (solves / s) | other objective (solves) |')
print('|---|---:|---:|---:|---:|')
opt = [s for r in recs for run, s in all_solves(r) if s['type'] == 'mip' and s['status'] == 7]
for k, g in ((0, '1e-1'), (1, '1e-2'), (2, '1e-3')):
    n = 0; saved = 0.0; same = 0; samew = 0.0; diff = 0
    for s in opt:
        c = s['census'] or {}
        t = c.get(f'g{k+1}', -1)
        if t is None or t < 0:
            continue
        tot = c.get('total', s['wall'])
        sv = max(0.0, tot - t)
        n += 1; saved += sv
        ubk = c.get(f'ub{k+1}'); ub = c.get('ub')
        if ubk is not None and ub is not None and abs(ubk - ub) <= 1e-9 * max(1.0, abs(ub)):
            same += 1; samew += sv
        else:
            diff += 1
    print(f'| {g} | {n} | {saved:.1f} | {same} / {samew:.1f} | {diff} |')
optw = sum(mip_total(s) for s in opt)
print(f'(optimal-ending MIP solves: {len(opt)}, {optw:.1f} s)')

# ---------------------------------------------------------------- Table 3
print('\n## T3 presolve reuse potential (MIP blocks)')
per_inst = []
tot_in_run = Counter(); tot_any = Counter()
for r in recs:
    seen_any = {}
    sav_run = 0.0; sav_run_cost = 0.0; sav_any = 0.0
    n_mip = 0; n_same_run = 0; n_same_run_cost = 0; n_same_any = 0
    p0_all = 0.0
    for run in r['runs'] + [dict(kind='outside', solves=r['outside'])]:
        seen_run = {}
        for s in run['solves']:
            if s['type'] != 'mip' or not s.get('model'):
                continue
            m = s['model']; c = s['census'] or {}
            p0 = max(0.0, c.get('presolve0', 0.0))
            p0_all += p0
            n_mip += 1
            key = (m['block'], m['hA'], m['hB'])
            full = key + (m['hR'],)
            if key in seen_run:
                n_same_run += 1; sav_run += p0
                if full in seen_run:
                    n_same_run_cost += 1; sav_run_cost += p0
            if key in seen_any:
                n_same_any += 1; sav_any += p0
            seen_run.setdefault(key, 1); seen_run.setdefault(full, 1)
            seen_any.setdefault(key, 1)
    if n_mip:
        per_inst.append(dict(inst=r['inst'], wall=r['wall'] or 0, n=n_mip, nrun=n_same_run,
                             nrunc=n_same_run_cost, nany=n_same_any, srun=sav_run,
                             sruncost=sav_run_cost, sany=sav_any, p0=p0_all))
W = sum(r['wall'] or 0 for r in recs)
print(f'instances with MIP block solves: {len(per_inst)}; MIP solves {sum(p["n"] for p in per_inst)}')
print('| reuse scope | solves that repeat the matrix and bounds of an earlier solve | first-presolve s they spend (upper bound on saving) | share of total run wall % | instances with saving > 2 % of their wall |')
print('|---|---:|---:|---:|---:|')
for lab, nk, sk in (('same PADM run, costs only (rows sides equal)', 'nrunc', 'sruncost'),
                    ('same PADM run, costs or row sides (objective cut)', 'nrun', 'srun'),
                    ('any earlier solve of the instance (persistent PADM instance)', 'nany', 'sany')):
    n = sum(p[nk] for p in per_inst); s = sum(p[sk] for p in per_inst)
    k = sum(1 for p in per_inst if p['wall'] > 0 and p[sk] > 0.02 * p['wall'])
    print(f'| {lab} | {n} | {s:.1f} | {pct(s, W):.2f} | {k} |')
print(f'(all first presolves of MIP block solves: {sum(p["p0"] for p in per_inst):.1f} s)')
print('top instances by saving (any earlier solve):')
for p in sorted(per_inst, key=lambda p: -p['sany'])[:12]:
    print(f'  {p["inst"]}: wall {p["wall"]:.0f}, MIP solves {p["n"]}, repeats run/any {p["nrun"]}/{p["nany"]}, saving run {p["srun"]:.1f} s ({pct(p["srun"], p["wall"]):.1f} %), any {p["sany"]:.1f} s ({pct(p["sany"], p["wall"]):.1f} %)')

# ---------------------------------------------------------------- Table 4
print('\n## T4 ledger interaction')
adm = Counter()
for r in recs:
    for a in r['admits']:
        adm[(a['site'], 'tree' if a['tree'] else 'root', a['acct'], a['admitted'])] += 1
print('| site | phase | account | admitted | refused at the floor |')
print('|---|---|---|---:|---:|')
for k in sorted(set((a, b, c) for a, b, c, d in adm)):
    print(f'| {k[0]} | {k[1]} | {k[2]} | {adm[k + (1,)]} | {adm[k + (0,)]} |')
STOP = {0: 'own end', 1: 'allowance (between solves)', 2: 'cap', 3: 'clamp (inside a block solve)', 4: 'probe', 5: 'deadline'}
runs = Counter(); granted = Counter(); used = Counter()
for r in recs:
    for run in r['runs']:
        e = run['end']
        if e is None:
            st_ = 'cut (no end line)'
        elif e.get('gave_up') == 1:
            st_ = 'gave up'
        else:
            st_ = STOP.get(int(e['stop']), str(e['stop']))
        k = (run['kind'], run['acct'], st_)
        runs[k] += 1
        if e is not None and run['time_cap'] < 1e30:
            granted[(run['kind'], run['acct'])] += run['time_cap']
            used[(run['kind'], run['acct'])] += e.get('effort', 0.0)
print('| run | account | end | runs |')
print('|---|---|---|---:|')
for k in sorted(runs):
    print(f'| {k[0]} | {k[1]} | {k[2]} | {runs[k]} |')
print('| run | account | granted effort-s | used effort-s |')
print('|---|---|---:|---:|')
for k in sorted(granted):
    print(f'| {k[0]} | {k[1]} | {granted[k]:.1f} | {used[k]:.1f} |')

# ---------------------------------------------------------------- Table 5
print('\n## T5 PADM runs: iterations, penalty updates, end')
cls = defaultdict(Counter); its = defaultdict(list); pup = defaultdict(list); fnd = Counter(); zero = Counter()
for r in recs:
    for run in r['runs']:
        e = run['end']
        k = (run['kind'], 'MIP 1st' if run['mip_1st'] else 'LP 1st')
        if e is None:
            c = 'cut (no end line)'
        elif e.get('gave_up') == 1:
            c = 'gave up'
        else:
            pre = int(e['pre']); stop = int(e['stop'])
            if stop == 4:
                c = 'progress probe'
            elif e['stalled'] == 1:
                c = 'stall rule'
            elif pre == 0:
                c = 'converged: point'
            elif pre in (1, 2) and e['rounds'] > 0:
                c = 'converged: cut closes the HPR'
            elif pre in (1, 2, 3):
                c = 'block infeasible'
            elif pre == 4:
                c = 'iteration cap'
            elif pre == 6:
                c = 'max penalty'
            elif pre == 5:
                c = 'effort cap: ' + STOP.get(stop, str(stop))
            elif pre == 7:
                c = 'numeric'
            else:
                c = f'pre {pre}'
            its[k].append(e['iters']); pup[k].append(e['pupd'])
            fnd[k] += int(e['found'] == 1)
            if e['iters'] == 0:
                zero[k] += 1
        cls[k][c] += 1
for k in sorted(cls):
    n = sum(cls[k].values())
    it = its[k]; pu = pup[k]
    print(f'### {k[0]} runs, {k[1]}: {n} runs; iterations mean {st.mean(it) if it else 0:.1f} median {st.median(it) if it else 0:.0f} max {max(it) if it else 0:.0f}; penalty updates mean {st.mean(pu) if pu else 0:.1f} median {st.median(pu) if pu else 0:.0f}; found a point {fnd[k]}; no alternation completed {zero[k]}')
    for c, v in cls[k].most_common():
        print(f'  {c}: {v} ({100*v/n:.0f} %)')
