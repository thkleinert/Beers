#!/usr/bin/env python3
"""Item 4 detail for the starved instances.  usage: agg4.py <json> inst..."""
import json
import statistics as st
import sys

recs = {r['inst']: r for r in json.load(open(sys.argv[1]))}


def first(run, typ, block):
    for s in run['solves']:
        if s['type'] == typ and s['block'] == block:
            return s
    return None


def phases(s):
    c = s.get('census') or {}
    p0 = max(0, c.get('presolve0', 0)); pr = max(0, c.get('presolve', 0) - p0)
    return (f"wall {c.get('total', s['wall']):.2f}: presolve {p0:.2f}+{pr:.2f} rootLP {c.get('rootlp', 0):.2f} "
            f"sep {c.get('rootsep', 0):.2f} tree {c.get('tree', 0):.2f} restarts {c.get('restarts', 0):.0f} "
            f"lpit {s['iters']} nodes {s['nodes']}")


for inst in sys.argv[2:]:
    r = recs.get(inst)
    if not r:
        print(inst, 'missing'); continue
    print(f'### {inst}: {r["status"]}, wall {r["wall"]}, primal {r["primal"]}, W {r["W"]}')
    print('  ', r.get('ledger', ''))
    nadm = sum(1 for a in r['admits'] if a['site'] == 'node' and a['admitted'])
    nref = sum(1 for a in r['admits'] if a['site'] == 'node' and not a['admitted'])
    print(f'  node admissions: admitted {nadm}, refused {nref}')
    lefts = [a['nleft'] if a['acct'] == 'N' else a['pleft'] for a in r['admits'] if a['site'] == 'node']
    if lefts:
        print(f'  node account left at admission: min {min(lefts):.2f} median {st.median(lefts):.2f} max {max(lefts):.2f}')
    for run in r['runs']:
        e = run['end'] or {}
        s1 = first(run, 'mip', '1st') or first(run, 'lp', '1st')
        s2 = first(run, 'lp', '2nd')
        alt = (s1['work'] if s1 else 0) + (s2['work'] if s2 else 0)
        nm = sum(1 for s in run['solves'] if s['type'] == 'mip')
        print(f"  {run['kind']:4s} {run['acct']} cap {run['time_cap']:.2f} used {e.get('effort', float('nan')):.2f} "
              f"iters {e.get('iters', -1):.0f} stop {e.get('stop', -1):.0f} found {e.get('found', -1):.0f} "
              f"solves {len(run['solves'])} (MIP {nm}); first 1st-block solve: "
              + (f"type {s1['type']} work {s1['work']:.2f} clamp {s1.get('clamp', 0):.2f} clamped {s1.get('clamped', '-')} status {s1['status']} "
                 + (phases(s1) if s1['type'] == 'mip' else '') if s1 else 'none')
              + (f"; first alternation work {alt:.2f}" if s2 else '; no 2nd-block solve'))
