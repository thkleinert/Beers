#!/usr/bin/env python3
"""Parse the #461 second block-solve census logs.

usage: census2.py <outdir-with-logs> [--json out.json]
Prints per-instance records as JSON lines (one per log) to stdout when --json
is given, else nothing; the aggregation lives in agg2.py.
"""
import json
import math
import os
import re
import sys

TPS = 2.1e8
KV = re.compile(r'(\w+)=(\S+)')


def kv(line):
    return {k: v for k, v in KV.findall(line)}


def fnum(x):
    try:
        return float(x)
    except Exception:
        return float('nan')


def parse(path):
    inst = os.path.basename(path)[:-4]
    rec = dict(inst=inst, runs=[], outside=[], admits=[], status=None,
               wall=None, W=None, heur_effort=None, nodes=None, lpit=None,
               primal=None, ticks=None)
    cur = None
    pend_model = None
    pend_census = None
    pend_x = None
    with open(path, errors='replace') as f:
        lines = f.readlines()
    in_report = False
    for ln in lines:
        s = ln.strip()
        if s.startswith('[padm-admit]'):
            d = kv(s)
            rec['admits'].append(dict(site=d['site'], row=d['row'],
                                      point=int(d['point']), acct=d['acct'],
                                      admitted=int(d['admitted']),
                                      cap=fnum(d['cap']),
                                      pleft=fnum(d['pleft']),
                                      nleft=fnum(d['nleft']),
                                      W=fnum(d['W']), tree=int(d['tree'])))
            continue
        if s.startswith('[padm-run] start'):
            d = kv(s)
            adm = rec['admits'][-1] if rec['admits'] else None
            cur = dict(kind='root' if d['dbg'] != 'node' else 'node',
                       dbg=d['dbg'], mip_1st=int(d['mip_1st']),
                       time_cap=fnum(d['time_cap']),
                       point_cap=fnum(d['point_cap']),
                       acct=adm['acct'] if adm else '?',
                       admit_row=adm['row'] if adm else '?',
                       solves=[], rescued=0, end=None)
            continue
        if s.startswith('[padm-run] rescue'):
            if cur is not None:
                cur['rescued'] = 1
                cur['rescue_at'] = len(cur['solves'])
            continue
        if s.startswith('[padm-run] end'):
            d = kv(s)
            if cur is not None:
                cur['end'] = {k: fnum(v) if k not in ('limit',) else v
                              for k, v in d.items()}
                rec['runs'].append(cur)
            cur = None
            continue
        if s.startswith('[padm-mipmodel]'):
            pend_model = kv(s)
            continue
        if s.startswith('[mip-census]'):
            pend_census = {k: fnum(v) for k, v in kv(s).items()}
            continue
        if s.startswith('[padm-subsolve-x]'):
            pend_x = {k: fnum(v) for k, v in kv(s).items()}
            continue
        if s.startswith('[padm-subsolve]'):
            d = kv(s)
            sol = dict(type='mip', block=d['block'], status=int(d['status']),
                       wall=fnum(d['wall']), iters=int(d['iters']),
                       nodes=int(d['nodes']), work=fnum(d['work']) / TPS,
                       clamp=fnum(d['clamp']) / TPS,
                       clamped=int(d['clamped']),
                       model=pend_model, census=pend_census, x=pend_x)
            pend_model = pend_census = pend_x = None
            (cur['solves'] if cur is not None else rec['outside']).append(sol)
            continue
        if s.startswith('[padm-sub] '):
            parts = s.split()
            d = kv(s)
            sol = dict(type='lp', block=parts[1], status=int(d['status']),
                       wall=fnum(d['wall']), iters=fnum(d['it']),
                       work=fnum(d['work']) / TPS,
                       presolve=fnum(d['presolve']) / TPS,
                       cb_it=fnum(d.get('cb_it', '-1')))
            (cur['solves'] if cur is not None else rec['outside']).append(sol)
            continue
        if s.startswith('Solving report'):
            in_report = True
            continue
        if in_report:
            m = re.match(r'Status\s+(.*)$', s)
            if m and rec['status'] is None:
                rec['status'] = m.group(1)
            m = re.match(r'Timing\s+([0-9.]+)', s)
            if m and rec['wall'] is None:
                rec['wall'] = float(m.group(1))
            m = re.match(r'Primal bound\s+(\S+)', s)
            if m:
                rec['primal'] = m.group(1)
            m = re.match(r'Nodes\s+(\d+)', s)
            if m:
                rec['nodes'] = int(m.group(1))
            m = re.match(r'LP iterations\s+(\d+)', s)
            if m:
                rec['lpit'] = int(m.group(1))
            m = re.match(r'Synthetic ticks\s+(\d+)', s)
            if m:
                rec['ticks'] = int(m.group(1))
            m = re.match(r'Work\s+([0-9.]+) effort-s', s)
            if m:
                rec['W'] = float(m.group(1))
            m = re.match(r'Heuristics\s+(\d+) runs, ([0-9.]+) effort-s booked, ([0-9.]+) s wall', s)
            if m:
                rec['heur_effort'] = float(m.group(2))
                rec['heur_wall'] = float(m.group(3))
            m = re.match(r'(PADM \(nodes\)|PADM \(rescue\)|PADM)\s+(\d+)\s', s)
            if m:
                cols = s.split()
                rec.setdefault('rows', {})[m.group(1)] = cols
            if s.startswith('ledger at the end of the root'):
                rec['ledger'] = s
    if cur is not None:  # run cut by the time limit / crash
        cur['end'] = None
        rec['runs'].append(cur)
    return rec


def main():
    d = sys.argv[1]
    out = []
    for fn in sorted(os.listdir(d)):
        if fn.endswith('.log'):
            out.append(parse(os.path.join(d, fn)))
    json.dump(out, sys.stdout)


if __name__ == '__main__':
    main()
