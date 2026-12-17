import json, sys, statistics as st
from collections import Counter
recs = json.load(open(sys.argv[1]))
# (a) node runs ending with no alternation: where was the first block solve cut
stage = Counter(); slices = []; stw = Counter()
for r in recs:
    for run in r['runs']:
        e = run['end']
        if run['kind'] != 'node' or not e or e.get('gave_up') == 1 or e['iters'] != 0:
            continue
        s1 = next((s for s in run['solves'] if s['type'] == 'mip'), None)
        if not s1:
            stage['no MIP solve'] += 1; continue
        c = s1['census'] or {}
        if c.get('tree', 0) > 0: st_ = 'in the tree'
        elif c.get('rootsep', 0) > 0: st_ = 'in root separation'
        elif c.get('rootlp', 0) > 0: st_ = 'in the root LP'
        else: st_ = 'in presolve'
        stage[st_] += 1; stw[st_] += c.get('total', 0); slices.append(run['time_cap'])
print('node runs without a completed alternation, first MIP block solve cut:', dict(stage))
print('  slice effort-s median %.2f p75 %.2f p90 %.2f' % (st.median(slices), sorted(slices)[int(.75*len(slices))], sorted(slices)[int(.9*len(slices))]))
inst = Counter(r['inst'] for r in recs for run in r['runs'] if run['kind']=='node' and run['end'] and run['end'].get('iters',1)==0)
print('  instances:', len(inst), inst.most_common(12))
# cost of a completed first alternation in node runs that completed one
fa = []
for r in recs:
    for run in r['runs']:
        e = run['end']
        if run['kind']=='node' and e and e.get('iters',0) >= 1:
            s1 = next((s for s in run['solves'] if s['type']=='mip'), None)
            if s1: fa.append(s1['work'])
if fa: print('  first 1st-block solve effort in node runs that completed an alternation: n %d median %.2f p90 %.2f' % (len(fa), st.median(fa), sorted(fa)[int(.9*len(fa))]))
# (b) repeats: position in consecutive start-returning optimal 1st-block solves
pos = Counter(); posw = Counter()
for r in recs:
    for run in r['runs']:
        k = 0
        for s in run['solves']:
            if s['type'] != 'mip' or s['block'] != '1st': continue
            d = (s.get('x') or {}).get('dist_to_start', -1)
            if s['status'] == 7 and 0 <= d <= 1e-6:
                k += 1; key = min(k, 4)
                pos[key] += 1; posw[key] += (s.get('x') or {}).get('full_wall', s['wall'])
            else:
                k = 0
print('repeats by position in a run of repeats (1,2,3,4+):', [(p, pos[p], round(posw[p],1)) for p in sorted(pos)])
# (c) effort charged vs wall for MIP solves by kind
lim = [s for r in recs for run in r['runs'] for s in run['solves'] if s['type']=='mip' and (s['clamped']==1 or s['status'] in (13,14,17))]
print('limit-hit MIP solves: effort %.1f wall %.1f' % (sum(s['work'] for s in lim), sum((s.get('x') or {}).get('full_wall', s['wall']) for s in lim)))
# per-instance first presolve share
tot = Counter(); p0 = Counter(); wall = {r['inst']: r['wall'] for r in recs}
for r in recs:
    for run in r['runs']:
        for s in run['solves']:
            if s['type']=='mip': p0[r['inst']] += max(0,(s['census'] or {}).get('presolve0',0))
big = [(i, round(p0[i],1), round(100*p0[i]/wall[i],1)) for i in p0 if wall[i] and p0[i] > 0.02*wall[i]]
print('instances where ALL first presolves of MIP blocks exceed 2 % of wall:', len(big), sorted(big, key=lambda t:-t[2])[:15])
