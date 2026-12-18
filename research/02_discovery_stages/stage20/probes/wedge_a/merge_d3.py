"""Merge sampled orbit files maxis_G_d3_s*.json -> maxis_G_d3.json (dedupe canonical keys)."""
import json, glob, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for g in ('C7', 'C7c'):
    fs = sorted(glob.glob(os.path.join(HERE, 'out', f'maxis_{g}_d3_s*.json')))
    if not fs:
        continue
    orbs, meta = {}, None
    for f in fs:
        J = json.load(open(f))
        meta = J
        for o in J['orbits']:
            k = tuple(map(tuple, o['points']))
            orbs[k] = orbs.get(k, 0) + o['count']
    out = dict(graph=g, d=3, alpha=meta['alpha'], enumeration_complete=False,
               note='orbit representatives from randomized CP-SAT sampling (full enumeration infeasible <60s)',
               source_files=[os.path.basename(f) for f in fs], n_orbits=len(orbs),
               orbits=[dict(points=list(map(list, k)), count=c) for k, c in orbs.items()])
    json.dump(out, open(os.path.join(HERE, 'out', f'maxis_{g}_d3.json'), 'w'))
    print(g, 'orbits', len(orbs))
