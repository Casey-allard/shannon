"""Spectral / Boolean-bootstrap diagnostics (probe b) for sanity sets and record sets.
Usage: spec_probe.py  -> writes out/spec_probe.json"""
import sys, os, json, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from wa_common import graph_data, indicator, is_independent, spectral_diagnostics

HERE = os.path.dirname(os.path.abspath(__file__))
SEEDS = '/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds'
res = []


def run(label, gname, d, pts, require_is=True):
    G = graph_data(gname)
    ind = is_independent(pts, G, d) if d <= 7 else None
    g = indicator(pts, G['n'], d)
    out = spectral_diagnostics(g, G, d)
    out.update(label=label, graph=gname, d=d, independent=ind)
    res.append(out)
    keys = ['size', 'rate', 'energy', 'energy_pred', 'frac_Omega', 'frac_soft', 'frac_heavy',
            'meanLam_R', 'L_aa', 'Lheavy_aa', 'L_ab', 'L_bb', 'bootstrap_resid', 'aa_leak_R_l2']
    print(label, gname, d, 'IS' if ind else 'NOT-IS',
          ' '.join(f'{k}={out[k]:.4g}' for k in keys if k in out), flush=True)


# sanity sets
run('I5', 'C5', 2, [(t, 2 * t) for t in range(5)])
P3 = [x for x in itertools.product(range(7), repeat=3) if (x[0] + 2 * x[1] + 3 * x[2]) % 7 == 0]
run('P3', 'C7', 3, P3)
# diagonal of C7 x C7c is not a strong power of one graph; handled separately below
for gname in ('C7', 'C7c'):
    for d in (1, 2, 3):
        fn = os.path.join(HERE, 'out', f'maxis_{gname}_d{d}.json')
        if not os.path.exists(fn):
            continue
        J = json.load(open(fn))
        for j, o in enumerate(J['orbits'][:40]):
            run(f'maxis_orb{j}', gname, d, o['points'])
for d, fn in ((4, 'seed_d4_108.txt'), (5, 'seed_d5_367.txt'), (6, 'seed_d6_1109.txt'), (7, 'seed_d7_3686.txt')):
    pts = [list(map(int, l.split())) for l in open(os.path.join(SEEDS, fn)) if l.strip()]
    run(fn, 'C7', d, pts)
# product sets for scaling comparison
run('I3^4', 'C7', 4, list(itertools.product([0, 2, 4], repeat=4)))
run('I10^2', 'C7', 4, [a + b for a in [list(p) for p in json.load(open(os.path.join(HERE, 'out', 'maxis_C7_d2.json')))['orbits'][0]['points']]
                       for b in [list(p) for p in json.load(open(os.path.join(HERE, 'out', 'maxis_C7_d2.json')))['orbits'][0]['points']]])
json.dump(res, open(os.path.join(HERE, 'out', 'spec_probe.json'), 'w'), indent=1)
