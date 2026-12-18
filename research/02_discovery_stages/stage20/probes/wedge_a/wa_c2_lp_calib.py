"""Calibration runs of the Case-III LP (wa_c2_lp.py): free LP, F_0 (one vertex), F_1 (one 16-slice)."""
import sys, os, json, itertools, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wa_c2_lp import lp_certificate, slice_to_ids, slice_zeros, vid

SEEDS = '/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds'
HERE = os.path.dirname(os.path.abspath(__file__))
out = []
out_sets = []


def rep(lab, r):
    r = dict(r); r['label'] = lab
    out.append(r)
    print(lab, {k: r[k] for k in ('status', 'lp', 'cert_bound', 'cert_bound_frac', 'cert_lt_112', 'secs') if k in r}, flush=True)


rep('free_band32', lp_certificate([], [], want_cert=True))
rep('F0_x0=1', lp_certificate([0], [], want_cert=True))
# 16-slices of the 108 seed (all axes)
P = [tuple(map(int, l.split())) for l in open(os.path.join(SEEDS, 'seed_d4_108.txt')) if l.strip()]
cnt = 0
for ax in range(4):
    for t in range(7):
        S = [p[:ax] + p[ax + 1:] for p in P if p[ax] == t]
        if len(S) == 16 and cnt < 6:
            cnt += 1
            out_sets.append(dict(label=f'F1_108_ax{ax}_t{t}', slice3d=S, embedded_axis=0, embedded_t=0))
            rep(f'F1_108_ax{ax}_t{t}', lp_certificate(slice_to_ids(S), slice_zeros(S)))
json.dump(dict(note='rows indexed as in wa_c2_lp.build_rows(band=32); y_support = (row, num/den); fixed: x=1 on slice3d embedded at x0=0, x=0 on rest of plane x0=0', slices=out_sets, results=out), open(os.path.join(HERE, 'out', 'c2_lp_calibration.json'), 'w'))
