#!/usr/bin/env python3
"""Phase 19: scan Q_C0 tangent lower bound on P3, known points, intervals and C0 intersection."""
import itertools
import json
import math
import os
import sys
import time
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(HERE, 'scripts'))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase18', 'pod_s_spectral',
                                                'w3_scan_rj_rfull', 'scripts')))
import seq_lib as S
OUT = os.path.join(HERE, 'outputs'); os.makedirs(OUT, exist_ok=True)
P = 7; U1 = S.U1
CH = None


def constraints(n):
    N = 7 ** n; pts = list(itertools.product(range(P), repeat=n)); B = [0, 1, 2, 5, 6]
    rows = [np.ones(N)]; b = [1.0]; seen = set()
    for xi in itertools.product(B, repeat=n):
        if all(z == 0 for z in xi): continue
        neg = tuple((-z) % P for z in xi)
        if xi in seen or neg in seen: continue
        seen.add(xi); seen.add(neg)
        ang = np.array([2 * math.pi * sum(xi[i] * x[i] for i in range(n)) / P for x in pts])
        rows.append(np.cos(ang)); b.append(0.0); rows.append(np.sin(ang)); b.append(0.0)
    return np.array(rows), np.array(b), pts


def rand_vertex(A, b, N, rng):
    res = linprog(rng.normal(size=N), A_eq=A, b_eq=b, bounds=[(0, None)] * N, method='highs')
    if not res.success: return None
    p = res.x; p[p < 1e-15] = 0; p /= p.sum(); return p


def Q(p, n, C0):
    r = S.evaluate(p, n)
    return 1.0 - math.log(C0) - r['Cfull'] / C0 - r['target'], r


def interval(C, target):
    A = 1.0 - target
    if A - math.log(C) - 1.0 < -1e-15:
        return None
    lo = 1e-12; hi = C
    for _ in range(100):
        mid = math.sqrt(lo * hi)
        if A - math.log(mid) - C / mid < 0: lo = mid
        else: hi = mid
    left = hi
    lo = C; hi = 1e8
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if A - math.log(mid) - C / mid < 0: hi = mid
        else: lo = mid
    return [left, lo]


def main():
    global CH
    out = {}
    with open(os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase8', 'pod_s_spectral',
                                           'w3_extreme_face', 'outputs', '01_face_sampling.json'))) as f:
        d8 = json.load(f)
    p1 = np.array(d8['n1']['best_p']); p2 = np.array(d8['n2']['best_p'])
    A3, b3, pts3 = constraints(3); N3 = 343
    H = np.zeros(N3)
    for i, x in enumerate(pts3):
        if (x[0] + 2 * x[1] + 3 * x[2]) % P == 0: H[i] = 1.0 / 49.0
    rH = S.evaluate(H, 3); CH = rH['Cfull']
    known = {'H': (H, 3), 'p1': (p1, 1), 'p2': (p2, 2),
             'p1cub': (np.einsum('i,j,k->ijk', p1, p1, p1).ravel(), 3),
             'p1xp2': (np.kron(p1, p2), 3), 'uniform3': (np.ones(N3) / N3, 3)}
    out['C0_H'] = CH
    out['known'] = {}
    L = 0.0; R = 1e9
    for name, (p, n) in known.items():
        C0val, r = Q(p, n, CH)
        iv = interval(r['Cfull'], r['target'])
        out['known'][name] = {'Cfull': r['Cfull'], 'target': r['target'], 'Rfull': r['Rfull'],
                              'Q_at_C0H': C0val, 'interval': iv,
                              'Q_at_1': 1 - r['Cfull'] - r['target']}
        if iv:
            L = max(L, iv[0]); R = min(R, iv[1])
    out['known_interval_intersection'] = [L, R]
    rng = np.random.default_rng(2026)
    verts = []
    for it in range(15):
        p = rand_vertex(A3, b3, N3, rng)
        if p is None: continue
        p2val = p
        r = S.evaluate(p, 3); iv = interval(r['Cfull'], r['target'])
        qv = 1 - math.log(CH) - r['Cfull'] / CH - r['target']
        verts.append({'RJ': r['RJ'], 'Rfull': r['Rfull'], 'Cfull': r['Cfull'], 'target': r['target'],
                      'Q_C0H': qv, 'interval': iv,
                      'support': int(np.sum(p > 1e-10)),
                      'N_Qneg_C0H': int(qv < 0)})
        if iv:
            L = max(L, iv[0]); R = min(R, iv[1])
    out['vertices'] = verts
    out['vertices_summary'] = {'count': len(verts), 'min_Q_C0H': min(v['Q_C0H'] for v in verts),
                               'any_Q_negative_C0H': any(v['Q_C0H'] < 0 for v in verts),
                               'interval_intersection_after_vertices': [L, R]}
    # random mixtures
    allpts = [H] + [rand_vertex(A3, b3, N3, rng) for _ in range(0)]  # vertices not stored vectors; regenerate pool below
    # We didn't save vertex vectors above; regenerate 15 pool for mixtures (reproducible same rng state not needed)
    pool = [H, known['p1cub'][0], known['p1xp2'][0], known['uniform3'][0]]
    for _ in range(15):
        p = rand_vertex(A3, b3, N3, rng)
        if p is not None: pool.append(p)
    mix = []
    for it in range(60):
        k = int(rng.integers(2, 6)); idx = rng.choice(len(pool), size=k, replace=False)
        lam = rng.dirichlet(np.ones(k)); pm = sum(float(l) * pool[int(j)] for l, j in zip(lam, idx))
        r = S.evaluate(pm, 3); iv = interval(r['Cfull'], r['target'])
        qv = 1 - math.log(CH) - r['Cfull'] / CH - r['target']
        mix.append({'RJ': r['RJ'], 'Rfull': r['Rfull'], 'Cfull': r['Cfull'], 'target': r['target'],
                    'Q_C0H': qv, 'interval': iv, 'support': int(np.sum(pm > 1e-10))})
        if iv:
            L = max(L, iv[0]); R = min(R, iv[1])
    out['mixtures'] = mix
    out['mixtures_summary'] = {'count': len(mix), 'min_Q_C0H': min(v['Q_C0H'] for v in mix),
                               'any_Q_negative_C0H': any(v['Q_C0H'] < 0 for v in mix),
                               'interval_intersection_after_all': [L, R]}
    # H coset lines at C0H
    cos = []
    for g in [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)]:
        pg = np.zeros(N3)
        for i, x in enumerate(pts3):
            if ((x[0] - g[0]) + 2 * (x[1] - g[1]) + 3 * (x[2] - g[2])) % P == 0:
                pg[i] = 1.0 / 49.0
        vals = []
        for t in [0.0, 0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0]:
            pm = (1 - t) * H + t * pg; r = S.evaluate(pm, 3)
            vals.append((t, 1 - math.log(CH) - r['Cfull'] / CH - r['target']))
        cos.append({'g': list(g), 'vals_Q_C0H': vals, 'min': min(v for _, v in vals)})
    out['coset_lines'] = cos
    with open(os.path.join(OUT, '01_qc0_scan.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print('C0_H', CH, 'known intersection', out['known_interval_intersection'])
    print('vertices min Q', out['vertices_summary'])
    print('mixtures min Q', out['mixtures_summary'])
    print('coset min', min(c['min'] for c in cos))


if __name__ == '__main__':
    main()
