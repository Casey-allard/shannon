#!/usr/bin/env python3
"""Phase 18: scan R_J and R_full on n3/n2 faces and summarize saved n6 RJ values."""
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
import seq_lib as S
OUT = os.path.join(HERE, 'outputs')
os.makedirs(OUT, exist_ok=True)
P = 7
PH17 = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase17', 'pod_s_spectral',
                                    'w3_sample_bounds', 'outputs'))
PH16 = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase16', 'pod_s_spectral',
                                    'w3_mixtures_global', 'outputs'))
PH8 = os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase8', 'pod_s_spectral',
                                   'w3_extreme_face', 'outputs'))


def constraints(n):
    N = 7 ** n
    pts = list(itertools.product(range(P), repeat=n))
    B = [0, 1, 2, 5, 6]
    rows = [np.ones(N)]; b = [1.0]; seen = set()
    for xi in itertools.product(B, repeat=n):
        if all(z == 0 for z in xi):
            continue
        neg = tuple((-z) % P for z in xi)
        if xi in seen or neg in seen:
            continue
        seen.add(xi); seen.add(neg)
        ang = np.array([2 * math.pi * sum(xi[i] * x[i] for i in range(n)) / P for x in pts])
        rows.append(np.cos(ang)); b.append(0.0)
        rows.append(np.sin(ang)); b.append(0.0)
    return np.array(rows), np.array(b), pts


def rand_vertex(A, b, N, rng):
    res = linprog(rng.normal(size=N), A_eq=A, b_eq=b, bounds=[(0, None)] * N, method='highs')
    if not res.success:
        return None
    p = res.x; p[p < 1e-15] = 0.0; p /= p.sum()
    return p


def keys(r):
    return {k: r[k] for k in ['RJ', 'Rfull', 'R2', 'Rphi', 'Cfull', 'target', 'EC_levels', 'Ephi_levels']}


def main():
    out = {'definitions': {'RJ': 'sum_i -ln(E C_i) - target', 'Rfull': '-ln(C_full) - target', 'C_full': 'sum_x p_x C_x, C_x=sum_y K_x(y)^2'}}
    rng = np.random.default_rng(2026)
    with open(os.path.join(PH8, '01_face_sampling.json')) as f:
        d8 = json.load(f)
    p1 = np.array(d8['n1']['best_p']); p2 = np.array(d8['n2']['best_p'])
    # known n3
    A3, b3, pts3 = constraints(3); N3 = 343
    H = np.zeros(N3)
    for i, x in enumerate(pts3):
        if (x[0] + 2 * x[1] + 3 * x[2]) % P == 0:
            H[i] = 1.0 / 49.0
    known = {'H': H, 'p1cub': np.einsum('i,j,k->ijk', p1, p1, p1).ravel(),
             'p1xp2': np.kron(p1, p2), 'uniform': np.ones(N3) / N3}
    out['known_n3'] = {k: keys(S.evaluate(v, 3)) for k, v in known.items()}
    out['known_n2'] = {'p2': keys(S.evaluate(p2, 2)), 'p1': keys(S.evaluate(p1, 1))}
    # n3 random vertices
    verts = []
    for it in range(12):
        p = rand_vertex(A3, b3, N3, rng)
        if p is not None:
            verts.append((p, S.evaluate(p, 3)))
    out['n3_vertices'] = {'count': len(verts), 'RJ': [r['RJ'] for _, r in verts],
                          'Rfull': [r['Rfull'] for _, r in verts],
                          'min_RJ': min(r['RJ'] for _, r in verts), 'min_Rfull': min(r['Rfull'] for _, r in verts),
                          'all_positive': all(r['RJ'] > 0 and r['Rfull'] > 0 for _, r in verts)}
    # mixtures
    allpts = [H] + [p for p, _ in verts] + [known['p1cub'], known['p1xp2'], known['uniform']]
    bestRJ = (1e9, None, None, None); bestF = (1e9, None, None, None); mixvals = []
    for it in range(60):
        k = int(rng.integers(2, 6)); idx = rng.choice(len(allpts), size=k, replace=False)
        lam = rng.dirichlet(np.ones(k)); pm = sum(float(l) * allpts[int(j)] for l, j in zip(lam, idx))
        r = S.evaluate(pm, 3); mixvals.append((r['RJ'], r['Rfull']))
        if r['RJ'] < bestRJ[0]: bestRJ = (r['RJ'], r['Rfull'], list(map(int, idx)), list(map(float, lam)))
        if r['Rfull'] < bestF[0]: bestF = (r['Rfull'], r['RJ'], list(map(int, idx)), list(map(float, lam)))
    out['n3_mixtures'] = {'count': 60, 'min_RJ': bestRJ[0], 'min_Rfull': bestF[0],
                          'best_RJ': {'RJ': bestRJ[0], 'Rfull': bestRJ[1], 'indices': bestRJ[2], 'lambda': bestRJ[3]},
                          'best_Rfull': {'Rfull': bestF[0], 'RJ': bestF[1], 'indices': bestF[2], 'lambda': bestF[3]},
                          'all_positive': all(a > 0 and b > 0 for a, b in mixvals)}
    # coset lines
    cosets = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)]
    cos = []
    for g in cosets:
        pg = np.zeros(N3)
        for i, x in enumerate(pts3):
            if ((x[0] - g[0]) + 2 * (x[1] - g[1]) + 3 * (x[2] - g[2])) % P == 0:
                pg[i] = 1.0 / 49.0
        rg = S.evaluate(pg, 3)
        valsRJ = []; valsF = []
        for t in [.01, .05, .1, .25, .5, .75, 1.0]:
            rr = S.evaluate((1 - t) * H + t * pg, 3); valsRJ.append((t, rr['RJ'])); valsF.append((t, rr['Rfull']))
        cos.append({'g': list(g), 'endpoint_RJ': rg['RJ'], 'endpoint_Rfull': rg['Rfull'],
                    'min_RJ_line': min(v for _, v in valsRJ), 'min_Rfull_line': min(v for _, v in valsF),
                    'vals_RJ': valsRJ, 'vals_Rfull': valsF})
    out['coset_lines_n3'] = cos
    # n2 local random
    A2, b2, pts2 = constraints(2); N2 = 49
    rp2 = S.evaluate(p2, 2)
    v2 = []
    for it in range(10):
        p = rand_vertex(A2, b2, N2, rng)
        if p is not None:
            v2.append((p, S.evaluate(p, 2)))
    lines2 = []
    for p, rv in v2:
        vals = [(t, S.evaluate((1 - t) * p2 + t * p, 2)['RJ']) for t in [1e-4, .01, .1, .5, 1.0]]
        # Rfull at onset separately
        valsF = [(t, S.evaluate((1 - t) * p2 + t * p, 2)['Rfull']) for t in [1e-4, .01, .1, .5, 1.0]]
        lines2.append({'endpoint_RJ': rv['RJ'], 'endpoint_Rfull': rv['Rfull'],
                       'min_RJ_line': min(v for _, v in vals), 'min_Rfull_line': min(v for _, v in valsF),
                       'vals_RJ': vals, 'vals_Rfull': valsF,
                       'slope_RJ_1e-4': (vals[0][1] - rp2['RJ']) / 1e-4,
                       'slope_Rfull_1e-4': (valsF[0][1] - rp2['Rfull']) / 1e-4})
    out['n2_local'] = {'p2': keys(rp2), 'random_vertices': [{'RJ': r['RJ'], 'Rfull': r['Rfull']} for _, r in v2],
                       'lines': lines2,
                       'all_lines_above_p2_RJ': all(l['min_RJ_line'] >= rp2['RJ'] - 1e-10 for l in lines2),
                       'all_lines_above_p2_Rfull': all(l['min_Rfull_line'] >= rp2['Rfull'] - 1e-10 for l in lines2)}
    # n6 RJ from saved phase17 exact point rows (Rfull not saved there)
    n6 = {}
    with open(os.path.join(PH17, '01_scan_n6.json')) as f:
        scan = json.load(f)
    for k, v in scan.items():
        ec = [row['E_C'] for row in v['rows']]
        RJ = float(-sum(math.log(x) for x in ec) - v['target'])
        n6[k] = {'RJ': RJ, 'R2': v['R2'], 'support_size': v.get('support_size'), 'EC': ec, 'target': v['target'],
                 'Rfull_note': 'not stored by sparse6_lib'}
    with open(os.path.join(PH17, '02_outer_scan.json')) as f:
        outer = json.load(f)
    for k, v in outer.items():
        ec = [row['E_C'] for row in v['rows']]
        RJ = float(-sum(math.log(x) for x in ec) - v['target'])
        n6['outer_' + k] = {'RJ': RJ, 'R2': v['R2'], 'support_size': v.get('support_size'), 'EC': ec,
                            'target': v['target'], 'Rfull_note': 'not stored'}
    for fn in sorted(os.listdir(PH17)):
        if fn.startswith('outer_t_') and fn.endswith('.json'):
            with open(os.path.join(PH17, fn)) as f:
                v = json.load(f)
            ec = [row['E_C'] for row in v['rows']]
            RJ = float(-sum(math.log(x) for x in ec) - v['target'])
            n6['outer_t_' + str(v['t'])] = {'RJ': RJ, 'R2': v['R2'], 'support_size': v.get('support_size'), 'EC': ec,
                                            'target': v['target'], 'Rfull_note': 'not stored'}
    out['n6_saved_RJ'] = n6
    with open(os.path.join(OUT, '01_scan_rj_rfull.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print('known n3', {k: (round(v['RJ'], 6), round(v['Rfull'], 6)) for k, v in out['known_n3'].items()})
    print('n3 vertices min RJ/Rfull', out['n3_vertices']['min_RJ'], out['n3_vertices']['min_Rfull'])
    print('n3 mixtures min RJ/Rfull', out['n3_mixtures']['min_RJ'], out['n3_mixtures']['min_Rfull'])
    print('coset min', min(c['min_RJ_line'] for c in cos), min(c['min_Rfull_line'] for c in cos))
    print('n2 local', out['n2_local']['all_lines_above_p2_RJ'], out['n2_local']['all_lines_above_p2_Rfull'])
    print('n6 RJ', {k: round(v['RJ'], 6) for k, v in n6.items()})


if __name__ == '__main__':
    main()
