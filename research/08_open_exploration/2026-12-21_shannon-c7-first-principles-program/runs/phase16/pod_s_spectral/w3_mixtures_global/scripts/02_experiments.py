#!/usr/bin/env python3
"""Phase 16: independent face sampling, mixtures, local line searches at H n3 / p2 n2."""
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
U1 = S.U1


def constraints(n):
    N = 7 ** n
    pts = list(itertools.product(range(P), repeat=n))
    B = [0, 1, 2, 5, 6]
    rows = [np.ones(N)]; b = [1.0]
    seen = set()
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


def H_vector(n=3):
    pts = list(itertools.product(range(P), repeat=n))
    p = np.zeros(7 ** n)
    for i, x in enumerate(pts):
        if (x[0] + 2 * x[1] + 3 * x[2]) % P == 0:
            p[i] = 1.0 / 49.0
    return p


def rand_vertex(A, b, N, rng):
    res = linprog(rng.normal(size=N), A_eq=A, b_eq=b, bounds=[(0, None)] * N, method='highs')
    if not res.success:
        return None
    p = res.x; p[p < 1e-15] = 0.0
    p /= p.sum()
    return p


def main():
    out = {'u1': U1, 'theta': S.TH}
    rng = np.random.default_rng(2026)
    with open(os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase8', 'pod_s_spectral',
                                           'w3_extreme_face', 'outputs', '01_face_sampling.json'))) as f:
        d8 = json.load(f)
    p1 = np.array(d8['n1']['best_p']); p2 = np.array(d8['n2']['best_p'])
    # ---------- n=3 known / random vertices / mixtures ----------
    A3, b3, pts3 = constraints(3); N3 = 343
    H = H_vector(3)
    known = {'H': H, 'p1cub': np.einsum('i,j,k->ijk', p1, p1, p1).ravel(),
             'p1xp2': np.kron(p1, p2), 'uniform': np.ones(N3) / N3}
    out['known_n3'] = {k: {kk: S.evaluate(v, 3)[kk] for kk in ['Rphi', 'R2', 'Ephi', 'EH', 'target', 'm']}
                       for k, v in known.items()}
    rH = S.evaluate(H, 3)
    out['H_n3'] = rH
    t0 = time.time(); verts = []
    for it in range(12):
        p = rand_vertex(A3, b3, N3, rng)
        if p is None:
            continue
        r = S.evaluate(p, 3)
        verts.append((p, r))
    out['n3_random_vertices'] = {
        'count': len(verts), 'seconds': round(time.time() - t0, 2),
        'Rphi': [r['Rphi'] for _, r in verts], 'R2': [r['R2'] for _, r in verts],
        'min_Rphi': min(r['Rphi'] for _, r in verts), 'min_R2': min(r['R2'] for _, r in verts),
        'all_positive': all(r['Rphi'] > 0 and r['R2'] > 0 for _, r in verts)}
    # random mixtures
    allpts = [H] + [p for p, _ in verts] + [known['p1cub'], known['p1xp2'], known['uniform']]
    best = (1e9, None, None, None); best2 = (1e9, None, None, None)
    mixvals = []
    for it in range(60):
        k = int(rng.integers(2, 6))
        idx = rng.choice(len(allpts), size=k, replace=False)
        lam = rng.dirichlet(np.ones(k))
        pm = sum(l * allpts[j] for l, j in zip(lam, idx))
        r = S.evaluate(pm, 3); mixvals.append((r['Rphi'], r['R2']))
        if r['Rphi'] < best[0]:
            best = (r['Rphi'], r['R2'], list(map(int, idx)), list(map(float, lam)))
        if r['R2'] < best2[0]:
            best2 = (r['R2'], r['Rphi'], list(map(int, idx)), list(map(float, lam)))
    out['n3_random_mixtures'] = {
        'count': 60, 'min_Rphi': best[0], 'min_R2': best2[0],
        'best_Rphi_mix': {'Rphi': best[0], 'R2': best[1], 'indices': best[2], 'lambda': best[3]},
        'best_R2_mix': {'R2': best2[0], 'Rphi': best2[1], 'indices': best2[2], 'lambda': best2[3]},
        'all_positive': all(a > 0 and b > 0 for a, b in mixvals)}
    # line search H -> vertices
    ts = [1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.25, 0.5, 1.0]
    lines = []
    for p, rv in verts:
        vals = []
        for t in ts:
            r = S.evaluate((1 - t) * H + t * p, 3)
            vals.append((t, r['Rphi'], r['R2']))
        lines.append({'endpoint_Rphi': rv['Rphi'], 'endpoint_R2': rv['R2'],
                      'slope_Rphi_at_1e-4': (vals[0][1] - rH['Rphi']) / ts[0],
                      'slope_R2_at_1e-4': (vals[0][2] - rH['R2']) / ts[0],
                      'min_Rphi_on_line': min(v[1] for v in vals),
                      'min_R2_on_line': min(v[2] for v in vals), 'values': vals})
    out['H_n3_line_search'] = {
        'ts': ts, 'lines': lines,
        'all_lines_above_H': all(l['min_Rphi_on_line'] >= rH['Rphi'] - 1e-10 for l in lines),
        'min_slope_Rphi': min(l['slope_Rphi_at_1e-4'] for l in lines),
        'min_slope_R2': min(l['slope_R2_at_1e-4'] for l in lines)}
    # coset-translate lines
    cosets = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)]
    coset_lines = []
    for g in cosets:
        pg = np.zeros(N3)
        for i, x in enumerate(pts3):
            if ((x[0] - g[0]) + 2 * (x[1] - g[1]) + 3 * (x[2] - g[2])) % P == 0:
                pg[i] = 1.0 / 49.0
        vals = [(t, S.evaluate((1 - t) * H + t * pg, 3)['Rphi'])
                for t in [0.01, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0]]
        coset_lines.append({'g': list(g), 'Rphi_coset': S.evaluate(pg, 3)['Rphi'],
                            'values': vals, 'min_Rphi': min(v for _, v in vals)})
    out['coset_lines_n3'] = coset_lines
    # ---------- n=2 local around phase8 best p2 ----------
    A2, b2, pts2 = constraints(2); N2 = 49
    rp2 = S.evaluate(p2, 2)
    v2 = []
    for it in range(10):
        p = rand_vertex(A2, b2, N2, rng)
        if p is None:
            continue
        r = S.evaluate(p, 2); v2.append((p, r))
    # lines p2 -> endpoints
    lines2 = []
    for p, rv in v2:
        vals = [(t, S.evaluate((1 - t) * p2 + t * p, 2)['Rphi']) for t in [1e-4, 0.01, 0.05, 0.1, 0.5, 1.0]]
        lines2.append({'endpoint_Rphi': rv['Rphi'], 'values': vals,
                       'min_Rphi': min(v for _, v in vals),
                       'slope_at_1e-4': (vals[0][1] - rp2['Rphi']) / 1e-4})
    out['n2_local'] = {
        'p2_phase8': {k: rp2[k] for k in ['Rphi', 'R2', 'Ephi', 'EH', 'target']},
        'random_vertices': [{'Rphi': r['Rphi'], 'R2': r['R2']} for _, r in v2],
        'lines': lines2,
        'all_lines_above_p2': all(l['min_Rphi'] >= rp2['Rphi'] - 1e-10 for l in lines2)}
    with open(os.path.join(OUT, '02_experiments.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print('n3 vertices', out['n3_random_vertices'])
    print('n3 mixtures min', out['n3_random_mixtures']['min_Rphi'], out['n3_random_mixtures']['min_R2'])
    print('H lines all above', out['H_n3_line_search']['all_lines_above_H'],
          'min slopes', out['H_n3_line_search']['min_slope_Rphi'], out['H_n3_line_search']['min_slope_R2'])
    print('n2 local all above p2', out['n2_local']['all_lines_above_p2'], 'p2', rp2['Rphi'], 'rand min', min(x['Rphi'] for x in out['n2_local']['random_vertices']))


if __name__ == '__main__':
    main()
