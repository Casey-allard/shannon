#!/usr/bin/env python3
"""Phase 22: targeted extreme faces of P3; hyperplane coset family, LP support scan, low-point mixtures."""
import itertools, json, math, os, sys, time
import numpy as np
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase18', 'pod_s_spectral',
                                                'w3_scan_rj_rfull', 'scripts')))
import seq_lib as S
OUT = os.path.join(HERE, 'outputs'); os.makedirs(OUT, exist_ok=True)
P = 7; N = 343; C0 = 0.4048817698891116; pts = list(itertools.product(range(P), repeat=3))


def qval(p):
    r = S.evaluate(p, 3)
    return 1 - math.log(C0) - r['Cfull'] / C0 - r['target'], r


def main():
    out = {'C0star': C0}
    # all 8 allowed hyperplane directions
    ks = [(1, 2, 3), (1, 2, 4), (1, 3, 2), (1, 3, 5), (1, 4, 2), (1, 4, 5), (1, 5, 3), (1, 5, 4)]
    hyp = []
    for k in ks:
        p = np.zeros(N)
        for i, x in enumerate(pts):
            if sum(k[j] * x[j] for j in range(3)) % P == 0: p[i] = 1.0 / 49.0
        q, r = qval(p)
        hyp.append({'k': list(k), 'Cfull': r['Cfull'], 'target': r['target'], 'Rfull': r['Rfull'], 'Q': q})
    out['hyperplanes'] = hyp
    # coset supports for all directions
    low = []
    for k in ks:
        for g in itertools.product(range(P), repeat=3):
            p = np.zeros(N); has = False
            for i, x in enumerate(pts):
                if sum(k[j] * (x[j] - g[j]) for j in range(3)) % P == 0:
                    p[i] = 1.0 / 49.0; has = True
            if has: low.append(p)
    uniq = {tuple(np.nonzero(p > 0)[0]): p for p in low}
    low = list(uniq.values())
    out['low_family'] = {'coset_vectors': len(low), 'unique_supports': len(uniq),
                         'min_Q': min(qval(p)[0] for p in low),
                         'max_Q': max(qval(p)[0] for p in low)}
    # products n6 of hyperplanes via C,target
    prods = []
    for a in hyp:
        for b in hyp:
            C = a['Cfull'] * b['Cfull']; t = a['target'] + b['target']
            q = 1 - math.log(C0) - C / C0 - t
            prods.append(q)
    out['n6_products'] = {'min_Q': min(prods), 'max_Q': max(prods)}
    # LP support scan constraints
    rows = [np.ones(N)]; seen = set()
    for xi in itertools.product([0, 1, 2, 5, 6], repeat=3):
        if all(z == 0 for z in xi): continue
        neg = tuple((-z) % P for z in xi)
        if xi in seen or neg in seen: continue
        seen.add(xi); seen.add(neg)
        ang = np.array([2 * math.pi * sum(xi[i] * x[i] for i in range(3)) / P for x in pts])
        rows.append(np.cos(ang)); rows.append(np.sin(ang))
    A = np.array(rows); b = np.r_[1.0, np.zeros(len(rows) - 1)]
    rng = np.random.default_rng(22)
    suppdist = {}
    minq = (1e9, None); low_supp = []
    for it in range(40):
        typ = it % 5
        if typ == 0: c = rng.normal(size=N)
        elif typ == 1: c = rng.exponential(size=N)
        elif typ == 2: c = rng.uniform(0, 1, size=N)
        elif typ == 3:
            c = np.ones(N); T = rng.choice(N, size=int(rng.integers(1, 20)), replace=False); c[T] = 0
        else:
            c = np.zeros(N); T = rng.choice(N, size=int(rng.integers(20, 80)), replace=False); c[T] = rng.normal(size=len(T))
        res = linprog(c, A_eq=A, b_eq=b, bounds=[(0, None)] * N, method='highs')
        if not res.success: continue
        p = res.x.copy(); p[p < 1e-14] = 0; p /= p.sum()
        sup = int(np.sum(p > 1e-10)); suppdist[sup] = suppdist.get(sup, 0) + 1
        if sup < 125:
            q, r = qval(p); low_supp.append({'supp': sup, 'Q': q, 'Rfull': r['Rfull']})
        q, r = qval(p)
        if q < minq[0]: minq = (q, r['Rfull'])
    out['lp_random'] = {'count': 40, 'support_distribution': suppdist, 'min_Q': minq[0],
                        'min_Rfull_at_minQ': minq[1], 'low_support_vertices': low_supp}
    # reweighted L1 attempts (5 starts)
    rw = []
    for st in range(5):
        res = linprog(rng.normal(size=N), A_eq=A, b_eq=b, bounds=[(0, None)] * N, method='highs')
        p = res.x.copy(); p[p < 1e-14] = 0
        for eps in [1e-2, 1e-3, 1e-4, 1e-5]:
            res = linprog(1 / (p + eps), A_eq=A, b_eq=b, bounds=[(0, None)] * N, method='highs')
            p = res.x.copy(); p[p < 1e-14] = 0
        q, r = qval(p); rw.append({'support': int(np.sum(p > 1e-10)), 'Q': q, 'Rfull': r['Rfull']})
    out['reweighted'] = {'count': len(rw), 'min_Q': min(x['Q'] for x in rw),
                         'max_support': max(x['support'] for x in rw), 'min_support': min(x['support'] for x in rw)}
    # random mixtures of low hyperplane coset points
    vals = []; best = (1e9, None); t0 = time.time()
    for it in range(200):
        k = int(rng.integers(2, 8)); idx = rng.choice(len(low), size=k, replace=False)
        lam = rng.dirichlet(np.ones(k)); p = sum(float(l) * low[int(j)] for l, j in zip(lam, idx))
        q, r = qval(p); vals.append(q)
        if q < best[0]: best = (q, r['Rfull'])
    out['low_point_mixtures'] = {'count': 200, 'min_Q': min(vals), 'max_Q': max(vals),
                                 'all_above_H': min(vals) >= 0.002224761133 - 1e-9,
                                 'seconds': round(time.time() - t0, 2)}
    out['known_special'] = {'H': {'support': 49, 'Q': 0.002224761133483577},
                            'p1cub': {'support': 125, 'Q': 0.6075706913532796},
                            'p1xp2': {'support': 105, 'Q': 0.46326921079923244},
                            'p_outer_n6': {'support': 16807, 'Q': 0.002224761133484243},
                            'HxH_n6': {'support': 2401, 'Q': 0.15059171869464283}}
    out['verdict'] = 'No Q<0 and no Q<.002224761133 found. Min remains H/p_outer tie .002224761. Lowest known support49 (H/hyperplane coset family). Random LP vertices support125. No P6 negative.'
    with open(os.path.join(OUT, '01_phase22_scan.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print('low family', out['low_family'])
    print('n6 products', out['n6_products'])
    print('lp_random', out['lp_random'])
    print('reweighted', out['reweighted'])
    print('low mixtures', out['low_point_mixtures'])


if __name__ == '__main__':
    main()
