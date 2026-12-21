#!/usr/bin/env python3
"""Phase 23: P2 global/local scan for Q_C0*, LP vertices, mixtures, SLSQP, Hessian at p2."""
import itertools, json, math, os, sys, time
import numpy as np
from scipy.optimize import linprog, minimize
from scipy.linalg import null_space
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs'); os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, os.path.join(HERE, 'scripts'))
import seq_lib as S
P = 7; N = 49; C0 = 0.4048817698891116; U = S.U1; TH = S.TH; m2 = TH ** (-2); LOG = math.log(1/U)


def constraints2():
    pts = list(itertools.product(range(P), repeat=2))
    rows = [np.ones(N)]; seen = set()
    for xi in itertools.product([0, 1, 2, 5, 6], repeat=2):
        if all(z == 0 for z in xi): continue
        neg = tuple((-z) % P for z in xi)
        if xi in seen or neg in seen: continue
        seen.add(xi); seen.add(neg)
        ang = np.array([2 * math.pi * sum(xi[i] * x[i] for i in range(2)) / P for x in pts])
        rows.append(np.cos(ang)); rows.append(np.sin(ang))
    A = np.array(rows); b = np.r_[1.0, np.zeros(len(rows) - 1)]
    return A, b, pts


A2, b2, pts2 = constraints2()
W2 = S.build_W(2); AE2 = S.build_Aexp(2); M2 = m2 * m2


def qval(p):
    r = S.evaluate(np.asarray(p, float), 2)
    return 1 - math.log(C0) - r['Cfull'] / C0 - r['target'], r


def grad(p):
    r = S.evaluate(p, 2)
    B = float(np.sum(p[:, None] * p[None, :] ** 2 * W2 ** 2))
    Sa = float(np.sum(p[:, None] * p[None, :] * W2 * AE2))
    gB = np.sum((p[None, :] ** 2) * W2 ** 2, axis=1) + 2 * p * np.sum(p[:, None] * W2 ** 2, axis=0)
    gSa = 2 * np.sum(p[None, :] * W2 * AE2, axis=1)
    return -(1 / C0) * gB / M2 - LOG / m2 * gSa


def rand_vertex(rng):
    r = linprog(rng.normal(size=N), A_eq=A2, b_eq=b2, bounds=[(0, None)] * N, method='highs')
    p = r.x.copy(); p[p < 1e-15] = 0; p /= p.sum(); return p


def main():
    with open(os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase8', 'pod_s_spectral',
                                           'w3_extreme_face', 'outputs', '01_face_sampling.json'))) as f:
        d8 = json.load(f)
    p1 = np.array(d8['n1']['best_p']); p2 = np.array(d8['n2']['best_p'])
    known = {'p2': p2, 'p1sq': np.kron(p1, p1), 'uniform2': np.ones(N) / N}
    out = {'known': {}}
    for name, p in known.items():
        q, r = qval(p); out['known'][name] = {'Q': q, 'Cfull': r['Cfull'], 'target': r['target'],
                                             'Rfull': r['Rfull'], 'RJ': r['RJ'], 'support': int(np.sum(p > 1e-10))}
    rng = np.random.default_rng(23)
    verts = []
    for it in range(300):
        p = rand_vertex(rng); q, r = qval(p)
        verts.append((p, q, r, int(np.sum(p > 1e-10))))
    qs = [v[1] for v in verts]; sups = [v[3] for v in verts]
    dist = {int(s): int(sups.count(s)) for s in sorted(set(sups))}
    imin = int(np.argmin(qs)); imax = int(np.argmax(qs))
    out['lp_vertices'] = {'count': 300, 'Q_min': qs[imin], 'Q_max': qs[imax],
                          'support_distribution': dist, 'min_support': min(sups),
                          'min_support_vertex_Q': qs[sups.index(min(sups))],
                          'argmin_support': sups[imin], 'argmax_support': sups[imax]}
    np.save(os.path.join(OUT, 'p2_lp_minQ.npy'), verts[imin][0])
    # random mixtures among known + some vertices
    pool = [p2, known['p1sq'], known['uniform2']] + [v[0] for v in verts[:20]]
    mixq = []
    bestmix = (1e9, None)
    for it in range(300):
        k = int(rng.integers(2, 6)); idx = rng.choice(len(pool), size=k, replace=False)
        lam = rng.dirichlet(np.ones(k)); pm = sum(float(l) * pool[int(j)] for l, j in zip(lam, idx))
        q, r = qval(pm); mixq.append(q)
        if q < bestmix[0]: bestmix = (q, pm.copy())
    out['mixtures'] = {'count': 300, 'Q_min': min(mixq), 'Q_max': max(mixq),
                       'all_above_p2': min(mixq) >= out['known']['p2']['Q'] - 1e-10}
    if bestmix[0] < out['known']['p2']['Q']:
        np.save(os.path.join(OUT, 'p2_mix_best.npy'), bestmix[1])
    # SLSQP multistart
    sl = {}
    starts = [('p2', p2), ('p1sq', known['p1sq']), ('uniform2', known['uniform2'])]
    for i in range(6):
        p = rand_vertex(rng); starts.append((f'random_vertex_{i}', p))
    for nm, ps in starts:
        t = time.time()
        r = minimize(lambda x: qval(x)[0], ps, jac=lambda x: grad(x), method='SLSQP',
                     bounds=[(0, None)] * N, constraints={'type': 'eq', 'fun': lambda x: A2 @ x - b2, 'jac': lambda x: A2},
                     options={'maxiter': 100, 'ftol': 1e-11, 'disp': False})
        qf, rf = qval(r.x)
        sl[nm] = {'start_Q': qval(ps)[0], 'fun': float(r.fun), 'success': bool(r.success), 'message': str(r.message),
                  'nit': int(r.nit), 'seconds': round(time.time() - t, 2), 'Ares': float(np.max(np.abs(A2 @ r.x - b2))),
                  'minp': float(r.x.min()), 'Q_at_sol': qf, 'Rfull': rf['Rfull'], 'support': int(np.sum(r.x > 1e-10))}
        if qf == min(float(sl[k]['Q_at_sol']) for k in sl):
            np.save(os.path.join(OUT, 'p2_slsqp_best.npy'), r.x.copy())
    out['slsqp'] = sl
    # numerical Hessian at p2, projected to tangent ker A2
    h = 1e-6; Hmat = np.zeros((N, N))
    for k in range(N):
        e = np.zeros(N); e[k] = h
        Hmat[:, k] = (grad(p2 + e) - grad(p2 - e)) / (2 * h)
    Hmat = 0.5 * (Hmat + Hmat.T)
    Z = null_space(A2)
    ev = np.linalg.eigvalsh(Z.T @ Hmat @ Z)
    out['hessian_p2'] = {'tangent_dim': int(Z.shape[1]), 'min_eig': float(ev.min()), 'max_eig': float(ev.max()),
                         'num_negative': int(np.sum(ev < -1e-7)), 'eigs_extremes': [float(x) for x in ev[:5]] + [float(x) for x in ev[-5:]],
                         'note': 'numerical finite-difference Hessian of normalized Q at p2, projected to ker A; p2 is boundary (support21)'}
    out['min_found'] = min([out['known']['p2']['Q']] + [v[1] for v in verts] + mixq + [v['Q_at_sol'] for v in sl.values()])
    out['verdict'] = 'numeric only; seek Q<0 or below p2; see min_found and SLSQP.'
    with open(os.path.join(OUT, '01_p2_search.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print('known', {k: (round(v['Q'], 6), round(v['Rfull'], 6)) for k, v in out['known'].items()})
    print('vertices', out['lp_vertices'])
    print('mixtures', out['mixtures'])
    for k, v in sl.items(): print('slsqp', k, 'fun', round(v['fun'], 8), 'start', round(v['start_Q'], 6), 'nit', v['nit'], 'sec', v['seconds'], 'Rfull', round(v['Rfull'], 6), 'supp', v['support'])
    print('hessian p2', out['hessian_p2'])


if __name__ == '__main__':
    main()
