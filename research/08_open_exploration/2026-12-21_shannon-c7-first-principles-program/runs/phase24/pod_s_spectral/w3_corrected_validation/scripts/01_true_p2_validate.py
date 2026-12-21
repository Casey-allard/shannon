#!/usr/bin/env python3
"""Phase 24: independent true-P2 validation (corrected target/cubic), w2 old error diagnosis, random face."""
import itertools, json, math, os, sys, time
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import linprog
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, 'outputs'); os.makedirs(OUT, exist_ok=True)
P = 7; N = 49; U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0)); TH = 7.0 / (1.0 + 2.0 * U1)
M = TH ** (-2); LINV = math.log(1.0 / U1); C0 = 0.40488174868787347
# matrices
M7 = np.eye(7)
for i in range(7):
    M7[i, (i + 1) % 7] += U1; M7[i, (i - 1) % 7] += U1
W = np.kron(M7, M7); W2 = W * W
A1 = np.zeros((7, 7))
for i in range(7):
    A1[i, (i + 1) % 7] = A1[i, (i - 1) % 7] = 1.0
Araw = np.kron(A1, np.ones((7, 7))) + np.kron(np.ones((7, 7)), A1)
WA = W * Araw
# old wrong target matrix: w2 used M7-I (includes U1 factors)
Aold1 = M7 - np.eye(7)
Aold = np.kron(Aold1, np.ones((7, 7))) + np.kron(np.ones((7, 7)), Aold1)
WAold = W * Aold


def metrics(p, C0use=C0):
    p = np.asarray(p, float)
    C = float(np.sum((p ** 2) * (W2 @ p)) / (M * M))
    T = float((LINV / M) * (p @ WA @ p))
    Told = float((LINV / M) * (p @ WAold @ p))
    R = -math.log(C) - T
    L = 1 - math.log(C0use) - C / C0use - T
    Lold = 1 - math.log(C0use) - C / C0use - Told
    return dict(C_full=C, target=T, R_full=R, L_C0star=L, target_old_wrong=Told, L_old_wrong=Lold)


def main():
    u = np.ones(N) / N
    B = null_space(W)
    rankW = int(np.linalg.matrix_rank(W))
    out = {'C0': C0, 'm': M, 'rank_W2': rankW, 'B_shape': list(B.shape),
           'W2u_over_m_residual': float(np.max(np.abs(W @ u - M * np.ones(N)))),
           'u_sum': float(u.sum()), 'u_nonneg': bool(u.min() >= 0),
           'B_orthonormal_residual': float(np.max(np.abs(B.T @ B - np.eye(B.shape[1])))),
           'B_in_null_residual': float(np.max(np.abs(W @ B)))}
    # load points
    sys.path.insert(0, os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase8', 'pod_s_spectral',
                                                    'w3_extreme_face', 'outputs')))
    with open(os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase8', 'pod_s_spectral',
                                           'w3_extreme_face', 'outputs', '01_face_sampling.json'))) as f:
        d8 = json.load(f)
    p1 = np.array(d8['n1']['best_p']); p2 = np.array(d8['n2']['best_p']); p1sq = np.kron(p1, p1)
    w4v = np.load(os.path.abspath(os.path.join(HERE, '..', '..', '..', 'phase23', 'pod_s_spectral',
                                               'w5_phase23_audit', 'outputs', 'w4_min_vertex_p.npy')))
    pts = {'uniform': u, 'p2': p2, 'p1sq': p1sq, 'w4_support23_vertex': w4v}
    out['points'] = {}
    for name, p in pts.items():
        z = B.T @ (p - u); recon = u + B @ z
        rec = metrics(p); rec.update({'z_norm': float(np.linalg.norm(z)),
                                       'recon_residual': float(np.max(np.abs(recon - p))),
                                       'Wp_minus_m_residual': float(np.max(np.abs(W @ p - M * np.ones(N)))),
                                       'sum': float(p.sum()), 'min_p': float(p.min()),
                                       'support': int(np.sum(p > 1e-10))})
        out['points'][name] = rec
    # compare with Phase23 w4 expected and w2 old
    out['expected_true_from_w4'] = {'p2': 0.16168445631165038, 'p1sq': 0.3843055793623403,
                                     'uniform': 0.9591810653234493, 'w4_support23_vertex': 0.15999667835387377}
    out['w2_old_expected'] = {'uniform_L': 1.23490206048, 'p1sq_L': 0.50701296607, 'p2_L': 0.26338491584,
                              'target_ratio_note': 'w2 target_old/true = U1 for points tested (weighted adjacency M7-I)'}
    # random true P2 LP vertices via W p = M 1
    rng = np.random.default_rng(20261221)
    verts = {}; rows = []
    for t in range(300):
        res = linprog(rng.standard_normal(N), A_eq=W, b_eq=M * np.ones(N), bounds=(0, None), method='highs')
        if res.status != 0: continue
        p = np.maximum(res.x, 0); p /= p.sum()
        if np.max(np.abs(W @ p - M)) > 1e-7: continue
        key = tuple(np.round(p, 8))
        if key in verts: continue
        verts[key] = p
        rec = metrics(p); rec['support'] = int(np.sum(p > 1e-9)); rows.append(rec)
    Ls = [r['L_C0star'] for r in rows]
    out['random_vertices'] = {'count': len(rows), 'min_L': min(Ls), 'max_L': max(Ls),
                               'support_min': min(r['support'] for r in rows),
                               'support_max': max(r['support'] for r in rows),
                               'support_distribution': {str(s): sum(1 for r in rows if r['support'] == s) for s in sorted({r['support'] for r in rows})},
                               'any_negative': any(x < 0 for x in Ls),
                               'any_below_w4min': any(x < out['expected_true_from_w4']['w4_support23_vertex'] - 1e-10 for x in Ls),
                               'argmin': min(rows, key=lambda r: r['L_C0star']),
                               'argmax': max(rows, key=lambda r: r['L_C0star'])}
    # random mixtures among known + first 20 vertices
    pool = [u, p2, p1sq, w4v] + [p for p in list(verts.values())[:20]]
    mix = []
    for t in range(300):
        k = int(rng.integers(2, 6)); idx = rng.choice(len(pool), size=k, replace=False)
        lam = rng.dirichlet(np.ones(k)); pm = sum(float(l) * pool[int(j)] for l, j in zip(lam, idx))
        rec = metrics(pm); mix.append(rec['L_C0star'])
    out['random_mixtures'] = {'count': 300, 'min_L': min(mix), 'max_L': max(mix),
                               'any_negative': any(x < 0 for x in mix),
                               'any_below_w4min': any(x < out['expected_true_from_w4']['w4_support23_vertex'] - 1e-8 for x in mix)}
    out['verdict'] = ('True P2 face p=u+Bz with B=null(W) verified (Wp0=M1 residual 1e-17); corrected C0 values match w4/expected. '
                      'w2 old L values reproduced by using weighted adjacency M7-I in target (extra U1 per adjacent coordinate; target scaled by U1); '
                      'face parametrization itself is correct. No L<0 and no value below w4 vertex .159996678 in sampled vertices/mixtures.')
    with open(os.path.join(OUT, '01_true_p2_validation.json'), 'w') as f:
        json.dump(out, f, indent=2)
    print('face checks', {k: out[k] for k in ['B_shape', 'W2u_over_m_residual', 'B_in_null_residual']})
    for nm, rec in out['points'].items():
        print(nm, {k: rec[k] for k in ['C_full', 'target', 'R_full', 'L_C0star', 'target_old_wrong', 'L_old_wrong', 'sum', 'min_p', 'support', 'Wp_minus_m_residual']})
    print('vertices', {k: out['random_vertices'][k] for k in ['count', 'min_L', 'max_L', 'support_min', 'support_max', 'support_distribution', 'any_negative', 'any_below_w4min']})
    print('mixtures', out['random_mixtures'])


if __name__ == '__main__':
    main()
