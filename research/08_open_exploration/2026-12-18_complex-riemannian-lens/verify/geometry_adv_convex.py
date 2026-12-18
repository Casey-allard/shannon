#!/usr/bin/env python3
"""Adversarial check of seat GEOMETRY claims G-6 (convex-hull form of 1/theta) and G-23 (Euclidean
multiplicativity of m for PSD factors).

G-6, method different from the seat's CLARABEL/SCS hull SDP:
  (a) vertex-transitive Cayley graphs (C5, C7, C7bar, C5xC5, C7xC7): averaging over the translation group is
      lossless for the convex program max{t : M - tJ >= 0, M in M(G)}, so the optimum is attained at a
      translation-invariant M, and the program becomes an LP in the free Fourier data (HiGHS via scipy).
  (b) non-vertex-transitive graphs (random graphs, Petersen minus a vertex, a 5-wheel): solve two *different*
      programs -- Lovasz's theta = max{<J,B> : tr B = 1, B >= 0, B_ij = 0 on edges} and the hull program
      max{t : M - tJ >= 0, M in M(G)} -- and compare t with 1/theta; then evaluate min_p p^T M p at the optimal M
      with Wolfe's minimum-norm-point algorithm (own implementation).
G-23: Wolfe's algorithm on random PSD W, W' (entries of both signs) and on W (x) W'.
"""
import itertools
import json
import os

import cvxpy as cp
import mpmath as mp
import numpy as np
from scipy.optimize import linprog

OUT = {}
rng = np.random.default_rng(7700)


# ------------------------------------------------------------------------------------- Wolfe min-norm point
def wolfe_min_norm(G, tol=1e-12, maxit=10000):
    """min p^T G p over the simplex for PSD Gram matrix G (Wolfe 1976, in Gram form). Returns (value, p)."""
    N = G.shape[0]
    j0 = int(np.argmin(np.diag(G)))
    S = [j0]
    lam = np.array([1.0])
    scale = max(1.0, float(np.max(np.diag(G))))
    for _ in range(maxit):
        x2 = float(lam @ G[np.ix_(S, S)] @ lam)
        g = G[:, S] @ lam                      # x . p_j
        j = int(np.argmin(g))
        if g[j] >= x2 - tol * scale or j in S:
            break
        S.append(j)
        lam = np.append(lam, 0.0)
        while True:                            # minor cycle
            GS = G[np.ix_(S, S)]
            k = len(S)
            K = np.zeros((k + 1, k + 1))
            K[:k, :k] = GS
            K[:k, k] = 1
            K[k, :k] = 1
            rhs = np.zeros(k + 1)
            rhs[k] = 1
            sol = np.linalg.lstsq(K, rhs, rcond=None)[0]
            alpha = sol[:k]
            if np.all(alpha > 1e-15):
                lam = alpha
                break
            mask = alpha <= 1e-15
            ratios = lam[mask] / (lam[mask] - alpha[mask])
            th = float(np.min(ratios))
            lam = th * alpha + (1 - th) * lam
            keep = lam > 1e-15
            S = [S[i] for i in range(k) if keep[i]]
            lam = lam[keep]
            lam = lam / lam.sum()
    p = np.zeros(N)
    p[S] = lam
    return float(p @ G @ p), p


# ------------------------------------------------------------------------------------------------- G-6 (a)
def cayley_lp(group, conn):
    """group: list of elements (tuples mod ns); conn: connection set (adjacent differences)."""
    ns = group['mod']
    elems = list(itertools.product(*[range(n) for n in ns]))
    neg = lambda d: tuple((-x) % n for x, n in zip(d, ns))  # noqa: E731
    pairs = []
    seen = set()
    for d in conn:
        if d in seen:
            continue
        seen.add(d)
        seen.add(neg(d))
        pairs.append((d, neg(d)))
    # mu_chi = 1 + sum_pairs c_pair * (chi(d) + chi(-d)) = 1 + sum 2 c cos(2 pi <k,d>/n)
    def coef(k, d):
        return sum(2 * np.pi * kk * dd / n for kk, dd, n in zip(k, d, ns))

    chars = elems
    A_ub, b_ub = [], []
    for k in chars:
        if all(x == 0 for x in k):
            continue
        row = []
        for d, dn in pairs:
            row.append(-(np.cos(coef(k, d)) + (np.cos(coef(k, dn)) if dn != d else 0)))
        A_ub.append(row)
        b_ub.append(1.0)
    obj = [-(2.0 if dn != d else 1.0) for d, dn in pairs]       # maximise mu_0 = 1 + sum c_pair * 2
    res = linprog(obj, A_ub=np.array(A_ub), b_ub=np.array(b_ub), bounds=[(None, None)] * len(pairs), method='highs')
    mu0 = 1 - res.fun
    return mu0 / len(elems), res


u1 = 1 / (2 * np.cos(np.pi / 7))
theta7 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
cases = {
    'C5': ({'mod': (5,)}, [(1,), (4,)], 1 / np.sqrt(5)),
    'C7': ({'mod': (7,)}, [(1,), (6,)], 1 / theta7),
    'C7bar': ({'mod': (7,)}, [(2,), (5,), (3,), (4,)], 1 / (1 + 2 * u1)),
    'C5xC5': ({'mod': (5, 5)}, [d for d in itertools.product(range(5), repeat=2) if d != (0, 0) and all(x in (0, 1, 4) for x in d)], 1 / 5),
    'C7xC7': ({'mod': (7, 7)}, [d for d in itertools.product(range(7), repeat=2) if d != (0, 0) and all(x in (0, 1, 6) for x in d)], 1 / theta7 ** 2),
}
g6 = {'symmetry_reduced_LP': {}}
ok6 = True
for name, (grp, conn, target) in cases.items():
    t, res = cayley_lp(grp, conn)
    g6['symmetry_reduced_LP'][name] = {'t_LP': t, 'one_over_theta': target, 'diff': t - target, 'status': res.status}
    ok6 &= abs(t - target) < 1e-9 and res.status == 0
print('G-6 (a) symmetry-reduced LP:', {k: (round(v['t_LP'], 12), round(v['one_over_theta'], 12)) for k, v in g6['symmetry_reduced_LP'].items()})


# ------------------------------------------------------------------------------------------------- G-6 (b)
def theta_lovasz(n, edges):
    B = cp.Variable((n, n), symmetric=True)
    cons = [B >> 0, cp.trace(B) == 1] + [B[i, j] == 0 for i, j in edges]
    pr = cp.Problem(cp.Maximize(cp.sum(B)), cons)
    pr.solve(solver=cp.CLARABEL)
    return pr.value


def hull_sdp(n, edges):
    E = set(edges) | {(j, i) for i, j in edges}
    M = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons = [M - t * np.ones((n, n)) >> 0] + [M[i, i] == 1 for i in range(n)]
    cons += [M[i, j] == 0 for i in range(n) for j in range(i + 1, n) if (i, j) not in E]
    pr = cp.Problem(cp.Maximize(t), cons)
    pr.solve(solver=cp.CLARABEL)
    return t.value, M.value


graphs = {}
for trial in range(4):
    n = int(rng.integers(6, 10))
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < 0.5]
    graphs['random%d_n%d' % (trial, n)] = (n, edges)
pet = [(i, (i + 1) % 5) for i in range(5)] + [(5 + i, 5 + (i + 2) % 5) for i in range(5)] + [(i, 5 + i) for i in range(5)]
pet = sorted({tuple(sorted(e)) for e in pet})
pet9 = [(a, b) for a, b in pet if a != 9 and b != 9]
graphs['petersen_minus_vertex'] = (9, pet9)
graphs['wheel_W5'] = (6, [(i, (i + 1) % 5) for i in range(5)] + [(i, 5) for i in range(5)])
graphs['C7_plus_chord03'] = (7, [(i, (i + 1) % 7) for i in range(7)] + [(0, 3)])
graphs['C9_plus_chord04'] = (9, [(i, (i + 1) % 9) for i in range(9)] + [(0, 4)])
graphs['C5_plus_pendant'] = (6, [(i, (i + 1) % 5) for i in range(5)] + [(0, 5)])
graphs['C7_plus_vertex_on_0_2'] = (8, [(i, (i + 1) % 7) for i in range(7)] + [(0, 7), (2, 7)])
for trial in range(3):
    n = 11
    graphs['random_sparse%d_n11' % trial] = (n, [(i, j) for i in range(n) for j in range(i + 1, n) if rng.random() < 0.3])
g6['non_vertex_transitive'] = {}
for name, (n, edges) in graphs.items():
    th = theta_lovasz(n, edges)
    t, M = hull_sdp(n, edges)
    Mpsd = (M + M.T) / 2
    w, V = np.linalg.eigh(Mpsd)
    Mpsd = V @ np.diag(np.maximum(w, 0)) @ V.T
    val, p = wolfe_min_norm(Mpsd)
    g6['non_vertex_transitive'][name] = {'1/theta': 1 / th, 't_hull': float(t), 'min_simplex_at_M': val,
                                         'rel_diff_t': abs(t * th - 1), 'rel_diff_min': abs(val * th - 1)}
    ok6 &= abs(t * th - 1) < 1e-6 and abs(val * th - 1) < 1e-5
print('G-6 (b) non-vertex-transitive:', {k: (round(v['1/theta'], 8), round(v['t_hull'], 8), round(v['min_simplex_at_M'], 8)) for k, v in g6['non_vertex_transitive'].items()})
g6['all_ok'] = ok6
OUT['G-6'] = g6

# --------------------------------------------------------------------------------------------------- G-23
g23 = {'trials': []}
ok23 = True
for trial in range(30):
    n1, n2 = int(rng.integers(3, 8)), int(rng.integers(3, 8))
    d1, d2 = int(rng.integers(2, 6)), int(rng.integers(2, 6))
    V1 = rng.standard_normal((d1, n1)) + (0.6 + trial % 3) * rng.standard_normal((d1, 1))
    V2 = rng.standard_normal((d2, n2)) + (0.6 + trial % 3) * rng.standard_normal((d2, 1))
    W1, W2 = V1.T @ V1, V2.T @ V2
    m1, _ = wolfe_min_norm(W1)
    m2, _ = wolfe_min_norm(W2)
    m12, p12 = wolfe_min_norm(np.kron(W1, W2))
    # independent certificate of the lower bound: handle vectors c, d from the nearest points
    g23['trials'].append({'n': [n1, n2], 'min_entry': [float(W1.min()), float(W2.min())], 'm1m2': m1 * m2, 'm12': m12,
                          'rel': abs(m12 - m1 * m2) / max(m1 * m2, 1e-300)})
    ok23 &= abs(m12 - m1 * m2) <= 1e-9 * max(1.0, m1 * m2) + 1e-12
# an indefinite example to show the statement is sharp: C7 at s = 3/5, n = 2 (S20 value vs m1^2)
s = 0.6
A7 = np.array([[1.0 if (i - j) % 7 in (1, 6) else 0.0 for j in range(7)] for i in range(7)])
W7 = np.eye(7) + s * A7
best1 = min((np.linalg.solve(W7[np.ix_(S, S)], np.ones(len(S))) for k in range(1, 8) for S in itertools.combinations(range(7), k)
             if np.all(np.linalg.eigvalsh(W7[np.ix_(S, S)]) > 0)), key=lambda z: -z.sum() if np.all(z > 0) else 0)
S20 = [0, 4, 5, 7, 9, 16, 17, 18, 20, 22, 23, 24, 27, 31, 33, 35, 36, 40, 44, 45]
W2 = np.kron(W7, W7)
z = np.linalg.solve(W2[np.ix_(S20, S20)], np.ones(20))
g23['C7_3/5'] = {'m1': 1 / best1.sum(), 'm1_sq': (1 / best1.sum()) ** 2, 'm_S20': 1 / z.sum(), 'S20_weights_positive': bool(np.all(z > 0))}
g23['all_ok'] = ok23 and g23['C7_3/5']['m_S20'] < g23['C7_3/5']['m1_sq']
OUT['G-23'] = g23
pos = [t for t in g23['trials'] if t['m1m2'] > 1e-9]
g23['num_trials_with_positive_m1m2'] = len(pos)
g23['max_rel_diff_positive_cases'] = max(t['rel'] for t in pos) if pos else None
g23['max_abs_diff_all'] = max(abs(t['m12'] - t['m1m2']) for t in g23['trials'])
print('G-23 %d of 30 PSD pairs with m1 m2 > 0: max rel diff %.2e; max abs diff over all 30: %.2e' % (len(pos), g23['max_rel_diff_positive_cases'], g23['max_abs_diff_all']),
      'C7 3/5:', g23['C7_3/5'], 'ALL', g23['all_ok'])

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'geometry_adv_convex.json'), 'w') as fh:
    json.dump(OUT, fh, indent=1, default=float)
print('wrote geometry_adv_convex.json')
