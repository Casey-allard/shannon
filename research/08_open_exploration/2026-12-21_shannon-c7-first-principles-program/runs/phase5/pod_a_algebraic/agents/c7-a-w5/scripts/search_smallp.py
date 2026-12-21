#!/usr/bin/env python3
"""Independent small-p (p<0.1238) search for explicit integer/rational d=2
representations of C7 with G_p<theta; d=1 real fitting search; rank-minimal
strata (rank7 N7 and split-clique rank8..14).  All found values > theta.
Writes outputs/search_smallp.json."""
import sys, os, json, math, random, time
import numpy as np
from scipy.optimize import minimize

THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
PS = [0.02, 0.05, 0.08, 0.1, 0.12, 0.1238]
Q = 7

def gp(M, p, d):
    s = np.linalg.svd(M, compute_uv=False)
    mx = s.max() if s.size else 1.0
    s = s[s > 1e-9 * mx]
    return float(np.sum(s ** p) / d)

def search_d1():
    EDGES = [(i, (i + 1) % Q) for i in range(Q)]
    def build(x):
        M = np.eye(Q); k = 0
        for (i, j) in EDGES:
            M[i, j] = x[k]; M[j, i] = x[k + 1]; k += 2
        return M
    def objgrad(x, p, eps):
        M = build(x); U, s, Vt = np.linalg.svd(M, full_matrices=False)
        if eps > 0:
            val = float(np.sum((s * s + eps * eps) ** (p / 2)))
            w = p * s * (s * s + eps * eps) ** (p / 2 - 1)
        else:
            mx = s.max(); mask = s > 1e-12 * mx
            val = float(np.sum(s[mask] ** p)); w = np.zeros_like(s); w[mask] = p * s[mask] ** (p - 1)
        G = (U * w) @ Vt; g = np.zeros(14); k = 0
        for (i, j) in EDGES:
            g[k] = G[i, j]; g[k + 1] = G[j, i]; k += 2
        return val, g
    rng = np.random.default_rng(123); out = {}
    for p in [0.05, 0.1, 0.12, 0.1238]:
        best = (1e9, None)
        for trial in range(10):
            x = rng.normal(size=14) * 10 ** rng.uniform(-2, 1)
            for eps in [1e-2, 1e-4, 1e-6, 1e-8, 0.0]:
                r = minimize(lambda z: objgrad(z, p, eps), x, jac=True, method='L-BFGS-B', options={'maxiter': 150, 'ftol': 1e-15})
                x = r.x
            val = objgrad(x, p, 0.0)[0]
            if val < best[0]: best = (val, x.copy())
        out[str(p)] = {'best_d1_real': best[0], 'above_theta': bool(best[0] > THETA)}
        print('d1 p', p, best[0], flush=True)
    return out

def search_01_d2():
    allowed = []
    for i in range(Q):
        j = (i + 1) % Q
        for a in range(2):
            for b in range(2):
                allowed.append((i * 2 + a, j * 2 + b))
    ALLOWED = sorted(set(allowed) | {(j, i) for i, j in allowed})
    def build(bits):
        M = np.zeros((14, 14))
        for v in range(Q): M[2 * v:2 * v + 2, 2 * v:2 * v + 2] = np.eye(2)
        for k, pos in enumerate(ALLOWED):
            if bits >> k & 1: M[pos] = 1.0
        return M
    def val(bits, p):
        return gp(build(bits), p, 2)
    N = np.zeros((14, 14))
    for i in range(Q):
        a = 2 * i; b = 2 * ((i + 1) % Q) + 1; N[a, b] = N[b, a] = 1
    bN = 0
    for k, pos in enumerate(ALLOWED):
        if abs(N[pos]) > 0.5: bN |= 1 << k
    out = {'n_allowed_offdiag_bits': len(ALLOWED), 'N7_n_ones': bin(bN).count('1'), 'results': {}}
    rng = random.Random(11)
    for p in PS:
        best = (val(bN, p), bN)
        # greedy from N7
        cv, cur = best
        improved = True
        while improved:
            improved = False
            for k in range(len(ALLOWED)):
                nb = cur ^ (1 << k); vv = val(nb, p)
                if vv < cv - 1e-12: cv = vv; cur = nb; improved = True
        best = (cv, cur)
        # random restarts greedy (limited)
        for t in range(20):
            bits = rng.getrandbits(len(ALLOWED)); cv2 = val(bits, p)
            for step in range(30):
                bestnb = None; bv = cv2
                for k in rng.sample(range(len(ALLOWED)), 14):
                    nb = bits ^ (1 << k); vv = val(nb, p)
                    if vv < bv: bv = vv; bestnb = nb
                if bestnb is None: break
                bits = bestnb; cv2 = bv
            if cv2 < best[0] - 1e-12: best = (cv2, bits)
        out['results'][str(p)] = {'best_Gp': best[0], 'n_ones': bin(best[1]).count('1'),
                                  'above_theta': bool(best[0] > THETA)}
        print('01 d2 p', p, best[0], 'ones', bin(best[1]).count('1'), flush=True)
    return out

def rank_strata():
    """Explicit integer d=2 rank strata from clique-pair N7 and splitting
    k matched pairs into two singletons (rank 7+k, singular values 2^(7-k),1^(2k))."""
    out = {}
    for k in range(0, 8):
        M = np.zeros((14, 14))
        for v in range(Q): M[2 * v:2 * v + 2, 2 * v:2 * v + 2] = np.eye(2)
        # N7 has 7 matched ordered pair blocks; implement via clique pairs
        # P_i={(i,0),(i+1,1)} contributes ones at (2i,2(i+1)+1) etc; split first k
        for i in range(Q - k):
            a = 2 * i; b = 2 * ((i + 1) % Q) + 1
            M[a, b] += 1; M[b, a] += 1
        # verify representation structure
        ok = True
        for v in range(Q):
            if not np.allclose(M[2 * v:2 * v + 2, 2 * v:2 * v + 2], np.eye(2)): ok = False
        out[str(k)] = {'rank': 7 + k, 'singular_values': sorted([float(x) for x in np.linalg.svd(M, compute_uv=False) if x > 1e-9], reverse=True),
                       'profile': {str(p): gp(M, p, 2) for p in PS},
                       'min_over_p': min(gp(M, p, 2) for p in PS), 'all_above_theta': all(gp(M, p, 2) > THETA for p in PS)}
    return out

def main():
    t0 = time.time()
    out = {'theta': THETA, 'p_grid': PS}
    out['d1_real_fitting_search'] = search_d1()
    out['d2_01_local_search'] = search_01_d2()
    out['rank_strata_d2_clique_split'] = rank_strata()
    # any candidate below theta?
    cands = []
    for p, v in out['d1_real_fitting_search'].items(): cands.append(('d1', p, v['best_d1_real']))
    for p, v in out['d2_01_local_search']['results'].items(): cands.append(('d2_01', p, v['best_Gp']))
    for k, v in out['rank_strata_d2_clique_split'].items():
        for p, val in v['profile'].items(): cands.append((f'rank{v["rank"]}', p, val))
    out['min_all_tested'] = min(c[2] for c in cands)
    out['any_below_theta'] = bool(out['min_all_tested'] < THETA)
    out['time_s'] = round(time.time() - t0, 2)
    print('SUMMARY', out['min_all_tested'], out['any_below_theta'], out['time_s'], flush=True)
    with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
        json.dump(out, f, indent=2)

if __name__ == '__main__':
    main()
