#!/usr/bin/env python3
"""Phase-6 independent optimization/search for:
  (A) top-k singular product conjecture: prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1
      for every d-representation M of C7;
  (B) G_p(C7) at small p (p<0.1238): values of structured/random rational matrices.
Families: identity, N7 clique witness, split-clique rank strata, tI edge blocks,
random 0/1/small-integer, real L-BFGS of sum log top-k sigma, complex L-BFGS,
d=2 0/1 local search for G_p.
All claims exact where marked; optimization results numerical unless rational
matrices are separately certified by topk_certifier."""
import sys, os, json, math, time, random
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import topk_certifier as tc

THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
Q = 7
PAIRS = []
for i in range(Q):
    PAIRS += [(i, (i + 1) % Q), (i, (i - 1) % Q)]
PS = [0.02, 0.05, 0.1, 0.1238]


def build_real(x, d):
    M = np.zeros((Q * d, Q * d))
    for v in range(Q): M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
    k = 0
    for (i, j) in PAIRS:
        M[i * d:(i + 1) * d, j * d:(j + 1) * d] = x[k:k + d * d].reshape(d, d); k += d * d
    return M


def topk_grad_real(x, d):
    M = build_real(x, d)
    U, s, Vt = np.linalg.svd(M, full_matrices=False)
    k = (Q * d + 1) // 2
    idx = np.argsort(s)[::-1][:k]
    if np.min(s[idx]) <= 1e-12:
        return 1e6, np.zeros_like(x)
    val = float(np.sum(np.log(s[idx])))
    w = np.zeros_like(s); w[idx] = 1.0 / s[idx]
    G = (U * w) @ Vt
    g = np.concatenate([G[i * d:(i + 1) * d, j * d:(j + 1) * d].ravel() for (i, j) in PAIRS])
    return val, g


def build_complex(x, d):
    M = np.zeros((Q * d, Q * d), dtype=complex)
    for v in range(Q): M[v * d:(v + 1) * d, v * d:(v + 1) * d] = np.eye(d)
    k = 0
    for (i, j) in PAIRS:
        n2 = d * d
        blk = (x[k:k + n2] + 1j * x[k + n2:k + 2 * n2]).reshape(d, d)
        M[i * d:(i + 1) * d, j * d:(j + 1) * d] = blk; k += 2 * n2
    return M


def topk_grad_complex(x, d):
    M = build_complex(x, d)
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    k = (Q * d + 1) // 2
    idx = np.argsort(s)[::-1][:k]
    if np.min(s[idx]) <= 1e-12:
        return 1e6, np.zeros_like(x)
    val = float(np.sum(np.log(s[idx])))
    w = np.zeros_like(s); w[idx] = 1.0 / s[idx]
    G = (U * w) @ Vh
    gre = np.concatenate([G[i * d:(i + 1) * d, j * d:(j + 1) * d].real.ravel() for (i, j) in PAIRS])
    gim = np.concatenate([(-G[i * d:(i + 1) * d, j * d:(j + 1) * d].imag).ravel() for (i, j) in PAIRS])
    return val, np.concatenate([gre, gim])


def optimize_topk():
    rng = np.random.default_rng(2026)
    out = {}
    for d in [1, 2, 3]:
        best = (1e9, None, None)
        starts = [('zero', np.zeros(14 * d * d))]
        for sc in [0.05, 0.2, 0.5, 1.0]:
            starts.append((f'rand{sc}', rng.normal(size=14 * d * d) * sc))
        # tI start
        xt = np.zeros(14 * d * d)
        for idx in range(14): xt[idx * d * d:(idx + 1) * d * d] = 0.3 * np.eye(d).ravel()
        starts.append(('tI0.3', xt))
        for tag, x0 in starts:
            r = minimize(lambda z: topk_grad_real(z, d), x0, jac=True, method='L-BFGS-B',
                         options={'maxiter': 250, 'ftol': 1e-15})
            if r.fun < best[0]: best = (float(r.fun), r.x.copy(), tag)
        out[f'd{d}_real'] = {'min_log_product': best[0], 'min_product': float(math.exp(best[0])),
                             'start_tag': best[2], 'below_1': bool(best[0] < -1e-9),
                             'x_norm': float(np.linalg.norm(best[1]))}
        print('topk real d', d, out[f'd{d}_real'], flush=True)
    for d in [1, 2]:
        best = (1e9, None, None)
        starts = [('zero', np.zeros(28 * d * d))]
        for sc in [0.05, 0.2, 0.5]:
            starts.append((f'rand{sc}', rng.normal(size=28 * d * d) * sc))
        for tag, x0 in starts:
            r = minimize(lambda z: topk_grad_complex(z, d), x0, jac=True, method='L-BFGS-B',
                         options={'maxiter': 200, 'ftol': 1e-14})
            if r.fun < best[0]: best = (float(r.fun), r.x.copy(), tag)
        out[f'd{d}_complex'] = {'min_log_product': best[0], 'min_product': float(math.exp(best[0])),
                                'start_tag': best[2], 'below_1': bool(best[0] < -1e-9)}
        print('topk complex d', d, out[f'd{d}_complex'], flush=True)
    return out


def gp_value(M, p, d):
    s = np.linalg.svd(M, compute_uv=False)
    mx = s.max()
    s = s[s > 1e-9 * mx]
    return float(np.sum(s ** p) / d)


def structured_certificates():
    out = {}
    specs = [('identity_d1', tc.identity_F(1), 1), ('identity_d2', tc.identity_F(2), 2),
             ('identity_d3', tc.identity_F(3), 3), ('N7_d2', tc.N7_F(), 2)]
    for k in range(8):
        specs.append((f'split_clique_k{k}_d2', tc.split_clique_F(k), 2))
    for d in [1, 2, 3]:
        for t in [F(1, 10), F(1, 5), F(1, 2), F(-1, 5), F(2)]:
            specs.append((f'tI_d{d}_t{t}', tc.tI_F(d, t), d))
    for label, M, d in specs:
        r = tc.topk_interval(M, d, bits=30)
        out[label] = {'k': r['k'], 'rank': r['rank'],
                      'product_lower_float': r['product_lower_float'],
                      'product_upper_float': r['product_upper_float'],
                      'contains_1': r['contains_1'],
                      'certified_ge_1': r['certified_ge_1'],
                      'certified_below_1': r['certified_below_1']}
    return out


def smallp_01_search():
    """d=2 0/1 local search from N7 for G_p at small p (as in Phase 5)."""
    allowed = []
    for i in range(Q):
        j = (i + 1) % Q
        for a in range(2):
            for b in range(2): allowed.append((i * 2 + a, j * 2 + b))
    ALLOWED = sorted(set(allowed) | {(j, i) for i, j in allowed})
    def build(bits):
        M = np.zeros((14, 14))
        for v in range(Q): M[2 * v:2 * v + 2, 2 * v:2 * v + 2] = np.eye(2)
        for k, pos in enumerate(ALLOWED):
            if bits >> k & 1: M[pos] = 1.0
        return M
    N = np.zeros((14, 14))
    for i in range(Q):
        a = 2 * i; b = 2 * ((i + 1) % Q) + 1; N[a, b] = N[b, a] = 1
    bN = 0
    for k, pos in enumerate(ALLOWED):
        if abs(N[pos]) > 0.5: bN |= 1 << k
    res = {}
    for p in PS:
        bits = bN; cv = gp_value(build(bits), p, 2)
        improved = True
        while improved:
            improved = False
            for k in range(len(ALLOWED)):
                nb = bits ^ (1 << k); vv = gp_value(build(nb), p, 2)
                if vv < cv - 1e-12: cv = vv; bits = nb; improved = True
        res[str(p)] = {'best_Gp': cv, 'above_theta': bool(cv > THETA), 'n_ones': bin(bits).count('1')}
    return res


def main():
    t0 = time.time()
    out = {'theta': THETA, 'p_grid': PS}
    out['structured_topk_certificates'] = structured_certificates()
    print('structured certificates done; any below1:',
          [k for k, v in out['structured_topk_certificates'].items() if v['certified_below_1']], flush=True)
    out['topk_optimization'] = optimize_topk()
    out['smallp_d2_01_local_search'] = smallp_01_search()
    out['summary'] = {
        'any_topk_certified_below_1': any(v['certified_below_1'] for v in out['structured_topk_certificates'].values()),
        'any_topk_opt_below_1': any(v.get('below_1', False) for v in out['topk_optimization'].values()),
        'any_smallp_below_theta': any(v['above_theta'] is False for v in out['smallp_d2_01_local_search'].values()),
        'theta': THETA, 'time_s': round(time.time() - t0, 2),
    }
    print('SUMMARY', out['summary'], flush=True)
    with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
        json.dump(out, f, indent=2)


if __name__ == '__main__':
    main()
