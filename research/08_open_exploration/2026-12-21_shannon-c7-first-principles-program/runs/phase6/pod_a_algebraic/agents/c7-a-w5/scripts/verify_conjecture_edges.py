#!/usr/bin/env python3
"""Verify w3 top-k singular-product conjecture on extremes/edge cases:
  identity M=I (product=1 exactly), rank-deficient split-clique strata,
  tI edge-block family, rational similarity D N7 D^-1, random 0/1 and
  small-integer d=2 representations; also record negative random scans.
Exact intervals via topk_certifier (Fraction/Sturm); numeric scans for negatives.
"""
import sys, os, json, math
from fractions import Fraction as F
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import topk_certifier as tc

Q = 7
THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def inv_int_blocks(blocks):
    Di = [[F(0)] * 14 for _ in range(14)]
    for v in range(7):
        B = blocks[v]
        det = B[0][0] * B[1][1] - B[0][1] * B[1][0]
        Bi = [[B[1][1] / det, -B[0][1] / det], [-B[1][0] / det, B[0][0] / det]]
        for a in range(2):
            for b in range(2): Di[2 * v + a][2 * v + b] = Bi[a][b]
    return Di


def build_D(blocks):
    D = [[F(0)] * 14 for _ in range(14)]
    for v in range(7):
        for a in range(2):
            for b in range(2): D[2 * v + a][2 * v + b] = blocks[v][a][b]
    return D


def main():
    out = {'theta': THETA, 'conjecture': 'prod_{i=1}^{ceil(7d/2)} sigma_i(M) >= 1 for every d-representation of C7'}
    # 1. identity
    ident = {}
    for d in [1, 2, 3]:
        M = tc.identity_F(d)
        r = tc.topk_interval(M, d, bits=30)
        ident[f'd{d}'] = {'k': r['k'], 'rank': r['rank'],
                          'product_lower_float': r['product_lower_float'],
                          'product_upper_float': r['product_upper_float'],
                          'contains_1': r['contains_1'],
                          'exact_note': 'singular values all 1 -> top-k product exactly 1'}
    out['identity'] = ident
    # 2. N7
    r = tc.topk_interval(tc.N7_F(), 2, bits=35)
    out['N7_d2'] = {'k': r['k'], 'rank': r['rank'], 'product_lower_float': r['product_lower_float'],
                    'product_upper_float': r['product_upper_float'], 'certified_ge_1': r['certified_ge_1'],
                    'exact_note': 'singular values 2 (x7),0 (x7): top7 product 128'}
    # 3. rank-deficient split clique strata
    split = {}
    for k in range(8):
        M = tc.split_clique_F(k)
        r = tc.topk_interval(M, 2, bits=28)
        split[f'k{k}'] = {'rank': r['rank'], 'k': r['k'],
                          'product_lower_float': r['product_lower_float'],
                          'product_upper_float': r['product_upper_float'],
                          'contains_1': r['contains_1'], 'certified_ge_1': r['certified_ge_1'],
                          'exact_note': f'singular values 2^(x{7-k}),1^(x{2*k}),0; top7 product 2^{7-k}' if k < 7 else 'identity: product1'}
    out['split_clique_rank_strata'] = split
    # 4. tI edge-block family exact samples + numeric scan
    tI_exact = {}
    for d in [1, 2, 3]:
        for t in [F(1, 10), F(1, 5), F(1, 2), F(-1, 5), F(2)]:
            r = tc.topk_interval(tc.tI_F(d, t), d, bits=24)
            tI_exact[f'd{d}_t{t}'] = {'product_lower_float': r['product_lower_float'],
                                       'product_upper_float': r['product_upper_float'],
                                       'certified_ge_1': r['certified_ge_1'],
                                       'certified_below_1': r['certified_below_1']}
    out['tI_exact_samples'] = tI_exact
    # numeric complex t scan
    A = np.zeros((7, 7))
    for i in range(7): A[i, (i + 1) % 7] = A[i, (i - 1) % 7] = 1
    eig = np.linalg.eigvalsh(A)
    ts = np.linspace(-3, 3, 601)
    tI_scan = {}
    for d in [1, 2, 3, 4, 5]:
        k = (7 * d + 1) // 2
        best = (1e9, None)
        for tt in ts:
            vals = np.repeat(np.abs(1 + tt * eig), d)
            pr = float(np.prod(np.sort(vals)[::-1][:k]))
            if pr < best[0]: best = (pr, float(tt))
        tI_scan[f'd{d}'] = {'grid_min_product': best[0], 'at_t': best[1], 'attained_at_identity_t0': abs(best[1]) < 1e-12}
    out['tI_scan_real_t'] = tI_scan
    # 5. rational similarity D N7 D^-1 (rank7 d=2)
    rng = np.random.default_rng(99)
    sims = {}
    for trial in range(2):
        blocks = []
        for v in range(7):
            while True:
                vals = [int(rng.integers(-2, 3)) for _ in range(4)]
                det = vals[0] * vals[3] - vals[1] * vals[2]
                if det in (1, -1):
                    blocks.append([[F(vals[0]), F(vals[1])], [F(vals[2]), F(vals[3])]]); break
        D = build_D(blocks); Di = inv_int_blocks(blocks)
        M = matmul(matmul(D, tc.N7_F()), Di)
        r = tc.topk_interval(M, 2, bits=25)
        sims[str(trial)] = {'product_lower_float': r['product_lower_float'],
                            'product_upper_float': r['product_upper_float'],
                            'certified_ge_1': r['certified_ge_1'],
                            'rank': r['rank']}
    out['rational_similarity_DN7Dinv'] = sims
    # 6. random 0/1 and small-integer d=2 scans (numeric)
    allowed = []
    for i in range(Q):
        j = (i + 1) % Q
        for a in range(2):
            for b in range(2): allowed.append((i * 2 + a, j * 2 + b))
    ALLOWED = sorted(set(allowed) | {(j, i) for i, j in allowed})
    def build(vals):
        M = np.zeros((14, 14))
        for v in range(Q): M[2 * v:2 * v + 2, 2 * v:2 * v + 2] = np.eye(2)
        for k, pos in enumerate(ALLOWED): M[pos] = vals[k]
        return M
    rng2 = np.random.default_rng(123)
    r01 = {'n': 3000, 'min_product': 1e9, 'n_below1': 0}
    for t in range(3000):
        if t == 0:
            vals = np.zeros(len(ALLOWED))
        else:
            bits = rng2.integers(0, 2, size=len(ALLOWED))
            vals = bits.astype(float)
        sv = np.linalg.svd(build(vals), compute_uv=False); sv = np.sort(sv)[::-1]
        pr = float(np.prod(sv[:7]))
        if pr < r01['min_product']: r01['min_product'] = pr
        if pr < 1 - 1e-9: r01['n_below1'] += 1
    out['random_01_d2_scan'] = r01
    rint = {'n': 3000, 'min_product': 1e9, 'n_below1': 0}
    for t in range(3000):
        scale = float(rng2.choice([0.05, 0.1, 0.2, 0.5]))
        vals = rng2.integers(-2, 3, size=len(ALLOWED)).astype(float) * scale if t % 2 else rng2.normal(size=len(ALLOWED)) * scale
        sv = np.linalg.svd(build(vals), compute_uv=False); sv = np.sort(sv)[::-1]
        pr = float(np.prod(sv[:7]))
        if pr < rint['min_product']: rint['min_product'] = pr
        if pr < 1 - 1e-9: rint['n_below1'] += 1
    out['random_small_integer_d2_scan'] = rint
    out['summary'] = {
        'identity_contains1': all(v['contains_1'] for v in ident.values()),
        'N7_certified_ge1': out['N7_d2']['certified_ge_1'],
        'split_all_certified_ge1': all(v['certified_ge_1'] for v in split.values()),
        'tI_exact_any_below1': any(v['certified_below_1'] for v in tI_exact.values()),
        'tI_scan_any_below1': any(v['grid_min_product'] < 1 - 1e-9 for v in tI_scan.values()),
        'sim_any_below1': any(not v['certified_ge_1'] for v in sims.values()),
        'random_any_below1': bool(r01['n_below1'] or rint['n_below1']),
    }
    print(json.dumps(out['summary'], indent=2), flush=True)
    with open(sys.argv[sys.argv.index('--out') + 1], 'w') as f:
        json.dump(out, f, indent=2)


if __name__ == '__main__':
    main()
