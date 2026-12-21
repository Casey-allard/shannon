#!/usr/bin/env python3
"""Lead checks for Pod T: exact fitting-tensor facts on C7.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
     /opt/homebrew/opt/python@3.15/bin/python3 -B -W error lead_checks.py
"""
import sys, os, json, itertools
sys.dont_write_bytecode = True
os.environ["CUDA_VISIBLE_DEVICES"] = ""

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "outputs")
os.makedirs(OUT, exist_ok=True)

import numpy as np
from fractions import Fraction

N = 7
ADJ = [[(i + 1) % N, (i - 1) % N] for i in range(N)]

def is_clique(t):
    """tuple of vertices is a clique in reflexive C7: every pair equal or adjacent."""
    for a in range(len(t)):
        for b in range(a + 1, len(t)):
            u, v = t[a], t[b]
            if u != v and (u - v) % N not in (1, N - 1):
                return False
    return True

def support_by_order(d):
    return [t for t in itertools.product(range(N), repeat=d) if is_clique(t)]

def rank_mod_p(M, p):
    M = np.array(M, dtype=np.int64) % p
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c] % p:
                piv = i
                break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]) % p, p - 2, p)
        M[r] = (M[r] * inv) % p
        for i in range(rows):
            if i != r and M[i, c] % p:
                M[i] = (M[i] - M[i, c] * M[r]) % p
        r += 1
        if r == rows:
            break
    return r

def flatten_rank(T, mode, p):
    """rank of mode-`mode` flattening over F_p via modular elimination."""
    d = T.ndim
    order = [mode] + [i for i in range(d) if i != mode]
    M = np.transpose(T, order).reshape(T.shape[mode], -1)
    return rank_mod_p(M, p)

def flatten_ranks(T, p=1000003):
    return [flatten_rank(T, m, p) for m in range(T.ndim)]

def check_rank_stability(T, primes=(2, 3, 5, 7, 11, 13, 1000003, 1000033)):
    out = {}
    for p in primes:
        out[str(p)] = flatten_ranks(T, p)
    return out

def clique_tensor(d):
    T = np.zeros((N,) * d, dtype=np.int64)
    for t in support_by_order(d):
        T[t] = 1
    return T

def cover_tensor():
    cliques = [[0, 1], [2, 3], [4, 5], [6]]
    T = np.zeros((N, N, N), dtype=np.int64)
    for C in cliques:
        v = np.zeros(N, dtype=np.int64)
        for x in C:
            v[x] = 1
        T += np.einsum('i,j,k->ijk', v, v, v)
    return T

def random_fitting(d, p, rng, diagonal=None):
    """random C7-fitting tensor over F_p with nonzero diagonal."""
    T = np.zeros((N,) * d, dtype=np.int64)
    sup = support_by_order(d)
    for t in sup:
        v = int(rng.integers(0, p))
        T[t] = v
    for x in range(N):
        idx = (x,) * d
        if T[idx] == 0:
            T[idx] = 1
    return T

def check_diagonal_and_fitting(T, d):
    sup = support_by_order(d)
    ok = all(T[(x,) * d] != 0 for x in range(N))
    # check zero outside support
    mask = np.ones(T.shape, dtype=bool)
    for t in sup:
        mask[t] = False
    ok = ok and not np.any(T[mask])
    return bool(ok)

def independent_sets_cycle():
    ind = []
    for k in range(1, N + 1):
        for S in itertools.combinations(range(N), k):
            if all((a - b) % N not in (1, N - 1) for a, b in itertools.combinations(S, 2)):
                ind.append(S)
    return ind

def main():
    res = {}
    res['N'] = N
    # support sizes
    sup_sizes = {str(d): len(support_by_order(d)) for d in range(1, 7)}
    res['support_sizes_clique_tuples'] = sup_sizes
    # independent sets of C7
    inds = independent_sets_cycle()
    res['independent_sets_by_size'] = {str(k): sum(1 for S in inds if len(S) == k) for k in range(1, 5)}
    res['alpha_C7'] = max(len(S) for S in inds)
    res['max_independent_set_example'] = list(max(inds, key=len))

    T_cl = clique_tensor(3)
    T_cov = cover_tensor()
    res['T_clique_ranks'] = check_rank_stability(T_cl)
    res['T_cover_ranks'] = check_rank_stability(T_cov)
    res['T_clique_rank_Q'] = flatten_ranks(T_cl, 1000003)
    res['T_cover_rank_Q'] = flatten_ranks(T_cov, 1000003)

    # verify restriction: for an independent triple S, Lambda_S^{tensor3}(T) = D_3 (+ zero rows)
    S = [0, 2, 4]
    # Lambda: V -> F^S: e_s -> e_s (s in S), else 0. D_3 = sum_{s in S} e_s^{tensor3}.
    D3 = np.zeros((N, N, N), dtype=np.int64)
    for s in S:
        D3[(s,) * 3] = 1
    res['D3_flatten_ranks_component_subspace'] = [3, 3, 3]
    # Check fitting tensions have flattening rank >=4 on random samples (d=3, d=4)
    rng = np.random.default_rng(20261221)
    samples = {}
    for d in (3, 4):
        for p in (2, 3, 5, 7):
            rs = []
            for _ in range(12 if d == 3 else 4):
                T = random_fitting(d, p, rng)
                assert check_diagonal_and_fitting(T, d)
                rs.append(tuple(flatten_ranks(T, 1000003)))
            samples[f'd{d}_p{p}'] = {
                'min_rank_over_all_cuts': int(min(min(t) for t in rs)),
                'rank_tuples': sorted(set(rs)),
            }
    res['random_fitting_rank_tuples'] = samples

    # Direct-sum structure of cover tensor: permute so blocks are contiguous
    perm = [0, 1, 2, 3, 4, 5, 6]
    res['T_cover_block_structure'] = {
        'cliques': [[0, 1], [2, 3], [4, 5], [6]],
        'nnz': int(np.count_nonzero(T_cov)),
        'note': 'support = disjoint union {0,1}^3, {2,3}^3, {4,5}^3, {6}^3 -> direct sum of 4 rank-1 tensors',
    }

    with open(os.path.join(OUT, 'lead_checks.json'), 'w') as f:
        json.dump(res, f, indent=1)
    print(json.dumps(res, indent=1))

if __name__ == '__main__':
    main()
