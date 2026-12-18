#!/usr/bin/env python3
"""COMPLEX seat, item 3 (exact): the Lee-Yang / hard-core reading of det W_SS for general supports.

For S a set of states of Z7^n, G[S] the induced subgraph of the strong power C7^(x)n and a(x,y) the number of
adjacent coordinates, the permutation expansion of det W_SS (Sachs) is the partition function of a hard-core gas of
polymers on G[S]: polymers are edges e (activity -s^(2 a(e))) and cycles C of length >= 3 (activity
2 (-1)^(|C|-1) s^(a(C)), a(C) = sum of a over the edges of C); polymers must be vertex-disjoint.
If G[S] is a forest only edges occur and this is the multivariate independence polynomial of the line graph L(G[S])
at activities -s^(2 a(e)) (for n = 1 paths: I(P_(k-1); -s^2), checked in complex_galois.py).
This script checks the polymer identity exactly on random supports (n = 2 and n = 3), counts how often det W_SS has
non-real roots, and records the smallest |root| (for n = 1 every root has |s| >= 1/2, the s-image of Shearer's disc).
Polynomials are integer coefficient dicts (exponent -> coefficient); det is computed by exact fraction-free Bareiss
over Z[s] (numpy object arrays of these dicts are avoided: plain Python lists).
Run: PYTHONDONTWRITEBYTECODE=1 python -B -W error complex_leeyang.py > complex_leeyang.out.txt
"""
import itertools
import json
from pathlib import Path

import numpy as np
import sympy as sp

s = sp.symbols('s')
rng = np.random.default_rng(1218)
OUT = {}


def a_of(x, y):
    a = 0
    for u, v in zip(x, y):
        d = (u - v) % 7
        if d in (1, 6):
            a += 1
        elif d:
            return None
    return a


# ---- integer polynomials as dicts ----
def padd(P, Q, c=1):
    R = dict(P)
    for k, v in Q.items():
        R[k] = R.get(k, 0) + c * v
        if R[k] == 0:
            del R[k]
    return R


def pmul(P, Q):
    R = {}
    for i, a in P.items():
        for j, b in Q.items():
            R[i + j] = R.get(i + j, 0) + a * b
    return {k: v for k, v in R.items() if v}


def pdiv_exact(P, Q):
    """Exact division of integer polynomials (Bareiss guarantees exactness)."""
    P = dict(P)
    dq = max(Q)
    lq = Q[dq]
    out = {}
    while P:
        dp = max(P)
        c, r = divmod(P[dp], lq)
        assert r == 0
        out[dp - dq] = c
        P = padd(P, {k + dp - dq: v for k, v in Q.items()}, -c)
    return out


def det_bareiss(M):
    M = [row[:] for row in M]
    n = len(M)
    prev = {0: 1}
    sign = 1
    for k in range(n - 1):
        if not M[k][k]:
            sw = next((r for r in range(k + 1, n) if M[r][k]), None)
            if sw is None:
                return {}
            M[k], M[sw] = M[sw], M[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = pdiv_exact(padd(pmul(M[i][j], M[k][k]), pmul(M[i][k], M[k][j]), -1), prev)
        prev = M[k][k]
    d = M[n - 1][n - 1]
    return {k: sign * v for k, v in d.items()}


def det_poly(S):
    k = len(S)
    M = [[({} if a_of(S[i], S[j]) is None else {a_of(S[i], S[j]): 1}) for j in range(k)] for i in range(k)]
    return det_bareiss(M)


def simple_cycles(S, adj):
    k = len(S)
    cyc = []

    def dfs(start, cur, path, used, aexp):
        for nb in adj[cur]:
            if nb == start and len(path) >= 3:
                if path[1] < path[-1]:
                    cyc.append((frozenset(path), aexp + a_of(S[cur], S[start]), len(path)))
            elif nb > start and nb not in used:
                used.add(nb)
                path.append(nb)
                dfs(start, nb, path, used, aexp + a_of(S[cur], S[nb]))
                path.pop()
                used.discard(nb)
    for st in range(k):
        dfs(st, st, [st], {st}, 0)
    return cyc


def polymer_Z(S):
    k = len(S)
    adj = {i: [j for j in range(k) if j != i and a_of(S[i], S[j]) is not None] for i in range(k)}
    by_min = {}
    for i in range(k):
        for j in adj[i]:
            if i < j:
                by_min.setdefault(i, []).append((frozenset((i, j)), {2 * a_of(S[i], S[j]): -1}))
    cycles = simple_cycles(S, adj)
    for vs, aexp, ln in cycles:
        by_min.setdefault(min(vs), []).append((vs, {aexp: 2 * (-1) ** (ln - 1)}))
    memo = {}

    def Z(free):
        if not free:
            return {0: 1}
        if free in memo:
            return memo[free]
        v = min(free)
        tot = Z(free - {v})
        for vs, act in by_min.get(v, []):
            if vs <= free:
                tot = padd(tot, pmul(act, Z(free - vs)))
        memo[free] = tot
        return tot
    return Z(frozenset(range(k))), len(cycles)


def is_forest(S):
    k = len(S)
    parent = list(range(k))

    def f(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for i in range(k):
        for j in range(i + 1, k):
            if a_of(S[i], S[j]) is not None:
                ri, rj = f(i), f(j)
                if ri == rj:
                    return False
                parent[ri] = rj
    return True


def to_sympy(P):
    return sum(v * s ** k for k, v in P.items())


def roots_of(P):
    out = []
    for f, e in sp.factor_list(to_sympy(P))[1]:
        if sp.degree(f, s) > 0:
            out += [complex(r) for r in sp.Poly(f, s).nroots(n=25, maxsteps=400)] * int(e)
    return out


def random_support(n, size, window):
    cells = list(itertools.product(range(window), repeat=n))
    idx = rng.choice(len(cells), size=size, replace=False)
    return [cells[i] for i in idx]


stats = {}
for n, sizes, trials, window in ((2, range(2, 10), 30, 4), (3, range(2, 8), 20, 3)):
    nonreal, tested, minroot, forests, cyc_total = 0, 0, (np.inf, None), 0, 0
    for size in sizes:
        for _ in range(trials):
            S = random_support(n, size, window)
            d = det_poly(S)
            Zp, ncyc = polymer_Z(S)
            assert d == Zp, S
            tested += 1
            cyc_total += ncyc
            if is_forest(S):
                forests += 1
                assert ncyc == 0
            if d and max(d) > 0:
                rts = roots_of(d)
                if any(abs(r.imag) > 1e-12 for r in rts):
                    nonreal += 1
                mr = min(abs(r) for r in rts)
                if mr < minroot[0]:
                    minroot = (mr, S)
    stats[n] = {'supports_tested': tested, 'polymer_identity_exact': True, 'forests': forests, 'cycles_seen': cyc_total,
                'with_nonreal_roots': nonreal, 'min_abs_root': minroot[0], 'min_abs_root_support': minroot[1]}
    print('n=%d: det W_SS = polymer partition function, exactly, on all %d random supports (%d cycles enumerated; %d forests,'
          ' where it is the line-graph independence polynomial); %d have non-real roots; smallest |root| = %.6f (support %s)'
          % (n, tested, cyc_total, forests, nonreal, minroot[0], minroot[1]), flush=True)
OUT['random_supports'] = stats

ex = {}
for lab, S in (('diagonal pair (a=2)', [(0, 0), (1, 1)]), ('L-shape', [(0, 0), (1, 0), (0, 1)]),
               ('2x2 block (K4)', [(0, 0), (0, 1), (1, 0), (1, 1)]), ('bent P5 (q1 threshold)', [(0, 0), (0, 1), (0, 2), (1, 3), (2, 3)]),
               ('triangle-fork (q2, q3 thresholds)', [(0, 0), (1, 1), (1, 2), (1, 3), (2, 1)]),
               ('pinwheel component of S20 (8 cells)', [(1, 2), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (3, 3), (4, 3)])):
    d = det_poly(S)
    Zp, ncyc = polymer_Z(S)
    assert d == Zp
    rts = sorted(roots_of(d), key=lambda z: (abs(z), z.real))
    ex[lab] = {'det': str(sp.factor(to_sympy(d))), 'cycles': ncyc, 'roots': [[z.real, z.imag] for z in rts]}
    print('  %-36s det = %-44s (%d cycles)  roots: %s' % (lab, sp.factor(to_sympy(d)), ncyc, ', '.join(
        ('%.4f' % z.real) if abs(z.imag) < 1e-12 else '%.4f%+.4fi' % (z.real, z.imag) for z in rts)), flush=True)
OUT['examples'] = ex

best = {2: (np.inf, None, None), 3: (np.inf, None, None)}
for n, window in ((2, 4), (3, 3)):
    for _ in range(120):
        size = int(rng.integers(6, 12))
        S = random_support(n, size, window)
        d = det_poly(S)
        if not d or max(d) == 0:
            continue
        rts = roots_of(d)
        mr = min(abs(r) for r in rts)
        if mr < best[n][0]:
            best[n] = (mr, S, [r for r in rts if abs(abs(r) - mr) < 1e-9])
    print('n=%d, 120 random supports of size 6..11: smallest |zero of det W_SS| = %.6f at %s (support %s)' % (
        n, best[n][0], ['%.4f%+.4fi' % (z.real, z.imag) for z in best[n][2]], best[n][1]), flush=True)
OUT['min_modulus_larger'] = {str(k): {'min_abs': v[0], 'support': v[1]} for k, v in best.items()}
Path(__file__).with_suffix('.json').write_text(json.dumps(OUT, indent=1, default=str) + '\n')
print('wrote', Path(__file__).with_suffix('.json').name)
