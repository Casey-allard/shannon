#!/usr/bin/env python3
"""Adversarial verification of COMPLEX-seat claims CX-12 (polymer expansion of det W_SS) and CX-13 (complex zeros).
No code shared with ../checks/ or with the seat's verify/verify_complex_*.py.

Methods:
  CX-12  det W_SS at integer points (exact Bareiss) against an independent polymer partition function: my own simple-cycle
         enumeration of the induced strong-product graph G[S] and a memoised hard-core recursion over vertex subsets,
         on 240 random n = 2 and 120 random n = 3 supports (my own sampler) and named shapes.
  CX-13  zeros of det W_SS(s) = det(I + s A1 + s^2 A2 + s^3 A3) as eigenvalues of the companion matrix of the reversed
         matrix polynomial; the seat's four named supports; my own random samples; a half-plane argument at n = 2
         (W normal, spectrum in an open half-plane => every principal submatrix nonsingular); an adversarial local
         search at n = 3 for zeros inside |s| < 1/2.
Run: PYTHONDONTWRITEBYTECODE=1 TMPDIR=/home/callard/shannon/scratch python -B -W error complex_v_leeyang.py
"""
import json
import math
import random
from pathlib import Path

import numpy as np
import sympy as sp

from complex_vlib import det_bareiss, expo, expo_matrix, interp_from_integer_points, states

HERE = Path(__file__).resolve().parent
s = sp.symbols('s')
LOG = []
OUT = {}


def log(msg):
    print(msg, flush=True)
    LOG.append(msg)


def W_int(E, t):
    return [[(t ** a if a is not None else 0) for a in row] for row in E]


def simple_cycles(E):
    """All simple cycles (length >= 3) of the graph with edges where E[i][j] >= 1; each undirected cycle once."""
    k = len(E)
    nbr = [[j for j in range(k) if j != i and E[i][j] is not None] for i in range(k)]
    cycles = []

    def dfs(start, path, onpath):
        u = path[-1]
        for w in nbr[u]:
            if w == start and len(path) >= 3:
                if path[1] < path[-1]:                  # one orientation only
                    cycles.append(list(path))
            elif w > start and w not in onpath:
                onpath.add(w)
                path.append(w)
                dfs(start, path, onpath)
                path.pop()
                onpath.discard(w)

    for v in range(k):
        dfs(v, [v], {v})
    return cycles


def polymer_Z(E, t, cycles):
    k = len(E)
    poly_at = [[] for _ in range(k)]           # polymers indexed by their lowest vertex: (mask, weight)
    for i in range(k):
        for j in range(i + 1, k):
            if E[i][j] is not None:
                poly_at[i].append(((1 << i) | (1 << j), -(t ** (2 * E[i][j]))))
    for C in cycles:
        L = len(C)
        aC = sum(E[C[r]][C[(r + 1) % L]] for r in range(L))
        mask = 0
        for v in C:
            mask |= 1 << v
        poly_at[min(C)].append((mask, 2 * (-1) ** (L - 1) * t ** aC))
    memo = {0: 1}

    def Z(mask):
        if mask in memo:
            return memo[mask]
        v = (mask & -mask).bit_length() - 1
        rest = mask & ~(1 << v)
        tot = Z(rest)
        for pm, w in poly_at[v]:
            if pm & mask == pm:
                tot += w * Z(mask & ~pm)
        memo[mask] = tot
        return tot

    return Z((1 << k) - 1)


def check_polymer(S, n):
    E = expo_matrix(S, n)
    cyc = simple_cycles(E)
    k = len(S)
    D = n * k + 1
    for t in range(D + 1):
        if det_bareiss(W_int(E, t)) != polymer_Z(E, t, cyc):
            return False, len(cyc)
    return True, len(cyc)


def is_forest(E):
    k = len(E)
    edges = sum(1 for i in range(k) for j in range(i + 1, k) if E[i][j] is not None)
    # components
    seen = set()
    comps = 0
    for v in range(k):
        if v in seen:
            continue
        comps += 1
        st = [v]
        seen.add(v)
        while st:
            u = st.pop()
            for w in range(k):
                if w != u and E[u][w] is not None and w not in seen:
                    seen.add(w)
                    st.append(w)
    return edges == k - comps


def zeros_of(S, n):
    """zeros of det(I + sum_a s^a A_a) via the companion matrix of mu^n I + mu^(n-1) A1 + ... + A_n (mu = 1/s)."""
    E = expo_matrix(S, n)
    k = len(S)
    A = [np.array([[1.0 if E[i][j] == a else 0.0 for j in range(k)] for i in range(k)]) for a in range(1, n + 1)]
    C = np.zeros((n * k, n * k))
    for a in range(n):
        C[:k, a * k:(a + 1) * k] = -A[a]
    for a in range(1, n):
        C[a * k:(a + 1) * k, (a - 1) * k:a * k] = np.eye(k)
    mu = np.linalg.eigvals(C)
    mu = mu[np.abs(mu) > 1e-12]
    return 1.0 / mu


def rand_cluster(n, k, rng):
    st = states(n)
    cur = [rng.randrange(7 ** n)]
    while len(cur) < k:
        base = st[rng.choice(cur)]
        nb = tuple((c + rng.choice((-1, 0, 1))) % 7 for c in base)
        j = sum(c * 7 ** (n - 1 - i) for i, c in enumerate(nb))
        if j not in cur:
            cur.append(j)
    return cur


# ======================================================================= CX-12
log('=== CX-12: det W_SS = hard-core gas of dimers (-s^(2a(e))) and cycles (2(-1)^(|C|-1) s^(a(C)))')
rng = random.Random(4242)
OUT['CX-12'] = {}
for n, cnt, (kmin, kmax) in ((2, 240, (2, 12)), (3, 120, (2, 11))):
    good = forests = ncyc = 0
    for _ in range(cnt):
        S = rand_cluster(n, rng.randint(kmin, kmax), rng)
        ok, c = check_polymer(S, n)
        good += ok
        ncyc += c
        forests += is_forest(expo_matrix(S, n))
    log('n = %d: %d random supports, identity exact on %d (cycles enumerated: %d; forests: %d)' % (n, cnt, good, ncyc, forests))
    OUT['CX-12']['n%d' % n] = {'tested': cnt, 'exact': good, 'cycles': ncyc, 'forests': forests}
named = {
    'diagonal pair': ([(0, 0), (1, 1)], 2),
    'L-shape': ([(0, 0), (1, 0), (0, 1)], 2),
    'K4 block': ([(0, 0), (0, 1), (1, 0), (1, 1)], 2),
    'bent P5': ([(0, 0), (1, 0), (2, 0), (3, 1), (3, 2)], 2),
    'triangle-fork': ([(0, 0), (1, 1), (1, 2), (1, 3), (2, 1)], 2),
    'pinwheel (temporal seat)': ([(1, 2), (2, 2), (2, 3), (2, 4), (3, 1), (3, 2), (3, 3), (4, 3)], 2),
    '2x2x2 block (K8)': ([(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)], 3),
}
for nm, (cells, n) in named.items():
    S = [sum(c * 7 ** (n - 1 - i) for i, c in enumerate(t)) for t in cells]
    ok, c = check_polymer(S, n)
    E = expo_matrix(S, n)
    vals = [det_bareiss(W_int(E, t)) for t in range(n * len(S) + 2)]
    co = interp_from_integer_points(vals)
    P = sp.Poly(list(reversed([sp.Rational(x.numerator, x.denominator) for x in co])), s)
    log('  %-26s polymer identity %s (%d cycles); det = %s' % (nm, ok, c, sp.factor(P.as_expr())))
    OUT['CX-12'][nm] = {'ok': ok, 'cycles': c, 'det': str(sp.factor(P.as_expr()))}

# ======================================================================= CX-13
log('\n=== CX-13: complex zeros of det W_SS')
seat = {'n2 first run': ([(1, 3), (2, 3), (3, 3), (0, 3), (0, 1)], 2),
        'n2 larger run': ([(2, 2), (2, 0), (1, 1), (3, 3), (3, 0), (2, 3), (3, 2), (2, 1), (1, 3)], 2),
        'n3 first run': ([(1, 1, 1), (2, 1, 0), (2, 1, 2), (0, 2, 0), (2, 2, 1), (2, 0, 2), (1, 2, 2)], 3),
        'n3 larger run': ([(1, 1, 1), (1, 2, 0), (0, 2, 2), (1, 2, 2), (2, 1, 2), (2, 2, 1), (0, 2, 0)], 3)}
for nm, (cells, n) in seat.items():
    S = [sum(c * 7 ** (n - 1 - i) for i, c in enumerate(t)) for t in cells]
    z = zeros_of(S, n)
    zmin = z[np.argmin(np.abs(z))]
    log('  seat support %-14s min |zero| = %.6f at %s' % (nm, abs(zmin), np.round(zmin, 6)))
rng2 = random.Random(99)
for n, cnt, (kmin, kmax) in ((2, 240, (2, 12)), (3, 120, (2, 11))):
    nonreal = 0
    mins = []
    for _ in range(cnt):
        S = rand_cluster(n, rng2.randint(kmin, kmax), rng2)
        z = zeros_of(S, n)
        nonreal += bool(np.any(np.abs(z.imag) > 1e-7))
        mins.append(np.min(np.abs(z)))
    log('  my random n = %d sample: %d of %d have non-real zeros; smallest |zero| = %.6f' % (n, nonreal, cnt, min(mins)))
    OUT['CX-13_n%d' % n] = {'nonreal': nonreal, 'tested': cnt, 'min_abs': float(min(mins))}
# a C7 fiber (any n): det = det(I + sA(C7)) has the zero s = -1/2, |s| = 1/2 exactly
log('  a full C7 fiber {(i,0)}: det = (2s+1)(s^3-2s^2-s+1)^2, so |zero| = 1/2 is attained at every n >= 1')

# n = 2 half-plane argument: eigenvalues of W = M (x) M are mu_j mu_k with mu_j = 1 + 2 s cos(2 pi j/7).
cs = [math.cos(2 * math.pi * j / 7) for j in range(7)]
worst = 0.0
for r in np.linspace(0.0, 0.4999, 400):
    for w in np.linspace(0, 2 * math.pi, 721):
        sv = r * complex(math.cos(w), math.sin(w))
        args = [np.angle(1 + 2 * sv * c) for c in cs]
        worst = max(worst, max(args) - min(args))
log('  n = 2: max over |s| < 1/2 (grid) of the spread of arg(mu_j) = %.6f < pi/2 = %.6f; exact form: Re((1+z)(1+c z*)) = '
    '1 + (1+c)Re z + c|z|^2 >= 1 - 0.099|z| - 0.901|z|^2 > 0 for |z| = |2s| < 1 (c = cos(6pi/7))' % (worst, math.pi / 2))
OUT['n2_halfplane_spread_max'] = worst

# n = 3 adversarial search for zeros inside |s| < 1/2
st3 = states(3)
Eall = np.array([[(-1 if expo(x, y) is None else expo(x, y)) for y in st3] for x in st3], dtype=np.int8)


def fmin(S):
    k = len(S)
    Es = Eall[np.ix_(S, S)]
    C = np.zeros((3 * k, 3 * k))
    for a in range(3):
        C[:k, a * k:(a + 1) * k] = -(Es == a + 1).astype(float)
    C[k:2 * k, :k] = np.eye(k)
    C[2 * k:, k:2 * k] = np.eye(k)
    mu = np.linalg.eigvals(C)
    i = int(np.argmax(np.abs(mu)))
    return 1.0 / abs(mu[i]), 1.0 / mu[i]


nbrs3 = [np.nonzero(Eall[x] >= 1)[0].tolist() for x in range(343)]
rng3 = random.Random(31337)
best_overall = (9.0, None, None)
for restart in range(60):
    S = rand_cluster(3, rng3.randint(6, 24), rng3)
    f, z = fmin(S)
    for it in range(400):
        T = list(S)
        mv = rng3.random()
        if mv < 0.45 or len(T) < 4:
            cand = list({y for x in T for y in nbrs3[x]} - set(T))
            T.append(rng3.choice(cand))
        elif mv < 0.8:
            T.pop(rng3.randrange(len(T)))
        else:
            T.pop(rng3.randrange(len(T)))
            cand = list({y for x in T for y in nbrs3[x]} - set(T))
            T.append(rng3.choice(cand))
        if len(T) > 60:
            continue
        g_, zz = fmin(T)
        if g_ <= f:
            S, f, z = T, g_, zz
    if f < best_overall[0]:
        best_overall = (f, sorted(S), z)
f, S, z = best_overall
log('  n = 3 adversarial search (60 restarts x 400 moves): smallest |zero| found = %.6f at s = %s, support size %d'
    % (f, np.round(z, 6), len(S)))
OUT['CX-13_n3_search'] = {'min_abs': float(f), 'zero': [float(z.real), float(z.imag)],
                          'support': [list(st3[x]) for x in S]}
if f < 0.5:
    # exact confirmation: det W_SS as an exact integer polynomial, root isolation in the disc
    E = expo_matrix(S, 3)
    D = 3 * len(S) + 1
    vals = [det_bareiss(W_int(E, t)) for t in range(D + 1)]
    co = interp_from_integer_points(vals)
    P = sp.Poly(list(reversed([sp.Rational(x.numerator, x.denominator) for x in co])), s)
    rts = []
    for gfac, e in sp.factor_list(P.as_expr())[1]:
        gp = sp.Poly(gfac, s)
        if gp.degree() > 0:
            rts += [complex(r) for r in gp.nroots(n=30, maxsteps=500)]
    inside = sorted([r for r in rts if abs(r) < 0.5], key=abs)
    log('  exact det polynomial of that support (degree %d) has %d zeros with |s| < 1/2; smallest |s| = %.10f at %s'
        % (P.degree(), len(inside), abs(inside[0]) if inside else float('nan'), inside[0] if inside else None))
    OUT['CX-13_n3_search']['exact_inside_count'] = len(inside)
    OUT['CX-13_n3_search']['exact_min'] = abs(inside[0]) if inside else None
    OUT['CX-13_n3_search']['det_factors'] = str(sp.factor(P.as_expr()))

(HERE / 'complex_v_leeyang.out.txt').write_text('\n'.join(LOG) + '\n')
(HERE / 'complex_v_leeyang.json').write_text(json.dumps(OUT, indent=1, default=str))
print('wrote complex_v_leeyang.out.txt / .json')
