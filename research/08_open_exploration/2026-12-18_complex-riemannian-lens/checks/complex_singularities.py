#!/usr/bin/env python3
"""COMPLEX seat, item 4: the complex singularities of every branch function met along the lowest known branches,
n = 1, 2, 3, and why the branch functions have such low degree.

For each support S on the lowest known branch (n = 2: S21, S20, S16, S14, S13 from complex_n2_transitions.json;
n = 3: S87 and its continuation S57u from complex_n3_golden57.json, plus the 63-state saddle for comparison):
  * exact m_S = det/N reduced by gcd(det, N) (complex_exactlib, multi-modular), factored over Q;
  * its zeros and poles in C, the real ones in [u1, 1], and the distance from the segment [u1, 1] to the nearest
    non-real zero or pole;
  * the stabiliser of S in the symmetry group of C7^n (order 392 for n = 2, 16464 for n = 3) and its number of orbits
    on S: m_S only sees the orbit quotient (1^T W^{-1} 1 lives in the invariant block), which bounds its degree.
Run: PYTHONDONTWRITEBYTECODE=1 python -B -W error complex_singularities.py > complex_singularities.out.txt
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import complex_exactlib as L  # noqa: E402

HERE = Path(__file__).resolve().parent
s = sp.symbols('s')
U1 = 1 / (2 * np.cos(np.pi / 7))
OUT = {}
A7 = np.zeros((7, 7))
for i in range(7):
    A7[i, (i + 1) % 7] = A7[i, (i - 1) % 7] = 1


def group(n):
    G = []
    for sg in itertools.product((1, -1), repeat=n):
        for sh in itertools.product(range(7), repeat=n):
            for pm in itertools.permutations(range(n)):
                perm = []
                for x in itertools.product(range(7), repeat=n):
                    y = [(sg[k] * x[k] + sh[k]) % 7 for k in range(n)]
                    v = 0
                    for k in range(n):
                        v = 7 * v + y[pm[k]]
                    perm.append(v)
                G.append(perm)
    return G


def polys(S, n, nprimes):
    E = L.adj_exponent_matrix(S, n)
    k = len(S)
    deg = n * k + 2
    cm = []
    for p in L.PRIMES[:nprimes]:
        xs = np.arange(1, deg + 33, dtype=np.int64) * 7919 % p
        det, N, u, sg, ok = L.eval_branch_modp_safe(E, np.zeros((0, k), dtype=np.int64), xs, p)
        assert ok.all()
        vals = np.column_stack([det, N])
        c = L.interp_columns_fast(vals, xs, p, deg)
        for xi, row in zip(xs[deg + 1:], vals[deg + 1:]):
            acc = np.zeros(2, dtype=np.int64)
            for d in range(deg, -1, -1):
                acc = ((acc * int(xi)) % p + c[:, d]) % p
            assert np.array_equal(acc, row % p)
        cm.append(c)
    C = L.crt_matrix(cm, L.PRIMES[:nprimes])
    assert C == L.crt_matrix(cm[:nprimes - 1], L.PRIMES[:nprimes - 1])
    D, N = (sp.Poly(list(reversed(c)), s) for c in C)
    g = sp.gcd(D, N)
    return D, N, sp.quo(D, g), sp.quo(N, g)


def dist(z):
    x, y = z.real, abs(z.imag)
    return float(np.hypot(max(U1 - x, 0.0, x - 1.0), y))


def analyse(label, S, n, G, nprimes):
    D, N, num, den = polys(S, n, nprimes)
    stab = [g for g in G if sorted(g[i] for i in S) == sorted(S)]
    orbits = set()
    for x in S:
        orbits.add(min(g[x] for g in stab))
    rec = {'size': len(S), 'deg_det': D.degree(), 'deg_N': N.degree(), 'deg_num': num.degree(), 'deg_den': den.degree(),
           'stabiliser_order': len(stab), 'orbits_on_S': len(orbits)}
    for lab, P in (('zeros', num), ('poles', den)):
        fl = sp.factor_list(P.as_expr())[1]
        rts = []
        for f, e in fl:
            if sp.degree(f, s) > 0:
                rts += [complex(r) for r in sp.Poly(f, s).nroots(n=25, maxsteps=400)] * int(e)
        real_in = sorted(z.real for z in rts if abs(z.imag) < 1e-15 and U1 - 1e-12 <= z.real <= 1 + 1e-12)
        nonreal = sorted((z for z in rts if abs(z.imag) >= 1e-15), key=dist)
        rec[lab] = {'factors': [[str(f), int(e)] for f, e in fl], 'real_in_[u1,1]': real_in,
                    'nearest_nonreal': [[z.real, z.imag, dist(z)] for z in nonreal[:4]]}
    nz = rec['zeros']['nearest_nonreal']
    npo = rec['poles']['nearest_nonreal']
    dmin = min([t[2] for t in nz] + [t[2] for t in npo] + [np.inf])
    rec['min_dist_nonreal'] = dmin
    print('%-6s n=%d |S|=%3d  deg det/N %3d/%3d -> reduced %2d/%2d;  stabiliser %4d, %2d orbits on S;  nonreal singularity'
          ' nearest to [u1,1] at distance %.4f;  real zeros in [u1,1] %s, real poles in [u1,1] %s' % (
              label, n, len(S), D.degree(), N.degree(), num.degree(), den.degree(), len(stab), len(orbits), dmin,
              ['%.6f' % v for v in rec['zeros']['real_in_[u1,1]']], ['%.6f' % v for v in rec['poles']['real_in_[u1,1]']]))
    print('        zeros: %s' % ' * '.join('(%s)^%d' % (f, e) for f, e in rec['zeros']['factors']))
    print('        poles: %s' % ' * '.join('(%s)^%d' % (f, e) for f, e in rec['poles']['factors']))
    return rec


# n = 1 for reference (exact, from complex_branches_n1.py): all zeros and poles real
print('n=1: m7 = (2s+1)/7, m5 = (s^2-s-1)/(s^2+s-5), m4 = (s+1)/(2(s+2)): all zeros and poles real (none in [u1,1]).\n')
ev2 = json.loads((HERE / 'complex_n2_transitions.json').read_text())['events']
seq2 = [('S21', ev2[0]['old'])] + [('S%d' % len(e['new']), e['new']) for e in ev2]
G2 = group(2)
OUT['n2'] = {}
for lab, S in seq2:
    S_idx = sorted(7 * a + b for a, b in S)
    OUT['n2'][lab] = analyse(lab, S_idx, 2, G2, 3)
G3 = group(3)
S87 = [9, 11, 22, 33, 34, 38, 45, 47, 49, 54, 55, 60, 61, 62, 69, 71, 73, 74, 78, 82, 83, 84, 85, 96, 100, 113, 120, 122,
       127, 129, 136, 151, 152, 153, 160, 164, 165, 171, 173, 174, 175, 176, 178, 187, 189, 194, 195, 204, 209, 211, 227, 238,
       240, 253, 254, 255, 257, 262, 264, 266, 267, 271, 272, 273, 274, 278, 279, 289, 290, 291, 293, 301, 302, 303, 306, 313,
       318, 320, 321, 325, 327, 328, 330, 337, 338, 339, 342]
S57u = json.loads((HERE / 'complex_n3_golden57.json').read_text())['S57u']
W1 = np.eye(7) + (34 / 55) * A7
W = np.kron(np.kron(W1, W1), W1)
S_ = set(S87)
while True:
    idv = np.array(sorted(S_))
    z = np.linalg.solve(W[np.ix_(idv, idv)], np.ones(len(idv)))
    ps, mm = z / z.sum(), 1 / z.sum()
    if ps.min() < -1e-13:
        S_.discard(int(idv[np.argmin(ps)]))
        continue
    full = np.zeros(343)
    full[idv] = ps
    sl = W @ full - mm
    sl[idv] = np.inf
    if sl.min() < -1e-12:
        S_.add(int(np.argmin(sl)))
        continue
    break
S63 = idv.tolist()
OUT['n3'] = {}
print()
for lab, S in (('S87', S87), ('S57u', S57u), ('S63*', S63)):
    OUT['n3'][lab] = analyse(lab, S, 3, G3, 12)
print('(S63* is the saddle point of the golden-convergents tracker, shown for comparison)')
Path(__file__).with_suffix('.json').write_text(json.dumps(OUT, indent=1, default=str) + '\n')
print('wrote', Path(__file__).with_suffix('.json').name)
