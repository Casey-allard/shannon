#!/usr/bin/env python3
"""Wedge C C1 Task 3 probe: topological chi lower bounds for C_n^{boxtimes d}.

Bridge (VT integrality-free): for vertex-transitive G,
   chi_f(G^d) = n^d / alpha(G^d) <= chi(G^d) <= chi_f(G^d) (1 + ln alpha(G^d)),
so lim chi(G^{boxtimes d})^{1/d} = n / Theta(G).  Theta(C_7) < vartheta(C_7) iff
chi(C_7^{boxtimes d}) >= (7/vartheta(C_7) + eps)^d = (2.109916+eps)^d infinitely often.
INTEGER-valued chi lower bounds are therefore admissible at exponential scale.

Here: reduced F_2 Betti numbers of the Lovasz neighbourhood complex N(H) for H = C_n^{boxtimes d}
(facets = open neighbourhoods).  First nonzero reduced homology in degree q caps the
Lovasz bound conn(N)+3 <= q+2.  Compare with chi_f = n^d/alpha and the needed (n/vartheta)^d.
"""
import itertools, sys, time
from math import comb

def facets(n, d):
    V = list(itertools.product(range(n), repeat=d))
    idx = {v: i for i, v in enumerate(V)}
    F = set()
    for v in V:
        nb = []
        for dz in itertools.product((-1, 0, 1), repeat=d):
            if any(dz):
                nb.append(idx[tuple((a + b) % n for a, b in zip(v, dz))])
        F.add(frozenset(nb))
    return len(V), [tuple(sorted(f)) for f in F]

def complex_faces(F, maxdim):
    faces = [set() for _ in range(maxdim + 2)]
    for f in F:
        for k in range(1, min(len(f), maxdim + 2) + 1):
            for c in itertools.combinations(f, k):
                faces[k - 1].add(c)
    return [sorted(s) for s in faces]

def rank_f2(rows):
    # rows: list of python ints (bitmasks); gaussian elimination
    piv = {}
    r = 0
    for x in rows:
        while x:
            h = x.bit_length() - 1
            if h in piv:
                x ^= piv[h]
            else:
                piv[h] = x; r += 1; break
    return r

def betti(F, maxdim):
    faces = complex_faces(F, maxdim + 1)
    index = [{f: i for i, f in enumerate(fs)} for fs in faces]
    ranks = {}
    for k in range(1, maxdim + 2):
        rows = []
        for f in faces[k]:
            m = 0
            for j in range(len(f)):
                m |= 1 << index[k - 1][f[:j] + f[j + 1:]]
            rows.append(m)
        ranks[k] = rank_f2(rows)
    b = []
    for k in range(0, maxdim + 1):
        nk = len(faces[k])
        bk = nk - ranks.get(k, 0) - ranks.get(k + 1, 0) if k > 0 else nk - 1 - ranks.get(1, 0)
        b.append(bk)
    return [len(f) for f in faces], b

if __name__ == "__main__":
    t0 = time.time()
    for n, d, md in [(5, 1, 1), (7, 1, 1), (5, 2, 4), (7, 2, 4)]:
        nv, F = facets(n, d)
        sizes, b = betti(F, md)
        print(f"N(C_{n}^{d}): |V|={nv} facets={len(F)} faces/dim={sizes} reduced F2 betti b0..b{md}={b}  ({time.time()-t0:.1f}s)")
        sys.stdout.flush()
