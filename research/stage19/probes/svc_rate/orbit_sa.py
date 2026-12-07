#!/usr/bin/env python3
"""Cyclic-symmetric invariant colourings: support = union of orbits of s under cyclic coordinate shift
(and s ~ -s).  By averaging, weights can be taken constant on orbits; constraints reduce to z-orbit reps.
SA over orbit sets with total pair-count <= m (dimension 2m).  usage: orbit_sa.py d m seconds seed"""
import sys, itertools, time
import numpy as np
from scipy.optimize import linprog

def canon(s):
    s = tuple(a % 7 for a in s); t = tuple((-a) % 7 for a in s); return min(s, t)

def build(d):
    seen = {}; orbits = []
    for s in itertools.product(range(7), repeat=d):
        if not any(s): continue
        c = canon(s)
        if c in seen: continue
        orb = set()
        for k in range(d):
            orb.add(canon(c[k:] + c[:k]))
        for o in orb: seen[o] = len(orbits)
        orbits.append(sorted(orb))
    zs, zseen = [], set()
    for z in itertools.product((0, 1, -1), repeat=d):
        if not any(z): continue
        c = canon(z)
        if c in zseen: continue
        for k in range(d): zseen.add(canon(c[k:] + c[:k]))
        zs.append(z)
    Z = np.array(zs)
    # column for orbit = sum over members of cos(2pi s.z/7)
    M = np.zeros((len(Z), len(orbits)))
    for j, orb in enumerate(orbits):
        O = np.array(orb); M[:, j] = np.cos(2*np.pi*(Z @ O.T % 7)/7).sum(1)
    sizes = np.array([len(o) for o in orbits])
    return orbits, sizes, Z, M

def lp(M, sizes, S):
    A = M[:, S]; e, m = A.shape
    r = linprog(np.r_[np.zeros(m), 1.0], A_ub=np.hstack([A, -np.ones((e, 1))]), b_ub=np.zeros(e),
                A_eq=np.r_[sizes[S], 0.0][None, :], b_eq=[1.0], bounds=[(0, None)]*m + [(None, None)], method="highs")
    return r.fun, (-r.ineqlin.marginals if r.status == 0 else None)

if __name__ == "__main__":
    d, m, TL, seed = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
    rng = np.random.default_rng(seed)
    orbits, sizes, Z, M = build(d); No = len(orbits)
    print(f"d={d} orbits={No} zreps={len(Z)} target pairs<={m} (dim {2*m}, rate {(2*m)**(1/d):.4f})"); sys.stdout.flush()
    def rand_set():
        S, tot = [], 0
        for j in rng.permutation(No):
            if tot + sizes[j] <= m: S.append(j); tot += sizes[j]
            if tot == m: break
        return S
    t0 = time.time(); best = (np.inf, None)
    while time.time() - t0 < TL:
        S = rand_set(); t, y = lp(M, sizes, S); T = 0.02
        for it in range(4000):
            if time.time() - t0 > TL: break
            S2 = list(S); i = rng.integers(len(S2)); free = m - sizes[S2].sum() + sizes[S2[i]]
            if y is not None and rng.random() < 0.6:
                price = (y @ M)/sizes; price[S2] = np.inf; price[sizes > free] = np.inf
                cand = np.argsort(price)[:15]; cand = cand[np.isfinite(price[cand])]
                if len(cand) == 0: continue
                S2[i] = int(cand[rng.integers(len(cand))])
            else:
                okj = np.nonzero(sizes <= free)[0]; j = int(okj[rng.integers(len(okj))])
                if j in S2: continue
                S2[i] = j
            # greedily fill spare capacity
            t2, y2 = lp(M, sizes, S2)
            if t2 < t or rng.random() < np.exp(-(t2 - t)/T): S, t, y = S2, t2, y2
            T *= 0.999
            if t < best[0]: best = (t, list(S))
            if t < -1e-6: break
        if best[0] < -1e-6: break
    S = best[1]; tot = int(sizes[S].sum())
    print(f"best t={best[0]:.5f} pairs={tot} dim={2*tot} feasible={best[0] < -1e-6} t={time.time()-t0:.1f}s")
    print("orbits:", [orbits[j][0] for j in S])
