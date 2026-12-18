#!/usr/bin/env python3
"""
opus-ub-prover: 3-point (Schrijver/Lasserre-2 style, translation-invariant) consistency test on C_7^{box d}.
Direct-hit relevance: Lemma L3 shows the Delsarte pseudo-autocorrelation a* = g1^{(x)d} has eta = 0 and
D_2 = 0, so any proof of Theta(C_7) < vartheta must use constraints that a* violates. This tests if
3-point constraints are such a constraint, and what 3-point bound B3(d) they give.

Normalization (I a genuine independent set, m = |I|, N = 7^d):
  a(z) = |I cap (I+z)|/m,  t(z1,z2) = |I cap (I+z1) cap (I+z2)|/m.
Valid constraints:
  t sym, t(z1,z2) = t(-z1, z2-z1), t(z,0)=t(z,z)=a(z), a(0)=1, t>=0, t=0 if z1,z2 or z1-z2 in N*,
  [t] PSD, [a(z1-z2) - t(z1,z2)] PSD,
  1 - a(z1) - a(z2) + t >= 0,
  N/m - 3 + a(z1) + a(z2) + a(z1-z2) - t >= 0,
  sum_{z2} t(z1,z2) = m a(z1),  sum_z a(z) = m.
Mode 'g1': fix a = g1^{(x)d}, m = vartheta^d and test feasibility.
Mode 'max': bisection on m for feasibility with free a, giving B3(d).
"""
import itertools, math, sys, time
import numpy as np
import cvxpy as cp
from pathlib import Path

LOG = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage6/exp6a2_theta_flow/opus_3point.log")


def log(s):
    line = f"[{time.strftime('%H:%M:%S')}] {s}"
    print(line, flush=True)
    with LOG.open("a") as f:
        f.write(line + "\n")


n = 7
gam = 1 / (2 * math.cos(math.pi / 7))
TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
c2 = 1 / (2 * math.cos(2 * math.pi / 7))
c3 = gam / (1 + gam)
g1 = np.array([1, 0, c2, c3, c3, c2, 0.0])


def build(d, m, a_fixed=None):
    V = list(itertools.product(range(n), repeat=d))
    N = len(V)
    idx = {v: i for i, v in enumerate(V)}
    sub = lambda x, y: tuple((p - q) % n for p, q in zip(x, y))
    neg = lambda x: tuple((-p) % n for p in x)
    inNs = lambda z: any(z) and all(c in (0, 1, n - 1) for c in z)
    T = cp.Variable((N, N), symmetric=True)
    a = cp.Variable(N)
    cons = [T >> 0, T >= 0, a[idx[(0,) * d]] == 1]
    Amat = []
    for i, z1 in enumerate(V):
        if inNs(z1):
            cons.append(a[i] == 0)
        cons += [T[i, 0] == a[i], T[i, i] == a[i]]
    eq_pairs = set()
    for i, z1 in enumerate(V):
        for j, z2 in enumerate(V):
            if j < i:
                continue
            k = idx[sub(z1, z2)]
            if inNs(z1) or inNs(z2) or inNs(sub(z1, z2)):
                cons.append(T[i, j] == 0)
                continue
            i2, j2 = idx[neg(z1)], idx[sub(z2, z1)]
            key = tuple(sorted([(i, j), tuple(sorted((i2, j2)))]))
            if key not in eq_pairs and (i, j) != tuple(sorted((i2, j2))):
                eq_pairs.add(key)
                cons.append(T[i, j] == T[i2, j2])
            cons.append(1 - a[i] - a[j] + T[i, j] >= 0)
            cons.append(N / m - 3 + a[i] + a[j] + a[k] - T[i, j] >= 0)
    # circulant matrix a(z1 - z2)
    P = np.zeros((N, N, N))
    Cm = cp.reshape(cp.hstack([a[idx[sub(z1, z2)]] for z1 in V for z2 in V]), (N, N), order="C")
    cons.append(Cm - T >> 0)
    cons.append(cp.sum(T, axis=1) == m * a)
    cons.append(cp.sum(a) == m)
    if a_fixed is not None:
        cons.append(a == a_fixed)
    return cp.Problem(cp.Minimize(0), cons)


def feasible(d, m, a_fixed=None):
    pr = build(d, m, a_fixed)
    try:
        pr.solve(solver=cp.CLARABEL)
    except Exception as e:
        pr.solve(solver=cp.SCS, eps=1e-8, max_iters=200000)
    return pr.status


def main():
    for d in [int(x) for x in sys.argv[1:]] or [1, 2]:
        V = list(itertools.product(range(n), repeat=d))
        astar = np.array([np.prod([g1[c] for c in z]) for z in V])
        st = feasible(d, TH ** d, astar)
        log(f"[d={d}] a = g1^(x)d, m = vartheta^d = {TH**d:.6f}: 3-point status = {st}")
        lo, hi = 1.0, TH ** d
        if feasible(d, hi) in ("optimal", "optimal_inaccurate"):
            log(f"[d={d}] free-a 3-point bound B3 >= vartheta^d (no improvement)")
            continue
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            s = feasible(d, mid)
            if s in ("optimal", "optimal_inaccurate"):
                lo = mid
            else:
                hi = mid
        log(f"[d={d}] free-a 3-point bound B3(d) in [{lo:.6f},{hi:.6f}] -> B3^(1/d) = {lo**(1/d):.6f} (vartheta={TH:.6f})")


if __name__ == "__main__":
    main()
