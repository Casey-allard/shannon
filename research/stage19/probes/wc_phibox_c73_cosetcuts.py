#!/usr/bin/env python3
"""Wedge C C1 Task 1b: tighten the translation-invariant Phi_Box MILP for C_7^3 with exact
coset-hitting cuts.

Lemma (coset cut).  If f = sum_{s in S} c_s cos(2pi s.z/7), c >= 0, and a coset a+L of a subgroup
L <= Z_7^d lies entirely in N (all non-adjacent, 0 not in a+L), then
   sum_{z in a+L} f(z) = |L| * sum_{s in S cap L^perp} c_s cos(2 pi s.a/7) < 0,
so S must contain some s in L^perp with s.a != 0 (mod 7).  => sum_{such classes} y >= 1.
Used for all lines L = <u> (u up to scalar) and all a.
"""
import itertools, time, sys
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

n, d = 7, 3
pts = list(itertools.product(range(n), repeat=d))
def neg(s): return tuple((-a) % n for a in s)
reps, idx = [], {}
for s in pts:
    if s in idx: continue
    idx[s] = idx[neg(s)] = len(reps); reps.append(s)
m = len(reps)
w = np.array([1.0 if s == (0,)*d else 2.0 for s in reps])
isN = lambda z: any(min(a, n - a) >= 2 for a in z)
N = [z for z in pts if isN(z) and z <= neg(z)]
A = np.array([[np.cos(2*np.pi*np.dot(s, z)/n) for s in reps] for z in N])

# lines up to scalar
dirs = set()
for u in pts:
    if u == (0,)*d: continue
    k = next(a for a in u if a)
    inv = pow(k, -1, n)
    dirs.add(tuple((inv*a) % n for a in u))
cuts = set()
for u in dirs:
    L = [tuple((t*a) % n for a in u) for t in range(n)]
    perp = [s for s in pts if np.dot(s, u) % n == 0]
    for a in pts:
        coset = [tuple((x+y) % n for x, y in zip(a, l)) for l in L]
        if all(isN(z) for z in coset):
            hit = frozenset(idx[s] for s in perp if np.dot(s, a) % n)
            cuts.add(hit)
# planes: L = u^perp-of-frequency... planes L = {z : v.z = 0}; L^perp = <v>
for v in dirs:
    L = [z for z in pts if np.dot(v, z) % n == 0]
    for t in range(1, n):
        # coset {z: v.z = t}
        coset = [z for z in pts if np.dot(v, z) % n == t]
        if all(isN(z) for z in coset):
            hit = frozenset(idx[tuple((k*a) % n for a in v)] for k in range(1, n))
            cuts.add(hit)
cuts = [c for c in cuts]
print("classes", m, "N", len(N), "coset cuts", len(cuts)); sys.stdout.flush()
C = np.zeros((len(cuts), m))
for i, c in enumerate(cuts):
    for j in c: C[i, j] = 1
cons = [LinearConstraint(np.hstack([A, np.zeros_like(A)]), -np.inf, -1e-3),
        LinearConstraint(np.hstack([np.eye(m), -np.eye(m)]), -np.inf, 0.0),
        LinearConstraint(np.hstack([np.zeros_like(C), C]), 1.0, np.inf)]
# pure hitting-set lower bound first
t0 = time.time()
r0 = milp(w, constraints=[LinearConstraint(C, 1.0, np.inf)], integrality=np.ones(m),
          bounds=Bounds(np.zeros(m), np.ones(m)), options={"time_limit": 15})
print("pure coset-hitting-set LB:", r0.fun, "status", r0.status, round(time.time()-t0, 1), "s")
t0 = time.time()
r = milp(np.concatenate([np.zeros(m), w]), constraints=cons,
         integrality=np.concatenate([np.zeros(m), np.ones(m)]),
         bounds=Bounds(np.zeros(2*m), np.ones(2*m)), options={"time_limit": 40})
lb = r.fun*(1-r.mip_gap) if r.x is not None else None
print("MILP+cuts: best", r.fun, "gap", r.mip_gap, "=> proven LB", lb, "status", r.status,
      round(time.time()-t0, 1), "s")
