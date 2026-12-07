#!/usr/bin/env python3
"""Wedge C, Cycle 1, Task 1: surgical symmetry-guided kill-switch on direct Phi_Box.

Phi_Box(G) <= k+1 whenever complement(G) has a STRICT vector colouring in R^k:
nonzero v_x with <v_x,v_y> < 0 for every distinct NON-adjacent (in G) pair.
(alpha(G) <= k+1 since pairwise-obtuse vectors in R^k number <= k+1.)

Symmetry-guided restriction: translation-invariant Gram on Z_n^d,
   M_{xy} = f(x-y),  f(z) = sum_{s in S} c_s cos(2 pi s.z / n),  c_s >= 0.
Real rank of M = [0 in S] + 2 * #{ {s,-s} pairs in S }.
EXACT MILP over all supports: binary y per frequency class {s,-s},
   minimise rank  s.t.  f(z) <= -delta on N (non-adjacent nonzero z), 0 <= c_s <= y_s.
Answers: min translation-invariant strict-vector-colouring dimension k_inv(G);
Phi_Box <= k_inv + 1.  Kill-switch target: C_7^3 needs k_inv <= 35 (Phi<=36<36.517).
Calibration: C_5^2 (Phi_Box = 7 certified, Stage 18), C_5^3 (alpha=10, sqrt5^3=11.18),
C_7^2 (Phi_Box <= 11 certified).
Runtime budget < 60 s, HiGHS single process.
"""
import itertools, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds


def classes(n, d):
    seen, reps = set(), []
    for s in itertools.product(range(n), repeat=d):
        if s in seen:
            continue
        t = tuple((-a) % n for a in s)
        seen.add(s); seen.add(t)
        reps.append(s)
    return reps


def nonadj(n, d):
    out = []
    for z in itertools.product(range(n), repeat=d):
        if all(a == 0 for a in z):
            continue
        if any(min(a, n - a) >= 2 for a in z):
            # keep one of z,-z (f is even)
            t = tuple((-a) % n for a in z)
            if z <= t:
                out.append(z)
    return out


def solve(n, d, delta=1e-3, tlim=25.0):
    reps = classes(n, d)
    N = nonadj(n, d)
    m = len(reps)
    w = np.array([1.0 if all(a == 0 for a in s) else 2.0 for s in reps])
    # variables: c (m), y (m)
    A = np.array([[np.cos(2 * np.pi * np.dot(s, z) / n) for s in reps] for z in N])
    nv = 2 * m
    cons = []
    cons.append(LinearConstraint(np.hstack([A, np.zeros_like(A)]), -np.inf, -delta))
    cons.append(LinearConstraint(np.hstack([np.eye(m), -np.eye(m)]), -np.inf, 0.0))
    obj = np.concatenate([np.zeros(m), w])
    integ = np.concatenate([np.zeros(m), np.ones(m)])
    t0 = time.time()
    res = milp(obj, constraints=cons, integrality=integ,
               bounds=Bounds(np.zeros(nv), np.ones(nv)),
               options={"time_limit": tlim, "disp": False})
    dt = time.time() - t0
    out = {"n": n, "d": d, "classes": m, "nonadj_pairs": len(N), "status": res.status,
           "msg": res.message, "time": round(dt, 2)}
    if res.x is not None:
        c = res.x[:m]; y = np.round(res.x[m:])
        supp = [reps[i] for i in range(m) if y[i] > 0.5]
        rank = int(sum(w[i] for i in range(m) if y[i] > 0.5))
        # independent verification on ALL nonadjacent z (both signs), with c restricted to support
        cc = np.where(y > 0.5, c, 0.0)
        allz = [z for z in itertools.product(range(n), repeat=d)
                if any(min(a, n - a) >= 2 for a in z)]
        fz = np.array([sum(cc[i] * np.cos(2 * np.pi * np.dot(reps[i], z) / n) for i in range(m)) for z in allz])
        out.update(rank=rank, PhiBox_ub=rank + 1, support=supp, max_f_on_N=float(fz.max()),
                   f0=float(cc.sum()), bound_gap=getattr(res, "mip_gap", None))
    return out


if __name__ == "__main__":
    t_all = time.time()
    jobs = [(5, 2, 10), (7, 2, 10), (5, 3, 15), (7, 3, 20)]
    for n, d, tl in jobs:
        r = solve(n, d, tlim=tl)
        print(f"C_{n}^{d}: status={r['status']} time={r['time']}s rank={r.get('rank')} "
              f"PhiBox_inv_ub={r.get('PhiBox_ub')} maxf_N={r.get('max_f_on_N')} gap={r.get('bound_gap')}")
        print("   support:", r.get("support"))
        sys.stdout.flush()
    print("total", round(time.time() - t_all, 1), "s")
