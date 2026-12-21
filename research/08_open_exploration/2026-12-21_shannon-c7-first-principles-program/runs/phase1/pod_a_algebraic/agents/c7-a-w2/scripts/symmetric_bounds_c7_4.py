#!/usr/bin/env python3
r"""Symmetry-structured upper bounds for the PSD box-secant rank r_+(C7^4).

PSD box-secant: r_+(G)=min{rank(X): X>=0 PSD, X_ii>0, X_ij<0 on non-edges}.
A translation-invariant (Z7^n-circulant) feasible X is X_{xy}=f(x-y), where
f(g)=sum_{y in Z7^n} w_y zeta^{y.g}, w_y = w_{-y} real, and PSD <=> w_y>=0.
Rank(X) = #{y : w_y != 0}; diagonal f(0)=sum_y w_y>0; non-edge f(g)<0.

This script computes exact MILP floors in three nested symmetry classes:
  (A) D7 wr S_n-invariant ("wreath"/type class): f and w constant on types
      t=(t0,t1,t2,t3), counts of |coordinate| in {0,1,2,3}.  n=2,3,4.
  (B) translation + coordinate sign flips (C2 wr S_n without permutations? actually
      C2^n only): orbits indexed by abs-value patterns r in {0,1,2,3}^n.  n=4.
  (C) Z7^n-circulant only: orbits are conjugate pairs {y,-y}.  n=2,3,4.
For each class we solve
   max delta  s.t.  sum_r N_r w_r = 1,  w>=0,  w_r <= z_r, z in {0,1},
                    sum_r D[r,t] w_r <= -delta  for all non-box difference orbits t,
                    sum_r N_r z_r <= R,
and binary search the minimal R with delta > 0 (strict feasibility).
All arithmetic is floating-point MILP (HiGHS via scipy.optimize.milp); statuses recorded.
"""
import itertools
import json
import math
import sys

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


# ---------------- type kernel (reused from phase 0) ----------------
def compositions4(n):
    out = []
    for a in range(n + 1):
        for b in range(n + 1 - a):
            for c in range(n + 1 - a - b):
                out.append((a, b, c, n - a - b - c))
    return out


def type_count(t):
    n = sum(t)
    mult = math.factorial(n)
    for x in t:
        mult //= math.factorial(x)
    return mult * (2 ** (t[1] + t[2] + t[3]))


def type_kernel(n):
    """Return types, N (orbit sizes), D[f][t] = sum_{y: type f} zeta^{y . g_t}."""
    types = compositions4(n)
    tindex = {t: i for i, t in enumerate(types)}
    W = [[0.0] * 4 for _ in range(4)]
    for r in range(4):
        for c in range(4):
            W[r][c] = 1.0 if c == 0 else 2.0 * math.cos(2.0 * math.pi * r * c / 7.0)
    # Kprev[f][t] = sum_{g type t} zeta^{g . y_f}: DP over coordinates of g_t
    Kprev = np.zeros((len(types), len(types)))
    for fi, f in enumerate(types):
        poly = {(0, 0, 0, 0): 1.0}
        for r in range(4):
            for _ in range(f[r]):
                newpoly = {}
                for key, val in poly.items():
                    for c in range(4):
                        nk = list(key)
                        nk[c] += 1
                        nk = tuple(nk)
                        newpoly[nk] = newpoly.get(nk, 0.0) + val * W[r][c]
                poly = newpoly
        for ti, t in enumerate(types):
            Kprev[fi][ti] = poly.get(t, 0.0)
    D = Kprev.T  # D[f][t] = sum_{y type f} zeta^{y . g_t}
    N = np.array([type_count(t) for t in types], dtype=float)
    # sanity: D[f][zero] = N_f
    zi = tindex[(n, 0, 0, 0)]
    assert np.allclose(D[:, zi], N)
    return types, N, D


def sign_kernel(n=4):
    """Orbits of frequency/difference under coordinate sign flips: r in {0,1,2,3}^n."""
    pats = list(itertools.product(range(4), repeat=n))
    pidx = {p: i for i, p in enumerate(pats)}
    N = np.array([2 ** sum(1 for x in p if x != 0) for p in pats], dtype=float)
    d = np.zeros((4, 4))
    for r in range(4):
        for c in range(4):
            d[r][c] = 1.0 if r == 0 else 2.0 * math.cos(2.0 * math.pi * r * c / 7.0)
    D = np.zeros((len(pats), len(pats)))
    for fi, rf in enumerate(pats):
        for ti, rc in enumerate(pats):
            val = 1.0
            for i in range(n):
                val *= d[rf[i]][rc[i]]
            D[fi][ti] = val
    return pats, N, D


def pair_kernel(n):
    """Full translation-invariant (Z7^n-circulant) orbits: {y,-y} pairs."""
    verts = list(itertools.product(range(7), repeat=n))
    neg = lambda g: tuple((-x) % 7 for x in g)
    reps = []
    seen = set()
    for g in verts:
        if g in seen:
            continue
        reps.append(g)
        seen.add(g)
        seen.add(neg(g))
    pidx = {g: i for i, g in enumerate(reps)}
    norb = len(reps)
    N = np.array([1.0 if all(x == 0 for x in g) else 2.0 for g in reps])
    zeta = np.exp(2j * math.pi / 7.0)
    D = np.zeros((norb, norb))
    for fi, y in enumerate(reps):
        for ti, g in enumerate(reps):
            # sum over orbit {y,-y}: 2 cos(2pi <y,g>/7), or 1 for y=0
            if all(x == 0 for x in y):
                D[fi][ti] = 1.0
            else:
                dot = sum(y[i] * g[i] for i in range(n)) % 7
                D[fi][ti] = 2.0 * math.cos(2.0 * math.pi * dot / 7.0)
    return reps, N, D


def max_margin_for_rank(N, D, nonbox_idx, R, time_limit=60.0):
    """MILP: max delta s.t. sum N w=1, w<=z, rank=sum N z <= R, D w <= -delta on nonbox."""
    k = len(N)
    # variables: w(k), z(k), delta
    nv = 2 * k + 1
    c = np.zeros(nv)
    c[-1] = -1.0  # maximize delta
    rows = []
    lo = []
    hi = []
    # normalization: sum N w = 1
    r = np.zeros(nv)
    r[:k] = N
    rows.append(r); lo.append(1.0); hi.append(1.0)
    # nonbox constraints: sum D[:,t] w + delta <= 0 -> sum D w + delta <=0
    for t in nonbox_idx:
        r = np.zeros(nv)
        r[:k] = D[:, t]
        r[-1] = 1.0
        rows.append(r); lo.append(-np.inf); hi.append(0.0)
    # w_r - z_r <= 0
    for j in range(k):
        r = np.zeros(nv)
        r[j] = 1.0
        r[k + j] = -1.0
        rows.append(r); lo.append(-np.inf); hi.append(0.0)
    # rank bound: sum N z <= R
    r = np.zeros(nv)
    r[k:2 * k] = N
    rows.append(r); lo.append(-np.inf); hi.append(float(R))
    A = np.array(rows)
    lb = np.zeros(nv)
    ub = np.ones(nv)
    lb[-1] = -2.0
    ub[-1] = 2.0
    integrality = np.zeros(nv)
    integrality[k:2 * k] = 1.0
    res = milp(c=c, integrality=integrality, bounds=Bounds(lb, ub),
               constraints=[LinearConstraint(A, np.array(lo), np.array(hi))],
               options={"time_limit": time_limit, "disp": False})
    if res.status != 0 or res.x is None:
        return None, int(res.status), str(res.message)[:100]
    return float(res.x[-1]), 0, str(res.message)[:80]


def solve_class(name, N, D, nonbox_idx, lo_R, hi_R, time_limit=90.0, tol=1e-7):
    out = {"class": name, "n_orbits": int(len(N)), "n_nonbox": int(len(nonbox_idx)),
           "min_possible_R": int(lo_R), "max_R": int(hi_R)}
    # check feasibility at hi_R first; shrink hi until feasible
    R = hi_R
    dmax, st, msg = max_margin_for_rank(N, D, nonbox_idx, R, time_limit)
    out["check_hi"] = {"R": R, "delta": dmax, "status": st, "msg": msg}
    if dmax is None or dmax <= tol:
        out["result"] = "infeasible_or_no_positive_margin"
        return out
    # binary search minimal R with positive margin; use integer ranks but N can be non-integer? all integers
    lo = lo_R
    hi = R
    while lo < hi:
        mid = (lo + hi) // 2
        dm, st, msg = max_margin_for_rank(N, D, nonbox_idx, mid, time_limit)
        if dm is not None and dm > tol:
            hi = mid
        else:
            lo = mid + 1
    out["min_rank_sym"] = int(lo)
    dm, st, msg = max_margin_for_rank(N, D, nonbox_idx, lo, time_limit)
    out["margin_at_min_rank"] = dm
    out["status_at_min_rank"] = st
    out["msg_at_min_rank"] = msg
    # also record margin just below (should be <= tol)
    if lo - 1 >= lo_R:
        dm2, st2, msg2 = max_margin_for_rank(N, D, nonbox_idx, lo - 1, time_limit)
        out["margin_below_min"] = dm2
        out["status_below_min"] = st2
    return out



def minimize_rank(N, D, nonbox_idx, eps=1e-5, time_limit=180.0):
    """Single MILP: minimize sum N_r z_r s.t. sum N w=1, w>=0, w<=z, D w <= -eps on nonbox."""
    k = len(N)
    nv = 2 * k
    c = np.zeros(nv)
    c[k:] = N
    rows, lo, hi = [], [], []
    r = np.zeros(nv); r[:k] = N
    rows.append(r); lo.append(1.0); hi.append(1.0)
    for t in nonbox_idx:
        r = np.zeros(nv); r[:k] = D[:, t]
        rows.append(r); lo.append(-np.inf); hi.append(-eps)
    for j in range(k):
        r = np.zeros(nv); r[j] = 1.0; r[k + j] = -1.0
        rows.append(r); lo.append(-np.inf); hi.append(0.0)
    A = np.array(rows)
    lb = np.zeros(nv); ub = np.ones(nv)
    integrality = np.zeros(nv); integrality[k:] = 1.0
    res = milp(c=c, integrality=integrality, bounds=Bounds(lb, ub),
               constraints=[LinearConstraint(A, np.array(lo), np.array(hi))],
               options={"time_limit": time_limit, "disp": False, "mip_rel_gap": 0.0})
    out = {"status": int(res.status), "success": bool(res.success), "message": str(res.message)[:120],
           "objective": (float(res.fun) if res.fun is not None else None)}
    if res.x is not None:
        w = res.x[:k]; z = np.round(res.x[k:])
        out["rank"] = float(N @ z)
        out["w"] = [float(x) for x in w]
        out["z"] = [int(x) for x in z]
        vals = [float(D[:, t] @ w) for t in nonbox_idx]
        out["max_nonbox_value"] = max(vals)
        out["min_margin"] = -max(vals)
        out["normalization"] = float(N @ w)
    return out


def main():
    out = {"theta_C7": THETA7, "theta_C7_pow4": THETA7 ** 4}
    # ---------------- (A) wreath types n=2,3,4 ----------------
    for n in (2, 3, 4):
        types, N, D = type_kernel(n)
        nonbox = [i for i, t in enumerate(types) if t[2] + t[3] > 0]
        res = minimize_rank(N, D, nonbox, eps=1e-5, time_limit=120.0)
        out[f"wreath_n{n}"] = res
        print(f"[wreath n={n}] orbits={len(N)} nonbox={len(nonbox)} -> rank {res.get('rank')} status {res.get('status')} margin {res.get('min_margin')}", file=sys.stderr, flush=True)

    # ---------------- (B) sign-flip orbits n=4 ----------------
    pats, N, D = sign_kernel(4)
    nonbox = [i for i, p in enumerate(pats) if any(x >= 2 for x in p)]
    res = minimize_rank(N, D, nonbox, eps=1e-5, time_limit=25.0)
    out["sign_flip_n4"] = res
    print(f"[signflip n=4] -> rank {res.get('rank')} status {res.get('status')} margin {res.get('min_margin')}", file=sys.stderr, flush=True)

    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
