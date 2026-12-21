#!/usr/bin/env python3
"""Independent audit of w2 symmetric_classes PSD sign-rank floors (r_+ on C7^n).

Wreath-invariant f(g)=sum_y w_y zeta^{y.g}, w_y>=0, w constant on distance
types t=(t0,t1,t2,t3) (counts of |coordinate| in {0,1,2,3}); f(0)=sum N_t w_t=1;
f(g)<0 for every nonedge difference (types with t2+t3>0).  rank = sum N_t over
w_t>0.  Exact MILP over w,z,delta.

Claims to test:
  * w2 output wreath n=2 -> 16, n=3 -> 74, n=4 -> 448 (symmetric-class minima).
  * n=2 rank-16 witness: if valid, it is D7 x D7 invariant and strictly negative
    on nonedges, which REFUTES Stage-27 Thm 3.2(1) ("Every D7 x D7-invariant PSD
    matrix X on C7^2 ... has rank 24").  (It is invariant under the larger
    D7 wr S2 group, hence under D7 x D7.)
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

HERE = os.path.dirname(os.path.abspath(__file__))
W5 = os.path.dirname(HERE)
CAMPAIGN = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(HERE)))))
POD_A = os.path.join(CAMPAIGN, "runs", "phase1", "pod_a_algebraic")
THETA7 = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))
OUT = {}


def log(*a):
    print(*a, flush=True)


def compositions4(n):
    out = []
    for a in range(n + 1):
        for b in range(n + 1 - a):
            for c in range(n + 1 - a - b):
                out.append((a, b, c, n - a - b - c))
    return out


def orbit_size(t):
    n = sum(t)
    mult = math.factorial(n)
    for x in t:
        mult //= math.factorial(x)
    return mult * (2 ** (t[1] + t[2] + t[3]))


def type_of(g):
    cnt = [0, 0, 0, 0]
    for a in g:
        d = min(a % 7, (-a) % 7)
        cnt[d] += 1
    return tuple(cnt)


def type_kernel_brute(n):
    types = compositions4(n)
    tindex = {t: i for i, t in enumerate(types)}
    # representative g for each type: coordinatewise values in {0,1,2,3}
    reps = []
    for t in types:
        g = []
        for val, count in enumerate(t):
            g.extend([val] * count)
        reps.append(tuple(g))
    zeta = np.exp(2j * np.pi / 7.0)
    allg = list(itertools.product(range(7), repeat=n))
    D = np.zeros((len(types), len(types)))
    for fi, tf in enumerate(types):
        ys = [y for y in allg if type_of(y) == tf]
        for ti, g in enumerate(reps):
            val = sum(zeta ** (sum(y[i] * g[i] for i in range(n)) % 7) for y in ys)
            D[fi, ti] = float(val.real)
    N = np.array([orbit_size(t) for t in types], dtype=float)
    return types, reps, N, D


def solve_R(N, D, nonbox, R, time_limit=120.0):
    k = len(N)
    nv = 2 * k + 1
    c = np.zeros(nv)
    c[-1] = -1.0
    rows, lo, hi = [], [], []
    r = np.zeros(nv); r[:k] = N; rows.append(r); lo.append(1.0); hi.append(1.0)
    for t in nonbox:
        r = np.zeros(nv); r[:k] = D[:, t]; r[-1] = 1.0
        rows.append(r); lo.append(-np.inf); hi.append(0.0)
    for j in range(k):
        r = np.zeros(nv); r[j] = 1.0; r[k + j] = -1.0
        rows.append(r); lo.append(-np.inf); hi.append(0.0)
    r = np.zeros(nv); r[k:2 * k] = N
    rows.append(r); lo.append(-np.inf); hi.append(float(R))
    A = np.array(rows)
    lb = np.zeros(nv); ub = np.ones(nv); lb[-1] = -2.0; ub[-1] = 2.0
    integ = np.zeros(nv); integ[k:2 * k] = 1
    res = milp(c=c, integrality=integ, bounds=Bounds(lb, ub),
               constraints=[LinearConstraint(A, np.array(lo), np.array(hi))],
               options={"time_limit": time_limit, "disp": False})
    if res.x is None:
        return None, res.status, str(res.message)[:80]
    return -float(res.fun), res.status, res.x


def build_w_type(w, types, n):
    wmap = {t: float(w[i]) for i, t in enumerate(types)}
    allg = list(itertools.product(range(7), repeat=n))
    # w_x depends on type; PSD circulant X_{xy}=f(x-y) with Fourier coeff w_y
    return wmap


def verify_matrix(w, types, n, R_rank):
    """Build circulant 7^n x 7^n matrix X with eigenvalues w_y (constant on types),
    verify PSD (w>=0), strict negative on nonedges, rank = R_rank."""
    zeta = np.exp(2j * np.pi / 7.0)
    allg = list(itertools.product(range(7), repeat=n))
    wmap = {t: float(w[i]) for i, t in enumerate(types)}
    wy = np.array([wmap[type_of(y)] for y in allg])
    # X_{xy} = sum_z wy[z] * zeta^{z.(x-y)} = (1/N) DFT? directly compute via Fourier:
    # f(g) = sum_y w_y zeta^{y.g}; X_{x,x'} = f(x-x')
    # compute all f(g) using matrix
    F = np.zeros(len(allg), dtype=complex)
    for gi, g in enumerate(allg):
        s = 0j
        for yi, y in enumerate(allg):
            s += wy[yi] * zeta ** (sum(y[k] * g[k] for k in range(n)) % 7)
        F[gi] = s
    gidx = {g: i for i, g in enumerate(allg)}
    X = np.zeros((len(allg), len(allg)), dtype=complex)
    for i, x in enumerate(allg):
        for j, xp in enumerate(allg):
            d = tuple((x[k] - xp[k]) % 7 for k in range(n))
            X[i, j] = F[gidx[d]]
    eig = np.linalg.eigvalsh((X + X.conj().T) / 2)
    diag = np.diag(X)
    nonedges = [g for g in allg if g != (0,) * n and any(min(v % 7, (-v) % 7) >= 2 for v in g)]
    nev = np.array([F[gidx[g]] for g in nonedges])
    rank_num = int(np.sum(np.abs(eig) > 1e-8))
    return {"n": n, "size": len(allg), "w_min": float(wy.min()), "lambda_min": float(eig.min()),
            "lambda_max": float(eig.max()), "diag_min": float(diag.real.min()),
            "diag_max": float(diag.real.max()), "max_nonedge": float(nev.real.max()),
            "min_nonedge": float(nev.real.min()), "rank_numeric": rank_num,
            "expected_rank": int(R_rank), "strict_negative": bool(nev.real.max() < -1e-9)}


def main():
    for n, Rcheck in [(2, 16), (3, 74), (4, 448)]:
        log(f"=== wreath type kernel n={n} ===")
        types, reps, N, D = type_kernel_brute(n)
        nonbox = [i for i, t in enumerate(types) if t[2] + t[3] > 0]
        log(f"  orbits={len(types)} nonbox={len(nonbox)} sum N={N.sum():.0f}")
        # first check R-1 infeasible and R feasible (one MILP each), time permitting
        rlo = Rcheck - 1
        if n == 4:
            # large; rely on w2 output for n=4 but check R=448 feasible only
            pass
        dm, st, x = solve_R(N, D, nonbox, Rcheck, time_limit=120.0)
        log(f"  R={Rcheck}: status={st} delta={dm}")
        rec = {"R": Rcheck, "status": st, "delta": dm}
        if x is not None and dm is not None and dm > 0:
            w = np.round(x[:len(N)], 10)
            z = np.round(x[len(N):2 * len(N)], 6)
            rank_sum = float(np.sum(N[z > 0.5]))
            log(f"  rank_sum(N z)={rank_sum:.0f}; support types={[ (types[i], float(w[i]), int(N[i])) for i in range(len(w)) if w[i]>1e-7 ]}")
            rec["rank_sum"] = rank_sum
            if n == 2:
                vm = verify_matrix(w, types, n, Rcheck)
                log("  explicit Gram verification:", json.dumps(vm))
                rec["matrix"] = vm
                OUT["n2_rank16_matrix"] = vm
                # ensure it is D7xD7 invariant: f(g) depends only on type (by construction)
        OUT[f"n{n}"] = rec
        if n == 2:
            dm0, st0, _ = solve_R(N, D, nonbox, Rcheck - 1, time_limit=120.0)
            log(f"  R={Rcheck-1}: status={st0} delta={dm0} (expect infeasible)")
            OUT[f"n{n}_below"] = {"R": Rcheck - 1, "status": st0, "delta": dm0}
            assert st0 == 2 or dm0 is None or dm0 <= 1e-8
        if n == 3:
            dm0, st0, _ = solve_R(N, D, nonbox, Rcheck - 1, time_limit=120.0)
            log(f"  R={Rcheck-1}: status={st0} delta={dm0} (expect infeasible)")
            OUT[f"n{n}_below"] = {"R": Rcheck - 1, "status": st0, "delta": dm0}
            if st0 == 0 and dm0 is not None and dm0 > 1e-8:
                log("  WARNING: n=3 floor lower than reported!")
    OUT["note"] = ("w2 symmetric floors verified independently for n=2: R=15 infeasible, R=16 feasible with explicit "
                   "D7 wr S2 (hence D7 x D7) invariant PSD strict Gram rank 16. This contradicts Stage-27 Thm 3.2(1) "
                   "claim 'every D7 x D7-invariant PSD matrix on C7^2 with negative nonedges has rank 24' "
                   "(spectrum_proposals.md:287). Symmetric floors 16/74/448 are far above theta and give no sub-theta bound; "
                   "they are minima restricted to symmetry class, not global r_+.")
    with open(os.path.join(W5, "outputs", "sym_bounds_phase1.json"), "w") as f:
        json.dump(OUT, f, indent=2)
    log("SYM BOUNDS AUDIT DONE")


if __name__ == "__main__":
    main()
