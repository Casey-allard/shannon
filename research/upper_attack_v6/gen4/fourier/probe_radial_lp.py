#!/usr/bin/env python3
"""Solve the EXACT n-variable Radial (Weight-Class) Lovasz Dual LP on U = W^perp:
   q(u) = c_{wt(u)} for u in E(G_U), q(0) = 1,
   max 1 + sum_w |E_w(U)| c_w  s.t.  1 + sum_w c_w * hat(E_w)(xi) >= 0  for all xi in F_7^n / W.
Compare:
  (1) Global Lovasz (1/(1+c(W)))
  (2) Theorem S4
  (3) Exponentially Boosted Phi_U^{(beta)}
  (4) EXACT Radial Dual LP (c_1, ..., c_n)
across W_3, U_4, U_5, W_3^2, (6,2), (7,2) #39, U_{8,2}, (9,3), (10,3), (8,3)!
"""
import math, itertools, time
import numpy as np
from scipy.optimize import linprog

pi = math.pi
c_pi7 = math.cos(pi / 7)
theta7 = 7 * c_pi7 / (1 + c_pi7)
alpha = 0.5 / c_pi7

def rref_G(W_rows):
    W_b = np.array(W_rows, dtype=int) % 7
    r, n = W_b.shape
    k = n - r
    M = W_b.copy()
    piv_cols = []
    row = 0
    for col in range(n):
        piv = None
        for i in range(row, r):
            if M[i, col] % 7 != 0:
                piv = i; break
        if piv is None: continue
        M[[row, piv]] = M[[piv, row]]
        inv = pow(int(M[row, col]), 5, 7)
        M[row] = (M[row] * inv) % 7
        for i in range(r):
            if i != row and M[i, col] != 0:
                M[i] = (M[i] - M[i, col] * M[row]) % 7
        piv_cols.append(col)
        row += 1
    free_cols = [c for c in range(n) if c not in piv_cols]
    G = np.zeros((k, n), dtype=int)
    for idx, fc in enumerate(free_cols):
        G[idx, fc] = 1
        for i, pc in enumerate(piv_cols):
            G[idx, pc] = (-M[i, fc]) % 7
    return G, n, r, k

def solve_radial_lp(W_rows):
    G, n, r, k = rref_G(W_rows)
    xs = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int16)
    us = (xs @ G) % 7
    mask = np.all((us == 0) | (us == 1) | (us == 6), axis=1)
    xs_e = xs[mask]
    wts = np.count_nonzero(us[mask], axis=1)
    active_wts = sorted(set(int(w) for w in wts if w > 0))
    m_w = len(active_wts)
    U_sz = 7 ** k
    # Compute exact Fourier transform of each weight shell E_w
    A_cols = []
    counts = []
    for w in active_wts:
        sel = (wts == w)
        counts.append(int(np.sum(sel)))
        arr = np.zeros((7,) * k, dtype=np.float64)
        arr[tuple(xs_e[sel].T)] = 1.0
        spec = np.fft.fftn(arr).real.ravel()
        A_cols.append(spec)
    A = np.column_stack(A_cols)  # (U_sz, m_w)
    # Deduplicate identical rows of A (rounded to 1e-10) for instant LP!
    _, uniq_idx = np.unique(np.round(A, 9), axis=0, return_index=True)
    A_u = A[uniq_idx]
    # LP: max sum counts[j]*c[j] s.t. -A_u @ c <= 1 (i.e. 1 + A_u @ c >= 0), c unbounded!
    res = linprog(c=-np.array(counts, dtype=np.float64),
                  A_ub=-A_u, b_ub=np.ones(len(A_u)),
                  bounds=[(None, None)] * m_w, method="highs")
    lam0_opt = 1.0 - res.fun
    c_opt = res.x
    # Verify exact minimum over ALL U_sz eigenvalues!
    min_eig = float(np.min(1.0 + A @ c_opt))
    ratio_rad = U_sz / (lam0_opt * (theta7 ** n))
    # Compare with global Lovasz (c_w = alpha^w):
    c_glob = np.array([alpha ** w for w in active_wts])
    lam0_glob = 1.0 + float(np.dot(counts, c_glob))
    ratio_glob = U_sz / (lam0_glob * (theta7 ** n))
    return dict(n=n, r=r, k=k, active_wts=active_wts, counts=counts,
                ratio_glob=ratio_glob, ratio_rad=ratio_rad,
                c_opt=c_opt, c_ratio=c_opt / c_glob, min_eig=min_eig, n_uniq=len(A_u))

cases = [
    ("W_3 (3,1)", [[1, 2, 3]]),
    ("U_4 (4,1)", [[1, 1, 2, 3]]),
    ("U_5 (5,1)", [[1, 1, 2, 3, 4]]),
    ("W_3 x W_3 (6,2)", [[1, 0, 2, 3, 0, 0], [0, 1, 0, 0, 2, 3]]),
    ("(7,2) #39", [[1, 0, 1, 3, 0, 3, 5], [0, 1, 2, 3, 2, 0, 3]]),
    ("U_{8,2} (8,2)", [[1, 0, 0, 5, 0, 3, 2, 1], [0, 1, 2, 4, 3, 5, 1, 6]]),
]

print("=== 1. Exact Radial (Weight-Class) Lovasz Dual LP on Benchmarks ===")
for name, W_rows in cases:
    r = solve_radial_lp(W_rows)
    prof = ", ".join(f"w={w}:{cr:.3f}" for w, cr in zip(r["active_wts"], r["c_ratio"]))
    print(f"  {name:16s}: glob={r['ratio_glob']:.6f} -> RADIAL={r['ratio_rad']:.6f} "
          f"(min_eig={r['min_eig']:+.1e}, uniq={r['n_uniq']}) | c_w/a^w: [{prof}]")

print("\n=== 2. Radial Dual LP on Pure-Kernel (9, 3) and (10, 3) (incl. those with |Z|>0!) ===")
rng = np.random.default_rng(2026)
coeffs_l3 = []
for a in range(7):
    for b in range(7):
        for c in range(7):
            v = (a, b, c)
            if v == (0,0,0): continue
            for x in v:
                if x != 0:
                    if x == 1: coeffs_l3.append(v)
                    break
coeffs_l3 = np.array(coeffs_l3, dtype=int)

def is_pk3(W_b):
    reps = (coeffs_l3 @ W_b) % 7
    return bool(np.all(np.any((reps==1)|(reps==6), axis=1) &
                       np.any((reps==2)|(reps==5), axis=1) &
                       np.any((reps==3)|(reps==4), axis=1)))

for (n, r_dim, target_cnt) in [(9, 3, 4), (10, 3, 6)]:
    found = 0
    for _ in range(30000):
        P = rng.integers(0, 7, size=(r_dim, n - r_dim))
        W_b = np.hstack([np.eye(r_dim, dtype=int), P])
        if not is_pk3(W_b): continue
        found += 1
        res = solve_radial_lp(W_b)
        prof = ", ".join(f"w={w}:{cr:.2f}" for w, cr in zip(res["active_wts"], res["c_ratio"]))
        print(f"  pk({n},{r_dim}) #{found}: RADIAL={res['ratio_rad']:.6f} (per-coord={res['ratio_rad']**(1/n):.6f}) | c_w/a^w: [{prof}]")
        if found >= target_cnt:
            break
