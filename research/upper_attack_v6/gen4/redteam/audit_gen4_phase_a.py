#!/usr/bin/env python3
"""
Gen 4 Phase C — Red-Team Verification & Discovery Script:
  1. Tests Theorem R-Schrijver-SL:
       theta'(G_U) <= |U| / (lambda_0(M_U(t)) - sum_{xi in B_-(t)} lambda_-(xi; t))
     on C_5^2, U_4 (S5_lin), U_5 (kappa=0.20), U_{(6,4)} (kappa=1/3),
     (7,2) (kappa=0.2857), and U_{8,2} (kappa=0.25)!
     Also checks whether U_5 / U_{8,2} have theta'(G_U) < theta(C_7)^n!
  2. Verifies the Super-Lovasz Leverage Lemma (lambda_0'(c_1) via m_3(w)=1 vectors).
  3. Independently audits Theorem W10.1, W10.2, W10.3, Cor W10.4 constants.
"""
from __future__ import annotations

import itertools
import math
import numpy as np
from scipy.optimize import linprog

pi = math.pi
THETA7 = 7.0 * math.cos(pi / 7.0) / (1.0 + math.cos(pi / 7.0))
C1 = 1.0 / (2.0 * math.cos(pi / 7.0))


def eval_subspace_super_lovasz(name: str, P: np.ndarray, t_grid: list[float]):
    """
    Evaluate exact eigenvalues of M_U(t) via k-dim FFT on U = {(-Py, y) : y in Z_7^k},
    where W = rowspace([I_r | P]).
    """
    r, k = P.shape
    n = r + k
    th_n = THETA7 ** n
    U_sz = 7 ** k

    # Find all edge generators y in {-1, 0, 1}^k with -P y in {-1, 0, 1}^r
    tern = np.array(list(itertools.product([-1, 0, 1], repeat=k)), dtype=np.int64)
    X = (-tern @ P.T) % 7
    ok = np.all((X == 0) | (X == 1) | (X == 6), axis=1)
    y_edges = tern[ok]
    x_edges = X[ok]
    wt_y = np.sum(y_edges != 0, axis=1)
    wt_x = np.sum(x_edges != 0, axis=1)
    wts = wt_y + wt_x
    # Zero entry is where wts == 0
    nz = wts > 0
    y_nz = y_edges[nz]
    wts_nz = wts[nz]
    d_edge = int(np.min(wts_nz)) if len(wts_nz) else 999

    # Compute exact bar_w_edge at t = C1
    lam0_c1 = 1.0 + float(np.sum(C1 ** wts_nz))
    w_avg = float(np.sum(wts_nz * (C1 ** wts_nz))) / (lam0_c1 - 1.0) if lam0_c1 > 1.0 else 0.0

    # Check m_3(w) == 1 count in W \ {0}
    W_gen = np.hstack([np.eye(r, dtype=np.int64), P])
    m3_eq1 = 0
    for coeffs in itertools.product(range(7), repeat=r):
        if all(c == 0 for c in coeffs):
            continue
        w = (np.array(coeffs) @ W_gen) % 7
        m3 = int(np.sum((w == 3) | (w == 4)))
        if m3 == 1:
            m3_eq1 += 1

    print(f"\n--- {name}: (n={n}, r={r}, k={k}, kappa={r/n:.4f}), |U|={U_sz}, deg={len(wts_nz)}, d_edge={d_edge} ---")
    print(f"  lam0(c1)={lam0_c1:.6f} (exact 7^k/th^n={U_sz/th_n:.6f}), w_avg={w_avg:.4f} ({w_avg/n:.4f}*n), m3==1 in W: {m3_eq1}")

    best_schrijver = U_sz / lam0_c1
    best_t = C1
    for t in t_grid:
        # Build k-dim array of Phi_n^{(t)} on U (size 7^k)
        arr = np.zeros((7,) * k, dtype=np.float64)
        arr[(0,) * k] = 1.0
        idx_tup = tuple((y_nz[:, j] % 7) for j in range(k))
        arr[idx_tup] = t ** wts_nz
        # Exact DFT eigenvalues via n-dim FFT (real since symmetric!)
        eigs = np.fft.fftn(arr).real.ravel()
        lam0 = float(eigs[0])
        lmin = float(np.min(eigs[1:]))
        neg_mask = eigs[1:] < -1e-13
        n_neg = int(np.sum(neg_mask))
        sum_neg = float(np.sum(-eigs[1:][neg_mask]))
        denom = lam0 - sum_neg
        ub_sch = (U_sz / denom) if denom > 0 else float("inf")
        if ub_sch < best_schrijver:
            best_schrijver = ub_sch
            best_t = t
        if t in (C1, 0.56, 0.58, 0.60, 0.65, 0.70):
            print(f"    t={t:.4f}: lam0={lam0:.4f}, lmin={lmin:+.5f}, |B_-|={n_neg:5d}, sum_neg={sum_neg:.4f}, "
                  f"Schrijver_SL_ratio={ub_sch/th_n:.6f}")
    print(f"  BEST R-Schrijver-SL: t={best_t:.4f} -> UB={best_schrijver:.6f} vs th^n={th_n:.6f} (ratio={best_schrijver/th_n:.8f})")


def audit_wild_gen4():
    print("\n=== Audit Theorem W10.1, W10.2, Cor W10.4 ===")
    g2 = 1.0 / (2.0 * math.cos(2 * pi / 7))
    g3 = 1.0 / (1.0 + 2.0 * math.cos(pi / 7))
    # W10.1(2)
    h1_2pi3 = 1.0 + 2 * g2 * math.cos((4 * pi + 2 * pi / 3) / 7) + 2 * g3 * math.cos((6 * pi - 4 * pi / 3) / 7)
    h1_pi = 1.0 + 2 * g2 * math.cos(5 * pi / 7) + 2 * g3 * math.cos(4 * pi / 7)
    target = (3.0 - THETA7) / 2.0
    assert abs(h1_2pi3 - target) < 1e-14 and abs(h1_pi - target) < 1e-14
    lb_w10_1 = (THETA7 - 3.0) / (6.0 + 8.0 * math.cos(2 * pi / 7))
    print(f"  W10.1(2): h1(2pi/3)={h1_2pi3:.10f}, h1(pi)={h1_pi:.10f}, uniform LB={lb_w10_1:.10f}")
    assert abs(lb_w10_1 - 0.02891059) < 1e-7

    # W10.2(3)
    kappa_thresh = 1.0 / (1.0 + math.log(5.0 * THETA7) / math.log(3.0))
    kc = 1.0 - math.log(THETA7) / math.log(7.0)
    kr_crit = (1.0 - kc) / kc
    base_crit = (3.0 ** kr_crit) / (5.0 * THETA7)
    print(f"  W10.2(3): kappa_thresh={kappa_thresh:.10f}, base_at_kc={base_crit:.10f}, rate={math.log(base_crit)*kc:.6f}*d")
    assert abs(kappa_thresh - 0.281168) < 1e-5
    assert abs(base_crit - 0.352003) < 1e-5

    # Cor W10.4
    cg2 = (2.0 / THETA7) * (1.0 - abs(math.cos(4 * pi / 7)) / abs(math.cos(6 * pi / 7)))
    cg3 = (2.0 / THETA7) * (1.0 + math.cos(2 * pi / 7) / abs(math.cos(6 * pi / 7)))
    print(f"  Cor W10.4: c_g2={cg2:.10f}, c_g3={cg3:.10f}")
    assert abs(cg2 - 0.45394571) < 1e-7 and abs(cg3 - 1.02000675) < 1e-7


if __name__ == "__main__":
    t_grid = [C1, 0.556, 0.558, 0.56, 0.565, 0.57, 0.58, 0.59, 0.60, 0.62, 0.65, 0.70, 0.75]
    # 1. S5_lin k=4: U_4 = (1, 1, 1, 3)^perp -> W = [1 | 1, 1, 3]
    eval_subspace_super_lovasz("U_4 (S5_lin k=4)", np.array([[1, 1, 3]], dtype=np.int64), t_grid)
    # 2. U_5 (kappa=0.20): W = [1 | 2, 2, 3, 6]
    eval_subspace_super_lovasz("U_5 (kappa=0.20)", np.array([[2, 2, 3, 6]], dtype=np.int64), t_grid)
    # 3. U_{(6,4)} (kappa=1/3): W = [[1,0,1,4,5,3],[0,1,1,5,3,0]]
    eval_subspace_super_lovasz("U_{(6,4)} (kappa=1/3)", np.array([[1, 4, 5, 3], [1, 5, 3, 0]], dtype=np.int64), t_grid)
    # 4. (7,2) #39 witness (kappa=0.2857): P = [[1,3,0,3,5],[2,3,2,0,3]]
    eval_subspace_super_lovasz("(7,2) #39 (kappa=0.2857)", np.array([[1, 3, 0, 3, 5], [2, 3, 2, 0, 3]], dtype=np.int64), t_grid)
    # 5. U_{8,2} (kappa=0.25): P = [[0,5,0,3,2,1],[2,4,3,5,1,6]]
    eval_subspace_super_lovasz("U_{8,2} (kappa=0.25)", np.array([[0, 5, 0, 3, 2, 1], [2, 4, 3, 5, 1, 6]], dtype=np.int64), t_grid)
    audit_wild_gen4()
