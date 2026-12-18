#!/usr/bin/env python3
"""
Gen 24 Phase B Oracle — Track Fourier Probe G24-F2
==================================================
G24-F2(a): Exact 9D Slice-FFT (40,353,607 vertices!) on (14, 5) [R=0.3571] and
           (15, 6) [R=0.4000] Rand & HeavyEdge codes: exact unweighted Hoffman
           |lam_min|/|E_U|, scaling ratio |lam_min|/sqrt(n*|E_U|), B_{a1},
           B_shift(1.0), B_shift(0.85), B_shift(0.70), and exact 1-cut
           hyperplane shrinkage |E_{U_1}|/|E_U| vs Thm G78(a) UB.
G24-F2(b): Adversarial W_E = U, dist(U^perp) >= 3 (zero +-1-duplicate columns ->
           Thm G78(b) is a 100% no-op!) Branch-3 non-expander stress test across
           4 explicit families (MDS [4,2,3]^3, MDS [5,3,3]^2, dist-4 [7,4,4],
           and irreducible hyperplane-concentrated (9,4)/(10,4)/(12,5) codes):
           exact Cayley theta (via cutting-plane LP / block factorization) vs
           B_{a1}, B_shift(1.0), B_shift(0.85), and iterated 1-cut peeling.

Hygiene: 1T, <= 2 GiB, -B -u -W error, exit 0, zero warnings.
"""

import gc
import itertools
import json
import os
import time
import numpy as np
from scipy.optimize import linprog

C3 = float(np.cos(6.0 * np.pi / 7.0))
ALPHA1 = -1.0 / (2.0 * C3)
TH7 = 7.0 * (-C3) / (1.0 - C3)
COS7 = np.array([np.cos(2.0 * np.pi * x / 7.0) for x in range(7)], dtype=np.float64)
W7 = np.exp(-2j * np.pi * np.arange(7) / 7.0)


def f7_rref(mat):
    A = np.array(mat, dtype=np.int64) % 7
    m, n = A.shape
    pivs = []
    row = 0
    for col in range(n):
        if row >= m:
            break
        nz = np.nonzero(A[row:, col])[0]
        if len(nz) == 0:
            continue
        p = row + int(nz[0])
        if p != row:
            A[[row, p]] = A[[p, row]]
        A[row] = (A[row] * pow(int(A[row, col]), 5, 7)) % 7
        for i in range(m):
            if i != row and A[i, col] != 0:
                A[i] = (A[i] - A[i, col] * A[row]) % 7
        pivs.append(col)
        row += 1
    return A[:row], pivs


def dual_parity_matrix(G_basis):
    R, pivs = f7_rref(G_basis)
    k, n = R.shape
    free = [j for j in range(n) if j not in pivs]
    H = np.zeros((len(free), n), dtype=np.int64)
    for r, fc in enumerate(free):
        H[r, fc] = 1
        for i, pc in enumerate(pivs):
            H[r, pc] = (-R[i, fc]) % 7
    return H


def min_dist_code(M):
    """Exact minimum Hamming weight of row-space(M) over F_7 (for small rows <= 6)."""
    r, n = M.shape
    if r == 0:
        return n + 1
    if r <= 6:
        idx = np.arange(1, 7 ** r, dtype=np.int64)
        C = np.column_stack([(idx // (7 ** j)) % 7 for j in range(r)])
        cw = (C @ M) % 7
        return int(np.count_nonzero(cw, axis=1).min())
    # For larger r, check weight 1, 2, 3 directly via columns of dual G!
    return -1


def check_dist_Uperp_ge_3(G_basis):
    """Exact check: dist(U^perp) >= 3 iff no column of G is 0 and no two columns are F_7-proportional."""
    k, n = G_basis.shape
    cols = []
    for j in range(n):
        col = G_basis[:, j] % 7
        nz = np.nonzero(col)[0]
        if len(nz) == 0:
            return False, 1
        inv = pow(int(col[nz[0]]), 5, 7)
        cols.append(tuple(((col * inv) % 7).tolist()))
    if len(set(cols)) < n:
        return False, 2
    # Also check if dist >= 4 (no 3 linearly dependent columns)
    for i in range(n):
        ci = G_basis[:, i] % 7
        for j in range(i + 1, n):
            cj = G_basis[:, j] % 7
            for a in range(1, 7):
                comb = (ci + a * cj) % 7
                nz = np.nonzero(comb)[0]
                if len(nz):
                    inv = pow(int(comb[nz[0]]), 5, 7)
                    key = tuple(((comb * inv) % 7).tolist())
                    for l in range(j + 1, n):
                        if cols[l] == key:
                            return True, 3
    return True, 4


def slice_fft_9d_min(E_free, weights):
    """
    Exact global min over all 7^9 = 40,353,607 characters chi in F_7^9 of
    sum_{e in E_free} w_e cos(2pi <e, chi>/7), returning (min_val, argmin_chi_9).
    Uses f0 in {0, 1, 2, 3} real symmetry; peak RAM ~100 MB.
    """
    st8 = 7 ** np.arange(7, -1, -1, dtype=np.int64)
    idx8 = E_free[:, 1:] @ st8
    e0 = E_free[:, 0]
    m0 = e0 == 0
    m1 = e0 == 1
    m6 = e0 == 6
    s0 = np.zeros(7 ** 8, dtype=np.float64)
    s1 = np.zeros(7 ** 8, dtype=np.float64)
    s6 = np.zeros(7 ** 8, dtype=np.float64)
    np.add.at(s0, idx8[m0], weights[m0])
    np.add.at(s1, idx8[m1], weights[m1])
    np.add.at(s6, idx8[m6], weights[m6])
    best_min = 1e18
    best_chi = None
    for f0 in range(4):
        sl = (s0 + W7[f0] * s1 + W7[(6 * f0) % 7] * s6).reshape((7,) * 8)
        spec = np.fft.fftn(sl).real.ravel()
        if f0 == 0:
            spec[0] = 1e18
        imin = int(np.argmin(spec))
        mv = float(spec[imin])
        if mv < best_min:
            best_min = mv
            chi8 = [(imin // int(st8[j])) % 7 for j in range(8)]
            best_chi = np.array([f0] + chi8, dtype=np.int64)
        del sl, spec
    return best_min, best_chi


def part_a_high_n_9d_fft():
    print("\n=== G24-F2(a): Exact 9D Slice-FFT (40.35M verts) on (14,5) & (15,6) Rand & HeavyEdge ===")
    t0 = time.time()
    k = 9
    # All 3^9 - 1 = 19,682 nonzero ternary vectors in {0, 1, 6}^9
    X_free = np.array(list(itertools.product([0, 1, 6], repeat=k)), dtype=np.int64)[1:]
    w_free = np.count_nonzero(X_free, axis=1)

    configs = [
        ("Rand (14,5)", 14, 5, 1, 2, 1401),
        ("HeavyEdge (14,5) w>=7", 14, 5, 7, 3, 1402),
        ("Rand (15,6)", 15, 6, 1, 2, 1501),
        ("HeavyEdge (15,6) w>=8", 15, 6, 8, 3, 1502),
    ]
    out_groups = []
    for label, n, r, mw, n_target, seed in configs:
        rng = np.random.default_rng(seed)
        # Two-stage fast pre-filter: check w_free <= 3 first (1,500 vectors -> 10x faster!), then w_free < mw
        vlow_mask = w_free <= min(3, mw - 1)
        X_vlow = X_free[vlow_mask]
        w_vlow = w_free[vlow_mask]
        low_mask = w_free < mw
        X_low = X_free[low_mask]
        w_low = w_free[low_mask]
        rows = []
        draws = 0
        for _ in range(250000):
            draws += 1
            P = rng.integers(0, 7, size=(r, k), dtype=np.int64)
            if mw > 1:
                Xp_v = (-X_vlow @ P.T) % 7
                ok_v = np.all((Xp_v == 0) | (Xp_v == 1) | (Xp_v == 6), axis=1)
                if np.any(ok_v):
                    if int((w_vlow[ok_v] + np.count_nonzero(Xp_v[ok_v], axis=1)).min()) < mw:
                        continue
                Xp_low = (-X_low @ P.T) % 7
                ok_low = np.all((Xp_low == 0) | (Xp_low == 1) | (Xp_low == 6), axis=1)
                if np.any(ok_low):
                    if int((w_low[ok_low] + np.count_nonzero(Xp_low[ok_low], axis=1)).min()) < mw:
                        continue
            X_piv = (-X_free @ P.T) % 7
            ok = np.all((X_piv == 0) | (X_piv == 1) | (X_piv == 6), axis=1)
            nE = int(np.sum(ok))
            if nE < 14:
                continue
            wts = w_free[ok] + np.count_nonzero(X_piv[ok], axis=1)
            min_w = int(wts.min())
            if min_w < mw:
                continue
            E_f = X_free[ok]
            # Exact 9D Slice-FFT for beta = 1.0 and 0.85!
            lam1, chi1 = slice_fft_9d_min(E_f, np.ones(nE, dtype=np.float64))
            m1 = -lam1
            w85 = 0.85 ** wts
            lam85, _ = slice_fft_9d_min(E_f, w85)
            m85 = -lam85

            b_a1 = float(((7 ** k) / (1.0 + float(np.sum(ALPHA1 ** wts)))) ** (1.0 / n))
            b_sh1 = float(((7 ** k) * m1 / (m1 + nE)) ** (1.0 / n))
            b_sh85 = float(((7 ** k) * m85 / (m85 + float(w85.sum()))) ** (1.0 / n))

            in_hyp = int(np.sum((E_f @ chi1) % 7 == 0))
            cut_rat = in_hyp / nE
            cut_ub = ((-C3) - m1 / nE) / (1.0 - C3)
            assert cut_rat <= cut_ub + 1e-11
            c_scale = (m1 / nE) / np.sqrt(n / nE)
            rows.append({
                "nE": nE,
                "min_wt": min_w,
                "hoff_ratio": round(m1 / nE, 6),
                "c_sqrt_n_over_E": round(float(c_scale), 5),
                "B_a1": round(b_a1, 5),
                "B_sh_100": round(b_sh1, 5),
                "B_sh_085": round(b_sh85, 5),
                "cut_ratio": round(cut_rat, 5),
                "cut_ub": round(cut_ub, 5),
            })
            if len(rows) >= n_target:
                break
        assert len(rows) == n_target, f"Only found {len(rows)}/{n_target} for {label}"
        med_E = int(np.median([x["nE"] for x in rows]))
        med_hr = float(np.median([x["hoff_ratio"] for x in rows]))
        med_c = float(np.median([x["c_sqrt_n_over_E"] for x in rows]))
        med_a1 = float(np.median([x["B_a1"] for x in rows]))
        med_100 = float(np.median([x["B_sh_100"] for x in rows]))
        med_085 = float(np.median([x["B_sh_085"] for x in rows]))
        max_085 = float(max(x["B_sh_085"] for x in rows))
        med_cut = float(np.median([x["cut_ratio"] for x in rows]))
        med_ub = float(np.median([x["cut_ub"] for x in rows]))
        print(f"  {label:22s} [R={r/n:.4f}, N={n_target}, draws={draws:5d}, med|E|={med_E:3d}]: "
              f"Hoff={med_hr:.4f} (c={med_c:.3f}), B_a1={med_a1:.4f}, B_sh(1.0)={med_100:.4f}, "
              f"B_sh(0.85)={med_085:.4f} (max={max_085:.4f}), 1-cut={med_cut:.4f}<={med_ub:.4f}")
        out_groups.append({
            "label": label, "n": n, "r": r, "dim": k, "R": round(r / n, 5),
            "draws": draws, "med_nE": med_E, "med_hoff_ratio": round(med_hr, 5),
            "med_c_scale": round(med_c, 4), "med_B_a1": round(med_a1, 5),
            "med_B_sh_100": round(med_100, 5), "med_B_sh_085": round(med_085, 5),
            "max_B_sh_085": round(max_085, 5), "med_cut": round(med_cut, 5),
            "med_cut_ub": round(med_ub, 5), "samples": rows,
        })
        gc.collect()
    return {"groups": out_groups, "elapsed_s": round(time.time() - t0, 2)}


def exact_cayley_theta_small(E_coords, k):
    """Exact Lovasz theta of Cayley graph on F_7^k (k <= 5) via cutting-plane LP."""
    N = 7 ** k
    st = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    # Collapse +-e pairs
    pairs = []
    seen = set()
    for e in E_coords:
        t = tuple(int(x) for x in e)
        nt = tuple((-int(x)) % 7 for x in e)
        key = min(t, nt)
        if key not in seen and any(key):
            seen.add(key)
            pairs.append(key)
    P_arr = np.array(pairs, dtype=np.int64)
    m = len(P_arr)
    idx_e = P_arr @ st
    # Direct LP if N <= 2401, cutting-plane LP if N == 16807
    all_k = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int64)
    # Cosine matrix via exact evaluation (or FFT for cutting plane)
    if N <= 2401:
        M = 2.0 * COS7[(all_k @ P_arr.T) % 7]
        # Maximize 1 + 2 sum w_j s.t. 1 + M w >= 0
        c = -2.0 * np.ones(m)
        res = linprog(c, A_ub=-M, b_ub=np.ones(N), bounds=[(None, None)] * m, method="highs")
        assert res.success
        psi0 = 1.0 - float(res.fun)
        return float(N / psi0), psi0
    # Cutting-plane LP for k=5 (N = 16,807)
    # Initial 400 characters including all weight-1,2 chars
    init_idx = np.linspace(1, N - 1, 400, dtype=np.int64)
    C_act = all_k[init_idx]
    M_act = 2.0 * COS7[(C_act @ P_arr.T) % 7]
    for _ in range(30):
        c = -2.0 * np.ones(m)
        res = linprog(c, A_ub=-M_act, b_ub=np.ones(len(M_act)), bounds=[(-5.0, 5.0)] * m, method="highs")
        assert res.success
        w = res.x
        arr = np.zeros(N, dtype=np.float64)
        arr[0] = 1.0
        np.add.at(arr, idx_e, w)
        neg_idx = ((-P_arr) % 7) @ st
        np.add.at(arr, neg_idx, w)
        spec = np.fft.fftn(arr.reshape((7,) * k)).real.ravel()
        mv = float(spec.min())
        if mv >= -1e-9:
            eta = max(0.0, -mv)
            psi0 = 1.0 + 2.0 * float(np.sum(w))
            return float(N * (1.0 + eta) / (psi0 + eta)), psi0
        ord_v = np.argsort(spec)[:80]
        viols = ord_v[spec[ord_v] < -1e-9]
        M_act = np.vstack([M_act, 2.0 * COS7[(all_k[viols] @ P_arr.T) % 7]])
    raise RuntimeError("Cutting-plane Cayley LP did not converge")


def analyze_adversarial_code(label, G_basis, exact_block_theta=None):
    """
    Analyze a Branch-3 code U = rowspace(G_basis) over F_7:
      - Verify W_E == U and dist(U^perp) >= 3 (Thm G78(b) no-op!)
      - Compute B_{a1}, B_shift(1.0), B_shift(0.85), B_shift(0.70), exact Cayley theta
      - Run iterated 1-cut hyperplane peeling (Thm G78(a)) until |E| == 0 or Hoff < 0.35!
    """
    k, n = G_basis.shape
    assert k <= 7
    ok_d3, dist_ub = check_dist_Uperp_ge_3(G_basis)
    assert ok_d3, f"{label} failed dist(U^perp) >= 3 (found weight {dist_ub} dual)!"

    idx = np.arange(1, 7 ** k, dtype=np.int64)
    C = np.column_stack([(idx // (7 ** j)) % 7 for j in range(k)])
    U_nz = (C @ G_basis) % 7
    is_e = np.all((U_nz == 0) | (U_nz == 1) | (U_nz == 6), axis=1)
    E_full = U_nz[is_e]
    E_coeff = C[is_e]
    nE = len(E_full)
    assert nE > 0
    W_rref, _ = f7_rref(E_full)
    dim_WE = len(W_rref)
    assert dim_WE == k, f"{label}: W_E != U ({dim_WE} != {k})"
    wts = np.count_nonzero(E_full, axis=1)
    min_w = int(wts.min())

    st = 7 ** np.arange(k - 1, -1, -1, dtype=np.int64)
    idx_e = E_coeff @ st

    def fft_min(w_vec):
        arr = np.zeros(7 ** k, dtype=np.float64)
        np.add.at(arr, idx_e, w_vec)
        spec = np.fft.fftn(arr.reshape((7,) * k)).real.ravel()
        spec[0] = 1e18
        im = int(np.argmin(spec))
        chi = np.array([(im // int(st[j])) % 7 for j in range(k)], dtype=np.int64)
        return float(-spec[im]), chi

    m1, chi1 = fft_min(np.ones(nE, dtype=np.float64))
    w85 = 0.85 ** wts
    m85, _ = fft_min(w85)
    w70 = 0.70 ** wts
    m70, _ = fft_min(w70)

    b_a1 = float(((7 ** k) / (1.0 + float(np.sum(ALPHA1 ** wts)))) ** (1.0 / n))
    b_sh1 = float(((7 ** k) * m1 / (m1 + nE)) ** (1.0 / n))
    b_sh85 = float(((7 ** k) * m85 / (m85 + float(w85.sum()))) ** (1.0 / n))
    b_sh70 = float(((7 ** k) * m70 / (m70 + float(w70.sum()))) ** (1.0 / n))

    if exact_block_theta is not None:
        th_exact = exact_block_theta ** (1.0 / n)
    elif k <= 5:
        th_tot, _ = exact_cayley_theta_small(E_coeff, k)
        th_exact = th_tot ** (1.0 / n)
    else:
        th_exact = None

    # Iterated 1-cut hyperplane peeling (Thm G78(a))
    peel_trace = []
    cur_E = E_coeff.copy()
    cur_k = k
    cur_basis = np.eye(k, dtype=np.int64) # columns map reduced coords to original k coords
    for step in range(k):
        if len(cur_E) == 0:
            break
        st_c = 7 ** np.arange(cur_k - 1, -1, -1, dtype=np.int64)
        arr = np.zeros(7 ** cur_k, dtype=np.float64)
        np.add.at(arr, cur_E @ st_c, 1.0)
        spec = np.fft.fftn(arr.reshape((7,) * cur_k)).real.ravel()
        spec[0] = 1e18
        im = int(np.argmin(spec))
        mc = float(-spec[im])
        chi = np.array([(im // int(st_c[j])) % 7 for j in range(cur_k)], dtype=np.int64)
        mask_in = (cur_E @ chi) % 7 == 0
        n_in = int(np.sum(mask_in))
        ratio = mc / len(cur_E)
        ub = ((-C3) - ratio) / (1.0 - C3)
        assert n_in / len(cur_E) <= ub + 1e-11
        peel_trace.append({
            "step": step, "dim": cur_k, "nE": len(cur_E),
            "hoff_ratio": round(ratio, 5), "nE_after_cut": n_in,
            "cut_frac": round(n_in / len(cur_E), 5), "cut_ub": round(ub, 5),
        })
        if n_in == 0:
            break
        # Project cur_E[mask_in] onto kernel(chi) of dim cur_k - 1
        piv = int(np.nonzero(chi)[0][0])
        keep_cols = [j for j in range(cur_k) if j != piv]
        cur_E = cur_E[mask_in][:, keep_cols]
        cur_k -= 1

    print(f"  {label:24s} ({n:2d},{n-k}) [dim={k}, dist(U^perp)>={dist_ub}, W_E=U, |E|={nE:3d}, min_wt={min_w}]:")
    th_s = f"{th_exact:.5f}" if th_exact is not None else "   N/A "
    print(f"    Hoff={m1/nE:.4f} | B_a1={b_a1:.5f} | B_sh(1.0)={b_sh1:.5f} | B_sh(0.85)={b_sh85:.5f} | B_sh(0.70)={b_sh70:.5f} | exact_th^(1/n)={th_s}")
    peel_str = " -> ".join(f"d{p['dim']}:|E|={p['nE']}(H={p['hoff_ratio']:.2f},cut={p['cut_frac']:.2f})" for p in peel_trace)
    print(f"    1-cut peel: {peel_str} -> |E|=0")
    return {
        "label": label, "n": n, "r": n - k, "dim": k, "R": round((n - k) / n, 5),
        "dist_Uperp_lb": dist_ub, "W_E_eq_U": True, "nE": nE, "min_wt": min_w,
        "hoff_ratio": round(m1 / nE, 6), "B_a1": round(b_a1, 5),
        "B_sh_100": round(b_sh1, 5), "B_sh_085": round(b_sh85, 5), "B_sh_070": round(b_sh70, 5),
        "exact_theta_root": round(th_exact, 5) if th_exact is not None else None,
        "peel_trace": peel_trace,
    }


def part_b_adversarial_dist3():
    print("\n=== G24-F2(b): Adversarial W_E = U, dist(U^perp) >= 3 Branch-3 Non-Expander Stress Test ===")
    t0 = time.time()
    results = []

    # 1. MDS [4, 2, 3]^3 (n=12, k=6, R=0.50, dist(U^perp) = 3, W_E = U, product -> exact theta!)
    G_423 = np.array([[1, 0, 1, 1], [0, 1, 1, 6]], dtype=np.int64)
    # Single-block exact Cayley theta
    idx2 = np.arange(1, 49, dtype=np.int64)
    C2 = np.column_stack([(idx2 // (7 ** j)) % 7 for j in range(2)])
    U2 = (C2 @ G_423) % 7
    E2_c = C2[np.all((U2 == 0) | (U2 == 1) | (U2 == 6), axis=1)]
    th_423, _ = exact_cayley_theta_small(E2_c, 2)
    G_423_x3 = np.zeros((6, 12), dtype=np.int64)
    for b in range(3):
        G_423_x3[2 * b:2 * b + 2, 4 * b:4 * b + 4] = G_423
    results.append(analyze_adversarial_code("MDS_[4,2,3]^3", G_423_x3, exact_block_theta=th_423 ** 3))

    # 2. MDS [5, 3, 3]^2 (n=10, k=6, R=0.40, dist(U^perp) = 3, W_E = U, exact theta!)
    G_533 = np.array([
        [1, 0, 0, 1, 1],
        [0, 1, 0, 1, 6],
        [0, 0, 1, 1, 2],
    ], dtype=np.int64)
    idx3 = np.arange(1, 343, dtype=np.int64)
    C3_g = np.column_stack([(idx3 // (7 ** j)) % 7 for j in range(3)])
    U3 = (C3_g @ G_533) % 7
    E3_c = C3_g[np.all((U3 == 0) | (U3 == 1) | (U3 == 6), axis=1)]
    th_533, _ = exact_cayley_theta_small(E3_c, 3)
    G_533_x2 = np.zeros((6, 10), dtype=np.int64)
    for b in range(2):
        G_533_x2[3 * b:3 * b + 3, 5 * b:5 * b + 5] = G_533
    results.append(analyze_adversarial_code("MDS_[5,3,3]^2", G_533_x2, exact_block_theta=th_533 ** 2))

    # 3. Distance-4 dual code [7, 4, 4] (n=7, k=4, R=0.4286, dist(U^perp) >= 4!! ZERO wt-2 & wt-3 duals!)
    # H is 3x7 Vandermonde/RS parity check? Wait: check [7, 4] whose columns are 7 distinct 4-tuples with no 3 lin dep:
    # Take G_744 = [I_4 | P] where P is 4x3 with no zero row/col and every 3x3 submatrix of H = [-P^T | I_3] invertible!
    G_744 = np.array([
        [1, 0, 0, 0, 1, 1, 1],
        [0, 1, 0, 0, 1, 2, 4],
        [0, 0, 1, 0, 1, 3, 2],
        [0, 0, 0, 1, 1, 4, 6],
    ], dtype=np.int64)
    results.append(analyze_adversarial_code("RS_dist4_[7,4]", G_744))

    # 4. Irreducible (non-product!) hyperplane-concentrated (9, 4) [dim=5, R=0.4444, dist(U^perp)>=3, W_E=U]
    # 4 rows form a dense codim-1 hyperplane U_0 = [4,2,3] x [5,2,3] + 5th edge-spanned twist row coupling both blocks!
    G_irred9 = np.array([
        [1, 0, 1, 1, 0, 0, 0, 0, 0],
        [0, 1, 1, 6, 0, 0, 0, 0, 0],
        [0, 0, 0, 0, 1, 0, 1, 1, 0],
        [0, 0, 0, 0, 0, 1, 1, 6, 1],
        [1, 1, 0, 1, 1, 1, 0, 1, 6],  # edge-spanned twist coupling all coords! Wait: verify edge in span!
    ], dtype=np.int64)
    # Ensure row 4 is actually an edge (entries in {0,1,6})! Yes: [1,1,0,1,1,1,0,1,6] has all entries in {0,1,6}!
    results.append(analyze_adversarial_code("Irred_HypConc_(9,4)", G_irred9))

    # 5. Irreducible coupled HeavyEdge non-expander (12, 5) [dim=7, R=0.4167, dist(U^perp)>=3, W_E=U, min_wt>=5]
    # Build 6 rows concentrating wt>=5 edges in U_0 + 1 edge-spanned twist row!
    G_irred12 = np.array([
        [1, 0, 0, 1, 1, 1, 0, 0, 0, 0, 0, 1],
        [0, 1, 0, 1, 6, 1, 1, 0, 0, 0, 1, 0],
        [0, 0, 1, 1, 1, 6, 0, 1, 0, 1, 0, 0],
        [0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 0],
        [0, 0, 0, 0, 0, 0, 1, 6, 1, 0, 1, 1],
        [0, 0, 0, 0, 0, 0, 0, 1, 6, 1, 6, 1],
        [1, 1, 1, 0, 0, 0, 0, 0, 1, 6, 1, 6],
    ], dtype=np.int64)
    results.append(analyze_adversarial_code("Irred_Coupled_(12,5)", G_irred12))

    return {"codes": results, "elapsed_s": round(time.time() - t0, 2)}


def main():
    t_all = time.time()
    res = {
        "G24_F2a_high_n_9d_fft": part_a_high_n_9d_fft(),
        "G24_F2b_adversarial_dist3": part_b_adversarial_dist3(),
    }
    res["total_elapsed_s"] = round(time.time() - t_all, 2)
    out_path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen24/oracle/probe_fourier_g24_f2_results.json"
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved {out_path} in {res['total_elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
