#!/usr/bin/env python3
"""
Experiment A1: Coupled Boolean (sigma, S = B_d sigma) 3-Wave FFT Analysis
across C_5^d and C_7^d certified witnesses, plus Galois hyperplane violations.
"""
import json
import math
import os
import time
import numpy as np


def load_txt_witness(path):
    pts = []
    with open(path, "r") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            pts.append(tuple(int(x) for x in s.split()))
    return pts


def load_c7_3_witness(path):
    with open(path, "r") as f:
        w = json.load(f)
    return [tuple(coord) for h, coord in w["vertices"] if h in (0, 1)]


def build_c5_witnesses():
    i5 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    c5_2 = i5
    c5_3 = [(a, b, c) for (a, b) in i5 for c in (0, 2)]
    c5_4 = [(a, b, c, d) for (a, b) in i5 for (c, d) in i5]
    # Note: alpha(C_5^5) >= 50 via I_5 x I_5 x {0, 2}.
    # Note <(2,2,2,2,2)> is NOT an independent subgroup of C_5^5 because 2*(2,2,2,2,2)=(4,4,4,4,4) ~ 0.
    c5_5_50 = [(a, b, c, d, e) for (a, b) in i5 for (c, d) in i5 for e in (0, 2)]
    return [
        ("C_5^2 (5)", 5, 2, c5_2),
        ("C_5^3 (10)", 5, 3, c5_3),
        ("C_5^4 (25)", 5, 4, c5_4),
        ("C_5^5 (50, I5xI5x{0,2})", 5, 5, c5_5_50),
    ]


def build_c7_witnesses():
    c7_2 = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
    c7_3 = load_c7_3_witness(
        "/home/callard/shannon/research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json"
    )
    c7_4 = load_txt_witness(
        "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"
    )
    c7_5 = load_txt_witness(
        "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt"
    )
    c7_6 = load_txt_witness(
        "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt"
    )
    c7_7 = load_txt_witness(
        "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt"
    )
    c7_7_z7 = load_txt_witness(
        "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/witness_wa_s23c2_w4_C7_7_Z7_multibasin_deep.txt"
    )
    c7_7_chiral = load_txt_witness(
        "/home/callard/shannon/research/04_specialized_attacks/asymptotic_dual_attack/track2_lb/witness_chiral_d7.txt"
    )
    return [
        ("C_7^2 (10)", 7, 2, c7_2),
        ("C_7^3 (33)", 7, 3, c7_3),
        ("C_7^4 (108)", 7, 4, c7_4),
        ("C_7^5 (367)", 7, 5, c7_5),
        ("C_7^6 (1109)", 7, 6, c7_6),
        ("C_7^7 (3686)", 7, 7, c7_7),
        ("C_7^7/Z_7 chiral (3426)", 7, 7, c7_7_z7),
        ("C_7^7 multi-fiber chiral (3430)", 7, 7, c7_7_chiral),
    ]


def build_grid_quantities(n, d):
    """Build B_d_hat, Lovasz weight q(k), and n_high(k) on Z_n^d."""
    ks = np.arange(n)
    omega = np.exp(-2j * np.pi * ks / n)
    b1 = 1.0 + omega  # 1 + exp(-2 pi i k / n)
    q1 = 1.0 + np.cos(2.0 * np.pi * ks / n) / np.cos(np.pi / n)
    high_set = (n // 2, (n + 1) // 2)  # (2,3) for n=5; (3,4) for n=7
    for h in high_set:
        q1[h] = 0.0
    is_high1 = np.zeros(n, dtype=np.int8)
    for h in high_set:
        is_high1[h] = 1

    # Tensor products via broadcasting
    B_hat = np.ones((n,) * d, dtype=np.complex128)
    q = np.ones((n,) * d, dtype=np.float64)
    n_high = np.zeros((n,) * d, dtype=np.int8)
    for ax in range(d):
        shape = [1] * d
        shape[ax] = n
        B_hat *= b1.reshape(shape)
        q *= q1.reshape(shape)
        n_high += is_high1.reshape(shape)

    return B_hat, q, n_high


def box_convolve_exact_int(sigma_int):
    """Exact integer convolution S = 1_{{0,1}^d} * sigma via axis rolls."""
    S = sigma_int.copy()
    for ax in range(S.ndim):
        S = S + np.roll(S, 1, axis=ax)
    return S


def analyze_boolean_field(f_arr, f_hat, q, n_high, B_star_mask, T_mask):
    r"""Compute exact 3-wave decomposition and shell-pair matrix on B* = B_n \ {0}."""
    N = f_arr.size
    d = f_arr.ndim
    M = float(np.sum(f_arr))
    rho = M / N
    q0 = float(q[(0,) * d])

    f_hat_Bstar = np.where(B_star_mask, f_hat, 0.0)
    f_hat_T = np.where(T_mask, f_hat, 0.0)

    f_Bstar = np.fft.ifftn(f_hat_Bstar)
    f_T = np.fft.ifftn(f_hat_T)

    W_full = np.fft.fftn(f_T * f_T)
    C_full = 2.0 * np.fft.fftn(f_Bstar * f_T)
    Q_full = np.fft.fftn(f_Bstar * f_Bstar)

    W = W_full[B_star_mask]
    C = C_full[B_star_mask]
    Q = Q_full[B_star_mask]
    fB = f_hat[B_star_mask]
    qB = q[B_star_mask]

    lhs = (1.0 - 2.0 * rho) * fB
    rhs = W + C + Q
    bool_3wave_err = float(np.max(np.abs(lhs - rhs)) / N) if fB.size > 0 else 0.0

    # Norms and ratios
    norm_W = float(np.linalg.norm(W))
    norm_C = float(np.linalg.norm(C))
    norm_Q = float(np.linalg.norm(Q))
    norm_lhs = float(np.linalg.norm(lhs))
    norm_fB = float(np.linalg.norm(fB))
    norm_WpC = float(np.linalg.norm(W + C))

    cos_WC = float(np.real(np.vdot(W, C)) / (norm_W * norm_C)) if (norm_W > 1e-10 and norm_C > 1e-10) else 0.0
    ratio_WpC_W = float(norm_WpC / norm_W) if norm_W > 1e-10 else 0.0

    # Lovasz q-weighted quantities
    R_d = float(np.sum(qB * (np.abs(fB) ** 2)) / (M * M)) if M > 0 else 0.0
    W_q_raw = float(np.sum(qB * (np.abs(W) ** 2)) / (M * M)) if M > 0 else 0.0
    C_q_raw = float(np.sum(qB * (np.abs(C) ** 2)) / (M * M)) if M > 0 else 0.0
    Q_q_raw = float(np.sum(qB * (np.abs(Q) ** 2)) / (M * M)) if M > 0 else 0.0
    WpC_q_raw = float(np.sum(qB * (np.abs(W + C) ** 2)) / (M * M)) if M > 0 else 0.0

    denom_1m2rho = (1.0 - 2.0 * rho) ** 2
    W_q_norm = float(W_q_raw / denom_1m2rho) if denom_1m2rho > 1e-15 else None

    cos_q_WC = (
        float(np.real(np.sum(qB * np.conj(W) * C)) / (math.sqrt(W_q_raw * C_q_raw) * M * M))
        if (W_q_raw > 1e-20 and C_q_raw > 1e-20)
        else 0.0
    )
    ratio_q_WpC_W = float(math.sqrt(WpC_q_raw / W_q_raw)) if W_q_raw > 1e-20 else 0.0

    # Exact shell-pair (m1, m2) -> 0 decomposition
    shell_fields = []
    shell_spec_energy = []
    for m in range(1, d + 1):
        mask_m = (n_high == m)
        fm_hat = np.where(mask_m, f_hat, 0.0)
        shell_spec_energy.append(float(np.sum(np.abs(fm_hat) ** 2) / N))
        shell_fields.append(np.fft.ifftn(fm_hat))

    L2_mat = np.zeros((d, d), dtype=np.float64)
    q_mat = np.zeros((d, d), dtype=np.float64)
    W_sum_check = np.zeros_like(W)

    for m1 in range(d):
        for m2 in range(m1, d):
            W_pair = np.fft.fftn(shell_fields[m1] * shell_fields[m2])[B_star_mask]
            e_L2 = float(np.sum(np.abs(W_pair) ** 2))
            e_q = float(np.sum(qB * (np.abs(W_pair) ** 2)))
            L2_mat[m1, m2] = e_L2
            L2_mat[m2, m1] = e_L2
            q_mat[m1, m2] = e_q
            q_mat[m2, m1] = e_q
            if m1 == m2:
                W_sum_check += W_pair
            else:
                W_sum_check += 2.0 * W_pair

    shell_sum_err = float(np.max(np.abs(W_sum_check - W)) / N) if W.size > 0 else 0.0

    # Diagonal vs off-diagonal (unordered pair basis: diag has weight 1, off-diag unordered pair has weight 4 = 2^2)
    diag_L2 = float(np.trace(L2_mat))
    offdiag_unordered_L2 = float(2.0 * (np.sum(L2_mat) - diag_L2))  # sum_{m1<m2} ||2 W_{m1,m2}||^2 = 4 sum_{m1<m2} L2 = 2*(total - diag)
    tot_unordered_L2 = diag_L2 + offdiag_unordered_L2
    diag_L2_frac = float(diag_L2 / tot_unordered_L2) if tot_unordered_L2 > 1e-30 else 0.0
    offdiag_L2_frac = float(offdiag_unordered_L2 / tot_unordered_L2) if tot_unordered_L2 > 1e-30 else 0.0
    shell_coherence_L2 = float((norm_W ** 2) / tot_unordered_L2) if tot_unordered_L2 > 1e-30 else 0.0

    diag_q = float(np.trace(q_mat))
    offdiag_unordered_q = float(2.0 * (np.sum(q_mat) - diag_q))
    tot_unordered_q = diag_q + offdiag_unordered_q
    diag_q_frac = float(diag_q / tot_unordered_q) if tot_unordered_q > 1e-30 else 0.0
    offdiag_q_frac = float(offdiag_unordered_q / tot_unordered_q) if tot_unordered_q > 1e-30 else 0.0
    shell_coherence_q = float((W_q_raw * M * M) / tot_unordered_q) if tot_unordered_q > 1e-30 else 0.0

    return {
        "M": int(round(M)),
        "rho": rho,
        "bool_3wave_id_err": bool_3wave_err,
        "R_d_over_q0": R_d / q0,
        "W_q_raw_over_q0": W_q_raw / q0,
        "W_q_norm_over_q0": (W_q_norm / q0) if W_q_norm is not None else None,
        "C_q_raw_over_q0": C_q_raw / q0,
        "Q_q_raw_over_q0": Q_q_raw / q0,
        "norm_lhs_2": norm_lhs,
        "norm_fB_2": norm_fB,
        "norm_W_2": norm_W,
        "norm_C_2": norm_C,
        "norm_Q_2": norm_Q,
        "cos_W_C": cos_WC,
        "cos_q_W_C": cos_q_WC,
        "ratio_WpC_over_W": ratio_WpC_W,
        "ratio_q_WpC_over_W": ratio_q_WpC_W,
        "shell_spec_L2": shell_spec_energy,
        "shell_sum_err": shell_sum_err,
        "shell_L2_matrix": L2_mat.tolist(),
        "shell_q_matrix": q_mat.tolist(),
        "shell_diag_L2_frac": diag_L2_frac,
        "shell_offdiag_L2_frac": offdiag_L2_frac,
        "shell_coherence_L2": shell_coherence_L2,
        "shell_diag_q_frac": diag_q_frac,
        "shell_offdiag_q_frac": offdiag_q_frac,
        "shell_coherence_q": shell_coherence_q,
    }


def direct_fourier_K3_check(sigma_hat, B_hat, n, d):
    """
    Direct O(N^2) Fourier-space check for d=2,3:
      max_k | sum_{k1+k2=k} (K_3(k1,k2) - 1) sigma_hat(k1) sigma_hat(k2) | / N
    where K_3(k1, k2) = B_hat(k1) * B_hat(k2) / B_hat(k1 + k2).
    """
    N = n ** d
    coords = np.indices((n,) * d).reshape(d, N).T  # (N, d)
    sh = sigma_hat.reshape(N)
    bh = B_hat.reshape(N)

    # Index of (k1 + k2) mod n
    strides = np.array([n ** (d - 1 - j) for j in range(d)], dtype=np.int64)
    # sum_coords[i, j] = (coords[i] + coords[j]) % n
    sum_coords = (coords[:, None, :] + coords[None, :, :]) % n
    sum_idx = np.tensordot(sum_coords, strides, axes=([-1], [0]))  # (N, N)

    K3 = (bh[:, None] * bh[None, :]) / bh[sum_idx]
    terms = (K3 - 1.0) * (sh[:, None] * sh[None, :])

    # Accumulate by k = sum_idx
    acc_re = np.bincount(sum_idx.ravel(), weights=np.real(terms).ravel(), minlength=N)
    acc_im = np.bincount(sum_idx.ravel(), weights=np.imag(terms).ravel(), minlength=N)
    acc = acc_re + 1j * acc_im
    return float(np.max(np.abs(acc)) / N)


def additive_energy_norm(f_hat, M, N):
    if M <= 0:
        return 0.0
    E = float(np.sum(np.abs(f_hat) ** 4) / N)
    return E / (M ** 3)


def analyze_witness(name, n, d, pts):
    t0 = time.time()
    N = n ** d
    sigma_int = np.zeros((n,) * d, dtype=np.int64)
    for p in pts:
        assert len(p) == d, f"{name}: dim mismatch"
        sigma_int[tuple(c % n for c in p)] += 1
    assert sigma_int.max() == 1 and sigma_int.min() == 0, f"{name}: duplicate vertices!"
    M = int(sigma_int.sum())
    assert M == len(pts)

    # Exact independence assertion via S = B_d * sigma in {0, 1}
    S_int = box_convolve_exact_int(sigma_int)
    assert S_int.min() >= 0 and S_int.max() <= 1, (
        f"{name}: NOT INDEPENDENT! max(S)={S_int.max()}"
    )
    assert int(S_int.sum()) == (2 ** d) * M
    V_int = 1 - S_int
    assert V_int.min() >= 0 and V_int.max() <= 1

    sigma = sigma_int.astype(np.float64)
    S = S_int.astype(np.float64)
    V = V_int.astype(np.float64)

    B_hat, q, n_high = build_grid_quantities(n, d)
    B_mask = (n_high == 0)
    B_star_mask = B_mask.copy()
    B_star_mask[(0,) * d] = False
    T_mask = ~B_mask

    sigma_hat = np.fft.fftn(sigma)
    S_hat = np.fft.fftn(S)
    V_hat = np.fft.fftn(V)

    # Verify S_hat == B_hat * sigma_hat
    conv_err = float(np.max(np.abs(S_hat - B_hat * sigma_hat)) / N)
    assert conv_err < 1e-10, f"{name}: conv_err={conv_err}"

    # Verify Lovasz identity: M == (1/N) sum_{B_n} q(k) |sigma_hat(k)|^2
    lov_lhs = float(np.sum(q[B_mask] * (np.abs(sigma_hat[B_mask]) ** 2)) / N)
    lov_err = abs(lov_lhs - M) / M
    assert lov_err < 1e-10, f"{name}: lov_err={lov_err}"

    # Hard-Core 3-Wave Annihilation Identity
    fft_S2 = np.fft.fftn(S * S)
    fft_sig2 = np.fft.fftn(sigma * sigma)
    hc_real_err = float(np.max(np.abs(fft_S2 - B_hat * fft_sig2)) / N)
    assert hc_real_err < 1e-10, f"{name}: hc_real_err={hc_real_err}"

    hc_fourier_direct_err = None
    if d <= 3:
        hc_fourier_direct_err = direct_fourier_K3_check(sigma_hat, B_hat, n, d)
        assert hc_fourier_direct_err < 1e-10, f"{name}: hc_fourier_direct_err={hc_fourier_direct_err}"

    theta_1d = n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))
    theta_d = theta_1d ** d

    sig_res = analyze_boolean_field(sigma, sigma_hat, q, n_high, B_star_mask, T_mask)
    S_res = analyze_boolean_field(S, S_hat, q, n_high, B_star_mask, T_mask)

    E_sig = additive_energy_norm(sigma_hat, M, N)
    E_S = additive_energy_norm(S_hat, (2 ** d) * M, N)
    E_V = additive_energy_norm(V_hat, N - (2 ** d) * M, N)

    eta_eff = (theta_d / M) ** (1.0 / d) - 1.0
    elapsed = time.time() - t0

    print(
        f"[{name:30s}] M={M:5d} | theta^d/M={theta_d/M:.5f} | "
        f"sig R/q0={sig_res['R_d_over_q0']:.5f} W_q/q0={sig_res['W_q_raw_over_q0']:.5f} "
        f"cos(W,C)={sig_res['cos_W_C']:+.4f} | "
        f"S W_q/q0={S_res['W_q_raw_over_q0']:.5f} cos(W,C)={S_res['cos_W_C']:+.4f} | "
        f"hc_err={hc_real_err:.2e} ({elapsed:.2f}s)"
    )

    return {
        "name": name,
        "n": n,
        "d": d,
        "N": N,
        "M": M,
        "theta_d": theta_d,
        "theta_d_over_M": theta_d / M,
        "eta_eff": eta_eff,
        "S_fill": ((2 ** d) * M) / N,
        "V_fill": (N - (2 ** d) * M) / N,
        "conv_err": conv_err,
        "lovasz_parseval_rel_err": lov_err,
        "hc_3wave_real_err": hc_real_err,
        "hc_3wave_fourier_direct_err": hc_fourier_direct_err,
        "E_sigma_over_M3": E_sig,
        "E_S_over_S3": E_S,
        "E_V_over_V3": E_V,
        "sigma": sig_res,
        "S": S_res,
    }


def analyze_galois_hyperplanes():
    """Measure exact massive violation of Hard-Core 3-Wave Annihilation on H_d = c^perp in F_7^d."""
    cases = [
        ("H_3 = (1,2,3)^perp", 7, (1, 2, 3)),
        ("H_4 = (1,2,3,1)^perp", 7, (1, 2, 3, 1)),
        ("H_5 = (1,2,3,1,2)^perp", 7, (1, 2, 3, 1, 2)),
    ]
    out = []
    for name, n, c in cases:
        d = len(c)
        N = n ** d
        coords = np.indices((n,) * d)
        dot = np.zeros((n,) * d, dtype=np.int64)
        for j, cj in enumerate(c):
            dot += cj * coords[j]
        sigma_int = ((dot % n) == 0).astype(np.int64)
        M = int(sigma_int.sum())
        S_int = box_convolve_exact_int(sigma_int)

        sigma = sigma_int.astype(np.float64)
        S = S_int.astype(np.float64)
        B_hat, q, n_high = build_grid_quantities(n, d)
        B_star_mask = (n_high == 0)
        B_star_mask[(0,) * d] = False

        sigma_hat = np.fft.fftn(sigma)
        fft_S2 = np.fft.fftn(S * S)
        fft_sig2 = np.fft.fftn(sigma * sigma)

        # Real-space residual: max |FFT(S^2) - B_hat * FFT(sigma^2)| / N
        hc_real_viol = float(np.max(np.abs(fft_S2 - B_hat * fft_sig2)) / N)
        # Fourier K_3 - 1 residual: max |(FFT(S^2)/B_hat - FFT(sigma^2))| (= max |sum (K_3 - 1) sig_hat sig_hat| / N)
        hc_k3_viol = float(np.max(np.abs(fft_S2 / B_hat - fft_sig2)))
        hc_k3_viol_direct = None
        if d <= 3:
            hc_k3_viol_direct = direct_fourier_K3_check(sigma_hat, B_hat, n, d)
            assert abs(hc_k3_viol_direct - hc_k3_viol) < 1e-9

        passband_max = float(np.max(np.abs(sigma_hat[B_star_mask])))
        S_hist = {int(v): int(np.sum(S_int == v)) for v in np.unique(S_int)}

        print(
            f"[{name:24s}] M={M:4d} max(S)={int(S_int.max())} "
            f"passband_max={passband_max:.2e} "
            f"hc_real_viol={hc_real_viol:.4f} hc_k3_viol={hc_k3_viol:.4f}"
        )
        out.append({
            "name": name,
            "n": n,
            "d": d,
            "c": list(c),
            "N": N,
            "M": M,
            "max_S": int(S_int.max()),
            "S_value_histogram": S_hist,
            "passband_sigma_hat_max": passband_max,
            "hc_3wave_real_viol": hc_real_viol,
            "hc_3wave_k3_viol": hc_k3_viol,
            "hc_3wave_k3_viol_direct": hc_k3_viol_direct,
        })
    return out


def main():
    results = {
        "c5_witnesses": [],
        "c7_witnesses": [],
        "galois_hyperplanes": [],
    }
    print("=== C_5^d Witnesses ===")
    for name, n, d, pts in build_c5_witnesses():
        results["c5_witnesses"].append(analyze_witness(name, n, d, pts))

    print("\n=== C_7^d Witnesses ===")
    for name, n, d, pts in build_c7_witnesses():
        results["c7_witnesses"].append(analyze_witness(name, n, d, pts))

    print("\n=== Galois Hyperplane Hard-Core 3-Wave Violations ===")
    results["galois_hyperplanes"] = analyze_galois_hyperplanes()

    out_path = "/home/callard/shannon/research/04_specialized_attacks/boolean_3wave_attack/coupled_3wave/expA1_out.json"
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nWrote {out_path}")


if __name__ == "__main__":
    main()
