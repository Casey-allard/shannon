#!/usr/bin/env python3
"""
Probe 1C: Exact Boolean 3-Wave Stop-Band Self-Convolution & Pass-Band Injection
Analysis on C_5^{2,3}, C_7 x C_7^c, C_7^{2..7}, Galois Hyperplane Adversary,
and Random Sparse Sets.

Uses exact multidimensional radix-7 / radix-5 FFT on CPU.

Outputs: track1_ub/probe1c_out.json
"""

import json
import math
import time
from typing import Dict, List, Tuple

import numpy as np

from probe1a_umbrella_purity import load_txt_witness
from w323_gate_harness import SQRT5, VART_C7, VART_C7C

OUT_PATH = "/home/callard/shannon/research/04_specialized_attacks/asymptotic_dual_attack/track1_ub/probe1c_out.json"


def lovasz_1d_weights(graph_type: str) -> np.ndarray:
    """
    Return the 1D Lovasz dual Fourier weights w_hat(k) >= 0 for k in Z_n:
      - C_5:   w_hat(k) = 1 + cos(2pi k/5)/cos(pi/5), zero at k in {2, 3}.
      - C_7:   w_hat(k) = 1 + cos(2pi k/7)/cos(pi/7), zero at k in {3, 4}.
      - C_7^c: w_hat(k) = 7/vartheta(C_7^c) * delta_{k,0} + ...
               Specifically, G_{C_7^c} has nonzero Fourier modes ONLY at k in {0, 3, 4}!
               Wait: for C_7^c, the dual kernel w(x) vanishes on non-edges (dist +-1),
               so w_hat(k) is supported on {0, 3, 4}:
               w(0) = 1, and w_hat(0) = 7/vartheta(C_7^c) = vartheta(C_7),
               w_hat(3) = w_hat(4) = (7 - vartheta(C_7)) / 2.
    """
    if graph_type == "C_5":
        k = np.arange(5)
        w = 1.0 + np.cos(2.0 * np.pi * k / 5.0) / math.cos(math.pi / 5.0)
        w[np.abs(w) < 1e-13] = 0.0
        return w
    elif graph_type == "C_7":
        k = np.arange(7)
        w = 1.0 + np.cos(2.0 * np.pi * k / 7.0) / math.cos(math.pi / 7.0)
        w[np.abs(w) < 1e-13] = 0.0
        return w
    elif graph_type == "C_7^c":
        # Non-edges of C_7^c are dist +-1. Dual kernel W(x) has W(0)=1, W(+-1)=0, W_hat(k)>=0.
        # Optimal W_hat is supported on {0, 3, 4}:
        # W(0) = (1/7)(w0 + 2 w3) = 1, W(1) = (1/7)(w0 + 2 w3 cos(6pi/7)) = 0
        # => w0 = 7 * cos(pi/7) / (1 + cos(pi/7)) = vartheta(C_7) = 7 / vartheta(C_7^c)
        # => w3 = (7 - w0) / 2 = 7 / (2 * (1 + cos(pi/7)))
        w = np.zeros(7, dtype=np.float64)
        w0 = 7.0 / VART_C7C
        w3 = (7.0 - w0) / 2.0
        w[0] = w0
        w[3] = w3
        w[4] = w3
        return w
    else:
        raise ValueError(graph_type)


def analyze_boolean_3wave(
    pts: List[Tuple[int, ...]],
    factor_types: List[str],
    label: str,
    is_independent: bool = True,
) -> Dict:
    """
    Exact FFT Boolean 3-wave decomposition on Z_{n_1} x ... x Z_{n_d}.
    """
    d = len(factor_types)
    w1_list = [lovasz_1d_weights(ft) for ft in factor_types]
    shape = tuple(len(w) for w in w1_list)
    N = int(np.prod(shape))
    size = len(pts)

    # Indicator array f in {0, 1}^{shape}
    f = np.zeros(shape, dtype=np.float64)
    if size > 0:
        idx = tuple(np.array([p[j] for p in pts], dtype=np.int64) for j in range(d))
        f[idx] = 1.0

    # Build separable Lovasz dual Fourier weight q(k) = prod_j w1_j(k_j)
    q = w1_list[0].copy()
    for j in range(1, d):
        q = np.multiply.outer(q, w1_list[j])
    q0 = float(q[(0,) * d])

    # Masks
    dc_mask = np.zeros(shape, dtype=bool)
    dc_mask[(0,) * d] = True
    pass_mask = (q > 1e-12) & (~dc_mask)  # B \ {0}
    stop_mask = q <= 1e-12  # Z^c (zero-loss stop-band)

    # Exact FFT: f_hat(k) = sum_x f(x) exp(-2pi i k.x / n)
    f_hat = np.fft.fftn(f)

    # Verify Parseval & Boolean idempotence f^2 = f => f_hat == (1/N) (f_hat * f_hat)
    f_conv_f = np.fft.fftn(np.fft.ifftn(f_hat) ** 2)
    idem_err = float(np.max(np.abs(f_hat - f_conv_f)))
    assert idem_err < 1e-10, f"{label}: Boolean idempotence error {idem_err}"

    # Decompose f_hat = f_0 + f_Z + f_B
    f_Z = np.where(stop_mask, f_hat, 0.0)
    f_B = np.where(pass_mask, f_hat, 0.0)

    # Exact convolutions via spatial multiplication:
    # (1/N)(A * B) = fftn(ifftn(A) * ifftn(B))
    s_Z = np.fft.ifftn(f_Z)
    s_B = np.fft.ifftn(f_B)

    W_3wave_full = np.fft.fftn(s_Z * s_Z)
    C_cross_full = 2.0 * np.fft.fftn(s_Z * s_B)
    Q_BB_full = np.fft.fftn(s_B * s_B)

    # Restrict to penalized pass-band B \ {0}
    fB_p = f_B[pass_mask]
    W_p = W_3wave_full[pass_mask]
    C_p = C_cross_full[pass_mask]
    Q_p = Q_BB_full[pass_mask]
    q_p = q[pass_mask]

    # Verify exact 3-wave Boolean identity on B \ {0}:
    # (1 - 2|I|/N) f_B = W_3wave + C_cross + Q_BB
    lhs = (1.0 - 2.0 * size / N) * fB_p
    rhs = W_p + C_p + Q_p
    identity_3wave_err = float(np.max(np.abs(lhs - rhs))) if len(fB_p) > 0 else 0.0
    assert identity_3wave_err < 1e-10, f"{label}: 3-wave identity err {identity_3wave_err}"

    # Norms and ratios
    norm2_fB = float(np.sum(np.abs(fB_p) ** 2))
    norm2_fZ = float(np.sum(np.abs(f_Z[stop_mask]) ** 2))
    norm2_W = float(np.sum(np.abs(W_p) ** 2))
    norm2_C = float(np.sum(np.abs(C_p) ** 2))
    norm2_Q = float(np.sum(np.abs(Q_p) ** 2))
    norm2_WC = float(np.sum(np.abs(W_p + C_p) ** 2))

    # Lovasz-weighted norms: R_d(I) / q(0) = sum_{B\0} (q(k)/q(0)) |f_B(k)|^2 / |I|^2
    R_over_q0 = float(np.sum((q_p / q0) * (np.abs(fB_p) ** 2))) / (size ** 2)
    W_q_over_q0 = float(np.sum((q_p / q0) * (np.abs(W_p) ** 2))) / (size ** 2)
    C_q_over_q0 = float(np.sum((q_p / q0) * (np.abs(C_p) ** 2))) / (size ** 2)
    WC_q_over_q0 = float(np.sum((q_p / q0) * (np.abs(W_p + C_p) ** 2))) / (size ** 2)

    # Check Lovasz deficit identity for independent sets
    vart_prod = N / q0
    expected_R_over_q0 = vart_prod / size - 1.0
    if is_independent:
        assert abs(R_over_q0 - expected_R_over_q0) < 1e-10, (
            f"{label}: R/q0={R_over_q0} vs expected {expected_R_over_q0}"
        )

    # Additive energy E(I) / |I|^3 = (1 / (N * |I|^3)) * sum_k |f_hat(k)|^4
    add_energy_norm = float(np.sum(np.abs(f_hat) ** 4)) / (N * (size ** 3))

    # Cancellation ratios & cosine alignment between W_3wave and C_cross on B \ {0}
    eps = 1e-30
    if norm2_W > 1e-24:
        cancel_ratio_L2 = math.sqrt(norm2_WC / norm2_W)
        cross_over_W_L2 = math.sqrt(norm2_C / norm2_W)
        W_over_fB_L2 = math.sqrt(norm2_W / max(norm2_fB, eps))
        cos_W_C = float(np.real(np.vdot(W_p, C_p)) / (math.sqrt(norm2_W * max(norm2_C, eps))))
        cancel_ratio_q = math.sqrt(WC_q_over_q0 / max(W_q_over_q0, eps))
    else:
        cancel_ratio_L2 = 0.0
        cross_over_W_L2 = 0.0
        W_over_fB_L2 = 0.0
        cos_W_C = 0.0
        cancel_ratio_q = 0.0

    # Effective per-dimension deficit eta_eff = (1 + R_d/q0)^{1/d} - 1
    eta_eff = (1.0 + R_over_q0) ** (1.0 / d) - 1.0

    # Stop-band mass fraction: ||f_Z||_2^2 / (N|I| - |I|^2)
    non_dc_mass = N * size - size ** 2
    stop_frac = norm2_fZ / non_dc_mass if non_dc_mass > 0 else 0.0
    pass_frac = norm2_fB / non_dc_mass if non_dc_mass > 0 else 0.0

    return {
        "label": label,
        "d": d,
        "N": N,
        "size": size,
        "is_independent": is_independent,
        "vartheta_prod": vart_prod,
        "density_vs_vart": size / vart_prod,
        "R_d_over_q0": R_over_q0,
        "eta_eff_per_dim": eta_eff,
        "add_energy_over_I3": add_energy_norm,
        "stop_band_mass_frac": stop_frac,
        "pass_band_mass_frac": pass_frac,
        "L2_norms": {
            "f_B": math.sqrt(norm2_fB),
            "W_3wave": math.sqrt(norm2_W),
            "C_cross": math.sqrt(norm2_C),
            "Q_BB": math.sqrt(norm2_Q),
            "W_plus_C": math.sqrt(norm2_WC),
        },
        "cancellation": {
            "W_over_fB_L2": W_over_fB_L2,
            "C_over_W_L2": cross_over_W_L2,
            "W_plus_C_over_W_L2": cancel_ratio_L2,
            "cos_W_C": cos_W_C,
            "W_q_over_q0": W_q_over_q0,
            "C_q_over_q0": C_q_over_q0,
            "WC_q_over_q0": WC_q_over_q0,
            "W_q_over_R": W_q_over_q0 / max(R_over_q0, eps) if R_over_q0 > 1e-24 else 0.0,
            "cancel_ratio_q": cancel_ratio_q,
        },
        "verify": {
            "idempotence_err": idem_err,
            "identity_3wave_err": identity_3wave_err,
        },
    }


def make_galois_hyperplane(d: int) -> List[Tuple[int, ...]]:
    """
    Galois hyperplane adversary H = k^perp in Z_7^d with k = (1, 2, 3, 1, 2, 3, ...)[:d].
    Size = 7^{d-1}. For d >= 3, every nonzero multiple c*k has a coordinate in {3, 4},
    so H has ZERO pass-band Fourier mass (f_B == 0, W_3wave|_{B\0} == 0), yet H is NOT independent.
    """
    k_vec = np.array([(j % 3) + 1 for j in range(d)], dtype=np.int64)
    grid = np.indices((7,) * d).reshape(d, -1).T  # (7^d, d)
    dots = (grid @ k_vec) % 7
    pts = [tuple(int(x) for x in row) for row in grid[dots == 0]]
    return pts


def make_random_sparse_set(d: int, size: int, seed: int = 2026) -> List[Tuple[int, ...]]:
    rng = np.random.default_rng(seed + d)
    N = 7 ** d
    chosen = rng.choice(N, size=size, replace=False)
    pts = []
    for idx in chosen:
        coords = []
        v = int(idx)
        for _ in range(d):
            coords.append(v % 7)
            v //= 7
        pts.append(tuple(reversed(coords)))
    return pts


def main():
    t0 = time.time()
    print("=== Probe 1C: Exact Boolean 3-Wave Stop-Band Self-Convolution & Cancellation Audit ===")

    # Load certified witnesses
    w_c5_2 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    w_c5_3 = [(a, b, c) for (a, b) in w_c5_2 for c in (0, 2)]
    w_c7_c7c = [(x, x) for x in range(7)]
    w_c7_2 = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
    with open("/home/callard/shannon/research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json") as f:
        j3 = json.load(f)
    w_c7_3 = [tuple(coord) for h, coord in j3["vertices"] if h in (0, 1)]
    w_c7_4 = load_txt_witness("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt")
    w_c7_5 = load_txt_witness("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt")
    w_c7_6 = load_txt_witness("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt")
    w_c7_7 = load_txt_witness("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt")
    w_c7_7_chiral = load_txt_witness(
        "/home/callard/shannon/research/02_discovery_stages/stage23/cycle2/witness_wa_s23c2_w4_C7_7_Z7_multibasin_deep.txt"
    )

    cases = [
        ("C_5^2 (5)", w_c5_2, ["C_5", "C_5"], True),
        ("C_5^3 (10, prod)", w_c5_3, ["C_5", "C_5", "C_5"], True),
        ("C_7 x C_7^c (7)", w_c7_c7c, ["C_7", "C_7^c"], True),
        ("C_7^2 (10)", w_c7_2, ["C_7"] * 2, True),
        ("C_7^3 (33)", w_c7_3, ["C_7"] * 3, True),
        ("C_7^4 (108)", w_c7_4, ["C_7"] * 4, True),
        ("C_7^5 (367)", w_c7_5, ["C_7"] * 5, True),
        ("C_7^6 (1109)", w_c7_6, ["C_7"] * 6, True),
        ("C_7^7 (3686)", w_c7_7, ["C_7"] * 7, True),
        ("C_7^7/Z_7 chiral (3426)", w_c7_7_chiral, ["C_7"] * 7, True),
        ("Galois H_3 (49, non-ind)", make_galois_hyperplane(3), ["C_7"] * 3, False),
        ("Galois H_4 (343, non-ind)", make_galois_hyperplane(4), ["C_7"] * 4, False),
        ("Galois H_5 (2401, non-ind)", make_galois_hyperplane(5), ["C_7"] * 5, False),
        ("Random sparse d=3 (33)", make_random_sparse_set(3, 33), ["C_7"] * 3, False),
        ("Random sparse d=5 (367)", make_random_sparse_set(5, 367), ["C_7"] * 5, False),
        ("Random sparse d=6 (1109)", make_random_sparse_set(6, 1109), ["C_7"] * 6, False),
    ]

    results = []
    print(
        f"{'Set':<26} {'|I|':>5} {'R/q0':>8} {'eta_d':>7} {'E/|I|^3':>8} "
        f"{'W_q/q0':>8} {'|W|/|fB|':>8} {'|W+C|/|W|':>9} {'cos(W,C)':>9}"
    )
    for label, pts, ftypes, is_ind in cases:
        res = analyze_boolean_3wave(pts, ftypes, label, is_independent=is_ind)
        results.append(res)
        c = res["cancellation"]
        print(
            f"{label:<26} {res['size']:>5} {res['R_d_over_q0']:>8.4f} {res['eta_eff_per_dim']:>7.4f} "
            f"{res['add_energy_over_I3']:>8.4f} {c['W_q_over_q0']:>8.4f} "
            f"{c['W_over_fB_L2']:>8.4f} {c['W_plus_C_over_W_L2']:>9.4f} {c['cos_W_C']:>9.4f}"
        )

    out_data = {
        "results": results,
        "elapsed_s": round(time.time() - t0, 3),
    }
    with open(OUT_PATH, "w") as f:
        json.dump(out_data, f, indent=2)
    print(f"\nSaved {OUT_PATH} in {out_data['elapsed_s']}s")


if __name__ == "__main__":
    main()
