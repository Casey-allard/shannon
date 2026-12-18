import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
import math
import time
import numpy as np


THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C_LOV = (7.0 - THETA) / 2.0
LAM_1D = np.array([THETA + 2.0 * C_LOV * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
# Note: LAM_1D[0] == 7.0, LAM_1D[1]=LAM_1D[6]=5.61356, LAM_1D[2]=LAM_1D[5]=2.49828, LAM_1D[3]=LAM_1D[4]=0.0
LAM_1D[3] = 0.0
LAM_1D[4] = 0.0


def load_txt_points(path, d):
    pts = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            vals = [int(x) for x in line.split()]
            assert len(vals) == d, f"Expected dim {d}, got {len(vals)} in {path}"
            pts.append(tuple(vals))
    return pts


def verify_zero_edges(pts, d):
    arr = np.array(pts, dtype=np.int8)
    # Fast vectorized check for small M <= 4000
    n = arr.shape[0]
    for i in range(n - 1):
        diff = np.abs(arr[i + 1:] - arr[i])
        adj = (diff <= 1) | (diff == 6)
        if np.any(np.all(adj, axis=1)):
            raise AssertionError(f"Edge conflict at row {i}")


def analyze_witness(name, path, d):
    pts = load_txt_points(path, d)
    M = len(pts)
    verify_zero_edges(pts, d)

    shape = (7,) * d
    grid = np.zeros(shape, dtype=np.float64)
    idx_arr = np.array(pts, dtype=np.int32)
    grid[tuple(idx_arr.T)] = 1.0

    F = np.fft.fftn(grid)
    P = np.abs(F) ** 2  # Parseval sum = 7^d * M
    dc = P[(0,) * d]
    assert abs(dc - M * M) < 1e-6
    ac_tot = float(np.sum(P) - dc)

    # Axis slice min/max
    slice_minmax = []
    for ax in range(d):
        counts = np.bincount(idx_arr[:, ax], minlength=7)
        slice_minmax.append((int(counts.min()), int(counts.max())))

    # Construct tensor weights and masks over 7^d grid cleanly using outer products / broadcasting
    # 1. Hamming weight (number of nonzero coords) and count of +-3 coords, count of {1,2} coords
    hw = np.zeros(shape, dtype=np.int8)
    n3 = np.zeros(shape, dtype=np.int8)
    n1 = np.zeros(shape, dtype=np.int8)
    n2 = np.zeros(shape, dtype=np.int8)
    L_prod = np.ones(shape, dtype=np.float64)

    is_nz_1d = np.array([0, 1, 1, 1, 1, 1, 1], dtype=np.int8)
    is_3_1d = np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.int8)
    is_1_1d = np.array([0, 1, 0, 0, 0, 0, 1], dtype=np.int8)
    is_2_1d = np.array([0, 0, 1, 0, 0, 1, 0], dtype=np.int8)

    for ax in range(d):
        bshape = [7 if j == ax else 1 for j in range(d)]
        hw += is_nz_1d.reshape(bshape)
        n3 += is_3_1d.reshape(bshape)
        n1 += is_1_1d.reshape(bshape)
        n2 += is_2_1d.reshape(bshape)
        L_prod *= LAM_1D.reshape(bshape)

    nonzero = hw > 0
    in_012 = nonzero & (n3 == 0)
    in_03 = nonzero & ((n1 + n2) == 0)
    has_3 = nonzero & (n3 > 0)

    e_012 = float(np.sum(P[in_012]))
    e_03 = float(np.sum(P[in_03]))
    e_has3 = float(np.sum(P[has_3]))

    lov_contrib = (P * L_prod) / (7.0 ** d)
    lov_sum = float(np.sum(lov_contrib[nonzero]))
    lov_exact = (THETA ** d) * M - M * M
    residual = abs(lov_sum - lov_exact)
    assert residual < 1e-6, f"Residual too high on {name}: {residual}"

    # Breakdown of AC energy & Lovasz deficit by Hamming weight inside {0,1,2}^d \ 0
    hw_ac_pct = {}
    hw_lov_pct = {}
    for w in range(1, d + 1):
        m = in_012 & (hw == w)
        ew = float(np.sum(P[m]))
        lw = float(np.sum(lov_contrib[m]))
        hw_ac_pct[w] = 100.0 * ew / ac_tot
        hw_lov_pct[w] = 100.0 * lw / lov_exact if lov_exact > 0 else 0.0

    # Max AC amplitude condensation ratio |F(k)|/M
    P_ac = P.copy()
    P_ac[(0,) * d] = 0.0
    max_F_ratio = float(np.sqrt(np.max(P_ac)) / M)

    # Penalty multiplier W_012 = (7^{-d} sum w(xi)|F|^2) / E_012 = lov_exact / e_012
    # Wait: in normalized units per unit AC energy, lov_exact / E_012 is (theta^d M - M^2) / e_012,
    # whereas in unnormalized L_prod units, 7^d * lov_exact / e_012 is mean prod(theta*lambda_xi) in [2.498^d, 7^d]!
    mean_mult_012 = (7.0 ** d) * lov_exact / e_012 if e_012 > 0 else 0.0
    # Normalized per-coord effective multiplier (mean_mult_012)^(1/d) vs (theta*lam_2=2.49828 .. 7.0)
    eff_coord_mult = mean_mult_012 ** (1.0 / d) if mean_mult_012 > 0 else 0.0
    # Normalized spectral density ratio W_012_norm = lov_exact / e_012 (so (theta^d - M)/(7^d - M) = f_012 * W_012_norm)
    w_012_norm = lov_exact / e_012 if e_012 > 0 else 0.0

    # Top-5 mode types in sorted |xi|
    # Group by (n1, n2, n3) or exact sorted tuple for small d? Let's just get top single mode |F(k)|/M
    top_idx = np.unravel_index(np.argmax(P_ac), shape)
    top_mode = tuple(int(min(x, 7 - x)) for x in top_idx)

    # Check how many axes are broken (min_s < 0.5 * mean_s or sat bands)
    asym_ratios = [round(mn / mx, 3) if mx > 0 else 0.0 for mn, mx in slice_minmax]

    res = {
        "name": name,
        "d": d,
        "M": M,
        "rate": M ** (1.0 / d),
        "theta_d": THETA ** d,
        "lov_gap": lov_exact,
        "residual": residual,
        "pm3_AC_pct": 100.0 * e_has3 / ac_tot,
        "03_AC_pct": 100.0 * e_03 / ac_tot,
        "leak012_pct": 100.0 * e_012 / ac_tot,
        "bern_012_pct": 100.0 * (5.0 ** d - 1.0) / (7.0 ** d - 1.0),
        "w_012_norm": w_012_norm,
        "eff_coord_mult": eff_coord_mult,
        "hw_ac_pct": hw_ac_pct,
        "hw_lov_pct": hw_lov_pct,
        "max_F_ratio": max_F_ratio,
        "top_mode": top_mode,
        "slice_minmax": slice_minmax,
        "asym_ratios": asym_ratios,
    }
    return res


def main():
    t0 = time.perf_counter()
    targets = [
        ("d4_108", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt", 4),
        ("d5_367", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt", 5),
        ("d6_1109_Pow6", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt", 6),
        ("d6_1092_A2k1", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d6_k1_M1092.txt", 6),
        ("d6_1078_A2k2", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d6_k2_M1078.txt", 6),
        ("d6_1032_A2r2", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_r2_d6_A4_K4edges_s1_M1032.txt", 6),
        ("d6_965_A2S3wrC2", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_t1_d6_S3wrC2_s2_M965.txt", 6),
        ("d7_3686_k7", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt", 7),
        ("d7_3479_A2k2", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d7_k2_M3479.txt", 7),
        ("d7_3430_A2k3", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d7_k3_M3430.txt", 7),
        ("d7_3192_A2k1", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d7_k1_M3192.txt", 7),
        ("d7_3111_A2F21r2", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_r2_d7_F21_s0_deep_M3111.txt", 7),
        ("d7_3027_A2F21r1", "/home/callard/shannon/research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_t1_d7_F21_s0_neg_M3027.txt", 7),
    ]

    all_res = []
    for name, path, d in targets:
        r = analyze_witness(name, path, d)
        all_res.append(r)
        print(
            f"{name:16s} | d={d} M={r['M']:4d} rate={r['rate']:.5f} | "
            f"+-3={r['pm3_AC_pct']:6.2f}% { '{0,3}' }={r['03_AC_pct']:5.2f}% leak012={r['leak012_pct']:6.2f}% (Bern={r['bern_012_pct']:5.2f}%) | "
            f"effMult={r['eff_coord_mult']:.3f} | 1D+2D_AC={r['hw_ac_pct'][1]+r['hw_ac_pct'][2]:.4f}% "
            f"1D+2D_Lov={r['hw_lov_pct'][1]+r['hw_lov_pct'][2]:5.2f}% | maxF/M={r['max_F_ratio']:.3f} {r['top_mode']} | "
            f"asym={r['asym_ratios']}",
            flush=True,
        )

    out_path = "/home/callard/shannon/research/02_discovery_stages/stage12/plan_b_spectrum/round2_parseval_lovasz_audit.json"
    with open(out_path, "w") as f:
        json.dump(all_res, f, indent=2)
    print(f"\nCompleted in {time.perf_counter()-t0:.2f}s -> {out_path}")


if __name__ == "__main__":
    main()
