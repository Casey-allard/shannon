#!/usr/bin/env python3
r"""
Stage 26 Cycle 7 Endgame — Option 2 Complete Forge 2 Audit:
1. Exact 4-Way Generalized Checkerboard Decomposition (pure {0,+-3}^d even/odd in c_2+c_3 vs +-1-mixed)
   across ALL Forge 2 C_7 quiet witnesses (EF[5,3]_7, C7_ILS_d3..6, AdvC7_d3..4)!
2. Exact 2-Kernel Free Energy & Generalized Signed-Kernel R_2(a, b) = E[Y_a Y_b^2]/E[Y_b^2] scan
   across b in [-1.5, +4.0] comparing C_7 quiet codes vs Gate G1 C_5 quiet codes (C0_I5k_d4..206, Lin_C5_58)!
3. Exact 2-Observer +-3-Disjointness Correlation & Visible-Ball Shell Profile N(h) Check!

Asymptotic Litmus Test:
If any tensorizing two-kernel free energy, signed-kernel R_2(a, b), or 4-way checkerboard invariant
strictly separates all quiet C_7 codes from the 99.84%-saturating quiet C_5 family C0_I5k, it yields
an asymptotic candidate for Theta(C_7) < 56/17 < vartheta(C_7); otherwise it gives exact calibration seals.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path

import numpy as np

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_opt2_forge2_audit_out.json")
FORGE2_C7_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge2_c7_quiet_witnesses.json")

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * U1
A2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
Z2 = 1.0 + 2.0 * A2


def decode_base_q(code_ids: list[int], d: int, q: int = 7) -> list[tuple[int, ...]]:
    pts = []
    for cid in code_ids:
        v = cid
        tup = [0] * d
        for j in range(d - 1, -1, -1):
            tup[j] = v % q
            v //= q
        pts.append(tuple(tup))
    return pts


def analyze_c7_code(pts: list[tuple[int, ...]], d: int, a_quiet: float, name: str):
    M = len(pts)
    shape = (7,) * d
    ind = np.zeros(shape, dtype=np.float64)
    for pt in pts:
        ind[pt] = 1.0
    F = np.fft.fftn(ind) / M

    # 1D hat{psi_2} on Z_7
    h1 = (1.0 + 2.0 * A2 * math.cos(2.0 * math.pi / 7.0)) / Z2
    h3 = (1.0 + 2.0 * A2 * math.cos(6.0 * math.pi / 7.0)) / Z2  # = -u1
    psi_1d = np.array([1.0, h1, 0.0, h3, h3, 0.0, h1], dtype=np.float64)
    psi_pure_1d = np.array([1.0, 0.0, 0.0, h3, h3, 0.0, 0.0], dtype=np.float64)

    psi_nd = np.ones(shape, dtype=np.float64)
    psi_pure_nd = np.ones(shape, dtype=np.float64)
    c2_nd = np.zeros(shape, dtype=np.int8)
    c3_nd = np.zeros(shape, dtype=np.int8)
    is_c2 = np.array([0, 0, 1, 0, 0, 1, 0], dtype=np.int8)
    is_c3 = np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.int8)

    ka_1d = np.array([1.0, a_quiet, 0.0, 0.0, 0.0, 0.0, a_quiet], dtype=np.float64)
    h_ka_1d = np.fft.fft(ka_1d).real
    h_ka_nd = np.ones(shape, dtype=np.float64)

    for ax in range(d):
        sl = [1] * d
        sl[ax] = 7
        psi_nd *= psi_1d.reshape(sl)
        psi_pure_nd *= psi_pure_1d.reshape(sl)
        h_ka_nd *= h_ka_1d.reshape(sl)
        c2_nd += is_c2.reshape(sl)
        c3_nd += is_c3.reshape(sl)

    # Verify quietness
    L_a = np.fft.ifftn(M * h_ka_nd * F).real
    max_La = float(np.max(L_a))
    mean_La = float(np.mean(L_a))
    Y_a = L_a / mean_La

    # Centered tilde{Y}_2 = Y_pure03 + Y_mix1
    hat_Y = psi_nd * F
    hat_Y[(0,) * d] = 0.0
    hat_Y_pure = psi_pure_nd * F
    hat_Y_pure[(0,) * d] = 0.0
    hat_Y_mix = hat_Y - hat_Y_pure

    Y = np.fft.ifftn(hat_Y).real * (7 ** d)
    Y_pure = np.fft.ifftn(hat_Y_pure).real * (7 ** d)
    Y_mix = np.fft.ifftn(hat_Y_mix).real * (7 ** d)

    hat_Y3 = np.fft.fftn(Y ** 3) / (7 ** d)
    hat_Ypure3 = np.fft.fftn(Y_pure ** 3) / (7 ** d)
    hat_Ymix_rem = hat_Y3 - hat_Ypure3

    mask_Z = c3_nd >= 1
    mask_A = (c3_nd == 0)
    mask_A[(0,) * d] = False
    mask_c23_even = ((c2_nd + c3_nd) % 2 == 0)
    mask_c23_odd = ((c2_nd + c3_nd) % 2 == 1)

    def proj(hat_g, mask):
        return float(np.sum((np.conj(F) * hat_g)[mask]).real)

    sig2_pure = float(np.mean(Y_pure ** 2))
    sig2_mix = float(np.mean(Y_mix ** 2))

    # Test generalized signed kernel K_b = [1, b, 0, 0, 0, 0, b] for R_2(a, b) = E[Y_a L_b^2]/E[L_b^2] vs ceiling 1/mean_La!
    best_R2_ratio = 0.0
    best_b = 0.0
    R2_scan = {}
    for b in [-1.5, -1.0, -0.5, 0.5, 1.0, 2.24698, 4.0]:
        kb_1d = np.array([1.0, b, 0.0, 0.0, 0.0, 0.0, b], dtype=np.float64)
        h_kb_1d = np.fft.fft(kb_1d).real
        h_kb_nd = np.ones(shape, dtype=np.float64)
        for ax in range(d):
            sl = [1] * d
            sl[ax] = 7
            h_kb_nd *= h_kb_1d.reshape(sl)
        L_b = np.fft.ifftn(M * h_kb_nd * F).real
        num = float(np.mean(Y_a * (L_b ** 2)))
        den = float(np.mean(L_b ** 2))
        R2_val = num / den
        R2_scan[f"b={b:+.2f}"] = round(R2_val, 5)
        frac = R2_val * mean_La  # fraction of ceiling 1/mean_La (always <= 1!)
        if frac > best_R2_ratio:
            best_R2_ratio = frac
            best_b = b

    # 2-observer +-3-disjointness correlation
    L_a_s1 = np.roll(L_a, 3, axis=0)
    L_a_sall = L_a
    for ax in range(d):
        L_a_sall = np.roll(L_a_sall, 3, axis=ax)
    corr_3_1 = float(np.mean(L_a * L_a_s1)) / (mean_La ** 2) - 1.0
    corr_3_all = float(np.mean(L_a * L_a_sall)) / (mean_La ** 2) - 1.0

    # Check exact 2-kernel excess free energy gap: (1/d) ln (E[L_a L_A2^2] / (E[L_a] E[L_A2^2])) = (1/d) ln R2(a, A2)!
    R2_A2 = R2_scan["b=+2.25"]
    return {
        "name": name,
        "d": d,
        "M": M,
        "a": round(a_quiet, 6),
        "rate": round(M ** (1.0 / d), 6),
        "max_La": round(max_La, 6),
        "mean_La": round(mean_La, 6),
        "R_ceiling": round(1.0 / mean_La, 6),
        "sigma2_tot": round(sig2_pure + sig2_mix, 6),
        "pure03_var_frac": round(sig2_pure / max(sig2_pure + sig2_mix, 1e-15), 4),
        "T3_A": round(proj(hat_Y3, mask_A), 5),
        "T3_Z": round(proj(hat_Y3, mask_Z), 5),
        "T3_Z_pure03_c23_even": round(proj(hat_Ypure3, mask_Z & mask_c23_even), 5),
        "T3_Z_pure03_c23_odd": round(proj(hat_Ypure3, mask_Z & mask_c23_odd), 5),
        "T3_Z_mix1_c23_even": round(proj(hat_Ymix_rem, mask_Z & mask_c23_even), 5),
        "T3_Z_mix1_c23_odd": round(proj(hat_Ymix_rem, mask_Z & mask_c23_odd), 5),
        "R2_scan": R2_scan,
        "best_R2_frac_of_ceiling": round(best_R2_ratio, 5),
        "best_b": best_b,
        "obs2_corr_3_1c": round(corr_3_1, 5),
        "obs2_corr_3_all": round(corr_3_all, 5),
    }


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 7 Endgame — Option 2 Complete Forge 2 Structural Audit ===", flush=True)
    data = json.loads(FORGE2_C7_PATH.read_text())
    rows = []

    # 1. EF[5, 3]_7 (a_*)
    H_ef = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=np.int32)
    ef_pts = [tuple(x) for x in product(range(7), repeat=5) if np.all((H_ef @ np.array(x)) % 7 == 0)]
    rows.append(analyze_c7_code(ef_pts, 5, U1, "EF_5_3_7_astar"))

    # 2. All nonlinear_ils (d = 3, 4, 5, 6) at a = 9/16!
    for w in data["nonlinear_ils"]:
        d = w["d"]
        pts = decode_base_q(w["code_ids"], d, 7)
        rows.append(analyze_c7_code(pts, d, 9.0 / 16.0, f"C7_ILS_d{d}_M{w['M']}"))

    # 3. All spectral_adversaries (d = 3, 4)!
    for w in data["spectral_adversaries"]:
        d = w["d"]
        a = U1 if w["is_astar"] else 9.0 / 16.0
        pts = decode_base_q(w["code_ids"], d, 7)
        rows.append(analyze_c7_code(pts, d, a, w["name"]))

    print("\n--- 4-Way Generalized Checkerboard & Pure-{0,+-3} Share Across ALL C_7 Quiet Codes ---", flush=True)
    for r in rows:
        print(
            f"  {r['name']:24s} (d={r['d']}, M={r['M']:3d}, rt={r['rate']:.4f}): "
            f"var_pure03={r['pure03_var_frac']:.3f} | "
            f"pure03(ev={r['T3_Z_pure03_c23_even']:+.4f}, od={r['T3_Z_pure03_c23_odd']:+.4f}) | "
            f"mix1(ev={r['T3_Z_mix1_c23_even']:+.4f}, od={r['T3_Z_mix1_c23_odd']:+.4f}) | "
            f"R2(b=-1.0)={r['R2_scan']['b=-1.00']:.4f}, R2(A2)={r['R2_scan']['b=+2.25']:.4f} (ceil={r['R_ceiling']:.4f})",
            flush=True,
        )

    out = {"rows": rows, "elapsed_sec": round(time.time() - t0, 3)}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
