r"""Step 15 — Probe 2: Variable Cut Size m = n - k (k = 1, 2, ..., m3) on 3-Block Edge-Free Codes!
Tests what happens to |Z(S)|, |Core(V_S)|, R_2(V_S), E_sgn(S), E_full+(S), E_neg(S), and
the exact per-dropped-column contraction rate (UB / (1 + Sigma_Core))^(1/k) as k varies from 1 to m3!
"""

from __future__ import annotations

import json
import math
import sys
import time
from itertools import combinations, product
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)
U1 = (1.0 + 2.0 * BETA0 * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * BETA0)
U2 = (1.0 + 2.0 * BETA0 * math.cos(4.0 * math.pi / 7.0)) / (1.0 + 2.0 * BETA0)
MU_HAT = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=np.float64)

TRACK1_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof")
sys.path.insert(0, str(TRACK1_DIR))
from exp1_attack1a_l2l4_tiling_xray import gf7_rank_and_rref


def analyze_general_cut(H_S: np.ndarray) -> dict:
    """Exact Core-only analysis of an arbitrary full-rank r x m edge-free parity-check matrix H_S."""
    r, m = H_S.shape
    N = Q**r
    L_ceil = (float(Q) ** r) / (VBAR7**m)  # Exact 1 + Sigma_Core(V_S) for ANY edge-free H_S!

    coords = np.array(list(product(range(Q), repeat=r)), dtype=np.int64)
    pows = (Q ** np.arange(r - 1, -1, -1, dtype=np.int64))

    # V_S = coords @ H_S (mod 7), shape (7^r, m)
    V_S = (coords @ H_S) % Q
    # Core: zero +-3 entries, nonzero index
    ok = np.all((V_S != 3) & (V_S != 4), axis=1)
    ok[0] = False
    core_idx = np.where(ok)[0]
    core_w = np.prod(MU_HAT[V_S[core_idx]], axis=1)

    sum_core = float(np.sum(core_w))
    assert abs((1.0 + sum_core) - L_ceil) / L_ceil < 1e-10, f"Core-Sum mismatch: {1+sum_core} vs {L_ceil}"
    R2 = float(np.sum(core_w * core_w))

    # Exact soft tile f0 via r-D IFFT
    w_fft = np.zeros(N, dtype=np.float64)
    w_fft[0] = 1.0
    w_fft[core_idx] = core_w
    f0 = np.fft.ifftn(w_fft.reshape((Q,) * r)).real.ravel()
    assert np.min(f0) > -1e-11, f"f0 negative: {np.min(f0)}"
    Z_mask = f0 < 1e-11 / N
    nZ = int(np.sum(Z_mask))
    nCore = len(core_idx)

    if nZ == 0:
        return {
            "r": r,
            "m": m,
            "L_ceil": L_ceil,
            "nZ": 0,
            "nCore": nCore,
            "R2": R2,
            "E_neg": float("inf"),
            "E_sgn": float("inf"),
            "ub_cs": 1.0,
            "ub_dir": 1.0,
            "ratio_cs": 1.0 / L_ceil,
            "ratio_dir": 1.0 / L_ceil,
        }

    neg_idx = ((-coords) % Q) @ pows
    pos_z = np.array([i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])], dtype=np.int64)
    pos_cm = np.array([int(idx) < int(neg_idx[int(idx)]) for idx in core_idx], dtype=bool)
    pos_ci = core_idx[pos_cm]
    pos_cw = core_w[pos_cm]
    n_z = len(pos_z)

    cos_tab = np.cos(2.0 * math.pi * np.arange(Q) / Q)
    C_cz = 2.0 * cos_tab[(coords[pos_ci] @ coords[pos_z].T) % Q]
    w2 = 2.0 * pos_cw

    # 1. Huber-L2 (Theorem 14.1)
    def huber_obj_grad(g: np.ndarray):
        u = 1.0 + C_cz @ g
        phi = np.where(u <= 1.0, u * u, 2.0 * u - 1.0)
        dphi = np.where(u <= 1.0, 2.0 * u, 2.0)
        return float(np.sum(w2 * phi)), C_cz.T @ (w2 * dphi)

    g0 = np.full(n_z, L_ceil / float(N))
    opt = minimize(
        huber_obj_grad,
        g0,
        jac=True,
        method="L-BFGS-B",
        bounds=[(0.0, None)] * n_z,
        options={"maxiter": 2500, "ftol": 1e-15, "gtol": 1e-13},
    )
    V_huber = (L_ceil - 1.0) - float(opt.fun)
    E_neg = (L_ceil - 1.0) / max(V_huber, 1e-15)
    u_opt = 1.0 + C_cz @ opt.x
    y_pos = pos_cw * np.maximum(0.0, 1.0 - u_opt)
    eps = max(0.0, float(np.max(1.0 + C_cz.T @ y_pos)))
    y_cert = y_pos / max(1.0 - eps, 1e-12)
    ub_dir = 1.0 + float(np.sum(2.0 * y_cert))
    V_cert = float(np.sum(2.0 * (y_cert * y_cert) / pos_cw))
    ub_cs = 1.0 + math.sqrt((L_ceil - 1.0) * V_cert)

    # 2. Signed linear algebra E_sgn (when n_z <= 1500)
    if n_z <= 1500:
        B_mat = np.sqrt(w2)[:, None] * C_cz
        G_gram = B_mat.T @ B_mat
        rhs = np.full(n_z, 2.0)
        eigvals, eigvecs = np.linalg.eigh(G_gram)
        tol = max(1e-12 * float(eigvals[-1]), 1e-13)
        inv_ev = np.where(eigvals > tol, 1.0 / eigvals, 0.0)
        g_lin = eigvecs @ (inv_ev * (eigvecs.T @ rhs))
        res_lin = float(np.linalg.norm(G_gram @ g_lin - rhs) / np.linalg.norm(rhs))
        if res_lin < 1e-7:
            M_lin = float(2.0 * np.sum(g_lin))
            E_sgn = (L_ceil - 1.0) / M_lin
        else:
            E_sgn = float("nan")
        lin_rk = int(np.sum(eigvals > tol))
    else:
        E_sgn = float("nan")
        lin_rk = -1

    return {
        "r": r,
        "m": m,
        "L_ceil": L_ceil,
        "nZ": nZ,
        "nCore": nCore,
        "lin_rk": lin_rk,
        "R2": R2,
        "E_neg": E_neg,
        "E_sgn": E_sgn,
        "ub_cs": ub_cs,
        "ub_dir": ub_dir,
        "ratio_cs": ub_cs / L_ceil,
        "ratio_dir": ub_dir / L_ceil,
    }


def main():
    print("=== STEP 15 PROBE 2: VARIABLE CUT SIZE m = n - k (k = 0, 1, 2, ..., m3) ===", flush=True)
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    H5 = np.hstack([np.eye(2, dtype=np.int64), M_H5, np.array([[3], [1]], dtype=np.int64)]) % Q
    H_h5x2 = np.block([[H5, np.zeros((2, 5), dtype=np.int64)], [np.zeros((2, 5), dtype=np.int64), H5]]) % Q
    H_h5x3 = np.zeros((6, 15), dtype=np.int64)
    for k in range(3):
        H_h5x3[2 * k : 2 * k + 2, 5 * k : 5 * k + 5] = H5

    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41_fmax6_census_out.json") as f:
        j41 = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp43_3block_fusion_out.json") as f:
        j43 = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41d_th219_climb_out.json") as f:
        j41d = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41b_fmax6_ascent_out.json") as f:
        j41b = json.load(f)
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step12_triad/track_b/exp5_fast_adversarial_r4_r6_and_bridges_out.json") as f:
        j_exp5 = json.load(f)
    b3_map = {x["label"]: x["B3_cols"] for x in j43["instances"]}

    M_opus = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64) % Q
    H_opus = np.hstack([np.eye(4, dtype=np.int64), M_opus, np.array(b3_map["S41_11_Opus_r4"], dtype=np.int64).T]) % Q
    H_exp5_r4 = np.array(j_exp5["r4_minimax_champ"]["H"], dtype=np.int64) % Q
    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    H_219 = np.hstack([np.eye(6, dtype=np.int64), np.array(c219["M"], dtype=np.int64), np.array(b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"], dtype=np.int64).T]) % Q
    bmap = {c["label"]: c for c in j41b["certified_r6_champions"]}
    H_c2 = np.hstack([np.eye(6, dtype=np.int64), np.array(bmap["trkC2_187"]["M"], dtype=np.int64), np.array(b3_map["WP41B_trkC2_187_r6"], dtype=np.int64).T]) % Q
    H_exp5_r6 = np.array(j_exp5["r6_minimax_champ"]["best_H"], dtype=np.int64) % Q

    all_out = {}
    for lab, H in [
        ("H5_x2_r4_n10", H_h5x2),
        ("S41_11_r4_n10", H_opus),
        ("exp5_r4_n10", H_exp5_r4),
        ("H5_x3_r6_n15", H_h5x3),
        ("th_219_r6_n15", H_219),
        ("trkC2_187_r6_n15", H_c2),
        ("exp5_r6_n15", H_exp5_r6),
    ]:
        r, n = H.shape
        m3 = n - 2 * r
        print(f"\n--- {lab} (r={r}, n={n}, m3={m3}, th7^n/|W|={TH7**n / (Q**(n-r)):.4f}) ---", flush=True)
        lab_res = {}
        for k in range(0, m3 + 1):
            m = n - k
            # Sample all k-subsets if <= 15, else pick up to 8 representative cuts (incl. best-R2 cuts)
            all_k = list(combinations(range(n), k))
            if len(all_k) <= 15:
                picks = all_k
            else:
                # Pick 10 evenly spaced + last k cols
                step = max(1, len(all_k) // 8)
                picks = all_k[::step][:8]
                if tuple(range(n - k, n)) not in picks:
                    picks.append(tuple(range(n - k, n)))
            rows = []
            for I_k in picks:
                S = [c for c in range(n) if c not in set(I_k)]
                H_S = H[:, S]
                if gf7_rank_and_rref(H_S)[0] < r:
                    continue
                res = analyze_general_cut(H_S)
                res["I_k"] = list(I_k)
                rows.append(res)
            if not rows:
                continue
            rows.sort(key=lambda x: x["ratio_cs"])
            best = rows[0]
            worst = rows[-1]
            # Per-dropped-col root (ratio)^(1/k) and equivalent ambient rate th7 * (ratio)^(1/n)!
            rk_cs = best["ratio_cs"] ** (1.0 / k) if k > 0 else 1.0
            rk_dir = best["ratio_dir"] ** (1.0 / k) if k > 0 else 1.0
            print(
                f"  k={k} (m={m:2d}, L={best['L_ceil']:6.3f}, tested {len(rows):2d}): "
                f"best I={str(best['I_k']):12s} |Z|={best['nZ']:5d} |C|={best['nCore']:4d} R2={best['R2']:.3f} | "
                f"E_neg={best['E_neg']:6.3f} E_sgn={best['E_sgn']:6.3f} | "
                f"CS/L={best['ratio_cs']:.4f} (k-rt={rk_cs:.4f}) Dir/L={best['ratio_dir']:.4f} (k-rt={rk_dir:.4f}) | "
                f"worst CS/L={worst['ratio_cs']:.4f} (|Z|={worst['nZ']})",
                flush=True,
            )
            lab_res[str(k)] = {"best": best, "worst": worst}
        all_out[lab] = lab_res

    with open(OUT_DIR / "probe2_variable_k_out.json", "w") as f:
        json.dump(all_out, f, indent=2)


if __name__ == "__main__":
    main()
