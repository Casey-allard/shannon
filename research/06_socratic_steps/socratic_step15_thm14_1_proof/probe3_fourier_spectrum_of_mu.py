r"""Step 15 — Probe 3: Full Fourier Spectrum of Optimal mu* (Core vs NonCore n3-shells)
and Direct Side-by-Side Comparison of Weak (E_neg ~ 1.05) vs Strong (E_neg ~ 1.45-1.66) Codes.
"""

from __future__ import annotations

import json
import math
import sys
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)

TRACK1_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
sys.path.insert(0, str(TRACK1_DIR))
from exp1_attack1a_l2l4_tiling_xray import build_soft_tile_and_core, gf7_rank_and_rref


def inspect_mu_spectrum(label: str, M: np.ndarray) -> None:
    data = build_soft_tile_and_core(M)
    r = data["r"]
    N = data["N"]
    F0r = F0**r
    coords = data["coords"]
    pows = data["pows"]
    Z_mask = data["Z_mask"]
    core_idx = data["core_idx"]
    core_w = data["core_w"]

    neg_idx = ((-coords) % Q) @ pows
    pos_z = np.array([i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])], dtype=np.int64)
    pos_cm = np.array([int(idx) < int(neg_idx[int(idx)]) for idx in core_idx], dtype=bool)
    pos_ci = core_idx[pos_cm]
    pos_cw = core_w[pos_cm]
    cos_tab = np.cos(2.0 * math.pi * np.arange(Q) / Q)
    C_cz = 2.0 * cos_tab[(coords[pos_ci] @ coords[pos_z].T) % Q]
    w2 = 2.0 * pos_cw

    def huber_obj_grad(g: np.ndarray):
        u = 1.0 + C_cz @ g
        phi = np.where(u <= 1.0, u * u, 2.0 * u - 1.0)
        dphi = np.where(u <= 1.0, 2.0 * u, 2.0)
        return float(np.sum(w2 * phi)), C_cz.T @ (w2 * dphi)

    opt = minimize(
        huber_obj_grad,
        np.full(len(pos_z), F0r / float(N)),
        jac=True,
        method="L-BFGS-B",
        bounds=[(0.0, None)] * len(pos_z),
        options={"maxiter": 2500, "ftol": 1e-15, "gtol": 1e-13},
    )
    V = (F0r - 1.0) - float(opt.fun)
    E_neg = (F0r - 1.0) / V
    mu_pos = opt.x / float(2.0 * np.sum(opt.x))

    # Full r-D FFT of mu* to get hat_mu*(xi) on ALL 7^r frequencies (Core + NonCore!)
    mu_full = np.zeros(N, dtype=np.float64)
    mu_full[pos_z] = mu_pos
    mu_full[neg_idx[pos_z]] = mu_pos
    hat_all = np.fft.fftn(mu_full.reshape((Q,) * r)).real.ravel()

    # Compute n3(xi) for all 7^r dual vectors (coords, coords @ M)
    V_2r = np.hstack([coords, (coords @ M) % Q])
    n3 = np.sum((V_2r == 3) | (V_2r == 4), axis=1)
    l2_tot = float(np.sum(hat_all * hat_all))
    l2_core = float(np.sum(hat_all[core_idx] ** 2))
    l4_tot = float(np.sum(hat_all**4))
    add_energy = l4_tot / float(N)  # sum_{z1+z2=z3+z4} mu(z1)mu(z2)mu(z3)mu(z4)

    # Breakdown of hat_all^2 by n3 shell (n3 = 0..4)
    shells = {}
    for k in range(min(5, 2 * r + 1)):
        m = (n3 == k) & (np.arange(N) != 0)
        shells[k] = float(np.sum(hat_all[m] ** 2))

    # Check exact dual weight distribution (min weight, w3, w4, w5) of V_S!
    hwt = np.sum(V_2r != 0, axis=1)
    d_min_V = int(np.min(hwt[1:]))
    n_dmin = int(np.sum(hwt[1:] == d_min_V))
    # Also check unweighted Core size and max |hat_mu| on Core vs NonCore
    max_core = float(np.max(np.abs(hat_all[core_idx])))
    noncore_mask = (n3 > 0)
    max_noncore = float(np.max(np.abs(hat_all[noncore_mask])))

    # Check 3-way correlation: is Z(S) mostly close to 0 or far, and what is sum_{z in Z} f0_2(z) where f0_2 = f0 * f0?
    f0 = data["f0"]
    f0_sq_conv = np.fft.ifftn((np.fft.fftn(f0.reshape((Q,) * r)).real ** 2)).real.ravel()
    mean_f02_on_mu = float(N * np.sum(mu_full * f0_sq_conv))
    mean_f02_on_Z = float(N * np.mean(f0_sq_conv[Z_mask]))

    print(
        f"  {label:18s} r={r} |Z|={int(np.sum(Z_mask)):5d} E_neg={E_neg:.4f} | d_V={d_min_V}({n_dmin:3d}) | "
        f"L2_tot={l2_tot:6.1f} (Core={l2_core:5.2f} [{100*l2_core/l2_tot:4.1f}%], "
        f"n3=1:{shells.get(1,0):5.1f} n3=2:{shells.get(2,0):5.1f} n3=3:{shells.get(3,0):5.1f}) | "
        f"max|hat|[C/NC]=[{max_core:.3f}/{max_noncore:.3f}] N*<mu,f0*f0>={mean_f02_on_mu:.4f} (Z:{mean_f02_on_Z:.4f})"
    )


def main():
    print("=== STEP 15 PROBE 3: FULL FOURIER SPECTRUM OF OPTIMAL mu* (CORE VS NONCORE) ===")
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    M_H5_2 = np.kron(np.eye(2, dtype=np.int64), M_H5)
    M_adv_r4 = np.array([[1, 1, 5, 3], [6, 2, 2, 5], [5, 2, 5, 2], [1, 6, 4, 1]], dtype=np.int64)

    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41_fmax6_census_out.json") as f:
        j41 = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp43_3block_fusion_out.json") as f:
        j43 = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41d_th219_climb_out.json") as f:
        j41d = json.load(f)
    b3_map = {x["label"]: x["B3_cols"] for x in j43["instances"]}

    def cut_M(H: np.ndarray, I3: list[int]) -> np.ndarray:
        n = H.shape[1]
        S = [c for c in range(n) if c not in set(I3)]
        rk, pivs, rref = gf7_rank_and_rref(H[:, S])
        assert rk == H.shape[0]
        other = [j for j in range(len(S)) if j not in set(pivs)]
        return (rref[:, other]) % Q

    def negacyc(row: list[int]) -> np.ndarray:
        r = len(row)
        M = np.zeros((r, r), dtype=np.int64)
        cur = np.array(row, dtype=np.int64) % Q
        for i in range(r):
            M[i] = cur
            nxt = np.empty(r, dtype=np.int64)
            nxt[0] = (-cur[-1]) % Q
            nxt[1:] = cur[:-1]
            cur = nxt
        return M

    M_s41 = np.array(j41["S41_11_r4_audit"]["M"], dtype=np.int64) % Q
    H_s41 = np.hstack([np.eye(4, dtype=np.int64), M_s41, np.array(b3_map["S41_11_Opus_r4"], dtype=np.int64).T]) % Q
    M_s41_edm = cut_M(H_s41, [2, 6])
    M_y5 = negacyc([3, 6, 6, 0, 6])
    M_y6 = negacyc([3, 6, 6, 0, 6, 0])
    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    M_th219_orig = np.array(c219["M"], dtype=np.int64) % Q
    H_th219 = np.hstack([np.eye(6, dtype=np.int64), M_th219_orig, np.array(b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"], dtype=np.int64).T]) % Q
    M_th219_edm = cut_M(H_th219, [0, 3, 10])

    for lab, M in [
        ("M_H5_r2", M_H5),
        ("M_H5_x2_r4", M_H5_2),
        ("M_adv_r4", M_adv_r4),
        ("S41_11_ORIG_r4", M_s41),
        ("S41_11_Edm26_r4", M_s41_edm),
        ("Y5_neg_r5", M_y5),
        ("Y6_neg_r6", M_y6),
        ("th_219_ORIG_r6", M_th219_orig),
        ("th_219_Edm0310_r6", M_th219_edm),
    ]:
        inspect_mu_spectrum(lab, M)


if __name__ == "__main__":
    main()
