r"""Step 15 — Probe 7:
  1. Adversarial u-sweep across ALL 4 B_bad vectors v in {(1,3),(1,4),(1,5),(1,6)}^3 on r=6 DenseV
     shears M = M_H5^{oplus 3} + u v^T (measuring worst-case E_neg, HubCS, HubDir).
  2. Exact Block-Tensor SVD X-Ray of y*(x_1, x_2) on r=4 DenseV shears M = M_H5^{oplus 2} + u v^T
     (checking whether y* on each layer gamma = x.u is low-rank / tensor-product across blocks!).
  3. Exact r=8 (5.76M-vertex!) Unitary 8D-FFT ADMM evaluation of Theorem 14.1 on raw (un-Edmondsed)
     DenseV shears M = M_H5^{oplus 4} + u [1,3,1,3,1,3,1,3]^T!
"""

from __future__ import annotations

import json
import math
import sys
import time
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)
U1 = (1.0 + 2.0 * BETA0 * math.cos(2.0 * math.pi / 7.0)) / VBAR7
U2 = (1.0 + 2.0 * BETA0 * math.cos(4.0 * math.pi / 7.0)) / VBAR7
MU_HAT = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=np.float64)

TRACK1_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof")
sys.path.insert(0, str(TRACK1_DIR))
from exp1_attack1a_l2l4_tiling_xray import build_soft_tile_and_core, gf7_rank_and_rref
from exp5b_thm14_1_r5_r6_r8 import build_core_and_holes, fft_admm_huber_l2


def is_ef(M: np.ndarray) -> bool:
    r = M.shape[0]
    B = np.array(list(product([-1, 0, 1], repeat=r)), dtype=np.int64)
    B = B[np.any(B != 0, axis=1)]
    A = (-B @ M.T) % Q
    return not bool(np.any(np.all((A == 0) | (A == 1) | (A == 6), axis=1)))


def solve_huber_exact(M: np.ndarray):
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
        u_v = 1.0 + C_cz @ g
        phi = np.where(u_v <= 1.0, u_v * u_v, 2.0 * u_v - 1.0)
        dphi = np.where(u_v <= 1.0, 2.0 * u_v, 2.0)
        return float(np.sum(w2 * phi)), C_cz.T @ (w2 * dphi)

    opt = minimize(
        huber_obj_grad,
        np.full(len(pos_z), F0r / float(N)),
        jac=True,
        method="L-BFGS-B",
        bounds=[(0.0, None)] * len(pos_z),
        options={"maxiter": 2000, "ftol": 1e-15, "gtol": 1e-12},
    )
    V = (F0r - 1.0) - float(opt.fun)
    E_neg = (F0r - 1.0) / V
    u_opt = 1.0 + C_cz @ opt.x
    y_pos = pos_cw * np.maximum(0.0, 1.0 - u_opt)
    eps = max(0.0, float(np.max(1.0 + C_cz.T @ y_pos)))
    y_cert = y_pos / max(1.0 - eps, 1e-12)
    dir_F = (1.0 + float(np.sum(2.0 * y_cert))) / F0r
    cs_F = (1.0 + math.sqrt((F0r - 1.0) * V)) / F0r
    return data, pos_ci, pos_cw, y_cert, E_neg, cs_F, dir_F


def part1_block_svd_xray_r4():
    print("=== 1. BLOCK-TENSOR SVD X-RAY OF y*(x1, x2) ON r=4 DenseV SHEARS ===", flush=True)
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    M0 = np.kron(np.eye(2, dtype=np.int64), M_H5) % Q
    v = np.array([1, 3, 1, 3], dtype=np.int64)
    # Test M0 itself (control) + 3 dense shears
    u_list = [
        ("M0_unperturbed", np.array([0, 0, 0, 0], dtype=np.int64)),
        ("u=[3,5,3,5]", np.array([3, 5, 3, 5], dtype=np.int64)),
        ("u=[2,3,1,1]", np.array([2, 3, 1, 1], dtype=np.int64)),
        ("u=[3,6,4,1]", np.array([3, 6, 4, 1], dtype=np.int64)),
    ]
    for lab, u in u_list:
        M = (M0 + np.outer(u, v)) % Q
        assert is_ef(M)
        data, pos_ci, pos_cw, y_cert, E_neg, cs_F, dir_F = solve_huber_exact(M)
        coords = data["coords"]
        pows = data["pows"]
        neg_idx = ((-coords) % Q) @ pows
        y_full = np.zeros(49 * 49, dtype=np.float64)
        y_full[0] = 1.0
        y_full[pos_ci] = y_cert
        y_full[neg_idx[pos_ci]] = y_cert
        w_full = np.zeros(49 * 49, dtype=np.float64)
        w_full[0] = 1.0
        w_full[pos_ci] = pos_cw
        w_full[neg_idx[pos_ci]] = pos_cw

        # Reshape into (49, 49) across blocks (x1, x2)!
        Y_mat = y_full.reshape(49, 49)
        W_mat = w_full.reshape(49, 49)
        sv_Y = np.linalg.svd(Y_mat, compute_uv=False)
        sv_W = np.linalg.svd(W_mat, compute_uv=False)
        e1_Y = sv_Y[0] ** 2 / np.sum(sv_Y**2)
        e2_Y = np.sum(sv_Y[:2] ** 2) / np.sum(sv_Y**2)
        e4_Y = np.sum(sv_Y[:4] ** 2) / np.sum(sv_Y**2)
        e7_Y = np.sum(sv_Y[:7] ** 2) / np.sum(sv_Y**2)
        e7_W = np.sum(sv_W[:7] ** 2) / np.sum(sv_W**2)
        print(
            f"  {lab:16s}: E_neg={E_neg:.4f} | Y_mat top-7 sv={np.round(sv_Y[:7], 3)} | "
            f"energy(Y)[rk1/2/4/7]=[{100*e1_Y:.1f}/{100*e2_Y:.1f}/{100*e4_Y:.1f}/{100*e7_Y:.1f}%] "
            f"(vs W_mat rk7={100*e7_W:.1f}%)",
            flush=True,
        )
        # Also check SVD of psi*(z1, z2) in PRIMAL space!
        psi_mat = np.fft.ifftn(y_full.reshape(7, 7, 7, 7)).real.reshape(49, 49)
        sv_psi = np.linalg.svd(psi_mat, compute_uv=False)
        ep1 = sv_psi[0] ** 2 / np.sum(sv_psi**2)
        ep4 = np.sum(sv_psi[:4] ** 2) / np.sum(sv_psi**2)
        ep7 = np.sum(sv_psi[:7] ** 2) / np.sum(sv_psi**2)
        print(f"    Primal psi*(z1,z2) energy[rk1/4/7]=[{100*ep1:.1f}/{100*ep4:.1f}/{100*ep7:.1f}%]", flush=True)


def part2_adversarial_r6_bbad():
    print("\n=== 2. ADVERSARIAL u-SWEEP ACROSS ALL 4 B_bad VECTORS ON r=6 DenseV ===", flush=True)
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    M0 = np.kron(np.eye(3, dtype=np.int64), M_H5) % Q
    rng = np.random.default_rng(1577)
    res_all = {}
    for vb in [(1, 3), (1, 4), (1, 5), (1, 6)]:
        v = np.array(list(vb) * 3, dtype=np.int64)
        samples = []
        for _ in range(800):
            u = rng.integers(1, Q, size=6)
            M = (M0 + np.outer(u, v)) % Q
            if gf7_rank_and_rref(M)[0] == 6 and is_ef(M):
                data, _, _, _, E_neg, cs_F, dir_F = solve_huber_exact(M)
                nZ = int(np.sum(data["Z_mask"]))
                R2 = float(np.sum(data["core_w"] ** 2))
                samples.append({"u": u.tolist(), "E_neg": E_neg, "rt": E_neg ** (1.0 / 6.0), "cs_F": cs_F, "dir_F": dir_F, "nZ": nZ, "R2": R2})
                if len(samples) >= 12:
                    break
        samples.sort(key=lambda x: x["E_neg"])
        w = samples[0]
        med = samples[len(samples) // 2]
        b = samples[-1]
        print(
            f"  v={vb}^3 ({len(samples)} EF shears): "
            f"MIN E_neg={w['E_neg']:.4f} (rt={w['rt']:.4f}, |Z|={w['nZ']}, R2={w['R2']:.3f}, CS={w['cs_F']:.4f}, Dir={w['dir_F']:.4f}, u={w['u']}) | "
            f"MED={med['E_neg']:.4f} | MAX={b['E_neg']:.4f}",
            flush=True,
        )
        res_all[str(vb)] = {"min": w, "median": med, "max": b}
    return res_all


def part3_raw_densev_r8():
    print("\n=== 3. EXACT r=8 (5.76M VERTICES!) RAW UN-EDMONDSED DenseV M_H5^4 + u*[1,3,...]^T ===", flush=True)
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    M0 = np.kron(np.eye(4, dtype=np.int64), M_H5) % Q
    v = np.array([1, 3] * 4, dtype=np.int64)
    rng = np.random.default_rng(1588)
    # Fast edge-free check for r=8 using vectorized 3^8 = 6,561 vectors!
    B = np.array(list(product([-1, 0, 1], repeat=8)), dtype=np.int64)
    B = B[np.any(B != 0, axis=1)]
    out_r8 = {}
    found = 0
    for _ in range(300):
        u = rng.integers(1, Q, size=8)
        M = (M0 + np.outer(u, v)) % Q
        if gf7_rank_and_rref(M)[0] < 8:
            continue
        A = (-B @ M.T) % Q
        if np.any(np.all((A == 0) | (A == 1) | (A == 6), axis=1)):
            continue
        found += 1
        lab = f"RawDenseV_MH5_4_s1_#{found}"
        print(f"  Found EF r=8 shear #{found}: u={u.tolist()} -> running 8D-FFT ADMM...", flush=True)
        W_xi, Z_mask, R2 = build_core_and_holes(M)
        res = fft_admm_huber_l2(W_xi, Z_mask, 8, n_iter=160)
        res["u"] = u.tolist()
        res["R2"] = R2
        print(
            f"    {lab}: |Z|={res['nZ']}, R2={R2:.4f}, V_lb={res['V_L2p_lb']:.3f}, V_ub={res['V_L2p_ub']:.3f} | "
            f"E_neg in [{(F0**8-1)/res['V_L2p_ub']:.4f}, {(F0**8-1)/res['V_L2p_lb']:.4f}] | "
            f"CS_F_ub={res['Thm14_1_CS_F_ub']:.4f} (rt={res['Thm14_1_CS_rt_ub']:.4f}), "
            f"Dir_F_ub={res['Direct_y_F_ub']:.4f} (rt={res['Direct_y_rt_ub']:.4f})",
            flush=True,
        )
        out_r8[lab] = res
        if found >= 2:
            break
    return out_r8


def main():
    part1_block_svd_xray_r4()
    r6 = part2_adversarial_r6_bbad()
    r8 = part3_raw_densev_r8()
    with open(OUT_DIR / "probe7_densev_out.json", "w") as f:
        json.dump({"r6_bbad": r6, "r8_raw": r8}, f, indent=2)


if __name__ == "__main__":
    main()
