r"""Step 15 — Probe 4: Exact 7-Layer (gamma = x . u in F_7) Anatomy of Theorem 14.1 on
Stage 40 Open Lemma T4-DenseV Shears M = M_{H_5}^{oplus t} + u v^T (t = 2, 3; r = 4, 6)!
Checks:
  1. Per-layer Core weight Sigma_gamma, R2_gamma, |Core_gamma|, mean(y*/w), and V_L2+ contribution!
  2. Whether a LAYER-PRODUCT dual y(x) = prod_i y_i^{(gamma)}(x_i) (only O(t) params!) ALREADY
     beats F_0^{2t} exponentially on M = M_{H_5}^{oplus t} + u v^T!
  3. Exact anatomy of the shifted 2x2 block w_{H_5, c}(x_i) for all c in F_7^2!
"""

from __future__ import annotations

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
U1 = (1.0 + 2.0 * BETA0 * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * BETA0)
U2 = (1.0 + 2.0 * BETA0 * math.cos(4.0 * math.pi / 7.0)) / (1.0 + 2.0 * BETA0)
MU_HAT = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=np.float64)

TRACK1_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
sys.path.insert(0, str(TRACK1_DIR))
from exp1_attack1a_l2l4_tiling_xray import build_soft_tile_and_core, gf7_rank_and_rref


def is_ef(M: np.ndarray) -> bool:
    r = M.shape[0]
    B = np.array(list(product([-1, 0, 1], repeat=r)), dtype=np.int64)
    B = B[np.any(B != 0, axis=1)]
    A = (-B @ M.T) % Q
    return not bool(np.any(np.all((A == 0) | (A == 1) | (A == 6), axis=1)))


def inspect_shifted_mh5_block():
    print("=== 1. SHIFTED 2x2 BLOCK w_{H5, c}(x) FOR ALL c in F_7^2 ===")
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    pts = np.array(list(product(range(Q), repeat=2)), dtype=np.int64)
    by_sig = {}
    for c in pts:
        y = (pts @ M_H5 + c) % Q
        v4 = np.hstack([pts, y])
        ok = np.all((v4 != 3) & (v4 != 4), axis=1)
        w = np.prod(MU_HAT[v4[ok]], axis=1)
        s1 = float(np.sum(w))
        s2 = float(np.sum(w * w))
        n_c = int(np.sum(ok))
        max_w = float(np.max(w)) if n_c > 0 else 0.0
        key = (n_c, round(s1, 6), round(s2, 6), round(max_w, 6))
        by_sig.setdefault(key, []).append(tuple(int(z) for z in c))
    for (n_c, s1, s2, max_w), cs in sorted(by_sig.items(), key=lambda kv: -kv[0][2]):
        print(f"  |Core|={n_c:2d}  sum(w)={s1:.6f}  sum(w^2)={s2:.6f}  max(w)={max_w:.6f}  count={len(cs):2d}  sample_c={cs[:4]}")


def xray_densev_layers(t: int):
    print(f"\n=== 2. 7-LAYER ANATOMY OF DenseV SHEARS M = M_H5^{t} + u * [1,3,...]^T (r={2*t}) ===")
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    r = 2 * t
    M0 = np.kron(np.eye(t, dtype=np.int64), M_H5) % Q
    v = np.array([1, 3] * t, dtype=np.int64) % Q
    rng = np.random.default_rng(1500 + r)

    tested = 0
    for _ in range(500):
        u = rng.integers(1, Q, size=r)
        M = (M0 + np.outer(u, v)) % Q
        if gf7_rank_and_rref(M)[0] < r or not is_ef(M):
            continue
        tested += 1
        data = build_soft_tile_and_core(M)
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
            options={"maxiter": 2500, "ftol": 1e-15, "gtol": 1e-13},
        )
        V_h = (F0r - 1.0) - float(opt.fun)
        E_neg = (F0r - 1.0) / V_h
        u_opt = 1.0 + C_cz @ opt.x
        y_pos = pos_cw * np.maximum(0.0, 1.0 - u_opt)
        y_over_w = y_pos / pos_cw

        # Compute gamma = (x . u) mod 7 on Core modes!
        gam = (coords[pos_ci] @ u) % Q
        gam_abs = np.minimum(gam, Q - gam)  # 0, 1, 2, 3

        # Also check how holes Z(M) relate to Z(M0) and to cosets of u!
        Z0_mask = build_soft_tile_and_core(M0)["Z_mask"]
        nZ = int(np.sum(Z_mask))
        nZ_in_Z0 = int(np.sum(Z_mask & Z0_mask))
        # Check cosets of u: how many distinct cosets of <u > contain holes, and max holes per coset of <u>?
        u_mults = np.outer(np.arange(Q), u) % Q  # (7, r)
        # Map each hole to canonical coset rep
        z_pts = coords[Z_mask]
        coset_counts = {}
        for zp in z_pts:
            reps = [tuple(((zp + u_mults[k]) % Q).tolist()) for k in range(Q)]
            key = min(reps)
            coset_counts[key] = coset_counts.get(key, 0) + 1
        hist_c = {}
        for cnt in coset_counts.values():
            hist_c[cnt] = hist_c.get(cnt, 0) + 1

        print(f"\n  Shear #{tested} u={u.tolist()} | |Z|={nZ} (in Z(M0): {nZ_in_Z0}/{nZ} = {100*nZ_in_Z0/nZ:.1f}%) | E_neg={E_neg:.4f} (rt={E_neg**(1/r):.4f}) | u-coset hole hist={dict(sorted(hist_c.items()))}")
        for gval in [0, 1, 2, 3]:
            m = gam_abs == gval
            w_sum = float(np.sum(w2[m]))
            y_sum = float(np.sum(2.0 * y_pos[m]))
            v_sum = float(np.sum(2.0 * (y_pos[m] ** 2) / pos_cw[m]))
            r2_g = float(np.sum(2.0 * (pos_cw[m] ** 2)))
            mean_yw = y_sum / max(w_sum, 1e-15)
            v_ratio = v_sum / max(w_sum, 1e-15)
            zfrac = float(np.sum(w2[m & (y_over_w < 1e-6)])) / max(w_sum, 1e-15)
            print(
                f"    |x.u|={gval}: #pairs={int(np.sum(m)):4d}  sum(w)={w_sum:7.4f}  R2={r2_g:.4f} | "
                f"mean(y*/w)={mean_yw:.4f}  (y*^2/w)/w={v_ratio:.4f}  y*=0_wfrac={zfrac:.3f}"
            )
        if tested >= 3:
            break


if __name__ == "__main__":
    inspect_shifted_mh5_block()
    xray_densev_layers(2)
    xray_densev_layers(3)
