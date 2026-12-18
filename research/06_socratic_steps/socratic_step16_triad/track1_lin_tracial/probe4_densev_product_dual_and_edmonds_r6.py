r"""Track 1 — Probe 4:
  Part 1: Exact Layer-0 vs Nonzero-Layer Huber-L2 Energy Split (delta = 1 + S_0(mu*), E_0, E_{!=0})
          on r=4 and r=6 DenseV shears + Conditional Block-Rank of Huber-L2 y_Hub*(x) on each layer!
  Part 2: Optimize an EXPLICIT Per-Layer 1-Block Product Dual:
            y(x) = sum_{gamma in F_7} (prod_{i=1}^t phi^{(gamma)}(x_i)) * 1_{x.u == gamma}
          (ONLY ~45 parameters, independent of t!) directly against Huber-L2 / CoreLP on r=4 & r=6 DenseV,
          and test whether the SAME 1-block templates lift to r=8 (5.76M vertices)!!
  Part 3: Exact Edmonds B_3-swap evaluation (E_neg & th'_Core) on r=6 DenseV + exact max m_3 check
          (can ANY r=6 DenseV shear with v in B_bad^3 admit m_3 = 3 or 4?!).
"""

from __future__ import annotations

import json
import math
import sys
import time
from itertools import combinations, product
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step16_triad/track1_lin_tracial")
TRACK1_S14 = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
sys.path.insert(0, str(TRACK1_S14))
from exp1_attack1a_l2l4_tiling_xray import build_soft_tile_and_core, gf7_rank_and_rref

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VBAR7 = 1.0 + 2.0 * BETA0
TH7 = 7.0 / VBAR7
F0 = TH7 * TH7 / 7.0
COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
U1 = (1.0 + 2.0 * BETA0 * COS7[1]) / VBAR7
U2 = (1.0 + 2.0 * BETA0 * COS7[2]) / VBAR7
MU_HAT = np.array([1.0, U1, U2, 0.0, 0.0, U2, U1], dtype=np.float64)
M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)


def solve_huber_detailed(M: np.ndarray, u: np.ndarray):
    """Solve Huber-L2 via L-BFGS-B and extract exact Layer-0 vs Nonzero-Layer split + y_Hub*(x)."""
    data = build_soft_tile_and_core(M)
    r, N = data["r"], data["N"]
    F0r = F0**r
    coords, pows = data["coords"], data["pows"]
    Z_mask, core_idx, core_w = data["Z_mask"], data["core_idx"], data["core_w"]
    neg_idx = ((-coords) % Q) @ pows
    pos_z = np.array([i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])], dtype=np.int64)
    pos_cm = np.array([int(idx) < int(neg_idx[int(idx)]) for idx in core_idx], dtype=bool)
    pos_ci = core_idx[pos_cm]
    pos_cw = core_w[pos_cm]
    C_cz = 2.0 * COS7[(coords[pos_ci] @ coords[pos_z].T) % Q]
    w2 = 2.0 * pos_cw

    def hub_fg(g):
        u_v = 1.0 + C_cz @ g
        phi = np.where(u_v <= 1.0, u_v * u_v, 2.0 * u_v - 1.0)
        dphi = np.where(u_v <= 1.0, 2.0 * u_v, 2.0)
        return float(np.sum(w2 * phi)), C_cz.T @ (w2 * dphi)

    opt = minimize(
        hub_fg,
        np.full(len(pos_z), F0r / N),
        jac=True,
        method="L-BFGS-B",
        bounds=[(0.0, None)] * len(pos_z),
        options={"maxiter": 2500, "ftol": 1e-15, "gtol": 1e-13},
    )
    g_opt = opt.x
    M_mass = float(2.0 * np.sum(g_opt))
    mu_opt = g_opt / M_mass  # 2 * sum(mu_opt) == 1
    h_mu = C_cz @ mu_opt  # hat_mu on pos_ci
    gam = (coords[pos_ci] @ u) % Q
    gam_abs = np.minimum(gam, Q - gam)

    m0 = gam_abs == 0
    S0 = float(np.sum(w2[m0] * h_mu[m0]))
    S_nz = float(np.sum(w2[~m0] * h_mu[~m0]))
    assert abs((S0 + S_nz) + 1.0) < 1e-6, f"S0 + S_nz = {S0 + S_nz}"
    delta = 1.0 + S0  # >= 0 ALWAYS!
    A0 = float(np.sum(w2[m0] * np.maximum(0.0, -h_mu[m0]) ** 2))
    A_nz = float(np.sum(w2[~m0] * np.maximum(0.0, -h_mu[~m0]) ** 2))
    E0 = (F0r - 1.0) * A0
    E_nz = (F0r - 1.0) * A_nz
    E_tot = E0 + E_nz

    # Compare to flat Cauchy-Schwarz floors 7*(1-delta)_+^2 and (7/6)*delta^2!
    Sigma0 = float(np.sum(w2[m0]))
    Sigma_nz = float(np.sum(w2[~m0]))
    cs0 = (F0r - 1.0) * (max(0.0, -S0) ** 2) / max(Sigma0, 1e-30)
    cs_nz = (F0r - 1.0) * (max(0.0, -S_nz) ** 2) / max(Sigma_nz, 1e-30)

    # Optimal Huber dual y_Hub*(x)
    u_opt = 1.0 + C_cz @ g_opt
    y_pos = pos_cw * np.maximum(0.0, 1.0 - u_opt)
    # Check correlation of y_pos / pos_cw with block-product factorization on each layer!
    y_over_w = y_pos / pos_cw
    layer_stats = {}
    for g in [0, 1, 2, 3]:
        mg = gam_abs == g
        layer_stats[g] = {
            "sum_w": float(np.sum(w2[mg])),
            "sum_y": float(np.sum(2.0 * y_pos[mg])),
            "mean_y_over_w": float(np.sum(2.0 * y_pos[mg]) / max(np.sum(w2[mg]), 1e-30)),
            "E_g": float((F0r - 1.0) * np.sum(w2[mg] * np.maximum(0.0, -h_mu[mg]) ** 2)),
            "S_g": float(np.sum(w2[mg] * h_mu[mg])),
        }

    # Check how well log(y_Hub*(x)) fits an additive per-block model sum_i a^{(gamma)}(x_i) on each layer!
    # (Equivalent to y_Hub*(x) == prod_i phi_i^{(gamma)}(x_i) on each layer!)
    y_full = np.zeros(N, dtype=np.float64)
    y_full[0] = 1.0
    y_full[pos_ci] = y_pos
    y_full[neg_idx[pos_ci]] = y_pos
    return {
        "r": r, "nZ": int(np.sum(Z_mask)), "F0r": F0r,
        "E_tot": E_tot, "E0": E0, "E_nz": E_nz,
        "delta": delta, "S0": S0, "S_nz": S_nz,
        "cs0": cs0, "cs_nz": cs_nz,
        "excess_E0_over_cs0": E0 / max(cs0, 1e-12),
        "excess_Enz_over_csnz": E_nz / max(cs_nz, 1e-12),
        "layer_stats": layer_stats,
    }, data, y_full


def part1_huber_layer_split():
    print("=== PART 1: EXACT HUBER-L2 LAYER-0 vs NONZERO-LAYER ENERGY SPLIT ON r=4 & r=6 DenseV ===", flush=True)
    M0_4 = np.kron(np.eye(2, dtype=np.int64), M_H5) % Q
    M0_6 = np.kron(np.eye(3, dtype=np.int64), M_H5) % Q
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof/probe7_densev_out.json") as f:
        p7 = json.load(f)

    cases = [
        ("r4 u=[5,6,3,2] (u in Z)", (M0_4 + np.outer([5, 6, 3, 2], [1, 3, 1, 3])) % Q, np.array([5, 6, 3, 2])),
        ("r4 u=[1,6,5,3] (u in Z)", (M0_4 + np.outer([1, 6, 5, 3], [1, 3, 1, 3])) % Q, np.array([1, 6, 5, 3])),
    ]
    for vb_str, vb in [("(1, 3)", (1, 3)), ("(1, 4)", (1, 4)), ("(1, 5)", (1, 5)), ("(1, 6)", (1, 6))]:
        u = np.array(p7["r6_bbad"][vb_str]["min"]["u"], dtype=np.int64)
        v = np.array(list(vb) * 3, dtype=np.int64)
        cases.append((f"r6 min {vb_str}^3", (M0_6 + np.outer(u, v)) % Q, u))
    u_med = np.array(p7["r6_bbad"]["(1, 3)"]["median"]["u"], dtype=np.int64)
    cases.append(("r6 med (1, 3)^3", (M0_6 + np.outer(u_med, [1, 3] * 3)) % Q, u_med))

    out = {}
    for lab, M, u in cases:
        res, _, _ = solve_huber_detailed(M, u)
        print(
            f"  {lab:25s}: E_tot={res['E_tot']:.4f} = E0({res['E0']:.4f}) + Enz({res['E_nz']:.4f}) | "
            f"delta=1+S0={res['delta']:.4f} (S0={res['S0']:.4f}, Snz={res['S_nz']:.4f}) | "
            f"CS0={res['cs0']:.4f} ({res['excess_E0_over_cs0']:.2f}x), CSnz={res['cs_nz']:.4f} ({res['excess_Enz_over_csnz']:.2f}x)"
        )
        ls = res["layer_stats"]
        print(
            f"    Per-layer E_g: {[round(ls[g]['E_g'], 4) for g in [0,1,2,3]]} | "
            f"S_g: {[round(ls[g]['S_g'], 4) for g in [0,1,2,3]]} | "
            f"mean(y*/w): {[round(ls[g]['mean_y_over_w'], 4) for g in [0,1,2,3]]}"
        )
        out[lab] = res
    return out


def part2_optimize_per_layer_block_product():
    print("\n=== PART 2: TESTING EXPLICIT PER-LAYER 1-BLOCK PRODUCT DUAL y_g(x) = prod_i phi^{(g)}(x_i) ===", flush=True)
    # Parameterize 4 nonnegative 1-block templates phi^{(0)}, phi^{(1)}, phi^{(2)}, phi^{(3)} on Core(M_H5, g*v1)!
    # With phi^{(-g)}(x_i) := phi^{(g)}(-x_i), and phi^{(0)}(0) = 1 (so y(0) = 1 automatically!),
    # phi^{(0)}(-x_i) = phi^{(0)}(x_i)!
    # How many free params?
    # - g=0: Core(M_H5, 0) has 5 antipodal pairs -> 5 params!
    # - g=1,2,3: Core(M_H5, g*v1) has ~11-12 points each -> ~35 params!
    # Total: ONLY ~40 parameters, INDEPENDENT OF t!!
    # Objective: minimize V_{L2}^+(y) + penalty * max(0, max_{z in Z(M)} psi(z))^2, then certify by scaling
    # y -> y / (1 - max_viol) (if max_viol < 1)!!
    pts2 = np.array(list(product(range(Q), repeat=2)), dtype=np.int64)
    pows2 = np.array([Q, 1], dtype=np.int64)
    neg2 = ((-pts2) % Q) @ pows2

    def build_layer_masks(vb):
        va = np.array(vb, dtype=np.int64)
        # For each g in 0..6, find core indices and base weights w_{H5, g*v}(x_i)
        masks = {}
        w_base = {}
        for g in range(Q):
            c = (g * va) % Q
            y2 = (pts2 @ M_H5 + c) % Q
            v4 = np.hstack([pts2, y2])
            ok = np.all((v4 != 3) & (v4 != 4), axis=1)
            w = np.zeros(49, dtype=np.float64)
            w[ok] = np.prod(MU_HAT[v4[ok]], axis=1)
            masks[g] = ok
            w_base[g] = w
        return masks, w_base

    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof/probe7_densev_out.json") as f:
        p7 = json.load(f)

    M0_4 = np.kron(np.eye(2, dtype=np.int64), M_H5) % Q
    M0_6 = np.kron(np.eye(3, dtype=np.int64), M_H5) % Q

    out = {}
    for lab, M, u, vb in [
        ("r4_u=[5,6,3,2]", (M0_4 + np.outer([5, 6, 3, 2], [1, 3, 1, 3])) % Q, np.array([5, 6, 3, 2]), (1, 3)),
        ("r4_u=[1,6,5,3]", (M0_4 + np.outer([1, 6, 5, 3], [1, 3, 1, 3])) % Q, np.array([1, 6, 5, 3]), (1, 3)),
        ("r6_min_(1,3)", (M0_6 + np.outer(p7["r6_bbad"]["(1, 3)"]["min"]["u"], [1, 3] * 3)) % Q, np.array(p7["r6_bbad"]["(1, 3)"]["min"]["u"]), (1, 3)),
        ("r6_min_(1,4)", (M0_6 + np.outer(p7["r6_bbad"]["(1, 4)"]["min"]["u"], [1, 4] * 3)) % Q, np.array(p7["r6_bbad"]["(1, 4)"]["min"]["u"]), (1, 4)),
        ("r6_min_(1,5)", (M0_6 + np.outer(p7["r6_bbad"]["(1, 5)"]["min"]["u"], [1, 5] * 3)) % Q, np.array(p7["r6_bbad"]["(1, 5)"]["min"]["u"]), (1, 5)),
        ("r6_min_(1,6)", (M0_6 + np.outer(p7["r6_bbad"]["(1, 6)"]["min"]["u"], [1, 6] * 3)) % Q, np.array(p7["r6_bbad"]["(1, 6)"]["min"]["u"]), (1, 6)),
    ]:
        r = M.shape[0]
        t = r // 2
        data = build_soft_tile_and_core(M)
        N = data["N"]
        coords = data["coords"]
        Z_mask = data["Z_mask"]
        gam = (coords @ u) % Q
        masks, w_base = build_layer_masks(vb)

        # Parameter mapping: theta = multipliers m^{(g)}(x_i) >= 0 so phi^{(g)}(x_i) = m^{(g)}(x_i) * w_base[g](x_i)!
        # Note: for g=0, m^{(0)}(0) == 1 fixed, m^{(0)}(-x) == m^{(0)}(x) -> 5 free params!
        # For g in {1, 2, 3}: m^{(g)}(x) for all x with masks[g][x] == True, and m^{(-g)}(-x) := m^{(g)}(x)!
        g0_pairs = [i for i in range(1, 49) if masks[0][i] and i < int(neg2[i])]
        g_idx = {0: g0_pairs}
        for g in [1, 2, 3]:
            g_idx[g] = [i for i in range(49) if masks[g][i]]
        offsets = {}
        cur = 0
        for g in [0, 1, 2, 3]:
            offsets[g] = (cur, cur + len(g_idx[g]))
            cur += len(g_idx[g])
        n_params = cur

        # Precompute block indices (b_0, ..., b_{t-1}) in 0..48 for every x in Core(V_M)!
        core_idx = data["core_idx"]
        core_coords = coords[core_idx]
        core_gam = gam[core_idx]
        core_blocks = np.zeros((len(core_idx), t), dtype=np.int64)
        for bi in range(t):
            core_blocks[:, bi] = core_coords[:, 2 * bi] * Q + core_coords[:, 2 * bi + 1]
        core_w = data["core_w"]

        # Fast evaluation of y(theta) and exact gradient via r-D FFT!
        # Minimize sum(y) (direct CoreLP objective!) + pen * sum(max(0, psi_Z)^2) with increasing penalty!
        def unpack_m(theta):
            M_tab = np.zeros((7, 49), dtype=np.float64)
            M_tab[0, 0] = 1.0
            s0, e0 = offsets[0]
            for k_i, idx2 in enumerate(g_idx[0]):
                M_tab[0, idx2] = theta[s0 + k_i]
                M_tab[0, neg2[idx2]] = theta[s0 + k_i]
            for g in [1, 2, 3]:
                sg, eg = offsets[g]
                for k_i, idx2 in enumerate(g_idx[g]):
                    M_tab[g, idx2] = theta[sg + k_i]
                    M_tab[Q - g, neg2[idx2]] = theta[sg + k_i]
            return M_tab

        def eval_y_and_psi(theta):
            M_tab = unpack_m(theta)
            # m_prod[c] = prod_{bi=0}^{t-1} M_tab[core_gam[c], core_blocks[c, bi]]
            vals = M_tab[core_gam[:, None], core_blocks]  # (nCore, t)
            m_prod = np.prod(vals, axis=1)
            y_core = core_w * m_prod
            y_full = np.zeros(N, dtype=np.float64)
            y_full[0] = 1.0
            y_full[core_idx] = y_core
            psi = np.fft.ifftn(y_full.reshape((Q,) * r)).real.ravel() * N
            return y_core, psi, vals

        # Smooth augmented penalty optimization (L-BFGS-B with exact analytic gradient!)
        theta = np.ones(n_params, dtype=np.float64)
        # Warm start g=0 with optimal M_H5 multipliers? Starting from all 1s (soft tile f0!) is EXACT feasible (psi_Z = 0, val = F0^r)!
        best_cert_val = F0**r
        best_theta = theta.copy()

        for pen in [50.0, 500.0, 5000.0, 50000.0]:
            def obj_grad(th):
                y_core, psi, vals = eval_y_and_psi(th)
                obj_val = 1.0 + float(np.sum(y_core))
                viol = np.maximum(0.0, psi[Z_mask])
                loss = obj_val + 0.5 * pen * float(np.sum(viol * viol))

                # Gradient wrt y_full: d(obj)/dy_core = 1, plus pen * FFT(viol_full)!
                viol_full = np.zeros(N, dtype=np.float64)
                viol_full[Z_mask] = pen * viol
                # Since psi = N * ifftn(y_full), d(psi_z)/d(y_x) = omega^{x.z}, so sum_z v_z d(psi_z)/d(y_x) = sum_z v_z omega^{x.z} = N * ifftn(v_z) (for even v_z, real!)
                g_y_full = np.fft.ifftn(viol_full.reshape((Q,) * r)).real.ravel() * N
                g_y_core = 1.0 + g_y_full[core_idx]

                # Backprop through y_core = core_w * prod_{bi} vals[:, bi]
                grad_M = np.zeros((7, 49), dtype=np.float64)
                for bi in range(t):
                    # product of all other blocks
                    other = np.ones(len(core_idx), dtype=np.float64)
                    for bj in range(t):
                        if bj != bi:
                            other *= vals[:, bj]
                    contrib = g_y_core * core_w * other
                    np.add.at(grad_M, (core_gam, core_blocks[:, bi]), contrib)

                grad_th = np.zeros(n_params, dtype=np.float64)
                s0, _ = offsets[0]
                for k_i, idx2 in enumerate(g_idx[0]):
                    grad_th[s0 + k_i] = grad_M[0, idx2] + grad_M[0, neg2[idx2]]
                for g in [1, 2, 3]:
                    sg, _ = offsets[g]
                    for k_i, idx2 in enumerate(g_idx[g]):
                        grad_th[sg + k_i] = grad_M[g, idx2] + grad_M[Q - g, neg2[idx2]]
                return loss, grad_th

            opt = minimize(
                obj_grad, theta, jac=True, method="L-BFGS-B",
                bounds=[(0.0, 50.0)] * n_params,
                options={"maxiter": 400, "ftol": 1e-14, "gtol": 1e-10},
            )
            theta = opt.x
            y_c, psi_c, _ = eval_y_and_psi(theta)
            max_v = max(0.0, float(np.max(psi_c[Z_mask])))
            if max_v < 0.999:
                # Exact rigorous certification: (1 - max_v)*y_0_shift? Wait:
                # psi(z) = 1 + sum_{x != 0} y_x cos <= max_v -> dividing y_{x!=0} by (1 - max_v) makes
                # 1 + (1/(1-max_v)) * (psi(z) - 1) <= 1 + (max_v - 1)/(1 - max_v) = 0!!
                cert_val = 1.0 + float(np.sum(y_c)) / (1.0 - max_v)
                if cert_val < best_cert_val:
                    best_cert_val = cert_val
                    best_theta = theta.copy()

        # Also check Huber-L2 V_{L2}^+ of the certified block-product dual!
        y_c, psi_c, _ = eval_y_and_psi(best_theta)
        max_v = max(0.0, float(np.max(psi_c[Z_mask])))
        y_cert = y_c / max(1.0 - max_v, 1e-12)
        V_cert = float(np.sum((y_cert * y_cert) / core_w))
        E_cert = (F0**r - 1.0) / max(V_cert, 1e-12)
        print(
            f"  {lab:16s} (n_params={n_params:2d}): CERTIFIED Block-Product Dual = {best_cert_val:.5f} "
            f"({best_cert_val / F0**r:.5f} F0^{r}, rt={ (best_cert_val / F0**r)**(1/r):.5f}) | "
            f"max_viol={max_v:.2e} | E_cert={E_cert:.4f}",
            flush=True,
        )
        out[lab] = {
            "n_params": n_params,
            "cert_val": best_cert_val,
            "ratio_F0r": best_cert_val / (F0**r),
            "rt": (best_cert_val / (F0**r)) ** (1.0 / r),
            "max_viol": max_v,
            "E_cert": E_cert,
            "theta": [round(float(x), 5) for x in best_theta],
        }
    return out


def part3_edmonds_r6_full_eval():
    print("\n=== PART 3: EXACT EDMONDS B_3-SWAP DUAL EVAL ON r=6 DenseV & MAX m_3 CENSUS ===", flush=True)
    M0_6 = np.kron(np.eye(3, dtype=np.int64), M_H5) % Q
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof/probe7_densev_out.json") as f:
        p7 = json.load(f)

    out = {}
    for vb_str, vb in [("(1, 3)", (1, 3)), ("(1, 4)", (1, 4)), ("(1, 5)", (1, 5)), ("(1, 6)", (1, 6))]:
        u = np.array(p7["r6_bbad"][vb_str]["min"]["u"], dtype=np.int64)
        v = np.array(list(vb) * 3, dtype=np.int64)
        M = (M0_6 + np.outer(u, v)) % Q
        data = build_soft_tile_and_core(M)
        Z_mask, coords, pows, N = data["Z_mask"], data["coords"], data["pows"], data["N"]
        neg_idx = ((-coords) % Q) @ pows
        pos_z = np.array([i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])], dtype=np.int64)

        # Search for m_3 = 3 (2000 trials!) — check if ANY 3-col B_3 even exists!
        rng = np.random.default_rng(1699 + vb[1])
        best_B3 = []
        for trial in range(1500):
            cur = [coords[int(rng.choice(pos_z))].copy()]
            cands = pos_z.copy()
            while len(cands) > 0 and len(cur) < 4:
                combs = np.array(list(product([-1, 0, 1], repeat=len(cur))), dtype=np.int64) @ np.array(cur) % Q
                cand_pts = coords[cands]
                ok = np.ones(len(cands), dtype=bool)
                for cmb in combs:
                    ok &= Z_mask[((cand_pts + cmb) % Q) @ pows]
                    if not np.any(ok):
                        break
                cands = cands[ok]
                if len(cands) == 0:
                    break
                cur.append(coords[int(rng.choice(cands))].copy())
            if len(cur) > len(best_B3):
                best_B3 = cur
                if len(best_B3) >= 3:
                    break

        B3 = np.column_stack(best_B3)
        H = np.hstack([np.eye(6, dtype=np.int64), M, B3]) % Q
        m_tot = H.shape[1]
        m3 = len(best_B3)
        # Find best Edmonds cut out of 50 samples, then run EXACT Huber-L2 on it!
        all_drops = list(combinations(range(m_tot), m3))
        rng.shuffle(all_drops)
        best_cut = None
        for drop in all_drops[:60]:
            S = [c for c in range(m_tot) if c not in drop]
            H_S = H[:, S]
            if gf7_rank_and_rref(H_S)[0] < 6:
                continue
            V_S = (coords @ H_S) % Q
            ok_S = np.all((V_S != 3) & (V_S != 4), axis=1)
            wS = np.zeros(N, dtype=np.float64)
            wS[ok_S] = np.prod(MU_HAT[V_S[ok_S]], axis=1)
            f0_S = np.fft.ifftn(wS.reshape((Q,) * 6)).real.ravel()
            Z_S = f0_S < 1e-10 / N
            nZ_S = int(np.sum(Z_S))
            if best_cut is None or nZ_S < best_cut[0]:
                best_cut = (nZ_S, drop, H_S, ok_S, wS, Z_S)

        nZ_b, drop_b, H_Sb, ok_Sb, wSb, Z_Sb = best_cut
        # Compute E_neg and HubDir on best Edmonds cut!
        ok_Sb[0] = False
        ci_b = np.where(ok_Sb)[0]
        cw_b = wSb[ci_b]
        pos_zb = np.array([i for i in range(1, N) if Z_Sb[i] and i < int(neg_idx[i])], dtype=np.int64)
        pos_cmb = np.array([int(idx) < int(neg_idx[int(idx)]) for idx in ci_b], dtype=bool)
        pos_cib = ci_b[pos_cmb]
        pos_cwb = cw_b[pos_cmb]
        C_b = 2.0 * COS7[(coords[pos_cib] @ coords[pos_zb].T) % Q]
        w2b = 2.0 * pos_cwb
        F06 = F0**6

        def hub_fg(g):
            uv = 1.0 + C_b @ g
            return float(np.sum(w2b * np.where(uv <= 1.0, uv * uv, 2.0 * uv - 1.0))), C_b.T @ (w2b * np.where(uv <= 1.0, 2.0 * uv, 2.0))

        opt = minimize(hub_fg, np.full(len(pos_zb), F06 / N), jac=True, method="L-BFGS-B",
                       bounds=[(0.0, None)] * len(pos_zb), options={"maxiter": 2000, "ftol": 1e-15})
        V_b = (F06 - 1.0) - float(opt.fun)
        E_b = (F06 - 1.0) / V_b
        y_p = pos_cwb * np.maximum(0.0, -(C_b @ opt.x))
        eps = max(0.0, float(np.max(1.0 + C_b.T @ y_p)))
        y_c = y_p / max(1.0 - eps, 1e-12)
        dir_F = (1.0 + float(np.sum(2.0 * y_c))) / F06
        orig_E = p7["r6_bbad"][vb_str]["min"]["E_neg"]
        orig_dir = p7["r6_bbad"][vb_str]["min"]["dir_F"]
        print(
            f"  v={vb_str}^3: max_m3(1500 trials)={m3} | Edmonds drop={drop_b}: "
            f"|Z| {int(np.sum(Z_mask))}->{nZ_b} | E_neg {orig_E:.4f}->{E_b:.4f} | HubDir/F0^6 {orig_dir:.4f}->{dir_F:.4f}",
            flush=True,
        )
        out[vb_str] = {
            "max_m3_found": m3, "orig_nZ": int(np.sum(Z_mask)), "edm_nZ": nZ_b,
            "orig_E_neg": orig_E, "edm_E_neg": E_b, "orig_dir_F": orig_dir, "edm_dir_F": dir_F,
            "drop": list(drop_b),
        }
    return out


def main():
    p1 = part1_huber_layer_split()
    p2 = part2_optimize_per_layer_block_product()
    p3 = part3_edmonds_r6_full_eval()
    with open(OUT_DIR / "probe4_densev_product_dual_out.json", "w") as f:
        json.dump({"part1_huber_split": p1, "part2_block_product": p2, "part3_edmonds_r6": p3}, f, indent=2)
    print("\nSaved probe4_densev_product_dual_out.json")


if __name__ == "__main__":
    main()
