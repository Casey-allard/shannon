r"""Track 1 — Probe 2: Vector 1A — Multi-Layer U-Coupled Dual Anatomy & Edmonds B_3-Swap on DenseV!

Part 1: Exact Per-Layer (gamma = x . u in F_7) Anatomy & Block-SVD of Optimal CLARABEL CoreLP Dual y*(x)
        and Huber-L2 Dual on r=4 DenseV shears M = M_H5^{oplus 2} + u v^T (specifically u in Z(M) vs u notin Z(M)!).
Part 2: Exact Testing of Fixed-Template / Per-Layer Block-Product U-Coupled Duals on r=4 and r=6 DenseV
        (especially ALL u in Z(M) instances from Step 15 probe7!).
        Can y(x) = sum_{gamma} prod_i phi_i^{(gamma)}(x_i) * 1_{x.u = gamma} kill u in Z(M) AND beat F_0^{2t}?!
Part 3: Exact Edmonds B_3-Column Swaps on r=4 and r=6 DenseV 3-block codes [I_r | M | B_3]:
        - How many valid B_3 columns exist for M = M_H5^{oplus t} + u v^T?
        - What does swapping 1, 2, or 3 columns with B_3 do to u in Z(M), |Z(S)|, E_neg(S), and th'_Core(G_S) / F_0^r?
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


def is_ef_2blk(M: np.ndarray) -> bool:
    r = M.shape[0]
    B = np.array(list(product([-1, 0, 1], repeat=r)), dtype=np.int64)
    B = B[np.any(B != 0, axis=1)]
    A = (-B @ M.T) % Q
    return not bool(np.any(np.all((A == 0) | (A == 1) | (A == 6), axis=1)))


def solve_core_lp_exact(M: np.ndarray, solver=cp.CLARABEL):
    """Exact Core-only Schrijver LP (vartheta'_Core(G(M))) via CLARABEL."""
    data = build_soft_tile_and_core(M)
    r, N = data["r"], data["N"]
    coords, pows = data["coords"], data["pows"]
    Z_mask, core_idx, core_w = data["Z_mask"], data["core_idx"], data["core_w"]
    neg_idx = ((-coords) % Q) @ pows
    pos_z = np.array([i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])], dtype=np.int64)
    pos_cm = np.array([int(idx) < int(neg_idx[int(idx)]) for idx in core_idx], dtype=bool)
    pos_ci = core_idx[pos_cm]
    pos_cw = core_w[pos_cm]
    C_cz = 2.0 * COS7[(coords[pos_ci] @ coords[pos_z].T) % Q]

    # CoreLP: min 1 + 2*sum(y) s.t. y >= 0, 1 + C_cz^T y <= 0
    y = cp.Variable(len(pos_ci), nonneg=True)
    prob = cp.Problem(cp.Minimize(1.0 + 2.0 * cp.sum(y)), [1.0 + C_cz.T @ y <= 0.0])
    prob.solve(solver=solver)
    val_lp = float(prob.value)
    y_lp = np.maximum(0.0, y.value)

    # Also Huber-L2 (exact QP via CLARABEL if small enough, else L-BFGS)
    w2 = 2.0 * pos_cw
    if len(pos_z) <= 500:
        mu = cp.Variable(len(pos_z), nonneg=True)
        prob_h = cp.Problem(
            cp.Minimize(cp.sum(cp.multiply(w2, cp.square(cp.pos(-C_cz @ mu))))),
            [2.0 * cp.sum(mu) == 1.0],
        )
        prob_h.solve(solver=solver)
        E_neg = (F0**r - 1.0) * float(prob_h.value)
    else:
        def hub_fg(g):
            u = 1.0 + C_cz @ g
            phi = np.where(u <= 1.0, u * u, 2.0 * u - 1.0)
            dphi = np.where(u <= 1.0, 2.0 * u, 2.0)
            return float(np.sum(w2 * phi)), C_cz.T @ (w2 * dphi)
        opt = minimize(hub_fg, np.full(len(pos_z), (F0**r) / N), jac=True, method="L-BFGS-B",
                       bounds=[(0.0, None)] * len(pos_z), options={"maxiter": 2000, "ftol": 1e-15})
        V = (F0**r - 1.0) - float(opt.fun)
        E_neg = (F0**r - 1.0) / V

    y_full = np.zeros(N, dtype=np.float64)
    y_full[0] = 1.0
    y_full[pos_ci] = y_lp
    y_full[neg_idx[pos_ci]] = y_lp
    return data, y_full, val_lp, E_neg


def part1_layer_and_svd_xray_r4():
    print("=== PART 1: EXACT PER-LAYER ANATOMY & CONDITIONAL BLOCK-SVD OF CoreLP y*(x) ON r=4 DenseV ===", flush=True)
    M0 = np.kron(np.eye(2, dtype=np.int64), M_H5) % Q
    # Check M_H5 single block exact Lovasz and Schrijver first!
    _, y1_full, val_h5, E_h5 = solve_core_lp_exact(M_H5)
    print(f"  [Single block M_H5] F0^2={F0**2:.6f}, th'_Core={val_h5:.6f} (ratio={val_h5/F0**2:.6f}), E_neg={E_h5:.6f}")

    # Find r=4 DenseV shears with u in Z(M), 2u in Z(M), 3u in Z(M) vs u not in Z(M)
    v = np.array([1, 3, 1, 3], dtype=np.int64)
    rng = np.random.default_rng(1601)
    found_inZ = []
    found_notZ = []
    for _ in range(500):
        u = rng.integers(1, Q, size=4)
        M = (M0 + np.outer(u, v)) % Q
        if gf7_rank_and_rref(M)[0] < 4 or not is_ef_2blk(M):
            continue
        data = build_soft_tile_and_core(M)
        pows = data["pows"]
        u_in_Z = [bool(data["Z_mask"][int(((c * u) % Q) @ pows)]) for c in [1, 2, 3]]
        if any(u_in_Z) and len(found_inZ) < 4:
            found_inZ.append((u, M, u_in_Z))
        elif not any(u_in_Z) and len(found_notZ) < 2:
            found_notZ.append((u, M, u_in_Z))
        if len(found_inZ) >= 4 and len(found_notZ) >= 2:
            break

    out = []
    for u, M, u_in_Z in found_inZ + found_notZ:
        data, y_full, val_lp, E_neg = solve_core_lp_exact(M)
        coords, pows = data["coords"], data["pows"]
        N = data["N"]
        psi_full = np.fft.ifftn(y_full.reshape(7, 7, 7, 7)).real.ravel() * N
        # Verify feasibility of y_full
        max_z_val = float(np.max(psi_full[data["Z_mask"]]))
        assert max_z_val < 1e-7, f"Infeasible dual: {max_z_val}"

        # Per-layer stats: gamma = (x . u) mod 7
        gam = (coords @ u) % Q
        psi_cu = [float(psi_full[int(((c * u) % Q) @ pows)]) for c in range(4)]
        layer_mass = [float(np.sum(y_full[gam == g])) for g in range(7)]
        w_full = np.zeros(N, dtype=np.float64)
        w_full[0] = 1.0
        w_full[data["core_idx"]] = data["core_w"]
        w_mass = [float(np.sum(w_full[gam == g])) for g in range(7)]

        # Conditional block-SVD on EACH layer gamma = 0, 1, 2, 3!
        # On layer gamma, y_gamma(x1, x2) is supported on x1.u1 + x2.u2 == gamma (mod 7)!
        # WAIT: if we reshape y_gamma into (49, 49), the constraint x1.u1 + x2.u2 == gamma splits it into
        # 7 DISJOINT 7x7 BLOCKS (one for each value of s = x1.u1 in F_7, paired with x2.u2 = gamma - s)!
        # So the TRUE conditional rank per sub-block (s, gamma-s) is the rank of the 7x7 submatrix!
        u1, u2 = u[:2], u[2:]
        pts2 = np.array(list(product(range(Q), repeat=2)), dtype=np.int64)
        s1 = (pts2 @ u1) % Q
        s2 = (pts2 @ u2) % Q
        Y_mat = y_full.reshape(49, 49)
        sub_rk1_fracs = {}
        for g in [0, 1, 2, 3]:
            tot_e = 0.0
            rk1_e = 0.0
            for a in range(Q):
                b = (g - a) % Q
                idx1 = np.where(s1 == a)[0]
                idx2 = np.where(s2 == b)[0]
                blk = Y_mat[np.ix_(idx1, idx2)]
                sv = np.linalg.svd(blk, compute_uv=False)
                e = float(np.sum(sv**2))
                tot_e += e
                rk1_e += float(sv[0] ** 2)
            sub_rk1_fracs[g] = rk1_e / max(tot_e, 1e-30)

        print(
            f"\n  u={u.tolist()} [u,2u,3u in Z]={u_in_Z} | |Z|={int(np.sum(data['Z_mask'])):3d} | "
            f"th'_Core={val_lp:.5f} ({val_lp/F0**4:.4f} F0^4) E_neg={E_neg:.4f}"
        )
        print(f"    psi(c*u) [c=0..3] = {[round(x, 4) for x in psi_cu]}")
        print(f"    Layer mass sum(y_g) [g=0,1,2,3] = {[round(layer_mass[g], 4) for g in [0,1,2,3]]} (vs w_g = {[round(w_mass[g], 4) for g in [0,1,2,3]]})")
        print(f"    Conditional 7x7 block-SVD rank-1 energy [g=0,1,2,3] = {[round(100*sub_rk1_fracs[g], 2) for g in [0,1,2,3]]}%")
        out.append({
            "u": u.tolist(), "u_in_Z": u_in_Z, "nZ": int(np.sum(data["Z_mask"])),
            "thp_core": val_lp, "ratio_F04": val_lp / F0**4, "E_neg": E_neg,
            "psi_cu": psi_cu, "layer_mass": layer_mass[:4], "w_mass": w_mass[:4],
            "cond_rk1_pct": {str(k): round(100 * v_, 2) for k, v_ in sub_rk1_fracs.items()},
        })
    return out


def solve_layer_product_dual(M: np.ndarray, u: np.ndarray, v_block: tuple[int, int]):
    """Test a FIXED-TEMPLATE 7-LAYER BLOCK-PRODUCT DUAL on M = M_H5^{oplus t} + u v^T!
    Specifically, let each layer gamma in {0, 1, 2, 3} use a single 2D template phi^{(gamma)}(x_i)
    (with phi^{(-gamma)}(x_i) = phi^{(gamma)}(-x_i) so y(-x) = y(x) automatically!).
    Wait: EVEN SIMPLER FIRST — test the EXACT 7-PARAMETER LINEAR COMBINATION OF LAYER-WISE CORE KERNELS
    AND 4-TEMPLATE PRODUCT KERNELS:
      Model A (4-layer scaling of shifted Core + Layer-0 Lovasz/Schrijver product):
        y(x) = a_0 * prod_i y1*(x_i) * 1_{x.u=0} + sum_{g=0}^3 c_g * w_M(x) * 1_{|x.u|=g}
      Model B (Per-layer 1-block optimized product phi_g(x_i) on r=4, r=6)!
    Let's test BOTH Model A (linear LP in 5 vars!) and Model B (general per-layer product)!
    """
    r = M.shape[0]
    t = r // 2
    data = build_soft_tile_and_core(M)
    N = data["N"]
    coords, pows = data["coords"], data["pows"]
    Z_mask = data["Z_mask"]
    gam = (coords @ u) % Q
    gam_abs = np.minimum(gam, Q - gam)  # 0, 1, 2, 3

    # Build w_M full vector
    w_full = np.zeros(N, dtype=np.float64)
    w_full[0] = 1.0
    w_full[data["core_idx"]] = data["core_w"]

    # Build 1-block Lovasz and Schrijver duals on M_H5
    d1 = build_soft_tile_and_core(M_H5)
    neg1 = ((-d1["coords"]) % Q) @ d1["pows"]
    pos_z1 = np.array([i for i in range(1, 49) if d1["Z_mask"][i] and i < int(neg1[i])], dtype=np.int64)
    pos_cm1 = np.array([int(idx) < int(neg1[int(idx)]) for idx in d1["core_idx"]], dtype=bool)
    pos_ci1 = d1["core_idx"][pos_cm1]
    C1 = 2.0 * COS7[(d1["coords"][pos_ci1] @ d1["coords"][pos_z1].T) % Q]
    # Schrijver 1-block dual
    y1v = cp.Variable(len(pos_ci1), nonneg=True)
    cp.Problem(cp.Minimize(1.0 + 2.0 * cp.sum(y1v)), [1.0 + C1.T @ y1v <= 0.0]).solve(solver=cp.CLARABEL)
    y1_sch = np.zeros(49, dtype=np.float64)
    y1_sch[0] = 1.0
    y1_sch[pos_ci1] = np.maximum(0.0, y1v.value)
    y1_sch[neg1[pos_ci1]] = y1_sch[pos_ci1]
    # Lovasz 1-block dual (exact equality == 0 on Z(M_H5)!)
    y1l = cp.Variable(len(pos_ci1), nonneg=True)
    prob_l = cp.Problem(cp.Minimize(1.0 + 2.0 * cp.sum(y1l)), [1.0 + C1.T @ y1l == 0.0])
    prob_l.solve(solver=cp.CLARABEL)
    y1_lov = np.zeros(49, dtype=np.float64)
    y1_lov[0] = 1.0
    if prob_l.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        y1_lov[pos_ci1] = np.maximum(0.0, y1l.value)
        y1_lov[neg1[pos_ci1]] = y1_lov[pos_ci1]
    else:
        y1_lov = y1_sch.copy()

    # Build Kronecker product of y1_sch and y1_lov on Layer 0 (x.u == 0)
    def kron_t(arr49):
        out = arr49
        for _ in range(t - 1):
            out = np.kron(out, arr49)
        return out

    # Also build shifted-block 1-block duals? Wait: for a shifted block w_{H5, c}(x_i),
    # let's ALSO build the exact "all-layer product" family:
    # Basis functions on Core(V_M), each >= 0 everywhere!
    basis = []
    names = []
    # 0..3: w_M restricted to |x.u| == g (g=0,1,2,3)
    for g in [0, 1, 2, 3]:
        b = np.where(gam_abs == g, w_full, 0.0)
        basis.append(b)
        names.append(f"w_g{g}")
    # 4: y1_sch^{otimes t} on g=0
    b_sch = np.where(gam_abs == 0, kron_t(y1_sch), 0.0)
    basis.append(b_sch)
    names.append("y1sch_g0")
    # 5: y1_lov^{otimes t} on g=0
    b_lov = np.where(gam_abs == 0, kron_t(y1_lov), 0.0)
    basis.append(b_lov)
    names.append("y1lov_g0")

    # 6..9: Even better! On EACH layer g in {0, 1, 2, 3}, include the elementwise POWER w_M(x)^p (p = 0.5, 1.5, 2.0)!
    # Notice w_M(x)^p is STILL an exact block-product prod_i w_{H5, g v_i}(x_i)^p!
    for p_exp in [0.5, 1.5, 2.0]:
        wp = np.where(w_full > 0, np.power(np.maximum(w_full, 1e-30), p_exp), 0.0)
        for g in [0, 1, 2, 3]:
            basis.append(np.where(gam_abs == g, wp, 0.0))
            names.append(f"w^{p_exp}_g{g}")

    # Compute primal psi_k(z) for each basis function via r-D IFFT
    K = len(basis)
    psi_at_Z = np.zeros((int(np.sum(Z_mask)), K), dtype=np.float64)
    val_at_0 = np.zeros(K, dtype=np.float64)
    y_at_0 = np.zeros(K, dtype=np.float64)
    for k in range(K):
        psi_k = np.fft.ifftn(basis[k].reshape((Q,) * r)).real.ravel() * N
        psi_at_Z[:, k] = psi_k[Z_mask]
        val_at_0[k] = float(psi_k[0])
        y_at_0[k] = float(basis[k][0])

    # Solve LP over nonnegative weights c >= 0: min val_at_0 @ c s.t. y_at_0 @ c == 1, psi_at_Z @ c <= 0
    # Wait: ALSO allow SIGNED c on same-layer basis functions as long as y(x) >= 0 pointwise on Core!
    # First test c >= 0 (pure nonnegative cone — trivial to certify analytically!)
    c_pos = cp.Variable(K, nonneg=True)
    prob_pos = cp.Problem(cp.Minimize(val_at_0 @ c_pos), [y_at_0 @ c_pos == 1.0, psi_at_Z @ c_pos <= 0.0])
    prob_pos.solve(solver=cp.CLARABEL)
    val_pos = float(prob_pos.value) if prob_pos.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) else float("nan")

    # Second test: allow signed linear combinations of the K basis functions subject to y(x) >= 0 on Core!
    B_core = np.column_stack([b[data["core_idx"]] for b in basis])
    c_gen = cp.Variable(K)
    prob_gen = cp.Problem(
        cp.Minimize(val_at_0 @ c_gen),
        [y_at_0 @ c_gen == 1.0, B_core @ c_gen >= 0.0, psi_at_Z @ c_gen <= 0.0],
    )
    prob_gen.solve(solver=cp.CLARABEL)
    val_gen = float(prob_gen.value) if prob_gen.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) else float("nan")

    # Third test: Pure Model A (ONLY the 6 basis functions w_g0..3 + y1sch_g0 + y1lov_g0!)
    c_a = cp.Variable(6, nonneg=True)
    prob_a = cp.Problem(cp.Minimize(val_at_0[:6] @ c_a), [y_at_0[:6] @ c_a == 1.0, psi_at_Z[:, :6] @ c_a <= 0.0])
    prob_a.solve(solver=cp.CLARABEL)
    val_a = float(prob_a.value) if prob_a.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) else float("nan")

    return {
        "F0r": F0**r,
        "ModelA_6param_nonneg": val_a,
        "ModelA_ratio": val_a / (F0**r) if not math.isnan(val_a) else float("nan"),
        "ModelP_18param_nonneg": val_pos,
        "ModelP_nonneg_ratio": val_pos / (F0**r) if not math.isnan(val_pos) else float("nan"),
        "ModelP_18param_signedYpos": val_gen,
        "ModelP_signed_ratio": val_gen / (F0**r) if not math.isnan(val_gen) else float("nan"),
        "c_a": [round(float(x), 4) for x in c_a.value] if c_a.value is not None else None,
        "c_gen_top": {names[i]: round(float(c_gen.value[i]), 4) for i in range(K) if c_gen.value is not None and abs(c_gen.value[i]) > 1e-4},
    }


def part2_test_multilayer_ansatz():
    print("\n=== PART 2: EXPLICIT 7-LAYER BLOCK-PRODUCT U-COUPLED DUALS ON r=4 & r=6 DenseV ===", flush=True)
    # Test on r=4 (both u in Z and u not in Z) AND r=6 worst shears from Step 15 probe7!
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof/probe7_densev_out.json") as f:
        p7 = json.load(f)

    cases = []
    # r=4 cases
    M0_4 = np.kron(np.eye(2, dtype=np.int64), M_H5) % Q
    rng = np.random.default_rng(1601)
    v4 = np.array([1, 3, 1, 3], dtype=np.int64)
    for _ in range(200):
        u = rng.integers(1, Q, size=4)
        M = (M0_4 + np.outer(u, v4)) % Q
        if gf7_rank_and_rref(M)[0] == 4 and is_ef_2blk(M):
            data = build_soft_tile_and_core(M)
            u_in_Z = bool(data["Z_mask"][int((u % Q) @ data["pows"])])
            if u_in_Z and len(cases) < 3:
                cases.append((f"r4_uInZ_{u.tolist()}", M, u, (1, 3)))
    # r=6 cases from probe7 (ALL 4 B_bad worst-case min-E_neg shears!)
    M0_6 = np.kron(np.eye(3, dtype=np.int64), M_H5) % Q
    for vb_str, vb in [("(1, 3)", (1, 3)), ("(1, 4)", (1, 4)), ("(1, 5)", (1, 5)), ("(1, 6)", (1, 6))]:
        u = np.array(p7["r6_bbad"][vb_str]["min"]["u"], dtype=np.int64)
        v = np.array(list(vb) * 3, dtype=np.int64)
        M = (M0_6 + np.outer(u, v)) % Q
        data = build_soft_tile_and_core(M)
        u_in_Z = [bool(data["Z_mask"][int(((c * u) % Q) @ data["pows"])]) for c in [1, 2, 3]]
        cases.append((f"r6_min_{vb_str}_uInZ={u_in_Z}", M, u, vb))

    out = {}
    for lab, M, u, vb in cases:
        res = solve_layer_product_dual(M, u, vb)
        print(
            f"  {lab:40s}: ModelA={res['ModelA_ratio']:.5f} | "
            f"18p+={res['ModelP_nonneg_ratio']:.5f} | 18p_signed={res['ModelP_signed_ratio']:.5f} | "
            f"c_a={res['c_a']}",
            flush=True,
        )
        if res["ModelP_signed_ratio"] < 0.999:
            print(f"    top signed weights: {res['c_gen_top']}", flush=True)
        out[lab] = res
    return out


def part3_densev_b3_and_edmonds():
    print("\n=== PART 3: MAX B_3 EXTENSION & EDMONDS B_3-COLUMN SWAPS ON DenseV (r=4, r=6) ===", flush=True)
    # Question: For a DenseV shear M = M_H5^{oplus t} + u v^T (with u in Z(M)!):
    # 1. Which columns b3 in F_7^r can be appended to [I_r | M] while staying edge-free?
    #    Recall: [I_r | M | b3] is edge-free iff b3 in Z(M)!! (WAIT A SECOND! CHECK THAT!)
    #    Let's check: a vector (a, b, c) in {-1,0,1}^{2r+1} \ {0} has a + M b + c b3 = 0.
    #    If c = 0, already impossible since [I_r | M] is edge-free.
    #    If c = +-1, then -+ b3 = a + M b in Sigma(M)!!
    #    SO A SINGLE COLUMN b3 CAN BE APPENDED TO [I_r | M] IFF b3 IN Z(M)!!
    #    AND MULTIPLE COLUMNS B_3 = [b_1, ..., b_k] CAN BE APPENDED IFF {B_3 c : c in {-1,0,1}^k \ {0}} SUBSET Z(M)!!
    #    (i.e. B_3 generates a linear-image clique of C_7^{box k} inside Z(M) — in particular,
    #     if b_1 = u in Z(M), what happens when you SWAP b_1 into the 2-block cut?!)
    M0_4 = np.kron(np.eye(2, dtype=np.int64), M_H5) % Q
    M0_6 = np.kron(np.eye(3, dtype=np.int64), M_H5) % Q
    with open("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof/probe7_densev_out.json") as f:
        p7 = json.load(f)

    out = {}
    # Test 1: r=4 DenseV shears with u in Z(M) — exhaustively find MAX B_3 size m3 (target for F0 is 2!)
    rng = np.random.default_rng(1601)
    v4 = np.array([1, 3, 1, 3], dtype=np.int64)
    tested_r4 = 0
    for _ in range(300):
        u = rng.integers(1, Q, size=4)
        M = (M0_4 + np.outer(u, v4)) % Q
        if gf7_rank_and_rref(M)[0] < 4 or not is_ef_2blk(M):
            continue
        data = build_soft_tile_and_core(M)
        Z_mask, coords, pows = data["Z_mask"], data["coords"], data["pows"]
        u_in_Z = bool(Z_mask[int((u % Q) @ pows)])
        if not u_in_Z:
            continue
        tested_r4 += 1
        # Find ALL valid 2-column B_3 = [b1, b2] (up to +- symmetry): b1, b2, b1+b2, b1-b2 in Z(M)!
        neg_idx = ((-coords) % Q) @ pows
        pos_z = [i for i in range(1, 7**4) if Z_mask[i] and i < int(neg_idx[i])]
        valid_pairs = []
        for idx_i, i in enumerate(pos_z):
            zi = coords[i]
            for j in pos_z[idx_i + 1 :]:
                zj = coords[j]
                s_idx = int(((zi + zj) % Q) @ pows)
                d_idx = int(((zi - zj) % Q) @ pows)
                if Z_mask[s_idx] and Z_mask[d_idx]:
                    valid_pairs.append((zi, zj))
        # Also check if any 3-col B_3 exists!
        has_3 = False
        if valid_pairs:
            # Check extending first 20 pairs
            for zi, zj in valid_pairs[:30]:
                for k in pos_z:
                    zk = coords[k]
                    ok = True
                    for c1, c2 in product([-1, 0, 1], repeat=2):
                        if not Z_mask[int(((c1 * zi + c2 * zj + zk) % Q) @ pows)]:
                            ok = False
                            break
                    if ok:
                        has_3 = True
                        break
                if has_3:
                    break

        # If valid_pairs nonempty, build H = [I_4 | M | B_3] for first valid pair AND one containing u if any!
        _, _, orig_thp, orig_E = solve_core_lp_exact(M)
        print(
            f"\n  [r=4 DenseV u={u.tolist()} in Z(M)] |Z|={int(np.sum(Z_mask))}, "
            f"valid B3 pairs (m3=2)={len(valid_pairs)}, has m3=3? {has_3} | "
            f"ORIG th'_Core/F0^4={orig_thp/F0**4:.4f}, E_neg={orig_E:.4f}"
        )
        if valid_pairs:
            # Pick a pair containing u if possible, plus the first pair
            picks = [valid_pairs[0]]
            u_idx = int((u % Q) @ pows)
            mu_idx = int(((-u) % Q) @ pows)
            for p_pair in valid_pairs:
                i0 = int((p_pair[0] % Q) @ pows)
                i1 = int((p_pair[1] % Q) @ pows)
                if i0 in (u_idx, mu_idx) or i1 in (u_idx, mu_idx):
                    picks.append(p_pair)
                    break
            for p_idx, (b1, b2) in enumerate(picks):
                H = np.hstack([np.eye(4, dtype=np.int64), M, b1[:, None], b2[:, None]]) % Q
                # Exhaustively check ALL C(10, 2) = 45 Edmonds 2-block cuts!
                best_cut = None
                n_u_killed = 0
                n_coloop = 0
                for drop in combinations(range(10), 2):
                    S = [c for c in range(10) if c not in drop]
                    H_S = H[:, S]
                    rk, _ = gf7_rank_and_rref(H_S)
                    if rk < 4:
                        continue
                    # Reduce H_S to [I_4 | M'] if possible, or compute Z(H_S) directly!
                    V_S = (coords @ H_S) % Q
                    ok_S = np.all((V_S != 3) & (V_S != 4), axis=1)
                    wS = np.zeros(7**4, dtype=np.float64)
                    wS[ok_S] = np.prod(MU_HAT[V_S[ok_S]], axis=1)
                    f0_S = np.fft.ifftn(wS.reshape((Q,) * 4)).real.ravel()
                    Z_S = f0_S < 1e-10 / (7**4)
                    nZ_S = int(np.sum(Z_S))
                    if not Z_S[u_idx]:
                        n_u_killed += 1
                    if best_cut is None or nZ_S < best_cut[0]:
                        best_cut = (nZ_S, drop, H_S)
                # Solve exact CoreLP on best_cut!
                nZ_b, drop_b, H_Sb = best_cut
                # Convert H_Sb to standard form [I_4 | M'] via column perm? Or solve directly on V_S!
                V_S = (coords @ H_Sb) % Q
                ok_S = np.all((V_S != 3) & (V_S != 4), axis=1)
                ok_S[0] = False
                ci_S = np.where(ok_S)[0]
                cw_S = np.prod(MU_HAT[V_S[ci_S]], axis=1)
                wS = np.zeros(7**4, dtype=np.float64)
                wS[0] = 1.0
                wS[ci_S] = cw_S
                f0_S = np.fft.ifftn(wS.reshape((Q,) * 4)).real.ravel()
                Z_S = f0_S < 1e-10 / (7**4)
                pos_zS = np.array([i for i in range(1, 7**4) if Z_S[i] and i < int(neg_idx[i])], dtype=np.int64)
                pos_cmS = np.array([int(idx) < int(neg_idx[int(idx)]) for idx in ci_S], dtype=bool)
                pos_ciS = ci_S[pos_cmS]
                pos_cwS = cw_S[pos_cmS]
                C_S = 2.0 * COS7[(coords[pos_ciS] @ coords[pos_zS].T) % Q]
                yS = cp.Variable(len(pos_ciS), nonneg=True)
                cp.Problem(cp.Minimize(1.0 + 2.0 * cp.sum(yS)), [1.0 + C_S.T @ yS <= 0.0]).solve(solver=cp.CLARABEL)
                thp_S = float(yS.value.sum() * 2 + 1)
                muS = cp.Variable(len(pos_zS), nonneg=True)
                pHS = cp.Problem(cp.Minimize(cp.sum(cp.multiply(2.0 * pos_cwS, cp.square(cp.pos(-C_S @ muS))))), [2.0 * cp.sum(muS) == 1.0])
                pHS.solve(solver=cp.CLARABEL)
                E_S = (F0**4 - 1.0) * float(pHS.value)
                print(
                    f"    B3 pick #{p_idx} (u_in_B3={p_idx==1}): Edmonds best drop={drop_b} -> "
                    f"|Z|={int(np.sum(data['Z_mask']))} -> {nZ_b} | "
                    f"th'_Core/F0^4={orig_thp/F0**4:.4f} -> {thp_S/F0**4:.4f} | "
                    f"E_neg={orig_E:.4f} -> {E_S:.4f} | cuts killing u in Z: {n_u_killed}/45"
                )
        out[f"r4_{tested_r4}"] = {"u": u.tolist(), "nZ": int(np.sum(Z_mask)), "n_pairs": len(valid_pairs), "has_3": has_3}
        if tested_r4 >= 3:
            break

    # Test 2: r=6 DenseV worst shears from probe7 — find max B_3 size (target m3 = 3 for rate > 3.214, m3 = 4 for rate > 3.317!)
    print("\n  --- r=6 DenseV worst shears from probe7: B_3 extension & Edmonds swaps ---", flush=True)
    for vb_str, vb in [("(1, 3)", (1, 3)), ("(1, 4)", (1, 4)), ("(1, 5)", (1, 5)), ("(1, 6)", (1, 6))]:
        u = np.array(p7["r6_bbad"][vb_str]["min"]["u"], dtype=np.int64)
        v = np.array(list(vb) * 3, dtype=np.int64)
        M = (M0_6 + np.outer(u, v)) % Q
        data = build_soft_tile_and_core(M)
        Z_mask, coords, pows = data["Z_mask"], data["coords"], data["pows"]
        N = data["N"]
        u_idx = int((u % Q) @ pows)
        u_in_Z = bool(Z_mask[u_idx])
        neg_idx = ((-coords) % Q) @ pows
        pos_z = np.array([i for i in range(1, N) if Z_mask[i] and i < int(neg_idx[i])], dtype=np.int64)
        # Greedy randomized search for max B_3 clique inside Z(M) (size m3 = 2, 3, 4)
        rng6 = np.random.default_rng(1660 + vb[1])
        best_B3 = []
        for trial in range(400):
            # Start from u if trial < 100 and u_in_Z, else random z in pos_z
            if trial < 100 and u_in_Z:
                cur = [u.copy()]
            else:
                cur = [coords[int(rng6.choice(pos_z))].copy()]
            cands = pos_z.copy()
            while len(cands) > 0 and len(cur) < 5:
                # Filter cands so that all +-1 linear combinations with cur lie in Z_mask!
                # Build all +-1 combinations of cur
                combs = np.array(list(product([-1, 0, 1], repeat=len(cur))), dtype=np.int64) @ np.array(cur) % Q
                # Check all cands vectorized!
                cand_pts = coords[cands]  # (K, 6)
                ok = np.ones(len(cands), dtype=bool)
                for cmb in combs:
                    idx_plus = ((cand_pts + cmb) % Q) @ pows
                    ok &= Z_mask[idx_plus]
                    if not np.any(ok):
                        break
                cands = cands[ok]
                if len(cands) == 0:
                    break
                pick = coords[int(rng6.choice(cands))].copy()
                cur.append(pick)
            if len(cur) > len(best_B3):
                best_B3 = cur
        print(
            f"  [r=6 v={vb_str}^3 u={u.tolist()}] u_in_Z={u_in_Z}, |Z|={int(np.sum(Z_mask))}, "
            f"max B3 found m3={len(best_B3)} (need 3 for H5-rate, 4 for >th7!)"
        )
        if len(best_B3) >= 2:
            B3 = np.column_stack(best_B3)
            H = np.hstack([np.eye(6, dtype=np.int64), M, B3]) % Q
            m_tot = H.shape[1]
            # Test ALL single-swap cuts (drop 1 col from [I|M] and keep B3[:1], or drop m3 cols)
            # Sample 60 random Edmonds 2-block cuts (drop m3 cols out of m_tot)
            m3 = len(best_B3)
            min_nZ = int(np.sum(Z_mask))
            best_drop = tuple(range(12, m_tot))
            killed_u = 0
            tested_cuts = 0
            all_drops = list(combinations(range(m_tot), m3))
            rng6.shuffle(all_drops)
            for drop in all_drops[:40]:
                S = [c for c in range(m_tot) if c not in drop]
                H_S = H[:, S]
                if gf7_rank_and_rref(H_S)[0] < 6:
                    continue
                tested_cuts += 1
                V_S = (coords @ H_S) % Q
                ok_S = np.all((V_S != 3) & (V_S != 4), axis=1)
                wS = np.zeros(N, dtype=np.float64)
                wS[ok_S] = np.prod(MU_HAT[V_S[ok_S]], axis=1)
                f0_S = np.fft.ifftn(wS.reshape((Q,) * 6)).real.ravel()
                Z_S = f0_S < 1e-10 / N
                nZ_S = int(np.sum(Z_S))
                if not Z_S[u_idx]:
                    killed_u += 1
                if nZ_S < min_nZ:
                    min_nZ = nZ_S
                    best_drop = drop
            print(
                f"    Edmonds 40-sample (m3={m3}): |Z| {int(np.sum(Z_mask))} -> min {min_nZ} "
                f"(drop={best_drop}), cuts killing u in Z: {killed_u}/{tested_cuts}"
            )
            out[f"r6_{vb_str}"] = {
                "u": u.tolist(), "u_in_Z": u_in_Z, "orig_nZ": int(np.sum(Z_mask)),
                "max_m3": m3, "edmonds_min_nZ": min_nZ, "killed_u": f"{killed_u}/{tested_cuts}",
            }
    return out


def main():
    p1 = part1_layer_and_svd_xray_r4()
    p2 = part2_test_multilayer_ansatz()
    p3 = part3_densev_b3_and_edmonds()
    with open(OUT_DIR / "probe2_vector1a_densev_out.json", "w") as f:
        json.dump({"part1_r4_svd": p1, "part2_multilayer": p2, "part3_b3_edmonds": p3}, f, indent=2)
    print("\nSaved probe2_vector1a_densev_out.json")


if __name__ == "__main__":
    main()
