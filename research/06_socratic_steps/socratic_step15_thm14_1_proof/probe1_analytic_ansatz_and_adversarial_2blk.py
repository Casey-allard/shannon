r"""Step 15 — Probe 1:
  1. Test low-parameter analytic Core dual families y(xi) = w(xi) * alpha(xi) in Theorem 14.1:
       - 1-param noise operator: r(xi) = 1 - rho^(w1 + w2)
       - 2-param anisotropic-Lee product: r(xi) = 1 - rho1^w1 * rho2^w2
       - Full radial (w1, w2) table: O(r^2) params
       - Coordinate-linear LinCoord: r(xi) = c0 + sum_j (a_j 1_{|xi_j|=1} + b_j 1_{|xi_j|=2})  (O(r) params!)
       - Coordinate-product: y(xi) = c * prod_j g_j(|xi_j|)  (O(r) params!)
     Compare DIRECTLY against exact full Theorem 14.1 (and exact Schrijver Core) on r=2,4,5,6!
  2. Adversarial 2-block reality check:
       - Measure th_219_ORIG (r=6) and Stage 40 DenseV shears M_H5^t + u v^T (r=4, 6) BEFORE Edmonds!
       - Fast adversarial search minimizing E_neg(M) over edge-free 2-block M at r=3, 4!
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize

Q = 7
BETA0 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VBAR7 = 7.0 / TH7
F0 = 7.0 / (VBAR7 * VBAR7)

TRACK1_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step14_triad/track1_core_l1")
OUT_DIR = Path("/home/callard/shannon/research/06_socratic_steps/socratic_step15_thm14_1_proof")
sys.path.insert(0, str(TRACK1_DIR))
from exp1_attack1a_l2l4_tiling_xray import build_soft_tile_and_core, gf7_rank_and_rref


def exact_huber_and_schrijver_core(M: np.ndarray):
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

    g0 = np.full(len(pos_z), F0r / float(N))
    opt = minimize(
        huber_obj_grad,
        g0,
        jac=True,
        method="L-BFGS-B",
        bounds=[(0.0, None)] * len(pos_z),
        options={"maxiter": 2000, "ftol": 1e-15, "gtol": 1e-12},
    )
    V_exact = (F0r - 1.0) - float(opt.fun)
    E_neg = (F0r - 1.0) / V_exact
    u_opt = 1.0 + C_cz @ opt.x
    y_pos = pos_cw * np.maximum(0.0, 1.0 - u_opt)
    eps = max(0.0, float(np.max(1.0 + C_cz.T @ y_pos)))
    y_cert = y_pos / (1.0 - eps)
    dir_F = (1.0 + float(np.sum(2.0 * y_cert))) / F0r
    cs_F = (1.0 + math.sqrt((F0r - 1.0) * V_exact)) / F0r
    return data, pos_z, pos_ci, pos_cw, C_cz, w2, V_exact, E_neg, cs_F, dir_F


def eval_test_function_r(r_vec: np.ndarray, pos_cw: np.ndarray, C_cz: np.ndarray, F0r: float) -> tuple[float, float]:
    """Given any r_vec (length n_c), applies our exact 1-line unconstrained test-function bound:
       q = w * r, Q(z) = C_cz^T q, m = min_Z Q(z), R = max(r),
       y = w * (1 - (r + m)/(R + m)) >= 0, 1 + C^T y <= 0 on Z!
       Returns (F_direct_ub, F_thm14_1_CS_ub). If numerator <= 0, returns (1.0, 1.0).
    """
    q = pos_cw * r_vec
    Q_on_Z = C_cz.T @ q
    m = float(np.min(Q_on_Z))
    Q0 = float(np.sum(2.0 * q))
    num = Q0 + (F0r - 1.0) * m
    if num <= 1e-12:
        return 1.0, 1.0
    R = float(np.max(r_vec))
    den = R + m
    if den <= 1e-12:
        return 1.0, 1.0
    # Direct Schrijver bound (exact!)
    F_dir = (F0r - num / den) / F0r
    # Optimal Huber-L2 scale alpha in [0, 1/den] minimizing sum w2 * (1 - alpha*(r + m))^2
    rm = r_vec + m
    w2 = 2.0 * pos_cw
    s1 = float(np.sum(w2 * rm))  # == num
    s2 = float(np.sum(w2 * (rm * rm)))
    alpha_opt = min(1.0 / den, s1 / max(s2, 1e-15))
    V_ub = float(np.sum(w2 * ((1.0 - alpha_opt * rm) ** 2)))
    F_cs = (1.0 + math.sqrt((F0r - 1.0) * V_ub)) / F0r
    return F_dir, F_cs


def test_ansatz_families(label: str, M: np.ndarray) -> dict:
    data, pos_z, pos_ci, pos_cw, C_cz, w2, V_exact, E_neg, cs_F_exact, dir_F_exact = exact_huber_and_schrijver_core(M)
    r = data["r"]
    F0r = F0**r
    coords = data["coords"]
    xi_a = coords[pos_ci]
    xi_b = (xi_a @ M) % Q
    v2r = np.hstack([xi_a, xi_b])
    w1 = np.sum((v2r == 1) | (v2r == 6), axis=1).astype(np.float64)
    w2_cnt = np.sum((v2r == 2) | (v2r == 5), axis=1).astype(np.float64)
    hwt = w1 + w2_cnt

    # 1. Derivative r(xi) = w_H(xi) (and -w_H(xi))
    f_wt_pos = eval_test_function_r(hwt, pos_cw, C_cz, F0r)
    f_wt_neg = eval_test_function_r(-hwt, pos_cw, C_cz, F0r)
    f_wt = min(f_wt_pos, f_wt_neg)

    # 2. 1-param noise operator r(xi) = 1 - rho^hwt (grid over rho in (0, 2))
    best_rho = (1.0, 1.0, 1.0)
    for rho in np.concatenate([np.linspace(0.1, 0.99, 40), np.linspace(1.01, 2.0, 30)]):
        for sgn in (1.0, -1.0):
            r_vec = sgn * (1.0 - (rho ** hwt))
            fd, fc = eval_test_function_r(r_vec, pos_cw, C_cz, F0r)
            if fd < best_rho[0]:
                best_rho = (fd, fc, float(sgn * rho))

    # 3. 2-param product r(xi) = sgn * (1 - rho1^w1 * rho2^w2)
    best_2p = (1.0, 1.0, (1.0, 1.0))
    for rho1 in [0.5, 0.7, 0.85, 0.95, 1.0, 1.1, 1.3, 1.6]:
        for rho2 in [0.2, 0.5, 0.75, 0.95, 1.0, 1.2, 1.6, 2.2]:
            for sgn in (1.0, -1.0):
                r_vec = sgn * (1.0 - (rho1 ** w1) * (rho2 ** w2_cnt))
                fd, fc = eval_test_function_r(r_vec, pos_cw, C_cz, F0r)
                if fd < best_2p[0]:
                    best_2p = (fd, fc, (rho1, rho2, sgn))

    # 4. Exact LP over FULL RADIAL (w1, w2) subspace: y(xi) = w(xi) * alpha[type(xi)] >= 0, 1 + C^T y <= 0 on Z!
    pairs = sorted(set(zip(w1.astype(int).tolist(), w2_cnt.astype(int).tolist())))
    p_idx = {p: k for k, p in enumerate(pairs)}
    n_rad = len(pairs)
    B_rad = np.zeros((len(pos_ci), n_rad), dtype=np.float64)
    for i, (a, b) in enumerate(zip(w1.astype(int).tolist(), w2_cnt.astype(int).tolist())):
        B_rad[i, p_idx[(a, b)]] = pos_cw[i]
    # LP: min sum_{k} (2 * sum_{i in k} w_i) alpha_k  s.t.  (C_cz^T B_rad) alpha <= -1, alpha >= 0
    c_rad = 2.0 * np.sum(B_rad, axis=0)
    A_rad = C_cz.T @ B_rad
    res_rad = linprog(c_rad, A_ub=A_rad, b_ub=-np.ones(len(pos_z)), bounds=(0.0, None), method="highs")
    F_rad_lp = (1.0 + float(res_rad.fun)) / F0r if res_rad.success else 1.0

    # 5. Exact LP over COORDINATE-LINEAR (LinCoord) subspace:
    #    y(xi) = w(xi) * (a0 + sum_{j=1}^{2r} (a_{j,1} 1_{|xi_j|=1} + a_{j,2} 1_{|xi_j|=2})) >= 0!
    #    Wait: with nonnegativity enforced at EVERY Core xi! (4r + 1 variables!)
    n_lin = 1 + 4 * r
    Phi_lin = np.zeros((len(pos_ci), n_lin), dtype=np.float64)
    Phi_lin[:, 0] = 1.0
    for j in range(2 * r):
        Phi_lin[:, 1 + 2 * j] = ((v2r[:, j] == 1) | (v2r[:, j] == 6)).astype(np.float64)
        Phi_lin[:, 1 + 2 * j + 1] = ((v2r[:, j] == 2) | (v2r[:, j] == 5)).astype(np.float64)
    B_lin = pos_cw[:, None] * Phi_lin  # (n_c, n_lin)
    c_lin = 2.0 * np.sum(B_lin, axis=0)
    # Constraints: (C_cz^T B_lin) theta <= -1  AND  -Phi_lin theta <= 0 (so y >= 0 on ALL Core!)
    A_ub_lin = np.vstack([C_cz.T @ B_lin, -Phi_lin])
    b_ub_lin = np.concatenate([-np.ones(len(pos_z)), np.zeros(len(pos_ci))])
    res_lin = linprog(c_lin, A_ub=A_ub_lin, b_ub=b_ub_lin, bounds=(None, None), method="highs")
    F_lin_lp = (1.0 + float(res_lin.fun)) / F0r if res_lin.success else 1.0

    # 6. Exact LP over PAIRWISE-QUADRATIC (PairQuad) on Core:
    #    Wait: for r <= 4 (8 coords, 1 + 16 + C(8,2)*4? Just binary indicators 1_{xi_j != 0} pairs = 1 + 4r + C(2r,2)!)
    #    Test PairQuad with indicators (1_{|xi_j|=1}, 1_{|xi_j|=2}) plus pairwise products 1_{xi_j != 0} * 1_{xi_k != 0}!
    nz = (v2r != 0).astype(np.float64)
    pair_cols = []
    for j in range(2 * r):
        for k in range(j + 1, 2 * r):
            pair_cols.append(nz[:, j] * nz[:, k])
    Phi_pq = np.hstack([Phi_lin, np.column_stack(pair_cols)]) if pair_cols else Phi_lin
    B_pq = pos_cw[:, None] * Phi_pq
    c_pq = 2.0 * np.sum(B_pq, axis=0)
    A_ub_pq = np.vstack([C_cz.T @ B_pq, -Phi_pq])
    b_ub_pq = np.concatenate([-np.ones(len(pos_z)), np.zeros(len(pos_ci))])
    res_pq = linprog(c_pq, A_ub=A_ub_pq, b_ub=b_ub_pq, bounds=(None, None), method="highs")
    F_pq_lp = (1.0 + float(res_pq.fun)) / F0r if res_pq.success else 1.0

    # 7. Exact full Schrijver Core LP for reference
    res_full = linprog(w2, A_ub=C_cz.T, b_ub=-np.ones(len(pos_z)), bounds=(0.0, None), method="highs")
    F_full_lp = (1.0 + float(res_full.fun)) / F0r if res_full.success else 1.0

    print(
        f"  {label:18s} r={r} | FullLP={F_full_lp:.4f} HubDir={dir_F_exact:.4f} HubCS={cs_F_exact:.4f} | "
        f"1p-wt={f_wt[0]:.4f} 1p-rho={best_rho[0]:.4f} 2p-prod={best_2p[0]:.4f} | "
        f"RadLP({n_rad:2d})={F_rad_lp:.4f} LinLP({n_lin:2d})={F_lin_lp:.4f} PQLP({Phi_pq.shape[1]:2d})={F_pq_lp:.4f}",
        flush=True,
    )
    return {
        "label": label,
        "r": r,
        "E_neg": E_neg,
        "F_full_lp": F_full_lp,
        "F_huber_dir": dir_F_exact,
        "F_huber_cs": cs_F_exact,
        "F_1p_wt": f_wt[0],
        "F_1p_rho": best_rho[0],
        "F_2p_prod": best_2p[0],
        "F_rad_lp": F_rad_lp,
        "n_rad": n_rad,
        "F_lin_lp": F_lin_lp,
        "n_lin": n_lin,
        "F_pq_lp": F_pq_lp,
        "n_pq": int(Phi_pq.shape[1]),
    }


def is_edge_free_2blk(M: np.ndarray) -> bool:
    r = M.shape[0]
    from itertools import product
    B = np.array(list(product([-1, 0, 1], repeat=r)), dtype=np.int64)
    # Remove 0 row
    nz = np.any(B != 0, axis=1)
    B = B[nz]
    A = (-B @ M.T) % Q  # a + M b = 0 => a = -M b (rows are b^T, so (M b)^T = b^T M^T)
    # Check if any row of A is in {-1, 0, 1}^r = {0, 1, 6}^r
    in_edge = np.all((A == 0) | (A == 1) | (A == 6), axis=1)
    return not bool(np.any(in_edge))


def adversarial_2blk_check():
    print("\n=== 2. ADVERSARIAL 2-BLOCK CHECK (th_219_ORIG, DenseV shears, & r=3,4 min E_neg) ===", flush=True)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41d_th219_climb_out.json") as f:
        j41d = json.load(f)
    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    M_th219_orig = np.array(c219["M"], dtype=np.int64) % Q
    # Solve Huber-L2 on th_219_ORIG (|Z|=12,950, |Core|~2,000 - fast with L-BFGS-B!)
    _, _, _, _, _, _, V219, E219, cs219, dir219 = exact_huber_and_schrijver_core(M_th219_orig)
    print(f"  th_219_ORIG (r=6): E_neg={E219:.5f} (rt={E219**(1/6):.5f}), HubCS={cs219:.5f} (rt={cs219**(1/6):.5f}), HubDir={dir219:.5f}", flush=True)

    # Check Stage 40 DenseV shears M_H5^t + u v^T at r=4 and r=6!
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    for t in [2, 3]:
        r = 2 * t
        M0 = np.kron(np.eye(t, dtype=np.int64), M_H5) % Q
        v = np.array([1, 3] * t, dtype=np.int64) % Q
        rng = np.random.default_rng(1500 + r)
        found = []
        for _ in range(400):
            u = rng.integers(1, Q, size=r)
            M = (M0 + np.outer(u, v)) % Q
            if gf7_rank_and_rref(M)[0] == r and is_edge_free_2blk(M):
                _, pos_z, _, _, _, _, V, E, csF, dirF = exact_huber_and_schrijver_core(M)
                found.append((E, 2 * len(pos_z), csF, dirF, u.tolist()))
                if len(found) >= 6:
                    break
        found.sort(key=lambda x: x[0])
        print(f"  DenseV M_H5^{t}+u*[1,3,...] (r={r}): tested {len(found)} EF shears -> min E_neg={found[0][0]:.4f} (rt={found[0][0]**(1/r):.4f}, |Z|={found[0][1]}, HubCS={found[0][2]:.4f}, HubDir={found[0][3]:.4f}); max E_neg={found[-1][0]:.4f}", flush=True)

    # Adversarial SA minimizing E_neg(M) over ALL edge-free 2-block matrices M at r=3 and r=4!
    for r in [3, 4]:
        rng = np.random.default_rng(1555 + r)
        # Seed with known hard matrix
        if r == 3:
            best_M = np.array([[3, 6, 6], [1, 3, 6], [1, 1, 3]], dtype=np.int64) % Q
        else:
            with open("/home/callard/shannon/research/05_exact_theta_stages/stage41_las2_decision_spectral_and_u_dual/phase1_moves/scripts/m4_wp41_fmax6_census_out.json") as f:
                best_M = np.array(json.load(f)["S41_11_r4_audit"]["M"], dtype=np.int64) % Q
        assert is_edge_free_2blk(best_M)
        _, pz, _, _, _, _, _, best_E, best_cs, best_dir = exact_huber_and_schrijver_core(best_M)
        cur_M, cur_E = best_M.copy(), best_E
        best_nZ = 2 * len(pz)
        n_eval = 0
        for step in range(250):
            cand = cur_M.copy()
            i, j = int(rng.integers(0, r)), int(rng.integers(0, r))
            cand[i, j] = (int(cand[i, j]) + int(rng.integers(1, Q))) % Q
            if gf7_rank_and_rref(cand)[0] < r or not is_edge_free_2blk(cand):
                continue
            n_eval += 1
            _, pz, _, _, _, _, _, E, csF, dirF = exact_huber_and_schrijver_core(cand)
            if E < cur_E or rng.random() < math.exp((cur_E - E) / 0.01):
                cur_M, cur_E = cand, E
                if E < best_E:
                    best_E, best_M, best_nZ, best_cs, best_dir = E, cand.copy(), 2 * len(pz), csF, dirF
        print(
            f"  Adversarial 2-blk min E_neg (r={r}, {n_eval} EF evals): "
            f"best E_neg={best_E:.5f} (rt={best_E**(1/r):.5f}), |Z|={best_nZ}, HubCS={best_cs:.5f}, HubDir={best_dir:.5f}",
            flush=True,
        )
        print(f"    M_best = {best_M.tolist()}", flush=True)


def main():
    print("=== 1. LOW-PARAMETER ANALYTIC ANSATZ FAMILIES ON CORE (r = 2, 4, 5, 6) ===", flush=True)
    M_H5 = np.array([[1, 1], [2, 4]], dtype=np.int64)
    M_H5_2 = np.kron(np.eye(2, dtype=np.int64), M_H5)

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
    H_exp5_r4 = np.array(j_exp5["r4_minimax_champ"]["H"], dtype=np.int64) % Q
    M_exp5_r4 = cut_M(H_exp5_r4, j_exp5["r4_minimax_champ"]["info"]["best_I3"])
    M_y5 = negacyc([3, 6, 6, 0, 6])
    M_y6 = negacyc([3, 6, 6, 0, 6, 0])
    c219 = next(c for c in j41d["ultra_certified"] if c["label"] == "th_219")
    H_th219 = np.hstack([np.eye(6, dtype=np.int64), np.array(c219["M"], dtype=np.int64), np.array(b3_map["WP41D_th_219_GLOBAL_CHAMP_r6"], dtype=np.int64).T]) % Q
    M_th219_edm = cut_M(H_th219, [0, 3, 10])
    bmap = {c["label"]: c for c in j41b["certified_r6_champions"]}
    H_trkc = np.hstack([np.eye(6, dtype=np.int64), np.array(bmap["trkC2_187"]["M"], dtype=np.int64), np.array(b3_map["WP41B_trkC2_187_r6"], dtype=np.int64).T]) % Q
    M_trkc_edm = cut_M(H_trkc, [3, 7, 13])

    out = []
    for lab, M in [
        ("M_H5_r2", M_H5),
        ("M_H5_oplus2_r4", M_H5_2),
        ("S41_11_ORIG_r4", M_s41),
        ("S41_11_Edm26_r4", M_s41_edm),
        ("exp5_r4_minimax", M_exp5_r4),
        ("Y5_neg_r5", M_y5),
        ("Y6_neg_r6", M_y6),
        ("trkC2_187_Edm_r6", M_trkc_edm),
        ("th_219_Edm0310_r6", M_th219_edm),
    ]:
        out.append(test_ansatz_families(lab, M))

    adversarial_2blk_check()
    with open(OUT_DIR / "probe1_out.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
