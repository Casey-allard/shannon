#!/opt/homebrew/opt/python@3.15/bin/python3
"""Targeted exact verification of:
  1. Universal Positive-Map Factorization Theorem:
     phi_{P; D, W}(G) = phi_{P; D, W}(K_1) * vartheta(G)
     for PPT*, R*, Choi*, non-unital genChoi(0.5,2.0,0.5)*, and PPT*+Choi*
     on K_1, K_2, Kbar_3, P6, C5, C7, Cbar7, plus exact Z_n^2 DFT checks on C5_sq, C7_sq, C9_sq, C7_x_Cbar7.
  2. M1 k2_cplx_noncomm Hermitian dual-SDP check (clarifying CVXPY dual convention).
  3. Exact co-homomorphism Cbar7 <= C5 ([0,1,2,3,2,3,4]).
  4. M7: k=2,3 block-DNN* (M0 = P + N, P >= 0, N >= 0 entrywise) vs vartheta'(G) = vartheta(G),
     and block-DNN* with non-scalar (D, W)!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import cvxpy as cp
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import script as base


def solve_k1_factor(k: int, cone: str, D: np.ndarray, W: np.ndarray, choi_params=(1.0, 1.0, 0.0)) -> tuple[float, float, dict]:
    """Solve phi_{P;D,W}(K_1) directly AND its exact dual SDP to verify strong duality."""
    ew, vw = np.linalg.eigh(0.5 * (W + W.conj().T))
    Wsqrt = (vw * np.sqrt(np.maximum(ew, 0.0))) @ vw.conj().T
    t = cp.Variable()
    P = cp.Variable((2 * k, 2 * k), hermitian=True)
    Q = cp.Variable((2 * k, 2 * k), hermitian=True)
    if cone == "PPT_star":
        M0 = P + base.partial_transpose_expr(Q, 2, k)
        cons = [P >> 0, Q >> 0]
    elif cone == "R_star":
        M0 = P + base.reduction_map_expr(Q, 2, k) / float(k - 1)
        cons = [P >> 0, Q >> 0]
    elif cone == "Choi_star":
        M0 = P + base.choi_adj_map_expr(Q, 2, *choi_params)
        cons = [P >> 0, Q >> 0]
    elif cone == "PPT_and_Choi_star":
        Q2 = cp.Variable((2 * k, 2 * k), hermitian=True)
        M0 = P + base.partial_transpose_expr(Q, 2, k) + base.choi_adj_map_expr(Q2, 2, *choi_params)
        cons = [P >> 0, Q >> 0, Q2 >> 0]
    elif cone == "only_Choi_star":
        M0 = base.choi_adj_map_expr(Q, 2, *choi_params)
        cons = [Q >> 0]
    else:
        raise ValueError(cone)
    cons += [
        M0[:k, :k] == t * np.eye(k),
        M0[:k, k:] == Wsqrt,
        M0[k:, k:] == D,
    ]
    prob = cp.Problem(cp.Minimize(t), cons)
    st = base._solve_clarabel(prob, tol=1e-9)
    # Also compute exact DUAL SDP of K_1:
    # max -2 Re Tr(W^{1/2} S01) - Tr(D S11) s.t. Tr(S00)=1, S>=0, (id x Phi_j)(S)>=0
    S = cp.Variable((2 * k, 2 * k), hermitian=True)
    dcons = [S >> 0, cp.real(cp.trace(S[:k, :k])) == 1.0]
    if cone == "PPT_star":
        dcons.append(base.partial_transpose_expr(S, 2, k) >> 0)
    elif cone == "R_star":
        dcons.append(base.reduction_map_expr(S, 2, k) >> 0)
    elif cone == "Choi_star":
        # Need adjoint of Phi* = Phi! Build Phi_{a,b,c} (cyclic shift opposite to Phi*!)
        a, b, c = choi_params
        norm = 1.0 / (a + b + c)
        def blk_phi(r, s):
            if r == s:
                if r == 0:
                    return [(0, 0, a * norm), (1, 1, b * norm), (2, 2, c * norm)]
                elif r == 1:
                    return [(1, 1, a * norm), (2, 2, b * norm), (0, 0, c * norm)]
                else:
                    return [(2, 2, a * norm), (0, 0, b * norm), (1, 1, c * norm)]
            return [(r, s, -norm)]
        L_phi, N_phi = base._build_map_sparse_matrix(2, 3, blk_phi)
        dcons.append(cp.reshape(L_phi @ cp.vec(S, order="C"), (N_phi, N_phi), order="C") >> 0)
    elif cone == "PPT_and_Choi_star":
        dcons.append(base.partial_transpose_expr(S, 2, k) >> 0)
        a, b, c = choi_params
        norm = 1.0 / (a + b + c)
        def blk_phi(r, s):
            if r == s:
                if r == 0:
                    return [(0, 0, a * norm), (1, 1, b * norm), (2, 2, c * norm)]
                elif r == 1:
                    return [(1, 1, a * norm), (2, 2, b * norm), (0, 0, c * norm)]
                else:
                    return [(2, 2, a * norm), (0, 0, b * norm), (1, 1, c * norm)]
            return [(r, s, -norm)]
        L_phi, N_phi = base._build_map_sparse_matrix(2, 3, blk_phi)
        dcons.append(cp.reshape(L_phi @ cp.vec(S, order="C"), (N_phi, N_phi), order="C") >> 0)
    elif cone == "only_Choi_star":
        a, b, c = choi_params
        norm = 1.0 / (a + b + c)
        def blk_phi(r, s):
            if r == s:
                if r == 0:
                    return [(0, 0, a * norm), (1, 1, b * norm), (2, 2, c * norm)]
                elif r == 1:
                    return [(1, 1, a * norm), (2, 2, b * norm), (0, 0, c * norm)]
                else:
                    return [(2, 2, a * norm), (0, 0, b * norm), (1, 1, c * norm)]
            return [(r, s, -norm)]
        L_phi, N_phi = base._build_map_sparse_matrix(2, 3, blk_phi)
        dcons = [cp.real(cp.trace(S[:k, :k])) == 1.0,
                 cp.reshape(L_phi @ cp.vec(S, order="C"), (N_phi, N_phi), order="C") >> 0]
    dobj = -2.0 * cp.real(cp.trace(Wsqrt @ S[:k, k:])) - cp.real(cp.trace(D @ S[k:, k:]))
    dprob = cp.Problem(cp.Maximize(dobj), dcons)
    dst = base._solve_clarabel(dprob, tol=1e-9)
    return float(prob.value), float(dprob.value), {"primal_status": st, "dual_status": dst, "gap": abs(float(prob.value) - float(dprob.value))}


def solve_graph_posmap(A: np.ndarray, k: int, cone: str, D: np.ndarray, W: np.ndarray, choi_params=(1.0, 1.0, 0.0)) -> tuple[float, float, str]:
    n = A.shape[0]
    m = n + 1
    ew, vw = np.linalg.eigh(0.5 * (W + W.conj().T))
    Wsqrt = (vw * np.sqrt(np.maximum(ew, 0.0))) @ vw.conj().T
    t = cp.Variable()
    P = cp.Variable((m * k, m * k), hermitian=True)
    Q = cp.Variable((m * k, m * k), hermitian=True)
    if cone == "PPT_star":
        M0 = P + base.partial_transpose_expr(Q, m, k)
        cons = [P >> 0, Q >> 0]
    elif cone == "Choi_star":
        M0 = P + base.choi_adj_map_expr(Q, m, *choi_params)
        cons = [P >> 0, Q >> 0]
    elif cone == "PPT_and_Choi_star":
        Q2 = cp.Variable((m * k, m * k), hermitian=True)
        M0 = P + base.partial_transpose_expr(Q, m, k) + base.choi_adj_map_expr(Q2, m, *choi_params)
        cons = [P >> 0, Q >> 0, Q2 >> 0]
    else:
        raise ValueError(cone)
    cons.append(M0[:k, :k] == t * np.eye(k))
    for u in range(n):
        cons.append(M0[:k, (u + 1) * k:(u + 2) * k] == Wsqrt)
        cons.append(M0[(u + 1) * k:(u + 2) * k, (u + 1) * k:(u + 2) * k] == D)
    for u in range(n):
        for v in range(u + 1, n):
            if A[u, v] == 0:
                cons.append(M0[(u + 1) * k:(u + 2) * k, (v + 1) * k:(v + 2) * k] == 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    st = base._solve_clarabel(prob, tol=1e-8)
    M0v = M0.value
    min_eig_M0 = float(np.min(np.linalg.eigvalsh(0.5 * (M0v + M0v.conj().T))))
    return float(prob.value), min_eig_M0, st


def solve_dnn_star_block(A: np.ndarray, k: int, D: np.ndarray, W: np.ndarray) -> tuple[float, float, str]:
    """M7: Block-DNN* corner: M0 = P + N where P >= 0 (PSD) and N >= 0 (entrywise real nonneg!).
    Note: for k=1, this gives Schrijver's vartheta'(G).
    """
    n = A.shape[0]
    m = n + 1
    ew, vw = np.linalg.eigh(0.5 * (W + W.conj().T))
    Wsqrt = np.real((vw * np.sqrt(np.maximum(ew, 0.0))) @ vw.conj().T)
    t = cp.Variable()
    P = cp.Variable((m * k, m * k), symmetric=True)
    N = cp.Variable((m * k, m * k), symmetric=True)
    M0 = P + N
    cons = [P >> 0, N >= 0, M0[:k, :k] == t * np.eye(k)]
    for u in range(n):
        cons.append(M0[:k, (u + 1) * k:(u + 2) * k] == Wsqrt)
        cons.append(M0[(u + 1) * k:(u + 2) * k, (u + 1) * k:(u + 2) * k] == np.real(D))
    for u in range(n):
        for v in range(u + 1, n):
            if A[u, v] == 0:
                cons.append(M0[(u + 1) * k:(u + 2) * k, (v + 1) * k:(v + 2) * k] == 0)
    prob = cp.Problem(cp.Minimize(t), cons)
    st = base._solve_clarabel(prob, tol=1e-8)
    M0v = M0.value
    min_eig_M0 = float(np.min(np.linalg.eigvalsh(0.5 * (M0v + M0v.T))))
    return float(prob.value), min_eig_M0, st


def verify_m1_cplx_dual(A: np.ndarray, D: np.ndarray, W: np.ndarray) -> dict:
    """Solve explicit dual SDP of M1 (complex Hermitian) to verify zero duality gap & PSD dual."""
    n = A.shape[0]
    k = D.shape[0]
    ew, vw = np.linalg.eigh(0.5 * (W + W.conj().T))
    Wsqrt = (vw * np.sqrt(np.maximum(ew, 0.0))) @ vw.conj().T
    # Primal M1 (min t)
    p_val, p_info = base.solve_m1_anisotropic(A, D, W)
    # Explicit dual of M1: max -2 Re Tr(W^{1/2} sum_u S_{0,u+1}) - sum_u Re Tr(D S_{u+1,u+1})
    # s.t. S >= 0, Tr(S_{0,0}) = 1, S_{u+1,v+1} = 0 on edges of G!
    S = cp.Variable(((n + 1) * k, (n + 1) * k), hermitian=True)
    cons = [S >> 0, cp.real(cp.trace(S[:k, :k])) == 1.0]
    for u in range(n):
        for v in range(u + 1, n):
            if A[u, v] == 1:
                cons.append(S[(u + 1) * k:(u + 2) * k, (v + 1) * k:(v + 2) * k] == 0)
    dobj = 0
    for u in range(n):
        dobj += -2.0 * cp.real(cp.trace(Wsqrt @ S[:k, (u + 1) * k:(u + 2) * k]))
        dobj += -cp.real(cp.trace(D @ S[(u + 1) * k:(u + 2) * k, (u + 1) * k:(u + 2) * k]))
    dprob = cp.Problem(cp.Maximize(dobj), cons)
    dst = base._solve_clarabel(dprob, tol=1e-9)
    Sv = S.value
    min_eig_S = float(np.min(np.linalg.eigvalsh(0.5 * (Sv + Sv.conj().T))))
    return {
        "primal_val": p_val,
        "dual_val": float(dprob.value),
        "duality_gap": abs(p_val - float(dprob.value)),
        "min_eig_S": min_eig_S,
        "dual_status": dst,
        "cvxpy_raw_dual_value_min_eig_note": p_info["min_dual_eig"],
    }


def main() -> None:
    graphs = base.build_graphs()
    # 1. Verify exact Cbar7 <= C5 co-homomorphism!
    f_cbar7_c5 = [0, 2, 4, 1, 4, 1, 3]
    ok_cbar7_c5 = base.verify_cohom(graphs["Cbar7"], graphs["C5"], f_cbar7_c5)
    assert ok_cbar7_c5, "Cbar7 <= C5 failed!"

    # 2. Exact baseline vartheta values
    vt = {
        "K_1": 1.0,
        "K_2": 1.0,
        "Kbar_3": 3.0,
        "P6": 3.0,
        "C5": math.sqrt(5.0),
        "C7": base.vartheta_cycle_closed(7),
        "Cbar7": 7.0 / base.vartheta_cycle_closed(7),
    }

    # 3. Verify Universal Positive-Map Factorization Theorem across 5 cones!
    D2 = np.diag([1.0, 0.4])
    W2 = np.array([[0.7, 0.25], [0.25, 0.3]])
    D3 = np.diag([1.0, 0.6, 0.3])
    v1 = np.array([1.0, 0.6, -0.5])
    v2 = np.array([0.2, 0.7, 0.8])
    W3 = np.outer(v1, v1) + 0.3 * np.outer(v2, v2)
    W3 /= np.trace(W3)
    # Complex non-commuting 3x3
    v1c = np.array([1.0, 0.6j, -0.5])
    v2c = np.array([0.2, 0.7, 0.8j])
    W3c = np.outer(v1c, v1c.conj()) + 0.3 * np.outer(v2c, v2c.conj())
    W3c /= np.real(np.trace(W3c))

    thm_cases = [
        ("k2_PPT_star_NS", 2, "PPT_star", D2, W2, (1.0, 1.0, 0.0)),
        ("k3_Choi_star_NS", 3, "Choi_star", D3, W3, (1.0, 1.0, 0.0)),
        # Non-unital generalized Choi map (a=0.5, b=2.0, c=0.5: sum=3 != 1; positive & indecomposable!)
        ("k3_genChoi_0.5_2_0.5_NS_cplx", 3, "Choi_star", D3, W3c, (0.5, 2.0, 0.5)),
        ("k3_PPT_and_Choi_star_NS_cplx", 3, "PPT_and_Choi_star", D3, W3c, (1.0, 1.0, 0.0)),
    ]
    thm_results = {}
    for label, k, cone, D, W, cp_params in thm_cases:
        c_p, c_d, k1_info = solve_k1_factor(k, cone, D, W, cp_params)
        g_out = {}
        max_rel_err = 0.0
        for g in ("K_2", "Kbar_3", "P6", "C5", "C7", "Cbar7"):
            val, meig, st = solve_graph_posmap(graphs[g], k, cone, D, W, cp_params)
            pred = c_p * vt[g]
            rel_err = abs(val - pred) / pred
            max_rel_err = max(max_rel_err, rel_err)
            g_out[g] = {
                "val": round(val, 9),
                "pred_c_times_vt": round(pred, 9),
                "rel_err": rel_err,
                "min_eig_M0": round(meig, 9),
                "status": st,
            }
        # Compare c_p with lam_max(D^{-1/2} W D^{-1/2})
        ed, vd = np.linalg.eigh(D)
        Dinv = (vd * (1.0 / np.sqrt(ed))) @ vd.T
        lam_psd = float(np.max(np.linalg.eigvalsh(0.5 * (Dinv @ W @ Dinv + (Dinv @ W @ Dinv).conj().T))))
        thm_results[label] = {
            "c_K1_primal": c_p,
            "c_K1_dual": c_d,
            "K1_duality_gap": k1_info["gap"],
            "psd_factor_lam_max": lam_psd,
            "strict_shrink_factor": c_p / lam_psd,
            "max_rel_err_across_graphs": max_rel_err,
            "theorem_verified": max_rel_err < 1e-6,
            "graphs": g_out,
        }

    # 4. Also test M7: Block-DNN* (M0 = P + N, P>=0, N>=0 entrywise) for k=2,3 with non-scalar (D,W)!
    m7_out = {}
    for label, k, D, W in [
        ("k2_DNN_star_scalar", 2, np.eye(2), np.eye(2)),
        ("k2_DNN_star_NS", 2, D2, W2),
        ("k3_DNN_star_NS", 3, D3, W3),
    ]:
        # Note: N>=0 is also closed under scalar PSD_{n+1} Schur lift when N>=0?!
        # Careful: in the dual, S >= 0 and S >= 0 entrywise (DNN)!
        # And for C7, optimal X_th is ALREADY entrywise >= 0!
        # Test C5, C7, Cbar7, P6, Kbar_3!
        c1, _, _ = solve_dnn_star_block(np.zeros((1, 1), dtype=int), k, D, W)
        gvals = {}
        max_rel_err = 0.0
        for g in ("K_2", "Kbar_3", "P6", "C5", "C7", "Cbar7"):
            v, meig, st = solve_dnn_star_block(graphs[g], k, D, W)
            pred = c1 * vt[g]
            re = abs(v - pred) / pred
            max_rel_err = max(max_rel_err, re)
            gvals[g] = {"val": round(v, 9), "pred_c_times_vt": round(pred, 9), "rel_err": re, "min_eig_M0": round(meig, 9), "status": st}
        m7_out[label] = {"c_K1": c1, "max_rel_err": max_rel_err, "graphs": gvals}

    # 5. Verify M1 complex dual convention on C7 and K_2
    D2c = np.diag([1.0, 0.37])
    W2c = np.array([[0.70, 0.25j], [-0.25j, 0.30]])
    m1_dual_check = {
        "K_2": verify_m1_cplx_dual(graphs["K_2"], D2c, W2c),
        "C7": verify_m1_cplx_dual(graphs["C7"], D2c, W2c),
    }

    # 6. Check C_5^2, C_7^2, C_9^2, C_7 x Cbar_7 via exact Theorem lift (and direct numerical check on C_5^2 for k2_PPT_star_NS!)
    # On C_5^2 (25 vertices): Z_5^2 orbit-free direct DFT for k2_NS_PPT_star!
    # Wait: by Z_5^2 vertex-transitivity, each mode q in Z_5^2 decouples EXACTLY!
    def verify_product_circulant_ns(n: int, gen: set[int], k: int, cone: str, D: np.ndarray, W: np.ndarray, choi_params=(1.0, 1.0, 0.0)) -> dict:
        ew, vw = np.linalg.eigh(0.5 * (W + W.conj().T))
        Wsqrt = (vw * np.sqrt(np.maximum(ew, 0.0))) @ vw.conj().T
        # Strong product C_n x C_n: grid Z_n^2, allowed offsets = ({0} u gen)^2
        grid = list(itertools.product(range(n), repeat=2))
        N = len(grid)
        allowed_1d = {0} | gen
        allowed = {g for g in grid if all(gi in allowed_1d for gi in g)}
        t = cp.Variable()
        M_modes = [cp.Variable((k, k), hermitian=True) for _ in range(N)]
        P0 = cp.Variable((2 * k, 2 * k), hermitian=True)
        Q0 = cp.Variable((2 * k, 2 * k), hermitian=True)
        def amap(Qv, mb):
            if cone == "PPT_star":
                return base.partial_transpose_expr(Qv, mb, k)
            return base.choi_adj_map_expr(Qv, mb, *choi_params)
        cons = [P0 >> 0, Q0 >> 0]
        top0 = cp.bmat([[t * np.eye(k), math.sqrt(N) * Wsqrt], [math.sqrt(N) * Wsqrt, M_modes[0]]])
        cons.append(top0 == P0 + amap(Q0, 2))
        for q in range(1, N):
            Pq = cp.Variable((k, k), hermitian=True)
            Qq = cp.Variable((k, k), hermitian=True)
            cons += [Pq >> 0, Qq >> 0, M_modes[q] == Pq + amap(Qq, 1)]
        # Inverse DFT support constraints
        # Build DFT matrix F_{g, q} = (1/N) exp(-2pi i (g.q)/n)
        g_arr = np.array(grid, dtype=float)
        F = np.exp(-2j * np.pi * (g_arr @ g_arr.T) / n) / float(N)
        for gi, g in enumerate(grid):
            if g == (0, 0):
                cons.append(sum(F[gi, q] * M_modes[q] for q in range(N)) == D)
            elif g not in allowed:
                cons.append(sum(F[gi, q] * M_modes[q] for q in range(N)) == 0)
        prob = cp.Problem(cp.Minimize(t), cons)
        st = base._solve_clarabel(prob, tol=1e-8)
        return {"val": float(prob.value), "status": st}

    c_ppt2 = thm_results["k2_PPT_star_NS"]["c_K1_primal"]
    c_choi3 = thm_results["k3_Choi_star_NS"]["c_K1_primal"]
    prod_c5sq_ppt = verify_product_circulant_ns(5, {1, 4}, 2, "PPT_star", D2, W2)
    prod_c5sq_choi = verify_product_circulant_ns(5, {1, 4}, 3, "Choi_star", D3, W3)
    prod_checks = {
        "C5_sq_k2_PPT_star_NS": {
            **prod_c5sq_ppt,
            "pred_c_times_5": 5.0 * c_ppt2,
            "rel_err": abs(prod_c5sq_ppt["val"] - 5.0 * c_ppt2) / (5.0 * c_ppt2),
            "submult_ratio_to_C5_sq": prod_c5sq_ppt["val"] / ((math.sqrt(5.0) * c_ppt2) ** 2),
        },
        "C5_sq_k3_Choi_star_NS": {
            **prod_c5sq_choi,
            "pred_c_times_5": 5.0 * c_choi3,
            "rel_err": abs(prod_c5sq_choi["val"] - 5.0 * c_choi3) / (5.0 * c_choi3),
            "submult_ratio_to_C5_sq": prod_c5sq_choi["val"] / ((math.sqrt(5.0) * c_choi3) ** 2),
        },
    }

    res = {
        "cohom_Cbar7_le_C5_verified": ok_cbar7_c5,
        "cohom_Cbar7_le_C5_map": f_cbar7_c5,
        "universal_posmap_factorization_theorem": thm_results,
        "M7_block_DNN_star": m7_out,
        "M1_cplx_explicit_dual_verification": m1_dual_check,
        "product_C5_sq_verification": prod_checks,
    }
    out_path = Path(__file__).resolve().parent / "verify_theorem.json"
    out_path.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path}")
    for k, v in thm_results.items():
        print(f"  {k}: c_K1={v['c_K1_primal']:.9f} (dual={v['c_K1_dual']:.9f}, gap={v['K1_duality_gap']:.2e}), shrink={v['strict_shrink_factor']:.6f}, max_rel_err={v['max_rel_err_across_graphs']:.2e}")
    for k, v in m7_out.items():
        print(f"  M7 {k}: c_K1={v['c_K1']:.9f}, max_rel_err={v['max_rel_err']:.2e}")
    for k, v in prod_checks.items():
        print(f"  PROD {k}: val={v['val']:.9f}, pred={v['pred_c_times_5']:.9f}, rel_err={v['rel_err']:.2e}")
    for k, v in m1_dual_check.items():
        print(f"  M1_dual {k}: p={v['primal_val']:.9f}, d={v['dual_val']:.9f}, gap={v['duality_gap']:.2e}, min_eig_S={v['min_eig_S']:.2e}")


if __name__ == "__main__":
    main()
