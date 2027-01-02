#!/usr/bin/env python3
"""Move 154 DNA/Genomics Scout — Prototype 2B:
Massively Cross-Linked Watson-Crick Supergraphs H = G + E_+ <=_co C_7^{box 2} via
Iterative Reweighted L1-Sparsity Pursuit on F_G (maximizing simultaneous zero non-edges!)
+ Exact Complement Polarity (G_43_bar, K_42_bar) + Diploid/Twin-Masked Vertex Check
for H2 Dual-Face Breakout (dim W_H^{Aut} > 0 on active support AND irrational ratio!).

Runs strictly single-threaded locally with CLARABEL (N <= 50 << 500).
"""
from __future__ import annotations

import json
import math
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np

# Import helper functions cleanly from proto2
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import dna_proto2_watson_crick_h2_dual_face as p2

CAMPAIGN_DIR = Path(
    "research/08_open_exploration/2027-01-02_move154-three-door-invention-teams"
)
OUT_JSON = CAMPAIGN_DIR / "data/dna_proto2b_h2_sparse_crosslink_and_polarity.json"
THETA_C7_SQ = p2.THETA_C7_SQ


def solve_primal_th_safe(A: np.ndarray, tol: float = 1e-9) -> tuple[float, np.ndarray, np.ndarray, str]:
    n = A.shape[0]
    M = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [M >> 0, M[0, 0] == 1.0]
    for i in range(n):
        cons.append(M[i + 1, i + 1] == M[0, i + 1])
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(M[edges[:, 0] + 1, edges[:, 1] + 1] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(M[0, 1:])), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    val = float(prob.value)
    Mval = np.array(M.value, dtype=float)
    Mval = 0.5 * (Mval + Mval.T)
    return val, Mval[0, 1:].copy(), Mval, str(prob.status)


def reweighted_l1_crosslink_pursuit(A: np.ndarray, target_vt: float, label: str, n_iters: int = 5, seed: int = 11) -> dict:
    """Find a maximally sparse optimal primal matrix M in F_G via iterative reweighted L1
    minimization on non-edges of G, add all near-zero non-edges as Watson-Crick cross-links E_+,
    re-verify exact vartheta(G + E_+) == target_vt, and compute exact dim(W_{G+E_+})!"""
    n = A.shape[0]
    ne = np.argwhere(np.triu(1 - A - np.eye(n, dtype=np.int8), k=1) == 1)
    m_ne = len(ne)
    rng = np.random.default_rng(seed)
    # Slightly randomized initial weights break symmetry (targeting asymmetric / Aut-free supergraphs!)
    weights = 1.0 + 0.05 * rng.random(m_ne)

    M_cur = None
    for it in range(n_iters):
        M = cp.Variable((n + 1, n + 1), symmetric=True)
        T = cp.Variable(m_ne, nonneg=True)
        cons = [M >> 0, M[0, 0] == 1.0, cp.sum(M[0, 1:]) >= target_vt - 1e-8]
        for i in range(n):
            cons.append(M[i + 1, i + 1] == M[0, i + 1])
        edges = np.argwhere(np.triu(A, k=1) == 1)
        if len(edges) > 0:
            cons.append(M[edges[:, 0] + 1, edges[:, 1] + 1] == 0)
        ne_vals = M[ne[:, 0] + 1, ne[:, 1] + 1]
        cons.append(ne_vals <= T)
        cons.append(-ne_vals <= T)
        prob = cp.Problem(cp.Minimize(weights @ T), cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        if M.value is None:
            break
        M_cur = np.array(M.value, dtype=float)
        M_cur = 0.5 * (M_cur + M_cur.T)
        abs_ne = np.abs(M_cur[ne[:, 0] + 1, ne[:, 1] + 1])
        n_zeros = int(np.sum(abs_ne < 1e-5))
        # Reweight (Candes-Wakin-Boyd)
        weights = 1.0 / (abs_ne + 1e-3)
        weights /= np.mean(weights)
        print(f"  [{label}] IRL1 iter {it+1}: zeros(<1e-5)={n_zeros}/{m_ne}, min_x={M_cur[0,1:].min():.5f}")

    assert M_cur is not None
    abs_ne = np.abs(M_cur[ne[:, 0] + 1, ne[:, 1] + 1])
    # Try multiple thresholds to find the largest EXACTLY tight cross-link set E_+!
    best_tight = None
    for thresh in (1e-4, 1e-5, 1e-6):
        sel = np.where(abs_ne < thresh)[0]
        if len(sel) == 0:
            continue
        A_plus = A.copy()
        for idx in sel:
            u, v = int(ne[idx, 0]), int(ne[idx, 1])
            A_plus[u, v] = A_plus[v, u] = 1
        vt_p, x_p, M_p, st_p = solve_primal_th_safe(A_plus, tol=1e-9)
        tight = abs(vt_p - target_vt) < 1e-6
        print(
            f"    thresh={thresh:.0e}: +{len(sel)} edges (rem non-edges={m_ne - len(sel)}), "
            f"vt={vt_p:.10f} (diff={vt_p - target_vt:+.3e}, tight={tight}, status={st_p})"
        )
        if tight:
            w_info = p2.analyze_dual_face_W(A_plus, x_p, M_p, n_dirs=14)
            print(
                f"      ==> W_H: supp={w_info['supp_size']}/{n}, ker_M={w_info['ker_dim_M']} "
                f"(gap {w_info['max_ker_eig']:.1e}/{w_info['min_pos_eig']:.1e}), "
                f"lin_W=(all:{w_info['lin_dim_W_all']}, supp:{w_info['lin_dim_W_supp']}), "
                f"psd_W=(all:{w_info['psd_dim_W_all']}, supp:{w_info['psd_dim_W_supp']}), "
                f"max_dev_supp={w_info['max_dev_supp']:.3e}"
            )
            best_tight = {
                "thresh": thresh,
                "n_added_edges": int(len(sel)),
                "rem_non_edges": int(m_ne - len(sel)),
                "vt": vt_p,
                "diff": vt_p - target_vt,
                "W_info": w_info,
            }
            break
    return {"label": label, "m_ne_orig": int(m_ne), "best_tight": best_tight}


def main() -> None:
    t0 = time.time()
    verts, A49 = p2.build_c7_sq()
    results: dict = {}

    # 1. IRL1 massive cross-linking on C_7^2 (2 random seeds: asymmetric + full-support lower-bound x >= 0.05!)
    print("=== STEP 1: IRL1 Massive Watson-Crick Cross-Linking on C_7^2 ===")
    results["irl1_C7sq_seed11"] = reweighted_l1_crosslink_pursuit(A49, THETA_C7_SQ, "C7^2_s11", n_iters=6, seed=11)
    results["irl1_C7sq_seed99"] = reweighted_l1_crosslink_pursuit(A49, THETA_C7_SQ, "C7^2_s99", n_iters=6, seed=99)

    # 2. IRL1 massive cross-linking on G_43 and K_42
    print("\n=== STEP 2: IRL1 Massive Watson-Crick Cross-Linking on G_43 and K_42 ===")
    del_g43 = {(k, k) for k in range(1, 7)}
    keep43 = [i for i, v in enumerate(verts) if v not in del_g43]
    A43 = A49[np.ix_(keep43, keep43)].copy()
    results["irl1_G43"] = reweighted_l1_crosslink_pursuit(A43, THETA_C7_SQ, "G_43", n_iters=6, seed=22)

    del_k42 = {(k, k) for k in range(7)}
    keep42 = [i for i, v in enumerate(verts) if v not in del_k42]
    A42 = A49[np.ix_(keep42, keep42)].copy()
    results["irl1_K42"] = reweighted_l1_crosslink_pursuit(A42, THETA_C7_SQ, "K_42", n_iters=6, seed=33)

    # 3. Complement Polarity: G_43_bar and K_42_bar (using safe tolerance)
    print("\n=== STEP 3: Complement Polarity (G_43_bar & K_42_bar) ===")
    for name, A_sub in [("G_43_bar", 1 - A43 - np.eye(43, dtype=np.int8)), ("K_42_bar", 1 - A42 - np.eye(42, dtype=np.int8))]:
        A_b = A_sub.astype(np.int8)
        vt_b, x_b, M_b, st_b = solve_primal_th_safe(A_b, tol=1e-8)
        w_b = p2.analyze_dual_face_W(A_b, x_b, M_b, n_dirs=10)
        print(
            f"  [{name}] vt={vt_b:.10f} (vs vt(C7bar^2)={(7/p2.THETA_C7)**2:.10f}, status={st_b}), "
            f"supp={w_b['supp_size']}/{A_b.shape[0]}, ker_M={w_b['ker_dim_M']}, "
            f"lin_W=(all:{w_b['lin_dim_W_all']}, supp:{w_b['lin_dim_W_supp']}), "
            f"psd_W=(all:{w_b['psd_dim_W_all']}, supp:{w_b['psd_dim_W_supp']}), max_dev_supp={w_b['max_dev_supp']:.3e}"
        )
        results[name] = w_b

    # 4. Diploid / Recessive-Allele Masking Control on C_7:
    # Add 1 strictly dominated ("recessive/pseudogene") vertex v* to C_7: N(v*) = {0, 1, 6, 2} (strictly superset of N[0]={0,1,6})!
    print("\n=== STEP 4: Diploid Recessive-Allele Control (C_7 + dominated v*) ===")
    A8 = np.zeros((8, 8), dtype=np.int8)
    for i in range(7):
        A8[i, (i + 1) % 7] = A8[(i + 1) % 7, i] = 1
    for j in (0, 1, 6, 2):  # strictly dominates vertex 0 (N[0] = {0, 1, 6}, plus extra edge to 2!)
        A8[7, j] = A8[j, 7] = 1
    vt8, x8, M8, st8 = solve_primal_th_safe(A8, tol=1e-9)
    w8 = p2.analyze_dual_face_W(A8, x8, M8, n_dirs=10)
    print(
        f"  [C_7 + recessive v*] vt={vt8:.10f} (vs vt(C_7)={p2.THETA_C7:.10f}), "
        f"x[7]={x8[7]:.3e}, supp={w8['supp_size']}/8, "
        f"lin_W=(all:{w8['lin_dim_W_all']}, supp:{w8['lin_dim_W_supp']}), "
        f"psd_W=(all:{w8['psd_dim_W_all']}, supp:{w8['psd_dim_W_supp']}), max_dev_supp={w8['max_dev_supp']:.3e}"
    )
    results["diploid_recessive_C7"] = w8

    results["elapsed_sec"] = round(time.time() - t0, 3)
    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {OUT_JSON} in {results['elapsed_sec']}s")


if __name__ == "__main__":
    main()
