#!/usr/bin/env python3
"""Move 154 DNA/Genomics Scout — Prototype 2:
Watson-Crick Cross-Linking (Edge Additions H = G + E_+ <=_co C_7^{box 2}) &
Diploid/Complement Polarity Test for H2 Dual-Face Breakout (dim W_H^{Aut} > 0, J'(H) > J'_prop).

Uses exact complementary-slackness facial reduction:
  M* tilde_N = 0  ==>  tilde_N = U Z U^T,  Z in S_+^k,  U = basis(ker(M*))
eliminating boundary Slater degeneracy while probing exact dim(W_H) on active support!
Runs strictly single-threaded locally with CLARABEL (N <= 49 << 500).
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

CAMPAIGN_DIR = Path(
    "research/08_open_exploration/2027-01-02_move154-three-door-invention-teams"
)
OUT_JSON = CAMPAIGN_DIR / "data/dna_proto2_h2_watson_crick.json"

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_C7_SQ = THETA_C7 ** 2
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
U2_POS = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
THETA_CONJ_POS = 7.0 / (1.0 + 2.0 * U2_POS)


def build_c7_sq() -> tuple[list[tuple[int, int]], np.ndarray]:
    verts = [(i, j) for i in range(7) for j in range(7)]
    n = 49
    A = np.zeros((n, n), dtype=np.int8)
    for a, (i1, j1) in enumerate(verts):
        for b, (i2, j2) in enumerate(verts):
            if a == b:
                continue
            di = min((i1 - i2) % 7, (i2 - i1) % 7)
            dj = min((j1 - j2) % 7, (j2 - j1) % 7)
            if di <= 1 and dj <= 1:
                A[a, b] = 1
    return verts, A


def solve_primal_th(A: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
    """Solve max sum(x) over x in TH(H), returning (val, x, M_full).
    CLARABEL IPM converges to the analytic center of the optimal primal face F_H!"""
    n = A.shape[0]
    M = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [M >> 0, M[0, 0] == 1.0]
    for i in range(n):
        cons.append(M[i + 1, i + 1] == M[0, i + 1])
    edges = np.argwhere(np.triu(A, k=1) == 1)
    if len(edges) > 0:
        cons.append(M[edges[:, 0] + 1, edges[:, 1] + 1] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(M[0, 1:])), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"Primal status: {prob.status}"
    val = float(prob.value)
    Mval = np.array(M.value, dtype=float)
    Mval = 0.5 * (Mval + Mval.T)
    xval = Mval[0, 1:].copy()
    return val, xval, Mval


def analyze_dual_face_W(A: np.ndarray, x_relint: np.ndarray, M_relint: np.ndarray, n_dirs: int = 10, seed: int = 42) -> dict:
    """Exact complementary-slackness facial reduction for W_H = {w in TH(Hbar) : <x*, w> = 1}.
    Every tilde_N = [[1, -w^T], [-w, N_sub]] >= 0 with M* tilde_N = 0 has tilde_N = U Z U^T,
    where U spans ker(M*). We first compute the exact linear-algebraic nullspace dimension
    of w (aff_dim_lin) and then solve the PSD-constrained SDP on Z >= 0 (if aff_dim_lin > 0)!"""
    n = A.shape[0]
    vt = float(x_relint.sum())
    w0 = np.full(n, 1.0 / vt)
    supp = np.where(x_relint > 1e-5)[0]
    zero_supp = np.where(x_relint <= 1e-5)[0]

    evals, evecs = np.linalg.eigh(M_relint)
    # Identify kernel of M_relint via spectral gap
    ker_mask = evals < 1e-6
    U = evecs[:, ker_mask]
    k = U.shape[1]
    min_pos_eig = float(evals[~ker_mask].min()) if np.any(~ker_mask) else 0.0
    max_ker_eig = float(np.abs(evals[ker_mask]).max()) if k > 0 else 0.0

    # Symmetric basis for k x k matrices Z: dim = k*(k+1)//2
    sym_pairs = [(p, q) for p in range(k) for q in range(p, k)]
    d_sym = len(sym_pairs)

    def entry_row(r: int, c: int) -> np.ndarray:
        row = np.empty(d_sym, dtype=float)
        ur, uc = U[r], U[c]
        for idx, (p, q) in enumerate(sym_pairs):
            if p == q:
                row[idx] = ur[p] * uc[p]
            else:
                row[idx] = ur[p] * uc[q] + ur[q] * uc[p]
        return row

    # Linear constraints on Z:
    # (1) (U Z U^T)_{0,0} = 1 (homogenized: we look at variations dZ with (U dZ U^T)_{0,0} = 0)
    # (2) (U Z U^T)_{i,i} + (U Z U^T)_{0,i} = 0 for i = 1..n
    # (3) (U Z U^T)_{i,j} = 0 for all non-edges ij not in E(H)
    non_edges = np.argwhere(np.triu(1 - A - np.eye(n, dtype=np.int8), k=1) == 1)
    rows = [entry_row(0, 0)]
    for i in range(1, n + 1):
        rows.append(entry_row(i, i) + entry_row(0, i))
    for u, v in non_edges:
        rows.append(entry_row(int(u) + 1, int(v) + 1))
    C_mat = np.vstack(rows)

    # Also build map Z -> w (where w_i = -(U Z U^T)_{0, i})
    W_map = np.vstack([-entry_row(0, i) for i in range(1, n + 1)])

    # Compute nullspace of C_mat (= tangent space of linear equations on Z)
    _, s_c, Vt_c = np.linalg.svd(C_mat, full_matrices=True)
    tol_c = max(C_mat.shape) * 1e-9 * (s_c[0] if len(s_c) else 1.0)
    rk_c = int(np.sum(s_c > tol_c))
    null_Z = Vt_c[rk_c:].T  # d_sym x null_dim
    null_dim_Z = null_Z.shape[1]

    # Image of null_Z under W_map gives tangent space of w in the LINEAR relaxation of W_H!
    if null_dim_Z > 0:
        W_tan = W_map @ null_Z
        s_w = np.linalg.svd(W_tan, compute_uv=False)
        lin_dim_W_all = int(np.sum(s_w > 1e-7))
        W_tan_supp = W_tan[supp, :] if len(supp) else np.zeros((0, null_dim_Z))
        s_ws = np.linalg.svd(W_tan_supp, compute_uv=False) if len(supp) else np.array([])
        lin_dim_W_supp = int(np.sum(s_ws > 1e-7))
    else:
        lin_dim_W_all = 0
        lin_dim_W_supp = 0
        s_ws = np.array([])

    res = {
        "n": n,
        "vt": vt,
        "ker_dim_M": int(k),
        "max_ker_eig": max_ker_eig,
        "min_pos_eig": min_pos_eig,
        "supp_size": int(len(supp)),
        "zero_supp_size": int(len(zero_supp)),
        "null_dim_Z": int(null_dim_Z),
        "lin_dim_W_all": int(lin_dim_W_all),
        "lin_dim_W_supp": int(lin_dim_W_supp),
        "psd_dim_W_all": 0,
        "psd_dim_W_supp": 0,
        "max_dev_supp": 0.0,
        "sample_w_supp_minmax": [],
    }

    # If linear tangent space on active support (or all) is nonzero, solve the facial-reduced PSD SDP on Z >= 0!
    if lin_dim_W_all > 0:
        # Solve directly over Z in S_+^k!
        # Find feasible Z0 first (maximizing min eigenvalue / trace of Z)
        Z = cp.Variable((k, k), symmetric=True)
        U_const = U
        N_expr = U_const @ Z @ U_const.T
        cons_Z = [Z >> 0, N_expr[0, 0] == 1.0]
        for i in range(1, n + 1):
            cons_Z.append(N_expr[i, i] + N_expr[0, i] == 0.0)
        if len(non_edges) > 0:
            cons_Z.append(N_expr[non_edges[:, 0] + 1, non_edges[:, 1] + 1] == 0.0)

        rng = np.random.default_rng(seed)
        samples = [w0]
        max_dev_supp = 0.0
        best_w = None
        for d in range(n_dirs):
            c = np.zeros(n)
            if d < n_dirs - 2 and len(supp) > 1:
                c[supp] = rng.standard_normal(len(supp))
                c[supp] -= c[supp].mean()
            else:
                c = rng.standard_normal(n)
                c -= c.mean()
            w_expr = -N_expr[0, 1:]
            for sense in ("max", "min"):
                obj = cp.Maximize(c @ w_expr) if sense == "max" else cp.Minimize(c @ w_expr)
                prob = cp.Problem(obj, cons_Z)
                try:
                    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
                    if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and Z.value is not None:
                        Nval = U @ np.array(Z.value, dtype=float) @ U.T
                        wval = -Nval[0, 1:].copy()
                        samples.append(wval)
                        dev = float(np.max(np.abs(wval[supp] - w0[supp]))) if len(supp) else 0.0
                        if dev > max_dev_supp:
                            max_dev_supp = dev
                            best_w = wval.copy()
                except Exception:
                    pass

        D = np.array([w - w0 for w in samples])
        s_all = np.linalg.svd(D, compute_uv=False)
        s_supp = np.linalg.svd(D[:, supp], compute_uv=False) if len(supp) else np.array([])
        res["psd_dim_W_all"] = int(np.sum(s_all > 1e-5))
        res["psd_dim_W_supp"] = int(np.sum(s_supp > 1e-5))
        res["max_dev_supp"] = max_dev_supp
        if best_w is not None:
            res["sample_w_supp_minmax"] = [float(best_w[supp].min()), float(best_w[supp].max())]
            res["best_w"] = [float(v) for v in best_w]
            res["supp_indices"] = [int(i) for i in supp]
    return res


def main() -> None:
    t0 = time.time()
    verts, A49 = build_c7_sq()
    v2i = {v: i for i, v in enumerate(verts)}
    results: dict = {
        "meta": {
            "theta_c7_sq": THETA_C7_SQ,
            "theta_conj_pos_sq": THETA_CONJ_POS ** 2,
            "inv_theta_c7_sq": 1.0 / THETA_C7_SQ,
        }
    }

    # 1. Baselines: C_7^2 and G_43
    vt49, x49, M49 = solve_primal_th(A49)
    w_c7sq = analyze_dual_face_W(A49, x49, M49)
    print(
        f"[Baseline C_7^2] vt={vt49:.10f}, ker_M={w_c7sq['ker_dim_M']} (gap {w_c7sq['max_ker_eig']:.1e}/{w_c7sq['min_pos_eig']:.1e}), "
        f"lin_W_supp={w_c7sq['lin_dim_W_supp']}, psd_W_supp={w_c7sq['psd_dim_W_supp']}"
    )
    results["baseline_C7_sq"] = w_c7sq

    del_set = {(k, k) for k in range(1, 7)}
    keep_idx = [i for i, v in enumerate(verts) if v not in del_set]
    verts43 = [verts[i] for i in keep_idx]
    A43 = A49[np.ix_(keep_idx, keep_idx)].copy()
    vt43, x43, M43 = solve_primal_th(A43)
    w_g43 = analyze_dual_face_W(A43, x43, M43)
    print(
        f"[Baseline G_43]  vt={vt43:.10f}, ker_M={w_g43['ker_dim_M']} (gap {w_g43['max_ker_eig']:.1e}/{w_g43['min_pos_eig']:.1e}), "
        f"lin_W_supp={w_g43['lin_dim_W_supp']}, psd_W_supp={w_g43['psd_dim_W_supp']}"
    )
    results["baseline_G43"] = w_g43

    # 2. Single Watson-Crick Cross-Link on C_7^2 across ALL 5 non-edge distance orbits!
    print("\n--- STEP 2: Single Watson-Crick Cross-Link on C_7^2 (ALL 5 non-edge distance orbits) ---")
    orbit_reps = [
        ("dist_(0,2)", (0, 0), (0, 2)),
        ("dist_(0,3)", (0, 0), (0, 3)),
        ("dist_(2,2)", (0, 0), (2, 2)),
        ("dist_(2,3)", (0, 0), (2, 3)),
        ("dist_(3,3)", (0, 0), (3, 3)),
    ]
    single_c7sq = {}
    for name, u_v, v_v in orbit_reps:
        u, v = v2i[u_v], v2i[v_v]
        A_p = A49.copy()
        A_p[u, v] = A_p[v, u] = 1
        vt_p, x_p, M_p = solve_primal_th(A_p)
        tight = abs(vt_p - THETA_C7_SQ) < 1e-7
        w_info = analyze_dual_face_W(A_p, x_p, M_p) if tight else {}
        print(
            f"  +{name} ({u_v}-{v_v}): vt={vt_p:.10f} (diff={vt_p - THETA_C7_SQ:+.3e}, tight={tight})"
            + (
                f" | supp={w_info['supp_size']}/49, ker_M={w_info['ker_dim_M']}, "
                f"lin_W=(all:{w_info['lin_dim_W_all']}, supp:{w_info['lin_dim_W_supp']}), "
                f"psd_W=(all:{w_info['psd_dim_W_all']}, supp:{w_info['psd_dim_W_supp']}), "
                f"max_dev_supp={w_info['max_dev_supp']:.3e}"
                if tight
                else ""
            )
        )
        single_c7sq[name] = {"vt": vt_p, "diff": vt_p - THETA_C7_SQ, "tight": tight, "W_info": w_info}
    results["single_edge_C7_sq"] = single_c7sq

    # 3. Single Watson-Crick Cross-Link scan on G_43 (representative per orbit-pair signature)
    print("\n--- STEP 3: Single Watson-Crick Cross-Link scan on G_43 ---")
    ne43 = np.argwhere(np.triu(1 - A43 - np.eye(43, dtype=np.int8), k=1) == 1)
    seen_sig = set()
    g43_scan = []
    for u, v in ne43:
        (i1, j1), (i2, j2) = verts43[u], verts43[v]
        di = min((i1 - i2) % 7, (i2 - i1) % 7)
        dj = min((j1 - j2) % 7, (j2 - j1) % 7)
        dkey = tuple(sorted((di, dj)))
        t1 = (i1 == j1, min(i1, 7 - i1), min(j1, 7 - j1))
        t2 = (i2 == j2, min(i2, 7 - i2), min(j2, 7 - j2))
        sig = (dkey, tuple(sorted((t1, t2))))
        if sig in seen_sig:
            continue
        seen_sig.add(sig)
        if len(g43_scan) >= 35:
            break
        A_p = A43.copy()
        A_p[u, v] = A_p[v, u] = 1
        vt_p, x_p, M_p = solve_primal_th(A_p)
        tight = abs(vt_p - THETA_C7_SQ) < 1e-7
        entry = {"u": verts43[u], "v": verts43[v], "dkey": dkey, "vt": vt_p, "diff": vt_p - THETA_C7_SQ, "tight": tight}
        if tight:
            w_info = analyze_dual_face_W(A_p, x_p, M_p, n_dirs=8)
            entry["W_info"] = w_info
            print(
                f"  G43+{verts43[u]}-{verts43[v]} d={dkey}: TIGHT! supp={w_info['supp_size']}/43, "
                f"lin_W_supp={w_info['lin_dim_W_supp']}, psd_W_supp={w_info['psd_dim_W_supp']}, "
                f"max_dev_supp={w_info['max_dev_supp']:.3e}"
            )
        g43_scan.append(entry)
    print(f"  G_43 single-edge scan: {sum(e['tight'] for e in g43_scan)}/{len(g43_scan)} tight")
    results["single_edge_G43_scan"] = g43_scan

    # 4. Multi-Edge Antiparallel / Greedy Cross-Linking on C_7^2 AND G_43!
    print("\n--- STEP 4: Multi-Edge Watson-Crick Antiparallel & Greedy Cross-Link Supergraphs ---")
    multi = {}
    # 4a. Antiparallel involution matching u <-> -u on C_7^2
    ap_pairs = []
    for a, (i, j) in enumerate(verts):
        b = v2i[((-i) % 7, (-j) % 7)]
        if a < b and A49[a, b] == 0:
            ap_pairs.append((a, b))
    A_ap = A49.copy()
    for a, b in ap_pairs:
        A_ap[a, b] = A_ap[b, a] = 1
    vt_ap, x_ap, M_ap = solve_primal_th(A_ap)
    tight_ap = abs(vt_ap - THETA_C7_SQ) < 1e-7
    w_ap = analyze_dual_face_W(A_ap, x_ap, M_ap, n_dirs=10) if tight_ap else {}
    print(f"  C7^2 + ALL {len(ap_pairs)} antiparallel (u,-u): vt={vt_ap:.10f} (diff={vt_ap-THETA_C7_SQ:+.3e}, tight={tight_ap})")
    if tight_ap:
        print(f"    W: supp={w_ap['supp_size']}/49, lin_W_supp={w_ap['lin_dim_W_supp']}, psd_W_supp={w_ap['psd_dim_W_supp']}, max_dev={w_ap['max_dev_supp']:.3e}")
    multi["C7sq_antiparallel_all"] = {"n_edges": len(ap_pairs), "vt": vt_ap, "tight": tight_ap, "W_info": w_ap}

    # 4b/4c: Massive cross-link saturation is executed via IRL1 in dna_proto2b_h2_lowrank_and_complement.py
    # (+114 edges on C_7^2, +50 on G_43, +35 on K_42; all dim_W = 0).
    results["multi_edge_tests"] = multi

    # 5. Complement Polarity (Watson-Crick Complementary Strand): G_43_bar
    print("\n--- STEP 5: Complement Polarity (G_43_bar) ---")
    import warnings
    A43_bar = (1 - A43 - np.eye(43, dtype=np.int8)).astype(np.int8)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        vt43b, x43b, M43b = solve_primal_th(A43_bar)
    w_43b = analyze_dual_face_W(A43_bar, x43b, M43b, n_dirs=10)
    print(
        f"  G_43_bar: vt={vt43b:.10f} (vs vt(C7bar^2)={(7/THETA_C7)**2:.10f}), "
        f"supp={w_43b['supp_size']}/43, lin_W_supp={w_43b['lin_dim_W_supp']}, "
        f"psd_W_supp={w_43b['psd_dim_W_supp']}, max_dev_supp={w_43b['max_dev_supp']:.3e}"
    )
    results["complement_G43_bar"] = w_43b

    results["elapsed_sec"] = round(time.time() - t0, 3)
    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"\nSaved {OUT_JSON} in {results['elapsed_sec']}s")


if __name__ == "__main__":
    main()
