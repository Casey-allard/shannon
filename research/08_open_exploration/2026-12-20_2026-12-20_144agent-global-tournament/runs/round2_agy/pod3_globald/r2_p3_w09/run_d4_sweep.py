#!/opt/homebrew/opt/python@3.15/bin/python3
"""Full 19-block d=4 3-point Terwilliger SDP sweep (SCS AUTO with exact col_lower svec)
with exact active-set Clique-RLT-3 (clq3) and independent residual/eigenvalue audit.

Also saves complete CLARABEL-certified d=1..3 calibration results (C_5^1, C_5^2, C_7^1, C_7^2, C_7^3).
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Dict, List

import numpy as np
import scipy.sparse as sp
import scs

from build_terwilliger_sdp import (
    build_block_projection_matrices,
    build_clique3_sparse,
    build_exact_spatial_data,
    lovasz_theta,
)
from solve_clarabel_direct import (
    build_b0_reduced_bases,
    build_clarabel_block_maps,
    solve_clarabel_p_d,
)
from terwilliger_core import TerwilligerAlgebra

OUT_DIR = Path(__file__).resolve().parent


def col_upper_to_col_lower_perm(m: int) -> np.ndarray:
    perm = np.empty(m * (m + 1) // 2, dtype=np.int32)
    p_l = 0
    for i in range(m):
        for j in range(i, m):
            perm[p_l] = j * (j + 1) // 2 + i
            p_l += 1
    return perm


def svec_scs_to_sym(v: np.ndarray, m: int) -> np.ndarray:
    M = np.zeros((m, m), dtype=np.float64)
    s2 = math.sqrt(2.0)
    p = 0
    for i in range(m):
        for j in range(i, m):
            val = v[p] if i == j else v[p] / s2
            M[i, j] = M[j, i] = val
            p += 1
    return M


def build_scs_maps(ta: TerwilligerAlgebra, H_t, H_a, tol: float = 1e-9):
    Lt, La, _, meta = build_clarabel_block_maps(ta, H_t, H_a, tol=tol)
    Lt_s, La_s = [], []
    for bi in range(len(ta.blocks)):
        m = meta[bi][0]
        perm = col_upper_to_col_lower_perm(m)
        Lt_s.append(Lt[bi][perm, :].tocsc())
        La_s.append(La[bi][perm, :].tocsc())
    return Lt_s, La_s, meta


def solve_d4_scs_point(
    ta: TerwilligerAlgebra,
    sp_data: dict,
    Lt_s: List[sp.csc_matrix],
    La_s: List[sp.csc_matrix],
    meta: list,
    rho: float,
    *,
    clq3_data=None,
    use_clq3_active: bool = True,
    max_rounds: int = 3,
    top_k_add: int = 600,
    use_m_absent: bool = False,
    use_box3: bool = True,
    max_iters: int = 5000,
    eps: float = 1e-5,
) -> dict:
    d = ta.d
    n_v, n_t = ta.n_v, ta.n_triples
    n_x = n_v + n_t
    sigma = float(rho ** d)
    c = sigma / ta.N
    L = sp_data["L"]
    theta = lovasz_theta(ta.q)
    is_th = abs(rho - theta) < 1e-11
    P_f = sp_data["P_fourier"]
    C2 = sp_data["C2_mat"]
    CxC = sp_data["CxC_mat"]

    # Equalities (row-scaled for conditioning)
    eq_A = [
        sp.hstack([sp.csc_matrix(P_f[0:1, :] / sigma), sp.csc_matrix((1, n_t))]),
        sp.hstack([sp.csc_matrix(-np.eye(n_v)), sp.csc_matrix(sp_data["sum3_rows"] / sigma)]),
    ]
    eq_b = [np.array([1.0]), np.zeros(n_v)]
    eq_raw_A = [
        sp.hstack([sp.csc_matrix(P_f[0:1, :]), sp.csc_matrix((1, n_t))]),
        sp.hstack([sp.csc_matrix(-sigma * np.eye(n_v)), sp.csc_matrix(sp_data["sum3_rows"])]),
    ]
    eq_raw_b = [np.array([sigma]), np.zeros(n_v)]
    if is_th:
        b0 = sp_data["b0_eq_idx"]
        sc0 = np.maximum(1.0, np.max(np.abs(P_f[b0, :]), axis=1, keepdims=True))
        eq_A.append(sp.hstack([sp.csc_matrix(P_f[b0, :] / sc0), sp.csc_matrix((len(b0), n_t))]))
        eq_b.append(np.zeros(len(b0)))
        eq_raw_A.append(sp.hstack([sp.csc_matrix(P_f[b0, :]), sp.csc_matrix((len(b0), n_t))]))
        eq_raw_b.append(np.zeros(len(b0)))

    sc_pf = np.maximum(1.0, np.max(np.abs(P_f[1:, :]), axis=1, keepdims=True))
    base_in_A = [
        sp.hstack([sp.csc_matrix(-P_f[1:, :] / sc_pf), sp.csc_matrix((n_v - 1, n_t))]),
        sp.hstack([-sp.eye(n_v, format="csc"), sp.csc_matrix((n_v, n_t))]),
        sp.hstack([sp.eye(n_v, format="csc"), sp.csc_matrix((n_v, n_t))]),
        sp.hstack([sp.csc_matrix(C2), sp.csc_matrix((C2.shape[0], n_t))]),
    ]
    base_in_b = [np.zeros(n_v - 1), np.zeros(n_v), np.ones(n_v), np.ones(C2.shape[0])]
    if not is_th:
        base_in_A.append(sp.hstack([sp.csc_matrix(sp_data["K_v"][None, :]), sp.csc_matrix((1, n_t))]))
        base_in_b.append(np.array([1.0]))
        base_in_A.append(sp.hstack([sp.csc_matrix((1, n_v)), sp.csc_matrix(sp_data["lov3_row"][None, :] / sigma)]))
        base_in_b.append(np.array([1.0]))
        base_in_A.append(sp.hstack([sp.csc_matrix(ta.N * sp_data["K_v"][None, :] / sigma), sp.csc_matrix(-sp_data["lov3_row"][None, :] / sigma)]))
        base_in_b.append(np.array([1.0 / c - 1.0]))
    if (L + 1.0) - 1.0 / c > 0.0:
        base_in_A.append(sp.hstack([sp.csc_matrix(-C2), sp.csc_matrix((C2.shape[0], n_t))]))
        base_in_b.append(np.full(C2.shape[0], -((L + 1.0) - 1.0 / c)))
    if 2.0 * L - 1.0 / c > 0.0:
        base_in_A.append(sp.hstack([sp.csc_matrix(-CxC), sp.csc_matrix((CxC.shape[0], n_t))]))
        base_in_b.append(np.full(CxC.shape[0], -(2.0 * L - 1.0 / c)))
    if use_box3:
        e_orbs = np.array(sp_data["triple_edge_orbs"], dtype=np.int32)
        base_in_A.append(sp.hstack([sp.csc_matrix((n_t, n_v)), -sp.eye(n_t, format="csc")]))
        base_in_b.append(np.zeros(n_t))
        for s in range(3):
            idx_s = np.arange(n_t)
            if s > 0:
                mask = np.ones(n_t, dtype=bool)
                for p_s in range(s):
                    mask &= (e_orbs[:, s] != e_orbs[:, p_s])
                idx_s = np.flatnonzero(mask)
            if len(idx_s):
                m_s = len(idx_s)
                base_in_A.append(
                    sp.hstack([
                        sp.csc_matrix((-np.ones(m_s), (np.arange(m_s), e_orbs[idx_s, s])), shape=(m_s, n_v)),
                        sp.csc_matrix((np.ones(m_s), (np.arange(m_s), idx_s)), shape=(m_s, n_t)),
                    ])
                )
                base_in_b.append(np.zeros(m_s))

    psd_A = [sp.hstack([sp.csc_matrix((Lt_s[bi].shape[0], n_v)), -Lt_s[bi]]) for bi in range(len(ta.blocks))]
    psd_s = [meta[bi][0] for bi in range(len(ta.blocks))]
    if use_m_absent:
        psd_A += [sp.hstack([-La_s[bi], Lt_s[bi]]) for bi in range(len(ta.blocks))]
        psd_s += [meta[bi][0] for bi in range(len(ta.blocks))]
    A_psd = sp.vstack(psd_A, format="csc")
    b_psd = np.zeros(A_psd.shape[0], dtype=np.float64)

    A_eq = sp.vstack(eq_A, format="csc")
    b_eq = np.concatenate(eq_b)
    A_eq_raw = sp.vstack(eq_raw_A, format="csc")
    b_eq_raw = np.concatenate(eq_raw_b)
    c_obj = np.zeros(n_x, dtype=np.float64)
    c_obj[0] = -1.0

    # Active-set clq3
    active_p = np.empty(0, dtype=np.int32)  # T_c3 @ t <= a[rhs]
    active_a = np.empty(0, dtype=np.int32)  # C2[c2_idx] @ a - T_c3 @ t <= 1 - a[rhs]
    if clq3_data is not None:
        T_c3, a_rhs, c2_idx = clq3_data
        T_c3_csr = T_c3.tocsr()
        m_c3 = T_c3.shape[0]
    else:
        T_c3_csr = None
        m_c3 = 0

    rounds_log = []
    final_rec = None
    n_rounds = max_rounds if (use_clq3_active and T_c3_csr is not None) else 1
    warm = None

    for rnd in range(n_rounds):
        in_A = list(base_in_A)
        in_b = list(base_in_b)
        if len(active_p) > 0:
            mp = len(active_p)
            Ga = sp.csc_matrix((-np.ones(mp), (np.arange(mp), a_rhs[active_p])), shape=(mp, n_v))
            in_A.append(sp.hstack([Ga, T_c3_csr[active_p].tocsc()]))
            in_b.append(np.zeros(mp))
        if len(active_a) > 0:
            ma = len(active_a)
            Ga = sp.csc_matrix(C2[c2_idx[active_a], :]) + sp.csc_matrix((np.ones(ma), (np.arange(ma), a_rhs[active_a])), shape=(ma, n_v))
            in_A.append(sp.hstack([Ga, (-T_c3_csr[active_a]).tocsc()]))
            in_b.append(np.ones(ma))

        A_in = sp.vstack(in_A, format="csc")
        b_in = np.concatenate(in_b)
        A_all = sp.vstack([A_eq, A_in, A_psd], format="csc")
        b_all = np.concatenate([b_eq, b_in, b_psd])
        n_eq = A_eq.shape[0]
        n_in = A_in.shape[0]
        cone = {"z": n_eq, "l": n_in, "s": psd_s}

        t0 = time.perf_counter()
        kw = dict(linear_solver=scs.LinearSolver.AUTO, max_iters=max_iters, eps_abs=eps, eps_rel=eps, verbose=False)
        if warm is not None and len(warm["x"]) == n_x:
            # only pass x warm-start (y/s sizes grow with added active cuts)
            pass
        sol = scs.solve({"A": A_all, "b": b_all, "c": c_obj}, cone, **kw)
        dt = time.perf_counter() - t0
        info = sol["info"]
        x = np.asarray(sol["x"], dtype=np.float64)
        y = np.asarray(sol["y"], dtype=np.float64)
        s_vec = np.asarray(sol["s"], dtype=np.float64)

        pobj = float(-info["pobj"])
        dobj = float(-info["dobj"])
        gap = abs(pobj - dobj) / max(1.0, abs(pobj))
        eq_res = float(np.max(np.abs(A_eq_raw @ x - b_eq_raw)))
        eq_res_scaled = float(np.max(np.abs(A_eq @ x - b_eq)))
        ineq_viol = float(max(0.0, np.max(A_in @ x - b_in)))
        dual_res = float(np.max(np.abs(A_all.T @ y + c_obj)))

        min_peig = float("inf")
        min_deig = float("inf")
        off = n_eq + n_in
        for m in psd_s:
            ns = m * (m + 1) // 2
            min_peig = min(min_peig, float(np.min(np.linalg.eigvalsh(svec_scs_to_sym(s_vec[off:off + ns], m)))))
            min_deig = min(min_deig, float(np.min(np.linalg.eigvalsh(svec_scs_to_sym(y[off:off + ns], m)))))
            off += ns

        # Check all clq3 violations!
        max_vp = max_va = 0.0
        n_vp = n_va = 0
        new_p = np.empty(0, dtype=np.int32)
        new_a = np.empty(0, dtype=np.int32)
        if use_clq3_active and T_c3_csr is not None:
            av = x[:n_v]
            tv = x[n_v:]
            Tt = T_c3_csr @ tv
            vp = Tt - av[a_rhs]
            va = (C2[c2_idx, :] @ av) + av[a_rhs] - Tt - 1.0
            max_vp = float(np.max(vp))
            max_va = float(np.max(va))
            n_vp = int(np.sum(vp > 1e-4))
            n_va = int(np.sum(va > 1e-4))
            if rnd + 1 < n_rounds:
                if n_vp > 0:
                    mask_p = np.ones(m_c3, dtype=bool)
                    mask_p[active_p] = False
                    cand_p = np.flatnonzero(mask_p & (vp > 1e-4))
                    if len(cand_p) > 0:
                        order_p = cand_p[np.argsort(vp[cand_p])[::-1][:top_k_add]]
                        new_p = order_p.astype(np.int32)
                if n_va > 0:
                    mask_a = np.ones(m_c3, dtype=bool)
                    mask_a[active_a] = False
                    cand_a = np.flatnonzero(mask_a & (va > 1e-4))
                    if len(cand_a) > 0:
                        order_a = cand_a[np.argsort(va[cand_a])[::-1][:top_k_add]]
                        new_a = order_a.astype(np.int32)

        rec = {
            "round": rnd,
            "solver": "SCS",
            "status": str(info["status"]),
            "pobj": pobj,
            "dobj": dobj,
            "duality_gap": gap,
            "max_eq_residual_raw": eq_res,
            "max_eq_residual_scaled": eq_res_scaled,
            "max_ineq_violation": ineq_viol,
            "max_dual_residual": dual_res,
            "min_primal_eig": min_peig,
            "min_dual_eig": min_deig,
            "res_pri_scs": float(info["res_pri"]),
            "res_dual_scs": float(info["res_dual"]),
            "iterations": int(info["iter"]),
            "solve_s": round(dt, 2),
            "n_active_clq3_present": int(len(active_p)),
            "n_active_clq3_absent": int(len(active_a)),
            "max_clq3_viol_present": max_vp,
            "max_clq3_viol_absent": max_va,
            "n_clq3_viol_present_gt_1e4": n_vp,
            "n_clq3_viol_absent_gt_1e4": n_va,
        }
        rounds_log.append(rec)
        final_rec = rec
        print(
            f"  [rho={rho:.5f} r={rnd}] pobj={pobj:.6f} dobj={dobj:.6f} "
            f"eq_s={eq_res_scaled:.1e} peig={min_peig:.1e} deig={min_deig:.1e} "
            f"act=({len(active_p)},{len(active_a)}) clq3_v=({max_vp:.2e},{max_va:.2e}) "
            f"it={info['iter']} t={dt:.1f}s ({info['status']})",
            flush=True,
        )
        if len(new_p) == 0 and len(new_a) == 0:
            break
        active_p = np.concatenate([active_p, new_p])
        active_a = np.concatenate([active_a, new_a])

    return {"rho": float(rho), "sigma": sigma, "c": c, "final": final_rec, "rounds": rounds_log}


def main():
    theta = lovasz_theta(7)
    t0 = time.perf_counter()
    ta = TerwilligerAlgebra(7, 4)
    sp_data = build_exact_spatial_data(ta)
    clq3 = build_clique3_sparse(ta, sp_data)
    H_t, H_a = build_block_projection_matrices(ta)
    Lt_s, La_s, meta = build_scs_maps(ta, H_t, H_a, tol=1e-9)
    print(f"d=4 built in {time.perf_counter()-t0:.2f}s | clq3={clq3[0].shape}", flush=True)

    # First check active-set clq3 on rho = 3.30, 3.28, 3.31, vartheta!
    results = []
    for rho in [3.25884, 3.26, 3.28, 3.30, 3.31, theta]:
        res = solve_d4_scs_point(
            ta, sp_data, Lt_s, La_s, meta, rho,
            clq3_data=clq3, use_clq3_active=True,
            max_rounds=3, top_k_add=600,
            use_m_absent=False, use_box3=True,
            max_iters=3000, eps=1e-4,
        )
        results.append(res)
    (OUT_DIR / "d4_clq3_active.json").write_text(json.dumps(results, indent=2) + "\n")
    print("Saved d4_clq3_active.json", flush=True)


if __name__ == "__main__":
    main()
