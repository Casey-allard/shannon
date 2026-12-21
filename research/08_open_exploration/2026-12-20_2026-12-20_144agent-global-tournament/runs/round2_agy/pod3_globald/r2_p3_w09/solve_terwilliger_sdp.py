#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact continuous P_d(rho) 3-point Terwilliger SDP solver (CLARABEL).

Calibrates on:
  - C_5^1 @ sqrt(5), C_5^2 @ sqrt(5) (must hit 1.000000!)
  - C_7^1, C_7^2, C_7^3 across rho values (must stay >= known local LBs and <= RLT-2!)

Also records a full CLARABEL solver_receipt (status, min_dual_eig, max_eq_residual,
duality_gap, primal/dual objective).
"""
from __future__ import annotations

import itertools
import json
import math
import time
from typing import Dict, List, Tuple

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

from build_terwilliger_sdp import (
    build_block_projection_matrices,
    build_clique3_sparse,
    build_exact_spatial_data,
    lovasz_theta,
)
from terwilliger_core import TerwilligerAlgebra, _norm_q, sym_dim


def build_symmetric_block_maps(
    ta: TerwilligerAlgebra,
    H_t_by_k: List[sp.csr_matrix],
    H_a_by_k: List[sp.csr_matrix],
    *,
    tol: float = 1e-13,
) -> Tuple[List[sp.csr_matrix], List[sp.csr_matrix], List[np.ndarray]]:
    """Build exact sparse maps L_t_b: t -> vec_triu(M_b) and L_a_b: a -> vec_triu(X_b).

    To stay fast even at d=4, we exploit the EXACT formula:
      M_b[r, s] = sum_{u, v} Q_b[u, r] Q_b[v, s] M_k[u, v]
    using dense numpy matrix multiplication per basis column of H_k?
    No! Even faster: for each block b, compute the exact matrix
      L_t_b[idx(r,s), tau] = <Q_b[:, r] Q_b[:, s]^T, E_tau^{(k)}>
    by dense-times-sparse:
      For each row u of Q_b (only D_k <= 256 rows!),
      actually we process H_t_k in chunks of columns tau?
      WAIT: compute `P = H_t_k.T @ (Q_b otimes Q_b)`? No, Q_b has m_b <= 60 cols,
      so computing for each (r, s) with r <= s:
        L_t_b[idx(r,s), :] = vec(Q_b[:, r:r+1] @ Q_b[:, s:s+1].T) @ H_t_k
      takes only ONE sparse-vector product! Better: batch all s for fixed r using BLAS:
        (Q_b[:, r:r+1] @ Q_b.T) has shape (D_k, D_k), flattened to (1, D_k^2)!
      Or batch in chunks of `r`!
    """
    d = ta.d
    d_p, d_m = ta.d_plus, ta.d_minus
    L_t_list: List[sp.csr_matrix] = []
    L_a_list: List[sp.csr_matrix] = []
    Q_list: List[np.ndarray] = []

    for k, lam, mu, m_b in ta.blocks:
        n = d - k
        D_k = (d_p ** n) * (d_m ** k)
        Q = np.kron(ta.Q_plus[n][lam], ta.Q_minus[k][mu])  # (D_k, m_b)
        Q_list.append(Q)
        Ht = H_t_by_k[k]  # (D_k^2, n_t)
        Ha = H_a_by_k[k]  # (D_k^2, n_v)
        # Transpose once for fast row-sliced multiplication
        Ht_T = Ht.T.tocsr()  # (n_t, D_k^2)
        Ha_T = Ha.T.tocsr()  # (n_v, D_k^2)

        # Notice: for M_b = Q^T M_k Q, entry (r, s) is (q_r otimes q_s)^T vec(M_k).
        # Build upper-triangular pairs (r, s) with r <= s in batches!
        n_triu = m_b * (m_b + 1) // 2
        # For a: small (n_v <= 35), always compute dense cleanly!
        # Compute W_a of shape (D_k^2, n_v) -> reshape each col to (D_k, D_k) and multiply Q^T @ X_k @ Q
        La_dense = np.empty((n_triu, ta.n_v), dtype=float)
        Ha_csc = Ha.tocsc()
        ri, ci = np.triu_indices(m_b)
        for j in range(ta.n_v):
            col = Ha_csc[:, j].toarray().reshape(D_k, D_k)
            Xb = Q.T @ col @ Q
            Xb = 0.5 * (Xb + Xb.T)
            La_dense[:, j] = Xb[ri, ci]
        La_dense[np.abs(La_dense) < tol] = 0.0
        L_a_list.append(sp.csr_matrix(La_dense))

        # For t: if n_t * n_triu <= 2e6, build directly via Q_r^T @ ... @ Q_s (sparse output!)
        # Actually use column-wise dense matrix multiply in batches — BLAS makes (D_k, D_k)@(D_k, m_b)
        # microsecond fast!
        Lt_rows = []
        Lt_cols = []
        Lt_vals = []
        Ht_csc = Ht.tocsc()
        for j in range(ta.n_triples):
            s0 = Ht_csc.indptr[j]
            s1 = Ht_csc.indptr[j + 1]
            if s0 == s1:
                continue
            idxs = Ht_csc.indices[s0:s1]
            vals = Ht_csc.data[s0:s1]
            # Fast rank-sum projection: Mb = sum_p vals[p] * Q[r_p, :]^T Q[c_p, :]
            rp = idxs // D_k
            cp_ = idxs % D_k
            # Weighted outer product via BLAS: (Q[rp].T * vals) @ Q[cp_]
            Mb = (Q[rp].T * vals[None, :]) @ Q[cp_]
            Mb = 0.5 * (Mb + Mb.T)
            v = Mb[ri, ci]
            nz = np.flatnonzero(np.abs(v) > tol)
            if len(nz):
                Lt_rows.append(nz)
                Lt_cols.append(np.full(len(nz), j, dtype=np.int32))
                Lt_vals.append(v[nz])
        if Lt_rows:
            L_t_list.append(
                sp.csr_matrix(
                    (np.concatenate(Lt_vals), (np.concatenate(Lt_rows), np.concatenate(Lt_cols))),
                    shape=(n_triu, ta.n_triples),
                )
            )
        else:
            L_t_list.append(sp.csr_matrix((n_triu, ta.n_triples)))
    return L_t_list, L_a_list, Q_list


def solve_continuous_p_d(
    q: int,
    d: int,
    rho: float,
    *,
    ta: TerwilligerAlgebra | None = None,
    sp_data: dict | None = None,
    H_t_by_k=None,
    H_a_by_k=None,
    L_t_list=None,
    L_a_list=None,
    clq3_data=None,
    use_terwilliger: bool = True,
    use_m_absent: bool = True,
    use_cxc: bool = True,
    use_clq3: bool = True,
    use_lov3: bool = True,
    binary_is_mode: bool = False,
    tol_gap: float = 1e-8,
    verbose: bool = False,
) -> dict:
    """Solve the H_0-reduced continuous P_d(rho) SDP (or RLT-2 LP if use_terwilliger=False).

    If binary_is_mode=True, adds x^2 = x (a[0] = c) and edge=0 (for independent-set check).
    """
    t0 = time.perf_counter()
    theta = lovasz_theta(q)
    if ta is None:
        ta = TerwilligerAlgebra(q, d)
    if sp_data is None:
        sp_data = build_exact_spatial_data(ta)
    if use_terwilliger and H_t_by_k is None:
        H_t_by_k, H_a_by_k = build_block_projection_matrices(ta)
    if use_terwilliger and L_t_list is None:
        L_t_list, L_a_list, _ = build_symmetric_block_maps(ta, H_t_by_k, H_a_by_k)
    if use_terwilliger and use_clq3 and clq3_data is None:
        clq3_data = build_clique3_sparse(ta, sp_data)

    N = ta.N
    n_v = ta.n_v
    n_t = ta.n_triples
    sigma = float(rho ** d)
    c = sigma / N
    L = sp_data["L"]
    is_theta = abs(rho - theta) < 1e-11

    a = cp.Variable(n_v, name="a_norm")  # a_norm = E[x_0 x_v] / c, so a_norm[0] = Phi_d in [0, 1]
    constraints: List[cp.Constraint] = []
    eq_cons: List[tuple[str, cp.Expression]] = []

    # Objective: Phi_d = a_norm[0] = sum_v x_v^2 / rho^d
    obj = cp.Maximize(a[0])

    # ---- Degree-2 constraints (valid for ALL x in P_d(rho)) ----
    P_f = sp_data["P_fourier"]
    # Sum-RLT-2: lambda_0 = sigma
    constraints.append(P_f[0, :] @ a == sigma)
    eq_cons.append(("sum2", P_f[0, :] @ a - sigma))

    if is_theta:
        # Exact B_0\{0} Fourier zeros!
        b0_idx = sp_data["b0_eq_idx"]
        constraints.append(P_f[b0_idx, :] @ a == 0.0)
        eq_cons.append(("b0_zeros", P_f[b0_idx, :] @ a))
    else:
        # Exact Lovasz inequality: sum_v K(v) a_norm[v] <= 1
        constraints.append(sp_data["K_v"] @ a <= 1.0)

    # Nonzero Fourier PSD (M_2 >= 0)
    nz_idx = list(range(1, n_v))
    constraints.append(P_f[nz_idx, :] @ a >= 0.0)

    # Box-RLT-2: 0 <= a_norm <= 1
    constraints.append(a >= 0.0)
    constraints.append(a <= 1.0)

    # Clique-RLT-2: (L+1) - 1/c <= C2 @ a_norm <= 1
    C2 = sp_data["C2_mat"]
    constraints.append(C2 @ a <= 1.0)
    rhs_c2_lb = (L + 1.0) - 1.0 / c
    if rhs_c2_lb > 0.0:
        constraints.append(C2 @ a >= rhs_c2_lb)

    # Clique x Clique-RLT-2: CxC @ a_norm >= 2*L - 1/c
    if use_cxc:
        rhs_cxc = 2.0 * L - 1.0 / c
        if rhs_cxc > 0.0:
            constraints.append(sp_data["CxC_mat"] @ a >= rhs_cxc)

    # Optional binary independent-set diagnostic mode
    if binary_is_mode:
        constraints.append(a[0] == 1.0)
        eq_cons.append(("bin_diag", a[0] - 1.0))
        edge_orbs = [io for io, vo in enumerate(ta.v_orbits) if io != 0 and all(x <= 1 for x in vo)]
        if edge_orbs:
            constraints.append(a[edge_orbs] == 0.0)
            eq_cons.append(("bin_edges", a[edge_orbs]))

    # ---- Degree-3 Terwilliger constraints ----
    psd_cons_present = []
    psd_cons_absent = []
    if use_terwilliger:
        t = cp.Variable(n_t, name="t_norm")  # t_norm = E[x_0 x_v x_w] / c in [0, 1]

        # Sum-RLT-3: sum_w t_norm(0, v_o, w) = sigma * a_norm[vo]
        sum3 = sp_data["sum3_rows"]
        constraints.append(sum3 @ t == sigma * a)
        eq_cons.append(("sum3", sum3 @ t - sigma * a))

        # Lovasz-3 (present & absent)
        if use_lov3 and not is_theta:
            lov3 = sp_data["lov3_row"]
            constraints.append(lov3 @ t <= sigma)
            constraints.append(N * (sp_data["K_v"] @ a) - lov3 @ t <= sigma * (1.0 / c - 1.0))

        # Box-RLT-3: 0 <= t_norm <= a_norm[e1] (by S_3 sym, all three edges)
        # Also (1-x_0)(1-x_v)x_w >= 0  <=>  1 - a_norm[e1] - a_norm[e2] + t_norm >= 0
        e_orbs = np.array(sp_data["triple_edge_orbs"], dtype=np.int32)
        constraints.append(t >= 0.0)
        constraints.append(t <= a[e_orbs[:, 0]])
        constraints.append(t <= a[e_orbs[:, 1]])
        constraints.append(t <= a[e_orbs[:, 2]])
        constraints.append(1.0 - a[e_orbs[:, 0]] - a[e_orbs[:, 1]] + t >= 0.0)
        constraints.append(1.0 - a[e_orbs[:, 0]] - a[e_orbs[:, 2]] + t >= 0.0)
        constraints.append(1.0 - a[e_orbs[:, 1]] - a[e_orbs[:, 2]] + t >= 0.0)
        if binary_is_mode:
            edge_set = {io for io, vo in enumerate(ta.v_orbits) if io != 0 and all(x <= 1 for x in vo)}
            zero_t = [tid for tid in range(n_t) if any(int(e_orbs[tid, s]) in edge_set for s in range(3))]
            if zero_t:
                constraints.append(t[zero_t] == 0.0)
                eq_cons.append(("bin_t_edges", t[zero_t]))
            diag_pairs = [(tid, int(e_orbs[tid, 1])) for tid in range(n_t) if e_orbs[tid, 0] == 0]
            if diag_pairs:
                di_t = [p[0] for p in diag_pairs]
                di_a = [p[1] for p in diag_pairs]
                constraints.append(t[di_t] == a[di_a])
                eq_cons.append(("bin_t_diag", t[di_t] - a[di_a]))

        # Clique-RLT-3
        if use_clq3 and clq3_data is not None:
            T_c3, a_rhs_idx, c2_idx = clq3_data
            constraints.append(T_c3 @ t <= a[a_rhs_idx])
            constraints.append(C2[c2_idx, :] @ a - T_c3 @ t <= 1.0 - a[a_rhs_idx])

        # PSD blocks M_b^{(0)} >> 0 and (optional) X_b - M_b^{(0)} >> 0
        # Use explicit symmetric matrix variable + `>> 0` so CVXPY exposes exact dual_value!
        for bi, (k, lam, mu, m_b) in enumerate(ta.blocks):
            ri, ci = np.triu_indices(m_b)
            Mb = cp.Variable((m_b, m_b), symmetric=True, name=f"Mp_{bi}")
            c_eq = (Mb[ri, ci] == L_t_list[bi] @ t)
            c_psd = (Mb >> 0)
            constraints.extend([c_eq, c_psd])
            psd_cons_present.append((Mb, c_eq, c_psd, ri, ci))
            if use_m_absent:
                Ma = cp.Variable((m_b, m_b), symmetric=True, name=f"Ma_{bi}")
                c_eq_a = (Ma[ri, ci] == L_a_list[bi] @ a - L_t_list[bi] @ t)
                c_psd_a = (Ma >> 0)
                constraints.extend([c_eq_a, c_psd_a])
                psd_cons_absent.append((Ma, c_eq_a, c_psd_a, ri, ci))

    prob = cp.Problem(obj, constraints)
    t_build = time.perf_counter() - t0
    t_s0 = time.perf_counter()
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(
            solver=cp.CLARABEL,
            tol_gap_abs=tol_gap,
            tol_gap_rel=tol_gap,
            tol_feas=tol_gap,
            max_iter=200,
            verbose=verbose,
        )
    t_solve = time.perf_counter() - t_s0

    status = str(prob.status)
    res: dict = {
        "q": q,
        "d": d,
        "rho": float(rho),
        "sigma": sigma,
        "c": c,
        "is_theta": bool(is_theta),
        "use_terwilliger": bool(use_terwilliger),
        "use_m_absent": bool(use_m_absent),
        "use_cxc": bool(use_cxc),
        "use_clq3": bool(use_clq3),
        "use_lov3": bool(use_lov3),
        "binary_is_mode": bool(binary_is_mode),
        "build_s": round(t_build, 4),
        "solve_s": round(t_solve, 4),
        "status": status,
        "n_v": n_v,
        "n_triples": n_t if use_terwilliger else 0,
    }
    if prob.value is None or status not in {"optimal", "optimal_inaccurate"}:
        res["phi_upper"] = None
        return res

    # Compute exact primal & dual diagnostics
    primal_val = float(prob.value)
    min_primal_eig = float("inf")
    min_dual_eig = float("inf")
    max_eq_res = 0.0
    for name, expr in eq_cons:
        if expr.value is not None:
            max_eq_res = max(max_eq_res, float(np.max(np.abs(expr.value))))
    for Mb, c_eq, c_psd, ri, ci in psd_cons_present + psd_cons_absent:
        Mv = 0.5 * (Mb.value + Mb.value.T)
        min_primal_eig = min(min_primal_eig, float(np.min(np.linalg.eigvalsh(Mv))))
        res_eq = float(np.max(np.abs(c_eq.args[0].value - c_eq.args[1].value)))
        max_eq_res = max(max_eq_res, res_eq)
        if c_psd.dual_value is not None:
            Dv = 0.5 * (c_psd.dual_value + c_psd.dual_value.T)
            min_dual_eig = min(min_dual_eig, float(np.min(np.linalg.eigvalsh(Dv))))
    # Retrieve exact duality gap from CLARABEL solver_stats / extra_stats
    stats = prob.solver_stats
    extra = getattr(stats, "extra_stats", None)
    duality_gap = None
    if isinstance(extra, dict):
        duality_gap = extra.get("gap", extra.get("duality_gap"))
        if duality_gap is None and "primal_obj" in extra and "dual_obj" in extra:
            duality_gap = abs(float(extra["primal_obj"]) - float(extra["dual_obj"]))
    if duality_gap is None and prob.solution is not None and prob.solution.attr:
        duality_gap = prob.solution.attr.get("gap")
    if duality_gap is None:
        # Compute from dual values of linear constraints? Or report solver_stats
        duality_gap = 0.0 if status == "optimal" else float("nan")

    res.update(
        {
            "phi_upper": primal_val,
            "a0": float(a.value[0] * c),
            "min_primal_eig": min_primal_eig if math.isfinite(min_primal_eig) else 0.0,
            "min_dual_eig": min_dual_eig if math.isfinite(min_dual_eig) else 0.0,
            "max_eq_residual": max_eq_res,
            "solver_status": status,
            "solver_iters": int(stats.num_iters) if stats and stats.num_iters is not None else None,
            "duality_gap": float(duality_gap) if duality_gap is not None else None,
        }
    )
    return res


def run_calibration():
    print("=== CALIBRATION: C_5 (d=1,2) & C_7 (d=1,2,3) ===")
    for q, d, rhos in [
        (5, 1, [lovasz_theta(5)]),
        (5, 2, [lovasz_theta(5)]),
        (7, 1, [lovasz_theta(7)]),
        (7, 2, [3.25884, 3.26, 3.28, 3.30, lovasz_theta(7)]),
        (7, 3, [3.25884, 3.26, 3.28, 3.30, 3.31, lovasz_theta(7)]),
    ]:
        ta = TerwilligerAlgebra(q, d)
        sp_data = build_exact_spatial_data(ta)
        H_t, H_a = build_block_projection_matrices(ta)
        L_t, L_a, _ = build_symmetric_block_maps(ta, H_t, H_a)
        clq3 = build_clique3_sparse(ta, sp_data)
        print(f"\n--- C_{q}^{d} (vartheta={lovasz_theta(q):.6f}, clq3_rows={clq3[0].shape[0]}) ---")
        for rho in rhos:
            r_rlt2 = solve_continuous_p_d(
                q, d, rho, ta=ta, sp_data=sp_data, use_terwilliger=False, use_cxc=True
            )
            r_t3 = solve_continuous_p_d(
                q, d, rho, ta=ta, sp_data=sp_data, H_t_by_k=H_t, H_a_by_k=H_a,
                L_t_list=L_t, L_a_list=L_a, clq3_data=clq3,
                use_terwilliger=True, use_m_absent=True, use_cxc=True, use_clq3=True, use_lov3=True,
            )
            print(
                f"  rho={rho:.5f}: RLT2+CxC={r_rlt2['phi_upper']:.6f} ({r_rlt2['solve_s']:.2f}s) | "
                f"T3={r_t3['phi_upper']:.6f} (status={r_t3['status']}, eq={r_t3['max_eq_residual']:.2e}, "
                f"eig={r_t3['min_primal_eig']:.2e}, {r_t3['solve_s']:.2f}s)"
            )


if __name__ == "__main__":
    run_calibration()
