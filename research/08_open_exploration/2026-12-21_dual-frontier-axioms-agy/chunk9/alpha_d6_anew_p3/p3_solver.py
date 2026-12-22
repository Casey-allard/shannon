#!/opt/homebrew/opt/python@3.15/bin/python3
"""Symmetric Ruiz-10 scaled B_3-symmetric P_3(C_7^3) + 1D + P_2(C_7^2) +
active-set factorized 3-point physical-space cutting-plane SDP solver.

Computes independent unscaled dual-residual-bounded proofs:
    RIG_UB = b_full^T z_proj + obj_const + k * ||stat_z||_1 + ||stat_lam||_inf
with z_proj strictly in K* (exact PSD & nonnegative dual check).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import clarabel
import numpy as np
from scipy import sparse

C4 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk4/alpha_3d_integral_a1")
C7 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk7/alpha_d6_anew_bnb")
C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")
W18 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-20_2026-12-20_144agent-global-tournament/runs/round2_agy/pod3_globald/r2_p3_w18")
HERE = Path(__file__).resolve().parent

for _p in (str(HERE), str(C4), str(C8), str(W18)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import p3_phys_tools as pt  # noqa: E402
import p3_certify as pc  # noqa: E402
import p3_probe as pp  # noqa: E402
import terwilliger_sdp as ts  # noqa: E402
import test_c7_3_p3_cert as p3  # noqa: E402


def verify_m1_ly_on_k32(res7: dict[str, Any]) -> dict[str, float]:
    """Verify M_0, L(1-y_0), M_1, L(y_0) PSD consistency across all 10 B_3 irreps
    and P_2(C_7^2) / 1D A1 / slab_10 consistency on the exact k=32 tight-face witness.
    """
    lays = res7["exact_enumeration"]["k32"]["witness"]["layers_u64"]
    verts = sorted(x * 49 + i for x, m in enumerate(lays) for i in range(49) if (m >> i) & 1)
    data = ts.build_terwilliger_sdp_data(7, 3, 32.0 ** (1.0 / 3.0), eff_only=False, use_clique_localizer=True)
    lin = ts._build_objectives_and_linear_constraints(data)
    phys = pt.build_phys_3pt_info(data)
    z_t, p_t, s_t = pt.witness_moments(verts, data, phys)
    min_eigs = {"M0": 1e9, "L1my": 1e9, "M1": 1e9, "Ly": 1e9}
    max_sum_err = 0.0
    for bd in data["blocks"]:
        m = bd["size"]
        iu, ic = np.triu_indices(m)
        def to_mat(v):
            M = np.zeros((m, m), dtype=float)
            M[iu, ic] = v
            M[ic, iu] = v
            return M
        M0 = to_mat(bd["A_m0"] @ z_t + bd["c_m0"])
        X = to_mat(bd["A_x"] @ z_t + bd["cx_vec"])
        Ly = to_mat(bd["A_ly"] @ z_t + bd["c_ly"])
        M1 = X - M0
        L1my = X - Ly
        min_eigs["M0"] = min(min_eigs["M0"], float(np.linalg.eigvalsh(M0)[0]))
        min_eigs["M1"] = min(min_eigs["M1"], float(np.linalg.eigvalsh(M1)[0]))
        min_eigs["Ly"] = min(min_eigs["Ly"], float(np.linalg.eigvalsh(Ly)[0]))
        min_eigs["L1my"] = min(min_eigs["L1my"], float(np.linalg.eigvalsh(L1my)[0]))
        max_sum_err = max(max_sum_err, float(np.max(np.abs((M0 + M1) - (Ly + L1my)))))
    s_pred = phys["S_map"] @ z_t + phys["s_const"]
    return {
        "M0_min_eig": min_eigs["M0"],
        "M1_min_eig": min_eigs["M1"],
        "Ly_min_eig": min_eigs["Ly"],
        "L1my_min_eig": min_eigs["L1my"],
        "M0_plus_M1_minus_Ly_plus_L1my_max": max_sum_err,
        "S_map_max_err": float(np.max(np.abs(s_pred - s_t))),
        "p_phys_max_err": float(np.max(np.abs(lin["P_inv"] @ z_t + lin["p_inv_const"] - p_t))),
    }


def verify_2pt_cuts_pool_v5(p5: np.ndarray) -> dict[str, float]:
    """Verify 1D A1 lines AND slab_10 (2-layer slab sum <= 10*k) on ALL 32,199 pool_v5 vectors!"""
    r0 = np.zeros(17); r0[0] = 1.0 / 343.0
    r2 = np.zeros(17); r2[1] = 1.0 / (6.0 * 343.0)
    r3 = np.zeros(17); r3[2] = 1.0 / (6.0 * 343.0)
    A1 = np.array([
        -(r0 - 2.0 * r2 + r3),
        -(2.0 * r0 - r2 - 4.0 * r3),
        (2.0 * r0 - r2 - r3),
        (r0 - r2 - r3),
    ], dtype=float)
    b1 = np.array([0.0, 0.0, 3.0 / 7.0, 1.0 / 7.0], dtype=float)
    max_a1_viol = float((p5 @ A1.T - b1[None, :]).max())

    # slab_10 in terms of orbit counts n_o:
    # For any 2-layer slab S_a = {(x,y,z) : x in {a, a+1}},
    # sum_{v in S_a} p(v) = (1/k) * sum_{u,v in I : (v_0 - u_0) in {a, a+1}} 1 <= 10!
    # In terms of n_o: coeff[o] = (1/mult_o) * #{delta in orb_o : delta_0 in {a, a+1}}!
    # Since n_0 = k, inequality is: coeff @ n <= 10 * n_0!
    coords = pc.s4.ORB7_3_COORDS
    S_rows = np.zeros((4, 17), dtype=float)
    for oi, (a_, b_, c_) in enumerate(coords):
        pts = set()
        for p in itertools.permutations((a_, b_, c_)):
            for s0 in (1, -1):
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        pts.add(((s0 * p[0]) % 7, (s1 * p[1]) % 7, (s2 * p[2]) % 7))
        mult = float(len(pts))
        for ai, a in enumerate((0, 1, 2, 3)):
            cnt = sum(1 for (x, y, z) in pts if x in (a, (a + 1) % 7))
            S_rows[ai, oi] = cnt / mult
    # Check S_rows @ n - 10 * n_0 <= 0!
    S_rows[:, 0] -= 10.0
    max_slab_viol = float((p5 @ S_rows.T).max())
    assert max_a1_viol <= 1e-12, f"A1 failed pool_v5: {max_a1_viol}"
    assert max_slab_viol <= 1e-12, f"slab_10 failed pool_v5: {max_slab_viol}"
    return {
        "pool_v5_count": int(len(p5)),
        "A1_max_viol": max_a1_viol,
        "slab_10_max_viol": max_slab_viol,
    }


def ruiz_scale_sym(
    q_obj: np.ndarray,
    A: sparse.csc_matrix,
    b: np.ndarray,
    m_lin: int,
    blk_sizes: list[int],
    n_iters: int = 10,
    cost_scale: bool = True,
) -> tuple[np.ndarray, sparse.csc_matrix, np.ndarray, np.ndarray, np.ndarray, float]:
    """Symmetric Ruiz equilibration (adapted from Clarabel/COSMO/OSQP) preserving
    exact PSD congruence scaling D_b M_b D_b >= 0!
    Returns (q_s, A_s, b_s, Dx, Dr_full, c_cost).
    Exact unscaling: x = Dx * x_s, z = c_cost * Dr_full * z_s (Wait: if q_s = c_cost * Dx * q:
    dual stationarity A_s^T z_s + q_s = Dx * (A^T (Dr_full * z_s) + c_cost * q) = 0,
    so z = (Dr_full * z_s) / c_cost!).
    """
    n_vars = A.shape[1]
    n_rows = A.shape[0]
    D_blks = [np.ones(m_b, dtype=float) for m_b in blk_sizes]
    blk_maps = []
    cur = m_lin
    for m_b in blk_sizes:
        ns = m_b * (m_b + 1) // 2
        sr, sc = pp.svec_rc(m_b)
        blk_maps.append((m_b, cur, cur + ns, sr, sc))
        cur += ns
    assert cur == n_rows

    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    row_inv_sc = np.ones(n_rows, dtype=float)
    for _m_b, i0, i1, sr, sc in blk_maps:
        row_inv_sc[i0:i1] = np.where(sr == sc, 1.0, inv_sqrt2)

    Aw = A.tocoo()
    ar = Aw.row.astype(np.int32)
    ac = Aw.col.astype(np.int32)
    av = Aw.data.astype(float).copy()
    qw = q_obj.astype(float).copy()
    bw = b.astype(float).copy()
    Dx = np.ones(n_vars, dtype=float)
    Dr_full = np.ones(n_rows, dtype=float)
    c_cost = 1.0

    for _ in range(n_iters):
        # Row infinity norms (exclude b in pure A Ruiz? Including b helps tight feasibility!)
        row_inf = np.abs(bw) * row_inv_sc
        np.maximum.at(row_inf, ar, np.abs(av) * row_inv_sc[ar])

        dr_lin = np.ones(m_lin, dtype=float)
        nz = row_inf[:m_lin] > 1e-30
        dr_lin[nz] = np.clip(1.0 / np.sqrt(row_inf[:m_lin][nz]), 1e-5, 1e5)

        dr_step = np.ones(n_rows, dtype=float)
        dr_step[:m_lin] = dr_lin
        for bi, (m_b, i0, i1, sr, sc) in enumerate(blk_maps):
            ri = row_inf[i0:i1]
            mat_inf = np.zeros(m_b, dtype=float)
            np.maximum.at(mat_inf, sr, ri)
            np.maximum.at(mat_inf, sc, ri)
            db = np.ones(m_b, dtype=float)
            nzb = mat_inf > 1e-30
            db[nzb] = np.clip(1.0 / np.sqrt(mat_inf[nzb]), 1e-5, 1e5)
            D_blks[bi] *= db
            dr_step[i0:i1] = db[sr] * db[sc]

        Dr_full *= dr_step
        av *= dr_step[ar]
        bw *= dr_step

        col_inf = np.abs(qw)
        np.maximum.at(col_inf, ac, np.abs(av))
        dx = np.ones(n_vars, dtype=float)
        nzc = col_inf > 1e-30
        dx[nzc] = np.clip(1.0 / np.sqrt(col_inf[nzc]), 1e-5, 1e5)
        Dx *= dx
        av *= dx[ac]
        qw *= dx

        if cost_scale:
            q_norm = float(np.max(np.abs(qw)))
            if q_norm > 1e-30:
                cs = float(np.clip(1.0 / math.sqrt(q_norm), 1e-3, 1e3))
                c_cost *= cs
                qw *= cs

    return qw, sparse.csc_matrix((av, (ar, ac)), shape=A.shape), bw, Dx, Dr_full, c_cost


def build_base_context(k: int, V7: np.ndarray) -> dict[str, Any]:
    """Build reusable k-dependent SDP base matrices (independent of objective a_n)."""
    rho = float(k) ** (1.0 / 3.0)
    data = ts.build_terwilliger_sdp_data(7, 3, rho, eff_only=False, use_clique_localizer=True)
    lin = ts._build_objectives_and_linear_constraints(data)
    phys = pt.build_phys_3pt_info(data)
    fams = pt.build_all_3pt_cut_families(data, lin, phys)
    n_vars = data["n_vars"]
    M_n, c_n = p3.build_p_to_n3d_map(data)

    eq_rows = [lin["phi_c"], lin["ee_c"]]
    eq_rhs = [1.0 - float(lin["phi_const"]), -float(lin["ee_const"])]

    ub_parts = [sparse.csc_matrix(lin["A_ub_2pt"])]
    bub_parts = [lin["b_ub_2pt"].astype(float).copy()]

    p_var_idx = data["p_var_idx"]
    p_nn = np.zeros((len(p_var_idx), n_vars), dtype=float)
    for r_i, vid in enumerate(sorted(p_var_idx.values())):
        p_nn[r_i, vid] = -1.0
    ub_parts.append(sparse.csc_matrix(p_nn))
    bub_parts.append(np.zeros(len(p_var_idx), dtype=float))

    # Exact 1D A1 lines ONLY: (0,0,0), (0,0,2), (0,0,3)
    r0 = np.zeros(17, dtype=float); r0[0] = 1.0 / 343.0
    r2 = np.zeros(17, dtype=float); r2[1] = 1.0 / (6.0 * 343.0)
    r3 = np.zeros(17, dtype=float); r3[2] = 1.0 / (6.0 * 343.0)
    A1_n = np.array([
        -(r0 - 2.0 * r2 + r3),
        -(2.0 * r0 - r2 - 4.0 * r3),
        (2.0 * r0 - r2 - r3),
        (r0 - r2 - r3),
    ], dtype=float)
    b1_n = np.array([0.0, 0.0, 3.0 / 7.0, 1.0 / 7.0], dtype=float)
    ub_parts.append(sparse.csc_matrix(A1_n @ M_n))
    bub_parts.append(b1_n - (A1_n @ c_n))

    A_ub_base = sparse.vstack(ub_parts, format="csc")
    b_ub_base = np.concatenate(bub_parts)

    E2, c2 = p3.build_p_to_e2d_map(data)
    K = V7.shape[0]
    A_eq = sparse.vstack([
        sparse.hstack([sparse.csc_matrix(np.array(eq_rows)), sparse.csc_matrix((len(eq_rows), K))]),
        sparse.hstack([sparse.csc_matrix(E2), sparse.csc_matrix(-V7.T)]),
        sparse.hstack([sparse.csc_matrix((1, n_vars)), sparse.csc_matrix(np.ones((1, K)))]),
    ], format="csc")
    b_eq = np.concatenate([np.array(eq_rhs), -c2, [1.0]])
    m_eq = len(b_eq)
    A_lam = sparse.hstack([sparse.csc_matrix((K, n_vars)), -sparse.eye(K, format="csc")], format="csc")

    psd_A_parts = []
    psd_b_parts = []
    psd_cones = []
    blk_sizes = []
    for bd in data["blocks"]:
        mb = bd["size"]
        ns = mb * (mb + 1) // 2
        perm, sc = pp.triu_row_to_clarabel_svec(mb)
        Dsc = sparse.diags(sc, format="csc")
        pad = sparse.csc_matrix((ns, K))
        for mat_a, vec_c in (
            (bd["A_m0"], bd["c_m0"]),
            (bd["A_x"] - bd["A_ly"], bd["cx_vec"] - bd["c_ly"]),
            (bd["A_x"] - bd["A_m0"], bd["cx_vec"] - bd["c_m0"]),
            (bd["A_ly"], bd["c_ly"]),
        ):
            psd_A_parts.append(sparse.hstack([(-Dsc @ mat_a.tocsr()[perm, :]).tocsc(), pad], format="csc"))
            psd_b_parts.append(sc * np.asarray(vec_c, dtype=float)[perm])
            psd_cones.append(clarabel.PSDTriangleConeT(mb))
            blk_sizes.append(mb)

    return {
        "k": k,
        "data": data,
        "lin": lin,
        "phys": phys,
        "fams": fams,
        "n_vars": n_vars,
        "K": K,
        "M_n": M_n,
        "c_n": c_n,
        "A_eq": A_eq,
        "b_eq": b_eq,
        "m_eq": m_eq,
        "A_ub_base": A_ub_base,
        "b_ub_base": b_ub_base,
        "A_lam": A_lam,
        "psd_A_parts": psd_A_parts,
        "psd_b_parts": psd_b_parts,
        "psd_cones": psd_cones,
        "blk_sizes": blk_sizes,
    }


def solve_once(
    ctx: dict[str, Any],
    a_n: np.ndarray,
    extra_A: np.ndarray | None = None,
    extra_b: np.ndarray | None = None,
    ruiz_iters: int = 10,
    cost_scale: bool = True,
    eq_enable: bool = False,
    tol: float = 1e-8,
    max_iter: int = 300,
    static_reg: float = 1e-8,
    dynamic_reg_eps: float = 1e-13,
) -> tuple[dict[str, Any], np.ndarray]:
    k = ctx["k"]
    n_vars = ctx["n_vars"]
    K = ctx["K"]
    n_tot = n_vars + K
    q_z = -(ctx["M_n"].T @ a_n)
    obj_const = float(a_n @ ctx["c_n"])
    q_ext = np.concatenate([q_z, np.zeros(K)])

    if extra_A is not None and len(extra_b) > 0:
        A_ub = sparse.vstack([ctx["A_ub_base"], sparse.csc_matrix(extra_A)], format="csc")
        b_ub = np.concatenate([ctx["b_ub_base"], extra_b])
    else:
        A_ub = ctx["A_ub_base"]
        b_ub = ctx["b_ub_base"]
    m_ub = len(b_ub)
    m_eq = ctx["m_eq"]
    m_lin = m_eq + m_ub + K

    A_parts = [
        ctx["A_eq"],
        sparse.hstack([A_ub, sparse.csc_matrix((m_ub, K))], format="csc"),
        ctx["A_lam"],
    ] + ctx["psd_A_parts"]
    b_parts = [ctx["b_eq"], b_ub, np.zeros(K)] + ctx["psd_b_parts"]
    cones = [clarabel.ZeroConeT(m_eq), clarabel.NonnegativeConeT(m_ub + K)] + ctx["psd_cones"]

    A_full = sparse.vstack(A_parts, format="csc")
    b_full = np.concatenate(b_parts)
    blk_sizes = ctx["blk_sizes"]

    t0 = time.perf_counter()
    if ruiz_iters > 0:
        q_s, A_s, b_s, Dx, Dr_full, c_cost = ruiz_scale_sym(
            q_ext, A_full, b_full, m_lin, blk_sizes, n_iters=ruiz_iters, cost_scale=cost_scale
        )
    else:
        q_s, A_s, b_s = q_ext, A_full, b_full
        Dx = np.ones(n_tot, dtype=float)
        Dr_full = np.ones(len(b_full), dtype=float)
        c_cost = 1.0

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    settings.equilibrate_enable = eq_enable
    settings.static_regularization_constant = static_reg
    settings.dynamic_regularization_eps = dynamic_reg_eps
    settings.max_iter = max_iter
    settings.iterative_refinement_enable = True
    sol = clarabel.DefaultSolver(sparse.csc_matrix((n_tot, n_tot)), q_s, A_s, b_s, cones, settings).solve()
    st = str(sol.status)
    dt = time.perf_counter() - t0

    x_orig = Dx * np.asarray(sol.x, dtype=float)
    z_orig = (Dr_full * np.asarray(sol.z, dtype=float)) / c_cost

    # Exact dual feasibility check & projection into K* if any entry < 0
    y_nn = z_orig[m_eq:m_lin].copy()
    min_y_raw = float(y_nn.min())
    z_proj = z_orig.copy()
    n_proj_lin = int(np.sum(y_nn < 0.0))
    if n_proj_lin > 0:
        z_proj[m_eq:m_lin] = np.maximum(0.0, y_nn)

    min_eig_raw = float("inf")
    n_proj_blk = 0
    cur = m_lin
    sq2 = math.sqrt(2.0)
    for m_b in blk_sizes:
        ns = m_b * (m_b + 1) // 2
        Z_b = pc.svec_to_sym(z_orig[cur:cur + ns], m_b)
        ev, U = np.linalg.eigh(Z_b)
        if ev[0] < min_eig_raw:
            min_eig_raw = float(ev[0])
        if ev[0] < 0.0:
            n_proj_blk += 1
            Z_p = (U * np.maximum(0.0, ev)[None, :]) @ U.T
            idx = 0
            for j in range(m_b):
                for i in range(j + 1):
                    z_proj[cur + idx] = Z_p[i, j] * (1.0 if i == j else sq2)
                    idx += 1
        cur += ns
    assert cur == len(z_orig)

    # Independent unscaled dual-residual bound!
    stat = A_full.T @ z_proj + q_ext
    stat_z_abs = np.abs(stat[:n_vars])
    stat_lam_abs = np.abs(stat[n_vars:])
    stat_inf = float(np.max(np.abs(stat)))
    stat_z_l1 = float(stat_z_abs.sum())
    stat_lam_inf = float(stat_lam_abs.max())
    err_bnd = float(k) * stat_z_l1 + stat_lam_inf

    d_val_raw = float(b_full @ z_orig) + obj_const
    d_val_proj = float(b_full @ z_proj) + obj_const
    rig_ub = d_val_proj + err_bnd
    p_val = -(float(q_ext @ x_orig) - obj_const)

    # Primal residual sanity check
    s_orig = b_full - A_full @ x_orig
    eq_res_inf = float(np.max(np.abs(s_orig[:m_eq])))
    min_s_nn = float(s_orig[m_eq:m_lin].min())
    n_opt = ctx["M_n"] @ x_orig[:n_vars] + ctx["c_n"]

    rec = {
        "k": int(k),
        "status": st,
        "n_extra_cuts": 0 if extra_b is None else int(len(extra_b)),
        "primal_val": p_val,
        "dual_UB_raw": d_val_raw,
        "dual_UB_proj": d_val_proj,
        "gap": abs(d_val_proj - p_val),
        "stat_inf": stat_inf,
        "stat_z_l1": stat_z_l1,
        "stat_lam_inf": stat_lam_inf,
        "min_y_raw": min_y_raw,
        "min_eig_raw": min_eig_raw,
        "n_proj_lin": n_proj_lin,
        "n_proj_blk": n_proj_blk,
        "err_bnd": err_bnd,
        "RIG_UB": rig_ub,
        "eq_res_inf": eq_res_inf,
        "min_s_nn": min_s_nn,
        "n0": float(n_opt[0]),
        "sum_n": float(n_opt.sum()),
        "iters": int(sol.iterations),
        "solve_s": dt,
    }
    return rec, x_orig[:n_vars]


def family_violations(ctx: dict[str, Any], z_val: np.ndarray) -> dict[str, tuple[float, int]]:
    out = {}
    for nm, (A, b, _) in ctx["fams"].items():
        if len(b) == 0:
            out[nm] = (0.0, 0)
            continue
        viol = A @ z_val - b
        out[nm] = (float(viol.max()), int(np.sum(viol > 1e-4)))
    return out


def solve_active_set(
    ctx: dict[str, Any],
    label: str,
    a_n: np.ndarray,
    fam_names: list[str],
    max_rounds: int = 8,
    eps_add: float = 1e-4,
    max_add_per_round: int = 600,
    ruiz_iters: int = 10,
    cost_scale: bool = True,
    eq_enable: bool = False,
    tol: float = 1e-8,
    max_iter: int = 300,
    verbose: bool = True,
) -> dict[str, Any]:
    """Active-set cutting-plane loop adding most-violated 3-point physical-space cuts."""
    n_vars = ctx["n_vars"]
    # Build indexed pool of candidate cuts from selected families
    pool_A_parts = []
    pool_b_parts = []
    pool_fam = []
    for nm in fam_names:
        A, b, _ = ctx["fams"][nm]
        if len(b) > 0:
            pool_A_parts.append(A)
            pool_b_parts.append(b)
            pool_fam.extend([nm] * len(b))
    pool_A = np.vstack(pool_A_parts) if pool_A_parts else np.zeros((0, n_vars))
    pool_b = np.concatenate(pool_b_parts) if pool_b_parts else np.zeros(0)
    active_mask = np.zeros(len(pool_b), dtype=bool)
    history = []
    best_rig = None

    for rd in range(max_rounds + 1):
        if np.any(active_mask):
            ex_A = pool_A[active_mask]
            ex_b = pool_b[active_mask]
        else:
            ex_A = None
            ex_b = None
        rec, z_val = solve_once(
            ctx, a_n, ex_A, ex_b,
            ruiz_iters=ruiz_iters, cost_scale=cost_scale,
            eq_enable=eq_enable, tol=tol, max_iter=max_iter,
        )
        rec["round"] = rd
        rec["mode"] = label
        # Evaluate violations over pool
        if len(pool_b) > 0:
            viols = pool_A @ z_val - pool_b
            rem_viols = np.where(~active_mask, viols, -1e9)
            max_v = float(rem_viols.max())
            n_v = int(np.sum(rem_viols > eps_add))
        else:
            max_v = 0.0
            n_v = 0
        rec["max_unadded_viol"] = max_v
        rec["n_unadded_viol"] = n_v
        history.append(rec)

        if rec["min_eig_raw"] > 0.0 and rec["min_y_raw"] > 0.0:
            if best_rig is None or rec["RIG_UB"] < best_rig["RIG_UB"]:
                best_rig = dict(rec)

        if verbose:
            print(f"  k={ctx['k']:2d} [{label:4s}] r={rd} cuts={rec['n_extra_cuts']:4d} "
                  f"st={rec['status']:14s} it={rec['iters']:3d} pv={rec['primal_val']:+.6f} "
                  f"dv={rec['dual_UB_proj']:+.6f} RIG={rec['RIG_UB']:+.6f} "
                  f"maxV={max_v:.2e} ({n_v:4d}) minZ={rec['min_eig_raw']:+.1e} miny={rec['min_y_raw']:+.1e} ({rec['solve_s']:.1f}s)",
                  flush=True)

        if rd == max_rounds or max_v <= eps_add or n_v == 0:
            break
        # Add top violated cuts (capped at max_add_per_round)
        cand_idx = np.flatnonzero(~active_mask & (viols > eps_add))
        if len(cand_idx) > max_add_per_round:
            order = np.argsort(-viols[cand_idx])[:max_add_per_round]
            cand_idx = cand_idx[order]
        active_mask[cand_idx] = True

    # Count added cuts per family
    added_by_fam: dict[str, int] = {}
    for idx in np.flatnonzero(active_mask):
        nm = pool_fam[int(idx)]
        added_by_fam[nm] = added_by_fam.get(nm, 0) + 1

    return {
        "k": int(ctx["k"]),
        "mode": label,
        "history": history,
        "final": history[-1],
        "best_strict_rig": best_rig,
        "added_by_family": added_by_fam,
    }


def main():
    res7 = json.loads((C7 / "results.json").read_text())
    a_p = np.array([o["a_pure"] for o in res7["orbits"]], dtype=float)
    a_w = np.array([o["a_w3w5"] for o in res7["orbits"]], dtype=float)
    tau = float(res7["tau_LP_min_d6_th"])
    _, V7, _ = pc.s4.c3.enum_p2_c7sq()

    # 1. Quick diagnostic probe on k=14, k=31, k=32 (base solve -> check EVERY family's violations!)
    print(f"=== DIAGNOSTIC PROBE: Base P_3+1D+P_2 Violations Across All 13 3-Point Cut Families (tau={tau:+.9f}) ===")
    for k in (14, 31, 32):
        ctx = build_base_context(k, V7)
        rec, z0 = solve_once(ctx, a_p, ruiz_iters=10, cost_scale=True, eq_enable=False, tol=1e-8)
        viols = family_violations(ctx, z0)
        print(f"\n--- k={k} base: st={rec['status']} it={rec['iters']} pv={rec['primal_val']:+.6f} dv={rec['dual_UB_proj']:+.6f} RIG={rec['RIG_UB']:+.6f} ---")
        for nm, (mv, nv) in sorted(viols.items(), key=lambda x: -x[1][0]):
            if mv > 1e-6:
                print(f"    {nm:12s}: max_viol={mv:+.5e}  n(>1e-4)={nv}")
            else:
                print(f"    {nm:12s}: satisfied ({mv:+.2e})")


if __name__ == "__main__":
    main()
