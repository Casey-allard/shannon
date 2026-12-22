#!/opt/homebrew/opt/python@3.15/bin/python3
"""Cutting-plane SDP solver:
    Ruiz-10 B_3-symmetric P_3(C_7^3) + 3pt + Joint-16D/17D + Exact 2-Color 2-Layer Slab (tc_a0..a3).

Also includes optional k=31 Z_2 x D_4 40-orbit profile coupling with exact stat_n40_inf tracking.
All saved receipts include ALL individual dual-residual components:
  dual_UB_proj, stat_z_l1, stat_lam_inf, stat_n40_inf, err_bnd, RIG_UB,
  minZ_raw, miny_raw, n_proj, solver_status.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import clarabel
import numpy as np
from scipy import sparse

HERE = Path(__file__).resolve().parent
C8 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk8/alpha_d6_anew_k31")
C9 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk9/alpha_d6_anew_p3")
C10 = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_dual-frontier-axioms-agy/chunk10/alpha_d6_anew_joint16d")
for _p in (str(HERE), str(C8), str(C9), str(C10)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import twocolor_slab as tc  # noqa: E402
import joint_p2 as jp  # noqa: E402
import exp_joint16d as ej  # noqa: E402
import exp_k14 as ek  # noqa: E402
import p3_solver as ps  # noqa: E402
import slab_p2_cuts as sp2  # noqa: E402
import k31_profiles as kp  # noqa: E402
import k31_profile_p3 as kp3  # noqa: E402


def normalize_receipt(rec: dict[str, Any], stat_n40_inf: float = 0.0) -> dict[str, Any]:
    """Attach canonical residual field names requested for Chunk 11 receipts."""
    out = dict(rec)
    out["dual_UB_proj"] = float(rec.get("dual_UB_proj", rec.get("dv", 0.0)))
    out["stat_z_l1"] = float(rec["stat_z_l1"])
    out["stat_lam_inf"] = float(rec["stat_lam_inf"])
    out["stat_n40_inf"] = float(stat_n40_inf)
    out["err_bnd"] = float(rec["err_bnd"])
    out["RIG_UB"] = float(rec["RIG_UB"])
    out["minZ_raw"] = float(rec.get("min_eig_raw", rec.get("minZ", 0.0)))
    out["miny_raw"] = float(rec.get("min_y_raw", rec.get("miny", 0.0)))
    out["n_proj"] = int(rec.get("n_proj_lin", 0)) + int(rec.get("n_proj_blk", 0))
    out["solver_status"] = str(rec.get("status", ""))
    return out


def solve_with_2color(
    ctx: dict[str, Any],
    label: str,
    a_n: np.ndarray,
    jmaps: dict[str, dict[str, Any]] | None,
    jseps: dict[str, jp.PolytopeSeparator] | None,
    tcmaps: dict[str, dict[str, Any]],
    tcseps: dict[str, tc.TwoColorSeparator],
    joint_names: list[str],
    tc_names: list[str],
    fams_use: list[str] | None = None,
    max_rounds: int = 12,
    eps_add: float = 1e-4,
    max_3pt_per_round: int = 400,
    max_cg_iters: int = 80,
    tol: float = 1e-7,
    max_iter: int = 300,
    extra_init_A: np.ndarray | None = None,
    extra_init_b: np.ndarray | None = None,
    verbose: bool = True,
) -> tuple[dict[str, Any], np.ndarray | None, np.ndarray | None]:
    if fams_use is None:
        fams_use = ej.FAMS_BASE

    pool_A_parts, pool_b_parts, pool_fam = [], [], []
    for nm in fams_use:
        A, b, _ = ctx["fams"][nm]
        if len(b) > 0:
            pool_A_parts.append(A)
            pool_b_parts.append(b)
            pool_fam.extend([nm] * len(b))
    pool_A = np.vstack(pool_A_parts) if pool_A_parts else np.zeros((0, ctx["n_vars"]))
    pool_b = np.concatenate(pool_b_parts) if pool_b_parts else np.zeros(0)
    active_mask = np.zeros(len(pool_b), dtype=bool)

    cut_A_rows: list[np.ndarray] = []
    cut_b_rows: list[float] = []
    cut_tags: list[str] = []
    if extra_init_A is not None and extra_init_b is not None and len(extra_init_b) > 0:
        for i in range(len(extra_init_b)):
            cut_A_rows.append(extra_init_A[i].copy())
            cut_b_rows.append(float(extra_init_b[i]))
            cut_tags.append("init")

    history = []
    best_rig = None

    for rd in range(max_rounds + 1):
        parts_A, parts_b = [], []
        if np.any(active_mask):
            parts_A.append(pool_A[active_mask])
            parts_b.append(pool_b[active_mask])
        if cut_A_rows:
            parts_A.append(np.asarray(cut_A_rows, dtype=np.float64))
            parts_b.append(np.asarray(cut_b_rows, dtype=np.float64))
        ex_A = np.vstack(parts_A) if parts_A else None
        ex_b = np.concatenate(parts_b) if parts_b else None

        rec_raw, z_val = ps.solve_once(
            ctx, a_n, ex_A, ex_b,
            ruiz_iters=10, cost_scale=True, eq_enable=False, tol=tol, max_iter=max_iter,
        )
        rec = normalize_receipt(rec_raw, stat_n40_inf=0.0)
        rec["round"] = rd
        rec["mode"] = label
        rec["n_3pt_cuts"] = int(active_mask.sum())
        rec["n_poly_cuts"] = len(cut_b_rows)

        # 3pt violations
        if len(pool_b) > 0:
            viols = pool_A @ z_val - pool_b
            rem_viols = np.where(~active_mask, viols, -1e9)
            max_v3 = float(rem_viols.max())
            n_v3 = int(np.sum(rem_viols > eps_add))
        else:
            viols = np.zeros(0)
            max_v3 = 0.0
            n_v3 = 0

        # Joint 16D/17D cuts
        new_j = 0
        max_vj = 0.0
        j_viols = {}
        t_j = time.perf_counter()
        if jmaps is not None and jseps is not None:
            for nm in joint_names:
                mp = jmaps[nm]
                x_val = mp["A"] @ z_val + mp["c"]
                v, f, g = jseps[mp["poly"]].separate(x_val, eps=eps_add)
                j_viols[nm] = float(v)
                if v > max_vj:
                    max_vj = float(v)
                if f is not None:
                    cut_A_rows.append(f @ mp["A"])
                    cut_b_rows.append(float(g - float(f @ mp["c"])))
                    cut_tags.append(f"j_{nm}")
                    new_j += 1
        dt_j = time.perf_counter() - t_j

        # Exact 2-color 2-layer slab cuts (exact C99 global oracle RHS!)
        new_tc = 0
        max_vtc = 0.0
        tc_viols = {}
        tc_cg = {}
        t_tc = time.perf_counter()
        for nm in tc_names:
            mp = tcmaps[nm]
            x_val = mp["A"] @ z_val + mp["c"]
            v, f, g, info = tcseps[nm].separate(x_val, eps=eps_add, max_cg_iters=max_cg_iters, exact_rhs_safety=1e-12)
            tc_viols[nm] = float(v)
            tc_cg[nm] = info
            if v > max_vtc:
                max_vtc = float(v)
            if f is not None:
                cut_A_rows.append(f @ mp["A"])
                cut_b_rows.append(float(g - float(f @ mp["c"])))
                cut_tags.append(nm)
                new_tc += 1
        dt_tc = time.perf_counter() - t_tc

        rec["max_v3"] = max_v3
        rec["n_v3"] = n_v3
        rec["max_vj"] = max_vj
        rec["new_j"] = new_j
        rec["j_viols"] = j_viols
        rec["max_vtc"] = max_vtc
        rec["new_tc"] = new_tc
        rec["tc_viols"] = tc_viols
        rec["tc_cg"] = tc_cg
        rec["sep_j_s"] = dt_j
        rec["sep_tc_s"] = dt_tc
        history.append(rec)

        if rec["minZ_raw"] > 0.0 and rec["miny_raw"] > 0.0:
            if best_rig is None or rec["RIG_UB"] < best_rig["RIG_UB"]:
                best_rig = dict(rec)

        if verbose:
            print(f"  k={ctx['k']:2d} [{label:4s}] r={rd:2d} c3={rec['n_3pt_cuts']:3d} cp={rec['n_poly_cuts']:3d} "
                  f"st={rec['solver_status']:13s} it={rec['iters']:3d} pv={rec['primal_val']:+.6f} "
                  f"dv={rec['dual_UB_proj']:+.6f} RIG={rec['RIG_UB']:+.6f} "
                  f"v3={max_v3:.1e}({n_v3:3d}) vj={max_vj:.1e}({new_j}) vtc={max_vtc:.1e}({new_tc}) "
                  f"minZ={rec['minZ_raw']:+.1e} miny={rec['miny_raw']:+.1e} "
                  f"({rec['solve_s']:.1f}+{dt_j:.1f}+{dt_tc:.1f}s)", flush=True)

        if rd == max_rounds or (n_v3 == 0 and new_j == 0 and new_tc == 0):
            break
        if n_v3 > 0:
            cand = np.flatnonzero(~active_mask & (viols > eps_add))
            if len(cand) > max_3pt_per_round:
                cand = cand[np.argsort(-viols[cand])[:max_3pt_per_round]]
            active_mask[cand] = True

    tag_counts: dict[str, int] = {}
    for t in cut_tags:
        tag_counts[t] = tag_counts.get(t, 0) + 1
    f3_counts: dict[str, int] = {}
    for i in np.flatnonzero(active_mask):
        nm = pool_fam[int(i)]
        f3_counts[nm] = f3_counts.get(nm, 0) + 1

    ex_A_out, ex_b_out = None, None
    pA, pb = [], []
    if np.any(active_mask):
        pA.append(pool_A[active_mask]); pb.append(pool_b[active_mask])
    if cut_A_rows:
        pA.append(np.asarray(cut_A_rows)); pb.append(np.asarray(cut_b_rows))
    if pA:
        ex_A_out = np.vstack(pA); ex_b_out = np.concatenate(pb)

    return {
        "k": int(ctx["k"]),
        "mode": label,
        "joint_names": joint_names,
        "tc_names": tc_names,
        "history": history,
        "final": history[-1],
        "best_strict_rig": best_rig,
        "f3_counts": f3_counts,
        "poly_cut_counts": tag_counts,
    }, ex_A_out, ex_b_out


def solve_profile_2color(
    ctx: dict[str, Any],
    base40: dict[str, Any],
    P_b3: np.ndarray,
    V7: np.ndarray,
    V_by_sz: list[np.ndarray],
    jmaps: dict[str, dict[str, Any]],
    jseps: dict[str, jp.PolytopeSeparator],
    tcmaps: dict[str, dict[str, Any]],
    tcseps: dict[str, tc.TwoColorSeparator],
    prof: tuple[int, ...],
    a_n: np.ndarray,
    joint_names: list[str],
    tc_names: list[str],
    fams_use: list[str] | None = None,
    max_rounds: int = 10,
    eps_add: float = 1e-4,
    max_cg_iters: int = 80,
    tol: float = 1e-7,
    max_iter: int = 300,
    verbose: bool = False,
) -> dict[str, Any]:
    if fams_use is None:
        fams_use = ej.FAMS_BASE
    k = ctx["k"]
    n_vars = ctx["n_vars"]
    K = ctx["K"]
    n_tot = n_vars + K + 40

    Lp, dist_p, dist_s = kp3.profile_rhs_and_dists(prof)
    q_z = -(ctx["M_n"].T @ a_n)
    obj_const = float(a_n @ ctx["c_n"])
    q_ext = np.concatenate([q_z, np.zeros(K + 40)])

    m_b0 = len(base40["b_eq_base"])
    A_eq = sparse.vstack([
        sparse.hstack([ctx["A_eq"], sparse.csc_matrix((ctx["m_eq"], 40))]),
        sparse.hstack([sparse.csc_matrix(ctx["M_n"]), sparse.csc_matrix((17, K)), sparse.csc_matrix(-P_b3)]),
        sparse.hstack([sparse.csc_matrix((m_b0, n_vars + K)), sparse.csc_matrix(base40["A_eq_base"])]),
        sparse.hstack([sparse.csc_matrix((4, n_vars + K)), sparse.csc_matrix(base40["L0"])]),
    ], format="csc")
    b_eq = np.concatenate([ctx["b_eq"], -ctx["c_n"], base40["b_eq_base"], Lp])
    m_eq = len(b_eq)

    pool_A_parts, pool_b_parts = [], []
    for nm in fams_use:
        A, b, _ = ctx["fams"][nm]
        if len(b) > 0:
            pool_A_parts.append(A)
            pool_b_parts.append(b)
    pool_A = np.vstack(pool_A_parts) if pool_A_parts else np.zeros((0, n_vars))
    pool_b = np.concatenate(pool_b_parts) if pool_b_parts else np.zeros(0)
    active_3pt = np.zeros(len(pool_b), dtype=bool)

    cut_z_rows: list[np.ndarray] = []
    cut_z_rhs: list[float] = []
    cut_z_tags: list[str] = []

    A_ub_40_base = np.vstack([
        -base40["F"],
        base40["R_rlt"],
        -base40["R_rlt"],
        base40["A1_40"],
        -np.eye(40),
    ])
    b_ub_40_base = np.concatenate([
        np.zeros(40),
        base40["b_rlt_hi"],
        -base40["b_rlt_lo"],
        base40["b1_40"],
        np.zeros(40),
    ])
    extra_40_rows: list[np.ndarray] = []
    extra_40_rhs: list[float] = []
    E2_12, E2_01, E_dx0 = base40["E2_12"], base40["E2_01"], base40["E_dx0"]

    psd_A_pad = [sparse.hstack([A, sparse.csc_matrix((A.shape[0], 40))], format="csc") for A in ctx["psd_A_parts"]]
    A_lam_pad = sparse.hstack([ctx["A_lam"], sparse.csc_matrix((K, 40))], format="csc")

    hist = []
    best_rig = None
    for rd in range(max_rounds + 1):
        t0 = time.perf_counter()
        ub_z_list = [ctx["A_ub_base"]]
        bub_z_list = [ctx["b_ub_base"]]
        if np.any(active_3pt):
            ub_z_list.append(sparse.csc_matrix(pool_A[active_3pt]))
            bub_z_list.append(pool_b[active_3pt])
        if cut_z_rows:
            ub_z_list.append(sparse.csc_matrix(np.asarray(cut_z_rows)))
            bub_z_list.append(np.asarray(cut_z_rhs))
        A_ub_z = sparse.vstack(ub_z_list, format="csc")
        b_ub_z = np.concatenate(bub_z_list)
        m_ub_z = len(b_ub_z)

        if extra_40_rows:
            A_ub_40 = np.vstack([A_ub_40_base, np.asarray(extra_40_rows)])
            b_ub_40 = np.concatenate([b_ub_40_base, np.asarray(extra_40_rhs)])
        else:
            A_ub_40, b_ub_40 = A_ub_40_base, b_ub_40_base
        m_ub_40 = len(b_ub_40)

        A_parts = [
            A_eq,
            sparse.hstack([A_ub_z, sparse.csc_matrix((m_ub_z, K + 40))], format="csc"),
            A_lam_pad,
            sparse.hstack([sparse.csc_matrix((m_ub_40, n_vars + K)), sparse.csc_matrix(A_ub_40)], format="csc"),
        ] + psd_A_pad
        b_parts = [b_eq, b_ub_z, np.zeros(K), b_ub_40] + ctx["psd_b_parts"]
        m_lin = m_eq + m_ub_z + K + m_ub_40
        cones = [clarabel.ZeroConeT(m_eq), clarabel.NonnegativeConeT(m_ub_z + K + m_ub_40)] + ctx["psd_cones"]
        A_full = sparse.vstack(A_parts, format="csc")
        b_full = np.concatenate(b_parts)

        q_s, A_s, b_s, Dx, Dr_full, c_cost = ps.ruiz_scale_sym(
            q_ext, A_full, b_full, m_lin, ctx["blk_sizes"], n_iters=10, cost_scale=True
        )
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.tol_gap_abs = tol
        settings.tol_gap_rel = tol
        settings.tol_feas = tol
        settings.equilibrate_enable = False
        settings.max_iter = max_iter
        settings.iterative_refinement_enable = True
        sol = clarabel.DefaultSolver(sparse.csc_matrix((n_tot, n_tot)), q_s, A_s, b_s, cones, settings).solve()
        st = str(sol.status)
        if "Infeasible" in st:
            return {"prof": list(prof), "solver_status": st, "dual_UB_proj": -1e9, "RIG_UB": -1e9, "round": rd}
        x_orig = Dx * np.asarray(sol.x, dtype=float)
        z_orig = (Dr_full * np.asarray(sol.z, dtype=float)) / c_cost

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
        for m_b in ctx["blk_sizes"]:
            ns = m_b * (m_b + 1) // 2
            Z_b = ps.pc.svec_to_sym(z_orig[cur:cur + ns], m_b)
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

        stat = A_full.T @ z_proj + q_ext
        stat_z_l1 = float(np.abs(stat[:n_vars]).sum())
        stat_lam_inf = float(np.abs(stat[n_vars:n_vars + K]).max())
        stat_n40_inf = float(np.abs(stat[n_vars + K:]).max())
        err_bnd = float(k) * stat_z_l1 + stat_lam_inf + float(k * k) * stat_n40_inf
        d_val = float(b_full @ z_proj) + obj_const
        p_val = -(float(q_ext @ x_orig) - obj_const)
        rig_ub = d_val + err_bnd
        z_val = x_orig[:n_vars]
        n40 = x_orig[n_vars + K:]

        viols = pool_A @ z_val - pool_b
        rem_viols = np.where(~active_3pt, viols, -1e9)
        max_v3 = float(rem_viols.max())
        n_v3 = int(np.sum(rem_viols > eps_add))

        v12, f12, g12 = kp3.separate_dist_conv(E2_12 @ n40, V_by_sz, dist_p, eps=eps_add)
        vs0, fs0, gs0 = kp3.separate_dist_conv(E_dx0 @ n40, V_by_sz, dist_s, eps=eps_add)
        v01, f01, g01 = sp2.separate_conv_v7(E2_01 @ n40, V7, eps=eps_add)
        add40 = 0
        if f12 is not None:
            extra_40_rows.append(f12 @ E2_12); extra_40_rhs.append(g12); add40 += 1
        if fs0 is not None:
            extra_40_rows.append(fs0 @ E_dx0); extra_40_rhs.append(gs0); add40 += 1
        if f01 is not None:
            extra_40_rows.append(f01 @ E2_01); extra_40_rhs.append(g01); add40 += 1

        new_j = 0
        max_vj = 0.0
        for nm in joint_names:
            mp = jmaps[nm]
            xv = mp["A"] @ z_val + mp["c"]
            v, f, g = jseps[mp["poly"]].separate(xv, eps=eps_add)
            if v > max_vj:
                max_vj = float(v)
            if f is not None:
                cut_z_rows.append(f @ mp["A"])
                cut_z_rhs.append(float(g - float(f @ mp["c"])))
                cut_z_tags.append(f"j_{nm}")
                new_j += 1

        new_tc = 0
        max_vtc = 0.0
        for nm in tc_names:
            mp = tcmaps[nm]
            xv = mp["A"] @ z_val + mp["c"]
            v, f, g, _info = tcseps[nm].separate(xv, eps=eps_add, max_cg_iters=max_cg_iters, exact_rhs_safety=1e-12)
            if v > max_vtc:
                max_vtc = float(v)
            if f is not None:
                cut_z_rows.append(f @ mp["A"])
                cut_z_rhs.append(float(g - float(f @ mp["c"])))
                cut_z_tags.append(nm)
                new_tc += 1

        rec_r = {
            "round": rd,
            "solver_status": st,
            "primal_val": p_val,
            "dual_UB_proj": d_val,
            "stat_z_l1": stat_z_l1,
            "stat_lam_inf": stat_lam_inf,
            "stat_n40_inf": stat_n40_inf,
            "err_bnd": err_bnd,
            "RIG_UB": rig_ub,
            "minZ_raw": min_eig_raw,
            "miny_raw": min_y_raw,
            "n_proj": n_proj_lin + n_proj_blk,
            "n_3pt": int(active_3pt.sum()),
            "n_poly": len(cut_z_rhs),
            "n_p40": len(extra_40_rhs),
            "max_v3": max_v3,
            "n_v3": n_v3,
            "max_vj": max_vj,
            "new_j": new_j,
            "max_vtc": max_vtc,
            "new_tc": new_tc,
            "add40": add40,
            "s": time.perf_counter() - t0,
        }
        hist.append(rec_r)
        if verbose:
            print(f"    prof {list(prof)} r={rd:2d} st={st:13s} dv={d_val:+.5f} RIG={rig_ub:+.5f} "
                  f"v3={max_v3:.1e} vj={max_vj:.1e}({new_j}) vtc={max_vtc:.1e}({new_tc}) "
                  f"minZ={min_eig_raw:+.1e} miny={min_y_raw:+.1e} ({rec_r['s']:.1f}s)", flush=True)
        if min_eig_raw > 0.0 and min_y_raw > 0.0:
            if best_rig is None or rig_ub < best_rig["RIG_UB"]:
                best_rig = dict(rec_r)
        if rd == max_rounds or (n_v3 == 0 and new_j == 0 and new_tc == 0 and add40 == 0):
            break
        if n_v3 > 0:
            cand = np.flatnonzero(~active_3pt & (viols > eps_add))
            if len(cand) > 400:
                cand = cand[np.argsort(-viols[cand])[:400]]
            active_3pt[cand] = True

    cut_counts: dict[str, int] = {}
    for t in cut_z_tags:
        cut_counts[t] = cut_counts.get(t, 0) + 1
    return {
        "prof": list(prof),
        "history": hist,
        "final": hist[-1],
        "best_strict_rig": best_rig,
        "cut_counts": cut_counts,
        "n_p40_cuts": len(extra_40_rows),
    }
