#!/usr/bin/env python3
"""Exact CLARABEL (+ Ruiz-10 scaling) solver using ExactGeneralOrbitTransform
for:
  1. C_5^4 2-step calibration controls: u in {(0,0,0,2), (0,0,2,2), (0,2,2,2), (2,2,2,2)}
     (exact theta and active-set Schrijver theta'!).
  2. C_7^4 2-step exact Lovasz theta(H_u) cross-check (if nnz/Schur complement fits easily!)
     for u in {(0,0,0,2), (0,0,0,3), (2,2,2,2), (3,3,3,3)}!
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import clarabel
import numpy as np
import scipy.sparse as sp

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE_DIR)
from sym_transform import ExactGeneralOrbitTransform, pack_sym, unpack_sym, vartheta_cn


def ruiz_scale_eq(A_eq: sp.csc_matrix, n_iters: int = 10) -> tuple[sp.csc_matrix, np.ndarray]:
    """Row-only Ruiz-10 equilibration preserving the PSD block structure (so PSD cone stays -I*x!)."""
    A = A_eq.tocsr().astype(np.float64)
    m = A.shape[0]
    r_tot = np.ones(m, dtype=np.float64)
    for _ in range(n_iters):
        rn = np.sqrt(np.asarray(A.power(2).sum(axis=1)).ravel())
        rn = np.where(rn < 1e-12, 1.0, rn)
        # Note: row-only Ruiz converges in 1 step to exact unit L2 norm rows!
        inv_rn = 1.0 / rn
        A = sp.diags(inv_rn) @ A
        r_tot *= inv_rn
        if np.max(np.abs(rn - 1.0)) < 1e-12:
            break
    return A.tocsc(), r_tot


def solve_clarabel_from_trf(
    trf: ExactGeneralOrbitTransform,
    enforce_ne: bool = True,
    tol_cut: float = 1e-7,
    max_rounds: int = 20,
    max_cuts_per_round: int = 300,
    label: str = "",
) -> dict:
    """Solve Lovasz theta (and optionally active-set Schrijver theta') in the
    EXACT scaled Frobenius-isometric basis of ExactGeneralOrbitTransform!

    Primal problem in scaled coords u (where u_bi = sqrt(d_ir) * pack_sym(Xblk_bi)):
      min   -<j_hat, u>
      s.t.  <tr_hat, u> = 1
            <e_k_hat, u> = 0   for k = 0..n_e-1
            <ne_k_hat, u> >= 0 for active cuts k
            unpack(u_bi) in PSD(m_bi)
    """
    t0 = time.time()
    n_d, n_e, n_ne = trf.n_d, trf.n_e, trf.n_ne
    tot = trf.tot_vars
    c_obj = -trf.j_hat.copy()

    # Build exact equality matrix A_eq: row 0 = trace, rows 1..n_e = edges (unit-scaled orbit vectors!)
    # Notice: orbits_to_u(e_k) = c_k * g_k_hat, so dividing by c_k gives unit orbit indicator!
    # Wait: <orbits_to_u(e_k), u> == c_k * g_k(u)! Dividing by sqrt(c_k) gives unit Frobenius norm!
    e_rows, e_cols, e_vals = [], [], []
    # Trace row
    nz = np.nonzero(np.abs(trf.tr_hat) > 1e-14)[0]
    e_rows.append(np.zeros(len(nz), dtype=np.int32))
    e_cols.append(nz.astype(np.int32))
    e_vals.append(trf.tr_hat[nz])

    # Edge rows: build via sparse scatter (or direct orbits_to_u!)
    t_build = time.time()
    g_tmp = np.zeros(trf.n_all, dtype=np.float64)
    for k in range(n_e):
        g_tmp[n_d + k] = 1.0 / trf.e_counts[k]
        u_row = trf.orbits_to_u(g_tmp)
        g_tmp[n_d + k] = 0.0
        nz = np.nonzero(np.abs(u_row) > 1e-13)[0]
        if len(nz):
            e_rows.append(np.full(len(nz), 1 + k, dtype=np.int32))
            e_cols.append(nz.astype(np.int32))
            e_vals.append(u_row[nz])
    n_eq = 1 + n_e
    A_eq_raw = sp.csc_matrix(
        (np.concatenate(e_vals), (np.concatenate(e_rows), np.concatenate(e_cols))),
        shape=(n_eq, tot),
    )
    # Ruiz-10 row equilibration!
    A_eq, r_sc = ruiz_scale_eq(A_eq_raw, n_iters=10)
    b_eq = np.zeros(n_eq, dtype=np.float64)
    b_eq[0] = r_sc[0] * 1.0
    print(f"  [{label}] built A_eq {A_eq.shape} nnz={A_eq.nnz} ({time.time()-t_build:.2f}s)", flush=True)

    # Prebuild PSD cone block (-P_row_to_col * u in PSDTriangleConeT)
    # NOTE: sym_transform.pack_sym uses row-major upper triangle (np.triu_indices),
    # while Clarabel PSDTriangleConeT expects COLUMN-major upper triangle (for j: for i<=j).
    psd_r_list, psd_c_list = [], []
    p_off = 0
    for blk in trf.blocks:
        m = blk["m"]
        off = trf.var_offsets[trf.blocks.index(blk)]
        # Build row-major index lookup for (i, j) with i <= j
        iu_r, iu_c = np.triu_indices(m)
        row_idx = {}
        for k_r in range(len(iu_r)):
            row_idx[(int(iu_r[k_r]), int(iu_c[k_r]))] = k_r
        col_to_row = np.array(
            [row_idx[(i, j)] for j in range(m) for i in range(j + 1)], dtype=np.int32
        )
        nv = m * (m + 1) // 2
        psd_r_list.append(np.arange(p_off, p_off + nv, dtype=np.int32))
        psd_c_list.append(off + col_to_row)
        p_off += nv
    psd_r = np.concatenate(psd_r_list)
    psd_c = np.concatenate(psd_c_list)
    psd_d = np.full(tot, -1.0, dtype=np.float64)
    P = sp.csc_matrix((tot, tot), dtype=np.float64)

    def build_ne_row(k: int):
        g_tmp[n_d + n_e + k] = 1.0 / trf.ne_counts[k]
        u_row = trf.orbits_to_u(g_tmp)
        g_tmp[n_d + n_e + k] = 0.0
        nz = np.nonzero(np.abs(u_row) > 1e-13)[0]
        return nz.astype(np.int32), u_row[nz]

    def run_once(active_cuts: list[int], cut_cache: dict):
        n_cuts = len(active_cuts)
        if n_cuts:
            cr, cc, cd = [], [], []
            cut_norms = []
            for ci, k in enumerate(active_cuts):
                cols, vals = cut_cache[k]
                rn = max(float(np.linalg.norm(vals)), 1e-12)
                cut_norms.append(rn)
                cr.append(np.full(len(cols), ci, dtype=np.int32))
                cc.append(cols)
                cd.append(-vals / rn)
            A_in = sp.csc_matrix(
                (np.concatenate(cd), (np.concatenate(cr), np.concatenate(cc))),
                shape=(n_cuts, tot),
            )
            A_psd = sp.csc_matrix((psd_d, (psd_r, psd_c)), shape=(tot, tot))
            A = sp.vstack([A_eq, A_in, A_psd], format="csc")
            b = np.concatenate([b_eq, np.zeros(n_cuts + tot, dtype=np.float64)])
            cones = [clarabel.ZeroConeT(n_eq), clarabel.NonnegativeConeT(n_cuts)]
        else:
            A_psd = sp.csc_matrix((psd_d, (psd_r, psd_c)), shape=(tot, tot))
            A = sp.vstack([A_eq, A_psd], format="csc")
            b = np.concatenate([b_eq, np.zeros(tot, dtype=np.float64)])
            cones = [clarabel.ZeroConeT(n_eq)]
        for blk in trf.blocks:
            cones.append(clarabel.PSDTriangleConeT(blk["m"]))
        settings = clarabel.DefaultSettings()
        settings.verbose = False
        settings.tol_gap_abs = 1e-9
        settings.tol_gap_rel = 1e-9
        settings.tol_feas = 1e-9
        settings.max_iter = 200
        solver = clarabel.DefaultSolver(P, c_obj, A, b, cones, settings)
        sol = solver.solve()
        x = np.array(sol.x, dtype=np.float64)
        z = np.array(sol.z, dtype=np.float64)
        p_obj = -float(sol.obj_val)
        d_obj = -float(np.dot(b, z))
        dual_res = float(np.linalg.norm(A.T @ z + c_obj))
        # Exact primal eval via ExactGeneralOrbitTransform!
        g_x = trf.u_to_orbits(x)
        tr_x = float(np.dot(trf.d_counts, g_x[:n_d]))
        e_res = float(np.max(np.abs(g_x[n_d : n_d + n_e])))
        ne_vals = g_x[n_d + n_e :]
        min_ne = float(np.min(ne_vals)) if n_ne else 0.0
        n_viol = int(np.sum(ne_vals < -tol_cut)) if n_ne else 0
        min_p_eig, _ = trf.min_and_max_eig(x)
        # Min dual PSD eig (note: dual PSD blocks live in z[n_eq+n_cuts:] in COLUMN-major order!)
        d_off = n_eq + n_cuts
        min_d_eig = 1e9
        rt2 = math.sqrt(2.0)
        for blk in trf.blocks:
            m = blk["m"]
            nv = m * (m + 1) // 2
            zv = z[d_off : d_off + nv]
            Zblk = np.zeros((m, m), dtype=np.float64)
            idx_c = 0
            for j in range(m):
                for i in range(j + 1):
                    val = zv[idx_c] if i == j else zv[idx_c] / rt2
                    Zblk[i, j] = val
                    Zblk[j, i] = val
                    idx_c += 1
            ev = np.linalg.eigvalsh(Zblk)
            if ev[0] < min_d_eig:
                min_d_eig = float(ev[0])
            d_off += nv
        y_cuts = (z[n_eq : n_eq + n_cuts] / np.array(cut_norms)) if n_cuts else np.array([])
        return {
            "status": str(sol.status),
            "iters": int(sol.iterations),
            "p_obj": p_obj,
            "d_obj": d_obj,
            "tr_err": tr_x - 1.0,
            "e_res": e_res,
            "dual_res": dual_res,
            "min_primal_eig": min_p_eig,
            "min_dual_eig": min_d_eig,
            "min_ne": min_ne,
            "n_viol": n_viol,
            "neg_mass_w": float(np.sum(trf.ne_counts * np.maximum(0.0, -ne_vals))) if n_ne else 0.0,
            "y_max": float(np.max(y_cuts)) if n_cuts else 0.0,
            "sum_y_cuts": float(np.sum(np.maximum(0.0, y_cuts))) if n_cuts else 0.0,
            "ne_vals": ne_vals,
            "g_x": g_x,
        }

    active_cuts: list[int] = []
    cut_set: set[int] = set()
    cut_cache: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    res0 = run_once(active_cuts, cut_cache)
    rounds = [{k: v for k, v in res0.items() if k not in ("ne_vals", "g_x")}]
    rounds[0]["round"] = 0
    rounds[0]["cuts"] = 0
    last = res0

    if enforce_ne:
        for rd in range(1, max_rounds + 1):
            viol = np.nonzero(last["ne_vals"] < -tol_cut)[0]
            new_v = [int(k) for k in viol if int(k) not in cut_set]
            if not new_v:
                break
            new_v.sort(key=lambda k: last["ne_vals"][k])
            for k in new_v[:max_cuts_per_round]:
                cut_set.add(k)
                active_cuts.append(k)
                cut_cache[k] = build_ne_row(k)
            res = run_once(active_cuts, cut_cache)
            rec = {k: v for k, v in res.items() if k not in ("ne_vals", "g_x")}
            rec["round"] = rd
            rec["cuts"] = len(active_cuts)
            rounds.append(rec)
            if "Solved" not in res["status"] and "AlmostSolved" not in res["status"]:
                print(f"  [{label}] rd={rd} status={res['status']} cuts={len(active_cuts)} -> stop", flush=True)
                break
            last = res
            if res["n_viol"] == 0:
                break

    vd_m2 = vartheta_cn(trf.n) ** trf.d - 2.0
    print(
        f"[{label}] theta={res0['p_obj']:.8f} ({res0['status']}, {res0['iters']}it, minNE0={res0['min_ne']:+.2e}, viol0={res0['n_viol']}) "
        f"| theta'={last['p_obj']:.8f} ({last['status']}, cuts={len(active_cuts)}, minNE={last['min_ne']:+.2e}) "
        f"| sch_gap={res0['p_obj']-last['p_obj']:.6f} | v^d-2={vd_m2:.6f} ({time.time()-t0:.2f}s)",
        flush=True,
    )
    return {
        "label": label,
        "n": trf.n,
        "d": trf.d,
        "u": list(trf.u),
        "m_V": trf.m,
        "G_name": trf.g_name,
        "G_size": trf.G_size,
        "n_edge_orbs": n_e,
        "n_ne_orbs": n_ne,
        "tot_vars": tot,
        "theta": res0["p_obj"],
        "theta_dual": res0["d_obj"],
        "theta_status": res0["status"],
        "theta_residuals": {k: v for k, v in res0.items() if k not in ("ne_vals", "g_x", "p_obj", "d_obj", "status")},
        "theta_prime": last["p_obj"],
        "theta_prime_dual": last["d_obj"],
        "theta_prime_status": last["status"],
        "theta_prime_residuals": {k: v for k, v in last.items() if k not in ("ne_vals", "g_x", "p_obj", "d_obj", "status")},
        "sch_gap": res0["p_obj"] - last["p_obj"],
        "v_d_minus_2": vd_m2,
        "theta_minus_target": res0["p_obj"] - vd_m2,
        "theta_prime_minus_target": last["p_obj"] - vd_m2,
        "rounds": rounds,
        "elapsed_s": round(time.time() - t0, 2),
    }


def main():
    out = {"theta_C5": vartheta_cn(5), "theta_C7": vartheta_cn(7), "C5_4_2step": [], "C7_3_2step_check": []}
    print("=== C_5^4 2-step EXACT (CLARABEL + Ruiz-10) ===", flush=True)
    for u in [(0, 0, 0, 2), (0, 0, 2, 2), (0, 2, 2, 2), (2, 2, 2, 2)]:
        trf = ExactGeneralOrbitTransform(5, u)
        res = solve_clarabel_from_trf(trf, enforce_ne=True, tol_cut=1e-7, max_rounds=20, label=f"C5^4 u={u}")
        out["C5_4_2step"].append(res)

    print("\n=== C_7^3 2-step EXACT cross-check (CLARABEL + Ruiz-10) ===", flush=True)
    for u in [(2, 2, 2), (3, 3, 3), (0, 0, 2), (0, 0, 3)]:
        trf = ExactGeneralOrbitTransform(7, u)
        res = solve_clarabel_from_trf(trf, enforce_ne=True, tol_cut=1e-7, max_rounds=20, label=f"C7^3 u={u}")
        out["C7_3_2step_check"].append(res)

    out_path = os.path.join(BASE_DIR, "c5_4_and_c7_3_clarabel.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
