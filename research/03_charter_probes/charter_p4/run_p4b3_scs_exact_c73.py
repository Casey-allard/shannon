#!/usr/bin/env python3
r"""
Phase 4B-3: Exact Primal-Dual SCS (CPU_INDIRECT) Solve of Las_2(C_7^3) + CLQ_3 + CLQ_4 (+ OH7).

Eliminates all log-sum-exp scale/entropy distortion by solving the PRIMAL SDP directly in
SCS 3.3.2 (automatic Ruiz equilibration, ZERO GPU usage) across active-set cutting-plane rounds:
  - Round 0: Pure Stab_{B_3} Las_2(C_7^3) baseline calibration (~34.18)
  - Round 1: + ALL 1,291 CLQ_3 + top violated/tight CLQ_4
  - Round 2 (+ Round 3 if needed): + ALL newly violated CLQ_4 and OH7_2..4 cuts
Produces BOTH a primal witness y* (exact feasibility check across ALL 175k+ cuts) AND a
zero-tolerance dual certificate (.npz) verified by verify_p4b_las2_sa_c73.py.
"""
import json
import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")

import numpy as np
import scipy.sparse as sp
import scs

sys.path.insert(0, "/home/callard/shannon/research/03_charter_probes/charter_p4")
from run_p4b2_clq_oh7_c73 import (
    N,
    build_c73_geometry,
    build_clq_and_oh7_families,
    build_midpoint_las2_vid_d3,
    build_stab_triv_blocks_d3,
    build_witness_33_and_random_is,
    moment_vector_of_iset,
)

OUT_DIR = "/home/callard/shannon/research/03_charter_probes/charter_p4"
OUT_JSON = os.path.join(OUT_DIR, "p4b3_scs_exact_c73_out.json")
CERT_NPZ = os.path.join(OUT_DIR, "p4b3_scs_las2_clq_c73_dual_cert.npz")


def solve_scs_primal_round(stab_pkg, A_cuts_csc, tag, y_S33,
                           eps_abs=1e-5, eps_rel=1e-5, max_iters=6000, time_limit=120.0):
    """Solve primal Las_2(C_7^3) + A_cuts in SCS CPU_INDIRECT and extract exact zero-tol dual CERT_UB."""
    t0 = time.time()
    A_Z_csr = stab_pkg["A_Z_csr"]
    A_1pt_csr = stab_pkg["A_1pt_csr"]
    blocks_meta = stab_pkg["blocks_meta"]
    triv_z00_idx = stab_pkg["triv_z00_idx"]
    n_vars = A_Z_csr.shape[0]
    nx_z = stab_pkg["nx_z"]
    n_1pt = A_1pt_csr.shape[1]
    n_cuts = A_cuts_csc.shape[1] if A_cuts_csc is not None else 0

    if n_cuts > 0:
        A_lin_csc = sp.hstack([A_1pt_csr.tocsc(), A_cuts_csc], format="csc")
    else:
        A_lin_csc = A_1pt_csr.tocsc()
    n_lin = A_lin_csc.shape[1]

    A_y = -sp.eye(n_vars, format="csc")
    A_lin_rows = -A_lin_csc.T.tocsc()
    A_psd_rows = -A_Z_csr.T.tocsc()
    A = sp.vstack([A_y, A_lin_rows, A_psd_rows], format="csc")

    b = np.zeros(n_vars + n_lin + nx_z, dtype=np.float64)
    b[n_vars + n_lin + triv_z00_idx] = 1.0
    c = np.zeros(n_vars, dtype=np.float64)
    c[0] = -float(N)
    s_dims = [bm["dm"] for bm in blocks_meta]
    cone = {"l": n_vars + n_lin, "s": s_dims}

    print(
        f"\n=== [{tag}] SCS CPU_INDIRECT: vars={n_vars}, cuts={n_cuts}, A={A.shape}, nnz={A.nnz:,} "
        f"(eps={eps_abs:.0e}, max_iters={max_iters}, lim={time_limit:.0f}s) ===",
        flush=True,
    )
    sol = scs.solve(
        {"A": A, "b": b, "c": c},
        cone,
        linear_solver=scs.LinearSolver.CPU_INDIRECT,
        eps_abs=eps_abs,
        eps_rel=eps_rel,
        max_iters=max_iters,
        time_limit_secs=time_limit,
        normalize=True,
        acceleration_lookback=20,
        verbose=True,
    )

    info = sol["info"]
    status = str(info["status"])
    iters = int(info["iter"])
    y_primal = sol["x"].copy()
    primal_val = float(N * y_primal[0])

    # Extract dual & project strictly PSD / nonneg for ZERO-TOLERANCE certification
    eta = sol["y"]
    lam_lin = np.maximum(eta[n_vars:n_vars + n_lin], 0.0)
    x_z_raw = eta[n_vars + n_lin:]

    x_z_psd = np.empty_like(x_z_raw)
    Z_list = []
    min_eig_raw = 1e9
    for bm in blocks_meta:
        dm = bm["dm"]
        Zb = np.zeros((dm, dm), dtype=np.float64)
        vals = x_z_raw[bm["off0"]:bm["off1"]] / bm["scale"]
        Zb[bm["tril_r"], bm["tril_c"]] = vals
        Zb[bm["tril_c"], bm["tril_r"]] = vals
        ev, V = np.linalg.eigh(Zb)
        min_eig_raw = min(min_eig_raw, float(ev[0]))
        Zb_psd = (V * np.maximum(ev, 0.0)) @ V.T
        Z_list.append(Zb_psd)
        x_z_psd[bm["off0"]:bm["off1"]] = Zb_psd[bm["tril_r"], bm["tril_c"]] * bm["scale"]

    g_all = (A_Z_csr @ x_z_psd) + (A_lin_csc @ lam_lin)
    Z0_00 = float(x_z_psd[triv_z00_idx])
    g0 = float(g_all[0])
    sum_g_pos = float(np.sum(np.maximum(g_all[1:], 0.0)))
    max_g_pos = float(np.max(g_all[1:]))
    denom = -(g0 + sum_g_pos)
    cert_ub = (float(N) * Z0_00 / denom) if denom > 1e-12 else float("inf")
    raw_ub = (float(N) * Z0_00 / (-g0)) if -g0 > 1e-12 else float("inf")

    s33_ip = float(Z0_00 + np.dot(g_all, y_S33))
    assert s33_ip >= -1e-9, f"SOUNDNESS BUG: S33_ip = {s33_ip}"

    # Check primal PSD min_eig on y_primal
    sv_p = A_Z_csr.T @ y_primal
    primal_min_eig = 1e9
    for bm in blocks_meta:
        dm = bm["dm"]
        Mb = np.zeros((dm, dm), dtype=np.float64)
        vals = sv_p[bm["off0"]:bm["off1"]] / bm["scale"]
        if bm["is_zero_k"]:
            vals = vals.copy()
            vals[0] += 1.0
        Mb[bm["tril_r"], bm["tril_c"]] = vals
        Mb[bm["tril_c"], bm["tril_r"]] = vals
        primal_min_eig = min(primal_min_eig, float(np.linalg.eigvalsh(Mb)[0]))

    el = time.time() - t0
    print(
        f"  [{tag} DONE ({el:.1f}s)] status={status} iters={iters} | "
        f"primal={primal_val:.6f} (min_y={np.min(y_primal):+.2e}, min_eig_M={primal_min_eig:+.2e}) | "
        f"Z00={Z0_00:.6f} raw_ub={raw_ub:.6f} CERT_UB={cert_ub:.6f} | "
        f"sum_g+={sum_g_pos:.3e} S33_ip={s33_ip:+.3e} | PROVES_33={cert_ub < 34.0}",
        flush=True,
    )

    return {
        "tag": tag,
        "status": status,
        "iters": iters,
        "n_cuts": n_cuts,
        "primal_val": primal_val,
        "primal_min_y": float(np.min(y_primal)),
        "primal_min_eig": primal_min_eig,
        "Z0_00": Z0_00,
        "g0": g0,
        "sum_g_pos": sum_g_pos,
        "max_g_pos": max_g_pos,
        "raw_ub": raw_ub,
        "cert_ub": cert_ub,
        "proves_alpha_eq_33": bool(cert_ub < 34.0),
        "s33_ip": s33_ip,
        "min_eig_Z_raw": min_eig_raw,
        "elapsed_s": round(el, 2),
        "y_primal": y_primal,
        "Z_list": Z_list,
        "lam_1pt": lam_lin[:n_1pt],
        "lam_cuts": lam_lin[n_1pt:],
    }


def save_scs_cert_npz(path, stab_pkg, res, active_mat_csc, active_meta, lam_thresh=1e-12):
    sd = {
        "ks": np.array([bm["k"] for bm in stab_pkg["blocks_meta"]], dtype=np.int32),
        "cert_ub": np.array([res["cert_ub"]], dtype=np.float64),
        "raw_ub": np.array([res["raw_ub"]], dtype=np.float64),
        "lam_1pt": res["lam_1pt"],
    }
    for bi, Zb in enumerate(res["Z_list"]):
        sd[f"Z_{bi}"] = Zb

    act_indptr = [0]
    act_indices, act_data, act_lam, act_type, act_T, act_extra = [], [], [], [], [], []
    lam_cuts = res["lam_cuts"]
    if active_mat_csc is not None and len(lam_cuts) > 0:
        for ci in np.nonzero(lam_cuts > lam_thresh)[0].tolist():
            c0, c1 = int(active_mat_csc.indptr[ci]), int(active_mat_csc.indptr[ci + 1])
            act_indices.extend(active_mat_csc.indices[c0:c1].tolist())
            act_data.extend(active_mat_csc.data[c0:c1].tolist())
            act_indptr.append(len(act_indices))
            act_lam.append(float(lam_cuts[ci]))
            ctype, T_idx, ex_idx = active_meta[ci]
            act_type.append(ctype)
            act_T.append(list(T_idx) + [-1] * (3 - len(T_idx)))
            act_extra.append(list(ex_idx) + [-1] * (4 - len(ex_idx)))

    sd["cut_indptr"] = np.array(act_indptr, dtype=np.int32)
    sd["cut_indices"] = np.array(act_indices, dtype=np.int32)
    sd["cut_data"] = np.array(act_data, dtype=np.float64)
    sd["lam_cuts"] = np.array(act_lam, dtype=np.float64)
    sd["cut_type"] = np.array(act_type, dtype="U16")
    sd["cut_T"] = np.array(act_T, dtype=np.int32) if act_T else np.zeros((0, 3), dtype=np.int32)
    sd["cut_extra"] = np.array(act_extra, dtype=np.int32) if act_extra else np.zeros((0, 4), dtype=np.int32)

    np.savez_compressed(path, **sd)
    print(f"[Saved Cert] {path}: CERT_UB={res['cert_ub']:.6f}, active_cuts={len(act_lam)}", flush=True)


def scan_all_fams(fams, y_vec, label):
    diag = {}
    print(f"--- Violation scan on {label} ---", flush=True)
    for nm, (mat, _) in fams.items():
        vals = mat.T @ y_vec
        mv = float(np.min(vals))
        n5 = int(np.sum(vals < -1e-5))
        n4 = int(np.sum(vals < -1e-4))
        diag[nm] = {"min_val": mv, "n_viol_1e-5": n5, "n_viol_1e-4": n4, "n_total": int(mat.shape[1])}
        print(f"  {nm:8s}: min={mv:+.4e}, < -1e-5: {n5:6d}, < -1e-4: {n4:6d} / {mat.shape[1]}", flush=True)
    return diag


def strip_res(r):
    return {k: v for k, v in r.items() if k not in ("y_primal", "Z_list", "lam_1pt", "lam_cuts")}


def main():
    t_all = time.time()
    os.makedirs(OUT_DIR, exist_ok=True)
    print("=== PHASE 4B-3: EXACT PRIMAL-DUAL SCS (CPU_INDIRECT) Las_2(C_7^3) + CLQ_3/4 + OH7 ===", flush=True)

    geom = build_c73_geometry()
    data = build_midpoint_las2_vid_d3(geom)
    stab_pkg = build_stab_triv_blocks_d3(geom, data)
    fams = build_clq_and_oh7_families(geom, data)

    S33, _ = build_witness_33_and_random_is(geom)
    y_S33 = moment_vector_of_iset(geom, data, S33)

    out = {"rounds": {}}

    def save_json():
        out["elapsed_total_s"] = round(time.time() - t_all, 2)
        with open(OUT_JSON, "w") as f:
            json.dump(out, f, indent=2)

    best_res = None

    def maybe_save(res, mat, meta):
        nonlocal best_res
        if best_res is None or res["cert_ub"] < best_res["cert_ub"]:
            best_res = res
            save_scs_cert_npz(CERT_NPZ, stab_pkg, res, mat, meta)

    # =========================================================================
    # ROUND 0: Pure Stab_{B_3} Las_2(C_7^3) Baseline Calibration
    # =========================================================================
    r0 = solve_scs_primal_round(
        stab_pkg, None, "Round0_Pure_Las2", y_S33,
        eps_abs=1e-5, eps_rel=1e-5, max_iters=5000, time_limit=90.0,
    )
    diag0 = scan_all_fams(fams, r0["y_primal"], "Round0_y_pure")
    out["rounds"]["round0_pure"] = {**strip_res(r0), "viol_scan": diag0}
    maybe_save(r0, None, [])
    save_json()

    # =========================================================================
    # ROUND 1: ALL 1,291 CLQ_3 + top violated/tight CLQ_4 (<= 20,000)
    # =========================================================================
    clq3_mat, clq3_meta = fams["CLQ_3"]
    clq4_mat, clq4_meta = fams["CLQ_4"]
    vals_c4_0 = clq4_mat.T @ r0["y_primal"]
    idx_c4_tight = np.nonzero(vals_c4_0 < 1e-4)[0]
    if len(idx_c4_tight) > 20000:
        order = np.argsort(vals_c4_0[idx_c4_tight])[:20000]
        idx_c4_tight = np.sort(idx_c4_tight[order])
    active_c4_set = set(idx_c4_tight.tolist())
    active_oh_sets = {nm: set() for nm in ("OH7_2", "OH7_3", "OH7_4")}

    def build_active_mat_and_meta():
        mats = [clq3_mat]
        metas = list(clq3_meta)
        if active_c4_set:
            idx_l = sorted(active_c4_set)
            mats.append(clq4_mat[:, idx_l])
            metas.extend(clq4_meta[i] for i in idx_l)
        for nm in ("OH7_2", "OH7_3", "OH7_4"):
            if active_oh_sets[nm]:
                idx_l = sorted(active_oh_sets[nm])
                m_f, mt_f = fams[nm]
                mats.append(m_f[:, idx_l])
                metas.extend(mt_f[i] for i in idx_l)
        return sp.hstack(mats, format="csc"), metas

    mat1, meta1 = build_active_mat_and_meta()
    r1 = solve_scs_primal_round(
        stab_pkg, mat1, f"Round1_CLQ3_and_{len(active_c4_set)}CLQ4", y_S33,
        eps_abs=1e-5, eps_rel=1e-5, max_iters=8000, time_limit=150.0,
    )
    diag1 = scan_all_fams(fams, r1["y_primal"], "Round1_y")
    out["rounds"]["round1_clq34"] = {**strip_res(r1), "viol_scan": diag1}
    maybe_save(r1, mat1, meta1)
    save_json()

    # =========================================================================
    # ROUND 2: Add ALL newly violated CLQ_4 and OH7_2..4 cuts (< -1e-5)
    # =========================================================================
    y_prev = r1["y_primal"]
    vals_c4_1 = clq4_mat.T @ y_prev
    new_c4 = [i for i in np.nonzero(vals_c4_1 < -1e-5)[0].tolist() if i not in active_c4_set]
    active_c4_set.update(new_c4)
    new_oh_cnt = 0
    for nm in ("OH7_2", "OH7_3", "OH7_4"):
        m_f, _ = fams[nm]
        v_oh = m_f.T @ y_prev
        new_oh = [i for i in np.nonzero(v_oh < -1e-5)[0].tolist() if i not in active_oh_sets[nm]]
        active_oh_sets[nm].update(new_oh)
        new_oh_cnt += len(new_oh)
    print(f"\n[Round 2 Cut Update] Added +{len(new_c4)} CLQ_4 (total {len(active_c4_set)}), +{new_oh_cnt} OH7", flush=True)

    mat2, meta2 = build_active_mat_and_meta()
    r2 = solve_scs_primal_round(
        stab_pkg, mat2, f"Round2_Exact_{mat2.shape[1]}cuts", y_S33,
        eps_abs=1e-6, eps_rel=1e-6, max_iters=12000, time_limit=210.0,
    )
    diag2 = scan_all_fams(fams, r2["y_primal"], "Round2_y")
    out["rounds"]["round2_closure"] = {**strip_res(r2), "viol_scan": diag2}
    maybe_save(r2, mat2, meta2)
    save_json()

    # =========================================================================
    # ROUND 3 (Conditional): if any cut still violated < -5e-5 and elapsed < 8 min
    # =========================================================================
    worst_viol_r2 = min(diag2[nm]["min_val"] for nm in diag2)
    if worst_viol_r2 < -5e-5 and (time.time() - t_all) < 480.0:
        y_prev = r2["y_primal"]
        vals_c4_2 = clq4_mat.T @ y_prev
        new_c4_3 = [i for i in np.nonzero(vals_c4_2 < -1e-5)[0].tolist() if i not in active_c4_set]
        active_c4_set.update(new_c4_3)
        new_oh_3 = 0
        for nm in ("OH7_2", "OH7_3", "OH7_4"):
            m_f, _ = fams[nm]
            v_oh = m_f.T @ y_prev
            new_oh = [i for i in np.nonzero(v_oh < -1e-5)[0].tolist() if i not in active_oh_sets[nm]]
            active_oh_sets[nm].update(new_oh)
            new_oh_3 += len(new_oh)
        print(f"\n[Round 3 Cut Update] Added +{len(new_c4_3)} CLQ_4 (total {len(active_c4_set)}), +{new_oh_3} OH7", flush=True)
        mat3, meta3 = build_active_mat_and_meta()
        r3 = solve_scs_primal_round(
            stab_pkg, mat3, f"Round3_Exact_{mat3.shape[1]}cuts", y_S33,
            eps_abs=1e-6, eps_rel=1e-6, max_iters=12000, time_limit=180.0,
        )
        diag3 = scan_all_fams(fams, r3["y_primal"], "Round3_y")
        out["rounds"]["round3_closure"] = {**strip_res(r3), "viol_scan": diag3}
        maybe_save(r3, mat3, meta3)
        save_json()

    out["best_summary"] = strip_res(best_res)
    save_json()
    print(
        f"\n================================================================================\n"
        f"*** PHASE 4B-3 SCS COMPLETE ({time.time()-t_all:.1f}s) ***\n"
        f"*** BEST CERT_UB = {best_res['cert_ub']:.6f} | primal = {best_res['primal_val']:.6f} ***\n"
        f"*** PROVES alpha(C_7^3) = 33 (< 34.0): {best_res['proves_alpha_eq_33']} ***\n"
        f"================================================================================",
        flush=True,
    )


if __name__ == "__main__":
    main()
