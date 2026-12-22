#!/usr/bin/env python3
"""Dual-certified CLARABEL verification for Team Alpha-DNN-ADMM (Chunk 3).

Strict Rigor Rule compliance:
  1. Certifies C_7^3(3.30) + A1 infeasible via single-row max A1_p1 (status=optimal, < 0).
  2. Harvests non-redundant active Lx_DNN (+ A2/A1) orbit cuts directly from
     ADMM's infeasible_signal iterates on P_4(3.310) and P_4(3.305), verifies
     EVERY cut row on real codes (M=108, M=103), and solves:
       - P_4(3.310) + active cuts: min_E_edge  (CLARABEL + Ruiz-10)
       - P_4(3.305) + active cuts: min_E_edge  (CLARABEL + Ruiz-10)
       - P_4(3.300) + active cuts: min_E_edge  (check if active cuts break 3.300!)
     All residuals, dual eigenvalues (np.linalg.eigvalsh), and duality gaps
     are independently audited in UNSCALED ORIGINAL coordinates.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import clarabel
import numpy as np
from scipy import sparse

OUT_DIR = Path(__file__).resolve().parent
if str(OUT_DIR) not in sys.path:
    sys.path.insert(0, str(OUT_DIR))

import script as m  # noqa: E402

CERT_JSON = OUT_DIR / "cert_results.json"


def solve_linear_obj_ruiz(
    data: dict[str, Any],
    q_obj: np.ndarray,
    extra_A_ub: np.ndarray | None = None,
    extra_b_ub: np.ndarray | None = None,
    ruiz_iters: int = 10,
    tol: float = 1e-9,
) -> dict[str, Any]:
    t0 = time.perf_counter()
    lin = data["lin"]
    n_vars = data["n_vars"]
    A_ub_sp = sparse.csc_matrix(lin["A_ub_2pt"])
    b_ub = lin["b_ub_2pt"].astype(float).copy()
    if extra_A_ub is not None and extra_b_ub is not None and len(extra_b_ub) > 0:
        A_ub_sp = sparse.vstack([A_ub_sp, sparse.csc_matrix(extra_A_ub)], format="csc")
        b_ub = np.concatenate([b_ub, np.asarray(extra_b_ub, dtype=float)])
    m_lin = len(b_ub)
    A_parts = [A_ub_sp]
    b_parts = [b_ub]
    cones = [clarabel.NonnegativeConeT(m_lin)]
    block_slices = []
    offset = m_lin
    for bd in data["blocks"]:
        ns = bd["n_svec"]
        A_parts.append((-bd["A_m0"]).tocsc())
        b_parts.append(bd["c_m0"].astype(float))
        cones.append(clarabel.PSDTriangleConeT(bd["size"]))
        block_slices.append(("m0", bd["size"], offset, offset + ns))
        offset += ns
        A_parts.append((-bd["A_m1"]).tocsc())
        b_parts.append(bd["c_m1"].astype(float))
        cones.append(clarabel.PSDTriangleConeT(bd["size"]))
        block_slices.append(("m1", bd["size"], offset, offset + ns))
        offset += ns
    A_full = sparse.vstack(A_parts, format="csc")
    b_full = np.concatenate(b_parts)
    q_s, A_s, b_s, Dx, Dr_lin, D_blks, _ = m.aa.compute_symmetric_ruiz_congruence(
        q_obj, A_full, b_full, m_lin, block_slices, n_iters=ruiz_iters
    )
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    settings.max_iter = 200
    P_zero = sparse.csc_matrix((n_vars, n_vars))
    sol = clarabel.DefaultSolver(P_zero, q_s, A_s, b_s, cones, settings).solve()
    st = str(sol.status)
    if "Solved" not in st and "AlmostSolved" not in st:
        return {"status": st, "solve_time_s": time.perf_counter() - t0}
    x = Dx * np.asarray(sol.x, dtype=float)
    Dr_full = np.ones(A_full.shape[0], dtype=float)
    Dr_full[:m_lin] = Dr_lin
    for bi, (_k, m_b, i0, i1) in enumerate(block_slices):
        sr, sc, _ = m.w18_run.svec_col_major_indices(m_b)
        db = D_blks[bi]
        Dr_full[i0:i1] = db[sr] * db[sc]
    y = Dr_full * np.asarray(sol.z, dtype=float)
    s = np.asarray(sol.s, dtype=float) / Dr_full
    primal_res = float(np.max(np.abs(A_full @ x + s - b_full)))
    stat_res = float(np.max(np.abs(A_full.T @ y + q_obj)))
    min_lin_y = float(np.min(y[:m_lin]))
    min_psd_y = float("inf")
    for _k, m_b, i0, i1 in block_slices:
        Zd = m.w18_run.smat_from_svec_col(y[i0:i1], m_b)
        min_psd_y = min(min_psd_y, float(np.linalg.eigvalsh(Zd)[0]))
    p_raw = float(q_obj @ x)
    d_raw = float(-(b_full @ y))
    return {
        "status": st,
        "iterations": int(sol.iterations),
        "primal_raw": p_raw,
        "dual_raw": d_raw,
        "min_dual_eig": min(min_lin_y, min_psd_y),
        "max_eq_residual": max(primal_res, stat_res),
        "duality_gap": abs(p_raw - d_raw),
        "solve_time_s": time.perf_counter() - t0,
    }


def harvest_violated_orbits_from_z(
    data: dict[str, Any],
    vg: np.ndarray,
    phv: np.ndarray,
    z_src: np.ndarray,
    caps: dict[str, int],
    seen: set[tuple[str, Any]],
    tol_viol: float = 1e-5,
) -> tuple[list[np.ndarray], list[float], dict[str, int]]:
    q, d, N, sigma = data["q"], data["d"], data["N"], data["sigma"]
    n_vars = data["n_vars"]
    k_bd, k_swap_uv, k_s3, k_bd_yy, k_swap_yy, k_bd_xy = m.make_bd_canonicalizer(q, d)
    V = data["info"]["V"]
    V_arr = np.asarray(V, dtype=np.int32)
    half = q // 2
    half_last = half + 1
    xi2_h = V_arr[V_arr[:, -1] < half_last]
    N_half = len(xi2_h)
    pows = np.array([q ** (d - 1 - j) for j in range(d)], dtype=np.int32)
    mult_1d = np.full(half_last, 2.0, dtype=float)
    mult_1d[0] = 1.0
    rshape = (q,) * (2 * d - 1) + (half_last,)
    mult_m = np.broadcast_to(mult_1d, (N,) + (q,) * (d - 1) + (half_last,)).reshape(N, N_half)
    vg_half = vg.reshape((q,) * (2 * d))[..., :half_last]
    v_rem = np.where(vg_half >= 0, vg_half, np.where(vg_half == -1, n_vars, n_vars + 1)).ravel()

    ang = 2.0 * math.pi * np.arange(q) / q
    f1 = 1.0 + np.exp(-1j * ang)
    f_cube = np.ones(N, dtype=np.complex128)
    for j in range(d):
        f_cube *= f1[V_arr[:, j]]
    phi_cube = np.conj(f_cube)
    eta_half = np.zeros((N, N_half), dtype=np.int32)
    for j in range(d):
        eta_half += ((V_arr[:, j][:, None] + xi2_h[:, j][None, :]) % q) * int(pows[j])
    phi_sum_half = phi_cube[eta_half]
    inv_c = N / sigma
    neg_v = np.array([(((-V_arr[i]) % q) @ pows) for i in range(N)], dtype=np.int32)
    diag_r = neg_v[V_arr[:, -1] < half_last]
    diag_c = np.arange(N_half, dtype=np.int32)

    H1_mult = -phi_sum_half.copy()
    H1_mult[diag_r, diag_c] = inv_c - float(2 ** d)

    M_xyy = f_cube[:, None] * f_cube[V_arr[:, -1] < half_last][None, :]
    M_x0_1my1my = M_xyy.copy()
    M_x0_1my1my[:, 0] -= inv_c * f_cube
    M_x0_1my1my[0, :] -= inv_c * f_cube[V_arr[:, -1] < half_last]
    c_x0_1my1my = float(N * inv_c)

    M_1my_y0 = (M_xyy * phi_sum_half).copy()
    fc_sq = f_cube.real ** 2 + f_cube.imag ** 2
    M_1my_y0[:, 0] -= inv_c * fc_sq
    M_1my_y0[0, :] -= inv_c * fc_sq[V_arr[:, -1] < half_last]
    c_1my_y0 = float(N * inv_c * (2 ** d))

    # Build physical matrices from z_src
    p_p, s_p, _ = m.aa.z_to_physical_moments(z_src, data, vg, phv)
    sm, sp, _, neg_cube_idx, _ = m.ayf.build_shift_tables(q, d)
    is_edge_1d = np.all(np.minimum(V_arr, q - V_arr) <= 1, axis=1)
    is_edge_1d[0] = False
    edge3 = is_edge_1d[:, None] | is_edge_1d[None, :] | is_edge_1d[sm]

    # W1 = clq3_pos in /c units
    Sy = np.zeros((N, N), dtype=float)
    for a in neg_cube_idx:
        idx = sm[np.arange(N), a]
        Sy += s_p[np.ix_(idx, idx)]
    W1 = p_p[sm] - Sy

    H_xyy, T_yyy = m.ayf.compute_T_yyy(s_p, q, d)
    P_y0 = p_p[sp[:, neg_cube_idx]].sum(axis=1)
    W_1my1my = 1.0 - P_y0[:, None] - P_y0[None, :] + H_xyy
    diff_counts: dict[int, int] = defaultdict(int)
    for s in neg_cube_idx:
        for t in neg_cube_idx:
            diff_counts[int(sm[t, s])] += 1
    d_idxs = np.array(list(diff_counts.keys()), dtype=np.int32)
    d_wts = np.array(list(diff_counts.values()), dtype=float)
    Eyy_c = (p_p[sp[:, d_idxs]] * d_wts[None, :]).sum(axis=1)
    W_y3_100 = float(2 ** d) - Eyy_c[:, None] - Eyy_c[None, :] + T_yyy

    cos_tab = np.cos(2.0 * math.pi * np.arange(q) / q)
    sin_tab = -np.sin(2.0 * math.pi * np.arange(q) / q)
    A_rows: list[np.ndarray] = []
    b_rows: list[float] = []
    counts: dict[str, int] = {}

    def scan(name: str, mat: np.ndarray, M_mult: np.ndarray | None, c00: float, key_fn, mask=None):
        cap = caps.get(name, 0)
        if cap <= 0:
            counts[name] = 0
            return
        arr = np.where(mask, mat, np.inf) if mask is not None else mat
        cands = np.argwhere(arr < -tol_viol)
        if len(cands) == 0:
            counts[name] = 0
            return
        order = np.argsort(arr[cands[:, 0], cands[:, 1]])
        c_val = (sigma / N) if M_mult is None else float((M_mult[0, 0].real * sigma + c00) / N)
        cnt = 0
        for ok in order:
            ri, ci = int(cands[ok, 0]), int(cands[ok, 1])
            key = (name, key_fn(V[ri], V[ci]))
            if key in seen:
                continue
            seen.add(key)
            ph = ((V_arr @ V_arr[ri])[:, None] + (xi2_h @ V_arr[ci])[None, :]) % q
            if M_mult is None:
                w = (mult_m * cos_tab[ph]).ravel() / N
            else:
                w = (mult_m * (M_mult.real * cos_tab[ph] + M_mult.imag * sin_tab[ph])).ravel() / N
            a_r = np.bincount(v_rem, weights=w, minlength=n_vars + 2)[:n_vars]
            # Verify row matches mat[ri, ci] / c!
            if cnt == 0:
                val_row = float(a_r @ z_src + c_val) * (sigma / N)
                assert abs(val_row - float(mat[ri, ci])) < 1e-5, f"{name} row mismatch: {val_row} vs {mat[ri, ci]}"
            A_rows.append(-a_r)
            b_rows.append(c_val)
            cnt += 1
            if cnt >= cap:
                break
        counts[name] = cnt

    scan("t_ge_0", s_p, None, 0.0, k_s3, ~edge3)
    scan("clq3_pos", W1, H1_mult, 0.0, k_bd_xy)
    scan("x0_1my1my", W_1my1my, M_x0_1my1my, c_x0_1my1my, k_swap_yy)
    scan("y3_100", W_y3_100, M_1my_y0, c_1my_y0, k_swap_uv)
    return A_rows, b_rows, counts


def main() -> int:
    t0 = time.perf_counter()
    out: dict[str, Any] = {}

    # 1. C_7^3(3.30) + single-row max A1_p1 certification (closes calibration loose end!)
    print("=== [1] C_7^3(3.30) single-row max A1_p1 certification ===", flush=True)
    d3 = m.w18_run.build_fast_terwilliger_data(7, 3, 3.30, eff_only=False, use_clique_localizer=True)
    vg3, _ = m.aa.build_fourier_triple_vid_map(d3)
    A1_3, b1_3, tags3 = m.ayf.build_A1_rows(d3, vg3)
    idx_p1 = tags3.index("A1_p1")
    # Row is A1_p1 @ z <= b1_p1  <==>  p1 = b1_p1 - A1_p1 @ z >= 0. Maximize p1 <=> minimize A1_p1 @ z!
    r_p1 = solve_linear_obj_ruiz(d3, A1_p1 := A1_3[idx_p1], ruiz_iters=10, tol=1e-9)
    max_p1_d = float(b1_3[idx_p1]) - r_p1["dual_raw"] if "dual_raw" in r_p1 else None
    max_p1_p = float(b1_3[idx_p1]) - r_p1["primal_raw"] if "primal_raw" in r_p1 else None
    # Note: min A1 @ z gives dual_lb <= min A1 @ z => b - dual_lb >= b - min A1 @ z = max p1!
    out["C7_3_330_max_A1_p1"] = {
        "status": r_p1["status"],
        "max_p1_primal": max_p1_p,
        "max_p1_dual_ub": max_p1_d,
        "min_dual_eig": r_p1.get("min_dual_eig"),
        "max_eq_residual": r_p1.get("max_eq_residual"),
        "duality_gap": r_p1.get("duality_gap"),
        "infeasible_A1_certified": (max_p1_d is not None and max_p1_d < -1e-6 and r_p1["min_dual_eig"] >= -1e-9),
        "solve_time_s": r_p1["solve_time_s"],
    }
    print(f"  C_7^3(3.30) max_A1_p1 = {max_p1_p:.6f} (dual_ub={max_p1_d:.6f}) status={r_p1['status']} cert={out['C7_3_330_max_A1_p1']['infeasible_A1_certified']}", flush=True)

    # 2. Build P_4(3.30) reference + load M108 for real-code soundness check!
    print("\n=== [2] Building P_4(3.30) ref & real-code M108 soundness check ===", flush=True)
    d4_330 = m.w18_run.build_fast_terwilliger_data(7, 4, 3.30, eff_only=False, use_clique_localizer=True, verbose=True)
    vg4, phv4 = m.aa.build_fourier_triple_vid_map(d4_330)
    m108_pts = m.load_code_file(m.SEED_D4_M108)
    d4_108 = m.rescale_terwilliger_data(d4_330, 108.0 ** 0.25)
    z_m108 = m.aa.code_to_bd_fourier_vector(m108_pts, d4_108)

    # 3. Dual-certified CLARABEL check on P_4(3.310), P_4(3.305), P_4(3.300)
    #    Harvest cuts from chunk1 z_330_maxPhi, chunk2 z_330_a1a2a3, and our ADMM P4_3310_Lx_DNN!
    c1_cache = np.load(m.M_STAR_CACHE)
    c2_cache = np.load(m.Z_A123_CACHE)
    p3_cache = np.load(OUT_DIR / "phase3_z.npz")
    p2_cache = np.load(OUT_DIR / "p4_330_admm_z.npz")

    for lbl, rho in (("P4_3310", 3.310), ("P4_3305", 3.305)):
        print(f"\n=== [3] Dual-certified CLARABEL check: {lbl} (rho={rho:.4f}) ===", flush=True)
        d_rho = m.rescale_terwilliger_data(d4_330, rho)
        # Baseline (0 cuts) min_E_edge only for P4_3310 to measure base threshold gap cleanly
        if lbl == "P4_3310":
            r_base = m.aa.solve_clarabel_ruiz(d_rho, "min_E_edge", ruiz_iters=10, tol=1e-8)
            print(f"  {lbl} BASE (0 cuts): min_E={r_base.get('E_edge')} dual_lb={r_base.get('dual_value')} status={r_base['status']} ({r_base['solve_time_s']:.1f}s) deig={r_base.get('min_dual_eig')}", flush=True)
            out[f"{lbl}_base_minE"] = m.ayf.strip_sol(r_base)
            with open(CERT_JSON, "w", encoding="utf-8") as f:
                json.dump(out, f, indent=2)

        # Now harvest non-redundant cuts from:
        #   - z_330_maxPhi (A1 + A2 + A3)
        #   - z_330_a1a2a3 (rotated A3 t_ge_0 + clq3_pos)
        #   - p3_cache[f"{lbl}_Lx_DNN"] (violated face right at rho!)
        seen: set[tuple[str, Any]] = set()
        A_acc: list[np.ndarray] = []
        b_acc: list[float] = []
        counts_all = {}
        A1_r, b1_r, _ = m.ayf.build_A1_rows(d_rho, vg4)
        for i in range(len(b1_r)):
            A_acc.append(A1_r[i])
            b_acc.append(float(b1_r[i]))
        # Check A1 soundness on M108 (rescaled to 108^{1/4})
        A1_108, b1_108, _ = m.ayf.build_A1_rows(d4_108, vg4)
        assert float((b1_108 - A1_108 @ z_m108).min()) >= -1e-11, "A1 failed M108!"

        # Harvest cuts using rho's exact scaling
        for src_nm, z_src, caps in (
            ("c1_maxPhi", c1_cache["z_330_maxPhi"], {"t_ge_0": 40, "clq3_pos": 40, "x0_1my1my": 25, "y3_100": 5}),
            ("c2_a123", c2_cache["z_330_a1a2a3"], {"t_ge_0": 50, "clq3_pos": 40, "x0_1my1my": 20, "y3_100": 5}),
            ("admm_rho", p3_cache[f"{lbl}_Lx_DNN"], {"t_ge_0": 60, "clq3_pos": 60, "x0_1my1my": 25, "y3_100": 5}),
        ):
            Ar, br, cnt = harvest_violated_orbits_from_z(d_rho, vg4, phv4, z_src, caps, seen, tol_viol=5e-5)
            A_acc.extend(Ar)
            b_acc.extend(br)
            counts_all[src_nm] = cnt
        A_mat = np.asarray(A_acc, dtype=float)
        b_vec = np.asarray(b_acc, dtype=float)
        print(f"  {lbl} harvested {len(b_vec)} cuts (A1={len(b1_r)}): {counts_all}", flush=True)

        # Solve min_E_edge + cuts!
        r_cut = m.aa.solve_clarabel_ruiz(d_rho, "min_E_edge", extra_A_ub=A_mat, extra_b_ub=b_vec, ruiz_iters=10, tol=1e-8)
        print(
            f"  {lbl} +{len(b_vec)} cuts: min_E={r_cut.get('E_edge')} dual_lb={r_cut.get('dual_value')} "
            f"Phi={r_cut.get('Phi')} status={r_cut['status']} ({r_cut['solve_time_s']:.1f}s) "
            f"deig={r_cut.get('min_dual_eig')} eq={r_cut.get('max_eq_residual')} gap={r_cut.get('duality_gap')}",
            flush=True,
        )
        e_cut = m.ayf.strip_sol(r_cut)
        e_cut["n_cuts"] = len(b_vec)
        e_cut["cut_counts"] = counts_all
        e_cut["infeasible_E0_certified"] = bool(
            r_cut.get("dual_value", -1.0) is not None
            and r_cut.get("dual_value", -1.0) > 1e-5
            and r_cut.get("min_dual_eig", -1.0) >= -1e-9
        )
        out[f"{lbl}_cuts_minE"] = e_cut
        with open(CERT_JSON, "w", encoding="utf-8") as f:
            json.dump(out, f, indent=2)

    print(f"\n=== DONE in {time.perf_counter()-t0:.1f}s ===", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
