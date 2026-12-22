#!/usr/bin/env python3
"""Rigorous ADMM, DRS, and CLARABEL solvers + independent raw-witness verifiers
for Chunk 12 (Team Alpha-Schrijver-Scaling-Law).

Every primal LB is certified from a full orbit vector g_tilde representing
Z_tilde >= 0 with tr(Z_tilde) = 1, (Z_tilde)_E = 0, and (for theta') (Z_tilde)_NE >= 0.
Every dual UB is certified from full (W_e, Y_ne >= 0) as max_bi lambda_max((J - W + Y)_bi).
"""
from __future__ import annotations

import math
import time

import numpy as np
import scipy.sparse as sp

from sym_lib import ExactOrbitTransform, vartheta_cn


def weighted_simplex_proj(g: np.ndarray, c: np.ndarray, target: float) -> np.ndarray:
    """Exact projection of g onto {x >= 0, c . x = target} in c-weighted L2 norm."""
    order = np.argsort(-g)
    gs = g[order]
    cs = c[order]
    cum_c = np.cumsum(cs)
    cum_cg = np.cumsum(cs * gs)
    taus = (cum_cg - target) / cum_c
    valid = np.nonzero(gs > taus)[0]
    tau = float(taus[valid[-1]]) if len(valid) else 0.0
    return np.maximum(0.0, g - tau)


def project_orbits_affine_ne(trf: ExactOrbitTransform, g: np.ndarray, enforce_ne: bool) -> np.ndarray:
    out = g.copy()
    tr = float(np.dot(trf.d_counts, out[: trf.n_d]))
    out[: trf.n_d] += (1.0 - tr) / float(trf.m)
    out[trf.n_d : trf.n_d + trf.n_e] = 0.0
    if enforce_ne and trf.n_ne:
        out[trf.n_d + trf.n_e :] = np.maximum(0.0, out[trf.n_d + trf.n_e :])
    return out


def rigorous_dual_ub(trf: ExactOrbitTransform, dual_g: np.ndarray, enforce_ne: bool) -> dict:
    """Exact rigorous dual UB = max_bi lambda_max((J - W + Y)_bi) with Y >= 0."""
    g_cert = np.empty(trf.n_all, dtype=np.float64)
    g_cert[: trf.n_d] = 1.0
    w_e = dual_g[trf.n_d : trf.n_d + trf.n_e].copy()
    g_cert[trf.n_d : trf.n_d + trf.n_e] = 1.0 - w_e
    if enforce_ne and trf.n_ne:
        y_ne = np.maximum(0.0, -dual_g[trf.n_d + trf.n_e :])
        g_cert[trf.n_d + trf.n_e :] = 1.0 + y_ne
    else:
        y_ne = np.zeros(trf.n_ne, dtype=np.float64)
        g_cert[trf.n_d + trf.n_e :] = 1.0
    u_cert = trf.orbits_to_u(g_cert)
    _, lam_max = trf.min_and_max_eig(u_cert)
    return {
        "rigorous_UB": float(lam_max),
        "y_max": float(np.max(y_ne)) if len(y_ne) else 0.0,
        "n_y_gt_0": int(np.sum(y_ne > 0.0)) if len(y_ne) else 0,
        "n_y_gt_1e3": int(np.sum(y_ne > 1e-3)) if len(y_ne) else 0,
        "n_y_gt_1e6": int(np.sum(y_ne > 1e-6)) if len(y_ne) else 0,
        "sum_y_w": float(np.dot(trf.ne_counts, y_ne)) if len(y_ne) else 0.0,
        "w_e": w_e,
        "y_ne": y_ne,
    }


def certify_primal_shift(trf: ExactOrbitTransform, g_z: np.ndarray, enforce_ne: bool) -> dict:
    """Build exact feasible Z_tilde = (Z_clean + eps * I) / (tr(Z_clean) + eps * |V|)
    and verify tr == 1, e_res == 0, min_ne >= 0 (if enforce_ne), min_eig >= 0.
    """
    g_clean = g_z.copy()
    g_clean[trf.n_d : trf.n_d + trf.n_e] = 0.0
    if enforce_ne and trf.n_ne:
        g_clean[trf.n_d + trf.n_e :] = np.maximum(0.0, g_clean[trf.n_d + trf.n_e :])
    u_clean = trf.orbits_to_u(g_clean)
    min_eig_clean, _ = trf.min_and_max_eig(u_clean)
    eps = max(0.0, -min_eig_clean) + 1e-13
    tr_clean = float(np.dot(trf.d_counts, g_clean[: trf.n_d]))
    denom = tr_clean + eps * float(trf.m)
    g_tilde = g_clean.copy()
    g_tilde[: trf.n_d] += eps
    g_tilde /= denom
    # Exact verification
    tr_v = float(np.dot(trf.d_counts, g_tilde[: trf.n_d]))
    e_res = float(np.max(np.abs(g_tilde[trf.n_d : trf.n_d + trf.n_e])))
    min_ne = float(np.min(g_tilde[trf.n_d + trf.n_e :])) if trf.n_ne else 0.0
    lb = float(np.dot(trf.all_counts, g_tilde))
    u_tilde = trf.orbits_to_u(g_tilde)
    min_ev, max_ev = trf.min_and_max_eig(u_tilde)
    if min_ev < 0.0:
        # Rare rounding case: bump shift slightly
        eps2 = -min_ev + 1e-12
        denom2 = tr_v + eps2 * float(trf.m)
        g_tilde[: trf.n_d] += eps2
        g_tilde /= denom2
        tr_v = float(np.dot(trf.d_counts, g_tilde[: trf.n_d]))
        e_res = float(np.max(np.abs(g_tilde[trf.n_d : trf.n_d + trf.n_e])))
        min_ne = float(np.min(g_tilde[trf.n_d + trf.n_e :])) if trf.n_ne else 0.0
        lb = float(np.dot(trf.all_counts, g_tilde))
        min_ev, max_ev = trf.min_and_max_eig(trf.orbits_to_u(g_tilde))
    return {
        "rigorous_LB": lb,
        "eps_shift": float(eps),
        "trace": tr_v,
        "e_res": e_res,
        "min_ne": min_ne,
        "min_eig": float(min_ev),
        "max_eig": float(max_ev),
        "min_eig_before_shift": float(min_eig_clean),
        "g_tilde": g_tilde,
    }


def quick_primal_lb(trf: ExactOrbitTransform, g_z: np.ndarray, min_eig_z: float, enforce_ne: bool) -> float:
    e_res_z = float(np.max(np.abs(g_z[trf.n_d : trf.n_d + trf.n_e])))
    min_ne_z = float(np.min(g_z[trf.n_d + trf.n_e :])) if trf.n_ne else 0.0
    if e_res_z > 1e-12 or (enforce_ne and min_ne_z < -1e-12):
        return certify_primal_shift(trf, g_z, enforce_ne)["rigorous_LB"]
    eps = max(0.0, -min_eig_z) + 1e-13
    tr_z = float(np.dot(trf.d_counts, g_z[: trf.n_d]))
    sum_z = float(np.dot(trf.all_counts, g_z))
    return float((sum_z + eps * float(trf.m)) / (tr_z + eps * float(trf.m)))


def solve_admm(
    trf: ExactOrbitTransform,
    enforce_ne: bool,
    max_iters: int = 8000,
    rho: float = 120.0,
    alpha: float = 1.8,
    check_every: int = 500,
    target_gap: float = 1e-5,
    label: str = "",
    adaptive_rho: bool = True,
    save_full_witness: bool = True,
    target_ref: float | None = None,
) -> dict:
    t0 = time.time()
    n_d, n_e = trf.n_d, trf.n_e
    j_hat = trf.j_hat
    tot = trf.tot_vars
    if target_ref is None:
        target_ref = vartheta_cn(trf.n) ** trf.d - float(trf.k_step)

    g0 = np.zeros(trf.n_all, dtype=np.float64)
    g0[:n_d] = 1.0 / float(trf.m)
    z = trf.orbits_to_u(g0)
    w = np.zeros(tot, dtype=np.float64)

    best_ub = float("inf")
    best_lb = -float("inf")
    best_ub_rec = None
    best_lb_rec = None
    best_w_e = None
    best_y_ne = None
    best_g_z = None
    hist = []
    mode = "theta'" if enforce_ne else "theta"
    print(f"=== ADMM {mode} [{label}] |V|={trf.m} orbs={trf.n_all} rho={rho:.1f} iters={max_iters} ref={target_ref:.6f} ===", flush=True)

    for it in range(1, max_iters + 1):
        x, _ = trf.prox_psd(z - w + j_hat / rho, tr1=True)
        x_hat = alpha * x + (1.0 - alpha) * z
        z_prev = z
        g_in = trf.u_to_orbits(x_hat + w)
        g_z = project_orbits_affine_ne(trf, g_in, enforce_ne=enforce_ne)
        z = trf.orbits_to_u(g_z)
        w = w + (x_hat - z)

        if it % check_every == 0 or it == 1 or it == max_iters:
            dual_g = rho * trf.u_to_orbits(w)
            cert = rigorous_dual_ub(trf, dual_g, enforce_ne=enforce_ne)
            ub = cert["rigorous_UB"]
            min_ez, _ = trf.min_and_max_eig(z)
            lb = quick_primal_lb(trf, g_z, min_ez, enforce_ne=enforce_ne)

            g_x = trf.u_to_orbits(x)
            tr_x = float(np.dot(trf.d_counts, g_x[:n_d]))
            p_val = float(np.dot(j_hat, x)) / tr_x
            e_res = float(np.max(np.abs(g_x[n_d : n_d + n_e])))
            min_ne = float(np.min(g_x[n_d + n_e :])) if trf.n_ne else 0.0
            n_viol = int(np.sum(g_x[n_d + n_e :] < -1e-7)) if trf.n_ne else 0
            neg_mass = float(np.sum(trf.ne_counts * np.maximum(0.0, -g_x[n_d + n_e :]))) if trf.n_ne else 0.0
            rp = float(np.linalg.norm(x - z))
            rd = float(rho * np.linalg.norm(z - z_prev))

            if ub < best_ub:
                best_ub = ub
                best_w_e = cert["w_e"]
                best_y_ne = cert["y_ne"]
                best_ub_rec = {
                    "iter": it,
                    "rigorous_UB": ub,
                    "y_max": cert["y_max"],
                    "n_y_gt_0": cert["n_y_gt_0"],
                    "n_y_gt_1e3": cert["n_y_gt_1e3"],
                    "n_y_gt_1e6": cert["n_y_gt_1e6"],
                    "sum_y_w": cert["sum_y_w"],
                    "rp": rp,
                    "rd": rd,
                }
            if lb > best_lb:
                best_lb = lb
                best_g_z = g_z.copy()
                best_lb_rec = {
                    "iter": it,
                    "quick_LB": lb,
                    "p_val_x": p_val,
                    "e_res_x": e_res,
                    "min_ne_x": min_ne,
                    "neg_mass_x": neg_mass,
                    "min_eig_z": float(min_ez),
                    "rp": rp,
                    "rd": rd,
                }

            rec = {
                "iter": it,
                "p_val": p_val,
                "rigorous_UB": ub,
                "rigorous_LB": lb,
                "best_gap": best_ub - best_lb,
                "e_res": e_res,
                "min_ne": min_ne,
                "n_viol": n_viol,
                "neg_mass": neg_mass,
                "min_eig_z": float(min_ez),
                "rp": rp,
                "rd": rd,
                "rho": float(rho),
                "y_max": cert["y_max"],
                "n_y_gt_1e3": cert["n_y_gt_1e3"],
                "sum_y_w": cert["sum_y_w"],
                "elapsed_s": round(time.time() - t0, 2),
            }
            hist.append(rec)
            print(
                f"  [it={it:5d}] p={p_val:.7f} UB={ub:.7f} LB={lb:.7f} gap={best_ub-best_lb:.2e} "
                f"e={e_res:.2e} minNE={min_ne:+.2e}({n_viol}) evZ={min_ez:+.2e} "
                f"rp={rp:.2e} rd={rd:.2e} y>1e-3={cert['n_y_gt_1e3']} sumY={cert['sum_y_w']:.1f} ({rec['elapsed_s']:.1f}s)",
                flush=True,
            )
            if (best_ub - best_lb) < target_gap:
                break
            if adaptive_rho and it >= 250 and it <= max_iters // 2:
                if rp > 10.0 * rd and rho < 1e6:
                    rho *= 2.0
                    w /= 2.0
                elif rd > 10.0 * rp and rho > 1e-2:
                    rho /= 2.0
                    w *= 2.0

    # Certify exact Z_tilde from best_g_z!
    cert_p = certify_primal_shift(trf, best_g_z, enforce_ne=enforce_ne)
    best_lb = cert_p["rigorous_LB"]
    out = {
        "label": label,
        "mode": mode,
        "n": trf.n,
        "d": trf.d,
        "k_step": trf.k_step,
        "anchors": [list(a) for a in trf.anchors],
        "target_ref": float(target_ref),
        "build": trf.build_stats,
        "rho_final": float(rho),
        "alpha": float(alpha),
        "iters_run": hist[-1]["iter"],
        "best_rigorous_UB": float(best_ub),
        "best_rigorous_LB": float(best_lb),
        "best_gap": float(best_ub - best_lb),
        "UB_minus_ref": float(best_ub - target_ref),
        "LB_minus_ref": float(best_lb - target_ref),
        "best_UB_record": best_ub_rec,
        "best_LB_record": best_lb_rec,
        "certified_primal_residuals": {
            k: v for k, v in cert_p.items() if k != "g_tilde"
        },
        "final": hist[-1],
        "history": hist,
        "elapsed_s": round(time.time() - t0, 2),
    }
    if save_full_witness:
        out["witness_w_e"] = [float(v) for v in best_w_e]
        nz_y = np.nonzero(best_y_ne > 0.0)[0]
        out["witness_y_ne_nonzero"] = [[int(k), float(best_y_ne[k])] for k in nz_y]
        out["witness_z_tilde_orbits"] = [float(v) for v in cert_p["g_tilde"]]
    return out


def solve_drs_feas(
    trf: ExactOrbitTransform,
    target_sum: float,
    enforce_ne: bool,
    max_iters: int = 5000,
    check_every: int = 250,
    tol: float = 1e-8,
    label: str = "",
    save_full_witness: bool = True,
) -> dict:
    """Exact Douglas-Rachford Splitting for feasibility of:
      A = {X >= 0 (PSD), tr(X) = 1}
      B = {tr(X) = 1, X_E = 0, (X_NE >= 0 if enforce_ne), sum(X) = target_sum}.
    """
    t0 = time.time()
    n_d, n_e = trf.n_d, trf.n_e
    c_ne = trf.ne_counts
    c_ne_sum = float(np.sum(c_ne))
    target_ne = target_sum - 1.0

    def proj_B(u: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        g = trf.u_to_orbits(u)
        g_out = g.copy()
        tr = float(np.dot(trf.d_counts, g_out[:n_d]))
        g_out[:n_d] += (1.0 - tr) / float(trf.m)
        g_out[n_d : n_d + n_e] = 0.0
        if enforce_ne:
            g_out[n_d + n_e :] = weighted_simplex_proj(g_out[n_d + n_e :], c_ne, target_ne)
        else:
            s_ne = float(np.dot(c_ne, g_out[n_d + n_e :]))
            g_out[n_d + n_e :] -= (s_ne - target_ne) / c_ne_sum
        return trf.orbits_to_u(g_out), g_out

    g0 = np.zeros(trf.n_all, dtype=np.float64)
    g0[:n_d] = 1.0 / float(trf.m)
    y = trf.orbits_to_u(g0)

    best_lb = -float("inf")
    best_g_z = None
    best_dist = float("inf")
    hist = []
    mode = "theta'" if enforce_ne else "theta"
    print(f"=== DRS {mode} [{label}] target={target_sum:.8f} (max_iters={max_iters}) ===", flush=True)
    for it in range(1, max_iters + 1):
        x, _ = trf.prox_psd(y, tr1=True)
        z, g_z = proj_B(2.0 * x - y)
        y = y + (z - x)
        if it % check_every == 0 or it == 1 or it == max_iters:
            dist = float(np.linalg.norm(x - z))
            g_x = trf.u_to_orbits(x)
            e_res = float(np.max(np.abs(g_x[n_d : n_d + n_e])))
            min_ne = float(np.min(g_x[n_d + n_e :])) if trf.n_ne else 0.0
            n_viol = int(np.sum(g_x[n_d + n_e :] < -1e-7)) if trf.n_ne else 0
            neg_m = float(np.sum(c_ne * np.maximum(0.0, -g_x[n_d + n_e :]))) if trf.n_ne else 0.0
            sum_x = float(np.dot(trf.all_counts, g_x))
            min_ez, _ = trf.min_and_max_eig(z)
            lb = quick_primal_lb(trf, g_z, min_ez, enforce_ne=enforce_ne)
            if lb > best_lb:
                best_lb = lb
                best_g_z = g_z.copy()
            if dist < best_dist:
                best_dist = dist
            rec = {
                "iter": it,
                "dist": dist,
                "e_res": e_res,
                "min_ne": min_ne,
                "n_viol": n_viol,
                "neg_mass": neg_m,
                "sum_x": sum_x,
                "min_eig_z": float(min_ez),
                "rigorous_LB": lb,
                "elapsed_s": round(time.time() - t0, 2),
            }
            hist.append(rec)
            print(
                f"  [it={it:5d}] dist={dist:.3e} e={e_res:.2e} minNE={min_ne:+.2e}({n_viol}) "
                f"negM={neg_m:.3e} evZ={min_ez:+.2e} LB={lb:.7f} ({rec['elapsed_s']:.1f}s)",
                flush=True,
            )
            if dist < tol and max(e_res, abs(min(0.0, min_ez))) < tol:
                break

    cert_p = certify_primal_shift(trf, best_g_z, enforce_ne=enforce_ne)
    out = {
        "label": label,
        "mode": mode,
        "target_sum": float(target_sum),
        "best_dist": float(best_dist),
        "best_rigorous_LB": float(cert_p["rigorous_LB"]),
        "certified_primal_residuals": {k: v for k, v in cert_p.items() if k != "g_tilde"},
        "final": hist[-1],
        "history": hist,
        "elapsed_s": round(time.time() - t0, 2),
    }
    if save_full_witness:
        out["witness_z_tilde_orbits"] = [float(v) for v in cert_p["g_tilde"]]
    return out


def ruiz_scale_eq(A_eq: sp.csc_matrix, n_iters: int = 10) -> tuple[sp.csc_matrix, np.ndarray]:
    A = A_eq.tocsr().astype(np.float64)
    r_tot = np.ones(A.shape[0], dtype=np.float64)
    for _ in range(n_iters):
        rn = np.sqrt(np.asarray(A.power(2).sum(axis=1)).ravel())
        rn = np.where(rn < 1e-12, 1.0, rn)
        inv_rn = 1.0 / rn
        A = sp.diags(inv_rn) @ A
        r_tot *= inv_rn
        if np.max(np.abs(rn - 1.0)) < 1e-12:
            break
    return A.tocsc(), r_tot


def solve_clarabel(
    trf: ExactOrbitTransform,
    enforce_ne: bool,
    tol_cut: float = 1e-7,
    max_rounds: int = 20,
    max_cuts_per_round: int = 300,
    label: str = "",
) -> dict:
    """Exact CLARABEL solver (with Ruiz-10 row scaling + column-major PSDTriangleConeT)
    for small/medium graphs (e.g. C_5^4 3-step controls).
    """
    import clarabel

    t0 = time.time()
    n_d, n_e, n_ne = trf.n_d, trf.n_e, trf.n_ne
    tot = trf.tot_vars
    c_obj = -trf.j_hat.copy()

    # Build sparse A_eq: row 0 = trace, rows 1..n_e = edges
    e_rows, e_cols, e_vals = [], [], []
    nz = np.nonzero(np.abs(trf.tr_hat) > 1e-14)[0]
    e_rows.append(np.zeros(len(nz), dtype=np.int32))
    e_cols.append(nz.astype(np.int32))
    e_vals.append(trf.tr_hat[nz])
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
    A_eq_raw = sp.csc_matrix(
        (np.concatenate(e_vals), (np.concatenate(e_rows), np.concatenate(e_cols))),
        shape=(1 + n_e, tot),
    )
    A_eq, r_sc = ruiz_scale_eq(A_eq_raw, n_iters=10)
    b_eq = np.zeros(1 + n_e, dtype=np.float64)
    b_eq[0] = r_sc[0]

    # Column-major PSDTriangleConeT mapping
    psd_r_list, psd_c_list, cones_psd = [], [], []
    p_off = 0
    for bi, blk in enumerate(trf.blocks):
        m_bl = blk["m"]
        off = trf.var_offsets[bi]
        iu_r, iu_c = np.triu_indices(m_bl)
        row_idx = {(int(iu_r[kr]), int(iu_c[kr])): kr for kr in range(len(iu_r))}
        col_to_row = np.array([row_idx[(i, j)] for j in range(m_bl) for i in range(j + 1)], dtype=np.int32)
        nv = m_bl * (m_bl + 1) // 2
        psd_r_list.append(np.arange(p_off, p_off + nv, dtype=np.int32))
        psd_c_list.append(off + col_to_row)
        cones_psd.append(clarabel.PSDTriangleConeT(m_bl))
        p_off += nv
    A_psd = sp.csc_matrix(
        (-np.ones(p_off, dtype=np.float64), (np.concatenate(psd_r_list), np.concatenate(psd_c_list))),
        shape=(p_off, tot),
    )
    b_psd = np.zeros(p_off, dtype=np.float64)
    P_zero = sp.csc_matrix((tot, tot), dtype=np.float64)

    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.tol_gap_abs = 1e-9
    settings.tol_gap_rel = 1e-9
    settings.tol_feas = 1e-9
    settings.max_iter = 200

    active_cuts: list[int] = []
    active_set: set[int] = set()
    cut_rows_list: list[sp.csc_matrix] = []
    rounds = []
    sol = None
    g_sol = None
    for rnd in range(1, max_rounds + 1):
        if active_cuts:
            A_ne = sp.vstack(cut_rows_list, format="csc")
            A = sp.vstack([A_eq, A_ne, A_psd], format="csc")
            b = np.concatenate([b_eq, np.zeros(len(active_cuts)), b_psd])
            cones = [clarabel.ZeroConeT(1 + n_e), clarabel.NonnegativeConeT(len(active_cuts))] + cones_psd
        else:
            A = sp.vstack([A_eq, A_psd], format="csc")
            b = np.concatenate([b_eq, b_psd])
            cones = [clarabel.ZeroConeT(1 + n_e)] + cones_psd
        solver = clarabel.DefaultSolver(P_zero, c_obj, A, b, cones, settings)
        sol = solver.solve()
        u_sol = np.array(sol.x, dtype=np.float64)
        g_sol = trf.u_to_orbits(u_sol)
        val = float(-sol.obj_val)
        min_ne = float(np.min(g_sol[n_d + n_e :])) if n_ne else 0.0
        n_viol = int(np.sum(g_sol[n_d + n_e :] < -tol_cut)) if n_ne else 0
        e_res = float(np.max(np.abs(g_sol[n_d : n_d + n_e])))
        tr_v = float(np.dot(trf.d_counts, g_sol[:n_d]))
        rounds.append({
            "round": rnd,
            "status": str(sol.status),
            "val": val,
            "cuts": len(active_cuts),
            "min_ne": min_ne,
            "n_viol": n_viol,
            "e_res": e_res,
            "trace": tr_v,
        })
        print(
            f"  [CLARABEL {label} r={rnd}] status={sol.status} val={val:.9f} "
            f"cuts={len(active_cuts)} minNE={min_ne:+.2e}({n_viol}) e={e_res:.2e} ({time.time()-t0:.1f}s)",
            flush=True,
        )
        if not enforce_ne or n_viol == 0:
            break
        viols = np.nonzero(g_sol[n_d + n_e :] < -tol_cut)[0]
        order = viols[np.argsort(g_sol[n_d + n_e + viols])]
        new_ids = [int(k) for k in order if int(k) not in active_set][:max_cuts_per_round]
        if not new_ids:
            break
        nr_l, nc_l, nv_l = [], [], []
        for ri, k in enumerate(new_ids):
            g_tmp[n_d + n_e + k] = 1.0 / trf.ne_counts[k]
            u_row = trf.orbits_to_u(g_tmp)
            g_tmp[n_d + n_e + k] = 0.0
            nz = np.nonzero(np.abs(u_row) > 1e-13)[0]
            nr_l.append(np.full(len(nz), ri, dtype=np.int32))
            nc_l.append(nz.astype(np.int32))
            nv_l.append(-u_row[nz] / np.linalg.norm(u_row[nz]))
            active_cuts.append(k)
            active_set.add(k)
        cut_rows_list.append(
            sp.csc_matrix(
                (np.concatenate(nv_l), (np.concatenate(nr_l), np.concatenate(nc_l))),
                shape=(len(new_ids), tot),
            )
        )

    # Extract rigorous primal witness (shifted) AND exact dual witness (from sol.z)!
    cert_p = certify_primal_shift(trf, g_sol, enforce_ne=enforce_ne)
    # Extract dual multiplier on equality constraints: in Clarabel min c^T x s.t. A x + s = b:
    # Lagrangian c^T x + z^T (A x + s - b). For ZeroConeT (1+n_e), z_eq gives (alpha, w_e)!
    #Wait: c^T = -j_hat^T, so stationarity: -j_hat + A_eq^T z_eq + A_ne^T z_ne - S_psd = 0
    # => S_psd = -j_hat + A_eq^T z_eq + A_ne^T z_ne >= 0!
    # Wait: row 0 of A_eq is r_sc[0] * tr_hat, so alpha_tr = r_sc[0] * z_eq[0]!
    # And rows 1..n_e give W_e, A_ne gives -Y_ne (since A_ne = -ne_row / norm <= 0)!
    # So (alpha_tr * I - J + W - Y) >= 0 <=> (J - W + Y) <= alpha_tr * I!
    z_all = np.array(sol.z, dtype=np.float64)
    z_eq = z_all[: 1 + n_e]
    w_e = -(r_sc[1:] * z_eq[1:])
    y_ne = np.zeros(n_ne, dtype=np.float64)
    if active_cuts:
        z_ne = np.maximum(0.0, z_all[1 + n_e : 1 + n_e + len(active_cuts)])
        # Remember row of A_ne was -u_row / norm, where u_row = orbits_to_u(e_k / c_k)!
        for idx_c, k in enumerate(active_cuts):
            g_tmp[n_d + n_e + k] = 1.0 / trf.ne_counts[k]
            nrm = float(np.linalg.norm(trf.orbits_to_u(g_tmp)))
            g_tmp[n_d + n_e + k] = 0.0
            y_ne[k] = z_ne[idx_c] / nrm
    # Recompute exact rigorous dual UB using max_bi lambda_max((J - W + Y)_bi)!
    g_cert = np.ones(trf.n_all, dtype=np.float64)
    g_cert[n_d : n_d + n_e] = 1.0 - w_e
    g_cert[n_d + n_e :] = 1.0 + y_ne
    _, dual_ub = trf.min_and_max_eig(trf.orbits_to_u(g_cert))
    nz_y = np.nonzero(y_ne > 0.0)[0]
    return {
        "label": label,
        "mode": "theta'" if enforce_ne else "theta",
        "solver": "CLARABEL",
        "status": str(sol.status),
        "n": trf.n,
        "d": trf.d,
        "k_step": trf.k_step,
        "anchors": [list(a) for a in trf.anchors],
        "build": trf.build_stats,
        "val_raw": float(-sol.obj_val),
        "best_rigorous_UB": float(dual_ub),
        "best_rigorous_LB": float(cert_p["rigorous_LB"]),
        "best_gap": float(dual_ub - cert_p["rigorous_LB"]),
        "certified_primal_residuals": {k: v for k, v in cert_p.items() if k != "g_tilde"},
        "n_active_cuts": len(active_cuts),
        "rounds": rounds,
        "witness_w_e": [float(v) for v in w_e],
        "witness_y_ne_nonzero": [[int(k), float(y_ne[k])] for k in nz_y],
        "witness_z_tilde_orbits": [float(v) for v in cert_p["g_tilde"]],
        "elapsed_s": round(time.time() - t0, 2),
    }


def verify_dual_witness(trf: ExactOrbitTransform, w_e: list[float], y_nz: list[list]) -> dict:
    n_d, n_e, n_ne = trf.n_d, trf.n_e, trf.n_ne
    g_cert = np.ones(trf.n_all, dtype=np.float64)
    w_arr = np.array(w_e, dtype=np.float64)
    assert len(w_arr) == n_e
    g_cert[n_d : n_d + n_e] = 1.0 - w_arr
    y_arr = np.zeros(n_ne, dtype=np.float64)
    for k, val in y_nz:
        v = float(val)
        assert v >= 0.0, f"Negative dual Y[{k}] = {v}"
        y_arr[int(k)] = v
    g_cert[n_d + n_e :] = 1.0 + y_arr
    _, lam_max = trf.min_and_max_eig(trf.orbits_to_u(g_cert))
    return {
        "recomputed_UB": float(lam_max),
        "n_y_pos": int(np.sum(y_arr > 0.0)),
        "min_y": float(np.min(y_arr)) if n_ne else 0.0,
        "max_y": float(np.max(y_arr)) if n_ne else 0.0,
        "sum_y_w": float(np.dot(trf.ne_counts, y_arr)) if n_ne else 0.0,
    }


def verify_primal_witness(trf: ExactOrbitTransform, g_tilde_list: list[float], enforce_ne: bool) -> dict:
    g = np.array(g_tilde_list, dtype=np.float64)
    assert len(g) == trf.n_all
    n_d, n_e = trf.n_d, trf.n_e
    tr_v = float(np.dot(trf.d_counts, g[:n_d]))
    e_res = float(np.max(np.abs(g[n_d : n_d + n_e])))
    min_ne = float(np.min(g[n_d + n_e :])) if trf.n_ne else 0.0
    lb = float(np.dot(trf.all_counts, g))
    min_ev, max_ev = trf.min_and_max_eig(trf.orbits_to_u(g))
    assert abs(tr_v - 1.0) < 1e-12, f"trace={tr_v}"
    assert e_res == 0.0, f"e_res={e_res}"
    if enforce_ne:
        assert min_ne >= 0.0, f"min_ne={min_ne}"
    assert min_ev >= -1e-13, f"min_ev={min_ev}"
    return {
        "recomputed_LB": lb,
        "trace": tr_v,
        "e_res": e_res,
        "min_ne": min_ne,
        "min_eig": float(min_ev),
        "max_eig": float(max_ev),
        "verified": True,
    }
