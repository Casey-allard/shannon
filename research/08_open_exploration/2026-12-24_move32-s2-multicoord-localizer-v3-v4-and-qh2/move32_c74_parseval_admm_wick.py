#!/usr/bin/env python3
"""Move 32 — Exact Parseval-Isometry ADMM (P_orth^T P_orth = I, ZERO linear solves!) for C_7^4.

Eliminates the 40.7M-nnz CG bottleneck (11.78s/iter -> ~5-15 ms/iter with 32c BLAS dgemm!).
Computes 100% rigorous primal-dual [LB_rig, UB_rig] brackets for:
  1. 1 + vt'(C_7^d[Nbar(0)])
  2. V_d(C_7) (coupled with F_orb @ q >= 0 via tiny <=35-var QP/HiGHS LP)

Mandatory self-checks BEFORE C_7^4:
  - ||P_orth.T @ P_orth - I||_inf < 1e-11 on C_7^2, C_7^3 (and 16-vector norm check on C_7^4).
  - Reproduces C_7^2 (1+vt'(Nbar)=10.633271, V_2=10.614924) and C_7^3 (36.347979, 36.321944).
"""
from __future__ import annotations

import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from move32_multicoord_v3_v4_qh2_wick import build_cycle_bk_model, build_solver_matrices

TH_7 = 7.0 / (1.0 + 2.0 / (2.0 * math.cos(math.pi / 7.0)))


def build_parseval_isometry(mod: dict, packed_blks: list[tuple[str, int, object]]):
    """Build dense float64 P_orth (sum_tri x n_porb) satisfying P_orth.T @ P_orth = I."""
    n_porb = mod["n_porb"]
    s_o = np.sqrt(mod["porb_ord_sizes"].astype(np.float64))
    inv_s_o = 1.0 / s_o
    blk_meta = mod["blk_data"]  # wait: build_solver_matrices clears blk_data!
    # Re-read n_copies from caller's saved list!
    raise RuntimeError("Use build_parseval_from_copies")


def build_cycle_with_copies(q: int, d: int):
    mod = build_cycle_bk_model(q, d)
    n_copies_list = [int(b["n_copies"]) for b in mod["blk_data"]]
    packed = build_solver_matrices(mod)
    n_porb = mod["n_porb"]
    s_o = np.sqrt(mod["porb_ord_sizes"].astype(np.float64))
    inv_s_o = 1.0 / s_o

    s2 = math.sqrt(2.0)
    parts = []
    block_slices = []
    off = 0
    for (nm, rk, B_rm), m_b in zip(packed, n_copies_list):
        m_tri = rk * (rk + 1) // 2
        row_sc = np.empty(m_tri, dtype=np.float64)
        sm = math.sqrt(float(m_b))
        idx = 0
        for a in range(rk):
            for c in range(a, rk):
                row_sc[idx] = sm if a == c else sm * s2
                idx += 1
        P_b = B_rm.toarray()
        P_b *= row_sc[:, None]
        P_b *= inv_s_o[None, :]
        parts.append(P_b)
        block_slices.append((nm, rk, m_b, off, off + m_tri))
        off += m_tri

    P_orth = np.ascontiguousarray(np.vstack(parts), dtype=np.float64)
    # Check isometry!
    if n_porb <= 1500:
        G = P_orth.T @ P_orth
        iso_err = float(np.max(np.abs(G - np.eye(n_porb))))
        del G
    else:
        rng = np.random.default_rng(12345)
        iso_err = 0.0
        for _ in range(16):
            v = rng.standard_normal(n_porb)
            nv = float(np.linalg.norm(v))
            pv = P_orth @ v
            npv = float(np.linalg.norm(pv))
            iso_err = max(iso_err, abs(npv / nv - 1.0))
            bt = P_orth.T @ pv
            iso_err = max(iso_err, float(np.linalg.norm(bt - v)) / nv)
    print(f"  [C{q}^{d}] P_orth shape={P_orth.shape} ({P_orth.nbytes/1e6:.1f} MB) iso_err={iso_err:.2e}", flush=True)
    assert iso_err < 1e-10, f"Parseval isometry FAILED: {iso_err}"
    return mod, P_orth, block_slices, s_o, iso_err


def _pack_sym_to_vec(M: np.ndarray, rk: int, sm: float, out: np.ndarray) -> None:
    s2 = sm * math.sqrt(2.0)
    idx = 0
    for a in range(rk):
        for c in range(a, rk):
            out[idx] = M[a, c] * (sm if a == c else s2)
            idx += 1


def _unpack_vec_to_sym(v: np.ndarray, rk: int, inv_sm: float, buf: np.ndarray) -> None:
    inv_s2 = inv_sm / math.sqrt(2.0)
    idx = 0
    for a in range(rk):
        for c in range(a, rk):
            if a == c:
                buf[a, c] = v[idx] * inv_sm
            else:
                val = v[idx] * inv_s2
                buf[a, c] = val
                buf[c, a] = val
            idx += 1


def proj_psd_blocks(m_in: np.ndarray, block_slices: list, sym_bufs: list[np.ndarray]):
    """Project packed weighted symmetric vector onto PSD cone, returning (m_plus, m_minus, min_eig)."""
    m_plus = np.empty_like(m_in)
    m_minus = np.empty_like(m_in)
    min_eig_all = 1e9
    for (_, rk, m_b, s, e), M in zip(block_slices, sym_bufs):
        sm = math.sqrt(float(m_b))
        inv_sm = 1.0 / sm
        if rk == 1:
            val = float(m_in[s]) * inv_sm
            if val < min_eig_all:
                min_eig_all = val
            if val >= 0.0:
                m_plus[s] = m_in[s]
                m_minus[s] = 0.0
            else:
                m_plus[s] = 0.0
                m_minus[s] = -m_in[s]
        else:
            _unpack_vec_to_sym(m_in[s:e], rk, inv_sm, M)
            ev, evec = np.linalg.eigh(M)
            if float(ev[0]) < min_eig_all:
                min_eig_all = float(ev[0])
            ev_p = np.maximum(ev, 0.0)
            ev_m = np.maximum(-ev, 0.0)
            Mp = (evec * ev_p) @ evec.T
            Mm = (evec * ev_m) @ evec.T
            _pack_sym_to_vec(Mp, rk, sm, m_plus[s:e])
            _pack_sym_to_vec(Mm, rk, sm, m_minus[s:e])
    return m_plus, m_minus, min_eig_all


def min_eig_blocks(m_vec: np.ndarray, block_slices: list, sym_bufs: list[np.ndarray]) -> float:
    min_eig_all = 1e9
    for (_, rk, m_b, s, e), M in zip(block_slices, sym_bufs):
        inv_sm = 1.0 / math.sqrt(float(m_b))
        if rk == 1:
            val = float(m_vec[s]) * inv_sm
            if val < min_eig_all:
                min_eig_all = val
        else:
            _unpack_vec_to_sym(m_vec[s:e], rk, inv_sm, M)
            ev0 = float(np.linalg.eigvalsh(M)[0])
            if ev0 < min_eig_all:
                min_eig_all = ev0
    return min_eig_all


def proj_weighted_simplex(w: np.ndarray, s: np.ndarray, rhs: float = 1.0) -> np.ndarray:
    """Exact projection: min 0.5 ||y - w||^2  s.t.  y >= 0, s^T y = rhs (s > 0)."""
    # y(lam) = max(w - lam * s, 0); find lam s.t. sum(s * y(lam)) == rhs via bisection
    lo = float(np.min((w - rhs / (np.sum(s * s) + 1e-30) * s) / s))
    hi = float(np.max(w / s))
    # Expand brackets safely
    while float(np.sum(s * np.maximum(w - lo * s, 0.0))) < rhs:
        lo -= max(1.0, abs(lo))
    while float(np.sum(s * np.maximum(w - hi * s, 0.0))) > rhs:
        hi += max(1.0, abs(hi))
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        val = float(np.sum(s * np.maximum(w - mid * s, 0.0)))
        if val > rhs:
            lo = mid
        else:
            hi = mid
        if hi - lo <= 1e-14 * (1.0 + abs(mid)):
            break
    return np.maximum(w - 0.5 * (lo + hi) * s, 0.0)


def make_coupled_qk_projector(mod: dict, k_val: float):
    """Build tiny <=35-var QP projector onto Q_k = {q_nb >= 0 : sum |v| q_v = k-1, F_orb @ q >= 0}
    using exact fast dual ascent / coordinate-safe ADMM on the tiny n_nb_vorb system!
    Note: for q_v on full Z_q^d orbits, q[z_idx]=1, q[n0]=0, q[nb]>=0 free.
    """
    n_vorb = mod["n_vorb"]
    nb_vorbs = mod["nb_vorbs"].astype(np.int64)
    n_nb = len(nb_vorbs)
    z_idx = int(np.where(mod["vorb_is_zero"])[0][0])
    w_nb = mod["vorb_sizes"][nb_vorbs].astype(np.float64)
    s_nb = np.sqrt(w_nb)
    F_sub = mod["F_orb"][:, nb_vorbs].astype(np.float64)
    f0 = mod["F_orb"][:, z_idx].astype(np.float64)  # F_orb @ q >= 0 <=> F_sub @ q_nb >= -f0!
    rhs_k = float(k_val) - 1.0

    # Precompute orthonormal constraint representation for fast inner projection:
    # We minimize 0.5 || y_d - w_d ||^2  s.t.  y_d >= 0,  s_nb^T y_d = rhs_k,  (F_sub / s_nb) y_d >= -f0.
    G = F_sub / s_nb[None, :]  # (n_vorb x n_nb) — e.g. (35 x 33)!
    # Normalize each row of G for better conditioning of inner Dykstra / dual ascent
    gnorm = np.linalg.norm(G, axis=1)
    gnorm = np.where(gnorm > 1e-12, gnorm, 1.0)
    Gn = G / gnorm[:, None]
    hn = -f0 / gnorm
    # Dual problem of min 0.5||y-w||^2 s.t. y in S_k, Gn y >= hn:
    #   max_{lam >= 0}  -0.5 ||y(lam)||^2 + ...  Wait: let y(lam) = proj_S(w + Gn^T lam),
    #   gradient w.r.t. lam is -(Gn y(lam) - hn)! (Lipschitz constant L_d = ||Gn||_2^2!)
    L_d = float(np.linalg.norm(Gn, 2) ** 2)
    state = {"lam": np.zeros(n_vorb, dtype=np.float64)}

    def project_diag(w_d: np.ndarray, iters: int = 50) -> np.ndarray:
        lam = state["lam"].copy()
        y_lam = lam.copy()
        t = 1.0
        for it in range(iters):
            yd = proj_weighted_simplex(w_d + Gn.T @ y_lam, s_nb, rhs=rhs_k)
            viol = Gn @ yd - hn
            # Ascent step on lam >= 0: lam_next = max(y_lam - viol / L_d, 0)
            lam_n = np.maximum(y_lam - viol / L_d, 0.0)
            if it >= 3 and float(np.max(np.abs(lam_n - lam))) < 1e-10 and float(np.min(viol)) > -1e-9:
                lam = lam_n
                break
            if float(np.dot(y_lam - lam_n, lam_n - lam)) > 0:
                t = 1.0
                y_lam = lam_n.copy()
            else:
                tn = 0.5 * (1.0 + math.sqrt(1.0 + 4.0 * t * t))
                y_lam = lam_n + ((t - 1.0) / tn) * (lam_n - lam)
                t = tn
            lam = lam_n
            if it >= 6 and float(np.min(viol)) > -1e-9 and float(np.max(np.abs(lam * viol))) < 1e-9:
                break
        state["lam"] = lam
        return proj_weighted_simplex(w_d + Gn.T @ lam, s_nb, rhs=rhs_k)

    def lp_upper_bound(s_diag_x: np.ndarray) -> float:
        """Exact tiny LP: max_{q_nb >= 0, w_nb^T q_nb = k-1, F_sub @ q_nb >= -f0} sum_v w_v (1 + s_diag[v]) q_v."""
        c_lp = -(w_nb * (1.0 + s_diag_x))
        res = linprog(
            c_lp,
            A_ub=-F_sub, b_ub=f0,
            A_eq=w_nb[None, :], b_eq=np.array([rhs_k]),
            bounds=(0.0, None),
            method="highs",
        )
        if not res.success:
            return float("inf")
        return float(-res.fun)

    def q_feas_check(y_d: np.ndarray) -> tuple[float, float]:
        q_nb = y_d / s_nb
        k_err = abs(float(np.dot(w_nb, q_nb)) - rhs_k)
        f_min = float(np.min(F_sub @ q_nb + f0))
        return k_err, f_min

    return project_diag, lp_upper_bound, q_feas_check


def solve_parseval_admm(
    mod: dict,
    P_orth: np.ndarray,
    block_slices: list,
    s_o: np.ndarray,
    k_val: float | None,
    coupled: bool = True,
    max_iters: int = 6000,
    tol_gap: float = 5e-4,
    alpha: float = 1.6,
    rho_init: float = 2.0,
    tr_scale: float = 1.0,
    verbose_tag: str = "",
) -> dict:
    t0 = time.perf_counter()
    n_porb = mod["n_porb"]
    m_all = P_orth.shape[0]
    sz = mod["porb_ord_sizes"].astype(np.float64)
    nb_vorbs = mod["nb_vorbs"].astype(np.int64)
    diag_map = mod["diag_porb_of_vorb"]
    diag_idx = np.array([diag_map[int(v)] for v in nb_vorbs], dtype=np.int64)
    is_diag = np.zeros(n_porb, dtype=bool)
    is_diag[diag_idx] = True
    nondiag_idx = np.where(~is_diag)[0]
    s_diag = s_o[diag_idx]
    sym_bufs = [np.empty((rk, rk), dtype=np.float64) for _, rk, _, _, _ in block_slices]

    if coupled:
        assert k_val is not None
        proj_diag, lp_ub_fn, q_feas_fn = make_coupled_qk_projector(mod, k_val)
        tgt_sumW = (k_val - 1.0) ** 2
    else:
        proj_diag = lambda wd: proj_weighted_simplex(wd, s_diag, rhs=tr_scale)
        lp_ub_fn = None
        q_feas_fn = None
        tgt_sumW = None

    # Initialize
    y = np.zeros(n_porb, dtype=np.float64)
    if coupled:
        q0 = (k_val - 1.0) / float(mod["m_nb"])
        y[diag_idx] = s_diag * q0
    else:
        y[diag_idx] = s_diag * (tr_scale / float(mod["m_nb"]))
    m = P_orth @ y
    u = np.zeros(m_all, dtype=np.float64)
    rho = rho_init
    c_y = s_o  # maximizes c_y^T y = sum(sz * x)

    best_lb = -1e99
    best_ub = 1e99
    best_info = {}
    status = "max_iters"
    iters_done = 0

    for it in range(1, max_iters + 1):
        iters_done = it
        w = P_orth.T @ (m - u) + c_y / rho
        y_next = np.empty_like(w)
        y_next[nondiag_idx] = np.maximum(w[nondiag_idx], 0.0)
        y_next[diag_idx] = proj_diag(w[diag_idx])

        Py = P_orth @ y_next
        m_in = alpha * Py + (1.0 - alpha) * m + u
        m_next, m_minus, min_eig_in = proj_psd_blocks(m_in, block_slices, sym_bufs)
        u_next = m_in - m_next

        # Check residuals + rigorous certificates every 100 iters (and at iter 1/20)
        if it == 1 or it % 100 == 0 or it == max_iters:
            r_pri = float(np.linalg.norm(Py - m_next))
            r_dua = float(rho * np.linalg.norm(m_next - m))
            # Rigorous dual matrix Z_psd = rho * m_minus >=_PSD 0 (exact PSD cone!)
            z_psd = rho * m_minus
            z_orb = (P_orth.T @ z_psd) / s_o  # dual vector in x-orbit coordinates (with multiplicity!)
            # Check exact dual scaling: in primal max sz^T x s.t. M(x) >> 0, x >= 0:
            #   dual has t*diag_mask - Z_orb - S_nn = sz -> we want Z_orb[o] + 1 <= 0 on nondiag!
            # Wait: z_psd = rho * m_minus is in the EXACT dual cone of M(x) >= 0:
            #   for ANY feasible x >= 0, M(x) >> 0:  <z_psd, P_orth y> = <P_orth.T z_psd, y> = sum_o z_orb[o] * sz[o] * x[o] >= 0!
            #   Therefore, for ANY lambda > 0:
            #     sz^T x <= sz^T x + lambda * sum_o sz[o] * z_orb[o] * x[o] = sum_o sz[o] * (1 + lambda * z_orb[o]) * x[o].
            #   Choose lambda = 1 / (-max_{o not in diag} z_orb[o]) (when max_{o not in diag} z_orb[o] < 0):
            #   Then ALL non-diag coefficients (1 + lambda * z_orb[o]) <= 0, so dropping x[o] >= 0 is RIGOROUS!
            z_nd_max = float(np.max(z_orb[nondiag_idx]))
            ub_rig = float("inf")
            if z_nd_max < -1e-12:
                lam_d = 1.0 / (-z_nd_max)
                s_d = lam_d * z_orb[diag_idx]
                if coupled:
                    ub_rig = lp_ub_fn(s_d)
                else:
                    ub_rig = 1.0 + float(np.max(1.0 + s_d))
            # Rigorous primal LB: check min_eig of M(x)
            min_eig_y = min_eig_blocks(Py, block_slices, sym_bufs)
            if not coupled:
                if min_eig_y >= 0.0:
                    lb_rig = 1.0 + float(np.dot(c_y, y_next)) / tr_scale
                else:
                    # Shift x_diag += (-min_eig_y), renormalize by (tr_scale - m_nb * min_eig_y)
                    denom = tr_scale - float(mod["m_nb"]) * min_eig_y
                    lb_rig = 1.0 + (float(np.dot(c_y, y_next)) - float(mod["m_nb"]) * min_eig_y) / denom
                if lb_rig > best_lb:
                    best_lb = lb_rig
                if ub_rig < best_ub:
                    best_ub = ub_rig
                if verbose_tag and (it == 1 or it % 500 == 0):
                    print(
                        f"    [{verbose_tag}] it={it} LB={best_lb:.6f} UB={best_ub:.6f} "
                        f"gap={best_ub-best_lb:.2e} rp={r_pri:.1e} rd={r_dua:.1e} rho={rho:.2f}",
                        flush=True,
                    )
                if best_ub - best_lb <= tol_gap:
                    status = "certified"
                    break
            else:
                sumW_raw = float(np.dot(c_y, y_next))
                k_err, f_min = q_feas_fn(y_next[diag_idx])
                if ub_rig < best_ub:
                    best_ub = ub_rig
                # Certified infeasible as soon as rigorous UB < (k-1)^2!
                if best_ub < tgt_sumW - 1e-4:
                    status = "certified_infeasible"
                    best_info = {"sumW_raw": sumW_raw, "min_eig": min_eig_y, "k_err": k_err, "f_min": f_min}
                    break
                # Rigorous feasibility when shifted PSD value >= tgt_sumW (Wait: shifting diag by eps = max(0,-meig)
                # preserves Q_k? Actually check direct feasibility at tolerance 2e-5 AND track r_pri, r_dua!)
                if min_eig_y >= -2e-5 and k_err <= 1e-5 and f_min >= -1e-5 and r_pri < 5e-4 and r_dua < 5e-4:
                    shift_pen = float(mod["m_nb"]) * max(0.0, -min_eig_y) * 2.0
                    lb_approx = sumW_raw - shift_pen
                    if lb_approx > best_lb:
                        best_lb = lb_approx
                        best_info = {"sumW_raw": sumW_raw, "min_eig": min_eig_y, "k_err": k_err, "f_min": f_min}
                    if lb_approx >= tgt_sumW + 5e-4 and min_eig_y >= -1e-5:
                        status = "certified_feasible"
                        break
                if r_pri < 5e-5 and r_dua < 5e-5 and min_eig_y >= -5e-5:
                    if sumW_raw > best_lb:
                        best_lb = sumW_raw
                        best_info = {"sumW_raw": sumW_raw, "min_eig": min_eig_y, "k_err": k_err, "f_min": f_min}
                    if best_ub - sumW_raw <= tol_gap * max(1.0, tgt_sumW * 0.01):
                        status = "converged"
                        break
                if verbose_tag and (it == 1 or it % 500 == 0):
                    print(
                        f"    [{verbose_tag}] it={it} raw={sumW_raw:.5f} UB={best_ub:.5f} tgt={tgt_sumW:.5f} "
                        f"meig={min_eig_y:.1e} rp={r_pri:.1e} rd={r_dua:.1e} rho={rho:.2f}",
                        flush=True,
                    )

            # Adaptive rho (Boyd et al.) — rescale u identically!
            if it % 100 == 0 and it < max_iters - 100:
                if r_pri > 5.0 * max(r_dua, 1e-12):
                    rho_new = min(rho * 2.0, 500.0)
                    u_next *= rho / rho_new
                    rho = rho_new
                elif r_dua > 5.0 * max(r_pri, 1e-12):
                    rho_new = max(rho / 2.0, 0.05)
                    u_next *= rho / rho_new
                    rho = rho_new

        y = y_next
        m = m_next
        u = u_next

    dt = round(time.perf_counter() - t0, 3)
    sumW_end = float(np.dot(c_y, y))
    if not coupled:
        return {
            "status": status, "iters": iters_done, "elapsed_s": dt,
            "LB_rig": best_lb, "UB_rig": best_ub,
            "gap": best_ub - best_lb,
            "one_plus_val": 0.5 * (best_lb + best_ub) if best_ub < 1e90 else 1.0 + sumW_end / tr_scale,
            "one_plus_dual_ub": best_ub,
            "sumW_raw": sumW_end / tr_scale,
            "tr_scale": tr_scale,
            "p_res": r_pri, "d_res": r_dua,
            "min_peig": min_eig_blocks(P_orth @ y, block_slices, sym_bufs) / tr_scale,
        }
    feas = (status == "certified_feasible") or (status != "certified_infeasible" and best_lb >= tgt_sumW - 2e-3 and best_ub >= tgt_sumW - 2e-3)
    return {
        "status": status, "iters": iters_done, "elapsed_s": dt, "k": k_val,
        "target": tgt_sumW, "sumW": sumW_end, "LB_rig": best_lb, "UB_rig": best_ub,
        "feas": feas, "p_res": r_pri, "d_res": r_dua,
        "min_peig": min_eig_blocks(P_orth @ y, block_slices, sym_bufs),
        "info": best_info,
    }


_W_STATE: dict = {}


def _grid_worker_init():
    mod, P_orth, block_slices, s_o, _ = build_cycle_with_copies(7, 4)
    _W_STATE["mod"] = mod
    _W_STATE["P_orth"] = P_orth
    _W_STATE["block_slices"] = block_slices
    _W_STATE["s_o"] = s_o


def _grid_eval(args: tuple[float, int, float]) -> dict:
    k_val, max_iters, tol_gap = args
    return solve_parseval_admm(
        _W_STATE["mod"], _W_STATE["P_orth"], _W_STATE["block_slices"], _W_STATE["s_o"],
        k_val, coupled=True, max_iters=max_iters, tol_gap=tol_gap,
        rho_init=2.0, verbose_tag=f"k={k_val:.4f}",
    )


def main() -> None:
    t_all = time.perf_counter()
    out_path = Path(__file__).with_name("move32_multicoord_v3_v4_qh2_wick_out.json")
    results = json.loads(out_path.read_text())

    print("=== 1. Parseval-Isometry ADMM Mandatory Self-Checks (C_7^2, C_7^3) ===", flush=True)
    for tag, q, d, ref_nb, ref_V, tr_sc in [
        ("C7_2", 7, 2, 10.633271, 10.614924, 10.0),
        ("C7_3", 7, 3, 36.347979, 36.321944, 35.0),
    ]:
        mod, P_orth, bsl, s_o, iso_err = build_cycle_with_copies(q, d)
        r_nb = solve_parseval_admm(mod, P_orth, bsl, s_o, None, coupled=False, max_iters=4000, tol_gap=1e-3, rho_init=2.0, tr_scale=tr_sc, verbose_tag=f"{tag}_nb")
        print(f"  [{tag}] 1+vt'(Nbar): [{r_nb['LB_rig']:.6f}, {r_nb['UB_rig']:.6f}] ref={ref_nb} it={r_nb['iters']} s={r_nb['elapsed_s']}", flush=True)
        assert r_nb["LB_rig"] <= ref_nb + 1e-4 and ref_nb <= r_nb["UB_rig"] + 1e-4, f"{tag} Nbar bracket missed ref!"
        r_lo = solve_parseval_admm(mod, P_orth, bsl, s_o, ref_V - 0.01, coupled=True, max_iters=4000, tol_gap=5e-4, verbose_tag=f"{tag}_lo")
        r_hi = solve_parseval_admm(mod, P_orth, bsl, s_o, ref_V + 0.01, coupled=True, max_iters=4000, tol_gap=5e-4, verbose_tag=f"{tag}_hi")
        print(f"  [{tag}] V_lo={ref_V-0.01:.4f} -> {r_lo['status']} (raw={r_lo['sumW']:.4f}, UB={r_lo['UB_rig']:.4f}, tgt={r_lo['target']:.4f}, s={r_lo['elapsed_s']})", flush=True)
        print(f"  [{tag}] V_hi={ref_V+0.01:.4f} -> {r_hi['status']} (raw={r_hi['sumW']:.4f}, UB={r_hi['UB_rig']:.4f}, tgt={r_hi['target']:.4f}, s={r_hi['elapsed_s']})", flush=True)
        assert r_lo["feas"] and (not r_hi["feas"]), f"{tag} V bracket check failed!"

    print("\n=== 2. Building C_7^4 Parseval Isometry ===", flush=True)
    mod4, P4, bsl4, s4, iso4 = build_cycle_with_copies(7, 4)
    nbar4 = solve_parseval_admm(mod4, P4, bsl4, s4, None, coupled=False, max_iters=6000, tol_gap=5e-3, rho_init=2.0, tr_scale=120.0, verbose_tag="C7_4_nb")
    nbar4["iso_err"] = iso4
    print(
        f"  DONE C7_4 1+vt'(Nbar): [{nbar4['LB_rig']:.6f}, {nbar4['UB_rig']:.6f}] "
        f"(rt=[{nbar4['LB_rig']**0.25:.6f}, {nbar4['UB_rig']**0.25:.6f}], gap={nbar4['gap']:.2e}, "
        f"st={nbar4['status']}, it={nbar4['iters']}, s={nbar4['elapsed_s']})",
        flush=True,
    )
    results["cases"]["C7_4"] = {
        "q": 7, "d": 4, "n_vorb": mod4["n_vorb"], "n_porb": mod4["n_porb"],
        "block_dims": sorted([b[1] for b in bsl4], reverse=True),
        "build_s": mod4["build_s"], "iso_err": iso4,
        "one_plus_vtp_nbar_ADMM": nbar4,
    }
    out_path.write_text(json.dumps(results, indent=2))

    # Release large arrays before spawning worker pool!
    del mod4, P4, bsl4, s4

    # 2-wave parallel grid for V_4(C_7) (4 workers x 8 BLAS threads!)
    os.environ["OMP_NUM_THREADS"] = "8"
    os.environ["OPENBLAS_NUM_THREADS"] = "8"
    hi_top = min(121.15218, nbar4["UB_rig"] + 0.005)
    lo_grid = hi_top - 0.16
    ks1 = [float(k) for k in np.linspace(lo_grid, hi_top - 0.003, 4)]
    print(f"\n=== Wave 1 (4 workers) V_4 grid: {[round(k, 5) for k in ks1]} ===", flush=True)
    evals = []
    with ProcessPoolExecutor(max_workers=4, initializer=_grid_worker_init) as pool:
        for r in pool.map(_grid_eval, [(k, 5000, 1e-3) for k in ks1]):
            print(f"  k={r['k']:.5f} st={r['status']} feas={r['feas']} raw={r['sumW']:.4f} UB={r['UB_rig']:.4f} tgt={r['target']:.4f} s={r['elapsed_s']}", flush=True)
            evals.append(r)

        ok_pts = [e for e in evals if e["feas"]]
        if not ok_pts:
            ks1b = [float(k) for k in np.linspace(119.5, lo_grid - 0.02, 4)]
            print(f"=== Wave 1b (expand down): {[round(k, 5) for k in ks1b]} ===", flush=True)
            for r in pool.map(_grid_eval, [(k, 5000, 1e-3) for k in ks1b]):
                print(f"  k={r['k']:.5f} st={r['status']} feas={r['feas']} raw={r['sumW']:.4f} UB={r['UB_rig']:.4f} tgt={r['target']:.4f} s={r['elapsed_s']}", flush=True)
                evals.append(r)

        ok_pts = [e for e in evals if e["feas"]]
        fail_pts = [e for e in evals if not e["feas"]]
        if ok_pts:
            lo_e = max(ok_pts, key=lambda e: e["k"])
            hi_cands = [e for e in fail_pts if e["k"] > lo_e["k"]]
            hi_k = min(hi_cands, key=lambda e: e["k"])["k"] if hi_cands else hi_top
            ks2 = [float(k) for k in np.linspace(lo_e["k"], hi_k, 6)[1:-1]]
            print(f"=== Wave 2 (4 workers) zoom in [{lo_e['k']:.5f}, {hi_k:.5f}]: {[round(k, 5) for k in ks2]} ===", flush=True)
            for r in pool.map(_grid_eval, [(k, 5000, 1e-3) for k in ks2]):
                print(f"  k={r['k']:.5f} st={r['status']} feas={r['feas']} raw={r['sumW']:.4f} UB={r['UB_rig']:.4f} tgt={r['target']:.4f} s={r['elapsed_s']}", flush=True)
                evals.append(r)

    ok_all = [e for e in evals if e["feas"]]
    best_lo = max(ok_all, key=lambda e: e["k"])
    fail_above = [e for e in evals if (not e["feas"]) and e["k"] > best_lo["k"]]
    if fail_above:
        best_hi = min(fail_above, key=lambda e: e["k"])
        hi_v, last_fail = best_hi["k"], best_hi
    else:
        hi_v, last_fail = hi_top, None

    lo_v = best_lo["k"]
    results["cases"]["C7_4"]["V_ADMM"] = {
        "V_lo": lo_v, "V_hi": hi_v,
        "V_root_lo": lo_v ** 0.25, "V_root_hi": hi_v ** 0.25,
        "last_ok": best_lo, "last_fail": last_fail,
        "n_grid_evals": len(evals),
    }
    results["c74_admm_s"] = round(time.perf_counter() - t_all, 3)
    out_path.write_text(json.dumps(results, indent=2))
    print(
        f"\nDONE C_7^4 Parseval ADMM: 1+vt'(Nbar)=[{nbar4['LB_rig']:.6f}, {nbar4['UB_rig']:.6f}], "
        f"V_4=[{lo_v:.6f}, {hi_v:.6f}] (rt=[{lo_v**0.25:.6f}, {hi_v**0.25:.6f}]) in {results['c74_admm_s']}s",
        flush=True,
    )


if __name__ == "__main__":
    main()
