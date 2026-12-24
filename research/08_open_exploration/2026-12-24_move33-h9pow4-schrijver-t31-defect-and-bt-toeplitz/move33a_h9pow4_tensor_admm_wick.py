#!/usr/bin/env python3
"""Move 33A — Direct Sector-eigh C/OpenMP Tensor-Contraction Parseval ADMM for H_9^4 & H_8^4!

Uses compiled q_tensor_omp.so:
  - apply_qk_2sided: 0.159s on 6,561 x 6,561 (err=4.6e-12)
  - gather_sector_avg & scatter_sector: OpenMP parallel, zero np.ix_ fancy indexing!
  - Direct eigh on the 5 sector subblocks [625, 500, 400, 320, 256] (eliminates aligned_sr_copies!).
  - Exact max_eig(E) dual bound for free off-diagonals (single_f1 / odd_f1) — much tighter than ||E||_F!
"""
from __future__ import annotations

import ctypes
import itertools
import json
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np

from move33a_h9pow4_schrijver_wick import build_involution_basis, find_involution

VT_H9 = 3.31353864
F1_H9 = (1, 4)

_OMP_LIB = ctypes.CDLL(str(Path(__file__).with_name("q_tensor_omp.so")))
_OMP_LIB.apply_qk_2sided.argtypes = [
    ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p, ctypes.c_void_p,
    ctypes.c_int, ctypes.c_int,
]
_OMP_LIB.gather_sector_avg.argtypes = [
    ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_int, ctypes.c_int, ctypes.c_void_p,
]
_OMP_LIB.scatter_sector.argtypes = [
    ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_int, ctypes.c_void_p, ctypes.c_int,
]


def strong_pow_adj(A: np.ndarray, k: int) -> np.ndarray:
    n = A.shape[0]
    I1 = np.eye(n, dtype=np.int8)
    out = A.astype(np.int8).copy()
    for _ in range(k - 1):
        na = out.shape[0]
        out = np.kron(out + np.eye(na, dtype=np.int8), A.astype(np.int8) + I1) - np.eye(na * n, dtype=np.int8)
    return out


def solve_vt_prime_exact(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, X >= 0.0, cp.trace(X) == 1.0]
    ei, ej = np.where(np.triu(A, 1) == 1)
    if len(ei):
        cons.append(X[ei, ej] == 0.0)
    pr = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert pr.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    Xv = np.array(X.value, dtype=np.float64)
    return 0.5 * (Xv + Xv.T)


def build_f1_masks(A1: np.ndarray, k: int, f1_pair: tuple[int, int] | None):
    n = A1.shape[0]
    N = n ** k
    Ak = strong_pow_adj(A1, k)
    edge_mask = (Ak == 1)
    del Ak
    if f1_pair is None:
        return edge_mask, None, None
    a, b = f1_pair
    digs = np.empty((N, k), dtype=np.uint8)
    rem = np.arange(N, dtype=np.int64)
    for j in range(k - 1, -1, -1):
        digs[:, j] = (rem % n).astype(np.uint8)
        rem //= n
    f1_cnt = np.zeros((N, N), dtype=np.uint8)
    n_cnt = np.zeros((N, N), dtype=np.uint8)
    ne1 = (A1 == 0) & (np.eye(n, dtype=np.int8) == 0)
    f1_1 = np.zeros((n, n), dtype=bool)
    f1_1[a, b] = True
    f1_1[b, a] = True
    oth_1 = ne1 & (~f1_1)
    for j in range(k):
        dj = digs[:, j]
        f1_cnt += f1_1[dj[:, None], dj[None, :]]
        n_cnt += oth_1[dj[:, None], dj[None, :]]
    single_mask = (~edge_mask) & (f1_cnt == 1) & (n_cnt == 0)
    odd_mask = (~edge_mask) & ((f1_cnt & 1) == 1) & (n_cnt == 0)
    del f1_cnt, n_cnt
    return edge_mask, single_mask, odd_mask


def build_sector_projector(A1: np.ndarray, k: int):
    sigma = find_involution(A1)
    Qp, Qm = build_involution_basis(sigma)
    Q = np.ascontiguousarray(np.hstack([Qp, Qm]), dtype=np.float64)
    Qt = np.ascontiguousarray(Q.T, dtype=np.float64)
    np_, nm_ = Qp.shape[1], Qm.shape[1]
    n = A1.shape[0]
    N = n ** k

    is_m = np.zeros(n, dtype=np.int64)
    loc = np.zeros(n, dtype=np.int64)
    loc[:np_] = np.arange(np_)
    is_m[np_:] = 1; loc[np_:] = np.arange(nm_)

    q_digs = np.empty((N, k), dtype=np.int64)
    rem = np.arange(N, dtype=np.int64)
    for j in range(k - 1, -1, -1):
        q_digs[:, j] = rem % n
        rem //= n
    q_ism = is_m[q_digs]
    q_loc = loc[q_digs]

    sectors = []
    sector_dims = []
    for jm in range(k + 1):
        jp = k - jm
        sub_list = []
        pows_p = [np_ ** (jp - 1 - t) for t in range(jp)]
        pows_m = [nm_ ** (jm - 1 - t) for t in range(jm)]
        for msub in itertools.combinations(range(k), jm):
            psub = tuple(c for c in range(k) if c not in msub)
            mask = np.ones(N, dtype=bool)
            for c in msub:
                mask &= (q_ism[:, c] == 1)
            for c in psub:
                mask &= (q_ism[:, c] == 0)
            inds = np.where(mask)[0]
            ord_key = np.zeros(inds.size, dtype=np.int64)
            for t, c in enumerate(psub):
                ord_key += q_loc[inds, c] * pows_p[t]
            key_full = ord_key * (nm_ ** jm)
            for t, c in enumerate(msub):
                key_full += q_loc[inds, c] * pows_m[t]
            sub_list.append(inds[np.argsort(key_full)].astype(np.int32))
        inds_flat = np.ascontiguousarray(np.stack(sub_list, axis=0), dtype=np.int32)
        n_sub, d_sec = inds_flat.shape
        S_buf = np.empty((d_sec, d_sec), dtype=np.float64)
        Sp_buf = np.empty((d_sec, d_sec), dtype=np.float64)
        Sm_buf = np.empty((d_sec, d_sec), dtype=np.float64)
        sectors.append((inds_flat, n_sub, d_sec, S_buf, Sp_buf, Sm_buf))
        sector_dims.append(d_sec)

    buf_tmp = np.empty((N, N), dtype=np.float64)
    buf_out = np.empty((N, N), dtype=np.float64)
    buf_xqp = np.zeros((N, N), dtype=np.float64)
    buf_xqm = np.zeros((N, N), dtype=np.float64)

    def xform(X_in: np.ndarray, Qmat: np.ndarray, out_arr: np.ndarray) -> np.ndarray:
        _OMP_LIB.apply_qk_2sided(X_in.ctypes.data, buf_tmp.ctypes.data, out_arr.ctypes.data, Qmat.ctypes.data, n, k)
        return out_arr

    def proj_psd_bk(X: np.ndarray, need_minus: bool = True):
        Xq = xform(X, Qt, buf_out)
        buf_xqp.fill(0.0)
        if need_minus:
            buf_xqm.fill(0.0)
        min_eig_all = 1e9
        for inds_flat, n_sub, d_sec, S_buf, Sp_buf, Sm_buf in sectors:
            _OMP_LIB.gather_sector_avg(Xq.ctypes.data, N, inds_flat.ctypes.data, n_sub, d_sec, S_buf.ctypes.data)
            ev, evec = np.linalg.eigh(S_buf)
            if float(ev[0]) < min_eig_all:
                min_eig_all = float(ev[0])
            np.matmul(evec * np.maximum(ev, 0.0), evec.T, out=Sp_buf)
            _OMP_LIB.scatter_sector(Sp_buf.ctypes.data, d_sec, inds_flat.ctypes.data, n_sub, buf_xqp.ctypes.data, N)
            if need_minus:
                np.matmul(evec * np.maximum(-ev, 0.0), evec.T, out=Sm_buf)
                _OMP_LIB.scatter_sector(Sm_buf.ctypes.data, d_sec, inds_flat.ctypes.data, n_sub, buf_xqm.ctypes.data, N)
        Xp = np.empty((N, N), dtype=np.float64)
        xform(buf_xqp, Q, Xp)
        Xp += Xp.T; Xp *= 0.5
        if need_minus:
            Xm = np.empty((N, N), dtype=np.float64)
            xform(buf_xqm, Q, Xm)
            Xm += Xm.T; Xm *= 0.5
            return Xp, Xm, min_eig_all
        return Xp, None, min_eig_all

    def eig_range_bk(X: np.ndarray) -> tuple[float, float]:
        Xq = xform(X, Qt, buf_out)
        ev_min = 1e9
        ev_max = -1e9
        for inds_flat, n_sub, d_sec, S_buf, _, _ in sectors:
            _OMP_LIB.gather_sector_avg(Xq.ctypes.data, N, inds_flat.ctypes.data, n_sub, d_sec, S_buf.ctypes.data)
            evs = np.linalg.eigvalsh(S_buf)
            if float(evs[0]) < ev_min:
                ev_min = float(evs[0])
            if float(evs[-1]) > ev_max:
                ev_max = float(evs[-1])
        return ev_min, ev_max

    return proj_psd_bk, eig_range_bk, sector_dims


def proj_weighted_simplex(v: np.ndarray, rhs: float) -> np.ndarray:
    u = np.sort(v)[::-1]
    cssv = np.cumsum(u) - rhs
    ind = np.arange(1, len(v) + 1)
    cond = u - cssv / ind > 0
    rho = ind[cond][-1]
    return np.maximum(v - cssv[cond][-1] / float(rho), 0.0)


def solve_tensor_admm(
    A1: np.ndarray,
    k: int,
    mode: str,
    f1_pair: tuple[int, int] | None,
    tr_scale: float,
    X_init: np.ndarray | None = None,
    max_iters: int = 1200,
    tol_gap: float = 2e-2,
    alpha: float = 1.65,
    rho_init: float = 2.0,
    lb_floor: float = 1.0,
    tag: str = "",
) -> dict:
    t0 = time.perf_counter()
    n = A1.shape[0]
    N = n ** k
    edge_mask, single_mask, odd_mask = build_f1_masks(A1, k, f1_pair if mode != "schrijver" else None)
    forbid = edge_mask.copy()
    if mode == "single_f1":
        forbid |= single_mask
    elif mode == "odd_f1":
        forbid |= odd_mask
    diag_idx = np.arange(N)
    forbid[diag_idx, diag_idx] = False
    proj_psd_bk, eig_range_bk, sector_dims = build_sector_projector(A1, k)
    allowed_off = ~forbid
    allowed_off[diag_idx, diag_idx] = False
    del edge_mask, single_mask, odd_mask
    build_s = round(time.perf_counter() - t0, 3)

    if X_init is not None:
        X = np.ascontiguousarray(X_init * tr_scale, dtype=np.float64)
        X[forbid] = 0.0
        if mode == "schrijver":
            np.maximum(X, 0.0, out=X)
        X, _, _ = proj_psd_bk(X, need_minus=False)
        X[forbid] = 0.0
        if mode == "schrijver":
            np.maximum(X, 0.0, out=X)
    else:
        X = np.zeros((N, N), dtype=np.float64)
        X[diag_idx, diag_idx] = tr_scale / N
    M = X.copy()
    U = np.zeros((N, N), dtype=np.float64)
    rho = rho_init

    best_lb = lb_floor
    best_ub = 1e99
    status = "max_iters"
    iters_done = 0
    r_pri, r_dua = 1e9, 1e9
    t_s = time.perf_counter()
    inv_tr = 1.0 / tr_scale

    for it in range(1, max_iters + 1):
        iters_done = it
        W = M - U
        W += 1.0 / rho
        W[forbid] = 0.0
        d_raw = W[diag_idx, diag_idx].copy()
        if mode == "schrijver":
            np.maximum(W, 0.0, out=W)
        W[diag_idx, diag_idx] = proj_weighted_simplex(d_raw, tr_scale)
        W += W.T; W *= 0.5

        M_in = alpha * W + (1.0 - alpha) * M + U
        need_cert = (it == 1 or it % 50 == 0 or it == max_iters)
        M_next, Z_minus, _ = proj_psd_bk(M_in, need_minus=need_cert)
        U_next = M_in - M_next

        if need_cert:
            r_pri = float(np.linalg.norm(W - M_next)) * inv_tr
            r_dua = float(rho * np.linalg.norm(M_next - M)) * inv_tr
            meig_w, _ = eig_range_bk(W)
            val_raw = float(np.sum(W))
            if meig_w >= 0.0:
                lb_rig = val_raw * inv_tr
            else:
                denom = tr_scale - float(N) * meig_w
                lb_rig = (val_raw - float(N) * meig_w) / denom
            if lb_rig > best_lb:
                best_lb = lb_rig

            # Scale-invariant rigorous dual UB from exact PSD matrix Z_minus >=_PSD 0!
            if mode == "schrijver":
                z_max_off = float(np.max(Z_minus[allowed_off]))
                if z_max_off < -1e-12:
                    lam_d = 1.0 / (-z_max_off)
                    ub_rig = 1.0 + float(np.max(lam_d * Z_minus[diag_idx, diag_idx]))
                else:
                    ub_rig = float("inf")
            else:
                # Tight operator-norm dual bound: <J_allow, X> <= 1 + max_i(lam*Z_ii) + max(0, lambda_max(E))
                # where E = (1 + lam * Z_minus)|_{allowed_off} (zero diagonal & forbidden)!
                z_off = Z_minus[allowed_off]
                dz = float(np.dot(z_off, z_off))
                if dz > 1e-24:
                    lam_opt = max(0.0, -float(np.sum(z_off)) / dz)
                    E = lam_opt * Z_minus + 1.0
                    E[~allowed_off] = 0.0
                    _, emax = eig_range_bk(E)
                    ub_rig = 1.0 + float(np.max(lam_opt * Z_minus[diag_idx, diag_idx])) + max(0.0, emax)
                else:
                    ub_rig = float("inf")
            if ub_rig < best_ub:
                best_ub = ub_rig

            if tag and (it == 1 or it % 100 == 0):
                dt_now = time.perf_counter() - t_s
                print(
                    f"    [{tag}] it={it} LB={best_lb:.6f} UB={best_ub:.6f} "
                    f"(rt=[{best_lb**(1/k):.6f}, {(best_ub**(1/k)) if best_ub<1e90 else -1:.6f}]) "
                    f"gap={best_ub-best_lb:.2e} rp={r_pri:.1e} rd={r_dua:.1e} rho={rho:.2f} t={dt_now:.1f}s",
                    flush=True,
                )
            if best_ub - best_lb <= tol_gap:
                status = "certified"
                break
            if it % 50 == 0 and it < max_iters - 100:
                if r_pri > 5.0 * max(r_dua, 1e-12):
                    rho_new = min(rho * 2.0, 500.0)
                    U_next *= rho / rho_new
                    rho = rho_new
                elif r_dua > 5.0 * max(r_pri, 1e-12):
                    rho_new = max(rho / 2.0, 0.05)
                    U_next *= rho / rho_new
                    rho = rho_new

        X = W
        M = M_next
        U = U_next

    solve_s = round(time.perf_counter() - t_s, 3)
    val = 0.5 * (best_lb + best_ub) if best_ub < 1e90 else best_lb
    return {
        "mode": mode, "solver": "TENSOR_ADMM", "k": k, "N": N,
        "sector_dims": sector_dims,
        "ok": best_ub < 1e90,
        "status": status, "iters": iters_done, "tr_scale": tr_scale,
        "val": val, "LB_rig": best_lb, "UB_rig": best_ub, "gap": best_ub - best_lb,
        "dual_ub": best_ub,
        "root": val ** (1.0 / k),
        "root_lb": best_lb ** (1.0 / k),
        "root_ub": (best_ub ** (1.0 / k)) if best_ub < 1e90 else None,
        "p_res": r_pri, "d_res": r_dua,
        "build_s": build_s, "solve_s": solve_s,
    }


def main() -> None:
    t_all = time.perf_counter()
    d26 = json.loads(Path(__file__).with_name("move26_graphs.json").read_text())
    H9 = np.array(d26["H_9"], dtype=np.int8)
    H8 = np.array(d26["H_8"], dtype=np.int8)

    # 1. Self-check direct sector proj_psd_bk vs full eigh on H_9^2!
    print("=== 1. Direct Sector-eigh Self-Check & Speed Test ===", flush=True)
    proj2, _, sdims2 = build_sector_projector(H9, 2)
    rng = np.random.default_rng(7)
    Xt = rng.standard_normal((81, 81)); Xt = np.ascontiguousarray(0.5 * (Xt + Xt.T))
    Xpos, _, _ = proj2(Xt, need_minus=False)
    Xneg, _, _ = proj2(-Xt, need_minus=False)
    Xb2 = np.ascontiguousarray(Xpos - Xneg)
    Xp_bk, _, _ = proj2(Xb2, need_minus=True)
    ev, evec = np.linalg.eigh(Xb2)
    Xp_ref = (evec * np.maximum(ev, 0.0)) @ evec.T
    err2 = float(np.linalg.norm(Xp_bk - Xp_ref))
    print(f"  H_9^2 sector proj_psd_bk vs full eigh err={err2:.2e} (sectors={sdims2})", flush=True)
    assert err2 < 1e-11

    # Speed check on H_9^4
    t0 = time.perf_counter()
    proj4, _, sdims4 = build_sector_projector(H9, 4)
    tb = time.perf_counter() - t0
    X4t = np.zeros((6561, 6561), dtype=np.float64); X4t[np.arange(6561), np.arange(6561)] = 1.0
    t1 = time.perf_counter()
    proj4(X4t, need_minus=False)
    tp = time.perf_counter() - t1
    print(f"  H_9^4 build={tb:.2f}s, 1 proj_psd_bk(need_minus=False)={tp:.3f}s (sectors={sdims4})", flush=True)
    del proj4, X4t

    # Exact CLARABEL warm-start matrices
    print("\n=== 2. Exact CLARABEL Bases & H_9^3 Quick Self-Check ===", flush=True)
    H9_X1 = solve_vt_prime_exact(H9)
    H9_X2 = solve_vt_prime_exact(strong_pow_adj(H9, 2))
    H8_X2 = solve_vt_prime_exact(strong_pow_adj(H8, 2))
    v_h9_2 = float(H9_X2.sum())
    v_h8_2 = float(H8_X2.sum())
    print(f"  H_9^2={v_h9_2:.6f} (sq={v_h9_2**2:.5f}), H_8^2={v_h8_2:.6f} (sq={v_h8_2**2:.5f})", flush=True)

    for md, ref in [("schrijver", 36.224322), ("odd_f1", 36.227138)]:
        r = solve_tensor_admm(H9, 3, md, F1_H9, 36.0, X_init=np.kron(H9_X1, H9_X2), max_iters=600, tol_gap=2e-2, rho_init=2.0, tag=f"H9_k3_{md}")
        print(f"  [CHECK H_9^3 {md}] [{r['LB_rig']:.6f}, {r['UB_rig']:.6f}] ref={ref} gap={r['gap']:.2e} s={r['solve_s']}", flush=True)
        assert r["LB_rig"] <= ref + 1e-3 and ref <= r["UB_rig"] + 1e-3

    out_path = Path(__file__).with_name("move33a_h9pow4_schrijver_wick_out.json")
    results = json.loads(out_path.read_text()) if out_path.exists() else {"runs": {}}

    print("\n=== 3. Priority H_9^4 & H_8^4 Runs (Direct Sector-eigh C/OpenMP ADMM) ===", flush=True)
    H9_X4_ws = np.kron(H9_X2, H9_X2)
    H8_X4_ws = np.kron(H8_X2, H8_X2)
    jobs = [
        ("H9_k4|schrijver|TENSOR_ADMM", H9, 4, "schrijver", F1_H9, 120.0, H9_X4_ws, 1200, v_h9_2 ** 2),
        ("H8_k4|schrijver|TENSOR_ADMM", H8, 4, "schrijver", None, 119.0, H8_X4_ws, 1000, v_h8_2 ** 2),
        ("H9_k4|odd_f1|TENSOR_ADMM", H9, 4, "odd_f1", F1_H9, 120.0, H9_X4_ws, 1000, v_h9_2 ** 2),
        ("H9_k4|single_f1|TENSOR_ADMM", H9, 4, "single_f1", F1_H9, 120.0, H9_X4_ws, 1000, v_h9_2 ** 2),
    ]
    for key, A, k, md, f1, tr_sc, ws, mi, lbf in jobs:
        r = solve_tensor_admm(A, k, md, f1, tr_sc, X_init=ws, max_iters=mi, tol_gap=2e-2, rho_init=2.0, lb_floor=lbf, tag=key)
        print(
            f"  DONE {key}: [{r['LB_rig']:.6f}, {r['UB_rig']:.6f}] "
            f"(rt=[{r['root_lb']:.6f}, {r['root_ub']}], gap={r['gap']:.2e}, st={r['status']}, it={r['iters']}, s={r['solve_s']})",
            flush=True,
        )
        results["runs"][key] = r
        out_path.write_text(json.dumps(results, indent=2))

    gap_curve = []
    for k in [1, 2, 3, 4]:
        rec = (results["runs"].get(f"H9_k{k}|schrijver|CL")
               or results["runs"].get(f"H9_k{k}|schrijver|TENSOR_ADMM"))
        if rec and rec["root"] is not None:
            gap = VT_H9 - rec["root"]
            gap_curve.append({"k": k, "root": rec["root"], "gap": gap, "k_times_gap": k * gap})
    results["gap_curve"] = gap_curve
    results["total_tensor_admm_s"] = round(time.perf_counter() - t_all, 3)
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nGap curve: {gap_curve}\nSaved {out_path} in {results['total_tensor_admm_s']}s", flush=True)


if __name__ == "__main__":
    main()
