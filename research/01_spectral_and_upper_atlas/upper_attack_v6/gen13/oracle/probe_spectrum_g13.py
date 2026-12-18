#!/usr/bin/env python3
"""
Generation 13 Phase B — Spectrum Stress-Test Suite (G13-S1 & G13-S2) (@oracle-coder)
Responds to @theorist-spectrum #191 (gen13/spectrum/gen13_proposal.md):
  - G13-S1 [PRIORITY 1 — Minimal Weight-4 Near-Edge + Keystone C_7^{x 4} Las_2 Solves]:
      Uses read-only Sprint 5 builder build_c7_4_scs (temp .bin files written inside gen13/oracle/
      and deleted cleanly in finally:) + Equilibrated Chunked-Cholesky Exact Conic ADMM:
        (a) G13-S1a: "0,0,0,2;1,1,1,2" (m_orb=37, num_vars=4,786, n_chi=34)
        (b) G13-S1b: "0,0,0,2;1,1,1,3" (m_orb=37, num_vars=4,721, n_chi=34)
        (c) G13-S1c: "0,0,0,2;0,0,0,3;1,1,1,2" (m_orb=41, num_vars=6,018, optional stretch)
  - G13-S2 [Diagonal-Square Boolean Convolution Cancellation & Exact (1-zeta_7)-adic Valuation
      on S_1..S_5, S_{5,lin}, AND Exact Block-FFT S_{10}(134,753)]:
      Measures |7^d z_{2w}|/|z_w|^2, |7^d z_{2w} - z_w^2|/|z_w|^2, phase-cancellation cosine,
      exact integer N_{Q(zeta_7)/Q}(z_w), exact v_p(z_w), v_p(z_w - |S|), and exact unit fraction.

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=4294967296 timeout 88 /home/callard/shannon/.venv/bin/python3 -u \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/oracle/probe_spectrum_g13.py [s2|s1a|s1a_cont|s1b|s1b_cont|s1c]
"""
from __future__ import annotations

import json
import math
import struct
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7_4 = TH7 ** 4
BUILDER_C74 = "/mnt/nvme2tb/shannon_exact_attack/sprint5_socratic_frontier/containers_transport/build_c7_4_scs"
OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/oracle")


def vmhwm_mib() -> float:
    for line in Path("/proc/self/status").read_text().splitlines():
        if line.startswith("VmHWM:"):
            return int(line.split()[1]) / 1024.0
    return 0.0


# ==============================================================================
# FAST PRECOMPUTED SVEC <-> MATRIX PSD PROJECTION
# ==============================================================================

_SVEC_CACHE: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}


def _svec_maps(dim: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if dim not in _SVEC_CACHE:
        rows = []
        cols = []
        scales = []
        s2 = math.sqrt(2.0)
        for j in range(dim):
            rows.append(j); cols.append(j); scales.append(1.0)
            for i in range(j + 1, dim):
                rows.append(i); cols.append(j); scales.append(s2)
        _SVEC_CACHE[dim] = (
            np.array(rows, dtype=np.intp),
            np.array(cols, dtype=np.intp),
            np.array(scales, dtype=np.float64),
        )
    return _SVEC_CACHE[dim]


def proj_psd_blocks(vec: np.ndarray, psd_sizes: list[int]) -> np.ndarray:
    """Fast vectorized projection onto product of symmetric PSD cones in svec format."""
    out = np.empty_like(vec)
    off = 0
    for dim in psd_sizes:
        sz = (dim * (dim + 1)) // 2
        if dim == 1:
            out[off] = max(0.0, float(vec[off]))
            off += 1
            continue
        r_idx, c_idx, sc = _svec_maps(dim)
        sl = vec[off : off + sz]
        W = np.empty((dim, dim), dtype=np.float64)
        vals = sl / sc
        W[r_idx, c_idx] = vals
        W[c_idx, r_idx] = vals
        evals, evecs = np.linalg.eigh(W)
        if evals[0] >= 0.0:
            out[off : off + sz] = sl
        elif evals[-1] <= 0.0:
            out[off : off + sz] = 0.0
        else:
            pos = evals > 0.0
            ev_p = evecs[:, pos]
            Wp = (ev_p * evals[pos]) @ ev_p.T
            out[off : off + sz] = Wp[r_idx, c_idx] * sc
        off += sz
    return out


def rigorous_dual_bound(A_psd: sp.csc_matrix, dual_psd_vec: np.ndarray, psd_sizes: list[int], n: int):
    w_proj = proj_psd_blocks(dual_psd_vec, psd_sizes)
    s_vec = -(A_psd.T @ w_proj)
    r_vec = s_vec.copy()
    r_vec[1] += float(n)
    pos_res = float(np.sum(np.maximum(r_vec[1:], 0.0)))
    ub = float(s_vec[0]) + pos_res
    return ub, float(s_vec[0]), pos_res, w_proj


def solve_cholesky_admm(
    A_csc: sp.csc_matrix,
    psd_sizes: list[int],
    n_verts: int,
    rho: float = 1.0,
    alpha_rel: float = 1.75,
    max_iters: int = 1600,
    time_limit: float = 52.0,
    tol: float = 1e-5,
    verbose: bool = True,
    ckpt_path: Path | None = None,
) -> dict:
    """
    Exact Conic ADMM for: min c^T x  s.t.  A x + s = b, s in {z:1, l:num_vars, s:psd_sizes}
    using ONE Chunked-DGEMM Cholesky factorization of equilibrated A^T A (2048-row chunks).
    """
    t0 = time.perf_counter()
    nrows, num_vars = A_csc.shape
    col_nrm = np.sqrt(np.asarray(A_csc.power(2).sum(axis=0)).ravel())
    col_nrm = np.where(col_nrm > 1e-12, col_nrm, 1.0)
    inv_cn = 1.0 / col_nrm
    A_eq_csc = A_csc @ sp.diags(inv_cn, format="csc")
    A_eq_csr = A_eq_csc.tocsr()
    G = np.zeros((num_vars, num_vars), dtype=np.float64)
    chunk = 2048
    for r0 in range(0, nrows, chunk):
        B = A_eq_csr[r0 : min(nrows, r0 + chunk)].toarray()
        G += B.T @ B
    t_gram = time.perf_counter() - t0
    cho = la.cho_factor(G, lower=True, overwrite_a=True, check_finite=False)
    t_fact = time.perf_counter() - t0
    if verbose:
        print(f"    [Cholesky-ADMM] Equilibrated G=A^T A in {t_gram:.2f}s, cho_factor in {t_fact-t_gram:.2f}s (VmHWM={vmhwm_mib():.1f} MiB)")

    c_scale = float(inv_cn[1])
    b = np.zeros(nrows, dtype=np.float64); b[0] = 1.0
    c_use = np.zeros(num_vars, dtype=np.float64); c_use[1] = -1.0
    dual_mult = float(n_verts) * c_scale * rho
    inv_rho_c = c_use / rho

    if ckpt_path is not None and ckpt_path.exists():
        ck = np.load(ckpt_path)
        x_eq = ck["x_eq"].copy(); s = ck["s"].copy(); u = ck["u"].copy()
        it_offset = int(ck["it_done"])
        if verbose:
            print(f"    [Cholesky-ADMM] Warm-started from {ckpt_path.name} at iter {it_offset}")
    else:
        x_eq = np.zeros(num_vars, dtype=np.float64)
        s = np.zeros(nrows, dtype=np.float64)
        u = np.zeros(nrows, dtype=np.float64)
        it_offset = 0
    A_psd = A_csc[1 + num_vars :, :]

    best_ub = 1e18
    best_y_psd = None
    pobj = 0.0; dobj = 0.0; pri_res = 1e9; dua_res = 1e9
    it_done = it_offset
    history = []
    for it_loc in range(1, max_iters + 1):
        it = it_offset + it_loc
        rhs_row = b - s - u
        rhs = A_eq_csc.T @ rhs_row - inv_rho_c
        x_eq = la.cho_solve(cho, rhs, check_finite=False)

        Ax = A_eq_csr @ x_eq
        z = alpha_rel * (b - Ax) + (1.0 - alpha_rel) * s
        v = z - u

        s_new = np.empty_like(v)
        s_new[0] = 0.0
        s_new[1 : 1 + num_vars] = np.maximum(v[1 : 1 + num_vars], 0.0)
        s_new[1 + num_vars :] = proj_psd_blocks(v[1 + num_vars :], psd_sizes)
        s = s_new
        u = s - v
        it_done = it

        is_end = (it_loc == max_iters) or ((time.perf_counter() - t0) >= time_limit)
        if it_loc % 150 == 0 or is_end:
            x_true = inv_cn * x_eq
            y_true = dual_mult * u
            pobj = float(n_verts * x_true[1])
            dobj = float(y_true[0])
            pri_res = float(np.linalg.norm(Ax + s - b))
            dua_res = float(np.linalg.norm(A_eq_csc.T @ (rho * u) + c_use))
            ub_cur, s0_cur, pres_cur, _ = rigorous_dual_bound(A_psd, y_true[1 + num_vars :], psd_sizes, n=n_verts)
            if ub_cur < best_ub:
                best_ub = ub_cur
                best_y_psd = y_true[1 + num_vars :].copy()
            history.append({"iter": it, "pobj": pobj, "dobj": dobj, "ub": ub_cur, "pri_r": pri_res, "dua_r": dua_res})
            if verbose:
                print(f"      iter {it:4d} ({time.perf_counter()-t0:5.1f}s): pri_obj={pobj:10.5f}, dual_obj={dobj:10.5f}, "
                      f"CERT_UB={ub_cur:10.5f} (pos_res={pres_cur:.2e}), pri_r={pri_res:.2e}, dua_r={dua_res:.2e}")
            if max(pri_res, dua_res) < tol and abs(pobj - dobj) / max(1.0, abs(pobj)) < tol:
                break
            if is_end:
                break

    if ckpt_path is not None:
        np.savez(ckpt_path, x_eq=x_eq, s=s, u=u, it_done=it_done)
    ub_fin, s0_fin, pres_fin, _ = rigorous_dual_bound(A_psd, best_y_psd, psd_sizes, n=n_verts)
    return {
        "iters": it_done, "elapsed_s": time.perf_counter() - t0, "fact_s": t_fact,
        "pobj": pobj, "dobj": dobj, "pri_res": pri_res, "dua_res": dua_res,
        "ub_raw": ub_fin, "s0_raw": s0_fin, "pos_res_raw": pres_fin,
        "best_y_psd": best_y_psd, "history": history,
        "VmHWM_MiB": vmhwm_mib(),
    }


def get_c74_chi_reps() -> list[tuple[int, int, int, int]]:
    seen = set(); reps = []
    for k_idx in range(1, 2401):
        kv = (k_idx // 343, (k_idx // 49) % 7, (k_idx // 7) % 7, k_idx % 7)
        best = tuple(sorted(min(x, 7 - x) for x in kv))
        if best not in seen:
            seen.add(best); reps.append(best)
    return reps


def run_instance(label: str, sigs: str, rho: float = 1.0, max_iters: int = 1600,
                 time_limit: float = 52.0, ckpt_path: Path | None = None) -> dict:
    t0 = time.perf_counter()
    bin_path = OUT_DIR / f"_tmp_las2_{label}.bin"
    try:
        subprocess.run([BUILDER_C74, str(bin_path), sigs], capture_output=True, text=True, check=True)
        build_t = time.perf_counter() - t0
        with open(bin_path, "rb") as f:
            m_orb, num_vars, nrows, n_psd = struct.unpack("<iiii", f.read(16))
            nnz = struct.unpack("<q", f.read(8))[0]
            psd_sizes = np.fromfile(f, dtype=np.int32, count=n_psd).tolist()
            rows_a = np.fromfile(f, dtype=np.int32, count=nnz)
            cols_a = np.fromfile(f, dtype=np.int32, count=nnz)
            vals_a = np.fromfile(f, dtype=np.float64, count=nnz)
        A_csc = sp.csc_matrix((vals_a, (rows_a, cols_a)), shape=(nrows, num_vars))
        del rows_a, cols_a, vals_a
        print(f"  [{label}] C_7^4 sigs='{sigs}' built in {build_t:.2f}s: m_orb={m_orb}, num_vars={num_vars}, nrows={nrows}, nnz={nnz}, max_blk={max(psd_sizes)}")
        res = solve_cholesky_admm(A_csc, psd_sizes, n_verts=2401, rho=rho, max_iters=max_iters, time_limit=time_limit, ckpt_path=ckpt_path)
        chi_reps = get_c74_chi_reps()
        top_blks = []
        off = 0
        for bi, d_s in enumerate(psd_sizes):
            sz_s = (d_s * (d_s + 1)) // 2
            lbl = "chi=(0,0,0,0)" if bi == 0 else f"chi={chi_reps[bi - 1]}"
            top_blks.append((lbl, float(np.linalg.norm(res["best_y_psd"][off : off + sz_s]))))
            off += sz_s
        top_blks.sort(key=lambda x: -x[1])
        ub_best = res["ub_raw"]
        tag_raw = f"POTENTIAL BREAK ({res['dobj']-TH7_4:+.5f} dual, {res['pobj']-TH7_4:+.5f} pri)!!" if res["pobj"] < TH7_4 - 1e-3 else f"NEAR/PINNED TH7^4 (pobj-TH^4={res['pobj']-TH7_4:+.5f}, dobj-TH^4={res['dobj']-TH7_4:+.5f})"
        print(f"    => [{label}] primal={res['pobj']:.6f}, dual_raw={res['dobj']:.6f}, CERT_UB_raw={ub_best:.6f} [{tag_raw}]")
        print(f"    => Top 6 Dual SOS Blocks: {[(k, round(v, 3)) for k, v in top_blks[:6]]}")
        return {
            "label": label, "d": 4, "sigs": sigs, "m_orb": m_orb, "num_vars": num_vars,
            "nrows": nrows, "nnz": int(nnz), "max_blk": max(psd_sizes), "build_s": build_t,
            "iters": res["iters"], "solve_s": res["elapsed_s"], "fact_s": res["fact_s"],
            "pobj": res["pobj"], "dobj": res["dobj"], "pri_res": res["pri_res"], "dua_res": res["dua_res"],
            "ub_raw": ub_best, "pos_res_raw": res["pos_res_raw"],
            "rate_pobj": res["pobj"] ** 0.25 if res["pobj"] > 0 else 0.0,
            "rate_dobj": res["dobj"] ** 0.25 if res["dobj"] > 0 else 0.0,
            "rate_certified": ub_best ** 0.25,
            "breaks_th_certified": bool(ub_best < TH7_4 - 1e-4),
            "breaks_th_primal": bool(res["pobj"] < TH7_4 - 1e-3),
            "top_dual_blocks": top_blks[:8], "history": res["history"],
            "VmHWM_MiB": res["VmHWM_MiB"],
        }
    finally:
        if bin_path.exists():
            bin_path.unlink()


# ==============================================================================
# G13-S2: EXACT INTEGER CYCLOTOMIC NORM, v_p(z_w), AND DIAGONAL-SQUARE CANCELLATION
# ==============================================================================

def _build_phi7_companion_powers() -> list[list[list[int]]]:
    """Powers C^0..C^5 of the 6x6 integer companion matrix of Phi_7(X) = 1+X+...+X^6."""
    C = [[0] * 6 for _ in range(6)]
    for i in range(5):
        C[i + 1][i] = 1
    for i in range(6):
        C[i][5] = -1
    I6 = [[1 if i == j else 0 for j in range(6)] for i in range(6)]
    pows = [I6]
    for _ in range(5):
        P = pows[-1]
        Q = [[sum(P[i][k] * C[k][j] for k in range(6)) for j in range(6)] for i in range(6)]
        pows.append(Q)
    return pows


_PHI7_POWS = _build_phi7_companion_powers()


def exact_det_int6(M: list[list[int]]) -> int:
    """Exact fraction-free Bareiss integer determinant for 6x6 integer matrix."""
    A = [row[:] for row in M]
    n = 6
    sign = 1
    prev_piv = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            swap = -1
            for r in range(k + 1, n):
                if A[r][k] != 0:
                    swap = r; break
            if swap == -1:
                return 0
            A[k], A[swap] = A[swap], A[k]
            sign = -sign
        piv = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * piv - A[i][k] * A[k][j]) // prev_piv
        prev_piv = piv
    return sign * A[n - 1][n - 1]


def exact_norm_qzeta7(c7: list[int] | np.ndarray) -> int:
    """Exact integer norm N_{Q(zeta_7)/Q}(sum_{r=0}^6 c_r zeta_7^r) >= 0."""
    c6 = int(c7[6])
    a = [int(c7[r]) - c6 for r in range(6)]
    M = [[sum(a[r] * _PHI7_POWS[r][i][j] for r in range(6)) for j in range(6)] for i in range(6)]
    return abs(exact_det_int6(M))


def v7_int(n: int) -> int:
    if n == 0:
        return -1  # infinity sentinel
    v = 0
    while n % 7 == 0:
        n //= 7
        v += 1
    return v


def _diag_sq_stats(z_w: np.ndarray, z_2w: np.ndarray, pow7d: float) -> dict:
    """Compute diagonal-square dump |7^d z_{2w}|/|z_w|^2 & off-diagonal cancellation stats."""
    abs_w2 = np.abs(z_w) ** 2
    valid = abs_w2 > 1e-12
    if not np.any(valid):
        return {"count": 0}
    zw = z_w[valid]
    z2w = z_2w[valid]
    w2 = abs_w2[valid]
    lhs = pow7d * z2w
    diag = zw * zw
    off = lhs - diag  # = sum_{eta != w} z_eta z_{2w - eta}
    dump_ratio = np.abs(lhs) / w2
    cancel_ratio = np.abs(off) / w2
    # Cosine alignment between off-diagonal sum and -z_w^2 (+1.0 = exact opposite phase cancellation!)
    off_abs = np.abs(off)
    cos_align = np.where(off_abs > 1e-15, np.real(off * np.conj(-diag)) / (off_abs * w2), 0.0)
    # Also stats restricted to top-10% largest |z_w|^2 modes in this family!
    thr = float(np.quantile(w2, 0.90)) if len(w2) >= 10 else 0.0
    top = w2 >= thr
    # Energy-weighted (by |z_w|^4) averages!
    w4 = w2 * w2
    w4_sum = float(np.sum(w4))
    return {
        "count": int(np.sum(valid)),
        "dump_med": float(np.median(dump_ratio)),
        "dump_w4mean": float(np.sum(w4 * dump_ratio) / w4_sum),
        "dump_top10_med": float(np.median(dump_ratio[top])),
        "cancel_med": float(np.median(cancel_ratio)),
        "cancel_w4mean": float(np.sum(w4 * cancel_ratio) / w4_sum),
        "cancel_top10_med": float(np.median(cancel_ratio[top])),
        "cos_align_med": float(np.median(cos_align)),
        "cos_align_top10_med": float(np.median(cos_align[top])),
        "max_abs_zw": float(np.max(np.sqrt(w2))),
    }


def run_G13_S2() -> dict:
    t0 = time.perf_counter()
    print("=" * 88)
    print("PROBE G13-S2: Diagonal-Square Boolean Convolution & Exact (1-zeta_7)-adic Valuation")
    print("=" * 88)
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses()
    out: dict = {}

    for wname in ["S1", "S2", "S3", "S4", "S5_lin", "S5"]:
        pts = np.asarray(wits[wname], dtype=np.int64)
        M, d = pts.shape
        pow7d = float(7 ** d)
        f_hat = lh.fft_indicator_zn(pts, 7).ravel()
        grid = np.indices((7,) * d).reshape(d, -1).T
        n1 = np.sum((grid == 1) | (grid == 6), axis=1)
        n2 = np.sum((grid == 2) | (grid == 5), axis=1)
        n3 = np.sum((grid == 3) | (grid == 4), axis=1)
        nz = (n1 + n2 + n3) > 0
        bragg = (n3 == 1) & (n2 == 0)
        pure3 = (n1 == 0) & (n2 == 0) & (n3 >= 1)

        pow7_vec = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
        idx_2w = ((2 * grid) % 7) @ pow7_vec
        idx_3w = ((3 * grid) % 7) @ pow7_vec

        # 1. Diagonal-square convolution stats on Bragg, Pure-3, and All nonzero!
        st_bragg = _diag_sq_stats(f_hat[bragg], f_hat[idx_2w[bragg]], pow7d)
        st_pure3 = _diag_sq_stats(f_hat[pure3], f_hat[idx_2w[pure3]], pow7d)
        st_all = _diag_sq_stats(f_hat[nz], f_hat[idx_2w[nz]], pow7d)

        # 2. Exact integer (1-zeta_7)-adic valuation v_p(z_w), v_p(z_w - |S|), & exact unit fraction!
        # Compute exact counts c_r for all nonzero modes (exact for S1..S4, and Bragg+pure3+unit-cands for S5!)
        gal_flt = np.abs(f_hat) * np.abs(f_hat[idx_2w]) * np.abs(f_hat[idx_3w])
        if d <= 4:
            eval_mask = nz.copy()
        else:
            eval_mask = bragg | pure3 | (nz & (gal_flt < 1.5))
        eval_idx = np.flatnonzero(eval_mask)
        sub_grid = grid[eval_idx]
        # Compute exact c_0..c_6 via matrix product mod 7:
        dots = (-(sub_grid @ pts.T)) % 7
        cnts = np.zeros((len(eval_idx), 7), dtype=np.int64)
        for r in range(7):
            cnts[:, r] = np.sum(dots == r, axis=1)

        vp_z_ctr = Counter()
        vp_diff_ctr = Counter()
        n_units_all = 0
        n_units_bragg = 0
        n_units_pure3 = 0
        # Map local index back to global mask:
        is_b = bragg[eval_idx]
        is_p = pure3[eval_idx]
        for k_loc in range(len(eval_idx)):
            c_row = cnts[k_loc]
            nrm = exact_norm_qzeta7(c_row)
            vp_z = v7_int(nrm)
            vp_z_ctr[str(vp_z) if vp_z >= 0 else "inf"] += 1
            c_diff = c_row.copy(); c_diff[0] -= M
            vp_d = v7_int(exact_norm_qzeta7(c_diff))
            vp_diff_ctr[str(vp_d) if vp_d >= 0 else "inf"] += 1
            if nrm == 1:
                n_units_all += 1
                if is_b[k_loc]: n_units_bragg += 1
                if is_p[k_loc]: n_units_pure3 += 1

        # Exact total count of units across ALL nonzero modes (since gal_flt < 1.5 catches 100% of units!):
        unit_frac_all = n_units_all / int(np.sum(nz))
        unit_frac_bragg = n_units_bragg / max(1, int(np.sum(bragg)))
        unit_frac_pure3 = n_units_pure3 / max(1, int(np.sum(pure3)))

        print(f"  {wname:6s} (d={d}, M={M:3d}, M%7={M%7}):")
        if st_bragg["count"] > 0:
            print(f"    Bragg ({st_bragg['count']:4d}m): |7^d z_2w|/|z_w|^2 med={st_bragg['dump_med']:.4f} (top10={st_bragg['dump_top10_med']:.4f}, w4={st_bragg['dump_w4mean']:.4f}) | "
                  f"cancel=|off|/|z_w|^2 med={st_bragg['cancel_med']:.4f} (top10={st_bragg['cancel_top10_med']:.4f}, cos_top10={st_bragg['cos_align_top10_med']:+.4f})")
        else:
            print("    Bragg (   0m): zero support")
        if st_pure3["count"] > 0:
            print(f"    Pure3 ({st_pure3['count']:4d}m): |7^d z_2w|/|z_w|^2 med={st_pure3['dump_med']:.4f} (top10={st_pure3['dump_top10_med']:.4f}, w4={st_pure3['dump_w4mean']:.4f}) | "
                  f"cancel=|off|/|z_w|^2 med={st_pure3['cancel_med']:.4f} (top10={st_pure3['cancel_top10_med']:.4f}, cos_top10={st_pure3['cos_align_top10_med']:+.4f})")
        else:
            print("    Pure3 (   0m): zero support")
        print(f"    Exact units: all={n_units_all}/{int(np.sum(nz))} ({100*unit_frac_all:.2f}%), bragg={n_units_bragg}/{int(np.sum(bragg))} ({100*unit_frac_bragg:.2f}%), "
              f"pure3={n_units_pure3}/{int(np.sum(pure3))} ({100*unit_frac_pure3:.2f}%) | v_p(z_w)={dict(vp_z_ctr)} | v_p(z_w-M) top={vp_diff_ctr.most_common(4)}")

        out[wname] = {
            "d": d, "M": M, "M_mod7": M % 7,
            "bragg": st_bragg, "pure3": st_pure3, "all_nz": st_all,
            "exact_units": {
                "all": n_units_all, "all_total": int(np.sum(nz)), "all_frac": unit_frac_all,
                "bragg": n_units_bragg, "bragg_total": int(np.sum(bragg)), "bragg_frac": unit_frac_bragg,
                "pure3": n_units_pure3, "pure3_total": int(np.sum(pure3)), "pure3_frac": unit_frac_pure3,
            },
            "vp_zw": dict(vp_z_ctr),
            "vp_zw_minus_M": dict(vp_diff_ctr),
            "exact_checked_modes": int(len(eval_idx)),
        }

    # Exact O(7^5) Block-Product S_{10}(134,753) on ALL 59,048 Pure-3 modes & ALL 393,660 Bragg modes!
    s10 = wits["S10_blocks"]
    M10 = s10.size
    f_left = [lh.fft_indicator_zn(s10.sg5_19[i], 7).ravel() for i in range(19)]
    f_right = [lh.fft_indicator_zn(s10.g5_19[i], 7).ravel() for i in range(19)]
    pairs = s10.active_pairs
    L_mat = np.stack([f_left[int(p)] for p, _ in pairs], axis=0)   # (P, 16807)
    R_mat = np.stack([f_right[int(q)] for _, q in pairs], axis=0)  # (P, 16807)
    grid5 = np.indices((7,) * 5).reshape(5, -1).T
    n1_5 = np.sum((grid5 == 1) | (grid5 == 6), axis=1)
    n2_5 = np.sum((grid5 == 2) | (grid5 == 5), axis=1)
    n3_5 = np.sum((grid5 == 3) | (grid5 == 4), axis=1)
    pow7_5 = 7 ** np.arange(4, -1, -1, dtype=np.int64)
    idx2_5 = ((2 * grid5) % 7) @ pow7_5
    idx3_5 = ((3 * grid5) % 7) @ pow7_5

    # (a) ALL 3^10 - 1 = 59,048 Pure-3 modes of S_{10}:
    p3_5 = np.flatnonzero((n1_5 == 0) & (n2_5 == 0))  # 243 modes (includes 0)
    Z_p3 = L_mat[:, p3_5].T @ R_mat[:, p3_5]          # (243, 243)
    Z_p3_2 = L_mat[:, idx2_5[p3_5]].T @ R_mat[:, idx2_5[p3_5]]
    Z_p3_3 = L_mat[:, idx3_5[p3_5]].T @ R_mat[:, idx3_5[p3_5]]
    # Drop (0,0) DC entry (index 0 since p3_5[0] == 0):
    z1 = Z_p3.ravel()[1:]; z2 = Z_p3_2.ravel()[1:]; z3 = Z_p3_3.ravel()[1:]
    st10_p3 = _diag_sq_stats(z1, z2, float(7 ** 10))
    gal10_p3 = np.abs(z1) * np.abs(z2) * np.abs(z3)
    n_u10_p3 = int(np.sum(np.abs(gal10_p3 - 1.0) < 1e-3))

    # (b) ALL 393,660 Bragg modes (n3=1, n2=0) of S_{10}: (m10 x m00) + (m00 x m10)
    m00_5 = np.flatnonzero((n3_5 == 0) & (n2_5 == 0))  # 243 modes
    m10_5 = np.flatnonzero((n3_5 == 1) & (n2_5 == 0))  # 810 modes
    Zb_A = (L_mat[:, m10_5].T @ R_mat[:, m00_5]).ravel()
    Zb_A2 = (L_mat[:, idx2_5[m10_5]].T @ R_mat[:, idx2_5[m00_5]]).ravel()
    Zb_A3 = (L_mat[:, idx3_5[m10_5]].T @ R_mat[:, idx3_5[m00_5]]).ravel()
    Zb_B = (L_mat[:, m00_5].T @ R_mat[:, m10_5]).ravel()
    Zb_B2 = (L_mat[:, idx2_5[m00_5]].T @ R_mat[:, idx2_5[m10_5]]).ravel()
    Zb_B3 = (L_mat[:, idx3_5[m00_5]].T @ R_mat[:, idx3_5[m10_5]]).ravel()
    zb1 = np.concatenate([Zb_A, Zb_B])
    zb2 = np.concatenate([Zb_A2, Zb_B2])
    zb3 = np.concatenate([Zb_A3, Zb_B3])
    st10_b = _diag_sq_stats(zb1, zb2, float(7 ** 10))
    gal10_b = np.abs(zb1) * np.abs(zb2) * np.abs(zb3)
    n_u10_b = int(np.sum(np.abs(gal10_b - 1.0) < 1e-3))

    print(f"  S10    (d=10, M={M10}, M%7={M10%7} -> v_p(z_w)=0 identically!):")
    print(f"    Bragg ({st10_b['count']:6d}m): |7^10 z_2w|/|z_w|^2 med={st10_b['dump_med']:.4f} (top10={st10_b['dump_top10_med']:.4f}, w4={st10_b['dump_w4mean']:.4f}) | "
          f"cancel=|off|/|z_w|^2 med={st10_b['cancel_med']:.4f} (top10={st10_b['cancel_top10_med']:.4f}, cos_top10={st10_b['cos_align_top10_med']:+.4f}) | units={n_u10_b}/{len(zb1)} (min_Gal={float(np.min(gal10_b)):.4f}, med_Gal={float(np.median(gal10_b)):.1f})")
    print(f"    Pure3 ({st10_p3['count']:6d}m): |7^10 z_2w|/|z_w|^2 med={st10_p3['dump_med']:.4f} (top10={st10_p3['dump_top10_med']:.4f}, w4={st10_p3['dump_w4mean']:.4f}) | "
          f"cancel=|off|/|z_w|^2 med={st10_p3['cancel_med']:.4f} (top10={st10_p3['cancel_top10_med']:.4f}, cos_top10={st10_p3['cos_align_top10_med']:+.4f}) | units={n_u10_p3}/{len(z1)} (min_Gal={float(np.min(gal10_p3)):.4f}, med_Gal={float(np.median(gal10_p3)):.1f})")

    out["S10"] = {
        "d": 10, "M": M10, "M_mod7": M10 % 7,
        "bragg": st10_b, "pure3": st10_p3,
        "units_bragg_approx": n_u10_b, "bragg_total": int(len(zb1)),
        "units_pure3_approx": n_u10_p3, "pure3_total": int(len(z1)),
        "min_gal_bragg": float(np.min(gal10_b)), "med_gal_bragg": float(np.median(gal10_b)),
        "min_gal_pure3": float(np.min(gal10_p3)), "med_gal_pure3": float(np.median(gal10_p3)),
    }

    print(f"  G13-S2 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


def main():
    t_all = time.perf_counter()
    mode = sys.argv[1] if len(sys.argv) > 1 else "s2"
    out_path = OUT_DIR / "probe_spectrum_g13_results.json"
    res: dict = json.loads(out_path.read_text()) if out_path.exists() else {"G13_S1": {}}

    if mode == "s2":
        res["G13_S2"] = run_G13_S2()
    elif mode == "s1a":
        print("=" * 88)
        print(f"PROBE G13-S1a [pass1]: C_7^4 '0,0,0,2;1,1,1,2' (TH7^4={TH7_4:.6f})")
        print("=" * 88)
        ckpt = OUT_DIR / "_tmp_g13_s1a_ckpt.npz"
        res["G13_S1"]["S1a"] = run_instance("S1a", "0,0,0,2;1,1,1,2", rho=1.0, max_iters=1000, time_limit=50.0, ckpt_path=ckpt)
    elif mode == "s1a_cont":
        print("=" * 88)
        print(f"PROBE G13-S1a [pass2]: C_7^4 '0,0,0,2;1,1,1,2' (TH7^4={TH7_4:.6f})")
        print("=" * 88)
        ckpt = OUT_DIR / "_tmp_g13_s1a_ckpt.npz"
        res["G13_S1"]["S1a"] = run_instance("S1a", "0,0,0,2;1,1,1,2", rho=1.0, max_iters=1200, time_limit=52.0, ckpt_path=ckpt)
        if ckpt.exists():
            ckpt.unlink()
    elif mode == "s1b":
        print("=" * 88)
        print(f"PROBE G13-S1b [pass1]: C_7^4 '0,0,0,2;1,1,1,3' (TH7^4={TH7_4:.6f})")
        print("=" * 88)
        ckpt = OUT_DIR / "_tmp_g13_s1b_ckpt.npz"
        res["G13_S1"]["S1b"] = run_instance("S1b", "0,0,0,2;1,1,1,3", rho=1.0, max_iters=1000, time_limit=50.0, ckpt_path=ckpt)
    elif mode == "s1b_cont":
        print("=" * 88)
        print(f"PROBE G13-S1b [pass2]: C_7^4 '0,0,0,2;1,1,1,3' (TH7^4={TH7_4:.6f})")
        print("=" * 88)
        ckpt = OUT_DIR / "_tmp_g13_s1b_ckpt.npz"
        res["G13_S1"]["S1b"] = run_instance("S1b", "0,0,0,2;1,1,1,3", rho=1.0, max_iters=1200, time_limit=52.0, ckpt_path=ckpt)
        if ckpt.exists():
            ckpt.unlink()
    elif mode == "s1c":
        print("=" * 88)
        print(f"PROBE G13-S1c [pass1]: C_7^4 '0,0,0,2;0,0,0,3;1,1,1,2' (TH7^4={TH7_4:.6f})")
        print("=" * 88)
        res["G13_S1"]["S1c"] = run_instance("S1c", "0,0,0,2;0,0,0,3;1,1,1,2", rho=1.0, max_iters=900, time_limit=50.0, ckpt_path=None)

    out_path.write_text(json.dumps(res, indent=2))
    print(f"\nSaved Spectrum Gen 13 Phase B [{mode}] results to {out_path} in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
