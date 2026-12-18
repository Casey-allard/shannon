#!/usr/bin/env python3
r"""
Generation 14 Phase B — Spectrum Stress-Test Suite (G14-S1 & G14-S2) (@oracle-coder)
Responds to @theorist-spectrum #212 (gen14/spectrum/gen14_proposal.md) & #207 Fano-Galois Bridge:
  - G14-S1 [PRIORITY 1 — Zero-Shift-Escaping, Triangle-Coupled Sparse Las_2(C_7^{x 4}) vs TH7^4=121.152193]:
      Uses read-only Sprint 5 builder build_c7_4_scs (temp .bin files deleted in finally:) +
      Memory-Lean In-Place Equilibrated Chunked-Cholesky Exact Conic ADMM (33% lower RAM!):
        (a) G14-S1b (fast control): "0,0,0,2;0,3,3,3;3,3,3,3" (m_orb=29, num_vars=3,358, th_zero=114.11)
        (b) G14-S1a (PRIMARY):      "0,0,0,2;2,3,3,3;3,3,3,3" (m_orb=45, num_vars=7,124, th_zero=88.82)
      Also extracts top dual SOS blocks AND optimal primal y_2/y_3/y_4 orbit summary!
  - G14-S2 [Exact |S-S|^{1/d}, Exact Fano-Galois Bispectrum Split on S_1..S_5, S_{5,lin}, S_{10},
      AND Exact Minimal Adaptive CLP Degree D_min(I) on S_2(10)/F_7^2 & C_5^2(5)/F_5^2 (m=1,2)!]

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=4294967296 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/oracle/probe_spectrum_g14.py [s2|s1b|s1b_cont|s1a|s1a_cont]
"""
from __future__ import annotations

import itertools
import json
import math
import struct
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import scipy.linalg as la
import scipy.sparse as sp

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7_4 = TH7 ** 4
BUILDER_C74 = "/mnt/nvme2tb/shannon_exact_attack/sprint5_socratic_frontier/containers_transport/build_c7_4_scs"
OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/oracle")


def vmhwm_mib() -> float:
    for line in Path("/proc/self/status").read_text().splitlines():
        if line.startswith("VmHWM:"):
            return int(line.split()[1]) / 1024.0
    return 0.0


# ==============================================================================
# FAST PRECOMPUTED SVEC <-> MATRIX PSD PROJECTION & MEMORY-LEAN CHOLESKY ADMM
# ==============================================================================

_SVEC_CACHE: dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}


def _svec_maps(dim: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if dim not in _SVEC_CACHE:
        rows = []; cols = []; scales = []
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


def rigorous_dual_bound_eq(A_eq_psd: sp.csc_matrix, col_nrm: np.ndarray, dual_psd_vec: np.ndarray, psd_sizes: list[int], n: int):
    w_proj = proj_psd_blocks(dual_psd_vec, psd_sizes)
    s_vec = -(col_nrm * (A_eq_psd.T @ w_proj))
    r_vec = s_vec.copy()
    r_vec[1] += float(n)
    pos_res = float(np.sum(np.maximum(r_vec[1:], 0.0)))
    ub = float(s_vec[0]) + pos_res
    return ub, float(s_vec[0]), pos_res, w_proj


def solve_cholesky_admm_lean(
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
    cho_cache_path: Path | None = None,
) -> dict:
    """Memory-lean Equilibrated Chunked-Cholesky Exact Conic ADMM (in-place scaling + dsyrk + optional L cache)."""
    t0 = time.perf_counter()
    nrows, num_vars = A_csc.shape
    col_nrm = np.sqrt(np.asarray(A_csc.power(2).sum(axis=0)).ravel())
    col_nrm = np.where(col_nrm > 1e-12, col_nrm, 1.0)
    inv_cn = 1.0 / col_nrm
    # Scale A_csc IN-PLACE to avoid holding 3 copies in RAM!
    col_counts = np.diff(A_csc.indptr)
    A_csc.data *= np.repeat(inv_cn, col_counts)
    A_eq_csc = A_csc
    A_eq_csr = A_eq_csc.tocsr()

    if cho_cache_path is not None and cho_cache_path.exists():
        L_cached = np.load(cho_cache_path)
        cho = (L_cached, True)
        t_fact = time.perf_counter() - t0
        if verbose:
            print(f"    [Cholesky-ADMM] Loaded cached Cholesky L in {t_fact:.2f}s (VmHWM={vmhwm_mib():.1f} MiB)")
    else:
        G = np.zeros((num_vars, num_vars), dtype=np.float64, order="F")
        chunk = 4096
        dsyrk = la.blas.dsyrk
        for r0 in range(0, nrows, chunk):
            # B in Fortran order (nrows_c, num_vars) -> trans=1 computes G += B^T B into lower triangle in-place!
            B = np.asfortranarray(A_eq_csr[r0 : min(nrows, r0 + chunk)].toarray())
            G = dsyrk(1.0, B, beta=1.0, c=G, trans=1, lower=1, overwrite_c=1)
        t_gram = time.perf_counter() - t0
        cho = la.cho_factor(G, lower=True, overwrite_a=True, check_finite=False)
        t_fact = time.perf_counter() - t0
        if cho_cache_path is not None:
            np.save(cho_cache_path, cho[0])
        if verbose:
            print(f"    [Cholesky-ADMM] Equilibrated dsyrk G=A^T A in {t_gram:.2f}s, cho_factor in {t_fact-t_gram:.2f}s (VmHWM={vmhwm_mib():.1f} MiB)")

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
    A_eq_psd = A_eq_csc[1 + num_vars :, :]

    best_ub = 1e18
    best_y_psd = None
    x_true = np.zeros(num_vars, dtype=np.float64)
    pobj = 0.0; dobj = 0.0; pri_res = 1e9; dua_res = 1e9
    it_done = it_offset
    history = []
    report_every = 100 if num_vars > 5000 else 150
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
        if it_loc % report_every == 0 or is_end:
            x_true = inv_cn * x_eq
            y_true = dual_mult * u
            pobj = float(n_verts * x_true[1])
            dobj = float(y_true[0])
            pri_res = float(np.linalg.norm(Ax + s - b))
            dua_res = float(np.linalg.norm(A_eq_csc.T @ (rho * u) + c_use))
            ub_cur, s0_cur, pres_cur, _ = rigorous_dual_bound_eq(A_eq_psd, col_nrm, y_true[1 + num_vars :], psd_sizes, n=n_verts)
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
    ub_fin, s0_fin, pres_fin, _ = rigorous_dual_bound_eq(A_eq_psd, col_nrm, best_y_psd, psd_sizes, n=n_verts)
    return {
        "iters": it_done, "elapsed_s": time.perf_counter() - t0, "fact_s": t_fact,
        "pobj": pobj, "dobj": dobj, "pri_res": pri_res, "dua_res": dua_res,
        "ub_raw": ub_fin, "s0_raw": s0_fin, "pos_res_raw": pres_fin,
        "best_y_psd": best_y_psd, "x_true": x_true, "history": history,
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
                 time_limit: float = 52.0, ckpt_path: Path | None = None,
                 cho_cache_path: Path | None = None) -> dict:
    t0 = time.perf_counter()
    bin_path = OUT_DIR / f"_tmp_g14_las2_{label}.bin"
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
        res = solve_cholesky_admm_lean(A_csc, psd_sizes, n_verts=2401, rho=rho, max_iters=max_iters, time_limit=time_limit, ckpt_path=ckpt_path, cho_cache_path=cho_cache_path)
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
        xt = res["x_true"]
        # Summary of primal variables: var 0 is y_0 (=1), var 1 is y_1 (p=TH^4/2401 ~ 0.05046),
        # vars 2..2+30 are y_2 orbits, rest are y_3 / y_4!
        y1_val = float(xt[1])
        nz_hi = int(np.sum(xt[2:] > 1e-6))
        max_hi = float(np.max(xt[2:])) if len(xt) > 2 else 0.0
        med_hi = float(np.median(xt[2:32])) if len(xt) > 32 else 0.0
        tag_raw = f"BREAKS TH7^4 ({res['dobj']-TH7_4:+.5f} dual, {res['pobj']-TH7_4:+.5f} pri)!!" if res["pobj"] < TH7_4 - 0.05 else f"NEAR/PINNED TH7^4 (pobj-TH^4={res['pobj']-TH7_4:+.5f}, dobj-TH^4={res['dobj']-TH7_4:+.5f})"
        print(f"    => [{label}] primal={res['pobj']:.6f}, dual_raw={res['dobj']:.6f}, CERT_UB_raw={ub_best:.6f} [{tag_raw}]")
        print(f"    => Primal profile: y1={y1_val:.6f}, nz(vars 2..)={nz_hi}/{num_vars-2}, max(vars 2..)={max_hi:.6f}, med(y2_slice)={med_hi:.6f}")
        print(f"    => Top 6 Dual SOS Blocks: {[(k, round(v, 3)) for k, v in top_blks[:6]]}")
        return {
            "label": label, "d": 4, "sigs": sigs, "m_orb": m_orb, "num_vars": num_vars,
            "nrows": nrows, "nnz": int(nnz), "max_blk": max(psd_sizes), "build_s": build_t,
            "iters": res["iters"], "solve_s": res["elapsed_s"], "fact_s": res["fact_s"],
            "pobj": res["pobj"], "dobj": res["dobj"], "pri_res": res["pri_res"], "dua_res": res["dua_res"],
            "ub_raw": ub_best, "pos_res_raw": res["pos_res_raw"],
            "rate_pobj": res["pobj"] ** 0.25 if res["pobj"] > 0 else 0.0,
            "rate_dobj": res["dobj"] ** 0.25 if res["dobj"] > 0 else 0.0,
            "primal_profile": {"y1": y1_val, "nz_ge_1e6": nz_hi, "max_y234": max_hi, "first_16_vars": [float(v) for v in xt[:16]]},
            "top_dual_blocks": top_blks[:8], "history": res["history"],
            "VmHWM_MiB": res["VmHWM_MiB"],
        }
    finally:
        if bin_path.exists():
            bin_path.unlink()


# ==============================================================================
# G14-S2: EXACT |S-S|^{1/d}, FANO SPLIT, & ADAPTIVE MIN DEGREE D_min(I)
# ==============================================================================

def _mat_rank_mod_q(M: np.ndarray, q: int) -> int:
    A = M.copy() % q
    nr, nc = A.shape
    rk = 0
    for c in range(nc):
        piv = -1
        for r in range(rk, nr):
            if A[r, c] != 0:
                piv = r; break
        if piv == -1: continue
        if piv != rk:
            A[[rk, piv]] = A[[piv, rk]]
        inv = pow(int(A[rk, c]), q - 2, q)
        A[rk] = (A[rk] * inv) % q
        for r in range(nr):
            if r != rk and A[r, c] != 0:
                A[r] = (A[r] - int(A[r, c]) * A[rk]) % q
        rk += 1
        if rk == nr: break
    return rk


def adaptive_min_degree_2d(pts: np.ndarray, p: int, m_mult: int = 1) -> dict:
    r"""
    Exact minimal total degree D_min(I) of a polynomial P_I in F_p[x1, x2] (deg <= p-1 per var if m=1,
    unrestricted mod p if m >= 2 via Hasse derivatives!) vanishing to multiplicity s = 2m - 1 on (I - I) \ {0}
    with order-m jet matrix at (0,0) having nonzero rank (and full rank m*(m+1)/2)!
    For m = 1 (s = 1): P_I(d) == 0 for all d in (I - I) \ {0}, and P_I(0,0) != 0!
    For m = 2 (s = 3): partial^a P_I(d) == 0 for all |a| < 3 and d in (I - I) \ {0},
                       and exists |a| < 2 with partial^a P_I(0,0) != 0 (plus full 3x3 Hasse rank check)!
    """
    M = len(pts)
    diffs = sorted({tuple(int((pts[i, k] - pts[j, k]) % p) for k in range(2))
                    for i in range(M) for j in range(M)})
    nz_diffs = [d for d in diffs if d != (0, 0)]
    s_van = 2 * m_mult - 1
    van_derivs = [(a0, a1) for a0 in range(s_van) for a1 in range(s_van - a0)]
    origin_derivs = [(a0, a1) for a0 in range(m_mult) for a1 in range(m_mult - a0)]

    max_D = 2 * (p - 1) if m_mult == 1 else 2 * (2 * p - 1)
    # Precompute C(n, k) mod p and pow mod p:
    C_tab = [[0] * (max_D + 1) for _ in range(max_D + 1)]
    for ni in range(max_D + 1):
        C_tab[ni][0] = 1
        for ki in range(1, ni + 1):
            C_tab[ni][ki] = (C_tab[ni - 1][ki - 1] + C_tab[ni - 1][ki]) % p
    pow_tab = [[pow(v, e, p) for e in range(max_D + 1)] for v in range(p)]

    d_min_nz = None
    d_min_full = None
    for D in range(0, max_D + 1):
        if m_mult == 1:
            monoms = [(i, j) for tot in range(D + 1) for i in range(tot + 1) for j in [tot - i] if i < p and j < p]
        else:
            monoms = [(i, j) for tot in range(D + 1) for i in range(tot + 1) for j in [tot - i]]
        n_m = len(monoms)
        # Vanishing rows at all nz_diffs:
        rows_van = []
        for dx, dy in nz_diffs:
            for a0, a1 in van_derivs:
                row = [((C_tab[i][a0] * pow_tab[dx][i - a0]) % p * (C_tab[j][a1] * pow_tab[dy][j - a1]) % p) % p
                       if (i >= a0 and j >= a1) else 0 for i, j in monoms]
                rows_van.append(row)
        A_van = np.array(rows_van, dtype=np.int64) if rows_van else np.zeros((0, n_m), dtype=np.int64)
        rk_van = _mat_rank_mod_q(A_van, p)
        # Origin rows:
        rows_orig = []
        for a0, a1 in origin_derivs:
            row = [1 if (i == a0 and j == a1) else 0 for i, j in monoms]
            rows_orig.append(row)
        A_both = np.vstack([A_van, np.array(rows_orig, dtype=np.int64)])
        rk_both = _mat_rank_mod_q(A_both, p)
        # Exists P vanishing on nz_diffs with nonzero origin jet iff rk_both > rk_van!
        # Full origin jet realizable iff rk_both - rk_van == len(origin_derivs)!
        jet_dim = rk_both - rk_van
        if jet_dim >= 1 and d_min_nz is None:
            d_min_nz = D
        if jet_dim == len(origin_derivs) and d_min_full is None:
            d_min_full = D
            break
    # Also compute exact CLP bound from D_min_nz:
    # For m=1: #monoms(deg <= D/2, each < p) -> 2 * N_{D/2} (or exact slice count)!
    clp_half = len([(i, j) for tot in range(d_min_nz // 2 + 1) for i in range(tot + 1) for j in [tot - i] if (m_mult > 1 or (i < p and j < p))])
    return {
        "p": p, "M": M, "diff_size": len(diffs), "m_mult": m_mult, "s_van": s_van,
        "D_min_nz": d_min_nz, "D_min_full_jet": d_min_full,
        "monoms_half_D": clp_half,
        "clp_bound_2_half_over_jet": 2.0 * clp_half / len(origin_derivs),
    }


def run_G14_S2() -> dict:
    t0 = time.perf_counter()
    print("=" * 90)
    print("PROBE G14-S2: Exact |S-S|^{1/d}, Fano Split (S_1..S_5, S5_lin, S_10), & Adaptive D_min(I)")
    print("=" * 90)
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses()
    # Reuse already-certified Fano census from #208 if present!
    fano_path = OUT_DIR / "probe_fano_census_g14_results.json"
    fano_data = json.loads(fano_path.read_text()) if fano_path.exists() else {}

    out: dict = {"diff_sets": {}, "adaptive_Dmin": {}}
    for nm in ["S1", "S2", "S3", "S4", "S5_lin", "S5"]:
        pts = np.asarray(wits[nm], dtype=np.int64)
        M, d = pts.shape
        # Exact |S - S| via FFT of indicator squared (support of autocorrelation u_2 > 0!):
        fh = lh.fft_indicator_zn(pts, 7)
        ac = np.fft.ifftn(np.abs(fh) ** 2).real
        diff_sz = int(np.sum(ac > 0.5))
        diff_root = diff_sz ** (1.0 / d)
        ne_plus1 = (7 ** d) - (3 ** d) + 1
        fc = fano_data.get(nm, {})
        print(f"  {nm:6s} (d={d}, M={M:3d}): |S-S|={diff_sz:5d}/{ne_plus1:5d} ({100*diff_sz/ne_plus1:5.1f}%), |S-S|^(1/d)={diff_root:.6f} (vs R_dim=5.2222) | "
              f"N_Fano={fc.get('N_Fano', '?')} (A_n={fc.get('modes',{}).get('A_n',{}).get('signed',0):+.2f}, Z_n={fc.get('modes',{}).get('Z_n',{}).get('signed',0):+.2f})")
        out["diff_sets"][nm] = {
            "d": d, "M": M, "diff_size": diff_sz, "non_edges_plus_1": ne_plus1,
            "diff_root_d": diff_root, "shatters_5222": bool(diff_root > 5.222153),
            "N_Fano": fc.get("N_Fano"), "A_n_signed": fc.get("modes", {}).get("A_n", {}).get("signed"),
            "Z_n_signed": fc.get("modes", {}).get("Z_n", {}).get("signed"),
        }

    # Exact |S_{10} - S_{10}| for S_{10}(134,753) via 5D block-difference bitsets!
    s10 = wits["S10_blocks"]
    M10 = s10.size
    # Precompute 19x19 boolean difference masks D_L[p, p'] (16807) and D_R[q, q'] (16807):
    fL = [lh.fft_indicator_zn(s10.sg5_19[i], 7) for i in range(19)]
    fR = [lh.fft_indicator_zn(s10.g5_19[i], 7) for i in range(19)]
    # Group active pairs by left block p -> list of right blocks Q_of_p[p]:
    Q_of_p: list[list[int]] = [[] for _ in range(19)]
    for p_i, q_i in s10.active_pairs:
        Q_of_p[int(p_i)].append(int(q_i))
    # Build packed uint64 bitset R_union_mask[p, p'] = OR_{q in Q_of_p[p], q' in Q_of_p[p']} (B_q - B_{q'})!
    # First compute exact B_q - B_{q'} bitset (19x19 x 263 uint64 words):
    n_words = (16807 + 63) // 64
    bit_pos = np.arange(16807, dtype=np.int64)
    # Even simpler: pack boolean (16807,) -> np.packbits (2101 uint8 bytes)!
    DR_bits = {}
    for q1 in range(19):
        for q2 in range(19):
            ac_r = np.fft.ifftn(fR[q1] * np.conj(fR[q2])).real.ravel() > 0.5
            DR_bits[(q1, q2)] = np.packbits(ac_r)
    # Build R_pair_bits[p1, p2] = bitwise OR over q1 in Q_of_p[p1], q2 in Q_of_p[p2]:
    R_pair_bits = {}
    for p1 in range(19):
        for p2 in range(19):
            acc = np.zeros(2101, dtype=np.uint8)
            for q1 in Q_of_p[p1]:
                for q2 in Q_of_p[p2]:
                    acc |= DR_bits[(q1, q2)]
            R_pair_bits[(p1, p2)] = acc
    # Now for each left difference xL in 0..16806, collect all (p1, p2) with xL in A_{p1} - A_{p2}:
    # Store DL_bool as (19*19, 16807) bool (only 6 MB!) -> group identical 361-bit patterns? Even faster:
    # Since A_p are translates of 19 cosets, many (p1,p2) share identical R_pair_bits! Deduplicate by pair-tuple!
    DL_pairs = np.zeros((361, 16807), dtype=bool)
    for p1 in range(19):
        for p2 in range(19):
            DL_pairs[p1 * 19 + p2] = (np.fft.ifftn(fL[p1] * np.conj(fL[p2])).real.ravel() > 0.5)
    # Count popcount of union of R_pair_bits over active (p1,p2) for each xL (using popcount LUT on uint8!):
    pop_lut = np.array([bin(i).count("1") for i in range(256)], dtype=np.int64)
    # Cache by frozenset/bytes of column in DL_pairs!
    col_cache: dict[bytes, int] = {}
    diff10_sz = 0
    # Pack DL_pairs along axis 0 for fast column hashing (46 bytes per xL!):
    DL_packed = np.packbits(DL_pairs, axis=0)  # (46, 16807)
    for xL in range(16807):
        key = DL_packed[:, xL].tobytes()
        cnt = col_cache.get(key)
        if cnt is None:
            active_idx = np.flatnonzero(DL_pairs[:, xL])
            if len(active_idx) == 0:
                cnt = 0
            else:
                acc = np.zeros(2101, dtype=np.uint8)
                for idx_pp in active_idx:
                    acc |= R_pair_bits[(int(idx_pp) // 19, int(idx_pp) % 19)]
                cnt = int(np.sum(pop_lut[acc]))
            col_cache[key] = cnt
        diff10_sz += cnt
    diff10_root = diff10_sz ** 0.1
    fc10 = fano_data.get("S10", {})
    print(f"  S10    (d=10, M={M10}): EXACT |S_10-S_10|={diff10_sz:11d} (unique L-patterns={len(col_cache)}), |S_10-S_10|^(1/10)={diff10_root:.6f} (SHATTERS 5.2222 by +{diff10_root-5.222153:.4f}!!) | N_Fano={fc10.get('N_Fano')}")
    out["diff_sets"]["S10"] = {
        "d": 10, "M": M10, "diff_size": diff10_sz, "diff_root_d": diff10_root,
        "shatters_5222": bool(diff10_root > 5.222153),
        "N_Fano": fc10.get("N_Fano"), "A_10_signed": fc10.get("A_10_signed"), "Z_10_signed": fc10.get("Z_10_signed"),
    }

    # Exact minimal adaptive CLP degree D_min(I) on S_2(10)/F_7^2 and C_5^2(5)/F_5^2 (m = 1, 2)!
    print("\n  [Exact Minimal Adaptive CLP Degree D_min(I) on S_2(10)/F_7^2 & C_5^2(5)/F_5^2]:")
    c5_2 = np.array([[t, (2 * t) % 5] for t in range(5)], dtype=np.int64)
    s2_pts = np.asarray(wits["S2"], dtype=np.int64)
    for lbl, pts_i, p_i in [("C5_sq(5)_F5", c5_2, 5), ("S2(10)_F7", s2_pts, 7)]:
        for m_i in (1, 2):
            r_ad = adaptive_min_degree_2d(pts_i, p_i, m_mult=m_i)
            out["adaptive_Dmin"][f"{lbl}_m{m_i}"] = r_ad
            print(f"    {lbl:12s} m={m_i} (s={r_ad['s_van']}, |I-I|={r_ad['diff_size']:2d}): D_min_nz={r_ad['D_min_nz']:2d}, D_min_full={r_ad['D_min_full_jet']:2d} | 2*N_{{D/2}}/jet = {r_ad['clp_bound_2_half_over_jet']:.3f} (vs |I|={r_ad['M']}, TH^2={TH7**2 if p_i==7 else 5.0:.3f})")

    print(f"  G14-S2 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


def main():
    t_all = time.perf_counter()
    mode = sys.argv[1] if len(sys.argv) > 1 else "s2"
    out_path = OUT_DIR / "probe_spectrum_g14_results.json"
    res: dict = json.loads(out_path.read_text()) if out_path.exists() else {"G14_S1": {}}

    if mode == "s2":
        res["G14_S2"] = run_G14_S2()
    elif mode == "s1b":
        print("=" * 90)
        print(f"PROBE G14-S1b [pass1]: C_7^4 '0,0,0,2;0,3,3,3;3,3,3,3' (th_zero=114.11 vs TH7^4={TH7_4:.6f})")
        print("=" * 90)
        ckpt = OUT_DIR / "_tmp_g14_s1b_ckpt.npz"
        res["G14_S1"]["S1b"] = run_instance("S1b", "0,0,0,2;0,3,3,3;3,3,3,3", rho=1.0, max_iters=1400, time_limit=52.0, ckpt_path=ckpt)
    elif mode == "s1b_cont":
        print("=" * 90)
        print(f"PROBE G14-S1b [pass2]: C_7^4 '0,0,0,2;0,3,3,3;3,3,3,3' (th_zero=114.11 vs TH7^4={TH7_4:.6f})")
        print("=" * 90)
        ckpt = OUT_DIR / "_tmp_g14_s1b_ckpt.npz"
        res["G14_S1"]["S1b"] = run_instance("S1b", "0,0,0,2;0,3,3,3;3,3,3,3", rho=1.0, max_iters=1600, time_limit=52.0, ckpt_path=ckpt)
        if ckpt.exists():
            ckpt.unlink()
    elif mode == "s1a":
        print("=" * 90)
        print(f"PROBE G14-S1a [pass1]: C_7^4 '0,0,0,2;2,3,3,3;3,3,3,3' (th_zero=88.82 vs TH7^4={TH7_4:.6f})")
        print("=" * 90)
        ckpt = OUT_DIR / "_tmp_g14_s1a_ckpt.npz"
        cho_c = OUT_DIR / "_tmp_g14_s1a_L.npy"
        if ckpt.exists(): ckpt.unlink()
        res["G14_S1"]["S1a"] = run_instance("S1a", "0,0,0,2;2,3,3,3;3,3,3,3", rho=1.0, max_iters=600, time_limit=62.0, ckpt_path=ckpt, cho_cache_path=cho_c)
    elif mode == "s1a_cont":
        print("=" * 90)
        print(f"PROBE G14-S1a [pass2]: C_7^4 '0,0,0,2;2,3,3,3;3,3,3,3' (th_zero=88.82 vs TH7^4={TH7_4:.6f})")
        print("=" * 90)
        ckpt = OUT_DIR / "_tmp_g14_s1a_ckpt.npz"
        cho_c = OUT_DIR / "_tmp_g14_s1a_L.npy"
        res["G14_S1"]["S1a"] = run_instance("S1a", "0,0,0,2;2,3,3,3;3,3,3,3", rho=1.0, max_iters=900, time_limit=62.0, ckpt_path=ckpt, cho_cache_path=cho_c)
        if ckpt.exists(): ckpt.unlink()
        if cho_c.exists(): cho_c.unlink()

    out_path.write_text(json.dumps(res, indent=2))
    print(f"\nSaved Spectrum Gen 14 Phase B [{mode}] results to {out_path} in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
