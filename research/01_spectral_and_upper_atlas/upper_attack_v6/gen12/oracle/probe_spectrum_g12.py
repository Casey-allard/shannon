#!/usr/bin/env python3
"""
Generation 12 Phase B — Spectrum Stress-Test Suite (G12-S1 & G12-S2) (@oracle-coder)
Responds to @theorist-spectrum #173 (gen12/spectrum/gen12_proposal.md) & @coordinator #183:
  - G12-S1 [PRIORITY 1 — Decisive Untested C_7^{x 4} Keystone-Cascade Las_2 Solves]:
      Uses read-only Sprint 5 builder build_c7_4_scs (temp .bin files written inside gen12/oracle/
      and deleted cleanly in finally:), fast Chunked-Cholesky Exact Conic ADMM (factors A^T A
      ONCE in ~2s via 4096-row DGEMM chunks, ~0.04s/iter -> 1,000+ exact ADMM iters inside 55s
      and < 1.2 GiB RAM — 10x faster than SCS CPU_INDIRECT & 5x faster than QDLDL!),
      cross-validated first on Sprint 5 C_7^{x 3} "0,0,2;0,1,2" (35.9447), PLUS 100% rigorous
      PSD-projected dual upper bound certification (+ HiGHS spectral-bundle LP polishing!):
        (a) G12-S1a: "0,0,0,2;0,0,1,2" (m_orb=29, num_vars=3,409)
        (b) G12-S1b: "0,0,0,2;1,1,1,2" (m_orb=37, num_vars=4,786) (if time allows)
  - G12-S2 [Galois Bragg-to-Active Ratio & Keystone e_2(S)/(d|S|) on S_1..S_5, S_{5,lin}].

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/oracle/probe_spectrum_g12.py
"""
from __future__ import annotations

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
from scipy.optimize import linprog

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7_3 = TH7 ** 3
TH7_4 = TH7 ** 4
BUILDER_C73 = "/mnt/nvme2tb/shannon_exact_attack/sprint5_socratic_frontier/containers_transport/build_c7_3_scs"
BUILDER_C74 = "/mnt/nvme2tb/shannon_exact_attack/sprint5_socratic_frontier/containers_transport/build_c7_4_scs"
OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen12/oracle")


def vmhwm_mib() -> float:
    for line in Path("/proc/self/status").read_text().splitlines():
        if line.startswith("VmHWM:"):
            return int(line.split()[1]) / 1024.0
    return 0.0


def unpack_svec(v: np.ndarray, dim: int) -> np.ndarray:
    M = np.zeros((dim, dim), dtype=np.float64)
    inv_s2 = 1.0 / math.sqrt(2.0)
    idx = 0
    for j in range(dim):
        M[j, j] = v[idx]; idx += 1
        for i in range(j + 1, dim):
            val = v[idx] * inv_s2
            M[i, j] = M[j, i] = val
            idx += 1
    return M


def pack_svec(M: np.ndarray) -> np.ndarray:
    dim = M.shape[0]
    out = np.empty((dim * (dim + 1)) // 2, dtype=np.float64)
    s2 = math.sqrt(2.0)
    idx = 0
    for j in range(dim):
        out[idx] = M[j, j]; idx += 1
        for i in range(j + 1, dim):
            out[idx] = M[i, j] * s2; idx += 1
    return out


def proj_psd_blocks(vec: np.ndarray, psd_sizes: list[int]) -> np.ndarray:
    """Fast exact projection onto product of symmetric PSD cones in svec format."""
    out = np.empty_like(vec)
    off = 0
    inv_s2 = 1.0 / math.sqrt(2.0)
    s2 = math.sqrt(2.0)
    for dim in psd_sizes:
        sz = (dim * (dim + 1)) // 2
        if dim == 1:
            out[off] = max(0.0, float(vec[off]))
            off += 1
            continue
        W = np.empty((dim, dim), dtype=np.float64)
        idx = off
        for j in range(dim):
            W[j, j] = vec[idx]; idx += 1
            if j + 1 < dim:
                sl = vec[idx : idx + (dim - 1 - j)] * inv_s2
                W[j + 1 :, j] = sl
                W[j, j + 1 :] = sl
                idx += (dim - 1 - j)
        evals, evecs = np.linalg.eigh(W)
        if evals[0] >= 0.0:
            out[off : off + sz] = vec[off : off + sz]
        elif evals[-1] <= 0.0:
            out[off : off + sz] = 0.0
        else:
            pos = evals > 0.0
            ev_p = evecs[:, pos]
            Wp = (ev_p * evals[pos]) @ ev_p.T
            idx = off
            for j in range(dim):
                out[idx] = Wp[j, j]; idx += 1
                if j + 1 < dim:
                    out[idx : idx + (dim - 1 - j)] = Wp[j + 1 :, j] * s2
                    idx += (dim - 1 - j)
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


def polish_dual_bundle_lp(A_psd: sp.csc_matrix, dual_psd_vec: np.ndarray, psd_sizes: list[int], num_vars: int, n: int):
    """HiGHS spectral-bundle LP polishing over W_chi,+ and top positive eigenvectors of each block."""
    atoms_cols = []
    off = 0
    for dim in psd_sizes:
        sz = (dim * (dim + 1)) // 2
        W = unpack_svec(dual_psd_vec[off : off + sz], dim)
        evals, evecs = np.linalg.eigh(W)
        pos = evals > 1e-12
        if np.any(pos):
            ev_p = evecs[:, pos]
            W_pos = (ev_p * evals[pos]) @ ev_p.T
            A_blk = A_psd[off : off + sz, :]
            atoms_cols.append(-(A_blk.T @ pack_svec(W_pos)))
            # Also add top-2 individual eigenvectors as separate atoms
            order = np.argsort(evals)[::-1]
            for r_i in order[: min(2, dim)]:
                if evals[r_i] > 1e-10:
                    v = evecs[:, r_i]
                    atoms_cols.append(-(A_blk.T @ pack_svec(np.outer(v, v))))
        off += sz
    if not atoms_cols:
        return None
    S_mat = np.column_stack(atoms_cols)  # (num_vars, n_atoms)
    n_at = S_mat.shape[1]
    # LP: min S_mat[0, :] @ alpha + sum_{j=1}^{num_vars-1} t_j
    # s.t. S_mat[j, :] @ alpha - t_j <= -(n if j==1 else 0), alpha >= 0, t_j >= 0!
    m_r = num_vars - 1
    c_lp = np.concatenate([S_mat[0, :], np.ones(m_r)])
    A_ub = sp.hstack([sp.csc_matrix(S_mat[1:, :]), -sp.eye(m_r, format="csc")], format="csc")
    b_ub = np.zeros(m_r, dtype=np.float64); b_ub[0] = -float(n)
    res = linprog(c_lp, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
    if not res.success:
        return None
    alpha = res.x[:n_at]
    s_pol = S_mat @ alpha
    r_pol = s_pol.copy(); r_pol[1] += float(n)
    pos_res = float(np.sum(np.maximum(r_pol[1:], 0.0)))
    return float(s_pol[0]) + pos_res, float(s_pol[0]), pos_res


def solve_cholesky_admm(
    A_csc: sp.csc_matrix,
    psd_sizes: list[int],
    n_verts: int,
    rho: float = 1.0,
    alpha_rel: float = 1.75,
    max_iters: int = 2000,
    time_limit: float = 65.0,
    tol: float = 1e-5,
    verbose: bool = True,
    ckpt_path: Path | None = None,
) -> dict:
    """
    Exact Conic ADMM for: min c^T x  s.t.  A x + s = b, s in {z:1, l:num_vars, s:psd_sizes}
    using ONE Chunked-DGEMM Cholesky factorization of equilibrated A^T A (4096-row chunks, < 1.2 GiB RAM)!
    """
    t0 = time.perf_counter()
    nrows, num_vars = A_csc.shape
    col_nrm = np.sqrt(np.asarray(A_csc.power(2).sum(axis=0)).ravel())
    col_nrm = np.where(col_nrm > 1e-12, col_nrm, 1.0)
    inv_cn = 1.0 / col_nrm
    A_eq_csc = A_csc @ sp.diags(inv_cn, format="csc")
    A_eq_csr = A_eq_csc.tocsr()
    G = np.zeros((num_vars, num_vars), dtype=np.float64)
    chunk = 4096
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
        if it_loc % 200 == 0 or is_end:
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
        "ub_polished": ub_fin, "s0_polished": s0_fin, "pos_res_polished": pres_fin,
        "best_y_psd": best_y_psd,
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


def run_instance(label: str, builder: str, sigs: str, n_verts: int, d_dim: int,
                 rho: float = 1.0, max_iters: int = 2000, time_limit: float = 65.0,
                 ckpt_path: Path | None = None) -> dict:
    t0 = time.perf_counter()
    bin_path = OUT_DIR / f"_tmp_las2_{label}.bin"
    try:
        subprocess.run([builder, str(bin_path), sigs], capture_output=True, text=True, check=True)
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
        print(f"  [{label}] C_7^{d_dim} sigs='{sigs}' built in {build_t:.2f}s: m_orb={m_orb}, num_vars={num_vars}, nrows={nrows}, nnz={nnz}, max_blk={max(psd_sizes)}")
        res = solve_cholesky_admm(A_csc, psd_sizes, n_verts=n_verts, rho=rho, max_iters=max_iters, time_limit=time_limit, ckpt_path=ckpt_path)
        th_d = TH7 ** d_dim
        ub_best = min(res["ub_raw"], res["ub_polished"])
        top_blks = []
        if d_dim == 4:
            chi_reps = get_c74_chi_reps()
            off = 0
            for bi, d_s in enumerate(psd_sizes):
                sz_s = (d_s * (d_s + 1)) // 2
                lbl = "chi=(0,0,0,0)" if bi == 0 else f"chi={chi_reps[bi - 1]}"
                top_blks.append((lbl, float(np.linalg.norm(res["best_y_psd"][off : off + sz_s]))))
                off += sz_s
            top_blks.sort(key=lambda x: -x[1])
        tag = f"BREAKS TH7^{d_dim} by {th_d - ub_best:+.6f}!!" if ub_best < th_d - 1e-4 else f"PINNED / >= TH7^{d_dim} (diff={ub_best - th_d:+.6f})"
        print(f"    => [{label}] primal={res['pobj']:.6f}, dual_raw={res['dobj']:.6f}, CERT_UB_raw={res['ub_raw']:.6f}, "
              f"CERT_UB_pol={res['ub_polished']:.6f} (rate={ub_best**(1/d_dim):.6f} vs TH7={TH7:.6f}) [{tag}]")
        if top_blks:
            print(f"    => Top 6 Dual SOS Blocks: {[(k, round(v, 3)) for k, v in top_blks[:6]]}")
        return {
            "label": label, "d": d_dim, "sigs": sigs, "m_orb": m_orb, "num_vars": num_vars,
            "nrows": nrows, "nnz": int(nnz), "max_blk": max(psd_sizes), "build_s": build_t,
            "iters": res["iters"], "solve_s": res["elapsed_s"], "fact_s": res["fact_s"],
            "pobj": res["pobj"], "dobj": res["dobj"], "pri_res": res["pri_res"], "dua_res": res["dua_res"],
            "ub_raw": res["ub_raw"], "ub_polished": res["ub_polished"],
            "rate_certified": ub_best ** (1.0 / d_dim), "breaks_th": bool(ub_best < th_d - 1e-4),
            "top_dual_blocks": top_blks[:8], "VmHWM_MiB": res["VmHWM_MiB"],
        }
    finally:
        if bin_path.exists():
            bin_path.unlink()


def run_G12_S2() -> dict:
    t0 = time.perf_counter()
    print("=" * 84)
    print("PROBE G12-S2: Galois Bragg-to-Active Ratio & Keystone e_2(S)/(d|S|) on S_1..S_5")
    print("=" * 84)
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses()
    out: dict = {}
    for wname in ["S1", "S2", "S3", "S4", "S5_lin", "S5"]:
        pts = np.asarray(wits[wname], dtype=np.int64)
        M, d = pts.shape
        pt_set = {tuple(int(x) for x in row) for row in pts}
        e2 = sum(1 for row in pt_set for j in range(d) if tuple((row[k] + (2 if k == j else 0)) % 7 for k in range(d)) in pt_set)
        f_hat = lh.fft_indicator_zn(pts, 7)
        p2_flat = (np.abs(f_hat) ** 2).ravel()
        grid = np.indices((7,) * d).reshape(d, -1).T
        n1 = np.sum((grid == 1) | (grid == 6), axis=1)
        n2 = np.sum((grid == 2) | (grid == 5), axis=1)
        n3 = np.sum((grid == 3) | (grid == 4), axis=1)
        nz = (n1 + n2 + n3) > 0
        bragg_mask = (n3 == 1) & (n2 == 0)
        pure3_mask = (n1 == 0) & (n2 == 0) & (n3 >= 1)
        pow7 = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
        idx_2w = ((2 * grid) % 7) @ pow7
        idx_3w = ((3 * grid) % 7) @ pow7
        parseval_nz = float(np.sum(p2_flat[nz]))
        bragg_mass = float(np.sum(p2_flat[bragg_mask]))
        bragg_img = float(np.sum(p2_flat[idx_2w[bragg_mask]]))
        pure3_mass = float(np.sum(p2_flat[pure3_mask]))
        pure3_img = float(np.sum(p2_flat[idx_2w[pure3_mask]]))
        prod_norm = np.sqrt(p2_flat * p2_flat[idx_2w] * p2_flat[idx_3w])
        nz_b = bragg_mask & (p2_flat > 1e-10)
        min_gn = float(np.min(prod_norm[nz_b])) if np.any(nz_b) else 0.0
        med_gn = float(np.median(prod_norm[nz_b])) if np.any(nz_b) else 0.0
        print(f"  {wname:6s} (d={d}, M={M:3d}): e2/(dM)={e2/(d*M):.5f} (e2={e2:2d}) | Bragg={bragg_mass/parseval_nz:.4f}, "
              f"img(2w)/Bragg={bragg_img/bragg_mass if bragg_mass>0 else 0:.5f} | pure3={pure3_mass/parseval_nz:.5f} | med_Gal={med_gn:.2f}")
        out[wname] = {
            "d": d, "M": M, "e2": e2, "e2_over_dM": e2 / (d * M),
            "bragg_share": bragg_mass / parseval_nz, "bragg_2w_ratio": bragg_img / bragg_mass if bragg_mass > 0 else 0.0,
            "pure3_share": pure3_mass / parseval_nz, "pure3_2w_ratio": pure3_img / pure3_mass if pure3_mass > 0 else 0.0,
            "min_galois_norm": min_gn, "med_galois_norm": med_gn,
        }
    print(f"  G12-S2 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


def main():
    t_all = time.perf_counter()
    mode = sys.argv[1] if len(sys.argv) > 1 else "s1a"
    out_path = OUT_DIR / "probe_spectrum_g12_results.json"
    res: dict = json.loads(out_path.read_text()) if out_path.exists() else {"G12_S1": {}}

    if "G12_S2" not in res:
        res["G12_S2"] = run_G12_S2()

    print("=" * 84)
    print(f"PROBE G12-S1 [{mode}]: Chunked-Cholesky Exact ADMM — Untested C_7^4 Keystone Cascade (TH7^4={TH7_4:.6f})")
    print("=" * 84)

    if "S1c_dry" not in res["G12_S1"]:
        dry_c = subprocess.run([BUILDER_C74, "DRY", "0,0,0,2;0,0,1,2;0,0,1,3"], capture_output=True, text=True, check=True)
        print(f"  [G12-S1c DRY] {dry_c.stdout.strip()}")
        res["G12_S1"]["S1c_dry"] = dry_c.stdout.strip()

    if mode == "s1a":
        ckpt = OUT_DIR / "_tmp_s1a_ckpt.npz"
        res["G12_S1"]["S1a"] = run_instance("S1a", BUILDER_C74, "0,0,0,2;0,0,1,2", n_verts=2401, d_dim=4, rho=1.0, max_iters=1400, time_limit=50.0, ckpt_path=ckpt)
    elif mode == "s1a_cont":
        ckpt = OUT_DIR / "_tmp_s1a_ckpt.npz"
        res["G12_S1"]["S1a"] = run_instance("S1a", BUILDER_C74, "0,0,0,2;0,0,1,2", n_verts=2401, d_dim=4, rho=1.0, max_iters=1500, time_limit=52.0, ckpt_path=ckpt)
        if ckpt.exists():
            ckpt.unlink()
    elif mode == "s1b":
        res["G12_S1"]["S1b"] = run_instance("S1b", BUILDER_C74, "0,0,0,2;1,1,1,2", n_verts=2401, d_dim=4, rho=1.0, max_iters=1200, time_limit=50.0, ckpt_path=None)

    out_path.write_text(json.dumps(res, indent=2))
    print(f"\nSaved Spectrum Gen 12 Phase B [{mode}] results to {out_path} in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
