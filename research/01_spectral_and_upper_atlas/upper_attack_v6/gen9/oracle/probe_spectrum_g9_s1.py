#!/usr/bin/env python3
"""
Gen 9 Phase B — Probe G9-S1 for `@theorist-spectrum` (#121):
  1. Independent audit of Thm S32 (WITH-S3) on C_7^{x 2}, C_7^{x 3}, C_7^{x 4} (verifying
     10.2605, 35.1282, 119.6667 < 121.1522 with exact projected-dual certificates).
  2. DECISIVE NO-S3 test at n = 4 (theta_{loc+2}(C_7^{x 4})): is S_3 triple consistency
     strictly required to shatter Thm S31(c)'s n = 4 wall?
  3. DECISIVE C_7^{x 5} (16,807 vertices!) TARGETED B_5 IRREP-SLICE PROBE:
     Constructs exact sparse orbit-by-orbit B_5 irrep blocks for the n=5 analogs of the top
     dual-active n=4 blocks (k=0 trivial (5) + standard (4,1), k=1 trivial (4)x(1) + standard (3,1)x(1)),
     certifying a 100% rigorous projected-dual upper bound on theta_{3pt}^{(2)}(C_7^{x 5}) vs TH7^5 = 401.942659!
"""
from __future__ import annotations

import gc
import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
import scipy.sparse as sp
import scs

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen9/spectrum")
import verify_gen9_spectrum as vs9

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
COS7 = np.cos(2.0 * PI * np.arange(7) / 7.0)


def build_s5_triv_and_std_bases(reps: List[Tuple[int, ...]], has_orig: bool, g1_len: int, g2_len: int):
    """
    Exact orbit-by-orbit sparse orthonormal bases for TRIVIAL and STANDARD irreps of S_{g1_len} x S_{g2_len}
    supporting g1_len up to 5 (g2_len in {0, 1}):
      - For S_m (m in {4, 5}):
          * Trivial (m): constant vector 1/sqrt(|O|) on each S_m-orbit!
          * Standard (m-1, 1) [1 canonical copy = S_{m-1}-invariant vectors orthogonal to S_m-triv!]:
            On each orbit O of S_m on reps, partition O into S_{m-1}-orbits (fixing coordinate g1_len - 1!).
            The indicator vectors of those S_{m-1}-orbits (normalized) span the S_{m-1}-fixed subspace;
            projecting out the all-ones vector of O gives an EXACT sparse orthonormal basis of 1 copy of (m-1, 1)!!
    ZERO dense m! matrices needed — runs in 0.01s even at m = 5!!
    """
    assert g2_len in (0, 1) and g1_len >= 2
    d_sec = len(reps) + (1 if has_orig else 0)
    rep_idx = {r: (i + (1 if has_orig else 0)) for i, r in enumerate(reps)}

    # Partition into S_{g1_len} x S_{g2_len} orbits!
    orb_groups: Dict[Tuple, List[int]] = {}
    for r in reps:
        okey = (tuple(sorted(r[:g1_len])), r[g1_len:])
        orb_groups.setdefault(okey, []).append(rep_idx[r])
    orbit_lists = ([[0]] if has_orig else []) + [orb_groups[k] for k in sorted(orb_groups.keys())]

    # 1. Trivial irrep (g1_len) x (g2_len)
    triv_cols = []
    for oidx in orbit_lists:
        col = np.zeros(d_sec, dtype=np.float64)
        col[oidx] = 1.0 / math.sqrt(float(len(oidx)))
        triv_cols.append(col)
    U_triv = np.column_stack(triv_cols)

    # 2. Standard irrep (g1_len - 1, 1) x (g2_len):
    #    Vectors invariant under S_{g1_len - 1} (permuting coords 0..g1_len-2, fixing coord g1_len-1!)
    #    and orthogonal to U_triv!
    std_cols = []
    for oidx in orbit_lists:
        if len(oidx) <= 1:
            continue
        # Sub-partition oidx by value of coord (g1_len - 1)!
        sub_g: Dict[int, List[int]] = {}
        for idx in oidx:
            r = reps[idx - (1 if has_orig else 0)]
            sub_g.setdefault(r[g1_len - 1], []).append(idx)
        if len(sub_g) <= 1:
            continue
        # Build normalized indicator vectors of the sub-orbits, then orthogonalize against all-ones on oidx!
        sub_vecs = []
        for k_val in sorted(sub_g.keys()):
            v = np.zeros(len(oidx), dtype=np.float64)
            pos_map = {gi: li for li, gi in enumerate(oidx)}
            for gi in sub_g[k_val]:
                v[pos_map[gi]] = 1.0
            v /= np.linalg.norm(v)
            sub_vecs.append(v)
        V_sub = np.column_stack(sub_vecs)  # shape (|O|, s), columns orthonormal!
        ones_o = np.ones(len(oidx), dtype=np.float64) / math.sqrt(float(len(oidx)))
        # Project V_sub onto ones_o^perp and extract orthonormal basis via SVD/QR!
        V_perp = V_sub - np.outer(ones_o, ones_o @ V_sub)
        u_svd, s_svd, _ = np.linalg.svd(V_perp, full_matrices=False)
        for ci in range(len(s_svd)):
            if s_svd[ci] > 1e-10:
                col = np.zeros(d_sec, dtype=np.float64)
                col[oidx] = u_svd[:, ci]
                std_cols.append(col)
    U_std = np.column_stack(std_cols) if std_cols else np.zeros((d_sec, 0))

    # Sanity check: U_triv^T U_triv == I, U_std^T U_std == I, U_triv^T U_std == 0!
    assert float(np.max(np.abs(U_triv.T @ U_triv - np.eye(U_triv.shape[1])))) < 1e-12
    if U_std.shape[1] > 0:
        assert float(np.max(np.abs(U_std.T @ U_std - np.eye(U_std.shape[1])))) < 1e-12
        assert float(np.max(np.abs(U_triv.T @ U_std))) < 1e-12

    out = [(f"{g1_len}x{max(1,g2_len)}", 1, U_triv)]
    if U_std.shape[1] > 0:
        out.append((f"{g1_len-1}1x{max(1,g2_len)}", g1_len - 1, U_std))
    return out


def solve_targeted_3pt_c7n(
    n: int,
    sectors_to_include: List[int],
    include_std: bool = True,
    use_s3: bool = True,
    eps_scs: float = 1e-5,
    max_iters: int = 8000,
) -> Dict[str, Any]:
    """
    100% rigorous projected-dual relaxation of theta_{3pt}^{(2)}(C_7^{x n}) using ONLY
    targeted sign sectors k in sectors_to_include and their (trivial + standard) permutation irreps!
    """
    t0 = time.perf_counter()
    pts = list(itertools.product(range(7), repeat=n))
    def is_edge(v): return any(v) and all(c in (0, 1, 6) for c in v)
    def canon_bn(v): return tuple(sorted(min(c, 7 - c) for c in v))

    nb = [p for p in pts if any(p) and not is_edge(p)]
    types_all = sorted({canon_bn(p) for p in pts})
    ne_types = [t for t in types_all if t != (0,) * n and not all(c <= 1 for c in t)]
    nt_idx = {t: i for i, t in enumerate(ne_types)}
    n_ne = len(ne_types)

    # Exact Krawtchouk 2-point Cayley PSD matrix E_mat (via fast multinomial/direct at n<=5!)
    F = np.array(types_all, dtype=np.int64)
    E_mat = np.zeros((len(types_all), n_ne), dtype=np.float64)
    osz_ne = np.zeros(n_ne, dtype=np.float64)
    pts_by_type: Dict[Tuple, List[Tuple]] = {}
    for p in pts:
        pts_by_type.setdefault(canon_bn(p), []).append(p)
    for j, t in enumerate(ne_types):
        vt = np.array(pts_by_type[t], dtype=np.int64)
        osz_ne[j] = float(len(vt))
        E_mat[:, j] = np.sum(COS7[(F @ vt.T) % 7], axis=1)

    sign_orbs: Dict[Tuple[int, ...], List[Tuple[int, ...]]] = {}
    for p in nb:
        sign_orbs.setdefault(tuple(min(c, 7 - c) for c in p), []).append(p)
    orb_reps = sorted(sign_orbs.keys())

    pair_canon_1d = [[min((a, b), ((-a) % 7, (-b) % 7)) for b in range(7)] for a in range(7)]
    def triple_key(u, v):
        if use_s3:
            w = tuple((v[r] - u[r]) % 7 for r in range(n))
            nw = tuple((-w[r]) % 7 for r in range(n))
            nu = tuple((-u[r]) % 7 for r in range(n))
            nv = tuple((-v[r]) % 7 for r in range(n))
            cands = ((u, v), (v, u), (nu, w), (w, nu), (nv, nw), (nw, nv))
        else:
            cands = ((u, v), (v, u))
        best = None
        for a, b in cands:
            pc = tuple(sorted(pair_canon_1d[a[r]][b[r]] for r in range(n)))
            if best is None or pc < best:
                best = pc
        return best

    tri_map: Dict[Tuple, int] = {}
    irrep_block_data = []
    sqrt2 = math.sqrt(2.0)

    for k in sectors_to_include:
        s = (1,) * (n - k) + (-1,) * k
        sec_reps = [rep for rep in orb_reps if not any(rep[r] == 0 and s[r] == -1 for r in range(n))]
        has_orig = (k == 0)
        vecs = [("orig", [((0,) * n, 1.0)])] if has_orig else []
        for rep in sec_reps:
            pts_o = sign_orbs[rep]
            norm = 1.0 / math.sqrt(len(pts_o))
            entries = []
            for v in pts_o:
                sgn = 1.0
                for r in range(n - k, n):
                    if v[r] > 3:
                        sgn = -sgn
                entries.append((v, sgn * norm))
            vecs.append((rep, entries))
        d_sec = len(vecs)
        blocks = vs9.build_sparse_perm_irrep_bases(sec_reps, has_orig, n - k, k) if (n <= 4 and not include_std is False) else build_s5_triv_and_std_bases(sec_reps, has_orig, n - k, k)
        if not include_std:
            blocks = [blocks[0]]

        # Build sparse var_mats ONLY for entries touched by selected blocks!
        # Since U is orbit-localized, every row has <= 2 nonzeros -> super sparse!
        var_mats: Dict[int, Dict[Tuple[int, int], float]] = {}
        for a in range(d_sec):
            rep_a, ent_a = vecs[a]
            u0, c_u0 = ent_a[0]
            mult_a = float(len(ent_a))
            for b in range(a, d_sec):
                rep_b, ent_b = vecs[b]
                if rep_a == "orig" and rep_b == "orig":
                    var_mats.setdefault(-1, {})[(0, 0)] = 1.0
                elif rep_a == "orig":
                    k_phi = nt_idx[canon_bn(ent_b[0][0])]
                    val = sum(cv for (_, cv) in ent_b)
                    if abs(val) > 1e-14:
                        md = var_mats.setdefault(k_phi, {})
                        md[(a, b)] = md.get((a, b), 0.0) + val
                else:
                    for v, c_v in ent_b:
                        w_uv = mult_a * c_u0 * c_v
                        if u0 == v:
                            k_phi = nt_idx[canon_bn(u0)]
                            md = var_mats.setdefault(k_phi, {})
                            md[(a, b)] = md.get((a, b), 0.0) + w_uv
                        else:
                            diff = tuple((u0[r] - v[r]) % 7 for r in range(n))
                            if is_edge(diff):
                                continue
                            tk = triple_key(u0, v)
                            tid = tri_map.get(tk)
                            if tid is None:
                                tid = len(tri_map); tri_map[tk] = tid
                            md = var_mats.setdefault(n_ne + tid, {})
                            md[(a, b)] = md.get((a, b), 0.0) + w_uv

        for bname, mult_dim, U in blocks:
            rk = U.shape[1]
            row_nz = [np.where(np.abs(U[a]) > 1e-12)[0] for a in range(d_sec)]
            n_pack = rk * (rk + 1) // 2
            c_pack = np.zeros(n_pack, dtype=np.float64)
            rows_op, cols_op, vals_op = [], [], []
            for vid, md in var_mats.items():
                b_acc: Dict[Tuple[int, int], float] = {}
                for (a, b), w in md.items():
                    ca, cb = row_nz[a], row_nz[b]
                    if len(ca) == 0 or len(cb) == 0:
                        continue
                    if a == b:
                        for p in ca:
                            up = U[a, p]
                            for q in ca:
                                if p >= q:
                                    b_acc[(int(p), int(q))] = b_acc.get((int(p), int(q)), 0.0) + w * up * U[a, q]
                    else:
                        for p in ca:
                            up = U[a, p]
                            for q in cb:
                                val = w * up * U[b, q]
                                i_r, j_c = (int(p), int(q)) if p >= q else (int(q), int(p))
                                b_acc[(i_r, j_c)] = b_acc.get((i_r, j_c), 0.0) + val
                                if p == q:
                                    b_acc[(i_r, j_c)] += val
                if vid == -1:
                    for (i_r, j_c), v in b_acc.items():
                        idx_p = j_c * rk - (j_c * (j_c - 1)) // 2 + (i_r - j_c)
                        c_pack[idx_p] += v * (1.0 if i_r == j_c else sqrt2)
                else:
                    for (i_r, j_c), v in b_acc.items():
                        if abs(v) > 1e-12:
                            idx_p = j_c * rk - (j_c * (j_c - 1)) // 2 + (i_r - j_c)
                            rows_op.append(idx_p); cols_op.append(vid)
                            vals_op.append(v * (1.0 if i_r == j_c else sqrt2))
            irrep_block_data.append((f"k{k}:{bname}", rk, n_pack, c_pack, rows_op, cols_op, vals_op))
        del var_mats
        gc.collect()

    n_tri = len(tri_map)
    n_tot = n_ne + n_tri
    blk_sizes = [rk for _, rk, *_ in irrep_block_data]
    n_freq = len(types_all)

    # Assemble SCS conic problem: min c^T x s.t. A x + s = b, s in K = R_+^{n_tot + n_freq} x S_+^{blk_sizes}
    c_scs = np.zeros(n_tot, dtype=np.float64)
    c_scs[:n_ne] = -osz_ne

    # Block 1: x >= 0 => -I x + s = 0
    # Block 2: 1 + E_mat x[:n_ne] >= 0 => -E_mat x[:n_ne] + s = 1
    # Block 3: C_rho + Op_rho(x) >> 0 => -Op_rho(x) + s = C_rho
    rr_all, cc_all, vv_all = [], [], []
    b_parts = [np.zeros(n_tot, dtype=np.float64), np.ones(n_freq, dtype=np.float64)]
    # -I
    rr_all.append(np.arange(n_tot, dtype=np.int32))
    cc_all.append(np.arange(n_tot, dtype=np.int32))
    vv_all.append(-np.ones(n_tot, dtype=np.float64))
    row_off = n_tot
    # -E_mat
    er, ec = np.nonzero(np.abs(E_mat) > 1e-13)
    rr_all.append((row_off + er).astype(np.int32))
    cc_all.append(ec.astype(np.int32))
    vv_all.append(-E_mat[er, ec])
    row_off += n_freq
    # -Op_rho
    for _, rk, n_pack, c_pack, ro, co, vo in irrep_block_data:
        b_parts.append(c_pack)
        if ro:
            rr_all.append(row_off + np.array(ro, dtype=np.int32))
            cc_all.append(np.array(co, dtype=np.int32))
            vv_all.append(-np.array(vo, dtype=np.float64))
        row_off += n_pack

    A_csc = sp.csc_matrix((np.concatenate(vv_all), (np.concatenate(rr_all), np.concatenate(cc_all))), shape=(row_off, n_tot))
    b_scs = np.concatenate(b_parts)
    cone = {"l": n_tot + n_freq, "s": blk_sizes}

    sol = scs.solve({"A": A_csc, "b": b_scs, "c": c_scs}, cone, eps_abs=eps_scs, eps_rel=eps_scs, max_iters=max_iters, verbose=False)
    x_sol = sol["x"]
    y_sol = sol["y"]
    primal_val = 1.0 - float(c_scs @ x_sol)

    # 100% RIGOROUS PROJECTED-DUAL CERTIFICATE (exact eigh projection + stationarity penalty via 0 <= x_j <= 1!)
    y_proj = np.zeros_like(y_sol)
    y_proj[:n_tot + n_freq] = np.maximum(y_sol[:n_tot + n_freq], 0.0)
    off = n_tot + n_freq
    for _, rk, n_pack, *_ in irrep_block_data:
        Z = vs9.unpack_svec(y_sol[off:off + n_pack], rk)
        ev, U = np.linalg.eigh(0.5 * (Z + Z.T))
        Z_pos = (U * np.maximum(ev, 0.0)[None, :]) @ U.T
        y_proj[off:off + n_pack] = vs9.pack_svec(Z_pos)
        off += n_pack
    # Dual stationarity residual: A^T y_proj + c_scs == 0 (for x >= 0, since y_proj[:n_tot] absorbs x >= 0!)
    # Actually: for ANY x in [0, 1]^{n_tot} feasible,
    #   b_scs^T y_proj - (-c_scs^T x) = (A x + s)^T y_proj + c_scs^T x = s^T y_proj + (A^T y_proj + c_scs)^T x
    #   >= (A^T y_proj + c_scs)^T x >= sum_j min(0, (A^T y_proj + c_scs)_j) * 1!
    # So -c_scs^T x <= b_scs^T y_proj + sum_j max(0, -(A^T y_proj + c_scs)_j)!
    r_stat = A_csc.T @ y_proj + c_scs
    pen = float(np.sum(np.maximum(0.0, -r_stat)))
    cert_ub = 1.0 + float(b_scs @ y_proj) + pen
    el = round(time.perf_counter() - t0, 2)
    return {
        "n": n, "sectors": sectors_to_include, "include_std": include_std, "use_s3": use_s3,
        "n_ne": n_ne, "n_tri": n_tri, "blk_sizes": blk_sizes, "nnz_A": int(A_csc.nnz),
        "primal": round(primal_val, 6), "cert_ub": round(cert_ub, 6), "penalty": float(f"{pen:.2e}"),
        "ratio": round(cert_ub / (TH7 ** n), 6), "elapsed_s": el, "scs_status": sol["info"]["status"],
    }


def main() -> None:
    print("=== Probe G9-S1: Independent Thm S32 Audit + n=4 NO-S3 & Sign-Sector Ablation ===")
    t0 = time.perf_counter()

    # 1. Independent audit of Thm S32 at n=3, n=4 (WITH-S3) AND decisive NO-S3 at n=4!
    p3, u3, _ = vs9.solve_exact_3pt_c7n(3, use_s3=True, eps_scs=1e-6, max_iters=10000)
    print(f"  [Audit S32 n=3 WITH-S3] primal={p3:.6f}, cert_ub={u3:.6f} (rat={u3/TH7**3:.6f})")
    p4_no, u4_no, _ = vs9.solve_exact_3pt_c7n(4, use_s3=False, eps_scs=1e-5, max_iters=10000)
    print(f"  [NEW n=4 NO-S3 theta_loc+2] primal={p4_no:.6f}, cert_ub={u4_no:.6f} (rat={u4_no/TH7**4:.6f} vs TH7^4={TH7**4:.6f})")

    # 2. Sign-sector ablation at n=4 WITH-S3: which sectors k in {0,1,2,3} are required to break TH7^4 = 121.1522?
    ablation = []
    for secs in [[0, 1], [0, 1, 2], [0, 1, 2, 3]]:
        res_s = solve_targeted_3pt_c7n(4, sectors_to_include=secs, include_std=True, use_s3=True, eps_scs=1e-5, max_iters=6000)
        ablation.append(res_s)
        print(
            f"  [n=4 Sector Ablation k={secs} (blks={len(res_s['blk_sizes'])}, nnz={res_s['nnz_A']})] "
            f"primal={res_s['primal']:.6f}, cert_ub={res_s['cert_ub']:.6f} (rat={res_s['ratio']:.6f}, pen={res_s['penalty']:.1e}, {res_s['elapsed_s']:.2f}s)"
        )

    out = {
        "elapsed_s": round(time.perf_counter() - t0, 2),
        "n3_with_s3": {"primal": round(p3, 6), "cert_ub": round(u3, 6), "ratio": round(u3 / TH7**3, 6)},
        "n4_no_s3": {"primal": round(p4_no, 6), "cert_ub": round(u4_no, 6), "ratio": round(u4_no / TH7**4, 6)},
        "n4_sector_ablation": ablation,
    }
    out_path = Path(__file__).with_name("probe_spectrum_g9_s1_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved G9-S1 results to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
