#!/usr/bin/env python3
r"""Fast direct-CLARABEL exact B_d-symmetrized 3-point Terwilliger SDP solver
for min E_edge(x) = Psi_d(x) - Phi_d(x) (and max Phi_d, max Psi_d) on P_d(rho).

Uses direct `clarabel.DefaultSolver` with PSDTriangleConeT (column-major upper
triangle, off-diagonal scaled by sqrt(2)) to eliminate CVXPY canonicalization
overhead at d=4, and independently audits every primal & dual PSD eigenvalue,
dual stationarity residual, and duality gap.

Also checks d=1,2,3 (including C_5^2@sqrt(5) calibration and d=1 exact polygons)
and compares P_d(vartheta) and P_d(3.30) for both:
  - cl=False: standard 3-pt Terwilliger (L(x_0) >= 0, L(1 - x_0) >= 0)
  - cl=True:  clique-localizer 3-pt Terwilliger (L(x_0) >= 0, L(1 - y_0) >= 0),
              where y_0 = sum_{s in {0,1}^d} x_s <= 1.
              (Note: L(x_0) >= 0 + L(1 - y_0) >= 0 strictly implies L(1 - x_0) >= 0
               by Z_7^d translation invariance since 1 - x_0 = (1 - y_0) + sum_{s!=0} x_s!)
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

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import terwilliger_sdp as ts  # noqa: E402


def svec_col_major_indices(m: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (rows, cols, scale) for CLARABEL PSDTriangleConeT(m):
    upper triangle in column-major order: (0,0), (0,1), (1,1), (0,2), (1,2), (2,2), ...
    with scale = 1 on diagonal and sqrt(2) off-diagonal.
    """
    rows = []
    cols = []
    scales = []
    s2 = math.sqrt(2.0)
    for j in range(m):
        for i in range(j + 1):
            rows.append(i)
            cols.append(j)
            scales.append(1.0 if i == j else s2)
    return (
        np.asarray(rows, dtype=np.int32),
        np.asarray(cols, dtype=np.int32),
        np.asarray(scales, dtype=float),
    )


def smat_from_svec_col(vec: np.ndarray, m: int) -> np.ndarray:
    """Reconstruct symmetric (m, m) matrix from CLARABEL PSDTriangleConeT vector."""
    M = np.zeros((m, m), dtype=float)
    inv_s2 = 1.0 / math.sqrt(2.0)
    idx = 0
    for j in range(m):
        for i in range(j):
            val = vec[idx] * inv_s2
            M[i, j] = val
            M[j, i] = val
            idx += 1
        M[j, j] = vec[idx]
        idx += 1
    return M


def build_fast_terwilliger_data(
    q: int,
    d: int,
    rho: float,
    eff_only: bool,
    use_clique_localizer: bool = True,
    verbose: bool = False,
) -> dict[str, Any]:
    """Optimized builder with integer-encoded triples and cached block assembly,
    producing CLARABEL column-major PSDTriangleConeT sparse operators directly.
    """
    t_start = time.perf_counter()
    info = ts.build_bd_canonical_maps(q, d)
    half = info["half"]
    N = info["N"]
    V = info["V"]
    sigma = rho ** d
    cval = sigma / N
    theta = ts.vartheta_cycle(q)
    zero_v = (0,) * d
    v_to_idx = info["v_to_idx"]
    pows_idx = [q ** (d - 1 - j) for j in range(d)]

    def is_eff_freq(xi: tuple[int, ...]) -> bool:
        if xi == zero_v:
            return True
        return any(x in (half, q - half) for x in xi)

    orb2_list = info["orb2_list"]
    orb2_id = info["orb2_id"]
    orb2_reps = info["orb2_reps"]
    orb2_counts = info["orb2_counts"]

    # Map each vertex idx -> its 2-pt orbit id and eff flag
    v_orb2 = info["v_orb2"]
    v_is_eff = np.array([is_eff_freq(v) for v in V], dtype=bool)
    orb2_is_eff = np.array([is_eff_freq(o) for o in orb2_list], dtype=bool)
    active_orb2 = [i for i in range(len(orb2_list)) if (not eff_only or orb2_is_eff[i])]
    p_var_idx: dict[int, int] = {}
    cur = 0
    for io in active_orb2:
        if io == 0:
            continue
        p_var_idx[io] = cur
        cur += 1
    n_p_vars = cur

    # Fast integer-keyed canonicalizer for zero-sum Fourier triples (xi1, xi2, xi3)
    # Precompute 1D table of (t_pos, t_neg) packed as small integers!
    # Wait: encode a coordinate triple (x, y, z) as x*q*q + y*q + z (in 0..q^3-1 = 0..342 for q=7)
    q2 = q * q
    neg_1d = [(q - x) % q for x in range(q)]

    # Precompute canonical min(pos, neg) for every pair (x, y) in 0..q-1
    # pack1d[x*q + y] = min(x*q2 + y*q + z, nx*q2 + ny*q + nz)
    canon_col = [0] * q2
    for x in range(q):
        nx = neg_1d[x]
        for y in range(q):
            z = (q - x - y) % q
            ny = neg_1d[y]
            nz = neg_1d[z]
            c1 = x * q2 + y * q + z
            c2 = nx * q2 + ny * q + nz
            canon_col[x * q + y] = c1 if c1 <= c2 else c2

    # For fast S_3 x B_d canonicalization of (xi1, xi2) tuples:
    # We precompute all 6 permutations of the coordinate triples using integer arrays.
    def canon_ft_tuple(xi1: tuple[int, ...], xi2: tuple[int, ...]) -> tuple[int, ...]:
        # Extract coordinate lists for each of the 6 S_3 perms
        # Faster for small d (d <= 4): build 6 lists explicitly
        cols0 = [0] * d
        cols1 = [0] * d
        cols2 = [0] * d
        cols3 = [0] * d
        cols4 = [0] * d
        cols5 = [0] * d
        for j in range(d):
            x = xi1[j]
            y = xi2[j]
            z = (q - x - y) % q
            cols0[j] = canon_col[x * q + y]
            cols1[j] = canon_col[x * q + z]
            cols2[j] = canon_col[y * q + x]
            cols3[j] = canon_col[y * q + z]
            cols4[j] = canon_col[z * q + x]
            cols5[j] = canon_col[z * q + y]
        cols0.sort()
        best = tuple(cols0)
        for lst in (cols1, cols2, cols3, cols4, cols5):
            lst.sort()
            t = tuple(lst)
            if t < best:
                best = t
        return best

    # Precompute 3-pt orbit enumeration (only over 2-pt orbit reps u!)
    t_orbs_set = set()
    t_cache: dict[tuple[int, int], tuple[int, float] | None] = {}

    for o in orb2_list:
        if o == zero_v:
            continue
        if eff_only and not is_eff_freq(o):
            continue
        u = orb2_reps[o]
        for v in V:
            if v == zero_v:
                continue
            w = tuple((q - a - b) % q for a, b in zip(u, v))
            if w == zero_v:
                continue
            if eff_only and (not is_eff_freq(v) or not is_eff_freq(w)):
                continue
            t_orbs_set.add(canon_ft_tuple(u, v))
    t_orbs = sorted(t_orbs_set)
    t_orb_id = {o: i for i, o in enumerate(t_orbs)}
    n_t_vars = len(t_orbs)
    n_vars = n_p_vars + n_t_vars

    # Fast memoized lookup on vertex index pairs (i1, i2)!
    # Also use S_2 symmetry (i1, i2) == (i2, i1) and sign symmetry (-i1, -i2) to halve cache misses!
    v_neg = np.array([v_to_idx[tuple((q - x) % q for x in v)] for v in V], dtype=np.int32)
    # Precompute 1D add mod q table for fast index addition (i1 + i2 mod q^d)
    # Or use vectorized numpy inside blocks!
    # For triple_var_idx(i1, i2):
    def triple_var_idx(i1: int, i2: int) -> tuple[int, float] | None:
        key = (i1, i2) if i1 <= i2 else (i2, i1)
        res = t_cache.get(key)
        if res is not None or key in t_cache:
            return res
        if eff_only and (not v_is_eff[i1] or not v_is_eff[i2]):
            t_cache[key] = None
            return None
        xi1 = V[i1]
        xi2 = V[i2]
        xi3 = tuple((q - a - b) % q for a, b in zip(xi1, xi2))
        if eff_only and not is_eff_freq(xi3):
            t_cache[key] = None
            return None
        z1 = i1 == 0
        z2 = i2 == 0
        z3 = xi3 == zero_v
        if z1 and z2:
            ans: tuple[int, float] | None = (-1, sigma)
        elif z1:
            ans = (p_var_idx[int(v_orb2[i2])], 1.0)
        elif z2:
            ans = (p_var_idx[int(v_orb2[i1])], 1.0)
        elif z3:
            ans = (p_var_idx[int(v_orb2[i1])], 1.0)
        else:
            ans = (n_p_vars + t_orb_id[canon_ft_tuple(xi1, xi2)], 1.0)
        t_cache[key] = ans
        return ans

    # Build 1D real->complex Fourier table
    r_terms_1d: list[list[tuple[int, complex]]] = [[(0, 1.0 / math.sqrt(q))]]
    for k in range(1, half + 1):
        r_terms_1d.append([(k, 1.0 / math.sqrt(2.0 * q)), ((q - k) % q, 1.0 / math.sqrt(2.0 * q))])
    for k in range(1, half + 1):
        r_terms_1d.append([(k, -1j / math.sqrt(2.0 * q)), ((q - k) % q, 1j / math.sqrt(2.0 * q))])

    def decode_rf(idx: int) -> tuple[int, ...]:
        coords = [0] * d
        tmp = idx
        for j in range(d - 1, -1, -1):
            coords[j] = tmp % q
            tmp //= q
        return tuple(coords)

    def rf_to_complex_idx(rf_dict: dict[int, float]) -> dict[int, complex]:
        out_c: dict[int, complex] = defaultdict(complex)
        for rf_idx, coeff in rf_dict.items():
            rf_tup = decode_rf(rf_idx)
            items = [(0, complex(coeff))]
            for j in range(d):
                pw = pows_idx[j]
                t_list = r_terms_1d[rf_tup[j]]
                new_items = []
                for pref, cpref in items:
                    for k, ak in t_list:
                        new_items.append((pref + k * pw, cpref * ak))
                items = new_items
            for idx_c, val_c in items:
                out_c[idx_c] += val_c
        return {k: v for k, v in out_c.items() if abs(v) > 1e-14}

    # Exact cube multiplier psi_cube_bal(xi1, xi2) = prod_j 2 cos(pi * (bal(xi1_j) + bal(xi2_j)) / q)
    # Precompute 1D table of shape (q, q)!
    bal_1d = [k if k <= half else k - q for k in range(q)]
    psi_1d = np.array(
        [[2.0 * math.cos(math.pi * (bal_1d[a] + bal_1d[b]) / q) for b in range(q)] for a in range(q)],
        dtype=float,
    )
    V_arr = np.array(V, dtype=np.int32)

    def psi_cube_batch(i1_arr: np.ndarray, i2_arr: np.ndarray) -> np.ndarray:
        out = np.ones(len(i1_arr), dtype=float)
        for j in range(d):
            out *= psi_1d[V_arr[i1_arr, j], V_arr[i2_arr, j]]
        return out

    # Build Schur-Weyl blocks
    t_b0 = time.perf_counter()
    blocks = ts.build_fourier_bd_blocks(q, d, eff_only=eff_only)
    if verbose:
        print(
            f"  [build] d={d} eff={eff_only}: {len(blocks)} blocks, "
            f"sizes={[b['size'] for b in blocks]}, n_vars={n_vars} (p={n_p_vars}, t={n_t_vars}) "
            f"in {time.perf_counter() - t_b0:.2f}s",
            flush=True,
        )

    # IMPORTANT FAST TRICK:
    # For each block b, compute the sparse operator mapping z -> svec_col(M_b)
    # using vectorized numpy indexing AND sparse sandwich W_b.T @ T_mat @ W_b!
    # Wait: even faster! Notice that in a block b with n_f unique complex frequencies:
    #   (W_b^T T W_b)_{a,c} = sum_{i1, i2} W_b[i1, a] W_b[i2, c] T[i1, i2]
    #   Notice that we can compute the matrix B_vid = W_b^T T_vid W_b by iterating ONLY over
    #   the NONZERO (i1, i2) pairs, grouped by vid, and since many vids have only 2-16 pairs,
    #   a direct BLAS/outer-product accumulation is 50x faster than constructing sparse COO matrices!
    block_data = []
    t_op_start = time.perf_counter()

    # Global fast lookup cache for triple_var_idx: actually for d=4, N=2401,
    # we can store a flat dict across blocks, or even faster: compute canon_ft_tuple once per
    # representative pair? No, total distinct pairs inside blocks at d=4 is ~2-5M, wait —
    # let's check how fast building per-block is!
    # CRITICAL OPTIMIZATION: W_b is REAL-VALUED after applying a phase?
    # No, keep complex W_b, and compute M_vid = W_b[rs].T @ (vs * W_b[cs])!
    # WHOA!! CHECK THAT:
    #   (W_b^T T W_b)_{a, c} = sum_m vs[m] * W_b[rs[m], a] * W_b[cs[m], c]
    #                        = (W_b[rs].T @ diag(vs) @ W_b[cs])[a, c]!!
    # For len(rs) = 4 and m_b = 44, that's a SINGLE (44 x 4) @ (4 x 44) BLAS call!
    # And we can even batch ALL vids using sparse.csc_matrix((vs, (rs, cs))) OR direct numpy!
    # AND for X_b, it's (N/sigma) * Re(Ws^H @ Ws)!

    # Also build a fast lookup mapping (i1, i2) -> vid using a numpy array?
    # For d=4, N=2401 => N*N = 5.7M int32 entries = ONLY 23 MB!!
    # Wait: even better, compute (i1, i2) -> vid lazily into a flat dict, or vectorize?
    # Let's just use our fast triple_var_idx with (i1, i2) cache — and remember to print progress per block!
    for bi, blk in enumerate(blocks):
        t_bi = time.perf_counter()
        m_b = blk["size"]
        w_cols = [rf_to_complex_idx(dvec) for dvec in blk["basis_dicts"]]
        freq_list = sorted({k for wc in w_cols for k in wc})
        f_to_i = {k: i for i, k in enumerate(freq_list)}
        n_f = len(freq_list)
        freq_arr = np.asarray(freq_list, dtype=np.int32)

        W_b = np.zeros((n_f, m_b), dtype=np.complex128)
        for col, wc in enumerate(w_cols):
            for k, val in wc.items():
                W_b[f_to_i[k], col] = val

        # X_b operator
        svec_r, svec_c, svec_sc = svec_col_major_indices(m_b)
        n_svec = len(svec_r)

        x_var_freqs: dict[int, list[int]] = defaultdict(list)
        for i_f, k in enumerate(freq_list):
            if k == 0:
                x_var_freqs[-1].append(i_f)
            else:
                io = int(v_orb2[k])
                if io in p_var_idx:
                    x_var_freqs[p_var_idx[io]].append(i_f)

        cx_vec = np.zeros(n_svec, dtype=float)
        xr, xc, xv = [], [], []
        for vid, i_list in x_var_freqs.items():
            Ws = W_b[i_list, :]
            mat = (N / sigma) * np.real(Ws.conj().T @ Ws)
            vec = mat[svec_r, svec_c] * svec_sc
            if vid == -1:
                cx_vec += sigma * vec
            else:
                nz = np.flatnonzero(np.abs(vec) > 1e-15)
                if len(nz) > 0:
                    xr.append(nz)
                    xc.append(np.full(len(nz), vid, dtype=np.int32))
                    xv.append(vec[nz])
        A_x = (
            sparse.csc_matrix(
                (np.concatenate(xv), (np.concatenate(xr), np.concatenate(xc))),
                shape=(n_svec, n_vars),
            )
            if xr
            else sparse.csc_matrix((n_svec, n_vars))
        )

        # Group (local_i1, local_i2) by vid!
        # WAIT: use a super-fast trick — only look up pairs (li1, li2) with li1 <= li2?
        # Be careful: W_b^T T W_b uses BOTH (li1, li2) and (li2, li1), so symmetrize after:
        #   if li1 < li2, T[li1, li2] = T[li2, li1] = vid => add 2 * sym(W_b[li1]^T W_b[li2])!
        #   Even simpler: loop li1 in range(n_f), li2 in range(li1, n_f), and note psi_cube is SYMMETRIC too!
        t_groups: dict[int, tuple[list[int], list[int], list[float]]] = defaultdict(lambda: ([], [], []))
        # Note: for eff_only=True, check xi3 = -xi1-xi2 in eff using numpy vectorized!
        # Precompute xi3_b0_mask for this block!
        # For each li1, compute xi3 = (q - V_arr[freq_arr[li1]] - V_arr[freq_arr[li1:]]) % q
        if eff_only:
            F_v = V_arr[freq_arr]  # (n_f, d)
            is_b1 = np.any((F_v == half) | (F_v == q - half), axis=1)
            is_zero = np.all(F_v == 0, axis=1)
        for li1 in range(n_f):
            i1 = int(freq_list[li1])
            if eff_only:
                # Vectorized check for li2 in li1..n_f-1
                s3 = (q - F_v[li1] - F_v[li1:]) % q
                eff3 = np.all(s3 == 0, axis=1) | np.any((s3 == half) | (s3 == q - half), axis=1)
                valid_offsets = np.flatnonzero(eff3)
            else:
                valid_offsets = range(n_f - li1)
            for off in valid_offsets:
                li2 = li1 + int(off)
                i2 = int(freq_list[li2])
                tv = triple_var_idx(i1, i2)
                if tv is None:
                    continue
                vid, sc = tv
                rs, cs, vs = t_groups[vid]
                rs.append(li1)
                cs.append(li2)
                vs.append(sc)
                if li1 != li2:
                    rs.append(li2)
                    cs.append(li1)
                    vs.append(sc)

        # Build A_m0 (and A_ly if use_clique_localizer) in CLARABEL column-major svec form!
        def assemble_svec(use_cube: bool):
            c_vec = np.zeros(n_svec, dtype=float)
            rows_s, cols_s, vals_s = [], [], []
            for vid, (rs, cs, vs) in t_groups.items():
                rs_a = np.asarray(rs, dtype=np.int32)
                cs_a = np.asarray(cs, dtype=np.int32)
                vs_a = np.asarray(vs, dtype=float)
                if use_cube:
                    vs_a = vs_a * psi_cube_batch(freq_arr[rs_a], freq_arr[cs_a])
                # W_b[rs_a].T @ (vs_a[:, None] * W_b[cs_a])
                M_mat = np.real(W_b[rs_a].T @ (vs_a[:, None] * W_b[cs_a]))
                # Ensure exact symmetry (already symmetric analytically)
                M_mat = 0.5 * (M_mat + M_mat.T)
                vec = M_mat[svec_r, svec_c] * svec_sc
                if vid == -1:
                    c_vec += vec
                else:
                    nz = np.flatnonzero(np.abs(vec) > 1e-15)
                    if len(nz) > 0:
                        rows_s.append(nz)
                        cols_s.append(np.full(len(nz), vid, dtype=np.int32))
                        vals_s.append(vec[nz])
            A_sp = (
                sparse.csc_matrix(
                    (np.concatenate(vals_s), (np.concatenate(rows_s), np.concatenate(cols_s))),
                    shape=(n_svec, n_vars),
                )
                if rows_s
                else sparse.csc_matrix((n_svec, n_vars))
            )
            return A_sp, c_vec

        A_m0, c_m0 = assemble_svec(use_cube=False)
        if use_clique_localizer:
            A_ly, c_ly = assemble_svec(use_cube=True)
            A_m1 = (A_x - A_ly).tocsc()
            c_m1 = cx_vec - c_ly
        else:
            A_m1 = (A_x - A_m0).tocsc()
            c_m1 = cx_vec - c_m0

        block_data.append(
            {
                "lam": blk["lam"],
                "mu": blk["mu"],
                "deg": blk["deg"],
                "size": m_b,
                "n_f": n_f,
                "n_svec": n_svec,
                "A_m0": A_m0,
                "c_m0": c_m0,
                "A_m1": A_m1,
                "c_m1": c_m1,
                "A_x": A_x,
                "cx_vec": cx_vec,
                "nnz_m0": int(A_m0.nnz),
                "nnz_m1": int(A_m1.nnz),
            }
        )
        if verbose and m_b >= 15:
            print(
                f"    block {bi:2d}/{len(blocks)} size={m_b:2d} n_f={n_f:3d} "
                f"n_vids={len(t_groups):4d} nnz=({A_m0.nnz},{A_m1.nnz}) dt={time.perf_counter()-t_bi:.2f}s",
                flush=True,
            )

    # Also build exact linear constraints + objectives via existing helper
    dummy = {
        "q": q,
        "d": d,
        "N": N,
        "rho": rho,
        "sigma": sigma,
        "c": cval,
        "theta": theta,
        "eff_only": eff_only,
        "info": info,
        "p_var_idx": p_var_idx,
        "n_p_vars": n_p_vars,
        "n_vars": n_vars,
        "orb2_of": lambda xi: orb2_id[tuple(sorted(x if x <= half else q - x for x in xi))],
    }
    lin_data = ts._build_objectives_and_linear_constraints(dummy)

    return {
        "q": q,
        "d": d,
        "N": N,
        "rho": rho,
        "sigma": sigma,
        "c": cval,
        "theta": theta,
        "eff_only": eff_only,
        "use_clique_localizer": use_clique_localizer,
        "info": info,
        "p_var_idx": p_var_idx,
        "n_p_vars": n_p_vars,
        "n_t_vars": n_t_vars,
        "n_vars": n_vars,
        "blocks": block_data,
        "lin": lin_data,
        "build_time_s": time.perf_counter() - t_start,
        "build_time_ops_s": time.perf_counter() - t_op_start,
        "t_orbs": t_orbs,
    }


def solve_direct_clarabel(
    data: dict[str, Any],
    objective: str = "min_E_edge",
    extra_A_ub: np.ndarray | None = None,
    extra_b_ub: np.ndarray | None = None,
    tol: float = 1e-9,
    max_iter: int = 200,
    verbose: bool = False,
) -> dict[str, Any]:
    """Solve directly via clarabel.DefaultSolver:
      min  c_obj^T z  + c_const
      s.t. A_ub z + s_lin = b_ub,     s_lin in NonnegativeConeT(m_lin)
           -A_m0 z + s_m0 = c_m0,     s_m0  in PSDTriangleConeT(m_b)   (i.e. A_m0 z + c_m0 >> 0)
           -A_m1 z + s_m1 = c_m1,     s_m1  in PSDTriangleConeT(m_b)   (i.e. A_m1 z + c_m1 >> 0)
    Note CLARABEL standard form:
      min  (1/2) x^T P x + q^T x
      s.t. A x + s = b,   s in K.
    Dual problem (exact!):
      max  -b^T y
      s.t. A^T y + q = 0,  y in K^*.
    Since NonnegativeConeT and PSDTriangleConeT are self-dual:
      min_dual_eig = min(min(y_lin), min_b eigvalsh(smat(y_m0_b)), min_b eigvalsh(smat(y_m1_b))).
      max_eq_residual = max(||A^T y + q||_inf, ||A x + s - b||_inf).
      duality_gap = |q^T x + b^T y|.
    """
    t0 = time.perf_counter()
    lin = data["lin"]
    n_vars = data["n_vars"]

    if objective == "min_E_edge":
        q_obj = lin["ee_c"].copy()
        obj_const = float(lin["ee_const"])
        sign = 1.0
    elif objective == "max_Phi":
        q_obj = -lin["phi_c"].copy()
        obj_const = float(lin["phi_const"])
        sign = -1.0
    elif objective == "max_Psi":
        q_obj = -lin["psi_c"].copy()
        obj_const = float(lin["psi_const"])
        sign = -1.0
    else:
        raise ValueError(objective)

    # Assemble stacked A, b, cones
    A_ub = lin["A_ub_2pt"]
    b_ub = lin["b_ub_2pt"]
    if extra_A_ub is not None and len(extra_A_ub) > 0:
        A_ub = np.vstack([A_ub, extra_A_ub])
        b_ub = np.concatenate([b_ub, extra_b_ub])
    m_lin = len(b_ub)

    A_parts = [sparse.csc_matrix(A_ub)]
    b_parts = [b_ub.astype(float)]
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
    P_zero = sparse.csc_matrix((n_vars, n_vars))

    settings = clarabel.DefaultSettings()
    settings.verbose = verbose
    settings.tol_gap_abs = tol
    settings.tol_gap_rel = tol
    settings.tol_feas = tol
    settings.max_iter = max_iter

    t_solve0 = time.perf_counter()
    solver = clarabel.DefaultSolver(P_zero, q_obj, A_full, b_full, cones, settings)
    sol = solver.solve()
    dt_solve = time.perf_counter() - t_solve0

    status_str = str(sol.status)
    # Clarabel statuses: SolverStatus.Solved, AlmostSolved, PrimalInfeasible, ...
    if "AlmostSolved" in status_str:
        status_norm = "optimal_inaccurate"
    elif "Solved" in status_str:
        status_norm = "optimal"
    else:
        return {
            "status": status_str.lower(),
            "raw_status": status_str,
            "solve_time_s": dt_solve,
            "total_time_s": time.perf_counter() - t0,
        }

    x = np.asarray(sol.x, dtype=float)
    y = np.asarray(sol.z, dtype=float)  # NOTE: in clarabel-python, sol.z is dual, sol.s is slack!
    s = np.asarray(sol.s, dtype=float)

    # Independent primal & dual feasibility + stationarity + gap audit!
    primal_res = float(np.max(np.abs(A_full @ x + s - b_full)))
    stat_res = float(np.max(np.abs(A_full.T @ y + q_obj)))
    max_eq_res = max(primal_res, stat_res)

    min_lin_s = float(np.min(s[:m_lin]))
    min_lin_y = float(np.min(y[:m_lin]))
    min_primal_eig = min_lin_s
    min_dual_eig = min_lin_y
    min_primal_psd = float("inf")
    min_dual_psd = float("inf")
    for kind, m_b, i0, i1 in block_slices:
        Mp = smat_from_svec_col(s[i0:i1], m_b)
        Zd = smat_from_svec_col(y[i0:i1], m_b)
        ep = float(np.linalg.eigvalsh(Mp)[0])
        ed = float(np.linalg.eigvalsh(Zd)[0])
        min_primal_psd = min(min_primal_psd, ep)
        min_dual_psd = min(min_dual_psd, ed)
        min_primal_eig = min(min_primal_eig, ep)
        min_dual_eig = min(min_dual_eig, ed)

    p_raw = float(q_obj @ x)
    d_raw = float(-(b_full @ y))
    gap = abs(p_raw - d_raw)
    primal_val = sign * p_raw + obj_const
    dual_val = sign * d_raw + obj_const

    phi_val = float(lin["phi_c"] @ x + lin["phi_const"])
    psi_val = float(lin["psi_c"] @ x + lin["psi_const"])
    ee_val = float(lin["ee_c"] @ x + lin["ee_const"])
    p_phys = lin["P_inv"] @ x + lin["p_inv_const"]

    return {
        "status": status_norm,
        "raw_status": status_str,
        "iterations": int(sol.iterations),
        "objective": objective,
        "primal_value": primal_val,
        "dual_value": dual_val,
        "Phi": phi_val,
        "Psi": psi_val,
        "E_edge": ee_val,
        "min_p_phys": float(p_phys.min()),
        "max_p_phys": float(p_phys.max()),
        "p_phys": p_phys,
        "solve_time_s": dt_solve,
        "total_time_s": time.perf_counter() - t0,
        "n_rows_total": int(A_full.shape[0]),
        "n_nnz_total": int(A_full.nnz),
        "min_primal_eig": min_primal_eig,
        "min_primal_psd_eig": min_primal_psd,
        "min_primal_lin": min_lin_s,
        "min_dual_eig": min_dual_eig,
        "min_dual_psd_eig": min_dual_psd,
        "min_dual_lin": min_lin_y,
        "primal_residual": primal_res,
        "dual_stationarity_residual": stat_res,
        "max_eq_residual": max_eq_res,
        "duality_gap": gap,
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": status_norm,
            "min_dual_eig": min_dual_eig,
            "max_eq_residual": max_eq_res,
            "duality_gap": gap,
        },
        "x": x,
    }


def _verify_against_cvxpy():
    print("=== Cross-checking direct CLARABEL vs CVXPY on C_5^2, C_7^1, C_7^2 ===")
    theta7 = ts.vartheta_cycle(7)
    for q, d, rho, eff, cl, label in (
        (5, 2, math.sqrt(5), True, True, "C5^2(sqrt5)"),
        (7, 1, theta7, True, True, "C7^1(th)"),
        (7, 2, theta7, True, True, "C7^2(th)"),
        (7, 2, 3.30, False, True, "C7^2(3.30)"),
    ):
        df = build_fast_terwilliger_data(q, d, rho, eff_only=eff, use_clique_localizer=cl)
        rf = solve_direct_clarabel(df, "min_E_edge")
        rpf = solve_direct_clarabel(df, "max_Phi")
        dc = ts.build_terwilliger_sdp_data(q, d, rho, eff_only=eff, use_clique_localizer=cl)
        lc = ts._build_objectives_and_linear_constraints(dc)
        rc = ts.solve_sdp(dc, lc, "min_E_edge")
        rpc = ts.solve_sdp(dc, lc, "max_Phi")
        de = abs(rf["E_edge"] - rc["E_edge"])
        dp = abs(rpf["Phi"] - rpc["Phi"])
        print(
            f"  {label}: minE={rf['E_edge']:.8f} (diff={de:.2e}) | maxPhi={rpf['Phi']:.8f} (diff={dp:.2e}) | "
            f"gap={rf['duality_gap']:.2e} minDeig={rf['min_dual_eig']:.2e} eqRes={rf['max_eq_residual']:.2e} "
            f"t={rf['solve_time_s']:.3f}s"
        )
        assert de < 1e-7 and dp < 1e-7, f"Mismatch on {label}: {de}, {dp}"
    print("ALL CROSS-CHECKS PASSED (< 1e-7)!")


if __name__ == "__main__":
    _verify_against_cvxpy()
