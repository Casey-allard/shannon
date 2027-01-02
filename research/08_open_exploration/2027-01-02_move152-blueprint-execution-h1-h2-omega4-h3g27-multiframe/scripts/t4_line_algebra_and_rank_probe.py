#!/usr/bin/env python3
"""Move 152 Track 4 Probe 1:
1. Exact single-line L={0,1,2} algebraic test:
   Given a subspace W_L subset C^3 (dim 1 or 2, generic or coordinate-aligned),
   what is the exact dimension of symmetric (and non-symmetric) off-diagonal tensors
   T_L^{off} on L^4 whose mixed-triple columns all lie in W_L, vs Sym^4(W_L)^{off}?
2. Exact GQ(2,4) 45-line model construction (567 symmetric params, 3537 general params).
3. Direct rank-minimization / alternating projection / nuclear-norm probe on G_27
   targeting flattening ranks R_i <= 8 (both symmetric and non-symmetric)!
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import numpy as np


def build_g27_and_lines() -> tuple[np.ndarray, list[tuple[int, int, int]]]:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    A = np.zeros((27, 27), dtype=np.int8)
    for i, u in enumerate(verts):
        for j, v in enumerate(verts):
            if i == j:
                continue
            tu, tv = u[0], v[0]
            if tu == tv == "a" or tu == tv == "b":
                adj = False
            elif {tu, tv} == {"a", "b"}:
                adj = u[1] != v[1]
            elif tu in ("a", "b") and tv == "c":
                adj = u[1] in (v[1], v[2])
            elif tu == "c" and tv in ("a", "b"):
                adj = v[1] in (u[1], u[2])
            else:
                adj = len({u[1], u[2]} & {v[1], v[2]}) == 0
            if adj:
                A[i, j] = 1
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(A2[A == 1] == 1)
    assert np.all(A2[(A == 0) & (~np.eye(27, dtype=bool))] == 5)

    lines = []
    for i in range(27):
        for j in range(i + 1, 27):
            if A[i, j]:
                for k in range(j + 1, 27):
                    if A[i, k] and A[j, k]:
                        lines.append((i, j, k))
    assert len(lines) == 45
    return A, lines


def test_single_line_symmetric_algebra() -> dict:
    """For L = {0,1,2}, test exact dimension of symmetric T_L^{off} (12 params)
    whose mixed-triple columns (y,z,w) in L^3 \\ diag lie in W_L, vs (Sym^4(W_L))^{off}."""
    # The 12 off-diagonal symmetric monomials on {0,1,2} (sorted 4-tuples with >= 2 distinct elements)
    off_orbits = [
        t for t in itertools.combinations_with_replacement(range(3), 4)
        if len(set(t)) >= 2
    ]
    assert len(off_orbits) == 12
    orb_idx = {t: i for i, t in enumerate(off_orbits)}

    # Distinct mixed triples (sorted, since T is symmetric)
    mixed_triples = [
        t for t in itertools.combinations_with_replacement(range(3), 3)
        if len(set(t)) >= 2
    ]
    assert len(mixed_triples) == 7  # 001, 011, 002, 022, 112, 122, 012

    cases = {
        "dim1_generic": np.array([[1.0, 2.0, 3.0]]),
        "dim1_edge_support": np.array([[1.0, 2.0, 0.0]]),
        "dim1_coord_e0": np.array([[1.0, 0.0, 0.0]]),
        "dim2_generic": np.array([[1.0, -1.0, 0.0], [1.0, 0.0, -1.0]]),  # perp to (1,1,1)
        "dim2_generic_skew": np.array([[2.0, -1.0, 0.0], [0.0, 3.0, -1.0]]),  # perp to (1,2,6)
        "dim2_contains_e0": np.array([[1.0, 0.0, 0.0], [0.0, 1.0, -1.0]]),  # perp to (0,1,1)
        "dim2_coord_e0_e1": np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]),  # perp to (0,0,1)
    }

    results = {}
    for name, W in cases.items():
        # Nullspace of W (orthog complement W^perp)
        _, s, Vt = np.linalg.svd(W, full_matrices=True)
        rk = int(np.sum(s > 1e-10))
        W_perp = Vt[rk:, :]  # (3-rk) x 3

        # Build equations: for each mixed triple (y,z,w) and each eta in W_perp,
        # sum_{x in 0..2} eta[x] * T[sort(x,y,z,w)] = 0
        eqs = []
        for y, z, w in mixed_triples:
            for eta in W_perp:
                row = np.zeros(12, dtype=np.float64)
                for x in range(3):
                    key = tuple(sorted((x, y, z, w)))
                    row[orb_idx[key]] += eta[x]
                eqs.append(row)
        M_eq = np.array(eqs, dtype=np.float64)
        _, se, Vte = np.linalg.svd(M_eq, full_matrices=True)
        rk_eq = int(np.sum(se > 1e-10))
        null_dim = 12 - rk_eq
        null_basis = Vte[rk_eq:, :]  # null_dim x 12

        # Compute off-diagonal projection of Sym^4(W)
        # Basis of Sym^4(W): symmetrized products of rk basis vectors of W
        sym4_rows = []
        for comb in itertools.combinations_with_replacement(range(rk), 4):
            # Symmetrized tensor over all 24 perms of comb
            T_loc = np.zeros((3, 3, 3, 3), dtype=np.float64)
            for perm in itertools.permutations(comb):
                T_loc += np.einsum("a,b,c,d->abcd", W[perm[0]], W[perm[1]], W[perm[2]], W[perm[3]])
            vec = np.array([T_loc[k] for k in off_orbits], dtype=np.float64)
            sym4_rows.append(vec)
        S_mat = np.array(sym4_rows, dtype=np.float64)
        rk_sym4_off = int(np.sum(np.linalg.svd(S_mat, compute_uv=False) > 1e-10))

        # Check if null_basis lies ENTIRELY in rowspace(S_mat)
        # Project null_basis onto orthogonal complement of S_mat
        if rk_sym4_off > 0:
            _, ss, Vts = np.linalg.svd(S_mat, full_matrices=False)
            Q_s = Vts[:rk_sym4_off, :]  # rk_s x 12
            resid = null_basis - (null_basis @ Q_s.T) @ Q_s
            max_resid = float(np.max(np.abs(resid))) if null_dim > 0 else 0.0
        else:
            max_resid = float(np.max(np.abs(null_basis))) if null_dim > 0 else 0.0

        # Also check for each basis vector in null_basis what its diagonal-column contribution
        # (T_{x,v,v,v})_{x != v} modulo W_L looks like!
        extra_mod_W = []
        for bi in range(null_dim):
            vec = null_basis[bi]
            # For each v in 0..2, check vector u_v with u_v[x] = T[sort(x,v,v,v)] for x != v, u_v[v] = 0
            # Does there exist d_v such that u_v + d_v * e_v lies in W_L?
            # Equivalently, eta . u_v + d_v * eta[v] = 0 for all eta in W_perp!
            can_absorb = True
            for v in range(3):
                u_v = np.zeros(3)
                for x in range(3):
                    if x != v:
                        u_v[x] = vec[orb_idx[tuple(sorted((x, v, v, v)))]]
                # Solve W_perp[:, v] * d_v = - W_perp @ u_v
                lhs = W_perp[:, v:v+1]
                rhs = -(W_perp @ u_v)
                d_sol, _, _, _ = np.linalg.lstsq(lhs, rhs, rcond=None)
                if np.linalg.norm(lhs @ d_sol - rhs) > 1e-9:
                    can_absorb = False
            extra_mod_W.append(can_absorb)

        results[name] = {
            "dim_W": rk,
            "dim_mixed_in_W": null_dim,
            "dim_Sym4W_off": rk_sym4_off,
            "excess_beyond_Sym4W": null_dim - rk_sym4_off,
            "max_resid_outside_Sym4W": round(max_resid, 10),
            "all_diag_cols_absorbable_into_W_plus_ev": all(extra_mod_W),
        }
    return results


def test_single_line_nonsymmetric_algebra() -> dict:
    """Test NON-SYMMETRIC 4-tensor T_L^{off} (78 params) on L={0,1,2} where
    mode-i mixed columns lie in W_i (all 4 subspaces W_0, W_1, W_2, W_3 in C^3)."""
    off_pts = [pt for pt in itertools.product(range(3), repeat=4) if len(set(pt)) >= 2]
    assert len(off_pts) == 78
    pt_idx = {pt: i for i, pt in enumerate(off_pts)}

    # Test cases for (W_0, W_1, W_2, W_3)
    w_gen1a = np.array([[1.0, 2.0, 3.0]])
    w_gen1b = np.array([[2.0, -1.0, 5.0]])
    w_gen1c = np.array([[-1.0, 3.0, 1.0]])
    w_gen1d = np.array([[3.0, 1.0, -2.0]])
    w_gen2a = np.array([[1.0, -1.0, 0.0], [1.0, 0.0, -1.0]])
    w_gen2b = np.array([[2.0, -1.0, 0.0], [0.0, 3.0, -1.0]])
    w_gen2c = np.array([[1.0, 1.0, 0.0], [0.0, 1.0, 2.0]])
    w_gen2d = np.array([[3.0, -2.0, 0.0], [1.0, 0.0, 4.0]])
    w_zero = np.zeros((0, 3))
    w_e0 = np.array([[1.0, 0.0, 0.0]])
    w_e01 = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    w_full = np.eye(3)

    configs = {
        "all_dim1_generic_distinct": (w_gen1a, w_gen1b, w_gen1c, w_gen1d),
        "all_dim2_generic_distinct": (w_gen2a, w_gen2b, w_gen2c, w_gen2d),
        "dims_0_2_2_2_generic": (w_zero, w_gen2a, w_gen2b, w_gen2c),
        "dims_0_3_3_3": (w_zero, w_full, w_full, w_full),
        "dims_0_0_3_3": (w_zero, w_zero, w_full, w_full),
        "dims_1_1_2_2_generic": (w_gen1a, w_gen1b, w_gen2a, w_gen2b),
        "dims_1_2_2_2_generic": (w_gen1a, w_gen2a, w_gen2b, w_gen2c),
        "dims_e0_e0_e0_e0": (w_e0, w_e0, w_e0, w_e0),
        "dims_e0_e01_e01_e01": (w_e0, w_e01, w_e01, w_e01),
    }

    results = {}
    for name, Ws in configs.items():
        W_perps = []
        rks = []
        for W in Ws:
            if W.shape[0] == 0:
                W_perps.append(np.eye(3))
                rks.append(0)
            else:
                _, s, Vt = np.linalg.svd(W, full_matrices=True)
                rk = int(np.sum(s > 1e-10))
                W_perps.append(Vt[rk:, :])
                rks.append(rk)

        eqs = []
        for m in range(4):
            Wp = W_perps[m]
            if Wp.shape[0] == 0:
                continue
            for trip in itertools.product(range(3), repeat=3):
                if len(set(trip)) < 2:
                    continue
                for eta in Wp:
                    row = np.zeros(78, dtype=np.float64)
                    for x in range(3):
                        pt = trip[:m] + (x,) + trip[m:]
                        row[pt_idx[pt]] += eta[x]
                    eqs.append(row)
        if eqs:
            M_eq = np.array(eqs, dtype=np.float64)
            _, se, Vte = np.linalg.svd(M_eq, full_matrices=True)
            rk_eq = int(np.sum(se > 1e-10))
            null_dim = 78 - rk_eq
            null_basis = Vte[rk_eq:, :]
        else:
            null_dim = 78
            null_basis = np.eye(78)

        # Compute off-diagonal projection of W_0 otimes W_1 otimes W_2 otimes W_3
        tens_rows = []
        for idx0, idx1, idx2, idx3 in itertools.product(*(range(r) for r in rks)):
            T_loc = np.einsum("a,b,c,d->abcd", Ws[0][idx0], Ws[1][idx1], Ws[2][idx2], Ws[3][idx3])
            tens_rows.append(np.array([T_loc[pt] for pt in off_pts], dtype=np.float64))
        if tens_rows:
            S_mat = np.array(tens_rows, dtype=np.float64)
            rk_prod = int(np.sum(np.linalg.svd(S_mat, compute_uv=False) > 1e-10))
        else:
            rk_prod = 0

        results[name] = {
            "dims": rks,
            "dim_mixed_in_Ws": null_dim,
            "dim_prodW_off": rk_prod,
            "excess_beyond_prodW": null_dim - rk_prod,
        }
    return results


def build_symmetric_flattening_map(lines: list[tuple[int, int, int]]):
    """Build exact sparse mapping from 567 symmetric params to 27 x 1107 mode-1 flattening.
    Also return active column index map."""
    # Parameter 0..26: diagonal T_{v,v,v,v}
    # For each line L_idx (0..44) with vertices (a,b,c):
    # 12 off-diagonal symmetric orbit types on (0,1,2)
    off_orbits = [
        t for t in itertools.combinations_with_replacement(range(3), 4)
        if len(set(t)) >= 2
    ]
    assert len(off_orbits) == 12

    # Active columns (y,z,w) in [27]^3 that are clique triples:
    # 27 diagonals (v,v,v) + 45 * 24 mixed triples on lines = 1107 columns!
    col_map: dict[tuple[int, int, int], int] = {}
    for v in range(27):
        col_map[(v, v, v)] = v
    c_idx = 27
    for a, b, c in lines:
        for trip in itertools.product((a, b, c), repeat=3):
            if len(set(trip)) >= 2:
                assert trip not in col_map
                col_map[trip] = c_idx
                c_idx += 1
    assert c_idx == 1107

    # Map each entry (row, col) to parameter index p in 0..566
    # Wait: every (row, col) with clique {row, y, z, w} maps to a UNIQUE parameter!
    rows_p: list[list[int]] = [[] for _ in range(567)]
    cols_p: list[list[int]] = [[] for _ in range(567)]
    for v in range(27):
        rows_p[v].append(v)
        cols_p[v].append(v)
    for li, (a, b, c) in enumerate(lines):
        verts = (a, b, c)
        for oi, orb in enumerate(off_orbits):
            p = 27 + 12 * li + oi
            # All distinct permutations of orb mapped to verts
            for perm in set(itertools.permutations(orb)):
                x = verts[perm[0]]
                trip = (verts[perm[1]], verts[perm[2]], verts[perm[3]])
                rows_p[p].append(x)
                cols_p[p].append(col_map[trip])

    # Precompute arrays for ultra-fast forward and adjoint projection
    entry_p = []
    entry_r = []
    entry_c = []
    counts = np.zeros(567, dtype=np.float64)
    for p in range(567):
        counts[p] = len(rows_p[p])
        for r, c in zip(rows_p[p], cols_p[p]):
            entry_p.append(p)
            entry_r.append(r)
            entry_c.append(c)
    return (
        np.array(entry_p, dtype=np.int32),
        np.array(entry_r, dtype=np.int32),
        np.array(entry_c, dtype=np.int32),
        counts,
    )


def probe_symmetric_low_rank_altproj(lines: list[tuple[int, int, int]]) -> dict:
    """Test alternating rank-r projection (r = 7, 8, 9) and nuclear-norm minimization
    on the 567-param symmetric GQ(2,4) flattening (27 x 1107)."""
    ep, er, ec, counts = build_symmetric_flattening_map(lines)
    assert len(ep) == 3537  # Exact total clique 4-tuples!

    def params_to_mat(params: np.ndarray) -> np.ndarray:
        M = np.zeros((27, 1107), dtype=np.float64)
        M[er, ec] = params[ep]
        return M

    def mat_to_params_proj(M: np.ndarray, fix_diag_unit: bool = False, min_diag: float = 0.0) -> np.ndarray:
        # Orthogonal projection of M onto the 567-dim symmetric GQ(2,4) affine subspace
        vals = M[er, ec]
        sums = np.bincount(ep, weights=vals, minlength=567)
        params = sums / counts
        if fix_diag_unit:
            params[:27] = 1.0
        elif min_diag > 0.0:
            # Keep diagonal entries |d_v| >= min_diag (preserving sign)
            d = params[:27]
            sgn = np.where(d >= 0, 1.0, -1.0)
            params[:27] = np.where(np.abs(d) < min_diag, sgn * min_diag, d)
        return params

    out = {}
    for target_r in (7, 8, 9):
        best_res = 1e9
        best_sv_ratio = 1e9
        best_info = {}
        for mode_diag in ("unit_diag", "free_diag_ge_0.5"):
            for seed in range(6):
                rng = np.random.default_rng(15200 + 100 * target_r + seed)
                p = np.zeros(567, dtype=np.float64)
                p[:27] = 1.0
                p[27:] = rng.normal(0.0, 0.5, size=540)
                M = params_to_mat(p)
                for it in range(600):
                    # SVD of 27 x 1107 via 27 x 27 Gram or direct thin SVD (tiny: < 0.2 ms!)
                    U, s, Vt = np.linalg.svd(M, full_matrices=False)
                    # Truncate to rank target_r
                    M_r = (U[:, :target_r] * s[:target_r][None, :]) @ Vt[:target_r, :]
                    # Project back onto clique-fitting symmetric subspace
                    p = mat_to_params_proj(
                        M_r,
                        fix_diag_unit=(mode_diag == "unit_diag"),
                        min_diag=(0.5 if mode_diag == "free_diag_ge_0.5" else 0.0),
                    )
                    M = params_to_mat(p)
                    # Check residual every 100 iters
                s_fin = np.linalg.svd(M, compute_uv=False)
                tail = float(np.linalg.norm(s_fin[target_r:]) / max(float(np.linalg.norm(s_fin)), 1e-15))
                ratio = float(s_fin[target_r] / max(float(s_fin[0]), 1e-15))
                if tail < best_res:
                    best_res = tail
                    best_sv_ratio = ratio
                    best_info = {
                        "mode_diag": mode_diag,
                        "seed": seed,
                        "rel_tail_norm": round(tail, 8),
                        "sv_r_over_sv0": round(ratio, 8),
                        "top_svs": [round(float(x), 5) for x in s_fin[: min(12, len(s_fin))]],
                        "min_abs_diag": round(float(np.min(np.abs(p[:27]))), 5),
                    }
        out[f"rank_{target_r}"] = best_info
        print(
            f"  [Sym AltProj r={target_r}] rel_tail={best_res:.6e}, sv[{target_r}]/sv[0]={best_sv_ratio:.6e}, "
            f"top_svs={best_info['top_svs'][:10]}",
            flush=True,
        )
    return out


def probe_nonsymmetric_low_rank_altproj(lines: list[tuple[int, int, int]]) -> dict:
    """Test alternating rank-r projection (r = 7, 8, 9) across ALL 4 mode flattenings
    simultaneously on the FULL 3,537-parameter NON-SYMMETRIC GQ(2,4) 4-tensor space!"""
    # Enumerate all 3,537 clique 4-tuples
    clq4 = []
    for v in range(27):
        clq4.append((v, v, v, v))
    for a, b, c in lines:
        for pt in itertools.product((a, b, c), repeat=4):
            if len(set(pt)) >= 2:
                clq4.append(pt)
    assert len(clq4) == 3537
    pts = np.array(clq4, dtype=np.int32)  # (3537, 4)

    # Active column maps for each mode (same set of 1107 clique triples!)
    col_map: dict[tuple[int, int, int], int] = {}
    for v in range(27):
        col_map[(v, v, v)] = v
    c_idx = 27
    for a, b, c in lines:
        for trip in itertools.product((a, b, c), repeat=3):
            if len(set(trip)) >= 2:
                col_map[trip] = c_idx
                c_idx += 1
    assert c_idx == 1107

    mode_r = [pts[:, m].copy() for m in range(4)]
    mode_c = [
        np.array([col_map[(int(p[0]), int(p[1]), int(p[2]))] for p in np.delete(pts, m, axis=1)], dtype=np.int32)
        for m in range(4)
    ]

    out = {}
    for target_r in (7, 8, 9):
        best_max_tail = 1e9
        best_info = {}
        for mode_diag in ("unit_diag", "free_diag_ge_0.5"):
            for seed in range(4):
                rng = np.random.default_rng(25200 + 100 * target_r + seed)
                vals = rng.normal(0.0, 0.5, size=3537)
                vals[:27] = 1.0
                for _it in range(350):
                    # Average rank-r projections across all 4 modes!
                    v_acc = np.zeros(3537, dtype=np.float64)
                    for m in range(4):
                        M = np.zeros((27, 1107), dtype=np.float64)
                        M[mode_r[m], mode_c[m]] = vals
                        U, s, Vt = np.linalg.svd(M, full_matrices=False)
                        M_r = (U[:, :target_r] * s[:target_r][None, :]) @ Vt[:target_r, :]
                        v_acc += M_r[mode_r[m], mode_c[m]]
                    vals = 0.25 * v_acc
                    if mode_diag == "unit_diag":
                        vals[:27] = 1.0
                    else:
                        d = vals[:27]
                        sgn = np.where(d >= 0, 1.0, -1.0)
                        vals[:27] = np.where(np.abs(d) < 0.5, sgn * 0.5, d)
                # Evaluate all 4 mode tails
                tails = []
                svs_all = []
                for m in range(4):
                    M = np.zeros((27, 1107), dtype=np.float64)
                    M[mode_r[m], mode_c[m]] = vals
                    s = np.linalg.svd(M, compute_uv=False)
                    tails.append(float(np.linalg.norm(s[target_r:]) / max(float(np.linalg.norm(s)), 1e-15)))
                    svs_all.append([round(float(x), 5) for x in s[:10]])
                mt = max(tails)
                if mt < best_max_tail:
                    best_max_tail = mt
                    best_info = {
                        "mode_diag": mode_diag,
                        "seed": seed,
                        "max_rel_tail": round(mt, 8),
                        "mode_tails": [round(t, 8) for t in tails],
                        "mode0_top_svs": svs_all[0],
                    }
        out[f"rank_{target_r}"] = best_info
        print(
            f"  [NonSym AltProj r={target_r}] max_rel_tail={best_max_tail:.6e}, "
            f"mode_tails={best_info['mode_tails']}, svs={best_info['mode0_top_svs']}",
            flush=True,
        )
    return out


def main() -> int:
    A27, lines = build_g27_and_lines()
    print("=== 1. Single-Line Symmetric Algebra (L = {0,1,2}) ===")
    sym_alg = test_single_line_symmetric_algebra()
    for k, v in sym_alg.items():
        print(f"  {k:22s}: {v}")

    print("\n=== 2. Single-Line Non-Symmetric Algebra (L = {0,1,2}) ===")
    nsym_alg = test_single_line_nonsymmetric_algebra()
    for k, v in nsym_alg.items():
        print(f"  {k:28s}: {v}")

    print("\n=== 3. Symmetric 567-Param AltProj on GQ(2,4) ===")
    sym_ap = probe_symmetric_low_rank_altproj(lines)

    print("\n=== 4. Non-Symmetric 3537-Param AltProj on GQ(2,4) ===")
    nsym_ap = probe_nonsymmetric_low_rank_altproj(lines)

    out = {
        "single_line_sym": sym_alg,
        "single_line_nonsym": nsym_alg,
        "sym_altproj": sym_ap,
        "nonsym_altproj": nsym_ap,
    }
    out_path = Path(__file__).resolve().parents[1] / "data" / "t4_line_algebra_probe.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {out_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
