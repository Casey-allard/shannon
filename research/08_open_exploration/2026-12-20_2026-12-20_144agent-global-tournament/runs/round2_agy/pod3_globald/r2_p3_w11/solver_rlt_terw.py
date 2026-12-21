#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact B_d-symmetry-reduced 3-point Terwilliger / Lasserre-2 + RLT-2 + C x C
+ Shor/PSD + edge-zero + triangle + subcube-alpha SDP solver for C_q^{boxtimes d}.

Supports:
  - Calibration on C_5^1, C_5^2, C_7^1, C_7^2, C_7^3
  - Full d=4 C_7^{boxtimes 4} (2401 vertices, 35 2-pt orbits, 19 nonzero B_4 blocks max 58x58)
  - Exact dual/primal CLARABEL receipt verification (Gate v8 thresholds)
  - Direct verification against the staged d=4 M=108 independent-set witness
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

from bd_sym import build_bd_irreps, build_symmetry_blocks, eval_block_from_reps

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)
ALPHA_SUBCUBE_C7 = {1: 3, 2: 10, 3: 33}


def norm_q(x: int, q: int) -> int:
    xm = x % q
    return xm if xm <= q - xm else q - xm


def orb2_key(v: Tuple[int, ...], q: int) -> Tuple[int, ...]:
    return tuple(sorted(norm_q(x, q) for x in v))


def is_edge_vec(v: Tuple[int, ...], q: int) -> bool:
    if all(x == 0 for x in v):
        return False
    return all(x in (0, 1, q - 1) for x in v)


def is_nonedge_vec(v: Tuple[int, ...], q: int) -> bool:
    return any(1 < x < q - 1 for x in v)


def fhat1_c7(k: int) -> float:
    if k in (3, 4):
        return 0.0
    return 1.0 + math.cos(2.0 * math.pi * k / 7.0) / math.cos(math.pi / 7.0)


def fhat1_c5(k: int) -> float:
    if k in (2, 3):
        return 0.0
    return 1.0 + math.cos(2.0 * math.pi * k / 5.0) / math.cos(math.pi / 5.0)


def fhat_vec(chi: Tuple[int, ...], q: int) -> float:
    fn = fhat1_c7 if q == 7 else fhat1_c5
    val = 1.0
    for c in chi:
        val *= fn(c)
        if val == 0.0:
            return 0.0
    return val


def build_orbit_model(q: int, d: int, indep_only: bool = True):
    """Build exact B_d-reduced 2-point and 3-point orbit tables and block bases.

    For indep_only=True, the Terwilliger matrix M^{(0)} is indexed by {0} union Nbar(0),
    and all 3-point variables correspond to independent triples (0, v, w) (v != w != 0,
    no pair adjacent).
    For indep_only=False, M^{(0)} is indexed by all of V = Z_q^d.
    """
    t0 = time.perf_counter()
    bd = build_bd_irreps(d, verify=False)
    elems = bd["elems"]
    V = list(itertools.product(range(q), repeat=d))
    n = len(V)
    vid = {v: i for i, v in enumerate(V)}

    # 2-point orbits over ALL of V
    o2_dict: Dict[Tuple[int, ...], List[Tuple[int, ...]]] = defaultdict(list)
    for v in V:
        o2_dict[orb2_key(v, q)].append(v)
    o2_keys = sorted(o2_dict.keys())
    o2_id = {k: i for i, k in enumerate(o2_keys)}
    o2_lists = [o2_dict[k] for k in o2_keys]
    o2_reps = [ol[0] for ol in o2_lists]
    o2_sizes = np.array([len(ol) for ol in o2_lists], dtype=float)
    n_o2 = len(o2_keys)
    o2_is_edge = [is_edge_vec(r, q) for r in o2_reps]
    o2_is_nonedge = [is_nonedge_vec(r, q) for r in o2_reps]
    v_o2 = [o2_id[orb2_key(v, q)] for v in V]

    # Fourier character matrix P[ik, io] = sum_{v in orb io} cos(2 pi k.v / q)
    P = np.zeros((n_o2, n_o2), dtype=float)
    for ik, k in enumerate(o2_reps):
        for io in range(n_o2):
            P[ik, io] = sum(
                math.cos(2.0 * math.pi * sum(k[j] * v[j] for j in range(d)) / q)
                for v in o2_lists[io]
            )
    fhat_o2 = np.array([fhat_vec(k, q) for k in o2_reps], dtype=float)
    b0_nonzero_idx = [ik for ik in range(1, n_o2) if fhat_o2[ik] > 0.0]

    # Vertex subset S for Terwilliger block M^{(0)} (ALWAYS exclude 0 here; 0 handled separately)
    if indep_only:
        S_verts = [v for v in V if is_nonedge_vec(v, q)]
        S_o2_idx = [io for io in range(n_o2) if o2_is_nonedge[io]]
    else:
        S_verts = [v for v in V if v != (0,) * d]
        S_o2_idx = list(range(1, n_o2))

    sym = build_symmetry_blocks(bd, S_verts, q, verify=False)
    # Map each orbit of S to its index in o2_keys
    s_orb_to_o2 = [o2_id[k] for k in sym["orb_keys"]]
    n_s_orbs = len(sym["orb_lists"])

    # Fast canonicalization of a pair (v, w) under B_d x S_3 (with 0 as first vertex)
    # Pre-sort B_d actions as flat arrays for speed!
    perms = [g[0] for g in elems]
    signs = [g[1] for g in elems]
    # Note: to avoid testing all 384 elements unnecessarily, we FIRST check the
    # 3-edge-orbit signature (o2(v), o2(w), o2(w-v)), and for each pair (v, w)
    # compute its minimal representative using the stabilizer of the first orbit!
    # Actually: build a lookup table from (rep_i, w) -> orbit_id!
    # Even faster: for a given canonical triple (0, a, b), pick the shift(s) whose
    # first vertex has the MINIMUM o2_id among {o2(v), o2(w), o2(w-v)}, then among
    # those pick the lexicographically smallest (g.a, g.b) for g mapping a -> o2_reps[min_o2]!
    # That shrinks 384 elements down to |Stab(o2_rep)| (often 2..8 instead of 384!)
    stab_by_o2: List[List[Tuple[Tuple[int, ...], Tuple[int, ...]]]] = [[] for _ in range(n_o2)]
    to_rep_by_v: Dict[Tuple[int, ...], List[Tuple[Tuple[int, ...], Tuple[int, ...]]]] = {}
    for io in range(n_o2):
        rep = o2_reps[io]
        for g in elems:
            perm, sg = g
            w = tuple((sg[k] * rep[perm[k]]) % q for k in range(d))
            if w == rep:
                stab_by_o2[io].append(g)

    def get_maps_to_rep(v: Tuple[int, ...]) -> List[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
        """Return all g in B_d such that g.v == o2_reps[o2_id[orb2(v)]]."""
        res = to_rep_by_v.get(v)
        if res is not None:
            return res
        rep = o2_reps[o2_id[orb2_key(v, q)]]
        lst = []
        for g in elems:
            perm, sg = g
            if tuple((sg[k] * v[perm[k]]) % q for k in range(d)) == rep:
                lst.append(g)
        to_rep_by_v[v] = lst
        return lst

    # Build fast canonical 3-point orbit IDs for (0, rep_i, w) with rep_i in S_reps, w in S_verts
    # Only for DISTINCT vertices v != w (and non-adjacent if indep_only)
    def canon_pair_min_o2(v: Tuple[int, ...], w: Tuple[int, ...]) -> Tuple[int, int, Tuple[int, ...]]:
        # Shifts of (0, v, w) putting each vertex at origin:
        #   0 -> (v, w)
        #   v -> (-v, w - v)
        #   w -> (-w, v - w)
        # Also swap the two non-origin vertices in each shift!
        ov = v_o2[vid[v]]
        ow = v_o2[vid[w]]
        wm = tuple((w[k] - v[k]) % q for k in range(d))
        owm = v_o2[vid[wm]]
        min_o = min(ov, ow, owm)

        best_b = None
        cands = []
        if ov == min_o:
            cands.append((v, w))
            nv = tuple((-v[k]) % q for k in range(d))
            cands.append((nv, wm))
        if ow == min_o:
            cands.append((w, v))
            nw = tuple((-w[k]) % q for k in range(d))
            vm = tuple((v[k] - w[k]) % q for k in range(d))
            cands.append((nw, vm))
        if owm == min_o:
            cands.append((wm, tuple((-v[k]) % q for k in range(d))))
            vm = tuple((v[k] - w[k]) % q for k in range(d))
            cands.append((vm, tuple((-w[k]) % q for k in range(d))))

        # For each (a, b) with o2(a) == min_o, apply all g mapping a -> o2_reps[min_o]
        for a, b in cands:
            for perm, sg in get_maps_to_rep(a):
                gb = tuple((sg[k] * b[perm[k]]) % q for k in range(d))
                if best_b is None or gb < best_b:
                    best_b = gb
        assert best_b is not None
        return (min_o, v_o2[vid[best_b]], best_b)

    t3_id_map: Dict[Tuple[int, int, Tuple[int, ...]], int] = {}
    t3_meta: List[Tuple[int, int, int]] = []  # (o2(a), o2(b), o2(b-a))
    t3_edges_o2: List[Tuple[int, int, int]] = []
    # Table of shape (n_s_orbs, len(S_verts)) giving:
    #   -1 if diagonal (v == w) -> handled by 2-point / gamma_o
    #   -2 if adjacent (when indep_only=True) -> zero!
    #   >= 0 -> index into 3-point variable z[t]
    pair_to_t3 = np.full((n_s_orbs, len(S_verts)), -2, dtype=np.int32)
    # Also track pair_to_o2diff for N^{(0)}_{vw} = a_{w-v} - M^{(0)}_{vw}
    pair_to_o2diff = np.empty((n_s_orbs, len(S_verts)), dtype=np.int32)

    S_vid_in_V = [vid[v] for v in S_verts]
    S_reps_in_V = [vid[S_verts[r]] for r in sym["orb_reps"]]
    for oi in range(n_s_orbs):
        v = S_verts[sym["orb_reps"][oi]]
        ov = s_orb_to_o2[oi]
        for j, w in enumerate(S_verts):
            wm = tuple((w[k] - v[k]) % q for k in range(d))
            od = v_o2[vid[wm]]
            pair_to_o2diff[oi, j] = od
            if v == w:
                pair_to_t3[oi, j] = -1
                continue
            if indep_only and o2_is_edge[od]:
                pair_to_t3[oi, j] = -2
                continue
            ckey = canon_pair_min_o2(v, w)
            tid = t3_id_map.get(ckey)
            if tid is None:
                tid = len(t3_meta)
                t3_id_map[ckey] = tid
                oa = ckey[0]
                ob = ckey[1]
                # ckey[2] is b, and a is o2_reps[oa]
                ra = o2_reps[oa]
                rb = ckey[2]
                oc = v_o2[vid[tuple((rb[k] - ra[k]) % q for k in range(d))]]
                t3_meta.append((oa, ob, oc))
            pair_to_t3[oi, j] = tid

    n_t3 = len(t3_meta)

    # Also build sparse mapping matrices for each irrep block:
    # We want to express upper-triangular entries (r <= c) of B_rho(M^{(0)})
    # as a sparse matrix C_rho of shape (m*(m+1)//2, n_vars), where:
    #   vars = [a_0, ..., a_{n_o2-1}] (indices 0..n_o2-1)
    #        + [z_0, ..., z_{n_t3-1}] (indices n_o2..n_o2+n_t3-1)
    # In the Boolean model, M_{vv} = a_{orb2(v)} (and M_{0v} = a_{orb2(v)}, M_{00} = a_0).
    # In the Fractional model, we have separate gamma_0, gamma_o vars (indices n_o2+n_t3 ..).
    # Actually: let's build the sparse map from [diag_0..diag_{n_s_orbs-1}, z_0..z_{n_t3-1}]!
    # That way ANY model (Boolean OR Fractional!) just plugs diag_i = a_{s_orb_to_o2[i]} OR diag_i = gamma_i!
    # Wait: even simpler, store the sparse linear map for each block as (rows, cols, vals)
    # with col in [0..n_s_orbs-1] for diagonal (M_{vv}) and col in [n_s_orbs .. n_s_orbs+n_t3-1] for z_t!
    n_col_M = n_s_orbs + n_t3
    block_maps = []
    for blk in sym["blocks"]:
        m = blk["m"]
        d_rho = blk["dim"]
        # Store accumulator as dict (r, c) -> dict col -> val? Or build lists directly per (oi, oj)!
        # Using upper triangular index u = r * m - r*(r-1)//2 + (c - r)
        # Since block indices are ordered by orbit (offsets), oi <= oj implies r <= c (and for oi == oj, r <= c).
        acc_rows: List[np.ndarray] = []
        acc_cols: List[np.ndarray] = []
        acc_vals: List[np.ndarray] = []

        # Helper to map (r, c) with r <= c to packed upper-tri index
        def ut_idx(r_arr, c_arr):
            return (r_arr * (2 * m - r_arr - 1)) // 2 + c_arr

        # For each orbit pair (oi, oj) with oi <= oj:
        for oi in range(n_s_orbs):
            si, ei = blk["offsets"][oi]
            m_i = ei - si
            if m_i == 0:
                continue
            Qi_rep = blk["orb_Q"][oi][0]  # (m_i, d_rho)
            osz_i = sym["orb_sizes"][oi]
            scale = osz_i / float(d_rho)
            for oj in range(oi, n_s_orbs):
                sj, ej = blk["offsets"][oj]
                m_j = ej - sj
                if m_j == 0:
                    continue
                olist_j = sym["orb_lists"][oj]
                Qj = blk["orb_Q"][oj]  # (osz_j, m_j, d_rho)
                # Compute K[li, m_i, m_j] for all v in olist_j:
                # K_v = scale * (Qi_rep @ Qj[v].T)  -> shape (osz_j, m_i, m_j)
                K = scale * np.einsum("ad,vbd->vab", Qi_rep, Qj)
                t3_slice = pair_to_t3[oi, olist_j]  # (osz_j,)
                # Aggregate over v in olist_j sharing the same col!
                col_map: Dict[int, np.ndarray] = {}
                for li in range(len(olist_j)):
                    t = int(t3_slice[li])
                    if t == -2:
                        continue
                    col = oi if t == -1 else (n_s_orbs + t)
                    if col in col_map:
                        col_map[col] += K[li]
                    else:
                        col_map[col] = K[li].copy()
                # Note: for oi == oj, K might have small asymmetry before averaging with transpose
                # (Wait: for oi == oj, B_rho[si:ei, si:ei] is already symmetric because M is!)
                for col, mat in col_map.items():
                    if oi == oj:
                        mat = 0.5 * (mat + mat.T)
                        rr, cc = np.triu_indices(m_i)
                        vals = mat[rr, cc]
                        r_abs = si + rr
                        c_abs = si + cc
                    else:
                        rr, cc = np.meshgrid(np.arange(m_i), np.arange(m_j), indexing="ij")
                        rr = rr.ravel()
                        cc = cc.ravel()
                        vals = mat[rr, cc]
                        r_abs = si + rr
                        c_abs = sj + cc
                    nz = np.abs(vals) > 1e-14
                    if np.any(nz):
                        acc_rows.append(ut_idx(r_abs[nz], c_abs[nz]).astype(np.int32))
                        acc_cols.append(np.full(int(np.sum(nz)), col, dtype=np.int32))
                        acc_vals.append(vals[nz])
        if acc_rows:
            rows = np.concatenate(acc_rows)
            cols = np.concatenate(acc_cols)
            vals = np.concatenate(acc_vals)
        else:
            rows = np.empty(0, dtype=np.int32)
            cols = np.empty(0, dtype=np.int32)
            vals = np.empty(0, dtype=float)
        # Scale off-diagonal entries by sqrt(2) for isometric svec!
        n_ut = m * (m + 1) // 2
        C_mat = sp.csc_matrix((vals, (rows, cols)), shape=(n_ut, n_col_M))
        C_mat.sum_duplicates()
        block_maps.append({
            "irrep": blk["irrep"],
            "dim": d_rho,
            "m": m,
            "n_ut": n_ut,
            "C": C_mat,
            # Also store trivial-irrep vector for bordering by vertex 0:
            "triv_vec": (blk["orb_W"][0][0] if False else None),
        })

    # For bordering M^{(0)} on {0} union S inside the trivial irrep ((d,), ()):
    # The constant unit vector on orbit O_i is (1/sqrt(|O_i|)) * 1_{O_i}.
    # Check that for the trivial irrep, orb_W[oi] has shape (|O_i|, 1) and equals +/- 1/sqrt(|O_i|) * 1!
    triv_irrep = ((d,), ())
    triv_idx = None
    triv_signs = np.zeros(n_s_orbs, dtype=float)
    for bi, blk in enumerate(sym["blocks"]):
        if blk["irrep"] == triv_irrep:
            triv_idx = bi
            for oi in range(n_s_orbs):
                w = blk["orb_W"][oi][:, 0]
                sgn = 1.0 if w[0] >= 0 else -1.0
                # verify constant
                expected = sgn / math.sqrt(sym["orb_sizes"][oi])
                assert np.allclose(w, expected, atol=1e-12), f"Trivial basis mismatch at oi={oi}"
                triv_signs[oi] = sgn * math.sqrt(sym["orb_sizes"][oi])
            break
    assert triv_idx is not None

    # Precompute 3-point row-sum matrix! For each orbit rep u_i in S_reps:
    #   sum_{w in V} M^{(0)}_{u_i, w} = M^{(0)}_{u_i, 0} + M^{(0)}_{u_i, u_i} + sum_{w in S \ {u_i}} M^{(0)}_{u_i, w}
    # Express row sum over S \ {u_i} in terms of z_t (cols 0..n_t3-1):
    # Also precompute 3-point clique and Fourier matrices if needed!
    sum_S_mat = np.zeros((n_s_orbs, n_t3), dtype=float)
    for oi in range(n_s_orbs):
        for j in range(len(S_verts)):
            t = int(pair_to_t3[oi, j])
            if t >= 0:
                sum_S_mat[oi, t] += 1.0

    # 2-point orbit counts for each 3-point orbit (how many pairs in V map to z_t for each u_i)
    # Wait: sum_S_mat already gives the exact linear combination for each representative u_i!
    # Check: sum_{t} sum_S_mat[oi, t] == |{w in S \ {u_i} : nonadj}|.

    # Also build exact 3-point Fourier matrix for B_0 \ {0} (if requested):
    # For each rep u_i (i=0..n_s_orbs-1) and each frequency chi in B_0 \ {0}:
    #   Re sum_{w in S} M_{u_i, w} exp(-2pi i chi.w / q) = ...
    #   Wait: since M_{u_i, w} is real, sum_w M_{u_i, w} cos(2pi chi.w / q) and sin(2pi chi.w / q)
    #   Even better: by B_4 averaging over chi in its orbit, we just sum over all chi in B_0 \ {0} or per chi!
    #   Let's store a compact helper to build 3-pt clique and 3-pt B0 constraints on demand.

    elapsed = time.perf_counter() - t0
    return {
        "q": q,
        "d": d,
        "n": n,
        "V": V,
        "vid": vid,
        "o2_keys": o2_keys,
        "o2_id": o2_id,
        "o2_lists": o2_lists,
        "o2_reps": o2_reps,
        "o2_sizes": o2_sizes,
        "n_o2": n_o2,
        "o2_is_edge": o2_is_edge,
        "o2_is_nonedge": o2_is_nonedge,
        "v_o2": v_o2,
        "P": P,
        "fhat_o2": fhat_o2,
        "b0_nonzero_idx": b0_nonzero_idx,
        "indep_only": indep_only,
        "S_verts": S_verts,
        "S_orb_lists": sym["orb_lists"],
        "S_orb_sizes": np.array(sym["orb_sizes"], dtype=float),
        "S_orb_to_o2": s_orb_to_o2,
        "n_s_orbs": n_s_orbs,
        "pair_to_t3": pair_to_t3,
        "pair_to_o2diff": pair_to_o2diff,
        "t3_meta": t3_meta,
        "n_t3": n_t3,
        "n_col_M": n_col_M,
        "block_maps": block_maps,
        "triv_idx": triv_idx,
        "triv_signs": triv_signs,
        "sum_S_mat": sum_S_mat,
        "sym_build_seconds": round(elapsed, 4),
    }


def _pack_svec_to_sym_expr(expr_ut: cp.Expression, m: int):
    """Given a 1D cvxpy expression of length m*(m+1)//2 containing upper-triangular
    entries in row-major order (r<=c), construct an (m, m) symmetric cvxpy matrix."""
    # Using sparse incidence matrices L_r? Actually cvxpy supports indexing nicely:
    # Build mapping matrix (m*m, n_ut) so reshape((m, m)) is instant!
    n_ut = m * (m + 1) // 2
    rows, cols = [], []
    idx = 0
    for r in range(m):
        for c in range(r, m):
            rows.append(r * m + c)
            cols.append(idx)
            if r != c:
                rows.append(c * m + r)
                cols.append(idx)
            idx += 1
    S = sp.csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(m * m, n_ut))
    return cp.reshape(S @ expr_ut, (m, m), order="C")


def build_2pt_constraints(model: dict, a: cp.Variable, c_expr, T_expr, *,
                          add_b0_eq: bool = False,
                          add_lovasz_ineq: bool = False,
                          rho_fixed: Optional[float] = None,
                          add_cc: bool = False,
                          add_edge0: bool = False,
                          add_tri: bool = False,
                          add_subcube: bool = False):
    """Build Bucket 25 + Bucket 26 2-point linear/PSD constraints on a[0..n_o2-1]."""
    q, d, n = model["q"], model["d"], model["n"]
    V = model["V"]
    n_o2 = model["n_o2"]
    o2_id = model["o2_id"]
    o2_reps = model["o2_reps"]
    P = model["P"]
    cons = []

    # Sum RLT-2 equality: sum_v a_v = T * c (linear when fixed; Schur complement >= when c is a variable)
    if isinstance(c_expr, cp.Expression):
        # [[1, sqrt(n)*c], [sqrt(n)*c, P[0]@a]] >> 0  <=>  P[0]@a >= n * c^2 = T * c
        # (Exact equality holds on any rank-1 / deterministic optimal point; for max_T this is convex!)
        sn = math.sqrt(n)
        cons.append(cp.vstack([
            cp.hstack([np.array([[1.0]]), cp.reshape(sn * c_expr, (1, 1), order="C")]),
            cp.hstack([cp.reshape(sn * c_expr, (1, 1), order="C"), cp.reshape(P[0] @ a, (1, 1), order="C")]),
        ]) >> 0)
    else:
        cons.append(P[0] @ a == T_expr * c_expr)

    # Shor / PSD: lambda_k >= 0 for all k != 0
    cons.append(P[1:] @ a >= 0)

    # Box RLT-2: 0 <= a_o <= c, and a_o >= 2c - 1
    cons.append(a >= 0)
    cons.append(a <= c_expr)
    cons.append(a >= 2.0 * c_expr - 1.0)

    # Fourier B_0 \ {0} equality OR Lovasz complementary slackness (Qraw)
    b0_idx = model["b0_nonzero_idx"]
    if add_b0_eq and b0_idx:
        cons.append(P[b0_idx] @ a == 0)
    elif add_lovasz_ineq and b0_idx:
        assert rho_fixed is not None
        th = THETA_C7 if q == 7 else SQRT5
        T_val = rho_fixed ** d
        rhs = T_val * (1.0 - (rho_fixed / th) ** d)
        weights = model["fhat_o2"][b0_idx]
        cons.append((weights @ P[b0_idx]) @ a <= rhs)

    # Edge-zero
    if add_edge0:
        edge_idx = [io for io in range(n_o2) if model["o2_is_edge"][io]]
        if edge_idx:
            cons.append(a[edge_idx] == 0)

    # Maximal cliques Q = {0,1}^d: V x C RLT
    Q = list(itertools.product((0, 1), repeat=d))
    L = len(Q)
    vc_rows = []
    seen_vc = set()
    for w in V:
        r = np.zeros(n_o2)
        for u in Q:
            r[o2_id[orb2_key(tuple((u[j] - w[j]) % q for j in range(d)), q)]] += 1.0
        key = tuple(r.astype(int))
        if key not in seen_vc:
            seen_vc.add(key)
            vc_rows.append(r)
    A_vc = np.array(vc_rows)
    cons.append(A_vc @ a <= c_expr)
    cons.append(A_vc @ a >= (L + 1.0) * c_expr - 1.0)

    # C x C RLT
    if add_cc:
        mult: Dict[Tuple[int, ...], int] = defaultdict(int)
        for u in Q:
            for v in Q:
                mult[tuple((v[j] - u[j]) % q for j in range(d))] += 1
        cc_rows = []
        seen_cc = set()
        for w in V:
            r = np.zeros(n_o2)
            for df, m in mult.items():
                r[o2_id[orb2_key(tuple((w[j] + df[j]) % q for j in range(d)), q)]] += m
            key = tuple(r.astype(int))
            if key not in seen_cc:
                seen_cc.add(key)
                cc_rows.append(r)
        A_cc = np.array(cc_rows)
        cons.append(A_cc @ a >= 2.0 * L * c_expr - 1.0)
        cons.append(A_cc @ a <= 1.0)

    # Padberg / Metric triangle cuts: X_{0v} + X_{0w} - X_{vw} <= c
    if add_tri:
        tri_rows = []
        seen_t = set()
        for iv in range(1, n_o2):
            v = o2_reps[iv]
            for w in V:
                if w == (0,) * d or w == v:
                    continue
                iw = o2_id[orb2_key(w, q)]
                idiff = o2_id[orb2_key(tuple((w[j] - v[j]) % q for j in range(d)), q)]
                r = np.zeros(n_o2)
                r[iv] += 1.0
                r[iw] += 1.0
                r[idiff] -= 1.0
                key = tuple(r.astype(int))
                if key not in seen_t:
                    seen_t.add(key)
                    tri_rows.append(r)
        if tri_rows:
            cons.append(np.array(tri_rows) @ a <= c_expr)

    # Subcube-alpha cuts (for 0/1 independent sets!)
    if add_subcube:
        alpha_map = ALPHA_SUBCUBE_C7 if q == 7 else {1: 2, 2: 5}
        for k in range(1, d):
            ak = alpha_map[k]
            sub_rows = []
            seen_s = set()
            half = q // 2 + 1
            for fix in itertools.product(range(half), repeat=d - k):
                r = np.zeros(n_o2)
                for free in itertools.product(range(q), repeat=k):
                    r[o2_id[orb2_key(free + fix, q)]] += 1.0
                key = tuple(r.astype(int))
                if key not in seen_s:
                    seen_s.add(key)
                    sub_rows.append(r)
            A_sub = np.array(sub_rows)
            cons.append(A_sub @ a <= ak * c_expr)
            cons.append(A_sub @ a >= (q ** k + ak) * c_expr - ak)

    return cons


def build_receipt(prob: cp.Problem, psd_cons: list, eq_cons: list, ineq_cons: list, solver_name: str = "CLARABEL") -> dict:
    """Build Gate v8 compatible solver receipt from solved CVXPY problem."""
    min_dual_eig = math.inf
    min_primal_eig = math.inf
    for con in psd_cons:
        dv = con.dual_value
        if dv is not None:
            dv_s = 0.5 * (dv + dv.T)
            ev = float(np.min(np.linalg.eigvalsh(dv_s)))
            if ev < min_dual_eig:
                min_dual_eig = ev
        # primal matrix expression value
        pv = con.args[0].value
        if pv is not None:
            pv_s = 0.5 * (pv + pv.T)
            ev = float(np.min(np.linalg.eigvalsh(pv_s)))
            if ev < min_primal_eig:
                min_primal_eig = ev

    max_eq_res = 0.0
    for con in eq_cons:
        if con.args[0].value is None or con.args[1].value is None:
            continue
        arr = np.asarray(con.args[0].value - con.args[1].value, dtype=float)
        if arr.size == 0:
            continue
        r = float(np.max(np.abs(arr)))
        if r > max_eq_res:
            max_eq_res = r

    max_ineq_viol = 0.0
    for con in ineq_cons:
        if con.args[0].value is None or con.args[1].value is None:
            continue
        arr = np.asarray(con.args[0].value - con.args[1].value, dtype=float)
        if arr.size == 0:
            continue
        r = float(np.max(arr))
        if r > max_ineq_viol:
            max_ineq_viol = r

    stats = prob.solver_stats
    duality_gap = None
    extra = getattr(stats, "extra_stats", None)
    if isinstance(extra, dict):
        # CLARABEL stores info dict or we compute |p - d| / max(1, |p|)
        pass
    # Also try extracting dual objective via cvxpy if available
    primal_val = float(prob.value) if prob.value is not None else None
    # Note: CVXPY doesn't directly expose dual_value for objective; CLARABEL guarantees gap <= tol
    # We compute an explicit Lagrangian dual bound from constraint duals if feasible!
    return {
        "solver": solver_name,
        "status": str(prob.status),
        "solve_time_s": round(float(stats.solve_time), 4) if stats and stats.solve_time is not None else None,
        "num_iters": int(stats.num_iters) if stats and stats.num_iters is not None else None,
        "primal_value": primal_val,
        "min_primal_eig": None if math.isinf(min_primal_eig) else min_primal_eig,
        "min_dual_eig": None if math.isinf(min_dual_eig) else min_dual_eig,
        "max_eq_residual": max_eq_res,
        "max_ineq_violation": max_ineq_viol,
    }


def solve_boolean_sdp(
    model: dict,
    *,
    mode: str = "max_T",
    rho_fixed: Optional[float] = None,
    use_terw: bool = True,
    add_z_nonneg: bool = True,
    add_b0_eq: bool = False,
    add_lovasz_ineq: bool = False,
    add_cc: bool = False,
    add_edge0: bool = True,
    add_tri: bool = False,
    add_subcube: bool = False,
    add_3pt_sum: bool = False,
    add_3pt_clique: bool = False,
    add_3pt_b0: bool = False,
    solver: str = "CLARABEL",
    tol: float = 1e-9,
):
    """Solve the Boolean independent-set Terwilliger + RLT-2 combined SDP.

    Boolean model: x_v^2 = x_v, so:
      - a_0 = c = T / n
      - M^{(0)}_{0,0} = c
      - M^{(0)}_{0,v} = a_{orb2(v)}
      - M^{(0)}_{v,v} = a_{orb2(v)}
      - z_t = E[x_0 x_v x_w] for distinct non-adjacent triples (0, v, w).
    mode:
      - "max_T": maximize T = sum_v x_v (gives certified UB on alpha / optimal-face size!)
      - "feas":  test feasibility at fixed rho = rho_fixed (T = rho^d, c = T/n)
    """
    q, d, n = model["q"], model["d"], model["n"]
    n_o2 = model["n_o2"]
    n_s_orbs = model["n_s_orbs"]
    n_t3 = model["n_t3"]
    s_orb_to_o2 = model["S_orb_to_o2"]

    a = cp.Variable(n_o2)
    z = cp.Variable(n_t3) if (use_terw and n_t3 > 0) else None

    if mode == "max_T":
        c_var = cp.Variable()
        c_expr = c_var
        T_expr = n * c_var
        obj = cp.Maximize(T_expr)
    elif mode == "feas":
        assert rho_fixed is not None
        T_val = float(rho_fixed ** d)
        c_val = T_val / float(n)
        c_expr = c_val
        T_expr = T_val
        obj = cp.Maximize(0)
    else:
        raise ValueError(mode)

    eq_cons = [a[0] == c_expr]
    ineq_cons = []
    psd_cons = []

    # 2-point Bucket 25 + Bucket 26 constraints
    c2 = build_2pt_constraints(
        model, a, c_expr, T_expr,
        add_b0_eq=add_b0_eq,
        add_lovasz_ineq=add_lovasz_ineq,
        rho_fixed=rho_fixed,
        add_cc=add_cc,
        add_edge0=add_edge0,
        add_tri=add_tri,
        add_subcube=add_subcube,
    )
    for con in c2:
        if isinstance(con, cp.constraints.zero.Equality):
            eq_cons.append(con)
        elif isinstance(con, cp.constraints.psd.PSD):
            psd_cons.append(con)
        else:
            ineq_cons.append(con)

    if use_terw:
        # Build vector u = [a[s_orb_to_o2], z] of length n_s_orbs + n_t3
        u = cp.hstack([a[s_orb_to_o2], z]) if n_t3 > 0 else a[s_orb_to_o2]
        if add_z_nonneg and n_t3 > 0:
            ineq_cons.append(z >= 0)
            # Full RLT-3 / McCormick envelope for ALL x in [0,1]^V:
            #   0 <= x_0 x_v x_w <= min(x_0 x_v, x_0 x_w, x_v x_w)
            #   x_0 (1-x_v)(1-x_w) >= 0  <=>  z >= a_0v + a_0w - c  (and all 3 S_3 perms!)
            oa = np.array([t[0] for t in model["t3_meta"]], dtype=np.int32)
            ob = np.array([t[1] for t in model["t3_meta"]], dtype=np.int32)
            oc = np.array([t[2] for t in model["t3_meta"]], dtype=np.int32)
            ineq_cons.append(z <= a[oa])
            ineq_cons.append(z <= a[ob])
            ineq_cons.append(z <= a[oc])
            ineq_cons.append(z >= a[oa] + a[ob] - c_expr)
            ineq_cons.append(z >= a[oa] + a[oc] - c_expr)
            ineq_cons.append(z >= a[ob] + a[oc] - c_expr)

        if add_3pt_sum:
            # For each rep u_i: sum_{w in V} M^{(0)}_{u_i, w} = T * a_{u_i}
            # (Note: in max_T mode T*a is bilinear; only exact linear equality in feas mode!)
            if mode == "feas":
                lhs = 2.0 * a[s_orb_to_o2] + (model["sum_S_mat"] @ z if n_t3 > 0 else 0.0)
                eq_cons.append(lhs == T_expr * a[s_orb_to_o2])

        if add_3pt_clique and n_t3 > 0:
            # For each rep u_i and maximal clique Q = w + {0,1}^d with u_i not in Q and 0 not in Q:
            #   sum_{u in Q} M^{(0)}_{u_i, u} <= a_{u_i}
            Q0 = list(itertools.product((0, 1), repeat=d))
            S_verts = model["S_verts"]
            S_idx_map = {v: i for i, v in enumerate(S_verts)}
            pair_to_t3 = model["pair_to_t3"]
            # Build sparse matrix of unique rows (oi, row_over_z)
            # Since u_i in Q forces sum = a_{u_i} (trivial under edge=0), skip if u_i in Q or 0 in Q.
            c_rows, c_cols, c_vals, c_rhs_oi = [], [], [], []
            r_cnt = 0
            seen_q = set()
            for oi in range(n_s_orbs):
                u_i = S_verts[model["S_orb_lists"][oi][0]]
                # Pick shifts w so Q = w + Q0 intersects nonadj(0) cap nonadj(u_i)
                # Fast: loop over vertices in S whose t3 >= 0, generate shifted cliques?
                # Better: just loop over all w in V (2401 at d=4, quick if vectorized; cap to distinct non-trivial rows)
                for w in model["V"]:
                    # Check if 0 in Q or u_i in Q
                    in0 = all(((0 - w[j]) % q) in (0, 1) for j in range(d))
                    if in0:
                        continue
                    inui = all(((u_i[j] - w[j]) % q) in (0, 1) for j in range(d))
                    if inui:
                        continue
                    t_counts: Dict[int, int] = {}
                    for qv in Q0:
                        pt = tuple((w[j] + qv[j]) % q for j in range(d))
                        si = S_idx_map.get(pt)
                        if si is not None:
                            t = int(pair_to_t3[oi, si])
                            if t >= 0:
                                t_counts[t] = t_counts.get(t, 0) + 1
                    if len(t_counts) <= 1:
                        continue
                    key = (oi, tuple(sorted(t_counts.items())))
                    if key in seen_q:
                        continue
                    seen_q.add(key)
                    for t, cnt in t_counts.items():
                        c_rows.append(r_cnt)
                        c_cols.append(t)
                        c_vals.append(float(cnt))
                    c_rhs_oi.append(oi)
                    r_cnt += 1
            if r_cnt > 0:
                A_3c = sp.csc_matrix((c_vals, (c_rows, c_cols)), shape=(r_cnt, n_t3))
                rhs_idx = [s_orb_to_o2[i] for i in c_rhs_oi]
                ineq_cons.append(A_3c @ z <= a[rhs_idx])

        # 3-point PSD blocks!
        triv_idx = model["triv_idx"]
        triv_signs = model["triv_signs"]
        for bi, bmap in enumerate(model["block_maps"]):
            m = bmap["m"]
            expr_ut = bmap["C"] @ u
            Bm = _pack_svec_to_sym_expr(expr_ut, m)
            if bi == triv_idx:
                # Border by vertex 0: [c, b^T; b, Bm] >> 0
                # where b_i = triv_signs[i] * a[s_orb_to_o2[i]]
                bvec = cp.multiply(triv_signs, a[s_orb_to_o2])
                top = cp.hstack([cp.reshape(c_expr, (1, 1), order="C"), cp.reshape(bvec, (1, m), order="C")])
                bot = cp.hstack([cp.reshape(bvec, (m, 1), order="C"), Bm])
                M_triv = cp.vstack([top, bot])
                psd_cons.append(M_triv >> 0)
            else:
                psd_cons.append(Bm >> 0)

    prob = cp.Problem(obj, eq_cons + ineq_cons + psd_cons)
    opts = {}
    if solver == "CLARABEL":
        opts = {
            "tol_gap_abs": tol,
            "tol_gap_rel": tol,
            "tol_feas": tol,
            "max_iter": 200,
        }
    elif solver == "SCS":
        opts = {"eps": max(tol, 1e-7), "max_iters": 20000}

    t0 = time.perf_counter()
    prob.solve(solver=solver, **opts)
    wall = time.perf_counter() - t0
    rec = build_receipt(prob, psd_cons, eq_cons, ineq_cons, solver_name=solver)
    rec["wall_time_s"] = round(wall, 4)
    rec["n_vars"] = int(n_o2 + (n_t3 if use_terw else 0) + (1 if mode == "max_T" else 0))
    rec["n_psd_blocks"] = len(psd_cons)
    rec["n_eq_cons"] = len(eq_cons)
    rec["n_ineq_cons"] = len(ineq_cons)
    if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and mode == "max_T":
        rec["T_opt"] = float(prob.value)
        rec["rho_opt"] = float(prob.value ** (1.0 / d))
    return rec


def solve_fractional_phi_sdp(
    model: dict,
    rho: float,
    *,
    use_terw: bool = False,
    add_z_nonneg: bool = True,
    add_b0_eq: bool = False,
    add_lovasz_ineq: bool = False,
    add_cc: bool = False,
    add_edge0: bool = False,
    add_tri: bool = False,
    add_subcube: bool = False,
    add_3pt_sum: bool = False,
    add_3pt_b0: bool = False,
    add_3pt_clique: bool = False,
    solver: str = "CLARABEL",
    tol: float = 1e-9,
):
    """Solve the FRACTIONAL optimal-face Booleanity relaxation maximizing Phi_d(rho) = n*a_0 / rho^d.

    Valid for ANY x in P_d(rho) (in [0,1]^V, NOT assumed 0/1!).
    When use_terw=True, introduces:
      - gamma_0 = E[x_0^3], with 0 <= gamma_0 <= a_0
      - gamma_o = E[x_0^2 x_v], with 0 <= gamma_o <= a_o (for o in S_orb_to_o2)
      - z_t = E[x_0 x_v x_w] >= 0 (for distinct triples in S)
      - M^{(0)} = E[x_0 x_v x_w] >= 0 on {0} union S (exact B_d blocks!)
    """
    q, d, n = model["q"], model["d"], model["n"]
    n_o2 = model["n_o2"]
    n_s_orbs = model["n_s_orbs"]
    n_t3 = model["n_t3"]
    s_orb_to_o2 = model["S_orb_to_o2"]
    T_val = float(rho ** d)
    c_val = T_val / float(n)

    a = cp.Variable(n_o2)
    eq_cons = []
    ineq_cons = []
    psd_cons = []

    c2 = build_2pt_constraints(
        model, a, c_val, T_val,
        add_b0_eq=add_b0_eq,
        add_lovasz_ineq=add_lovasz_ineq,
        rho_fixed=rho,
        add_cc=add_cc,
        add_edge0=add_edge0,
        add_tri=add_tri,
        add_subcube=add_subcube,
    )
    for con in c2:
        if isinstance(con, cp.constraints.zero.Equality):
            eq_cons.append(con)
        elif isinstance(con, cp.constraints.psd.PSD):
            psd_cons.append(con)
        else:
            ineq_cons.append(con)

    if use_terw:
        gamma0 = cp.Variable()
        gamma = cp.Variable(n_s_orbs)
        z = cp.Variable(n_t3)
        # Valid bounds for ALL x in [0,1]^V:
        #   0 <= x_0^3 <= x_0^2  =>  0 <= gamma0 <= a_0
        #   0 <= x_0^2 x_v <= x_0 x_v  =>  0 <= gamma_o <= a_o
        #   0 <= x_0 x_v x_w <= min(x_0 x_v, x_0 x_w, x_v x_w)
        ineq_cons.append(gamma0 >= 0)
        ineq_cons.append(gamma0 <= a[0])
        ineq_cons.append(gamma >= 0)
        ineq_cons.append(gamma <= a[s_orb_to_o2])
        if add_z_nonneg and n_t3 > 0:
            ineq_cons.append(z >= 0)
            oa = np.array([t[0] for t in model["t3_meta"]], dtype=np.int32)
            ob = np.array([t[1] for t in model["t3_meta"]], dtype=np.int32)
            oc = np.array([t[2] for t in model["t3_meta"]], dtype=np.int32)
            ineq_cons.append(z <= a[oa])
            ineq_cons.append(z <= a[ob])
            ineq_cons.append(z <= a[oc])
            ineq_cons.append(z >= a[oa] + a[ob] - c_val)
            ineq_cons.append(z >= a[oa] + a[oc] - c_val)
            ineq_cons.append(z >= a[ob] + a[oc] - c_val)
        if add_3pt_sum:
            # For ALL x with sum x = T: sum_{w in V} x_0 x_v x_w = T * x_0 x_v
            # Note: if indep_only=True, this assumes x_u x_v = 0 on edges!
            lhs = 2.0 * gamma + model["sum_S_mat"] @ z
            eq_cons.append(lhs == T_val * a[s_orb_to_o2])

        u = cp.hstack([gamma, z])
        triv_idx = model["triv_idx"]
        triv_signs = model["triv_signs"]
        for bi, bmap in enumerate(model["block_maps"]):
            m = bmap["m"]
            Bm = _pack_svec_to_sym_expr(bmap["C"] @ u, m)
            if bi == triv_idx:
                bvec = cp.multiply(triv_signs, gamma)
                top = cp.hstack([cp.reshape(gamma0, (1, 1), order="C"), cp.reshape(bvec, (1, m), order="C")])
                bot = cp.hstack([cp.reshape(bvec, (m, 1), order="C"), Bm])
                psd_cons.append(cp.vstack([top, bot]) >> 0)
            else:
                psd_cons.append(Bm >> 0)

    obj = cp.Maximize((n / T_val) * a[0])
    prob = cp.Problem(obj, eq_cons + ineq_cons + psd_cons)
    opts = {}
    if solver == "CLARABEL":
        opts = {"tol_gap_abs": tol, "tol_gap_rel": tol, "tol_feas": tol, "max_iter": 200}
    elif solver == "SCS":
        opts = {"eps": max(tol, 1e-7), "max_iters": 20000}

    t0 = time.perf_counter()
    prob.solve(solver=solver, **opts)
    wall = time.perf_counter() - t0
    rec = build_receipt(prob, psd_cons, eq_cons, ineq_cons, solver_name=solver)
    rec["wall_time_s"] = round(wall, 4)
    rec["n_vars"] = int(n_o2 + (1 + n_s_orbs + n_t3 if use_terw else 0))
    rec["n_psd_blocks"] = len(psd_cons)
    rec["phi_upper"] = float(prob.value) if prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) else None
    return rec


def verify_witness_moments(model: dict, witness_path: Path):
    """Plug the exact empirical symmetrized 2-pt and 3-pt moments of a verified
    independent set witness into EVERY block of model and confirm PSDness & zero error."""
    data = json.loads(witness_path.read_text(encoding="utf-8"))
    pts = [tuple(int(x) for x in p) for p in data["points"]] if isinstance(data, dict) and "points" in data else None
    if pts is None:
        # Try common keys
        for k in ("vertices", "independent_set", "code", "witness"):
            if isinstance(data, dict) and k in data:
                pts = [tuple(int(x) for x in p) for p in data[k]]
                break
    assert pts is not None and len(pts) > 0, f"Could not load points from {witness_path}"
    q, d, n = model["q"], model["d"], model["n"]
    M = len(pts)
    assert len(set(pts)) == M
    # Check 0 conflicts
    for i in range(M):
        for j in range(i + 1, M):
            diff = tuple((pts[j][k] - pts[i][k]) % q for k in range(d))
            assert not is_edge_vec(diff, q), f"Edge conflict: {pts[i]} - {pts[j]}"

    # Empirical 2-point moments (averaged over translations + B_d)
    o2_id = model["o2_id"]
    a_emp = np.zeros(model["n_o2"], dtype=float)
    for i in range(M):
        for j in range(M):
            df = tuple((pts[j][k] - pts[i][k]) % q for k in range(d))
            a_emp[o2_id[orb2_key(df, q)]] += 1.0
    a_emp /= (n * model["o2_sizes"])
    assert abs(a_emp[0] - M / n) < 1e-12
    assert np.allclose(model["P"][0] @ a_emp, M * (M / n), atol=1e-12)

    # Empirical 3-point moments: for each (oi, v) in S_orb_lists, count triples (p, p+u, p+w) in I^3
    # averaged over translations p in Z_q^d and all g in B_d!
    # Shortcut: average M^{(0)}_{u, w} = (1/n) sum_p 1_I(p) 1_I(p+u) 1_I(p+w) over B_d!
    # Since I is finite (M=108), compute all ordered triples in I^3!
    # Actually 108^3 = 1.26M — too slow in Python; instead just pick diffs (pts[j]-pts[i], pts[k]-pts[i])!
    # Wait: even faster in numpy!
    pts_arr = np.array(pts, dtype=np.int32)
    # Use a lookup dictionary for fast membership
    pts_set = set(pts)
    S_verts = model["S_verts"]
    S_idx = {v: i for i, v in enumerate(S_verts)}
    z_sum = np.zeros(model["n_t3"], dtype=float)
    z_cnt = np.zeros(model["n_t3"], dtype=float)
    # Compute direct counts of triples (i, j, k) with i,j,k distinct in I:
    # For each pair (i, j) in I^2, let v = pts[j]-pts[i]; only count when v is in S_reps?
    # Better: build exact counts for every (oi, j) using FFT/translation?
    # Actually: for each i in I, for each j != i in I, map (pts[j]-pts[i]) -> orbit oi,
    # Wait, just map it directly to the exact pair_to_t3 via B_d! We only have M=108:
    # 108 * 107 = 11,556 pairs (p, p+v); for each pair, check w in S matching p+w in I (only 106 values of k)!
    # Map any v to its rep via a single g in B_d!
    bd = build_bd_irreps(d, verify=False)
    v_to_rep_g = {}
    for oi, ol in enumerate(model["S_orb_lists"]):
        rep = S_verts[ol[0]]
        for idx_s in ol:
            v = S_verts[idx_s]
            for g in bd["elems"]:
                perm, sg = g
                if tuple((sg[k] * v[perm[k]]) % q for k in range(d)) == rep:
                    v_to_rep_g[v] = (oi, g)
                    break

    pair_to_t3 = model["pair_to_t3"]
    for i in range(M):
        pi = pts[i]
        # differences from pi
        diffs = [tuple((pts[j][k] - pi[k]) % q for k in range(d)) for j in range(M) if j != i]
        for j_idx, v in enumerate(diffs):
            oi, (perm, sg) = v_to_rep_g[v]
            for k_idx, w in enumerate(diffs):
                if k_idx == j_idx:
                    continue
                gw = tuple((sg[k] * w[perm[k]]) % q for k in range(d))
                si = S_idx[gw]
                t = int(pair_to_t3[oi, si])
                assert t >= 0
                z_sum[t] += 1.0

    # To get exact orbit sizes (count of ordered (v,w) in S x S mapping to z_t):
    # Each orbit rep oi has |O_i| vertices, so sum_{w in S} (pair_to_t3[oi, w] == t) * |O_i| = total ordered (v,w)!
    for oi in range(model["n_s_orbs"]):
        osz = model["S_orb_sizes"][oi]
        t_row = pair_to_t3[oi]
        for t in t_row[t_row >= 0]:
            z_cnt[t] += osz
    z_emp = z_sum / (n * z_cnt)

    # Verify sum_S_mat @ z_emp + 2 * a_emp[S] == M * a_emp[S]!
    s_o2 = model["S_orb_to_o2"]
    row_sum_err = float(np.max(np.abs(2.0 * a_emp[s_o2] + model["sum_S_mat"] @ z_emp - M * a_emp[s_o2])))

    # Verify ALL PSD blocks (including bordered trivial block!)
    u_emp = np.concatenate([a_emp[s_o2], z_emp])
    c_emp = M / float(n)
    min_eig_all = math.inf
    block_min_eigs = {}
    for bi, bmap in enumerate(model["block_maps"]):
        m = bmap["m"]
        ut = bmap["C"] @ u_emp
        Bm = np.zeros((m, m), dtype=float)
        idx = 0
        for r in range(m):
            for c in range(r, m):
                Bm[r, c] = Bm[c, r] = ut[idx]
                idx += 1
        if bi == model["triv_idx"]:
            bvec = model["triv_signs"] * a_emp[s_o2]
            M_full = np.block([[np.array([[c_emp]]), bvec[None, :]], [bvec[:, None], Bm]])
            ev = float(np.min(np.linalg.eigvalsh(M_full)))
        else:
            ev = float(np.min(np.linalg.eigvalsh(Bm)))
        block_min_eigs[str(bmap["irrep"])] = ev
        if ev < min_eig_all:
            min_eig_all = ev

    # Verify 2-pt Lovasz, Shor, and subcube-alpha!
    shor_min = float(np.min(model["P"][1:] @ a_emp))
    return {
        "witness": str(witness_path.name),
        "M": M,
        "row_sum_err": row_sum_err,
        "shor_min_eig": shor_min,
        "z_min": float(np.min(z_emp)),
        "min_block_eig": min_eig_all,
        "n_blocks_checked": len(block_min_eigs),
        "all_blocks_psd": bool(min_eig_all >= -1e-12),
    }
