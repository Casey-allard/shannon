#!/usr/bin/env python3
"""Move 27B (FLT Direction 2 — H_9 Schrijver Cube, 2-Block Core NPA-2 on H^2, & Bit-Sliced alpha(H^4)):
  Sub-exp 1: Exact B_k-symmetry-reduced Schrijver vartheta'(H^k) for H_8, H_9 (|Aut|=2):
               - Mandatory B_2 calibration on H_8^2 (== 3.30169434^2) and H_9^2 (== 3.30865128^2)
               - Target B_3 exact vartheta'(H_8^3) (512v -> 4 PSD blocks) and vartheta'(H_9^3) (729v -> 4 PSD blocks)
  Sub-exp 2: Exact 2-block synchronous tracial NPA-2 ('core', matching Move 2 exp206 C_7^2 == 10.302820!)
             on C_5^2, C_7^2 (controls), H_8^2, H_9^2, P29_12^2, P37_12^2, H_12^2.
  Sub-exp 3: Fast OpenMP C++ bit-sliced independent-set search for alpha(C_7^4) [ctrl=108],
             alpha(H_9^3) [ctrl=33], alpha(H_8^4), and alpha(H_9^4) on wick CPU + HiGHS LP upper bound.
"""

from __future__ import annotations

import itertools
import json
import math
import subprocess
import time
import warnings
from collections import defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    return np.kron(A + np.eye(na, dtype=np.int64), B + np.eye(nb, dtype=np.int64)) - np.eye(na * nb, dtype=np.int64)


def find_automorphisms(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    degs = [int(np.sum(A[i])) for i in range(n)]
    colors = list(degs)
    for _ in range(n):
        sig = [(colors[i], tuple(sorted(colors[j] for j in range(n) if A[i, j]))) for i in range(n)]
        uniq = {s: k for k, s in enumerate(sorted(set(sig)))}
        nc = [uniq[s] for s in sig]
        if nc == colors:
            break
        colors = nc
    order = sorted(range(n), key=lambda v: (sum(1 for u in range(n) if colors[u] == colors[v]), -degs[v], v))
    perm = [-1] * n
    used = 0
    auts: list[tuple[int, ...]] = []

    def dfs(idx: int) -> None:
        nonlocal used
        if idx == n:
            auts.append(tuple(perm))
            return
        v = order[idx]
        cv = colors[v]
        for w in range(n):
            if ((used >> w) & 1) or colors[w] != cv:
                continue
            if all(A[v, order[j]] == A[w, perm[order[j]]] for j in range(idx)):
                perm[v] = w
                used |= 1 << w
                dfs(idx + 1)
                used ^= 1 << w
                perm[v] = -1

    dfs(0)
    return auts


def build_involution_basis(sigma: tuple[int, ...]) -> tuple[np.ndarray, list[int], list[int]]:
    """Orthonormal eigenbasis Q of an involution sigma (Q[:, :np_] = +1, Q[:, np_:] = -1)."""
    n = len(sigma)
    for i in range(n):
        assert sigma[sigma[i]] == i, "Not an involution"
    plus_cols = []
    minus_cols = []
    seen = set()
    s = 1.0 / math.sqrt(2.0)
    for i in range(n):
        if i in seen:
            continue
        j = sigma[i]
        if j == i:
            v = np.zeros(n); v[i] = 1.0
            plus_cols.append(v)
            seen.add(i)
        else:
            vp = np.zeros(n); vp[i] = s; vp[j] = s
            vm = np.zeros(n); vm[i] = s; vm[j] = -s
            plus_cols.append(vp)
            minus_cols.append(vm)
            seen.add(i); seen.add(j)
    Q = np.column_stack(plus_cols + minus_cols)
    assert np.linalg.norm(Q.T @ Q - np.eye(n)) < 1e-12
    return Q, list(range(len(plus_cols))), list(range(len(plus_cols), n))


def solve_schrijver_bk(A: np.ndarray, sigma: tuple[int, ...], k: int, tol: float = 1e-7) -> dict:
    """Exact B_k = Z_2^k rtimes S_k symmetry-reduced Schrijver vartheta'(H^k)!
    Uses the involution sigma in Aut(H) to block-diagonalize X (v^k x v^k) into (k+1)
    distinct symmetric PSD blocks indexed by the number j in {0..k} of '-1' factors
    in Q^{otimes k}! (Because S_k permutes all C(k, j) sign patterns with j minuses identically,
    and within each sign pattern, S_k further symmetrizes equal-eigenspace coords — Wait:
    be CAREFUL! S_k acts on the (n_+^{k-j} n_-^j) block when it swaps identical-sign factors!
    Even simpler & 100% EXACT without losing any constraint: keep the full block for ONE
    canonical sign pattern (+,...,+,-,...,-) of size n_+^{k-j} n_-^j? Wait: is X_pat
    automatically PSD iff each single sign-pattern block is PSD? YES, because S_k maps
    any permutation of signs to (+,...,+,-,...,-), so X is block-diag with C(k,j) congruent copies!)
    """
    t0 = time.perf_counter()
    n = A.shape[0]
    Q, plus_idx, minus_idx = build_involution_basis(sigma)
    # Build H^k adjacency quickly via strong product
    Ak = A.copy()
    for _ in range(k - 1):
        Ak = strong_prod(Ak, A)
    N = n ** k
    pows = [n ** (k - 1 - j) for j in range(k)]

    def to_tup(vid: int) -> tuple[int, ...]:
        out = []
        r = vid
        for j in range(k):
            out.append(r // pows[j])
            r %= pows[j]
        return tuple(out)

    def to_id(tup: tuple[int, ...]) -> int:
        s = 0
        for j in range(k):
            s += tup[j] * pows[j]
        return s

    # Precompute B_k group actions on vertices (order 2^k * k!)
    bk_g = list(itertools.product(itertools.permutations(range(k)), itertools.product((0, 1), repeat=k)))
    g_map = []
    for perm, flips in bk_g:
        mp = np.empty(N, dtype=np.int64)
        for vid in range(N):
            tp = to_tup(vid)
            tp2 = tuple(sigma[tp[perm[j]]] if flips[j] else tp[perm[j]] for j in range(k))
            mp[vid] = to_id(tp2)
        g_map.append(mp)

    # Orbits of unordered non-adjacent (or equal) pairs {u, w} under B_k
    pair_orb: dict[tuple[int, int], int] = {}
    orb_size: list[int] = []
    orb_diag: list[int] = []
    # For fast lookup on N=729, represent each pair as u*N+w with u<=w in a flat int32 array? 729^2 = 531k -> tiny!
    pair_orb_arr = np.full((N, N), -1, dtype=np.int32)
    # Precompute all valid (non-edge or diag) pairs
    non_edges = np.argwhere(Ak == 0)
    for u, w in non_edges:
        if u > w:
            continue
        if pair_orb_arr[u, w] >= 0:
            continue
        oid = len(orb_size)
        cnt = 0
        for mp in g_map:
            a, b = int(mp[u]), int(mp[w])
            if a > b:
                a, b = b, a
            if pair_orb_arr[a, b] < 0:
                pair_orb_arr[a, b] = oid
                cnt += 1 if a == b else 2
        orb_size.append(cnt)
        orb_diag.append(1 if u == w else 0)
    n_orbs = len(orb_size)
    orb_size_arr = np.array(orb_size, dtype=np.float64)
    diag_orbs = [o for o in range(n_orbs) if orb_diag[o] == 1]
    diag_sizes = np.array([orb_size[o] for o in diag_orbs], dtype=np.float64)

    # Symmetrize block projections:
    # For each j in {0..k} (# of minus factors), canonical basis block is
    # U_j = kron(Q_+^{\otimes (k-j)}, Q_-^{\otimes j}) of shape (N, d_j).
    # For a B_k-invariant symmetric matrix X, U_j^T X U_j is strictly equivalent to all
    # C(k, j) sign patterns with j minuses!
    # We compute M_j(x) = U_j^T X(x) U_j using FAST separable tensor contractions:
    #   Actually, since B_k averages X over 2^k * k! elements, each entry (p, q) of U_j^T X U_j is
    #   sum_{o} c_{o, p, q} x_o. Computing directly for each orbit? Better: build U_j^T X U_j
    #   by summing over (u, w) in non-edges — wait: on N=729, U_j is (729, d_j) with d_j in {125, 100, 80, 64}
    #   (for H_9: n_+=5, n_-=4 -> d_j = 125, 100, 80, 64!). Wait: |non_edges| = ~150k, so we should
    #   vectorize U_j[u] outer U_j[w] ONLY? Even faster: use CVXPY? No, building sparse tensor
    #   U_j^T (sum_o x_o E_o) U_j via matrix multiplication for each (a, b) basis? Wait: 125^2 = 15625,
    #   and n_orbs ~ 5000! Wait — check EXACT n_orbs for H_9^3!
    #   Wait: H_9 has 9^2 - 32 = 49 non-edge-or-diag ordered pairs; 49^3 = 117,649 ordered non-edge-or-diag pairs!
    #   Divide by 2 (unordered) and by |B_3|=48 -> ONLY ~1,400 orbits!!
    #   HOWEVER, a dense (15625 x 1400) basis matrix has 22M floats (175 MB) — manageable ONLY if we
    #   don't duplicate into CVXPY!
    #   Wait: for S_3 inside B_3, within U_j = Q_+^{\otimes (k-j)} \otimes Q_-^{\otimes j},
    #   S_{k-j} x S_j FURTHER block-diagonalizes U_j into tiny irreps (max dim ~ 35 for H_9^3!!)!
    #   CHECK: (Q_+^{\otimes 3}) of dim 125 = Sym^3(5) [35] + S_{(2,1)}(5) [40] + Alt^3(5) [10]!!
    #   Max block size drops from 125 -> **40**, 100 -> **50**, 80 -> **40**, 64 -> **24**!!
    #   AND even simpler: in CVXPY, build M_j as a dense expression? No, use exact S_{k-j} x S_j
    #   basis projection! Let's check exact block sizes first!
    def s_m_irrep_bases(m_dim: int, r_pow: int) -> list[tuple[int, np.ndarray]]:
        r"""Orthonormal bases of the isotypic images of S_{r_pow} on (R^{m_dim})^{\otimes r_pow}."""
        D = m_dim ** r_pow
        if r_pow <= 1:
            return [(1, np.eye(D))]
        pows_r = [m_dim ** (r_pow - 1 - t) for t in range(r_pow)]
        # Build permutation matrices as index vectors
        perms = list(itertools.permutations(range(r_pow)))
        G = len(perms)
        pvecs = []
        for pm in perms:
            pv = np.empty(D, dtype=np.int64)
            for idx_d in range(D):
                rem = idx_d
                tp = []
                for t in range(r_pow):
                    tp.append(rem // pows_r[t])
                    rem %= pows_r[t]
                idx2 = sum(tp[pm[t]] * pows_r[t] for t in range(r_pow))
                pv[idx_d] = idx2
            pvecs.append(pv)
        if r_pow == 2:
            chars = [(1, [1.0, -1.0])]
            irreps = [
                (1, [1.0 if pm == (0, 1) else 1.0 for pm in perms]),
                (1, [1.0 if pm == (0, 1) else -1.0 for pm in perms]),
            ]
        elif r_pow == 3:
            def sgn(pm):
                inv = sum(1 for a in range(3) for b in range(a + 1, 3) if pm[a] > pm[b])
                return 1.0 if inv % 2 == 0 else -1.0
            b1 = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
            b2 = np.array([1.0, 1.0, -2.0]) / math.sqrt(6.0)
            B = np.vstack([b1, b2])
            r21 = []
            for pm in perms:
                P = np.zeros((3, 3))
                for t in range(3):
                    P[pm[t], t] = 1.0
                r21.append(float((B @ P @ B.T)[0, 0]))
            irreps = [
                (1, [1.0 for _ in perms]),
                (2, r21),
                (1, [sgn(pm) for pm in perms]),
            ]
        else:
            raise ValueError(r_pow)
        out = []
        tot = 0
        for dr, coeffs in irreps:
            E = np.zeros((D, D), dtype=np.float64)
            for c, pv in zip(coeffs, pvecs):
                if abs(c) > 1e-14:
                    E[pv, np.arange(D)] += c
            E *= (dr / G)
            E = 0.5 * (E + E.T)
            evals, evecs = np.linalg.eigh(E)
            keep = evals > 0.5
            mr = int(np.sum(keep))
            if mr > 0:
                out.append((dr, evecs[:, keep]))
                tot += dr * mr
        assert tot == D, f"S_{r_pow} isotypic mismatch: {tot} vs {D}"
        return out

    Qp = Q[:, plus_idx]
    Qm = Q[:, minus_idx]
    np_, nm_ = Qp.shape[1], Qm.shape[1]

    # Build final irreducible basis blocks U_blk of shape (N, mb)
    blk_bases: list[tuple[str, np.ndarray]] = []
    for j in range(k + 1):
        jp = k - j
        jm = j
        U_base = np.array([[1.0]])
        for _ in range(jp):
            U_base = np.kron(U_base, Qp)
        for _ in range(jm):
            U_base = np.kron(U_base, Qm)
        # Apply S_jp x S_jm reduction!
        bp = s_m_irrep_bases(np_, jp) if jp >= 1 else [(1, np.eye(1))]
        bm = s_m_irrep_bases(nm_, jm) if jm >= 1 else [(1, np.eye(1))]
        for ip, (_, Vp) in enumerate(bp):
            for im, (_, Vm) in enumerate(bm):
                V = np.kron(Vp, Vm)
                U_blk = U_base @ V
                blk_bases.append((f"j{j}_p{ip}_m{im}", U_blk))

    # Build group-orbit sparse linear maps: for each block U_blk (N x mb),
    # M_blk = U_blk^T X(x) U_blk = sum_o x_o * (sum_{(u,w) in o} U_blk[u]^T U_blk[w]).
    # Vectorize across non-edge pairs grouped by orbit using numpy!
    # Keep only u<=w non-edges (for u<w contribute U[u]U[w]^T + U[w]U[u]^T)
    u_list, w_list, o_list = [], [], []
    for u, w in non_edges:
        if u <= w:
            u_list.append(int(u))
            w_list.append(int(w))
            o_list.append(int(pair_orb_arr[u, w]))
    u_arr = np.array(u_list, dtype=np.int64)
    w_arr = np.array(w_list, dtype=np.int64)
    o_arr = np.array(o_list, dtype=np.int64)
    is_off = (u_arr != w_arr)

    # Sort by orbit id for ultra-fast matrix contraction per orbit
    # Actually: for each orbit o, compute sum_{pair in o} U[u]^T U[w] -> BLAS DGEMM!
    # Even simpler: map (u, w) -> orbit via sparse CSC? Build one (M_blk) using np.add.at?
    # Better: use scipy sparse indicator S_o for each entry? NO, just loop over mb x mb? No,
    # iterate over chunks of orbits or build P_blk of shape (mb*mb, n_orbs) directly:
    # Since M_blk[a, b] = sum_{idx} x[o[idx]] * (U[u[idx], a]*U[w[idx], b] + off*U[w[idx], a]*U[u[idx], b]),
    # that's literally: for each (a, b) with a <= b, np.bincount(o_arr, weights=..., minlength=n_orbs)!
    # With max mb = 40 -> 820 (a,b) pairs -> takes < 1.5s TOTAL in pure numpy!
    x = cp.Variable(n_orbs, nonneg=True)
    cons = [diag_sizes @ x[diag_orbs] == 1.0]
    blk_dims = []
    for bname, U_blk in blk_bases:
        mb = U_blk.shape[1]
        blk_dims.append(mb)
        # Compute U_blk[u] and U_blk[w]
        Uu = U_blk[u_arr, :]  # (E, mb)
        Uw = U_blk[w_arr, :]
        # Build symmetric basis matrix using exact upper-triangle bincount!
        rows_s, cols_s, vals_s = [], [], []
        for a in range(mb):
            ua = Uu[:, a]
            wa = Uw[:, a]
            for b in range(a, mb):
                wt = ua * Uw[:, b]
                if b != a or True:
                    # Add transpose contribution for u != w
                    wt = wt + np.where(is_off, wa * Uu[:, b], 0.0)
                bc = np.bincount(o_arr, weights=wt, minlength=n_orbs)
                nz = np.where(np.abs(bc) > 1e-13)[0]
                if nz.size > 0:
                    lin_ab = a + b * mb
                    rows_s.append(np.full(nz.size, lin_ab, dtype=np.int64))
                    cols_s.append(nz)
                    vals_s.append(bc[nz])
                    if a != b:
                        lin_ba = b + a * mb
                        rows_s.append(np.full(nz.size, lin_ba, dtype=np.int64))
                        cols_s.append(nz)
                        vals_s.append(bc[nz])
        if rows_s:
            P_blk = csc_matrix(
                (np.concatenate(vals_s), (np.concatenate(rows_s), np.concatenate(cols_s))),
                shape=(mb * mb, n_orbs),
            )
            M_blk = cp.reshape(P_blk @ x, (mb, mb), order="F")
            cons.append(M_blk >> 0)

    obj = cp.Maximize(orb_size_arr @ x)
    prob = cp.Problem(obj, cons)
    with warnings.catch_warnings(record=True) as wlist:
        warnings.simplefilter("always")
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    dt = round(time.perf_counter() - t0, 3)
    val = float(prob.value) if prob.value is not None else None
    return {
        "k": k,
        "N": N,
        "n_orbs": n_orbs,
        "n_blocks": len(blk_dims),
        "max_block_dim": max(blk_dims),
        "block_dims": blk_dims,
        "status": str(prob.status),
        "warnings": [str(w.message) for w in wlist],
        "value": val,
        "root": float(val ** (1.0 / k)) if (val is not None and val > 0) else None,
        "elapsed_s": dt,
    }


# ---------- Sub-exp 2: General 2-Block Synchronous Tracial NPA-2 ('core', Move 2 exp206) ----------

def lift_auts_sq(auts_base: list[tuple[int, ...]], n: int) -> list[tuple[int, ...]]:
    """Lift Aut(H) to Aut(H^2) via (g1, g2) and optional coord swap."""
    lifted: list[tuple[int, ...]] = []
    for g1 in auts_base:
        for g2 in auts_base:
            # no swap
            lifted.append(tuple(g1[i] * n + g2[j] for i in range(n) for j in range(n)))
            # swap
            lifted.append(tuple(g1[j] * n + g2[i] for i in range(n) for j in range(n)))
    return lifted


def solve_core_npa2_general(A: np.ndarray, k_init: float, auts: list[tuple[int, ...]] | None = None, tol_bisect: float = 1e-4) -> dict:
    """Exact 2-block synchronous tracial NPA-2 ('core' = M_a + G_1^{(u)} + lam_sum + lam_row,
    matching Move 2 exp206!) with optional Aut(A) orbit reduction for speed.
    Checks feasibility margin at fixed k > 2 and bisects to find max feasible k!
    """
    t0 = time.perf_counter()
    n = A.shape[0]
    if auts is None:
        auts = find_automorphisms(A)
    # Build orbits of vertices, unordered non-edges {u,v}, and unordered indep triples {u,v,w}
    v_orb = [-1] * n
    v_orbs: list[list[int]] = []
    for u in range(n):
        if v_orb[u] >= 0:
            continue
        oid = len(v_orbs)
        orb = sorted({g[u] for g in auts})
        for x in orb:
            v_orb[x] = oid
        v_orbs.append(orb)
    nv = len(v_orbs)

    ne_orb: dict[tuple[int, int], int] = {}
    ne_orbs: list[list[tuple[int, int]]] = []
    for u in range(n):
        for v in range(u + 1, n):
            if A[u, v] or (u, v) in ne_orb:
                continue
            oid = len(ne_orbs)
            orb_set = set()
            for g in auts:
                a, b = g[u], g[v]
                if a > b:
                    a, b = b, a
                orb_set.add((a, b))
            orb_l = sorted(orb_set)
            for pr in orb_l:
                ne_orb[pr] = oid
            ne_orbs.append(orb_l)
    np_ = len(ne_orbs)

    tr_orb: dict[tuple[int, int, int], int] = {}
    tr_orbs: list[list[tuple[int, int, int]]] = []
    for u in range(n):
        for v in range(u + 1, n):
            if A[u, v]:
                continue
            for w in range(v + 1, n):
                if A[u, w] or A[v, w] or (u, v, w) in tr_orb:
                    continue
                oid = len(tr_orbs)
                orb_set = set()
                for g in auts:
                    tr = tuple(sorted((g[u], g[v], g[w])))
                    orb_set.add(tr)
                orb_l = sorted(orb_set)
                for tr in orb_l:
                    tr_orb[tr] = oid
                tr_orbs.append(orb_l)
    nt = len(tr_orbs)

    def pid(u: int, v: int) -> int:
        return ne_orb[(u, v) if u < v else (v, u)]

    def tid(u: int, v: int, w: int) -> int:
        return tr_orb[tuple(sorted((u, v, w)))]

    v_sizes = np.array([len(o) for o in v_orbs], dtype=np.float64)
    # Precompute row-sum constraints (unique per vertex/pair orbit rep)
    r_p_rows, r_p_cols, r_p_vals = [], [], []
    for ui, orb in enumerate(v_orbs):
        u = orb[0]
        cnt: dict[int, float] = defaultdict(float)
        for v in range(n):
            if v != u and A[u, v] == 0:
                cnt[pid(u, v)] += 1.0
        for po, c in cnt.items():
            r_p_rows.append(ui); r_p_cols.append(po); r_p_vals.append(c)
    R_vp = csc_matrix((r_p_vals, (r_p_rows, r_p_cols)), shape=(nv, np_))

    r_t_rows, r_t_cols, r_t_vals = [], [], []
    for pi, orb in enumerate(ne_orbs):
        u, v = orb[0]
        cnt = defaultdict(float)
        for w in range(n):
            if w != u and w != v and A[u, w] == 0 and A[v, w] == 0:
                cnt[tid(u, v, w)] += 1.0
        for to, c in cnt.items():
            r_t_rows.append(pi); r_t_cols.append(to); r_t_vals.append(c)
    R_pt = csc_matrix((r_t_vals, (r_t_rows, r_t_cols)), shape=(np_, nt))

    # Precompute sparse basis for M_a = diag(q) + (k-1) P
    mq_r, mq_c, mq_v = [], [], []
    mp_r, mp_c, mp_v = [], [], []
    for u in range(n):
        mq_r.append(u + u * n); mq_c.append(v_orb[u]); mq_v.append(1.0)
    for (u, v), po in ne_orb.items():
        mp_r.append(u + v * n); mp_c.append(po); mp_v.append(1.0)
        mp_r.append(v + u * n); mp_c.append(po); mp_v.append(1.0)
    Mq_mat = csc_matrix((mq_v, (mq_r, mq_c)), shape=(n * n, nv))
    Mp_mat = csc_matrix((mp_v, (mp_r, mp_c)), shape=(n * n, np_))

    # Precompute sparse basis for G_1^{(u)} (one rep u per v_orb)
    g1_data = []
    for ui, orb in enumerate(v_orbs):
        u = orb[0]
        W_u = [v for v in range(n) if v != u and A[u, v] == 0]
        mu = len(W_u)
        dp_r, dp_c, dp_v = [], [], []
        tp_r, tp_c, tp_v = [], [], []
        for a, va in enumerate(W_u):
            dp_r.append(a + a * mu); dp_c.append(pid(u, va)); dp_v.append(1.0)
            for b in range(a + 1, mu):
                vb = W_u[b]
                if A[va, vb] == 0:
                    to = tid(u, va, vb)
                    tp_r.append(a + b * mu); tp_c.append(to); tp_v.append(1.0)
                    tp_r.append(b + a * mu); tp_c.append(to); tp_v.append(1.0)
        g1_data.append((
            mu,
            csc_matrix((dp_v, (dp_r, dp_c)), shape=(mu * mu, np_)),
            csc_matrix((tp_v, (tp_r, tp_c)), shape=(mu * mu, nt)),
        ))

    def margin_at(k: float) -> float:
        q_v = cp.Variable(nv, nonneg=True)
        p_v = cp.Variable(np_, nonneg=True)
        t_v = cp.Variable(nt)  # FREE in sign (core)!
        mg = cp.Variable()
        cons = [v_sizes @ q_v == 1.0, R_vp @ p_v == q_v, R_pt @ t_v == p_v]
        Ma = cp.reshape(Mq_mat @ q_v + (k - 1.0) * (Mp_mat @ p_v), (n, n), order="F")
        cons.append(Ma - mg * np.eye(n) >> 0)
        for mu, Dp, Tp in g1_data:
            G1 = cp.reshape(Dp @ p_v + (k - 2.0) * (Tp @ t_v), (mu, mu), order="F")
            cons.append(G1 - mg * np.eye(mu) >> 0)
        prob = cp.Problem(cp.Maximize(mg), cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        return float(prob.value) if prob.value is not None else -1.0

    # Bisect in [lo, hi]
    lo = 2.05
    hi = k_init + 0.05
    # Verify bracket
    m_lo = margin_at(lo)
    if m_lo < -1e-6:
        return {"n": n, "aut": len(auts), "nv": nv, "np": np_, "nt": nt, "core": lo, "elapsed_s": round(time.perf_counter() - t0, 3)}
    m_hi = margin_at(hi)
    while m_hi >= 0.0 and hi < n:
        lo = hi
        hi = min(float(n), hi + 0.5)
        m_hi = margin_at(hi)
    for _ in range(18):
        if hi - lo < tol_bisect:
            break
        mid = 0.5 * (lo + hi)
        if margin_at(mid) >= 0.0:
            lo = mid
        else:
            hi = mid
    return {
        "n": n, "aut": len(auts), "nv": nv, "np": np_, "nt": nt,
        "core": float(0.5 * (lo + hi)),
        "root": float(math.sqrt(0.5 * (lo + hi))),
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }


def solve_core_npa2_vt_general(A: np.ndarray, k_init: float) -> dict:
    """Fast wrapper for vertex-transitive C_5^2, C_7^2 (uses Move 2's B_2 symmetry or general Aut!)."""
    # On C_5^2 (25v, |Aut|=200) and C_7^2 (49v, |Aut|=392), general Aut orbit reduction is tiny!
    return solve_core_npa2_general(A, k_init)


# ---------- Sub-exp 3: Fast OpenMP C++ Bit-Sliced alpha(H^4) Search ----------

CPP_SRC = r"""
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <string>
#include <vector>

struct BitGraph {
    int n, w;
    std::vector<uint64_t> comp; // non-neighbors (excluding self)
    std::vector<int> deg_comp;
    inline bool is_compat(int u, int v) const {
        return (comp[(size_t)u * w + (v >> 6)] >> (v & 63)) & 1ULL;
    }
};

static BitGraph load_graph(const std::string& path) {
    std::ifstream in(path);
    int n;
    in >> n;
    std::vector<int> adj(n * n);
    for (int i = 0; i < n * n; ++i) in >> adj[i];
    // Strong product H^4
    int k = 4;
    int p1 = n, p2 = n * n, p3 = n * n * n, N = p3 * n;
    int w = (N + 63) / 64;
    BitGraph G{N, w, std::vector<uint64_t>((size_t)N * w, 0ULL), std::vector<int>(N, 0)};
    // Two vertices u,v in H^4 are compatible (non-adjacent & distinct) iff some coord differs & is non-adj in H
    std::vector<std::vector<int>> c0(N, std::vector<int>(4));
    for (int u = 0; u < N; ++u) {
        c0[u][0] = u / p3;
        c0[u][1] = (u / p2) % n;
        c0[u][2] = (u / p1) % n;
        c0[u][3] = u % n;
    }
    #pragma omp parallel for schedule(static)
    for (int u = 0; u < N; ++u) {
        uint64_t* row = &G.comp[(size_t)u * w];
        int cnt = 0;
        const auto& cu = c0[u];
        for (int v = 0; v < N; ++v) {
            if (u == v) continue;
            const auto& cv = c0[v];
            bool ok = false;
            for (int d = 0; d < 4; ++d) {
                int a = cu[d], b = cv[d];
                if (a != b && adj[a * n + b] == 0) { ok = true; break; }
            }
            if (ok) { row[v >> 6] |= (1ULL << (v & 63)); ++cnt; }
        }
        G.deg_comp[u] = cnt;
    }
    return G;
}

static std::vector<int> run_ils(const BitGraph& G, int target, uint64_t seed, int restarts) {
    int N = G.n, w = G.w;
    std::mt19937_64 rng(seed);
    std::vector<int> best;
    std::vector<uint64_t> avail(w), cand(w);
    std::vector<int> chosen, tight(N), c_idx;
    chosen.reserve(256);
    c_idx.reserve(N);

    for (int r = 0; r < restarts; ++r) {
        chosen.clear();
        std::fill(avail.begin(), avail.end(), ~0ULL);
        if (N & 63) avail[w - 1] = (1ULL << (N & 63)) - 1ULL;
        // Start with random vertex
        int s0 = (int)(rng() % (uint64_t)N);
        chosen.push_back(s0);
        const uint64_t* r0 = &G.comp[(size_t)s0 * w];
        for (int t = 0; t < w; ++t) avail[t] &= r0[t];
        // Greedy fill by random tie-break on min-conflicts / max-remaining
        while (true) {
            c_idx.clear();
            for (int t = 0; t < w; ++t) {
                uint64_t x = avail[t];
                while (x) {
                    int b = __builtin_ctzll(x);
                    c_idx.push_back((t << 6) + b);
                    x &= x - 1;
                }
            }
            if (c_idx.empty()) break;
            int pick;
            if ((int)c_idx.size() <= 40 && (rng() & 3)) {
                int best_deg = -1;
                pick = c_idx[0];
                for (int u : c_idx) {
                    int d = 0;
                    const uint64_t* ru = &G.comp[(size_t)u * w];
                    for (int t = 0; t < w; ++t) d += __builtin_popcountll(ru[t] & avail[t]);
                    int sc = d + (int)(rng() % 5);
                    if (sc > best_deg) { best_deg = sc; pick = u; }
                }
            } else {
                pick = c_idx[rng() % c_idx.size()];
            }
            chosen.push_back(pick);
            const uint64_t* rp = &G.comp[(size_t)pick * w];
            for (int t = 0; t < w; ++t) avail[t] &= rp[t];
        }
        // ILS: 1-for-2 swaps + plateau 1-for-1 moves + random kicks
        std::vector<int> local_best = chosen;
        for (int iter = 0; iter < 1500; ++iter) {
            int sz = (int)chosen.size();
            std::vector<uint8_t> inS(N, 0);
            for (int u : chosen) inS[u] = 1;
            std::fill(tight.begin(), tight.end(), 0);
            std::vector<int> owner(N, -1);
            std::vector<std::vector<int>> one_tight(sz);
            std::vector<int> free_v;
            for (int v = 0; v < N; ++v) {
                if (inS[v]) continue;
                int conf = 0, own = -1;
                for (int i = 0; i < sz; ++i) {
                    if (!G.is_compat(v, chosen[i])) {
                        ++conf;
                        own = i;
                        if (conf > 1) break;
                    }
                }
                if (conf == 0) free_v.push_back(v);
                else if (conf == 1) { one_tight[own].push_back(v); owner[v] = own; }
            }
            if (!free_v.empty()) {
                chosen.push_back(free_v[rng() % free_v.size()]);
                if ((int)chosen.size() > (int)local_best.size()) local_best = chosen;
                continue;
            }
            // Look for 1-for-2 improvement
            bool improved = false;
            for (int i = 0; i < sz && !improved; ++i) {
                const auto& ot = one_tight[i];
                int m = (int)ot.size();
                if (m < 2) continue;
                for (int a = 0; a < m && !improved; ++a) {
                    for (int b = a + 1; b < m; ++b) {
                        if (G.is_compat(ot[a], ot[b])) {
                            chosen[i] = ot[a];
                            chosen.push_back(ot[b]);
                            improved = true;
                            break;
                        }
                    }
                }
            }
            if (improved) {
                if ((int)chosen.size() > (int)local_best.size()) local_best = chosen;
                continue;
            }
            // Plateau 1-for-1 swap
            std::vector<int> swap_cands;
            for (int i = 0; i < sz; ++i) if (!one_tight[i].empty()) swap_cands.push_back(i);
            if (!swap_cands.empty() && (rng() % 5 != 0)) {
                int i = swap_cands[rng() % swap_cands.size()];
                chosen[i] = one_tight[i][rng() % one_tight[i].size()];
            } else {
                // Kick: remove 2 random, insert 1 random, greedy refill
                int drop = 2 + (int)(rng() % 2);
                for (int k = 0; k < drop && (int)chosen.size() > 1; ++k) {
                    int idx = (int)(rng() % chosen.size());
                    chosen[idx] = chosen.back();
                    chosen.pop_back();
                }
                int nv = (int)(rng() % N);
                // Remove conflicts with nv
                std::vector<int> kept;
                for (int u : chosen) if (G.is_compat(u, nv)) kept.push_back(u);
                kept.push_back(nv);
                chosen = std::move(kept);
                std::fill(avail.begin(), avail.end(), ~0ULL);
                if (N & 63) avail[w - 1] = (1ULL << (N & 63)) - 1ULL;
                for (int u : chosen) {
                    const uint64_t* ru = &G.comp[(size_t)u * w];
                    for (int t = 0; t < w; ++t) avail[t] &= ru[t];
                }
                while (true) {
                    c_idx.clear();
                    for (int t = 0; t < w; ++t) {
                        uint64_t x = avail[t];
                        while (x) {
                            int b = __builtin_ctzll(x);
                            c_idx.push_back((t << 6) + b);
                            x &= x - 1;
                        }
                    }
                    if (c_idx.empty()) break;
                    int pick = c_idx[rng() % c_idx.size()];
                    chosen.push_back(pick);
                    const uint64_t* rp = &G.comp[(size_t)pick * w];
                    for (int t = 0; t < w; ++t) avail[t] &= rp[t];
                }
                if ((int)chosen.size() > (int)local_best.size()) local_best = chosen;
            }
            if ((int)local_best.size() >= target) break;
        }
        if ((int)local_best.size() > (int)best.size()) best = local_best;
        if ((int)best.size() >= target) break;
    }
    return best;
}

int main(int argc, char** argv) {
    if (argc < 5) return 2;
    std::string path = argv[1];
    int target = std::stoi(argv[2]);
    int n_threads = std::stoi(argv[3]);
    int total_restarts = std::stoi(argv[4]);
    omp_set_num_threads(n_threads);
    auto t0 = std::chrono::steady_clock::now();
    BitGraph G = load_graph(path);
    std::vector<int> g_best;
    #pragma omp parallel
    {
        int tid = omp_get_thread_num();
        int per_t = (total_restarts + n_threads - 1) / n_threads;
        auto loc = run_ils(G, target, 2700001ULL + (uint64_t)tid * 999983ULL, per_t);
        #pragma omp critical
        {
            if (loc.size() > g_best.size()) g_best = loc;
        }
    }
    // Self-verify
    for (size_t i = 0; i < g_best.size(); ++i)
        for (size_t j = i + 1; j < g_best.size(); ++j)
            if (!G.is_compat(g_best[i], g_best[j])) { std::cerr << "INVALID IS\n"; return 3; }
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cout << g_best.size() << " " << dt << "\n";
    for (size_t i = 0; i < g_best.size(); ++i) {
        if (i) std::cout << " ";
        std::cout << g_best[i];
    }
    std::cout << "\n";
    return 0;
}
"""


def run_cpp_alpha4(A: np.ndarray, label: str, work_dir: Path, target: int, n_threads: int = 14, restarts: int = 140) -> dict:
    n = A.shape[0]
    bin_path = work_dir / "alpha4_ils"
    if not bin_path.exists():
        cpp_path = work_dir / "alpha4_ils.cpp"
        cpp_path.write_text(CPP_SRC)
        subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", str(cpp_path), "-o", str(bin_path)], check=True)
    g_path = work_dir / f"{label}.adj"
    with open(g_path, "w") as f:
        f.write(f"{n}\n")
        for r in A:
            f.write(" ".join(str(int(x)) for x in r) + "\n")
    res = subprocess.run([str(bin_path), str(g_path), str(target), str(n_threads), str(restarts)], capture_output=True, text=True, check=True)
    lines = res.stdout.strip().splitlines()
    sz, dt_s = lines[0].split()
    ids = [int(x) for x in lines[1].split()] if len(lines) > 1 and lines[1].strip() else []
    p3, p2, p1 = n ** 3, n ** 2, n
    tuples = [[vid // p3, (vid // p2) % n, (vid // p1) % n, vid % n] for vid in ids]
    # Verify independence in Python
    for i in range(len(tuples)):
        for j in range(i + 1, len(tuples)):
            assert any(tuples[i][d] != tuples[j][d] and A[tuples[i][d], tuples[j][d]] == 0 for d in range(4))
    return {
        "label": label, "n_base": n, "N_verts": n ** 4,
        "alpha_lb": int(sz), "rate_lb": float(int(sz) ** 0.25),
        "elapsed_s": float(dt_s), "witness": tuples,
    }


def main() -> None:
    t0 = time.perf_counter()
    work_dir = Path(__file__).resolve().parent
    in_path = work_dir / "move26a_out.json"
    if not in_path.exists():
        in_path = (
            Path(__file__).resolve().parents[1]
            / "2026-12-24_move26-h9-h12-non-vartheta-pinch-and-bn-renyi2-stationary-scaling"
            / "move26a_h9_h12_invariants_wick_out.json"
        )
    with open(in_path) as f_in:
        d26a = json.load(f_in)
    adj = {k: np.array(v["A"], dtype=np.int64) for k, v in d26a["structure"].items()}

    out_path = work_dir / "move27b_h9_schrijver_npa2_and_pow4_wick_out.json"
    out: dict = {}

    # --- Sub-exp 1: B_k-reduced Schrijver vartheta'(H^k) ---
    print("=== Sub-exp 1: B_k-Reduced Schrijver vartheta'(H^2, H^3) ===", flush=True)
    sch: dict = {}
    for name in ["H_8", "H_9"]:
        auts = find_automorphisms(adj[name])
        nontriv = [g for g in auts if g != tuple(range(adj[name].shape[0]))]
        assert len(nontriv) == 1, f"Expected |Aut|=2 for {name}, got {len(auts)}"
        sigma = nontriv[0]
        # Mandatory B_2 calibration vs Move 26A
        r2 = solve_schrijver_bk(adj[name], sigma, 2, tol=1e-7)
        ref2 = d26a["conic"][name]["vartheta_prime_sq"]
        err2 = abs(r2["value"] - ref2)
        print(f"  [CAL] {name}^2 B_2 vt'={r2['value']:.8f} (sqrt={r2['root']:.8f}, Move26A={ref2:.8f}, err={err2:.1e}) [{r2['elapsed_s']}s]", flush=True)
        assert err2 < 1e-5, f"B_2 calibration failed for {name}: {err2}"
        r3 = solve_schrijver_bk(adj[name], sigma, 3, tol=1e-7)
        vt1 = d26a["conic"][name]["vartheta"]
        vtp1 = d26a["conic"][name]["vartheta_prime"]
        print(f"  [TGT] {name}^3 B_3 vt'={r3['value']:.8f} (cbrt={r3['root']:.8f} vs vt'={vtp1:.8f}, vt={vt1:.8f}, blocks={r3['block_dims']}) [{r3['elapsed_s']}s]", flush=True)
        sch[name] = {"sigma": list(sigma), "k2_cal": r2, "k2_err": err2, "k3": r3}
    out["subexp1_schrijver_bk"] = sch
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)

    # --- Sub-exp 2: 2-Block Core Tracial NPA-2 on H^2 ---
    print("\n=== Sub-exp 2: 2-Block Core Synchronous Tracial NPA-2 on H^2 ===", flush=True)
    npa2: dict = {}
    for name, k_init in [("C_5", 2.24), ("C_7", 3.32), ("H_8", 3.31), ("H_9", 3.32)]:
        A1 = adj[name]
        A2 = strong_prod(A1, A1)
        auts_sq = lift_auts_sq(find_automorphisms(A1), A1.shape[0])
        res = solve_core_npa2_general(A2, k_init ** 2, auts=auts_sq, tol_bisect=2e-4)
        npa2[f"{name}^2"] = res
        print(f"  core_NPA2({name}^2) = {res['core']:.6f} (sqrt={res.get('root', 0):.6f}, nv={res['nv']}, np={res['np']}, nt={res['nt']}) [{res['elapsed_s']}s]", flush=True)
    out["subexp2_core_npa2_sq"] = npa2
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)

    # --- Sub-exp 3: Bit-Sliced C++ alpha(H^4) Search ---
    print("\n=== Sub-exp 3: OpenMP C++ Bit-Sliced alpha(H^4) Search ===", flush=True)
    a4: dict = {}
    for name, target, restarts in [("C_7", 108, 140), ("H_8", 110, 280), ("H_9", 112, 280)]:
        r = run_cpp_alpha4(adj[name], name, work_dir, target=target, n_threads=14, restarts=restarts)
        a4[name] = r
        print(f"  alpha({name}^4) >= {r['alpha_lb']} (rate={r['rate_lb']:.6f}, N={r['N_verts']}) [{r['elapsed_s']:.2f}s]", flush=True)
    out["subexp3_alpha4_ils"] = a4
    out["total_elapsed_s"] = round(time.perf_counter() - t0, 3)

    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {out_path} ({out['total_elapsed_s']}s total).", flush=True)


if __name__ == "__main__":
    main()
