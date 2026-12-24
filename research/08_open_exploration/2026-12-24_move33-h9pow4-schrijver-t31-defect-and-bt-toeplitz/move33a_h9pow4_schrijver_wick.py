#!/usr/bin/env python3
r"""Move 33A (32-core wick edition — B_4-reduced H_9^4 asymptotic Schrijver limit & F_1 anatomy):
  - Directly tests Paradox 2 at k = 4 (H_9^4, 6,561 vertices, |B_4| = 384, H_9^+ = H_9 + {F_1 = [1,4]}):
      * Replays H_9^1 (3.308519), H_9^2 (3.308651), H_9^3 (3.308771) calibrations.
      * Computes exact B_4-reduced H_9^4:
          1) vt'(H_9^4)^{1/4}       (full Schrijver, x >= 0)
          2) vt(H_9^4 + single-F_1)^{1/4}
          3) vt(H_9^4 + odd-F_1)^{1/4}
          4) vt'(H_8^4)^{1/4}       (control: must equal 3.301694)
      * Evaluates k * (vt(H_9) - vt'(H_9^k)^{1/k}) across k = 1, 2, 3, 4 (0.00502 -> 0.00977 -> 0.01430 -> ?)
        to distinguish O(1/k) collapse to vt(H_9) = 3.313539 from persistent strict separation!
  - Uses exact aligned Schur copies for B_k = Z_2^k rtimes S_k (max primitive block dim <= 160 for H_9^4,
    zero dense 6,561 x 6,561 matrix!), bitwise uint8 F_1-coordinate popcount masks, and dual-solver
    (CLARABEL + SCS) verification with explicit dual feasibility checks.
"""

from __future__ import annotations

import itertools
import json
import math
import os
import time
import warnings
from collections import Counter
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.sparse import csc_matrix

N_CORES = max(1, os.cpu_count() or 1)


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


def find_involution(A: np.ndarray) -> tuple[int, ...]:
    n = A.shape[0]
    ident = tuple(range(n))
    for g in find_automorphisms(A):
        if g != ident and all(g[g[i]] == i for i in range(n)):
            return g
    raise RuntimeError("No involution found")


def build_involution_basis(sigma: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    n = len(sigma)
    plus_cols, minus_cols = [], []
    seen = set()
    s = 1.0 / math.sqrt(2.0)
    for i in range(n):
        if i in seen:
            continue
        j = sigma[i]
        if j == i:
            v = np.zeros(n); v[i] = 1.0
            plus_cols.append(v); seen.add(i)
        else:
            vp = np.zeros(n); vp[i] = s; vp[j] = s
            vm = np.zeros(n); vm[i] = s; vm[j] = -s
            plus_cols.append(vp); minus_cols.append(vm)
            seen.add(i); seen.add(j)
    Qp = np.column_stack(plus_cols)
    Qm = np.column_stack(minus_cols)
    Q = np.hstack([Qp, Qm])
    assert np.max(np.abs(Q.T @ Q - np.eye(n))) < 1e-12
    return Qp, Qm


def sr_full_mats(r: int):
    perms = list(itertools.permutations(range(r)))

    def sgn(pm):
        inv = sum(1 for i in range(r) for j in range(i + 1, r) if pm[i] > pm[j])
        return 1.0 if inv % 2 == 0 else -1.0

    def make_dict(fn):
        return {pm: np.asarray(fn(pm), dtype=np.float64) for pm in perms}

    if r <= 1:
        return [("0" if r == 0 else "1", 1, make_dict(lambda pm: [[1.0]]))], perms
    if r == 2:
        return [("2", 1, make_dict(lambda pm: [[1.0]])), ("11", 1, make_dict(lambda pm: [[sgn(pm)]]))], perms
    if r == 3:
        B = np.array([[1.0, -1.0, 0.0], [1.0, 1.0, -2.0]])
        B[0] /= np.linalg.norm(B[0]); B[1] /= np.linalg.norm(B[1])

        def std3(pm):
            P = np.zeros((3, 3))
            for t in range(3):
                P[pm[t], t] = 1.0
            return B @ P @ B.T

        return [("3", 1, make_dict(lambda pm: [[1.0]])), ("21", 2, make_dict(std3)), ("111", 1, make_dict(lambda pm: [[sgn(pm)]]))], perms
    if r == 4:
        B3 = np.array([[1.0, -1.0, 0.0, 0.0], [1.0, 1.0, -2.0, 0.0], [1.0, 1.0, 1.0, -3.0]])
        for i in range(3):
            B3[i] /= np.linalg.norm(B3[i])

        def std4(pm):
            P = np.zeros((4, 4))
            for t in range(4):
                P[pm[t], t] = 1.0
            return B3 @ P @ B3.T

        v4p = [frozenset([frozenset([0, 1]), frozenset([2, 3])]),
               frozenset([frozenset([0, 2]), frozenset([1, 3])]),
               frozenset([frozenset([0, 3]), frozenset([1, 2])])]
        B2 = np.array([[1.0, -1.0, 0.0], [1.0, 1.0, -2.0]])
        B2[0] /= np.linalg.norm(B2[0]); B2[1] /= np.linalg.norm(B2[1])

        def rep22(pm):
            P = np.zeros((3, 3))
            for t, pt in enumerate(v4p):
                P[v4p.index(frozenset(frozenset(pm[x] for x in pr) for pr in pt)), t] = 1.0
            return B2 @ P @ B2.T

        return [
            ("4", 1, make_dict(lambda pm: [[1.0]])),
            ("31", 3, make_dict(std4)),
            ("22", 2, make_dict(rep22)),
            ("211", 3, make_dict(lambda pm: sgn(pm) * std4(pm))),
            ("1111", 1, make_dict(lambda pm: [[sgn(pm)]])),
        ], perms
    raise ValueError(r)


def aligned_sr_copies(m_dim: int, r_pow: int):
    D = m_dim ** r_pow
    if r_pow == 0:
        return [("0", 1, [np.ones((1, 1))])]
    if r_pow == 1:
        return [("1", 1, [np.eye(D)])]
    pows_r = [m_dim ** (r_pow - 1 - t) for t in range(r_pow)]
    irreps, perms = sr_full_mats(r_pow)
    G = len(perms)
    pvecs = {}
    for pm in perms:
        pv = np.empty(D, dtype=np.int64)
        for idx_d in range(D):
            rem = idx_d
            tp = []
            for t in range(r_pow):
                tp.append(rem // pows_r[t]); rem %= pows_r[t]
            pv[idx_d] = sum(tp[pm[t]] * pows_r[t] for t in range(r_pow))
        pvecs[pm] = pv
    out = []
    tot = 0
    for nm, dr, mats in irreps:
        E00 = np.zeros((D, D), dtype=np.float64)
        for pm in perms:
            c = float(mats[pm][0, 0])
            if abs(c) > 1e-14:
                E00[pvecs[pm], np.arange(D)] += c
        E00 *= float(dr) / float(G)
        E00 = 0.5 * (E00 + E00.T)
        ev, evec = np.linalg.eigh(E00)
        keep = ev > 0.5
        mult = int(np.sum(keep))
        if mult == 0:
            continue
        U0 = evec[:, keep]
        copies = [U0]
        for t in range(1, dr):
            Et0 = np.zeros((D, D), dtype=np.float64)
            for pm in perms:
                c = float(mats[pm][0, t])
                if abs(c) > 1e-14:
                    Et0[pvecs[pm], np.arange(D)] += c
            Et0 *= float(dr) / float(G)
            Ut = Et0 @ U0
            assert np.max(np.abs(Ut.T @ Ut - np.eye(mult))) < 1e-10
            copies.append(Ut)
        out.append((nm, dr, copies))
        tot += dr * mult
    assert tot == D
    return out


def build_h_bk_model(A: np.ndarray, k: int, f1_pair: tuple[int, int] | None = None) -> dict:
    """Fast exact B_k model for H^k using FACTORIZED tensor evaluation of Q_ts[u, :]!
    Wait: for H_9^4 (N = 6,561), storing full N x mult (6561 x 160) for each copy is fine (8 MB!),
    AND building orbit reps from single-coordinate valid ordered pairs (u_c, v_c) is INSTANT:
      Every pair (u, v) in H^k is non-edge-or-diag iff EVERY coordinate (u_j, v_j) is in P_1
      (non-edge or diag in H)!
      So B_k pair orbits are EXACTLY the unordered multisets of size k of Z_2-orbits on P_1
      (modulo swapping u <-> v simultaneously across ALL coordinates)!
    """
    t0 = time.perf_counter()
    n = A.shape[0]
    sigma = find_involution(A)
    Qp, Qm = build_involution_basis(sigma)
    np_, nm_ = Qp.shape[1], Qm.shape[1]

    # Single-coordinate valid ordered pairs P_1 = {(a, b) : a == b or A[a, b] == 0}
    P1 = [(a, b) for a in range(n) for b in range(n) if a == b or A[a, b] == 0]
    n_p1 = len(P1)

    # Canonical key of a k-tuple of ordered pairs under B_k = Z_2^k rtimes S_k + global swap (u <-> v)!
    def canon_pair_k(pairs_k: tuple[tuple[int, int], ...]) -> tuple[tuple[int, int], ...]:
        fwd = tuple(sorted(min((a, b), (sigma[a], sigma[b])) for a, b in pairs_k))
        bwd = tuple(sorted(min((b, a), (sigma[b], sigma[a])) for a, b in pairs_k))
        return fwd if fwd <= bwd else bwd

    # Enumerate unordered multisets of size k from Z_2-orbits on P_1!
    p1_z2 = sorted(set(min((a, b), (sigma[a], sigma[b])) for a, b in P1))
    z2_sizes = {}
    for a, b in P1:
        key = min((a, b), (sigma[a], sigma[b]))
        z2_sizes[key] = z2_sizes.get(key, 0) + 1

    # Notice: for a multiset m of k Z_2-orbits, its exact ordered count under Z_2^k x S_k is:
    #   (k! / prod(c_i!)) * prod(z2_sizes[o]^c_i)
    # And swapping ALL (a,b) -> (b,a) either maps m to itself (swap_self=True) or to a distinct m' (size sum)!
    ms_info: dict[tuple[tuple[int, int], ...], int] = {}
    for ms in itertools.combinations_with_replacement(p1_z2, k):
        cnts = Counter(ms)
        w = math.factorial(k)
        for o, c in cnts.items():
            w = (w // math.factorial(c)) * (z2_sizes[o] ** c)
        ms_info[ms] = w

    porb_id = {}
    porb_rep = []
    porb_ord_sizes = []
    porb_is_diag = []
    porb_f1_cnt = []
    porb_all_in_e0f1 = []
    for ms, w in ms_info.items():
        bwd = tuple(sorted(min((b, a), (sigma[b], sigma[a])) for a, b in ms))
        ck = ms if ms <= bwd else bwd
        if ck not in porb_id:
            oid = len(porb_rep)
            porb_id[ck] = oid
            porb_rep.append(ck)
            porb_ord_sizes.append(w)
            porb_is_diag.append(all(a == b for a, b in ck))
            if f1_pair is not None:
                fset = {f1_pair, (f1_pair[1], f1_pair[0]), (sigma[f1_pair[0]], sigma[f1_pair[1]]), (sigma[f1_pair[1]], sigma[f1_pair[0]])}
                f_cnt = sum(1 for pr in ck if pr in fset)
                # Note: non-edge in H_9^k means ALL coords in {0, E, F1, N}; in P1 coords are ONLY {0, F1, N}!
                # WAIT A SECOND! Edge coords in H_9^k are NOT in P1!
                # STOP! What an instant catch!!
                # In H_9^k, two vertices u, v are adjacent iff EVERY coord is in {0, E}, and NOT all 0!
                # Two vertices u, v are NON-adjacent iff AT LEAST ONE coord is a non-edge of H_9 ({F1, N})!
                porb_f1_cnt.append(f_cnt)
            else:
                porb_f1_cnt.append(0)
        else:
            porb_ord_sizes[porb_id[ck]] += w

    # WAIT: STOP AND FIX! Above enumerated P1^k (strong-complement of H^k? No, (a,b) in P1 means NEVER edge in H!).
    # In H_9^k, non-edges of H_9^k include coords that ARE edges in H_9 (as long as >= 1 coord is in {F1, N})!
    # So the valid single-coordinate ordered pair set is ALL n^2 pairs (classified into {0, E, F1, N})!
    # Let's build the exact ALL-n^2 Z_2-orbit set and keep ONLY multisets with >= 1 non-edge coord ({F1, N}) OR all-0 (diag)!
    p_all = [(a, b) for a in range(n) for b in range(n)]
    z2_all = sorted(set(min((a, b), (sigma[a], sigma[b])) for a, b in p_all))
    z2_all_sizes = Counter(min((a, b), (sigma[a], sigma[b])) for a, b in p_all)
    fset = set()
    if f1_pair is not None:
        fset = {
            f1_pair, (f1_pair[1], f1_pair[0]),
            (sigma[f1_pair[0]], sigma[f1_pair[1]]),
            (sigma[f1_pair[1]], sigma[f1_pair[0]]),
        }

    def pair_type(a: int, b: int) -> int:
        # 0 = diag (0), 1 = edge (E), 2 = F1, 3 = other non-edge (N)
        if a == b:
            return 0
        if A[a, b] == 1:
            return 1
        if (a, b) in fset:
            return 2
        return 3

    porb_id = {}
    porb_rep = []
    porb_ord_sizes = []
    porb_is_diag = []
    porb_f1_cnt = []
    porb_n_cnt = []

    for ms in itertools.combinations_with_replacement(z2_all, k):
        ts = [pair_type(a, b) for a, b in ms]
        is_diag = all(t == 0 for t in ts)
        is_valid_ne = any(t >= 2 for t in ts)
        if not (is_diag or is_valid_ne):
            continue
        cnts = Counter(ms)
        w = math.factorial(k)
        for o, c in cnts.items():
            w = (w // math.factorial(c)) * (z2_all_sizes[o] ** c)
        bwd = tuple(sorted(min((b, a), (sigma[b], sigma[a])) for a, b in ms))
        ck = ms if ms <= bwd else bwd
        if ck not in porb_id:
            porb_id[ck] = len(porb_rep)
            porb_rep.append(ck)
            porb_ord_sizes.append(w)
            porb_is_diag.append(is_diag)
            porb_f1_cnt.append(sum(1 for t in ts if t == 2))
            porb_n_cnt.append(sum(1 for t in ts if t == 3))
        else:
            porb_ord_sizes[porb_id[ck]] += w

    n_orbs = len(porb_rep)
    sz_arr = np.array(porb_ord_sizes, dtype=np.float64)
    # Verify exact total ordered pair count against (N - E_k)!
    n_edges_1 = int(np.sum(A))
    n_closed_1 = n + n_edges_1
    expected_valid = (n ** (2 * k)) - (n_closed_1 ** k - n ** k)
    assert int(np.sum(sz_arr)) == expected_valid, f"Orbit sum {int(np.sum(sz_arr))} != {expected_valid}"

    diag_orbs = [o for o in range(n_orbs) if porb_is_diag[o]]
    f1_cnt_arr = np.array(porb_f1_cnt, dtype=np.int8)
    n_cnt_arr = np.array(porb_n_cnt, dtype=np.int8)
    # single-F1 lifted: f1_cnt == 1 and n_cnt == 0
    is_single_f1 = (f1_cnt_arr == 1) & (n_cnt_arr == 0)
    # odd-F1 lifted: f1_cnt % 2 == 1 and n_cnt == 0
    is_odd_f1 = ((f1_cnt_arr % 2) == 1) & (n_cnt_arr == 0)

    # Check exact counts first and print!
    dt_orb = round(time.perf_counter() - t0, 3)
    return {
        "n": n, "k": k, "N": n ** k, "sigma": sigma, "Qp": Qp, "Qm": Qm,
        "n_orbs": n_orbs, "porb_rep": porb_rep, "sz_arr": sz_arr,
        "diag_orbs": diag_orbs, "is_single_f1": is_single_f1, "is_odd_f1": is_odd_f1,
        "n_single_f1": int(np.sum(is_single_f1)), "n_odd_f1": int(np.sum(is_odd_f1)),
        "orb_s": dt_orb,
    }


def _to_scs_psd_csc(B_rm: csc_matrix, rk: int) -> csc_matrix:
    from scipy.sparse import diags
    m = rk * (rk + 1) // 2
    scales = np.ones(m, dtype=np.float64)
    idx = 0
    s2 = math.sqrt(2.0)
    for a in range(rk):
        for c in range(a, rk):
            if a < c:
                scales[idx] = s2
            idx += 1
    return (diags(scales, format="csc") @ B_rm).tocsc()


def _unpack_scs_sym(v: np.ndarray, rk: int) -> np.ndarray:
    M = np.empty((rk, rk), dtype=np.float64)
    idx = 0
    inv_s2 = 1.0 / math.sqrt(2.0)
    for a in range(rk):
        for c in range(a, rk):
            if a == c:
                M[a, c] = v[idx]
            else:
                val = v[idx] * inv_s2
                M[a, c] = val
                M[c, a] = val
            idx += 1
    return M


def build_and_solve_h_bk(
    meta: dict,
    mode: str,  # "schrijver", "single_f1", "odd_f1"
    solver_name: str = "SCS_DIRECT",
    eps: float = 1e-5,
    max_iters: int = 20000,
) -> dict:
    """Build exact B_k CSC SDP blocks and solve via direct scs.solve (CPU_INDIRECT) or CLARABEL!"""
    import scs
    from scipy.sparse import eye as sp_eye, vstack as sp_vstack
    t0 = time.perf_counter()
    n, k, N = meta["n"], meta["k"], meta["N"]
    Qp, Qm = meta["Qp"], meta["Qm"]
    np_, nm_ = Qp.shape[1], Qm.shape[1]

    if mode == "schrijver":
        keep_mask = np.ones(meta["n_orbs"], dtype=bool)
        require_nonneg = True
    elif mode == "single_f1":
        keep_mask = ~meta["is_single_f1"]
        require_nonneg = False
    elif mode == "odd_f1":
        keep_mask = ~meta["is_odd_f1"]
        require_nonneg = False
    else:
        raise ValueError(mode)

    keep_idx = np.where(keep_mask)[0]
    n_vars = int(keep_idx.size)
    sz_sub = meta["sz_arr"][keep_idx].astype(np.float64)
    diag_local = [int(np.searchsorted(keep_idx, d)) for d in meta["diag_orbs"]]

    strides = np.array([n ** (k - 1 - j) for j in range(k)], dtype=np.int64)
    u_idx = np.array([sum(meta["porb_rep"][int(o)][j][0] * int(strides[j]) for j in range(k)) for o in keep_idx], dtype=np.int64)
    v_idx = np.array([sum(meta["porb_rep"][int(o)][j][1] * int(strides[j]) for j in range(k)) for o in keep_idx], dtype=np.int64)
    used_verts = np.unique(np.concatenate([u_idx, v_idx]))
    vmap = np.full(N, -1, dtype=np.int32)
    vmap[used_verts] = np.arange(used_verts.size, dtype=np.int32)
    ul = vmap[u_idx]
    vl = vmap[v_idx]

    u_coords = np.empty((used_verts.size, k), dtype=np.int64)
    tmp = used_verts.copy()
    for j in range(k - 1, -1, -1):
        u_coords[:, j] = tmp % n
        tmp //= n

    block_dims = []
    psd_mats = []
    for j in range(k + 1):
        jp, jm = k - j, j
        bp = aligned_sr_copies(np_, jp)
        bm = aligned_sr_copies(nm_, jm)
        U_base = np.array([[1.0]])
        for _ in range(jp):
            U_base = np.kron(U_base, Qp)
        for _ in range(jm):
            U_base = np.kron(U_base, Qm)
        sub_maps = []
        for msub in itertools.combinations(range(k), jm):
            psub = tuple(c for c in range(k) if c not in msub)
            perm_axes = psub + msub
            sub_maps.append(u_coords[:, perm_axes] @ strides)

        for nmp, drp, cp_list in bp:
            for nmm, drm, cm_list in bm:
                rk = cp_list[0].shape[1] * cm_list[0].shape[1]
                copies_u, copies_v = [], []
                for Vp in cp_list:
                    for Vm in cm_list:
                        Q_ts = U_base @ np.kron(Vp, Vm)
                        for idx_base in sub_maps:
                            Q_sub = Q_ts[idx_base, :]
                            copies_u.append(Q_sub[ul, :])
                            copies_v.append(Q_sub[vl, :])
                n_copies = len(copies_u)
                Cu = np.stack(copies_u, axis=0)
                Cv = np.stack(copies_v, axis=0)
                scale = sz_sub / float(n_copies)
                rows, cols, vals = [], [], []
                ridx = 0
                for a in range(rk):
                    ua, va = Cu[:, :, a], Cv[:, :, a]
                    for c in range(a, rk):
                        uc, vc = Cu[:, :, c], Cv[:, :, c]
                        v = (scale * np.sum(ua * vc, axis=0)) if a == c else (scale * 0.5 * np.sum(ua * vc + va * uc, axis=0))
                        nz = np.where(np.abs(v) > 1e-13)[0]
                        if nz.size > 0:
                            rows.append(np.full(nz.size, ridx, dtype=np.int32))
                            cols.append(nz.astype(np.int32))
                            vals.append(v[nz])
                        ridx += 1
                m_tri = rk * (rk + 1) // 2
                B = csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(m_tri, n_vars))
                block_dims.append(rk)
                psd_mats.append((rk, B))

    t_s = time.perf_counter()
    if solver_name == "SCS_DIRECT":
        eq_r = np.zeros(len(diag_local), dtype=np.int32)
        eq_c = np.array(diag_local, dtype=np.int32)
        eq_v = sz_sub[diag_local]
        A_z = csc_matrix((eq_v, (eq_r, eq_c)), shape=(1, n_vars))
        b_z = np.array([1.0], dtype=np.float64)
        parts = [A_z]
        b_parts = [b_z]
        n_l = 0
        if require_nonneg:
            parts.append(-sp_eye(n_vars, format="csc", dtype=np.float64))
            b_parts.append(np.zeros(n_vars, dtype=np.float64))
            n_l = n_vars
        s_dims = []
        for rk, B in psd_mats:
            parts.append(-_to_scs_psd_csc(B, rk))
            b_parts.append(np.zeros(B.shape[0], dtype=np.float64))
            s_dims.append(rk)
        A_scs = sp_vstack(parts, format="csc").astype(np.float64)
        b_scs = np.ascontiguousarray(np.concatenate(b_parts), dtype=np.float64)
        c_scs = np.ascontiguousarray(-sz_sub, dtype=np.float64)
        cone = {"z": 1, "l": n_l, "s": s_dims}
        sol = scs.solve(
            {"A": A_scs, "b": b_scs, "c": c_scs}, cone,
            linear_solver=(scs.LinearSolver.CPU_INDIRECT if k >= 4 else scs.LinearSolver.QDLDL),
            eps_abs=eps, eps_rel=eps, max_iters=max_iters, verbose=False,
        )
        solve_s = round(time.perf_counter() - t_s, 3)
        st = sol["info"]["status"]
        ok = st in ("solved", "solved_inaccurate")
        x_v, y_v, s_v = sol["x"], sol["y"], sol["s"]
        p_obj = float(-np.dot(c_scs, x_v))
        d_obj = float(np.dot(b_scs, y_v))
        p_res = float(np.max(np.abs(A_scs @ x_v + s_v - b_scs)))
        d_res = float(np.max(np.abs(A_scs.T @ y_v + c_scs)))
        off = 1 + n_l
        min_peig, min_deig = 1e9, 1e9
        for rk in s_dims:
            sz_t = rk * (rk + 1) // 2
            if rk == 1:
                min_peig = min(min_peig, float(s_v[off]))
                min_deig = min(min_deig, float(y_v[off]))
            else:
                min_peig = min(min_peig, float(np.min(np.linalg.eigvalsh(_unpack_scs_sym(s_v[off:off + sz_t], rk)))))
                min_deig = min(min_deig, float(np.min(np.linalg.eigvalsh(_unpack_scs_sym(y_v[off:off + sz_t], rk)))))
            off += sz_t
        return {
            "mode": mode, "solver": solver_name, "k": k, "n_vars": n_vars,
            "block_dims": sorted(block_dims, reverse=True),
            "ok": ok, "status": st, "iters": int(sol["info"]["iter"]),
            "val": p_obj, "dual_ub": d_obj, "gap": abs(p_obj - d_obj),
            "root": (p_obj ** (1.0 / k)) if p_obj > 0 else None,
            "dual_ub_root": (d_obj ** (1.0 / k)) if d_obj > 0 else None,
            "p_res": p_res, "d_res": d_res, "min_peig": min_peig, "min_deig": min_deig,
            "build_s": round(t_s - t0, 3), "solve_s": solve_s,
        }

    x = cp.Variable(n_vars, nonneg=require_nonneg)
    cons = [cp.sum(sz_sub[diag_local] @ x[diag_local]) == 1.0]
    for rk, B in psd_mats:
        if rk == 1:
            cons.append(B @ x >= 0.0)
        else:
            ii, jj = np.triu_indices(rk)
            M = cp.Variable((rk, rk), symmetric=True)
            cons.append(M[ii, jj] == B @ x)
            cons.append(M >> 0)
    prob = cp.Problem(cp.Maximize(sz_sub @ x), cons)
    with warnings.catch_warnings(record=True):
        warnings.simplefilter("always")
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=200)
    solve_s = round(time.perf_counter() - t_s, 3)
    ok = prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) and prob.value is not None
    val = float(prob.value) if ok else None
    rt = (val ** (1.0 / k)) if (val is not None and val > 0) else None
    return {
        "mode": mode, "solver": solver_name, "k": k, "n_vars": n_vars,
        "block_dims": sorted(block_dims, reverse=True),
        "ok": ok, "status": str(prob.status), "val": val, "root": rt,
        "build_s": round(t_s - t0, 3), "solve_s": solve_s,
    }


def main() -> None:
    t_all = time.perf_counter()
    # Load H_9 and H_8 from move26a JSON (copied into scratch alongside script)
    d26 = json.loads(Path(__file__).with_name("move26_graphs.json").read_text())
    H9 = np.array(d26["H_9"], dtype=np.int8)
    H8 = np.array(d26["H_8"], dtype=np.int8)
    VT_H9 = 3.31353864
    F1_H9 = (1, 4)

    results: dict = {"n_cores": N_CORES, "runs": {}}

    # Calibrations: H_9^1, H_9^2, H_9^3
    for k in [1, 2, 3]:
        meta = build_h_bk_model(H9, k, f1_pair=F1_H9)
        print(f"\n[H_9^{k}] n_orbs={meta['n_orbs']} single_F1={meta['n_single_f1']} odd_F1={meta['n_odd_f1']} ({meta['orb_s']}s)", flush=True)
        for md in ["schrijver", "single_f1", "odd_f1"]:
            r_cl = build_and_solve_h_bk(meta, md, "CLARABEL")
            print(f"  {md} CL: val={r_cl['val']} rt={r_cl['root']} ({r_cl['status']}, b={r_cl['build_s']}s, s={r_cl['solve_s']}s)", flush=True)
            results["runs"][f"H9_k{k}|{md}|CL"] = r_cl

    # Check H_9^4 orbit counts & block dims first!
    meta4 = build_h_bk_model(H9, 4, f1_pair=F1_H9)
    print(f"\n[H_9^4] n_orbs={meta4['n_orbs']} single_F1={meta4['n_single_f1']} odd_F1={meta4['n_odd_f1']} ({meta4['orb_s']}s)", flush=True)
    results["H9_k4_meta"] = {
        "n_orbs": meta4["n_orbs"], "n_single_f1": meta4["n_single_f1"],
        "n_odd_f1": meta4["n_odd_f1"], "orb_s": meta4["orb_s"],
    }
    out_path = Path(__file__).with_name("move33a_h9pow4_schrijver_wick_out.json")
    out_path.write_text(json.dumps(results, indent=2))

    # Solve H_9^4: direct SCS_DIRECT (CPU_INDIRECT, low RAM!) with full dual-block eigenvalue verification!
    for md in ["single_f1", "odd_f1", "schrijver"]:
        r_scs = build_and_solve_h_bk(meta4, md, "SCS_DIRECT", eps=1e-5, max_iters=20000)
        print(
            f"  H_9^4 {md} SCS_DIRECT: val={r_scs['val']} dub={r_scs.get('dual_ub')} rt={r_scs['root']} "
            f"(gap={r_scs.get('gap'):.2e}, pe={r_scs.get('min_peig'):.1e}, de={r_scs.get('min_deig'):.1e}, "
            f"st={r_scs['status']}, it={r_scs.get('iters')}, b={r_scs['build_s']}s, s={r_scs['solve_s']}s)",
            flush=True,
        )
        results["runs"][f"H9_k4|{md}|SCS_DIRECT"] = r_scs
        out_path.write_text(json.dumps(results, indent=2))

    # H_8^4 control (must stay 3.301694)
    meta8 = build_h_bk_model(H8, 4, f1_pair=None)
    print(f"\n[H_8^4] n_orbs={meta8['n_orbs']} ({meta8['orb_s']}s)", flush=True)
    r8_scs = build_and_solve_h_bk(meta8, "schrijver", "SCS_DIRECT", eps=1e-5, max_iters=20000)
    print(
        f"  H_8^4 schrijver SCS_DIRECT: val={r8_scs['val']} dub={r8_scs.get('dual_ub')} rt={r8_scs['root']} "
        f"(pe={r8_scs.get('min_peig'):.1e}, de={r8_scs.get('min_deig'):.1e}, s={r8_scs['solve_s']}s)",
        flush=True,
    )
    results["runs"]["H8_k4|schrijver|SCS_DIRECT"] = r8_scs

    # Tabulate k * (vt(H_9) - vt'(H_9^k)^{1/k})
    gap_curve = []
    for k in [1, 2, 3, 4]:
        rec = results["runs"].get(f"H9_k{k}|schrijver|CL") or results["runs"].get(f"H9_k{k}|schrijver|SCS_DIRECT")
        if rec and rec["root"] is not None:
            gap = VT_H9 - rec["root"]
            gap_curve.append({"k": k, "root": rec["root"], "gap": gap, "k_times_gap": k * gap})
    results["gap_curve"] = gap_curve
    results["total_s"] = round(time.perf_counter() - t_all, 3)
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nGap curve: {gap_curve}\nSaved {out_path} in {results['total_s']}s", flush=True)


if __name__ == "__main__":
    main()
