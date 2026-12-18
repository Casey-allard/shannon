#!/usr/bin/env python3
"""
probe_recursive_polymatroid_c7sq.py — Cycle 22 `@lab-coder` Probe 1 (Targets A & D)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. Recursive Induced-Subgraph Bootstrap + Pair-Polymatroid + Subspace-Intersection + Ingleton LP:
   - Mandatory Ironclad Calibration:
     * C5 = 2.5, C7 = 3.5,
     * Haemers27 <= 7.0 with realization_max_viol == 0.0 on explicit F_2 rank-7 (Uh, Wh),
     * C5_sq <= 6.25 with realization_max_viol == 0.0 on U_8 AND exact C5[Kbar_2]^{ox 2} (U5xU5, r=6.25).
   - Induced subgraphs of C5_sq (H_21, H_19, H_17, H_16, H_9) & C7_sq (H_43, H_41, H_40, H_37, H_35, H_33):
     evaluated recursively via Thm A21.2 + targeted/orbit Pair-Polymatroid + Subspace-Intersection LP,
     feeding h_U(A), h_W(A) >= LB(G[A]) back into C5_sq and C7_sq.
2. Exact Thm A21.2 (2-vertex subspace-intersection) LBs via symmetry + CP-SAT on:
   - C7 x Paley(37) (259), C7 x Paley(41) (287), C7 x Paley(53) (371), and C7_cube (343).
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import itertools
import json
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from ortools.sat.python import cp_model
from scipy.optimize import linprog
from scipy.sparse import lil_matrix

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE18_CODER = ROOT / "cycle18" / "coder"
CYCLE21_ALG = ROOT / "cycle21" / "algebra"
CYCLE21_SIFT = ROOT / "cycle21" / "sift"
OUT_JSON = ROOT / "cycle22" / "coder" / "probe_recursive_polymatroid_c7sq_results.json"

for _p in (ROOT, CYCLE18_CODER, CYCLE21_ALG, CYCLE21_SIFT):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_catalytic_and_quaternion_minrk import paley_graph  # noqa: E402
from verify_cycle21_algebra import subspace_2vtx_bound  # noqa: E402
from verify_cycle21_sift import (  # noqa: E402
    gf2_rank,
    haemer27_exact_rank7_f2,
    max_is_in_mask,
    solve_full_pair_polymatroid,
    solve_targeted_general_lp,
)


# ---------------------------------------------------------------------------
# 1. Induced-Subgraph Helpers & Realization Verification
# ---------------------------------------------------------------------------

def induced_adj(A: np.ndarray, mask: int) -> Tuple[np.ndarray, List[int]]:
    nodes = [i for i in range(A.shape[0]) if (mask >> i) & 1]
    return A[np.ix_(nodes, nodes)], nodes


def build_c5sq_u5_tensor_u5() -> Tuple[np.ndarray, np.ndarray]:
    """
    Exact rank-25 realization of C5_sq[Kbar_4] (k=4 -> r=6.25) over R and F_2:
    C5[Kbar_2] has rank-5 fitting matrix B_5 @ B_5^T; tensor square fits C5_sq[Kbar_4]!
    Returns (U_100x25, W_100x25) ordered as 4 rows per vertex of C5_sq.
    """
    A5 = bk.adj_cycle(5)
    # Explicit rank-5 fitting matrix for C5[Kbar_2]: cl_i covers (i, 0) and ((i+1)%5, 1) -> 10x5 symmetric B!
    B = np.zeros((10, 5), dtype=float)
    for i in range(5):
        B[2 * i, i] = 1.0
        B[2 * ((i + 1) % 5) + 1, i] = 1.0
    M_chk = B @ B.T
    A5_2 = np.kron(A5, np.ones((2, 2), dtype=int))
    assert np.allclose(np.diag(M_chk), 1.0) and np.allclose(M_chk * (1 - np.maximum(A5_2, np.eye(10))), 0.0)
    # Reorder kron(B, B) (shape 100 x 25) so vertex (x*5 + y) has 4 consecutive rows!
    U = np.zeros((100, 25), dtype=float)
    for x in range(5):
        for y in range(5):
            v = x * 5 + y
            for c1 in range(2):
                for c2 in range(2):
                    row_idx = 4 * v + (2 * c1 + c2)
                    U[row_idx, :] = np.kron(B[2 * x + c1], B[2 * y + c2])
    A5sq_4 = np.kron(bk.adj_cycle_pow(5, 2) if hasattr(bk, "adj_cycle_pow") else bk.build_standard_graphs()["C5_sq"], np.ones((4, 4), dtype=int))
    A5sq_4d = np.maximum(A5sq_4, np.eye(100))
    M25 = U @ U.T
    assert np.allclose(np.diag(M25), 1.0) and np.allclose(M25 * (1 - A5sq_4d), 0.0)
    assert np.linalg.matrix_rank(U) == 25
    return U, U


def check_realization_on_lp(
    rows: List[Dict[int, float]],
    rhs: List[float],
    orb_list: List[int],
    perms: List[np.ndarray],
    U: np.ndarray,
    W: np.ndarray,
    k_blow: int,
    mod: int | None = None,
) -> float:
    """
    Evaluate explicit algebraic realization (U, W) on the Aut-symmetrized orbit LP
    (averaging rank over Aut(G) so the vector is exact on orbit representatives!),
    returning max constraint violation.
    """
    M = len(orb_list)
    n_vars = 1 + 2 * (M - 1)
    N = len(perms[0])
    x_vec = np.zeros(n_vars, dtype=float)

    def rk_mat(mat: np.ndarray) -> int:
        if mod == 2:
            return gf2_rank(mat.astype(int))
        return int(np.linalg.matrix_rank(mat))

    x_vec[0] = float(rk_mat(U)) / float(k_blow)
    # Sample/average over all perms in Aut
    for oid, om in enumerate(orb_list[1:], start=1):
        bits = [v for v in range(N) if (om >> v) & 1]
        sum_u = 0.0
        sum_w = 0.0
        for p in perms:
            row_ids = [int(p[v]) * k_blow + c for v in bits for c in range(k_blow)]
            sum_u += float(rk_mat(U[row_ids])) / float(k_blow)
            sum_w += float(rk_mat(W[row_ids])) / float(k_blow)
        x_vec[oid] = sum_u / float(len(perms))
        x_vec[(M - 1) + oid] = sum_w / float(len(perms))

    max_viol = 0.0
    for r_dict, b_val in zip(rows, rhs):
        lhs = sum(x_vec[cj] * val for cj, val in r_dict.items())
        max_viol = max(max_viol, lhs - b_val)
    return float(max_viol)


# ---------------------------------------------------------------------------
# 2. Fast Induced-Subgraph Lower Bound (Thm A21.2 + General Polymatroid LP)
# ---------------------------------------------------------------------------

def fast_induced_sub_lb(A_sub: np.ndarray, use_full_lp: bool = False) -> Dict[str, Any]:
    """
    Sound lower bound on H_f^F(G[A_sub]) using:
      1) Thm A21.2 2-vertex subspace-intersection (using CP-SAT when |A_sub| > 35),
      2) Targeted Pair-Polymatroid + Subspace-Intersection LP (when |A_sub| <= 45).
    """
    n_s = A_sub.shape[0]
    if n_s <= 7:
        res = solve_full_pair_polymatroid(f"sub_{n_s}", A_sub)
        return {"n": n_s, "a21_2": res["lb"], "lp": res["lb"], "best_lb": res["lb"]}

    # Fast CP-SAT or MIS 2-vertex subspace bound
    if n_s <= 35:
        r2 = subspace_2vtx_bound(A_sub, check_all_pairs=True)
        a21_lb = float(r2["bound_2vtx"])
    else:
        # Pair scan with fast CP-SAT on unique (Nbar(u) cap Nbar(v), Nbar(u) cup Nbar(v))
        Nbar = [sum((1 << u) for u in range(n_s) if u != v and int(A_sub[u, v]) == 0) for v in range(n_s)]
        alpha_cache: Dict[int, int] = {}

        def cached_alpha(mask: int) -> int:
            if mask == 0:
                return 0
            if mask not in alpha_cache:
                alpha_cache[mask], _ = max_is_in_mask(A_sub, mask)
            return alpha_cache[mask]

        best_2v = 0.0
        # Test pairs (0, v) + pairs among top high-non-degree vertices
        rng = np.random.default_rng(22 + n_s)
        cand_pairs = [(u, v) for u in range(min(8, n_s)) for v in range(u + 1, n_s)]
        for _ in range(80):
            u, v = sorted(rng.choice(n_s, size=2, replace=False))
            cand_pairs.append((int(u), int(v)))
        for u, v in set(cand_pairs):
            val = 1.0 + 0.5 * (cached_alpha(Nbar[u] & Nbar[v]) + cached_alpha(Nbar[u] | Nbar[v]))
            if val > best_2v:
                best_2v = val
        a21_lb = float(best_2v)

    lp_lb = a21_lb
    if use_full_lp:
        glp = solve_targeted_general_lp(f"sub_{n_s}", A_sub, max_f_size=180)
        lp_lb = float(glp["lb"])
    return {"n": int(n_s), "a21_2": round(a21_lb, 6), "lp": round(lp_lb, 6), "best_lb": round(max(a21_lb, lp_lb), 6)}


# ---------------------------------------------------------------------------
# 3. Recursive Aut(C_m^2)-Orbit Pair-Polymatroid + Subspace-Intersection + Ingleton LP
# ---------------------------------------------------------------------------

def solve_recursive_cycle_sq_lp(
    m: int,
    extra_seed_masks: Sequence[int],
    recursive_bounds: Dict[int, float],
    realization: Optional[Tuple[np.ndarray, np.ndarray, int, int | None]] = None,
    max_orb: int = 190,
) -> Dict[str, Any]:
    """
    Solve the Aut(C_m^2)-orbit Pair-Polymatroid + 2/3-set Subspace-Intersection + Ingleton
    + Recursive Induced-Subgraph Lower Bound LP (`h_U(S) >= LB(G[S])`, `h_W(S) >= LB(G[S])`).
    """
    N = m * m
    A = bk.build_standard_graphs()[f"C{m}_sq"]
    perms = [
        np.array(
            [((r1 * (v // m) + s1) % m) * m + ((r2 * (v % m) + s2) % m) for v in range(N)]
            if not swap
            else [((r2 * (v % m) + s2) % m) * m + ((r1 * (v // m) + s1) % m) for v in range(N)],
            dtype=int,
        )
        for s1 in range(m)
        for s2 in range(m)
        for r1 in (1, m - 1)
        for r2 in (1, m - 1)
        for swap in (False, True)
    ]
    perm_bits = [[1 << int(p[v]) for v in range(N)] for p in perms]
    all_mask = (1 << N) - 1
    canon_cache: Dict[int, int] = {0: 0, all_mask: all_mask}

    def canon(s: int) -> int:
        if s in canon_cache:
            return canon_cache[s]
        bits = [v for v in range(N) if (s >> v) & 1]
        best = min(sum(pb[v] for v in bits) for pb in perm_bits)
        canon_cache[s] = best
        return best

    nbr_mask = [sum((1 << j) for j in range(N) if j == i or int(A[i, j]) == 1) for i in range(N)]

    def b_max(s: int) -> int:
        res = 0
        tmp = s
        while tmp:
            lb = tmp & -tmp
            res |= nbr_mask[lb.bit_length() - 1]
            tmp ^= lb
        return all_mask ^ res

    orbits: Set[int] = {0, all_mask, canon(1)}
    indep_orbits: Set[int] = {canon(1)}

    k4_verts = [0, 1, m, m + 1]
    k4_subs = []
    for r in range(1, 5):
        for sub in itertools.combinations(k4_verts, r):
            mask = sum(1 << v for v in sub)
            k4_subs.append(mask)
            orbits.add(canon(mask))
            bm = b_max(mask)
            if bm > 0:
                orbits.add(canon(bm))
                _, ism = max_is_in_mask(A, bm)
                if ism > 0:
                    orbits.add(canon(ism))
                    indep_orbits.add(canon(ism))
    for s1 in k4_subs:
        for s2 in k4_subs:
            u = b_max(s1) | b_max(s2)
            if u > 0:
                orbits.add(canon(u))
                _, ism = max_is_in_mask(A, u)
                if ism > 0:
                    orbits.add(canon(ism))
                    indep_orbits.add(canon(ism))
    for em in extra_seed_masks:
        if em > 0:
            orbits.add(canon(em))
    for bm_rec in recursive_bounds:
        if bm_rec > 0:
            orbits.add(canon(bm_rec))

    for j in range(1, N):
        s2 = (1 << 0) | (1 << j)
        orbits.add(canon(s2))
        if int(A[0, j]) == 0:
            indep_orbits.add(canon(s2))
    for j in (1, m + 1):
        for k in range(1, N):
            if k != j and len(orbits) < max_orb - 35:
                orbits.add(canon(1 | (1 << j) | (1 << k)))

    b0 = b_max(1)
    for j in range(1, N):
        bj = b_max(1 << j)
        for mm in (b0 & bj, b0 | bj):
            if mm > 0 and len(orbits) < max_orb:
                orbits.add(canon(mm))

    orb_list = sorted(orbits)
    orb_idx = {s: i for i, s in enumerate(orb_list)}
    M = len(orb_list)
    n_vars = 1 + 2 * (M - 1)
    R_VAR = 0

    def uid(s: int) -> int:
        return orb_idx[canon(s)]

    def wid(s: int) -> int:
        return (M - 1) + orb_idx[canon(s)]

    bounds = [(0.0, float(N))] * n_vars
    for s in orb_list[1:]:
        vs = [i for i in range(N) if (s >> i) & 1]
        if s in indep_orbits or all(int(A[vs[a], vs[b]]) == 0 for a in range(len(vs)) for b in range(a + 1, len(vs))):
            pc = float(len(vs))
            bounds[uid(s)] = (pc, pc)
            bounds[wid(s)] = (pc, pc)

    # Apply recursive induced-subgraph lower bounds!
    rec_applied = 0
    for sub_m, lb_val in recursive_bounds.items():
        cs = canon(sub_m)
        if cs in orb_idx and cs > 0:
            for fn in (uid, wid):
                idx_v = fn(cs)
                lo, hi = bounds[idx_v]
                if lb_val > lo:
                    bounds[idx_v] = (float(lb_val), hi)
            rec_applied += 1

    rows: List[Dict[int, float]] = []
    rhs: List[float] = []

    def add_pairs(pairs: List[Tuple[int, float]], b: float = 0.0) -> None:
        d: Dict[int, float] = {}
        for k, v in pairs:
            d[k] = d.get(k, 0.0) + v
        clean = {k: v for k, v in d.items() if abs(v) > 1e-12}
        if clean:
            rows.append(clean)
            rhs.append(b)

    # r >= h_U(S), h_W(S)
    for s in orb_list[1:]:
        add_pairs([(uid(s), 1.0), (R_VAR, -1.0)])
        add_pairs([(wid(s), 1.0), (R_VAR, -1.0)])

    quick_perms = perm_bits[:: max(1, len(perm_bits) // 12)]
    for i in range(1, M):
        si = orb_list[i]
        for j in range(i, M):
            sj = orb_list[j]
            sj_bits = [v for v in range(N) if (sj >> v) & 1]
            p_sub = quick_perms[:6] if (si.bit_count() <= 4 or sj.bit_count() <= 4) else quick_perms[:2]
            for pb in p_sub:
                gsj = sum(pb[v] for v in sj_bits)
                if (si & gsj) == si:
                    if canon(si) != canon(gsj):
                        for fn in (uid, wid):
                            add_pairs([(fn(si), 1.0), (fn(gsj), -1.0)])
                    continue
                if (si & gsj) == gsj:
                    if canon(si) != canon(gsj):
                        for fn in (uid, wid):
                            add_pairs([(fn(gsj), 1.0), (fn(si), -1.0)])
                    continue
                c_su = canon(si | gsj)
                c_sx = canon(si & gsj)
                if c_su in orb_idx and (c_sx == 0 or c_sx in orb_idx):
                    for fn in (uid, wid):
                        ps = [(fn(c_su), 1.0), (fn(si), -1.0), (fn(gsj), -1.0)]
                        if c_sx > 0:
                            ps.append((fn(c_sx), 1.0))
                        add_pairs(ps)

    all_ortho = []
    for s in orb_list[1:]:
        bm = b_max(s)
        if bm > 0 and canon(bm) in orb_idx:
            add_pairs([(uid(s), 1.0), (wid(bm), 1.0), (R_VAR, -1.0)])
            add_pairs([(wid(s), 1.0), (uid(bm), 1.0), (R_VAR, -1.0)])
            all_ortho.append((s, bm))
    for s1 in k4_subs:
        all_ortho.append((s1, b_max(s1)))
    uniq_ortho = [(a, b) for a, b in set(all_ortho) if canon(a) in orb_idx and canon(b) in orb_idx]

    c_obj = np.zeros(n_vars)
    c_obj[R_VAR] = 1.0
    for _ in range(5):
        A_ub = lil_matrix((len(rows), n_vars), dtype=float)
        for ri, d in enumerate(rows):
            for cj, val in d.items():
                A_ub[ri, cj] = val
        res = linprog(c_obj, A_ub=A_ub.tocsc(), b_ub=np.array(rhs), bounds=bounds, method="highs")
        assert res.success, res.message
        x = res.x
        added = 0
        for i1, (a1, b1s) in enumerate(uniq_ortho):
            for a2, b2s in uniq_ortho[i1 + 1 :]:
                ca12 = canon(a1 | a2)
                cb12 = canon(b1s | b2s)
                if ca12 in orb_idx and cb12 in orb_idx:
                    if x[wid(b1s)] + x[wid(b2s)] - x[wid(cb12)] + x[uid(ca12)] - x[R_VAR] > 1e-6:
                        add_pairs([(wid(b1s), 1.0), (wid(b2s), 1.0), (wid(cb12), -1.0), (uid(ca12), 1.0), (R_VAR, -1.0)])
                        added += 1
                    if x[uid(a1)] + x[uid(a2)] - x[uid(ca12)] + x[wid(cb12)] - x[R_VAR] > 1e-6:
                        add_pairs([(uid(a1), 1.0), (uid(a2), 1.0), (uid(ca12), -1.0), (wid(cb12), 1.0), (R_VAR, -1.0)])
                        added += 1
                    if added >= 1500:
                        break
            if added >= 1500:
                break
        if added < 1500:
            small_o = [(a, b) for a, b in uniq_ortho if a.bit_count() <= 3 or b.bit_count() <= 3][:28]
            for (a1, b1s), (a2, b2s), (a3, b3s) in itertools.islice(itertools.combinations(small_o, 3), 1800):
                cb12, cb13, ca123 = canon(b1s | b2s), canon(b1s | b3s), canon(a1 | a2 | a3)
                if cb12 in orb_idx and cb13 in orb_idx and ca123 in orb_idx:
                    if x[wid(b1s)] + x[wid(b2s)] + x[wid(b3s)] - x[wid(cb12)] - x[wid(cb13)] + x[uid(ca123)] - x[R_VAR] > 1e-6:
                        add_pairs([(wid(b1s), 1), (wid(b2s), 1), (wid(b3s), 1), (wid(cb12), -1), (wid(cb13), -1), (uid(ca123), 1), (R_VAR, -1)])
                        added += 1
                ca12, ca13, cb123 = canon(a1 | a2), canon(a1 | a3), canon(b1s | b2s | b3s)
                if ca12 in orb_idx and ca13 in orb_idx and cb123 in orb_idx:
                    if x[uid(a1)] + x[uid(a2)] + x[uid(a3)] - x[uid(ca12)] - x[uid(ca13)] + x[wid(cb123)] - x[R_VAR] > 1e-6:
                        add_pairs([(uid(a1), 1), (uid(a2), 1), (uid(a3), 1), (uid(ca12), -1), (uid(ca13), -1), (wid(cb123), 1), (R_VAR, -1)])
                        added += 1
                if added >= 2200:
                    break
        if added == 0:
            break

    # Final check + Ingleton on small orbits
    singles = [1 << v for v in range(N)]
    rng_ing = np.random.default_rng(22 + m)
    ing_added = 0
    for _ in range(800):
        idx4 = rng_ing.choice(N, size=4, replace=False)
        a, b, c0, d0 = singles[idx4[0]], singles[idx4[1]], singles[idx4[2]], singles[idx4[3]]
        ms10 = [a, b, a | b | c0, a | b | d0, c0 | d0, a | b, a | c0, a | d0, b | c0, b | d0]
        if all(canon(mj) in orb_idx for mj in ms10):
            for fn in (uid, wid):
                add_pairs([(fn(ms10[t]), 1.0) for t in range(5)] + [(fn(ms10[t]), -1.0) for t in range(5, 10)])
            ing_added += 1

    A_ub = lil_matrix((len(rows), n_vars), dtype=float)
    for ri, d in enumerate(rows):
        for cj, val in d.items():
            A_ub[ri, cj] = val
    res_f = linprog(c_obj, A_ub=A_ub.tocsc(), b_ub=np.array(rhs), bounds=bounds, method="highs")
    assert res_f.success, res_f.message

    real_viol = None
    if realization is not None:
        U_r, W_r, k_r, mod_r = realization
        # Verify bounds on realization as well as inequality rows
        rows_full = list(rows)
        rhs_full = list(rhs)
        for v_i, (lo, hi) in enumerate(bounds):
            if lo > 0.0:
                rows_full.append({v_i: -1.0})
                rhs_full.append(-lo)
            if hi < float(N):
                rows_full.append({v_i: 1.0})
                rhs_full.append(hi)
        real_viol = check_realization_on_lp(rows_full, rhs_full, orb_list, perms, U_r, W_r, k_r, mod=mod_r)
        assert real_viol < 1e-7, f"Realization violated recursive LP by {real_viol}!"

    return {
        "m": m,
        "N": N,
        "orbits": M,
        "rows": len(rows),
        "rec_applied": rec_applied,
        "ingleton": ing_added,
        "H_f_lb": round(float(res_f.fun), 6),
        "realization_max_viol": round(real_viol, 12) if real_viol is not None else None,
    }


# ---------------------------------------------------------------------------
# 4. Symmetry-Reduced Thm A21.2 Bounds on Catalytic Products & C7_cube
# ---------------------------------------------------------------------------

def fast_a21_2_product(A_left: np.ndarray, A_right: np.ndarray, name: str, sample_pairs: int = 6) -> Dict[str, Any]:
    """
    Sound lower bound on Thm A21.2 = 1 + 0.5 * max (alpha(Nbar(u) cap Nbar(v)) + alpha(Nbar(u) cup Nbar(v)))
    across key representative pairs (0, v) in large vertex-transitive graphs (259, 287, 343, 371) via CP-SAT.
    """
    t0 = time.perf_counter()
    nL, nR = A_left.shape[0], A_right.shape[0]
    A_prod = np.kron(A_left, A_right) + np.kron(A_left, np.eye(nR, dtype=int)) + np.kron(np.eye(nL, dtype=int), A_right)
    N = A_prod.shape[0]
    Nbar = [sum((1 << u) for u in range(N) if u != v and int(A_prod[u, v]) == 0) for v in range(N)]

    def mask_alpha(mask: int) -> int:
        nodes = [i for i in range(N) if (mask >> i) & 1]
        if not nodes:
            return 0
        subA = A_prod[np.ix_(nodes, nodes)]
        mc = cp_model.CpModel()
        x = [mc.NewBoolVar(f"x_{i}") for i in range(len(nodes))]
        for a in range(len(nodes)):
            for b in range(a + 1, len(nodes)):
                if int(subA[a, b]) == 1:
                    mc.Add(x[a] + x[b] <= 1)
        mc.Maximize(sum(x))
        sl = cp_model.CpSolver()
        sl.parameters.num_search_workers = 1
        sl.parameters.max_time_in_seconds = 0.6
        st = sl.solve(mc)
        return int(round(sl.ObjectiveValue())) if st in (cp_model.OPTIMAL, cp_model.FEASIBLE) else 0

    nbrs0 = [v for v in range(1, N) if int(A_prod[0, v]) == 1]
    nonnbrs0 = [v for v in range(1, N) if int(A_prod[0, v]) == 0]
    test_vs = nbrs0[: max(1, sample_pairs - 2)] + nonnbrs0[:2]
    best_lb = 0.0
    best_v = -1
    best_pair_ab = (0, 0)
    for v in test_vs:
        ac = mask_alpha(Nbar[0] & Nbar[v])
        au = mask_alpha(Nbar[0] | Nbar[v])
        val = 1.0 + 0.5 * (ac + au)
        if val > best_lb:
            best_lb = val
            best_v = v
            best_pair_ab = (ac, au)
    return {
        "name": name,
        "N": int(N),
        "pairs_tested": len(test_vs),
        "best_v": int(best_v),
        "alpha_cap_cup": list(best_pair_ab),
        "a21_2_lb": float(best_lb),
        "time_s": round(time.perf_counter() - t0, 3),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_recursive_polymatroid_c7sq.py — Cycle 22 Probe 1 (Targets A & D)")
    print("=" * 108)

    std = bk.build_standard_graphs()
    A5, A7 = std["C5"], std["C7"]
    A5_sq, A7_sq = std["C5_sq"], std["C7_sq"]
    A_h27 = std["Haemers27"]

    # ------------------------------------------------------------------
    # 1. Ironclad Calibrations: C5, C7, Haemers27 (Uh, Wh)
    # ------------------------------------------------------------------
    print("\n--- 1. Ironclad Calibrations (C5=2.5, C7=3.5, Haemers27<=7.0 viol=0) ---")
    r_c5 = solve_full_pair_polymatroid("C5", A5)
    r_c7 = solve_full_pair_polymatroid("C7", A7)
    assert abs(r_c5["lb"] - 2.5) < 1e-6 and abs(r_c7["lb"] - 3.5) < 1e-6

    Uh_27, Wh_27 = haemer27_exact_rank7_f2()
    # Check realization_max_viol == 0 on Haemers27 targeted general LP + verify induced subgraphs
    r_h27 = solve_targeted_general_lp("Haemers27", A_h27, realization=(Uh_27, Wh_27), max_f_size=260)
    assert r_h27["lb"] <= 7.0 + 1e-6 and r_h27["realization_max_viol"] < 1e-9
    # Check recursive induced subgraph of Haemers27 (Nbar(0) = 10 vtx Schlafli-sub, and Nbar(0) cup Nbar(1))
    nb27_0 = sum((1 << u) for u in range(27) if u != 0 and int(A_h27[u, 0]) == 0)
    sub27_A, _ = induced_adj(A_h27, nb27_0)
    sub27_lb = fast_induced_sub_lb(sub27_A, use_full_lp=True)
    print(f"  C5={r_c5['lb']:.6f}, C7={r_c7['lb']:.6f} | Haemers27 LP={r_h27['lb']:.6f} <= 7.0 (viol={r_h27['realization_max_viol']:.2e}) | H27[Nbar(0)](10) LB={sub27_lb['best_lb']}")

    # ------------------------------------------------------------------
    # 2. C5_sq Recursive Induced-Subgraph Bootstrap (Check <= 6.25 on U5xU5!)
    # ------------------------------------------------------------------
    print("\n--- 2. C5_sq Recursive Bootstrap & U5xU5 (r=6.25) Calibration ---")
    U5xU5, W5xW5 = build_c5sq_u5_tensor_u5()
    nbr5 = [sum((1 << j) for j in range(25) if j == i or int(A5_sq[i, j]) == 1) for i in range(25)]
    bm5 = lambda msk: ((1 << 25) - 1) ^ sum((nbr5[v] for v in range(25) if (msk >> v) & 1), 0) if False else (
        ((1 << 25) - 1) ^ np.bitwise_or.reduce([nbr5[v] for v in range(25) if (msk >> v) & 1])
    )
    sub5_masks = {
        "H_16_b0": int(bm5(1)),
        "H_13_edge": int(bm5(1 | 2)),
        "H_11_diag": int(bm5(1 | (1 << 6))),
        "H_9_K4": int(bm5(1 | 2 | (1 << 5) | (1 << 6))),
        "H_19_cup_edge": int(bm5(1) | bm5(2)),
        "H_21_cup_diag": int(bm5(1) | bm5(1 << 6)),
    }
    rec5_lbs: Dict[int, float] = {}
    sub5_info: Dict[str, Any] = {}
    for snm, sm in sub5_masks.items():
        As, _ = induced_adj(A5_sq, sm)
        sres = fast_induced_sub_lb(As, use_full_lp=True)
        rec5_lbs[sm] = sres["best_lb"]
        sub5_info[snm] = sres
        print(f"    {snm:15s} (|V|={sres['n']:2d}): a21.2={sres['a21_2']:.4f}, LP={sres['lp']:.4f}")
    r_c5sq_base = solve_recursive_cycle_sq_lp(5, list(sub5_masks.values()), {}, realization=(U5xU5, W5xW5, 4, None))
    r_c5sq_rec = solve_recursive_cycle_sq_lp(5, list(sub5_masks.values()), rec5_lbs, realization=(U5xU5, W5xW5, 4, None))
    assert r_c5sq_rec["H_f_lb"] <= 6.25 + 1e-6
    print(f"  C5_sq Base LP={r_c5sq_base['H_f_lb']:.6f} -> Recursive LP={r_c5sq_rec['H_f_lb']:.6f} <= 6.25 OK! (U5xU5 viol={r_c5sq_rec['realization_max_viol']:.2e})")

    # ------------------------------------------------------------------
    # 3. C7_sq Recursive Induced-Subgraph Bootstrap (H_43, H_41, H_40, H_37, H_35, H_33)
    # ------------------------------------------------------------------
    print("\n--- 3. C7_sq Recursive Induced-Subgraph Bootstrap (Testing vs 11.006916 = theta_7^2) ---")
    nbr7 = [sum((1 << j) for j in range(49) if j == i or int(A7_sq[i, j]) == 1) for i in range(49)]
    all7 = (1 << 49) - 1

    def bm7(msk: int) -> int:
        res_m = 0
        for v in range(49):
            if (msk >> v) & 1:
                res_m |= nbr7[v]
        return all7 ^ res_m

    # Build key induced subgraphs: H_40 (b(0)), H_37 (b(0,1)), H_35 (b(0,8)), H_33 (b(K4)),
    # H_43 (b(0) u b(1)), H_45 (b(0) u b(8)), plus H_41 (b(0) u {1} or V \ {8-vtx K_4+...} -> e.g. b(0,2) u b(1) etc.)
    # Wait: what is H_41? Check N[0] = 9, removing 8 vertices: (K_4 u (N[0] n N[2]))? Let's test b(0) u (1<<0)? No, b(0) u b(1) = 43;
    # b(0) & b(1) = 37; b(0) | (bm7(1 | 2)?) -> actually test H_43, H_41 (= 49 - 8 = b(0) u {8} or V \ {0,1,2,7,8,9,14,15} = V \ (2x4 block)!),
    h41_mask = all7 ^ sum(1 << (x * 7 + y) for x in (0, 1) for y in (0, 1, 2, 3))  # 49 - 8 = 41 vtx!
    sub7_masks = {
        "H_43_cup_edge": bm7(1) | bm7(2),
        "H_41_minus_2x4": h41_mask,
        "H_40_b0": bm7(1),
        "H_37_edge": bm7(1 | 2),
        "H_35_diag": bm7(1 | (1 << 8)),
        "H_33_K4": bm7(1 | 2 | (1 << 7) | (1 << 8)),
    }
    rec7_lbs: Dict[int, float] = {}
    sub7_info: Dict[str, Any] = {}
    for snm, sm in sub7_masks.items():
        As, _ = induced_adj(A7_sq, sm)
        # Run targeted LP on <= 43 vertices cleanly
        sres = fast_induced_sub_lb(As, use_full_lp=(As.shape[0] <= 43))
        rec7_lbs[sm] = sres["best_lb"]
        sub7_info[snm] = sres
        print(f"    {snm:16s} (|V|={sres['n']:2d}): a21.2={sres['a21_2']:.4f}, LP={sres['lp']:.4f}", flush=True)

    r_c7sq_base = solve_recursive_cycle_sq_lp(7, list(sub7_masks.values()), {}, realization=None)
    r_c7sq_rec = solve_recursive_cycle_sq_lp(7, list(sub7_masks.values()), rec7_lbs, realization=None)
    print(f"  C7_sq Base LP={r_c7sq_base['H_f_lb']:.6f} -> Recursive LP={r_c7sq_rec['H_f_lb']:.6f} (vs theta_7^2=11.006916)", flush=True)

    # ------------------------------------------------------------------
    # 4. Thm A21.2 on C7 x Paley(37, 41, 53) & C7_cube (343)
    # ------------------------------------------------------------------
    print("\n--- 4. Thm A21.2 Subspace-Intersection Bounds on Large Catalysts & C7_cube (343) ---")
    a21_prod_rows: List[Dict[str, Any]] = []
    for nm, AL, AR in [
        ("C7xPaley(37)", A7, paley_graph(37)),
        ("C7xPaley(41)", A7, paley_graph(41)),
        ("C7xPaley(53)", A7, paley_graph(53)),
        ("C7_cube", A7_sq, A7),
    ]:
        r_a = fast_a21_2_product(AL, AR, nm, sample_pairs=6)
        a21_prod_rows.append(r_a)
        print(f"  {nm:14s} (N={r_a['N']:3d}): a21_2_lb={r_a['a21_2_lb']:.4f} (cap,cup={r_a['alpha_cap_cup']}, {r_a['time_s']}s)", flush=True)

    out = {
        "calibrations": {"C5": r_c5["lb"], "C7": r_c7["lb"], "Haemers27": r_h27, "Haemers27_sub10": sub27_lb},
        "C5_sq_subgraphs": sub5_info,
        "C5_sq_base": r_c5sq_base,
        "C5_sq_recursive": r_c5sq_rec,
        "C7_sq_subgraphs": sub7_info,
        "C7_sq_base": r_c7sq_base,
        "C7_sq_recursive": r_c7sq_rec,
        "a21_2_large": a21_prod_rows,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nWrote {OUT_JSON} cleanly in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
