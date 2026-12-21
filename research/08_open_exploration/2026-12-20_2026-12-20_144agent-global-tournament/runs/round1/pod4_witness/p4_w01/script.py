#!/usr/bin/env python3
"""Flat-spectrum independent set synthesis in C_7^{boxtimes 4} (v2: fast dual-track).

Role: p4_w01 (pod4_witness)
Tracks:
  1. Certified 35-orbit D_{14}^4 x S_4 symmetry-reduced Delsarte LP/QP lower bounds
     (rigorous floor on max|xhat|, sum|xhat|^4, and b=1 mass range for EVERY
     independent set of size M in C_7^{boxtimes 4}).
  2. Track A (Bottom-Up Flat Continuation):
     Start from scratch, flatten M=90 and M=95 aggressively, then grow M=95->96->...->108
     using exact (1->2) growth + conflict-free plateau moves + Fourier-flattening SA,
     seeking the flattest possible independent sets at M >= 90, 95, 100+ WITHOUT touching
     the Bohr-structured staged M=108 code.
  3. Track B (Top-Down Deformation of Staged M=108):
     Start from staged M=108 (and random subsets at M=100..107) and apply strong
     Fourier-flattening hard 1-swaps + conflict tunneling + explicit 3-coset Bohr polish
     to measure whether staged M=108 and nearby sizes are Bohr-locked or flattenable.

Normalization (matches Master Obstruction Map Buckets 12 & 18):
  xhat(chi) = (1 / |I|) * sum_{v in I} exp(-2*pi*i * (chi . v) / 7)
  so xhat(0) = 1, sum_{all chi} |xhat(chi)|^2 = 7^4 / |I|,
  sum_{all chi} |xhat(chi)|^4 = (7^4 / |I|^4) * E_add(I).
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import cvxpy as cp
import numpy as np

D = 4
Q = 7
N = Q**D  # 2401
REPO_ROOT = Path(__file__).resolve().parents[7]
STAGED_D4_PATH = (
    REPO_ROOT
    / "research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json"
)
OUT_DIR = Path(__file__).resolve().parent


def build_graph_and_tables() -> dict:
    """Precompute Z_7^4 coordinates, adjacency lists, and half-spectrum characters."""
    coords = np.indices((Q,) * D).reshape(D, -1).T.astype(np.int64)
    offs = np.indices((3,) * D).reshape(D, -1).T - 1
    offs = offs[np.any(offs != 0, axis=1)]
    strides = np.array([Q ** (D - 1 - j) for j in range(D)], dtype=np.int64)

    nbrs = np.empty((N, 80), dtype=np.int32)
    adj_bool = np.zeros((N, N), dtype=bool)
    for v in range(N):
        nb_idx = (((coords[v][None, :] + offs) % Q) @ strides).astype(np.int32)
        nbrs[v] = nb_idx
        adj_bool[v, nb_idx] = True

    pair_mask = np.zeros(N, dtype=bool)
    for chi_idx in range(1, N):
        c = coords[chi_idx]
        neg_idx = int(np.dot((-c) % Q, strides))
        if chi_idx < neg_idx:
            pair_mask[chi_idx] = True
    half_idx = np.where(pair_mask)[0]
    assert len(half_idx) == (N - 1) // 2
    half_chis = coords[half_idx]

    dots_half = ((coords @ half_chis.T) % Q).astype(np.int8)
    omega = np.exp(-2j * np.pi * np.arange(Q) / Q)
    Er32 = np.ascontiguousarray(omega.real[dots_half], dtype=np.float32)
    Ei32 = np.ascontiguousarray(omega.imag[dots_half], dtype=np.float32)

    # Exact Lovasz M(e_Lov) eigenvalues along each character
    e_lov = 1.0 / (2.0 * math.cos(math.pi / Q))
    lam1 = 1.0 + 2.0 * e_lov * np.cos(2.0 * np.pi * np.arange(Q) / Q)
    lam1[np.abs(lam1) < 1e-12] = 0.0
    lam_all = np.ones(N, dtype=np.float64)
    for j in range(D):
        lam_all *= lam1[coords[:, j]]

    b_weight_all = np.sum((coords == 3) | (coords == 4), axis=1)
    b_weight_half = b_weight_all[half_idx]
    hamming_all = np.sum(coords != 0, axis=1)

    # Precompute 3-coset Fourier weights for fast Bohr-bias proxy on half-spectrum
    # Note: 1_{0,1,2} has Fourier coeff exp(-2pi i k/7) * (1 + 2 cos(2pi k/7))
    return {
        "coords": coords,
        "strides": strides,
        "nbrs": nbrs,
        "adj_bool": adj_bool,
        "half_idx": half_idx,
        "half_chis": half_chis,
        "dots_half": dots_half,
        "Er32": Er32,
        "Ei32": Ei32,
        "lam_all": lam_all,
        "b_weight_all": b_weight_all,
        "b_weight_half": b_weight_half,
        "hamming_all": hamming_all,
    }


def verify_exact_independent_set(verts: list[int] | np.ndarray, coords: np.ndarray) -> tuple[bool, int]:
    """Independent O(M^2) exact zero-conflict verification directly on Z_7^4 coordinates."""
    v_arr = np.asarray(verts, dtype=np.int64)
    if v_arr.ndim != 1 or len(v_arr) == 0:
        return False, -1
    if np.any(v_arr < 0) or np.any(v_arr >= N):
        return False, -1
    if len(set(v_arr.tolist())) != len(v_arr):
        return False, -1
    pts = coords[v_arr]
    if np.any(pts < 0) or np.any(pts >= Q):
        return False, -1
    diffs = (pts[:, None, :] - pts[None, :, :]) % Q
    dist = np.minimum(diffs, Q - diffs)
    adj = np.all(dist <= 1, axis=2)
    conflicts = int((np.sum(adj) - len(v_arr)) // 2)
    return conflicts == 0, conflicts


def rank_mod7(rows: list[tuple[int, ...]]) -> int:
    """Exact rank over F_7 via Gaussian elimination."""
    if not rows:
        return 0
    A = [[int(x) % Q for x in r] for r in rows]
    m, n = len(A), len(A[0])
    rk = 0
    for col in range(n):
        piv = None
        for r in range(rk, m):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        A[rk], A[piv] = A[piv], A[rk]
        inv = pow(A[rk][col], -1, Q)
        A[rk] = [(x * inv) % Q for x in A[rk]]
        for r in range(m):
            if r != rk and A[r][col] != 0:
                f = A[r][col]
                A[r] = [(A[r][c] - f * A[rk][c]) % Q for c in range(n)]
        rk += 1
    return rk


def compute_full_metrics(verts: list[int] | np.ndarray, tbl: dict) -> dict:
    """Exact full-FFT + all-1200-mode-pair Bohr-bias + Lovasz verification."""
    coords = tbl["coords"]
    half_chis = tbl["half_chis"]
    dots_half = tbl["dots_half"]
    lam_all = tbl["lam_all"]
    b_weight_all = tbl["b_weight_all"]
    hamming_all = tbl["hamming_all"]

    v_arr = np.asarray(verts, dtype=np.int64)
    M = len(v_arr)
    ok, conflicts = verify_exact_independent_set(v_arr, coords)
    assert ok and conflicts == 0, f"Invalid independent set: ok={ok}, conflicts={conflicts}"

    pts = coords[v_arr]
    grid = np.zeros((Q,) * D, dtype=np.float64)
    grid[pts[:, 0], pts[:, 1], pts[:, 2], pts[:, 3]] = 1.0
    F = np.fft.fftn(grid)
    xhat = F / float(M)
    mag2 = (np.abs(xhat).ravel()) ** 2
    mag = np.sqrt(mag2)

    nz = np.arange(N) > 0
    sum_all_m2 = float(np.sum(mag2))
    sum_nz_m2 = float(np.sum(mag2[nz]))
    max_xhat_nz = float(np.max(mag[nz]))
    max_xhat_b1 = float(np.max(mag[b_weight_all == 1]))
    l4_sum_nz = float(np.sum(mag2[nz] ** 2))
    l4_sum_all = float(np.sum(mag2 ** 2))
    l4_norm_nz = float(l4_sum_nz ** 0.25)
    E_add = float(np.sum(np.abs(F) ** 4) / N)
    E_add_over_M3 = E_add / (M ** 3)
    parseval_err = abs(sum_all_m2 - N / M)
    lovasz_err = abs(float(np.sum(lam_all * mag2)) - N / M)

    b_mass = {f"b{b}": float(np.sum(mag2[(b_weight_all == b) & nz]) / sum_nz_m2) for b in range(D + 1)}
    b0_weighted_frac = float(np.sum(lam_all[(b_weight_all == 0) & nz] * mag2[(b_weight_all == 0) & nz]) / (N / M))
    b0_all_frac = float(np.sum(mag2[(b_weight_all == 0) & nz]) / sum_all_m2)
    h_mass = {f"w{w}": float(np.sum(mag2[(hamming_all == w) & nz]) / sum_nz_m2) for w in range(1, D + 1)}

    # Exact all-1200-mode-pair coset concentration (Bohr bias)
    proj = dots_half[v_arr, :]
    cnt = np.empty((Q, len(half_chis)), dtype=np.int32)
    for r in range(Q):
        cnt[r] = np.sum(proj == r, axis=0)
    c1_max = cnt.max(axis=0)
    c2_max = np.maximum.reduce([cnt[s] + cnt[(s + 1) % Q] for s in range(Q)])
    c3_max = np.maximum.reduce([cnt[s] + cnt[(s + 1) % Q] + cnt[(s + 2) % Q] for s in range(Q)])

    best3_k = int(np.argmax(c3_max))
    best2_k = int(np.argmax(c2_max))
    best1_k = int(np.argmax(c1_max))
    max_3coset_cnt = int(c3_max[best3_k])
    max_3coset_frac = max_3coset_cnt / M

    # Rank-2 Bohr bias over top candidates
    mag_half = mag[tbl["half_idx"]]
    top_m = set(np.argsort(mag_half)[::-1][:40].tolist())
    top_c = set(np.argsort(c3_max)[::-1][:40].tolist())
    cand_k = sorted(top_m | top_c)
    best_r2_sum_xhat = 0.0
    best_r2_sum_c3 = 0.0
    for i in range(len(cand_k)):
        k1 = cand_k[i]
        c1 = tuple(int(x) for x in half_chis[k1])
        for j in range(i + 1, len(cand_k)):
            k2 = cand_k[j]
            c2 = tuple(int(x) for x in half_chis[k2])
            if rank_mod7([c1, c2]) == 2:
                sx = float(mag_half[k1] + mag_half[k2])
                if sx > best_r2_sum_xhat:
                    best_r2_sum_xhat = sx
                sc = float(c3_max[k1] + c3_max[k2]) / M
                if sc > best_r2_sum_c3:
                    best_r2_sum_c3 = sc

    # Exact F_7 rank of heavy b=1 modes
    heavy_b1_ranks = {}
    heavy_b1_counts = {}
    for tau in (0.20, 0.25, 0.30, 0.35, 0.40, 0.50):
        ks = np.where((tbl["b_weight_half"] == 1) & (mag_half >= tau))[0]
        rows = [tuple(int(x) for x in half_chis[k]) for k in ks]
        heavy_b1_counts[f"{tau:.2f}"] = len(rows)
        heavy_b1_ranks[f"{tau:.2f}"] = rank_mod7(rows)

    # Top 6 modes
    top_order = np.argsort(mag_half)[::-1][:6]
    top_modes = [
        {
            "chi": [int(x) for x in half_chis[k]],
            "abs_xhat": round(float(mag_half[k]), 6),
            "b": int(tbl["b_weight_half"][k]),
            "max3_cnt": int(c3_max[k]),
            "max3_frac": round(float(c3_max[k] / M), 6),
            "coset_counts": [int(cnt[r, k]) for r in range(Q)],
        }
        for k in top_order
    ]

    # Distribution stats of |xhat(chi != 0)|
    q50, q90, q99 = np.quantile(mag[nz], [0.50, 0.90, 0.99])

    return {
        "M": M,
        "M_fourth_root": round(M ** 0.25, 6),
        "exact_conflicts": conflicts,
        "parseval_error": float(parseval_err),
        "lovasz_error": float(lovasz_err),
        "sum_nz_xhat2": round(sum_nz_m2, 6),
        "max_xhat_nz": round(max_xhat_nz, 6),
        "max_xhat_b1": round(max_xhat_b1, 6),
        "q50_xhat_nz": round(float(q50), 6),
        "q90_xhat_nz": round(float(q90), 6),
        "q99_xhat_nz": round(float(q99), 6),
        "l4_sum_nz": round(l4_sum_nz, 6),
        "l4_sum_all": round(l4_sum_all, 6),
        "l4_norm_nz": round(l4_norm_nz, 6),
        "E_add": round(E_add, 1),
        "E_add_over_M3": round(E_add_over_M3, 6),
        "max_3coset_cnt": max_3coset_cnt,
        "max_3coset_frac": round(max_3coset_frac, 6),
        "max_3coset_excess": round(max_3coset_frac - 3.0 / 7.0, 6),
        "max_3coset_chi": [int(x) for x in half_chis[best3_k]],
        "max_2coset_frac": round(int(c2_max[best2_k]) / M, 6),
        "max_1coset_frac": round(int(c1_max[best1_k]) / M, 6),
        "rank2_avg_xhat": round(best_r2_sum_xhat / 2.0, 6),
        "rank2_avg_3coset_frac": round(best_r2_sum_c3 / 2.0, 6),
        "b_mass_nz_frac": {k: round(v, 6) for k, v in b_mass.items()},
        "b0_weighted_frac_of_N_over_M": round(b0_weighted_frac, 6),
        "b0_nz_over_sum_all": round(b0_all_frac, 6),
        "hamming_mass_nz_frac": {k: round(v, 6) for k, v in h_mass.items()},
        "heavy_b1_pair_counts": heavy_b1_counts,
        "heavy_b1_F7_ranks": heavy_b1_ranks,
        "top_modes": top_modes,
    }


def solve_delsarte_bounds(M_list: list[int], coords: np.ndarray) -> dict:
    """Certified D_{14}^4 x S_4 symmetry-reduced 35-orbit Delsarte LP/QP bounds."""
    lee = np.minimum(coords, Q - coords)
    orbit_keys = sorted(set(tuple(sorted(r.tolist())) for r in lee))
    key_to_oid = {k: i for i, k in enumerate(orbit_keys)}
    v_oid = np.array([key_to_oid[tuple(sorted(r.tolist()))] for r in lee], dtype=int)
    num_orb = len(orbit_keys)
    orb_sizes = np.bincount(v_oid, minlength=num_orb)
    reps = np.array([orbit_keys[o] for o in range(num_orb)], dtype=np.float64)
    cosA = np.cos((2.0 * np.pi / Q) * (reps @ coords.T))
    C = np.zeros((num_orb, num_orb), dtype=np.float64)
    for o in range(num_orb):
        C[:, o] = cosA[:, v_oid == o].sum(axis=1)
    is_edge_orb = np.array([o > 0 and max(orbit_keys[o]) <= 1 for o in range(num_orb)])
    b1_mask = np.array([sum(1 for c in k if c == 3) == 1 for k in orbit_keys])

    bounds = {}
    for M in M_list:
        def _base():
            p = cp.Variable(num_orb, nonneg=True)
            r = (C @ p) / N
            return p, [
                p[0] == 1.0,
                r[0] == 1.0 / M,
                r[is_edge_orb] == 0.0,
                r[~is_edge_orb] >= 0.0,
            ]

        p, cons = _base()
        s = cp.Variable(nonneg=True)
        cons.append(p[1:] <= s)
        cp.Problem(cp.Minimize(s), cons).solve(solver="CLARABEL")
        d_max = math.sqrt(max(0.0, float(s.value)))

        p, cons = _base()
        pr = cp.Problem(cp.Minimize(cp.sum(cp.multiply(orb_sizes[1:], cp.square(p[1:])))), cons)
        pr.solve(solver="CLARABEL")
        d_l4 = float(pr.value)

        p, cons = _base()
        b1_expr = cp.sum(cp.multiply(orb_sizes[b1_mask], p[b1_mask])) / (N / M - 1.0)
        pr_lo = cp.Problem(cp.Minimize(b1_expr), cons)
        pr_lo.solve(solver="CLARABEL")
        pr_hi = cp.Problem(cp.Maximize(b1_expr), cons)
        pr_hi.solve(solver="CLARABEL")

        p_nz = N / M - 1.0
        bounds[str(M)] = {
            "parseval_rms_lb": round(math.sqrt(p_nz / (N - 1)), 6),
            "parseval_l4_sum_nz_lb": round((p_nz ** 2) / (N - 1), 6),
            "delsarte_max_xhat_lb": round(d_max, 6),
            "delsarte_l4_sum_nz_lb": round(d_l4, 6),
            "delsarte_E_add_over_M3_lb": round((M / N) * (1.0 + d_l4), 6),
            "delsarte_b1_frac_lb": round(float(pr_lo.value), 6),
            "delsarte_b1_frac_ub": round(float(pr_hi.value), 6),
        }
    return bounds


def compute_exact_max3(verts: np.ndarray, dots_half: np.ndarray) -> tuple[int, int]:
    """Return (max_3coset_cnt, best_mode_idx) across all 1200 mode pairs."""
    proj = dots_half[verts, :]
    cnt = np.empty((Q, dots_half.shape[1]), dtype=np.int32)
    for r in range(Q):
        cnt[r] = np.sum(proj == r, axis=0)
    c3 = np.maximum.reduce([cnt[s] + cnt[(s + 1) % Q] + cnt[(s + 2) % Q] for s in range(Q)])
    k = int(np.argmax(c3))
    return int(c3[k]), k


def greedy_grow_one(verts: np.ndarray, tbl: dict, rng: np.random.Generator, max_plateau_steps: int = 8000) -> np.ndarray | None:
    """Grow a zero-conflict independent set by +1 vertex using free-add, (1->2) swap, and plateau walk."""
    nbrs = tbl["nbrs"]
    adj_bool = tbl["adj_bool"]
    v_list = verts.tolist()
    deg = np.zeros(N, dtype=np.int16)
    in_I = np.zeros(N, dtype=bool)
    for v in v_list:
        in_I[v] = True
        deg[nbrs[v]] += 1

    # Immediate free add
    free = np.where((deg == 0) & (~in_I))[0]
    if len(free) > 0:
        v_list.append(int(rng.choice(free)))
        return np.array(v_list, dtype=np.int32)

    M = len(v_list)
    v_arr = np.array(v_list, dtype=np.int32)
    for step in range(max_plateau_steps):
        # Try fast exact (1->2) expansion from a random vertex u in I (or every 8 steps scan all)
        if step % 16 == 0:
            check_pos = rng.permutation(M)
        else:
            check_pos = [int(rng.integers(M))]
        for pos in check_pos:
            u = int(v_arr[pos])
            nb_u = nbrs[u]
            nb1 = nb_u[deg[nb_u] == 1]
            if len(nb1) >= 2:
                # Find any non-adjacent pair in nb1
                sub_adj = adj_bool[np.ix_(nb1, nb1)]
                np.fill_diagonal(sub_adj, True)
                pairs = np.argwhere(~sub_adj)
                if len(pairs) > 0:
                    i1, i2 = pairs[int(rng.integers(len(pairs)))]
                    w1, w2 = int(nb1[i1]), int(nb1[i2])
                    out = v_arr.tolist()
                    out[pos] = w1
                    out.append(w2)
                    return np.array(out, dtype=np.int32)
            # Also check if any free vertex appeared (safety)
        # Perform a random valid 1-swap to walk the plateau (1->1)
        pos = int(rng.integers(M))
        u = int(v_arr[pos])
        nb_u = nbrs[u]
        nb1 = nb_u[deg[nb_u] == 1]
        if len(nb1) == 0:
            continue
        w = int(nb1[int(rng.integers(len(nb1)))])
        in_I[u] = False
        deg[nbrs[u]] -= 1
        in_I[w] = True
        deg[nbrs[w]] += 1
        v_arr[pos] = w
        free = np.where((deg == 0) & (~in_I))[0]
        if len(free) > 0:
            out = v_arr.tolist()
            out.append(int(rng.choice(free)))
            return np.array(out, dtype=np.int32)
    return None


def greedy_init_exact(target_M: int, tbl: dict, rng: np.random.Generator) -> np.ndarray | None:
    """Fast randomized greedy independent set + (1->2) plateau growth to target_M."""
    nbrs = tbl["nbrs"]
    deg = np.zeros(N, dtype=np.int16)
    chosen = []
    for v in rng.permutation(N):
        if deg[v] == 0:
            deg[nbrs[v]] += 1
            chosen.append(int(v))
            if len(chosen) == target_M:
                return np.array(chosen, dtype=np.int32)
    cur = np.array(chosen, dtype=np.int32)
    while len(cur) < target_M:
        nxt = greedy_grow_one(cur, tbl, rng, max_plateau_steps=4000 + 200 * max(0, len(cur) - 85))
        if nxt is None:
            return None
        cur = nxt
    return cur


def flatten_independent_set(
    init_verts: np.ndarray,
    mode: str,
    tbl: dict,
    rng: np.random.Generator,
    n_steps: int = 5000,
    batch_size: int = 32,
    use_tunneling: bool = True,
    tunnel_strength: float = 1.0,
) -> np.ndarray:
    """Fast float32 incremental FFT flattening (strict zero-conflict output guaranteed)."""
    Er = tbl["Er32"]
    Ei = tbl["Ei32"]
    nbrs = tbl["nbrs"]
    adj_bool = tbl["adj_bool"]

    verts = init_verts.astype(np.int32).copy()
    M = len(verts)
    deg = np.zeros(N, dtype=np.int16)
    in_I = np.zeros(N, dtype=bool)
    for v in verts:
        in_I[v] = True
        deg[nbrs[v]] += 1
    conflicts = int(np.sum(deg[verts]) // 2)
    assert conflicts == 0, f"flatten_independent_set expects zero-conflict seed, got {conflicts}"

    Fr = Er[verts].sum(axis=0).copy()
    Fi = Ei[verts].sum(axis=0).copy()
    inv_M = np.float32(1.0 / M)
    inv_M4 = np.float32((1.0 / M) ** 4)

    def _obj_scalar(fr: np.ndarray, fi: np.ndarray) -> float:
        m2 = fr * fr + fi * fi
        max_m = math.sqrt(float(np.max(m2))) * float(inv_M)
        l4_nz = 2.0 * float(np.sum(m2 * m2)) * float(inv_M4)
        if mode == "min_max":
            return max_m + 0.04 * l4_nz
        if mode == "min_l4":
            return l4_nz + 0.04 * max_m
        # joint: balances peak, L^4, and indirectly 3-coset Bohr bias
        return max_m + 0.35 * l4_nz

    def _obj_batch(cr: np.ndarray, ci: np.ndarray) -> np.ndarray:
        m2 = cr * cr + ci * ci
        max_m = np.sqrt(m2.max(axis=1)) * inv_M
        l4_nz = np.float32(2.0) * np.sum(m2 * m2, axis=1) * inv_M4
        if mode == "min_max":
            return max_m + np.float32(0.04) * l4_nz
        if mode == "min_l4":
            return l4_nz + np.float32(0.04) * max_m
        return max_m + np.float32(0.35) * l4_nz

    cur_obj = _obj_scalar(Fr, Fi)
    best_verts = verts.copy()
    best_obj = cur_obj

    for step in range(n_steps):
        frac = step / float(n_steps)
        if use_tunneling and frac < 0.70:
            # Gentle oscillating conflict tunneling so dense sets can still melt
            p_conf = (0.04 + 0.22 * (frac / 0.70)) / max(0.3, tunnel_strength)
            temp = 0.035 * (0.08 ** (frac / 0.70))
            hard_only = False
        elif use_tunneling and frac < 0.88:
            tf = (frac - 0.70) / 0.18
            p_conf = 0.28 + 2.5 * tf
            temp = 0.004 * (0.15 ** tf)
            hard_only = False
        else:
            p_conf = 100.0
            temp = 0.0012 * (0.05 ** max(0.0, (frac - 0.88) / 0.12))
            hard_only = conflicts == 0

        if conflicts > 0 and (not use_tunneling or frac >= 0.70 or rng.random() < 0.45):
            cpos = np.where(deg[verts] > 0)[0]
            pos = int(cpos[int(rng.integers(len(cpos)))])
        else:
            pos = int(rng.integers(M))
        u = int(verts[pos])

        if hard_only:
            nb_u = nbrs[u]
            nb1 = nb_u[deg[nb_u] == 1]
            free_v = np.where((deg == 0) & (~in_I))[0]
            cands = np.concatenate((free_v, nb1)) if len(free_v) > 0 else nb1
            if len(cands) == 0:
                continue
            if len(cands) > batch_size:
                cands = rng.choice(cands, size=batch_size, replace=False)
            d_conf = np.zeros(len(cands), dtype=np.int32)
        else:
            # Sample low-degree candidates (deg<=1 prioritized)
            low = np.where((deg <= 1) & (~in_I))[0]
            if len(low) >= batch_size:
                cands = rng.choice(low, size=batch_size, replace=False)
            else:
                extra = np.where((deg == 2) & (~in_I))[0]
                if len(low) + len(extra) >= batch_size:
                    c2 = rng.choice(extra, size=batch_size - len(low), replace=False)
                    cands = np.concatenate((low, c2))
                else:
                    all_out = np.where(~in_I)[0]
                    cands = rng.choice(all_out, size=min(batch_size, len(all_out)), replace=False)
            if len(cands) == 0:
                continue
            d_conf = deg[cands].astype(np.int32) - int(deg[u]) - adj_bool[u, cands].astype(np.int32)

        base_r = Fr - Er[u]
        base_i = Fi - Ei[u]
        cr = base_r[None, :] + Er[cands]
        ci = base_i[None, :] + Ei[cands]
        objs = _obj_batch(cr, ci).astype(np.float64)
        penalized = objs + p_conf * (conflicts + d_conf)
        best_c = int(np.argmin(penalized))
        delta = float(penalized[best_c]) - (cur_obj + p_conf * conflicts)

        if delta <= 0.0 or (temp > 0.0 and rng.random() < math.exp(-delta / temp)):
            v = int(cands[best_c])
            in_I[u] = False
            deg[nbrs[u]] -= 1
            in_I[v] = True
            deg[nbrs[v]] += 1
            verts[pos] = v
            conflicts += int(d_conf[best_c])
            Fr = cr[best_c].copy()
            Fi = ci[best_c].copy()
            cur_obj = float(objs[best_c])
            if conflicts == 0 and cur_obj < best_obj:
                best_obj = cur_obj
                best_verts = verts.copy()

    # Deterministic steepest-descent exact 1-swap polish on best_verts
    deg[:] = 0
    in_I[:] = False
    verts = best_verts.copy()
    for v in verts:
        in_I[v] = True
        deg[nbrs[v]] += 1
    Fr = Er[verts].sum(axis=0).copy()
    Fi = Ei[verts].sum(axis=0).copy()
    cur_obj = _obj_scalar(Fr, Fi)

    for _ in range(4):
        improved = False
        for pos in range(M):
            u = int(verts[pos])
            free_v = np.where((deg == 0) & (~in_I))[0]
            nb_u = nbrs[u]
            nb1 = nb_u[deg[nb_u] == 1]
            cands = np.concatenate((free_v, nb1)) if len(free_v) > 0 else nb1
            if len(cands) == 0:
                continue
            cr = (Fr - Er[u])[None, :] + Er[cands]
            ci = (Fi - Ei[u])[None, :] + Ei[cands]
            objs = _obj_batch(cr, ci).astype(np.float64)
            best_c = int(np.argmin(objs))
            if float(objs[best_c]) < cur_obj - 1e-7:
                v = int(cands[best_c])
                in_I[u] = False
                deg[nbrs[u]] -= 1
                in_I[v] = True
                deg[nbrs[v]] += 1
                verts[pos] = v
                Fr = cr[best_c].copy()
                Fi = ci[best_c].copy()
                cur_obj = float(objs[best_c])
                improved = True
        if not improved:
            break

    return verts


def polish_bohr_exact(init_verts: np.ndarray, tbl: dict, max_passes: int = 3) -> np.ndarray:
    """Exact steepest-descent hard 1-swap polish minimizing (max_3coset, max_xhat)."""
    Er = tbl["Er32"]
    Ei = tbl["Ei32"]
    nbrs = tbl["nbrs"]
    dots_half = tbl["dots_half"]

    verts = init_verts.astype(np.int32).copy()
    M = len(verts)
    deg = np.zeros(N, dtype=np.int16)
    in_I = np.zeros(N, dtype=bool)
    for v in verts:
        in_I[v] = True
        deg[nbrs[v]] += 1
    Fr = Er[verts].sum(axis=0).copy()
    Fi = Ei[verts].sum(axis=0).copy()

    # Exact coset counts across ALL 1200 mode pairs
    proj = dots_half[verts, :]
    cnt = np.empty((Q, dots_half.shape[1]), dtype=np.int32)
    for r in range(Q):
        cnt[r] = np.sum(proj == r, axis=0)
    cur_c3 = int(np.maximum.reduce([cnt[s] + cnt[(s + 1) % Q] + cnt[(s + 2) % Q] for s in range(Q)]).max())
    cur_m = math.sqrt(float(np.max(Fr * Fr + Fi * Fi))) / M

    for _ in range(max_passes):
        improved = False
        for pos in range(M):
            u = int(verts[pos])
            free_v = np.where((deg == 0) & (~in_I))[0]
            nb_u = nbrs[u]
            nb1 = nb_u[deg[nb_u] == 1]
            cands = np.concatenate((free_v, nb1)) if len(free_v) > 0 else nb1
            if len(cands) == 0:
                continue
            du = dots_half[u]
            arange_k = np.arange(dots_half.shape[1])
            cnt[du, arange_k] -= 1
            c3_base = np.empty((Q, dots_half.shape[1]), dtype=np.int32)
            for s in range(Q):
                c3_base[s] = cnt[s] + cnt[(s + 1) % Q] + cnt[(s + 2) % Q]
            # Fast filter: only check candidates that could tie or beat cur_c3
            max_base = int(c3_base.max())
            best_key = (cur_c3, cur_m)
            best_v = -1
            if max_base <= cur_c3:
                hot_mask = c3_base == cur_c3  # (7, 1200): any candidate hitting one of these gives cur_c3 + 1
                hot_s, hot_k = np.where(hot_mask)
                # Fast evaluation of each candidate v in cands
                cr_base = Fr - Er[u]
                ci_base = Fi - Ei[u]
                dv_all = dots_half[cands]  # (K, 1200)
                if len(hot_s) > 0:
                    # (K, H) check if dv_all[c, hot_k[h]] in {hot_s[h], hot_s[h]+1, hot_s[h]+2}
                    bad = np.any(((dv_all[:, hot_k] - hot_s[None, :]) % Q) < 3, axis=1)
                else:
                    bad = np.zeros(len(cands), dtype=bool)
                ok_idx = np.where(~bad)[0]
                if len(ok_idx) > 0:
                    # For max_base == cur_c3 - 1, distinguish cur_c3-1 vs cur_c3
                    hot_m1_s, hot_m1_k = np.where(c3_base == cur_c3 - 1) if max_base == cur_c3 - 1 else (np.array([], dtype=int), np.array([], dtype=int))
                    ok_cands = cands[ok_idx]
                    if max_base == cur_c3 - 1 and len(hot_m1_s) > 0:
                        dv_ok = dv_all[ok_idx]
                        hit_m1 = np.any(((dv_ok[:, hot_m1_k] - hot_m1_s[None, :]) % Q) < 3, axis=1)
                        c3_vals = (cur_c3 - 1) + hit_m1.astype(np.int32)
                    else:
                        c3_vals = np.full(len(ok_cands), max_base, dtype=np.int32)
                    cr = cr_base[None, :] + Er[ok_cands]
                    ci = ci_base[None, :] + Ei[ok_cands]
                    m_vals = np.sqrt((cr * cr + ci * ci).max(axis=1)) / M
                    for ci_idx in range(len(ok_cands)):
                        key = (int(c3_vals[ci_idx]), float(m_vals[ci_idx]))
                        if key < (best_key[0], best_key[1] - 1e-6):
                            best_key = key
                            best_v = int(ok_cands[ci_idx])
            if best_v >= 0:
                in_I[u] = False
                deg[nbrs[u]] -= 1
                in_I[best_v] = True
                deg[nbrs[best_v]] += 1
                verts[pos] = best_v
                cnt[dots_half[best_v], arange_k] += 1
                Fr = Fr - Er[u] + Er[best_v]
                Fi = Fi - Ei[u] + Ei[best_v]
                cur_c3, cur_m = best_key
                improved = True
            else:
                cnt[du, arange_k] += 1
        if not improved:
            break
    return verts


def update_best(bucket: dict, met: dict, verts: np.ndarray, tag: str) -> None:
    if bucket.get("min_max") is None or met["max_xhat_nz"] < bucket["min_max"]["metrics"]["max_xhat_nz"]:
        bucket["min_max"] = {"metrics": met, "verts": verts.copy(), "tag": tag}
    if bucket.get("min_l4") is None or met["l4_sum_nz"] < bucket["min_l4"]["metrics"]["l4_sum_nz"]:
        bucket["min_l4"] = {"metrics": met, "verts": verts.copy(), "tag": tag}
    if bucket.get("min_bohr") is None or (met["max_3coset_frac"], met["max_xhat_nz"]) < (
        bucket["min_bohr"]["metrics"]["max_3coset_frac"],
        bucket["min_bohr"]["metrics"]["max_xhat_nz"],
    ):
        bucket["min_bohr"] = {"metrics": met, "verts": verts.copy(), "tag": tag}


def main() -> int:
    t0 = time.time()
    rng = np.random.default_rng(20261220)
    tbl = build_graph_and_tables()
    coords = tbl["coords"]
    strides = tbl["strides"]

    # Load staged d=4 M=108
    with open(STAGED_D4_PATH, "r", encoding="utf-8") as f:
        staged_raw = json.load(f)
    staged_pts = np.array(staged_raw["vertices"], dtype=np.int64)
    staged_verts = (staged_pts @ strides).astype(np.int32)
    staged_set = set(staged_verts.tolist())
    staged_metrics = compute_full_metrics(staged_verts, tbl)

    target_Ms = [90, 95, 98, 100, 102, 104, 105, 106, 107, 108]
    print("Phase 1: Certified 35-orbit Delsarte LP/QP lower bounds...")
    delsarte = solve_delsarte_bounds(target_Ms, coords)
    print(
        f"Staged d=4 M=108: max|xhat|={staged_metrics['max_xhat_nz']:.6f}, "
        f"L4_nz={staged_metrics['l4_sum_nz']:.6f}, "
        f"max3={staged_metrics['max_3coset_cnt']}/108 ({staged_metrics['max_3coset_frac']:.4f}), "
        f"b1={staged_metrics['b_mass_nz_frac']['b1']:.4f}, "
        f"rk30={staged_metrics['heavy_b1_F7_ranks']['0.30']}"
    )

    track_A: dict[str, dict] = {str(M): {} for M in target_Ms}
    track_B: dict[str, dict] = {str(M): {} for M in target_Ms}

    # --- TRACK A: Bottom-up from scratch (NEVER touches staged M=108) ---
    print("\nPhase 2 (Track A): Bottom-up flat-spectrum synthesis from scratch...")
    t_a = time.time()
    n_chains = 3
    for chain in range(n_chains):
        seed90 = greedy_init_exact(90, tbl, rng)
        assert seed90 is not None
        print(f"  [Chain {chain}] Seeded M=90 from scratch")
        cur = seed90
        for M in range(90, 109):
            if M > 90:
                nxt = greedy_grow_one(cur, tbl, rng, max_plateau_steps=6000 + 800 * max(0, M - 95))
                if nxt is None:
                    print(f"  [Chain {chain}] Growth stopped at M={M-1}")
                    break
                cur = nxt
            if M in target_Ms:
                # Flatten with min_max, min_l4, and joint+bohr
                for mode, steps, t_str in (
                    ("min_max", 4500 if M <= 100 else 3500, 1.0),
                    ("min_l4", 3500 if M <= 100 else 2500, 1.0),
                    ("joint", 3500 if M <= 100 else 2500, 1.0),
                ):
                    sol = flatten_independent_set(cur, mode, tbl, rng, n_steps=steps, batch_size=32, use_tunneling=True, tunnel_strength=t_str)
                    if mode == "joint":
                        sol = polish_bohr_exact(sol, tbl, max_passes=2)
                    met = compute_full_metrics(sol, tbl)
                    met["init_source"] = f"scratch_chain{chain}"
                    met["optimizer_mode"] = mode + ("+bohr_polish" if mode == "joint" else "")
                    met["raw_overlap_with_staged108"] = len(set(sol.tolist()) & staged_set)
                    update_best(track_A[str(M)], met, sol, f"A_c{chain}_{mode}")
                # Continue chain from the flattened min_max solution (keeps exploration non-Bohr!)
                cur = track_A[str(M)]["min_max"]["verts"].copy()
                mm = track_A[str(M)]["min_max"]["metrics"]
                mb = track_A[str(M)]["min_bohr"]["metrics"]
                ml = track_A[str(M)]["min_l4"]["metrics"]
                print(
                    f"    M={M:3d}: max={mm['max_xhat_nz']:.4f}, L4={ml['l4_sum_nz']:.4f}, "
                    f"3cos={mb['max_3coset_cnt']}/{M} ({mb['max_3coset_frac']:.4f}), "
                    f"b1={mm['b_mass_nz_frac']['b1']:.3f}, rk30={mm['heavy_b1_F7_ranks']['0.30']}"
                )
    print(f"Track A finished in {time.time() - t_a:.1f}s")

    # Extra focused flattening pass on best Track A M=90, 95, 98, 100
    print("\nPhase 2b: Deep polish on Track A frontier (M=90, 95, 98, 100)...")
    for M in (90, 95, 98, 100):
        if "min_max" not in track_A[str(M)]:
            continue
        base_v = track_A[str(M)]["min_max"]["verts"]
        for r in range(2):
            for mode in ("min_max", "min_l4"):
                sol = flatten_independent_set(
                    base_v, mode, tbl, rng, n_steps=8000, batch_size=40,
                    use_tunneling=True, tunnel_strength=1.2 if r == 0 else 0.7,
                )
                sol_b = polish_bohr_exact(sol, tbl, max_passes=2)
                for cand, tag in ((sol, f"A_deep_{mode}_r{r}"), (sol_b, f"A_deep_{mode}_r{r}+bp")):
                    met = compute_full_metrics(cand, tbl)
                    met["init_source"] = "scratch_deep_polish"
                    met["optimizer_mode"] = tag
                    met["raw_overlap_with_staged108"] = len(set(cand.tolist()) & staged_set)
                    update_best(track_A[str(M)], met, cand, tag)
        mm = track_A[str(M)]["min_max"]["metrics"]
        ml = track_A[str(M)]["min_l4"]["metrics"]
        mb = track_A[str(M)]["min_bohr"]["metrics"]
        print(
            f"  [Deep] M={M:3d}: max={mm['max_xhat_nz']:.4f}, L4={ml['l4_sum_nz']:.4f}, "
            f"3cos={mb['max_3coset_cnt']}/{M} ({mb['max_3coset_frac']:.4f}), "
            f"b1={mm['b_mass_nz_frac']['b1']:.3f}, rk30={mm['heavy_b1_F7_ranks']['0.30']}"
        )

    # --- TRACK B: Deforming staged M=108 (top-down rigidity test) ---
    print("\nPhase 3 (Track B): Deforming staged d=4 M=108 (hard 1-swap + tunneling)...")
    t_b = time.time()
    for M in [100, 102, 104, 105, 106, 107, 108]:
        for r in range(2 if M < 108 else 3):
            init_v = staged_verts.copy() if M == 108 else rng.choice(staged_verts, size=M, replace=False)
            for mode, use_tun, t_str in (
                ("min_max", False, 1.0),
                ("min_max", True, 0.8 if r == 0 else 1.5),
                ("min_l4", True, 1.0),
            ):
                sol = flatten_independent_set(
                    init_v, mode, tbl, rng, n_steps=5000 if M < 108 else 7000,
                    batch_size=36, use_tunneling=use_tun, tunnel_strength=t_str,
                )
                if mode == "min_max" and use_tun:
                    sol_p = polish_bohr_exact(sol, tbl, max_passes=2)
                    cands = [(sol, f"B_{mode}_tun{use_tun}_r{r}"), (sol_p, f"B_{mode}_tun{use_tun}_r{r}+bp")]
                else:
                    cands = [(sol, f"B_{mode}_tun{use_tun}_r{r}")]
                for cand, tag in cands:
                    met = compute_full_metrics(cand, tbl)
                    met["init_source"] = "staged108_subset" if M < 108 else "staged108_full"
                    met["optimizer_mode"] = tag
                    met["raw_overlap_with_staged108"] = len(set(cand.tolist()) & staged_set)
                    update_best(track_B[str(M)], met, cand, tag)
        mm = track_B[str(M)]["min_max"]["metrics"]
        ml = track_B[str(M)]["min_l4"]["metrics"]
        mb = track_B[str(M)]["min_bohr"]["metrics"]
        print(
            f"  [Track B] M={M:3d}: max={mm['max_xhat_nz']:.4f}, L4={ml['l4_sum_nz']:.4f}, "
            f"3cos={mb['max_3coset_cnt']}/{M} ({mb['max_3coset_frac']:.4f}), "
            f"b1={mm['b_mass_nz_frac']['b1']:.3f}, rk30={mm['heavy_b1_F7_ranks']['0.30']}, "
            f"overlap={mm['raw_overlap_with_staged108']}"
        )
    print(f"Track B finished in {time.time() - t_b:.1f}s")

    # Combine overall best per M and serialize compact witnesses
    combined: dict[str, dict] = {}
    witnesses_saved: dict[str, list[list[int]]] = {}
    for M in target_Ms:
        ms = str(M)
        entry: dict = {"M": M, "delsarte_floors": delsarte[ms], "track_A": {}, "track_B": {}}
        overall: dict = {}
        for tr_name, tr_dict in (("track_A", track_A[ms]), ("track_B", track_B[ms])):
            for k in ("min_max", "min_l4", "min_bohr"):
                if k in tr_dict:
                    entry[tr_name][k] = tr_dict[k]["metrics"]
                    update_best(overall, tr_dict[k]["metrics"], tr_dict[k]["verts"], tr_dict[k]["tag"])
        entry["overall_best"] = {}
        for k in ("min_max", "min_l4", "min_bohr"):
            if k in overall:
                entry["overall_best"][k] = overall[k]["metrics"]
                witnesses_saved[f"M{M}_{k}"] = coords[overall[k]["verts"]].tolist()
        combined[ms] = entry

    # Also print final summary table
    print("\n=== FINAL PARETO FRONTIER SUMMARY (C_7^{boxtimes 4}, all exact conflicts=0) ===")
    print(f"{'M':>3s} | {'DelsLB':>6s} | {'best max':>8s} | {'best L4':>7s} | {'min 3cos':>12s} | {'b1':>5s} | {'rk.30':>5s} | {'src':>18s}")
    for M in target_Ms:
        e = combined[str(M)]
        if "min_max" not in e["overall_best"]:
            print(f"{M:3d} | {e['delsarte_floors']['delsarte_max_xhat_lb']:6.4f} |    --    |   --    |      --      |  --   |  --   | none")
            continue
        mm = e["overall_best"]["min_max"]
        ml = e["overall_best"]["min_l4"]
        mb = e["overall_best"]["min_bohr"]
        print(
            f"{M:3d} | {e['delsarte_floors']['delsarte_max_xhat_lb']:6.4f} | "
            f"{mm['max_xhat_nz']:8.5f} | {ml['l4_sum_nz']:7.4f} | "
            f"{mb['max_3coset_cnt']:2d}/{M} ({mb['max_3coset_frac']:.3f}) | "
            f"{mm['b_mass_nz_frac']['b1']:5.3f} | {mm['heavy_b1_F7_ranks']['0.30']:5d} | {mm['init_source']:>18s}"
        )
    print(
        f"REF | {delsarte['108']['delsarte_max_xhat_lb']:6.4f} | "
        f"{staged_metrics['max_xhat_nz']:8.5f} | {staged_metrics['l4_sum_nz']:7.4f} | "
        f"{staged_metrics['max_3coset_cnt']:2d}/108 ({staged_metrics['max_3coset_frac']:.3f}) | "
        f"{staged_metrics['b_mass_nz_frac']['b1']:5.3f} | {staged_metrics['heavy_b1_F7_ranks']['0.30']:5d} | {'staged_d4_M108':>18s}"
    )

    elapsed = round(time.time() - t0, 2)
    output = {
        "agent": "p4_w01",
        "pod": "pod4_witness",
        "task": "Flat-spectrum independent set synthesis in C_7^{boxtimes 4} (d=4)",
        "normalization": "xhat(chi) = (1/|I|) * sum_{v in I} exp(-2*pi*i*(chi.v)/7); DC=1, sum|xhat|^2 = 7^4/|I|",
        "reference_prior_art": {
            "source": "MASTER_OBSTRUCTION_MAP_2026-12-20.md Bucket 18 (exp113)",
            "d4_M95_prior_max_xhat": 0.2987,
            "d4_M95_prior_l4_sum_nz": 0.6389,
            "record_d4_M108_path": str(STAGED_D4_PATH.relative_to(REPO_ROOT)),
        },
        "staged_d4_M108": staged_metrics,
        "delsarte_35orbit_certified_bounds": delsarte,
        "results_by_M": combined,
        "runtime_seconds": elapsed,
    }
    (OUT_DIR / "output.json").write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    (OUT_DIR / "witnesses.json").write_text(json.dumps(witnesses_saved, indent=2) + "\n", encoding="utf-8")
    print(f"\nCompleted in {elapsed:.2f}s. Saved output.json and witnesses.json.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
