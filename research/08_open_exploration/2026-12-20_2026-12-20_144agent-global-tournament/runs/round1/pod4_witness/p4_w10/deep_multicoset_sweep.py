#!/usr/bin/env python3
"""Targeted follow-up sweep for p4_w10 on Z_7^6 and Z_7^7.

Builds directly on findings from sweep.py (where F5 circulant mixed-diag K=1 hit 2821 at d=7
from only 17 det-accepted matrices, and F1 hit 1029=3*343 at d=6 and 2744=8*343 at d=7):

Part A: Exact quotient-graph multi-coset F_7-subspace packings (k=2 |V|=49 on d=6,
        and k=3 |V|=343 on d=7) using fast bitset greedy + 1-out-2-in local swaps
        in Cay(F_7^d / V, ({-1,0,1}^d + V) \\ {0}).
Part B: Deep non-Toeplitz mixed-diagonal circulant / negacyclic / skew-circulant /
        multi-coset (K=1,2,3) integer lattices with exact modular HNF & phason optimization.
Part C: True switched-slope piecewise-linear congruences (varying normal vector per regime)
        + F_{7^2}^3 / F_{7^3}^2 multiplicative/norm algebraic sets on Z_7^6
        + honest random-greedy baselines on Z_7^6 and Z_7^7 (fixing sweep.py F6c bug).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

OUT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT_DIR))
import sweep  # noqa: E402

VARTHETA_C7 = sweep.VARTHETA_C7


def _mod7_box(d: int) -> np.ndarray:
    return np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64) % 7


def _basis_rref_f7(basis: np.ndarray) -> tuple[np.ndarray, list[int], list[int]] | None:
    """Return (RREF, pivot_cols, free_cols) if full row rank k, else None."""
    k, d = basis.shape
    A = (basis.copy() % 7).astype(np.int64)
    pivs: list[int] = []
    r = 0
    for c in range(d):
        p = -1
        for i in range(r, k):
            if A[i, c] != 0:
                p = i
                break
        if p < 0:
            continue
        if p != r:
            A[[r, p]] = A[[p, r]]
        inv = pow(int(A[r, c]), 5, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(k):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        pivs.append(c)
        r += 1
    if r < k:
        return None
    free_cols = [c for c in range(d) if c not in pivs]
    return A, pivs, free_cols


def _quotient_parity_check(A_rref: np.ndarray, pivs: list[int], free_cols: list[int], d: int) -> np.ndarray:
    """Build (d-k) x d matrix H over F_7 with ker(H) = rowspace(A_rref)."""
    k = len(pivs)
    m = d - k
    H = np.zeros((m, d), dtype=np.int64)
    for idx_f, fc in enumerate(free_cols):
        H[idx_f, fc] = 1
        for r, pc in enumerate(pivs):
            H[idx_f, pc] = (-A_rref[r, fc]) % 7
    return H


def _solve_quotient_indep_bitset(
    m: int,
    gen_coords: np.ndarray,
    rng: np.random.Generator,
    n_restarts: int = 8,
    do_12_swap: bool = True,
) -> tuple[int, list[int]]:
    """Fast exact independent set solver on Cay(Z_7^m, gen_coords) (7^m <= 2401).

    Uses Python arbitrary-precision int bitmasks for blazing-fast greedy + 1-out-2-in swaps.
    """
    N = 7**m
    pow7 = np.array([7 ** (m - 1 - j) for j in range(m)], dtype=np.int64)
    # Build all coordinates 0..N-1 in base 7
    coords = np.zeros((N, m), dtype=np.int64)
    tmp = np.arange(N, dtype=np.int64)
    for j in range(m - 1, -1, -1):
        coords[:, j] = tmp % 7
        tmp //= 7
    # Unique nonzero generator shifts in Z_7^m
    g_idx = sorted(set(int(x) for x in (gen_coords % 7) @ pow7 if x != 0))
    if not g_idx:
        return N, list(range(N))
    # Build closed neighborhood bitmasks (uint64 -> Python int)
    nbr_mask = [1 << v for v in range(N)]
    g_vecs = np.array([[(gi // int(pow7[j])) % 7 for j in range(m)] for gi in g_idx], dtype=np.int64)
    for v in range(N):
        cv = coords[v]
        nb = ((cv[None, :] + g_vecs) % 7) @ pow7
        mk = 1 << v
        for u in nb:
            mk |= 1 << int(u)
        nbr_mask[v] = mk
    full_mask = (1 << N) - 1

    best_sel: list[int] = []
    # Restrict search on Cayley graph: fix vertex 0 in the independent set (WLOG by transitivity!)
    init_blocked = nbr_mask[0]
    for r in range(n_restarts):
        sel = [0]
        blocked = init_blocked
        free = full_mask & ~blocked
        # Random-order greedy (first restart uses min-free-degree heuristic over small pool)
        if r == 0:
            order = list(range(1, N))
            rng.shuffle(order)
        else:
            order = rng.permutation(N - 1) + 1
        for u in order:
            bit = 1 << int(u)
            if free & bit:
                sel.append(int(u))
                free &= ~nbr_mask[int(u)]
                if free == 0:
                    break

        if do_12_swap and len(sel) >= 2:
            # 1-out-2-in local improvement in exact quotient graph
            # Keep sel_mask and exact conflict count per vertex (only track vertices with cnt==1!)
            in_sel = [False] * N
            for u in sel:
                in_sel[u] = True
            # Compute blocked_by_cnt using open-neighborhood masks
            open_nbr = [nbr_mask[v] & ~(1 << v) for v in range(N)]
            improved = True
            passes = 0
            while improved and passes < 6:
                improved = False
                passes += 1
                # Build mask of vertices covered by 0, 1, >=2 selected vertices
                # Note: since sel is independent, open_nbr[u] only hits outside sel!
                c1 = 0
                c2 = 0
                for u in sel:
                    om = open_nbr[u]
                    c2 |= c1 & om
                    c1 ^= om
                c1_only = c1 & ~c2
                sel_copy = list(sel)
                rng.shuffle(sel_copy)
                for u in sel_copy:
                    # Vertices freed if u is removed = u itself + (open_nbr[u] & c1_only)
                    freed = open_nbr[u] & c1_only
                    if freed.bit_count() < 2:
                        continue
                    # Extract freed vertices
                    fv = []
                    x = freed
                    while x:
                        lsb = x & -x
                        fv.append(lsb.bit_length() - 1)
                        x ^= lsb
                    # Find any non-adjacent pair in fv
                    found_pair = None
                    nf = len(fv)
                    for i in range(nf):
                        vi = fv[i]
                        nm_i = nbr_mask[vi]
                        for j in range(i + 1, nf):
                            vj = fv[j]
                            if not (nm_i & (1 << vj)):
                                found_pair = (vi, vj)
                                break
                        if found_pair is not None:
                            break
                    if found_pair is not None:
                        vi, vj = found_pair
                        sel.remove(u)
                        sel.append(vi)
                        sel.append(vj)
                        improved = True
                        break
        if len(sel) > len(best_sel):
            best_sel = sel
    return len(best_sel), best_sel


def _is_full_support_subspace(basis: np.ndarray) -> bool:
    return bool(np.all(np.any((basis % 7) != 0, axis=0)))


def part_a_quotient_multicoset(rng: np.random.Generator) -> dict[str, Any]:
    """Deep exact quotient-graph search for coupled k=2 (d=6) and k=3 (d=7) subspaces."""
    out: dict[str, Any] = {}
    configs = [
        (6, 2, 45, 8),   # d=6, k=2, |V|=49, |Q|=7^4=2401
        (6, 3, 40, 6),   # d=6, k=3, |V|=343, |Q|=7^3=343 (check if >3 exists -> impossible)
        (7, 3, 60, 8),   # d=7, k=3, |V|=343, |Q|=7^4=2401
    ]
    best_grids: dict[str, np.ndarray] = {}
    for d, k, n_sub, n_restarts in configs:
        t0 = time.monotonic()
        box = _mod7_box(d)
        m = d - k
        sub_sz = 7**k
        best_cosets = 0
        best_info: dict[str, Any] = {}
        best_grid = np.zeros((7,) * d, dtype=np.bool_)
        coset_hist: dict[int, int] = {}
        tested = 0
        coupled_tested = 0
        attempts = 0
        while tested < n_sub and attempts < n_sub * 15:
            attempts += 1
            mode = attempts % 4
            if mode == 0:
                # Cyclic / Reed-Solomon-like generator
                alpha = int(rng.integers(2, 7))
                g = np.array([pow(alpha, j, 7) for j in range(d)], dtype=np.int64)
                basis = np.array([np.roll(g, s) % 7 for s in range(k)], dtype=np.int64)
                scales = rng.integers(1, 7, size=d, dtype=np.int64)
                basis = (basis * scales[None, :]) % 7
            elif mode == 1:
                # Random dense full-rank k x d
                basis = rng.integers(0, 7, size=(k, d), dtype=np.int64)
            elif mode == 2:
                # Structured Vandermonde / evaluation code over F_7
                pts_eval = rng.choice(7, size=d, replace=True)
                exps = np.array([1 + s for s in range(k)], dtype=np.int64)
                basis = np.array([[(int(a) ** int(e)) % 7 for a in pts_eval] for e in exps], dtype=np.int64)
                basis[0] = (basis[0] + rng.integers(0, 7, size=d)) % 7
            else:
                # Sparse balanced {-1, 0, 1, 2, 3} mod 7 full-support basis
                basis = rng.choice([0, 1, 2, 3, 4, 5, 6], size=(k, d), p=[0.25, 0.15, 0.15, 0.1, 0.1, 0.125, 0.125])
            rr = _basis_rref_f7(basis)
            if rr is None:
                continue
            A_rref, pivs, free_cols = rr
            if not sweep.check_f7_subspace_indep(basis):
                continue
            H = _quotient_parity_check(A_rref, pivs, free_cols, d)
            gen_q = (box @ H.T) % 7
            n_q, sel = _solve_quotient_indep_bitset(m, gen_q, rng, n_restarts=n_restarts, do_12_swap=True)
            is_coupled = _is_full_support_subspace(basis)
            tested += 1
            if is_coupled:
                coupled_tested += 1
            coset_hist[n_q] = coset_hist.get(n_q, 0) + 1
            if n_q > best_cosets:
                best_cosets = n_q
                # Reconstruct exact points in Z_7^d and verify independently via 3^d box sum!
                coeffs_v = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int64)
                V = (coeffs_v @ A_rref) % 7
                # Quotient representatives sit on free_cols
                reps = np.zeros((len(sel), d), dtype=np.int64)
                for idx_s, s_val in enumerate(sel):
                    tmp = s_val
                    for j in range(m - 1, -1, -1):
                        reps[idx_s, free_cols[j]] = tmp % 7
                        tmp //= 7
                all_pts = (V[None, :, :] + reps[:, None, :]).reshape(-1, d) % 7
                g_exact = sweep.points_to_grid(all_pts, d)
                ok, M_exact, mx_n = sweep.verify_independent_exact(g_exact)
                assert ok and M_exact == n_q * sub_sz, f"Mismatch {ok} {M_exact} vs {n_q*sub_sz}"
                # Also check exact hole completion on top of the multi-coset union!
                c_nbr = sweep.closed_nbr_count(g_exact)
                n_holes = int((c_nbr == 0).sum())
                add_sz = 0
                if n_holes > 0:
                    g_comp, core_sz, add_sz = sweep.greedy_prune_and_complete(g_exact, d, complete=True, rng=rng)
                    ok2, M_comp, _ = sweep.verify_independent_exact(g_comp)
                    assert ok2
                    g_save = g_comp
                else:
                    M_comp = M_exact
                    g_save = g_exact
                best_grid = g_save
                best_info = {
                    "d": d, "k": k, "subspace_size": sub_sz,
                    "coupled_full_support": is_coupled,
                    "n_cosets": n_q, "coset_union_M": M_exact,
                    "holes_in_union": n_holes, "added_holes": add_sz,
                    "completed_M": M_comp,
                    "completed_rate": round(M_comp ** (1.0 / d), 6),
                    "basis_rref": A_rref.tolist(),
                }
        key = f"d{d}_k{k}"
        out[key] = {
            "subspaces_tested": tested,
            "coupled_subspaces_tested": coupled_tested,
            "coset_count_histogram": dict(sorted(coset_hist.items())),
            "best_cosets": best_cosets,
            "best_coset_union_M": best_cosets * sub_sz,
            "best_info": best_info,
            "runtime_s": round(time.monotonic() - t0, 3),
        }
        best_grids[key] = best_grid
        print(
            f"[PartA {key}] tested={tested} hist={dict(sorted(coset_hist.items()))} "
            f"best={best_cosets}*{sub_sz}={best_cosets*sub_sz} "
            f"comp={best_info.get('completed_M')} ({out[key]['runtime_s']}s)",
            flush=True,
        )
    return {"results": out, "grids": best_grids}


def _circulant_matrix(row: np.ndarray) -> np.ndarray:
    d = len(row)
    return np.array([np.roll(row, i) for i in range(d)], dtype=np.int64)


def _skew_circulant_matrix(row: np.ndarray, sign: int) -> np.ndarray:
    """Skew-circulant with wrap multiplier `sign` (sign=-1 negacyclic, sign=2,-2 skew)."""
    d = len(row)
    B = np.zeros((d, d), dtype=np.int64)
    for i in range(d):
        for j in range(d):
            if j >= i:
                B[i, j] = row[j - i]
            else:
                B[i, j] = sign * row[d + j - i]
    return B


def part_b_deep_non_toeplitz_lattices(rng: np.random.Generator) -> dict[str, Any]:
    """Deep sweep of mixed-diagonal circulant / negacyclic / skew-circulant / K=1,2,3 lattices."""
    out: dict[str, Any] = {}
    best_grids: dict[str, np.ndarray] = {}

    for d in (6, 7):
        t0 = time.monotonic()
        # Determinant windows targeted specifically near the winning regime discovered in sweep.py
        if d == 6:
            det_win = {1: (950, 1450), 2: (460, 740), 3: (310, 500)}
            n_trials_per = {"circulant_mixed_K1": 1800, "circulant_mixed_K2": 400, "skew_negacyclic_K1_K2_K3": 900, "block_asymm_B5_K1_K2": 350}
        else:
            det_win = {1: (2700, 4450), 2: (1320, 2250), 3: (880, 1500)}
            n_trials_per = {"circulant_mixed_K1": 1800, "circulant_mixed_K2": 250, "skew_negacyclic_K1_K2_K3": 900, "block_asymm_B5_K1_K2": 250}

        best_d_M = 0
        best_d_grid = np.zeros((7,) * d, dtype=np.bool_)
        best_d_info: dict[str, Any] = {}
        by_kind: dict[str, Any] = {}
        top_rmin_candidates: list[tuple[float, int, np.ndarray, int, str]] = []

        for kind, n_tr in n_trials_per.items():
            accepted = 0
            best_kind_M = 0
            best_kind_rmin = 0.0
            best_kind_info: dict[str, Any] = {}
            best_kind_grid = None
            for trial in range(n_tr):
                if kind.startswith("circulant_mixed"):
                    K = 1 if kind.endswith("K1") else 2
                    row = np.zeros(d, dtype=np.int64)
                    # Mix diagonal {2,3,4} and general off-diagonals {-2,-1,1,2} (avoiding standard 3I+S)
                    row[0] = int(rng.choice([2, 3, 4], p=[0.15, 0.65, 0.20]))
                    n_nz = int(rng.integers(2, d))
                    nz = rng.choice(np.arange(1, d), size=n_nz, replace=False)
                    row[nz] = rng.choice([-2, -1, 1, 2], size=n_nz, p=[0.12, 0.38, 0.38, 0.12])
                    # Enforce irreducibility (no splitting into gcd(d, nz) > 1 sub-products!)
                    g_all = d
                    for idx_nz in nz:
                        g_all = math.gcd(g_all, int(idx_nz))
                    if g_all > 1:
                        continue
                    B = _circulant_matrix(row)
                elif kind == "skew_negacyclic_K1_K2_K3":
                    K = int(rng.choice([1, 2, 3], p=[0.45, 0.35, 0.20]))
                    row = np.zeros(d, dtype=np.int64)
                    row[0] = int(rng.choice([2, 3, 4], p=[0.20, 0.65, 0.15]))
                    n_nz = int(rng.integers(2, min(d, 6)))
                    nz = rng.choice(np.arange(1, d), size=n_nz, replace=False)
                    row[nz] = rng.choice([-2, -1, 1, 2], size=n_nz, p=[0.10, 0.40, 0.40, 0.10])
                    g_all = d
                    for idx_nz in nz:
                        g_all = math.gcd(g_all, int(idx_nz))
                    if g_all > 1:
                        continue
                    sign = int(rng.choice([-1, -2, 2], p=[0.70, 0.15, 0.15]))
                    B = _skew_circulant_matrix(row, sign)
                else:
                    K = 1 if trial % 2 == 0 else 2
                    B = np.eye(d, dtype=np.int64) * 3
                    for i in range(5):
                        B[i, (i + 1) % 5] = 1
                        B[i, (i + 2) % 5] = 1
                        B[i, (i + 3) % 5] = -1
                        B[i, (i + 4) % 5] = -1
                    for ex in range(5, d):
                        B[ex, ex] = int(rng.choice([2, 3, 4]))
                        cols = rng.choice(range(5), size=int(rng.integers(1, 5)), replace=False)
                        for c in cols:
                            B[ex, c] = int(rng.choice([-2, -1, 1, 2]))
                            B[c, ex] = int(rng.choice([-1, 0, 1]))
                    if d == 7:
                        B[5, 6] = int(rng.choice([-1, 0, 1]))
                        B[6, 5] = int(rng.choice([-1, 0, 1]))

                D = abs(sweep._exact_int_det(B))
                lo, hi = det_win[K]
                if not (lo <= D <= hi):
                    continue
                accepted += 1
                u_fd, det_val, r_min = sweep.enumerate_lattice_torus_points(B, max_det=hi + 50)
                if u_fd is None:
                    continue
                if r_min > best_kind_rmin:
                    best_kind_rmin = r_min
                # Save top r_min candidates for phason optimization!
                if r_min >= (1.75 if K == 1 else 1.85):
                    top_rmin_candidates.append((r_min, det_val, B.copy(), K, kind))

                # Fast evaluation with 2 phasons (center + random) for K=1, random shifted for K>=2
                n_phi = 3 if K == 1 else 2
                for pi in range(n_phi):
                    all_pts = []
                    for kc in range(K):
                        if kc == 0 and pi == 0:
                            phi = np.full(d, 0.5 / 7.0)
                        else:
                            phi = rng.random(d)
                        pts_k = np.floor(7.0 * ((u_fd + phi[None, :]) % 1.0)).astype(np.int8) % 7
                        all_pts.append(pts_k)
                    pts = np.vstack(all_pts)
                    g = sweep.points_to_grid(pts, d)
                    c_cnt = sweep.closed_nbr_count(g)
                    cf = int((g & (c_cnt == 1)).sum())
                    if cf < best_kind_M * 0.85 and cf < (700 if d == 6 else 2200):
                        continue
                    est = sweep.fast_greedy_from_points(pts, d, rng=rng) if cf < int(g.sum()) else cf
                    if est > best_kind_M:
                        best_kind_M = est
                        best_kind_grid = g
                        best_kind_info = {
                            "kind": kind, "K_cosets": K, "det_B": det_val,
                            "r_min_torus": round(r_min, 5),
                            "unique_cand": int(g.sum()), "conflict_free": cf,
                            "pruned_est": est, "B": B.tolist(),
                        }
            # Final hole-completion on best candidate of this kind
            comp_M = 0
            if best_kind_grid is not None:
                gf, core_sz, add_sz = sweep.greedy_prune_and_complete(best_kind_grid, d, complete=True, rng=rng)
                comp_M = int(gf.sum())
                ok, M_v, _ = sweep.verify_independent_exact(gf)
                assert ok and M_v == comp_M
                best_kind_info["core_M"] = core_sz
                best_kind_info["added_holes"] = add_sz
                best_kind_info["completed_M"] = comp_M
                if comp_M > best_d_M:
                    best_d_M = comp_M
                    best_d_grid = gf
                    best_d_info = dict(best_kind_info)
            by_kind[kind] = {
                "trials": n_tr,
                "det_accepted": accepted,
                "best_r_min_torus": round(best_kind_rmin, 5),
                "best_completed_M": comp_M,
                "best_info": best_kind_info,
            }

        # Phason polish on top-12 highest-r_min lattices found across all kinds!
        top_rmin_candidates.sort(key=lambda t: (t[0], t[1]), reverse=True)
        # Deduplicate by (det_val, r_min)
        seen_dr = set()
        polished = []
        for r_min, det_val, B, K, kind in top_rmin_candidates:
            sig = (det_val, round(r_min, 4), K)
            if sig in seen_dr:
                continue
            seen_dr.add(sig)
            polished.append((r_min, det_val, B, K, kind))
            if len(polished) >= 12:
                break

        polish_best_M = 0
        polish_best_info: dict[str, Any] = {}
        for r_min, det_val, B, K, kind in polished:
            u_fd, _, _ = sweep.enumerate_lattice_torus_points(B, max_det=det_val + 10)
            if u_fd is None:
                continue
            for pi in range(10):
                all_pts = []
                for kc in range(K):
                    phi = np.full(d, 0.5 / 7.0) if (pi == 0 and kc == 0) else rng.random(d)
                    all_pts.append(np.floor(7.0 * ((u_fd + phi[None, :]) % 1.0)).astype(np.int8) % 7)
                pts = np.vstack(all_pts)
                g = sweep.points_to_grid(pts, d)
                c_cnt = sweep.closed_nbr_count(g)
                cf = int((g & (c_cnt == 1)).sum())
                if cf >= best_d_M * 0.90:
                    gf, core_sz, add_sz = sweep.greedy_prune_and_complete(g, d, complete=True, rng=rng)
                    Mf = int(gf.sum())
                    if Mf > polish_best_M:
                        polish_best_M = Mf
                        polish_best_info = {
                            "kind": kind + "_phason_polished", "K_cosets": K, "det_B": det_val,
                            "r_min_torus": round(r_min, 5), "core_M": core_sz,
                            "added_holes": add_sz, "completed_M": Mf, "B": B.tolist(),
                        }
                    if Mf > best_d_M:
                        ok, M_v, _ = sweep.verify_independent_exact(gf)
                        assert ok and M_v == Mf
                        best_d_M = Mf
                        best_d_grid = gf
                        best_d_info = dict(polish_best_info)

        out[f"d{d}"] = {
            "by_kind": by_kind,
            "n_high_rmin_polished": len(polished),
            "polish_best_M": polish_best_M,
            "best_M": best_d_M,
            "best_rate": round(best_d_M ** (1.0 / d), 6) if best_d_M > 0 else 0.0,
            "best_info": best_d_info,
            "runtime_s": round(time.monotonic() - t0, 3),
        }
        best_grids[f"d{d}"] = best_d_grid
        print(
            f"[PartB d={d}] best_M={best_d_M} rate={out[f'd{d}']['best_rate']:.6f} "
            f"kind={best_d_info.get('kind')} K={best_d_info.get('K_cosets')} "
            f"det={best_d_info.get('det_B')} rmin={best_d_info.get('r_min_torus')} ({out[f'd{d}']['runtime_s']}s)",
            flush=True,
        )
    return {"results": out, "grids": best_grids}


def part_c_switched_slope_and_galois_and_baseline(rng: np.random.Generator) -> dict[str, Any]:
    """True switched-slope piecewise-linear congruences, F_{7^2}^3 / F_{7^3}^2 sets, and honest random baselines."""
    out: dict[str, Any] = {}
    best_grids: dict[str, np.ndarray] = {}

    # --- C1: True switched-slope piecewise-linear congruences ---
    for d in (6, 7):
        t0 = time.monotonic()
        coords = sweep.make_coords_grid(d).astype(np.int64)
        M_list = [97, 101, 109, 113, 127] if d == 6 else [211, 223, 229, 241, 251]
        n_t = 90 if d == 6 else 40
        best_M = 0
        best_grid = np.zeros((7,) * d, dtype=np.bool_)
        best_cfg: dict[str, Any] = {}
        for trial in range(n_t):
            M_mod = M_list[trial % len(M_list)]
            # Distinct slope vectors a0, a1, a2 for 3 regimes indexed by h(x) mod 7
            a0 = rng.integers(1, M_mod, size=d, dtype=np.int64)
            a1 = (a0 + rng.integers(-5, 6, size=d, dtype=np.int64)) % M_mod
            a2 = rng.integers(1, M_mod, size=d, dtype=np.int64)
            w = rng.integers(-1, 2, size=d, dtype=np.int64)
            if not np.any(w):
                w[0] = 1
            h = (coords @ w) % 7
            r0, r1, r2 = [int(rng.integers(0, M_mod)) for _ in range(3)]
            m0 = (h <= 2) & (((coords @ a0) % M_mod) == r0)
            m1 = ((h == 3) | (h == 4)) & (((coords @ a1) % M_mod) == r1)
            m2 = (h >= 5) & (((coords @ a2) % M_mod) == r2)
            mask = m0 | m1 | m2
            n_sel = int(mask.sum())
            if n_sel == 0 or n_sel > (3200 if d == 6 else 8500):
                continue
            g = mask.reshape((7,) * d)
            gf, core_sz, add_sz = sweep.greedy_prune_and_complete(g, d, complete=True, rng=rng)
            Mf = int(gf.sum())
            if Mf > best_M:
                ok, Mv, _ = sweep.verify_independent_exact(gf)
                assert ok and Mv == Mf
                best_M = Mf
                best_grid = gf
                best_cfg = {
                    "M_mod": M_mod, "cand_size": n_sel, "core_M": core_sz,
                    "added_holes": add_sz, "completed_M": Mf,
                    "rate": round(Mf ** (1.0 / d), 6),
                }
        out[f"C1_switched_slope_d{d}"] = {**best_cfg, "trials": n_t, "runtime_s": round(time.monotonic() - t0, 3)}
        best_grids[f"C1_d{d}"] = best_grid
        print(f"[PartC1 d={d}] best_M={best_M} ({out[f'C1_switched_slope_d{d}']['runtime_s']}s)", flush=True)

    # --- C2: F_{7^2}^3 and F_{7^3}^2 multiplicative/norm algebraic multi-cosets on Z_7^6 ---
    t0 = time.monotonic()
    c6 = sweep.make_coords_grid(6).astype(np.int64)
    # In F_{7^2} = F_7[i]/(i^2 + 1) (since -1 is non-residue mod 7: (-1)^3 = -1),
    # norm N(a + b i) = a^2 + b^2 mod 7.
    n0 = (c6[:, 0] ** 2 + c6[:, 1] ** 2) % 7
    n1 = (c6[:, 2] ** 2 + c6[:, 3] ** 2) % 7
    n2 = (c6[:, 4] ** 2 + c6[:, 5] ** 2) % 7
    # Also cross-product real/imag parts of z0*z1 + c*z2 in F_{7^2}
    re01 = (c6[:, 0] * c6[:, 2] - c6[:, 1] * c6[:, 3]) % 7
    im01 = (c6[:, 0] * c6[:, 3] + c6[:, 1] * c6[:, 2]) % 7
    best_g_M = 0
    best_g_grid = np.zeros((7,) * 6, dtype=np.bool_)
    best_g_cfg: dict[str, Any] = {}
    for trial in range(60):
        mode = trial % 2
        if mode == 0:
            # Multi-coset norm-sum + linear constraint in F_{7^2}^3
            a0, a1, a2 = [int(rng.integers(1, 7)) for _ in range(3)]
            b0, b1 = int(rng.integers(0, 7)), int(rng.integers(0, 7))
            val = (a0 * n0 + a1 * n1 + a2 * n2 + b0 * c6[:, 0] + b1 * c6[:, 2]) % 7
            # Pick 2nd independent equation on im/re parts to target ~1000..2500 pts
            r_pair = (int(rng.integers(0, 7)), int(rng.integers(0, 7)))
            mask = (val == r_pair[0]) & (((re01 + c6[:, 4]) % 7) == r_pair[1])
        else:
            # Algebraic conic/norm fiber in F_{7^2}^3: z0*z1 + lam*z2 = mu (|S| = 7^4 = 2401)
            lam = int(rng.integers(1, 7))
            mu_r, mu_i = int(rng.integers(0, 7)), int(rng.integers(0, 7))
            mask = (((re01 + lam * c6[:, 4]) % 7) == mu_r) & (((im01 + lam * c6[:, 5]) % 7) == mu_i)
            # Optionally intersect with 1 norm coset to get sparser candidate
            if trial % 4 == 3:
                nr = int(rng.integers(0, 7))
                mask &= (n0 == nr) | (n0 == (nr + 1) % 7) | (n0 == (nr + 2) % 7)
        n_sel = int(mask.sum())
        if n_sel == 0 or n_sel > 3500:
            continue
        g = mask.reshape((7,) * 6)
        gf, core_sz, add_sz = sweep.greedy_prune_and_complete(g, 6, complete=True, rng=rng)
        Mf = int(gf.sum())
        if Mf > best_g_M:
            ok, Mv, _ = sweep.verify_independent_exact(gf)
            assert ok and Mv == Mf
            best_g_M = Mf
            best_g_grid = gf
            best_g_cfg = {
                "mode": "norm_sum" if mode == 0 else "conic_F49_z0z1_lamz2",
                "cand_size": n_sel, "core_M": core_sz, "added_holes": add_sz,
                "completed_M": Mf, "rate": round(Mf ** (1.0 / 6), 6),
            }
    out["C2_F49_algebraic_d6"] = {**best_g_cfg, "trials": 60, "runtime_s": round(time.monotonic() - t0, 3)}
    best_grids["C2_d6"] = best_g_grid
    print(f"[PartC2 F49 d=6] best_M={best_g_M} ({out['C2_F49_algebraic_d6']['runtime_s']}s)", flush=True)

    # --- C3: Honest random-greedy baselines (fixing sweep.py F6c empty-grid bug) ---
    for d in (6, 7):
        t0 = time.monotonic()
        N = 7**d
        blocked = np.zeros((7,) * d, dtype=np.bool_)
        grid = np.zeros((7,) * d, dtype=np.bool_)
        perm = rng.permutation(N)
        cnt = 0
        for fi in perm:
            if not blocked.flat[fi]:
                tmp = int(fi)
                pt = [0] * d
                for j in range(d - 1, -1, -1):
                    pt[j] = tmp % 7
                    tmp //= 7
                pt_t = tuple(pt)
                grid[pt_t] = True
                sweep.add_point_to_counts_bool(blocked, pt_t)
                cnt += 1
        ok, Mv, _ = sweep.verify_independent_exact(grid)
        assert ok and Mv == cnt
        out[f"C3_random_greedy_d{d}"] = {
            "M": cnt,
            "rate": round(cnt ** (1.0 / d), 6),
            "runtime_s": round(time.monotonic() - t0, 3),
        }
        print(f"[PartC3 rand d={d}] M={cnt} rate={cnt**(1.0/d):.6f} ({out[f'C3_random_greedy_d{d}']['runtime_s']}s)", flush=True)

    return {"results": out, "grids": best_grids}


def main() -> None:
    t_start = time.monotonic()
    rng = np.random.default_rng(2026122099)

    part_a = part_a_quotient_multicoset(rng)
    part_b = part_b_deep_non_toeplitz_lattices(rng)
    part_c = part_c_switched_slope_and_galois_and_baseline(rng)

    # Full diagnostics on the top genuinely non-lift witnesses from each part
    diags: dict[str, Any] = {}
    for k, g in part_a["grids"].items():
        if int(g.sum()) > 0:
            diags[f"PartA_{k}"] = sweep.compute_diagnostics(g, f"PartA_{k}", "quotient_multicoset_F7")
    for k, g in part_b["grids"].items():
        if int(g.sum()) > 0:
            diags[f"PartB_{k}"] = sweep.compute_diagnostics(g, f"PartB_{k}", "non_toeplitz_multicoset_lattice")
    for k, g in part_c["grids"].items():
        if int(g.sum()) > 0:
            diags[f"PartC_{k}"] = sweep.compute_diagnostics(g, f"PartC_{k}", "switched_slope_or_F49")

    # Summary comparison per dimension (comparing pure non-lift generators honestly against records)
    records = {
        6: {"staged_1109": 1109, "true_map_record": 1118, "vartheta_floor": 1333},
        7: {"staged_3686": 3686, "true_map_record": 3686, "vartheta_floor": 4424},
    }
    best_per_d: dict[str, Any] = {}
    for d in (6, 7):
        cands = [v for v in diags.values() if v["d"] == d]
        cands.sort(key=lambda r: r["M"], reverse=True)
        top = cands[0]
        rec_true = records[d]["true_map_record"]
        best_per_d[f"d{d}"] = {
            "best_non_lift_M": top["M"],
            "best_non_lift_name": top["name"],
            "best_non_lift_family": top["family"],
            "best_non_lift_rate": top["M_pow_1_over_d"],
            "frac_of_true_record": round(top["M"] / rec_true, 6),
            "beat_true_record": top["M"] > rec_true,
            "records": records[d],
        }

    # Save exact coordinates of best Part B d=7 and best Part A d=6/d=7 winners
    witnesses = {}
    for tag, g in [("PartA_d6_k2", part_a["grids"]["d6_k2"]),
                   ("PartA_d6_k3", part_a["grids"]["d6_k3"]),
                   ("PartA_d7_k3", part_a["grids"]["d7_k3"]),
                   ("PartB_d6", part_b["grids"]["d6"]),
                   ("PartB_d7", part_b["grids"]["d7"])]:
        if int(g.sum()) > 0:
            witnesses[tag] = {"M": int(g.sum()), "points": sweep.grid_to_points(g).tolist()}
    (OUT_DIR / "deep_witnesses.json").write_text(json.dumps(witnesses), encoding="utf-8")

    payload = {
        "agent": "p4_w10",
        "script": "deep_multicoset_sweep.py",
        "seed": 2026122099,
        "vartheta_C7": VARTHETA_C7,
        "total_runtime_s": round(time.monotonic() - t_start, 3),
        "part_a_quotient_multicoset": part_a["results"],
        "part_b_non_toeplitz_lattices": part_b["results"],
        "part_c_switched_slope_F49_and_baselines": part_c["results"],
        "diagnostics": diags,
        "summary_non_lift": best_per_d,
    }
    (OUT_DIR / "deep_output.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"\nALL DONE in {payload['total_runtime_s']:.2f}s")
    for k, r in sorted(diags.items()):
        print(
            f"  {k:14s}: d={r['d']} M={r['M']:4d} rate={r['M_pow_1_over_d']:.6f} "
            f"b0={r['b0_mass_frac']:.4f} b1={r['b1_mass_frac']:.4f} "
            f"max|xhat|={r['max_xhat_abs']:.4f} max_tv={r['max_marg_tv']:.4f} "
            f"Eadd/r={r['e_add_over_M4_div_N']:.2f} stab={r['translation_stabilizer']} rk={r['f7_affine_rank']}"
        )


if __name__ == "__main__":
    main()
