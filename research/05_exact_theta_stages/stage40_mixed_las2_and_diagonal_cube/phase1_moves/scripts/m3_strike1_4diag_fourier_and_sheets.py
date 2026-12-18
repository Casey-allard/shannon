r"""Stage 40 Move 3 - Strike 3.1:
Symmetrized 4-Diagonal Fourier Line-Spectrum, Sheet-Occupancy, Phi_4 Joint Embedding,
and Delta-s Spoke-Usage Diagnostics across C_5^{2,3,4} (Gate G1) and C_7^{3..7} Champions
vs. Random Greedy MIS & High-Density/Size-Matched Random-MIS Nulls (A38-3).

Outputs JSON receipt: m3_strike1_4diag_fourier_and_sheets.json
"""

from __future__ import annotations

import itertools
import json
import math
import pathlib
import time
from typing import Any

import numpy as np
from ortools.sat.python import cp_model


SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
OUT_JSON = SCRIPT_DIR / "m3_strike1_4diag_fourier_and_sheets.json"

EPS4 = np.array(
    [
        [1, 1, 1],
        [1, 1, -1],
        [1, -1, 1],
        [-1, 1, 1],
    ],
    dtype=np.int16,
)

# Exact Lean-certified witness33 from ShannonC7/AlphaC7Cube.lean (lines 5640-5652)
LEAN_I33 = np.array(
    [
        [0, 1, 1], [0, 4, 2], [0, 4, 4], [0, 6, 0], [0, 6, 5],
        [1, 1, 4], [1, 1, 6], [1, 3, 0], [1, 6, 3], [2, 1, 2],
        [2, 3, 3], [2, 3, 5], [2, 5, 6], [2, 6, 1], [3, 0, 4],
        [3, 0, 6], [3, 2, 0], [3, 4, 1], [3, 5, 4], [4, 0, 2],
        [4, 2, 5], [4, 3, 3], [4, 4, 6], [5, 0, 5], [5, 1, 0],
        [5, 3, 1], [5, 5, 2], [5, 5, 4], [5, 6, 0], [6, 0, 3],
        [6, 2, 3], [6, 2, 5], [6, 4, 6],
    ],
    dtype=np.int16,
)


def verify_independent_set(pts: np.ndarray, q: int) -> tuple[int, int, int]:
    """Return (n, n_unique, n_edges) in C_q^{strong_pow d}."""
    pts = np.asarray(pts, dtype=np.int16) % q
    n, d = pts.shape
    # Check uniqueness via base-q encoding
    powers = (q ** np.arange(d, dtype=np.int64))
    codes = pts.astype(np.int64) @ powers
    n_unique = int(np.unique(codes).size)
    edges = 0
    bs = 256
    for i in range(0, n, bs):
        blk = pts[i : i + bs]
        diff = np.abs(blk[:, None, :] - pts[None, :, :])
        cd = np.minimum(diff, q - diff)
        adj = np.all(cd <= 1, axis=-1)
        edges += int(adj.sum())
    n_edges = (edges - n) // 2
    return n, n_unique, n_edges


def build_c7_d5_linear_b343() -> np.ndarray:
    """Find an exact 3D linear subspace of F_7^5 (size 343) independent in C_7^5."""
    # Search simple H = [[1, a, b, 0, c], [0, d, e, 1, f]] so ker(H) avoids {-1,0,1}^5 \ {0}.
    # Equivalent: H u != 0 for all nonzero u in {-1,0,1}^5.
    vecs = np.array(list(itertools.product([-1, 0, 1], repeat=5)), dtype=np.int16)
    vecs = vecs[np.any(vecs != 0, axis=1)]
    # Canonical 2x5 parity-check over F_7: check small integer entries systematically
    # Known: columns (1,0), (0,1), (2,1), (1,3), (3,2) -> test quickly
    candidates = [
        np.array([[1, 0, 2, 1, 3], [0, 1, 1, 3, 2]], dtype=np.int16),
        np.array([[1, 0, 2, 2, 3], [0, 1, 1, 3, 2]], dtype=np.int16),
        np.array([[1, 0, 1, 2, 3], [0, 1, 2, 1, 3]], dtype=np.int16),
    ]
    # If none works, brute search deterministic candidates
    H_found = None
    for H in candidates:
        prod = (vecs @ H.T) % 7
        if np.all(np.any(prod != 0, axis=1)):
            H_found = H
            break
    if H_found is None:
        rng = np.random.default_rng(4031)
        for _ in range(50000):
            M = rng.integers(0, 7, size=(2, 3), dtype=np.int16)
            H = np.hstack([np.eye(2, dtype=np.int16), M])
            prod = (vecs @ H.T) % 7
            if np.all(np.any(prod != 0, axis=1)):
                H_found = H
                break
    assert H_found is not None, "Failed to find edge-free linear 343 code in F_7^5"
    # Enumerate ker(H_found) in F_7^5
    all_pts = np.array(list(itertools.product(range(7), repeat=5)), dtype=np.int16)
    ker_mask = np.all((all_pts @ H_found.T) % 7 == 0, axis=1)
    pts = all_pts[ker_mask]
    assert pts.shape == (343, 5)
    return pts


def solve_exact_mis_cpsat(
    q: int,
    d: int,
    target_size: int | None = None,
    seed: int = 0,
    forbidden_sets: list[set[int]] | None = None,
) -> np.ndarray:
    """Solve for an independent set of C_q^d via CP-SAT with optional exact target size."""
    n_v = q**d
    coords = np.array(list(itertools.product(range(q), repeat=d)), dtype=np.int16)
    # Build clique cover from 2x2...x2 subcubes (exact clique cover of C_q^d)
    # Every edge in C_q^d is contained in at least one 2^d-box {x + {0,1}^d mod q}.
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(n_v)]

    # 2^d cliques suffice to cover all edges of C_q^d!
    shifts = np.array(list(itertools.product([0, 1], repeat=d)), dtype=np.int16)
    powers = q ** np.arange(d - 1, -1, -1, dtype=np.int64)
    for base_idx in range(n_v):
        base = coords[base_idx]
        box = (base[None, :] + shifts) % q
        idxs = (box.astype(np.int64) @ powers).tolist()
        model.Add(sum(x[j] for j in idxs) <= 1)

    if forbidden_sets:
        for fset in forbidden_sets:
            # Forbid exact same set (requires at least one element dropped)
            model.Add(sum(x[j] for j in fset) <= len(fset) - 1)

    rng = np.random.default_rng(seed)
    if target_size is not None:
        model.Add(sum(x) == target_size)
        # Pure feasibility (NO random Maximize, which wastes 30s proving weight optimality!)
        # Break symmetry/diversify via random decision strategy + random_seed!
        perm = rng.permutation(n_v).tolist()
        model.AddDecisionStrategy(
            [x[i] for i in perm],
            cp_model.CHOOSE_FIRST,
            cp_model.SELECT_MAX_VALUE,
        )
    else:
        model.Maximize(sum(x))

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 2
    solver.parameters.random_seed = int(seed) + 1
    solver.parameters.search_branching = cp_model.FIXED_SEARCH if target_size is not None else cp_model.AUTOMATIC_SEARCH
    solver.parameters.max_time_in_seconds = 10.0
    status = solver.Solve(model)
    if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        # Fallback to automatic search with random_seed if fixed order timed out
        solver.parameters.search_branching = cp_model.AUTOMATIC_SEARCH
        solver.parameters.max_time_in_seconds = 20.0
        status = solver.Solve(model)
    assert status in (cp_model.OPTIMAL, cp_model.FEASIBLE), f"CP-SAT failed: {status}"
    sel = [i for i in range(n_v) if solver.Value(x[i]) == 1]
    return coords[sel]


def random_greedy_mis(q: int, d: int, seed: int) -> np.ndarray:
    """Fast vectorized/indexed random greedy MIS on C_q^d."""
    rng = np.random.default_rng(seed)
    n_v = q**d
    order = rng.permutation(n_v)
    blocked = np.zeros(n_v, dtype=np.bool_)
    powers = q ** np.arange(d - 1, -1, -1, dtype=np.int64)
    # Precompute neighbor offsets in coords
    nbr_offsets = np.array(list(itertools.product([-1, 0, 1], repeat=d)), dtype=np.int16)
    chosen = []
    # Decode on the fly
    for idx in order:
        if blocked[idx]:
            continue
        chosen.append(int(idx))
        # Decode idx to base-q vector
        tmp = int(idx)
        pt = np.empty(d, dtype=np.int16)
        for j in range(d - 1, -1, -1):
            pt[j] = tmp % q
            tmp //= q
        nbrs = (pt[None, :] + nbr_offsets) % q
        nbr_idxs = nbrs.astype(np.int64) @ powers
        blocked[nbr_idxs] = True
    # Decode chosen
    pts = np.empty((len(chosen), d), dtype=np.int16)
    for k, idx in enumerate(chosen):
        tmp = idx
        for j in range(d - 1, -1, -1):
            pts[k, j] = tmp % q
            tmp //= q
    return pts


def high_density_local_search_mis(
    q: int, d: int, seed: int, steps: int = 8000
) -> np.ndarray:
    """Randomized 1-for-2 swap + greedy fill MIS for higher-density null controls (d=4,5)."""
    rng = np.random.default_rng(seed)
    n_v = q**d
    powers = q ** np.arange(d - 1, -1, -1, dtype=np.int64)
    nbr_offsets = np.array(list(itertools.product([-1, 0, 1], repeat=d)), dtype=np.int16)
    # Exclude zero offset
    nonzero = np.any(nbr_offsets != 0, axis=1)
    nbr_offsets = nbr_offsets[nonzero]

    def idx_to_pt(idx: int) -> np.ndarray:
        pt = np.empty(d, dtype=np.int16)
        tmp = idx
        for j in range(d - 1, -1, -1):
            pt[j] = tmp % q
            tmp //= q
        return pt

    def nbr_indices(idx: int) -> np.ndarray:
        pt = idx_to_pt(idx)
        return ((pt[None, :] + nbr_offsets) % q).astype(np.int64) @ powers

    # Start from random greedy MIS
    init_pts = random_greedy_mis(q, d, seed)
    in_set = np.zeros(n_v, dtype=np.bool_)
    conflict_cnt = np.zeros(n_v, dtype=np.int16)
    cur_list = (init_pts.astype(np.int64) @ powers).tolist()
    for idx in cur_list:
        in_set[idx] = True
        conflict_cnt[nbr_indices(idx)] += 1

    best_list = list(cur_list)

    for step in range(steps):
        # Find any vertex with conflict_cnt == 1 (1-swap candidate) or == 0 (free add)
        free = np.flatnonzero((~in_set) & (conflict_cnt == 0))
        if free.size > 0:
            v = int(rng.choice(free))
            in_set[v] = True
            cur_list.append(v)
            conflict_cnt[nbr_indices(v)] += 1
            if len(cur_list) > len(best_list):
                best_list = list(cur_list)
            continue
        # Otherwise pick a random vertex in cur_list, drop it, and greedily refill
        # (classic plateau/1-2 kick for MIS)
        drop_pos = int(rng.integers(0, len(cur_list)))
        u = cur_list[drop_pos]
        u_nbrs = nbr_indices(u)
        in_set[u] = False
        conflict_cnt[u_nbrs] -= 1
        cur_list[drop_pos] = cur_list[-1]
        cur_list.pop()

        # Candidates freed by dropping u are among u_nbrs + {u}
        cands = u_nbrs[(~in_set[u_nbrs]) & (conflict_cnt[u_nbrs] == 0)]
        if cands.size > 0:
            rng.shuffle(cands)
            added = []
            for v in cands:
                v_int = int(v)
                if conflict_cnt[v_int] == 0 and not in_set[v_int]:
                    in_set[v_int] = True
                    cur_list.append(v_int)
                    conflict_cnt[nbr_indices(v_int)] += 1
                    added.append(v_int)
            if len(cur_list) >= len(best_list):
                if len(cur_list) > len(best_list):
                    best_list = list(cur_list)
            elif len(added) == 0:
                # Re-insert u
                in_set[u] = True
                cur_list.append(u)
                conflict_cnt[u_nbrs] += 1
        else:
            # Re-insert u
            in_set[u] = True
            cur_list.append(u)
            conflict_cnt[u_nbrs] += 1

    pts = np.empty((len(best_list), d), dtype=np.int16)
    for k, idx in enumerate(best_list):
        pts[k] = idx_to_pt(idx)
    return pts


def compute_full_diagnostics(pts: np.ndarray, q: int, name: str) -> dict[str, Any]:
    """Compute exact 4-diagonal Fourier line-spectrum, sheet stats, Phi_4 MI, and Delta-s histograms."""
    t0 = time.perf_counter()
    pts = np.asarray(pts, dtype=np.int16) % q
    n, d = pts.shape
    _, n_uniq, n_edges = verify_independent_set(pts, q)
    assert n_uniq == n and n_edges == 0, f"{name} invalid: uniq={n_uniq}/{n}, edges={n_edges}"

    # 1. Exact d-dimensional FFT on Z_q^d
    grid = np.zeros((q,) * d, dtype=np.float64)
    grid[tuple(pts[:, j] for j in range(d))] = 1.0
    fhat = np.fft.fftn(grid)
    power = (fhat.real**2 + fhat.imag**2)  # |fhat(xi)|^2

    # Global Parseval check
    total_nonzero_power = float(power.sum() - power[(0,) * d])
    expected_nonzero_power = float(n * (q**d - n))
    parseval_err = abs(total_nonzero_power - expected_nonzero_power) / max(1.0, expected_nonzero_power)
    assert parseval_err < 1e-10, f"Parseval error {parseval_err}"
    global_mean_power = expected_nonzero_power / (q**d - 1)

    # Lovasz stop-band decomposition (mode has >= 1 coord == +/- (q-1)//2)
    stop_val = (q - 1) // 2
    stop_coords = (stop_val, q - stop_val)
    # Build coordinate-weight grids via indexing
    # Compute Hamming weight and stop-band indicator on Z_q^d
    idx_grids = np.indices((q,) * d, dtype=np.int8)
    hamming_w = np.sum(idx_grids != 0, axis=0)
    has_stop = np.any((idx_grids == stop_coords[0]) | (idx_grids == stop_coords[1]), axis=0)
    stop_band_frac = float(power[has_stop].sum() / total_nonzero_power)

    # Exact Lovasz optimality residual check on C_q^d:
    # M_hat(k) = 1 + cos(2*pi*k/q) / cos(pi/q)
    # Wait: eigenvalue of C_q adj is 2*cos(2*pi*k/q), min at k=(q-1)//2 is -2*cos(pi/q)
    # So M_hat(k) = 1 + (2*cos(2*pi*k/q)) / (2*cos(pi/q)) = 1 + cos(2*pi*k/q)/cos(pi/q)
    mhat_1d = np.array(
        [1.0 + math.cos(2.0 * math.pi * k / q) / math.cos(math.pi / q) for k in range(q)],
        dtype=np.float64,
    )
    mhat_1d[stop_val] = 0.0
    mhat_1d[q - stop_val] = 0.0
    # Compute exact Lovasz dual residual: sum_{xi != 0} prod_j mhat_1d[xi_j] |fhat(xi)|^2 / q^d
    # Use outer product iteratively
    mhat_nd = mhat_1d
    for _ in range(d - 1):
        mhat_nd = np.multiply.outer(mhat_nd, mhat_1d)
    lovasz_lhs = float((mhat_nd * power).sum() / (q**d))
    lovasz_dc = float((mhat_1d[0] ** d) * (n**2) / (q**d))
    # Identity for ANY independent set: lovasz_lhs == n!
    lovasz_id_err = abs(lovasz_lhs - n) / max(1.0, float(n))
    assert lovasz_id_err < 1e-9, f"Lovasz identity err={lovasz_id_err}"
    # Penalty gap = lovasz_lhs - lovasz_dc = n - n^2 / theta^d
    theta_q = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
    assert abs((q / mhat_1d[0]) - theta_q) < 1e-12

    res: dict[str, Any] = {
        "name": name,
        "q": q,
        "d": d,
        "size": n,
        "rate": float(n ** (1.0 / d)),
        "theta_q": float(theta_q),
        "theta_ratio": float((n ** (1.0 / d)) / theta_q),
        "parseval_rel_err": float(parseval_err),
        "lovasz_id_rel_err": float(lovasz_id_err),
        "global_nonzero_mean_power": float(global_mean_power),
        "stop_band_energy_frac": float(stop_band_frac),
    }

    # Special 2D diagonal check for C_5^2 (Gate G1)
    if d == 2:
        diag2 = np.array([[1, 1], [1, -1]], dtype=np.int16)
        w2_mask = hamming_w == 2
        w2_mean = float(power[w2_mask].mean())
        k_stats = {}
        sheet_vars = []
        sheet_entropies = []
        ds_hist_all = np.zeros((q + 1) // 2, dtype=np.int64)
        max_ds_hist = np.zeros((q + 1) // 2, dtype=np.int64)
        for k in range(1, (q + 1) // 2):
            vals = []
            for eps in diag2:
                xi = tuple((int(k * eps[j]) % q) for j in range(2))
                vals.append(float(power[xi]))
            mean_v = float(np.mean(vals))
            k_stats[f"k={k}"] = {
                "mean_power": mean_v,
                "R_global": mean_v / global_mean_power,
                "R_shell2": mean_v / w2_mean if w2_mean > 0 else 0.0,
                "min_power": float(np.min(vals)),
                "max_power": float(np.max(vals)),
            }
        # Sheet occupancy & Delta-s
        for eps in diag2:
            s = (pts @ eps) % q
            cnts = np.bincount(s, minlength=q).astype(np.float64)
            v_sheet = float(q * np.sum((cnts - n / q) ** 2) / (n**2))
            p_s = cnts[cnts > 0] / n
            ent = float(-np.sum(p_s * np.log2(p_s)))
            sheet_vars.append(v_sheet)
            sheet_entropies.append(ent)
            # Pair differences
            ds = np.abs(s[:, None] - s[None, :])
            ds = np.minimum(ds, q - ds)
            iu = np.triu_indices(n, k=1)
            for b in range((q + 1) // 2):
                ds_hist_all[b] += int(np.sum(ds[iu] == b))
        # Max over both 2D diagonals
        s_all = (pts @ diag2.T) % q  # (n, 2)
        ds_both = np.abs(s_all[:, None, :] - s_all[None, :, :])
        ds_both = np.minimum(ds_both, q - ds_both)
        iu = np.triu_indices(n, k=1)
        max_ds = np.max(ds_both[iu[0], iu[1], :], axis=1)
        for b in range((q + 1) // 2):
            max_ds_hist[b] = int(np.sum(max_ds == b))
        res["diag2_fourier"] = k_stats
        res["diag2_sheet_var_mean"] = float(np.mean(sheet_vars))
        res["diag2_sheet_entropy_norm"] = float(np.mean(sheet_entropies) / math.log2(q))
        res["diag2_delta_s_frac"] = (ds_hist_all / max(1, int(ds_hist_all.sum()))).tolist()
        res["diag2_max_delta_s_frac"] = (max_ds_hist / max(1, int(max_ds_hist.sum()))).tolist()
        res["elapsed_s"] = round(time.perf_counter() - t0, 4)
        return res

    # 2. For d >= 3: exact symmetrized 4-diagonal Fourier line-spectrum across ALL C(d,3) triples & 4 diagonals
    w3_mask = hamming_w == 3
    w3_mean_power = float(power[w3_mask].mean())
    triples = list(itertools.combinations(range(d), 3))
    n_triples = len(triples)
    half_q = (q - 1) // 2

    # Collect power(k * eps_T) directly from FFT AND verify Parseval identity against 1D sheet DFT!
    k_powers: dict[int, list[float]] = {k: [] for k in range(1, half_q + 1)}
    sheet_vars: list[float] = []
    sheet_entropies: list[float] = []
    phi4_kl_3d_list: list[float] = []
    phi4_kl_1d_sum_list: list[float] = []
    phi4_capture_ratio_list: list[float] = []
    max_parseval_sheet_err = 0.0

    # Also compute exact 4-diagonal pair Delta-s histograms (all pairs, AND T-isolated pairs for d>=4!)
    ds_all_counts = np.zeros(half_q + 1, dtype=np.int64)
    max_ds_all_counts = np.zeros(half_q + 1, dtype=np.int64)
    ds_iso_counts = np.zeros(half_q + 1, dtype=np.int64)
    max_ds_iso_counts = np.zeros(half_q + 1, dtype=np.int64)
    n_iso_pairs_total = 0

    # For large n (d=6,7), compute all-pair Delta-s EXACTLY via 1D sheet histograms (O(n)!)
    # and compute max_ds_all & isolated pairs via chunked/direct check on d<=5 or exact 3D marginal counts!
    # Wait: ALL-PAIR Delta-s and max_ds_all depend ONLY on the 3D marginal histogram count_3d[x_T] (size q^3 = 343)!!
    # WHOA! That makes ALL-PAIR Delta-s & max_ds_all 100% EXACT and INSTANT even for n = 3686!
    coords3 = np.array(list(itertools.product(range(q), repeat=3)), dtype=np.int16)  # (q^3, 3)
    s4_coords3 = (coords3 @ EPS4.T) % q  # (q^3, 4)
    # Pairwise |Delta s| on Z_q^3 x Z_q^3: shape (q^3, q^3, 4)
    ds4_table = np.abs(s4_coords3[:, None, :] - s4_coords3[None, :, :])
    ds4_table = np.minimum(ds4_table, q - ds4_table)  # values in 0..half_q
    max_ds4_table = np.max(ds4_table, axis=-1)  # (q^3, q^3)
    p3 = np.array([q * q, q, 1], dtype=np.int64)

    # Precompute pair mask for T-isolated pairs (pairs whose coords outside T all have cyclic dist <= 1)
    # Only feasible/needed for d <= 6 (for d=7, n=3686: 3686^2 / 2 = 6.79M pairs, still fast in chunked numpy!).
    for T in triples:
        pts_T = pts[:, T]  # (n, 3)
        # 3D marginal counts on Z_q^3
        idx3 = pts_T.astype(np.int64) @ p3
        cnt3 = np.bincount(idx3, minlength=q**3).astype(np.float64)
        p3_nz = cnt3[cnt3 > 0] / n
        h_3d = float(-np.sum(p3_nz * np.log2(p3_nz)))
        kl_3d = 3.0 * math.log2(q) - h_3d
        phi4_kl_3d_list.append(kl_3d)

        # Exact all-pair Delta-s & max_ds from outer product of cnt3!
        # Ordered distinct pairs weight matrix W[a,b] = cnt3[a]*cnt3[b] (minus diagonal cnt3[a] for a==b)
        W = np.outer(cnt3, cnt3).astype(np.int64)
        np.fill_diagonal(W, (cnt3 * (cnt3 - 1)).astype(np.int64))
        # W counts ordered distinct pairs (sum = n*(n-1))
        for b in range(half_q + 1):
            max_ds_all_counts[b] += int(W[max_ds4_table == b].sum()) // 2

        kl_1d_sum = 0.0
        for a in range(4):
            eps = EPS4[a]
            s = (pts_T @ eps) % q
            cnt_s = np.bincount(s, minlength=q).astype(np.float64)
            # 1D DFT of sheet occupancy -> verify Parseval identity against d-dim FFT!
            dft_s = np.fft.fft(cnt_s)
            sheet_p = dft_s.real**2 + dft_s.imag**2
            v_sheet = float(q * np.sum((cnt_s - n / q) ** 2) / (n**2))
            v_from_fourier = float(np.sum(sheet_p[1:]) / (n**2))
            max_parseval_sheet_err = max(max_parseval_sheet_err, abs(v_sheet - v_from_fourier))
            sheet_vars.append(v_sheet)

            ps_nz = cnt_s[cnt_s > 0] / n
            h_1d = float(-np.sum(ps_nz * np.log2(ps_nz)))
            sheet_entropies.append(h_1d)
            kl_1d_sum += (math.log2(q) - h_1d)

            for k in range(1, half_q + 1):
                xi = [0] * d
                for pos, coord_idx in enumerate(T):
                    xi[coord_idx] = int(k * eps[pos]) % q
                p_fft = float(power[tuple(xi)])
                max_parseval_sheet_err = max(
                    max_parseval_sheet_err,
                    abs(p_fft - float(sheet_p[k])) / max(1.0, p_fft),
                )
                k_powers[k].append(p_fft)

            # Exact all-pair Delta-s along diagonal a from cnt_s
            for s1 in range(q):
                c1 = int(cnt_s[s1])
                if c1 == 0:
                    continue
                ds_all_counts[0] += c1 * (c1 - 1) // 2
                for s2 in range(s1 + 1, q):
                    c2 = int(cnt_s[s2])
                    if c2 == 0:
                        continue
                    dist = min(s2 - s1, q - (s2 - s1))
                    ds_all_counts[dist] += c1 * c2

        phi4_kl_1d_sum_list.append(kl_1d_sum)
        if kl_3d > 1e-12:
            phi4_capture_ratio_list.append(kl_1d_sum / kl_3d)

    assert max_parseval_sheet_err < 1e-9, f"Sheet Parseval err={max_parseval_sheet_err}"

    # 3. Exact T-isolated near-partner Delta-s analysis!
    # A pair (x, y) is T-isolated iff dist(x_j, y_j) <= 1 for all j not in T
    # (equivalently: non-edge separation occurs ONLY inside the 3-cube T!).
    if d == 3:
        ds_iso_counts = ds_all_counts.copy()
        max_ds_iso_counts = max_ds_all_counts.copy()
        n_iso_pairs_total = n * (n - 1) // 2
    else:
        # Compute in vectorized chunks of rows of pts; for d=7 (n=3686), check all 35 triples cleanly
        other_coords = [[j for j in range(d) if j not in T] for T in triples]
        s4_per_triple = [((pts[:, T] @ EPS4.T) % q) for T in triples]
        bs = 256
        for i0 in range(0, n, bs):
            i1 = min(n, i0 + bs)
            blk = pts[i0:i1]  # (B, d)
            diff = np.abs(blk[:, None, :] - pts[None, :, :])
            cd = np.minimum(diff, q - diff)  # (B, n, d)
            close = cd <= 1  # (B, n, d)
            # Only upper triangle (global index j > i)
            row_ids = np.arange(i0, i1)[:, None]
            col_ids = np.arange(n)[None, :]
            upper = col_ids > row_ids
            for t_idx, oth in enumerate(other_coords):
                mask = upper & np.all(close[:, :, oth], axis=-1)
                if not np.any(mask):
                    continue
                rr, cc = np.nonzero(mask)
                rr_glob = rr + i0
                n_iso_pairs_total += int(rr.size)
                s_r = s4_per_triple[t_idx][rr_glob]  # (M, 4)
                s_c = s4_per_triple[t_idx][cc]  # (M, 4)
                ds = np.abs(s_r - s_c)
                ds = np.minimum(ds, q - ds)
                for b in range(half_q + 1):
                    ds_iso_counts[b] += int(np.sum(ds == b))
                mds = np.max(ds, axis=-1)
                for b in range(half_q + 1):
                    max_ds_iso_counts[b] += int(np.sum(mds == b))

    # Summarize k-modes
    fourier_4diag = {}
    for k in range(1, half_q + 1):
        arr = np.array(k_powers[k], dtype=np.float64)
        mean_v = float(arr.mean())
        fourier_4diag[f"k={k}"] = {
            "mean_power": mean_v,
            "std_power": float(arr.std()),
            "min_power": float(arr.min()),
            "max_power": float(arr.max()),
            "R_global": mean_v / global_mean_power,
            "R_shell3": (mean_v / w3_mean_power) if w3_mean_power > 1e-12 else None,
            "frac_of_global_norm": mean_v / (n**2),
        }

    # Summarize weight-3 shell ratio by coordinate multiset on C_7
    res.update(
        {
            "n_triples": n_triples,
            "w3_shell_mean_power": w3_mean_power,
            "w3_shell_R_global": w3_mean_power / global_mean_power,
            "parseval_sheet_max_err": float(max_parseval_sheet_err),
            "fourier_4diag": fourier_4diag,
            "sheet_var_mean": float(np.mean(sheet_vars)),
            "sheet_var_std": float(np.std(sheet_vars)),
            "sheet_var_max": float(np.max(sheet_vars)),
            "sheet_entropy_norm_mean": float(np.mean(sheet_entropies) / math.log2(q)),
            "phi4_kl_3d_mean": float(np.mean(phi4_kl_3d_list)),
            "phi4_kl_1d_sum_mean": float(np.mean(phi4_kl_1d_sum_list)),
            "phi4_kl_capture_ratio_mean": (
                float(np.mean(phi4_capture_ratio_list)) if phi4_capture_ratio_list else 0.0
            ),
            "all_pairs_delta_s_frac": (
                ds_all_counts / max(1, int(ds_all_counts.sum()))
            ).tolist(),
            "all_pairs_max_delta_s_frac": (
                max_ds_all_counts / max(1, int(max_ds_all_counts.sum()))
            ).tolist(),
            "isolated_3block_pairs_total": int(n_iso_pairs_total),
            "isolated_3block_pairs_per_triple": float(n_iso_pairs_total / n_triples),
            "iso_pairs_delta_s_frac": (
                ds_iso_counts / max(1, int(ds_iso_counts.sum()))
            ).tolist(),
            "iso_pairs_max_delta_s_frac": (
                max_ds_iso_counts / max(1, int(max_ds_iso_counts.sum()))
            ).tolist(),
            "elapsed_s": round(time.perf_counter() - t0, 4),
        }
    )
    return res


def summarize_ensemble(diags: list[dict[str, Any]], q: int, d: int) -> dict[str, Any]:
    """Aggregate mean/std across an ensemble of null or optimal witnesses."""
    sizes = [r["size"] for r in diags]
    out: dict[str, Any] = {
        "count": len(diags),
        "size_mean": float(np.mean(sizes)),
        "size_std": float(np.std(sizes)),
        "size_min": int(np.min(sizes)),
        "size_max": int(np.max(sizes)),
        "stop_band_energy_frac_mean": float(np.mean([r["stop_band_energy_frac"] for r in diags])),
        "stop_band_energy_frac_std": float(np.std([r["stop_band_energy_frac"] for r in diags])),
    }
    half_q = (q - 1) // 2
    if d == 2:
        out["diag2_fourier"] = {}
        for k in range(1, half_q + 1):
            key = f"k={k}"
            rg = [r["diag2_fourier"][key]["R_global"] for r in diags]
            rs = [r["diag2_fourier"][key]["R_shell2"] for r in diags]
            out["diag2_fourier"][key] = {
                "R_global_mean": float(np.mean(rg)),
                "R_global_std": float(np.std(rg)),
                "R_shell2_mean": float(np.mean(rs)),
                "R_shell2_std": float(np.std(rs)),
            }
        out["diag2_sheet_var_mean"] = float(np.mean([r["diag2_sheet_var_mean"] for r in diags]))
        out["diag2_delta_s_frac_mean"] = np.mean([r["diag2_delta_s_frac"] for r in diags], axis=0).tolist()
        out["diag2_max_delta_s_frac_mean"] = np.mean([r["diag2_max_delta_s_frac"] for r in diags], axis=0).tolist()
        return out

    out["w3_shell_R_global_mean"] = float(np.mean([r["w3_shell_R_global"] for r in diags]))
    out["fourier_4diag"] = {}
    for k in range(1, half_q + 1):
        key = f"k={k}"
        rg = [r["fourier_4diag"][key]["R_global"] for r in diags]
        rs = [r["fourier_4diag"][key]["R_shell3"] for r in diags if r["fourier_4diag"][key]["R_shell3"] is not None]
        out["fourier_4diag"][key] = {
            "R_global_mean": float(np.mean(rg)),
            "R_global_std": float(np.std(rg)),
            "R_shell3_mean": float(np.mean(rs)) if rs else None,
            "R_shell3_std": float(np.std(rs)) if rs else None,
        }
    out["sheet_var_mean"] = float(np.mean([r["sheet_var_mean"] for r in diags]))
    out["sheet_var_std"] = float(np.std([r["sheet_var_mean"] for r in diags]))
    out["phi4_kl_capture_ratio_mean"] = float(np.mean([r["phi4_kl_capture_ratio_mean"] for r in diags]))
    out["phi4_kl_capture_ratio_std"] = float(np.std([r["phi4_kl_capture_ratio_mean"] for r in diags]))
    out["all_pairs_delta_s_frac_mean"] = np.mean([r["all_pairs_delta_s_frac"] for r in diags], axis=0).tolist()
    out["all_pairs_max_delta_s_frac_mean"] = np.mean([r["all_pairs_max_delta_s_frac"] for r in diags], axis=0).tolist()
    out["iso_pairs_delta_s_frac_mean"] = np.mean([r["iso_pairs_delta_s_frac"] for r in diags], axis=0).tolist()
    out["iso_pairs_max_delta_s_frac_mean"] = np.mean([r["iso_pairs_max_delta_s_frac"] for r in diags], axis=0).tolist()
    return out


def main() -> None:
    t_start = time.perf_counter()
    results: dict[str, Any] = {"gate_g1_c5": {}, "target_c7": {}, "null_ensembles": {}}

    print("=== [1/4] Gate G1: C_5^{2, 3, 4} Champions & Nulls ===", flush=True)
    c5_i5 = np.array([[t, (2 * t) % 5] for t in range(5)], dtype=np.int16)
    results["gate_g1_c5"]["C5_d2_I5"] = compute_full_diagnostics(c5_i5, 5, "C5_d2_I5")

    # C_5^3: sample 10 distinct exact optimal I_10 via CP-SAT
    c5_i10_list = []
    forb: list[set[int]] = []
    p5_3 = np.array([25, 5, 1], dtype=np.int64)
    for s in range(10):
        pts = solve_exact_mis_cpsat(5, 3, target_size=10, seed=100 + s, forbidden_sets=forb)
        forb.append(set((pts.astype(np.int64) @ p5_3).tolist()))
        c5_i10_list.append(compute_full_diagnostics(pts, 5, f"C5_d3_I10_s{s}"))
    results["gate_g1_c5"]["C5_d3_I10_first"] = c5_i10_list[0]
    results["gate_g1_c5"]["C5_d3_I10_opt_ensemble10"] = summarize_ensemble(c5_i10_list, 5, 3)

    # C_5^4: exact I_25 = I_5 x I_5
    c5_i25 = np.array(
        [[a[0], a[1], b[0], b[1]] for a in c5_i5 for b in c5_i5], dtype=np.int16
    )
    results["gate_g1_c5"]["C5_d4_I25"] = compute_full_diagnostics(c5_i25, 5, "C5_d4_I25")

    # C_5 null ensembles
    results["null_ensembles"]["C5_d2_greedy50"] = summarize_ensemble(
        [compute_full_diagnostics(random_greedy_mis(5, 2, 1000 + s), 5, f"c5d2_g{s}") for s in range(50)],
        5, 2,
    )
    results["null_ensembles"]["C5_d3_greedy50"] = summarize_ensemble(
        [compute_full_diagnostics(random_greedy_mis(5, 3, 2000 + s), 5, f"c5d3_g{s}") for s in range(50)],
        5, 3,
    )
    results["null_ensembles"]["C5_d4_greedy30"] = summarize_ensemble(
        [compute_full_diagnostics(random_greedy_mis(5, 4, 3000 + s), 5, f"c5d4_g{s}") for s in range(30)],
        5, 4,
    )
    results["null_ensembles"]["C5_d4_localsearch10"] = summarize_ensemble(
        [compute_full_diagnostics(high_density_local_search_mis(5, 4, 3500 + s, steps=3000), 5, f"c5d4_ls{s}") for s in range(10)],
        5, 4,
    )

    print("=== [2/4] Target C_7^{3..7} Archived Champions ===", flush=True)
    # d=3: Lean witness33 + 10 distinct optimal I_33 via CP-SAT
    results["target_c7"]["C7_d3_I33_lean"] = compute_full_diagnostics(LEAN_I33, 7, "C7_d3_I33_lean")
    c7_i33_list = []
    p7_3 = np.array([49, 7, 1], dtype=np.int64)
    forb7 = [set((LEAN_I33.astype(np.int64) @ p7_3).tolist())]
    for s in range(10):
        pts = solve_exact_mis_cpsat(7, 3, target_size=33, seed=400 + s, forbidden_sets=forb7)
        forb7.append(set((pts.astype(np.int64) @ p7_3).tolist()))
        c7_i33_list.append(compute_full_diagnostics(pts, 7, f"C7_d3_I33_cpsat{s}"))
    results["target_c7"]["C7_d3_I33_opt_ensemble10"] = summarize_ensemble(c7_i33_list, 7, 3)

    # d=4: euler_d4_108.json
    d4_108 = np.array(
        json.loads(
            pathlib.Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json").read_text()
        )["vertices"],
        dtype=np.int16,
    )
    results["target_c7"]["C7_d4_108"] = compute_full_diagnostics(d4_108, 7, "C7_d4_108")

    # d=5: linear B_343, I_tandon (367), X_tandon (367)
    b343 = build_c7_d5_linear_b343()
    results["target_c7"]["C7_d5_B343_linear"] = compute_full_diagnostics(b343, 7, "C7_d5_B343_linear")

    b5_raw = json.loads(
        pathlib.Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage5/track1b_q3/baseR5_data.json").read_text()
    )
    for key in ["I_tandon", "X_tandon"]:
        vals = b5_raw[key]
        pts = np.array([[(v // (7**j)) % 7 for j in range(5)] for v in vals], dtype=np.int16)
        results["target_c7"][f"C7_d5_{key}_367"] = compute_full_diagnostics(pts, 7, f"C7_d5_{key}_367")

    # d=6: ref_exact_d6_N1109.npz (2*X) and d6_chiral_1118_champion.json
    npz6 = np.load("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/ref_exact_d6_N1109.npz")
    d6_1109 = np.rint(2.0 * npz6["X"]).astype(np.int16)
    results["target_c7"]["C7_d6_1109"] = compute_full_diagnostics(d6_1109, 7, "C7_d6_1109")

    d6_1118 = np.array(
        json.loads(
            pathlib.Path("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json").read_text()
        )["vertices"],
        dtype=np.int16,
    )
    results["target_c7"]["C7_d6_1118"] = compute_full_diagnostics(d6_1118, 7, "C7_d6_1118")

    # d=7: seed_d7_3686.txt
    d7_lines = pathlib.Path("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt").read_text().splitlines()
    d7_3686 = np.array([[int(x) for x in ln.split()] for ln in d7_lines if ln.strip()], dtype=np.int16)
    results["target_c7"]["C7_d7_3686"] = compute_full_diagnostics(d7_3686, 7, "C7_d7_3686")

    print("=== [3/4] C_7 Random-MIS & High-Density / Size-Matched Null Ensembles ===", flush=True)
    # d=3: greedy50 + exact size-31 & size-32 random MIS via CP-SAT!
    results["null_ensembles"]["C7_d3_greedy50"] = summarize_ensemble(
        [compute_full_diagnostics(random_greedy_mis(7, 3, 4000 + s), 7, f"c7d3_g{s}") for s in range(50)],
        7, 3,
    )
    results["null_ensembles"]["C7_d3_exact_size31_n10"] = summarize_ensemble(
        [compute_full_diagnostics(solve_exact_mis_cpsat(7, 3, target_size=31, seed=4100 + s), 7, f"c7d3_s31_{s}") for s in range(10)],
        7, 3,
    )
    results["null_ensembles"]["C7_d3_exact_size32_n10"] = summarize_ensemble(
        [compute_full_diagnostics(solve_exact_mis_cpsat(7, 3, target_size=32, seed=4200 + s), 7, f"c7d3_s32_{s}") for s in range(10)],
        7, 3,
    )

    # d=4: greedy20 + high-density local-search10
    results["null_ensembles"]["C7_d4_greedy20"] = summarize_ensemble(
        [compute_full_diagnostics(random_greedy_mis(7, 4, 5000 + s), 7, f"c7d4_g{s}") for s in range(20)],
        7, 4,
    )
    results["null_ensembles"]["C7_d4_localsearch10"] = summarize_ensemble(
        [compute_full_diagnostics(high_density_local_search_mis(7, 4, 5500 + s, steps=5000), 7, f"c7d4_ls{s}") for s in range(10)],
        7, 4,
    )

    # d=5: greedy10 + high-density local-search5
    results["null_ensembles"]["C7_d5_greedy10"] = summarize_ensemble(
        [compute_full_diagnostics(random_greedy_mis(7, 5, 6000 + s), 7, f"c7d5_g{s}") for s in range(10)],
        7, 5,
    )
    results["null_ensembles"]["C7_d5_localsearch5"] = summarize_ensemble(
        [compute_full_diagnostics(high_density_local_search_mis(7, 5, 6500 + s, steps=6000), 7, f"c7d5_ls{s}") for s in range(5)],
        7, 5,
    )

    # d=6: greedy5
    results["null_ensembles"]["C7_d6_greedy5"] = summarize_ensemble(
        [compute_full_diagnostics(random_greedy_mis(7, 6, 7000 + s), 7, f"c7d6_g{s}") for s in range(5)],
        7, 6,
    )

    # d=7: greedy3 (fast enough: ~2-3s each)
    results["null_ensembles"]["C7_d7_greedy3"] = summarize_ensemble(
        [compute_full_diagnostics(random_greedy_mis(7, 7, 8000 + s), 7, f"c7d7_g{s}") for s in range(3)],
        7, 7,
    )

    results["total_elapsed_s"] = round(time.perf_counter() - t_start, 3)
    OUT_JSON.write_text(json.dumps(results, indent=2))
    print(f"=== [4/4] Done in {results['total_elapsed_s']}s -> {OUT_JSON} ===")

    # Print crisp summary table to stdout
    print("\n--- SUMMARY: C_5 (Gate G1) ---")
    r = results["gate_g1_c5"]["C5_d2_I5"]
    g = results["null_ensembles"]["C5_d2_greedy50"]
    print(
        f"C5^2 I_5 (N=5): stop_frac={r['stop_band_energy_frac']:.4f} | "
        f"R_glob(k=1,2)=({r['diag2_fourier']['k=1']['R_global']:.4f}, {r['diag2_fourier']['k=2']['R_global']:.4f}) | "
        f"ds={np.round(r['diag2_delta_s_frac'],3)} max_ds={np.round(r['diag2_max_delta_s_frac'],3)}"
    )
    print(
        f"C5^2 greedy50 (N={g['size_mean']:.2f}): stop_frac={g['stop_band_energy_frac_mean']:.4f} | "
        f"R_glob(k=1,2)=({g['diag2_fourier']['k=1']['R_global_mean']:.4f}, {g['diag2_fourier']['k=2']['R_global_mean']:.4f})"
    )
    for label, obj, is_ens in [
        ("C5^3 I_10 (opt10)", results["gate_g1_c5"]["C5_d3_I10_opt_ensemble10"], True),
        ("C5^3 greedy50", results["null_ensembles"]["C5_d3_greedy50"], True),
        ("C5^4 I_25", results["gate_g1_c5"]["C5_d4_I25"], False),
        ("C5^4 greedy30", results["null_ensembles"]["C5_d4_greedy30"], True),
        ("C5^4 ls10", results["null_ensembles"]["C5_d4_localsearch10"], True),
    ]:
        if is_ens:
            sz = f"{obj['size_mean']:.1f}"
            sf = obj["stop_band_energy_frac_mean"]
            r1 = obj["fourier_4diag"]["k=1"]["R_global_mean"]
            r2 = obj["fourier_4diag"]["k=2"]["R_global_mean"]
            s1 = obj["fourier_4diag"]["k=1"]["R_shell3_mean"]
            s2 = obj["fourier_4diag"]["k=2"]["R_shell3_mean"]
            iso_ds = np.round(obj["iso_pairs_delta_s_frac_mean"], 3)
            iso_mds = np.round(obj["iso_pairs_max_delta_s_frac_mean"], 3)
        else:
            sz = f"{obj['size']}"
            sf = obj["stop_band_energy_frac"]
            r1 = obj["fourier_4diag"]["k=1"]["R_global"]
            r2 = obj["fourier_4diag"]["k=2"]["R_global"]
            s1 = obj["fourier_4diag"]["k=1"]["R_shell3"]
            s2 = obj["fourier_4diag"]["k=2"]["R_shell3"]
            iso_ds = np.round(obj["iso_pairs_delta_s_frac"], 3)
            iso_mds = np.round(obj["iso_pairs_max_delta_s_frac"], 3)
        s1_s = f"{s1:.3f}" if s1 is not None else "  n/a"
        s2_s = f"{s2:.3f}" if s2 is not None else "  n/a"
        print(
            f"{label:20s} N={sz:6s} stop={sf:.4f} | R_glob(1,2)=({r1:.3f},{r2:.3f}) "
            f"R_sh3=({s1_s},{s2_s}) | iso_ds={iso_ds} iso_mds={iso_mds}"
        )

    print("\n--- SUMMARY: C_7 Champions vs Nulls ---")
    rows_c7 = [
        ("C7^3 I33_lean", results["target_c7"]["C7_d3_I33_lean"], False),
        ("C7^3 I33_opt10", results["target_c7"]["C7_d3_I33_opt_ensemble10"], True),
        ("C7^3 size32_n10", results["null_ensembles"]["C7_d3_exact_size32_n10"], True),
        ("C7^3 size31_n10", results["null_ensembles"]["C7_d3_exact_size31_n10"], True),
        ("C7^3 greedy50", results["null_ensembles"]["C7_d3_greedy50"], True),
        ("C7^4 108", results["target_c7"]["C7_d4_108"], False),
        ("C7^4 ls10", results["null_ensembles"]["C7_d4_localsearch10"], True),
        ("C7^4 greedy20", results["null_ensembles"]["C7_d4_greedy20"], True),
        ("C7^5 I_tandon_367", results["target_c7"]["C7_d5_I_tandon_367"], False),
        ("C7^5 X_tandon_367", results["target_c7"]["C7_d5_X_tandon_367"], False),
        ("C7^5 B343_linear", results["target_c7"]["C7_d5_B343_linear"], False),
        ("C7^5 ls5", results["null_ensembles"]["C7_d5_localsearch5"], True),
        ("C7^5 greedy10", results["null_ensembles"]["C7_d5_greedy10"], True),
        ("C7^6 1118", results["target_c7"]["C7_d6_1118"], False),
        ("C7^6 1109", results["target_c7"]["C7_d6_1109"], False),
        ("C7^6 greedy5", results["null_ensembles"]["C7_d6_greedy5"], True),
        ("C7^7 3686", results["target_c7"]["C7_d7_3686"], False),
        ("C7^7 greedy3", results["null_ensembles"]["C7_d7_greedy3"], True),
    ]
    for label, obj, is_ens in rows_c7:
        if is_ens:
            sz = f"{obj['size_mean']:.1f}"
            sf = obj["stop_band_energy_frac_mean"]
            rg = [obj["fourier_4diag"][f"k={k}"]["R_global_mean"] for k in (1, 2, 3)]
            rs = [obj["fourier_4diag"][f"k={k}"]["R_shell3_mean"] for k in (1, 2, 3)]
            iso_ds = np.round(obj["iso_pairs_delta_s_frac_mean"], 3)
            iso_mds = np.round(obj["iso_pairs_max_delta_s_frac_mean"], 3)
            eta = obj["phi4_kl_capture_ratio_mean"]
        else:
            sz = f"{obj['size']}"
            sf = obj["stop_band_energy_frac"]
            rg = [obj["fourier_4diag"][f"k={k}"]["R_global"] for k in (1, 2, 3)]
            rs = [obj["fourier_4diag"][f"k={k}"]["R_shell3"] for k in (1, 2, 3)]
            iso_ds = np.round(obj["iso_pairs_delta_s_frac"], 3)
            iso_mds = np.round(obj["iso_pairs_max_delta_s_frac"], 3)
            eta = obj["phi4_kl_capture_ratio_mean"]
        rs_str = ",".join(f"{v:.3f}" if v is not None else "  n/a" for v in rs)
        print(
            f"{label:18s} N={sz:6s} stop={sf:.4f} | "
            f"R_glob(1,2,3)=({rg[0]:.3f},{rg[1]:.3f},{rg[2]:.3f}) "
            f"R_sh3=({rs_str}) | "
            f"eta4={eta:.3f} | iso_ds={iso_ds} iso_mds={iso_mds}"
        )


if __name__ == "__main__":
    main()
