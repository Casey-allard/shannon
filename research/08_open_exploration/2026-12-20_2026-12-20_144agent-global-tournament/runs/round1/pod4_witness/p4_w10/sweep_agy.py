#!/usr/bin/env python3
"""d=6,7 non-standard algebraic / cyclic / multi-coset / quadratic-shift /
piecewise-linear generator sweep on Z_7^6 and Z_7^7.

Avoids exhausted 1-coset 3I+S banded Toeplitz sweeps (see
research/08_open_exploration/2026-12-18_bragg6-f1f3-dual and
research/08_open_exploration/2026-12-19_f-entropy-dual-and-bragg7-5d).

All independence checks use exact integer separable 3^d box sums over Z_7^d.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[7]
OUT_DIR = Path(__file__).resolve().parent
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

# Precomputed {-1, 0, 1}^d offset tuples for fast point-level updates
_OFFSETS_CACHE: dict[int, np.ndarray] = {}


def get_offsets(d: int) -> np.ndarray:
    if d not in _OFFSETS_CACHE:
        _OFFSETS_CACHE[d] = np.array(
            list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int16
        )
    return _OFFSETS_CACHE[d]


def points_to_grid(pts: np.ndarray, d: int) -> np.ndarray:
    grid = np.zeros((7,) * d, dtype=np.bool_)
    if len(pts) > 0:
        arr = np.asarray(pts, dtype=np.int64) % 7
        grid[tuple(arr.T)] = True
    return grid


def grid_to_points(grid: np.ndarray) -> np.ndarray:
    coords = np.argwhere(grid)
    return coords.astype(np.int8)


def closed_nbr_count(grid: np.ndarray) -> np.ndarray:
    """Exact integer |N[x] cap I| for all x in Z_7^d via d separable shifts."""
    c = grid.astype(np.int32, copy=True)
    for axis in range(c.ndim):
        c = c + np.roll(c, 1, axis=axis) + np.roll(c, -1, axis=axis)
    return c


def verify_independent_exact(grid: np.ndarray) -> tuple[bool, int, int]:
    """Return (is_independent, size, max_closed_nbr_on_I)."""
    sz = int(grid.sum())
    if sz == 0:
        return True, 0, 0
    c = closed_nbr_count(grid)
    mx = int(c[grid].max())
    return (mx == 1), sz, mx


def add_point_to_counts(c: np.ndarray, pt: tuple[int, ...], d: int) -> None:
    """Increment closed neighborhood N[pt] in Z_7^d."""
    slices = tuple(np.array([(p - 1) % 7, p, (p + 1) % 7], dtype=np.int64) for p in pt)
    c[np.ix_(*slices)] += 1


def add_point_to_counts_bool(blocked: np.ndarray, pt: tuple[int, ...]) -> None:
    d = len(pt)
    if all(1 <= p <= 5 for p in pt):
        sl = tuple(slice(p - 1, p + 2) for p in pt)
        blocked[sl] = True
    else:
        slices = tuple(((p - 1) % 7, p, (p + 1) % 7) for p in pt)
        blocked[np.ix_(*slices)] = True


def greedy_prune_and_complete(
    cand_mask: np.ndarray,
    d: int,
    complete: bool = True,
    max_complete_add: int | None = None,
    rng: np.random.Generator | None = None,
    cap_candidates: int = 12000,
) -> tuple[np.ndarray, int, int]:
    """Extract a large exact independent set from cand_mask, then greedily complete.

    1. Keep all immediately conflict-free vertices in cand_mask (c == 1).
    2. For remaining conflicting candidates, use min-remaining-conflict-degree greedy
       via fast pairwise mod-7 Linf adjacency on the residual set.
    3. Optionally greedily fill uncovered holes (c == 0) in all of Z_7^d.

    Returns (final_grid, core_size_from_cand, added_by_completion).
    """
    n_cand = int(cand_mask.sum())
    if n_cand == 0:
        return np.zeros((7,) * d, dtype=np.bool_), 0, 0
    if n_cand > cap_candidates:
        # Subsample or reject overly dense candidate sets cleanly
        return np.zeros((7,) * d, dtype=np.bool_), 0, 0

    c_cand = closed_nbr_count(cand_mask)
    core_mask = cand_mask & (c_cand == 1)
    core_grid = core_mask.copy()

    # Remaining conflicting candidates that do not touch already-accepted core
    if core_mask.any():
        c_core = closed_nbr_count(core_mask)
        rem_mask = cand_mask & (~core_mask) & (c_core == 0)
    else:
        rem_mask = cand_mask.copy()

    rem_pts = np.argwhere(rem_mask).astype(np.int8)
    n_rem = len(rem_pts)
    if n_rem > 0:
        if n_rem <= 4500:
            # Exact sparse adjacency list via fast chunked numpy broadcasting
            alive = np.ones(n_rem, dtype=np.bool_)
            # Build conflict degree against alive vertices
            adj: list[np.ndarray] = []
            deg = np.zeros(n_rem, dtype=np.int32)
            # Chunk to keep peak memory tiny
            chunk = 512
            for i0 in range(0, n_rem, chunk):
                i1 = min(i0 + chunk, n_rem)
                diff = np.abs(
                    rem_pts[i0:i1, None, :].astype(np.int16)
                    - rem_pts[None, :, :].astype(np.int16)
                )
                diff = np.minimum(diff, 7 - diff)
                mat = np.all(diff <= 1, axis=2)
                for loc in range(i1 - i0):
                    idx = i0 + loc
                    mat[loc, idx] = False
                    nbrs = np.flatnonzero(mat[loc])
                    adj.append(nbrs.astype(np.int32))
                    deg[idx] = len(nbrs)
            # Min-degree greedy selection
            order_tie = (
                rng.random(n_rem) if rng is not None else np.arange(n_rem, dtype=np.float64)
            )
            BIG = 1_000_000_000
            score = deg.astype(np.int64)
            selected_pts = []
            while True:
                min_deg = int(score.min())
                if min_deg >= BIG:
                    break
                # Tie-break among minimum degree
                tied = np.flatnonzero(score == min_deg)
                pick = int(tied[np.argmin(order_tie[tied])]) if len(tied) > 1 else int(tied[0])
                selected_pts.append(rem_pts[pick])
                alive[pick] = False
                score[pick] = BIG
                nbrs = adj[pick]
                alive_nbrs = nbrs[alive[nbrs]]
                # Kill neighbors of pick and decrement degree of their alive neighbors
                for nb in alive_nbrs:
                    alive[nb] = False
                    score[nb] = BIG
                    nb2 = adj[nb]
                    anb2 = nb2[alive[nb2]]
                    score[anb2] -= 1
            if selected_pts:
                sel = np.array(selected_pts, dtype=np.int64)
                core_grid[tuple(sel.T)] = True
        else:
            # Too many conflicting vertices: fast sequential scan in random/lex order
            blocked = closed_nbr_count(core_grid) > 0
            perm = rng.permutation(n_rem) if rng is not None else np.arange(n_rem)
            for idx in perm:
                pt = (int(rem_pts[idx, 0]),) + tuple(int(v) for v in rem_pts[idx, 1:])
                if not blocked[pt]:
                    core_grid[pt] = True
                    add_point_to_counts_bool(blocked, pt)

    core_sz = int(core_grid.sum())
    added = 0
    if complete:
        blocked = closed_nbr_count(core_grid) > 0
        # Work in batches of free coordinates only when holes exist
        free_coords = np.argwhere(~blocked)
        n_free = len(free_coords)
        if n_free > 0:
            if n_free <= 50000:
                if rng is not None:
                    free_coords = free_coords[rng.permutation(n_free)]
                limit = n_free if max_complete_add is None else min(n_free, max_complete_add)
                for i in range(limit):
                    pt = tuple(free_coords[i].tolist())
                    if not blocked[pt]:
                        core_grid[pt] = True
                        add_point_to_counts_bool(blocked, pt)
                        added += 1
            else:
                # Sparse/empty core: sample in rounds until saturated
                flat_b = blocked.ravel()
                pow7 = (7 ** np.arange(d - 1, -1, -1, dtype=np.int64))
                while True:
                    free_flat = np.flatnonzero(~flat_b)
                    nf = len(free_flat)
                    if nf == 0:
                        break
                    if nf > 40000 and rng is not None:
                        sample = free_flat[rng.choice(nf, size=min(nf, 5000), replace=False)]
                    else:
                        sample = free_flat[rng.permutation(nf)] if rng is not None else free_flat
                    for fi in sample:
                        if not flat_b[fi]:
                            tmp = int(fi)
                            pt_l = [0] * d
                            for j in range(d - 1, -1, -1):
                                pt_l[j] = tmp % 7
                                tmp //= 7
                            pt = tuple(pt_l)
                            core_grid[pt] = True
                            add_point_to_counts_bool(blocked, pt)
                            added += 1
                    if max_complete_add is not None and added >= max_complete_add:
                        break
    return core_grid, core_sz, added


def fast_greedy_from_points(pts: np.ndarray, d: int, rng: np.random.Generator | None = None) -> int:
    """Fast exact lower bound on max independent subset size of a point array."""
    if len(pts) == 0:
        return 0
    grid = points_to_grid(pts, d)
    c = closed_nbr_count(grid)
    core = int((grid & (c == 1)).sum())
    rem_mask = grid & (c >= 2)
    if core > 0:
        rem_mask &= closed_nbr_count(grid & (c == 1)) == 0
    rem_pts = np.argwhere(rem_mask).astype(np.int8)
    n_rem = len(rem_pts)
    if n_rem == 0:
        return core
    blocked = closed_nbr_count(grid & (c == 1)) > 0
    order = rng.permutation(n_rem) if rng is not None else np.arange(n_rem)
    extra = 0
    for idx in order:
        pt = tuple(int(v) for v in rem_pts[idx])
        if not blocked[pt]:
            add_point_to_counts_bool(blocked, pt)
            extra += 1
    return core + extra


def compute_diagnostics(grid: np.ndarray, name: str, family: str) -> dict[str, Any]:
    """Exact verification + Fourier/homogeneity/decoupling diagnostics."""
    d = grid.ndim
    N = 7**d
    ok, M, mx_nbr = verify_independent_exact(grid)
    assert ok, f"Independent set check failed for {name}: max_nbr={mx_nbr}"
    c = closed_nbr_count(grid)
    n_holes = int((c == 0).sum())
    pts = grid_to_points(grid)

    # Coordinate marginals & homogeneity
    marg_tvs = []
    slice_cvs = []
    for j in range(d):
        cnts = np.bincount(pts[:, j], minlength=7).astype(np.float64)
        tv = 0.5 * float(np.abs(cnts / M - 1.0 / 7.0).sum())
        cv = float(cnts.std() / cnts.mean())
        marg_tvs.append(round(tv, 5))
        slice_cvs.append(round(cv, 5))

    # Full exact FFT
    F = np.fft.fftn(grid.astype(np.float64))
    P = (F.real * F.real + F.imag * F.imag)
    total_ac = float(P.sum() - P.flat[0])

    # Precompute |k_j| in {0,1,2,3} along each axis
    b_count = np.zeros((7,) * d, dtype=np.int8)
    nz_count = np.zeros((7,) * d, dtype=np.int8)
    for axis in range(d):
        sh = [1] * d
        sh[axis] = 7
        vals = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.int8).reshape(sh)
        b_count += (vals == 3).astype(np.int8)
        nz_count += (vals > 0).astype(np.int8)

    # B_0 = {k != 0 : all |k_j| <= 2} = (b_count == 0) & (nz_count > 0)
    b0_mask = (b_count == 0) & (nz_count > 0)
    b0_frac = float(P[b0_mask].sum() / total_ac) if total_ac > 0 else 0.0
    b_hist = {}
    for b in range(d + 1):
        mask = (b_count == b) & (nz_count > 0)
        b_hist[str(b)] = round(float(P[mask].sum() / total_ac), 5) if total_ac > 0 else 0.0

    # Block decoupling: fraction of AC energy with at least 2 zero coordinates vs all-nonzero,
    # and fraction supported strictly on first (d-1) or first (d-2) coords
    full_support_frac = float(P[nz_count == d].sum() / total_ac) if total_ac > 0 else 0.0
    # Best single-coordinate zero slice (indicates 1-coord factorization like 5+1)
    best_single_zero = 0.0
    for axis in range(d):
        sl = [slice(None)] * d
        sl[axis] = 0
        sub = float(P[tuple(sl)].sum() - P.flat[0]) / total_ac
        if sub > best_single_zero:
            best_single_zero = sub

    # Top AC modes
    P_ac = P.copy()
    P_ac.flat[0] = -1.0
    top_idx = np.argpartition(P_ac.ravel(), -10)[-10:]
    top_idx = top_idx[np.argsort(P_ac.ravel()[top_idx])[::-1]]
    top_modes = []
    for k in top_idx[:6]:
        unr = np.unravel_index(int(k), (7,) * d)
        freq = [int(x) if x <= 3 else int(x) - 7 for x in unr]
        top_modes.append({
            "freq": freq,
            "xhat_sq_norm": round(float(P_ac.ravel()[k]) / (M * M), 5),
        })
    max_xhat_abs = math.sqrt(float(P_ac.max())) / M

    # Exact additive energy E_add / M^3 via FFT
    e_add = float((P * P).sum()) / N
    e_add_ratio = e_add / (M ** 3)
    # Random baseline of same density has E_add / M^3 approx 1/M + ... -> M*E_add/M^3 vs 7^d/M
    # Exact random expectation: (M*(M-1)*2 + M) / M^3 + (M*(M-1)^2) / (N*M^3) * ...
    # Actually compare against exact E_add / (M^4 / 7^d) = sum |xhat|^4 / M^4 (DC gives 1)
    e_add_over_rand = float(e_add / (M ** 4 / N))

    # Max nonzero translation overlap (autocorrelation) -> detects hidden periodicity / coset structure
    autocorr = np.rint(np.fft.ifftn(P).real).astype(np.int64)
    autocorr.flat[0] = -1
    max_shift_ov = int(autocorr.max())
    n_periods = int((autocorr == M).sum()) + 1  # translation stabilizer size

    # Linear rank over F_7 (shifted to contain 0)
    pts0 = (pts.astype(np.int64) - pts[0].astype(np.int64)) % 7
    f7_rank = _gf7_rank(pts0)

    # First-order decoupling diagnostic: fraction of AC energy in last-2 coords only vs first-(d-2) only
    if d >= 6:
        sl_f = [slice(None)] * (d - 2) + [0, 0]
        sl_l = [0] * (d - 2) + [slice(None), slice(None)]
        blk_d2 = float((P[tuple(sl_f)].sum() + P[tuple(sl_l)].sum() - 2.0 * P.flat[0]) / total_ac)
        sl_f1 = [slice(None)] * (d - 1) + [0]
        sl_l1 = [0] * (d - 1) + [slice(None)]
        blk_d1 = float((P[tuple(sl_f1)].sum() + P[tuple(sl_l1)].sum() - 2.0 * P.flat[0]) / total_ac)
    else:
        blk_d1 = 0.0
        blk_d2 = 0.0

    return {
        "name": name,
        "family": family,
        "d": d,
        "M": M,
        "density": round(M / N, 7),
        "M_pow_1_over_d": round(M ** (1.0 / d), 6),
        "ratio_to_vartheta": round((M ** (1.0 / d)) / VARTHETA_C7, 6),
        "ratio_to_3_over_7_d": round(M / ((3.0) ** d), 5),
        "exact_independent": ok,
        "is_maximal": (n_holes == 0),
        "num_holes": n_holes,
        "translation_stabilizer": n_periods,
        "max_shift_overlap_frac": round(max_shift_ov / M, 5),
        "f7_affine_rank": f7_rank,
        "max_marg_tv": round(max(marg_tvs), 5),
        "mean_marg_tv": round(float(np.mean(marg_tvs)), 5),
        "marg_tvs": marg_tvs,
        "slice_cvs": slice_cvs,
        "max_xhat_abs": round(max_xhat_abs, 5),
        "b0_mass_frac": round(b0_frac, 5),
        "b1_mass_frac": b_hist.get("1", 0.0),
        "b_hist": b_hist,
        "full_support_ac_frac": round(full_support_frac, 5),
        "best_single_zero_ac_frac": round(best_single_zero, 5),
        "block_split_d1_1_ac_frac": round(blk_d1, 5),
        "block_split_d2_2_ac_frac": round(blk_d2, 5),
        "e_add_over_M3": round(e_add_ratio, 6),
        "e_add_over_M4_div_N": round(e_add_over_rand, 4),
        "top_modes": top_modes,
    }


def _gf7_rank(mat: np.ndarray) -> int:
    A = (mat.copy() % 7).astype(np.int64)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), 5, 7)  # Fermat inverse mod 7
        A[r] = (A[r] * inv) % 7
        nz = np.flatnonzero(A[:, c] != 0)
        nz = nz[nz != r]
        if len(nz) > 0:
            factors = A[nz, c:c + 1]
            A[nz] = (A[nz] - factors * A[r:r + 1]) % 7
        r += 1
        if r == n:
            break
    return r


def load_staged_records() -> dict[str, np.ndarray]:
    def load_txt(rel: str, d: int) -> np.ndarray:
        pts = [list(map(int, line.split())) for line in (REPO_ROOT / rel).read_text().splitlines() if line.strip()]
        return points_to_grid(np.array(pts, dtype=np.int8), d)

    def load_json_code(rel: str, d: int) -> np.ndarray:
        data = json.loads((REPO_ROOT / rel).read_text())
        verts = data["vertices"]
        if isinstance(verts[0], int):
            pts = np.array([[(v // (7**j)) % 7 for j in range(d)] for v in verts], dtype=np.int8)
        else:
            pts = np.array(verts, dtype=np.int8)
        return points_to_grid(pts, d)

    return {
        "d4_108": load_json_code("research/02_discovery_stages/stage22/cycle1/witness_REPAIRED_d4_108_from107_108v.json", 4),
        "d5_367": load_json_code("research/02_discovery_stages/stage22/cycle1/witness_W55555_M367v.json", 5),
        "d6_1109": load_txt("research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt", 6),
        "d7_3670": load_txt("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_func_from3670.txt", 7),
        "d7_3686": load_txt("research/02_discovery_stages/stage22/cycle2/witness_wa_c2_d7_from3686.txt", 7),
    }


def make_coords_grid(d: int) -> np.ndarray:
    """Array of shape (7^d, d) containing all points of Z_7^d."""
    idx = np.arange(7**d, dtype=np.int64)
    coords = np.empty((7**d, d), dtype=np.int8)
    for j in range(d - 1, -1, -1):
        coords[:, j] = idx % 7
        idx //= 7
    return coords


def check_f7_subspace_indep(basis: np.ndarray) -> bool:
    """Exact check whether span_{F_7}(basis) has zero nonzero vectors in {-1,0,1}^d."""
    k, d = basis.shape
    coeffs = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int64)
    coeffs = coeffs[1:]  # skip 0
    vecs = (coeffs @ basis.astype(np.int64)) % 7
    # min(v, 7-v) <= 1 iff v in {0,1,6}
    bad = np.all((vecs <= 1) | (vecs == 6), axis=1)
    return not bool(bad.any())


# ==============================================================================
# FAMILY 1: F_7-linear subcode multi-coset packings (dim V = 1, 2, 3, 4)
# ==============================================================================
def _exact_int_det(B: np.ndarray) -> int:
    """Exact bigint determinant via Bareiss fraction-free elimination."""
    d = B.shape[0]
    M = [[int(B[i, j]) for j in range(d)] for i in range(d)]
    sign = 1
    prev_piv = 1
    for k in range(d):
        if M[k][k] == 0:
            swap = -1
            for r in range(k + 1, d):
                if M[r][k] != 0:
                    swap = r
                    break
            if swap < 0:
                return 0
            M[k], M[swap] = M[swap], M[k]
            sign = -sign
        piv = M[k][k]
        for i in range(k + 1, d):
            for j in range(k + 1, d):
                M[i][j] = (M[i][j] * piv - M[i][k] * M[k][j]) // prev_piv
            M[i][k] = 0
        prev_piv = piv
    return sign * M[d - 1][d - 1]


def _xgcd(a: int, b: int) -> tuple[int, int, int]:
    """Return (g, s, t) with g = gcd(a, b) >= 0 and s*a + t*b = g."""
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        return -old_r, -old_s, -old_t
    return old_r, old_s, old_t


def column_hnf_det(B: np.ndarray, max_det: int | None = None) -> np.ndarray | None:
    """Compute exact column Hermite Normal Form H of integer matrix B (lower-triangular)
    via exact modular Domich-Kannan-Trotter row-HNF modulo D = |det(B)|.
    Every intermediate entry stays strictly in [0, D - 1] (zero coefficient blowup).
    Returns H with H[j,j] > 0 and prod H[j,j] == |det(B)|, or None if singular / > max_det.
    """
    d = B.shape[0]
    D = abs(_exact_int_det(B))
    if D == 0 or (max_det is not None and D > max_det):
        return None
    # Work on A = B.T mod D with extra D*I_d rows implicitly via mod D reduction.
    A = [[int(B[j, i]) % D for j in range(d)] for i in range(d)]
    for row in range(d):
        # Find gcd across all rows >= row in col `row` using unimodular xgcd merges.
        for r in range(row + 1, len(A)):
            if A[r][row] == 0:
                continue
            a, b = A[row][row], A[r][row]
            if a == 0:
                A[row], A[r] = A[r], A[row]
                continue
            g, s, t = _xgcd(a, b)
            u, v = -b // g, a // g
            r_row = A[row]
            r_r = A[r]
            A[row] = [(s * r_row[c] + t * r_r[c]) % D for c in range(d)]
            A[r] = [(u * r_row[c] + v * r_r[c]) % D for c in range(d)]
        # Merge A[row] with implicit row D * e_row so A[row][row] divides D cleanly.
        a = A[row][row]
        if a == 0:
            A[row] = [0] * d
            A[row][row] = D
        else:
            g, s, _t = _xgcd(a, D)
            rem_row = [((D // g) * A[row][c]) % D for c in range(d)]
            A[row] = [(s * A[row][c]) % D for c in range(d)]
            if any(rem_row[c] != 0 for c in range(row + 1, d)):
                A.append(rem_row)
        piv_val = A[row][row]
        # Reduce rows above so 0 <= A[r][row] < piv_val
        for r in range(row):
            q = A[r][row] // piv_val
            if q != 0:
                A[r] = [(A[r][c] - q * A[row][c]) % D for c in range(d)]
        # Drop any trailing all-zero rows to keep len(A) tiny
        if len(A) > d:
            A = A[:d] + [rw for rw in A[d:] if any(rw)]
    # In exact HNF mod D, rows d..len(A)-1 are all zero and prod diag == D.
    H = np.array([[A[j][i] for j in range(d)] for i in range(d)], dtype=np.int64)
    return H


def enumerate_lattice_torus_points(B: np.ndarray, max_det: int = 8000) -> tuple[np.ndarray | None, int, float]:
    """Exact enumeration of ALL |det B| points u in (B^{-1} Z^d) cap [0, 1)^d,
    plus exact torus L_infty minimum distance r_min in [0, 7)^d.
    """
    H = column_hnf_det(B, max_det=max_det)
    if H is None:
        return None, 0, 0.0
    diag = np.diag(H)
    det_val = 1
    for hv in diag:
        det_val *= int(hv)
        if det_val > max_det:
            return None, det_val, 0.0
    if det_val <= 0:
        return None, 0, 0.0
    # Enumerate exact coset reps m in prod [0, h_j)
    # (For typical lattices, almost all h_j == 1 and 1 or 2 are large!)
    ranges = [np.arange(int(hv), dtype=np.int64) for hv in diag]
    mg = np.meshgrid(*ranges, indexing="ij")
    m_pts = np.stack([g.ravel() for g in mg], axis=1).astype(np.float64)
    Binv = np.linalg.inv(B.astype(np.float64))
    u = (m_pts @ Binv.T) % 1.0
    # Exact torus Linf min distance in [0, 7) from 0
    # For each nonzero u, d_inf(7u, 0) = max_j min(7 u_j, 7 - 7 u_j)
    dist_coord = np.minimum(7.0 * u, 7.0 * (1.0 - u))
    linf = dist_coord.max(axis=1)
    # Exclude zero point
    nz = linf > 1e-6
    r_min = float(linf[nz].min()) if np.any(nz) else 0.0
    return u, det_val, r_min


def sweep_family1_linear_cosets(d: int, rng: np.random.Generator) -> tuple[dict[str, Any], np.ndarray]:
    t0 = time.monotonic()
    N = 7**d
    best_grid = np.zeros((7,) * d, dtype=np.bool_)
    best_M = 0
    best_info: dict[str, Any] = {}
    stats: dict[str, Any] = {"d": d, "by_dim": {}}

    # Check existence of independent k-dim subspaces (k=2,3 for d=6; k=2,3,4 for d=7)
    dims_to_check = (2, 3) if d == 6 else (2, 3, 4)
    for k in dims_to_check:
        n_trials = 1000 if k <= 3 else 1200
        n_indep = 0
        best_coset_M = 0
        best_basis = None
        for trial in range(n_trials):
            if trial < 50 and k == 3:
                alpha = (trial % 6) + 1
                g = np.array([(alpha**j) % 7 for j in range(d)], dtype=np.int64)
                basis = np.array([np.roll(g, shift) % 7 for shift in range(k)], dtype=np.int64)
                if trial >= 6:
                    scales = rng.integers(1, 7, size=d)
                    basis = (basis * scales) % 7
            else:
                basis = rng.integers(0, 7, size=(k, d), dtype=np.int64)
            if _gf7_rank(basis) < k:
                continue
            if not check_f7_subspace_indep(basis):
                continue
            n_indep += 1

            coeffs = np.array(list(itertools.product(range(7), repeat=k)), dtype=np.int64)
            V = (coeffs @ basis) % 7
            if n_indep <= (40 if k == 2 else (30 if k == 3 else 10)):
                A = basis.copy()
                pivs = []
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
                free_cols = [c for c in range(d) if c not in pivs]
                V_grid = points_to_grid(V, d)
                if k == 4:
                    # d=7, |V|=2401: exact check of whether ANY 2nd coset is compatible!
                    V_nbr = closed_nbr_count(V_grid) > 0
                    reps_free = np.array(list(itertools.product(range(7), repeat=d - k)), dtype=np.int64)
                    reps = np.zeros((len(reps_free), d), dtype=np.int64)
                    reps[:, free_cols] = reps_free
                    n_compat_2nd = int((~V_nbr[tuple(reps.T)]).sum())
                    # Also exact hole completion on top of V
                    g_full, core_sz, add_sz = greedy_prune_and_complete(V_grid, d, complete=True, rng=rng)
                    Mf = int(g_full.sum())
                    if len(V) > best_coset_M:
                        best_coset_M = len(V)
                        best_basis = basis.copy()
                    if Mf > best_M:
                        best_M = Mf
                        best_grid = g_full
                        best_info = {
                            "k": k, "n_cosets": 1, "subspace_size": len(V),
                            "compatible_2nd_cosets": n_compat_2nd,
                            "core_coset_M": core_sz, "punctured_holes_added": add_sz,
                            "completed_M": Mf,
                            "basis": basis.tolist(),
                        }
                    continue

                reps_free = np.array(list(itertools.product(range(7), repeat=d - k)), dtype=np.int64)
                V_nbr = closed_nbr_count(V_grid) > 0
                reps = np.zeros((len(reps_free), d), dtype=np.int64)
                reps[:, free_cols] = reps_free
                compat_mask = ~V_nbr[tuple(reps.T)]
                compat_idx = np.flatnonzero(compat_mask)
                bad_reps = reps[~compat_mask]
                bad_free = bad_reps[:, free_cols]

                if k == 3 and len(reps) <= 2401:
                    q_blocked = np.zeros((7,) * (d - k), dtype=np.bool_)
                    q_blocked[tuple(bad_free.T)] = True
                    q_blocked.flat[0] = True
                    n_att = 6 if d == 6 else 4
                    for attempt in range(n_att):
                        qb = q_blocked.copy()
                        sel = [0]
                        order = rng.permutation(compat_idx)
                        for ci in order:
                            rf = tuple(int(v) for v in reps_free[ci])
                            if not qb[rf]:
                                sel.append(int(ci))
                                shifted = (bad_free + reps_free[ci]) % 7
                                qb[tuple(shifted.T)] = True
                        if len(sel) * len(V) > best_coset_M:
                            best_coset_M = len(sel) * len(V)
                            best_basis = basis.copy()
                        if len(sel) * len(V) >= best_M:
                            g_tmp = np.zeros((7,) * d, dtype=np.bool_)
                            for ci in sel:
                                cos = (V + reps[ci]) % 7
                                g_tmp[tuple(cos.T)] = True
                            g_full, core_sz, add_sz = greedy_prune_and_complete(g_tmp, d, complete=True, rng=rng)
                            M_full = int(g_full.sum())
                            if M_full > best_M:
                                best_M = M_full
                                best_grid = g_full
                                best_info = {
                                    "k": k, "n_cosets": len(sel), "subspace_size": len(V),
                                    "core_coset_M": core_sz, "punctured_holes_added": add_sz,
                                    "completed_M": M_full,
                                    "basis": basis.tolist(),
                                }
                elif k == 2:
                    # For k=2: use fast greedy coset packing on quotient
                    if d == 6:
                        qb = np.zeros((7,) * (d - k), dtype=np.bool_)
                        qb[tuple(bad_free.T)] = True
                        qb.flat[0] = True
                        sel = [0]
                        order = rng.permutation(compat_idx)
                        for ci in order:
                            rf = tuple(int(v) for v in reps_free[ci])
                            if not qb[rf]:
                                sel.append(int(ci))
                                shifted = (bad_free + reps_free[ci]) % 7
                                qb[tuple(shifted.T)] = True
                        if len(sel) * len(V) > best_coset_M:
                            best_coset_M = len(sel) * len(V)
                            best_basis = basis.copy()
                        if len(sel) * len(V) >= 850:
                            g_tmp = np.zeros((7,) * d, dtype=np.bool_)
                            for ci in sel:
                                cos = (V + reps[ci]) % 7
                                g_tmp[tuple(cos.T)] = True
                            g_full, core_sz, add_sz = greedy_prune_and_complete(g_tmp, d, complete=True, rng=rng)
                            M_full = int(g_full.sum())
                            if M_full > best_M:
                                best_M = M_full
                                best_grid = g_full
                                best_info = {
                                    "k": k, "n_cosets": len(sel), "subspace_size": len(V),
                                    "core_coset_M": core_sz, "punctured_holes_added": add_sz,
                                    "completed_M": M_full,
                                    "basis": basis.tolist(),
                                }
                    elif n_indep <= 8:
                        # d=7, k=2: 16807 cosets, cap at 8 subspaces for brisk runtime
                        qb = np.zeros((7,) * (d - k), dtype=np.bool_)
                        qb[tuple(bad_free.T)] = True
                        qb.flat[0] = True
                        sel = [0]
                        order = rng.permutation(compat_idx)
                        for ci in order:
                            rf = tuple(int(v) for v in reps_free[ci])
                            if not qb[rf]:
                                sel.append(int(ci))
                                shifted = (bad_free + reps_free[ci]) % 7
                                qb[tuple(shifted.T)] = True
                        if len(sel) * len(V) > best_coset_M:
                            best_coset_M = len(sel) * len(V)
                            best_basis = basis.copy()
                        if len(sel) * len(V) >= best_M:
                            g_tmp = np.zeros((7,) * d, dtype=np.bool_)
                            for ci in sel:
                                cos = (V + reps[ci]) % 7
                                g_tmp[tuple(cos.T)] = True
                            g_full, core_sz, add_sz = greedy_prune_and_complete(g_tmp, d, complete=True, rng=rng)
                            M_full = int(g_full.sum())
                            if M_full > best_M:
                                best_M = M_full
                                best_grid = g_full
                                best_info = {
                                    "k": k, "n_cosets": len(sel), "subspace_size": len(V),
                                    "core_coset_M": core_sz, "punctured_holes_added": add_sz,
                                    "completed_M": M_full,
                                    "basis": basis.tolist(),
                                }

        stats["by_dim"][f"k={k}"] = {
            "subspace_size": 7**k,
            "trials": n_trials,
            "independent_subspaces_found": n_indep,
            "best_full_coset_M": best_coset_M,
            "best_full_coset_count": best_coset_M // (7**k) if best_coset_M else 0,
            "best_basis": best_basis.tolist() if best_basis is not None else None,
        }

    k1_best = 0
    for g_vec in [
        [1, 2, 3, 1, 2, 3] if d == 6 else [1, 2, 3, 1, 2, 3, 2],
        [1, 2, 3, 4, 5, 6] if d == 6 else [1, 2, 3, 4, 5, 6, 2],
        [2, 3, 2, 3, 2, 3] if d == 6 else [2, 3, 2, 3, 2, 3, 2],
    ]:
        gb = np.array([g_vec], dtype=np.int64)
        if check_f7_subspace_indep(gb):
            k1_best = max(k1_best, 7)
    stats["k1_structured_verified_indep"] = k1_best > 0
    stats["best_M_with_hole_completion"] = best_M
    stats["best_info"] = best_info
    stats["runtime_s"] = round(time.monotonic() - t0, 3)
    return stats, best_grid


# ==============================================================================
# FAMILY 2: Multi-coset rank-1 cyclic / Korobov lattice generators
# ==============================================================================
def sweep_family2_multicoset_korobov(d: int, rng: np.random.Generator) -> tuple[dict[str, Any], np.ndarray]:
    """union_{c=0..K-1} { floor(7 * {(t * a + phi_c) / M}) : t in Z_M }."""
    t0 = time.monotonic()
    best_grid = np.zeros((7,) * d, dtype=np.bool_)
    best_M = 0
    best_info: dict[str, Any] = {}
    records_by_K: dict[str, Any] = {}

    if d == 6:
        # Target ~1000-1300 total points
        configs = [
            (1, [1009, 1051, 1097, 1129, 1181, 1217], 40),
            (2, [503, 541, 569, 599], 35),
            (3, [337, 367, 389, 409], 35),
            (4, [257, 277, 293], 30),
        ]
    else:
        # Target ~3200-4200 total points
        configs = [
            (1, [3301, 3511, 3697, 3853], 12),
            (2, [1657, 1759, 1861], 10),
            (3, [1103, 1171, 1237], 10),
            (4, [829, 881, 937], 10),
        ]

    for K, M_list, n_rand in configs:
        fam_best_raw = 0
        fam_best_final = 0
        fam_best_cfg: dict[str, Any] = {}
        fam_best_grid: np.ndarray | None = None
        for M in M_list:
            t_arr = np.arange(M, dtype=np.int64)[:, None]
            for trial in range(n_rand):
                if trial < n_rand // 2:
                    r = int(rng.integers(2, M - 1))
                    a = np.array([pow(r, j, M) for j in range(d)], dtype=np.int64)
                    gen_type = "korobov"
                else:
                    a = rng.integers(1, M, size=d, dtype=np.int64)
                    gen_type = "general_rank1"
                phis = np.zeros((K, d), dtype=np.float64)
                if K > 1:
                    if trial % 3 == 0:
                        base_phi = rng.random(d)
                        for c in range(K):
                            phis[c] = (base_phi + c / K) % 1.0
                    else:
                        phis = rng.random((K, d))
                else:
                    phis[0] = rng.random(d)

                all_pts = []
                for c in range(K):
                    frac = ((t_arr * a[None, :]) % M) / float(M)
                    u = (frac + phis[c][None, :]) % 1.0
                    pts_c = np.floor(7.0 * u).astype(np.int8) % 7
                    all_pts.append(pts_c)
                pts = np.vstack(all_pts)
                g = points_to_grid(pts, d)
                n_uniq = int(g.sum())
                if n_uniq < (400 if d == 6 else 1200):
                    continue
                c_cnt = closed_nbr_count(g)
                raw_indep = int((g & (c_cnt == 1)).sum())
                est = fast_greedy_from_points(pts, d, rng=rng) if raw_indep < n_uniq else raw_indep
                if est > fam_best_raw:
                    fam_best_raw = est
                    fam_best_grid = g
                    fam_best_cfg = {
                        "K": K, "M_coset": M, "gen_type": gen_type,
                        "a": a.tolist(), "phis": np.round(phis, 5).tolist(),
                        "unique_pts": n_uniq, "conflict_free_pts": raw_indep,
                        "pruned_est": est,
                    }
        # Only run full greedy prune + completion ONCE on the winner per K!
        if fam_best_grid is not None:
            g_full, core_sz, add_sz = greedy_prune_and_complete(fam_best_grid, d, complete=True, rng=rng)
            Mf = int(g_full.sum())
            fam_best_final = Mf
            fam_best_cfg["core_M"] = core_sz
            fam_best_cfg["added_holes"] = add_sz
            fam_best_cfg["completed_M"] = Mf
            if Mf > best_M:
                best_M = Mf
                best_grid = g_full
                best_info = dict(fam_best_cfg)
        records_by_K[f"K={K}"] = {
            "best_pruned_before_completion": fam_best_raw,
            "best_after_completion": fam_best_final,
            "best_cfg": fam_best_cfg,
        }

    return {
        "d": d,
        "by_K": records_by_K,
        "best_M": best_M,
        "best_info": best_info,
        "runtime_s": round(time.monotonic() - t0, 3),
    }, best_grid


# ==============================================================================
# FAMILY 3: Quadratic-shift & nonlinear polynomial-residue generators on Z_7^d
# ==============================================================================
def sweep_family3_quadratic_shift(
    d: int,
    coords: np.ndarray,
    rng: np.random.Generator,
    base_records: dict[str, np.ndarray],
) -> tuple[dict[str, Any], np.ndarray]:
    """Subfamilies:
    3a: Mod-M quadratic+linear fibers: (L(x) + Q(x)) mod M in R (|R| = 1,2,3)
    3b: Quadratic-shifted lifted bases (taking Z_7^5 record 367 -> d=6,7 with non-constant q(x))
    3c: F_7 quadratic-form / Legendre-switched coset union
    """
    t0 = time.monotonic()
    N = 7**d
    x = coords.astype(np.int32)
    x_sq = x * x
    # Upper-triangular cross terms indices (cyclic + nearest)
    pairs = [(j, (j + 1) % d) for j in range(d)] + [(j, (j + 2) % d) for j in range(d)]

    best_grid = np.zeros((7,) * d, dtype=np.bool_)
    best_M = 0
    best_info: dict[str, Any] = {}
    sub_results: dict[str, Any] = {}

    # --- 3a: Mod-M quadratic + linear congruence fibers ---
    s3a_best_core = 0
    s3a_best_full = 0
    s3a_best_cfg: dict[str, Any] = {}
    if d == 6:
        M_pool = [89, 97, 101, 107, 109, 113, 127, 131]
        n_trials = 60
    else:
        M_pool = [197, 211, 223, 229, 239, 251]
        n_trials = 24

    for trial in range(n_trials):
        M_mod = M_pool[trial % len(M_pool)]
        K_res = 1 if (trial % 3 == 0) else (2 if trial % 3 == 1 else 3)
        M_eff = M_mod * K_res if K_res > 1 else M_mod
        # Linear part
        mode = trial % 4
        if mode == 0:
            # Pure quadratic (L=0)
            a = np.zeros(d, dtype=np.int32)
            q_diag = rng.integers(-3, 4, size=d, dtype=np.int32)
            q_cross = rng.integers(-2, 3, size=len(pairs), dtype=np.int32)
        elif mode == 1:
            # Near-Bragg linear weights + small quadratic shift (explicitly breaks linearity!)
            a = rng.integers(-15, 16, size=d, dtype=np.int32)
            q_diag = rng.integers(-2, 3, size=d, dtype=np.int32)
            q_cross = rng.integers(-1, 2, size=len(pairs), dtype=np.int32)
        elif mode == 2:
            # Cyclic quadratic shift on standard linear weights
            a = np.array([pow(3, j, M_eff) for j in range(d)], dtype=np.int32)
            q_diag = np.zeros(d, dtype=np.int32)
            q_diag[int(rng.integers(0, d))] = int(rng.choice([-2, -1, 1, 2]))
            q_cross = np.zeros(len(pairs), dtype=np.int32)
            q_cross[int(rng.integers(0, len(pairs)))] = int(rng.choice([-1, 1]))
        else:
            # Random sparse quadratic + linear
            a = rng.integers(0, M_eff, size=d, dtype=np.int32)
            q_diag = rng.integers(-3, 4, size=d, dtype=np.int32)
            q_cross = np.zeros(len(pairs), dtype=np.int32)
            idxs = rng.choice(len(pairs), size=3, replace=False)
            q_cross[idxs] = rng.choice([-2, -1, 1, 2], size=3)

        val = (x @ a) + (x_sq @ q_diag)
        for pi, (i, j) in enumerate(pairs):
            qc = int(q_cross[pi])
            if qc != 0:
                val = val + qc * (x[:, i] * x[:, j])
        val = val % M_eff

        # Choose K_res residues in Z_{M_eff}
        if K_res == 1:
            res_set = [int(rng.integers(0, M_eff))]
            mask_flat = (val == res_set[0])
        else:
            res_set = sorted(int(r) for r in rng.choice(M_eff, size=K_res, replace=False))
            mask_flat = np.isin(val, res_set)
        n_sel = int(mask_flat.sum())
        if n_sel == 0 or n_sel > (3500 if d == 6 else 10000):
            continue
        cand_mask = mask_flat.reshape((7,) * d)
        c_cnt = closed_nbr_count(cand_mask)
        cf = int((cand_mask & (c_cnt == 1)).sum())
        if cf > s3a_best_core:
            s3a_best_core = cf
        # Only prune+complete competitive candidates (avoid wasting time on sparse failures!)
        if cf >= s3a_best_core * 0.9 or (trial < 4):
            g_full, core_sz, add_sz = greedy_prune_and_complete(cand_mask, d, complete=True, rng=rng)
            Mf = int(g_full.sum())
            if Mf > s3a_best_full:
                s3a_best_full = Mf
                s3a_best_cfg = {
                    "mode": mode, "M_eff": M_eff, "K_res": K_res, "residues": res_set,
                    "a": a.tolist(), "q_diag": q_diag.tolist(),
                    "cand_size": n_sel, "conflict_free_in_cand": cf,
                    "core_M": core_sz, "added_holes": add_sz, "completed_M": Mf,
                }
            if Mf > best_M:
                best_M = Mf
                best_grid = g_full
                best_info = {"subfamily": "3a_modM_quadratic", **s3a_best_cfg}

    sub_results["3a_modM_quadratic_fibers"] = {
        "trials": n_trials,
        "best_core_M": s3a_best_core,
        "best_completed_M": s3a_best_full,
        "best_cfg": s3a_best_cfg,
    }

    # --- 3b: Quadratic-shifted lifted bases (breaks product homogeneity of d5_367!) ---
    # Take base d=5 (367) and embed into d=6 (or d=7) with quadratic coordinate shifts
    # x_5 <- (x_5 + q(x_0..x_4)) mod 7  (NOT constant shift!)
    s3b_best_full = 0
    s3b_best_cfg: dict[str, Any] = {}
    pts5 = grid_to_points(base_records["d5_367"]).astype(np.int64)
    if d == 6:
        for trial in range(40):
            # 3 slices on last coord x_5 in {0, 2, 4} (product = 3*367 = 1101)
            # Apply distinct quadratic shift on the 5 coords inside each slice
            q_mat = rng.integers(0, 7, size=(5,), dtype=np.int64)
            q_cross_c = int(rng.integers(0, 7))
            c0 = int(rng.integers(0, 7))
            # Shift x_5 by quadratic function of x_0..x_4, OR shift coords of slice k by k^2*v
            mode = trial % 3
            cand = []
            if mode == 0:
                # Twisted quadratic slice offset: slice s in {0,2,4}, shift 5-vec by s*u + s^2*w
                u = rng.integers(0, 7, size=5, dtype=np.int64)
                w = rng.integers(0, 7, size=5, dtype=np.int64)
                for s in (0, 2, 4):
                    sh = (s * u + (s * s) * w) % 7
                    p = (pts5 + sh[None, :]) % 7
                    col = np.full((len(p), 1), s, dtype=np.int64)
                    cand.append(np.hstack([p, col]))
                # Add a 4th sparse coset with quadratic filter!
                if trial % 2 == 1:
                    s_extra = 6
                    sh = (s_extra * u + (s_extra * s_extra) * w) % 7
                    p = (pts5 + sh[None, :]) % 7
                    keep = (((p @ q_mat) + q_cross_c * p[:, 0] * p[:, 1]) % 7) <= 1
                    p = p[keep]
                    col = np.full((len(p), 1), s_extra, dtype=np.int64)
                    cand.append(np.hstack([p, col]))
            elif mode == 1:
                # Continuous quadratic bend of the last coordinate over a 4-slice union
                for s in (0, 2, 4, 5):
                    quad = (c0 + (pts5 * pts5) @ q_mat + q_cross_c * pts5[:, 0] * pts5[:, 2]) % 7
                    col = ((s + quad) % 7)[:, None]
                    cand.append(np.hstack([pts5, col]))
            else:
                # Pairwise quadratic shear on d5_367 slices with 3 distinct rotations/shifts
                for idx_s, s in enumerate((0, 2, 4)):
                    p = np.roll(pts5, idx_s, axis=1).copy()
                    p[:, 0] = (p[:, 0] + idx_s * p[:, 1] * p[:, 2]) % 7
                    col = np.full((len(p), 1), s, dtype=np.int64)
                    cand.append(np.hstack([p, col]))
            pts_all = np.vstack(cand)
            g = points_to_grid(pts_all, 6)
            g_full, core_sz, add_sz = greedy_prune_and_complete(g, 6, complete=True, rng=rng)
            Mf = int(g_full.sum())
            if Mf > s3b_best_full:
                s3b_best_full = Mf
                s3b_best_cfg = {"mode": mode, "core_M": core_sz, "added_holes": add_sz, "completed_M": Mf, "cand_M": int(g.sum())}
            if Mf > best_M:
                best_M = Mf
                best_grid = g_full
                best_info = {"subfamily": "3b_quadratic_twisted_d5_lift", **s3b_best_cfg}
    else:
        # d=7: 10-point C7^2 optimal base (or 11-point candidate) twisted quadratically over d5_367!
        base_c72 = np.array(
            [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)],
            dtype=np.int64,
        )
        # Verify base_c72 is independent in C7^2
        assert verify_independent_exact(points_to_grid(base_c72, 2))[0]
        for trial in range(25):
            mode = trial % 3
            cand = []
            u = rng.integers(0, 7, size=5, dtype=np.int64)
            v = rng.integers(0, 7, size=5, dtype=np.int64)
            w = rng.integers(0, 7, size=5, dtype=np.int64)
            if mode == 0:
                # Non-uniform quadratic shift of d5_367 indexed by (y, z) in C7^2
                for y, z in base_c72:
                    sh = (y * u + z * v + ((y * z) % 7) * w) % 7
                    p = (pts5 + sh[None, :]) % 7
                    col = np.tile(np.array([y, z], dtype=np.int64), (len(p), 1))
                    cand.append(np.hstack([p, col]))
            elif mode == 1:
                # Quadratic-twisted 11-coset (10 + 1 extra (y,z)) pruned & completed!
                pts11 = np.vstack([base_c72, np.array([[6, 2]], dtype=np.int64)])
                for idx_c, (y, z) in enumerate(pts11):
                    sh = (y * u + z * v + ((y * y + z * z) % 7) * w) % 7
                    p = (pts5 + sh[None, :]) % 7
                    col = np.tile(np.array([y, z], dtype=np.int64), (len(p), 1))
                    cand.append(np.hstack([p, col]))
            else:
                # Piecewise coordinate permutation + quadratic shift of d5_367 across the 10 (y,z) ports
                for idx_c, (y, z) in enumerate(base_c72):
                    p = np.roll(pts5, idx_c % 5, axis=1)
                    sh = (y * u + z * v) % 7
                    p = (p + sh[None, :]) % 7
                    col = np.tile(np.array([y, z], dtype=np.int64), (len(p), 1))
                    cand.append(np.hstack([p, col]))
            pts_all = np.vstack(cand)
            g = points_to_grid(pts_all, 7)
            g_full, core_sz, add_sz = greedy_prune_and_complete(g, 7, complete=True, rng=rng)
            Mf = int(g_full.sum())
            if Mf > s3b_best_full:
                s3b_best_full = Mf
                s3b_best_cfg = {"mode": mode, "core_M": core_sz, "added_holes": add_sz, "completed_M": Mf, "cand_M": int(g.sum())}
            if Mf > best_M:
                best_M = Mf
                best_grid = g_full
                best_info = {"subfamily": "3b_quadratic_twisted_d5_lift", **s3b_best_cfg}

    sub_results["3b_quadratic_twisted_d5_lift"] = {
        "best_completed_M": s3b_best_full,
        "best_cfg": s3b_best_cfg,
    }

    # --- 3c: F_7 quadratic-form / Legendre-symbol coset intersections ---
    s3c_best_full = 0
    s3c_best_cfg: dict[str, Any] = {}
    # Two quadratic equations over F_7 give expected size ~ 7^(d-2) (2401 for d=6, 16807 for d=7);
    # 3 equations give expected size ~ 7^(d-3) (343 or 2401); pick multi-residue unions
    q_forms = [
        lambda xx: (xx[:, 0] * xx[:, 1] + xx[:, 2] * xx[:, 3] + xx[:, 4] * xx[:, 5]) % 7,
        lambda xx: (xx[:, 0] ** 2 + 2 * xx[:, 1] ** 2 + 4 * xx[:, 2] ** 2 + xx[:, 3] ** 2 + 2 * xx[:, 4] ** 2 + 4 * xx[:, 5] ** 2) % 7,
        lambda xx: (xx[:, 0] ** 2 + xx[:, 1] * xx[:, 2] + xx[:, 3] ** 2 + xx[:, 4] * xx[:, 5]) % 7,
    ]
    for trial in range(25):
        qf1 = q_forms[trial % len(q_forms)](x)
        a1 = rng.integers(1, 7, size=d, dtype=np.int64)
        a2 = rng.integers(1, 7, size=d, dtype=np.int64)
        l1 = (x @ a1) % 7
        l2 = (x @ a2) % 7
        # 2-coset or 3-coset intersection of quadratic + 2 linear forms
        # For d=6: 1 residue of (qf1, l1) gives ~2401 -> prune; 3 residues of (qf1, l1, l2) gives ~1029!
        if d == 6:
            targets = [(int(rng.integers(0, 7)), int(rng.integers(0, 7)), int(rng.integers(0, 7))) for _ in range(3)]
            mask_flat = np.zeros(N, dtype=np.bool_)
            for t1, t2, t3 in targets:
                mask_flat |= (qf1 == t1) & (l1 == t2) & (l2 == t3)
        else:
            a3 = rng.integers(1, 7, size=d, dtype=np.int64)
            l3 = (x @ a3) % 7
            # ~ 2401 * 2 = 4802 candidates (union of 2 shifted cosets)
            targets = [(int(rng.integers(0, 7)), int(rng.integers(0, 7)), int(rng.integers(0, 7))) for _ in range(2)]
            mask_flat = np.zeros(N, dtype=np.bool_)
            for t1, t2, t3 in targets:
                mask_flat |= (qf1 == t1) & (l1 == t2) & (l3 == t3)
        n_sel = int(mask_flat.sum())
        if n_sel == 0 or n_sel > (4000 if d == 6 else 7000):
            continue
        cand_mask = mask_flat.reshape((7,) * d)
        g_full, core_sz, add_sz = greedy_prune_and_complete(cand_mask, d, complete=True, rng=rng)
        Mf = int(g_full.sum())
        if Mf > s3c_best_full:
            s3c_best_full = Mf
            s3c_best_cfg = {"cand_size": n_sel, "core_M": core_sz, "added_holes": add_sz, "completed_M": Mf}
        if Mf > best_M:
            best_M = Mf
            best_grid = g_full
            best_info = {"subfamily": "3c_f7_quadratic_coset_intersection", **s3c_best_cfg}

    sub_results["3c_f7_quadratic_coset_intersection"] = {
        "best_completed_M": s3c_best_full,
        "best_cfg": s3c_best_cfg,
    }

    return {
        "d": d,
        "subfamilies": sub_results,
        "best_M": best_M,
        "best_info": best_info,
        "runtime_s": round(time.monotonic() - t0, 3),
    }, best_grid


# ==============================================================================
# FAMILY 4: Piecewise-linear / switched-coset & Bohr-window generators
# ==============================================================================
def sweep_family4_piecewise_and_bohr(
    d: int, coords: np.ndarray, rng: np.random.Generator
) -> tuple[dict[str, Any], np.ndarray]:
    """Subfamilies:
    4a: Piecewise-linear switched-coset: L(x) + shift(h(x)) mod M in R
    4b: Sawtooth / floor nonlinear congruence: (L(x) + floor(B(x)/s)) mod M in R
    4c: Multi-mode full-rank b=1 Bohr-window intersections (non-Toeplitz, non-homogeneous)
    """
    t0 = time.monotonic()
    N = 7**d
    x = coords.astype(np.int64)
    best_grid = np.zeros((7,) * d, dtype=np.bool_)
    best_M = 0
    best_info: dict[str, Any] = {}
    sub: dict[str, Any] = {}

    # --- 4a: Piecewise-linear switched-coset mod M ---
    # Break 1-coset homogeneity by switching the target residue depending on a coupled linear functional h(x) mod 7
    s4a_best = 0
    s4a_cfg: dict[str, Any] = {}
    M_list = [97, 101, 109, 113] if d == 6 else [211, 223, 229, 241]
    n_t = 60 if d == 6 else 25
    for trial in range(n_t):
        M_mod = M_list[trial % len(M_list)]
        # Non-Toeplitz coupled weights (powers of 2 or 3, or sparse prime mix)
        if trial % 2 == 0:
            base = int(rng.choice([2, 3, 4, 5]))
            a = np.array([pow(base, j, M_mod) for j in range(d)], dtype=np.int64)
        else:
            a = rng.integers(1, M_mod, size=d, dtype=np.int64)
        w = rng.integers(-1, 2, size=d, dtype=np.int64)
        if not np.any(w):
            w[0] = 1
        h = (x @ w) % 7
        # 2 or 3 regime shifts indexed by h
        shifts_lut = np.zeros(7, dtype=np.int64)
        r0 = int(rng.integers(0, M_mod))
        r1 = int(rng.integers(0, M_mod))
        r2 = int(rng.integers(0, M_mod))
        for val_h in range(7):
            shifts_lut[val_h] = r0 if val_h in (0, 1, 2) else (r1 if val_h in (3, 4) else r2)
        target = shifts_lut[h]
        mask_flat = (((x @ a) % M_mod) == target)
        n_sel = int(mask_flat.sum())
        if n_sel == 0 or n_sel > (3000 if d == 6 else 8000):
            continue
        g = mask_flat.reshape((7,) * d)
        g_full, core_sz, add_sz = greedy_prune_and_complete(g, d, complete=True, rng=rng)
        Mf = int(g_full.sum())
        if Mf > s4a_best:
            s4a_best = Mf
            s4a_cfg = {
                "M_mod": M_mod, "a": a.tolist(), "switch_w": w.tolist(),
                "shifts": [r0, r1, r2], "cand_size": n_sel,
                "core_M": core_sz, "added_holes": add_sz, "completed_M": Mf,
            }
        if Mf > best_M:
            best_M = Mf
            best_grid = g_full
            best_info = {"subfamily": "4a_piecewise_switched_coset", **s4a_cfg}
    sub["4a_piecewise_switched_coset"] = {"trials": n_t, "best_completed_M": s4a_best, "best_cfg": s4a_cfg}

    # --- 4b: Piecewise-linear floor/sawtooth congruence ---
    s4b_best = 0
    s4b_cfg: dict[str, Any] = {}
    n_t = 50 if d == 6 else 25
    for trial in range(n_t):
        M_mod = M_list[trial % len(M_list)]
        a = rng.integers(1, M_mod, size=d, dtype=np.int64)
        b = rng.integers(-3, 4, size=d, dtype=np.int64)
        s_div = int(rng.choice([2, 3, 4, 5, 7]))
        r0 = int(rng.integers(0, M_mod))
        val = ((x @ a) + ((x @ b) // s_div)) % M_mod
        mask_flat = (val == r0)
        n_sel = int(mask_flat.sum())
        if n_sel == 0 or n_sel > (3000 if d == 6 else 8000):
            continue
        g = mask_flat.reshape((7,) * d)
        g_full, core_sz, add_sz = greedy_prune_and_complete(g, d, complete=True, rng=rng)
        Mf = int(g_full.sum())
        if Mf > s4b_best:
            s4b_best = Mf
            s4b_cfg = {
                "M_mod": M_mod, "a": a.tolist(), "b": b.tolist(), "s_div": s_div,
                "cand_size": n_sel, "core_M": core_sz, "added_holes": add_sz, "completed_M": Mf,
            }
        if Mf > best_M:
            best_M = Mf
            best_grid = g_full
            best_info = {"subfamily": "4b_sawtooth_floor", **s4b_cfg}
    sub["4b_sawtooth_floor"] = {"trials": n_t, "best_completed_M": s4b_best, "best_cfg": s4b_cfg}

    # --- 4c: Full-rank b=1 Bohr-window intersections (non-Toeplitz, asymmetric cosets!) ---
    # Notice record codes d4_108, d5_367 concentrate ~90% mass in 3 consecutive cosets
    # of full-rank b=1 characters of shape (3, +-1, +-1, 0, ...) or (3, +-1, +-1, +-1, 0, ...).
    # Here we intersect d (or d+1) INDEPENDENT b=1 modes with asymmetric/multi-coset windows!
    s4c_best = 0
    s4c_best_core = 0
    s4c_cfg: dict[str, Any] = {}
    win3_choices = [
        [0, 2, 4],   # 3 non-adjacent (classic)
        [0, 1, 2],   # 3 consecutive (Bohr arc, matches record code clustering!)
        [0, 2, 5],   # asymmetric
        [0, 1, 4],   # asymmetric
        [0, 2, 3],   # asymmetric
    ]
    n_t = 120 if d == 6 else 60
    for trial in range(n_t):
        # Build d full-rank b=1 vectors (NOT Toeplitz! Random row weights in {0, +-1} + one +-3)
        rows = []
        mode = trial % 3
        if mode == 0:
            # Asymmetric non-Toeplitz generalized Bragg: diag=3, random off-diag in {0, +-1}
            B = np.eye(d, dtype=np.int64) * 3
            for i in range(d):
                k_nz = int(rng.integers(2, 5))
                cols = [c for c in range(d) if c != i]
                chosen = rng.choice(cols, size=k_nz, replace=False)
                for c in chosen:
                    B[i, c] = int(rng.choice([-1, 1]))
            rows = B
        elif mode == 1:
            # 3-consecutive Bohr arc windows on random full-rank b=1 rows (like d5_367's top modes!)
            B = np.zeros((d, d), dtype=np.int64)
            perm = rng.permutation(d)
            for i in range(d):
                B[i, perm[i]] = 3
                others = [c for c in range(d) if c != perm[i]]
                n_nz = 3 if d == 6 else 4
                chosen = rng.choice(others, size=n_nz, replace=False)
                B[i, chosen] = rng.choice([-1, 1], size=n_nz)
            rows = B
        else:
            # Circulant / negacyclic non-3I+S with entries in {0, +-1, +-2, 3}
            first = np.zeros(d, dtype=np.int64)
            first[0] = 3
            nz = rng.choice(np.arange(1, d), size=3, replace=False)
            first[nz] = rng.choice([-2, -1, 1, 2], size=3)
            # Negacyclic or alternating sign shifts (NOT standard Toeplitz 3I+S)
            rows = np.zeros((d, d), dtype=np.int64)
            for i in range(d):
                for j in range(d):
                    if j >= i:
                        rows[i, j] = first[j - i]
                    else:
                        rows[i, j] = -first[d + j - i]

        if _gf7_rank(rows % 7) < d:
            continue
        # Intersect Bohr windows: size 3 (approx (3/7)^d * 7^d = 3^d = 729 or 2187)
        # Or mix windows of size 3 and 4 to target ~1000..1500 (d=6) or ~3200..4800 (d=7)!
        mask_flat = np.ones(N, dtype=np.bool_)
        n_win4 = 1 if (trial % 2 == 0) else 2
        win4_choices = [[0, 1, 2, 3], [0, 2, 4, 5], [0, 1, 3, 5]]
        used_wins = []
        for i in range(d):
            val = (x @ rows[i]) % 7
            shift = int(rng.integers(0, 7))
            if i < n_win4:
                wset = [(v + shift) % 7 for v in win4_choices[int(rng.integers(0, len(win4_choices)))]]
            else:
                if mode == 1:
                    wset = [(v + shift) % 7 for v in [0, 1, 2]]
                else:
                    wset = [(v + shift) % 7 for v in win3_choices[int(rng.integers(0, len(win3_choices)))]]
            used_wins.append(wset)
            mask_flat &= np.isin(val, wset)
        n_sel = int(mask_flat.sum())
        if n_sel < (200 if d == 6 else 500) or n_sel > (4000 if d == 6 else 9000):
            continue
        g = mask_flat.reshape((7,) * d)
        g_full, core_sz, add_sz = greedy_prune_and_complete(g, d, complete=True, rng=rng)
        Mf = int(g_full.sum())
        if core_sz > s4c_best_core:
            s4c_best_core = core_sz
        if Mf > s4c_best:
            s4c_best = Mf
            s4c_cfg = {
                "mode": mode, "rows": rows.tolist(), "windows": used_wins,
                "cand_size": n_sel, "core_M": core_sz, "added_holes": add_sz, "completed_M": Mf,
            }
        if Mf > best_M:
            best_M = Mf
            best_grid = g_full
            best_info = {"subfamily": "4c_multimode_bohr_intersection", **s4c_cfg}

    sub["4c_multimode_bohr_intersection"] = {
        "trials": n_t,
        "best_core_M": s4c_best_core,
        "best_completed_M": s4c_best,
        "best_cfg": s4c_cfg,
    }

    return {
        "d": d,
        "subfamilies": sub,
        "best_M": best_M,
        "best_info": best_info,
        "runtime_s": round(time.monotonic() - t0, 3),
    }, best_grid


# ==============================================================================
# FAMILY 5: Multi-coset non-Toeplitz integer lattices (B z + c_k mod 7, K=2,3,4)
# ==============================================================================
def sweep_family5_multicoset_lattices(d: int, rng: np.random.Generator) -> tuple[dict[str, Any], np.ndarray]:
    """Non-Toeplitz, non-3I+S rounded integer lattices with K=2,3,4 shifted cosets!

    Generates B in Z^{d x d} with mixed diagonals {2,3,4} and general off-diagonals {0,+-1,+-2},
    plus negacyclic / circulant / block-coupled matrices (avoiding exhausted 1-coset 3I+S Toeplitz).
    Takes K shifted cosets inside the fundamental domain and extracts maximal exact independent set.
    """
    t0 = time.monotonic()
    best_grid = np.zeros((7,) * d, dtype=np.bool_)
    best_M = 0
    best_info: dict[str, Any] = {}
    stats_by_kind: dict[str, Any] = {}

    if d == 6:
        target_det = (1050, 1450)
    else:
        target_det = (3300, 4600)

    def eval_B_multicoset(B: np.ndarray, kind: str, K_cosets: int) -> tuple[int, int, np.ndarray | None, dict[str, Any]]:
        u_fd, det_val, r_min = enumerate_lattice_torus_points(B, max_det=int(target_det[1] * 1.4))
        if u_fd is None or det_val < 50:
            return 0, 0, None, {}
        # Generate K shifted cosets with distinct phason vectors phi_k
        all_pts = []
        phis = []
        for k in range(K_cosets):
            if k == 0:
                phi = np.full(d, 0.5 / 7.0)  # center cell rounding offset
            elif K_cosets == 2:
                phi = (0.5 / 7.0 + rng.random(d)) % 1.0
            else:
                phi = rng.random(d)
            phis.append(np.round(phi, 4).tolist())
            pts_k = np.floor(7.0 * ((u_fd + phi[None, :]) % 1.0)).astype(np.int8) % 7
            all_pts.append(pts_k)
        pts = np.vstack(all_pts)
        g = points_to_grid(pts, d)
        if int(g.sum()) < (400 if d == 6 else 1200):
            return 0, 0, None, {}
        c_cnt = closed_nbr_count(g)
        cf = int((g & (c_cnt == 1)).sum())
        est = fast_greedy_from_points(pts, d, rng=rng) if cf < int(g.sum()) else cf
        return est, int(g.sum()), g, {
            "kind": kind, "K_cosets": K_cosets, "det_B": det_val,
            "r_min_torus": round(r_min, 5),
            "n_fd_pts": int(len(u_fd)), "unique_cand": int(g.sum()),
            "conflict_free": cf, "B": B.tolist(), "phis": phis,
        }

    kinds = [
        ("circulant_mixed_diag_K1", 1, 200 if d == 6 else 100),
        ("negacyclic_K2_K3_multicoset", 2, 200 if d == 6 else 100),
        ("block_coupled_B5_K1_K2", 2, 160 if d == 6 else 80),
        ("general_skew_sparse_K2", 2, 200 if d == 6 else 100),
    ]
    for kind, K_def, n_tr in kinds:
        best_est = 0
        best_full = 0
        best_rec: dict[str, Any] = {}
        best_kind_grid: np.ndarray | None = None
        best_rmin = 0.0
        accepted = 0
        for trial in range(n_tr):
            if kind == "circulant_mixed_diag_K1":
                row = np.zeros(d, dtype=np.int64)
                row[0] = int(rng.choice([2, 3, 4]))
                nz = rng.choice(np.arange(1, d), size=int(rng.integers(2, min(5, d))), replace=False)
                row[nz] = rng.choice([-2, -1, 1, 2], size=len(nz))
                B = np.array([np.roll(row, i) for i in range(d)], dtype=np.int64)
                K = 1
            elif kind == "negacyclic_K2_K3_multicoset":
                row = np.zeros(d, dtype=np.int64)
                row[0] = int(rng.choice([2, 3]))
                nz = rng.choice(np.arange(1, d), size=int(rng.integers(2, 4)), replace=False)
                row[nz] = rng.choice([-1, 1], size=len(nz))
                B = np.zeros((d, d), dtype=np.int64)
                for i in range(d):
                    for j in range(d):
                        B[i, j] = row[j - i] if j >= i else -row[d + j - i]
                K = 2 if (trial % 2 == 0) else 3
            elif kind == "block_coupled_B5_K1_K2":
                # Build coupled matrix from B5 = 3T + T^2 - T^3 - T^4-type core + cross-coupling
                B = np.eye(d, dtype=np.int64) * 3
                for i in range(5):
                    B[i, (i + 1) % 5] = 1
                    B[i, (i + 2) % 5] = 1
                    B[i, (i + 3) % 5] = -1
                    B[i, (i + 4) % 5] = -1
                # Couple extra coords asymmetrically
                for extra in range(5, d):
                    cols = rng.choice(range(5), size=int(rng.integers(1, 4)), replace=False)
                    for c in cols:
                        B[extra, c] = int(rng.choice([-1, 1]))
                        B[c, extra] = int(rng.choice([-1, 1]))
                if d == 7:
                    B[5, 6] = int(rng.choice([-1, 0, 1]))
                    B[6, 5] = int(rng.choice([-1, 0, 1]))
                K = 1 if (trial % 2 == 0) else 2
            else:
                B = np.diag(rng.choice([2, 3, 4], size=d)).astype(np.int64)
                for i in range(d):
                    cols = [c for c in range(d) if c != i]
                    ch = rng.choice(cols, size=int(rng.integers(2, 4)), replace=False)
                    for c in ch:
                        B[i, c] = int(rng.choice([-1, 1]))
                K = K_def

            det_val = abs(int(round(np.linalg.det(B.astype(np.float64)))))
            lo_d = target_det[0] / K
            hi_d = target_det[1] / K
            if not (lo_d * 0.65 <= det_val <= hi_d * 1.35):
                continue
            accepted += 1
            est, n_u, g, info = eval_B_multicoset(B, kind, K)
            if g is None:
                continue
            if info["r_min_torus"] > best_rmin:
                best_rmin = info["r_min_torus"]
            if est > best_est:
                best_est = est
                best_kind_grid = g
                best_rec = info
        if best_kind_grid is not None:
            g_full, core_sz, add_sz = greedy_prune_and_complete(best_kind_grid, d, complete=True, rng=rng)
            Mf = int(g_full.sum())
            best_rec["core_M"] = core_sz
            best_rec["added_holes"] = add_sz
            best_rec["completed_M"] = Mf
            best_full = Mf
            if Mf > best_M:
                best_M = Mf
                best_grid = g_full
                best_info = best_rec
        stats_by_kind[kind] = {
            "trials": n_tr,
            "det_accepted": accepted,
            "best_r_min_torus": round(best_rmin, 5),
            "best_pruned_est": best_est,
            "best_completed_M": best_full,
            "best_rec": best_rec,
        }

    return {
        "d": d,
        "by_kind": stats_by_kind,
        "best_M": best_M,
        "best_info": best_info,
        "runtime_s": round(time.monotonic() - t0, 3),
    }, best_grid


# ==============================================================================
# FAMILY 6: Direct cyclic / Z_M^{d}-structured & generalized-B5 algebraic lift
# ==============================================================================
def sweep_family6_algebraic_cyclic_lifts(
    d: int, rng: np.random.Generator, base_records: dict[str, np.ndarray]
) -> tuple[dict[str, Any], np.ndarray]:
    """Direct algebraic constructions breaking homogeneity:
    6a: Known B5 (det=382) cyclic/negacyclic lattice coupled to Z_7 (d=6) / Z_7^2 (d=7)
        with multi-coset twisted phases (NOT identical copies!)
    6b: Non-homogeneous piecewise-linear function graphs over C_7^4 (108) -> C_7^6 / C_7^7
        using 10+ distinct coset assignments of (x_4, x_5)
    6c: Multi-coset exact-shift algebraic unions of optimal d=4 (108) and d=5 (367) with
        greedy hole completion + 1-out-2-in local check? (fast 1-pass hole fill)
    """
    t0 = time.monotonic()
    best_grid = np.zeros((7,) * d, dtype=np.bool_)
    best_M = 0
    best_info: dict[str, Any] = {}
    sub: dict[str, Any] = {}

    pts4 = grid_to_points(base_records["d4_108"]).astype(np.int64)
    pts5 = grid_to_points(base_records["d5_367"]).astype(np.int64)

    # 6a: Twisted d4_108 x C7^(d-4) with DISTINCT coordinate twists per port!
    s6a_best = 0
    s6a_cfg: dict[str, Any] = {}
    if d == 6:
        ports = np.array(
            [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)],
            dtype=np.int64,
        )
        # 10 * 108 = 1080 base! Now twist each of the 10 ports independently and fill holes!
        for trial in range(50):
            cand = []
            mode = trial % 3
            if mode == 0:
                # Independent random affine shifts of d4_108 across the 10 ports (breaks product homogeneity!)
                shifts = rng.integers(0, 7, size=(len(ports), 4), dtype=np.int64)
                for idx_p, (y, z) in enumerate(ports):
                    p = (pts4 + shifts[idx_p][None, :]) % 7
                    col = np.tile(np.array([y, z], dtype=np.int64), (len(p), 1))
                    cand.append(np.hstack([p, col]))
            elif mode == 1:
                # Cyclic coordinate-rotation + linear shift per port, PLUS an 11th port candidate
                ports_ext = np.vstack([ports, np.array([[6, 2]], dtype=np.int64)])
                u = rng.integers(0, 7, size=4, dtype=np.int64)
                for idx_p, (y, z) in enumerate(ports_ext):
                    p = np.roll(pts4, idx_p % 4, axis=1)
                    if idx_p % 2 == 1:
                        p = (-p) % 7
                    p = (p + (y * u + z * np.roll(u, 1))[None, :]) % 7
                    col = np.tile(np.array([y, z], dtype=np.int64), (len(p), 1))
                    cand.append(np.hstack([p, col]))
            else:
                # Start from exact product (1080) with ZERO twists, then verify hole count
                for y, z in ports:
                    col = np.tile(np.array([y, z], dtype=np.int64), (len(pts4), 1))
                    cand.append(np.hstack([pts4, col]))
            pts_all = np.vstack(cand)
            g = points_to_grid(pts_all, 6)
            g_full, core_sz, add_sz = greedy_prune_and_complete(g, 6, complete=True, rng=rng)
            Mf = int(g_full.sum())
            if Mf > s6a_best:
                s6a_best = Mf
                s6a_cfg = {"mode": mode, "core_M": core_sz, "added_holes": add_sz, "completed_M": Mf}
            if Mf > best_M:
                best_M = Mf
                best_grid = g_full
                best_info = {"subfamily": "6a_twisted_d4_108_x_C72", **s6a_cfg}
    else:
        # d=7: 33-word C7^3 base x d4_108 (33*108 = 3564 base!) + twisted shifts + hole fill!
        # Construct exact 33-word independent set in C7^3: 3 slices of C7^2 (10+10+10) + 3 extras
        base_c72 = np.array(
            [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)],
            dtype=np.int64,
        )
        # Standard 33-word code in C7^3 via simple greedy from shifted slices
        g3 = np.zeros((7, 7, 7), dtype=np.bool_)
        for y, z in base_c72:
            g3[0, y, z] = True
            g3[2, (y + 1) % 7, (z + 2) % 7] = True
            g3[4, (y + 2) % 7, (z + 4) % 7] = True
        g3, _, _ = greedy_prune_and_complete(g3, 3, complete=True, rng=rng)
        ports3 = grid_to_points(g3).astype(np.int64)
        n_p3 = len(ports3)
        for trial in range(30):
            cand = []
            mode = trial % 3
            if mode == 0:
                u = rng.integers(0, 7, size=4, dtype=np.int64)
                v = rng.integers(0, 7, size=4, dtype=np.int64)
                w = rng.integers(0, 7, size=4, dtype=np.int64)
                for p0, p1, p2 in ports3:
                    sh = (p0 * u + p1 * v + p2 * w) % 7
                    p = (pts4 + sh[None, :]) % 7
                    col = np.tile(np.array([p0, p1, p2], dtype=np.int64), (len(p), 1))
                    cand.append(np.hstack([p, col]))
            elif mode == 1:
                # Cyclic coordinate swap across the ports3 fibers
                for idx_p, (p0, p1, p2) in enumerate(ports3):
                    p = np.roll(pts4, idx_p % 4, axis=1)
                    col = np.tile(np.array([p0, p1, p2], dtype=np.int64), (len(p), 1))
                    cand.append(np.hstack([p, col]))
            else:
                for p0, p1, p2 in ports3:
                    col = np.tile(np.array([p0, p1, p2], dtype=np.int64), (len(pts4), 1))
                    cand.append(np.hstack([pts4, col]))
            pts_all = np.vstack(cand)
            g = points_to_grid(pts_all, 7)
            g_full, core_sz, add_sz = greedy_prune_and_complete(g, 7, complete=True, rng=rng)
            Mf = int(g_full.sum())
            if Mf > s6a_best:
                s6a_best = Mf
                s6a_cfg = {"mode": mode, "n_ports3": n_p3, "core_M": core_sz, "added_holes": add_sz, "completed_M": Mf}
            if Mf > best_M:
                best_M = Mf
                best_grid = g_full
                best_info = {"subfamily": "6a_twisted_d4_108_x_C73", **s6a_cfg}
    sub["6a_twisted_d4_108_lift"] = {"best_completed_M": s6a_best, "best_cfg": s6a_cfg}

    # 6b: Asymmetric multi-coset of the d=5 367 code with shifted/permuted 5D copies (d=6: 3 copies, d=7: 10 copies)
    # Plus exact check of staged baseline plain-product completion
    s6b_best = 0
    s6b_cfg: dict[str, Any] = {}
    if d == 6:
        # Take d5_367 and try all 7-slice shift triples (0,2,4) with DISTINCT shifts on the 5 coords
        # Also test non-trivial (0, 2, 5) / (0, 1, 3)? Wait: d(0,2)=2, d(2,5)=3, d(5,0)=2 — ALL pairwise >= 2!
        # Wait: in Z_7, (0,2,4), (0,2,5), (0,3,5) are ALL isomorphic under D_{14} to a 3-indep set of C_7!
        # The magic happens when we take 4 or 5 slices WITH shifted/negated/permuted copies of 367!
        for trial in range(40):
            cand = []
            # 4 slices: {0, 2, 4, 6} -> 0 and 6 are adjacent! So copies at 0 and 6 must avoid each other in Z_7^5!
            slices = [0, 2, 4, 6] if (trial % 2 == 0) else [0, 1, 3, 5]
            u = rng.integers(0, 7, size=5, dtype=np.int64)
            for idx_s, s in enumerate(slices):
                p = np.roll(pts5, idx_s % 5, axis=1) if (trial >= 20) else pts5.copy()
                p = (p + (idx_s * u)[None, :]) % 7
                col = np.full((len(p), 1), s, dtype=np.int64)
                cand.append(np.hstack([p, col]))
            pts_all = np.vstack(cand)
            g = points_to_grid(pts_all, 6)
            g_full, core_sz, add_sz = greedy_prune_and_complete(g, 6, complete=True, rng=rng)
            Mf = int(g_full.sum())
            if Mf > s6b_best:
                s6b_best = Mf
                s6b_cfg = {"slices": slices, "u": u.tolist(), "core_M": core_sz, "added_holes": add_sz, "completed_M": Mf}
            if Mf > best_M:
                best_M = Mf
                best_grid = g_full
                best_info = {"subfamily": "6b_4slice_overlapping_d5_367", **s6b_cfg}
    else:
        # d=7: 11 or 12 overlapping (y,z) slices of d5_367 with distinct shifts/permutations!
        # Use a greedy 12-set of C7^2 with minimal overlap
        for trial in range(25):
            # Take all 10 of C7^2 + 1 or 2 extra overlapping ports
            ports_10 = np.array(
                [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)],
                dtype=np.int64,
            )
            extra = rng.integers(0, 7, size=(2, 2), dtype=np.int64)
            ports_ext = np.vstack([ports_10, extra])
            u = rng.integers(0, 7, size=5, dtype=np.int64)
            v = rng.integers(0, 7, size=5, dtype=np.int64)
            cand = []
            for idx_p, (y, z) in enumerate(ports_ext):
                p = pts5.copy()
                if idx_p >= 10:
                    p = (np.roll(p, (trial + idx_p) % 5, axis=1) + (y * u + z * v)[None, :]) % 7
                else:
                    p = (p + (trial % 2) * (y * u)[None, :]) % 7
                col = np.tile(np.array([y, z], dtype=np.int64), (len(p), 1))
                cand.append(np.hstack([p, col]))
            pts_all = np.vstack(cand)
            g = points_to_grid(pts_all, 7)
            g_full, core_sz, add_sz = greedy_prune_and_complete(g, 7, complete=True, rng=rng)
            Mf = int(g_full.sum())
            if Mf > s6b_best:
                s6b_best = Mf
                s6b_cfg = {"n_ports": len(ports_ext), "core_M": core_sz, "added_holes": add_sz, "completed_M": Mf}
            if Mf > best_M:
                best_M = Mf
                best_grid = g_full
                best_info = {"subfamily": "6b_overlapping_d5_367_ports", **s6b_cfg}
    sub["6b_overlapping_d5_367_slices"] = {"best_completed_M": s6b_best, "best_cfg": s6b_cfg}

    # 6c: Pure greedy random-order control on Z_7^d (honest baseline!)
    g_rand = np.zeros((7,) * d, dtype=np.bool_)
    g_rand, _, rand_M = greedy_prune_and_complete(g_rand, d, complete=True, rng=rng)
    sub["6c_random_greedy_baseline"] = {"M": rand_M}

    return {
        "d": d,
        "subfamilies": sub,
        "best_M": best_M,
        "best_info": best_info,
        "runtime_s": round(time.monotonic() - t0, 3),
    }, best_grid


def main() -> None:
    t_start = time.monotonic()
    rng = np.random.default_rng(2026122010)
    coords6 = make_coords_grid(6)
    coords7 = make_coords_grid(7)

    staged = load_staged_records()
    staged_diag = {}
    for name, g in staged.items():
        staged_diag[name] = compute_diagnostics(g, name, "staged_record")

    results: dict[str, Any] = {
        "agent": "p4_w10",
        "seed": 2026122010,
        "vartheta_C7": VARTHETA_C7,
        "staged_records": staged_diag,
        "dimensions": {},
    }

    best_witnesses: dict[str, Any] = {}

    for d, coords in ((6, coords6), (7, coords7)):
        d_res: dict[str, Any] = {"families": {}, "top_diagnostics": []}
        fam_grids: list[tuple[str, dict[str, Any], np.ndarray]] = []

        f1, g1 = sweep_family1_linear_cosets(d, rng)
        print(f"[d={d}] F1 done in {f1['runtime_s']}s best={f1['best_M_with_hole_completion']}", flush=True)
        d_res["families"]["F1_f7_linear_multicoset"] = f1
        fam_grids.append(("F1_f7_linear_multicoset", f1, g1))

        f2, g2 = sweep_family2_multicoset_korobov(d, rng)
        print(f"[d={d}] F2 done in {f2['runtime_s']}s best={f2['best_M']}", flush=True)
        d_res["families"]["F2_multicoset_korobov_rank1"] = f2
        fam_grids.append(("F2_multicoset_korobov_rank1", f2, g2))

        f3, g3 = sweep_family3_quadratic_shift(d, coords, rng, staged)
        print(f"[d={d}] F3 done in {f3['runtime_s']}s best={f3['best_M']}", flush=True)
        d_res["families"]["F3_quadratic_shift_and_lifts"] = f3
        fam_grids.append(("F3_quadratic_shift_and_lifts", f3, g3))

        f4, g4 = sweep_family4_piecewise_and_bohr(d, coords, rng)
        print(f"[d={d}] F4 done in {f4['runtime_s']}s best={f4['best_M']}", flush=True)
        d_res["families"]["F4_piecewise_and_multimode_bohr"] = f4
        fam_grids.append(("F4_piecewise_and_multimode_bohr", f4, g4))

        f5, g5 = sweep_family5_multicoset_lattices(d, rng)
        print(f"[d={d}] F5 done in {f5['runtime_s']}s best={f5['best_M']}", flush=True)
        d_res["families"]["F5_multicoset_non_toeplitz_lattices"] = f5
        fam_grids.append(("F5_multicoset_non_toeplitz_lattices", f5, g5))

        f6, g6 = sweep_family6_algebraic_cyclic_lifts(d, rng, staged)
        print(f"[d={d}] F6 done in {f6['runtime_s']}s best={f6['best_M']}", flush=True)
        d_res["families"]["F6_twisted_algebraic_lifts"] = f6
        fam_grids.append(("F6_twisted_algebraic_lifts", f6, g6))

        # Compute full diagnostics on best witness from each family
        for fam_name, fam_meta, g in fam_grids:
            if int(g.sum()) > 0:
                diag = compute_diagnostics(g, f"d{d}_{fam_name}_best", fam_name)
                d_res["top_diagnostics"].append(diag)

        # Also identify the best genuinely NON-d5-367-derived witness!
        coupled_fams = [
            "F1_f7_linear_multicoset",
            "F2_multicoset_korobov_rank1",
            "F4_piecewise_and_multimode_bohr",
            "F5_multicoset_non_toeplitz_lattices",
        ]
        # Check F3a and F3c too via metadata (F3 best might be 3b)
        d_res["top_diagnostics"].sort(key=lambda r: r["M"], reverse=True)
        best_overall = d_res["top_diagnostics"][0]
        best_non_lift = max(
            [r for r in d_res["top_diagnostics"] if r["family"] in coupled_fams],
            key=lambda r: r["M"],
        )
        d_res["summary"] = {
            "best_overall_M": best_overall["M"],
            "best_overall_family": best_overall["family"],
            "best_overall_M_pow_1_over_d": best_overall["M_pow_1_over_d"],
            "best_non_lift_M": best_non_lift["M"],
            "best_non_lift_family": best_non_lift["family"],
            "best_non_lift_M_pow_1_over_d": best_non_lift["M_pow_1_over_d"],
            "staged_record_M": 1109 if d == 6 else 3686,
            "beat_staged_record": best_overall["M"] > (1109 if d == 6 else 3686),
            "target_to_beat_d5_367_rate": 1196 if d == 6 else 3896,
        }
        results["dimensions"][f"d{d}"] = d_res

        # Save the best overall witness coordinates per dimension (only if notable)
        for fam_name, _, g in fam_grids:
            if fam_name == best_overall["family"]:
                best_witnesses[f"d{d}_best_overall"] = {
                    "family": fam_name,
                    "M": int(g.sum()),
                    "points": grid_to_points(g).tolist(),
                }
            if fam_name == best_non_lift["family"] and fam_name != best_overall["family"]:
                best_witnesses[f"d{d}_best_non_lift"] = {
                    "family": fam_name,
                    "M": int(g.sum()),
                    "points": grid_to_points(g).tolist(),
                }

    results["total_runtime_s"] = round(time.monotonic() - t_start, 3)

    # Save main output JSON
    out_path = OUT_DIR / "output.json"
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")

    # Save best witnesses separately so output.json stays crisp and human-readable
    wit_path = OUT_DIR / "best_witnesses.json"
    wit_path.write_text(json.dumps(best_witnesses), encoding="utf-8")

    # Concise stdout summary
    print(f"Completed in {results['total_runtime_s']:.2f}s")
    print("\n--- Staged Records ---")
    for name, r in staged_diag.items():
        print(
            f"  {name:8s}: M={r['M']:4d} M^(1/d)={r['M_pow_1_over_d']:.6f} "
            f"b0={r['b0_mass_frac']:.4f} b1={r['b1_mass_frac']:.4f} "
            f"max|xhat|={r['max_xhat_abs']:.4f} max_tv={r['max_marg_tv']:.4f} "
            f"blk(d-1,1)={r['block_split_d1_1_ac_frac']:.4f} blk(d-2,2)={r['block_split_d2_2_ac_frac']:.4f} "
            f"Eadd/rand={r['e_add_over_M4_div_N']:.2f} stab={r['translation_stabilizer']}"
        )
    for d in (6, 7):
        print(f"\n--- Dimension d={d} (staged={1109 if d==6 else 3686}, d5-rate={1196 if d==6 else 3896}) ---")
        for r in results["dimensions"][f"d{d}"]["top_diagnostics"]:
            print(
                f"  {r['family']:36s}: M={r['M']:4d} M^(1/d)={r['M_pow_1_over_d']:.6f} "
                f"holes={r['num_holes']:3d} b0={r['b0_mass_frac']:.4f} b1={r['b1_mass_frac']:.4f} "
                f"max|xhat|={r['max_xhat_abs']:.4f} max_tv={r['max_marg_tv']:.4f} "
                f"blk2={r['block_split_d2_2_ac_frac']:.4f} Eadd/r={r['e_add_over_M4_div_N']:.2f} "
                f"stab={r['translation_stabilizer']} rk={r['f7_affine_rank']}"
            )


if __name__ == "__main__":
    main()
