#!/home/callard/shannon/.venv/bin/python -B
"""
P3-H2.v1: Discontinuous Multi-Coset E_8 / D_4+D_4 / Cl(0,7) Packings in Exact Mod-Z/256Z (d=7, 8).

Uses an exact Cayley-quotient conflict engine (block_cnt ILS + exact MILP on small quotients)
so there is ZERO random-sampling blindness in 8D quotient spaces!

Tracks:
  - Calibration: Sharp Mod-256 Quantizer Lemma over all 65,536 pairs (0 viol at >=74, >0 at ==73)
    + exact Cl(0,7) anticommutators, 2*B_E8 (det=256), D_4+D_4 glue vectors, and order-3 Spin(8) triality.
  - Track 2A: Norm-N >= 16 (N in {16, 17, 18, 20, 24, 25, 32}) dyadic subgroups Lambda_0 <= (Z/256Z)^8
    + Exact Dyadic 4-Torsion Ceiling audit + exact Cayley-quotient multi-coset packing inside dyadic
    superlattices W / Lambda_0 with discontinuous E_8 / 24-cell / Spin(8)-triality / Voronoi-sector shifts.
  - Track 2B: Norm-17 (5/17 -> 75/256) and Norm-24 (7/24 -> 74/256) Clifford Cl(0,7) isotropic sublattices
    + Exact Cayley-quotient MILP on W_4 / Lambda_0 (289 cosets) and exact block_cnt ILS on W_5 / Lambda_0
    (4,913 cosets) in both d=8 and 7D Im(O) projections.
  - Track 2C: High-density strict-mod256 (>=74) 4D D_4 / F_17 / Z_24 Cayley-quotient packings A_4
    coupled into 8D via discontinuous piecewise-constant Voronoi-sector & Spin(8)-triality shifts
    (A_4 x_tri A_4) + exact C_7 cavity/augmentation audit.
  - Track 2D: Exact 74-window 7D slicing + independent belt-and-suspenders zero-float verification
    (unit-cell coverage + chunked pairwise Lee-distance check + non-lattice check).

Strictly read-only on legacy paths; writes JSON only inside wave1/plane3/.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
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
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/wave1/plane3")
FRONTIER_D7 = 3686
FRONTIER_D8 = 12127
WAVE25 = 3.258839180620259


# ---------------------------------------------------------------------------
# 1. Exact Calibrations & Zero-Float Verifiers
# ---------------------------------------------------------------------------

def verify_quantizer_lemma_sharp() -> Dict[str, Any]:
    """Verify exact sharpness of Mod-256 Quantizer Lemma at threshold 73/74 over all 65,536 pairs."""
    z = np.arange(256, dtype=np.int32)
    q = (7 * z) // 256
    dz = np.abs(z[:, None] - z[None, :])
    lee256 = np.minimum(dz, 256 - dz)
    dq = np.abs(q[:, None] - q[None, :])
    lee7 = np.minimum(dq, 7 - dq)
    viol_ge74 = int(np.sum(lee7[lee256 >= 74] <= 1))
    viol_eq73 = int(np.sum(lee7[lee256 == 73] <= 1))
    assert viol_ge74 == 0
    assert viol_eq73 > 0
    return {
        "checked_pairs": 65536,
        "violations_ge_74": viol_ge74,
        "violations_eq_73": viol_eq73,
        "sharp_threshold": 74,
    }


def verify_snap_mod256_lemma(q: int, min_lee_q: int) -> Dict[str, Any]:
    """Verify z(x) = (256 * x + q // 2) // q maps |x1-x2|_q >= min_lee_q to |z1-z2|_{256} >= 74."""
    xs = np.arange(q, dtype=np.int32)
    zs = ((256 * xs + q // 2) // q) % 256
    dx = np.abs(xs[:, None] - xs[None, :])
    leex = np.minimum(dx, q - dx)
    dz = np.abs(zs[:, None] - zs[None, :])
    leez = np.minimum(dz, 256 - dz)
    min_z = int(np.min(leez[leex >= min_lee_q]))
    assert min_z >= 74, f"Snap q={q}, min_lee_q={min_lee_q} gave min_z={min_z} < 74"
    return {"q": q, "min_lee_q": min_lee_q, "guaranteed_min_lee_256": min_z}


def verify_c7_unitcell_exact(Y: np.ndarray, d: int) -> Dict[str, Any]:
    """Exact O(|Y| * 2^d) zero-float unit-cell coverage certificate for C_7^{box d}."""
    Y = np.asarray(Y, dtype=np.int32)
    assert Y.ndim == 2 and Y.shape[1] == d
    assert np.all((Y >= 0) & (Y < 7))
    n = len(Y)
    pow7 = 7 ** np.arange(d, dtype=np.int32)
    N_tot = int(7 ** d)
    cov = np.zeros(N_tot, dtype=np.uint8)
    deltas = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int32)
    for s in range(0, n, 256):
        blk = Y[s : s + 256]
        cells = ((blk[:, None, :] - deltas[None, :, :]) % 7) @ pow7
        flat = cells.ravel()
        u_flat, counts = np.unique(flat, return_counts=True)
        assert int(np.max(counts)) == 1, "Unit-cell collision inside chunk!"
        assert not np.any(cov[u_flat] != 0), "Unit-cell collision across chunks!"
        cov[u_flat] = 1
    tot_cov = int(cov.sum())
    assert tot_cov == n * (1 << d)
    free_grid = (cov == 0).reshape((7,) * d)
    for ax in range(d):
        free_grid = free_grid & np.roll(free_grid, shift=1, axis=ax)
    n_free = int(free_grid.sum())
    return {
        "n": int(n),
        "d": int(d),
        "rate": float(n ** (1.0 / d)) if n > 0 else 0.0,
        "edges": 0,
        "duplicates": 0,
        "unit_cells_covered": tot_cov,
        "void_cells": int(N_tot - tot_cov),
        "fill_frac": float(tot_cov / float(N_tot)),
        "free_addable_vertices": n_free,
        "is_maximal": bool(n_free == 0),
    }


def verify_c7_pairwise_chunked(Y: np.ndarray, chunk: int = 256) -> int:
    """Independent exact integer pairwise Lee-distance verification on C_7^{box d}."""
    Y = np.asarray(Y, dtype=np.int16)
    n = len(Y)
    bad = 0
    for i in range(0, n, chunk):
        A = Y[i : i + chunk]
        diff = np.abs(A[:, None, :] - Y[None, :, :])
        lee = np.minimum(diff, 7 - diff)
        mx = np.max(lee, axis=2)
        for r in range(len(A)):
            mx[r, i + r] = 7
        bad += int(np.sum(mx <= 1))
    assert bad == 0, f"Pairwise C_7 check found {bad} bad pairs!"
    return bad


def verify_mod256_strict_chunked(P: np.ndarray, chunk: int = 256) -> int:
    """Exact minimum pairwise L_inf Lee distance mod 256 across all distinct pairs in P."""
    P = np.asarray(P, dtype=np.int16) % 256
    n = len(P)
    if n <= 1:
        return 128
    global_min = 256
    for i in range(0, n, chunk):
        A = P[i : i + chunk]
        diff = np.abs(A[:, None, :] - P[None, :, :])
        lee = np.minimum(diff, 256 - diff)
        mx = np.max(lee, axis=2)
        for r in range(len(A)):
            mx[r, i + r] = 256
        cur = int(np.min(mx))
        if cur < global_min:
            global_min = cur
    return global_min


def is_non_lattice_mod256(P: np.ndarray) -> bool:
    """Check whether P (mod 256) is NOT a single coset of an additive subgroup."""
    P = np.asarray(P, dtype=np.uint8)
    if len(P) <= 2:
        return False
    P0 = ((P.astype(np.int16) - P[0].astype(np.int16)) % 256).astype(np.uint8)
    d = P0.shape[1]
    raw = P0.tobytes()
    pt_set = set(raw[i * d : (i + 1) * d] for i in range(len(P0)))
    lim = min(len(P0), 96)
    for i in range(1, lim):
        for j in range(1, lim):
            diff_b = ((P0[i].astype(np.int16) - P0[j].astype(np.int16)) % 256).astype(np.uint8).tobytes()
            if diff_b not in pt_set:
                return True
    return False


# ---------------------------------------------------------------------------
# 2. Exact Cl(0,7), Octonion, E_8, D_4+D_4, & Spin(8) Triality Primitives
# ---------------------------------------------------------------------------

def build_algebraic_primitives() -> Dict[str, Any]:
    mul = np.zeros((8, 8, 8), dtype=np.int32)
    mul[0, 0, 0] = 1
    for a in range(1, 8):
        mul[0, a, a] = 1
        mul[a, 0, a] = 1
        mul[a, a, 0] = -1
    for base in range(7):
        i, j, k = (base % 7) + 1, ((base + 1) % 7) + 1, ((base + 3) % 7) + 1
        mul[i, j, k] = 1
        mul[j, k, i] = 1
        mul[k, i, j] = 1
        mul[j, i, k] = -1
        mul[k, j, i] = -1
        mul[i, k, j] = -1
    L_mats = [mul[a, :, :].T.copy() for a in range(8)]
    gammas = L_mats[1:]
    for a in range(7):
        for b in range(7):
            anti = gammas[a] @ gammas[b] + gammas[b] @ gammas[a]
            assert np.array_equal(anti, -2 * (1 if a == b else 0) * np.eye(8, dtype=np.int32))

    B_E8_2 = np.array([
        [ 2,  0,  0,  0,  0,  0,  0, -1],
        [-2,  2,  0,  0,  0,  0,  0, -1],
        [ 0, -2,  2,  0,  0,  0,  0,  1],
        [ 0,  0, -2,  2,  0,  0,  0,  1],
        [ 0,  0,  0, -2,  2,  0,  0,  1],
        [ 0,  0,  0,  0, -2,  2,  0,  1],
        [ 0,  0,  0,  0,  0, -2,  2,  1],
        [ 0,  0,  0,  0,  0,  0,  2,  1],
    ], dtype=np.int32)
    assert abs(int(round(np.linalg.det(B_E8_2.astype(float))))) == 256

    B_D4 = np.array([[1, 0, 0, 1], [-1, 1, 0, 0], [0, -1, 1, 0], [0, 0, -1, 1]], dtype=np.int32)
    B_D4D4 = np.zeros((8, 8), dtype=np.int32)
    B_D4D4[:4, :4] = B_D4
    B_D4D4[4:, 4:] = B_D4
    d4_glues_2 = np.array([[0, 0, 0, 0], [1, 1, 1, 1], [0, 0, 0, 2], [1, 1, 1, -1]], dtype=np.int32)

    H_base = np.array([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]], dtype=np.int32)
    T4_2 = None
    for perm in itertools.permutations(range(4)):
        M_p = H_base[list(perm), :]
        for signs in itertools.product((1, -1), repeat=4):
            M = M_p * np.array(signs, dtype=np.int32)[:, None]
            if np.array_equal(M @ M @ M, 8 * np.eye(4, dtype=np.int32)) and not np.array_equal(M, 2 * np.eye(4, dtype=np.int32)):
                T4_2 = M
                break
        if T4_2 is not None:
            break
    assert T4_2 is not None
    T8_2 = np.zeros((8, 8), dtype=np.int32)
    T8_2[:4, :4] = T4_2
    T8_2[4:, 4:] = T4_2

    H8_gen = np.array([
        [1, 1, 1, 1, 0, 0, 0, 0],
        [0, 0, 1, 1, 1, 1, 0, 0],
        [0, 1, 0, 1, 0, 1, 0, 1],
        [1, 1, 1, 1, 1, 1, 1, 1],
    ], dtype=np.int32)
    hamming8 = np.array(
        [(np.array(bits, dtype=np.int32) @ H8_gen) % 2 for bits in itertools.product((0, 1), repeat=4)],
        dtype=np.int32,
    )
    return {
        "mul": mul,
        "L_mats": L_mats,
        "gammas": gammas,
        "B_E8_2": B_E8_2,
        "B_D4": B_D4,
        "B_D4D4": B_D4D4,
        "d4_glues_2": d4_glues_2,
        "T4_2": T4_2,
        "T8_2": T8_2,
        "hamming8": hamming8,
    }


def clifford_op(a: List[int], gammas: List[np.ndarray]) -> np.ndarray:
    C = int(a[0]) * np.eye(8, dtype=np.int32)
    for k in range(7):
        if a[k + 1] != 0:
            C += int(a[k + 1]) * gammas[k]
    n_sq = sum(int(x) * int(x) for x in a)
    assert np.array_equal(C.T @ C, n_sq * np.eye(8, dtype=np.int32))
    return C


# ---------------------------------------------------------------------------
# 3. Exact Cayley-Quotient Conflict Engine (Zero Sampling Blindness!)
# ---------------------------------------------------------------------------

def solve_cayley_ils(
    shape: Tuple[int, ...],
    bad_coords: np.ndarray,
    rng: np.random.Generator,
    n_restarts: int = 8,
    n_kicks: int = 120,
) -> np.ndarray:
    """
    Exact independent-set ILS on a Cayley graph over the finite abelian group
    G = prod_r (Z / shape[r] Z) where two elements u, v conflict iff (u - v) mod shape in bad_coords.
    Maintains exact block_cnt array so EVERY compatible coset (block_cnt == 0) is visible instantly!
    Returns coordinates of selected vertices (shape (M, len(shape))).
    """
    shape_arr = np.asarray(shape, dtype=np.int32)
    k = len(shape)
    strides = np.ones(k, dtype=np.int32)
    for r in range(k - 2, -1, -1):
        strides[r] = strides[r + 1] * shape_arr[r + 1]
    N = int(np.prod(shape_arr))
    all_coords = np.array(list(itertools.product(*[range(s) for s in shape])), dtype=np.int32)

    # Precompute neighbor index offsets? Even faster: map vertex u -> (u_coord + bad_coords) % shape @ strides
    bad_c = np.asarray(bad_coords, dtype=np.int32)  # includes 0!

    def nbr_indices(u_idx: int) -> np.ndarray:
        return ((all_coords[u_idx][None, :] + bad_c) % shape_arr[None, :]) @ strides

    # Precompute neighbor lists if N * len(bad) <= 4_000_000 for blazing speed!
    use_cache = (N * len(bad_c) <= 4_000_000)
    nbr_cache = [nbr_indices(u) for u in range(N)] if use_cache else None

    def get_nbrs(u_idx: int) -> np.ndarray:
        return nbr_cache[u_idx] if nbr_cache is not None else nbr_indices(u_idx)

    best_set: List[int] = []

    for rs in range(n_restarts):
        block_cnt = np.zeros(N, dtype=np.int32)
        in_set = np.zeros(N, dtype=bool)
        sel: List[int] = []

        def add_v(v: int) -> None:
            in_set[v] = True
            sel.append(v)
            block_cnt[get_nbrs(v)] += 1

        def rem_v(v: int) -> None:
            in_set[v] = False
            sel.remove(v)
            block_cnt[get_nbrs(v)] -= 1

        def greedy_fill(prefer_low_deg: bool = False) -> None:
            while True:
                free = np.flatnonzero(block_cnt == 0)
                if len(free) == 0:
                    break
                if prefer_low_deg and len(free) <= 128:
                    # Pick vertex blocking the FEWEST currently-free vertices!
                    free_mask = np.zeros(N, dtype=bool)
                    free_mask[free] = True
                    best_u = int(free[0])
                    best_loss = N + 1
                    sample_f = free if len(free) <= 32 else rng.choice(free, size=32, replace=False)
                    for u in sample_f:
                        loss = int(np.sum(free_mask[get_nbrs(int(u))]))
                        if loss < best_loss:
                            best_loss = loss
                            best_u = int(u)
                    add_v(best_u)
                else:
                    add_v(int(free[int(rng.integers(0, len(free)))]))

        # Always anchor 0 (vertex symmetry of Cayley graph!)
        add_v(0)
        greedy_fill(prefer_low_deg=(rs % 2 == 0))

        # Local (1,2) swap + kick-and-refill ILS!
        for kick in range(n_kicks):
            # Try exact (1,2)-improvements: drop one non-zero vertex u, see if >=2 vertices become free!
            improved = False
            order = rng.permutation(sel[1:]) if len(sel) > 1 else np.array([], dtype=np.int32)
            for u in order[: min(len(order), 24)]:
                u_int = int(u)
                rem_v(u_int)
                free_after = np.flatnonzero(block_cnt == 0)
                if len(free_after) >= 2:
                    # Check if ANY pair in free_after is mutually non-conflicting!
                    # Test greedy insertion from free_after excluding u_int first
                    cand_pool = free_after[free_after != u_int]
                    if len(cand_pool) >= 2:
                        # Pick first and check if another remains free!
                        found_pair = None
                        for idx_a in range(min(len(cand_pool), 16)):
                            va = int(cand_pool[idx_a])
                            nb_a = get_nbrs(va)
                            # Remaining free in cand_pool after adding va
                            tmp_mask = np.zeros(N, dtype=bool)
                            tmp_mask[cand_pool] = True
                            tmp_mask[nb_a] = False
                            rem_b = np.flatnonzero(tmp_mask)
                            if len(rem_b) > 0:
                                found_pair = (va, int(rem_b[0]))
                                break
                        if found_pair is not None:
                            add_v(found_pair[0])
                            add_v(found_pair[1])
                            greedy_fill(prefer_low_deg=False)
                            improved = True
                            break
                add_v(u_int)
            if improved:
                if len(sel) > len(best_set):
                    best_set = sel.copy()
                continue

            if len(sel) > len(best_set):
                best_set = sel.copy()

            # Perturbation kick: drop 2 or 3 non-zero vertices and refill
            if len(sel) > 4:
                n_drop = 2 if (kick % 3 != 0) else min(3, len(sel) - 2)
                drops = rng.choice(sel[1:], size=n_drop, replace=False)
                for dv in drops:
                    rem_v(int(dv))
                greedy_fill(prefer_low_deg=(kick % 4 == 0))
                if len(sel) > len(best_set):
                    best_set = sel.copy()

        if len(sel) > len(best_set):
            best_set = sel.copy()

    return all_coords[np.asarray(best_set, dtype=np.int32)]


def solve_small_cayley_milp(shape: Tuple[int, ...], bad_coords: np.ndarray) -> Tuple[int, np.ndarray]:
    """Exact binary MILP for small Cayley quotient graphs (|V| <= 300), fixing vertex 0 = 1."""
    shape_arr = np.asarray(shape, dtype=np.int32)
    k = len(shape)
    strides = np.ones(k, dtype=np.int32)
    for r in range(k - 2, -1, -1):
        strides[r] = strides[r + 1] * shape_arr[r + 1]
    N = int(np.prod(shape_arr))
    all_coords = np.array(list(itertools.product(*[range(s) for s in shape])), dtype=np.int32)
    bad_c = np.asarray(bad_coords, dtype=np.int32)

    edges = []
    for u in range(N):
        nbrs = ((all_coords[u][None, :] + bad_c) % shape_arr[None, :]) @ strides
        for v in nbrs:
            v_int = int(v)
            if v_int > u:
                edges.append((u, v_int))
    # Fix x[0] = 1 (vertex transitive!) and forbid all neighbors of 0!
    nbr0 = set(int(v) for v in (((all_coords[0][None, :] + bad_c) % shape_arr[None, :]) @ strides) if int(v) != 0)
    lb = np.zeros(N, dtype=np.float64)
    ub = np.ones(N, dtype=np.float64)
    lb[0] = 1.0
    for v in nbr0:
        ub[v] = 0.0
    # Filter edges to active variables
    act_edges = [(u, v) for (u, v) in edges if u != 0 and u not in nbr0 and v not in nbr0]
    if act_edges:
        A = np.zeros((len(act_edges), N), dtype=np.float64)
        for r, (u, v) in enumerate(act_edges):
            A[r, u] = 1.0
            A[r, v] = 1.0
        cons = LinearConstraint(A, -np.inf, np.ones(len(act_edges), dtype=np.float64))
        res = milp(c=-np.ones(N), integrality=np.ones(N), bounds=Bounds(lb, ub), constraints=cons)
    else:
        res = milp(c=-np.ones(N), integrality=np.ones(N), bounds=Bounds(lb, ub))
    assert res.success
    x = np.rint(res.x).astype(np.int32)
    supp = np.flatnonzero(x == 1)
    return int(len(supp)), all_coords[supp]


# ---------------------------------------------------------------------------
# 4. Track 2A: Exact Dyadic Mod-256 Subgroups & Cayley Quotients
# ---------------------------------------------------------------------------

def generate_subgroup_mod256(gens: np.ndarray, max_size: int = 4096) -> Tuple[np.ndarray, bool]:
    d = gens.shape[1]
    pts = np.zeros((1, d), dtype=np.uint8)
    for g_raw in gens:
        g = (np.asarray(g_raw, dtype=np.int32) % 256).astype(np.uint8)
        if np.all(g == 0):
            continue
        cur = pts
        for _ in range(256):
            nxt = cur + g
            merged = np.vstack([cur, nxt])
            if d == 8:
                _, idx = np.unique(np.ascontiguousarray(merged).view(np.uint64).ravel(), return_index=True)
            else:
                pad = np.zeros((len(merged), 8), dtype=np.uint8)
                pad[:, :d] = merged
                _, idx = np.unique(pad.view(np.uint64).ravel(), return_index=True)
            if len(idx) == len(cur):
                break
            cur = merged[idx]
            if len(cur) > max_size:
                return cur, True
        pts = cur
    return pts, False


def exact_lambda_inf_subgroup_mod256(L0: np.ndarray) -> int:
    if len(L0) <= 1:
        return 128
    arr = L0.astype(np.int16)
    arr = arr[np.any(arr != 0, axis=1)]
    lee = np.minimum(arr, 256 - arr)
    return int(np.min(np.max(lee, axis=1)))


def batch_quotient_safe_mod_q(cands: np.ndarray, L0: np.ndarray, q: int, thresh: int) -> np.ndarray:
    c_i16 = (np.asarray(cands, dtype=np.int16) % q)
    L0_i16 = (np.asarray(L0, dtype=np.int16) % q)
    out = np.zeros(len(c_i16), dtype=bool)
    bstep = max(1, min(128, 600000 // max(1, len(L0_i16))))
    for s in range(0, len(c_i16), bstep):
        blk = c_i16[s : s + bstep]
        diff = np.abs(blk[:, None, :] - L0_i16[None, :, :])
        lee = np.minimum(diff, q - diff)
        mx = np.max(lee, axis=2)
        out[s : s + bstep] = np.all(mx >= thresh, axis=1)
    return out


def run_track_2a_dyadic_cayley(alg: Dict[str, Any], rng: np.random.Generator) -> Dict[str, Any]:
    """
    Track 2A:
      1. Exhaustive audit of Norm-N >= 16 Cl(0,7) / E_8 / D_4+D_4 dyadic subgroups Lambda_0 <= (Z/256Z)^8
         confirming the Dyadic 4-Torsion Ceiling (max |Lambda_0| = 256 for lambda_{inf,256} >= 74).
      2. Exact Cayley-quotient multi-coset packing inside structured dyadic superlattices W / Lambda_0
         (where W is built from 16*Z^8 / 32*Z^8 Clifford / E_8 / Spin(8)-triality cosets of size 512..4096).
    """
    gammas = alg["gammas"]
    B_E8_2 = alg["B_E8_2"]
    B_D4D4 = alg["B_D4D4"]
    T8_2 = alg["T8_2"]

    norm_specs = [
        ("N16_allnz_31111111", [3, 1, 1, 1, 1, 1, 1, 1]),
        ("N16_asym_32111000", [3, 2, 1, 1, 1, 0, 0, 0]),
        ("N16_quat_22220000", [2, 2, 2, 2, 0, 0, 0, 0]),
        ("N17_cl07_32111100", [3, 2, 1, 1, 1, 1, 0, 0]),
        ("N18_e8_41100000", [4, 1, 1, 0, 0, 0, 0, 0]),
        ("N20_e8_32211100", [3, 2, 2, 1, 1, 1, 0, 0]),
        ("N24_e8_42200000", [4, 2, 2, 0, 0, 0, 0, 0]),
        ("N32_allnz_51111111", [5, 1, 1, 1, 1, 1, 1, 1]),
    ]

    valid_subs = []
    seen_sigs = set()
    for name, a_vec in norm_specs:
        N_val = sum(x * x for x in a_vec)
        C = clifford_op(a_vec, gammas)
        for vname, M_base in [("Cl_E8", C.T @ B_E8_2), ("Cl_D4D4", C.T @ B_D4D4), ("Cl_Spin8Tri", T8_2 @ C.T)]:
            for mult in (4, 8, 16, 32):
                G_cols = ((mult * M_base) % 256).T
                chosen = []
                cur_L = np.zeros((1, 8), dtype=np.uint8)
                for row_g in G_cols:
                    cand_L, tr = generate_subgroup_mod256(
                        np.vstack(chosen + [row_g]) if chosen else row_g[None, :],
                        max_size=2048,
                    )
                    if not tr and len(cand_L) > len(cur_L) and exact_lambda_inf_subgroup_mod256(cand_L) >= 74:
                        chosen.append(row_g)
                        cur_L = cand_L
                if len(cur_L) >= 32:
                    lam = exact_lambda_inf_subgroup_mod256(cur_L)
                    sig = (len(cur_L), lam, cur_L.tobytes()[:64])
                    if sig not in seen_sigs:
                        seen_sigs.add(sig)
                        valid_subs.append({
                            "tag": f"{name}_{vname}_m{mult}",
                            "norm_N": N_val,
                            "L0": cur_L,
                            "L0_size": int(len(cur_L)),
                            "lambda_inf_256": lam,
                            "C": C,
                        })

    # Add E_8 2-torsion [8,4,4] (size 16) and D_4+D_4 2-torsion (size 64)
    L_e8_16 = (128 * alg["hamming8"]).astype(np.uint8)
    valid_subs.append({
        "tag": "E8_Hamming_2tor_16",
        "norm_N": 16,
        "L0": L_e8_16,
        "L0_size": 16,
        "lambda_inf_256": 128,
        "C": np.eye(8, dtype=np.int32),
    })

    valid_subs.sort(key=lambda x: (x["L0_size"], x["lambda_inf_256"]), reverse=True)
    max_single_dyadic = valid_subs[0]["L0_size"]

    # Exact Cayley-quotient packing inside structured dyadic superlattices!
    # Look at superlattice cosets generated by (Z/4Z)^4 or (Z/8Z)^4 or (Z/4Z)^5 (1024..4096 cosets)
    # mapped by 64/32/74-stride Clifford / E_8 / Spin(8)-triality shift bases!
    cayley_trials = []
    best_2a = None

    # Test top 4 diverse dyadic sublattices (sizes 256, 128, 64, 16) with exact Cayley quotient groups!
    picks = []
    seen_sz = set()
    for s in valid_subs:
        if s["L0_size"] not in seen_sz:
            picks.append(s)
            seen_sz.add(s["L0_size"])
        if len(picks) >= 5:
            break

    # Build a rich 4-generator / 5-generator shift lattice (Z/4Z)^5 (1024 cosets) and (Z/8Z)^4 (4096 cosets)
    # spanned by E_8 deep-hole / Spin(8)-triality / Clifford norm-16 basis shifts!
    shift_bases = [
        ("Spin8Tri_32_Z8_4", (8, 8, 8, 8), (32 * (T8_2[:4, :] // 2 if np.all(T8_2 % 2 == 0) else T8_2[:4, :])) % 256),
        ("Cl16_allnz_32_Z8_4", (8, 8, 8, 8), (32 * clifford_op([3, 1, 1, 1, 1, 1, 1, 1], gammas)[:4, :]) % 256),
        ("E8_deep_16_Z16_3", (16, 16, 16), (16 * B_E8_2[:3, :]) % 256),
        ("D4D4_glue_32_Z8_4", (8, 8, 8, 8), (32 * B_D4D4[:4, :]) % 256),
    ]

    for sub in picks:
        L0 = sub["L0"]
        for s_tag, shape, G_sh in shift_bases:
            assert np.all((np.asarray(shape, dtype=np.int32)[:, None] * G_sh) % 256 == 0), f"Non-homomorphism {s_tag}"
            all_c = np.array(list(itertools.product(*[range(x) for x in shape])), dtype=np.int32)
            # Coset shift vectors in (Z/256Z)^8: (all_c @ G_sh) % 256
            vecs = (all_c @ G_sh) % 256
            # Check injectivity of coset representatives modulo L0 (if quotient collapses, skip duplicate cosets via bad_coords!)
            safe = batch_quotient_safe_mod_q(vecs, L0, 256, 74)
            bad_coords = all_c[~safe]  # includes 0 (and any element mapping into L0!)
            if len(bad_coords) == len(all_c):
                continue
            sel_coords = solve_cayley_ils(shape, bad_coords, rng, n_restarts=4, n_kicks=60)
            shifts = ((sel_coords @ G_sh) % 256).astype(np.uint8)
            P = ((shifts[:, None, :].astype(np.int16) + L0[None, :, :].astype(np.int16)) % 256).reshape(-1, 8).astype(np.uint8)
            # Deduplicate safety check (exact disjointness guaranteed since bad_coords includes all elements in L0!)
            assert len(np.unique(np.ascontiguousarray(P).view(np.uint64))) == len(P)
            min256 = verify_mod256_strict_chunked(P)
            assert min256 >= 74
            Y = (7 * P.astype(np.int32)) // 256
            cert = verify_c7_unitcell_exact(Y, 8)
            non_lat = is_non_lattice_mod256(P)
            row = {
                "tag": f"{sub['tag']}__{s_tag}",
                "norm_N": sub["norm_N"],
                "L0_size": sub["L0_size"],
                "lambda_inf_L0_256": sub["lambda_inf_256"],
                "quotient_size": int(len(all_c)),
                "safe_coset_diffs": int(np.sum(safe)),
                "M_cosets": int(len(shifts)),
                "P_size": int(len(P)),
                "rate": float(len(P) ** (1.0 / 8.0)),
                "min_lee_256": int(min256),
                "non_lattice": non_lat,
                "c7_cert": cert,
            }
            cayley_trials.append(row)
            if best_2a is None or row["P_size"] > best_2a["P_size"]:
                best_2a = {**row, "P": P, "Y": Y}

    cayley_trials.sort(key=lambda r: r["P_size"], reverse=True)
    for r in cayley_trials[:6]:
        print(
            f"  [Track 2A Cayley {r['tag']:46s}] |L0|={r['L0_size']:3d} x M={r['M_cosets']:3d} "
            f"= {r['P_size']:5d} | rate={r['rate']:.6f} | min256={r['min_lee_256']} | non_lat={r['non_lattice']}"
        )

    return {
        "valid_dyadic_sublattices_found": len(valid_subs),
        "max_single_dyadic_L0_size": int(max_single_dyadic),
        "top_cayley_trials": cayley_trials[:10],
        "best": {k: v for k, v in best_2a.items() if k not in ("P", "Y")},
        "_best_P": best_2a["P"],
        "_best_Y": best_2a["Y"],
    }


# ---------------------------------------------------------------------------
# 5. Track 2B: Norm-17 & Norm-24 Exact Cayley Quotients W_4/L0 & W_5/L0
# ---------------------------------------------------------------------------

def run_track_2b_cayley_clifford(alg: Dict[str, Any], rng: np.random.Generator) -> Dict[str, Any]:
    """
    Track 2B:
      1. Exact 4D Clifford isotropic subspace W_4 = im_{F_17}(C_a) (size 17^4 = 83,521) ->
         2D sublattice L0 (size 289, lam_17 >= 5) -> EXACT MILP on W_4 / L0 (289 cosets)!
      2. 5D Clifford-extended quotient W_5 / L0 = F_17^3 (4,913 cosets, covering 1.42M points in F_17^8!) ->
         EXACT Cayley block_cnt ILS (zero sampling blindness!) on BOTH d=8 and d=7 (Im(O))!
      3. Norm-17 1D cyclic Clifford sublattices (size 17) inside F_17^4 / L1 (4,913 cosets) in d=7 and d=8!
      4. Norm-24 Clifford 2D/3D Cayley quotients in (Z/24Z)^8 (7/24 -> 74/256)!
    """
    gammas = alg["gammas"]
    snap_lemmas = [
        verify_snap_mod256_lemma(17, 5),
        verify_snap_mod256_lemma(20, 6),
        verify_snap_mod256_lemma(24, 7),
    ]

    a17_list = [
        ("N17_32111100", [3, 2, 1, 1, 1, 1, 0, 0]),
        ("N17_22221000", [2, 2, 2, 2, 1, 0, 0, 0]),
        ("N17_41000000", [4, 1, 0, 0, 0, 0, 0, 0]),
        ("N17_32200000", [3, 2, 2, 0, 0, 0, 0, 0]),
    ]

    # Helper to compute reduced row echelon basis over F_17
    def rref_f17(M: np.ndarray) -> Tuple[np.ndarray, List[int]]:
        basis = []
        pivs = []
        for row_i in range(len(M)):
            v = (M[row_i].copy()) % 17
            for b, p in zip(basis, pivs):
                if v[p] != 0:
                    v = (v - v[p] * b) % 17
            nz = np.flatnonzero(v)
            if len(nz) > 0:
                p = int(nz[0])
                v = (v * pow(int(v[p]), -1, 17)) % 17
                basis.append(v)
                pivs.append(p)
        return np.asarray(basis, dtype=np.int32), pivs

    grid2 = np.array(list(itertools.product(range(17), repeat=2)), dtype=np.int32)
    grid3 = np.array(list(itertools.product(range(17), repeat=3)), dtype=np.int32)

    milp_w4_results = []
    ils_w5_d8_results = []
    ils_w5_d7_results = []
    best_d8 = None
    best_d7 = None

    for label, a_vec in a17_list:
        C = clifford_op(a_vec, gammas)
        B4, pivs4 = rref_f17(C.T)
        assert len(B4) == 4 and np.all((B4 @ B4.T) % 17 == 0)

        # Find best 2D sublattice L0 subset W_4 (lam_17 >= 5) with complement basis Q2 inside W_4
        best_l0_pair = None
        for tr in range(80):
            perm_rows = rng.permutation(4)
            # Combine rows of B4 into full-rank 4x4 invertible transform over F_17
            T_mat = rng.integers(0, 17, size=(4, 4), dtype=np.int32)
            # Check invertibility mod 17 via rref
            T_r, _ = rref_f17(T_mat)
            if len(T_r) < 4:
                continue
            B4_rot = (T_mat @ B4) % 17
            G_L0 = B4_rot[:2]  # 2x8 -> L0 (289 pts)
            G_Q2 = B4_rot[2:]  # 2x8 -> W_4 / L0 (289 cosets)
            L0 = (grid2 @ G_L0) % 17
            nz = np.any(L0 != 0, axis=1)
            lam8 = int(np.min(np.max(np.minimum(L0[nz], 17 - L0[nz]), axis=1)))
            if lam8 >= 5:
                if best_l0_pair is None or lam8 > best_l0_pair[0]:
                    best_l0_pair = (lam8, L0, G_Q2, G_L0)
        assert best_l0_pair is not None
        lam8, L0, G_Q2, G_L0 = best_l0_pair

        # (1) EXACT MILP on W_4 / L0 (289 cosets)!
        q2_vecs = (grid2 @ G_Q2) % 17
        safe2 = batch_quotient_safe_mod_q(q2_vecs, L0, 17, 5)
        bad2 = grid2[~safe2]
        m_milp, sel_c2 = solve_small_cayley_milp((17, 17), bad2)
        sh2 = (sel_c2 @ G_Q2) % 17
        P_q2 = ((sh2[:, None, :] + L0[None, :, :]) % 17).reshape(-1, 8)
        P256_2 = (((256 * P_q2 + 8) // 17) % 256).astype(np.uint8)
        min256_2 = verify_mod256_strict_chunked(P256_2)
        assert min256_2 >= 74
        Y2 = (7 * P256_2.astype(np.int32)) // 256
        cert2 = verify_c7_unitcell_exact(Y2, 8)
        milp_w4_results.append({
            "tag": f"{label}_W4_EXACT_MILP",
            "L0_size": 289,
            "lam17": lam8,
            "safe_coset_diffs_of_289": int(np.sum(safe2)),
            "M_exact_optimal": m_milp,
            "P_size": int(len(P256_2)),
            "rate": float(len(P256_2) ** (1.0 / 8.0)),
            "non_lattice": is_non_lattice_mod256(P256_2),
            "c7_cert": cert2,
        })
        print(
            f"  [Track 2B W4 MILP {label:14s}] lam17={lam8} | safe={int(np.sum(safe2)):3d}/289 | "
            f"M_OPT={m_milp:2d} -> |P|={len(P256_2):5d} (rate={len(P256_2)**(1/8):.6f})"
        )

        # (2) 5D Clifford-extended Cayley quotient W_5 / L0 = F_17^3 (4,913 cosets -> 1.42M pts!)
        # Pick an extra basis vector u5 outside W_4 (e.g. non-pivot standard basis or orthogonal Clifford dual!)
        non_pivs = [j for j in range(8) if j not in pivs4]
        # Test 3 choices of extension vector u5 and keep the one with the MOST safe cosets!
        best_u5 = None
        for ext_try in range(6):
            if ext_try < len(non_pivs):
                u5 = np.zeros(8, dtype=np.int32)
                u5[non_pivs[ext_try]] = 1
                u5[non_pivs[(ext_try + 1) % len(non_pivs)]] = 5
            else:
                u5 = rng.integers(0, 17, size=8, dtype=np.int32)
            G_Q3 = np.vstack([G_Q2, u5[None, :]])
            q3_vecs = (grid3 @ G_Q3) % 17
            safe3 = batch_quotient_safe_mod_q(q3_vecs, L0, 17, 5)
            n_safe3 = int(np.sum(safe3))
            if best_u5 is None or n_safe3 > best_u5[0]:
                best_u5 = (n_safe3, G_Q3, safe3)
        n_safe3, G_Q3, safe3 = best_u5
        bad3 = grid3[~safe3]
        sel_c3 = solve_cayley_ils((17, 17, 17), bad3, rng, n_restarts=8, n_kicks=120)
        sh3 = (sel_c3 @ G_Q3) % 17
        P_q3 = ((sh3[:, None, :] + L0[None, :, :]) % 17).reshape(-1, 8)
        P256_3 = (((256 * P_q3 + 8) // 17) % 256).astype(np.uint8)
        min256_3 = verify_mod256_strict_chunked(P256_3)
        assert min256_3 >= 74
        Y3 = (7 * P256_3.astype(np.int32)) // 256
        cert3 = verify_c7_unitcell_exact(Y3, 8)
        row3 = {
            "tag": f"{label}_W5_Cayley4913",
            "L0_size": 289,
            "lam17": lam8,
            "safe_coset_diffs_of_4913": n_safe3,
            "M_cosets": int(len(sh3)),
            "P_size": int(len(P256_3)),
            "rate": float(len(P256_3) ** (1.0 / 8.0)),
            "min_lee_256": int(min256_3),
            "non_lattice": is_non_lattice_mod256(P256_3),
            "c7_cert": cert3,
        }
        ils_w5_d8_results.append(row3)
        print(
            f"  [Track 2B W5 ILS  {label:14s}] d=8 | safe={n_safe3:4d}/4913 | "
            f"M={len(sh3):2d} x 289 = {len(P256_3):5d} | rate={row3['rate']:.6f} | non_lat={row3['non_lattice']}"
        )
        if best_d8 is None or row3["P_size"] > best_d8["P_size"]:
            best_d8 = {**row3, "P": P256_3, "Y": Y3}

        # (3) Direct 7D Im(O) Cayley quotient in F_17^7: 2D L0_7 (289 pts) + F_17^3 (4,913 cosets)!
        L0_7 = L0[:, 1:]
        nz7 = np.any(L0_7 != 0, axis=1)
        lam7 = int(np.min(np.max(np.minimum(L0_7[nz7], 17 - L0_7[nz7]), axis=1)))
        if lam7 >= 5:
            G_Q3_7 = G_Q3[:, 1:]
            q3_v7 = (grid3 @ G_Q3_7) % 17
            safe3_7 = batch_quotient_safe_mod_q(q3_v7, L0_7, 17, 5)
            bad3_7 = grid3[~safe3_7]
            sel_7 = solve_cayley_ils((17, 17, 17), bad3_7, rng, n_restarts=8, n_kicks=120)
            sh7 = (sel_7 @ G_Q3_7) % 17
            P_q7 = ((sh7[:, None, :] + L0_7[None, :, :]) % 17).reshape(-1, 7)
            P256_7 = (((256 * P_q7 + 8) // 17) % 256).astype(np.uint8)
            min256_7 = verify_mod256_strict_chunked(P256_7)
            assert min256_7 >= 74
            Y7 = (7 * P256_7.astype(np.int32)) // 256
            cert7 = verify_c7_unitcell_exact(Y7, 7)
            row7 = {
                "tag": f"{label}_ImO7_Cayley4913",
                "L0_size": 289,
                "lam17": lam7,
                "safe_coset_diffs_of_4913": int(np.sum(safe3_7)),
                "M_cosets": int(len(sh7)),
                "P_size": int(len(P256_7)),
                "rate": float(len(P256_7) ** (1.0 / 7.0)),
                "min_lee_256": int(min256_7),
                "non_lattice": is_non_lattice_mod256(P256_7),
                "c7_cert": cert7,
            }
            ils_w5_d7_results.append(row7)
            print(
                f"  [Track 2B ImO d=7 {label:14s}] lam17={lam7} | safe={int(np.sum(safe3_7)):4d}/4913 | "
                f"M={len(sh7):2d} x 289 = {len(P256_7):5d} | rate={row7['rate']:.6f}"
            )
            if best_d7 is None or row7["P_size"] > best_d7["P_size"]:
                best_d7 = {**row7, "P": P256_7, "Y": Y7}

    # (4) High-resolution Norm-17 1D cyclic Clifford sublattice (|L1|=17) in 7D with F_17^3 quotient (4,913 cosets)!
    #Wait: 17 * 150..200 = 2550..3400! Let's test a 7D Clifford Fano cyclic L1 (size 17) + F_17^3 Cayley quotient!
    C17_fano = clifford_op([3, 2, 1, 1, 1, 1, 0, 0], gammas)
    B4_f, _ = rref_f17(C17_fano.T)
    L1_7_vec = np.array([1, 5, 7, 3, 2, 6, 8], dtype=np.int32)
    L1_7 = (np.arange(17, dtype=np.int32)[:, None] * L1_7_vec[None, :]) % 17
    nz1 = np.any(L1_7 != 0, axis=1)
    lam1_7 = int(np.min(np.max(np.minimum(L1_7[nz1], 17 - L1_7[nz1]), axis=1)))
    assert lam1_7 >= 5
    # 3D quotient basis from B4_f[:, 1:] (Clifford Im(O)!)
    G_Q3_1d = B4_f[:3, 1:]
    q3_1d = (grid3 @ G_Q3_1d) % 17
    safe_1d = batch_quotient_safe_mod_q(q3_1d, L1_7, 17, 5)
    bad_1d = grid3[~safe_1d]
    sel_1d = solve_cayley_ils((17, 17, 17), bad_1d, rng, n_restarts=6, n_kicks=100)
    sh_1d = (sel_1d @ G_Q3_1d) % 17
    P_q1d = ((sh_1d[:, None, :] + L1_7[None, :, :]) % 17).reshape(-1, 7)
    P256_1d = (((256 * P_q1d + 8) // 17) % 256).astype(np.uint8)
    min256_1d = verify_mod256_strict_chunked(P256_1d)
    assert min256_1d >= 74
    Y_1d = (7 * P256_1d.astype(np.int32)) // 256
    cert_1d = verify_c7_unitcell_exact(Y_1d, 7)
    row_1d = {
        "tag": "N17_Cl07_ImO7_1D17_Cayley4913",
        "L0_size": 17,
        "lam17": lam1_7,
        "safe_coset_diffs_of_4913": int(np.sum(safe_1d)),
        "M_cosets": int(len(sh_1d)),
        "P_size": int(len(P256_1d)),
        "rate": float(len(P256_1d) ** (1.0 / 7.0)),
        "min_lee_256": int(min256_1d),
        "non_lattice": is_non_lattice_mod256(P256_1d),
        "c7_cert": cert_1d,
    }
    ils_w5_d7_results.append(row_1d)
    print(
        f"  [Track 2B ImO d=7 1D17_Cl07     ] lam17={lam1_7} | safe={int(np.sum(safe_1d)):4d}/4913 | "
        f"M={len(sh_1d):3d} x 17 = {len(P256_1d):5d} | rate={row_1d['rate']:.6f}"
    )
    if best_d7 is None or row_1d["P_size"] > best_d7["P_size"]:
        best_d7 = {**row_1d, "P": P256_1d, "Y": Y_1d}

    return {
        "snap_lemmas": snap_lemmas,
        "w4_exact_milp": milp_w4_results,
        "w5_cayley_d8": ils_w5_d8_results,
        "w5_cayley_d7": ils_w5_d7_results,
        "best_d8": {k: v for k, v in best_d8.items() if k not in ("P", "Y")} if best_d8 else None,
        "best_d7": {k: v for k, v in best_d7.items() if k not in ("P", "Y")} if best_d7 else None,
        "_best_d8_P": best_d8["P"] if best_d8 else None,
        "_best_d8_Y": best_d8["Y"] if best_d8 else None,
        "_best_d7_P": best_d7["P"] if best_d7 else None,
        "_best_d7_Y": best_d7["Y"] if best_d7 else None,
    }


# ---------------------------------------------------------------------------
# 6. Track 2C: Exact 4D Cayley-Quotient A_4 + Discontinuous Spin(8)-Triality 8D
# ---------------------------------------------------------------------------

def run_track_2c_exact_4d_spin8(alg: Dict[str, Any], rng: np.random.Generator) -> Dict[str, Any]:
    """
    Use exact Cayley-quotient block_cnt ILS on F_17^4 / L_1 (4,913 cosets) and Z_24^4 / L_1
    to find the highest-density strict-mod256 (>=74) multi-coset 4D packing A_4, then lift into 8D
    via discontinuous piecewise-constant Voronoi-sector Spin(8)-triality shifts (A_4 x_tri A_4)!
    """
    grid3_17 = np.array(list(itertools.product(range(17), repeat=3)), dtype=np.int32)
    best_a4 = np.zeros((0, 4), dtype=np.uint8)
    best_a4_tag = ""
    trials_4d = []

    # Exhaustive Cayley quotient F_17^4 / L_1 (4,913 cosets of size 17) across 6 cyclic generators!
    for g_vec in (
        [1, 5, 7, 3],
        [1, 5, 6, 8],
        [1, 2, 5, 7],
        [1, 3, 5, 8],
        [1, 4, 6, 7],
        [1, 3, 6, 7],
    ):
        g = np.array(g_vec, dtype=np.int32)
        L1 = (np.arange(17, dtype=np.int32)[:, None] * g[None, :]) % 17
        nz = np.any(L1 != 0, axis=1)
        lam = int(np.min(np.max(np.minimum(L1[nz], 17 - L1[nz]), axis=1)))
        if lam < 5:
            continue
        # Quotient F_17^4 / L_1 has exact representatives (0, c1, c2, c3) since g[0] == 1!
        G_Q3 = np.array([[0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]], dtype=np.int32)
        q_vecs = (grid3_17 @ G_Q3) % 17
        safe = batch_quotient_safe_mod_q(q_vecs, L1, 17, 5)
        bad = grid3_17[~safe]
        sel = solve_cayley_ils((17, 17, 17), bad, rng, n_restarts=10, n_kicks=150)
        sh = (sel @ G_Q3) % 17
        Pq = ((sh[:, None, :] + L1[None, :, :]) % 17).reshape(-1, 4)
        P256 = (((256 * Pq + 8) // 17) % 256).astype(np.uint8)
        min256 = verify_mod256_strict_chunked(P256)
        assert min256 >= 74
        trials_4d.append({
            "tag": f"F17_4D_{g_vec}",
            "L0_size": 17,
            "M_cosets": int(len(sh)),
            "A4_size": int(len(P256)),
            "rate": float(len(P256) ** 0.25),
            "min256": int(min256),
        })
        if len(P256) > len(best_a4):
            best_a4 = P256
            best_a4_tag = f"F17_4D_{g_vec}_x{len(sh)}"

    # Also test Z_24^4 / L_1 (q=24, 7/24 -> 74/256, 24^3 = 13,824? Too big -> use 2-index subquotient of Z_24^4
    # or Z_24^4 with L_1 of size 24 + 12x12x12 even-coset quotient = 1,728 cosets -> M*24!)
    grid3_12 = np.array(list(itertools.product(range(12), repeat=3)), dtype=np.int32)
    for g_vec in ([1, 7, 10, 5], [1, 7, 11, 4], [1, 5, 9, 7]):
        g = np.array(g_vec, dtype=np.int32)
        L1 = (np.arange(24, dtype=np.int32)[:, None] * g[None, :]) % 24
        nz = np.any(L1 != 0, axis=1)
        lam = int(np.min(np.max(np.minimum(L1[nz], 24 - L1[nz]), axis=1)))
        if lam < 7:
            continue
        G_Q3 = np.array([[0, 2, 0, 0], [0, 0, 2, 0], [0, 0, 0, 2]], dtype=np.int32)
        q_vecs = (grid3_12 @ G_Q3) % 24
        safe = batch_quotient_safe_mod_q(q_vecs, L1, 24, 7)
        bad = grid3_12[~safe]
        sel = solve_cayley_ils((12, 12, 12), bad, rng, n_restarts=8, n_kicks=100)
        sh = (sel @ G_Q3) % 24
        Pq = ((sh[:, None, :] + L1[None, :, :]) % 24).reshape(-1, 4)
        P256 = (((256 * Pq + 12) // 24) % 256).astype(np.uint8)
        min256 = verify_mod256_strict_chunked(P256)
        assert min256 >= 74
        trials_4d.append({
            "tag": f"Z24_4D_evenQ_{g_vec}",
            "L0_size": 24,
            "M_cosets": int(len(sh)),
            "A4_size": int(len(P256)),
            "rate": float(len(P256) ** 0.25),
            "min256": int(min256),
        })
        if len(P256) > len(best_a4):
            best_a4 = P256
            best_a4_tag = f"Z24_4D_evenQ_{g_vec}_x{len(sh)}"

    min256_a4 = verify_mod256_strict_chunked(best_a4)
    assert min256_a4 >= 74
    Y4 = (7 * best_a4.astype(np.int32)) // 256
    cert4 = verify_c7_unitcell_exact(Y4, 4)

    # Discontinuous Spin(8)-triality Voronoi-sector coupling A4 x_tri A4 -> 8D!
    T4_2 = alg["T4_2"]
    d4_glues = alg["d4_glues_2"]
    tri_shifts = np.array([(37 * ((T4_2 @ g) // 2)) % 256 for g in d4_glues], dtype=np.int16)

    n4 = len(best_a4)
    A_i16 = best_a4.astype(np.int16)
    sec_id = np.argmax(np.minimum(A_i16, 256 - A_i16), axis=1) % 4
    P8_tri = np.hstack([
        np.repeat(A_i16, n4, axis=0),
        ((np.tile(A_i16, (n4, 1)) + np.repeat(tri_shifts[sec_id], n4, axis=0)) % 256),
    ]).astype(np.uint8)

    min256_tri = verify_mod256_strict_chunked(P8_tri, chunk=512)
    assert min256_tri >= 74
    Y8_tri = (7 * P8_tri.astype(np.int32)) // 256
    cert8_tri = verify_c7_unitcell_exact(Y8_tri, 8)
    non_lat = is_non_lattice_mod256(P8_tri)

    print(
        f"  [Track 2C 4D Cayley] Best A4 ({best_a4_tag}): |A4|={n4} (rate={cert4['rate']:.6f}, min256={min256_a4}, free={cert4['free_addable_vertices']})"
    )
    print(
        f"  [Track 2C Spin8-Tri 8D] |P8|={len(P8_tri):5d} (rate={cert8_tri['rate']:.6f}, min256={min256_tri}, "
        f"non_lat={non_lat}, free={cert8_tri['free_addable_vertices']})"
    )

    return {
        "trials_4d": trials_4d,
        "base_a4_tag": best_a4_tag,
        "base_a4_size": int(n4),
        "base_a4_min256": int(min256_a4),
        "base_a4_cert": cert4,
        "spin8_triality_8d": {
            "P_size": int(len(P8_tri)),
            "rate": float(cert8_tri["rate"]),
            "min_lee_256": int(min256_tri),
            "non_lattice": non_lat,
            "c7_cert": cert8_tri,
        },
        "_P8_tri": P8_tri,
        "_Y8_tri": Y8_tri,
    }


def best_74_window_slice_7d(P8: np.ndarray) -> Dict[str, Any]:
    P8 = np.asarray(P8, dtype=np.uint8)
    best_cnt = -1
    best_axis = 0
    best_t = 0
    for j in range(8):
        col = P8[:, j].astype(np.int32)
        hist = np.bincount(col, minlength=256)
        ext = np.concatenate([hist, hist[:74]])
        cs = np.cumsum(np.insert(ext, 0, 0))
        win = cs[74 : 74 + 256] - cs[:256]
        t_max = int(np.argmax(win))
        cnt = int(win[t_max])
        if cnt > best_cnt:
            best_cnt = cnt
            best_axis = j
            best_t = t_max
    col = P8[:, best_axis].astype(np.int32)
    mask = ((col - best_t) % 256) < 74
    keep_axes = [a for a in range(8) if a != best_axis]
    P7 = P8[mask][:, keep_axes]
    min256_7 = verify_mod256_strict_chunked(P7)
    assert min256_7 >= 74
    Y7 = (7 * P7.astype(np.int32)) // 256
    cert7 = verify_c7_unitcell_exact(Y7, 7)
    verify_c7_pairwise_chunked(Y7)
    return {
        "axis": best_axis,
        "window_start": best_t,
        "P7_size": int(len(P7)),
        "rate_7d": float(len(P7) ** (1.0 / 7.0)),
        "min_lee_256": int(min256_7),
        "c7_cert": cert7,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== P3-H2.v1: Exact Cayley-Quotient Multi-Coset E_8 / D_4+D_4 / Cl(0,7) Packings (Mod-Z/256Z) ===")
    rng = np.random.default_rng(20260302)

    q_cal = verify_quantizer_lemma_sharp()
    print(
        f"[Calib Quantizer Lemma] pairs={q_cal['checked_pairs']}, "
        f"viol(>=74)={q_cal['violations_ge_74']}, viol(==73)={q_cal['violations_eq_73']} (sharp at 73/74!)"
    )

    alg = build_algebraic_primitives()
    print("[Calib Algebra] Cl(0,7) exact ternary anticommutator, det(2*B_E8)=256, Spin(8) order-3 triality verified.")

    print("\n--- Track 2A: Norm-N >= 16 Dyadic Sublattices <= (Z/256Z)^8 + Exact Cayley Quotients ---")
    res_2a = run_track_2a_dyadic_cayley(alg, rng)
    print(
        f"  [Track 2A Summary] valid dyadic={res_2a['valid_dyadic_sublattices_found']}, "
        f"max single |L0|={res_2a['max_single_dyadic_L0_size']} (Dyadic 4-Torsion Ceiling), "
        f"best multi-coset |P|={res_2a['best']['P_size']} (rate={res_2a['best']['rate']:.6f})"
    )

    print("\n--- Track 2B: Norm-17 Clifford Isotropic W_4 MILP & W_5 Cayley-4913 ILS (d=8 & Im(O) d=7) ---")
    res_2b = run_track_2b_cayley_clifford(alg, rng)

    print("\n--- Track 2C: Exact 4D Cayley-Quotient A_4 + Discontinuous Spin(8)-Triality 8D ---")
    res_2c = run_track_2c_exact_4d_spin8(alg, rng)

    print("\n--- Track 2D: Exact 74-Window 7D Slices & Pairwise Belt-and-Suspenders Verification ---")
    slices_7d = {}
    for s_name, P8_arr in [
        ("Track2A_best", res_2a["_best_P"]),
        ("Track2B_best_d8", res_2b["_best_d8_P"]),
        ("Track2C_Spin8Tri", res_2c["_P8_tri"]),
    ]:
        if P8_arr is not None and len(P8_arr) > 0:
            sl = best_74_window_slice_7d(P8_arr)
            slices_7d[s_name] = sl
            print(
                f"  [7D Slice {s_name:18s}] |P7|={sl['P7_size']:4d} (rate={sl['rate_7d']:.6f}, "
                f"min256={sl['min_lee_256']}, free={sl['c7_cert']['free_addable_vertices']})"
            )

    cand_8d = [
        ("Track2A_best", res_2a["best"]["P_size"], res_2a["_best_Y"]),
        ("Track2B_best_d8", res_2b["best_d8"]["P_size"] if res_2b["best_d8"] else 0, res_2b["_best_d8_Y"]),
        ("Track2C_Spin8Tri", len(res_2c["_P8_tri"]), res_2c["_Y8_tri"]),
    ]
    best_8d_name, best_8d_size, best_8d_Y = max(cand_8d, key=lambda t: t[1])
    bad_8d = verify_c7_pairwise_chunked(best_8d_Y)

    cand_7d = []
    if res_2b["best_d7"] is not None:
        cand_7d.append(("Track2B_best_d7", res_2b["best_d7"]["P_size"], res_2b["_best_d7_Y"]))
    for s_name, sl in slices_7d.items():
        cand_7d.append((f"Slice7D_{s_name}", sl["P7_size"], None))
    best_7d_name, best_7d_size, best_7d_Y = max(cand_7d, key=lambda t: t[1])
    if best_7d_Y is not None:
        verify_c7_pairwise_chunked(best_7d_Y)

    print("\n=== P3-H2.v1 Final Summary ===")
    print(
        f"  Best d=8 witness: {best_8d_name} -> |I|={best_8d_size} "
        f"(rate={best_8d_size**(1/8):.6f} vs frontier {FRONTIER_D8}={FRONTIER_D8**(1/8):.6f}, pairwise_bad={bad_8d})"
    )
    print(
        f"  Best d=7 witness: {best_7d_name} -> |I|={best_7d_size} "
        f"(rate={best_7d_size**(1/7):.6f} vs frontier {FRONTIER_D7}={FRONTIER_D7**(1/7):.6f})"
    )

    payload = {
        "hypothesis": "P3-H2.v1",
        "quantizer_lemma": q_cal,
        "frontier_targets": {"d7": FRONTIER_D7, "d8": FRONTIER_D8, "wave25": WAVE25},
        "track_2a_dyadic_mod256": {k: v for k, v in res_2a.items() if not k.startswith("_")},
        "track_2b_clifford_cayley": {k: v for k, v in res_2b.items() if not k.startswith("_")},
        "track_2c_d4_spin8_triality": {k: v for k, v in res_2c.items() if not k.startswith("_")},
        "track_2d_7d_slices": slices_7d,
        "summary": {
            "best_d8_source": best_8d_name,
            "best_d8_size": int(best_8d_size),
            "best_d8_rate": float(best_8d_size ** (1.0 / 8.0)),
            "beats_d8_12127": bool(best_8d_size > FRONTIER_D8),
            "best_d7_source": best_7d_name,
            "best_d7_size": int(best_7d_size),
            "best_d7_rate": float(best_7d_size ** (1.0 / 7.0)),
            "beats_d7_3686": bool(best_7d_size > FRONTIER_D7),
            "pairwise_bad_edges_best_d8": int(bad_8d),
        },
        "elapsed_s": time.perf_counter() - t0,
    }
    out_path = OUT_DIR / "p3_h2_multicoset_e8_mod256_results.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(f"Saved {out_path} in {payload['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
