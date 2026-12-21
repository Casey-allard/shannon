#!/usr/bin/env python3
"""
p4_w07 — d=6 non-function-graph / chiral-coset perturbation of C_7^{boxtimes 6} M=1,109.

Tests four distinct CPU-only SA / min-conflict tabu perturbation regimes starting from
the read-only Stage 22 pure function-graph record witness_wa_d6_func_1109.txt (M=1,109):
  - Regime A: Unconstrained non-function-graph release (breaking ax=5 max_fiber=1)
  - Regime B: Chiral-coset perturbation (breaking baseline inversion center t* and chi* coset lock)
  - Regime C: Combined non-function-graph + strict chiral (|S cap (-S)| = 0) perturbation
  - Regime D: Direct M=1,110 fixed-cardinality min-conflict tabu probe (with doubleton/chiral kicks)

Outputs:
  - output.json (structured results, exact verification, chirality & 6D FFT metrics)
  - best_witness.txt (overall best verified IS, one 6-tuple per line)
  - best_nonfunc_witness.txt (best verified IS with max_fiber >= 2 on ALL 6 axes)
  - best_chiral_witness.txt (best verified strictly chiral IS with |S cap (-S)| == 0)
"""
from __future__ import annotations

import json
import math
import time
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np

D = 6
Q = 7
N = Q ** D  # 117,649
P7 = np.array([Q ** k for k in range(D)], dtype=np.int32)
P7_REV = np.array([Q ** (D - 1 - k) for k in range(D)], dtype=np.int32)
DELTAS = np.array([dt for dt in product((-1, 0, 1), repeat=D) if any(dt)], dtype=np.int32)  # (728, 6)
DEG = DELTAS.shape[0]  # 728

COS_PI_7 = math.cos(math.pi / 7.0)
VARTHETA_C7 = 7.0 * COS_PI_7 / (1.0 + COS_PI_7)
GAMMA = np.array(
    [
        1.0,
        2.0 * COS_PI_7 - 1.0,
        1.0 / (2.0 * COS_PI_7 + 1.0),
        0.0,
        0.0,
        1.0 / (2.0 * COS_PI_7 + 1.0),
        2.0 * COS_PI_7 - 1.0,
    ],
    dtype=np.float64,
)

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[6]
BASELINE_PATH = (
    REPO_ROOT / "research/02_discovery_stages/stage22/cycle1/witness_wa_d6_func_1109.txt"
)


def coords_to_idx(pts: np.ndarray) -> np.ndarray:
    """Base-7 row-major index: p[0]*7^5 + ... + p[5]. Matches numpy (7,)*6 ravel order."""
    return (pts @ P7_REV).astype(np.int32)


def idx_to_coords(idx: np.ndarray) -> np.ndarray:
    arr = np.asarray(idx, dtype=np.int32)
    out = np.empty((arr.size, D), dtype=np.int32)
    rem = arr.copy()
    for k in range(D - 1, -1, -1):
        out[:, k] = rem % Q
        rem //= Q
    return out


def build_base_coords() -> np.ndarray:
    return idx_to_coords(np.arange(N, dtype=np.int32))


BASE_COORDS = build_base_coords()
# Precompute shifted coordinate lookup table for instant neighbor computation:
# For a vertex v with coords c (6,), ((c + DELTAS) % 7) @ P7_REV gives its 728 neighbors.
# Also precompute antipodal map -v mod 7 for every v in [0, N).
ANTIPODE = coords_to_idx((Q - BASE_COORDS) % Q)


def neighbors_of(v: int) -> np.ndarray:
    c = BASE_COORDS[v]
    return ((c[None, :] + DELTAS) % Q) @ P7_REV


def antipode_with_shift(v: int, t: np.ndarray) -> int:
    c = (t - BASE_COORDS[v]) % Q
    return int(c @ P7_REV)


def load_baseline() -> np.ndarray:
    pts = []
    with BASELINE_PATH.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if line:
                pts.append([int(x) for x in line.split()])
    arr = np.array(pts, dtype=np.int32)
    assert arr.shape[1] == D
    return coords_to_idx(arr)


def verify_independent_set(verts: np.ndarray) -> dict:
    """Exact independent check of uniqueness and zero conflicts in C_7^{boxtimes 6}."""
    vlist = np.asarray(verts, dtype=np.int32)
    uniq = np.unique(vlist)
    duplicates = int(vlist.size - uniq.size)
    # Check pairwise using neighborhood occupancy array (exact, O(M * 728)).
    occ = np.zeros(N, dtype=np.uint8)
    occ[uniq] = 1
    conflicts = 0
    for u in uniq:
        nb = neighbors_of(int(u))
        conflicts += int(np.sum(occ[nb]))
    assert conflicts % 2 == 0
    edges = conflicts // 2
    # Double-check a direct coordinate assertion on conflicts == 0 by checking
    # all coordinates in [0, 6].
    coords = BASE_COORDS[uniq]
    in_range = bool(np.all((coords >= 0) & (coords < Q)))
    return {
        "size": int(uniq.size),
        "duplicates": duplicates,
        "edges": edges,
        "in_range": in_range,
        "valid": (duplicates == 0 and edges == 0 and in_range),
    }


def gf7_rank(rows: list[tuple[int, ...]]) -> int:
    """Exact rank over F_7 via Gaussian elimination."""
    mat = [[x % Q for x in r] for r in rows]
    if not mat:
        return 0
    nrows = len(mat)
    ncols = len(mat[0])
    rank = 0
    for col in range(ncols):
        pivot = None
        for r in range(rank, nrows):
            if mat[r][col] % Q != 0:
                pivot = r
                break
        if pivot is None:
            continue
        mat[rank], mat[pivot] = mat[pivot], mat[rank]
        inv = pow(mat[rank][col], Q - 2, Q)
        mat[rank] = [(x * inv) % Q for x in mat[rank]]
        for r in range(nrows):
            if r != rank and mat[r][col] != 0:
                fac = mat[r][col]
                mat[r] = [(mat[r][c] - fac * mat[rank][c]) % Q for c in range(ncols)]
        rank += 1
        if rank == ncols:
            break
    return rank


def compute_metrics(
    verts: np.ndarray,
    baseline_set: set[int] | None = None,
    baseline_tstar: tuple[int, ...] = (0, 4, 0, 4, 5, 4),
) -> dict:
    """Compute exact verification, fiber/non-func, chirality, and 6D FFT metrics."""
    uniq = np.unique(np.asarray(verts, dtype=np.int32))
    M = int(uniq.size)
    ver = verify_independent_set(uniq)
    coords = BASE_COORDS[uniq]

    # Fiber profiles across all 6 axes
    axis_profiles = {}
    max_fibers = []
    doubletons = []
    triples = []
    pure_func_axes = []
    for ax in range(D):
        cols = [k for k in range(D) if k != ax]
        keys = [tuple(int(row[c]) for c in cols) for row in coords]
        fib = Counter(keys)
        hist = dict(sorted(Counter(fib.values()).items()))
        mf = max(hist.keys()) if hist else 0
        max_fibers.append(int(mf))
        doubletons.append(int(hist.get(2, 0)))
        triples.append(int(hist.get(3, 0)))
        if mf == 1:
            pure_func_axes.append(ax)
        axis_profiles[f"ax{ax}"] = {
            "num_fibers": int(len(fib)),
            "max_fiber": int(mf),
            "hist": {str(k): int(v) for k, v in hist.items()},
        }

    # Exact 6D indicator & FFT
    arr = np.zeros((Q,) * D, dtype=np.float64)
    arr.ravel()[uniq] = 1.0
    F = np.fft.fftn(arr)
    absF2 = np.abs(F) ** 2
    P = absF2 / float(M)
    xhat = np.abs(F) / float(M)

    # Product gamma weight
    gprod = GAMMA.copy()
    for _ in range(D - 1):
        gprod = np.multiply.outer(gprod, GAMMA)

    # Precompute index masks (fast for (7,)*6 = 117,649)
    idx_grid = np.indices((Q,) * D, dtype=np.int8)
    wh = np.sum(idx_grid != 0, axis=0)
    blov = np.sum((idx_grid == 1) | (idx_grid == 2) | (idx_grid == 5) | (idx_grid == 6), axis=0)
    in_B0 = np.all((idx_grid == 0) | (idx_grid == 3) | (idx_grid == 4), axis=0) & (wh > 0)

    deltas = {}
    for k in range(D + 1):
        deltas[f"Delta_{k}"] = float(np.sum(gprod[wh == k] * P[wh == k]))
    delta_sum_non_dc = sum(deltas[f"Delta_{k}"] for k in range(1, D + 1))
    delta_gap_err = abs(delta_sum_non_dc - (VARTHETA_C7 ** D - M))

    non_dc_mask = wh > 0
    non_dc_parseval = float(np.sum(P[non_dc_mask]))
    expected_non_dc = float(N - M)
    b0_mass = float(np.sum(xhat[in_B0] ** 2))
    b0_frac = float(np.sum(P[in_B0]) / non_dc_parseval)

    wh_stats = {}
    for w in range(1, D + 1):
        m = wh == w
        wh_stats[f"w{w}"] = {
            "parseval_frac": float(np.sum(P[m]) / non_dc_parseval),
            "max_abs_xhat": float(np.max(xhat[m])),
        }
    blov_stats = {}
    for b in range(D + 1):
        m = (blov == b) & non_dc_mask
        blov_stats[f"b{b}"] = {
            "parseval_frac": float(np.sum(P[m]) / non_dc_parseval) if np.any(m) else 0.0,
            "max_abs_xhat": float(np.max(xhat[m])) if np.any(m) else 0.0,
        }

    # Top 12 non-DC modes
    flat_xhat = xhat.ravel().copy()
    flat_xhat[0] = 0.0
    top_indices = np.argsort(flat_xhat)[::-1][:12]
    top_modes = []
    for ti in top_indices:
        chi = tuple(int(x) for x in np.unravel_index(int(ti), (Q,) * D))
        top_modes.append(
            {
                "chi": list(chi),
                "abs_xhat": float(flat_xhat[ti]),
                "w_H": int(wh[chi]),
                "b_Lov": int(blov[chi]),
            }
        )
    # F_7 rank of top 12 modes and of modes with |xhat| >= 0.30
    rank_top12 = gf7_rank([tuple(m["chi"]) for m in top_modes])
    heavy_030 = np.flatnonzero(flat_xhat >= 0.30)
    heavy_030_chis = [tuple(int(x) for x in np.unravel_index(int(ti), (Q,) * D)) for ti in heavy_030]
    rank_heavy_030 = gf7_rank(heavy_030_chis)

    # Heavy b_Lov == 1 modes (strictly single active Lovász coordinate or any B_0 padded?
    # Report both w_H == 1 and b_Lov == 1 max |xhat|!)
    top_chi = np.array(top_modes[0]["chi"], dtype=np.int32)
    cosets = (coords @ top_chi) % Q
    coset_hist = Counter(int(c) for c in cosets)
    coset_counts = [int(coset_hist.get(r, 0)) for r in range(Q)]
    max_3consec = max(sum(coset_counts[(r + j) % Q] for j in range(3)) for r in range(Q))

    # Residue histogram on ax=4 (the dominant 1D axis in baseline)
    ax4_counts = [int(np.sum(coords[:, 4] == r)) for r in range(Q)]

    # Exact chirality: |S cap (t - S)| for all t in Z_7^6 via FFT(arr)^2
    conv_sum_raw = np.fft.ifftn(F * F).real
    conv_sum = np.rint(conv_sum_raw).astype(np.int64)
    assert float(np.max(np.abs(conv_sum_raw - conv_sum))) < 1e-6, "FFT rounding error in conv_sum"
    origin_overlap = int(conv_sum[(0,) * D])
    max_inv_overlap = int(conv_sum.max())
    min_inv_overlap = int(conv_sum.min())
    max_t = tuple(int(x) for x in np.unravel_index(int(np.argmax(conv_sum)), (Q,) * D))
    baseline_t_overlap = int(conv_sum[baseline_tstar])

    # Double-check origin overlap directly
    vset = set(int(v) for v in uniq)
    origin_overlap_direct = sum(1 for v in vset if int(ANTIPODE[v]) in vset)
    assert origin_overlap == origin_overlap_direct

    # Exact additive energy E_add = sum_d r_{S-S}(d)^2
    r_diff_raw = np.fft.ifftn(absF2).real
    r_diff = np.rint(r_diff_raw).astype(np.int64)
    assert float(np.max(np.abs(r_diff_raw - r_diff))) < 1e-6, "FFT rounding error in r_diff"
    e_add = int(np.sum(r_diff * r_diff))
    e_add_norm = float(e_add / (M ** 3))
    e_add_random = float((M ** 4 / N + M ** 2) / (M ** 3))
    non_dc_l4 = float(np.sum(xhat[non_dc_mask] ** 4))

    diff_info = None
    if baseline_set is not None:
        overlap = len(vset & baseline_set)
        diff_info = {
            "overlap_with_baseline": int(overlap),
            "sym_diff_with_baseline": int(len(vset ^ baseline_set)),
            "added": int(len(vset - baseline_set)),
            "removed": int(len(baseline_set - vset)),
        }

    return {
        "verification": ver,
        "size": M,
        "is_pure_function_graph": len(pure_func_axes) > 0,
        "pure_function_axes": pure_func_axes,
        "max_fibers": max_fibers,
        "doubletons": doubletons,
        "triples": triples,
        "axis_profiles": axis_profiles,
        "ax4_residue_counts": ax4_counts,
        "chirality": {
            "origin_antipodal_overlap": origin_overlap,
            "is_strictly_chiral_origin": (origin_overlap == 0),
            "baseline_center_overlap": baseline_t_overlap,
            "baseline_center_t": list(baseline_tstar),
            "max_inversion_overlap": max_inv_overlap,
            "max_inversion_t": list(max_t),
            "min_inversion_overlap": min_inv_overlap,
            "mean_inversion_overlap": float(M * M / N),
            "max_inversion_fraction": float(max_inv_overlap / M),
            "chiral_asymmetry_1_minus_max_frac": float(1.0 - max_inv_overlap / M),
        },
        "fft": {
            "vartheta_pow6": float(VARTHETA_C7 ** D),
            "deltas": deltas,
            "delta_sum_error": float(delta_gap_err),
            "non_dc_parseval_error": float(abs(non_dc_parseval - expected_non_dc)),
            "B0_mass": b0_mass,
            "B0_parseval_frac": b0_frac,
            "max_abs_xhat_non_dc": float(np.max(flat_xhat)),
            "non_dc_L4_sum_xhat4": non_dc_l4,
            "additive_energy": e_add,
            "additive_energy_over_M3": e_add_norm,
            "additive_energy_random_baseline": e_add_random,
            "additive_energy_ratio_vs_random": float(e_add_norm / e_add_random),
            "top_modes": top_modes,
            "gf7_rank_top12": int(rank_top12),
            "count_modes_ge_030": int(len(heavy_030_chis)),
            "gf7_rank_modes_ge_030": int(rank_heavy_030),
            "dominant_mode_coset_counts": coset_counts,
            "dominant_mode_max_3consec_frac": float(max_3consec / M),
            "by_hamming_weight": wh_stats,
            "by_lovasz_weight": blov_stats,
        },
        "diff_from_baseline": diff_info,
    }


class FastIndSetState:
    """Fast incremental conflict tracker for C_7^{boxtimes 6}."""

    def __init__(self, initial_verts: np.ndarray, chiral_shift: np.ndarray | None = None):
        self.in_s = np.zeros(N, dtype=np.bool_)
        self.conf = np.zeros(N, dtype=np.int16)
        self.verts: list[int] = []
        self.pos: dict[int, int] = {}
        self.chiral_shift = chiral_shift
        self.anti_map: np.ndarray | None = None
        if chiral_shift is not None:
            self.anti_map = coords_to_idx((chiral_shift[None, :] - BASE_COORDS) % Q)
        for v in initial_verts:
            self.add(int(v))

    def copy(self) -> "FastIndSetState":
        st = FastIndSetState.__new__(FastIndSetState)
        st.in_s = self.in_s.copy()
        st.conf = self.conf.copy()
        st.verts = self.verts.copy()
        st.pos = self.pos.copy()
        st.chiral_shift = None if self.chiral_shift is None else self.chiral_shift.copy()
        st.anti_map = self.anti_map  # immutable lookup
        return st

    def add(self, v: int) -> None:
        assert not self.in_s[v]
        self.in_s[v] = True
        self.pos[v] = len(self.verts)
        self.verts.append(v)
        nb = neighbors_of(v)
        self.conf[nb] += 1

    def remove(self, v: int) -> None:
        assert self.in_s[v]
        self.in_s[v] = False
        nb = neighbors_of(v)
        self.conf[nb] -= 1
        idx = self.pos.pop(v)
        last = self.verts.pop()
        if idx < len(self.verts):
            self.verts[idx] = last
            self.pos[last] = idx

    def is_chiral_allowed(self, v: int) -> bool:
        if self.anti_map is None:
            return True
        av = int(self.anti_map[v])
        if av == v:
            return False
        return not bool(self.in_s[av])

    def total_edges(self) -> int:
        if not self.verts:
            return 0
        return int(np.sum(self.conf[np.array(self.verts, dtype=np.int32)])) // 2

    def greedy_fill(self, rng: np.random.Generator, enforce_chiral: bool = False) -> int:
        added = 0
        while True:
            free = np.flatnonzero((self.conf == 0) & (~self.in_s))
            if free.size == 0:
                break
            if enforce_chiral and self.anti_map is not None:
                av = self.anti_map[free]
                ok = (av != free) & (~self.in_s[av])
                free = free[ok]
                if free.size == 0:
                    break
            v = int(free[rng.integers(free.size)])
            self.add(v)
            added += 1
        return added

    def plateau_1swap(
        self,
        rng: np.random.Generator,
        max_steps: int = 2000,
        enforce_chiral: bool = False,
        prefer_nonfunc_ax5: bool = False,
    ) -> int:
        """
        1-out / greedy-in plateau search:
          Pick u in S, remove u; find all legal free vertices now unlocked (plus existing).
          If >=2 can be added greedily -> net +1!
          If 1 can be added -> random 1-swap walk (with preference for creating ax=5 doubletons).
        """
        improved = 0
        ax5_counts = Counter(int(v // Q) for v in self.verts) if prefer_nonfunc_ax5 else None
        for _ in range(max_steps):
            # First greedily fill if any free vertex exists
            if self.greedy_fill(rng, enforce_chiral=enforce_chiral) > 0:
                improved += 1
                if ax5_counts is not None:
                    ax5_counts = Counter(int(v // Q) for v in self.verts)
                continue
            # Pick a random vertex to remove (or prefer singleton on ax=5 if pushing non-func)
            u = self.verts[int(rng.integers(len(self.verts)))]
            if prefer_nonfunc_ax5 and ax5_counts is not None and ax5_counts[u // Q] >= 2 and rng.random() < 0.7:
                # Re-sample to avoid breaking existing doubletons
                u = self.verts[int(rng.integers(len(self.verts)))]
            self.remove(u)
            if ax5_counts is not None:
                ax5_counts[u // Q] -= 1
            nb_u = neighbors_of(u)
            cands = nb_u[(self.conf[nb_u] == 0) & (~self.in_s[nb_u])]
            if enforce_chiral and self.anti_map is not None and cands.size > 0:
                av = self.anti_map[cands]
                cands = cands[(av != cands) & (~self.in_s[av])]
            if cands.size == 0:
                # Restore u
                self.add(u)
                if ax5_counts is not None:
                    ax5_counts[u // Q] += 1
                continue
            # Try to find a non-adjacent pair in cands -> net +1!
            if cands.size >= 2:
                # Check if any pair in cands is non-adjacent (fast subsample if huge)
                if cands.size > 40:
                    cands_sub = rng.choice(cands, size=40, replace=False)
                else:
                    cands_sub = cands
                found_pair = None
                for i in range(cands_sub.size):
                    v1 = int(cands_sub[i])
                    if enforce_chiral and not self.is_chiral_allowed(v1):
                        continue
                    c1 = BASE_COORDS[v1]
                    for j in range(i + 1, cands_sub.size):
                        v2 = int(cands_sub[j])
                        if enforce_chiral and self.anti_map is not None:
                            if v2 == int(self.anti_map[v1]) or not self.is_chiral_allowed(v2):
                                continue
                        diff = np.abs(c1 - BASE_COORDS[v2])
                        dist = np.minimum(diff, Q - diff)
                        if int(dist.max()) >= 2:
                            found_pair = (v1, v2)
                            break
                    if found_pair is not None:
                        break
                if found_pair is not None:
                    v1, v2 = found_pair
                    self.add(v1)
                    self.add(v2)
                    if ax5_counts is not None:
                        ax5_counts[v1 // Q] += 1
                        ax5_counts[v2 // Q] += 1
                    improved += 1
                    continue
            # Otherwise take a 1-swap; prefer candidates creating ax=5 doubleton if requested
            if prefer_nonfunc_ax5 and ax5_counts is not None:
                dbl = [int(c) for c in cands if ax5_counts[int(c) // Q] >= 1 and int(c) != u]
                if dbl and rng.random() < 0.75:
                    w = dbl[int(rng.integers(len(dbl)))]
                else:
                    other = cands[cands != u]
                    w = int(other[rng.integers(other.size)]) if other.size > 0 else u
            else:
                other = cands[cands != u]
                if other.size > 0 and rng.random() < 0.9:
                    w = int(other[rng.integers(other.size)])
                else:
                    w = u
            self.add(w)
            if ax5_counts is not None:
                ax5_counts[w // Q] += 1
        return improved


def min_conflict_tabu_fixed_k(
    initial_verts: np.ndarray,
    target_k: int,
    max_iters: int,
    rng: np.random.Generator,
    enforce_chiral: bool = False,
    chiral_shift: np.ndarray | None = None,
    tabu_tenure: int = 18,
    prefer_doubleton_kick: bool = False,
) -> dict:
    """
    Fixed-cardinality min-conflict tabu search on C_7^{boxtimes 6}.
    If total_edges reaches 0, we have a valid IS of size target_k!
    """
    st = FastIndSetState(initial_verts, chiral_shift=chiral_shift)
    # Pad up to target_k using minimum-conflict vertices
    while len(st.verts) < target_k:
        cand_mask = ~st.in_s
        if enforce_chiral and st.anti_map is not None:
            # Exclude self-antipodal and antipodes of current S
            av = st.anti_map
            cand_mask &= (np.arange(N) != av) & (~st.in_s[av])
        cands = np.flatnonzero(cand_mask)
        min_c = int(np.min(st.conf[cands]))
        best = cands[st.conf[cands] == min_c]
        if prefer_doubleton_kick and len(st.verts) >= target_k - 1:
            ax5_occ = {int(v // Q) for v in st.verts}
            dbl = np.array([v for v in best if int(v // Q) in ax5_occ], dtype=np.int32)
            if dbl.size > 0:
                best = dbl
        v = int(best[rng.integers(best.size)])
        st.add(v)

    total_e = st.total_edges()
    best_e = total_e
    best_verts = np.array(st.verts, dtype=np.int32)
    tabu_add = np.zeros(N, dtype=np.int32)
    tabu_rem = np.zeros(N, dtype=np.int32)
    zero_hit_iter = None
    if total_e == 0:
        zero_hit_iter = 0

    for it in range(1, max_iters + 1):
        if total_e == 0:
            zero_hit_iter = it
            break
        v_arr = np.array(st.verts, dtype=np.int32)
        c_arr = st.conf[v_arr]
        conf_verts = v_arr[c_arr > 0]
        # Pick highest-conflict vertex (break ties randomly, avoid tabu_rem)
        max_c = int(np.max(st.conf[conf_verts]))
        high = conf_verts[st.conf[conf_verts] == max_c]
        non_tabu = high[tabu_rem[high] <= it]
        if non_tabu.size > 0:
            u = int(non_tabu[rng.integers(non_tabu.size)])
        else:
            u = int(high[rng.integers(high.size)])

        old_cu = int(st.conf[u])
        st.remove(u)
        total_e -= old_cu

        # Pick best replacement w (sample from low-conflict vertices + neighbors of u)
        # Fast exact global min over conf == 0 or 1 or 2!
        # Find minimum conf among non-members (respecting chiral if enforced)
        cand_pool = np.flatnonzero((~st.in_s) & (st.conf <= min(max_c, 2)))
        if enforce_chiral and st.anti_map is not None and cand_pool.size > 0:
            av = st.anti_map[cand_pool]
            cand_pool = cand_pool[(av != cand_pool) & (~st.in_s[av])]
        if cand_pool.size == 0:
            cand_pool = np.flatnonzero(~st.in_s)
            if enforce_chiral and st.anti_map is not None:
                av = st.anti_map[cand_pool]
                cand_pool = cand_pool[(av != cand_pool) & (~st.in_s[av])]

        # Filter tabu unless aspiration (would strictly improve best_e)
        min_w_c = int(np.min(st.conf[cand_pool]))
        best_cands = cand_pool[st.conf[cand_pool] == min_w_c]
        aspiration = (total_e + min_w_c) < best_e
        if not aspiration:
            nt = best_cands[tabu_add[best_cands] <= it]
            if nt.size > 0:
                best_cands = nt
            else:
                # Try next conf level up among non-tabu
                nt_all = cand_pool[tabu_add[cand_pool] <= it]
                if nt_all.size > 0:
                    m2 = int(np.min(st.conf[nt_all]))
                    best_cands = nt_all[st.conf[nt_all] == m2]
        # Avoid immediately re-adding u
        not_u = best_cands[best_cands != u]
        if not_u.size > 0:
            best_cands = not_u
        w = int(best_cands[rng.integers(best_cands.size)])

        new_cw = int(st.conf[w])
        st.add(w)
        total_e += new_cw

        tenure = tabu_tenure + int(rng.integers(10))
        tabu_add[u] = it + tenure
        tabu_rem[w] = it + tenure

        if total_e < best_e:
            best_e = total_e
            best_verts = np.array(st.verts, dtype=np.int32)
            if best_e == 0:
                zero_hit_iter = it
                break

    assert total_e == st.total_edges(), f"Edge tracker drift: {total_e} vs {st.total_edges()}"
    return {
        "target_k": int(target_k),
        "best_edges": int(best_e),
        "zero_hit_iter": zero_hit_iter,
        "iters": int(max_iters if zero_hit_iter is None else zero_hit_iter),
        "best_verts": best_verts,
    }


def simulated_annealing_is(
    initial_verts: np.ndarray,
    rng: np.random.Generator,
    n_steps: int = 8000,
    t_start: float = 1.6,
    t_end: float = 0.08,
    enforce_chiral: bool = False,
    chiral_shift: np.ndarray | None = None,
    doubleton_bonus_ax5: float = 0.0,
) -> tuple[np.ndarray, dict]:
    """
    Metropolis SA on legal independent sets using soft penalty objective:
      E(S) = -|S| - doubleton_bonus_ax5 * (# doubleton+ fibers on ax=5)
    Moves are exact 1-out / 0-1-2-in or random free insertion.
    """
    st = FastIndSetState(initial_verts, chiral_shift=chiral_shift)
    st.greedy_fill(rng, enforce_chiral=enforce_chiral)
    best_verts = np.array(st.verts, dtype=np.int32)
    best_size = len(st.verts)
    best_nonfunc_verts = None
    best_nonfunc_size = 0

    def fiber_score_ax5(verts_list: list[int]) -> int:
        c = Counter(v // Q for v in verts_list)
        return sum(1 for k in c.values() if k >= 2)

    cur_dbl = fiber_score_ax5(st.verts) if doubleton_bonus_ax5 > 0 else 0
    if doubleton_bonus_ax5 > 0 and cur_dbl > 0:
        best_nonfunc_verts = best_verts.copy()
        best_nonfunc_size = best_size

    accepted = 0
    proposed = 0
    for step in range(n_steps):
        frac = step / max(1, n_steps - 1)
        temp = t_start * ((t_end / t_start) ** frac)
        proposed += 1

        # Remove 1 vertex (or occasionally 2 for larger kicks)
        k_rem = 2 if (rng.random() < 0.15 and len(st.verts) > 10) else 1
        removed = []
        for _ in range(k_rem):
            u = st.verts[int(rng.integers(len(st.verts)))]
            st.remove(u)
            removed.append(u)

        # Greedily add as many legal free vertices as possible (random order)
        added = []
        # Check neighbors of removed + global free rarely
        cand_set: set[int] = set()
        for u in removed:
            nb = neighbors_of(u)
            fr = nb[(st.conf[nb] == 0) & (~st.in_s[nb])]
            for x in fr:
                cand_set.add(int(x))
        cands = list(cand_set)
        rng.shuffle(cands)
        for v in cands:
            if not st.in_s[v] and st.conf[v] == 0:
                if not enforce_chiral or st.is_chiral_allowed(v):
                    st.add(v)
                    added.append(v)
        # Rare global fill check if net negative
        if len(added) < len(removed) and rng.random() < 0.12:
            fr_all = np.flatnonzero((st.conf == 0) & (~st.in_s))
            if enforce_chiral and st.anti_map is not None and fr_all.size > 0:
                av = st.anti_map[fr_all]
                fr_all = fr_all[(av != fr_all) & (~st.in_s[av])]
            if fr_all.size > 0:
                v = int(fr_all[rng.integers(fr_all.size)])
                st.add(v)
                added.append(v)

        delta_size = len(added) - len(removed)
        new_dbl = fiber_score_ax5(st.verts) if doubleton_bonus_ax5 > 0 else 0
        delta_obj = float(delta_size) + doubleton_bonus_ax5 * float(new_dbl - cur_dbl)

        if delta_obj >= 0.0 or rng.random() < math.exp(delta_obj / max(temp, 1e-6)):
            accepted += 1
            cur_dbl = new_dbl
            if len(st.verts) > best_size:
                best_size = len(st.verts)
                best_verts = np.array(st.verts, dtype=np.int32)
            if doubleton_bonus_ax5 > 0 and cur_dbl > 0 and len(st.verts) > best_nonfunc_size:
                best_nonfunc_size = len(st.verts)
                best_nonfunc_verts = np.array(st.verts, dtype=np.int32)
        else:
            # Revert
            for v in reversed(added):
                st.remove(v)
            for u in reversed(removed):
                st.add(u)

    info = {
        "steps": n_steps,
        "accepted": accepted,
        "accept_rate": float(accepted / max(1, proposed)),
        "best_size": int(best_size),
        "best_nonfunc_size": int(best_nonfunc_size),
        "final_size": int(len(st.verts)),
    }
    return best_verts, info


def save_witness_txt(path: Path, verts: np.ndarray) -> None:
    coords = BASE_COORDS[np.sort(np.unique(np.asarray(verts, dtype=np.int32)))]
    with path.open("w", encoding="utf-8") as f:
        for row in coords:
            f.write(" ".join(str(int(x)) for x in row) + "\n")


def run_chiral_trim(verts: np.ndarray, shift: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Break every antipodal pair {v, shift - v} by keeping one randomly."""
    vset = set(int(v) for v in verts)
    anti = coords_to_idx((shift[None, :] - BASE_COORDS) % Q)
    kept = []
    seen = set()
    for v in sorted(vset):
        if v in seen:
            continue
        av = int(anti[v])
        if av == v:
            seen.add(v)
            continue
        if av in vset:
            if rng.random() < 0.5:
                kept.append(v)
            else:
                kept.append(av)
            seen.add(v)
            seen.add(av)
        else:
            kept.append(v)
            seen.add(v)
    return np.array(kept, dtype=np.int32)


def main() -> None:
    t0 = time.monotonic()
    rng = np.random.default_rng(20261220)

    baseline = load_baseline()
    baseline_set = set(int(v) for v in baseline)
    baseline_metrics = compute_metrics(baseline, baseline_set=None)
    assert baseline_metrics["verification"]["valid"], "Baseline witness failed verification!"
    tstar = np.array(baseline_metrics["chirality"]["max_inversion_t"], dtype=np.int32)
    chi_star = np.array(baseline_metrics["fft"]["top_modes"][0]["chi"], dtype=np.int32)

    all_verified_sets: list[tuple[str, np.ndarray, dict]] = []

    def record(tag: str, verts: np.ndarray) -> dict:
        m = compute_metrics(verts, baseline_set=baseline_set, baseline_tstar=tuple(int(x) for x in tstar))
        assert m["verification"]["valid"], f"{tag}: invalid IS!"
        all_verified_sets.append((tag, np.unique(np.asarray(verts, dtype=np.int32)), m))
        return m

    # ------------------------------------------------------------------
    # Regime A: Pure non-function-graph release (break ax=5 max_fiber=1)
    # ------------------------------------------------------------------
    t_a0 = time.monotonic()
    reg_a_runs = []
    # A1: Ruin 15% of vertices + SA with doubleton_bonus_ax5 (pushing out of func-graph)
    for trial, ruin_frac in enumerate((0.05, 0.12, 0.22)):
        st = FastIndSetState(baseline)
        n_drop = max(1, int(len(st.verts) * ruin_frac))
        drops = rng.choice(st.verts, size=n_drop, replace=False)
        for u in drops:
            st.remove(int(u))
        # Seed explicit ax=5 doubletons in free space if possible
        best_v, sa_info = simulated_annealing_is(
            np.array(st.verts, dtype=np.int32),
            rng,
            n_steps=4500,
            t_start=1.4,
            t_end=0.06,
            doubleton_bonus_ax5=0.45,
        )
        # Release with unbiased plateau 1-swap
        st_rel = FastIndSetState(best_v)
        st_rel.plateau_1swap(rng, max_steps=3500, prefer_nonfunc_ax5=True)
        verts_a = np.array(st_rel.verts, dtype=np.int32)
        m_a = record(f"A_nonfunc_trial{trial}_ruin{int(ruin_frac*100)}", verts_a)
        reg_a_runs.append({"tag": f"A_nonfunc_trial{trial}_ruin{int(ruin_frac*100)}", "sa": sa_info, "metrics": m_a})

    # A2: Forced doubleton injection on ax=5 + min-conflict repair at M=1,109 and M=1,110
    forced_a_results = []
    for k_dbl in (2, 5, 10):
        st = FastIndSetState(baseline)
        # Find vertices v NOT in S whose ax=5 fiber already contains a vertex of S and conf[v] is minimal
        ax5_fibers = {int(v // Q) for v in st.verts}
        non_s = np.flatnonzero(~st.in_s)
        dbl_cands = np.array([v for v in non_s if int(v // Q) in ax5_fibers], dtype=np.int32)
        order = np.argsort(st.conf[dbl_cands])
        injected_list = []
        for idx in order:
            if len(injected_list) >= k_dbl:
                break
            v = int(dbl_cands[idx])
            if not st.in_s[v]:
                st.add(v)
                injected_list.append(v)
        # Drop the highest-conflict ORIGINAL vertices so we keep the injected ax=5 doubletons at M=1,109
        injected_set = set(injected_list)
        while len(st.verts) > 1109:
            orig_verts = [v for v in st.verts if v not in injected_set]
            orig_arr = np.array(orig_verts, dtype=np.int32)
            worst_u = int(orig_arr[int(np.argmax(st.conf[orig_arr]))])
            st.remove(worst_u)
        cur_verts = np.array(st.verts, dtype=np.int32)
        # Repair to legal IS of size 1,109 by fixed-cardinality tabu
        tabu_res = min_conflict_tabu_fixed_k(
            cur_verts,
            target_k=1109,
            max_iters=3000,
            rng=rng,
            prefer_doubleton_kick=True,
        )
        rec = {
            "k_dbl_injected": k_dbl,
            "tabu_1109_best_edges": tabu_res["best_edges"],
            "tabu_1109_zero_iter": tabu_res["zero_hit_iter"],
        }
        if tabu_res["best_edges"] == 0:
            m_f = record(f"A_forced_dbl{k_dbl}_1109", tabu_res["best_verts"])
            rec["max_fiber_ax5"] = m_f["max_fibers"][5]
            rec["doubletons_ax5"] = m_f["doubletons"][5]
            rec["sym_diff"] = m_f["diff_from_baseline"]["sym_diff_with_baseline"]
        forced_a_results.append(rec)

    # A3: Direct plateau 1-swap release from exact M=1,109 encouraging ax=5 doubletons (NO ruin!)
    st_p = FastIndSetState(baseline)
    st_p.plateau_1swap(rng, max_steps=10000, prefer_nonfunc_ax5=True)
    m_p = record("A_plateau_from1109_nonfunc", np.array(st_p.verts, dtype=np.int32))
    reg_a_time = round(time.monotonic() - t_a0, 3)

    # ------------------------------------------------------------------
    # Regime B: Chiral-coset perturbation (break t* inversion center & chi* cosets)
    # ------------------------------------------------------------------
    t_b0 = time.monotonic()
    reg_b_runs = []

    # B1: Break exact origin antipodal pairs (|S cap (-S)| = 4 -> 0) and release freely
    trimmed_origin = run_chiral_trim(baseline, np.zeros(D, dtype=np.int32), rng)
    st_b1 = FastIndSetState(trimmed_origin, chiral_shift=np.zeros(D, dtype=np.int32))
    st_b1.greedy_fill(rng, enforce_chiral=True)
    best_b1, sa_b1 = simulated_annealing_is(
        np.array(st_b1.verts, dtype=np.int32),
        rng,
        n_steps=6000,
        t_start=1.3,
        t_end=0.05,
        enforce_chiral=True,
        chiral_shift=np.zeros(D, dtype=np.int32),
    )
    m_b1 = record("B_strict_chiral_origin_SA", best_b1)
    reg_b_runs.append({"tag": "B_strict_chiral_origin_SA", "sa": sa_b1, "metrics": m_b1})

    # B2: Break dominant approximate inversion center t* = (0,4,0,4,5,4) (598/1109!)
    trimmed_tstar = run_chiral_trim(baseline, tstar, rng)
    st_b2 = FastIndSetState(trimmed_tstar, chiral_shift=tstar)
    st_b2.greedy_fill(rng, enforce_chiral=True)
    best_b2, sa_b2 = simulated_annealing_is(
        np.array(st_b2.verts, dtype=np.int32),
        rng,
        n_steps=6000,
        t_start=1.5,
        t_end=0.05,
        enforce_chiral=True,
        chiral_shift=tstar,
    )
    m_b2 = record("B_break_tstar_strict_chiral_SA", best_b2)
    reg_b_runs.append({"tag": "B_break_tstar_strict_chiral_SA", "sa": sa_b2, "metrics": m_b2})

    # B3: Release B2 with NO chiral constraint (see if breaking t* unlocks a bigger basin!)
    st_b3 = FastIndSetState(best_b2)
    st_b3.greedy_fill(rng)
    best_b3, sa_b3 = simulated_annealing_is(
        np.array(st_b3.verts, dtype=np.int32),
        rng,
        n_steps=6000,
        t_start=1.4,
        t_end=0.05,
    )
    m_b3 = record("B_break_tstar_then_release_SA", best_b3)
    reg_b_runs.append({"tag": "B_break_tstar_then_release_SA", "sa": sa_b3, "metrics": m_b3})

    # B4: Targeted chi* coset perturbation — drop the 3 sparse cosets {1,2,3} + half of ax=4 sparse {0,3,5},
    # apply a +1 coset shift to surviving ax=4==5 slice? Keep simple & clean: drop minority cosets of chi*
    # and minority ax=4 residues, then regrow via SA.
    base_coords = BASE_COORDS[baseline]
    cos_vals = (base_coords @ chi_star) % Q
    keep_b4 = baseline[(cos_vals != 1) & (cos_vals != 2) & (cos_vals != 3)]
    best_b4, sa_b4 = simulated_annealing_is(
        keep_b4,
        rng,
        n_steps=6000,
        t_start=1.6,
        t_end=0.06,
    )
    m_b4 = record("B_chistar_coset_drop_123_SA", best_b4)
    reg_b_runs.append({"tag": "B_chistar_coset_drop_123_SA", "sa": sa_b4, "metrics": m_b4})

    # B5: Drop the 2 heaviest ax=4 residues {4, 6} (actually ~53% drop) -> force fresh chiral coset basin
    keep_b5 = baseline[(base_coords[:, 4] != 0) & (base_coords[:, 4] != 3) & (base_coords[:, 4] != 5)]
    best_b5, sa_b5 = simulated_annealing_is(
        keep_b5,
        rng,
        n_steps=6000,
        t_start=1.5,
        t_end=0.05,
    )
    m_b5 = record("B_ax4_drop_035_SA", best_b5)
    reg_b_runs.append({"tag": "B_ax4_drop_035_SA", "sa": sa_b5, "metrics": m_b5})

    reg_b_time = round(time.monotonic() - t_b0, 3)

    # ------------------------------------------------------------------
    # Regime C: Combined non-function-graph + strict origin chirality
    # ------------------------------------------------------------------
    t_c0 = time.monotonic()
    reg_c_runs = []
    for trial in range(2):
        trimmed_c = run_chiral_trim(baseline, np.zeros(D, dtype=np.int32), rng)
        st_c = FastIndSetState(trimmed_c, chiral_shift=np.zeros(D, dtype=np.int32))
        n_drop = int(0.08 * len(st_c.verts))
        for u in rng.choice(st_c.verts, size=n_drop, replace=False):
            st_c.remove(int(u))
        best_c, sa_c = simulated_annealing_is(
            np.array(st_c.verts, dtype=np.int32),
            rng,
            n_steps=5000,
            t_start=1.4,
            t_end=0.06,
            enforce_chiral=True,
            chiral_shift=np.zeros(D, dtype=np.int32),
            doubleton_bonus_ax5=0.5,
        )
        st_cp = FastIndSetState(best_c, chiral_shift=np.zeros(D, dtype=np.int32))
        st_cp.plateau_1swap(rng, max_steps=3000, enforce_chiral=True, prefer_nonfunc_ax5=True)
        m_c = record(f"C_combined_nonfunc_chiral_t{trial}", np.array(st_cp.verts, dtype=np.int32))
        reg_c_runs.append({"tag": f"C_combined_nonfunc_chiral_t{trial}", "sa": sa_c, "metrics": m_c})
    reg_c_time = round(time.monotonic() - t_c0, 3)

    # ------------------------------------------------------------------
    # Regime D: Direct M=1,110 min-conflict tabu probe (unconstrained)
    # ------------------------------------------------------------------
    t_d0 = time.monotonic()
    reg_d_runs = []
    for trial, kick_type in enumerate(("unconstrained", "doubleton_kick", "chiral_trimmed_kick", "heavy_ruin_pad")):
        seed_verts = baseline.copy()
        if kick_type == "chiral_trimmed_kick":
            seed_verts = run_chiral_trim(baseline, np.zeros(D, dtype=np.int32), rng)
        elif kick_type == "heavy_ruin_pad":
            keep = rng.choice(baseline, size=int(0.88 * baseline.size), replace=False)
            seed_verts = keep
        tabu_d = min_conflict_tabu_fixed_k(
            seed_verts,
            target_k=1110,
            max_iters=6000,
            rng=rng,
            enforce_chiral=False,
            tabu_tenure=18 + 3 * trial,
            prefer_doubleton_kick=(kick_type == "doubleton_kick"),
        )
        entry = {
            "trial": trial,
            "kick_type": kick_type,
            "target_k": 1110,
            "best_edges": tabu_d["best_edges"],
            "zero_hit_iter": tabu_d["zero_hit_iter"],
            "iters": tabu_d["iters"],
        }
        if tabu_d["best_edges"] == 0:
            m_d = record(f"D_M1110_{kick_type}", tabu_d["best_verts"])
            entry["metrics"] = m_d
        reg_d_runs.append(entry)
    reg_d_time = round(time.monotonic() - t_d0, 3)

    # ------------------------------------------------------------------
    # Select best overall, best non-function-graph, best strictly chiral
    # ------------------------------------------------------------------
    # Prefer strictly larger size, then larger sym_diff (nontrivial perturbation), then lower Delta_1
    def rank_key(item: tuple[str, np.ndarray, dict]) -> tuple:
        _, _, m = item
        sd = m["diff_from_baseline"]["sym_diff_with_baseline"] if m["diff_from_baseline"] else 0
        return (m["size"], 1 if sd > 0 else 0, -m["fft"]["deltas"]["Delta_1"], sd)

    best_tag, best_verts, best_metrics = max(all_verified_sets, key=rank_key)

    nonfunc_sets = [it for it in all_verified_sets if not it[2]["is_pure_function_graph"]]
    best_nonfunc = max(nonfunc_sets, key=rank_key) if nonfunc_sets else None

    chiral_sets = [it for it in all_verified_sets if it[2]["chirality"]["is_strictly_chiral_origin"]]
    best_chiral = max(chiral_sets, key=rank_key) if chiral_sets else None

    # Also find lowest max_inversion_fraction (most globally asymmetric) among size >= 1105
    high_size_sets = [it for it in all_verified_sets if it[2]["size"] >= 1100]
    most_chiral_global = (
        min(high_size_sets, key=lambda it: it[2]["chirality"]["max_inversion_fraction"])
        if high_size_sets
        else min(all_verified_sets, key=lambda it: it[2]["chirality"]["max_inversion_fraction"])
    )

    save_witness_txt(SCRIPT_DIR / "best_witness.txt", best_verts)
    if best_nonfunc is not None:
        save_witness_txt(SCRIPT_DIR / "best_nonfunc_witness.txt", best_nonfunc[1])
    if best_chiral is not None:
        save_witness_txt(SCRIPT_DIR / "best_chiral_witness.txt", best_chiral[1])

    # Compact summary table of every verified set
    summary_table = []
    for tag, _, m in all_verified_sets:
        summary_table.append(
            {
                "tag": tag,
                "size": m["size"],
                "valid": m["verification"]["valid"],
                "is_pure_func": m["is_pure_function_graph"],
                "max_fibers": m["max_fibers"],
                "doubletons_ax5": m["doubletons"][5],
                "triples_total": sum(m["triples"]),
                "origin_overlap": m["chirality"]["origin_antipodal_overlap"],
                "max_inv_overlap": m["chirality"]["max_inversion_overlap"],
                "max_inv_frac": round(m["chirality"]["max_inversion_fraction"], 6),
                "Delta_1": round(m["fft"]["deltas"]["Delta_1"], 6),
                "Delta_2": round(m["fft"]["deltas"]["Delta_2"], 6),
                "B0_frac": round(m["fft"]["B0_parseval_frac"], 6),
                "max_abs_xhat": round(m["fft"]["max_abs_xhat_non_dc"], 6),
                "e_add_ratio": round(m["fft"]["additive_energy_ratio_vs_random"], 4),
                "gf7_rank_top12": m["fft"]["gf7_rank_top12"],
                "sym_diff": m["diff_from_baseline"]["sym_diff_with_baseline"] if m["diff_from_baseline"] else 0,
            }
        )

    output = {
        "agent": "p4_w07",
        "pod": "pod4_witness",
        "baseline_path": str(BASELINE_PATH.relative_to(REPO_ROOT)),
        "seed": 20261220,
        "runtime_seconds": round(time.monotonic() - t0, 3),
        "regime_runtimes_seconds": {
            "A_nonfunc": reg_a_time,
            "B_chiral_coset": reg_b_time,
            "C_combined": reg_c_time,
            "D_tabu_M1110": reg_d_time,
        },
        "baseline_metrics": baseline_metrics,
        "best_overall": {"tag": best_tag, "metrics": best_metrics},
        "best_non_function_graph": (
            {"tag": best_nonfunc[0], "metrics": best_nonfunc[2]} if best_nonfunc else None
        ),
        "best_strictly_chiral_origin": (
            {"tag": best_chiral[0], "metrics": best_chiral[2]} if best_chiral else None
        ),
        "most_globally_chiral_high_size": {
            "tag": most_chiral_global[0],
            "metrics": most_chiral_global[2],
        },
        "summary_table": summary_table,
        "regime_A_nonfunc_details": {
            "forced_doubleton_injections": forced_a_results,
            "sa_runs_meta": [{"tag": r["tag"], "sa": r["sa"]} for r in reg_a_runs],
        },
        "regime_B_chiral_coset_details": [
            {"tag": r["tag"], "sa": r["sa"]} for r in reg_b_runs
        ],
        "regime_C_combined_details": [
            {"tag": r["tag"], "sa": r["sa"]} for r in reg_c_runs
        ],
        "regime_D_tabu_M1110": reg_d_runs,
        "found_M_ge_1110": bool(best_metrics["size"] >= 1110),
        "saved_witness_files": [
            "best_witness.txt",
            *(["best_nonfunc_witness.txt"] if best_nonfunc else []),
            *(["best_chiral_witness.txt"] if best_chiral else []),
        ],
    }

    out_path = SCRIPT_DIR / "output.json"
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(output, f, indent=2)

    print(f"Done in {output['runtime_seconds']}s | best={best_tag} | size={best_metrics['size']} | "
          f"found_M>=1110={output['found_M_ge_1110']}")
    for row in summary_table:
        print(
            f"  {row['tag']:34s} M={row['size']:4d} pf={int(row['is_pure_func'])} "
            f"mf={row['max_fibers']} d5={row['doubletons_ax5']:3d} "
            f"orig={row['origin_overlap']:2d} maxI={row['max_inv_overlap']:3d}({row['max_inv_frac']:.3f}) "
            f"D1={row['Delta_1']:6.3f} maxX={row['max_abs_xhat']:.4f} "
            f"Ea/r={row['e_add_ratio']:.3f} sd={row['sym_diff']:4d}"
        )
    print("Regime D M=1,110 min-conflict tabu:")
    for r in reg_d_runs:
        print(f"  {r['kick_type']:22s} best_edges={r['best_edges']} zero_iter={r['zero_hit_iter']}")


if __name__ == "__main__":
    main()
