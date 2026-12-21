"""Shared exact utilities for lq-p3-w11 (private-pair census / expansion lifts).

All arithmetic on Z_7^D is integer only:
  * confusable(x,y) <=> max_j cyc_dist(x_j - y_j, 7) <= 1
  * independent <=> no two distinct points confusable.
"""
from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np


AGENT_DIR = Path(__file__).resolve().parent
POD3_DIR = AGENT_DIR.parents[1]
ROUND1_DIR = AGENT_DIR.parents[2]
CAMPAIGN_DIR = AGENT_DIR.parents[4]
SEEDS_DIR = CAMPAIGN_DIR / "seeds"

SEED_FILES = {
    4: "d4_M108.txt",
    5: "d5_M367.txt",
    6: "d6_M1118.txt",
    7: "d7_M3686.txt",
    8: "d8_M12143.txt",
}
SEED_SIZES = {4: 108, 5: 367, 6: 1118, 7: 3686, 8: 12143}

# Exact audited baseline 3.2588407547461085 = 32588407547461085 / 10^16
BASE_NUM = 32588407547461085
BASE_DEN = 10 ** 16


def beats_baseline(M: int, d: int) -> bool:
    """Exact integer test: M^(1/d) > baseline."""
    return M * (BASE_DEN ** d) > BASE_NUM ** d


def load_seed(d: int) -> list[tuple[int, ...]]:
    path = SEEDS_DIR / SEED_FILES[d]
    pts: list[tuple[int, ...]] = []
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = tuple(int(t) for t in s.split())
            if len(vals) != d:
                raise ValueError(f"bad line in {path}: {s!r}")
            if any(not (0 <= v < 7) for v in vals):
                raise ValueError(f"coordinate out of range: {s!r}")
            pts.append(vals)
    if len(pts) != len(set(pts)):
        raise ValueError(f"duplicate points in {path}")
    expected = SEED_SIZES[d]
    if len(pts) != expected:
        raise ValueError(f"expected {expected} points, got {len(pts)} in {path}")
    return pts


def points_to_index(points, d: int) -> np.ndarray:
    """Flat C-order index on shape (7,)*d: sum_j x_j * 7**(d-1-j)."""
    arr = np.asarray(points, dtype=np.int64)
    idx = np.zeros(arr.shape[0], dtype=np.int64)
    for j in range(d):
        idx = idx * 7 + arr[:, j]
    return idx


def index_to_points(idx, d: int) -> np.ndarray:
    idx = np.asarray(idx, dtype=np.int64).copy()
    out = np.zeros((idx.shape[0], d), dtype=np.int64)
    for j in range(d - 1, -1, -1):
        out[:, j] = idx % 7
        idx //= 7
    return out


_OFFSET_CACHE: dict[int, np.ndarray] = {}


def box_offsets(d: int) -> np.ndarray:
    """All offsets in {0,1,2}^d (same set as {-1,0,1}^d mod 7, translated)."""
    if d not in _OFFSET_CACHE:
        _OFFSET_CACHE[d] = np.asarray(
            list(itertools.product((0, 1, 2), repeat=d)), dtype=np.int16
        )
    return _OFFSET_CACHE[d]


def neighbor_counts_separable(points, d: int) -> np.ndarray:
    """Exact integer box convolution n(q) = # {x in I : q-x in {-1,0,1}^d}.

    Method A: d rounds of cyclic 3-tap integer shifts on the full table.
    Returns flat int32 array of length 7^d in C order.
    """
    arr = np.zeros((7,) * d, dtype=np.int32)
    coords = tuple(np.asarray(points, dtype=np.int64).T)
    arr[coords] = 1
    n = arr
    for axis in range(d):
        n = n + np.roll(n, 1, axis=axis) + np.roll(n, -1, axis=axis)
    return n.reshape(-1)


def neighbor_counts_bincount(points, d: int):
    """Method B: direct enumeration of all 3^d neighbours of each point.

    Independent exact method (does not use cyclic shift convolution).
    Returns:
      counts: flat int32 length 7^d
      first_center: int32 length 7^d; if the final count of q is 1, this is the
        index (into `points`) of the unique center r(q); else -1/unreliable.
    """
    N = 7 ** d
    counts = np.zeros(N, dtype=np.int32)
    first_center = np.full(N, -1, dtype=np.int32)
    pts = np.asarray(points, dtype=np.int64)
    M = pts.shape[0]
    K = 3 ** d
    # offsets {-1,0,1} in Z_7 (so the counted neighbourhood matches Method A)
    digits3 = np.array([6, 0, 1], dtype=np.int64)
    chunk = max(1, min(256, 2_000_000 // K))
    for start in range(0, M, chunk):
        end = min(M, start + chunk)
        m = end - start
        dig = pts[start:end]
        idx = np.zeros((m, 1), dtype=np.int64)
        for j in range(d):
            idx = idx[:, :, None] * 7 + (
                (dig[:, j][:, None, None] + digits3[None, None, :]) % 7
            )
            # shape (m, 3^j, 3) -> (m, 3^(j+1))
            idx = idx.reshape(m, -1)
        flat = idx.reshape(m * K)
        centers = np.repeat(
            np.arange(start, end, dtype=np.int32), K
        )
        zero_mask = counts[flat] == 0
        if len(flat) and np.any(zero_mask):
            first_center[flat[zero_mask]] = centers[zero_mask]
        bc = np.bincount(flat, minlength=N).astype(np.int32)
        counts += bc
    return counts, first_center


def cyc_dist_matrix(points_a, points_b=None) -> np.ndarray:
    """Exact integer cyclic Chebyshev distance matrix (max coordinate dist)."""
    A = np.asarray(points_a, dtype=np.int16)
    B = A if points_b is None else np.asarray(points_b, dtype=np.int16)
    # chunked to keep memory bounded
    out = np.empty((A.shape[0], B.shape[0]), dtype=np.int8)
    for s in range(0, A.shape[0], 512):
        e = min(A.shape[0], s + 512)
        diff = np.abs(A[s:e, None, :].astype(np.int16) - B[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        out[s:e] = diff.max(axis=2)
    return out


def direct_independence_check(points, d: int) -> dict:
    """Method (ii): direct cyclic-coordinate Chebyshev loop/vectorised test.

    Returns min pairwise distance and number of conflicting pairs (must be 0).
    """
    pts = [tuple(int(v) for v in p) for p in points]
    assert len(pts) == len(set(pts)), "duplicate points"
    assert all(len(p) == d and all(0 <= v < 7 for v in p) for p in pts)
    A = np.asarray(pts, dtype=np.int16)
    conflicts = 0
    min_d = 7
    for s in range(0, A.shape[0], 256):
        e = min(A.shape[0], s + 256)
        diff = np.abs(A[s:e, None, :].astype(np.int16) - A[None, :, :])
        diff = np.minimum(diff, 7 - diff)
        cheb = diff.max(axis=2)
        # zero out the diagonal (identical point pair i==j)
        cheb[np.arange(e - s), np.arange(s, e)] = 7
        md = int(cheb.min())
        conflicts += int(np.count_nonzero(cheb <= 1))
        min_d = min(min_d, md)
    return {
        "M": len(pts),
        "distinct": True,
        "conflicting_pairs": conflicts,
        "min_pairwise_chebyshev": min_d,
        "independent": conflicts == 0,
    }


def box_conv_independence_check(points, d: int) -> dict:
    """Method (i): exact integer box-count: every point of I must see only itself."""
    counts = neighbor_counts_separable(points, d)
    idx = points_to_index(points, d)
    vals = counts[idx]
    return {
        "M": len(points),
        "all_self_box_counts_equal_1": bool(np.all(vals == 1)),
        "min_self_box_count": int(vals.min()),
        "max_self_box_count": int(vals.max()),
        "independent": bool(np.all(vals == 1)),
    }


def verify_independent_two_methods(points, d: int) -> dict:
    a = box_conv_independence_check(points, d)
    b = direct_independence_check(points, d)
    return {
        "method_i_box_convolution": a,
        "method_ii_direct_chebyshev": b,
        "both_pass": bool(a["independent"] and b["independent"]),
    }
