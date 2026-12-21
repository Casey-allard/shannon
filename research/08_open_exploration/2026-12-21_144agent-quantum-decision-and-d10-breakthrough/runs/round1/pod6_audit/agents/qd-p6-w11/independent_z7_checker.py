#!/opt/homebrew/opt/python@3.15/bin/python3 -B -W error
"""Independent exact zero-conflict checker for discrete Z_7^d codes.

Semantics (matching the pinned verifier `checks/verify_lower_and_quantum.py`,
which this module does not import or call):

  Two points a, b in {0,...,6}^d conflict iff for every coordinate k
      min(|a_k-b_k|, 7-|a_k-b_k|) <= 1,
  i.e. their cyclic Chebyshev L_infinity distance
      D_inf(a,b) = max_k min(|a_k-b_k|, 7-|a_k-b_k|)
  is <= 1.  A code is zero-conflict iff every ordered/unordered pair of
  distinct point indices has D_inf >= 2.  In particular duplicate points
  conflict (D_inf = 0).  This is exactly independence in the strong product
  graph C_7^{boxtimes d} (closed-neighbourhood overlap in each coordinate).

Two independent exact methods are implemented:

  Method A (`conflict_bigint_difference_shifts`):
      A big-integer bitmask over all 7^d cells.  Let B have bit idx(x) set
      for every code point x (idx is base-7 encoding).  The conflict-
      difference symbol classes are delta in {-1,0,+1}^d excluding 0 mod 7.
      Instead of enumerating 3^d-1 vectors, the union of all shifted copies
      of B is built coordinate by coordinate with exact big-integer cyclic
      digit shifts (plus/minus 1 mod 7 in one base-7 digit).  A conflict
      exists iff (B & S) != 0.  Duplicates are detected while building B.
      An index-bitmask variant (`conflict_bigint_index_symbols`) over point
      indices and coordinate-value symbol classes is also provided; it
      scales with M rather than 7^d and is used as a third independent
      implementation (and automatically for d > 10 where 7^d bits is
      needlessly large).

  Method B (`conflict_direct_pairwise`, `conflict_direct_fast`):
      Direct computation of the cyclic coordinate distances
      min(|a_k-b_k|, 7-|a_k-b_k|) and of D_inf = max_k ...; conflict iff
      D_inf <= 1.  `conflict_direct_pairwise` is a plain double loop over
      all pairs (the literal definition).  `conflict_direct_fast` uses a
      spatial hash on the first k coordinates and then checks the exact
      direct cyclic distances on the remaining coordinates; it never uses
      a bitset/grid bitmask.  It reports a conflicting pair (i,j) with
      exact witnesses.

All arithmetic is exact Python integer arithmetic (numpy int64 in the
spatial-hash accelerator; values are tiny exact integers).  No floats are
used for any verdict.
"""
from __future__ import annotations

import itertools
import time
from typing import Iterable, List, Sequence, Tuple


# ---------------------------------------------------------------------------
# Validation and the direct cyclic Chebyshev distance
# ---------------------------------------------------------------------------

def validate_points(points: Sequence[Sequence[int]], d: int) -> Tuple[Tuple[int, ...], ...]:
    """Strictly validate integer coordinates in [0,6] and length d."""
    if isinstance(d, bool) or not isinstance(d, int) or not (1 <= d <= 16):
        raise ValueError(f"d must be an integer in 1..16, got {d!r}")
    out = []
    for i, p in enumerate(points):
        if not isinstance(p, (list, tuple)) or len(p) != d:
            raise ValueError(f"point {i} must have length {d}")
        q = []
        for k, v in enumerate(p):
            if isinstance(v, bool) or not isinstance(v, int):
                raise ValueError(f"point {i} coordinate {k} is not an integer: {v!r}")
            if not (0 <= v <= 6):
                raise ValueError(f"point {i} coordinate {k}={v} outside [0,6]")
            q.append(v)
        out.append(tuple(q))
    return tuple(out)


def cyclic_coord_distance(a: int, b: int) -> int:
    """min(|a-b|, 7-|a-b|) for a,b in {0,...,6}."""
    diff = abs(a - b)
    return diff if diff <= 3 else 7 - diff


def cyclic_chebyshev_distance(a: Sequence[int], b: Sequence[int]) -> int:
    """D_inf(a,b) = max_k min(|a_k-b_k|, 7-|a_k-b_k|)."""
    best = 0
    for x, y in zip(a, b):
        diff = abs(x - y)
        dist = diff if diff <= 3 else 7 - diff
        if dist > best:
            best = dist
    return best


def _near_coord_diff(x: int, y: int) -> bool:
    """True iff y-x is in {-1,0,+1} mod 7 (cyclic coordinate distance <= 1)."""
    diff = abs(x - y)
    return diff <= 1 or diff == 6


# ---------------------------------------------------------------------------
# Method B: direct cyclic-distance pairwise checkers
# ---------------------------------------------------------------------------

def conflict_direct_pairwise(points: Sequence[Sequence[int]], d: int):
    """Literal direct definition: double loop of exact cyclic distances.

    Returns (conflict: bool, pair: (i,j) | None, witness_d_inf: int | None).
    The first conflict in lexicographic (i,j) order is returned.
    """
    pts = validate_points(points, d)
    M = len(pts)
    for i in range(M - 1):
        a = pts[i]
        for j in range(i + 1, M):
            b = pts[j]
            # D_inf <= 1 iff every coordinate has cyclic distance <= 1.
            near = True
            for k in range(d):
                if not _near_coord_diff(a[k], b[k]):
                    near = False
                    break
            if near:
                return True, (i, j), cyclic_chebyshev_distance(a, b)
    return False, None, None


def _choose_split(M: int, d: int) -> int:
    """Pick the number k of leading coordinates used as spatial-hash keys."""
    if d <= 1:
        return d
    best_k, best_score = 1, float("inf")
    logm = max(1.0, float(M.bit_length()))
    # per-query cost model: neighbour-key probes + expected candidate checks
    # times remaining coordinate comparisons.  k is allowed up to min(d, 7).
    for k in range(1, min(d, 7) + 1):
        probes = (3 ** k) * logm
        candidates = M * ((3.0 / 7.0) ** k) * max(1, d - k)
        score = probes + candidates
        if score < best_score:
            best_score, best_k = score, k
    return best_k


def conflict_direct_fast(points: Sequence[Sequence[int]], d: int, k: int | None = None,
                         batch_rows: int | None = None):
    """Direct cyclic-distance conflict check accelerated by a spatial hash.

    No bitmask over the grid or over points is used.  Points are bucketed by
    their first k coordinates; for each query point only the 3^k neighbouring
    bucket keys (cyclic +-1 in those coordinates) are inspected.  Every
    candidate is then tested with exact cyclic coordinate distances
    |delta| in {0,1,6} on the remaining coordinates.  Returns
    (conflict, (i,j) | None, witness_d_inf | None).
    """
    pts = validate_points(points, d)
    M = len(pts)
    if M <= 1:
        return False, None, None
    try:
        import numpy as np  # type: ignore
    except Exception:
        return conflict_direct_pairwise(pts, d)
    if k is None:
        k = _choose_split(M, d)
    k = max(1, min(int(k), d))
    if k == d and M <= 2048:
        # Pairwise is faster for tiny codes; keep exact semantics.
        return conflict_direct_pairwise(pts, d)
    arr = np.asarray(pts, dtype=np.int64)
    pow7 = np.asarray([7 ** i for i in range(k)], dtype=np.int64)
    keys = (arr[:, :k] * pow7[None, :]).sum(axis=1)
    order = np.argsort(keys, kind="stable").astype(np.int64)
    sorted_keys = keys[order]
    offsets = np.asarray(list(itertools.product((-1, 0, 1), repeat=k)), dtype=np.int64)
    R = int(offsets.shape[0])
    if batch_rows is None:
        # keep per-batch neighbour-key arrays and candidate arrays moderate
        batch_rows = max(8, min(M, max(16, 160000 // R)))
    for start in range(0, M, batch_rows):
        stop = min(start + batch_rows, M)
        q = arr[start:stop, :k]  # (Bq,k)
        nkeys = (((q[:, None, :] + offsets[None, :, :]) % 7) * pow7[None, None, :]).sum(axis=2)
        nkeys = nkeys.reshape(-1)
        left = np.searchsorted(sorted_keys, nkeys, side="left").astype(np.int64)
        right = np.searchsorted(sorted_keys, nkeys, side="right").astype(np.int64)
        counts = right - left
        sel = np.flatnonzero(counts > 0)
        if sel.size == 0:
            continue
        cnt = counts[sel]
        rows_within = sel // R
        row_ids_batch = np.arange(start, stop, dtype=np.int64)
        pair_rows = np.repeat(row_ids_batch[rows_within], cnt)
        starts = left[sel]
        prior = np.cumsum(cnt, dtype=np.int64) - cnt
        total = int(cnt.sum())
        within = np.arange(total, dtype=np.int64) - np.repeat(prior, cnt)
        cand_pos = np.repeat(starts, cnt) + within
        cand_ids = order[cand_pos]
        # exclude only the identical point index; distinct duplicate indices
        # remain candidates and are conflicts (D_inf = 0).
        keep = pair_rows != cand_ids
        if not bool(keep.any()):
            continue
        pair_rows = pair_rows[keep]
        cand_ids = cand_ids[keep]
        near = np.ones(pair_rows.size, dtype=bool)
        for c in range(k, d):
            diff = arr[pair_rows, c] - arr[cand_ids, c]
            ad = np.abs(diff)
            near &= (ad <= 1) | (ad == 6)
            if not bool(near.any()):
                break
        if bool(near.any()):
            pos = int(np.flatnonzero(near)[0])
            i = int(pair_rows[pos])
            j = int(cand_ids[pos])
            a, b = pts[i], pts[j]
            return True, (i, j) if i < j else (j, i), cyclic_chebyshev_distance(a, b)
    return False, None, None


# ---------------------------------------------------------------------------
# Method A: big-integer occupancy bitmask over all 7^d cells
# ---------------------------------------------------------------------------

def _zero_six_masks(k: int, d: int) -> Tuple[int, int, int]:
    """Return (stride, mask_digit0, mask_digit6) as Python big integers.

    Bit position is the base-7 cell index sum_j x_j * 7^j.  mask_digit0 has a
    bit at every cell whose k-th digit is 0; mask_digit6 the same for digit 6.
    The pattern is repeated 7^(d-k-1) times by binary doubling.
    """
    stride = 7 ** k
    period = 7 * stride
    reps = 7 ** (d - k - 1)
    base = (1 << stride) - 1
    zero = 0
    block = base
    block_span = period
    offset = 0
    n = reps
    while n:
        if n & 1:
            zero |= block << offset
            offset += block_span
        n >>= 1
        if n:
            block |= block << block_span
            block_span <<= 1
    six = zero << (6 * stride)
    return stride, zero, six


def conflict_bigint_difference_shifts(points: Sequence[Sequence[int]], d: int):
    """Method A: exact big-int bitmask over cells, union over difference classes.

    Returns (conflict: bool, pair: (i,j) | None, witness_d_inf: int | None).
    Memory/time scale with 7^d bits; intended for d <= 10.
    """
    pts = validate_points(points, d)
    M = len(pts)
    if M <= 1:
        return False, None, None
    nbits = 7 ** d
    nbytes = (nbits + 7) // 8
    buf = bytearray(nbytes)
    pow7 = [7 ** i for i in range(d)]
    seen = {}
    for i, p in enumerate(pts):
        cell = 0
        for j in range(d):
            cell += p[j] * pow7[j]
        byte_i = cell >> 3
        bit = 1 << (cell & 7)
        if buf[byte_i] & bit:
            # duplicate cell: D_inf = 0 conflict
            first = seen[cell]
            return True, (first, i), 0
        buf[byte_i] |= bit
        seen[cell] = i
    B = int.from_bytes(buf, "little")
    del buf
    S = 0  # union over nonzero difference symbols delta in {-1,0,+1}^d
    for k in range(d):
        stride, zero_mask, six_mask = _zero_six_masks(k, d)
        T = S | B
        # cyclic +1 in digit k: digits 0..5 shift up, digit 6 wraps to 0
        plus = ((T & ~six_mask) << stride) | ((T & six_mask) >> (6 * stride))
        # cyclic -1 in digit k: digits 1..6 shift down, digit 0 wraps to 6
        minus = ((T & ~zero_mask) >> stride) | ((T & zero_mask) << (6 * stride))
        S = S | plus | minus
        del T, plus, minus, zero_mask, six_mask
    bad = S & B
    if bad == 0:
        return False, None, None
    # Locate a concrete conflicting pair for the diagnostic witness.
    low = bad & -bad
    cell = low.bit_length() - 1
    i = seen[cell]
    a = pts[i]
    for j in range(M):
        if j == i:
            continue
        if all(_near_coord_diff(a[k], pts[j][k]) for k in range(d)):
            pair = (i, j) if i < j else (j, i)
            return True, pair, cyclic_chebyshev_distance(a, pts[j])
    # The bitmask proof is authoritative; a missing diagnostic pair is a bug.
    raise AssertionError("bitmask reported a conflict but no conflicting pair was found")


# ---------------------------------------------------------------------------
# Method A': big-integer symbol-class bitmasks over point indices
# ---------------------------------------------------------------------------

def conflict_bigint_index_symbols(points: Sequence[Sequence[int]], d: int):
    """Third exact implementation: big-int coordinate-value masks over indices.

    For each coordinate k and symbol v in Z7, masks[k][v] has bit j set iff
    point j has p_j[k] == v.  For each point j, intersect over coordinates the
    union of masks for symbols v-1, v, v+1 (mod 7).  The resulting bitset is
    exactly the set of points conflicting with j (including j itself).
    Returns (conflict, pair, witness_d_inf).
    """
    pts = validate_points(points, d)
    M = len(pts)
    if M <= 1:
        return False, None, None
    nbytes = (M + 7) // 8
    buffers = [[bytearray(nbytes) for _ in range(7)] for _ in range(d)]
    for j, p in enumerate(pts):
        byte_i = j >> 3
        bit = 1 << (j & 7)
        for k in range(d):
            buffers[k][p[k]][byte_i] |= bit
    masks = [[int.from_bytes(buffers[k][v], "little") for v in range(7)] for k in range(d)]
    del buffers
    for j, p in enumerate(pts):
        selfbit = 1 << j
        cand = None
        for k in range(d):
            v = p[k]
            near = masks[k][(v - 1) % 7] | masks[k][v] | masks[k][(v + 1) % 7]
            cand = near if cand is None else (cand & near)
            if cand == selfbit:
                break  # only j itself remains: no conflict for this point
        if cand is not None and cand != selfbit:
            others = cand ^ selfbit
            low = others & -others
            other = low.bit_length() - 1
            a, b = pts[j], pts[other]
            pair = (j, other) if j < other else (other, j)
            return True, pair, cyclic_chebyshev_distance(a, b)
    return False, None, None


# ---------------------------------------------------------------------------
# Unified API
# ---------------------------------------------------------------------------

def check_code(points: Sequence[Sequence[int]], d: int, use_index: bool | None = None):
    """Run independent methods on one code and return a structured verdict."""
    pts = validate_points(points, d)
    t0 = time.perf_counter()
    if use_index is None:
        use_index = d > 10
    if use_index:
        a_conf, a_pair, a_dist = conflict_bigint_index_symbols(pts, d)
        a_name = "bigint_index_symbol_value_masks"
    else:
        a_conf, a_pair, a_dist = conflict_bigint_difference_shifts(pts, d)
        a_name = "bigint_cell_difference_class_shifts"
    t_a = time.perf_counter() - t0
    t1 = time.perf_counter()
    if len(pts) <= 256:
        b_conf, b_pair, b_dist = conflict_direct_pairwise(pts, d)
        b_name = "direct_pairwise_cyclic_chebyshev"
    else:
        b_conf, b_pair, b_dist = conflict_direct_fast(pts, d)
        b_name = "direct_spatial_hash_cyclic_chebyshev"
    t_b = time.perf_counter() - t1
    return {
        "d": d,
        "M": len(pts),
        "method_A": a_name,
        "method_A_conflict": a_conf,
        "method_A_pair": list(a_pair) if a_pair is not None else None,
        "method_A_witness_d_inf": a_dist,
        "method_A_seconds": round(t_a, 6),
        "method_B": b_name,
        "method_B_conflict": b_conf,
        "method_B_pair": list(b_pair) if b_pair is not None else None,
        "method_B_witness_d_inf": b_dist,
        "method_B_seconds": round(t_b, 6),
        "methods_agree": bool(a_conf) == bool(b_conf),
        "zero_conflict": (not a_conf) and (not b_conf),
        "unique_points": len(set(pts)) == len(pts),
        "semantics": "conflict iff cyclic Chebyshev D_inf <= 1; zero-conflict iff all pairs D_inf >= 2",
    }
