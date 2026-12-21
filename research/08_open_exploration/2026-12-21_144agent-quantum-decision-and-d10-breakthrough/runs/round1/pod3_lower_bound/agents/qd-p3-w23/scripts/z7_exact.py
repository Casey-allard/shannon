#!/usr/bin/env python3
"""z7_exact.py -- independent exact zero-conflict checker for Z_7^d discrete sets.

Written from scratch for worker qd-p3-w23 (Part B seat 12/12).
All arithmetic is exact (Python ints / numpy integer arrays); no floats are used
for any acceptance decision.  Two independent exact methods:

  Method A  ``conflict_bitset``  -- big-int coordinate-value bitsets over point
            indices.  near[i][v] = bitset of points with coordinate i in
            {v-1, v, v+1} mod 7.  A point j conflicts with another point iff
            the intersection of near[i][p_i] over all coordinates has a set bit
            other than j.  Optionally pairs of coordinates are pre-ANDed.

  Method B  ``conflict_boxsum``  -- separable cyclic box sums.  The indicator of
            the point set on Z_7^d is convolved with the box kernel
            {-1,0,1}^d one axis at a time using exact saturating integer
            (uint8, capped at 2) sliding-window sums.  A point conflicts iff the
            box sum at its cell is >= 2.  For d <= 9 the dense 7^d grid is used;
            for d > 9 the first p = d - r coordinates are chunked (r = 9) and
            only occupied prefix chunks are processed, with cross-chunk
            neighbour accumulation.

  Auxiliary  ``conflict_direct`` -- literal pairwise cyclic Chebyshev check
            (vectorised numpy, used for small instances / selftests).

Every method returns ``(has_conflict, pair_or_None)`` with a witness pair
``(i, j)`` whenever a conflict exists.  Two points conflict iff
max_i cyc_dist(p_i, q_i) <= 1, where cyc_dist(a,b) = min(|a-b|, 7-|a-b|).
Equivalently a set is independent in C_7^{strong d}.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import sys
import time
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

BASELINE_NUM = 32588407547461085
BASELINE_DEN_EXP = 16
BASELINE_STR = "3.2588407547461085"

getcontext().prec = 50


# ---------------------------------------------------------------------------
# Exact baseline arithmetic
# ---------------------------------------------------------------------------
def threshold(d: int) -> int:
    """Least integer M with M * 10^(16d) > BASELINE_NUM^d."""
    return BASELINE_NUM ** d // 10 ** (BASELINE_DEN_EXP * d) + 1


def compare_baseline(M: int, d: int) -> dict:
    lhs = M * 10 ** (BASELINE_DEN_EXP * d)
    rhs = BASELINE_NUM ** d
    return {
        "d": d,
        "M": M,
        "threshold_M": threshold(d),
        "deficit_to_threshold": threshold(d) - M,
        "integer_lhs_M_times_10pow": str(lhs),
        "integer_rhs_baseline_num_pow": str(rhs),
        "beats_certified_baseline": bool(lhs > rhs),
        "root_display": str((Decimal(M).ln() / Decimal(d)).exp())[:24],
        "baseline": BASELINE_STR,
    }


def root_float(M: int, d: int) -> float:
    return float((Decimal(M).ln() / Decimal(d)).exp())


# ---------------------------------------------------------------------------
# Witness loading / normalisation / validation
# ---------------------------------------------------------------------------
def is_strict_int(x) -> bool:
    return type(x) is int


def parse_points_text(raw: bytes, name: str = "<text>"):
    """Parse whitespace-separated integer rows; ignore blank/# lines."""
    rows = []
    for lineno, line in enumerate(raw.decode("utf-8").splitlines(), 1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        try:
            row = [int(t) for t in parts]
        except ValueError as exc:
            raise ValueError(f"{name}:{lineno}: non-integer token ({exc})") from exc
        rows.append(row)
    if not rows:
        raise ValueError(f"{name}: no coordinate rows")
    d = len(rows[0])
    for i, row in enumerate(rows):
        if len(row) != d:
            raise ValueError(f"{name}: row {i} has length {len(row)} != {d}")
    return d, rows


def load_raw_witness(path):
    """Load a witness from .json (discrete_z7 witness object or bare list) or
    .txt coordinate table.  Returns (obj, raw_bytes, origin)."""
    p = Path(path)
    raw = p.read_bytes()
    if p.suffix.lower() == ".json":
        obj = json.loads(raw.decode("utf-8"))
        if isinstance(obj, dict):
            return obj, raw, "json_object"
        if isinstance(obj, list):
            d = len(obj[0]) if obj else 0
            return {"points": obj, "d": d}, raw, "json_list"
        raise ValueError(f"{p}: unsupported JSON type {type(obj).__name__}")
    d, rows = parse_points_text(raw, str(p))
    return {"points": rows, "d": d}, raw, "text_table"


def normalize_witness(path, witness_id=None, pod="pod3_lower_bound",
                      agent="qd-p3-w23", method="normalized input file copy",
                      notes=None, sort_points=False):
    """Build a strict discrete_z7 witness dict from any accepted input file."""
    p = Path(path)
    obj, raw, origin = load_raw_witness(p)
    d = obj.get("d")
    points = obj.get("points")
    if not is_strict_int(d) or not (1 <= d <= 16):
        raise ValueError(f"{p}: d must be int in 1..16, got {d!r}")
    if not isinstance(points, list) or not points:
        raise ValueError(f"{p}: points must be a nonempty list")
    out_pts = []
    for idx, pt in enumerate(points):
        if not isinstance(pt, list) or len(pt) != d:
            raise ValueError(f"{p}: point {idx} bad shape")
        for c in pt:
            if not is_strict_int(c) or not (0 <= c <= 6):
                raise ValueError(f"{p}: point {idx} coord {c!r} outside int 0..6")
        out_pts.append(list(pt))
    if sort_points:
        out_pts.sort()
    if witness_id is None:
        witness_id = obj.get("witness_id") or p.stem
    if notes is None:
        notes = (f"Normalized copy of {p.name}; origin={origin}; "
                 f"origin_sha256={hashlib.sha256(raw).hexdigest()}")
    return {
        "witness_id": str(witness_id),
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(out_pts),
        "points": out_pts,
        "source": {"pod": pod, "agent": agent, "method": method},
        "notes": notes,
    }


def validate_witness_structure(obj) -> list:
    """Strict campaign witness_format validation; returns list of errors."""
    errors = []
    if not isinstance(obj, dict):
        return ["not a JSON object"]
    if obj.get("kind") != "discrete_z7":
        errors.append(f"kind != discrete_z7 ({obj.get('kind')!r})")
    wid = obj.get("witness_id")
    if not (isinstance(wid, str) and wid):
        errors.append("witness_id must be a nonempty string")
    src = obj.get("source")
    if not (isinstance(src, dict)
            and isinstance(src.get("pod"), str) and src.get("pod")
            and isinstance(src.get("agent"), str) and src.get("agent")
            and isinstance(src.get("method"), str) and src.get("method")):
        errors.append("source must have nonempty pod/agent/method strings")
    if "notes" in obj and not isinstance(obj.get("notes"), str):
        errors.append("notes must be a string when present")
    d = obj.get("d")
    if not (is_strict_int(d) and 1 <= d <= 16):
        errors.append("d must be an integer in 1..16")
    pts = obj.get("points")
    if not isinstance(pts, list):
        errors.append("points must be a list")
        return errors
    if not pts:
        errors.append("points must be nonempty")
    if is_strict_int(d) and 1 <= d <= 16:
        for i, pt in enumerate(pts):
            if not isinstance(pt, list) or len(pt) != d:
                errors.append(f"point {i}: bad shape/length")
                break
            for c in pt:
                if not is_strict_int(c) or not (0 <= c <= 6):
                    errors.append(f"point {i}: coordinate {c!r} not int in 0..6")
                    break
            else:
                continue
            break
    cm = obj.get("claimed_M")
    if not (is_strict_int(cm) and cm >= 1):
        errors.append("claimed_M must be int >= 1")
    elif cm != len(pts):
        errors.append(f"claimed_M {cm} != len(points) {len(pts)}")
    return errors


def canonical_points(points):
    return sorted(tuple(p) for p in points)


def canonical_sha256(points, d) -> str:
    pts = canonical_points(points)
    h = hashlib.sha256()
    h.update(f"discrete_z7|d={d}|M={len(pts)}\n".encode())
    for p in pts:
        h.update(bytes(p))
    return h.hexdigest()


def sha256_file(path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# Method A: big-int coordinate-value bitsets over point indices
# ---------------------------------------------------------------------------
def conflict_bitset(points, d, use_pair_masks=True, max_pair_mask_bytes=400_000_000):
    """Exact conflict check by big-int bitsets over point indices."""
    M = len(points)
    if M <= 1:
        return False, None
    pts = [tuple(int(c) for c in p) for p in points]
    # duplicates are conflicts (two identical points are adjacent)
    seen = {}
    for idx, p in enumerate(pts):
        if p in seen:
            return True, (seen[p], idx)
        seen[p] = idx

    masks = [[0] * 7 for _ in range(d)]
    for j, p in enumerate(pts):
        bit = 1 << j
        for i, v in enumerate(p):
            masks[i][v] |= bit
    near = []
    for i in range(d):
        row = masks[i]
        near.append([row[(v - 1) % 7] | row[v] | row[(v + 1) % 7] for v in range(7)])
    del masks

    # Decide whether pair pre-AND tables fit in memory.
    n_groups = (d + 1) // 2
    est_bytes = n_groups * 49 * ((M + 7) // 8)
    if (not use_pair_masks) or est_bytes > max_pair_mask_bytes or d < 2:
        groups = [(i, -1, near[i]) for i in range(d)]
    else:
        groups = []
        i = 0
        while i + 1 < d:
            ni, nj = near[i], near[i + 1]
            tab = [[0] * 7 for _ in range(7)]
            for v in range(7):
                a = ni[v]
                row = tab[v]
                for w in range(7):
                    row[w] = a & nj[w]
            groups.append((i, i + 1, tab))
            i += 2
        if i < d:
            groups.append((i, -1, near[i]))
    del near

    for j, p in enumerate(pts):
        own = 1 << j
        cand = None
        for i1, i2, g in groups:
            if i2 >= 0:
                cur = g[p[i1]][p[i2]]
            else:
                cur = g[p[i1]]
            if cand is None:
                cand = cur
            else:
                cand &= cur
            if cand == own:
                break
        if cand != own:
            others = cand ^ own
            low = others & -others
            k = low.bit_length() - 1
            return True, (j, k)
    return False, None


# ---------------------------------------------------------------------------
# Method A2: same big-int bitset algorithm, vectorised with numpy uint64 words
# ---------------------------------------------------------------------------
def conflict_bitset_np(points, d, use_pair_masks=True):
    """Exact conflict check by coordinate-value bitsets stored as numpy uint64.

    Mathematically identical to Method A (point-index bitsets, ``near`` unions
    intersected across coordinates); implemented word-parallel in numpy so it
    is substantially faster for large M.
    """
    M = len(points)
    if M <= 1:
        return False, None
    pts = np.asarray(points, dtype=np.int64)
    # duplicates
    seen = {}
    for idx, p in enumerate(map(tuple, pts.tolist())):
        if p in seen:
            return True, (seen[p], idx)
        seen[p] = idx
    W = (M + 63) // 64
    masks = np.zeros((d, 7, W), dtype=np.uint64)
    word = np.arange(M, dtype=np.int64) >> 6
    bit = np.uint64(1) << (np.arange(M, dtype=np.int64) & 63).astype(np.uint64)
    for i in range(d):
        np.bitwise_or.at(masks[i], (pts[:, i], word), bit)
    near = np.empty((d, 7, W), dtype=np.uint64)
    for i in range(d):
        for v in range(7):
            near[i, v] = masks[i, (v - 1) % 7] | masks[i, v] | masks[i, (v + 1) % 7]
    del masks
    if use_pair_masks and d >= 2:
        groups = []
        i = 0
        while i + 1 < d:
            tab = np.empty((7, 7, W), dtype=np.uint64)
            for v in range(7):
                for w in range(7):
                    tab[v, w] = near[i, v] & near[i + 1, w]
            groups.append((i, i + 1, tab, True))
            i += 2
        if i < d:
            groups.append((i, -1, near[i], False))
    else:
        groups = [(i, -1, near[i], False) for i in range(d)]
    del near
    pts_list = pts.tolist()
    G0 = groups[0]
    for j in range(M):
        p = pts_list[j]
        if G0[3]:
            cand = G0[2][p[G0[0]], p[G0[1]]].copy()
        else:
            cand = G0[2][p[G0[0]]].copy()
        for i1, i2, g, is_pair in groups[1:]:
            if is_pair:
                cand &= g[p[i1], p[i2]]
            else:
                cand &= g[p[i1]]
        nz = np.flatnonzero(cand)
        own_w = j >> 6
        own_bit = np.uint64(1) << np.uint64(j & 63)
        if nz.size == 1 and int(nz[0]) == own_w and int(cand[own_w]) == int(own_bit):
            continue
        # conflict or duplicate already handled: pick another set bit
        if nz.size == 1 and int(nz[0]) == own_w:
            other = int(cand[own_w]) & ~int(own_bit)
            if other:
                k = own_w * 64 + (other & -other).bit_length() - 1
                return True, (j, k)
        # generic: find a set bit whose position != j
        for wi in nz.tolist():
            val = int(cand[wi])
            if wi == own_w:
                val &= ~int(own_bit)
            if val:
                k = wi * 64 + (val & -val).bit_length() - 1
                return True, (j, k)
        return True, (j, j)
    return False, None


# ---------------------------------------------------------------------------
# Method B: separable cyclic box sums (exact uint8 saturating at 2)
# ---------------------------------------------------------------------------
def _sep_box_sum(arr, r):
    """Cyclic 3-window sum on every axis of an r-dimensional (7,)*r uint8 array,
    with counts saturated at 2 after every axis pass (exact for '>=2')."""
    for axis in range(r):
        out = arr + np.roll(arr, 1, axis=axis)
        out += np.roll(arr, -1, axis=axis)
        np.minimum(out, 2, out=out)
        arr = out
    return arr


def _encode_base7(points, coords, pow7):
    """Encode selected coordinate columns (little-endian base 7)."""
    sub = points[:, coords]
    return (sub * pow7[None, :]).sum(axis=1).astype(np.int64)


# --- chunked Boolean separable box sums (large d) ---------------------------
def _repeat_block_bits(pattern: int, period: int, reps: int) -> int:
    """Repeat a low-`period`-bit pattern `reps` times into one big integer."""
    res = 0
    block = pattern
    cnt = 1
    used = 0
    n = reps
    while n:
        if n & 1:
            res |= block << (used * period)
            used += cnt
        n >>= 1
        if n:
            block |= block << (cnt * period)
            cnt <<= 1
    return res


def _axis_zero_six_masks(r):
    out = []
    for a in range(r):
        s = 7 ** a
        period = 7 * s
        reps = 7 ** (r - a - 1)
        low = (1 << s) - 1
        zero = _repeat_block_bits(low, period, reps)
        six = zero << (6 * s)
        out.append((s, zero, six))
    return out


def _pair_from_coord(pts_arr, coord):
    """Return an index pair (i,j) of two distinct points within cyclic box of coord."""
    coord_arr = np.asarray(coord, dtype=np.int64)
    diff = np.abs(pts_arr - coord_arr[None, :])
    cyc = np.minimum(diff, 7 - diff)
    hit = np.flatnonzero(np.all(cyc <= 1, axis=1)).tolist()
    if len(hit) >= 2:
        return (int(hit[0]), int(hit[1]))
    return (int(hit[0]), int(hit[0])) if hit else None


def _conflict_boxsum_bool(points, d, max_rest_dim=9, verbose=False):
    """Chunked Boolean separable cyclic box sums: exact conflict check.

    Splits coordinates into a prefix of p coordinates (dense chunks over the
    remaining r=d-p coordinates, 7^r-bit big integers) and performs the
    separable box OR-convolution one axis at a time on each chunk:
        S <- S | shift_+1(S|B) | shift_-1(S|B)
    After r axes S_c is the union of B_c shifted by every nonzero delta in
    {-1,0,1}^r; T_c = B_c | S_c is the closed box union.  Conflicts:
    same chunk  S_c & B_c != 0;  neighbour chunks c,c' (prefix L_inf <= 1)
    T_c' & B_c != 0.  `p` is chosen automatically to minimise estimated
    bit-operation volume.
    """
    M = len(points)
    pts = np.asarray(points, dtype=np.int64)
    seen = {}
    for idx, p in enumerate(map(tuple, pts.tolist())):
        if p in seen:
            return True, (seen[p], idx)
        seen[p] = idx
    # choose chunk prefix dimension p (r = d-p <= max_rest_dim)
    best = None
    for p in range(max(1, d - max_rest_dim), d):
        r = d - p
        codes_p = (pts[:, :p] * (7 ** np.arange(p, dtype=np.int64))[None, :]).sum(axis=1)
        occ = int(np.unique(codes_p).size)
        bits = 7 ** r
        est = occ * bits * (8 * r + 2 * (3 ** p)) + occ * (3 ** p) * 800
        if best is None or est < best[0]:
            best = (est, p, occ, r)
    _, p, occ, r = best
    if verbose:
        print(f"[boxsum_bool] d={d} p={p} r={r} occ_chunks={occ} estimated={best[0]:.3g}")
    cells_r = 7 ** r
    nbytes = (cells_r + 7) // 8
    pow_p = 7 ** np.arange(p, dtype=np.int64)
    pow_r = 7 ** np.arange(r, dtype=np.int64)
    prefix = (pts[:, :p] * pow_p[None, :]).sum(axis=1).astype(np.int64)
    rest = (pts[:, p:] * pow_r[None, :]).sum(axis=1).astype(np.int64)
    order = np.argsort(prefix, kind="stable")
    prefix_sorted = prefix[order]
    rest_sorted = rest[order]
    uniq_pref, start_idx, counts_pref = np.unique(
        prefix_sorted, return_index=True, return_counts=True)
    chunk_slice = {int(c): (int(s), int(s + n))
                   for c, s, n in zip(uniq_pref.tolist(), start_idx.tolist(),
                                      counts_pref.tolist())}
    axis_masks = _axis_zero_six_masks(r)
    Bs = {}
    Ts = {}
    # compute B, S, T per occupied chunk
    for c, (s, e) in chunk_slice.items():
        buf = bytearray(nbytes)
        for code in rest_sorted[s:e].tolist():
            buf[code >> 3] |= 1 << (code & 7)
        B = int.from_bytes(buf, "little")
        S = 0
        for (sh, zero, six) in axis_masks:
            Tcur = S | B
            plus = ((Tcur & ~six) << sh) | ((Tcur & six) >> (6 * sh))
            minus = ((Tcur & ~zero) >> sh) | ((Tcur & zero) << (6 * sh))
            S = S | plus | minus
        if S & B:
            # conflict within chunk: recover a point cell of B
            cell = (B & -B).bit_length() - 1
            digits = [(c // (7 ** t)) % 7 for t in range(p)]
            digits += [(cell // (7 ** t)) % 7 for t in range(r)]
            return True, _pair_from_coord(pts, digits)
        Bs[c] = B
        Ts[c] = S | B
    # cross-chunk checks over prefix-neighbour chunks
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=p)), dtype=np.int64)
    for c in sorted(chunk_slice):
        B_c = Bs[c]
        c_digits = np.array([(c // (7 ** t)) % 7 for t in range(p)], dtype=np.int64)
        nb = ((c_digits[None, :] + offs) % 7)
        nb_codes = (nb * pow_p[None, :]).sum(axis=1)
        for c2 in nb_codes.tolist():
            if c2 <= c:
                continue
            T2 = Ts.get(c2)
            if T2 is not None and (T2 & B_c):
                inter = T2 & B_c
                cell = (inter & -inter).bit_length() - 1
                digits = [(c // (7 ** t)) % 7 for t in range(p)]
                digits += [(cell // (7 ** t)) % 7 for t in range(r)]
                return True, _pair_from_coord(pts, digits)
        del B_c
    return False, None


def conflict_boxsum(points, d, dense_max_cells=45_000_000, chunk_rest_dim=9,
                    force_count_chunked=False, bool_chunked=True):
    """Exact conflict check by separable cyclic box sums.

    d <= chunk_rest_dim: dense 7^d integer (uint8, saturated at 2) box sums.
    d >  chunk_rest_dim: exact chunked Boolean separable box sums
    (``_conflict_boxsum_bool``); the original uint8 count-chunked variant is
    available with ``force_count_chunked=True`` for independent validation.

    Returns (has_conflict, pair_or_None).  pair is (i, j) in the input order.
    """
    M = len(points)
    if M <= 1:
        return False, None
    pts = np.asarray(points, dtype=np.int64)
    if pts.ndim != 2 or pts.shape[1] != d:
        raise ValueError("points array shape mismatch")
    # duplicate detection (also caught by box sum; explicit gives a clean pair)
    seen = {}
    for idx, p in enumerate(map(tuple, pts.tolist())):
        if p in seen:
            return True, (seen[p], idx)
        seen[p] = idx

    if not force_count_chunked and d > chunk_rest_dim and bool_chunked:
        return _conflict_boxsum_bool(points, d)

    if (not force_count_chunked) and (d <= chunk_rest_dim or 7 ** d <= dense_max_cells):
        cells = 7 ** d
        flat = (pts * (7 ** np.arange(d, dtype=np.int64))[None, :]).sum(axis=1)
        arr = np.zeros(cells, dtype=np.uint8)
        np.add.at(arr, flat, np.uint8(1))
        arr = _sep_box_sum(arr.reshape((7,) * d), d)
        counts = arr.reshape(-1)[flat]
        bad = np.flatnonzero(counts >= 2)
        if bad.size == 0:
            return False, None
        i = int(bad[0])
        # locate the other conflicting point directly (O(M*d))
        diff = np.abs(pts - pts[i][None, :])
        cyc = np.minimum(diff, 7 - diff)
        hit = np.flatnonzero(np.all(cyc <= 1, axis=1))
        for j in hit.tolist():
            if j != i:
                return True, (i, int(j))
        return True, (i, i)  # duplicate only

    # chunked: prefix p coordinates dense chunks, last r coordinates box-summed
    r = chunk_rest_dim
    p = d - r
    pow_p = (7 ** np.arange(p, dtype=np.int64))
    pow_r = (7 ** np.arange(r, dtype=np.int64))
    prefix = (pts[:, :p] * pow_p[None, :]).sum(axis=1).astype(np.int64)
    rest = (pts[:, p:] * pow_r[None, :]).sum(axis=1).astype(np.int64)
    order = np.argsort(prefix, kind="stable")
    prefix_sorted = prefix[order]
    rest_sorted = rest[order]
    # chunk slices in the sorted order
    uniq_pref, start_idx, counts_pref = np.unique(
        prefix_sorted, return_index=True, return_counts=True)
    chunk_slice = {int(c): (int(s), int(s + n))
                   for c, s, n in zip(uniq_pref.tolist(), start_idx.tolist(),
                                      counts_pref.tolist())}
    counts_pts = np.zeros(M, dtype=np.uint8)  # indexed by position in `order`
    pow7p = 7 ** np.arange(p, dtype=np.int64)
    cells_r = 7 ** r
    # precompute neighbour offsets in prefix space
    offs = np.array(list(itertools.product((-1, 0, 1), repeat=p)), dtype=np.int64)
    for c, (s, e) in chunk_slice.items():
        # indicator array on the r-dim suffix cube for this prefix chunk
        arr = np.zeros(cells_r, dtype=np.uint8)
        np.add.at(arr, rest_sorted[s:e], np.uint8(1))
        np.minimum(arr, 2, out=arr)
        arr = _sep_box_sum(arr.reshape((7,) * r), r).reshape(-1)
        # chunk index digits
        c_digits = np.array([(c // (7 ** t)) % 7 for t in range(p)], dtype=np.int64)
        nb = (c_digits[None, :] + offs) % 7
        nb_codes = (nb * pow7p[None, :]).sum(axis=1)
        for c2 in nb_codes.tolist():
            sl = chunk_slice.get(int(c2))
            if sl is None:
                continue
            s2, e2 = sl
            vals = arr[rest_sorted[s2:e2]]
            cur = counts_pts[s2:e2]
            counts_pts[s2:e2] = np.minimum(cur + vals, 2)
    if not np.any(counts_pts >= 2):
        return False, None
    pos = int(np.flatnonzero(counts_pts >= 2)[0])
    i = int(order[pos])
    diff = np.abs(pts - pts[i][None, :])
    cyc = np.minimum(diff, 7 - diff)
    hit = np.flatnonzero(np.all(cyc <= 1, axis=1))
    for j in hit.tolist():
        if j != i:
            return True, (i, int(j))
    return True, (i, i)


# ---------------------------------------------------------------------------
# Auxiliary: literal pairwise cyclic Chebyshev (vectorised)
# ---------------------------------------------------------------------------
def conflict_direct(points, d, max_M=6000):
    """Literal pairwise cyclic Chebyshev check.  Exact; O(M^2 d)."""
    M = len(points)
    if M <= 1:
        return False, None
    if M > max_M:
        raise ValueError(f"conflict_direct refuses M={M} > {max_M} (quadratic)")
    pts = np.asarray(points, dtype=np.int64)
    for i in range(M - 1):
        diff = np.abs(pts[i + 1:] - pts[i][None, :])
        cyc = np.minimum(diff, 7 - diff)
        bad = np.all(cyc <= 1, axis=1)
        if bool(bad.any()):
            j = i + 1 + int(np.flatnonzero(bad)[0])
            return True, (i, j)
    return False, None


METHODS = {
    "bitset": conflict_bitset,
    "bitset_np": conflict_bitset_np,
    "boxsum": conflict_boxsum,
    "boxsum_count": lambda p, d: conflict_boxsum(p, d, force_count_chunked=True),
    "direct": conflict_direct,
}
MAIN_METHODS = ("bitset", "bitset_np", "boxsum", "direct")


def verify_points(points, d, methods=("bitset_np", "boxsum"), timings=None):
    """Run selected methods.  Returns dict with per-method results and agreement."""
    out = {}
    for name in methods:
        t0 = time.perf_counter()
        conf, pair = METHODS[name](points, d)
        dt = time.perf_counter() - t0
        out[name] = {"conflict": bool(conf), "pair": list(pair) if pair else None,
                     "seconds": round(dt, 4)}
        if timings is not None:
            timings[name] = dt
    conflicts = [v["conflict"] for v in out.values()]
    return {"methods": out, "agree": len(set(conflicts)) <= 1,
            "any_conflict": any(conflicts)}


def witness_report(path, methods=("bitset_np", "boxsum"), check_schema=True):
    """Full independent report for one witness file (json or txt)."""
    raw = Path(path).read_bytes()
    raw_sha = hashlib.sha256(raw).hexdigest()
    rep = {"path": str(path), "raw_sha256": raw_sha, "bytes": len(raw)}
    try:
        obj, _, origin = load_raw_witness(path)
    except Exception as exc:  # noqa: BLE001
        rep.update({"parse_error": str(exc), "accepted": False})
        return rep
    rep["origin_format"] = origin
    if check_schema and origin == "json_object":
        errs = validate_witness_structure(obj)
        rep["schema_errors"] = errs
    elif check_schema:
        # text tables are promoted to witness objects for schema check
        d0 = obj.get("d")
        promoted = {"witness_id": Path(path).stem, "kind": "discrete_z7",
                    "d": d0, "claimed_M": len(obj.get("points", [])),
                    "points": obj.get("points"),
                    "source": {"pod": "?", "agent": "?", "method": "text"}}
        rep["schema_errors_as_promoted_text"] = validate_witness_structure(promoted)
    d = obj.get("d")
    points = obj.get("points")
    if not is_strict_int(d) or not (1 <= d <= 16) or not isinstance(points, list) or not points:
        rep.update({"accepted": False, "error": "bad d/points"})
        return rep
    rep["d"] = d
    rep["M"] = len(points)
    rep["claimed_M"] = obj.get("claimed_M")
    rep["witness_id"] = obj.get("witness_id")
    rep["canonical_points_sha256"] = canonical_sha256(points, d)
    rep["unique_points"] = len(set(map(tuple, points))) == len(points)
    res = verify_points(points, d, methods=methods)
    rep.update(res)
    rep["bound"] = compare_baseline(len(points), d)
    rep["threshold_M"] = threshold(d)
    rep["accepted"] = bool(res["agree"] and not res["any_conflict"]
                           and rep["unique_points"]
                           and not rep.get("schema_errors")
                           and not rep.get("schema_errors_as_promoted_text"))
    return rep


# ---------------------------------------------------------------------------
# Selftests
# ---------------------------------------------------------------------------
def selftest():
    results = []

    def check(name, cond, detail=None):
        results.append({"name": name, "ok": bool(cond), "detail": detail})

    # fixtures: valid independent sets
    # d=1: {0,2,4}
    d1 = [[0], [2], [4]]
    for m in MAIN_METHODS:
        c, p = METHODS[m](d1, 1)
        check(f"valid_d1_method_{m}", not c, p)
    # d=2 valid 10-point witness (if available from small_d) -- generic fixture:
    # {0,2,4}^2 is independent (differences of 2 mod 7 in each coordinate)
    grid = [[a, b] for a in (0, 2, 4) for b in (0, 2, 4)]
    for m in MAIN_METHODS:
        c, p = METHODS[m](grid, 2)
        check(f"valid_grid_d2_method_{m}", not c, p)
    # d=3 product {0,2,4}^3 has 27 points, independent
    grid3 = [[a, b, c] for a in (0, 2, 4) for b in (0, 2, 4) for c in (0, 2, 4)]
    for m in MAIN_METHODS:
        c, p = METHODS[m](grid3, 3)
        check(f"valid_grid_d3_method_{m}", not c, p)
    # near-conflict: 0 and (1,0,0)
    bad = [[0, 0, 0], [1, 0, 0], [3, 3, 3]]
    for m in MAIN_METHODS:
        c, p = METHODS[m](bad, 3)
        check(f"conflict_delta1_method_{m}", c and p == (0, 1), p)
    # wrap-around conflict: (0,0) and (6,6)
    bad2 = [[0, 0], [6, 6], [3, 3]]
    for m in MAIN_METHODS:
        c, p = METHODS[m](bad2, 2)
        check(f"conflict_wrap_method_{m}", c and p == (0, 1), p)
    # non-conflict at distance 2: 0 and (2,0)
    ok2 = [[0, 0], [2, 0]]
    for m in MAIN_METHODS:
        c, p = METHODS[m](ok2, 2)
        check(f"valid_dist2_method_{m}", not c, p)
    # duplicate
    dup = [[1, 2, 3], [4, 5, 6], [1, 2, 3]]
    for m in MAIN_METHODS:
        c, p = METHODS[m](dup, 3)
        check(f"conflict_duplicate_method_{m}", c and p == (0, 2), p)
    # boundary: difference 3 in one coordinate => non conflict
    b3 = [[0, 0], [3, 0]]
    for m in MAIN_METHODS:
        c, p = METHODS[m](b3, 2)
        check(f"valid_dist3_method_{m}", not c, p)

    # chunked path for d=10 (p=1) on a small structured set:
    # every coordinate in {0,2,4}? d=10 grid would be 3^10=59049 points: valid.
    g10 = np.array(list(itertools.product((0, 2, 4), repeat=10)), dtype=np.int64)
    for m in ("bitset", "bitset_np", "boxsum"):
        c, p = METHODS[m](g10.tolist(), 10)
        check(f"valid_grid3_d10_chunked_{m}", not c, p)
    check("valid_grid3_d10_M", len(g10) == 59049, len(g10))
    # inject a single conflict into grid3^10 by moving one point to (1,0,...)
    g10b = g10.tolist()
    g10b[0] = [1] + [0] * 9
    for m in ("bitset", "bitset_np", "boxsum"):
        c, p = METHODS[m](g10b, 10)
        check(f"conflict_injected_d10_chunked_{m}", c, p)

    ok = all(r["ok"] for r in results)
    return {"selftest_ok": ok, "passed": sum(r["ok"] for r in results),
            "total": len(results), "results": results}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="cmd", required=True)

    sp = sub.add_parser("selftest")
    sp.add_argument("--json-out")
    sp.add_argument("--quiet", action="store_true")

    vp = sub.add_parser("verify")
    vp.add_argument("paths", nargs="+")
    vp.add_argument("--methods", default="bitset,boxsum")
    vp.add_argument("--json-out")
    vp.add_argument("--quiet", action="store_true")

    ip = sub.add_parser("info")
    ip.add_argument("path")
    ip.add_argument("--json-out")

    np_ = sub.add_parser("normalize")
    np_.add_argument("path")
    np_.add_argument("out")
    np_.add_argument("--witness-id")
    np_.add_argument("--pod", default="pod3_lower_bound")
    np_.add_argument("--agent", default="qd-p3-w23")
    np_.add_argument("--method", default="normalized input file copy")
    np_.add_argument("--notes")
    np_.add_argument("--sort-points", action="store_true")

    ts = sub.add_parser("thresholds")
    ts.add_argument("--d-min", type=int, default=1)
    ts.add_argument("--d-max", type=int, default=12)

    args = ap.parse_args(argv)
    if args.cmd == "selftest":
        out = selftest()
        if args.json_out:
            Path(args.json_out).write_text(json.dumps(out, indent=1))
        if not args.quiet:
            for r in out["results"]:
                print(("PASS " if r["ok"] else "FAIL ") + r["name"] + ("" if r["ok"] else f"  detail={r['detail']}"))
            print(f"selftest: {out['passed']}/{out['total']} passed, ok={out['selftest_ok']}")
        return 0 if out["selftest_ok"] else 1
    if args.cmd == "verify":
        methods = tuple(m.strip() for m in args.methods.split(",") if m.strip())
        reps = [witness_report(p, methods=methods) for p in args.paths]
        if args.json_out:
            Path(args.json_out).write_text(json.dumps(reps if len(reps) > 1 else reps[0], indent=1))
        if not args.quiet:
            for r in reps:
                if "d" not in r:
                    print(f"{r['path']}: ERROR {r.get('error') or r.get('parse_error')}")
                    continue
                ms = " ".join(f"{k}={'conflict' if v['conflict'] else 'ok'}({v['seconds']}s)"
                              for k, v in r["methods"].items())
                print(f"{r['path']}: d={r['d']} M={r['M']} accepted={r['accepted']} "
                      f"beatsB={r['bound']['beats_certified_baseline']} [{ms}]")
        return 0 if all(r.get("accepted") for r in reps) else 1
    if args.cmd == "info":
        raw = Path(args.path).read_bytes()
        obj, _, origin = load_raw_witness(args.path)
        d = obj["d"]
        M = len(obj["points"])
        out = {"path": args.path, "origin": origin, "d": d, "M": M,
               "claimed_M": obj.get("claimed_M"),
               "raw_sha256": hashlib.sha256(raw).hexdigest(),
               "canonical_sha256": canonical_sha256(obj["points"], d),
               "bound": compare_baseline(M, d),
               "schema_errors": validate_witness_structure(obj) if origin == "json_object" else None}
        if args.json_out:
            Path(args.json_out).write_text(json.dumps(out, indent=1))
        print(json.dumps(out, indent=1))
        return 0
    if args.cmd == "normalize":
        obj = normalize_witness(args.path, witness_id=args.witness_id,
                                pod=args.pod, agent=args.agent, method=args.method,
                                notes=args.notes, sort_points=args.sort_points)
        errs = validate_witness_structure(obj)
        if errs:
            print("schema errors:", errs, file=sys.stderr)
            return 1
        Path(args.out).write_text(json.dumps(obj, separators=(",", ":")))
        print(f"wrote {args.out}: d={obj['d']} M={obj['claimed_M']} "
              f"canonical_sha256={canonical_sha256(obj['points'], obj['d'])}")
        return 0
    if args.cmd == "thresholds":
        for d in range(args.d_min, args.d_max + 1):
            print(f"d={d} threshold_M={threshold(d)}")
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
