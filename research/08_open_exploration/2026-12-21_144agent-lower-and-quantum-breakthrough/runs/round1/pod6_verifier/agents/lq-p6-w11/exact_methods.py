"""Exact zero-conflict algorithms for discrete Z7^d independent-set witnesses.

Input convention: ``points`` is a sequence of length-d sequences of Python ints
in 0..6.  Schema/type strictness is handled by ``discrete_format.py``; these
routines are pure exact algorithms and are also usable by the tests directly.

Conflict definition (WITNESS_FORMAT.md):
    x, y conflict  <=>  for every coordinate i,
        min(|x_i - y_i|, 7 - |x_i - y_i|) <= 1.
Two distinct points conflict iff their difference lies in {-1,0,1}^d (mod 7).

Methods implemented
-------------------
direct_python        O(M^2 d) reference pairwise cyclic-Chebyshev scan.
direct_numpy         O(M^2 d) pairwise scan vectorised in int16 numpy (independent
                     of any bitmask logic).
universe_bitmask     Big-int bitmask over the full base-7 universe Z7^d
                     (7^d bits).  Exact, memory O(7^d) bits; only small d.
point_bitsets        Big-int bitmask over the M point *indices*: for each
                     coordinate i and value v, a bitset B[i][v] of all indices
                     j with x_j[i] within +-1 of v.  Candidate set for point j
                     is AND_i B[i][x_j[i]], which always contains j; j is in
                     conflict iff the AND has any other bit.  Memory
                     O(7 d M) bits, time O(d M^2 / word) worst case with early
                     exit.  This is the recommended scalable exact method.
trie                 Prefix-trie neighbour search (exact direct method, no
                     bitmasks).  Useful as an independent check for moderate
                     M; measured slower than point_bitsets.
"""

from __future__ import annotations

import numpy as np

MOD = 7


class MethodUnavailable(RuntimeError):
    """Raised when an exact method refuses a size for memory/time safety."""


def _pts(points, d):
    pts = [tuple(int(v) for v in p) for p in points]
    for p in pts:
        if len(p) != d:
            raise ValueError("point arity does not match d")
    return pts


# ---------------------------------------------------------------------------
# 1. Direct pairwise cyclic-Coordinate / Chebyshev check (pure Python)
# ---------------------------------------------------------------------------
def direct_python(points, d, max_report=5):
    pts = _pts(points, d)
    n = len(pts)
    count = 0
    first = []
    for a in range(n):
        pa = pts[a]
        for b in range(a + 1, n):
            pb = pts[b]
            conflict = True
            for i in range(d):
                diff = pa[i] - pb[i]
                if diff < 0:
                    diff = -diff
                if diff > 3:
                    diff = 7 - diff
                if diff >= 2:
                    conflict = False
                    break
            if conflict:
                count += 1
                if len(first) < max_report:
                    first.append([a, b])
    return {
        "method": "direct_python",
        "d": d,
        "M": n,
        "valid": count == 0,
        "conflict_pairs": count,
        "first_conflicts": first,
    }


# ---------------------------------------------------------------------------
# 2. Direct pairwise cyclic-Chebyshev check (numpy, exact integer arithmetic)
# ---------------------------------------------------------------------------
def direct_numpy(points, d, max_report=5, max_n=40000, temp_bytes=64_000_000):
    """Vectorised O(M^2 d) direct scan; exact int16 arithmetic.

    Memory per chunk is bounded to roughly ``temp_bytes``.  Refuses M > max_n
    because O(M^2) work is not memory/time safe at high-d record scale.
    """
    pts = _pts(points, d)
    n = len(pts)
    if n > max_n:
        raise MethodUnavailable(
            "direct_numpy refused: M=%d exceeds max_n=%d (O(M^2) work)" % (n, max_n)
        )
    if n < 2:
        return {
            "method": "direct_numpy",
            "d": d,
            "M": n,
            "valid": True,
            "conflict_pairs": 0,
            "first_conflicts": [],
        }
    arr = np.asarray(pts, dtype=np.int16)
    # bytes per candidate row: int16 diff (d*2) + bool near (1); keep margin for
    # the subtraction temporaries.
    per_row = max(1, n * (d * 2 + 3))
    chunk = max(1, min(n, temp_bytes // per_row))
    cols = np.arange(n, dtype=np.int32)
    count = 0
    first = []
    for i0 in range(0, n, chunk):
        i1 = min(n, i0 + chunk)
        rows = arr[i0:i1]
        diff = np.abs(rows[:, None, :] - arr[None, :, :])
        np.minimum(diff, 7 - diff, out=diff)
        near = np.all(diff <= 1, axis=2)
        ridx = np.arange(i0, i1, dtype=np.int32)[:, None]
        near &= cols[None, :] > ridx  # upper triangle only, no self pairs
        cnt = int(np.count_nonzero(near))
        if cnt:
            count += cnt
            if len(first) < max_report:
                for r, c in np.argwhere(near):
                    first.append([int(i0 + int(r)), int(c)])
                    if len(first) >= max_report:
                        break
    return {
        "method": "direct_numpy",
        "d": d,
        "M": n,
        "valid": count == 0,
        "conflict_pairs": count,
        "first_conflicts": first,
    }


# ---------------------------------------------------------------------------
# 3. Universe big-int bitmask over Z7^d (base-7 index = one bit)
# ---------------------------------------------------------------------------
def universe_nbits(d):
    return 7 ** d


def conflicts_universe_bitmask(points, d, max_bits=1 << 30, max_report=5):
    """Exact check by dilating the occupied universe bitmask.

    Bit index of x is sum_i x_i * 7^i.  Let S be the set bitmask.  For each
    coordinate i, cyclic +1/-1 digit rotations are implemented with bit shifts
    and periodic digit masks.  DP keeps A0 = S (no nonzero offset yet) and
    A1 = union over nonzero offsets processed so far.  At the end
        A1 = union_{delta in {-1,0,1}^d, delta != 0} (S + delta)
    and S is independent iff (A1 & S) == 0.
    """
    nbits = 7 ** d
    if nbits > max_bits:
        raise MethodUnavailable(
            "universe_bitmask refused: 7^%d = %d bits (%.3f GiB) exceeds "
            "max_bits=%d" % (d, nbits, nbits / 8 / 2**30, max_bits)
        )
    pts = _pts(points, d)
    n = len(pts)
    full = (1 << nbits) - 1
    S = 0
    for p in pts:
        idx = 0
        for v in reversed(p):
            idx = idx * 7 + v
        S |= 1 << idx
    if S.bit_count() != n:
        return {
            "method": "universe_bitmask",
            "d": d,
            "M": n,
            "valid": False,
            "error": "duplicate points in input (bit count mismatch)",
            "universe_bits": nbits,
            "first_conflicts": [],
        }
    moved = 0
    for i in range(d):
        s = 7 ** i
        period = 7 * s
        # periodic masks of s ones every period bits (period divides nbits)
        rep = full // ((1 << period) - 1)
        low = ((1 << s) - 1) * rep          # digit i == 0
        top = low << (6 * s)                # digit i == 6
        not_low = full ^ low
        not_top = full ^ top
        inc_S = ((S & not_top) << s) | ((S & top) >> (6 * s))
        dec_S = ((S & not_low) >> s) | ((S & low) << (6 * s))
        if moved:
            inc_m = ((moved & not_top) << s) | ((moved & top) >> (6 * s))
            dec_m = ((moved & not_low) >> s) | ((moved & low) << (6 * s))
            moved = moved | inc_m | dec_m | inc_S | dec_S
        else:
            moved = inc_S | dec_S
        # free large temporaries early
        del low, top, not_low, not_top, inc_S, dec_S
    hit = moved & S
    targets = hit.bit_count()
    first = []
    if targets and max_report:
        h = hit
        while h and len(first) < max_report:
            lsb = h & -h
            bitpos = lsb.bit_length() - 1
            first.append({"target_base7_index": bitpos})
            h ^= lsb
    return {
        "method": "universe_bitmask",
        "d": d,
        "M": n,
        "valid": targets == 0,
        "conflicting_target_points": targets,
        "first_conflicts": first,
        "universe_bits": nbits,
        "universe_bytes": nbits // 8,
    }


# ---------------------------------------------------------------------------
# 4. Point-index big-int bitset intersection (recommended scalable method)
# ---------------------------------------------------------------------------
def conflicts_point_bitsets(points, d, max_report=5, stop_first=False):
    """Exact check with O(7 d M) bits of memory (coordinate-value bitsets).

    For coordinate i and value v:
        B[i][v] = bitmask over j=0..M-1 with min(|x_j[i]-v|, 7-|..|) <= 1.
    Then  C_j = AND_i B[i][x_j[i]]  is the set of points within Chebyshev
    distance 1 of x_j.  It always contains bit j; x_j is in conflict iff C_j
    has any other bit.  ANDs early-exit as soon as C_j is a single bit.
    """
    pts = points
    n = len(pts)
    if n < 2:
        return {
            "method": "point_index_bitset",
            "d": d,
            "M": n,
            "valid": True,
            "conflicting_points": 0,
            "conflict_pairs": 0,
            "first_conflicts": [],
            "stopped_early": False,
        }
    nbytes = (n + 7) // 8
    bufs = [[bytearray(nbytes) for _ in range(7)] for _ in range(d)]
    for j, p in enumerate(pts):
        byte = j >> 3
        bit = 1 << (j & 7)
        for i in range(d):
            v = p[i]
            row = bufs[i]
            row[v][byte] |= bit
            row[v - 1 if v else 6][byte] |= bit
            row[v + 1 if v < 6 else 0][byte] |= bit
    bits = [[int.from_bytes(buf, "little") for buf in row] for row in bufs]
    del bufs
    first = []
    seen = set()
    bad_points = 0
    stopped = False
    # local bindings for speed
    bits0 = bits[0]
    bits_rest = bits[1:]
    for j, p in enumerate(pts):
        c = bits0[p[0]]
        if c & (c - 1):
            for i in range(1, d):
                c &= bits_rest[i - 1][p[i]]
                if not (c & (c - 1)):
                    break
        if c & (c - 1):
            bad_points += 1
            if len(first) < max_report:
                other = c ^ (1 << j)
                if other:
                    k = (other & -other).bit_length() - 1
                    pair = (j, k) if j < k else (k, j)
                    if pair not in seen:
                        seen.add(pair)
                        first.append([int(pair[0]), int(pair[1])])
            if stop_first:
                stopped = True
                break
    return {
        "method": "point_index_bitset",
        "d": d,
        "M": n,
        "valid": bad_points == 0,
        "conflicting_points": bad_points,
        "conflict_pairs_at_least": len(seen),
        "first_conflicts": first,
        "stopped_early": stopped,
    }


# ---------------------------------------------------------------------------
# 5. Prefix-trie neighbour search (independent direct method, no bitmasks)
# ---------------------------------------------------------------------------
def conflicts_trie(points, d, max_report=5, stop_first=False, max_nodes=4_000_000):
    """Exact conflict check by trie traversal over +-1 coordinate windows.

    Builds a trie on the first d-1 coordinates; leaves map last coordinate to
    point indices.  For each point x it traverses only children whose
    coordinate is in {x_i-1, x_i, x_i+1} (mod 7).  Any other index reached at a
    leaf is a conflicting point.  Independent of all bitmask methods.
    """
    pts = _pts(points, d)
    n = len(pts)
    if n < 2:
        return {
            "method": "trie",
            "d": d,
            "M": n,
            "valid": True,
            "conflicting_points": 0,
            "first_conflicts": [],
            "nodes": 1,
            "stopped_early": False,
        }
    root = {}
    nodes = 1
    # iterative insertion
    for j, p in enumerate(pts):
        node = root
        for i in range(d - 1):
            v = p[i]
            nxt = node.get(v)
            if nxt is None:
                nxt = {}
                node[v] = nxt
                nodes += 1
                if nodes > max_nodes:
                    raise MethodUnavailable(
                        "trie refused: node count exceeds max_nodes=%d" % max_nodes
                    )
            node = nxt
        last = p[d - 1]
        lst = node.get(last)
        if lst is None:
            node[last] = [j]
        else:
            lst.append(j)

    first = []
    seen = set()
    bad_points = 0
    stopped = False
    for j, p in enumerate(pts):
        found = False

        def walk(node, depth):
            if depth == d - 1:
                v = p[depth]
                for w in (v - 1 if v else 6, v, v + 1 if v < 6 else 0):
                    lst = node.get(w)
                    if lst is not None:
                        for k in lst:
                            if k != j:
                                return k
                return None
            v = p[depth]
            for w in (v - 1 if v else 6, v, v + 1 if v < 6 else 0):
                nxt = node.get(w)
                if nxt is not None:
                    k = walk(nxt, depth + 1)
                    if k is not None:
                        return k
            return None

        k = walk(root, 0)
        if k is not None:
            found = True
        if found:
            bad_points += 1
            pair = (j, k) if j < k else (k, j)
            if len(first) < max_report and pair not in seen:
                seen.add(pair)
                first.append([int(pair[0]), int(pair[1])])
            if stop_first:
                stopped = True
                break
    return {
        "method": "trie",
        "d": d,
        "M": n,
        "valid": bad_points == 0,
        "conflicting_points": bad_points,
        "first_conflicts": first,
        "nodes": nodes,
        "stopped_early": stopped,
    }


# ---------------------------------------------------------------------------
# Convenience: cross-method agreement used in tests
# ---------------------------------------------------------------------------
def is_valid_pair_fast(pts, d):
    """Small helper: True iff zero conflicts, using point_bitsets."""
    return conflicts_point_bitsets(pts, d, max_report=1)["valid"]
