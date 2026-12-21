"""Reusable exact load / dual-method verification / save helpers for discrete Z_7^d witnesses.

Two independent exact zero-conflict methods:
  A. big-integer bitmask method: for each coordinate j and value v build an M-bit
     Python int mask of points with x_j == v.  For each point i the set of points
     conflicting with i is the intersection over j of (mask[j][x_j-1] | mask[j][x_j]
     | mask[j][x_j+1]); exact popcount must be exactly 1 (itself only).
  B. direct cyclic-coordinate Chebyshev test: pure-Python double loop over all
     pairs; a pair conflicts iff for every coordinate min(|a-b|, 7-|a-b|) <= 1.
     Also checks ranges, integer types, distinctness, count.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

Q = 7


def load_points(path: str | Path, d: int | None = None) -> list[tuple[int, ...]]:
    path = Path(path)
    pts: list[tuple[int, ...]] = []
    for ln, line in enumerate(path.read_text().splitlines(), 1):
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        row = tuple(int(t) for t in s.split())
        if d is not None and len(row) != d:
            raise ValueError(f"{path}:{ln}: expected dimension {d}, got {len(row)}")
        pts.append(row)
    return pts


def method_a_bitmask(pts: list[tuple[int, ...]], d: int) -> dict:
    M = len(pts)
    # coordinate / value masks
    masks: list[list[int]] = []
    for j in range(d):
        m = [0] * Q
        for i, p in enumerate(pts):
            v = p[j]
            if not (0 <= v < Q):
                raise ValueError(f"coordinate out of range: {p}")
            m[v] |= 1 << i
        masks.append(m)
    all_bits = (1 << M) - 1
    for i, p in enumerate(pts):
        conflict = all_bits
        for j in range(d):
            v = p[j]
            conflict &= masks[j][(v - 1) % Q] | masks[j][v] | masks[j][(v + 1) % Q]
        cnt = conflict.bit_count()
        if cnt != 1 or (conflict >> i) & 1 != 1:
            return {
                "method": "A_bigint_bitmask",
                "ok": False,
                "first_bad_point_index": i,
                "conflict_count_including_self": int(cnt),
                "note": "pairwise conflict(s) or duplicate point",
                "pairs_conflicting": int(max(0, cnt - (conflict >> i) & 1) * 0),
            }
    return {"method": "A_bigint_bitmask", "ok": True, "num_points": M, "d": d,
            "max_conflicts_including_self": 1, "bit_length": int(M)}


def method_b_direct(pts: list[tuple[int, ...]], d: int) -> dict:
    M = len(pts)
    seen: set[tuple[int, ...]] = set()
    for p in pts:
        if len(p) != d:
            return {"method": "B_direct_cyclic_chebyshev", "ok": False, "reason": "wrong dimension"}
        if any(not isinstance(x, int) or isinstance(x, bool) or not (0 <= x < Q) for x in p):
            return {"method": "B_direct_cyclic_chebyshev", "ok": False, "reason": f"bad coordinate {p}"}
        if p in seen:
            return {"method": "B_direct_cyclic_chebyshev", "ok": False, "reason": f"duplicate {p}"}
        seen.add(p)
    bad = 0
    first_bad = None
    pairs = 0
    for i in range(M):
        pi = pts[i]
        for k in range(i + 1, M):
            pk = pts[k]
            pairs += 1
            conflict = True
            for j in range(d):
                diff = abs(pi[j] - pk[j])
                cd = diff if diff <= Q - diff else Q - diff
                if cd > 1:
                    conflict = False
                    break
            if conflict:
                bad += 1
                if first_bad is None:
                    first_bad = [list(pi), list(pk)]
    return {"method": "B_direct_cyclic_chebyshev", "ok": bad == 0, "num_points": M, "d": d,
            "pairs_checked": pairs, "conflicting_pairs": bad, "first_bad_pair": first_bad}


def verify_both(pts: list[tuple[int, ...]], d: int) -> dict:
    a = method_a_bitmask(pts, d)
    b = method_b_direct(pts, d)
    return {"ok": bool(a["ok"] and b["ok"]), "method_a": a, "method_b": b}


def save_witness(pts: list[tuple[int, ...]], path: str | Path, *, witness_id: str, d: int,
                 source: dict, notes: str = "") -> dict:
    path = Path(path)
    pts_sorted = sorted((tuple(int(x) for x in p) for p in pts))
    data = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": d,
        "claimed_M": len(pts_sorted),
        "points": [list(p) for p in pts_sorted],
        "source": source,
        "notes": notes,
    }
    path.write_text(json.dumps(data, indent=1) + "\n")
    raw = path.read_bytes()
    return {
        "path": str(path),
        "witness_id": witness_id,
        "d": d,
        "claimed_M": len(pts_sorted),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "bytes": len(raw),
    }
