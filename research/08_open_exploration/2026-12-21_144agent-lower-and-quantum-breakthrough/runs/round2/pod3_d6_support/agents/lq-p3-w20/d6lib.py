#!/usr/bin/env python3
"""Shared exact/numpy utilities for Z7^6 (117,649 vertices), lq-p3-w20 Round 2."""
from __future__ import annotations

import hashlib
import itertools
import json
from pathlib import Path

import numpy as np

N = 7
D = 6
NV = N ** D
HERE = Path(__file__).resolve().parent
POD3_ROOT = HERE.parents[1]
CAMPAIGN_ROOT = HERE.parents[4]
BASE_PATH = POD3_ROOT / "common" / "base" / "witness_d6_M1120.json"
SHARED_VERIFIER = CAMPAIGN_ROOT / "checks" / "verify_lower_and_quantum.py"
POWERS = np.array([N ** (D - 1 - j) for j in range(D)], dtype=np.int32)

# All lexicographic coordinates in base-7 flat-index order.
COORDS = np.indices((N,) * D, dtype=np.uint8).reshape(D, -1).T.copy()
assert COORDS.shape == (NV, D)
assert np.array_equal(COORDS[0], np.array([0] * D, dtype=np.uint8))
assert np.array_equal(COORDS[-1], np.array([6] * D, dtype=np.uint8))
assert np.array_equal(COORDS @ POWERS, np.arange(NV, dtype=np.int32))

# 3^6 = 729 offsets in {-1,0,1}^6.
OFFSETS = np.array(list(itertools.product((-1, 0, 1), repeat=D)), dtype=np.int16)
assert OFFSETS.shape == (729, D)


def encode(point) -> int:
    idx = 0
    for c in point:
        idx = idx * N + int(c)
    return idx


def decode(idx: int) -> tuple[int, ...]:
    return tuple(int(x) for x in COORDS[int(idx)])


def load_points(path: Path = BASE_PATH) -> list[tuple[int, ...]]:
    obj = json.loads(Path(path).read_text(encoding="utf-8"))
    pts = [tuple(int(x) for x in p) for p in obj["points"]]
    assert len(pts) == int(obj["claimed_M"])
    assert len(set(pts)) == len(pts)
    return pts


def ids_from_points(pts) -> list[int]:
    return [encode(p) for p in pts]


def neigh_idx(idx: int) -> np.ndarray:
    """729 flat indices in the closed cyclic L_inf-radius-1 neighborhood."""
    return neigh_idx_many(np.array([int(idx)], dtype=np.int64))[0]


def neigh_idx_many(ids) -> np.ndarray:
    """Return int32 array shape (m,729) of closed-neighborhood indices."""
    ids = np.asarray(ids, dtype=np.int64)
    base = COORDS[ids].astype(np.int16)  # (m,6)
    c = base[:, None, :] + OFFSETS[None, :, :]  # (m,729,6)
    c %= N
    out = (c.astype(np.int32) * POWERS[None, None, :]).sum(axis=2, dtype=np.int32)
    return out


def counts_from_centers(ids) -> np.ndarray:
    """Closed-neighborhood coverage multiplicity at every vertex."""
    ids = np.asarray(ids, dtype=np.int64)
    idx = neigh_idx_many(ids).ravel()
    return np.bincount(idx, minlength=NV).astype(np.int32)


def membership(ids) -> np.ndarray:
    m = np.zeros(NV, dtype=bool)
    m[np.asarray(ids, dtype=np.int64)] = True
    return m


def verify_bitmask_ids(ids) -> dict:
    """Method (A): centers bitset S; require closed_3^6(x) intersect S == {x}."""
    ids = [int(i) for i in ids]
    S = 0
    for i in ids:
        S |= 1 << i
    nbytes = (NV + 7) // 8
    worst = 0
    bad = []
    for x in ids:
        qs = neigh_idx(x)
        ba = bytearray(nbytes)
        for q in qs:
            qi = int(q)
            ba[qi >> 3] |= 1 << (qi & 7)
        m = int.from_bytes(ba, "little")
        c = (m & S).bit_count()
        if c > worst:
            worst = c
        if c != 1:
            bad.append(x)
    return {
        "method": "big-integer centers bitset S; closed_3^6(x) & S == {x}",
        "distinct_points": S.bit_count(),
        "max_centers_in_any_closed_neighborhood": worst,
        "bad_center_indices_first_10": bad[:10],
        "zero_conflict": S.bit_count() == len(ids) and len(bad) == 0,
    }


def verify_pairwise_ids(ids) -> dict:
    """Method (B): direct pure-integer pairwise cyclic Chebyshev check."""
    pts = [decode(int(i)) for i in ids]
    bad = []
    min_md = 99
    pairs = 0
    for u in range(len(pts)):
        pu = pts[u]
        for v in range(u + 1, len(pts)):
            pv = pts[v]
            pairs += 1
            md = 0
            for j in range(D):
                diff = abs(pu[j] - pv[j])
                if diff > 3:
                    diff = 7 - diff
                if diff > md:
                    md = diff
            if md < min_md:
                min_md = md
            if md < 2:
                bad.append([u, v, md])
                if len(bad) >= 10:
                    return {
                        "method": "direct pairwise cyclic-coordinate Chebyshev loop (pure integers)",
                        "pairs_tested": pairs,
                        "min_chebyshev_distance": min_md,
                        "conflict_pairs_first_10": bad,
                        "zero_conflict": False,
                    }
    return {
        "method": "direct pairwise cyclic-coordinate Chebyshev loop (pure integers)",
        "pairs_tested": pairs,
        "min_chebyshev_distance": min_md,
        "conflict_pairs_first_10": bad,
        "zero_conflict": len(bad) == 0,
    }


def verify_ids_double(ids) -> dict:
    a = verify_bitmask_ids(ids)
    b = verify_pairwise_ids(ids)
    return {"M": len(ids), "bitmask": a, "pairwise": b,
            "both_zero_conflict": bool(a["zero_conflict"] and b["zero_conflict"])}


def sha256_file(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path: Path, obj) -> None:
    Path(path).write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")


def witness_json(ids, witness_id: str, method: str, notes: str) -> dict:
    return {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": 6,
        "claimed_M": len(ids),
        "points": [list(decode(i)) for i in ids],
        "source": {"pod": "pod3_d6_support", "agent": "lq-p3-w20", "method": method},
        "notes": notes,
    }


if __name__ == "__main__":
    # Tiny self-check of encoding and neighborhood symmetry.
    for i in [0, 1, 7, 12345, 117648]:
        ni = neigh_idx(i)
        assert len(ni) == 729 and len(set(ni.tolist())) == 729
        assert i in set(ni.tolist())
    print("d6lib self-check OK; NV=", NV, "neigh size=", 729)
