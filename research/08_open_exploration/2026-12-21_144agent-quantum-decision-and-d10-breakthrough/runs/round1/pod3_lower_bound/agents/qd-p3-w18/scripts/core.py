#!/usr/bin/env python3
"""Core exact utilities for qd-p3-w18 (d=11 twisted-phase BP/WP decimation).

All arithmetic that decides a claim is exact Python integer / integer numpy.
Pinned: numpy 2.5.4, scipy 1.18.1.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT_DIR = HERE.parent
CAMPAIGN = AGENT_DIR.parents[4]          # .../2026-12-21_144agent-quantum-decision-and-d10-breakthrough
PRIOR = CAMPAIGN.parent / "2026-12-21_144agent-lower-and-quantum-breakthrough"

# Certified baseline: B = 32588407547461085 / 10^16 = 3.2588407547461085
BASE_NUM = 32588407547461085
BASE_DEN = 10 ** 16


def exact_beats_baseline(M: int, d: int) -> bool:
    """M^(1/d) > B  <=>  M * 10^(16d) > 32588407547461085^d  (pure integers)."""
    return int(M) * (10 ** (16 * d)) > BASE_NUM ** d


def exact_threshold(d: int) -> int:
    """Least integer M with M > B^d."""
    # floor((BASE_NUM/BASE_DEN)^d) + 1, exact via integer nth root of BASE_NUM^d//BASE_DEN^d
    num = BASE_NUM ** d
    den = BASE_DEN ** d
    q = num // den
    # floor of rational num/den is q; B^d is not an integer (B endpoints .1085 not 0 at d>=1)
    return q + 1


def root_float(M: int, d: int) -> float:
    return float(M) ** (1.0 / d)


# ---------------------------------------------------------------- seed loading
def _load_txt(path: Path):
    pts = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            pts.append([int(x) for x in line.split()])
    return np.asarray(pts, dtype=np.int64)


def _load_json_points(path: Path):
    with open(path, "r", encoding="utf-8") as f:
        obj = json.load(f)
    if isinstance(obj, dict) and "points" in obj:
        return np.asarray(obj["points"], dtype=np.int64), obj
    raise ValueError(f"no points in {path}")


def seed_paths():
    """Known packings. Campaign seeds are authoritative; d1,d2,d3,d4,d7 come from the
    read-only prior campaign's verified seed/record files."""
    return {
        1: PRIOR / "runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d1_M3.json",
        2: PRIOR / "runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d2_M10.json",
        3: PRIOR / "runs/round2/pod5_lean_round2/agents/lq-p5-w16/witness_d3_M33.json",
        4: PRIOR / "seeds/d4_M108.txt",
        5: CAMPAIGN / "seeds/d5_M367.txt",
        6: CAMPAIGN / "seeds/d6_M1120.json",
        7: PRIOR / "seeds/d7_M3686.txt",
        8: CAMPAIGN / "seeds/d8_M12143.txt",
        10: CAMPAIGN / "seeds/d10_M134705.json",
    }


def load_seed(d: int):
    p = seed_paths()[d]
    if p.suffix == ".txt":
        return _load_txt(p)
    pts, _ = _load_json_points(p)
    return pts


def load_all_seeds():
    out = {}
    for d in sorted(seed_paths()):
        out[d] = load_seed(d)
    return out


# ---------------------------------------------------------------- exact checks
def is_independent_dense(points: np.ndarray, d: int) -> bool:
    """Exact check via dense Z7^d separable box convolution. Only for d<=8."""
    assert d <= 8
    grid = np.zeros((7,) * d, dtype=np.int32)
    idx = tuple(points[:, i] for i in range(d))
    np.add.at(grid, idx, 1)
    if bool((grid > 1).any()):
        return False
    arr = grid
    for ax in range(d):
        arr = arr + np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax)
    # every occupied cell's closed-neighbour box must contain exactly that one point
    return bool((arr[idx] == 1).all())


def is_independent_via_blocks(factors, d=None) -> bool:
    """Cartesian product witness: exact by the block lemma after checking each factor."""
    for f in factors:
        fd = f.shape[1]
        if fd <= 8:
            if not is_independent_dense(f, fd):
                return False
        else:
            raise ValueError("factor too large for dense check")
    return True


def encode_points(points: np.ndarray) -> np.ndarray:
    """Base-7 key for each point (uint64 sufficient for d<=22)."""
    d = points.shape[1]
    key = np.zeros(points.shape[0], dtype=np.uint64)
    pw = np.uint64(1)
    for i in range(d):
        key += points[:, i].astype(np.uint64) * pw
        pw *= np.uint64(7)
    return key


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_witness(path: Path, witness_id: str, d: int, points, source=None, notes=None):
    pts = [[int(v) for v in row] for row in points]
    obj = {
        "witness_id": witness_id,
        "kind": "discrete_z7",
        "d": int(d),
        "claimed_M": len(pts),
        "points": pts,
        "source": source or {
            "pod": "pod3_lower_bound",
            "agent": "qd-p3-w18",
            "method": "explicit materialized Z7^d code from twisted-phase BP/WP decimation pipeline",
        },
    }
    if notes:
        obj["notes"] = notes
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(obj, f, separators=(",", ":"))
        f.write("\n")
    return obj


# ---------------------------------------------------------------- product tools
def product(points_list):
    """Strong-product (Cartesian concatenation) independent set."""
    out = np.zeros((1, 0), dtype=np.int64)
    for P in points_list:
        P = np.asarray(P, dtype=np.int64)
        a = out.shape[0]
        b = P.shape[0]
        out = np.concatenate(
            [np.repeat(out, b, axis=0), np.tile(P, (a, 1))], axis=1
        )
    return out


def best_pure_product(d: int, sizes: dict):
    """Exact unbounded knapsack over factor dimensions (strong product)."""
    best = {0: (1, ())}
    for n in range(1, d + 1):
        b = (0, None)
        for k, m in sizes.items():
            if 1 <= k <= n:
                v = best[n - k][0] * m
                if v > b[0]:
                    b = (v, best[n - k][1] + (k,))
        best[n] = b
    return best[d]


if __name__ == "__main__":
    # tiny deterministic self-check
    assert exact_threshold(5) == 368
    assert exact_threshold(6) == 1198
    assert exact_threshold(8) == 12721
    assert exact_threshold(10) == 135093
    assert exact_threshold(11) == 440246
    assert exact_threshold(12) == 1434689
    assert not exact_beats_baseline(411040, 11)
    assert exact_beats_baseline(440246, 11)
    assert not exact_beats_baseline(440245, 11)
    sizes = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367, 6: 1120, 7: 3686, 8: 12143, 9: 39636, 10: 134705}
    for d in range(1, 13):
        M, parts = best_pure_product(d, sizes)
        print(f"d={d:2d} best pure product M={M:>12d} parts={parts} "
              f"root={root_float(M,d):.12f} beatsB={exact_beats_baseline(M,d)} "
              f"threshold={exact_threshold(d)}")
    print("core self-check OK")
