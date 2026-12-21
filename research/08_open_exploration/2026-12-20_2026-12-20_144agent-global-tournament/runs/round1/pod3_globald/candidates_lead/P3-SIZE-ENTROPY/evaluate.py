#!/usr/bin/env python3
"""Standalone Species-1 evaluator for P3-SIZE-ENTROPY.

Certified margin (natural logs), for each d:
    m_d = min over staged record codes I at dimension d of
          (1/d) * log(7^d / |I|)
        = log 7 - log(M)/d,
the per-coordinate entropy deficit of the uniform law on the code relative
to the uniform law on the full ambient grid Z_7^d.

The five staged record codes are read from their actual stored coordinate
files.  For each code the evaluator verifies, from all stored coordinates:
  * the exact point count equals the declared size M,
  * every point has d coordinates in {0,...,6},
  * all points are distinct,
  * the code is an independent set of C7^{\\boxtimes d} (zero adjacent pairs
    in the difference set {0,+1,-1}^d), using exact-rounded autocorrelation.

stdout is ONLY the required Species-1 JSON object.
Run with: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error evaluate.py
"""
from __future__ import annotations

import itertools
import json
import os
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np

CANDIDATE_ID = "P3-SIZE-ENTROPY"
METRIC_NAME = "volume_entropy_deficit_per_coord"
DIRECTION = "higher_is_better"
SEED_DIR = "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
RECORDS = (
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt",
     "rel": SEED_DIR + "/seed_d4_108.txt"},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt",
     "rel": SEED_DIR + "/seed_d5_367.txt"},
    {"name": "M1109_d6", "d": 6, "M": 1109, "kind": "txt",
     "rel": SEED_DIR + "/seed_d6_1109.txt"},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json",
     "rel": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt",
     "rel": SEED_DIR + "/seed_d7_3686.txt"},
)


def _find_repo_root(start: Path) -> Path:
    marker = SEED_DIR + "/seed_d4_108.txt"
    cur = start.resolve()
    for _ in range(32):
        if (cur / marker).is_file():
            return cur
        if cur.parent == cur:
            break
        cur = cur.parent
    raise FileNotFoundError(f"cannot locate repository root above {start}")


def _read_txt(path: Path, d: int) -> list[tuple[int, ...]]:
    pts: list[tuple[int, ...]] = []
    with open(path, "r", encoding="utf-8") as fh:
        for lineno, line in enumerate(fh, 1):
            toks = line.split()
            if not toks:
                continue
            if len(toks) != d:
                raise ValueError(f"{path}:{lineno}: expected {d} coordinates, got {len(toks)}")
            row: list[int] = []
            for tok in toks:
                val = int(tok)
                if not 0 <= val < 7:
                    raise ValueError(f"{path}:{lineno}: coordinate {val} outside Z_7")
                row.append(val)
            pts.append(tuple(row))
    return pts


def _read_json(path: Path, d: int) -> list[tuple[int, ...]]:
    with open(path, "r", encoding="utf-8") as fh:
        obj = json.load(fh)
    if not isinstance(obj, dict):
        raise ValueError(f"{path}: top-level JSON is not an object")
    if int(obj["d"]) != d:
        raise ValueError(f"{path}: header d={obj['d']} != expected {d}")
    if int(obj["size"]) != len(obj["vertices"]):
        raise ValueError(f"{path}: header size={obj['size']} != len(vertices)={len(obj['vertices'])}")
    pts: list[tuple[int, ...]] = []
    for idx, vert in enumerate(obj["vertices"]):
        if len(vert) != d:
            raise ValueError(f"{path}: vertex {idx} has {len(vert)} coordinates, expected {d}")
        row: list[int] = []
        for val in vert:
            if isinstance(val, bool) or int(val) != val:
                raise ValueError(f"{path}: vertex {idx} has non-integer coordinate {val!r}")
            ival = int(val)
            if not 0 <= ival < 7:
                raise ValueError(f"{path}: vertex {idx} coordinate {ival} outside Z_7")
            row.append(ival)
        pts.append(tuple(row))
    return pts


def _independence_pairs(pts: list[tuple[int, ...]], d: int) -> int:
    """Exact-rounded FFT autocorrelation audit; returns unordered adjacent pairs."""
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    r = np.fft.ifftn(np.abs(xh) ** 2).real
    total = 0
    for e in itertools.product((0, 1, 6), repeat=d):
        val = float(r[e])
        rounded = round(val)
        if abs(val - rounded) > 1e-6:
            raise ValueError(f"non-integer autocorrelation {val} at shift {e}")
        total += int(rounded)
    total -= len(pts)  # remove the diagonal e = 0 contribution
    if total < 0 or total % 2:
        raise ValueError("invalid adjacent-pair count")
    return total // 2


def _entropy_deficit(d: int, m: int) -> float:
    """(1/d) * ln(7^d / m), correctly rounded to double via 60-digit Decimal."""
    with localcontext() as ctx:
        ctx.prec = 60
        value = (Decimal(7 ** d) / Decimal(m)).ln() / Decimal(d)
    return float(value)


def main() -> None:
    repo = _find_repo_root(Path(__file__).resolve().parent)
    per_dim: dict[int, list[float]] = {4: [], 5: [], 6: [], 7: []}
    for rec in RECORDS:
        d = int(rec["d"])
        m_declared = int(rec["M"])
        path = repo / rec["rel"]
        if rec["kind"] == "txt":
            pts = _read_txt(path, d)
        elif rec["kind"] == "json":
            pts = _read_json(path, d)
        else:
            raise ValueError(f"unknown record kind {rec['kind']!r}")
        if len(pts) != m_declared:
            raise ValueError(
                f"{rec['name']}: verified size {len(pts)} != declared M {m_declared}"
            )
        if len(set(pts)) != len(pts):
            raise ValueError(f"{rec['name']}: duplicate stored points")
        adjacent_pairs = _independence_pairs(pts, d)
        if adjacent_pairs != 0:
            raise ValueError(f"{rec['name']}: stored code has {adjacent_pairs} adjacent pairs")
        margin = _entropy_deficit(d, len(pts))
        per_dim[d].append(margin)
        if per_dim[d][-1] != margin:
            raise AssertionError("margin recomputation mismatch")

    values = {f"d{d}": min(per_dim[d]) for d in (4, 5, 6, 7)}
    payload = {
        "candidate_id": CANDIDATE_ID,
        "direction": DIRECTION,
        "metric_name": METRIC_NAME,
        "species": "species1",
        "values": values,
    }
    # stdout: ONLY the required Species-1 JSON object, nothing else.
    os.write(1, (json.dumps(payload, sort_keys=True, indent=2) + "\n").encode("utf-8"))


if __name__ == "__main__":
    main()
