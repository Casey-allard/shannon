#!/usr/bin/env python3
"""Worker p3-w13: finite-level volume/entropy deficit diagnostic on the five
staged record codes of C7^{\\boxtimes d}, d = 4,5,6,7.

Metric (natural logs):
    Delta_d(I) = log 7 - log(|I|)/d = (1/d) log(7^d / |I|)
    m_d        = min_{I in R_d} Delta_d(I)

where R_4 = {M108}, R_5 = {M367}, R_6 = {M1109},
R_7 = {M3670, M3686}.  This is the per-coordinate Shannon-entropy deficit
of the uniform law on the code relative to the uniform law on the full
ambient grid Z_7^d.  It depends ONLY on the verified code size M.

Every stored coordinate is read; size, dimension, coordinate range,
uniqueness, and independence (zero adjacent pairs in {0,+-1}^d via
exact-rounded FFT autocorrelation) are verified for every code.

The output is a finite-level, lower-bound-side entropy diagnostic.  A
positive value is NOT an upper bound on Theta(C7) and NOT an obstruction
certificate.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
stdout is a single JSON object.
"""
from __future__ import annotations

import itertools
import json
import math
import os
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np

WORKER = "p3-w13"
POD = "pod3_globald"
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
EXPECTED_APPROX = {4: 0.775, 5: 0.765, 6: 0.777, 7: 0.772}
CAVEAT = (
    "Finite-level lower-bound-side entropy diagnostic depending only on the verified "
    "code size M. A positive value is NOT an upper bound on Theta(C7) and is NOT an "
    "obstruction certificate; it does not rule out any independent set or prove any "
    "all-d statement."
)


def _entropy_deficit(d: int, m: int) -> float:
    """(1/d) * ln(7^d / m), correctly rounded to double via 60-digit Decimal."""
    with localcontext() as ctx:
        ctx.prec = 60
        value = (Decimal(7 ** d) / Decimal(m)).ln() / Decimal(d)
    return float(value)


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
    """Return unordered adjacent pairs inside the code via exact-rounded FFT autocorrelation."""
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
    total -= len(pts)  # remove diagonal e = 0
    if total < 0 or total % 2:
        raise ValueError("invalid adjacent-pair count")
    return total // 2


def main() -> None:
    repo = _find_repo_root(Path(__file__).resolve().parent)
    records_out: list[dict] = []
    by_dim: dict[int, list[tuple[float, str]]] = {4: [], 5: [], 6: [], 7: []}

    for rec in RECORDS:
        d = int(rec["d"])
        m_declared = int(rec["M"])
        path = repo / rec["rel"]
        if not path.is_file():
            raise FileNotFoundError(str(path))
        if rec["kind"] == "txt":
            pts = _read_txt(path, d)
        elif rec["kind"] == "json":
            pts = _read_json(path, d)
        else:
            raise ValueError(f"unknown record kind {rec['kind']!r}")
        stored_count = len(pts)
        unique_count = len(set(pts))
        if stored_count != m_declared:
            raise ValueError(
                f"{rec['name']}: verified size {stored_count} != declared M {m_declared}"
            )
        if unique_count != m_declared:
            raise ValueError(
                f"{rec['name']}: unique points {unique_count} != declared M {m_declared}"
            )
        adjacent_pairs = _independence_pairs(pts, d)
        if adjacent_pairs != 0:
            raise ValueError(f"{rec['name']}: stored code has {adjacent_pairs} adjacent pairs")

        m = float(stored_count)
        log_m = math.log(m)
        log_grid = float(d) * math.log(7.0)
        deficit = _entropy_deficit(d, stored_count)
        baseline = (3.0 / 7.0) ** d
        m_root = m ** (1.0 / float(d))
        entry = {
            "name": rec["name"],
            "d": d,
            "M_declared": m_declared,
            "path": rec["rel"],
            "stored_count": stored_count,
            "unique_count": unique_count,
            "verified_size": stored_count == m_declared and unique_count == m_declared,
            "dimensions_ok": True,
            "coordinates_in_Z7": True,
            "independent": adjacent_pairs == 0,
            "adjacent_pairs": adjacent_pairs,
            "log_M_nats": log_m,
            "d_log_7_nats": log_grid,
            "deficit_per_coord_nats": deficit,
            "deficit_per_coord_bits": deficit / math.log(2.0),
            "M_root": m_root,
            "M_over_7_pow_d": m / (7.0 ** d),
            "local_baseline_decay_(3/7)^d": baseline,
            "beats_local_decay": deficit > baseline,
            "excess_over_local_decay": deficit - baseline,
            "ratio_to_local_decay": deficit / baseline,
        }
        records_out.append(entry)
        by_dim[d].append((deficit, rec["name"]))

    per_dimension: dict[str, dict] = {}
    values: dict[str, float] = {}
    for d in (4, 5, 6, 7):
        if not by_dim[d]:
            raise ValueError(f"no staged record code at d={d}")
        margin, argmin_name = min(by_dim[d], key=lambda pair: pair[0])
        baseline = (3.0 / 7.0) ** d
        per_dimension[f"d{d}"] = {
            "d": d,
            "staged_codes": [name for _, name in by_dim[d]],
            "staged_code_count": len(by_dim[d]),
            "argmin_record": argmin_name,
            "margin_nats_per_coord": margin,
            "margin_bits_per_coord": margin / math.log(2.0),
            "local_baseline_decay_(3/7)^d": baseline,
            "beats_local_decay": margin > baseline,
            "excess_over_local_decay": margin - baseline,
            "ratio_to_local_decay": margin / baseline,
            "matches_assignment_approx": abs(margin - EXPECTED_APPROX[d]) < 1e-3,
        }
        values[f"d{d}"] = margin

    gate_required_beats = {f"d{d}": bool(values[f"d{d}"] > (3.0 / 7.0) ** d) for d in (5, 6, 7)}
    all_records_verified = all(
        r["verified_size"] and r["dimensions_ok"] and r["coordinates_in_Z7"] and r["independent"]
        for r in records_out
    )
    all_checks_pass = (
        all_records_verified
        and all(gate_required_beats.values())
        and all(per_dimension[f"d{d}"]["matches_assignment_approx"] for d in (4, 5, 6, 7))
    )

    out = {
        "worker": WORKER,
        "pod": POD,
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": DIRECTION,
        "log_base": "natural",
        "formula": "Delta_d(I) = (1/d) * log(7^d / |I|) = log(7) - log(M)/d; m_d = min over staged records at d",
        "definition": (
            "Per-coordinate Shannon-entropy deficit of the uniform distribution on a code "
            "I subset Z_7^d (entropy log M) relative to the uniform distribution on the full "
            "ambient grid Z_7^d (entropy d log 7), in nats; m_d is the minimum over all "
            "staged record codes at dimension d."
        ),
        "records": records_out,
        "per_dimension": per_dimension,
        "values": values,
        "gate_required_beats_local_decay": gate_required_beats,
        "all_records_verified": all_records_verified,
        "all_checks_pass": all_checks_pass,
        "caveat": CAVEAT,
    }
    if not all_checks_pass:
        raise AssertionError("internal verification failed")
    os.write(1, (json.dumps(out, sort_keys=True, indent=2) + "\n").encode("utf-8"))


if __name__ == "__main__":
    main()
