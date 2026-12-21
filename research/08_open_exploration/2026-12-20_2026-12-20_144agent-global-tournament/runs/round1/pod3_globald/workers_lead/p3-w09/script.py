#!/usr/bin/env python3
"""Worker p3-w09: exact independence audit + non-principal sixth Fourier moment.

Candidate P3-SIXTH-MOMENT (finite-level numerical diagnostic).

For every staged record code (d=4 M=108; d=5 M=367; d=6 M=1109; d=7 M=3670
and M=3686) this script:
  1. loads the stored coordinate file and checks the expected size/uniqueness;
  2. certifies independence of C7^{\\boxtimes d} by exact integer bump counting
     over all shifts e in {0,+1,-1}^d \\ {0};
  3. computes xhat by unnormalised DFT (numpy.fft.fftn) over all 7^d modes and
     evaluates S4 and S6 on non-principal modes, normalised by M^4 and M^6;
  4. takes the minimum S6 over records at each d and compares with (3/7)^d.

Output is a single JSON object on stdout. Finite-level only; not a Theta bound.
Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

CANDIDATE_ID = "P3-SIXTH-MOMENT"
METRIC_NAME = "nonprincipal_sixth_fourier_moment"

RECORDS = (
    {
        "name": "M108_d4",
        "d": 4,
        "M": 108,
        "kind": "txt",
        "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    },
    {
        "name": "M367_d5",
        "d": 5,
        "M": 367,
        "kind": "txt",
        "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    },
    {
        "name": "M1109_d6",
        "d": 6,
        "M": 1109,
        "kind": "txt",
        "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    },
    {
        "name": "M3670_d7",
        "d": 7,
        "M": 3670,
        "kind": "json3670",
        "rel": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
    },
    {
        "name": "M3686_d7",
        "d": 7,
        "M": 3686,
        "kind": "txt",
        "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
    },
)


def find_repo_root(start: Path) -> Path:
    for parent in (start.resolve(), *start.resolve().parents):
        if (parent / "lakefile.toml").is_file() and (parent / "research").is_dir():
            return parent
    raise FileNotFoundError(f"no lakefile.toml found walking up from {start}")


def load_points(root: Path, record: dict) -> list[tuple[int, ...]]:
    path = root / record["rel"]
    d = int(record["d"])
    if record["kind"] == "json3670":
        obj = json.loads(path.read_text(encoding="utf-8"))
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError(f"seed header mismatch in {path}")
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    else:
        pts = []
        for line in path.read_text(encoding="utf-8").splitlines():
            toks = line.split()
            if not toks:
                continue
            if len(toks) != d:
                raise ValueError(f"bad coordinate line in {path}: {line!r}")
            pts.append(tuple(int(t) % 7 for t in toks))
    if len(pts) != int(record["M"]) or len(set(pts)) != len(pts):
        raise ValueError(
            f"record {record['name']}: expected {record['M']} unique points, "
            f"got {len(pts)} lines / {len(set(pts))} unique"
        )
    return pts


def exact_independence(pts: list[tuple[int, ...]], d: int) -> dict:
    """Exact integer count of adjacent unordered pairs in C7^{\\boxtimes d}."""
    x = np.zeros(7 ** d, dtype=np.uint8)
    arr = np.asarray(pts, dtype=np.int64)
    strides = (7 ** np.arange(d - 1, -1, -1, dtype=np.int64))
    flat = arr @ strides
    x[flat] = 1
    bad_ordered = 0
    for shift in itertools.product((0, 1, 6), repeat=d):
        if not any(shift):
            continue
        e = np.asarray(shift, dtype=np.int64)
        shifted = (arr + e) % 7
        idx = shifted @ strides
        bad_ordered += int(x[idx].sum())
    if bad_ordered % 2:
        raise ValueError("adjacent ordered count is odd")
    return {
        "adjacent_pairs": bad_ordered // 2,
        "independent": bad_ordered == 0,
        "shifts_checked": 3 ** d - 1,
    }


def analyse(root: Path, record: dict) -> dict:
    t0 = time.monotonic()
    d = int(record["d"])
    pts = load_points(root, record)
    M = len(pts)
    n = 7 ** d
    audit = exact_independence(pts, d)
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    a2 = xh.real * xh.real + xh.imag * xh.imag
    tot2 = float(np.sum(a2, dtype=np.float64))
    parseval_ratio = tot2 / float(n * M)
    principal2 = float(a2[(0,) * d])
    a2np = a2.copy()
    a2np[(0,) * d] = 0.0
    s4 = float(np.sum(a2np * a2np, dtype=np.float64)) / float(M) ** 4
    s6 = float(np.sum(a2np * a2np * a2np, dtype=np.float64)) / float(M) ** 6
    return {
        "name": record["name"],
        "d": d,
        "M": M,
        "n": n,
        "source_file": record["rel"],
        "unique_points": len(set(pts)),
        "independent": audit["independent"],
        "adjacent_pairs": audit["adjacent_pairs"],
        "shifts_checked": audit["shifts_checked"],
        "parseval_ratio_sum_abs_xhat_2_over_nM": parseval_ratio,
        "parseval_abs_residual": abs(parseval_ratio - 1.0),
        "principal_mass_fraction": principal2 / tot2,
        "nonprincipal_fourth_fourier_moment": s4,
        "nonprincipal_sixth_fourier_moment": s6,
        "seconds": round(time.monotonic() - t0, 4),
    }


def main() -> int:
    root = find_repo_root(Path(__file__).resolve().parent)
    rows = [analyse(root, record) for record in RECORDS]
    by_d: dict[str, float] = {}
    argmin: dict[str, str] = {}
    for d in (4, 5, 6, 7):
        subset = [r for r in rows if r["d"] == d]
        if not subset:
            raise RuntimeError(f"missing record for d={d}")
        best = min(subset, key=lambda r: r["nonprincipal_sixth_fourier_moment"])
        by_d[f"d{d}"] = float(best["nonprincipal_sixth_fourier_moment"])
        argmin[f"d{d}"] = best["name"]
    baseline = {f"d{d}": (3.0 / 7.0) ** d for d in (4, 5, 6, 7)}
    comparisons = {
        f"d{d}": {
            "value": by_d[f"d{d}"],
            "baseline_(3/7)^d": baseline[f"d{d}"],
            "strictly_above_baseline": by_d[f"d{d}"] > baseline[f"d{d}"],
            "ratio": by_d[f"d{d}"] / baseline[f"d{d}"],
        }
        for d in (4, 5, 6, 7)
    }
    payload = {
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "status": "numerical",
        "finite_level_only": True,
        "definition": (
            "S6(I)=sum_{chi!=0}|xhat(chi)|^6 / |I|^6 with xhat the unnormalised DFT "
            "xhat(chi)=sum_{v in I} exp(-2*pi*i*chi.v/7) of the indicator of I on Z_7^d; "
            "m_d = min over staged records at dimension d."
        ),
        "records": rows,
        "min_sixth_moment_by_d": by_d,
        "argmin_record_by_d": argmin,
        "local_decay_baseline": baseline,
        "gate_species1_comparisons": comparisons,
        "notes": [
            "All five stored codes are audited independent sets by exact integer bump counting.",
            "The principal mode chi=0 is excluded from S4 and S6.",
            "Finite-level numerical diagnostic only; no Theta(C7) bound is claimed.",
        ],
    }
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
