#!/usr/bin/env python3
"""Standalone Species-1 evaluator for candidate P3-SIXTH-MOMENT.

Certified margin: for each d in {4,5,6,7}, the MINIMUM over the staged record
codes at that d of the non-principal sixth Fourier moment

    S6(I) = sum_{chi != 0} |xhat(chi)|^6 / |I|^6,

where x is the indicator of I on Z_7^d and
xhat(chi) = sum_{v in I} exp(-2*pi*i * chi.v / 7) is the unnormalised DFT.
Higher S6 means a more concentrated (structured) spectrum; finite-level only.

The evaluator walks up to the repository root (lakefile.toml), loads the five
stored coordinate files, and prints exactly one JSON object on stdout.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

CANDIDATE_ID = "P3-SIXTH-MOMENT"
METRIC_NAME = "nonprincipal_sixth_fourier_moment"
DEFINITION = (
    "For an independent set I of C7^{\\boxtimes d} with indicator x on Z_7^d, "
    "let xhat(chi)=sum_{v in I} exp(-2*pi*i*chi.v/7) be the unnormalised DFT. "
    "Define S6(I)=sum_{chi!=0}|xhat(chi)|^6 / |I|^6 (dimensionless, >=0). "
    "Certified margin at dimension d is m_d = min_{I in staged_record_codes(d)} S6(I), "
    "with records M=108 (d=4), M=367 (d=5), M=1109 (d=6), M=3670 and M=3686 (d=7). "
    "Higher is better (more structured/non-flat spectrum). Finite-level numerical diagnostic only."
)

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
    """Walk up from the evaluator's directory to the root holding lakefile.toml."""
    for parent in (start.resolve(), *start.resolve().parents):
        if (parent / "lakefile.toml").is_file() and (parent / "research").is_dir():
            return parent
    raise FileNotFoundError(
        "could not locate repository root (lakefile.toml) walking up from " + str(start)
    )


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


def sixth_moment(record: dict, pts: list[tuple[int, ...]]) -> float:
    """sum_{chi != 0} |xhat(chi)|^6 / M^6 for the unnormalised DFT."""
    d = int(record["d"])
    M = len(pts)
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    a2 = xh.real * xh.real + xh.imag * xh.imag
    a2[(0,) * d] = 0.0  # drop the principal mode |xhat(0)|^2 = M^2
    numerator = float(np.sum(a2 * a2 * a2, dtype=np.float64))
    return numerator / float(M) ** 6


def main() -> int:
    root = find_repo_root(Path(__file__).resolve().parent)
    record_values: dict[str, dict] = {}
    for record in RECORDS:
        pts = load_points(root, record)
        value = sixth_moment(record, pts)
        record_values[record["name"]] = {
            "d": int(record["d"]),
            "M": int(record["M"]),
            "S6": value,
        }
    values: dict[str, float] = {}
    for d in (4, 5, 6, 7):
        candidates = [
            float(v["S6"]) for v in record_values.values() if int(v["d"]) == d
        ]
        if not candidates:
            raise RuntimeError(f"no staged record for d={d}")
        values[f"d{d}"] = min(candidates)
    out = {
        "species": "species1",
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "values": values,
        "record_values": record_values,
        "definition": DEFINITION,
        "finite_level_only": True,
        "note": "Finite-level numerical diagnostic; not a Theta(C7) bound.",
    }
    sys.stdout.write(json.dumps(out, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
