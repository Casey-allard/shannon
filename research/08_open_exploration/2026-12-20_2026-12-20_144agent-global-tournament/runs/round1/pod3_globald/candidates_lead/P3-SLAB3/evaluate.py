#!/usr/bin/env python3
"""P3-SLAB3 standalone Species-1 evaluator.

Finite-level global Fourier structure diagnostic on the staged record codes:
for each dimension d the value is the minimum over the canonical record codes
at that dimension of the maximum over coordinates j in 1..d and cyclic
length-3 windows W = {a, a+1, a+2} mod 7 (a = 0..6) of the non-principal
Fourier mass fraction

    sum_{chi != 0, chi_j in W} |xhat(chi)|^2 / sum_{chi != 0} |xhat(chi)|^2,

where x is the indicator of the code on Z_7^d and xhat = fftn(x) is the
unnormalised DFT.  All 7^d Fourier coordinates enter through the full FFT.

This is a numerical structural margin, NOT a Theta(C7) bound.
Prints ONLY the required Species-1 JSON object.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

CANDIDATE_ID = "P3-SLAB3"
METRIC_NAME = "max_3_consecutive_coset_mass_fraction"

RECORDS = [
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt",
     "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt",
     "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt"},
    {"name": "M1109_d6", "d": 6, "M": 1109, "kind": "txt",
     "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt"},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json3670",
     "rel": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt",
     "rel": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt"},
]


def _repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / RECORDS[0]["rel"]).is_file():
            return parent
    raise FileNotFoundError("cannot locate repository root from evaluator path")


def load_points(record: dict, root: Path) -> list[tuple[int, ...]]:
    d = int(record["d"])
    path = root / record["rel"]
    if record["kind"] == "txt":
        pts: list[tuple[int, ...]] = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"bad coordinate line in {path}: {line!r}")
                    pts.append(tuple(int(t) % 7 for t in toks))
        return pts
    if record["kind"] == "json3670":
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError("3670 JSON seed header mismatch")
        return [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    raise ValueError(f"unknown record kind {record['kind']!r}")


def slab_margin(pts: list[tuple[int, ...]], d: int) -> tuple[float, dict]:
    """Return (max_{j,a} fraction, diagnostics) computed from the full 7^d FFT."""
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    a2 = np.abs(xh) ** 2
    total = float(a2.sum())
    principal = float(a2[(0,) * d])
    nonprincipal = total - principal
    best = -1.0
    best_j = 0
    best_a = 0
    per_coordinate = []
    for j in range(d):
        axes = tuple(k for k in range(d) if k != j)
        marg = a2.sum(axis=axes).astype(np.float64).copy()
        marg[0] -= principal  # remove the principal frequency chi = 0 from residue 0
        fracs = []
        for a in range(7):
            w = (a, (a + 1) % 7, (a + 2) % 7)
            fracs.append(float(sum(marg[r] for r in w)) / nonprincipal)
        a_star = max(range(7), key=lambda a: fracs[a])
        per_coordinate.append({"j": j + 1, "a": a_star, "value": fracs[a_star]})
        if fracs[a_star] > best:
            best = fracs[a_star]
            best_j = j + 1
            best_a = a_star
    diag = {
        "best_j": best_j,
        "best_a": best_a,
        "best_window": [best_a, (best_a + 1) % 7, (best_a + 2) % 7],
        "best_value": best,
        "nonprincipal_mass": nonprincipal,
        "per_coordinate_best": per_coordinate,
    }
    return best, diag


def compute_values() -> dict[str, float]:
    root = _repo_root()
    by_dim: dict[int, list[float]] = {}
    for rec in RECORDS:
        pts = load_points(rec, root)
        d = int(rec["d"])
        if len(pts) != int(rec["M"]):
            raise ValueError(f"record size mismatch for {rec['name']}")
        val, _ = slab_margin(pts, d)
        by_dim.setdefault(d, []).append(val)
    return {f"d{d}": float(min(by_dim[d])) for d in (4, 5, 6, 7)}


def main() -> int:
    values = compute_values()
    print(
        json.dumps(
            {
                "candidate_id": CANDIDATE_ID,
                "species": "species1",
                "metric_name": METRIC_NAME,
                "direction": "higher_is_better",
                "values": values,
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
