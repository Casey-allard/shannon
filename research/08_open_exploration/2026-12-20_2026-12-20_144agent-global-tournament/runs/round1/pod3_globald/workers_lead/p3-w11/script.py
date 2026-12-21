#!/usr/bin/env python3
"""P3-SLAB3 worker diagnostic: full-7^d Fourier slab-concentration margins.

For each canonical record code at d=4,5,6,7 computes, over the entire
7^d Fourier spectrum, the maximum over coordinates j=1..d and cyclic
length-3 windows W_a={a,a+1,a+2} mod 7 (a=0..6) of

    sum_{chi != 0, chi_j in W_a} |xhat(chi)|^2 / sum_{chi != 0} |xhat(chi)|^2.

The per-dimension certified margin is the MINIMUM over staged record codes at
that dimension; the per-code argmax (j,a) is recorded.  Also reports the flat
reference 3/7 and the local-conditioning decay baseline (3/7)^d.

Writes output.json in this script's directory and prints it.  Finite-level
numerical diagnostic only; not a Theta(C7) bound.
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np

CANDIDATE_ID = "P3-SLAB3"
METRIC_NAME = "max_3_consecutive_coset_mass_fraction"
FLAT_REFERENCE = 3.0 / 7.0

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


def repo_root() -> Path:
    here = Path(__file__).resolve()
    for parent in here.parents:
        if (parent / RECORDS[0]["rel"]).is_file():
            return parent
    raise FileNotFoundError("cannot locate repository root")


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


def adjacent_pairs_from_autocorr(a2: np.ndarray, d: int, M: int) -> int:
    """Exact (integer-rounded) count of unordered adjacent pairs in the code."""
    r = np.fft.ifftn(a2).real
    tol = 1e-6
    off = np.indices((3,) * d, dtype=np.int64)
    vals = np.where(off == 0, 0, np.where(off == 1, 1, 6))
    idx = tuple(vals[k] for k in range(d))
    total_bad = float(r[idx].sum())
    rounded = round(total_bad)
    if abs(total_bad - rounded) > tol * max(1, 3 ** d):
        raise ValueError(f"non-integer adjacency autocorrelation sum {total_bad}")
    bad = int(rounded) - M
    if bad < 0 or bad % 2:
        raise ValueError("adjacent pair count invalid")
    return bad // 2


def analyze(rec: dict, root: Path) -> dict:
    d = int(rec["d"])
    pts = load_points(rec, root)
    M = len(pts)
    if M != int(rec["M"]):
        raise ValueError(f"size mismatch for {rec['name']}: {M} != {rec['M']}")
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    a2 = np.abs(xh) ** 2
    total = float(a2.sum())
    principal = float(a2[(0,) * d])
    nonprincipal = total - principal
    adj = adjacent_pairs_from_autocorr(a2, d, M)

    all_windows = []  # (value, j1, a)
    per_coord = []
    for j in range(d):
        axes = tuple(k for k in range(d) if k != j)
        marg = a2.sum(axis=axes).astype(np.float64).copy()
        marg[0] -= principal
        fracs = []
        for a in range(7):
            w = (a, (a + 1) % 7, (a + 2) % 7)
            fracs.append(float(sum(marg[r] for r in w)) / nonprincipal)
        for a in range(7):
            all_windows.append((fracs[a], j + 1, a))
        # |xhat|^2 is invariant under chi -> -chi, so W_a and its conjugate
        # W_{5-a mod 7} are mathematically tied.  Break floating-point ties
        # canonically by taking the smallest a within 1e-12 of the maximum.
        max_val = max(fracs)
        best_as = [a for a in range(7) if fracs[a] >= max_val - 1e-12]
        a_star = min(best_as)
        tie_mate = (5 - a_star) % 7
        per_coord.append({
            "j": j + 1,
            "best_a": a_star,
            "best_window": [a_star, (a_star + 1) % 7, (a_star + 2) % 7],
            "best_value": fracs[a_star],
            "maximizing_a": best_as,
            "conjugate_tie_mate_a": tie_mate,
            "conjugate_tie_mate_value": fracs[tie_mate],
            "window_fractions_a0_to_a6": [float(v) for v in fracs],
        })
    all_windows.sort(key=lambda t: (-t[0], t[1], t[2]))
    gmax = max(c["best_value"] for c in per_coord)
    g_candidates = [(c["j"], c["best_a"], c["best_value"]) for c in per_coord
                    if c["best_value"] >= gmax - 1e-12]
    bj, ba, bval = min(g_candidates)
    top = [{"j": j, "a": a, "window": [a, (a + 1) % 7, (a + 2) % 7],
            "value": float(v)} for v, j, a in all_windows[:5]]
    return {
        "name": rec["name"],
        "d": d,
        "M": M,
        "file": rec["rel"],
        "independent": adj == 0,
        "adjacent_pairs": adj,
        "parseval_total_over_7dM": float(total / ((7 ** d) * M)),
        "principal_mass_fraction": float(principal / total),
        "nonprincipal_mass": nonprincipal,
        "best": {"j": bj, "a": ba, "window": [ba, (ba + 1) % 7, (ba + 2) % 7],
                 "value": float(bval)},
        "flat_reference_3_over_7": FLAT_REFERENCE,
        "flat_reference_3_over_7_rounded6": round(FLAT_REFERENCE, 6),
        "per_coordinate_best": per_coord,
        "top_5_windows": top,
    }


def main() -> int:
    t0 = time.monotonic()
    root = repo_root()
    per_code = [analyze(rec, root) for rec in RECORDS]
    values = {}
    minimizers = {}
    for d in (4, 5, 6, 7):
        codes = [c for c in per_code if c["d"] == d]
        best_code = min(codes, key=lambda c: c["best"]["value"])
        values[f"d{d}"] = float(best_code["best"]["value"])
        minimizers[f"d{d}"] = best_code["name"]
    baseline = {f"d{d}": (3.0 / 7.0) ** d for d in (4, 5, 6, 7)}
    out = {
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "definition": "V_d = min_{record codes at d} max_{j=1..d, a=0..6} sum_{chi != 0, chi_j in {a,a+1,a+2} mod 7} |xhat(chi)|^2 / sum_{chi != 0} |xhat(chi)|^2",
        "flat_reference_3_over_7": FLAT_REFERENCE,
        "values": values,
        "per_dimension_minimizing_code": minimizers,
        "local_decay_baseline_(3/7)^d": baseline,
        "excess_over_local_decay": {k: values[k] - baseline[k] for k in values},
        "ratio_to_flat_reference": {k: values[k] / FLAT_REFERENCE for k in values},
        "per_code": per_code,
        "runtime_seconds": round(time.monotonic() - t0, 4),
        "conjugate_window_symmetry": "For real x, |xhat(chi)|^2 = |xhat(-chi)|^2, so W_a={a,a+1,a+2} and its conjugate W_{(5-a) mod 7} are mathematically tied; per-code best (j,a) reports the smallest a within 1e-12 of the maximum. For a=6 the window W_6={6,0,1} is self-conjugate.",
        "note": "Finite-level numerical Fourier structure diagnostic on canonical independent-set record codes; not an asymptotic theorem and not a Theta(C7) bound.",
    }
    text = json.dumps(out, indent=2, sort_keys=False)
    here = Path(__file__).resolve().parent
    (here / "output.json").write_text(text + "\n", encoding="utf-8")
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
