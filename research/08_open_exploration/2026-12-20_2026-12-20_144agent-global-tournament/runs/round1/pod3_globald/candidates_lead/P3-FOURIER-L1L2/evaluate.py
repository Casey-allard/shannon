#!/usr/bin/env python3
"""P3-FOURIER-L1L2: per-coordinate Fourier L1/L2 spectral-concentration margin.

For a 0/1 independent-set indicator x on Z_7^d, with unnormalised DFT
    xhat(chi) = sum_v x(v) exp(-2*pi*i * chi.v / 7)   (numpy fftn),
define the non-principal L1/L2 concentration ratio
    R_d(x) = ( sum_{chi != 0} |xhat(chi)| / sqrt( sum_{chi != 0} |xhat(chi)|^2 ) )^(1/d).
The reported margin at dimension d is min_{record codes at d} R_d(x).

This is a FINITE-LEVEL NUMERICAL diagnostic of how concentrated/structured the
global Fourier spectrum is; higher = more concentrated.  It is NOT a
Theta(C7) bound and makes no asymptotic claim.

Reads the five staged record codes from the repository; verifies each is a
unique independent set of C7^{boxtimes d} and checks Parseval before emitting
one JSON object on stdout.  Standalone: no imports from pod3 lib.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

CANDIDATE_ID = "P3-FOURIER-L1L2"
METRIC_NAME = "fourier_l1_l2_concentration_per_coord"

TXT_SEEDS = {
    4: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    5: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    6: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    7: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
}
JSON_SEED_3670 = (
    "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"
)

# Canonical staged record codes (same order/names as pod3 lib/seed_io.RECORDS).
RECORDS = (
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt"},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt"},
    {"name": "M1109_d6", "d": 6, "M": 1109, "kind": "txt"},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json3670"},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt"},
)


def find_repo_root() -> Path:
    """Walk upward from this file until the d=4 seed path resolves."""
    here = Path(__file__).resolve().parent
    for cand in (here, *here.parents):
        if (cand / TXT_SEEDS[4]).is_file():
            return cand
    raise FileNotFoundError("repository root with staged seed codes not found")


def load_points(record: dict, root: Path) -> list[tuple[int, ...]]:
    d = int(record["d"])
    kind = record["kind"]
    if kind == "txt":
        path = root / TXT_SEEDS[d]
        pts: list[tuple[int, ...]] = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"bad coordinate line in {path}: {line!r}")
                    pts.append(tuple(int(t) % 7 for t in toks))
        return pts
    if kind == "json3670":
        path = root / JSON_SEED_3670
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError("3670 JSON seed header mismatch")
        return [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    raise ValueError(f"unknown record kind {kind!r}")


def evaluate_record(record: dict, root: Path) -> dict:
    d = int(record["d"])
    M = int(record["M"])
    pts = load_points(record, root)
    if len(pts) != M:
        raise ValueError(f"{record['name']}: expected M={M}, loaded {len(pts)}")
    if len(set(pts)) != len(pts):
        raise ValueError(f"{record['name']}: duplicate points")
    if any(len(p) != d for p in pts):
        raise ValueError(f"{record['name']}: coordinate dimension mismatch")

    n = 7 ** d
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    a = np.abs(xh)
    a2 = a * a
    zero = (0,) * d

    # Parseval identity for a 0/1 indicator: sum_chi |xhat|^2 = n * M.
    tot2 = float(a2.sum())
    parseval_rel_err = abs(tot2 / (n * M) - 1.0)

    # Non-principal (chi != 0) L1/L2 ratio, computed from ALL 7^d characters.
    l1_all = float(a.sum())
    l2sq_all = tot2
    l1_nonprincipal = l1_all - float(a[zero])
    l2sq_nonprincipal = l2sq_all - float(a2[zero])
    analytic_l2sq_nonprincipal = float(M) * float(n - M)
    l2_identity_rel_err = abs(
        l2sq_nonprincipal / analytic_l2sq_nonprincipal - 1.0
    )
    l1_over_l2 = l1_nonprincipal / math.sqrt(l2sq_nonprincipal)
    per_coord = l1_over_l2 ** (1.0 / d)

    # Exact independence audit: autocorrelation r(e) = #{(a,b) in I^2: b-a=e}
    # equals ifftn(|xhat|^2) (real, integer-valued).  Summing over e in
    # {0,1,6}^d gives M for an independent set and M + 2*(adjacent pairs).
    r = np.fft.ifftn(a2).real
    idx = [0, 1, 6]
    adj_sum = float(r[np.ix_(*([idx] * d))].sum())
    if abs(adj_sum - round(adj_sum)) > 1e-5:
        raise ValueError(f"{record['name']}: non-integer autocorrelation sum {adj_sum}")
    adj_pairs = (int(round(adj_sum)) - M) // 2
    independent = adj_pairs == 0
    if not independent:
        raise ValueError(f"{record['name']}: code is not independent ({adj_pairs} pairs)")

    return {
        "name": record["name"],
        "d": d,
        "M": M,
        "n": n,
        "unique_points": True,
        "independent": independent,
        "adjacent_pairs": adj_pairs,
        "parseval_rel_error": parseval_rel_err,
        "nonprincipal_l2sq_identity_rel_error": l2_identity_rel_err,
        "nonprincipal_l1": l1_nonprincipal,
        "nonprincipal_l2sq": l2sq_nonprincipal,
        "l1_over_l2_ratio": l1_over_l2,
        "fourier_l1_l2_concentration_per_coord": per_coord,
    }


def compute_margins() -> tuple[dict[str, float], list[dict]]:
    root = find_repo_root()
    rows = [evaluate_record(rec, root) for rec in RECORDS]
    values: dict[str, float] = {}
    for d in (4, 5, 6, 7):
        at_d = [row["fourier_l1_l2_concentration_per_coord"] for row in rows if row["d"] == d]
        if not at_d:
            raise ValueError(f"no staged record codes at d={d}")
        values[f"d{d}"] = min(at_d)
    return values, rows


def main() -> int:
    values, rows = compute_margins()
    baseline = {f"d{d}": (3.0 / 7.0) ** d for d in (4, 5, 6, 7)}
    payload = {
        "species": "species1",
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "values": values,
        "finite_level_only": True,
        "definition": (
            "R_d(x) = (sum_{chi != 0}|xhat(chi)| / sqrt(sum_{chi != 0}|xhat(chi)|^2))^(1/d) "
            "for the 0/1 indicator x of a staged independent-set code on Z_7^d, with "
            "unnormalised DFT xhat(chi) = sum_v x(v) exp(-2*pi*i*chi.v/7); "
            "value at d is min over staged record codes at d."
        ),
        "local_baseline_(3/7)^d": baseline,
        "records": rows,
    }
    print(json.dumps(payload, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
