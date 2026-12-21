#!/usr/bin/env python3
"""Standalone Species-1 evaluator for T4-SHEARER-TC-1118.

Metric (higher-is-better):
  tau_d(I) = TC(U)/d
           = (1/d) * [ sum_i H(U_i) - H(U) ]
           = (1/d) * [ sum_i H(U_i) - log|I| - d log 2 ],
where for an independent set I in C7^d, X is uniform on I, V is uniform on
{0,1}^d independent, U=X-V mod 7, and q_{U_i}(u)=(n_i(u)+n_i(u+1))/(2|I|)
with n_i(t)=#{x in I: x_i=t}.  Entropy is in nats.  The reported margin at
dimension d is the minimum of tau_d(I) over the corrected staged codes at d.

This is a finite-level numerical diagnostic derived from the exact Shearer
total-correlation identity; the all-d obstruction (a capacity-regime lower
bound tau_d > log(7/(2 vartheta(C7)))) is NOT proved.  No Theta(C7) bound is
claimed.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np

CANDIDATE_ID = "T4-SHEARER-TC-1118"
METRIC_NAME = "shearer_bregman_tc_per_coord"
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C_STAR = math.log(7.0 / (2.0 * THETA))

HERE = Path(__file__).resolve()


def _find_ancestor_with(rel: str) -> Path:
    for parent in HERE.parents:
        if (parent / rel).is_file():
            return parent
    raise RuntimeError(f"cannot locate ancestor containing {rel}")


REPO_ROOT = _find_ancestor_with(
    "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"
)
CAMPAIGN_ROOT = _find_ancestor_with("checks/verify_candidate.py")

RECORD_SPECS = [
    {
        "name": "M108_d4",
        "d": 4,
        "M": 108,
        "kind": "txt",
        "path": REPO_ROOT
        / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    },
    {
        "name": "M367_d5",
        "d": 5,
        "M": 367,
        "kind": "txt",
        "path": REPO_ROOT
        / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    },
    {
        "name": "M1118_d6",
        "d": 6,
        "M": 1118,
        "kind": "txt",
        "path": CAMPAIGN_ROOT / "runs/round1/pod4_witness/data/d6_stage25_1118.txt",
    },
    {
        "name": "M3670_d7",
        "d": 7,
        "M": 3670,
        "kind": "json3670",
        "path": REPO_ROOT
        / "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
    },
    {
        "name": "M3686_d7",
        "d": 7,
        "M": 3686,
        "kind": "txt",
        "path": REPO_ROOT
        / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
    },
]


def load_points(spec: dict) -> list[tuple[int, ...]]:
    d = int(spec["d"])
    if spec["kind"] == "txt":
        pts: list[tuple[int, ...]] = []
        with open(spec["path"], "r", encoding="utf-8") as fh:
            for line in fh:
                if line.lstrip().startswith("#"):
                    continue
                toks = line.split()
                if not toks:
                    continue
                if len(toks) != d:
                    raise ValueError(f"bad coordinate width in {spec['path']}: {line!r}")
                vals = [int(t) for t in toks]
                if any(v < 0 or v > 6 for v in vals):
                    raise ValueError(f"coordinate outside 0..6 in {spec['path']}: {line!r}")
                pts.append(tuple(vals))
    elif spec["kind"] == "json3670":
        with open(spec["path"], "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or int(obj["size"]) != int(spec["M"]):
            raise ValueError(f"record header mismatch in {spec['path']}")
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    else:
        raise ValueError(f"unknown kind {spec['kind']!r}")
    if len(pts) != int(spec["M"]):
        raise ValueError(f"size mismatch for {spec['name']}: {len(pts)} != {spec['M']}")
    if len(set(pts)) != len(pts):
        raise ValueError(f"duplicate points in {spec['name']}")
    return pts


def _entropy(q: np.ndarray) -> float:
    q = np.asarray(q, dtype=np.float64)
    nz = q > 0.0
    return float(-np.sum(q[nz] * np.log(q[nz])))


def tau_stats(pts: list[tuple[int, ...]], d: int, M: int) -> dict:
    arr = np.array(pts, dtype=np.int64)
    h_u_i = []
    for i in range(d):
        n = np.bincount(arr[:, i], minlength=7).astype(np.float64)
        q_u = (n + np.roll(n, -1)) / (2.0 * M)
        h_u_i.append(_entropy(q_u))
    h_sum = float(sum(h_u_i))
    h_u = math.log(M) + d * math.log(2.0)
    tc = h_sum - h_u
    return {
        "name": None,
        "d": d,
        "M": M,
        "H_U_i": h_u_i,
        "sum_H_U_i": h_sum,
        "H_U_log_M_plus_d_log2": h_u,
        "total_correlation_TC": tc,
        "tau_TC_per_coord": tc / d,
        "clique_deficit_per_coord": math.log(7.0 / 2.0) - math.log(M) / d,
    }


def main() -> None:
    per_code = []
    tau_by_dim: dict[int, list[float]] = {}
    for spec in RECORD_SPECS:
        d = int(spec["d"])
        M = int(spec["M"])
        pts = load_points(spec)
        stats = tau_stats(pts, d, M)
        stats["name"] = spec["name"]
        stats["source_path"] = str(spec["path"])
        per_code.append(stats)
        tau_by_dim.setdefault(d, []).append(stats["tau_TC_per_coord"])

    dims = (4, 5, 6, 7)
    values = {f"d{d}": min(tau_by_dim[d]) for d in dims}
    baseline = {f"d{d}": (3.0 / 7.0) ** d for d in dims}

    result = {
        "species": "species1",
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "status": "numerical_gate_only",
        "finite_level_only": True,
        "theta_bound_claimed": False,
        "all_d_proof_status": {
            "exact_identity_proved_for_all_d": True,
            "desired_all_d_obstruction_proved": False,
            "missing_capacity_regime_TC_lower_bound_proved": False,
            "universal_positive_TC_lower_bound_refuted": True,
            "counterexample": "I={0,2,4}^d in C7^d has M=3^d, independent, and TC(U)=0 exactly for every d",
        },
        "values": values,
        "local_decay_baseline": baseline,
        "c_star_log_7_over_2vartheta": C_STAR,
        "per_code": per_code,
        "definitions": {
            "X": "uniform on independent set I subset Z_7^d, M=|I|",
            "V": "uniform on {0,1}^d independent of X",
            "U": "X - V mod 7; uniform on I-{0,1}^d of size 2^d M",
            "q_{U_i}": "q_{U_i}(u)=(n_i(u)+n_i(u+1))/(2M), n_i(t)=#{x in I: x_i=t}",
            "TC_U": "sum_i H(U_i)-H(U) = sum_i H(U_i)-logM-dlog2 >=0",
            "tau_TC_per_coord": "TC(U)/d (nats per coordinate); reported margin at d is min over codes at d",
            "gap": "need tau_d(I) >= c > log(7/(2*vartheta(C7))) for all capacity-scale independent sets; Shearer gives only tau>=0 and universal c>0 is false (product code).",
        },
        "falsifier": "No all-d obstruction claimed; exact identity is falsified by any independent I with H(U) != log(M2^d). The finite-level gate margin is falsified if recomputation on the corrected codes differs beyond float64 tolerance.",
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
