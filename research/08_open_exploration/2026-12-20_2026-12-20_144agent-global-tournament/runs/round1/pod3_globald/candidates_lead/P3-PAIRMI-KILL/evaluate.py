#!/usr/bin/env python3
"""P3-PAIRMI-KILL evaluator: 2-point Shearer / pairwise mutual-information margin.

KILL-RECORD candidate (not a proof, not a Theta(C7) bound).

For the uniform random codeword X on a staged independent set I of
C7^{\\boxtimes d} (coordinates X_1,...,X_d in Z_7), define for every pair
i < j the mutual information in NATS

    I(X_i ; X_j) = H(X_i) + H(X_j) - H(X_i, X_j),

where the marginals and the joint are the exact empirical coordinate
distributions of the stored codewords.  The margin at dimension d is

    M_d = min over staged codes I at dimension d of
              ( 1 / C(d,2) ) * sum_{i<j} I(X_i ; X_j).

The frozen Species 1 gate requires M_5, M_6, M_7 > (3/7)^d.  This file is the
standalone evaluator; it prints one species1 JSON object on stdout and nothing
else.  Finite-level numerical values only.
"""
from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path

CANDIDATE_ID = "P3-PAIRMI-KILL"
METRIC_NAME = "mean_pairwise_coordinate_mutual_information"
SPECIES = "species1"
DIRECTION = "higher_is_better"

TXT_SEEDS = {
    4: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    5: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    6: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    7: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
}
JSON_SEED_3670 = "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"

RECORDS = [
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt"},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt"},
    {"name": "M1109_d6", "d": 6, "M": 1109, "kind": "txt"},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json3670"},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt"},
]


def _find_repo_root() -> Path:
    here = Path(__file__).resolve()
    probe = Path("research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt")
    for base in [here.parent, *here.parents]:
        if (base / probe).is_file():
            return base
    raise SystemExit("cannot locate repository root from evaluator location")


def _load_points(rec: dict, root: Path) -> list[tuple[int, ...]]:
    d = int(rec["d"])
    if rec["kind"] == "txt":
        path = root / TXT_SEEDS[d]
        pts: list[tuple[int, ...]] = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise SystemExit(f"bad coordinate line in {path}")
                    pts.append(tuple(int(t) % 7 for t in toks))
        return pts
    if rec["kind"] == "json3670":
        path = root / JSON_SEED_3670
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise SystemExit("3670 JSON seed header mismatch")
        return [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    raise SystemExit(f"unknown record kind {rec['kind']!r}")


def _entropy_from_counts(counts: list[int], total: int) -> float:
    """Shannon entropy in nats of an empirical count vector."""
    acc = 0.0
    for c in counts:
        if c:
            p = c / total
            acc -= p * math.log(p)
    return acc


def _pairwise_mutual_information(points: list[tuple[int, ...]], d: int) -> tuple[dict, list[list[float | None]]]:
    """Exact empirical I(X_i; X_j) in nats for all i < j."""
    m = len(points)
    marg = [[0] * 7 for _ in range(d)]
    for p in points:
        for i in range(d):
            marg[i][p[i]] += 1
    ent = [_entropy_from_counts(marg[i], m) for i in range(d)]
    matrix: list[list[float | None]] = [[None] * d for _ in range(d)]
    pair = {}
    for i in range(d):
        for j in range(i + 1, d):
            joint = [[0] * 7 for _ in range(7)]
            for p in points:
                joint[p[i]][p[j]] += 1
            h_ij = 0.0
            for a in range(7):
                row = joint[a]
                for b in range(7):
                    c = row[b]
                    if c:
                        p_ab = c / m
                        h_ij -= p_ab * math.log(p_ab)
            val = ent[i] + ent[j] - h_ij
            if abs(val) < 1e-15:
                val = 0.0
            pair[(i, j)] = val
            matrix[i][j] = val
            matrix[j][i] = val
    return pair, matrix


def main() -> int:
    root = _find_repo_root()
    per_code: list[dict] = []
    values: dict[str, float] = {}
    by_d: dict[int, list[dict]] = {}
    for rec in RECORDS:
        d, m = int(rec["d"]), int(rec["M"])
        pts = _load_points(rec, root)
        if len(pts) != m or len(set(pts)) != m:
            raise SystemExit(f"code size/duplicate mismatch for {rec['name']}")
        pair, _matrix = _pairwise_mutual_information(pts, d)
        vals = list(pair.values())
        mean_mi = math.fsum(vals) / len(vals)
        entry = {
            "name": rec["name"],
            "d": d,
            "M": m,
            "pairs": len(vals),
            "mean_pairwise_mi_nats": mean_mi,
            "min_pair_mi_nats": min(vals),
            "min_pair": [int(x) for x in min(pair, key=pair.get)],
            "max_pair_mi_nats": max(vals),
            "max_pair": [int(x) for x in max(pair, key=pair.get)],
        }
        per_code.append(entry)
        by_d.setdefault(d, []).append(entry)
    for d in sorted(by_d):
        values[f"d{d}"] = min(e["mean_pairwise_mi_nats"] for e in by_d[d])
    baselines = {f"d{d}": (3.0 / 7.0) ** d for d in (4, 5, 6, 7)}
    beats = {f"d{d}": bool(values[f"d{d}"] > baselines[f"d{d}"]) for d in (4, 5, 6, 7)}
    witness = next(e for e in per_code if e["name"] == "M367_d5")
    out = {
        "species": SPECIES,
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": DIRECTION,
        "units": "nats",
        "values": values,
        "baselines_(3/7)^d": baselines,
        "beats_local_decay": beats,
        "margin_rule": "min over staged codes at dimension d of the mean over all C(d,2) pairs of I(X_i;X_j)=H(X_i)+H(X_j)-H(X_i,X_j)",
        "per_code": per_code,
        "expected_failing_checks": ["species1.beats_local_decay.d5"],
        "smallest_falsifying_witness": {
            "d": 5,
            "code": "M367_d5",
            "M": 367,
            "mean_pairwise_mi_nats": witness["mean_pairwise_mi_nats"],
            "baseline_(3/7)^5": baselines["d5"],
            "deficit": baselines["d5"] - witness["mean_pairwise_mi_nats"],
        },
        "status": "killed (finite-level numerical; not a Theta(C7) bound)",
    }
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
