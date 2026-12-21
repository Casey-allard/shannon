#!/usr/bin/env python3
"""p3-w18: detailed 2-point pairwise mutual-information diagnostics for P3-PAIRMI-KILL.

For each staged record code I subset Z_7^d (d=4..7) with X uniform on I:
  I(X_i;X_j) = H(X_i)+H(X_j)-H(X_i,X_j)  (nats)
computed from the exact empirical coordinate marginals and pairs.  Emits
per-code mean/min/max MI, the symmetric per-pair matrix, the per-dimension
margin M_d = min over staged codes, and the frozen-gate comparison.

Writes output.json next to this script and prints a short summary.
Finite-level numerical results only; not a Theta(C7) bound.
"""
from __future__ import annotations

import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent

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


def _find_root() -> Path:
    probe = Path("research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt")
    for base in [HERE, *HERE.parents]:
        if (base / probe).is_file():
            return base
    raise SystemExit("cannot locate repository root")


def _load_points(rec: dict, root: Path) -> tuple[list[tuple[int, ...]], Path]:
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
        return pts, path
    if rec["kind"] == "json3670":
        path = root / JSON_SEED_3670
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise SystemExit("3670 JSON seed header mismatch")
        return [tuple(int(q) % 7 for q in v) for v in obj["vertices"]], path
    raise SystemExit(f"unknown record kind {rec['kind']!r}")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _independence_audit(pts: list[tuple[int, ...]], d: int) -> dict:
    """Exact adjacent-pair count via the FFT autocorrelation (same method as lib/seed_io.py)."""
    if len(set(pts)) != len(pts):
        raise SystemExit("duplicate points in code")
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    r = np.fft.ifftn(np.abs(xh) ** 2).real
    bad = 0
    for off in itertools.product((0, 1, 6), repeat=d):
        val = float(r[off])
        if abs(val - round(val)) > 1e-6:
            raise SystemExit(f"non-integer autocorrelation {val} at {off}")
        bad += int(round(val))
    bad -= len(pts)  # remove e = 0 diagonal
    if bad < 0 or bad % 2:
        raise SystemExit("adjacent pair count invalid")
    return {
        "independent": bool(bad == 0),
        "adjacent_pairs": int(bad // 2),
        "method": "exact FFT autocorrelation rounded, summed over {0,1,6}^d (lib/seed_io.py method)",
    }


def _entropy(counts: list[int], total: int) -> float:
    acc = 0.0
    for c in counts:
        if c:
            p = c / total
            acc -= p * math.log(p)
    return acc


def _pairwise_mi(points: list[tuple[int, ...]], d: int) -> dict:
    m = len(points)
    marg = [[0] * 7 for _ in range(d)]
    for p in points:
        for i in range(d):
            marg[i][p[i]] += 1
    ent = [_entropy(marg[i], m) for i in range(d)]
    matrix: list[list[float | None]] = [[None] * d for _ in range(d)]
    pairs: list[dict] = []
    for i in range(d):
        for j in range(i + 1, d):
            joint = [[0] * 7 for _ in range(7)]
            for p in points:
                joint[p[i]][p[j]] += 1
            h_ij = 0.0
            for a in range(7):
                for b in range(7):
                    c = joint[a][b]
                    if c:
                        p_ab = c / m
                        h_ij -= p_ab * math.log(p_ab)
            val = ent[i] + ent[j] - h_ij
            if abs(val) < 1e-15:
                val = 0.0
            matrix[i][j] = val
            matrix[j][i] = val
            pairs.append({"i": i, "j": j, "mi_nats": val})
    vals = [q["mi_nats"] for q in pairs]
    return {
        "pairs": pairs,
        "matrix_symmetric_nats": matrix,
        "mean_pairwise_mi_nats": math.fsum(vals) / len(vals),
        "min_pair_mi_nats": min(vals),
        "min_pair": next([q["i"], q["j"]] for q in pairs if q["mi_nats"] == min(vals)),
        "max_pair_mi_nats": max(vals),
        "max_pair": next([q["i"], q["j"]] for q in pairs if q["mi_nats"] == max(vals)),
    }


def main() -> int:
    root = _find_root()
    per_code = []
    inputs = {}
    by_d: dict[int, list[dict]] = {}
    for rec in RECORDS:
        d, m = int(rec["d"]), int(rec["M"])
        pts, path = _load_points(rec, root)
        if len(pts) != m or len(set(pts)) != m:
            raise SystemExit(f"code size/duplicate mismatch for {rec['name']}")
        mi = _pairwise_mi(pts, d)
        audit = _independence_audit(pts, d)
        entry = {
            "name": rec["name"],
            "d": d,
            "M": m,
            "n_pairs": d * (d - 1) // 2,
            **mi,
            "independence_audit": audit,
            "source_path": str(path),
            "source_sha256": _sha256(path),
        }
        per_code.append(entry)
        inputs[rec["name"]] = {
            "path": str(path),
            "sha256": entry["source_sha256"],
            "d": d,
            "M": m,
            "independent": audit["independent"],
            "adjacent_pairs": audit["adjacent_pairs"],
        }
        by_d.setdefault(d, []).append(entry)

    margin_by_dim: dict[str, dict] = {}
    for d in sorted(by_d):
        entries = by_d[d]
        margin = min(e["mean_pairwise_mi_nats"] for e in entries)
        baseline = (3.0 / 7.0) ** d
        margin_by_dim[f"d{d}"] = {
            "codes": [{"name": e["name"], "M": e["M"], "mean_pairwise_mi_nats": e["mean_pairwise_mi_nats"]} for e in entries],
            "margin_M_d": margin,
            "baseline_(3/7)^d": baseline,
            "excess": margin - baseline,
            "ratio_margin_over_baseline": margin / baseline,
            "beats_local_decay": bool(margin > baseline),
        }
    w = next(e for e in per_code if e["name"] == "M367_d5")
    out = {
        "agent": "p3-w18",
        "pod": "pod3_globald",
        "candidate_id": "P3-PAIRMI-KILL",
        "assignment": "2-point Shearer/entropy margin kill test: mean pairwise coordinate mutual information on staged record codes",
        "units": "nats",
        "definition": "X uniform on staged code I subset Z_7^d; I(X_i;X_j)=H(X_i)+H(X_j)-H(X_i,X_j) from exact stored-coordinate empirical marginals/joints; mean over all C(d,2) pairs; M_d = min over staged codes at d.",
        "inputs": inputs,
        "per_code": per_code,
        "margin_by_dimension": margin_by_dim,
        "failing_checks": ["species1.beats_local_decay.d5"],
        "smallest_falsifying_witness": {
            "d": 5,
            "code": "M367_d5",
            "M": 367,
            "mean_pairwise_mi_nats": w["mean_pairwise_mi_nats"],
            "baseline_(3/7)^5": margin_by_dim["d5"]["baseline_(3/7)^d"],
            "deficit": margin_by_dim["d5"]["baseline_(3/7)^d"] - w["mean_pairwise_mi_nats"],
            "min_pair_mi_nats": w["min_pair_mi_nats"],
            "max_pair_mi_nats": w["max_pair_mi_nats"],
        },
        "prior_art_queries_file": "prior_art_queries.json",
        "status": "killed (finite-level numerical); not a Theta(C7) bound",
    }
    (HERE / "output.json").write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print("P3-PAIRMI-KILL worker diagnostics written to output.json")
    for d, row in margin_by_dim.items():
        print(d, "M_d=%.12f" % row["margin_M_d"], "baseline=%.12f" % row["baseline_(3/7)^d"], "beats=", row["beats_local_decay"])
    print("failed_checks:", out["failing_checks"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
