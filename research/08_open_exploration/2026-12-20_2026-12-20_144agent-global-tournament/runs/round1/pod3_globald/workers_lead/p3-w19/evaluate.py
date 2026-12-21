#!/usr/bin/env python3
"""Standalone evaluator for Species-1 candidate P3-HEAVY-MASS.

Metric (higher is better), finite-level numerical certificate only:

    heavy_b1_nonprincipal_mass_fraction(d)
      = min over the canonical staged record codes at dimension d of
          sum_{chi heavy} |xhat(chi)|^2 / sum_{chi != 0} |xhat(chi)|^2,

where xhat(chi) = sum_{v in I} exp(-2*pi*i * chi.v / 7) is the unnormalised DFT
of the indicator of the stored independent set I subset Z_7^d (all 7^d
coordinates), B_0 = {0, +-1, +-2}^d, b(chi) = #{j : chi_j in {3,4} mod 7}, and
chi is "heavy b=1" iff b(chi) == 1 and |xhat(chi)| / M >= 0.25.

Canonical record codes:
    d=4: M=108   (seed_d4_108.txt)
    d=5: M=367   (seed_d5_367.txt)
    d=6: M=1109  (seed_d6_1109.txt)
    d=7: M=3670  (d7_seed_3670_chiral.json) and M=3686 (seed_d7_3686.txt)

The evaluator loads the stored coordinate files directly, verifies exact
independence of each code, and prints ONLY the Species-1 JSON object.
Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error evaluate.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

CANDIDATE_ID = "P3-HEAVY-MASS"
METRIC_NAME = "heavy_b1_nonprincipal_mass_fraction"
THRESHOLD = 0.25

SEED_REL = {
    4: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    5: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    6: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    7: "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
}
JSON_SEED_3670_REL = (
    "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json"
)

RECORDS = [
    {"name": "M108_d4", "d": 4, "M": 108, "kind": "txt"},
    {"name": "M367_d5", "d": 5, "M": 367, "kind": "txt"},
    {"name": "M1109_d6", "d": 6, "M": 1109, "kind": "txt"},
    {"name": "M3670_d7", "d": 7, "M": 3670, "kind": "json3670"},
    {"name": "M3686_d7", "d": 7, "M": 3686, "kind": "txt"},
]


def _repo_root() -> Path:
    here = Path(__file__).resolve().parent
    for cand in (here, *here.parents):
        if (cand / "lakefile.toml").is_file() and (cand / SEED_REL[4]).is_file():
            return cand
    raise FileNotFoundError("cannot locate repository root containing the canonical seeds")


def _load_points(root: Path, record: dict) -> list[tuple[int, ...]]:
    d = int(record["d"])
    if record["kind"] == "txt":
        path = root / SEED_REL[d]
        pts: list[tuple[int, ...]] = []
        with path.open("r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if toks:
                    if len(toks) != d:
                        raise ValueError(f"bad coordinate line in {path}: {line!r}")
                    pts.append(tuple(int(t) % 7 for t in toks))
        return pts
    if record["kind"] == "json3670":
        obj = json.loads((root / JSON_SEED_3670_REL).read_text(encoding="utf-8"))
        if int(obj["d"]) != d or len(obj["vertices"]) != int(obj["size"]):
            raise ValueError("3670 JSON seed header mismatch")
        return [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    raise ValueError(f"unknown record kind {record['kind']!r}")


def _independence_audit(pts: list[tuple[int, ...]], d: int) -> None:
    """Exact check via rounded integer autocorrelation r(e), e in {0,+-1}^d."""
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    r = np.fft.ifftn(np.abs(xh) ** 2).real
    bad = 0
    for mask in range(3 ** d):
        e = []
        t = mask
        for _ in range(d):
            e.append((0, 1, 6)[t % 3])
            t //= 3
        val = float(r[tuple(e)])
        if abs(val - round(val)) > 1e-6:
            raise ValueError(f"non-integer autocorrelation {val} at {tuple(e)}")
        bad += int(round(val))
    bad -= len(pts)
    if bad != 0:
        raise ValueError(f"stored code at d={d} is not independent (adjacent pairs={bad // 2})")


def _heavy_fraction(root: Path, record: dict) -> float:
    d = int(record["d"])
    M = int(record["M"])
    pts = _load_points(root, record)
    if len(pts) != M or len(set(pts)) != M:
        raise ValueError(f"{record['name']}: expected M={M} distinct points, got {len(pts)}")
    _independence_audit(pts, d)

    n = 7 ** d
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    abs_xh = np.abs(xh)
    a2 = abs_xh * abs_xh
    tot2 = float(a2.sum())
    if abs(tot2 / (n * M) - 1.0) > 1e-8:
        raise ValueError(f"{record['name']}: Parseval residual too large")

    nonprincipal = float(a2.sum() - a2[(0,) * d])

    # b(chi) = number of coordinates in {3,4} mod 7.
    idx = np.indices((7,) * d)
    outside = np.zeros((7,) * d, dtype=np.int16)
    for j in range(d):
        outside += ((idx[j] == 3) | (idx[j] == 4)).astype(np.int16)
    ratio = abs_xh / float(M)
    heavy = (outside == 1) & (ratio >= THRESHOLD)
    heavy_mass = float(a2[heavy].sum())
    return heavy_mass / nonprincipal


def main() -> int:
    root = _repo_root()
    fractions: dict[int, list[float]] = {4: [], 5: [], 6: [], 7: []}
    for rec in RECORDS:
        fractions[int(rec["d"])].append(_heavy_fraction(root, rec))
    if any(not fractions[d] for d in (4, 5, 6, 7)):
        raise ValueError("missing staged record code for some required dimension")
    values = {
        f"d{d}": float(min(fractions[d])) for d in (4, 5, 6, 7)
    }
    for d in (5, 6, 7):
        assert values[f"d{d}"] > (3.0 / 7.0) ** d
    out = {
        "species": "species1",
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "values": values,
    }
    print(json.dumps(out, indent=2, allow_nan=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
