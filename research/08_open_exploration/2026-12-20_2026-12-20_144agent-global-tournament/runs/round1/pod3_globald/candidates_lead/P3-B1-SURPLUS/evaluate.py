#!/usr/bin/env python3
"""Standalone Species-1 evaluator: P3-B1-SURPLUS (KILL RECORD).

Metric: b1_bohr_mass_surplus_over_flat, higher-is-better.

For a staged independent-set code I subset Z_7^d (all coordinates loaded from
the stored record-code files), let

  B_0 = {0, +-1, +-2}^d,
  b(chi) = # coordinates of chi in {+3,-3} = {3,4} mod 7,
  xhat(chi) = sum_{v in I} exp(-2*pi*i * chi.v / 7)   (unnormalised DFT),

  p1(I) = sum_{chi != 0, b(chi)=1} |xhat(chi)|^2 / sum_{chi != 0} |xhat(chi)|^2.

The flat (uniform non-principal Fourier mass) value of that b=1 fraction is

  p_flat(d) = d * 2 * 5^{d-1} / (7^d - 1).

The per-code surplus is surplus(I) = p1(I) - p_flat(d).  The reported margin at
dimension d is the minimum of the surplus over the staged codes at that d
(M=3670 and M=3686 at d=7).  The frozen Species-1 gate asks for
margin(d) > (3/7)^d at d=5,6,7.

FINITE-LEVEL / NUMERICAL ONLY.  No Theta(C7) bound is claimed.  This candidate
is expected to be KILLED by the frozen gate at d=7.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

CANDIDATE_ID = "P3-B1-SURPLUS"
METRIC_NAME = "b1_bohr_mass_surplus_over_flat"

RECORD_SPECS = [
    {
        "name": "M108_d4",
        "d": 4,
        "M": 108,
        "kind": "txt",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt",
    },
    {
        "name": "M367_d5",
        "d": 5,
        "M": 367,
        "kind": "txt",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d5_367.txt",
    },
    {
        "name": "M1109_d6",
        "d": 6,
        "M": 1109,
        "kind": "txt",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d6_1109.txt",
    },
    {
        "name": "M3670_d7",
        "d": 7,
        "M": 3670,
        "kind": "json3670",
        "path": "research/04_specialized_attacks/stage25_theta_c7/primal/d7_seed_3670_chiral.json",
    },
    {
        "name": "M3686_d7",
        "d": 7,
        "M": 3686,
        "kind": "txt",
        "path": "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d7_3686.txt",
    },
]


def _repo_root() -> Path:
    """Locate the repository root from this file's location."""
    here = Path(__file__).resolve()
    anchor = "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"
    for parent in here.parents:
        if (parent / anchor).is_file():
            return parent
    raise RuntimeError(f"cannot locate repository root above {here}")


REPO_ROOT = _repo_root()


def load_points(spec: dict) -> list[tuple[int, ...]]:
    """Load the stored coordinates of one staged record code."""
    d = int(spec["d"])
    path = REPO_ROOT / spec["path"]
    if spec["kind"] == "txt":
        pts: list[tuple[int, ...]] = []
        with open(path, "r", encoding="utf-8") as fh:
            for line in fh:
                toks = line.split()
                if not toks:
                    continue
                if len(toks) != d:
                    raise ValueError(f"bad coordinate line in {path}: {line!r}")
                pts.append(tuple(int(t) % 7 for t in toks))
    elif spec["kind"] == "json3670":
        with open(path, "r", encoding="utf-8") as fh:
            obj = json.load(fh)
        if int(obj["d"]) != d or int(obj["size"]) != int(spec["M"]):
            raise ValueError(f"record header mismatch in {path}")
        verts = obj["vertices"]
        if len(verts) != int(spec["M"]):
            raise ValueError(f"vertex count mismatch in {path}")
        pts = [tuple(int(q) % 7 for q in v) for v in verts]
    else:
        raise ValueError(f"unknown record kind {spec['kind']!r}")
    if len(pts) != int(spec["M"]):
        raise ValueError(f"record size mismatch for {spec['name']}: {len(pts)} != {spec['M']}")
    if len(set(pts)) != len(pts):
        raise ValueError(f"duplicate points in {spec['name']}")
    return pts


def b1_stats(pts: list[tuple[int, ...]], d: int) -> dict:
    """Compute the non-principal b=1 Bohr mass fraction and audit data."""
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    power = xh.real * xh.real + xh.imag * xh.imag
    total_power = float(power.sum())
    principal_power = float(power[(0,) * d])
    nonprincipal_power = total_power - principal_power
    if not (nonprincipal_power > 0.0):
        raise ValueError("non-positive non-principal Fourier power")

    grid = np.indices((7,) * d)
    outside_count = np.zeros((7,) * d, dtype=np.int16)
    for axis in range(d):
        outside_count += ((grid[axis] == 3) | (grid[axis] == 4)).astype(np.int16)
    b1_power = float(power[outside_count == 1].sum())

    p1 = b1_power / nonprincipal_power
    n = 7 ** d
    return {
        "n": n,
        "M": len(pts),
        "total_power": total_power,
        "principal_power": principal_power,
        "nonprincipal_power": nonprincipal_power,
        "b1_nonprincipal_power": b1_power,
        "p1": p1,
        "b1_fraction_of_total_power": b1_power / total_power,
        "parseval_ratio": total_power / (n * len(pts)),
    }


def main() -> None:
    per_code: list[dict] = []
    surplus_by_dim: dict[int, list[float]] = {}
    p_flat_by_dim: dict[int, float] = {}

    for spec in RECORD_SPECS:
        d = int(spec["d"])
        pts = load_points(spec)
        stats = b1_stats(pts, d)
        numerator = d * 2 * (5 ** (d - 1))
        denominator = 7 ** d - 1
        p_flat = numerator / denominator
        p_flat_by_dim[d] = p_flat
        surplus = stats["p1"] - p_flat
        surplus_by_dim.setdefault(d, []).append(surplus)
        per_code.append(
            {
                "name": spec["name"],
                "d": d,
                "M": int(spec["M"]),
                "source_path": spec["path"],
                "p1": stats["p1"],
                "p_flat": p_flat,
                "p_flat_rational": f"{numerator}/{denominator}",
                "surplus": surplus,
                "b1_nonprincipal_power": stats["b1_nonprincipal_power"],
                "nonprincipal_power": stats["nonprincipal_power"],
                "b1_fraction_of_total_power": stats["b1_fraction_of_total_power"],
                "parseval_ratio": stats["parseval_ratio"],
                "parseval_defect": stats["parseval_ratio"] - 1.0,
            }
        )

    dims = (4, 5, 6, 7)
    values = {f"d{d}": min(surplus_by_dim[d]) for d in dims}
    local_decay = {f"d{d}": (3.0 / 7.0) ** d for d in dims}
    p_flat_out = {f"d{d}": p_flat_by_dim[d] for d in dims}

    result = {
        "species": "species1",
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "claim_status": "killed (expected finite-level gate failure at d=7)",
        "finite_level_only": True,
        "theta_bound_claimed": False,
        "values": values,
        "p_flat": p_flat_out,
        "local_decay_baseline": local_decay,
        "per_code": per_code,
        "definitions": {
            "B_0": "{0, +-1, +-2}^d inside Z_7^d",
            "outside_coordinate": "chi_j in {+3,-3} = {3,4} mod 7",
            "b": "number of coordinates of chi in {3,4}",
            "xhat": "unnormalised DFT sum_{v in I} exp(-2*pi*i chi.v / 7)",
            "p1": "sum_{chi != 0, b(chi)=1} |xhat(chi)|^2 / sum_{chi != 0} |xhat(chi)|^2",
            "p_flat": "d * 2 * 5^{d-1} / (7^d - 1)",
            "surplus": "p1(I) - p_flat(d)",
            "margin": "min over staged record codes at dimension d of surplus",
            "gate_baseline": "(3/7)^d at d=5,6,7",
        },
        "witness": {
            "failing_dimension": 7,
            "failing_code": "M3670_d7",
            "p1": next(r["p1"] for r in per_code if r["name"] == "M3670_d7"),
            "p_flat": p_flat_by_dim[7],
            "surplus": next(r["surplus"] for r in per_code if r["name"] == "M3670_d7"),
            "gate_baseline": (3.0 / 7.0) ** 7,
            "d7_margin": values["d7"],
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
