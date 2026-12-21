#!/usr/bin/env python3
"""Worker p3-w06 evidence script: P3-B1-SURPLUS b=1 Bohr-mass kill record.

Computes, from the actual stored record-code coordinate files, for d = 4,5,6,7:

  p1(I)      = non-principal b=1 Bohr mass fraction of indicator x of I
             = sum_{chi != 0, b(chi)=1} |xhat(chi)|^2 / sum_{chi != 0} |xhat(chi)|^2
  p_flat(d)  = d * 2 * 5^{d-1} / (7^d - 1)
  surplus(I)= p1(I) - p_flat(d)
  margin(d)  = min over staged record codes at d of surplus

Then invokes the frozen campaign verifier on
candidates_lead/P3-B1-SURPLUS/manifest.json and embeds the exact failing gate
check records.  FINITE-LEVEL / NUMERICAL ONLY; no Theta(C7) bound is claimed.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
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

HERE = Path(__file__).resolve()
WORKER_DIR = HERE.parent


def _find_ancestor_with(rel: str) -> Path:
    for parent in HERE.parents:
        if (parent / rel).is_file():
            return parent
    raise RuntimeError(f"cannot locate ancestor containing {rel} above {HERE}")


REPO_ROOT = _find_ancestor_with(
    "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt"
)
CAMPAIGN_ROOT = _find_ancestor_with("checks/verify_candidate.py")
CANDIDATE_DIR = CAMPAIGN_ROOT / "runs/round1/pod3_globald/candidates_lead/P3-B1-SURPLUS"
VERIFY = CAMPAIGN_ROOT / "checks/verify_candidate.py"


def load_points(spec: dict) -> list[tuple[int, ...]]:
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
        if len(obj["vertices"]) != int(spec["M"]):
            raise ValueError(f"vertex count mismatch in {path}")
        pts = [tuple(int(q) % 7 for q in v) for v in obj["vertices"]]
    else:
        raise ValueError(f"unknown record kind {spec['kind']!r}")
    if len(pts) != int(spec["M"]):
        raise ValueError(f"size mismatch for {spec['name']}: {len(pts)} != {spec['M']}")
    if len(set(pts)) != len(pts):
        raise ValueError(f"duplicate points in {spec['name']}")
    return pts


def b1_stats(pts: list[tuple[int, ...]], d: int) -> dict:
    x = np.zeros((7,) * d, dtype=np.float64)
    for p in pts:
        x[p] = 1.0
    xh = np.fft.fftn(x)
    power = xh.real * xh.real + xh.imag * xh.imag
    total_power = float(power.sum())
    principal_power = float(power[(0,) * d])
    nonprincipal_power = total_power - principal_power
    grid = np.indices((7,) * d)
    outside_count = np.zeros((7,) * d, dtype=np.int16)
    for axis in range(d):
        outside_count += ((grid[axis] == 3) | (grid[axis] == 4)).astype(np.int16)
    b1_power = float(power[outside_count == 1].sum())
    return {
        "n": 7 ** d,
        "M": len(pts),
        "total_power": total_power,
        "principal_power": principal_power,
        "nonprincipal_power": nonprincipal_power,
        "b1_nonprincipal_power": b1_power,
        "p1": b1_power / nonprincipal_power,
        "b1_fraction_of_total_power": b1_power / total_power,
        "parseval_ratio": total_power / ((7 ** d) * len(pts)),
    }


def run_gate() -> dict:
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [
            sys.executable,
            "-B",
            "-W",
            "error",
            str(VERIFY),
            "--manifest",
            str(CANDIDATE_DIR / "manifest.json"),
        ],
        cwd=str(CAMPAIGN_ROOT),
        env=env,
        capture_output=True,
        text=True,
        timeout=120,
        check=False,
    )
    if proc.stderr.strip():
        raise RuntimeError(f"gate wrote stderr: {proc.stderr[-2000:]}")
    gate = json.loads(proc.stdout)
    return {"gate": gate, "exit_code": proc.returncode}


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

    gate_info = run_gate()
    gate = gate_info["gate"]
    checks = gate.get("checks", [])
    failing = [c for c in checks if not c["passed"]]
    beats_checks = [c for c in checks if "beats_local_decay" in c["id"]]

    result = {
        "agent": "p3-w06",
        "pod": "pod3_globald",
        "candidate_id": CANDIDATE_ID,
        "metric_name": METRIC_NAME,
        "direction": "higher_is_better",
        "status": "killed",
        "finite_level_only": True,
        "theta_bound_claimed": False,
        "per_code": per_code,
        "values": values,
        "p_flat": {f"d{d}": p_flat_by_dim[d] for d in dims},
        "local_decay_baseline": local_decay,
        "gate": {
            "candidate_manifest": "candidates_lead/P3-B1-SURPLUS/manifest.json",
            "gate_version": gate.get("gate_version"),
            "exit_code": gate_info["exit_code"],
            "gate_passed": bool(gate.get("passed")),
            "n_checks": len(checks),
            "n_failed": len(failing),
            "failed_check_ids": gate.get("failed_checks", []),
            "failing_gate_checks": failing,
            "beats_local_decay_checks": beats_checks,
        },
        "witness": {
            "falsifier": "d=7 M=3670 surplus < 0",
            "failing_dimension": 7,
            "failing_code": "M3670_d7",
            "p1": next(r["p1"] for r in per_code if r["name"] == "M3670_d7"),
            "p_flat": p_flat_by_dim[7],
            "surplus": next(r["surplus"] for r in per_code if r["name"] == "M3670_d7"),
            "gate_baseline_d7": local_decay["d7"],
            "d7_margin": values["d7"],
            "excess_over_gate_baseline_d7": values["d7"] - local_decay["d7"],
        },
    }
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
