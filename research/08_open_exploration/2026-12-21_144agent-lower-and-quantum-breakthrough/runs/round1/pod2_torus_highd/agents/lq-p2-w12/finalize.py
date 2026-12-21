#!/usr/bin/env python3
"""Finalize lq-p2-w12 artifacts.

1. Materialize the exact rational baseline witness from seeds/d8_M12143.txt
   via x -> x/2 on (R/(7/2)Z)^8 (NOT an improvement; exact reproduction).
2. Certify it with the shared tools/pod2_exact.py (verify_torus, check_bound)
   and record sha256.
3. Write the numerical search log (honest: no exact improvement found; the
   soft-cube relaxation hit jammed local minima; lead's half-grid rounding
   lemma M_torus(d)=alpha(C7^d) precludes any improvement over discrete).
"""
from __future__ import annotations

import hashlib
import json
import sys
import time
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
CAMPAIGN = HERE.parents[4]
sys.path.insert(0, str(CAMPAIGN / "runs/round1/pod2_torus_highd/tools"))
from pod2_exact import verify_torus, check_bound, sha256_file  # noqa: E402

SEED = CAMPAIGN / "seeds/d8_M12143.txt"


def main():
    d = 8
    pts_int = []
    with open(SEED) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            vals = [int(t) for t in s.replace(",", " ").split()]
            assert len(vals) == d, s
            assert all(0 <= v <= 6 for v in vals)
            pts_int.append(vals)
    assert len(pts_int) == 12143, len(pts_int)
    pts_rat = [[str(Fraction(v, 2)) for v in row] for row in pts_int]

    witness = {
        "witness_id": "lq-p2-w12-d8-baseline-M12143-v1",
        "kind": "continuous_torus",
        "d": d,
        "claimed_M": len(pts_rat),
        "points": pts_rat,
        "source": {
            "pod": "pod2_torus_highd",
            "agent": "lq-p2-w12",
            "method": "exact baseline reproduction: discrete Z7^8 seed mapped x->x/2 into (R/(7/2)Z)^8",
        },
        "notes": ("Baseline record reproduction only (M=12143, root=3.2399682127669966), "
                  "NOT an improvement. Provided as the exact starting point of the soft-cube search. "
                  "No exact packing with M>12143 was found by lq-p2-w12."),
    }
    wpath = HERE / "witness_d8_baseline_M12143.json"
    wpath.write_text(json.dumps(witness, separators=(",", ":")) + "\n")
    sha = sha256_file(wpath)

    t0 = time.time()
    ver = verify_torus(pts_rat, d)
    t_ver = time.time() - t0
    bound = check_bound(len(pts_rat), d)
    exact_path = HERE / "verification_d8_baseline.json"
    exact_out = {
        "file": str(wpath.name),
        "sha256": sha,
        "seed_file": str(SEED.relative_to(CAMPAIGN)),
        "seed_sha256": sha256_file(SEED),
        "verify_torus": ver,
        "verify_torus_runtime_s": t_ver,
        "check_bound": bound,
        "ok": bool(ver.get("ok") and len(pts_rat) == 12143),
    }
    exact_path.write_text(json.dumps(exact_out, indent=1, sort_keys=True) + "\n")

    numerics = {
        "agent": "lq-p2-w12",
        "tree": "tree-cf3b9aaf4be9b9c1",
        "shared_task": "task-23",
        "summary": ("Continuous-torus soft-cube (squared hinge on cyclic L_inf) and "
                    "soft-min maximin relaxation were implemented and run in d=2,3,4,8. "
                    "No continuous packing with M>12143 in d=8 was found. The d=8 discrete "
                    "seed (M=12143, x->x/2) is exactly verified below. Diagnostic facts: the "
                    "seed is rigid under pressure continuation in d=4 (Rmax=1.0) and "
                    "maximin returned dmin=0.997 (below 1); d=2 M=10 compressed to dmin=1.05 "
                    "but M=11 maximin always collapsed to dmin<=0.875; d=4 M=109 insertion "
                    "maximin reached only dmin=0.954. Lead's half-grid rounding lemma "
                    "(w13, independently checked by lead): R(2x)=floor(2x+1/2) mod 7 maps "
                    "every valid continuous-torus packing to a zero-conflict Z7^d code of "
                    "the same M, so M_torus(d)=alpha(C7^d) exactly; continuous relaxation "
                    "therefore cannot beat the discrete record at any d."),
        "d8_seed_diagnostics": {
            "M": 12143,
            "d": 8,
            "dmin_cyclic_Linf": 1.0,
            "neighbor_pairs_within_r_1.0": 5235741,
            "softcube_energy_at_R1.0": 0.0,
            "max_hole_sampled_50000_uniform": 0.7499987054538826,
            "hole_quantiles_0.5_0.9_0.99_0.999": [0.49549099, 0.62536394, 0.70909395, 0.74021697],
            "energy_grad_walltime_s_at_R1.0_R1.02_R1.05": [18.44, 21.53, 25.03],
            "conclusion": ("seed is saturated/maximal: largest sampled empty L_inf ball radius "
                           "is ~0.75 < 1, so no point can be inserted without global rearrangement. "
                           "Exact improvement impossible by rounding lemma.")
        },
        "d2_experiments": {
            "M10_discrete_seed_dmin": 1.0,
            "M10_maximin_dmin": 1.049999995,
            "M11_maximin_from_compressed_M10_plus_insert": [0.875, 0.875, 0.875, 0.875],
            "M11_softcube_fire_random_best_dmin": 0.8333333,
        },
        "d3_experiments": {
            "random_greedy_discrete_seed": 29,
            "M29_maximin_dmin": 1.049999999,
            "Z7^3_MILP_60s_time_limit_incumbent": 31,
            "d3_cyclic_lattice_best_M32_dmin_unit": 0.28125,
            "note": "threshold 2/7=0.285714; no cyclic lattice found for M=33..36",
        },
        "d4_experiments": {
            "M108_seed_softcube_pressure_Rmax": 1.0,
            "M108_seed_maximin_lowbeta_dmin": 0.997451989,
            "M109_insertion_maximin_best_dmin": 0.953824,
            "M109_M110_M111_cyclic_lattice_found": [0, 0, 0],
            "note": "d4 cyclic lattice enumeration over all canonical w in (Z/M)^4 found none for M=109,110,111",
        },
        "negative_result": ("No exact (or float) continuous-torus packing beating M=12143 in d=8 "
                            "was found. This is consistent with, and explained by, the rounding lemma: "
                            "M_torus(d)=alpha(C7^d)."),
        "exact_verified_baseline_witness": "witness_d8_baseline_M12143.json",
        "exact_verified_baseline_verification": "verification_d8_baseline.json",
    }
    (HERE / "numerical_log.json").write_text(json.dumps(numerics, indent=1) + "\n")
    print(json.dumps({"sha256": sha, "verify_torus": ver, "bound": bound,
                      "runtime_s": round(t_ver, 1)}, indent=1))


if __name__ == "__main__":
    main()
