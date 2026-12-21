#!/usr/bin/env python3
"""Re-run the specs that failed in the main pass before two seed bugs were fixed:
  * real warm_w03 seed casting (K=2..5)
  * prior r< K embedding shape in frame9.seed_from_betas (K=6..9)
Uses the same run_search helpers and appends to outputs/results.jsonl.
"""
from __future__ import annotations

import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_search as rs  # noqa: E402

SPECS = [
    dict(group="extra", K=2, real=True, family="warm_w03", seed=0, steps=140, lr=0.03),
    dict(group="extra", K=2, real=True, family="warm_w03", seed=7, steps=120, lr=0.03, objective="R"),
    dict(group="extra", K=3, real=True, family="warm_w03", seed=0, steps=120, lr=0.03),
    dict(group="extra", K=4, real=True, family="warm_w03", seed=0, steps=120, lr=0.03),
    dict(group="extra", K=5, real=True, family="warm_w03", seed=0, steps=120, lr=0.03),
    dict(group="extra", K=6, real=False, family="prior", prior_r=4, seed=4, steps=80, lr=0.02),
    dict(group="extra", K=7, real=False, family="prior", prior_r=5, seed=5, steps=80, lr=0.02),
    dict(group="extra", K=8, real=False, family="prior", prior_r=6, seed=6, steps=80, lr=0.02),
]
for r in range(3, 9):
    SPECS.append(dict(group="extra", K=9, real=False, family="prior", prior_r=r, seed=r,
                      steps=80 if r <= 6 else 70, lr=0.02))
for r in range(3, 9):
    SPECS.append(dict(group="extra", K=9, real=True, family="prior", prior_r=r, seed=r,
                      steps=55 if r <= 6 else 50, lr=0.02))


def main():
    t0 = time.time()
    print(f"extra runs: {len(SPECS)}")
    for i, spec in enumerate(SPECS):
        try:
            rec, Q, lam, rho, betas, Y, tag = rs.run_adam(spec)
            with open(rs.RESULTS, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
            rs.update_best(rec, Q, lam, rho, betas, Y, tag)
            print(f"[{i+1}/{len(SPECS)}] {tag}: Fo {rec['Fo_init']:.3e}->{rec['Fo_final']:.3e} "
                  f"R {rec['R_init']:.3e}->{rec['R_final']:.3e} "
                  f"res {rec['residual_init']:.3e}->{rec['metrics']['residual_metric']:.3e} "
                  f"({rec['elapsed']:.1f}s)", flush=True)
        except Exception as e:  # noqa: BLE001
            print(f"[{i+1}/{len(SPECS)}] ERROR {spec}: {type(e).__name__}: {e}", flush=True)
            with open(os.path.join(rs.OUT, "errors.log"), "a") as fh:
                fh.write(json.dumps({"spec": spec, "error": repr(e)}) + "\n")
    best = rs._load_json(rs.BEST, {})
    rs._save_json(rs.SUMMARY, {
        "time": time.strftime("%Y-%m-%dT%H:%M:%S"), "group": "extra",
        "n_runs_group": len(SPECS), "elapsed_group_s": time.time() - t0,
        "overall_Fo": best.get("overall_Fo"),
        "overall_residual": best.get("overall_residual"),
        "by_residual": best.get("by_residual", {}),
        "by_Fo": best.get("by_Fo", {}),
    })
    print("extra elapsed", time.time() - t0)


if __name__ == "__main__":
    main()
