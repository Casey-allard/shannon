#!/usr/bin/env python3
"""Calibration: old degree-3 NPA model solved with SCS directly.

Tests requested by lead (qd-pod1):
  * max_p at m=10 and m=11 (SCS diagnostic; also m=3,4,5 for small-m calibration)
  * feasibility at the standard-normalization slice p = 1/49 at m=10 and m=11
    (and m=3,4,5)
  * contrast: fixed p = 0.0005 at m=11 (the prior campaign's near-feasible point)

Reads prior read-only scripts (w02 direct_sdp/npa3_data) for the exact reduced
old degree-3 model; writes only under this agent's outputs/.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

for _ev in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np

HERE = Path(__file__).resolve().parent
AGENT = HERE.parent
OUT = AGENT / "outputs"
OUT.mkdir(parents=True, exist_ok=True)
ROOT = Path("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon")
W02 = ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/runs/round2/pod4_upper_round2/agents/lq-p4u-w02/scripts"
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(W02))

from scs_adapter import solve_scs  # noqa: E402
from npa3_data import build_npa3  # noqa: E402

P1_49 = 1.0 / 49.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, nargs="+", default=[3, 4, 5, 10, 11])
    ap.add_argument("--tag", default="old_degree3_scs")
    ap.add_argument("--eps", type=float, default=1e-8)
    ap.add_argument("--max-iters", type=int, default=200000)
    ap.add_argument("--time-limit", type=float, default=300.0)
    args = ap.parse_args()

    result = {
        "agent": "qd-p1-w12", "model": "old_degree3_npa2_reduced",
        "p_normalization_slice": P1_49,
        "solver": "SCS (diagnostic only, not a certificate)",
        "runs": {},
    }
    out_path = OUT / f"{args.tag}.json"
    for m in args.m:
        t0 = time.time()
        data, aux = build_npa3(m)
        meta = {
            "m": m, "n": int(data.n), "n_blocks": len(data.blocks),
            "block_names": [b.name for b in data.blocks],
            "block_sizes": [b.size for b in data.blocks],
            "eq_rows": int(data.eq_rows.shape[0]),
            "ineq_rows": int(data.ineq_rows.shape[0]),
            "build_s": time.time() - t0,
        }
        print(f"[m={m}] built n={meta['n']} blocks={meta['block_sizes']} in {meta['build_s']:.2f}s", flush=True)
        entry = {"build": meta, "runs": {}}
        tasks = [
            ("max_p", dict(objective="max_p", p_fixed=None)),
            ("feas_p_1over49", dict(objective="feas", p_fixed=P1_49)),
        ]
        if m == 11:
            tasks.append(("feas_p_0.0005", dict(objective="feas", p_fixed=0.0005)))
        for label, kw in tasks:
            rec = solve_scs(
                data, max_iters=args.max_iters, eps_abs=args.eps,
                eps_rel=args.eps, eps_infeas=1e-9, time_limit_secs=args.time_limit,
                verbose=False, **kw,
            )
            entry["runs"][label] = rec
            pr = rec.get("primal", {})
            du = rec.get("dual", {})
            inf = rec.get("info", {})
            print(
                f"  [{m} {label}] status={rec['status']} t={rec['elapsed_s']:.1f}s "
                f"p={pr.get('p')} min_eig={pr.get('min_block_eig')} "
                f"eq={pr.get('eq_max_abs')} ineq={pr.get('ineq_max_violation')} "
                f"pobj={inf.get('pobj')} dobj={inf.get('dobj')} "
                f"res_pri={inf.get('res_pri')} res_dual={inf.get('res_dual')}",
                flush=True,
            )
        result["runs"][str(m)] = entry
        out_path.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print("wrote", out_path, flush=True)


if __name__ == "__main__":
    main()
