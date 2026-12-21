#!/usr/bin/env python3
"""Fresh in-memory CLARABEL rerun of the old degree-3 NPA-2 SDPs.

Uses the old campaign's own `_solve_sdp` wrapper (which catches warnings inside
`warnings.catch_warnings(record=True)`, so -W error does not abort the solve).
The old campaign directory is only imported read-only; nothing is written
outside this agent's outputs directory.

Run locked:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 \
  OMP_NUM_THREADS=1 /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
  baseline_clarabel_rerun.py
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import receipt_checker as rc  # noqa: E402


def main():
    out = {"script": "baseline_clarabel_rerun.py", "runs": {}}
    mod = rc._load_old_npa2()
    for m, tag in ((10, "max_p"), (11, "unscaled_max_p")):
        par = mod.build_parameterization(m)
        blocks = mod.build_localizing_blocks(m, par)
        mblocks = mod.build_m_blocks(m, par)
        E_sum, rank = mod.build_sum_constraints(m, par)
        prob, x, cons = mod.assemble_sdp(m, par, blocks, mblocks, E_sum)
        t0 = time.time()
        rs = mod._solve_sdp(prob, "CLARABEL")
        xv = None if x.value is None else np.asarray(x.value, dtype=float)
        item = {"m": m, "kind": tag, "elapsed_s": time.time() - t0,
                "solve": rs, "x_value_available": bool(xv is not None),
                "prob_value": None if prob.value is None else float(prob.value)}
        if xv is not None:
            item["residuals"] = mod.residual_summary(xv, blocks, mblocks, E_sum, par)
            item["x_vector"] = [float(v) for v in xv]
        out["runs"][f"m{m}_{tag}"] = item
        print(json.dumps({k: item[k] for k in ("m", "kind", "elapsed_s",
                                               "x_value_available", "prob_value")}),
              flush=True)
        rc.dump_json(out, HERE / "outputs" / "baseline_clarabel_fresh.json")
    # m=11 scaled fixed p=0.001 (maximize 0 subject to p=0.001)
    m = 11
    par = mod.build_parameterization(m)
    blocks = mod.build_localizing_blocks(m, par)
    mblocks = mod.build_m_blocks(m, par)
    E_sum, rank = mod.build_sum_constraints(m, par)
    scale = mod.column_norm_scale(blocks, mblocks, par)
    prob2, y, cons2, scale2, z = mod.assemble_sdp2(
        m, par, blocks, mblocks, E_sum, scale=scale, p_fixed=0.001,
        maximize_p=False)
    t0 = time.time()
    rs2 = mod._solve_sdp(prob2, "CLARABEL")
    xv = None if y.value is None else np.asarray(scale2, dtype=float) * np.asarray(
        y.value, dtype=float)
    item = {"m": 11, "kind": "scaled_fixed_p_0.001", "elapsed_s": time.time() - t0,
            "solve": rs2, "x_value_available": bool(xv is not None),
            "prob_value": None if prob2.value is None else float(prob2.value)}
    if xv is not None:
        item["residuals"] = mod.residual_summary(xv, blocks, mblocks, E_sum, par)
        item["x_vector"] = [float(v) for v in xv]
    out["runs"]["m11_scaled_fixed_p_0.001"] = item
    rc.dump_json(out, HERE / "outputs" / "baseline_clarabel_fresh.json")
    print(json.dumps({k: item[k] for k in ("m", "kind", "elapsed_s",
                                           "x_value_available", "prob_value")}),
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
