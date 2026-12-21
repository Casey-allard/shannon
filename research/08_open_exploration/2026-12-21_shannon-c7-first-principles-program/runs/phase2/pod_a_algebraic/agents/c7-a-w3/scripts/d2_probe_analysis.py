#!/usr/bin/env python3
"""Post-process d2_probe.json with the singular-value threshold tau=1e-10
(zeros of PSD matrices appear as ~1e-16 and would contribute spuriously to
sum sigma^p for small p), and record two analytic counterexamples to naive
proof routes for the d=2 lower bound.
"""
import json, math
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"
TAU = 1e-10

def main():
    d = json.loads((OUT / "d2_probe.json").read_text())
    cs = np.array(d["clique_x_check"]["sv"])
    res = {}
    for ps, v in d["min_sum_sigma_p"].items():
        p = float(ps)
        sv = np.array(v["sv_best"])
        val = float((sv[sv > TAU] ** p).sum() / 2.0)
        cl = float((cs[cs > TAU] ** p).sum() / 2.0)
        res[ps] = {"thresholded_best": val, "clique_value": cl,
                   "diff": val - cl, "n_sv_above_tau": int((sv > TAU).sum()),
                   "sv_nonzero": sorted([float(x) for x in sv[sv > TAU]], reverse=True)}
    # explicit d=2 representation: one edge block t*I both directions, t=1.1
    t = 1.1
    sv_edge = np.array([1 + t, 1 + t, abs(1 - t), abs(1 - t)] + [1.0] * 10)
    edge_prof = {"t": t,
                 "singular_values": sv_edge.tolist(),
                 "product_nonzero_singular_values": float(np.prod(sv_edge)),
                 "sum_sigma_p_over_2": {str(p): float((sv_edge ** p).sum() / 2.0)
                                        for p in (0.02, 0.1, 0.3, 0.5, 0.8)},
                 "note": "valid d=2 representation (diagonal I2 blocks, one cyclic edge block tI2 both ways); product of nonzero singular values <1, refuting a determinant/product>=1 proof route."}
    out = {"tau": TAU,
           "d2_min_sum_sigma_p_thresholded": res,
           "sigma7_can_be_below_1": {"min_found_sigma7": d["min_sigma7"]["best"],
                                      "sv_at_min": d["min_sigma7"]["sv_best"]},
           "edge_block_counterexample": edge_prof}
    (OUT / "d2_probe_analysis.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))

if __name__ == "__main__":
    main()
