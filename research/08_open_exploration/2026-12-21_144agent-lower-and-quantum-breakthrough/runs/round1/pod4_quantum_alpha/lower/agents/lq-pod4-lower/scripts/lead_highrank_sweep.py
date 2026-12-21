#!/usr/bin/env python3
"""Lead supplementary rank-one-per-site Adam sweep m=11, r=9..16 (local dim up to 16).

Independent cross-check of W01/W07.  Run from lower/:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      agents/lq-pod4-lower/scripts/lead_highrank_sweep.py
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
AGENT = os.path.dirname(HERE)
LOWER = os.path.dirname(os.path.dirname(AGENT))
sys.path.insert(0, os.path.join(LOWER, "common"))
sys.path.insert(0, HERE)
import c7sq  # noqa: E402
import lead_constraints_and_baseline as base  # noqa: E402

OUT = os.path.join(AGENT, "outputs")
os.makedirs(OUT, exist_ok=True)


def main():
    t0 = time.time()
    _, indep = base.alpha_and_set()
    out = {"agent": "lq-pod4-lower", "sweep": "m11 rank-one-per-site Adam r=9..16", "runs": []}
    for r in range(9, 17):
        # 1) warm m=11? use m=10 independent set frame on first 10 + random 11th
        rng = np.random.default_rng(9000 + r)
        z = rng.normal(size=(c7sq.NV, r)) + 1j * rng.normal(size=(c7sq.NV, r))
        Q11 = base.orthonormalize(z)
        Q0 = []
        for i in range(10):
            Q = np.zeros((c7sq.NV, r), dtype=np.complex128)
            for j in range(r):
                # spread r basis vectors over the 10 independent vertices cyclically
                u = indep[(i + j) % 10]
                Q[u, j] = 1.0
            Q0.append(Q)
        Q0.append(Q11)
        for lamkind, lam0 in (("uniform", np.ones(r) / np.sqrt(r)),
                               ("spike", np.r_[np.ones(r - 1) * 0.1, 1.0] / np.sqrt((r - 1) * 0.01 + 1))):
            Fo, Qb, lamb, first = base.adam(Q0, lam0, steps=500, lr=0.01)
            out["runs"].append({"r": r, "start": "warm_m10+" + lamkind, "Fo0": first,
                                "best_Fo": Fo, "best_lam_min": float(np.min(lamb)),
                                "best_lam_max": float(np.max(lamb))})
        # 2) random complex init
        Qr = base.init_Q(11, r, 11221 + r, "complex")
        Fo, Qb, lamb, first = base.adam(Qr, np.ones(r) / np.sqrt(r), steps=500, lr=0.01)
        out["runs"].append({"r": r, "start": "random_complex", "Fo0": first,
                            "best_Fo": Fo, "best_lam_min": float(np.min(lamb)),
                            "best_lam_max": float(np.max(lamb))})
        print("r=%d done best so far" % r, flush=True)
    out["best_by_r"] = {}
    for item in out["runs"]:
        k = str(item["r"])
        if k not in out["best_by_r"] or item["best_Fo"] < out["best_by_r"][k]["best_Fo"]:
            out["best_by_r"][k] = item
    out["elapsed_seconds"] = round(time.time() - t0, 2)
    with open(os.path.join(OUT, "lead_highrank_sweep.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(json.dumps({k: round(v["best_Fo"], 6) for k, v in out["best_by_r"].items()}, indent=2))


if __name__ == "__main__":
    main()
