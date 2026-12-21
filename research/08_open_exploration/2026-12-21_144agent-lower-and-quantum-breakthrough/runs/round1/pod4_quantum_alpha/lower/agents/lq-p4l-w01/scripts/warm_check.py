#!/usr/bin/env python3
"""Warm-start probe at ranks 5..12: feasible m=10 code (built from the same
MILP independent set as the 2026-12-20 baseline) + random 11th frame, then
baseline Adam (700 steps, lr=0.01).  Used to compare with the lead's
cross-check values and to pick warm-start seeds for the main rank sweep."""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import w01lib as W

OUT = os.path.join(os.path.dirname(HERE), "outputs")


def main():
    out = {"description": "Warm-start Adam probe r=5..12, feasible m=10 + random 11th, seed 20261220+1000*r+77, 700 steps lr=0.01.",
           "runs": []}
    for r in range(5, 13):
        seed = 20261220 + 1000 * r + 77
        Q10 = W.classical_Q(r, indep=W.MILP_INDEP, indep2=W.MILP_INDEP2)
        Q11 = W.init_Q(1, r, seed)[0]
        Q0 = np.stack(Q10 + [Q11])
        lam0 = np.ones(r) / math.sqrt(r)
        # verify the m=10 block alone is feasible
        Q10a = np.stack(Q10)
        Fo10 = W.objective_pairs_q(Q10a, np.ones(r) / math.sqrt(r))
        t = time.time()
        res = W.adam_stiefel_v2(Q0, lam0, steps=700, lr=0.01)
        dt = time.time() - t
        rec = {"r": r, "seed": seed, "steps": 700, "lr": 0.01,
               "warm_m10_Fo": float(Fo10),
               "initial_Fo": float(res["initial_Fo"]),
               "best_Fo": float(res["best_Fo"]),
               "Fo_recomputed": float(res["Fo_recomputed"]),
               "best_lam": res["best_lam"],
               "lam_sorted_abs": [float(x) for x in np.sort(np.abs(res["best_lam"]))[::-1]],
               "orthogonality_error": float(res["orthogonality_error"]),
               "runtime_sec": dt}
        out["runs"].append(rec)
        print("warm r=%d seed=%d m10_Fo=%.3g init=%.6g best=%.9g time=%.1fs" %
              (r, seed, Fo10, res["initial_Fo"], res["best_Fo"], dt), flush=True)
        W.json_dump(os.path.join(OUT, "warm_check_r5_12.json"), out)
    out["summary"] = {str(r["r"]): r["best_Fo"] for r in out["runs"]}
    W.json_dump(os.path.join(OUT, "warm_check_r5_12.json"), out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
