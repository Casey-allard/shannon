#!/usr/bin/env python3
"""W01 task 1: replicate the baseline m=10 calibrations and the reported
2026-12-20 POVM-search Fo values on the same seeds with an independent
reimplementation of the frame-exact objective/gradient and Adam update."""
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

# Values printed in 2026-12-20 povm_search.md / results/povm_search.json
REPORTED = {
    (3, 0): 0.866553, (3, 1): 0.845639,
    (4, 0): 0.689984, (4, 1): 0.500676,
    (5, 0): 0.483379, (5, 1): 0.484115,
    (6, 0): 0.395799, (6, 1): 0.398986,
    (3, "warm"): 0.444830, (4, "warm"): 0.312592,
}


def main():
    t0 = time.time()
    out = {
        "description": "Independent reimplementation replication of the 2026-12-20 frame-exact POVM search baselines: m=10 calibrations (Fo=0) and m=11 Adam values on the same seeds. Warm starts use the same HiGHS MILP independent set reconstructed by the baseline script (MILP_INDEP).",
        "reported_values_2026_12_20": {"%s-%s" % k: v for k, v in REPORTED.items()},
        "classical_m10_calibration": [],
        "m11_baseline_runs": [],
    }

    # m=10 calibrations in r=2..6 (old script) and up to 12 (our extension)
    for r in range(2, 13):
        Wm, Q = W.classical_W(r)
        Fo = W.objective_W(Wm)
        rec = {"r": r, "m": 10, "Fo": float(Fo),
               "frame_error": float(max(np.max(np.abs(w.conj().T @ w - np.eye(r) / r)) for w in Wm))}
        out["classical_m10_calibration"].append(rec)

    # exactly the old m=11 Adam runs: r=3,4,5,6 x 2 seeds, 700 steps, lr=0.01
    for r in (3, 4, 5, 6):
        for s in range(2):
            seed = 20261220 + 1000 * r + s
            Q0 = np.stack(W.init_Q(11, r, seed))
            lam0 = np.ones(r) / math.sqrt(r)
            res = W.adam_stiefel_v2(Q0, lam0, steps=700, lr=0.01)
            rec = {"r": r, "m": 11, "seed": seed, "steps": 700, "lr": 0.01,
                   "warm_start": None, "reported_best_Fo": REPORTED[(r, s)]}
            rec.update({k: v for k, v in res.items() if k != "best_Q"})
            rec["abs_diff_vs_reported"] = abs(rec["best_Fo"] - REPORTED[(r, s)])
            out["m11_baseline_runs"].append(rec)
            print("r=%d seed=%d best_Fo=%.9g reported=%.6g diff=%.3g lam=%s" %
                  (r, seed, rec["best_Fo"], REPORTED[(r, s)],
                   rec["abs_diff_vs_reported"], np.round(np.sort(np.abs(res["best_lam"]))[::-1], 4)), flush=True)

    # exactly the old warm-start runs: r=3,4, seed + 77, 700 steps, lr=0.01
    for r in (3, 4):
        seed = 20261220 + 1000 * r + 77
        Q10 = W.classical_Q(r, indep=W.MILP_INDEP, indep2=W.MILP_INDEP2)
        Q11 = W.init_Q(1, r, seed)[0]
        Q0 = np.stack(Q10 + [Q11])
        lam0 = np.ones(r) / math.sqrt(r)
        res = W.adam_stiefel_v2(Q0, lam0, steps=700, lr=0.01)
        rec = {"r": r, "m": 11, "seed": seed, "steps": 700, "lr": 0.01,
               "warm_start": "feasible m=10 + random 11th", "reported_best_Fo": REPORTED[(r, "warm")]}
        rec.update({k: v for k, v in res.items() if k != "best_Q"})
        rec["abs_diff_vs_reported"] = abs(rec["best_Fo"] - REPORTED[(r, "warm")])
        out["m11_baseline_runs"].append(rec)
        print("warm r=%d seed=%d best_Fo=%.9g reported=%.6g diff=%.3g lam=%s" %
              (r, seed, rec["best_Fo"], REPORTED[(r, "warm")],
               rec["abs_diff_vs_reported"], np.round(np.sort(np.abs(res["best_lam"]))[::-1], 4)), flush=True)

    diffs = [rec["abs_diff_vs_reported"] for rec in out["m11_baseline_runs"]]
    out["summary"] = {
        "max_abs_diff_vs_reported": float(max(diffs)),
        "all_m10_fo_zero": bool(all(c["Fo"] == 0.0 for c in out["classical_m10_calibration"])),
        "min_best_Fo": float(min(rec["best_Fo"] for rec in out["m11_baseline_runs"])),
        "replication_within_1e-6": bool(max(diffs) < 1e-6),
    }
    out["runtime_sec"] = time.time() - t0
    os.makedirs(OUT, exist_ok=True)
    W.json_dump(os.path.join(OUT, "baseline_replication.json"), out)
    print(json.dumps(out["summary"], indent=2))
    print("runtime", round(out["runtime_sec"], 2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
