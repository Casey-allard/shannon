#!/usr/bin/env python3
"""Quick n=2 Las_2 positive reproduction only (49-vertex calibration)."""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "prior_engine"))
from m1_c7_fft_wedderburn_engine import C7FFTWedderburnEngine, THETA_C7
from run_las2_c7_3 import polish, summarize

def main():
    t0 = time.time()
    eng = C7FFTWedderburnEngine(2)
    aud = eng.run_audit_0()
    s = eng.solve_admm(signed=False, max_iters=1500, rho_init=5.0, tol=1e-9, log_every=250)
    sp, c = polish(eng, s, dual_maxiter=180, primal_delta=1e-6)
    out = {"theta_C7": THETA_C7, "theta_C7_cubed": THETA_C7 ** 3,
           "C7_pow2": {"audit0": aud, "n_vars": int(eng.n_vars), "n_reps": int(eng.n_reps),
                       "n_subblocks": int(eng.n_subblocks),
                       "C7_2_pos": summarize("C7_2_pos", sp, c, ref=10.01097889751517)},
           "total_elapsed_sec": time.time() - t0}
    os.makedirs(os.path.join(HERE, "out"), exist_ok=True)
    np.savez_compressed(os.path.join(HERE, "out", "las2_n2_y.npz"), C7_2_pos_y=sp["y"])
    with open(os.path.join(HERE, "out", "las2_n2_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("saved out/las2_n2_results.json", out["total_elapsed_sec"], flush=True)

if __name__ == "__main__":
    main()
