"""01_extract_dual.py -- rerun Phase-4 Fourier-block SDP for rho_2(Q) with
CLARABEL and save the numerical dual block matrices.

Reads phase4 `rho2_build.py` (read-only import).  The dual matrices are only
the starting point for the rigorous rational/interval certificate built in
02_certify.py; after rounding to rationals and verification, the certificate
does not depend on solver precision.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import json
import os
import sys
import time
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
ROOT = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon"
P4 = os.path.join(ROOT, "research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase4/pod_s_spectral/w1_spectral_relaxations/scripts")
sys.path.insert(0, P4)
import rho2_build  # noqa: E402


def main():
    meta = rho2_build.build_problem()
    import cvxpy as cp
    prob = cp.Problem(meta["objective"], meta["cons"])
    t = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        prob.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-12)
    Zs = []
    for c in meta["cons"]:
        Z = np.asarray(c.dual_value, dtype=float)
        Z = (Z + Z.T) / 2.0
        Zs.append(Z)
    out = {
        "primal_status": prob.status,
        "primal_value": float(prob.value),
        "seconds": time.time() - t,
        "nvar": meta["nvar"],
        "single_vid": meta["single_vid"],
        "block_dims": [int(Z.shape[0]) for Z in Zs],
        "blocks": [Z.tolist() for Z in Zs],
    }
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "dual_blocks.json"), "w") as f:
        json.dump(out, f)
    print("primal", prob.value, prob.status, "blocks", out["block_dims"], "sec", time.time() - t)
    print("wrote", os.path.join(OUT, "dual_blocks.json"))


if __name__ == "__main__":
    main()
