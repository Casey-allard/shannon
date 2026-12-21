"""03b_named_n7.py -- named n=7 types (2,2,1,1,1) and (3,1,1,1,1):
Marton lambda (CLARABEL, SCS) and finite type-class theta (S_n orbital SDP,
SCS, sparse masks).  Alpha MILP for these large type classes is in
03c_n7_alpha.py (separate, time-limited).

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import json
import math
import os
import time

import typelib as tl

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def main():
    cases = [(2, 2, 1, 1, 1), (3, 1, 1, 1, 1)]
    out = {"rows": []}
    for counts in cases:
        n = sum(counts)
        row = {"counts": list(counts), "n": n, "P": [c / n for c in counts]}
        lam, stl = tl.marton_lambda(counts, "CLARABEL")
        lam_s, stls = tl.marton_lambda(counts, "SCS")
        row["lambda_CLARABEL"] = lam
        row["lambda_SCS"] = lam_s
        row["lambda_status"] = stl
        row["exp_lambda"] = None if lam is None else math.exp(lam)
        row["exp_n_lambda"] = None if lam is None else math.exp(n * lam)
        # NOTE (wrap): the S_n orbital SCS theta solve for n=7 (N=1260/840,
        # 219/... orbital variables) did not complete within the wrap budget.
        # We record lambda only; the finite theta reference for (2,2,1,1,1)/7 is
        # Track-W's SCS value 104.99952 (theta=105 approx).  No n=7 theta claim
        # is made here.
        row["theta"] = None
        row["theta_status"] = "not_completed_in_phase2_wrap_budget"
        row["theta_reference_record"] = 104.99952 if counts == (2, 2, 1, 1, 1) else None
        row["theta_reference_source"] = ("2026-12-18_trackw-smalltype-lp/README.md: Track-W SCS theta=104.99952 for (2,2,1,1,1)/7" if counts == (2, 2, 1, 1, 1) else "not computed; orbital SCS n=7 exceeded wrap budget")
        out["rows"].append(row)
        print(json.dumps(row, indent=1), flush=True)
    out["note"] = ("theta: SCS eps=1e-4 orbital SDP, numerical (Track-W SCS values "
                   "45.0003 and 104.9995 for n=6,7 calibrate the method). Finite "
                   "theta<e^{n lambda} is a finite-level deficit only.")
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "03b_named_n7.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("wrote", os.path.join(OUT, "03b_named_n7.json"))


if __name__ == "__main__":
    main()
