"""01_verify_rho2.py -- independent rho_2 calibration (CLARABEL + SCS).

Verifies the assigned definition of the level-2 Lasserre / degree-4 SOS bound
rho_2 on K_n, Kbar_n (n=1..6), C5, C5bar, C7, C7bar, P6 and Petersen.
Also records exact alpha by brute force for n<=10 graphs.

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error
"""
import json
import os
import warnings

import numpy as np

import rho2lib as r

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")


def alpha_bruteforce(A):
    A = np.asarray(A, dtype=int)
    n = A.shape[0]
    best = 0
    for mask in range(1 << n):
        if mask.bit_count() <= best:
            continue
        verts = [i for i in range(n) if (mask >> i) & 1]
        ok = True
        for a in range(len(verts)):
            for b in range(a + 1, len(verts)):
                if A[verts[a], verts[b]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            best = len(verts)
    return best


def main():
    cases = []
    for n in range(1, 7):
        cases.append((f"K{n}", r.complete(n), 1.0))
        cases.append((f"Kbar{n}", r.empty(n), float(n)))
    cases += [
        ("C5", r.cycle(5), 2.0),
        ("C5bar", r.complement(r.cycle(5)), 2.0),
        ("C7", r.cycle(7), 3.0),
        ("C7bar", r.complement(r.cycle(7)), 2.0),
        ("P6", r.path(6), 3.0),
        ("Petersen_KG52", r.kneser(5, 2), 4.0),
    ]
    out = {"definition": "basis independent subsets |S|<=2; mu_empty=1; M_{S,T}=mu(S|T), 0 on edges; M>=0; rho_2=max sum_v mu({v})",
           "cases": {}, "max_abs_error_known": 0.0}
    for name, A, known in cases:
        row = {"n": int(A.shape[0]), "edges": int(A.sum() // 2), "known": known,
               "alpha_bruteforce": alpha_bruteforce(A) if A.shape[0] <= 10 else None,
               "solvers": {}}
        for solver in ["CLARABEL", "SCS"]:
            st, val, det = r.rho2(A, solver=solver, return_details=True)
            row["solvers"][solver] = {
                "status": st, "value": val,
                "basis_size": det.get("basis_size"),
                "n_variables_mu": det.get("n_variables_mu"),
                "min_eig_M": det.get("min_eig_M"),
            }
            if val is not None and known is not None:
                out["max_abs_error_known"] = max(out["max_abs_error_known"], abs(val - known))
        vals = [v["value"] for v in row["solvers"].values() if v["value"] is not None]
        row["value_CLARABEL"] = row["solvers"]["CLARABEL"]["value"]
        row["value_SCS"] = row["solvers"]["SCS"]["value"]
        row["solver_diff"] = abs(vals[0] - vals[1]) if len(vals) == 2 else None
        out["cases"][name] = row
        print(f"{name:14s} n={row['n']:2d} known={known} CLARABEL={row['value_CLARABEL']} SCS={row['value_SCS']}", flush=True)
    out["passes_known_calibration"] = out["max_abs_error_known"] < 1e-4
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "01_verify_rho2.json"), "w") as f:
        json.dump(out, f, indent=1)
    print("max abs error vs known:", out["max_abs_error_known"], "pass:", out["passes_known_calibration"])
    print("wrote", os.path.join(OUT, "01_verify_rho2.json"))


if __name__ == "__main__":
    main()
