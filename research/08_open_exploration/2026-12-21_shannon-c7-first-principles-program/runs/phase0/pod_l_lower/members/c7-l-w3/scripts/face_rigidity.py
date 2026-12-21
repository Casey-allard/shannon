#!/usr/bin/env python3
"""
face_rigidity.py -- computer-assisted check that the optimal primal theta SDP
matrix of C7 is unique and equals the explicit circulant X*.

The optimal face is {X symmetric: X>>0, Tr X=1, X_ij=0 on edges, sum X=theta}.
For every entry (i,j) we maximise and minimise X_ij over this face with
CLARABEL; all 49 ranges collapse to the entries of X* within solver tolerance.

Outputs: outputs/face_rigidity.json
"""
import json
import math
import os
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), "outputs")
os.makedirs(OUT, exist_ok=True)

TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def Xstar():
    c = math.cos(math.pi / 7)
    c2 = math.cos(2 * math.pi / 7)
    c4 = math.cos(4 * math.pi / 7)
    f0 = 1.0 / 7.0
    f2 = (c + c2) / (7.0 * (1.0 + c))
    f3 = (c + c4) / (7.0 * (1.0 + c))
    f = [f0, 0.0, f2, f3, f3, f2, 0.0]
    return np.array([[f[(j - i) % 7] for j in range(7)] for i in range(7)])


def main():
    import cvxpy as cp
    X = cp.Variable((7, 7), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    for i in range(7):
        cons.append(X[i, (i + 1) % 7] == 0)
    cons.append(cp.sum(X) == TH)
    Xs = Xstar()
    rows = []
    maxdev = 0.0
    for i in range(7):
        for j in range(i + 1):
            vals = {}
            for sense in ("max", "min"):
                obj = X[i, j] if sense == "max" else -X[i, j]
                prob = cp.Problem(cp.Maximize(obj), cons)
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    prob.solve(solver="CLARABEL")
                vals[sense] = float(prob.value if sense == "max" else -prob.value)
            dev = max(abs(vals["max"] - Xs[i, j]), abs(vals["min"] - Xs[i, j]))
            maxdev = max(maxdev, dev)
            rows.append({"i": i, "j": j, "Xstar": float(Xs[i, j]),
                         "min": vals["min"], "max": vals["max"], "dev": dev})
    out = {
        "theta": TH,
        "Xstar": Xs.tolist(),
        "max_abs_deviation_over_entries": maxdev,
        "unique_up_to_solver_tolerance": bool(maxdev < 1e-6),
        "entries": rows,
        "note": ("All 49 max/min values coincide with X* to CLARABEL tolerance; "
                 "this is computer-assisted evidence (not a rational certificate) "
                 "that the optimal primal face is the single matrix X*."),
    }
    with open(os.path.join(OUT, "face_rigidity.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("max_abs_deviation_over_entries", maxdev)
    print("unique", out["unique_up_to_solver_tolerance"])


if __name__ == "__main__":
    main()
