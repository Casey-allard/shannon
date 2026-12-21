#!/usr/bin/env python3
"""Independent tiny probe of PSD svec ordering for SCS 3.4 / CLARABEL PSDTriangleConeT.

Uses a 3x3 PSD matrix whose row-major and column-major upper-triangle vectors
decode to a PSD vs non-PSD matrix respectively. Writes outputs/svec_convention_probe.json.
"""
from __future__ import annotations
import json, os, sys
from pathlib import Path
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parents[1]


def colmajor_svec(M):
    d = M.shape[0]
    return np.array([M[i, j] * (1.0 if i == j else np.sqrt(2.0))
                     for j in range(d) for i in range(j + 1)], dtype=float)


def rowmajor_svec(M):
    d = M.shape[0]
    return np.array([M[i, j] * (1.0 if i == j else np.sqrt(2.0))
                     for i in range(d) for j in range(i, d)], dtype=float)


def main():
    import clarabel, scs
    M = np.array([[1.0, 0.99, 0.0], [0.99, 1.0, 0.0], [0.0, 0.0, 1.0]])
    cm, rm = colmajor_svec(M), rowmajor_svec(M)
    A = sp.csc_matrix(np.zeros((6, 1)))
    tests = {}
    for name, b in (("colmajor_of_PSD", cm), ("rowmajor_of_PSD", rm)):
        s = clarabel.DefaultSettings(); s.verbose = False
        sol = clarabel.DefaultSolver(sp.csc_matrix(np.zeros((1, 1))), np.zeros(1), A,
                                     np.ascontiguousarray(b), [clarabel.PSDTriangleConeT(3)], s).solve()
        r = scs.solve({"A": A, "b": b, "c": np.zeros(1)}, {"s": [3], "z": 0, "l": 0},
                      verbose=False, eps_abs=1e-9, eps_rel=1e-9, max_iters=20000)
        tests[name] = {"clarabel_status": str(sol.status), "scs_status": r["info"]["status"]}
    res = {
        "test_matrix": M.tolist(),
        "colmajor_svec_upper_triangle_sqrt2": cm.tolist(),
        "rowmajor_svec_upper_triangle_sqrt2": rm.tolist(),
        "versions": {"clarabel": getattr(clarabel, "__version__", "unknown"),
                     "scs": getattr(scs, "__version__", "unknown")},
        "tests": tests,
        "conclusion": "CLARABEL PSDTriangleConeT accepts column-major upper-triangle sqrt2 svec; SCS 3.4 accepts row-major upper-triangle sqrt2 svec.",
        "verified": tests["colmajor_of_PSD"]["clarabel_status"] == "Solved"
                    and tests["rowmajor_of_PSD"]["clarabel_status"] == "PrimalInfeasible"
                    and tests["rowmajor_of_PSD"]["scs_status"] == "solved",
    }
    (HERE / "outputs").mkdir(exist_ok=True)
    (HERE / "outputs" / "svec_convention_probe.json").write_text(json.dumps(res, indent=2) + "\n")
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
