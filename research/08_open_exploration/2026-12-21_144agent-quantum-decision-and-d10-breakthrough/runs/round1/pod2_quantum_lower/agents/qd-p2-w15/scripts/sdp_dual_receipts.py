#!/usr/bin/env python3
"""Re-solve selected Gram SDPs and save compact dual receipts.

Cases:
  A. prior_R2 m=12 (infeasible control, prior relaxation),
  B. restricted actual-scale m=11 r=7 with uniform-trace diagonal upper bound
     P_00 <= 1/2401 (infeasible in the scan),
  C. valid actual-scale m=11 r=7 without that bound (optimal).
The dual values are recorded as max-abs / min-eig summaries; this is not an
exact rational certificate.
"""
from __future__ import annotations

import json
import os
import sys

import numpy as np
import cvxpy as cp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib_c7sq as L  # noqa: E402
import sdp_gram_scan as S  # noqa: E402

OUT = os.path.join(os.path.dirname(HERE), "outputs")


def summarize_duals(prob):
    rows = []
    for i, c in enumerate(prob.constraints):
        dv = c.dual_value
        if dv is None:
            rows.append({"i": i, "dual": None})
            continue
        a = np.asarray(dv)
        row = {"i": i, "shape": list(a.shape),
               "max_abs": float(np.max(np.abs(a))) if a.size else 0.0,
               "l2": float(np.linalg.norm(a))}
        if a.ndim == 2 and a.shape[0] == a.shape[1] and a.shape[0] > 1:
            h = 0.5 * (a + a.conj().T)
            ev = np.linalg.eigvalsh(h)
            row["min_eig"] = float(ev[0])
            row["max_eig"] = float(ev[-1])
            row["sym_defect"] = float(np.max(np.abs(a - a.conj().T)))
        rows.append(row)
    return rows


def prior_r2_m12():
    m = 12
    P, Q, Pmat, Qmat = S.make_PQ()
    cons = S.base_constraints(m, P, Q, Pmat, Qmat)
    s_expr = sum(float(L.ORB_COUNTS[k]) * P[k] for k in range(10))
    cons.append(s_expr == 1.0)
    rec = S.solve_problem(cons, cp.Minimize(0))
    prob = rec["problem"]
    return {"case": "prior_R2_m12", "m": m, "status": rec["status"],
            "time": rec["time"], "warnings": rec.get("warnings", []),
            "duals": summarize_duals(prob)}


def actual_case(r, diag_upper):
    m = 11
    P, Q, Pmat, Qmat = S.make_PQ()
    cons = S.base_constraints(m, P, Q, Pmat, Qmat)
    Sexpr = sum(float(L.ORB_COUNTS[k]) * P[k] for k in range(10))
    cons += [Sexpr >= 1.0 / r, Sexpr <= 1.0]
    if diag_upper:
        cons.append(P[0] <= 1.0 / 2401.0)
    cons.append(P[0] >= 1.0 / (2401.0 * r))
    for k in range(10):
        cons.append(P[k] <= Sexpr / 49.0)
        cons.append(Q[k] <= Sexpr / 49.0)
    rec = S.solve_problem(cons, cp.Minimize(0))
    prob = rec["problem"]
    out = {"case": "actual_scale_m11_r%d_%s" % (r, "restricted_diag_upper" if diag_upper else "valid_no_diag_upper"),
           "m": m, "r": r, "status": rec["status"], "time": rec["time"],
           "warnings": rec.get("warnings", []),
           "duals": summarize_duals(prob)}
    if P.value is not None:
        out["S"] = float(sum(float(L.ORB_COUNTS[k]) * float(P.value[k]) for k in range(10)))
        Pm = L.mat_from_orbits(np.asarray(P.value, dtype=float))
        Qm = L.mat_from_orbits(np.asarray(Q.value, dtype=float))
        out["min_eig_P_minus_Q"] = L.min_eig(Pm - Qm)
        out["min_eig_P_plus_10Q"] = L.min_eig(Pm + 10 * Qm)
    return out


def main():
    res = []
    for fn in (prior_r2_m12, lambda: actual_case(7, True), lambda: actual_case(7, False)):
        x = fn()
        res.append(x)
        print(x["case"], x["status"], "t=%.2f" % x["time"],
              "duals:", len(x["duals"]), flush=True)
    with open(os.path.join(OUT, "sdp_dual_receipts.json"), "w") as f:
        json.dump(res, f, indent=2)
    print("written", os.path.join(OUT, "sdp_dual_receipts.json"))


if __name__ == "__main__":
    main()
