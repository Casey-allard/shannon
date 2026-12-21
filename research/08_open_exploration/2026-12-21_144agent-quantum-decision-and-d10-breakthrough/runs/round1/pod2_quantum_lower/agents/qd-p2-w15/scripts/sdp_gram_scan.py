#!/usr/bin/env python3
"""General Aut x S_m invariant Hilbert-Schmidt Gram SDP relaxations.

Two families:
  (A) prior_R2 : the earlier dimension-free R2 relaxation normalized Tr(P)=1
                 (reproduced here as a sanity check).
  (B) actual    : actual-scale Gram relaxation with an extra 'identity vector'
                 row in the Gram matrix.  The identity vector has squared
                 Hilbert-Schmidt norm Tr(I^2)=r and inner products
                 Tr(beta_i^u)=1/49 (from Tr rho = 1).  By Schur complement this
                 is equivalent to H >= 0 together with S = 1^T P 1 = Tr(rho^2)
                 >= 1/r.  We also include dimension-dependent diagonal bounds
                 Tr((beta_i^u)^2) in [1/(2401 r), 1/2401] and beta_i^u <= rho.

The Gram (P,Q) is indexed by pairs of vertices: P_{uv}=Tr(beta_i^u beta_i^v)
(same message), Q_{uv}=Tr(beta_i^u beta_j^v) (different messages), with
S_m x Aut(C7^2) symmetry.  All constraints are necessary for an exact
r x r ensemble.  Infeasibility therefore excludes the exact ensemble at that
(small) local dimension r; feasibility is only feasibility of the relaxation.
"""
from __future__ import annotations

import json
import os
import sys
import time
import warnings

import numpy as np
import cvxpy as cp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import lib_c7sq as L  # noqa: E402

OUT = os.path.join(os.path.dirname(HERE), "outputs")


def build_mat(vals):
    return sum(vals[k] * cp.Constant(L.mat_from_orbits(np.eye(10)[k]))
               for k in range(10))


def make_PQ():
    P = cp.Variable((10,), name="P")
    Q = cp.Variable((10,), name="Q")
    return P, Q, build_mat(P), build_mat(Q)


def base_constraints(m, P, Q, Pmat, Qmat, rowsum=True, conf=True,
                     entrywise=True):
    cons = [Pmat - Qmat >> 0, Pmat + (m - 1) * Qmat >> 0]
    if conf:
        for k, o in enumerate(L.ORBITS):
            if o in L.CONF_ORBITS:
                cons.append(Q[k] == 0)
    if entrywise:
        cons += [P >= 0, Q >= 0]
    if rowsum:
        # P1 and Q1 are both constant vectors (Aut invariance); equality of all
        # row sums is equivalent to 1^T P 1 == 1^T Q 1.
        cons.append(sum(float(L.ORB_COUNTS[k]) * (P[k] - Q[k]) for k in range(10)) == 0)
    return cons


def solve_problem(cons, obj, solver=cp.CLARABEL, opts=None):
    prob = cp.Problem(obj, cons)
    t0 = time.time()
    rec = {"solver": solver, "time": None, "status": None, "value": None,
           "warnings": []}
    try:
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            val = prob.solve(solver=solver, **(opts or {}))
            rec["warnings"] = [str(x.message) for x in w]
        rec["status"] = str(prob.status)
        rec["value"] = None if val is None else float(val)
    except Exception as e:  # noqa: BLE001
        rec["status"] = "EXC:" + type(e).__name__
        rec["exc"] = str(e)
    rec["time"] = time.time() - t0
    rec["problem"] = prob
    return rec


def summarize(prob, rec, P, Q, m, mode, r=None, extra=None):
    out = {k: v for k, v in rec.items() if k != "problem"}
    out.update({"m": int(m), "mode": mode})
    if r is not None:
        out["r"] = int(r)
    if extra:
        out.update(extra)
    if P.value is not None and Q.value is not None:
        Pv = np.asarray(P.value, dtype=float).ravel()
        Qv = np.asarray(Q.value, dtype=float).ravel()
        Pm = L.mat_from_orbits(Pv)
        Qm = L.mat_from_orbits(Qv)
        out["P_orbits"] = [float(x) for x in Pv]
        out["Q_orbits"] = [float(x) for x in Qv]
        out["min_eig_P_minus_Q"] = L.min_eig(Pm - Qm)
        out["min_eig_P_plus_m1_Q"] = L.min_eig(Pm + (m - 1) * Qm)
        out["Tr_P"] = float(np.trace(Pm))
        out["S"] = float(np.sum(Pm))
        out["S_over_TrP"] = float(np.sum(Pm) / max(np.trace(Pm), 1e-300))
        out["P_00"] = float(Pv[0])
        out["min_P_orbit"] = float(np.min(Pv))
        out["min_Q_orbit"] = float(np.min(Qv))
        out["min_eig_P"] = L.min_eig(Pm)
        out["min_eig_Q_sym"] = L.min_eig(Qm)
    # dual variables (record all to detect certificate availability)
    if rec["status"] in ("optimal", "infeasible", "infeasible_inaccurate", "optimal_inaccurate"):
        try:
            constr = prob.constraints
            out["n_constraints"] = len(constr)
            out["dual_obj"] = None
            if prob.status in ("optimal", "optimal_inaccurate"):
                out["dual_value"] = None if prob.value is None else float(prob.value)
        except Exception as e:  # noqa: BLE001
            out["dual_error"] = str(e)
    return out


def prior_r2(m, objective="feas"):
    P, Q, Pmat, Qmat = make_PQ()
    cons = base_constraints(m, P, Q, Pmat, Qmat, rowsum=True, conf=True, entrywise=True)
    # The prior probe normalized 1^T P 1 = Tr(rho^2) = 1 (it called this Tr P).
    S = sum(float(L.ORB_COUNTS[k]) * P[k] for k in range(10))
    cons.append(S == 1.0)
    if objective == "feas":
        obj = cp.Minimize(0)
    elif objective == "minS":
        obj = cp.Minimize(S)
    elif objective == "maxS":
        obj = cp.Maximize(S)
    else:
        raise ValueError(objective)
    rec = solve_problem(cons, obj)
    return summarize(rec["problem"], rec, P, Q, m, "prior_R2", extra={"objective": objective})


def actual_scale(m, r, objective="feas", include_diag=True, include_le=True,
                 diag_upper=True,
                 include_beta_le_rho=True, solver=cp.CLARABEL, opts=None):
    """Actual-scale Gram relaxation with identity-vector consequence S>=1/r."""
    P, Q, Pmat, Qmat = make_PQ()
    cons = base_constraints(m, P, Q, Pmat, Qmat)
    S = sum(float(L.ORB_COUNTS[k]) * P[k] for k in range(10))
    # identity-vector / trace normalization consequences
    cons.append(S >= 1.0 / r)
    cons.append(S <= 1.0)
    if include_diag:
        if diag_upper:
            # Valid for a uniformly-trace-symmetric ensemble (Tr beta_i^u =
            # 1/49 for every i,u), NOT a consequence of averaging the Gram
            # matrix of an arbitrary ensemble; see README.md.
            cons.append(P[0] <= 1.0 / 2401.0)
        cons.append(P[0] >= 1.0 / (2401.0 * r))
    if include_le:
        # beta_i^u <= rho  =>  P_{uv}, Q_{uv} <= <rho,beta_j^v> = S/49
        for k in range(10):
            cons.append(P[k] <= S / 49.0)
            cons.append(Q[k] <= S / 49.0)
    # S = Tr rho^2 >= Tr P = sum_u Tr((beta_i^u)^2) follows from P>=0
    # (already implied by entrywise nonnegativity and row sums).
    if objective == "feas":
        obj = cp.Minimize(0)
    elif objective == "maxS":
        obj = cp.Maximize(S)
    elif objective == "minS":
        obj = cp.Minimize(S)
    else:
        raise ValueError(objective)
    rec = solve_problem(cons, obj, solver=solver, opts=opts)
    return summarize(rec["problem"], rec, P, Q, m, "actual_scale", r=r,
                     extra={"objective": objective,
                            "include_diag": include_diag,
                            "diag_upper": diag_upper,
                            "include_le": include_le})


def ratio_max(m):
    """Scale-invariant max of S/TrP under the Gram constraints (T=TrP=1)."""
    P, Q, Pmat, Qmat = make_PQ()
    cons = base_constraints(m, P, Q, Pmat, Qmat)
    # Tr P = sum_u P_uu = 49 * P_00 (only the (0,0) orbit is diagonal).
    trP = 49.0 * P[0]
    # 1^T P 1 = sum_{u,v} P_{uv} = sum_k ORB_COUNTS[k] P[k].
    S = sum(float(L.ORB_COUNTS[k]) * P[k] for k in range(10))
    cons.append(trP == 1.0)
    # also add the valid inequality P_{uv} <= S/49 (homogeneous)
    for k in range(10):
        cons.append(P[k] <= S / 49.0 + 1e-12)
        cons.append(Q[k] <= S / 49.0 + 1e-12)
    rec = solve_problem(cons, cp.Maximize(S))
    return summarize(rec["problem"], rec, P, Q, m, "ratio_max",
                     extra={"objective": "max S/TrP"})


def main():
    os.makedirs(OUT, exist_ok=True)
    results = {}

    # sanity: reproduce prior R2 feasibility at m=11/12
    prior = []
    for m in (11, 12):
        r = prior_r2(m, "feas")
        prior.append(r)
        print("prior_R2 m=%d: %s t=%.2f S=%.5f min_eig(P-Q)=%.2e min_eig(P+m-1Q)=%.2e"
              % (m, r["status"], r["time"], r.get("S", float("nan")),
                 r.get("min_eig_P_minus_Q", float("nan")),
                 r.get("min_eig_P_plus_m1_Q", float("nan"))))
    results["prior_R2"] = prior

    # scale-invariant ratio S/TrP at m=11
    rm = ratio_max(11)
    print("ratio_max m=11: %s value(S/TrP)=%.6f t=%.2f" %
          (rm["status"], rm["value"] if rm["value"] is not None else float("nan"), rm["time"]))
    results["ratio_max"] = rm

    # actual-scale feasibility scan in r
    scan = []
    for r in (1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 16, 20, 24, 28, 32, 40, 48, 49, 50, 56, 64):
        res = actual_scale(11, r, "feas")
        res.pop("problem", None)
        scan.append(res)
        print("actual m=11 r=%3d: %-22s t=%.2f S=%s P00=%s" %
              (r, res["status"], res["time"],
               ("%.5f" % res["S"]) if "S" in res else "-",
               ("%.2e" % res["P_00"]) if "P_00" in res else "-"))
        results["actual_scan"] = scan
        with open(os.path.join(OUT, "sdp_gram_scan.json"), "w") as f:
            json.dump(results, f, indent=2)

    # margin: actual-scale max S at r=7 and r=49 (feasibility value)
    for r in (7, 49):
        res = actual_scale(11, r, "maxS")
        res.pop("problem", None)
        print("actual maxS m=11 r=%d: %s value=%s" %
              (r, res["status"], res.get("value")))
        results.setdefault("actual_maxS", []).append(res)

    with open(os.path.join(OUT, "sdp_gram_scan.json"), "w") as f:
        json.dump(results, f, indent=2)
    print("written", os.path.join(OUT, "sdp_gram_scan.json"))


if __name__ == "__main__":
    main()
