#!/usr/bin/env python3
"""Test nontrivial feasibility of the HS-Gram relaxation with Tr(P)=1.

R2 variables (Aut-invariant real symmetric 49x49): P (same-message HS Gram),
Q (different-message HS Gram).  Cone constraints are homogeneous so the zero
point is always feasible; normalizing Tr(P)=1 makes the question meaningful.
"""
import json
import os
import sys
import time

import numpy as np
import cvxpy as cp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import explore_sdp as es

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "outputs")


def hsgram_norm(m, obj_kind="feas"):
    P = cp.Variable((10,), name="P")
    Q = cp.Variable((10,), name="Q")
    Amat = sum(P[k] * cp.Constant(es.mat_from_orbits(np.eye(10)[k])) for k in range(10))
    Bmat = sum(Q[k] * cp.Constant(es.mat_from_orbits(np.eye(10)[k])) for k in range(10))
    cons = [Amat - Bmat >> 0, Amat + (m - 1) * Bmat >> 0]
    for k, o in enumerate(es.ORBITS):
        if o in es.CONF_ORBITS:
            cons.append(Q[k] == 0)
    cons += [P >= 0, Q >= 0]
    r = np.ones(49)
    cons.append(((Amat - Bmat) @ r) == 0)
    trP = sum(P[k] * float((es.PAIR_ORB == k).sum()) for k in range(10))
    cons.append(trP == 1.0)
    if obj_kind == "feas":
        obj = cp.Minimize(0)
    elif obj_kind == "minQ":
        obj = cp.Minimize(cp.sum(Q))
    elif obj_kind == "maxQ":
        obj = cp.Maximize(cp.sum(Q))
    elif obj_kind == "minP":
        obj = cp.Minimize(cp.sum(Amat))
    else:
        raise ValueError(obj_kind)
    prob = cp.Problem(obj, cons)
    t0 = time.time()
    try:
        val = prob.solve(solver=cp.CLARABEL)
        st = str(prob.status)
        val = None if val is None else float(val)
    except Exception as e:
        return {"m": m, "obj": obj_kind, "status": "EXC:" + type(e).__name__ + ":" + str(e),
                "time": time.time() - t0}
    out = {"m": m, "obj": obj_kind, "status": st, "value": val, "time": time.time() - t0}
    if P.value is not None and Q.value is not None:
        out["P_orbits"] = [float(x) for x in np.asarray(P.value).ravel()]
        out["Q_orbits"] = [float(x) for x in np.asarray(Q.value).ravel()]
        Pm = es.mat_from_orbits(out["P_orbits"])
        Qm = es.mat_from_orbits(out["Q_orbits"])
        out["min_eig_P_minus_Q"] = float(np.linalg.eigvalsh(Pm - Qm)[0])
        out["min_eig_P_plus_m1_Q"] = float(np.linalg.eigvalsh(Pm + (m - 1) * Qm)[0])
    return out


if __name__ == "__main__":
    res = []
    for m in (9, 10, 11, 12):
        r = hsgram_norm(m, "feas")
        print("m=%d feas: %s t=%.2f" % (m, r["status"], r["time"]))
        if "P_orbits" in r:
            print("   P", np.round(r["P_orbits"], 5))
            print("   Q", np.round(r["Q_orbits"], 5))
            print("   eig P-Q %.2e, P+(m-1)Q %.2e" % (r["min_eig_P_minus_Q"], r["min_eig_P_plus_m1_Q"]))
        res.append(r)
        with open(os.path.join(OUT, "probe_hsgram_norm.json"), "w") as f:
            json.dump(res, f, indent=2)
