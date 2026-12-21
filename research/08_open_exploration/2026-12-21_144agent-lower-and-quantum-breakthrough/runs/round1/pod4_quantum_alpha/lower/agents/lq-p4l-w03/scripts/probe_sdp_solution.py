#!/usr/bin/env python3
"""Probe twirled-Shor SDP solutions for m=11: print orbits, eigenvalues,
factor Y, and save the orbit matrices to json for later rounding."""
import json
import sys
import time
import os

import numpy as np
import cvxpy as cp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import explore_sdp as es

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "outputs")
os.makedirs(OUT, exist_ok=True)


def build_Y(Avals, Bvals, m):
    A = es.mat_from_orbits(Avals)
    B = es.mat_from_orbits(Bvals)
    Y = np.zeros((49 * m, 49 * m))
    for i in range(m):
        for j in range(m):
            Y[i * 49:(i + 1) * 49, j * 49:(j + 1) * 49] = A if i == j else B
    return Y, A, B


def solve_custom(m, objective_kind, verbose=False):
    A = cp.Variable((10,), name="A")
    B = cp.Variable((10,), name="B")
    Amat = sum(A[k] * cp.Constant(es.mat_from_orbits(np.eye(10)[k])) for k in range(10))
    Bmat = sum(B[k] * cp.Constant(es.mat_from_orbits(np.eye(10)[k])) for k in range(10))
    cons = [Amat - Bmat >> 0, Amat + (m - 1) * Bmat >> 0]
    for k, o in enumerate(es.ORBITS):
        if o in es.CONF_ORBITS:
            cons.append(B[k] == 0)
    trA = sum(A[k] * float((es.PAIR_ORB == k).sum()) for k in range(10))
    cons.append(trA == 1.0 / m)
    # also enforce symmetry of B automatically (orbit construction symmetric)
    if objective_kind == "feas":
        obj = cp.Minimize(0)
    elif objective_kind == "max_sumB":
        obj = cp.Maximize(cp.sum(Bmat))
    elif objective_kind == "min_sumB":
        obj = cp.Minimize(cp.sum(Bmat))
    elif objective_kind == "max_diagA":
        obj = cp.Maximize(cp.diag(Amat).sum() * 0)  # no-op placeholder
    elif objective_kind == "max_abs_off":
        obj = cp.Maximize(cp.sum(Amat))
    else:
        raise ValueError(objective_kind)
    prob = cp.Problem(obj, cons)
    t0 = time.time()
    try:
        val = prob.solve(solver=cp.CLARABEL, verbose=verbose)
    except Exception as e:
        return {"status": "EXC:" + type(e).__name__ + ":" + str(e), "time": time.time() - t0}
    out = {"relax": "twirled_shor", "m": m, "objective": objective_kind,
           "status": str(prob.status), "value": None if val is None else float(val),
           "time": time.time() - t0}
    if A.value is not None and B.value is not None:
        out["A_orbits"] = [float(x) for x in np.asarray(A.value).ravel()]
        out["B_orbits"] = [float(x) for x in np.asarray(B.value).ravel()]
    return out


if __name__ == "__main__":
    m = 11
    results = []
    for kind in ("feas", "max_sumB", "min_sumB", "max_abs_off"):
        r = solve_custom(m, kind)
        print("=" * 70)
        print(kind, r["status"], r.get("value"), "t=", round(r["time"], 2))
        if "A_orbits" in r:
            A = es.mat_from_orbits(r["A_orbits"])
            B = es.mat_from_orbits(r["B_orbits"])
            Y, _, _ = build_Y(r["A_orbits"], r["B_orbits"], m)
            ev = np.linalg.eigvalsh(Y)
            print(" A_orbits:", np.round(r["A_orbits"], 6))
            print(" B_orbits:", np.round(r["B_orbits"], 6))
            print(" Y: min eig %.3e max eig %.3e trace %.6g" % (ev[0], ev[-1], np.trace(Y)))
            print(" A: eig min %.3e max %.3e; B: eig min %.3e max %.3e" % (
                np.linalg.eigvalsh(A)[0], np.linalg.eigvalsh(A)[-1],
                np.linalg.eigvalsh(B)[0], np.linalg.eigvalsh(B)[-1]))
            # factor / ranks
            evals, evecs = np.linalg.eigh(Y)
            keep = evals > 1e-9 * max(1.0, evals[-1])
            print(" rank(Y) (>1e-9 rel):", int(keep.sum()), "eigvals tail:", np.round(evals[-8:], 4))
            r["min_eig_Y"] = float(ev[0])
            r["max_eig_Y"] = float(ev[-1])
            r["rank_Y"] = int(keep.sum())
        results.append(r)
        with open(os.path.join(OUT, "probe_sdp_solution.json"), "w") as f:
            json.dump(results, f, indent=2)
