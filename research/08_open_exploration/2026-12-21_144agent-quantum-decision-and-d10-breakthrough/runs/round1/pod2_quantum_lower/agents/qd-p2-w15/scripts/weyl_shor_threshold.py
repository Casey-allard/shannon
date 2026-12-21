#!/usr/bin/env python3
"""Reuse the saved Weyl-covariant d=7 reduced weights to:
  (i) scan m=2..12 feasibility of the same gauge+S_m reduced level-1 Shor LP;
  (ii) compute the minimal uniform violation t* (LP margin) at m=11, and
       solve with SCS as an independent solver backup.
All constraints are the same as in weyl_shor_sdp.py.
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
OUT = os.path.join(os.path.dirname(HERE), "outputs")
NEIGH0 = [(a % 7, b % 7) for a in (-1, 0, 1) for b in (-1, 0, 1)]
Delta_list = [(a, b) for a in range(7) for b in range(7)]
didx = {d: k for k, d in enumerate(Delta_list)}


def build(w, m):
    n_irr = w.shape[0]
    m0sq = 1.0 / 16807.0
    mu = cp.Variable(n_irr, name="mu")
    nu = cp.Variable(n_irr, name="nu")
    cons = [mu[0] == m0sq, nu[0] == m0sq]
    for k in range(49):
        q = sum(w[r, k] * nu[r] for r in range(n_irr))
        p = sum(w[r, k] * mu[r] for r in range(n_irr))
        cons += [q >= 0, q <= 1.0 / 343.0, p >= 0, p <= 1.0 / 343.0]
    for d in NEIGH0:
        k = didx[d]
        cons.append(sum(w[r, k] * nu[r] for r in range(n_irr)) == 0)
    p0 = sum(w[r, didx[(0, 0)]] * mu[r] for r in range(n_irr))
    cons += [p0 >= 1.0 / 16807.0, p0 <= 1.0 / 2401.0]
    for r in range(1, n_irr):
        cons += [mu[r] - nu[r] >= 0, mu[r] + (m - 1) * nu[r] >= 0]
    return mu, nu, cons


def solve(cons, obj, solver):
    prob = cp.Problem(obj, cons)
    t0 = time.time()
    try:
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            v = prob.solve(solver=solver)
            ws = [str(x.message) for x in wl]
        return {"status": str(prob.status), "value": None if v is None else float(v),
                "time": time.time() - t0, "warnings": ws, "prob": prob}
    except Exception as e:  # noqa: BLE001
        return {"status": "EXC:" + type(e).__name__, "value": None,
                "time": time.time() - t0, "exc": str(e)}


def main():
    with open(os.path.join(OUT, "weyl_shor_sdp.json")) as f:
        d = json.load(f)
    w = np.array(d["weights_w_rho_Delta"])
    res = {"threshold_scan": [], "margin_m11": None, "scs_backup": None}
    for m in range(2, 13):
        mu, nu, cons = build(w, m)
        r = solve(cons, cp.Minimize(0), cp.CLARABEL)
        row = {"m": m, "solver": "CLARABEL", "status": r["status"],
               "time": r["time"], "warnings": r.get("warnings", [])}
        if mu.value is not None:
            muv = np.asarray(mu.value).ravel()
            nuv = np.asarray(nu.value).ravel()
            row["min_mu_minus_nu"] = float(np.min(muv[1:] - nuv[1:]))
            row["min_mu_plus_m1nu"] = float(np.min(muv[1:] + (m - 1) * nuv[1:]))
        res["threshold_scan"].append(row)
        print("m=%2d %-22s t=%.2f %s" % (m, row["status"], row["time"], row.get("warnings", "")),
              flush=True)
        with open(os.path.join(OUT, "weyl_shor_threshold.json"), "w") as f:
            json.dump(res, f, indent=2)

    # minimal uniform violation t* at m=11: every constraint relaxed by t >= 0
    n_irr = w.shape[0]
    m = 11
    mu = cp.Variable(n_irr, name="mu")
    nu = cp.Variable(n_irr, name="nu")
    t = cp.Variable(name="t")
    m0sq = 1.0 / 16807.0
    cons = [t >= 0]
    # equalities fixed with +/- t
    cons += [mu[0] - m0sq <= t, m0sq - mu[0] <= t,
             nu[0] - m0sq <= t, m0sq - nu[0] <= t]
    for k in range(49):
        q = sum(w[r, k] * nu[r] for r in range(n_irr))
        p = sum(w[r, k] * mu[r] for r in range(n_irr))
        cons += [q >= -t, q <= 1.0 / 343.0 + t, p >= -t, p <= 1.0 / 343.0 + t]
    for dlt in NEIGH0:
        k = didx[dlt]
        z = sum(w[r, k] * nu[r] for r in range(n_irr))
        cons += [z <= t, z >= -t]
    p0 = sum(w[r, didx[(0, 0)]] * mu[r] for r in range(n_irr))
    cons += [p0 >= 1.0 / 16807.0 - t, p0 <= 1.0 / 2401.0 + t]
    for r in range(1, n_irr):
        cons += [mu[r] - nu[r] >= -t, mu[r] + 10 * nu[r] >= -t]
    prob = cp.Problem(cp.Minimize(t), cons)
    t0 = time.time()
    try:
        with warnings.catch_warnings(record=True) as wl:
            warnings.simplefilter("always")
            v = prob.solve(solver=cp.CLARABEL)
            ws = [str(x.message) for x in wl]
        res["margin_m11"] = {"solver": "CLARABEL", "status": str(prob.status),
                             "t_star": None if v is None else float(v),
                             "time": time.time() - t0, "warnings": ws}
    except Exception as e:  # noqa: BLE001
        res["margin_m11"] = {"status": "EXC:" + type(e).__name__, "exc": str(e),
                             "time": time.time() - t0}
    print("margin m=11:", res["margin_m11"], flush=True)

    # SCS backup on the plain feasibility problem at m=11
    mu2, nu2, cons2 = build(w, 11)
    r2 = solve(cons2, cp.Minimize(0), cp.SCS)
    scs = {"solver": "SCS", "status": r2["status"], "value": r2["value"],
           "time": r2["time"], "warnings": r2.get("warnings", [])}
    if mu2.value is not None:
        muv = np.asarray(mu2.value).ravel()
        nuv = np.asarray(nu2.value).ravel()
        zs = [float(sum(w[r, didx[dlt]] * nuv[r] for r in range(n_irr))) for dlt in NEIGH0]
        scs["max_abs_zero_eq"] = float(np.max(np.abs(zs)))
        scs["min_mu_minus_nu"] = float(np.min(muv[1:] - nuv[1:]))
        scs["min_mu_plus_10nu"] = float(np.min(muv[1:] + 10 * nuv[1:]))
        scs["max_abs_fixed_error"] = float(max(abs(muv[0] - m0sq), abs(nuv[0] - m0sq)))
    res["scs_backup"] = scs
    print("SCS backup:", {k: v for k, v in scs.items() if k != "warnings"}, flush=True)
    with open(os.path.join(OUT, "weyl_shor_threshold.json"), "w") as f:
        json.dump(res, f, indent=2)
    print("written", os.path.join(OUT, "weyl_shor_threshold.json"))


if __name__ == "__main__":
    main()
