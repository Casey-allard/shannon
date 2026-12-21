#!/usr/bin/env python3
"""Phase 2 (c7-e-w3): diagonal second-moment lower bound on n Delta.

For d_x=K_xx in [0,1] with sum d_x=1/m and sum d_x^2 = q_x/m (exact identities),
minimize sum phi(d_x), phi(t)=-t ln t, numerically (SLSQP) and compare the bound
m * min sum phi with the spectral sufficient requirement (1/8) ln(1+chi2).
This is a numerical lower estimate only (to show that diagonal moments alone do
not prove S8 at p*).
Outputs outputs/04_diagonal_moment_bound.json.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"


def min_phi(T, S, seed=0, trials=6):
    rng = np.random.default_rng(seed)
    best = 1e9
    bestx = None
    nmin = int(math.ceil(T - 1e-12))
    nmax = int(math.floor(T * T / S + 1e-9))
    for npos in range(nmin, max(nmin, nmax) + 2):
        if npos < T - 1e-12 or T * T / npos > S + 1e-8:
            continue
        for _ in range(trials):
            d0 = rng.random(npos)
            d0 *= T / d0.sum()
            d0 = np.minimum(d0, 1.0)
            cons = [{"type": "eq", "fun": lambda x: x.sum() - T},
                    {"type": "ineq", "fun": lambda x: S - np.sum(x * x) + 1e-12}]
            res = minimize(lambda x: np.sum(-x * np.log(np.maximum(x, 1e-300))), d0,
                           method="SLSQP", bounds=[(0.0, 1.0)] * npos, constraints=cons,
                           options={"maxiter": 500, "ftol": 1e-13})
            if res.success:
                val = float(np.sum(-res.x * np.log(np.maximum(res.x, 1e-300))))
                if val < best:
                    best = val
                    bestx = res.x.copy()
    return best, bestx


with open(OUT / "01_spectral_probe.json") as f:
    sp = json.load(f)
recs = {r["name"]: r for r in sp["records"]}
out = {}
for nm in ["n1_s0.600", "n2_n2_s_3over5", "n3_pstar", "n3_S62_localKKT"]:
    r = recs[nm]
    m = r["m"]
    qx = r["qx"]
    T = 1.0 / m
    S = qx / m
    val, x = min_phi(T, S)
    bound = m * val
    req = math.log(1.0 + r["chi2"]) / 8.0
    out[nm] = dict(m=m, qx=qx, T=T, S=S, m_min_phi=bound, actual_nDelta=r["nDelta"],
                   required_S8=req, passes_required=bool(bound >= req),
                   actual_passes=bool(r["nDelta"] >= req),
                   count_positive=int(np.sum(x > 1e-4)) if x is not None else None)
    print("%-16s m*minPhi=%.6f  actual nDelta=%.6f  required(1/8)ln1pchi2=%.6f  scalar>=req? %s  actual>=req? %s" % (
        nm, bound, r["nDelta"], req, bound >= req, r["nDelta"] >= req))
with open(OUT / "04_diagonal_moment_bound.json", "w") as f:
    json.dump(out, f, indent=1)
