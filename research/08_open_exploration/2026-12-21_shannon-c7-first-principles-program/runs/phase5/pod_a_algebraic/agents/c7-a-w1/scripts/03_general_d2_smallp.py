#!/usr/bin/env python3
"""Multistart L-BFGS over general complex d=2 representations of C7.

Parameterises the 56 allowed off-diagonal complex entries (14 directed edge
blocks x 4), fixes diagonal blocks I2 and nonedge blocks zero.  Minimises
(1/2) sum_i sigma_i(M)^p with analytic SVD gradient; singular values below
1e-9 are treated as exact zeros (important for p<1).

Usage:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/04_general_lbfgs.py [p1,p2,...] [starts]
Writes ../outputs/04_general_lbfgs.json
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
P_LIST = [float(x) for x in (sys.argv[1].split(",") if len(sys.argv) > 1 else "0.02,0.05,0.1,0.2,0.5".split(","))]
NSTARTS = int(sys.argv[2]) if len(sys.argv) > 2 else 30
TOL = 1e-9


def edge_positions():
    pos = []
    for i in range(7):
        for a in range(2):
            for j in range(7):
                d = min(abs(i - j), 7 - abs(i - j))
                if d == 1:
                    for b in range(2):
                        pos.append((2*i + a, 2*j + b))
    return pos


POS = edge_positions()
NP = len(POS)  # 56 complex entries -> 112 real


def build_M(x):
    z = x[:NP] + 1j * x[NP:]
    M = np.zeros((14, 14), dtype=complex)
    for i in range(7):
        M[2*i, 2*i] = 1.0
        M[2*i+1, 2*i+1] = 1.0
    for k, (i, j) in enumerate(POS):
        M[i, j] += z[k]
    return M


def unpack_M(M):
    return np.array([M[i, j].real for i, j in POS] + [M[i, j].imag for i, j in POS], dtype=float)


def sv_score(s, p):
    se = np.where(s > TOL, s, 0.0)
    return float(np.sum(se ** p) / 2.0)


def make_obj(p):
    def obj(x):
        M = build_M(x)
        U, s, Vh = np.linalg.svd(M, full_matrices=False)
        se = np.where(s > TOL, s, 0.0)
        f = float(np.sum(se ** p) / 2.0)
        w = np.where(s > TOL, p * np.maximum(s, TOL) ** (p - 1.0), 0.0)
        G = (U * w[None, :]) @ Vh  # gradient wrt M (complex)
        # real gradients wrt Re and Im parts of edge entries
        gx = np.array([G[i, j].real for i, j in POS])
        gy = np.array([G[i, j].imag for i, j in POS])
        return f, np.concatenate([gx, gy])
    return obj


def n7_matrix():
    N = np.zeros((14, 14), dtype=complex)
    for i in range(7):
        N[2*i, 2*i] = 1
        N[2*i+1, 2*i+1] = 1
        u, v = 2*i, 2*((i+1) % 7) + 1
        N[u, v] = 1
        N[v, u] = 1
    return N


def main():
    t0 = time.time()
    rng = np.random.default_rng(424242)
    N7 = n7_matrix()
    out = {"tol": TOL, "p_list": P_LIST, "nstarts": NSTARTS, "results": {}}
    for p in P_LIST:
        obj = make_obj(p)
        best = None
        vals = []
        # fixed starts + random starts
        starts = []
        starts.append(("N7", unpack_M(N7)))
        # N7 perturbed
        for sc in (0.05, 0.2, 0.5):
            M = N7 + sc * (rng.standard_normal((14, 14)) + 1j * rng.standard_normal((14, 14))) / math.sqrt(14)
            M = M.copy()
            for i in range(7):
                M[2*i:2*i+2, 2*i:2*i+2] = np.eye(2)
            # zero nonedges
            mask = np.zeros((14, 14), dtype=bool)
            for k, (i, j) in enumerate(POS):
                mask[i, j] = True
            M[~mask] = 0.0
            for i in range(7):
                M[2*i:2*i+2, 2*i:2*i+2] = np.eye(2)
            starts.append((f"N7_pert{sc}", unpack_M(M)))
        while len(starts) < NSTARTS:
            sc = 10.0 ** rng.uniform(-1.2, 1.2)
            M = sc * (rng.standard_normal((14, 14)) + 1j * rng.standard_normal((14, 14)))
            x = unpack_M(M)
            # make sparse sometimes
            if rng.random() < 0.4:
                x = x * (rng.random(2 * NP) < 0.35)
            starts.append((f"rand{len(starts)}", x))
        for name, x0 in starts:
            res = minimize(obj, x0, jac=True, method="L-BFGS-B",
                           options={"maxiter": 350, "maxcor": 20,
                                    "ftol": 1e-16, "gtol": 1e-12, "maxls": 30})
            M = build_M(res.x)
            s = np.linalg.svd(M, compute_uv=False)
            val = sv_score(s, p)
            vals.append(val)
            if best is None or val < best["value"]:
                best = {"value": val, "name": name, "nit": int(res.nit),
                        "singular_values": [float(z) for z in s],
                        "matrix_real": M.real.tolist(), "matrix_imag": M.imag.tolist()}
            print("p", p, "start", name, "val", val, "best", best["value"], flush=True)
        out["results"][str(p)] = {
            "best": best,
            "best_value": best["value"],
            "min_over_values": float(min(vals)),
            "median": float(np.median(vals)),
            "all_values": [float(v) for v in vals],
        }
        if best["value"] < 3.45:
            np.save(OUT / f"general_best_p{p}.npy", build_M(unpack_M(best)) if False else
                    np.array(best["matrix_real"]) + 1j * np.array(best["matrix_imag"]))
    out["runtime_sec"] = time.time() - t0
    (OUT / "04_general_lbfgs.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "04_general_lbfgs.json", flush=True)


if __name__ == "__main__":
    main()
