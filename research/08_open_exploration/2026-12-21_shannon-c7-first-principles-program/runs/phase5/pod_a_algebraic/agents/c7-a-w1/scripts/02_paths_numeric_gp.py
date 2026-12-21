#!/usr/bin/env python3
"""Numerical G_p (upper) minimization over d=1,2 representations of P3..P6."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
TOL = 1e-9


def path_adj(k):
    A = np.zeros((k, k), dtype=bool)
    for i in range(k - 1):
        A[i, i + 1] = A[i + 1, i] = True
    return A


def positions(k):
    A = path_adj(k)
    return [(i, j) for i in range(k) for j in range(k) if A[i, j]]


def build_M(x, k, d, pos):
    n = k * d
    m = len(pos)
    z = x[:m] + 1j * x[m:]
    M = np.zeros((n, n), dtype=complex)
    for i in range(k):
        M[d*i:d*i+d, d*i:d*i+d] = np.eye(d)
    for idx, (i, j) in enumerate(pos):
        M[d*i:d*i+d, d*j:d*j+d] = z[idx] * np.eye(d)  # scalar-block ansatz
    return M


def build_M_general(x, k, d, pos):
    n = k * d
    m = len(pos)
    nv = m * d * d
    z = x[:nv] + 1j * x[nv:]
    M = np.zeros((n, n), dtype=complex)
    for i in range(k):
        M[d*i:d*i+d, d*i:d*i+d] = np.eye(d)
    for idx, (i, j) in enumerate(pos):
        B = z[idx*d*d:(idx+1)*d*d].reshape(d, d)
        M[d*i:d*i+d, d*j:d*j+d] = B
    return M


def make_obj(k, d, pos, p, general=False):
    builder = build_M_general if general else build_M

    def obj(x):
        M = builder(x, k, d, pos)
        U, s, Vh = np.linalg.svd(M, full_matrices=False)
        se = np.where(s > TOL, s, 0.0)
        f = float(np.sum(se ** p) / d)
        w = np.where(s > TOL, p * np.maximum(s, TOL) ** (p - 1), 0.0)
        G = (U * w[None, :]) @ Vh
        if general:
            m = d * d
            gx = []; gy = []
            for idx, (i, j) in enumerate(pos):
                B = G[d*i:d*i+d, d*j:d*j+d]
                gx.extend(B.real.ravel().tolist()); gy.extend(B.imag.ravel().tolist())
            return f, np.array(gx + gy)
        else:
            gx = []; gy = []
            for idx, (i, j) in enumerate(pos):
                B = G[d*i:d*i+d, d*j:d*j+d]
                tr = np.trace(B) / d
                gx.append(tr.real); gy.append(tr.imag)
            return f, np.array(gx + gy)
    return obj


def main():
    rng = np.random.default_rng(20261223)
    ps = [0.02, 0.05, 0.08, 0.1, 0.12]
    out = {}
    for k in (3, 4, 5, 6):
        out[str(k)] = {}
        pos = positions(k)
        for d in (1, 2):
            for general in ([False] if d == 1 else [False, True]):
                key = f"d{d}_{'gen' if general else 'scalar'}"
                out[str(k)][key] = {}
                m = len(pos)
                nv = (m * d * d) if general else m
                for p in ps:
                    obj = make_obj(k, d, pos, p, general=general)
                    best = None
                    starts = []
                    # random complex starts
                    for _ in range(8 if d == 1 else (6 if general else 8)):
                        x0 = 10.0 ** rng.uniform(-0.7, 0.7) * rng.standard_normal(2 * nv)
                        starts.append(x0)
                    # clique-pair partition start: edge blocks =1 on alternating edges
                    x0 = np.zeros(2 * nv)
                    for idx, (i, j) in enumerate(pos):
                        if i < j and i % 2 == 0:
                            if general:
                                # set scalar 1 on block
                                start = idx * d * d
                                for a in range(d):
                                    x0[start + a * d + a] = 1.0
                            else:
                                x0[idx] = 1.0
                    starts.append(x0)
                    for x0 in starts:
                        res = minimize(obj, x0, jac=True, method="L-BFGS-B",
                                       options={"maxiter": 500 if d == 1 else 350})
                        M = (build_M_general if general else build_M)(res.x, k, d, pos)
                        s = np.linalg.svd(M, compute_uv=False)
                        val = float(np.sum(np.where(s > TOL, s, 0.0) ** p) / d)
                        if best is None or val < best["value"]:
                            best = {"value": val, "nit": int(res.nit),
                                    "singular_values": [float(z) for z in s]}
                    out[str(k)][key][str(p)] = best
                    print("P", k, key, "p", p, "best", best["value"],
                          "clique_upper", ((k // 2) * 2 ** p + (1 if k % 2 else 0)), flush=True)
    (OUT / "02_paths_numeric_gp.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "02_paths_numeric_gp.json")


if __name__ == "__main__":
    main()
