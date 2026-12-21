#!/usr/bin/env python3
"""Optimize P_k(M)=prod_{i<=k} sigma_i(M), k=ceil(7d/2), over d-representations
of C7, starting with d=2 (112 real parameters).  k=7 for d=2.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
D = int(sys.argv[1]) if len(sys.argv) > 1 else 2
K = (7 * D + 1) // 2
N = 7 * D
TOL = 1e-10


def edge_blocks():
    pos = []
    for i in range(7):
        for j in (i - 1, i + 1):
            j %= 7
            pos.append((i, j))
    return pos


POS = edge_blocks()


def unpack(x, d):
    m = len(POS)
    nv = m * d * d
    z = x[:nv] + 1j * x[nv:]
    M = np.zeros((7 * d, 7 * d), dtype=complex)
    for i in range(7):
        M[d*i:d*i+d, d*i:d*i+d] = np.eye(d)
    for idx, (i, j) in enumerate(POS):
        B = z[idx*d*d:(idx+1)*d*d].reshape(d, d)
        M[d*i:d*i+d, d*j:d*j+d] = B
    return M


def pack(M, d):
    gx = []; gy = []
    for i, j in POS:
        B = M[d*i:d*i+d, d*j:d*j+d]
        gx.extend(B.real.ravel().tolist()); gy.extend(B.imag.ravel().tolist())
    return np.array(gx + gy)


def n7_d2():
    M = np.zeros((14, 14), dtype=complex)
    for i in range(7):
        M[2*i, 2*i] = M[2*i+1, 2*i+1] = 1
        u, v = 2*i, 2*((i+1) % 7) + 1
        M[u, v] = M[v, u] = 1
    return M


def score(M, d, k):
    s = np.linalg.svd(M, compute_uv=False)
    top = np.sort(s)[::-1][:k]
    if np.any(top <= 1e-14):
        return -1e300, 0.0, s
    lp = float(np.sum(np.log(top)))
    return lp, float(np.exp(lp)), s


def make_obj(d, k):
    def obj(x):
        M = unpack(x, d)
        U, s, Vh = np.linalg.svd(M, full_matrices=False)
        idx = np.argsort(s)[::-1][:k]
        slow = np.maximum(s[idx], 1e-15)
        lp = float(np.sum(np.log(slow)))
        w = np.zeros_like(s)
        w[idx] = 1.0 / slow
        G = (U * w[None, :]) @ Vh
        gx = []; gy = []
        for i, j in POS:
            B = G[d*i:d*i+d, d*j:d*j+d]
            gx.extend(B.real.ravel().tolist()); gy.extend(B.imag.ravel().tolist())
        return -lp, np.array(gx + gy)
    return obj


def main():
    rng = np.random.default_rng(20261224)
    d = D; k = K
    obj = make_obj(d, k)
    starts = []
    # identity
    starts.append(("identity", np.zeros(112 if d == 2 else 2 * len(POS) * d * d)))
    if d == 2:
        M7 = n7_d2()
        x7 = pack(M7, 2)
        starts.append(("N7", x7))
        for sc in (0.02, 0.1, 0.3, 1.0):
            for r in range(4):
                M = np.eye(14, dtype=complex)
                for i, j in POS:
                    B = sc * (rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))) / 2
                    M[2*i:2*i+2, 2*j:2*j+2] = B
                starts.append((f"id_pert_{sc}_{r}", pack(M, 2)))
        for r in range(12):
            sc = 10.0 ** rng.uniform(-1.2, 1.2)
            M = np.zeros((14, 14), dtype=complex)
            for i, j in POS:
                M[2*i:2*i+2, 2*j:2*j+2] = sc * (rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2))) / 2
            starts.append((f"rand_{r}", pack(M, 2)))
    else:
        # simple d-representation starts: edge block t*I (scalar I_d)
        for t in (0.1, 0.5, 1.0, -0.5, -1.0):
            M = np.zeros((7 * d, 7 * d), dtype=complex)
            for i in range(7):
                M[d*i:d*i+d, d*i:d*i+d] = np.eye(d)
            for i, j in POS:
                M[d*i:d*i+d, d*j:d*j+d] = t * np.eye(d)
            starts.append((f"tI_{t}", pack(M, d)))
        # N7 padded to d=4 (N7 otimes I2)
        if d % 2 == 0:
            M0 = n7_d2(); Mp = np.kron(M0, np.eye(d // 2)) if d // 2 > 0 else M0
            starts.append((f"N7_pad", pack(Mp, d)))
        for r in range(6):
            M = np.zeros((7*d, 7*d), dtype=complex)
            for i in range(7):
                M[d*i:d*i+d, d*i:d*i+d] = np.eye(d)
            sc = 10.0 ** rng.uniform(-1.0, 1.0)
            for i, j in POS:
                M[d*i:d*i+d, d*j:d*j+d] = sc * (rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))) / d
            starts.append((f"rand_{r}", pack(M, d)))
    best = None
    results = []
    for name, x0 in starts:
        res = minimize(obj, x0, jac=True, method="L-BFGS-B",
                       options={"maxiter": 600 if d == 2 else 300,
                                "ftol": 1e-16, "gtol": 1e-12, "maxcor": 25, "maxls": 40})
        M = unpack(res.x, d)
        lp, P, sv = score(M, d, k)
        rec = {"name": name, "logP": lp, "P": P, "nit": int(res.nit),
               "success": bool(res.success),
               "top_singular": [float(z) for z in np.sort(sv)[::-1][:min(14, len(sv))]],
               "min_singular": float(sv.min())}
        results.append(rec)
        print("d", d, "start", name, "P", P, "logP", lp, flush=True)
        if best is None or P < best[0]:
            best = (P, lp, name, M.copy(), sv, res.x)
    out = {"d": d, "k": k, "n_params_real": 2 * len(POS) * d * d,
           "best": {"P": best[0], "logP": best[1], "name": best[2],
                    "singular_values": [float(z) for z in best[4]]},
           "counterexample_P_lt_1": bool(best[0] < 1.0),
           "results": results}
    if best[0] < 1.0:
        np.save(OUT / f"d{d}_P_lt1_M.npy", best[3])
        # evaluate G_p at small p
        sv = best[4]
        gp = {}
        for p in (0.005, 0.02, 0.05, 0.1, 0.12):
            gp[str(p)] = float(np.sum(np.where(sv > 1e-12, sv, 0.0) ** p) / d)
        out["G_p_upper"] = gp
        print("COUNTEREXAMPLE P<1", best[0], "G_p", gp, flush=True)
    (OUT / f"01_product_d{d}.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / f"01_product_d{d}.json", "best P", best[0], flush=True)


if __name__ == "__main__":
    main()
