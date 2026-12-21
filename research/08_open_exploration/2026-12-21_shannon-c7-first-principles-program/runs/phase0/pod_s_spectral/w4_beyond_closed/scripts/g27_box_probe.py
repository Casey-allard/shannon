#!/usr/bin/env python3
"""Quick numerical probe: can G27 = Haemers srg(27,10,1,5) have PSD sign-rank <= 6 (Phi_Box<=7)?"""
import json, math, pathlib, numpy as np
from scipy.optimize import minimize

def haemers_srg27():
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)]
    for i in range(6):
        for j in range(i + 1, 6):
            verts.append(("c", (i, j)))
    A = np.zeros((27, 27), dtype=int)
    for x, (t1, v1) in enumerate(verts):
        for y in range(x + 1, 27):
            t2, v2 = verts[y]
            adj = False
            if t1 == "a" and t2 == "b": adj = (v1 != v2)
            elif t1 in ("a", "b") and t2 == "c": adj = (v1 in v2)
            elif t1 == "c" and t2 == "c": adj = len(set(v1).intersection(v2)) == 0
            if adj: A[x, y] = A[y, x] = 1
    return A

A = haemers_srg27(); n = 27
NE = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
NE = np.array(NE)
i_idx, j_idx = NE[:, 0], NE[:, 1]
rng = np.random.default_rng(4242)

def obj_grad(flat, dim, beta):
    X = flat.reshape(n, dim)
    norms = np.linalg.norm(X, axis=1, keepdims=True)
    norms = np.maximum(norms, 1e-9)
    Y = X / norms
    phi = np.sum(Y[i_idx] * Y[j_idx], axis=1)
    z = beta * phi
    zmax = z.max()
    w = np.exp(z - zmax); w /= w.sum()
    loss = (zmax + math.log(np.sum(np.exp(z - zmax)))) / beta
    # grad wrt Y
    gY = np.zeros_like(Y)
    wp = w / beta  # loss = (1/beta) logsumexp(beta phi)
    np.add.at(gY, i_idx, wp[:, None] * Y[j_idx])
    np.add.at(gY, j_idx, wp[:, None] * Y[i_idx])
    # chain through normalization: d y = (I - yy^T) dx / norm
    proj = gY - Y * np.sum(gY * Y, axis=1, keepdims=True)
    gX = proj / norms
    return float(loss), gX.reshape(-1)

out = {}
for dim, nstarts in ((6, 12), (7, 8), (8, 5)):
    best = float("inf"); bestmax = None
    for s in range(nstarts):
        X0 = rng.standard_normal((n, dim))
        for beta in (20.0, 80.0, 300.0):
            res = minimize(lambda x: obj_grad(x, dim, beta), X0.reshape(-1),
                           jac=True, method="L-BFGS-B", options={"maxiter": 400})
            X0 = res.x.reshape(n, dim)
        Y = X0 / np.maximum(np.linalg.norm(X0, axis=1, keepdims=True), 1e-9)
        mx = float(np.max(np.sum(Y[i_idx] * Y[j_idx], axis=1)))
        if mx < best:
            best = mx
    out[str(dim)] = {"best_max_nonedge_inner_product": best, "phi_box_if_strict": dim + 1, "strict_negative": bool(best < 0)}
    print(dim, best)
pathlib.Path(__file__).resolve().parent.parent.joinpath("outputs", "g27_box_probe.json").write_text(json.dumps(out, indent=2))
