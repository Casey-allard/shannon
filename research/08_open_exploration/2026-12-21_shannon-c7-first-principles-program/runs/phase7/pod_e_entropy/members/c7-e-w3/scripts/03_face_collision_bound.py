#!/usr/bin/env python3
"""Phase 7 (c7-e-w3): numerical maximisation of ||p||^2 on the u1 face.

For n=2,3 builds R_n=W_{u1}^{ox n}-theta^{-n}J^{ox n}, its kernel basis B, and
maximises the convex function ||p||^2 over {p=Bz>=0, sum p=1} by linear-oracle
ascent (if q=argmax 2p.q has larger norm, move to q).  This is a heuristic upper
search, not a proof.  n=3 starts from H and from random feasible face points.
Outputs outputs/03_face_collision_bound.json.
"""
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)


def mat(s):
    M = np.zeros((Q, Q))
    for i in range(Q):
        M[i, i] = 1.0
        M[i, (i + 1) % Q] = s
        M[i, (i - 1) % Q] = s
    return M


def tensor_W(n, s):
    W = np.array([[1.0]])
    M = mat(s)
    for _ in range(n):
        W = np.kron(W, M)
    return W


def setup(n):
    W = tensor_W(n, U1)
    N = Q ** n
    R = W - np.ones((N, N)) / TH ** n
    ev, evec = np.linalg.eigh(R)
    B = evec[:, np.abs(ev) < 1e-8]
    return B


def maxlin(B, g):
    oneB = B.sum(axis=0)
    res = linprog(c=-(g @ B), A_ub=-B, b_ub=np.zeros(B.shape[0]),
                  A_eq=oneB[None, :], b_eq=[1.0],
                  bounds=[(None, None)] * B.shape[1], method="highs")
    return B @ res.x if res.success else None


def ascend(B, p, maxit=50):
    p = p.copy()
    for it in range(maxit):
        q = maxlin(B, 2.0 * p)
        if q is not None and q @ q > p @ p + 1e-13:
            p = q
        else:
            return p, it
    return p, maxit


out = {}
for n, nrand, seed in [(2, 20, 3), (3, 2, 5)]:
    B = setup(n)
    rng = np.random.default_rng(seed)
    results = []
    # random feasible starts: sample Bz, shift negative via kernel includes uniform? project and take positive part then back to kernel
    for t in range(nrand):
        z = rng.normal(size=B.shape[1])
        p = B @ z
        p = p - p.min() + 1e-3
        # project onto B (in case clipping broke kernel)
        p = B @ np.linalg.lstsq(B, p, rcond=None)[0]
        p = np.maximum(p, 0)
        p /= p.sum()
        p = B @ np.linalg.lstsq(B, p, rcond=None)[0]
        p = np.maximum(p, 0)
        p /= p.sum()
        p, it = ascend(B, p)
        results.append(dict(start=t, norm2=float(p @ p), iters=int(it), support=int(np.sum(p > 1e-9))))
    if n == 3:
        H = np.array([x0 * 49 + x1 * 7 + x2 for x0 in range(7) for x1 in range(7) for x2 in range(7)
                      if (x0 + 2 * x1 + 3 * x2) % 7 == 0])
        pH = np.zeros(343)
        pH[H] = 1.0 / 49.0
        pH2, itH = ascend(B, pH)
        results.append(dict(start="H", norm2=float(pH2 @ pH2), iters=int(itH), support=int(np.sum(pH2 > 1e-9))))
    out[str(n)] = dict(n=n, kernel_dim=int(B.shape[1]), bound=7.0 ** (-2.0 * n / 3.0),
                       max_found_norm2=max(r["norm2"] for r in results),
                       results=results)
    print("n=%d bound=%.10f max_found=%.10f" % (n, out[str(n)]["bound"], out[str(n)]["max_found_norm2"]))
with open(OUT / "03_face_collision_bound.json", "w") as f:
    json.dump(out, f, indent=1)
