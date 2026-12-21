#!/usr/bin/env python3
"""Phase 10 (c7-e-w3): sample random LP vertices of the n=3 u1 face.

Face P_3 = {p>=0, sum p=1, Fourier vanish on B^3\\{0}}, B={0,+-1,+-2}.
Vertices support T<=5^3=125.  Random linear objectives, collect distinct
vertices, record support, H, H2, norm^2 vs 7^{-2}=1/49 and floor 2ln7.
Outputs outputs/02_n3_vertex_sample.json.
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
FLOOR = 2.0 * math.log(7.0)
BOUND = 7.0 ** (-2.0)


def mat(s):
    M = np.zeros((7, 7))
    for i in range(7):
        M[i, i] = 1.0
        M[i, (i + 1) % 7] = s
        M[i, (i - 1) % 7] = s
    return M


W1 = mat(U1)
W = np.kron(np.kron(W1, W1), W1)
R = W - np.ones((343, 343)) / TH ** 3
ev, evec = np.linalg.eigh(R)
Bmat = evec[:, np.abs(ev) < 1e-8]
oneB = Bmat.sum(axis=0)
rng = np.random.default_rng(123)
verts = []
seen = set()
for it in range(25):
    g = rng.normal(size=343)
    res = linprog(c=-(g @ Bmat), A_ub=-Bmat, b_ub=np.zeros(343),
                  A_eq=oneB[None, :], b_eq=[1.0],
                  bounds=[(None, None)] * Bmat.shape[1], method="highs")
    if not res.success:
        continue
    p = Bmat @ res.x
    p[np.abs(p) < 1e-8] = 0.0
    key = tuple(np.round(p, 6))
    if key in seen:
        continue
    seen.add(key)
    nz = p[p > 1e-9]
    H = float(-np.sum(nz * np.log(nz)))
    norm2 = float(np.sum(nz * nz))
    verts.append(dict(it=it, support=int(len(nz)), H=H, H2=float(-math.log(norm2)),
                      norm2=norm2, max_weight=float(nz.max()), min_weight=float(nz.min()),
                      H_le_ln_support=bool(H <= math.log(len(nz)) + 1e-12)))
out = dict(kernel_dim=int(Bmat.shape[1]), n_sampled=len(verts),
           floor=FLOOR, norm_bound=BOUND,
           min_support=min(v["support"] for v in verts) if verts else None,
           min_H=min(v["H"] for v in verts) if verts else None,
           max_norm2=max(v["norm2"] for v in verts) if verts else None,
           rows=verts)
with open(OUT / "02_n3_vertex_sample.json", "w") as f:
    json.dump(out, f, indent=1)
print("sampled", len(verts), "min support", out["min_support"], "min H", out["min_H"],
      "max norm2", out["max_norm2"], "bound", BOUND, "floor", FLOOR)
for v in verts[:10]:
    print("T", v["support"], "H", round(v["H"], 6), "norm2", round(v["norm2"], 6),
          "minw", round(v["min_weight"], 5), "maxw", round(v["max_weight"], 5))
