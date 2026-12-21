#!/usr/bin/env python3
"""Phase 8 (c7-e-w3): exact n=1 u1-face check (base case of H2/H floors).

Face n=1: p_x=1/7 + a cos(6pi x/7)+b sin(6pi x/7) >=0 (zero Fourier +-3 removed).
Vertices of the 2D polygon are determined by two active constraints p_j=p_k=0.
Enumerate vertices, check nonnegativity, compute ||p||^2, H, H2, compare with
7^{-2/3}=.273276 and (2/3)ln7=1.297273, (17/16)ln theta=1.274216.
Outputs outputs/02_face_n1_exact.json.
"""
import json
import math
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
Q = 7
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
TH = 7.0 / (1.0 + 2.0 * U1)
th = 2.0 * math.pi * 3.0 / 7.0

c = np.array([math.cos(th * x) for x in range(7)])
s = np.array([math.sin(th * x) for x in range(7)])
A = np.vstack([c, s]).T
p0 = np.ones(7) / 7.0
verts = {}
for j in range(7):
    for k in range(j + 1, 7):
        M = A[[j, k], :]
        if abs(np.linalg.det(M)) < 1e-12:
            continue
        ab = np.linalg.solve(M, -p0[[j, k]])
        p = p0 + A @ ab
        if np.min(p) < -1e-9:
            continue
        p = np.maximum(p, 0)
        p /= p.sum()
        key = tuple(np.round(p, 9))
        if key in verts:
            continue
        H = float(-np.sum(p[p > 0] * np.log(p[p > 0])))
        H2 = float(-math.log(np.sum(p * p)))
        verts[key] = dict(p=[float(x) for x in p], a=float(ab[0]), b=float(ab[1]),
                         H=H, H2=H2, norm2=float(np.sum(p * p)),
                         support=int(np.sum(p > 1e-9)))
rows = sorted(verts.values(), key=lambda r: -r["norm2"])
maxnorm = rows[0]
minH = min(rows, key=lambda r: r["H"])
out = dict(constants=dict(theta=TH, ln_theta=math.log(TH), floor_2over3=2.0 / 3.0 * math.log(7.0),
                          threshold_norm2=7.0 ** (-2.0 / 3.0), R17_ln_theta=17.0 / 16.0 * math.log(TH)),
           n_vertices=len(rows), vertices=rows,
           max_norm2=maxnorm["norm2"], min_H=minH["H"],
           H2_floor_holds=bool(maxnorm["norm2"] <= 7.0 ** (-2.0 / 3.0) + 1e-12),
           H_floor_holds=bool(minH["H"] >= 2.0 / 3.0 * math.log(7.0) - 1e-12),
           H2_gap_holds=bool(minH["H2"] >= 17.0 / 16.0 * math.log(TH) - 1e-12))
with open(OUT / "02_face_n1_exact.json", "w") as f:
    json.dump(out, f, indent=1)
print("n=1 face vertices:", len(rows), "max norm2", maxnorm["norm2"], "bound", 7.0 ** (-2.0 / 3.0))
print("min H", minH["H"], "floor", 2.0 / 3.0 * math.log(7.0), "min H2 gap margin", minH["H2"] - 17.0 / 16.0 * math.log(TH))
print("max norm vertex support", maxnorm["support"], "H", maxnorm["H"], "H2", maxnorm["H2"])
