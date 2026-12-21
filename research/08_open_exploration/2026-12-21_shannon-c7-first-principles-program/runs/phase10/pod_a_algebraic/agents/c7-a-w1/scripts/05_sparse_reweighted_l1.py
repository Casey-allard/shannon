#!/usr/bin/env python3
"""Sparse vertex search in u1 face P_n by iterative reweighted L1.

min sum_x w_x p_x  s.t. p>=0, sum p=1, Fourier(p)(k)=0 for k in B^n\\{0}.
w calibrated by p_x (Candes-Wakin-Boyd) to find low-support face points.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT = Path(__file__).resolve().parent.parent / "outputs"
B = {0, 1, 2, 5, 6}
TH = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def face_constraints(n):
    N = 7 ** n
    coords = list(itertools.product(range(7), repeat=n))
    rows = []
    for k in itertools.product(range(7), repeat=n):
        if k == (0,) * n:
            continue
        if not all(k[i] in B for i in range(n)):
            continue
        dot = np.array([sum(k[t] * coords[x][t] for t in range(n)) for x in range(N)]) % 7
        th = 2 * math.pi * dot / 7.0
        rows.append(np.cos(th))
        rows.append(np.sin(th))
    rows.append(np.ones(N))
    A = np.array(rows, dtype=float)
    b = np.zeros(len(rows)); b[-1] = 1.0
    # remove numerically dependent rows via QR of A^T? Use SVD economy
    U, s, Vh = np.linalg.svd(A, full_matrices=False)
    keep = s > 1e-9 * s[0]
    # project b onto kept left singular vectors
    c = U[:, keep].T @ b
    Ak = (U[:, keep].T @ A)
    return A, b, Ak, c


def reweighted_l1(n, iters=40, eps=1e-4, alpha=1.0):
    N = 7 ** n
    A, b, Ak, c = face_constraints(n)
    p = np.ones(N) / N
    hist = []
    for it in range(iters):
        w = (p + eps * p.max()) ** (-alpha)
        w = w / np.median(w)
        res = linprog(c=w, A_eq=A, b_eq=b, bounds=[(0, None)] * N, method="highs")
        if not res.success:
            print("LP fail", n, it, res.message, flush=True)
            break
        p = np.maximum(res.x, 0.0)
        p /= p.sum()
        nz = p[p > 1e-9]
        H = float(-np.sum(nz * np.log(nz)))
        norm2 = float(np.sum(nz * nz))
        hist.append({"it": it, "support": int(len(nz)), "H": H, "norm2": norm2,
                     "min_pos": float(nz.min()) if len(nz) else 0.0,
                     "max_pos": float(nz.max()) if len(nz) else 0.0})
        if it % 2 == 0 or it == iters - 1:
            print("n", n, "it", it, "support", len(nz), "H", H, "norm2", norm2,
                  "floorH", n * (2 / 3) * math.log(7), flush=True)
    return p, hist


def main():
    out = {}
    for n in (2, 3):
        p, hist = reweighted_l1(n)
        nz = p[p > 1e-8]
        out[str(n)] = {
            "final_support": int(len(nz)),
            "final_H": float(-np.sum(nz * np.log(nz))),
            "final_norm2": float(np.sum(nz * nz)),
            "floor_H": float(n * (2 / 3) * math.log(7)),
            "floor_norm2": float(7 ** (-2 * n / 3)),
            "target17H": float(n * (17 / 16) * math.log(TH)),
            "history": hist,
            "p": p.tolist(),
        }
        print("FINAL n", n, {k: out[str(n)][k] for k in
              ("final_support", "final_H", "final_norm2", "floor_H", "floor_norm2", "target17H")}, flush=True)
    (OUT / "05_sparse_reweighted_l1.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "05_sparse_reweighted_l1.json")


if __name__ == "__main__":
    main()
