#!/usr/bin/env python3
"""Numerical rank-r fitting matrix search for Q_H over C via alternating projections."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
from qh_common import adjacency_Q  # noqa: E402

verts, A = adjacency_Q((1, 2, 3))
ALLOW = A.copy()
np.fill_diagonal(ALLOW, True)
NONEDGE = ~ALLOW


def proj_aff(M, diag_is_identity=True):
    X = np.zeros_like(M)
    X[ALLOW] = M[ALLOW]
    if diag_is_identity:
        np.fill_diagonal(X, 1.0)
    return X


def trunc(M, r):
    U, s, Vh = np.linalg.svd(M, full_matrices=False)
    return (U[:, :r] * s[:r][None, :]) @ Vh[:r, :]


def main():
    rng = np.random.default_rng(20261221)
    out = {}
    for r in (4, 5, 6):
        good = []
        best = None
        trials = 40 if r < 6 else 160
        for t in range(trials):
            sc = 10.0 ** rng.uniform(-1.0, 1.0)
            M = sc * (rng.standard_normal((49, 49)) + 1j * rng.standard_normal((49, 49)))
            X = M.copy()
            Z = X
            beta = 0.5
            for it in range(800):
                Y = proj_aff(X)
                Z = trunc(Y, r)
                X = X + beta * (Z - Y) if t % 2 else Z
            Z = trunc(proj_aff(Z), r)
            res = float(np.linalg.norm(proj_aff(Z) - Z))
            if best is None or res < best[0]:
                best = (res, Z.copy())
            if res < 1e-7:
                good.append({"trial": t, "residual": res,
                             "diag": np.diag(Z).real.tolist()})
                print("r", r, "GOOD trial", t, "res", res, flush=True)
                break
            if t % 20 == 0:
                print("r", r, "trial", t, "res", res, flush=True)
        out[str(r)] = {"trials": trials, "n_good": len(good),
                       "best_residual": None if best is None else best[0],
                       "good": good}
        if good:
            np.save(OUT / f"qh_rank{r}_witness.npy", good[0].get("Z") if False else best[1])
        print("r", r, "best", None if best is None else best[0], "good", len(good), flush=True)
    (OUT / "03_minrank_rank_probe.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "03_minrank_rank_probe.json", flush=True)


if __name__ == "__main__":
    main()
