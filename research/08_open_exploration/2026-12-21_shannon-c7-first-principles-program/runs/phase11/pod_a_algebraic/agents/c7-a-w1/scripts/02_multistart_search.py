#!/usr/bin/env python3
"""Large multistart projected-gradient search for lower n=2 minima at rational s."""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"
THETA = 7 * math.cos(math.pi / 7) / (1 + math.cos(math.pi / 7))


def M_of(s):
    W = np.eye(7) + s * (np.roll(np.eye(7), 1, axis=1) + np.roll(np.eye(7), -1, axis=1))
    return np.kron(W, W)


def project_simplex(v):
    u = np.sort(v)[::-1]
    css = np.cumsum(u)
    rho = np.nonzero(u * np.arange(1, len(v) + 1) > (css - 1))[0][-1]
    theta = (css[rho] - 1) / (rho + 1.0)
    return np.maximum(v - theta, 0.0)


def search(s, nstarts, iters, seed):
    rng = np.random.default_rng(seed)
    M = M_of(s)
    best = []
    for t in range(nstarts):
        if t == 0:
            p = np.ones(49) / 49
        elif t % 4 == 0:
            k = int(rng.integers(2, 25))
            S = rng.choice(49, size=k, replace=False)
            p = np.zeros(49); p[S] = rng.dirichlet(np.ones(k))
        elif t % 4 == 1:
            p = np.zeros(49); p[rng.integers(49)] = 1.0
        else:
            p = rng.dirichlet(np.ones(49) * rng.uniform(0.02, 0.5))
        fp = float(p @ M @ p)
        for it in range(iters):
            g = 2 * (M @ p)
            moved = False
            for step in (1.0, 0.5, 0.25, 0.1, 0.03, 0.01, 0.003):
                q = project_simplex(p - step * g)
                fq = float(q @ M @ q)
                if fq < fp - 1e-16:
                    p, fp = q, fq; moved = True; break
            if not moved:
                break
        S = tuple(np.where(p > 1e-7)[0].tolist())
        best.append((fp, S, p[p > 1e-10].copy()))
        best.sort(key=lambda z: z[0])
        best = best[:20]
    return best


def main():
    cf = {
        0.56: (Fraction(14, 25), 0.0911629981345412),
        0.58: (Fraction(29, 50), 0.0922653877108960),
        0.60: (Fraction(3, 5), 0.09325707016762995),
    }
    out = {}
    for s, (sf, cand) in cf.items():
        b = search(s, nstarts=260, iters=300, seed=1000 + int(s * 100))
        print("s", s, "cand", cand, "best", b[0][0], "lower?", b[0][0] < cand - 1e-12, flush=True)
        out[str(s)] = {
            "s_fraction": str(sf), "candidate_m": cand,
            "best_value": b[0][0],
            "lower_than_candidate": bool(b[0][0] < cand - 1e-12),
            "top": [{"value": float(v), "support": list(S),
                     "min_p": float(p.min()), "max_p": float(p.max())}
                    for v, S, p in b[:10]],
        }
    # also a small s grid best values
    grid = {}
    for s in (Fraction(111, 200), Fraction(113, 200), Fraction(23, 40), Fraction(59, 100)):
        b = search(float(s), nstarts=60, iters=200, seed=5000 + int(float(s) * 1000))
        grid[str(float(s))] = {"frac": str(s), "best": b[0][0], "support_size": len(b[0][1])}
        print("grid", float(s), b[0][0], len(b[0][1]), flush=True)
    out["grid"] = grid
    (OUT / "02_multistart_search.json").write_text(json.dumps(out, indent=2))
    print("wrote", OUT / "02_multistart_search.json")


if __name__ == "__main__":
    main()
