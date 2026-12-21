#!/usr/bin/env python3
"""Construct exact-rank cyclic projection configurations with sum ranks = 3d
(equality points of the strip inequality), for d=4..8, and save matrices.

Model: 7 orthogonal projections P_b on C^d (b in Z7), P_b P_{b+1}=0 cyclic,
rank pattern r_b, sum r_b = 3d.  P_b = U_b U_b^T with U_b d x r_b Stiefel.
"""
import json, itertools, time, sys
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(exist_ok=True)


def optimize_projection(d, ranks, iters=2500, restarts=10, lr=0.12, seed=0, tol=1e-25):
    n = len(ranks)
    best = (1e9, None)
    for rr in range(restarts):
        g = np.random.default_rng(seed * 1000 + rr)
        U = []
        for r in ranks:
            if r == 0:
                U.append(np.zeros((d, 0)))
            else:
                A = g.normal(size=(d, r)); Q, _ = np.linalg.qr(A); U.append(Q[:, :r])
        m = [np.zeros_like(x) for x in U]; v = [np.zeros_like(x) for x in U]
        for it in range(iters):
            L = 0.0
            G = [np.zeros((d, U[b].shape[1])) for b in range(n)]
            for b in range(n):
                c = (b + 1) % n
                M = U[b].T @ U[c]
                L += float(np.sum(M * M))
                G[b] += U[c] @ M.T
                G[c] += U[b] @ M
            if L < best[0]:
                best = (L, [x.copy() for x in U])
            if L < tol:
                break
            for b in range(n):
                if U[b].shape[1] == 0:
                    continue
                gb = G[b]
                St = U[b].T @ gb
                gb = gb - U[b] @ (0.5 * (St + St.T))
                m[b] = 0.9 * m[b] + 0.1 * gb
                v[b] = 0.999 * v[b] + 0.001 * gb * gb
                mh = m[b] / (1 - 0.9 ** (it + 1)); vh = v[b] / (1 - 0.999 ** (it + 1))
                Un = U[b] - lr * mh / (np.sqrt(vh) + 1e-12)
                Q, _ = np.linalg.qr(Un)
                U[b] = Q[:, :U[b].shape[1]]
        if best[0] < tol:
            break
    return best


CANDIDATES = {
    4: [(1, 2, 2, 2, 1, 2, 2)],
    5: [(2, 2, 3, 2, 2, 3, 1), (2, 3, 2, 3, 2, 2, 1)],
    6: [(3, 2, 3, 2, 3, 3, 2), (2, 3, 3, 2, 3, 3, 2)],
    7: [(3, 3, 4, 3, 3, 4, 1), (3, 4, 3, 4, 3, 3, 1), (3, 3, 3, 4, 3, 3, 2)],
    8: [(4, 4, 4, 4, 4, 4, 0), (3, 4, 4, 4, 3, 4, 2), (4, 4, 3, 4, 4, 4, 1),
        (4, 3, 4, 4, 4, 3, 2)],
}


if __name__ == "__main__":
    res = []
    saved = {}
    for d in (4, 5, 6, 7, 8):
        for ranks in CANDIDATES[d]:
            t = time.time()
            L, U = optimize_projection(d, ranks, restarts=8, iters=2000, seed=d * 17 + sum(ranks))
            print(f"d={d} ranks={ranks} sum={sum(ranks)} L={L:.3e} t={time.time()-t:.1f}", flush=True)
            res.append({"d": d, "ranks": list(ranks), "sum": sum(ranks), "loss": L,
                        "seconds": time.time() - t})
            if L < 1e-16:
                P = np.stack([U[b] @ U[b].T for b in range(7)])
                saved[f"P_d{d}_{'_'.join(map(str, ranks))}"] = P
                break
        with open(OUT / "equality_points.json", "w") as f:
            json.dump(res, f, indent=2)
    np.savez(OUT / "equality_projections.npz", **saved)
