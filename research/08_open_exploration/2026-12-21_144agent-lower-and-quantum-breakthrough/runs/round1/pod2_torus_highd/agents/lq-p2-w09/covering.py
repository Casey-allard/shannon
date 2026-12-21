#!/usr/bin/env python3
"""Covering radius of the mapped 367 seed in the continuous torus (scaled units).

Also probes removal/insertion opportunities. Prints min dist from best sampled
candidate to existing points; the requirement for adding a point is >= 2/7 scaled.
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "tools"))
sys.path.insert(0, str(HERE))
import pod2_exact  # noqa: E402
import torus_pack as tp  # noqa: E402

SEED = HERE.parents[4] / "seeds" / "d5_M367.txt"
R0 = 2.0 / 7.0


def min_dist_candidates(y, cand, chunk=4000):
    """For each candidate point, min cyclic L_inf distance (scaled) to y."""
    out = np.empty(cand.shape[0])
    for s in range(0, cand.shape[0], chunk):
        c = cand[s:s + chunk]
        Dm = c[:, None, :] - y[None, :, :]
        Dm -= np.round(Dm)
        out[s:s + chunk] = np.abs(Dm).max(axis=2).min(axis=1)
    return out


def main():
    P = pod2_exact.load_points_txt(str(SEED), d=5)
    y = tp.seed_to_torus(P)
    rng = np.random.default_rng(12345)
    N = 100000
    cand = rng.random((N, 5))
    md = min_dist_candidates(y, cand)
    order = np.argsort(-md)[:20]
    print(f"covering radius (sampled {N}): {md.max():.6f} scaled = {3.5*md.max():.6f} original")
    print("target R0 = 2/7 =", R0, "; requirement for insertion: scaled >= R0")
    print("top 10 candidates (scaled min dist):")
    for i in order[:10]:
        print("   %.6f  orig %.6f  point %s" % (md[i], 3.5 * md[i], np.round(cand[i], 6).tolist()))
    np.save(HERE / "cover_top_candidates.npy", cand[order[:50]])

    # refine top candidate by local ascent on soft-min distance to y
    x = cand[order[0]].copy()
    best = md[order[0]]
    # simple gradient ascent on logsumexp softmin over y
    beta = 200.0
    for it in range(200):
        Dm = x[None, :] - y
        Dm -= np.round(Dm)
        delta = np.abs(Dm)  # (M,5)
        # softmax approx of max coord (tau small)
        tau = 0.005
        z = delta / tau
        zmax = z.max(axis=1, keepdims=True)
        e = np.exp(z - zmax)
        ssum = e.sum(axis=1, keepdims=True)
        dsoft = tau * (zmax[:, 0] + np.log(ssum[:, 0]))
        w = e / ssum
        # gradient of softmin over points: weights q_m ∝ exp(-beta dsoft_m)
        q = np.exp(-beta * (dsoft - dsoft.min()))
        q /= q.sum()
        # d dsoft_m / dx = w_m * sign(Dm_m)
        g = (q[:, None] * w * np.sign(Dm)).sum(axis=0)
        lr = 0.002 / (1 + it * 0.01)
        x = (x + lr * g) % 1.0
        if it % 50 == 0:
            dd = min_dist_candidates(y, x[None, :])[0]
            if dd > best:
                best = dd
    dd = min_dist_candidates(y, x[None, :])[0]
    print(f"refined candidate min dist scaled={dd:.6f} orig={3.5*dd:.6f} point={np.round(x,6).tolist()}")
    np.save(HERE / "cover_best_point.npy", x)


if __name__ == "__main__":
    main()
