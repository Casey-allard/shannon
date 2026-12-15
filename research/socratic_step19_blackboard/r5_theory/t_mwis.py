"""Seat T: simple iterated-greedy / perturbation local search for max-weight independent set (lower bounds only).
Dense boolean adjacency.  Returns best independent set found (always checked)."""
import numpy as np


def mwis_ils(w, A, iters=3000, seed=0, init=None):
    rng = np.random.default_rng(seed)
    n = len(w)
    w = np.asarray(w, float)
    def greedy(order, start):
        alive = np.ones(n, bool); sel = []
        for v in start:
            if alive[v]:
                sel.append(v); alive &= ~A[v]; alive[v] = False
        for v in order:
            if alive[v]:
                sel.append(v); alive &= ~A[v]; alive[v] = False
        return sel
    deg = A.sum(1) + 1
    base = np.argsort(-(w / deg))
    best = greedy(base, init or [])
    bw = w[best].sum()
    cur = list(best)
    for it in range(iters):
        # perturb: drop a random fraction of the current set, force-in a few random vertices, re-greedy
        keep = [v for v in cur if rng.random() > 0.3]
        force = list(rng.choice(n, size=3, replace=False))
        noise = w / deg * np.exp(0.3 * rng.standard_normal(n))
        cand = greedy(np.argsort(-noise), force + keep)
        cw = w[cand].sum()
        if cw >= bw - 1e-12 or rng.random() < 0.05:
            cur = cand
        if cw > bw + 1e-12:
            best, bw = cand, cw
    assert not A[np.ix_(best, best)].any()
    return best, bw
