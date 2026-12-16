"""Dual Core-Sum search for edge-free [n, n-r]_7 codes.

For H = V^perp <= F_7^n with dim V = r:  sum_{x in H} h^{(x)n}(x) = (|H| vbar^n / 7^n)(1 + Sigma_Core(V)),
LHS >= 1 with equality iff H is edge-free.  Hence Sigma_Core(V) >= tau(n,r) := 7^r / vbar^n - 1,
with equality iff H is edge-free.  An edge-free [n, n-r]_7 code exists iff min_V Sigma_Core(V) = tau.

Calibration: [10,6] (r=4) and [12,7] (r=5) exist, so the search must hit tau there exactly.
Test: [13,8] (r=5): does any 5-dim V reach tau(13,5) ~ 0.024 ?
"""
import itertools
import math
import sys
import numpy as np

P = 7
VBAR = 1 + 1 / math.cos(math.pi / 7)
U1 = 2 * math.cos(2 * math.pi / 7) * 0  # placeholder, replaced below
# hat h_7(j)/vbar for j = 0..6 ; h_7(0)=1, h_7(+-1)=t1
T1 = 1 / (2 * math.cos(math.pi / 7))
W = np.array([(1 + 2 * T1 * math.cos(2 * math.pi * j / P)) / VBAR for j in range(P)])
W[np.abs(W) < 1e-12] = 0.0  # j = +-3 give exactly 0
LOGW = np.where(W > 0, np.log(np.where(W > 0, W, 1.0)), -np.inf)


def coef_matrix(r):
    return np.array(list(itertools.product(range(P), repeat=r)), dtype=np.int64)[1:]  # nonzero


def core_sum(G, C):
    V = (C @ G) % P                       # all nonzero codewords of V
    return float(np.exp(LOGW[V].sum(axis=1)).sum())


def tau(n, r):
    return P ** r / VBAR ** n - 1


def search(n, r, seed, iters):
    rng = np.random.default_rng(seed)
    C = coef_matrix(r)
    G = np.concatenate([np.eye(r, dtype=np.int64), rng.integers(0, P, size=(r, n - r))], axis=1)
    cur = core_sum(G, C)
    best = cur
    temp = 0.05
    for it in range(iters):
        i, j = rng.integers(0, r), rng.integers(r, n)
        old = G[i, j]
        G[i, j] = (old + rng.integers(1, P)) % P
        val = core_sum(G, C)
        if val <= cur or rng.random() < math.exp((cur - val) / max(temp, 1e-9)):
            cur = val
            best = min(best, cur)
        else:
            G[i, j] = old
        temp *= 0.9995
    return best


if __name__ == "__main__":
    cases = [(10, 4), (12, 5), (13, 5)]
    restarts = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    iters = int(sys.argv[2]) if len(sys.argv) > 2 else 6000
    for n, r in cases:
        t = tau(n, r)
        bests = [search(n, r, 1000 * n + s, iters) for s in range(restarts)]
        hit = sum(abs(b - t) < 1e-9 for b in bests)
        print(f"[{n},{n - r}]_7: tau = {t:.6f}; best Sigma_Core over {restarts} runs: "
              f"min {min(bests):.6f}, runs hitting tau: {hit}; all: {[round(b, 4) for b in bests]}")
