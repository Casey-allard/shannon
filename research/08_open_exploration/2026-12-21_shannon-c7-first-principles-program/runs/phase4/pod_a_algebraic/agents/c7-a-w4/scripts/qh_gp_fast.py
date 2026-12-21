#!/usr/bin/env python3
"""Phase 4 (B) fast vectorized block-circulant G_p search for Q_H.

Adds a structured clique-indicator Fourier seed (max clique of Q_H via local
search in the Cayley graph) plus random starts.  d=1,2 (and d=3 small).
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize

HELPER_DIR = "/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/research/08_open_exploration/2026-12-21_shannon-c7-first-principles-program/runs/phase2/pod_l_lower/members/c7-l-w1/scripts"
sys.path.insert(0, HELPER_DIR)
from qh_common import B_LINES, S0, verts2  # noqa: E402

OUT = sys.argv[1] if len(sys.argv) > 1 else None
THETA_Q = 5.216754752740535
B = B_LINES[0]
S0set = S0(B)
SHIFTS = sorted(S0set - {(0, 0)})
IDX = {s: i for i, s in enumerate(SHIFTS)}
CHARS = [(p, q) for p in range(7) for q in range(7)]
OM = np.exp(2j * np.pi / 7.0)
CHIT = np.array([[OM ** ((p * s[0] + q * s[1]) % 7) for s in SHIFTS]
                 for (p, q) in CHARS])
CHITC = np.conj(CHIT)
PS = [0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 0.9]


def find_clique():
    V = verts2()
    vid = {v: i for i, v in enumerate(V)}
    n = 49
    adj = [set() for _ in range(n)]
    for i, u in enumerate(V):
        for j, v in enumerate(V):
            if i == j:
                continue
            d = ((v[0] - u[0]) % 7, (v[1] - u[1]) % 7)
            if d in S0set:
                adj[i].add(j)
    best = []

    def rec(cur, cand):
        nonlocal best
        if len(cur) + len(cand) <= len(best):
            return
        if not cand:
            if len(cur) > len(best):
                best = list(cur)
            return
        # greedy color bound simple: just branch
        v = next(iter(cand))
        cand2 = cand - {v}
        # include v
        rec(cur + [v], cand2 & adj[v])
        # exclude v
        rec(cur, cand2)
    # start with 0 in clique
    rec([0], set(adj[0]))
    return [V[i] for i in best]


def build_B(x, d):
    x = np.asarray(x)
    a = x.reshape(len(SHIFTS), 2, d, d)
    return a[:, 0] + 1j * a[:, 1]


def symbols(Bs, d):
    # S[i] = I + sum_k CHIT[i,k] Bs[k]
    S = np.einsum('ik,kab->iab', CHIT, Bs)
    for a in range(d):
        S[:, a, a] += 1.0
    return S


def val(Bs, d, p, tau=1e-11):
    s = np.linalg.svd(symbols(Bs, d), compute_uv=False)
    s = np.where(s > tau, s, 0.0)
    return float(np.sum(s ** p) / d)


def obj_grad(x, d, p, tau=1e-11):
    Bs = build_B(x, d)
    S = symbols(Bs, d)
    U, s, Vh = np.linalg.svd(S)
    mask = s > tau
    val = float(np.sum(np.where(mask, s ** p, 0.0)) / d)
    w = np.zeros_like(s)
    w[mask] = p * (s[mask] ** (p - 1.0))
    G = (U * w[:, None, :]) @ Vh
    K = np.einsum('ik,iab->kab', CHITC, G) / d
    # pack into x layout (len shifts,2,d,d) -> real/imag
    g = np.empty((len(SHIFTS), 2, d, d))
    g[:, 0] = K.real
    g[:, 1] = K.imag
    return val, g.ravel()


def optimize(d, p, seeds, n_rand=5, seed=1, maxiter=500):
    rng = np.random.default_rng(seed)
    nv = len(SHIFTS) * 2 * d * d
    starts = list(seeds)
    for _ in range(n_rand):
        starts.append(rng.normal(size=nv) * rng.choice([0.02, 0.1, 0.4, 1.0]))
    best = (np.inf, None)
    for x0 in starts:
        res = minimize(lambda x: obj_grad(x, d, p), x0, jac=True, method="L-BFGS-B",
                       options=dict(maxiter=maxiter, ftol=1e-15, gtol=1e-11))
        v = val(build_B(res.x, d), d, p)
        if v < best[0]:
            best = (v, res.x.copy())
    return float(best[0])


def main():
    C = find_clique()
    print("max clique containing 0: size", len(C), C, flush=True)
    # d=1 seed: f=1 on C\{0}
    x_seed = np.zeros(len(SHIFTS) * 2)
    for s in C:
        if s != (0, 0):
            x_seed[IDX[s] * 2] = 1.0
    # d=2 seed: same scalar on I2
    x2 = np.zeros(len(SHIFTS) * 2 * 4)
    x2 = x2.reshape(len(SHIFTS), 2, 2, 2)
    for s in C:
        if s != (0, 0):
            x2[IDX[s], 0] = np.eye(2)
    x2 = x2.ravel()
    res = {}
    for p in PS:
        v1 = val(build_B(x_seed, 1), 1, p)
        v2 = val(build_B(x2, 2), 2, p)
        print(f"seed profile p={p}: d1 clique-indicator = {v1:.6f}, d2 diag = {v2:.6f}", flush=True)
        r1 = optimize(1, p, [x_seed], n_rand=6, seed=int(1000 * p))
        r2 = optimize(2, p, [x2], n_rand=4, seed=100 + int(1000 * p), maxiter=350)
        res[str(p)] = dict(seed_d1=v1, best_d1=r1, seed_d2=v2, best_d2=r2,
                           theta_Q=THETA_Q)
        print(f"p={p}: G_p d1 <= {r1:.6f} (below={r1 < THETA_Q}); "
              f"d2 <= {r2:.6f} (below={r2 < THETA_Q})", flush=True)
    if OUT:
        with open(OUT, "w") as f:
            json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
