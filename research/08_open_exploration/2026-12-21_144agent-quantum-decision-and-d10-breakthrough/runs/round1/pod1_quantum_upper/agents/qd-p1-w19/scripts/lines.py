#!/usr/bin/env python3
"""Fast optimizer for line configurations: vertices are nonzero lines
v_a in C^d; forbidden pairs edges E must be orthogonal."""
from __future__ import annotations
import numpy as np


def orth_loss(V, E):
    # V: (n, d) complex rows ; E: (m,2)
    if len(E) == 0:
        return 0.0
    A = V[E[:, 0]]
    B = V[E[:, 1]]
    ip = np.sum(A.conj() * B, axis=1)
    return float(np.sum(np.abs(ip) ** 2))


def grad(V, E):
    n, d = V.shape
    G = np.zeros_like(V)
    if len(E) == 0:
        return G
    a, b = E[:, 0], E[:, 1]
    ip = np.sum(V[a].conj() * V[b], axis=1)  # conj(a).b
    # d/d conj(a) of |<a,b>|^2 = b * conj(<a,b>)
    np.add.at(G, a, 2.0 * V[b] * ip.conj()[:, None])
    np.add.at(G, b, 2.0 * V[a] * ip.conj()[:, None])
    return G


def optimize_lines(V0, E, iters=3000, lr=0.25, seed=0, rng=None):
    V = V0.copy()
    lr_cur = lr
    best = orth_loss(V, E)
    bestV = V.copy()
    for it in range(iters):
        G = grad(V, E)
        # tangent projection to unit spheres: Re<v,g> part removed
        nrm = np.sum(V.conj() * G, axis=1).real[:, None]
        Gt = G - V * nrm
        V = V - lr_cur * Gt
        # normalize rows
        n = np.linalg.norm(V, axis=1, keepdims=True)
        V = V / np.maximum(n, 1e-300)
        if it % 20 == 0 or it == iters - 1:
            val = orth_loss(V, E)
            if val < best:
                best = val
                bestV = V.copy()
            if best < 1e-26:
                break
        if it % 500 == 499:
            lr_cur *= 0.6
    return best, bestV


def optimize_lines_multi(n, d, E, restarts=4, iters=3000, seed=0, lr=0.25):
    rng = np.random.default_rng(seed)
    best = (float('inf'), None)
    for r in range(restarts):
        V0 = rng.standard_normal((n, d)) + 1j * rng.standard_normal((n, d))
        val, V = optimize_lines(V0, E, iters=iters, lr=lr)
        if val < best[0]:
            best = (val, V)
        if best[0] < 1e-24:
            break
    return best


def edges_for(active, ncols=7):
    """active: list of (vertex_id, message, column). Edge if different message
    and cyclic column distance <=1."""
    E = []
    for a in range(len(active)):
        _, i, b = active[a]
        for c in range(a + 1, len(active)):
            _, j, bp = active[c]
            if i == j:
                continue
            dist = (b - bp) % ncols
            dist = min(dist, ncols - dist)
            if dist <= 1:
                E.append((a, c))
    return np.array(E, dtype=int).reshape(-1, 2)
