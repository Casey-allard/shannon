#!/usr/bin/env python3
"""Vectorized optimizer for C7 cross-orthogonal subspace families.

Active slots a = (message i, column b, rank r).  F is d x R with blocks
U_a (d x r_a) orthonormal columns.  Loss = sum over forbidden block pairs
(a,c) of ||U_a^* U_c||_F^2.  Blocks are (i,b) pairs with i != j and cyclic
|b-b'| <= 1.  (Basis vectors inside one block are orthonormal by Stiefel.)
"""
from __future__ import annotations
import numpy as np


class Pattern:
    def __init__(self, d, active, n=7):
        self.d = d
        self.n = n
        self.active = list(active)  # (i,b,r)
        self.ranks = [r for (_, _, r) in active]
        self.R = sum(self.ranks)
        self.slices = []
        k = 0
        for r in self.ranks:
            self.slices.append((k, k + r))
            k += r
        # forbidden block pairs
        W = np.zeros((self.R, self.R), dtype=float)
        for a in range(len(active)):
            i, b, ra = active[a]
            for c in range(a + 1, len(active)):
                j, bp, rc = active[c]
                if i == j:
                    continue
                dist = min((b - bp) % n, (bp - b) % n)
                if dist <= 1:
                    sa, ea = self.slices[a]
                    sc, ec = self.slices[c]
                    W[sa:ea, sc:ec] = 1.0
                    W[sc:ec, sa:ea] = 1.0
        self.W = W
        # message column blocks for span computation
        self.msgs = sorted(set(i for i, b, r in active))
        self.msg_cols = {}
        for i in self.msgs:
            cols = []
            for a, (ii, b, r) in enumerate(active):
                if ii == i and r > 0:
                    s, e = self.slices[a]
                    cols.extend(range(s, e))
            self.msg_cols[i] = cols

    def loss(self, F, G=None):
        if G is None:
            G = F.conj().T @ F
        return float(np.sum(self.W * (G.real ** 2 + G.imag ** 2)))

    def loss_and_grad(self, F):
        G = F.conj().T @ F
        H = self.W * G
        val = float(np.sum(self.W * (G.real ** 2 + G.imag ** 2)))
        grad = 2.0 * (F @ H)
        return val, grad


def optimize_rank1(pat, rng, iters=2500, lr=0.25, restarts=4, tol=1e-26):
    """Fast path when every block has rank 1 (columns of F are unit vectors)."""
    d, R = pat.d, pat.R
    W = pat.W
    best = (float('inf'), None)
    for rest in range(restarts):
        F = rng.standard_normal((d, R)) + 1j * rng.standard_normal((d, R))
        F = F / np.linalg.norm(F, axis=0, keepdims=True)
        lr_cur = lr
        for it in range(iters):
            G = F.conj().T @ F
            val = float(np.sum(W * (G.real ** 2 + G.imag ** 2)))
            if val < best[0]:
                best = (val, F.copy())
            if val < tol:
                break
            H = W * G
            grad = 2.0 * (F @ H)
            # tangent to unit spheres: subtract F * Re(F^* grad)
            c = np.sum(F.conj() * grad, axis=0).real
            Gt = grad - F * c
            F = F - lr_cur * Gt
            F = F / np.linalg.norm(F, axis=0, keepdims=True)
            if it % 400 == 399:
                lr_cur *= 0.6
        if best[0] < tol:
            break
    return best


def _retract(Y, slices):
    """Orthonormalize each block of columns (complex polar via QR)."""
    for s, e in slices:
        if e > s:
            Q, _ = np.linalg.qr(Y[:, s:e])
            Y[:, s:e] = Q
    return Y


def optimize(pat, rng, iters=3000, lr=0.2, restarts=4, tol=1e-26):
    d, R = pat.d, pat.R
    best = (float('inf'), None)
    for rest in range(restarts):
        F = rng.standard_normal((d, R)) + 1j * rng.standard_normal((d, R))
        F = _retract(F, pat.slices)
        lr_cur = lr
        for it in range(iters):
            val, G = pat.loss_and_grad(F)
            if val < best[0]:
                best = (val, F.copy())
            if val < tol:
                break
            # tangent projection per block: G - F (F^*G + symmetrized)/2
            # Use polar retract of F - lr G; project gradient via block Hermitian part
            Gt = np.zeros_like(G)
            for s, e in pat.slices:
                if e > s:
                    Fb = F[:, s:e]
                    Gb = G[:, s:e]
                    M = Fb.conj().T @ Gb
                    Ms = 0.5 * (M + M.conj().T)
                    Gt[:, s:e] = Gb - Fb @ Ms
            F = _retract(F - lr_cur * Gt, pat.slices)
            if it % 400 == 399:
                lr_cur *= 0.6
        if best[0] < tol:
            break
    return best


def span_ranks(pat, F, tol=1e-6):
    out = {}
    for i in pat.msgs:
        cols = pat.msg_cols[i]
        if not cols:
            out[i] = 0
            continue
        M = F[:, cols]
        sv = np.linalg.svd(M, compute_uv=False)
        out[i] = int(np.sum(sv > tol))
    return out


def run(d, active, iters=2500, restarts=3, seed=0, n=7):
    pat = Pattern(d, active, n=n)
    rng = np.random.default_rng(seed)
    if all(r == 1 for r in pat.ranks):
        val, F = optimize_rank1(pat, rng, iters=min(iters, 2000), restarts=restarts)
    else:
        val, F = optimize(pat, rng, iters=iters, restarts=restarts)
    feas = val < 1e-14
    spans = span_ranks(pat, F) if feas and F is not None else None
    return {"d": d, "active": active, "loss": val, "feasible": feas,
            "spans": spans, "sum_span": sum(spans.values()) if spans else None}
