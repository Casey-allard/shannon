#!/usr/bin/env python3
"""Numerical feasibility search for C7-cyclic cross-orthogonal subspace families.

Subspaces R_i^b <= C^d with orthogonality R_i^b perp R_j^{b'} whenever
i != j and |b-b'|_cyc <= 1.  Given a rank pattern r[i,b], minimize
  L = sum_{forbidden (a,b)} ||F_a^* F_b||_F^2
over orthonormal frames F_a (d x r_a), by Adam on products of complex
Stiefel manifolds.  L~0 => feasible (numerical); span dimensions then give
sum_i dim(sum_b R_i^b).
"""
from __future__ import annotations
import json, sys, math
import numpy as np


def project_stiefel(Y):
    # orthonormalize columns (complex)
    Q, R = np.linalg.qr(Y)
    return Q


def forbidden_pairs(active, n):
    pairs = []
    for a, (i, b, _) in enumerate(active):
        for c in range(a + 1, len(active)):
            j, bp, _ = active[c]
            if i == j:
                continue
            dist = min((b - bp) % n, (bp - b) % n)
            if dist <= 1:
                pairs.append((a, c))
    return pairs


class Problem:
    def __init__(self, d, active, n=7):
        self.d = d
        self.n = n
        self.active = active  # list (i,b,r)
        self.ranks = [r for (_, _, r) in active]
        self.pairs = forbidden_pairs(active, n)

    def loss(self, frames):
        val = 0.0
        for a, b in self.pairs:
            M = frames[a].conj().T @ frames[b]
            val += float(np.real(np.sum(M * M.conj())))
        return val

    def loss_and_grad(self, frames):
        val = 0.0
        grad = [np.zeros((self.d, r), complex) if r > 0 else np.zeros((self.d, 0), complex)
                for r in self.ranks]
        for a, b in self.pairs:
            A, B = frames[a], frames[b]
            M = A.conj().T @ B
            z = float(np.real(np.sum(M * M.conj())))
            val += z
            # d/dA of ||A^* B||_F^2 = 2 B B^* A
            grad[a] += 2.0 * (B @ (B.conj().T @ A))
            grad[b] += 2.0 * (A @ (A.conj().T @ B))
        return val, grad


def optimize(prob, rng, iters=4000, lr=0.5, restarts=3, verbose=False):
    best = (float('inf'), None)
    for rest in range(restarts):
        frames = []
        for r in prob.ranks:
            if r == 0:
                frames.append(np.zeros((prob.d, 0), complex))
            else:
                Z = rng.standard_normal((prob.d, r)) + 1j * rng.standard_normal((prob.d, r))
                frames.append(project_stiefel(Z))
        lr_cur = lr
        for it in range(iters):
            val, grad = prob.loss_and_grad(frames)
            if val < best[0]:
                best = (val, [F.copy() for F in frames])
            if val < 1e-28:
                break
            new = []
            for F, G in zip(frames, grad):
                if F.shape[1] == 0:
                    new.append(F)
                    continue
                # project gradient to tangent of Stiefel (complex)
                M = F.conj().T @ G
                Ms = (M + M.conj().T) / 2
                Gt = G - F @ Ms
                new.append(project_stiefel(F - lr_cur * Gt))
            frames = new
            if it % 500 == 499:
                lr_cur *= 0.6
        if best[0] < 1e-24:
            break
    return best


def span_ranks(prob, frames, tol=1e-7):
    msgs = sorted(set(i for i, b, r in prob.active))
    out = {}
    for i in msgs:
        cols = [frames[k] for k, (ii, b, r) in enumerate(prob.active)
                if ii == i and frames[k].shape[1] > 0]
        if not cols:
            out[i] = 0
            continue
        M = np.concatenate(cols, axis=1)
        sv = np.linalg.svd(M, compute_uv=False)
        out[i] = int(np.sum(sv > tol))
    return out


def run_pattern(d, active, n=7, iters=3000, restarts=4, seed=0):
    prob = Problem(d, active, n)
    rng = np.random.default_rng(seed)
    val, frames = optimize(prob, rng, iters=iters, restarts=restarts)
    feasible = val < 1e-14
    spans = span_ranks(prob, frames) if feasible and frames is not None else None
    return {"d": d, "n": n, "active": active, "loss": val, "feasible": feasible,
            "span_ranks": spans,
            "sum_span": (sum(spans.values()) if spans else None)}


if __name__ == "__main__":
    # smoke test: known equality d=3 one-message-per-column pattern
    d = 3
    active = [(0, 0, 3), (2, 2, 1), (3, 3, 2), (4, 4, 1), (5, 5, 2), (6, 6, 1)]
    print(run_pattern(d, active, iters=4500, restarts=4, seed=1))
