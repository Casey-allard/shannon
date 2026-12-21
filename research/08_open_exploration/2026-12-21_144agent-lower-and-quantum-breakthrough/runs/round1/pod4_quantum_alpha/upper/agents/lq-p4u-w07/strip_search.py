#!/usr/bin/env python3
"""Search for strip-local operator configurations exceeding Tr V_P = 3.

Two subproblems:
(A) single-column projection/subspace configurations: choose subspaces S_b of C^d
    with S_b orthogonal S_{b+1} (cycle) and maximize sum_b dim S_b / d.
    This is the rank-one single-message-placement subset of the strip problem.
(B) general multi-column strip configurations (see strip_general.py).

Run with the exact interpreter prefix.
"""
from __future__ import annotations
import itertools, json, math, sys
import numpy as np

rng = np.random.default_rng(20261223)


def project_stiefel(Y):
    U, _, Vt = np.linalg.svd(Y, full_matrices=False)
    return U @ Vt


def violation(frames):
    n = len(frames)
    tot = 0.0
    for b in range(n):
        A = frames[b]
        B = frames[(b + 1) % n]
        if A.shape[1] == 0 or B.shape[1] == 0:
            continue
        M = A.conj().T @ B
        tot += float(np.sum(np.abs(M) ** 2))
    return tot


def optimize_frames(ranks, d, iters=3000, restarts=4, seed=0):
    rng = np.random.default_rng(seed)
    best = (1e9, None)
    for rest in range(restarts):
        frames = []
        for r in ranks:
            if r == 0:
                frames.append(np.zeros((d, 0), complex))
            else:
                Z = rng.standard_normal((d, r)) + 1j * rng.standard_normal((d, r))
                frames.append(project_stiefel(Z))
        lr = 0.5
        for it in range(iters):
            # gradient of f = sum_b ||F_b^dag F_{b+1}||^2
            grad = []
            for b in range(len(ranks)):
                Pn = frames[(b + 1) % len(ranks)]
                Pp = frames[(b - 1) % len(ranks)]
                G = 2.0 * (Pn @ (Pn.conj().T @ frames[b]) + Pp @ (Pp.conj().T @ frames[b]))
                # riemannian projection: G -> G - F sym(F^dag G)
                F = frames[b]
                if F.shape[1] > 0:
                    M = F.conj().T @ G
                    Ms = (M + M.conj().T) / 2
                    G = G - F @ Ms
                grad.append(G)
            # step
            new = []
            for F, G in zip(frames, grad):
                if F.shape[1] == 0:
                    new.append(F)
                    continue
                new.append(project_stiefel(F - lr * G))
            frames = new
            v = violation(frames)
            if v < best[0]:
                best = (v, [F.copy() for F in frames])
            if v < 1e-22:
                break
            if it % 300 == 299:
                lr *= 0.7
        if best[0] < 1e-22:
            break
    return best


def rank_patterns(d, n=7, min_sum=None):
    if min_sum is None:
        min_sum = 3 * d + 1
    out = []
    def rec(prefix):
        if len(prefix) == n:
            if sum(prefix) >= min_sum:
                # cycle adjacency
                if all(prefix[i] + prefix[(i + 1) % n] <= d for i in range(n)):
                    out.append(tuple(prefix))
            return
        for r in range(0, d + 1):
            if prefix:
                if prefix[-1] + r > d:
                    continue
            if len(prefix) == n - 1 and prefix[0] + r > d:
                continue
            rec(prefix + [r])
    rec([])
    return out


if __name__ == "__main__":
    summary = {}
    for d in [3, 4, 5, 6]:
        pats = rank_patterns(d, 7, 3 * d + 1)
        print(f"d={d}: candidate patterns with sum>3d and adjacent sums<=d: {len(pats)}", flush=True)
        # keep only max-ish patterns (sort by sum descending) and test some
        pats_sorted = sorted(set(pats), key=lambda x: (-sum(x), x))
        feasible = []
        tested = 0
        for pat in pats_sorted[:40]:
            tested += 1
            v, frames = optimize_frames(pat, d, iters=1500, restarts=3, seed=tested)
            if v < 1e-16:
                feasible.append({"ranks": list(pat), "sum": sum(pat), "violation": v})
                print("  FEASIBLE > 3d:", pat, "sum", sum(pat), "viol", v, flush=True)
                break
        summary[str(d)] = {
            "num_patterns_gt_3d": len(pats),
            "max_sum": max((sum(p) for p in pats), default=None),
            "tested": tested,
            "feasible_gt_3d": feasible,
        }
        if not feasible:
            print(f"  no feasible >3d pattern among top {tested}", flush=True)
    print(json.dumps(summary, indent=1))
