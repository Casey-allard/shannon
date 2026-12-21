#!/usr/bin/env python3
"""Round-2 search: multi-column subspace configurations on C7/C5 strips.

We assign to each (message i, column b) a subspace R_i^b of C^d (orthonormal
frame F[i,b], shape d x r[i,b]).  Forbidden orthogonality pairs:
  i != j and (b == b' or |b-b'|_cyc == 1).
We minimize sum ||F_a^dag F_b||_F^2 over forbidden pairs with Riemannian
gradient descent on products of Stiefel manifolds.  If the minimum is ~0 the
rank pattern is feasible.  Then r_i = rank of the span of message i's frames
across columns is computed; sum_i r_i / d is an upper bound on the strip mass
T = sum_i Tr B_i / Tr H (since Tr B_i <= rank(B_i) <= dim V_i and TrH=1 with
H=I_d/d scaling).
"""
from __future__ import annotations
import itertools, json, math, sys
import numpy as np

rng = np.random.default_rng(20261224)


def project_stiefel(Y):
    U, _, Vt = np.linalg.svd(Y, full_matrices=False)
    return U @ Vt


def make_pairs(active, n, m):
    pairs = []
    for a_idx in range(len(active)):
        i, b = active[a_idx]
        for c_idx in range(a_idx + 1, len(active)):
            j, bp = active[c_idx]
            if i == j:
                continue
            dist = min((b - bp) % n, (bp - b) % n)
            if dist <= 1:
                pairs.append((a_idx, c_idx))
    return pairs


def optimize(frames, pairs, iters=2500, lr0=0.5, tol=1e-24, seed=0):
    loc = np.random.default_rng(seed)
    cur = []
    for F in frames:
        Z = loc.standard_normal(F.shape) + 1j * loc.standard_normal(F.shape)
        cur.append(project_stiefel(Z))
    best = (1e9, None)
    lr = lr0
    for it in range(iters):
        val = 0.0
        for a, b in pairs:
            z = float(np.sum(np.abs(cur[a].conj().T @ cur[b]) ** 2))
            val += z
        if val < best[0]:
            best = (val, [F.copy() for F in cur])
        if val < tol:
            break
        grad = [np.zeros_like(F) for F in cur]
        for a, b in pairs:
            Fa, Fb = cur[a], cur[b]
            M = Fb.conj().T @ Fa
            grad[a] += 2.0 * Fb @ M
            grad[b] += 2.0 * Fa @ (Fa.conj().T @ Fb)  # =2 Fa M^dag
        new = []
        for F, G in zip(cur, grad):
            if F.shape[1] == 0:
                new.append(F)
            else:
                M = F.conj().T @ G
                Ms = (M + M.conj().T) / 2
                Gt = G - F @ Ms
                new.append(project_stiefel(F - lr * Gt))
        cur = new
        if it % 400 == 399:
            lr *= 0.6
    return best


def spans_ranks(active, frames, m, d, tol=1e-6):
    ranks = []
    for i in range(m):
        fs = [frames[k] for k, (ii, b) in enumerate(active) if ii == i and frames[k].shape[1] > 0]
        if not fs:
            ranks.append(0)
            continue
        M = np.concatenate(fs, axis=1)
        sv = np.linalg.svd(M, compute_uv=False)
        ranks.append(int(np.sum(sv > tol)))
    return ranks


def eval_pattern(active, ranks, n, m, d, iters=2000, restarts=3, seed0=0):
    pairs = make_pairs(active, n, m)
    base = [np.zeros((d, r), complex) for r in ranks]
    best = (1e9, None)
    for rest in range(restarts):
        # random initial frames
        loc = np.random.default_rng(seed0 + 101 * rest)
        frames = []
        for r in ranks:
            if r == 0:
                frames.append(np.zeros((d, 0), complex))
            else:
                Z = loc.standard_normal((d, r)) + 1j * loc.standard_normal((d, r))
                # include identity-ish for stability sometimes
                frames.append(project_stiefel(Z))
        val, fs = optimize(frames, pairs, iters=iters, seed=seed0 + 33 * rest)
        if val < best[0]:
            best = (val, fs)
        if best[0] < 1e-20:
            break
    if best[0] < 1e-12:
        ranks_i = spans_ranks(active, best[1], m, d)
        return {"feasible": True, "loss": best[0], "span_ranks": ranks_i}
    return {"feasible": False, "loss": best[0], "span_ranks": None}


def random_pattern(n, m, d, rng, fill=0.7):
    # choose active slots (i,b,r), at most one subspace per (i,b)
    active = []
    ranks = []
    for b in range(n):
        # choose random subset of messages present and ranks summing <= d
        perm = rng.permutation(m)
        remaining = d
        cols = []
        for i in perm:
            if remaining <= 0:
                break
            if rng.random() < fill:
                r = int(rng.integers(1, remaining + 1))
                cols.append((int(i), r))
                remaining -= r
        for i, r in cols:
            active.append((i, b))
            ranks.append(r)
    return active, ranks


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    d = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    m = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    n_trials = int(sys.argv[4]) if len(sys.argv) > 4 else 30
    target = 3.0 if n == 7 else 2.0
    found = []
    best_overall = {"ratio": 0.0}
    for tr in range(n_trials):
        active, ranks = random_pattern(n, m, d, rng, fill=rng.uniform(0.55, 0.95))
        if sum(ranks) == 0:
            continue
        res = eval_pattern(active, ranks, n, m, d, iters=1200, restarts=2, seed0=1000 * tr)
        if res["feasible"]:
            ratio = sum(res["span_ranks"]) / d
            if ratio > best_overall["ratio"]:
                best_overall = {"ratio": ratio, "pattern": [[i, b, r] for (i, b), r in zip(active, ranks)],
                                "span_ranks": res["span_ranks"], "loss": res["loss"]}
            if ratio > target + 1e-9:
                found.append({"trial": tr, "ratio": ratio,
                              "pattern": [[i, b, r] for (i, b), r in zip(active, ranks)],
                              "span_ranks": res["span_ranks"], "loss": res["loss"]})
                print("FOUND > target:", found[-1], flush=True)
                break
        if tr % 5 == 0:
            print("trial", tr, "feasible", res["feasible"], "loss", res["loss"],
                  "best_ratio", best_overall["ratio"], flush=True)
    print("SUMMARY", json.dumps({"n": n, "d": d, "m": m, "target": target,
                                 "best_overall": best_overall, "found": found}, default=str))
