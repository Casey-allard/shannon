#!/usr/bin/env python3
"""Numerical feasibility search for the strip subspace-dimension lemma (SDL).

SDL: subspaces R_{i,b} <= C^d (i=1..m messages, b in Z7) with
    R_{i,b} _|_ R_{j,b'}  whenever i != j and |b-b'|_cyc <= 1,
satisfy  sum_i dim(sum_b R_{i,b}) <= 3d.

We parametrise each R_{i,b} by an orthonormal complex frame U_{i,b} (d x k_{i,b})
and minimise the cross-message overlap penalty
    F = sum_{i != j, |b-b'|<=1} || U_{i,b}^* U_{j,b'} ||_F^2
on the product of Stiefel manifolds with Adam + QR retraction.
At a small-penalty point we estimate dim V_i = rank(sum_b U_{i,b} U_{i,b}^*).
A feasible point with sum_i dim V_i > 3d would refute SDL (and hence the
strip inequality as reduced by w07 R2-B).
"""
import argparse
import json
import numpy as np


def proj_tangent(U, G):
    # tangent projection on complex Stiefel (U^* U = I)
    A = U.conj().T @ G
    A = 0.5 * (A + A.conj().T)
    return G - U @ A


def retract(U, X):
    Q, R = np.linalg.qr(U + X)
    # fix column signs/phases so Q is close to U (optional)
    d = np.einsum("ij,ij->j", Q.conj(), U)
    ph = np.ones_like(d)
    nz = np.abs(d) > 1e-14
    ph[nz] = d[nz] / np.abs(d[nz])
    return Q * ph.conj()[None, :]


def run_profile(d, m, ranks, rng, steps=500, lr=0.08, report=False):
    # ranks: array (m,7) nonnegative integers
    frames = {}
    for i in range(m):
        for b in range(7):
            k = ranks[i, b]
            if k > 0:
                A = rng.normal(size=(d, k)) + 1j * rng.normal(size=(d, k))
                Q, _ = np.linalg.qr(A)
                frames[(i, b)] = Q
    if not frames:
        return None
    keys = list(frames.keys())
    ms = {k: np.zeros_like(frames[k]) for k in keys}
    vs = {k: np.zeros_like(frames[k]) for k in keys}
    beta1, beta2, eps = 0.9, 0.999, 1e-8
    for t in range(1, steps + 1):
        # gradient
        grad = {k: np.zeros_like(frames[k]) for k in keys}
        pen = 0.0
        for i in range(m):
            for b in range(7):
                ki = (i, b)
                if ki not in frames:
                    continue
                Ui = frames[ki]
                for j in range(m):
                    if j == i:
                        continue
                    for db in (-1, 0, 1):
                        b2 = (b + db) % 7
                        kj = (j, b2)
                        if kj not in frames:
                            continue
                        Uj = frames[kj]
                        M = Ui.conj().T @ Uj
                        pen += np.sum(np.abs(M) ** 2)
                        grad[ki] += Uj @ M.conj().T
                        grad[kj] += Ui @ M
        if report and (t == 1 or t % 100 == 0):
            print(f"  step {t} pen {pen:.6e}", flush=True)
        for k in keys:
            G = proj_tangent(frames[k], grad[k])
            ms[k] = beta1 * ms[k] + (1 - beta1) * G
            vs[k] = beta2 * vs[k] + (1 - beta2) * (np.abs(G) ** 2)
            mhat = ms[k] / (1 - beta1 ** t)
            vhat = vs[k] / (1 - beta2 ** t)
            step = lr * mhat / (np.sqrt(vhat) + eps)
            frames[k] = retract(frames[k], -step)
    # final penalty and dimensions
    pen = 0.0
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            for b in range(7):
                for db in (-1, 0, 1):
                    ki, kj = (i, b), (j, (b + db) % 7)
                    if ki in frames and kj in frames:
                        pen += np.sum(np.abs(frames[ki].conj().T @ frames[kj]) ** 2)
    dims = []
    for i in range(m):
        M = np.zeros((d, d), dtype=complex)
        for b in range(7):
            if (i, b) in frames:
                U = frames[(i, b)]
                M += U @ U.conj().T
        ev = np.linalg.eigvalsh(M)
        dims.append(int(np.sum(ev > 1e-5)))
    return dict(pen=pen, dims=dims, total=sum(dims), d=d, m=m,
                ranks=ranks.tolist())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--steps", type=int, default=400)
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    results = []
    # Deterministic structured profiles + random profiles.
    profiles = []
    # one message with all 7 full-rank columns: total d
    # projection packing patterns (one column per message)
    # random profiles for several d,m
    for d in [2, 3, 4, 5]:
        for m in [2, 3, 4, 5, 6]:
            # deterministic: every message active on 2 or 3 columns
            for trial in range(3):
                ranks = np.zeros((m, 7), dtype=int)
                # random sparsity: each message active on a random set of columns
                for i in range(m):
                    ncols = rng.integers(1, 4)
                    cols = rng.choice(7, size=ncols, replace=False)
                    for b in cols:
                        ranks[i, b] = rng.integers(1, d + 1)
                profiles.append((d, m, ranks))
    # also targeted near-excess profiles: all messages full rank at 3 columns etc
    for d in [3, 4, 5, 6]:
        for m in [3, 4, 5]:
            # each message active on 3 alternating columns with rank ~d/2
            for cols in ([0, 2, 4], [1, 3, 5], [0, 2, 5], [0, 3, 5]):
                ranks = np.zeros((m, 7), dtype=int)
                for i in range(m):
                    for b in cols:
                        ranks[i, b] = max(1, d // 2)
                profiles.append((d, m, ranks))
    print(f"{len(profiles)} profiles", flush=True)
    best = None
    for pidx, (d, m, ranks) in enumerate(profiles):
        res = run_profile(d, m, ranks, rng, steps=args.steps)
        res["pen"] = float(res["pen"])
        res["profile_index"] = pidx
        results.append(res)
        if res["pen"] < 1e-12 and res["total"] > 3 * d:
            print("CANDIDATE COUNTEREXAMPLE", res, flush=True)
            best = res
        if pidx % 20 == 0:
            feasible = [r for r in results if r["pen"] < 1e-10]
            maxratio = max([r["total"] / r["d"] for r in feasible], default=0)
            print(f"[{pidx}/{len(profiles)}] d={d} m={m} pen={res['pen']:.2e} "
                  f"total={res['total']} maxratio_feasible={maxratio:.3f}", flush=True)
    out = dict(seed=args.seed, results=results,
               candidates=[r for r in results if r["pen"] < 1e-10 and r["total"] > 3 * r["d"]],
               max_ratio_feasible=max([r["total"] / r["d"] for r in results if r["pen"] < 1e-10], default=None),
               max_total_over_3d=max([r["total"] - 3 * r["d"] for r in results], default=None))
    if args.out:
        with open(args.out, "w") as f:
            json.dump(out, f, indent=2)
    print("done. feasible candidates:", len(out["candidates"]), flush=True)


if __name__ == "__main__":
    main()
