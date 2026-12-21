#!/usr/bin/env python3
"""Re-verification of prior Round-2 w08 strip-local Adam numbers.

Self-contained copy of the loss/gradient used in
lq-p4u-w08/scripts/strip_search_r2.py and strip_penalty_r2.py, writing only
under this agent's own directory. Reproduces the "classical perturbation"
T=3.22-3.45 points and quantifies their constraint violations exactly as the
prior scripts did.
"""
import json, time
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(exist_ok=True)


def pos_part_grad(S):
    w, U = np.linalg.eigh(0.5 * (S + S.T))
    wp = np.maximum(w - 1.0, 0.0)
    P = (U * wp) @ U.T
    return float(np.sum(wp * wp)), 2.0 * P


def loss_grad(X, lam_sum=4.0, lam_orth=4.0):
    m, nb, d, _ = X.shape
    G = np.zeros_like(X)
    tr = float(np.einsum('ibxx->', X))
    G -= np.eye(d)[None, None, :, :]
    Ps = 0.0
    for i in range(m):
        S = X[i].sum(axis=0)
        p, g = pos_part_grad(S)
        Ps += p
        G[i] += lam_sum * g
    Po = 0.0
    for i in range(m):
        A = X[i]
        A2 = np.matmul(A, A)
        for j in range(i + 1, m):
            for delta in (0, 1, -1):
                idx = (np.arange(nb) + delta) % nb
                B = X[j][idx]
                B2 = np.matmul(B, B)
                Po += float(np.sum(A2 * B2))
                G[i] += np.matmul(B2, A) + np.matmul(A, B2)
                GB = np.matmul(A2, B) + np.matmul(B, A2)
                np.add.at(G[j], idx, GB)
    L = -tr + lam_sum * Ps + lam_orth * Po
    return L, G, tr, Ps, Po


def diagnostics(X, tr, Ps, Po):
    m, nb, d, _ = X.shape
    Smax = 0.0
    mineig = 1e9
    orthmax = 0.0
    for i in range(m):
        S = X[i].sum(axis=0)
        Smax = max(Smax, float(np.linalg.eigvalsh(0.5 * (S + S.T))[-1]))
        for b in range(nb):
            mineig = min(mineig, float(np.linalg.eigvalsh(0.5 * (X[i, b] + X[i, b].T))[0]))
    for i in range(m):
        for j in range(i + 1, m):
            for delta in (0, 1, -1):
                idx = (np.arange(nb) + delta) % nb
                P = np.matmul(X[i], X[j][idx])
                orthmax = max(orthmax, float(np.max(np.abs(P))))
    return {
        "objective_T": float(tr / d),
        "sum_le_I_max_eig": Smax,
        "sum_le_I_violation": max(0.0, Smax - 1.0),
        "orthogonality_max_abs": orthmax,
        "min_eig_X": mineig,
        "penalty_sum": float(Ps),
        "penalty_orth": float(Po),
    }


def classical_init(d, m=11, r=None):
    r = d if r is None else r
    V = np.zeros((m, 7, d, r))
    for i, b in enumerate((0, 2, 4)):
        V[i, b] = np.eye(d)
    return V


def run(d, m=11, iters=600, lr=0.01, seed=0, lam=200.0, init='classical', scale=0.25):
    g = np.random.default_rng(seed)
    if init == 'classical':
        V = classical_init(d) + g.normal(scale=0.03, size=(m, 7, d, d))
    else:
        V = g.normal(scale=scale, size=(m, 7, d, d))
    mt = np.zeros_like(V); vt = np.zeros_like(V); best = None
    for it in range(iters):
        X = np.einsum('ibxy,ibzy->ibxz', V, V)
        L, G, tr, Ps, Po = loss_grad(X, lam, lam)
        if best is None or L < best[0]:
            best = (L, V.copy(), X.copy(), tr, Ps, Po, it)
        GV = 2.0 * np.einsum('ibxz,ibzy->ibxy', G, V)
        mt = 0.9 * mt + 0.1 * GV
        vt = 0.999 * vt + 0.001 * GV * GV
        mh = mt / (1 - 0.9 ** (it + 1)); vh = vt / (1 - 0.999 ** (it + 1))
        V = V - lr * mh / (np.sqrt(vh) + 1e-12)
    L, V, X, tr, Ps, Po, it = best
    res = diagnostics(X, tr, Ps, Po)
    res.update({"d": d, "m": m, "iters": iters, "seed": seed, "lam": lam,
                "tag": init, "loss": float(L), "best_iter": int(it)})
    return res, X


def run_strong_old(d, m=11, iters=600, lr=0.01, seed=0, lam=200.0, init=None, scale=0.25):
    """Exactly the strip_penalty_r2.py Run (init string/None)."""
    return run(d, m=m, iters=iters, lr=lr, seed=seed, lam=lam,
               init='classical' if init == 'classical' else 'random', scale=scale)


if __name__ == "__main__":
    res = []
    # strong-penalty classical/random starts, same seeds as strip_penalty_r2.py
    for d in (2, 3, 4):
        for init, tag, seed in ((('classical'), 'classical', 101 + d),
                                ('random', 'random', 201 + d)):
            t = time.time()
            r, X = run_strong_old(d, init=init, seed=seed)
            r["seconds"] = time.time() - t
            res.append(r)
            print(json.dumps(r), flush=True)
            with open(OUT / "prior_repro_refined.json", "w") as f:
                json.dump(res, f, indent=2)
    # weak-penalty run for d=2,3,4, both tags, as strip_search_r2.py
    res2 = []
    for d, iters in ((2, 500), (3, 500), (4, 400)):
        for tag, seed in (("random", 11 + d), ("classical_perturbed", 31 + d)):
            t = time.time()
            g = np.random.default_rng(seed)
            if tag.startswith("classical"):
                V0 = classical_init(d) + g.normal(scale=0.05, size=(11, 7, d, d))
                # run with init V0 via inline copy of loop
                V = V0.copy(); mt = np.zeros_like(V); vt = np.zeros_like(V); best = None
                for it in range(iters):
                    X = np.einsum('ibxy,ibzy->ibxz', V, V)
                    L, G, tr, Ps, Po = loss_grad(X, 4.0, 4.0)
                    if best is None or L < best[0]:
                        best = (L, X.copy(), tr, Ps, Po)
                    GV = 2.0 * np.einsum('ibxz,ibzy->ibxy', G, V)
                    mt = 0.9 * mt + 0.1 * GV; vt = 0.999 * vt + 0.001 * GV * GV
                    mh = mt / (1 - 0.9 ** (it + 1)); vh = vt / (1 - 0.999 ** (it + 1))
                    V = V - 0.02 * mh / (np.sqrt(vh) + 1e-12)
                L, X, tr, Ps, Po = best
            else:
                V = np.random.default_rng(seed).normal(scale=0.35, size=(11, 7, d, d))
                mt = np.zeros_like(V); vt = np.zeros_like(V); best = None
                for it in range(iters):
                    X = np.einsum('ibxy,ibzy->ibxz', V, V)
                    L, G, tr, Ps, Po = loss_grad(X, 4.0, 4.0)
                    if best is None or L < best[0]:
                        best = (L, X.copy(), tr, Ps, Po)
                    GV = 2.0 * np.einsum('ibxz,ibzy->ibxy', G, V)
                    mt = 0.9 * mt + 0.1 * GV; vt = 0.999 * vt + 0.001 * GV * GV
                    mh = mt / (1 - 0.9 ** (it + 1)); vh = vt / (1 - 0.999 ** (it + 1))
                    V = V - 0.02 * mh / (np.sqrt(vh) + 1e-12)
                L, X, tr, Ps, Po = best
            r = diagnostics(X, tr, Ps, Po)
            r.update({"d": d, "m": 11, "iters": iters, "seed": seed, "lam": 4.0,
                      "tag": tag, "loss": float(L), "seconds": time.time() - t})
            res2.append(r); print(json.dumps(r), flush=True)
            with open(OUT / "prior_repro_weak.json", "w") as f:
                json.dump(res2, f, indent=2)
