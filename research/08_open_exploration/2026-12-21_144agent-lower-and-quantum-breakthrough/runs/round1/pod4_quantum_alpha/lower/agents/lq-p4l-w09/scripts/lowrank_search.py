#!/usr/bin/env python3
"""W09 low-rank landscape search for m=11 entanglement-assisted zero-error
POVM codes on C7 strong-square.

Runs the rank-one-per-site frame ansatz (beta_i^u = w_i^u w_i^{u*} with ONE
vector per site) in low Schmidt rank r = 2,3 (and optionally higher), for
complex and real symmetric frames, with deterministic seeds.  This is a
nonconvex local optimisation; a nonzero final Fo is numerical evidence only,
NOT an exclusion certificate.

Run (mandated env):
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      scripts/lowrank_search.py --r 2 --seeds 16 --steps 2000 --out outputs/lowrank.json
"""
import argparse
import json
import math
import time

import numpy as np

N7 = 7
NV = N7 * N7
VERT = [(i, j) for i in range(N7) for j in range(N7)]


def confusable(a, b):
    return all(min((x - y) % 7, (y - x) % 7) <= 1 for x, y in zip(a, b))


M = np.array([[1.0 if confusable(VERT[u], VERT[v]) else 0.0
               for v in range(NV)] for u in range(NV)])
assert int(M.sum()) == NV * 9


def orthonormalize(Q):
    U, s, Vh = np.linalg.svd(Q, full_matrices=False)
    return U @ Vh


def stiefel_project(Q, G):
    A = Q.conj().T @ G
    A = (A + A.conj().T) / 2.0
    return G - Q @ A


def objective(W):
    """Fo and Euclidean gradient wrt W (list/array m x NV x r)."""
    W = np.asarray(W)
    m = W.shape[0]
    Fo = 0.0
    G = np.zeros_like(W)
    for i in range(m):
        for j in range(i + 1, m):
            K = M * (W[i] @ W[j].conj().T)
            Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
            G[i] += 2.0 * (K @ W[j])
            G[j] += 2.0 * (K.conj().T @ W[i])
    return Fo, G


def obj_grad(Q, lam):
    W = np.stack([Q[i] * lam[None, :] for i in range(len(Q))])
    Fo, Gw = objective(W)
    GQ = []
    gl = np.zeros(len(lam))
    for i in range(len(Q)):
        GQ.append(stiefel_project(Q[i], Gw[i] * lam[None, :]))
        gl += np.real(np.diag(Q[i].conj().T @ Gw[i]))
    return Fo, GQ, 2.0 * gl


def init_Q(m, r, seed, real=False):
    rng = np.random.default_rng(seed)
    if real:
        Z = [rng.normal(size=(NV, r)) for _ in range(m)]
    else:
        Z = [rng.normal(size=(NV, r)) + 1j * rng.normal(size=(NV, r)) for _ in range(m)]
    return [orthonormalize(z) for z in Z]


def adam(Q0, lam0, steps, lr=0.01, real=False):
    Q = [q.copy() for q in Q0]
    lam = lam0.copy()
    m = len(Q)
    r = len(lam)
    mQ = [np.zeros_like(q) for q in Q]
    vQ = [np.zeros_like(q) for q in Q]
    ml = np.zeros(r)
    vl = np.zeros(r)
    best = (float("inf"), None, None)
    first = None
    for t in range(1, steps + 1):
        Fo, GQ, gl = obj_grad(Q, lam)
        if first is None:
            first = Fo
        if Fo < best[0]:
            best = (Fo, [q.copy() for q in Q], lam.copy())
        for i in range(m):
            mQ[i] = 0.9 * mQ[i] + 0.1 * GQ[i]
            vQ[i] = 0.999 * vQ[i] + 0.001 * (np.abs(GQ[i]) ** 2)
            step = mQ[i] / (1 - 0.9 ** t) / (np.sqrt(vQ[i] / (1 - 0.999 ** t)) + 1e-12)
            Q[i] = orthonormalize(Q[i] - lr * step)
        ml = 0.9 * ml + 0.1 * gl
        vl = 0.999 * vl + 0.001 * (gl ** 2)
        lam = lam - lr * (ml / (1 - 0.9 ** t)) / (np.sqrt(vl / (1 - 0.999 ** t)) + 1e-12)
        lam = np.maximum(lam, 1e-8)
        lam = lam / np.sqrt(np.sum(lam ** 2))
    Fo, _, _ = obj_grad(best[1], best[2])
    orth = max(float(np.max(np.abs(q.conj().T @ q - np.eye(r)))) for q in best[1])
    return {
        "best_Fo": float(best[0]), "Fo_recomputed": float(Fo),
        "initial_Fo": float(first), "best_lam": [float(x) for x in best[2]],
        "orth_error": orth, "steps": steps, "lr": lr,
    }


def classical_m10_frames(indep, r):
    m = 10
    W = np.zeros((m, NV, r), dtype=complex)
    for i in range(m):
        for j in range(r):
            W[i, indep[(i + j) % 10], j] = 1.0 / math.sqrt(r)
    return W


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r", type=int, nargs="+", default=[2, 3])
    ap.add_argument("--seeds", type=int, default=8)
    ap.add_argument("--steps", type=int, default=2000)
    ap.add_argument("--lr", type=float, default=0.01)
    ap.add_argument("--real", action="store_true")
    ap.add_argument("--warm", action="store_true", help="include warm start from m=10 feasible frames")
    ap.add_argument("--seed-base", type=int, default=20261221)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    # independent set of size 10 of C7^2 (one Hales / classical code)
    rng = np.random.default_rng(7)
    # deterministic greedy/known construction: take {(0,0),(0,2),(0,4),(1,1),(1,3),(2,2),(2,5),(3,0),(3,4),(4,3)}
    # safer: pick a maximum independent set via a tiny greedy + check
    cand = [(0, 0), (0, 2), (0, 4), (1, 1), (1, 3), (1, 5), (2, 2), (2, 4), (3, 0), (3, 3)]
    # find one by randomized greedy over closed neighbourhoods
    def ok_set(S):
        for a in range(len(S)):
            for b in range(a + 1, len(S)):
                if M[VERT.index(S[a]), VERT.index(S[b])] > 0:
                    return False
        return True

    indep = None
    for trial in range(5000):
        S = []
        order = list(range(NV))
        rng.shuffle(order)
        for u in order:
            if all(M[u, v] == 0 for v in S):
                S.append(u)
        if len(S) >= 10:
            indep = sorted(S[:10])
            break
    if indep is None:
        raise RuntimeError("no independent set found")
    assert ok_set([VERT[u] for u in indep])

    out = {"runs": [], "indep": [list(VERT[u]) for u in indep],
           "note": "rank-one-per-site frame ansatz; nonconvex local search; nonzero Fo is not a certificate"}
    t0 = time.time()
    for r in args.r:
        for s in range(args.seeds):
            seed = args.seed_base + 1000 * r + s
            Q0 = init_Q(11, r, seed, real=args.real)
            lam0 = np.ones(r) / math.sqrt(r)
            res = adam(Q0, lam0, args.steps, args.lr, real=args.real)
            rec = {"r": r, "m": 11, "seed": seed, "seed_kind": "random",
                   "real": bool(args.real), "optimizer": "stiefel_adam"}
            rec.update(res)
            out["runs"].append(rec)
            print("r=%d seed=%d best_Fo=%.8g init=%.8g" % (r, seed, rec["best_Fo"], rec["initial_Fo"]), flush=True)
        if args.warm:
            for s in range(min(args.seeds, 4)):
                seed = args.seed_base + 1000 * r + 500 + s
                W10 = classical_m10_frames(indep, r)
                if args.real:
                    W10 = W10.real
                Q10 = []
                for i in range(10):
                    w = W10[i]
                    if args.real:
                        q, _ = np.linalg.qr(w * math.sqrt(r))
                        Q10.append(q[:, :r])
                    else:
                        Q10.append(orthonormalize(w * math.sqrt(r)))
                Q11 = init_Q(1, r, seed, real=args.real)[0]
                Q0 = Q10 + [Q11]
                lam0 = np.ones(r) / math.sqrt(r)
                res = adam(Q0, lam0, args.steps, args.lr, real=args.real)
                rec = {"r": r, "m": 11, "seed": seed, "seed_kind": "warm_m10_plus_random",
                       "real": bool(args.real), "optimizer": "stiefel_adam"}
                rec.update(res)
                out["runs"].append(rec)
                print("r=%d warm seed=%d best_Fo=%.8g init=%.8g" % (r, seed, rec["best_Fo"], rec["initial_Fo"]), flush=True)
    out["runtime_sec"] = round(time.time() - t0, 2)
    out["summary_by_r"] = {}
    for r in args.r:
        vals = [x["best_Fo"] for x in out["runs"] if x["r"] == r]
        out["summary_by_r"][str(r)] = {"min_best_Fo": float(min(vals)), "max_best_Fo": float(max(vals)), "n": len(vals)}
    if args.out:
        with open(args.out, "w") as fh:
            json.dump(out, fh, indent=2)
    print(json.dumps({"summary_by_r": out["summary_by_r"], "runtime_sec": out["runtime_sec"]}))


if __name__ == "__main__":
    main()
