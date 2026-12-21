#!/usr/bin/env python3
"""W06 family C: sparse-support orthonormal tight-frame ansatz.

Each message i (i=0..10) is supported on a set S_i of exactly r vertices and
uses an orthonormal basis of C^r on that support:
    rows of W_i outside S_i are 0; rows in S_i are sqrt(lambda) * Q_i
    where Q_i is r x r unitary (rows/columns orthonormal).
Then W_i^* W_i = lambda I_r =: rho for EVERY i (frame-exact, uniform rho), and
the classical 10-message Hales construction (supports inside an independent set
of size 10) is a special case.  We minimise
    Fo = 2 sum_{i<j} || M o (W_i W_j^*) ||_F^2
over the unitaries Q_i by projected Adam on U(r).  This searches sparse
support patterns (the dense full-support k_u=r every vertex is impossible for
r<=10 by the structural lemma verified in lemmas_exact.py).
"""
from __future__ import annotations

import argparse
import json
import time

import numpy as np

import structlib as S

# classical independent set found by HiGHS in outputs/baseline_explore.json
INDEP_PTS = [(0, 0), (0, 2), (1, 5), (2, 1), (2, 3),
             (3, 5), (4, 1), (4, 3), (5, 6), (6, 4)]
INDEP = [S.VERT.index(p) for p in INDEP_PTS]

# outside vertices with the fewest confusable neighbours in INDEP
LOW_NEIGH = [(2, 0), (3, 6), (5, 1), (6, 2)]
LOW_IDX = [S.VERT.index(p) for p in LOW_NEIGH]


def polar(Q):
    U, sv, Vh = np.linalg.svd(Q, full_matrices=False)
    return U @ Vh


def build_W_from_support(supports, Qs, lam=1.0):
    """supports: list of lists of vertex indices; Qs: list of (s_i,r) Stiefel
    with Q_i^* Q_i = I_r.  W_i[u,:] = sqrt(lam) Q_i[row] for u in support."""
    m = len(supports)
    W = []
    for i in range(m):
        r = Qs[i].shape[1]
        Wi = np.zeros((49, r), dtype=complex)
        Wi[supports[i], :] = np.sqrt(lam) * Qs[i]
        W.append(Wi)
    return W


def objective(Qs, supports, lam=1.0, want_grad=True):
    W = build_W_from_support(supports, Qs, lam)
    if want_grad:
        Fo, Gw = S.Fo_and_grad(W)
        grad = []
        for i in range(len(W)):
            GQ = Gw[i][supports[i], :] * np.sqrt(lam)
            Q = Qs[i]
            A = Q.conj().T @ GQ
            sym = 0.5 * (A + A.conj().T)
            Gtan = GQ - Q @ sym
            grad.append(Gtan)
        return Fo, grad
    else:
        Fo = 0.0
        for i in range(len(W)):
            for j in range(i + 1, len(W)):
                K = S.M * (W[i] @ W[j].conj().T)
                Fo += 2.0 * float(np.sum(np.abs(K) ** 2))
        return Fo, None


def init_Qs(supports, r, rng):
    Qs = []
    for sup in supports:
        s = len(sup)
        Z = rng.normal(size=(s, r)) + 1j * rng.normal(size=(s, r))
        Qs.append(polar(Z))
    return Qs


def adam_run(supports, r, rng, steps=400, lr=0.05, log_every=0):
    Qs = init_Qs(supports, r, rng)
    m = len(Qs)
    mm = [np.zeros_like(q) for q in Qs]
    vv = [np.zeros_like(q) for q in Qs]
    Fo0, grad = objective(Qs, supports)
    best = (Fo0, [q.copy() for q in Qs], 0)
    hist = [Fo0]
    b1, b2, eps = 0.9, 0.999, 1e-12
    for t in range(1, steps + 1):
        Fo, grad = objective(Qs, supports)
        hist.append(Fo)
        if Fo < best[0]:
            best = (Fo, [q.copy() for q in Qs], t)
        for i in range(m):
            mm[i] = b1 * mm[i] + (1 - b1) * grad[i]
            vv[i] = b2 * vv[i] + (1 - b2) * (np.abs(grad[i]) ** 2)
            mhat = mm[i] / (1 - b1 ** t)
            vhat = vv[i] / (1 - b2 ** t)
            Qs[i] = polar(Qs[i] - lr * mhat / (np.sqrt(vhat) + eps))
        if log_every and t % log_every == 0:
            print(f"      t={t} Fo={Fo:.6g} best={best[0]:.6g}", flush=True)
    return {"best_Fo": float(best[0]), "best_step": int(best[2]),
            "initial_Fo": float(Fo0), "final_Fo": float(hist[-1]),
            "history": [float(x) for x in hist], "best_Qs": best[1]}


def pattern_indep_plus(r, rng, Wpool=None, variant=0):
    """Support pattern: r-1 vertices inside INDEP + 1 extra vertex outside.
    Use a balanced random incidence on INDEP (each of 10 vertices used <= r
    times) and assign the 11 extra slots to vertices of Wpool (<= r each)."""
    m = 11
    if r < 2:
        raise ValueError("r>=2 needed")
    # choose r-1 vertices for each message inside INDEP with per-vertex cap r
    cap = r
    for attempt in range(5000):
        occ = np.zeros(10, dtype=int)
        supports = []
        ok = True
        # randomized greedy: process messages in random order
        order = list(rng.permutation(m))
        chosen = [None] * m
        for i in order:
            avail = [j for j in range(10) if occ[j] < cap]
            if len(avail) < r - 1:
                ok = False
                break
            rng.shuffle(avail)
            pick = avail[:r - 1]
            for j in pick:
                occ[j] += 1
            chosen[i] = pick
        if ok:
            supports = [[INDEP[j] for j in chosen[i]] for i in range(m)]
            break
    else:
        raise RuntimeError("could not build balanced pattern")
    if Wpool is None:
        Wpool = LOW_IDX
    # assign extras balanced (<= r per pool vertex)
    for attempt in range(2000):
        wocc = {w: 0 for w in Wpool}
        extras = []
        ok = True
        order = list(rng.permutation(m))
        assigned = [None] * m
        for i in order:
            avail = [w for w in Wpool if wocc[w] < r]
            if not avail:
                ok = False
                break
            w = int(rng.choice(avail))
            wocc[w] += 1
            assigned[i] = w
        if ok:
            for i in range(m):
                supports[i] = supports[i] + [assigned[i]]
            return supports
    raise RuntimeError("could not assign extras")


def pattern_indep_plus_det(r):
    """Deterministic balanced variant for reproducibility. r-1 from INDEP:
    message i omits INDEP[(i+variant) % 10] when r=10, else takes a cyclic
    (r-1)-block; extras cycle through LOW_IDX."""
    m = 11
    supports = []
    for i in range(m):
        # take r-1 consecutive from a cyclic order of INDEP
        start = i % 10
        pick = [INDEP[(start + j) % 10] for j in range(r - 1)]
        w = LOW_IDX[i % len(LOW_IDX)]
        supports.append(pick + [w])
    return supports


def pattern_random(r, rng, max_tries=100):
    """Random balanced incidence: each message gets r vertices from all 49,
    ensuring per-vertex occupancy <= r."""
    m = 11
    for _ in range(max_tries):
        occ = np.zeros(49, dtype=int)
        supports = []
        ok = True
        for i in range(m):
            avail = [u for u in range(49) if occ[u] < r]
            if len(avail) < r:
                ok = False
                break
            pick = [int(x) for x in rng.choice(avail, size=r, replace=False)]
            for u in pick:
                occ[u] += 1
            supports.append(sorted(pick))
        if ok:
            return supports
    raise RuntimeError("random pattern failed")


def pattern_cyclic11(r, rng=None, locations=None):
    """11 chosen vertices, supports = cyclic intervals of length r on Z11."""
    if locations is None:
        locations = sorted(INDEP + [LOW_IDX[0]])
    m = 11
    supports = []
    for i in range(m):
        supports.append([locations[(i + j) % 11] for j in range(r)])
    return supports


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ranks", default="6,7,8,9,10")
    ap.add_argument("--steps", type=int, default=400)
    ap.add_argument("--lr", type=float, default=0.05)
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--patterns", default="indep_det,indep_rand,cyclic,random")
    ap.add_argument("--nrandom", type=int, default=2)
    args = ap.parse_args()

    pats = args.patterns.split(",")
    rng = np.random.default_rng(args.seed)
    t0 = time.time()
    out = {
        "description": "W06 family C: sparse-support orthonormal-frame ansatz "
                       "(each message = r orthonormal vectors on r support "
                       "vertices, rho=lambda I). Projected Adam on U(r).",
        "status": "numerical structured search; nonzero minima not impossibility proofs",
        "runs": [],
    }
    for r in [int(x) for x in args.ranks.split(",")]:
        patterns = []
        for p in pats:
            if p == "indep_det":
                patterns.append(("indep_det", pattern_indep_plus_det(r)))
            elif p == "indep_rand":
                for s in range(args.nrandom):
                    patterns.append((f"indep_rand{s}",
                                     pattern_indep_plus(r, np.random.default_rng(args.seed + 100 * r + s))))
            elif p == "cyclic":
                patterns.append(("cyclic11", pattern_cyclic11(r)))
            elif p == "random":
                for s in range(args.nrandom):
                    patterns.append((f"random{s}",
                                     pattern_random(r, np.random.default_rng(args.seed + 500 * r + s))))
        for name, supports in patterns:
            seed = int(args.seed + 7000 * r + sum(ord(c) for c in name))
            rngi = np.random.default_rng(seed)
            res = adam_run(supports, r, rngi, steps=args.steps, lr=args.lr)
            Qb = res["best_Qs"]
            Wb = build_W_from_support(supports, Qb, lam=1.0)
            rr = S.residuals(Wb)
            tag = f"r{r}_{name}"
            npz = S.OUTDIR / f"sparse_best_{tag}.npz"
            np.savez(npz, W=np.asarray(Wb, dtype=np.complex128),
                     supports=np.asarray(supports, dtype=int))
            rec = {
                "r": r, "pattern": name, "seed": seed, "steps": args.steps,
                "lr": args.lr, "supports": [[int(u) for u in sup] for sup in supports],
                "initial_Fo": res["initial_Fo"], "best_Fo": res["best_Fo"],
                "best_step": res["best_step"], "final_Fo": res["final_Fo"],
                "history_sample": res["history"][::max(1, len(res["history"]) // 20)],
                "residuals_best_W": rr,
                "best_W_npz": npz.name,
                "best_W_hash": S.c7sq.hash_array(Wb),
            }
            out["runs"].append(rec)
            print(f"r={r} {name} best_Fo={res['best_Fo']:.6g} "
                  f"cross_max={rr['cross_max_abs']:.3g} frame={rr['frame_max_abs']:.3g}",
                  flush=True)
    out["runtime_sec"] = round(time.time() - t0, 2)
    out["best_Fo"] = float(min(x["best_Fo"] for x in out["runs"]))
    S.save_json("sparse_orthonormal.json", out)
    print("best_Fo =", out["best_Fo"], "runtime", out["runtime_sec"])


if __name__ == "__main__":
    main()
