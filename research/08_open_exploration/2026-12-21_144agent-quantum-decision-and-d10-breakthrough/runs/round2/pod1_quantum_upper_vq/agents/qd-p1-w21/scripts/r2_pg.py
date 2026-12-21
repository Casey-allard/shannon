#!/usr/bin/env python3
"""Round-2 projected-gradient feasibility search over the convex strip body.

    C = { X : X_i^b >= 0, sum_b X_i^b <= I_d  for every message i }.

Minimise  F(X) = P(X) + mu * max(0, d*target - tr(X))^2
where P(X) = sum_{conf pairs} Tr(X_p X_q) >= 0.
Projection onto C is done per message by vectorised Dykstra iterations
between {X_b >= 0} and {sum_b X_b <= I_d}.
Seeds come from outputs/seeds_r2.npz (w19/w20/equality/classical) plus random.
"""
import json, sys, time, argparse
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
from psd_lib import conf_pairs

ROOT = HERE.parents[5]


def proj_C_batch(X, iters=12):
    """X: (m, nb, d, d) -> Dykstra projection onto C, vectorised over m,nb."""
    m, nb, d, _ = X.shape
    I = np.eye(d)
    Y = X.copy()
    p = np.zeros_like(Y)
    q = np.zeros_like(Y)
    for _ in range(iters):
        # A: PSD part, batched over (m,nb)
        Yt = Y + p
        w, U = np.linalg.eigh(0.5 * (Yt + np.swapaxes(Yt, -1, -2)))
        w = np.maximum(w, 0.0)
        Yn = np.einsum('...ij,...j,...kj->...ik', U, w, U.conj())
        p = Yt - Yn
        # B: sum_b <= I, batched over m
        Yt2 = Yn + q
        S = Yt2.sum(axis=1)
        ws, Us = np.linalg.eigh(0.5 * (S + np.swapaxes(S, -1, -2)))
        ws = np.maximum(ws - 1.0, 0.0)
        E = np.einsum('...ij,...j,...kj->...ik', Us, ws, Us.conj())
        Y = Yt2 - E[:, None, :, :] / nb
        q = Yt2 - Y
    return Y


def P_grad(X, nbr):
    m, nb, d, _ = X.shape
    Xf = X.reshape(m * nb, d, d)
    G = np.zeros_like(Xf)
    P = 0.0
    for p, qs in enumerate(nbr):
        if qs:
            S = Xf[qs].sum(axis=0)
            G[p] = S
            P += 0.5 * float(np.trace(Xf[p] @ S))
    return max(P, 0.0), G.reshape(m, nb, d, d)


def F_grad(X, nbr, d, target, mu):
    tr = float(np.einsum('ibxx->', X))
    P, G = P_grad(X, nbr)
    deficit = max(0.0, d * target - tr)
    F = P + mu * deficit * deficit
    G = G - (2.0 * mu * deficit) * np.eye(d)[None, None, :, :]
    return F, G, {"P": P, "T": tr / d, "tr": tr, "deficit": deficit}


def run(X0, d, target, mu, iters=200, inner=12, verbose=False):
    m, nb, _, _ = X0.shape
    nbr = conf_pairs(m, nb)
    I = np.eye(d)
    X = proj_C_batch(X0.copy(), iters=30)
    F, G, st = F_grad(X, nbr, d, target, mu)
    eta = 0.05
    bestP = {"P": st["P"], "T": st["T"], "X": X.copy()}
    best_high = None
    for it in range(iters):
        Gnorm2 = float(np.sum(G * G))
        if Gnorm2 < 1e-22:
            break
        step = eta
        accepted = False
        Y = X
        for _ in range(14):
            Y = proj_C_batch(X - step * G, iters=inner)
            Fn, Gn, stn = F_grad(Y, nbr, d, target, mu)
            if Fn <= F - 1e-4 * step * Gnorm2 + 1e-15:
                accepted = True
                break
            step *= 0.5
        if not accepted:
            break
        X, F, G, st = Y, Fn, Gn, stn
        eta = min(0.2, step * 1.2)
        if st["P"] < bestP["P"]:
            bestP = {"P": st["P"], "T": st["T"], "X": X.copy()}
        if st["T"] >= target and (best_high is None or st["P"] < best_high["P"]):
            best_high = {"P": st["P"], "T": st["T"]}
        if verbose and it % 50 == 0:
            print(f"    it={it} F={F:.4e} P={st['P']:.3e} T={st['T']:.6f} eta={eta:.2e}", flush=True)
    return {"F": float(F), "P": float(st["P"]), "T": float(st["T"]),
            "bestP": {"P": float(bestP["P"]), "T": float(bestP["T"])},
            "best_high_T": best_high}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, nargs="+", default=[4, 5, 6, 7, 8])
    ap.add_argument("--target", type=float, default=3.02)
    ap.add_argument("--mu", type=float, default=200.0)
    ap.add_argument("--iters", type=int, default=180)
    ap.add_argument("--inner", type=int, default=12)
    ap.add_argument("--out", default="r2_pg.json")
    ap.add_argument("--max_seeds_per_d", type=int, default=3)
    args = ap.parse_args()
    sd = np.load(OUT / "seeds_r2.npz")
    meta = json.load(open(OUT / "seeds_r2_meta.json"))
    res = []
    for d in args.d:
        keys = [k for k in sd.files if meta[k]["d"] == d]
        # prefer the non-classical structural seeds first
        pref = sorted(keys, key=lambda k: (0 if ("w19" in k or "w20" in k or "eqproj" in k) else 1, k))
        rng = np.random.default_rng(555 + d)
        Xrand = rng.normal(scale=0.2, size=(11, 7, d, d))
        Xrand = proj_C_batch(Xrand, iters=30)
        jobs = [(k, sd[k]) for k in pref[:args.max_seeds_per_d]]
        jobs.append(("random", Xrand))
        for name, X0 in jobs:
            t = time.time()
            r = run(X0, d, args.target, args.mu, iters=args.iters, inner=args.inner)
            r.update({"d": d, "seed": name, "seconds": time.time() - t,
                      "target": args.target})
            res.append(r)
            print(f"d={d} {name}: T={r['T']:.6f} P={r['P']:.3e} bestP={r['bestP']['P']:.3e} "
                  f"high={r['best_high_T']} ({r['seconds']:.1f}s)", flush=True)
            with open(OUT / args.out, "w") as f:
                json.dump(res, f, indent=2)


if __name__ == "__main__":
    main()
