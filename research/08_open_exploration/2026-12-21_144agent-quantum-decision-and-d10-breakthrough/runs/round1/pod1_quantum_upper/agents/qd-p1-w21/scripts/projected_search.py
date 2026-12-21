#!/usr/bin/env python3
"""Projected-gradient feasibility search on the convex strip-effect body.

    C = { (X_i^b) : X_i^b >= 0,  sum_b X_i^b <= I_d  for every message i }.

We minimise, over X in C,

    F(X) = P(X) + mu * max(0, d*target - tr(X))^2,
    P(X) = sum_{confusable pairs p<q} Tr(X_p X_q) >= 0.

P(X)=0 is exactly the orthogonality constraint.  If a point in C with
tr(X) >= d*target and P(X)=0 is found, it is a certified-feasible
(T = tr/d > target) input to the interval/rational verification stage.
Projection onto C is computed per message by Dykstra's algorithm between
{X_b >= 0} and {sum_b X_b <= I}.
"""
import json, time, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from psd_lib import conf_pairs, diagnostics

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(exist_ok=True)


def proj_psd(Y):
    w, U = np.linalg.eigh(0.5 * (Y + Y.conj().T))
    w = np.maximum(w, 0.0)
    return (U * w) @ U.conj().T


def proj_sum(Y, I):
    """Project tuple Y (nb,d,d) onto {sum_b X_b <= I}. Closed form."""
    S = Y.sum(axis=0)
    w, U = np.linalg.eigh(0.5 * (S + S.conj().T))
    w = np.maximum(w - 1.0, 0.0)
    E = (U * w) @ U.conj().T
    return Y - E[None, :, :] / Y.shape[0]


def proj_C_msg(Y, I, iters=25):
    """Dykstra projection of a single-message tuple Y onto C_msg."""
    X = Y.copy()
    p = np.zeros_like(Y)
    q = np.zeros_like(Y)
    for _ in range(iters):
        # project onto A: each X_b >= 0
        Yt = X + p
        Xn = np.stack([proj_psd(Yt[b]) for b in range(Y.shape[0])])
        p = Yt - Xn
        # project onto B: sum_b X_b <= I
        Yt = Xn + q
        X = proj_sum(Yt, I)
        q = Yt - X
    return X


def P_grad(X, nbr):
    m, nb, d, _ = X.shape
    Xf = X.reshape(m * nb, d, d)
    G = np.zeros_like(Xf)
    P = 0.0
    for p, qs in enumerate(nbr):
        if qs:
            S = Xf[qs].sum(axis=0)
            G[p] = S
            P += 0.5 * float(np.real(np.trace(Xf[p] @ S)))
    return max(P, 0.0), G.reshape(m, nb, d, d)


def F_and_grad(X, nbr, d, target, mu):
    tr = float(np.real(np.einsum('ibxx->', X)))
    P, G = P_grad(X, nbr)
    deficit = max(0.0, d * target - tr)
    F = P + mu * deficit * deficit
    G = G.copy()
    G -= (2.0 * mu * deficit) * np.eye(d)[None, None, :, :]
    return F, G, {"P": P, "tr": tr, "T": tr / d, "deficit": deficit}


def project_C(X, I, iters=25):
    m = X.shape[0]
    return np.stack([proj_C_msg(X[i], I, iters=iters) for i in range(m)])


def random_C(d, m=11, nb=7, seed=0, rank=2, scale=1.0):
    g = np.random.default_rng(seed)
    X = np.zeros((m, nb, d, d))
    for i in range(m):
        for b in range(nb):
            A = g.normal(size=(d, rank))
            X[i, b] = A @ A.T
    X *= scale / max(1e-12, float(np.max(np.linalg.eigvalsh(X.sum(axis=1)))))
    I = np.eye(d)
    return project_C(X, I)


def run(X0, d, target=3.0, mu=100.0, iters=800, seed=0, verbose=False,
        proj_iters=20):
    m, nb, _, _ = X0.shape
    nbr = conf_pairs(m, nb)
    I = np.eye(d)
    X = project_C(X0.copy(), I, iters=60)
    F, G, st = F_and_grad(X, nbr, d, target, mu)
    rng = np.random.default_rng(seed)
    eta = 0.05
    best = {"F": F, **st}
    Xbest = X.copy()
    for it in range(iters):
        Gnorm = float(np.sqrt(np.sum(G * G)))
        if Gnorm < 1e-15:
            break
        # backtracking projected gradient step
        step = eta
        accepted = False
        for _ in range(12):
            Y = project_C(X - step * G, I, iters=proj_iters)
            Fn, Gn, stn = F_and_grad(Y, nbr, d, target, mu)
            if Fn <= F - 1e-4 * step * Gnorm * Gnorm + 1e-15:
                accepted = True
                break
            step *= 0.5
        if not accepted:
            Y, Fn, Gn, stn = Y, Fn, Gn, stn
        X, F, G, st = Y, Fn, Gn, stn
        eta = min(0.2, step * 1.15)
        if st["P"] < best["P"] or (st["P"] <= best["P"] * 1.001 and st["T"] > best.get("T", 0)):
            best = {"F": F, **st}
            Xbest = X.copy()
        if verbose and it % 100 == 0:
            print(f"  it={it} F={F:.3e} P={st['P']:.3e} T={st['T']:.6f} step={step:.2e}", flush=True)
    # rescale best X to sum<=I exact (already in C); also report normalized diagnostics
    diag = diagnostics(Xbest, nbr)
    # rescale to T exactly target? keep both
    return {"F": float(F), "P": float(st["P"]), "T": float(st["T"]),
            "diag": diag,
            "best": {"F": float(best["F"]), "P": float(best["P"]),
                     "T": float(best["T"])}}, Xbest


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, nargs="+", default=[4])
    ap.add_argument("--target", type=float, default=3.02)
    ap.add_argument("--starts", type=int, default=4)
    ap.add_argument("--iters", type=int, default=500)
    ap.add_argument("--mu", type=float, default=200.0)
    ap.add_argument("--out", default="projected_search.json")
    args = ap.parse_args()
    allres = []
    for d in args.d:
        for s in range(args.starts):
            rng = np.random.default_rng(777 + s + 13 * d)
            # start 1: classical + noise projected
            X0 = np.zeros((11, 7, d, d))
            for i, b in enumerate((0, 2, 4)):
                X0[i, b] = np.eye(d)
            X0 += rng.normal(scale=0.02, size=X0.shape)
            starts = [("classical_noise", X0)]
            starts.append(("random_rank2", random_C(d, seed=1000 * s + d, rank=2)))
            starts.append(("random_rank1", random_C(d, seed=2000 * s + d, rank=1)))
            for tag, Xs in starts:
                t = time.time()
                r, X = run(Xs, d, target=args.target, mu=args.mu,
                           iters=args.iters, seed=s + 1)
                r.update({"d": d, "seed": s, "start": tag,
                          "seconds": time.time() - t, "target": args.target})
                allres.append(r)
                print(f"d={d} s={s} {tag}: T={r['T']:.6f} P={r['P']:.3e} F={r['F']:.3e} "
                      f"orthmax={r['diag']['orthogonality_max_eig']:.2e} ({r['seconds']:.1f}s)", flush=True)
                with open(OUT / args.out, "w") as fh:
                    json.dump(allres, fh, indent=2)


if __name__ == "__main__":
    main()
