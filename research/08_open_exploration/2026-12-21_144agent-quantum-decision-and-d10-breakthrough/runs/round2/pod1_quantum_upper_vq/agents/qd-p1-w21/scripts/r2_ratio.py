#!/usr/bin/env python3
"""Round-2 scale-invariant ratio maximisation for the strip-local PSD problem.

Loss  L(V) = -f(X) + lam * g(X),  X_i^b = V_i^b V_i^{b T}
  f(X) = tr(X) / (d * max_i lambda_max(A_i)),   A_i = sum_b X_i^b
  g(X) = P(X) / tr(X)^2,  P = sum_{conf pairs} Tr(X_p X_q).

Both terms are scale invariant; f is the feasible T after optimal scaling.
Starts include all Round-2 seeds plus random starts.
"""
import json, sys, time, argparse
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
OUT = HERE.parent / "outputs"
sys.path.insert(0, str(HERE))
from psd_lib import conf_pairs

ROOT = HERE.parents[5]


class RatioObjective:
    def __init__(self, d, m=11, nb=7):
        self.d, self.m, self.nb = d, m, nb
        self.nbr = conf_pairs(m, nb)

    def pack(self, V):
        return V.ravel()

    def unpack(self, v):
        return v.reshape(self.m, self.nb, self.d, self.d)

    def value_grad(self, v, lam, return_parts=False):
        V = self.unpack(v)
        X = np.einsum('ibxy,ibzy->ibxz', V, V)
        m, nb, d = self.m, self.nb, self.d
        tr = float(np.einsum('ibxx->', X))
        if tr <= 1e-300:
            return (1e6, np.zeros_like(v)) if not return_parts else (1e6, np.zeros_like(v), {})
        Xf = X.reshape(m * nb, d, d)
        Gorth = np.zeros((m * nb, d, d))
        Po = 0.0
        for p, qs in enumerate(self.nbr):
            if qs:
                S = Xf[qs].sum(axis=0)
                Gorth[p] = S
                Po += 0.5 * float(np.trace(Xf[p] @ S))
        Po = max(Po, 0.0)
        A = X.sum(axis=1)
        evals = np.linalg.eigvalsh(A)
        i_star = int(np.argmax(evals[:, -1]))
        M = float(evals[i_star, -1])
        if M <= 1e-300:
            return (1e6, np.zeros_like(v)) if not return_parts else (1e6, np.zeros_like(v), {})
        w, U = np.linalg.eigh(0.5 * (A[i_star] + A[i_star].T))
        u = U[:, -1]
        uu = np.outer(u, u)
        f = tr / (d * M)
        g = Po / (tr * tr)
        GX = np.empty_like(X)
        GX[:, :, :, :] = -np.eye(d) / (d * M)
        GX[i_star] += (tr / (d * M * M)) * uu
        GX += lam * (Gorth.reshape(m, nb, d, d) / (tr * tr)
                     - 2.0 * Po * np.eye(d)[None, None, :, :] / (tr ** 3))
        GV = 2.0 * np.einsum('ibxz,ibzy->ibxy', GX, V)
        L = -f + lam * g
        parts = {"f": f, "g": g, "tr": tr, "M": M, "Po": Po}
        if return_parts:
            return L, GV.ravel(), parts
        return L, GV.ravel()

    def run(self, V0, lams, maxiter=250, verbose=False):
        V = V0.copy()
        hist = []
        for lam in lams:
            res = minimize(lambda v: self.value_grad(v, lam), self.pack(V), jac=True,
                           method='L-BFGS-B',
                           options={'maxiter': maxiter, 'ftol': 1e-15, 'gtol': 1e-10,
                                    'maxls': 40})
            V = self.unpack(res.x)
            L, _, parts = self.value_grad(res.x, lam, return_parts=True)
            hist.append({"lam": lam, "f": parts["f"], "g": parts["g"],
                         "nit": int(res.nit)})
            if verbose:
                print(f"    lam={lam:g} f={parts['f']:.6f} g={parts['g']:.3e} nit={res.nit}",
                      flush=True)
        return V, parts, hist


def factor_from_X(X):
    """X: (m,7,d,d) PSD -> real factor V=(m,7,d,d) with V V^T = X."""
    m, nb, d, _ = X.shape
    V = np.zeros_like(X)
    for i in range(m):
        for b in range(nb):
            A = 0.5 * (X[i, b] + X[i, b].T)
            w, U = np.linalg.eigh(A)
            w = np.maximum(w, 0.0)
            V[i, b] = (U * np.sqrt(w)) @ U.T
    return V


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, nargs="+", default=[4, 5, 6, 7, 8])
    ap.add_argument("--maxiter", type=int, default=180)
    ap.add_argument("--random_starts", type=int, default=2)
    ap.add_argument("--out", default="r2_ratio.json")
    ap.add_argument("--seed_d", type=int, default=None)
    args = ap.parse_args()

    sd = np.load(OUT / "seeds_r2.npz")
    meta = json.load(open(OUT / "seeds_r2_meta.json"))
    allres = []
    for d in args.d:
        obj = RatioObjective(d)
        starts = {}
        for key in sd.files:
            if meta[key]["d"] == d:
                starts[key] = factor_from_X(sd[key])
        rng = np.random.default_rng(12345 + d)
        for k in range(args.random_starts):
            V = rng.normal(scale=0.35, size=(11, 7, d, d))
            # random low rank k+1
            Vr = np.zeros((11, 7, d, d)); r = 1 + k
            Vr[..., :r] = rng.normal(scale=0.5, size=(11, 7, d, r))
            starts[f"random_r{r}_{k}"] = Vr
        if args.seed_d is not None and d != args.seed_d:
            continue
        for name, V0 in starts.items():
            t = time.time()
            # two-stage schedule: moderate then strong penalty
            V, parts, hist = obj.run(V0, lams=[10.0, 100.0, 1000.0, 10000.0],
                                     maxiter=args.maxiter)
            r = {"d": d, "seed": name, "f_final": parts["f"], "g_final": parts["g"],
                 "history": hist, "seconds": time.time() - t}
            # best f over history and stages
            r["best_f"] = max(h["f"] for h in hist)
            r["best_g_at_best_f"] = min((h["g"] for h in hist if h["f"] == r["best_f"]), default=None)
            allres.append(r)
            print(f"d={d} {name}: f={parts['f']:.6f} g={parts['g']:.3e} "
                  f"best_f={r['best_f']:.6f} ({r['seconds']:.1f}s)", flush=True)
            with open(OUT / args.out, "w") as fh:
                json.dump(allres, fh, indent=2)


if __name__ == "__main__":
    main()
