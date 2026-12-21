#!/usr/bin/env python3
"""Scale-invariant ratio search for strip-local PSD-effect counterexamples.

The 'sum_b X_i^b <= I' constraint is handled exactly by scaling:
for any X with orthogonality Tr(X_p X_q)=0 for all confusable pairs p,q,
the optimal scaling is s = 1 / max_i lambda_max(A_i), A_i = sum_b X_i^b,
giving T = tr(X) / (d * max_i lambda_max(A_i)).
We therefore maximise the scale-invariant ratio

    f(X) = tr(X) / (d * max_i lambda_max(A_i))

subject to the orthogonality penalty g(X) = sum_{conf pairs} Tr(X_p X_q) / tr(X)^2 -> 0.

Loss: L = -f(X) + lam * g(X)   (both scale invariant).
X_i^b = V_i^b V_i^b^dagger (real factors by default; complex supported).
"""
import json, time, sys
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

sys.path.insert(0, str(Path(__file__).resolve().parent))
from psd_lib import conf_pairs, diagnostics

OUT = Path(__file__).resolve().parent.parent / "outputs"
OUT.mkdir(exist_ok=True)


class RatioObjective:
    def __init__(self, d, m=11, nb=7, complex_=False):
        self.d, self.m, self.nb = d, m, nb
        self.complex_ = complex_
        self.nbr = conf_pairs(m, nb)

    def unpack(self, v):
        if self.complex_:
            n = v.size // 2
            return (v[:n] + 1j * v[n:]).reshape(self.m, self.nb, self.d, self.d)
        return v.reshape(self.m, self.nb, self.d, self.d)

    def pack(self, V):
        if self.complex_:
            return np.concatenate([V.real.ravel(), V.imag.ravel()])
        return V.ravel()

    def value_grad(self, v, lam, return_parts=False):
        V = self.unpack(v)
        X = np.einsum('ibxy,ibzy->ibxz', V, V.conj())
        m, nb, d = self.m, self.nb, self.d
        tr = float(np.real(np.einsum('ibxx->', X)))
        if tr <= 1e-300:
            return (1e6, np.zeros_like(v)) if not return_parts else (1e6, np.zeros_like(v), {})
        # orthogonality penalty + gradient
        Xf = X.reshape(m * nb, d, d)
        Gorth = np.zeros((m * nb, d, d), dtype=X.dtype)
        Po = 0.0
        for p, qs in enumerate(self.nbr):
            if qs:
                S = Xf[qs].sum(axis=0)
                Gorth[p] = S
                Po += 0.5 * float(np.real(np.trace(Xf[p] @ S)))
        Po = max(Po, 0.0)
        # message sums and max eigenvalue
        A = X.sum(axis=1)
        evals = np.linalg.eigvalsh(A)
        i_star = int(np.argmax(evals[:, -1]))
        M = float(evals[i_star, -1])
        if M <= 1e-300:
            return (1e6, np.zeros_like(v)) if not return_parts else (1e6, np.zeros_like(v), {})
        w, U = np.linalg.eigh(0.5 * (A[i_star] + A[i_star].conj().T))
        u = U[:, -1]
        uu = np.outer(u, u.conj())
        f = tr / (d * M)
        g = Po / (tr * tr)
        # dL/dX
        GX = np.empty_like(X)
        GX[:, :, :, :] = -np.eye(d) / (d * M)
        GX[i_star] += (tr / (d * M * M)) * uu
        GX += lam * (Gorth.reshape(m, nb, d, d) / (tr * tr)
                     - 2.0 * Po * np.eye(d)[None, None, :, :] / (tr ** 3))
        # dX = dV V^dag + V dV^dag ; gradient wrt V is 2 GX V
        GV = 2.0 * np.einsum('ibxz,ibzy->ibxy', GX, V)
        L = -f + lam * g
        gv = self.pack(GV) if self.complex_ else GV.real.ravel()
        parts = {"f": f, "g": g, "tr": tr, "M": M, "Po": Po}
        if return_parts:
            return L, gv, parts
        return L, gv

    def run(self, V0, lam=10.0, maxiter=300, xtol=1e-12):
        v0 = self.pack(V0)
        res = minimize(lambda v: self.value_grad(v, lam), v0, jac=True,
                       method='L-BFGS-B', options={'maxiter': maxiter, 'ftol': 1e-15,
                                                   'gtol': 1e-10, 'maxls': 50})
        V = self.unpack(res.x)
        L, _, parts = self.value_grad(res.x, lam, return_parts=True)
        return V, parts, res


def eval_candidate(V0, d, m=11, nb=7, complex_=False, lams=(1.0, 10.0, 100.0, 1000.0, 1e4),
                   maxiter=300, verbose=False):
    obj = RatioObjective(d, m, nb, complex_)
    V = V0.copy()
    best = None
    hist = []
    for lam in lams:
        V, parts, res = obj.run(V, lam=lam, maxiter=maxiter)
        f, g = parts['f'], parts['g']
        hist.append({"lam": lam, "f": f, "g": g, "nit": int(res.nit)})
        if 0 < f and (best is None or (g < best[1])):
            best = (f, g, V.copy())
        if verbose:
            print(f"  lam={lam:g} f={f:.6f} g={g:.3e} nit={res.nit}", flush=True)
    X = np.einsum('ibxy,ibzy->ibxz', best[2], best[2].conj())
    diag_ = diagnostics(X)
    # rescale to sum<=I exactly
    A = X.sum(axis=1)
    M = max(float(np.linalg.eigvalsh(0.5 * (a + a.conj().T))[-1]) for a in A)
    Xs = X / M
    ds = diagnostics(Xs)
    return {"best_f": float(best[0]), "best_g": float(best[1]),
            "rescaled_T": float(np.real(np.einsum('ibxx->', Xs)) / d),
            "rescaled_diag": ds, "history": hist,
            "lam_used": hist[-1]['lam']}


def starts(d, m=11, nb=7, seed=0):
    g = np.random.default_rng(seed)
    out = {}
    # classical + perturbation: 3 messages on columns 0,2,4
    V = np.zeros((m, nb, d, d))
    for i, b in enumerate((0, 2, 4)):
        V[i, b] = np.eye(d)
    out['classical_noise_0.05'] = V + g.normal(scale=0.05, size=V.shape)
    out['classical_noise_0.2'] = V + g.normal(scale=0.2, size=V.shape)
    # random full factors
    for s in (0.1, 0.3, 0.7):
        out[f'random_full_{s}'] = g.normal(scale=s, size=(m, nb, d, d))
    # random low rank factor (rank 1), zero-padded to square factor
    for r in (1, 2, 3):
        Vr = np.zeros((m, nb, d, d))
        Vr[..., :r] = g.normal(scale=0.5, size=(m, nb, d, r))
        out[f'random_rank{r}'] = Vr
    return out


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, nargs="+", default=[4, 5, 6, 7, 8])
    ap.add_argument("--seeds", type=int, default=2)
    ap.add_argument("--maxiter", type=int, default=250)
    ap.add_argument("--complex", action="store_true")
    ap.add_argument("--out", default="ratio_search.json")
    args = ap.parse_args()
    allres = []
    for d in args.d:
        for seed in range(args.seeds):
            st = starts(d, seed=1000 * seed + 17 * d)
            for name, V0 in st.items():
                t = time.time()
                r = eval_candidate(V0, d, maxiter=args.maxiter,
                                   complex_=getattr(args, 'complex', False))
                r.update({"d": d, "seed": seed, "start": name,
                          "complex": getattr(args, 'complex', False),
                          "seconds": time.time() - t})
                allres.append(r)
                print(f"d={d} seed={seed} {name}: f={r['best_f']:.6f} g={r['best_g']:.3e} "
                      f"Tresc={r['rescaled_T']:.6f} viol={r['rescaled_diag']['orthogonality_max_eig']:.3e} "
                      f"({r['seconds']:.1f}s)", flush=True)
                with open(OUT / args.out, "w") as fh:
                    json.dump(allres, fh, indent=2)
