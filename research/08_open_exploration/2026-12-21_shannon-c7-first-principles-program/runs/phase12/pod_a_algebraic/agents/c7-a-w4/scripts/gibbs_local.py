#!/usr/bin/env python3
"""Phase 12: Gibbs variational dual with local potentials over P_n at u1.

For potential phi (a vector in R^{7^n}), define
    logZ(phi) = log sum_x exp(phi(x))
    h_P(phi)  = max_{p in P_n} E_p phi       (linear program over P_n)
    U(phi)    = logZ(phi) - h_P(phi).
Then for every phi (finite), H(p*) <= U(phi) for the inner maximizer p*,
so U(phi) is an UPPER bound on min_{p in P_n} H(p).  inf over ALL phi equals
min H.  A local phi with U(phi) < ln49 yields an explicit counterexample p*
with H(p*) < ln49.  Values >= ln49 do not prove the entropy floor.

P_n = {p in Delta_{7^n}: Fourier p_hat(xi)=0 for all xi in B^n minus {0}},
B={0,1,2,5,6} (u1 kernel/face).
"""
import itertools
import json
import math
import os
import sys
import numpy as np
from scipy.optimize import linprog, minimize
from scipy.special import logsumexp

OUT = sys.argv[1] if len(sys.argv) > 1 else None
U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
B = [0, 1, 2, 5, 6]


def build_P(n):
    states = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)
    N = len(states)
    rows = [np.ones(N)]  # sum p = 1
    b = [1.0]
    # Fourier vanish on B^n \ {0}: Re and Im constraints for each mode
    modes = [m for m in itertools.product(B, repeat=n) if any(m)]
    for m in modes:
        phase = states @ np.array(m, dtype=np.int64)
        rows.append(np.cos(2 * np.pi * phase / 7.0))
        rows.append(np.sin(2 * np.pi * phase / 7.0))
        b.append(0.0); b.append(0.0)
    A_eq = np.array(rows)
    b_eq = np.array(b)
    # remove dependent rows via SVD? keep all (HiGHS handles); verify p_H feasibility
    return states, A_eq, b_eq


def logZ(phi):
    return float(logsumexp(phi))


def softmax(phi):
    return np.exp(phi - logsumexp(phi))


def hP(phi, A_eq, b_eq):
    res = linprog(-phi, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError("inner LP failed: " + res.message)
    return float(-res.fun), res.x


def feature_bases(states, n):
    N = len(states)
    bases = {}
    # translation-invariant 1-body: sum_i g(x_i), g(0)=0, g(v),v=1..6
    cols = []
    names = []
    for v in range(1, 7):
        cols.append(np.sum(states == v, axis=1).astype(float))
        names.append(("ti1", v))
    bases["ti1"] = (np.array(cols).T, names)
    # ti2: + sum_{i<j} h((x_i-x_j)%7), h(0)=0, h(d),d=1..6
    cols2 = [c for c in cols]
    names2 = list(names)
    for i in range(n):
        for j in range(i + 1, n):
            d = (states[:, i] - states[:, j]) % 7
            for v in range(1, 7):
                cols2.append((d == v).astype(float))
                names2.append(("ti2", i, j, v))
    bases["ti2"] = (np.array(cols2).T, names2)
    if n == 3:
        # ti3: + k(x0-x1,x0-x2) for (a,b)!=(0,0)
        cols3 = [c for c in cols2]
        names3 = list(names2)
        d01 = (states[:, 0] - states[:, 1]) % 7
        d02 = (states[:, 0] - states[:, 2]) % 7
        for a in range(7):
            for b in range(7):
                if a == 0 and b == 0:
                    continue
                cols3.append(((d01 == a) & (d02 == b)).astype(float))
                names3.append(("ti3", a, b))
        bases["ti3"] = (np.array(cols3).T, names3)
    # non-invariant 1-body: g_i(x_i), i=0..n-1, g_i(0)=0 (sum over v=1..6)
    colsNI = []
    namesNI = []
    for i in range(n):
        for v in range(1, 7):
            colsNI.append((states[:, i] == v).astype(float))
            namesNI.append(("ni1", i, v))
    bases["noninv1"] = (np.array(colsNI).T, namesNI)
    # non-invariant 2-body: noninv1 + pair functions h_{ij}(x_i,x_j) on (u,v)!=(0,0)
    colsNI2 = [c for c in colsNI]
    namesNI2 = list(namesNI)
    for i in range(n):
        for j in range(i + 1, n):
            for u in range(7):
                for v in range(7):
                    if u == 0 and v == 0:
                        continue
                    colsNI2.append(((states[:, i] == u) & (states[:, j] == v)).astype(float))
                    namesNI2.append(("ni2", i, j, u, v))
    bases["noninv2"] = (np.array(colsNI2).T, namesNI2)
    # hyperplane indicator potential (n=3 only): 1_{x0+2x1+3x2=0}
    if n == 3:
        colsH = [((states[:, 0] + 2 * states[:, 1] + 3 * states[:, 2]) % 7 == 0).astype(float)]
        bases["Hindicator"] = (np.array(colsH).T, [("Hindicator",)])
    # full arbitrary potential (finite; all states) -- benchmark
    bases["full"] = (np.eye(N), [("full", i) for i in range(N)])
    return bases


def optimize_model(F, A_eq, b_eq, n_starts=4, seed=1, maxiter=400):
    rng = np.random.default_rng(seed)
    npar = F.shape[1]

    def fg(theta):
        phi = F @ theta
        q = softmax(phi)
        hv, pstar = hP(phi, A_eq, b_eq)
        U = logZ(phi) - hv
        grad = F.T @ (q - pstar)
        return U, grad

    best = (np.inf, None, None)
    starts = [np.zeros(npar)]
    for _ in range(n_starts - 1):
        starts.append(rng.normal(size=npar) * rng.choice([0.1, 0.5, 1.5]))
    for x0 in starts:
        r = minimize(lambda th: fg(th), x0, jac=True, method="L-BFGS-B",
                     options=dict(maxiter=maxiter, ftol=1e-14, gtol=1e-10))
        U, g = fg(r.x)
        if U < best[0]:
            best = (U, r.x.copy(), r)
    U, theta, r = best
    phi = F @ theta
    q = softmax(phi)
    hv, pstar = hP(phi, A_eq, b_eq)
    Hp = float(-np.sum(pstar[pstar > 1e-300] * np.log(pstar[pstar > 1e-300])))
    return dict(U=float(U), logZ=logZ(phi), hP=float(hv),
                pstar_entropy=Hp, pstar_norm2=float(pstar @ pstar),
                support=int(np.sum(pstar > 1e-10)), converged=bool(r.success),
                nit=int(r.nit), npar=npar), theta, pstar


def main():
    res = {"U1": U1, "theta": THETA, "ln49": math.log(49), "ln343": math.log(343)}
    for n in [2, 3]:
        print(f"\n=== n={n} ===", flush=True)
        states, A_eq, b_eq = build_P(n)
        bases = feature_bases(states, n)
        # verify known feasible points satisfy constraints
        pm = np.ones(7 ** n) / (7 ** n)
        res[f"n{n}_uniform_residual"] = float(np.max(np.abs(A_eq @ pm - b_eq)))
        if n == 3:
            mask = (states[:, 0] + 2 * states[:, 1] + 3 * states[:, 2]) % 7 == 0
            pH = mask.astype(float) / mask.sum()
            res["n3_pH_residual"] = float(np.max(np.abs(A_eq @ pH - b_eq)))
            # logZ etc of exact hyperplane potential idea
        outn = {}
        for name in ["ti1", "ti2", "ti3" if n == 3 else "ti2",
                     "noninv1", "Hindicator" if n == 3 else "ti1",
                     "noninv2"]:
            if name in outn:
                continue
            F, names = bases[name]
            r, theta, pstar = optimize_model(F, A_eq, b_eq,
                                             n_starts=3 if name == "noninv2" else 4,
                                             seed=10 * n + len(name), maxiter=250 if name == "noninv2" else 400)
            # compute metric of counterexample candidate pstar if U<ln49
            r["counterexample_if_U_lt_ln49"] = bool(r["U"] < math.log(49) - 1e-10)
            outn[name] = r
            print(f"n={n} {name}: npar={r['npar']} U={r['U']:.8f} (ln49={math.log(49):.8f}) "
                  f"pstar_H={r['pstar_entropy']:.6f} supp={r['support']} nit={r['nit']}", flush=True)
        res[f"n{n}"] = outn
    # explicit hyperplane indicator sweep n=3 (non-invariant order-3 local potential)
    states, A_eq, b_eq = build_P(3)
    mask = (states[:, 0] + 2 * states[:, 1] + 3 * states[:, 2]) % 7 == 0
    if True:
        sweep = []
        for alpha in [0.0, 0.5, 1.0, 2.0, 4.0, 6.0, 8.0, 12.0]:
            phi = alpha * mask.astype(float)
            hv, pstar = hP(phi, A_eq, b_eq)
            U = logZ(phi) - hv
            sweep.append(dict(alpha=alpha, U=U, hP=hv, logZ=logZ(phi),
                              pstar_entropy=float(-np.sum(pstar[pstar > 1e-300] * np.log(pstar[pstar > 1e-300])))))
        res["n3_Hindicator_sweep"] = sweep
        print("\nH indicator sweep:")
        for row in sweep:
            print(row)
    with open(OUT or "phase12_gibbs.json", "w") as f:
        json.dump(res, f, indent=1)
    print("DONE")


if __name__ == "__main__":
    main()
