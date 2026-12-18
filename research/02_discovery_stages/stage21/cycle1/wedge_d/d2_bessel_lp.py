#!/usr/bin/env python3
"""Wedge D / D2' : Bessel_r test for symmetric Birkhoff-James orthonormal systems in l_p^N.

Semi-inner product (unit y):  [x, y] = sum_k x_k * sgn(y_k)|y_k|^{p-1}  =  <x, J(y)>.
Bessel_r(p):  sum_s |[c, u_s]|^r <= ||c||_p^r  for every system {u_s} of unit vectors with
              [u_s,u_t] = [u_t,u_s] = 0 (s != t).
Necessity (blackboard, #418/#424): r >= max(p, q).  We test r = max(p,q).

K0: Wall-26 3D pair x1 = 2^{-1/p}(1,1,0), x2 = (2+a^p)^{-1/p}(1,-1,a).
K1: adversarial SLSQP search over N <= 6, m <= N.
Run:  PYTHONDONTWRITEBYTECODE=1 python3 d2_bessel_lp.py [--quick]
"""
import sys, json, time
import numpy as np
from scipy.optimize import minimize

RNG = np.random.default_rng(20261207)


def J(x, p):
    return np.sign(x) * np.abs(x) ** (p - 1)


def normp(x, p):
    return np.sum(np.abs(x) ** p) ** (1.0 / p)


def unit(x, p):
    return x / normp(x, p)


def sip(x, y, p):
    """[x, y] for arbitrary y (normalised semi-inner product, homogeneous deg 1 in x, y)."""
    ny = normp(y, p)
    return np.dot(x, J(y, p)) / ny ** (p - 1) * 1.0


def bessel_max_c(U, p, r, restarts=60):
    """max over ||c||_p = 1 of sum_s |[c,u_s]|^r  (U rows unit in l_p)."""
    B = np.array([J(u, p) for u in U])  # [c,u_s] = <c, B_s>
    N = U.shape[1]

    def f(z):
        c = unit(z, p)
        return -np.sum(np.abs(B @ c) ** r)

    best = 0.0
    cands = [np.eye(N)[i] for i in range(N)] + [U[s] for s in range(len(U))]
    cands += [RNG.standard_normal(N) for _ in range(restarts)]
    for z0 in cands:
        res = minimize(f, z0 + 1e-9, method="Nelder-Mead" if N <= 3 else "BFGS",
                       options={"maxiter": 4000, "xatol": 1e-12, "fatol": 1e-14} if N <= 3 else {"maxiter": 2000})
        best = max(best, -res.fun)
    return best


def k0(ps, avals):
    out = []
    for p in ps:
        q = p / (p - 1)
        r = max(p, q)
        for a in avals:
            x1 = unit(np.array([1.0, 1.0, 0.0]), p)
            x2 = unit(np.array([1.0, -1.0, a]), p)
            o12, o21 = sip(x1, x2, p), sip(x2, x1, p)
            U = np.vstack([x1, x2])
            val = bessel_max_c(U, p, r)
            val2 = bessel_max_c(U, p, 2.0)  # exponent-2 form (Wall 26 style) for comparison
            out.append(dict(p=p, a=a, r=r, orth=(float(o12), float(o21)), bessel_r=val, bessel_2=val2))
    return out


def adversarial(p, N, m, r, restarts, seed):
    """maximise sum_s |[c,u_s]|^r subject to symmetric BJ orthogonality; vectors normalised inside."""
    rng = np.random.default_rng(seed)
    nv = m * N + N

    def unpack(z):
        U = z[: m * N].reshape(m, N)
        U = np.array([unit(u, p) for u in U])
        c = unit(z[m * N:], p)
        return U, c

    def obj(z):
        U, c = unpack(z)
        B = np.array([J(u, p) for u in U])
        return -np.sum(np.abs(B @ c) ** r)

    def cons(z):
        U, _ = unpack(z)
        B = np.array([J(u, p) for u in U])
        G = U @ B.T  # G[s,t] = <u_s, J u_t> = [u_s,u_t]
        return np.array([G[s, t] for s in range(m) for t in range(m) if s != t])

    best, bestsys = 0.0, None
    for _ in range(restarts):
        z0 = rng.standard_normal(nv)
        try:
            res = minimize(obj, z0, method="SLSQP", constraints=[{"type": "eq", "fun": cons}],
                           options={"maxiter": 600, "ftol": 1e-12})
        except Exception:
            continue
        if not res.success:
            continue
        viol = np.max(np.abs(cons(res.x))) if m > 1 else 0.0
        if viol > 1e-8:
            continue
        U, c = unpack(res.x)
        # polish: exact max over c for this system
        val = bessel_max_c(U, p, r, restarts=20)
        if val > best:
            best, bestsys = val, (U.copy(), viol)
    return best, bestsys


def critical_r(U, p, lo, hi=12.0):
    """smallest r with max_c sum|[c,u]|^r <= 1 (bisection; monotone decreasing in r)."""
    if bessel_max_c(U, p, hi, 30) > 1 + 1e-9:
        return float("inf")
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if bessel_max_c(U, p, mid, 30) > 1 + 1e-9:
            lo = mid
        else:
            hi = mid
    return hi


if __name__ == "__main__":
    quick = "--quick" in sys.argv
    t0 = time.time()
    ps = [1.5, 1.95, 2.05, 2.2, 3.0, 4.0]
    res = {"k0": k0(ps, [0.5, 1.0, 2.0, 3.0, 5.0])}
    print("K0 (Wall-26 3D pair):")
    for row in res["k0"]:
        print("  p=%.2f a=%.1f r=%.3f orth=(%.1e,%.1e)  max_c sum|[c,x]|^r = %.6f   [exp-2 form %.6f]" % (
            row["p"], row["a"], row["r"], *row["orth"], row["bessel_r"], row["bessel_2"]))
    res["k1"] = []
    print("K1 (adversarial SLSQP, symmetric BJ-orthonormal systems):", flush=True)
    for p in ps:
        q = p / (p - 1)
        r = max(p, q)
        for N in ([3, 4] if quick else [3, 4, 5, 6]):
            for m in sorted({2, N - 1, N}):
                best, sysinfo = adversarial(p, N, m, r, restarts=(8 if quick else 30), seed=int(1000 * p) + 10 * N + m)
                rc = None
                if sysinfo is not None and best > 1 + 1e-7:
                    rc = critical_r(sysinfo[0], p, r)
                row = dict(p=p, N=N, m=m, r=r, max_bessel=best, critical_r=rc,
                           U=None if sysinfo is None else sysinfo[0].tolist())
                res["k1"].append(row)
                print("  p=%.2f N=%d m=%d r=%.3f  max sum = %.6f %s" % (
                    p, N, m, r, best, "" if rc is None else "VIOLATION, r*>=%.4f" % rc), flush=True)
    res["elapsed_s"] = time.time() - t0
    with open(__file__.replace(".py", "_out.json"), "w") as fh:
        json.dump(res, fh, indent=1)
    print("elapsed %.1fs" % res["elapsed_s"])
