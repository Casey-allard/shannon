#!/usr/bin/env python3
"""Wedge D / D2' K2-K4 : numerical UPPER estimates of the l_p Birkhoff-James umbrella number

    theta_p(G) = min_{N, c, u} max_i |[c,u_i]|^{-r},   r = max(p, q),
    s.t. ||u_i||_p = ||c||_p = 1,  [u_i,u_j] = [u_j,u_i] = 0  for non-adjacent i != j.

Any feasible representation gives an upper estimate of theta_p (min).  If Bessel_r held,
theta_p would be a sound ⊠-submultiplicative upper bound on Theta (tensor-closed by [a⊗b,c⊗e]=[a,c][b,e]).
At p = 2 this is Lovasz theta (sanity check).  We also record s(p) = max min_i [c,u_i] to measure
the kink slope s'(2)/s(2) (threshold 0.30 for C_7, 0.201 forced for C_5 if sound).
Run:  PYTHONDONTWRITEBYTECODE=1 python3 d2_theta_p.py
"""
import sys, json, time
import numpy as np
from scipy.optimize import minimize


def J(x, p):
    return np.sign(x) * np.abs(x) ** (p - 1)


def unit(x, p):
    return x / np.sum(np.abs(x) ** p) ** (1.0 / p)


def cycle(n):
    return {(i, (i + 1) % n) for i in range(n)} | {((i + 1) % n, i) for i in range(n)}


def graphs():
    G = {}
    G["C5"] = (5, cycle(5))
    G["C7"] = (7, cycle(7))
    c7 = cycle(7)
    G["C7c"] = (7, {(i, j) for i in range(7) for j in range(7) if i != j and (i, j) not in c7})
    for k in (3, 4):
        E = {(0, j) for j in range(1, k + 1)} | {(j, 0) for j in range(1, k + 1)}
        G["K1_%d" % k] = (k + 1, E)
    return G


def theta_p(n, E, p, N, restarts, seed, r=None):
    q = p / (p - 1)
    if r is None:
        r = max(p, q)
    NE = [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in E]
    rng = np.random.default_rng(seed)

    def unpack(z):
        U = np.array([unit(u, p) for u in z[: n * N].reshape(n, N)])
        c = unit(z[n * N: n * N + N], p)
        return U, c, z[-1]

    def obj(z):
        return -z[-1]

    def ineq(z):
        U, c, t = unpack(z)
        B = np.array([J(u, p) for u in U])
        return B @ c - t

    def eq(z):
        U, c, t = unpack(z)
        B = np.array([J(u, p) for u in U])
        out = []
        for i, j in NE:
            out.append(U[i] @ B[j])
            out.append(U[j] @ B[i])
        return np.array(out) if out else np.zeros(1)

    best_s, best_rep = 0.0, None
    for _ in range(restarts):
        z0 = np.concatenate([rng.standard_normal(n * N + N), [0.1]])
        try:
            res = minimize(obj, z0, method="SLSQP",
                           constraints=[{"type": "ineq", "fun": ineq}, {"type": "eq", "fun": eq}],
                           options={"maxiter": 1500, "ftol": 1e-13})
        except Exception:
            continue
        U, c, t = unpack(res.x)
        if np.max(np.abs(eq(res.x))) > 1e-8:
            continue
        B = np.array([J(u, p) for u in U])
        s = float(np.min(B @ c))
        if s > best_s:
            best_s, best_rep = s, (U, c)
    return best_s, (best_s ** (-r) if best_s > 0 else float("inf")), best_rep


if __name__ == "__main__":
    quick = "--quick" in sys.argv
    t0 = time.time()
    G = graphs()
    ps = [1.5, 1.9, 1.95, 2.0, 2.05, 2.1, 2.2, 3.0, 4.0]
    lov = {"C5": 5 ** 0.5, "C7": 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7)),
           "C7c": (1 + 1 / np.cos(np.pi / 7)), "K1_3": 3, "K1_4": 4}
    out = []
    for name, (n, E) in G.items():
        for p in ps:
            Ns = [3, n] if name.startswith("C") else [n]
            best = (0, float("inf"), None, None)
            for N in sorted(set(Ns)):
                s, th, rep = theta_p(n, E, p, N, restarts=(6 if quick else 25), seed=int(100 * p) + N)
                if th < best[1]:
                    best = (s, th, rep, N)
            r = max(p, p / (p - 1))
            row = dict(graph=name, p=p, r=r, N=best[3], s=best[0], theta_p_upper=best[1], lovasz=float(lov[name]),
                       rep=None if best[2] is None else dict(U=best[2][0].tolist(), c=best[2][1].tolist()))
            out.append(row)
            print("%-5s p=%.2f r=%.3f N=%s  s=%.6f  theta_p<=%.6f   (lovasz %.6f)  ratio %.5f" % (
                name, p, r, best[3], best[0], best[1], lov[name], best[1] / lov[name]), flush=True)
    # kink slope at p=2 from symmetric differences of ln s
    slopes = {}
    for name in G:
        d = {row["p"]: row["s"] for row in out if row["graph"] == name}
        if d.get(2.05) and d.get(1.95) and d.get(2.0):
            slopes[name] = (np.log(d[2.05]) - np.log(d[1.95])) / 0.1
    print("d ln s / dp at p=2:", slopes)
    with open(__file__.replace(".py", "_out.json"), "w") as fh:
        json.dump(dict(rows=out, kink_slopes=slopes, elapsed_s=time.time() - t0), fh, indent=1)
    print("elapsed %.1fs" % (time.time() - t0))
