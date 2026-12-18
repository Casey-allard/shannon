#!/usr/bin/env python3
"""Wedge D / D2' : high-quality circulant l_p umbrellas for circulant graphs (C5, C7, C7c, Paley13).

Ansatz (contains the l_2 Lovasz optimum): N = n*b coordinates indexed by Z_n x [b]; cyclic shift S acts on Z_n
(an l_p isometry).  u_i = S^i v, handle c constant on each block.  Then [c,u_i] is the same for all i and
symmetric BJ-orthogonality on non-edges reduces to  [S^j v, v] = 0  for every non-adjacent j != 0 (both signs).
Every solution is an exactly feasible representation, so s found is a rigorous lower bound on s_G(p).
Output: s_G(p) and the exponents e_G(p) = ln Theta(G)/(-ln s_G(p)) (C5, P13 Theta known; C7 gain threshold),
plus e_prod (C7 ⊠ C7c, Theta = 7, product representation).
Run: PYTHONDONTWRITEBYTECODE=1 python3 d2_circulant.py
"""
import json, time, sys
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize

TH7 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
TH7C = 1 + 1 / np.cos(np.pi / 7)


def J(x, p):
    return np.sign(x) * np.abs(x) ** (p - 1)


def conn(name):
    if name == "C5":
        return 5, {1, 4}, np.log(5) / 2
    if name == "C7":
        return 7, {1, 6}, None
    if name == "C7c":
        return 7, {2, 3, 4, 5}, None
    if name == "P13":
        return 13, {(x * x) % 13 for x in range(1, 13)}, np.log(13) / 2
    if name == "C9c":  # not used for bounds; sanity
        return 9, {2, 3, 4, 5, 6, 7}, None
    if name in ("P17", "P29"):
        q = int(name[1:])
        return q, {(x * x) % q for x in range(1, q)}, np.log(q) / 2
    if name.startswith("C") and name[1:].isdigit() and int(name[1:]) % 2 == 0:  # perfect even cycles
        n = int(name[1:])
        return n, {1, n - 1}, np.log(n // 2)
    if name.startswith("E"):  # empty graph on Z_n: circulant Bessel system, Theta = n
        n = int(name[1:])
        return n, set(), np.log(n)
    raise KeyError(name)


def solve(args):
    name, p, b, seed, restarts = args
    n, S, _ = conn(name)
    nonadj = [j for j in range(1, n) if j not in S]
    rng = np.random.default_rng(seed)

    def split(z):
        v = z[: n * b].reshape(n, b)
        v = v / np.sum(np.abs(v) ** p) ** (1 / p)
        cb = z[n * b:]
        cb = cb / (n * np.sum(np.abs(cb) ** p)) ** (1 / p)  # c constant cb[beta] on block beta, ||c||_p = 1
        return v, cb

    def val(z):
        v, cb = split(z)
        return float(np.sum(J(v, p) * cb[None, :]))

    def eqs(z):
        v, _ = split(z)
        Jv = J(v, p)
        return np.array([np.sum(np.roll(v, j, axis=0) * Jv) for j in nonadj])

    best, bestz = -1, None
    for _ in range(restarts):
        z0 = rng.standard_normal(n * b + b)
        try:
            res = minimize(lambda z: -val(z), z0, method="SLSQP", constraints=[{"type": "eq", "fun": eqs}],
                           options={"maxiter": 1000, "ftol": 1e-15})
        except Exception:
            continue
        if np.max(np.abs(eqs(res.x))) < 1e-11 and val(res.x) > best:
            best, bestz = val(res.x), res.x
    if bestz is None:
        return name, p, b, None, None
    v, cb = split(bestz)
    return name, p, b, best, dict(v=v.tolist(), cb=cb.tolist(), resid=float(np.max(np.abs(eqs(bestz)))))


if __name__ == "__main__":
    t0 = time.time()
    ps = [1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 1.95, 2.0, 2.05, 2.1, 2.2, 2.5, 3.0]
    names = ["C5", "C7", "C7c", "P13"]
    tasks = [(nm, p, b, 1000 * b + int(100 * p) + 7 * k, 25) for nm in names for p in ps for b in (1, 2, 3)
             for k in range(2)]
    best = {}
    with Pool(int(sys.argv[1]) if len(sys.argv) > 1 else 16) as pool:
        for nm, p, b, s, info in pool.imap_unordered(solve, tasks):
            if s is not None and s > best.get((nm, p), (-1,))[0]:
                best[(nm, p)] = (s, b, info)
    rows = []
    print("%5s | %8s %8s %8s %8s | %7s %7s %7s %7s %7s | %8s | %s" % (
        "p", "s_C5", "s_C7", "s_C7c", "s_P13", "e_C5", "e_P13", "e_prod", "e_7rec", "e_C7", "window", "naive r"))
    for p in ps:
        s = {nm: best.get((nm, p), (np.nan,))[0] for nm in names}
        a7, a7c = -np.log(s["C7"]), -np.log(s["C7c"])
        e = dict(C5=np.log(5) / 2 / -np.log(s["C5"]), P13=np.log(13) / 2 / -np.log(s["P13"]),
                 prod=np.log(7) / (a7 + a7c), C7rec=np.log(3.258840066218353) / a7)
        eC7 = np.log(TH7) / a7
        lo = np.nanmax(list(e.values()))
        rows.append(dict(p=p, s=s, e=e, e_C7=eC7, e_C7c=np.log(TH7C) / a7c, lower=lo, window=eC7 - lo,
                         blocks={nm: best.get((nm, p), (0, 0))[1] for nm in names}))
        print("%5.2f | %8.6f %8.6f %8.6f %8.6f | %7.4f %7.4f %7.4f %7.4f %7.4f | %+8.4f | %.4f" % (
            p, s["C5"], s["C7"], s["C7c"], s["P13"], e["C5"], e["P13"], e["prod"], e["C7rec"], eC7, eC7 - lo,
            max(p, p / (p - 1)) if p != 1 else np.inf), flush=True)
    with open(__file__.replace(".py", "_out.json"), "w") as fh:
        json.dump(dict(rows=rows, reps={"%s@%g" % k: v[2] for k, v in best.items()},
                       elapsed_s=time.time() - t0), fh)
    print("elapsed %.1fs" % (time.time() - t0))
