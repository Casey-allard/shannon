#!/usr/bin/env python3
"""Wedge D / D2' : deep adversarial search for the critical Bessel exponent r*_p (lower bounds).

For each p, maximise over symmetric BJ-orthonormal systems {u_s} (m vectors in l_p^N) and handles c the
critical exponent  r_crit(system) = inf{ r : max_c sum_s |[c,u_s]|^r <= 1 }.
Strategy: SLSQP maximise sum |[c,u_s]|^{r0} at a probe exponent r0 (default: e_C7(p) from d2_window), then
bisect the exact critical exponent of the best systems found.  Any system with r_crit > e_C7(p) closes the
D2' window at p (no sound l_p umbrella can beat theta(C_7) there).
Run: PYTHONDONTWRITEBYTECODE=1 python3 d2_rstar_search.py
"""
import json, time, sys
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize

sys.path.insert(0, __file__.rsplit("/", 1)[0])
from d2_bessel_lp import J, unit, bessel_max_c  # noqa: E402


def crit_r(U, p, lo=1.0, hi=8.0):
    if bessel_max_c(U, p, hi, 30) > 1 + 1e-10:
        return float("inf")
    if bessel_max_c(U, p, lo, 30) <= 1 + 1e-10:
        return lo
    for _ in range(28):
        mid = 0.5 * (lo + hi)
        if bessel_max_c(U, p, mid, 30) > 1 + 1e-10:
            lo = mid
        else:
            hi = mid
    return lo


def task(args):
    p, N, m, r0, seed, restarts = args
    rng = np.random.default_rng(seed)

    def unpack(z):
        U = np.array([unit(u, p) for u in z[: m * N].reshape(m, N)])
        return U, unit(z[m * N:], p)

    def obj(z):
        U, c = unpack(z)
        return -np.sum(np.abs(np.array([J(u, p) for u in U]) @ c) ** r0)

    def cons(z):
        U, _ = unpack(z)
        G = U @ np.array([J(u, p) for u in U]).T
        return np.array([G[s, t] for s in range(m) for t in range(m) if s != t])

    best, bestU = 0.0, None
    for _ in range(restarts):
        z0 = rng.standard_normal(m * N + N)
        try:
            res = minimize(obj, z0, method="SLSQP", constraints=[{"type": "eq", "fun": cons}],
                           options={"maxiter": 800, "ftol": 1e-13})
        except Exception:
            continue
        if np.max(np.abs(cons(res.x))) > 1e-10:
            continue
        if -res.fun > best:
            best, bestU = -res.fun, unpack(res.x)[0]
    if bestU is None:
        return p, N, m, 0.0, None, None
    rc = crit_r(bestU, p, lo=1.0)
    G = bestU @ np.array([J(u, p) for u in bestU]).T
    return p, N, m, best, rc, dict(U=bestU.tolist(), orth_resid=float(np.max(np.abs(G - np.diag(np.diag(G))))))


if __name__ == "__main__":
    t0 = time.time()
    try:
        win = json.load(open(__file__.replace("d2_rstar_search.py", "d2_circulant_out.json")))
        eC7 = {round(r["p"], 4): r["e_C7"] for r in win["rows"]}
    except Exception:
        eC7 = {}
    ps = [float(x) for x in sys.argv[1].split(",")] if len(sys.argv) > 1 else [1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    tasks = []
    for p in ps:
        r0 = eC7.get(round(p, 4), max(p, p / (p - 1)))
        for N in (3, 4, 5, 6, 7):
            for m in range(2, N + 1):
                for k in range(3):
                    tasks.append((p, N, m, r0, 7919 * k + 31 * N + m + int(100 * p), 12))
    results = {}
    with Pool(nproc) as pool:
        for p, N, m, best, rc, info in pool.imap_unordered(task, tasks):
            key = (p, N, m)
            if rc is not None and (key not in results or rc > results[key][1]):
                results[key] = (best, rc, info)
    summary = []
    for p in ps:
        rows = [(k, v) for k, v in results.items() if k[0] == p]
        if not rows:
            continue
        (kb, vb) = max(rows, key=lambda kv: kv[1][1])
        summary.append(dict(p=p, r_naive=max(p, p / (p - 1)), rstar_lower=vb[1], at_N=kb[1], at_m=kb[2],
                            e_C7=eC7.get(round(p, 4)), orth_resid=vb[2]["orth_resid"], U=vb[2]["U"]))
        print("p=%.2f  r_naive=%.4f  r*_p >= %.5f (N=%d,m=%d, resid %.1e)   e_C7(p)=%s  -> %s" % (
            p, max(p, p / (p - 1)), vb[1], kb[1], kb[2], vb[2]["orth_resid"],
            "%.5f" % eC7[round(p, 4)] if round(p, 4) in eC7 else "n/a",
            ("CLOSED" if round(p, 4) in eC7 and vb[1] >= eC7[round(p, 4)] else "open/unknown")), flush=True)
    with open(__file__.replace(".py", "_out%s.json" % (sys.argv[3] if len(sys.argv) > 3 else "")), "w") as fh:
        json.dump(dict(summary=summary, elapsed_s=time.time() - t0), fh)
    print("elapsed %.1fs" % (time.time() - t0))
