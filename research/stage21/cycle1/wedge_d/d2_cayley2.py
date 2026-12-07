#!/usr/bin/env python3
"""Wedge D / D2' : Cayley-equivariant l_p umbrellas on Z_n x Z_n (C7⊠C7, C7⊠C7c, C5⊠C5) vs product reps.

Representation: v in R^{n x n} (l_p unit), u_g = T_g v (translation, an l_p isometry), handle c = constant.
Symmetric BJ-orthogonality on non-edges  <=>  [T_j v, v] = 0  for all non-adjacent j != 0.
s found is a rigorous lower bound on s_H(p); products of 1-D circulant reps are contained in this ansatz,
so s_H >= s_G1 s_G2 (we seed from the outer product of the best 1-D reps of d2_circulant_out.json).
Outputs per p:
   gain side   : e_C7^(2)(p) = ln theta(C7)^2 / (-ln s_{C7⊠C7})      (threshold for theta_p to beat theta at k=2)
   calibrators : e_W(p)      = ln 7 / (-ln s_{C7⊠C7c})  [Theta = 7]   (W32.3 filter, primal-only use)
                 e_55(p)     = ln 5 / (-ln s_{C5⊠C5})   [Theta = 5]
Run: PYTHONDONTWRITEBYTECODE=1 python3 d2_cayley2.py [p1,p2,...] [nproc]
"""
import json, sys, time
import numpy as np
from multiprocessing import Pool
from scipy.optimize import minimize

TH7 = 7 * np.cos(np.pi / 7) / (1 + np.cos(np.pi / 7))
HERE = __file__.rsplit("/", 1)[0]


def J(x, p):
    return np.sign(x) * np.abs(x) ** (p - 1)


def conn1(name):
    return {"C5": (5, {1, 4}), "C7": (7, {1, 6}), "C7c": (7, {2, 3, 4, 5})}[name]


def nonadj2(g1, g2):
    n1, S1 = conn1(g1)
    n2, S2 = conn1(g2)
    A1, A2 = S1 | {0}, S2 | {0}
    return n1, n2, [(a, b) for a in range(n1) for b in range(n2) if (a, b) != (0, 0) and not (a in A1 and b in A2)]


def seed_from_1d(g, p, reps):
    key = "%s@%g" % (g, p)
    if key not in reps or reps[key] is None:
        return None
    v = np.array(reps[key]["v"])  # n x b
    cb = np.array(reps[key]["cb"])
    w = v @ (np.abs(cb) ** 0 * np.sign(cb))  # collapse blocks to one column (heuristic seed)
    return w


def solve(args):
    g1, g2, p, seed, restarts, v0 = args
    n1, n2, NA = nonadj2(g1, g2)
    rng = np.random.default_rng(seed)

    def nv(z):
        v = z.reshape(n1, n2)
        return v / np.sum(np.abs(v) ** p) ** (1 / p)

    def val(z):
        v = nv(z)
        return float(np.sum(J(v, p))) * (n1 * n2) ** (-1 / p)

    def eqs(z):
        v = nv(z)
        Jv = J(v, p)
        return np.array([np.sum(np.roll(np.roll(v, a, 0), b, 1) * Jv) for a, b in NA])

    starts = []
    if v0 is not None:
        starts.append(np.array(v0).reshape(-1))
    starts += [rng.standard_normal(n1 * n2) for _ in range(restarts)]
    best, bz = -1, None
    for z0 in starts:
        try:
            res = minimize(lambda z: -val(z), z0, method="SLSQP", constraints=[{"type": "eq", "fun": eqs}],
                           options={"maxiter": 600, "ftol": 1e-15})
        except Exception:
            continue
        if np.max(np.abs(eqs(res.x))) < 1e-11 and val(res.x) > best:
            best, bz = val(res.x), res.x
    return g1, g2, p, best, (None if bz is None else nv(bz).tolist())


if __name__ == "__main__":
    t0 = time.time()
    ps = [float(x) for x in sys.argv[1].split(",")] if len(sys.argv) > 1 else [1.6, 1.8, 2.2, 2.5, 3.0]
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    circ = json.load(open(HERE + "/d2_circulant_out.json"))
    reps, rows1 = circ["reps"], {round(r["p"], 4): r for r in circ["rows"]}
    tasks = []
    for p in ps:
        for (g1, g2) in (("C7", "C7"), ("C7", "C7c"), ("C5", "C5")):
            w1, w2 = seed_from_1d(g1, p, reps), seed_from_1d(g2, p, reps)
            v0 = None if (w1 is None or w2 is None) else np.outer(w1, w2).tolist()
            for k in range(3):
                tasks.append((g1, g2, p, 97 * k + int(100 * p), 4, v0 if k == 0 else None))
    best = {}
    with Pool(nproc) as pool:
        for g1, g2, p, s, v in pool.imap_unordered(solve, tasks):
            if s > best.get((g1, g2, p), (-1,))[0]:
                best[(g1, g2, p)] = (s, v)
    out = []
    for p in ps:
        s77, s7c, s55 = (best.get((a, b, p), (np.nan,))[0] for a, b in (("C7", "C7"), ("C7", "C7c"), ("C5", "C5")))
        r1 = rows1.get(round(p, 4), {})
        s1 = r1.get("s", {})
        prod77 = s1.get("C7", np.nan) ** 2
        prod7c = s1.get("C7", np.nan) * s1.get("C7c", np.nan)
        prod55 = s1.get("C5", np.nan) ** 2
        s77b, s7cb, s55b = max(s77, prod77), max(s7c, prod7c), max(s55, prod55)
        e77 = 2 * np.log(TH7) / -np.log(s77b)
        eW = np.log(7) / -np.log(s7cb)
        e55 = np.log(5) / -np.log(s55b)
        lo1 = r1.get("lower", np.nan)
        row = dict(p=p, s_C7C7=s77, s_C7C7_prod=prod77, s_C7C7c=s7c, s_C7C7c_prod=prod7c, s_C5C5=s55,
                   s_C5C5_prod=prod55, e_C7_k2=e77, e_W32=eW, e_C5C5=e55, e_C7_k1=r1.get("e_C7"),
                   lower_1d=lo1, window=e77 - np.nanmax([eW, e55, lo1]))
        out.append(row)
        print("p=%.2f | s77 %.6f (prod %.6f)  s7,7c %.6f (prod %.6f)  s55 %.6f (prod %.6f) | e_C7^(2)=%.4f  e_W32=%.4f e_55=%.4f lower1d=%.4f | window %+.4f" % (
            p, s77, prod77, s7c, prod7c, s55, prod55, e77, eW, e55, lo1, row["window"]), flush=True)
    with open(__file__.replace(".py", "_out.json"), "w") as fh:
        json.dump(dict(rows=out, reps={"%s%s@%g" % k: v[1] for k, v in best.items()}, elapsed_s=time.time() - t0), fh)
    print("elapsed %.1fs" % (time.time() - t0))
