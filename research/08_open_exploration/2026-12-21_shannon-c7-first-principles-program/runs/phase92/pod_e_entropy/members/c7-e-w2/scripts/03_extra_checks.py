#!/usr/bin/env python3
"""Extra spot-checks: Decimal(100) vs double edge costs on the minimum-slack
non-tight edge and a deterministic sample of arbitrary closed-lattice edges."""
import importlib.util, json, os, random
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.normpath(os.path.join(HERE, "..", "outputs"))
spec = importlib.util.spec_from_file_location("hp", os.path.join(HERE, "02_tight_highprec.py"))
hp = importlib.util.module_from_spec(spec)
spec.loader.exec_module(hp)

D, wt, u, ln1u, ln7, p, target, Z, Ea = hp.build_dec()
m, n = D.shape
Dcol = (D + 1).astype(np.int64)
phicache = {}


def dec_edge_cost(mask, j):
    key = np.zeros(m, dtype=np.int64)
    for c in range(n):
        if (mask >> c) & 1:
            key = key * 3 + Dcol[:, c]
    uk, inv = np.unique(key, return_inverse=True)
    groups = [[] for _ in range(len(uk))]
    for r in range(m):
        groups[int(inv[r])].append(r)
    cost = hp.Decimal(0)
    for g in groups:
        if len(g) < 2:
            continue
        gm = sum((p[r] for r in g), hp.Decimal(0))
        ms = [hp.Decimal(0), hp.Decimal(0), hp.Decimal(0)]
        for r in g:
            ms[int(Dcol[r, j])] += p[r]
        C = sum((x * x for x in ms), hp.Decimal(0)) / (gm * gm)
        if C >= 1:
            continue
        cost += gm * hp.phi_dec(C, ln7, phicache)
    return cost


def float_edge_cost(mask, j):
    """Same formula in double, using float(p_dec) and plain summation."""
    pf = [float(x) for x in p]
    key = np.zeros(m, dtype=np.int64)
    for c in range(n):
        if (mask >> c) & 1:
            key = key * 3 + Dcol[:, c]
    uk, inv = np.unique(key, return_inverse=True)
    import math
    def phi_f(C):
        if C >= 1.0:
            return 0.0
        if C <= 1.0 / 3.0:
            return math.log(3.0)
        best = 1e300
        for mm in (2, 3):
            V = mm * C - 1.0
            if V < -1e-14:
                continue
            if V < 0:
                V = 0.0
            for k in range(1, mm):
                l = mm - k
                dd = math.sqrt(V / (k * l))
                a = (1.0 - k * dd) / mm
                if a < 0:
                    if a < -1e-12:
                        continue
                    a = 0.0
                b = a + dd
                H = -k * b * math.log(b)
                if a > 1e-300:
                    H -= l * a * math.log(a)
                if H < best:
                    best = H
        return best
    cost = 0.0
    for gid in range(len(uk)):
        idxs = np.nonzero(inv == gid)[0]
        if len(idxs) < 2:
            continue
        gm = sum(pf[int(r)] for r in idxs)
        ms = [0.0, 0.0, 0.0]
        for r in idxs:
            ms[int(Dcol[int(r), j])] += pf[int(r)]
        C = (ms[0] ** 2 + ms[1] ** 2 + ms[2] ** 2) / (gm * gm)
        if C > 1:
            C = 1.0
        cost += gm * phi_f(C)
    return cost


def main():
    closed = np.load(os.path.join(OUT, "closed_sets.npy"))
    rng = random.Random(92)
    cases = [(15, 5)]  # minimum-slack non-tight edge reported by dp_closed
    for _ in range(15):
        mask = int(closed[rng.randrange(len(closed))])
        rem = [j for j in range(n) if not (mask >> j) & 1]
        if rem:
            cases.append((mask, rng.choice(rem)))
    rows = []
    maxdiff = 0.0
    for mask, j in cases:
        cd = dec_edge_cost(mask, j)
        cf = float_edge_cost(mask, j)
        diff = cf - float(cd)
        maxdiff = max(maxdiff, abs(diff))
        rows.append({"mask": mask, "coord": j, "cost_dec": str(cd), "cost_float_formula": cf,
                     "diff": diff})
        print("mask=%d coord=%d diff=%.3e  dec=%.17g" % (mask, j, diff, float(cd)), flush=True)
    print("max |float - Decimal| over sample (incl. min non-tight edge) = %.3e" % maxdiff, flush=True)
    with open(os.path.join(OUT, "03_extra_checks.json"), "w") as fh:
        json.dump({"rows": rows, "max_abs_diff_sample": maxdiff}, fh, indent=1)


if __name__ == "__main__":
    main()
