#!/usr/bin/env python3
r"""Association-scheme / Delsarte LP collapse computations for C7^n.

Objects computed:
  A. LP_discrete(n): the Delsarte/theta' LP on the discrete translation scheme of
     Z7^n:  max sum_g a_g  s.t. a_0=1, a_g=a_{-g}>=0, a_g=0 for g in {0,+-1}^n\{0},
            and Fourier transform a_hat(y) >= 0 for all y.
     (Equivalently the Schrijver theta' SDP averaged over translations.)
  B. LP_wreath(n): the theta' SDP averaged over Aut(C7^n) = D7 wr S_n;
     variables are the 4-part types t=(t0,t1,t2,t3) of differences
     (counts of coordinates with |g_i|=0,1,2,3).  This is the Delsarte LP of the
     orbital (wreath) association scheme.
  Both are exactly theta'(C7^n) and are compared to theta(C7)^n.

Also checks the trivial-scheme/coarser direction via a full LP in n=1.

Deterministic. Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
import itertools
import json
import math
import sys
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog

THETA7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


def compositions4(n):
    out = []
    for a in range(n + 1):
        for b in range(n + 1 - a):
            for c in range(n + 1 - a - b):
                d = n - a - b - c
                out.append((a, b, c, d))
    return out


def type_count(t):
    n = sum(t)
    mult = math.factorial(n)
    for x in t:
        mult //= math.factorial(x)
    return mult * (2 ** (t[1] + t[2] + t[3]))


def kernel_table(n):
    """K[f][t] = sum_{g of type t} zeta^{-<g,y_f>}, real; y_f a representative of type f."""
    types = compositions4(n)
    tindex = {t: i for i, t in enumerate(types)}
    cosvals = [1.0]
    for r in range(1, 4):
        cosvals.append(2.0 * math.cos(2.0 * math.pi * r / 7.0))  # placeholder, overwritten below
    # W[r][c] = sum_{d: |d|=c} zeta^{r d} = 2 cos(2 pi r c /7) for c>=1, 1 for c=0
    W = [[0.0] * 4 for _ in range(4)]
    for r in range(4):
        for c in range(4):
            if c == 0:
                W[r][c] = 1.0
            else:
                W[r][c] = 2.0 * math.cos(2.0 * math.pi * r * c / 7.0)
    K = np.zeros((len(types), len(types)), dtype=float)
    for fi, f in enumerate(types):
        poly = {(0, 0, 0, 0): 1.0}
        for r in range(4):
            for _ in range(f[r]):
                newpoly = {}
                for key, val in poly.items():
                    for c in range(4):
                        nk = list(key)
                        nk[c] += 1
                        nk = tuple(nk)
                        newpoly[nk] = newpoly.get(nk, 0.0) + val * W[r][c]
                poly = newpoly
        for ti, t in enumerate(types):
            K[fi][ti] = poly.get(t, 0.0)
    return types, K


def lp_wreath(n):
    types, K = kernel_table(n)
    zero = (n, 0, 0, 0)
    zidx = types.index(zero)
    # sanity: K(f, zero)=1
    assert np.allclose(K[:, zidx], 1.0)
    free = []
    for i, t in enumerate(types):
        if i == zidx:
            continue
        # forbidden: all coordinates in {0,+-1} and nonzero  <=> t2=t3=0 and not zero
        if t[2] == 0 and t[3] == 0:
            continue
        free.append(i)
    nv = len(free)
    c = np.array([-float(type_count(types[i])) for i in free], dtype=float)
    # constraints: K[:,zidx]*1 + sum_free K[:,i] a_i >= 0  ->  -sum K a <= 1
    A_ub = -K[:, free]
    b_ub = np.ones(len(types))
    bounds = [(0.0, None)] * nv
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs")
    val = -res.fun + float(type_count(types[zidx]))  # constant a_zero * N_zero = 1
    # Also return the primal solution as type->value
    sol = {types[i]: float(res.x[k]) for k, i in enumerate(free)}
    sol[zero] = 1.0
    return float(val), res.status, sol, types


def full_lp(n):
    """Delsarte LP on the discrete translation scheme of Z7^n for n=1,2 (full group vars)."""
    N = 7 ** n
    verts = list(itertools.product(range(7), repeat=n))
    # unordered pairs {g,-g}
    neg = lambda g: tuple((-x) % 7 for x in g)
    reps = []
    seen = set()
    for g in verts:
        if g in seen:
            continue
        ng = neg(g)
        seen.add(g)
        seen.add(ng)
        reps.append(g)
    ridx = {}
    for k, g in enumerate(reps):
        ridx[g] = k
        ridx[neg(g)] = k
    zero = (0,) * n
    zi = ridx[zero]
    free = []
    for g in reps:
        if g == zero:
            continue
        if all(x in (0, 1, 6) for x in g):  # forbidden box minus 0
            continue
        free.append(g)
    nv = len(free)
    # Fourier constraints: a_hat(y) = a_0 + sum_g a_g cos(2pi <g,y>/7) >= 0
    A_ub = np.zeros((N, nv))
    b_ub = np.ones(N)
    for yi, y in enumerate(verts):
        for k, g in enumerate(free):
            dot = sum(int(g[i]) * int(y[i]) for i in range(n)) % 7
            # contribution of two representatives g and -g: 2 cos(2 pi dot/7)
            A_ub[yi, k] = -2.0 * math.cos(2.0 * math.pi * dot / 7.0)
        # a_zero term = 1 -> RHS 1
    c = np.array([-2.0] * nv)  # each pair contributes 2 a_g to sum (a_0=1 constant)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=[(0.0, None)] * nv, method="highs")
    val = -res.fun + 1.0
    return float(val), res.status, len(free), reps, free, res.x


def main():
    out = {"theta_C7": THETA7}
    # ---- full discrete LP n=1,2 ----
    full = {}
    for n in (1, 2):
        val, status, nv, reps, free, x = full_lp(n)
        full[str(n)] = {
            "lp_value": val,
            "theta_pow": THETA7 ** n,
            "abs_diff": abs(val - THETA7 ** n),
            "status": int(status),
            "nvars": nv,
        }
    out["full_discrete_lp"] = full

    # ---- wreath / orbital LP n=1..8 ----
    wreath = {}
    for n in range(1, 9):
        val, status, sol, types = lp_wreath(n)
        wreath[str(n)] = {
            "lp_value": val,
            "theta_pow": THETA7 ** n,
            "ratio_to_theta_pow": val / (THETA7 ** n),
            "abs_diff": val - THETA7 ** n,
            "n_types": len(types),
            "status": int(status),
            "type_support": {str(k): v for k, v in sol.items() if v > 1e-9},
        }
        print(f"n={n}: wreath LP={val:.12f} theta^n={THETA7**n:.12f} diff={val-THETA7**n:+.3e}", file=sys.stderr)
    out["wreath_orbital_lp"] = wreath

    # ---- consistency: n=1,2 full LP and wreath LP agree ----
    for n in (1, 2):
        out.setdefault("consistency", {})[str(n)] = {
            "full_minus_wreath": full[str(n)]["lp_value"] - wreath[str(n)]["lp_value"]
        }
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
