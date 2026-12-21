#!/usr/bin/env python3
"""Delsarte LP bound for C7^n (and C5^n calibration).

C7^n is the Cayley graph on G = (Z/7)^n with connection set
    S = {-1,0,1}^n minus {0}.
It is invariant under the group W = (C2)^n rtimes S_n of signed coordinate
permutations.  Orbits of nonzero differences under W are indexed by the
counts (n0,n1,n2,n3) of coordinates of absolute value 0,1,2,3 (sum n).

The Delsarte LP over this (Schurian) association scheme has variables
a_t >= 0 (inner distribution: average number of ordered pairs at orbit t),
a_{zero} = 1, a_t = 0 on the forbidden orbits (types with n2=n3=0, n1>0,
i.e. vectors in S).  For every character type s the Fourier transform of
the inner distribution is nonnegative:
    1 + sum_t a_t P_t(s) >= 0,
where P_t(s) = average over z in orbit t of cos(2 pi (a_s . z)/7).
Maximising 1 + sum_t a_t gives a rigorous LP upper bound LP_n >= alpha(C7^n).

Outputs LP_n, LP_n^{1/n} and comparisons with theta^n and known alpha records.
"""
import argparse
import json
import math
import os
import itertools

import numpy as np
from scipy.optimize import linprog


def types(n):
    """All count vectors (n0,n1,n2,n3) with sum n."""
    out = []
    for n0 in range(n + 1):
        for n1 in range(n + 1 - n0):
            for n2 in range(n + 1 - n0 - n1):
                n3 = n - n0 - n1 - n2
                out.append((n0, n1, n2, n3))
    return out


ABS_CLASS = np.array([0, 1, 2, 3, 3, 2, 1], dtype=np.int8)  # |x| class in Z7


def orbit_size(t, n):
    n0, n1, n2, n3 = t
    mult = math.factorial(n) // (math.factorial(n0) * math.factorial(n1)
                                * math.factorial(n2) * math.factorial(n3))
    return mult * (2 ** (n1 + n2 + n3))


def all_vectors(n, base=7):
    """All vectors of (Z/base)^n as a (base^n, n) int array."""
    return np.array(list(itertools.product(range(base), repeat=n)), dtype=np.int8)


def canonical_rep(t):
    """Canonical representative of a dual type: 0, 1, 2, 3 repeated."""
    n0, n1, n2, n3 = t
    return np.array([0] * n0 + [1] * n1 + [2] * n2 + [3] * n3, dtype=np.int64)


def compute_P(n, verbose=False):
    """P[t_index, s_index] = average_{z in O_t} cos(2pi (a_s . z)/7)."""
    ts = types(n)
    tindex = {t: i for i, t in enumerate(ts)}
    V = all_vectors(n).astype(np.int64)
    # type of each vector
    A = ABS_CLASS[V]  # (7^n, n) values 0..3
    # count arrays
    counts = np.zeros((len(V), 4), dtype=np.int8)
    for c in range(4):
        counts[:, c] = (A == c).sum(axis=1)
    # map counts to type index
    tmap = {t: i for i, t in enumerate(ts)}
    tidx = np.array([tmap[tuple(row)] for row in counts], dtype=np.int64)
    P = np.zeros((len(ts), len(ts)), dtype=np.float64)
    two_pi_7 = 2.0 * math.pi / 7.0
    for si, s in enumerate(ts):
        a = canonical_rep(s)
        dots = (V @ a) % 7
        cs = np.cos(two_pi_7 * dots)
        for ti in range(len(ts)):
            mask = tidx == ti
            cnt = int(mask.sum())
            assert cnt == orbit_size(ts[ti], n)
            P[ti, si] = cs[mask].sum() / cnt
    if verbose:
        # P[zero_type, s] == 1
        zi = tindex[(n, 0, 0, 0)]
        print("  P zero row max dev:", np.max(np.abs(P[zi] - 1.0)))
    return ts, P


def solve_lp(n, ts, P, p=7):
    zero_type = (n, 0, 0, 0)
    zi = ts.index(zero_type)
    forbidden = set()
    for t in ts:
        n0, n1, n2, n3 = t
        if n2 == 0 and n3 == 0 and n1 > 0:
            forbidden.add(t)
    allowed = [t for t in ts if t != zero_type and t not in forbidden]
    nzero = len(allowed)
    # variables a_t >= 0; objective max sum a_t  -> minimize -1^T a
    c = -np.ones(nzero)
    # constraints: 1 + sum_t a_t P[t, s] >= 0  ->  -sum P a <= 1
    A_ub = np.zeros((len(ts), nzero), dtype=np.float64)
    b_ub = np.ones(len(ts), dtype=np.float64)
    for j, t in enumerate(allowed):
        ti = ts.index(t)
        A_ub[:, j] = -P[ti, :]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"LP failed n={n}: {res.message}")
    val = 1.0 - res.fun
    a = {t: float(res.x[j]) for j, t in enumerate(allowed)}
    # dual: min sum y_s, y>=0, A_ub^T y >= -c = 1
    y = res.ineqlin.marginals  # for A_ub x <= b, marginals are <=0? sign careful
    # scipy returns marginals for the inequality; reconstruct dual value
    # max sum a_t s.t. A_ub a <= 1, a>=0
    # dual min 1^T y s.t. A_ub^T y >= 1, y>=0.  scipy marginal sign = -y
    ydual = -np.asarray(res.ineqlin.marginals, dtype=np.float64)
    dual_val = float(ydual.sum())
    return val, a, 1.0 + dual_val, ydual, allowed, ts


def theta_cycle(m):
    return m * math.cos(math.pi / m) / (1.0 + math.cos(math.pi / m))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--maxn", type=int, default=5)
    ap.add_argument("--outdir", default=os.path.join(os.path.dirname(__file__), "..", "outputs"))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    report = {"p": 7, "theta_C7": theta_cycle(7), "theta_C5": theta_cycle(5), "rows": []}
    print(f"theta(C7)={theta_cycle(7):.15f} theta(C5)={theta_cycle(5):.15f}")
    known_alpha = {1: 3, 2: 10, 3: 33, 4: 108, 5: 367}
    for n in range(1, args.maxn + 1):
        ts, P = compute_P(n)
        val, a, dual_val, ydual, allowed, ts = solve_lp(n, ts, P)
        row = {
            "n": n,
            "LP": val,
            "LP_primal": val,
            "LP_dual": dual_val,
            "LP_root": val ** (1.0 / n),
            "theta_pow_n": theta_cycle(7) ** n,
            "ratio_LP_over_theta_n": val / theta_cycle(7) ** n,
            "known_alpha": known_alpha.get(n),
            "n_types": len(ts),
            "n_allowed_orbit_vars": len(allowed),
        }
        report["rows"].append(row)
        print(f"n={n:2d}  LP={val:12.6f}  LP_dual={dual_val:12.6f}  "
              f"LP^(1/n)={row['LP_root']:.9f}  theta^n={row['theta_pow_n']:12.6f}  "
              f"ratio={row['ratio_LP_over_theta_n']:.9f}  "
              f"alpha={known_alpha.get(n)}")
    # C5 calibration using same machinery with p=5 (need separate routine)
    report["c5"] = []
    for n in range(1, 5):
        val, dual_val = solve_lp_p(5, n)
        report["c5"].append({
            "n": n, "LP": val, "LP_dual": dual_val,
            "LP_root": val ** (1.0 / n),
            "theta_pow_n": theta_cycle(5) ** n,
            "ratio": val / theta_cycle(5) ** n,
            "alpha": {1: 2, 2: 5, 3: 10, 4: 25}.get(n),
        })
        print(f"C5 n={n}: LP={val:.9f} dual={dual_val:.9f} root={val**(1/n):.9f} "
              f"theta^n={theta_cycle(5)**n:.9f}")
    out = os.path.join(args.outdir, "lp_delsarte.json")
    with open(out, "w") as f:
        json.dump(report, f, indent=2)
    print("wrote", out)


def compute_P_general(p, n):
    """Like compute_P but for (Z/p)^n, p=5 or 7."""
    half = (p - 1) // 2
    abs_cls = np.array([min(x, p - x) for x in range(p)], dtype=np.int8)
    ts = [t for t in itertools.product(range(half + 1), repeat=1)]  # placeholder
    # types over 0..half
    ts = []
    def gen(rem, k, cur):
        if k == half:
            ts.append(tuple(cur + [rem]))
            return
        for c in range(rem + 1):
            gen(rem - c, k + 1, cur + [c])
    gen(n, 0, [])
    # order types as tuples of length half+1; sort by reversed to match? no need
    tmap = {t: i for i, t in enumerate(ts)}
    V = all_vectors(n, p).astype(np.int64)
    A = abs_cls[V]
    counts = np.zeros((len(V), half + 1), dtype=np.int8)
    for c in range(half + 1):
        counts[:, c] = (A == c).sum(axis=1)
    tidx = np.array([tmap[tuple(row)] for row in counts], dtype=np.int64)
    P = np.zeros((len(ts), len(ts)), dtype=np.float64)
    two_pi_p = 2.0 * math.pi / p
    for si, s in enumerate(ts):
        # canonical dual rep: coordinates equal to class value (0..half)
        a = np.array([c for c, cnt in enumerate(s) for _ in range(cnt)], dtype=np.int64)
        dots = (V @ a) % p
        cs = np.cos(two_pi_p * dots)
        for ti in range(len(ts)):
            mask = tidx == ti
            P[ti, si] = cs[mask].mean()
    return ts, P


def solve_lp_p(p, n):
    ts, P = compute_P_general(p, n)
    half = (p - 1) // 2
    zero_type = tuple([n] + [0] * half)
    zi = ts.index(zero_type)
    forbidden = set()
    for t in ts:
        # coordinates classes: index0=0, index1=class1, etc.  For p=5 half=2.
        # forbidden vectors: all coords in {0, +-1}: n0+n1=n, others 0, n1>0
        if sum(t[2:]) == 0 and t[1] > 0:
            forbidden.add(t)
    allowed = [t for t in ts if t != zero_type and t not in forbidden]
    cen = -np.ones(len(allowed))
    A_ub = np.zeros((len(ts), len(allowed)))
    for j, t in enumerate(allowed):
        A_ub[:, j] = -P[ts.index(t), :]
    res = linprog(cen, A_ub=A_ub, b_ub=np.ones(len(ts)), bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    ydual = -np.asarray(res.ineqlin.marginals, dtype=np.float64)
    return 1.0 - res.fun, 1.0 + float(ydual.sum())


if __name__ == "__main__":
    main()
