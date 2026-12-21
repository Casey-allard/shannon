#!/usr/bin/env python3
r"""Cyclotomic totally-positive algebraic-integer profile relaxation at n=3 (C7^3).

Generalizes scripts/cyclotomic_integrality_probe.py to n=3.

Characters y in Z7^3\{0}: 342 vectors, 57 projective classes (orbits under F7^x scaling).
For each class rep y_j assign alpha_j = x_j + y_j theta + z_j theta^2 in O_K (totally
nonnegative).  With S(d) = sum_{y!=0} lambda_y zeta^{-<y,d>} = 343 c_d - M^2:
  S(0)=343 M-M^2, S(d)=-M^2 for d in {0,+-1}^3\{0}, S(d)>=-M^2 for all d.
Trace-cone bounds from total nonnegativity + S(0): sum_j Tr(alpha_j) = (343M-M^2)/2,
|x_j| <= T+1, |y_j|,|z_j| <= T/2+1.

Tests M=36 (and M=35 with/without divisibility) by HiGHS MILP, with M=30 (product code
3 x 10) as a feasibility/sanity check.  Floating point MILP: computer-assisted only.

Run:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
import itertools
import json
import math
import sys
from fractions import Fraction

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds

CT = {
    0: (Fraction(2), Fraction(0), Fraction(0)),
    1: (Fraction(0), Fraction(1), Fraction(0)),
    2: (Fraction(-2), Fraction(0), Fraction(1)),
    3: (Fraction(1), Fraction(-1), Fraction(-1)),
    4: (Fraction(1), Fraction(-1), Fraction(-1)),
    5: (Fraction(-2), Fraction(0), Fraction(1)),
    6: (Fraction(0), Fraction(1), Fraction(0)),
}
E = [(Fraction(1), Fraction(0), Fraction(0)),
     (Fraction(0), Fraction(1), Fraction(0)),
     (Fraction(0), Fraction(0), Fraction(1))]
SIG = [(Fraction(1), Fraction(0), Fraction(0)),
       (Fraction(-2), Fraction(0), Fraction(1)),
       (Fraction(3), Fraction(-1), Fraction(-1))]
SIG2 = [(Fraction(1), Fraction(0), Fraction(0)),
        (Fraction(1), Fraction(-1), Fraction(-1)),
        (Fraction(2), Fraction(1), Fraction(0))]


def kmul(u, v):
    a, b, c = [Fraction(x) for x in u]
    d, e, f = [Fraction(x) for x in v]
    const = a * d + (b * f + c * e) - c * f
    t1 = a * e + b * d + 2 * (b * f + c * e) - c * f
    t2 = a * f + b * e + c * d - (b * f + c * e) + 3 * c * f
    return (const, t1, t2)


def kadd(u, v):
    return tuple(Fraction(u[i]) + Fraction(v[i]) for i in range(3))


def reps_n3():
    reps = []
    for a in range(7):
        for b in range(7):
            reps.append((1, a, b))
    for a in range(7):
        reps.append((0, 1, a))
    reps.append((0, 0, 1))
    assert len(reps) == 57
    seen = set()
    for r in reps:
        for s in range(1, 7):
            seen.add(((s * r[0]) % 7, (s * r[1]) % 7, (s * r[2]) % 7))
    assert len(seen) == 342
    return reps


def linear_forms_n3():
    reps = reps_n3()
    nv = 57 * 3
    # precompute coefficient contribution of each basis variable to each t in Z7
    contrib = {}  # (k, t) -> triple in K
    for k in range(3):
        for t in range(7):
            p1 = kmul(E[k], CT[t])
            p2 = kmul(SIG[k], CT[(2 * t) % 7])
            p3 = kmul(SIG2[k], CT[(4 * t) % 7])
            contrib[(k, t)] = kadd(kadd(p1, p2), p3)
    L = {}
    for d0 in range(7):
        for d1 in range(7):
            for d2 in range(7):
                coef = [Fraction(0)] * nv
                full1 = Fraction(0)
                full2 = Fraction(0)
                for j, (a, b, c) in enumerate(reps):
                    t = (a * d0 + b * d1 + c * d2) % 7
                    for k in range(3):
                        tot = contrib[(k, t)]
                        coef[3 * j + k] += tot[0]
                        full1 += tot[1]
                        full2 += tot[2]
                assert full1 == 0 and full2 == 0
                L[(d0, d1, d2)] = coef
    return reps, L


def solve(M, divisibility=False, time_limit=90.0):
    reps, L = linear_forms_n3()
    nv = 171
    box = {(a, b, c) for a in range(7) for b in range(7) for c in range(7)}
    forbidden = {((a % 7), (b % 7), (c % 7)) for a in (-1, 0, 1) for b in (-1, 0, 1) for c in (-1, 0, 1)} - {(0, 0, 0)}
    ths = [2 * math.cos(2 * math.pi / 7), 2 * math.cos(4 * math.pi / 7), 2 * math.cos(6 * math.pi / 7)]
    M2 = float(M) * M
    T = (343.0 * M - M * M) / 2.0
    rows, lo, hi = [], [], []
    rows.append([float(c) for c in L[(0, 0, 0)]]); lo.append(343.0 * M - M2); hi.append(343.0 * M - M2)
    for d in sorted(forbidden):
        rows.append([float(c) for c in L[d]]); lo.append(-M2); hi.append(-M2)
    for d in sorted(box - forbidden - {(0, 0, 0)}):
        rows.append([float(c) for c in L[d]]); lo.append(-M2); hi.append(np.inf)
    for j in range(57):
        for i in range(3):
            row = [0.0] * nv
            row[3 * j] = 1.0
            row[3 * j + 1] = ths[i]
            row[3 * j + 2] = ths[i] ** 2
            rows.append(row); lo.append(0.0); hi.append(np.inf)
    A = np.array(rows)
    lb = np.empty(nv); ub = np.empty(nv)
    for j in range(57):
        lb[3 * j], ub[3 * j] = -T - 1, T + 1
        lb[3 * j + 1], ub[3 * j + 1] = -T / 2 - 2, T / 2 + 2
        lb[3 * j + 2], ub[3 * j + 2] = -T / 2 - 2, T / 2 + 2
    cons = [LinearConstraint(A, np.array(lo), np.array(hi))]
    integrality = np.ones(nv)
    if divisibility:
        dlist = sorted(box - {(0, 0, 0)})
        nd = len(dlist)
        nv2 = nv + nd
        A2 = np.zeros((A.shape[0] + nd, nv2))
        A2[:A.shape[0], :nv] = A
        lo2 = lo + [-M2] * nd
        hi2 = hi + [-M2] * nd
        for r, d in enumerate(dlist):
            A2[A.shape[0] + r, :nv] = [float(c) for c in L[d]]
            A2[A.shape[0] + r, nv + r] = -343.0
        cons = [LinearConstraint(A2, np.array(lo2), np.array(hi2))]
        integrality = np.ones(nv2)
        lb = np.concatenate([lb, np.zeros(nd)])
        ub = np.concatenate([ub, np.full(nd, float(M))])
    res = milp(c=np.zeros(len(integrality)), integrality=integrality,
               bounds=Bounds(lb, ub), constraints=cons,
               options={"time_limit": time_limit, "disp": False})
    return res


def main():
    out = {"note": "n=3 cyclotomic profile MILP; floating point HiGHS; computer-assisted only"}
    # M=30 sanity: product of a size-10 code in Z7^2 and a size-3 code in Z7 is independent
    for M, div, tl in ((30, False, 5.0), (36, False, 5.0), (36, True, 5.0), (35, False, 5.0)):
        try:
            res = solve(M, divisibility=div, time_limit=tl)
            out[f"M{M}_div{int(div)}"] = {"status": int(res.status), "success": bool(res.success),
                                         "message": str(res.message)}
            print(f"M={M} div={div}: status={res.status} success={res.success} {str(res.message)[:80]}", file=sys.stderr)
        except Exception as e:
            out[f"M{M}_div{int(div)}"] = {"error": repr(e)}
            print("ERR", repr(e), file=sys.stderr)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
