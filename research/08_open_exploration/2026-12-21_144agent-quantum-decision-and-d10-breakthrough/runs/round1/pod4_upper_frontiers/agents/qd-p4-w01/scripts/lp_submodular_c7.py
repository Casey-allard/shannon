#!/usr/bin/env python3
"""Exact 256-variable submodular/subspace LP certificate for H_f^F(C7) >= 7/2.

Run with:
  CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error \
      lp_submodular_c7.py --json-out ../outputs/lp_submodular_certificate.json

Variables: u(S), w(S) for all S subset of V(C7) (2 * 2^7 = 256 variables),
plus t (ambient dimension / d).

Valid inequalities for every (n,d)-representation (A_v,B_v) of C7 over ANY
field F (Bukh-Cox 2018, Proposition 5 / 11):
  * u(S) = dim_F(X_S)/d, w(S) = dim_F(Y_S)/d, X_v = colspace(A_v),
    Y_v = colspace(B_v), dim X_v = dim Y_v = d;
  * u,w monotone and submodular;
  * u({v}) = w({v}) = 1, u(empty)=w(empty)=0;
  * u(I) = w(I) = |I| for every independent set I of C7;
  * u(S) + w(T) <= t whenever S,T are disjoint and have no edge between them
    (X_S is orthogonal to Y_T);
  * u(S) + w({a}) + w({b}) - w({a,b}) <= t whenever a != b and every x in S
    is non-adjacent to a or to b (X_S is orthogonal to Y_a intersect Y_b);
  * u(V) <= t, w(V) <= t.

Two independent exact conclusions are recorded:
1. A feasible rational point with t = 7/2, obtained from the explicit d=2
   F_2 representation M = P P^T (clique partition): u(S)=w(S)=
   |{cliques incident to S}|/2. Every inequality is checked with integers
   after clearing denominators.
2. An exact rational dual certificate (six valid inequalities, all weight 1)
   whose sum is  -2 t <= -7, i.e. t >= 7/2.
Therefore the LP optimum is exactly 7/2. No field-specific property is used,
so the lower bound holds over F_2 and every field.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gf2_linalg import gf2_rank  # noqa: E402

N = 7
FULL = (1 << N) - 1


def nbrs(i):
    return (1 << ((i - 1) % N)) | (1 << ((i + 1) % N))


ADJ = [nbrs(i) for i in range(N)]


def popcount(x):
    return x.bit_count()


def is_indep(S):
    for i in range(N):
        if (S >> i) & 1 and (ADJ[i] & S):
            return False
    return True


def no_edges_between(S, T):
    if S & T:
        return False
    for i in range(N):
        if (S >> i) & 1 and (ADJ[i] & T):
            return False
    return True


def build_lp():
    """Return list of constraints (coeffs dict, rhs int) meaning sum c*x <= rhs."""
    U = lambda S: S
    W = lambda S: 128 + S
    T = 256
    cons = []

    def add(coefs, rhs):
        # normalize: drop zero coefficients
        coefs = {k: v for k, v in coefs.items() if v != 0}
        cons.append((coefs, rhs))

    def add2(d1, d2, rhs):
        c = {}
        for k, v in d1.items():
            c[k] = c.get(k, 0) + v
        for k, v in d2.items():
            c[k] = c.get(k, 0) + v
        add(c, rhs)

    # empty normalization
    add({U(0): 1}, 0)
    add({U(0): -1}, 0)
    add({W(0): 1}, 0)
    add({W(0): -1}, 0)

    # singletons = 1
    for v in range(N):
        add({U(1 << v): 1}, 1)
        add({U(1 << v): -1}, -1)
        add({W(1 << v): 1}, 1)
        add({W(1 << v): -1}, -1)

    # bounds 0 <= u,w <= |S|
    for S in range(1 << N):
        add({U(S): -1}, 0)
        add({U(S): 1}, popcount(S))
        add({W(S): -1}, 0)
        add({W(S): 1}, popcount(S))

    # monotonicity
    for S in range(1 << N):
        for v in range(N):
            if not (S >> v) & 1:
                S2 = S | (1 << v)
                add({U(S): 1, U(S2): -1}, 0)
                add({W(S): 1, W(S2): -1}, 0)

    # submodularity: u(S union T) + u(S int T) - u(S) - u(T) <= 0
    for S in range(1 << N):
        for Tt in range(1 << N):
            a = S | Tt
            b = S & Tt
            if a == S or a == Tt:
                continue  # trivial when S subset T or T subset S
            add({U(a): 1, U(b): 1, U(S): -1, U(Tt): -1}, 0)
            add({W(a): 1, W(b): 1, W(S): -1, W(Tt): -1}, 0)

    # independence lower bounds u(I) >= |I|
    indep = [S for S in range(1 << N) if is_indep(S)]
    for I in indep:
        add({U(I): -1}, -popcount(I))
        add({W(I): -1}, -popcount(I))

    # cross orthogonality u(S)+w(T)-t <= 0 for disjoint non-adjacent S,T
    for S in range(1 << N):
        for Tt in range(1 << N):
            if no_edges_between(S, Tt):
                add({U(S): 1, W(Tt): 1, T: -1}, 0)

    # intersection orthogonality:
    # u(S)+w(a)+w(b)-w({a,b})-t <= 0 and the swapped u/w version.
    for a in range(N):
        for b in range(a + 1, N):
            non_a = FULL & ~(ADJ[a] | (1 << a))
            non_b = FULL & ~(ADJ[b] | (1 << b))
            allowed = non_a | non_b  # x nonadjacent to a or to b
            allowed &= ~((1 << a) | (1 << b))
            sub = allowed
            while True:
                S = sub
                add({U(S): 1, W(1 << a): 1, W(1 << b): 1,
                     W((1 << a) | (1 << b)): -1, T: -1}, 0)
                add({W(S): 1, U(1 << a): 1, U(1 << b): 1,
                     U((1 << a) | (1 << b)): -1, T: -1}, 0)
                if sub == 0:
                    break
                sub = (sub - 1) & allowed

    # boundary
    add({U(FULL): 1, T: -1}, 0)
    add({W(FULL): 1, T: -1}, 0)
    return cons, indep


def constraint_set(cons):
    s = set()
    for coefs, rhs in cons:
        key = (tuple(sorted(coefs.items())), rhs)
        s.add(key)
    return s


def verify_dual_certificate(cons):
    """Exact rational dual certificate, all weights 1."""
    U = lambda S: S
    W = lambda S: 128 + S
    T = 256
    J = (1 << 1) | (1 << 3)          # {1,3}
    I = (1 << 0) | (1 << 2) | (1 << 4)  # {0,2,4}
    a, b = 5, 6
    cert = []

    def need(coefs, rhs, name):
        key = (tuple(sorted({k: v for k, v in coefs.items() if v != 0}.items())), rhs)
        assert key in constraint_set(cons), ("certificate constraint missing", name, key)
        cert.append((name, dict(key[0]), key[1]))

    need({U(J): 1, W((1 << a) | (1 << b)): 1, T: -1}, 0, "cross_orthogonality u(J)+w({5,6})<=t")
    need({U(I): 1, W(1 << a): 1, W(1 << b): 1,
          W((1 << a) | (1 << b)): -1, T: -1}, 0,
         "intersection_orthogonality u({0,2,4})+w(5)+w(6)-w(5,6)<=t")
    need({U(J): -1}, -2, "independence u({1,3})>=2")
    need({U(I): -1}, -3, "independence u({0,2,4})>=3")
    need({W(1 << a): -1}, -1, "normalization w(5)>=1")
    need({W(1 << b): -1}, -1, "normalization w(6)>=1")

    total = {}
    rhs_total = Fraction(0)
    for name, coefs, rhs in cert:
        rhs_total += rhs
        for k, v in coefs.items():
            total[k] = total.get(k, 0) + v
    total = {k: v for k, v in total.items() if v != 0}
    # Expected: -2*t <= -7, i.e. t >= 7/2
    expected = {T: -2}
    assert total == expected and rhs_total == -7, (total, rhs_total)
    return {
        "inequalities": [{"name": n, "lhs": {str(k): v for k, v in c.items()}, "rhs": r}
                         for n, c, r in cert],
        "sum_lhs": {str(k): v for k, v in total.items()},
        "sum_rhs": int(rhs_total),
        "derived": "-2*t <= -7  =>  t >= 7/2",
        "exact": True,
    }


def primal_point_from_d2_representation():
    """u(S)=w(S)=|cliques of the d=2 C7 partition touching S| / 2.

    d=2 pair cliques of the explicit construction:
      C_i = {(i,0),(i+1,1)}, i in Z7.
    Base vertex v belongs to copies (v,0) in C_v and (v,1) in C_{v-1};
    hence the cliques incident to v are {v, v-1}.
    """
    val2 = [0] * 128  # twice u(S) (= twice w(S)) as exact integers
    for S in range(128):
        incident = set()
        for v in range(N):
            if (S >> v) & 1:
                incident.add(v)
                incident.add((v - 1) % N)
        val2[S] = len(incident)
    return val2


def exact_primal_check(cons, val2):
    """Substitute u=w=val2/2, t=7/2; check every inequality exactly in ints."""
    T2 = 7  # twice t
    for coefs, rhs in cons:
        lhs2 = 0  # twice the lhs
        for k, v in coefs.items():
            if k == 256:
                lhs2 += v * T2
            elif k < 128:
                lhs2 += v * val2[k]
            else:
                lhs2 += v * val2[k - 128]
        if lhs2 > 2 * rhs:
            return False, {"coefs": coefs, "rhs": rhs, "lhs2": lhs2}
    return True, None


def numerical_lp_check(cons):
    """Independent floating point HiGHS solve of the same LP (sanity only)."""
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import lil_matrix
    nv = 257
    A = lil_matrix((len(cons), nv), dtype=float)
    b = np.empty(len(cons), dtype=float)
    for r, (coefs, rhs) in enumerate(cons):
        for k, v in coefs.items():
            A[r, k] = v
        b[r] = rhs
    c = np.zeros(nv)
    c[256] = 1.0
    bounds = [(0, None)] * nv
    bounds[256] = (0, None)
    res = linprog(c, A_ub=A.tocsr(), b_ub=b, bounds=bounds, method="highs")
    return {
        "status": int(res.status),
        "message": str(res.message),
        "fun": float(res.fun) if res.fun is not None else None,
        "primal_t": float(res.x[256]) if res.x is not None else None,
        "success": bool(res.success),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", default=None)
    ap.add_argument("--skip-numerical", action="store_true")
    args = ap.parse_args()
    cons, indep = build_lp()
    dual = verify_dual_certificate(cons)
    val2 = primal_point_from_d2_representation()
    ok, bad = exact_primal_check(cons, val2)
    assert ok, bad
    res = {
        "variables": {"u_S": "S subset of 7 vertices, 128 vars",
                      "w_S": "128 vars", "t": "1 var", "total": 257},
        "num_constraints": len(cons),
        "num_independent_sets_incl_empty": len(indep),
        "exact_dual_certificate": dual,
        "exact_primal_feasible_point": {
            "construction": "u(S)=w(S)=|cliques incident to S|/2 for the explicit d=2 clique partition of C7[Kbar_2]; t=7/2",
            "u_w_twice_over_d": "val2[S] in JSON",
            "val2": val2,
            "t": "7/2",
            "all_constraints_checked_exactly_integers": True,
            "objective_exact": "7/2",
        },
        "conclusion": "LP optimum = 7/2 exactly; valid over every field including F_2",
    }
    if not args.skip_numerical:
        res["numerical_highs_check"] = numerical_lp_check(cons)
        res["numerical_highs_check"]["note"] = "float64 sanity only; exact conclusion rests on rational dual+primal above"
    txt = json.dumps(res, indent=2, sort_keys=True)
    if args.json_out:
        with open(args.json_out, "w") as f:
            f.write(txt + "\n")
    print("variables:", res["variables"]["total"], "constraints:", len(cons))
    print("exact dual certificate inequalities:")
    for it in dual["inequalities"]:
        print("  ", it["name"], "rhs=", it["rhs"])
    print("sum lhs:", dual["sum_lhs"], "sum rhs:", dual["sum_rhs"], "=>", dual["derived"])
    print("exact primal point feasible:", ok, "objective 7/2")
    if not args.skip_numerical:
        print("HiGHS float sanity:", res["numerical_highs_check"])


if __name__ == "__main__":
    main()
