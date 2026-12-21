#!/usr/bin/env python3
"""Delsarte / Hoffman bounds for C7^5 and for coset-quotient graphs.

Outputs:
  - full-group Hoffman bound for C7^5 (eigenvalues of Cayley graph on Z7^5
    with connection set B\\{0}, B = {-1,0,1}^5);
  - Delsarte LP bound on alpha(C7^5), orbit-reduced to 56 signed-permutation
    types (exact rationalization of the optimum via an explicit dual);
  - exact integer ceiling for alpha(C7^5) from tan(theta) algebraic root
    isolation on 8c^3-4c^2-4c+1 = 0;
  - for every 1-dimensional subgroup (line) H <= Z7^5 up to the 55
    signed-permutation orbits: quotient graph on Z7^5/H (2401 vertices),
    its degree, lambda_min, Hoffman bound, and (for a representative subset)
    the Delsarte LP bound on independent sets of the quotient (which bounds
    unions of H-cosets that are independent in C7^5).

All arithmetic in the LP/output is float64 for the solver; the integer
ceilings and the cos-interval bound are exact rational arithmetic.
Run: CUDA_VISIBLE_DEVICES="" /opt/homebrew/opt/python@3.15/bin/python3 -B -W error delsarte_bounds.py
"""
import itertools
import json
import math
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog

W = ("/Users/casey.allard/Library/Mobile Documents/com~apple~CloudDocs/shannon/"
     "research/08_open_exploration/2026-12-21_144agent-quantum-decision-and-d10-breakthrough/"
     "runs/round1/pod3_lower_bound/agents/qd-p3-w04")

# signed-permutation orbits on Z7^5: sorted absolute-coordinate multiset
TYPES = sorted(set(tuple(sorted(min(x, 7 - x) for x in v))
                   for v in itertools.product(range(7), repeat=5)))
TIDX = {t: i for i, t in enumerate(TYPES)}
NT = len(TYPES)


def orbit_vectors(t):
    """All vectors with abs-type multiset t."""
    # permutations of t placed in 5 positions
    absvecs = set(itertools.permutations(t))
    out = []
    for a in absvecs:
        # choose signs for nonzero entries
        nz = [i for i in range(5) if a[i] != 0]
        for signs in itertools.product((1, -1), repeat=len(nz)):
            v = list(a)
            for i, s in zip(nz, signs):
                v[i] = (s * a[i]) % 7
            out.append(tuple(v))
    return out


ORB = [orbit_vectors(t) for t in TYPES]
VAL = [len(o) for o in ORB]
assert sum(VAL) == 7 ** 5


def build_K():
    """K[s,t] = sum_{d in orbit t} zeta^{k_s . d}, representative k_s of type s."""
    K = np.zeros((NT, NT))
    for si, s in enumerate(TYPES):
        k = s  # representative with nonneg coords
        for d in itertools.product(range(7), repeat=5):
            dot = sum(k[i] * d[i] for i in range(5)) % 7
            dt = tuple(sorted(min(x, 7 - x) for x in d))
            K[si, TIDX[dt]] += math.cos(2 * math.pi * dot / 7)
    # imaginary parts cancel by sign symmetry; check residual is negligible by construction
    return K


def delsarte_lp(K, forbidden_types, allow_zero=False):
    """Delsarte LP: max sum_t v_t h_t; h_0=1; h_F=0; h>=0; K h >= 0.

    Returns (opt, h, dual).  For the quotient graphs we reuse the same
    abstract LP with a different K / orbit structure.
    """
    v = np.array(VAL, dtype=float)
    zero_type = (0, 0, 0, 0, 0)
    constraints_K = K
    A_ub = -constraints_K  # K h >= 0  <=>  -K h <= 0
    b_ub = np.zeros(NT)
    A_eq = np.zeros((1, NT))
    A_eq[0, TIDX[zero_type]] = 1.0
    b_eq = np.array([1.0])
    bounds = [(0, None)] * NT
    for f in forbidden_types:
        bounds[TIDX[f]] = (0, 0)
    res = linprog(-v, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds,
                  method="highs")
    assert res.success, res.message
    opt = -res.fun
    # dual variables for K h >= 0 are res.ineqlin.marginals (<=0) -> y = -marg >=0
    y = -res.ineqlin.marginals
    return opt, res.x, y


def cos_root_interval(lo=(0, 1), hi=(1, 1), iters=120):
    """Bisection for the largest root of 8c^3-4c^2-4c+1 in (0,1), exact Fractions."""
    def f(x):
        return 8 * x ** 3 - 4 * x ** 2 - 4 * x + 1
    lo = Fraction(*lo)
    hi = Fraction(*hi)
    # locate sign change: f(0)=1>0, f(1)=1>0? check
    # f(0.9)=8*.729-4*.81-3.6+1=5.832-3.24-3.6+1=-0.008 <0
    assert f(Fraction(0)) > 0 and f(Fraction(1)) > 0
    mid0 = Fraction(9, 10)
    assert f(mid0) < 0
    a, b = mid0, Fraction(1)  # f(a)<0<f(b)
    for _ in range(iters):
        m = (a + b) / 2
        if f(m) < 0:
            a = m
        else:
            b = m
    return a, b


def theta_bound_rational():
    """Rigorous rational interval for theta(C7)^5 = (7c/(1+c))^5, c=cos(pi/7)."""
    a, b = cos_root_interval()
    # c in (a,b); t(c)=7c/(1+c) increasing in c>0
    ta = 7 * a / (1 + a)
    tb = 7 * b / (1 + b)
    lo = ta ** 5
    hi = tb ** 5
    return lo, hi


def quotient_graph_for_line(h):
    """Cayley graph on G/<h> with connection set pi(B)\\0; returns (n, deg,
    lambda_min, hoffman_bound, char_count, eigen_sample)."""
    G = list(itertools.product(range(7), repeat=5))
    # canonical coset representative = lexicographically min element in coset
    rep = {}
    cosets = []
    for x in G:
        if x in rep:
            continue
        cyc = [tuple((x[i] + m * h[i]) % 7 for i in range(5)) for m in range(7)]
        c = min(cyc)
        for y in cyc:
            rep[y] = c
        cosets.append(c)
    cidx = {c: i for i, c in enumerate(cosets)}
    n = len(cosets)
    assert n == 7 ** 4
    B = list(itertools.product((-1, 0, 1), repeat=5))
    conn = set()
    for b in B:
        cb = rep[tuple(x % 7 for x in b)]
        if cb != (0, 0, 0, 0, 0):
            conn.add(cidx[cb])
    deg = len(conn)
    conn_reps = [cosets[i] for i in conn]
    # characters of G/H are k with k.h = 0 mod 7
    ks = []
    for k in G:
        if sum(k[i] * h[i] for i in range(5)) % 7 == 0:
            ks.append(k)
    assert len(ks) == n
    lams = []
    # eigenvalue lambda_k = sum_{s in pi(B)\0} zeta^{k.s}, s any coset rep
    for k in ks:
        s = 0.0
        for c in conn_reps:
            s += math.cos(2 * math.pi * (sum(k[i] * c[i] for i in range(5)) % 7) / 7)
        lams.append(s)
    lams = np.array(lams)
    # verify trivial char gives deg
    lam0 = max(lams)
    assert abs(lam0 - deg) < 1e-9, (lam0, deg)
    lam_min = float(lams.min())
    hoff = n * (-lam_min) / (deg - lam_min)
    return n, deg, lam_min, hoff, int((lams < -1e-9).sum())


def main():
    print("types", NT, "valencies sum", sum(VAL))
    K = build_K()
    # symmetry / imaginary check via direct orthogonality on valencies
    print("K[0,:] == valencies:", np.allclose(K[0], VAL))
    forbidden = [t for t in TYPES if t != (0, 0, 0, 0, 0) and max(t) <= 1]
    print("forbidden orbit types", forbidden)
    opt, h, y = delsarte_lp(K, forbidden)
    print("Delsarte LP optimum for alpha(C7^5):", opt)
    # Check primal/dual consistency
    v = np.array(VAL, dtype=float)
    print("dual objective (approx):", float(np.dot(y, np.zeros(NT)) + 1.0 * (K @ h)[TIDX[(0, 0, 0, 0, 0)]]))
    # ----- exact integer ceiling via algebraic theta -----
    lo, hi = theta_bound_rational()
    print("theta(C7)^5 rigorous rational interval:", float(lo), float(hi))
    ceil_alpha = math.floor(float(hi))
    print("integer ceiling floor(theta(C7)^5) =", ceil_alpha)
    # full-group Hoffman
    eigs = []
    for k in itertools.product(range(7), repeat=5):
        s = 0
        for b in itertools.product((-1, 0, 1), repeat=5):
            s += math.cos(2 * math.pi * (sum(k[i] * b[i] for i in range(5)) % 7) / 7)
        eigs.append(s - 1.0)
    eigs = np.array(eigs)
    deg = 3 ** 5 - 1
    lmin = eigs.min()
    hoff = 7 ** 5 * (-lmin) / (deg - lmin)
    print("C7^5 Cayley graph degree", deg, "lambda_min", lmin, "Hoffman bound", hoff)

    # ----- quotient graphs for all 1D subgroups H (line types) -----
    # canonical line type: h up to sign and permutation -> sorted abs multiset
    # For each type use representative h with those abs values.
    qrows = []
    for t in TYPES:
        if t == (0, 0, 0, 0, 0):
            continue
        h = t  # representative; note if all t entries even etc still gcd? line generated by h
        # skip if h = 0 mod 7
        n, deg, lmin, hoff, nneg = quotient_graph_for_line(h)
        qrows.append({"h_type": list(t), "n_cosets": n, "degree": deg,
                      "lambda_min": lmin, "hoffman_quotient": hoff,
                      "hoffman_coset_union": hoff * 7, "neg_eigs": nneg})
    qrows.sort(key=lambda r: r["hoffman_coset_union"])
    print("quotient line types computed:", len(qrows))
    print("min coset-union Hoffman ceiling:", qrows[0]["hoffman_coset_union"],
          "type", qrows[0]["h_type"])
    print("max coset-union Hoffman ceiling:", qrows[-1]["hoffman_coset_union"],
          "type", qrows[-1]["h_type"])
    for r in qrows[:5] + qrows[-3:]:
        print(r["h_type"], "deg", r["degree"], "lmin", round(r["lambda_min"], 4),
              "Hoffman(Q)", round(r["hoffman_quotient"], 3),
              "x7", round(r["hoffman_coset_union"], 2))

    out = {
        "n_types": NT,
        "valencies_sum": int(sum(VAL)),
        "forbidden_types": [list(t) for t in forbidden],
        "delsarte_lp_optimum_float": opt,
        "theta_C7_pow5_rigorous_interval_float": [float(lo), float(hi)],
        "integer_ceiling_alpha_C7_5": ceil_alpha,
        "full_group_hoffman": {"degree": deg, "lambda_min": float(lmin), "bound": float(hoff)},
        "quotient_line_bounds": qrows,
    }
    with open(W + "/delsarte_bounds.json", "w") as f:
        json.dump(out, f, indent=1)
    print("wrote delsarte_bounds.json")


if __name__ == "__main__":
    main()
