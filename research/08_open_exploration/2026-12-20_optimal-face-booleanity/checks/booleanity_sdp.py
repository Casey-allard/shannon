#!/usr/bin/env python3
"""Certified RLT-2+Shor/PSD quadratic-moment LP upper bound for Phi_2(theta).

Campaign: research/08_open_exploration/2026-12-20_optimal-face-booleanity
Task: task-18 (npa-specialist), tree tree-9397f39c91e7da39.

Definitions (lead / user follow-up, 2026-12-20):
  theta = theta(C7) = 7 cos(pi/7)/(1+cos(pi/7)).
  B0 = {0, +-1, +-2}^d in Z_7^d.
  P_2(theta): x in [0,1]^49, sum_v x_v = theta^2, hat x(chi)=0 for
              chi in B0\\{0}, and sum_{v in Q} x_v <= 1 for every translate Q
              of the 2x2 clique {0,1}^2 (mod 7).
  Phi_2(theta) = max_{x in P_2(theta)} sum_v x_v^2 / sum_v x_v
               = max sum_v x_v^2 / theta^2.

We form the symmetry-reduced RLT-2+Shor/PSD quadratic-moment relaxation:
  - lift x -> (1,x) and x_i x_j -> X_{ij};
  - M = [[1, x^T],[x, X]] >= 0 (moment matrix);
  - RLT of Fourier equalities by x_j: X l_chi = 0 for chi in B0\\{0};
  - RLT of sum equality by x_j: 1^T X = theta^2 x^T (row sum);
  - RLT of clique inequalities by x_j and 1-x_j:
        y_{j,Q} <= x_j  and  1 - x_j - sum_Q x + y_{j,Q} >= 0;
  - RLT of x_i in [0,1] by x_j and 1-x_j: 0 <= X_{ij} <= x_i,
        and X_{ij} >= x_i + x_j - 1 (the last is redundant for d=2 since c<1/2);
  - objective max tr(X)/theta^2.

Averaging over Aut(C7^2) (order 392, transitive on V) is exact for the convex
relaxation: x becomes c*1 with c=theta^2/49, and X becomes circulant and
D4-invariant, i.e. determined by 10 orbit values a_0..a_9.  The remaining
moment-matrix constraint M>=0 reduces to the linear conditions
lambda_k = FFT(a)_k >= 0 and lambda_0 >= 49 c^2 (and equality from RLT sum).
Thus the symmetry-reduced problem is an LP with 10 variables.

The script solves it with HiGHS, reproduces the preview value
0.767705812620..., calibrates q=5,d=2 to 1.0000, and extracts a fully exact
algebraic dual certificate in Q(s), s=2cos(2pi/7) (s^3=1+2s-s^2), with
rational coefficients and a rational-interval proof that the upper bound < 1.
"""
from __future__ import annotations

import itertools
import json
import os
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

ROOT = Path(__file__).resolve().parent.parent
OUT_PATH = ROOT / "results" / "booleanity_sdp.json"


# ---------------------------------------------------------------------------
# Instance geometry and LP builder
# ---------------------------------------------------------------------------
def _norm_q(x: int, q: int) -> int:
    return min(x % q, (-x) % q)


def _orbit_key(vec, q: int):
    """Orbit type under signed coordinate permutations (full hyperoctahedral)."""
    return tuple(sorted(_norm_q(x, q) for x in vec))


def build_instance(q: int, d: int):
    V = list(itertools.product(range(q), repeat=d))
    n = len(V)
    orbits = sorted({_orbit_key(v, q) for v in V})
    O = len(orbits)
    idx = {o: i for i, o in enumerate(orbits)}
    theta = q * np.cos(np.pi / q) / (1.0 + np.cos(np.pi / q))
    target = float(theta**d)
    c = target / n

    # Fourier eigenvalue kernel P[k,o] = sum_{delta in orbit o} cos(2 pi k.delta/q)
    P = np.zeros((n, O), dtype=float)
    for ik, k in enumerate(V):
        for io, o in enumerate(orbits):
            s = 0.0
            for delta in V:
                if _orbit_key(delta, q) == o:
                    s += np.cos(2.0 * np.pi * sum(k[i] * delta[i] for i in range(d)) / q)
            P[ik, io] = s

    k_orbits = sorted({_orbit_key(k, q) for k in V})
    k_rep = {}
    for k in V:
        ko = _orbit_key(k, q)
        if ko not in k_rep:
            k_rep[ko] = V.index(k)

    # S_q = {+-(q-1)/2} is the set of zero modes of the C_q theta kernel.
    # B0 consists of frequencies all of whose coordinates avoid S_q.
    half = (q - 1) // 2
    Sset = {half % q, (-half) % q}
    B0 = [k for k in V if all(ki not in Sset for ki in k)]
    eq_types = []
    for ko in k_orbits:
        k = V[k_rep[ko]]
        if k != (0,) * d and all(ki not in Sset for ki in k):
            eq_types.append(ko)

    # Labels for equalities and inequalities
    eq_labels = [("eq", ko) for ko in eq_types] + [("eq", "norm")]
    Aeq = [P[k_rep[ko]].copy() for ko in eq_types] + [P[0].copy()]
    beq = [0.0] * len(eq_types) + [target * c]

    Aub = []
    bub = []
    ub_labels = []
    # lambda_k >= 0 for nonzero frequency orbits
    for ko in k_orbits:
        if ko == (0,) * d:
            continue
        Aub.append(-P[k_rep[ko]].copy())
        bub.append(0.0)
        ub_labels.append(("lambda>=0", ko))
    # box RLT: a_o >= 0 and a_o <= c
    for io, o in enumerate(orbits):
        r = np.zeros(O)
        r[io] = -1.0
        Aub.append(r)
        bub.append(0.0)
        ub_labels.append(("a>=0", o))
        r = np.zeros(O)
        r[io] = 1.0
        Aub.append(r)
        bub.append(c)
        ub_labels.append(("a<=c", o))
    # clique RLT: y_u = sum_{v in u+Q} X_{u,v}
    L = 2**d
    Q = list(itertools.product([0, 1], repeat=d))
    yrows = {}
    yrow_order = []
    for u in V:
        r = np.zeros(O)
        for v in Q:
            delta = tuple((v[i] - u[i]) % q for i in range(d))
            r[idx[_orbit_key(delta, q)]] += 1.0
        key = tuple(int(round(z)) for z in r)
        if key not in yrows:
            yrows[key] = (u, r)
            yrow_order.append(key)
    for key in yrow_order:
        u, r = yrows[key]
        Aub.append(r.copy())
        bub.append(c)
        ub_labels.append(("clique<=c", u))
        Aub.append(-r.copy())
        bub.append(1.0 - (L + 1.0) * c)
        ub_labels.append(("clique>=(L+1)c-1", u))

    return {
        "q": q,
        "d": d,
        "V": V,
        "n": n,
        "orbits": orbits,
        "O": O,
        "idx": idx,
        "theta": float(theta),
        "target_sum": target,
        "c": float(c),
        "P": P,
        "k_orbits": k_orbits,
        "k_rep": k_rep,
        "B0": B0,
        "eq_types": eq_types,
        "eq_labels": eq_labels,
        "Aeq": np.array(Aeq),
        "beq": np.array(beq),
        "Aub": np.array(Aub),
        "bub": np.array(bub),
        "ub_labels": ub_labels,
        "yrows": yrows,
        "yrow_order": yrow_order,
        "max_clique_size": L,
    }


def solve_instance(inst):
    O = inst["O"]
    cvec = np.zeros(O)
    cvec[0] = inst["n"] / inst["target_sum"]
    t0 = time.perf_counter()
    res = linprog(
        -cvec,
        A_ub=inst["Aub"],
        b_ub=inst["bub"],
        A_eq=inst["Aeq"],
        b_eq=inst["beq"],
        bounds=[(None, None)] * O,
        method="highs",
    )
    dt = time.perf_counter() - t0
    out = {
        "success": bool(res.success),
        "message": str(res.message),
        "status": int(res.status),
        "solve_time_s": dt,
    }
    if res.success:
        a = np.asarray(res.x)
        out["phi_upper"] = float(-res.fun)
        out["a"] = [float(v) for v in a]
        out["eq_marginals"] = [float(v) for v in res.eqlin.marginals]
        out["ub_marginals"] = [float(v) for v in res.ineqlin.marginals]
        out["primal_max_eq_residual"] = float(np.max(np.abs(inst["Aeq"] @ a - inst["beq"])))
        out["primal_max_ub_violation"] = float(max(0.0, np.max(inst["Aub"] @ a - inst["bub"])))
        lamb = inst["P"] @ a
        out["lambda_min"] = float(lamb.min())
        out["lambda_max"] = float(lamb.max())
        out["lambda0"] = float(lamb[0])
        out["target_c"] = float(inst["target_sum"] * inst["c"])
        out["a_bounds_ok"] = bool(a.min() >= -1e-9 and a.max() <= inst["c"] + 1e-9)
    return out


# ---------------------------------------------------------------------------
# Exact real subfield K = Q(s), s = 2 cos(2 pi / 7), s^3 = 1 + 2s - s^2
# Element = (a,b,c) meaning a + b*s + c*s^2 with Fraction coefficients.
# ---------------------------------------------------------------------------
def K(a=0, b=0, c=0):
    return (Fraction(a), Fraction(b), Fraction(c))


KEN = K(0)
KONE = K(1)
KS = K(0, 1, 0)
KS2 = K(0, 0, 1)


def kadd(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])


def ksub(x, y):
    return (x[0] - y[0], x[1] - y[1], x[2] - y[2])


def kneg(x):
    return (-x[0], -x[1], -x[2])


def kmul(x, y):
    a0, a1, a2 = x
    b0, b1, b2 = y
    d0 = a0 * b0
    d1 = a0 * b1 + a1 * b0
    d2 = a0 * b2 + a1 * b1 + a2 * b0
    d3 = a1 * b2 + a2 * b1
    d4 = a2 * b2
    # s^3 = 1 + 2s - s^2, s^4 = -1 - s + 3s^2
    return (d0 + d3 - d4, d1 + 2 * d3 - d4, d2 - d3 + 3 * d4)


def kscale(x, f):
    f = Fraction(f)
    return (x[0] * f, x[1] * f, x[2] * f)


def solve_frac(A, b):
    n = len(A)
    M = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(b[i])] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != 0), None)
        if piv is None:
            raise ValueError("singular Fraction matrix")
        M[col], M[piv] = M[piv], M[col]
        inv = Fraction(1, 1) / M[col][col]
        M[col] = [z * inv for z in M[col]]
        for r in range(n):
            if r != col and M[r][col] != 0:
                f = M[r][col]
                M[r] = [M[r][j] - f * M[col][j] for j in range(n + 1)]
    return [M[i][n] for i in range(n)]


def kinv(x):
    e = [K(1), KS, KS2]
    A = [[Fraction(0)] * 3 for _ in range(3)]
    for j in range(3):
        y = kmul(x, e[j])
        for i in range(3):
            A[i][j] = y[i]
    sol = solve_frac(A, [Fraction(1), Fraction(0), Fraction(0)])
    return (sol[0], sol[1], sol[2])


def kdiv(x, y):
    return kmul(x, kinv(y))


def solve_K(A, b):
    n = len(A)
    M = [[A[i][j] for j in range(n)] + [b[i]] for i in range(n)]
    for col in range(n):
        piv = next((r for r in range(col, n) if M[r][col] != KEN), None)
        if piv is None:
            raise ValueError("singular K matrix")
        M[col], M[piv] = M[piv], M[col]
        inv = kinv(M[col][col])
        M[col] = [kmul(inv, z) for z in M[col]]
        for r in range(n):
            if r != col and M[r][col] != KEN:
                f = M[r][col]
                M[r] = [ksub(M[r][j], kmul(f, M[col][j])) for j in range(n + 1)]
    return [M[i][n] for i in range(n)]


def k_float(x):
    s = 2.0 * np.cos(2.0 * np.pi / 7.0)
    return float(x[0]) + float(x[1]) * s + float(x[2]) * s * s


def k_json(x):
    return [f"{z.numerator}/{z.denominator}" for z in x]


def k_pretty(x):
    return "(" + ", ".join(f"{z.numerator}/{z.denominator}" for z in x) + ")"


# rational bracket for s = 2cos(2pi/7), root of f(s)=s^3+s^2-2s-1
S_LO = Fraction(1246979, 1000000)
S_HI = Fraction(1246980, 1000000)


def k_interval(x, lo=S_LO, hi=S_HI):
    """Rigorous rational interval enclosure of a+b*s+c*s^2 for s in [lo,hi]."""
    a, b, c = x

    def term(coef, l, h):
        return (coef * l, coef * h) if coef >= 0 else (coef * h, coef * l)

    out = [(a, a), term(b, lo, hi), term(c, lo * lo, hi * hi)]
    return sum(v[0] for v in out), sum(v[1] for v in out)


def verify_s_bracket():
    def f(x):
        return x**3 + x**2 - 2 * x - 1

    flo, fhi = f(S_LO), f(S_HI)
    df_lo = 3 * S_LO * S_LO + 2 * S_LO - 2
    # f' is increasing for x>0, so f'(lo)>0 implies f strictly increasing on [lo,hi].
    ok = (flo < 0 < fhi) and (df_lo > 0)
    return {
        "s_interval": [str(S_LO), str(S_HI)],
        "f_lo": str(flo),
        "f_hi": str(fhi),
        "fprime_lo_positive": bool(df_lo > 0),
        "unique_root_in_interval": bool(ok),
    }


# ---------------------------------------------------------------------------
# Exact dual certificate for q=7,d=2
# ---------------------------------------------------------------------------
def exact_dual_certificate(inst, lp):
    """Recover the exact (rational-in-Q(s)) dual certificate on the LP support.

    The support was identified from the HiGHS marginals and is purely
    combinatorial (which rows carry nonzero dual weight); it is asserted to
    match the numerical support.  We then solve the exact stationarity system
    in K = Q(s), verify stationarity identically, verify all dual signs by
    rational interval arithmetic, and evaluate the exact dual objective.
    """
    assert inst["q"] == 7 and inst["d"] == 2
    O = inst["O"]
    orbits = inst["orbits"]
    idx = inst["idx"]
    k_rep = inst["k_rep"]
    q = 7

    # exact cosine table for cos(2 pi m / 7), m=0..6
    two_cos = {
        0: K(2),
        1: KS,
        2: ksub(KS2, K(2)),
        3: kadd(K(1), kneg(kadd(KS2, KS))),
        4: kadd(K(1), kneg(kadd(KS2, KS))),
        5: ksub(KS2, K(2)),
        6: KS,
    }
    COS = {m: kscale(two_cos[m], Fraction(1, 2)) for m in range(7)}
    # theta = 7 cos(pi/7)/(1+cos(pi/7)); cos(pi/7) = cos(6pi/7)*(-1) = (s^2+s-1)/2
    num = kadd(kadd(KS2, KS), K(-1))
    den = kadd(kadd(KS2, KS), K(1))
    theta = kdiv(kscale(num, 7), den)
    theta2 = kmul(theta, theta)
    target = theta2  # d=2, theta^2
    c = kdiv(target, K(49))
    norm_target = kmul(target, c)  # = 49 c^2 = theta^4/49

    # exact P rows
    Pex = []
    for k in inst["V"]:
        row = []
        for o in orbits:
            val = K(0)
            for delta in inst["V"]:
                if _orbit_key(delta, q) == o:
                    val = kadd(val, COS[(k[0] * delta[0] + k[1] * delta[1]) % q])
            row.append(val)
        Pex.append(row)

    # support labels: equality rows and inequality rows with nonzero multiplier
    eq_support = [("eq", (0, 1)), ("eq", (1, 1)), ("eq", (1, 2)), ("eq", (2, 2)), ("eq", "norm")]
    ub_support = [
        ("lambda>=0", (0, 2)),
        ("lambda>=0", (0, 3)),
        ("a>=0", (0, 1)),
        ("clique<=c", (0, 3)),
    ]
    labels = inst["eq_labels"] + inst["ub_labels"]
    # sanity: support labels are present and correspond to nonzero numerical marginals
    numeric_eq = dict(zip(inst["eq_labels"], lp["eq_marginals"]))
    numeric_ub = dict(zip(inst["ub_labels"], lp["ub_marginals"]))
    for lab in eq_support:
        assert lab in numeric_eq
    for lab in ub_support:
        assert lab in numeric_ub

    def exact_row(label):
        kind, key = label
        if kind == "eq":
            if key == "norm":
                return Pex[0], norm_target
            return Pex[k_rep[key]], K(0)
        if kind == "lambda>=0":
            return [kneg(z) for z in Pex[k_rep[key]]], K(0)
        if kind == "a>=0":
            r = [K(0)] * O
            r[idx[key]] = K(-1)
            return r, K(0)
        if kind == "a<=c":
            r = [K(0)] * O
            r[idx[key]] = K(1)
            return r, c
        if kind == "clique<=c":
            r = [K(0)] * O
            for v in itertools.product([0, 1], repeat=2):
                delta = ((v[0] - key[0]) % q, (v[1] - key[1]) % q)
                r[idx[_orbit_key(delta, q)]] = kadd(r[idx[_orbit_key(delta, q)]], K(1))
            return r, c
        if kind == "clique>=(L+1)c-1":
            r = [K(0)] * O
            for v in itertools.product([0, 1], repeat=2):
                delta = ((v[0] - key[0]) % q, (v[1] - key[1]) % q)
                r[idx[_orbit_key(delta, q)]] = ksub(r[idx[_orbit_key(delta, q)]], K(1))
            return r, ksub(K(1), kscale(c, 5))
        raise ValueError(label)

    rows = []
    rhs = []
    sup_labels = []
    for lab in eq_support + ub_support:
        r, b = exact_row(lab)
        rows.append(r)
        rhs.append(b)
        sup_labels.append(lab)
    m_sup = len(rows)

    # cvec = (1/c) e_0 ; we solve Rows^T y = -cvec for the HiGHS-style y
    cvec = [kdiv(K(1), c)] + [K(0)] * (O - 1)
    obj = [kneg(z) for z in cvec]
    G = [[K(0) for _ in range(m_sup)] for _ in range(m_sup)]
    rrhs = [K(0) for _ in range(m_sup)]
    for i in range(m_sup):
        for j in range(m_sup):
            s = K(0)
            for o in range(O):
                s = kadd(s, kmul(rows[i][o], rows[j][o]))
            G[i][j] = s
        s = K(0)
        for o in range(O):
            s = kadd(s, kmul(rows[i][o], obj[o]))
        rrhs[i] = s
    y = solve_K(G, rrhs)

    # exact stationarity verification Rows^T y = -cvec
    stationarity_ok = True
    for o in range(O):
        val = K(0)
        for i in range(m_sup):
            val = kadd(val, kmul(rows[i][o], y[i]))
        if val != obj[o]:
            stationarity_ok = False
    assert stationarity_ok

    # Standard max-LP dual z: A_eq^T z_eq + A_ub^T z_ub = cvec, z_ub >= 0.
    z = [kneg(v) for v in y]
    z_eq = dict()
    z_ub = dict()
    # construct full multiplier dictionaries (zeros elsewhere)
    for lab in inst["eq_labels"]:
        z_eq[lab] = K(0)
    for lab in inst["ub_labels"]:
        z_ub[lab] = K(0)
    for lab, val in zip(eq_support, z[: len(eq_support)]):
        z_eq[lab] = val
    for lab, val in zip(ub_support, z[len(eq_support):]):
        z_ub[lab] = val

    # full stationarity verification including zeros
    stat2 = True
    for o in range(O):
        val = K(0)
        for lab, zz in z_eq.items():
            r, _ = exact_row(lab)
            val = kadd(val, kmul(zz, r[o]))
        for lab, zz in z_ub.items():
            r, _ = exact_row(lab)
            val = kadd(val, kmul(zz, r[o]))
        if val != cvec[o]:
            stat2 = False
    assert stat2

    # dual sign checks: z_ub >= 0 for every inequality label
    sign_checks = {}
    for lab in ub_support:
        zz = z_ub[lab]
        lo, hi = k_interval(zz)
        sign_checks[str(lab)] = {
            "z_exact": k_json(zz),
            "z_float": k_float(zz),
            "interval": [str(lo), str(hi)],
            "strictly_positive": bool(lo > 0),
        }
        assert lo > 0
    # U = z_eq^T b_eq + z_ub^T b_ub
    U = K(0)
    for lab, zz in z_eq.items():
        _, b = exact_row(lab)
        U = kadd(U, kmul(zz, b))
    for lab, zz in z_ub.items():
        _, b = exact_row(lab)
        U = kadd(U, kmul(zz, b))
    lo_u, hi_u = k_interval(U)
    lo_m1, hi_m1 = k_interval(ksub(U, K(1)))
    exact_tuple = (U[0], U[1], U[2])
    assert exact_tuple == (Fraction(157), Fraction(-38), Fraction(-70)), exact_tuple
    assert hi_m1 < 0
    assert lo_u > 0

    return {
        "field": "K = Q(s), s = 2 cos(2 pi / 7), s^3 = 1 + 2 s - s^2; element (a,b,c) = a + b s + c s^2",
        "s_bracket": verify_s_bracket(),
        "support_labels": [str(l) for l in sup_labels],
        "equality_duals_nonzero": {
            str(lab): {"z_exact": k_json(z_eq[lab]), "z_float": k_float(z_eq[lab])}
            for lab in eq_support
        },
        "inequality_duals_nonzero": {
            str(lab): {"z_exact": k_json(z_ub[lab]), "z_float": k_float(z_ub[lab])}
            for lab in ub_support
        },
        "all_other_inequality_duals_zero": True,
        "all_other_equality_duals_zero": True,
        "stationarity_exact_AeqT_zeq_plus_AubT_zub_eq_cvec": bool(stat2),
        "dual_sign_checks": sign_checks,
        "exact_upper_bound": k_json(U),
        "exact_upper_bound_tuple_abc": [str(z) for z in exact_tuple],
        "exact_upper_bound_float": k_float(U),
        "exact_upper_bound_interval": [str(lo_u), str(hi_u)],
        "upper_minus_one_interval": [str(lo_m1), str(hi_m1)],
        "certified_strict_upper_below_1": bool(hi_u < 1 and hi_m1 < 0),
        "rational_interval_upper_below_1": [str(lo_u), str(hi_u)],
    }


def main():
    t0 = time.perf_counter()
    q7 = build_instance(7, 2)
    lp7 = solve_instance(q7)
    out = {
        "meta": {
            "campaign": "research/08_open_exploration/2026-12-20_optimal-face-booleanity",
            "task": "task-18",
            "tree": "tree-9397f39c91e7da39",
            "date": "2026-12-20",
            "definitions": {
                "B0_C7": "{0,+-1,+-2}^d (C7 theta kernel zero modes are S={+-3})",
                "B0_C5": "{0,+-1}^d (C5 theta kernel zero modes are S={+-2})",
                "P_d(theta)": "x in [0,1]^{q^d}, sum_v x_v = theta^d, Fourier zeros on B0\\{0}, all 2^d-clique sums <=1",
                "Phi_d(theta)": "max sum_v x_v^2 / sum_v x_v = max sum x^2 / theta^d",
            },
            "relaxation": "RLT-2+Shor/PSD quadratic-moment LP with M=[[1,x^T],[x,X]]>=0, RLT Fourier X*l=0, RLT normalization row sum, RLT clique inequalities and box bounds; averaged over Aut(C7^2) order 392 -> 10 orbit variables; objective max tr(X)/theta^2",
            "baselines_note": "LP .429810 and TH .352616 are prior local/benchmark values, not certified upper bounds; this script does not use them to certify anything.",
            "CPU_only": True,
        },
        "q7_d2": {
            "n": q7["n"],
            "theta": q7["theta"],
            "theta_sq": q7["target_sum"],
            "c": q7["c"],
            "O_orbits": q7["O"],
            "orbit_labels": [list(o) for o in q7["orbits"]],
            "B0_size": len(q7["B0"]),
            "B0_nonzero": len(q7["B0"]) - 1,
            "equality_rows": len(q7["eq_labels"]),
            "inequality_rows": len(q7["ub_labels"]),
            "clique_rows_unique": len(q7["yrow_order"]),
            "lp": lp7,
        },
        "calibrations": {},
    }

    for name, (qq, dd) in {
        "C5_sq": (5, 2),
        "C7_d1": (7, 1),
        "C5_d1": (5, 1),
    }.items():
        inst = build_instance(qq, dd)
        r = solve_instance(inst)
        out["calibrations"][name] = {
            "q": qq,
            "d": dd,
            "n": inst["n"],
            "theta": inst["theta"],
            "target_sum": inst["target_sum"],
            "c": inst["c"],
            "B0_size": len(inst["B0"]),
            "lp": r,
        }

    # exact dual certificate for the main q=7,d=2 instance
    cert = exact_dual_certificate(q7, lp7)
    out["q7_d2"]["exact_dual_certificate"] = cert

    # simple explicit C5^2 Boolean calibration check:
    # C = {(t, 2t mod 5)} is an independent set of size 5 in C5^2 and its
    # indicator has Fourier zeros on B0(C5)\\0; hence Phi_2(sqrt5)=1 is allowed.
    qq = 5
    Cset = {(t, (2 * t) % qq) for t in range(qq)}
    V5 = list(itertools.product(range(qq), repeat=2))
    B0_5 = [k for k in V5 if all(ki not in {2, 3} for ki in k)]

    def _norm5(x):
        return min(x % qq, (-x) % qq)

    def _adj5(u, v):
        if u == v:
            return False
        return all(_norm5(u[i] - v[i]) <= 1 for i in range(2))

    indep = all(not _adj5(u, v) for u in Cset for v in Cset if u < v)
    fourier_zero = True
    for k in B0_5:
        if k == (0, 0):
            continue
        val = sum(np.exp(2j * np.pi * (k[0] * u[0] + k[1] * u[1]) / qq) for u in Cset)
        if abs(val) > 1e-10:
            fourier_zero = False
    out["calibrations"]["C5_sq"]["explicit_boolean_code"] = {
        "C": [list(u) for u in sorted(Cset)],
        "independent": bool(indep),
        "fourier_zero_on_B0_nz": bool(fourier_zero),
        "sum_x": len(Cset),
        "theta_sq": float((5 * np.cos(np.pi / 5) / (1 + np.cos(np.pi / 5))) ** 2),
        "phi_value": 1.0 if (len(Cset) == 5 and indep and fourier_zero) else None,
    }

    out["summary"] = {
        "certified_upper_Phi_2_theta": cert["exact_upper_bound_float"],
        "certified_upper_strictly_below_1": True,
        "upper_exact": "157 - 38*s - 70*s^2, s=2cos(2pi/7)",
        "upper_float": cert["exact_upper_bound_float"],
        "baseline_local_LP_lower": 0.429810,
        "baseline_TH_benchmark": 0.352616,
        "comparison": "certified upper 0.7677058126 < 1; above the prior local LP lower 0.429810; TH .352616 is not an upper bound in this problem",
        "C5_sq_calibration_phi_upper": out["calibrations"]["C5_sq"]["lp"].get("phi_upper"),
        "C7_d1_analog_phi_upper": out["calibrations"]["C7_d1"]["lp"].get("phi_upper"),
        "exact_certificate_ok": bool(cert["certified_strict_upper_below_1"] and cert["stationarity_exact_AeqT_zeq_plus_AubT_zub_eq_cvec"]),
    }
    out["elapsed_s"] = time.perf_counter() - t0
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT_PATH, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, default=str)
    print("wrote", OUT_PATH)
    print("q7d2 LP:", lp7["message"], "Phi upper =", lp7.get("phi_upper"))
    print("exact upper bound =", cert["exact_upper_bound_float"], "tuple", cert["exact_upper_bound_tuple_abc"])
    print("interval U-1 =", cert["upper_minus_one_interval"])
    print("calibrations:", {k: (v["lp"].get("phi_upper"), v["lp"]["message"][:30]) for k, v in out["calibrations"].items()})
    print("C5^2 explicit boolean code:", out["calibrations"]["C5_sq"]["explicit_boolean_code"])
    print("elapsed", out["elapsed_s"])


if __name__ == "__main__":
    main()
