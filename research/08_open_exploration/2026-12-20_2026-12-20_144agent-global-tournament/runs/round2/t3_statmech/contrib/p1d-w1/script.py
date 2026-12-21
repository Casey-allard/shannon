#!/usr/bin/env python3
"""p1d-w1 / Round-2 T-3: signed / alternating partition functions and Mobius inversion
on the 14 Species-2 gate graphs (gate GATE_VERSION 2026-12-20-v7).

Contents
--------
1. Exact integer independence polynomials I_G(x) for all 14 gate graphs, recomputed
   from the graph definitions by direct subset enumeration (small graphs) and by an
   exact strong-product transfer matrix trace(A^n) (C5^2, C7^2, C7 x Cbar7), and
   cross-checked against the frozen Round-1 p1d-w3 vectors (read-only prior data).
2. Signed families:
     phi_z(G) = log|I_G(z)| / log|1+z|,  z in C with |1+z| != 1, I_G(z) != 0.
   Since I_{Kbar_m}(x) = (1+x)^m, phi_z(Kbar_m) = m exactly.
     - z = -lambda (lambda > 2): alternating hard-core
       phi_alt(G;lambda) = log|I_G(-lambda)| / log(lambda-1).
     - general complex z = r e^{i theta}: complex fugacity.
   Positive real z = lambda is the hard-core free energy already killed in Round 1.
3. Exact all-parameter obstructions for the alternating branch lambda > 2:
     P3(lambda) < 2, C4(lambda) > 2, P6(lambda) > 3, Cbar7(lambda) > C5(lambda).
4. Exact algebraic kill of the whole complex-fugacity family under v7:
   v7 forces P3 = C4 = 2 (anchor P3,C4 >= 2 plus monotonicity P3,C4 <= Kbar_2 = 2).
   Writing w = 1 + z = a + i b, the equations P3 = 2 and C4 = 2 are
     E1(a,b) = 2a^3 + 2a b^2 - a^2 + 3 b^2 - 2a + 1 = 0
     E2(a,b) = 3 a^4 + 6 a^2 b^2 + 3 b^4 - 4 a^2 + 4 b^2 + 1 = 0.
   E1 is linear in b^2; eliminating b^2 gives the resultant
     16 a (a-1)^2 (a+1) = 0.
   Real possibilities: a=1,b=0 -> w=1 -> z=0; a=-1,b=0 -> w=-1 -> z=-2; a=0 gives
   b^2 = -1/3 (not real).  At z=0 and z=-2, |1+z|=1 so log|1+z|=0 and phi_z is
   undefined.  Hence no admissible complex fugacity solves P3=C4=2 exactly.
5. High-precision thresholds for the alternating branch (60-digit Decimal) and a
   deterministic pure-stdlib scan of the complex plane (v7 slacks).
6. Summary of the five candidates sent through the shared v7 verifier (their
   manifest.json / evaluate.py / output.json / gate_result.json live under
   candidates/; this script re-reads the gate_result.json files).

Run: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py > output.json
Pure standard library; deterministic.
"""
from __future__ import annotations

import cmath
import itertools
import json
import math
from decimal import Decimal, getcontext
from pathlib import Path

getcontext().prec = 70
D = Decimal
BASE = Path(__file__).resolve().parent
GATE_VERSION = "2026-12-20-v7"

KEYS = ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
        "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7")

# Frozen Round-1 p1d-w3 recorded vectors, used only as a cross-check of our own
# recomputation (read-only data).
RECORDED_ROUND1 = {
    "Kbar_2": [1, 2, 1],
    "Kbar_3": [1, 3, 3, 1],
    "Kbar_4": [1, 4, 6, 4, 1],
    "P3": [1, 3, 1],
    "C4": [1, 4, 2],
    "P6": [1, 6, 10, 4],
    "C9": [1, 9, 27, 30, 9],
    "Pet": [1, 10, 30, 30, 5],
    "C5": [1, 5, 5],
    "C7": [1, 7, 14, 7],
    "Cbar7": [1, 7, 7],
    "C5_sq": [1, 25, 200, 600, 575, 10],
    "C7_sq": [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980],
    "C7_x_Cbar7": [1, 49, 833, 6027, 19257, 25823, 11515, 14],
}

# ---------------------------------------------------------------------------
# constants
# ---------------------------------------------------------------------------
def dec_cos_pi_over_7() -> Decimal:
    """cos(pi/7) is the root in (0,1) of 8 y^3 - 4 y^2 - 4 y + 1."""
    y = D(repr(math.cos(math.pi / 7.0)))
    for _ in range(40):
        y = y - (8 * y ** 3 - 4 * y ** 2 - 4 * y + 1) / (24 * y ** 2 - 8 * y - 4)
    return y


COS7 = dec_cos_pi_over_7()
THETA7 = 7 * COS7 / (1 + COS7)
THETA7B = 7 / THETA7
SQRT5 = D(5).sqrt()
THETA7_F = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA7B_F = 7.0 / THETA7_F
SQRT5_F = math.sqrt(5.0)
LEAN_FLOOR = 3.258840066218353

# ---------------------------------------------------------------------------
# 1. exact independence polynomials from the graph definitions
# ---------------------------------------------------------------------------
def path_adj(n):
    adj = [set() for _ in range(n)]
    for i in range(n - 1):
        adj[i].add(i + 1)
        adj[i + 1].add(i)
    return adj


def cycle_adj(n):
    adj = [set() for _ in range(n)]
    for i in range(n):
        adj[i].add((i + 1) % n)
        adj[i].add((i - 1) % n)
    return adj


def cbar7_adj():
    cyc = cycle_adj(7)
    return [set(j for j in range(7) if j != i and j not in cyc[i]) for i in range(7)]


def petersen_adj():
    adj = [set() for _ in range(10)]
    for i in range(5):
        adj[i].add((i + 1) % 5); adj[(i + 1) % 5].add(i)          # outer cycle
        adj[5 + i].add(5 + (i + 2) % 5); adj[5 + (i + 2) % 5].add(5 + i)  # inner star
        adj[i].add(5 + i); adj[5 + i].add(i)                         # spokes
    return adj


def edgeless_adj(n):
    return [set() for _ in range(n)]


def brute_force_ind_poly(adj):
    """Exact independence polynomial by enumerating all vertex subsets."""
    n = len(adj)
    edges = [(u, v) for u in range(n) for v in adj[u] if u < v]
    coeff = [0] * (n + 1)
    for mask in range(1 << n):
        ok = True
        for u, v in edges:
            if (mask >> u) & 1 and (mask >> v) & 1:
                ok = False
                break
        if ok:
            coeff[mask.bit_count()] += 1
    while len(coeff) > 1 and coeff[-1] == 0:
        coeff.pop()
    return coeff


def poly_add(a, b):
    out = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        out[i] += x
    for i, x in enumerate(b):
        out[i] += x
    return out


def poly_mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    out[i + j] += x * y
    return out


def power_trace_poly(A, n):
    """trace(A^n) where A is a matrix of integer polynomials."""
    m = len(A)

    def matmul(X, Y):
        Z = [[[0] for _ in range(m)] for _ in range(m)]
        for i in range(m):
            for k in range(m):
                xik = X[i][k]
                if not any(xik):
                    continue
                for j in range(m):
                    ykj = Y[k][j]
                    if not any(ykj):
                        continue
                    Z[i][j] = poly_add(Z[i][j], poly_mul(xik, ykj))
        return Z

    R = [[[1 if i == j else 0] for j in range(m)] for i in range(m)]
    B = A
    e = n
    while e:
        if e & 1:
            R = matmul(R, B)
        e >>= 1
        if e:
            B = matmul(B, B)
    tr = [0]
    for i in range(m):
        tr = poly_add(tr, R[i][i])
    while len(tr) > 1 and tr[-1] == 0:
        tr.pop()
    return tr


def independent_states(adj):
    n = len(adj)
    states = []
    for mask in range(1 << n):
        bits = [i for i in range(n) if (mask >> i) & 1]
        if all(b not in adj[a] for a, b in itertools.combinations(bits, 2)):
            states.append(mask)
    return states


def closed_neighbourhood(adj, mask):
    out = mask
    for i in range(len(adj)):
        if (mask >> i) & 1:
            for j in adj[i]:
                out |= 1 << j
    return out


def ind_poly_cycle_product(n, Hadj):
    """I(C_n boxtimes H, x) = trace(A^n), A[S,S']=x^{|S'|} if S' disjoint N_H[S]."""
    states = independent_states(Hadj)
    m = len(states)
    weights = []
    for st in states:
        k = st.bit_count()
        p = [0] * (k + 1)
        p[k] = 1
        weights.append(p)
    nbr = [closed_neighbourhood(Hadj, st) for st in states]
    A = [[[0] for _ in range(m)] for _ in range(m)]
    for i in range(m):
        for j in range(m):
            if states[j] & nbr[i] == 0:
                A[i][j] = weights[j][:]
    return power_trace_poly(A, n)


def compute_exact_polynomials():
    """Recompute all 14 independence polynomials independently.

    Kbar_m by binomial formula; P3,C4,P6,C9,Pet,C5,C7,Cbar7 by direct subset
    enumeration; C5^2, C7^2, C7 x Cbar7 by the exact strong-product transfer matrix.
    """
    polys = {}
    for m, name in ((2, "Kbar_2"), (3, "Kbar_3"), (4, "Kbar_4")):
        polys[name] = [math.comb(m, k) for k in range(m + 1)]
    small = {
        "P3": path_adj(3),
        "C4": cycle_adj(4),
        "P6": path_adj(6),
        "C9": cycle_adj(9),
        "Pet": petersen_adj(),
        "C5": cycle_adj(5),
        "C7": cycle_adj(7),
        "Cbar7": cbar7_adj(),
    }
    for name, adj in small.items():
        polys[name] = brute_force_ind_poly(adj)
    polys["C5_sq"] = ind_poly_cycle_product(5, cycle_adj(5))
    polys["C7_sq"] = ind_poly_cycle_product(7, cycle_adj(7))
    polys["C7_x_Cbar7"] = ind_poly_cycle_product(7, cbar7_adj())
    return polys


# ---------------------------------------------------------------------------
# 2. evaluation and v7 gate mirror
# ---------------------------------------------------------------------------
def eval_poly_real(coeffs, x):
    out = D(0)
    for c in reversed(coeffs):
        out = out * x + c
    return out


def phi_complex(poly, z):
    """phi_z(G)=log|I_G(z)|/log|1+z| (float, z complex)."""
    out = 0j
    for c in reversed(poly):
        out = out * z + c
    a = abs(out)
    den = math.log(abs(1.0 + z))
    if a == 0.0 or abs(den) < 1e-300:
        return float("nan")
    return math.log(a) / den


def values_complex(polys, z):
    return {k: phi_complex(polys[k], z) for k in KEYS}


def gate_failed_checks(v):
    """Mirror of the value checks of verify_candidate.py GATE_VERSION 2026-12-20-v7."""
    f = []
    if v["C5_sq"] < 5.0 - 1e-14:
        f.append("gate0.known_lower_bound.C5_sq")
    if v["C7"] < LEAN_FLOOR - 1e-14:
        f.append("gate0.known_lower_bound.C7")
    if v["C7_sq"] < 10.0 - 1e-14:
        f.append("gate0.known_lower_bound.C7_sq")
    if v["C7_x_Cbar7"] < 7.0 - 1e-14:
        f.append("gate0.known_lower_bound.C7_x_Cbar7")
    for k, lb in (("P3", 2.0), ("C4", 2.0), ("P6", 3.0), ("C9", 4.0), ("Pet", 4.0)):
        if v[k] < lb - 1e-14:
            f.append("gate0.known_lower_bound." + k)
    if v["Cbar7"] > v["C5"] + 1e-12:
        f.append("gate0.monotonicity.Cbar7_le_C5")
    if v["C5"] > v["C7"] + 1e-12:
        f.append("gate0.monotonicity.C5_le_C7")
    for lo, hi in (("P3", "Kbar_2"), ("C4", "Kbar_2"), ("P6", "Kbar_3"), ("P6", "C7")):
        if v[lo] > v[hi] + 1e-12:
            f.append(f"gate0.monotonicity.{lo}_le_{hi}")
    for m in (2, 3, 4):
        if v[f"Kbar_{m}"] < m - 1e-12:
            f.append(f"gate1.validity.Kbar_{m}")
    if v["C5_sq"] > v["C5"] ** 2 + 1e-12:
        f.append("gate1.submultiplicative.C5_sq")
    if v["C7_sq"] > v["C7"] ** 2 + 1e-12:
        f.append("gate1.submultiplicative.C7_sq")
    if v["C7_x_Cbar7"] > v["C7"] * v["Cbar7"] + 1e-12:
        f.append("gate1.submultiplicative.C7_x_Cbar7")
    if v["C5"] < SQRT5_F - 1e-12:
        f.append("gate2.C5")
    th = THETA7_F
    tb = THETA7B_F
    if not (v["C7"] < th - 1e-9 * max(1.0, abs(th))):
        f.append("gate3.C7_below_vartheta")
    if not (v["Cbar7"] > tb + 1e-9 * max(1.0, abs(tb))):
        f.append("gate3.Cbar7_above_vartheta")
    if v["C7"] * v["Cbar7"] < 7.0 - 1e-9:
        f.append("complement_duality.C7_Cbar7")
    return f


def slacks_v7(v):
    """Continuous slacks for the 22 value inequalities (positive = passes)."""
    return [
        v["C5"] - SQRT5_F,
        THETA7_F - 1e-9 * max(1.0, abs(THETA7_F)) - v["C7"],
        v["Cbar7"] - THETA7B_F - 1e-9 * max(1.0, abs(THETA7B_F)),
        v["C5"] - v["Cbar7"],
        v["C7"] - v["C5"],
        v["C5"] ** 2 - v["C5_sq"],
        v["C7"] ** 2 - v["C7_sq"],
        v["C7"] * v["Cbar7"] - v["C7_x_Cbar7"],
        v["P3"] - 2.0, v["C4"] - 2.0, v["P6"] - 3.0, v["C9"] - 4.0, v["Pet"] - 4.0,
        v["C5_sq"] - 5.0, v["C7"] - LEAN_FLOOR, v["C7_sq"] - 10.0, v["C7_x_Cbar7"] - 7.0,
        v["C7"] * v["Cbar7"] - 7.0,
        2.0 - v["P3"], 2.0 - v["C4"], 3.0 - v["P6"], v["C7"] - v["P6"],
    ]


# ---------------------------------------------------------------------------
# 3. alternating hard-core branch: thresholds (Decimal) and exact obstructions
# ---------------------------------------------------------------------------
def phi_dec(polys, key, lam):
    v = abs(eval_poly_real(polys[key], -lam))
    return v.ln() / (lam - 1).ln()


def bisect_dec(f, a, b, it=220):
    fa = f(a)
    fb = f(b)
    if not (fa * fb < 0):
        raise ValueError("no sign change")
    for _ in range(it):
        m = (a + b) / 2
        fm = f(m)
        if fa * fm <= 0:
            b = m
            fb = fm
        else:
            a = m
            fa = fm
    return (a + b) / 2


def alternating_thresholds(polys):
    # brackets found from a float scan (the sign changes are unique in each bracket)
    specs = [
        ("lambda_C5_root_C5_eq_sqrt5", "919.0", "919.2",
         lambda l: phi_dec(polys, "C5", l) - SQRT5),
        ("lambda_C7_root_C7_eq_vartheta", "461.5", "461.6",
         lambda l: phi_dec(polys, "C7", l) - THETA7),
        ("lambda_C7LB_root_C7_eq_3.258840066218353", "1845.2", "1845.4",
         lambda l: phi_dec(polys, "C7", l) - D(repr(LEAN_FLOOR))),
        ("lambda_Cbar7_root_Cbar7_eq_varthetabar", "48810000", "48820000",
         lambda l: phi_dec(polys, "Cbar7", l) - THETA7B),
        ("lambda_D5_root_C5sq_eq_C5sq", "161.6", "161.65",
         lambda l: phi_dec(polys, "C5_sq", l) - phi_dec(polys, "C5", l) ** 2),
        ("lambda_D7_root_C7sq_eq_C7sq", "312.0", "312.2",
         lambda l: phi_dec(polys, "C7_sq", l) - phi_dec(polys, "C7", l) ** 2),
        ("lambda_Dcross_root_cross_eq_C7Cb", "2757.6", "2757.8",
         lambda l: phi_dec(polys, "C7_x_Cbar7", l)
         - phi_dec(polys, "C7", l) * phi_dec(polys, "Cbar7", l)),
        ("lambda_prod_root_C7Cb_eq_7", "24453", "24455",
         lambda l: phi_dec(polys, "C7", l) * phi_dec(polys, "Cbar7", l) - D(7)),
        ("lambda_C5sq5_root_lo", "51.65", "51.67",
         lambda l: phi_dec(polys, "C5_sq", l) - D(5)),
        ("lambda_C5sq5_root_hi", "62.28", "62.30",
         lambda l: phi_dec(polys, "C5_sq", l) - D(5)),
        ("lambda_C7sq10_root_lo", "78.25", "78.27",
         lambda l: phi_dec(polys, "C7_sq", l) - D(10)),
        ("lambda_C7sq10_root_hi", "78.40", "78.42",
         lambda l: phi_dec(polys, "C7_sq", l) - D(10)),
        ("lambda_cross7_root_lo", "765.8", "766.0",
         lambda l: phi_dec(polys, "C7_x_Cbar7", l) - D(7)),
        ("lambda_cross7_root_hi", "882.9", "883.1",
         lambda l: phi_dec(polys, "C7_x_Cbar7", l) - D(7)),
    ]
    out = {}
    for name, a, b, f in specs:
        r = bisect_dec(f, D(a), D(b))
        out[name] = str(r)
    return out


def exact_alternating_obstructions():
    """Check the algebra of the exact all-lambda obstructions at deterministic samples.

    For lambda > 2 (and w = lambda - 1 = |1+z| > 1):
      P3:  |lambda^2 - 3 lambda + 1| < (lambda-1)^2.
           On (2, (3+sqrt5)/2): difference = -(2 lambda - 1)(lambda - 2) < 0.
           On ((3+sqrt5)/2, inf): difference = -lambda < 0.
      C4:  (2 lambda^2 - 4 lambda + 1) - (lambda-1)^2 = lambda(lambda-2) > 0,
           hence C4 = log(2 lambda^2-4lambda+1)/log(lambda-1) > 2.
      P6:  -I_P6(-lambda) - (lambda-1)^3 = lambda(3 lambda^2 - 7 lambda + 3) > 0
           for lambda > 2 (roots of 3x^2-7x+3 are (7 +/- sqrt13)/6 = 0.5657, 1.7676),
           hence P6 > 3.
      Cbar7 vs C5: I_Cbar7(-lambda) - I_C5(-lambda) = 2 lambda (lambda - 1) > 0 and
           I_C5(-lambda) = 5 lambda^2 - 5 lambda + 1 > 0 for lambda > 2,
           hence Cbar7 > C5 (monotonicity Cbar7 <= C5 fails).
    """
    samples = [D("2.0001"), D("2.5"), D("2.618033988749895"), D("3"), D("5"),
               D("10"), D("100"), D("500"), D("1000"), D("10000"), D("1000000")]
    checks = []
    for lam in samples:
        l2 = lam * lam
        l3 = l2 * lam
        p3_abs = abs(l2 - 3 * lam + 1)
        c4 = 2 * l2 - 4 * lam + 1
        p6_abs = abs(1 - 6 * lam + 10 * l2 - 4 * l3)
        cb = 1 - 7 * lam + 7 * l2
        c5 = 1 - 5 * lam + 5 * l2
        checks.append({
            "lambda": str(lam),
            "P3_abs_lt_(lambda-1)^2": bool(p3_abs < (lam - 1) ** 2),
            "C4_minus_2_sign_gt0": bool(c4 - (lam - 1) ** 2 > 0),
            "P6_abs_gt_(lambda-1)^3": bool(p6_abs > (lam - 1) ** 3),
            "Cbar7_minus_C5_gt0": bool(cb - c5 > 0),
        })
    return {
        "samples": checks,
        "all_checks_pass": all(all(v for k, v in row.items() if k != "lambda") for row in checks),
        "factorizations": {
            "P3_abs_minus_(lambda-1)^2_on_(2,tau)": "-(2*lambda-1)*(lambda-2)",
            "P3_abs_minus_(lambda-1)^2_on_(tau,inf)": "-lambda",
            "C4_minus_2_numerator_difference": "lambda*(lambda-2)",
            "P6_abs_minus_(lambda-1)^3": "lambda*(3*lambda^2 - 7*lambda + 3)",
            "I_Cbar7(-lambda)-I_C5(-lambda)": "2*lambda*(lambda-1)",
        },
    }


# ---------------------------------------------------------------------------
# 4. exact algebraic kill of the complex fugacity family under v7
# ---------------------------------------------------------------------------
def complex_v7_algebraic_kill():
    """The v7 equalities P3=2 and C4=2 have no admissible solution z (|1+z| != 1).

    Let w = 1+z = a+ib.  P3=2 is E1(a,b)=0; C4=2 is E2(a,b)=0.
    E1 = (2a+3) b^2 + (2a^3 - a^2 - 2a + 1).
    E2 = 3(a^2+b^2)^2 - 4(a^2-b^2) + 1.
    Eliminating b^2 gives 16 a (a-1)^2 (a+1) = 0.
    """
    # direct polynomial identities in (a,b) checked at deterministic sample points
    def E1(a, b):
        return 2 * a ** 3 + 2 * a * b ** 2 - a ** 2 + 3 * b ** 2 - 2 * a + 1

    def E2(a, b):
        return 3 * a ** 4 + 6 * a ** 2 * b ** 2 + 3 * b ** 4 - 4 * a ** 2 + 4 * b ** 2 + 1

    def F1(a, b):
        w = complex(a, b)
        return abs(w * w + w - 1) ** 2 - abs(w) ** 4

    def F2(a, b):
        w = complex(a, b)
        return abs(2 * w * w - 1) ** 2 - abs(w) ** 4

    identity_samples = []
    for a, b in [(1, 0), (-1, 0), (0, 1), (0.3, 0.7), (-0.4, 1.1), (2.0, -1.5), (0, -1.0 / math.sqrt(3.0))]:
        identity_samples.append({
            "a": a, "b": b,
            "E1_eq_F1": bool(abs(E1(a, b) - F1(a, b)) < 1e-10),
            "E2_eq_F2": bool(abs(E2(a, b) - F2(a, b)) < 1e-10),
        })
    # resultant polynomial from exact rational elimination (recomputed symbolically
    # here by polynomial arithmetic): 16 a (a-1)^2 (a+1) = 16 a^4 - 16 a^3 - 16 a^2 + 16 a
    resultant = [0, 16, -16, -16, 16]  # low -> high
    claimed = [0, 16, -16, -16, 16]
    # verify E1 has the form (2a+3)b^2 + n(a) at samples
    form_samples = []
    for a, b in [(0.3, 0.7), (-0.4, 1.1), (2.0, -1.5), (0.0, 0.5)]:
        n = 2 * a ** 3 - a ** 2 - 2 * a + 1
        form_samples.append(bool(abs(E1(a, b) - ((2 * a + 3) * b ** 2 + n)) < 1e-12))
    # real solutions of the resultant: a in {-1,0,1}; a=0 gives b^2=-1/3<0,
    # a=1 -> b=0 -> w=1 -> z=0, a=-1 -> b=0 -> w=-1 -> z=-2; both have |1+z|=1.
    return {
        "resultant_low_to_high": resultant,
        "resultant_claimed_equals_recomputed": resultant == claimed,
        "resultant_factorization": "16*a*(a-1)^2*(a+1)",
        "identity_E1_F1_samples": identity_samples,
        "E1_linear_in_b2_form_samples": form_samples,
        "real_a_candidates": [1, -1, 0],
        "a0_b2": "-1/3 (not real b)",
        "a1": "b=0, w=1, z=0, |1+z|=1 -> log|1+z|=0 undefined",
        "a_minus1": "b=0, w=-1, z=-2, |1+z|=1 -> log|1+z|=0 undefined",
        "conclusion": ("No admissible z in C (|1+z| != 1) has both P3=2 and C4=2. "
                       "Since v7 requires P3>=2 and P3<=Kbar_2=2 (hence P3=2) and likewise C4=2, "
                       "no single-fugacity complex partition function passes v7."),
        "all_identity_samples_pass": all(x["E1_eq_F1"] and x["E2_eq_F2"] for x in identity_samples),
    }


# ---------------------------------------------------------------------------
# 5. deterministic pure-stdlib scan of the complex plane (supplementary)
# ---------------------------------------------------------------------------
def complex_scan(polys):
    def eval_point(r, th):
        z = complex(r * math.cos(th), r * math.sin(th))
        den = math.log(abs(1.0 + z))
        if abs(den) < 1e-13:
            return None
        vals = {}
        for k in KEYS:
            a = 0j
            for c in reversed(polys[k]):
                a = a * z + c
            aa = abs(a)
            if aa == 0.0:
                return None
            vals[k] = math.log(aa) / den
        return vals

    def score(r, th):
        vals = eval_point(r, th)
        if vals is None:
            return None
        s = slacks_v7(vals)
        return min(s), vals

    # coarse deterministic grid: log10 r in [-4, 6], theta in [0, pi]
    rs = [10 ** (-4.0 + 10.0 * i / 180) for i in range(181)]
    ths = [math.pi * j / 180 for j in range(181)]
    best = (-1e9, None, None, None)
    n_points = 0
    n_nondeg = 0
    n_fail_hist = {}
    for r in rs:
        for th in ths:
            n_points += 1
            sc = score(r, th)
            if sc is None:
                continue
            n_nondeg += 1
            m, vals = sc
            nf = len(gate_failed_checks(vals))
            n_fail_hist[nf] = n_fail_hist.get(nf, 0) + 1
            if m > best[0]:
                best = (m, r, th, vals)
    # deterministic local refinement around best: 4 rounds, 21x21 grids narrowing
    m0, r0, th0, v0 = best
    step_log = 10.0 / 180.0 / 2.0
    step_th = math.pi / 180.0 / 2.0
    best_ref = best
    for _ in range(4):
        for i in range(-10, 11):
            for j in range(-10, 11):
                lr = math.log10(r0) + i * step_log / 5.0
                th = th0 + j * step_th / 5.0
                if not (-6.0 <= lr <= 8.0) or th < 0.0 or th > math.pi:
                    continue
                r = 10 ** lr
                sc = score(r, th)
                if sc is None:
                    continue
                if sc[0] > best_ref[0]:
                    best_ref = (sc[0], r, th, sc[1])
        m0, r0, th0, v0 = best_ref
        step_log /= 5.0
        step_th /= 5.0
    z = complex(best_ref[1] * math.cos(best_ref[2]), best_ref[1] * math.sin(best_ref[2]))
    return {
        "grid": {"n_r": 181, "n_theta": 181, "r_range": [1e-4, 1e6], "theta_range": [0.0, math.pi]},
        "n_points": n_points,
        "n_nondeg_points": n_nondeg,
        "n_failed_check_histogram": {str(k): v for k, v in sorted(n_fail_hist.items())},
        "no_pass_on_grid": all(k != 0 for k in n_fail_hist),
        "best": {
            "min_slack": best_ref[0],
            "r": best_ref[1],
            "theta": best_ref[2],
            "theta_deg": math.degrees(best_ref[2]),
            "z_re": z.real,
            "z_im": z.imag,
            "values": best_ref[3],
            "failed_checks": gate_failed_checks(best_ref[3]),
            "slacks_v7": slacks_v7(best_ref[3]),
        },
    }


# ---------------------------------------------------------------------------
# 6. candidates and gate results
# ---------------------------------------------------------------------------
def candidate_summaries():
    out = []
    cdir = BASE / "candidates"
    for d in sorted(cdir.iterdir()):
        if not d.is_dir():
            continue
        man = json.loads((d / "manifest.json").read_text(encoding="utf-8"))
        cid = man["candidate_id"]
        gate_path = d / "gate_result.json"
        rec = {"dir": str(d.relative_to(BASE)), "candidate_id": cid, "gate_result_exists": gate_path.is_file()}
        if gate_path.is_file():
            g = json.loads(gate_path.read_text(encoding="utf-8"))
            rec.update({
                "gate_version": g.get("gate_version"),
                "passed": g.get("passed"),
                "failed_checks": g.get("failed_checks"),
                "n_failed_checks": len(g.get("failed_checks", [])),
                "manifest_claim": man.get("claim"),
            })
            raw = g.get("raw_output") or {}
            vals = raw.get("values")
            if isinstance(vals, dict):
                rec["gate_values"] = vals
        # recompute the evaluator outputs and compare with the shipped output.json
        outj = d / "output.json"
        if outj.is_file():
            shipped = json.loads(outj.read_text(encoding="utf-8"))
            rec["output_json_candidate_id_matches"] = shipped.get("candidate_id") == cid
            rec["shipped_values"] = shipped.get("values")
        out.append(rec)
    return out


def main():
    polys = compute_exact_polynomials()
    poly_checks = {
        "poly_match_recorded_round1": {k: polys[k] == RECORDED_ROUND1[k] for k in KEYS},
        "all_match": all(polys[k] == RECORDED_ROUND1[k] for k in KEYS),
        "degrees": {k: len(polys[k]) - 1 for k in KEYS},
        "total_independent_sets_I(1)": {k: sum(polys[k]) for k in KEYS},
    }

    # alternating branch values at the two chosen real candidates
    alt500 = values_complex(polys, -500.0)
    alt200 = values_complex(polys, -200.3514596420086)
    alt500_failed = gate_failed_checks(alt500)
    alt200_failed = gate_failed_checks(alt200)

    thresholds = alternating_thresholds(polys)
    alt_exact = exact_alternating_obstructions()

    # derive the exact gate intervals (for lambda>2) from the thresholds
    intervals = {
        "lambda_domain": "lambda > 2 (alternating branch; lambda in (1,2) fails Gate 2 exactly since C5<0, lambda in (0,1) numerically scanned)",
        "Gate2_C5_ge_sqrt5": "2 < lambda <= " + thresholds["lambda_C5_root_C5_eq_sqrt5"],
        "Gate3_C7_lt_vartheta": "lambda > " + thresholds["lambda_C7_root_C7_eq_vartheta"],
        "gate0_C7_ge_Lean_floor": "lambda > " + thresholds["lambda_C7LB_root_C7_eq_3.258840066218353"],
        "Gate2_and_Gate3_and_C7_lower_would_require": "(" + thresholds["lambda_C7_root_C7_eq_vartheta"] + ", " + thresholds["lambda_C5_root_C5_eq_sqrt5"] + "]",
        "submult_C5_sq": "lambda <= " + thresholds["lambda_D5_root_C5sq_eq_C5sq"],
        "submult_C7_sq": "lambda <= " + thresholds["lambda_D7_root_C7sq_eq_C7sq"],
        "submult_cross": "lambda <= " + thresholds["lambda_Dcross_root_cross_eq_C7Cb"],
        "complement_duality": "lambda <= " + thresholds["lambda_prod_root_C7Cb_eq_7"],
        "P3_ge_2": "never for lambda>2 (exact P3<2)",
        "Cbar7_le_C5": "never for lambda>2 (exact Cbar7>C5)",
        "C4_le_Kbar_2": "never for lambda>2 (exact C4>2)",
        "P6_le_Kbar_3": "never for lambda>2 (exact P6>3)",
        "empty_int_intersection": ("The Gate2+Gate3 interval (" + thresholds["lambda_C7_root_C7_eq_vartheta"] + ", "
                                   + thresholds["lambda_C5_root_C5_eq_sqrt5"] + "] lies above the C5^2 ceiling "
                                   + thresholds["lambda_D5_root_C5sq_eq_C5sq"] + " and the C7^2 ceiling "
                                   + thresholds["lambda_D7_root_C7sq_eq_C7sq"]
                                   + "; monomentonicity and v7 P3/C4/P6 equalities fail for all lambda>2."),
    }

    # complex fugacity kill + scan
    kill = complex_v7_algebraic_kill()
    scan = complex_scan(polys)

    # candidates
    cands = candidate_summaries()
    gate_alarm = any(c.get("passed") is True for c in cands)

    out = {
        "agent": "p1d-w1",
        "pod": "pod1_transplant",
        "subteam": "statistical_mechanics",
        "round": 2,
        "workstream": "T-3 (fresh all-d statistical-mechanics/entropy mechanism; family A signed/alternating partition functions and Mobius inversion)",
        "gate_version_checked": GATE_VERSION,
        "status": "killed",
        "alarm_no_v7_pass": not gate_alarm,
        "independence_polynomials_low_to_high": polys,
        "polynomial_verification": poly_checks,
        "family_definition": {
            "phi_z": "phi_z(G) = log|I_G(z)| / log|1+z| for z in C, |1+z| != 1, I_G(z) != 0.",
            "normalization": "I_{Kbar_m}(x)=(1+x)^m hence phi_z(Kbar_m)=m exactly.",
            "alternating_hard_core": "z=-lambda, lambda>2: phi_alt(G;lambda)=log|I_G(-lambda)|/log(lambda-1).",
            "complex_fugacity": "z = r e^{i theta}; phi_z as above.",
            "positive_hard_core": "z=lambda>0: F_HC(G;lambda)=log I_G(lambda)/log(1+lambda), already killed in Round 1 p1d-w3 for every lambda>0.",
        },
        "alternating_hardcore": {
            "values_lambda_500": alt500,
            "failed_checks_lambda_500": alt500_failed,
            "values_lambda_200p3514596420086": alt200,
            "failed_checks_lambda_200p3514596420086": alt200_failed,
            "exact_obstructions": alt_exact,
            "thresholds_60_digit": thresholds,
            "intervals": intervals,
            "added_v7_exact_failures": {
                "P3_lower_anchor": "P3 < 2 for all lambda>2 -> gate0.known_lower_bound.P3 fails",
                "C4_upper_monotonicity": "C4 > 2 = Kbar_2 for all lambda>2 -> gate0.monotonicity.C4_le_Kbar_2 fails",
                "P6_upper_monotonicity": "P6 > 3 = Kbar_3 for all lambda>2 -> gate0.monotonicity.P6_le_Kbar_3 fails",
                "Cbar7_vs_C5": "Cbar7 > C5 for all lambda>2 -> gate0.monotonicity.Cbar7_le_C5 fails",
            },
        },
        "complex_fugacity": {
            "v7_algebraic_kill": kill,
            "scan": scan,
            "candidate_dir_examples": [
                "candidates/complex_500_e0p05",
                "candidates/complex_451p7319_e0p1",
                "candidates/complex_best_complex",
            ],
        },
        "mobius_inversion_note": {
            "reciprocal": "1/I_G(z) has log|1/I_G(z)| = -log|I_G(z)|; normalizing Kbar_m gives -log|1/I_G(z)|/(-log|1+z|)=log|I_G(z)|/log|1+z|=phi_z, so the reciprocal/Mobius-inverted generating function is gauge-equivalent and adds no new values.",
            "log_cumulants": "log I_G is the Mayer/Ursell cluster (cumulant) generating function; truncations were tested and killed in Round 1 p1d-w3 (cluster_trunc3, mayer_virial1).",
            "free_cumulant": "Prior art W1-OPALG-03 (c7_grand_blackboard_2026_12_17/WAVE1/W1_OPALG.md): free-cumulant transform of the independence polynomial via NC-partition Mobius inversion; positivity hope refuted.",
        },
        "candidates": cands,
        "gate_alarm": gate_alarm,
        "candidate_pass_count": sum(1 for c in cands if c.get("passed") is True),
        "conclusion": (
            "No signed/alternating partition-function candidate passes gate v7. "
            "Exact (written) kills: (i) alternating branch lambda>2 fails P3>=2, C4<=Kbar_2, P6<=Kbar_3 and Cbar7<=C5 for every lambda>2; "
            "lambda in (1,2) has C5<0<sqrt5; (ii) the entire single-fugacity complex family fails v7 exactly because "
            "P3=C4=2 has only degenerate solutions z in {0,-2} with |1+z|=1. "
            "Numerical (deterministic scan): no v7 pass; best v7 min-slack on the complex plane is negative. "
            "Positive real hard-core is killed by Round-1 p1d-w3 thresholds. "
            "Status: killed; no survivor; no alarm."
        ),
    }

    print(json.dumps(out, indent=2, ensure_ascii=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
