#!/usr/bin/env python3
"""p1e-w3 (Pod 1e, quantum information / non-signaling).

Exact no-go audit of two global-in-d quantum / non-signaling proof operations
for Theta(C7):

  (1) Non-signaling zero-error assistance: the NS-assisted independence number
      collapses to the fractional packing / fractional clique-cover number
      alpha_ns(G) = chi_bar_f(G) = |V(G)|/omega(G) (vertex-transitive G).
      It is multiplicative under the strong product, so the whole NS route has
      rate 7/2 = 3.5 on C7 and 7/3 on Cbar7.  This is Bucket 1 (fractional
      clique cover), already closed; the exact gate outcome is a kill at
      Gate 3 (C7 = 7/2 > vartheta(C7)).

  (2) Entanglement-assisted / Schrijver-Szegedy upper bounds: Beigi's integer
      ceiling alpha*(G) <= floor(vartheta(G)) and the Fekete limit
      Theta*(G) = sup_d alpha*(G^{boxtimes d})^{1/d} <= vartheta(G) cap every
      such functional pointwise by vartheta.  Hence no functional bounded by
      vartheta can satisfy Species-2 Gate 3 on Cbar7, which requires a value
      strictly above vartheta(Cbar7).  Exact one-shot values on C5, C7, Cbar7,
      C5^2, C7^2 are certified; the floor contraction
      floor(vartheta(C7)^d)^{1/d} -> vartheta(C7) shows its all-d ceiling is
      exactly vartheta, not a strict gap.

All exact facts are checked in Z[rho], rho = 2 cos(pi/7), with exact rational
interval arithmetic for rho.  Decimal / float numbers are reported for display
only and are labelled numerical.  The script prints a deterministic summary and
writes output.json beside itself.  It exits non-zero on any failed assertion.
"""
from __future__ import annotations

import json
from decimal import Decimal, ROUND_FLOOR, localcontext
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


# --------------------------------------------------------------------------
# Exact arithmetic in Z[rho], rho = 2 cos(pi/7), rho^3 = rho^2 + 2 rho - 1
# --------------------------------------------------------------------------
def rmul(x, y):
    a, b, c = x
    d, e, f = y
    # (a + b rho + c rho^2)(d + e rho + f rho^2), reduced with
    # rho^3 = rho^2 + 2 rho - 1 and rho^4 = 3 rho^2 + rho - 1.
    const = a * d - b * f - c * e - c * f
    r1 = a * e + b * d + 2 * (b * f + c * e) + c * f
    r2 = a * f + b * e + c * d + b * f + c * e + 3 * c * f
    return (const, r1, r2)


def rpow(x, n):
    result = (F(1), F(0), F(0))
    base = (F(x[0]), F(x[1]), F(x[2]))
    while n:
        if n & 1:
            result = rmul(result, base)
        base = rmul(base, base)
        n >>= 1
    return result


def g_rho(x):
    """Minimal polynomial x^3 - x^2 - 2x + 1 of rho = 2 cos(pi/7)."""
    return x * x * x - x * x - 2 * x + 1


# Rational isolating interval for rho = 2 cos(pi/7), computed from a
# 120-digit Decimal Newton iteration and then certified in exact rationals.
def _rho_rational_bounds(digits=90):
    with localcontext() as ctx:
        ctx.prec = digits + 25
        x = Decimal(18) / Decimal(10)
        for _ in range(80):
            x = x - (x * x * x - x * x - 2 * x + 1) / (3 * x * x - 2 * x - 2)
        scale = 10 ** digits
        q = int((x * scale).to_integral_value(rounding=ROUND_FLOOR))
    lo = F(q, scale)
    hi = F(q + 1, scale)
    step = F(1, scale)
    while g_rho(lo) >= 0:
        lo -= step
    while g_rho(hi) <= 0:
        hi += step
    assert g_rho(lo) < 0 < g_rho(hi)
    assert 3 * lo * lo - 2 * hi - 2 > 0  # g strictly increasing on [lo, hi]
    return lo, hi


RHO_LO, RHO_HI = _rho_rational_bounds(90)


def interval_eval(coeffs, lo, hi):
    """Exact rational interval enclosing a + b*rho + c*rho^2.

    Since 0 < lo <= rho <= hi, monotonicity in each monomial gives the
    sharp endpoint choice term by term.
    """
    a, b, c = (F(x) for x in coeffs)
    low = a
    high = a
    if b >= 0:
        low += b * lo
        high += b * hi
    else:
        low += b * hi
        high += b * lo
    if c >= 0:
        low += c * lo * lo
        high += c * hi * hi
    else:
        low += c * hi * hi
        high += c * lo * lo
    return low, high


def floor_exact(coeffs):
    """Exact floor of a + b*rho + c*rho^2, certified by rational interval."""
    low, high = interval_eval(coeffs, RHO_LO, RHO_HI)
    n = low.numerator // low.denominator
    assert F(n) <= low and high < F(n + 1), (coeffs, n, low, high)
    return n, low, high


def decimal_theta():
    """High-precision Decimal values (numerical display only)."""
    with localcontext() as ctx:
        ctx.prec = 80
        x = Decimal(18) / Decimal(10)
        for _ in range(60):
            x = x - g_rho(x) / (3 * x * x - 2 * x - 2)
        theta7 = Decimal(-1) + 6 * x - 2 * x * x
        theta7bar = Decimal(5) + 2 * x - 2 * x * x
        return x, theta7, theta7bar


# rho = 2cos(pi/7); vartheta(C7) = 7*cos(pi/7)/(1+cos(pi/7)) = 7 rho/(2+rho)
#   = -1 + 6 rho - 2 rho^2  (exact identity in Z[rho])
# vartheta(Cbar7) = 1 + sec(pi/7) = 1 + 2/rho = 5 + 2 rho - 2 rho^2
THETA7 = (-1, 6, -2)
THETA7BAR = (5, 2, -2)
assert rmul(THETA7, THETA7BAR) == (7, 0, 0)  # exact vartheta(C7)*vartheta(Cbar7)=7

TH7_LO, TH7_HI = interval_eval(THETA7, RHO_LO, RHO_HI)
THB_LO, THB_HI = interval_eval(THETA7BAR, RHO_LO, RHO_HI)

# exact comparisons used by the no-go statements
assert F(3) < TH7_LO and TH7_HI < F(4)               # floor(vartheta(C7)) = 3
assert F(2) < THB_LO and THB_HI < F(3)               # floor(vartheta(Cbar7)) = 2
assert TH7_HI < F(7, 2)                              # 7/2 > vartheta(C7)
assert THB_HI < F(7, 3)                              # 7/3 > vartheta(Cbar7)
assert F(7, 2) * F(7, 3) == F(49, 6)

_, DFT7, DFTB = decimal_theta()
_theta7_f = float(DFT7)
_thetabar7_f = float(DFTB)


# --------------------------------------------------------------------------
# Strong-product graphs, maximal cliques, and fractional packing certificates
# --------------------------------------------------------------------------
def cyc_adj(n, i, j):
    if i == j:
        return False
    d = (i - j) % n
    return d == 1 or d == n - 1


def comp_cyc_adj(n, i, j):
    return i != j and not cyc_adj(n, i, j)


def eq_or(pred):
    return lambda i, j: i == j or pred(i, j)


def build_graph(vertices, adj):
    idx = {v: k for k, v in enumerate(vertices)}
    n = len(vertices)
    masks = [0] * n
    for i, u in enumerate(vertices):
        m = 0
        for j, v in enumerate(vertices):
            if adj(u, v):
                m |= 1 << j
        masks[i] = m
    return masks


def strong_product_adj(adjA, adjB):
    def adj(u, v):
        if u == v:
            return False
        return ((u[0] == v[0]) or adjA(u[0], v[0])) and (
            (u[1] == v[1]) or adjB(u[1], v[1])
        )

    return adj


def maximal_cliques(adj_masks):
    """Bron-Kerbosch with pivoting; returns vertex bitmasks."""
    n = len(adj_masks)
    out = []

    def bk(r, p, x):
        if p == 0 and x == 0:
            out.append(r)
            return
        ux = p | x
        best = -1
        best_count = -1
        t = ux
        while t:
            lsb = t & -t
            u = lsb.bit_length() - 1
            t ^= lsb
            cnt = (p & adj_masks[u]).bit_count()
            if cnt > best_count:
                best_count = cnt
                best = u
        cand = p & ~adj_masks[best]
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            cand ^= lsb
            bk(r | lsb, p & adj_masks[v], x & adj_masks[v])
            p ^= lsb
            x |= lsb

    bk(0, (1 << n) - 1, 0)
    return out


def certify_fractional_packing(name, masks, expected_omega):
    n = len(masks)
    cliques = maximal_cliques(masks)
    sizes = [c.bit_count() for c in cliques]
    omega = max(sizes)
    assert omega == expected_omega, (name, omega, expected_omega)
    # every maximal clique is a clique
    for c in cliques:
        t = c
        while t:
            lsb = t & -t
            v = lsb.bit_length() - 1
            t ^= lsb
            others = c ^ lsb
            assert (others & ~masks[v]) == 0, (name, "not a clique")
    # regular incidence of maximal cliques
    inc = [0] * n
    for c in cliques:
        t = c
        while t:
            lsb = t & -t
            v = lsb.bit_length() - 1
            t ^= lsb
            inc[v] += 1
    assert len(set(inc)) == 1, (name, inc)
    r = inc[0]
    # Double counting: (#cliques)*sizes are uniform here
    assert all(s == omega for s in sizes), (name, sorted(set(sizes)))
    assert len(cliques) * omega == n * r
    alpha_f = F(n, omega)
    dual_value = F(len(cliques), r)
    assert alpha_f == dual_value
    return {
        "vertices": n,
        "maximal_cliques": len(cliques),
        "clique_size_omega": omega,
        "maximal_cliques_per_vertex": r,
        "primal_uniform_weight": f"1/{omega}",
        "primal_objective_exact": str(alpha_f),
        "dual_clique_weight": f"1/{r}",
        "dual_objective_exact": str(dual_value),
        "residual_exact": "0",
        "alpha_ns_decimal": float(alpha_f),
    }


C5_V = list(range(5))
C7_V = list(range(7))
C5_ADJ = lambda i, j: cyc_adj(5, i, j)  # noqa: E731
C7_ADJ = lambda i, j: cyc_adj(7, i, j)  # noqa: E731
CBAR7_ADJ = lambda i, j: comp_cyc_adj(7, i, j)  # noqa: E731

graphs = {}
graphs["C5"] = (build_graph(C5_V, C5_ADJ), 2)
graphs["C7"] = (build_graph(C7_V, C7_ADJ), 2)
graphs["Cbar7"] = (build_graph(C7_V, CBAR7_ADJ), 3)

sq5_vertices = [(i, j) for i in range(5) for j in range(5)]
sq5_adj = strong_product_adj(eq_or(C5_ADJ), eq_or(C5_ADJ))
graphs["C5_sq"] = (build_graph(sq5_vertices, sq5_adj), 4)

sq7_vertices = [(i, j) for i in range(7) for j in range(7)]
sq7_adj = strong_product_adj(eq_or(C7_ADJ), eq_or(C7_ADJ))
graphs["C7_sq"] = (build_graph(sq7_vertices, sq7_adj), 4)

prod_vertices = [(i, j) for i in range(7) for j in range(7)]
prod_adj = strong_product_adj(eq_or(C7_ADJ), eq_or(CBAR7_ADJ))
graphs["C7_x_Cbar7"] = (build_graph(prod_vertices, prod_adj), 6)

cert = {}
for name, (masks, omega) in graphs.items():
    cert[name] = certify_fractional_packing(name, masks, omega)

# Non-signaling / fractional clique cover gate values, exact.
gate_ns_exact = {
    "Kbar_2": F(2),
    "Kbar_3": F(3),
    "Kbar_4": F(4),
    "C5": F(5, 2),
    "C7": F(7, 2),
    "Cbar7": F(7, 3),
    "C5_sq": F(25, 4),
    "C7_sq": F(49, 4),
    "C7_x_Cbar7": F(49, 6),
}
for key, name in (
    ("C5", "C5"),
    ("C7", "C7"),
    ("Cbar7", "Cbar7"),
    ("C5_sq", "C5_sq"),
    ("C7_sq", "C7_sq"),
    ("C7_x_Cbar7", "C7_x_Cbar7"),
):
    assert gate_ns_exact[key] == F(cert[name]["vertices"], cert[name]["clique_size_omega"])

gate_ns_checks = {
    "gate1.validity.Kbar_2": gate_ns_exact["Kbar_2"] >= 2,
    "gate1.validity.Kbar_3": gate_ns_exact["Kbar_3"] >= 3,
    "gate1.validity.Kbar_4": gate_ns_exact["Kbar_4"] >= 4,
    "gate1.submultiplicative.C5_sq": gate_ns_exact["C5_sq"]
    <= gate_ns_exact["C5"] ** 2,
    "gate1.submultiplicative.C7_sq": gate_ns_exact["C7_sq"]
    <= gate_ns_exact["C7"] ** 2,
    "gate1.submultiplicative.C7_x_Cbar7": gate_ns_exact["C7_x_Cbar7"]
    <= gate_ns_exact["C7"] * gate_ns_exact["Cbar7"],
    "gate2.C5": gate_ns_exact["C5"] ** 2 >= 5,
    "gate3.C7_below_vartheta": gate_ns_exact["C7"] < TH7_HI
    and float(gate_ns_exact["C7"]) < _theta7_f,
    "gate3.Cbar7_above_vartheta": gate_ns_exact["Cbar7"] > THB_LO,
    "complement_duality": gate_ns_exact["C7"] * gate_ns_exact["Cbar7"] >= 7,
}
assert gate_ns_checks["gate1.submultiplicative.C5_sq"] is True
assert gate_ns_checks["gate1.submultiplicative.C7_sq"] is True
assert gate_ns_checks["gate1.submultiplicative.C7_x_Cbar7"] is True
assert gate_ns_checks["gate2.C5"] is True
assert gate_ns_checks["gate3.C7_below_vartheta"] is False  # the kill
assert gate_ns_checks["gate3.Cbar7_above_vartheta"] is True
assert gate_ns_checks["complement_duality"] is True

# Exact rational certificate that 7/2 > vartheta(C7); displayed numerically too.
ns_gap = F(7, 2) - TH7_HI
assert ns_gap > 0

# --------------------------------------------------------------------------
# Entanglement-assisted ceiling: alpha*(G) <= floor(vartheta(G))
# --------------------------------------------------------------------------
# Exact floors of vartheta on the gate graphs.
floorC5 = isqrt(5)  # floor(sqrt5) = 2
assert floorC5 == 2
floorC5SQ = 5  # vartheta(C5)^2 = 5 exactly
floorC7, _, _ = floor_exact(THETA7)
floorCbar7, _, _ = floor_exact(THETA7BAR)
theta7sq_coeffs = rmul(tuple(F(x) for x in THETA7), tuple(F(x) for x in THETA7))
floorC7SQ, _, _ = floor_exact(theta7sq_coeffs)
assert (floorC7, floorCbar7, floorC7SQ) == (3, 2, 11)
theta7sq_lo, theta7sq_hi = interval_eval(theta7sq_coeffs, RHO_LO, RHO_HI)
assert F(11) <= theta7sq_lo and theta7sq_hi < F(12)

# Explicit classical independent-set witnesses for the lower bounds
# alpha(G) <= alpha*(G).
def independent_witness(name, vertices, adj, witness):
    w = [tuple(x) if isinstance(x, tuple) else x for x in witness]
    assert len(w) == len(set(w)), name
    for i in range(len(w)):
        for j in range(i + 1, len(w)):
            assert not adj(w[i], w[j]), (name, w[i], w[j])
    return len(w)


w_c5 = independent_witness("C5", C5_V, C5_ADJ, [0, 2])
w_c7 = independent_witness("C7", C7_V, C7_ADJ, [0, 2, 4])
w_cbar7 = independent_witness("Cbar7", C7_V, CBAR7_ADJ, [0, 1])
c5sq_adj_fn = lambda u, v: ( (u[0] == v[0]) or C5_ADJ(u[0], v[0]) ) and ( (u[1] == v[1]) or C5_ADJ(u[1], v[1]) ) and u != v  # noqa: E731
w_c5sq = independent_witness(
    "C5_sq", sq5_vertices, c5sq_adj_fn, [(i, (2 * i) % 5) for i in range(5)]
)
c7sq_adj_fn = lambda u, v: ( (u[0] == v[0]) or C7_ADJ(u[0], v[0]) ) and ( (u[1] == v[1]) or C7_ADJ(u[1], v[1]) ) and u != v  # noqa: E731
W_C7SQ = [(6, 6), (2, 0), (4, 1), (4, 5), (1, 2), (5, 3), (2, 5), (0, 4), (3, 3), (6, 1)]
w_c7sq = independent_witness("C7_sq", sq7_vertices, c7sq_adj_fn, W_C7SQ)
assert (w_c5, w_c7, w_cbar7, w_c5sq, w_c7sq) == (2, 3, 2, 5, 10)

ea = {
    "C5": {
        "alpha_lower_witness": w_c5,
        "upper_floor_theta": floorC5,
        "alpha_star": 2,
        "status": "exact (lower witness + Beigi floor ceiling)",
    },
    "C7": {
        "alpha_lower_witness": w_c7,
        "upper_floor_theta": floorC7,
        "alpha_star": 3,
        "status": "exact (lower witness + Beigi floor ceiling)",
    },
    "Cbar7": {
        "alpha_lower_witness": w_cbar7,
        "upper_floor_theta": floorCbar7,
        "alpha_star": 2,
        "status": "exact (lower witness + Beigi floor ceiling)",
    },
    "C5_sq": {
        "alpha_lower_witness": w_c5sq,
        "upper_floor_theta": floorC5SQ,
        "alpha_star": 5,
        "status": "exact (lower witness + Beigi floor ceiling)",
    },
    "C7_sq": {
        "alpha_lower_witness": w_c7sq,
        "lower": 10,
        "upper_floor_theta": floorC7SQ,
        "status": "open bracket: 10 <= alpha*(C7^2) <= 11",
    },
}
assert F(11) <= theta7sq_lo
assert floorC7SQ == 11

# Fekete limits of alpha*: Theta(G) <= Theta*(G) <= vartheta(G).
# On C5, alpha*(C5^2)=5 gives Theta*(C5) >= sqrt5 = vartheta(C5), hence equality.
# On C7: alpha*(C7^2) in {10,11} gives sqrt10 or sqrt11 as lower bounds; upper vartheta.
ea_fekete = {
    "C5": {
        "lower_sqrt_alpha_star_C5sq": "sqrt(5)",
        "upper_vartheta_C5": "sqrt(5)",
        "theta_star": "exact sqrt(5) = vartheta(C5)",
    },
    "C7": {
        "lower_from_C7sq": "sqrt(10) (or sqrt(11) if alpha*(C7^2)=11)",
        "upper": "vartheta(C7) = -1 + 6 rho - 2 rho^2",
        "theta_star": "unknown in [sqrt(10), vartheta(C7)]; no value below vartheta can exceed it",
    },
    "Cbar7": {
        "lower": "2",
        "upper": "vartheta(Cbar7) = 5 + 2 rho - 2 rho^2",
        "theta_star": "unknown in [2, vartheta(Cbar7)]",
    },
}

# --------------------------------------------------------------------------
# Global-in-d floor contraction for the EA integer ceiling
# --------------------------------------------------------------------------
def floor_table_c7(max_d=16):
    rows = []
    power = (F(1), F(0), F(0))
    theta_f = _theta7_f
    for d in range(1, max_d + 1):
        power = rmul(power, THETA7)
        n, lo, hi = floor_exact(power)
        root = n ** (1.0 / d)
        residual = theta_f - root
        # elementary rigorous upper bound: theta - root <= 1/(d*root^(d-1))
        residual_bound = 1.0 / (d * (root ** (d - 1)))
        assert residual >= -1e-12
        assert residual <= residual_bound + 1e-12
        rows.append(
            {
                "d": d,
                "floor_vartheta_pow_d": n,
                "dth_root_numerical": round(root, 12),
                "vartheta_minus_root_numerical": round(residual, 12),
                "elementary_upper_bound_on_defect": round(residual_bound, 12),
            }
        )
    return rows


def floor_table_c5(max_d=12):
    rows = []
    sqrt5_f = 5 ** 0.5
    for d in range(1, max_d + 1):
        if d % 2 == 0:
            n = 5 ** (d // 2)
        else:
            n = isqrt(5 ** d)
        root = n ** (1.0 / d)
        rows.append(
            {
                "d": d,
                "floor_vartheta_pow_d": n,
                "dth_root_numerical": round(root, 12),
                "sqrt5_minus_root_numerical": round(sqrt5_f - root, 12),
            }
        )
    return rows


table_c7 = floor_table_c7()
table_c5 = floor_table_c5()

# Verify the all-d rate-ceiling theorem numerically on the first rows and
# symbolically: floor(theta^d) <= theta^d < floor(theta^d)+1 implies
# theta - floor(theta^d)^{1/d} <= 1/(d * floor(theta^d)^{(d-1)/d}) -> 0.
assert table_c7[1]["floor_vartheta_pow_d"] == 11
assert table_c7[2]["floor_vartheta_pow_d"] == 36
assert table_c7[3]["floor_vartheta_pow_d"] == 121
assert table_c7[4]["floor_vartheta_pow_d"] == 401
assert table_c7[0]["dth_root_numerical"] == 3.0
assert table_c7[1]["dth_root_numerical"] == round(11 ** 0.5, 12)
assert table_c7[2]["dth_root_numerical"] == round(36 ** (1.0 / 3.0), 12)
assert table_c5[1]["floor_vartheta_pow_d"] == 5  # even powers exact: rate=sqrt5

# --------------------------------------------------------------------------
# Gate-format preview for the NS candidate (exact) and for the EA floor kill
# --------------------------------------------------------------------------
gate_ns_output = {
    "species": "species2",
    "candidate_id": "POD1E-W3-NS-FRAC-PACK",
    "values": {k: float(v) for k, v in gate_ns_exact.items()},
    "values_exact": {k: str(v) for k, v in gate_ns_exact.items()},
    "gate_checks": gate_ns_checks,
    "failed_checks": ["gate3.C7_below_vartheta"],
    "residual_C7_minus_vartheta_numerical": 3.5 - _theta7_f,
    "residual_Cbar7_minus_vartheta_numerical": 7.0 / 3.0 - _thetabar7_f,
}

gate_ea_floor_values = {
    "Kbar_2": 2,
    "Kbar_3": 3,
    "Kbar_4": 4,
    "C5": floorC5,
    "C7": floorC7,
    "Cbar7": floorCbar7,
    "C5_sq": floorC5SQ,
    "C7_sq": floorC7SQ,
    "C7_x_Cbar7": 7,  # floor(vartheta(C7)*vartheta(Cbar7)) = floor(7) = 7
}
gate_ea_floor_checks = {
    "gate1.validity.Kbar_2": gate_ea_floor_values["Kbar_2"] >= 2,
    "gate1.validity.Kbar_3": gate_ea_floor_values["Kbar_3"] >= 3,
    "gate1.validity.Kbar_4": gate_ea_floor_values["Kbar_4"] >= 4,
    "gate1.submultiplicative.C5_sq": gate_ea_floor_values["C5_sq"]
    <= gate_ea_floor_values["C5"] ** 2,
    "gate1.submultiplicative.C7_sq": gate_ea_floor_values["C7_sq"]
    <= gate_ea_floor_values["C7"] ** 2,
    "gate1.submultiplicative.C7_x_Cbar7": gate_ea_floor_values["C7_x_Cbar7"]
    <= gate_ea_floor_values["C7"] * gate_ea_floor_values["Cbar7"],
    "gate2.C5": gate_ea_floor_values["C5"] >= (5 ** 0.5),
    "gate3.C7_below_vartheta": gate_ea_floor_values["C7"] < _theta7_f,
    "gate3.Cbar7_above_vartheta": gate_ea_floor_values["Cbar7"] > _thetabar7_f,
    "complement_duality": gate_ea_floor_values["C7"] * gate_ea_floor_values["Cbar7"] >= 7,
}
assert gate_ea_floor_checks["gate1.submultiplicative.C5_sq"] is False
assert gate_ea_floor_checks["gate1.submultiplicative.C7_sq"] is False
assert gate_ea_floor_checks["gate2.C5"] is False
assert gate_ea_floor_checks["gate3.Cbar7_above_vartheta"] is False
assert gate_ea_floor_checks["complement_duality"] is False

def _decimal_sqrt5_80():
    with localcontext() as ctx:
        ctx.prec = 80
        return format(Decimal(5).sqrt(), ".40f")


# --------------------------------------------------------------------------
# Output
# --------------------------------------------------------------------------
out = {
    "agent": "p1e-w3",
    "pod": "pod1_transplant",
    "subteam": "quantum_information",
    "claim": (
        "Non-signaling zero-error assistance collapses exactly to the fractional "
        "clique-cover/packing bound chi_bar_f (Bucket 1), and every entanglement-"
        "assisted or Schrijver/Szegedy-type upper bound is capped pointwise by "
        "vartheta; neither can supply the required asymmetric Species-2 point."
    ),
    "exact_ring": {
        "ring": "Z[rho], rho = 2 cos(pi/7), rho^3 - rho^2 - 2 rho + 1 = 0",
        "rho_interval": [str(RHO_LO), str(RHO_HI)],
        "minimal_polynomial_sign_check": "g(lo)<0<g(hi), g'(x)>0 on [lo,hi]",
        "vartheta_C7_exact": "-1 + 6 rho - 2 rho^2",
        "vartheta_Cbar7_exact": "5 + 2 rho - 2 rho^2",
        "product_identity": "vartheta(C7)*vartheta(Cbar7) = 7 exactly in Z[rho]",
        "vartheta_C7_interval_rational": [str(TH7_LO), str(TH7_HI)],
        "vartheta_Cbar7_interval_rational": [str(THB_LO), str(THB_HI)],
        "vartheta_C7_decimal_80": format(DFT7, ".40f"),
        "vartheta_Cbar7_decimal_80": format(DFTB, ".40f"),
        "vartheta_C5_decimal": _decimal_sqrt5_80(),
    },
    "theorem_1_ns_collapse": {
        "statement": (
            "For every finite graph G the non-signaling assisted zero-error "
            "capacity equals the fractional packing / fractional clique-cover "
            "number chi_bar_f(G); for vertex-transitive G this is |V(G)|/omega(G), "
            "and it is multiplicative under the strong product, so on C7^d it "
            "equals (7/2)^d. Hence the NS route is exactly Bucket 1 and has rate "
            "7/2 > vartheta(C7)."
        ),
        "separate_source_theorem": (
            "Cubitt-Leung-Matthews-Winter (arXiv:1003.3195) prove that the "
            "non-signaling assisted zero-error capacity equals the fractional "
            "packing number of the channel hypergraph; for a graph the hyperedges "
            "are the cliques, and LP duality identifies packing and clique cover."
        ),
        "graph_certificates": cert,
        "exact_gate_values": {k: str(v) for k, v in gate_ns_exact.items()},
        "gate_checks": gate_ns_checks,
        "failed_checks": ["gate3.C7_below_vartheta"],
        "residuals_numerical": {
            "C7: 7/2 - vartheta(C7)": round(3.5 - _theta7_f, 12),
            "Cbar7: 7/3 - vartheta(Cbar7)": round(7.0 / 3.0 - _thetabar7_f, 12),
            "C5: 5/2 - sqrt5": round(2.5 - 5 ** 0.5, 12),
            "C7^d relative slack 1-(vartheta/(7/2))^d at d=2": round(
                1.0 - (_theta7_f / 3.5) ** 2, 12
            ),
            "C7^d relative slack 1-(vartheta/(7/2))^d at d=3": round(
                1.0 - (_theta7_f / 3.5) ** 3, 12
            ),
            "C7^d relative slack 1-(vartheta/(7/2))^d at d=7": round(
                1.0 - (_theta7_f / 3.5) ** 7, 12
            ),
        },
        "all_d_identity": "chi_bar_f(C7^d) = 7^d / 2^d = (7/2)^d exactly for every d>=1",
    },
    "theorem_2_ea_ceiling": {
        "statement": (
            "For every graph G, alpha(G) <= alpha*(G) <= floor(vartheta(G)) <= "
            "vartheta(G); hence Theta(G) <= Theta*(G) := sup_d alpha*(G^d)^(1/d) "
            "<= vartheta(G).  Therefore any Species-2 functional phi with "
            "phi(G)<=vartheta(G) for all G fails the required strict Gate 3 on "
            "Cbar7, because phi(Cbar7) <= vartheta(Cbar7) is not > vartheta(Cbar7)."
        ),
        "citation": (
            "Beigi (PRA 82, 010303, 2010) alpha*(G)<=vartheta(G); Cubitt-Mancinska-"
            "Roberson-Severini-Stahlke-Winter (arXiv:1310.7120) prove beta(G)="
            "floor(vartheta(G)) bounds alpha* and alpha*(G)<=theta^-(G)<=vartheta(G)."
        ),
        "exact_values": ea,
        "fekete_limits": ea_fekete,
        "gate3_no_go": {
            "required_Cbar7": "> vartheta(Cbar7)",
            "max_available_under_EA_ceiling": "vartheta(Cbar7)",
            "strict_margin_available": "0 (strict inequality impossible)",
            "exact_threshold": "5 + 2 rho - 2 rho^2",
        },
    },
    "theorem_3_floor_contraction": {
        "statement": (
            "Even granting the strongest integer refinement alpha*(C7^d) <= "
            "floor(vartheta(C7)^d) in every dimension d, the rate ceiling "
            "r_d := floor(vartheta(C7)^d)^(1/d) satisfies lim_{d->infty} r_d = "
            "vartheta(C7).  Indeed 0 <= vartheta - r_d <= 1/(d r_d^(d-1)) -> 0. "
            "Thus the O(1) integer-floor defect cannot certify an all-d strict "
            "gap below vartheta(C7)."
        ),
        "C7_floor_table": table_c7,
        "C5_floor_table": table_c5,
        "C5_contrast": (
            "At C5 the even powers are exact integers 5^(d/2), so the floor rate "
            "ceiling equals sqrt5 = vartheta(C5) = Theta(C5); C7 differs only by "
            "the cubic-irrational fractional part, which is additive O(1)."
        ),
    },
    "gate_ns_candidate_preview": gate_ns_output,
    "gate_ea_floor_kill_preview": {
        "species": "species2",
        "candidate_id": "POD1E-W3-EA-FLOOR-KILL",
        "values": gate_ea_floor_values,
        "gate_checks": gate_ea_floor_checks,
        "failed_checks": [k for k, v in gate_ea_floor_checks.items() if not v],
    },
    "prior_art_closed_bucket_audit": {
        "closest_buckets": [1, 2, 3, 7, 10, 28],
        "closed_routes_recalled_not_reproposed": [
            "Bucket 1: fractional clique cover / nonnegative packing gives 3.5 on C7 (this is exactly where NS collapses).",
            "Bucket 2: fractional Haemers = 7/2; entanglement-assisted alpha* <= theta^- <= vartheta (Schrijver/Szegedy).",
            "Bucket 3: Lovasz theta, Schrijver theta', Szegedy theta^+ all equal 3.317667 on C7; DSW operator-system theta_tilde = vartheta on classical graphs.",
            "Bucket 7: classical channel / multi-letter entropy reductions lock at fractional clique cover / 3.5.",
            "Bucket 10: non-self-dual DNN/PPT cone optima equal vartheta; triangle/projective-norm routes collapse.",
            "Bucket 28: UPB separability (I-P_I bound-entangled already on C5^2) and catalytic Haemers do not yield a classical point below vartheta(C7).",
            "Prior gen24: single-party non-tracial NPA_k = vartheta; two-player synchronous/tracial NPA collapses to alpha (C5=2<sqrt5, fails Gate 1); no re-proposal here.",
            "Prior gen22/cycle: CPSD and tracial projections collapse to alpha on odd cycles (C5=2<sqrt5, fails Gate 1).",
        ],
        "which_closed_assumption_broken": (
            "None is claimed broken. The audit shows the two natural global-in-d "
            "quantum/NS operations either collapse to Bucket 1 (NS fractional "
            "packing) or are pointwise capped by vartheta (EA ceiling, floor "
            "contraction) and therefore cannot satisfy Species-2 Gate 3 on Cbar7. "
            "The only files with a candidate-shaped output are retained kills."
        ),
    },
}


def main():
    text = json.dumps(out, indent=2, sort_keys=False)
    (HERE / "output.json").write_text(text + "\n", encoding="utf-8")

    # deterministic human summary
    print("p1e-w3  quantum-information / non-signaling global-in-d no-go audit")
    print("=" * 74)
    print("EXACT RING: Z[rho], rho=2cos(pi/7); rho^3-rho^2-2rho+1=0")
    with localcontext() as ctx:
        ctx.prec = 40
        lo_d = Decimal(RHO_LO.numerator) / Decimal(RHO_LO.denominator)
        hi_d = Decimal(RHO_HI.numerator) / Decimal(RHO_HI.denominator)
    print(f"  rho in [{lo_d}, {hi_d}] (certified exact rational isolating interval)")
    print("  vartheta(C7)    = -1 + 6 rho - 2 rho^2  =", format(DFT7, ".18f"))
    print("  vartheta(Cbar7) =  5 + 2 rho - 2 rho^2  =", format(DFTB, ".18f"))
    print("  vartheta(C7)*vartheta(Cbar7) = 7 exactly")
    print()
    print("THEOREM 1 (non-signaling collapse to Bucket 1)")
    print("  alpha_ns(G) = chi_bar_f(G) = fractional packing number")
    print("  values (exact): C5=5/2, C7=7/2, Cbar7=7/3, C5^2=25/4, C7^2=49/4, C7xCbar7=49/6")
    print("  Gate 1: PASS (all equalities)   Gate 2: PASS (5/2 >= sqrt5)")
    print("  Gate 3 C7: FAIL 7/2 = 3.5 > vartheta(C7) =", format(DFT7, ".15f"))
    print("  residual 7/2 - vartheta(C7) =", f"{3.5 - _theta7_f:.12f}")
    print("  all-d: chi_bar_f(C7^d) = (7/2)^d exactly; relative slack -> 1 exponentially")
    print()
    print("THEOREM 2 (entanglement-assisted / Schrijver-Szegedy ceiling)")
    print("  alpha(G) <= alpha*(G) <= floor(vartheta(G)) <= vartheta(G)")
    print("  exact alpha*: C5=2, C7=3, Cbar7=2, C5^2=5;  10 <= alpha*(C7^2) <= 11 (open)")
    print("  Theta*(G) := sup_d alpha*(G^d)^(1/d) <= vartheta(G) pointwise")
    print("  => any phi<=vartheta fails strict Gate 3 on Cbar7: phi(Cbar7)<=vartheta(Cbar7)")
    print()
    print("THEOREM 3 (global-in-d floor contraction")
    print("  r_d = floor(vartheta(C7)^d)^(1/d) -> vartheta(C7); defect <= 1/(d r_d^(d-1))")
    print("  d : floor(vartheta^d) : r_d          : vartheta - r_d")
    for row in table_c7[:8]:
        print(
            f"  {row['d']:2d}: {row['floor_vartheta_pow_d']:>12d} : "
            f"{row['dth_root_numerical']:.12f} : {row['vartheta_minus_root_numerical']:.12f}"
        )
    print()
    print("GATE PREVIEWS")
    print("  NS fractional-packing candidate: FAILED CHECKS =",
          [k for k, v in gate_ns_checks.items() if not v])
    print("  EA floor kill candidate: FAILED CHECKS =",
          [k for k, v in gate_ea_floor_checks.items() if not v])
    print()
    print("OUTPUT WRITTEN:", HERE / "output.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
