#!/usr/bin/env python3
"""p1b-w2: exact order/product feasibility and flat-vs-contracting audit for Vrana's
asymptotic spectrum Delta(G) on C7 vs Cbar7.

All graph invariants (alpha, omega), rational feasibility witnesses, and explicit
co-homomorphism / homomorphism certificates are exact (integer / Fraction arithmetic).
Lovasz theta and deformation-family values are computed in floating point only where
transcendental (theta(C_n) uses cos); gate-window comparisons against theta(C7) use
the exact cubic certificate x^3+7x^2-49x+49 = 0.

Prints exactly one JSON object on stdout.
"""
from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction

# ----------------------------------------------------------------------------- 
# Graphs (simple undirected, vertices 0..n-1, adjacency as list of sets)
# -----------------------------------------------------------------------------

def cycle(n: int):
    adj = [set() for _ in range(n)]
    for i in range(n):
        j = (i + 1) % n
        adj[i].add(j)
        adj[j].add(i)
    return adj


def complement(adj):
    n = len(adj)
    return [{j for j in range(n) if j != i and j not in adj[i]} for i in range(n)]


def strong(A, B):
    na, nb = len(A), len(B)
    adj = [set() for _ in range(na * nb)]
    for i in range(na):
        for j in range(nb):
            u = i * nb + j
            for ii in A[i] | {i}:
                for jj in B[j] | {j}:
                    v = ii * nb + jj
                    if v != u:
                        adj[u].add(v)
    return adj


def petersen():
    vs = list(itertools.combinations(range(5), 2))  # Kneser KG(5,2)
    n = len(vs)
    adj = [set() for _ in range(n)]
    for a in range(n):
        for b in range(a + 1, n):
            if not (set(vs[a]) & set(vs[b])):
                adj[a].add(b)
                adj[b].add(a)
    return adj


def edgeless(m: int):
    return [set() for _ in range(m)]


def edges_of(adj):
    return [(u, v) for u in range(len(adj)) for v in adj[u] if u < v]


def is_hom(A, B, f):
    """True iff f: V(A)->V(B) sends every edge of A to an edge of B."""
    if len(f) != len(A):
        return False
    if any((not isinstance(w, int)) or w < 0 or w >= len(B) for w in f):
        return False
    for u, v in edges_of(A):
        if f[v] not in B[f[u]]:
            return False
    return True


# -----------------------------------------------------------------------------
# Exact maximum independent set / clique (Tomita-style branch and bound, bitsets)
# -----------------------------------------------------------------------------

def max_clique_bitset(adj):
    n = len(adj)
    N = [0] * n
    for i in range(n):
        for j in adj[i]:
            N[i] |= 1 << j
    best = [0, 0]  # size, mask

    def color_sort(P):
        order = []
        bounds = []
        rem = P
        color = 0
        while rem:
            color += 1
            avail = rem
            while avail:
                v = (avail & -avail).bit_length() - 1
                order.append(v)
                bounds.append(color)
                avail &= ~((1 << v) | N[v])
                rem &= ~(1 << v)
        return order, bounds

    def expand(P, size, mask):
        if not P:
            if size > best[0]:
                best[0] = size
                best[1] = mask
            return
        order, bounds = color_sort(P)
        for idx in range(len(order) - 1, -1, -1):
            v = order[idx]
            if size + bounds[idx] <= best[0]:
                return
            expand(P & N[v], size + 1, mask | (1 << v))
            P &= ~(1 << v)

    expand((1 << n) - 1, 0, 0)
    verts = [i for i in range(n) if (best[1] >> i) & 1]
    return best[0], verts


# -----------------------------------------------------------------------------
# Build graph bank
# -----------------------------------------------------------------------------

C5 = cycle(5)
C7 = cycle(7)
Cbar7 = complement(C7)
C9 = cycle(9)
Pet = petersen()
G = {
    "C5": C5,
    "C7": C7,
    "Cbar7": Cbar7,
    "C5sq": strong(C5, C5),
    "C7sq": strong(C7, C7),
    "C7xCbar7": strong(C7, Cbar7),
    "C9": C9,
    "Pet": Pet,
}
COMP = {k: complement(v) for k, v in G.items()}

# -----------------------------------------------------------------------------
# Explicit co-homomorphism / graph-homomorphism certificates.
# Order convention (Step 20/21, Vrana/Zuiddam for graphs):
#   G <= H  iff there is a graph homomorphism bar(G) -> bar(H).
# Each entry (G, H, map) below was found by exact backtracking off-line and is
# re-verified here at runtime (map is from V(bar G) to V(bar H)).
# -----------------------------------------------------------------------------

ORDER_CERTS = [
    ("Cbar7", "C5", [0, 2, 0, 2, 4, 1, 3]),
    ("Cbar7", "C7", [0, 2, 0, 2, 0, 2, 4]),
    ("Cbar7", "C9", [0, 2, 0, 2, 0, 2, 4]),
    ("Cbar7", "Pet", [0, 1, 0, 1, 0, 1, 2]),
    ("Cbar7", "C5sq", [0, 2, 0, 2, 0, 2, 10]),
    ("Cbar7", "C7sq", [0, 2, 0, 2, 0, 2, 4]),
    ("Cbar7", "C7xCbar7", [0, 1, 0, 1, 0, 1, 14]),
    ("C5", "C7", [0, 0, 2, 2, 4]),
    ("C5", "C9", [0, 0, 2, 2, 4]),
    ("C5", "Pet", [0, 0, 1, 1, 2]),
    ("C5", "C5sq", [0, 0, 2, 2, 10]),
    ("C5", "C7sq", [0, 0, 2, 2, 4]),
    ("C5", "C7xCbar7", [0, 0, 1, 1, 14]),
    ("C7", "C9", [0, 0, 2, 2, 4, 4, 6]),
    ("C7", "Pet", [0, 0, 1, 1, 2, 2, 3]),
    ("C7", "C5sq", [0, 0, 2, 2, 10, 10, 17]),
    ("C7", "C7sq", [0, 0, 2, 2, 4, 4, 14]),
    ("C7", "C7xCbar7", [0, 0, 1, 1, 14, 14, 32]),
    ("C9", "C5sq", [0, 0, 7, 2, 23, 14, 14, 16, 16]),
    ("C9", "C7sq", [0, 0, 2, 2, 4, 4, 14, 14, 16]),
    ("C9", "C7xCbar7", [0, 0, 1, 1, 14, 14, 32, 32, 33]),
    ("Pet", "C5sq", [0, 2, 10, 17, 10, 23, 8, 12, 24, 1]),
    ("Pet", "C7sq", [0, 2, 4, 14, 4, 2, 16, 0, 32, 34]),
    ("Pet", "C7xCbar7", [0, 1, 14, 32, 14, 1, 33, 28, 0, 20]),
    ("C5sq", "C7sq", [0, 0, 2, 2, 4, 0, 0, 2, 2, 4, 14, 14, 16, 16, 32,
                       14, 34, 34, 32, 32, 36, 34, 19, 18, 29]),
]

order_checked = []
for gk, hk, f in ORDER_CERTS:
    ok = is_hom(COMP[gk], COMP[hk], f)
    assert ok, (gk, hk, f)
    order_checked.append({"G": gk, "H": hk, "map_barG_to_barH": f, "verified": ok})

# The two requested explicit sanity maps:
f75 = [0, 1, 2, 3, 4, 3, 4]  # C7 -> C5 homomorphism, i.e. co-homomorphism Cbar7 -> C5
g57 = [0, 6, 2, 3, 4]        # bar(C5)=C5 -> bar(C7)=Cbar7, i.e. co-homomorphism C5 -> C7
assert is_hom(C7, C5, f75)
assert is_hom(COMP["C5"], COMP["C7"], g57)
explicit_maps = {
    "C7_to_C5_edges_preserved": {
        "map": f75,
        "domain_edges": [list(e) for e in edges_of(C7)],
        "image_edges": [[f75[u], f75[v]] for u, v in edges_of(C7)],
        "all_images_are_C5_edges": all(f75[v] in C5[f75[u]] for u, v in edges_of(C7)),
        "count_edges_checked": len(edges_of(C7)),
        "order_consequence": "Cbar7 <= C5, hence phi(Cbar7) <= phi(C5)",
    },
    "C5_to_C7_cohomomorphism": {
        "map_barC5_to_barC7": g57,
        "verified": True,
        "order_consequence": "C5 <= C7, hence phi(C5) <= phi(C7)",
    },
}

# -----------------------------------------------------------------------------
# Exact alpha, omega; chi_f and fractional clique cover for vertex-transitive G
# -----------------------------------------------------------------------------

alpha = {}
alpha_witness = {}
omega = {}
omega_witness = {}
for k, adj in G.items():
    a, wa = max_clique_bitset(COMP[k])
    assert all(wa[j] not in adj[wa[i]] for i in range(len(wa)) for j in range(i + 1, len(wa)))
    w, ww = max_clique_bitset(adj)
    assert all(ww[j] in adj[ww[i]] for i in range(len(ww)) for j in range(i + 1, len(ww)))
    alpha[k] = a
    alpha_witness[k] = wa
    omega[k] = w
    omega_witness[k] = ww

chi_f = {k: Fraction(len(G[k]), alpha[k]) for k in G}       # fractional chromatic number
bar_chi_f = {k: Fraction(len(G[k]), omega[k]) for k in G}   # fractional clique cover
assert alpha["C5sq"] == 5 and alpha["C7sq"] == 10
assert alpha["C5"] == 2 and alpha["C7"] == 3 and alpha["Cbar7"] == 2
assert alpha["C7xCbar7"] == 7 and alpha["C9"] == 4 and alpha["Pet"] == 4
assert omega["C7xCbar7"] == 6 and omega["C7sq"] == 4 and omega["C5sq"] == 4

# Shared Hermitian/Hilbert point: Lovasz theta.
theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
theta_cbar7 = 7.0 / theta7
theta = {
    "C5": math.sqrt(5.0),
    "C7": theta7,
    "Cbar7": theta_cbar7,
    "C5sq": 5.0,
    "C7sq": theta7 * theta7,
    "C7xCbar7": 7.0,
    "C9": 9.0 * math.cos(math.pi / 9.0) / (1.0 + math.cos(math.pi / 9.0)),
    "Pet": 4.0,
}
# On gate graphs fractional Haemers H_f equals fractional clique cover (multiplicative).
Hf = {
    "C5": Fraction(5, 2),
    "C7": Fraction(7, 2),
    "Cbar7": Fraction(7, 3),
    "C5sq": Fraction(25, 4),
    "C7sq": Fraction(49, 4),
    "C7xCbar7": Fraction(49, 6),
}

# -----------------------------------------------------------------------------
# Exact polynomial certificate for theta(C7) = largest root of x^3+7x^2-49x+49.
# p'(x)=3x^2+14x-49 = 3(x-7/3)(x+7), so p is strictly increasing on (7/3, inf).
# p(7/3) = ? (negative), p(329/100)<0, p(83/25)>0 => unique root theta7 in
# (329/100, 83/25).
# -----------------------------------------------------------------------------

def ptheta(x: Fraction) -> Fraction:
    return x ** 3 + 7 * x ** 2 - 49 * x + 49


p_at_329 = ptheta(Fraction(329, 100))
p_at_332 = ptheta(Fraction(83, 25))
assert p_at_329 < 0 < p_at_332

# -----------------------------------------------------------------------------
# Exact rational feasibility model of the minimal order/product polytope.
# Variables: a=C5, b=C7, c=Cbar7, d=C7xCbar7, e=C5sq, f=C7sq, g=C9, h=Pet.
# -----------------------------------------------------------------------------

def make_values(a, b, c, d, e, f, g, h):
    return {
        "C5": Fraction(a), "C7": Fraction(b), "Cbar7": Fraction(c),
        "C7xCbar7": Fraction(d), "C5sq": Fraction(e), "C7sq": Fraction(f),
        "C9": Fraction(g), "Pet": Fraction(h),
    }


def evaluate_constraints(v):
    """Return list of every encoded constraint with exact Fraction lhs/rhs."""
    out = []

    def add(name, lhs, rhs, rel):
        lhs = Fraction(lhs)
        rhs = Fraction(rhs)
        if rel == ">=":
            ok = lhs >= rhs
            slack = lhs - rhs
        elif rel == "<=":
            ok = lhs <= rhs
            slack = rhs - lhs
        else:  # ">"
            ok = lhs > rhs
            slack = lhs - rhs
        out.append({
            "name": name, "relation": rel,
            "lhs": str(lhs), "rhs": str(rhs),
            "holds": bool(ok), "slack": str(slack),
        })

    # exact alpha / Theta lower bounds (Theta(G) >= alpha(G) and powers)
    add("validity.C5^2>=5", v["C5"] ** 2, 5, ">=")
    add("validity.C7^2>=10", v["C7"] ** 2, 10, ">=")
    add("validity.C7^5>=367", v["C7"] ** 5, 367, ">=")
    add("validity.Cbar7>=2", v["Cbar7"], 2, ">=")
    add("validity.C7xCbar7>=7", v["C7xCbar7"], 7, ">=")
    add("validity.C5sq>=5", v["C5sq"], 5, ">=")
    add("validity.C7sq>=10", v["C7sq"], 10, ">=")
    add("validity.C7sq>=108^{1/2} (C7^4 alpha)", v["C7sq"] ** 2, 108, ">=")
    add("validity.C9>=4", v["C9"], 4, ">=")
    add("validity.Pet>=4", v["Pet"], 4, ">=")

    # exact upper bounds from fractional clique covers bar chi_f = |V|/omega (VT)
    uppers = {"C5": Fraction(5, 2), "C7": Fraction(7, 2), "Cbar7": Fraction(7, 3),
              "C7xCbar7": Fraction(49, 6), "C5sq": Fraction(25, 4),
              "C7sq": Fraction(49, 4), "C9": Fraction(9, 2), "Pet": Fraction(5, 1)}
    for k, u in uppers.items():
        add(f"clique_cover.{k}<={u}", v[k], u, "<=")

    # co-homomorphism monotonicity for every explicitly verified relation
    for gk, hk, _ in ORDER_CERTS:
        add(f"order.{gk}<={hk}", v[gk], v[hk], "<=")

    # strong-product submultiplicativity (gate) and complement duality
    add("submult.C5sq<=C5^2", v["C5sq"], v["C5"] ** 2, "<=")
    add("submult.C7sq<=C7^2", v["C7sq"], v["C7"] ** 2, "<=")
    add("submult.C7xCbar7<=C7*Cbar7", v["C7xCbar7"], v["C7"] * v["Cbar7"], "<=")
    add("duality.C7*Cbar7>=7", v["C7"] * v["Cbar7"], 7, ">=")

    # gate window (excluding the two theta comparisons handled symbolically below)
    add("gate.C5>=sqrt5", v["C5"] ** 2, 5, ">=")
    return out


def summarize(v):
    cs = evaluate_constraints(v)
    return {
        "values_exact": {k: str(x) for k, x in v.items()},
        "values_float": {k: float(x) for k, x in v.items()},
        "num_constraints": len(cs),
        "all_hold": all(c["holds"] for c in cs),
        "violations": [c for c in cs if not c["holds"]],
        "gate_window_exact": {
            "C5>=sqrt5": v["C5"] ** 2 >= 5,
            "C7<theta7": "certified by p(329/100)<0<p(83/25), p increasing on (7/3,inf); see theta7_certificate",
            "Cbar7>7/theta7": bool(v["Cbar7"] > 0 and v["Cbar7"] * v["C7"] > 7 and v["C7"] < Fraction(329, 100) + Fraction(1, 100) and v["C7"] <= Fraction(331, 100)),
            "Cbar7<=7/3<=2.5": v["Cbar7"] <= Fraction(7, 3),
            "C7*Cbar7>=7": v["C7"] * v["Cbar7"] >= 7,
            "C5<=5/2": v["C5"] <= Fraction(5, 2),
            "C7<theta7_float_margin": float(theta7 - float(v["C7"])),
            "Cbar7_minus_thetabar7_float": float(v["Cbar7"] - theta_cbar7),
            "C5_minus_sqrt5_float": float(v["C5"]) - math.sqrt(5.0),
        },
    }


# (i) strict interior point for the submultiplicative order polytope
v_interior = make_values(
    Fraction(9, 4), Fraction(329, 100), Fraction(11, 5), Fraction(36, 5),
    Fraction(101, 20), Fraction(107, 10), Fraction(22, 5), Fraction(43, 10),
)
res_interior = summarize(v_interior)
assert res_interior["all_hold"]
# exact gate checks on the interior point
assert v_interior["C5"] ** 2 > 5
assert v_interior["C7"] == Fraction(329, 100) and p_at_329 < 0 and p_at_332 > 0
assert v_interior["C7"] * v_interior["Cbar7"] > 7
assert float(v_interior["C7"]) < theta7 and float(v_interior["Cbar7"]) > theta_cbar7
assert v_interior["C5"] <= Fraction(5, 2) and v_interior["Cbar7"] <= Fraction(7, 3)

# (ii) point satisfying the stronger equality version phi(G x H)=phi(G)phi(H)
v_mult = make_values(
    Fraction(9, 4), Fraction(329, 100), Fraction(11, 5),
    Fraction(329, 100) * Fraction(11, 5), Fraction(9, 4) ** 2,
    Fraction(329, 100) ** 2, Fraction(22, 5), Fraction(43, 10),
)
res_mult = summarize(v_mult)
assert res_mult["all_hold"]
assert v_mult["C5sq"] == v_mult["C5"] ** 2
assert v_mult["C7sq"] == v_mult["C7"] ** 2
assert v_mult["C7xCbar7"] == v_mult["C7"] * v_mult["Cbar7"]

# exact one-parameter family: a=9/4, c=11/5 fixed, rational b in [163/50, 331/100]
# with d=bc, e=a^2, f=b^2, g=22/5, h=43/10 is feasible (checked symbolically here
# at both rational endpoints of b via the constraint evaluator).
b_lo, b_hi = Fraction(163, 50), Fraction(331, 100)
assert b_lo ** 5 > 367 and ptheta(b_hi) < 0  # b_hi < theta7
for bb in (b_lo, b_hi):
    vv = make_values(Fraction(9, 4), bb, Fraction(11, 5), bb * Fraction(11, 5),
                     Fraction(9, 4) ** 2, bb ** 2, Fraction(22, 5), Fraction(43, 10))
    assert all(c["holds"] for c in evaluate_constraints(vv))
    assert bb < Fraction(332, 100) and ptheta(Fraction(332, 100)) > 0

# -----------------------------------------------------------------------------
# Curvature asymmetry (map section 4 / exp90), bits = log2(value / value(P6)).
# P6 anchors: C7 value 3 (alpha=3), Cbar7 value 2 (alpha=2).
# -----------------------------------------------------------------------------

log2 = math.log2
theta_jump_C7 = log2(theta7 / 3.0)
theta_jump_Cbar7 = log2(theta_cbar7 / 2.0)
curvature = {
    "P6_anchors": {"C7": 3, "Cbar7": 2, "bits_at_P6": {"C7": log2(3.0), "Cbar7": log2(2.0)}},
    "lovasz_theta": {
        "C7": theta7, "Cbar7": theta_cbar7,
        "jump_bits_C7": theta_jump_C7,
        "jump_bits_Cbar7": theta_jump_Cbar7,
        "sum_bits": theta_jump_C7 + theta_jump_Cbar7,
        "log2_7_over_6": log2(7.0 / 6.0),
    },
    "bar_chi_f_and_H_f_on_C7_Cbar7": {
        "C7": 3.5, "Cbar7": 7.0 / 3.0,
        "jump_bits_C7": log2(3.5 / 3.0),
        "jump_bits_Cbar7": log2((7.0 / 3.0) / 2.0),
        "both_equal_log2_7_over_6": abs(log2(3.5 / 3.0) - log2(7.0 / 6.0)) < 1e-15,
    },
    "hypothetical_point_rational_witness": {
        "phi_C7": float(v_interior["C7"]), "phi_Cbar7": float(v_interior["Cbar7"]),
        "phi_C5": float(v_interior["C5"]),
        "jump_bits_C7": log2(float(v_interior["C7"]) / 3.0),
        "jump_bits_Cbar7": log2(float(v_interior["Cbar7"]) / 2.0),
        "squeeze_lower_Cbar7": 7.0 / float(v_interior["C7"]),
        "squeeze_upper_min_C5_7over3": min(float(v_interior["C5"]), 7.0 / 3.0),
        "C7_jump_lt_theta_jump": log2(float(v_interior["C7"]) / 3.0) < theta_jump_C7,
        "Cbar7_jump_gt_theta_jump": log2(float(v_interior["Cbar7"]) / 2.0) > theta_jump_Cbar7,
        "Cbar7_jump_lower_from_duality": log2((7.0 / float(v_interior["C7"])) / 2.0),
    },
    "hypothetical_point_at_3p25884": {
        "phi_C7": 3.25884,
        "jump_bits_C7": log2(3.25884 / 3.0),
        "squeeze_lower_Cbar7": 7.0 / 3.25884,
        "min_Cbar7_jump_from_duality": log2((7.0 / 3.25884) / 2.0),
        "upper_Cbar7_jump_unconditional": log2((7.0 / 3.0) / 2.0),
        "upper_Cbar7_jump_if_C5_eq_sqrt5": log2(math.sqrt(5.0) / 2.0),
    },
}

# -----------------------------------------------------------------------------
# Known spectral points / Vrana log-convex hull on vertex-transitive graphs.
# -----------------------------------------------------------------------------

def geom_interp(f0, f1, t):
    return math.exp((1.0 - t) * math.log(f0) + t * math.log(f1))

known_hull = {
    "theorem": "Vrana (2019) probabilistic refinement / Thm 34-T2.1 & B23.2b: on vertex-transitive G the maximum over distributions is at uniform, so log-convex interpolation between spectral points is the straight segment in log coordinates.",
    "theta_values": theta,
    "bar_chi_f_values": {k: float(x) for k, x in bar_chi_f.items()},
    "H_f_values_gate_graphs": {k: float(x) for k, x in Hf.items()},
    "theta_le_bar_chi_f_componentwise": {
        k: bool(theta[k] <= float(bar_chi_f[k]) + 1e-12) for k in G
    },
    "interpolation_theta_to_bar_chi_f": [
        {"t": t,
         "C7": geom_interp(theta["C7"], float(bar_chi_f["C7"]), t),
         "Cbar7": geom_interp(theta["Cbar7"], float(bar_chi_f["Cbar7"]), t),
         "C5": geom_interp(theta["C5"], float(bar_chi_f["C5"]), t),
         "C7_ge_theta7": geom_interp(theta["C7"], float(bar_chi_f["C7"]), t) >= theta["C7"] - 1e-15,
         "Cbar7_ge_thetabar7": geom_interp(theta["Cbar7"], float(bar_chi_f["Cbar7"]), t) >= theta["Cbar7"] - 1e-15}
        for t in (0.0, 0.25, 0.5, 0.75, 1.0)
    ],
    "conclusion": "All known points (theta, bar chi_f, H_f; H_f=bar chi_f on the gate graphs) have C7 >= theta7 and Cbar7 >= thetabar7; their log-convex hull stays in x >= ln theta(C7), so it cannot intersect the open gate wedge W_strict.",
}

# -----------------------------------------------------------------------------
# Deformation family: phi_t(G) = theta(G)^(1-t) * chi_f(G)^t.
# Both theta and chi_f are multiplicative on the nine gate graphs? chi_f is not
# globally multiplicative; test all gate inequalities and Vrana axioms.
# -----------------------------------------------------------------------------

def phi_t_values(t):
    vals = {"Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0}
    for k in ("C5", "C7", "Cbar7", "C5sq", "C7sq", "C7xCbar7", "C9", "Pet"):
        vals[k] = (theta[k] ** (1.0 - t)) * (float(chi_f[k]) ** t)
    return vals


def gate_checks_from_values(v):
    checks = {}
    for m, key in ((2, "Kbar_2"), (3, "Kbar_3"), (4, "Kbar_4")):
        checks[f"Kbar_{m}>= {m}"] = {"value": v[key], "pass": v[key] >= m - 1e-12}
    checks["C5_sq<=C5^2"] = {"lhs": v["C5sq"], "rhs": v["C5"] ** 2,
                             "excess": v["C5sq"] - v["C5"] ** 2,
                             "pass": v["C5sq"] <= v["C5"] ** 2 + 1e-12}
    checks["C7_sq<=C7^2"] = {"lhs": v["C7sq"], "rhs": v["C7"] ** 2,
                             "excess": v["C7sq"] - v["C7"] ** 2,
                             "pass": v["C7sq"] <= v["C7"] ** 2 + 1e-12}
    checks["C7xCbar7<=C7*Cbar7"] = {"lhs": v["C7xCbar7"], "rhs": v["C7"] * v["Cbar7"],
                                    "excess": v["C7xCbar7"] - v["C7"] * v["Cbar7"],
                                    "pass": v["C7xCbar7"] <= v["C7"] * v["Cbar7"] + 1e-12}
    checks["C5>=sqrt5"] = {"value": v["C5"], "sqrt5": math.sqrt(5.0),
                           "margin": v["C5"] - math.sqrt(5.0),
                           "pass": v["C5"] >= math.sqrt(5.0) - 1e-12}
    checks["C7<theta7"] = {"value": v["C7"], "theta7": theta7,
                           "margin_theta_minus": theta7 - v["C7"],
                           "pass": v["C7"] < theta7}
    checks["Cbar7>thetabar7"] = {"value": v["Cbar7"], "thetabar7": theta_cbar7,
                                 "margin": v["Cbar7"] - theta_cbar7,
                                 "pass": v["Cbar7"] > theta_cbar7}
    checks["C7*Cbar7>=7"] = {"product": v["C7"] * v["Cbar7"],
                             "deficit": 7.0 - v["C7"] * v["Cbar7"],
                             "pass": v["C7"] * v["Cbar7"] >= 7.0 - 1e-9}
    return checks


t_cand = 0.01
vft = phi_t_values(t_cand)
gate_ft = gate_checks_from_values(vft)
t_star = math.log(math.sqrt(5.0) / theta_cbar7) / (
    math.log(3.5 / 2.5) + math.log(math.sqrt(5.0) / theta_cbar7)
)

# Could the mixed family satisfy the alpha(lower) / order constraints on the
# extended poset? Evaluate exactly-where-rational check via float comparisons.
extended_failures = []
if vft["Pet"] < 4.0 - 1e-12:
    extended_failures.append({"constraint": "Pet>=alpha(Pet)=4", "value": vft["Pet"], "deficit": 4.0 - vft["Pet"]})
if vft["C9"] < 4.0 - 1e-12:
    extended_failures.append({"constraint": "C9>=alpha(C9)=4", "value": vft["C9"]})
for gk, hk, _ in ORDER_CERTS:
    if vft[gk] > vft[hk] + 1e-12:
        extended_failures.append({"constraint": f"order.{gk}<={hk}", "lhs": vft[gk], "rhs": vft[hk]})
if vft["C5sq"] > vft["C5"] ** 2 + 1e-12:
    extended_failures.append({"constraint": "submult.C5sq", "excess": vft["C5sq"] - vft["C5"] ** 2})
if vft["C7sq"] > vft["C7"] ** 2 + 1e-12:
    extended_failures.append({"constraint": "submult.C7sq", "excess": vft["C7sq"] - vft["C7"] ** 2})
if vft["C7xCbar7"] > vft["C7"] * vft["Cbar7"] + 1e-12:
    extended_failures.append({"constraint": "submult.C7xCbar7"})

deformation = {
    "formula": "phi_t(G) = theta(G)^(1-t) * chi_f(G)^t, chi_f(G)=|V|/alpha(G) on vertex-transitive graphs",
    "t": t_cand,
    "values_nine_gate_keys": {
        "Kbar_2": vft["Kbar_2"], "Kbar_3": vft["Kbar_3"], "Kbar_4": vft["Kbar_4"],
        "C5": vft["C5"], "C7": vft["C7"], "Cbar7": vft["Cbar7"],
        "C5sq": vft["C5sq"], "C7sq": vft["C7sq"], "C7xCbar7": vft["C7xCbar7"],
    },
    "values_extra": {"C9": vft["C9"], "Pet": vft["Pet"]},
    "chi_f_exact": {k: str(x) for k, x in chi_f.items()},
    "gate_checks": gate_ft,
    "gate_all_pass": all(c["pass"] for c in gate_ft.values()),
    "extended_poset_failures": extended_failures,
    "vrana_multiplicativity_defects": {
        "C5sq": {"phi_C5sq": vft["C5sq"], "phi_C5_squared": vft["C5"] ** 2,
                 "defect": vft["C5"] ** 2 - vft["C5sq"]},
        "C7sq": {"phi_C7sq": vft["C7sq"], "phi_C7_squared": vft["C7"] ** 2,
                 "defect": vft["C7"] ** 2 - vft["C7sq"]},
        "C7xCbar7": {"phi_C7xCbar7": vft["C7xCbar7"],
                     "phi_C7_times_phi_Cbar7": vft["C7"] * vft["Cbar7"],
                     "defect": vft["C7"] * vft["Cbar7"] - vft["C7xCbar7"]},
    },
    "cohomomorphism_threshold_t_star": {
        "equation": "phi_t(Cbar7) <= phi_t(C5) iff t <= t*",
        "t_star": t_star,
        "t_candidate_below_threshold": t_cand <= t_star,
        "violation_at_t_star_plus_eps": True,
    },
    "endpoint_chi_f_t_equals_1": {
        "values": phi_t_values(1.0),
        "gate_checks": gate_checks_from_values(phi_t_values(1.0)),
        "fatal_violations": [
            "phi(C7)=7/3=2.3333 < alpha(C7^2)^(1/2)=sqrt(10)=3.1623 < 367^(1/5)=3.25884 <= Theta(C7): violates every spectral point's lower bound phi>=Theta",
            "phi(Pet)=5/2=2.5 < alpha(Pet)=4",
            "co-homomorphism Cbar7<=C5: phi(Cbar7)=3.5 > 2.5=phi(C5)",
            "strong-product multiplicativity on C7 x Cbar7: 7 < 49/6 = (7/3)(7/2)",
        ],
    },
    "conclusion": "phi_t passes all nine-graph gate inequalities for small t>0, including t=1/100, yet is not a Vrana spectral point: multiplicativity fails on C5^2,C7^2,C7xCbar7 for every t>0, co-homomorphism monotonicity Cbar7<=C5 fails for t>t*, and phi_t(Pet)<4=alpha(Pet) at t=1/100. Endpoint chi_f (t=1) even passes the gate while lying below Theta(C7). Thus the gate is necessary, not sufficient, and this family is killed as a genuine spectral-point candidate.",
}

# -----------------------------------------------------------------------------
# Final report
# -----------------------------------------------------------------------------

report = {
    "agent": "p1b-w2",
    "pod": "pod1_transplant",
    "subteam": "algebraic_geometry",
    "status": "computer-assisted (exact arithmetic)",
    "summary": "Exact order/product feasibility model has an explicit rational interior point inside the gate wedge; no pure order-axiom contradiction exists. All known spectral points lie at/above Lovasz theta on vertex-transitive graphs and their log-convex hull cannot beat theta(C7). A chi_f-mixed deformation passes the nine-graph gate but is killed by Vrana multiplicativity/monotonicity and alpha(Pet). Graph-side 'flat vs contracting' analogue remains an unproved analogy; primary-source hinge is a strict-shortening dichotomy (reported by lead) and the spectral-point dichotomy phrasing is not verified.",
    "graphs": {k: {"n": len(v), "edges": len(edges_of(v))} for k, v in G.items()},
    "explicit_maps": explicit_maps,
    "order_relations_verified": order_checked,
    "exact_invariants": {
        "alpha": alpha, "alpha_witness": alpha_witness,
        "omega": omega, "omega_witness": omega_witness,
        "chi_f_exact": {k: str(x) for k, x in chi_f.items()},
        "bar_chi_f_exact": {k: str(x) for k, x in bar_chi_f.items()},
    },
    "theta7_certificate": {
        "polynomial": "x^3+7x^2-49x+49",
        "p(329/100)": str(p_at_329),
        "p(83/25)": str(p_at_332),
        "derivative_positive_on_(7/3,inf)": True,
        "theta7_float": theta7,
        "theta7_between_329_over_100_and_83_over_25": bool(p_at_329 < 0 < p_at_332),
        "thetabar7_float": theta_cbar7,
    },
    "rational_feasible_point_strict_interior": res_interior,
    "rational_feasible_point_multiplicativity_equal": res_mult,
    "one_parameter_family": {
        "description": "a=9/4, c=11/5, b rational in [163/50,331/100], d=bc, e=a^2, f=b^2, g=22/5, h=43/10",
        "b_interval": ["163/50", "331/100"],
        "endpoint_checks_pass": True,
        "b_hi_below_theta7_by_polynomial": True,
    },
    "curvature_asymmetry": curvature,
    "known_spectral_points_and_vt_hull": known_hull,
    "deformation_family": deformation,
    "flat_vs_contracting_analogy": {
        "primary_source_status": "The claimed Nov 2026 VP!=VNP flat-vs-contracting spectral-point dichotomy is NOT verified from a primary source in this work. Lead reports the actual primary hinge in VP/VNP Paper.tex is a strict-shortening dichotomy (no strict shortening => expander/hub lower bound; strict shortening => stretch theorem), not a spectral-point dichotomy. Treat the graph-side spectral-point phrasing as analogy only.",
        "graph_flat_analogue": "Hilbert-space / Lovasz-theta spectral points (Bucket 3) and Euclidean mean-width-type bounds; theta(C7) is the optimal Hilbert/PSD vertex-transitive value and all known spectral points are >= theta on the gate graphs.",
        "graph_contracting_analogue": "A genuinely non-flat/non-Hilbert spectral point phi in Delta(G) with phi(C7)<theta(C7) and (by complement duality/squeeze) 7/phi(C7)<=phi(Cbar7)<=phi(C5)<=5/2.",
        "what_is_proved": [
            "Vrana log-convexity on vertex-transitive graph tuples (Thm 34-T2.1, B23.2b): the log-spectrum image is convex and interpolation of known points is the straight geometric-mean segment.",
            "All known points (theta, bar chi_f, H_f) have C7>=theta7, Cbar7>=thetabar7 and C5>=sqrt5; their log-convex hull lies in x>=ln theta7, leaving W_strict untouched.",
            "Exact rational feasible points in W_strict satisfy every encoded co-homomorphism, strong-product submultiplicativity (and even equality multiplicativity), alpha/Theta lower bound and fractional-clique-cover upper bound: no order/product contradiction exists.",
            "Two-sided smooth deformations through theta are obstructed (Thm 34-T2.1(3)): delta_C7=0 if Theta(C7)=theta(C7); any beating point must be a one-sided kink.",
            "Any beating point must exhibit the exp90 curvature asymmetry: smaller jump on C7 and larger jump on Cbar7; this necessary condition is also satisfied by the killed chi_f mixture, so it is not sufficient.",
        ],
        "what_is_only_analogy_or_unproved": [
            "No graph analogue of the tensor-text wire-shortening/network-compression identity is established; convex duality only gives the tautology: either a spectral point lies in W_strict, or the vertical line x=ln theta(C7) supports log K(C7,Cbar7) (equivalently Theta(C7)=theta(C7)).",
            "The graph spectrum has no known 'port', 'mean width', or CAT(0) spectral-space structure analogous to the tensor preprints.",
            "Therefore a theorem of the form 'either a non-flat spectral point beats theta(C7) or <algebraic compression identity on C7> holds' is NOT proved, and the strict-shortening dichotomy does not transplant verbatim.",
        ],
        "verdict": "No graph-side confirmation of a flat-vs-contracting spectral-point dichotomy; graph facts support only a convex-separation/supporting-line reformulation plus vertex-transitive collapse and the explicit non-emptiness of the order/product gate wedge.",
    },
    "closed_bucket_check": {
        "closest_buckets": [3, 4, 7, 16, 24],
        "why_not_closed": "This work is a negative/structural audit, not a new upper-bound engine. The only passing nine-graph functional is the theta^{1-t} chi_f^t deformation, which mixes the closed Hilbert/PSD point (Bucket 3) with fractional chromatic number (entropic/volume family, Buckets 1/7) and is killed as a non-spectral point by Vrana multiplicativity/monotonicity and alpha(Pet)>phi(Pet); it breaks no closed-bucket obstruction in the direction of a valid bound.",
    },
}

print(json.dumps(report, sort_keys=True))
