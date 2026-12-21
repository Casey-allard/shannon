#!/usr/bin/env python3
"""p1e-w3 — Round-2 T-2.

Fresh quantum/non-signaling global functional from the graph homomorphism game
(local / quantum / almost-quantum / quantum-commuting / no-signaling strategy
polytopes).  For a graph G let chi_C(H) be the smallest q for which the
homomorphism game H -> K_q has a perfect C-strategy.  The candidate upper
bounds are phi_C(G) = chi_C(complement(G)).  Then

    chi_f(bar G) <= chi_qc(bar G) <= chi_aq(bar G) <= chi_q(bar G) <= chi(bar G),

where chi_f is the fractional chromatic number (the NS threshold) and chi is
the ordinary chromatic number (the local/Bell-local threshold).  Equivalently,
for G itself,

    chi_bar_f(G) <= phi_qc(G) <= phi_aq(G) <= phi_q(G) <= chi_bar(G)

with chi_bar_f the fractional clique-cover number and chi_bar the integer
clique-cover number.  All intermediate quantities are integers, and on C7
the squeeze pins every one of them to 4:

    chi_bar_f(C7) = 7/2 = 3.5  ==>  ceil = 4 <= chi_C(bar C7) <= chi(bar C7) = 4.

Hence every homomorphism-game threshold functional takes the value 4 on C7
and fails species-2 Gate 3 (4 > vartheta(C7) = 3.317667...).  The Bell-local
(local polytope) functional phi_loc(G)=clique-cover number chi_bar(G) is
multiplicative under strong products, passes Gate 0, Gate 1 validity,
Gate 2 and complement duality, and fails ONLY gate3.C7_below_vartheta.
The NS limit reproduces the Round-1 fractional-clique-cover collapse.

Exact arithmetic: rational clique-cover certificates, exact Z[rho] interval
bounds for vartheta(C7) and vartheta(Cbar7); the integer clique-cover number
is solved exactly by a small set-cover MILP (HiGHS via scipy.optimize.milp)
over the enumerated maximal cliques, with explicit covers recorded.
"""
from __future__ import annotations

import json
import math
from decimal import Decimal, ROUND_FLOOR, localcontext
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent

# ---------------------------------------------------------------------------
# Exact arithmetic in Z[rho], rho = 2 cos(pi/7), rho^3 = rho^2 + 2 rho - 1
# ---------------------------------------------------------------------------
def g_rho(x):
    return x * x * x - x * x - 2 * x + 1


def _rho_rational_bounds(digits=80):
    with localcontext() as ctx:
        ctx.prec = digits + 25
        x = Decimal(18) / Decimal(10)
        for _ in range(80):
            x = x - g_rho(x) / (3 * x * x - 2 * x - 2)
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
    return lo, hi


RHO_LO, RHO_HI = _rho_rational_bounds(80)


def interval_eval(a, b, c, lo=RHO_LO, hi=RHO_HI):
    a, b, c = F(a), F(b), F(c)
    low = high = a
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


# vartheta(C7) = -1 + 6 rho - 2 rho^2; vartheta(Cbar7) = 5 + 2 rho - 2 rho^2
TH7_LO, TH7_HI = interval_eval(-1, 6, -2)
THB_LO, THB_HI = interval_eval(5, 2, -2)
assert F(3) < TH7_LO and TH7_HI < F(4)
assert F(2) < THB_LO and THB_HI < F(3)
assert TH7_HI < F(7, 2)          # vartheta(C7) < 7/2 < 4
assert THB_HI < F(7, 3)          # vartheta(Cbar7) < 7/3 < 3
FLOOR_THETA7 = 3
STRICT_MARGIN = 1e-9
VARTHETA_C7 = float(7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0)))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7


# ---------------------------------------------------------------------------
# Graphs and maximal cliques
# ---------------------------------------------------------------------------
def cyc_adj(n, i, j):
    if i == j:
        return False
    d = (i - j) % n
    return d == 1 or d == n - 1


def comp_cyc_adj(n, i, j):
    return i != j and not cyc_adj(n, i, j)


def eq_or(pred):
    return lambda i, j: i == j or pred(i, j)


def strong_adj(adj_a, adj_b):
    def adj(u, v):
        if u == v:
            return False
        return ((u[0] == v[0]) or adj_a(u[0], v[0])) and (
            (u[1] == v[1]) or adj_b(u[1], v[1])
        )

    return adj


def build_masks(vertices, adj):
    n = len(vertices)
    masks = [0] * n
    for i, u in enumerate(vertices):
        m = 0
        for j, v in enumerate(vertices):
            if adj(u, v):
                m |= 1 << j
        masks[i] = m
    return masks


def maximal_cliques(adj_masks):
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


def path_adj(n):
    return lambda i, j: abs(i - j) == 1


def petersen_graph():
    verts = [("o", i) for i in range(5)] + [("i", i) for i in range(5)]

    def adj(u, v):
        if u == v:
            return False
        a, ia = u
        b, ib = v
        if a == "o" and b == "o":
            return cyc_adj(5, ia, ib)
        if a == "i" and b == "i":
            return ((ia - ib) % 5 in (2, 3))
        return ia == ib

    return verts, adj


C5 = lambda i, j: cyc_adj(5, i, j)          # noqa: E731
C7 = lambda i, j: cyc_adj(7, i, j)          # noqa: E731
CB7 = lambda i, j: comp_cyc_adj(7, i, j)    # noqa: E731

GATE_KEYS = (
    "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
    "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7",
)

graph_defs = {}
for m in (2, 3, 4):
    graph_defs[f"Kbar_{m}"] = (list(range(m)), lambda i, j: False)
graph_defs["P3"] = (list(range(3)), path_adj(3))
graph_defs["C4"] = (list(range(4)), lambda i, j: cyc_adj(4, i, j))
graph_defs["P6"] = (list(range(6)), path_adj(6))
graph_defs["C9"] = (list(range(9)), lambda i, j: cyc_adj(9, i, j))
graph_defs["Pet"] = petersen_graph()
graph_defs["C5"] = (list(range(5)), C5)
graph_defs["C7"] = (list(range(7)), C7)
graph_defs["Cbar7"] = (list(range(7)), CB7)
graph_defs["C5_sq"] = (
    [(i, j) for i in range(5) for j in range(5)], strong_adj(eq_or(C5), eq_or(C5))
)
graph_defs["C7_sq"] = (
    [(i, j) for i in range(7) for j in range(7)], strong_adj(eq_or(C7), eq_or(C7))
)
graph_defs["C7_x_Cbar7"] = (
    [(i, j) for i in range(7) for j in range(7)], strong_adj(eq_or(C7), eq_or(CB7))
)


# fractional clique-cover number (NS homomorphism threshold), exact candidates
PHI_NS = {
    "Kbar_2": F(2), "Kbar_3": F(3), "Kbar_4": F(4),
    "P3": F(2), "C4": F(2), "P6": F(3), "C9": F(9, 2), "Pet": F(5),
    "C5": F(5, 2), "C7": F(7, 2), "Cbar7": F(7, 3),
    "C5_sq": F(25, 4), "C7_sq": F(49, 4), "C7_x_Cbar7": F(49, 6),
}
# ordinary clique-cover number chi(bar G) (local/Bell-local homomorphism threshold)
PHI_LOCAL = {
    "Kbar_2": 2, "Kbar_3": 3, "Kbar_4": 4,
    "P3": 2, "C4": 2, "P6": 3, "C9": 5, "Pet": 5,
    "C5": 3, "C7": 4, "Cbar7": 3,
    "C5_sq": 8, "C7_sq": 14, "C7_x_Cbar7": 11,
}
# explicit exact fractional primal x (on vertices) and dual y (maximal cliques)
# for the non-uniform P3/P6 certificates; uniform clauses are handled below.
NONUNIFORM_PRIMAL = {
    "P3": [F(1), F(0), F(1)],
    "P6": [F(1), F(0), F(1), F(0), F(1), F(0)],
}
NONUNIFORM_DUAL_EDGES = {
    "P3": {(0, 1): F(1), (1, 2): F(1)},
    "P6": {(0, 1): F(1), (2, 3): F(1), (4, 5): F(1)},
}


def clique_cover_ilp(n, cliques):
    """Exact integer clique cover via HiGHS MILP over all maximal cliques."""
    m = len(cliques)
    A = np.zeros((n, m), dtype=float)
    for k, c in enumerate(cliques):
        for i in range(n):
            if (c >> i) & 1:
                A[i, k] = 1.0
    res = milp(
        c=np.ones(m),
        integrality=np.ones(m),
        bounds=Bounds(np.zeros(m), np.ones(m)),
        constraints=LinearConstraint(csc_matrix(A), np.ones(n), np.full(n, np.inf)),
        options={"time_limit": 30.0, "mip_rel_gap": 0.0},
    )
    assert res.status == 0 and res.success, (res.status, res.message)
    chosen = [int(round(v)) for v in res.x]
    cover_masks = [c for c, y in zip(cliques, chosen) if y == 1]
    # verify exact cover
    covered = 0
    for c in cover_masks:
        covered |= c
    assert covered == (1 << n) - 1
    value = int(round(float(res.fun)))
    assert abs(float(res.fun) - value) < 1e-7
    dual_bound = getattr(res, "mip_dual_bound", None)
    if dual_bound is not None:
        assert float(dual_bound) > value - 1.0 - 1e-7
    return value, cover_masks, None if dual_bound is None else float(dual_bound)


graph_reports = {}
for key in GATE_KEYS:
    verts, adj = graph_defs[key]
    n = len(verts)
    masks = build_masks(verts, adj)
    cliques = maximal_cliques(masks)
    sizes = [c.bit_count() for c in cliques]
    omega = max(sizes)
    # verify all are cliques
    for c in cliques:
        t = c
        while t:
            lsb = t & -t
            v = lsb.bit_length() - 1
            t ^= lsb
            assert ((c ^ lsb) & ~masks[v]) == 0

    # --- exact fractional primal/dual certificate ---
    fns = PHI_NS[key]
    if key in NONUNIFORM_PRIMAL:
        primal = NONUNIFORM_PRIMAL[key]
        dual_edges = NONUNIFORM_DUAL_EDGES[key]
        dual_total = sum(dual_edges.values())
        coverage = [F(0)] * n
        for (i, j), y in dual_edges.items():
            assert (masks[i] >> j) & 1
            coverage[i] += y
            coverage[j] += y
        assert all(v >= 1 for v in coverage)
        # every clique size <= omega check gives primal feasibility below
        for c in cliques:
            s = sum(primal[i] for i in range(n) if (c >> i) & 1)
            assert s <= 1
        assert sum(primal) == fns == dual_total
        frac_cert = "explicit nonuniform primal/dual (exact)"
    else:
        # regular maximal-clique incidence
        inc = [0] * n
        for c in cliques:
            t = c
            while t:
                lsb = t & -t
                v = lsb.bit_length() - 1
                t ^= lsb
                inc[v] += 1
        assert len(set(inc)) == 1, (key, inc, sizes)
        r = inc[0]
        assert all(s == omega for s in sizes)
        assert len(cliques) * omega == n * r
        assert F(n, omega) == fns == F(len(cliques), r)
        frac_cert = f"uniform primal 1/{omega}, dual 1/{r} (exact), {len(cliques)} maximal cliques"

    # --- integer clique cover ---
    value, cover_masks, dual_bound = clique_cover_ilp(n, cliques)
    assert value == PHI_LOCAL[key], (key, value, PHI_LOCAL[key])
    interval_lo = (fns.numerator + fns.denominator - 1) // fns.denominator
    assert interval_lo <= value

    graph_reports[key] = {
        "n_vertices": n,
        "omega_max_clique": omega,
        "n_maximal_cliques": len(cliques),
        "clique_size_multiset": sorted(set(sizes)),
        "phi_ns_fractional_clique_cover_exact": str(fns),
        "phi_ns_decimal": float(fns),
        "fractional_certificate": frac_cert,
        "phi_local_integer_clique_cover": value,
        "clique_cover_milp_dual_bound": dual_bound,
        "clique_cover_explicit_sizes": sorted(c.bit_count() for c in cover_masks),
        "intermediate_quantum_almostquantum_integer_interval": [interval_lo, value],
    }


# ---------------------------------------------------------------------------
# Gate v6 Species-2 checks (same IDs and thresholds as checks/verify_candidate.py)
# ---------------------------------------------------------------------------
def gate_v6_checks(values):
    v = {k: float(values[k]) for k in GATE_KEYS}
    checks = {}

    def add(cid, ok, observed):
        checks[cid] = {"passed": bool(ok), "observed": observed}

    add("gate0.known_lower_bound.C5_sq", v["C5_sq"] >= 5.0 - 1e-14, v["C5_sq"])
    add("gate0.known_lower_bound.C7", v["C7"] >= 3.258840066218353 - 1e-14, v["C7"])
    add("gate0.known_lower_bound.C7_sq", v["C7_sq"] >= 10.0 - 1e-14, v["C7_sq"])
    add("gate0.known_lower_bound.C7_x_Cbar7", v["C7_x_Cbar7"] >= 7.0 - 1e-14, v["C7_x_Cbar7"])
    for key, lb in (("P3", 2), ("C4", 2), ("P6", 3), ("C9", 4), ("Pet", 4)):
        add(f"gate0.known_lower_bound.{key}", v[key] >= lb - 1e-14, v[key])
    add("gate0.monotonicity.Cbar7_le_C5", v["Cbar7"] <= v["C5"] + 1e-12,
        {"Cbar7": v["Cbar7"], "C5": v["C5"]})
    add("gate0.monotonicity.C5_le_C7", v["C5"] <= v["C7"] + 1e-12,
        {"C5": v["C5"], "C7": v["C7"]})
    for m in (2, 3, 4):
        add(f"gate1.validity.Kbar_{m}", v[f"Kbar_{m}"] >= m - 1e-12, v[f"Kbar_{m}"])
    for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"),
                      ("C7_x_Cbar7", "C7", "Cbar7")):
        add(f"gate1.submultiplicative.{lhs}", v[lhs] <= v[a] * v[b] + 1e-12,
            {"lhs": v[lhs], "rhs": v[a] * v[b], "excess": v[lhs] - v[a] * v[b]})
    add("gate2.C5", v["C5"] >= math.sqrt(5.0) - 1e-12, v["C5"])
    add("gate3.C7_below_vartheta",
        v["C7"] < VARTHETA_C7 - STRICT_MARGIN * max(1.0, abs(VARTHETA_C7)),
        {"value": v["C7"], "vartheta": VARTHETA_C7, "margin": VARTHETA_C7 - v["C7"]})
    add("gate3.Cbar7_above_vartheta",
        v["Cbar7"] > VARTHETA_C7_COMP + STRICT_MARGIN * max(1.0, abs(VARTHETA_C7_COMP)),
        {"value": v["Cbar7"], "threshold": VARTHETA_C7_COMP,
         "margin": v["Cbar7"] - VARTHETA_C7_COMP})
    add("complement_duality.C7_Cbar7", v["C7"] * v["Cbar7"] >= 7.0 - 1e-9,
        {"product": v["C7"] * v["Cbar7"], "deficit": 7.0 - v["C7"] * v["Cbar7"]})
    failed = [k for k, c in checks.items() if not c["passed"]]
    return {"passed": len(failed) == 0, "failed_checks": failed, "checks": checks}


gate_ns = gate_v6_checks(PHI_NS)
gate_local = gate_v6_checks(PHI_LOCAL)
assert gate_ns["failed_checks"] == ["gate3.C7_below_vartheta"]
assert gate_local["failed_checks"] == ["gate3.C7_below_vartheta"]


# ---------------------------------------------------------------------------
# Independence-game / assisted-independence collapse (secondary fresh check)
# ---------------------------------------------------------------------------
# alpha(G) <= alpha*(G) <= floor(vartheta(G)); floor(vartheta(C7)) = 3.
floor_theta7, _, _ = (FLOOR_THETA7, None, None)
assert TH7_HI < F(4) and F(3) < TH7_LO
# explicit independent set of size 3 in C7: {0,2,4}
_ind = [0, 2, 4]
assert all(not C7(_ind[i], _ind[j]) for i in range(3) for j in range(i + 1, 3))
assert len(_ind) == 3 == FLOOR_THETA7
assert 3.0 < 3.258840066218353

independence_collapse = {
    "statement": (
        "Any one-shot correlation parameter normalized as an assisted independence "
        "number (alpha, alpha_q, alpha_aq, alpha_qc, alpha*, projective/tracial "
        "packing) and upper-bounded by alpha*(G)<=floor(vartheta(G)) takes the value "
        "<=3 on C7, strictly below the v6 gate0 certified lower bound 3.258840066218353. "
        "It therefore fails gate0.known_lower_bound.C7 and cannot be an upper-bound "
        "spectral point; taking the complement-dual n/psi(Gbar) is separately blocked "
        "by the complement-dual ceiling theorem (see README)."
    ),
    "alpha_C7_lower_witness": _ind,
    "alpha_star_C7_exact": 3,
    "floor_vartheta_C7": FLOOR_THETA7,
    "gate0_C7_lower": 3.258840066218353,
}


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------
out = {
    "agent": "p1e-w3",
    "round": 2,
    "workstream": "T-2",
    "pod": "pod1_transplant",
    "subteam": "quantum_information",
    "claim": (
        "The graph-homomorphism game over Bell-local / quantum / almost-quantum / "
        "quantum-commuting / no-signaling correlation polytopes yields the integer-"
        "valued hierarchy chi_bar_f(G) <= phi_qc(G) <= phi_aq(G) <= phi_q(G) <= "
        "chi_bar(G). On C7 the fractional clique cover 7/2 and integer clique cover 4 "
        "pin every intermediate threshold to 4, so every such correlation-game "
        "functional fails Species-2 Gate 3 (4 > vartheta(C7)). The local-polytope "
        "threshold phi_loc=chi_bar is an exactly certified multiplicative upper bound "
        "that passes all v6 Species-2 checks except gate3.C7_below_vartheta."
    ),
    "named_assumptions_attempted": {
        "A1": (
            "Almost-quantum / quantum-commuting strategies enlarge the quantum "
            "correlation set (Q subset Q_aq subset Q_qc subset NS); the attempted "
            "break is that the enlarged nonlocal-game threshold could give a new "
            "multiplicative upper bound distinct from vartheta/theta' / Bucket 3."
        ),
        "A2": (
            "Bell-local correlations form a strictly smaller polytope than quantum; "
            "the attempted break is that a local-polytope game threshold could be a "
            "submultiplicative bound below vartheta(C7) while exceeding vartheta(Cbar7)."
        ),
        "outcome": (
            "Both fail. A1 is squeezed to the integer 4 on C7 by 3.5<=chi<=4; A2 also "
            "gives 4 on C7 (clique-cover number), above vartheta(C7). No asymmetric "
            "spectral point; the correlation hierarchy hits Bucket 1 / the classical "
            "clique-cover / chromatic hierarchy, with no new point below vartheta(C7)."
        ),
    },
    "homomorphism_hierarchy_theorem": {
        "definition": (
            "For a strategy class C of two-player correlations (loc, q, aq, qc, ns), "
            "chi_C(H) is the least integer q such that the homomorphism game H -> K_q "
            "has a perfect C-strategy; phi_C(G) := chi_C(complement(G))."
        ),
        "ordering": (
            "chi_f(bar G) <= chi_qc(bar G) <= chi_aq(bar G) <= chi_q(bar G) <= "
            "chi(bar G); chi_f(bar G)=chi_bar_f(G), chi(bar G)=chi_bar(G)."
        ),
        "integrality_squeeze": (
            "Every intermediate chi_C(bar G) is an integer in "
            "[ceil(chi_bar_f(G)), chi_bar(G)]. On C7 this interval is [4,4], on C5 "
            "[3,3], on Cbar7 [3,3]; hence phi_aq/phi_q/phi_qc(C7)=4 and all fail "
            "gate3.C7_below_vartheta exactly as the local and NS limits do."
        ),
        "gate_graph_intervals": {
            k: graph_reports[k]["intermediate_quantum_almostquantum_integer_interval"]
            for k in GATE_KEYS
        },
    },
    "exact_ring": {
        "ring": "Z[rho], rho=2cos(pi/7), rho^3-rho^2-2rho+1=0",
        "rho_isolating_interval": [str(RHO_LO), str(RHO_HI)],
        "vartheta_C7": "-1 + 6 rho - 2 rho^2",
        "vartheta_Cbar7": "5 + 2 rho - 2 rho^2",
        "vartheta_C7_exact_interval": [str(TH7_LO), str(TH7_HI)],
        "vartheta_Cbar7_exact_interval": [str(THB_LO), str(THB_HI)],
        "certified_inequalities": [
            "7/2 > vartheta(C7) > 3.258840066218353 (strict gate3 kill)",
            "7/3 > vartheta(Cbar7) > 2.109916 (strict gate3 Cbar7 pass)",
            "floor(vartheta(C7))=3, used for independence-parameter collapse",
        ],
    },
    "graph_reports": graph_reports,
    "phi_ns_fractional_clique_cover_values": {k: str(PHI_NS[k]) for k in GATE_KEYS},
    "phi_local_clique_cover_values": {k: PHI_LOCAL[k] for k in GATE_KEYS},
    "gate_v6_preview": {
        "phi_ns_fractional_clique_cover": gate_ns,
        "phi_local_clique_cover": gate_local,
    },
    "independence_game_collapse": independence_collapse,
    "theorem_no_go_summary": [
        "T2-A (hierarchy sandwich): monotone correlation-set game thresholds are integer-valued and squeezed; C7 pinned to 4 > vartheta(C7), failing Gate 3.",
        "T2-B (complement-dual ceiling): for any valid lower bound psi on Theta, phi(G)=|V|/psi(Gbar) obeys phi(C7)>=7/vartheta(Cbar7)=vartheta(C7), failing Gate 3.",
        "T2-C (independence collapse): any alpha-type assisted parameter bounded by alpha*(G)<=floor(vartheta(G)) is <=3 on C7, below the v6 gate0 lower 3.25884.",
    ],
    "gate_verdict": {
        "passed_candidates": 0,
        "kills": {
            "POD1E-W32-HOM-LOCAL-CLIQUECOVER": gate_local["failed_checks"],
            "POD1E-W32-HOM-NS-FRAC": gate_ns["failed_checks"],
        },
    },
}


def main():
    (HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print("p1e-w3 Round-2 T-2 — homomorphism-game correlation-polytope hierarchy")
    print("=" * 78)
    print("phi_ns  = chi_bar_f (NS threshold) ; phi_loc = chi_bar (Bell-local threshold)")
    print(f"{'graph':14s} {'n':>3s} {'omega':>5s} {'phi_ns':>8s} {'interval':>10s} {'phi_loc':>7s}")
    for k in GATE_KEYS:
        r = graph_reports[k]
        lo, hi = r["intermediate_quantum_almostquantum_integer_interval"]
        print(f"{k:14s} {r['n_vertices']:3d} {r['omega_max_clique']:5d} "
              f"{r['phi_ns_decimal']:8.4f} [{lo},{hi}]".ljust(55) + f"{r['phi_local_integer_clique_cover']:7d}")
    print()
    print("v6 gate preview phi_local: failed =", gate_local["failed_checks"])
    print("v6 gate preview phi_ns   : failed =", gate_ns["failed_checks"])
    print("C7 squeeze: chi_bar_f(C7)=7/2=3.5 => ceil=4 <= chi_C(bar C7) <= chi(bar C7)=4")
    print("all intermediate quantum / almost-quantum / quantum-commuting thresholds = 4 > vartheta(C7)")
    print("independence-game collapse: alpha*(C7)=3 < 3.258840066218353 (fails gate0)")
    print("output written:", HERE / "output.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
