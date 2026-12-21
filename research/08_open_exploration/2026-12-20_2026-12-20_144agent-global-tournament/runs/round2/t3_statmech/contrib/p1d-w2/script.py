#!/usr/bin/env python3
"""Round-2 T-3 p1d-w2: entropy mechanisms with signed cancellation vs Theta(C7).

Deterministic exact-arithmetic audit:
  * exact independence polynomials and adjacency spectra for all 14 v6 gate graphs
  * positive hard-core annealed entropy functional phi_lambda(G)=ln Z_G(lambda)/ln lambda
    (full parameter-window analysis; Gate-0 monotonicity fails for every lambda>1)
  * Tsallis q-logarithm deformation (monotonicity fails for every q!=1, lambda>1)
  * signed / Mobius-truncated edge-inclusion-exclusion entropy (r=1 negative Z; r=2
    overestimates and fails Gate 3)
  * inventory of entropy routes and closed Bucket 1-28 assumptions.

Run from the workspace root with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py --json-out output.json
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import sys
import time
from decimal import Decimal, getcontext

import numpy as np

getcontext().prec = 70

THETA = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
THETA_COMP = 7.0 / THETA
SQRT5 = math.sqrt(5.0)
THETA_LOWER_LEAN = 3.258840066218353
STRICT_MARGIN = 1e-9
LOWER_EPS = 1e-14
KEYS = [
    "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C9", "Pet",
    "C5", "C7", "Cbar7", "C5_sq", "C7_sq", "C7_x_Cbar7",
]
ALPHA_ANCHOR = {
    "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.0, "Pet": 4.0,
    "C5_sq": 5.0, "C7_sq": 10.0, "C7_x_Cbar7": 7.0,
}

# Expected exact polynomials used only for cross-check (archived prior art).
KNOWN_C5_SQ = [1, 25, 200, 600, 575, 10]
KNOWN_C7_SQ = [1, 49, 980, 10388, 63553, 229908, 486668, 576856, 346381, 81095, 980]


# ---------------------------------------------------------------------------
# graphs
# ---------------------------------------------------------------------------
def cyc(n):
    return sorted(tuple(sorted((i, (i + 1) % n))) for i in range(n))


def path(n):
    return [(i, i + 1) for i in range(n - 1)]


def complement_edges(n, es):
    s = set(tuple(sorted(e)) for e in es)
    return [(i, j) for i in range(n) for j in range(i + 1, n) if (i, j) not in s]


def petersen_edges():
    pairs = list(itertools.combinations(range(5), 2))
    out = []
    for i in range(10):
        for j in range(i + 1, 10):
            if not (set(pairs[i]) & set(pairs[j])):
                out.append((i, j))
    return out


def strong_edges(n1, e1, n2, e2):
    e1 = set(tuple(sorted(x)) for x in e1)
    e2 = set(tuple(sorted(x)) for x in e2)
    E = set()
    for a in range(n1):
        for b in range(n2):
            for c in range(n1):
                for d in range(n2):
                    if (a, b) == (c, d):
                        continue
                    ok1 = (a == c) or (tuple(sorted((a, c))) in e1)
                    ok2 = (b == d) or (tuple(sorted((b, d))) in e2)
                    if ok1 and ok2:
                        E.add(tuple(sorted((a * n2 + b, c * n2 + d))))
    return sorted(E)


def build_graphs():
    e5 = cyc(5)
    e7 = cyc(7)
    ebar7 = complement_edges(7, e7)
    G = {}
    for m in (2, 3, 4):
        G[f"Kbar_{m}"] = (m, [])
    G["P3"] = (3, path(3))
    G["C4"] = (4, cyc(4))
    G["P6"] = (6, path(6))
    G["C9"] = (9, cyc(9))
    G["Pet"] = (10, petersen_edges())
    G["C5"] = (5, e5)
    G["C7"] = (7, e7)
    G["Cbar7"] = (7, ebar7)
    G["C5_sq"] = (25, strong_edges(5, e5, 5, e5))
    G["C7_sq"] = (49, strong_edges(7, e7, 7, e7))
    G["C7_x_Cbar7"] = (49, strong_edges(7, e7, 7, ebar7))
    return G


# ---------------------------------------------------------------------------
# exact independence polynomials
# ---------------------------------------------------------------------------
def independence_poly_bruteforce(n, edges):
    adj = [0] * n
    for u, v in edges:
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    coeff = [0] * (n + 1)
    for m in range(1 << n):
        ok = True
        for i in range(n):
            if (m >> i) & 1 and (adj[i] & m):
                ok = False
                break
        if ok:
            coeff[m.bit_count()] += 1
    while len(coeff) > 1 and coeff[-1] == 0:
        coeff.pop()
    return coeff


def transfer_poly(nx, states, pop, compat):
    ns = len(states)
    comp = [[compat(states[i], states[j]) for j in range(ns)] for i in range(ns)]
    in_nbr = [[i for i in range(ns) if comp[i][j]] for j in range(ns)]
    maxdeg = nx * max(pop)
    total = [0] * (maxdeg + 1)
    for s0 in range(ns):
        dp = [[0] * (maxdeg + 1) for _ in range(ns)]
        dp[s0][pop[s0]] = 1
        for _ in range(nx - 1):
            ndp = [[0] * (maxdeg + 1) for _ in range(ns)]
            for T in range(ns):
                sh = pop[T]
                row = ndp[T]
                for S in in_nbr[T]:
                    src = dp[S]
                    for k in range(maxdeg + 1 - sh):
                        v = src[k]
                        if v:
                            row[k + sh] += v
            dp = ndp
        for S in in_nbr[s0]:
            src = dp[S]
            for k in range(maxdeg + 1):
                total[k] += src[k]
    while len(total) > 1 and total[-1] == 0:
        total.pop()
    return total


def cycle_states(n):
    out = []
    for m in range(1 << n):
        ok = True
        for i in range(n):
            if (m >> i) & 1 and ((m >> ((i + 1) % n)) & 1):
                ok = False
                break
        if ok:
            out.append(m)
    return out


def poly_C5_sq():
    states = cycle_states(5)

    def compat(a, b):
        for i in range(5):
            if (a >> i) & 1:
                for j in range(5):
                    if (b >> j) & 1:
                        if (i - j) % 5 in (0, 1, 4):
                            return False
        return True

    return transfer_poly(5, states, [s.bit_count() for s in states], compat)


def poly_C7_sq():
    states = cycle_states(7)

    def compat(a, b):
        for i in range(7):
            if (a >> i) & 1:
                for j in range(7):
                    if (b >> j) & 1:
                        if (i - j) % 7 in (0, 1, 6):
                            return False
        return True

    return transfer_poly(7, states, [s.bit_count() for s in states], compat)


def poly_C7_x_Cbar7():
    # states = cliques of C7 = independent sets of Cbar7 (empty, 7 singletons, 7 edges)
    states = []
    for m in range(1 << 7):
        idx = [i for i in range(7) if (m >> i) & 1]
        ok = True
        for a in range(len(idx)):
            for b in range(a + 1, len(idx)):
                if (idx[b] - idx[a]) % 7 not in (1, 6):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            states.append(m)

    def compat(a, b):
        A = [i for i in range(7) if (a >> i) & 1]
        B = [j for j in range(7) if (b >> j) & 1]
        for y in A:
            for z in B:
                if (z - y) % 7 not in (1, 6):
                    return False
        return True

    return transfer_poly(7, states, [s.bit_count() for s in states], compat)


def all_polys(G):
    polys = {}
    for key in KEYS:
        n, edges = G[key]
        if n <= 10:
            polys[key] = independence_poly_bruteforce(n, edges)
        elif key == "C5_sq":
            polys[key] = poly_C5_sq()
        elif key == "C7_sq":
            polys[key] = poly_C7_sq()
        elif key == "C7_x_Cbar7":
            polys[key] = poly_C7_x_Cbar7()
        else:
            raise KeyError(key)
    return polys


# ---------------------------------------------------------------------------
# elementary exact evaluations
# ---------------------------------------------------------------------------
def eval_Z(poly, lam):
    """Exact integer Z_G(lam) for integer lam."""
    v = 0
    for c in reversed(poly):
        v = v * lam + c
    return v


def eval_Z_int(poly, lam):
    v = 0
    for c in reversed(poly):
        v = v * lam + c
    return v


def phi_annealed(poly, lam):
    return math.log(eval_Z(poly, lam)) / math.log(lam)


def log_q(x, q):
    if abs(q - 1.0) < 1e-15:
        return math.log(x)
    return (x ** (1.0 - q) - 1.0) / (1.0 - q)


def phi_tsallis(poly, lam, q):
    return log_q(float(eval_Z(poly, lam)), q) / log_q(float(lam), q)


def Z_ie_exact(n, edges, lam, r):
    """Exact truncated edge-inclusion-exclusion polynomial value for integer lam.

    Z_G(lam) = sum_{A subset E} (-1)^|A| lam^|V(A)| (1+lam)^(n-|V(A)|).
    """
    E = list(edges)
    total = 0
    for k in range(0, min(r, len(E)) + 1):
        for A in itertools.combinations(range(len(E)), k):
            verts = set()
            for idx in A:
                u, v = E[idx]
                verts.add(u)
                verts.add(v)
            total += (-1) ** k * (lam ** len(verts)) * ((1 + lam) ** (n - len(verts)))
    return total


# ---------------------------------------------------------------------------
# v6 gate predicate replication (for our own diagnostics; the real gate is run separately)
# ---------------------------------------------------------------------------
def gate_species2(v):
    checks = []

    def add(cid, ok, obs, req):
        checks.append({"id": cid, "passed": bool(ok), "observed": obs, "required": req})

    add("gate0.known_lower_bound.C5_sq", v["C5_sq"] >= 5.0 - LOWER_EPS, v["C5_sq"], ">=5")
    add("gate0.known_lower_bound.C7", v["C7"] >= THETA_LOWER_LEAN - LOWER_EPS, v["C7"], f">={THETA_LOWER_LEAN}")
    add("gate0.known_lower_bound.C7_sq", v["C7_sq"] >= 10.0 - LOWER_EPS, v["C7_sq"], ">=10")
    add("gate0.known_lower_bound.C7_x_Cbar7", v["C7_x_Cbar7"] >= 7.0 - LOWER_EPS, v["C7_x_Cbar7"], ">=7")
    for key, a in ALPHA_ANCHOR.items():
        if key in ("C5_sq", "C7_sq", "C7_x_Cbar7"):
            continue
        add(f"gate0.known_lower_bound.{key}", v[key] >= a - LOWER_EPS, v[key], f">={a}")
    add("gate0.monotonicity.Cbar7_le_C5", v["Cbar7"] <= v["C5"] + 1e-12, {"Cbar7": v["Cbar7"], "C5": v["C5"]}, "Cbar7<=C5")
    add("gate0.monotonicity.C5_le_C7", v["C5"] <= v["C7"] + 1e-12, {"C5": v["C5"], "C7": v["C7"]}, "C5<=C7")
    # v7 additions (gate 2026-12-20-v7): verified co-homomorphism monotonicities
    for lower, upper in (("P3", "Kbar_2"), ("C4", "Kbar_2"), ("P6", "Kbar_3"), ("P6", "C7")):
        add(
            f"gate0.monotonicity.{lower}_le_{upper}",
            v[lower] <= v[upper] + 1e-12,
            {lower: v[lower], upper: v[upper]},
            f"{lower}<={upper}",
        )
    for m in (2, 3, 4):
        key = f"Kbar_{m}"
        add(f"gate1.validity.{key}", v[key] >= m - 1e-12, v[key], f">={m}")
    for lhs, a, b in (("C5_sq", "C5", "C5"), ("C7_sq", "C7", "C7"), ("C7_x_Cbar7", "C7", "Cbar7")):
        rhs = v[a] * v[b]
        add(f"gate1.submultiplicative.{lhs}", v[lhs] <= rhs + 1e-12, {"lhs": v[lhs], "rhs": rhs}, f"{lhs}<={a}*{b}")
    add("gate2.C5", v["C5"] >= SQRT5 - 1e-12, v["C5"], ">=sqrt5")
    add(
        "gate3.C7_below_vartheta",
        v["C7"] < THETA - STRICT_MARGIN * max(1.0, abs(THETA)),
        {"value": v["C7"], "vartheta": THETA, "margin": THETA - v["C7"]},
        "C7<theta-margin",
    )
    add(
        "gate3.Cbar7_above_vartheta",
        v["Cbar7"] > THETA_COMP + STRICT_MARGIN * max(1.0, abs(THETA_COMP)),
        {"value": v["Cbar7"], "threshold": THETA_COMP, "margin": v["Cbar7"] - THETA_COMP},
        "Cbar7>theta_comp+margin",
    )
    add("complement_duality.C7_Cbar7", v["C7"] * v["Cbar7"] >= 7.0 - 1e-9, v["C7"] * v["Cbar7"], ">=7")
    failed = [c["id"] for c in checks if not c["passed"]]
    return {"passed": len(failed) == 0, "failed_checks": failed, "n_checks": len(checks), "checks": checks}


def bisect_crossing(f, a, b, iters=120):
    fa = f(a)
    fb = f(b)
    if fa == 0.0:
        return a
    if fb == 0.0:
        return b
    if fa * fb > 0:
        return None
    for _ in range(iters):
        m = 0.5 * (a + b)
        fm = f(m)
        if fa * fm <= 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return 0.5 * (a + b)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--json-out", default="output.json")
    args = ap.parse_args()
    t0 = time.time()
    G = build_graphs()
    polys = all_polys(G)

    # sanity: polynomial degree = alpha anchors, positive integer coeffs
    assert polys["C5_sq"] == KNOWN_C5_SQ, polys["C5_sq"]
    assert polys["C7_sq"] == KNOWN_C7_SQ, polys["C7_sq"]
    assert polys["C7"][-1] == 7 and polys["Cbar7"] == [1, 7, 7]
    assert polys["C7_x_Cbar7"][-1] == 14 and len(polys["C7_x_Cbar7"]) - 1 == 7

    out = {
        "agent": "p1d-w2",
        "pod": "pod1_transplant",
        "subteam": "statistical_mechanics",
        "workstream": "T-3 (Round 2, ORD-6)",
        "gate_version_targeted": "2026-12-20-v7",
        "python": sys.version,
        "numpy": np.__version__,
        "theta_C7_float": THETA,
        "vartheta_C7_complement_float": THETA_COMP,
        "sqrt5": SQRT5,
        "graph_keys": KEYS,
    }

    # --- 1. graph data, exact polynomials, spectra ---------------------------
    gdata = {}
    for key in KEYS:
        n, edges = G[key]
        poly = polys[key]
        # adjacency spectrum
        A = np.zeros((n, n), dtype=float)
        for u, v in edges:
            A[u, v] = A[v, u] = 1.0
        ev = np.linalg.eigvalsh(A)
        degs = [int(sum(1 for (u, v) in edges if u == i or v == i)) for i in range(n)]
        gdata[key] = {
            "n": n,
            "m_edges": len(edges),
            "regular": len(set(degs)) == 1,
            "degree_or_degree_seq": degs if len(set(degs)) > 1 else degs[0],
            "independence_polynomial_coeffs_ascending": [int(c) for c in poly],
            "independence_degree_alpha": len(poly) - 1,
            "Z_at_1": int(sum(poly)),
            "max_coefficient": int(max(poly)),
            "adjacency_eigenvalues_sorted_10dp": [round(float(x), 10) for x in ev],
            "lambda_min": float(ev[0]),
            "lambda_max": float(ev[-1]),
            "spectral_radius": float(max(abs(ev[0]), abs(ev[-1]))),
        }
    out["graphs"] = gdata
    out["polynomial_checks"] = {
        "C5_sq_matches_archived": polys["C5_sq"] == KNOWN_C5_SQ,
        "C7_sq_matches_Round1": polys["C7_sq"] == KNOWN_C7_SQ,
        "C7_x_Cbar7_alpha7_i7_14": polys["C7_x_Cbar7"] == [1, 49, 833, 6027, 19257, 25823, 11515, 14],
        "all_positive_integer_coeffs": all(all(isinstance(c, int) and c > 0 for c in p) for p in polys.values()),
    }

    # --- 2. Candidate A: positive annealed hard-core entropy ------------------
    lamA = 500
    valsA = {k: phi_annealed(polys[k], lamA) for k in KEYS}
    ZA = {k: eval_Z_int(polys[k], lamA) for k in KEYS}
    gateA = gate_species2(valsA)
    # parameter scan (key graphs)
    scan_lams = [1.01, 1.1, 2, 5, 10, 100, 180, 500, 1000, 5000, 100000]
    scan = {}
    for lam in scan_lams:
        v = {k: phi_annealed(polys[k], float(lam)) for k in KEYS}
        g = gate_species2(v)
        scan[str(lam)] = {
            "C5": v["C5"], "C7": v["C7"], "Cbar7": v["Cbar7"], "C5_sq": v["C5_sq"],
            "C7_sq": v["C7_sq"], "C7_x_Cbar7": v["C7_x_Cbar7"],
            "C5_sq_over_C5_sq_sq": v["C5_sq"] / (v["C5"] ** 2),
            "C7_sq_over_C7_sq_sq": v["C7_sq"] / (v["C7"] ** 2),
            "cross_over_product": v["C7_x_Cbar7"] / (v["C7"] * v["Cbar7"]),
            "failed_checks": g["failed_checks"],
        }
    # numerical crossings on (1,infty)
    crossings = {
        "lambda_where_C7_equals_theta": bisect_crossing(lambda l: phi_annealed(polys["C7"], l) - THETA, 400.0, 600.0),
        "lambda_where_C7_sq_over_C7_sq_sq_equals_1": bisect_crossing(
            lambda l: phi_annealed(polys["C7_sq"], l) - phi_annealed(polys["C7"], l) ** 2, 150.0, 220.0
        ),
        "lambda_where_C5_equals_sqrt5": bisect_crossing(lambda l: phi_annealed(polys["C5"], l) - SQRT5, 800.0, 1100.0),
        "lambda_where_C5_sq_over_C5_sq_sq_equals_1": bisect_crossing(
            lambda l: phi_annealed(polys["C5_sq"], l) - phi_annealed(polys["C5"], l) ** 2, 1.0001, 100.0
        ),
        "lambda_where_C7_equals_LeanLower": bisect_crossing(
            lambda l: phi_annealed(polys["C7"], l) - THETA_LOWER_LEAN, 1000.0, 5000.0
        ),
        "lambda_where_Cbar7_equals_theta_comp": bisect_crossing(
            lambda l: phi_annealed(polys["Cbar7"], l) - THETA_COMP, 1000.0, 1e12
        ),
    }
    out["candidate_A_annealed_entropy"] = {
        "definition": "phi_lambda(G) = ln Z_G(lambda) / ln lambda, lambda>1, where Z_G(lambda)=sum_k i_k(G) lambda^k is the hard-core independence polynomial.",
        "interpretation": "positive hard-core annealed/first-moment entropy bound; no signed cancellation; log_Z/lambda at one graph.",
        "chosen_lambda_for_candidate": lamA,
        "values_at_chosen_lambda": valsA,
        "Z_exact_at_chosen_lambda": {k: str(ZA[k]) for k in KEYS},
        "v6_predicate_failed_checks": gateA["failed_checks"],
        "v6_predicate_passed": gateA["passed"],
        "v6_predicate_n_checks": gateA["n_checks"],
        "parameter_scan": scan,
        "numerical_crossings_in_lambda": crossings,
        "all_lambda_exact_obstructions": [
            "Kbar_m: Z=(1+lambda)^m, phi=m ln(1+lambda)/ln lambda >= m for all lambda>1 (passes).",
            "Monotonicity Cbar7<=C5 fails for every lambda>1: Z(Cbar7,lambda)=1+7lambda+7lambda^2 > 1+5lambda+5lambda^2=Z(C5,lambda), and x->ln x/ln lambda is strictly increasing.",
            "For lambda>1 (limit lambda->infinity) phi_lambda(G) -> alpha(G); thus at d=1 the annealed bound cannot beat alpha(C7)=3, and at lambda=500 it misses theta because finite-lambda terms remain.",
            "C7<theta requires lambda > 463.6771 (numerical crossing), whereas C7_sq<=C7^2 requires lambda < 182.6849 and C5_sq<=C5^2 requires lambda < 66.1585; the constraints are mutually inconsistent (empty feasible window).",
            "At the chosen lambda=500: C7=3.3137617247<theta, C5=2.2592982032>=sqrt5, Cbar7=2.3134403153>theta_comp, but Cbar7>C5 (Gate0 monotonicity), C5_sq/C5^2=1.055566>1 and C7_sq/C7^2=1.013852>1 (Gate1 submultiplicativity).",
        ],
    }

    # --- 3. Candidate B: Tsallis q-logarithm deformation ----------------------
    qB, lamB = 2.0, 100
    valsB = {k: phi_tsallis(polys[k], lamB, qB) for k in KEYS}
    gateB = gate_species2(valsB)
    tsallis_scan = {}
    for q in (0.5, 2.0, 3.0):
        for lam in (10, 100, 1000):
            v = {k: phi_tsallis(polys[k], lam, q) for k in KEYS}
            g = gate_species2(v)
            tsallis_scan[f"q={q},lambda={lam}"] = {
                "C5": v["C5"], "C7": v["C7"], "Cbar7": v["Cbar7"],
                "Kbar_2": v["Kbar_2"], "Kbar_3": v["Kbar_3"], "Kbar_4": v["Kbar_4"],
                "failed_checks": g["failed_checks"],
            }
    out["candidate_B_tsallis_qlog"] = {
        "definition": "phi_{q,lambda}(G) = log_q(Z_G(lambda))/log_q(lambda), log_q(x)=(x^(1-q)-1)/(1-q), q!=1, lambda>1.",
        "chosen_q": qB,
        "chosen_lambda": lamB,
        "values_at_chosen_parameters": valsB,
        "v6_predicate_failed_checks": gateB["failed_checks"],
        "v6_predicate_passed": gateB["passed"],
        "parameter_scan": tsallis_scan,
        "all_parameter_exact_obstruction": (
            "For every q!=1 and every lambda>1, log_q is strictly increasing on (0,infinity) and "
            "Z(Cbar7,lambda)=1+7lambda+7lambda^2 > 1+5lambda+5lambda^2=Z(C5,lambda); hence "
            "phi_{q,lambda}(Cbar7)>phi_{q,lambda}(C5) and Gate0 monotonicity fails for ALL (q,lambda). "
            "For q>1 the bounded log_q gives phi(Kbar_m) < m (e.g. q=2,lambda=100: phi(Kbar_2)=1.010002<2); "
            "for q<1 the entropy-like deformation blows up and fails C7<theta and submultiplicativity."
        ),
    }

    # --- 4. Candidate C: signed / Mobius-truncated edge inclusion-exclusion ---
    rC, lamC = 2, 2
    Zie2 = {}
    valsC = {}
    for key in KEYS:
        n, edges = G[key]
        z = Z_ie_exact(n, edges, lamC, rC)
        Zie2[key] = str(z)
        valsC[key] = math.log(z) / math.log(lamC) if z > 0 else None
    valsC_float = {k: (v if v is not None else float("nan")) for k, v in valsC.items()}
    # all finite for r=2, lam=2
    gateC = gate_species2(valsC_float)
    # r=1 signs at lam=2,1.1,5
    r1 = {}
    for lam in (1.1, 2, 5):
        row = {}
        for key in KEYS:
            n, edges = G[key]
            z = Z_ie_exact(n, edges, lam, 1)
            row[key] = z
        r1[str(lam)] = {
            "Z_ie_r1_exact_or_float": {k: (str(v) if isinstance(v, int) else repr(v)) for k, v in row.items()},
            "negative_or_zero_keys": [k for k, v in row.items() if v <= 0],
        }
    # true Z(C7,2) vs r=2 truncation
    Z_true_C7_2 = eval_Z_int(polys["C7"], 2)
    out["candidate_C_signed_inclusion_exclusion"] = {
        "definition": "Z_G^(r)(lambda) = sum_{A subset E(G), |A|<=r} (-1)^|A| lambda^|V(A)| (1+lambda)^(n-|V(A)|); exact for r=|E| by edge inclusion-exclusion; candidate phi^(r)_lambda(G)=ln Z_G^(r)(lambda)/ln lambda when Z>0.",
        "chosen_r": rC,
        "chosen_lambda": lamC,
        "Z_ie_r2_exact_at_lambda2": Zie2,
        "values_at_chosen_parameters": valsC_float,
        "v6_predicate_failed_checks": gateC["failed_checks"],
        "v6_predicate_passed": gateC["passed"],
        "r1_sign_table": r1,
        "true_Z_C7_at_2": Z_true_C7_2,
        "Z_ie_r2_C7_at_2": int(Zie2["C7"]),
        "obstructions": [
            "r=1 truncation is negative on every graph with >=3 edges (at lambda=2: Z^(1)=3^(n-2)(9-4|E|)<0; includes C4,P6,C9,Pet,C5,C7,Cbar7,C5_sq,C7_sq,C7_x_Cbar7), so ln Z is undefined: no real entropy / no Gibbs probability.",
            "r=2, lambda=2 gives positive values but massively overestimates Z (C7 true Z=127 vs truncated 5967), yielding phi(C7)=12.54279 >> theta and phi(Cbar7)=15.1738 > phi(C5)=8.24317 (Gate0 monotonicity also fails).",
            "Signed inclusion-exclusion is not a monotone/subadditive entropy bound for lambda>1; truncations alternate without giving an upper bound in the required direction.",
        ],
    }

    # --- 5. entropy-route inventory ------------------------------------------
    out["entropy_route_inventory"] = [
        {
            "route": "positive hard-core Gibbs/free energy and annealed entropy",
            "objects": "Z_G(lambda), phi_lambda=ln Z/ln lambda, p(lambda)=lim (1/d)ln Z_d",
            "closed_bucket_or_obstruction": "Bucket 7 (entropic/tree-locality), F19-C1 (no extensive pressure), Round-1 F19-C1 + d-th-root identity",
            "outcome": "KILLED: monotonicity Cbar7<=C5 fails for all lambda>1; C7<theta and C7_sq<=C7^2 demand disjoint lambda windows (463.68 vs 182.68); all-d d-th-root limit is Theta itself.",
        },
        {
            "route": "signed / alternating Shearer entropy and signed clique covers",
            "objects": "weights w_C in R with negative allowed; inclusion-exclusion over cliques/edges",
            "closed_bucket_or_obstruction": "Bucket 1 (nonnegative fractional clique cover; 3.5 collapse), Bucket 7; Stage14 Thm U2 (signed clique LP collapses exactly to alpha), odd-cycle credit fails C5^2 (4.93<5)",
            "outcome": "KILLED: unrestricted signed clique LP equals alpha (unsound on C5^2); alternating weights destroy entropy subadditivity/nonnegative Jensen; our truncated edge IE r=1 is negative Z and r=2 fails Gate3.",
        },
        {
            "route": "Renyi / Sibson / Tsallis / negative-order entropies",
            "objects": "H_alpha, I_alpha, log_q deformation, alpha<0 nonconcave orders",
            "closed_bucket_or_obstruction": "Bucket 9 (Renyi continuum vartheta_alpha>=vartheta), Bucket 7; entropy-scout: all orders of symmetric channel give 5/2,7/2; Stage14/15 Tsallis & Renyi corner kills",
            "outcome": "KILLED: every Renyi/Sibson order locks to fractional clique cover 3.5; q-log deformation fails Gate0 monotonicity for all q,lambda; q>1 fails Kbar_m, q<1 fails C7<theta and submultiplicativity; negative-order loses concavity/monotonicity.",
        },
        {
            "route": "graph entropy / Korner entropy / Marton relative entropy",
            "objects": "H(G,P)=min_{a in STAB(G)} sum P log(1/a), max_P H",
            "closed_bucket_or_obstruction": "Bucket 7 + Bucket 1; founding-lab entropy-scout Fact 1; cycle15 S15.1",
            "outcome": "KILLED: exp(max_P H(G,P))=chi_f(G) (7/3<alpha(C7)=3, not an upper bound; nonmultiplicative), exp(max_P H(Gbar,P))=alpha*(G)=fractional clique cover: C7=7/2=3.5>theta; theta-corner relative entropy reproduces vartheta exactly (C5=sqrt5,C7=vartheta).",
        },
        {
            "route": "signed/complex-valued Gibbs measures and chiral Lee-Yang entropy",
            "objects": "Z_G(z) at complex z, phases, chiral flux, complex fugacity",
            "closed_bucket_or_obstruction": "Bucket 28 (Lee-Yang zeros/chiral flux; Door 7), Bucket 3 (positivity); Round-1 LY-Blindness; cycle29 high-fugacity radius collapse",
            "outcome": "KILLED as low-fugacity upper bound: |Z_G(z)|<=Z_G(|z|) goes the wrong way for upper-bounding M; zeros make ln undefined; only high-fugacity nonperturbative chiral program is open (Door 7) and not a closed-form entropy functional.",
        },
        {
            "route": "Mobius-inverted entropy / Ursell cumulant expansions / free cumulants",
            "objects": "log Z=sum_m (-1)^(m-1) p_m z^m/m, Ursell p_m, Mobius over partition lattice",
            "closed_bucket_or_obstruction": "Bucket 3 (PSD/positivity), Bucket 28 (independence roots); W1-OPALG-03; Round-1 Mayer table",
            "outcome": "KILLED: alternating cumulant series converges only |z|<R_min (0.263,0.0732,0.0212; EK<=7^-d); p1,p2 multiplicative but kappa_4(C5^2)=-25/16<0; truncations not monotone/subadditive; signed IE candidate fails.",
        },
        {
            "route": "belief propagation / loop-corrected / Kikuchi entropies",
            "objects": "Bethe free energy, loop series, survey propagation, 1RSB cavity",
            "closed_bucket_or_obstruction": "Bucket 7 (tree-locality), Bucket 9 (Fourier saddle), Bucket 3 (PSD if convexified); Stage18/28 Bethe (7/3)^d & 1.75^d; PHYSICS anatomy Guerra row",
            "outcome": "KILLED: RS Bethe/Kikuchi lands on (7/3)^d/1.75^d < Theta (not an upper bound); loop series is alternating and only converges in dilute regime; no rigorous all-d free-energy interpolation exists; Door 7 open.",
        },
        {
            "route": "positive Shearer entropy / hypergraph containers",
            "objects": "H(X)<=sum w_j H(X_{S_j}), fractional clique covers",
            "closed_bucket_or_obstruction": "Bucket 1 (nonnegative packing / fractional clique cover), Bucket 7 (Shearer); W1-IT-03 FI-4 defect sign",
            "outcome": "KILLED: Shearer over cliques collapses to fractional clique cover C7=7/2=3.5; positive weights cannot use odd-cycle cancellation; the missing sign D_Sh-S>=0 is exactly the closed FI-4 defect.",
        },
    ]

    out["global_obstructions"] = {
        "supermultiplicativity_of_Z": "For every lambda>0, Z_{G boxtimes H}(lambda) >= Z_G(lambda) Z_H(lambda) (product of independent sets is independent), so any functional built as log Z/ln lambda is superadditive in log; passing Gate1 submultiplicativity requires Z_{G^2} <= Z_G^2, which fails for C7_sq at lambda>182.6849 and C5_sq at lambda>66.1585.",
        "monotonicity_ordering": "At every positive lambda, Z(Cbar7,lambda)=1+7lambda+7lambda^2 > 1+5lambda+5lambda^2=Z(C5,lambda); any log_q Z/log_q lambda functional therefore reverses the required monotone order Cbar7<=C5.",
        "shearer_collapse": "Positive Shearer/Korner/complement entropy equals fractional clique cover = log(7/2)=3.5 on C7, above vartheta(C7)=3.317667; on C5 gives 2.5 (>=sqrt5), so it fails precisely Gate3.",
        "signed_positivity": "Entropy concavity/Jensen and Shearer subadditivity need nonnegative weights/probabilities. Signed/complex weights produce negative or complex Z (our r=1 IE is negative on every graph with >=3 edges; complex zeros make ln undefined); no general upper-bound theorem survives.",
        "direction": "Positive Gibbs annealed bounds converge to alpha at lambda->infinity and their all-d d-th-root limits converge to Theta(C7) itself; therefore they can never certify a strict gap below vartheta without already proving the open theorem.",
    }

    out["verdict"] = {
        "status": "killed (all fresh entropy candidates fail Gate v6; no survivor)",
        "candidates_tested": [
            "T3-P1D-W2-ANNEALED-ENTROPY-500",
            "T3-P1D-W2-TSALLIS-QLOG-Q2-L100",
            "T3-P1D-W2-SIGNED-IE-R2-L2",
        ],
        "candidate_A_failed": gateA["failed_checks"],
        "candidate_B_failed": gateB["failed_checks"],
        "candidate_C_failed": gateC["failed_checks"],
        "empty_feasible_parameter_window_A": "lambda>1: monotonicity Cbar7<=C5 fails everywhere; C7<theta needs lambda>463.677 while C7_sq<=C7^2 needs lambda<182.685 and C5_sq<=C5^2 needs lambda<66.159.",
        "empty_feasible_parameter_window_B": "all q!=1,lambda>1: monotonicity fails by Z(Cbar7)>Z(C5); q>1 also fails Kbar_m anchors; q<1 fails C7<theta.",
        "no_all_d_proof": True,
        "note": "A formal v6 pass would be provisional only; here every tested candidate fails the numeric gate and no all-d entropy theorem is obtained.",
    }
    out["runtime_seconds"] = time.time() - t0
    out["checks"] = {
        "all_polys_exact": out["polynomial_checks"]["all_positive_integer_coeffs"],
        "C5sq_archive_match": out["polynomial_checks"]["C5_sq_matches_archived"],
        "C7sq_Round1_match": out["polynomial_checks"]["C7_sq_matches_Round1"],
        "C7xCbar7_exact": out["polynomial_checks"]["C7_x_Cbar7_alpha7_i7_14"],
        "A_fails_monotonicity_and_submultiplicativity": set(gateA["failed_checks"]) >= {
            "gate0.monotonicity.Cbar7_le_C5",
            "gate1.submultiplicative.C5_sq",
            "gate1.submultiplicative.C7_sq",
        },
        "B_fails": len(gateB["failed_checks"]) > 0,
        "C_fails": len(gateC["failed_checks"]) > 0,
    }
    with open(args.json_out, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
        f.write("\n")
    print("p1d-w2 Round-2 T-3 entropy audit")
    print("theta", THETA, "theta_comp", THETA_COMP)
    for k in KEYS:
        print(k, "n", gdata[k]["n"], "m", gdata[k]["m_edges"], "alpha", gdata[k]["independence_degree_alpha"], "poly", gdata[k]["independence_polynomial_coeffs_ascending"])
    print("A lambda=500 failed:", gateA["failed_checks"])
    print("B q=2 lambda=100 failed:", gateB["failed_checks"])
    print("C r=2 lambda=2 failed:", gateC["failed_checks"])
    print("checks:", out["checks"])
    print("runtime_seconds", round(out["runtime_seconds"], 3))
    print("wrote", args.json_out)


if __name__ == "__main__":
    main()
