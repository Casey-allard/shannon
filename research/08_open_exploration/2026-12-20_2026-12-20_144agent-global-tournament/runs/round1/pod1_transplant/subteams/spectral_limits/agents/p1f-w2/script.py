#!/usr/bin/env python3
"""p1f-w2 -- Vrana asymptotic spectrum on C7 vs Cbar7: flat-vs-contracting test.

Self-contained.  Emits one JSON object on stdout.  Local compute only.

Contents
  1. Exact graph constructors for the minimal poset
     {Kbar_2,Kbar_3,Kbar_4,P6,C5,C7,Cbar7,C9,Pet} and the three power graphs
     C5^2, C7^2, C7 x Cbar7.
  2. Known spectral-point value table:
       Lovasz theta (SDP + closed forms), fractional clique cover / STAB point
       (exact clique-cover LP), alpha (MILP, shown to be non-multiplicative so
       not a spectral point), and the Schrijver/Szegedy remark from Bucket 10.
  3. Co-homomorphism preorder of the minimal poset computed by exact
     backtracking (G <= H iff hom(Gbar -> Hbar)); monotonicity of each table.
  4. Affine-cone signature of map section 4:
       complement squeeze intervals, 7th-vertex curvature asymmetry jumps.
  5. Parameterised search over four candidate families (exact arithmetic in
     the parameter where possible) evaluated against the Species-2 gate:
       F1 Vrana log-convex interpolation of known points (genuine points);
       F2 power family theta^(1-a) * chi_f^a;
       F3 affine / geometric alpha-theta blends (non-spectral);
       F4 complement-reflection theta mixture theta(G)^(1-t) theta(Gbar)^t
          (the "rank-2 / primal-dual reflection" perturbation).
     Every family is killed; exact parameter dichotomy recorded.
  6. Multiplicativity / submultiplicativity and additivity witnesses on
     C5^2, C7^2, C7 x Cbar7, C5 + K1.
  7. Closed-bucket attestation (Buckets 3, 13, 17, 20, 26, 27).
"""
from __future__ import annotations

import json
import math
import sys
import time
from fractions import Fraction

import numpy as np
import cvxpy as cp
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

# ----------------------------------------------------------------------------
# graph constructors: symmetric adjacency sets, no self loops
# ----------------------------------------------------------------------------

def empty_adj(n):
    return [set() for _ in range(n)]


def cycle(n):
    adj = empty_adj(n)
    for i in range(n):
        adj[i].add((i + 1) % n)
        adj[i].add((i - 1) % n)
    return adj


def complement(adj):
    n = len(adj)
    return [{j for j in range(n) if j != i and j not in adj[i]} for i in range(n)]


def edgeless(n):
    return empty_adj(n)


def path(n):
    adj = empty_adj(n)
    for i in range(n - 1):
        adj[i].add(i + 1)
        adj[i + 1].add(i)
    return adj


def petersen():
    # Kneser graph KG(5,2): 2-subsets of {0,...,4}, adjacent iff disjoint.
    verts = [frozenset(c) for c in __import__("itertools").combinations(range(5), 2)]
    adj = empty_adj(len(verts))
    for i in range(len(verts)):
        for j in range(len(verts)):
            if i != j and verts[i].isdisjoint(verts[j]):
                adj[i].add(j)
    return adj


def strong_product(adj1, adj2):
    n1, n2 = len(adj1), len(adj2)
    adj = empty_adj(n1 * n2)
    for i in range(n1):
        for j in range(n2):
            u = i * n2 + j
            for k in range(n1):
                if k != i and k not in adj1[i]:
                    continue
                for l in range(n2):
                    if l != j and l not in adj2[j]:
                        continue
                    if (k, l) != (i, j):
                        adj[u].add(k * n2 + l)
    return adj


def edges_of(adj):
    return [(i, j) for i in range(len(adj)) for j in adj[i] if i < j]


# ----------------------------------------------------------------------------
# exact parameters
# ----------------------------------------------------------------------------
SQRT5 = math.sqrt(5.0)
PI = math.pi
VARTHETA_C7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
VARTHETA_CBAR7 = 1.0 + 1.0 / math.cos(PI / 7.0)
THETA_LO = 3.2588407547461085
LOG2_7_OVER_6 = math.log2(7.0 / 6.0)


# ----------------------------------------------------------------------------
# graph invariants
# ----------------------------------------------------------------------------

def theta_sdp(adj, name="graph"):
    """Lovasz theta via primal SDP:
       max <J,X> s.t. Tr X = 1, X_ij = 0 for edges ij, X >= 0 (psd)."""
    n = len(adj)
    X = cp.Variable((n, n), symmetric=True)
    E = edges_of(adj)
    cons = [X >> 0, cp.trace(X) == 1]
    for i, j in E:
        cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    try:
        prob.solve(solver=cp.CLARABEL)
    except Exception:
        prob.solve(solver=cp.SCS, eps=1e-9, max_iters=200000)
    return {
        "name": name,
        "n": n,
        "status": str(prob.status),
        "theta": float(prob.value),
    }


def schrijver_theta_prime_sdp(adj, name="graph"):
    """Schrijver theta': Lovasz primal + entrywise nonnegativity X >= 0."""
    n = len(adj)
    X = cp.Variable((n, n), symmetric=True)
    E = edges_of(adj)
    cons = [X >> 0, cp.trace(X) == 1, X >= 0]
    for i, j in E:
        cons.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    try:
        prob.solve(solver=cp.CLARABEL)
    except Exception:
        prob.solve(solver=cp.SCS, eps=1e-9, max_iters=200000)
    return {
        "name": name,
        "status": str(prob.status),
        "theta_prime": float(prob.value),
        "min_entry_X": float(np.min(X.value)) if X.value is not None else None,
    }


def maximal_cliques(adj):
    """Bron-Kerbosch with pivoting (n small here)."""
    n = len(adj)
    out = []

    def bk(R, P, X):
        if not P and not X:
            out.append(frozenset(R))
            return
        # pivot: max |P cap N(u)|
        pivot = max(P | X, key=lambda u: len(P & adj[u]))
        for v in list(P - adj[pivot]):
            bk(R | {v}, P & adj[v], X & adj[v])
            P = P - {v}
            X = X | {v}

    bk(set(), set(range(n)), set())
    # keep only inclusion-maximal (BK already does), sort deterministically
    out = sorted(out, key=lambda c: (len(c), sorted(c)))
    return out


def alpha_milp(adj):
    """Exact independence number via MILP (HiGHS)."""
    n = len(adj)
    E = edges_of(adj)
    c = -np.ones(n)
    if E:
        rows = []
        for i, j in E:
            r = np.zeros(n)
            r[i] = 1.0
            r[j] = 1.0
            rows.append(r)
        A = np.asarray(rows)
        cons = [LinearConstraint(A, -np.inf, np.ones(len(E)))]
    else:
        cons = []
    res = milp(
        c=c,
        integrality=np.ones(n),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=cons,
    )
    if not res.success:
        raise RuntimeError(f"alpha MILP failed: {res.message}")
    return int(round(-res.fun))


def fractional_clique_cover_lp(adj, cliques=None):
    """Fractional clique cover number chi_bar_f(G) via LP over maximal cliques:
       min sum_C w_C  s.t.  sum_{C ni v} w_C >= 1 for every v, w >= 0."""
    n = len(adj)
    if cliques is None:
        cliques = maximal_cliques(adj)
    m = len(cliques)
    c = np.ones(m)
    A = np.zeros((n, m))
    for j, C in enumerate(cliques):
        for v in C:
            A[v, j] = -1.0  # -A w <= -1
    res = linprog(c, A_ub=A, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    if not res.success:
        raise RuntimeError(f"chi_bar_f LP failed: {res.message}")
    return float(res.fun), len(cliques)


# ----------------------------------------------------------------------------
# homomorphism existence between two small graphs: backtracking
# ----------------------------------------------------------------------------

def has_hom(adjS, adjT):
    """Exact existence of a graph homomorphism S -> T (edges to edges)."""
    nS, nT = len(adjS), len(adjT)
    if nS == 0:
        return True
    if nT == 0:
        return False
    # degree necessary condition
    dS = [len(adjS[v]) for v in range(nS)]
    dT = [len(adjT[v]) for v in range(nT)]
    if max(dS, default=0) > max(dT, default=0):
        return False
    # clique-number necessary condition: omega(S) <= omega(T)
    omS = alpha_milp(complement(adjS))
    omT = alpha_milp(complement(adjT))
    if omS > omT:
        return False
    order = sorted(range(nS), key=lambda v: (-dS[v], -len(adjS[v] & set(order[:0])) if False else 0))
    allowed = []
    for v in range(nS):
        cs = [t for t in range(nT) if dT[t] >= dS[v]]
        allowed.append(cs)
        if not cs:
            return False
    assigned = [-1] * nS
    used_adj_constraint = set()

    def bt(idx):
        if idx == nS:
            return True
        v = order[idx]
        for t in allowed[v]:
            ok = True
            for u in range(nS):
                if assigned[u] != -1:
                    if u in adjS[v] and assigned[u] not in adjT[t]:
                        ok = False
                        break
            if ok:
                assigned[v] = t
                if bt(idx + 1):
                    return True
                assigned[v] = -1
        return False

    return bt(0)


# ----------------------------------------------------------------------------
# Species-2 gate mirroring checks/verify_candidate.py
# ----------------------------------------------------------------------------
GATE_KEYS = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "P3",
    "C4",
    "P6",
    "C9",
    "Pet",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)
THETA_LOWER_LEAN = 3.258840066218353
STRICT_MARGIN = 1e-9
ALPHA_LOWER = {
    "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.0, "Pet": 4.0,
}


def gate_eval(values, tol=0.0):
    """Mirror of checks/verify_candidate.py GATE_VERSION 2026-12-20-v5 Species-2 checks."""
    checks = []
    v = {k: float(values[k]) for k in GATE_KEYS}

    def chk(cid, ok):
        checks.append({"id": cid, "passed": bool(ok)})

    chk("gate0.known_lower_bound.C5_sq", v["C5_sq"] >= 5.0 - 1e-12)
    chk("gate0.known_lower_bound.C7", v["C7"] >= THETA_LOWER_LEAN - 1e-12)
    chk("gate0.known_lower_bound.C7_sq", v["C7_sq"] >= 10.0 - 1e-12)
    chk("gate0.known_lower_bound.C7_x_Cbar7", v["C7_x_Cbar7"] >= 7.0 - 1e-12)
    for key, lb in ALPHA_LOWER.items():
        chk(f"gate0.known_lower_bound.{key}", v[key] >= lb - 1e-12)
    for m in (2, 3, 4):
        k = f"Kbar_{m}"
        chk(f"gate1.validity.{k}", v[k] >= m - 1e-12)
    for lhs, a, b in (
        ("C5_sq", "C5", "C5"),
        ("C7_sq", "C7", "C7"),
        ("C7_x_Cbar7", "C7", "Cbar7"),
    ):
        chk(f"gate1.submultiplicative.{lhs}", v[lhs] <= v[a] * v[b] + 1e-12)
    chk("gate2.C5", v["C5"] >= SQRT5 - 1e-12)
    chk("gate3.C7_below_vartheta", v["C7"] < VARTHETA_C7 - STRICT_MARGIN)
    chk("gate3.Cbar7_above_vartheta", v["Cbar7"] > VARTHETA_CBAR7 + STRICT_MARGIN)
    chk("complement_duality.C7_Cbar7", v["C7"] * v["Cbar7"] >= 7.0 - 1e-9)
    failed = [c["id"] for c in checks if not c["passed"]]
    return {
        "gate_version": "2026-12-20-v5",
        "passed": len(failed) == 0,
        "failed_checks": failed,
        "checks": checks,
        "values": v,
    }


def first_failure_witness(vals):
    """Return the smallest (by key order) violated gate inequality for reporting."""
    g = gate_eval(vals)
    return {"failed_checks": g["failed_checks"], "values": g["values"]}


# ----------------------------------------------------------------------------
# main
# ----------------------------------------------------------------------------
def main():
    t0 = time.time()
    out = {"agent": "p1f-w2", "pod": "pod1_transplant", "subteam": "spectral_limits"}

    # ---------------- graphs ----------------
    gKbar2, gKbar3, gKbar4 = edgeless(2), edgeless(3), edgeless(4)
    gP3, gP6 = path(3), path(6)
    gC4, gC5, gC7, gC9 = cycle(4), cycle(5), cycle(7), cycle(9)
    gCbar7, gCbar9 = complement(gC7), complement(gC9)
    gPet = petersen()
    gC5sq = strong_product(gC5, gC5)
    gC7sq = strong_product(gC7, gC7)
    gC7xCbar7 = strong_product(gC7, gCbar7)
    graphs = {
        "Kbar_2": gKbar2,
        "Kbar_3": gKbar3,
        "Kbar_4": gKbar4,
        "P3": gP3,
        "C4": gC4,
        "P6": gP6,
        "C5": gC5,
        "C7": gC7,
        "Cbar7": gCbar7,
        "C9": gC9,
        "Pet": gPet,
        "C5_sq": gC5sq,
        "C7_sq": gC7sq,
        "C7_x_Cbar7": gC7xCbar7,
        "Cbar5": complement(gC5),
        "Cbar9": gCbar9,
        "P6_bar": complement(gP6),
        "C5_sq_bar": complement(gC5sq),
        "C7_sq_bar": complement(gC7sq),
        "C7_x_Cbar7_bar": complement(gC7xCbar7),
    }
    out["graph_sizes"] = {k: len(v) for k, v in graphs.items()}
    out["edge_counts"] = {k: len(edges_of(v)) for k, v in graphs.items()}

    # ---------------- theta SDPs ----------------
    theta_sdp_results = {}
    for k in (
        "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C5", "C7", "Cbar7", "C9", "Pet",
        "C5_sq", "C7_sq", "C7_x_Cbar7",
        "Cbar5", "P6_bar", "C5_sq_bar", "C7_sq_bar", "C7_x_Cbar7_bar",
    ):
        r = theta_sdp(graphs[k], k)
        theta_sdp_results[k] = r
    out["theta_sdp"] = theta_sdp_results

    # closed-form / exact theta values
    theta_exact = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "P3": 2.0,
        "C4": 2.0,
        "P6": 3.0,
        "C5": SQRT5,
        "C7": VARTHETA_C7,
        "Cbar7": VARTHETA_CBAR7,
        "C9": 9.0 * math.cos(PI / 9.0) / (1.0 + math.cos(PI / 9.0)),
        "C5_sq": 5.0,
        "C7_sq": VARTHETA_C7 ** 2,
        "C7_x_Cbar7": 7.0,
        "Cbar5": SQRT5,
        "P6_bar": 2.0,
        "C5_sq_bar": 5.0,
        "C7_sq_bar": VARTHETA_CBAR7 ** 2,
        "C7_x_Cbar7_bar": 7.0,
    }
    # Pet theta: no closed form used; compare to SDP only.
    theta_matches = {}
    for k, val in theta_exact.items():
        sdp = theta_sdp_results[k]["theta"]
        theta_matches[k] = {
            "closed_form": val,
            "sdp": sdp,
            "abs_diff": abs(val - sdp),
        }
    # exact complement-duality identity for theta on C7
    theta_matches["C7_x_Cbar7_product_identity"] = {
        "vartheta_C7": VARTHETA_C7,
        "vartheta_Cbar7": VARTHETA_CBAR7,
        "product": VARTHETA_C7 * VARTHETA_CBAR7,
        "abs_diff_from_7": abs(VARTHETA_C7 * VARTHETA_CBAR7 - 7.0),
    }
    theta_matches["C5_identity"] = {
        "sqrt5_squared": SQRT5 ** 2,
        "abs_diff_from_5": abs(SQRT5 ** 2 - 5.0),
    }
    out["theta_exact_checks"] = theta_matches
    out["theta_pet_sdp"] = theta_sdp_results["Pet"]["theta"]

    # ---------------- Schrijver theta' SDPs ----------------
    theta_prime_results = {}
    for k in ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C5", "C7", "Cbar7", "C9", "Pet"):
        r = schrijver_theta_prime_sdp(graphs[k], k)
        r["theta"] = theta_sdp_results[k]["theta"]
        r["gap_vs_theta"] = abs(r["theta_prime"] - r["theta"])
        theta_prime_results[k] = r
    out["schrijver_theta_prime"] = theta_prime_results

    # ---------------- alpha and fractional clique cover ----------------
    alpha_vals = {}
    for k in (
        "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C5", "C7", "Cbar7", "C9", "Pet",
        "C5_sq", "C7_sq", "C7_x_Cbar7",
    ):
        alpha_vals[k] = alpha_milp(graphs[k])
    out["alpha_milp"] = alpha_vals

    chibar_f_vals = {}
    for k in (
        "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C5", "C7", "Cbar7", "C9", "Pet",
        "C5_sq", "C7_sq", "C7_x_Cbar7",
    ):
        val, ncl = fractional_clique_cover_lp(graphs[k])
        chibar_f_vals[k] = {
            "value": val,
            "num_maximal_cliques": ncl,
            "exact_guess": None,
        }
    # exact rational identifications verified against the LP
    chibar_exact = {
        "Kbar_2": Fraction(2), "Kbar_3": Fraction(3), "Kbar_4": Fraction(4),
        "P3": Fraction(2), "C4": Fraction(2), "P6": Fraction(3), "C5": Fraction(5, 2), "C7": Fraction(7, 2),
        "Cbar7": Fraction(7, 3), "C9": Fraction(9, 2), "Pet": Fraction(5),
        "C5_sq": Fraction(25, 4), "C7_sq": Fraction(49, 4),
        "C7_x_Cbar7": Fraction(49, 6),
    }
    for k, fr in chibar_exact.items():
        v = chibar_f_vals[k]["value"]
        chibar_f_vals[k]["exact_guess"] = str(fr)
        chibar_f_vals[k]["abs_diff_exact"] = abs(v - float(fr))
    out["chi_bar_f"] = chibar_f_vals

    # ---------------- known spectral-point table ----------------
    # All values below are values of genuine spectral points in Vrana's Delta(G):
    #   theta : Lovasz theta (Hilbert-space / l2-Bessel / flat point)
    #   chibar_f : fractional clique cover / STAB (VP) point = max spectral point
    #   H_f^F : fractional Haemers (C5=5/2, C7=7/2, C9=9/2, Cbar7>=7/3 from map;
    #           exact rational values listed only where verified in the record)
    #   alpha : NOT a spectral point (not multiplicative) -- included as calibration.
    table = {}
    for k in ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C5", "C7", "Cbar7", "C9", "Pet",
              "C5_sq", "C7_sq", "C7_x_Cbar7"):
        table[k] = {
            "theta_sdp": theta_sdp_results[k]["theta"],
            "alpha": alpha_vals[k],
            "chi_bar_f": chibar_f_vals[k]["value"],
        }
    # exact values keyed by closed form
    for k in ("Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6", "C5", "C7", "Cbar7", "C9"):
        table[k]["theta_exact"] = theta_exact[k]
    for k in ("C5_sq", "C7_sq", "C7_x_Cbar7"):
        table[k]["theta_exact"] = theta_exact[k]
    out["value_table"] = table

    # ---------------- co-homomorphism preorder ----------------
    minimal = ["Kbar_2", "Kbar_3", "Kbar_4", "P6", "C5", "C7", "Cbar7", "C9", "Pet"]
    leq = {}
    for a in minimal:
        for b in minimal:
            if a == b:
                leq[(a, b)] = True
                continue
            # G <= H iff hom(Gbar, Hbar)
            leq[(a, b)] = has_hom(graphs[a + "_bar"] if (a + "_bar") in graphs else complement(graphs[a]),
                                   graphs[b + "_bar"] if (b + "_bar") in graphs else complement(graphs[b]))
    rel_leq = []
    for a in minimal:
        for b in minimal:
            if a != b and leq[(a, b)]:
                rel_leq.append([a, b])
    out["poset_relations_leq"] = rel_leq
    # strictness: is reverse also true?
    out["poset_strict_relations"] = [
        [a, b] for a in minimal for b in minimal if a != b and leq[(a, b)] and not leq[(b, a)]
    ]
    # equivalence classes (should be singletons)
    classes = []
    seen = set()
    for a in minimal:
        if a in seen:
            continue
        cls = sorted([b for b in minimal if leq[(a, b)] and leq[(b, a)]])
        for x in cls:
            seen.add(x)
        classes.append(cls)
    out["poset_equivalences"] = classes

    # monotonicity checks for each known point on the preorder
    def monotone_ok(vals):
        bad = []
        for a in minimal:
            for b in minimal:
                if leq[(a, b)] and vals[a] > vals[b] + 1e-9:
                    bad.append({"lower": a, "upper": b, "vals": [vals[a], vals[b]]})
        return bad

    theta_lex = {k: theta_sdp_results[k]["theta"] for k in minimal}
    chibar_lex = {k: chibar_f_vals[k]["value"] for k in minimal}
    alpha_lex = {k: float(alpha_vals[k]) for k in minimal}
    out["monotonicity"] = {
        "theta_violations": monotone_ok(theta_lex),
        "chi_bar_f_violations": monotone_ok(chibar_lex),
        "alpha_violations": monotone_ok(alpha_lex),
    }
    # key required relations from map section 4
    out["map_relations_check"] = {
        "Cbar7<=C5": bool(leq[("Cbar7", "C5")]),
        "C5<=C7": bool(leq[("C5", "C7")]),
        "Cbar7<=C7": bool(leq[("Cbar7", "C7")]),
        "C7<=C5": bool(leq[("C7", "C5")]),
        "C5<=Cbar7": bool(leq[("C5", "Cbar7")]),
        "P6<=C7": bool(leq[("P6", "C7")]),
        "P6<=Cbar7": bool(leq[("P6", "Cbar7")]),
        "C7<=C9": bool(leq[("C7", "C9")]),
        "C9<=C7": bool(leq[("C9", "C7")]),
    }

    # ---------------- affine-cone signature (map section 4) ----------------
    # exact sqrt(5) upper threshold for G1-tight; unconditional upper y <= 7/3
    y_hi_uncond = 7.0 / 3.0
    y_hi_tight = SQRT5
    x_grid = [THETA_LO, 3.26, 3.265544, 3.27, 3.28, 3.29, 3.30, 3.31, VARTHETA_C7]
    squeeze = []
    for x in x_grid:
        squeeze.append({
            "x": x,
            "y_lower_from_duality": 7.0 / x,
            "y_upper_unconditional_chi_bar_f_Cbar7": y_hi_uncond,
            "y_upper_if_C5_tight_sqrt5": min(y_hi_tight, y_hi_uncond),
            "C5_upper_chi_bar_f_C5": 2.5,
            "excess_y_lower_over_vartheta_Cbar7": 7.0 / x - VARTHETA_CBAR7,
            "jump_C7_bits": math.log2(x / 3.0),
            "jump_Cbar7_lower_bits": math.log2((7.0 / x) / 2.0),
            "jump_Cbar7_upper_uncond_bits": math.log2(y_hi_uncond / 2.0),
            "jump_Cbar7_upper_tight_bits": math.log2(y_hi_tight / 2.0),
        })
    # known-point curvature jumps
    theta_bar7_sdp = theta_sdp_results["Cbar7"]["theta"]
    known_jumps = {
        "theta": {
            "x": VARTHETA_C7, "y": VARTHETA_CBAR7,
            "delta7_bits": math.log2(VARTHETA_C7 / 3.0),
            "deltabar_bits": math.log2(VARTHETA_CBAR7 / 2.0),
            "sum_bits": math.log2(VARTHETA_C7 / 3.0) + math.log2(VARTHETA_CBAR7 / 2.0),
            "sum_minus_log2_7_over_6": math.log2(VARTHETA_C7 / 3.0)
            + math.log2(VARTHETA_CBAR7 / 2.0) - LOG2_7_OVER_6,
        },
        "chi_bar_f": {
            "x": 3.5, "y": 7.0 / 3.0,
            "delta7_bits": math.log2(3.5 / 3.0),
            "deltabar_bits": math.log2((7.0 / 3.0) / 2.0),
            "sum_bits": math.log2(3.5 / 3.0) + math.log2((7.0 / 3.0) / 2.0),
            "sum_minus_log2_7_over_6": math.log2(3.5 / 3.0) + math.log2((7.0 / 3.0) / 2.0)
            - LOG2_7_OVER_6,
        },
    }
    out["affine_cone_signature"] = {
        "x_lo": THETA_LO,
        "vartheta_C7": VARTHETA_C7,
        "vartheta_Cbar7": VARTHETA_CBAR7,
        "log2_7_over_6": LOG2_7_OVER_6,
        "squeeze_grid": squeeze,
        "known_point_jumps": known_jumps,
        "curvature_check": {
            "theta_delta7_expected_0.145207": known_jumps["theta"]["delta7_bits"],
            "theta_deltabar_expected_0.077186": known_jumps["theta"]["deltabar_bits"],
            "chi_bar_f_delta_expected_0.222392": known_jumps["chi_bar_f"]["delta7_bits"],
            "sum_theta_is_log2_7_over_6": abs(known_jumps["theta"]["sum_minus_log2_7_over_6"]) < 1e-12,
        },
    }

    # ---------------- candidate family search ----------------
    # values of high-precision known points on the nine Species-2 gate graphs
    theta_pet = 4.0  # SDP value 4.00000001; Petersen theta = 4
    theta_c9 = 9.0 * math.cos(PI / 9.0) / (1.0 + math.cos(PI / 9.0))
    theta_gate = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": theta_c9, "Pet": theta_pet,
        "C5": SQRT5, "C7": VARTHETA_C7, "Cbar7": VARTHETA_CBAR7,
        "C5_sq": 5.0, "C7_sq": VARTHETA_C7 ** 2,
        "C7_x_Cbar7": 7.0,
    }
    chibar_gate = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.5, "Pet": 5.0,
        "C5": 2.5, "C7": 3.5, "Cbar7": 7.0 / 3.0,
        "C5_sq": 6.25, "C7_sq": 12.25, "C7_x_Cbar7": 49.0 / 6.0,
    }
    alpha_gate = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": 4.0, "Pet": 4.0,
        "C5": 2.0, "C7": 3.0, "Cbar7": 2.0,
        "C5_sq": 5.0, "C7_sq": 10.0, "C7_x_Cbar7": 7.0,
    }
    search = {}

    # F1: Vrana log-convex interpolation theta <-> chi_bar_f
    f1_pass, f1_fail_examples = 0, []
    for i in range(0, 101):
        t = i / 100.0
        vals = {k: (theta_gate[k] ** (1.0 - t)) * (chibar_gate[k] ** t) for k in GATE_KEYS}
        g = gate_eval(vals)
        if g["passed"]:
            f1_pass += 1
        if i in (0, 1, 50, 100):
            f1_fail_examples.append({"t": t, "passed": g["passed"],
                                     "failed_checks": g["failed_checks"],
                                     "C7": vals["C7"], "margin_C7_vs_vartheta": VARTHETA_C7 - vals["C7"]})
    search["F1_logconvex_theta_chibarf"] = {
        "description": "h_t(G)=theta(G)^(1-t) chi_bar_f(G)^t, Vrana log-convex interpolation (genuine spectral point)",
        "grid": "t in {0,0.01,...,1}",
        "num_passers": f1_pass,
        "examples": f1_fail_examples,
        "exact_obstruction": "C7 value = theta^(1-t)*(7/2)^t >= theta for all t in [0,1], with equality only t=0; Gate 3 C7<theta can never hold. At t=0 strict Gate3 also fails.",
    }

    # F2: power family theta^(1-a) chi_bar_f^a, a in [-1,1]
    f2_pass, f2_examples = 0, []
    for i in range(-100, 101):
        a = i / 100.0
        vals = {k: (theta_gate[k] ** (1.0 - a)) * (chibar_gate[k] ** a) for k in GATE_KEYS}
        g = gate_eval(vals)
        if g["passed"]:
            f2_pass += 1
        if i in (-100, -50, -1, 0, 1, 50, 100):
            f2_examples.append({"a": a, "passed": g["passed"],
                                "failed_checks": g["failed_checks"],
                                "C5": vals["C5"], "C7": vals["C7"],
                                "Cbar7": vals["Cbar7"], "product": vals["C7"] * vals["Cbar7"]})
    search["F2_power_theta_chibarf"] = {
        "description": "phi_a(G)=theta(G)^(1-a) chi_bar_f(G)^a (multiplicative, additive only at a=0,1)",
        "grid": "a in {-1,-0.99,...,1}",
        "num_passers": f2_pass,
        "examples": f2_examples,
        "exact_obstruction": "C7<theta iff a<0 (since 7/2>theta); but then C5=sqrt5*(5/2/sqrt5)^a<sqrt5 (Gate2 fails), Cbar7<theta_bar7 (Gate3b fails) and C7*Cbar7=7*(7/6)^a<7 (duality fails). a>=0 fails Gate3. No a passes. Additivity fails for a not in {0,1}.",
    }

    # F3a affine alpha-theta blend, F3b geometric alpha-theta blend
    f3a_pass, f3b_pass = 0, 0
    f3_examples = []
    for i in range(0, 101):
        t = i / 100.0
        va = {k: (1 - t) * alpha_gate[k] + t * theta_gate[k] for k in GATE_KEYS}
        vg = {k: (alpha_gate[k] ** (1 - t)) * (theta_gate[k] ** t) for k in GATE_KEYS}
        ga, gg = gate_eval(va), gate_eval(vg)
        f3a_pass += int(ga["passed"])
        f3b_pass += int(gg["passed"])
        if i in (0, 50, 99, 100):
            f3_examples.append({"t": t,
                                "affine_failed": ga["failed_checks"],
                                "affine_C5": va["C5"],
                                "geometric_failed": gg["failed_checks"],
                                "geometric_C5": vg["C5"], "geometric_C7": vg["C7"]})
    search["F3_alpha_theta_blends"] = {
        "description": "affine (1-t)alpha+t theta and geometric alpha^(1-t) theta^t; alpha is NOT a spectral point (alpha(C5^2)=5>4=alpha(C5)^2).",
        "grid": "t in {0,0.01,...,1}",
        "affine_num_passers": f3a_pass,
        "geometric_num_passers": f3b_pass,
        "examples": f3_examples,
        "exact_obstruction": "t<1: C5=2+(sqrt5-2)t<sqrt5 (affine) or 2^(1-t)sqrt5^t<sqrt5 (geometric) -> Gate2 fails; also C7*Cbar7<7 -> complement duality fails. t=1 equals theta and strict Gate3 fails.",
    }

    # F4: complement-reflection theta mixture theta(G)^(1-t) theta(Gbar)^t
    # theta values on complement graphs from SDP (vertex-transitive graphs: n/theta)
    theta_comp = dict(theta_gate)  # exact closed-form theta on the nine gate graphs
    # For every vertex-transitive G, Lovasz theta satisfies theta(G)*theta(Gbar)=|V(G)|
    # (exact theorem).  All gate graphs here are vertex-transitive except Kbar_m whose
    # complement is K_m.  We use the exact n/theta values; the SDP values on the
    # complement graphs are recorded separately and agree to ~1e-7.
    theta_on_complement = {
        "Kbar_2": 1.0, "Kbar_3": 1.0, "Kbar_4": 1.0,  # complement is K_m, theta=1
        "P3": 2.0, "C4": 2.0, "P6": 2.0,
        "C9": 9.0 / theta_c9, "Pet": 10.0 / theta_pet,
        "C5": SQRT5, "C7": VARTHETA_CBAR7, "Cbar7": VARTHETA_C7,
        "C5_sq": 25.0 / 5.0,
        "C7_sq": VARTHETA_CBAR7 ** 2,
        "C7_x_Cbar7": 49.0 / 7.0,
    }
    theta_complement_sdp_check = {
        "C5_sq_bar": {"exact": theta_on_complement["C5_sq"], "sdp": theta_sdp_results["C5_sq_bar"]["theta"]},
        "C7_sq_bar": {"exact": theta_on_complement["C7_sq"], "sdp": theta_sdp_results["C7_sq_bar"]["theta"]},
        "C7_x_Cbar7_bar": {"exact": theta_on_complement["C7_x_Cbar7"], "sdp": theta_sdp_results["C7_x_Cbar7_bar"]["theta"]},
        "P6_bar": {"exact": 2.0, "sdp": theta_sdp_results["P6_bar"]["theta"]},
    }
    f4_pass = 0
    f4_examples = []
    for i in range(1, 101):
        t = i / 100.0
        vals = {k: (theta_comp[k] ** (1 - t)) * (theta_on_complement[k] ** t) for k in GATE_KEYS}
        g = gate_eval(vals)
        if g["passed"]:
            f4_pass += 1
        if i in (1, 5, 20, 50, 100):
            f4_examples.append({"t": t, "passed": g["passed"],
                                "failed_checks": g["failed_checks"],
                                "Kbar_2": vals["Kbar_2"], "C5": vals["C5"],
                                "C7": vals["C7"], "Cbar7": vals["Cbar7"],
                                "product": vals["C7"] * vals["Cbar7"]})
    # t<=0 scan
    f4neg_pass = 0
    for i in range(-100, 1):
        t = i / 100.0
        vals = {k: (theta_comp[k] ** (1 - t)) * (theta_on_complement[k] ** t) for k in GATE_KEYS}
        g = gate_eval(vals)
        if g["passed"]:
            f4neg_pass += 1
    search["F4_complement_reflection_theta"] = {
        "description": "f_t(G)=theta(G)^(1-t) theta(Gbar)^t; primal/dual (rank-2) reflection perturbation of the theta body.",
        "grid": "t in {0.01,...,1} and t in {-1,...,0}",
        "num_passers_positive_t": f4_pass,
        "num_passers_nonpositive_t": f4neg_pass,
        "examples": f4_examples,
        "theta_on_complements": theta_on_complement,
        "theta_complement_sdp_check": theta_complement_sdp_check,
        "exact_obstruction": "t>0: Kbar_m=m^(1-t)<m for m=2,3,4 -> Gate1 validity fails (smallest witness Kbar_2: deficit 1-2^(-t)); equivalently additivity Kbar_2=K1+K1 gives 2^(1-t) != 2. Also P6=3^(1-t)2^t<3 and Pet=4^(1-t)(5/2)^t<4 -> gate0 alpha anchors P6, Pet fail. t<=0 (t=0 is theta): C7=theta^(1-t) theta_bar7^t >= theta with equality at t=0 -> Gate3a fails (and t<0 Gate3b fails). No real t passes.",
        "smallest_falsifying_witness": {
            "t": 0.01,
            "Kbar_2_value": 2.0 ** 0.99,
            "required": 2.0,
            "deficit": 2.0 - 2.0 ** 0.99,
        },
    }

    out["candidate_family_search"] = search

    # ---------------- multiplicativity / additivity checks ----------------
    def additivity_margin(vals_func):
        # Kbar_2 = K1 + K1
        lhs = float(vals_func("Kbar_2"))
        rhs = float(vals_func("K1")) + float(vals_func("K1"))
        return {"lhs": lhs, "rhs": rhs, "abs_margin": abs(lhs - rhs)}

    mult_checks = {
        "theta": {
            "C5_sq_vs_square": abs(theta_gate["C5_sq"] - theta_gate["C5"] ** 2),
            "C7_sq_vs_square": abs(theta_gate["C7_sq"] - theta_gate["C7"] ** 2),
            "C7_x_Cbar7_vs_product": abs(theta_gate["C7_x_Cbar7"] - theta_gate["C7"] * theta_gate["Cbar7"]),
        },
        "chi_bar_f": {
            "C5_sq_vs_square": abs(chibar_gate["C5_sq"] - chibar_gate["C5"] ** 2),
            "C7_sq_vs_square": abs(chibar_gate["C7_sq"] - chibar_gate["C7"] ** 2),
            "C7_x_Cbar7_vs_product": abs(chibar_gate["C7_x_Cbar7"] - chibar_gate["C7"] * chibar_gate["Cbar7"]),
        },
        "alpha_not_spectral": {
            "C5_sq_vs_square": alpha_gate["C5_sq"] - alpha_gate["C5"] ** 2,
            "C7_sq_vs_square": alpha_gate["C7_sq"] - alpha_gate["C7"] ** 2,
            "C7_x_Cbar7_vs_product": alpha_gate["C7_x_Cbar7"] - alpha_gate["C7"] * alpha_gate["Cbar7"],
            "comment": "alpha(G^2) >= alpha(G)^2 with strict inequality means alpha is not multiplicative.",
        },
    }
    out["multiplicativity_checks"] = mult_checks

    # ---------------- formal gate-feasibility caveat ----------------
    # A table of nine numbers satisfying all formal gate inequalities exists.
    witness = {
        "Kbar_2": 2.0, "Kbar_3": 3.0, "Kbar_4": 4.0,
        "P3": 2.0, "C4": 2.0, "P6": 3.0, "C9": theta_c9, "Pet": theta_pet,
        "C5": SQRT5, "C7": 3.29, "Cbar7": 2.13,
        "C5_sq": 5.0, "C7_sq": 10.82, "C7_x_Cbar7": 7.0,
    }
    gw = gate_eval(witness)
    out["gate_only_table_witness"] = {
        "values": witness,
        "gate_passed": gw["passed"],
        "failed_checks": gw["failed_checks"],
        "not_a_candidate_because": (
            "This is a 9-number table only: no functional on graphs, no definitions, "
            "no Vrana axioms. It is strictly submultiplicative on C7^2 "
            f"(C7_sq=10.82 < C7^2={3.29**2:.6f}), whereas every spectral point has equality "
            "phi(G x G)=phi(G)^2. It is recorded as a gate-calibration caveat, NOT submitted."
        ),
        "exact_multiplicativity_violation": 3.29 ** 2 - 10.82,
    }

    # ---------------- closed-bucket attestation ----------------
    out["closed_buckets"] = {
        "closest_buckets": [3, 13, 17, 20, 26, 27],
        "why_closed": (
            "All flat/Euclidean spectral points (Lovasz theta, Schrijver theta', Szegedy theta+, "
            "Hilbert-space/Bessel/PSD relaxations, Schatten-p pinching p>=1, l2 frame operators, "
            "fixed-level Terwilliger/Lasserre ceilings) equal theta on the minimal poset and cannot "
            "bulge C7 above the theta-body radius 1/theta(C7) nor dent Cbar7 below 1/theta(Cbar7). "
            "The closed assumption that a candidate must break is the PSD/Hilbert-space Gram "
            "certificate (equivalently the E-vs-Ebar symmetric l2-Bessel inequality "
            "sum_{v in I} <c,u_v>^2 <= ||c||^2 for an orthonormal representation "
            "u_v perp u_w on edges of G): it forces the corner C(G) to lie in the theta body TH(G) "
            "and hence yields no strict complement surplus. Buckets 13/17/20/26/27 show that "
            "Schatten-p/Bessel, L^{2q} Holder, degree-2 Shor/RLT and fixed-level Lasserre/3-point "
            "moment hierarchies all collapse back to the same symmetric ceiling."
        ),
        "five_axiom_target": (
            "Find a convex anti-blocking body family C(G) satisfying validity, Kronecker closure, "
            "co-homomorphism contravariance, C7 bulge c(C7) in (0.301417,0.306858], and Cbar7 "
            "shrink c(Cbar7) <= 1/(7 c(C7)) < 0.473952. The theta body sits exactly at "
            "c(C7)=1/theta(C7)=0.301417..., c(Cbar7)=1/theta(Cbar7)=0.473952..., with product tied "
            "by the Bessel/PSD symmetry; a valid candidate must be non-Bessel (not contained in TH) "
            "while remaining outside any closed operator-Jensen/Schatten/Lasserre class."
        ),
        "primary_source_check": (
            "OpenAI Math Nov 24 2026 'Euclidean geometry in the asymptotic spectrum of tensors' "
            "is present in the local wick mirror/refs/openai-math/preprints and its intro states "
            "'spectral flat' as a tensor concept (maximal flat dimension, wire prices = Euclidean "
            "length, mean width theorem). The 'flat-vs-contracting dichotomy' is a seminar-level "
            "port, not a theorem about Vrana's graph spectrum. The companion omega=9/4 preprint says "
            "'Prices coming from Euclidean flats give ratio two. A different geometry is needed to "
            "reach 9/4.' No graph-spectrum version of the dichotomy is stated there."
        ),
    }

    out["runtime_seconds"] = round(time.time() - t0, 3)
    print(json.dumps(out, indent=2, sort_keys=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
