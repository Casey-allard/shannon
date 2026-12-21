#!/usr/bin/env python3
"""p2-w14 (refutation audit): clean-room, exact-arithmetic re-implementation
of the gate-v7 co-homomorphism (monotonicity) checks.

No candidate evaluator and no shared verifier code is imported.  The two
Round-1 candidate definitions are re-implemented from their manifests:

  * P2-W22-MS-QUAD-47:  phi(G) = 1 / q(G),
        q(G) = min_{x in Delta} x^T (I + (4/7) A_G) x,
    evaluated EXACTLY in Q via KKT support enumeration.

  * P2-W04-CLOSEDWALK-FCC:  N=I+A, c_j(v)= (N^j)_{vv}, w_v = c4(v)^3 c5(v)^(-2.23),
        C(G)=D_w QSTAB(G)^circ cap STAB(G)^circ,
        phi(G)=1/max_{b in C(G)} min_v b_v.
    Closed-walk counts are exact integers.  w_v = c4^3 / c5^(223/100) is
    enclosed in exact rational intervals via integer 100th-root bisection
    (L_D^100 <= c5^223 <= U_D^100 checked with big integers).
    For regular vertex-transitive graphs (C4,C5,C7,Cbar7) phi = chi_bar_f/w is
    used (with an exact rational check that the STAB^circ constraints are
    non-binding).  For P3 and P6 the corner LP is re-implemented from its
    definition and certified by exact rational dual LP certificates using the
    w_v intervals.

All six gate-v7 co-homomorphism (monotonicity) checks are then evaluated in
exact Fraction arithmetic with tolerance 1e-12 (as in v7):
    Cbar7 <= C5, C5 <= C7, P3 <= Kbar_2, C4 <= Kbar_2, P6 <= Kbar_3, P6 <= C7.
The homomorphisms complement(lower) -> complement(upper) certifying the
corresponding co-homomorphisms are also checked edge-by-edge.
"""
from __future__ import annotations

import itertools
import json
import time
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT = Path(__file__).resolve().parent / "output.json"
TOL = F(1, 10 ** 12)  # gate v7 uses +1e-12 slack
B_ROOT = 80           # 2^-80 ~ 8e-25 relative resolution for algebraic weights


# ===========================================================================
# Graph builders (clean-room)
# ===========================================================================
def empty(n):
    return [[False] * n for _ in range(n)]


def path(n):
    A = [[False] * n for _ in range(n)]
    for i in range(n - 1):
        A[i][i + 1] = True
        A[i + 1][i] = True
    return A


def cycle(n):
    A = [[False] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = True
        A[i][(i - 1) % n] = True
    return A


def complement(A):
    n = len(A)
    return [[False if i == j else (not A[i][j]) for j in range(n)] for i in range(n)]


GRAPH = {
    "Kbar_2": empty(2),
    "Kbar_3": empty(3),
    "Kbar_4": empty(4),
    "P3": path(3),
    "C4": cycle(4),
    "P6": path(6),
    "C5": cycle(5),
    "C7": cycle(7),
    "Cbar7": complement(cycle(7)),
}


# ===========================================================================
# 1. Co-homomorphism maps: hom from complement(lower) to complement(upper)
# ===========================================================================
# For G <= H in the co-homomorphism order there is a graph homomorphism
# bar(G) -> bar(H): every edge of bar(G) maps to an edge of bar(H).
COHOM_RELATIONS = [
    ("Cbar7_le_C5", "Cbar7", "C5", [0, 2, 0, 2, 4, 1, 3]),  # bar(Cbar7)=C7 -> bar(C5)
    ("C5_le_C7", "C5", "C7", [0, 0, 2, 2, 4]),              # bar(C5) -> bar(C7)
    ("P3_le_Kbar_2", "P3", "Kbar_2", [0, 0, 1]),            # bar(P3)->K2: 0->0,1->0,2->1
    ("C4_le_Kbar_2", "C4", "Kbar_2", [0, 0, 1, 1]),         # bar(C4)=2K2->K2
    ("P6_le_Kbar_3", "P6", "Kbar_3", [0, 0, 1, 1, 2, 2]),   # colour classes {0,1},{2,3},{4,5}
    ("P6_le_C7", "P6", "C7", [0, 0, 2, 2, 4, 4]),           # bar(P6) -> bar(C7)
]


def verify_hom(lower, upper, f):
    """Return edge-by-edge verification that f: bar(lower) -> bar(upper) is a hom."""
    L = GRAPH[lower]
    U = GRAPH[upper]
    Lb = complement(L)
    Ub = complement(U)
    nL = len(L)
    if len(f) != nL or any(not (0 <= x < len(U)) for x in f):
        return {"ok": False, "reason": "bad map range"}
    total = 0
    mapped_ok = 0
    for i in range(nL):
        for j in range(i + 1, nL):
            if Lb[i][j]:
                total += 1
                if Ub[f[i]][f[j]]:
                    mapped_ok += 1
    return {"ok": mapped_ok == total, "edges_bar_lower": total,
            "edges_mapped_to_bar_upper": mapped_ok, "map": list(f)}


# ===========================================================================
# 2. P2-W22-MS-QUAD-47 exact rational evaluation
# ===========================================================================
def solve_fraction(M, rhs):
    """Exact Gaussian elimination; returns solution or None if singular."""
    n = len(M)
    aug = [[F(M[i][j]) for j in range(n)] + [F(rhs[i])] for i in range(n)]
    for c in range(n):
        piv = None
        for r in range(c, n):
            if aug[r][c] != 0:
                piv = r
                break
        if piv is None:
            return None
        aug[c], aug[piv] = aug[piv], aug[c]
        pv = aug[c][c]
        aug[c] = [v / pv for v in aug[c]]
        for r in range(n):
            if r != c and aug[r][c] != 0:
                fac = aug[r][c]
                aug[r] = [a - fac * b for a, b in zip(aug[r], aug[c])]
    return [aug[i][n] for i in range(n)]


def msquad_q_exact(A):
    """q(G)=min_{x in Delta} x^T(I+(4/7)A)x by exact KKT support enumeration."""
    n = len(A)
    t = F(4, 7)
    M = [[F(1) if i == j else (t if A[i][j] else F(0)) for j in range(n)] for i in range(n)]
    best = None
    best_support = None
    best_x = None
    singular_supports = 0
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            S = list(S)
            MS = [[M[i][j] for j in S] for i in S]
            sol = solve_fraction(MS, [F(1)] * r)
            if sol is None:
                singular_supports += 1
                continue
            den = sum(sol)
            if den <= 0:
                continue
            x = [v / den for v in sol]
            if any(v < 0 for v in x):
                continue
            val = F(1) / den  # = x^T M x at the stationary point
            if best is None or val < best:
                best = val
                best_support = S
                best_x = x
    return {"q": best, "q_str": str(best), "support": best_support,
            "x": [str(v) for v in best_x] if best_x else None,
            "singular_supports": singular_supports}


def ratio_str(fr):
    return f"{fr.numerator}/{fr.denominator}"


MSQUAD_METHOD = ("exact rational KKT support enumeration of q(G)=min_{x in Delta} "
                 "x^T(I+(4/7)A_G)x; phi=1/q")


# ===========================================================================
# 3. P2-W04-CLOSEDWALK-FCC clean-room evaluation (exact integer walks,
#    rational root-bounded algebraic weights, exact rational LP duals)
# ===========================================================================
def matmul_int(A, B):
    n, m, k = len(A), len(B[0]), len(B)
    return [[sum(A[i][t] * B[t][j] for t in range(k)) for j in range(m)] for i in range(n)]


def matpow_int(A, p):
    n = len(A)
    R = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    for _ in range(p):
        R = matmul_int(R, A)
    return R


def closed_walk_counts(A):
    n = len(A)
    N = [[1 if i == j else (1 if A[i][j] else 0) for j in range(n)] for i in range(n)]
    P4 = matpow_int(N, 4)
    P5 = matpow_int(N, 5)
    return [P4[i][i] for i in range(n)], [P5[i][i] for i in range(n)]


def root_bounds_D(c5, B=B_ROOT):
    """Rational interval [L,U] with L <= c5^(223/100) <= U, certified exactly."""
    N = c5 ** 223
    scale = 1 << (100 * B)
    target = N * scale
    hi = 1
    while hi ** 100 < target:
        hi *= 2
    lo = 0
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** 100 <= target:
            lo = mid
        else:
            hi = mid
    L = F(lo, 1 << B)
    U = F(lo + 1, 1 << B)
    # exact big-integer certification
    assert L ** 100 <= F(N) <= U ** 100
    return L, U


def w_intervals(A):
    c4, c5 = closed_walk_counts(A)
    Ls, Us, Ds = [], [], []
    for a, b in zip(c4, c5):
        Ld, Ud = root_bounds_D(b)
        Ds.append((Ld, Ud))
        # w = c4^3 / D  with D in [Ld, Ud]
        Ls.append(F(a ** 3) / Ud)
        Us.append(F(a ** 3) / Ld)
    return c4, c5, Ls, Us


def maximal_cliques(A):
    n = len(A)
    out = []
    for r in range(1, n + 1):
        for S in itertools.combinations(range(n), r):
            if all(A[i][j] for i, j in itertools.combinations(S, 2)):
                maximal = True
                for v in range(n):
                    if v not in S and all(A[v][u] for u in S):
                        maximal = False
                        break
                if maximal:
                    out.append(list(S))
    return out


def alpha_exact_small(A):
    n = len(A)
    best = 0
    for mask in range(1 << n):
        size = mask.bit_count()
        if size <= best:
            continue
        S = [i for i in range(n) if mask >> i & 1]
        if all(not A[i][j] for i, j in itertools.combinations(S, 2)):
            best = size
    return best


def w04_corner_lp_float(A, w):
    """Independent re-implementation of the corner LP from the definition:
       maximize t  s.t.  x = sum_C q_C 1_C (q>=0, sum q <= 1),
                         t <= w_v x_v,   sum_{v in I} w_v x_v <= 1 for maximal stable I."""
    n = len(A)
    cliques = maximal_cliques(A)
    mis = maximal_cliques(complement(A))
    m = len(cliques)
    nv = m + n + 1
    c = [0.0] * nv
    c[-1] = -1.0
    A_ub, b_ub = [], []
    row = [0.0] * nv
    row[:m] = [1.0] * m
    A_ub.append(row)
    b_ub.append(1.0)
    for v in range(n):
        row = [0.0] * nv
        row[m + v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[j] -= 1.0
        A_ub.append(row)
        b_ub.append(0.0)
    for v in range(n):
        row = [0.0] * nv
        row[m + v] = -w[v]
        row[-1] = 1.0
        A_ub.append(row)
        b_ub.append(0.0)
    for I in mis:
        row = [0.0] * nv
        for v in I:
            row[m + v] += w[v]
        A_ub.append(row)
        b_ub.append(1.0)
    res = linprog(c, A_ub=np.array(A_ub), b_ub=np.array(b_ub),
                  bounds=[(0, None)] * (m + n) + [(None, None)], method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    tstar = float(res.x[-1])
    return {"phi_float": 1.0 / tstar, "tstar_float": tstar,
            "cliques": cliques, "maximal_independent_sets": mis}


def w04_dual_certificate(A, Ls, Us, midpoint_w, cliques, mis):
    """Find and EXACTLY verify a rational dual LP certificate giving an upper
    bound t* <= dual_obj (hence phi >= 1/dual_obj) using w_v in [L_v,U_v].

    Dual of the corner LP (max t):
      min y1 + sum_I y4_I
      s.t. y1 >= sum_{v in C} y2_v                         (cliques C)
           y2_v + w_v( sum_{I ni v} y4_I - y3_v ) >= 0     (vertices v)
           y2_v,y3_v,y4_I,y1 >= 0,  sum_v y3_v = 1.
    We solve numerically with the midpoint w, round to small rationals, repair
    using the exact rational bounds L_v,U_v, and verify all constraints exactly.
    """
    n = len(A)
    m = len(cliques)
    k = len(mis)
    nv = 1 + n + n + k
    obj = np.zeros(nv)
    obj[0] = 1.0
    obj[1 + 2 * n:] = 1.0
    rows, b = [], []
    for C in cliques:
        r = np.zeros(nv)
        r[0] = -1.0
        for v in C:
            r[1 + v] = 1.0
        rows.append(r)
        b.append(0.0)
    for v in range(n):
        r = np.zeros(nv)
        r[1 + v] = -1.0
        r[1 + n + v] = midpoint_w[v]
        for ii, I in enumerate(mis):
            if v in I:
                r[1 + 2 * n + ii] -= midpoint_w[v]
        rows.append(r)
        b.append(0.0)
    Aeq = np.zeros((1, nv))
    for v in range(n):
        Aeq[0, 1 + n + v] = 1.0
    res = linprog(obj, A_ub=np.array(rows), b_ub=np.array(b),
                  A_eq=Aeq, b_eq=np.array([1.0]), bounds=[(0, None)] * nv, method="highs")
    if not res.success:
        raise RuntimeError("dual LP failed: " + str(res.message))
    y = res.x
    y1 = F(str(float(y[0]))).limit_denominator(10 ** 6)
    y2 = [F(str(float(y[1 + v]))).limit_denominator(10 ** 6) for v in range(n)]
    y3 = [F(str(float(y[1 + n + v]))).limit_denominator(10 ** 6) for v in range(n)]
    y4 = [F(str(float(y[1 + 2 * n + ii]))).limit_denominator(10 ** 6) for ii in range(k)]
    sy3 = sum(y3)
    y3 = [v / sy3 for v in y3]
    # repair vertex constraints exactly using interval worst-case w
    y2n = list(y2)
    for v in range(n):
        cv = sum(y4[ii] for ii, I in enumerate(mis) if v in I) - y3[v]
        val = y2n[v] + (Us[v] if cv < 0 else Ls[v]) * cv
        if val < 0:
            y2n[v] = y2n[v] - val
    y1n = max([y1, F(0)] + [sum(y2n[v] for v in C) for C in cliques])

    # EXACT verification of dual feasibility using Fractions and w intervals
    feasible = True
    min_slack_clique = None
    min_slack_vertex = None
    for C in cliques:
        slack = y1n - sum(y2n[v] for v in C)
        if slack < 0:
            feasible = False
        min_slack_clique = slack if min_slack_clique is None else min(min_slack_clique, slack)
    for v in range(n):
        cv = sum(y4[ii] for ii, I in enumerate(mis) if v in I) - y3[v]
        slack = y2n[v] + (Us[v] if cv < 0 else Ls[v]) * cv
        if slack < 0:
            feasible = False
        min_slack_vertex = slack if min_slack_vertex is None else min(min_slack_vertex, slack)
    if sum(y3) != 1:
        feasible = False
    if y1n < 0 or any(v < 0 for v in y2n + y3 + y4):
        feasible = False
    dual_obj = y1n + sum(y4)
    return {
        "dual_feasible_exact": bool(feasible),
        "dual_obj_exact": str(dual_obj),
        "dual_obj_float": float(dual_obj),
        "phi_lower_bound_exact": str(F(1) / dual_obj),
        "phi_lower_bound_float": float(F(1) / dual_obj),
        "y1": str(y1n), "y2": [str(v) for v in y2n],
        "y3": [str(v) for v in y3], "y4": [str(v) for v in y4],
        "min_slack_clique": float(min_slack_clique) if min_slack_clique is not None else None,
        "min_slack_vertex": float(min_slack_vertex) if min_slack_vertex is not None else None,
    }


# chi_bar_f exact values for the regular vertex-transitive graphs used in the
# co-hom checks (C_n: n/2; Cbar7: n/omega=7/3 via the 7 triangles).
CHI_F = {"C4": F(2), "C5": F(5, 2), "C7": F(7, 2), "Cbar7": F(7, 3)}


def w04_evaluate():
    """Returns per-graph exact Fraction intervals [phi_lo, phi_hi] (one-sided
    where only a lower bound is needed) plus supporting certificates."""
    vals = {}
    details = {}

    # exact values on the empty graphs (w_v = 1 for all v)
    vals["Kbar_2"] = [F(2), F(2)]
    vals["Kbar_3"] = [F(3), F(3)]
    details["Kbar_2"] = {"kind": "exact", "phi": "2"}
    details["Kbar_3"] = {"kind": "exact", "phi": "3"}

    # regular vertex-transitive graphs: phi = chi_bar_f / w
    for key in ("C4", "C5", "C7", "Cbar7"):
        A = GRAPH[key]
        c4, c5, Ls, Us = w_intervals(A)
        # uniform weights check
        assert len(set(c4)) == 1 and len(set(c5)) == 1
        chi = CHI_F[key]
        alpha = alpha_exact_small(A)
        # STAB^c constraint non-binding iff c*alpha*w <=1 with c=1/chi, i.e. w*alpha <= chi
        nonbinding = bool(Us[0] * alpha <= chi)
        # w = c4^3/D, D in [Ld,Ud]; phi = chi/w = chi*D/c4^3
        lo = chi / Us[0]
        hi = chi / Ls[0]
        vals[key] = [lo, hi]
        lp = w04_corner_lp_float(A, [float((Ls[i] + Us[i]) / 2) for i in range(len(A))])
        details[key] = {
            "kind": "exact rational interval via w = c4^3/c5^(223/100)",
            "c4": c4[0], "c5": c5[0],
            "w_interval": [ratio_str(Ls[0]), ratio_str(Us[0])],
            "chi_bar_f": ratio_str(chi), "alpha": alpha,
            "stab_constraint_nonbinding_certified": nonbinding,
            "phi_interval": [ratio_str(lo), ratio_str(hi)],
            "phi_midpoint_float": float((lo + hi) / 2),
            "clean_room_lp_phi_float": lp["phi_float"],
        }

    # P3 and P6: explicit rational dual LP certificates
    for key in ("P3", "P6"):
        A = GRAPH[key]
        c4, c5, Ls, Us = w_intervals(A)
        mid = [float((Ls[i] + Us[i]) / 2) for i in range(len(A))]
        lp = w04_corner_lp_float(A, mid)
        cert = w04_dual_certificate(A, Ls, Us, mid, lp["cliques"], lp["maximal_independent_sets"])
        assert cert["dual_feasible_exact"], "rational dual certificate failed"
        lo = F(1) / F(cert["dual_obj_exact"])
        vals[key] = [lo, None]  # certified lower bound on phi (upper not needed for failures)
        details[key] = {
            "kind": "exact rational dual LP certificate (interval weights) + clean-room LP float",
            "c4": c4, "c5": c5,
            "w_intervals": [[ratio_str(Ls[i]), ratio_str(Us[i])] for i in range(len(A))],
            "phi_lower_bound_exact": ratio_str(lo),
            "phi_lower_bound_float": float(lo),
            "clean_room_lp_phi_float": lp["phi_float"],
            "dual_certificate": cert,
        }
    return vals, details


# ===========================================================================
# 4. Clean-room gate-v7 monotonicity checks in Fraction arithmetic
# ===========================================================================
def check_le(vals, lower, upper):
    """Exact interval check of  v(lower) <= v(upper) + TOL.

    Returns pass/fail if decidable from the exact intervals; certified fail
    requires lower_bound(lower) > upper_bound(upper)+TOL; certified pass
    requires upper_bound(lower) <= lower_bound(upper)+TOL."""
    lb_lo, lb_hi = vals[lower]
    ub_lo, ub_hi = vals[upper]
    # possible bounds: use -inf/+inf as None only where one-sided
    if lb_lo is not None and ub_hi is not None and lb_lo > ub_hi + TOL:
        return {"verdict": "FAIL", "certified": True, "kind": "lower>upper+tol",
                "lower": ratio_str(lb_lo), "upper_upper_bound": ratio_str(ub_hi),
                "excess_over_tol": ratio_str(lb_lo - ub_hi - TOL),
                "excess_float": float(lb_lo - ub_hi - TOL)}
    if lb_hi is not None and ub_lo is not None and lb_hi <= ub_lo + TOL:
        return {"verdict": "PASS", "certified": True, "kind": "upper<=lower+tol",
                "lower_upper_bound": ratio_str(lb_hi), "upper_lower_bound": ratio_str(ub_lo),
                "slack_minus_tol": ratio_str(ub_lo + TOL - lb_hi),
                "slack_float": float(ub_lo + TOL - lb_hi)}
    return {"verdict": "UNDECIDED", "certified": False,
            "note": "intervals insufficient to decide; refine bounds"}


def main():
    t0 = time.time()

    # ---- co-homomorphism maps -------------------------------------------
    hom_results = {}
    for rel, lower, upper, f in COHOM_RELATIONS:
        hom_results[rel] = {"lower": lower, "upper": upper,
                            "hom_bar_lower_to_bar_upper": verify_hom(lower, upper, f)}

    # ---- P2-W22-MS-QUAD-47 exact rational values --------------------------
    msq_values = {}
    msq_details = {}
    for key in ("Kbar_2", "Kbar_3", "P3", "C4", "P6", "C5", "C7", "Cbar7"):
        r = msquad_q_exact(GRAPH[key])
        phi = F(1) / r["q"]
        msq_values[key] = [phi, phi]
        msq_details[key] = {
            "q_exact": r["q_str"], "phi_exact": ratio_str(phi),
            "phi_float": float(phi), "minimiser_support": r["support"],
            "minimiser_x": r["x"], "singular_supports": r["singular_supports"],
        }
    msq_checks = {}
    for rel, lower, upper, _ in COHOM_RELATIONS:
        c = check_le(msq_values, lower, upper)
        c["homomorphism_verified"] = hom_results[rel]["hom_bar_lower_to_bar_upper"]["ok"]
        msq_checks[rel] = c

    # ---- P2-W04-CLOSEDWALK-FCC clean-room intervals -----------------------
    w04_values, w04_details = w04_evaluate()
    w04_checks = {}
    for rel, lower, upper, _ in COHOM_RELATIONS:
        c = check_le(w04_values, lower, upper)
        c["homomorphism_verified"] = hom_results[rel]["hom_bar_lower_to_bar_upper"]["ok"]
        w04_checks[rel] = c

    w04_failed = [rel for rel, c in w04_checks.items() if c["verdict"] == "FAIL"]
    msq_failed = [rel for rel, c in msq_checks.items() if c["verdict"] == "FAIL"]

    # Cross-check our independently computed values with the frozen candidate
    # output files (read-only) to show we reproduced the same numbers.
    camp = Path(__file__).resolve().parents[5]
    published = {}
    for cid, path in (
        ("P2-W04-CLOSEDWALK-FCC", camp / "runs/round1/pod2_vrana/candidates/P2-W04-CLOSEDWALK-FCC/output.json"),
        ("P2-W22-MS-QUAD-47", camp / "runs/round1/pod2_vrana/candidates/P2-W22-MS-QUAD-47/output.json"),
    ):
        if path.is_file():
            import json as _json
            published[cid] = _json.loads(path.read_text(encoding="utf-8")).get("values", {})
    reproduction_matches = {}
    for key in ("Kbar_2", "Kbar_3", "P3", "C4", "P6", "C5", "C7", "Cbar7"):
        ref_w = published.get("P2-W04-CLOSEDWALK-FCC", {}).get(key)
        ref_m = published.get("P2-W22-MS-QUAD-47", {}).get(key)
        if ref_w is not None:
            ours = w04_details[key].get("phi_midpoint_float", w04_details[key].get("phi_lower_bound_float"))
            reproduction_matches.setdefault("P2-W04-CLOSEDWALK-FCC", {})[key] = {
                "our_float": ours, "published_float": ref_w,
                "abs_diff": abs(float(ours) - float(ref_w)) if ours is not None else None}
        if ref_m is not None:
            ours = msq_details[key]["phi_float"]
            reproduction_matches.setdefault("P2-W22-MS-QUAD-47", {})[key] = {
                "our_exact_float": ours, "published_float": ref_m,
                "abs_diff": abs(ours - float(ref_m))}

    out = {
        "agent": "p2-w14",
        "pod": "pod2_vrana",
        "subteam": "refutation_audit",
        "gate_version_reimplemented": "2026-12-20-v7",
        "tolerance_exact": "1/1000000000000 (1e-12)",
        "cohom_maps": hom_results,
        "P2-W04-CLOSEDWALK-FCC": {
            "method": "clean-room; integer closed walks; exact rational root-bounded weights; "
                      "exact rational dual LP certificates for P3,P6; exact Fraction comparisons",
            "value_intervals": {k: {"lower": ratio_str(v[0]) if v[0] is not None else None,
                                    "upper": ratio_str(v[1]) if v[1] is not None else None}
                                for k, v in w04_values.items()},
            "details": w04_details,
            "cohom_checks": w04_checks,
            "failed_checks": w04_failed,
            "n_failed": len(w04_failed),
        },
        "P2-W22-MS-QUAD-47": {
            "method": MSQUAD_METHOD,
            "exact_values": {k: {"q": msq_details[k]["q_exact"], "phi": msq_details[k]["phi_exact"],
                                 "phi_float": msq_details[k]["phi_float"]}
                             for k in msq_details},
            "details": msq_details,
            "cohom_checks": msq_checks,
            "failed_checks": msq_failed,
            "n_failed": len(msq_failed),
        },
        "summary": {
            "P2-W04-CLOSEDWALK-FCC_failed": w04_failed,
            "P2-W04-CLOSEDWALK-FCC_n_failed": len(w04_failed),
            "P2-W22-MS-QUAD-47_failed": msq_failed,
            "P2-W22-MS-QUAD-47_n_failed": len(msq_failed),
            "matches_root_expected": (len(w04_failed) == 4 and len(msq_failed) == 1
                                      and msq_failed == ["P6_le_Kbar_3"]),
        },
        "reproduction_vs_frozen_candidate_outputs": reproduction_matches,
        "runtime_seconds": round(time.time() - t0, 4),
    }
    OUT.write_text(json.dumps(out, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "hom_maps_ok": {k: v["hom_bar_lower_to_bar_upper"]["ok"] for k, v in hom_results.items()},
        "W04_failed": w04_failed,
        "W04_n_failed": len(w04_failed),
        "MSQUAD_failed": msq_failed,
        "MSQUAD_n_failed": len(msq_failed),
        "MSQUAD_P6": msq_details["P6"]["phi_exact"],
        "MSQUAD_Kbar_3": msq_details["Kbar_3"]["phi_exact"],
        "expected_match": out["summary"]["matches_root_expected"],
        "runtime": out["runtime_seconds"],
    }, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
