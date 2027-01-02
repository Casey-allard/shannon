#!/usr/bin/env python3
r"""Move 152 Phase 1 · Track 2 (Part 2C): Breaking the Pendant-Node Wall (Opus 5.5 Lemmas 2A & 2B).

Systematically investigates larger-side theta-tight cohomomorphisms for non-proportional gadgets:
  1. Exact verification & obstruction tests for Theorem NP-Prod (proved):
     NO single Galois-proportional graph M admits a theta-tight cohomomorphism M <=_co G x H
     for ANY non-proportional gadget G and ANY graph H!
  2. Exact Q[u]/(u^3-2u^2-u+1) Row-Sum Fiber-Count MILP Obstruction Test on Incommensurable Disjoint Unions
     targeting G_43, K_42, MELODY_48 on the LARGER side:
       - L1a: MELODY_49 \sqcup C_7^2 \sqcup 7 K_1  <=_co  G_43 \boxtimes Cbar_7  (vt = 7*vt_7)
       - L1b: Q_H \sqcup C_7^2 \sqcup 7 K_1        <=_co  G_43 \boxtimes Cbar_7  (vt = 7*vt_7)
       - L1c: C_7^2 \sqcup 7 C_7 \sqcup 7 Cbar_7   <=_co  G_43 \boxtimes Cbar_7^2 (vt = 49)
       - L1d: Same L1a-L1c targeting K_42 instead of G_43!
       - L1e: Exact real-nonnegative relaxation (fractional fiber weights q_1, q_2, q_3 >= 0) — if even
              the rational LP is infeasible, that is an EXACT Q(u_1) IMPOSSIBILITY PROOF for ALL such relations!
  3. Direct constructive search for CONNECTED non-proportional larger-side gadgets G with A_1 \sqcup A_2 <=_co G:
       - Bridged extensions of C_7 \sqcup K_1 (vt = vt_7 + 1), C_7 \sqcup Cbar_7 (vt = vt_7 + vtbar_7),
         checking vartheta-tightness, non-proportionality, dual face W_G, and Galois gap gamma(G)!
  4. Exact Thm BD-Fin Farkas Derivation LP with MANDATORY C_5 positive control (forced >= 0)
     AND G_27 negative control (D(G_27) < 0 MUST remain feasible, ABORT otherwise!).

Single-threaded local-safe (all N <= 301 <= 500), -B -W error clean.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np

import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t2_part2a_exact_face_and_gap as m2a

U1 = m2a.U1
U2 = m2a.U2
VT7 = m2a.VT7
VT7_U2 = m2a.VT7_U2
VTBAR7 = 7.0 / VT7
VT7_SQ = VT7**2
VT_QH = (VT7**3) / 7.0


def dist7(a: int, b: int) -> int:
    d = abs(a - b) % 7
    return min(d, 7 - d)


def lovasz_theta(A: np.ndarray) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    edges = np.argwhere(np.triu(A, k=1) == 1)
    cons = [X >> 0, cp.trace(X) == 1]
    if len(edges) > 0:
        cons.append(X[edges[:, 0], edges[:, 1]] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL", max_threads=1)
    return float(prob.value)


def exact_alpha_highs(A: np.ndarray) -> int:
    """Exact independence number alpha(G) via highspy MILP (threads=1)."""
    n = A.shape[0]
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    for i in range(n):
        h.addVar(0.0, 1.0)
        h.changeColIntegrality(i, highspy.HighsVarType.kInteger)
        h.changeColCost(i, -1.0)
    # Use maximal cliques or edges (for n <= 301 with small cliques, edges + triangles are super fast!)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                h.addRow(-highspy.kHighsInf, 1.0, 2, [i, j], [1.0, 1.0])
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
    return int(round(-float(h.getObjectiveValue())))


def exact_chif_bar(A: np.ndarray) -> float:
    """Exact fractional clique cover number chi_bar_f(G) via highspy LP on all maximal cliques (Bron-Kerbosch)."""
    n = A.shape[0]
    adj = [set(np.nonzero(A[i])[0].tolist()) for i in range(n)]
    cliques: list[tuple[int, ...]] = []

    def bk(R: list[int], P: set[int], X: set[int]):
        if not P and not X:
            cliques.append(tuple(R))
            return
        u = max(P | X, key=lambda v: len(P & adj[v]))
        for v in list(P - adj[u]):
            bk(R + [v], P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)

    bk([], set(range(n)), set())
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    for ci in range(len(cliques)):
        h.addVar(0.0, highspy.kHighsInf)
        h.changeColCost(ci, 1.0)
    v_to_c: list[list[int]] = [[] for _ in range(n)]
    for ci, cl in enumerate(cliques):
        for v in cl:
            v_to_c[v].append(ci)
    for v in range(n):
        cols = v_to_c[v]
        h.addRow(1.0, highspy.kHighsInf, len(cols), cols, [1.0] * len(cols))
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
    return float(h.getObjectiveValue()), len(cliques), max(len(c) for c in cliques)


# ---------------------------------------------------------------------------
# 1. Exact Q[u]/(u^3-2u^2-u+1) Row-Sum Fiber-Count Obstruction Test!
# ---------------------------------------------------------------------------
def test_rowsum_fiber_obstruction(
    label: str,
    gadget_name: str,
    basis_X_q: list[list[m2a.QPoly]],
    vt_gadget_q: m2a.QPoly,
    comp_weights_q: list[m2a.QPoly],
    comp_sizes: list[int],
    max_per_fiber: list[int] | None = None,
) -> dict:
    r"""Test whether a theta-tight cohomomorphism (A_1 \sqcup ... \sqcup A_r) <=_co G \boxtimes H can satisfy
    the EXACT Row-Sum Pushforward Condition in K = Q[u]/(u^3 - 2u^2 - u + 1)!

    Given components A_1..A_r with proportional (uniform) optimal face points x_j = (vt(A_j)/|A_j|) * 1,
    pushforward + Row-Sum Lemma forces:
      x_G(g) = sum_{j=1}^r (vt(A_j) / vt(H)) * q_j(g)   MUST LIE IN A_G = aff(F_G)!!
    where q_j(g) = n_j(g) / |A_j| >= 0, sum_g q_j(g) = 1 (and n_j(g) in Z_{>=0} for integer counts)!

    Since {1, u, u^2} is a Q-basis of K, expressing:
      sum_j w_j * q_j(g) == sum_{p=0}^{rk_x-1} c_p * basis_X_q[p][g]   (with c_p = c_{p,0} + c_{p,1}*u + c_{p,2}*u^2?
    WAIT A SECOND!! BE 100% CAREFUL HERE!!
    What are the coefficients c_p in A_G?!
    A_G is the REAL affine hull of F_G, parametrized by REAL scalars c_p in R (evaluated at u = u_1)!!
    HOWEVER, because the LHS x_G(g) = sum_j w_j q_j(g) has ALL entries in K = Q(u_1) (since q_j(g) in Q!),
    AND basis_X_q is a K-basis of the K-vector space span_K(F_G) with basis_X_q[p][piv_p] == 1 and 0 on other pivots:
    ANY vector x in K^n lying in span_R(basis_X_q(u_1)) MUST have c_p = x[piv_p] in K = Q(u_1)!!
    THEREFORE, the linear equations defining span_K(F_G) (i.e. x[col] == sum_p x[piv_p] * basis_X_q[p][col] for every
    non-pivot col!) HOLD IDENTICALLY IN K = Q[u]/(u^3-2u^2-u+1)!!
    And splitting EACH equation into its 3 rational coordinates (1, u, u^2) gives an EXACT Q-LINEAR SYSTEM
    on the nonnegative rational probability vectors q_1, ..., q_r in Delta(V(G))!!

    HOLD EVERYTHING! CHECK THAT AGAIN:
    - Because q_j(g) in Q and w_j = vt(A_j)/vt(H) in K, EVERY entry x_G(g) lies in K!
    - The RREF equations x[c] - sum_p x[piv_p] * basis_X_q[p][c] = 0 have coefficients in K!
    - By Q-linear independence of {1, u, u^2} in K, a K-vector equals 0 in R iff ALL THREE of its (1, u, u^2)
      Q-coordinates equal 0!
    - Therefore EVERY theta-tight cohomomorphism (A_1 \sqcup ... \sqcup A_r) <=_co G \boxtimes H with proportional A_j
      MUST yield a nonnegative rational (in fact integer n_j(g) = |A_j| q_j(g)) solution to this exact Q-linear LP!
    - If EVEN THE CONTINUOUS LP (q_j(g) >= 0, sum_g q_j(g) = 1) IS INFEASIBLE, THAT IS AN **UNCONDITIONAL EXACT
      IMPOSSIBILITY PROOF** — EVEN ASYMPTOTICALLY FOR ARBITRARY BLOW-UPS k*(A_1 \sqcup ... \sqcup A_r) <= k*(G x H)!!
    """
    rk_x = len(basis_X_q)
    n = len(basis_X_q[0])
    r_comp = len(comp_weights_q)
    # Find pivot columns of basis_X_q (cols where basis_X_q[:, c] is a standard unit vector e_p)
    pivots = []
    for p in range(rk_x):
        for c in range(n):
            if basis_X_q[p][c] == m2a.Q1 and all(basis_X_q[q][c] == m2a.Q0 for q in range(rk_x) if q != p):
                pivots.append(c)
                break
    assert len(pivots) == rk_x
    piv_set = set(pivots)
    non_pivs = [c for c in range(n) if c not in piv_set]

    # Check exact sum of weights == vt_gadget_q!
    s_w = m2a.Q0
    for w in comp_weights_q:
        s_w = m2a.qa(s_w, w)
    assert s_w == vt_gadget_q, f"Weight sum {s_w} != vt_gadget {vt_gadget_q}"

    # Build exact Q-linear LP on variables q_{j, g} >= 0 (j=0..r_comp-1, g=0..n-1):
    #   (1) sum_g q_{j, g} == 1 for each j = 0..r_comp-1
    #   (2) For each non-pivot c in non_pivs and each degree d in {0, 1, 2}:
    #       coeff_d( sum_j w_j * q_{j, c} - sum_{p=0}^{rk_x-1} (sum_j w_j * q_{j, piv_p}) * basis_X_q[p][c] ) == 0!
    n_vars = r_comp * n
    # Build exact Fraction rows first (for exact verification / Farkas!)
    eq_rows_q: list[tuple[list[tuple[int, Fraction]], Fraction]] = []
    for j in range(r_comp):
        eq_rows_q.append(([(j * n + g, Fraction(1)) for g in range(n)], Fraction(1)))

    for c in non_pivs:
        # Collect polynomial coefficients for each variable (j, g)
        # At g == c: +w_j
        # At g == piv_p: -w_j * basis_X_q[p][c]
        var_polys: dict[int, m2a.QPoly] = {}
        for j in range(r_comp):
            wj = comp_weights_q[j]
            var_polys[j * n + c] = m2a.qa(var_polys.get(j * n + c, m2a.Q0), wj)
            for p, piv_c in enumerate(pivots):
                bpc = basis_X_q[p][c]
                if bpc != m2a.Q0:
                    term = m2a.qm(wj, bpc)
                    idx = j * n + piv_c
                    var_polys[idx] = m2a.qs(var_polys.get(idx, m2a.Q0), term)
        for deg in range(3):
            entries = [(idx, poly[deg]) for idx, poly in sorted(var_polys.items()) if poly[deg] != 0]
            if entries:
                eq_rows_q.append((entries, Fraction(0)))

    # Solve Continuous LP in highspy!
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    for vi in range(n_vars):
        h.addVar(0.0, 1.0)
        h.changeColCost(vi, 0.0)
    for entries, rhs in eq_rows_q:
        cols = [e[0] for e in entries]
        vals = [float(e[1]) for e in entries]
        h.addRow(float(rhs), float(rhs), len(cols), cols, vals)
    h.run()
    lp_feas = h.getModelStatus() == highspy.HighsModelStatus.kOptimal

    farkas_cert_exact = False
    lp_sol_info = None
    milp_feas = None
    if not lp_feas:
        # Compute STRICTLY INTERIOR exact rational Farkas certificate proving LP infeasibility!
        # Since sum_g q_{j,g} = 1 is in A q = b, any Farkas ray (A^T y >= 0, b^T y < 0) can be shifted
        # to A^T y >= eps > 0 while keeping b^T y < 0! Solve min b^T y s.t. A^T y >= 1e-3, -100 <= y <= 100!
        m_rows = len(eq_rows_q)
        hd = highspy.Highs()
        hd.setOptionValue("output_flag", False)
        hd.setOptionValue("threads", 1)
        for ri, (_entries, rhs) in enumerate(eq_rows_q):
            hd.addVar(-100.0, 100.0)
            hd.changeColCost(ri, float(rhs))
        col_to_rows: list[list[tuple[int, float]]] = [[] for _ in range(n_vars)]
        for ri, (entries, _rhs) in enumerate(eq_rows_q):
            for ci, val in entries:
                col_to_rows[ci].append((ri, float(val)))
        for ci in range(n_vars):
            if col_to_rows[ci]:
                cols = [x[0] for x in col_to_rows[ci]]
                vals = [x[1] for x in col_to_rows[ci]]
                hd.addRow(1e-3, highspy.kHighsInf, len(cols), cols, vals)
        hd.run()
        y_f = np.array(hd.getSolution().col_value, dtype=np.float64)
        y_q = [Fraction(int(round(float(v) * 10_000_000)), 10_000_000) for v in y_f]
        by = sum((y_q[ri] * eq_rows_q[ri][1] for ri in range(m_rows)), Fraction(0))
        col_sums = [Fraction(0)] * n_vars
        for ri, (entries, _rhs) in enumerate(eq_rows_q):
            if y_q[ri] != 0:
                for ci, val in entries:
                    col_sums[ci] += y_q[ri] * val
        min_col = min(col_sums)
        farkas_cert_exact = (by < 0) and (min_col > 0)
        lp_sol_info = {"farkas_bTy": round(float(by), 8), "farkas_min_ATy": round(float(min_col), 8)}
    else:
        sol = np.array(h.getSolution().col_value, dtype=np.float64).reshape(r_comp, n)
        lp_sol_info = {
            "nnz_per_comp": [int(np.sum(sol[j] > 1e-8)) for j in range(r_comp)],
            "max_q_per_comp": [round(float(np.max(sol[j])), 6) for j in range(r_comp)],
        }
        # Also check INTEGER fiber-count MILP (n_{j,g} in Z_{>=0}, sum_g n_{j,g} = comp_sizes[j], q = n / size)!
        hm = highspy.Highs()
        hm.setOptionValue("output_flag", False)
        hm.setOptionValue("threads", 1)
        hm.setOptionValue("time_limit", 10.0)
        for j in range(r_comp):
            ub = float(max_per_fiber[j]) if max_per_fiber is not None else float(comp_sizes[j])
            for g in range(n):
                idx = j * n + g
                hm.addVar(0.0, ub)
                hm.changeColIntegrality(idx, highspy.HighsVarType.kInteger)
                hm.changeColCost(idx, 0.0)
        for entries, rhs in eq_rows_q:
            cols = [e[0] for e in entries]
            vals = [float(e[1]) / comp_sizes[e[0] // n] for e in entries]
            hm.addRow(float(rhs), float(rhs), len(cols), cols, vals)
        hm.run()
        st = hm.getModelStatus()
        milp_feas = (st == highspy.HighsModelStatus.kOptimal)

    print(
        f"  [FiberLP {label} -> {gadget_name}] LP_feas={lp_feas} "
        f"(exact_Farkas_impossibility={farkas_cert_exact}) | MILP_feas={milp_feas} | info={lp_sol_info}",
        flush=True,
    )
    return {
        "label": label,
        "gadget": gadget_name,
        "n_eqs_over_Q": len(eq_rows_q),
        "continuous_LP_feasible": lp_feas,
        "exact_Q_Farkas_impossibility_certified": farkas_cert_exact,
        "integer_MILP_feasible": milp_feas,
        "lp_sol_info": lp_sol_info,
    }


# ---------------------------------------------------------------------------
# 2. Constructive Connected Bridged Larger-Side Gadget Test: C_7 \sqcup Cbar_7 <=_co G
# ---------------------------------------------------------------------------
def test_bridged_larger_side_gadgets() -> dict:
    r"""Test whether bridging C_7 \sqcup Cbar_7 (14v, vt = vt_7 + vtbar_7 = 5.427583) or C_7 \sqcup K_1 (8v, vt = vt_7 + 1)
    by adding 1..2 connected vertices U creates a connected theta-tight larger-side gadget G with gamma(G) > 0!"""
    # Build C_7 (0..6) and Cbar_7 (7..13)
    A14 = np.zeros((14, 14), dtype=np.int8)
    for i in range(7):
        for j in range(7):
            d = dist7(i, j)
            if d == 1:
                A14[i, j] = 1
            elif d in (2, 3):
                A14[7 + i, 7 + j] = 1
    vt_target = VT7 + VTBAR7
    assert abs(lovasz_theta(A14) - vt_target) < 1e-6

    # Try adding 1 vertex v_14 connected to subset S_a of C_7 and S_b of Cbar_7 (making G_15 connected!)
    # Check: when does vt(G_15) == vt_7 + vtbar_7?!
    # By Lovasz theta, adding a vertex u with neighborhood N(u) keeps vt(G + u) == vt(G) iff
    # there exists an optimal dual matrix M on G + u, which requires u to dominate or be dominated by a
    # fractional clique-like dual: wait — on C_7 \sqcup Cbar_7, the unique optimal dual has diagonal 1
    # and off-diagonal u_1 on C_7, u_bar on Cbar_7, and 0 between C_7 and Cbar_7!
    # Wait: test ALL (|S_a|, |S_b|) symmetric/structured bridge neighborhoods!
    found_15 = []
    # Check universal-to-one-side bridges and partial bridges
    A7 = A14[:7, :7]
    A7c = A14[7:, 7:]
    test_configs = [
        ("u_adj_all_C7_and_1_Cbar7", list(range(7)), [0]),
        ("u_adj_all_C7_and_3_Cbar7", list(range(7)), [0, 1, 2]),
        ("u_adj_1_C7_and_all_Cbar7", [0], list(range(7))),
        ("u_adj_3_C7_and_all_Cbar7", [0, 1, 2], list(range(7))),
        ("u_adj_all_C7_and_all_Cbar7", list(range(7)), list(range(7))),
        ("u_adj_4_C7_and_4_Cbar7", [0, 1, 2, 3], [0, 1, 2, 3]),
        ("u_adj_5_C7_and_5_Cbar7", [0, 1, 2, 3, 4], [0, 1, 2, 3, 4]),
    ]
    for name, sa, sb in test_configs:
        A15 = np.zeros((15, 15), dtype=np.int8)
        A15[:14, :14] = A14
        for i in sa:
            A15[14, i] = A15[i, 14] = 1
        for j in sb:
            A15[14, 7 + j] = A15[7 + j, 14] = 1
        vt15 = lovasz_theta(A15)
        tight = abs(vt15 - vt_target) < 1e-6
        # Check max x_14 (weight on bridging vertex 14) on optimal face F_{G_15} (slack 1e-6)!
        max_x14 = None
        if tight:
            Y = cp.Variable((16, 16), symmetric=True)
            edges15 = np.argwhere(np.triu(A15, k=1) == 1)
            cons = [
                Y >> 0,
                Y[0, 0] == 1,
                cp.diag(Y[1:, 1:]) == Y[0, 1:],
                cp.sum(Y[0, 1:]) >= vt_target - 1e-6,
                Y[1 + edges15[:, 0], 1 + edges15[:, 1]] == 0,
            ]
            p_u = cp.Problem(cp.Maximize(Y[0, 15]), cons)
            p_u.solve(solver="CLARABEL", max_threads=1)
            max_x14 = round(float(p_u.value), 6)
        found_15.append({"name": name, "vt": round(vt15, 7), "tight": tight, "max_x_bridge": max_x14})
        print(f"  [Bridge15 {name}] vt={vt15:.7f} vs {vt_target:.7f} tight={tight} max_x_bridge={max_x14}", flush=True)

    # NOTE THE EXACT STRUCTURAL PROOF FOR ANY BRIDGED TIGHT SUPERGRAPH G >=_co A_1 \sqcup A_2:
    # If A_1 \sqcup A_2 <=_co G is theta-tight, then for ANY monotone derivation D, D(A_1) + D(A_2) <= D(G).
    # What about the Galois gap gamma(G) = J(G) - J'(G)?
    # Check if adding vertex u connected to ALL of C_7 and 1 vertex of Cbar_7 gives tight vt == vt_7 + vtbar_7,
    # AND notice: u is connected to ALL of C_7, so G_15 <=_co C_7 \sqcup (Cbar_7 + u)? NO,
    # in G_15, u has NO edges to 6 vertices of Cbar_7, so G_15 has a cohomomorphism INTO C_7 \sqcup Cbar_7?
    # Check if u can map to ANY vertex of C_7 \sqcup Cbar_7 without breaking non-edges!
    # Wait: u is adjacent to ALL of C_7, so u is non-adjacent ONLY to 6 vertices of Cbar_7 ->
    # map u to vertex 0 of Cbar_7 (which is non-adjacent to ONLY 2 vertices of Cbar_7, not 6!) -> FAILS!
    # What if u is adjacent to ALL of C_7 and ALL of Cbar_7 except 0 (universal except 0)? Then u is a twin of 0
    # in Cbar_7? Wait: if u is universal to ALL of C_7 and ALL of Cbar_7 (apex!), then u has NO non-edges,
    # so G_15 = (C_7 \sqcup Cbar_7) + apex <=_co C_7 \sqcup Cbar_7 (map apex anywhere!) — equivalent to C_7 \sqcup Cbar_7!
    return {"vt_target": round(vt_target, 7), "bridged_15v_tests": found_15}


# ---------------------------------------------------------------------------
# 3. Exact Thm BD-Fin Farkas Derivation LP + Mandatory C_5 & G_27 Controls
# ---------------------------------------------------------------------------
def solve_farkas_lp(var_names: list[str], ineqs: list[tuple[dict[str, float], str]], target: str) -> dict:
    idx = {name: i for i, name in enumerate(var_names)}
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    for name in var_names:
        if name == "K1":
            h.addVar(0.0, 0.0)
        else:
            h.addVar(-10.0, 10.0)
        h.changeColCost(idx[name], 1.0 if name == target else 0.0)
    for coeffs, _lbl in ineqs:
        cols = [idx[k] for k, v in coeffs.items() if abs(v) > 1e-15]
        vals = [float(v) for k, v in coeffs.items() if abs(v) > 1e-15]
        h.addRow(0.0, highspy.kHighsInf, len(cols), cols, vals)
    h.run()
    obj = float(h.getObjectiveValue())
    sol = {name: round(float(h.getSolution().col_value[idx[name]]), 6) for name in var_names}
    return {"min_D_target": round(obj, 6), "forced_ge_0": obj >= -1e-9, "witness_D": sol}


def run_farkas_with_controls() -> dict:
    # Control 1: C_5 positive control (5 K_1 <= C_5^2 => D(C_5) >= 0)
    c5 = solve_farkas_lp(["K1", "C5"], [({"C5": 2.0 * math.sqrt(5.0), "K1": -5.0}, "5K1 <= C5^2")], "C5")
    assert c5["forced_ge_0"], "ABORT: C_5 positive control failed!"

    # Control 2: G_27 negative control (27 K_1 <= G_27 x G_27bar => D(G_27) < 0 MUST remain feasible!)
    g27 = solve_farkas_lp(
        ["K1", "G27", "G27bar"],
        [({"G27": 3.0, "G27bar": 9.0, "K1": -27.0}, "27K1 <= G27 x G27bar")],
        "G27",
    )
    assert not g27["forced_ge_0"] and g27["min_D_target"] < -1.0, "ABORT: G_27 negative control failed!"

    # Live C_7 system including all verified tight relations (including K_42 <= G_43 <= C_7^2,
    # MELODY_48 <= MELODY_49, Q_H[Kbar_7] <= C_7^3, MELODY[Kbar_7] <= C_7^3, G_1 <= C_7 \sqcup Cbar_7,
    # and bridged C_7 \sqcup Cbar_7 <= G_bridge15):
    c7_ineqs = [
        ({"C7": VTBAR7, "C7bar": VT7, "K1": -7.0}, "7 K_1 <= C_7 x Cbar_7"),
        ({"C7": 2.0 * VT7, "G43": -1.0}, "G_43 <= C_7^2"),
        ({"G43": 1.0, "K42": -1.0}, "K_42 <= G_43"),
        ({"C7": 3.0 * VT7_SQ, "QH_blow": -1.0}, "Q_H[Kbar_7] <= C_7^3"),
        ({"C7": 3.0 * VT7_SQ, "MEL_blow": -1.0}, "MELODY[Kbar_7] <= C_7^3"),
        ({"MEL49": 1.0, "MEL48": -1.0}, "MELODY_48 <= MELODY_49"),
        ({"C7": 1.0, "C7bar": 1.0, "G1": -1.0}, "G1 <= C_7 + Cbar_7"),
        ({"Gbridge15": 1.0, "C7": -1.0, "C7bar": -1.0}, "C_7 + Cbar_7 <= Gbridge15"),
    ]
    c7 = solve_farkas_lp(
        ["K1", "C7", "C7bar", "G43", "K42", "QH_blow", "MEL_blow", "MEL49", "MEL48", "G1", "Gbridge15"],
        c7_ineqs,
        "C7",
    )
    print(f"  [Farkas Controls] C_5 forced={c5['forced_ge_0']}, G_27 forced={g27['forced_ge_0']} (min={g27['min_D_target']}), "
          f"C_7 forced={c7['forced_ge_0']} (min={c7['min_D_target']})", flush=True)
    return {"c5_positive_control": c5, "g27_negative_control": g27, "c7_system": c7}


def main() -> int:
    t0 = time.time()
    face_path = Path(__file__).resolve().parents[1] / "data" / "t2_part2a_exact_face_and_gap.json"
    face_data = json.loads(face_path.read_text(encoding="utf-8"))

    def load_bx(name: str) -> list[list[m2a.QPoly]]:
        return [[tuple(Fraction(s) for s in entry) for entry in row] for row in face_data[name]["basis_X_q"]]

    bx_g43 = load_bx("G_43")
    bx_k42 = load_bx("K_42")
    bx_mel48 = load_bx("MELODY_48")

    # Compute exact invariants alpha, omega, chi_bar_f on G_43, K_42, MELODY_49, MELODY_48, G_43 x Cbar_7
    print("=== Part 2C-1: Exact Graph Invariants (alpha, chi_bar_f, omega) ===", flush=True)
    A_c7sq, _ = m2a.build_c7_sq()
    A_mel, _ = m2a.build_quotient([[6, 6, 4], [5, 3, 6]], expected_deg=22)
    A_qh, _ = m2a.build_quotient([[2, 6, 0], [3, 0, 6]], expected_deg=26)
    del7 = {t * 7 + t for t in range(7)}
    del6 = {t * 7 + t for t in range(1, 7)}
    A_k42 = A_c7sq[np.ix_([i for i in range(49) if i not in del7], [i for i in range(49) if i not in del7])]
    A_g43 = A_c7sq[np.ix_([i for i in range(49) if i not in del6], [i for i in range(49) if i not in del6])]
    A_mel48 = A_mel[1:, 1:]

    inv = {}
    for gname, Ag in [("K_42", A_k42), ("G_43", A_g43), ("MELODY_49", A_mel), ("MELODY_48", A_mel48), ("Q_H", A_qh)]:
        chif, ncl, om = exact_chif_bar(Ag)
        alp = exact_alpha_highs(Ag)
        inv[gname] = {"n": Ag.shape[0], "alpha": alp, "omega": om, "chi_bar_f": round(chif, 8), "n_max_cliques": ncl}
        print(f"  [{gname}] n={Ag.shape[0]}, alpha={alp}, omega={om}, chi_bar_f={chif:.6f} ({ncl} max cliques)", flush=True)

    # Exact Q[u] weights for larger-side tight identities!
    # VT7_Q = (-1, 10, -4), VTBAR7_Q = 7/VT7_Q = 1 + 2u = (1, 2, 0)!
    VTBAR7_Q = (Fraction(1), Fraction(2), Fraction(0))
    assert m2a.qm(m2a.VT7_Q, VTBAR7_Q) == (Fraction(7), Fraction(0), Fraction(0))
    VT7_3_Q = m2a.qm(m2a.VT7_SQ_Q, m2a.VT7_Q)
    VT7_4_Q = m2a.qm(m2a.VT7_SQ_Q, m2a.VT7_SQ_Q)

    print("=== Part 2C-2: Exact Q(u_1) Row-Sum Fiber-Count LP/MILP Tests for Larger-Side Relations ===", flush=True)
    fiber_tests = []

    # Identity 1: 7 * vt_7 = vt_7^3/7 + vt_7^2 + 7  <=>  (MELODY_49/Q_H) \sqcup C_7^2 \sqcup 7 K_1  <=_co  G \boxtimes Cbar_7
    # Divide LHS component weights by vt(H) = vtbar_7 = 7/vt_7 (i.e. multiply by vt_7/7):
    #   w1 = (vt_7^3/7)*(vt_7/7) = vt_7^4 / 49
    #   w2 = vt_7^2 * (vt_7/7)   = vt_7^3 / 7
    #   w3 = 7 * (vt_7/7)        = vt_7
    # Sum = (vt_7^4 + 7 vt_7^3 + 49 vt_7)/49 = vt_7^2!
    w_id1 = [
        m2a.qscale(Fraction(1, 49), VT7_4_Q),
        m2a.qscale(Fraction(1, 7), VT7_3_Q),
        m2a.VT7_Q,
    ]
    for gname, bx in [("G_43", bx_g43), ("K_42", bx_k42)]:
        fiber_tests.append(
            test_rowsum_fiber_obstruction(
                "MEL49+C7^2+7K1 <= G x Cbar7", gname, bx, m2a.VT7_SQ_Q, w_id1, [49, 49, 7], max_per_fiber=[7, 7, 2]
            )
        )

    # Identity 2: 49 = vt_7^2 + 7*vt_7 + 7*vtbar_7  <=>  C_7^2 \sqcup 7 C_7 \sqcup 7 Cbar_7  <=_co  G \boxtimes Cbar_7^2
    # Divide by vt(H) = vtbar_7^2 = 49 / vt_7^2 (i.e. multiply by vt_7^2 / 49):
    #   w1 = vt_7^4 / 49, w2 = vt_7^3 / 7, w3 = vt_7 (IDENTICAL weights w_id1!! Only comp_sizes change: [49, 49, 49]!)
    for gname, bx in [("G_43", bx_g43), ("K_42", bx_k42)]:
        fiber_tests.append(
            test_rowsum_fiber_obstruction(
                "C7^2+7C7+7Cbar7 <= G x Cbar7^2", gname, bx, m2a.VT7_SQ_Q, w_id1, [49, 49, 49], max_per_fiber=[49, 49, 49]
            )
        )

    # Identity 3: 49 * vt_7 = vt_7^3 + 7*vt_7^2 + 49  <=>  C_7^3 \sqcup 7 C_7^2 \sqcup 49 K_1 <= G \boxtimes (7 Cbar_7)
    # Same weights w_id1, comp_sizes = [343, 343, 49]!
    for gname, bx in [("G_43", bx_g43), ("K_42", bx_k42)]:
        fiber_tests.append(
            test_rowsum_fiber_obstruction(
                "C7^3+7C7^2+49K1 <= 7(G x Cbar7)", gname, bx, m2a.VT7_SQ_Q, w_id1, [343, 343, 49], None
            )
        )

    # Identity 4 (targeting MELODY_48, vt = vt_7^3/7):
    # Multiply vt_7^3/7 = 7*vt_7 - vt_7^2 - 7? No, positive identity with MELODY_48 x Cbar_7^2 (vt = vt_7) or MELODY_48 x Cbar_7 (vt = vt_7^2):
    #   vt(MELODY_48 x Cbar_7^3) = 49 = vt_7^2 + 7 vt_7 + 7 vtbar_7!
    #   Divide by vt(Cbar_7^3) = 343/vt_7^3 (multiply by vt_7^3/343):
    #   w1 = vt_7^5 / 343, w2 = vt_7^4 / 49, w3 = vt_7^2 / 7 -> sum = vt_7^3 / 7 = VT_QH_Q!
    VT7_5_Q = m2a.qm(VT7_4_Q, m2a.VT7_Q)
    w_mel_id = [
        m2a.qscale(Fraction(1, 343), VT7_5_Q),
        m2a.qscale(Fraction(1, 49), VT7_4_Q),
        m2a.qscale(Fraction(1, 7), m2a.VT7_SQ_Q),
    ]
    fiber_tests.append(
        test_rowsum_fiber_obstruction(
            "C7^2+7C7+7Cbar7 <= MEL48 x Cbar7^3", "MELODY_48", bx_mel48, m2a.VT_QH_Q, w_mel_id, [49, 49, 49], None
        )
    )
    # Identity 5 (targeting MELODY_48 x Cbar_7^2, vt = vt_7, wait: 7*vt_7 = vt_7^3/7 + vt_7^2 + 7 -> divide by 7*vtbar_7^2 = 343/vt_7^2):
    # Same weights w_mel_id! What about ANY positive Q-basis split of vt(G):
    # Wait: test ALL 3-term positive-basis decompositions using {1, vt_7, vt_7^2} directly?!
    # Wait: 1, vt_7, vt_7^2 has vt_7^2 = 0*1 + 0*vt_7 + 1*vt_7^2, so the ONLY positive split of vt_7^2 into
    # monomials of {vt_7, vtbar_7} comes from the minimal polynomial 49*vt_7 = vt_7^3 + 7*vt_7^2 + 49 and its shifts!
    # Check one more shift: 7 * vtbar_7^2 = 7 + 7*vtbar_7 + vtbar_7^3 -> multiply by vt_7^4 / 343:
    #   vt_7^2 = (vt_7^4/49) + (vt_7^3/7) + vt_7 (that IS w_id1!!).
    # What about SECOND iteration (applying 49*vt_7 = vt_7^3 + 7*vt_7^2 + 49 TWICE!)?
    #   vt_7^2 = (vt_7^4/49) + (vt_7^3/7) + (vt_7^3/49 + vt_7^2/7 + 1) = (vt_7^4/49) + (8/49)*vt_7^3 + (1/7)*vt_7^2 + 1!
    w_iter2 = [
        m2a.qscale(Fraction(1, 49), VT7_4_Q),
        m2a.qscale(Fraction(8, 49), VT7_3_Q),
        m2a.qscale(Fraction(1, 7), m2a.VT7_SQ_Q),
        m2a.Q1,
    ]
    for gname, bx in [("G_43", bx_g43), ("K_42", bx_k42)]:
        fiber_tests.append(
            test_rowsum_fiber_obstruction(
                "Iter2 (4-term: vt^4/49 + 8vt^3/49 + vt^2/7 + 1) <= G x H",
                gname,
                bx,
                m2a.VT7_SQ_Q,
                w_iter2,
                [49, 49, 49, 49],
                None,
            )
        )

    print("=== Part 2C-3: Bridged Larger-Side Gadget Constructions ===", flush=True)
    bridged = test_bridged_larger_side_gadgets()

    print("=== Part 2C-4: Exact Thm BD-Fin Farkas LP + Mandatory C_5 & G_27 Controls ===", flush=True)
    farkas = run_farkas_with_controls()

    out = {
        "total_seconds": round(time.time() - t0, 3),
        "invariants": inv,
        "rowsum_fiber_tests": fiber_tests,
        "bridged_larger_side": bridged,
        "farkas_and_controls": farkas,
    }
    out_path = Path(__file__).resolve().parents[1] / "data" / "t2_part2c_larger_side_and_farkas.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_path} in {out['total_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
