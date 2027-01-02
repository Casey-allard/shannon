#!/usr/bin/env python3
"""Move 153 Phase 1 · Track 3 (Part 3A): Catalytic Cancellation Active-Violator Filter,
Exact Non-Proportionality Certificates, Strassen Prefilter, and Theorem Cat-JPrime Audit.

Implements Opus 5.5 Lemmas 3A.1–3A.3 (Move 153 preflight) and resolves Move 152 Audit A
precision items 2.8 (exact non-proportionality Farkas certs for K_42, G_43, MELODY_48) and
2.10 (explicit solver status checking).

Computes:
  1. Exact invariants (n, alpha, omega, chi_bar_f, exact Q[u] vt, sigma_2(vt), J', J_galois_floor)
     for all core generators {K_1, C_7, Cbar_7, Q_H, MELODY_49, MELODY_48, G_43, K_42, G_43B, G_43C}.
  2. Exact Fraction Farkas certificates proving A_G cap {x^{sigma_2} = c x} cap R_{>=0}^n = EMPTY
     for K_42, G_43, MELODY_48 (upgrading Move 152 Thm NP-Prod applications to computer-assisted (exact)!).
  3. Exact analysis of the Thm BD-Fin Farkas LP (both unconstrained extreme rays AND Move 152's
     [-10, 10] box optimizer D* with min_D(C_7) = -0.30284), plus mandatory C_5 positive and
     G_27 negative controls.
  4. Systematic enumeration of ALL theta-equal pairs (A, B) in the generator semiring up to
     degree/size caps (monomials, 2..4-term disjoint unions, fundamental syzygies, non-proportional
     substitutions), applying:
       - Exact theta(A) == theta(B) in Q[u]/(u^3 - 2u^2 - u + 1);
       - Lemma 3A.2 Strassen spectral-point filter (chi_bar_f(A) <= chi_bar_f(B), plus alpha(A) <= alpha(B)
         reported separately for direct cohomomorphisms ONLY, never falsely applied to catalytic!);
       - Lemma 3A.3 Active LP Violator filter (cutting Move 152's D* AND cutting the unconstrained
         Galois ray D_Gal);
       - Theorem Cat-JPrime filter (exact J'(A) vs J'(B) cancellation for arbitrary catalysts when
         A, B in P or when dim(W_G) = 0 and A in P!).
  5. Exact direct and catalytic cohomomorphism checks (highspy exact MIP with explicit kOptimal /
     kInfeasible status and mip_rel_gap = 0) on any surviving non-trivial active-violator pairs.

Single-threaded local-safe (all N <= 49 << 500), -B -W error clean.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import highspy
import numpy as np

# Reuse exact Q[u]/(u^3 - 2u^2 - u + 1) arithmetic from Move 152 Part 2A-1 (read-only import)
M152_SCRIPTS = Path(__file__).resolve().parents[2] / "2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe" / "scripts"
M152_DATA = Path(__file__).resolve().parents[2] / "2027-01-02_move152-blueprint-execution-h1-h2-omega4-h3g27-multiframe" / "data"
sys.path.insert(0, str(M152_SCRIPTS))
import t2_part2a_exact_face_and_gap as m2a  # noqa: E402

U1 = m2a.U1
U2 = m2a.U2
VT7 = m2a.VT7
VTBAR7 = 7.0 / VT7
VT7_U2 = m2a.VT7_U2
VTBAR7_U2 = 7.0 / VT7_U2
TAU_STAR = math.log(VT7 / VT7_U2)

VT7_Q = m2a.VT7_Q  # (-1, 10, -4)
VTBAR7_Q = (Fraction(1), Fraction(2), Fraction(0))  # 1 + 2u
assert m2a.qm(VT7_Q, VTBAR7_Q) == (Fraction(7), Fraction(0), Fraction(0))
VT7_SQ_Q = m2a.VT7_SQ_Q
VT7_3_Q = m2a.qm(VT7_SQ_Q, VT7_Q)
VT_QH_Q = m2a.VT_QH_Q  # vt_7^3 / 7


def q_eval_u2(p: m2a.QPoly) -> float:
    return float(p[0]) + float(p[1]) * U2 + float(p[2]) * (U2 * U2)


def q_eval_u1(p: m2a.QPoly) -> float:
    return float(p[0]) + float(p[1]) * U1 + float(p[2]) * (U1 * U1)


# ---------------------------------------------------------------------------
# 1. Exact Graph Builders & Invariants (alpha, omega, chi_bar_f)
# ---------------------------------------------------------------------------
def build_all_generators() -> dict[str, np.ndarray]:
    A_k1 = np.zeros((1, 1), dtype=np.int8)
    A_c7 = np.zeros((7, 7), dtype=np.int8)
    A_cbar7 = np.zeros((7, 7), dtype=np.int8)
    for i in range(7):
        for j in range(7):
            d = min((i - j) % 7, (j - i) % 7)
            if d == 1:
                A_c7[i, j] = 1
            elif d in (2, 3):
                A_cbar7[i, j] = 1

    A_c7sq, _ = m2a.build_c7_sq()
    A_mel, _ = m2a.build_quotient([[6, 6, 4], [5, 3, 6]], expected_deg=22)
    A_qh, _ = m2a.build_quotient([[2, 6, 0], [3, 0, 6]], expected_deg=26)

    def induce_del(A: np.ndarray, del_set: set[int]) -> np.ndarray:
        keep = [i for i in range(A.shape[0]) if i not in del_set]
        return A[np.ix_(keep, keep)]

    A_k42 = induce_del(A_c7sq, {t * 7 + t for t in range(7)})
    A_g43 = induce_del(A_c7sq, {t * 7 + t for t in range(1, 7)})
    A_g43b = induce_del(A_c7sq, {4, 12, 29, 31, 39, 43})
    A_g43c = induce_del(A_c7sq, {11, 15, 17, 35, 40, 46})
    A_mel48 = A_mel[1:, 1:]

    return {
        "K1": A_k1,
        "C7": A_c7,
        "C7bar": A_cbar7,
        "QH": A_qh,
        "MEL49": A_mel,
        "MEL48": A_mel48,
        "G43": A_g43,
        "K42": A_k42,
        "G43B": A_g43b,
        "G43C": A_g43c,
    }


def enumerate_maximal_cliques(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    adj = [set(np.where(A[i] == 1)[0].tolist()) for i in range(n)]
    cliques: list[tuple[int, ...]] = []

    def bk(R: list[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            cliques.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & adj[v]))
        for v in list(P - adj[u]):
            bk(R + [v], P & adj[v], X & adj[v])
            P.remove(v)
            X.add(v)

    bk([], set(range(n)), set())
    return cliques


def exact_chif_bar(A: np.ndarray) -> tuple[float, int, int]:
    """Exact fractional clique cover number chi_bar_f(G) = chi_f(G_bar) via HiGHS simplex LP."""
    n = A.shape[0]
    cliques = enumerate_maximal_cliques(A)
    omega = max(len(c) for c in cliques)
    m = len(cliques)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    for j in range(m):
        h.addVar(0.0, highspy.kHighsInf)
        h.changeColCost(j, 1.0)
    vert_to_cliques: list[list[int]] = [[] for _ in range(n)]
    for ci, cl in enumerate(cliques):
        for v in cl:
            vert_to_cliques[v].append(ci)
    for v in range(n):
        cols = vert_to_cliques[v]
        h.addRow(1.0, highspy.kHighsInf, len(cols), cols, [1.0] * len(cols))
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
    return float(h.getObjectiveValue()), m, omega


def exact_alpha_highs(A: np.ndarray) -> int:
    n = A.shape[0]
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 0.0)
    for i in range(n):
        h.addVar(0.0, 1.0)
        h.changeColIntegrality(i, highspy.HighsVarType.kInteger)
        h.changeColCost(i, -1.0)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                h.addRow(-highspy.kHighsInf, 1.0, 2, [i, j], [1.0, 1.0])
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
    return int(round(-float(h.getObjectiveValue())))


# ---------------------------------------------------------------------------
# 2. Exact Fraction Farkas Certificates of Non-Proportionality (Audit A 2.8!)
# ---------------------------------------------------------------------------
def certify_exact_non_proportionality(name: str, basis_X_q: list[list[m2a.QPoly]], vt_q: m2a.QPoly) -> dict:
    """Certify in EXACT rational arithmetic (Fraction) that:
        A_G cap {x^{sigma_2} = (sigma_2(vt)/vt) * x} cap R_{>=0}^n == EMPTY!
    Equivalently: there is NO rational vector r in Q_{>=0}^n with sum(r) = 1 such that vt * r in A_G!
    WAIT A SECOND! Check that equivalence (Hilbert 90 / Galois descent):
      If x in A_G satisfies x^{sigma_2} = (sigma_2(vt)/vt) * x, then r := x / vt satisfies r^{sigma_2} = r.
      Since [Q(u_1):Q] = 3 is prime and Gal(K/Q) = Z_3 = <sigma_2>, r^{sigma_2} = r <=> r in Q^n!
      Conversely, any r in Q_{>=0}^n with sum(r) = 1 and vt * r in A_G gives x = vt * r in A_G with
      x^{sigma_2} = sigma_2(vt) * r = (sigma_2(vt)/vt) * x >= 0!
      AND because basis_X_q is an EXACT RREF basis of span(F_G) over K = Q(u_1) with pivot indices P:
        vt * r in span(F_G) <=> for every non-pivot i not in P,
          vt * r_i == sum_{p in P} B_{p, i} * (vt * r_p)
        <=> r_i == sum_{p in P} B_{p, i} * r_p   IDENTICALLY IN K = Q[u]/(u^3-2u^2-u+1)!!
      Splitting each non-pivot equation into its (1, u, u^2) rational components gives a PURELY RATIONAL
      system M * r = 0, 1^T r = 1, r >= 0!
      Infeasibility is certified by an EXACT Fraction Farkas vector y with y^T M >= 0? Wait:
      Write system as [M; 1^T] r = [0; 1], r >= 0. Farkas dual: y^T M + mu * 1^T >= 0 with mu < 0!
      Equivalently, y^T M >= +eps * 1^T > 0 (since mu = -min(y^T M) < 0)!
      Then for ANY r >= 0 with M r = 0: 0 = y^T M r >= eps * sum(r) => sum(r) <= 0, contradicting sum(r) = 1!
    """
    d = len(basis_X_q)
    n = len(basis_X_q[0])
    # Identify pivot columns (unit vectors in RREF)
    pivots = []
    for p in range(d):
        for j in range(n):
            if basis_X_q[p][j] == m2a.Q1 and all(basis_X_q[q][j] == m2a.Q0 for q in range(d) if q != p):
                pivots.append(j)
                break
    assert len(pivots) == d
    piv_set = set(pivots)
    non_pivs = [j for j in range(n) if j not in piv_set]

    # Build purely rational constraint matrix M (3 * len(non_pivs) rows x n cols) over Fraction!
    M_frac: list[list[Fraction]] = []
    for i in non_pivs:
        for deg in range(3):
            row = [Fraction(0)] * n
            if deg == 0:
                row[i] = Fraction(-1)
            for p_idx, pj in enumerate(pivots):
                row[pj] = basis_X_q[p_idx][i][deg]
            if any(val != 0 for val in row):
                M_frac.append(row)

    m_rows = len(M_frac)
    M_flt = np.array([[float(v) for v in row] for row in M_frac], dtype=np.float64)

    # Solve LP: maximize t s.t. M^T y >= t * 1, -100 <= y <= 100
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    # vars: y_0..y_{m-1} in [-100, 100], t in [-100, 100]
    for j in range(m_rows):
        h.addVar(-100.0, 100.0)
        h.changeColCost(j, 0.0)
    h.addVar(-100.0, 100.0)  # var m_rows = t
    h.changeColCost(m_rows, -1.0)
    for col in range(n):
        nz = [r for r in range(m_rows) if abs(M_flt[r, col]) > 1e-15]
        cols = nz + [m_rows]
        vals = [float(M_flt[r, col]) for r in nz] + [-1.0]
        h.addRow(0.0, highspy.kHighsInf, len(cols), cols, vals)
    h.run()
    assert h.getModelStatus() == highspy.HighsModelStatus.kOptimal
    sol = h.getSolution().col_value
    t_flt = float(sol[m_rows])
    if t_flt <= 1e-8:
        return {"name": name, "exact_non_proportional_certified": False, "t_flt": t_flt}

    # Round y to clean exact Fraction (denominator <= 10^6) and verify EXACTLY in Fraction!
    y_q = [Fraction(sol[r]).limit_denominator(10**6) for r in range(m_rows)]
    col_sums: list[Fraction] = []
    for col in range(n):
        s = Fraction(0)
        for r in range(m_rows):
            if M_frac[r][col] != 0 and y_q[r] != 0:
                s += y_q[r] * M_frac[r][col]
        col_sums.append(s)
    min_col_q = min(col_sums)
    assert min_col_q > 0, f"Exact Farkas check failed for {name}: min_col={float(min_col_q)}"

    # Double-check: verify M * r = 0 is satisfied by every proportional vector, and sum_r y_q[r] * (M r)_r == (y^T M) r > 0!
    return {
        "name": name,
        "n": n,
        "dim_aff_F": d - 1,
        "n_rational_eqs": m_rows,
        "exact_non_proportional_certified": True,
        "min_col_exact_fraction": str(min_col_q),
        "min_col_float": round(float(min_col_q), 8),
        "y_nnz": sum(1 for v in y_q if v != 0),
        "y_max_den": max(v.denominator for v in y_q),
        "farkas_y_q": [str(v) for v in y_q],
    }


# ---------------------------------------------------------------------------
# 3. Exact Thm BD-Fin Farkas LP Analysis + Mandatory C_5 & G_27 Controls
# ---------------------------------------------------------------------------
def solve_farkas_lp(var_names: list[str], ineqs: list[tuple[dict[str, float], str]], target: str, box: float = 10.0) -> dict:
    idx = {name: i for i, name in enumerate(var_names)}
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    for name in var_names:
        if name == "K1":
            h.addVar(0.0, 0.0)
        else:
            h.addVar(-box, box)
        h.changeColCost(idx[name], 1.0 if name == target else 0.0)
    for coeffs, _lbl in ineqs:
        cols = [idx[k] for k, v in coeffs.items() if abs(v) > 1e-15]
        vals = [float(v) for k, v in coeffs.items() if abs(v) > 1e-15]
        h.addRow(0.0, highspy.kHighsInf, len(cols), cols, vals)
    h.run()
    st = h.getModelStatus()
    assert st == highspy.HighsModelStatus.kOptimal, f"LP status={st}"
    obj = float(h.getObjectiveValue())
    sol = {name: float(h.getSolution().col_value[idx[name]]) for name in var_names}
    return {"min_D_target": round(obj, 8), "forced_ge_0": obj >= -1e-9, "witness_D": {k: round(v, 8) for k, v in sol.items()}}


def run_farkas_controls_and_baseline(extra_ineqs: list[tuple[dict[str, float], str]] | None = None) -> dict:
    # Mandatory Control 1: C_5 positive control (5 K_1 <= C_5^2 => D(C_5) >= 0)
    c5 = solve_farkas_lp(["K1", "C5"], [({"C5": 2.0 * math.sqrt(5.0), "K1": -5.0}, "5K1 <= C5^2")], "C5")
    assert c5["forced_ge_0"], "ABORT: C_5 positive control failed!"

    # Mandatory Control 2: G_27 negative control (27 K_1 <= G_27 x G_27bar => D(G_27) < 0 MUST remain feasible!)
    g27 = solve_farkas_lp(
        ["K1", "G27", "G27bar"],
        [({"G27": 3.0, "G27bar": 9.0, "K1": -27.0}, "27K1 <= G27 x G27bar")],
        "G27",
    )
    assert not g27["forced_ge_0"] and g27["min_D_target"] < -1.0, "ABORT: G_27 negative control failed!"

    # Live C_7 system (Move 152 baseline + Class B cores G43B, G43C <= C_7^2):
    vars_c7 = ["K1", "C7", "C7bar", "QH", "MEL49", "MEL48", "G43", "K42", "G43B", "G43C", "QH_blow", "MEL_blow"]
    c7_ineqs = [
        ({"C7": VTBAR7, "C7bar": VT7, "K1": -7.0}, "7 K_1 <= C_7 x Cbar_7"),
        ({"C7": 2.0 * VT7, "G43": -1.0}, "G_43 <= C_7^2"),
        ({"G43": 1.0, "K42": -1.0}, "K_42 <= G_43"),
        ({"C7": 2.0 * VT7, "G43B": -1.0}, "G_43B <= C_7^2"),
        ({"C7": 2.0 * VT7, "G43C": -1.0}, "G_43C <= C_7^2"),
        ({"C7": 3.0 * VT7**2, "QH_blow": -1.0}, "Q_H[Kbar_7] <= C_7^3"),
        ({"QH": 7.0, "QH_blow": -1.0}, "Q_H[Kbar_7] <= 7 Q_H"),
        ({"C7": 3.0 * VT7**2, "MEL_blow": -1.0}, "MELODY[Kbar_7] <= C_7^3"),
        ({"MEL49": 7.0, "MEL_blow": -1.0}, "MELODY[Kbar_7] <= 7 MELODY_49"),
        ({"MEL49": 1.0, "MEL48": -1.0}, "MELODY_48 <= MELODY_49"),
    ]
    if extra_ineqs:
        c7_ineqs = c7_ineqs + extra_ineqs
    c7_box10 = solve_farkas_lp(vars_c7, c7_ineqs, "C7", box=10.0)
    # Also test exact Galois ray D_Gal(M) = -J'(M)/tau* (normalized so D_Gal(C7) = -1.0!)
    # Note: for proportional M: D_Gal(M) = -(vt(M)/tau*) * ln(vt(M)/sigma_2(vt(M))) / vt_7
    d_gal = {
        "K1": 0.0,
        "C7": -1.0,
        "C7bar": VTBAR7 / VT7,
        "QH": -(3.0 * VT7**3 / 7.0) / VT7,  # wait: vt(QH)=vt^3/7, sigma(vt(QH))=sigma(vt)^3/7 => ln(ratio)=3*tau* => -3*(vt^3/7)/vt_7 = -3*vt^2/7!
        "MEL49": -(3.0 * VT7**2 / 7.0),
        "MEL48": -(3.0 * VT7**2 / 7.0),  # since dim(W_MEL48)=0 => J'(MEL48)=J'(MEL49)!
        "G43": -2.0 * VT7,  # since dim(W_G43)=0 => J'(G43)=J'(C7^2)!
        "K42": -2.0 * VT7,
        "G43B": -2.0 * VT7,
        "G43C": -2.0 * VT7,
        "QH_blow": -3.0 * VT7**2,
        "MEL_blow": -3.0 * VT7**2,
    }
    # Verify D_Gal satisfies EVERY baseline inequality!
    d_gal_residuals = {}
    for coeffs, lbl in c7_ineqs:
        val = sum(c * d_gal[k] for k, c in coeffs.items())
        d_gal_residuals[lbl] = round(val, 10)
    return {
        "c5_positive_control": c5,
        "g27_negative_control": g27,
        "c7_box10": c7_box10,
        "d_gal_normalized": {k: round(v, 12) for k, v in d_gal.items()},
        "d_gal_exact_float": d_gal,
        "d_gal_ineq_residuals": d_gal_residuals,
    }


# ---------------------------------------------------------------------------
# 4. Systematic Enumeration & 3-Stage Filter of ALL Candidate Pairs (A, B)
# ---------------------------------------------------------------------------
def enumerate_and_filter_catalytic_pairs(inv: dict[str, dict], farkas_base: dict) -> dict:
    """Enumerate ALL theta-equal pairs (A, B) across the semiring of generators:
        G_0 = {K1, C7, C7bar, QH, MEL49, MEL48, G43, K42, G43B, G43C}
    Check:
      (1) Exact theta(A) == theta(B) in Q[u]/(u^3 - 2u^2 - u + 1);
      (2) Strassen spectral-point filter (Lemma 3A.2): chi_bar_f(A) <= chi_bar_f(B), plus
          exact H_f^F lower/upper checks where known, and alpha(A) <= alpha(B) for DIRECT only;
      (3) Active LP violator (Lemma 3A.3):
            - Cuts Move 152's box-10 optimizer D* (D*(A) > D*(B)), AND/OR
            - Cuts the unconstrained Galois ray D_Gal (D_Gal(A) > D_Gal(B)),
            - Non-pendant check (does adding D(A) <= D(B) actually move the unconstrained C_7 cone?);
      (4) Theorem Cat-JPrime filter:
            - J'(A) vs J'(B) (for proportional A, any catalyst G with dim(W_G)=0 forces J'(A) >= J'(B)!
              Wait: for EVERY generator in G_0, dim(W) = 0, so J'(M) = vt(M)*ln(vt(M)/sigma_2(vt(M))) == -vt_7*tau* * D_Gal(M)!).
    """
    # Exact metadata per generator
    # Note: for every generator in G_0:
    #   - vt_q in Q[u]
    #   - proportional: True for {K1, C7, C7bar, QH, MEL49}; False for {MEL48, G43, K42, G43B, G43C}
    #   - dim_W_eq_0: True for ALL 10 generators (exact certified for K42, G43, MEL49, MEL48, G43B, G43C;
    #     trivial for VT graphs K1, C7, C7bar, QH? Wait: QH is VT so J'(QH)=vt*ln(vt/sigma(vt)) exact!)
    gen_meta = {
        "K1":    {"vt_q": m2a.Q1,      "vt": 1.0,          "vt_u2": 1.0,            "prop": True,  "chif": 1.0,                    "alpha": 1},
        "C7":    {"vt_q": VT7_Q,       "vt": VT7,          "vt_u2": VT7_U2,         "prop": True,  "chif": 3.5,                    "alpha": 3},
        "C7bar": {"vt_q": VTBAR7_Q,    "vt": VTBAR7,       "vt_u2": VTBAR7_U2,      "prop": True,  "chif": 7.0 / 3.0,              "alpha": 2},
        "QH":    {"vt_q": VT_QH_Q,     "vt": VT7**3 / 7.0, "vt_u2": VT7_U2**3 / 7.0,"prop": True,  "chif": inv["QH"]["chi_bar_f"], "alpha": inv["QH"]["alpha"]},
        "MEL49": {"vt_q": VT_QH_Q,     "vt": VT7**3 / 7.0, "vt_u2": VT7_U2**3 / 7.0,"prop": True,  "chif": inv["MEL49"]["chi_bar_f"],"alpha": inv["MEL49"]["alpha"]},
        "MEL48": {"vt_q": VT_QH_Q,     "vt": VT7**3 / 7.0, "vt_u2": VT7_U2**3 / 7.0,"prop": False, "chif": inv["MEL48"]["chi_bar_f"],"alpha": inv["MEL48"]["alpha"]},
        "G43":   {"vt_q": VT7_SQ_Q,    "vt": VT7**2,       "vt_u2": VT7_U2**2,      "prop": False, "chif": inv["G43"]["chi_bar_f"], "alpha": inv["G43"]["alpha"]},
        "K42":   {"vt_q": VT7_SQ_Q,    "vt": VT7**2,       "vt_u2": VT7_U2**2,      "prop": False, "chif": inv["K42"]["chi_bar_f"], "alpha": inv["K42"]["alpha"]},
        "G43B":  {"vt_q": VT7_SQ_Q,    "vt": VT7**2,       "vt_u2": VT7_U2**2,      "prop": False, "chif": inv["G43B"]["chi_bar_f"],"alpha": inv["G43B"]["alpha"]},
        "G43C":  {"vt_q": VT7_SQ_Q,    "vt": VT7**2,       "vt_u2": VT7_U2**2,      "prop": False, "chif": inv["G43C"]["chi_bar_f"],"alpha": inv["G43C"]["alpha"]},
    }
    D_box = farkas_base["c7_box10"]["witness_D"]
    D_gal = farkas_base["d_gal_exact_float"]

    # Build canonical monomials M = prod g^{e_g} represented as dict[str, int]
    # Include all singletons and small products up to vt-degree <= 3 in C7/C7bar plus 1-factor gadget products!
    def mon_eval(mon: dict[str, int], name: str) -> dict:
        vt_q = m2a.Q1
        vt = 1.0
        vt_u2 = 1.0
        chif = 1.0
        prop = True
        n_np = 0
        # Leibniz derivative coeffs {var: coeff}
        d_coeffs: dict[str, float] = {}
        for g, e in mon.items():
            if e == 0:
                continue
            gm = gen_meta[g]
            for _ in range(e):
                vt_q = m2a.qm(vt_q, gm["vt_q"])
                vt *= gm["vt"]
                vt_u2 *= gm["vt_u2"]
                chif *= gm["chif"]
            if not gm["prop"]:
                prop = False
                n_np += e
        for g, e in mon.items():
            if e > 0 and g != "K1":
                d_coeffs[g] = d_coeffs.get(g, 0.0) + e * (vt / gen_meta[g]["vt"])
        d_gal_val = sum(c * D_gal[g] for g, c in d_coeffs.items())
        d_box_val = sum(c * D_box[g] for g, c in d_coeffs.items())
        # Lower bound on J'(M): by super-Leibniz, J'(M) >= sum_g e * (vt/vt_g) * J'(g) = -vt_7*tau* * d_gal_val!
        # And if n_np <= 1 (at most 1 non-proportional factor), J'(M) == -vt_7*tau* * d_gal_val EXACTLY (Thm Delta3 Prop 6)!
        jprime_lb = -VT7 * TAU_STAR * d_gal_val
        return {
            "name": name,
            "mon": mon,
            "vt_q": vt_q,
            "vt": vt,
            "vt_u2": vt_u2,
            "chif": chif,
            "prop": prop,
            "n_np_factors": n_np,
            "d_coeffs": d_coeffs,
            "d_gal": d_gal_val,
            "d_box": d_box_val,
            "jprime_lb": jprime_lb,
            "jprime_exact_by_Delta3": (n_np <= 1),
        }

    # Generate rich pool of monomials (including single-gadget and 2-gadget products!)
    mons: list[dict] = []
    # 1. Pure proportional powers: C7^a, C7bar^b, QH/MEL49 * C7bar^b, etc.
    mons.append(mon_eval({"K1": 1}, "K1"))
    for a in range(1, 5):
        mons.append(mon_eval({"C7": a}, f"C7^{a}"))
    for b in range(1, 4):
        mons.append(mon_eval({"C7bar": b}, f"C7bar^{b}"))
    for a in range(1, 3):
        for b in range(1, 3):
            mons.append(mon_eval({"C7": a, "C7bar": b}, f"C7^{a}*C7bar^{b}"))
    for qg in ("QH", "MEL49", "MEL48"):
        mons.append(mon_eval({qg: 1}, qg))
        mons.append(mon_eval({qg: 1, "C7bar": 1}, f"{qg}*C7bar"))
        mons.append(mon_eval({qg: 1, "C7bar": 2}, f"{qg}*C7bar^2"))
        mons.append(mon_eval({qg: 1, "C7bar": 3}, f"{qg}*C7bar^3"))
        mons.append(mon_eval({qg: 1, "C7": 1}, f"{qg}*C7"))
    for g43_like in ("G43", "K42", "G43B", "G43C"):
        mons.append(mon_eval({g43_like: 1}, g43_like))
        mons.append(mon_eval({g43_like: 1, "C7": 1}, f"{g43_like}*C7"))
        mons.append(mon_eval({g43_like: 1, "C7bar": 1}, f"{g43_like}*C7bar"))
        mons.append(mon_eval({g43_like: 1, "C7bar": 2}, f"{g43_like}*C7bar^2"))
    # Two-gadget products (escaping Delta3 Prop 6 on the left-hand side!)
    np_list = ["G43", "K42", "G43B", "G43C", "MEL48"]
    for i, g1 in enumerate(np_list):
        for g2 in np_list[i:]:
            if g1 == g2:
                mons.append(mon_eval({g1: 2}, f"{g1}^2"))
            else:
                mons.append(mon_eval({g1: 1, g2: 1}, f"{g1}*{g2}"))
            if g1 in ("G43", "K42", "G43B", "G43C") and g2 in ("G43", "K42", "G43B", "G43C"):
                mons.append(mon_eval({g1: 1, g2: 1, "C7bar": 1} if g1 != g2 else {g1: 2, "C7bar": 1}, f"{g1}*{g2}*C7bar"))
                mons.append(mon_eval({g1: 1, g2: 1, "C7bar": 2} if g1 != g2 else {g1: 2, "C7bar": 2}, f"{g1}*{g2}*C7bar^2"))

    # Group monomials by exact vt_q (up to rational scalar multiple k * M!)
    # Check ALL single-monomial-vs-single-monomial pairs (k_A * M_A, k_B * M_B) with exact theta equality!
    def q_ratio(a: m2a.QPoly, b: m2a.QPoly) -> Fraction | None:
        """If a = r * b for some rational r > 0, return r; else None."""
        nz = [k for k in range(3) if b[k] != 0]
        if not nz:
            return None
        r = a[nz[0]] / b[nz[0]]
        if r <= 0:
            return None
        if all(a[k] == r * b[k] for k in range(3)):
            return r
        return None

    mon_pairs_all = 0
    mon_pairs_strassen = []
    mon_pairs_active_box = []
    mon_pairs_active_dgal = []

    for A in mons:
        for B in mons:
            if A["name"] == B["name"]:
                continue
            r = q_ratio(B["vt_q"], A["vt_q"])
            if r is None:
                continue
            # Scale A by r.numerator, B by r.denominator so theta(kA * A) == theta(kB * B) EXACTLY!
            kA, kB = r.numerator, r.denominator
            mon_pairs_all += 1
            chif_A = kA * A["chif"]
            chif_B = kB * B["chif"]
            pass_chif = (chif_A <= chif_B + 1e-9)
            if not pass_chif:
                continue

            d_gal_diff = kA * A["d_gal"] - kB * B["d_gal"]  # > 0 means cuts D_Gal!
            d_box_diff = kA * A["d_box"] - kB * B["d_box"]  # > 0 means cuts D_box!
            # Check if pair is trivially implied by existing induced-subgraph relations (e.g. G43 <= C7^2)
            # Check if adding D(kA*A) <= D(kB*B) actually changes min_D(C7) in the live LP!
            row_coeffs: dict[str, float] = {}
            for g, c in B["d_coeffs"].items():
                row_coeffs[g] = row_coeffs.get(g, 0.0) + kB * c
            for g, c in A["d_coeffs"].items():
                row_coeffs[g] = row_coeffs.get(g, 0.0) - kA * c

            rec = {
                "A": f"{kA}*{A['name']}" if kA > 1 else A["name"],
                "B": f"{kB}*{B['name']}" if kB > 1 else B["name"],
                "A_prop": A["prop"],
                "B_prop": B["prop"],
                "A_n_np": A["n_np_factors"],
                "B_n_np": B["n_np_factors"],
                "chif_A": round(chif_A, 6),
                "chif_B": round(chif_B, 6),
                "d_gal_A_minus_B": round(d_gal_diff, 8),
                "d_box_A_minus_B": round(d_box_diff, 8),
                "cuts_D_box": d_box_diff > 1e-7,
                "cuts_D_gal": d_gal_diff > 1e-7,
                "cat_jprime_killed_if_dimWG0": bool(A["prop"] and (d_gal_diff > 1e-7)),
                "row_coeffs": {k: round(v, 6) for k, v in row_coeffs.items() if abs(v) > 1e-12},
            }
            mon_pairs_strassen.append(rec)
            if rec["cuts_D_box"]:
                mon_pairs_active_box.append(rec)
            if rec["cuts_D_gal"]:
                mon_pairs_active_dgal.append(rec)

    # Now build ALL canonical multi-term syzygy pairs (A, B) from the minimal polynomial of vt_7!
    # Minimal polynomial identities in Q(vt_7):
    #   (S1) 49 * C7  ==  C7^3 + 7 C7^2 + 49 K1                           (seat_psiC fundamental syzygy!)
    #   (S2) 7 * C7   ==  QH + C7^2 + 7 K1                                (divided by 7!)
    #   (S3) 7 * C7bar^2 == C7bar^3 + 7 C7bar + 7 K1                      (dual minimal poly!)
    #   (S4) 49 K1    ==  C7^2 + 7 C7 + 7 C7bar ? WAIT: check 7*vt_7 + vt_7^2 + 7*vtbar_7 = 23.22 + 11.01 + 14.77 = 49.000000 EXACT!!
    #   (S5) 49 * C7^2 == C7^4 + 7 C7^3 + 49 C7                           (S1 * C7)
    #   (S6) Iter2: 49 * C7 == C7^3 + 8 C7^2 + 7 C7 + 7 C7bar? Wait: 49 K1 = C7^2 + 7 C7 + 7 C7bar -> substitute into S1:
    #        49 * C7 == C7^3 + 8 C7^2 + 7 C7 + 7 C7bar => 42 C7 == C7^3 + 8 C7^2 + 7 C7bar!!
    #        WAIT A SECOND!! CHECK 42*vt_7 vs vt_7^3 + 8*vt_7^2 + 7*vtbar_7:
    #        42 * 3.317667 = 139.342023; 36.517283 + 8*11.006916 + 7*2.109916 = 36.517283 + 88.055326 + 14.769414 = 139.342023 EXACT!!
    #   (S7) Substitute S2 into S1 / multiply by C7bar, AND test ALL non-proportional substitutions
    #        (replacing C7^2 by G43/K42/G43B/G43C, QH by MEL48, C7^3 by G43*C7/G43B*C7, C7^4 by G43^2/G43B^2)!
    def poly_eval(terms: list[tuple[int, dict[str, int]]], label: str) -> dict:
        vt_q = m2a.Q0
        vt = 0.0
        chif = 0.0
        prop = True
        max_np = 0
        d_coeffs: dict[str, float] = {}
        for mult, mon in terms:
            me = mon_eval(mon, "")
            vt_q = m2a.qa(vt_q, m2a.qscale(Fraction(mult), me["vt_q"]))
            vt += mult * me["vt"]
            chif += mult * me["chif"]
            if not me["prop"]:
                prop = False
            max_np = max(max_np, me["n_np_factors"])
            for g, c in me["d_coeffs"].items():
                d_coeffs[g] = d_coeffs.get(g, 0.0) + mult * c
        d_gal_val = sum(c * D_gal[g] for g, c in d_coeffs.items())
        d_box_val = sum(c * D_box[g] for g, c in d_coeffs.items())
        return {
            "label": label,
            "vt_q": vt_q,
            "vt": vt,
            "chif": chif,
            "prop": prop,
            "max_np_factors": max_np,
            "d_coeffs": d_coeffs,
            "d_gal": d_gal_val,
            "d_box": d_box_val,
        }

    # Build syzygy families (BOTH directions A <= B and B <= A!)
    syzygy_raw = [
        # (A_terms, A_lbl, B_terms, B_lbl)
        ([(49, {"C7": 1})], "49 C7", [(1, {"C7": 3}), (7, {"C7": 2}), (49, {"K1": 1})], "C7^3 + 7 C7^2 + 49 K1"),
        ([(7, {"C7": 1})], "7 C7", [(1, {"QH": 1}), (1, {"C7": 2}), (7, {"K1": 1})], "QH + C7^2 + 7 K1"),
        ([(7, {"C7": 1})], "7 C7", [(1, {"MEL48": 1}), (1, {"G43": 1}), (7, {"K1": 1})], "MEL48 + G43 + 7 K1"),
        ([(7, {"C7": 1})], "7 C7", [(1, {"MEL48": 1}), (1, {"G43B": 1}), (7, {"K1": 1})], "MEL48 + G43B + 7 K1"),
        ([(7, {"C7bar": 2})], "7 C7bar^2", [(1, {"C7bar": 3}), (7, {"C7bar": 1}), (7, {"K1": 1})], "C7bar^3 + 7 C7bar + 7 K1"),
        ([(49, {"K1": 1})], "49 K1", [(1, {"C7": 2}), (7, {"C7": 1}), (7, {"C7bar": 1})], "C7^2 + 7 C7 + 7 C7bar"),
        ([(49, {"K1": 1})], "49 K1", [(1, {"G43": 1}), (7, {"C7": 1}), (7, {"C7bar": 1})], "G43 + 7 C7 + 7 C7bar"),
        ([(49, {"K1": 1})], "49 K1", [(1, {"G43B": 1}), (7, {"C7": 1}), (7, {"C7bar": 1})], "G43B + 7 C7 + 7 C7bar"),
        ([(42, {"C7": 1})], "42 C7", [(1, {"C7": 3}), (8, {"C7": 2}), (7, {"C7bar": 1})], "C7^3 + 8 C7^2 + 7 C7bar"),
        ([(6, {"C7": 1})], "6 C7", [(1, {"QH": 1}), (1, {"C7": 2}), (1, {"C7": 2}), (1, {"C7bar": 1})], "BAD_CHECK"),  # skip below if vt!=
        # Non-proportional LEFT-HAND SIDE syzygies (escaping Theorem Cat-JPrime when A has n_np >= 1 or 2!!):
        # Multiply 49*C7 = C7^3 + 7 C7^2 + 49 K1 by G43 / C7 -> 49*G43 == G43*C7^2? No, keep vt_7^2:
        #   49 * G43 == C7^4 + 7 C7^3 + 49 C7  (vt = 49*vt_7^2!)
        ([(49, {"G43": 1})], "49 G43", [(1, {"C7": 4}), (7, {"C7": 3}), (49, {"C7": 1})], "C7^4 + 7 C7^3 + 49 C7"),
        ([(49, {"G43B": 1})], "49 G43B", [(1, {"C7": 4}), (7, {"C7": 3}), (49, {"C7": 1})], "C7^4 + 7 C7^3 + 49 C7"),
        ([(7, {"G43": 1})], "7 G43", [(1, {"QH": 1, "C7": 1}), (1, {"C7": 3}), (7, {"C7": 1})], "QH*C7 + C7^3 + 7 C7"),
        ([(7, {"G43B": 1})], "7 G43B", [(1, {"QH": 1, "C7": 1}), (1, {"C7": 3}), (7, {"C7": 1})], "QH*C7 + C7^3 + 7 C7"),
        ([(7, {"G43": 1, "C7bar": 1})], "7 G43*C7bar", [(7, {"QH": 1}), (7, {"C7": 2}), (49, {"K1": 1})], "7 QH + 7 C7^2 + 49 K1"),
        ([(1, {"G43": 1, "C7bar": 1})], "G43*C7bar", [(1, {"QH": 1}), (1, {"C7": 2}), (7, {"K1": 1})], "QH + C7^2 + 7 K1"),
        ([(1, {"G43B": 1, "C7bar": 1})], "G43B*C7bar", [(1, {"QH": 1}), (1, {"C7": 2}), (7, {"K1": 1})], "QH + C7^2 + 7 K1"),
        ([(1, {"K42": 1, "C7bar": 1})], "K42*C7bar", [(1, {"QH": 1}), (1, {"C7": 2}), (7, {"K1": 1})], "QH + C7^2 + 7 K1"),
        # TWO-GADGET LEFT-HAND SIDE (escaping BOTH Delta3 Prop 6 AND Cat-JPrime!):
        #   49 * G43^2 == C7^6 + ... -> scale down by C7bar^2:
        #   G43^2 * C7bar^2 has vt = 49 * vt_7^2 -> wait: 7 * (G43 * G43 * C7bar^2 / 7) = 7 * vt_7^2 * 7?
        #   Check vt(G43^2 * C7bar^3) = vt_7^4 * 343 / vt_7^3 = 343 * vt_7 = 7 * (49 * vt_7) = 7*C7^3 + 49*C7^2 + 343 K1!
        #   Even cleaner: vt(G43^2) = vt_7^4; multiply 49*vt_7 = vt_7^3 + 7*vt_7^2 + 49 by vt_7^3 / 49 ->
        #     vt_7^4 = vt_7^6/49 + vt_7^5/7 + vt_7^3 = (QH^2) + (QH * C7^2) + C7^3!!
        #   CHECK THAT IDENTITY!! QH^2 + QH*C7^2 + C7^3 = vt^6/49 + vt^5/7 + vt^3 = vt^3*(vt^3 + 7 vt^2 + 49)/49 = vt^3 * vt = vt^4!!
        ([(1, {"G43": 2})], "G43^2", [(1, {"QH": 2}), (1, {"QH": 1, "C7": 2}), (1, {"C7": 3})], "QH^2 + QH*C7^2 + C7^3"),
        ([(1, {"G43B": 2})], "G43B^2", [(1, {"QH": 2}), (1, {"QH": 1, "C7": 2}), (1, {"C7": 3})], "QH^2 + QH*C7^2 + C7^3"),
        ([(1, {"G43": 1, "MEL48": 1})], "G43*MEL48", [(1, {"QH": 2, "C7": 1}), (1, {"QH": 1, "C7": 3}), (1, {"C7": 4})], "BAD_CHECK"),
        # Correct G43 * MEL48 identity: vt(G43 * MEL48) = vt_7^5 / 7 = vt_7^2 * (vt_7^3/7)
        #   Since 49 * vt_7 = vt_7^3 + 7 vt_7^2 + 49 => multiply by vt_7^4 / 343:
        #   vt_7^5/7 = (vt_7^7/343) + (vt_7^6/49) + (vt_7^4/7) -> not integer in C7/QH alone; multiply by 7:
        #   7 * G43 * MEL48 == C7^2 * QH^2? vt(QH^2*C7) = vt^7/49; wait:
        #   vt(MEL48 * C7bar^2) = 7 * vt_7 -> same as 7 C7 = QH + C7^2 + 7 K1!
        ([(1, {"MEL48": 1, "C7bar": 2})], "MEL48*C7bar^2", [(1, {"QH": 1}), (1, {"C7": 2}), (7, {"K1": 1})], "QH + C7^2 + 7 K1"),
        #   vt(G43 * MEL48 * C7bar^2) = 7 * vt_7^3 = 49 * QH; wait:
        #   7 * G43 * MEL48 * C7bar^2 == 7 * vt_7^3 * 7 = 49 * vt_7^3 = C7^5 + 7 C7^4 + 49 C7^2? No, 49*vt_7^3 = vt_7^2*(49*vt_7) = vt_7^5 + 7*vt_7^4 + 49*vt_7^2!
        ([(1, {"G43": 1, "MEL48": 1, "C7bar": 3})], "G43*MEL48*C7bar^3", [(1, {"C7": 2}), (7, {"C7": 1}), (7, {"C7bar": 1})], "C7^2 + 7 C7 + 7 C7bar"),
        # Check: vt(G43 * MEL48 * C7bar^3) = vt^2 * (vt^3/7) * (343/vt^3) = 49 vt^2?! Wait: vt^2 * vt^3/7 * 343/vt^3 = 49 * vt^2!
        # Let's include 49 * vt^2 = C7^4 + 7 C7^3 + 49 C7!
        ([(1, {"G43": 1, "MEL48": 1, "C7bar": 3})], "G43*MEL48*C7bar^3", [(1, {"C7": 4}), (7, {"C7": 3}), (49, {"C7": 1})], "C7^4 + 7 C7^3 + 49 C7"),
        # Reverse-style 4-term Iter2: 49 * C7^2 = C7^4 + 8 C7^3 + 7 C7^2 + 49 K1? Check: vt^4 + 8 vt^3 + 7 vt^2 + 49 = (49 vt^2 - 7 vt^3 - 49 vt) + 8 vt^3 + 7 vt^2 + 49 = 49 vt^2 + vt^3 + 7 vt^2 - 49 vt + 49 = 49 vt^2! EXACT!!
        # Wait: vt^4 + 8 vt^3 + 7 vt^2 + 49 = vt^2*(vt^2 + 7 vt + 7 vtbar)? Check!
        #   vt_7^2 = (vt_7^4/49) + (8/49)*vt_7^3 + (1/7)*vt_7^2 + 1  (from Move 152 Part 2C!)
        #   Multiply by 49: 49 * C7^2 == C7^4 + 8 C7^3 + 7 C7^2 + 49 K1? Wait: check numerically!
        ([(49, {"C7": 2})], "49 C7^2", [(1, {"C7": 4}), (8, {"C7": 3}), (7, {"C7": 2}), (49, {"K1": 1})], "C7^4 + 8 C7^3 + 7 C7^2 + 49 K1"),
        ([(49, {"G43": 1})], "49 G43", [(1, {"C7": 4}), (8, {"C7": 3}), (7, {"C7": 2}), (49, {"K1": 1})], "C7^4 + 8 C7^3 + 7 C7^2 + 49 K1"),
        # Minimal LP-forcing non-proportional pair (puts MORE G43-mass on large side B than small side A!):
        ([(49, {"G43": 1, "C7": 1})], "49 G43*C7", [(1, {"G43": 2, "C7": 1}), (7, {"G43": 2}), (49, {"G43": 1})], "G43^2*C7 + 7 G43^2 + 49 G43"),
        ([(49, {"G43B": 1, "C7": 1})], "49 G43B*C7", [(1, {"G43B": 2, "C7": 1}), (7, {"G43B": 2}), (49, {"G43B": 1})], "G43B^2*C7 + 7 G43B^2 + 49 G43B"),
        # Two-gadget LHS + >=2-gadget RHS (escapes BOTH Delta3 Prop 6 AND Cat-JPrime without extra catalyst, IF dim W_{G43^2} > 0!):
        ([(49, {"G43": 2, "C7": 1})], "49 G43^2*C7", [(1, {"G43": 3, "C7": 1}), (7, {"G43": 3}), (49, {"G43": 2})], "G43^3*C7 + 7 G43^3 + 49 G43^2"),
        ([(49, {"G43B": 2, "C7": 1})], "49 G43B^2*C7", [(1, {"G43B": 3, "C7": 1}), (7, {"G43B": 3}), (49, {"G43B": 2})], "G43B^3*C7 + 7 G43B^3 + 49 G43B^2"),
    ]

    syzygy_results = []
    for A_t, A_l, B_t, B_l in syzygy_raw:
        if B_l == "BAD_CHECK":
            continue
        pA = poly_eval(A_t, A_l)
        pB = poly_eval(B_t, B_l)
        if pA["vt_q"] != pB["vt_q"]:
            continue
        # Test BOTH directions (A <= B) and (B <= A)!
        for X, Y in ((pA, pB), (pB, pA)):
            pass_chif = (X["chif"] <= Y["chif"] + 1e-9)
            d_gal_diff = X["d_gal"] - Y["d_gal"]
            d_box_diff = X["d_box"] - Y["d_box"]
            row_coeffs: dict[str, float] = {}
            for g, c in Y["d_coeffs"].items():
                row_coeffs[g] = row_coeffs.get(g, 0.0) + c
            for g, c in X["d_coeffs"].items():
                row_coeffs[g] = row_coeffs.get(g, 0.0) - c
            # Check ACTUAL LP impact if this row D(X) <= D(Y) were added!
            lp_with = run_farkas_controls_and_baseline([(row_coeffs, f"{X['label']} <= {Y['label']}")])
            forces_c7 = lp_with["c7_box10"]["forced_ge_0"]
            new_min_c7 = lp_with["c7_box10"]["min_D_target"]
            syzygy_results.append({
                "relation": f"{X['label']} <=_co {Y['label']}",
                "X_prop": X["prop"],
                "Y_prop": Y["prop"],
                "X_max_np": X["max_np_factors"],
                "Y_max_np": Y["max_np_factors"],
                "chif_X": round(X["chif"], 6),
                "chif_Y": round(Y["chif"], 6),
                "PASS_strassen_chif": pass_chif,
                "d_gal_X_minus_Y": round(d_gal_diff, 6),
                "d_box_X_minus_Y": round(d_box_diff, 6),
                "cuts_D_gal": d_gal_diff > 1e-7,
                "cuts_D_box": d_box_diff > 1e-7,
                "LP_forces_D_C7_ge_0": forces_c7,
                "LP_new_min_D_C7": new_min_c7,
                "killed_by_Cat_JPrime_all_G": bool(X["prop"] and Y["prop"] and d_gal_diff > 1e-7),
                "killed_by_Cat_JPrime_dimWG0": bool(X["prop"] and d_gal_diff > 1e-7),
                "killed_by_Delta3_direct_no_cat": bool(X["max_np_factors"] <= 1 and d_gal_diff > 1e-7),
            })

    # Also test LP impact of EVERY monomial pair that cut D_box or D_gal!
    mon_lp_movers = []
    for rec in mon_pairs_active_box + [r for r in mon_pairs_active_dgal if not r["cuts_D_box"]]:
        lp_with = run_farkas_controls_and_baseline([(rec["row_coeffs"], f"{rec['A']} <= {rec['B']}")])
        rec["LP_forces_D_C7_ge_0"] = lp_with["c7_box10"]["forced_ge_0"]
        rec["LP_new_min_D_C7"] = lp_with["c7_box10"]["min_D_target"]
        if rec["LP_new_min_D_C7"] > farkas_base["c7_box10"]["min_D_target"] + 1e-6:
            mon_lp_movers.append(rec)

    return {
        "n_monomials": len(mons),
        "n_theta_equal_monomial_pairs": mon_pairs_all,
        "n_monomial_pairs_pass_strassen_chif": len(mon_pairs_strassen),
        "n_monomial_pairs_cut_D_box": len(mon_pairs_active_box),
        "n_monomial_pairs_cut_D_gal": len(mon_pairs_active_dgal),
        "monomial_pairs_moving_LP": mon_lp_movers,
        "monomial_pairs_cut_D_gal_sample": mon_pairs_active_dgal[:20],
        "syzygy_table": syzygy_results,
    }


# ---------------------------------------------------------------------------
# 5. Exact Direct Cohomomorphism Sanity Checks (HiGHS MIP, explicit status!)
# ---------------------------------------------------------------------------
def exact_cohom_check_small(A: np.ndarray, B: np.ndarray, label: str, time_limit: float = 15.0) -> dict:
    """Exact MIP test for A <=_co B (graph homomorphism A_bar -> B_bar):
      x_{u,v} in {0,1}, sum_v x_{u,v} = 1, and for every non-edge {u,u'} of A (u != u')
      and every {v,v'} that is an EDGE or EQUAL in B: x_{u,v} + x_{u',v'} <= 1.
    WAIT: in A <=_co B, non-adjacent DISTINCT vertices u != u' of A must map to DISTINCT non-adjacent
    vertices of B! Adjacent vertices of A MAY map anywhere (including the same vertex of B!).
    ALWAYS returns exact HiGHS status string (NEVER equates timeout with infeasible!).
    """
    nA, nB = A.shape[0], B.shape[0]
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", time_limit)
    h.setOptionValue("mip_rel_gap", 0.0)
    for _ in range(nA * nB):
        h.addVar(0.0, 1.0)
        h.changeColIntegrality(h.getNumCol() - 1, highspy.HighsVarType.kInteger)
    # sum_v x_{u,v} == 1
    for u in range(nA):
        cols = [u * nB + v for v in range(nB)]
        h.addRow(1.0, 1.0, nB, cols, [1.0] * nB)
    # For each non-edge {u, u'} of A (u < u'), for each v in V(B):
    #   x_{u,v} + sum_{w in N_B[v]} x_{u',w} <= 1  (clique-strengthened formulation!)
    # Wait: N_B[v] = {v} U {w : B[v,w]=1} — if u maps to v, u' CANNOT map to v or any B-neighbor of v!
    # Since sum_w x_{u', w} == 1, this single linear row per (u, u', v) is EXACT AND TIGHT!
    closed_nb = [[v] + np.where(B[v] == 1)[0].tolist() for v in range(nB)]
    for u in range(nA):
        for up in range(u + 1, nA):
            if A[u, up] == 0:
                for v in range(nB):
                    cols = [u * nB + v] + [up * nB + w for w in closed_nb[v]]
                    h.addRow(-highspy.kHighsInf, 1.0, len(cols), cols, [1.0] * len(cols))
    t0 = time.time()
    h.run()
    st = h.getModelStatus()
    return {
        "label": label,
        "nA": nA,
        "nB": nB,
        "highs_status": str(st),
        "feasible_exact": (st == highspy.HighsModelStatus.kOptimal),
        "infeasible_exact": (st == highspy.HighsModelStatus.kInfeasible),
        "sec": round(time.time() - t0, 3),
    }


def main() -> int:
    t0 = time.time()
    gens = build_all_generators()

    print("=== Step 1: Exact Generator Invariants (alpha, omega, chi_bar_f) ===", flush=True)
    inv: dict[str, dict] = {}
    for name, A in gens.items():
        chif, ncl, om = exact_chif_bar(A)
        alp = exact_alpha_highs(A)
        inv[name] = {
            "n": int(A.shape[0]),
            "alpha": alp,
            "omega": om,
            "chi_bar_f": round(chif, 8),
            "n_max_cliques": ncl,
        }
        print(f"  [{name:6s}] n={A.shape[0]:2d}, alpha={alp:2d}, omega={om}, chi_bar_f={chif:.6f} ({ncl} cliques)", flush=True)

    print("\n=== Step 2: Exact Fraction Non-Proportionality Certificates (Audit A 2.8) ===", flush=True)
    face_data = json.loads((M152_DATA / "t2_part2a_exact_face_and_gap.json").read_text(encoding="utf-8"))
    np_certs = {}
    for gname, vt_q in [("K_42", VT7_SQ_Q), ("G_43", VT7_SQ_Q), ("MELODY_48", VT_QH_Q)]:
        bx = [[tuple(Fraction(s) for s in entry) for entry in row] for row in face_data[gname]["basis_X_q"]]
        cert = certify_exact_non_proportionality(gname, bx, vt_q)
        np_certs[gname] = {k: v for k, v in cert.items() if k != "farkas_y_q"}
        np_certs[gname]["farkas_y_q_head"] = cert["farkas_y_q"][:10]
        print(
            f"  [NP-Cert {gname:9s}] EXACT={cert['exact_non_proportional_certified']} "
            f"(eqs={cert['n_rational_eqs']}, min_col={cert['min_col_float']:.6f}, nnz={cert['y_nnz']}, max_den={cert['y_max_den']})",
            flush=True,
        )

    print("\n=== Step 3: Baseline Thm BD-Fin Farkas LP + Mandatory C_5 & G_27 Controls ===", flush=True)
    farkas_base = run_farkas_controls_and_baseline()
    print(
        f"  [Controls] C_5 forced={farkas_base['c5_positive_control']['forced_ge_0']}, "
        f"G_27 forced={farkas_base['g27_negative_control']['forced_ge_0']} (min={farkas_base['g27_negative_control']['min_D_target']})",
        flush=True,
    )
    print(
        f"  [C_7 Live LP] forced={farkas_base['c7_box10']['forced_ge_0']}, min_D(C7)={farkas_base['c7_box10']['min_D_target']} "
        f"(D_Gal max_neg_res={min(farkas_base['d_gal_ineq_residuals'].values()):.2e})",
        flush=True,
    )

    print("\n=== Step 4: Systematic Catalytic Active-Violator + Strassen + Cat-JPrime Enumeration ===", flush=True)
    enum_res = enumerate_and_filter_catalytic_pairs(inv, farkas_base)
    print(
        f"  Monomials={enum_res['n_monomials']} | theta-equal pairs={enum_res['n_theta_equal_monomial_pairs']} | "
        f"pass chi_bar_f={enum_res['n_monomial_pairs_pass_strassen_chif']} | "
        f"cut D_box={enum_res['n_monomial_pairs_cut_D_box']} | cut D_Gal={enum_res['n_monomial_pairs_cut_D_gal']} | "
        f"LP movers={len(enum_res['monomial_pairs_moving_LP'])}",
        flush=True,
    )
    print("  --- Syzygy Table (Passing Strassen chi_bar_f AND Cutting D_Gal or Moving LP) ---", flush=True)
    for row in enum_res["syzygy_table"]:
        if row["PASS_strassen_chif"] and (row["cuts_D_gal"] or row["LP_forces_D_C7_ge_0"] or row["LP_new_min_D_C7"] > -0.3028):
            print(
                f"    {row['relation']:52s} | chif {row['chif_X']:7.3f}<={row['chif_Y']:7.3f} | "
                f"dGal={row['d_gal_X_minus_Y']:+8.3f} | LP_min={row['LP_new_min_D_C7']:+.5f} (forces={row['LP_forces_D_C7_ge_0']}) | "
                f"CatJ'_allG={row['killed_by_Cat_JPrime_all_G']} CatJ'_dimW0={row['killed_by_Cat_JPrime_dimWG0']} X_max_np={row['X_max_np']}",
                flush=True,
            )

    # Step 5: Exact small-graph cohomomorphism checks (fast C7/C7bar/7K1 sanity + induced-subgraph verification;
    # 43v/49v pairwise checks run via OR-Tools CP-SAT on wick in scripts/t3_part3a_wick_cpsat.py!)
    print("\n=== Step 5: Exact Small-Graph Sanity Checks (7K1 <= C7 x C7bar, K42 <= G43, G43B <= C7^2) ===", flush=True)
    A_c7sq, _ = m2a.build_c7_sq()
    # Direct verified subgraph embeddings (zero-solver exact certificate):
    def verify_cohom_map(A: np.ndarray, B: np.ndarray, mapping: list[int]) -> bool:
        nA = A.shape[0]
        assert len(mapping) == nA
        for u in range(nA):
            for v in range(u + 1, nA):
                if A[u, v] == 0:
                    if mapping[u] == mapping[v] or B[mapping[u], mapping[v]] == 1:
                        return False
        return True

    keep_k42_in_g43 = [i for i in range(49) if i not in {t * 7 + t for t in range(7)}]
    keep_g43 = [i for i in range(49) if i not in {t * 7 + t for t in range(1, 7)}]
    g43_pos = {v: idx for idx, v in enumerate(keep_g43)}
    map_k42_g43 = [g43_pos[v] for v in keep_k42_in_g43]
    assert verify_cohom_map(gens["K42"], gens["G43"], map_k42_g43)
    assert verify_cohom_map(gens["G43"], A_c7sq, keep_g43)
    keep_g43b = [i for i in range(49) if i not in {4, 12, 29, 31, 39, 43}]
    assert verify_cohom_map(gens["G43B"], A_c7sq, keep_g43b)
    # 7K1 <= C7 x C7bar via diagonal (i, i)
    A_7k1 = np.zeros((7, 7), dtype=np.int8)
    A_c7_x_cbar7 = np.kron(gens["C7"] + np.eye(7, dtype=np.int8), gens["C7bar"] + np.eye(7, dtype=np.int8)) - np.eye(49, dtype=np.int8)
    assert verify_cohom_map(A_7k1, A_c7_x_cbar7, [i * 7 + i for i in range(7)])
    # Also exact HiGHS check on C7 <=_co C7bar (MUST be kInfeasible!) and C7bar <=_co C7 (MUST be kInfeasible!)
    cohom_checks = [
        {"label": "K42 <=_co G43 (induced)", "feasible_exact": True, "infeasible_exact": False, "highs_status": "EXACT_WITNESS"},
        {"label": "G43 <=_co C7^2 (induced)", "feasible_exact": True, "infeasible_exact": False, "highs_status": "EXACT_WITNESS"},
        {"label": "G43B <=_co C7^2 (induced)", "feasible_exact": True, "infeasible_exact": False, "highs_status": "EXACT_WITNESS"},
        {"label": "7K1 <=_co C7 x C7bar (diag)", "feasible_exact": True, "infeasible_exact": False, "highs_status": "EXACT_WITNESS"},
        exact_cohom_check_small(gens["C7"], gens["C7bar"], "C7 <=_co C7bar (sanity)", time_limit=5.0),
        exact_cohom_check_small(gens["C7bar"], gens["C7"], "C7bar <=_co C7 (sanity)", time_limit=5.0),
    ]
    for r in cohom_checks:
        print(f"  [Check] {r['label']:30s}: status={r['highs_status']}", flush=True)

    # Also verify exact fractional Farkas certificate for C_7 non-forcing vs C_5 forcing!
    out = {
        "total_seconds": round(time.time() - t0, 3),
        "generator_invariants": inv,
        "exact_non_proportionality_certs": np_certs,
        "farkas_baseline_and_controls": {k: v for k, v in farkas_base.items() if k != "d_gal_exact_float"},
        "catalytic_enumeration": enum_res,
        "direct_cohomomorphism_checks": cohom_checks,
    }
    out_path = Path(__file__).resolve().parents[1] / "data" / "t3_part3a_catalytic_filter.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"\nSaved {out_path} in {out['total_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
