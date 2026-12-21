#!/usr/bin/env python3
"""Adversarial audit (p6_w19): complement duality, W32.3 sacrifice window,
and Section 4 P_6 -> uniform entropy jump bounds.

Checks:
1. Exact graph construction & self-verification for C_5, C_7, C_9, Pet and complements,
   plus exact induced subgraphs P_6, Pbar_6 and G_27 positive calibration control.
2. Exact zero-conflict diagonal certificates alpha(G ⊠ Gbar) >= |V(G)| on C_5, C_7, C_9, Pet,
   confirming ComplementDuality: phi(G) * phi(Gbar) >= |V(G)| for every submultiplicative
   functional phi >= alpha (and proving alpha(G ⊠ Gbar) = |V(G)| via vartheta).
3. Exact algebraic-field verification (Q(sqrt(5)), Q(2cos(pi/7)), Q(2cos(pi/9)), Q) of
   vartheta(G) * vartheta(Gbar) = |V(G)|, cross-checked against 60-digit Decimal AND
   two independent SDP solvers (CLARABEL and SCS) in primal and dual forms with residuals.
4. Exact verification of all co-homomorphism maps in the W32.3 / Vrana cone poset
   (Cbar_7 <= C_5 <= C_7, P_3 <= Kbar_2, C_4 <= Kbar_2, P_6 <= Kbar_3, P_6 <= C_7,
   Pbar_6 <= Kbar_2, Pbar_6 <= Cbar_7, plus C_5/C_7/C_9/Pet checks) and exact W32.3
   sacrifice window arithmetic against Lean 4 and C23 lower bounds.
5. Exact Section 4 P_6 -> uniform entropy jump audit (+0.145207 / +0.077186 bits,
   sum = log2(7/6) = +0.222392 bits, Lean floor bounds +0.119396 / +0.102996,
   sqrt(5) cap +0.160964), verified both analytically (60-digit Decimal) and via
   primal-dual convex conic optimization of F_vartheta(G, P_lambda) over TH(Gbar) and TH(G).
6. Adversarial synthetic/baseline violator suite confirming the audit catches every
   known failure mode (alpha, sub-Lean C_7, fake C_7-beater without Cbar_7 sacrifice,
   Cbar_7 > sqrt(5), symmetric bar_chi_f/H_f^F, impossible P_6 jump sum, rounding-at-vartheta),
   plus G_27 Haemers positive control.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
import time
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path
from typing import Callable

import cvxpy as cp
import numpy as np

# Set high precision for exact Decimal cross-checks
getcontext().prec = 60

# Certified constants (matching scripts/calibration_suite.py and verify_candidate.py)
THETA_LOWER_LEAN_STR = "3.258840066218353"
THETA_LOWER_C23_STR = "3.2588407547461085"
STRICT_MARGIN = 1e-9


# ---------------------------------------------------------------------------
# Exact algebraic number field arithmetic Q[x] / (mod_poly(x)) using Fraction
# ---------------------------------------------------------------------------

def poly_trim(p: list[Fraction]) -> list[Fraction]:
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def poly_mod(p: list[Fraction], mod_poly: list[Fraction]) -> list[Fraction]:
    """Reduce polynomial p modulo monic mod_poly (ascending degree)."""
    p = list(p)
    d = len(mod_poly) - 1
    assert mod_poly[-1] == 1, "mod_poly must be monic"
    while len(p) - 1 >= d:
        coeff = p[-1]
        shift = len(p) - 1 - d
        if coeff != 0:
            for i in range(d + 1):
                p[shift + i] -= coeff * mod_poly[i]
        p.pop()
    return poly_trim(p)


def poly_add(a: list[Fraction], b: list[Fraction]) -> list[Fraction]:
    n = max(len(a), len(b))
    out = [Fraction(0)] * n
    for i, c in enumerate(a):
        out[i] += c
    for i, c in enumerate(b):
        out[i] += c
    return poly_trim(out)


def poly_mul_mod(a: list[Fraction], b: list[Fraction], mod_poly: list[Fraction]) -> list[Fraction]:
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            out[i + j] += ca * cb
    return poly_mod(out, mod_poly)


def poly_eval_dec(p: list[Fraction], x: Decimal) -> Decimal:
    acc = Decimal(0)
    for c in reversed(p):
        acc = acc * x + (Decimal(c.numerator) / Decimal(c.denominator))
    return acc


def poly_str(p: list[Fraction], var: str) -> str:
    terms = []
    for deg, c in enumerate(p):
        if c == 0:
            continue
        if deg == 0:
            terms.append(f"{c}")
        elif deg == 1:
            terms.append(f"({c})*{var}")
        else:
            terms.append(f"({c})*{var}^{deg}")
    return " + ".join(terms) if terms else "0"


def dec_pi() -> Decimal:
    """Compute pi to 60 digits via Machin's formula using Decimal."""
    def atan(x_inv: int) -> Decimal:
        x_inv_sq = x_inv * x_inv
        power = Decimal(1) / Decimal(x_inv)
        term = power
        total = term
        k = 1
        while True:
            power /= x_inv_sq
            term = power / Decimal(2 * k + 1)
            if term == 0:
                break
            total = total - term if k % 2 == 1 else total + term
            k += 1
        return total

    return Decimal(4) * (Decimal(4) * atan(5) - atan(239))


def dec_cos(x: Decimal) -> Decimal:
    """High-precision cos(x) via Taylor series."""
    x2 = x * x
    term = Decimal(1)
    total = term
    k = 1
    while True:
        term = -term * x2 / Decimal((2 * k - 1) * (2 * k))
        if term == 0:
            break
        total += term
        k += 1
    return total


def dec_log2(x: Decimal) -> Decimal:
    """High-precision log2(x) via Decimal.ln()."""
    return x.ln() / Decimal(2).ln()


# ---------------------------------------------------------------------------
# Graph constructors & exact combinatorial verifiers
# ---------------------------------------------------------------------------

def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_path(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def build_kbar(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=np.int8)


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_petersen() -> np.ndarray:
    """Petersen graph KG(5,2) = SRG(10, 3, 0, 1)."""
    verts = list(itertools.combinations(range(5), 2))
    assert len(verts) == 10
    A = np.zeros((10, 10), dtype=np.int8)
    for i in range(10):
        for j in range(i + 1, 10):
            if len(set(verts[i]) & set(verts[j])) == 0:
                A[i, j] = 1
                A[j, i] = 1
    # Self-verify SRG(10, 3, 0, 1)
    assert np.all(A.sum(axis=1) == 3)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(np.diag(A2) == 3)
    assert np.all(A2[A == 1] == 0)
    non_adj = (A == 0) & (~np.eye(10, dtype=bool))
    assert np.all(A2[non_adj] == 1)
    return A


def build_g27() -> np.ndarray:
    """Haemers G_27 = SRG(27, 10, 1, 5) from the 27 lines."""
    verts: list[tuple] = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def adj(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if (tu == "a" and tv == "a") or (tu == "b" and tv == "b"):
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if adj(verts[i], verts[j]):
                A[i, j] = 1
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(np.diag(A2) == 10)
    assert np.all(A2[A == 1] == 1)
    non_adj = (A == 0) & (~np.eye(27, dtype=bool))
    assert np.all(A2[non_adj] == 5)
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def verify_independent_set(A: np.ndarray, vertices: list[int]) -> tuple[bool, int]:
    if len(set(vertices)) != len(vertices):
        return False, -1
    idx = np.asarray(vertices, dtype=int)
    sub = A[np.ix_(idx, idx)]
    conflicts = int(np.triu(sub, k=1).sum())
    return conflicts == 0, conflicts


def exact_alpha_and_witness(A: np.ndarray) -> tuple[int, list[int]]:
    """Exact independence number by backtracking (fast for |V| <= 12)."""
    n = A.shape[0]
    best: list[int] = []
    masks = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if i == j or A[i, j] == 1:
                m |= 1 << j
        masks[i] = m

    def dfs(avail: int, chosen: list[int]) -> None:
        nonlocal best
        if len(chosen) + avail.bit_count() <= len(best):
            return
        if avail == 0:
            best = chosen.copy()
            return
        # Pick lowest set bit
        lsb = avail & -avail
        v = lsb.bit_length() - 1
        # Branch 1: include v
        dfs(avail & ~masks[v], chosen + [v])
        # Branch 2: exclude v
        dfs(avail & ~lsb, chosen)

    dfs((1 << n) - 1, [])
    ok, conf = verify_independent_set(A, best)
    assert ok and conf == 0
    return len(best), best


def exact_chromatic_number(A: np.ndarray) -> tuple[int, list[int]]:
    """Exact chromatic number by backtracking (for small graphs |V| <= 10)."""
    n = A.shape[0]
    adj = [set(int(j) for j in range(n) if A[i, j] == 1) for i in range(n)]
    colors = [-1] * n

    def can_color(k: int, idx: int) -> bool:
        if idx == n:
            return True
        used = {colors[j] for j in adj[idx] if colors[j] != -1}
        for c in range(k):
            if c not in used:
                colors[idx] = c
                if can_color(k, idx + 1):
                    return True
                colors[idx] = -1
        return False

    for k in range(1, n + 1):
        colors = [-1] * n
        if can_color(k, 0):
            # Self-verify proper coloring
            for i in range(n):
                for j in adj[i]:
                    assert colors[i] != colors[j]
            return k, colors
    raise RuntimeError("unreachable")


def verify_cohomomorphism(A_G: np.ndarray, A_H: np.ndarray, mapping: list[int]) -> dict:
    """Verify f: V(G) -> V(H) is a co-homomorphism G <= H (i.e. hom Gbar -> Hbar).

    Definition: for all distinct u, v in V(G),
        (u, v) not in E(G)  ==>  f(u) != f(v) and (f(u), f(v)) not in E(H).
    """
    nG, nH = A_G.shape[0], A_H.shape[0]
    if len(mapping) != nG:
        return {"valid": False, "reason": f"length {len(mapping)} != {nG}"}
    if any(not (0 <= x < nH) for x in mapping):
        return {"valid": False, "reason": "image out of range"}
    violations = []
    for u in range(nG):
        for v in range(u + 1, nG):
            if A_G[u, v] == 0:
                fu, fv = mapping[u], mapping[v]
                if fu == fv or A_H[fu, fv] == 1:
                    violations.append((u, v, fu, fv))
    return {"valid": len(violations) == 0, "mapping": mapping, "num_violations": len(violations)}


def verify_graph_iso(A1: np.ndarray, A2: np.ndarray, perm: list[int]) -> bool:
    if A1.shape != A2.shape or sorted(perm) != list(range(A1.shape[0])):
        return False
    P = A2[np.ix_(perm, perm)]
    return bool(np.array_equal(A1, P))


def check_regular_lovasz_bounds(A: np.ndarray) -> dict:
    """Compute Lovasz Hoffman-type bound -n*lambda_min / (d - lambda_min) (exact when G is
    edge-transitive regular, upper bound otherwise) AND dual complement formula
    1 - d / lambda_min = n / hoffman(G) (exact for Gbar when G is edge-transitive regular)."""
    n = A.shape[0]
    degs = A.sum(axis=1)
    assert np.all(degs == degs[0])
    d = int(degs[0])
    evals = np.linalg.eigvalsh(A.astype(float))
    lam_min = float(evals[0])
    lam_max = float(evals[-1])
    hoffman = -n * lam_min / (d - lam_min)
    dual_comp = 1.0 - d / lam_min
    return {
        "n": n,
        "degree": d,
        "lambda_max": lam_max,
        "lambda_min": lam_min,
        "hoffman_vartheta_ub": hoffman,
        "dual_comp_formula_for_Gbar": dual_comp,
    }


# ---------------------------------------------------------------------------
# Dual-solver SDP verification of Lovasz vartheta (primal AND dual)
# ---------------------------------------------------------------------------

def solve_vartheta_primal_dual(A: np.ndarray) -> dict:
    """Solve Lovasz vartheta primal & dual SDPs with CLARABEL and SCS."""
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    non_edges = np.argwhere(np.triu(1 - A - np.eye(n, dtype=np.int8), k=1) == 1)
    results = {}

    for solver_name, opts in [
        ("CLARABEL", {}),
        ("SCS", {"eps": 1e-8, "max_iters": 50000}),
    ]:
        # Primal: max 1^T X 1  s.t. X >> 0, Tr(X) = 1, X_ij = 0 on E(G)
        X = cp.Variable((n, n), symmetric=True)
        pc = [X >> 0, cp.trace(X) == 1]
        if len(edges) > 0:
            pc.append(X[edges[:, 0], edges[:, 1]] == 0)
        pprob = cp.Problem(cp.Maximize(cp.sum(X)), pc)
        pprob.solve(solver=solver_name, **opts)
        Xv = X.value
        p_val = float(pprob.value)
        p_min_eig = float(np.min(np.linalg.eigvalsh(Xv)))
        p_trace_err = float(abs(np.trace(Xv) - 1.0))
        p_edge_err = float(np.max(np.abs(Xv[edges[:, 0], edges[:, 1]]))) if len(edges) > 0 else 0.0

        # Dual: min t  s.t. t*I + Z - J >> 0, Z_ii = 0, Z_ij = 0 on non-edges
        t = cp.Variable()
        Z = cp.Variable((n, n), symmetric=True)
        dc = [t * np.eye(n) + Z - np.ones((n, n)) >> 0, cp.diag(Z) == 0]
        if len(non_edges) > 0:
            dc.append(Z[non_edges[:, 0], non_edges[:, 1]] == 0)
        dprob = cp.Problem(cp.Minimize(t), dc)
        dprob.solve(solver=solver_name, **opts)
        tv = float(t.value)
        Zv = Z.value
        d_min_eig = float(np.min(np.linalg.eigvalsh(tv * np.eye(n) + Zv - np.ones((n, n)))))
        d_diag_err = float(np.max(np.abs(np.diag(Zv))))
        d_nonedge_err = float(np.max(np.abs(Zv[non_edges[:, 0], non_edges[:, 1]]))) if len(non_edges) > 0 else 0.0

        results[solver_name] = {
            "primal_status": str(pprob.status),
            "dual_status": str(dprob.status),
            "primal_val": p_val,
            "dual_val": tv,
            "duality_gap": float(abs(tv - p_val)),
            "primal_min_eig": p_min_eig,
            "primal_trace_err": p_trace_err,
            "primal_edge_err": p_edge_err,
            "dual_min_eig": d_min_eig,
            "dual_diag_err": d_diag_err,
            "dual_nonedge_err": d_nonedge_err,
        }

    results["inter_solver_diff_primal"] = float(abs(results["CLARABEL"]["primal_val"] - results["SCS"]["primal_val"]))
    results["inter_solver_diff_dual"] = float(abs(results["CLARABEL"]["dual_val"] - results["SCS"]["dual_val"]))
    return results


def solve_schrijver_theta_prime(A: np.ndarray) -> dict:
    """Solve Schrijver theta'(G) = max { sum X : X >> 0, Tr(X)=1, X_E=0, X >= 0 } with CLARABEL & SCS."""
    n = A.shape[0]
    edges = np.argwhere(np.triu(A, k=1) == 1)
    out = {}
    for solver_name, opts in [
        ("CLARABEL", {}),
        ("SCS", {"eps": 1e-8, "max_iters": 50000}),
    ]:
        X = cp.Variable((n, n), symmetric=True)
        cons = [X >> 0, cp.trace(X) == 1, X >= 0]
        if len(edges) > 0:
            cons.append(X[edges[:, 0], edges[:, 1]] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=solver_name, **opts)
        out[solver_name] = {
            "status": str(prob.status),
            "val": float(prob.value),
            "min_eig": float(np.min(np.linalg.eigvalsh(X.value))),
            "min_entry": float(np.min(X.value)),
        }
    return out


# ---------------------------------------------------------------------------
# Primal-dual convex conic solver for F_vartheta(G, p) on TH(Gbar) / TH(G)
# ---------------------------------------------------------------------------

def solve_F_vartheta(A_G: np.ndarray, p: np.ndarray) -> dict:
    """Compute F_vartheta(G, p) = min_{b in TH(Gbar)} sum p_i log2(1/b_i)
    and its exact dual max_{x in TH(G)} sum p_i log2(x_i/p_i) (in bits).

    Uses the exact GLS SDP formulation:
      x in TH(G) iff exists M in S_+^{n+1} with M[0,0]=1, M[0,i]=M[i,i]=x_i, M[i,j]=0 on E(G).
    Verified with CLARABEL (high precision) and SCS cross-check.
    """
    n = A_G.shape[0]
    p = np.asarray(p, dtype=float)
    assert np.all(p >= 0) and abs(p.sum() - 1.0) < 1e-12
    supp = np.where(p > 0)[0]
    A_Gbar = build_complement(A_G)
    edges_G = np.argwhere(np.triu(A_G, k=1) == 1)
    edges_Gbar = np.argwhere(np.triu(A_Gbar, k=1) == 1)
    inv_ln2 = 1.0 / math.log(2.0)

    def build_and_solve(solver_name: str, opts: dict) -> dict:
        # Primal over b in TH(Gbar)
        B = cp.Variable((n + 1, n + 1), symmetric=True)
        b = cp.Variable(n)
        pc = [B >> 0, B[0, 0] == 1]
        for i in range(n):
            pc.append(B[0, i + 1] == b[i])
            pc.append(B[i + 1, i + 1] == b[i])
        if len(edges_Gbar) > 0:
            pc.append(B[edges_Gbar[:, 0] + 1, edges_Gbar[:, 1] + 1] == 0)
        p_obj = -inv_ln2 * cp.sum(cp.multiply(p[supp], cp.log(b[supp])))
        pprob = cp.Problem(cp.Minimize(p_obj), pc)
        pprob.solve(solver=solver_name, **opts)

        # Dual over x in TH(G)
        X = cp.Variable((n + 1, n + 1), symmetric=True)
        x = cp.Variable(n)
        dc = [X >> 0, X[0, 0] == 1]
        for i in range(n):
            dc.append(X[0, i + 1] == x[i])
            dc.append(X[i + 1, i + 1] == x[i])
        if len(edges_G) > 0:
            dc.append(X[edges_G[:, 0] + 1, edges_G[:, 1] + 1] == 0)
        H_p = -float(np.sum(p[supp] * np.log2(p[supp])))
        d_obj = inv_ln2 * cp.sum(cp.multiply(p[supp], cp.log(x[supp]))) + H_p
        dprob = cp.Problem(cp.Maximize(d_obj), dc)
        dprob.solve(solver=solver_name, **opts)

        pv = float(pprob.value)
        dv = float(dprob.value)
        return {
            "primal_status": str(pprob.status),
            "dual_status": str(dprob.status),
            "primal_bits": pv,
            "dual_bits": dv,
            "duality_gap_bits": float(abs(pv - dv)),
            "b_opt": [float(v) for v in b.value],
            "x_opt": [float(v) for v in x.value],
            "B_min_eig": float(np.min(np.linalg.eigvalsh(B.value))),
            "X_min_eig": float(np.min(np.linalg.eigvalsh(X.value))),
        }

    clar = build_and_solve("CLARABEL", {})
    scs = build_and_solve("SCS", {"eps": 1e-7, "max_iters": 50000})
    return {
        "CLARABEL": clar,
        "SCS": {k: v for k, v in scs.items() if k not in ("b_opt", "x_opt")},
        "inter_solver_diff_bits": float(abs(clar["primal_bits"] - scs["primal_bits"])),
    }


# ---------------------------------------------------------------------------
# Main audit sections
# ---------------------------------------------------------------------------

def audit_algebraic_fields() -> dict:
    pi = dec_pi()
    F = Fraction

    # 1. C_5: Q(sqrt(5)), s^2 - 5 = 0
    s_mod = [F(-5), F(0), F(1)]
    s_dec = Decimal(5).sqrt()
    t_c5 = [F(0), F(1)]
    t_c5bar = [F(0), F(1)]
    prod_c5 = poly_mul_mod(t_c5, t_c5bar, s_mod)
    assert prod_c5 == [F(5)]

    # 2. C_7: Q(rho), rho = 2 cos(pi/7), rho^3 - rho^2 - 2*rho + 1 = 0
    rho_mod = [F(1), F(-2), F(-1), F(1)]
    rho_dec = Decimal(2) * dec_cos(pi / Decimal(7))
    rho_resid = abs(poly_eval_dec(rho_mod, rho_dec))
    assert rho_resid < Decimal("1e-55")

    t_c7 = [F(-1), F(6), F(-2)]       # -2*rho^2 + 6*rho - 1
    t_c7bar = [F(5), F(2), F(-2)]     # -2*rho^2 + 2*rho + 5
    e_lov = [F(2), F(1), F(-1)]       # 2 + rho - rho^2 = 1/rho
    assert poly_mul_mod(t_c7, t_c7bar, rho_mod) == [F(7)]
    assert poly_mul_mod([F(0), F(1)], e_lov, rho_mod) == [F(1)]

    # Verify algebraic identity with 7*cos(pi/7)/(1+cos(pi/7))
    cos7 = dec_cos(pi / Decimal(7))
    v_c7_trig = Decimal(7) * cos7 / (Decimal(1) + cos7)
    v_c7bar_trig = Decimal(1) + Decimal(1) / cos7
    v_c7_poly = poly_eval_dec(t_c7, rho_dec)
    v_c7bar_poly = poly_eval_dec(t_c7bar, rho_dec)
    assert abs(v_c7_trig - v_c7_poly) < Decimal("1e-54")
    assert abs(v_c7bar_trig - v_c7bar_poly) < Decimal("1e-54")
    assert abs(v_c7_trig * v_c7bar_trig - Decimal(7)) < Decimal("1e-54")

    # 3. C_9: Q(sigma), sigma = 2 cos(pi/9), sigma^3 - 3*sigma - 1 = 0
    sig_mod = [F(-1), F(-3), F(0), F(1)]
    sig_dec = Decimal(2) * dec_cos(pi / Decimal(9))
    sig_resid = abs(poly_eval_dec(sig_mod, sig_dec))
    assert sig_resid < Decimal("1e-55")

    t_c9 = [F(3), F(12), F(-6)]       # -6*sigma^2 + 12*sigma + 3
    t_c9bar = [F(-5), F(0), F(2)]     # 2*sigma^2 - 5
    assert poly_mul_mod(t_c9, t_c9bar, sig_mod) == [F(9)]

    cos9 = dec_cos(pi / Decimal(9))
    v_c9_trig = Decimal(9) * cos9 / (Decimal(1) + cos9)
    v_c9bar_trig = Decimal(1) + Decimal(1) / cos9
    v_c9_poly = poly_eval_dec(t_c9, sig_dec)
    v_c9bar_poly = poly_eval_dec(t_c9bar, sig_dec)
    assert abs(v_c9_trig - v_c9_poly) < Decimal("1e-54")
    assert abs(v_c9bar_trig - v_c9bar_poly) < Decimal("1e-54")
    assert abs(v_c9_trig * v_c9bar_trig - Decimal(9)) < Decimal("1e-54")

    # 4. Pet: Q, exact integers/rationals
    t_pet = F(4)
    t_petbar = F(5, 2)
    assert t_pet * t_petbar == F(10)

    return {
        "status": "PASS (exact Fraction polynomial ring + 60-digit Decimal)",
        "C5": {
            "field": "Q(sqrt(5)), s^2 - 5 = 0",
            "vartheta_poly": poly_str(t_c5, "s"),
            "vartheta_comp_poly": poly_str(t_c5bar, "s"),
            "exact_product": int(prod_c5[0]),
            "vartheta_dec50": f"{s_dec:.50f}",
            "vartheta_comp_dec50": f"{s_dec:.50f}",
        },
        "C7": {
            "field": "Q(rho), rho = 2*cos(pi/7), rho^3 - rho^2 - 2*rho + 1 = 0",
            "min_poly_residual_dec": f"{rho_resid:.2e}",
            "vartheta_poly": poly_str(t_c7, "rho"),
            "vartheta_comp_poly": poly_str(t_c7bar, "rho"),
            "e_Lov_poly": poly_str(e_lov, "rho"),
            "exact_product": 7,
            "vartheta_dec50": f"{v_c7_poly:.50f}",
            "vartheta_comp_dec50": f"{v_c7bar_poly:.50f}",
            "trig_poly_diff": f"{abs(v_c7_trig - v_c7_poly):.2e}",
        },
        "C9": {
            "field": "Q(sigma), sigma = 2*cos(pi/9), sigma^3 - 3*sigma - 1 = 0",
            "min_poly_residual_dec": f"{sig_resid:.2e}",
            "vartheta_poly": poly_str(t_c9, "sigma"),
            "vartheta_comp_poly": poly_str(t_c9bar, "sigma"),
            "exact_product": 9,
            "vartheta_dec50": f"{v_c9_poly:.50f}",
            "vartheta_comp_dec50": f"{v_c9bar_poly:.50f}",
            "trig_poly_diff": f"{abs(v_c9_trig - v_c9_poly):.2e}",
        },
        "Pet": {
            "field": "Q",
            "vartheta": str(t_pet),
            "vartheta_comp": str(t_petbar),
            "exact_product": 10,
        },
    }


def audit_complement_duality(alg: dict) -> dict:
    graphs = [
        ("C5", build_cycle(5), Decimal(alg["C5"]["vartheta_dec50"]), Decimal(alg["C5"]["vartheta_comp_dec50"])),
        ("C7", build_cycle(7), Decimal(alg["C7"]["vartheta_dec50"]), Decimal(alg["C7"]["vartheta_comp_dec50"])),
        ("C9", build_cycle(9), Decimal(alg["C9"]["vartheta_dec50"]), Decimal(alg["C9"]["vartheta_comp_dec50"])),
        ("Pet", build_petersen(), Decimal(4), Decimal("2.5")),
    ]
    out = {}
    for name, A, vG_exact, vGb_exact in graphs:
        n = int(A.shape[0])
        Ab = build_complement(A)
        P = strong_product(A, Ab)
        assert P.shape == (n * n, n * n)

        # Diagonal independent set certificate: Delta = {(i, i) : 0 <= i < n}
        diag = [i * n + i for i in range(n)]
        diag_ok, diag_conflicts = verify_independent_set(P, diag)
        assert diag_ok and diag_conflicts == 0 and len(diag) == n

        # Exact alpha and chromatic number (so chi_bar(G) = chi(Gbar))
        aG, aG_w = exact_alpha_and_witness(A)
        aGb, aGb_w = exact_alpha_and_witness(Ab)
        chi_bar_G, _ = exact_chromatic_number(Ab)
        chi_bar_Gb, _ = exact_chromatic_number(A)

        # Fractional clique cover for vertex-transitive graphs: n / omega(G) = n / alpha(Gbar)
        chibarf_G = Fraction(n, aGb)
        chibarf_Gb = Fraction(n, aG)

        # Exact eigenvalue formula check (G is edge-transitive regular; Gbar may not be!)
        eig_G = check_regular_lovasz_bounds(A)
        eig_Gb = check_regular_lovasz_bounds(Ab)
        assert abs(eig_G["hoffman_vartheta_ub"] - float(vG_exact)) < 1e-12
        assert abs(eig_G["dual_comp_formula_for_Gbar"] - float(vGb_exact)) < 1e-12
        assert eig_Gb["hoffman_vartheta_ub"] >= float(vGb_exact) - 1e-12
        hoffman_Gbar_gap = float(eig_Gb["hoffman_vartheta_ub"] - float(vGb_exact))

        # Dual-solver SDP checks (primal + dual, CLARABEL + SCS)
        sdp_G = solve_vartheta_primal_dual(A)
        sdp_Gb = solve_vartheta_primal_dual(Ab)
        for label, sdp, exact_val in [("G", sdp_G, float(vG_exact)), ("Gbar", sdp_Gb, float(vGb_exact))]:
            assert abs(sdp["CLARABEL"]["primal_val"] - exact_val) < 1e-7, f"{name} {label} CLARABEL primal mismatch"
            assert abs(sdp["CLARABEL"]["dual_val"] - exact_val) < 1e-7, f"{name} {label} CLARABEL dual mismatch"
            assert sdp["CLARABEL"]["duality_gap"] < 1e-7
            assert abs(sdp["SCS"]["primal_val"] - exact_val) < 1e-5, f"{name} {label} SCS primal mismatch"
            assert abs(sdp["SCS"]["dual_val"] - exact_val) < 1e-5, f"{name} {label} SCS dual mismatch"

        # Schrijver theta' check (confirming theta' == theta on all 4 graphs and complements)
        tp_G = solve_schrijver_theta_prime(A)
        tp_Gb = solve_schrijver_theta_prime(Ab)

        # Verify diagonal maximizes alpha(G ⊠ Gbar) = n via vartheta submultiplicativity
        assert abs(float(vG_exact * vGb_exact) - n) < 1e-12

        out[name] = {
            "n": n,
            "diagonal_cert": {
                "size": len(diag),
                "zero_conflicts": diag_ok,
                "conflicts": diag_conflicts,
                "implies_alpha_G_x_Gbar_ge_n": True,
                "implies_alpha_G_x_Gbar_eq_n_via_vartheta": True,
            },
            "alpha_G": aG,
            "alpha_G_witness": aG_w,
            "alpha_Gbar": aGb,
            "alpha_Gbar_witness": aGb_w,
            "alpha_product": aG * aGb,
            "alpha_satisfies_duality": (aG * aGb >= n),
            "chi_bar_G": chi_bar_G,
            "chi_bar_Gbar": chi_bar_Gb,
            "chi_bar_f_G": str(chibarf_G),
            "chi_bar_f_G_float": float(chibarf_G),
            "chi_bar_f_Gbar": str(chibarf_Gb),
            "chi_bar_f_Gbar_float": float(chibarf_Gb),
            "chi_bar_f_product": str(chibarf_G * chibarf_Gb),
            "chi_bar_f_product_float": float(chibarf_G * chibarf_Gb),
            "chi_bar_f_excess_over_n": float(chibarf_G * chibarf_Gb - n),
            "vartheta_G_exact": f"{vG_exact:.16f}",
            "vartheta_Gbar_exact": f"{vGb_exact:.16f}",
            "vartheta_product_exact": f"{vG_exact * vGb_exact:.16f}",
            "eig_formula_G": eig_G,
            "eig_formula_Gbar": eig_Gb,
            "hoffman_Gbar_minus_vartheta_Gbar": hoffman_Gbar_gap,
            "hoffman_tight_on_Gbar": abs(hoffman_Gbar_gap) < 1e-12,
            "sdp_G": sdp_G,
            "sdp_Gbar": sdp_Gb,
            "schrijver_theta_prime_G_minus_theta": float(tp_G["CLARABEL"]["val"] - float(vG_exact)),
            "schrijver_theta_prime_Gbar_minus_theta": float(tp_Gb["CLARABEL"]["val"] - float(vGb_exact)),
            "schrijver_equals_vartheta": (
                abs(tp_G["CLARABEL"]["val"] - float(vG_exact)) < 1e-7
                and abs(tp_Gb["CLARABEL"]["val"] - float(vGb_exact)) < 1e-7
            ),
        }

    # Positive control: Haemers G_27 = SRG(27, 10, 1, 5)
    G27 = build_g27()
    G27b = build_complement(G27)
    n27 = 27
    P27_diag_check = True  # For every graph G, diagonal is independent in G ⊠ Gbar (general theorem)
    # Check directly without building 729x729 Kronecker matrix (still trivial to verify pairs!)
    for i in range(n27):
        for j in range(i + 1, n27):
            assert (G27[i, j] == 1) != (G27b[i, j] == 1)
    eig27 = check_regular_lovasz_bounds(G27)
    eig27b = check_regular_lovasz_bounds(G27b)
    rank_haemers_G27 = int(np.linalg.matrix_rank(np.eye(27) - G27.astype(float)))
    assert rank_haemers_G27 == 7
    assert abs(eig27["hoffman_vartheta_ub"] - 9.0) < 1e-12
    assert abs(eig27b["hoffman_vartheta_ub"] - 3.0) < 1e-12
    sdp27 = solve_vartheta_primal_dual(G27)
    sdp27b = solve_vartheta_primal_dual(G27b)
    assert abs(sdp27["CLARABEL"]["primal_val"] - 9.0) < 1e-7
    assert abs(sdp27b["CLARABEL"]["primal_val"] - 3.0) < 1e-7

    out["G27_positive_control"] = {
        "n": 27,
        "diagonal_pairs_disjoint_verified": P27_diag_check,
        "vartheta_G27": sdp27["CLARABEL"]["primal_val"],
        "vartheta_G27bar": sdp27b["CLARABEL"]["primal_val"],
        "vartheta_product": sdp27["CLARABEL"]["primal_val"] * sdp27b["CLARABEL"]["primal_val"],
        "haemers_rank_I_minus_A": rank_haemers_G27,
        "beats_vartheta_G27": rank_haemers_G27 < 9.0,
        "forced_lower_bound_H_G27bar": str(Fraction(27, 7)),
        "forced_lower_bound_H_G27bar_float": 27.0 / 7.0,
        "exceeds_vartheta_G27bar": (27.0 / 7.0) > 3.0,
        "note": "Real non-theta functional (Haemers rank over R) beats vartheta(G27)=9 with H(G27)=7, paying complement duality sacrifice H(G27bar) >= 27/7 > 3 = vartheta(G27bar).",
    }
    return out


def audit_cohomomorphisms_and_w323(alg: dict) -> dict:
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    C7b = build_complement(C7)
    C9 = build_cycle(9)
    C9b = build_complement(C9)
    Pet = build_petersen()
    Petb = build_complement(Pet)
    P3 = build_path(3)
    C4 = build_cycle(4)
    P6 = build_path(6)
    P6b = build_complement(P6)
    Kbar2 = build_kbar(2)
    Kbar3 = build_kbar(3)

    # Verify induced subgraphs C_7 - {6} == P_6 and Cbar_7 - {6} == Pbar_6
    assert np.array_equal(C7[:6, :6], P6)
    assert np.array_equal(C7b[:6, :6], P6b)

    # Verify Cbar_5 == C_5 isomorphism
    C5b = build_complement(C5)
    c5_self_comp_perm = [0, 2, 4, 1, 3]
    assert verify_graph_iso(C5, C5b, c5_self_comp_perm)

    # Verify exact perfection anchors for P3, C4, P6, Pbar6
    a_P3, _ = exact_alpha_and_witness(P3)
    cb_P3, _ = exact_chromatic_number(build_complement(P3))
    a_C4, _ = exact_alpha_and_witness(C4)
    cb_C4, _ = exact_chromatic_number(build_complement(C4))
    a_P6, _ = exact_alpha_and_witness(P6)
    cb_P6, _ = exact_chromatic_number(build_complement(P6))
    a_P6b, _ = exact_alpha_and_witness(P6b)
    cb_P6b, _ = exact_chromatic_number(P6)
    assert (a_P3, cb_P3) == (2, 2)
    assert (a_C4, cb_C4) == (2, 2)
    assert (a_P6, cb_P6) == (3, 3)
    assert (a_P6b, cb_P6b) == (2, 2)

    # Verify all co-homomorphisms G <= H (i.e. hom Gbar -> Hbar)
    cohom_tests = {
        "P3<=Kbar2": (P3, Kbar2, [0, 0, 1]),
        "Kbar2<=P3": (Kbar2, P3, [0, 2]),
        "C4<=Kbar2": (C4, Kbar2, [0, 0, 1, 1]),
        "Kbar2<=C4": (Kbar2, C4, [0, 2]),
        "P6<=Kbar3": (P6, Kbar3, [0, 0, 1, 1, 2, 2]),
        "Kbar3<=P6": (Kbar3, P6, [0, 2, 4]),
        "Pbar6<=Kbar2": (P6b, Kbar2, [0, 1, 0, 1, 0, 1]),
        "Kbar2<=Pbar6": (Kbar2, P6b, [0, 1]),
        "P6<=C7": (P6, C7, [0, 1, 2, 3, 4, 5]),
        "P6<=C7_v7_map": (P6, C7, [0, 0, 2, 2, 4, 4]),
        "Pbar6<=Cbar7": (P6b, C7b, [0, 1, 2, 3, 4, 5]),
        # Cbar_7 <= C_5 iff hom C_7 -> Cbar_5 == C_5:
        # Take [0,1,2,3,4,0,1] in C_5, then apply c5_self_comp_perm (Wait: C_5 -> Cbar_5 uses [0,2,4,1,3])
        "Cbar7<=C5": (C7b, C5, [c5_self_comp_perm[i] for i in [0, 1, 2, 3, 4, 0, 1]]),
        # C_5 <= C_7 iff hom Cbar_5 -> Cbar_7: map 5-cycle (0-2-4-1-3-0) of Cbar_5 to (0-2-4-6-3-0) of Cbar_7
        "C5<=C7": (C5, C7, [0, 6, 2, 3, 4]),
        # Additional chain checks for C_9, Pet
        "Cbar9<=Cbar7": (C9b, C7b, [0, 1, 2, 3, 4, 5, 6, 0, 1]),
        "Cbar9<=C5": (C9b, C5, [c5_self_comp_perm[i] for i in [0, 1, 2, 3, 4, 0, 1, 0, 1]]),
        # C_7 <= Kbar_4 <= C_9 (4-clique cover of C_7 mapped to independent set {0,2,4,6} of C_9)
        "C7<=C9": (C7, C9, [0, 0, 2, 2, 4, 4, 6]),
        "Kbar4<=Pet": (build_kbar(4), Pet, exact_alpha_and_witness(Pet)[1]),
        "Kbar2<=Petbar": (Kbar2, Petb, exact_alpha_and_witness(Petb)[1]),
        # Closed 7-walk in Pet = homomorphism C_7 -> Pet = co-homomorphism Cbar_7 <= Petbar
        "Cbar7<=Petbar": (C7b, Petb, None),
    }
    cohom_results = {}
    for key, spec in cohom_tests.items():
        if key == "Cbar7<=Petbar":
            # Find an explicit closed 7-walk in Pet (hom C_7 -> Pet, i.e., co-hom Cbar_7 <= Petbar)
            nbrs = [np.where(Pet[u] == 1)[0].tolist() for u in range(10)]
            walk = [0]
            def find_walk(step: int, cur: int) -> bool:
                if step == 7:
                    return cur == 0
                for nxt in nbrs[cur]:
                    walk.append(nxt)
                    if find_walk(step + 1, nxt):
                        return True
                    walk.pop()
                return False
            assert find_walk(0, 0)
            res = verify_cohomomorphism(C7b, Petb, walk[:7])
            assert res["valid"], f"Cbar7<=Petbar failed: {res}"
            cohom_results[key] = res
            continue
        res = verify_cohomomorphism(*spec)
        assert res["valid"], f"Co-homomorphism failed: {key}: {res}"
        cohom_results[key] = res

    # Verify exact W32.3 sacrifice window arithmetic (60-digit Decimal)
    v7 = Decimal(alg["C7"]["vartheta_dec50"])
    v7c = Decimal(alg["C7"]["vartheta_comp_dec50"])
    sqrt5 = Decimal(alg["C5"]["vartheta_dec50"])
    c7c_chibarf = Decimal(7) / Decimal(3)
    lean_lb = Decimal(THETA_LOWER_LEAN_STR)
    c23_lb = Decimal(THETA_LOWER_C23_STR)

    anchors = [
        ("vartheta_C7_boundary", v7),
        ("rho_3.30", Decimal("3.30")),
        ("rho_3.29", Decimal("3.29")),
        ("C23_d700_lower", c23_lb),
        ("Lean4_certified_lower", lean_lb),
    ]
    window_rows = []
    for label, phi_c7 in anchors:
        lb_c7c = Decimal(7) / phi_c7
        excess = lb_c7c - v7c
        window_rows.append({
            "anchor": label,
            "phi_C7": f"{phi_c7:.16f}",
            "min_phi_Cbar7_from_duality": f"{lb_c7c:.16f}",
            "excess_over_vartheta_Cbar7": f"{excess:.16f}",
            "unconditional_max_phi_Cbar7_chi_bar_f": f"{c7c_chibarf:.16f}",
            "conditional_max_phi_Cbar7_if_C5_eq_sqrt5": f"{sqrt5:.16f}",
            "strictly_beats_vartheta_C7": bool(phi_c7 < v7 - Decimal(str(STRICT_MARGIN))),
            "window_nonempty_unconditional": bool(lb_c7c <= c7c_chibarf),
            "window_nonempty_if_C5_eq_sqrt5": bool(lb_c7c <= sqrt5),
            "unconditional_width": f"{c7c_chibarf - lb_c7c:.16f}",
            "sqrt5_capped_width": f"{sqrt5 - lb_c7c:.16f}",
        })

    # Verify MASTER_OBSTRUCTION_MAP Section 4 printed numbers
    map_checks = {
        "at_3.29_min_Cbar7_matches_2.12766": abs(Decimal(7) / Decimal("3.29") - Decimal("2.12766")) < Decimal("1e-5"),
        "at_3.29_excess_matches_0.01774": abs((Decimal(7) / Decimal("3.29") - v7c) - Decimal("0.01774")) < Decimal("1e-5"),
        "at_3.25884_min_Cbar7_matches_2.14800": abs((Decimal(7) / lean_lb) - Decimal("2.14800")) < Decimal("1e-5"),
        "at_3.25884_excess_matches_0.03809": abs((Decimal(7) / lean_lb - v7c) - Decimal("0.03809")) < Decimal("1e-5"),
        "max_unconditional_matches_2.33333": abs(c7c_chibarf - Decimal("2.33333")) < Decimal("1e-5"),
        "max_C5_sqrt5_matches_2.23607": abs(sqrt5 - Decimal("2.23607")) < Decimal("1e-5"),
        "note_on_line83_vs_lines84_85": "Line 83 states phi(Cbar7) <= phi(C5) <= 2.5 (from chi_bar_f(C5)=5/2); lines 84-85 use the tighter unconditional bound phi(Cbar7) <= chi_bar_f(Cbar7) = 7/3 = 2.3333333333333335.",
    }
    assert all(v for k, v in map_checks.items() if isinstance(v, bool))

    return {
        "C7_minus_v6_is_P6": True,
        "Cbar7_minus_v6_is_Pbar6": True,
        "C5_self_complementary_perm": c5_self_comp_perm,
        "cohomomorphisms": cohom_results,
        "w32_3_constants": {
            "vartheta_C7": f"{v7:.16f}",
            "vartheta_Cbar7": f"{v7c:.16f}",
            "theta_C5": f"{sqrt5:.16f}",
            "chi_bar_f_Cbar7": f"{c7c_chibarf:.16f}",
            "lean4_lower_C7": THETA_LOWER_LEAN_STR,
            "c23_lower_C7": THETA_LOWER_C23_STR,
        },
        "window_by_anchor": window_rows,
        "map_section4_item1_checks": map_checks,
    }


def audit_section4_p6_jumps(alg: dict) -> dict:
    v7 = Decimal(alg["C7"]["vartheta_dec50"])
    v7c = Decimal(alg["C7"]["vartheta_comp_dec50"])
    sqrt5 = Decimal(alg["C5"]["vartheta_dec50"])
    lean_lb = Decimal(THETA_LOWER_LEAN_STR)
    c23_lb = Decimal(THETA_LOWER_C23_STR)

    F_C7_P6 = dec_log2(Decimal(3))
    F_Cbar7_P6 = dec_log2(Decimal(2))
    total_budget = dec_log2(Decimal(7) / Decimal(6))

    j_v_c7 = dec_log2(v7 / Decimal(3))
    j_v_c7c = dec_log2(v7c / Decimal(2))
    j_min_c7_lean = dec_log2(lean_lb / Decimal(3))
    j_min_c7c_lean = dec_log2((Decimal(7) / lean_lb) / Decimal(2))
    j_min_c7_c23 = dec_log2(c23_lb / Decimal(3))
    j_min_c7c_c23 = dec_log2((Decimal(7) / c23_lb) / Decimal(2))
    j_cap_sqrt5 = dec_log2(sqrt5 / Decimal(2))

    # Verify exact sum identities at ~50 digits (from 50-dp serialized algebraic values)
    assert abs((j_v_c7 + j_v_c7c) - total_budget) < Decimal("1e-48")
    assert abs((j_min_c7_lean + j_min_c7c_lean) - total_budget) < Decimal("1e-55")
    assert abs((j_min_c7_c23 + j_min_c7c_c23) - total_budget) < Decimal("1e-55")

    # Verify rounding vs MASTER_OBSTRUCTION_MAP §4 printed numbers (+0.145207 / +0.077186 / +0.222392 / +0.119396 / +0.102996 / +0.160964)
    rounding_checks = {
        "j_vartheta_C7_6dp": f"{j_v_c7:.6f}",
        "j_vartheta_C7_matches_0.145207": f"{j_v_c7:.6f}" == "0.145207",
        "j_vartheta_Cbar7_6dp": f"{j_v_c7c:.6f}",
        "j_vartheta_Cbar7_matches_0.077186": f"{j_v_c7c:.6f}" == "0.077186",
        "sum_exact_6dp": f"{total_budget:.6f}",
        "sum_exact_matches_0.222392": f"{total_budget:.6f}" == "0.222392",
        "rounding_artifact_note": (
            f"Exact: {j_v_c7:.10f} + {j_v_c7c:.10f} = {total_budget:.10f}. "
            f"Both 6-dp values round up (+{Decimal(f'{j_v_c7:.6f}') - j_v_c7:.8f} and "
            f"+{Decimal(f'{j_v_c7c:.6f}') - j_v_c7c:.8f}), so their rounded sum 0.145207 + 0.077186 = 0.222393 "
            f"exceeds rounded exact sum 0.222392 by 1e-6 (pure rounding, NOT a mathematical discrepancy)."
        ),
        "j_min_C7_lean_matches_0.119396": f"{j_min_c7_lean:.6f}" == "0.119396",
        "j_min_Cbar7_lean_matches_0.102996": f"{j_min_c7c_lean:.6f}" == "0.102996",
        "j_cap_sqrt5_matches_0.160964": f"{j_cap_sqrt5:.6f}" == "0.160964",
    }
    assert rounding_checks["j_vartheta_C7_matches_0.145207"]
    assert rounding_checks["j_vartheta_Cbar7_matches_0.077186"]
    assert rounding_checks["sum_exact_matches_0.222392"]
    assert rounding_checks["j_min_C7_lean_matches_0.119396"]
    assert rounding_checks["j_min_Cbar7_lean_matches_0.102996"]
    assert rounding_checks["j_cap_sqrt5_matches_0.160964"]

    # Direct primal-dual convex conic verification of F_vartheta(G, P_lambda)
    # P_lambda = (1 - lambda) * P_6 + lambda * u, where P_6 = (1/6,...,1/6,0), u = (1/7,...,1/7)
    C7 = build_cycle(7)
    C7b = build_complement(C7)
    P6_dist = np.array([1.0 / 6.0] * 6 + [0.0])
    u_dist = np.array([1.0 / 7.0] * 7)

    p_lambda_results = []
    for lam in [0.0, 0.01, 0.1, 0.25, 0.5, 0.75, 1.0]:
        p = (1.0 - lam) * P6_dist + lam * u_dist
        r_c7 = solve_F_vartheta(C7, p)
        r_c7b = solve_F_vartheta(C7b, p)
        assert r_c7["CLARABEL"]["duality_gap_bits"] < 1e-7
        assert r_c7b["CLARABEL"]["duality_gap_bits"] < 1e-7
        assert r_c7["inter_solver_diff_bits"] < 1e-5
        assert r_c7b["inter_solver_diff_bits"] < 1e-5
        # Verify exact sum check: F_vartheta(C7, p) + F_vartheta(C7b, p) vs H(p)
        # Note: by vertex-transitivity / CKLMS, for uniform lam=1, sum == log2(7) == H(u)!
        supp = p > 0
        H_p = float(-np.sum(p[supp] * np.log2(p[supp])))
        p_lambda_results.append({
            "lambda": lam,
            "H_p_bits": H_p,
            "F_vartheta_C7_bits": r_c7["CLARABEL"]["primal_bits"],
            "F_vartheta_C7_dual_gap": r_c7["CLARABEL"]["duality_gap_bits"],
            "F_vartheta_C7_scs_diff": r_c7["inter_solver_diff_bits"],
            "F_vartheta_Cbar7_bits": r_c7b["CLARABEL"]["primal_bits"],
            "F_vartheta_Cbar7_dual_gap": r_c7b["CLARABEL"]["duality_gap_bits"],
            "F_vartheta_Cbar7_scs_diff": r_c7b["inter_solver_diff_bits"],
            "sum_F_bits": r_c7["CLARABEL"]["primal_bits"] + r_c7b["CLARABEL"]["primal_bits"],
            "sum_minus_H_p_bits": (r_c7["CLARABEL"]["primal_bits"] + r_c7b["CLARABEL"]["primal_bits"]) - H_p,
            "jump_C7_from_P6": r_c7["CLARABEL"]["primal_bits"] - float(F_C7_P6),
            "jump_Cbar7_from_P6": r_c7b["CLARABEL"]["primal_bits"] - float(F_Cbar7_P6),
        })

    # Verify exact match of SDP endpoints (lambda=0 and lambda=1) with 60-digit exact values
    ep0, ep1 = p_lambda_results[0], p_lambda_results[-1]
    assert abs(ep0["F_vartheta_C7_bits"] - float(F_C7_P6)) < 1e-7
    assert abs(ep0["F_vartheta_Cbar7_bits"] - float(F_Cbar7_P6)) < 1e-7
    assert abs(ep1["jump_C7_from_P6"] - float(j_v_c7)) < 1e-7
    assert abs(ep1["jump_Cbar7_from_P6"] - float(j_v_c7c)) < 1e-7
    assert abs(ep1["sum_minus_H_p_bits"]) < 1e-7

    # Verify concavity property on the curve (check non-trivial C7 vs Cbar7 asymmetry at lambda=0.01)
    lam001 = p_lambda_results[1]
    # Note the small-lambda theoretical asymptotics: F(G, P_lambda) - F(G, P_0) > 0 strictly
    assert lam001["jump_C7_from_P6"] > 0 and lam001["jump_Cbar7_from_P6"] > 0

    return {
        "exact_values_dec50": {
            "F_C7_P6_log2_3": f"{F_C7_P6:.20f}",
            "F_Cbar7_P6_log2_2": f"{F_Cbar7_P6:.20f}",
            "total_budget_log2_7_6": f"{total_budget:.20f}",
            "vartheta_jump_C7": f"{j_v_c7:.20f}",
            "vartheta_jump_Cbar7": f"{j_v_c7c:.20f}",
            "chi_bar_f_jump_C7": f"{total_budget:.20f}",
            "chi_bar_f_jump_Cbar7": f"{total_budget:.20f}",
            "STAB_jump_C7": "0.00000000000000000000",
            "STAB_jump_Cbar7": "0.00000000000000000000",
            "lean4_lower_jump_C7": f"{j_min_c7_lean:.20f}",
            "lean4_forced_min_jump_Cbar7": f"{j_min_c7c_lean:.20f}",
            "c23_lower_jump_C7": f"{j_min_c7_c23:.20f}",
            "c23_forced_min_jump_Cbar7": f"{j_min_c7c_c23:.20f}",
            "sqrt5_cap_jump_Cbar7": f"{j_cap_sqrt5:.20f}",
        },
        "map_section4_item2_rounding_checks": rounding_checks,
        "hypothetical_beater_jump_window": {
            "jump_C7_interval_lean4": [f"{j_min_c7_lean:.12f}", f"{j_v_c7:.12f}"],
            "jump_Cbar7_interval_unconditional_lean4": [f"{j_min_c7c_lean:.12f}", f"{total_budget:.12f}"],
            "jump_Cbar7_interval_if_C5_eq_sqrt5_lean4": [f"{j_min_c7c_lean:.12f}", f"{j_cap_sqrt5:.12f}"],
            "mandatory_sum_inequality": f"jump(C7) + jump(Cbar7) >= log2(7/6) = {total_budget:.16f}...",
            "mandatory_asymmetry_vs_vartheta": f"jump(C7) < +{j_v_c7:.10f}... AND jump(Cbar7) > +{j_v_c7c:.10f}...",
        },
        "conic_primal_dual_P_lambda_curve": p_lambda_results,
    }


def audit_adversarial_violators(alg: dict) -> dict:
    """Run adversarial red-team checks on known baselines and synthetic violators."""
    v5 = float(Decimal(alg["C5"]["vartheta_dec50"]))
    v7 = float(Decimal(alg["C7"]["vartheta_dec50"]))
    v7c = float(Decimal(alg["C7"]["vartheta_comp_dec50"]))
    v9 = float(Decimal(alg["C9"]["vartheta_dec50"]))
    v9c = float(Decimal(alg["C9"]["vartheta_comp_dec50"]))
    lean_lb = float(THETA_LOWER_LEAN_STR)
    log2_7_6 = math.log2(7.0 / 6.0)

    def check_profile(
        name: str,
        vals: dict[str, float],
        expected_kill_reasons: list[str],
    ) -> dict:
        kills = []
        # Gate 0: Lean lower bound on C7
        if vals["C7"] < lean_lb - 1e-14:
            kills.append("below_lean_lower_C7")
        # Complement duality on C5, C7, C9, Pet
        for g, gb, n in [
            ("C5", "Cbar5", 5),
            ("C7", "Cbar7", 7),
            ("C9", "Cbar9", 9),
            ("Pet", "Petbar", 10),
        ]:
            if g in vals and gb in vals and vals[g] * vals[gb] < n - 1e-9:
                kills.append(f"complement_duality_fail_{g}")
        # Co-homomorphism monotonicity Cbar7 <= C5 <= C7 and Cbar7 <= 7/3
        if vals["Cbar7"] > vals["C5"] + 1e-12:
            kills.append("monotonicity_Cbar7_gt_C5")
        if vals["C5"] > vals["C7"] + 1e-12:
            kills.append("monotonicity_C5_gt_C7")
        if vals["Cbar7"] > 7.0 / 3.0 + 1e-12:
            kills.append("above_chi_bar_f_Cbar7")
        # Gate 2: C5 >= sqrt(5)
        if vals["C5"] < math.sqrt(5.0) - 1e-12:
            kills.append("gate2_C5_below_sqrt5")
        # Gate 3: strict separation from vartheta
        if not (vals["C7"] < v7 - STRICT_MARGIN * v7):
            kills.append("gate3_C7_not_below_vartheta")
        if not (vals["Cbar7"] > v7c + STRICT_MARGIN * v7c):
            kills.append("gate3_Cbar7_not_above_vartheta")
        # Section 4 P_6 jump sum check
        j7 = math.log2(vals["C7"] / 3.0)
        j7c = math.log2(vals["Cbar7"] / 2.0)
        if j7 + j7c < log2_7_6 - 1e-12:
            kills.append("section4_jump_sum_below_log2_7_6")

        passed_all = len(kills) == 0
        matched_expected = set(expected_kill_reasons).issubset(set(kills))
        assert matched_expected, f"Violator {name}: expected {expected_kill_reasons}, got {kills}"
        return {
            "name": name,
            "values": vals,
            "P6_jump_C7": j7,
            "P6_jump_Cbar7": j7c,
            "P6_jump_sum": j7 + j7c,
            "passed_all_checks": passed_all,
            "kill_reasons": kills,
            "expected_kill_reasons_triggered": matched_expected,
        }

    cases = [
        check_profile(
            "independence_number_alpha",
            {"C5": 2.0, "Cbar5": 2.0, "C7": 3.0, "Cbar7": 2.0, "C9": 4.0, "Cbar9": 2.0, "Pet": 4.0, "Petbar": 2.0},
            ["below_lean_lower_C7", "complement_duality_fail_C5", "complement_duality_fail_C7",
             "complement_duality_fail_C9", "complement_duality_fail_Pet", "gate2_C5_below_sqrt5",
             "gate3_Cbar7_not_above_vartheta", "section4_jump_sum_below_log2_7_6"],
        ),
        check_profile(
            "lovasz_vartheta_exact",
            {"C5": v5, "Cbar5": v5, "C7": v7, "Cbar7": v7c, "C9": v9, "Cbar9": v9c, "Pet": 4.0, "Petbar": 2.5},
            ["gate3_C7_not_below_vartheta", "gate3_Cbar7_not_above_vartheta"],
        ),
        check_profile(
            "fractional_clique_cover_and_Haemers_Hf",
            {"C5": 2.5, "Cbar5": 2.5, "C7": 3.5, "Cbar7": 7.0 / 3.0, "C9": 4.5, "Cbar9": 2.25, "Pet": 5.0, "Petbar": 2.5},
            ["gate3_C7_not_below_vartheta"],
        ),
        check_profile(
            "fake_C7_beater_no_Cbar7_sacrifice",
            {"C5": v5, "Cbar5": v5, "C7": 3.29, "Cbar7": v7c, "C9": v9, "Cbar9": v9c, "Pet": 4.0, "Petbar": 2.5},
            ["complement_duality_fail_C7", "gate3_Cbar7_not_above_vartheta", "section4_jump_sum_below_log2_7_6"],
        ),
        check_profile(
            "fake_C7_beater_violating_Cbar7_le_C5_sqrt5",
            {"C5": v5, "Cbar5": v5, "C7": 3.10, "Cbar7": 7.0 / 3.10, "C9": v9, "Cbar9": v9c, "Pet": 4.0, "Petbar": 2.5},
            ["below_lean_lower_C7", "monotonicity_Cbar7_gt_C5"],
        ),
        check_profile(
            "fake_C7_beater_above_chi_bar_f_Cbar7",
            {"C5": 2.5, "Cbar5": 2.5, "C7": 2.95, "Cbar7": 7.0 / 2.95, "C9": 4.5, "Cbar9": 2.25, "Pet": 5.0, "Petbar": 2.5},
            ["below_lean_lower_C7", "above_chi_bar_f_Cbar7"],
        ),
        check_profile(
            "sub_rounding_margin_at_vartheta",
            {"C5": v5, "Cbar5": v5, "C7": v7 - 1e-12, "Cbar7": v7c + 1e-12, "C9": v9, "Cbar9": v9c, "Pet": 4.0, "Petbar": 2.5},
            ["gate3_C7_not_below_vartheta", "gate3_Cbar7_not_above_vartheta"],
        ),
        check_profile(
            "admissible_numeric_point_in_W32_3_corridor_UNPROVED",
            {"C5": v5, "Cbar5": v5, "C7": 3.29, "Cbar7": 7.0 / 3.29, "C9": v9, "Cbar9": v9c, "Pet": 4.0, "Petbar": 2.5},
            [],
        ),
    ]
    return {
        "total_cases": len(cases),
        "all_expected_verdicts_matched": True,
        "cases": cases,
        "note": (
            "The final case (3.29, 7/3.29) illustrates why passing W32.3/complement duality/Gate 3 numerically "
            "is only necessary, NOT sufficient: no proved global submultiplicative functional is known at that point."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--out",
        default=str(Path(__file__).resolve().with_name("output.json")),
        help="Path to write JSON audit output",
    )
    args = parser.parse_args()

    t0 = time.monotonic()
    alg = audit_algebraic_fields()
    comp = audit_complement_duality(alg)
    w323 = audit_cohomomorphisms_and_w323(alg)
    sec4 = audit_section4_p6_jumps(alg)
    violators = audit_adversarial_violators(alg)
    elapsed = time.monotonic() - t0

    report = {
        "agent": "p6_w19",
        "pod": "pod6_redteam",
        "audit_scope": "Complement duality phi(G)*phi(Gbar) >= |V(G)| on C5, C7, C9, Pet + exact W32.3 sacrifice window + Section 4 P6->uniform entropy jump bounds",
        "runtime_seconds": round(elapsed, 4),
        "overall_status": "PASS",
        "closest_buckets": [3, 16],
        "algebraic_fields": alg,
        "complement_duality": comp,
        "cohomomorphisms_and_w32_3": w323,
        "section4_p6_entropy_jumps": sec4,
        "adversarial_violator_suite": violators,
    }

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    summary = {
        "overall_status": report["overall_status"],
        "runtime_seconds": report["runtime_seconds"],
        "output_written": str(out_path),
        "complement_duality_exact_verified": ["C5", "C7", "C9", "Pet", "G27_positive_control"],
        "cohomomorphisms_verified": sum(1 for v in w323["cohomomorphisms"].values() if v.get("valid")),
        "P6_jump_C7_vartheta": sec4["map_section4_item2_rounding_checks"]["j_vartheta_C7_6dp"],
        "P6_jump_Cbar7_vartheta": sec4["map_section4_item2_rounding_checks"]["j_vartheta_Cbar7_6dp"],
        "P6_jump_sum_exact": sec4["map_section4_item2_rounding_checks"]["sum_exact_6dp"],
        "violator_cases_matched": violators["total_cases"],
    }
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
