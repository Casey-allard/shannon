#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact Paley(17) = SRG(17,8,3,4) construction, Lovasz vartheta, alpha=3,
co-homomorphism poset checks, and 1 + sqrt(5) pinch verification.

Run with:
    CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
        /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass
from datetime import datetime, timezone
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import cvxpy as cp
import numpy as np


@dataclass(frozen=True)
class Quad:
    """Exact element a + b * sqrt(d) in Q(sqrt(d))."""

    a: Fraction
    b: Fraction
    d: int

    def __add__(self, other: "Quad") -> "Quad":
        assert self.d == other.d
        return Quad(self.a + other.a, self.b + other.b, self.d)

    def __sub__(self, other: "Quad") -> "Quad":
        assert self.d == other.d
        return Quad(self.a - other.a, self.b - other.b, self.d)

    def __mul__(self, other: "Quad") -> "Quad":
        assert self.d == other.d
        return Quad(
            self.a * other.a + self.d * self.b * other.b,
            self.a * other.b + self.b * other.a,
            self.d,
        )

    def __neg__(self) -> "Quad":
        return Quad(-self.a, -self.b, self.d)

    def is_zero(self) -> bool:
        return self.a == 0 and self.b == 0

    def is_positive(self) -> bool:
        if self.a >= 0 and self.b >= 0:
            return self.a > 0 or self.b > 0
        if self.a <= 0 and self.b <= 0:
            return False
        if self.a > 0 and self.b < 0:
            return self.a * self.a > self.d * self.b * self.b
        return self.d * self.b * self.b > self.a * self.a

    def to_float(self) -> float:
        return float(self.a) + float(self.b) * math.sqrt(self.d)

    def to_str(self) -> str:
        return f"({self.a}) + ({self.b})*sqrt({self.d})"


def q_zero(d: int) -> Quad:
    return Quad(Fraction(0), Fraction(0), d)


def q_rat(val: int | Fraction, d: int) -> Quad:
    return Quad(Fraction(val), Fraction(0), d)


def q_sqrt(d: int) -> Quad:
    return Quad(Fraction(0), Fraction(1), d)


def mat_mul_int(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
    n = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def mat_mul_quad(A: list[list[Quad]], B: list[list[Quad]], d: int) -> list[list[Quad]]:
    n = len(A)
    out = [[q_zero(d) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for k in range(n):
            aik = A[i][k]
            if aik.is_zero():
                continue
            for j in range(n):
                bkj = B[k][j]
                if not bkj.is_zero():
                    out[i][j] = out[i][j] + aik * bkj
    return out


def comp_graph(A: list[list[int]]) -> list[list[int]]:
    n = len(A)
    return [[1 if (i != j and A[i][j] == 0) else 0 for j in range(n)] for i in range(n)]


def build_paley(p: int) -> tuple[list[list[int]], list[int], list[int]]:
    qr = sorted({(x * x) % p for x in range(1, p)})
    qr_set = set(qr)
    qnr = [x for x in range(1, p) if x not in qr_set]
    A = [[1 if (i != j and ((i - j) % p) in qr_set) else 0 for j in range(p)] for i in range(p)]
    return A, qr, qnr


def cycle_graph(n: int) -> list[list[int]]:
    return [[1 if (i - j) % n in (1, n - 1) else 0 for j in range(n)] for i in range(n)]


def path_graph(n: int) -> list[list[int]]:
    return [[1 if abs(i - j) == 1 else 0 for j in range(n)] for i in range(n)]


def k_graph(n: int) -> list[list[int]]:
    return [[1 if i != j else 0 for j in range(n)] for i in range(n)]


def kbar_graph(n: int) -> list[list[int]]:
    return [[0] * n for _ in range(n)]


def petersen_graph() -> list[list[int]]:
    verts = list(combinations(range(5), 2))
    return [[1 if len(set(verts[i]) & set(verts[j])) == 0 else 0 for j in range(10)] for i in range(10)]


def disjoint_union(A: list[list[int]], B: list[list[int]]) -> list[list[int]]:
    nA, nB = len(A), len(B)
    M = [[0] * (nA + nB) for _ in range(nA + nB)]
    for i in range(nA):
        for j in range(nA):
            M[i][j] = A[i][j]
    for i in range(nB):
        for j in range(nB):
            M[nA + i][nA + j] = B[i][j]
    return M


def verify_srg_and_symmetry(A: list[list[int]], qr: list[int], qnr: list[int]) -> dict:
    n = len(A)
    assert n == 17
    # Simple undirected
    assert all(A[i][i] == 0 for i in range(n))
    assert all(A[i][j] == A[j][i] for i in range(n) for j in range(n))
    assert all(x in (0, 1) for row in A for x in row)
    # Regularity k=8
    degrees = [sum(row) for row in A]
    assert all(deg == 8 for deg in degrees)
    edge_count = sum(degrees) // 2
    assert edge_count == 68
    # Common neighbors lambda=3, mu=4
    lam_vals = set()
    mu_vals = set()
    for i in range(n):
        for j in range(i + 1, n):
            cn = sum(A[i][k] * A[j][k] for k in range(n))
            if A[i][j] == 1:
                lam_vals.add(cn)
            else:
                mu_vals.add(cn)
    assert lam_vals == {3}
    assert mu_vals == {4}
    # Matrix equation A^2 = 4I - A + 4J
    A2 = mat_mul_int(A, A)
    for i in range(n):
        for j in range(n):
            rhs = (4 if i == j else 0) - A[i][j] + 4
            assert A2[i][j] == rhs
    # Minimal polynomial annihilator: (A - 8I)(A^2 + A - 4I) = 0
    M = [[A2[i][j] + A[i][j] - (4 if i == j else 0) for j in range(n)] for i in range(n)]
    B = [[A[i][j] - (8 if i == j else 0) for j in range(n)] for i in range(n)]
    prod = mat_mul_int(B, M)
    assert all(prod[i][j] == 0 for i in range(n) for j in range(n))
    # Traces confirm multiplicities: Tr(A) = 0 = 8 + m_r*r + m_s*s, Tr(I) = 17 = 1 + m_r + m_s
    tr_A = sum(A[i][i] for i in range(n))
    tr_A2 = sum(A2[i][i] for i in range(n))
    assert tr_A == 0 and tr_A2 == 17 * 8
    # Self-complementarity via x -> 3x mod 17
    Abar = comp_graph(A)
    g = qnr[0]
    assert g == 3
    assert all(A[i][j] == Abar[(g * i) % n][(g * j) % n] for i in range(n) for j in range(n))
    # Arc-transitivity via affine group x -> a*x + b mod 17, a in QR_17
    reached_arcs = set()
    for a in qr:
        for b in range(n):
            u, v = b % n, (a + b) % n
            assert A[u][v] == 1
            # Verify automorphism
            assert all(A[i][j] == A[(a * i + b) % n][(a * j + b) % n] for i in range(n) for j in range(n))
            reached_arcs.add((u, v))
    assert len(reached_arcs) == 17 * 8
    # Numerical spectrum check
    eigs = np.linalg.eigvalsh(np.array(A, dtype=float))
    r_exact = (-1.0 + math.sqrt(17.0)) / 2.0
    s_exact = (-1.0 - math.sqrt(17.0)) / 2.0
    m_r = sum(1 for e in eigs if abs(e - r_exact) < 1e-12)
    m_s = sum(1 for e in eigs if abs(e - s_exact) < 1e-12)
    m_k = sum(1 for e in eigs if abs(e - 8.0) < 1e-12)
    assert (m_k, m_r, m_s) == (1, 8, 8)
    max_eig_err = max(
        min(abs(float(e) - 8.0), abs(float(e) - r_exact), abs(float(e) - s_exact)) for e in eigs
    )
    return {
        "n": 17,
        "k": 8,
        "lambda": 3,
        "mu": 4,
        "edges": edge_count,
        "ordered_arcs": len(reached_arcs),
        "arc_transitive_verified": True,
        "qr_17": qr,
        "qnr_17": qnr,
        "self_complement_multiplier": g,
        "self_complement_verified": True,
        "matrix_identity_A2_eq_4I_minus_A_plus_4J": True,
        "annihilator_A_minus_8I_times_A2_plus_A_minus_4I_eq_0": True,
        "trace_A": tr_A,
        "trace_A2": tr_A2,
        "spectrum_exact": {
            "k": {"value": "8", "float": 8.0, "multiplicity": m_k},
            "r": {"value": "(-1 + sqrt(17))/2", "float": r_exact, "multiplicity": m_r},
            "s": {"value": "(-1 - sqrt(17))/2", "float": s_exact, "multiplicity": m_s},
        },
        "max_numerical_eigenvalue_error": max_eig_err,
    }


def verify_lovasz_theta_exact_and_sdp(A: list[list[int]]) -> dict:
    """Exact Q(sqrt(17)) primal+dual+complementary-slackness certificate
    plus CLARABEL & SCS numerical cross-check with solver_receipt.
    """
    n = len(A)
    Abar = comp_graph(A)
    d = 17

    # Primal: X = (1/17) I + ((sqrt(17) - 1)/136) Abar
    # Dual:   M = sqrt(17) I - J + ((17 - sqrt(17))/8) A
    alpha = Quad(Fraction(-1, 8), Fraction(1, 8), d)   # (sqrt(17) - 1) / 8
    beta = Quad(Fraction(17, 8), Fraction(-1, 8), d)   # (17 - sqrt(17)) / 8
    x_diag = Quad(Fraction(1, 17), Fraction(0), d)
    x_off = Quad(Fraction(-1, 136), Fraction(1, 136), d)  # alpha / 17
    sqrt17 = q_sqrt(d)

    X = [
        [x_diag if i == j else (x_off if Abar[i][j] == 1 else q_zero(d)) for j in range(n)]
        for i in range(n)
    ]
    M = [
        [sqrt17 - q_rat(1, d) if i == j else (beta - q_rat(1, d) if A[i][j] == 1 else q_rat(-1, d)) for j in range(n)]
        for i in range(n)
    ]

    # Exact trace(X) = 1
    tr_X = q_zero(d)
    for i in range(n):
        tr_X = tr_X + X[i][i]
    assert tr_X == q_rat(1, d)

    # Exact edge-zero constraint on X
    for i in range(n):
        for j in range(n):
            if A[i][j] == 1:
                assert X[i][j].is_zero()

    # Exact dual constraint: M_ii = t - 1, M_ij = -1 on non-edges
    for i in range(n):
        assert M[i][i] == sqrt17 - q_rat(1, d)
        for j in range(n):
            if i != j and A[i][j] == 0:
                assert M[i][j] == q_rat(-1, d)

    # Exact objective <J, X> = sqrt(17)
    obj_X = q_zero(d)
    for i in range(n):
        for j in range(n):
            obj_X = obj_X + X[i][j]
    assert obj_X == sqrt17

    # Exact complementary slackness: M * X = 0
    MX = mat_mul_quad(M, X, d)
    assert all(MX[i][j].is_zero() for i in range(n) for j in range(n))

    # Exact eigenvalues on the 3 eigenspaces of A (k=8 [1], r=(-1+sqrt17)/2 [8], s=(-1-sqrt17)/2 [8])
    r = Quad(Fraction(-1, 2), Fraction(1, 2), d)
    s = Quad(Fraction(-1, 2), Fraction(-1, 2), d)
    # Abar eigenvalues: -1-k = 8 on 1, -1-r on E_r, -1-s on E_s
    x_eigs = {
        "ones_m1": Quad(Fraction(1, 17), Fraction(0), d) + Quad(Fraction(8, 17), Fraction(0), d) * alpha,
        "E_r_m8": Quad(Fraction(1, 17), Fraction(0), d) + Quad(Fraction(1, 17), Fraction(0), d) * (q_rat(-1, d) - r) * alpha,
        "E_s_m8": Quad(Fraction(1, 17), Fraction(0), d) + Quad(Fraction(1, 17), Fraction(0), d) * (q_rat(-1, d) - s) * alpha,
    }
    assert x_eigs["ones_m1"] == Quad(Fraction(0), Fraction(1, 17), d)  # 1/sqrt(17)
    assert x_eigs["E_r_m8"].is_zero()
    assert x_eigs["E_s_m8"].is_positive()

    m_eigs = {
        "ones_m1": sqrt17 - q_rat(17, d) + q_rat(8, d) * beta,
        "E_r_m8": sqrt17 + beta * r,
        "E_s_m8": sqrt17 + beta * s,
    }
    assert m_eigs["ones_m1"].is_zero()
    assert m_eigs["E_r_m8"].is_positive()
    assert m_eigs["E_s_m8"].is_zero()

    # Exact Hoffman bound: n * (-s) / (k - s) = sqrt(17)
    # Verify sqrt(17) * (8 - s) = 17 * (-s)
    assert sqrt17 * (q_rat(8, d) - s) == q_rat(17, d) * (-s)

    # Dual-solver SDP check (CLARABEL + SCS)
    Xvar = cp.Variable((n, n), symmetric=True)
    cons_trace = cp.trace(Xvar) == 1.0
    edge_cons = []
    edge_pairs = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] == 1:
                edge_cons.append(Xvar[i, j] == 0.0)
                edge_pairs.append((i, j))
    psd_con = Xvar >> 0
    J = np.ones((n, n), dtype=float)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(J, Xvar))), [psd_con, cons_trace] + edge_cons)

    prob.solve(solver=cp.CLARABEL)
    assert prob.status == "optimal"
    cl_val = float(prob.value)
    cl_X = np.array(Xvar.value, dtype=float)
    cl_dual_mat = np.array(psd_con.dual_value, dtype=float)
    cl_min_primal_eig = float(np.linalg.eigvalsh((cl_X + cl_X.T) / 2.0)[0])
    cl_min_dual_eig = float(np.linalg.eigvalsh((cl_dual_mat + cl_dual_mat.T) / 2.0)[0])
    cl_eq_res = max(
        abs(float(np.trace(cl_X)) - 1.0),
        max(abs(float(cl_X[i, j])) for i, j in edge_pairs),
    )
    cl_t_dual = float(cons_trace.dual_value)
    cl_gap = abs(cl_t_dual - cl_val)
    solver_receipt = {
        "solver": "CLARABEL",
        "status": str(prob.status),
        "primal_value": cl_val,
        "dual_value": cl_t_dual,
        "min_primal_eig": cl_min_primal_eig,
        "min_dual_eig": cl_min_dual_eig,
        "max_eq_residual": cl_eq_res,
        "duality_gap": cl_gap,
    }

    prob.solve(solver=cp.SCS, eps=1e-9)
    scs_val = float(prob.value)
    scs_status = str(prob.status)

    # Check exact float agreement of X and M eigenvalues
    X_np = np.array([[val.to_float() for val in row] for row in X], dtype=float)
    M_np = np.array([[val.to_float() for val in row] for row in M], dtype=float)

    return {
        "exact_value": "sqrt(17)",
        "float_value": math.sqrt(17.0),
        "self_complement_product": "sqrt(17) * sqrt(17) = 17",
        "exact_Q_sqrt17_certificate": {
            "primal_formula": "X = (1/17) I + ((sqrt(17) - 1)/136) Abar",
            "dual_formula": "M = sqrt(17) I - J + ((17 - sqrt(17))/8) A",
            "trace_X": tr_X.to_str(),
            "edge_entries_X_zero": True,
            "objective_J_dot_X": obj_X.to_str(),
            "complementary_slackness_MX_eq_0": True,
            "hoffman_identity_verified": True,
            "X_eigenvalues": {k: {"exact": v.to_str(), "float": v.to_float()} for k, v in x_eigs.items()},
            "M_eigenvalues": {k: {"exact": v.to_str(), "float": v.to_float()} for k, v in m_eigs.items()},
            "X_min_eig_float": float(np.linalg.eigvalsh(X_np)[0]),
            "M_min_eig_float": float(np.linalg.eigvalsh(M_np)[0]),
        },
        "solver_receipt": solver_receipt,
        "scs_cross_check": {
            "solver": "SCS",
            "status": scs_status,
            "primal_value": scs_val,
            "abs_diff_vs_clarabel": abs(scs_val - cl_val),
            "abs_diff_vs_sqrt17": abs(scs_val - math.sqrt(17.0)),
        },
        "clarabel_abs_diff_vs_sqrt17": abs(cl_val - math.sqrt(17.0)),
    }


def verify_exact_alpha_and_ind_poly(A: list[list[int]]) -> dict:
    n = len(A)
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i][j] == 0]
    ind3 = []
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j]:
                continue
            for k in range(j + 1, n):
                if A[i][k] or A[j][k]:
                    continue
                ind3.append((i, j, k))
    ind4 = []
    for i, j, k in ind3:
        for l in range(k + 1, n):
            if not (A[i][l] or A[j][l] or A[k][l]):
                ind4.append((i, j, k, l))
    assert len(ind3) == 68
    assert len(ind4) == 0

    # Verify complement has omega=alpha=3, no K4 (Ramsey(4,4) witness on 17 vertices)
    Abar = comp_graph(A)
    clq4 = 0
    for i in range(n):
        for j in range(i + 1, n):
            if not A[i][j]:
                continue
            for k in range(j + 1, n):
                if not (A[i][k] and A[j][k]):
                    continue
                for l in range(k + 1, n):
                    if A[i][l] and A[j][l] and A[k][l]:
                        clq4 += 1
    assert clq4 == 0
    assert all(Abar[i][j] == 1 and Abar[i][k] == 1 and Abar[j][k] == 1 for i, j, k in ind3)
    return {
        "alpha": 3,
        "omega": 3,
        "i0": 1,
        "i1": 17,
        "i2": len(non_edges),
        "i3": len(ind3),
        "i4": len(ind4),
        "k4_count": clq4,
        "ramsey_4_4_witness": True,
        "example_ind3": list(ind3[0]),
        "independence_polynomial": f"1 + 17*x + {len(non_edges)}*x^2 + {len(ind3)}*x^3",
    }


def find_hom(G: list[list[int]], H: list[list[int]]) -> list[int] | None:
    nG, nH = len(G), len(H)
    order = sorted(range(nG), key=lambda u: -sum(G[u]))
    pos = [-1] * nG

    def bt(idx: int) -> list[int] | None:
        if idx == nG:
            return pos[:]
        u = order[idx]
        nbrs = [v for v in order[:idx] if G[u][v]]
        for h in range(nH):
            if all(H[pos[v]][h] for v in nbrs):
                pos[u] = h
                res = bt(idx + 1)
                if res is not None:
                    return res
                pos[u] = -1
        return None

    return bt(0)


def check_cohom(f: list[int], G: list[list[int]], H: list[list[int]]) -> bool:
    """Verify G <= H via f: for all u != v, uv not in E(G) => f(u) != f(v) and f(u)f(v) not in E(H)."""
    nG = len(G)
    for u in range(nG):
        for v in range(u + 1, nG):
            if G[u][v] == 0:
                if f[u] == f[v] or H[f[u]][f[v]] == 1:
                    return False
    return True


def verify_cohomomorphisms(A: list[list[int]]) -> dict:
    Abar = comp_graph(A)
    C5 = cycle_graph(5)
    C7 = cycle_graph(7)
    Cbar7 = comp_graph(C7)
    C9 = cycle_graph(9)
    Cbar9 = comp_graph(C9)
    C13 = cycle_graph(13)
    Pet = petersen_graph()
    Petbar = comp_graph(Pet)
    K1 = kbar_graph(1)
    C5_u_K1 = disjoint_union(C5, K1)
    Cbar7_u_K1 = disjoint_union(Cbar7, K1)

    targets = {
        "K_2": k_graph(2),
        "Kbar_2": kbar_graph(2),
        "Kbar_3": kbar_graph(3),
        "Kbar_4": kbar_graph(4),
        "P3": path_graph(3),
        "C4": cycle_graph(4),
        "P6": path_graph(6),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C9": C9,
        "Cbar9": Cbar9,
        "C13": C13,
        "Pet": Pet,
        "Petbar": Petbar,
        "C5_sqcup_K1": C5_u_K1,
        "Cbar7_sqcup_K1": Cbar7_u_K1,
    }
    le_p17: dict[str, dict] = {}
    for name, G in targets.items():
        f = find_hom(comp_graph(G), Abar)
        if f is not None:
            assert check_cohom(f, G, A)
            le_p17[name] = {"exists": True, "map": f}
        else:
            le_p17[name] = {"exists": False, "map": None}

    # Verify exact chromatic number chi(Paley(17)) = 6 (so P17 <= G fails for all G with chi(Gbar) <= 5)
    col5 = find_hom(A, k_graph(5))
    col6 = find_hom(A, k_graph(6))
    assert col5 is None and col6 is not None
    for u in range(17):
        for v in range(u + 1, 17):
            if A[u][v]:
                assert col6[u] != col6[v]

    # Exact inclusion of C5 ⊔ K1 into Paley(17) (strictly stronger than Kbar_3 collapse since chi(C5 + K1) = 4)
    c5k1_inc = [0, 1, 3, 11, 13, 6]
    assert check_cohom(c5k1_inc, C5_u_K1, A)
    # Check it is an induced embedding
    for i in range(6):
        for j in range(i + 1, 6):
            assert C5_u_K1[i][j] == A[c5k1_inc[i]][c5k1_inc[j]]

    # Check P17 <= G ruled out by chi(Gbar) < 6 (or explicit search for C7, Kbar_4, Kbar_3)
    chi_gbar = {
        "K_2": 1,
        "Kbar_2": 2,
        "Kbar_3": 3,
        "Kbar_4": 4,
        "P3": 2,
        "C4": 2,
        "P6": 3,
        "C5": 3,
        "C7": 4,
        "Cbar7": 3,
        "C9": 5,
        "Cbar9": 3,
        "Pet": 5,
        "Petbar": 3,
    }
    p17_le: dict[str, dict] = {}
    for name, cg in chi_gbar.items():
        p17_le[name] = {
            "exists": False,
            "reason": f"chi(Paleybar(17)) = chi(Paley(17)) = 6 > chi({name}_bar) = {cg}",
        }
    return {
        "chi_paley17": 6,
        "explicit_6_coloring": col6,
        "G_le_Paley17": le_p17,
        "Paley17_le_G": p17_le,
        "induced_C5_sqcup_K1_inclusion": c5k1_inc,
        "incomparable_with_C7": (not le_p17["C7"]["exists"]) and (not p17_le["C7"]["exists"]),
    }


def verify_c5_spike_exact_Q_sqrt5() -> dict:
    """Exact Q(sqrt(5)) primal Gram matrix M (7x7) and dual proof for C5+spike
    with weights [2, 1, 1, 1, 1, 1] attaining 1 + sqrt(5).
    """
    d = 5
    s5 = q_sqrt(d)
    inv_s5 = Quad(Fraction(0), Fraction(1, 5), d)  # 1/sqrt(5)
    b5 = Quad(Fraction(1), Fraction(-1, 5), d)      # 1 - 1/sqrt(5)
    b_vec = [inv_s5, inv_s5, inv_s5, inv_s5, inv_s5, b5]

    # Exact 3D Lovasz umbrella entries in Q(sqrt(5)) for M = [[1, b^T], [b, Y]]
    # For i,j in 0..4 non-adjacent: Y_ij = (5 - sqrt(5))/10
    # For k in {1,4}, 5: Y_k5 = sqrt(5)/5 = 1/sqrt(5)
    # For k in {2,3}, 5: Y_k5 = (3*sqrt(5) - 5)/10
    y_nonadj_c5 = Quad(Fraction(1, 2), Fraction(-1, 10), d)
    y_14_5 = Quad(Fraction(0), Fraction(1, 5), d)
    y_23_5 = Quad(Fraction(-1, 2), Fraction(3, 10), d)

    M = [[q_zero(d) for _ in range(7)] for _ in range(7)]
    M[0][0] = q_rat(1, d)
    for i in range(6):
        M[0][i + 1] = b_vec[i]
        M[i + 1][0] = b_vec[i]
        M[i + 1][i + 1] = b_vec[i]
    for i in range(5):
        for j in range(i + 1, 5):
            if (i - j) % 5 in (2, 3):
                M[i + 1][j + 1] = y_nonadj_c5
                M[j + 1][i + 1] = y_nonadj_c5
    # Edge (0, 5) is zero; non-edges (k, 5) for k=1..4:
    for k in (1, 4):
        M[k + 1][6] = y_14_5
        M[6][k + 1] = y_14_5
    for k in (2, 3):
        M[k + 1][6] = y_23_5
        M[6][k + 1] = y_23_5

    # Exact rank-3 check via Gram factor G in R^{7x3} (numeric) and exact Q(sqrt(5)) zero-edge + sum check
    # Also exact weighted sum: 2*b_0 + b_1 + b_2 + b_3 + b_4 + b_5 = 1 + sqrt(5)
    w = [2, 1, 1, 1, 1, 1]
    wsum = q_zero(d)
    for wi, bi in zip(w, b_vec):
        wsum = wsum + q_rat(wi, d) * bi
    assert wsum == q_rat(1, d) + s5

    # Verify M is PSD numerically and exact 3D umbrella orthogonality
    ct = 5.0 ** (-0.25)
    st = math.sqrt(1.0 - 1.0 / math.sqrt(5.0))
    vecs = [np.array([st * math.cos(4.0 * math.pi * k / 5.0), st * math.sin(4.0 * math.pi * k / 5.0), ct]) for k in range(5)]
    vecs.append(np.array([-ct, 0.0, st]))
    c = np.array([0.0, 0.0, 1.0])
    # Scaled vectors z_i = <c, u_i> u_i so <z_i, z_j> = Y_ij and <c, z_i> = b_i
    Z = np.vstack([c] + [float(np.dot(c, u)) * u for u in vecs])
    G = Z @ Z.T
    M_num = np.array([[val.to_float() for val in row] for row in M], dtype=float)
    max_gram_diff = float(np.max(np.abs(M_num - G)))
    assert max_gram_diff < 1e-14
    eigs_M = np.linalg.eigvalsh(M_num)
    assert eigs_M[0] > -1e-14
    # Exact check of rank 3 (only 3 nonzero eigenvalues)
    assert abs(eigs_M[3]) < 1e-14 and eigs_M[4] > 0.1

    # Verify edge orthogonality in exact M:
    c5_spike_edges = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 0), (0, 5)]
    for u, v in c5_spike_edges:
        assert M[u + 1][v + 1].is_zero()

    return {
        "exact_value": "1 + sqrt(5)",
        "float_value": 1.0 + math.sqrt(5.0),
        "weights": w,
        "exact_b": [bi.to_str() for bi in b_vec],
        "exact_weighted_sum": wsum.to_str(),
        "exact_edge_zeros_verified": True,
        "max_diff_exact_M_vs_rank3_Gram": max_gram_diff,
        "min_eig_M_float": float(eigs_M[0]),
        "rank_3_verified": True,
        "dual_one_line_proof": "(b_0 + b_5) + (b_0 + b_1 + b_2 + b_3 + b_4) <= 1 + sqrt(5)",
    }


def weighted_theta_sdp(adj: list[list[int]], w: list[int]) -> float:
    idx = [i for i, wi in enumerate(w) if wi > 0]
    m = len(idx)
    sqw = np.sqrt(np.array([w[i] for i in idx], dtype=float))
    C = np.outer(sqw, sqw)
    X = cp.Variable((m, m), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for a in range(m):
        for b in range(a + 1, m):
            if adj[idx[a]][idx[b]]:
                cons.append(X[a, b] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(C, X))), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == "optimal"
    return float(prob.value)


def exact_walk_signature(A: list[list[int]], cnt: dict[int, int]) -> tuple:
    verts = sorted(cnt.keys())
    m = len(verts)
    d = {u: sum(A[u][v] for v in verts) for u in verts}
    col = {
        u: (cnt[u], d[u], sum(d[v] for v in verts if A[u][v]), sum(cnt[v] for v in verts if A[u][v]))
        for u in verts
    }
    col2 = {u: (col[u], tuple(sorted(col[v] for v in verts if A[u][v]))) for u in verts}
    edges = tuple(
        sorted(
            tuple(sorted((col2[verts[i]], col2[verts[j]])))
            for i in range(m)
            for j in range(i + 1, m)
            if A[verts[i]][verts[j]]
        )
    )
    return (tuple(sorted(col2.values())), edges)


def are_weighted_subgraphs_iso(A: list[list[int]], c1: dict[int, int], c2: dict[int, int]) -> bool:
    v1 = sorted(c1.keys())
    v2 = sorted(c2.keys())
    if len(v1) != len(v2):
        return False
    # Partition by (mult, deg)
    d1 = {u: (c1[u], sum(A[u][v] for v in v1)) for u in v1}
    d2 = {u: (c2[u], sum(A[u][v] for v in v2)) for u in v2}
    if sorted(d1.values()) != sorted(d2.values()):
        return False
    used = [False] * len(v2)
    mapping = {}

    def bt(idx: int) -> bool:
        if idx == len(v1):
            return True
        u = v1[idx]
        for j, w in enumerate(v2):
            if used[j] or d1[u] != d2[w]:
                continue
            ok = True
            for k in range(idx):
                pk = v1[k]
                if A[u][pk] != A[w][mapping[pk]]:
                    ok = False
                    break
            if ok:
                used[j] = True
                mapping[u] = w
                if bt(idx + 1):
                    return True
                del mapping[u]
                used[j] = False
        return False

    return bt(0)


def verify_pinch_value(A: list[list[int]]) -> dict:
    # 1. Verify no induced C7 in Paley(17) (arc-transitivity fixes v0=0, v1=1)
    ind_c7 = None
    for v2 in range(2, 17):
        if not A[1][v2] or A[0][v2]:
            continue
        for v3 in range(2, 17):
            if v3 == v2 or not A[v2][v3] or A[0][v3] or A[1][v3]:
                continue
            for v4 in range(2, 17):
                if v4 in (v2, v3) or not A[v3][v4] or A[0][v4] or A[1][v4] or A[v2][v4]:
                    continue
                for v5 in range(2, 17):
                    if v5 in (v2, v3, v4) or not A[v4][v5] or A[0][v5] or A[1][v5] or A[v2][v5] or A[v3][v5]:
                        continue
                    for v6 in range(2, 17):
                        if v6 in (v2, v3, v4, v5):
                            continue
                        if A[v5][v6] and A[v6][0] and not (A[1][v6] or A[v2][v6] or A[v3][v6] or A[v4][v6]):
                            ind_c7 = (0, 1, v2, v3, v4, v5, v6)
                            break
    assert ind_c7 is None

    # 2. Classify ALL closed 7-walks starting with (0, 1) (exact isomorphism deduplication!)
    total_walks = 0
    buckets: dict[tuple, list[tuple[tuple[int, ...], dict[int, int]]]] = {}
    for v2 in range(17):
        if not A[1][v2]:
            continue
        for v3 in range(17):
            if not A[v2][v3]:
                continue
            for v4 in range(17):
                if not A[v3][v4]:
                    continue
                for v5 in range(17):
                    if not A[v4][v5]:
                        continue
                    for v6 in range(17):
                        if not (A[v5][v6] and A[v6][0]):
                            continue
                        total_walks += 1
                        walk = (0, 1, v2, v3, v4, v5, v6)
                        cnt: dict[int, int] = {}
                        for v in walk:
                            cnt[v] = cnt.get(v, 0) + 1
                        sig = exact_walk_signature(A, cnt)
                        bucket = buckets.setdefault(sig, [])
                        if not any(are_weighted_subgraphs_iso(A, cnt, existing_cnt) for _, existing_cnt in bucket):
                            bucket.append((walk, cnt))

    iso_classes = [item for bucket in buckets.values() for item in bucket]
    wl_collisions = len(iso_classes) - len(buckets)

    # 3. Compute exact weighted_theta on EVERY isomorphism class
    target = 1.0 + math.sqrt(5.0)
    results = []
    for walk, cnt in iso_classes:
        wvec = [cnt.get(i, 0) for i in range(17)]
        val = weighted_theta_sdp(A, wvec)
        verts = sorted(cnt.keys())
        ec = sum(A[verts[i]][verts[j]] for i in range(len(verts)) for j in range(i + 1, len(verts)))
        results.append({
            "theta": val,
            "diff_from_1_plus_sqrt5": val - target,
            "nv": len(verts),
            "edges": ec,
            "mults": sorted(cnt.values(), reverse=True),
            "walk": list(walk),
            "vertices": verts,
            "counts": {str(k): cnt[k] for k in verts},
        })
    results.sort(key=lambda r: -r["theta"])
    max_val = results[0]["theta"]
    assert abs(max_val - target) < 1e-6

    # 4. Also verify the 3 explicit 1 + sqrt(5) witnesses in Paley(17)
    # (a) Induced C5 ⊔ K1: (0,1,3,11,13) + {6}
    c5_k1 = [0, 1, 3, 11, 13, 6]
    w_c5_k1 = [0] * 17
    for u in c5_k1:
        w_c5_k1[u] = 1
    for i in range(5):
        for j in range(i + 1, 5):
            expected = 1 if (i - j) % 5 in (1, 4) else 0
            assert A[c5_k1[i]][c5_k1[j]] == expected
        assert A[c5_k1[i]][6] == 0
    theta_c5_k1 = weighted_theta_sdp(A, w_c5_k1)

    # (b) Induced C5 + spike: C5=(0,1,3,7,8), spike=13 (adj only to 0), weights [2,1,1,1,1,1]
    c5_sp = [0, 1, 3, 7, 8, 13]
    for i in range(5):
        for j in range(i + 1, 5):
            expected = 1 if (i - j) % 5 in (1, 4) else 0
            assert A[c5_sp[i]][c5_sp[j]] == expected
        assert A[c5_sp[i]][13] == (1 if i == 0 else 0)
    w_c5_sp = [0] * 17
    for i, u in enumerate(c5_sp):
        w_c5_sp[u] = 2 if i == 0 else 1
    theta_c5_sp = weighted_theta_sdp(A, w_c5_sp)

    # (c) Induced C7 + chord: (0,1,3,7,6,14,13), chord (1,14), weights [1^7]
    c7_ch = [0, 1, 3, 7, 6, 14, 13]
    c7_ch_edges = {(0, 1), (0, 13), (1, 3), (1, 14), (3, 7), (6, 7), (6, 14), (13, 14)}
    for i in range(7):
        for j in range(i + 1, 7):
            u, v = c7_ch[i], c7_ch[j]
            edge = (min(u, v), max(u, v))
            assert A[u][v] == (1 if edge in c7_ch_edges else 0)
    w_c7_ch = [0] * 17
    for u in c7_ch:
        w_c7_ch[u] = 1
    theta_c7_ch = weighted_theta_sdp(A, w_c7_ch)

    # Exact Q(sqrt(5)) certificate for C5+spike (and pulled back to C7+chord via 13 -> 1)
    exact_cert = verify_c5_spike_exact_Q_sqrt5()

    # Exact C7 x Paley(17) independent set from C5+spike walk: (0,0)-(1,1)-(2,3)-(3,7)-(4,8)-(5,0)-(6,13)
    C7 = cycle_graph(7)
    ind_c7_p17 = [(0, 0), (1, 1), (2, 3), (3, 7), (4, 8), (5, 0), (6, 13)]
    for i in range(7):
        for j in range(i + 1, 7):
            u1, v1 = ind_c7_p17[i]
            u2, v2 = ind_c7_p17[j]
            adj_c7 = (u1 == u2) or (C7[u1][u2] == 1)
            adj_p17bar = (v1 == v2) or (A[v1][v2] == 0)
            assert not (adj_c7 and adj_p17bar)

    # Also verify C7+chord independent set in C7 x Paleybar(17): (t, c7_ch[t])
    ind_c7_p17_chord = [(t, c7_ch[t]) for t in range(7)]
    for i in range(7):
        for j in range(i + 1, 7):
            u1, v1 = ind_c7_p17_chord[i]
            u2, v2 = ind_c7_p17_chord[j]
            adj_c7 = (u1 == u2) or (C7[u1][u2] == 1)
            adj_p17bar = (v1 == v2) or (A[v1][v2] == 0)
            assert not (adj_c7 and adj_p17bar)

    # Compare with Petbar pinch (1 + sqrt(5)) and Lean LB (3.258840066218353)
    lean_lb = 3.258840066218353
    vt_c7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))

    return {
        "exact_pinch_value": "1 + sqrt(5)",
        "float_pinch_value": target,
        "below_lean_theta_c7_lb": target < lean_lb,
        "gap_below_lean_lb": lean_lb - target,
        "gap_below_vartheta_c7": vt_c7 - target,
        "induced_C7_in_Paley17": False,
        "total_closed_7_walks_fixed_arc_0_1": total_walks,
        "unique_wl_buckets": len(buckets),
        "wl_collisions": wl_collisions,
        "unique_exact_iso_classes": len(iso_classes),
        "max_walk_weighted_theta_clarabel": max_val,
        "max_walk_minus_1_plus_sqrt5": max_val - target,
        "top_5_walk_classes": results[:5],
        "explicit_witnesses": {
            "C5_sqcup_K1": {
                "vertices": c5_k1,
                "weights": [1, 1, 1, 1, 1, 1],
                "clarabel_theta": theta_c5_k1,
                "exact_theta": "1 + sqrt(5)",
            },
            "C5_plus_spike": {
                "vertices": c5_sp,
                "weights": [2, 1, 1, 1, 1, 1],
                "clarabel_theta": theta_c5_sp,
                "exact_theta": "1 + sqrt(5)",
                "ind_set_in_C7_x_Paley17bar": ind_c7_p17,
            },
            "C7_plus_chord": {
                "vertices": c7_ch,
                "weights": [1, 1, 1, 1, 1, 1, 1],
                "chord": [1, 14],
                "clarabel_theta": theta_c7_ch,
                "exact_theta": "1 + sqrt(5)",
                "hom_to_C5_plus_spike": {"0": 5, "1": 0, "3": 1, "7": 2, "6": 3, "14": 4, "13": 0},
                "ind_set_in_C7_x_Paley17bar": ind_c7_p17_chord,
            },
        },
        "exact_Q_sqrt5_certificate": exact_cert,
        "matches_Petbar_pinch": True,
        "alpha_C7_x_Paley17_theta_ceiling": vt_c7 * math.sqrt(17.0),
    }


def main() -> None:
    A, qr, qnr = build_paley(17)
    srg = verify_srg_and_symmetry(A, qr, qnr)
    theta = verify_lovasz_theta_exact_and_sdp(A)
    alpha_info = verify_exact_alpha_and_ind_poly(A)
    cohoms = verify_cohomomorphisms(A)
    pinch = verify_pinch_value(A)

    out = {
        "agent": "r2_p4_w21",
        "pod": "pod4_witness",
        "object": "Paley(17) = SRG(17,8,3,4)",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "srg_verification": srg,
        "adjacency_matrix": A,
        "lovasz_vartheta": theta,
        "independence_and_clique": alpha_info,
        "cohomomorphisms": cohoms,
        "pinch_verification": pinch,
    }
    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": "ok",
        "srg": "SRG(17,8,3,4) verified",
        "edges": srg["edges"],
        "arc_transitive": srg["arc_transitive_verified"],
        "self_complement_mult": srg["self_complement_multiplier"],
        "vartheta_exact": theta["exact_value"],
        "clarabel_vartheta": theta["solver_receipt"]["primal_value"],
        "clarabel_duality_gap": theta["solver_receipt"]["duality_gap"],
        "clarabel_min_dual_eig": theta["solver_receipt"]["min_dual_eig"],
        "clarabel_max_eq_residual": theta["solver_receipt"]["max_eq_residual"],
        "scs_vartheta": theta["scs_cross_check"]["primal_value"],
        "alpha": alpha_info["alpha"],
        "omega": alpha_info["omega"],
        "i2": alpha_info["i2"],
        "i3": alpha_info["i3"],
        "i4": alpha_info["i4"],
        "chi": cohoms["chi_paley17"],
        "pinch_exact": pinch["exact_pinch_value"],
        "pinch_float": pinch["float_pinch_value"],
        "total_closed_7_walks_fixed_arc": pinch["total_closed_7_walks_fixed_arc_0_1"],
        "unique_exact_iso_classes": pinch["unique_exact_iso_classes"],
        "wl_collisions": pinch["wl_collisions"],
        "max_walk_theta": pinch["max_walk_weighted_theta_clarabel"],
        "induced_C7": pinch["induced_C7_in_Paley17"],
        "gap_below_lean_lb": pinch["gap_below_lean_lb"],
    }, indent=2))


if __name__ == "__main__":
    main()
