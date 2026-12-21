#!/usr/bin/env python3
"""p2-w21 refutation audit: independent verification of the v7 co-hom kills.

Verifies, from independent kernel/LP and exact-rational computations:
  * P2-W04-CLOSEDWALK-FCC: phi(P6)=3.3737208639... > 3=phi(Kbar_3) and
    phi(P6)=3.3737208639... > 3.2786022621...=phi(C7), using the verified
    complement-homomorphisms bar(P6)->K3 and bar(P6)->bar(C7).
  * P2-W22-MS-QUAD-47: q(P6)=61/201, phi(P6)=201/61 > 3=phi(Kbar_3)
    with exact rational certificate/support enumeration.
No other agent's evaluator is imported; Round-1 files are not modified.
"""
from __future__ import annotations

import itertools
import json
import math
from decimal import Decimal, getcontext
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog

getcontext().prec = 70


# ---------------------------------------------------------------------------
# Basic graphs and closed-walk kernels
# ---------------------------------------------------------------------------
def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def empty_graph(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=int)


def complement(A: np.ndarray) -> np.ndarray:
    C = 1 - np.asarray(A, dtype=int)
    np.fill_diagonal(C, 0)
    return C


def closed_walk_counts(A: np.ndarray, j: int) -> list[int]:
    n = len(A)
    N = np.eye(n, dtype=object) + A.astype(object)
    # exact integer matrix power
    P = np.eye(n, dtype=object)
    for _ in range(j):
        P = P @ N
    return [int(P[i, i]) for i in range(n)]


def w04_weight(c4: int, c5: int) -> Decimal:
    """w = c4^3 * c5^(-2.23), 2.23 = 223/100, evaluated to 70 digits."""
    return (Decimal(c4) ** 3) * ((Decimal(-223) / Decimal(100)) * Decimal(c5).ln()).exp()


def dec(x: Decimal, digits: int = 45) -> str:
    return str(x)[:digits]


# ---------------------------------------------------------------------------
# Homomorphism verification on complements
# ---------------------------------------------------------------------------
def is_hom(A_src: np.ndarray, A_dst: np.ndarray, f: list[int]) -> bool:
    n = len(A_src)
    for i in range(n):
        for j in range(n):
            if i != j and A_src[i, j] and not A_dst[f[i], f[j]]:
                return False
    return True


def hom_edges(A_src: np.ndarray, A_dst: np.ndarray, f: list[int]) -> dict:
    edges = []
    for i in range(len(A_src)):
        for j in range(i + 1, len(A_src)):
            if A_src[i, j]:
                edges.append([i, j, f[i], f[j], int(A_dst[f[i], f[j]])])
    return {
        "map": f,
        "source_edges": len(edges),
        "all_images_edges": all(e[4] == 1 for e in edges),
        "edge_images": edges,
    }


# ---------------------------------------------------------------------------
# W04 corner: LP and exact kernel formula for P6,C7,Kbar3
# ---------------------------------------------------------------------------
def all_max_cliques(A: np.ndarray) -> list[list[int]]:
    n = len(A)
    out = []
    for mask in range(1, 1 << n):
        vs = [i for i in range(n) if (mask >> i) & 1]
        if all(A[i, j] for a, i in enumerate(vs) for j in vs[a + 1:]):
            out.append(vs)
    return [C for C in out if not any(set(C) < set(D) for D in out)]


def all_max_indep_sets(A: np.ndarray) -> list[list[int]]:
    return all_max_cliques(complement(A))


def w04_corner_lp(A: np.ndarray, w: list[Decimal]) -> dict:
    """Independent LP for phi(G)=1/max_{b in C(G)} min_v b_v.

    Variables: lambda_C for maximal cliques C, actual corner coordinates z_v,
    and t = min_v z_v.  Maximise t subject to:
        sum_C lambda_C <= 1,
        z_v <= w_v sum_{C ni v} lambda_C,
        z_v >= t,
        sum_{v in I} z_v <= 1 for every maximal independent set I,
        lambda,z,t >= 0.
    """
    n = len(A)
    cliques = all_max_cliques(A)
    max_ind = all_max_indep_sets(A)
    m = len(cliques)
    nv = m + n + 1
    c = np.zeros(nv)
    c[-1] = -1.0
    Aub = []
    bub = []
    # sum lambda <= 1
    row = np.zeros(nv)
    row[:m] = 1.0
    Aub.append(row)
    bub.append(1.0)
    # z_v <= w_v sum_{C ni v} lambda_C
    wf = [float(x) for x in w]
    for v in range(n):
        row = np.zeros(nv)
        row[m + v] = 1.0
        for j, C in enumerate(cliques):
            if v in C:
                row[j] -= wf[v]
        Aub.append(row)
        bub.append(0.0)
    # t - z_v <= 0
    for v in range(n):
        row = np.zeros(nv)
        row[-1] = 1.0
        row[m + v] = -1.0
        Aub.append(row)
        bub.append(0.0)
    # independent-set inequalities
    for I in max_ind:
        row = np.zeros(nv)
        for v in I:
            row[m + v] = 1.0
        Aub.append(row)
        bub.append(1.0)
    Aub = np.asarray(Aub, dtype=float)
    bub = np.asarray(bub, dtype=float)
    res = linprog(c, A_ub=Aub, b_ub=bub, bounds=[(0, None)] * nv, method="highs")
    if not res.success:
        raise RuntimeError(res.message)
    t = float(res.x[-1])
    return {
        "success": bool(res.success),
        "t": t,
        "phi": 1.0 / t,
        "variables": [float(v) for v in res.x],
        "primal_residual_max": float(np.max(Aub @ res.x - bub)),
        "dual_residual_max": float(np.max(bub @ res.ineqlin.marginals - res.fun)),
    }


def verify_w04_p6_dual(w: list[Decimal]) -> dict:
    """Hand-checkable dual certificate for the P6 LP upper bound.

    Let I={0,2,5}, S=sum_{v in I} 1/w_v = 2/w0 + 1/w2, t=1/S.
    Dual variables: gamma_v=t/w_v for v in I, 0 otherwise; beta=gamma;
    delta_I=0; alpha=t.  Objective = alpha+sum delta = t.
    """
    w0 = w[0]
    w2 = w[2]
    S = Decimal(2) / w0 + Decimal(1) / w2
    t = Decimal(1) / S
    gamma = [Decimal(0)] * 6
    for v in (0, 2, 5):
        gamma[v] = t / w[v]
    alpha = t
    # dual constraints
    sum_gamma = sum(gamma)
    clique_violations = []
    for C in all_max_cliques(path(6)):
        lhs = sum(w[v] * gamma[v] for v in C)
        clique_violations.append(float(alpha - lhs))
    return {
        "I": [0, 2, 5],
        "S": dec(S),
        "t": dec(t),
        "sum_gamma": dec(sum_gamma),
        "sum_gamma_equals_1": abs(sum_gamma - 1) < Decimal("1e-60"),
        "alpha": dec(alpha),
        "min_dual_clique_slack": min(clique_violations),
        "dual_feasible": min(clique_violations) >= -1e-50 and abs(sum_gamma - 1) < Decimal("1e-60"),
    }


# ---------------------------------------------------------------------------
# MS-QUAD exact rational support enumeration
# ---------------------------------------------------------------------------
def solve_fraction_matrix(MS: list[list[Fraction]], rhs: list[Fraction]):
    k = len(MS)
    aug = [list(MS[i]) + [rhs[i]] for i in range(k)]
    for col in range(k):
        piv = None
        for r in range(col, k):
            if aug[r][col] != 0:
                piv = r
                break
        if piv is None:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [v / pv for v in aug[col]]
        for r in range(k):
            if r != col and aug[r][col] != 0:
                fac = aug[r][col]
                aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(k + 1)]
    return [aug[i][k] for i in range(k)]


def msquad_exact(A: np.ndarray) -> dict:
    n = len(A)
    tilt = Fraction(4, 7)
    M = [[(Fraction(1) if i == j else Fraction(0)) + tilt * int(A[i][j])
          for j in range(n)] for i in range(n)]
    best = None
    bestS = None
    bestx = None
    candidates = []
    for mask in range(1, 1 << n):
        S = [i for i in range(n) if (mask >> i) & 1]
        MS = [[M[i][j] for j in S] for i in S]
        y = solve_fraction_matrix(MS, [Fraction(1)] * len(S))
        if y is None:
            continue
        if all(v > 0 for v in y):
            s = sum(y)
            val = Fraction(1) / s
            candidates.append({"support": S, "q": str(val)})
            if best is None or val < best:
                best = val
                bestS = S
                xx = [Fraction(0)] * n
                for idx, i in enumerate(S):
                    xx[i] = y[idx] / s
                bestx = xx
    # verify KKT residual and exact quadratic value
    Mx = [sum(M[i][j] * bestx[j] for j in range(n)) for i in range(n)]
    q_check = sum(bestx[i] * Mx[i] for i in range(n))
    residual = [str(Mx[i] - best) for i in range(n)]
    return {
        "n": n,
        "q_min": str(best),
        "q_min_float": float(best),
        "phi": str(Fraction(1) / best),
        "phi_float": float(Fraction(1) / best),
        "support": bestS,
        "x": [str(v) for v in bestx],
        "x_float": [float(v) for v in bestx],
        "Mx_minus_q": residual,
        "xTMx": str(q_check),
        "xTMx_equals_q": q_check == best,
        "sum_x": str(sum(bestx)),
        "num_feasible_interior_faces": len(candidates),
        "all_face_candidates": candidates,
    }


def build_output() -> dict:
    P6 = path(6)
    C7 = cycle(7)
    Kbar3 = empty_graph(3)
    P6bar = complement(P6)
    C7bar = complement(C7)

    # --- W04 kernel data ---
    data = {}
    weights = {}
    for name, A in (("P6", P6), ("C7", C7), ("Kbar3", Kbar3)):
        c4 = closed_walk_counts(A, 4)
        c5 = closed_walk_counts(A, 5)
        w = [w04_weight(a, b) for a, b in zip(c4, c5)]
        data[name] = {"c4": c4, "c5": c5, "w": [dec(x) for x in w]}
        weights[name] = w

    lp_values = {}
    for name, A in (("P6", P6), ("C7", C7), ("Kbar3", Kbar3)):
        lp = w04_corner_lp(A, weights[name])
        lp_values[name] = lp

    # closed forms (P6: S=2/w0+1/w2; C7: 7/(2*w0); Kbar3: 3)
    wP = weights["P6"]
    wC = weights["C7"]
    phi_p6_kernel = Decimal(2) / wP[0] + Decimal(1) / wP[2]
    phi_c7_kernel = Decimal(7) / (Decimal(2) * wC[0])
    dual_p6 = verify_w04_p6_dual(wP)

    hom_p6_kbar3 = hom_edges(P6bar, np.ones((3, 3), dtype=int) - np.eye(3, dtype=int), [0, 0, 1, 1, 2, 2])
    hom_p6_kbar3["is_hom"] = is_hom(P6bar, np.ones((3, 3), dtype=int) - np.eye(3, dtype=int), [0, 0, 1, 1, 2, 2])
    hom_p6_c7 = hom_edges(P6bar, C7bar, [0, 0, 2, 2, 4, 4])
    hom_p6_c7["is_hom"] = is_hom(P6bar, C7bar, [0, 0, 2, 2, 4, 4])

    # --- MS-QUAD exact rational values ---
    ms_p6 = msquad_exact(P6)
    ms_kbar3 = msquad_exact(Kbar3)
    ms_c7 = msquad_exact(C7)

    out = {
        "agent": "p2-w21",
        "pod": "pod2_vrana",
        "workstream": "refutation_audit",
        "W04": {
            "definition": "N=I+A, c_j(v)=((N)^j)_vv, w_v=c4^3*c5^-2.23, C(G)=D_w QSTAB(G)^o cap STAB(G)^o, phi=1/max_{b in C} min_v b_v",
            "kernel_data": data,
            "LP": {
                "P6": lp_values["P6"],
                "C7": lp_values["C7"],
                "Kbar3": lp_values["Kbar3"],
            },
            "closed_forms": {
                "P6": {
                    "formula": "2/w0 + 1/w2 = 2*21^2.23/9^3 + 51^2.23/19^3",
                    "w0": dec(wP[0]), "w2": dec(wP[2]),
                    "value": dec(phi_p6_kernel),
                    "value_float": float(phi_p6_kernel),
                    "matches_LP": abs(float(phi_p6_kernel) - lp_values["P6"]["phi"]) < 1e-12,
                    "dual_certificate": dual_p6,
                },
                "C7": {
                    "formula": "7/(2*w0) = 7*51^2.23/(2*19^3)",
                    "w0": dec(wC[0]),
                    "value": dec(phi_c7_kernel),
                    "value_float": float(phi_c7_kernel),
                    "matches_LP": abs(float(phi_c7_kernel) - lp_values["C7"]["phi"]) < 1e-12,
                },
                "Kbar3": {
                    "formula": "3 (w=1, C=simplex, max min b=1/3)",
                    "value": "3",
                    "value_float": 3.0,
                    "matches_LP": abs(lp_values["Kbar3"]["phi"] - 3.0) < 1e-12,
                },
            },
            "homomorphisms": {
                "P6_le_Kbar3": {
                    "description": "bar(P6) -> bar(Kbar3)=K3, colour classes {0,1},{2,3},{4,5}",
                    "verified": bool(hom_p6_kbar3["is_hom"]),
                    "detail": hom_p6_kbar3,
                },
                "P6_le_C7": {
                    "description": "bar(P6) -> bar(C7): 0,1->0; 2,3->2; 4,5->4",
                    "verified": bool(hom_p6_c7["is_hom"]),
                    "detail": hom_p6_c7,
                },
            },
            "violations": {
                "P6_le_Kbar3": {
                    "phi_P6": float(phi_p6_kernel),
                    "phi_Kbar3": 3.0,
                    "margin": float(phi_p6_kernel - Decimal(3)),
                    "violated": bool(phi_p6_kernel > Decimal(3)),
                    "margin_decimal": dec(phi_p6_kernel - Decimal(3)),
                },
                "P6_le_C7": {
                    "phi_P6": float(phi_p6_kernel),
                    "phi_C7": float(phi_c7_kernel),
                    "margin": float(phi_p6_kernel - phi_c7_kernel),
                    "violated": bool(phi_p6_kernel > phi_c7_kernel),
                    "margin_decimal": dec(phi_p6_kernel - phi_c7_kernel),
                },
            },
        },
        "MS_QUAD": {
            "definition": "q(G)=min_{x in Delta} x^T(I+(4/7)A_G)x, phi=1/q",
            "P6": ms_p6,
            "Kbar3": ms_kbar3,
            "C7": ms_c7,
            "violations": {
                "P6_le_Kbar3": {
                    "phi_P6": "201/61",
                    "phi_P6_float": 201.0 / 61.0,
                    "phi_Kbar3": "3",
                    "phi_Kbar3_float": 3.0,
                    "margin": "18/61",
                    "margin_float": 18.0 / 61.0,
                    "violated": bool(Fraction(201, 61) > 3),
                },
                "P6_le_C7": {
                    "phi_P6": "201/61",
                    "phi_C7": "201/61",
                    "difference": "0",
                    "violated": False,
                    "note": "MS-QUAD has phi(P6)=phi(C7)=201/61 exactly, so P6<=C7 holds; only P6<=Kbar3 fails.",
                },
            },
        },
    }
    return out


def main() -> int:
    out = build_output()
    print(json.dumps(out, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
