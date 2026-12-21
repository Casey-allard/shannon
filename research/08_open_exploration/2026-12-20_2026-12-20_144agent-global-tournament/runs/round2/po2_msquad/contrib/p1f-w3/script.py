#!/usr/bin/env python3
"""PO-2 stand-down / refutation check for P2-W22-MS-QUAD-47.

Object: phi(G) = 1/q(G), q(G) = min_{x in Delta} x^T (I + (4/7) A_G) x.

Exact facts certified here (all rational arithmetic with fractions.Fraction):
  * q(P6) <= 61/201 via x = (61,0,49,21,21,49)/201, hence phi(P6) >= 201/61.
  * q(C7) <= 61/201 via x = (61,0,49,21,21,49,0)/201, hence phi(C7) >= 201/61.
  * q(Cbar7) <= 61/140 via x = (0,0,0,21,49,49,21)/140, hence phi(Cbar7) >= 140/61.
  * q(Kbar_3) = 1/3 exactly, so phi(Kbar_3) = 3.
  * P6 <= Kbar_3 in the co-homomorphism order: explicit proper 3-coloring of
    the complement of P6 by colour classes {0,1},{2,3},{4,5} gives a
    homomorphism bar(P6) -> K3 = bar(Kbar_3).
  * Kbar_3 <= P6: {0,2,4} is an independent 3-set of P6, i.e. a triangle in
    bar(P6), giving a homomorphism K3 -> bar(P6).
  Thus P6 and Kbar_3 are equivalent in the co-homomorphism order.  Vrana
  monotonicity would force phi(P6) = phi(Kbar_3) = 3, but the explicit rational
  vector gives phi(P6) >= 201/61 = 3.2950819672... > 3.  Refuted/killed.

Numerical deterministic projected-gradient minima are also recorded to confirm
the three reported PO-2 values; they are not needed for the refutation.
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TILT = 4.0 / 7.0


def cycle(n: int) -> list[list[int]]:
    A = [[0] * n for _ in range(n)]
    for i in range(n):
        A[i][(i + 1) % n] = A[i][(i - 1) % n] = 1
    return A


def complement(A: list[list[int]]) -> list[list[int]]:
    n = len(A)
    return [[0 if i == j or A[i][j] else 1 for j in range(n)] for i in range(n)]


def path(n: int) -> list[list[int]]:
    A = [[0] * n for _ in range(n)]
    for i in range(n - 1):
        A[i][i + 1] = A[i + 1][i] = 1
    return A


def f_exact(A: list[list[int]], x: list[Fraction]) -> Fraction:
    """x^T (I + (4/7) A) x for x in the probability simplex, exactly."""
    n = len(A)
    val = sum(xi * xi for xi in x)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j]:
                val += Fraction(8, 7) * x[i] * x[j]
    return val


def edges_of(A: list[list[int]]) -> list[tuple[int, int]]:
    n = len(A)
    return [(i, j) for i in range(n) for j in range(i + 1, n) if A[i][j]]


def q_min_numeric(A: list[list[int]], n_starts: int = 96, iters: int = 5000) -> tuple[float, list[float]]:
    """Deterministic batched projected gradient on x^T(I+(4/7)A)x over the simplex."""
    M = np.eye(len(A)) + TILT * np.asarray(A, dtype=float)
    n = M.shape[0]
    rng = np.random.default_rng(20261220)
    cols = [np.ones(n) / n]
    for i in range(n):
        v = np.zeros(n)
        v[i] = 1.0
        cols.append(v)
    while len(cols) < n_starts:
        cols.append(rng.dirichlet(np.ones(n)))
    X = np.stack(cols[:n_starts], axis=1)
    L = float(np.linalg.eigvalsh(M)[-1]) + 1e-12

    def proj(Y: np.ndarray) -> np.ndarray:
        U = np.sort(Y, axis=0)[::-1]
        css = np.cumsum(U, axis=0)
        r = np.arange(1, Y.shape[0] + 1)[:, None]
        cond = U > (css - 1.0) / r
        rho = np.maximum(cond.sum(axis=0) - 1, 0)
        theta = (css[rho, np.arange(Y.shape[1])] - 1.0) / (rho + 1.0)
        return np.maximum(Y - theta[None, :], 0.0)

    for it in range(iters):
        Xn = proj(X - (M @ X) / L)
        if it % 50 == 0 and np.max(np.abs(Xn - X)) < 1e-15:
            X = Xn
            break
        X = Xn
    vals = np.einsum("ij,ij->j", X, M @ X)
    j = int(np.argmin(vals))
    return float(vals[j]), [float(v) for v in X[:, j]]


def main() -> int:
    P6 = path(6)
    C7 = cycle(7)
    Cbar7 = complement(C7)
    Kbar3 = [[0] * 3 for _ in range(3)]

    xP6 = [Fraction(a, 201) for a in (61, 0, 49, 21, 21, 49)]
    xC7 = [Fraction(a, 201) for a in (61, 0, 49, 21, 21, 49, 0)]
    xCbar7 = [Fraction(a, 140) for a in (0, 0, 0, 21, 49, 49, 21)]
    xKbar3 = [Fraction(1, 3)] * 3

    assert sum(xP6) == 1 and sum(xC7) == 1 and sum(xCbar7) == 1 and sum(xKbar3) == 1
    qP6 = f_exact(P6, xP6)
    qC7 = f_exact(C7, xC7)
    qCbar7 = f_exact(Cbar7, xCbar7)
    qKbar3 = f_exact(Kbar3, xKbar3)
    assert qP6 == Fraction(61, 201), qP6
    assert qC7 == Fraction(61, 201), qC7
    assert qCbar7 == Fraction(61, 140), qCbar7
    assert qKbar3 == Fraction(1, 3), qKbar3

    phiP6_lb = 1 / qP6
    phiC7_lb = 1 / qC7
    phiCbar7_lb = 1 / qCbar7
    phiKbar3 = 1 / qKbar3

    # explicit co-homomorphism P6 <= Kbar_3: proper 3-coloring of bar(P6) -> K3
    coloring = [0, 0, 1, 1, 2, 2]  # colour classes {0,1},{2,3},{4,5}
    P6bar = complement(P6)
    hom_barP6_to_K3_ok = all(coloring[i] != coloring[j] for (i, j) in edges_of(P6bar))
    # Kbar_3 <= P6: independent 3-set {0,2,4} of P6 = triangle in bar(P6)
    indep3 = [0, 2, 4]
    hom_K3_to_barP6_ok = all(P6bar[i][j] == 1 for a, i in enumerate(indep3) for j in indep3[a + 1:])

    # deterministic numeric minima
    qnum = {}
    for name, A in (("P6", P6), ("C7", C7), ("Cbar7", Cbar7), ("Kbar_3", Kbar3)):
        qv, xv = q_min_numeric(A)
        qnum[name] = {"q_numeric": qv, "phi_numeric": 1.0 / qv, "minimizer_numeric": xv}

    monotonicity_contradiction = {
        "co_hom_P6_le_Kbar3": hom_barP6_to_K3_ok,
        "co_hom_Kbar3_le_P6": hom_K3_to_barP6_ok,
        "P6_equiv_Kbar3": hom_barP6_to_K3_ok and hom_K3_to_barP6_ok,
        "required_by_monotonicity": "phi(P6) = phi(Kbar_3) = 3",
        "phi_P6_lower_bound_exact": [phiP6_lb.numerator, phiP6_lb.denominator],
        "phi_P6_lower_bound_float": float(phiP6_lb),
        "phi_Kbar3_exact": 3,
        "deficit_exact": [phiP6_lb.numerator - 3 * phiP6_lb.denominator, phiP6_lb.denominator],
        "violation": phiP6_lb > 3,
        "explanation": "P6 <= Kbar_3 via the explicit homomorphism bar(P6)->K3; monotonicity forces phi(P6)<=phi(Kbar_3)=3, while the rational vector x=(61,0,49,21,21,49)/201 gives q(P6)<=61/201, i.e. phi(P6)>=201/61>3. Contradiction.",
    }

    out = {
        "workstream": "PO-2 / ORD-5",
        "agent": "p1f-w3",
        "candidate_id": "P2-W22-MS-QUAD-47",
        "status": "refuted/killed",
        "stand_down": True,
        "tilt_t": "4/7",
        "exact_rational_witnesses": {
            "P6": {
                "x": [str(v) for v in xP6],
                "x_over_201": [61, 0, 49, 21, 21, 49],
                "q_upper_bound": [qP6.numerator, qP6.denominator],
                "q_upper_bound_float": float(qP6),
                "phi_lower_bound": [phiP6_lb.numerator, phiP6_lb.denominator],
                "phi_lower_bound_float": float(phiP6_lb),
                "reported_PO2_value": "201/61",
            },
            "C7": {
                "x": [str(v) for v in xC7],
                "x_over_201": [61, 0, 49, 21, 21, 49, 0],
                "q_upper_bound": [qC7.numerator, qC7.denominator],
                "q_upper_bound_float": float(qC7),
                "phi_lower_bound": [phiC7_lb.numerator, phiC7_lb.denominator],
                "phi_lower_bound_float": float(phiC7_lb),
                "reported_PO2_value": "201/61",
            },
            "Cbar7": {
                "x": [str(v) for v in xCbar7],
                "x_over_140": [0, 0, 0, 21, 49, 49, 21],
                "q_upper_bound": [qCbar7.numerator, qCbar7.denominator],
                "q_upper_bound_float": float(qCbar7),
                "phi_lower_bound": [phiCbar7_lb.numerator, phiCbar7_lb.denominator],
                "phi_lower_bound_float": float(phiCbar7_lb),
                "reported_PO2_value": "140/61",
            },
            "Kbar_3": {
                "x": [str(v) for v in xKbar3],
                "q_exact": [qKbar3.numerator, qKbar3.denominator],
                "phi_exact": 3,
            },
        },
        "monotonicity_contradiction": monotonicity_contradiction,
        "numeric_cross_check": qnum,
        "verdict": "REFUTED: Vrana monotonicity fails on P6 <= Kbar_3 (equivalently P6 and Kbar_3 are co-homomorphism equivalent). 201/61 > 3 = phi(Kbar_3). PO-2 object is killed; submultiplicativity search stopped per lead.",
    }
    (HERE / "output.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print("PO-2 stand-down: P2-W22-MS-QUAD-47")
    print("exact q(P6) <= 61/201 ; phi(P6) >= 201/61 =", float(phiP6_lb))
    print("exact q(C7) <= 61/201 ; phi(C7) >= 201/61 =", float(phiC7_lb))
    print("exact q(Cbar7) <= 61/140 ; phi(Cbar7) >= 140/61 =", float(phiCbar7_lb))
    print("exact q(Kbar_3) = 1/3 ; phi(Kbar_3) = 3")
    print("co-hom P6 <= Kbar_3 (explicit 3-coloring of bar(P6)):", hom_barP6_to_K3_ok)
    print("co-hom Kbar_3 <= P6 (independent 3-set {0,2,4}):", hom_K3_to_barP6_ok)
    print("monotonicity contradiction: 201/61 =", float(phiP6_lb), "> 3 ; violation:", phiP6_lb > 3)
    print("numeric minima:", {k: round(v["q_numeric"], 12) for k, v in qnum.items()})
    print("wrote", HERE / "output.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
