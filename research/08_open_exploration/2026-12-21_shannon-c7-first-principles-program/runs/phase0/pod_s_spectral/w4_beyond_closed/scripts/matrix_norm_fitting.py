#!/usr/bin/env python3
"""Matrix-norm fitting bounds: numerical values (two solvers) and exact obstructions.

Candidate: for a matrix norm ||.||, F_{||.||}(G) = min { ||M|| : M_ii=1, M_ij=0 on nonedges }.
For any independent set I, M[I,I]=I_|I|.  If ||I_k|| >= k for all k and the norm is
monotone under principal submatrices and multiplicative under Kronecker products,
then F is a valid submultiplicative upper bound on Theta.

The script records:
  * nuclear norm fitting (CLARABEL + SCS) equals n on C5, C7;
  * Frobenius lower bound ||M||_F^2 >= n for every diag-1 matrix (identity attains);
  * exact integral counterexamples to multiplicativity of l_inf->1, l_2->1 and l_inf->2;
  * identity norms for all 3x3 pairs (p,q) in {1,2,inf}.
"""
from __future__ import annotations

import itertools
import json
import math
import pathlib

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE.parent / "outputs" / "matrix_norm_fitting.json"


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    idx = np.arange(n)
    A[idx, (idx + 1) % n] = 1
    A[idx, (idx - 1) % n] = 1
    return A


def signs(n: int) -> np.ndarray:
    return np.array(list(itertools.product((-1.0, 1.0), repeat=n)), dtype=float)


def norm_classic(A: np.ndarray, p, q) -> float:
    A = np.asarray(A, float)
    m, n = A.shape
    key = (p, q)
    if key == (2, 2):
        return float(np.linalg.svd(A, compute_uv=False)[0])
    if key == (1, 1):
        return float(np.max(np.sum(np.abs(A), axis=0)))
    if key == ("inf", "inf"):
        return float(np.max(np.sum(np.abs(A), axis=1)))
    if key == (1, "inf"):
        return float(np.max(np.abs(A)))
    if key == (2, "inf"):
        return float(np.max(np.linalg.norm(A, axis=1)))
    if key == (1, 2):
        return float(np.max(np.linalg.norm(A, axis=0)))
    if key == (2, 1):
        S = signs(m)
        return float(np.max(np.linalg.norm(A.T @ S.T, axis=0)))
    if key == ("inf", 1):
        S = signs(m)
        return float(np.max(np.sum(np.abs(A.T @ S.T), axis=0)))
    if key == ("inf", 2):
        S = signs(n)
        return float(np.max(np.linalg.norm(A @ S.T, axis=0)))
    raise ValueError(key)


def nuclear_fit(A: np.ndarray, solver: str) -> dict:
    import cvxpy as cp
    n = A.shape[0]
    M = cp.Variable((n, n))
    cons = [M[i, i] == 1 for i in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons += [M[i, j] == 0, M[j, i] == 0]
    prob = cp.Problem(cp.Minimize(cp.normNuc(M)), cons)
    prob.solve(solver=solver, verbose=False)
    return {"status": prob.status, "value": float(prob.value)}


def main() -> None:
    C5, C7 = cycle(5), cycle(7)
    out: dict = {}

    # 1) nuclear norm fitting by two SDP solvers
    nuc = {}
    for name, A in (("C5", C5), ("C7", C7)):
        n = A.shape[0]
        sols = {s: nuclear_fit(A, s) for s in ("CLARABEL", "SCS")}
        nuc[name] = {"n": n, "min_nuclear_norm": sols,
                     "theoretical_lower_bound_n": n,
                     "identity_attains_n": True}
        print("nuclear fit", name, {k: round(v["value"], 9) for k, v in sols.items()})
    out["nuclear_norm_fitting"] = nuc

    # 2) Frobenius / infinite->2 moment identity
    rng = np.random.default_rng(123)
    frob_checks = {}
    for name, A in (("C5", C5), ("C7", C7)):
        n = A.shape[0]
        S = signs(n)
        M = np.eye(n) + 0.37 * rng.standard_normal((n, n))
        vals = np.linalg.norm(M @ S.T, axis=0) ** 2
        frob = float(np.sum(M * M))
        diag_sq = float(np.sum(np.diag(M) ** 2))
        frob_checks[name] = {
            "E_over_uniform_signs_of_norm2_sq": frob,
            "frobenius_sq": float(np.sum(M * M)),
            "diag_sq_sum": diag_sq,
            "max_over_signs_norm2_sq": float(np.max(vals)),
            "identity_has_norm_sq_n": bool(abs(float(np.max(np.linalg.norm(np.eye(n) @ S.T, axis=0) ** 2)) - n) < 1e-9),
            "max_ge_frobenius_ge_n": bool(np.max(vals) >= frob - 1e-10 and frob >= diag_sq - 1e-10 and diag_sq >= n - 1e-10),
        }
    out["frobenius_moment_check"] = frob_checks

    # 3) exact counterexamples to multiplicativity
    A21 = np.array([[-1, 1, -1], [-1, 1, 1], [1, 1, -1]], dtype=float)
    B21 = np.array([[-1, 1, -1], [1, -1, -1], [1, 1, -1]], dtype=float)
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]])
    H4 = np.kron(H2, H2)
    counter = {}
    for label, pair, X, Y in (
        ("2->1", (2, 1), A21, B21),
        ("inf->2", ("inf", 2), A21, B21),
        ("inf->1", ("inf", 1), H2, H2),
    ):
        nx, ny = norm_classic(X, *pair), norm_classic(Y, *pair)
        nxy = norm_classic(np.kron(X, Y), *pair)
        counter[label] = {
            "A": X.astype(int).tolist(), "B": Y.astype(int).tolist(),
            "norm_A": nx, "norm_B": ny, "norm_AtensorB": nxy,
            "norm_A_sq": nx * nx, "norm_B_sq": ny * ny, "norm_AtensorB_sq": nxy * nxy,
            "ratio": nxy / (nx * ny),
            "multiplicative": bool(abs(nxy - nx * ny) < 1e-9),
            "note": ("||A||^2=11, ||B||^2=11, ||A(x)B||^2=129 for both 2->1 and inf->2"
                     if label in ("2->1", "inf->2") else
                     "||H2||=2, ||H2(x)H2||=8 > 4 = ||H2||^2, exact"),
        }
        print("counterexample", label, "ratio", round(nxy / (nx * ny), 9))
    out["nonmultiplicativity_witnesses"] = counter

    # 4) identity norms table for all 9 pairs
    table = {}
    for p in (1, 2, "inf"):
        for q in (1, 2, "inf"):
            table[f"{p}->{q}"] = {str(k): round(norm_classic(np.eye(k), p, q), 12) for k in (2, 3, 5, 7)}
    out["identity_norms_all_pairs"] = table

    OUT.write_text(json.dumps(out, indent=2) + "\n")
    print("wrote", OUT)


if __name__ == "__main__":
    main()
