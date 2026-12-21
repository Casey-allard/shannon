#!/usr/bin/env python3
"""Independent exact rational PSD decision / LDL^T evidence (reference prototype).

Written for worker qd-p6-w07 to accompany SPEC.md.  It shares no code with
checks/verify_rational_farkas.py and is used to cross-check that verifier's
`symmetric_psd_evidence` (which in v1.0.0 has a soundness bug, see AUDIT_NOTES).

Algorithm (exact, over fractions.Fraction):
  symmetric Gaussian elimination without pivoting is complete for PSD:
    * A[i][i] < 0                              -> not PSD;
    * A[i][i] == 0 and some A[i][j] != 0 (j>i) -> not PSD (PSD with zero diag
                                                  has that whole row/column zero);
    * A[i][i] > 0                              -> Schur-complement congruence;
    * all diagonals zero and rows zero         -> PSD, zero pivot.
  The pivot row must be kept immutable while all trailing rows are updated.

The LDL^T evidence returned on success is the exact congruence
    P A P^T = L diag(D) L^T
where P is the identity here (no permutations are needed: PSD matrices can be
eliminated in the given order, skipping zero rows), L is unit lower triangular
(below-diagonal multipliers; zero for zero pivots), and D has the nonnegative
pivots.  This is an exact certificate: verifying A == L diag(D) L^T is O(n^3)
multiplications and needs no eigen-decomposition.
"""
from __future__ import annotations

from fractions import Fraction


def exact_psd(matrix):
    """Return (is_psd: bool, evidence: dict).  Input: list of lists of Fraction."""
    n = len(matrix)
    A = [[Fraction(x) for x in row] for row in matrix]
    # symmetrise check (caller should already have symmetric input)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                return False, {"failure": "not_symmetric", "index": [i, j]}
    pivots = []
    zero_pivots = []
    for i in range(n):
        diag = A[i][i]
        if diag < 0:
            return False, {"failure": "negative_diagonal", "index": i,
                           "value": str(diag), "pivots": pivots}
        if diag == 0:
            for j in range(i + 1, n):
                if A[i][j] != 0:
                    return False, {"failure": "zero_diagonal_nonzero_offdiag",
                                   "index": i, "other_index": j,
                                   "value": str(A[i][j]), "pivots": pivots}
            zero_pivots.append(i)
            continue
        pivots.append({"index": i, "pivot": str(diag)})
        inv = Fraction(1, 1) / diag
        # IMPORTANT: keep pivot_row = A[i] immutable during the r-loop.
        pivot_row = A[i]
        for r in range(i + 1, n):
            a = A[r][i]
            if a == 0:
                continue
            factor = a * inv
            row_r = A[r]
            for c in range(i + 1, n):
                v = pivot_row[c]
                if v != 0:
                    row_r[c] -= factor * v
            row_r[i] = Fraction(0)
        # only after all rows are updated does symmetry allow zeroing row i:
        for r in range(i + 1, n):
            pivot_row[r] = Fraction(0)
    return True, {"failure": None, "pivots": pivots,
                  "zero_pivots": zero_pivots, "size": n}


def exact_psd_with_factor(matrix):
    """Exact PSD decision plus (on success) an explicit LDL^T factor.

    Returns (is_psd, evidence).  On success evidence contains
    ``L`` (unit lower triangular, n x n) and ``D`` (length n, nonnegative)
    satisfying ``matrix == L diag(D) L^T`` exactly.
    """
    n = len(matrix)
    A = [[Fraction(x) for x in row] for row in matrix]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i][j] != A[j][i]:
                return False, {"failure": "not_symmetric", "index": [i, j]}
    L = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    D = [Fraction(0) for _ in range(n)]
    for i in range(n):
        L[i][i] = Fraction(1)
    pivots = []
    zero_pivots = []
    for i in range(n):
        diag = A[i][i]
        if diag < 0:
            return False, {"failure": "negative_diagonal", "index": i,
                           "value": str(diag), "pivots": pivots}
        if diag == 0:
            for j in range(i + 1, n):
                if A[i][j] != 0:
                    return False, {"failure": "zero_diagonal_nonzero_offdiag",
                                   "index": i, "other_index": j,
                                   "value": str(A[i][j]), "pivots": pivots}
            zero_pivots.append(i)
            D[i] = Fraction(0)
            continue
        pivots.append({"index": i, "pivot": str(diag)})
        D[i] = diag
        inv = Fraction(1, 1) / diag
        pivot_row = A[i]
        for r in range(i + 1, n):
            a = A[r][i]
            if a == 0:
                continue
            factor = a * inv
            L[r][i] = factor
            row_r = A[r]
            for c in range(i + 1, n):
                v = pivot_row[c]
                if v != 0:
                    row_r[c] -= factor * v
            row_r[i] = Fraction(0)
        for r in range(i + 1, n):
            pivot_row[r] = Fraction(0)
    # verify the identity exactly before returning
    for a in range(n):
        for b in range(n):
            s = Fraction(0)
            for k in range(n):
                if D[k] != 0 and L[a][k] != 0 and L[b][k] != 0:
                    s += L[a][k] * D[k] * L[b][k]
            if s != matrix[a][b]:
                return False, {"failure": "ldl_mismatch", "index": [a, b]}
    return True, {"failure": None, "pivots": pivots, "zero_pivots": zero_pivots,
                  "size": n, "L": L, "D": D}


def _det(M):
    n = len(M)
    M = [[Fraction(x) for x in row] for row in M]
    d = Fraction(1)
    for i in range(n):
        p = None
        for r in range(i, n):
            if M[r][i] != 0:
                p = r
                break
        if p is None:
            return Fraction(0)
        if p != i:
            M[i], M[p] = M[p], M[i]
            d = -d
        d *= M[i][i]
        for r in range(i + 1, n):
            f = M[r][i] / M[i][i]
            for c in range(i + 1, n):
                M[r][c] -= f * M[i][c]
    return d


def psd_by_all_principal_minors(matrix):
    """Ground truth for small n (all 2^n-1 principal minors >= 0)."""
    from itertools import combinations
    n = len(matrix)
    for k in range(1, n + 1):
        for idx in combinations(range(n), k):
            sub = [[matrix[i][j] for j in idx] for i in idx]
            if _det(sub) < 0:
                return False, {"minor_indices": list(idx), "det": str(_det(sub))}
    return True, {"minor_indices": None, "det": None}


if __name__ == "__main__":
    # minimal self-check: the counterexample that breaks verifier v1.0.0
    import json
    A = [[2, 1, 2], [1, 2, 0], [2, 0, 2]]
    ok, ev = exact_psd(A)
    truth, witness = psd_by_all_principal_minors(A)
    print(json.dumps({"matrix": A, "exact_psd": ok, "truth": truth,
                      "witness": witness, "evidence": ev}, indent=1, sort_keys=True))
