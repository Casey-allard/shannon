#!/usr/bin/env python3
"""
Strike 1A Pilot:
1. Exact Mahler measure & exact finite-d (d=2..15) determinant + L_inf shortest vector
   (and deg(<2) Cayley conflict graph) for algebraic cyclic/negacyclic polynomials P(z).
2. Quick verification of the fundamental continuous-torus -> discrete floor theorem.
3. Exact inspection of existing C7^4 (108) and C7^5 (367) champions for Strike 1B.
"""
import json
import math
import time
import numpy as np

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C23_RATE = 3.2588407547461085


def mahler_measure(coeffs):
    """Exact Mahler measure M(P) = |a_k| * prod_{|r|>1} |r| for P(z) = sum coeffs[j] z^j."""
    # Trim trailing zeros
    c = list(coeffs)
    while len(c) > 1 and c[-1] == 0:
        c.pop()
    if len(c) == 1:
        return abs(c[0])
    # np.roots expects highest degree first
    roots = np.roots(c[::-1])
    M = abs(c[-1])
    for r in roots:
        if abs(r) > 1.0:
            M *= abs(r)
    return float(M)


def make_poly_matrix(coeffs, d, negacyclic=True):
    """Build d x d cyclic or negacyclic integer matrix from polynomial sum c_j z^j."""
    Y = np.zeros((d, d), dtype=np.int64)
    for r in range(d):
        for j, cj in enumerate(coeffs):
            if cj == 0:
                continue
            pos = r + j
            wraps = pos // d
            col = pos % d
            sign = (-1) ** wraps if (negacyclic and wraps % 2 == 1) else 1
            Y[r, col] += sign * cj
    return Y


def exact_det_int(Y):
    """Exact integer determinant via Python Fraction/Bareiss."""
    n = Y.shape[0]
    m = [[int(Y[i, j]) for j in range(n)] for i in range(n)]
    sign = 1
    prev = 1
    for k in range(n):
        if m[k][k] == 0:
            sw = -1
            for r in range(k + 1, n):
                if m[r][k] != 0:
                    sw = r
                    break
            if sw < 0:
                return 0
            m[k], m[sw] = m[sw], m[k]
            sign = -sign
        piv = m[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                m[i][j] = (m[i][j] * piv - m[i][k] * m[k][j]) // prev
        prev = piv
    return sign * m[n - 1][n - 1]


def torus_linf(x):
    """x is array in R^d, return max_j dist(x_j, 7Z)."""
    r = np.abs(x - 7.0 * np.round(x / 7.0))
    return float(np.max(r))


def analyze_lattice_small(Y, max_det_enum=20000):
    """For small det, enumerate ALL det(Y) lattice points of Lambda(Y) = 7 Y^{-T} Z^d / 7 Z^d."""
    d = Y.shape[0]
    det = abs(exact_det_int(Y))
    if det == 0:
        return None
    rate = det ** (1.0 / d)
    if det > max_det_enum:
        return {"det": det, "rate": rate, "enumerated": False}
    # Compute Smith/HNF or simply enumerate via cyclic shifts / inverse
    # Use exact integer adjugate or high-precision float + exact check?
    # Better: use Hermite Normal Form of Y^T to get exact coset reps of Z^d / Y^T Z^d!
    # Wait: for quick enumeration when Y is small, use SymPy HNF or exact integer Gaussian elim.
    # Let's do a simple exact integer HNF of A = Y^T (column-style -> row-style).
    A = Y.T.copy()
    # Row HNF of A (rows generate Y^T Z^d? Wait: Y^T Z^d is column span of Y^T = row span of Y!)
    # YES! k in Y^T Z^d iff k^T in Z^d Y = row span of Y!
    # So coset reps of Z^d / row_span(Y) are simply 0 <= k_i < H_{i,i} where H is upper-triangular row-HNF of Y!
    H = row_hnf(Y)
    diag = [int(H[i, i]) for i in range(d)]
    prod_diag = 1
    for v in diag:
        prod_diag *= v
    assert prod_diag == det, f"HNF det mismatch: {prod_diag} vs {det}"
    # Generate all k in prod [0, diag[i])
    ranges = [np.arange(v, dtype=np.float64) for v in diag]
    grids = np.meshgrid(*ranges, indexing="ij")
    K = np.stack([g.ravel() for g in grids], axis=1)  # (det, d)
    # Remove k = 0
    K = K[1:]
    # Compute X = 7 * K @ Y^{-1}  (since (7 Y^{-T} k)^T = 7 k^T Y^{-1})
    Yinv = np.linalg.inv(Y.astype(np.float64))
    X = 7.0 * (K @ Yinv)
    # Distance to 7Z
    D = np.abs(X - 7.0 * np.round(X / 7.0))
    linf = np.max(D, axis=1)
    r_min = float(np.min(linf))
    # Count conflicts (< 2 - 1e-9) and boundary (~2)
    deg_strict = int(np.sum(linf < 2.0 - 1e-9))
    deg_eq2 = int(np.sum((linf >= 2.0 - 1e-9) & (linf <= 2.0 + 1e-9)))
    # Also check how many distinct conflicts in discrete floored C7^d (with zero shift)
    # Wait: discrete floor of X mod 7
    Xmod = np.mod(X, 7.0)
    # Note: for exactness on boundary, add tiny eps=1e-9? No, only if r_min >= 2.0 - 1e-9
    return {
        "det": det,
        "rate": rate,
        "r_min": r_min,
        "deg_lt2": deg_strict,
        "deg_eq2": deg_eq2,
        "hnf_diag": diag,
    }


def row_hnf(M):
    """Exact upper-triangular row Hermite Normal Form of full-rank integer matrix M."""
    n = M.shape[0]
    A = [[int(M[i, j]) for j in range(n)] for i in range(n)]
    row = 0
    for col in range(n):
        while True:
            # Find nonzero entries in column col at or below row
            nz = [r for r in range(row, n) if A[r][col] != 0]
            assert len(nz) > 0, "Singular matrix"
            # Pick minimum abs value
            p = min(nz, key=lambda r: abs(A[r][col]))
            if p != row:
                A[row], A[p] = A[p], A[row]
            if A[row][col] < 0:
                A[row] = [-x for x in A[row]]
            piv = A[row][col]
            changed = False
            for r in range(row + 1, n):
                if A[r][col] != 0:
                    q = A[r][col] // piv
                    for c in range(col, n):
                        A[r][c] -= q * A[row][c]
                    if A[r][col] != 0:
                        changed = True
            if not changed:
                break
        # Reduce above
        piv = A[row][col]
        for r in range(row):
            q = A[r][col] // piv
            if q != 0:
                for c in range(col, n):
                    A[r][c] -= q * A[row][c]
        row += 1
    return np.array(A, dtype=np.int64)


def main():
    print(f"Target C23 = {C23_RATE:.10f}, theta(C7) = {THETA_C7:.10f}")
    polys = [
        ("P_Y2: 3 + z", [3, 1]),
        ("P_Y3: 3 - z - z^2", [3, -1, -1]),
        ("P_Y5: 3 - z - z^2 - z^4", [3, -1, -1, 0, -1]),
        ("P_Y5_alt: 3 - z - z^2 + z^3", [3, -1, -1, 1]),
        ("P_3_1_1_1: 3 + z + z^2 + z^3", [3, 1, 1, 1]),
        ("P_3_1_m1_1_m1: 3 + z - z^2 + z^3 - z^4", [3, 1, -1, 1, -1]),
        ("P_3_m1_0_m1_m1: 3 - z - z^3 - z^4", [3, -1, 0, -1, -1]),
        ("P_3_m1_m1_0_m1_m1: 3-z-z^2-z^4-z^5", [3, -1, -1, 0, -1, -1]),
        ("P_4_m1_m1_m1: 4 - z - z^2 - z^3", [4, -1, -1, -1]),
    ]
    print("\n=== Mahler Measures & Finite-d Lattice Metrics ===")
    for name, c in polys:
        M = mahler_measure(c)
        print(f"\n{name:36s} | Mahler M(P) = {M:.8f}")
        for d in range(max(2, len(c)), 9):
            for neg in (True, False):
                Y = make_poly_matrix(c, d, negacyclic=neg)
                res = analyze_lattice_small(Y, max_det_enum=18000)
                if res is None:
                    continue
                tag = "neg" if neg else "cyc"
                if "r_min" in res:
                    flag = " *** ZERO-CONF ***" if res["deg_lt2"] == 0 else ""
                    beat = " [DET>C23!]" if res["rate"] > C23_RATE else ""
                    if res["r_min"] >= 1.70 or res["deg_lt2"] == 0:
                        print(
                            f"  d={d:2d} {tag}: det={res['det']:6d} rate={res['rate']:.6f} "
                            f"r_min={res['r_min']:.5f} deg(<2)={res['deg_lt2']:4d} eq2={res['deg_eq2']:2d}{beat}{flag}"
                        )
                else:
                    print(f"  d={d:2d} {tag}: det={res['det']:7d} rate={res['rate']:.6f} (too large for full python enum)")


if __name__ == "__main__":
    main()
