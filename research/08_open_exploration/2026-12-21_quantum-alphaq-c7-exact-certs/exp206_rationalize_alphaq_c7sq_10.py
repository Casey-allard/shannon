#!/usr/bin/env python3
"""exp206_rationalize_alphaq_c7sq_10.py:
Produce and independently verify a 100% EXACT RATIONAL (Q) refutation certificate
proving alpha_q(C_7^2) = alpha_qc(C_7^2) = 10 (ruling out k = 11 with ZERO floating-point
arithmetic in the verifier!).
"""
from __future__ import annotations

import json
import time
from fractions import Fraction
from itertools import product
import numpy as np
import cvxpy as cp
import exp204_fast_quantum_npa2_c7sq as qnpa


def exact_ldlt_strict_pd(M_frac: list[list[Fraction]]) -> tuple[bool, Fraction]:
    """Verify a symmetric rational matrix is STRICTLY positive definite via exact LDL^T."""
    n = len(M_frac)
    L = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    D = [Fraction(0) for _ in range(n)]
    min_d = None
    for i in range(n):
        for j in range(i + 1, n):
            if M_frac[i][j] != M_frac[j][i]:
                return False, Fraction(-1)
        s = M_frac[i][i]
        for k in range(i):
            s -= L[i][k] * L[i][k] * D[k]
        if s <= 0:
            return False, s
        D[i] = s
        if min_d is None or s < min_d:
            min_d = s
        L[i][i] = Fraction(1)
        for j in range(i + 1, n):
            sj = M_frac[j][i]
            for k in range(i):
                sj -= L[j][k] * L[i][k] * D[k]
            L[j][i] = sj / D[i]
    return True, min_d


def build_rational_basis_data():
    """Build all primal matrices with exact integer/rational structure."""
    q, d = 7, 2
    dat = qnpa.build_problem_data(q, d)
    N = dat["N"]  # 49
    m = dat["m"]  # 40
    n_p = dat["n_p"]  # 7
    n_t = dat["n_t"]  # 35

    verts = list(product(range(q), repeat=d))
    def is_closed_adj(u):
        return all(c in (0, 1, q - 1) for c in u)
    def canon2(u):
        return tuple(sorted(min(c, q - c) for c in u))

    orb2_map = {}
    orb2_of_v = {}
    for idx, v in enumerate(verts):
        if not is_closed_adj(v):
            key = canon2(v)
            if key not in orb2_map:
                orb2_map[key] = len(orb2_map)
            orb2_of_v[v] = orb2_map[key]
    assert len(orb2_map) == n_p

    A_P = np.zeros((n_p, N, N), dtype=int)
    for x_idx, x in enumerate(verts):
        for y_idx, y in enumerate(verts):
            diff = ((y[0] - x[0]) % q, (y[1] - x[1]) % q)
            if diff in orb2_of_v:
                A_P[orb2_of_v[diff], x_idx, y_idx] = 1

    M_PW = dat["M_PW"].toarray().astype(int).reshape(m, m, n_p).transpose(2, 0, 1)
    M_D = dat["M_D"].toarray().astype(int).reshape(m, m, n_p).transpose(2, 0, 1)
    M_T = dat["M_T"].toarray().astype(int).reshape(m, m, n_t).transpose(2, 0, 1)

    p_counts = dat["p_counts"].astype(int)
    R_T_u = dat["R_T_u"].astype(int)
    R_D_u = dat["R_D_u"].astype(int)

    # Sanity check: M_T orbits are disjoint nonempty symmetric subsets of W x W!
    assert np.all(M_T.sum(axis=0) <= 1)
    for j in range(n_t):
        assert np.array_equal(M_T[j], M_T[j].T)
        assert M_T[j].sum() > 0

    return {
        "N": N, "m": m, "n_p": n_p, "n_t": n_t,
        "A_P": A_P, "M_PW": M_PW, "M_D": M_D, "M_T": M_T,
        "p_counts": p_counts, "R_T_u": R_T_u, "R_D_u": R_D_u,
    }


def solve_well_centered_dual(rdata: dict, k_val: int = 11):
    """Solve directly for a STRICTLY INTERIOR dual refutation certificate maximizing margin!"""
    N, m, n_p, n_t = rdata["N"], rdata["m"], rdata["n_p"], rdata["n_t"]
    A_P = rdata["A_P"]
    M_PW = rdata["M_PW"]
    M_D = rdata["M_D"]
    M_T = rdata["M_T"]
    p_counts = rdata["p_counts"]
    R_T_u = rdata["R_T_u"]
    R_D_u = rdata["R_D_u"]

    Z_a = cp.Variable((N, N), symmetric=True)
    Z_b = cp.Variable((N, N), symmetric=True)
    Y1 = cp.Variable((m, m), symmetric=True)
    Y2 = cp.Variable((m, m), symmetric=True)
    Y3 = cp.Variable((m, m), symmetric=True)
    Y4 = cp.Variable((m, m), symmetric=True)
    lam_sum = cp.Variable()
    lam_row = cp.Variable(n_p)
    eps = cp.Variable()

    A_P_flat = A_P.reshape(n_p, N * N)
    M_PW_flat = M_PW.reshape(n_p, m * m)
    M_D_flat = M_D.reshape(n_p, m * m)
    M_T_flat = M_T.reshape(n_t, m * m)

    const_expr = (1.0 / N) * (cp.trace(Z_a) + cp.trace(Z_b) + cp.trace(Y3) + cp.trace(Y4) + lam_sum)

    W_T = (k_val - 2) * Y1 - Y2 - (k_val - 2) * Y3 + Y4
    coeff_t = M_T_flat @ cp.vec(W_T, order="C") - R_T_u.T @ lam_row

    W_P = (k_val - 1) * Z_a - Z_b
    W_D = Y1 + Y2 - Y3 - Y4
    W_PW = (k_val - 2) * Y3 - Y4
    coeff_p = (
        A_P_flat @ cp.vec(W_P, order="C")
        + M_D_flat @ cp.vec(W_D, order="C")
        + M_PW_flat @ cp.vec(W_PW, order="C")
        - lam_sum * p_counts
        + R_D_u.T @ lam_row
    )

    I_N = np.eye(N)
    I_m = np.eye(m)
    cons = [
        const_expr == -1.0,
        coeff_t == 0,
        coeff_p <= -eps,
        Z_a >> eps * I_N,
        Z_b >> eps * I_N,
        Y1 >> eps * I_m,
        Y2 >> eps * I_m,
        Y3 >> eps * I_m,
        Y4 >> eps * I_m,
        cp.trace(Z_a) + cp.trace(Z_b) + cp.trace(Y1) + cp.trace(Y2) + cp.trace(Y3) + cp.trace(Y4) <= 1e5,
    ]
    prob = cp.Problem(cp.Maximize(eps), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, verbose=False)
    print(f"Direct interior dual SDP: status={prob.status}, max_margin eps = {eps.value:+.6e}")
    return {
        "Z_a": 0.5 * (Z_a.value + Z_a.value.T),
        "Z_b": 0.5 * (Z_b.value + Z_b.value.T),
        "Y1": 0.5 * (Y1.value + Y1.value.T),
        "Y2": 0.5 * (Y2.value + Y2.value.T),
        "Y3": 0.5 * (Y3.value + Y3.value.T),
        "Y4": 0.5 * (Y4.value + Y4.value.T),
        "lam_sum": float(lam_sum.value),
        "lam_row": np.array(lam_row.value, dtype=float),
        "eps": float(eps.value),
    }


def quantize_matrix_int(M: np.ndarray, denom: int) -> list[list[Fraction]]:
    """Round symmetric matrix to exact Fraction(int, denom)."""
    n = M.shape[0]
    Q = [[Fraction(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        Q[i][i] = Fraction(int(round(M[i, i] * denom)), denom)
        for j in range(i + 1, n):
            v = Fraction(int(round(0.5 * (M[i, j] + M[j, i]) * denom)), denom)
            Q[i][j] = v
            Q[j][i] = v
    return Q


def main():
    t0 = time.time()
    k_val = 11
    rdata = build_rational_basis_data()
    N, m, n_p, n_t = rdata["N"], rdata["m"], rdata["n_p"], rdata["n_t"]

    print(f"Solving well-centered interior dual SDP for C_7^2 at k = {k_val}...")
    sol = solve_well_centered_dual(rdata, k_val=k_val)

    M_T = rdata["M_T"]
    R_T_u = rdata["R_T_u"]
    orbit_sizes = [int(M_T[j].sum()) for j in range(n_t)]
    uv_to_orb = np.full((m, m), -1, dtype=int)
    for j in range(n_t):
        uv_to_orb[M_T[j] == 1] = j

    for denom in [100, 1000, 10000, 100000, 1000000]:
        print(f"\nTrying exact rational rounding with denominator D = {denom}...")
        Z_a = quantize_matrix_int(sol["Z_a"], denom)
        Z_b = quantize_matrix_int(sol["Z_b"], denom)
        Y1 = quantize_matrix_int(sol["Y1"], denom)
        Y2 = quantize_matrix_int(sol["Y2"], denom)
        Y3 = quantize_matrix_int(sol["Y3"], denom)
        Y4 = quantize_matrix_int(sol["Y4"], denom)
        lam_sum = Fraction(int(round(sol["lam_sum"] * denom)), denom)
        lam_row = [Fraction(int(round(x * denom)), denom) for x in sol["lam_row"]]

        # Compute exact residual in coeff_t and project to EXACT ZERO by adjusting Y4!
        res_t = [Fraction(0) for _ in range(n_t)]
        for u in range(m):
            for v in range(m):
                j = int(uv_to_orb[u, v])
                if j >= 0:
                    res_t[j] += (k_val - 2) * Y1[u][v] - Y2[u][v] - (k_val - 2) * Y3[u][v] + Y4[u][v]
        for j in range(n_t):
            for u_orb in range(n_p):
                if R_T_u[u_orb, j] != 0:
                    res_t[j] -= Fraction(int(R_T_u[u_orb, j])) * lam_row[u_orb]

        for u in range(m):
            for v in range(m):
                j = int(uv_to_orb[u, v])
                if j >= 0:
                    Y4[u][v] -= res_t[j] / Fraction(orbit_sizes[j])

        # Verify ALL conditions in 100% PURE EXACT RATIONAL ARITHMETIC!
        exact_coeff_t = [Fraction(0) for _ in range(n_t)]
        for u in range(m):
            for v in range(m):
                j = int(uv_to_orb[u, v])
                if j >= 0:
                    exact_coeff_t[j] += (k_val - 2) * Y1[u][v] - Y2[u][v] - (k_val - 2) * Y3[u][v] + Y4[u][v]
        for j in range(n_t):
            for u_orb in range(n_p):
                if R_T_u[u_orb, j] != 0:
                    exact_coeff_t[j] -= Fraction(int(R_T_u[u_orb, j])) * lam_row[u_orb]
        assert all(c == 0 for c in exact_coeff_t), "coeff_t not identically 0!"

        A_P = rdata["A_P"]
        M_D = rdata["M_D"]
        M_PW = rdata["M_PW"]
        p_counts = rdata["p_counts"]
        R_D_u = rdata["R_D_u"]

        exact_coeff_p = [Fraction(0) for _ in range(n_p)]
        for i in range(n_p):
            val = Fraction(0)
            xs, ys = np.nonzero(A_P[i])
            for x, y in zip(xs, ys):
                val += (k_val - 1) * Z_a[x][y] - Z_b[x][y]
            us, vs = np.nonzero(M_D[i])
            for u, v in zip(us, vs):
                val += Y1[u][v] + Y2[u][v] - Y3[u][v] - Y4[u][v]
            us, vs = np.nonzero(M_PW[i])
            for u, v in zip(us, vs):
                val += (k_val - 2) * Y3[u][v] - Y4[u][v]
            val -= Fraction(int(p_counts[i])) * lam_sum
            for u_orb in range(n_p):
                if R_D_u[u_orb, i] != 0:
                    val += Fraction(int(R_D_u[u_orb, i])) * lam_row[u_orb]
            exact_coeff_p[i] = val

        max_cp = max(exact_coeff_p)
        print(f"  Exact max(coeff_p) = {float(max_cp):+.6e} (strictly <= 0? {max_cp <= 0})")

        tr_Za = sum(Z_a[i][i] for i in range(N))
        tr_Zb = sum(Z_b[i][i] for i in range(N))
        tr_Y3 = sum(Y3[i][i] for i in range(m))
        tr_Y4 = sum(Y4[i][i] for i in range(m))
        exact_const = (tr_Za + tr_Zb + tr_Y3 + tr_Y4 + lam_sum) / Fraction(N)
        print(f"  Exact const = {float(exact_const):+.10f} (strictly < 0? {exact_const < 0})")

        if max_cp > 0 or exact_const >= 0:
            print("  -> Denominator too coarse for coeff_p/const; trying finer D...")
            continue

        all_pd = True
        min_pivots = {}
        for name, mat in [("Z_a", Z_a), ("Z_b", Z_b), ("Y1", Y1), ("Y2", Y2), ("Y3", Y3), ("Y4", Y4)]:
            ok, mp = exact_ldlt_strict_pd(mat)
            min_pivots[name] = float(mp)
            print(f"  Exact rational LDL^T {name} ({len(mat)}x{len(mat)}): PD={ok}, min_pivot={float(mp):+.6e}")
            if not ok:
                all_pd = False
                break

        if all_pd:
            print("\n" + "=" * 78)
            print(f"100% EXACT RATIONAL (Q) PROOF CERTIFIED AT DENOMINATOR D = {denom}!")
            print(f"  Exact const         = {exact_const}  (~ {float(exact_const):.10f} < 0)")
            print(f"  Exact coeff_t       = ALL 35 IDENTICALLY 0")
            print(f"  Exact max(coeff_p)  = {float(max_cp):+.6e} <= 0")
            print(f"  Exact LDL^T pivots  = ALL STRICTLY POSITIVE ({min_pivots})")
            print(f"  THEOREM: alpha_q(C_7^2) = alpha_qc(C_7^2) = 10  (ZERO floating-point trust!)")
            print("=" * 78)

            def ser_mat(M):
                return [[f"{x.numerator}/{x.denominator}" for x in row] for row in M]

            cert_out = {
                "theorem": "alpha_q(C_7^2) = alpha_qc(C_7^2) = 10 (exact Q dual refutation of k = 11)",
                "k": k_val,
                "N": N,
                "m": m,
                "base_denom": denom,
                "exact_const": f"{exact_const.numerator}/{exact_const.denominator}",
                "exact_max_coeff_p": f"{max_cp.numerator}/{max_cp.denominator}",
                "lam_sum": f"{lam_sum.numerator}/{lam_sum.denominator}",
                "lam_row": [f"{x.numerator}/{x.denominator}" for x in lam_row],
                "Z_a": ser_mat(Z_a),
                "Z_b": ser_mat(Z_b),
                "Y1": ser_mat(Y1),
                "Y2": ser_mat(Y2),
                "Y3": ser_mat(Y3),
                "Y4": ser_mat(Y4),
            }
            with open("cert_alphaq_c7sq_eq_10_exact_Q.json", "w") as f:
                json.dump(cert_out, f)
            print(f"Saved exact rational certificate to cert_alphaq_c7sq_eq_10_exact_Q.json ({time.time() - t0:.1f}s)")
            return

    print("FAILED to rationalize up to D=10^6.")


if __name__ == "__main__":
    main()
