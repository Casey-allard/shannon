#!/usr/bin/env python3
"""Theorem 15-1: Unconditional all-r Poisson & gap identity for Phi(U, j) <= beta_0.

For ANY n >= 1, ANY subspace U <= F_7^n (any dimension r, edge-free or NOT), W = U^perp,
and ANY coordinate j in [n] (with v_j not identically 0 on U):

  Phi(U, j)
    = (1 / theta_7) * [sum_{x in W, x_{-j} in {-1,0,1}^{n-1}} cos(6*pi*x_j/7) * beta_0^{||x_{-j}||_0}]
                      / [sum_{x in W cap {-1,0,1}^n} beta_0^{||x||_0}]
    = beta_0 - (a_1 / 2) * pi_1(j) - (a_2 / 2) * pi_2(j) - (vbar_7 / 2) * Pr_{mu_W}(x_j = +-1)
    <= beta_0 = 0.554958132087371

where mu_W(x) propto beta_0^{||x||_0} on W cap {-1,0,1}^n,
and a_1 = (1-u_1)/u_1, a_2 = (1-u_2)/u_2, pi_k(j) = Pr_{pi_U}(xi_j = +-k).

Verified in 60-digit Decimal across edge-free, non-edge-free, and Gate G1 (C_5) subspaces.
"""

from __future__ import annotations

import json
import random
from decimal import Decimal, getcontext
from pathlib import Path

import numpy as np

getcontext().prec = 60

OUT_PATH = Path(__file__).resolve().parent / "thm15_1_phi_identity_out.json"


def dec_cos_pi_over(m: int) -> Decimal:
    def arctan_inv(k: int) -> Decimal:
        x2 = Decimal(k * k)
        term = Decimal(1) / Decimal(k)
        s = term
        n = 1
        while True:
            term = -term / x2
            add = term / Decimal(2 * n + 1)
            if abs(add) < Decimal("1e-58"):
                break
            s += add
            n += 1
        return s

    pi = Decimal(4) * (Decimal(4) * arctan_inv(5) - arctan_inv(239))
    x = pi / Decimal(m)
    term = Decimal(1)
    s = term
    x2 = x * x
    n = 1
    while True:
        term = -term * x2 / Decimal((2 * n - 1) * (2 * n))
        if abs(term) < Decimal("1e-58"):
            break
        s += term
        n += 1
    return s


def dec_cos_k(m: int, k: int) -> Decimal:
    c1 = dec_cos_pi_over(m)
    if k == 0:
        return Decimal(1)
    if k == 1:
        return c1
    t0, t1 = Decimal(1), c1
    for _ in range(2, k + 1):
        t0, t1 = t1, Decimal(2) * c1 * t1 - t0
    return t1


def gf_nullspace_basis(H: list[list[int]], q: int) -> list[list[int]]:
    """Compute a basis of W = ker(H) over F_q."""
    r = len(H)
    n = len(H[0])
    A = [[x % q for x in row] for row in H]
    piv_cols: list[int] = []
    row = 0
    for col in range(n):
        if row >= r:
            break
        piv = next((i for i in range(row, r) if A[i][col] != 0), None)
        if piv is None:
            continue
        if piv != row:
            A[row], A[piv] = A[piv], A[row]
        inv = pow(A[row][col], q - 2, q)
        A[row] = [(v * inv) % q for v in A[row]]
        for i in range(r):
            if i != row and A[i][col] != 0:
                fac = A[i][col]
                A[i] = [(A[i][c] - fac * A[row][c]) % q for c in range(n)]
        piv_cols.append(col)
        row += 1
    free_cols = [c for c in range(n) if c not in set(piv_cols)]
    basis = []
    for fc in free_cols:
        vec = [0] * n
        vec[fc] = 1
        for i, pc in enumerate(piv_cols):
            vec[pc] = (-A[i][fc]) % q
        basis.append(vec)
    return basis


def span_vectors(basis: list[list[int]], q: int) -> list[tuple[int, ...]]:
    k = len(basis)
    n = len(basis[0])
    if k == 0:
        return [tuple([0] * n)]
    out = []
    for idx in range(q ** k):
        tmp = idx
        vec = [0] * n
        for i in range(k):
            c = tmp % q
            tmp //= q
            if c:
                bi = basis[i]
                for col in range(n):
                    vec[col] = (vec[col] + c * bi[col]) % q
        out.append(tuple(vec))
    return out


def eval_case_decimal(name: str, H: list[list[int]], j: int, q: int, consts: dict) -> dict:
    """Verify primal, Poisson, and exact gap identity in 60-digit Decimal."""
    beta0 = consts["beta0"]
    th = consts["th"]
    vbar = consts["vbar"]
    wc = consts["wc"]
    a1 = consts["a1"]
    a2 = consts["a2"]
    cos_mid = consts["cos_mid"]
    mid = q // 2
    cube_vals = {0, 1, q - 1}

    # Build U = row(H) and W = ker(H)
    U_basis = gf_nullspace_basis(gf_nullspace_basis(H, q), q)
    W_basis = gf_nullspace_basis(H, q)
    r = len(U_basis)
    n = len(H[0])
    k = len(W_basis)
    assert r + k == n

    # Dual sum directly on U (fast for r <= 4: <= 2401 vectors)
    # Wait: for r > 4, compute via W if needed, or here all cases have r <= 4 and k <= 5
    U_vecs = span_vectors(U_basis, q)
    W_vecs = span_vectors(W_basis, q)
    # Sanity orthogonality
    for u in U_basis:
        for w in W_basis:
            assert sum(u[c] * w[c] for c in range(n)) % q == 0

    num_u = Decimal(0)
    Z_u = Decimal(0)
    pi1_num = Decimal(0)
    pi2_num = Decimal(0)
    for v in U_vecs:
        w_rest = Decimal(1)
        for c in range(n):
            if c != j:
                w_rest *= wc[v[c]]
                if w_rest == 0:
                    break
        if w_rest == 0:
            continue
        vj = v[j]
        if vj == mid:
            num_u += w_rest
        wv = w_rest * wc[vj]
        Z_u += wv
        if vj in (1, q - 1):
            pi1_num += wv
        elif q == 7 and vj in (2, 5):
            pi2_num += wv

    phi_dual = num_u / Z_u
    pi1 = pi1_num / Z_u
    pi2 = pi2_num / Z_u

    # Primal Poisson sum on W
    Z_w = Decimal(0)
    num_w = Decimal(0)
    pr_x1_num = Decimal(0)
    edge_count = 0
    for x in W_vecs:
        rest_ok = all(x[c] in cube_vals for c in range(n) if c != j)
        if not rest_ok:
            continue
        wt_rest = sum(1 for c in range(n) if c != j and x[c] != 0)
        b_rest = beta0 ** wt_rest
        xj = x[j]
        num_w += cos_mid[xj] * b_rest
        if xj in cube_vals:
            wt_full = wt_rest + (1 if xj != 0 else 0)
            b_full = beta0 ** wt_full
            Z_w += b_full
            if xj != 0:
                pr_x1_num += b_full
                edge_count += 1
            elif wt_rest > 0:
                edge_count += 1

    phi_poisson = (Decimal(1) / th) * (num_w / Z_w)
    pr_x1 = pr_x1_num / Z_w
    phi_gap = beta0 - (a1 / Decimal(2)) * pi1 - (a2 / Decimal(2)) * pi2 - (vbar / Decimal(2)) * pr_x1

    # Also verify exact Z_u == (th^n / q^k) * Z_w
    Z_w_scaled = (th ** n) / (Decimal(q) ** k) * Z_w

    diff_poisson = abs(phi_dual - phi_poisson)
    diff_gap = abs(phi_dual - phi_gap)
    diff_Z = abs(Z_u - Z_w_scaled)
    margin = beta0 - phi_dual

    assert diff_poisson < Decimal("1e-50"), f"{name}: diff_poisson={diff_poisson}"
    assert diff_gap < Decimal("1e-50"), f"{name}: diff_gap={diff_gap}"
    assert diff_Z < Decimal("1e-48"), f"{name}: diff_Z={diff_Z}"
    assert margin >= Decimal("-1e-50"), f"{name}: margin={margin}"

    return {
        "name": name,
        "q": q,
        "r": r,
        "k": k,
        "n": n,
        "j": j,
        "edge_free": edge_count == 0,
        "phi_dual": float(phi_dual),
        "phi_poisson": float(phi_poisson),
        "phi_gap": float(phi_gap),
        "pi1": float(pi1),
        "pi2": float(pi2),
        "pr_xj_pm1": float(pr_x1),
        "margin_to_beta0": float(margin),
        "diff_poisson_dec": f"{float(diff_poisson):.2e}",
        "diff_gap_dec": f"{float(diff_gap):.2e}",
        "diff_Z_dec": f"{float(diff_Z):.2e}",
    }


def main() -> None:
    # Exact 60-digit Decimal constants for C_7 and C_5
    c_pi7 = dec_cos_pi_over(7)
    c_2pi7 = dec_cos_k(7, 2)
    c_4pi7 = dec_cos_k(7, 4)
    c_6pi7 = dec_cos_k(7, 6)
    beta0_7 = Decimal(1) / (Decimal(2) * c_pi7)
    th_7 = Decimal(7) * c_pi7 / (Decimal(1) + c_pi7)
    vbar_7 = Decimal(7) / th_7
    u1_7 = (Decimal(1) + Decimal(2) * beta0_7 * c_2pi7) / vbar_7
    u2_7 = (Decimal(1) + Decimal(2) * beta0_7 * c_4pi7) / vbar_7
    consts_7 = {
        "beta0": beta0_7,
        "th": th_7,
        "vbar": vbar_7,
        "wc": [Decimal(1), u1_7, u2_7, Decimal(0), Decimal(0), u2_7, u1_7],
        "a1": (Decimal(1) - u1_7) / u1_7,
        "a2": (Decimal(1) - u2_7) / u2_7,
        "cos_mid": [Decimal(1), c_6pi7, c_2pi7, c_4pi7, c_4pi7, c_2pi7, c_6pi7],
        # Check: cos(6*pi*x/7) mod 2*pi:
        # x=0: cos(0)=1; x=1: cos(6pi/7); x=2: cos(12pi/7)=cos(2pi/7); x=3: cos(18pi/7)=cos(4pi/7)
    }

    c_pi5 = dec_cos_pi_over(5)
    c_2pi5 = dec_cos_k(5, 2)
    c_4pi5 = dec_cos_k(5, 4)
    beta0_5 = Decimal(1) / (Decimal(2) * c_pi5)
    th_5 = Decimal(5) * c_pi5 / (Decimal(1) + c_pi5)
    vbar_5 = Decimal(5) / th_5
    u1_5 = (Decimal(1) + Decimal(2) * beta0_5 * c_2pi5) / vbar_5
    consts_5 = {
        "beta0": beta0_5,
        "th": th_5,
        "vbar": vbar_5,
        "wc": [Decimal(1), u1_5, Decimal(0), Decimal(0), u1_5],
        "a1": (Decimal(1) - u1_5) / u1_5,
        "a2": Decimal(0),
        "cos_mid": [Decimal(1), c_4pi5, c_2pi5, c_2pi5, c_4pi5],
        # x=0: 1; x=1: cos(4pi/5); x=2: cos(8pi/5)=cos(2pi/5)
    }

    # Test suite: edge-free, non-edge-free, r=1..4, Gate G1 (C_5)
    cases = [
        ("C_5_GateG1", [[1, 2]], 0, 5, consts_5),
        ("H_31_ef", [[3, 1]], 0, 7, consts_7),
        ("H_5_ef_j0", [[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], 0, 7, consts_7),
        ("H_5_ef_j1", [[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], 1, 7, consts_7),
        ("dup_H5_non_ef", [[3, 0, 0, 1, 1, 1], [0, 3, 3, 3, 4, 5]], 0, 7, consts_7),
        ("move14_3D_n8", [
            [3, 1, 5, 4, 0, 3, 5, 4],
            [0, 2, 5, 1, 0, 4, 3, 6],
            [0, 2, 5, 0, 2, 0, 6, 0],
        ], 0, 7, consts_7),
        ("S41_11_non_ef_or_ef_sub", [
            [1, 0, 0, 0, 2, 3, 6, 3],
            [0, 1, 0, 0, 1, 4, 2, 4],
            [0, 0, 1, 0, 0, 2, 6, 6],
            [0, 0, 0, 1, 6, 6, 1, 6],
        ], 0, 7, consts_7),
    ]

    # Add 6 random subspaces across r=1..4, n=5..8
    rng = random.Random(20261223)
    for r, n in [(1, 5), (2, 6), (3, 6), (3, 7), (4, 6), (4, 8)]:
        H = [[3 if (i == 0 and c == 0) else (0 if c == 0 else rng.randrange(7)) for c in range(n)] for i in range(r)]
        cases.append((f"rand_r{r}_n{n}", H, 0, 7, consts_7))

    results = []
    for name, H, j, q, consts in cases:
        res = eval_case_decimal(name, H, j, q, consts)
        results.append(res)
        print(
            f"[{name:24s}] r={res['r']} k={res['k']} n={res['n']} ef={str(res['edge_free']):5s} "
            f"Phi={res['phi_dual']:.9f} margin={res['margin_to_beta0']:.9f} "
            f"(pi1={res['pi1']:.5f} pi2={res['pi2']:.5f} pr_x1={res['pr_xj_pm1']:.5f}) "
            f"errs=({res['diff_poisson_dec']}, {res['diff_gap_dec']})"
        )

    out = {
        "theorem": "Theorem 15-1: Unconditional all-r Poisson & gap identity Phi(U, j) <= beta_0",
        "constants_c7": {
            "beta0": str(beta0_7)[:24],
            "theta7": str(th_7)[:24],
            "vbar7": str(vbar_7)[:24],
            "u1": str(u1_7)[:24],
            "u2": str(u2_7)[:24],
        },
        "constants_c5": {
            "beta0": str(beta0_5)[:24],
            "theta5": str(th_5)[:24],
            "u1": str(u1_5)[:24],
        },
        "cases": results,
        "all_le_beta0": all(r["margin_to_beta0"] >= -1e-15 for r in results),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} ({len(results)} cases, all verified to < 1e-48 in 60-digit Decimal)")


if __name__ == "__main__":
    main()
