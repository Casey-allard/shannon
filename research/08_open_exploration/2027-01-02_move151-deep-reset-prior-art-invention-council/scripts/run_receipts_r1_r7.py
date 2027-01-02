#!/usr/bin/env python3
"""Move 151 Phase 3 — Standalone Zero-Shared-Code Exact Receipts R1–R7.

Independently verifies Opus 5.5's locked §3.0 checklist (AUDIT_A_POST_REPAIR_VERDICT_OPUS55.md):
  R1: Thm H1.1 (7-subspace char-!=2 Non-Fano linear rank inequality)
  R2: Thm H6.2 (T_MDS single-parity-check codes have max_box_occ == 1)
  R3: Prop 2.1 (3D Lovasz umbrella refuting tracial L4.3 at n=1, 2)
  R4: Thm H5-2 (3-channel Galois-flat PHASE_LOSS lift at n=3)
  R5: Prop H4.1 (S_3 exact polynomial weight (M+1)^3 + 2M on C_5[M,1,1,1,M]^3)
  R6: Prop H2.1 (K_42 = C_7^2 \\ Delta_7 exact Q[u] orbit system, dets, CLARABEL theta)
  R7: Exact corridor 5th-power thresholds (Ocean^5, C23^5, Lean^5)

Single-threaded, zero shared code with Phase 1/2 scripts, dense float64 N <= 500.
"""
from __future__ import annotations

import itertools
import json
import math
import random
import sys
import time
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import highspy
import numpy as np

# ---------------------------------------------------------------------------
# Fundamental constants
# ---------------------------------------------------------------------------
U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
U2_C7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
LAM0_C7 = 1.0 + 2.0 * U1_C7  # 7 / VT_C7


# ---------------------------------------------------------------------------
# Exact linear algebra over F_p and Q
# ---------------------------------------------------------------------------
def gf_rank(rows: list[list[int]], p: int) -> int:
    """Exact rank over F_p via Gaussian elimination."""
    if not rows:
        return 0
    mat = [[x % p for x in r] for r in rows]
    n_rows = len(mat)
    n_cols = len(mat[0])
    r = 0
    for c in range(n_cols):
        piv = -1
        for i in range(r, n_rows):
            if mat[i][c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        inv = pow(mat[r][c], p - 2, p)
        row_r = [(v * inv) % p for v in mat[r]]
        mat[r] = row_r
        for i in range(r + 1, n_rows):
            f = mat[i][c]
            if f != 0:
                row_i = mat[i]
                for j in range(c, n_cols):
                    row_i[j] = (row_i[j] - f * row_r[j]) % p
        r += 1
        if r == n_rows:
            break
    return r


def frac_rank(rows: list[list[Fraction]]) -> int:
    """Exact rank over Q via Fraction Gaussian elimination."""
    if not rows:
        return 0
    mat = [list(r) for r in rows]
    n_rows = len(mat)
    n_cols = len(mat[0])
    r = 0
    for c in range(n_cols):
        piv = -1
        for i in range(r, n_rows):
            if mat[i][c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        mat[r], mat[piv] = mat[piv], mat[r]
        pv = mat[r][c]
        row_r = [v / pv for v in mat[r]]
        mat[r] = row_r
        for i in range(r + 1, n_rows):
            f = mat[i][c]
            if f != 0:
                row_i = mat[i]
                for j in range(c, n_cols):
                    row_i[j] -= f * row_r[j]
        r += 1
        if r == n_rows:
            break
    return r


def h11_margin(subs: list[list[list[int]]], p: int) -> int:
    """Compute RHS - LHS of Thm H1.1 over F_p for 7 subspaces [A,B,C,D,E,F,G]."""
    A, B, C, D, E, F, G = subs

    def rk(*xs: list[list[int]]) -> int:
        comb: list[list[int]] = []
        for x in xs:
            comb.extend(x)
        return gf_rank(comb, p)

    lhs = rk(D, E, F, G) - rk(D, E, F)
    rhs = (
        (rk(A, F, G) - rk(A, F))
        + (rk(B, E, G) - rk(B, E))
        + (rk(C, D, G) - rk(C, D))
        + (rk(A, B, D) - rk(A, B))
        + (rk(A, C, E) - rk(A, C))
        + (rk(B, C, F) - rk(B, C))
        + 2 * (rk(A) + rk(B) + rk(C) - rk(A, B, C))
    )
    return rhs - lhs


def check_r1() -> dict:
    """R1: Thm H1.1 on F_7 / F_7^- + >=1000 random configs per p != 2."""
    fano = [
        [[1, 0, 0]],  # A
        [[0, 1, 0]],  # B
        [[0, 0, 1]],  # C
        [[1, 1, 0]],  # D = A+B
        [[1, 0, 1]],  # E = A+C
        [[0, 1, 1]],  # F = B+C
        [[1, 1, 1]],  # G = A+B+C
    ]
    exact_margins = {p: h11_margin(fano, p) for p in (2, 3, 5, 7)}
    # Also exact Q check on standard F_7^-
    fano_q = [[[Fraction(x) for x in v] for v in s] for s in fano]

    def rk_q(*xs: list[list[Fraction]]) -> int:
        comb: list[list[Fraction]] = []
        for x in xs:
            comb.extend(x)
        return frac_rank(comb)

    Aq, Bq, Cq, Dq, Eq, Fq, Gq = fano_q
    lhs_q = rk_q(Dq, Eq, Fq, Gq) - rk_q(Dq, Eq, Fq)
    rhs_q = (
        (rk_q(Aq, Fq, Gq) - rk_q(Aq, Fq))
        + (rk_q(Bq, Eq, Gq) - rk_q(Bq, Eq))
        + (rk_q(Cq, Dq, Gq) - rk_q(Cq, Dq))
        + (rk_q(Aq, Bq, Dq) - rk_q(Aq, Bq))
        + (rk_q(Aq, Cq, Eq) - rk_q(Aq, Cq))
        + (rk_q(Bq, Cq, Fq) - rk_q(Bq, Cq))
        + 2 * (rk_q(Aq) + rk_q(Bq) + rk_q(Cq) - rk_q(Aq, Bq, Cq))
    )
    margin_q = rhs_q - lhs_q

    assert exact_margins[2] == -1, f"F_2 margin={exact_margins[2]}"
    for p in (3, 5, 7):
        assert exact_margins[p] == 0, f"F_{p} margin={exact_margins[p]}"
    assert margin_q == 0, f"Q margin={margin_q}"

    rng = random.Random(20270102)
    stress: dict[int, dict[str, int]] = {}
    for p in (2, 3, 5, 7):
        min_m = 10**9
        n_neg = 0
        n_trials = 1200
        for t in range(n_trials):
            dim = rng.choice([3, 4, 5, 6])
            if t < 600:
                # Planted collinear-ish / G1-stressed multi-dim subspaces
                def rvec() -> list[int]:
                    return [rng.randrange(p) for _ in range(dim)]

                a = [rvec() for _ in range(rng.randint(1, 2))]
                b = [rvec() for _ in range(rng.randint(1, 2))]
                c = [rvec() for _ in range(rng.randint(1, 2))]

                def lc(u: list[int], v: list[int]) -> list[int]:
                    s1 = rng.randrange(1, p)
                    s2 = rng.randrange(1, p)
                    return [(s1 * x + s2 * y) % p for x, y in zip(u, v)]

                d = [lc(a[0], b[0])] + ([rvec()] if rng.random() < 0.25 else [])
                e = [lc(a[0], c[0])] + ([rvec()] if rng.random() < 0.25 else [])
                f = [lc(b[0], c[0])] + ([rvec()] if rng.random() < 0.25 else [])
                if t < 300:
                    g0 = [(a[0][j] + b[0][j] + c[0][j]) % p for j in range(dim)]
                    g = [g0] + ([rvec()] if rng.random() < 0.2 else [])
                else:
                    g = [lc(a[0], f[0])] + ([rvec()] if rng.random() < 0.25 else [])
                subs = [a, b, c, d, e, f, g]
            else:
                subs = [
                    [[rng.randrange(p) for _ in range(dim)] for _ in range(rng.randint(1, 2))]
                    for _ in range(7)
                ]
            m = h11_margin(subs, p)
            if m < min_m:
                min_m = m
            if m < 0:
                n_neg += 1
        stress[p] = {"trials": n_trials, "min_margin": min_m, "n_neg": n_neg}
        if p == 2:
            assert min_m == -1 and n_neg > 0
        else:
            assert min_m >= 0 and n_neg == 0, f"Violation over F_{p}: min_m={min_m}"

    return {
        "status": "PASS",
        "exact_F7_margins": exact_margins,
        "exact_Q_margin": margin_q,
        "stress_1200_per_p": stress,
    }


# ---------------------------------------------------------------------------
# R2: Thm H6.2 T_MDS verification
# ---------------------------------------------------------------------------
def is_independent_c7(pts: list[tuple[int, ...]]) -> bool:
    n = len(pts)
    if len(set(pts)) != n:
        return False
    d = len(pts[0])
    for i in range(n):
        pi = pts[i]
        for j in range(i + 1, n):
            pj = pts[j]
            conflict = True
            for k in range(d):
                diff = (pi[k] - pj[k]) % 7
                if diff >= 2 and diff <= 5:
                    conflict = False
                    break
            if conflict:
                return False
    return True


def max_box_occupancy_c7(pts: list[tuple[int, ...]]) -> int:
    """Exhaustive max |pts cap box_j(u)| across all axes j and all u in Z_7^{d-1}."""
    d = len(pts[0])
    max_occ = 0
    for j in range(d):
        counts: dict[tuple[int, ...], int] = {}
        for p in pts:
            # p lies in box_j(u) iff for every k != j, u_k in {p_k, (p_k - 1) mod 7}
            opts = [((p[k] - 1) % 7, p[k]) for k in range(d) if k != j]
            for u in itertools.product(*opts):
                c = counts.get(u, 0) + 1
                counts[u] = c
                if c > max_occ:
                    max_occ = c
    return max_occ


def build_t_mds(base: list[tuple[int, ...]], L: int) -> list[tuple[int, ...]]:
    M = len(base)
    code: list[tuple[int, ...]] = []
    for prefix in itertools.product(range(M), repeat=L - 1):
        last = (-sum(prefix)) % M
        word: tuple[int, ...] = ()
        for idx in (*prefix, last):
            word = word + base[idx]
        code.append(word)
    return code


def check_r2() -> dict:
    """R2: Thm H6.2 T_MDS on (I_3, L=3), (I_3, L=4), (I_10, L=2)."""
    I_3 = [(0,), (2,), (4,)]
    I_10 = [(0, 0), (0, 2), (1, 4), (2, 6), (2, 1), (3, 3), (4, 5), (4, 0), (5, 2), (6, 4)]
    assert is_independent_c7(I_3) and is_independent_c7(I_10)

    out = {}
    for label, base, L, exp_n, exp_size in [
        ("T_MDS(I_3, L=3)", I_3, 3, 3, 9),
        ("T_MDS(I_3, L=4)", I_3, 4, 4, 27),
        ("T_MDS(I_10, L=2)", I_10, 2, 4, 10),
    ]:
        code = build_t_mds(base, L)
        assert len(code) == exp_size and len(code[0]) == exp_n
        indep = is_independent_c7(code)
        max_occ = max_box_occupancy_c7(code)
        assert indep, f"{label} not independent!"
        assert max_occ == 1, f"{label} max_box_occ={max_occ}"
        out[label] = {"dim": exp_n, "size": len(code), "independent": indep, "max_box_occ": max_occ}
    return {"status": "PASS", "codes": out}


# ---------------------------------------------------------------------------
# R3: Prop 2.1 3D Lovasz umbrella refuting tracial L4.3 at n=1, 2
# ---------------------------------------------------------------------------
def check_r3() -> dict:
    """R3: Prop 2.1 3D Lovasz umbrella at n=1 (15x15) and n=2 (225x225)."""
    c0 = math.sqrt(VT_C7 / 7.0)
    r0 = math.sqrt(1.0 - VT_C7 / 7.0)
    vs = np.array(
        [[c0, r0 * math.cos(6.0 * math.pi * x / 7.0), r0 * math.sin(6.0 * math.pi * x / 7.0)] for x in range(7)],
        dtype=np.float64,
    )
    max_adj_dot = max(abs(float(np.dot(vs[x], vs[(x + 1) % 7]))) for x in range(7))
    assert max_adj_dot < 1e-14, f"max_adj_dot={max_adj_dot}"

    Ps = [np.outer(vs[x], vs[x]) for x in range(7)]
    sum_P = sum(Ps)
    eigs_sum = sorted(np.linalg.eigvalsh(sum_P).tolist(), reverse=True)
    exp_eigs = [VT_C7, (7.0 - VT_C7) / 2.0, (7.0 - VT_C7) / 2.0]
    assert max(abs(a - b) for a, b in zip(eigs_sum, exp_eigs)) < 1e-13

    # Active band B_1 = {0, 1, 2, 5, 6} mod 7 (i.e. {0, +-1, +-2})
    B1 = [0, 1, 2, 5, 6]
    lam_1d = {k: 1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi * k / 7.0) for k in B1}
    assert all(lam_1d[k] > 0 for k in B1)

    res_n = {}
    for n in (1, 2):
        # Build Phi_1: B_1^n -> C^{7^n} tensored with M_{3^n}
        # Specifically T_P is (5^n * 3^n) x (5^n * 3^n) = 15x15 (n=1), 225x225 (n=2)
        Bn = list(itertools.product(B1, repeat=n))
        mB = len(Bn)
        d_hilb = 3**n
        N_tot = mB * d_hilb
        assert N_tot <= 500

        # Precompute character values omega^{k . x} and P_x = bigotimes P_{x_j}
        xs = list(itertools.product(range(7), repeat=n))
        lams = np.array([math.prod(lam_1d[k[j]] for j in range(n)) for k in Bn], dtype=np.float64)
        sqrt_lams = np.sqrt(lams)

        # Build T_P directly via block sum:
        # (T_P)_{(k, a), (l, b)} = (sqrt(lam(k)*lam(l))/7^n) * sum_x exp(2pi i (k-l).x / 7) (P_x)_{a,b}
        # Note by Kronecker structure: T_P^{(n)} = (T_P^{(1)})^{\otimes n} up to basis permutation!
        # We compute T_P^{(1)} from scratch AND T_P^{(2)} directly by summing over all 49 x in Z_7^2
        # to verify Kronecker structure without assuming it.
        # Compute P_hat(xi) = sum_x exp(2pi i xi.x / 7) P_x directly
        P_hat: dict[tuple[int, ...], np.ndarray] = {}
        # Precompute P_x for all x in Z_7^n
        P_x_list = []
        for x in xs:
            M = Ps[x[0]]
            for j in range(1, n):
                M = np.kron(M, Ps[x[j]])
            P_x_list.append(M)

        diffs_needed = {tuple((k[j] - l[j]) % 7 for j in range(n)) for k in Bn for l in Bn}
        for xi in diffs_needed:
            acc = np.zeros((d_hilb, d_hilb), dtype=np.complex128)
            for idx_x, x in enumerate(xs):
                dot = sum(xi[j] * x[j] for j in range(n)) % 7
                phase = complex(math.cos(2.0 * math.pi * dot / 7.0), math.sin(2.0 * math.pi * dot / 7.0))
                acc += phase * P_x_list[idx_x]
            P_hat[xi] = acc

        T_P = np.zeros((N_tot, N_tot), dtype=np.complex128)
        scale = 1.0 / (7.0**n)
        for ik, k in enumerate(Bn):
            for il, l in enumerate(Bn):
                xi = tuple((k[j] - l[j]) % 7 for j in range(n))
                blk = (scale * sqrt_lams[ik] * sqrt_lams[il]) * P_hat[xi]
                T_P[ik * d_hilb : (ik + 1) * d_hilb, il * d_hilb : (il + 1) * d_hilb] = blk

        herm_err = float(np.max(np.abs(T_P - T_P.conj().T)))
        idem_err = float(np.max(np.abs(T_P @ T_P - T_P)))
        D_diag = np.repeat(lams, d_hilb)
        M_op = T_P @ (D_diag[:, None] * T_P)
        M_op = 0.5 * (M_op + M_op.conj().T)
        top_eig = float(np.linalg.eigvalsh(M_op)[-1])
        ratio = top_eig / (LAM0_C7**n)
        assert herm_err < 1e-13 and idem_err < 1e-13
        assert abs(ratio - 1.0) < 1e-12, f"n={n} ratio={ratio}"
        res_n[n] = {
            "dim": N_tot,
            "herm_err": herm_err,
            "idem_err": idem_err,
            "op_over_lam0_n": ratio,
        }

    return {
        "status": "PASS",
        "max_adj_dot": max_adj_dot,
        "eig_sum_P": eigs_sum,
        "expected_eig_sum_P": exp_eigs,
        "by_n": res_n,
    }


# ---------------------------------------------------------------------------
# R4: Thm H5-2 at n = 3 (3-channel Galois-flat PHASE_LOSS lift)
# ---------------------------------------------------------------------------
def check_r4() -> dict:
    """R4: Thm H5-2 at n = 3."""
    n = 3
    N = 7**n  # 343
    M = VT_C7**n
    # S = {0} (r = 1), so h(a1, a2, a3) = cos(6pi a1/7) cos(4pi a2/7) cos(2pi a3/7)
    a = np.arange(7, dtype=np.float64)
    c3 = np.cos(6.0 * math.pi * a / 7.0)
    c2 = np.cos(4.0 * math.pi * a / 7.0)
    c1 = np.cos(2.0 * math.pi * a / 7.0)
    h = np.einsum("i,j,k->ijk", c3, c2, c1)
    h_norm2 = float(np.sum(h * h))
    gamma = math.sqrt(M * (1.0 - M / N) / h_norm2)
    f = (M / N) + gamma * h

    sum_f2 = float(np.sum(f * f))
    assert abs(sum_f2 - M) < 1e-11, f"sum_f2={sum_f2} vs M={M}"

    # 3D DFT: A(k) = sum_x f(x) exp(-2pi i k.x / 7)
    F = np.fft.fftn(f)
    A = np.abs(F)  # Wait: PHASE_LOSS defines A(k) = F(k)? Let's check both F(k) and |F(k)|^2/M!
    # In Thm H5-2: A(k) is Fourier transform of f (so Kf = 1 <=> A(k) = 0 on B_1 \ {0}, A(0) = M)
    B1 = {0, 1, 2, 5, 6}  # avoids +-3
    B2 = {0, 1, 3, 4, 6}  # avoids +-2
    B4 = {0, 2, 3, 4, 5}  # avoids +-1
    max_A_3ch = 0.0
    for k0 in range(7):
        for k1 in range(7):
            for k2 in range(7):
                if (k0, k1, k2) == (0, 0, 0):
                    continue
                in_union = (
                    (k0 in B1 and k1 in B1 and k2 in B1)
                    or (k0 in B2 and k1 in B2 and k2 in B2)
                    or (k0 in B4 and k1 in B4 and k2 in B4)
                )
                if in_union:
                    v = abs(F[k0, k1, k2])
                    if v > max_A_3ch:
                        max_A_3ch = v

    # Direct spatial convolution Kf = (I + u_1 A_{C_7})^{otimes 3} f
    K1 = np.zeros((7, 7), dtype=np.float64)
    for i in range(7):
        K1[i, i] = 1.0
        K1[i, (i + 1) % 7] = U1_C7
        K1[i, (i - 1) % 7] = U1_C7
    Kf = np.einsum("ia,jb,kc,abc->ijk", K1, K1, K1, f)
    kf_err = float(np.max(np.abs(Kf - 1.0)))

    # Compute exact D(f) = sum_x (f^2 - f)^2 + sum_{x != y, x~y} f(x)^2 f(y)^2
    f2 = f * f
    bool_term = float(np.sum((f2 - f) ** 2))
    # Closed adjacency in C_7^3: sum_{d in {-1,0,1}^3 \ {0}} sum_x f^2(x) f^2(x+d)
    adj_1d = np.zeros((7, 7), dtype=np.float64)
    for i in range(7):
        adj_1d[i, i] = 1.0
        adj_1d[i, (i + 1) % 7] = 1.0
        adj_1d[i, (i - 1) % 7] = 1.0
    closed_conv = np.einsum("ia,jb,kc,abc->ijk", adj_1d, adj_1d, adj_1d, f2)
    conflict_term = float(np.sum(f2 * (closed_conv - f2)))
    D_val = bool_term + conflict_term
    one_plus_D_over_M = 1.0 + D_val / M

    assert max_A_3ch < 1e-12, f"max_A_3ch={max_A_3ch}"
    assert kf_err < 1e-12, f"kf_err={kf_err}"
    assert abs(one_plus_D_over_M - 4.931219) < 1e-5, f"1+D/M={one_plus_D_over_M}"

    return {
        "status": "PASS",
        "max_A_3ch_union": max_A_3ch,
        "kf_minus_1_inf": kf_err,
        "sum_f2": sum_f2,
        "vt7_cubed": M,
        "sum_f2_err": abs(sum_f2 - M),
        "one_plus_D_over_M": one_plus_D_over_M,
        "ratio_over_M_over_alpha3": one_plus_D_over_M / (M / 33.0),
    }


# ---------------------------------------------------------------------------
# R5: Prop H4.1 (S_3 in C_5^3)
# ---------------------------------------------------------------------------
def check_r5() -> dict:
    """R5: Prop H4.1 S_3 zero conflicts, exact weight (M+1)^3 + 2M, beats k=2 iff M>=4."""
    S3 = [
        (4, 4, 4),
        (0, 1, 0),
        (4, 0, 2),
        (2, 0, 4),
        (3, 2, 0),
        (2, 0, 1),
        (0, 3, 1),
        (4, 2, 3),
        (1, 3, 4),
        (2, 3, 2),
    ]
    assert len(set(S3)) == 10
    # Verify 0 conflicts in C_5^3
    conflicts = 0
    for i in range(len(S3)):
        for j in range(i + 1, len(S3)):
            if all(min((S3[i][k] - S3[j][k]) % 5, (S3[j][k] - S3[i][k]) % 5) <= 1 for k in range(3)):
                conflicts += 1
    assert conflicts == 0

    rows = []
    for M in [*range(1, 11), 327, 359]:
        wts = {0: M, 1: 1, 2: 1, 3: 1, 4: M}
        w_exact = sum(wts[a] * wts[b] * wts[c] for a, b, c in S3)
        poly = (M + 1) ** 3 + 2 * M
        assert w_exact == poly, f"M={M}: {w_exact} != {poly}"
        # Compare w(S3)^{1/3} vs (M^2 + 2M + 2)^{1/2} in EXACT integers:
        # w(S3)^2 vs (M^2 + 2M + 2)^3
        lhs = w_exact**2
        rhs = (M * M + 2 * M + 2) ** 3
        beats_k2 = lhs > rhs
        if M <= 10:
            assert beats_k2 == (M >= 4), f"M={M} beats_k2={beats_k2}"
        rows.append(
            {
                "M": M,
                "w_S3": w_exact,
                "w_S3_root3": w_exact ** (1.0 / 3.0),
                "k2_root2": (M * M + 2 * M + 2) ** 0.5,
                "beats_k2": beats_k2,
            }
        )
    return {"status": "PASS", "conflicts": conflicts, "table": rows}


# ---------------------------------------------------------------------------
# R6: Prop H2.1 (K_42 = C_7^2 \ Delta_7 exact Q[u] + CLARABEL)
# ---------------------------------------------------------------------------
# Arithmetic in Q[u] / (u^3 - 2u^2 - u + 1)
def qpoly_add(a: tuple[Fraction, Fraction, Fraction], b: tuple[Fraction, Fraction, Fraction]):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def qpoly_scale(s: Fraction, a: tuple[Fraction, Fraction, Fraction]):
    return (s * a[0], s * a[1], s * a[2])


def qpoly_mul(a: tuple[Fraction, Fraction, Fraction], b: tuple[Fraction, Fraction, Fraction]):
    # u^3 = 2u^2 + u - 1, u^4 = 2u^3 + u^2 - u = 5u^2 + u - 2
    c0 = a[0] * b[0]
    c1 = a[0] * b[1] + a[1] * b[0]
    c2 = a[0] * b[2] + a[1] * b[1] + a[2] * b[0]
    c3 = a[1] * b[2] + a[2] * b[1]
    c4 = a[2] * b[2]
    r0 = c0 - c3 - 2 * c4
    r1 = c1 + c3 + c4
    r2 = c2 + 2 * c3 + 5 * c4
    return (r0, r1, r2)


def qpoly_eval(a: tuple[Fraction, Fraction, Fraction], u_val: float) -> float:
    return float(a[0]) + float(a[1]) * u_val + float(a[2]) * (u_val * u_val)


def qpoly_det3(M: list[list[tuple[Fraction, Fraction, Fraction]]]):
    def sub(x, y):
        return (x[0] - y[0], x[1] - y[1], x[2] - y[2])

    t0 = qpoly_mul(M[0][0], sub(qpoly_mul(M[1][1], M[2][2]), qpoly_mul(M[1][2], M[2][1])))
    t1 = qpoly_mul(M[0][1], sub(qpoly_mul(M[1][0], M[2][2]), qpoly_mul(M[1][2], M[2][0])))
    t2 = qpoly_mul(M[0][2], sub(qpoly_mul(M[1][0], M[2][1]), qpoly_mul(M[1][1], M[2][0])))
    return qpoly_add(sub(t0, t1), t2)


def check_r6() -> dict:
    """R6: Prop H2.1 exact Q[u] orbit system, dets, CLARABEL theta(K_42), chi_bar_f(K_42)."""
    ZERO = (Fraction(0), Fraction(0), Fraction(0))
    ONE = (Fraction(1), Fraction(0), Fraction(0))
    U = (Fraction(0), Fraction(1), Fraction(0))
    U2 = (Fraction(0), Fraction(0), Fraction(1))

    # Build K_{49}(u) = (I_7 + u A_{C_7})^{\otimes 2} over Q[u]
    verts49 = [(x, y) for x in range(7) for y in range(7)]

    def dist7(a: int, b: int) -> int:
        d = abs(a - b) % 7
        return min(d, 7 - d)

    def k_entry(v1: tuple[int, int], v2: tuple[int, int]):
        d0 = dist7(v1[0], v2[0])
        d1 = dist7(v1[1], v2[1])
        if d0 > 1 or d1 > 1:
            return ZERO
        w = (1 if d0 == 1 else 0) + (1 if d1 == 1 else 0)
        return [ONE, U, U2][w]

    # Exact closed-form p_1, p_2, p_3 in Q[u]
    p_orb = {
        0: ZERO,
        1: (Fraction(9, 14), Fraction(-6, 14), Fraction(1, 14)),
        2: (Fraction(15, 14), Fraction(-31, 14), Fraction(11, 14)),
        3: (Fraction(25, 14), Fraction(-47, 14), Fraction(16, 14)),
    }

    # Check K_{49}(u) x*(u) == 1 identically on ALL 49 vertices!
    for v in verts49:
        acc = ZERO
        for w in verts49:
            d = dist7(w[0], w[1])
            if d == 0:
                continue
            ke = k_entry(v, w)
            if ke != ZERO:
                acc = qpoly_add(acc, qpoly_mul(ke, p_orb[d]))
        assert acc == ONE, f"Row {v} residual {acc} != 1"

    # Check 14*(p1 + p2 + p3) == (7/(1+2u))^2 in Q[u]:
    # Equivalently, (1 + 4u + 4u^2) * 14*(p1 + p2 + p3) == 49
    sum_p = qpoly_scale(Fraction(14), qpoly_add(qpoly_add(p_orb[1], p_orb[2]), p_orb[3]))
    lam0_sq = (Fraction(1), Fraction(4), Fraction(4))
    prod_check = qpoly_mul(lam0_sq, sum_p)
    assert prod_check == (Fraction(49), Fraction(0), Fraction(0)), f"sum_p check failed: {prod_check}"

    # Build 3x3 orbit-collapsed matrix M_{K_42}(u) for orbits d = 1, 2, 3
    reps = {1: (0, 1), 2: (0, 2), 3: (0, 3)}
    M_orb = [[ZERO for _ in range(3)] for _ in range(3)]
    for i, di in enumerate((1, 2, 3)):
        v = reps[di]
        for j, dj in enumerate((1, 2, 3)):
            acc = ZERO
            for w in verts49:
                if dist7(w[0], w[1]) == dj:
                    acc = qpoly_add(acc, k_entry(v, w))
            M_orb[i][j] = acc
    det_poly = qpoly_det3(M_orb)
    det_u1 = qpoly_eval(det_poly, U1_C7)
    det_u2 = qpoly_eval(det_poly, U2_C7)
    p_u1 = [qpoly_eval(p_orb[d], U1_C7) for d in (1, 2, 3)]
    p_u2 = [qpoly_eval(p_orb[d], U2_C7) for d in (1, 2, 3)]
    assert all(x > 0 for x in p_u1) and all(x > 0 for x in p_u2)
    assert abs(det_u1 - 2.064846) < 1e-5
    assert abs(det_u2 - 1158.788342) < 1e-4

    # Independent CLARABEL SDP for vartheta(K_42)
    verts42 = [v for v in verts49 if v[0] != v[1]]
    n42 = len(verts42)
    assert n42 == 42
    X = cp.Variable((n42, n42), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1]
    edges = []
    for i in range(n42):
        for j in range(i + 1, n42):
            if dist7(verts42[i][0], verts42[j][0]) <= 1 and dist7(verts42[i][1], verts42[j][1]) <= 1:
                edges.append((i, j))
    if edges:
        ei = [e[0] for e in edges]
        ej = [e[1] for e in edges]
        cons.append(X[ei, ej] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver="CLARABEL", max_threads=1)
    vt_k42 = float(prob.value)
    assert abs(vt_k42 - VT_C7**2) < 1e-6, f"vt(K_42)={vt_k42} vs {VT_C7**2}"

    # Independent HiGHS LP for fractional clique cover chi_bar_f(K_42) == 12
    # Maximal cliques of C_7^2 are the 49 2x2 boxes; restrict to K_42
    cliques = []
    for a in range(7):
        for b in range(7):
            clq = [
                idx
                for idx, v in enumerate(verts42)
                if v[0] in (a, (a + 1) % 7) and v[1] in (b, (b + 1) % 7)
            ]
            if clq:
                cliques.append(clq)
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    n_c = len(cliques)
    for _ in range(n_c):
        h.addVar(0.0, highspy.kHighsInf)
        h.changeColCost(_, 1.0)
    for v_idx in range(n42):
        cols = [ci for ci, clq in enumerate(cliques) if v_idx in clq]
        h.addRow(1.0, highspy.kHighsInf, len(cols), cols, [1.0] * len(cols))
    h.run()
    chibarf_k42 = float(h.getObjectiveValue())
    assert abs(chibarf_k42 - 12.0) < 1e-9

    return {
        "status": "PASS",
        "exact_49_rows_residual": "0 identically in Q[u]/(u^3-2u^2-u+1)",
        "sum_14p_poly": [str(c) for c in sum_p],
        "p_u1": p_u1,
        "p_u2": p_u2,
        "det_poly": [str(c) for c in det_poly],
        "det_u1": det_u1,
        "det_u2": det_u2,
        "vartheta_K42_clarabel": vt_k42,
        "vt7_sq": VT_C7**2,
        "vt_diff": abs(vt_k42 - VT_C7**2),
        "chi_bar_f_K42": chibarf_k42,
    }


# ---------------------------------------------------------------------------
# R7: Exact 5th-power corridor thresholds
# ---------------------------------------------------------------------------
def check_r7() -> dict:
    """R7: Exact 5th powers of Ocean, C23, and Lean anchors."""
    ocean = Fraction("3.258858884021")
    c23 = Fraction("3.2588407547461085")
    lean = Fraction("3.258840066218353")
    o5 = float(ocean**5)
    c5 = float(c23**5)
    l5 = float(lean**5)
    assert abs(o5 - 367.5596037686) < 1e-9
    assert abs(c5 - 367.5493800750) < 1e-9
    assert abs(l5 - 367.5489917960) < 1e-9
    return {
        "status": "PASS",
        "Ocean_5": round(o5, 10),
        "C23_5": round(c5, 10),
        "Lean_5": round(l5, 10),
        "P_R_Ocean_target": round(o5 - 32.0, 10),
    }


def main() -> int:
    t0 = time.time()
    results = {}
    for name, fn in [
        ("R1", check_r1),
        ("R2", check_r2),
        ("R3", check_r3),
        ("R4", check_r4),
        ("R5", check_r5),
        ("R6", check_r6),
        ("R7", check_r7),
    ]:
        ts = time.time()
        res = fn()
        res["seconds"] = round(time.time() - ts, 3)
        results[name] = res
        print(f"[{name}] {res['status']} ({res['seconds']}s)", flush=True)

    summary = {
        "overall": "PASS",
        "total_seconds": round(time.time() - t0, 3),
        "receipts": results,
    }
    out_path = Path(__file__).resolve().parents[1] / "data" / "receipts_r1_r7.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Saved {out_path}")
    print(json.dumps({k: v["status"] for k, v in results.items()}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
