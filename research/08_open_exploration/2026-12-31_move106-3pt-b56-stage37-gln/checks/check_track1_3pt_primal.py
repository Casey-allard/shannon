#!/usr/bin/env python3
"""Standalone verifier for Move 106 Track 1 (TRACK1_3PT_COLLAPSE_VS_PRIMAL.md).

Runs locally on macOS under single-threaded `python3 -B -W error` with ZERO
`ortools` or `sympy` imports and all dense float64 matrices N <= 500.

Verifies:
  1. Extended Calibration Quartet: W32.3 window, C_5, C_5^4 KF (-16/625),
     C_5^6 RADIUS translated-tree at z_5, G_27 (rank 7 & 45 triangles), H_8, P_6.
  2. Exact Q(rho) (C_7) and Q(phi) (C_5) algebraic ring identities (pure stdlib
     Fraction polynomial arithmetic) for Theorems 1b-1 & 1b-2.
  3. Theorem 1b-1 (All-d 3pt S3-DNN collapse): exact Schur_0(M_d) decomposition,
     R_d >= 0 eigenvalues, S_3-symmetry, Tr = R[0], edge-zero property, and exact
     closed-form asymptotic convergence Sigma_d / Tr(M_d) -> beta_q * vartheta_q^d.
  4. Theorem 1b-2 (All-d 4pt Fz>>0 collapse): exact Schur_{0,z}(F_z) decomposition
     for beta' = beta_q^2 across all z, T_2/q < 1 L^2 concentration bound, and
     C_5^{1,2} / C_7^{1,2} F_z PSD verification.
  5. Live CLARABEL (tol <= 1e-9) verification on C_5^{1,2} and C_7^{1,2} (3pt) and
     C_5^1, C_7^1 (4pt Fz>>0), cross-checked against curated wick data in
     data/track1_3pt_primal.json (C_5^2/C_5^3/C_7^2 4pt, C_5^3/C_7^3 3pt, G_4).
  6. Part (1a) Primal Non-Realizability & Falsifications: |Mhat|^2 - R1*R2*R3
     excess on 3pt M* vs S5(a) M_d, sum M^2 < sum R^3, M00 >= R0^2, Rhat >= 0,
     max M[a,b]/R[a] ~ R0, and genuine-code shell weights (I_10, I_33, C_5^4 KF).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (  # noqa: E402
    THETA_C5,
    VARTHETA_C7,
    VARTHETA_C7_COMP,
    build_complement,
    build_cycle,
    build_g27,
    c5_nonlinear_keyed_flat_4d,
    check_w32_window,
    lovasz_vartheta_sdp,
    run_selftest,
    strong_product,
)

DATA_JSON = Path(__file__).resolve().parents[1] / "data" / "track1_3pt_primal.json"


class NF:
    """Exact element of Q[x] / (min_poly) using stdlib Fraction."""

    def __init__(self, coeffs: list[Fraction], mod: tuple[Fraction, ...]):
        self.mod = mod
        self.deg = len(mod)
        c = list(coeffs) + [Fraction(0)] * max(0, self.deg - len(coeffs))
        while len(c) > self.deg:
            lead = c.pop()
            if lead != 0:
                shift = len(c) - self.deg
                for i in range(self.deg):
                    c[shift + i] -= lead * mod[i]
        self.c = tuple(c)

    @staticmethod
    def const(v: int | Fraction, mod: tuple[Fraction, ...]) -> "NF":
        return NF([Fraction(v)], mod)

    def __add__(self, o: "NF") -> "NF":
        return NF([self.c[i] + o.c[i] for i in range(self.deg)], self.mod)

    def __sub__(self, o: "NF") -> "NF":
        return NF([self.c[i] - o.c[i] for i in range(self.deg)], self.mod)

    def __neg__(self) -> "NF":
        return NF([-x for x in self.c], self.mod)

    def __mul__(self, o: "NF") -> "NF":
        res = [Fraction(0)] * (2 * self.deg - 1)
        for i in range(self.deg):
            if self.c[i] != 0:
                for j in range(self.deg):
                    res[i + j] += self.c[i] * o.c[j]
        return NF(res, self.mod)

    def is_zero(self) -> bool:
        return all(x == 0 for x in self.c)


def build_h8() -> tuple[np.ndarray, np.ndarray]:
    qrs = {(x * x) % 17 for x in range(1, 17)}
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    h8_bar = np.zeros((8, 8), dtype=np.int8)
    for i in range(8):
        for j in range(i + 1, 8):
            if (s8[j] - s8[i]) % 17 in qrs:
                h8_bar[i, j] = 1
                h8_bar[j, i] = 1
    return build_complement(h8_bar), h8_bar


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def verify_homomorphism(A_src: np.ndarray, A_dst: np.ndarray, mapping: list[int]) -> bool:
    n = A_src.shape[0]
    if len(mapping) != n:
        return False
    for i in range(n):
        for j in range(i + 1, n):
            if A_src[i, j] == 1 and A_dst[mapping[i], mapping[j]] == 0:
                return False
    return True


def alpha_exact_bitmask(A: np.ndarray) -> int:
    n = A.shape[0]
    adj = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    best = 0

    def rec(avail: int, cur: int) -> None:
        nonlocal best
        if cur + avail.bit_count() <= best:
            return
        if avail == 0:
            best = cur
            return
        lsb = avail & -avail
        idx = lsb.bit_length() - 1
        rem = avail ^ lsb
        rec(rem & ~adj[idx], cur + 1)
        rec(rem, cur)

    rec((1 << n) - 1, 0)
    return best


def check_calibration_quartet() -> dict:
    cal = run_selftest()
    assert cal["status"] == "PASS"

    H8, H8_bar = build_h8()
    P6 = build_path(6)
    P6_bar = build_complement(P6)
    C7_bar = build_complement(build_cycle(7))

    def find_hom(A_s: np.ndarray, A_d: np.ndarray) -> list[int]:
        ns, nd = A_s.shape[0], A_d.shape[0]
        nbrs = [[j for j in range(ns) if A_s[i, j] == 1] for i in range(ns)]
        mp = [-1] * ns
        def bt(u: int) -> bool:
            if u == ns:
                return True
            for v in range(nd):
                if all(mp[w] == -1 or A_d[v, mp[w]] == 1 for w in nbrs[u]):
                    mp[u] = v
                    if bt(u + 1):
                        return True
                    mp[u] = -1
            return False
        assert bt(0)
        return mp

    assert verify_homomorphism(P6_bar, H8, find_hom(P6_bar, H8))
    assert verify_homomorphism(H8, P6_bar, find_hom(H8, P6_bar))
    assert verify_homomorphism(H8_bar, C7_bar, find_hom(H8_bar, C7_bar))

    vt_h8 = lovasz_vartheta_sdp(H8)
    vt_p6 = lovasz_vartheta_sdp(P6)
    assert abs(vt_h8 - 3.301694342465) < 1e-6
    assert abs(vt_p6 - 3.0) < 1e-6
    assert alpha_exact_bitmask(H8) == 3 and alpha_exact_bitmask(strong_product(H8, H8)) == 10

    # G27 45-triangle L_{0.2}
    _, G27 = build_g27()
    tris = [(i, j, k) for i in range(27) for j in range(i + 1, 27) if G27[i, j]
            for k in range(j + 1, 27) if G27[i, k] and G27[j, k]]
    assert len(tris) == 45
    NT = np.zeros((27, 45), dtype=float)
    for col, (i, j, k) in enumerate(tris):
        NT[i, col] = NT[j, col] = NT[k, col] = 1.0
    assert np.max(np.abs(np.eye(27) + 0.2 * G27.astype(float) - 0.2 * (NT @ NT.T))) < 1e-14

    # C_5^4 KF exact -16/625
    kf = c5_nonlinear_keyed_flat_4d()
    p_kf = np.zeros((5, 5, 5, 5), dtype=int)
    for pt in kf:
        p_kf[pt] = 1
    A5 = build_cycle(5).astype(int)
    Q5_2 = np.kron(np.eye(5, dtype=int) + A5, np.eye(5, dtype=int) + A5)
    unc_sum = Fraction(0)
    for S in itertools.combinations(range(4), 2):
        Sc = tuple(i for i in range(4) if i not in S)
        pQ = p_kf.sum(axis=Sc).ravel()
        unc_sum += Fraction(int(pQ @ Q5_2 @ pQ), 25 * 25 * 5)
    assert unc_sum / 6 == Fraction(41, 625)
    assert Fraction(1, 25) - unc_sum / 6 == Fraction(-16, 625)

    # C_5 RADIUS tree at z_5 check (exact 20-vertex C_5^4 translated tree)
    B2 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    tree_c5 = [(a, 0, x, y) for a in (0, 2) for x, y in B2] + [
        (a, 2, x, y) for a in (1, 3) for x, y in B2
    ]
    for i in range(len(tree_c5)):
        for j in range(i + 1, len(tree_c5)):
            assert any(min((tree_c5[i][k] - tree_c5[j][k]) % 5, (tree_c5[j][k] - tree_c5[i][k]) % 5) >= 2 for k in range(4))

    w32 = check_w32_window(VARTHETA_C7, VARTHETA_C7_COMP, THETA_C5)
    assert w32["product_ge_7"] and w32["c5_sound"]

    return {
        "status": "PASS",
        "vt_H8": round(vt_h8, 8),
        "vt_P6": round(vt_p6, 8),
        "G27_triangles": 45,
        "C5_4_KF_Cmix": "-16/625",
        "C5_4_RADIUS_tree_size": len(tree_c5),
    }


def check_exact_number_field_identities() -> dict:
    # C7 in Q(rho): rho^3 - rho^2 - 2*rho + 1 = 0
    mod7 = (Fraction(1), Fraction(-2), Fraction(-1))
    rho = NF([Fraction(0), Fraction(1), Fraction(0)], mod7)
    vt7 = NF([Fraction(-1), Fraction(6), Fraction(-2)], mod7)
    alpha1_7 = NF([x / 7 for x in vt7.c], mod7)
    assert (alpha1_7 * (NF.const(2, mod7) + rho) - rho).is_zero()
    g2_7 = NF([Fraction(4), Fraction(1), Fraction(-2)], mod7)
    g3_7 = NF([Fraction(-3), Fraction(0), Fraction(1)], mod7)
    c7 = NF.const(1, mod7) - g2_7
    beta7 = NF([Fraction(-2, 7), Fraction(-2, 7), Fraction(3, 7)], mod7)
    assert (c7 * beta7 - NF.const(1, mod7)).is_zero()
    T1_7 = NF.const(3, mod7) + g2_7 + g2_7 + g3_7 + g3_7
    assert (T1_7 * alpha1_7 - NF.const(1, mod7)).is_zero()
    c_1 = rho * rho - NF.const(2, mod7)
    c_2 = NF.const(1, mod7) + rho - rho * rho
    c_3 = -rho
    assert (c_1 + c_2 + c_3 + NF.const(1, mod7)).is_zero()
    assert (alpha1_7 * (NF.const(1, mod7) + c_1 + c_2 * g2_7 + c_3 * g3_7) - NF.const(1, mod7)).is_zero()
    assert (alpha1_7 * (NF.const(1, mod7) + c_2 + c_3 * g2_7 + c_1 * g3_7) - NF.const(1, mod7)).is_zero()
    mu7 = alpha1_7 * (NF.const(1, mod7) + c_3 + c_1 * g2_7 + c_2 * g3_7)
    assert (mu7 - NF([Fraction(-3), Fraction(3), Fraction(-1)], mod7)).is_zero()

    # C5 in Q(phi): phi^2 - phi - 1 = 0
    mod5 = (Fraction(-1), Fraction(-1))
    phi = NF([Fraction(0), Fraction(1)], mod5)
    vt5 = NF([Fraction(-1), Fraction(2)], mod5)
    assert (vt5 * vt5 - NF.const(5, mod5)).is_zero()
    alpha1_5 = NF([x / 5 for x in vt5.c], mod5)
    g2_5 = NF([Fraction(-2), Fraction(1)], mod5)
    c5 = NF.const(1, mod5) - g2_5
    beta5 = NF([Fraction(2, 5), Fraction(1, 5)], mod5)
    assert (c5 * beta5 - NF.const(1, mod5)).is_zero()
    T1_5 = NF.const(3, mod5) + g2_5 + g2_5
    assert (T1_5 * alpha1_5 - NF.const(1, mod5)).is_zero()
    assert (alpha1_5 * (NF.const(1, mod5) + (phi - NF.const(1, mod5)) + (-phi) * g2_5) - NF.const(1, mod5)).is_zero()
    mu5 = alpha1_5 * (NF.const(1, mod5) + (-phi) + (phi - NF.const(1, mod5)) * g2_5)
    assert (mu5 - (phi - NF.const(2, mod5))).is_zero()

    return {"Q_rho_identities": True, "Q_phi_identities": True}


def build_s5a_primitives(q: int):
    m = (q - 1) // 2
    vt = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
    alpha1 = vt / q
    s1 = np.array([
        1.0 if u == 0 else (0.0 if u in (1, q - 1) else (math.cos(math.pi / q) + math.cos(2.0 * math.pi * m * u / q)) / (1.0 + math.cos(math.pi / q)))
        for u in range(q)
    ])
    g1 = np.array([1.0 - (s1[u] - (1.0 if u == 0 else 0.0)) / alpha1 for u in range(q)])
    c = 1.0 - float(np.min(g1))
    beta = 1.0 / c
    return vt, alpha1, s1, g1, c, beta


def check_theorems_1b1_1b2() -> dict:
    curated = json.loads(DATA_JSON.read_text(encoding="utf-8"))
    results = {}

    for q in (5, 7):
        vt, alpha1, s1, g1, c, beta = build_s5a_primitives(q)
        T2_over_q = float(np.mean(g1 ** 2))
        assert T2_over_q < 1.0

        # 1. Exact closed-form 3pt collapse check against curated JSON up to d=50
        mu_eigs = alpha1 * np.fft.fft(g1).real
        assert np.min(mu_eigs) > -1.0 and np.max(mu_eigs) <= 1.0 + 1e-13
        m1, m2, m3 = float(np.mean(mu_eigs)), float(np.mean(mu_eigs ** 2)), float(np.mean(mu_eigs ** 3))
        for d_str, entry in curated["s5a_3pt_collapse"][f"C{q}"]["by_d"].items():
            d = int(d_str)
            N = q ** d
            S3_sum = (vt ** (3 * d)) / N + (1.0 - 3.0 * (m1 ** d) + 3.0 * (m2 ** d) - (m3 ** d)) - ((1.0 - mu_eigs[0] ** d) ** 3) / N
            S2_sum = (vt ** (2 * d)) / N + (1.0 - 2.0 * (m1 ** d) + (m2 ** d)) - ((1.0 - mu_eigs[0] ** d) ** 2) / N
            sum_s_nz = vt ** d - 1.0
            sum_s2_nz = S2_sum - 1.0
            x0 = beta * (alpha1 ** d)
            Sigma_d = (beta ** 3) * S3_sum + (x0 - beta ** 3) + 3.0 * (beta * x0 * sum_s_nz - (beta ** 3) * sum_s2_nz)
            Tr_d = x0 + beta * x0 * sum_s_nz
            inv_R0 = Sigma_d / Tr_d
            assert abs(inv_R0 - entry["inv_R0"]) / inv_R0 < 1e-10
            assert (x0 * Sigma_d) >= (Tr_d ** 2) - 1e-12  # M00 >= R0^2

        # 2. Live matrix verification at d=1, 2 (N <= 49) for BOTH Theorem 1b-1 (beta) and Theorem 1b-2 (beta^2)
        for d in (1, 2):
            N = q ** d
            gd = np.array([1.0])
            for _ in range(d):
                gd = np.outer(gd, g1).ravel()
            sd = (alpha1 ** d) * (1.0 - gd)
            sd[0] = 1.0
            stilde = 1.0 - gd
            stilde[0] = 0.0
            coords = np.array(np.unravel_index(np.arange(N), (q,) * d)).T
            pows = np.array([q ** (d - 1 - k) for k in range(d)])
            diff = ((coords[:, None, :] - coords[None, :, :]) % q) @ pows
            Rd = sd[diff] - (alpha1 ** d)
            assert np.min(np.linalg.eigvalsh(Rd)) >= -1e-13

            # Theorem 1b-1 (3pt, beta)
            x0 = beta * (alpha1 ** d)
            p = beta * x0 * sd
            p[0] = x0
            M3 = (beta ** 3) * np.outer(sd, sd) * sd[diff]
            np.fill_diagonal(M3, p)
            M3[0, :] = p
            M3[:, 0] = p
            M3[0, 0] = x0
            assert np.min(M3) >= -1e-15
            # Exact Schur_0 identity
            Schur_direct = M3[1:, 1:] - np.outer(p[1:], p[1:]) / x0
            D_vec = (beta ** 1.5) * (alpha1 ** d) * stilde[1:]
            diag_ex = (beta ** 2) * (alpha1 ** (2 * d)) * stilde[1:] * (1.0 - beta * stilde[1:])
            Schur_formula = np.outer(D_vec, D_vec) * Rd[1:, 1:] + np.diag(diag_ex)
            assert np.max(np.abs(Schur_direct - Schur_formula)) < 1e-14
            assert np.min(np.linalg.eigvalsh(M3)) >= -1e-14
            # Edge-zero check
            R3 = M3.sum(axis=1)
            on_edge = np.all((coords <= 1) | (coords == q - 1), axis=1)
            on_edge[0] = False
            assert np.max(np.abs(R3[on_edge])) < 1e-15

            # Theorem 1b-2 (4pt Fz>>0, beta_p = beta^2)
            bp = beta ** 2
            x0p = bp * (alpha1 ** d)
            pp = bp * x0p * sd
            pp[0] = x0p
            M3p = (bp ** 3) * np.outer(sd, sd) * sd[diff]
            np.fill_diagonal(M3p, pp)
            M3p[0, :] = pp
            M3p[:, 0] = pp
            M3p[0, 0] = x0p
            base4 = (bp ** 4 / (alpha1 ** (2 * d))) * np.outer(sd, sd) * sd[diff]
            tot4, r0_4 = 0.0, 0.0
            for z in range(N):
                if z == 0:
                    Fz = M3p.copy()
                    r0_4 += float(np.sum(Fz))
                else:
                    Fz = base4 * (sd[z] * np.outer(sd[diff[z, :]], sd[diff[z, :]]))
                    Fz[0, :] = M3p[z, :]
                    Fz[:, 0] = M3p[z, :]
                    Fz[z, :] = M3p[z, :]
                    Fz[:, z] = M3p[z, :]
                    np.fill_diagonal(Fz, M3p[z, :])
                tot4 += float(np.sum(Fz))
                assert np.min(Fz) >= -1e-15
                assert np.min(np.linalg.eigvalsh(Fz)) >= -1e-14
                # Verify exact Schur_{0,z} formula for nontrivial z
                if z != 0 and sd[z] > 1e-12:
                    keep = [a for a in range(1, N) if a != z]
                    Schur_z = Fz[np.ix_(keep, keep)] - np.outer(Fz[0, keep], Fz[0, keep]) / pp[z]
                    prod_s = stilde[keep] * stilde[diff[z, keep]]
                    Dz = (bp ** 2) * math.sqrt(sd[z]) * (alpha1 ** d) * prod_s
                    diag_z = (bp ** 3) * sd[z] * (alpha1 ** (2 * d)) * prod_s * (1.0 - bp * prod_s)
                    assert np.min(diag_z) >= -1e-15
                    Schur_z_form = np.outer(Dz, Dz) * Rd[np.ix_(keep, keep)] + np.diag(diag_z)
                    assert np.max(np.abs(Schur_z - Schur_z_form)) < 1e-14
            assert abs((tot4 / r0_4) - curated["s5a_4pt_fz_collapse_d123"][f"C{q}"][str(d)]["inv_R0"]) < 1e-4

        results[f"C{q}"] = {
            "T2_over_q": round(T2_over_q, 8),
            "3pt_beta": round(beta, 10),
            "4pt_beta_sq": round(beta ** 2, 10),
            "3pt_d50_ratio_to_vt_d": round(curated["s5a_3pt_collapse"][f"C{q}"]["by_d"]["50"]["ratio_to_vt_d"], 8),
        }
    return results


def make_mk_sym(q: int, d: int, k: int) -> np.ndarray:
    c = math.cos(math.pi / q)
    u1 = 1.0 / (2.0 * c)
    L = np.array([1.0] + [u1 if i in (1, q - 1) else 0.0 for i in range(1, q)])
    Q = np.array([1.0] + [1.0 if i in (1, q - 1) else 0.0 for i in range(1, q)])
    res = np.zeros(q ** d)
    cnt = 0
    for S in itertools.combinations(range(d), k):
        S_set = set(S)
        vec = np.array([1.0])
        for j in range(d):
            vec = np.kron(vec, Q if j in S_set else L)
        res += vec
        cnt += 1
    return res / cnt


def solve_3pt_live(q: int, d: int, obj: np.ndarray) -> tuple[float, np.ndarray, np.ndarray]:
    N = q ** d
    coords = list(itertools.product(range(q), repeat=d))
    idx_of = {c: i for i, c in enumerate(coords)}
    M = cp.Variable((N, N), symmetric=True)
    R = cp.sum(M, axis=1)
    cons = [M >= 0, M >> 0, cp.sum(R) == 1.0, cp.trace(M) == R[0]]
    for a in range(N):
        ca = coords[a]
        na = idx_of[tuple((-ca[j]) % q for j in range(d))]
        for b in range(a, N):
            cb = coords[b]
            ba = idx_of[tuple((cb[j] - ca[j]) % q for j in range(d))]
            if (na, ba) != (a, b) and (ba, na) != (a, b):
                cons.append(M[a, b] == M[na, ba])
    prob = cp.Problem(cp.Minimize(obj @ R), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status == "optimal", f"status={prob.status}"
    return 1.0 / float(prob.value), R.value, M.value


def solve_4pt_live_1d(q: int, obj: np.ndarray) -> float:
    Fz = [cp.Variable((q, q), symmetric=True) for _ in range(q)]
    cons = [F >= 0 for F in Fz] + [F >> 0 for F in Fz]
    cons.append(sum(cp.sum(F) for F in Fz) == 1.0)
    for a in range(q):
        for b in range(a, q):
            for c in range(b, q):
                # S4 invariance: all permutations of (a,b,c) and anchor swap (0,a,b,c)->(-a,b-a,c-a)
                val = Fz[a][b, c]
                for x, y, z in itertools.permutations((a, b, c)):
                    cons.append(Fz[x][y, z] == val)
                na, ba, ca = (-a) % q, (b - a) % q, (c - a) % q
                for x, y, z in itertools.permutations((na, ba, ca)):
                    cons.append(Fz[x][y, z] == val)
    M3 = sum(Fz)
    R = cp.sum(M3, axis=1)
    cons.append(cp.trace(M3) == R[0])
    prob = cp.Problem(cp.Minimize(obj @ R), cons)
    prob.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status == "optimal"
    return 1.0 / float(prob.value)


def check_live_sdp_and_part_1a() -> dict:
    curated = json.loads(DATA_JSON.read_text(encoding="utf-8"))

    # 1. Live 3pt CLARABEL vs curated wick JSON on C5^{1,2} and C7^{1,2}
    inv_c5_1 = solve_3pt_live(5, 1, make_mk_sym(5, 1, 0))[0]
    inv_c5_21 = solve_3pt_live(5, 2, make_mk_sym(5, 2, 1))[0]
    assert abs(inv_c5_1 - THETA_C5) < 1e-6 and abs(inv_c5_21 - 5.0) < 1e-6

    inv_c7_1L = solve_3pt_live(7, 1, make_mk_sym(7, 1, 0))[0]
    inv_c7_1Q = solve_3pt_live(7, 1, make_mk_sym(7, 1, 1))[0]
    assert abs(inv_c7_1L - VARTHETA_C7) < 1e-6 and abs(inv_c7_1Q - 3.0) < 1e-6

    inv_c7_20, R_20, M_20 = solve_3pt_live(7, 2, make_mk_sym(7, 2, 0))
    inv_c7_21, R_21, M_21 = solve_3pt_live(7, 2, make_mk_sym(7, 2, 1))
    inv_c7_22, R_22, M_22 = solve_3pt_live(7, 2, make_mk_sym(7, 2, 2))
    assert abs(inv_c7_20 - curated["clarabel_3pt_s3_dnn_bd_sd"]["C7_d2"]["M_2_0"]["inv"]) < 1e-4
    assert abs(inv_c7_21 - curated["clarabel_3pt_s3_dnn_bd_sd"]["C7_d2"]["M_2_1"]["inv"]) < 1e-4
    assert abs(inv_c7_22 - curated["clarabel_3pt_s3_dnn_bd_sd"]["C7_d2"]["M_2_2"]["inv"]) < 1e-4

    # Check C7^3 & C5^3 curated upward drift
    c7_d3 = curated["clarabel_3pt_s3_dnn_bd_sd"]["C7_d3"]
    assert c7_d3["M_3_3"]["root"] > inv_c7_22 ** 0.5 > inv_c7_1Q  # 3.000 -> 3.2045 -> 3.2817
    assert c7_d3["M_3_1"]["root"] > inv_c7_21 ** 0.5  # 3.2173 -> 3.2827
    c5_d3 = curated["clarabel_3pt_s3_dnn_bd_sd"]["C5_d3"]
    assert c5_d3["M_3_1"]["inv"] > 10.72949 and c5_d3["M_3_3"]["inv"] > 10.0

    # 2. Live 4pt Fz>>0 on C5^1 and C7^1 + curated C5^3 / C7^2 drift check
    inv_4pt_c5_1 = solve_4pt_live_1d(5, make_mk_sym(5, 1, 1))
    inv_4pt_c7_1 = solve_4pt_live_1d(7, make_mk_sym(7, 1, 1))
    assert abs(inv_4pt_c5_1 - 2.0) < 1e-6 and abs(inv_4pt_c7_1 - 3.0) < 1e-6
    assert curated["clarabel_4pt_fz_psd"]["C5_d3"]["M_3_3"]["inv"] > 10.44  # drifts above 10.0!
    assert curated["clarabel_4pt_fz_psd"]["C7_d2"]["M_2_2"]["inv"] < 10.01  # drops to 10.0025 at d=2

    # 3. Part (1a) Non-Realizability Obstructions:
    #    (i) Fourier triple-amplitude excess |Mhat|^2 - R1*R2*R3 > 0 on M* vs <= 0 on S5(a) M_2
    coords2 = np.array(list(itertools.product(range(7), repeat=2)))
    pows2 = np.array([7, 1])
    k3_idx = ((coords2[:, None, :] + coords2[None, :, :]) % 7) @ pows2

    def triple_ft_diag(M_mat: np.ndarray, R_vec: np.ndarray) -> tuple[float, float, float]:
        Mhat = np.fft.fftn(M_mat.reshape(7, 7, 7, 7)).reshape(49, 49)
        Rhat = np.fft.fftn(R_vec.reshape(7, 7)).ravel().real
        assert np.min(Rhat) >= -1e-11
        R123 = Rhat[:, None] * Rhat[None, :] * Rhat[k3_idx]
        max_ex = float(np.max(np.abs(Mhat) ** 2 - R123))
        sum_m2 = float(np.sum(M_mat ** 2))
        sum_r3 = float(np.sum(R_vec ** 3))
        return max_ex, sum_m2, sum_r3

    ex_22, sm2_22, sr3_22 = triple_ft_diag(M_22, R_22)
    ex_21, sm2_21, sr3_21 = triple_ft_diag(M_21, R_21)
    assert ex_22 > 4e-3 and ex_21 > 3e-3

    # Build S5(a) M_2 on C7^2 and check |Mhat|^2 <= R1*R2*R3 yet sum M^2 < sum R^3
    _, alpha1, _, g1, _, beta = build_s5a_primitives(7)
    gd2 = np.outer(g1, g1).ravel()
    sd2 = (alpha1 ** 2) * (1.0 - gd2)
    sd2[0] = 1.0
    x0_2 = beta * (alpha1 ** 2)
    p_2 = beta * x0_2 * sd2
    p_2[0] = x0_2
    diff2 = ((coords2[:, None, :] - coords2[None, :, :]) % 7) @ pows2
    M2_s5a = (beta ** 3) * np.outer(sd2, sd2) * sd2[diff2]
    np.fill_diagonal(M2_s5a, p_2)
    M2_s5a[0, :] = p_2
    M2_s5a[:, 0] = p_2
    M2_s5a[0, 0] = x0_2
    Mt_2 = M2_s5a / np.sum(M2_s5a)
    Rt_2 = Mt_2.sum(axis=1)
    ex_s5a, sm2_s5a, sr3_s5a = triple_ft_diag(Mt_2, Rt_2)
    assert ex_s5a < 1e-13 and sm2_s5a < sr3_s5a * 0.7

    # 3b. Constructive Adaptation P1 checks: Tr(M^2)/R(0)^3 < 1 on S5(a) d=2 (0.775) & spike breaks M00/R0^2,
    #     while genuine codes (I_10, C5^4 KF, C5^4 RADIUS) satisfy Tr(M^2)/R(0)^3 > 2.5 and M00/R0^2 == 1.0
    eff_rank_s5a_2 = float(Rt_2[0] ** 2) / sm2_s5a
    s5a_ratio_r03 = sm2_s5a / float(Rt_2[0] ** 3)
    assert 0.77 < s5a_ratio_r03 < 0.78 and 9.3 < eff_rank_s5a_2 < 9.4
    assert eff_rank_s5a_2 > (1.0 / float(Rt_2[0]))  # 9.352 > 7.248 = 1/R_tilde(0)
    eps_spike = 0.12  # smallest spike at d=2 reaching Tr(M^2) >= R(0)^3; asymptotically O(vartheta_7^{-3d/2})
    M_spike = (1.0 - eps_spike) * Mt_2
    M_spike[0, 0] += eps_spike
    R_spike = M_spike.sum(axis=1)
    assert float(np.sum(M_spike ** 2)) >= float(R_spike[0] ** 3)
    assert M_spike[0, 0] / (R_spike[0] ** 2) > 2.0  # spike breaks flatness M00 = R0^2!

    # 4. Genuine-code mixed-shell falsification & P1 pass: I_10, C5^4 KF, C5^4 RADIUS
    i10 = [(0, 0), (0, 2), (1, 4), (2, 0), (2, 2), (3, 4), (4, 1), (4, 6), (5, 3), (6, 5)]
    for i in range(10):
        for j in range(i + 1, 10):
            assert any(min((i10[i][k] - i10[j][k]) % 7, (i10[j][k] - i10[i][k]) % 7) >= 2 for k in range(2))
    p_i10 = np.zeros((7, 7))
    for pt in i10:
        p_i10[pt] = 0.1
    R_i10 = np.fft.ifftn(np.abs(np.fft.fftn(p_i10)) ** 2).real.ravel()
    assert abs(float(np.sum(R_i10 ** 3)) / float(R_i10[0] ** 3) - 2.662) < 1e-4

    kf_pts = c5_nonlinear_keyed_flat_4d()
    p_kf_arr = np.zeros((5, 5, 5, 5))
    for pt in kf_pts:
        p_kf_arr[pt] = 1.0 / 25.0
    R_kf = np.fft.ifftn(np.abs(np.fft.fftn(p_kf_arr)) ** 2).real.ravel()
    assert abs(float(np.sum(R_kf ** 3)) / float(R_kf[0] ** 3) - 5.8) < 1e-4

    B2 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    tree_pts = [(a, 0, x, y) for a in (0, 2) for x, y in B2] + [(a, 2, x, y) for a in (1, 3) for x, y in B2]
    p_tree = np.zeros((5, 5, 5, 5))
    for pt in tree_pts:
        p_tree[pt] = 1.0 / 20.0
    R_tree = np.fft.ifftn(np.abs(np.fft.fftn(p_tree)) ** 2).real.ravel()
    assert abs(float(np.sum(R_tree ** 3)) / float(R_tree[0] ** 3) - 7.8125) < 1e-4
    sh_i10_011 = sum(R_i10[a] for a, (x, y) in enumerate(coords2) if (x == 0 and y in (1, 6)) or (y == 0 and x in (1, 6)))
    sh_i10_11 = sum(R_i10[a] for a, (x, y) in enumerate(coords2) if (x in (1, 6) and y not in (0, 1, 6)) or (y in (1, 6) and x not in (0, 1, 6)))
    assert abs(sh_i10_011) < 1e-13 and abs(sh_i10_11 - 0.52) < 1e-12

    return {
        "live_C7_d2_3pt": [round(inv_c7_20, 6), round(inv_c7_21, 6), round(inv_c7_22, 6)],
        "live_4pt_1d_C5_C7": [round(inv_4pt_c5_1, 6), round(inv_4pt_c7_1, 6)],
        "Mstar_Q7sq_Mhat2_excess": round(ex_22, 6),
        "S5a_M2_Mhat2_excess": float(ex_s5a),
        "S5a_M2_sumM2_vs_sumR3": [round(sm2_s5a, 6), round(sr3_s5a, 6)],
        "I10_mixed_shell_011": round(sh_i10_11, 6),
    }


def main() -> int:
    out = {
        "status": "PASS",
        "calibration_quartet": check_calibration_quartet(),
        "exact_nf_identities": check_exact_number_field_identities(),
        "all_d_collapse_theorems": check_theorems_1b1_1b2(),
        "live_sdp_and_part_1a": check_live_sdp_and_part_1a(),
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
