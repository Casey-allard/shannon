#!/usr/bin/env python3
"""Standalone verifier for Move 103 Milestone 3 (S4 B131 Regime III & LOCAL_CHECKS; S3 Non-PSD Vrana).

Verifies:
  1. calibration_suite.run_selftest() (`W32.3`, `C_5`, `C_5^4` KF, `G_27`).
  2. S4 B131 Regime III:
     - Exact B131 constants (rho, a, r_*, 27*(3/7)^rho).
     - Exact INTERPOLATION.md F_7[X] truncated-polynomial-ring multiplication matrix rank theorem
       (N=1 u=-t^3: rk=4 <= 2b=4 & rk(M otimes M)=16; N=2 u=t1^3 t2^3: rk=16 <= 2b=20),
       bridging B165 single-block alpha(G_1) decay to Theta(G_1) <= minrk_{F_7}(G_1) <= 7^{3m'} e^{-c'm'}.
     - G_27 exact F_7 rank (7 < 9 = vartheta) & 343v physical Cayley graph vartheta LP (HiGHS).
  3. S4 LOCAL_CHECKS Holonomy Coupling:
     - Exact B_0, B_{+1}, B_{-1} partition on Q = F_7^2 & T_Delta = [(0,0),(4,5),(2,3)].
     - T_Delta^1, T_Delta^2, T_Delta^3 exact |B_D| = (6, 24, 0) (Pigeonhole 2^3 = 8 > 7 collapse).
     - One-sided {0,1}^m \\ {0} check: exists b = True for m <= 6, False at m = 7 (Davenport D(Z_7) = 7).
     - Sidon threshold: ker(1^n) cap {-1,0,1}^n fails at n=5 (25 shifts); unrestricted {-1,0,1}^n fails at n=3 (13 shifts).
  4. S3 H_8, P_6, W32.3, beta_inverse_cone 3-axiom tests & Non-Conic Candidates:
     - Construct H_8 = comp(Paley(17)[S_8]), Hbar_8, P_6 = build_path(6).
     - Exact co-homomorphism witnesses: P_6 <= Hbar_8, Hbar_8 <= P_6 (P_6 === Hbar_8), H_8 <= C_7.
     - Exact vartheta(H_8) = 3.301694342465, vartheta(Hbar_8) = vartheta(P_6) = 3.0 (CLARABEL).
     - Exact alpha(H_8) = 3, alpha(H_8^2) = 10, alpha(H_8 boxtimes Hbar_8) = 9.
     - beta_inverse_cone 3-axiom audit on W_d(3.30) (Axiom (i) COP_7 PASS, cuts X_lov(C_7) -0.017667,
       Axiom (ii) beta_mixed_cop FAIL -0.013281, Axiom (iii) W_d^{otimes 2} FAIL -0.017512) and
       S_n^{(2)} (passes 3 axioms <= NN_n <= COP_n, FAILS C_5=2.572303 > sqrt(5) & C_7=3.98581997).
     - Non-conic / higher-order tests: Parrilo K_n^{(1)} (C_5=2.0 FAIL), FitzGerald-Horn H_n^{(1.50)}
       (min_eig(X_lov(C_7)^{o 1.50}) < 0, fails W32.3), and finite-d alpha_qc (NPA-2) scaling probes
       toward Theta_tr(G) (strictly finite-d scaling probes, NEVER single-copy Vrana falsifiers).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy import sparse
from scipy.optimize import linprog, minimize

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
    check_w32_window,
    lovasz_vartheta_sdp,
    run_selftest,
    strong_product,
)


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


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


def find_homomorphism(A_src: np.ndarray, A_dst: np.ndarray) -> list[int] | None:
    ns, nd = A_src.shape[0], A_dst.shape[0]
    nbrs = [[j for j in range(ns) if A_src[i, j] == 1] for i in range(ns)]
    order = sorted(range(ns), key=lambda u: -len(nbrs[u]))
    mapping = [-1] * ns

    def bt(pos: int) -> bool:
        if pos == ns:
            return True
        u = order[pos]
        for v in range(nd):
            ok = True
            for w in nbrs[u]:
                mw = mapping[w]
                if mw != -1 and A_dst[v, mw] == 0:
                    ok = False
                    break
            if ok:
                mapping[u] = v
                if bt(pos + 1):
                    return True
                mapping[u] = -1
        return False

    return mapping if bt(0) else None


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


def f7_rank(mat: np.ndarray) -> int:
    A = (mat.copy() % 7).astype(int)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


def check_s4_b131_regime_iii() -> dict:
    # 1. Exact B131 constants
    rho = 3.0 * math.log(7.0) / math.log(VARTHETA_C7) - 3.0
    a_def = rho - 5.0 / 3.0
    r_star = 1.0 / a_def - 4.0
    expected_deg_ratio = 27.0 * ((3.0 / 7.0) ** rho)
    assert abs(rho - 1.8677695069) < 1e-8
    assert abs(a_def - 0.2011028402) < 1e-8

    # 2. Exact F_7[X] truncated polynomial ring multiplication matrix rank theorem (INTERPOLATION.md)
    # Case N=1: u = -t^3 in m^3 (h=2), e_0-coeff = 1
    u1_vec = np.zeros(7, dtype=int)
    for j in range(4):
        u1_vec[j] = (-math.comb(3, j) * ((-1) ** (3 - j))) % 7
    assert u1_vec[0] == 1
    M1 = np.array([[u1_vec[(x - y) % 7] for y in range(7)] for x in range(7)], dtype=int)
    for i in range(7):
        assert M1[i, i] == 1
    rk1 = f7_rank(M1)
    h1 = 2
    q1 = (6 * 1 + h1) // 2  # 4
    b1 = sum(1 for al in range(7) if al > q1)  # 2
    assert rk1 <= 2 * b1 and rk1 == 4
    rk1_sq = f7_rank(np.kron(M1, M1) % 7)
    assert rk1_sq == rk1 * rk1 == 16

    # Case N=2: u = t_1^3 t_2^3 in m^6 (h=5), e_0-coeff = 1
    verts2 = [(a, b) for a in range(7) for b in range(7)]
    v2_idx = {v: i for i, v in enumerate(verts2)}
    u2_vec = np.zeros(49, dtype=int)
    for j in range(4):
        cj = math.comb(3, j) * ((-1) ** (3 - j))
        for k in range(4):
            ck = math.comb(3, k) * ((-1) ** (3 - k))
            u2_vec[v2_idx[(j % 7, k % 7)]] = (u2_vec[v2_idx[(j % 7, k % 7)]] + cj * ck) % 7
    assert u2_vec[0] == 1
    M2 = np.array(
        [[u2_vec[v2_idx[((x1 - y1) % 7, (x2 - y2) % 7)]] for (y1, y2) in verts2] for (x1, x2) in verts2],
        dtype=int,
    )
    for i in range(49):
        assert M2[i, i] == 1
    rk2 = f7_rank(M2)
    h2 = 5
    q2 = (6 * 2 + h2) // 2  # 8
    b2 = sum(1 for al1 in range(7) for al2 in range(7) if al1 + al2 > q2)  # 10
    assert rk2 == 16 and rk2 <= 2 * b2

    # 3. G_27 exact F_7 rank vs vartheta(G_27) = 9
    _, G27 = build_g27()
    rk_g27_f7 = f7_rank((np.eye(27, dtype=int) - G27.astype(int)) % 7)
    assert rk_g27_f7 == 7

    # 4. Concrete m'=1 physical Cayley graph G_phys(u+v+w, u+2v+4w) on F_7^3 (343v)
    J = (0, 1, 6)
    pts3 = list(itertools.product(range(7), repeat=3))
    S_phys = set()
    for u, v, w in pts3:
        if (u, v, w) == (0, 0, 0):
            continue
        if u in J and v in J and w in J and ((u + v + w) % 7 in J) and ((u + 2 * v + 4 * w) % 7 in J):
            S_phys.add((u, v, w))
    assert len(S_phys) == 6
    pts_arr = np.array(pts3, dtype=float)
    C_mat = np.cos((2.0 * math.pi / 7.0) * (pts_arr @ pts_arr.T))
    bounds = []
    for idx, pt in enumerate(pts3):
        if idx == 0:
            bounds.append((1.0, 1.0))
        elif pt in S_phys:
            bounds.append((0.0, 0.0))
        else:
            bounds.append((-1.0, 1.0))
    res = linprog(-np.ones(343), A_ub=-C_mat, b_ub=np.zeros(343), bounds=bounds, method="highs")
    assert res.success
    vt_phys = -float(res.fun)
    assert 162.5 < vt_phys < 162.6

    return {
        "rho": round(rho, 10),
        "a_deficit": round(a_def, 10),
        "r_star": round(r_star, 10),
        "expected_deg_ratio_27_3_7_rho": round(expected_deg_ratio, 6),
        "N1_F7_ring_rank": rk1,
        "N1_bound_2b": 2 * b1,
        "N1_kron_sq_rank": rk1_sq,
        "N2_F7_ring_rank": rk2,
        "N2_bound_2b": 2 * b2,
        "G27_F7_rank": rk_g27_f7,
        "G_phys_343v_S_size": len(S_phys),
        "G_phys_343v_vartheta": round(vt_phys, 6),
    }


def check_s4_local_checks_holonomy() -> dict:
    B0 = {(a, b) for a in (0, 1, 6) for b in (0, 1, 6)} - {(0, 0)}
    Bp = {(a, b) for a in (4, 5, 6) for b in (3, 4, 5)}
    Bm = {(a, b) for a in (1, 2, 3) for b in (2, 3, 4)}
    assert len(B0) == 8 and len(Bp) == 9 and len(Bm) == 9

    def nu_edge(x: tuple[int, int], y: tuple[int, int]) -> int | None:
        d = ((y[0] - x[0]) % 7, (y[1] - x[1]) % 7)
        if d in B0:
            return 0
        if d in Bp:
            return 1
        if d in Bm:
            return -1
        return None

    Td = [(0, 0), (4, 5), (2, 3)]
    for i in range(3):
        assert nu_edge(Td[i], Td[(i + 1) % 3]) == 1

    td_results = {}
    for m in (1, 2, 3):
        pts = list(itertools.product(Td, repeat=m))
        shifts = set()
        for i in range(len(pts)):
            for j in range(i + 1, len(pts)):
                s_vec = []
                ok = True
                for k in range(m):
                    if pts[i][k] == pts[j][k]:
                        s_vec.append(0)
                    else:
                        nv = nu_edge(pts[i][k], pts[j][k])
                        if nv is None:
                            ok = False
                            break
                        s_vec.append(nv)
                if ok:
                    shifts.add(tuple(s_vec))
        bd_cnt = sum(
            1
            for b in itertools.product(range(7), repeat=m)
            if all(sum(b[k] * s[k] for k in range(m)) % 7 != 0 for s in shifts)
        )
        td_results[f"m{m}"] = {"vertices": len(pts), "distinct_shifts": len(shifts), "B_D_size": bd_cnt}

    assert td_results["m1"]["B_D_size"] == 6
    assert td_results["m2"]["B_D_size"] == 24
    assert td_results["m3"]["B_D_size"] == 0

    # One-sided {0,1}^m \ {0} Davenport D(Z_7) = 7 threshold
    one_sided = {}
    for m in range(1, 8):
        found = any(
            all(sum(b[k] * z[k] for k in range(m)) % 7 != 0 for z in itertools.product((0, 1), repeat=m) if any(z))
            for b in itertools.product(range(1, 7), repeat=m)
        )
        one_sided[f"m{m}"] = found
    assert all(one_sided[f"m{m}"] for m in range(1, 7))
    assert not one_sided["m7"]

    # Sidon thresholds: ker(1^n) cap {-1,0,1}^n vs full {-1,0,1}^n \ {0}
    def has_single_b(n: int, restrict_ker: bool) -> tuple[int, bool]:
        seen: set[tuple[int, ...]] = set()
        for s_vec in itertools.product((-1, 0, 1), repeat=n):
            if not any(s_vec):
                continue
            if restrict_ker and (sum(s_vec) % 7 != 0):
                continue
            neg = tuple(-x for x in s_vec)
            seen.add(min(s_vec, neg))
        shifts = sorted(seen)
        ok = any(
            all(sum(b[i] * s_vec[i] for i in range(n)) % 7 != 0 for s_vec in shifts)
            for b in itertools.product(range(7), repeat=n)
        )
        return len(shifts), ok

    ker_n4_cnt, ker_n4_ok = has_single_b(4, True)
    ker_n5_cnt, ker_n5_ok = has_single_b(5, True)
    full_n2_cnt, full_n2_ok = has_single_b(2, False)
    full_n3_cnt, full_n3_ok = has_single_b(3, False)
    assert ker_n4_ok and (not ker_n5_ok) and ker_n5_cnt == 25
    assert full_n2_ok and (not full_n3_ok) and full_n3_cnt == 13

    return {
        "T_Delta_powers": td_results,
        "one_sided_cube_D_Z7": one_sided,
        "ker_1n_n4": {"shifts": ker_n4_cnt, "single_b": ker_n4_ok},
        "ker_1n_n5": {"shifts": ker_n5_cnt, "single_b": ker_n5_ok},
        "full_cube_n2": {"shifts": full_n2_cnt, "single_b": full_n2_ok},
        "full_cube_n3": {"shifts": full_n3_cnt, "single_b": full_n3_ok},
    }


def check_s3_h8_p6_and_candidates() -> dict:
    C5 = build_cycle(5).astype(int)
    C7 = build_cycle(7).astype(int)
    C7_bar = build_complement(C7).astype(int)
    P6 = build_path(6).astype(int)
    P6_bar = build_complement(P6).astype(int)
    H8, H8_bar = build_h8()
    H8_i, H8_bar_i = H8.astype(int), H8_bar.astype(int)

    # 1. Exact co-homomorphisms: G <= H iff G_bar -> H_bar
    w_p6_le_h8bar = find_homomorphism(P6_bar, H8_i)
    w_h8bar_le_p6 = find_homomorphism(H8_i, P6_bar)
    w_h8_le_c7 = find_homomorphism(H8_bar_i, C7_bar)
    assert w_p6_le_h8bar is not None and verify_homomorphism(P6_bar, H8_i, w_p6_le_h8bar)
    assert w_h8bar_le_p6 is not None and verify_homomorphism(H8_i, P6_bar, w_h8bar_le_p6)
    assert w_h8_le_c7 is not None and verify_homomorphism(H8_bar_i, C7_bar, w_h8_le_c7)

    # 2. Exact vartheta & alpha on H_8, Hbar_8, P_6
    vt_h8 = lovasz_vartheta_sdp(H8)
    vt_h8bar = lovasz_vartheta_sdp(H8_bar)
    vt_p6 = lovasz_vartheta_sdp(P6)
    assert abs(vt_h8 - 3.301694342465) < 1e-7
    assert abs(vt_h8bar - 3.0) < 1e-7
    assert abs(vt_p6 - 3.0) < 1e-7

    alpha_h8 = alpha_exact_bitmask(H8_i)
    alpha_h8_sq = alpha_exact_bitmask(strong_product(H8, H8).astype(int))
    alpha_h8_h8bar = alpha_exact_bitmask(strong_product(H8, H8_bar).astype(int))
    assert alpha_h8 == 3 and alpha_h8_sq == 10 and alpha_h8_h8bar == 9

    w32_check = check_w32_window(VARTHETA_C7, VARTHETA_C7_COMP, THETA_C5)
    assert w32_check["product_ge_7"] and w32_check["c5_sound"]

    # 3. beta_inverse_cone 3-axiom tests on W_d(3.30) and S_n^{(2)}
    A1 = C7.astype(float)
    I7 = np.eye(7)
    J7 = np.ones((7, 7))
    subsets = [[i for i in range(7) if (mask >> i) & 1] for mask in range(1, 128)]

    def is_cop7(y_val: float, t_val: float = 3.30) -> bool:
        W = t_val * I7 + y_val * A1 - J7
        for idx in subsets:
            k = len(idx)
            if k == 1:
                if W[idx[0], idx[0]] < -1e-12:
                    return False
                continue
            Ws = W[np.ix_(idx, idx)]
            try:
                z = np.linalg.solve(Ws, np.ones(k))
                if np.all(z > -1e-12):
                    sz = float(np.sum(z))
                    if sz < 0 or (sz > 0 and 1.0 / sz < -1e-11):
                        return False
            except np.linalg.LinAlgError:
                pass
            ev, V = np.linalg.eigh(Ws)
            for r in range(k):
                if ev[r] < -1e-11 and (np.all(V[:, r] >= -1e-12) or np.all(V[:, r] <= 1e-12)):
                    return False
        return True

    lo, hi = 1.84, 2.5
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if is_cop7(mid):
            hi = mid
        else:
            lo = mid
    y_330 = hi
    assert is_cop7(y_330)
    W_330 = 3.30 * I7 + y_330 * A1 - J7
    eigs_w, vecs_w = np.linalg.eigh(W_330)
    assert eigs_w[0] < -0.07

    s_7 = 2.0 * math.cos(math.pi / 7.0)
    u_1 = 1.0 / s_7
    p1 = (1.0 + 2.0 * u_1 * np.cos(6.0 * math.pi * np.arange(7) / 7.0)) / 7.0
    p1 = p1 * (VARTHETA_C7 / 7.0)
    X_lov_c7 = np.array([[p1[(i - j) % 7] for j in range(7)] for i in range(7)])
    cut_xlov = float(np.sum(W_330 * X_lov_c7))
    assert abs(cut_xlov - (3.30 - VARTHETA_C7)) < 1e-10

    # Axiom (ii) / beta_mixed_cop witness: rank-1 PSD P = [1,-1]^T[1,-1]
    z_neg = vecs_w[:, 0]
    x_rk1 = np.kron(np.maximum(z_neg, 0.0), [1.0, 0.0]) + np.kron(np.maximum(-z_neg, 0.0), [0.0, 1.0])
    x_rk1 /= np.sum(x_rk1)
    P_rk1 = np.outer([1.0, -1.0], [1.0, -1.0])
    val_ax2 = float(x_rk1 @ np.kron(W_330, P_rk1) @ x_rk1)
    assert val_ax2 < -0.01

    # Axiom (iii) failure: min_{Delta_48} W_330 otimes W_330
    W_sq = np.kron(W_330, W_330)
    best_ax3 = 1.0
    rng = np.random.default_rng(7)
    for trial in range(15):
        x0 = np.ones(49) / 49.0 if trial == 0 else rng.exponential(size=49)
        x0 /= np.sum(x0)
        res_sq = minimize(
            lambda x: float(x @ W_sq @ x),
            x0,
            bounds=[(0.0, 1.0)] * 49,
            constraints={"type": "eq", "fun": lambda x: np.sum(x) - 1.0},
            method="SLSQP",
        )
        if res_sq.fun < best_ax3:
            best_ax3 = float(res_sq.fun)
    assert best_ax3 < -0.017

    # Exact S_n^{(2)} values (satisfies Axioms i-iii, fails C_5 & C_7)
    phi_gold = (1.0 + math.sqrt(5.0)) / 2.0
    sn2_c5 = 1.0 + 2.0 / math.sqrt(phi_gold)
    sn2_c7bar = 1.0 + 2.0 / math.sqrt(s_7)
    best_sn2_c7 = 0.0
    for ang in np.linspace(0.0, math.pi / 2.0, 10000):
        u2, u3 = math.cos(ang), math.sin(ang)
        neg_denoms = [
            -(u2 * u2 * 2.0 * math.cos(4.0 * math.pi * k / 7.0) + u3 * u3 * 2.0 * math.cos(6.0 * math.pi * k / 7.0))
            for k in (1, 2, 3)
        ]
        pos_denoms = [d for d in neg_denoms if d > 0.0]
        if pos_denoms:
            r2_max = min(1.0 / d for d in pos_denoms)
            val = 1.0 + 2.0 * math.sqrt(r2_max) * (u2 + u3)
            if val > best_sn2_c7:
                best_sn2_c7 = val
    assert sn2_c5 > THETA_C5 + 0.3
    assert best_sn2_c7 > VARTHETA_C7 + 0.6

    # 4. Parrilo K_n^{(1)} (theta^{(1)}(G)) check
    def parrilo_k1(A: np.ndarray) -> float:
        n = A.shape[0]
        t_var = cp.Variable()
        M = cp.Variable((n, n), symmetric=True)
        cons = [cp.diag(M) == t_var - 1.0]
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j] == 0:
                    cons.append(M[i, j] == -1.0)
        P_list = [cp.Variable((n, n), symmetric=True) for _ in range(n)]
        for k in range(n):
            cons.append(P_list[k] >> 0)
        for i in range(n):
            cons.append(P_list[i][i, i] == M[i, i])
            for j in range(n):
                if i != j:
                    cons.append(P_list[j][i, i] + 2.0 * P_list[i][i, j] == M[i, i] + 2.0 * M[i, j])
        for i in range(n):
            for j in range(i + 1, n):
                for k in range(j + 1, n):
                    cons.append(P_list[i][j, k] + P_list[j][i, k] + P_list[k][i, j] <= M[i, j] + M[i, k] + M[j, k])
        prob = cp.Problem(cp.Minimize(t_var), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob.status == "optimal"
        return float(prob.value)

    p1_c5 = parrilo_k1(C5)
    p1_c7 = parrilo_k1(C7)
    p1_c7bar = parrilo_k1(C7_bar)
    p1_p6 = parrilo_k1(P6)
    p1_h8 = parrilo_k1(H8_i)
    assert abs(p1_c5 - 2.0) < 1e-6  # fails C_5 = sqrt(5)
    assert abs(p1_c7 - 3.0) < 1e-6
    assert abs(p1_c7bar - 2.0) < 1e-6
    assert abs(p1_p6 - 3.0) < 1e-6
    assert abs(p1_h8 - 3.0) < 1e-6

    # 5. FitzGerald-Horn H_n^{(1.50)} X_lov_DNN^{o 1.50} check
    fh_min_eigs = {}
    for nm, G in [("C5", C5), ("C7", C7), ("C7_bar", C7_bar), ("P6", P6), ("H8", H8_i)]:
        n = G.shape[0]
        X = cp.Variable((n, n), symmetric=True)
        cons = [X >> 0, X >= 0, cp.trace(X) == 1.0]
        edges = np.argwhere(np.triu(G, k=1) == 1)
        if len(edges) > 0:
            cons.append(X[edges[:, 0], edges[:, 1]] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
        Xv = np.maximum(X.value, 0.0)
        fh_min_eigs[nm] = float(np.linalg.eigvalsh(Xv ** 1.5)[0])
    assert fh_min_eigs["C7"] < -0.001
    assert fh_min_eigs["C5"] > 0.01 and fh_min_eigs["C7_bar"] > 0.01 and fh_min_eigs["H8"] > 0.0

    # 6. Finite-d alpha_qc (NPA-2) scaling probes toward Theta_tr(G) (NOT single-copy Vrana falsifiers!)
    def npa2_probe_feasible(A: np.ndarray, kv: float) -> tuple[bool, float]:
        n = A.shape[0]
        pairs = [(u, v) for u in range(n) for v in range(u + 1, n) if A[u, v] == 0]
        pair_idx = {}
        for idx, (u, v) in enumerate(pairs):
            pair_idx[(u, v)] = idx
            pair_idx[(v, u)] = idx
        triples = []
        triple_idx = {}
        for a, b in pairs:
            for c in range(b + 1, n):
                if A[a, c] == 0 and A[b, c] == 0:
                    tid = len(triples)
                    triples.append((a, b, c))
                    for perm in itertools.permutations((a, b, c)):
                        triple_idx[perm] = tid
        np_v, nt_v = len(pairs), len(triples)
        assert nt_v > 0, "3-color NPA-2 requires at least one independent triple (else alpha_qc <= 2)"
        rp_r, rp_c = [], []
        for idx, (u, v) in enumerate(pairs):
            rp_r.extend([u, v])
            rp_c.extend([idx, idx])
        R_P = sparse.csc_matrix((np.ones(len(rp_r)), (rp_r, rp_c)), shape=(n, np_v))
        rt_r, rt_c = [], []
        for tid, (a, b, c) in enumerate(triples):
            for u, v in ((a, b), (a, c), (b, c)):
                rt_r.append(pair_idx[(u, v)])
                rt_c.append(tid)
        R_T = sparse.csc_matrix((np.ones(len(rt_r)), (rt_r, rt_c)), shape=(np_v, nt_v))

        w = cp.Variable(n, nonneg=True)
        p_vec = cp.Variable(np_v, nonneg=True)
        t_vec = cp.Variable(nt_v)
        s_var = cp.Variable()
        cons = [cp.sum(w) == float(n), R_P @ p_vec == w, R_T @ t_vec == p_vec, s_var <= 1.0, s_var >= -5.0]
        for a in range(n):
            Wa = [u for u in range(n) if u != a and A[a, u] == 0]
            ma = len(Wa)
            if ma == 0:
                continue
            diag_p = np.array([pair_idx[(a, u)] for u in Wa], dtype=int)
            pw_r, pw_c, t_r, t_c = [], [], [], []
            for ii in range(ma):
                u = Wa[ii]
                for jj in range(ii + 1, ma):
                    v = Wa[jj]
                    if A[u, v] == 0:
                        pid = pair_idx[(u, v)]
                        tid = triple_idx[(a, u, v)]
                        pw_r.extend([ii * ma + jj, jj * ma + ii])
                        pw_c.extend([pid, pid])
                        t_r.extend([ii * ma + jj, jj * ma + ii])
                        t_c.extend([tid, tid])
            M_PW = sparse.csc_matrix((np.ones(len(pw_r)), (pw_r, pw_c)), shape=(ma * ma, np_v))
            M_T = sparse.csc_matrix((np.ones(len(t_r)), (t_r, t_c)), shape=(ma * ma, nt_v))
            Da = cp.diag(p_vec[diag_p])
            PWa = cp.reshape(M_PW @ p_vec, (ma, ma), order="C")
            Ta = cp.reshape(M_T @ t_vec, (ma, ma), order="C")
            D_comp_a = cp.diag(w[Wa] - p_vec[diag_p])
            Ima = np.eye(ma)
            cons += [
                Da + (kv - 2.0) * Ta >> s_var * Ima,
                Da - Ta >> 0,
                D_comp_a + (kv - 2.0) * (PWa - Ta) >> s_var * Ima,
                D_comp_a - (PWa - Ta) >> 0,
            ]
        prob = cp.Problem(cp.Maximize(s_var), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob.status == "optimal", f"status={prob.status} at k={kv}"
        sv = float(prob.value)
        return sv >= -1e-6, sv

    def npa2_cycle_sq_feasible(q: int, kv: float) -> tuple[bool, float]:
        """Exact B_2 + translation-reduced 3-color NPA-2 SDP for C_q^{boxtimes 2}."""
        verts = [(x, y) for x in range(q) for y in range(q)]
        N = q * q
        v_idx = {v: i for i, v in enumerate(verts)}
        def is_cadj(u: tuple[int, int]) -> bool:
            return all(c in (0, 1, q - 1) for c in u)
        def canon2(u: tuple[int, int]) -> tuple[int, int]:
            return tuple(sorted((min(c, q - c) for c in u)))  # type: ignore[return-value]

        W = [v for v in verts if not is_cadj(v)]
        m = len(W)
        W_loc = {v: i for i, v in enumerate(W)}
        p_orbs = sorted({canon2(v) for v in W})
        p_map = {k: i for i, k in enumerate(p_orbs)}
        n_p = len(p_orbs)
        p_counts = np.zeros(n_p)
        for v in W:
            p_counts[p_map[canon2(v)]] += 1.0

        b2_acts = [((p0, p1), (s0, s1)) for p0, p1 in ((0, 1), (1, 0)) for s0 in (1, -1) for s1 in (1, -1)]
        t_orbs: dict[tuple[tuple[int, int], tuple[int, int]], int] = {}
        pair_to_torb = np.full((m, m), -1, dtype=int)
        for i in range(m):
            u = W[i]
            for j in range(i + 1, m):
                v = W[j]
                diff = ((u[0] - v[0]) % q, (u[1] - v[1]) % q)
                if is_cadj(diff):
                    continue
                if pair_to_torb[i, j] != -1:
                    continue
                # Symmetrize under S_3 of (0, u, v) and B_2!
                nu, nv = ((-u[0]) % q, (-u[1]) % q), ((-v[0]) % q, (-v[1]) % q)
                vu = ((v[0] - u[0]) % q, (v[1] - u[1]) % q)
                base_pairs = [(u, v), (v, u), (diff, nv), (nv, diff), (vu, nu), (nu, vu)]
                orb_elems = set()
                for a_v, b_v in base_pairs:
                    for perm, sgns in b2_acts:
                        ga = ((sgns[0] * a_v[perm[0]]) % q, (sgns[1] * a_v[perm[1]]) % q)
                        gb = ((sgns[0] * b_v[perm[0]]) % q, (sgns[1] * b_v[perm[1]]) % q)
                        orb_elems.add((W_loc[ga], W_loc[gb]))
                tid = len(t_orbs)
                t_orbs[(u, v)] = tid
                for ii, jj in orb_elems:
                    pair_to_torb[ii, jj] = tid
        n_t = len(t_orbs)

        rt_r, rt_c, rt_v = [], [], []
        for pid, orb_k in enumerate(p_orbs):
            # pick representative u in W with canon2(u) == orb_k
            u = next(v for v in W if canon2(v) == orb_k)
            ui = W_loc[u]
            cnts: dict[int, int] = {}
            for vi in range(m):
                tid = int(pair_to_torb[ui, vi])
                if tid != -1:
                    cnts[tid] = cnts.get(tid, 0) + 1
            for tid, cnt in cnts.items():
                rt_r.append(pid)
                rt_c.append(tid)
                rt_v.append(float(cnt))
        R_T = sparse.csc_matrix((rt_v, (rt_r, rt_c)), shape=(n_p, n_t))

        diag_p = np.array([p_map[canon2(v)] for v in W], dtype=int)
        pw_r, pw_c, t_r, t_c = [], [], [], []
        for ii in range(m):
            u = W[ii]
            for jj in range(ii + 1, m):
                v = W[jj]
                tid = int(pair_to_torb[ii, jj])
                if tid != -1:
                    diff = ((u[0] - v[0]) % q, (u[1] - v[1]) % q)
                    pid = p_map[canon2(diff)]
                    pw_r.extend([ii * m + jj, jj * m + ii])
                    pw_c.extend([pid, pid])
                    t_r.extend([ii * m + jj, jj * m + ii])
                    t_c.extend([tid, tid])
        M_PW = sparse.csc_matrix((np.ones(len(pw_r)), (pw_r, pw_c)), shape=(m * m, n_p))
        M_T = sparse.csc_matrix((np.ones(len(t_r)), (t_r, t_c)), shape=(m * m, n_t))

        p_o = cp.Variable(n_p, nonneg=True)
        t_o = cp.Variable(n_t)
        s_var = cp.Variable()
        D_a = cp.diag(p_o[diag_p])
        PW_a = cp.reshape(M_PW @ p_o, (m, m), order="C")
        T_a = cp.reshape(M_T @ t_o, (m, m), order="C")
        Im = np.eye(m)
        cons = [
            p_counts @ p_o == 1.0,
            R_T @ t_o == p_o,
            s_var <= 1.0,
            s_var >= -5.0,
            D_a + (kv - 2.0) * T_a >> s_var * Im,
            D_a - T_a >> 0,
            Im - D_a + (kv - 2.0) * (PW_a - T_a) >> s_var * Im,
            Im - D_a - (PW_a - T_a) >> 0,
        ]
        prob = cp.Problem(cp.Maximize(s_var), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        assert prob.status == "optimal", f"status={prob.status} at q={q}, k={kv}"
        sv = float(prob.value)
        return sv >= -1e-6, sv

    # d=1 exact probes (showing d=1 trap: C_5 & C_7_bar have 0 independent triples => alpha_qc=2 < sqrt(5), 2.1099)
    def count_triples(A: np.ndarray) -> int:
        n = A.shape[0]
        return sum(
            1
            for a in range(n)
            for b in range(a + 1, n)
            if A[a, b] == 0
            for c in range(b + 1, n)
            if A[a, c] == 0 and A[b, c] == 0
        )

    assert count_triples(C5) == 0 and count_triples(C7_bar) == 0
    assert npa2_probe_feasible(C7, 2.999)[0] and not npa2_probe_feasible(C7, 3.05)[0]
    assert npa2_probe_feasible(P6, 2.999)[0] and not npa2_probe_feasible(P6, 3.05)[0]
    ok_h8_lo, sv_h8_lo = npa2_probe_feasible(H8_i, 2.99)
    ok_h8_hi, sv_h8_hi = npa2_probe_feasible(H8_i, 3.05)
    assert ok_h8_lo and not ok_h8_hi

    # Exact Z_2 x D_7 Slater-reduced all-8-orbit w_free NPA-2 SDP on H_8 boxtimes C_7 (56v)
    def npa2_h8_c7_allroot_wfree(kv: float) -> tuple[bool, float]:
        A_prod = strong_product(H8, C7).astype(int)
        n = 56
        sigma = [3, 2, 1, 0, 7, 6, 5, 4]
        auts = [
            [(s_h[i] * 7 + ((sgn * j + sh) % 7)) for i in range(8) for j in range(7)]
            for s_h in (list(range(8)), sigma)
            for sgn in (1, -1)
            for sh in range(7)
        ]
        v_oid = [-1] * n
        v_orbs = []
        for u in range(n):
            if v_oid[u] != -1:
                continue
            orb = sorted({g[u] for g in auts})
            oid = len(v_orbs)
            v_orbs.append(orb)
            for x in orb:
                v_oid[x] = oid
        nv_o = len(v_orbs)
        v_counts = np.array([len(o) for o in v_orbs], dtype=float)
        pairs = [(u, v) for u in range(n) for v in range(u + 1, n) if A_prod[u, v] == 0]
        p_oid = {}
        p_orbs = []
        for u, v in pairs:
            if (u, v) in p_oid:
                continue
            orb = sorted({(min(g[u], g[v]), max(g[u], g[v])) for g in auts})
            oid = len(p_orbs)
            p_orbs.append(orb)
            for a, b in orb:
                p_oid[(a, b)] = p_oid[(b, a)] = oid
        np_o = len(p_orbs)
        t_oid = {}
        t_orbs = []
        for u, v in pairs:
            for w in range(v + 1, n):
                if A_prod[u, w] == 0 and A_prod[v, w] == 0 and (u, v, w) not in t_oid:
                    orb = sorted({tuple(sorted((g[u], g[v], g[w]))) for g in auts})
                    oid = len(t_orbs)
                    t_orbs.append(orb)
                    for tri in orb:
                        for perm in itertools.permutations(tri):
                            t_oid[perm] = oid
        nt_o = len(t_orbs)
        rp_r, rp_c, rp_v = [], [], []
        for vo, orb in enumerate(v_orbs):
            u0 = orb[0]
            cnts: dict[int, int] = {}
            for v in range(n):
                if v != u0 and A_prod[u0, v] == 0:
                    po = p_oid[(u0, v)]
                    cnts[po] = cnts.get(po, 0) + 1
            for po, c in cnts.items():
                rp_r.append(vo)
                rp_c.append(po)
                rp_v.append(float(c))
        R_P = sparse.csc_matrix((rp_v, (rp_r, rp_c)), shape=(nv_o, np_o))
        rt_r, rt_c, rt_v = [], [], []
        for po, orb in enumerate(p_orbs):
            u0, v0 = orb[0]
            cnts = {}
            for w in range(n):
                if w != u0 and w != v0 and A_prod[u0, w] == 0 and A_prod[v0, w] == 0:
                    to = t_oid[(u0, v0, w)]
                    cnts[to] = cnts.get(to, 0) + 1
            for to, c in cnts.items():
                rt_r.append(po)
                rt_c.append(to)
                rt_v.append(float(c))
        R_T = sparse.csc_matrix((rt_v, (rt_r, rt_c)), shape=(np_o, nt_o))

        def to_csc(arr: np.ndarray) -> sparse.csc_matrix:
            nv, r, _ = arr.shape
            return sparse.csc_matrix(arr.reshape(nv, r * r).T)

        rblocks = []
        for orb in v_orbs:
            a = orb[0]
            Wa = [u for u in range(n) if u != a and A_prod[a, u] == 0]
            ma = len(Wa)
            W_loc = {u: idx for idx, u in enumerate(Wa)}
            cols_p, cols_m = [], []
            for u in Wa:
                uh, uj = u // 7, u % 7
                if uj == 0:
                    v = np.zeros(ma)
                    v[W_loc[u]] = 1.0
                    cols_p.append(v)
                elif uj in (1, 2, 3):
                    u_neg = uh * 7 + (7 - uj)
                    vp = np.zeros(ma)
                    vp[W_loc[u]] = vp[W_loc[u_neg]] = 2.0 ** -0.5
                    vm = np.zeros(ma)
                    vm[W_loc[u]] = 2.0 ** -0.5
                    vm[W_loc[u_neg]] = -(2.0 ** -0.5)
                    cols_p.append(vp)
                    cols_m.append(vm)
            Qp = np.column_stack(cols_p)
            Qm = np.column_stack(cols_m)
            mp, mm = Qp.shape[1], Qm.shape[1]
            u1p = Qp.T @ np.ones(ma)
            u1p /= np.linalg.norm(u1p)
            Qfull, _ = np.linalg.qr(np.column_stack([u1p, np.eye(mp)[:, :-1]]))
            Qpp = Qp @ Qfull[:, 1:]  # orthogonal complement of 1_ma inside V_+

            Da_p = np.zeros((np_o, ma))
            Dw_p = np.zeros((nv_o, ma))
            for ii, u in enumerate(Wa):
                Da_p[p_oid[(a, u)], ii] = 1.0
                Dw_p[v_oid[u], ii] = 1.0
            PW_raw = np.zeros((np_o, ma, ma))
            T_raw = np.zeros((nt_o, ma, ma))
            for ii in range(ma):
                for jj in range(ii + 1, ma):
                    if A_prod[Wa[ii], Wa[jj]] == 0:
                        po = p_oid[(Wa[ii], Wa[jj])]
                        to = t_oid[(a, Wa[ii], Wa[jj])]
                        PW_raw[po, ii, jj] = PW_raw[po, jj, ii] = 1.0
                        T_raw[to, ii, jj] = T_raw[to, jj, ii] = 1.0
            B_Da_p = np.array([Qp.T @ np.diag(Da_p[po]) @ Qp for po in range(np_o)])
            B_Da_pp = np.array([Qpp.T @ np.diag(Da_p[po]) @ Qpp for po in range(np_o)])
            B_Da_m = np.array([Qm.T @ np.diag(Da_p[po]) @ Qm for po in range(np_o)])
            B_Dw_p = np.array([Qp.T @ np.diag(Dw_p[vo2]) @ Qp for vo2 in range(nv_o)])
            B_Dw_m = np.array([Qm.T @ np.diag(Dw_p[vo2]) @ Qm for vo2 in range(nv_o)])
            B_PW_p = Qp.T @ PW_raw @ Qp
            B_PW_m = Qm.T @ PW_raw @ Qm
            B_T_p = Qp.T @ T_raw @ Qp
            B_T_pp = Qpp.T @ T_raw @ Qpp
            B_T_m = Qm.T @ T_raw @ Qm
            rblocks.append((
                mp, mm,
                to_csc(B_Da_p), to_csc(B_Da_pp), to_csc(B_Da_m),
                to_csc(B_Dw_p), to_csc(B_Dw_m),
                to_csc(B_PW_p), to_csc(B_PW_m),
                to_csc(B_T_p), to_csc(B_T_pp), to_csc(B_T_m),
            ))

        w_o = cp.Variable(nv_o, nonneg=True)
        p_o = cp.Variable(np_o, nonneg=True)
        t_o = cp.Variable(nt_o)
        s_var = cp.Variable()
        cons = [v_counts @ w_o == float(n), R_P @ p_o == w_o, R_T @ t_o == p_o, s_var <= 1.0, s_var >= -5.0]
        for mp, mm, sp_Dap, sp_Dapp, sp_Dam, sp_Dwp, sp_Dwm, sp_PWp, sp_PWm, sp_Tp, sp_Tpp, sp_Tm in rblocks:
            Dap = cp.reshape(sp_Dap @ p_o, (mp, mp), order="C")
            Dapp = cp.reshape(sp_Dapp @ p_o, (mp - 1, mp - 1), order="C")
            Dwp = cp.reshape(sp_Dwp @ w_o, (mp, mp), order="C")
            PWp = cp.reshape(sp_PWp @ p_o, (mp, mp), order="C")
            Tp = cp.reshape(sp_Tp @ t_o, (mp, mp), order="C")
            Tpp = cp.reshape(sp_Tpp @ t_o, (mp - 1, mp - 1), order="C")
            Imp = np.eye(mp)
            cons += [
                Dap + (kv - 2.0) * Tp >> s_var * Imp,
                Dapp - Tpp >> 0,
                (Dwp - Dap) + (kv - 2.0) * (PWp - Tp) >> s_var * Imp,
                (Dwp - Dap) - (PWp - Tp) >> 0,
            ]
            Dam = cp.reshape(sp_Dam @ p_o, (mm, mm), order="C")
            Dwm = cp.reshape(sp_Dwm @ w_o, (mm, mm), order="C")
            PWm = cp.reshape(sp_PWm @ p_o, (mm, mm), order="C")
            Tm = cp.reshape(sp_Tm @ t_o, (mm, mm), order="C")
            Imm = np.eye(mm)
            cons += [
                Dam + (kv - 2.0) * Tm >> s_var * Imm,
                Dam - Tm >> 0,
                (Dwm - Dam) + (kv - 2.0) * (PWm - Tm) >> s_var * Imm,
                (Dwm - Dam) - (PWm - Tm) >> 0,
            ]
        prob = cp.Problem(cp.Maximize(s_var), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
        assert prob.status == "optimal", f"status={prob.status} at H8xC7 k={kv}"
        sv = float(prob.value)
        return sv >= -1e-6, sv

    ok_h8c7_10, sv_h8c7_10 = npa2_h8_c7_allroot_wfree(10.0)
    ok_h8c7_106, sv_h8c7_106 = npa2_h8_c7_allroot_wfree(10.6)
    ok_h8c7_1095, sv_h8c7_1095 = npa2_h8_c7_allroot_wfree(10.95)
    assert ok_h8c7_10 and (not ok_h8c7_106) and (not ok_h8c7_1095)

    # d=2 scaling probes (C_5^2 -> 5.0, C_7^2 -> ~10.304) via exact B_2 + translation reduction
    ok_c5sq_lo, sv_c5sq_lo = npa2_cycle_sq_feasible(5, 4.99)
    ok_c5sq_hi, sv_c5sq_hi = npa2_cycle_sq_feasible(5, 5.02)
    assert ok_c5sq_lo and not ok_c5sq_hi

    ok_c7sq_lo, sv_c7sq_lo = npa2_cycle_sq_feasible(7, 10.28)
    ok_c7sq_hi, sv_c7sq_hi = npa2_cycle_sq_feasible(7, 10.35)
    assert ok_c7sq_lo and not ok_c7sq_hi

    return {
        "cohom_P6_le_H8bar": w_p6_le_h8bar,
        "cohom_H8bar_le_P6": w_h8bar_le_p6,
        "cohom_H8_le_C7": w_h8_le_c7,
        "vartheta_H8": round(vt_h8, 12),
        "vartheta_H8bar": round(vt_h8bar, 10),
        "vartheta_P6": round(vt_p6, 10),
        "alpha_H8": alpha_h8,
        "alpha_H8_sq": alpha_h8_sq,
        "alpha_H8_x_H8bar": alpha_h8_h8bar,
        "beta_inverse_cone_Wd330": {
            "y_min_cop": round(y_330, 8),
            "min_eig": round(float(eigs_w[0]), 8),
            "cut_X_lov_C7": round(cut_xlov, 8),
            "axiom_ii_rk1_P_fail": round(val_ax2, 8),
            "axiom_iii_W_sq_fail": round(best_ax3, 8),
        },
        "S_n_2_values": {
            "C5": round(sn2_c5, 8),
            "C7": round(best_sn2_c7, 8),
            "C7_bar": round(sn2_c7bar, 8),
        },
        "parrilo_theta1": {
            "C5": round(p1_c5, 6),
            "C7": round(p1_c7, 6),
            "C7_bar": round(p1_c7bar, 6),
            "P6": round(p1_p6, 6),
            "H8": round(p1_h8, 6),
        },
        "fitzgerald_horn_150_min_eig": {k: round(v, 8) for k, v in fh_min_eigs.items()},
        "npa2_scaling_probes_note": "finite-d scaling probes toward Theta_tr ONLY (not single-copy Vrana falsifiers)",
        "npa2_d1_exact": {
            "C5": 2.0, "C7": 3.0, "C7_bar": 2.0, "P6": 3.0, "H8": 3.0,
            "H8_k2.99_feas": ok_h8_lo, "H8_s_lo": round(sv_h8_lo, 6),
            "H8_k3.05_feas": ok_h8_hi, "H8_s_hi": round(sv_h8_hi, 6),
        },
        "npa2_d2_H8xC7_allroot_wfree": {
            "k10.0_feas": ok_h8c7_10, "s_10.0": round(sv_h8c7_10, 6),
            "k10.6_feas": ok_h8c7_106, "s_10.6": round(sv_h8c7_106, 6),
            "k10.95_feas": ok_h8c7_1095, "s_10.95": round(sv_h8c7_1095, 6),
        },
        "npa2_d2_C5sq": {"k4.99_feas": ok_c5sq_lo, "s_lo": round(sv_c5sq_lo, 6), "k5.02_feas": ok_c5sq_hi, "s_hi": round(sv_c5sq_hi, 6)},
        "npa2_d2_C7sq": {"k10.28_feas": ok_c7sq_lo, "s_lo": round(sv_c7sq_lo, 6), "k10.35_feas": ok_c7sq_hi, "s_hi": round(sv_c7sq_hi, 6)},
    }


def main() -> int:
    cal = run_selftest()
    assert cal["status"] == "PASS"
    b131_res = check_s4_b131_regime_iii()
    local_res = check_s4_local_checks_holonomy()
    s3_res = check_s3_h8_p6_and_candidates()
    out = {
        "status": "PASS",
        "calibration_selftest": cal,
        "s4_b131_regime_iii": b131_res,
        "s4_local_checks_holonomy": local_res,
        "s3_h8_p6_and_candidates": s3_res,
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
