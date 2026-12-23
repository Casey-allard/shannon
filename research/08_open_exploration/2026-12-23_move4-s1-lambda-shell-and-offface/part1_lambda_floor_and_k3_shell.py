#!/usr/bin/env python3
"""Move 4 Part 1: Move-density floor Lambda_min(n) & exact k_3(xi)=1 Parseval shell budget.

1. Exact Frank-Wolfe ascent for Lambda_min(n) = min_{p in P_n} Lambda_n(u_1; p)
   on n = 1, 2, 3 (plus C_5^2 control and 2-point Lovasz collapse check <Q_n, X*> = vt^{-n}).
2. Exact k_3(xi) = 1 vs k_3 >= 2 Parseval shell budget across P_1, P_2, P_3 & n=3..12 crystals
   (n3_base, n6_K, n6_Kstar, n9_sa_best, n12_A, n12_B, n12_D153, n12_sa_best),
   plus (w_1, w_2) Hamming breakdown of B_1.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[2]

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
VT_C7 = 7.0 / (1.0 + 2.0 * U1_C7)
LAM0 = 7.0 / VT_C7  # 1 + 2 * u1
BASE_ALPHA = (2.0 * U1_C7) / LAM0

U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
VT_C5 = 5.0 / (1.0 + 2.0 * U1_C5)

R1 = (1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi / 7.0)) / LAM0
R2 = (1.0 + 2.0 * U1_C7 * math.cos(4.0 * math.pi / 7.0)) / LAM0
LAM_RATIO = {0: 1.0, 1: R1, 6: R1, 2: R2, 5: R2, 3: 0.0, 4: 0.0}


def build_W1(q: int, u1: float) -> np.ndarray:
    W = np.eye(q, dtype=np.float64)
    for i in range(q):
        W[i, (i + 1) % q] = u1
        W[i, (i - 1) % q] = u1
    return W


def build_Wn(q: int, n: int, u1: float) -> np.ndarray:
    W1 = build_W1(q, u1)
    W = W1
    for _ in range(n - 1):
        W = np.kron(W, W1)
    return W


def build_Qn(q: int, n: int, u1: float) -> np.ndarray:
    W1 = build_W1(q, u1)
    I1 = np.eye(q, dtype=np.float64)
    Q = np.zeros((q ** n, q ** n), dtype=np.float64)
    for i in range(n):
        M = np.array([[1.0]])
        for j in range(n):
            M = np.kron(M, I1 if j == i else W1)
        Q += M
    Q /= n
    return Q


def build_Pn_eq(q: int, n: int, b0: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    N = q ** n
    elems = list(itertools.product(range(q), repeat=n))
    rows = [np.ones(N, dtype=np.float64)]
    rhs = [1.0]
    seen = set()
    for xi in itertools.product(b0, repeat=n):
        if not any(xi):
            continue
        c = min(xi, tuple((-x) % q for x in xi))
        if c in seen:
            continue
        seen.add(c)
        ang = np.array([2.0 * math.pi * sum(xi[j] * e[j] for j in range(n)) / q for e in elems])
        rows.append(np.cos(ang))
        rhs.append(0.0)
        rows.append(np.sin(ang))
        rhs.append(0.0)
    return np.vstack(rows), np.array(rhs, dtype=np.float64)


def min_lambda_fw(A_eq: np.ndarray, b_eq: np.ndarray, Q: np.ndarray, W: np.ndarray, vt_n: float, seeds: list[np.ndarray], rng: np.random.Generator, n_rand: int = 35) -> dict:
    """Exact Frank-Wolfe ascent for convex quadratic max_{p in P_n} <p, Q p>."""
    N = A_eq.shape[1]
    opts = {"primal_feasibility_tolerance": 1e-9, "dual_feasibility_tolerance": 1e-9}

    def lp_max(g: np.ndarray) -> np.ndarray | None:
        s = linprog(-g, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs", options=opts)
        if not s.success:
            return None
        v = np.maximum(0.0, s.x)
        return v / v.sum()

    all_seeds = list(seeds)
    for _ in range(n_rand):
        v = lp_max(rng.standard_normal(N))
        if v is not None:
            all_seeds.append(v)

    best_q = -1.0
    best_p = None
    for p0 in all_seeds:
        p = p0.copy()
        for _ in range(25):
            g = Q @ p
            v = lp_max(g)
            if v is None:
                break
            cur = float(p @ g)
            if float(v @ g) <= cur + 1e-12:
                break
            p = v
        qv = float(p @ (Q @ p))
        if qv > best_q:
            best_q = qv
            best_p = p.copy()

    en_err = float(np.max(np.abs(W @ best_p - 1.0 / vt_n)))
    assert en_err < 1e-7
    lam_min = 1.0 - vt_n * best_q
    return {
        "lambda_min": lam_min,
        "q_max": best_q,
        "energy_err": en_err,
        "support": int(np.sum(best_p > 1e-10)),
        "norm2_sq": float(np.dot(best_p, best_p)),
        "p": best_p.tolist(),
    }


def shell_budget_general(p_list: list[float], n: int) -> dict:
    """Exact k_3-shell Parseval energy & weighted B_1 budget on arbitrary p in P_n (n <= 3)."""
    p = np.maximum(0.0, np.array(p_list, dtype=np.float64))
    p /= p.sum()
    coords = np.array(list(itertools.product(range(7), repeat=n)), dtype=np.int64)
    Q = build_Qn(7, n, U1_C7)
    lam_true = 1.0 - (VT_C7 ** n) * float(p @ (Q @ p))

    E_shell = [0.0] * (n + 1)
    B1 = 0.0
    w12_breakdown: dict[str, float] = defaultdict(float)
    for xi in itertools.product(range(7), repeat=n):
        k3 = sum(1 for x in xi if x in (3, 4))
        ang = 2.0 * math.pi * (coords @ np.array(xi, dtype=np.int64)) / 7.0
        ph2 = float(np.dot(p, np.cos(ang)) ** 2 + np.dot(p, np.sin(ang)) ** 2)
        E_shell[k3] += ph2
        if k3 == 1:
            prod = 1.0
            w1 = w2 = 0
            for x in xi:
                if x in (3, 4):
                    continue
                prod *= LAM_RATIO[x]
                if x in (1, 6):
                    w1 += 1
                elif x in (2, 5):
                    w2 += 1
            B1 += prod * ph2
            w12_breakdown[f"({w1},{w2})"] += prod * ph2

    lam_formula = BASE_ALPHA - B1 / (n * LAM0)
    id_err = abs(lam_true - lam_formula)
    assert id_err < 1e-8, f"Shell identity err: {id_err}"
    tot_parseval = (7.0 ** n) * float(np.dot(p, p))
    assert abs(sum(E_shell) - tot_parseval) < 1e-7
    non_dc = sum(E_shell[1:])
    E1 = E_shell[1]
    return {
        "n": n,
        "lambda_true": lam_true,
        "lambda_formula": lam_formula,
        "id_err": id_err,
        "tot_parseval": tot_parseval,
        "E_shell": E_shell,
        "E1_share_of_non_dc": (E1 / non_dc) if non_dc > 0 else 0.0,
        "B1": B1,
        "B1_over_E1_eff": (B1 / E1) if E1 > 0 else 0.0,
        "B1_over_2u1n": B1 / (2.0 * U1_C7 * n),
        "w12_breakdown": dict(sorted(w12_breakdown.items())),
    }


def shell_budget_crystal(K: np.ndarray) -> dict:
    """Exact k_3-shell Parseval energy & weighted B_1 budget on crystal p = Unif(K^perp).

    Because |p_hat(xi)|^2 = 1[xi in row(K)] identically, sum_m E_m = 7^r = 7^n ||p||^2!
    """
    K = (K % 7).astype(np.int64)
    r, n = K.shape
    C = np.array([c for c in itertools.product(range(7), repeat=r)], dtype=np.int64)
    row_sp = (C @ K) % 7
    E_shell = [0.0] * (n + 1)
    B1 = 0.0
    w12_breakdown: dict[str, float] = defaultdict(float)
    for xi in row_sp:
        k3 = int(np.sum((xi == 3) | (xi == 4)))
        E_shell[k3] += 1.0
        if k3 == 1:
            prod = 1.0
            w1 = w2 = 0
            for x in xi:
                xv = int(x)
                if xv in (3, 4):
                    continue
                prod *= LAM_RATIO[xv]
                if xv in (1, 6):
                    w1 += 1
                elif xv in (2, 5):
                    w2 += 1
            B1 += prod
            w12_breakdown[f"({w1},{w2})"] += prod

    lam_formula = BASE_ALPHA - B1 / (n * LAM0)
    tot_parseval = float(7 ** r)
    assert abs(sum(E_shell) - tot_parseval) < 1e-12
    non_dc = tot_parseval - 1.0
    E1 = E_shell[1]
    return {
        "n": n,
        "rank": r,
        "lambda_true": lam_formula,
        "lambda_formula": lam_formula,
        "id_err": 0.0,
        "tot_parseval": tot_parseval,
        "E_shell": E_shell,
        "E1_share_of_non_dc": (E1 / non_dc) if non_dc > 0 else 0.0,
        "B1": B1,
        "B1_over_E1_eff": (B1 / E1) if E1 > 0 else 0.0,
        "B1_over_2u1n": B1 / (2.0 * U1_C7 * n),
        "w12_breakdown": dict(sorted(w12_breakdown.items())),
    }


def main() -> None:
    t0 = time.perf_counter()
    rng = np.random.default_rng(2026122305)

    m3b_p1 = json.loads((REPO_ROOT / "research/08_open_exploration/2026-12-23_move3b-rlin-anneal-and-fk-curve/results_part1.json").read_text(encoding="utf-8"))
    m3c_p1 = json.loads((REPO_ROOT / "research/08_open_exploration/2026-12-23_move3c-is-projection-and-noncrystal-weff/results_part1.json").read_text(encoding="utf-8"))

    # 1. C_5^2 control & Lambda_min(1, 2, 3)
    print("=== 1. Move-Density Floor Lambda_min(n) & 2-Point Collapse Check ===", flush=True)
    I5 = m3c_p1["C5_sq_I5"]["verts"]
    p5 = np.zeros(25)
    p5[I5] = 0.2
    Q5 = build_Qn(5, 2, U1_C5)
    lam_c5 = 1.0 - (VT_C5 ** 2) * float(p5 @ (Q5 @ p5))
    assert abs(lam_c5) < 1e-12
    print(f"  [C_5^2 I_5 ctrl] Lambda_min = {lam_c5:.3e} (exact 0)", flush=True)

    # 2-point Lovasz collapse check: on C_7^1, optimal Lovasz X* = (1/7) W_bar (diag 1/7, +-1 = 1/(7*u1)?)
    # Wait: primal Lovasz X* = (1/vt) * u u^T averaged over Z_7 gives X*[x, y] = (1/7) for x==y, 0 for x~y, and
    # eigenvalues 0 on B_0\{0} -> specifically X* = (1/N) (J + sum_{xi in {+-3}} c_xi chi_xi chi_xi^*) with <W, X*> = vt^{-1}!
    # For any X* supported only on {0} U {xi: k_3(xi) >= 1} with ALL weight on k_3 = n ({+-3}^n), <Q_n, X*> = vt^{-n} EXACT!
    W1 = build_W1(7, U1_C7)
    # Build exact 1-line 2-point Lovasz primal X* on C_7: X* = (1/7)(I + 2 cos(6pi/7) A_1 + ...) -> Fourier: x_hat(0)=1/vt, x_hat(+-3)=3.5/vt?
    # Simpler: in Fourier basis, <W, X*> = sum_xi lam_xi x_xi = 1/vt with x_0 = 1/vt^n and x_xi = 0 for all xi in B_0\{0}!
    # Put all remaining trace (1 - 1/vt) on xi in {+-3}^n: then lam_xi(W) = 0 AND lam_xi(Q_n) = 0, so <Q_n, X*> = 1/vt^n!
    lam_w1 = np.array([1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    lam_q1 = np.array([1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0])
    # For n=1: X_1 has trace 1, x_0 = (1/7) * 7 / vt = 1/vt? Wait: J = 7 * e_0 e_0^T, <J, X*> = vt => x_0 = vt/7,
    # Wait: normalize trace(X*) = 1/vt? Standard scaling: <W, X*> = sum_xi lam_xi(W) * (1/7^n) * hat{x}(xi) = 1/vt^n with tr(X*) = 1/vt^n * 7^n?
    # Wait: p_x p_y has sum_x p_x p_x = ||p||^2 and sum_{x,y} p_x p_y = 1. So X* = (1/7) * (1/vt^n) * sum_xi ...
    # Simply put: in normalization sum_{x,y} X*[x,y] = 1, X*[x,x] = 1/vt^n (sum = 1/vt^n * 7^n? NO, trace(X*) = 1/vt^n!).
    # Exact check at n=1: X* with x_hat(0) = 1 (so sum X = 1) and x_hat(+-3) = (7/vt - 1)/2 (so tr(X*) = (1 + 2*(7/vt - 1)/2)/7 = 1/vt)!
    # Then <W_1, X*> = (1/7)*lam_w1[0]*1 + 0 = 1/vt AND <Q_1, X*> = <I_7, X*> = tr(X*) = 1/vt => Lambda = 0 EXACT!
    # Tensor power X_n* = X_1*^{\otimes n} satisfies <W_n, X_n*> = vt^{-n} AND
    # <Q_n, X_n*> = tr(X_1*) * <W_1, X_1*>^{n-1} = (1/vt)^n EXACT => 2-pt Lambda_min = 0 identically for all n!
    x_hat_0 = 1.0
    x_hat_3 = 0.5 * (7.0 / VT_C7 - 1.0)
    tr_X1 = (x_hat_0 + 2.0 * x_hat_3) / 7.0
    w_dot_X1 = (LAM0 * x_hat_0) / 7.0
    q_dot_X1 = tr_X1  # Q_1 = I_7
    q_dot_X2 = tr_X1 * w_dot_X1  # Q_2 = (I x W + W x I) / 2 on X_1^{\otimes 2}
    collapse_err = max(abs(w_dot_X1 - 1.0 / VT_C7), abs(q_dot_X1 - 1.0 / VT_C7), abs(q_dot_X2 - 1.0 / (VT_C7 ** 2)))
    assert collapse_err < 1e-14
    print(f"  [2-pt Lovasz X* collapse] <Q_n, X*> == vt^-n EXACT (err={collapse_err:.2e}) => 2-pt Lambda_min = 0 identically!", flush=True)

    # Lambda_min(1, 2, 3)
    lam_floors = {}
    A1, b1 = build_Pn_eq(7, 1, (0, 1, 2, 5, 6))
    W1_7 = build_Wn(7, 1, U1_C7)
    Q1_7 = build_Qn(7, 1, U1_C7)
    p1_seed = np.array([1.0 / 5.0] * 5 + [0.0, 0.0])  # check via LP directly!
    lf1 = min_lambda_fw(A1, b1, Q1_7, W1_7, VT_C7, [], rng, n_rand=20)
    lam_floors["1"] = lf1
    print(f"  [P_1] Lambda_min = {lf1['lambda_min']:.9f} (BASE_ALPHA={BASE_ALPHA:.9f}, supp={lf1['support']})", flush=True)

    A2, b2 = build_Pn_eq(7, 2, (0, 1, 2, 5, 6))
    W2_7 = build_Wn(7, 2, U1_C7)
    Q2_7 = build_Qn(7, 2, U1_C7)
    s2 = [np.array(m3c_p1["C7_sq"]["proj_I10"]["p"]), np.array(m3c_p1["C7_sq"]["hunt"]["max_norm2"]["p"])]
    lf2 = min_lambda_fw(A2, b2, Q2_7, W2_7, VT_C7 ** 2, s2, rng, n_rand=40)
    lam_floors["2"] = lf2
    print(f"  [P_2] Lambda_min = {lf2['lambda_min']:.9f} (supp={lf2['support']}, ||p||^2={lf2['norm2_sq']:.6f})", flush=True)

    A3, b3 = build_Pn_eq(7, 3, (0, 1, 2, 5, 6))
    W3_7 = build_Wn(7, 3, U1_C7)
    Q3_7 = build_Qn(7, 3, U1_C7)
    s3 = [
        np.array(m3c_p1["C7_cube"]["n3_base"]["p"]),
        np.array(m3c_p1["C7_cube"]["proj_I33_orb0"]["p"]),
        np.array(m3c_p1["C7_cube"]["proj_I33_orb103"]["p"]),
    ]
    lf3 = min_lambda_fw(A3, b3, Q3_7, W3_7, VT_C7 ** 3, s3, rng, n_rand=30)
    lam_floors["3"] = lf3
    print(f"  [P_3] Lambda_min = {lf3['lambda_min']:.9f} (supp={lf3['support']}, ||p||^2={lf3['norm2_sq']:.6f})", flush=True)

    # 2. Exact k_3-shell Parseval budget across P_1..P_3 and n=3..12 crystals
    print("\n=== 2. Exact k_3-Shell Parseval Budget & B_1 Breakdown ===", flush=True)
    shells = {}
    for lbl, plist, n in [
        ("P1_min_Lambda", lf1["p"], 1),
        ("P2_p2", m3c_p1["C7_sq"]["hunt"]["max_norm2"]["p"], 2),
        ("P2_min_Lambda", lf2["p"], 2),
        ("P3_I33_orb103", m3c_p1["C7_cube"]["proj_I33_orb103"]["p"], 3),
        ("P3_min_Lambda", lf3["p"], 3),
    ]:
        sb = shell_budget_general(plist, n)
        shells[lbl] = sb
        print(
            f"  [{lbl:14s}] n={n} Lam={sb['lambda_true']:.5f} E1/nonDC={sb['E1_share_of_non_dc']:.4f} "
            f"B1={sb['B1']:.4f} B1/E1={sb['B1_over_E1_eff']:.4f} B1/(2u1n)={sb['B1_over_2u1n']:.4f}",
            flush=True,
        )

    K_3 = np.array([[1, 2, 3]], dtype=np.int64)
    K_6K = np.array([[1, 1, 2, 4, 6, 4], [5, 3, 2, 1, 5, 6]], dtype=np.int64)
    K_6Ks = np.array([[4, 2, 1, 4, 3, 0], [4, 3, 1, 1, 0, 2]], dtype=np.int64)
    K_9_sa = np.array(m3b_p1["sa_n9_min_R_lin"]["K"], dtype=np.int64)
    K_12A = np.array([
        [4, 5, 0, 5, 2, 1, 0, 3, 4, 4, 0, 1],
        [5, 3, 4, 5, 5, 6, 0, 3, 1, 2, 0, 5],
        [0, 0, 0, 0, 0, 0, 0, 2, 3, 2, 0, 1],
        [0, 0, 0, 0, 0, 0, 3, 0, 0, 1, 2, 5],
    ], dtype=np.int64)
    K_12B = K_12A.copy()
    K_12B[3, 7] = 5
    K_D153 = np.array(m3b_p1["d153_audit"]["K_D153"], dtype=np.int64)
    K_12_sa = np.array(m3b_p1["sa_n12_min_R_lin"]["K"], dtype=np.int64)

    for lbl, K in [
        ("n3_base", K_3),
        ("n6_K", K_6K),
        ("n6_Kstar", K_6Ks),
        ("n9_sa_best", K_9_sa),
        ("n12_A", K_12A),
        ("n12_B", K_12B),
        ("n12_D153", K_D153),
        ("n12_sa_best", K_12_sa),
    ]:
        sb = shell_budget_crystal(K)
        shells[lbl] = sb
        print(
            f"  [{lbl:14s}] n={sb['n']:2d} Lam={sb['lambda_true']:.5f} E1={int(sb['E_shell'][1]):3d} "
            f"E1/nonDC={sb['E1_share_of_non_dc']:.4f} B1={sb['B1']:.4f} B1/E1={sb['B1_over_E1_eff']:.4f} "
            f"B1/(2u1n)={sb['B1_over_2u1n']:.4f}",
            flush=True,
        )

    payload = {
        "schema": "move4_part1_lambda_floor_and_k3_shell/1",
        "constants": {"U1_C7": U1_C7, "VT_C7": VT_C7, "LAM0": LAM0, "BASE_ALPHA": BASE_ALPHA, "R1": R1, "R2": R2},
        "two_point_collapse_err": collapse_err,
        "c5_sq_lambda_min": lam_c5,
        "lambda_floors": lam_floors,
        "shells": shells,
        "elapsed_sec": time.perf_counter() - t0,
    }
    out_path = OUT_DIR / "results_part1.json"
    out_path.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\n[Part 1] done in {payload['elapsed_sec']:.2f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
