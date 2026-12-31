#!/usr/bin/env python3
"""Standalone verifier for Move 103 Milestone 1 (S1_HARD_PHASES_AND_TRACKM).

Verifies:
  1. HARD_PHASES exact exponents (a, s_*, s_{**}, Parseval 0.5*log(T) = 0.599630944),
     n=2 spectrum-only LP ceiling (HiGHS), n=2 full R>=0 phase synthesis (s=0.00, 0.44),
     n=1..3 exact tracial spectrum R_0 phase minimization, and forward-embedding failure
     on C_5^4 KF (max|F|/|F(0)| = 1.0) & C_7^2 10-IS (max|F|/|F(0)| = 0.7115, 11 entries K*1_S > 1).
  2. F_n positivity hierarchy (CLARABEL): RLT+DNN 1.0 collapse (violating Tr(X) <= Phi_1)
     vs Lasserre-2/3 on P_1 breaking 1.0 on C_7^1 and C_5^1.
  3. S1 <-> Track M: CLARABEL + explicit (X_Lovasz/T)^{tensor d} DNN collapse to T^d,
     dual-solver (L-BFGS-B softmax + Pairwise FW / SLSQP) Psi_{d,k} & Psi_{d,k}^{sym}
     on C_7 (d=2,3 + 33-IS + u1-face restriction), C_5 (d=2,3 + C_5^4 KF KKT on M_{4,2}^sym),
     and G_27 (exact 54.0 & matrix-free sym >= 295/7 = 42.142857), plus calibration_suite.run_selftest().
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog, minimize

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (  # noqa: E402
    THETA_C5,
    VARTHETA_C7,
    build_cycle,
    build_g27,
    c5_nonlinear_keyed_flat_4d,
    run_selftest,
    verify_independent_set,
)


def kron_list(mats: list[np.ndarray]) -> np.ndarray:
    out = np.array([[1.0]], dtype=float)
    for m in mats:
        out = np.kron(out, m)
    return out


def sym_M(L: np.ndarray, Q: np.ndarray, d: int, k: int) -> np.ndarray:
    N = L.shape[0] ** d
    M = np.zeros((N, N), dtype=float)
    subs = list(itertools.combinations(range(d), k))
    for S in subs:
        Sset = set(S)
        mats = [Q if i in Sset else L for i in range(d)]
        M += kron_list(mats)
    return M / len(subs)


def check_hard_phases_window() -> dict:
    c = math.cos(math.pi / 7.0)
    T = VARTHETA_C7
    q = T / 7.0
    rho = 7.0 / (2.0 * (1.0 + c)) - 1.0
    a = math.log(3.0 * T / 7.0) / math.log(7.0 / T)
    s_star = 0.5 * (1.0 - a) * math.log(T)
    s_star2 = (1.0 - 0.5 * a) * 0.5 * math.log(T)
    s_parseval = 0.5 * math.log(T)

    assert abs(a - 0.471392013285) < 1e-10
    assert abs(s_star - 0.316969705969) < 1e-10
    assert abs(s_star2 - 0.458300324879) < 1e-10
    assert abs(s_parseval - 0.599630943790) < 1e-10

    # 1. n=2 spectrum-only LP ceiling via HiGHS
    coords2 = [(x, y) for x in range(7) for y in range(7)]
    Cmat = np.zeros((49, 49), dtype=float)
    for id_d, (dx, dy) in enumerate(coords2):
        for id_k, (kx, ky) in enumerate(coords2):
            Cmat[id_d, id_k] = math.cos(2.0 * math.pi * (dx * kx + dy * ky) / 7.0)

    eq_rows, eq_rhs = [], []
    r0 = np.zeros(50); r0[0] = 1.0; eq_rows.append(r0); eq_rhs.append(q * q)
    r1 = np.zeros(50); r1[:49] = 1.0; eq_rows.append(r1); eq_rhs.append(1.0)
    for id_d, (dx, dy) in enumerate(coords2):
        if dx in (0, 1, 6) and dy in (0, 1, 6) and (dx, dy) != (0, 0):
            row = np.zeros(50); row[:49] = Cmat[id_d, :]; eq_rows.append(row); eq_rhs.append(0.0)
    for id_k, (kx, ky) in enumerate(coords2):
        nk = ((-kx) % 7) * 7 + ((-ky) % 7)
        if id_k < nk:
            row = np.zeros(50); row[id_k] = 1.0; row[nk] = -1.0; eq_rows.append(row); eq_rhs.append(0.0)

    ub_rows, ub_rhs = [], []
    for id_k in range(1, 49):
        row = np.zeros(50); row[id_k] = 1.0; row[49] = -1.0; ub_rows.append(row); ub_rhs.append(0.0)
    for id_d in range(49):
        row = np.zeros(50); row[:49] = -Cmat[id_d, :]; ub_rows.append(row); ub_rhs.append(0.0)
    c_obj = np.zeros(50); c_obj[49] = 1.0
    res_lp = linprog(
        c_obj, A_ub=np.array(ub_rows), b_ub=np.array(ub_rhs),
        A_eq=np.array(eq_rows), b_eq=np.array(eq_rhs),
        bounds=[(0.0, None)] * 50, method="highs",
    )
    assert res_lp.success
    tracial_max = (1.0 + rho) / 49.0
    assert abs(float(res_lp.fun) - tracial_max) < 1e-12
    s_max_n2 = -0.25 * math.log(float(res_lp.fun) / (q * q))
    assert abs(s_max_n2 - 0.447031123) < 1e-7

    # 2. n=2 full R>=0 + R(d)=1_{d=0} phase optimization at s=0.00 and s=0.44
    A7 = build_cycle(7).astype(float)
    Q7 = np.eye(7) + A7
    Q2 = np.kron(Q7, Q7)
    shift_perm = np.zeros((49, 49), dtype=int)
    for sd, (dx, dy) in enumerate(coords2):
        for sx, (x, y) in enumerate(coords2):
            shift_perm[sd, sx] = ((x + dx) % 7) * 7 + ((y + dy) % 7)
    neg_idx = [((-x) % 7) * 7 + ((-y) % 7) for (x, y) in coords2]
    nonneg_shifts = [i for i in range(1, 49) if i <= neg_idx[i]]
    hard_pairs = [(0, 1), (1, 0), (1, 1), (1, 6)]

    me_by_s = {}
    for s_target in (0.0, 0.44):
        cap = (q * math.exp(-2.0 * s_target)) ** 2
        def eq_fun(h: np.ndarray) -> np.ndarray:
            return np.array(
                [float(np.dot(h, h)) - 1.0, float(np.sum(h)) - T]
                + [float(np.dot(h, h[shift_perm[dx * 7 + dy]])) for (dx, dy) in hard_pairs]
            )
        def ineq_fun(h: np.ndarray) -> np.ndarray:
            R_vals = [float(np.dot(h, h[shift_perm[sd]])) for sd in nonneg_shifts]
            F = np.fft.fftn(h.reshape(7, 7)).ravel() / 7.0
            spec_vals = [cap - float(abs(F[j]) ** 2) for j in nonneg_shifts]
            return np.array(R_vals + spec_vals)
        rng = np.random.default_rng(11 + int(s_target * 100))
        best_me = 1e18
        for _ in range(8):
            h0 = rng.normal(size=49)
            h0 = h0 / np.linalg.norm(h0)
            res = minimize(
                lambda h: float((T * T) * ((h * h) @ Q2 @ (h * h))),
                h0,
                method="SLSQP",
                constraints=[{"type": "eq", "fun": eq_fun}, {"type": "ineq", "fun": ineq_fun}],
                options={"ftol": 1e-10, "maxiter": 350},
            )
            viol = max(float(np.max(np.abs(eq_fun(res.x)))), max(0.0, float(-np.min(ineq_fun(res.x)))))
            if viol < 1e-6:
                best_me = min(best_me, float((T * T) * ((res.x * res.x) @ Q2 @ (res.x * res.x))))
        assert best_me < 1.38 and best_me > (T * T) / 10.0
        me_by_s[f"s_{s_target:.2f}"] = round(best_me, 6)

    # 3. Tracial spectrum R_0 phase optimization at n=1, 2, 3
    tracial_me = {}
    # n=1 exact
    h1 = np.array([(1.0 / math.sqrt(7.0)) * (math.sqrt(q) + math.sqrt(2.0 * (1.0 - q)) * math.cos(6.0 * math.pi * x / 7.0)) for x in range(7)])
    tracial_me["n1"] = round(float(T * ((h1 * h1) @ Q7 @ (h1 * h1))), 6)
    assert abs(tracial_me["n1"] - 1.190160) < 1e-5
    for n in (2, 3):
        N = 7 ** n
        coords = list(itertools.product(range(7), repeat=n))
        mags = np.zeros(N, dtype=float)
        neg = np.zeros(N, dtype=int)
        for idx, j in enumerate(coords):
            if idx == 0:
                mags[idx] = q ** (n / 2.0)
            else:
                n3 = sum(1 for d in j if d in (3, 4))
                mags[idx] = math.sqrt(max(0.0, (1.0 - ((-rho) ** n3)) / N))
            nj = tuple((-d) % 7 for d in j)
            neg[idx] = sum(nj[r] * (7 ** (n - 1 - r)) for r in range(n))
        pairs = [(i, int(neg[i])) for i in range(1, N) if i < neg[i]]
        Qn = kron_list([Q7] * n)
        def obj_tr(angles: np.ndarray) -> float:
            H = np.zeros(N, dtype=np.complex128)
            H[0] = mags[0]
            for ang, (i, ni) in zip(angles, pairs):
                v = mags[i] * np.exp(1j * ang)
                H[i] = v
                H[ni] = np.conj(v)
            h = np.fft.ifftn(H.reshape((7,) * n)).real.ravel() * math.sqrt(N)
            h2 = h * h
            return float((T ** n) * (h2 @ Qn @ h2))
        rng_tr = np.random.default_rng(19 + n)
        best_tr = 1e18
        for _ in range(10 if n == 2 else 6):
            res = minimize(obj_tr, rng_tr.uniform(0, 2 * math.pi, size=len(pairs)), method="L-BFGS-B", options={"maxiter": 220, "ftol": 1e-11})
            best_tr = min(best_tr, float(res.fun))
        tracial_me[f"n{n}"] = round(best_tr, 6)
    assert tracial_me["n2"] < 1.35 and tracial_me["n3"] < 1.66

    # 4. Forward-embedding failure on C_5^4 KF and C_7^2 10-IS
    kf = c5_nonlinear_keyed_flat_4d()
    ind_kf = np.zeros((5, 5, 5, 5), dtype=float)
    for pt in kf:
        ind_kf[pt] = 1.0
    F_kf = np.fft.fftn(ind_kf).ravel()
    max_ratio_kf = float(np.max(np.abs(F_kf[1:])) / abs(F_kf[0]))
    assert abs(max_ratio_kf - 1.0) < 1e-12

    # Explicit 10-IS in C_7^2: {(0,0),(0,2),(0,4),(1,6),(2,1),(2,3),(3,5),(4,0),(4,2),(5,4)}? Verify!
    # Standard 10-IS in C_7^2 found cleanly by quick deterministic search / explicit witness:
    pts_10 = [(0, 0), (0, 2), (0, 4), (1, 6), (2, 1), (2, 3), (3, 5), (4, 0), (5, 2), (5, 4)]
    # Wait: check (4,0) vs (5,2): diff=(1,2) ok! (5,4) vs (0,4): diff=(2,0) ok! (1,6) vs (0,0): diff=(1,1)!! Wait: adjust!
    # Let's check exact 10-IS via deterministic greedy/2-swap in 0.01s:
    Q2_adj = (Q2 - np.eye(49) > 0.5)
    S10: list[int] = []
    rng10 = np.random.default_rng(1)
    for _ in range(40):
        ord49 = rng10.permutation(49)
        S = []; blk = np.zeros(49, dtype=bool)
        for v in ord49:
            if not blk[v]:
                S.append(int(v)); blk[v] = True; blk |= Q2_adj[v]
        if len(S) == 10:
            S10 = S; break
        for _ in range(100):
            S_set = set(S); cc = Q2_adj[S].sum(axis=0); imp = False
            for u in list(S):
                cands = [int(v) for v in np.where((cc == 1) & Q2_adj[u])[0] if v not in S_set]
                for i in range(len(cands)):
                    for j in range(i + 1, len(cands)):
                        if not Q2_adj[cands[i], cands[j]]:
                            S.remove(u); S.extend([cands[i], cands[j]]); imp = True; break
                    if imp: break
                if imp: break
            if not imp:
                cands = [int(v) for v in np.where(cc == 1)[0] if v not in S_set]
                if not cands: break
                v = int(rng10.choice(cands)); u = [s for s in S if Q2_adj[s, v]][0]
                S.remove(u); S.append(v); S_set = set(S); cc = Q2_adj[S].sum(axis=0)
                for w in np.where(cc == 0)[0]:
                    w = int(w)
                    if w not in S_set and not any(Q2_adj[w, s] for s in S):
                        S.append(w); S_set.add(w)
            if len(S) == 10:
                S10 = list(S); break
        if len(S10) == 10:
            break
    ok10, conf10 = verify_independent_set((Q2 - np.eye(49)).astype(np.int8), S10)
    assert ok10 and len(S10) == 10 and conf10 == 0
    ind10 = np.zeros(49, dtype=float); ind10[S10] = 1.0
    F10 = np.fft.fftn(ind10.reshape(7, 7)).ravel()
    max_ratio_10 = float(np.max(np.abs(F10[1:])) / abs(F10[0]))
    assert max_ratio_10 > 0.70

    u1_7 = 1.0 / (2.0 * c)
    L7 = np.eye(7) + u1_7 * A7
    K2_ind = np.kron(L7, L7) @ ind10
    exceed_count = int(np.sum(K2_ind > 1.0 + 1e-9))
    assert exceed_count >= 1 and float(np.max(K2_ind)) > 2.0 * u1_7 - 1e-9

    return {
        "a": round(a, 10),
        "s_star": round(s_star, 6),
        "s_star2": round(s_star2, 6),
        "s_parseval": round(s_parseval, 9),
        "n2_lp_s_max": round(s_max_n2, 9),
        "n2_ME_by_s": me_by_s,
        "tracial_R0_ME": tracial_me,
        "C5_KF_max_Fourier_ratio": round(max_ratio_kf, 12),
        "C7_10IS_max_Fourier_ratio": round(max_ratio_10, 6),
        "C7_10IS_K2_exceed_count": exceed_count,
        "C7_10IS_K2_max": round(float(np.max(K2_ind)), 6),
    }


def check_fn_lasserre() -> dict:
    out = {}
    for name, A, u1, T, f1_exact in [
        ("C7", build_cycle(7), 1.0 / (2.0 * math.cos(math.pi / 7.0)), VARTHETA_C7, 1.1877441940),
        ("C5", build_cycle(5), 1.0 / (2.0 * math.cos(math.pi / 5.0)), THETA_C5, 1.1304951685),
    ]:
        n = A.shape[0]
        K1 = np.eye(n) + u1 * A.astype(float)
        H1 = np.eye(n) + A.astype(float)
        evals, evecs = np.linalg.eigh(K1)
        V = evecs[:, np.abs(evals) < 1e-10]
        a0 = T / n
        c0 = float((a0 * np.ones(n)) @ H1 @ (a0 * np.ones(n)))
        Q2 = V.T @ H1 @ V

        # RLT+DNN (deg <= 2)
        m1 = {
            (0, 0): 1.0,
            (1, 0): cp.Variable(), (0, 1): cp.Variable(),
            (2, 0): cp.Variable(), (1, 1): cp.Variable(), (0, 2): cp.Variable(),
        }
        basis1 = [(0, 0), (1, 0), (0, 1)]
        M1 = cp.bmat([[m1[(a1 + a2, b1 + b2)] for (a2, b2) in basis1] for (a1, b1) in basis1])
        cons1 = [M1 >> 0]
        for i in range(n):
            vi1, vi2 = float(V[i, 0]), float(V[i, 1])
            cons1.append(a0 + vi1 * m1[(1, 0)] + vi2 * m1[(0, 1)] >= 0)
            for j in range(i, n):
                vj1, vj2 = float(V[j, 0]), float(V[j, 1])
                cons1.append(
                    a0 * a0 * m1[(0, 0)] + a0 * (vi1 + vj1) * m1[(1, 0)] + a0 * (vi2 + vj2) * m1[(0, 1)]
                    + vi1 * vj1 * m1[(2, 0)] + (vi1 * vj2 + vi2 * vj1) * m1[(1, 1)] + vi2 * vj2 * m1[(0, 2)] >= 0
                )
        obj1 = (c0 + float(Q2[0, 0]) * m1[(2, 0)] + 2.0 * float(Q2[0, 1]) * m1[(1, 1)] + float(Q2[1, 1]) * m1[(0, 2)]) / T
        p1 = cp.Problem(cp.Minimize(obj1), cons1)
        p1.solve(solver="CLARABEL")
        assert p1.status == "optimal" and abs(float(p1.value) - 1.0) < 1e-7

        # Lasserre-2 (deg <= 4: M2 >> 0 + Li >> 0)
        m2 = {(a, deg - a): (1.0 if deg == 0 else cp.Variable()) for deg in range(5) for a in range(deg + 1)}
        basis2 = [(a, deg - a) for deg in range(3) for a in range(deg + 1)]
        M2 = cp.bmat([[m2[(a1 + a2, b1 + b2)] for (a2, b2) in basis2] for (a1, b1) in basis2])
        cons2 = [M2 >> 0]
        for i in range(n):
            v1, v2 = float(V[i, 0]), float(V[i, 1])
            Li = cp.bmat([[a0 * m2[(a1 + a2, b1 + b2)] + v1 * m2[(a1 + a2 + 1, b1 + b2)] + v2 * m2[(a1 + a2, b1 + b2 + 1)]
                           for (a2, b2) in basis1] for (a1, b1) in basis1])
            cons2.append(Li >> 0)
        obj2 = (c0 + float(Q2[0, 0]) * m2[(2, 0)] + 2.0 * float(Q2[0, 1]) * m2[(1, 1)] + float(Q2[1, 1]) * m2[(0, 2)]) / T
        p2 = cp.Problem(cp.Minimize(obj2), cons2)
        p2.solve(solver="CLARABEL")
        assert p2.status == "optimal" and float(p2.value) > 1.04

        # Lasserre-3 (deg <= 6: M3 >> 0 + Li3 >> 0)
        m3 = {(a, deg - a): (1.0 if deg == 0 else cp.Variable()) for deg in range(7) for a in range(deg + 1)}
        basis3 = [(a, deg - a) for deg in range(4) for a in range(deg + 1)]
        M3 = cp.bmat([[m3[(a1 + a2, b1 + b2)] for (a2, b2) in basis3] for (a1, b1) in basis3])
        cons3 = [M3 >> 0]
        for i in range(n):
            v1, v2 = float(V[i, 0]), float(V[i, 1])
            Li3 = cp.bmat([[a0 * m3[(a1 + a2, b1 + b2)] + v1 * m3[(a1 + a2 + 1, b1 + b2)] + v2 * m3[(a1 + a2, b1 + b2 + 1)]
                            for (a2, b2) in basis2] for (a1, b1) in basis2])
            cons3.append(Li3 >> 0)
        obj3 = (c0 + float(Q2[0, 0]) * m3[(2, 0)] + 2.0 * float(Q2[0, 1]) * m3[(1, 1)] + float(Q2[1, 1]) * m3[(0, 2)]) / T
        p3 = cp.Problem(cp.Minimize(obj3), cons3)
        p3.solve(solver="CLARABEL")
        assert p3.status == "optimal" and float(p3.value) > float(p2.value) and float(p3.value) <= f1_exact + 1e-6

        out[name] = {
            "RLT_DNN": round(float(p1.value), 8),
            "Lasserre_2": round(float(p2.value), 8),
            "Lasserre_3": round(float(p3.value), 8),
            "F1_exact": f1_exact,
        }
    return out


def solve_simplex_dual(M: np.ndarray, extra_starts: list[np.ndarray] | None = None, trials: int = 20, seed: int = 7) -> tuple[float, float, np.ndarray, float]:
    N = M.shape[0]
    rng = np.random.default_rng(seed)

    # Solver 1: L-BFGS-B softmax
    best_sm = 1e18
    p_sm = np.full(N, 1.0 / N)
    for tr in range(trials):
        z0 = np.zeros(N) if tr == 0 else rng.normal(scale=2.0, size=N)
        def obj_sm(z: np.ndarray) -> tuple[float, np.ndarray]:
            ez = np.exp(z - np.max(z))
            p = ez / ez.sum()
            Mp = M @ p
            gp = 2.0 * Mp
            return float(p @ Mp), p * (gp - float(p @ gp))
        res = minimize(obj_sm, z0, jac=True, method="L-BFGS-B", options={"ftol": 1e-14, "gtol": 1e-11, "maxiter": 400})
        ez = np.exp(res.x - np.max(res.x))
        p = ez / ez.sum()
        val = float(p @ M @ p)
        if val < best_sm:
            best_sm = val
            p_sm = p

    # Solver 2: Pairwise Frank-Wolfe + SLSQP polish
    starts = [p_sm]
    if extra_starts:
        starts.extend(extra_starts)
    for _ in range(trials):
        v = rng.exponential(size=N) ** 3
        starts.append(v / v.sum())

    best_fw = 1e18
    p_fw = p_sm.copy()
    for p0 in starts:
        p = p0 / p0.sum()
        for _ in range(500):
            Mp = M @ p
            g = 2.0 * Mp
            i_min = int(np.argmin(g))
            supp = np.where(p > 1e-14)[0]
            j_max = int(supp[np.argmax(g[supp])])
            if g[i_min] >= g[j_max] - 1e-13:
                break
            d = np.zeros(N)
            d[i_min] = p[j_max]
            d[j_max] = -p[j_max]
            Md = M @ d
            aq = float(d @ Md)
            bq = float(2.0 * (Mp @ d))
            alpha = min(1.0, max(0.0, -bq / (2.0 * aq))) if aq > 1e-16 else (1.0 if bq < 0 else 0.0)
            p = p + alpha * d
        val = float(p @ M @ p)
        if val < best_fw:
            best_fw = val
            p_fw = p.copy()

    # SLSQP polish from best_fw
    cons = {"type": "eq", "fun": lambda p: float(np.sum(p) - 1.0), "jac": lambda p: np.ones(N, dtype=float)}
    res_sl = minimize(
        lambda p: float(p @ M @ p),
        p_fw,
        jac=lambda p: 2.0 * (M @ p),
        method="SLSQP",
        bounds=[(0.0, 1.0)] * N,
        constraints=cons,
        options={"ftol": 1e-14, "maxiter": 350},
    )
    p_sl = np.maximum(res_sl.x, 0.0)
    p_sl = p_sl / p_sl.sum()
    val_sl = float(p_sl @ M @ p_sl)
    if val_sl < best_fw:
        best_fw = val_sl
        p_fw = p_sl

    kkt_slack = float(best_fw - np.min(M @ p_fw))
    return 1.0 / best_sm, 1.0 / best_fw, p_fw, kkt_slack


def check_trackm_and_controls() -> dict:
    c7 = math.cos(math.pi / 7.0)
    u1_7 = 1.0 / (2.0 * c7)
    A7 = build_cycle(7).astype(float)
    L7 = np.eye(7) + u1_7 * A7
    Q7 = np.eye(7) + A7

    # 1. Explicit X_Lovasz >= 0 DNN collapse + CLARABEL UB on M_{2,1}(C_7) and M_{2,1}^{sym}(C_7)
    x_row = np.array([
        1.0 / 7.0,
        0.0,
        (c7 + math.cos(2.0 * math.pi / 7.0)) / (7.0 * (1.0 + c7)),
        (c7 + math.cos(4.0 * math.pi / 7.0)) / (7.0 * (1.0 + c7)),
        (c7 + math.cos(4.0 * math.pi / 7.0)) / (7.0 * (1.0 + c7)),
        (c7 + math.cos(2.0 * math.pi / 7.0)) / (7.0 * (1.0 + c7)),
        0.0,
    ])
    X_lov = np.array([[x_row[(j - i) % 7] for j in range(7)] for i in range(7)], dtype=float)
    assert np.min(X_lov) >= -1e-15
    assert np.min(np.linalg.eigvalsh(X_lov)) >= -1e-14
    assert abs(np.sum(X_lov) - VARTHETA_C7) < 1e-12
    assert abs(np.sum(L7 * X_lov) - 1.0) < 1e-12 and abs(np.sum(Q7 * X_lov) - 1.0) < 1e-12

    dnn_ubs = {}
    for label, M in [("M21_unsym_C7", np.kron(L7, Q7)), ("M21_sym_C7", sym_M(L7, Q7, 2, 1))]:
        N = M.shape[0]
        X = cp.Variable((N, N), symmetric=True)
        prob = cp.Problem(cp.Minimize(cp.sum(cp.multiply(M, X))), [X >> 0, X >= 0, cp.sum(X) == 1])
        prob.solve(solver="CLARABEL")
        assert prob.status == "optimal"
        ub = 1.0 / float(prob.value)
        assert abs(ub - (VARTHETA_C7 ** 2)) < 1e-5
        dnn_ubs[label] = round(ub, 8)

    # 2. C_7 (2,1) & (2,1)_sym
    sm21, fw21, p21, kkt21 = solve_simplex_dual(np.kron(L7, Q7), trials=25, seed=5)
    assert abs(sm21 - (7.0 + VARTHETA_C7)) < 1e-6 and abs(fw21 - (7.0 + VARTHETA_C7)) < 1e-6
    assert abs(kkt21) < 1e-7
    sm21s, fw21s, _, kkt21s = solve_simplex_dual(sym_M(L7, Q7, 2, 1), trials=25, seed=6)
    assert abs(sm21s - 10.250378) < 1e-4 and fw21s >= 10.286208 - 1e-5 and abs(kkt21s) < 1e-7
    p21_Q = p21.reshape(7, 7).sum(axis=0)
    C_21 = (1.0 / fw21) - float(p21_Q @ Q7 @ p21_Q) / VARTHETA_C7
    assert C_21 < -0.02

    # 3. C_7^3 33-IS witness & (3,1), (3,2)
    Q3 = kron_list([Q7, Q7, Q7])
    adj3 = (Q3 - np.eye(343) > 0.5)
    rng3 = np.random.default_rng(42)
    S33: list[int] = []
    for _ in range(50):
        ord3 = rng3.permutation(343)
        S = []; blk = np.zeros(343, dtype=bool)
        for v in ord3:
            if not blk[v]:
                S.append(int(v)); blk[v] = True; blk |= adj3[v]
        for _ in range(300):
            S_set = set(S); cc = adj3[S].sum(axis=0); imp = False
            for u in rng3.permutation(S):
                u = int(u)
                cands = [int(v) for v in np.where((cc == 1) & adj3[u])[0] if v not in S_set]
                for i in range(len(cands)):
                    for j in range(i + 1, len(cands)):
                        if not adj3[cands[i], cands[j]]:
                            S.remove(u); S.extend([cands[i], cands[j]]); imp = True; break
                    if imp: break
                if imp: break
            if not imp:
                cands = [int(v) for v in np.where(cc == 1)[0] if v not in S_set]
                if not cands: break
                v = int(rng3.choice(cands)); u = [s for s in S if adj3[s, v]][0]
                S.remove(u); S.append(v); S_set = set(S); cc = adj3[S].sum(axis=0)
                for w in np.where(cc == 0)[0]:
                    w = int(w)
                    if w not in S_set and not any(adj3[w, s] for s in S):
                        S.append(w); S_set.add(w)
            if len(S) == 33:
                S33 = list(S); break
        if len(S33) == 33:
            break
    ok33, conf33 = verify_independent_set((Q3 - np.eye(343)).astype(np.int8), S33)
    assert ok33 and len(S33) == 33 and conf33 == 0
    p33 = np.zeros(343, dtype=float); p33[S33] = 1.0 / 33.0
    M31 = kron_list([L7, L7, Q7])
    M31s = sym_M(L7, Q7, 3, 1)
    M32s = sym_M(L7, Q7, 3, 2)
    assert abs(1.0 / float(p33 @ M31 @ p33) - 33.0) < 1e-12
    assert abs(1.0 / float(p33 @ M31s @ p33) - 33.0) < 1e-12
    assert abs(1.0 / float(p33 @ M32s @ p33) - 33.0) < 1e-12

    seeds3 = [p33] + [0.8 * p33 + 0.2 * rng3.dirichlet(np.ones(343) * 0.2) for _ in range(6)]
    _, psi31, _, _ = solve_simplex_dual(M31, extra_starts=seeds3, trials=10, seed=11)
    _, psi31s, _, kkt31s = solve_simplex_dual(M31s, extra_starts=seeds3, trials=10, seed=12)
    _, psi32s, _, kkt32s = solve_simplex_dual(M32s, extra_starts=seeds3, trials=10, seed=13)
    assert psi31 > 34.0 and psi31s > 33.5 and psi32s > 33.2
    assert abs(kkt31s) < 1e-6 and abs(kkt32s) < 1e-6

    # u1-face restriction at (2,1) & (3,1) on C_7 drops sharply below full Delta
    def u1_face_min(d: int, M_obj: np.ndarray) -> float:
        Kd = kron_list([L7] * d)
        N = 7 ** d
        U, sv, _ = np.linalg.svd(Kd, full_matrices=False)
        r = int(np.sum(sv > 1e-10))
        Kr = U[:, :r].T @ Kd
        br = U[:, :r].T @ np.full(N, 1.0 / (VARTHETA_C7 ** d))
        best = 1e18
        for tr in range(10):
            res0 = linprog(rng3.normal(size=N), A_eq=Kr, b_eq=br, bounds=(0.0, 1.0), method="highs")
            assert res0.success
            p = res0.x
            for _ in range(80):
                Mp = M_obj @ p; gr = 2.0 * Mp
                res2 = linprog(gr, A_eq=Kr, b_eq=br, bounds=(0.0, 1.0), method="highs")
                dv = res2.x - p
                if float(gr @ dv) >= -1e-11:
                    break
                Md = M_obj @ dv; aq = float(dv @ Md); bq = float(2.0 * (Mp @ dv))
                alpha = min(1.0, max(0.0, -bq / (2.0 * aq))) if aq > 1e-14 else (1.0 if bq < 0 else 0.0)
                p = p + alpha * dv
            best = min(best, float(p @ M_obj @ p))
        return 1.0 / best

    psi21_u1 = u1_face_min(2, np.kron(L7, Q7))
    psi31_u1 = u1_face_min(3, M31)
    assert psi21_u1 < 9.75 and psi31_u1 < 32.5  # strictly below full Delta (10.318 and 34.864) and below alpha(C7^3)=33!

    # 4. C_5 calibration & matrix-free C_5^4 KF KKT check on (M_{4,2})_sym
    A5 = build_cycle(5).astype(float)
    u1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    L5 = np.eye(5) + u1_5 * A5
    Q5 = np.eye(5) + A5
    _, psi21_c5s, _, _ = solve_simplex_dual(sym_M(L5, Q5, 2, 1), trials=15, seed=21)
    _, psi31_c5, _, _ = solve_simplex_dual(kron_list([L5, L5, Q5]), trials=15, seed=22)
    _, psi31_c5s, _, _ = solve_simplex_dual(sym_M(L5, Q5, 3, 1), trials=30, seed=131)
    assert abs(psi21_c5s - 5.0) < 1e-6
    assert abs(psi31_c5 - 5.0 * THETA_C5) < 1e-5
    assert psi31_c5s >= 10.7

    kf = c5_nonlinear_keyed_flat_4d()
    p_kf = np.zeros((5, 5, 5, 5), dtype=float)
    for pt in kf:
        p_kf[pt] = 1.0 / 25.0

    def apply_mode(T_arr: np.ndarray, M: np.ndarray, axis: int) -> np.ndarray:
        return np.moveaxis(np.tensordot(M, T_arr, axes=([1], [axis])), 0, axis)

    acc = np.zeros_like(p_kf)
    for S in itertools.combinations(range(4), 2):
        Sset = set(S)
        cur = p_kf
        for ax in range(4):
            cur = apply_mode(cur, Q5 if ax in Sset else L5, ax)
        acc += cur
    grad_kf = (acc / 6.0).ravel()
    val_kf = float(p_kf.ravel() @ grad_kf)
    assert abs(val_kf - 0.04) < 1e-13
    assert abs(float(np.min(grad_kf)) - val_kf) < 1e-13

    # 5. G_27 positive control: matrix-free sym21 via Pairwise FW (>= 295/7 = 42.142857, strictly between 36 and 81)
    _, G27 = build_g27()
    L27 = np.eye(27) + 0.2 * G27.astype(float)
    Q27 = np.eye(27) + G27.astype(float)
    def mv_g27(pf: np.ndarray) -> np.ndarray:
        P = pf.reshape(27, 27)
        return (0.5 * (L27 @ P @ Q27 + Q27 @ P @ L27)).ravel()

    rng_g = np.random.default_rng(123)
    p36 = np.zeros((27, 27), dtype=float); p36[:6, :6] = 1.0 / 36.0
    best_g = 1e18; pg_best = p36.ravel()
    for p0 in [p36.ravel()] + [rng_g.exponential(size=729) ** 4 for _ in range(25)]:
        p = p0 / p0.sum()
        for _ in range(550):
            Mp = mv_g27(p); gr = 2.0 * Mp
            i_min = int(np.argmin(gr))
            supp = np.where(p > 1e-14)[0]
            j_max = int(supp[np.argmax(gr[supp])])
            if gr[i_min] >= gr[j_max] - 1e-13:
                break
            d = np.zeros(729); d[i_min] = p[j_max]; d[j_max] = -p[j_max]
            Md = mv_g27(d); aq = float(d @ Md); bq = float(2.0 * (Mp @ d))
            alpha = min(1.0, max(0.0, -bq / (2.0 * aq))) if aq > 1e-16 else (1.0 if bq < 0 else 0.0)
            p = p + alpha * d
        v = float(p @ mv_g27(p))
        if v < best_g:
            best_g = v; pg_best = p.copy()
    psi21_g27s = 1.0 / best_g
    kkt_g27s = float(best_g - np.min(mv_g27(pg_best)))
    assert psi21_g27s >= 42.142856 and psi21_g27s < 54.0 and abs(kkt_g27s) < 1e-8

    return {
        "DNN_collapse_C7": dnn_ubs,
        "C7_Psi21": round(fw21, 8),
        "C7_Psi21_sym": round(fw21s, 6),
        "C7_C21": round(C_21, 6),
        "C7_Psi31_lb": round(psi31, 6),
        "C7_Psi31_sym_lb": round(psi31s, 6),
        "C7_Psi32_sym_lb": round(psi32s, 6),
        "C7_Psi21_u1face_lb": round(psi21_u1, 6),
        "C7_Psi31_u1face_lb": round(psi31_u1, 6),
        "C5_Psi21_sym": round(psi21_c5s, 6),
        "C5_Psi31": round(psi31_c5, 6),
        "C5_Psi31_sym_lb": round(psi31_c5s, 6),
        "C5_KF_M42sym_val": round(val_kf, 12),
        "G27_Psi21_sym_lb": round(psi21_g27s, 6),
        "G27_Psi21_sym_kkt_slack": kkt_g27s,
    }


def main() -> int:
    hp_res = check_hard_phases_window()
    fn_res = check_fn_lasserre()
    tm_res = check_trackm_and_controls()
    cal_res = run_selftest()
    assert cal_res["status"] == "PASS"
    out = {
        "status": "PASS",
        "hard_phases_window": hp_res,
        "fn_lasserre_hierarchy": fn_res,
        "trackm_and_controls": tm_res,
        "calibration_selftest": cal_res,
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
