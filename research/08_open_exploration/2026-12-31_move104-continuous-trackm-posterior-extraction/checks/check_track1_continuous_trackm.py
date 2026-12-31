#!/usr/bin/env python3
"""Standalone verifier for Move 104 Track 1 (TRACK1_CONTINUOUS_TRACKM.md).

Verifies:
  1. Exact 3-term Fourier-Gram decomposition:
       p^T (M_{d,k})_sym p = unc(p) + delta_face(p) + C_{d,k}^{mix}(p)
     in exact fractions.Fraction on c5_nonlinear_keyed_flat_4d() (correcting
     C_{4,2}^{mix,sym} = -16/625 vs -4/125 on 4 splits, 0 on (0,1), -16/625 on (2,3))
     and across C_7 (d=2..5).
  2. Fluid-collapse falsifiers (Part a):
     - Product distributions: analytic lower bound > vt_7^{-d} and exact 4-vertex
       m_1(s)^{-1} = 2(2+s)/(1+s) for s >= 0.65.
     - Circulant / {0,+-3}^k subspace check via HiGHS LP & Pairwise FW (k=1,2,3).
     - Linear-subspace collision identity (d=3,4,5) on K_{0.70}.
     - Stationary 1-step Markov chains: multi-start L-BFGS-B min rho(T_P) == m_1(s).
     - Single-layer keyed-flat on C_7^4 at s=0.70 (< vt_7).
     - Seeded dimensional scaling of Psi_{d,k}^{sym}(C_7) for d=2..5 (using verified
       IS witnesses 10, 33, 108, 367 + Pairwise FW / L-BFGS-B / SLSQP) vs C_5, G_27,
       and uniform/Dirichlet null controls.
  3. Non-conic Bochner / Cubic-Galois / M94 / M91 Fiber-Gram tests (Part b):
     - Autocorrelation Bochner LP collapse (R = r_Lov^{tensor d} -> vt_7^{-d} exact)
       and X_Lov not in CP_7 (edge-zero <J, X> <= 3 Tr(X) < vt_7 Tr(X)).
     - C_5^4 KF failure of delta_face-based coupling bounds (delta_face = 0 yet
       C_{4,2}^{mix} = -16/625) plus C_7^2 explicit near-uniform delta_face = 0,
       C_{2,1}^{mix} < 0 example.
     - M94 continuous separators (E/M^2, all3_frac, v1_std, W_+) on C_7^{2..5} vs C_5^4 KF.
     - M91 Fiber-Gram lift off P_n (m=1,2) with warm-started <Q,G>/<J,G>.
  4. Calibration Compass: scripts/calibration_suite.py run_selftest(), C_5, C_5^4 KF,
     G_27 (2,1) >= 295/7 & (3,1)/(3,2), and W32.3 window check.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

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
    check_w32_window,
    run_selftest,
    verify_independent_set,
)


def load_seed(path: Path) -> list[tuple[int, ...]]:
    return [
        tuple(int(x) for x in ln.replace(",", " ").split())
        for ln in path.read_text(encoding="utf-8").splitlines()
        if ln.strip() and not ln.startswith("#")
    ]


def pts_to_prob(pts: list[tuple[int, ...]], q: int, d: int) -> np.ndarray:
    p = np.zeros((q,) * d, dtype=float)
    for pt in pts:
        p[pt] = 1.0 / len(pts)
    return p.ravel()


def make_sym_eig_cycle(q: int, d: int, k: int) -> np.ndarray:
    c = math.cos(math.pi / q)
    u1 = 1.0 / (2.0 * c)
    lam_L = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * j / q) for j in range(q)])
    lam_Q = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * j / q) for j in range(q)])
    lam_L[np.abs(lam_L) < 1e-14] = 0.0
    dp = [np.array(1.0, dtype=float)] + [np.array(0.0, dtype=float) for _ in range(k)]
    for coord in range(d):
        new_dp = [np.zeros((q,) * (coord + 1), dtype=float) for _ in range(k + 1)]
        lL = lam_L.reshape((1,) * coord + (q,))
        lQ = lam_Q.reshape((1,) * coord + (q,))
        for j in range(k + 1):
            new_dp[j] += dp[j][..., None] * lL
            if j + 1 <= k:
                new_dp[j + 1] += dp[j][..., None] * lQ
        dp = new_dp
    return dp[k] / math.comb(d, k)


def make_ks_eig_cycle(q: int, d: int, s: float) -> np.ndarray:
    lam_s = np.array([1.0 + 2.0 * s * math.cos(2.0 * math.pi * j / q) for j in range(q)])
    out = np.array(1.0, dtype=float)
    for coord in range(d):
        out = out[..., None] * lam_s.reshape((1,) * coord + (q,))
    return out


def mv_circ(eig: np.ndarray, p: np.ndarray, shape: tuple[int, ...]) -> np.ndarray:
    return np.fft.ifftn(eig * np.fft.fftn(p.reshape(shape))).real.ravel()


def fw_polish(mv, N: int, starts: list[np.ndarray], max_iters: int = 700, tol: float = 1e-13) -> tuple[float, np.ndarray, float]:
    best_val = 1e18
    best_p = starts[0].copy()
    for p0 in starts:
        p = np.maximum(p0, 0.0)
        p /= p.sum()
        for _ in range(max_iters):
            Mp = mv(p)
            g = 2.0 * Mp
            i_min = int(np.argmin(g))
            supp = np.where(p > 1e-14)[0]
            j_max = int(supp[np.argmax(g[supp])])
            if g[i_min] >= g[j_max] - tol:
                break
            d = np.zeros(N, dtype=float)
            d[i_min] = p[j_max]
            d[j_max] = -p[j_max]
            Md = mv(d)
            aq = float(d @ Md)
            bq = float(2.0 * (Mp @ d))
            alpha = min(1.0, max(0.0, -bq / (2.0 * aq))) if aq > 1e-16 else (1.0 if bq < 0.0 else 0.0)
            p = p + alpha * d
        val = float(p @ mv(p))
        if val < best_val:
            best_val = val
            best_p = p.copy()
    kkt = float(best_val - np.min(mv(best_p)))
    return best_val, best_p, kkt


def softmax_polish(mv, N: int, trials: int = 10, seed: int = 7, maxiter: int = 300) -> tuple[float, np.ndarray]:
    rng = np.random.default_rng(seed)
    best_val = 1e18
    best_p = np.full(N, 1.0 / N)
    for tr in range(trials):
        z0 = np.zeros(N) if tr == 0 else rng.normal(scale=2.0, size=N)
        def obj(z: np.ndarray) -> tuple[float, np.ndarray]:
            ez = np.exp(z - np.max(z))
            p = ez / ez.sum()
            Mp = mv(p)
            gp = 2.0 * Mp
            return float(p @ Mp), p * (gp - float(p @ gp))
        res = minimize(obj, z0, jac=True, method="L-BFGS-B", options={"ftol": 1e-13, "gtol": 1e-10, "maxiter": maxiter})
        ez = np.exp(res.x - np.max(res.x))
        p = ez / ez.sum()
        val = float(p @ mv(p))
        if val < best_val:
            best_val = val
            best_p = p.copy()
    return best_val, best_p


def decomp_cycle(q: int, d: int, k: int, eig_sym: np.ndarray, p: np.ndarray) -> dict:
    c = math.cos(math.pi / q)
    T = q * c / (1.0 + c)
    P_arr = p.reshape((q,) * d)
    total = float(p @ mv_circ(eig_sym, p, (q,) * d))
    eig_Q_k = make_sym_eig_cycle(q, k, k) if k > 0 else np.array([1.0])
    eig_L_dk = make_sym_eig_cycle(q, d - k, 0) if d - k > 0 else np.array([1.0])
    unc_sum = 0.0
    face_sum = 0.0
    for S in itertools.combinations(range(d), k):
        Sc = tuple(i for i in range(d) if i not in S)
        p_Q = P_arr.sum(axis=Sc).ravel() if Sc else P_arr.ravel()
        val_Q = float(p_Q @ mv_circ(eig_Q_k, p_Q, (q,) * k)) if k > 0 else 1.0
        unc_sum += (T ** (-(d - k))) * val_Q
        p_L = P_arr.sum(axis=S).ravel() if S else P_arr.ravel()
        if d - k > 0:
            val_L = float(p_L @ mv_circ(eig_L_dk, p_L, (q,) * (d - k)))
            face_sum += ((3.0 / q) ** k) * (val_L - (T ** (-(d - k))))
    m = math.comb(d, k)
    unc = unc_sum / m
    delta_face = face_sum / m
    c_mix = total - unc - delta_face
    # Independent Fourier-space verification for d <= 4:
    if d <= 4:
        u1 = 1.0 / (2.0 * c)
        lam_L = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * j / q) for j in range(q)])
        lam_Q = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * j / q) for j in range(q)])
        lam_L[np.abs(lam_L) < 1e-14] = 0.0
        absF2 = np.abs(np.fft.fftn(P_arr)) ** 2 / (q ** d)
        f_unc, f_face, f_mix = 0.0, 0.0, 0.0
        for S in itertools.combinations(range(d), k):
            Sset = set(S)
            for idx in itertools.product(range(q), repeat=d):
                w = 1.0
                j_nz = False
                l_nz = False
                for r in range(d):
                    if r in Sset:
                        w *= lam_Q[idx[r]]
                        if idx[r] != 0:
                            l_nz = True
                    else:
                        w *= lam_L[idx[r]]
                        if idx[r] != 0:
                            j_nz = True
                term = w * float(absF2[idx])
                if not j_nz:
                    f_unc += term
                elif not l_nz:
                    f_face += term
                else:
                    f_mix += term
        assert abs(f_unc / m - unc) < 1e-12
        assert abs(f_face / m - delta_face) < 1e-12
        assert abs(f_mix / m - c_mix) < 1e-12

    assert delta_face >= -1e-14
    return {
        "psi": 1.0 / total,
        "root": (1.0 / total) ** (1.0 / d),
        "total": total,
        "unc": unc,
        "delta_face": max(0.0, delta_face),
        "c_mix": c_mix,
    }


def find_i10_c7() -> list[tuple[int, int]]:
    A7 = build_cycle(7).astype(int)
    Q7 = np.eye(7, dtype=int) + A7
    Q2 = np.kron(Q7, Q7)
    adj2 = (Q2 - np.eye(49, dtype=int)) > 0
    rng = np.random.default_rng(1)
    S10: list[int] = []
    for _ in range(40):
        S = []
        blk = np.zeros(49, dtype=bool)
        for v in rng.permutation(49):
            if not blk[v]:
                S.append(int(v))
                blk[v] = True
                blk |= adj2[v]
        for _ in range(100):
            S_set = set(S)
            cc = adj2[S].sum(axis=0)
            imp = False
            for u in list(S):
                cands = [int(v) for v in np.where((cc == 1) & adj2[u])[0] if v not in S_set]
                for i in range(len(cands)):
                    for j in range(i + 1, len(cands)):
                        if not adj2[cands[i], cands[j]]:
                            S.remove(u)
                            S.extend([cands[i], cands[j]])
                            imp = True
                            break
                    if imp:
                        break
                if imp:
                    break
            if not imp:
                cands = [int(v) for v in np.where(cc == 1)[0] if v not in S_set]
                if not cands:
                    break
                v = int(rng.choice(cands))
                u = [s for s in S if adj2[s, v]][0]
                S.remove(u)
                S.append(v)
                S_set = set(S)
                cc = adj2[S].sum(axis=0)
                for w in np.where(cc == 0)[0]:
                    w = int(w)
                    if w not in S_set and not any(adj2[w, s] for s in S):
                        S.append(w)
                        S_set.add(w)
            if len(S) == 10:
                S10 = list(S)
                break
        if len(S10) == 10:
            break
    ok, conf = verify_independent_set((Q2 - np.eye(49)).astype(np.int8), S10)
    assert ok and len(S10) == 10 and conf == 0
    return [(v // 7, v % 7) for v in S10]


def verify_is_pts(pts: list[tuple[int, ...]], q: int) -> None:
    seen = set()
    for pt in pts:
        assert pt not in seen
        seen.add(pt)
    arr = np.array(pts, dtype=int)
    n = len(pts)
    for i in range(n):
        diffs = np.abs(arr[i + 1:] - arr[i])
        diffs = np.minimum(diffs, q - diffs)
        if i + 1 < n:
            assert np.all(np.any(diffs >= 2, axis=1)), f"Conflict at index {i}"


def check_c5_kf_exact_calibration() -> dict:
    kf = c5_nonlinear_keyed_flat_4d()
    p_kf = pts_to_prob(kf, 5, 4)
    A5 = build_cycle(5).astype(int)
    Q5 = np.eye(5, dtype=int) + A5
    Q5_2 = np.kron(Q5, Q5)
    p_arr = p_kf.reshape(5, 5, 5, 5)

    # Exact Fraction verification of unc(S) and C_mix(S) across all 6 subsets S of size 2
    per_subset: dict[str, dict[str, str]] = {}
    unc_sum = Fraction(0)
    cmix_sum = Fraction(0)
    for S in itertools.combinations(range(4), 2):
        Sc = tuple(i for i in range(4) if i not in S)
        pQ = np.round(p_arr.sum(axis=Sc).ravel() * 25).astype(int)
        val_int = int(pQ @ Q5_2 @ pQ)
        unc_S = Fraction(val_int, 25 * 25 * 5)
        cmix_S = Fraction(1, 25) - unc_S
        unc_sum += unc_S
        cmix_sum += cmix_S
        per_subset[str(S)] = {"unc": str(unc_S), "C_mix": str(cmix_S)}

    assert per_subset["(0, 1)"] == {"unc": "1/25", "C_mix": "0"}
    for s_key in ("(0, 2)", "(0, 3)", "(1, 2)", "(1, 3)"):
        assert per_subset[s_key] == {"unc": "9/125", "C_mix": "-4/125"}
    assert per_subset["(2, 3)"] == {"unc": "41/625", "C_mix": "-16/625"}
    avg_unc = unc_sum / 6
    avg_cmix = cmix_sum / 6
    assert avg_unc == Fraction(41, 625)
    assert avg_cmix == Fraction(-16, 625)

    # Verify floating-point decomposition & exact KKT condition on (M_{4,2})_sym(C_5)
    eig5_42 = make_sym_eig_cycle(5, 4, 2)
    dec = decomp_cycle(5, 4, 2, eig5_42, p_kf)
    assert abs(dec["psi"] - 25.0) < 1e-12
    assert dec["delta_face"] < 1e-15
    assert abs(dec["unc"] - float(avg_unc)) < 1e-13
    assert abs(dec["c_mix"] - float(avg_cmix)) < 1e-13
    grad = mv_circ(eig5_42, p_kf, (5, 5, 5, 5))
    assert abs(float(np.min(grad)) - 0.04) < 1e-13

    # Exact E_add(I) = 5625, E/M^2 = 9
    F_kf = np.fft.fftn(p_arr)
    e_add_p = float(np.sum((F_kf.real ** 2 + F_kf.imag ** 2) ** 2)) / 625.0
    assert abs(e_add_p - 9.0 / 625.0) < 1e-13

    return {
        "per_subset_exact": per_subset,
        "sym_avg_unc": str(avg_unc),
        "sym_avg_delta_face": "0",
        "sym_avg_C_mix": str(avg_cmix),
        "Psi_42_sym_KKT": round(dec["psi"], 12),
        "E_over_M2": round(e_add_p * 625.0, 6),
    }


def check_part_a_fluid_falsifiers() -> dict:
    c7 = math.cos(math.pi / 7.0)
    u1_7 = 1.0 / (2.0 * c7)
    A7 = build_cycle(7).astype(float)

    # 1. Product distributions & exact 4-vertex m1(s)^{-1} = 2(2+s)/(1+s) for s >= 0.65
    prod_res = {}
    for s in (0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90):
        Ks = np.eye(7) + s * A7
        v_sm, _ = softmax_polish(lambda p, M=Ks: M @ p, 7, trials=10, seed=5)
        v_fw, _, _ = fw_polish(lambda p, M=Ks: M @ p, 7, [np.full(7, 1.0 / 7.0), np.array([0.3, 0, 0.3, 0, 0.2, 0.2, 0.0])])
        m1 = min(v_sm, v_fw)
        lam = (s - u1_7) / (1.0 - u1_7)
        analytic_lb = (1.0 - lam) / VARTHETA_C7 + lam / 3.0
        assert m1 >= analytic_lb - 1e-12 and 1.0 / m1 < VARTHETA_C7
        if s >= 0.65:
            exact_m1 = (1.0 + s) / (2.0 * (2.0 + s))
            assert abs(m1 - exact_m1) < 1e-10
        prod_res[f"s_{s:.2f}"] = round(1.0 / m1, 6)

    # 2. Lemma X4 + correlated {0, +-3}^k minimum for k=1,2,3 (0.3580058^k = 2.793251^{-k})
    L7 = np.eye(7) + u1_7 * A7
    Q7 = np.eye(7) + A7
    max_q3 = 0.0
    for th in np.linspace(0.0, 2.0 * math.pi, 180, endpoint=False):
        c_vec = np.array([math.cos(6.0 * math.pi * x / 7.0 + th) for x in range(7)])
        res = linprog(-c_vec, A_eq=L7, b_eq=np.full(7, 1.0 / VARTHETA_C7), bounds=(0.0, None), method="highs")
        assert res.success
        max_q3 = max(max_q3, float(-res.fun))
    assert max_q3 <= u1_7 + 1e-8 and abs(max_q3 - u1_7) < 1e-3

    q3_subspace_mins = {}
    for k in (1, 2, 3):
        eig_Qk = make_sym_eig_cycle(7, k, k)
        # Project onto u1-face constraints K_{u1}^{tensor k} p = vt_7^{-k} 1 via HiGHS + FW (equivalently {0,+-3}^k Fourier support)
        Lk = L7 if k == 1 else (np.kron(L7, L7) if k == 2 else np.kron(np.kron(L7, L7), L7))
        Qk = Q7 if k == 1 else (np.kron(Q7, Q7) if k == 2 else np.kron(np.kron(Q7, Q7), Q7))
        U, sv, _ = np.linalg.svd(Lk, full_matrices=False)
        r = int(np.sum(sv > 1e-10))
        Kr = U[:, :r].T @ Lk
        br = U[:, :r].T @ np.full(7 ** k, VARTHETA_C7 ** (-k))
        rng_k = np.random.default_rng(70 + k)
        best_q3 = 1e18
        for _ in range(8):
            res0 = linprog(rng_k.normal(size=7 ** k), A_eq=Kr, b_eq=br, bounds=(0.0, 1.0), method="highs")
            assert res0.success
            p = res0.x
            for _ in range(60):
                Qp = Qk @ p
                res2 = linprog(2.0 * Qp, A_eq=Kr, b_eq=br, bounds=(0.0, 1.0), method="highs")
                dv = res2.x - p
                if float((2.0 * Qp) @ dv) >= -1e-11:
                    break
                Qd = Qk @ dv
                aq = float(dv @ Qd)
                bq = float(2.0 * (Qp @ dv))
                al = min(1.0, max(0.0, -bq / (2.0 * aq))) if aq > 1e-14 else (1.0 if bq < 0 else 0.0)
                p = p + al * dv
            best_q3 = min(best_q3, float(p @ Qk @ p))
        root_q3 = (1.0 / best_q3) ** (1.0 / k)
        assert 2.75 < root_q3 < 2.90 < VARTHETA_C7
        if k == 1:
            assert abs(root_q3 - 2.793251) < 1e-4
        elif k == 2:
            assert abs((1.0 / best_q3) - 8.064574) < 1e-4
        q3_subspace_mins[f"k_{k}"] = round(root_q3, 6)

    # 3. Linear subspaces at s=0.70 (d=3,4,5)
    lin_res = {}
    for name, gen_rows, d in [
        ("d3_k2_colliding", [[1, 0, 2], [0, 1, 3]], 3),
        ("d4_k2_colliding", [[1, 0, 2, 3], [0, 1, 3, 5]], 4),
        ("d5_k3_linIS", [[1, 0, 0, 2, 3], [0, 1, 0, 3, 5], [0, 0, 1, 1, 4]], 5),
    ]:
        k_dim = len(gen_rows)
        G = np.array(gen_rows, dtype=int)
        pH = np.zeros((7,) * d, dtype=float)
        for coeffs in itertools.product(range(7), repeat=k_dim):
            vec = tuple(int(v) % 7 for v in (np.array(coeffs) @ G))
            pH[vec] += 1.0 / (7 ** k_dim)
        eig_Ks = make_ks_eig_cycle(7, d, 0.70)
        val_H = float(pH.ravel() @ mv_circ(eig_Ks, pH.ravel(), (7,) * d))
        root_H = (1.0 / val_H) ** (1.0 / d)
        assert root_H < 3.22
        lin_res[name] = round(root_H, 6)

    # 4. Stationary 1-step Markov chains on C_7 (s=0.65, 0.75, 0.85)
    markov_res = {}
    for s in (0.65, 0.75, 0.85):
        Ks = np.eye(7) + s * A7
        rng_m = np.random.default_rng(99)
        best_rho = 1e18
        for _ in range(18):
            W0 = rng_m.normal(scale=1.5, size=(7, 7))
            def obj_m(wf: np.ndarray) -> float:
                W = wf.reshape(7, 7)
                W -= W.max(axis=1, keepdims=True)
                E = np.exp(W)
                P = E / E.sum(axis=1, keepdims=True)
                T_P = np.kron(P, P) * Ks.ravel()[None, :]
                return float(np.max(np.abs(np.linalg.eigvals(T_P))))
            res_m = minimize(obj_m, W0.ravel(), method="L-BFGS-B", options={"maxiter": 200, "ftol": 1e-12})
            best_rho = min(best_rho, float(res_m.fun))
        m1_exact = (1.0 + s) / (2.0 * (2.0 + s))
        assert abs(best_rho - m1_exact) < 1e-5
        markov_res[f"s_{s:.2f}"] = {"min_rho": round(best_rho, 8), "m1_exact": round(m1_exact, 8), "inv": round(1.0 / best_rho, 6)}

    # 5. Single-layer nonlinear keyed-flat on C_7^4 at s=0.70
    pts2 = find_i10_c7()
    p10 = pts_to_prob(pts2, 7, 2).reshape(7, 7)
    eig21 = make_sym_eig_cycle(7, 2, 1)
    _, p21_opt, _ = fw_polish(lambda p: mv_circ(eig21, p, (7, 7)), 49, [p10.ravel(), np.full(49, 1.0 / 49.0)], max_iters=500)
    p21_opt = p21_opt.reshape(7, 7)
    eig_Ks4 = make_ks_eig_cycle(7, 4, 0.70)
    kf_res = {}
    for lbl, base_A, base_B in [("IS10_x_IS10", p10, p10), ("p21_x_p21", p21_opt, p21_opt)]:
        best_kf = 1e18
        for c1, c2 in [(0, 0), (1, 0), (1, 2), (2, 3)]:
            P4 = np.zeros((7, 7, 7, 7), dtype=float)
            for a1 in range(7):
                for a2 in range(7):
                    if base_A[a1, a2] == 0.0:
                        continue
                    sh1 = (c1 * a1 * a1 + c2 * a2) % 7
                    sh2 = (c2 * a1 * a2 + c1 * a2 * a2) % 7
                    for b1 in range(7):
                        for b2 in range(7):
                            P4[a1, a2, (b1 + sh1) % 7, (b2 + sh2) % 7] += base_A[a1, a2] * base_B[b1, b2]
            best_kf = min(best_kf, float(P4.ravel() @ mv_circ(eig_Ks4, P4.ravel(), (7, 7, 7, 7))))
        root_kf = (1.0 / best_kf) ** 0.25
        assert root_kf < 3.23 < VARTHETA_C7
        kf_res[lbl] = round(root_kf, 6)

    return {
        "product_1_over_m1": prod_res,
        "LemmaX4_max_abs_q3": round(max_q3, 8),
        "pure3_subspace_roots": q3_subspace_mins,
        "linear_subspace_s070_roots": lin_res,
        "markov_1step": markov_res,
        "single_layer_keyed_flat_d4_s070": kf_res,
    }


def check_c7_scaling_and_m94() -> dict:
    pts2 = find_i10_c7()
    pts3 = load_seed(ROOT / "research/08_open_exploration/2026-12-19_discrete-torsion-flux-lp/checks/seed_C7_d3_M33.txt")
    pts4 = load_seed(ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d4_M108.txt")
    pts5 = load_seed(ROOT / "research/08_open_exploration/2026-12-21_144agent-lower-and-quantum-breakthrough/seeds/d5_M367.txt")
    verify_is_pts(pts2, 7); assert len(pts2) == 10
    verify_is_pts(pts3, 7); assert len(pts3) == 33
    verify_is_pts(pts4, 7); assert len(pts4) == 108
    verify_is_pts(pts5, 7); assert len(pts5) == 367

    seeds = {2: (pts2, 10), 3: (pts3, 33), 4: (pts4, 108), 5: (pts5, 367)}
    us = [1.0 / (2.0 * math.cos(r * math.pi / 7.0)) for r in (1, 3, 5)]
    results = {}
    rng = np.random.default_rng(104)

    for d, k in [(2, 1), (3, 1), (3, 2), (4, 1), (4, 2), (4, 3), (5, 1), (5, 2), (5, 3)]:
        N = 7 ** d
        shape = (7,) * d
        pts, alpha_lb = seeds[d]
        p_is = pts_to_prob(pts, 7, d)
        eig = make_sym_eig_cycle(7, d, k)
        mv = lambda p, e=eig, sh=shape: mv_circ(e, p, sh)

        starts = [p_is] + [0.82 * p_is + 0.18 * rng.dirichlet(np.ones(N) * 0.2) for _ in range(5)]
        if d <= 3:
            v_sm, p_sm = softmax_polish(mv, N, trials=8, seed=20 + d * 10 + k, maxiter=250)
            starts.append(p_sm)
        v_fw, p_fw, kkt = fw_polish(mv, N, starts, max_iters=650 if d <= 4 else 450)
        dec = decomp_cycle(7, d, k, eig, p_fw)
        assert dec["psi"] >= alpha_lb - 1e-9

        # Null controls: uniform and random Dirichlet
        p_unif = np.full(N, 1.0 / N)
        psi_unif = 1.0 / float(p_unif @ mv(p_unif))
        psi_dir_max = max(1.0 / float(pd @ mv(pd)) for pd in [rng.dirichlet(np.ones(N)) for _ in range(10)])
        assert dec["psi"] > psi_unif and dec["psi"] > psi_dir_max

        # M94 separators on p_fw
        P_arr = p_fw.reshape(shape)
        F = np.fft.fftn(P_arr)
        absF2 = F.real ** 2 + F.imag ** 2
        e_add_p = float(np.sum(absF2 ** 2)) / N
        r0 = float(np.sum(p_fw * p_fw))
        e_over_m2 = e_add_p / (r0 * r0)
        nz_e = float(np.sum(absF2)) - 1.0
        e_all3 = 0.0
        if d <= 5:
            # Fast vectorized orbit mask
            grid = np.indices(shape)
            has1 = np.any((grid == 1) | (grid == 6), axis=0)
            has2 = np.any((grid == 2) | (grid == 5), axis=0)
            has3 = np.any((grid == 3) | (grid == 4), axis=0)
            e_all3 = float(np.sum(absF2[has1 & has2 & has3]))
        vs = []
        for u in us:
            lam_u = np.array([1.0 + 2.0 * u * math.cos(2.0 * math.pi * j / 7.0) for j in range(7)])
            eu = np.array(1.0, dtype=float)
            for coord in range(d):
                eu = eu[..., None] * lam_u.reshape((1,) * coord + (7,))
            vs.append(mv_circ(eu, p_fw, shape))
        v1_T = (VARTHETA_C7 ** d) * vs[0]
        v2_T = (VARTHETA_C7 ** d) * vs[1]
        v3_T = (VARTHETA_C7 ** d) * vs[2]
        W_plus = float(np.mean((v1_T - 1.0) * (v2_T - 1.0) * (v3_T - 1.0) > 1e-12))

        results[f"C7_{d}_{k}"] = {
            "alpha_seed": alpha_lb,
            "Psi_sym_lb": round(dec["psi"], 6),
            "root": round(dec["root"], 6),
            "kkt_slack": kkt,
            "unif_null_Psi": round(psi_unif, 4),
            "dirichlet_null_max": round(psi_dir_max, 4),
            "unc": round(dec["unc"], 6),
            "delta_face": round(dec["delta_face"], 6),
            "C_mix": round(dec["c_mix"], 6),
            "E_over_M2": round(e_over_m2, 3),
            "all3_frac": round(e_all3 / nz_e, 4),
            "v1_T_std": round(float(np.std(v1_T)), 4),
            "W_plus_T": round(W_plus, 3),
        }
    return results


def check_part_b_bochner_and_fiber_gram() -> dict:
    c7 = math.cos(math.pi / 7.0)
    u1_7 = 1.0 / (2.0 * c7)
    A7 = build_cycle(7).astype(float)
    L7 = np.eye(7) + u1_7 * A7
    Q7 = np.eye(7) + A7
    x_row = np.array([
        1.0 / 7.0,
        0.0,
        (c7 + math.cos(2.0 * math.pi / 7.0)) / (7.0 * (1.0 + c7)),
        (c7 + math.cos(4.0 * math.pi / 7.0)) / (7.0 * (1.0 + c7)),
        (c7 + math.cos(4.0 * math.pi / 7.0)) / (7.0 * (1.0 + c7)),
        (c7 + math.cos(2.0 * math.pi / 7.0)) / (7.0 * (1.0 + c7)),
        0.0,
    ])
    X_lov = np.array([[x_row[(j - i) % 7] for j in range(7)] for i in range(7)])
    X_lov_norm = X_lov / VARTHETA_C7  # <J, X_lov_norm> = 1
    r_lov = (7.0 / VARTHETA_C7) * x_row
    assert np.min(r_lov) >= 0.0 and abs(np.sum(r_lov) - 1.0) < 1e-12
    assert np.min(np.fft.fft(r_lov).real) >= -1e-14

    # 1. Autocorrelation Bochner LP collapse & X_lov not in CP_7
    boch_errs = {}
    for d, k in [(2, 1), (3, 1), (3, 2), (4, 2)]:
        eig = make_sym_eig_cycle(7, d, k)
        m_row = np.fft.ifftn(eig).real
        r_d = np.array(1.0, dtype=float)
        for coord in range(d):
            r_d = r_d[..., None] * r_lov.reshape((1,) * coord + (7,))
        val = float(np.sum(m_row * r_d))
        err = abs(val - VARTHETA_C7 ** (-d))
        assert err < 1e-13
        boch_errs[f"{d}_{k}"] = err
    assert np.sum(X_lov) > 3.0 * np.trace(X_lov)  # X_lov edges = 0 -> CP_7 satisfies <J, X> <= 3 Tr(X)

    # 2. C_7^2 explicit near-uniform delta_face = 0, C_{2,1}^{mix} < 0 witness
    eps = 0.2
    p_nu = np.array([[
        (1.0 + eps * math.cos(2.0 * math.pi * (x1 + 3 * x2) / 7.0)) / 49.0
        for x2 in range(7)] for x1 in range(7)], dtype=float).ravel()
    assert np.min(p_nu) > 0.0 and abs(np.sum(p_nu) - 1.0) < 1e-14
    dec_nu = decomp_cycle(7, 2, 1, make_sym_eig_cycle(7, 2, 1), p_nu)
    assert dec_nu["delta_face"] < 1e-15 and dec_nu["c_mix"] < -1e-4

    # 3. M91 Fiber-Gram lift off P_n (m=1, 2) with warm-start
    fg_res = {}
    for m in (1, 2):
        Nm = 7 ** m
        Lm = L7 if m == 1 else np.kron(L7, L7)
        rng = np.random.default_rng(50 + m)
        best_frob = 1e18
        best_P = None
        for _ in range(25):
            P0 = rng.exponential(size=(7, Nm))
            def obj(x: np.ndarray) -> tuple[float, np.ndarray]:
                P = x.reshape(7, Nm)
                D = P @ Lm @ P.T - X_lov_norm
                return float(np.sum(D * D)), (4.0 * D @ P @ Lm).ravel()
            res = minimize(obj, P0.ravel(), jac=True, method="L-BFGS-B", bounds=[(0.0, None)] * (7 * Nm), options={"ftol": 1e-15, "gtol": 1e-12, "maxiter": 600})
            if float(res.fun) < best_frob:
                best_frob = float(res.fun)
                best_P = res.x.reshape(7, Nm)
        Pn = best_P / np.sum(best_P)
        p_L = Pn.sum(axis=0)
        l_ratio_frob = float(p_L @ Lm @ p_L) / (VARTHETA_C7 ** (-m))
        assert best_frob > 1e-6 and l_ratio_frob > 1.02

        # Warm-start min <Q, G> / <J, G> from best_P + random starts
        best_ratio = 1e18
        best_Pr = best_P
        for P0 in [best_P] + [rng.exponential(size=(7, Nm)) for _ in range(15)]:
            def obj_r(x: np.ndarray) -> tuple[float, np.ndarray]:
                P = x.reshape(7, Nm)
                G = P @ Lm @ P.T
                qG = float(np.sum(Q7 * G))
                jG = float(np.sum(G))
                if jG < 1e-15:
                    return 1e9, np.zeros_like(x)
                r = qG / jG
                grad_G = (Q7 - r * np.ones((7, 7))) / jG
                return r, (2.0 * grad_G @ P @ Lm).ravel()
            res_r = minimize(obj_r, P0.ravel(), jac=True, method="L-BFGS-B", bounds=[(0.0, None)] * (7 * Nm), options={"ftol": 1e-15, "maxiter": 600})
            if float(res_r.fun) < best_ratio:
                best_ratio = float(res_r.fun)
                best_Pr = res_r.x.reshape(7, Nm)
        Pr_n = best_Pr / np.sum(best_Pr)
        p_Lr = Pr_n.sum(axis=0)
        l_ratio_q = float(p_Lr @ Lm @ p_Lr) / (VARTHETA_C7 ** (-m))
        assert best_ratio > (1.0 / VARTHETA_C7) + 0.010
        fg_res[f"m_{m}"] = {
            "min_Frob2": round(best_frob, 8),
            "pL_ratio_at_frob_min": round(l_ratio_frob, 4),
            "min_QG_over_JG": round(best_ratio, 6),
            "pL_ratio_at_ratio_min": round(l_ratio_q, 4),
        }

    return {
        "autocorr_bochner_collapse_max_err": max(boch_errs.values()),
        "X_Lov_sum_vs_3Tr": [round(float(np.sum(X_lov)), 6), round(3.0 * float(np.trace(X_lov)), 6)],
        "C7_near_unif_delta_face": round(dec_nu["delta_face"], 15),
        "C7_near_unif_C_mix": round(dec_nu["c_mix"], 8),
        "M91_fiber_gram_off_face": fg_res,
    }


def check_c5_and_g27_controls() -> dict:
    # C5 (5,2) seeded >= 53.2
    p5_2 = np.zeros((5, 5), dtype=float)
    for u in range(5):
        p5_2[u, (2 * u) % 5] = 0.2
    p5_1 = np.array([0.5, 0.0, 0.5, 0.0, 0.0])
    kf = c5_nonlinear_keyed_flat_4d()
    p_kf = pts_to_prob(kf, 5, 4).reshape(5, 5, 5, 5)
    p5_5_prod = np.einsum("ab,cd,e->abcde", p5_2, p5_2, p5_1).ravel()
    p5_5_kf = np.einsum("abcd,e->abcde", p_kf, p5_1).ravel()
    eig5_52 = make_sym_eig_cycle(5, 5, 2)
    v5, _, kkt5 = fw_polish(lambda p: mv_circ(eig5_52, p, (5,) * 5), 3125, [p5_5_prod, p5_5_kf], max_iters=600)
    psi5_52 = 1.0 / v5
    assert psi5_52 >= 53.2 and psi5_52 < THETA_C5 ** 5

    # G27 (2,1) >= 295/7 and (3,1) >= 216 (315.321169), (3,2) >= 216
    _, G27 = build_g27()
    L27 = np.eye(27) + 0.2 * G27.astype(float)
    Q27 = np.eye(27) + G27.astype(float)
    def mv27_21(pf: np.ndarray) -> np.ndarray:
        P = pf.reshape(27, 27)
        return (0.5 * (L27 @ P @ Q27 + Q27 @ P @ L27)).ravel()
    rng_g = np.random.default_rng(123)
    p6 = np.array([1.0 / 6.0 if i < 6 else 0.0 for i in range(27)])
    p36 = np.outer(p6, p6).ravel()
    v27_21, p27_21, kkt27_21 = fw_polish(mv27_21, 729, [p36] + [rng_g.exponential(size=729) ** 4 for _ in range(25)], max_iters=550)
    psi27_21 = 1.0 / v27_21
    assert psi27_21 >= 295.0 / 7.0 - 1e-6 and psi27_21 < 54.0 and abs(kkt27_21) < 1e-8

    p216 = np.einsum("a,b,c->abc", p6, p6, p6).ravel()
    p27_3_seed = np.einsum("ab,c->abc", p27_21.reshape(27, 27), p6).ravel()
    g27_d3 = {}
    for k in (1, 2):
        subs = list(itertools.combinations(range(3), k))
        def mv27_3(pf: np.ndarray, subs=subs) -> np.ndarray:
            P = pf.reshape(27, 27, 27)
            acc = np.zeros_like(P)
            for S in subs:
                Sset = set(S)
                cur = P
                for ax in range(3):
                    M1 = Q27 if ax in Sset else L27
                    cur = np.moveaxis(np.tensordot(M1, cur, axes=([1], [ax])), 0, ax)
                acc += cur
            return (acc / len(subs)).ravel()
        v27_3, _, _ = fw_polish(mv27_3, 27 ** 3, [p216, p27_3_seed], max_iters=250)
        psi27_3 = 1.0 / v27_3
        assert 216.0 - 1e-9 <= psi27_3 < (9 ** (3 - k)) * (7 ** k)
        g27_d3[f"G27_3_{k}"] = round(psi27_3, 6)

    w32_diag = check_w32_window(VARTHETA_C7, 7.0 / VARTHETA_C7, THETA_C5)
    assert not w32_diag["beats_vartheta_c7"]  # baseline confirms no premature gap claimed

    return {
        "C5_52_seeded_Psi": round(psi5_52, 6),
        "C5_52_kkt": kkt5,
        "G27_21_sym_Psi": round(psi27_21, 6),
        "G27_21_295_over_7": round(295.0 / 7.0, 6),
        **g27_d3,
    }


def main() -> int:
    cal = run_selftest()
    assert cal["status"] == "PASS"
    c5_kf = check_c5_kf_exact_calibration()
    part_a = check_part_a_fluid_falsifiers()
    scaling = check_c7_scaling_and_m94()
    part_b = check_part_b_bochner_and_fiber_gram()
    controls = check_c5_and_g27_controls()
    out = {
        "status": "PASS",
        "calibration_selftest": cal,
        "c5_kf_exact_calibration": c5_kf,
        "part_a_fluid_falsifiers": part_a,
        "c7_scaling_and_m94": scaling,
        "part_b_bochner_and_fiber_gram": part_b,
        "c5_and_g27_controls": controls,
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
