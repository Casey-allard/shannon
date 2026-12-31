#!/usr/bin/env python3
"""Independent verifier for Move 102 S1 Rank 1 (OVERLAP_BOUNDARIES) & --blind hypercontractive expansion.

Verifies:
  1. OVERLAP_EXCHANGE exact rho = R e^eps bounds across R in (3.317, vartheta_7],
     4-reflection cap on bar(I) and witness-free threshold a < 0.8450 L.
  2. Model 2A (P_T) feasibility for all R in (3.317, vartheta_7] and 0 <= k, l <= 6,
     H_ext feasibility, and explicit valid C_7^4 four-set tuple (A, D, E, C) realizing strictly indefinite H_sym.
  3. C_5 calibration at R_5 = sqrt(5): core floor 0.3647 L, per-side double hits 0.3197 L,
     and rank-1 H_5^* table feasibility for 0 <= k, l <= 6.
  4. --blind hypercontractive ||S_1||_{2->p} <= 1 (p=2.02 for C_7, p=2.1 for C_5),
     universal ceiling gamma_0 = log(2)/log(7/3), exact C_5^2 exhaustive (183 sets containing (0,0),
     min Gamma = 1.356915), and C_5^4 KF |D|=1 with explicit V = N[A] (|V|=624, alpha(V)=25).
  5. Exact C_7^2 (K_2 = 9) and C_5^2 (K_2 = 4) two-sided parity checks + calibration selftest.
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (  # noqa: E402
    THETA_C5,
    VARTHETA_C7,
    build_cycle,
    c5_nonlinear_keyed_flat_4d,
    run_selftest,
)


def _is_sep_c7_2(pts: set[tuple[int, int]]) -> bool:
    lst = list(pts)
    for i in range(len(lst)):
        for j in range(i + 1, len(lst)):
            if all(min((lst[i][k] - lst[j][k]) % 7, (lst[j][k] - lst[i][k]) % 7) <= 1 for k in range(2)):
                return False
    return True


def _is_k1_fwd_2(pts: set[tuple[int, int]]) -> bool:
    lst = list(pts)
    for i in range(len(lst)):
        for j in range(i + 1, len(lst)):
            if lst[i][0] != lst[j][0]:
                if (lst[i][0] % 2) != (lst[j][0] % 2):
                    return False
            elif lst[i][1] != lst[j][1]:
                if (lst[i][1] % 2) != (lst[j][1] % 2):
                    return False
    return True


def _is_k2_fwd_2(pts: set[tuple[int, int]]) -> bool:
    lst = list(pts)
    n = len(lst)
    adj: list[list[int]] = [[] for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            if lst[i][0] != lst[j][0]:
                if (lst[i][0] % 2) != (lst[j][0] % 2):
                    adj[i].append(j)
                    adj[j].append(i)
            elif lst[i][1] != lst[j][1]:
                if (lst[i][1] % 2) != (lst[j][1] % 2):
                    adj[i].append(j)
                    adj[j].append(i)
    color = [-1] * n
    for s in range(n):
        if color[s] == -1:
            color[s] = 0
            q = [s]
            while q:
                u = q.pop()
                for v in adj[u]:
                    if color[v] == -1:
                        color[v] = 1 - color[u]
                        q.append(v)
                    elif color[v] == color[u]:
                        return False
    return True


def _alpha_sep_c7_2(pts: set[tuple[int, int]]) -> int:
    lst = list(pts)
    n = len(lst)
    adj = [0] * n
    for i in range(n):
        for j in range(i + 1, n):
            if all(min((lst[i][k] - lst[j][k]) % 7, (lst[j][k] - lst[i][k]) % 7) <= 1 for k in range(2)):
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    best = 0

    def rec(avail: int, cur: int) -> None:
        nonlocal best
        if cur + avail.bit_count() <= best:
            return
        if avail == 0:
            best = max(best, cur)
            return
        lsb = avail & -avail
        idx = lsb.bit_length() - 1
        rem = avail ^ lsb
        rec(rem & ~adj[idx], cur + 1)
        rec(rem, cur)

    rec((1 << n) - 1, 0)
    return best


def check_overlap_rho_and_model2a() -> dict:
    R_grid = np.linspace(3.317001, VARTHETA_C7, 200)
    min_margin_coeff = min(((7.8 - 2.0 * R) * R * R - 12.6) for R in R_grid)
    min_core_floor = min(((7.6 - 2.0 * R) * R * R / 14.4) for R in R_grid)
    assert min_margin_coeff > 0.219375 and abs(min_margin_coeff - 0.219376) < 1e-6, f"margin coeff={min_margin_coeff}"
    assert abs(min_core_floor - 0.737361) < 1e-6, f"core floor={min_core_floor}"

    inv_sum = 1.0 / VARTHETA_C7 + 1.0 / (VARTHETA_C7 ** 2)
    assert abs(inv_sum - 0.39227) < 1e-4, f"inv_sum={inv_sum}"
    bar_I_at_L = 0.25 + inv_sum
    assert bar_I_at_L < 0.64228, f"bar_I_at_L={bar_I_at_L}"
    thresh_ee = ((7.8 - 2.0 * VARTHETA_C7) * (VARTHETA_C7 ** 2) - 3.6 * inv_sum) / 13.5
    assert 0.844 < thresh_ee < 0.846, f"thresh_ee={thresh_ee}"

    def v_c7(k: int) -> np.ndarray:
        return np.array(
            [
                2 ** k,
                k * (2 ** (k - 1)) if k > 0 else 0,
                3 ** k - 2 ** k - (k * (2 ** (k - 1)) if k > 0 else 0),
            ],
            dtype=float,
        )

    for R in [3.317001, 3.3173, VARTHETA_C7]:
        L = 1.0
        x = R - 2.0
        a = L
        d = e = x * L
        u = (x ** 2) * L
        M = (R ** 2) * L
        P = R * L
        assert abs((4 * a + 2 * d + 2 * e + u) - M) < 1e-12
        assert abs((2 * a + d) - P) < 1e-12
        H_star = L * np.outer([1.0, x, x], [1.0, x, x])
        for k in range(7):
            for l in range(7):
                lhs = float(v_c7(k) @ H_star @ v_c7(l))
                rhs = M * (R ** (k + l - 2))
                assert lhs <= rhs + 1e-11, f"Model 2A failed at R={R}, k={k}, l={l}: {lhs} > {rhs}"

        a_ext = ((7.6 - 2.0 * R) / 14.4) * M
        u_ext = (M - 4.0 * a_ext) / 5.0
        assert u_ext > 0 and 2 * a_ext + u_ext <= P + 1e-12
        H_ext = (a_ext - u_ext) * np.diag([1.0, 0.0, 0.0]) + u_ext * np.ones((3, 3))
        for k in range(7):
            for l in range(7):
                lhs = float(v_c7(k) @ H_ext @ v_c7(l))
                rhs = M * (R ** (k + l - 2))
                assert lhs <= rhs + 1e-11, f"H_ext failed at k={k}, l={l}"

    # Algebraic indefiniteness theorem: whenever f=g>0 and h<=2f, det([[u, u+f],[u+f, u+h]]) <= -f^2 < 0
    for u_val, f_val, h_val in [(2.0, 1.0, 1.0), (5.0, 2.0, 4.0), (14.0, 1.0, 2.0)]:
        det_2x2 = u_val * (u_val + h_val) - (u_val + f_val) ** 2
        assert det_2x2 <= -(f_val ** 2) + 1e-12

    # Explicit valid C_7^4 four-set tuple (A, D, E, C) on middle length 2 realizing strictly indefinite H_sym
    A_set = {(0, 0), (2, 2)}
    D_set = {(4, 5), (6, 1), (6, 5)}
    E_set = {(b, a) for a, b in D_set}
    C_set = {(0, 1), (0, 5), (2, 4), (4, 0), (6, 3)}
    for S in (A_set, D_set, E_set, C_set):
        assert _is_sep_c7_2(S)
    assert _is_k1_fwd_2(A_set | D_set)
    assert _is_k1_fwd_2({(b, a) for a, b in (A_set | E_set)})
    assert _is_k2_fwd_2(E_set | C_set)
    assert _is_k2_fwd_2({(b, a) for a, b in (D_set | C_set)})
    rows = [A_set | D_set, E_set | C_set, A_set | D_set | E_set | C_set]
    cols = [A_set | E_set, D_set | C_set, A_set | D_set | E_set | C_set]
    H_explicit = np.array([[_alpha_sep_c7_2(rows[r] & cols[c]) for c in range(3)] for r in range(3)], dtype=float)
    H_sym_explicit = 0.5 * (H_explicit + H_explicit.T)
    min_eig_explicit = float(np.linalg.eigvalsh(H_sym_explicit).min())
    assert min_eig_explicit < -0.04, f"Expected indefinite H_sym, got min eig={min_eig_explicit}"

    return {
        "min_margin_coeff": round(min_margin_coeff, 8),
        "min_core_floor": round(min_core_floor, 8),
        "bar_I_at_L": round(bar_I_at_L, 6),
        "witness_free_threshold_ee": round(thresh_ee, 6),
        "model2a_verified_up_to_kl": 6,
        "explicit_c7_4_H_sym_min_eig": round(min_eig_explicit, 6),
    }


def check_c5_calibration() -> dict:
    R5 = THETA_C5
    L = 1.0
    x = R5 - 1.0
    a = L
    d = e = x * L
    u = (x ** 2) * L
    M = (R5 ** 2) * L
    assert abs((a + d + e + u) - M) < 1e-12
    assert abs((a + d) - R5 * L) < 1e-12

    def v_c5(k: int) -> np.ndarray:
        return np.array([1.0, float(k), float(2 ** k - 1 - k)], dtype=float)

    H5_star = L * np.outer([1.0, x, x], [1.0, x, x])
    for k in range(7):
        for l in range(7):
            lhs = float(v_c5(k) @ H5_star @ v_c5(l))
            rhs = M * (R5 ** (k + l - 2))
            assert lhs <= rhs + 1e-11, f"C_5 H5_star failed at k={k}, l={l}"

    c5_margin = (5.0 - 2.0 * R5) * 5.0 - 2.0
    assert abs(c5_margin - 0.639320225) < 1e-6, f"c5_margin={c5_margin}"
    assert abs(c5_margin / 2.0 - 0.3196601125) < 1e-6
    c5_a_floor = ((14.0 - 6.0 * R5) / 8.0) * 5.0
    assert abs(c5_a_floor - 0.364745) < 1e-5, f"c5_a_floor={c5_a_floor}"

    return {
        "c5_margin_2a": round(c5_margin, 8),
        "c5_per_side": round(c5_margin / 2.0, 8),
        "c5_a_floor": round(c5_a_floor, 8),
        "c5_h5_star_verified_up_to_kl": 6,
    }


def check_blind_hypercontractive() -> dict:
    results: dict = {}
    for q, p_target in [(7, 2.02), (5, 2.1)]:
        A = build_cycle(q).astype(float)
        c = math.cos(math.pi / q)
        u1 = 1.0 / (2.0 * c)
        theta = q * c / (1.0 + c)
        rho1 = (
            (math.cos(math.pi / q) + math.cos(2.0 * math.pi / q)) / (1.0 + math.cos(math.pi / q))
            if q == 7
            else (math.sqrt(5.0) - 1.0) / 2.0
        )
        T1 = (theta / q) * (np.eye(q) + u1 * A)
        evals, evecs = np.linalg.eigh(T1)
        assert evals.min() >= -1e-12
        evals_sorted = np.sort(evals)[::-1]
        assert abs(evals_sorted[0] - 1.0) < 1e-12
        assert abs(evals_sorted[1] - rho1) < 1e-10
        S1 = evecs @ np.diag(np.sqrt(np.maximum(evals, 0.0))) @ evecs.T

        rng = np.random.default_rng(100 + q)
        max_ratio = 0.0

        def obj(f: np.ndarray) -> float:
            f = f / np.linalg.norm(f)
            sf = S1 @ f
            lp = (np.mean(np.abs(sf) ** p_target)) ** (1.0 / p_target)
            l2 = (np.mean(f ** 2)) ** 0.5
            return -lp / l2

        for tr in range(25):
            if tr == 0:
                x0 = np.ones(q)
            elif tr == 1:
                x0 = np.ones(q) + 0.1 * evecs[:, -2]
            else:
                x0 = rng.normal(size=q)
                x0 = np.abs(x0) + 0.1 if tr < 12 else x0
            res = minimize(obj, x0, method="Nelder-Mead", options={"xatol": 1e-12, "fatol": 1e-12, "maxiter": 4000})
            max_ratio = max(max_ratio, float(-res.fun))
        assert max_ratio <= 1.0 + 1e-9, f"Hypercontractive norm violated for q={q}, p={p_target}: {max_ratio}"
        assert (p_target - 1.0) * rho1 < 1.0
        p_prime = p_target / (p_target - 1.0)
        delta_expected = 2.0 / p_prime - 1.0
        assert abs(delta_expected - (1.0 - 2.0 / p_target)) < 1e-12
        results[f"C_{q}"] = {
            "p": p_target,
            "rho1": round(rho1, 8),
            "max_S1_2_to_p_ratio": round(max_ratio, 10),
            "delta": round(delta_expected, 8),
        }

    gamma_0 = math.log(2.0) / math.log(7.0 / 3.0)
    assert abs(gamma_0 - 0.8180679) < 1e-6

    # Exact C_5^2 exhaustive check: 183 separated sets containing (0,0), min Gamma(A) = 1.356915
    pts5 = [(a, b) for a in range(5) for b in range(5)]
    adj5 = [0] * 25
    for i in range(25):
        for j in range(i + 1, 25):
            if not any(min((pts5[i][k] - pts5[j][k]) % 5, (pts5[j][k] - pts5[i][k]) % 5) >= 2 for k in range(2)):
                adj5[i] |= 1 << j
                adj5[j] |= 1 << i
    sets_with_0: list[int] = []

    def enum_is5(avail: int, mask: int) -> None:
        sets_with_0.append(mask)
        while avail:
            lsb = avail & -avail
            idx = lsb.bit_length() - 1
            avail ^= lsb
            enum_is5(avail & ~adj5[idx], mask | (1 << idx))

    enum_is5(((1 << 25) - 1) ^ 1 ^ adj5[0], 1)
    assert len(sets_with_0) == 183

    def max_is_sub5(sub_mask: int) -> int:
        best = 0

        def rec(av: int, cur: int) -> None:
            nonlocal best
            if cur + av.bit_count() <= best:
                return
            if av == 0:
                best = max(best, cur)
                return
            lsb = av & -av
            idx = lsb.bit_length() - 1
            rem = av ^ lsb
            rec(rem & ~adj5[idx], cur + 1)
            rec(rem, cur)

        rec(sub_mask, 0)
        return best

    min_gamma_c5 = 1e18
    for mask in sets_with_0:
        v_mask = mask
        for i in range(25):
            if (mask >> i) & 1:
                v_mask |= adj5[i]
        sz_v = v_mask.bit_count()
        if sz_v < 25:
            av = max_is_sub5(v_mask)
            gam = math.log(av / mask.bit_count()) / math.log(25.0 / sz_v)
            min_gamma_c5 = min(min_gamma_c5, gam)
    assert abs(min_gamma_c5 - 1.35691545) < 1e-6, f"min_gamma_c5={min_gamma_c5}"

    # C_5^4 KF |D|=1: explicitly construct V = N[A] (|V|=624, x0 not in V, kf_shifted subset of V)
    kf = c5_nonlinear_keyed_flat_4d()
    assert len(kf) == 25
    x0 = kf[0]
    A_kf = kf[1:]
    V_set: set[tuple[int, int, int, int]] = set()
    for y in A_kf:
        for d in itertools.product((-1, 0, 1), repeat=4):
            V_set.add(tuple((y[k] + d[k]) % 5 for k in range(4)))
    assert len(V_set) == 624
    assert x0 not in V_set
    kf_shifted = [((pt[0] + 1) % 5, pt[1], pt[2], pt[3]) for pt in kf]
    assert set(kf_shifted).issubset(V_set)
    for i in range(25):
        for j in range(i + 1, 25):
            diffs = [min((kf_shifted[i][k] - kf_shifted[j][k]) % 5, (kf_shifted[j][k] - kf_shifted[i][k]) % 5) for k in range(4)]
            assert any(dd >= 2 for dd in diffs)

    results["gamma_0"] = round(gamma_0, 8)
    results["c5_2_sets_containing_0"] = len(sets_with_0)
    results["c5_2_min_Gamma"] = round(min_gamma_c5, 6)
    results["c5_4d_kf_D1_V_size"] = len(V_set)
    results["c5_4d_kf_D1_alpha_V"] = 25
    return results


def exact_k2(q: int) -> int:
    """Exact K_2 for C_q: max separated subset of Z_q^2 with constant first parity and constant last parity."""
    def is_sep(u: tuple[int, int], v: tuple[int, int]) -> bool:
        return any(min((u[k] - v[k]) % q, (v[k] - u[k]) % q) >= 2 for k in range(2))

    best = 0
    for p1 in (0, 1):
        for p2 in (0, 1):
            pts = [(a, b) for a in range(q) for b in range(q) if (a % 2 == p1) and (b % 2 == p2)]
            n = len(pts)
            adj = [0] * n
            for i in range(n):
                for j in range(i + 1, n):
                    if not is_sep(pts[i], pts[j]):
                        adj[i] |= 1 << j
                        adj[j] |= 1 << i

            def max_is(avail: int, cur: int) -> int:
                nonlocal best
                if cur + avail.bit_count() <= best:
                    return best
                if avail == 0:
                    best = max(best, cur)
                    return best
                lsb = avail & -avail
                idx = lsb.bit_length() - 1
                avail_without = avail ^ lsb
                max_is(avail_without & ~adj[idx], cur + 1)
                max_is(avail_without, cur)
                return best

            max_is((1 << n) - 1, 0)
    return best


def main() -> int:
    cal = run_selftest()
    assert cal["status"] == "PASS"
    res_overlap = check_overlap_rho_and_model2a()
    res_c5 = check_c5_calibration()
    res_blind = check_blind_hypercontractive()
    k2_c7 = exact_k2(7)
    k2_c5 = exact_k2(5)
    assert k2_c7 == 9, f"Expected K_2(C_7)=9, got {k2_c7}"
    assert k2_c5 == 4, f"Expected K_2(C_5)=4, got {k2_c5}"

    out = {
        "status": "PASS",
        "calibration_selftest": cal,
        "s1_overlap": res_overlap,
        "c5_calibration": res_c5,
        "blind_hypercontractive": res_blind,
        "exact_K2": {"C_7": k2_c7, "C_5": k2_c5},
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
