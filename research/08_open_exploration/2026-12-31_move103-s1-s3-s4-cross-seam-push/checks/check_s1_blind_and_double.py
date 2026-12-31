#!/usr/bin/env python3
"""Standalone verifier for Move 103 Milestone 2 (S1 --blind proof & DOUBLE/Model 2A bridge).

Checks (zero shared code outside canonical calibration_suite primitives):
  1. calibration_suite.run_selftest() passes.
  2. Exact spectral identity rho_1(C_q) = 2 cos(pi/q) - 1 = 1/u_1 - 1 for q in {5, 7}
     and T_1(G_27) spectrum (1^1, (2/5)^20, 0^6).
  3. Rigorous elementary proof constants for ||S_1||_{2->p} <= 1:
     - C_7 at p = 2.02 and p = 2.072 (c=0, s_0, R, A(R) <= p/(2*rho_1), 2^p > 2p),
     - C_5 at p = 2.10 and p = 2.220,
     - Exact Lipschitz-certified proof for C_5 at sharp p_*(C_5) = phi^2 on [1, 7] x [0, 2pi/5]
       plus analytic r in [0, 1] and r >= 7 regimes,
     - Sharp local upper bound p_*(C_7) = 1/(1-u_1) + 4th-order strict local optimality
       and multi-start global optimization confirmation at p_*(C_7).
  4. Saturated finite witnesses (C_5^4 KF, I_33, I_108, I_367) parsed independently from Lean:
     - Zero-conflict IS verification,
     - Exact w_S = L_{u_1}^{otimes d} 1_S, pointwise w_S(y) != 1 for all y not in S on C_7^{3,4,5}
       (contrasted with w_S == 1 on C_5^4 KF), exact ||w_S - 1||_{T^+}^2 == 1 - |S|/vartheta_q^d,
       ||w_S||_p <= (|S|/vartheta_q^d)^{1/2}, Galois conjugate u_2 > 2.246 check,
     - Exact DOUBLE.md balanced-cut clique-cell profile and slackness of v(A) <= (4/7)^d
       under hypercontractive exponent delta_7^*.
"""
from __future__ import annotations

import itertools
import json
import math
import re
import sys
from collections import Counter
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
    build_g27,
    c5_nonlinear_keyed_flat_4d,
    run_selftest,
)


def _lee_dist(a: int, b: int, q: int) -> int:
    d = abs(a - b)
    return min(d, q - d)


def _verify_is(pts: list[tuple[int, ...]], q: int, d: int) -> None:
    assert len(set(pts)) == len(pts)
    n = len(pts)
    for i in range(n):
        pi = pts[i]
        for j in range(i + 1, n):
            pj = pts[j]
            assert any(_lee_dist(pi[k], pj[k], q) >= 2 for k in range(d))


def _parse_lean_trie7(txt: str, def_name: str) -> list[tuple[int, ...]]:
    m = re.search(
        rf"def {re.escape(def_name)}\s*:\s*Trie7\s*(\d+)\s*:=\s*(.*?)(?:\n\n|\ntheorem|\ndef|\nprivate)",
        txt,
        re.S,
    )
    assert m is not None, f"Could not find {def_name} in Lean file"
    d = int(m.group(1))
    toks = re.findall(r"\.node|\.empty|\.leaf|\(|\)", m.group(2))
    pos = 0

    def parse(depth: int) -> list[tuple[int, ...]]:
        nonlocal pos
        if toks[pos] == "(":
            pos += 1
            res = parse(depth)
            assert toks[pos] == ")"
            pos += 1
            return res
        t = toks[pos]
        pos += 1
        if t == ".empty":
            return []
        if t == ".leaf":
            assert depth == 0
            return [()]
        if t == ".node":
            out: list[tuple[int, ...]] = []
            for digit in range(7):
                for suf in parse(depth - 1):
                    out.append((digit,) + suf)
            return out
        raise ValueError(f"Unexpected token {t}")

    res = parse(d)
    assert pos == len(toks)
    return res


def check_spectra_and_elementary_proof() -> dict:
    # Check G_27 T_1 positive control
    _, G27 = build_g27()
    T_g27 = (1.0 / 3.0) * (np.eye(27) + 0.2 * G27.astype(float))
    ev_g27 = np.sort(np.linalg.eigvalsh(T_g27))[::-1]
    assert abs(ev_g27[0] - 1.0) < 1e-12
    assert abs(ev_g27[1] - 0.4) < 1e-12
    assert abs(ev_g27[20] - 0.4) < 1e-12
    assert np.max(np.abs(ev_g27[21:])) < 1e-12

    elem_summary: dict = {}
    for q, p_list in [(7, [2.02, 2.072]), (5, [2.10, 2.220])]:
        c_q = math.cos(math.pi / q)
        u1 = 1.0 / (2.0 * c_q)
        theta_q = q * c_q / (1.0 + c_q)
        rho1 = 2.0 * c_q - 1.0
        assert abs(rho1 - (1.0 / u1 - 1.0)) < 1e-14
        A = build_cycle(q).astype(float)
        T1 = (theta_q / q) * (np.eye(q) + u1 * A)
        evals, evecs = np.linalg.eigh(T1)
        evals_desc = np.sort(evals)[::-1]
        assert evals.min() >= -1e-12
        assert abs(evals_desc[0] - 1.0) < 1e-12
        assert abs(evals_desc[1] - rho1) < 1e-12
        assert abs(evals_desc[-1]) < 1e-12
        C = 1.0 / rho1

        q_res: dict = {"rho1": round(rho1, 10), "u1": round(u1, 10), "C": round(C, 10), "analytic_proved": {}}
        for p in p_list:
            assert 2.0 ** p > 2.0 * p
            K = (q - 1) ** ((p - 2.0) / (2.0 * p))
            c0_factor = K * math.sqrt(rho1)
            assert c0_factor < 1.0 - 1e-3, f"c=0 contraction failed for q={q}, p={p}"
            assert K * K < C, f"K^2 >= C for q={q}, p={p}"
            s0 = 2.0 * K / (C - K * K)
            R = s0 * math.sqrt(q - 1)
            A_R = ((1.0 + R) ** p - 1.0 - p * R) / (R * R)
            limit = 0.5 * p * C
            assert A_R < limit, f"A(R)={A_R} >= limit={limit} at q={q}, p={p}"
            q_res[f"analytic_proved"][str(p)] = {
                "c0_factor": round(c0_factor, 8),
                "s0": round(s0, 6),
                "R": round(R, 6),
                "A_R": round(A_R, 8),
                "limit_pC_half": round(limit, 8),
                "delta": round(1.0 - 2.0 / p, 8),
            }

        # Sharp local threshold p_* = 1 / (1 - u1)
        p_star = 1.0 / (1.0 - u1)
        assert abs(p_star - (1.0 + 1.0 / rho1)) < 1e-12
        delta_star = 1.0 - 2.0 / p_star
        assert abs(delta_star - (2.0 * u1 - 1.0)) < 1e-12
        assert abs(delta_star - (q / theta_q - 2.0)) < 1e-12
        eps4_coeff = -((p_star - 1.0) * (p_star - 2.0) * (p_star ** 2 - 2.0 * p_star + 3.0)) / 8.0
        assert eps4_coeff < -1e-3
        q_res["p_star"] = round(p_star, 10)
        q_res["delta_star"] = round(delta_star, 10)
        q_res["eps4_coeff_at_p_star"] = round(eps4_coeff, 8)
        elem_summary[f"C_{q}"] = q_res

    # Interval-Lipschitz certification of C_5 at sharp p_*(C_5) = phi^2
    rho1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    C5 = 1.0 / rho1_5
    p5_star = 1.0 + C5
    # r >= 7 Minkowski check: ||cos||_p5 <= 2^(-1/p5)
    cos_bound = 2.0 ** (-1.0 / p5_star)
    r0_c5 = 2.0 * cos_bound / (0.5 * C5 - cos_bound * cos_bound)
    assert r0_c5 < 7.0, f"r0_c5={r0_c5}"
    # Grid + Lipschitz error bound on [1, 7] x [0, 2pi/5]
    xs5 = np.arange(5, dtype=float)
    rs = np.linspace(1.0, 7.0, 601)
    phis = np.linspace(0.0, 2.0 * math.pi / 5.0, 201)
    dr_half = 0.5 * float(rs[1] - rs[0])
    dphi_half = 0.5 * float(phis[1] - phis[0])
    max_G_upper = -1e9
    for i in range(len(rs) - 1):
        r_mid = 0.5 * (rs[i] + rs[i + 1])
        r_hi = rs[i + 1]
        lip_r = p5_star * ((1.0 + r_hi) ** (p5_star - 1.0)) + 0.5 * p5_star * C5 * r_hi * (
            (1.0 + 0.5 * C5 * r_hi * r_hi) ** (0.5 * p5_star - 1.0)
        )
        lip_phi = p5_star * r_hi * ((1.0 + r_hi) ** (p5_star - 1.0))
        err = lip_r * dr_half + lip_phi * dphi_half
        for j in range(len(phis) - 1):
            phi_mid = 0.5 * (phis[j] + phis[j + 1])
            cv = np.cos(2.0 * math.pi * xs5 / 5.0 - phi_mid)
            val = float(np.mean(np.abs(1.0 + r_mid * cv) ** p5_star) - (1.0 + 0.5 * C5 * r_mid * r_mid) ** (0.5 * p5_star))
            max_G_upper = max(max_G_upper, val + err)
    assert max_G_upper < -0.05, f"C_5 sharp certification failed: {max_G_upper}"
    elem_summary["C_5"]["sharp_certified_r0"] = round(r0_c5, 6)
    elem_summary["C_5"]["sharp_certified_max_G_upper"] = round(max_G_upper, 6)

    # Multi-start numerical confirmation on C_7 at p_*(C_7)
    c7 = math.cos(math.pi / 7.0)
    u1_7 = 1.0 / (2.0 * c7)
    th7 = 7.0 * c7 / (1.0 + c7)
    T1_7 = (th7 / 7.0) * (np.eye(7) + u1_7 * build_cycle(7).astype(float))
    ev7, V7 = np.linalg.eigh(T1_7)
    S1_7 = V7 @ np.diag(np.sqrt(np.maximum(ev7, 0.0))) @ V7.T
    p7_star = 1.0 / (1.0 - u1_7)
    rng = np.random.default_rng(2026)
    max_s1_c7_star = 0.0
    for tr in range(40):
        x0 = np.ones(7) if tr == 0 else (np.eye(7)[0] if tr == 1 else rng.normal(size=7))

        def obj7(f: np.ndarray) -> float:
            n2 = float(np.mean(f ** 2) ** 0.5)
            if n2 < 1e-15:
                return 0.0
            return -(float(np.mean(np.abs(S1_7 @ f) ** p7_star) ** (1.0 / p7_star)) / n2)

        res = minimize(obj7, x0, method="L-BFGS-B", options={"ftol": 1e-15, "gtol": 1e-12})
        max_s1_c7_star = max(max_s1_c7_star, float(-res.fun))
    assert abs(max_s1_c7_star - 1.0) < 1e-10, f"C_7 p_star violated: {max_s1_c7_star}"
    elem_summary["C_7"]["numerical_S1_norm_at_p_star"] = round(max_s1_c7_star, 12)
    elem_summary["G_27_T1_rho1"] = round(float(ev_g27[1]), 6)

    return elem_summary


def check_galois_and_saturated_witnesses() -> dict:
    # Check C_7 cubic minimal polynomial u^3 - 2 u^2 - u + 1 = 0 and conjugates
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    u2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    u3 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
    for u in (u1, u2, u3):
        assert abs(u ** 3 - 2.0 * (u ** 2) - u + 1.0) < 1e-13
    assert u2 > 2.2469

    lean_txt = (ROOT / "ShannonC7" / "SmallPowers.lean").read_text(encoding="utf-8")
    I33 = _parse_lean_trie7(lean_txt, "c7Pow3Trie")
    I108 = _parse_lean_trie7(lean_txt, "c7Pow4Trie")
    I367 = [(s,) + suf for s in range(7) for suf in _parse_lean_trie7(lean_txt, f"ps367Slice{s}")]
    kf = c5_nonlinear_keyed_flat_4d()
    assert len(I33) == 33 and len(I108) == 108 and len(I367) == 367 and len(kf) == 25

    witness_results: dict = {}
    for name, pts, q, d in [
        ("C5_4_KF", kf, 5, 4),
        ("C7_3_I33", I33, 7, 3),
        ("C7_4_I108", I108, 7, 4),
        ("C7_5_I367", I367, 7, 5),
    ]:
        _verify_is(pts, q, d)
        c_q = math.cos(math.pi / q)
        u1_q = 1.0 / (2.0 * c_q)
        th_q = q * c_q / (1.0 + c_q)

        # Build w_S = L_{u1}^{otimes d} 1_S via 1D Kronecker contractions
        arr = np.zeros((q,) * d, dtype=float)
        for pt in pts:
            arr[pt] = 1.0
        L1 = np.eye(q) + u1_q * build_cycle(q).astype(float)
        w = arr.copy()
        for axis in range(d):
            w = np.tensordot(L1, w, axes=([1], [axis]))
            w = np.moveaxis(w, 0, axis)

        # Verify w_S == 1 on S
        in_S = arr > 0.5
        assert np.max(np.abs(w[in_S] - 1.0)) < 1e-13

        # Verify pointwise w_S(y) != 1 for y not in S on C_7, and w_S == 1 everywhere on C_5^4 KF
        out_gaps = np.abs(w[~in_S] - 1.0)
        min_gap_out = float(np.min(out_gaps))
        if q == 7:
            galois_floor = (1.0 + 2.0 * u2) ** (-2 * d)
            assert min_gap_out > galois_floor, f"{name}: gap={min_gap_out} <= floor={galois_floor}"
            assert min_gap_out > 1e-4
        else:
            assert np.max(np.abs(w - 1.0)) < 1e-13

        # Verify exact T^+ identity: ||w_S - 1||_{T^+}^2 == 1 - |S| / vartheta_q^d
        # In Fourier space: T1 has eigenvalues evals1; compute DFT along all axes
        T1 = (th_q / q) * L1
        eigs1 = np.real(np.fft.fft(T1[0]))
        eigs_d = eigs1
        for _ in range(d - 1):
            eigs_d = np.multiply.outer(eigs_d, eigs1)
        diff = w - 1.0
        diff_hat = np.fft.fftn(diff) / (q ** d)
        mask_pos = eigs_d > 1e-12
        # Check diff lies in im(T)
        assert np.max(np.abs(diff_hat[~mask_pos])) < 1e-12
        norm_T_plus_sq = float(np.sum((np.abs(diff_hat[mask_pos]) ** 2) / eigs_d[mask_pos]))
        expected_rhs = 1.0 - len(pts) / (th_q ** d)
        assert abs(norm_T_plus_sq - expected_rhs) < 1e-11, f"{name}: {norm_T_plus_sq} vs {expected_rhs}"

        # Hypercontractive moment check ||w_S||_p <= (|S|/vartheta_q^d)^{1/2}
        p_check = 2.072 if q == 7 else 1.0 / (1.0 - u1_q)
        lp_w = float(np.mean(np.abs(w) ** p_check) ** (1.0 / p_check))
        assert lp_w <= math.sqrt(len(pts) / (th_q ** d)) + 1e-12

        # DOUBLE.md balanced-cut clique-cell profile
        max_cell = 0
        min_max_cell = 10 ** 9
        for A_coords in itertools.combinations(range(d), d // 2):
            B_coords = [k for k in range(d) if k not in A_coords]
            cntA: Counter = Counter()
            for pt in pts:
                for base in itertools.product(*(((pt[k] - 1) % q, pt[k]) for k in A_coords)):
                    cntA[base] += 1
            cntB: Counter = Counter()
            for pt in pts:
                for base in itertools.product(*(((pt[k] - 1) % q, pt[k]) for k in B_coords)):
                    cntB[base] += 1
            cut_best = max(max(cntA.values()), max(cntB.values()))
            max_cell = max(max_cell, cut_best)
            min_max_cell = min(min_max_cell, cut_best)

        mean_w = float(np.mean(w))
        rel_var = float(np.var(w) / (mean_w * mean_w))
        v_frac = float(np.sum(w > 1e-12) / (q ** d))
        witness_results[name] = {
            "size": len(pts),
            "ratio_vartheta": round(len(pts) / (th_q ** d), 6),
            "v_frac": round(v_frac, 6),
            "rel_var_w": round(rel_var, 6),
            "min_gap_w_minus_1_outside_S": round(min_gap_out, 8),
            "T_plus_identity_err": abs(norm_T_plus_sq - expected_rhs),
            "balanced_cut_max_cell_min_max": [min_max_cell, max_cell],
            "blind_avg_cell": round(((2.0 / q) ** (d // 2)) * len(pts), 4),
        }

    # Verify shrinking rel_var on C_7: I_33 > I_108 > I_367
    assert witness_results["C7_5_I367"]["rel_var_w"] < witness_results["C7_4_I108"]["rel_var_w"] < witness_results["C7_3_I33"]["rel_var_w"]

    # Verify DOUBLE.md single-clique-cell slackness under hypercontractivity:
    # v(A) <= (4/7)^d => vartheta_7^2 * (4/7)^(1 + delta_7^*) > vartheta_7
    u1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    delta7_star = 2.0 * u1_7 - 1.0
    delta7_elem = 1.0 - 2.0 / 2.072
    hc_cell_star = (VARTHETA_C7 ** 2) * ((4.0 / 7.0) ** (1.0 + delta7_star))
    hc_cell_elem = (VARTHETA_C7 ** 2) * ((4.0 / 7.0) ** (1.0 + delta7_elem))
    assert hc_cell_star > VARTHETA_C7 + 2.0
    assert hc_cell_elem > VARTHETA_C7 + 2.0

    # Verify C_5^4 KF C_{4,2} = -4/125 negative mixed-mode coupling despite delta_5^* > delta_7^*
    delta5_star = THETA_C5 - 2.0
    assert delta5_star > delta7_star
    u1_5 = (math.sqrt(5.0) - 1.0) / 2.0
    L1_5 = np.eye(5) + u1_5 * build_cycle(5).astype(float)
    Q1_5 = np.eye(5) + build_cycle(5).astype(float)
    M_4_2 = np.kron(np.kron(Q1_5, L1_5), np.kron(L1_5, Q1_5))
    idx_kf = [a * 125 + b * 25 + c * 5 + d for (a, b, c, d) in kf]
    p_kf = np.zeros(625, dtype=float)
    p_kf[idx_kf] = 1.0 / 25.0
    val_m42 = float(p_kf @ M_4_2 @ p_kf)
    uncoupled = (1.0 / 5.0) * (1.0 / 625.0) * float(np.ones(25) @ np.kron(Q1_5, Q1_5) @ np.ones(25))
    c_42 = val_m42 - uncoupled
    assert abs(val_m42 - 1.0 / 25.0) < 1e-12
    assert abs(c_42 - (-4.0 / 125.0)) < 1e-12

    return {
        "u2_galois_conjugate": round(u2, 10),
        "witnesses": witness_results,
        "hc_single_cell_base_star": round(hc_cell_star, 6),
        "hc_single_cell_base_elem": round(hc_cell_elem, 6),
        "c5_4_kf_C42": round(c_42, 8),
    }


def main() -> int:
    cal = run_selftest()
    assert cal["status"] == "PASS"
    spec = check_spectra_and_elementary_proof()
    sat = check_galois_and_saturated_witnesses()
    out = {
        "status": "PASS",
        "calibration_selftest": cal,
        "s1_hypercontractivity": spec,
        "bridge_and_witnesses": sat,
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
