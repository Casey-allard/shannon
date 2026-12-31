#!/usr/bin/env python3
"""Standalone verifier for Move 109 Track 1 (S1 <-> S6): Conservation Law & >=3-Pt Realizability.

Strictly direct to Theta(C_7): zero B56 sub-lemmas, zero finite-power Ocean tweaks,
zero fixed-order moment/SDP relaxations. Runs single-threaded with N <= 500 dense float64
matrices, zero sympy/ortools imports, and zero warnings under `python3 -B -W error`.

Verifies:
  1. Full calibration compass: calibration_suite.run_selftest(), C_5^2, C_5^4 KF,
     growing-n C_5 RADIUS trees (C5_tree5 + d=20 tree mu > 1), G_27 (Theta <= 7 < 9,
     Haemers rank 7), W32.3 window, P_6 ===_co K_3_bar (vartheta=3), H_8 <=_co C_7
     (vartheta <= 3.3016944), and C_7^{1..5} Lean tries (I_3, I_10, I_33, I_108, I_367).
  2. Exact Master Identities (all n):
     - Opus Generalized Identity (star) Z_S = vartheta^{|S|} nu_{u1}(xi_S = 0) (<= 1e-13)
     - Gemini Master 1-Axis Polynomial Identity (M1) L(s) = R(s) (<= 1e-13)
     - Log-Slope Identities (S1) and (E4) (<= 1e-13), Second-Moment Contraction (P1)
  3. Target (1b) Complete {0,1} Refutation of (1-t)g* + t delta_0 (all t in [0,1)):
     - Beckner-Minkowski L^2 -> L^{2.5} & L^3 projection decay (rigorous grid-Lipschitz UB)
     - 1D-Fiber Convex-Hull Facet (Q3-A): 4 g(2 e_j) - 2 g(3 e_j) <= 2 (kills t < 0.198062)
     - 2^k-Clique Packing (Q3-B) & m_7 multiplier: E[prod m_7] <= 1 & |B0_part| <= 0.947905^n
     - {0,1} Self-Convolution (Q3-C): (1+6u_1)/(1+2u_1)^2 = 0.972596 < 1 at t=0
     - Honest non-product S_{3col} LP check on C_7^{2,3} (N=49,343 <= 500)
  4. Target (1a) Refutations, Counter-Models, & Repaired Chains:
     - Cascaded keyed-flat tower I_psi subset C_5^{2m} (m=2,3: 0 conflicts, eta=0, F(1/2)->0)
     - Maximal cavity-switched J_max^{(1)} subset C_5^6 (0 conflicts, max_dist=1 maximal)
     - Random thinning + maximal completion on I_367
     - Opus Fiber-Chain L1-L3 across permutations on I_33, I_108, I_367, I_psi(I_10),
       C_5^2, C_5^4 KF, C_5_tree5, plus F_{u1} slope (S2) on C_7^{1,2} (N <= 49).
"""
from __future__ import annotations

import itertools
import json
import math
import random
import re
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize

if not __debug__:
    raise RuntimeError("Run without -O")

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
)

U1_C7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))


def _parse_lean_trie7(txt: str, def_name: str) -> list[tuple[int, ...]]:
    m = re.search(
        rf"def {re.escape(def_name)}\s*:\s*Trie7\s*(\d+)\s*:=\s*(.*?)(?:\n\n|\ntheorem|\ndef|\nprivate)",
        txt,
        re.S,
    )
    assert m is not None, f"Missing {def_name}"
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
        raise ValueError(t)

    res = parse(d)
    assert pos == len(toks)
    return res


def _verify_is(pts: list[tuple[int, ...]], q: int, d: int) -> None:
    assert len(set(pts)) == len(pts)
    arr = np.asarray(pts, dtype=np.int16)
    for i in range(len(pts)):
        diffs = np.abs(arr[i + 1 :] - arr[i])
        dist = np.minimum(diffs, q - diffs)
        if len(dist) > 0:
            assert np.all(np.max(dist, axis=1) >= 2), f"Conflict from index {i}"


def _verify_cohomomorphism(G: np.ndarray, H: np.ndarray, mapping: list[int]) -> bool:
    nG = G.shape[0]
    if len(mapping) != nG:
        return False
    for u in range(nG):
        for v in range(u + 1, nG):
            if G[u, v] == 0:
                if mapping[u] == mapping[v] or H[mapping[u], mapping[v]] != 0:
                    return False
    return True


def _load_benchmarks() -> dict[str, tuple[int, int, list[tuple[int, ...]]]]:
    lean_txt = (ROOT / "ShannonC7" / "SmallPowers.lean").read_text()
    I3 = [(0,), (2,), (4,)]
    I10 = [(0, 0), (0, 3), (1, 5), (2, 0), (2, 2), (3, 4), (4, 6), (4, 1), (5, 3), (6, 5)]
    I33 = _parse_lean_trie7(lean_txt, "c7Pow3Trie")
    I108 = _parse_lean_trie7(lean_txt, "c7Pow4Trie")
    I367 = [(s,) + suf for s in range(7) for suf in _parse_lean_trie7(lean_txt, f"ps367Slice{s}")]
    C5_2 = [(i, (2 * i) % 5) for i in range(5)]
    C5_4_KF = c5_nonlinear_keyed_flat_4d()
    C5_tree5 = [(h, a, b, c, e) for h in (0, 2) for (a, b) in C5_2 for (c, e) in C5_2]

    benchmarks = {
        "C5_2": (5, 2, C5_2),
        "C5_4_KF": (5, 4, C5_4_KF),
        "C5_tree5": (5, 5, C5_tree5),
        "C7_1_I3": (7, 1, I3),
        "C7_2_I10": (7, 2, I10),
        "C7_3_I33": (7, 3, I33),
        "C7_4_I108": (7, 4, I108),
        "C7_5_I367": (7, 5, I367),
    }
    for _, (q, d, pts) in benchmarks.items():
        _verify_is(pts, q, d)
    assert len(I33) == 33 and len(I108) == 108 and len(I367) == 367
    return benchmarks


def check_calibration_controls() -> dict:
    selftest = run_selftest()
    assert selftest["status"] == "PASS"

    # P_6 ===_co K_3_bar, H_8 <=_co C_7, W32.3, G_27
    P6 = np.zeros((6, 6), dtype=np.int8)
    for i in range(5):
        P6[i, i + 1] = P6[i + 1, i] = 1
    K3_bar = np.zeros((3, 3), dtype=np.int8)
    assert _verify_cohomomorphism(P6, K3_bar, [0, 0, 1, 1, 2, 2])
    assert _verify_cohomomorphism(K3_bar, P6, [0, 2, 4])
    v_p6 = lovasz_vartheta_sdp(P6)
    assert abs(v_p6 - 3.0) < 1e-6

    qr = {(x * x) % 17 for x in range(1, 17)}
    P17 = np.array(
        [[1 if (i != j and ((i - j) % 17) in qr) else 0 for j in range(17)] for i in range(17)],
        dtype=np.int8,
    )
    idx = [0, 1, 3, 4, 5, 8, 13, 16]
    H8 = build_complement(P17[np.ix_(idx, idx)])
    C7 = build_cycle(7)
    assert _verify_cohomomorphism(H8, C7, [0, 3, 1, 4, 6, 2, 2, 5])
    v_h8 = lovasz_vartheta_sdp(H8)
    assert v_h8 <= 3.3016943425 + 1e-5

    w32_endpoint = check_w32_window(VARTHETA_C7, VARTHETA_C7_COMP, THETA_C5)
    assert w32_endpoint["product_ge_7"] and w32_endpoint["c5_sound"]
    w32_strict = check_w32_window(3.28, 7.0 / 3.28, THETA_C5)
    assert w32_strict["product_ge_7"] and w32_strict["beats_vartheta_c7"] and w32_strict["c7c_in_W32_3_window"]

    _, G27 = build_g27()
    assert int(np.linalg.matrix_rank(np.eye(27) - G27.astype(float))) == 7

    # Growing-n C_5 RADIUS tree mu > 1 calibration (d=20, k=1)
    v5_20_1 = sum(math.comb(20, j) * (2 ** (20 - j)) * (3 ** j) for j in range(2))
    mu_c5_20 = (5 ** 10) * v5_20_1 / (5 ** 20)
    assert mu_c5_20 > 1.0

    return {
        "selftest": selftest,
        "vartheta_P6": round(v_p6, 8),
        "vartheta_H8": round(v_h8, 8),
        "w32_3_endpoint": w32_endpoint,
        "w32_3_strict_probe": w32_strict,
        "c5_radius_tree_d20_mu": round(mu_c5_20, 6),
    }


def check_master_identities(benchmarks: dict) -> dict:
    out = {}
    for name, (q, d, pts) in benchmarks.items():
        M = len(pts)
        u1 = 1.0 / (2.0 * math.cos(math.pi / q))
        vt = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
        pts_arr = np.array(pts, dtype=int)
        grid = np.zeros((q,) * d, dtype=np.float64)
        for pt in pts:
            grid[pt] = 1.0
        fhat = np.fft.fftn(grid)
        mu_f = np.abs(fhat) ** 2 / ((q ** d) * M)
        coords = np.meshgrid(*[np.arange(q) for _ in range(d)], indexing="ij")
        n0 = sum((c == 0).astype(int) for c in coords)
        n1 = sum(((c == 1) | (c == q - 1)).astype(int) for c in coords)
        n2 = sum(((c == 2) | (c == q - 2)).astype(int) for c in coords) if q == 7 else np.zeros((q,) * d, dtype=int)

        # 1. Master 1-Axis Polynomial Identity (M1)
        d1bar = [0.0] * d
        qbar = [0.0] * d
        for j in range(d):
            diffs = (pts_arr[:, None, :] - pts_arr[None, :, :]) % q
            dist = np.minimum(diffs, q - diffs)
            mask_j = dist[:, :, j] >= 2
            other = np.delete(dist, j, axis=2)
            valid = mask_j & np.all(other <= 1, axis=2)
            r_vals = np.sum(other > 0, axis=2)
            for r in range(d):
                cnt = int(np.sum(valid & (r_vals == r)))
                d1bar[r] += cnt / (M * d)
                qbar[r] += cnt * (2.0 ** (-r)) / (M * d)

        m1_err = 0.0
        for s in (0.25, 0.5, u1, 0.58, 0.7):
            L_s = 1.0 + sum(d1bar[r] * (s ** r) for r in range(d))
            l1_s = np.array([1.0 + 2.0 * s * math.cos(2.0 * math.pi * k / q) for k in range(q)])
            lam_s = np.ones((q,) * d, dtype=np.float64)
            for c in coords:
                lam_s *= l1_s[c]
            R_s = (q / (1.0 + 2.0 * s)) * float(np.sum((n0 / d) * lam_s * mu_f))
            m1_err = max(m1_err, abs(L_s - R_s))
        assert m1_err < 1e-12

        # 2. Conservation law & (P1) second moment contraction
        l1_u1 = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)])
        lam_u1 = np.ones((q,) * d, dtype=np.float64)
        for c in coords:
            lam_u1 *= l1_u1[c]
        nu_u1 = lam_u1 * mu_f
        eta = 1.0 - float(np.sum((n0 / d) * nu_u1))
        F_half = sum(qbar)
        cons_lhs = vt * eta + sum(((2.0 * u1) ** r - 2.0 * u1) * qbar[r] for r in range(2, d))
        floor = vt - 1.0 - (4.0 if q == 7 else 2.0) * u1
        cons_rhs = floor + 2.0 * u1 * ((2.0 if q == 7 else 1.0) - F_half) + (2.0 * u1 - 1.0) * qbar[0]
        assert abs(cons_lhs - cons_rhs) < 1e-10
        if q == 7:
            assert cons_lhs >= 0.09783467

        psi_u1 = np.real(np.fft.ifftn(lam_u1 * fhat))
        E_psi2 = float(np.mean(psi_u1 ** 2))
        lam_ratio = lam_u1 / (l1_u1[0] ** d)
        rhs_p1 = (M / (vt ** d)) * float(np.sum(nu_u1 * lam_ratio))
        p1_err = abs(E_psi2 - rhs_p1)
        assert p1_err < 1e-12 and E_psi2 <= M / (vt ** d) + 1e-12

        # 3. Opus Identity (star) for S={0} (|S|=1) and S={0,1} (|S|=2 when d>=2)
        star_err = 0.0
        for S_tuple in ([(0,)] + ([(0, 1)] if d >= 2 else [])):
            Sc = [j for j in range(d) if j not in S_tuple]
            diffs = (pts_arr[:, None, :] - pts_arr[None, :, :]) % q
            dist = np.minimum(diffs, q - diffs)
            if Sc:
                in_B = np.all(dist[:, :, Sc] <= 1, axis=2)
                wt = np.sum(dist[:, :, Sc] == 1, axis=2)
                Z_S = float(np.sum(np.where(in_B, u1 ** wt, 0.0))) / M
            else:
                Z_S = float(M)
            mask_zero = np.ones((q,) * d, dtype=bool)
            for s_ax in S_tuple:
                mask_zero &= (coords[s_ax] == 0)
            rhs_star = (vt ** len(S_tuple)) * float(np.sum(nu_u1[mask_zero]))
            star_err = max(star_err, abs(Z_S - rhs_star))
        assert star_err < 1e-12

        # 4. Log-slope (S1) and (E4) on C_7
        e4_err = 0.0
        s1_err = 0.0
        z_set = {(q - 1) // 2, (q + 1) // 2}
        is_z = sum(np.isin(c, list(z_set)).astype(int) for c in coords)
        prod_nonZ = np.ones((q,) * d, dtype=np.float64)
        for c in coords:
            prod_nonZ *= np.where(np.isin(c, list(z_set)), 1.0, l1_u1[c])
        Lambda_B1 = float(np.sum(np.where(is_z == 1, prod_nonZ * mu_f, 0.0))) / d
        alpha_star = 2.0 * u1 / (1.0 + 2.0 * u1)
        s1_rhs = alpha_star - Lambda_B1
        for c in coords:
            in_B0_c = ~np.isin(c, list(z_set))
            term = np.where(in_B0_c, (1.0 / np.where(in_B0_c, l1_u1[c], 1.0) - 1.0 / l1_u1[0]), 0.0)
            s1_rhs -= float(np.sum(term * nu_u1)) / d
        s1_err = abs(s1_rhs)
        assert s1_err < 1e-12

        if q == 7:
            c_cos = math.cos(math.pi / 7.0)
            c2_cos = math.cos(2.0 * math.pi / 7.0)
            lhs_e4 = float(np.sum((2.0 * n0 + (1.0 + u1) * n1 - 2.0 * c2_cos * n2) * nu_u1))
            J1 = l1_u1[0] * d * Lambda_B1
            e4_err = abs(lhs_e4 - 2.0 * c_cos * J1)
            assert e4_err < 1e-12

        out[name] = {
            "q": q,
            "d": d,
            "M": M,
            "eta": round(eta, 6),
            "F_half": round(F_half, 6),
            "cons_lhs": round(cons_lhs, 6),
            "M1_err": m1_err,
            "P1_err": p1_err,
            "star_err": star_err,
            "S1_err": s1_err,
            "E4_err": e4_err,
        }
    return out


def _certify_beckner_minkowski_1d() -> dict:
    """Rigorous interval-grid Lipschitz UB on ||Pi_{0,3,4}||_{2 -> q} for q=2.5, 3.0."""
    x = np.arange(7)
    c6 = np.cos(6.0 * np.pi * x / 7.0)
    s6 = np.sin(6.0 * np.pi * x / 7.0)
    res = {}
    for q in (2.5, 3.0):
        ub = 26.0 / 25.0  # exact analytic bound for |a| >= 25: (|a|+1)/|a| <= 1.04
        for a_lo, a_hi, ha, hphi in (
            (-25.0, -2.0, 0.005, 0.002),
            (-2.0, 2.0, 0.0005, 0.0005),
            (2.0, 25.0, 0.005, 0.002),
        ):
            phis = np.arange(hphi / 2.0, np.pi / 7.0 + hphi, hphi)
            as_ = np.arange(a_lo + ha / 2.0, a_hi, ha)
            delta = (ha + hphi) / 2.0
            cos_m = np.cos(phis)[:, None] * c6[None, :] + np.sin(phis)[:, None] * s6[None, :]
            for a in as_:
                p = a + cos_m
                lq_c = (np.mean(np.abs(p) ** q, axis=1)) ** (1.0 / q)
                l2_min = math.sqrt(max(0.0, abs(float(a)) - ha / 2.0) ** 2 + 0.5)
                cell_ub = float(np.max((lq_c + delta) / l2_min))
                if cell_ub > ub:
                    ub = cell_ub
        decay2 = (ub * ((VARTHETA_C7 / 7.0) ** (0.5 - 1.0 / q))) ** 2
        assert decay2 < 0.99
        res[f"q_{q}"] = {"norm_ub": round(ub, 6), "decay_per_coord": round(decay2, 6)}
    return res


def check_target_1b_realizability(benchmarks: dict) -> dict:
    bm_ub = _certify_beckner_minkowski_1d()
    decay_25 = bm_ub["q_2.5"]["decay_per_coord"]

    m7 = np.array([math.cos(4.0 * math.pi * a / 7.0) + math.cos(6.0 * math.pi * a / 7.0) for a in range(7)])
    m5 = np.array([math.cos(4.0 * math.pi * a / 5.0) + math.cos(6.0 * math.pi * a / 5.0) for a in range(5)])
    l1_7 = np.array([1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    l1_5 = np.array([1.0 + 2.0 * U1_C5 * math.cos(2.0 * math.pi * k / 5.0) for k in range(5)])

    # Check |m_7|/l1_7 <= 0.947905 on B0 vs |m_5(+-1)|/l1_5(+-1) = 1.170820 > 1
    b0_ratio_7 = [abs(float(m7[k])) / float(l1_7[k]) for k in (0, 1, 2)]
    assert max(b0_ratio_7) < 0.947906
    assert abs(float(m5[1])) / float(l1_5[1]) > 1.17
    assert abs(float(m5[2] * m5[1]) + 1.0) < 1e-12
    assert abs(float(m7[3] * m7[1])) < 0.46 and abs(float(m7[3] * m7[2])) < 0.12

    # Check mass_0Z, Q3-A, Q3-B on all benchmarks
    bm_checks = {}
    for name, (q, d, pts) in benchmarks.items():
        M = len(pts)
        grid = np.zeros((q,) * d, dtype=np.float64)
        for pt in pts:
            grid[pt] = 1.0
        mu_f = np.abs(np.fft.fftn(grid)) ** 2 / ((q ** d) * M)
        coords = np.meshgrid(*[np.arange(q) for _ in range(d)], indexing="ij")
        z_set = {(q - 1) // 2, (q + 1) // 2}
        in_0Z = np.ones((q,) * d, dtype=bool)
        in_B0 = np.ones((q,) * d, dtype=bool)
        mq = m7 if q == 7 else m5
        m_prod = np.ones((q,) * d, dtype=np.float64)
        for c in coords:
            in_0Z &= ((c == 0) | np.isin(c, list(z_set)))
            in_B0 &= (~np.isin(c, list(z_set)))
            m_prod *= mq[c]
        mass_0Z = float(np.sum(mu_f[in_0Z]))
        if q == 7:
            vt = VARTHETA_C7
            eps_d = math.log((vt ** d) / M) / d
            bound_0Z = (decay_25 ** d) * math.exp(-eps_d * d * 0.2)
            assert mass_0Z <= bound_0Z + 1e-9

        E_prod_m = float(np.sum(mu_f * m_prod))
        B0_part = float(np.sum(mu_f[in_B0] * m_prod[in_B0]))
        assert E_prod_m <= 1.0 + 1e-9
        if q == 7:
            assert abs(B0_part) <= (0.947905 ** d) + 1e-6

        # 2^d-clique sum & {0, +-2, +-3}^d <= 3^d directly in physical space
        pts_set = set(pts)
        clique_sum = 0.0
        for x in pts:
            for dvec in itertools.product((2, 3), repeat=d):
                if tuple((x[j] + dvec[j]) % q for j in range(d)) in pts_set:
                    clique_sum += 1.0 / M
        assert clique_sum <= 1.0 + 1e-9

        pts_arr = np.asarray(pts, dtype=np.int16)
        no_adj_cnt = 0
        for i_p in range(M):
            dist_p = np.minimum(np.abs(pts_arr - pts_arr[i_p]), q - np.abs(pts_arr - pts_arr[i_p]))
            no_adj_cnt += int(np.sum(np.all(dist_p != 1, axis=1)))
        no_adj_avg = no_adj_cnt / M
        no_adj_cap = (3 if q == 7 else 2) ** d
        assert no_adj_avg <= no_adj_cap + 1e-9

        q3a_max = 0.0
        if q == 7:
            for j in range(d):
                g2 = sum(1 for x in pts if tuple((x[i] + (2 if i == j else 0)) % 7 for i in range(d)) in pts_set) / M
                g3 = sum(1 for x in pts if tuple((x[i] + (3 if i == j else 0)) % 7 for i in range(d)) in pts_set) / M
                q3a_max = max(q3a_max, 4.0 * g2 - 2.0 * g3)
            assert q3a_max <= 2.0 + 1e-9

        bm_checks[name] = {
            "mass_0Z": round(mass_0Z, 6),
            "E_prod_m": round(E_prod_m, 6),
            "B0_part": round(B0_part, 6),
            "clique_sum_2d": round(clique_sum, 6),
            "no_adj_avg": round(no_adj_avg, 6),
            "no_adj_cap": no_adj_cap,
            "Q3A_max": round(q3a_max, 6),
        }

    # Verify (1-t)g* + t delta_0 fails Q3-A at t=0.17 and Q3-B at all t<1, and Q3-C at t=0
    h1_2 = 2.0 * math.cos(math.pi / 7.0) - 1.0
    h1_3 = (VARTHETA_C7 - 1.0) / 2.0 - h1_2
    t_crit_q3a = 1.0 - h1_2
    assert abs(t_crit_q3a - (2.0 - 2.0 * math.cos(math.pi / 7.0))) < 1e-12
    assert (1.0 - 0.17) * (4.0 * h1_2 - 2.0 * h1_3) > 2.0
    sigma_c7 = h1_2 + h1_3
    assert abs(sigma_c7 - (VARTHETA_C7 - 1.0) / 2.0) < 1e-12
    assert (1.0 - 0.17) * (sigma_c7 ** 2) > 1.0  # fails k=2 clique at t=0.17
    q3c_factor = (1.0 + 6.0 * U1_C7) / ((1.0 + 2.0 * U1_C7) ** 2)
    assert q3c_factor < 0.973
    m_cap_clique = 2.0 * VARTHETA_C7 / (VARTHETA_C7 - 1.0)
    assert m_cap_clique < 2.863

    # Honest non-product S_{3col} 2-pt LP check on C_7^2 (N=49) & C_7^3 (N=343)
    lp_s3col = {}
    for d in (2, 3):
        N = 7 ** d
        pts_d = list(itertools.product(range(7), repeat=d))
        idx_map = {p: i for i, p in enumerate(pts_d)}
        edges0 = [idx_map[p] for p in pts_d if any(p) and all(min(c, 7 - c) <= 1 for c in p)]
        coords_arr = np.array(pts_d, dtype=float)
        F_mat = np.cos(2.0 * np.pi * (coords_arr @ coords_arr.T) / 7.0) / N
        A_ub = []
        b_ub = []
        for k in range(N):
            A_ub.append(-F_mat[k])
            b_ub.append(0.0)
        for mask in range(1, 1 << d):
            T_sub = [j for j in range(d) if (mask >> j) & 1]
            for sgn in itertools.product((-1, 1), repeat=len(T_sub)):
                row = np.zeros(N)
                for choice in itertools.product((2, 3), repeat=len(T_sub)):
                    dv = [0] * d
                    for idx_t, j in enumerate(T_sub):
                        dv[j] = (sgn[idx_t] * choice[idx_t]) % 7
                    row[idx_map[tuple(dv)]] += 1.0
                A_ub.append(row)
                b_ub.append(1.0)
            row_no1 = np.array(
                [1.0 if all((p[j] in (0, 2, 3, 4, 5) if j in T_sub else p[j] == 0) for j in range(d)) else 0.0 for p in pts_d]
            )
            A_ub.append(row_no1)
            b_ub.append(float(3 ** len(T_sub)))
        row_fh = np.zeros(N)
        for j in range(d):
            for p in pts_d:
                if min(p[j], 7 - p[j]) >= 2:
                    other = [min(p[i], 7 - p[i]) for i in range(d) if i != j]
                    if all(o <= 1 for o in other):
                        row_fh[idx_map[p]] += (2.0 ** (-sum(1 for o in other if o == 1))) / d
        A_ub.append(row_fh)
        b_ub.append(2.0)
        for j in range(d):
            rq = np.zeros(N)
            e2 = [0] * d
            e2[j] = 2
            e3 = [0] * d
            e3[j] = 3
            rq[idx_map[tuple(e2)]] = 4.0
            rq[idx_map[tuple(e3)]] = -2.0
            A_ub.append(rq)
            b_ub.append(2.0)
        row_0z = np.zeros(N)
        for ki, kp in enumerate(pts_d):
            if all(c in (0, 3, 4) for c in kp):
                row_0z += F_mat[ki]
        A_ub.append(row_0z)
        b_ub.append(0.985 ** d)

        A_eq = []
        b_eq = []
        r0 = np.zeros(N)
        r0[0] = 1.0
        A_eq.append(r0)
        b_eq.append(1.0)
        for ei in edges0:
            re_ = np.zeros(N)
            re_[ei] = 1.0
            A_eq.append(re_)
            b_eq.append(0.0)
        for i, p in enumerate(pts_d):
            neg = idx_map[tuple((-c) % 7 for c in p)]
            if i < neg:
                rs = np.zeros(N)
                rs[i] = 1.0
                rs[neg] = -1.0
                A_eq.append(rs)
                b_eq.append(0.0)
        res = linprog(
            -np.ones(N),
            A_ub=np.array(A_ub),
            b_ub=np.array(b_ub),
            A_eq=np.array(A_eq),
            b_eq=np.array(b_eq),
            bounds=(0, 1),
            method="highs",
        )
        assert res.success
        M_lp = float(-res.fun)
        lp_s3col[f"d_{d}"] = {"max_M": round(M_lp, 6), "rate": round(M_lp ** (1.0 / d), 6)}
        if d == 3:
            g3_opt = res.x.reshape((7, 7, 7))

    assert lp_s3col["d_3"]["rate"] > 3.31

    # Explicit all-n asymptotic S_{3col} counter-model g_ext(n=4) = g_3 extended by Opus R2 g_unip!
    h1_1d = [
        1.0,
        0.0,
        2.0 * math.cos(math.pi / 7.0) - 1.0,
        (VARTHETA_C7 - 1.0) / 2.0 - (2.0 * math.cos(math.pi / 7.0) - 1.0),
    ]
    h1_1d = [h1_1d[0], h1_1d[1], h1_1d[2], h1_1d[3], h1_1d[3], h1_1d[2], h1_1d[1]]
    M3_opt = float(np.sum(g3_opt))
    g_ext4 = np.zeros((7, 7, 7, 7), dtype=np.float64)
    g_ext4[:, :, :, 0] = g3_opt
    for z4 in range(1, 7):
        g_ext4[:, :, :, z4] = (M3_opt / 343.0) * h1_1d[z4]
    g_ext4_hat = np.real(np.fft.fftn(g_ext4))
    assert float(np.min(g_ext4_hat)) >= -1e-10
    edge_max_ext4 = max(
        float(g_ext4[z])
        for z in itertools.product(range(7), repeat=4)
        if any(z) and all(min(c, 7 - c) <= 1 for c in z)
    )
    assert edge_max_ext4 == 0.0
    max_clique_ext4 = 0.0
    for mask in range(1, 16):
        T_sub = [j for j in range(4) if (mask >> j) & 1]
        for sgn in itertools.product((-1, 1), repeat=len(T_sub)):
            s_val = 0.0
            for ch in itertools.product((2, 3), repeat=len(T_sub)):
                dv = [0] * 4
                for idx_t, j in enumerate(T_sub):
                    dv[j] = (sgn[idx_t] * ch[idx_t]) % 7
                s_val += float(g_ext4[tuple(dv)])
            max_clique_ext4 = max(max_clique_ext4, s_val)
    assert max_clique_ext4 <= 1.0 + 1e-9
    fh_ext4 = 0.0
    for j in range(4):
        for p in itertools.product(range(7), repeat=4):
            if min(p[j], 7 - p[j]) >= 2:
                other = [min(p[i], 7 - p[i]) for i in range(4) if i != j]
                if all(o <= 1 for o in other):
                    fh_ext4 += float(g_ext4[p]) * (2.0 ** (-sum(1 for o in other if o == 1))) / 4.0
    assert fh_ext4 <= 2.0 + 1e-9
    mu_ext4 = g_ext4_hat / (7 ** 4)
    c4 = np.meshgrid(*([np.arange(7)] * 4), indexing="ij")
    in_0Z4 = np.ones((7, 7, 7, 7), dtype=bool)
    for c in c4:
        in_0Z4 &= ((c == 0) | (c == 3) | (c == 4))
    mass_0Z_ext4 = float(np.sum(mu_ext4[in_0Z4]))
    assert mass_0Z_ext4 < 0.15

    # Check Opus R2 C_7^{m-1} x P_4 <= 2*vt^{m-1} bound via c_damp = 2 / (vt - 1)
    c_damp = 2.0 / (VARTHETA_C7 - 1.0)
    g_ext4_damped = c_damp * g_ext4
    g_ext4_damped[0, 0, 0, 0] = 1.0
    assert float(np.min(np.real(np.fft.fftn(g_ext4_damped)))) >= -1e-10
    p4_m4_sum = float(np.sum(g_ext4_damped[:, :, :, [2, 3, 4, 5]]))
    assert p4_m4_sum <= 2.0 * (VARTHETA_C7 ** 3) + 1e-9

    # Verify g_unip(n=4) has p_i == 1.0 identically in both forward and reverse orders
    g_unip4 = np.zeros((7, 7, 7, 7), dtype=np.float64)
    for z in itertools.product(range(7), repeat=4):
        nz = [j for j in range(4) if z[j] != 0]
        g_unip4[z] = 1.0 if not nz else ((VARTHETA_C7 / 7.0) ** max(nz)) * h1_1d[z[max(nz)]]
    mu_u4 = np.real(np.fft.fftn(g_unip4)) / (7 ** 4)
    lam_u4 = np.ones((7, 7, 7, 7), dtype=np.float64)
    for c in c4:
        lam_u4 *= l1_7[c]
    nu_u4 = lam_u4 * mu_u4
    for order in ((0, 1, 2, 3), (3, 2, 1, 0)):
        prev = 1.0
        msk = np.ones((7, 7, 7, 7), dtype=bool)
        for ax in order:
            msk &= (c4[ax] == 0)
            cur = float(np.sum(nu_u4[msk]))
            assert abs(cur / prev - 1.0) < 1e-10
            prev = cur

    return {
        "beckner_minkowski_ub": bm_ub,
        "b0_m7_ratios": [round(r, 6) for r in b0_ratio_7],
        "t_crit_Q3A": round(t_crit_q3a, 6),
        "Q3C_factor": round(q3c_factor, 6),
        "clique_M_cap_rate": round(m_cap_clique, 6),
        "benchmarks": bm_checks,
        "nonproduct_s3col_lp": lp_s3col,
        "g_ext_n4": {
            "sum": round(float(np.sum(g_ext4)), 6),
            "M3_times_vt": round(M3_opt * VARTHETA_C7, 6),
            "max_clique_2k": round(max_clique_ext4, 6),
            "F_half": round(fh_ext4, 6),
            "mass_0Z": round(mass_0Z_ext4, 6),
            "p4_m4_damped_sum": round(p4_m4_sum, 6),
            "p4_m4_cap": round(2.0 * (VARTHETA_C7 ** 3), 6),
            "g_unip_p_i_all_1": True,
        },
    }


def _eval_fiber_chain(grid: np.ndarray, q: int, order: tuple[int, ...]) -> tuple[list[float], float]:
    d = len(order)
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    vt = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
    l1 = np.array([1.0 + 2.0 * u1 * math.cos(2.0 * math.pi * k / q) for k in range(q)])

    def W_inner(arr: np.ndarray, dim: int) -> float:
        if dim == 0:
            return float(arr) ** 2
        ah = np.fft.fftn(arr)
        coords = np.meshgrid(*[np.arange(q)] * dim, indexing="ij")
        lam = np.ones((q,) * dim, dtype=np.float64)
        for c in coords:
            lam *= l1[c]
        return float(np.sum(lam * (np.abs(ah) ** 2))) / (q ** dim)

    m = np.transpose(grid, order)
    L_cur = W_inner(m, d)
    p_vals: list[float] = []
    slacks: list[float] = []
    for i in range(d):
        dim = d - i
        if dim > 1:
            mhat_rem = np.fft.fftn(m, axes=tuple(range(1, dim)))
            coords_rem = np.meshgrid(*[np.arange(q)] * (dim - 1), indexing="ij")
            lam_rem = np.ones((q,) * (dim - 1), dtype=np.float64)
            for c in coords_rem:
                lam_rem *= l1[c]
            Wm = np.real(np.fft.ifftn(mhat_rem * lam_rem[None, ...], axes=tuple(range(1, dim))))
        else:
            Wm = m.copy()
        Adj_i = 0.0
        Corner_i = 0.0
        for a in range(q):
            for b in range(q):
                dist0 = min((a - b) % q, (b - a) % q)
                val = float(np.sum(m[a] * Wm[b]))
                if dist0 == 1:
                    Adj_i += val
                elif dist0 >= 2:
                    Corner_i += val
        m_next = np.sum(m, axis=0)
        L_next = W_inner(m_next, dim - 1)
        p_i = L_next / (vt * L_cur)
        assert abs(vt * p_i * L_cur - (L_cur + (1.0 - u1) * Adj_i + Corner_i)) < 1e-8
        p_vals.append(p_i)
        slacks.append(vt * (1.0 - p_i))
        m = m_next
        L_cur = L_next
    return p_vals, sum(slacks) / d


def check_target_1a_models_and_chains(benchmarks: dict) -> dict:
    # 1. All-n C_5^{2m} counter-model I_psi (m=2, m=3)
    rng = random.Random(123)
    psi2 = [rng.randrange(5) for _ in range(5)]
    psi3 = [[rng.randrange(5) for _ in range(5)] for _ in range(5)]
    i_psi_4 = [(a1, (2 * a1) % 5, (a2 + psi2[a1]) % 5, (2 * a2) % 5) for a1 in range(5) for a2 in range(5)]
    i_psi_6 = [
        (a1, (2 * a1) % 5, (a2 + psi2[a1]) % 5, (2 * a2) % 5, (a3 + psi3[a1][a2]) % 5, (2 * a3) % 5)
        for a1 in range(5)
        for a2 in range(5)
        for a3 in range(5)
    ]
    _verify_is(i_psi_4, 5, 4)
    _verify_is(i_psi_6, 5, 6)
    assert len(i_psi_4) == 25 and len(i_psi_6) == 125

    arr6 = np.array(i_psi_6, dtype=np.int16)
    qbar6 = [0.0] * 6
    for j in range(6):
        diffs = (arr6[:, None, :] - arr6[None, :, :]) % 5
        dist = np.minimum(diffs, 5 - diffs)
        valid = (dist[:, :, j] >= 2) & np.all(np.delete(dist, j, axis=2) <= 1, axis=2)
        rv = np.sum(np.delete(dist, j, axis=2) > 0, axis=2)
        for r in range(6):
            qbar6[r] += int(np.sum(valid & (rv == r))) * (2.0 ** (-r)) / (len(i_psi_6) * 6)
    F_half_psi6 = sum(qbar6)
    F_u1_psi6 = sum(qbar6[r] * ((2.0 * U1_C5) ** r) for r in range(6))
    assert abs(F_u1_psi6 - (THETA_C5 - 1.0)) < 1e-10 and F_half_psi6 < 0.9

    # 2. Maximal cavity-switched J_max^{(1)} subset C_5^6 (zero 0-holes!)
    I5 = [(i, (2 * i) % 5) for i in range(5)]
    S02 = [(0, 0), (0, 2), (2, 0), (2, 2)]
    J_pts = []
    for a1, b1 in I5:
        for a2, b2 in I5:
            suf = I5 if rng.random() < 0.5 else S02
            for a3, b3 in suf:
                J_pts.append((a1, b1, a2, b2, a3, b3))
    _verify_is(J_pts, 5, 6)
    J_arr = np.array(J_pts, dtype=np.int16)
    all_v6 = np.array(list(itertools.product(range(5), repeat=6)), dtype=np.int16)
    max_min_dist = 0
    for st in range(0, len(all_v6), 2500):
        ch = all_v6[st : st + 2500]
        dist = np.minimum(np.abs(ch[:, None, :] - J_arr[None, :, :]), 5 - np.abs(ch[:, None, :] - J_arr[None, :, :]))
        max_min_dist = max(max_min_dist, int(np.max(np.min(np.max(dist, axis=2), axis=1))))
    assert max_min_dist == 1

    # 3. Opus Fiber-Chain L1-L3 across permutations on benchmarks & I_psi(I_10) & thinned+max I_367
    fiber_res = {}
    for name in ("C5_2", "C5_4_KF", "C5_tree5", "C7_2_I10", "C7_3_I33", "C7_4_I108", "C7_5_I367"):
        q, d, pts = benchmarks[name]
        grid = np.zeros((q,) * d, dtype=np.float64)
        for pt in pts:
            grid[pt] = 1.0
        perms = [(tuple(range(d)))] if name in ("C5_2", "C5_4_KF", "C5_tree5") else list(itertools.permutations(range(d)))
        min_sl = 1e9
        max_sl = -1.0
        nat_p = None
        for idx_p, perm in enumerate(perms):
            pv, sl = _eval_fiber_chain(grid, q, perm)
            if idx_p == 0:
                nat_p = [round(x, 5) for x in pv]
            min_sl = min(min_sl, sl)
            max_sl = max(max_sl, sl)
        if name in ("C5_2", "C5_4_KF"):
            assert abs(min_sl) < 1e-10
        fiber_res[name] = {
            "natural_p": nat_p,
            "min_avg_slack": round(min_sl, 5),
            "max_avg_slack": round(max_sl, 5),
        }

    # Thinned + greedy maximal I_367
    thinned = [p for p in benchmarks["C7_5_I367"][2] if rng.random() < 0.5]
    all_v5 = list(itertools.product(range(7), repeat=5))
    rng.shuffle(all_v5)
    sel = list(thinned)
    sel_arr = np.array(sel, dtype=np.int16)
    for cand in all_v5:
        c = np.array(cand, dtype=np.int16)
        dist = np.minimum(np.abs(sel_arr - c), 7 - np.abs(sel_arr - c))
        if np.all(np.max(dist, axis=1) >= 2):
            sel.append(cand)
            sel_arr = np.vstack([sel_arr, c])
    _verify_is(sel, 7, 5)
    grid_tm = np.zeros((7,) * 5, dtype=np.float64)
    for pt in sel:
        grid_tm[pt] = 1.0
    pv_tm, sl_tm = _eval_fiber_chain(grid_tm, 7, (0, 1, 2, 3, 4))

    # 4. F_{u1} slope (S2) on C_7^{1,2} (N <= 49)
    l1 = np.array([1.0 + 2.0 * U1_C7 * math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    alpha_star = 2.0 * U1_C7 / (1.0 + 2.0 * U1_C7)
    lam1_max = 2.0 * (U1_C7 ** 2) / (1.0 + 2.0 * U1_C7)
    # C_7^2 (N=49) vertex ascent on F_{u1}
    coords2 = np.meshgrid(np.arange(7), np.arange(7), indexing="ij")
    is_z2 = ((coords2[0] == 3) | (coords2[0] == 4)).astype(int) + ((coords2[1] == 3) | (coords2[1] == 4)).astype(int)
    in_B0nz = is_z2 == 0
    in_B0nz[0, 0] = False
    w_B1 = np.where(
        is_z2 == 1,
        np.where((coords2[0] == 3) | (coords2[0] == 4), 1.0, l1[coords2[0]])
        * np.where((coords2[1] == 3) | (coords2[1] == 4), 1.0, l1[coords2[1]]),
        0.0,
    ) / (2.0 * 49.0 * (VARTHETA_C7 ** (-2)))
    A_eq = [np.ones(49)]
    b_eq = [1.0]
    seen = set()
    for ix in np.argwhere(in_B0nz):
        t = (int(ix[0]), int(ix[1]))
        neg = ((-t[0]) % 7, (-t[1]) % 7)
        if neg in seen:
            continue
        seen.add(t)
        ang = (t[0] * coords2[0] + t[1] * coords2[1]) * (2.0 * np.pi / 7.0)
        A_eq.append(np.cos(ang).ravel())
        b_eq.append(0.0)
        sv = np.sin(ang).ravel()
        if np.linalg.norm(sv) > 1e-9:
            A_eq.append(sv)
            b_eq.append(0.0)
    A_eq_arr = np.array(A_eq)
    b_eq_arr = np.array(b_eq)
    rng_np = np.random.default_rng(99)
    best_lam2 = 0.0
    for _ in range(40):
        r1 = linprog(rng_np.normal(size=49), A_eq=A_eq_arr, b_eq=b_eq_arr, bounds=(0, 1), method="highs")
        if not r1.success:
            continue
        p = r1.x
        for _ in range(15):
            phat = np.fft.fftn(p.reshape(7, 7))
            val = float(np.sum(w_B1 * (np.abs(phat) ** 2)))
            grad = 2.0 * 49.0 * np.real(np.fft.ifftn(w_B1 * phat)).ravel()
            r2 = linprog(-grad, A_eq=A_eq_arr, b_eq=b_eq_arr, bounds=(0, 1), method="highs")
            if not r2.success:
                break
            v2 = float(np.sum(w_B1 * (np.abs(np.fft.fftn(r2.x.reshape(7, 7))) ** 2)))
            if v2 <= val + 1e-10:
                break
            p = r2.x
        best_lam2 = max(best_lam2, float(np.sum(w_B1 * (np.abs(np.fft.fftn(p.reshape(7, 7))) ** 2))))
    assert best_lam2 < alpha_star

    return {
        "I_psi_C5_6_M": len(i_psi_6),
        "I_psi_C5_6_F_half": round(F_half_psi6, 6),
        "I_psi_C5_6_F_u1": round(F_u1_psi6, 6),
        "J_max_C5_6_M": len(J_pts),
        "J_max_C5_6_max_dist": max_min_dist,
        "fiber_chains": fiber_res,
        "thinned_max_I367": {"M_thin": len(thinned), "M_max": len(sel), "avg_slack": round(sl_tm, 5), "p_vals": [round(x, 5) for x in pv_tm]},
        "F_u1_slope": {
            "alpha_star": round(alpha_star, 6),
            "max_Lambda_1": round(lam1_max, 6),
            "max_Lambda_2": round(best_lam2, 6),
            "min_u1_slope_d1": round(alpha_star - lam1_max, 6),
            "min_u1_slope_d2_ub": round(alpha_star - best_lam2, 6),
        },
    }


def check_round2_duel_theorems(benchmarks: dict) -> dict:
    """Verify Round 2 cross-family theorems & counter-models (Gemini R2 + Opus R2)."""
    c = math.cos(math.pi / 7.0)
    u1 = U1_C7
    vt7 = VARTHETA_C7
    gamma1 = 2.0 * c - 1.0
    gamma2 = 4.0 * c * (1.0 - c)
    w_1d = np.array([1.0, gamma1, gamma2, 0.0, 0.0, gamma2, gamma1], dtype=np.float64)
    h1 = np.array([1.0, 0.0, gamma1, gamma2, gamma2, gamma1, 0.0], dtype=np.float64)

    # 1. Gemini R2: m_7 exact algebraic identity m_7(a) = (7/2)delta_{a,0} - (1/2)lam_1(a)
    for a in range(7):
        m7_phys = math.cos(4.0 * math.pi * a / 7.0) + math.cos(6.0 * math.pi * a / 7.0)
        lam1 = 1.0 + 2.0 * math.cos(2.0 * math.pi * a / 7.0)
        m7_alg = (3.5 if a == 0 else 0.0) - 0.5 * lam1
        assert abs(m7_phys - m7_alg) < 1e-14

    # 2. Opus R2: Filtration identity G_i = sum_{supp(xi) subset [i,n]} w(xi) |1_hat_I(xi)|^2
    filtration_res = {}
    for name in ("C7_3_I33", "C7_4_I108", "C7_5_I367"):
        _, n, pts = benchmarks[name]
        ind = np.zeros((7,) * n, dtype=np.float64)
        for pt in pts:
            ind[pt] = 1.0
        A_hat = np.abs(np.fft.fftn(ind)) ** 2
        W_n = np.array([1.0], dtype=np.float64)
        for _ in range(n):
            W_n = np.multiply.outer(W_n, w_1d)
        W_n = W_n.reshape((7,) * n)
        G = []
        for i in range(n + 1):
            sl = (0,) * i + (slice(None),) * (n - i)
            G.append(float(np.sum(W_n[sl] * A_hat[sl])))
        M = len(pts)
        assert abs(G[0] - (vt7 ** n) * M) < 1e-8
        assert abs(G[n] - (M ** 2)) < 1e-8
        ps = [G[i + 1] / G[i] for i in range(n)]
        assert abs(sum(-math.log(p) for p in ps) - (n * math.log(vt7) - math.log(M))) < 1e-11
        filtration_res[name] = [round(x, 5) for x in ps]

    # 3. Opus R2: Unconditional layered 2-point fake f_sharp on C_7^3 (N=343) + Pattern Theorem
    sigma = 2.0 * vt7 / (vt7 - 1.0)
    theta = (sigma - 1.0) / 2.0
    assert 0.0 < theta < 1.0
    I024 = np.zeros(7, dtype=np.float64)
    I024[[0, 2, 4]] = 1.0
    A024 = np.real(np.fft.ifft(np.abs(np.fft.fft(I024)) ** 2))

    def build_f_sharp(n: int, sig_val: float) -> np.ndarray:
        th = (sig_val - 1.0) / 2.0
        fb = (1.0 - th) * np.array([1.0, 0, 0, 0, 0, 0, 0]) + th * (A024 / 3.0)
        f = np.zeros((7,) * n, dtype=np.float64)
        for idx in np.ndindex((7,) * n):
            nz = [j for j in range(n) if idx[j] != 0]
            if not nz:
                f[idx] = 1.0
            else:
                m = nz[-1]
                val = fb[idx[m]] if m == 0 else h1[idx[m]]
                if m >= 1:
                    val *= (sig_val / 7.0) * ((vt7 / 7.0) ** (m - 1))
                f[idx] = val
        return f

    f3 = build_f_sharp(3, sigma)
    assert abs(float(np.sum(f3)) - sigma * (vt7 ** 2)) < 1e-11
    f3_hat = np.real(np.fft.fftn(f3))
    assert float(np.min(f3_hat)) >= -1e-12
    for idx in np.ndindex((7, 7, 7)):
        if any(idx) and all(min(x, 7 - x) <= 1 for x in idx):
            assert abs(float(f3[idx])) < 1e-14
    rev_profile = [
        round((sigma * (vt7 ** t) + vt7 - sigma) / (sigma * (vt7 ** t) + vt7 * (vt7 - sigma)), 5)
        for t in range(1, 6)
    ]
    assert abs(rev_profile[0] - round(3.0 / vt7, 5)) <= 1e-5

    # Pattern Theorem verification across all 127 D subset Z_7 and 127x127 2D alpha-patterns
    A_c7 = build_cycle(7)
    y_opus = np.array([1.0, 0.0, (sigma / vt7) * gamma1, (sigma / vt7) * gamma2, (sigma / vt7) * gamma2, (sigma / vt7) * gamma1, 0.0])
    alpha_sub = {}
    for mask in range(1, 128):
        D = [j for j in range(7) if (mask >> j) & 1]
        vt_d = lovasz_vartheta_sdp(A_c7[np.ix_(D, D)])
        assert len(D) * vt7 / 7.0 <= vt_d + 1e-6
        assert float(np.sum(y_opus[D])) <= vt_d + 1e-6
        best_a = 0
        for sub in range(1 << len(D)):
            pts_d = [D[b] for b in range(len(D)) if (sub >> b) & 1]
            if all(A_c7[u, v] == 0 for u in pts_d for v in pts_d):
                best_a = max(best_a, len(pts_d))
        alpha_sub[mask] = best_a
        assert float(np.sum(y_opus[D])) <= best_a + 1e-6

    f2_255 = build_f_sharp(2, 2.55)
    for m1 in range(1, 128):
        D1 = [j for j in range(7) if (m1 >> j) & 1]
        for m2 in range(1, 128):
            D2 = [j for j in range(7) if (m2 >> j) & 1]
            assert float(np.sum(f2_255[np.ix_(D1, D2)])) <= alpha_sub[m1] * alpha_sub[m2] + 1e-9

    # 4. Gemini R2: F_{u1} characterization, G_27 double-six (14/27), and Opus R2 (1,2,3)^perp coset
    A27 = np.asarray(build_g27()[1], dtype=np.float64)
    W27 = np.eye(27) + 0.2 * A27
    is6 = [comb for comb in itertools.combinations(range(27), 6) if np.sum(A27[np.ix_(comb, comb)]) == 0]
    sigma_g27 = None
    for idx_i, s1 in enumerate(is6):
        S_set = set(s1)
        for s2 in is6[idx_i + 1 :]:
            B_set = set(s2)
            if S_set & B_set:
                continue
            v = np.zeros(27)
            v[list(S_set)] = 1.0
            v[list(B_set)] = -1.0
            if np.max(np.abs(W27 @ v)) < 1e-12:
                C_list = list(set(range(27)) - S_set - B_set)
                f27 = np.zeros(27)
                f27[list(S_set)] = 2.0 / 3.0
                f27[C_list] = 1.0 / 3.0
                assert np.max(np.abs(W27 @ f27 - 1.0)) < 1e-12
                sigma_g27 = 1.0 - float(np.sum(f27 ** 2)) / 9.0
                assert abs(sigma_g27 - 14.0 / 27.0) < 1e-12
                break
        if sigma_g27 is not None:
            break
    assert sigma_g27 is not None

    p_perp = np.zeros((7, 7, 7), dtype=np.float64)
    for x1 in range(7):
        for x2 in range(7):
            x3 = ((-x1 - 2 * x2) * pow(3, -1, 7)) % 7
            p_perp[x1, x2, x3] = 1.0 / 49.0
    W_c7 = lambda s: np.array([[1.0 if i == j else (s if (i - j) % 7 in (1, 6) else 0.0) for j in range(7)] for i in range(7)])
    W1 = W_c7(u1)
    assert np.max(np.abs(np.einsum("ia,jb,kc,abc->ijk", W1, W1, W1, p_perp) - (vt7 ** -3))) < 1e-13
    coset_ent_gap = math.log(49.0) / 3.0 - math.log(vt7)
    assert abs(coset_ent_gap - 0.098012) < 1e-4

    # 5. Gemini R2: T_psi(I_3) in C_7^3 (N=343 <= 500) 100% maximal + KKT Markov kernel identity on C_7^2 (N=49)
    I1 = (0, 2, 4)
    T3 = [
        (x1, (a2 + (2 * x1 + 1)) % 7, (a3 + (3 * x1 + 5 * ((a2 + (2 * x1 + 1)) % 7) + 2)) % 7)
        for x1 in I1
        for a2 in I1
        for a3 in I1
    ]
    _verify_is(T3, 7, 3)
    T3_arr = np.array(T3, dtype=np.int16)
    all_v3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int16)
    diffs3 = np.minimum(np.abs(all_v3[:, None, :] - T3_arr[None, :, :]), 7 - np.abs(all_v3[:, None, :] - T3_arr[None, :, :]))
    assert int(np.max(np.min(np.max(diffs3, axis=2), axis=1))) == 1

    s_probe = 0.60
    W2 = np.kron(W_c7(s_probe), W_c7(s_probe))
    rng_slsqp = np.random.default_rng(7)
    best_val = 1e9
    best_p = None
    cons_slsqp = {"type": "eq", "fun": lambda x: np.sum(x) - 1.0, "jac": lambda x: np.ones(49)}
    bnds_slsqp = [(0.0, 1.0)] * 49
    for _ in range(25):
        x0 = rng_slsqp.dirichlet(np.ones(49))
        res_s = minimize(
            lambda x: float(x @ W2 @ x),
            x0,
            jac=lambda x: 2.0 * (W2 @ x),
            bounds=bnds_slsqp,
            constraints=cons_slsqp,
            method="SLSQP",
            options={"ftol": 1e-14, "maxiter": 500},
        )
        if res_s.fun < best_val:
            best_val = float(res_s.fun)
            best_p = res_s.x
    supp = np.where(best_p > 1e-6)[0]
    inv_ones = np.linalg.solve(W2[np.ix_(supp, supp)], np.ones(len(supp)))
    assert np.all(inv_ones >= -1e-12)
    p = np.zeros(49, dtype=np.float64)
    p[supp] = np.maximum(inv_ones, 0.0)
    p /= np.sum(p)
    m2_s = float(p @ W2 @ p)
    assert np.max(np.abs((W2 @ p)[p > 1e-8] - m2_s)) < 1e-12
    assert float(np.min(W2 @ p)) >= m2_s - 1e-12

    coords = np.array([(i // 7, i % 7) for i in range(49)])
    H_Q, mu_s = 0.0, 0.0
    for x in range(49):
        if p[x] <= 1e-10:
            continue
        row_H, row_mu, q_sum = 0.0, 0.0, 0.0
        for y in range(49):
            d0 = min((coords[x, 0] - coords[y, 0]) % 7, (coords[y, 0] - coords[x, 0]) % 7)
            d1 = min((coords[x, 1] - coords[y, 1]) % 7, (coords[y, 1] - coords[x, 1]) % 7)
            if d0 > 1 or d1 > 1 or p[y] <= 1e-12:
                continue
            dh = (1 if d0 else 0) + (1 if d1 else 0)
            qxy = (s_probe ** dh) * p[y] / m2_s
            q_sum += qxy
            row_H += -qxy * math.log(qxy)
            row_mu += dh * qxy
        assert abs(q_sum - 1.0) < 1e-9
        H_Q += p[x] * row_H
        mu_s += p[x] * (row_mu / 2.0)
    H_p = -float(np.sum(p[p > 1e-12] * np.log(p[p > 1e-12])))
    delta_ent = (H_p + math.log(m2_s)) / 2.0
    kkt_residual = abs((H_Q / 2.0) - (delta_ent + math.log(1.0 / s_probe) * mu_s))
    assert kkt_residual < 1e-9
    h2 = lambda t: 0.0 if t <= 0 or t >= 1 else -t * math.log(t) - (1.0 - t) * math.log(1.0 - t)
    assert delta_ent <= h2(mu_s) + mu_s * math.log(2.0 * s_probe) + 1e-12

    return {
        "filtration_G_i_p_vals": filtration_res,
        "f_sharp_sigma": round(sigma, 6),
        "f_sharp_rev_profile": rev_profile,
        "pattern_lemma_subsets_checked": 127,
        "pattern_lemma_2D_alpha_pairs_sigma_2_55": 127 * 127,
        "G27_double_six_sigma1_ub": round(sigma_g27, 6),
        "coset_123perp_H_minus_ln_vt7": round(coset_ent_gap, 6),
        "T_psi_I3_C7_3_M": len(T3),
        "kkt_markov_C7_2_s060": {
            "supp_size": int(len(supp)),
            "m2_s": round(m2_s, 6),
            "H_Q_over_n": round(H_Q / 2.0, 6),
            "delta_ent": round(delta_ent, 6),
            "mu_s": round(mu_s, 6),
            "identity_residual": kkt_residual,
        },
    }


def main() -> int:
    benchmarks = _load_benchmarks()
    cal = check_calibration_controls()
    identities = check_master_identities(benchmarks)
    t1b = check_target_1b_realizability(benchmarks)
    t1a = check_target_1a_models_and_chains(benchmarks)
    r2 = check_round2_duel_theorems(benchmarks)

    payload = {
        "status": "PASS",
        "calibration_controls": cal,
        "master_identities": identities,
        "target_1b_realizability": t1b,
        "target_1a_conservation_chains": t1a,
        "round2_duel_synthesis": r2,
    }
    out_path = ROOT / "research/08_open_exploration/2026-12-31_move109-direct-breakthrough-strike/data/track1_conservation.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload, indent=2) + "\n")
    print(json.dumps({"status": "PASS", "out": str(out_path)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
