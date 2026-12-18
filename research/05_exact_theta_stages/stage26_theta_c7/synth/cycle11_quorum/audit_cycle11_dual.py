"""
Stage 26 Cycle 11 Quorum Phase B — 100% Zero-Shared-Code Independent Audit of Dual (`dual/cycle11_quorum/`).
NEVER reads or imports any `.py`/`.cpp` from `dual/`, `frontier/`, `primal/`, or `integration/`.
Reads ONLY pure data JSONs (`dual/cycle11_quorum/cycle11_cert_out.json` and
`primal/cycle11_quorum/forge11b_option11b_rank_expander_bosses.json`) and independently verifies
all 5 theorems (`Thm S26-C11-1` through `Thm S26-C11-5`) in 50-digit `mpmath.iv(50)`.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
DUAL_DIR = ROOT / "dual" / "cycle11_quorum"
PRIMAL_DIR = ROOT / "primal" / "cycle11_quorum"
OUT_PATH = ROOT / "synth" / "cycle11_quorum" / "audit_cycle11_dual_out.json"

VALID_4_PAIRS = {("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")}


def iv_lo(x) -> float:
    return float(x.a)


def iv_hi(x) -> float:
    return float(x.b)


def iv_mid(x):
    return (mp.mpf(x.a) + mp.mpf(x.b)) / 2


def assert_iv_close(iv_val, ref_pair, tol: float, label: str) -> float:
    ref_lo = mp.mpf(ref_pair[0])
    ref_hi = mp.mpf(ref_pair[1])
    diff = max(abs(mp.mpf(iv_val.a) - ref_lo), abs(mp.mpf(iv_val.b) - ref_hi))
    assert float(diff) < tol, f"{label}: iv={iv_val} vs ref={ref_pair}, diff={float(diff)}"
    return float(diff)


def build_q5_qdual_iv() -> dict:
    mp.mp.dps = 55
    mp.iv.dps = 50
    S5 = (0, 1, 2, 5, 6)
    pi = mp.iv.pi
    c = [mp.iv.cos(2 * pi * k / 7) for k in range(7)]
    h = [sum(c[(k * x) % 7] for x in S5) for k in range(7)]
    q5 = [hk * hk / 35 for hk in h]
    s = [mp.iv.sqrt(qx) for qx in q5]
    sq7 = mp.iv.sqrt(7)
    s_dual = [sum(s[x] * c[(u * x) % 7] for x in range(7)) / sq7 for u in range(7)]
    q_dual = [sd * sd for sd in s_dual]
    assert all(iv_lo(sd) > 0.1601 for sd in s_dual)
    hat_q5 = [sum(q5[x] * c[(u * x) % 7] for x in range(7)) for u in range(7)]
    hat_qd = [sum(q_dual[x] * c[(u * x) % 7] for x in range(7)) for u in range(7)]
    # Convolutions q * q
    q5_conv = [sum(q5[x] * q5[(v - x) % 7] for x in range(7)) for v in range(7)]
    qd_conv = [sum(q_dual[x] * q_dual[(v - x) % 7] for x in range(7)) for v in range(7)]
    return dict(
        c=c, q5=q5, s=s, s_dual=s_dual, q_dual=q_dual,
        hat_q5=hat_q5, hat_qd=hat_qd, q5_conv=q5_conv, qd_conv=qd_conv,
    )


def rank_mod7(A: np.ndarray) -> int:
    M = (A % 7).copy()
    r, c = M.shape
    rk = 0
    for col in range(c):
        piv = next((row for row in range(rk, r) if M[row, col] % 7 != 0), None)
        if piv is None:
            continue
        M[[rk, piv]] = M[[piv, rk]]
        invp = pow(int(M[rk, col]), -1, 7)
        M[rk] = (M[rk] * invp) % 7
        for row in range(rk + 1, r):
            if M[row, col] != 0:
                M[row] = (M[row] - M[row, col] * M[rk]) % 7
        rk += 1
    return rk


def mat_inv_mod7(M: np.ndarray) -> np.ndarray:
    d = M.shape[0]
    aug = np.hstack([M % 7, np.eye(d, dtype=int)])
    for col in range(d):
        piv = next((r for r in range(col, d) if aug[r, col] % 7 != 0), None)
        assert piv is not None, "Singular matrix mod 7!"
        aug[[col, piv]] = aug[[piv, col]]
        inv_p = pow(int(aug[col, col]), -1, 7)
        aug[col] = (aug[col] * inv_p) % 7
        for r in range(d):
            if r != col and aug[r, col] != 0:
                aug[r] = (aug[r] - aug[r, col] * aug[col]) % 7
    invM = aug[:, d:]
    assert np.array_equal((M @ invM) % 7, np.eye(d, dtype=int))
    return invM


def exact_F_iv(M: np.ndarray, s_iv) -> mp.iv.mpf:
    d = M.shape[0]
    tot = mp.iv.mpf(0)
    for z in itertools.product(range(7), repeat=d):
        pz = mp.iv.mpf(1)
        for zi in z:
            pz *= s_iv[zi]
        if iv_hi(pz) == 0.0:
            continue
        pmz = mp.iv.mpf(1)
        for r in range(d):
            val = sum(int(M[r, c]) * z[c] for c in range(d)) % 7
            pmz *= s_iv[val]
        tot += pz * pmz
    return tot


def h_renyi_iv(q_iv, alpha_iv) -> mp.iv.mpf:
    return mp.iv.log(sum(qx ** alpha_iv for qx in q_iv)) / (1 - alpha_iv)


def c93p_bound_from_H2(H2_iv, q_iv, sp: int, beta_iv) -> mp.iv.mpf:
    # F(M) <= exp(-(beta/2) * (H2 - sp * H_{1/(1+beta)}(q)))
    H_q = h_renyi_iv(q_iv, mp.iv.mpf(1) / (1 + beta_iv))
    return mp.iv.exp(-(beta_iv / 2) * (H2_iv - sp * H_q))


def col_H2_iv(entries: list[int], hat_q) -> mp.iv.mpf:
    # Exact H_2(sum entries[i] * X_i) = -ln((1/7) * sum_{u in F_7} prod_i hat_q(entries[i]*u)^2)
    s_l2 = mp.iv.mpf(0)
    for u in range(7):
        prod_u = mp.iv.mpf(1)
        for a in entries:
            prod_u *= hat_q[(a * u) % 7] ** 2
        s_l2 += prod_u
    return -mp.iv.log(s_l2 / 7)


# ---------------------------------------------------------------------------
# Block 1: Thm S26-C11-1 (M_3 Regression, Nullity 4-View, Zero-Penalty Hub-Dropping)
# ---------------------------------------------------------------------------
def audit_block1_c11_1(cert: dict, Q: dict, raw_bosses: dict) -> dict:
    t1 = cert["thm_C11_1_hub_dropping_and_nullity"]
    q5, q_dual, s_iv = Q["q5"], Q["q_dual"], Q["s"]
    max_diff = 0.0

    # 1) Permanent M_3 star-shear regression in iv(50)
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=int)
    F_M3 = exact_F_iv(M3, s_iv)
    F_M3T = exact_F_iv(M3.T, s_iv)
    max_diff = max(max_diff, assert_iv_close(F_M3, t1["M3_regression"]["F_M3_iv"], 1e-11, "F_M3"))
    max_diff = max(max_diff, assert_iv_close(F_M3T, t1["M3_regression"]["F_M3T_iv"], 1e-11, "F_M3T"))
    max_diff = max(max_diff, assert_iv_close(F_M3 - F_M3T, t1["M3_regression"]["gap_iv"], 1e-11, "M3_gap"))

    # 2) Fresh 100 Nullity 4-View Invariance checks on random GL_d(F_7) (d=6, 8)
    rng = np.random.default_rng(1101)
    nullity_checked = 0
    for d in (6, 8):
        for _ in range(50):
            while True:
                M = rng.integers(0, 7, size=(d, d))
                if rank_mod7(M) == d:
                    break
            invM = mat_inv_mod7(M)
            k = int(rng.integers(1, d))
            S = sorted(rng.choice(d, size=k, replace=False).tolist())
            T = sorted(rng.choice(d, size=k, replace=False).tolist())
            Sc = [i for i in range(d) if i not in S]
            Tc = [i for i in range(d) if i not in T]
            rk1 = rank_mod7(M[np.ix_(Tc, S)])
            rk2 = rank_mod7(invM[np.ix_(Sc, T)])
            assert rk1 == rk2, f"Nullity violation: {rk1} != {rk2}"
            nullity_checked += 1

    # 3) Single-col wt=2 rho_H2 in iv(50) for q_dual & q_5
    for q_key, q_iv, hq in (("q_dual", q_dual, Q["hat_qd"]), ("q_5", q5, Q["hat_q5"])):
        ref = t1["wt2_rho_H2"][q_key]
        min_H2 = min((col_H2_iv([a, b], hq) for a in range(1, 7) for b in range(1, 7)), key=lambda z: iv_lo(z))
        H1 = -sum(qx * mp.iv.log(qx) for qx in q_iv)
        beta_iv = mp.iv.mpf(str(ref["best_beta"]))
        rho_H2 = c93p_bound_from_H2(min_H2, q_iv, 1, beta_iv)
        max_diff = max(max_diff, assert_iv_close(min_H2, ref["min_H2_wt2_iv"], 1e-11, f"minH2_{q_key}"))
        max_diff = max(max_diff, assert_iv_close(H1, ref["H1_iv"], 1e-11, f"H1_{q_key}"))
        max_diff = max(max_diff, assert_iv_close(rho_H2, ref["rho_H2_iv"], 1e-11, f"rhoH2_{q_key}"))
        assert iv_hi(rho_H2) < 1.0

    # 4) Concrete Hub-Dropping replay on raw HubHeavy_Sublin_d24!
    hb_row = next(r for r in cert["thm_C11_4_forge11b_boss_kills"]["bosses"] if r["name"] == "HubHeavy_Sublin_d24")
    hd = hb_row["hub_dropping_iv50"]
    assert (hd["view"], hd["twin"]) in VALID_4_PAIRS
    M_hb = raw_bosses["HubHeavy_Sublin_d24"]
    invM_hb = mat_inv_mod7(M_hb)
    A_hb = {"M": M_hb, "M^-1": invM_hb, "M^T": M_hb.T % 7, "M^-T": invM_hb.T % 7}[hd["view"]]
    hubs = set(hd["hubs_dropped"])
    light_rows = [r for r in range(24) if r not in hubs]
    disj_cols = hd["disjoint_cols"]
    assert len(disj_cols) == hd["m_disjoint"] == 10
    seen_light = set()
    H2_total = mp.iv.mpf(0)
    hq_hb = Q["hat_qd"] if hd["twin"] == "q_dual" else Q["hat_q5"]
    q_hb = q_dual if hd["twin"] == "q_dual" else q5
    for c_idx in disj_cols:
        supp_L = [r for r in light_rows if A_hb[r, c_idx] != 0]
        assert len(supp_L) >= 2, f"HubDrop col {c_idx} has weight < 2 on light rows!"
        assert not (seen_light & set(supp_L)), f"HubDrop overlapping light rows on col {c_idx}!"
        seen_light.update(supp_L)
        H2_total += col_H2_iv([int(A_hb[r, c_idx]) for r in supp_L], hq_hb)
    beta_hd = mp.iv.mpf(str(hd["best_beta"]))
    ub_hd = c93p_bound_from_H2(H2_total, q_hb, len(disj_cols), beta_hd)
    root_hd = ub_hd ** (mp.iv.mpf(1) / 24)
    max_diff = max(max_diff, assert_iv_close(ub_hd, hd["ub_iv"], 1e-11, "hubdrop_ub"))
    max_diff = max(max_diff, assert_iv_close(root_hd, hd["root_d_iv"], 1e-11, "hubdrop_root"))

    return {"PASS": True, "max_iv_diff": max_diff, "nullity_checks": nullity_checked, "hubdrop_root": iv_hi(root_hd)}


# ---------------------------------------------------------------------------
# Block 2: Thm S26-C11-2 (Exact MacWilliams Duality, McDiarmid, Stirling Rigidity)
# ---------------------------------------------------------------------------
def audit_block2_c11_2(cert: dict, Q: dict) -> dict:
    t2 = cert["thm_C11_2_macwilliams_mcdiarmid_stirling"]
    q5, q_dual = Q["q5"], Q["q_dual"]
    max_diff = 0.0

    # 1) Direct 50-digit MacWilliams Poisson-Summation verification on 12 fresh d=3 matrices!
    rng = np.random.default_rng(1102)
    mw_max_err = 0.0
    p_iv = mp.iv.mpf("0.17")
    for idx in range(12):
        while True:
            A = rng.integers(0, 7, size=(3, 3))
            if rank_mod7(A) == 3:
                break
        hq = Q["hat_qd"] if idx % 2 == 0 else Q["hat_q5"]
        qq = Q["qd_conv"] if idx % 2 == 0 else Q["q5_conv"]
        # LHS: sum_{xi in F_7^3} p^{||xi||_0} prod_i hat_q((A xi)_i)^2
        lhs = mp.iv.mpf(0)
        for xi in itertools.product(range(7), repeat=3):
            wt_xi = sum(1 for x in xi if x != 0)
            term = p_iv ** wt_xi
            for i in range(3):
                val = (int(A[i, 0]) * xi[0] + int(A[i, 1]) * xi[1] + int(A[i, 2]) * xi[2]) % 7
                term *= hq[val] ** 2
            lhs += term
        # RHS: (1+6p)^3 * E_{V ~ (q*q)^3}[ ((1-p)/(1+6p))^{||A^T V||_0} ]
        rhs = mp.iv.mpf(0)
        ratio = (1 - p_iv) / (1 + 6 * p_iv)
        AT = A.T % 7
        for v in itertools.product(range(7), repeat=3):
            pv = qq[v[0]] * qq[v[1]] * qq[v[2]]
            wt_atv = 0
            for j in range(3):
                val = (int(AT[j, 0]) * v[0] + int(AT[j, 1]) * v[1] + int(AT[j, 2]) * v[2]) % 7
                if val != 0:
                    wt_atv += 1
            rhs += pv * (ratio ** wt_atv)
        rhs *= (1 + 6 * p_iv) ** 3
        err = max(abs(iv_lo(lhs - rhs)), abs(iv_hi(lhs - rhs)))
        mw_max_err = max(mw_max_err, err)
        assert err < 1e-46, f"MacWilliams error {err}"

    # 2) Verify ALL Stirling & McDiarmid constants for q_dual & q_5 in iv(50)!
    ln7 = mp.iv.log(7)
    for q_key, q_iv, hq in (("q_dual", q_dual, Q["hat_qd"]), ("q_5", q5, Q["hat_q5"])):
        ref = t2["stirling_and_mcdiarmid"][q_key]
        H1 = -sum(qx * mp.iv.log(qx) for qx in q_iv)
        C0 = 7 * mp.iv.exp(-H1)
        c0 = C0 - 1
        rho = max(hq[1:], key=lambda z: iv_hi(z))
        tau_mw = (7 - C0) / 7
        min_H2_wt2 = min((col_H2_iv([a, b], hq) for a in range(1, 7) for b in range(1, 7)), key=lambda z: iv_lo(z))
        min_pr_nz = 1 - mp.iv.exp(-min_H2_wt2)
        gap_wt2 = min_pr_nz - tau_mw
        gap_large_b = mp.iv.mpf(6) / 7 - tau_mw
        max_gam = mp.iv.log(6 / c0) / (2 * mp.iv.log(1 / rho))

        # Solve t*(1 + ln(6/t)) = c0 for c1 < 6 < c2 at 55-digit precision
        c0_m = iv_mid(c0)
        lo1, hi1 = mp.mpf("1e-4"), mp.mpf("6")
        for _ in range(200):
            mid = (lo1 + hi1) / 2
            if mid * (1 + mp.log(6 / mid)) < c0_m:
                lo1 = mid
            else:
                hi1 = mid
        c1_iv = mp.iv.mpf([lo1, hi1])
        lo2, hi2 = mp.mpf("6"), mp.mpf("30")
        for _ in range(200):
            mid = (lo2 + hi2) / 2
            if mid * (1 + mp.log(6 / mid)) > c0_m:
                lo2 = mid
            else:
                hi2 = mid
        c2_iv = mp.iv.mpf([lo2, hi2])
        K0_iv = c0 / c1_iv
        scale_ii_iv = K0_iv / ln7

        for k_name, val in (
            ("C0_iv", C0), ("c0_iv", c0), ("rho_iv", rho), ("tau_mw_iv", tau_mw),
            ("min_pr_nz_wt2_iv", min_pr_nz), ("gap_wt2_iv", gap_wt2), ("gap_large_b_iv", gap_large_b),
            ("c1_iv", c1_iv), ("c2_iv", c2_iv), ("max_gamma_over_alpha_iv", max_gam),
            ("K0_iv", K0_iv), ("scale_ii_dim_slope_iv", scale_ii_iv),
        ):
            max_diff = max(max_diff, assert_iv_close(val, ref[k_name], 1e-11, f"{q_key}.{k_name}"))

    return {"PASS": True, "macwilliams_max_err": mw_max_err, "max_iv_diff": max_diff}


# ---------------------------------------------------------------------------
# Block 3: Thm S26-C11-3 (Deterministic Small-p Kill of Linear-Rank I_d + U V^T & TwinExpander)
# ---------------------------------------------------------------------------
def audit_block3_c11_3(cert: dict, Q: dict) -> dict:
    t3 = cert["thm_C11_3_deterministic_linrank_and_twinexpander"]
    q5, q_dual = Q["q5"], Q["q_dual"]
    ln7 = mp.iv.log(7)
    max_diff = 0.0

    for q_key, q_iv, hq, qq in (
        ("q_dual", q_dual, Q["hat_qd"], Q["qd_conv"]),
        ("q_5", q5, Q["hat_q5"], Q["q5_conv"]),
    ):
        ref = t3["linear_rank_Id_plus_UVT"][q_key]
        H1 = -sum(qx * mp.iv.log(qx) for qx in q_iv)
        c0 = 7 * mp.iv.exp(-H1) - 1
        rho_q = max(hq[1:], key=lambda z: iv_hi(z))
        r_q = sum(hq[u] ** 2 for u in range(1, 7))
        gamma_max = max((7 * qq[b] - 1 for b in range(1, 7)), key=lambda z: iv_hi(z))
        delta_V_crit = (r_q - c0) / (r_q - gamma_max)
        rho_max_slope = (2 * mp.iv.log(1 / rho_q)) / ln7

        for k_name, val in (
            ("r_q_iv", r_q), ("gamma_max_iv", gamma_max),
            ("delta_V_crit_iv", delta_V_crit), ("rho_max_slope_iv", rho_max_slope),
        ):
            max_diff = max(max_diff, assert_iv_close(val, ref[k_name], 1e-11, f"c11_3.{q_key}.{k_name}"))

        for bm in ref["benchmarks"]:
            rho_bm = mp.iv.mpf(str(bm["rho"]))
            dU = mp.iv.mpf(str(bm["delta_U"]))
            dV = mp.iv.mpf(str(bm["delta_V"]))
            p_bm = mp.iv.mpf(str(bm["p"]))
            beta_bm = mp.iv.mpf(str(bm["beta"]))
            H_b = h_renyi_iv(q_iv, mp.iv.mpf(1) / (1 + beta_bm))
            C_b = 7 * mp.iv.exp(-H_b)
            denom = 1 + p_bm * (C_b - 1)
            term1 = (mp.iv.mpf(7) ** (-rho_bm)) * (1 + p_bm * r_q) / denom
            term2 = ((1 + p_bm * r_q) ** (1 - dV)) * ((1 + p_bm * gamma_max) ** dV) / denom
            term3 = (mp.iv.mpf(7) ** rho_bm) * ((1 + p_bm * r_q) ** (1 - dU)) * (((1 - p_bm) * (rho_q ** 2) + p_bm * (1 + r_q)) ** dU) / denom
            max_diff = max(max_diff, assert_iv_close(term1, bm["term1_iv"], 1e-11, "term1"))
            max_diff = max(max_diff, assert_iv_close(term2, bm["term2_iv"], 1e-11, "term2"))
            max_diff = max(max_diff, assert_iv_close(term3, bm["term3_iv"], 1e-11, "term3"))
            mx = max(iv_hi(term1), iv_hi(term2), iv_hi(term3))
            assert mx < 1.0
            f_root = mx ** (float(bm["beta"]) / 2.0)
            assert abs(f_root - bm["F_root_d_asymp_ub"]) < 1e-11

    # Verify TwinExpander left-half b_eff >= 3 asymptotic contraction via q_dual:
    # From C9-3+: ((1 + 6 rho_qd^6) / C_beta)^{beta/2} optimized over beta in (0, 0.5]
    rho_qd = max(Q["hat_qd"][1:], key=lambda z: iv_hi(z))
    best_twin = mp.iv.mpf(1)
    for b_int in range(1, 2001):
        b_iv = mp.iv.mpf(b_int) / 4000
        H_b = h_renyi_iv(q_dual, mp.iv.mpf(1) / (1 + b_iv))
        C_b = 7 * mp.iv.exp(-H_b)
        val = ((1 + 6 * (rho_qd ** 6)) / C_b) ** (b_iv / 2)
        if iv_hi(val) < iv_hi(best_twin):
            best_twin = val
    # Our finer beta grid can be slightly tighter than Dual's witness beta; verify soundness & proximity
    ref_twin_lo = float(mp.mpf(t3["twin_expander_left_half_beff3_iv"][0]))
    assert iv_hi(best_twin) <= ref_twin_lo + 1e-11 and abs(iv_hi(best_twin) - ref_twin_lo) < 1e-5

    return {"PASS": True, "max_iv_diff": max_diff, "twin_beff3_hi": iv_hi(best_twin)}


# ---------------------------------------------------------------------------
# Block 4: Thm S26-C11-4 (10/10 Raw forge11b Exact 7^{s'} Type-Counted Parseval Replay)
# ---------------------------------------------------------------------------
def audit_block4_c11_4(cert: dict, Q: dict, raw_bosses: dict) -> dict:
    t4 = cert["thm_C11_4_forge11b_boss_kills"]
    bosses = t4["bosses"]
    assert t4["n_bosses"] == 10 and t4["n_killed"] == 10 and len(bosses) == 10
    q5, q_dual = Q["q5"], Q["q_dual"]
    max_diff = 0.0

    for row in bosses:
        name = row["name"]
        d = row["d"]
        M = raw_bosses[name]
        assert M.shape == (d, d)
        invM = mat_inv_mod7(M)
        assert abs(float(np.count_nonzero(M)) / d - row["avg_deg_M"]) < 1e-12
        assert abs(float(np.count_nonzero(invM)) / d - row["avg_deg_Minv"]) < 1e-12

        bc = row["best_c9_3plus_iv50"]
        assert (bc["view"], bc["twin"]) in VALID_4_PAIRS, f"INVALID 4-PAIR: {name}"
        A = {"M": M, "M^-1": invM, "M^T": M.T % 7, "M^-T": invM.T % 7}[bc["view"]]
        cols = bc["cols"]
        sp = bc["sp"]
        assert len(cols) == sp
        W = A[:, cols] % 7  # d x sp

        # Exact enumeration over all 7^{sp} vectors xi in F_7^{sp} via fast numpy matmul!
        n_xi = 7 ** sp
        Xi = np.empty((n_xi, sp), dtype=np.int16)
        idx = np.arange(n_xi, dtype=np.int64)
        for j in range(sp - 1, -1, -1):
            Xi[:, j] = idx % 7
            idx //= 7
        Wxi = (Xi @ W.T) % 7  # n_xi x d
        # Collapse symmetric counts (c_0, c_{+-1}, c_{+-2}, c_{+-3}) for exact iv(50) evaluation!
        wts = np.count_nonzero(Wxi, axis=1)
        d_min = int(np.min(wts[1:]))
        assert d_min == bc["d_min"], f"{name}: d_min {d_min} != {bc['d_min']}"

        c1 = np.sum((Wxi == 1) | (Wxi == 6), axis=1)
        c2 = np.sum((Wxi == 2) | (Wxi == 5), axis=1)
        c3 = np.sum((Wxi == 3) | (Wxi == 4), axis=1)
        type_counts = Counter(zip(c1.tolist(), c2.tolist(), c3.tolist()))
        assert len(type_counts) == bc["n_unique_types"]

        hq = Q["hat_qd"] if bc["twin"] == "q_dual" else Q["hat_q5"]
        q_iv = q_dual if bc["twin"] == "q_dual" else q5
        h1_sq = hq[1] ** 2
        h2_sq = hq[2] ** 2
        h3_sq = hq[3] ** 2

        sum_l2 = mp.iv.mpf(0)
        for (k1, k2, k3), cnt in type_counts.items():
            sum_l2 += cnt * (h1_sq ** k1) * (h2_sq ** k2) * (h3_sq ** k3)
        H2_nu = -mp.iv.log(sum_l2 / (7 ** sp))
        beta_iv = mp.iv.mpf(str(bc["best_beta"]))
        ub_iv = c93p_bound_from_H2(H2_nu, q_iv, sp, beta_iv)
        root_iv = ub_iv ** (mp.iv.mpf(1) / d)

        max_diff = max(max_diff, assert_iv_close(H2_nu, bc["H2_nu_iv"], 1e-11, f"{name}.H2"))
        max_diff = max(max_diff, assert_iv_close(ub_iv, bc["ub_iv"], 1e-11, f"{name}.ub"))
        max_diff = max(max_diff, assert_iv_close(root_iv, bc["root_d_iv"], 1e-11, f"{name}.root"))
        assert iv_hi(ub_iv) < 1.0

    return {"PASS": True, "bosses_replayed": 10, "invalid_pairs": 0, "max_iv_diff": max_diff}


# ---------------------------------------------------------------------------
# Block 5: Thm S26-C11-5 ({0,3} Product Trap + Constructive P_5 Seal) & Hygiene
# ---------------------------------------------------------------------------
def audit_block5_c11_5_and_hygiene(cert: dict) -> dict:
    mp.mp.dps = 55
    mp.iv.dps = 50
    pi = mp.iv.pi
    c = [mp.iv.cos(2 * pi * k / 7) for k in range(7)]
    cp = mp.iv.cos(pi / 7)
    v = 7 * cp / (1 + cp)
    a_star = 1 / (2 * cp)
    A2 = -1 / (2 * c[2])
    sig3 = -1 / (2 * c[1])
    max_diff = 0.0

    t5 = cert["thm_C11_5_q1q2_product_gate_and_p5_seal"]
    c1_ref = t5["C1_03_exact_iv50"]

    # 1) Exact 1D evaluation on C_1 = {0, 3} subset Z_7
    C1 = (0, 3)
    k_w1 = [mp.iv.mpf(1), a_star, mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), a_star]
    k_w2 = [mp.iv.mpf(1), mp.iv.mpf(0), a_star, mp.iv.mpf(0), mp.iv.mpf(0), a_star, mp.iv.mpf(0)]
    k_a2 = [mp.iv.mpf(1), A2, mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), A2]
    k_a2g2 = [mp.iv.mpf(1), mp.iv.mpf(0), A2, mp.iv.mpf(0), mp.iv.mpf(0), A2, mp.iv.mpf(0)]
    k_s3 = [mp.iv.mpf(1), sig3, mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), mp.iv.mpf(0), sig3]

    def eval_1d(ker):
        return [sum(ker[(y - x) % 7] for x in C1) for y in range(7)]

    Lw1 = eval_1d(k_w1)
    Lw2 = eval_1d(k_w2)
    U2 = eval_1d(k_w2)
    mU2 = sum(U2) / 7
    U2 = [u / mU2 for u in U2]
    Y2 = eval_1d(k_a2)
    mY2 = sum(Y2) / 7
    Y2 = [y / mY2 for y in Y2]
    Y2g2 = eval_1d(k_a2g2)
    mY2g2 = sum(Y2g2) / 7
    Y2g2 = [y / mY2g2 for y in Y2g2]
    Y3 = eval_1d(k_s3)

    assert all(iv_hi(abs(Lw1[x] - 1)) < 1e-48 and iv_hi(abs(Lw2[x] - 1)) < 1e-48 for x in C1)
    assert all(iv_hi(abs(Y3[x] - 1)) < 1e-48 for x in C1)
    max_Y2 = max(Y2, key=lambda z: iv_hi(z))
    Y2_on_C = Y2[0]
    assert iv_hi(abs(Y2[0] - Y2[3])) < 1e-48
    E_Y2Y3sq_ratio = sum(Y2[y] * (Y3[y] ** 2) for y in range(7)) / sum(Y3[y] ** 2 for y in range(7))
    E_U2Y2sq = sum(U2[y] * (Y2[y] ** 2) for y in range(7)) / 7
    E_Y2Y2g2Y3 = sum(Y2[y] * Y2g2[y] * Y3[y] for y in range(7)) / 7

    for k_name, val in (
        ("max_Y2_iv", max_Y2), ("Y2_on_C_iv", Y2_on_C),
        ("E_Y2Y3sq_over_E_Y3sq_iv", E_Y2Y3sq_ratio),
        ("E_U2Y2sq_iv", E_U2Y2sq), ("E_Y2_Y2g2_Y3_iv", E_Y2Y2g2Y3),
    ):
        max_diff = max(max_diff, assert_iv_close(val, c1_ref[k_name], 1e-11, f"C1.{k_name}"))

    # 2) Constructive P_5^{boxtimes n} single-ball all-t L_{w_t} seal!
    p5_ref = t5["P5_single_ball_constructive_seal"]
    b5_avg = 5 * v / 7
    # Gen 21 distance-3 2-packing lower bound: vartheta(C_7) / (7 / vartheta(C_7)) = vartheta^2 / 7
    b5_min_g21 = (v * v) / 7
    max_diff = max(max_diff, assert_iv_close(b5_avg, p5_ref["b5_avg_iv"], 1e-11, "b5_avg"))
    max_diff = max(max_diff, assert_iv_close(b5_min_g21, p5_ref["b5_min_gen21_iv"], 1e-11, "b5_min"))

    # Verify BOTH explicit product independent sets A' subset {-1,+1}^{I_1} x {wt=p2 in {-2,0,+2}^{I_2}}:
    # Note {-1, +1} has distance 2 (non-edge in P_5!), and {-2, 0, +2} has pairwise distances 2, 4 (all non-edges in P_5!)
    # So A' is AUTOMATICALLY an independent set of P_5^{boxtimes n}!
    # Size of A' with |I_1| = p1*n, |I_2| = (p0+p2)*n, wt p2*n on I_2:
    #   |A'| = 2^{p1 n} * C((p0+p2)n, p2 n) * 2^{p2 n}  =>  base = 2^{p1+p2} * (p0+p2)^{p0+p2} / (p0^{p0} p2^{p2})!
    # All-t L_{w_t}(0) <= 1 requires |A'| * (t a_*)^{p1 n} * ((1-t) a_*)^{p2 n} <= 1 for ALL t in [0, 1]
    # Maximized over t at t = p1 / (p1 + p2) => cap base = a_*^{-(p1+p2)} * ((p1+p2)^{p1+p2} / (p1^{p1} p2^{p2}))!
    for w_key, w_ref in p5_ref["witnesses"].items():
        p0 = mp.iv.mpf(str(w_ref["p0"]))
        p1 = mp.iv.mpf(str(w_ref["p1"]))
        p2 = mp.iv.mpf(str(w_ref["p2"]))
        assert abs(iv_mid(p0 + p1 + p2) - 1) < mp.mpf("1e-45")
        ind_base = (mp.iv.mpf(2) ** (p1 + p2)) * ((p0 + p2) ** (p0 + p2)) / ((p0 ** p0) * (p2 ** p2))
        lwt_cap = (a_star ** (-(p1 + p2))) * ((p1 + p2) ** (p1 + p2)) / ((p1 ** p1) * (p2 ** p2))
        max_diff = max(max_diff, assert_iv_close(ind_base, w_ref["constructive_ind_base_iv"], 1e-11, f"{w_key}.ind"))
        max_diff = max(max_diff, assert_iv_close(lwt_cap, w_ref["all_t_Lwt_base_iv"], 1e-11, f"{w_key}.lwt"))
        ach = min(iv_lo(ind_base), iv_lo(lwt_cap))
        assert abs(ach - w_ref["certified_achievable_lo"]) < 1e-11
        assert ach > iv_hi(b5_avg)

    # 3) Dual Cycle 11 Hygiene
    assert cert.get("ALL_CERTIFIED") is True
    pyc = list(DUAL_DIR.rglob("*.pyc"))
    pycache = [p for p in DUAL_DIR.rglob("__pycache__") if p.is_dir()]
    elfs = []
    for p in DUAL_DIR.rglob("*"):
        if p.is_file():
            with p.open("rb") as fh:
                if fh.read(4) == b"\x7fELF":
                    elfs.append(str(p))
    scratch_dual = list((ROOT / "scratch").glob("dual*")) if (ROOT / "scratch").exists() else []
    assert not pyc and not pycache and not elfs and not scratch_dual

    return {
        "PASS": True,
        "max_iv_diff": max_diff,
        "files_in_dual_c11": len([p for p in DUAL_DIR.iterdir() if p.is_file()]),
        "pyc": 0, "pycache": 0, "elf": 0, "scratch_dual": 0,
    }


def main() -> None:
    t0 = time.time()
    print("=== Stage 26 Cycle 11 Phase B: Zero-Shared-Code Independent Audit of Dual ===", flush=True)
    cert = json.loads((DUAL_DIR / "cycle11_cert_out.json").read_text())
    f11b = json.loads((PRIMAL_DIR / "forge11b_option11b_rank_expander_bosses.json").read_text())
    raw_bosses = {row["name"]: np.array(row["M"], dtype=int) % 7 for row in f11b["option11b_bosses"]}
    Q = build_q5_qdual_iv()

    b1 = audit_block1_c11_1(cert, Q, raw_bosses)
    print(
        f"  [PASS 1/5] Thm S26-C11-1: M_3 regression + {b1['nullity_checks']}/100 Nullity 4-view + wt2 rho_H2 + "
        f"HubHeavy_d24 HubDrop={b1['hubdrop_root']:.6f}^24 (iv50 diff={b1['max_iv_diff']:.2e})",
        flush=True,
    )

    b2 = audit_block2_c11_2(cert, Q)
    print(
        f"  [PASS 2/5] Thm S26-C11-2: 12/12 fresh MacWilliams iv(50) err={b2['macwilliams_max_err']:.2e}, "
        f"all 24 Stirling/McDiarmid constants diff={b2['max_iv_diff']:.2e}",
        flush=True,
    )

    b3 = audit_block3_c11_3(cert, Q)
    print(
        f"  [PASS 3/5] Thm S26-C11-3: linear-rank I+UV^T (3/3 asymp benchmarks) + TwinExpander={b3['twin_beff3_hi']:.6f} "
        f"(iv50 diff={b3['max_iv_diff']:.2e})",
        flush=True,
    )

    b4 = audit_block4_c11_4(cert, Q, raw_bosses)
    print(
        f"  [PASS 4/5] Thm S26-C11-4: 10/10 raw forge11b bosses replayed in exact 7^s' iv(50) "
        f"(0/10 invalid 4-pairs, diff={b4['max_iv_diff']:.2e})",
        flush=True,
    )

    b5 = audit_block5_c11_5_and_hygiene(cert)
    print(
        f"  [PASS 5/5] Thm S26-C11-5 & Hygiene: C1={{0,3}} + 2/2 constructive P_5 seals (diff={b5['max_iv_diff']:.2e}), "
        f"{b5['files_in_dual_c11']} clean files, 0 pyc/pycache/ELF/scratch",
        flush=True,
    )

    elapsed = round(time.time() - t0, 3)
    out = {
        "ALL_PASS": True,
        "blocks_passed": "5/5",
        "elapsed_sec": elapsed,
        "block1_c11_1": b1,
        "block2_c11_2": b2,
        "block3_c11_3": b3,
        "block4_c11_4": b4,
        "block5_c11_5_and_hygiene": b5,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"=== DUAL CYCLE 11 AUDIT COMPLETE: ALL_PASS=True (5/5) in {elapsed:.2f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
