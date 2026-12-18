r"""
Stage 26 Cycle 12 — 100% Zero-Shared-Code Independent Audit of Dual Track (`cross-field-synth`).
Reads ONLY pure-data JSON (`dual/cycle12_quorum/cycle12_dual_cert_out.json` + raw `forge12b` matrices);
NEVER imports or reads any `.py` from `dual/` or `primal/`.
Runs 5 exhaustive independent re-derivations in 55-digit `mpmath.iv(55)` under `-B -W error`:
  1. Thm S26-C12-1: Permanent M_3 regression, 3-way Spectral-Doeblin on fresh GL_3(F_7), t=4 row-basis Edmonds all-d benchmark.
  2. Thm S26-C12-2: 100% zero-frozen & 91.710% pure-ternary mixtures + exhaustive F_7 Littlewood-Offord + exact 729-state B counterexample.
  3. Thm S26-C12-3: BlockSplit alpha_crit & Haar Spectral-Doeblin contraction factors.
  4. Thm S26-C12-4: Exact 55-digit 7^{s'} Parseval replay of ALL 17/17 raw `forge12b` boundary bosses (0 invalid pairs!).
  5. Thm S26-C12-5 & Hygiene: Multi-ball Z_3 seal + all 11 FACES/DIRECTIONAL/POSTERIOR constants + Dual folder hygiene.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter
from itertools import combinations
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
DUAL_DIR = ROOT / "dual" / "cycle12_quorum"
PRIMAL_F12B = ROOT / "primal" / "cycle12_quorum" / "forge12b_option12b_doeblin_edmonds_bosses.json"
OUT_PATH = ROOT / "synth" / "cycle12_quorum" / "audit_cycle12_dual_out.json"

VALID_4_PAIRS = {("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")}


def iv_lo(x: mp.iv.mpf) -> mp.mpf:
    return mp.mpf(x._mpi_[0])


def iv_hi(x: mp.iv.mpf) -> mp.mpf:
    return mp.mpf(x._mpi_[1])


def iv_mid(x: mp.iv.mpf) -> mp.mpf:
    return (iv_lo(x) + iv_hi(x)) / 2


def assert_iv_close(iv_val: mp.iv.mpf, ref_pair: list[str], tol: float, label: str) -> float:
    lo_r, hi_r = mp.mpf(ref_pair[0]), mp.mpf(ref_pair[1])
    diff = float(max(abs(iv_lo(iv_val) - lo_r), abs(iv_hi(iv_val) - hi_r)))
    assert diff < tol, f"{label}: iv=[{iv_lo(iv_val)}, {iv_hi(iv_val)}] vs ref={ref_pair}, diff={diff:.3e}"
    return diff


def h2_iv(x: mp.iv.mpf) -> mp.iv.mpf:
    return -(x * mp.iv.log(x) + (1 - x) * mp.iv.log(1 - x))


def kl_bern_iv(p: mp.iv.mpf, q: mp.iv.mpf) -> mp.iv.mpf:
    return p * mp.iv.log(p / q) + (1 - p) * mp.iv.log((1 - p) / (1 - q))


def h_renyi_iv(q_iv: list[mp.iv.mpf], alpha: mp.iv.mpf) -> mp.iv.mpf:
    return mp.iv.log(sum(qx ** alpha for qx in q_iv)) / (1 - alpha)


def gf7_rank(mat: np.ndarray) -> int:
    A = (mat.copy() % 7).astype(int)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), 5, 7)
        A[r] = (A[r] * inv) % 7
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % 7
        r += 1
    return r


def gf7_inv(mat: np.ndarray) -> np.ndarray:
    d = mat.shape[0]
    aug = np.hstack([(mat.copy() % 7).astype(int), np.eye(d, dtype=int)])
    for c in range(d):
        piv = -1
        for i in range(c, d):
            if aug[i, c] != 0:
                piv = i
                break
        assert piv >= 0
        if piv != c:
            aug[[c, piv]] = aug[[piv, c]]
        inv = pow(int(aug[c, c]), 5, 7)
        aug[c] = (aug[c] * inv) % 7
        for i in range(d):
            if i != c and aug[i, c] != 0:
                aug[i] = (aug[i] - aug[i, c] * aug[c]) % 7
    inv_m = aug[:, d:]
    assert np.all((mat @ inv_m) % 7 == np.eye(d, dtype=int))
    return inv_m


def build_q_objects() -> dict:
    mp.mp.dps = 65
    mp.iv.dps = 55
    pi = mp.iv.pi
    c = [mp.iv.cos(2 * pi * k / 7) for k in range(7)]
    S5 = (0, 1, 2, 5, 6)
    h = [sum(c[(k * x) % 7] for x in S5) for k in range(7)]
    q5 = [(hk * hk) / 35 for hk in h]
    s5 = [mp.iv.sqrt(qx) for qx in q5]
    sq7 = mp.iv.sqrt(7)
    s_dual = [sum(s5[x] * c[(u * x) % 7] for x in range(7)) / sq7 for u in range(7)]
    q_dual = [sd * sd for sd in s_dual]
    hat_q5 = [sum(q5[x] * c[(u * x) % 7] for x in range(7)) for u in range(7)]
    hat_qd = [sum(q_dual[x] * c[(u * x) % 7] for x in range(7)) for u in range(7)]
    q5_c = [sum(q5[x] * q5[(v - x) % 7] for x in range(7)) for v in range(7)]
    qd_c = [sum(q_dual[x] * q_dual[(v - x) % 7] for x in range(7)) for v in range(7)]
    return dict(q5=q5, s5=s5, q_dual=q_dual, s_dual=s_dual, hat_q5=hat_q5, hat_qd=hat_qd, q5_c=q5_c, qd_c=qd_c)


def exact_F_iv(M: np.ndarray, s_iv: list[mp.iv.mpf]) -> mp.iv.mpf:
    d = M.shape[0]
    tot = mp.iv.mpf(0)
    for z in itertools.product(range(7), repeat=d):
        pz = mp.iv.mpf(1)
        for zi in z:
            pz *= s_iv[zi]
        pmz = mp.iv.mpf(1)
        for r in range(d):
            val = sum(int(M[r, c]) * z[c] for c in range(d)) % 7
            pmz *= s_iv[val]
        tot += pz * pmz
    return tot


def audit_1_c12_1(cert: dict, Q: dict) -> dict:
    t1 = cert["thm_C12_1_spectral_doeblin_and_edmonds"]
    max_diff = 0.0

    # 1. Permanent #104 M_3 regression
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=int)
    F_M3 = exact_F_iv(M3, Q["s5"])
    F_M3T = exact_F_iv(M3.T, Q["s5"])
    max_diff = max(max_diff, assert_iv_close(F_M3, t1["M3_regression"]["F_M3_iv"], 1e-10, "F_M3"))
    max_diff = max(max_diff, assert_iv_close(F_M3T, t1["M3_regression"]["F_M3T_iv"], 1e-10, "F_M3T"))
    max_diff = max(max_diff, assert_iv_close(F_M3 - F_M3T, t1["M3_regression"]["gap_iv"], 1e-10, "M3_gap"))

    # 2. Brand-new 3x3 invertible matrix 3-way Spectral-Doeblin exact identity in iv(55)!
    A_fresh = np.array([[2, 1, 4], [1, 5, 2], [3, 0, 1]], dtype=int)
    assert gf7_rank(A_fresh) == 3
    theta_spec_qd = 1 - Q["hat_qd"][1] ** 2
    theta_spec_q5 = 1 - Q["hat_q5"][1] ** 2
    max_3way_err = 0.0
    for theta_iv, p_str in ((theta_spec_qd, "0.13"), (theta_spec_q5, "0.07")):
        p_iv = mp.iv.mpf(p_str)
        # Expr 1: sum_y p^{||y||_0} (1 - theta)^{||A y||_0}
        e1 = mp.iv.mpf(0)
        for y in itertools.product(range(7), repeat=3):
            wy = sum(1 for v in y if v != 0)
            way = sum(1 for r in range(3) if sum(int(A_fresh[r, c]) * y[c] for c in range(3)) % 7 != 0)
            e1 += (p_iv ** wy) * ((1 - theta_iv) ** way)
        # Expr 2: E_{J ~ Bern(theta)^3}[ W_{ker(A_{J,.})}(p) ]
        # Expr 3: (1 + 6p)^3 * E_J E_{V_J ~ Unif(F_7^J)}[ ((1-p)/(1+6p))^{||A_{J,.}^T V_J||_0} ]
        e2 = mp.iv.mpf(0)
        e3 = mp.iv.mpf(0)
        rp = (1 - p_iv) / (1 + 6 * p_iv)
        for mask in range(8):
            J = [r for r in range(3) if (mask >> r) & 1]
            pJ = (theta_iv ** len(J)) * ((1 - theta_iv) ** (3 - len(J)))
            # Kernel weight enumerator
            w_ker = mp.iv.mpf(0)
            for y in itertools.product(range(7), repeat=3):
                if all(sum(int(A_fresh[r, c]) * y[c] for c in range(3)) % 7 == 0 for r in J):
                    w_ker += p_iv ** sum(1 for v in y if v != 0)
            e2 += pJ * w_ker
            # Dual Unif(F_7^J) expectation
            acc_v = mp.iv.mpf(0)
            for vj in itertools.product(range(7), repeat=len(J)):
                wt = 0
                for c_idx in range(3):
                    val = sum(int(A_fresh[J[idx], c_idx]) * vj[idx] for idx in range(len(J))) % 7
                    if val != 0:
                        wt += 1
                acc_v += rp ** wt
            e3 += pJ * (acc_v / (7 ** len(J)))
        e3 *= (1 + 6 * p_iv) ** 3
        err12 = float(max(abs(iv_lo(e1 - e2)), abs(iv_hi(e1 - e2))))
        err13 = float(max(abs(iv_lo(e1 - e3)), abs(iv_hi(e1 - e3))))
        max_3way_err = max(max_3way_err, err12, err13)
    assert max_3way_err < 1e-48

    # 3. Verify all q_dual & q_5 Spectral-Doeblin + t=4 row-basis Edmonds constants
    for q_key, q_iv, hq, qc in (("q_dual", Q["q_dual"], Q["hat_qd"], Q["qd_c"]), ("q_5", Q["q5"], Q["hat_q5"], Q["q5_c"])):
        ref_q = t1[q_key]
        H1 = -sum(qx * mp.iv.log(qx) for qx in q_iv)
        tau_mw = 1 - mp.iv.exp(-H1)
        delta0 = 1 - (mp.iv.mpf(7) / 6) * tau_mw
        theta_spec = 1 - hq[1] ** 2
        theta_doeb = 7 * min(qc, key=lambda z: float(iv_mid(z)))
        max_diff = max(max_diff, assert_iv_close(theta_spec, ref_q["theta_spec_iv"], 1e-10, f"{q_key}_tspec"))
        max_diff = max(max_diff, assert_iv_close(theta_doeb, ref_q["theta_doeb_iv"], 1e-10, f"{q_key}_tdoeb"))
        max_diff = max(max_diff, assert_iv_close(tau_mw, ref_q["tau_mw_iv"], 1e-10, f"{q_key}_taumw"))
        max_diff = max(max_diff, assert_iv_close(delta0, ref_q["delta0_iv"], 1e-10, f"{q_key}_delta0"))
        if q_key == "q_dual":
            t_crit = h2_iv(delta0) / (delta0 * mp.iv.log(1 / (1 - theta_spec)))
            assert float(iv_hi(t_crit)) < 4.0
            c_bad_001 = 4 * delta0 * kl_bern_iv(mp.iv.mpf("0.01"), theta_spec) - h2_iv(delta0)
            assert float(iv_lo(c_bad_001)) > 0.0
            sp3_doeb = (1 - theta_doeb) ** 3
            sp3_spec = (1 - theta_spec) ** 3
            assert float(iv_lo(sp3_doeb)) > float(iv_hi(delta0))
            assert float(iv_hi(sp3_spec)) < float(iv_lo(delta0))
            max_diff = max(max_diff, assert_iv_close(t_crit, ref_q["t_crit_spec_iv"], 1e-10, "t_crit"))
            max_diff = max(max_diff, assert_iv_close(c_bad_001, ref_q["c_bad_t4_phi001_iv"], 1e-10, "c_bad_001"))
            max_diff = max(max_diff, assert_iv_close(sp3_doeb, ref_q["sparse3_miss_doeb_iv"], 1e-10, "sp3_doeb"))
            max_diff = max(max_diff, assert_iv_close(sp3_spec, ref_q["sparse3_miss_spec_iv"], 1e-10, "sp3_spec"))

            # Verify t=4 explicit all-d benchmark!
            b = ref_q["t4_explicit_all_d_bench"]
            d0 = mp.iv.mpf(str(b["delta0_use"]))
            phi0 = mp.iv.mpf(str(b["phi0_use"]))
            k_blk = int(b["k_blocks"])
            assert k_blk >= math.ceil(float(iv_hi((1 - d0) / (phi0 * d0))))
            d1 = mp.iv.mpf(str(b["delta1_use"]))
            eps = mp.iv.mpf(str(b["eps_use"]))
            beta = mp.iv.mpf(str(b["beta"]))
            p_t4 = mp.iv.mpf(str(b["p_t4"]))
            tau_eff = (mp.iv.mpf(6) / 7 - eps) * (1 - d0 - d1)
            assert float(iv_lo(tau_eff)) > float(iv_hi(tau_mw))
            c_bad = 4 * d0 * kl_bern_iv(phi0, theta_spec) - h2_iv(d0)
            c_ch = (d1 / k_blk) * kl_bern_iv(mp.iv.mpf(6) / 7 - eps, mp.iv.mpf(6) / 7)
            C0_b = 7 * mp.iv.exp(-h_renyi_iv(q_iv, mp.iv.mpf(1) / (1 + beta)))
            pref = (1 + 6 * p_t4) / (1 + p_t4 * (C0_b - 1))
            rp = (1 - p_t4) / (1 + 6 * p_t4)
            term_bad = pref * mp.iv.exp(-c_bad)
            term_ch = pref * mp.iv.exp(-c_ch)
            term_good = pref * (rp ** tau_eff)
            assert float(iv_hi(term_bad)) < 1.0 and float(iv_hi(term_ch)) < 1.0 and float(iv_hi(term_good)) < 1.0
            max_diff = max(max_diff, assert_iv_close(tau_eff, b["tau_eff_iv"], 1e-6, "tau_eff"))
            max_diff = max(max_diff, assert_iv_close(c_bad, b["c_bad_iv"], 1e-10, "c_bad_bench"))
            max_diff = max(max_diff, assert_iv_close(c_ch, b["c_ch_iv"], 1e-16, "c_ch_bench"))
            assert abs(float(iv_hi(term_bad)) - b["term_bad_hi"]) < 1e-10
            assert abs(float(iv_hi(term_ch)) - b["term_ch_hi"]) < 1e-10
            assert abs(float(iv_hi(term_good)) - b["term_good_hi"]) < 1e-10

    return {"PASS": True, "max_iv_diff": max_diff, "fresh_3way_max_err": max_3way_err}


def audit_2_and_3_c12_2_and_3(cert: dict, Q: dict) -> dict:
    t2 = cert["thm_C12_2_multilayer_mixtures_and_littlewood_offord"]
    t3 = cert["thm_C12_3_blocksplit_and_haar_spectral_doeblin"]
    qd_c = Q["qd_c"]
    q5_c = Q["q5_c"]
    max_diff = 0.0

    # 1. Upgrade 1A (100% zero-frozen) & Upgrade 1B (91.710% pure ternary)
    w_u100 = (mp.iv.mpf("0.5") - qd_c[0]) / (mp.iv.mpf("0.5") - mp.iv.mpf(1) / 7)
    w_b100 = 1 - w_u100
    # Verify exact vector reconstruction!
    rem100 = [qd_c[u] - w_u100 / 7 for u in range(7)]
    recon_1a = [w_u100 / 7 + (sum(rem100[1:]) if u == 0 else rem100[u]) for u in range(7)]
    err_1a = max(float(max(abs(iv_lo(recon_1a[u] - qd_c[u])), abs(iv_hi(recon_1a[u] - qd_c[u])))) for u in range(7))
    assert err_1a < 1e-48
    max_diff = max(max_diff, assert_iv_close(w_u100, t2["upgrade_1A_100pct_zero_frozen"]["w_unif_iv"], 1e-10, "w_u100"))
    max_diff = max(max_diff, assert_iv_close(w_b100, t2["upgrade_1A_100pct_zero_frozen"]["w_bin_iv"], 1e-10, "w_b100"))

    wt1, wt2, wt3 = 3 * qd_c[1], 3 * qd_c[2], 3 * qd_c[3]
    w_act = wt1 + wt2 + wt3
    w_froz = qd_c[0] - (qd_c[1] + qd_c[2] + qd_c[3])
    recon_1b = [w_froz + (wt1 + wt2 + wt3) / 3, wt1 / 3, wt2 / 3, wt3 / 3, wt3 / 3, wt2 / 3, wt1 / 3]
    err_1b = max(float(max(abs(iv_lo(recon_1b[u] - qd_c[u])), abs(iv_hi(recon_1b[u] - qd_c[u])))) for u in range(7))
    assert err_1b < 1e-48
    max_diff = max(max_diff, assert_iv_close(w_act, t2["upgrade_1B_91710_pure_ternary"]["w_active_iv"], 1e-10, "w_act"))
    max_diff = max(max_diff, assert_iv_close(w_froz, t2["upgrade_1B_91710_pure_ternary"]["w_frozen_iv"], 1e-10, "w_froz"))

    # 2. Exact F_7 Littlewood-Offord via integer DP (worst-case c_1..c_m in F_7^* & worst-case shift w!)
    # Note: for ternary Unif{0, +-1}, scaling by c or -c gives identical distribution, so c_j in {1, 2, 3} suffices (and by symmetry c_1 = 1).
    # For binary Unif{0, 1}, by symmetry c_1 = 1 and remaining c_j in {1..6}; since order doesn't matter, enumerate multisets (sorted tuples)!
    def exact_lo_min_pr_nz(m: int, atom_vals: tuple[int, ...], c_domain: tuple[int, ...]) -> tuple[int, int]:
        den = len(atom_vals) ** m
        worst_max_atom = 0
        # Enumerate sorted multisets of (m-1) elements from c_domain with c_1 = 1!
        for rest in itertools.combinations_with_replacement(c_domain, m - 1):
            coeffs = (1,) + rest
            counts = [0] * 7
            counts[0] = 1
            for c_val in coeffs:
                nxt = [0] * 7
                for r in range(7):
                    if counts[r]:
                        for a in atom_vals:
                            nxt[(r + c_val * a) % 7] += counts[r]
                counts = nxt
            worst_max_atom = max(worst_max_atom, max(counts))
        return den - worst_max_atom, den

    for m in (1, 2, 3):
        num, den = exact_lo_min_pr_nz(m, (0, 1, 6), (1, 2, 3))
        ref_lo = t2["littlewood_offord_ternary"][str(m)]
        assert num == ref_lo["exact_num"] and den == ref_lo["exact_den"]
    for m in range(1, 10):
        num, den = exact_lo_min_pr_nz(m, (0, 1), (1, 2, 3, 4, 5, 6))
        ref_lo = t2["littlewood_offord_binary"][str(m)]
        assert num == ref_lo["exact_num"] and den == ref_lo["exact_den"]

    # 3. Exact 729-state enumeration of B = 1(e1^T + e2^T) + I_6 mod 7!
    B6 = np.eye(6, dtype=int)
    B6[:, 0] = (B6[:, 0] + 1) % 7
    B6[:, 1] = (B6[:, 1] + 1) % 7
    assert gf7_rank(B6) == 6
    assert all(np.sum(B6[i] != 0) == 3 for i in range(2, 6))
    cnt_le4 = 0
    for v in itertools.product((0, 1, 6), repeat=6):
        bv = (B6 @ np.array(v, dtype=int)) % 7
        if int(np.sum(bv != 0)) <= 4:
            cnt_le4 += 1
    assert cnt_le4 == 279

    # 4. Thm S26-C12-3: BlockSplit alpha_crit & Haar Spectral-Doeblin factors
    H1_q5 = -sum(qx * mp.iv.log(qx) for qx in Q["q5"])
    H1_qd = -sum(qx * mp.iv.log(qx) for qx in Q["q_dual"])
    tau_q5 = 1 - mp.iv.exp(-H1_q5)
    tau_qd = 1 - mp.iv.exp(-H1_qd)
    pnz_q5 = 1 - q5_c[0]
    pnz_qd = 1 - qd_c[0]
    # Note: Dual's report wrote M = I_{alpha d} (+) R_{(1-alpha)d} vs Primal's diag(I_{(1-alpha)d}, R_{alpha d}):
    # Check exact value: (tau - pnz) / (6/7 - pnz) = 0.436610 (q5) / 0.482825 (q_dual) = dense fraction!
    ac_q5 = (tau_q5 - pnz_q5) / (mp.iv.mpf(6) / 7 - pnz_q5)
    ac_qd = (tau_qd - pnz_qd) / (mp.iv.mpf(6) / 7 - pnz_qd)
    max_diff = max(max_diff, assert_iv_close(ac_q5, t3["blocksplit_alpha_crit_q5_iv"], 1e-10, "ac_q5"))
    max_diff = max(max_diff, assert_iv_close(ac_qd, t3["blocksplit_alpha_crit_qdual_iv"], 1e-10, "ac_qd"))

    # Haar factors (1 - 6*theta/7) * (1 + 6p) / (1 + p*c0)
    c0_qd = 7 * mp.iv.exp(-H1_qd) - 1
    c0_q5 = 7 * mp.iv.exp(-H1_q5) - 1
    th_spec_qd = 1 - Q["hat_qd"][1] ** 2
    th_spec_q5 = 1 - Q["hat_q5"][1] ** 2
    th_doeb_q5 = 7 * q5_c[3]
    haar_cases = [
        ("q_dual_spec_p015", th_spec_qd, mp.iv.mpf("0.15"), c0_qd, True),
        ("q_5_spec_p005", th_spec_q5, mp.iv.mpf("0.05"), c0_q5, True),
        ("q_5_spec_p010", th_spec_q5, mp.iv.mpf("0.10"), c0_q5, True),
        ("q_5_doeb_p005_FAIL", th_doeb_q5, mp.iv.mpf("0.05"), c0_q5, False),
    ]
    for key, th, p_v, c0, expect_lt1 in haar_cases:
        fac = (1 - (mp.iv.mpf(6) / 7) * th) * (1 + 6 * p_v) / (1 + p_v * c0)
        assert (float(iv_hi(fac)) < 1.0) == expect_lt1
        max_diff = max(max_diff, assert_iv_close(fac, t3["haar_spectral_doeblin"][key]["factor_iv"], 1e-9, key))

    return {"PASS": True, "max_iv_diff": max_diff, "err_1a": err_1a, "err_1b": err_1b, "B6_cnt_le4": cnt_le4}


def audit_4_all_17_forge12b_bosses(cert: dict, Q: dict) -> dict:
    t4 = cert["thm_C12_4_forge12b_boss_kills"]
    f12b = json.loads(PRIMAL_F12B.read_text())
    raw_by_name = {b["name"]: np.array(b["M"], dtype=int) % 7 for b in f12b["option12b_bosses"]}
    assert t4["n_bosses"] == 17 and t4["n_killed"] == 17 and t4["cumulative_corner_A1_kills"] == 88
    assert len(t4["bosses"]) == 17

    max_diff = 0.0
    max_root_d = 0.0
    # Precompute hat_q^2 tables for q_dual and q5 (only 4 unique residue magnitudes: 0, +-1, +-2, +-3!)
    hq_sq_tables = {
        "q_dual": [Q["hat_qd"][k] ** 2 for k in range(4)],  # index by min(u, 7-u) in {0,1,2,3}
        "q5": [Q["hat_q5"][k] ** 2 for k in range(4)],
    }
    q_tables = {"q_dual": Q["q_dual"], "q5": Q["q5"]}

    for rec in t4["bosses"]:
        name = rec["name"]
        d = int(rec["d"])
        M = raw_by_name[name]
        assert M.shape == (d, d)
        Minv = gf7_inv(M)
        c9 = rec["best_c9_3plus_iv50"]
        view, twin = c9["view"], c9["twin"]
        assert (view, twin) in VALID_4_PAIRS, f"INVALID PAIR {(view, twin)} on {name}!"
        A = {"M": M, "M^-1": Minv, "M^T": M.T % 7, "M^-T": Minv.T % 7}[view]
        cols = [int(c) for c in c9["cols"]]
        sp = int(c9["sp"])
        assert len(cols) == sp
        W = A[:, cols] % 7
        assert gf7_rank(W) == sp

        # Vectorized exact 7^{s'} enumeration of residue-pair multiplicity types!
        xis = np.indices((7,) * sp).reshape(sp, -1).T  # (7^sp, sp)
        Wxi = (xis @ W.T) % 7  # (7^sp, d)
        # Fold u -> min(u, 7-u) in {0, 1, 2, 3}
        folded = np.minimum(Wxi, 7 - Wxi)
        # Compute exact d_min on nonzero xi (index 1..)
        wts = np.sum(folded[1:] != 0, axis=1)
        d_min = int(np.min(wts))
        assert d_min == int(c9["d_min"]), f"{name}: d_min={d_min} != {c9['d_min']}"

        # Count multiplicities (n1, n2, n3) across all 7^sp vectors!
        c1 = np.sum(folded == 1, axis=1)
        c2 = np.sum(folded == 2, axis=1)
        c3 = np.sum(folded == 3, axis=1)
        type_counts = Counter(zip(c1.tolist(), c2.tolist(), c3.tolist()))
        hq2 = hq_sq_tables[twin]
        sum_iv = mp.iv.mpf(0)
        for (n1, n2, n3), mult in type_counts.items():
            sum_iv += mult * (hq2[1] ** n1) * (hq2[2] ** n2) * (hq2[3] ** n3)
        H2_iv = -mp.iv.log(sum_iv / (7 ** sp))
        beta_iv = mp.iv.mpf(str(c9["best_beta"]))
        Hq_iv = h_renyi_iv(q_tables[twin], mp.iv.mpf(1) / (1 + beta_iv))
        ub_iv = mp.iv.exp(-(beta_iv / 2) * (H2_iv - sp * Hq_iv))
        root_iv = ub_iv ** (mp.iv.mpf(1) / d)
        assert float(iv_hi(ub_iv)) < 1.0 and float(iv_hi(root_iv)) < 1.0
        max_root_d = max(max_root_d, float(iv_hi(root_iv)))
        max_diff = max(max_diff, assert_iv_close(H2_iv, c9["H2_nu_iv"], 1e-10, f"{name}_H2"))
        max_diff = max(max_diff, assert_iv_close(ub_iv, c9["ub_iv"], 1e-10, f"{name}_ub"))
        max_diff = max(max_diff, assert_iv_close(root_iv, c9["root_d_iv"], 1e-10, f"{name}_root"))

    return {"PASS": True, "bosses_replayed": 17, "max_iv_diff": max_diff, "max_root_d_hi": round(max_root_d, 6)}


def audit_5_c12_5_and_hygiene(cert: dict) -> dict:
    mp.mp.dps = 65
    mp.iv.dps = 55
    pi = mp.iv.pi
    cp = mp.iv.cos(pi / 7)
    v = 7 * cp / (1 + cp)
    a_star = 1 / (2 * cp)
    A2 = -1 / (2 * mp.iv.cos(4 * pi / 7))
    mu2 = (1 + 2 * A2) / (1 + 2 * a_star)

    t5 = cert["thm_C12_5_12a_crosslift_z3_seal_and_faces_corridor"]
    max_diff = 0.0

    # 1. Z3 seal constants
    z3 = t5["z3_multiball_constructive_seal"]
    ln_a = iv_mid(mp.iv.log(a_star))
    lo, hi = mp.mpf("0.5"), mp.mpf("0.999")
    for _ in range(250):
        mid = (lo + hi) / 2
        if -(mid * mp.log(mid) + (1 - mid) * mp.log(1 - mid)) + mid * ln_a > 0:
            lo = mid
        else:
            hi = mid
    w_star = mp.iv.mpf([lo, hi])
    z3_peak = mp.iv.exp(h2_iv(w_star) + w_star * mp.iv.log(A2))
    ratio = z3_peak / mu2
    max_diff = max(max_diff, assert_iv_close(w_star, z3["w_star_iv"], 1e-10, "w_star"))
    max_diff = max(max_diff, assert_iv_close(mu2, z3["mu2_iv"], 1e-10, "mu2"))
    max_diff = max(max_diff, assert_iv_close(z3_peak, z3["z3_peak_iv"], 1e-10, "z3_peak"))
    max_diff = max(max_diff, assert_iv_close(ratio, z3["ratio_over_mu2_iv"], 1e-10, "ratio_mu2"))

    # Fresh (n=8, k=6) 3-ball {0,1,2} ({0,3}^8, {1,5}^8, {2,6}^8 split 9/9/9) verification!
    B0 = {0, 3, 4}
    ball_sets = [{(b + x) % 7 for x in B0} for b in (0, 1, 2)]
    combs8 = list(combinations(range(8), 6))  # 28 total -> 9/9/9 = 27 words
    C8 = []
    for grp, zv, nzv in [(combs8[:9], 0, 3), (combs8[9:18], 1, 5), (combs8[18:27], 2, 6)]:
        for comb in grp:
            w = [zv] * 8
            for j in comb:
                w[j] = nzv
            C8.append(w)
    arr8 = np.array(C8, dtype=int)
    diff8 = (arr8[:, None, :] - arr8[None, :, :]) % 7
    dist8 = np.minimum(diff8, 7 - diff8)
    adj8 = np.all(dist8 <= 1, axis=2)
    np.fill_diagonal(adj8, False)
    assert not bool(np.any(adj8))
    for bi in range(3):
        hits = [cw for cw in C8 if all(x in ball_sets[bi] for x in cw)]
        assert len(hits) == 9
        Pa = sum(float(iv_mid(a_star)) ** sum(1 for x in cw if x != bi) for cw in hits)
        assert Pa < 1.0

    # 2. All 11 FACES x DIRECTIONAL x POSTERIOR corridor constants
    fd = t5["faces_directional_posterior_corridor"]
    p_a = (2 * a_star) / (1 + 2 * a_star)
    H_pi_a = -p_a * mp.iv.log(a_star)
    M_obs = mp.iv.exp(H_pi_a)
    p2 = (2 * A2) / (1 + 2 * A2)
    H_pi_A2 = mp.iv.log(v) + h2_iv(p2) + p2 * mp.iv.log(2) - mp.iv.log(7)

    def inv_h2(H_target: mp.iv.mpf) -> mp.iv.mpf:
        ht = iv_mid(H_target)
        lo_x, hi_x = mp.mpf("1e-12"), mp.mpf("0.5")
        for _ in range(250):
            mid_x = (lo_x + hi_x) / 2
            if -(mid_x * mp.log(mid_x) + (1 - mid_x) * mp.log(1 - mid_x)) < ht:
                lo_x = mid_x
            else:
                hi_x = mid_x
        return mp.iv.mpf([lo_x, hi_x])

    s_post_a = 2 * (inv_h2(H_pi_a) ** 2)
    s_post_A2 = 2 * (inv_h2(H_pi_A2) ** 2)
    t_faces = inv_h2(mp.iv.log(2 * a_star))
    s_faces_max = 2 * t_faces
    B_chi = 2 * a_star - 1
    # Chiral ball at radius s_faces_max: wait, B_chi^{s} * binom(...) or sum_{r <= s} ...?
    # Check: (1 / B_chi)^{...} -> max weight in chiral ball of radius s_faces_max is (1/B_chi)^{s}? No:
    # For a codeword at chiral disagreement distance r <= s_faces_max, its chiral weight is A^{h-r} B^r -> as A -> 1, weight >= B^r,
    # Wait: if sum_{x in B(x0, s)} B^{s(x, x0)} <= 1, then |B(x0, s)| <= B^{-s} = (1/0.109916)^{0.043243} = 1.10018945721!!
    # EXACT!! B_chiral^{-s_faces_max} = (1 / (2*a_* - 1))^{s_faces_max}!!
    chiral_ball = B_chi ** (-s_faces_max)
    chiral_min_cl = M_obs / chiral_ball
    wn_sep = (p_a ** 2) / 2

    checks_11 = [
        ("p_a_iv", p_a), ("H_pi_a_iv", H_pi_a), ("M_obs_iv", M_obs),
        ("s_post_a_iv", s_post_a), ("s_post_A2_iv", s_post_A2),
        ("t_faces_iv", t_faces), ("s_faces_max_iv", s_faces_max),
        ("B_chiral_iv", B_chi), ("chiral_ball_at_s_faces_iv", chiral_ball),
        ("chiral_min_clusters_iv", chiral_min_cl), ("wn_posterior_sep_iv", wn_sep),
    ]
    for key, val_iv in checks_11:
        max_diff = max(max_diff, assert_iv_close(val_iv, fd[key], 1e-10, key))

    # 3. Dual directory hygiene
    bad_files = list(DUAL_DIR.rglob("*.pyc")) + list(DUAL_DIR.rglob("__pycache__"))
    assert len(bad_files) == 0

    return {"PASS": True, "max_iv_diff": max_diff, "fresh_3ball_n8_k6_verified": True, "hygiene_clean": True}


def main() -> None:
    t0 = time.time()
    cert = json.loads((DUAL_DIR / "cycle12_dual_cert_out.json").read_text())
    assert cert["ALL_CERTIFIED"] is True
    assert {tuple(p) for p in cert["valid_pairs_enforced"]} == VALID_4_PAIRS
    Q = build_q_objects()

    r1 = audit_1_c12_1(cert, Q)
    r23 = audit_2_and_3_c12_2_and_3(cert, Q)
    r4 = audit_4_all_17_forge12b_bosses(cert, Q)
    r5 = audit_5_c12_5_and_hygiene(cert)
    elapsed = round(time.time() - t0, 3)

    out = {
        "ALL_PASS": all([r1["PASS"], r23["PASS"], r4["PASS"], r5["PASS"]]),
        "score": "5/5",
        "elapsed_sec": elapsed,
        "audit_1_c12_1": r1,
        "audit_2_3_c12_2_3": r23,
        "audit_4_c12_4_17bosses": r4,
        "audit_5_c12_5_hygiene": r5,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print("=== Stage 26 Cycle 12 Zero-Shared-Code DUAL Audit ===", flush=True)
    print(f"  [1/5 PASS] Thm S26-C12-1: M3 + fresh 3-way Spectral-Doeblin (err={r1['fresh_3way_max_err']:.2e}) + t=4 Edmonds all-d bench (max_diff={r1['max_iv_diff']:.2e})", flush=True)
    print(f"  [2/5 PASS] Thm S26-C12-2: 100%/91.71% mixtures (err={max(r23['err_1a'], r23['err_1b']):.2e}) + exact LO table + B6 exact 279/729", flush=True)
    print(f"  [3/5 PASS] Thm S26-C12-3: BlockSplit alpha_crit & 4/4 Haar Spectral-Doeblin factors (max_diff={r23['max_iv_diff']:.2e})", flush=True)
    print(f"  [4/5 PASS] Thm S26-C12-4: ALL 17/17 raw forge12b bosses replayed in iv(55) (max_root_d={r4['max_root_d_hi']}, max_diff={r4['max_iv_diff']:.2e})", flush=True)
    print(f"  [5/5 PASS] Thm S26-C12-5 & Hygiene: Z3 seal + fresh (8,6) 3-ball + all 11 corridor constants (max_diff={r5['max_iv_diff']:.2e}), 0 stray files", flush=True)
    print(f"=== DUAL AUDIT 5/5 ALL_PASS in {elapsed:.3f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
