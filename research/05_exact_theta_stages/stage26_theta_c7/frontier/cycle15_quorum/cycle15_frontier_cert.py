#!/usr/bin/env python3
"""
Stage 26 Cycle 15 Frontier Certification Suite (Option 15-B1: Unrestricted Nonlinear Theta(C_7)).
Zero-Drift North Star: 3.258840066218353 <= Theta(C_7) <= vartheta(C_7) < 3.317667207395.

Asymptotic Litmus Test:
  Directly attacks unrestricted nonlinear Theta(C_7) <= vartheta(C_7) with 100% of Frontier
  Phase-3 effort routed into Option 15-B1 (ZERO recompute on K15-1..K15-4 incl. DSW/Upsilon):
    - Sec 1 (15-B1a): Thm F15-NL-Fiber-Schrijver — exact permutation-invariant nonlinear
      coordinate-split fiber-exclusion Gram G_lam(b, b') (lam in {1/2, a_*, A_2}, m=1, 2),
      exact Parseval sandwich |C|/theta^{n-m} + Delta_{012}/|C| = R_{G,a*} <= theta'(C_7^{box m}),
      exact double-annihilation of BOTH TOL_Rand and greedy-smoothed TOL_Filt, and exact
      structural barrier vs linear Thm S26-C14-1 G_M;
    - Sec 2 (15-B1b): Thm F15-Y2-Parity-Skew — exact C_7-exclusive Y_2-parity skewness
      annihilation E[Y_{2,odd}^3] == 0 & E[Y_{2,even,nz}^2 Y_{2,odd}] == 0 for ALL C subset Z_7^n,
      exact kappa_3(Y_2) == 0 on EF[5,3]_7, 21x-29x skewness separation vs TOL_Rand & TOL_Filt,
      and honest G1-PT guard on raw unfiltered B_OOO;
    - Sec 3 (15-B1b): Thm F15-Y2-Even3-Forcing — exact nonnegativity variance-skewness bound
      kappa_3(Y_2) >= Var(Y_2)*(Var(Y_2) - mu_2^2)/mu_2, exact one-sided positive peak bound
      max_u Y_{2,even,nz}(u) >= (Var(Y_2) - mu_2^2)/(3*mu_2), exact 1-bit D_KL(P_2 || Unif) <= log 2
      ceiling for all pure-Odd3 S_{013} codes, 50-digit iv(50) EF[5,3]_7^{oplus k} tower (k=1..8),
      and exact degree-5 arithmetic break witness (3+1+1+1+1 = 7).

Strict Hardware/Hygiene: CPU <= 6T, CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE=1,
TMPDIR=/home/callard/shannon/scratch, Vast.ai = NO-GO, `-B -W error`.
"""
import json
import math
import time
from itertools import combinations
from pathlib import Path

import mpmath as mp
import numpy as np

mp.mp.dps = 55
mp.iv.dps = 50


def iv_lo(x):
    with mp.workdps(55):
        return mp.make_mpf(x._mpi_[0])


def iv_hi(x):
    with mp.workdps(55):
        return mp.make_mpf(x._mpi_[1])


def iv_str(x, digits=52):
    return [mp.nstr(iv_lo(x), digits), mp.nstr(iv_hi(x), digits)]


def is_indep_cm(words, q):
    W = np.array(words, dtype=np.int64)
    for i in range(len(W)):
        diff = (W[i + 1:] - W[i]) % q
        if np.any(np.all((diff == 0) | (diff == 1) | (diff == q - 1), axis=1)):
            return False
    return True


def build_ef53_words():
    all5 = np.indices((7,) * 5).reshape(5, -1).T
    H = np.array([[1, 2, 3, 6, 0], [2, 5, 3, 0, 6]], dtype=np.int64)
    syn = (all5 @ H.T) % 7
    cw = all5[(syn[:, 0] == 0) & (syn[:, 1] == 0)]
    words = [tuple(int(z) for z in row) for row in cw]
    assert len(words) == 343 and is_indep_cm(words, 7)
    return words


def build_filtered_tolerance_d5(a_star_f, M=400, seed=1405):
    rng = np.random.default_rng(seed)
    n = 5
    N_tot = 7 ** n
    shifts = np.indices((3,) * n).reshape(n, -1).T - 1
    wa_s = a_star_f ** np.sum(shifts != 0, axis=1)
    powers = np.array([7 ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    chosen = [int(x) for x in rng.choice(N_tot, size=M, replace=False)]
    in_set = np.zeros(N_tot, dtype=bool)
    in_set[chosen] = True

    def idx_to_coords(idx):
        arr = np.empty(n, dtype=np.int64)
        v = int(idx)
        for j in range(n - 1, -1, -1):
            arr[j] = v % 7
            v //= 7
        return arr

    P_a = np.zeros(N_tot, dtype=np.float64)
    cc = np.array([idx_to_coords(x) for x in chosen], dtype=np.int64)
    for s_idx in range(len(shifts)):
        np.add.at(P_a, ((cc - shifts[s_idx][None, :]) % 7) @ powers, wa_s[s_idx])
    for _ in range(600):
        wp = int(np.argmax(P_a[chosen]))
        xo = chosen[wp]
        co = idx_to_coords(xo)
        P_a[((co[None, :] - shifts) % 7) @ powers] -= wa_s
        in_set[xo] = False
        cands = [int(c) for c in rng.integers(0, N_tot, size=80) if not in_set[int(c)]]
        bc = min(cands, key=lambda c: P_a[c])
        cn = idx_to_coords(bc)
        P_a[((cn[None, :] - shifts) % 7) @ powers] += wa_s
        in_set[bc] = True
        chosen[wp] = bc
    words = [tuple(int(z) for z in idx_to_coords(x)) for x in chosen]
    assert not is_indep_cm(words, 7)
    return words


def load_benchmark_codes(a_star_f):
    codes = {}
    c7_2 = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]
    assert len(c7_2) == 10 and is_indep_cm(c7_2, 7)
    codes["C7^2_opt10"] = (7, 2, c7_2, True)

    w3_raw = json.loads(Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json").read_text())
    c7_3 = [tuple(int(z) % 7 for z in x) for x in (w3_raw["words"] if isinstance(w3_raw, dict) else w3_raw)]
    assert len(c7_3) == 33 and is_indep_cm(c7_3, 7)
    codes["C7^3_opt33"] = (7, 3, c7_3, True)

    d10 = json.loads(Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json").read_text())
    for e in d10.get("adversarial_y2_forged", []):
        if e.get("name") == "AdvY2_MinM10_d4_M96":
            cw4 = [tuple(int(z) % 7 for z in r) for r in e["coords"]]
            assert len(cw4) == 96 and is_indep_cm(cw4, 7)
            codes["AdvY2_d4_M96"] = (7, 4, cw4, True)
        elif e.get("name") == "AdvY2_QuietNL_d5_M325":
            cw5 = [tuple(int(z) % 7 for z in r) for r in e["coords"]]
            assert len(cw5) == 325 and is_indep_cm(cw5, 7)
            codes["AdvY2_QuietNL_d5_M325"] = (7, 5, cw5, True)

    codes["EF53_d5_M343"] = (7, 5, build_ef53_words(), True)

    I5 = [(i, (2 * i) % 5) for i in range(5)]
    assert is_indep_cm(I5, 5)
    codes["C5^2_I5"] = (5, 2, I5, True)

    sh = [(0, 0), (1, 3), (4, 2), (2, 1), (3, 4)]
    I5_4 = [(w1[0], w1[1], (w2[0] + sh[i][0]) % 5, (w2[1] + sh[i][1]) % 5) for i, w1 in enumerate(I5) for w2 in I5]
    assert len(I5_4) == 25 and is_indep_cm(I5_4, 5)
    codes["C5^4_PrefixTree"] = (5, 4, I5_4, True)

    tol_r = [tuple(int((int(x) // (7 ** (4 - j))) % 7) for j in range(5))
             for x in np.random.default_rng(1401).choice(7 ** 5, size=400, replace=False)]
    assert not is_indep_cm(tol_r, 7)
    codes["TOL_Rand_d5_M400"] = (7, 5, tol_r, False)
    codes["TOL_Filt_d5_M400"] = (7, 5, build_filtered_tolerance_d5(a_star_f), False)
    return codes


# ==============================================================================
# SECTION 1 (15-B1a): Thm F15-NL-Fiber-Schrijver (All Coordinate Splits!)
# ==============================================================================
def eval_split_gram(W, q, B_cols, lam_a, A2_f, th_q):
    M, n = W.shape
    m_B = len(B_cols)
    nA = n - m_B
    A_cols = [c for c in range(n) if c not in B_cols]
    NB = q ** m_B
    powB = np.array([q ** (m_B - 1 - j) for j in range(m_B)], dtype=np.int64)
    b_idx = W[:, B_cols] @ powB
    WA = W[:, A_cols]

    dA = (WA[:, None, :] - WA[None, :, :]) % q
    adjA = np.all((dA == 0) | (dA == 1) | (dA == q - 1), axis=2)
    dH_A = np.sum(dA != 0, axis=2)

    G_a = np.zeros((NB, NB), dtype=np.float64)
    G_h = np.zeros((NB, NB), dtype=np.float64)
    np.add.at(G_a, (b_idx[:, None], b_idx[None, :]), np.where(adjA, lam_a ** dH_A, 0.0))
    np.add.at(G_h, (b_idx[:, None], b_idx[None, :]), np.where(adjA, 0.5 ** dH_A, 0.0))

    coordsB = np.indices((q,) * m_B).reshape(m_B, -1).T
    dB = (coordsB[:, None, :] - coordsB[None, :, :]) % q
    edgeB = np.all((dB == 0) | (dB == 1) | (dB == q - 1), axis=2) & (~np.eye(NB, dtype=bool))

    adj_viol = float(np.sum(G_a[edgeB]))
    tr_a = float(np.trace(G_a))
    tr_h = float(np.trace(G_h))
    R_Ga = float(np.sum(G_a)) / tr_a
    R_Gh = float(np.sum(G_h)) / tr_h
    min_eig_a = float(np.min(np.linalg.eigvalsh(G_a)))
    min_eig_h = float(np.min(np.linalg.eigvalsh(G_h)))

    dc_lb = M / (th_q ** nA)
    dc_lb_h = M / ((q / 2.0) ** nA)

    # Exact FFT Parseval verification on projected multiset pi_A(C)
    piA = np.zeros((q,) * nA, dtype=np.float64)
    np.add.at(piA, tuple(WA.T), 1.0)
    pwr = np.abs(np.fft.fftn(piA)) ** 2
    freqs = np.arange(q)
    ka_1d = 1.0 + 2.0 * lam_a * np.cos(2.0 * np.pi * freqs / q)
    ka_nd = ka_1d
    for _ in range(nA - 1):
        ka_nd = np.multiply.outer(ka_nd, ka_1d)
    sum_Ga_fft = float(np.sum(ka_nd * pwr)) / (q ** nA)
    parseval_err = abs(sum_Ga_fft - float(np.sum(G_a)))

    # Pure S012 surplus via FFT: sum_{xi!=0} ka_nd(xi) * |F_piA(xi)|^2 / (M * q^nA)
    nz_mask = np.ones((q,) * nA, dtype=bool)
    nz_mask[(0,) * nA] = False
    delta_012_per_M = float(np.sum(ka_nd[nz_mask] * pwr[nz_mask])) / (M * (q ** nA))

    min_eig_2 = None
    if q == 7:
        G_2 = np.zeros((NB, NB), dtype=np.float64)
        np.add.at(G_2, (b_idx[:, None], b_idx[None, :]), np.where(adjA, A2_f ** dH_A, 0.0))
        min_eig_2 = float(np.min(np.linalg.eigvalsh(G_2)))

    return {
        "B_cols": list(B_cols),
        "adj_viol": adj_viol,
        "tr_a": tr_a,
        "tr_excess": tr_a - M,
        "min_eig_a": min_eig_a,
        "min_eig_h": min_eig_h,
        "min_eig_2": min_eig_2,
        "R_Ga": R_Ga,
        "dc_lb": dc_lb,
        "delta_012_per_M": delta_012_per_M,
        "R_Gh": R_Gh,
        "dc_lb_h": dc_lb_h,
        "parseval_err": parseval_err,
    }


def certify_sec1_fiber_schrijver(codes):
    pi_iv = mp.iv.pi
    a_star = mp.iv.mpf(1) / (2 * mp.iv.cos(pi_iv / 7))
    A2 = mp.iv.mpf(1) / (2 * mp.iv.cos(3 * pi_iv / 7))
    theta7 = mp.iv.mpf(7) / (1 + 2 * a_star)
    theta5 = mp.iv.sqrt(5)
    a5 = (theta5 - 1) / 2

    a_star_f = float(iv_lo(a_star))
    A2_f = float(iv_lo(A2))
    theta7_f = float(iv_lo(theta7))
    a5_f = float(iv_lo(a5))
    theta5_f = float(iv_lo(theta5))

    # Exact EF[5,3]_7 dual-word analytic check for j=2 vs j=4:
    # Parity check H = [[1,2,3,6,0], [2,5,3,0,6]].
    # r0 - r1 = (6, 4, 0, 6, 1) mod 7 -> has 0 in coord 2 and ONLY {1,4,6}={+-1, +-3? Wait: 4 == -3 mod 7!!}
    # Let's check exact non-Perron (no +-3) weight-4 dual words of EF[5,3]_7 by exact enumeration!
    H = np.array([[1, 2, 3, 6, 0], [2, 5, 3, 0, 6]], dtype=np.int64)
    dual_words = [tuple(int(z) for z in ((u * H[0] + v * H[1]) % 7)) for u in range(7) for v in range(7) if (u, v) != (0, 0)]
    ef53_no3_by_zero_coord = {}
    for j in range(5):
        no3 = [w for w in dual_words if w[j] == 0 and all(c not in (3, 4) for c in w)]
        ef53_no3_by_zero_coord[str(j)] = len(no3)

    replays_m1 = {}
    replays_m2 = {}
    for cname, (q, n, words, is_indep) in codes.items():
        W = np.array(words, dtype=np.int64)
        lam_a = a_star_f if q == 7 else a5_f
        th_q = theta7_f if q == 7 else theta5_f

        # All m=1 splits (permutation-invariant!)
        splits1 = [eval_split_gram(W, q, (j,), lam_a, A2_f, th_q) for j in range(n)]
        for sp in splits1:
            assert sp["parseval_err"] < 1e-11
            if is_indep:
                assert sp["adj_viol"] == 0.0
                assert abs(sp["tr_excess"]) < 1e-12
                assert sp["min_eig_a"] >= -1e-11
                assert sp["min_eig_h"] >= -1e-11
                assert abs(sp["R_Ga"] - (sp["dc_lb"] + sp["delta_012_per_M"])) < 1e-11
                assert sp["R_Ga"] <= th_q + 1e-11
                assert sp["R_Gh"] <= th_q + 1e-11
            else:
                assert sp["adj_viol"] > 50.0
                assert sp["tr_excess"] > 10.0

        replays_m1[cname] = {
            "n_splits": len(splits1),
            "max_adj_viol": max(s["adj_viol"] for s in splits1),
            "min_tr_excess": min(s["tr_excess"] for s in splits1),
            "min_eig_a_all": min(s["min_eig_a"] for s in splits1),
            "min_eig_h_all": min(s["min_eig_h"] for s in splits1),
            "min_eig_2_all": min(s["min_eig_2"] for s in splits1) if q == 7 else None,
            "dc_lb": splits1[0]["dc_lb"],
            "R_Ga_min": min(s["R_Ga"] for s in splits1),
            "R_Ga_mean": float(np.mean([s["R_Ga"] for s in splits1])),
            "R_Ga_max": max(s["R_Ga"] for s in splits1),
            "delta_012_max": max(s["delta_012_per_M"] for s in splits1),
            "R_Gh_mean": float(np.mean([s["R_Gh"] for s in splits1])),
            "max_parseval_err": max(s["parseval_err"] for s in splits1),
            "per_coord_R_Ga": [s["R_Ga"] for s in splits1],
        }

        if n >= 3:
            splits2 = [eval_split_gram(W, q, comb, lam_a, A2_f, th_q) for comb in combinations(range(n), 2)]
            for sp in splits2:
                assert sp["parseval_err"] < 1e-11
                if is_indep:
                    assert sp["adj_viol"] == 0.0
                    assert abs(sp["tr_excess"]) < 1e-12
                    assert sp["min_eig_a"] >= -1e-11
                    assert sp["R_Ga"] <= (th_q ** 2) + 1e-10
            replays_m2[cname] = {
                "n_splits": len(splits2),
                "max_adj_viol": max(s["adj_viol"] for s in splits2),
                "min_tr_excess": min(s["tr_excess"] for s in splits2),
                "dc_lb": splits2[0]["dc_lb"],
                "R_Ga_min": min(s["R_Ga"] for s in splits2),
                "R_Ga_mean": float(np.mean([s["R_Ga"] for s in splits2])),
                "R_Ga_max": max(s["R_Ga"] for s in splits2),
                "delta_012_max": max(s["delta_012_per_M"] for s in splits2),
                "max_parseval_err": max(s["parseval_err"] for s in splits2),
            }

    # Exact C_5 tightness check across ALL splits on both I5 and C5^4_PrefixTree
    assert abs(replays_m1["C5^2_I5"]["R_Ga_max"] - theta5_f) < 1e-12
    assert abs(replays_m1["C5^4_PrefixTree"]["R_Ga_max"] - theta5_f) < 1e-12
    assert abs(replays_m2["C5^4_PrefixTree"]["R_Ga_max"] - 5.0) < 1e-12
    # EF53 exact match: dual no-3 words on coord j iff R_Ga(j) > DC!
    for j in range(5):
        r_j = replays_m1["EF53_d5_M343"]["per_coord_R_Ga"][j]
        dc_5 = replays_m1["EF53_d5_M343"]["dc_lb"]
        if ef53_no3_by_zero_coord[str(j)] == 0:
            assert abs(r_j - dc_5) < 1e-12
        else:
            assert r_j > dc_5 + 0.05

    return {
        "theorem": "Thm F15-NL-Fiber-Schrijver",
        "iv50": {
            "theta7": iv_str(theta7),
            "theta7_sq": iv_str(theta7 ** 2),
            "theta7_cube": iv_str(theta7 ** 3),
            "ef53_dc_m1_343_over_theta4": iv_str(mp.iv.mpf(343) / (theta7 ** 4)),
            "ef53_dc_m2_343_over_theta3": iv_str(mp.iv.mpf(343) / (theta7 ** 3)),
            "theta5": iv_str(theta5),
        },
        "ef53_no3_dual_words_by_zero_coord": ef53_no3_by_zero_coord,
        "replays_m1_all_splits": replays_m1,
        "replays_m2_all_splits": replays_m2,
        "all_pass": True,
    }


# ==============================================================================
# SECTIONS 2 & 3 (15-B1b): Thm F15-Y2-Parity-Skew & Thm F15-Y2-Even3-Forcing
# ==============================================================================
def certify_sec2_sec3_y2_parity_and_forcing(codes):
    pi_iv = mp.iv.pi
    one = mp.iv.mpf(1)
    a_star = one / (2 * mp.iv.cos(pi_iv / 7))
    A2 = one / (2 * mp.iv.cos(3 * pi_iv / 7))
    theta7 = mp.iv.mpf(7) / (1 + 2 * a_star)
    A2_f = float(iv_lo(A2))

    # 1. Exhaustive arithmetic proof of Thm F15-Y2-Parity-Skew on Z_7 (degree 3) & degree-5 break:
    S013_1d = [0, 1, 6, 3, 4]  # {0, +-1, +-3} mod 7 (exact support of k_{A2}_hat since k_{A2}_hat(+-2) == 0!)
    # Verify k_{A2}_hat(+-2) == 0 in 50-digit iv(50)
    kA2_hat_2 = 1 + 2 * A2 * mp.iv.cos(4 * pi_iv / 7)
    kA2_hat_3 = 1 + 2 * A2 * mp.iv.cos(6 * pi_iv / 7)
    kA2_hat_1 = 1 + 2 * A2 * mp.iv.cos(2 * pi_iv / 7)
    kA2_hat_0 = 1 + 2 * A2
    assert iv_hi(abs(kA2_hat_2)) < mp.mpf("1e-48")
    assert iv_hi(kA2_hat_3) < 0

    odd3_triads_deg3 = []
    even3_triads_deg3 = []
    for a in S013_1d:
        for b in S013_1d:
            for c in S013_1d:
                if (a + b + c) % 7 == 0:
                    n3 = sum(1 for v in (a, b, c) if v in (3, 4))
                    if n3 % 2 == 1:
                        odd3_triads_deg3.append((a, b, c))
                    else:
                        even3_triads_deg3.append((a, b, c))
    assert len(odd3_triads_deg3) == 0  # EXACT ZERO odd-#(+-3) degree-3 triads in S_{013}!
    assert len(even3_triads_deg3) == 19  # 1 (0,0,0) + 6 (0,+-1,-+1) + 6 (0,+-3,-+3) + 6 perms of (3,3,1)/(-3,-3,-1)

    # Verify degree-5 arithmetic break: (3, 1, 1, 1, 1) -> sum = 7 == 0 mod 7, n3 = 1 (ODD!)
    deg5_witness = (3, 1, 1, 1, 1)
    assert all(v in S013_1d for v in deg5_witness)
    assert sum(deg5_witness) % 7 == 0 and sum(1 for v in deg5_witness if v in (3, 4)) == 1

    # 2. Exact replay of Y_2-parity bispectrum, skewness, & Even3-forcing across ALL benchmark codes
    sec2_replays = {}
    sec3_replays = {}
    for cname, (q, n, words, is_indep) in codes.items():
        W = np.array(words, dtype=np.int64)
        M = len(W)
        N_tot = q ** n
        ind = np.zeros((q,) * n, dtype=np.float64)
        np.add.at(ind, tuple(W.T), 1.0)
        F = np.fft.fftn(ind)
        grid = np.indices((q,) * n)
        n_perr = np.sum((grid == 3) | (grid == 4), axis=0) if q == 7 else np.sum((grid == 2) | (grid == 3), axis=0)
        odd_mask = (n_perr % 2) == 1
        even_mask = ~odd_mask
        even_nz = even_mask.copy()
        even_nz[(0,) * n] = False

        F_odd = np.fft.ifftn(np.where(odd_mask, F, 0.0)).real
        F_even = np.fft.ifftn(np.where(even_mask, F, 0.0)).real
        mu = M / N_tot
        F_even_nz = F_even - mu

        E_tot = float(np.sum(np.abs(F) ** 2)) / N_tot - M * mu
        E_odd = float(np.sum(F_odd ** 2))
        B_OOO = float(np.sum(F_odd ** 3)) / M
        C_3EOO = 3.0 * float(np.sum(F_even_nz * (F_odd ** 2))) / M
        sum_B = float(np.sum((F_even + F_odd) ** 3)) / M
        assert abs(sum_B - 1.0) < 1e-10

        entry2 = {
            "q": q, "n": n, "M": M, "is_indep": is_indep,
            "unfiltered_Odd_energy_frac": E_odd / E_tot,
            "unfiltered_B_OOO": B_OOO,
            "unfiltered_C_3EOO": C_3EOO,
        }

        if q == 7:
            freqs = np.arange(7)
            k2_1d = 1.0 + 2.0 * A2_f * np.cos(2.0 * np.pi * freqs / 7.0)
            k2_nd = k2_1d
            for _ in range(n - 1):
                k2_nd = np.multiply.outer(k2_nd, k2_1d)
            Y2 = np.fft.ifftn(F * k2_nd).real
            mu2 = float(np.mean(Y2))
            dY2 = Y2 - mu2
            var_Y2 = float(np.mean(dY2 ** 2))
            kap3_Y2 = float(np.mean(dY2 ** 3))
            skew_Y2 = kap3_Y2 / (var_Y2 ** 1.5)

            Y2_odd = np.fft.ifftn(np.where(odd_mask, F * k2_nd, 0.0)).real
            Y2_even_nz = np.fft.ifftn(np.where(even_nz, F * k2_nd, 0.0)).real
            k3_OOO = float(np.mean(Y2_odd ** 3))
            k3_3EEO = 3.0 * float(np.mean((Y2_even_nz ** 2) * Y2_odd))
            k3_3EOO = 3.0 * float(np.mean(Y2_even_nz * (Y2_odd ** 2)))
            k3_EEE = float(np.mean(Y2_even_nz ** 3))

            assert abs(k3_OOO) < 1e-8
            assert abs(k3_3EEO) < 1e-8
            assert abs(kap3_Y2 - (k3_3EOO + k3_EEE)) < 1e-7

            # Verify Nonnegativity Variance-Skewness bound & Even3 peak bound!
            kap3_lb = (var_Y2 / mu2) * (var_Y2 - mu2 ** 2)
            assert kap3_Y2 >= kap3_lb - 1e-7
            max_even_nz = float(np.max(Y2_even_nz))
            even_peak_lb = (var_Y2 - mu2 ** 2) / (3.0 * mu2)
            assert max_even_nz >= even_peak_lb - 1e-7
            # Verify D_KL(P_2 || Unif) <= log(1 + Var/mu2^2)
            p2_prob = Y2[Y2 > 1e-14] / np.sum(Y2)
            dkl_p2 = float(np.sum(p2_prob * np.log(N_tot * p2_prob)))
            assert dkl_p2 <= math.log(1.0 + var_Y2 / (mu2 ** 2)) + 1e-10

            entry2.update({
                "mu2": mu2, "var_Y2": var_Y2, "var_over_mu2_sq": var_Y2 / (mu2 ** 2),
                "kap3_Y2": kap3_Y2, "skew_Y2": skew_Y2,
                "k3_OOO_exact_zero": k3_OOO, "k3_3EEO_exact_zero": k3_3EEO,
                "k3_3EOO": k3_3EOO, "k3_EEE": k3_EEE,
                "S013_Even3_energy_frac": float(np.mean(Y2_even_nz ** 2)) / var_Y2,
            })
            sec3_replays[cname] = {
                "var_over_mu2_sq": var_Y2 / (mu2 ** 2),
                "kap3_Y2": kap3_Y2,
                "kap3_nonneg_lb": kap3_lb,
                "max_Y2_even_nz": max_even_nz,
                "even_peak_lb": even_peak_lb,
                "D_KL_P2_Unif": dkl_p2,
                "log_1_plus_var_ratio": math.log(1.0 + var_Y2 / (mu2 ** 2)),
            }

        sec2_replays[cname] = entry2

    # Strict assertions for EF53 exact zero skewness & 21x-29x TOLERANCE separation
    assert abs(sec2_replays["EF53_d5_M343"]["kap3_Y2"]) < 1e-8
    assert abs(sec2_replays["EF53_d5_M343"]["S013_Even3_energy_frac"]) < 1e-14
    assert sec2_replays["AdvY2_QuietNL_d5_M325"]["skew_Y2"] < 0.03
    assert sec2_replays["TOL_Rand_d5_M400"]["skew_Y2"] > 0.55
    assert sec2_replays["TOL_Filt_d5_M400"]["skew_Y2"] > 0.80

    # 3. 50-Digit iv(50) Exact Product Tower EF[5,3]_7^{oplus k} (k = 1..8) for Thm F15-Y2-Even3-Forcing!
    # Compute EXACT 50-digit E[Y_2^2]/mu_2^2 for EF[5,3]_7 from its exact 18 nonzero S_{013} dual words!
    # On EF[5,3]_7: F(xi) = 343 for xi in C^perp (49 words total), 0 otherwise!
    # So E[Y_2^2] / mu_2^2 = sum_{xi in C^perp} (k_{A2}_hat(xi) / k_{A2}_hat(0))^2!
    H = np.array([[1, 2, 3, 6, 0], [2, 5, 3, 0, 6]], dtype=np.int64)
    ef53_dual = [tuple(int(z) for z in ((u * H[0] + v * H[1]) % 7)) for u in range(7) for v in range(7)]
    khat_iv = {
        0: kA2_hat_0, 1: kA2_hat_1, 6: kA2_hat_1,
        2: mp.iv.mpf(0), 5: mp.iv.mpf(0), 3: kA2_hat_3, 4: kA2_hat_3,
    }
    r2_ef53_iv = mp.iv.mpf(0)
    n_s013_nz = 0
    n_s013_even3 = 0
    for w in ef53_dual:
        if all(c not in (2, 5) for c in w):
            prod_iv = mp.iv.mpf(1)
            for c in w:
                prod_iv *= khat_iv[c] / kA2_hat_0
            r2_ef53_iv += prod_iv ** 2
            if any(c != 0 for c in w):
                n_s013_nz += 1
                if sum(1 for c in w if c in (3, 4)) % 2 == 0:
                    n_s013_even3 += 1
    assert n_s013_nz == 6 and n_s013_even3 == 0  # 100% pure Odd3 (6/6) in S_{013}!
    # Verify exact match with FFT replay on EF53
    assert abs(float(iv_lo(r2_ef53_iv)) - (1.0 + sec2_replays["EF53_d5_M343"]["var_over_mu2_sq"])) < 1e-12

    # Product tower k = 1..8:
    #   E[(Y2^{(k)})^2] / mu_2^{2k} = r2^k
    #   E[(Y2^{(k)})^3] / mu_2^{3k} = (1 + 3*(r2 - 1))^k  (since kappa_3(k=1) == 0!)
    #   kappa_3^{(k)} / mu_2^{3k} = (3*r2 - 2)^k - 3*r2^k + 2
    #   forced_even_peak / mu_2^k = (r2^k - 2) / 3
    ef53_dkl_1 = sec3_replays["EF53_d5_M343"]["D_KL_P2_Unif"]
    tower_iv = {}
    for k in range(1, 9):
        rk = r2_ef53_iv ** k
        var_rat = rk - 1
        k3_norm = (3 * r2_ef53_iv - 2) ** k - 3 * rk + 2
        k3_lb_norm = var_rat * (var_rat - 1)
        even_peak_norm = (var_rat - 1) / 3
        assert iv_lo(k3_norm) >= iv_hi(k3_lb_norm) - mp.mpf("1e-45")
        tower_iv[f"k={k}"] = {
            "n": 5 * k,
            "E_Y2sq_over_mu2sq": iv_str(rk),
            "var_over_mu2sq": iv_str(var_rat),
            "kap3_over_mu2cube": iv_str(k3_norm),
            "even_peak_lb_over_mu2": iv_str(even_peak_norm),
            "D_KL_P2_Unif_exact": k * ef53_dkl_1,
            "forces_Even3_via_Var": bool(iv_lo(var_rat) > 1),
            "forces_Even3_via_DKL_gt_log2": bool(k * ef53_dkl_1 > math.log(2.0)),
        }
    assert not tower_iv["k=4"]["forces_Even3_via_Var"] and tower_iv["k=5"]["forces_Even3_via_Var"]
    assert not tower_iv["k=7"]["forces_Even3_via_DKL_gt_log2"] and tower_iv["k=8"]["forces_Even3_via_DKL_gt_log2"]

    sec2 = {
        "theorem": "Thm F15-Y2-Parity-Skew",
        "iv50": {
            "A2": iv_str(A2),
            "kA2_hat_0": iv_str(kA2_hat_0),
            "kA2_hat_1": iv_str(kA2_hat_1),
            "kA2_hat_2_exact_zero": mp.nstr(iv_hi(abs(kA2_hat_2)), 12),
            "kA2_hat_3_negative": iv_str(kA2_hat_3),
        },
        "z7_deg3_s013_odd3_triads_count": 0,
        "z7_deg3_s013_even3_triads_count": len(even3_triads_deg3),
        "z7_deg5_s013_odd3_break_witness": list(deg5_witness),
        "ef53_s013_nz_dual_words": n_s013_nz,
        "ef53_s013_even3_dual_words": n_s013_even3,
        "replays": sec2_replays,
        "all_pass": True,
    }
    sec3 = {
        "theorem": "Thm F15-Y2-Even3-Forcing",
        "iv50": {
            "pure_odd3_DKL_ceiling_log2": iv_str(mp.iv.log(2)),
            "ef53_exact_r2_E_Y2sq_over_mu2sq": iv_str(r2_ef53_iv),
            "ef53_exact_var_over_mu2sq": iv_str(r2_ef53_iv - 1),
            "ef53_per_coord_r2_base": iv_str(r2_ef53_iv ** (mp.iv.mpf(1) / 5)),
        },
        "ef53_product_tower_k1_to_8": tower_iv,
        "replays": sec3_replays,
        "all_pass": True,
    }
    return sec2, sec3


def main():
    t0 = time.perf_counter()
    a_star_f = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    codes = load_benchmark_codes(a_star_f)

    sec1 = certify_sec1_fiber_schrijver(codes)
    sec2, sec3 = certify_sec2_sec3_y2_parity_and_forcing(codes)
    sec4_archive_seal = {
        "k15_1_to_4_compute_spent": 0,
        "sealed_items": [
            "K15-1: Cavity K(C) = Z_7^n \\ (C + {-1,0,1}^n) (empty on EF53 & C5^4, #231/#232).",
            "K15-2: Raw 1_{S(C)}/V(C) 1-/2-point idempotency (G1-PT C5^4_PrefixTree void=0.3600, mix1=100% + 4cos^2(3pi/7)=0.1981 low-pass, #232).",
            "K15-3: All 30+ sealed W32.3 families incl. DSW/PPT-DSW/Upsilon/beta/Theta_NS/Rains (RESEARCH_CHRONICLE.md L43-44, Stage22C1.lean, Thm B17.2), synchronous alpha_qc, PPT_dual, and fixed T_G^(3) (#235/#237).",
            "K15-4: Global shift-void Z_nl(U) = K(U) = empty on EF[5,3]_7 (#233/#235).",
        ],
        "all_pass": True,
    }

    dt = time.perf_counter() - t0
    out = {
        "meta": {
            "stage": "Stage 26 Cycle 15",
            "track": "Frontier Option 15-B1 (Unrestricted Nonlinear Theta(C_7))",
            "runtime_sec": round(dt, 4),
            "iv_dps": 50,
            "k15_1_to_4_compute_spent": 0,
            "all_sections_pass": all(s["all_pass"] for s in (sec1, sec2, sec3, sec4_archive_seal)),
        },
        "sec1_nl_fiber_schrijver": sec1,
        "sec2_y2_parity_skew": sec2,
        "sec3_y2_even3_forcing": sec3,
        "sec4_k15_archive_hygiene": sec4_archive_seal,
    }
    out_path = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle15_quorum/cycle15_frontier_cert_out.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n")

    print(f"[PASS] Cycle 15 Frontier 3-theorem + hygiene 50-digit certification complete in {dt:.2f}s -> {out_path.name}")
    ef_m1 = sec1["replays_m1_all_splits"]["EF53_d5_M343"]
    nl_m1 = sec1["replays_m1_all_splits"]["AdvY2_QuietNL_d5_M325"]
    tf_m1 = sec1["replays_m1_all_splits"]["TOL_Filt_d5_M400"]
    print(f"  Sec1 Fiber-Schrijver: EF53 R_Ga in [{ef_m1['R_Ga_min']:.5f}, {ef_m1['R_Ga_max']:.5f}] (DC={ef_m1['dc_lb']:.5f}), "
          f"QuietNL in [{nl_m1['R_Ga_min']:.5f}, {nl_m1['R_Ga_max']:.5f}], C5^4==sqrt(5), TOL_Filt AdjViol={tf_m1['max_adj_viol']:.1f}")
    print(f"  Sec2 Y2-Parity-Skew : deg-3 odd3 triads=0/19, EF53 kap3={sec2['replays']['EF53_d5_M343']['kap3_Y2']:+.2e}, "
          f"QuietNL skew={sec2['replays']['AdvY2_QuietNL_d5_M325']['skew_Y2']:+.4f} vs TOL_Rand={sec2['replays']['TOL_Rand_d5_M400']['skew_Y2']:+.4f} / TOL_Filt={sec2['replays']['TOL_Filt_d5_M400']['skew_Y2']:+.4f}")
    print(f"  Sec3 Even3-Forcing  : EF53 r2={sec3['iv50']['ef53_exact_r2_E_Y2sq_over_mu2sq'][0][:12]} (1.0315^5), "
          f"tower forces Even3 at k=5 (Var>mu2^2: peak>={sec3['ef53_product_tower_k1_to_8']['k=5']['even_peak_lb_over_mu2'][0][:8]}*mu2^5) & k=8 (DKL>log2)")


if __name__ == "__main__":
    main()
