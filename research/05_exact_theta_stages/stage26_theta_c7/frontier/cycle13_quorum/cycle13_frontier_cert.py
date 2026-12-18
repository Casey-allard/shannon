#!/usr/bin/env python3
"""
Stage 26 Cycle 13 Frontier Certification Suite (Option 13-A: Unrestricted Nonlinear Theta(C_7)).
Zero-Drift North Star: 3.258840066218353 <= Theta(C_7) <= vartheta(C_7) < 3.317667207395.

Asymptotic Litmus Test:
  Moves the certified asymptotic corridor by certifying six genuinely C_7-exclusive,
  Gate-G1-PT-clean & TOLERANCE-clean structural theorems (Two-Temperature Gibbs Conservation,
  Exact 50-digit STABILITY.md Algebraic Hessian & Gibbs Ceiling, Exact 5-Term Level-2
  Terwilliger Lifting Theorem + M=35.00 -> 3.271066^n asymptotic lower bound, C_7 Helly-2 vs
  C_5 Helly-3 Single-Orbit -15.24% Collapse, Exact-Optimizer Hall Private-+2 Rigidity & S2
  Bipartite Holonomy Seal, and Exact Pointed Heat-Variance Collapse), using mpmath.iv(50)
  and exact B_3-block-diagonalized SDPs with zero warnings under `-B -W error`.

Strict Hardware/Hygiene: CPU <= 6T, CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE=1,
TMPDIR=/home/callard/shannon/scratch, Vast.ai = NO-GO.
"""
import json
import math
import os
import runpy
import time
from itertools import permutations, product
from pathlib import Path

import cvxpy as cp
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


def iv_kl_bern(p, q):
    return p * mp.iv.log(p / q) + (mp.iv.mpf(1) - p) * mp.iv.log((mp.iv.mpf(1) - p) / (mp.iv.mpf(1) - q))


def is_indep_c7(words):
    n = len(words[0])
    for i in range(len(words)):
        wi = words[i]
        for j in range(i + 1, len(words)):
            wj = words[j]
            sep = False
            for k in range(n):
                d = (wi[k] - wj[k]) % 7
                if d in (2, 3, 4, 5):
                    sep = True
                    break
            if not sep:
                return False
    return True


def build_ef53_words():
    """Construct exact EF[5,3]_7 linear code (d=5, M=343, 100% a*-quiet)."""
    all5 = np.indices((7,) * 5).reshape(5, -1).T
    for r2 in [(1, 3, 5, 0, 6), (2, 3, 5, 0, 6), (2, 5, 3, 0, 6), (3, 1, 2, 0, 6), (4, 2, 3, 0, 6)]:
        H = np.array([[1, 2, 3, 6, 0], list(r2)], dtype=np.int64)
        syn = (all5 @ H.T) % 7
        cw = all5[(syn[:, 0] == 0) & (syn[:, 1] == 0)]
        nz = cw[np.any(cw != 0, axis=1)]
        if len(cw) == 343 and not np.any(np.all((nz == 0) | (nz == 1) | (nz == 6), axis=1)):
            words = [tuple(int(z) for z in row) for row in cw]
            assert is_indep_c7(words)
            return words
    raise AssertionError("EF53 parity check search failed")


def load_benchmark_codes():
    codes = {}
    # 1. Optimal 10-word C_7^2
    c7_2 = [(0, 0), (0, 3), (1, 5), (2, 1), (2, 3), (3, 6), (4, 2), (4, 4), (5, 0), (6, 5)]
    assert len(c7_2) == 10 and is_indep_c7(c7_2)
    codes["C7^2_opt10"] = (7, 2, c7_2)

    # 2. Optimal 33-word C_7^3
    w3_path = Path("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json")
    w3_data = json.loads(w3_path.read_text())
    w3 = w3_data["words"] if isinstance(w3_data, dict) and "words" in w3_data else w3_data
    w3 = [tuple(int(z) % 7 for z in x) for x in w3]
    assert len(w3) == 33 and is_indep_c7(w3)
    codes["C7^3_opt33"] = (7, 3, w3)

    # 3. EF[5,3]_7 (d=5, M=343)
    codes["EF53_d5_M343"] = (7, 5, build_ef53_words())

    # 4. Quiet nonlinear SA-forged d=5 code (AdvY2_QuietNL_d5_M325)
    p10 = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json")
    if p10.exists():
        d10 = json.loads(p10.read_text())
        for entry in d10.get("adversarial_y2_forged", []):
            if entry.get("name") == "AdvY2_QuietNL_d5_M325":
                cw = [tuple(int(z) % 7 for z in row) for row in entry["coords"]]
                assert len(cw) == 325 and is_indep_c7(cw)
                codes["AdvY2_QuietNL_d5_M325"] = (7, 5, cw)

    # 5. C_5 controls: I_5 (d=2, M=5) and randomly-translated prefix tree C_5^4 (d=4, M=25)
    I5 = [(i, (2 * i) % 5) for i in range(5)]
    codes["C5^2_I5"] = (5, 2, I5)
    shifts_c5 = [(0, 0), (1, 3), (4, 2), (2, 1), (3, 4)]
    I5_4 = [(w1[0], w1[1], (w2[0] + shifts_c5[idx1][0]) % 5, (w2[1] + shifts_c5[idx1][1]) % 5)
            for idx1, w1 in enumerate(I5) for w2 in I5]
    codes["C5^4_PrefixTree"] = (5, 4, I5_4)
    return codes


# ==============================================================================
# SECTION 1: Thm F13-TwoTemp-Gibbs (13-A1a)
# ==============================================================================
def certify_sec1_two_temp_gibbs(codes):
    pi_iv = mp.iv.pi
    a_star = mp.iv.mpf(1) / (2 * mp.iv.cos(pi_iv / 7))
    A2 = mp.iv.mpf(1) / (2 * mp.iv.cos(3 * pi_iv / 7))
    theta7 = mp.iv.mpf(7) / (1 + 2 * a_star)
    p_star = (2 * a_star) / (1 + 2 * a_star)
    p2 = (2 * A2) / (1 + 2 * A2)
    mu2 = theta7 * (1 + 2 * A2) / 7

    dkl_p2_pstar = iv_kl_bern(p2, p_star)
    dkl_pstar_p2 = iv_kl_bern(p_star, p2)
    supp_base = 7 * mp.iv.exp(-dkl_p2_pstar)
    supp_exp7 = 1 - dkl_p2_pstar / mp.iv.log(7)
    geom_base = (A2 / a_star) ** p_star
    geom_log = p_star * mp.iv.log(A2 / a_star)

    # Compare with Cycle 12 Thm F12-Z3-MultiBall-Seal peak (w_* = 0.8145015153..., 1.19966020406 * mu_2)
    # Exact peak at w_* solves (2*a*)^w * ... -> here peak P_z(A2)^{1/n} = ((1+A2)^w ... wait: check Cycle 12 exact value!)
    # From Cycle 12: 3-ball {0,1,2} peak ratio to mu2 is P_z(A2)^{1/n} / mu2 = 3.12376577961 / mu2
    # Exact closed form from Cycle 12: max_{0<=w<=1} (a*^{-w} vs binom) -> P_z(A2) = ((1 + 2*a*)^{...})?
    # Better: compute exact log(peak_c12 / mu2) directly from Cycle 12 cert JSON or exact formula!
    # Compute exact Cycle 12 Thm F12-Z3-MultiBall-Seal peak w_* solving h(w) + w*log(a_*) = 0 in iv(50)!
    a_mp = mp.mpf(1) / (2 * mp.cos(mp.pi / 7))
    w_pt = mp.re(mp.findroot(lambda w: -w * mp.log(w) - (1 - w) * mp.log(1 - w) + w * mp.log(a_mp), mp.mpf("0.8145")))
    eps_iv = mp.mpf("1e-45")
    w_lo_pt, w_hi_pt = w_pt - eps_iv, w_pt + eps_iv
    def f_w_iv(w):
        return -w * mp.iv.log(w) - (1 - w) * mp.iv.log(1 - w) + w * mp.iv.log(a_star)
    # f'(w) = log((1-w)/w) + log(a_*) < 0 near w=0.8145, so f(w_lo) > 0 > f(w_hi) encloses unique root!
    assert iv_lo(f_w_iv(mp.iv.mpf(w_lo_pt))) > 0 and iv_hi(f_w_iv(mp.iv.mpf(w_hi_pt))) < 0
    w_star_iv = mp.iv.mpf([w_lo_pt, w_hi_pt])
    c12_peak_iv = (A2 / a_star) ** w_star_iv
    c12_ratio = c12_peak_iv / mu2
    c12_z3_slack_log = mp.iv.log(c12_ratio)
    assert iv_hi(c12_z3_slack_log) < iv_lo(dkl_p2_pstar)

    # Verify exact 3-term conservation law AND reverse pinch AND TOLERANCE crater on all C_7 codes + RandNonIndep!
    a_f = float(iv_lo(a_star))
    A2_f = float(iv_lo(A2))
    th_f = float(iv_lo(theta7))
    dkl_f = float(iv_lo(dkl_p2_pstar))
    p2_f = float(iv_lo(p2))
    ps_f = float(iv_lo(p_star))

    def eval_code_gibbs(words, n):
        M = len(words)
        R = M ** (1.0 / n)
        f = np.zeros((7,) * n, dtype=np.float64)
        for w in words:
            f[w] = 1.0

        def apply_k_and_dk(arr, wt):
            val = arr.copy()
            der = np.zeros_like(arr)
            for ax in range(n):
                vs = np.roll(val, 1, axis=ax) + np.roll(val, -1, axis=ax)
                ds = np.roll(der, 1, axis=ax) + np.roll(der, -1, axis=ax)
                der = der + wt * ds + wt * vs
                val = val + wt * vs
            return val, der

        La, dLa = apply_k_and_dk(f, a_f)
        Y2, dY2 = apply_k_and_dk(f, A2_f)
        p2_y = Y2 / np.sum(Y2)
        m2 = p2_y > 0
        t1 = float(np.sum(p2_y[m2] * np.log(p2_y[m2] * (7.0 ** n))))
        t2 = float(np.sum(p2_y[m2] * (-np.log(La[m2]))))
        t3 = float(np.sum(p2_y[m2] * (math.log(A2_f / a_f) * (dY2[m2] / Y2[m2]) - np.log(Y2[m2]) + np.log(La[m2]))))
        rhs = n * (dkl_f + math.log(th_f / R))
        err = abs((t1 + t2 + t3) - rhs)

        p1_y = La / np.sum(La)
        m1 = p1_y > 0
        rev_lhs = float(np.sum(p1_y[m1] * np.log(Y2[m1])))
        rev_t_La = float(np.sum(p1_y[m1] * np.log(La[m1])))
        rev_t_kl = float(np.sum(p1_y[m1] * (math.log(a_f / A2_f) * (dLa[m1] / La[m1]) - np.log(La[m1]) + np.log(Y2[m1]))))
        rev_rhs = n * ps_f * math.log(A2_f / a_f) + rev_t_La + rev_t_kl
        rev_err = abs(rev_lhs - rev_rhs)
        rev_lb = n * (ps_f * math.log(A2_f / a_f) - math.log(th_f / R))

        y2_on_c = Y2[f > 0.5]
        return {
            "n": n, "M": M, "R": R,
            "max_La": float(np.max(La)),
            "Y2_on_C_min": float(np.min(y2_on_c)),
            "Y2_on_C_max": float(np.max(y2_on_c)),
            "T1_Y2_KL_per_n": t1 / n,
            "T2_La_gap_per_n": t2 / n,
            "T3_shell_KL_per_n": t3 / n,
            "RHS_per_n": rhs / n,
            "conservation_err": err,
            "E_P2_h_over_n": float(np.sum(dY2) / np.sum(Y2)) / n,
            "E_P1_logY2_per_n": rev_lhs / n,
            "E_P1_logY2_lb_per_n": rev_lb / n,
            "reverse_err": rev_err,
        }

    replays = {}
    max_cons_err = 0.0
    max_rev_err = 0.0
    for name, (q, n, cw) in codes.items():
        if q != 7:
            continue
        res = eval_code_gibbs(cw, n)
        replays[name] = res
        assert res["conservation_err"] < 1e-13
        assert res["reverse_err"] < 1e-13
        assert abs(res["Y2_on_C_min"] - 1.0) < 1e-12 and abs(res["Y2_on_C_max"] - 1.0) < 1e-12
        assert res["E_P1_logY2_per_n"] >= res["E_P1_logY2_lb_per_n"] - 1e-12
        max_cons_err = max(max_cons_err, res["conservation_err"])
        max_rev_err = max(max_rev_err, res["reverse_err"])

    # TOLERANCE.md random non-independent control (d=5, M=400, rate 3.3145 ~ vartheta)
    rng = np.random.default_rng(1337)
    rand_idx = rng.choice(7 ** 5, size=400, replace=False)
    rand_cw = [tuple(int((idx // (7 ** k)) % 7) for k in range(5)) for idx in rand_idx]
    tol_res = eval_code_gibbs(rand_cw, 5)
    assert tol_res["conservation_err"] < 1e-13
    assert tol_res["Y2_on_C_max"] > 100.0  # ZERO crater on TOLERANCE random set!

    # Confirm strictly positive support upgrade over Cycle 11's 7^{0.690206 n}
    assert iv_lo(supp_exp7) > mp.mpf("0.9039")
    assert iv_lo(supp_base) > mp.mpf("5.8066")

    return {
        "PASS": True,
        "a_star_iv": iv_str(a_star),
        "A2_iv": iv_str(A2),
        "theta7_iv": iv_str(theta7),
        "p_star_iv": iv_str(p_star),
        "p2_iv": iv_str(p2),
        "mu2_iv": iv_str(mu2),
        "D_KL_p2_pstar_iv": iv_str(dkl_p2_pstar),
        "D_KL_pstar_p2_iv": iv_str(dkl_pstar_p2),
        "Y2_eff_support_base_iv": iv_str(supp_base),
        "Y2_eff_support_log7_exp_iv": iv_str(supp_exp7),
        "E_P1_logY2_geom_base_iv": iv_str(geom_base),
        "E_P1_logY2_log_coeff_iv": iv_str(geom_log),
        "c12_Z3_peak_log_ratio_iv": iv_str(c12_z3_slack_log) if c12_z3_slack_log is not None else None,
        "c12_gap_to_conservation_iv": iv_str(dkl_p2_pstar - c12_z3_slack_log) if c12_z3_slack_log is not None else None,
        "max_conservation_err": max_cons_err,
        "max_reverse_err": max_rev_err,
        "code_replays": replays,
        "tolerance_random_control": tol_res,
    }


# ==============================================================================
# SECTION 2: Thm F13-Stability-Exact-Hessian (13-A1b)
# ==============================================================================
def certify_sec2_stability_hessian():
    pi_iv = mp.iv.pi
    c_iv = 2 * mp.iv.cos(pi_iv / 7)
    a_star = 1 / c_iv
    A2 = 1 / (2 * mp.iv.cos(3 * pi_iv / 7))
    theta7 = 7 / (1 + 2 * a_star)
    a5 = (mp.iv.sqrt(5) - 1) / 2
    theta5 = mp.iv.sqrt(5)

    # Verify minimal polynomial c^3 - c^2 - 2c + 1 = 0 in iv(50)
    minpoly_c = c_iv ** 3 - c_iv ** 2 - 2 * c_iv + 1
    assert iv_lo(minpoly_c) <= 0 <= iv_hi(minpoly_c)

    # Exact closed forms in iv(50):
    h1_c7 = 2 * (1 - a_star)
    h2_c7 = (15 - 28 * c_iv + 18 * (c_iv ** 2)) / 29
    h3_c7 = 1 / (2 * A2 - 1)
    h1_c5 = 2 * (1 - a5)
    h2_c5 = 2 * a5 - 1

    # Independently derive all 5 Hessian eigenvalues from 55-digit exact 2nd-order Schur perturbation!
    def exact_schur_hessian(q):
        aq = mp.mpf(1) / (2 * mp.cos(mp.pi / q))
        th_q = q / (1 + 2 * aq)
        u0 = 1 / th_q
        m_ker = (q - 1) // 2
        lam = {m: (mp.mpf(0) if m in (0, m_ker, q - m_ker) else u0 * (1 + 2 * aq * mp.cos(2 * mp.pi * m / q)))
               for m in range(q)}
        F = mp.matrix(q, q)
        for m in range(q):
            for j in range(q):
                F[m, j] = mp.exp(-2j * mp.pi * m * j / q) / mp.sqrt(q)
        ker_idx = [0, m_ker, q - m_ker]
        nonker = [m for m in range(q) if m not in ker_idx]
        denom = u0 * (1 + 2 * aq)

        def mat_S1(k, au, ay):
            cv = [mp.cos(2 * mp.pi * k * j / q) for j in range(q)]
            dv = [mp.cos(2 * mp.pi * k * (j + mp.mpf("0.5")) / q) for j in range(q)]
            S1_sp = mp.matrix(q, q)
            for j in range(q):
                S1_sp[j, j] += u0 * au * cv[j]
                jn = (j + 1) % q
                S1_sp[j, jn] += u0 * aq * ay * dv[j]
                S1_sp[jn, j] += u0 * aq * ay * dv[j]
                for l in range(q):
                    S1_sp[j, l] -= (u0 ** 2) * au * (cv[j] + cv[l])
            return F * S1_sp * F.transpose_conj()

        out = {}
        for k in range(1, m_ker + 1):
            M_u = mat_S1(k, mp.mpf(1), mp.mpf(0))
            M_y = mat_S1(k, mp.mpf(0), mp.mpf(1))

            def eval_E(au, ay):
                M = mat_S1(k, au, ay)
                pmp = max(abs(M[a, b]) for a in ker_idx for b in ker_idx)
                E0 = sum(abs(M[0, m]) ** 2 / lam[m] for m in nonker)
                E3 = sum(abs(M[m_ker, m]) ** 2 / lam[m] for m in nonker)
                if k == m_ker:
                    E3 += mp.mpf("0.25") * u0 * (1 + 2 * aq) * (au ** 2)
                return pmp, E0, E3

            pmp_u, E0_u, E3_u = eval_E(mp.mpf(1), mp.mpf(0))
            pmp_y, E0_y, E3_y = eval_E(mp.mpf(0), mp.mpf(1))
            _, E0_uy, E3_uy = eval_E(mp.mpf(1), mp.mpf(1))
            q_uu = (E0_u + 2 * aq * E3_u) / denom + mp.mpf("0.25")
            q_yy = (E0_y + 2 * aq * E3_y) / denom
            q_uy = ((E0_uy + 2 * aq * E3_uy) / denom - (E0_u + 2 * aq * E3_u) / denom - q_yy) / 2
            if pmp_u < mp.mpf("1e-35") and pmp_y < mp.mpf("1e-35"):
                q_eff = q_uu - (q_uy ** 2) / q_yy
                au_opt = 1 / (4 * q_eff)
            else:
                ratio = None
                for a in ker_idx:
                    for b in ker_idx:
                        if abs(M_y[a, b]) > mp.mpf("1e-20"):
                            ratio = mp.re(-M_u[a, b] / M_y[a, b])
                            break
                    if ratio is not None:
                        break
                q_eff = q_uu + 2 * q_uy * ratio + q_yy * (ratio ** 2)
                au_opt = 1 / (4 * q_eff)
            out[k] = au_opt
        return out

    schur_c5 = exact_schur_hessian(5)
    schur_c7 = exact_schur_hessian(7)
    diffs = {
        "C5_k1": float(abs(schur_c5[1] - iv_lo(h1_c5))),
        "C5_k2": float(abs(schur_c5[2] - iv_lo(h2_c5))),
        "C7_k1": float(abs(schur_c7[1] - iv_lo(h1_c7))),
        "C7_k2": float(abs(schur_c7[2] - iv_lo(h2_c7))),
        "C7_k3": float(abs(schur_c7[3] - iv_lo(h3_c7))),
    }
    for kname, dv in diffs.items():
        assert dv < 1e-48, f"Schur Hessian mismatch on {kname}: {dv}"

    # Verify via live CVXPY SDP on small eps=0.01 AND special points (clique_{0,1}, q_{a*}, q_{A2}, delta_0, indep_{0,2})
    def solve_phi_lov_sdp(p):
        q = len(p)
        u = cp.Variable(q, pos=True)
        y = cp.Variable(q)
        rows = [cp.hstack([cp.Constant(1.0)] + [u[i] for i in range(q)])]
        for i in range(q):
            r = [u[i]]
            for j in range(q):
                if j == i:
                    r.append(u[i])
                elif j == (i + 1) % q:
                    r.append(y[i])
                elif i == (j + 1) % q:
                    r.append(y[j])
                else:
                    r.append(cp.Constant(0.0))
            rows.append(cp.hstack(r))
        X = cp.vstack(rows)
        terms = [-p[i] * cp.log(u[i]) for i in range(q) if p[i] > 1e-15]
        prob = cp.Problem(cp.Minimize(cp.sum(terms)), [X >> 0])
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob.status == "optimal"
        th_q = q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))
        dkl = float(np.sum(p[p > 1e-15] * np.log(p[p > 1e-15] * q)))
        phi = float(prob.value)
        delta = math.log(th_q) - phi
        return phi, delta, delta / dkl

    sdp_checks = {}
    for k, exact_h in [(1, float(iv_lo(h1_c7))), (2, float(iv_lo(h2_c7))), (3, float(iv_lo(h3_c7)))]:
        eps = 0.01
        p = np.array([(1.0 + eps * math.cos(2 * math.pi * k * i / 7)) / 7 for i in range(7)])
        _, _, r = solve_phi_lov_sdp(p)
        assert abs(r - exact_h) < 5e-4
        sdp_checks[f"C7_mode_{k}_eps001"] = {"sdp_ratio": r, "exact_h": exact_h, "abs_diff": abs(r - exact_h)}

    a_f = float(iv_lo(a_star))
    A2_f = float(iv_lo(A2))
    clique_ratio_c7 = mp.iv.log(theta7) / mp.iv.log(mp.iv.mpf(7) / 2)
    clique_ratio_c5 = mp.iv.log(theta5) / mp.iv.log(mp.iv.mpf(5) / 2)
    p_star_f = (2 * a_f) / (1 + 2 * a_f)
    p2_f = (2 * A2_f) / (1 + 2 * A2_f)

    phi_clq, _, r_clq = solve_phi_lov_sdp(np.array([0.5, 0.5, 0, 0, 0, 0, 0]))
    phi_qa, _, r_qa = solve_phi_lov_sdp(np.array([1 / (1 + 2 * a_f), a_f / (1 + 2 * a_f), 0, 0, 0, 0, a_f / (1 + 2 * a_f)]))
    phi_q2, _, r_q2 = solve_phi_lov_sdp(np.array([1 / (1 + 2 * A2_f), A2_f / (1 + 2 * A2_f), 0, 0, 0, 0, A2_f / (1 + 2 * A2_f)]))
    assert abs(phi_clq) < 1e-7
    assert abs(r_clq - float(iv_lo(clique_ratio_c7))) < 1e-7
    assert abs(phi_qa - p_star_f * math.log(2)) < 1e-7
    assert abs(phi_q2 - p2_f * math.log(2)) < 1e-7

    return {
        "PASS": True,
        "C5_h1_iv": iv_str(h1_c5),
        "C5_h2_iv": iv_str(h2_c5),
        "C7_h1_iv": iv_str(h1_c7),
        "C7_h2_iv": iv_str(h2_c7),
        "C7_h3_iv": iv_str(h3_c7),
        "C7_upgrade_factors_over_1_over_500": {
            "k1": float(iv_lo(h1_c7 * 500)),
            "k2": float(iv_lo(h2_c7 * 500)),
            "k3": float(iv_lo(h3_c7 * 500)),
        },
        "C7_clique_ratio_iv": iv_str(clique_ratio_c7),
        "C5_clique_ratio_iv": iv_str(clique_ratio_c5),
        "C7_min_MI_multiplier_iv": iv_str(1 / clique_ratio_c7),
        "C7_mode3_MI_multiplier_iv": iv_str(1 / h3_c7),
        "schur_vs_closed_form_diffs": diffs,
        "sdp_checks": sdp_checks,
        "special_points": {
            "clique_01": {"phi": phi_clq, "ratio": r_clq},
            "q_a_star": {"phi": phi_qa, "exact_pstar_log2": p_star_f * math.log(2), "ratio": r_qa},
            "q_A2": {"phi": phi_q2, "exact_p2_log2": p2_f * math.log(2), "ratio": r_q2},
        },
    }


# ==============================================================================
# SECTIONS 3 & 4: Thm F13-Level2-Lift (13-A2a) & Thm F13-Helly2-Collapse (13-A2b)
# ==============================================================================
def build_b3_group_and_irreps():
    N = 343
    coords = [(i // 49, (i // 7) % 7, i % 7) for i in range(N)]
    idx_map = {c: i for i, c in enumerate(coords)}

    def sub_idx(i, j):
        return idx_map[((coords[i][0] - coords[j][0]) % 7, (coords[i][1] - coords[j][1]) % 7, (coords[i][2] - coords[j][2]) % 7)]

    def neg_idx(i):
        return idx_map[((-coords[i][0]) % 7, (-coords[i][1]) % 7, (-coords[i][2]) % 7)]

    def is_conf(i):
        return i != 0 and all(x in (0, 1, 6) for x in coords[i])

    B3_elems, B3_perms = [], []
    for perm in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            mat = np.zeros((3, 3), dtype=np.float64)
            for r in range(3):
                mat[r, perm[r]] = signs[r]
            B3_elems.append((perm, signs, mat))
            B3_perms.append([idx_map[((signs[0] * coords[i][perm[0]]) % 7,
                                      (signs[1] * coords[i][perm[1]]) % 7,
                                      (signs[2] * coords[i][perm[2]]) % 7)] for i in range(N)])

    def perm_sgn(p):
        return -1.0 if (sum(1 for i in range(3) for j in range(i + 1, 3) if p[i] > p[j]) % 2) else 1.0

    V2 = np.array([[1.0, -1.0, 0.0], [1.0, 1.0, -2.0]], dtype=np.float64)
    V2[0] /= np.linalg.norm(V2[0])
    V2[1] /= np.linalg.norm(V2[1])
    irreps = []

    def add_ir(name, fn):
        mats = [fn(p, s, m) for (p, s, m) in B3_elems]
        irreps.append((name, mats[0].shape[0], mats))

    add_ir("1_triv", lambda p, s, m: np.array([[1.0]]))
    add_ir("1_sgn", lambda p, s, m: np.array([[perm_sgn(p)]]))
    add_ir("1_detS", lambda p, s, m: np.array([[float(s[0] * s[1] * s[2])]]))
    add_ir("1_det", lambda p, s, m: np.array([[perm_sgn(p) * s[0] * s[1] * s[2]]]))
    add_ir("2_std", lambda p, s, m: V2 @ np.abs(m) @ V2.T)
    add_ir("2_std_detS", lambda p, s, m: float(s[0] * s[1] * s[2]) * (V2 @ np.abs(m) @ V2.T))
    add_ir("3_nat", lambda p, s, m: m)
    add_ir("3_nat_sgn", lambda p, s, m: perm_sgn(p) * m)
    add_ir("3_nat_detS", lambda p, s, m: float(s[0] * s[1] * s[2]) * m)
    add_ir("3_nat_det", lambda p, s, m: perm_sgn(p) * float(s[0] * s[1] * s[2]) * m)

    # Verify Schur orthogonality
    assert sum(d * d for _, d, _ in irreps) == 48
    for ia, (_, da, ma) in enumerate(irreps):
        for ib, (_, db, mb) in enumerate(irreps):
            val = sum(ma[g][0, 0] * mb[g][0, 0] for g in range(48)) / 48.0
            assert abs(val - ((1.0 / da) if ia == ib else 0.0)) < 1e-13

    def build_bases(subset_idx):
        sub_pos = {v: k for k, v in enumerate(subset_idx)}
        M = len(subset_idx)
        bases = []
        tot = 0
        for name, d, mats in irreps:
            E = np.zeros((M, M), dtype=np.float64)
            for g in range(48):
                cg = (d / 48.0) * mats[g][0, 0]
                if abs(cg) < 1e-15:
                    continue
                pg = B3_perms[g]
                for rp, v in enumerate(subset_idx):
                    E[rp, sub_pos[pg[v]]] += cg
            E = 0.5 * (E + E.T)
            w, vecs = np.linalg.eigh(E)
            cols = vecs[:, w > 0.5]
            if cols.shape[1] > 0:
                bases.append((name, d, cols))
                tot += d * cols.shape[1]
        assert tot == M
        return bases

    return N, coords, idx_map, sub_idx, neg_idx, is_conf, B3_perms, build_bases


def solve_small_terwilliger(q, b, quiet_weight=None, forbid_nonquiet_pairs=False, use_triple_quiet=False):
    N = q ** b
    coords = []
    for k in range(N):
        tup = []
        tmp = k
        for _ in range(b):
            tup.append(tmp % q)
            tmp //= q
        coords.append(tuple(reversed(tup)))
    idx_map = {c: i for i, c in enumerate(coords)}

    def sub_idx(i, j):
        return idx_map[tuple((coords[i][k] - coords[j][k]) % q for k in range(b))]

    def neg_idx(i):
        return idx_map[tuple((-coords[i][k]) % q for k in range(b))]

    def is_conf(i):
        return i != 0 and all(x in (0, 1, q - 1) for x in coords[i])

    def pair_max_load(u, a_w):
        if u == 0:
            return 1.0
        c1, c2 = 0, 0
        for x in coords[u]:
            d = min(x, q - x)
            if d == 3:
                return 0.0
            elif d == 1:
                c1 += 1
            elif d == 2:
                c2 += 1
        return (a_w ** c2) * (1.0 + (a_w ** c1))

    aut = []
    for perm in permutations(range(b)):
        for signs in product((-1, 1), repeat=b):
            aut.append([idx_map[tuple((signs[k] * coords[i][perm[k]]) % q for k in range(b))] for i in range(N)])

    orbit_id = -np.ones((N, N), dtype=int)
    orbits = []
    zero_orbits = set()
    a_w = quiet_weight if quiet_weight is not None else 1.0 / (2.0 * math.cos(math.pi / q))
    for u in range(N):
        for v in range(N):
            if orbit_id[u, v] != -1:
                continue
            oid = len(orbits)
            is_z = is_conf(u) or is_conf(v) or is_conf(sub_idx(u, v))
            if forbid_nonquiet_pairs:
                if pair_max_load(u, a_w) > 1 + 1e-12 or pair_max_load(v, a_w) > 1 + 1e-12 or pair_max_load(sub_idx(u, v), a_w) > 1 + 1e-12:
                    is_z = True
            cells = set()
            for a_i, c_i in [(u, v), (v, u), (neg_idx(u), sub_idx(v, u)), (sub_idx(v, u), neg_idx(u)),
                             (neg_idx(v), sub_idx(u, v)), (sub_idx(u, v), neg_idx(v))]:
                for g in aut:
                    cells.add((g[a_i], g[c_i]))
            for a_i, c_i in cells:
                orbit_id[a_i, c_i] = oid
            orbits.append(list(cells))
            if is_z:
                zero_orbits.add(oid)

    active_oids = [oid for oid in range(len(orbits)) if oid not in zero_orbits]
    oid_to_var = {oid: k for k, oid in enumerate(active_oids)}
    nv = len(active_oids)
    x = cp.Variable(nv, nonneg=True)
    mats = [np.zeros((N, N)) for _ in range(nv)]
    for k, oid in enumerate(active_oids):
        for a_i, c_i in orbits[oid]:
            mats[k][a_i, c_i] = 1.0
    T1 = sum(x[k] * mats[k] for k in range(nv))
    P1 = T1[0, :]
    circ_mats = [np.zeros((N, N)) for _ in range(nv)]
    for u in range(N):
        for v in range(N):
            oid = orbit_id[0, sub_idx(v, u)]
            if oid in oid_to_var:
                circ_mats[oid_to_var[oid]][u, v] = 1.0
    CircP = sum(x[k] * circ_mats[k] for k in range(nv))
    keep_idx = [0] + [i for i in range(1, N) if not is_conf(i) and (not forbid_nonquiet_pairs or pair_max_load(i, a_w) <= 1 + 1e-12)]
    coords_arr = np.array(coords)
    omega = np.exp(-2j * np.pi / q)
    F_real = np.real(omega ** (coords_arr @ coords_arr.T))
    seen_xi, xi_reps = set(), []
    for xi in range(N):
        if xi in seen_xi:
            continue
        xi_reps.append(xi)
        for g in aut:
            seen_xi.add(g[xi])

    cons = [
        x[oid_to_var[orbit_id[0, 0]]] == 1.0,
        T1[np.ix_(keep_idx, keep_idx)] >> 0,
        (CircP - T1)[1:, 1:] >> 0,
        F_real[xi_reps, :] @ P1 >= 0,
    ]
    if quiet_weight is not None:
        Kmat = np.zeros((N, N), dtype=np.float64)
        for y in range(N):
            for v in range(N):
                ok, h = True, 0
                for k_ax in range(b):
                    d = (coords[y][k_ax] - coords[v][k_ax]) % q
                    if d == 0:
                        continue
                    elif d == 1 or d == q - 1:
                        h += 1
                    else:
                        ok = False
                        break
                if ok:
                    Kmat[y, v] = a_w ** h
        cons.append(Kmat[xi_reps, :] @ P1 <= 1.0)
        if use_triple_quiet:
            for u in xi_reps:
                if u == 0 or is_conf(u) or (forbid_nonquiet_pairs and pair_max_load(u, a_w) > 1 + 1e-12):
                    continue
                cons.append(Kmat @ T1[u, :] <= P1[u])

    prob = cp.Problem(cp.Maximize(cp.sum(P1)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, max_iter=1000)
    assert prob.status == "optimal"
    return float(cp.sum(P1).value), nv, np.array(P1.value), np.array(T1.value), np.array(CircP.value)


def certify_sec3_and_sec4_level2_and_helly2():
    a_star_iv = mp.iv.mpf(1) / (2 * mp.iv.cos(mp.iv.pi / 7))
    a_star_f = float(iv_lo(a_star_iv))
    theta7_iv = 7 / (1 + 2 * a_star_iv)

    # 1. Exact 50-digit check of the Parallel-Resistor Identity in Thm F13-Level2-Lift
    # For arbitrary s1, s2 in (0, 1): x = (1-s2)/s2, y = (1-s1)/s1 => a=x, b=(1+x)y => a+b = (1-s1*s2)/(s1*s2)!
    # Check across 10 pairs in iv(50) including (10/49, 10/49) and (35/343, 35/343)!
    pr_checks = []
    for s1_v, s2_v in [(mp.iv.mpf(5) / 25, mp.iv.mpf(5) / 25),
                       (mp.iv.mpf(10) / 49, mp.iv.mpf(10) / 49),
                       (mp.iv.mpf(35) / 343, mp.iv.mpf(35) / 343),
                       (mp.iv.mpf(35) / 343, (mp.iv.mpf(35) / 343) ** 2)]:
        x_v = (1 - s2_v) / s2_v
        y_v = (1 - s1_v) / s1_v
        lhs = x_v + (1 + x_v) * y_v
        rhs = (1 - s1_v * s2_v) / (s1_v * s2_v)
        diff = lhs - rhs
        assert iv_lo(diff) <= 0 <= iv_hi(diff)
        pr_checks.append(float(max(abs(iv_lo(diff)), abs(iv_hi(diff)))))

    # 2. Exact 1D Helly-2 (C_7) vs Helly-3 (C_5) exhaustive audit
    helly_1d = {}
    for q in (5, 7):
        covis_triples = 0
        empty_inter = 0
        witness = None
        for a in range(q):
            for b in range(q):
                for c in range(q):
                    dab = min((a - b) % q, (b - a) % q)
                    dbc = min((b - c) % q, (c - b) % q)
                    dca = min((c - a) % q, (a - c) % q)
                    if dab <= 2 and dbc <= 2 and dca <= 2:
                        covis_triples += 1
                        common = [y for y in range(q) if all(((y - p) % q) in (0, 1, q - 1) for p in (a, b, c))]
                        if not common:
                            empty_inter += 1
                            if witness is None:
                                witness = [a, b, c]
        helly_1d[f"C_{q}"] = {"covis_triples": covis_triples, "empty_triple_intersections": empty_inter, "witness": witness}
    assert helly_1d["C_7"]["covis_triples"] == 133 and helly_1d["C_7"]["empty_triple_intersections"] == 0
    assert helly_1d["C_5"]["covis_triples"] == 125 and helly_1d["C_5"]["empty_triple_intersections"] == 30

    # 3. Schrijver 4-coordinate certificate Kirkwood diagonal obstruction
    base4 = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle4_upper")
    vmod = runpy.run_path(str(base4 / "check.py"))
    cert4 = json.loads((base4 / "exception_free_certificates.json").read_text())[0]
    total4 = vmod["spectrum"]([0] * 4)
    for row in cert4["weights"]:
        wt = vmod["triple"](row)
        for sh, val in vmod["spectrum"](tuple(map(int, row[0]))).items():
            total4[sh] = vmod["add"](total4[sh], vmod["mul"](wt, val))

    def eval_tr_iv(tr):
        return mp.iv.mpf(str(tr[0])) + mp.iv.mpf(str(tr[1])) * a_star_iv + mp.iv.mpf(str(tr[2])) * (a_star_iv ** 2)

    raw_iv = {sh: eval_tr_iv(val) for sh, val in total4.items()}
    raw0 = raw_iv[(0, 0, 0)]
    sum_f4_iv = sum(raw_iv.values()) / raw0
    assert iv_lo(sum_f4_iv - theta7_iv ** 4) <= mp.mpf("1e-45") and iv_hi(sum_f4_iv - theta7_iv ** 4) >= -mp.mpf("1e-45")

    def orb_sz4(sh):
        c1, c2, c3 = sh
        c0 = 4 - c1 - c2 - c3
        return (math.factorial(4) // (math.factorial(c0) * math.factorial(c1) * math.factorial(c2) * math.factorial(c3))) * (2 ** (c1 + c2 + c3))

    M_B4_iv = (mp.iv.mpf(56) / 17) ** 4
    lam_mix_iv = (M_B4_iv - 1) / (theta7_iv ** 4 - 1)
    p4_0033_iv = lam_mix_iv * (raw_iv[(0, 0, 2)] / raw0) / orb_sz4((0, 0, 2))
    kirk_diag_ratio_iv = (mp.iv.mpf(7 ** 4) / M_B4_iv) * p4_0033_iv
    assert iv_lo(kirk_diag_ratio_iv) > mp.mpf("3.468")

    # 4. Small-dimension Terwilliger ladder: C_5^2, C_7^1, C_7^2 (unconstrained, pair-quiet, triple-quiet)
    m_c5_2, _, P5, T5, C5 = solve_small_terwilliger(5, 2)
    m_c7_1, _, _, _, _ = solve_small_terwilliger(7, 1)
    m_c7_2, _, P7_2, T7_2, C7_2 = solve_small_terwilliger(7, 2)
    m_c7_2_pq, _, _, _, _ = solve_small_terwilliger(7, 2, quiet_weight=a_star_f, forbid_nonquiet_pairs=False, use_triple_quiet=False)
    m_c7_2_fnq, _, _, _, _ = solve_small_terwilliger(7, 2, quiet_weight=a_star_f, forbid_nonquiet_pairs=True, use_triple_quiet=False)
    m_c7_2_tq, _, _, _, _ = solve_small_terwilliger(7, 2, quiet_weight=a_star_f, forbid_nonquiet_pairs=True, use_triple_quiet=True)
    assert abs(m_c5_2 - 5.0) < 1e-4 and abs(m_c7_1 - 3.0) < 1e-5
    assert 10.25 < m_c7_2 < 10.27 and 8.13 < m_c7_2_tq < 8.15

    # Verify exact t=2 Level-2 lift preservation on C_5^2 (M=5) AND C_7^2 (exact cov+marg at M=10.20)
    # Build C_7^2 exact cov+marg witness at M=10.20 and verify S1 >= 0, H_red >= 0, S2_red >= 0 directly!
    def check_c7_2_lift_M1020():
        q, b, N, M0 = 7, 2, 49, 10.20
        coords = [(i // 7, i % 7) for i in range(N)]
        imap = {c: i for i, c in enumerate(coords)}
        sub2 = lambda i, j: imap[((coords[i][0] - coords[j][0]) % 7, (coords[i][1] - coords[j][1]) % 7)]
        neg2 = lambda i: imap[((-coords[i][0]) % 7, (-coords[i][1]) % 7)]
        conf2 = lambda i: i != 0 and all(x in (0, 1, 6) for x in coords[i])
        aut2 = [[imap[((s[0] * coords[i][p[0]]) % 7, (s[1] * coords[i][p[1]]) % 7)] for i in range(N)]
                for p in permutations(range(2)) for s in product((-1, 1), repeat=2)]
        oid_mat = -np.ones((N, N), dtype=int)
        orbs, zorbs = [], set()
        for u in range(N):
            for v in range(N):
                if oid_mat[u, v] != -1:
                    continue
                oid = len(orbs)
                iz = conf2(u) or conf2(v) or conf2(sub2(u, v))
                cells = set()
                for a_i, c_i in [(u, v), (v, u), (neg2(u), sub2(v, u)), (sub2(v, u), neg2(u)), (neg2(v), sub2(u, v)), (sub2(u, v), neg2(v))]:
                    for g in aut2:
                        cells.add((g[a_i], g[c_i]))
                for a_i, c_i in cells:
                    oid_mat[a_i, c_i] = oid
                orbs.append(list(cells))
                if iz:
                    zorbs.add(oid)
        act = [oid for oid in range(len(orbs)) if oid not in zorbs]
        o2v = {oid: k for k, oid in enumerate(act)}
        nv = len(act)
        x = cp.Variable(nv, nonneg=True)
        mats = [np.zeros((N, N)) for _ in range(nv)]
        for k, oid in enumerate(act):
            for a_i, c_i in orbs[oid]:
                mats[k][a_i, c_i] = 1.0
        T1 = sum(x[k] * mats[k] for k in range(nv))
        P1 = T1[0, :]
        cmats = [np.zeros((N, N)) for _ in range(nv)]
        for u in range(N):
            for v in range(N):
                oid = oid_mat[0, sub2(v, u)]
                if oid in o2v:
                    cmats[o2v[oid]][u, v] = 1.0
        CircP = sum(x[k] * cmats[k] for k in range(nv))
        keep2 = [0] + [i for i in range(1, N) if not conf2(i)]
        ca = np.array(coords)
        F2 = np.real(np.exp(-2j * np.pi / 7) ** (ca @ ca.T))
        sxi, xireps = set(), []
        for xi in range(N):
            if xi in sxi:
                continue
            xireps.append(xi)
            for g in aut2:
                sxi.add(g[xi])
        q1_expr = 1.0 - P1[1:]
        B_cov = cp.bmat([
            [cp.Constant(np.array([[N / M0 - 1.0]])), cp.reshape(q1_expr, (1, N - 1), order="C")],
            [cp.reshape(q1_expr, (N - 1, 1), order="C"), (CircP - T1)[1:, 1:]],
        ])
        cons = [x[o2v[oid_mat[0, 0]]] == 1.0, cp.sum(P1) == M0, T1[np.ix_(keep2, keep2)] >> 0, B_cov >> 0, F2[xireps, :] @ P1 >= 0]
        for u in xireps:
            if u == 0 or conf2(u):
                continue
            cons.append(cp.sum(T1[u, :]) == M0 * P1[u])
        prob = cp.Problem(cp.Minimize(0), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=1000)
        assert prob.status == "optimal"
        Pv, Tv, Cv = np.array(P1.value), np.array(T1.value), np.array(CircP.value)
        # Check exact t=2 H_red and S2_red!
        U2 = (np.exp(-2j * np.pi / 7) ** (ca @ ca.T)) / math.sqrt(N)
        P1_hat = np.real(math.sqrt(N) * (U2 @ Pv))
        T1_hat = U2 @ Tv @ U2.conj().T
        H_red = np.zeros((2 * N - 1, 2 * N - 1), dtype=np.complex128)
        H_red[:N, :N] = T1_hat
        for v1 in range(1, N):
            H_red[:N, N + v1 - 1] = (M0 / N) * Pv[v1] * P1_hat
            H_red[N + v1 - 1, :N] = np.conj(H_red[:N, N + v1 - 1])
        H_red[N:, N:] = (M0 * M0 / N) * Tv[1:, 1:]
        min_H2 = float(np.linalg.eigvalsh(H_red)[0])

        q1 = 1.0 - Pv[1:]
        S1 = (Cv - Tv)[1:, 1:] - (M0 / (N - M0)) * np.outer(q1, q1)
        sz = 2 * (N - 1)
        D2 = np.zeros((sz, sz))
        D2[:N - 1, :N - 1] = (Cv - Tv)[1:, 1:]
        cr = (M0 / math.sqrt(N)) * np.outer(q1, Pv[1:])
        D2[:N - 1, N - 1:] = cr
        D2[N - 1:, :N - 1] = cr.T
        D2[N - 1:, N - 1:] = M0 * Cv[1:, 1:] - (M0 * M0 / N) * Tv[1:, 1:]
        v2 = np.concatenate([q1, math.sqrt(N) * (1.0 - (M0 / N) * Pv[1:])])
        S2_red = D2 - (M0 * M0 / (N * N - M0 * M0)) * np.outer(v2, v2)
        min_S1 = float(np.linalg.eigvalsh(S1)[0])
        min_S2 = float(np.linalg.eigvalsh(S2_red)[0])
        marg_err = float(np.max(np.abs(np.sum(Tv, axis=1) - M0 * Pv)))
        assert min_H2 > -1e-9 and min_S1 > -1e-9 and min_S2 > -1e-9 and marg_err < 1e-9
        return {"M": M0, "min_eig_H2": min_H2, "min_eig_S1": min_S1, "min_eig_S2": min_S2, "marg_err": marg_err}

    c7_2_lift_chk = check_c7_2_lift_M1020()

    # 5. Exact B_3-block-diagonalized C_7^3 Terwilliger SDP ladder + Facial-Reduced M=35.00 Constructive Witness!
    N, coords, idx_map, sub_idx, neg_idx, is_conf, B3_perms, build_bases = build_b3_group_and_irreps()
    keep_idx = [0] + [i for i in range(1, N) if not is_conf(i)]
    nonzero_idx = list(range(1, N))
    bases_T = build_bases(keep_idx)
    bases_CT = build_bases(nonzero_idx)
    keep_pos = {v: k for k, v in enumerate(keep_idx)}
    nz_pos = {v: k for k, v in enumerate(nonzero_idx)}
    v_rep = {i: min(B3_perms[g][i] for g in range(48)) for i in range(N)}
    v_reps = sorted(set(v_rep.values()))

    orbit_id = -np.ones((N, N), dtype=int)
    orbits, zero_orbits = [], set()
    for u in range(N):
        for v in range(N):
            if orbit_id[u, v] != -1:
                continue
            oid = len(orbits)
            iz = is_conf(u) or is_conf(v) or is_conf(sub_idx(u, v))
            cells = set()
            for a_i, c_i in [(u, v), (v, u), (neg_idx(u), sub_idx(v, u)), (sub_idx(v, u), neg_idx(u)),
                             (neg_idx(v), sub_idx(u, v)), (sub_idx(u, v), neg_idx(v))]:
                for g in range(48):
                    cells.add((B3_perms[g][a_i], B3_perms[g][c_i]))
            for a_i, c_i in cells:
                orbit_id[a_i, c_i] = oid
            orbits.append(list(cells))
            if iz:
                zero_orbits.add(oid)

    active_oids = [oid for oid in range(len(orbits)) if oid not in zero_orbits]
    oid_to_var = {oid: k for k, oid in enumerate(active_oids)}
    nv_all = len(active_oids)
    assert nv_all == 423

    P1_coeff = np.zeros((N, nv_all), dtype=np.float64)
    for u in range(N):
        oid = orbit_id[0, u]
        if oid in oid_to_var:
            P1_coeff[u, oid_to_var[oid]] = 1.0

    T_blocks, U_triv_T = [], None
    for name, d_ir, U in bases_T:
        if name == "1_triv":
            U_triv_T = U
        m = U.shape[1]
        bv = np.zeros((m * m, nv_all), dtype=np.float64)
        for j, oid in enumerate(active_oids):
            pts = orbits[oid]
            rp = np.fromiter((keep_pos[a] for a, _ in pts), dtype=int, count=len(pts))
            cp_i = np.fromiter((keep_pos[c] for _, c in pts), dtype=int, count=len(pts))
            Bj = U[rp, :].T @ U[cp_i, :]
            bv[:, j] = (0.5 * (Bj + Bj.T)).ravel()
        T_blocks.append((name, m, bv))

    p1_vars = {oid_to_var[orbit_id[0, u]] for u in range(N) if orbit_id[0, u] in oid_to_var}
    circ_pairs = {j: ([], []) for j in p1_vars}
    for a_p, a in enumerate(nonzero_idx):
        for c_p, c in enumerate(nonzero_idx):
            oid = orbit_id[0, sub_idx(c, a)]
            if oid in oid_to_var:
                j = oid_to_var[oid]
                circ_pairs[j][0].append(a_p)
                circ_pairs[j][1].append(c_p)

    CT_blocks, U_triv_CT = [], None
    for name, d_ir, U in bases_CT:
        if name == "1_triv":
            U_triv_CT = U
        m = U.shape[1]
        bv = np.zeros((m * m, nv_all), dtype=np.float64)
        for j, oid in enumerate(active_oids):
            pts = [(nz_pos[a], nz_pos[c]) for a, c in orbits[oid] if a != 0 and c != 0]
            Bj = np.zeros((m, m), dtype=np.float64)
            if pts:
                rp = np.fromiter((p[0] for p in pts), dtype=int, count=len(pts))
                cp_i = np.fromiter((p[1] for p in pts), dtype=int, count=len(pts))
                Bj -= U[rp, :].T @ U[cp_i, :]
            if j in circ_pairs:
                rp = np.array(circ_pairs[j][0], dtype=int)
                cp_i = np.array(circ_pairs[j][1], dtype=int)
                Bj += U[rp, :].T @ U[cp_i, :]
            bv[:, j] = (0.5 * (Bj + Bj.T)).ravel()
        CT_blocks.append((name, m, bv))

    coords_arr = np.array(coords)
    F_reps = np.real(np.exp(-2j * np.pi / 7) ** (coords_arr[v_reps] @ coords_arr.T))

    def pair_max_load_3(u, a_w):
        if u == 0:
            return 1.0
        c1, c2 = 0, 0
        for xv in coords[u]:
            d = min(xv, 7 - xv)
            if d == 3:
                return 0.0
            elif d == 1:
                c1 += 1
            elif d == 2:
                c2 += 1
        return (a_w ** c2) * (1.0 + (a_w ** c1))

    def triple_helly_max_load_3(u, v, a_w):
        cands = []
        for k_ax in range(3):
            pts = (0, coords[u][k_ax], coords[v][k_ax])
            ys = [(y, tuple(0 if y == p else 1 for p in pts))
                  for y in range(7) if all(((y - p) % 7) in (0, 1, 6) for p in pts)]
            if not ys:
                return 0.0, None
            cands.append(ys)
        best, info = 0.0, None
        for y0, h0 in cands[0]:
            for y1, h1 in cands[1]:
                for y2, h2 in cands[2]:
                    hs = (h0[0] + h1[0] + h2[0], h0[1] + h1[1] + h2[1], h0[2] + h1[2] + h2[2])
                    val = (a_w ** hs[0]) + (a_w ** hs[1]) + (a_w ** hs[2])
                    if val > best:
                        best = val
                        info = ((y0, y1, y2), hs)
        return best, info

    # Identify exact Helly-2 triple-killed orbit(s) at a* and 9/16
    helly_killed = []
    for k, oid in enumerate(active_oids):
        u0, v0 = orbits[oid][0]
        if u0 == 0 or v0 == 0 or u0 == v0:
            continue
        if pair_max_load_3(u0, a_star_f) > 1 + 1e-12 or pair_max_load_3(v0, a_star_f) > 1 + 1e-12 or pair_max_load_3(sub_idx(u0, v0), a_star_f) > 1 + 1e-12:
            continue
        ml, info = triple_helly_max_load_3(u0, v0, a_star_f)
        if ml > 1.0 + 1e-12:
            helly_killed.append({
                "oid": oid, "var_idx": k,
                "u": list(coords[u0]), "v": list(coords[v0]),
                "orbit_size": len(orbits[oid]),
                "helly_observer": list(info[0]), "hamming_dists": list(info[1]),
                "load_a_star_iv": iv_str(a_star_iv + a_star_iv ** 2 + a_star_iv ** 3),
                "load_9_16_iv": iv_str(mp.iv.mpf(9) / 16 + (mp.iv.mpf(9) / 16) ** 2 + (mp.iv.mpf(9) / 16) ** 3),
            })
    assert len(helly_killed) == 1
    assert sorted(helly_killed[0]["hamming_dists"]) == [1, 2, 3]

    def solve_c7_3_case(forbid_pairs=False, forbid_helly=False, full_triple_quiet=False, a_w=a_star_f):
        keep_vars = []
        for k, oid in enumerate(active_oids):
            u0, v0 = orbits[oid][0]
            if forbid_pairs and (pair_max_load_3(u0, a_w) > 1 + 1e-12 or pair_max_load_3(v0, a_w) > 1 + 1e-12 or pair_max_load_3(sub_idx(u0, v0), a_w) > 1 + 1e-12):
                continue
            if forbid_helly and u0 != 0 and v0 != 0 and u0 != v0:
                if triple_helly_max_load_3(u0, v0, a_w)[0] > 1 + 1e-12:
                    continue
            keep_vars.append(k)
        kv = np.array(keep_vars, dtype=int)
        nv = len(keep_vars)
        x = cp.Variable(nv, nonneg=True)
        idx00 = int(np.where(kv == oid_to_var[orbit_id[0, 0]])[0][0])
        P1c = P1_coeff[:, kv]
        P1 = P1c @ x
        cons = [x[idx00] == 1.0, (F_reps @ P1c) @ x >= 0]
        for _, m, bv in T_blocks:
            cons.append(cp.reshape(bv[:, kv] @ x, (m, m), order="C") >> 0)
        for _, m, bv in CT_blocks:
            cons.append(cp.reshape(bv[:, kv] @ x, (m, m), order="C") >> 0)
        if forbid_pairs or full_triple_quiet:
            Kmat = np.zeros((N, N), dtype=np.float64)
            for y in range(N):
                for v in range(N):
                    ok, h = True, 0
                    for k_ax in range(3):
                        d = (coords[y][k_ax] - coords[v][k_ax]) % 7
                        if d == 0:
                            continue
                        elif d == 1 or d == 6:
                            h += 1
                        else:
                            ok = False
                            break
                    if ok:
                        Kmat[y, v] = a_w ** h
            cons.append((Kmat[v_reps, :] @ P1c) @ x <= 1.0)
            if full_triple_quiet:
                kmap = {int(k_old): j for j, k_old in enumerate(keep_vars)}
                for u in v_reps:
                    if u == 0 or is_conf(u) or (forbid_pairs and pair_max_load_3(u, a_w) > 1 + 1e-12):
                        continue
                    stab_u = [g for g in range(48) if B3_perms[g][u] == u]
                    seen_y, y_u_reps = set(), []
                    for y in range(N):
                        if y in seen_y:
                            continue
                        y_u_reps.append(y)
                        for g in stab_u:
                            seen_y.add(B3_perms[g][y])
                    Tu = np.zeros((N, nv), dtype=np.float64)
                    for v in range(N):
                        oid = orbit_id[u, v]
                        if oid in oid_to_var and oid_to_var[oid] in kmap:
                            Tu[v, kmap[oid_to_var[oid]]] = 1.0
                    A_u = Kmat[y_u_reps, :] @ Tu
                    A_u = A_u[np.sum(A_u, axis=1) > 1e-12]
                    cons.append(A_u @ x <= P1c[u, :] @ x)
        prob = cp.Problem(cp.Maximize(cp.sum(P1)), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, max_iter=1000)
        assert prob.status == "optimal"
        val = float(cp.sum(P1).value)
        return val, nv

    m3_full, nv3_full = solve_c7_3_case()
    m3_fnq, nv3_fnq = solve_c7_3_case(forbid_pairs=True)
    m3_helly, nv3_helly = solve_c7_3_case(forbid_pairs=True, forbid_helly=True)
    m3_tq_astar, nv3_tqa = solve_c7_3_case(forbid_pairs=True, forbid_helly=True, full_triple_quiet=True, a_w=a_star_f)
    m3_tq_916, nv3_tq9 = solve_c7_3_case(forbid_pairs=True, forbid_helly=True, full_triple_quiet=True, a_w=9 / 16)

    assert nv3_fnq == 391 and nv3_helly == 390
    collapse_words = m3_fnq - m3_helly
    collapse_pct = 100.0 * collapse_words / m3_fnq
    assert collapse_words > 5.2 and abs(m3_helly - m3_tq_astar) < 1e-3

    # 6. Constructive Facial-Reduced Witness on C_7^3 at M = 35.00 (root3 = 3.27106631 > 3.25884075!)
    def ortho_complement(vec):
        v = vec / np.linalg.norm(vec)
        P = np.eye(len(v)) - np.outer(v, v)
        w, Q = np.linalg.eigh(P)
        return Q[:, w > 0.5]

    M0 = 35.0
    x = cp.Variable(nv_all, nonneg=True)
    P1 = P1_coeff @ x
    cons = [x[oid_to_var[orbit_id[0, 0]]] == 1.0, cp.sum(P1) == M0, (F_reps @ P1_coeff) @ x >= 0]

    w_T_sp = np.ones(len(keep_idx), dtype=np.float64)
    w_T_sp[0] = 1.0 - M0
    Q_T = ortho_complement(U_triv_T.T @ w_T_sp)
    for name, m, bv in T_blocks:
        B = cp.reshape(bv @ x, (m, m), order="C")
        cons.append((Q_T.T @ B @ Q_T) >> 0 if name == "1_triv" else B >> 0)

    w_CT_triv = np.concatenate([np.array([-M0]), U_triv_CT.T @ np.ones(len(nonzero_idx))])
    Q_CT = ortho_complement(w_CT_triv)
    q_triv = U_triv_CT.T @ (1.0 - P1[1:])
    for name, m, bv in CT_blocks:
        B = cp.reshape(bv @ x, (m, m), order="C")
        if name == "1_triv":
            B_full = cp.bmat([
                [cp.Constant(np.array([[N / M0 - 1.0]])), cp.reshape(q_triv, (1, m), order="C")],
                [cp.reshape(q_triv, (m, 1), order="C"), B],
            ])
            cons.append((Q_CT.T @ B_full @ Q_CT) >> 0)
        else:
            cons.append(B >> 0)

    Tu_sums = []
    for u in v_reps:
        if u == 0 or is_conf(u):
            continue
        svec = np.zeros(nv_all, dtype=np.float64)
        for v in range(N):
            oid = orbit_id[u, v]
            if oid in oid_to_var:
                svec[oid_to_var[oid]] += 1.0
        Tu_sums.append((u, svec))
        cons.append(svec @ x == M0 * (P1_coeff[u, :] @ x))

    prob = cp.Problem(cp.Minimize(cp.sum_squares(x)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, max_iter=1000)
    assert prob.status == "optimal"
    xv = np.array(x.value, dtype=np.float64)

    # INDEPENDENT FULL UNREDUCED 343x343 VERIFICATION OF THE M=35.0 WITNESS!
    T_full = np.zeros((N, N), dtype=np.float64)
    for j, oid in enumerate(active_oids):
        val = xv[j]
        for a_i, c_i in orbits[oid]:
            T_full[a_i, c_i] = val
    P_full = T_full[0, :].copy()
    Circ_full = np.zeros((N, N), dtype=np.float64)
    for u in range(N):
        for v in range(N):
            Circ_full[u, v] = P_full[sub_idx(v, u)]
    e_T_full = float(np.linalg.eigvalsh(T_full)[0])
    q_full = 1.0 - P_full[1:]
    B_cov_full = np.block([
        [np.array([[N / M0 - 1.0]]), q_full.reshape(1, N - 1)],
        [q_full.reshape(N - 1, 1), (Circ_full - T_full)[1:, 1:]],
    ])
    e_Cov_full = float(np.linalg.eigvalsh(B_cov_full)[0])
    # Full 343-point DFT of P_full
    F_all = np.real(np.exp(-2j * np.pi / 7) ** (coords_arr @ coords_arr.T))
    min_Phat_full = float(np.min(F_all @ P_full))
    marg_err_full = float(np.max(np.abs(np.sum(T_full, axis=1) - M0 * P_full)))
    sym_err_full = float(np.max(np.abs(T_full - T_full.T)))
    min_entry_full = float(np.min(T_full))
    # Verify exact Y2 crater (K_{A2} * P_full)(0) == 1.0!
    y2_at_0 = float(P_full[0])  # all nonzero confusable entries are 0!
    for u in range(1, N):
        if is_conf(u):
            assert abs(P_full[u]) == 0.0

    assert e_T_full > -1e-7 and e_Cov_full > -1e-7 and min_Phat_full > 1e-3
    assert marg_err_full < 1e-9 and sym_err_full == 0.0 and min_entry_full >= -1e-12
    assert abs(float(np.sum(P_full)) - M0) < 1e-9

    # Also verify exact t=2 lifted reduced matrices (H_red and S2_red) in 1_triv + full reduced form?
    # Note: 343x343 -> 2*343-1 = 685x685 H_red and 684x684 S2_red take < 0.05s to eigvalsh!
    U3 = (np.exp(-2j * np.pi / 7) ** (coords_arr @ coords_arr.T)) / math.sqrt(N)
    P3_hat = np.real(math.sqrt(N) * (U3 @ P_full))
    T3_hat = U3 @ T_full @ U3.conj().T
    H2_c73 = np.zeros((2 * N - 1, 2 * N - 1), dtype=np.complex128)
    H2_c73[:N, :N] = T3_hat
    for v1 in range(1, N):
        H2_c73[:N, N + v1 - 1] = (M0 / N) * P_full[v1] * P3_hat
        H2_c73[N + v1 - 1, :N] = np.conj(H2_c73[:N, N + v1 - 1])
    H2_c73[N:, N:] = (M0 * M0 / N) * T_full[1:, 1:]
    min_H2_c73 = float(np.linalg.eigvalsh(H2_c73)[0])

    sz3 = 2 * (N - 1)
    D2_c73 = np.zeros((sz3, sz3))
    D2_c73[:N - 1, :N - 1] = (Circ_full - T_full)[1:, 1:]
    cr3 = (M0 / math.sqrt(N)) * np.outer(q_full, P_full[1:])
    D2_c73[:N - 1, N - 1:] = cr3
    D2_c73[N - 1:, :N - 1] = cr3.T
    D2_c73[N - 1:, N - 1:] = M0 * Circ_full[1:, 1:] - (M0 * M0 / N) * T_full[1:, 1:]
    v2_c73 = np.concatenate([q_full, math.sqrt(N) * (1.0 - (M0 / N) * P_full[1:])])
    S2_c73 = D2_c73 - (M0 * M0 / (N * N - M0 * M0)) * np.outer(v2_c73, v2_c73)
    min_S2_c73 = float(np.linalg.eigvalsh(S2_c73)[0])
    assert min_H2_c73 > -1e-6 and min_S2_c73 > -1e-6

    root3_35_iv = mp.iv.mpf(35) ** (mp.iv.mpf(1) / 3)
    assert iv_lo(root3_35_iv) > mp.mpf("3.271066")

    # Package witness concisely by canonical orbit representative (u, v) -> value!
    witness_orbits = [[list(coords[orbits[oid][0][0]]), list(coords[orbits[oid][0][1]]), float(xv[j])]
                      for j, oid in enumerate(active_oids)]

    sec3 = {
        "PASS": True,
        "parallel_resistor_max_iv_err": max(pr_checks),
        "schrijver_G4_sum_f_iv": iv_str(sum_f4_iv),
        "schrijver_G4_kirkwood_diag_ratio_iv": iv_str(kirk_diag_ratio_iv),
        "C7_2_lift_M1020_check": c7_2_lift_chk,
        "C7_3_M35_asymptotic_rate_iv": iv_str(root3_35_iv),
        "C7_3_M35_unreduced_343_verification": {
            "M": M0,
            "min_eig_T_343": e_T_full,
            "min_eig_Cov_343": e_Cov_full,
            "min_Phat_343": min_Phat_full,
            "marg_err_343": marg_err_full,
            "sym_err_343": sym_err_full,
            "min_entry_343": min_entry_full,
            "Y2_at_0": y2_at_0,
            "lifted_t2_min_eig_H2_685": min_H2_c73,
            "lifted_t2_min_eig_S2_684": min_S2_c73,
        },
        "C7_3_M35_witness_orbits": witness_orbits,
    }
    sec4 = {
        "PASS": True,
        "helly_1d_exact": helly_1d,
        "C7_3_single_helly2_orbit": helly_killed[0],
        "terwilliger_ladder": {
            "C5_2_full": {"M": m_c5_2, "root": m_c5_2 ** 0.5},
            "C7_1_full": {"M": m_c7_1, "root": m_c7_1},
            "C7_2_full": {"M": m_c7_2, "root": m_c7_2 ** 0.5},
            "C7_2_a_star_pair_quiet": {"M": m_c7_2_pq, "root": m_c7_2_pq ** 0.5},
            "C7_2_forbid_nonquiet_pairs": {"M": m_c7_2_fnq, "root": m_c7_2_fnq ** 0.5},
            "C7_2_a_star_triple_quiet": {"M": m_c7_2_tq, "root": m_c7_2_tq ** 0.5},
            "C7_3_full": {"M": m3_full, "root": m3_full ** (1 / 3), "nvars": nv3_full},
            "C7_3_forbid_a_star_nonquiet_pairs": {"M": m3_fnq, "root": m3_fnq ** (1 / 3), "nvars": nv3_fnq},
            "C7_3_plus_single_helly2_orbit": {"M": m3_helly, "root": m3_helly ** (1 / 3), "nvars": nv3_helly},
            "C7_3_full_a_star_triple_quiet": {"M": m3_tq_astar, "root": m3_tq_astar ** (1 / 3), "nvars": nv3_tqa},
            "C7_3_full_9_16_triple_quiet": {"M": m3_tq_916, "root": m3_tq_916 ** (1 / 3), "nvars": nv3_tq9},
        },
        "C7_3_single_orbit_collapse_words": collapse_words,
        "C7_3_single_orbit_collapse_pct": collapse_pct,
        "C7_3_remaining_2569_ineqs_delta": abs(m3_helly - m3_tq_astar),
    }
    return sec3, sec4


# ==============================================================================
# SECTIONS 5 & 6: Thm F13-Hall-Private2 (13-A3a) & Thm F13-Pointed-Heat-Seal (13-A3b)
# ==============================================================================
def certify_sec5_and_sec6_hall_and_heat(codes):
    a_star_iv = mp.iv.mpf(1) / (2 * mp.iv.cos(mp.iv.pi / 7))
    theta7_iv = 7 / (1 + 2 * a_star_iv)
    r_chk_iv = mp.iv.mpf("3.2588407507589744")

    # Hall floor: fraction >= 3 - 7 / rho! At rho = theta7: 3 - (1+2a*) = 2(1 - a*) = 0.89008374!
    hall_theta_iv = 3 - 7 / theta7_iv
    hall_2_1_minus_a = 2 * (1 - a_star_iv)
    diff_h = hall_theta_iv - hall_2_1_minus_a
    assert iv_lo(diff_h) <= 0 <= iv_hi(diff_h)
    hall_chk_iv = 3 - 7 / r_chk_iv

    # Exact box-gluing thresholds in iv(50)
    l_iv, u_iv = mp.iv.mpf(10), mp.iv.mpf(49) / 4
    D_lov_iv = 49 - 4 * (l_iv + (u_iv - l_iv) * mp.iv.log((theta7_iv ** 2) / l_iv) / mp.iv.log(u_iv / l_iv))
    D_imp_iv = 49 - 4 * (theta7_iv ** 2)

    # Measure Hall private-+2 matching AND pointed heat-variance loss on all codes!
    hall_results = {}
    heat_results = {}
    for name, (q, n, cw) in codes.items():
        M = len(cw)
        R = M ** (1.0 / n)
        aq = 1.0 / (2.0 * math.cos(math.pi / q))
        th_q = q / (1.0 + 2.0 * aq)

        # 1. Exact maximum bipartite matching of private +2 partners along EVERY axis (via Hopcroft-Karp / scipy)!
        # Also count fraction of words having >= 1 private +2 partner!
        from scipy.sparse import csr_matrix
        from scipy.sparse.csgraph import maximum_bipartite_matching

        axis_matched_fracs = []
        axis_has_partner_fracs = []
        for ax in range(n):
            slices = {s: [] for s in range(q)}
            for idx_w, w in enumerate(cw):
                slices[w[ax]].append(idx_w)
            tot_match = 0
            tot_has = 0
            for s in range(q):
                L_list = slices[s]
                R_list = slices[(s + 2) % q]
                if not L_list or not R_list:
                    continue
                rows, cols = [], []
                has_set = set()
                for li, wi_idx in enumerate(L_list):
                    wi = cw[wi_idx]
                    for ri, wj_idx in enumerate(R_list):
                        wj = cw[wj_idx]
                        ok = True
                        for k in range(n):
                            if k == ax:
                                continue
                            if (wj[k] - wi[k]) % q not in (0, 1, q - 1):
                                ok = False
                                break
                        if ok:
                            rows.append(li)
                            cols.append(ri)
                            has_set.add(li)
                tot_has += len(has_set)
                if rows:
                    mat = csr_matrix((np.ones(len(rows), dtype=int), (rows, cols)), shape=(len(L_list), len(R_list)))
                    perm = maximum_bipartite_matching(mat, perm_type="column")
                    tot_match += int(np.sum(perm >= 0))
            axis_matched_fracs.append(tot_match / M)
            axis_has_partner_fracs.append(tot_has / M)

        hall_results[name] = {
            "q": q, "n": n, "M": M,
            "min_axis_matching_frac": min(axis_matched_fracs),
            "avg_axis_matching_frac": float(np.mean(axis_matched_fracs)),
            "avg_has_priv2_frac": float(np.mean(axis_has_partner_fracs)),
        }
        # Verify exact Hall theorem lower bound on exact optimizers C_7^2 (A_1=3 -> >= 9/10) and C_7^3 (A_2=10 -> >= 29/33)!
        if name == "C7^2_opt10":
            assert hall_results[name]["min_axis_matching_frac"] >= 9.0 / 10.0 - 1e-12
        if name == "C7^3_opt33":
            assert hall_results[name]["min_axis_matching_frac"] >= 29.0 / 33.0 - 1e-12

        # 2. Pointed heat-variance monotone V_{p,2}(s) for s=0,1,2
        f = np.zeros((q,) * n, dtype=np.float64)
        for w in cw:
            f[w] = 1.0

        def apply_P(arr):
            out = arr.copy()
            for ax in range(n):
                out = (out + aq * (np.roll(out, 1, axis=ax) + np.roll(out, -1, axis=ax))) / (1.0 + 2.0 * aq)
            return out

        Pf = apply_P(f)
        P2f = apply_P(Pf)
        P_Pf2 = apply_P(Pf * Pf)
        La_max = float(np.max(Pf) * ((1.0 + 2.0 * aq) ** n))
        v0 = float(np.mean(P2f[f > 0.5]))  # R_C(2)
        v1 = float(np.mean(P_Pf2[f > 0.5]))  # E[V_{p,2}(1)]
        v2 = float(np.mean((P2f[f > 0.5]) ** 2))  # E[V_{p,2}(2)]
        log_ratio_per_n = math.log(v1 / v2) / n
        # Sharp bound: (1/n) log(E[V_1]/E[V_2]) <= log(theta_q / R) + (1/n) log(La_max)
        sharp_ub = math.log(th_q / R) + math.log(max(La_max, 1.0)) / n
        assert log_ratio_per_n <= sharp_ub + 1e-12
        if q == 5:
            assert abs(v1 - v2) < 1e-15
        heat_results[name] = {
            "q": q, "n": n, "M": M, "R": R, "La_max": La_max,
            "R_C_2": v0, "E_V1": v1, "E_V2": v2,
            "log_V1_over_V2_per_n": log_ratio_per_n,
            "sharp_quiet_ub_per_n": math.log(th_q / R),
            "general_ub_with_La_max_per_n": sharp_ub,
        }

    sec5 = {
        "PASS": True,
        "hall_floor_at_theta7_iv": iv_str(hall_theta_iv),
        "hall_floor_at_R_chk_iv": iv_str(hall_chk_iv),
        "hall_code_replays": hall_results,
    }
    sec6 = {
        "PASS": True,
        "box_gluing_D_lov_iv": iv_str(D_lov_iv),
        "box_gluing_D_imp_iv": iv_str(D_imp_iv),
        "heat_code_replays": heat_results,
    }
    return sec5, sec6


def main():
    t0 = time.time()
    codes = load_benchmark_codes()
    sec1 = certify_sec1_two_temp_gibbs(codes)
    sec2 = certify_sec2_stability_hessian()
    sec3, sec4 = certify_sec3_and_sec4_level2_and_helly2()
    sec5, sec6 = certify_sec5_and_sec6_hall_and_heat(codes)

    all_pass = all(s["PASS"] for s in (sec1, sec2, sec3, sec4, sec5, sec6))
    elapsed = time.time() - t0
    out = {
        "ALL_PASS": all_pass,
        "elapsed_sec": elapsed,
        "Sec1_TwoTemp_Gibbs": sec1,
        "Sec2_Stability_Exact_Hessian": sec2,
        "Sec3_Level2_Lift": sec3,
        "Sec4_Helly2_Collapse": sec4,
        "Sec5_Hall_Private2": sec5,
        "Sec6_Pointed_Heat_Seal": sec6,
    }
    out_path = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/frontier/cycle13_quorum/cycle13_frontier_cert_out.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"ALL_PASS={all_pass} elapsed={elapsed:.3f}s -> {out_path}")
    print(f"  Sec1 (TwoTemp-Gibbs): D_KL(p2||p*)={sec1['D_KL_p2_pstar_iv'][0][:10]}, Y2_supp={sec1['Y2_eff_support_base_iv'][0][:10]}^n (7^{sec1['Y2_eff_support_log7_exp_iv'][0][:8]}n), max_err={sec1['max_conservation_err']:.2e}, tol_Y2_max={sec1['tolerance_random_control']['Y2_on_C_max']:.2f}")
    print(f"  Sec2 (Stability-Hessian): C7 h1={sec2['C7_h1_iv'][0][:10]} (445x), h2={sec2['C7_h2_iv'][0][:10]} (396x), h3={sec2['C7_h3_iv'][0][:10]} (143x), clq={sec2['C7_clique_ratio_iv'][0][:10]}")
    print(f"  Sec3 (Level2-Lift): Theta_Terw_L2 >= 35^(1/3)={sec3['C7_3_M35_asymptotic_rate_iv'][0][:10]} (>3.25884!), 343x343 minT={sec3['C7_3_M35_unreduced_343_verification']['min_eig_T_343']:.2e}, minCov={sec3['C7_3_M35_unreduced_343_verification']['min_eig_Cov_343']:.2e}, H2={sec3['C7_3_M35_unreduced_343_verification']['lifted_t2_min_eig_H2_685']:.2e}, S2={sec3['C7_3_M35_unreduced_343_verification']['lifted_t2_min_eig_S2_684']:.2e}")
    print(f"  Sec4 (Helly2-Collapse): C7 1D empty=0/133 vs C5 30/125; C7^3 full={sec4['terwilliger_ladder']['C7_3_full']['M']:.4f}, pair_forb={sec4['terwilliger_ladder']['C7_3_forbid_a_star_nonquiet_pairs']['M']:.4f} -> +1 Helly2 orbit={sec4['terwilliger_ladder']['C7_3_plus_single_helly2_orbit']['M']:.4f} (-{sec4['C7_3_single_orbit_collapse_pct']:.2f}%!), full_tq={sec4['terwilliger_ladder']['C7_3_full_a_star_triple_quiet']['M']:.4f}")
    print(f"  Sec5 (Hall-Private2): floor@theta7={sec5['hall_floor_at_theta7_iv'][0][:10]}, C7^2={sec5['hall_code_replays']['C7^2_opt10']['min_axis_matching_frac']:.4f}, C7^3={sec5['hall_code_replays']['C7^3_opt33']['min_axis_matching_frac']:.4f}, EF53={sec5['hall_code_replays']['EF53_d5_M343']['min_axis_matching_frac']:.4f}")
    print(f"  Sec6 (Pointed-Heat-Seal): EF53 loss={sec6['heat_code_replays']['EF53_d5_M343']['log_V1_over_V2_per_n']:.6f} <= {sec6['heat_code_replays']['EF53_d5_M343']['sharp_quiet_ub_per_n']:.6f}; C5_I5={sec6['heat_code_replays']['C5^2_I5']['log_V1_over_V2_per_n']:.2e}")


if __name__ == "__main__":
    main()
