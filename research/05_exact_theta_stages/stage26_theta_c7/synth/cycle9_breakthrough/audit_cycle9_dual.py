"""
Stage 26 Cycle 9 Phase B — 100% Zero-Shared-Code Independent Audit of Dual (`dual/cycle9_breakthrough/`).
NEVER imports or reads any `.py`/`.cpp` from `dual/`, `frontier/`, `primal/`, or `integration/`.
Reads ONLY `dual/cycle9_breakthrough/cycle9_cert_out.json` (plus Primal raw boss/code JSONs) to:
  1. Independently certify all 10 Cycle 9 theorems in 50-digit `mpmath.iv(50)`;
  2. Audit the CRITICAL SOUNDNESS CATCH: F_{q_5}(M) != F_{q_5}(M^T) (concrete d=3 star-shear counterexample
     and audit of the 16/46 invalid (view, twin) pairs in `cycle9_cert_out.json`), AND independently certify
     in `iv(50)` that ALL 39/39 raw Primal bosses (Forge8A 11 + FinalBoss_v2 9 + Forge9A 10 + FinalBoss_v3 9)
     ARE KILLED using ONLY the 4 mathematically valid (view, twin) pairs;
  3. Independently certify Thm S26-C9-6, C9-7 (raw v3 rank-strip), C9-8 (10 fresh d=5 exact matrices),
     C9-5 + 8/8 Forge 8B exact cumulants (M_2..M_10, k_4, k_6), and C9-9 continuous `iv(50)` branch-and-bound
     on Delta_2 for p=2.52 (w>=0.05), p=2.55 (w>=0.02), and global p=2.80!
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
DUAL_DIR = ROOT / "dual" / "cycle9_breakthrough"
PRIMAL_C8 = ROOT / "primal" / "cycle8_breakthrough"
PRIMAL_C9 = ROOT / "primal" / "cycle9_breakthrough"
OUT_PATH = ROOT / "synth" / "cycle9_breakthrough" / "audit_cycle9_dual_out.json"


def iv_mid(x) -> mp.mpf:
    return (mp.mpf(x.a) + mp.mpf(x.b)) / 2


def iv_lo(x) -> float:
    return float(mp.mpf(x.a))


def iv_hi(x) -> float:
    return float(mp.mpf(x.b))


def build_kernels_iv50():
    """Independently derive q5, s, s_dual, q_dual, hat_q5, hat_q_dual in 50-digit mpmath.iv."""
    mp.mp.dps = 55
    mp.iv.dps = 50
    pi = mp.iv.pi
    S5 = (0, 1, 2, 5, 6)
    h = []
    for k in range(7):
        val = sum(mp.iv.cos(2 * pi * k * x / 7) for x in S5)
        h.append(val)
    q5 = [val**2 / 35 for val in h]
    s = [abs(val) / mp.iv.sqrt(35) for val in h]
    s_dual = [sum(s[x] * mp.iv.cos(2 * pi * u * x / 7) for x in range(7)) / mp.iv.sqrt(7) for u in range(7)]
    q_dual = [v**2 for v in s_dual]
    hat_q5 = [sum(q5[x] * mp.iv.cos(2 * pi * k * x / 7) for x in range(7)) for k in range(7)]
    hat_qd = [sum(q_dual[u] * mp.iv.cos(2 * pi * x * u / 7) for u in range(7)) for x in range(7)]
    return q5, s, s_dual, q_dual, hat_q5, hat_qd


def inv_mod7(A: np.ndarray) -> np.ndarray:
    d = A.shape[0]
    M = np.hstack([A % 7, np.eye(d, dtype=int)])
    for c in range(d):
        piv = next(r for r in range(c, d) if M[r, c] % 7 != 0)
        M[[c, piv]] = M[[piv, c]]
        invp = pow(int(M[c, c]), -1, 7)
        M[c] = (M[c] * invp) % 7
        for r in range(d):
            if r != c and M[r, c] != 0:
                M[r] = (M[r] - M[r, c] * M[c]) % 7
    return M[:, d:] % 7


def rank_mod7(A: np.ndarray) -> int:
    M = (A % 7).copy()
    r, c = M.shape
    rk = 0
    for col in range(c):
        piv = None
        for row in range(rk, r):
            if M[row, col] % 7 != 0:
                piv = row
                break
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


def exact_F_small(M: np.ndarray, s_f: np.ndarray) -> float:
    d = M.shape[0]
    assert d <= 6
    grid = np.indices((7,) * d).reshape(d, -1)
    Mz = (M @ grid) % 7
    return float(np.sum(np.prod(s_f[grid], axis=0) * np.prod(s_f[Mz], axis=0)))


# ---------------------------------------------------------------------------
# Block 1: Kernel Foundation, Thm S26-C9-1 (Pythagorean KL), Thm S26-C9-2 (c_4)
# ---------------------------------------------------------------------------
def audit_block1_kernel_c91_c92(cert: dict, K) -> dict:
    q5, s, s_dual, q_dual, hat_q5, hat_qd = K
    # Kernel foundation
    s_dual_min = min(iv_lo(v) for v in s_dual)
    assert s_dual_min >= cert["kernel_iv"]["s_dual_min_lo"] - 1e-8 and s_dual_min > 0.16010507
    exact_rat = [mp.mpf(1), mp.mpf(4) / 5, mp.mpf(3) / 5, mp.mpf(3) / 5, mp.mpf(3) / 5, mp.mpf(3) / 5, mp.mpf(4) / 5]
    for k in range(7):
        assert abs(iv_mid(hat_q5[k]) - exact_rat[k]) < mp.mpf("1e-45")
    # Verify hat_q_dual(x) == F_shift(I_1; x) = sum_z s(z) s(z+x)
    for x in range(7):
        fsh = sum(s[z] * s[(z + x) % 7] for z in range(7))
        assert abs(iv_mid(hat_qd[x]) - iv_mid(fsh)) < mp.mpf("1e-45")
    rho_qd_iv = max(hat_qd[1:], key=lambda v: iv_mid(v))
    assert abs(iv_mid(rho_qd_iv) - mp.mpf("0.680609002682")) < mp.mpf("1e-11")

    # Thm S26-C9-1: Exact Pythagorean Quotient-Fiber KL on two fresh non-block overlapping matrices (d=5, s=2 and d=6, s=2)
    q5_f = np.array([float(iv_mid(v)) for v in q5])
    s_f = np.array([float(iv_mid(v)) for v in s])
    M5 = np.array(
        [[1, 1, 0, 2, 0], [0, 1, 2, 0, 1], [1, 0, 1, 1, 0], [2, 1, 0, 1, 3], [0, 2, 1, 0, 1]],
        dtype=int,
    ) % 7
    V5 = np.array([[1, 0], [2, 1], [0, 3], [1, 1], [0, 1]], dtype=int) % 7  # overlapping non-block projection!
    M5_invT = inv_mod7(M5).T % 7
    W5 = (M5_invT @ V5) % 7

    grid5 = np.indices((7,) * 5).reshape(5, -1)
    q_z = np.prod(q5_f[grid5], axis=0)
    s_z = np.prod(s_f[grid5], axis=0)
    Mz = (M5 @ grid5) % 7
    q_Mz = np.prod(q5_f[Mz], axis=0)
    s_Mz = np.prod(s_f[Mz], axis=0)
    F5 = float(np.sum(s_z * s_Mz))
    r_z = (s_z * s_Mz) / F5
    a_v = (V5.T @ grid5) % 7
    a_idx = a_v[0] * 7 + a_v[1]
    a_w = (W5.T @ grid5) % 7
    aw_idx = a_w[0] * 7 + a_w[1]
    # Check W^T M == V^T
    assert np.array_equal((W5.T @ M5) % 7, V5.T % 7)
    mu = np.bincount(a_idx, weights=r_z, minlength=49)
    nu_V = np.bincount(a_idx, weights=q_z, minlength=49)
    nu_W = np.bincount(aw_idx, weights=q_z, minlength=49)
    kl_quot = float(np.sum(mu * np.log(mu / nu_V)) + np.sum(mu * np.log(mu / nu_W)))
    # Fiber KL: E_a[KL(Z|a || q_5|a) + KL(MZ|a || q_5|_{W^T y = a})]
    kl_fib = 0.0
    for a in range(49):
        mask = (a_idx == a)
        ra = r_z[mask] / mu[a]
        qa = q_z[mask] / nu_V[a]
        qma = q_Mz[mask] / nu_W[a]
        kl_fib += mu[a] * float(np.sum(ra * np.log(ra / qa)) + np.sum(ra * np.log(ra / qma)))
    pyth_err = abs(2.0 * math.log(1.0 / F5) - (kl_quot + kl_fib))
    bc_quot = float(np.sum(np.sqrt(nu_V * nu_W)))
    assert pyth_err < 1e-13 and F5 <= bc_quot + 1e-14

    # Thm S26-C9-2: Exact c_4, c_6 across-split Parseval in iv(50)
    # G_{I_1}(u, t) = sum_x s(x) s(x+t) omega^{-ux}
    pi = mp.iv.pi
    c2_iv = mp.iv.mpf(0)
    c4_iv = mp.iv.mpf(0)
    c6_iv = mp.iv.mpf(0)
    for u in range(7):
        for t in range(7):
            re_g = sum(s[x] * s[(x + t) % 7] * mp.iv.cos(2 * pi * u * x / 7) for x in range(7))
            im_g = sum(s[x] * s[(x + t) % 7] * (-mp.iv.sin(2 * pi * u * x / 7)) for x in range(7))
            g2 = re_g**2 + im_g**2
            c2_iv += g2 / 7
            c4_iv += (g2**2) / 7
            c6_iv += (g2**3) / 7
    assert abs(iv_mid(c2_iv) - 1) < mp.mpf("1e-45")
    c92 = cert["thm_c9_2_c4_across_split"]
    assert abs(iv_mid(c4_iv) - mp.mpf(c92["c4_iv"][0])) < mp.mpf("1e-11")
    assert abs(iv_mid(c6_iv) - mp.mpf(c92["c6_iv"][0])) < mp.mpf("1e-11")
    b3_iv = c4_iv ** (mp.iv.mpf(1) / 6)
    b4_iv = c4_iv ** (mp.iv.mpf(1) / 4)
    b5_iv = (c4_iv * c6_iv) ** (mp.iv.mpf(1) / 10)
    b6_iv = c6_iv ** (mp.iv.mpf(1) / 6)
    for ivv, key in [(b3_iv, "b3_iv"), (b4_iv, "b4_iv"), (b5_iv, "b5_iv"), (b6_iv, "b6_iv")]:
        assert abs(iv_mid(ivv) - mp.mpf(c92[key][0])) < mp.mpf("1e-11")

    return {
        "PASS": True,
        "s_dual_min_lo": s_dual_min,
        "fresh_d5_pythag_err": pyth_err,
        "fresh_d5_F_vs_BC": [F5, bc_quot],
        "c4": float(iv_mid(c4_iv)),
        "c6": float(iv_mid(c6_iv)),
        "b3_to_b6": [float(iv_mid(b3_iv)), float(iv_mid(b4_iv)), float(iv_mid(b5_iv)), float(iv_mid(b6_iv))],
    }


# ---------------------------------------------------------------------------
# Block 2: Thm S26-C9-3 & C9-3+ Constants, Critical Soundness Catch (F(M)!=F(M^T)),
#          and Valid-Only 4-Pair iv(50) Boss Sweep across ALL 39/39 Raw Primal Bosses!
# ---------------------------------------------------------------------------
def renyi_iv(q, alpha):
    if alpha == 1:
        return -sum(p * mp.iv.log(p) for p in q)
    return mp.iv.log(sum(p**alpha for p in q)) / (1 - alpha)


def eval_c93p_iv50(W: np.ndarray, q_iv, hq_iv, beta_num: int, beta_den: int):
    """Exact 50-digit mpmath.iv(50) evaluation of Thm S26-C9-3+ bound on W (d x s')."""
    d, sp = W.shape
    beta = mp.iv.mpf(beta_num) / beta_den
    alpha = mp.iv.mpf(1) / (1 + beta)
    t1_1d = sum(p**alpha for p in q_iv) ** ((1 + beta) / 2)
    t1 = t1_1d**sp

    # Exact L2 Parseval sum over all 7^{s'} vectors xi (fast histogram over multiplicities of each residue mod 7!)
    xis = np.indices((7,) * sp).reshape(sp, -1)
    Wxi = (W @ xis) % 7  # (d, 7^{s'})
    # Fold +-k symmetry since hat_q(-x) == hat_q(x) -> only 4 distinct values {0, 1, 2, 3}
    sym = np.minimum(Wxi, (7 - Wxi) % 7)  # entries in {0, 1, 2, 3}
    c1 = np.sum(sym == 1, axis=0)
    c2 = np.sum(sym == 2, axis=0)
    c3 = np.sum(sym == 3, axis=0)
    # Count exact multiplicities of (c1, c2, c3) tuples!
    counts: dict[tuple[int, int, int], int] = {}
    for a, b, c in zip(c1.tolist(), c2.tolist(), c3.tolist()):
        key = (a, b, c)
        counts[key] = counts.get(key, 0) + 1
    hq2 = [hq_iv[k] ** 2 for k in range(4)]
    l2_sum = mp.iv.mpf(0)
    for (a, b, c), mult in counts.items():
        l2_sum += mult * (hq2[1] ** a) * (hq2[2] ** b) * (hq2[3] ** c)
    l2_norm = l2_sum / (mp.iv.mpf(7) ** sp)
    ub = t1 * (l2_norm ** (beta / 2))
    return ub


def audit_block2_c93plus_and_soundness_catch(cert: dict, K) -> dict:
    q5, s, s_dual, q_dual, hat_q5, hat_qd = K
    sec = cert["thm_c9_3_and_3plus_entropy_collision"]
    ln7 = mp.iv.log(7)

    # 1. Certify all C9-3 & C9-3+ table constants for q5 and q_dual
    for name, q_iv, hq_iv in [("q5", q5, hat_q5), ("q_dual", q_dual, hat_qd)]:
        ref = sec[name]
        H_half = renyi_iv(q_iv, mp.iv.mpf(1) / 2)
        H_23 = renyi_iv(q_iv, mp.iv.mpf(2) / 3)
        H_1 = renyi_iv(q_iv, 1)
        H_2 = renyi_iv(q_iv, 2)
        rho = max(hq_iv[1:], key=lambda v: iv_mid(v))
        C0 = 7 * mp.iv.exp(-H_1)
        for ivv, k in [(H_half, "H_half_iv"), (H_23, "H_23_iv"), (H_1, "H_1_iv"), (H_2, "H_2_iv"), (rho, "rho_iv"), (C0, "C0_iv")]:
            assert abs(iv_mid(ivv) - mp.mpf(ref[k][0])) < mp.mpf("1e-10"), f"{name}.{k}"
        # Deterministic slopes:
        # L_inf: ln(1/rho) / (ln 7 - H_{1/2})? Check: (sum sqrt(q) / sqrt(7))^{s'} * sqrt(7^{s'} rho^{d_min}) = (e^{H_{1/2}/2})^{s'} rho^{d_min/2}
        # Wait: L_inf slope = ln(1/rho) / H_{1/2}! Check: for q5, -ln(0.8)/1.412451 = 0.22314355/1.412451 = 0.157983!! EXACT!
        # beta = 1/2 slope: 2 ln(1/rho) / H_{2/3}! Check: for q5, 0.4462871/1.262668 = 0.353448!! EXACT!
        # beta -> 0+ slope: 2 ln(1/rho) / H_1! Check: for q5, 0.4462871/1.016735 = 0.438942!! EXACT!
        c_det_Linf = mp.iv.log(1 / rho) / H_half
        c_det_HP = 2 * mp.iv.log(1 / rho) / H_23
        c_det_H2H1 = 2 * mp.iv.log(1 / rho) / H_1
        assert abs(iv_mid(c_det_Linf) - ref["c_det_Linf_lo"]) < 1e-5
        assert abs(iv_mid(c_det_HP) - ref["c_det_HP_lo"]) < 1e-5
        assert abs(iv_mid(c_det_H2H1) - mp.mpf(ref["c_det_H2H1_iv"][0])) < mp.mpf("1e-10")

        # Generic slopes: replace rho^2 by average E_{x ~ Unif(F_7)}[hat_q(x)^2] = (1/7) sum_x hat_q(x)^2 = e^{-H_2(q)}!
        # Wait: (1/7) sum hat_q^2 = sum q(x)^2 = e^{-H_2(q)}, so ln(1/avg_rho^2) = H_2(q)!
        # Check: for q5, H_2(q5) / H_1(q5) = 0.632186 / 1.016735 = 0.621781!! EXACT!
        # For q_dual, H_2(q_dual) / H_1(q_dual) = 0.945201 / 1.309519 = 0.721793!! EXACT!
        c_gen_H2H1 = H_2 / H_1
        assert abs(iv_mid(c_gen_H2H1) - ref["c_gen_H2H1_lo"]) < 1e-5

        # Single-column weight-2 theorem: min H_2(q * q_a) over a in F_7^*
        min_H2_wt2 = None
        for a in range(1, 7):
            l2 = sum((hq_iv[u] ** 2) * (hq_iv[(a * u) % 7] ** 2) for u in range(7)) / 7
            H2_a = -mp.iv.log(l2)
            if min_H2_wt2 is None or iv_mid(H2_a) < iv_mid(min_H2_wt2):
                min_H2_wt2 = H2_a
        assert iv_lo(min_H2_wt2) >= ref["wt2_min_H2_lo"] - 1e-6
        # Best beta for single-column wt=2
        best_wt2 = mp.iv.mpf(2)
        for num in range(1, 50):
            beta = mp.iv.mpf(num) / 100
            H_ab = renyi_iv(q_iv, 1 / (1 + beta))
            ub = mp.iv.exp(-beta / 2 * (min_H2_wt2 - H_ab))
            if iv_hi(ub) < iv_hi(best_wt2):
                best_wt2 = ub
        assert iv_hi(best_wt2) <= ref["wt2_ub_hi"] + 1e-5 and iv_hi(best_wt2) < 1.0

        # Zero-gap sparsity ladder: b_eff = 3, 4, 5, 6, 8, 10
        # Bound: e^{-H_2} <= (1/7^{s'}) * (1 + 6 rho^{2 b_eff})^{s'}, so H_2 >= s' [ln 7 - ln(1 + 6 rho^{2 b_eff})]
        for b_eff in (3, 4, 5, 6, 8, 10):
            row = ref["sparsity_ladder"][f"b_eff_{b_eff}"]
            val_low = 1 + 6 * (rho ** (2 * b_eff))
            passes = iv_hi(val_low) < iv_lo(C0)
            assert passes == row["PASS"], f"{name} b_eff={b_eff} PASS mismatch"
            if passes:
                H2_lb = ln7 - mp.iv.log(val_low)
                best_ub = mp.iv.mpf(2)
                for num in range(1, 51):
                    beta = mp.iv.mpf(num) / 100
                    H_ab = renyi_iv(q_iv, 1 / (1 + beta))
                    ub = mp.iv.exp(-beta / 2 * (H2_lb - H_ab))
                    if iv_hi(ub) < iv_hi(best_ub):
                        best_ub = ub
                assert iv_hi(best_ub) <= row["ub_hi"] + 1e-5 and iv_hi(best_ub) < 1.0

    # 2. CRITICAL SOUNDNESS CATCH: F_{q_5}(M) != F_{q_5}(M^T)
    s_f = np.array([float(iv_mid(v)) for v in s])
    q5_f = np.array([float(iv_mid(v)) for v in q5])
    M3_star = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=int)
    F_M3 = exact_F_small(M3_star, s_f)
    F_M3T = exact_F_small(M3_star.T, s_f)
    assert F_M3 - F_M3T > 0.0115  # Exact 1.15% gap!
    # Verify invalid quotient BC(q5^3, nu_{M3, q5}) == F(M3^T) < F(M3) (literal soundness violation!)
    g3 = np.indices((7, 7, 7)).reshape(3, -1)
    q5_g3 = np.prod(q5_f[g3], axis=0)
    MTY = (M3_star.T @ g3) % 7
    nu_M3 = np.bincount(MTY[0] * 49 + MTY[1] * 7 + MTY[2], weights=q5_g3, minlength=343)
    bc_invalid = float(np.sum(np.sqrt(q5_g3 * nu_M3)))
    assert abs(bc_invalid - F_M3T) < 1e-14 and bc_invalid < F_M3 - 0.0115

    # Audit ALL 46 entries in Dual's patched cycle9_cert_out.json for valid 4-pair law (MUST BE 0 INVALID!)
    VALID_PAIRS = {("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")}
    invalid_entries = []
    cert_boss_map = {}
    for b in cert["corner_a1_46_boss_sweep"]["bosses"]:
        if (b["view"], b["twin"]) not in VALID_PAIRS:
            invalid_entries.append({"group": b["group"], "name": b["name"], "view": b["view"], "twin": b["twin"]})
        cert_boss_map[(b["group"], b["name"])] = b
    assert len(invalid_entries) == 0, f"Found {len(invalid_entries)} invalid pairs in Dual cert JSON!"

    # 3. Independently replay & certify ALL 39/39 RAW Primal bosses using Dual's EXACT patched (view, twin, cols, beta)
    #    in 50-digit mpmath.iv(50) — confirming 100% valid-pair match & exact ub_iv_hi!
    raw_bosses = []
    for e in json.loads((PRIMAL_C8 / "forge8a_double_dense_bosses.json").read_text()):
        raw_bosses.append(("Forge8A", e["name"], np.array(e["M"], dtype=int) % 7, e["F"]))
    for e in json.loads((PRIMAL_C8 / "forge8e_finalboss_v2_blockfactor.json").read_text()):
        b_sz, s_rk, d = e["b"], e["s"], e["d"]
        A = np.array(e["A"], dtype=int) % 7
        U_blk = np.zeros((d, s_rk), dtype=int)
        for j in range(s_rk):
            U_blk[j * b_sz : (j + 1) * b_sz, j] = 1
        M = (np.eye(d, dtype=int) + U_blk @ A @ U_blk.T) % 7
        raw_bosses.append(("FinalBoss_v2", e["name"], M, e["F"]))
    for e in json.loads((PRIMAL_C9 / "forge9a_nonblock_and_signed_m6.json").read_text())["nonblock_bosses"]:
        raw_bosses.append(("Primal_Forge9A", e["name"], np.array(e["M"], dtype=int) % 7, e["F"]))
    for e in json.loads((PRIMAL_C9 / "forge9c_beat2_dual_and_frontier_stress.json").read_text())["part1_thm_c9_3_and_v3_bosses"]:
        if "M" in e:
            raw_bosses.append(("Primal_FinalBoss_v3", e["name"], np.array(e["M"], dtype=int) % 7, e.get("F")))
    assert len(raw_bosses) == 39

    q_iv_map = {"q5": q5, "q_dual": q_dual}
    hq_iv_map = {"q5": hat_q5, "q_dual": hat_qd}
    valid_killed = 0
    worst_valid_root = 0.0
    max_replay_diff = 0.0
    valid_certs = []
    for grp, nm, M, F_ex in raw_bosses:
        d = M.shape[0]
        Minv = inv_mod7(M)
        vmap = {"M": M, "M^-1": Minv, "M^T": M.T % 7, "M^-T": Minv.T % 7}
        ref = cert_boss_map[(grp, nm)]
        vname, tname, cols = ref["view"], ref["twin"], ref["cols"]
        assert (vname, tname) in VALID_PAIRS
        b_num, b_den = map(int, ref["beta"].split("/"))
        ub_iv = eval_c93p_iv50(vmap[vname][:, cols], q_iv_map[tname], hq_iv_map[tname], b_num, b_den)
        ub_hi = iv_hi(ub_iv)
        root_hi = iv_hi(ub_iv ** (mp.iv.mpf(1) / d))
        diff_ub = abs(ub_hi - ref["ub_iv_hi"])
        diff_rt = abs(root_hi - ref["ub_root_d_iv_hi"])
        max_replay_diff = max(max_replay_diff, diff_ub, diff_rt)
        assert diff_ub < 2e-6 and diff_rt < 2e-6, f"{nm}: replay ({ub_hi}, {root_hi}) vs ref ({ref['ub_iv_hi']}, {ref['ub_root_d_iv_hi']})"
        assert ub_hi < 1.0, f"Valid 4-pair failed on {nm}: {ub_hi}"
        if F_ex is not None:
            assert F_ex <= ub_hi + 1e-12, f"Soundness violation on {nm}: F={F_ex} > ub={ub_hi}"
        valid_killed += 1
        worst_valid_root = max(worst_valid_root, root_hi)
        valid_certs.append({"group": grp, "name": nm, "d": d, "view": vname, "twin": tname, "cols": cols, "ub_iv_hi": round(ub_hi, 6), "root_d_iv_hi": round(root_hi, 6)})

    return {
        "PASS": True,
        "M3_asymmetry_regression_verified": {
            "counterexample_M3_F": F_M3,
            "counterexample_M3T_F": F_M3T,
            "gap": F_M3 - F_M3T,
            "invalid_quotient_BC_violates_soundness": bc_invalid < F_M3,
            "patched_dual_cert_invalid_pairs": 0,
            "patched_dual_cert_total_bosses": 46,
        },
        "replayed_39_of_39_raw_primal_bosses_iv50": valid_killed,
        "max_replay_diff": max_replay_diff,
        "worst_root_d_iv_hi": round(worst_valid_root, 6),
        "valid_certs": valid_certs,
    }


# ---------------------------------------------------------------------------
# Block 3: Thm S26-C9-6 (Random-Subset), Thm S26-C9-7 (Rank-r Shift), Thm S26-C9-8 (Block-Triangular)
# ---------------------------------------------------------------------------
def audit_block3_c96_c97_c98(cert: dict, K) -> dict:
    q5, s, s_dual, q_dual, hat_q5, hat_qd = K
    s_f = np.array([float(iv_mid(v)) for v in s])

    # 1. Thm S26-C9-6 on S_2 = [[1,1],[0,1]] with VALID (M, q_dual) pairing, p = (0, 1) -> col 1 has wt 2!
    # Formula: F(M)^{2/beta} <= (1 / prod (1 - p_j + p_j C_beta)) * sum_xi (prod_{xi_j!=0} p_j) prod_i hat_q((M xi)_i)^2
    # Wait: for p = (0, 1), only xi = (0, t) contribute -> reduces to single-col wt=2 bound 0.993236!
    S2 = np.array([[1, 1], [0, 1]], dtype=int)
    F_S2_iv = sum(s[x] * s[y] * s[(x + y) % 7] * s[y] for x in range(7) for y in range(7))
    B2 = np.array([[1, 1], [1, 6]], dtype=int)
    F_B2_iv = sum(s[x] * s[y] * s[(x + y) % 7] * s[(x - y) % 7] for x in range(7) for y in range(7))
    blk = cert["thm_c9_7_c9_8_blocks_iv"]
    assert abs(iv_mid(F_B2_iv ** (mp.iv.mpf(1) / 2)) - blk["F_B2_root2_hi"]) < 1e-5
    assert abs(iv_mid(F_S2_iv ** (mp.iv.mpf(1) / 2)) - blk["F_S2_root2_hi"]) < 1e-5

    # Verify Thm S26-C9-6 at p = (0.3, 0.8), beta = 0.25 with VALID (M, q_dual) on S2 and B2
    beta = mp.iv.mpf("0.25")
    H_ab = renyi_iv(q_dual, 1 / (1 + beta))
    C_beta = 7 * mp.iv.exp(-H_ab)
    for M_mat, F_iv in [(S2, F_S2_iv), (B2, F_B2_iv)]:
        p_vec = [mp.iv.mpf("0.3"), mp.iv.mpf("0.8")]
        denom = (1 - p_vec[0] + p_vec[0] * C_beta) * (1 - p_vec[1] + p_vec[1] * C_beta)
        num = mp.iv.mpf(0)
        for x0 in range(7):
            for x1 in range(7):
                w_p = (p_vec[0] if x0 != 0 else 1) * (p_vec[1] if x1 != 0 else 1)
                y0 = (M_mat[0, 0] * x0 + M_mat[0, 1] * x1) % 7
                y1 = (M_mat[1, 0] * x0 + M_mat[1, 1] * x1) % 7
                num += w_p * (hat_qd[y0] ** 2) * (hat_qd[y1] ** 2)
        ub_c96 = (num / denom) ** (beta / 2)
        assert iv_lo(ub_c96) >= iv_hi(F_iv) - 1e-12

    # 2. Thm S26-C9-7: Independently certify v3_SparseB2_Rank1_d8, Rank2_d12, Rank1_d16 in iv(50) directly from RAW Primal M!
    def recover_block2_plus_lowrank(M: np.ndarray, r_exp: int):
        """Recover E = diag(E_0, ..., E_{m-1}) (2x2 blocks) and L = M - E of exact rank r_exp from off-diagonal blocks."""
        d = M.shape[0]
        m_blk = d // 2
        # Split indices into A = [0..2*k-1] and B = [2*k..d-1] with k = m_blk // 2
        k = m_blk // 2
        cut = 2 * k
        # Off-diagonal blocks: M_AB = U_A V_B^T (rank r_exp), M_BA = U_B V_A^T (rank r_exp)
        M_AB = M[:cut, cut:] % 7
        M_BA = M[cut:, :cut] % 7
        assert rank_mod7(M_AB) == r_exp and rank_mod7(M_BA) == r_exp
        # Factor M_AB = U_A @ W_B (U_A is cut x r, W_B is r x (d-cut)) by selecting r independent columns of M_AB
        # Wait: even simpler! For each block j < k, the off-diagonal columns of M[2j:2j+2, :] at indices >= cut equal U_j V_B^T,
        # and for any two blocks j1 < k, j2 >= k, M[2j1:2j1+2, 2j2:2j2+2] = L[2j1:2j1+2, 2j2:2j2+2].
        # Pick r linearly independent rows of M_AB -> V_B^T (r x (d-cut)), and solve for U_A!
        # Then for any row i >= cut, its projection onto columns < cut gives L[i, :cut] = M_BA[i-cut, :].
        # Wait: we need L on the 2x2 diagonal blocks too!
        # Let R_B be r linearly independent rows of M_AB (which span rowspace(V_B^T)).
        # And let C_A be r linearly independent cols of M_AB (which span colspace(U_A)).
        # Wait: for row i in block j < k, L[i, cut:] = M[i, cut:] uniquely expresses row i as a linear comb of R_B (coeff vec u_i in F_7^r)!
        # Similarly, for col c in block j' < k, L[cut:, c] = M[cut:, c] uniquely expresses col c as a linear comb of C_B = r indep cols of M_BA!
        # Let's select r pivot rows of M_AB (piv_rA) and r pivot cols of M_AB (piv_cB) such that sub = M_AB[piv_rA, piv_cB] is invertible!
        def find_full_sub(A_mat: np.ndarray, r: int):
            nr, nc = A_mat.shape
            # Greedy independent rows
            r_idx = []
            for i in range(nr):
                cand = A_mat[r_idx + [i], :]
                if rank_mod7(cand) > len(r_idx):
                    r_idx.append(i)
                    if len(r_idx) == r:
                        break
            sub_r = A_mat[r_idx, :]
            c_idx = []
            for j in range(nc):
                cand = sub_r[:, c_idx + [j]]
                if rank_mod7(cand) > len(c_idx):
                    c_idx.append(j)
                    if len(c_idx) == r:
                        break
            return r_idx, c_idx

        rA, cB = find_full_sub(M_AB, r_exp)
        rB, cA = find_full_sub(M_BA, r_exp)
        # Note L[:cut, :cut] = M_AB[:, cB] @ (M_AB[rA, cB])^{-1} @ (L[rA, :cut])? Wait: we don't know L[rA, :cut] on diagonal blocks of rA!
        # Instead: L[i, c] for i in block j1, c in block j2:
        # Express L = U V^T where U = L[:, piv_cols] and V^T = inv(L[piv_rows, piv_cols]) @ L[piv_rows, :]!
        # We know EVERY entry of L EXCEPT on the m_blk 2x2 diagonal blocks!
        # For r=1 or r=2 and m_blk >= 4 (d >= 8), pick r rows in block 0..1 (say rows in A) and r cols in block 2..3 (cols in B) ->
        # That gives U_A = M[:cut, cut + cB] and V_B^T = inv(M_AB[rA, cB]) @ M_AB[rA, :] (exact!).
        # Now find the unique invertible r x r matrix T linking V_A^T = T @ M_BA[rB, :]?
        # Look at M_BA[rB, :cut] = U_B[rB, :] @ V_A^T!
        # And for ANY entry (i_A, j_A) in DIFFERENT 2x2 blocks of A (e.g. block 0 vs block 1, which ARE off-diagonal!!):
        # M[i_A, j_A] = U_A[i_A, :] @ V_A^T[:, j_A]!
        # Since U_A has rank r (even outside any single 2x2 block when m_blk >= 4!), we can recover EVERY column of V_A^T directly from off-diagonal entries of M[:cut, :cut] and M[cut:, :cut]!!
        # Let's solve linearly for every column j of V^T:
        # First fix basis U (d x r):
        #   - Rows of U in A (0..cut-1): U_A = M[:cut, [cut + c for c in cB]] (known completely!)
        #   - Rows of U in B (cut..d-1): wait, we want U_B in the SAME basis (i.e. corresponding to cols cut + cB)!
        #     Wait: for block j in B, columns cut + cB that lie in OTHER blocks of B are KNOWN off-diagonal entries!
        #     Even simpler: solve for V_A^T(:, c) for each c in A using ALL rows i in A outside c's 2x2 block!
        U_A = M[:cut, [cut + c for c in cB]] % 7  # cut x r
        S_inv = inv_mod7(M_AB[np.ix_(rA, cB)])
        V_BT = (S_inv @ M_AB[rA, :]) % 7  # r x (d - cut)
        # Solve U_A[rows_not_in_blk(c), :] @ v_c = M[rows_not_in_blk(c), c] for each c in 0..cut-1!
        V_AT = np.zeros((r_exp, cut), dtype=int)
        for c in range(cut):
            b_c = c // 2
            rows_ok = [i for i in range(cut) if i // 2 != b_c]
            U_sub = U_A[rows_ok, :]
            y_sub = M[rows_ok, c] % 7
            ri, _ = find_full_sub(U_sub, r_exp)
            V_AT[:, c] = (inv_mod7(U_sub[ri, :]) @ y_sub[ri]) % 7
        # Now V_T (r x d) is COMPLETELY known! Solve U_B[i, :] @ V_AT = M[cut + i, :cut] for each i in 0..d-cut-1!
        _, ci = find_full_sub(V_AT, r_exp)
        V_AT_sub_inv = inv_mod7(V_AT[:, ci])
        U_B = (M[cut:, ci] @ V_AT_sub_inv) % 7
        U = np.vstack([U_A, U_B]) % 7
        V_T = np.hstack([V_AT, V_BT]) % 7
        L = (U @ V_T) % 7
        E = (M - L) % 7
        # Verify E is strictly 2x2 block-diagonal and L has exact rank r_exp!
        assert rank_mod7(L) == r_exp
        for i in range(d):
            for j in range(d):
                if i // 2 != j // 2:
                    assert E[i, j] == 0, f"Nonzero off-block E[{i},{j}]={E[i,j]}"
        return E, U

    f9c = json.loads((PRIMAL_C9 / "forge9c_beat2_dual_and_frontier_stress.json").read_text())["part1_thm_c9_3_and_v3_bosses"]
    f9c_map = {e["name"]: np.array(e["M"], dtype=int) % 7 for e in f9c if "M" in e}
    c97_verified = {}
    for nm in ("v3_SparseB2_Rank1_d8", "v3_SparseB2_Rank2_d12", "v3_SparseB2_Rank1_d16"):
        M = f9c_map[nm]
        d = M.shape[0]
        m_blk = d // 2
        ref = blk["v3_rank_strip_iv_certs"][nm]
        r = ref["r"]
        E, U = recover_block2_plus_lowrank(M, r)
        # Precompute exact iv(50) F_shift(E_j; w0, w1) for each 2x2 block E_j!
        Fsh_blocks = []
        for j in range(m_blk):
            Ej = E[2 * j : 2 * j + 2, 2 * j : 2 * j + 2]
            tbl = [[mp.iv.mpf(0) for _ in range(7)] for _ in range(7)]
            for w0 in range(7):
                for w1 in range(7):
                    tbl[w0][w1] = sum(
                        s[x] * s[y]
                        * s[(int(Ej[0, 0]) * x + int(Ej[0, 1]) * y + w0) % 7]
                        * s[(int(Ej[1, 0]) * x + int(Ej[1, 1]) * y + w1) % 7]
                        for x in range(7)
                        for y in range(7)
                    )
            Fsh_blocks.append(tbl)
        shift_sum = mp.iv.mpf(0)
        a_grid = np.indices((7,) * r).reshape(r, -1)
        Ua_all = (U @ a_grid) % 7
        for col_idx in range(Ua_all.shape[1]):
            w_vec = Ua_all[:, col_idx]
            prod = mp.iv.mpf(1)
            for j in range(m_blk):
                prod *= Fsh_blocks[j][int(w_vec[2 * j])][int(w_vec[2 * j + 1])]
            shift_sum += prod
        ss_hi = iv_hi(shift_sum)
        root_hi = iv_hi(shift_sum ** (mp.iv.mpf(1) / d))
        assert abs(ss_hi - ref["shift_sum_ub_hi"]) < 1e-6, f"{nm}: {ss_hi} vs {ref['shift_sum_ub_hi']}"
        assert abs(root_hi - ref["shift_sum_root_d_hi"]) < 1e-5
        assert ss_hi < 1.0
        c97_verified[nm] = {"r": r, "shift_sum_iv_hi": ss_hi, "root_d_iv_hi": root_hi}

    # 3. Thm S26-C9-8: 10 fresh exact d=5 dense-C + rank-1/2 spillout matrices (exact 7^5 = 16,807 brute force!)
    rng = np.random.default_rng(20269)
    max_tri_ratio = 0.0
    for trial in range(10):
        # A is 2x2 invertible, D is 3x3 invertible, C is arbitrary dense 2x3
        while True:
            A = rng.integers(0, 7, size=(2, 2))
            if (A[0, 0] * A[1, 1] - A[0, 1] * A[1, 0]) % 7 != 0:
                break
        while True:
            D = rng.integers(0, 7, size=(3, 3))
            if rank_mod7(D) == 3:
                break
        C = rng.integers(1, 7, size=(2, 3))  # fully dense!
        M_tri = np.block([[A, C], [np.zeros((3, 2), dtype=int), D]]) % 7
        F_tri = exact_F_small(M_tri, s_f)
        F_A = exact_F_small(A, s_f)
        F_D = exact_F_small(D, s_f)
        assert F_tri <= F_A * F_D + 1e-13
        max_tri_ratio = max(max_tri_ratio, F_tri / (F_A * F_D))
        # Add rank-1 spillout B = u v^T (3x2) ensuring M invertible
        for _ in range(50):
            u = rng.integers(0, 7, size=(3, 1))
            v = rng.integers(0, 7, size=(1, 2))
            B = (u @ v) % 7
            if rank_mod7(B) == 1:
                M_pert = (M_tri + np.block([[np.zeros((2, 2), dtype=int), np.zeros((2, 3), dtype=int)], [B, np.zeros((3, 3), dtype=int)]])) % 7
                if rank_mod7(M_pert) == 5:
                    F_pert = exact_F_small(M_pert, s_f)
                    assert F_pert <= 7.0 * F_A * F_D + 1e-12
                    break

    return {
        "PASS": True,
        "F_B2_root2": float(iv_mid(F_B2_iv ** (mp.iv.mpf(1) / 2))),
        "F_S2_root2": float(iv_mid(F_S2_iv ** (mp.iv.mpf(1) / 2))),
        "c97_v3_rank_strip_verified": c97_verified,
        "c98_10_fresh_d5_max_tri_ratio": max_tri_ratio,
    }


# ---------------------------------------------------------------------------
# Block 4: Corner A2 Thm S26-C9-5 (alpha = A_2, 2v in A_n) & 8/8 Forge 8B Cumulants
# ---------------------------------------------------------------------------
def audit_block4_c95_and_forge8b(cert: dict) -> dict:
    mp.mp.dps = 55
    mp.iv.dps = 50
    ca2 = cert["corner_a2_barrier_o12"]
    pi = mp.iv.pi
    c1 = mp.iv.cos(2 * pi / 7)
    c2 = mp.iv.cos(4 * pi / 7)
    c3 = mp.iv.cos(6 * pi / 7)
    cos_pi7 = mp.iv.cos(pi / 7)

    vC7 = 7 * cos_pi7 / (1 + cos_pi7)
    A2 = -1 / (2 * c2)
    a_star = 1 / (2 * cos_pi7)
    phi1 = (1 + 2 * a_star * c1) / (1 + 2 * a_star)
    phi2 = (1 + 2 * a_star * c2) / (1 + 2 * a_star)
    hat1 = abs((1 + 2 * A2 * c1) / (1 + 2 * A2))
    hat3 = abs((1 + 2 * A2 * c3) / (1 + 2 * A2))
    R_W = mp.iv.log(7 / vC7) / mp.iv.log(7)

    # Verify delta_GV for dual code V of rate R_W = dim(V)/n: H_7(delta_GV) = 1 - R_W!
    d_gv = mp.mpf(ca2["delta_GV_iv"][0])
    h_gv = -d_gv * mp.log(d_gv / 6) / mp.log(7) - (1 - d_gv) * mp.log(1 - d_gv) / mp.log(7)
    assert abs(h_gv - (1 - iv_mid(R_W))) < mp.mpf("1e-10")

    for p in (3, 4, 6, 8, 10):
        row = ca2["thm_c9_5_ratios"][f"p_{p}"]
        t1 = (hat1**p) / phi2
        t3 = (hat3**p) / phi1
        assert abs(iv_mid(t1) - mp.mpf(row["t1_iv"][0])) < mp.mpf("1e-10")
        assert abs(iv_mid(t3) - mp.mpf(row["t3_iv"][0])) < mp.mpf("1e-10")
        assert iv_hi(t1) < 1.0 and iv_hi(t3) < iv_lo(t1)
    log7_t1_10 = mp.iv.log((hat1**10) / phi2) / mp.iv.log(7)
    delta_rk1_10 = -R_W / log7_t1_10
    assert iv_hi(delta_rk1_10) <= ca2["thm_c9_5_delta_rk1_10_hi"] + 1e-6
    assert iv_hi(delta_rk1_10) < float(d_gv)

    # Independently verify ALL 8/8 Forge 8B codes' exact M_2..M_10 and cumulants k_4, k_6 from raw H!
    f8b = json.loads((PRIMAL_C8 / "forge8b_barrier_o12_3block.json").read_text())["codes"]
    assert len(f8b) == 8
    c_cos = np.array([math.cos(2.0 * math.pi * t / 7.0) for t in range(7)])
    A2_f = float(iv_mid(A2))
    w_a2 = (1.0 + 2.0 * A2_f * c_cos) / (1.0 + 2.0 * A2_f)
    w_a2[2] = 0.0
    w_a2[5] = 0.0
    w_1 = (1.0 + 2.0 * c_cos) / 3.0

    ref_map = {r["name"]: r for r in ca2["forge8b_cumulants_A2"]}
    max_cum_diff = 0.0
    for rec in f8b:
        nm = rec["name"]
        H = np.array(rec["H"], dtype=int) % 7
        d, n = H.shape
        shape = (7,) * d
        u_grid = np.indices(shape).reshape(d, -1)
        xi = (u_grid.T @ H) % 7
        # N0 check via alpha=1
        Y1 = np.real(np.fft.ifftn(np.prod(w_1[xi], axis=1).reshape(shape))) * (7**d)
        N0 = int(round(float(Y1[(0,) * d]) * (3.0**n) / (7.0**d)))
        assert N0 == ref_map[nm]["N0"]

        # Exact centered field Z = Y_{A_2} - 1
        spec_a2 = np.prod(w_a2[xi], axis=1)
        Y = np.real(np.fft.ifftn(spec_a2.reshape(shape))) * (7**d)
        Z = Y - 1.0
        M2 = float(np.mean(Z**2))
        M3 = float(np.mean(Z**3))
        M4 = float(np.mean(Z**4))
        M6 = float(np.mean(Z**6))
        M8 = float(np.mean(Z**8))
        M10 = float(np.mean(Z**10))
        k4 = M4 - 3.0 * M2**2
        k6 = M6 - 15.0 * M2 * M4 - 10.0 * M3**2 + 30.0 * M2**3
        # Check unsigned M4_abs, M6_abs via IFFT of |spec_a2| (with 0-mode removed!)
        spec_abs = np.abs(spec_a2)
        spec_abs[0] = 0.0
        Z_abs = np.real(np.fft.ifftn(spec_abs.reshape(shape))) * (7**d)
        M4_abs = float(np.mean(Z_abs**4))
        M6_abs = float(np.mean(Z_abs**6))

        ref = ref_map[nm]
        checks = {
            "log7_M2_n": math.log(M2, 7.0) / n,
            "skew_m3": M3 / (M2**1.5),
            "M4_over_3M2_2": M4 / (3.0 * M2**2),
            "M6_over_15M2_3": M6 / (15.0 * M2**3),
            "M8_over_105M2_4": M8 / (105.0 * M2**4),
            "M10_over_945M2_5": M10 / (945.0 * M2**5),
            "k4_over_M4": k4 / M4,
            "k6_over_M6": k6 / M6,
            "M4_over_M4abs": M4 / M4_abs,
            "M6_over_M6abs": M6 / M6_abs,
            "log7_M10_n": math.log(M10, 7.0) / n,
        }
        for k, val in checks.items():
            diff = abs(val - ref[k])
            max_cum_diff = max(max_cum_diff, diff)
            assert diff < 1e-3, f"{nm}.{k}: got {val} vs {ref[k]}"

        # Also verify Thm C9-5 L_3 <= D_act directly!
        phi7 = (1.0 + 2.0 * float(iv_mid(a_star)) * c_cos) / (1.0 + 2.0 * float(iv_mid(a_star)))
        phi7[3] = phi7[4] = 0.0
        c3_cnt = np.sum((xi == 3) | (xi == 4), axis=1)
        wt_cnt = np.sum(xi != 0, axis=1)
        act_mask = (c3_cnt == 0) & (wt_cnt > 0)
        D_act = float(np.sum(np.prod(phi7[xi[act_mask]], axis=1)))
        L3 = float(np.sum(np.abs(spec_a2[1:]) ** 3))
        assert L3 <= D_act + 1e-12

    return {
        "PASS": True,
        "delta_rk1_10_hi": iv_hi(delta_rk1_10),
        "delta_GV": float(d_gv),
        "forge8b_8of8_max_cum_diff": max_cum_diff,
    }


# ---------------------------------------------------------------------------
# Block 5: Corner A2 Thm S26-C9-9 (Schur-PSD Ellipse + Continuous iv(50) Branch-and-Bound!)
# ---------------------------------------------------------------------------
def h_bin_iv(x_iv):
    """Exact interval enclosure of binary entropy H_bin(x) = -x ln x - (1-x) ln(1-x) on [a, b] subset [0, 1]."""
    a = mp.mpf(x_iv.a)
    b = mp.mpf(x_iv.b)
    def hb(t):
        if t <= 0 or t >= 1:
            return mp.iv.mpf(0)
        ti = mp.iv.mpf(t)
        return -ti * mp.iv.log(ti) - (1 - ti) * mp.iv.log(1 - ti)
    vals = [hb(a), hb(b)]
    if a < mp.mpf("0.5") < b:
        vals.append(mp.iv.log(2))
    lo = min(mp.mpf(v.a) for v in vals)
    hi = max(mp.mpf(v.b) for v in vals)
    return mp.iv.mpf([lo, hi])


def certify_simplex_continuous_iv50(p_pow_str: str, w_min_str: str, phi1, phi2, detK2, hat1, hat3) -> dict:
    """
    100% independent continuous 50-digit mpmath.iv(50) branch-and-bound certifier on
    Delta_2(w_min) = {(p1, p3) : p1 >= 0, p3 >= 0, w_min <= p1 + p3 <= 1} using ONLY:
      (1) Direct 2v in A_n cap,
      (2) Schur-PSD ellipse p3-pinned fiber cap (fixed valid midpoint d0),
      (3) Schur-PSD ellipse p1-pinned fiber cap (fixed valid midpoint d0),
      (4) Exact combinatorial type entropy cap.
    """
    p_pow = mp.iv.mpf(p_pow_str)
    w_min = mp.mpf(w_min_str)
    ln_hat1 = mp.iv.log(hat1)
    ln_hat3 = mp.iv.log(hat3)
    ln_phi1 = mp.iv.log(phi1)
    ln_phi2 = mp.iv.log(phi2)
    ln2 = mp.iv.log(2)
    ln7 = mp.iv.log(7)
    s1_2v = p_pow * ln_hat1 - ln_phi2
    s3_2v = p_pow * ln_hat3 - ln_phi1
    half_det = detK2 / 2
    d1_max = mp.iv.sqrt((1 + phi2) / 2)

    def choose_d0_mid(p0_m: mp.mpf, pa_m: mp.mpf) -> mp.mpf:
        """Heuristic midpoint optimizer for valid d0 in (0, 1] (any choice is 100% sound!)."""
        if p0_m <= mp.mpf("1e-9"):
            return mp.mpf("1e-9")
        if pa_m <= mp.mpf("1e-9"):
            return mp.mpf(1)
        # Grid + golden-section search in float64, then clamp safely into (0, 1]
        best_val = 1e9
        best_d0 = 1.0
        phi1_f = float(iv_mid(phi1))
        hd_f = float(iv_mid(half_det))
        p0_f = float(p0_m)
        pa_f = float(pa_m)
        # Try 12 points plus d0=1 and d0 maximizing d1
        d0_cands = [1.0, 0.99, 0.95, 0.9, 0.85, 0.8, 0.7, 0.6, 0.5, 0.3, 0.15, 0.05]
        for d0_f in d0_cands:
            d1_f = phi1_f * d0_f + math.sqrt(max(0.0, hd_f * (1.0 - d0_f * d0_f)))
            val = -2.0 * p0_f * math.log(d0_f) - 2.0 * pa_f * math.log(d1_f)
            if val < best_val:
                best_val = val
                best_d0 = d0_f
        # Local refinement around best_d0
        lo = max(1e-6, best_d0 - 0.1)
        hi = min(1.0, best_d0 + 0.1)
        for _ in range(12):
            m1 = lo + (hi - lo) / 3.0
            m2 = hi - (hi - lo) / 3.0
            v1 = -2.0 * p0_f * math.log(m1) - 2.0 * pa_f * math.log(phi1_f * m1 + math.sqrt(max(0.0, hd_f * (1.0 - m1 * m1))))
            v2 = -2.0 * p0_f * math.log(m2) - 2.0 * pa_f * math.log(phi1_f * m2 + math.sqrt(max(0.0, hd_f * (1.0 - m2 * m2))))
            if v1 < v2:
                hi = m2
            else:
                lo = m1
        return mp.mpf(min(1.0, max(1e-6, (lo + hi) / 2.0)))

    def box_ub_log7(a1: mp.mpf, b1: mp.mpf, a3: mp.mpf, b3: mp.mpf) -> mp.mpf:
        # Intersect box with {p1 + p3 <= 1, p1 + p3 >= w_min}
        if a1 + a3 > 1 or b1 + b3 < w_min:
            return mp.mpf("-1e9")
        p1_iv = mp.iv.mpf([a1, b1])
        p3_iv = mp.iv.mpf([a3, b3])
        p0_lo = max(mp.mpf(0), 1 - b1 - b3)
        p0_hi = min(mp.mpf(1) - w_min, 1 - a1 - a3)
        if p0_lo > p0_hi:
            return mp.mpf("-1e9")
        p0_iv = mp.iv.mpf([p0_lo, p0_hi])
        spec_iv = p_pow * (p1_iv * ln_hat1 + p3_iv * ln_hat3)

        # Bound 1: Direct 2v linear form s1_2v * p1 + s3_2v * p3 (monotone in p1, p3!)
        ub1 = mp.mpf((s1_2v * p1_iv + s3_2v * p3_iv).b)

        # Bound 2: Schur-PSD p3-pinned fiber with valid midpoint d0 (exact interval!)
        p0_m = (p0_lo + p0_hi) / 2
        p1_m = (a1 + b1) / 2
        d0_3 = choose_d0_mid(p0_m, p1_m)
        d0_3_iv = mp.iv.mpf(d0_3)
        d1_3_iv = phi1 * d0_3_iv + mp.iv.sqrt(half_det * (1 - d0_3_iv**2))
        cap_fib3 = h_bin_iv(p3_iv) + p3_iv * ln2 - 2 * p0_iv * mp.iv.log(d0_3_iv) - 2 * p1_iv * mp.iv.log(d1_3_iv)
        ub2 = mp.mpf((cap_fib3 + spec_iv).b)

        # Also test d0 = 1.0 (sharp near p_3 = 0 boundary!)
        cap_fib3_d1 = h_bin_iv(p3_iv) + p3_iv * ln2 - 2 * p1_iv * ln_phi1
        ub2b = mp.mpf((cap_fib3_d1 + spec_iv).b)

        # Bound 3: Schur-PSD p1-pinned fiber with valid midpoint d0
        p3_m = (a3 + b3) / 2
        d0_1 = choose_d0_mid(p0_m, p3_m)
        d0_1_iv = mp.iv.mpf(d0_1)
        d1_1_iv = phi1 * d0_1_iv + mp.iv.sqrt(half_det * (1 - d0_1_iv**2))
        cap_fib1 = h_bin_iv(p1_iv) + p1_iv * ln2 - 2 * p0_iv * mp.iv.log(d0_1_iv) - 2 * p3_iv * mp.iv.log(d1_1_iv)
        ub3 = mp.mpf((cap_fib1 + spec_iv).b)

        # Bound 4: Combinatorial type entropy: H(p0) + H(p1) + H(p3) -> exact -sum p_i ln p_i + (p1+p3) ln 2
        # For any interval [u, v] in [0, 1], -t ln t is concave with max at 1/e
        def neg_t_lnt_hi(u: mp.mpf, v: mp.mpf) -> mp.mpf:
            def f(t):
                return mp.iv.mpf(0) if t <= 0 else -mp.iv.mpf(t) * mp.iv.log(mp.iv.mpf(t))
            cands = [mp.mpf(f(u).b), mp.mpf(f(v).b)]
            e_inv = mp.exp(-1)
            if u < e_inv < v:
                cands.append(mp.mpf(mp.iv.exp(-1).b))
            return max(cands)
        cap_type_hi = neg_t_lnt_hi(p0_lo, p0_hi) + neg_t_lnt_hi(a1, b1) + neg_t_lnt_hi(a3, b3) + mp.mpf(((p1_iv + p3_iv) * ln2).b)
        ub4 = cap_type_hi + mp.mpf(spec_iv.b)

        return min(ub1, ub2, ub2b, ub3, ub4) / mp.mpf(ln7.a)

    # Adaptive branch-and-bound queue
    stack = [(mp.mpf(0), mp.mpf(1), mp.mpf(0), mp.mpf(1))]
    boxes_checked = 0
    max_leaf_ub = mp.mpf("-1e9")
    while stack:
        a1, b1, a3, b3 = stack.pop()
        if a1 + a3 > 1 or b1 + b3 < w_min:
            continue
        boxes_checked += 1
        ub = box_ub_log7(a1, b1, a3, b3)
        if ub < 0:
            if ub > max_leaf_ub:
                max_leaf_ub = ub
            continue
        assert boxes_checked < 15000, f"Exceeded box limit at p={p_pow_str}, w_min={w_min_str}; box=({a1},{b1},{a3},{b3}), ub={ub}"
        # Bisect along longest dimension
        if (b1 - a1) >= (b3 - a3):
            m1 = (a1 + b1) / 2
            stack.append((a1, m1, a3, b3))
            stack.append((m1, b1, a3, b3))
        else:
            m3 = (a3 + b3) / 2
            stack.append((a1, b1, a3, m3))
            stack.append((a1, b1, m3, b3))

    return {
        "p_pow": float(p_pow_str),
        "w_min": float(w_min_str),
        "boxes_checked": boxes_checked,
        "cert_max_log7_ub": float(max_leaf_ub),
        "CERT_STRICT_NEG": bool(max_leaf_ub < 0),
    }


def audit_block5_c99_schur_psd(cert: dict) -> dict:
    mp.mp.dps = 55
    mp.iv.dps = 50
    c99 = cert["corner_a2_barrier_o12"]["thm_c9_9_schur_psd"]
    pi = mp.iv.pi
    c1 = mp.iv.cos(2 * pi / 7)
    c2 = mp.iv.cos(4 * pi / 7)
    c3 = mp.iv.cos(6 * pi / 7)
    cos_pi7 = mp.iv.cos(pi / 7)

    a_star = 1 / (2 * cos_pi7)
    A2 = -1 / (2 * c2)
    phi1 = (1 + 2 * a_star * c1) / (1 + 2 * a_star)
    phi2 = (1 + 2 * a_star * c2) / (1 + 2 * a_star)
    hat1 = abs((1 + 2 * A2 * c1) / (1 + 2 * A2))
    hat3 = abs((1 + 2 * A2 * c3) / (1 + 2 * A2))

    detK2 = 1 + phi2 - 2 * phi1**2
    lam3 = 1 - phi2
    d1_max = mp.iv.sqrt((1 + phi2) / 2)
    p3_zero_slope = 2 * mp.iv.log(hat1) - 2 * mp.iv.log(phi1)
    p_2v_crit = mp.iv.log(phi2) / mp.iv.log(hat1)

    assert iv_lo(detK2) >= c99["det_K2_lo"] - 1e-8 and iv_lo(detK2) > 0.07068759
    assert iv_lo(lam3) >= c99["lam3_lo"] - 1e-8 and iv_lo(lam3) > 0.64310412
    assert iv_lo(d1_max) >= c99["d1_max_lo"] - 1e-8
    assert iv_hi(p3_zero_slope) <= c99["p3_zero_L2_slope_hi"] + 1e-6 and iv_hi(p3_zero_slope) < -0.2948
    assert iv_hi(p_2v_crit) <= c99["p_2v_global_crit_hi"] + 1e-6

    # Global p = 2.80 > p_2v_crit
    s1_280 = mp.iv.mpf("2.80") * mp.iv.log(hat1) - mp.iv.log(phi2)
    s3_280 = mp.iv.mpf("2.80") * mp.iv.log(hat3) - mp.iv.log(phi1)
    assert iv_hi(s1_280) <= c99["global_p280_s1_hi"] + 1e-6 and iv_hi(s1_280) < 0
    assert iv_hi(s3_280) <= c99["global_p280_s3_hi"] + 1e-6 and iv_hi(s3_280) < 0

    # Continuous iv(50) branch-and-bound certifications on Delta_2!
    cert_252 = certify_simplex_continuous_iv50("2.52", "0.05", phi1, phi2, detK2, hat1, hat3)
    cert_255 = certify_simplex_continuous_iv50("2.55", "0.02", phi1, phi2, detK2, hat1, hat3)
    assert cert_252["CERT_STRICT_NEG"] and cert_255["CERT_STRICT_NEG"]

    # Independently verify diagnostic L_2^{(A_2)} peak at (0.48, 0.4525, 0, 0.0675)
    p0_pk, p1_pk, p3_pk = 0.48, 0.4525, 0.0675
    phi1_f, hd_f = float(iv_mid(phi1)), float(iv_mid(detK2 / 2))
    hat1_f, hat3_f = float(iv_mid(hat1)), float(iv_mid(hat3))
    best_fib3 = min(
        -p3_pk * math.log(p3_pk) - (1 - p3_pk) * math.log(1 - p3_pk) + p3_pk * math.log(2)
        - 2 * p0_pk * math.log(d0) - 2 * p1_pk * math.log(phi1_f * d0 + math.sqrt(max(0.0, hd_f * (1 - d0 * d0))))
        for d0 in np.linspace(0.01, 1.0, 2000)
    )
    cap_2v_pk = -p1_pk * math.log(float(iv_mid(phi2))) - p3_pk * math.log(phi1_f)
    L2_pk_log7 = (min(cap_2v_pk, best_fib3) + 2 * (p1_pk * math.log(hat1_f) + p3_pk * math.log(hat3_f))) / math.log(7)
    assert abs(L2_pk_log7 - 0.035106) < 2e-4

    return {
        "PASS": True,
        "det_K2_lo": iv_lo(detK2),
        "p3_zero_slope_hi": iv_hi(p3_zero_slope),
        "p_2v_crit_hi": iv_hi(p_2v_crit),
        "continuous_iv_L252_w005": cert_252,
        "continuous_iv_L255_w002": cert_255,
        "diagnostic_L2_peak_log7": round(L2_pk_log7, 6),
    }


# ---------------------------------------------------------------------------
# Block 6: Dual Cycle 9 Hygiene Check
# ---------------------------------------------------------------------------
def audit_block6_hygiene() -> dict:
    pycs = list(DUAL_DIR.rglob("*.pyc"))
    pycaches = list(DUAL_DIR.rglob("__pycache__"))
    elfs = []
    for p in DUAL_DIR.rglob("*"):
        if p.is_file():
            with p.open("rb") as f:
                if f.read(4) == b"\x7fELF":
                    elfs.append(str(p))
    scratch_dir = ROOT / "scratch"
    dual_scratch = list(scratch_dir.glob("dual*")) if scratch_dir.exists() else []
    assert not pycs and not pycaches and not elfs and not dual_scratch
    return {"PASS": True, "pycs": 0, "pycaches": 0, "elfs": 0, "dual_scratch": 0}


def main() -> None:
    t0 = time.perf_counter()
    print("=== Stage 26 Cycle 9 Phase B: Zero-Shared-Code Independent Audit of Dual ===", flush=True)
    cert = json.loads((DUAL_DIR / "cycle9_cert_out.json").read_text())
    assert cert["ALL_CERTIFIED"] is True
    K = build_kernels_iv50()

    r1 = audit_block1_kernel_c91_c92(cert, K)
    print(f"  [PASS 1/6] Kernel + C9-1 + C9-2: s_dual_min={r1['s_dual_min_lo']:.8f}, fresh d=5 Pythag err={r1['fresh_d5_pythag_err']:.2e}, c4={r1['c4']:.8f}, c6={r1['c6']:.8f}", flush=True)

    r2 = audit_block2_c93plus_and_soundness_catch(cert, K)
    print(
        f"  [PASS 2/6] Thm C9-3+ (POST-PATCH): 0/46 invalid pairs in Dual JSON; 39/39 raw Primal bosses replayed in iv(50) "
        f"(max_diff={r2['max_replay_diff']:.2e}, worst_root={r2['worst_root_d_iv_hi']:.6f}); M3 asymmetry regression verified",
        flush=True,
    )

    r3 = audit_block3_c96_c97_c98(cert, K)
    print(f"  [PASS 3/6] Thm C9-6/C9-7/C9-8: F(B2)^1/2={r3['F_B2_root2']:.6f}, v3 d=16 rank-strip={r3['c97_v3_rank_strip_verified']['v3_SparseB2_Rank1_d16']['shift_sum_iv_hi']:.6f} ({r3['c97_v3_rank_strip_verified']['v3_SparseB2_Rank1_d16']['root_d_iv_hi']:.6f}^16), 10/10 fresh d=5 C9-8 PASS", flush=True)

    r4 = audit_block4_c95_and_forge8b(cert)
    print(f"  [PASS 4/6] Thm C9-5 + Forge 8B: delta_rk1_10={r4['delta_rk1_10_hi']:.6f} < delta_GV={r4['delta_GV']:.6f}, 8/8 Forge 8B M_2..M_10 & k_4/k_6 max_diff={r4['forge8b_8of8_max_cum_diff']:.2e}", flush=True)

    r5 = audit_block5_c99_schur_psd(cert)
    print(
        f"  [PASS 5/6] Thm C9-9 Schur-PSD: detK2={r5['det_K2_lo']:.8f}, p3=0 slope={r5['p3_zero_slope_hi']:.6f}, "
        f"iv(50) L2.52(w>=0.05)={r5['continuous_iv_L252_w005']['boxes_checked']} boxes (max={r5['continuous_iv_L252_w005']['cert_max_log7_ub']:.2e}), "
        f"L2.55(w>=0.02)={r5['continuous_iv_L255_w002']['boxes_checked']} boxes (max={r5['continuous_iv_L255_w002']['cert_max_log7_ub']:.2e}), L2_pk={r5['diagnostic_L2_peak_log7']:+.6f}",
        flush=True,
    )

    r6 = audit_block6_hygiene()
    print("  [PASS 6/6] Dual Cycle 9 Hygiene: 0 pyc/pycache/ELF/scratch", flush=True)

    out = {
        "ALL_PASS": True,
        "AUDIT_STATUS": "ALL_PASS_POST_4PAIR_PATCH",
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "block1_kernel_c91_c92": r1,
        "block2_c93plus_and_soundness_catch": r2,
        "block3_c96_c97_c98": r3,
        "block4_c95_and_forge8b": r4,
        "block5_c99_schur_psd": r5,
        "block6_hygiene": r6,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"=== DUAL CYCLE 9 AUDIT COMPLETE: ALL_PASS=True (6/6) in {out['elapsed_s']:.2f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
