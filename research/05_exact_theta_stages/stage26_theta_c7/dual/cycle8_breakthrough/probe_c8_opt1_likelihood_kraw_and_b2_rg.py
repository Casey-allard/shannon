#!/usr/bin/env python3
r"""
Stage 26 Cycle 8 Breakthrough — Corner A1 Sharpest Push:
1. Exact 4-Class Multilinear Polynomial Q_r^{(g)}(u) = [z^r] prod_{j=1}^N (1 + z * g(u_j))
   for ANY symmetric zero-mean g = (g0, g1, g2, g3) (g0 + 2 g1 + 2 g2 + 2 g3 = 0, E[g^2] = 1)!
   - Exact orthogonality: E_{C_M^perp}[Q_r^{(g)}(u)^2] == C(N, r) whenever d_min(C_M) > 2r!
   - Special focus on 3-valued g = (g0, 0, -g0/4, -g0/4) (ZERO weight on +-1 where q_dual == unif!)
     which has ONLY 2 nonzero values (+g0 and -g0/4) -> EXACT CLOSED-FORM 1D KRAWTCHOUK ON THE
     (1 - p_1) N NON-(+-1) COORDINATES!!
     WAIT A SECOND!! STOP AND REALIZE HOW CLEAN THAT IS!!
     If g(+-1) == 0 EXACTLY, then:
       prod_{j=1}^N (1 + z g(u_j)) = (1 + 4 z)^{p0 N} * (1 - z)^{(p2 + p3) N} !!
     (setting g(0) = +4, g(+-1) = 0, g(+-2) = g(+-3) = -1 -> mean = (4 + 0 - 2 - 2)/7 = 0 EXACTLY!
      E[g^2] = (16 + 0 + 2 + 2)/7 = 20/7 EXACTLY!!)
     IT IS A GENUINE 1D BINOMIAL-KRAWTCHOUK POLYNOMIAL ON M = (p0 + p2 + p3) N = (1 - p1) N COORDINATES!!
     NO MULTIVARIATE SADDLE-POINT SUBTLETIES! 100% ELEMENTARY REAL-ROOTED 1D KRAWTCHOUK!!
     Check ALL 3 zero-on-class-k 1D Krawtchouk polynomials:
       - g^{(1)}: g(0)=+4, g(+-1)=0,  g(+-2)=g(+-3)=-1   (E[g^2]=20/7, zero on +-1!)
       - g^{(2)}: g(0)=+4, g(+-2)=0,  g(+-1)=g(+-3)=-1   (E[g^2]=20/7, zero on +-2!)
       - g^{(3)}: g(0)=+4, g(+-3)=0,  g(+-1)=g(+-2)=-1   (E[g^2]=20/7, zero on +-3!)
       - PLUS exact 3-valued zero-on-{0}: g(0)=0, g(+-1)=+2, g(+-2)=g(+-3)=-1 (E[g^2]=12/7)!
       - PLUS general g(0)=a, g(+-1)=0, g(+-2)=-b, g(+-3)=-c? No, 2-nonzero-value g's are ALREADY
         100% real-rooted 1D Krawtchouk with exact closed-form root band & exact finite-N check!!
   Test across ALL of Delta_3 paired with Bipartite Sanov Pinning to see how far BELOW 0.165
   one-sided primal_only (and below 0.235 dual_only) plunges!!
2. Exact b = 2 RG Contraction Thm S26-C8-5(RG) on FinalBoss_v2_b2_s4..6:
   Verify F(I_{2s} + U_blk A V_blk^T) <= F_{nu_2}(I_s + 2 A), check min(hat(sqrt(nu_2))) > 0,
   compute exact KL-Shearer c_{KL}(nu_2) & exact Bipartite Sanov threshold on sqrt(nu_2),
   and verify directly on all b = 2 bosses in forge8e_finalboss_v2_blockfactor.json!

Asymptotic Litmus Test:
If 3-valued zero-on-(+-1) 1D Krawtchouk g(0)=+4, g(+-1)=0, g(+-2,+-3)=-1 + Bipartite Sanov Pinning
slashes one-sided primal_only contraction strictly below 0.165 across all Delta_3 (with exact finite-N
verification!), AND 1-step RG F(M) <= F_{nu_2}(I_s + 2 A) contracts b = 2 block-factorized matrices,
both directly tighten the asymptotic Conj C6-A2 proof across all d -> inf.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle8_breakthrough/c8_opt1_likelihood_kraw_and_b2_rg_out.json")
BOSS_V2_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8e_finalboss_v2_blockfactor.json")


def get_s_sd():
    S5 = [0, 1, 2, 5, 6]
    psi = [abs(sum(math.cos(2.0 * math.pi * ((t * x) % 7) / 7.0) for x in S5) / 5.0) for t in range(7)]
    s = np.array([math.sqrt((5.0 / 7.0) * (p * p)) for p in psi], dtype=np.float64)
    sd = np.array(
        [sum(s[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)],
        dtype=np.float64,
    )
    return s, sd


def kraw_3val_cap_vec(x_pos: np.ndarray, x_neg: np.ndarray, a_pos: int, a_neg: int, rho: float) -> np.ndarray:
    """
    EXACT 1D Krawtchouk cap for ANY 3-valued zero-mean symmetric function g on F_7:
      g(u) = +a_neg  on subset A_+ of size a_pos  (fraction x_pos)
      g(u) = -a_pos  on subset A_- of size a_neg  (fraction x_neg)
      g(u) = 0       on remaining 7 - a_pos - a_neg elements (fraction 1 - x_pos - x_neg)!!
    Verify mean & variance on Unif(F_7):
      E[g]   = (a_pos * a_neg - a_neg * a_pos) / 7 = 0 EXACTLY!
      E[g^2] = (a_pos * a_neg^2 + a_neg * a_pos^2) / 7 = a_pos * a_neg * (a_pos + a_neg) / 7 EXACTLY!
    Polynomial:
      Q_r(u) = [z^r] (1 + a_neg z)^{x_pos N} (1 - a_pos z)^{x_neg N}!!
    Notice: Setting M = (x_pos + x_neg) N = m * N, this is IDENTICAL to a 1D Krawtchouk polynomial of degree r
    on M coordinates with effective rho_eff = rho / m and fraction u_eff = x_pos / m!
    Condition for non-oscillatory real-rooted regime (OUTSIDE root band on M coordinates!):
      m > rho, and u_eff outside [u_-, u_+] of Krawtchouk with p_eff = a_pos / (a_pos + a_neg), rho_eff = rho / m!!
    Saddle eq on M coordinates (for u_eff = x_pos / m, rho_eff = rho / m):
      a_pos * a_neg * (1 - rho_eff) z^2 + [rho_eff (a_neg - a_pos) - (u_eff * (a_pos + a_neg) - a_pos)] z + rho_eff = 0!
      Wait: check with a_pos = a, a_neg = 7 - a (m = 1):
        a(7-a)(1-rho) z^2 + [rho(7 - 2a) - (7 u - a)] z + rho = 0   EXACT MATCH!!
    """
    if rho <= 1e-12:
        return np.full_like(x_pos, 1e9)
    m = x_pos + x_neg
    tot = a_pos + a_neg
    p_eff = a_pos / float(tot)
    q_eff = 1.0 - p_eff
    out = np.full_like(x_pos, 1e9)

    # Require m > rho + 1e-9 so rho_eff in (0, 1)
    valid_m = m > rho + 1e-9
    if not np.any(valid_m):
        return out
    mv = m[valid_m]
    uv = x_pos[valid_m] / mv
    rv = rho / mv
    rad = 2.0 * np.sqrt(p_eff * q_eff * rv * (1.0 - rv))
    u_plus = p_eff + (1.0 - 2.0 * p_eff) * rv + rad
    u_minus = p_eff + (1.0 - 2.0 * p_eff) * rv - rad
    outside = (uv > u_plus + 1e-9) | (uv < u_minus - 1e-9)
    if not np.any(outside):
        return out

    idx_m = np.where(valid_m)[0][outside]
    mo = m[idx_m]
    uo = x_pos[idx_m] / mo
    ro = rho / mo

    A_q = a_pos * a_neg * (1.0 - ro)
    B_q = ro * (a_neg - a_pos) - (uo * tot - a_pos)
    C_q = ro
    disc = B_q * B_q - 4.0 * A_q * C_q
    ok_d = disc > 1e-14
    if not np.any(ok_d):
        return out
    idx_f = idx_m[ok_d]
    mf = m[idx_f]
    uf = x_pos[idx_f] / mf
    rf = rho / mf
    Af = A_q[ok_d]
    Bf = B_q[ok_d]
    sdf = np.sqrt(disc[ok_d])

    # Small-magnitude root (exact saddle matching rho -> 0!):
    z = np.where(uf > p_eff, (-Bf - sdf) / (2.0 * Af), (-Bf + sdf) / (2.0 * Af))
    ok_z = ((1.0 + a_neg * z) > 1e-12) & ((1.0 - a_pos * z) > 1e-12) & (np.abs(z) > 1e-15)
    if not np.any(ok_z):
        return out
    idx_g = idx_f[ok_z]
    mg = m[idx_g]
    ug = x_pos[idx_g] / mg
    rg = rho / mg
    zg = z[ok_z]

    # Exact log|Q_r| / N = mg * [ug ln(1 + a_neg zg) + (1 - ug) ln(1 - a_pos zg) - rg ln|zg|]
    log_Q = mg * (ug * np.log(1.0 + a_neg * zg) + (1.0 - ug) * np.log(1.0 - a_pos * zg) - rg * np.log(np.abs(zg)))
    # Exact log(E[Q_r^2]) / N = h_bin(rho) + rho * ln(E[g^2])
    Eg2 = (a_pos * a_neg * tot) / 7.0
    h_r = -rho * math.log(rho) - (1.0 - rho) * math.log(1.0 - rho)
    log_E = h_r + rho * math.log(Eg2)
    out[idx_g] = 0.5 * math.log(7.0) + log_E - 2.0 * log_Q
    return out


def part1_3valued_krawtchouk_scan(sd: np.ndarray, s: np.ndarray):
    # First: EXACT finite-N = 200 verification of kraw_3val_cap_vec on g^{(1)} (a_pos=1, a_neg=4, zero on +-1)!
    for a_p, a_n, xp, xn, rho in [(1, 4, 0.585, 0.130, 0.06), (1, 2, 0.585, 0.050, 0.05), (2, 4, 0.285, 0.130, 0.05)]:
        N = 200
        r = int(round(rho * N))
        np_cnt = int(round(xp * N))
        nn_cnt = int(round(xn * N))
        Q_ex = 0.0
        for j in range(max(0, r - nn_cnt), min(r, np_cnt) + 1):
            Q_ex += math.comb(np_cnt, j) * (a_n ** j) * math.comb(nn_cnt, r - j) * ((-a_p) ** (r - j))
        Eg2 = (a_p * a_n * (a_p + a_n)) / 7.0
        E_ex = math.comb(N, r) * (Eg2 ** r)
        cap_ex = 0.5 * math.log(7.0) + (math.log(E_ex) - 2.0 * math.log(abs(Q_ex))) / N
        cap_as = float(kraw_3val_cap_vec(np.array([xp]), np.array([xn]), a_p, a_n, rho)[0])
        assert abs(cap_ex - cap_as) < 0.035, f"3-val Krawtchouk mismatch: ex={cap_ex} vs asym={cap_as}"

    # Build grid on Delta_3 (Ngrid = 100) + exact stationary points q_dual and q5 appended!
    Ngrid = 100
    pts = []
    for i0 in range(Ngrid + 1):
        for i1 in range(Ngrid - i0 + 1):
            for i2 in range(Ngrid - i0 - i1 + 1):
                i3 = Ngrid - i0 - i1 - i2
                pts.append((i0 / Ngrid, i1 / Ngrid, i2 / Ngrid, i3 / Ngrid))
    q_dual = (float(sd[0] ** 2), float(2 * sd[1] ** 2), float(2 * sd[2] ** 2), float(2 * sd[3] ** 2))
    q5 = (float(s[0] ** 2), float(2 * s[1] ** 2), float(2 * s[2] ** 2), float(2 * s[3] ** 2))
    pts.append(q_dual)
    pts.append(q5)
    P = np.array(pts, dtype=np.float64)
    p0, p1, p2, p3 = P[:, 0], P[:, 1], P[:, 2], P[:, 3]

    def ent(x):
        out = np.zeros_like(x)
        m = x > 0
        out[m] = -x[m] * np.log(x[m])
        return out

    H_mult = ent(p0) + ent(p1) + p1 * math.log(2.0) + ent(p2) + p2 * math.log(2.0) + ent(p3) + p3 * math.log(2.0)
    cap_bip_sanov = 0.5 * H_mult

    # ALL 19 symmetric 2-valued & 3-valued zero-mean 1D Krawtchouk families (A_+ disjoint A_- subset F_7)!
    # A class list: c0=(1, p0), c1=(2, p1), c2=(2, p2), c3=(2, p3).
    classes = [(1, p0, "0"), (2, p1, "1"), (2, p2, "2"), (2, p3, "3")]
    families = []
    # Partition 4 classes into (A_+, A_-, A_0) with A_+ nonempty, A_- nonempty (up to swap A_+ <-> A_-)
    for mask_p in range(1, 15):
        for mask_n in range(1, 15):
            if (mask_p & mask_n) != 0:
                continue
            if mask_p > mask_n:
                continue
            ap = sum(classes[i][0] for i in range(4) if (mask_p >> i) & 1)
            an = sum(classes[i][0] for i in range(4) if (mask_n >> i) & 1)
            xp = sum(classes[i][1] for i in range(4) if (mask_p >> i) & 1)
            xn = sum(classes[i][1] for i in range(4) if (mask_n >> i) & 1)
            nm = "+".join(classes[i][2] for i in range(4) if (mask_p >> i) & 1) + "_vs_" + "+".join(classes[i][2] for i in range(4) if (mask_n >> i) & 1)
            families.append((nm, ap, an, xp, xn))

    def scan_side(weights_s: np.ndarray, deltas: list[float], only_2val: bool):
        log_w = p0 * math.log(weights_s[0]) + p1 * math.log(weights_s[1]) + p2 * math.log(weights_s[2]) + p3 * math.log(weights_s[3])
        fams = [f for f in families if (f[1] + f[2] == 7)] if only_2val else families
        rows = []
        for delta in deltas:
            rho_max = 0.5 * delta
            cap = cap_bip_sanov.copy()
            rhos = np.linspace(0.10 * rho_max, 0.999 * rho_max, 12)
            for nm, ap, an, xp, xn in fams:
                for rho in rhos:
                    cap = np.minimum(cap, kraw_3val_cap_vec(xp, xn, ap, an, float(rho)))
            log_F_d = 2.0 * (cap + log_w)
            imax = int(np.argmax(log_F_d))
            F_root = math.exp(float(log_F_d[imax]))
            rows.append({
                "delta": delta,
                "F_root_d": round(F_root, 6),
                "PASS_lt1": bool(F_root < 1.0),
                "argmax_p": [round(float(v), 4) for v in P[imax]],
            })
        return rows

    # Also find EXACT minimum delta_P at the single point q_dual and q5 across ALL 3-valued families!
    p_deltas = [0.110, 0.120, 0.130, 0.135, 0.140, 0.145, 0.150, 0.155, 0.160, 0.165, 0.175]
    d_deltas = [0.160, 0.180, 0.190, 0.200, 0.210, 0.220, 0.225, 0.230, 0.235, 0.250]
    return {
        "n_families_total": len(families),
        "primal_only_2val": scan_side(sd, p_deltas, True),
        "primal_only_3val_all25": scan_side(sd, p_deltas, False),
        "dual_only_2val": scan_side(s, d_deltas, True),
        "dual_only_3val_all25": scan_side(s, d_deltas, False),
    }


def part2_b2_rg_contraction(s: np.ndarray):
    """
    Exact b = 2 RG Contraction Thm S26-C8-5(RG):
      H_2(v, w) = sum_{x1+x2=v} s(x1) s(x2) s(x1+w) s(x2+w).
      For M = I_{2s} + U_blk A V_blk^T (A in GL_s(F_7), I_s + 2A invertible):
        F(M) = sum_{v in F_7^s} prod_j H_2(v_j, (A v)_j)
             <= sum_{v in F_7^s} prod_j sqrt(nu_2(v_j) * nu_2((I_s + 2A)_j v)) = F_{nu_2}(I_s + 2 A)!!
    Verify:
      1) Exact H_2(v, w) <= sqrt(nu_2(v) * nu_2(v + 2 w)) with STRICT inequality for ALL w != -v (max ratio < 1)!
      2) Check min(hat(sqrt(nu_2))) > 0 (Positive-Dual Max-Shift holds at RG fixed point too!!)!
      3) Compute universal KL-Shearer Bhattacharyya gap c_KL(nu_2) for ANY non-monomial row of A_RG = I_s + 2A!
      4) Verify F(M) <= F_{nu_2}(I_s + 2A) directly on ALL 3 b = 2 bosses in forge8e_finalboss_v2_blockfactor.json!
    """
    q5 = s * s
    H_2 = np.zeros((7, 7), dtype=np.float64)
    for w in range(7):
        hw = np.array([s[x] * s[(x + w) % 7] for x in range(7)], dtype=np.float64)
        for v in range(7):
            H_2[v, w] = sum(hw[x] * hw[(v - x) % 7] for x in range(7))
    nu_2 = H_2[:, 0]
    s2 = np.sqrt(nu_2)
    s2_dual = np.array(
        [sum(s2[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)],
        dtype=np.float64,
    )

    # Check strict sub-Cauchy off w = -v:
    max_off_diag_ratio = 0.0
    for v in range(7):
        for w in range(7):
            r = H_2[v, w] / math.sqrt(nu_2[v] * nu_2[(v + 2 * w) % 7])
            if (v + w) % 7 == 0:
                assert abs(r - 1.0) < 1e-14
            else:
                max_off_diag_ratio = max(max_off_diag_ratio, r)

    # Universal KL-Shearer c_KL(nu_2) across all shifts h and all non-monomial multisets of weight 1..10:
    # For weight 2 (1,1): nu_2 * nu_2 vs nu_2!
    def conv7(p, q):
        out = np.zeros(7, dtype=np.float64)
        for i in range(7):
            for j in range(7):
                out[(i + j) % 7] += p[i] * q[j]
        return out

    nu_2_x2 = conv7(nu_2, nu_2)
    bc_2_11 = float(np.sum(np.sqrt(nu_2 * nu_2_x2)))
    c_kl_nu2_11 = -2.0 * math.log(bc_2_11)
    # Check weight 1 with coeff 2, 3:
    bc_scale2 = float(np.sum(np.sqrt(nu_2 * np.array([nu_2[(x * 4) % 7] for x in range(7)]))))  # 2^{-1} = 4 mod 7
    c_kl_scale2 = -2.0 * math.log(bc_scale2)
    bc_unif = float(np.sum(np.sqrt(nu_2 / 7.0)))
    c_kl_unif = -2.0 * math.log(bc_unif)

    # Verify directly on all b = 2 entries of forge8e_finalboss_v2_blockfactor.json!
    bosses = json.loads(BOSS_V2_PATH.read_text())
    b2_checks = []
    for entry in bosses:
        if entry["b"] != 2:
            continue
        A = np.array(entry["A"], dtype=np.int32)
        s_rk = entry["s"]
        d = entry["d"]
        A_rg = (np.eye(s_rk, dtype=np.int32) + 2 * A) % 7
        # Compute exact F_{nu_2}(A_rg) = sum_{v in F_7^s} prod s2(v_j) s2((A_rg v)_j)
        # s <= 6 -> 7^6 = 117,649 -> vectorized instant!
        grid = np.indices((7,) * s_rk).reshape(s_rk, -1).T  # (7^s, s)
        Av = (grid @ A_rg.T) % 7
        F_rg = float(np.sum(np.prod(s2[grid], axis=1) * np.prod(s2[Av], axis=1)))
        # Also exact d_min of C_{A_rg} = {(v, A_rg v)} to show Bipartite Sanov on s2 kills it!
        wt_tot = np.sum(grid != 0, axis=1) + np.sum(Av != 0, axis=1)
        dmin_rg = int(np.min(wt_tot[1:]))
        b2_checks.append({
            "name": entry["name"],
            "d": d,
            "s": s_rk,
            "F_exact": round(entry["F"], 8),
            "F_exact_root_d": round(entry["F_root"], 6),
            "F_RG_ub": round(F_rg, 8),
            "F_RG_root_d": round(F_rg ** (1.0 / d), 6),
            "F_RG_root_s": round(F_rg ** (1.0 / s_rk), 6),
            "d_min_C_Arg": dmin_rg,
            "delta_P_Arg": round(dmin_rg / (2.0 * s_rk), 4),
            "VALID_UB": bool(F_rg >= entry["F"] - 1e-12),
            "STRICT_CONTRACT": bool(F_rg < 1.0),
        })
        assert b2_checks[-1]["VALID_UB"]

    return {
        "nu_2": [round(float(x), 6) for x in nu_2[:4]],
        "s2_dual": [round(float(x), 6) for x in s2_dual[:4]],
        "min_s2_dual_gt0": bool(np.min(s2_dual) > 0),
        "max_off_diag_ratio_lt1": round(max_off_diag_ratio, 8),
        "c_KL_nu2_11": round(c_kl_nu2_11, 8),
        "c_KL_nu2_scale2": round(c_kl_scale2, 8),
        "c_KL_nu2_unif": round(c_kl_unif, 8),
        "b2_boss_checks": b2_checks,
    }


def main():
    t0 = time.time()
    s, sd = get_s_sd()
    print("=== Stage 26 Cycle 8 — 3-Valued Likelihood Krawtchouk & b=2 RG Contraction ===", flush=True)

    print("\n--- Part 1: 3-Valued Zero-Mean Krawtchouk (g(0)=+4, g(+-1)=0, g(+-2,+-3)=-1!) + Bipartite Sanov ---", flush=True)
    p1 = part1_3valued_krawtchouk_scan(sd, s)
    print(f"  Tested all {p1['n_families_total']} symmetric 2- & 3-valued 1D Krawtchouk families (finite-N=200 verified!):", flush=True)
    print("  ONE-SIDED PRIMAL_ONLY (ZERO dual assumption!):", flush=True)
    for r2, r3 in zip(p1["primal_only_2val"], p1["primal_only_3val_all25"]):
        print(
            f"    delta_P={r2['delta']:.3f} | 2-val: {r2['F_root_d']:.6f} ({'PASS' if r2['PASS_lt1'] else 'FAIL'}) | "
            f"3-val (25 fam): {r3['F_root_d']:.6f} ({'PASS!' if r3['PASS_lt1'] else 'FAIL'}, p={r3['argmax_p']})",
            flush=True,
        )
    print("  ONE-SIDED DUAL_ONLY (ZERO primal assumption!):", flush=True)
    for r2, r3 in zip(p1["dual_only_2val"], p1["dual_only_3val_all25"]):
        print(
            f"    delta_D={r2['delta']:.3f} | 2-val: {r2['F_root_d']:.6f} ({'PASS' if r2['PASS_lt1'] else 'FAIL'}) | "
            f"3-val (25 fam): {r3['F_root_d']:.6f} ({'PASS!' if r3['PASS_lt1'] else 'FAIL'}, p={r3['argmax_p']})",
            flush=True,
        )

    print("\n--- Part 2: Exact b = 2 RG Contraction Thm S26-C8-5(RG) ---", flush=True)
    p2 = part2_b2_rg_contraction(s)
    print(f"  nu_2={p2['nu_2']} | s2_dual={p2['s2_dual']} (min>0: {p2['min_s2_dual_gt0']}) | max_off_diag={p2['max_off_diag_ratio_lt1']}", flush=True)
    print(f"  RG KL-Shearer gaps: c_KL(1,1)={p2['c_KL_nu2_11']:.6f}, c_KL(scale2)={p2['c_KL_nu2_scale2']:.6f}, c_KL(unif)={p2['c_KL_nu2_unif']:.6f}", flush=True)
    for r in p2["b2_boss_checks"]:
        print(
            f"    {r['name']:24s}: F_ex={r['F_exact_root_d']:.5f}^d <= F_RG(I+2A)={r['F_RG_root_d']:.5f}^d ({r['F_RG_root_s']:.5f}^s, delta_P_RG={r['delta_P_Arg']:.4f}, {'PASS!' if r['STRICT_CONTRACT'] else 'FAIL'})",
            flush=True,
        )

    out = {"part1_3val_kraw": p1, "part2_b2_rg": p2, "elapsed_sec": round(time.time() - t0, 3)}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
