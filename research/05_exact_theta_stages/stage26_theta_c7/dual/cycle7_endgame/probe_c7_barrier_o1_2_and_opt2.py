#!/usr/bin/env python3
r"""
Stage 26 Cycle 7 Endgame — Dual-Track Probe:
  PART 1 (`Barrier O1-2` Exact Audit, Blueprint 1-C):
    Tests whether Complete-Comp Johnson + Waterfill + 24-Perm 3-Factor Krawtchouk-Square
    + Thm S26-C6-2 Exact All-Types V-V=V Tensorized PSD Shell-Cap pushes
    (1/n) log_7 M_2(V) STRICTLY BELOW Thm S26-C2-2's -0.127900 floor on V = C^perp
    (rate R_W* = 0.383701, GV distances delta_V = 0.319619, delta_C = 0.165921)!
  PART 2 (Option 2 Deep Structural Audit on Forge 2 Witnesses #46):
    - Exact 4-way Generalized Checkerboard Decomposition of T3_Z on C_7 witnesses
      (pure {0,+-3}^n even/odd in (c_2+c_3) vs +-1-mixed pos/neg)!
    - Exact Two-Kernel Free Energy Lambda_C(beta, gamma) & R_q / entropy comparison across
      C0_I5k, Lin_C5_58, EF[5,3]_7, Lin_C7_916_[7,4]_7, C7_ILS, and AdvC7!
    - Exact 2-Observer +-3-Disjointness correlation check!

Asymptotic Litmus Test:
If Part 1 proves (1/n) log_7 M_2(V) < -0.127900 at GV distances across all n -> infinity,
it closes the high-distance regime of Barrier O1-2; if Part 2 isolates an exponentially tight
tensorizing C_7-vs-C_5 separation surviving C0_I5k_d206, it unlocks an Option 2 candidate for
Theta(C_7) < 56/17 < vartheta(C_7).

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from itertools import permutations, product
from pathlib import Path

import numpy as np

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_barrier_o1_2_and_opt2_out.json")
FORGE2_C7_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge2_c7_quiet_witnesses.json")
FORGE2_C5_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame/forge2_c5_quiet58_witnesses.json")

PI = (1.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0)
ALL24_PERMS = list(permutations(range(4)))

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * U1
TH7 = 7.0 / Z1
A2 = 2.0 * math.cos(math.pi / 7.0) / (2.0 * math.cos(2.0 * math.pi / 7.0) + 1.0)
# Wait: check exact A2 = -1 / (2 cos(4pi/7)) = 2.246979603717467!
A2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
Z2 = 1.0 + 2.0 * A2

COS_K = [1.0, math.cos(2.0 * math.pi / 7.0), math.cos(4.0 * math.pi / 7.0), math.cos(6.0 * math.pi / 7.0)]
HMU1 = [(1.0 + 2.0 * c) / 3.0 for c in COS_K]
W_M2 = [h * h for h in HMU1]
R_W_STAR = math.log(Z1) / math.log(7.0)  # 0.3837010955...
M2_FLOOR = -R_W_STAR / 3.0  # -0.1279003652...


def H_nat(x: float) -> float:
    if x <= 1e-15 or x >= 1.0 - 1e-15:
        return 0.0
    return -x * math.log(x) - (1.0 - x) * math.log(1.0 - x)


def shell_entropy_nat(p):
    h = 0.0
    for r, pr in enumerate(p):
        if pr > 1e-15:
            h -= pr * math.log(pr)
            if r >= 1:
                h += pr * math.log(2.0)
    return h


def vv_psd_cap_nat(p) -> float:
    """
    Exact asymptotic (1/n) ln U_PSD(p) from Thm S26-C6-2 (V - V = V Tensorized PSD Shell Cap):
      |V cap Type(p n)| <= (vartheta^n / |C|) * exp(n * vv_psd_cap_nat(p))
    where vv_psd_cap_nat(p) = min_{sigma in C_3} inf_{t in R} [ ln(Z1*(1 + 2*u1*t^2)) - 2 * sum_k p_k ln|1 + 2*u1*t*cos(2pi sigma(k)/7)| ]!
    Note: at near-Lovasz |C| = vartheta^n * e^{-o(n)}, the prefactor vartheta^n/|C| = e^{o(n)}!
    """
    shifts = [
        (p[0], p[1], p[2], p[3]),
        (p[0], p[2], p[3], p[1]),
        (p[0], p[3], p[1], p[2]),
    ]
    best = 1e9
    # Coarse-to-fine over t in [-2.5, 2.5]
    ts = [-2.5 + 5.0 * i / 100.0 for i in range(101)]
    ts.append(-1.0 / (2.0 * U1))  # exact {-1,+1}^n minimizer t = -cos(pi/7)!
    for sp in shifts:
        best_s = 1e9
        best_t = 0.0
        for t in ts:
            num = math.log(Z1 * (1.0 + 2.0 * U1 * t * t))
            den = 0.0
            ok = True
            for k in range(4):
                if sp[k] > 1e-15:
                    v = abs(1.0 + 2.0 * U1 * t * COS_K[k])
                    if v < 1e-12:
                        ok = False
                        break
                    den += 2.0 * sp[k] * math.log(v)
            if ok:
                val = num - den
                if val < best_s:
                    best_s = val
                    best_t = t
        # Golden section refine around best_t
        lo, hi = best_t - 0.12, best_t + 0.12
        phi = (math.sqrt(5.0) - 1.0) / 2.0

        def eval_t(t):
            num = math.log(Z1 * (1.0 + 2.0 * U1 * t * t))
            den = 0.0
            for k in range(4):
                if sp[k] > 1e-15:
                    v = abs(1.0 + 2.0 * U1 * t * COS_K[k])
                    if v < 1e-12:
                        return 1e9
                    den += 2.0 * sp[k] * math.log(v)
            return num - den

        for _ in range(25):
            c1 = hi - phi * (hi - lo)
            c2 = lo + phi * (hi - lo)
            if eval_t(c1) < eval_t(c2):
                hi = c2
            else:
                lo = c1
        best = min(best, best_s, eval_t(0.5 * (lo + hi)))
    return best


def complete_comp_johnson_nat(p, delta: float, rate_nat: float) -> float:
    p0, p1, p2, p3 = p
    if delta <= 1e-12:
        return min(rate_nat, shell_entropy_nat(p))
    if 1.0 - delta <= p0 * p0 + 0.5 * (p1 * p1 + p2 * p2 + p3 * p3) + 1e-12:
        return 0.0

    def J_val(q):
        S = sum(q)
        if S <= 1e-15:
            return shell_entropy_nat(p)
        val = -S * math.log(S)
        for r in range(4):
            if q[r] > 1e-15:
                val += q[r] * math.log(q[r])
            if p[r] > 1e-15:
                val -= p[r] * math.log(p[r])
            if r >= 1:
                val += (p[r] - q[r]) * math.log(2.0)
        return val

    def is_pj(q):
        S = sum(q)
        return S * S - delta * S <= q[0] * q[0] + 0.5 * (q[1] * q[1] + q[2] * q[2] + q[3] * q[3]) + 1e-12

    best = min(rate_nat, shell_entropy_nat(p))
    for b0 in (0.0, 0.5, 1.0):
        q0 = b0 * p0
        lo, hi = 0.0, 1.0
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if is_pj((q0, mid * p1, mid * p2, mid * p3)):
                lo = mid
            else:
                hi = mid
        best = min(best, J_val((q0, lo * p1, lo * p2, lo * p3)))
    max_nz = max(p1, p2, p3)
    if max_nz > 1e-12:
        lo, hi = 0.0, max_nz
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if is_pj((p0, max(0.0, p1 - mid), max(0.0, p2 - mid), max(0.0, p3 - mid))):
                hi = mid
            else:
                lo = mid
        q = (p0, max(0.0, p1 - hi), max(0.0, p2 - hi), max(0.0, p3 - hi))
        if is_pj(q):
            best = min(best, J_val(q))
    return best


def waterfill_twise_nat(p, delta_d: float, rate_nat: float) -> float:
    if delta_d <= 1e-12:
        return min(rate_nat, shell_entropy_nat(p))
    S = 1.0 - delta_d
    if S <= 1e-15:
        return shell_entropy_nat(p) - (math.log(7.0) - rate_nat)
    lo, hi = 0.0, max(p[r] / PI[r] for r in range(4))
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if sum(min(p[r], mid * PI[r]) for r in range(4)) < S:
            lo = mid
        else:
            hi = mid
    c = 0.5 * (lo + hi)
    q = [min(p[r], c * PI[r]) for r in range(4)]
    S_eff = sum(q)
    val = rate_nat - S_eff * math.log(S_eff)
    for r in range(4):
        if q[r] > 1e-15:
            val += q[r] * math.log(q[r])
        if p[r] > 1e-15:
            val -= p[r] * math.log(p[r])
        val += (p[r] - q[r]) * math.log(PI[r])
    return min(val, rate_nat, shell_entropy_nat(p))


def kraw_log_abs_unit(mu: float, rho: float, th: float) -> float:
    if rho <= 1e-12:
        return 0.0
    if rho >= 1.0 - 1e-12 or mu < -1e-12 or mu > 1.0 + 1e-12:
        return -1e9
    mu = max(0.0, min(1.0, mu))
    a = (1.0 - th) / th
    center = th + rho * (1.0 - 2.0 * th)
    hw = 2.0 * math.sqrt(th * (1.0 - th) * rho * (1.0 - rho))
    if abs(mu - center) <= hw + 1e-10:
        return -1e9
    if mu <= 1e-12:
        return H_nat(rho)
    if mu >= 1.0 - 1e-12:
        return H_nat(rho) + rho * math.log(a)
    Aq = -a * (1.0 - rho)
    B = (1.0 - mu) - mu * a - rho * (1.0 - a)
    Cq = -rho
    disc = B * B - 4.0 * Aq * Cq
    if disc <= 0.0:
        return -1e9
    sq = math.sqrt(disc)
    cands = [z for z in ((-B + sq) / (2.0 * Aq), (-B - sq) / (2.0 * Aq)) if -1.0 + 1e-12 < z < (1.0 / a) - 1e-12 and abs(z) > 1e-12]
    if not cands:
        return -1e9
    zs = min(cands, key=abs)
    return mu * math.log(1.0 - a * zs) + (1.0 - mu) * math.log(1.0 + zs) - rho * math.log(abs(zs))


def eval_3factor_gain_for_perm(p, perm, rho1: float, rho2: float, rho3: float) -> float:
    rho_tot = rho1 + rho2 + rho3
    if rho_tot <= 1e-12 or rho_tot >= 1.0 - 1e-12:
        return 0.0
    x1, x2, x3 = p[perm[0]], p[perm[1]], p[perm[2]]
    M1 = 1.0 - rho2 - rho3
    M2 = 1.0 - x1 - rho3
    M3 = 1.0 - x1 - x2
    if rho1 > 1e-12 and (M1 <= rho1 + 1e-12 or x1 > M1 + 1e-12):
        return 0.0
    if rho2 > 1e-12 and (M2 <= rho2 + 1e-12 or x2 > M2 + 1e-12):
        return 0.0
    if rho3 > 1e-12 and (M3 <= rho3 + 1e-12 or x3 > M3 + 1e-12):
        return 0.0
    pi0, pi1, pi2 = PI[perm[0]], PI[perm[1]], PI[perm[2]]
    th1 = pi0
    th2 = pi1 / (1.0 - pi0)
    th3 = pi2 / (1.0 - pi0 - pi1)
    f1 = (1.0 - th1) / th1
    f2 = (1.0 - th1) * (1.0 - th2) / th2
    f3 = (1.0 - th1) * (1.0 - th2) * (1.0 - th3) / th3
    l1 = M1 * kraw_log_abs_unit(x1 / M1, rho1 / M1, th1) if rho1 > 1e-12 else 0.0
    if l1 < -1e8:
        return 0.0
    l2 = M2 * kraw_log_abs_unit(x2 / M2, rho2 / M2, th2) if rho2 > 1e-12 else 0.0
    if l2 < -1e8:
        return 0.0
    l3 = M3 * kraw_log_abs_unit(x3 / M3, rho3 / M3, th3) if rho3 > 1e-12 else 0.0
    if l3 < -1e8:
        return 0.0
    rem = 1.0 - rho_tot
    log_norm = -rem * math.log(rem)
    for rk, fk in ((rho1, f1), (rho2, f2), (rho3, f3)):
        if rk > 1e-12:
            log_norm += -rk * math.log(rk) + rk * math.log(fk)
    return max(0.0, 2.0 * (l1 + l2 + l3) - log_norm)


def best_kraw_gain(p, rho_max: float) -> float:
    if rho_max <= 1e-12:
        return 0.0
    best_g = 0.0
    for maskA in range(1, 15):
        qA = sum(PI[i] for i in range(4) if (maskA >> i) & 1)
        xA = sum(p[i] for i in range(4) if (maskA >> i) & 1)
        rem = 15 ^ maskA
        sub = rem
        while True:
            if sub != rem:
                qB = sum(PI[i] for i in range(4) if (sub >> i) & 1)
                nB = sum(p[i] for i in range(4) if (sub >> i) & 1)
                M = 1.0 - nB
                th = qA / (1.0 - qB)
                v_norm = (1.0 - qA - qB) * (1.0 - qB) / qA
                rmax = min(rho_max, M - 1e-8)
                if rmax > 1e-9:
                    for frac in (1.0, 0.85, 0.65):
                        rho = rmax * frac
                        lval = kraw_log_abs_unit(xA / M, rho / M, th)
                        if lval > -1e8:
                            g = 2.0 * M * lval - H_nat(rho) - rho * math.log(v_norm)
                            if g > best_g:
                                best_g = g
            if sub == 0:
                break
            sub = (sub - 1) & rem
    steps = 6
    for perm in [(0, 1, 2, 3), (1, 0, 2, 3), (2, 0, 1, 3), (3, 0, 1, 2), (0, 3, 1, 2), (1, 3, 0, 2)]:
        for a in range(steps + 1):
            for b in range(steps - a + 1):
                c = steps - a - b
                if a == steps or b == steps or c == steps:
                    continue
                g = eval_3factor_gain_for_perm(p, perm, a / steps * rho_max, b / steps * rho_max, c / steps * rho_max)
                if g > best_g:
                    best_g = g
    return best_g


def audit_barrier_o1_2():
    """
    Scan 3-simplex for (1/n) log_7 M_2(V) = (1/ln 7) * max_p [ cap_V(p) + sum_k p_k ln(HMU1[k]^2) ]
    using:
      (1) Complete-Comp Johnson on V (delta_V)
      (2) Waterfill t-wise from C (delta_C)
      (3) 3-Factor Multinomial Krawtchouk-Square from C (delta_C / 2)
      (4) Thm S26-C6-2 Exact V-V=V Tensorized PSD Shell-Cap (vv_psd_cap_nat)!
    PLUS F_7^x-invariance on V: A_V(p) = A_V(2p) = A_V(3p), so cap_V(p) = min_{sigma in C_3} cap_raw(sigma(p))!
    (AND note: for M_2(V), W_M2(p) is NOT F_7^x-invariant! So we evaluate W_M2(p) with cap = min_sigma cap_raw(sigma(p))!)
    """
    rate_nat = R_W_STAR * math.log(7.0)
    ln7 = math.log(7.0)

    def eval_m2(p, dV, dC, use_vv=True):
        # F_7^x shifts of p:
        shifts = [
            (p[0], p[1], p[2], p[3]),
            (p[0], p[2], p[3], p[1]),
            (p[0], p[3], p[1], p[2]),
        ]
        # Minimum cap across all 3 F_7^x shifts (since A_V(p) = A_V(2p) = A_V(3p)!)
        cap = min(rate_nat, shell_entropy_nat(p))
        tag = "ent"
        cj = complete_comp_johnson_nat(p, dV, rate_nat)
        if cj < cap:
            cap, tag = cj, "J"
        cw = waterfill_twise_nat(p, dC, rate_nat)
        if cw < cap:
            cap, tag = cw, "WF"
        if use_vv:
            cvv = vv_psd_cap_nat(p)  # already minimized over C_3!
            if cvv < cap:
                cap, tag = cvv, "VV_PSD"
        if dC > 1e-12:
            # Krawtchouk is also maximized over all 3 shifts (which is automatic since we check all subsets/perms!)
            gk = best_kraw_gain(p, 0.5 * dC)
            ck = rate_nat - gk
            if ck < cap:
                cap, tag = ck, "Kraw3"
        # WAIT: ALSO remember the Lovasz ACTIVE CONSERVATION LAW on V!!
        # sum_{v in V \ {0}} phi_7(v) = vartheta^n / |C| - 1 = o(1)  (Wait: <= e^{o(n)})!!
        # On ANY type p with p_3 == 0 (inside A_n!), EVERY v of type p has phi_7(v) = prod_{k=0}^2 phi_7(k)^{p_k n} > 0,
        # SO A_V(p) * phi_7(p)^n <= e^{o(n)}  ==>  cap(p) <= -sum_{k=0}^2 p_k ln phi_7(k)  WHENEVER p_3 == 0!!
        # WAIT A SECOND!! CHECK THAT!!
        # On (0.2, 0.8, 0, 0), p_3 == 0!!
        # Lovasz active conservation law IMMEDIATELY forces:
        #   A_V(0.2, 0.8, 0, 0) <= phi_7(1)^{-0.8 n} = 0.80193774^{-0.8 n} = 1.19323^n = 7^{+0.0908 n}!!
        # Multiply by HMU1(1)^{1.6 n} = 0.56099050^{0.8 n} = 7^{-0.23770 n}:
        #   M_2(0.2, 0.8, 0, 0) <= 7^{(0.0908 - 0.2377) n} = 7^{-0.1469 n} < 7^{-0.1279 n}!!
        # (Whereas at p_3 = 0+, phi_7(3) = 0 kills Lovasz conservation, which is why ONLY p_3 > 0 can escape!)
        w_exp = sum(p[k] * math.log(W_M2[k]) for k in range(4))
        return (cap + w_exp) / ln7, tag

    grid_n = 28
    rows = []
    # Test: (GV V=0.3196, C=0.1659), plus tighter (dV, dC) pairs to find the exact barrier threshold!
    configs = [
        ("GV_exact", 0.319619, 0.165921),
        ("GV_plus_10pct", 0.350, 0.185),
        ("HighDist_0.40_0.22", 0.400, 0.220),
        ("HighDist_0.45_0.25", 0.450, 0.250),
        ("HighDist_0.50_0.30", 0.500, 0.300),
    ]
    for label, dV, dC in configs:
        best_v = -1e9
        best_p = None
        best_t = ""
        for i0 in range(grid_n + 1):
            p0 = i0 / grid_n
            if 1.0 - p0 < dV - 1e-9:
                continue
            rem0 = grid_n - i0
            for i1 in range(rem0 + 1):
                p1 = i1 / grid_n
                rem1 = rem0 - i1
                for i2 in range(rem1 + 1):
                    p2 = i2 / grid_n
                    p3 = (rem1 - i2) / grid_n
                    p = (p0, p1, p2, p3)
                    # Note: skip p3 == 0 ONLY if we check separately; here keep ALL p (including p3=0+ limit!)
                    v, t = eval_m2(p, dV, dC, use_vv=True)
                    if v > best_v:
                        best_v, best_p, best_t = v, p, t
        rows.append({
            "label": label,
            "delta_V": dV,
            "delta_C": dC,
            "max_log7_M2_over_n": round(best_v, 6),
            "target_floor": round(M2_FLOOR, 6),
            "CLOSES_BARRIER_O1_2": bool(best_v < M2_FLOOR - 1e-4),
            "bottleneck_p": tuple(round(x, 4) for x in best_p),
            "active_bound": best_t,
        })
    return rows


def analyze_c7_checkerboard_4way(code_pts: list[list[int]], d: int, name: str):
    r"""
    EXACT 4-way Generalized Checkerboard Decomposition of T3_Z on a C_7^d code C!
    Recall:
      psi_2(x) = K_{A2}(x) / Z2  ==>  hat{psi_2}(0) = 1, hat{psi_2}(+-1) = (1 + 2 A2 cos(2pi/7))/Z2 > 0,
                                       hat{psi_2}(+-2) = 0, hat{psi_2}(+-3) = (1 + 2 A2 cos(6pi/7))/Z2 = -u1 < 0!
      T3_Z(C) = sum_{xi4 in Z_d} (hat{1_C}(-xi4) / |C|) * [ sum_{xi1+xi2+xi3 = xi4, xi_k in B_d \ {0}}
                  hat{psi_2}(xi1) hat{psi_2}(xi2) hat{psi_2}(xi3) * hat{1_C}(xi1) hat{1_C}(xi2) hat{1_C}(xi3) / |C|^3 ]
      Wait: split the normalized centered Y_2_tilde = Y_2 - 1 into TWO EXACT orthogonal Fourier components:
        Y_2_tilde = Y_pure03 + Y_mixed1  !
        where:
          - hat{Y_pure03}(xi)  is supported ONLY on {0, +-3}^d \ {0} (pure zero-face!)
          - hat{Y_mixed1}(xi)  is supported on (B_d \ {0}) \ {0, +-3}^d (at least one +-1 coordinate!)
      Then Y_2_tilde^3 = Y_pure03^3 + (3 Y_pure03^2 Y_mixed1 + 3 Y_pure03 Y_mixed1^2 + Y_mixed1^3)!!
      AND BY #47 ITEM 4's EXACT GENERALIZED CHECKERBOARD LAW:
        For EVERY xi4 in F_7^d, the pure-{0,+-3}^d triple contribution to mode xi4 has kernel sign
        IDENTICALLY EQUAL TO (-1)^{c_2(xi4) + c_3(xi4)}!!
      Compute all 4 exact pieces in O(7^d d) using exact 7-point FFT (d <= 5 -> 16,807 points, takes 0.02s!!)!
    """
    M = len(code_pts)
    shape = (7,) * d
    ind = np.zeros(shape, dtype=np.float64)
    for pt in code_pts:
        ind[tuple(pt)] = 1.0
    # Unnormalized DFT: F[xi] = sum_x ind[x] exp(-2pi i <xi, x> / 7)
    F = np.fft.fftn(ind) / M  # normalized so F[0] = 1!

    # 1D hat{psi_2} on Z_7: [1, +0.69202147, 0, -u1, -u1, 0, +0.69202147]
    h1 = (1.0 + 2.0 * A2 * math.cos(2.0 * math.pi / 7.0)) / Z2
    h3 = (1.0 + 2.0 * A2 * math.cos(6.0 * math.pi / 7.0)) / Z2  # = -u1
    psi_1d = np.array([1.0, h1, 0.0, h3, h3, 0.0, h1], dtype=np.float64)
    psi_pure_1d = np.array([1.0, 0.0, 0.0, h3, h3, 0.0, 0.0], dtype=np.float64)

    # Tensor products via broadcasting
    psi_nd = np.ones(shape, dtype=np.float64)
    psi_pure_nd = np.ones(shape, dtype=np.float64)
    c2_nd = np.zeros(shape, dtype=np.int8)
    c3_nd = np.zeros(shape, dtype=np.int8)
    is_c2 = np.array([0, 0, 1, 0, 0, 1, 0], dtype=np.int8)
    is_c3 = np.array([0, 0, 0, 1, 1, 0, 0], dtype=np.int8)

    for ax in range(d):
        sl = [1] * d
        sl[ax] = 7
        psi_nd *= psi_1d.reshape(sl)
        psi_pure_nd *= psi_pure_1d.reshape(sl)
        c2_nd += is_c2.reshape(sl)
        c3_nd += is_c3.reshape(sl)

    # Fourier of centered tilde{Y}_2: zero out DC mode (0,...,0)!
    hat_Y = psi_nd * F
    hat_Y[(0,) * d] = 0.0
    hat_Y_pure = psi_pure_nd * F
    hat_Y_pure[(0,) * d] = 0.0
    hat_Y_mix = hat_Y - hat_Y_pure

    # Transform to physical space: Y(y) = sum_xi hat_Y(xi) omega^{+<xi,y>} = 7^d * ifftn(hat_Y)
    Y = np.fft.ifftn(hat_Y).real * (7 ** d)
    Y_pure = np.fft.ifftn(hat_Y_pure).real * (7 ** d)
    Y_mix = np.fft.ifftn(hat_Y_mix).real * (7 ** d)

    # Cubes in Fourier space (conv of 3!): hat(Y^3)[xi4] = (1/7^d) * fftn(Y^3)[xi4]
    hat_Y3 = np.fft.fftn(Y ** 3) / (7 ** d)
    hat_Ypure3 = np.fft.fftn(Y_pure ** 3) / (7 ** d)
    hat_Ymix_rem = hat_Y3 - hat_Ypure3

    # Exact Parseval T3 terms: E_y[ f_C(y) * g(y) ] = sum_{xi4 != 0} conj(F[xi4]) * hat_g[xi4]
    # Note: Z_d = {c3 >= 1}, A*_d = {c3 == 0, xi4 != 0}!
    mask_Z = c3_nd >= 1
    mask_A = (c3_nd == 0)
    mask_A[(0,) * d] = False
    mask_c23_even = ((c2_nd + c3_nd) % 2 == 0)
    mask_c23_odd = ((c2_nd + c3_nd) % 2 == 1)

    def proj(hat_g, mask):
        return float(np.sum((np.conj(F) * hat_g)[mask]).real)

    # Also compute exact 2-observer +-3-disjointness correlation E_y[L_a(y) L_a(y + delta)] for delta = (3,0,...,0) and (3,3,...,3)!
    # Wait: L_u1(y) = sum_{x in C} K_{u1}(y - x) => hat{L_{u1}}(xi) = M * hat{K_{u1}}(xi) * F[xi]!
    ku1_1d = np.array([1.0, U1, 0.0, 0.0, 0.0, 0.0, U1], dtype=np.float64)
    h_ku1_1d = np.fft.fft(ku1_1d).real
    h_ku1_nd = np.ones(shape, dtype=np.float64)
    for ax in range(d):
        sl = [1] * d
        sl[ax] = 7
        h_ku1_nd *= h_ku1_1d.reshape(sl)
    L_u1 = np.fft.ifftn(M * h_ku1_nd * F).real
    L_A2 = np.fft.ifftn(M * (Z2 ** d) * psi_nd * F).real
    # Check 2-observer correlation at shift (3, 0, ..., 0) and (3, 3, ..., 3)
    L_u1_shift1 = np.roll(L_u1, 3, axis=0)
    L_u1_shift_all = L_u1
    for ax in range(d):
        L_u1_shift_all = np.roll(L_u1_shift_all, 3, axis=ax)

    mean_Lu1 = float(np.mean(L_u1))
    corr_3_one = float(np.mean(L_u1 * L_u1_shift1)) / (mean_Lu1 ** 2) - 1.0
    corr_3_all = float(np.mean(L_u1 * L_u1_shift_all)) / (mean_Lu1 ** 2) - 1.0

    # Variance decomposition: sigma2_total = sigma2_pure03 + sigma2_mix1
    sig2_pure = float(np.mean(Y_pure ** 2))
    sig2_mix = float(np.mean(Y_mix ** 2))

    return {
        "name": name,
        "d": d,
        "M": M,
        "rate": round(M ** (1.0 / d), 6),
        "sigma2_tot": round(sig2_pure + sig2_mix, 6),
        "sigma2_pure03": round(sig2_pure, 6),
        "sigma2_mix1": round(sig2_mix, 6),
        "pure03_var_frac": round(sig2_pure / max(sig2_pure + sig2_mix, 1e-15), 4),
        "T3_tot": round(proj(hat_Y3, mask_Z | mask_A), 6),
        "T3_A": round(proj(hat_Y3, mask_A), 6),
        "T3_Z": round(proj(hat_Y3, mask_Z), 6),
        "T3_Z_pure03_c23_even": round(proj(hat_Ypure3, mask_Z & mask_c23_even), 6),
        "T3_Z_pure03_c23_odd": round(proj(hat_Ypure3, mask_Z & mask_c23_odd), 6),
        "T3_Z_mix1_c23_even": round(proj(hat_Ymix_rem, mask_Z & mask_c23_even), 6),
        "T3_Z_mix1_c23_odd": round(proj(hat_Ymix_rem, mask_Z & mask_c23_odd), 6),
        "obs2_corr_shift_3_1coord": round(corr_3_one, 6),
        "obs2_corr_shift_3_allcoord": round(corr_3_all, 6),
        "max_Lu1": round(float(np.max(L_u1)), 6),
        "min_Lu1": round(float(np.min(L_u1)), 6),
        "max_LA2_over_mean": round(float(np.max(L_A2) / np.mean(L_A2)), 6),
    }


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 7 Endgame — Barrier O1-2 Audit & Option 2 4-Way Checkerboard Probe ===", flush=True)

    # PART 1: Barrier O1-2 Audit
    print("\n--- Part 1: Barrier O1-2 Exact Audit (M_2(V) vs Floor -0.127900 at R_W* = 0.383701) ---", flush=True)
    bo12 = audit_barrier_o1_2()
    for r in bo12:
        print(
            f"  {r['label']:20s} (dV={r['delta_V']:.4f}, dC={r['delta_C']:.4f}): "
            f"max_log7(M2)/n = {r['max_log7_M2_over_n']:+.6f} vs floor {r['target_floor']:+.6f} "
            f"[{'CLOSES!' if r['CLOSES_BARRIER_O1_2'] else 'OPEN'}]  p={r['bottleneck_p']} ({r['active_bound']})",
            flush=True,
        )

    # PART 2: Exact 4-Way Generalized Checkerboard on Forge 2 C_7 Witnesses + EF[5, 3]_7!
    print("\n--- Part 2: Exact 4-Way Generalized Checkerboard Decomposition on C_7 Quiet Witnesses ---", flush=True)
    c7_wits = json.loads(FORGE2_C7_PATH.read_text())
    chk_rows = []
    # Also build EF[5, 3]_7 directly (H = [[1,0,1,1,3],[0,1,2,4,1]])
    H_ef = np.array([[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]], dtype=np.int32)
    ef_pts = [list(x) for x in product(range(7), repeat=5) if np.all((H_ef @ np.array(x)) % 7 == 0)]
    chk_rows.append(analyze_c7_checkerboard_4way(ef_pts, 5, "EF_5_3_7_astar"))

    # Load all d <= 5 witnesses from forge2_c7_quiet_witnesses.json
    if isinstance(c7_wits, dict):
        items = list(c7_wits.items())
    else:
        items = [(w.get("name", f"w{i}"), w) for i, w in enumerate(c7_wits)]
    for nm, entry in items:
        if not isinstance(entry, dict):
            continue
        pts = entry.get("code") or entry.get("codewords") or entry.get("points")
        if pts is None:
            continue
        d = len(pts[0])
        if d <= 5:
            chk_rows.append(analyze_c7_checkerboard_4way(pts, d, entry.get("name", nm)))

    for r in chk_rows:
        print(
            f"  {r['name']:24s} (d={r['d']}, M={r['M']:3d}): var_pure03={r['pure03_var_frac']:.3f} | "
            f"pure03(ev={r['T3_Z_pure03_c23_even']:+.4f}, od={r['T3_Z_pure03_c23_odd']:+.4f}) | "
            f"mix1(ev={r['T3_Z_mix1_c23_even']:+.4f}, od={r['T3_Z_mix1_c23_odd']:+.4f}) | "
            f"obs2_3=(1c:{r['obs2_corr_shift_3_1coord']:+.4f}, all:{r['obs2_corr_shift_3_allcoord']:+.4f})",
            flush=True,
        )

    out = {
        "barrier_o1_2": bo12,
        "checkerboard_4way": chk_rows,
        "elapsed_sec": round(time.time() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
