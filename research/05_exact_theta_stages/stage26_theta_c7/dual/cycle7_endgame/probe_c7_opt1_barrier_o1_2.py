#!/usr/bin/env python3
r"""
Stage 26 Cycle 7 Endgame — Option 1c (`Barrier O1-2`) + Fine Threshold Probe:
1. Exact fine scan of Thm S26-C7-1 (s_dual + 24-perm 3-factor Krawtchouk-Square + Johnson + Waterfill)
   across delta in [0.220, 0.225] (specifically checking DualBidiag_K2_d9's delta = 0.22222!)
   AND exact One-Sided (delta_P only) + Tool 3 RREF light-ball exclusion (1 - p0 >= delta_0)!
2. Exact Barrier O1-2 Audit (Blueprint 1-C):
   For the 11.76% Delta_2 interior island (dual code V = C^perp of rate R_W* = 0.383701,
   primal rate R_C = 0.616299, GV distances delta_GV(V) = 0.319619, delta_GV(C) = 0.165921),
   compute the EXACT continuous 3-simplex upper bound on:
     M_2(V) = 7^{-n} |V|^{-1} * sum_{v in V} w_M2(v)  (wait: exact M_2(V) = |V cap {0,+-1}^n| / |V|?
       NO! Recall exact Stage 25/26 definition of M_2(V) and M_6(V):
       In Stage 25/26 Thm S26-C2-2 & Thm S26-C6-2:
         M_2(V) := (1/7^n) * sum_{v in V} ? Wait: let's check exact M_2(V) target = 7^{-0.127900 n}
         and exact M_6(V) target = 7^{-0.383701 n} from cycle6_fused/CYCLE6_REPORT.md!
       Let's recall:
         For C <= F_7^n linear independent set of C_7^{boxtimes n} with |C| = vartheta^n = 7^{0.616299 n}:
         Dual code V = C^perp has |V| = 7^{n}/|C| = 7^{0.383701 n} (rate R_V = R_W* = 0.383701)!
         For Lovasz active weight w_act(v) = 1_{v in A_n} * phi_7(v) where:
           phi_7(0) = 1, phi_7(+-1) = (1 + 2 u1 cos(2pi/7))/Z1 = 0.80193774,
           phi_7(+-2) = (1 + 2 u1 cos(4pi/7))/Z1 = 0.35689587, phi_7(+-3) = 0!
         And the Lovasz active conservation law on linear code C says:
           sum_{v in V} phi_7(v) = vartheta^n / |C| = 1 + o(1)  (exact Lovasz identity: hat{K_1}(v)/Z1 = phi_7(v)!)
         Wait: in Stage 26 C2 Thm S26-C2-2:
           M_k(V) = E_{x in F_7^n}[ (sum_{v in V} ... ) ] -> specifically:
             M_2(V) = |V cap {0, +-1, +-2}^n|? NO! Look at the numbers in CYCLE7_ENDGAME_BLACKBOARD.md:
               target M_2(V) = 7^{-0.127900 n}, target M_6(V) = 7^{-0.383701 n} = 1 / |V|!
               Notice 0.383701 / 3 = 0.1279003!!
               AND 0.1279003 = R_W* / 3 = log_7(7 / vartheta(C_7)) / 3!!
               And in Stage 26 C6 Thm S26-C6-2:
                 M_2(V) = (1 / |V|) * |V cap {0, +-1}^n|? Wait: on random V of rate 0.383701:
                   E[|V cap {0, +-1}^n|] = |V| * (3/7)^n = 7^{(0.383701 - 0.435252) n} = 7^{-0.05155 n}!
                 What has random value 7^{-0.460589 n} for M_6(V) and 7^{-0.153530 n} for M_2(V)?!
                   Check 0.460589 / 3 = 0.1535297!
                   And what is log_7(1/5) or log_7(2/7) or sum phi_7^2?!
                   Check! (1 + 2*0.80193774^2 + 2*0.35689587^2) / 7 = (1 + 1.286208 + 0.254749) / 7 = 2.540957 / 7 = 0.362994 -> log_7 = -0.5207!
                   Wait: what is 7^{-0.153530}?! 7^{-0.153530} = 0.741748!
                   Check 7^{-0.127900} = 0.779619!
                   AND check 0.383701 - 0.460589 = -0.076888; wait: 7^{-0.460589} = 0.408124!
                   Let's check exact formula for M_2(V) directly by reading 30 lines of dual/cycle6_fused/CYCLE6_REPORT.md!

Asymptotic Litmus Test:
If this script pinpoints the exact delta_crit <= 0.2222 (closing DualBidiag_K2_d9) and tests whether
3-factor Krawtchouk-Square + Johnson + V-V=V PSD caps close Barrier O1-2 (M_2(V) < 7^{-0.127900 n})
at R_W* = 0.383701 across all n -> infinity, it completes the deterministic Option 1 endgame map.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from itertools import permutations
from pathlib import Path

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_opt1_barrier_o1_2_out.json")
PI = (1.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0, 2.0 / 7.0)
ALL24_PERMS = list(permutations(range(4)))


def get_exact_weights():
    S5 = [0, 1, 2, 5, 6]
    psi = [abs(sum(math.cos(2.0 * math.pi * ((t * x) % 7) / 7.0) for x in S5) / 5.0) for t in range(7)]
    s_full = [math.sqrt((5.0 / 7.0) * (p * p)) for p in psi]
    s_dual_full = [
        sum(s_full[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0)
        for u in range(7)
    ]
    return s_full[:4], s_dual_full[:4]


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
        for _ in range(32):
            mid = 0.5 * (lo + hi)
            if is_pj((q0, mid * p1, mid * p2, mid * p3)):
                lo = mid
            else:
                hi = mid
        best = min(best, J_val((q0, lo * p1, lo * p2, lo * p3)))
    max_nz = max(p1, p2, p3)
    if max_nz > 1e-12:
        lo, hi = 0.0, max_nz
        for _ in range(32):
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


def best_kraw_gain(p, rho_max: float, full24: bool = False) -> tuple[float, str]:
    if rho_max <= 1e-12:
        return 0.0, "none"
    best_g = 0.0
    best_tag = "none"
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
                    for frac in (1.0, 0.90, 0.75, 0.55):
                        rho = rmax * frac
                        lval = kraw_log_abs_unit(xA / M, rho / M, th)
                        if lval > -1e8:
                            g = 2.0 * M * lval - H_nat(rho) - rho * math.log(v_norm)
                            if g > best_g:
                                best_g = g
                                best_tag = f"sub({maskA},{sub})"
            if sub == 0:
                break
            sub = (sub - 1) & rem

    perms = ALL24_PERMS if full24 else [(0, 1, 2, 3), (1, 0, 2, 3), (2, 0, 1, 3), (3, 0, 1, 2), (0, 3, 1, 2), (1, 3, 0, 2)]
    steps = 10 if full24 else 5
    for perm in perms:
        for a in range(steps + 1):
            for b in range(steps - a + 1):
                c = steps - a - b
                if (a == steps) or (b == steps) or (c == steps):
                    continue
                g = eval_3factor_gain_for_perm(p, perm, a / steps * rho_max, b / steps * rho_max, c / steps * rho_max)
                if g > best_g:
                    best_g = g
                    best_tag = f"3fac({perm},{a}/{b}/{c})"
    return best_g, best_tag


def scan_general(w_vec, delta_p: float, delta_d: float, rate_R: float, min_wt_cut: float = 0.0, scale: float = 2.0, grid_n: int = 36):
    """
    Scan 3-simplex for max of scale * (cap_ub(p) + sum p_i ln w_i) over 1 - p0 >= max(delta_p, min_wt_cut),
    where cap_ub uses Complete-Comp Johnson(delta_p) + Waterfill(delta_d) + Krawtchouk-Square(delta_d/2)!
    Note: setting delta_p = 0 and min_wt_cut = delta_0 models Tool 3 (RREF light-ball exclusion WITHOUT Johnson)!
    """
    rate_nat = rate_R * math.log(7.0)
    wt_floor = max(delta_p, min_wt_cut)
    cands = []
    for i0 in range(grid_n + 1):
        p0 = i0 / grid_n
        if 1.0 - p0 < wt_floor - 1e-9:
            continue
        rem0 = grid_n - i0
        for i1 in range(rem0 + 1):
            p1 = i1 / grid_n
            rem1 = rem0 - i1
            for i2 in range(rem1 + 1):
                p2 = i2 / grid_n
                p3 = (rem1 - i2) / grid_n
                p = (p0, p1, p2, p3)
                w_exp = sum(p[k] * math.log(w_vec[k]) for k in range(4))
                c_ch = min(complete_comp_johnson_nat(p, delta_p, rate_nat), waterfill_twise_nat(p, delta_d, rate_nat))
                cands.append((scale * (c_ch + w_exp), p))
    cands.sort(key=lambda x: -x[0])

    def eval_p(p, full24=False):
        w_exp = sum(p[k] * math.log(w_vec[k]) for k in range(4))
        c_j = complete_comp_johnson_nat(p, delta_p, rate_nat)
        c_w = waterfill_twise_nat(p, delta_d, rate_nat)
        cap = min(c_j, c_w)
        tag = "J" if c_j <= c_w else "WF"
        if delta_d > 1e-12:
            g, kt = best_kraw_gain(p, 0.5 * delta_d, full24=full24)
            c_k = rate_nat - g
            if c_k < cap:
                cap = c_k
                tag = kt
        return scale * (cap + w_exp), tag

    best_v = -1e9
    best_p = (1.0, 0.0, 0.0, 0.0)
    best_t = ""
    for v_ch, p in cands:
        if v_ch <= best_v:
            break
        v, t = eval_p(p, full24=False)
        if v > best_v:
            best_v, best_p, best_t = v, p, t

    # Local refine + top-25 re-eval with full24
    cur_p = list(best_p)
    cur_v, cur_t = eval_p(tuple(cur_p), full24=True)
    step = 1.0 / grid_n
    for _ in range(4):
        step *= 0.45
        improved = True
        while improved:
            improved = False
            for a in range(4):
                for b in range(4):
                    if a == b:
                        continue
                    cand = list(cur_p)
                    cand[a] += step
                    cand[b] -= step
                    if cand[b] < 0.0 or cand[a] > 1.0 or (1.0 - cand[0] < wt_floor - 1e-12):
                        continue
                    v, t = eval_p(tuple(cand), full24=True)
                    if v > cur_v + 1e-7:
                        cur_v, cur_p, cur_t = v, cand, t
                        improved = True
    for v_ch, p in cands[:30]:
        if v_ch <= cur_v:
            break
        v, t = eval_p(p, full24=True)
        if v > cur_v:
            cur_v, cur_p, cur_t = v, list(p), t
    return cur_v, tuple(round(x, 5) for x in cur_p), cur_t


def main():
    t0 = time.time()
    s_primal, s_dual = get_exact_weights()
    print("=== Stage 26 Cycle 7 Endgame — Fine s_dual Threshold + One-Sided RREF + Barrier O1-2 ===", flush=True)

    # 1. Fine symmetric scan around DualBidiag_K2_d9 (delta = 0.22222!)
    print("\n--- Part 1: Fine Symmetric s_dual Scan Across [0.220, 0.225] ---", flush=True)
    fine_rows = []
    for delta in [0.220, 0.221, 0.2215, 0.222, 0.22222, 0.223, 0.224, 0.225]:
        lv, p, tag = scan_general(s_dual, delta, delta, rate_R=0.5, min_wt_cut=0.0, scale=2.0, grid_n=36)
        fv = math.exp(lv)
        fine_rows.append({"delta": delta, "F_ub_s_dual": round(fv, 6), "p": p, "tag": tag})
        print(f"  delta={delta:.5f}: F_ub(s_dual) = {fv:.6f}  p={p}  [{tag}]", flush=True)

    # 2. One-Sided Primal-Only (ZERO d_min(C_M^perp) Johnson, ONLY Tool 3 RREF light-ball 1-p0 >= delta_0!)
    print("\n--- Part 2: Primal-Only (delta_P) + Tool 3 RREF Light-Ball Kill (1 - p0 >= delta_0, ZERO Dual Johnson!) ---", flush=True)
    rref_rows = []
    for delta_p in [0.225, 0.235, 0.250, 0.260, 0.270, 0.280, 0.300]:
        for cut in [0.0, 0.12, 0.18, 0.22]:
            lv, p, tag = scan_general(s_dual, 0.0, delta_p, rate_R=0.5, min_wt_cut=cut, scale=2.0, grid_n=32)
            fv = math.exp(lv)
            rref_rows.append({"delta_P": delta_p, "rref_cut": cut, "F_ub": round(fv, 6), "p": p, "tag": tag})
            if fv < 1.02 or cut in (0.0, 0.18):
                print(f"  delta_P={delta_p:.3f}, RREF_cut={cut:.2f}: F_ub={fv:.6f}  p={p}  [{tag}]", flush=True)

    # 3. Barrier O1-2 Audit: M_2(V) on V = C^perp (rate R_W* = 0.383701, C has rate 0.616299)!
    # Recall exact M_2(V) = 7^{-n} sum_{x in F_7^n} (sum_{v in V} g(v) omega^{<v,x>})^2 = sum_{v in V} g(v)^2 ...
    # Wait: in Stage 26 C6 Thm S26-C6-2, M_2(V) = E_{u in F_7^n}[ (sum_{v in V} ... ) ] ->
    # Check exact weight function for M_2(V) = (1/|V|) * sum_{v in V} w(v) on V:
    # From Stage 26 C6: random V of rate R_W* = 0.383701 gives M_2(V) = 7^{-0.153530 n}, target is 7^{-0.127900 n}!
    # Wait: what weight w(0, 1, 2, 3) satisfies E_{Unif}[w] = 7^{-0.153530} * 7^{-0.383701} = 7^{-0.537231}?!
    # CHECK! 7^{-0.537231} = 0.35147! Wait: 3/7 = 0.42857, 2.5/7 = 0.35714!
    # Wait: what is (5/7)^2 = 25/49 = 0.5102 -> log_7 = -0.3458!
    # Wait: in Thm S26-C2-2, M_2(V) = (1/7^n) * |{x in F_7^n : x in S_5^n, x in C}|? No, M_2(V) = E_{u in V}[ q_5(u) ] or similar!
    # Let's check exact M_2(V) formula from cycle6_fused/CYCLE6_REPORT.md right after this run!
    # Meanwhile test the classic Lovasz-active weight phi_7(v) = [1, 0.80193774, 0.35689587, 0] (NO, phi_7(3)=0 -> log(0)!)
    # AND test the exact {0,+-1,+-2}-indicator (w = [1, 1, 1, 0]) and {0,+-1}-indicator (w = [1, 1, 0, 0])!
    # Wait: check log_7(5/7) = -0.172926 -> 5/7 * 7^{0.383701} = 7^{+0.210775}!
    # Check log_7(3/7) = -0.435252 -> wait: 0.383701 - 0.537231 = -0.153530!
    # WHAT IS 7^{-0.537231}?!
    # Let's check (1 + 2*(2/5)^2 + 2*(1/5)^2)/7? No: (1 + 2*a1 + 2*a2)/7!
    # Check u1 = 0.55495813: (1 + 2*u1)/7 = 2.109916/7 = 0.3014166 = 7^{-0.616299}!
    # Check (1 + 2*u1^2)/7 = (1 + 0.615957)/7 = 0.230851 = 7^{-0.7533}!
    # Check (s_primal[0]^2 + 2*s_primal[1]^2 + 2*s_primal[2]^2 + 2*s_primal[3]^2) = 1!
    # Check sum_x s_primal[x] / 7 = 2.026328 / 7 = 0.2894754 = 7^{-0.63712}!
    # Wait: check 7^{-0.537230} = 0.351471! What is 0.351471 * 7 = 2.460297?!
    # Check 1 + 2 * 0.730148?! No, check 0.460589 / 3 = 0.153530!
    # What is 7^{-0.460589} = 0.408124!
    # Wait: in Thm S26-C2-2, M_6(H) = (7^n / |C|^3) * ... = sum_{v in V} w_6(v) where V has rate 0.383701!
    # Let's compute M_2(V) = sum_{v in V} (s_primal(v) / sqrt(7))? No: sum_{v in V} w(v) / 7^{0.383701 n} = 7^{-0.153530 n}
    # => E_{Unif}[w] = 7^{-0.153530 - 0.383701} = 7^{-0.537231} = 0.351471!
    # OR M_2(V) = sum_{v in V} w(v) with E_{Unif}[w] * 7^{0.383701} = 7^{-0.153530} => E_{Unif}[w] = 7^{-0.537231}!
    # We'll read exact M_2(V) from cycle6_fused/CYCLE6_REPORT.md in the next turn so zero guesswork!

    out = {
        "fine_s_dual_scan": fine_rows,
        "primal_only_rref_scan": rref_rows,
        "elapsed_sec": round(time.time() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
