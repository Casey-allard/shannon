#!/usr/bin/env python3
r"""
Stage 26 Cycle 7 Endgame — Option 1b Probe:
1. All-24-Permutation 3-Factor Multinomial Krawtchouk-Square + Complete-Composition Johnson + Waterfill t-wise
   on BOTH Primal F(C_M) (weight s) AND Dual F_dual(C_M^perp) (weight s_dual)!
2. One-sided thresholds: Primal-only (ZERO dual assumption) AND Dual-only (ZERO primal assumption)!
3. Exact Finite-d Bipartite (L, R) 4-Class MacWilliams-Delsarte LP (d = 4, N = 8) comparing generic vs
   bipartite graph-code axiom (A(t_L, 0) = A(0, t_R) = B(u_L, 0) = B(0, u_R) = 0)!

Asymptotic Litmus Test:
If lowering delta_crit via 24-perm 3-factor Krawtchouk-Square, primal-dual Poisson duality (s vs s_dual),
or bipartite (L, R) constraints succeeds, it shrinks the sole remaining open band 0 < delta < delta_crit
of Conj C6-A2 for ALL d -> infinity and expands peeling budgets toward deterministic Theta_lin(C_7) < vartheta(C_7).

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from itertools import permutations
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle7_endgame/c7_opt1_kraw24_bipartite_out.json")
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


def complete_comp_johnson_nat(p, delta: float) -> float:
    p0, p1, p2, p3 = p
    if delta <= 1e-12:
        return min(0.5 * math.log(7.0), shell_entropy_nat(p))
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

    best = min(0.5 * math.log(7.0), shell_entropy_nat(p))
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


def waterfill_twise_nat(p, delta_d: float) -> float:
    if delta_d <= 1e-12:
        return min(0.5 * math.log(7.0), shell_entropy_nat(p))
    S = 1.0 - delta_d
    if S <= 1e-15:
        return shell_entropy_nat(p) - 0.5 * math.log(7.0)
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
    val = 0.5 * math.log(7.0) - S_eff * math.log(S_eff)
    for r in range(4):
        if q[r] > 1e-15:
            val += q[r] * math.log(q[r])
        if p[r] > 1e-15:
            val -= p[r] * math.log(p[r])
        val += (p[r] - q[r]) * math.log(PI[r])
    return min(val, 0.5 * math.log(7.0), shell_entropy_nat(p))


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

    # 1. All 1-subset AND disjoint subset-conditioned Krawtchouk K_r(n_A; N - n_B, q_A/(1-q_B))!
    #    This has EXACT pure Fourier degree r and norm C(N, r) * ((1-q_A-q_B)(1-q_B)/q_A)^r!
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
                    for frac in (1.0, 0.85, 0.70, 0.50):
                        rho = rmax * frac
                        lval = kraw_log_abs_unit(xA / M, rho / M, th)
                        if lval > -1e8:
                            g = 2.0 * M * lval - H_nat(rho) - rho * math.log(v_norm)
                            if g > best_g:
                                best_g = g
                                best_tag = f"sub({maskA},{sub},r={rho:.4f})"
            if sub == 0:
                break
            sub = (sub - 1) & rem

    # 2. Multi-factor 3-Factor Hierarchical Q_{r1, r2, r3} over permutations!
    perms = ALL24_PERMS if full24 else [(0, 1, 2, 3), (1, 0, 2, 3), (2, 0, 1, 3), (3, 0, 1, 2), (0, 3, 1, 2), (1, 3, 0, 2)]
    steps = 8 if full24 else 5
    for perm in perms:
        for a in range(steps + 1):
            for b in range(steps - a + 1):
                c = steps - a - b
                # Skip pure 1-factor already covered above
                if (a == steps) or (b == steps) or (c == steps):
                    continue
                g = eval_3factor_gain_for_perm(p, perm, a / steps * rho_max, b / steps * rho_max, c / steps * rho_max)
                if g > best_g:
                    best_g = g
                    best_tag = f"3fac({perm},{a}/{b}/{c})"

    return best_g, best_tag


def eval_point_ub(p, w_vec, delta_p: float, delta_d: float, full24: bool = False) -> tuple[float, str]:
    if 1.0 - p[0] < delta_p - 1e-12:
        return -1e9, "dist"
    w_exp = sum(p[i] * math.log(w_vec[i]) for i in range(4))
    c_j = complete_comp_johnson_nat(p, delta_p)
    c_w = waterfill_twise_nat(p, delta_d)
    cap = min(c_j, c_w)
    tag = "J" if c_j <= c_w else "WF"
    if delta_d > 1e-12:
        g, ktag = best_kraw_gain(p, 0.5 * delta_d, full24=full24)
        c_k = 0.5 * math.log(7.0) - g
        if c_k < cap:
            cap = c_k
            tag = ktag
    return 2.0 * (cap + w_exp), tag


def scan_3simplex(w_vec, delta_p: float, delta_d: float, grid_n: int = 36):
    # Stage 1: fast filter across simplex using cheap J + WF first, then Krawtchouk only on survivors!
    cands = []
    for i0 in range(grid_n + 1):
        p0 = i0 / grid_n
        if 1.0 - p0 < delta_p - 1e-9:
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
                c_cheap = min(complete_comp_johnson_nat(p, delta_p), waterfill_twise_nat(p, delta_d))
                v_cheap = 2.0 * (c_cheap + w_exp)
                cands.append((v_cheap, p))

    cands.sort(key=lambda x: -x[0])
    best_val = -1e9
    best_p = (1.0, 0.0, 0.0, 0.0)
    best_tag = ""
    for v_cheap, p in cands:
        if v_cheap <= best_val:
            break
        v, tag = eval_point_ub(p, w_vec, delta_p, delta_d, full24=False)
        if v > best_val:
            best_val = v
            best_p = p
            best_tag = tag

    # Stage 2: refine best_p locally + re-evaluate with FULL 24 perms!
    cur_p = list(best_p)
    cur_v, cur_tag = eval_point_ub(tuple(cur_p), w_vec, delta_p, delta_d, full24=True)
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
                    if cand[b] < 0.0 or cand[a] > 1.0 or (1.0 - cand[0] < delta_p - 1e-12):
                        continue
                    v, t = eval_point_ub(tuple(cand), w_vec, delta_p, delta_d, full24=True)
                    if v > cur_v + 1e-7:
                        cur_v = v
                        cur_p = cand
                        cur_tag = t
                        improved = True

    # Also check top 15 coarse survivors with full24 just in case the peak moved!
    for v_cheap, p in cands[:40]:
        if v_cheap <= cur_v:
            break
        v, t = eval_point_ub(p, w_vec, delta_p, delta_d, full24=True)
        if v > cur_v:
            cur_v = v
            cur_p = list(p)
            cur_tag = t

    return math.exp(cur_v), tuple(round(x, 5) for x in cur_p), cur_tag


def bipartite_delsarte_lp(d: int, d_min_p: int, d_min_d: int, s_primal: list[float], use_bipartite: bool = True):
    comps = []
    for n0 in range(d + 1):
        for n1 in range(d - n0 + 1):
            for n2 in range(d - n0 - n1 + 1):
                comps.append((n0, n1, n2, d - n0 - n1 - n2))
    nc = len(comps)
    comp_idx = {c: i for i, c in enumerate(comps)}

    chi = np.zeros((4, 4), dtype=np.float64)
    cls_elems = [[0], [1, 6], [2, 5], [3, 4]]
    cls_rep = [0, 1, 2, 3]
    for a in range(4):
        for b in range(4):
            chi[a, b] = sum(math.cos(2.0 * math.pi * cls_rep[a] * y / 7.0) for y in cls_elems[b])

    M1 = np.zeros((nc, nc), dtype=np.float64)
    for t_idx, t in enumerate(comps):
        poly = {(0, 0, 0, 0): 1.0}
        for a in range(4):
            for _ in range(t[a]):
                nxt = {}
                for (u0, u1, u2, u3), val in poly.items():
                    for b in range(4):
                        key = (u0 + (b == 0), u1 + (b == 1), u2 + (b == 2), u3 + (b == 3))
                        nxt[key] = nxt.get(key, 0.0) + val * chi[a, b]
                poly = nxt
        for u, val in poly.items():
            M1[comp_idx[u], t_idx] = val

    assert np.max(np.abs(M1 @ M1 - (7 ** d) * np.eye(nc))) < 1e-8

    def mul2(t):
        return (t[0], t[3], t[1], t[2])

    def mul3(t):
        return (t[0], t[2], t[3], t[1])

    orbits = []
    pair_to_orb = {}
    for iL, tL in enumerate(comps):
        for iR, tR in enumerate(comps):
            if (iL, iR) in pair_to_orb:
                continue
            p1 = (iL, iR)
            p2 = (comp_idx[mul2(tL)], comp_idx[mul2(tR)])
            p3 = (comp_idx[mul3(tL)], comp_idx[mul3(tR)])
            orb = sorted(set([p1, p2, p3]))
            oid = len(orbits)
            orbits.append(orb)
            for p in orb:
                pair_to_orb[p] = oid

    w_comp = np.array([
        (s_primal[0] ** c[0]) * (s_primal[1] ** c[1]) * (s_primal[2] ** c[2]) * (s_primal[3] ** c[3])
        for c in comps
    ])
    wt_comp = np.array([d - c[0] for c in comps], dtype=int)
    idx0 = comp_idx[(d, 0, 0, 0)]

    active_orbs = []
    for oid, orb in enumerate(orbits):
        iL, iR = orb[0]
        if iL == idx0 and iR == idx0:
            continue
        if wt_comp[iL] + wt_comp[iR] < d_min_p:
            continue
        if use_bipartite and (wt_comp[iL] == 0 or wt_comp[iR] == 0):
            continue
        active_orbs.append(oid)

    n_vars = len(active_orbs)
    c_obj = np.zeros(n_vars, dtype=np.float64)
    A_sum = np.zeros(n_vars, dtype=np.float64)
    for vid, oid in enumerate(active_orbs):
        orb = orbits[oid]
        c_obj[vid] = -sum(w_comp[iL] * w_comp[iR] for (iL, iR) in orb)
        A_sum[vid] = float(len(orb))

    A_eq_rows = [A_sum]
    b_eq_vals = [float(7 ** d - 1)]
    A_ub_rows = []
    b_ub_vals = []

    for oid_u, orb_u in enumerate(orbits):
        uL, uR = orb_u[0]
        if uL == idx0 and uR == idx0:
            continue
        wt_u = wt_comp[uL] + wt_comp[uR]
        row = np.zeros(n_vars, dtype=np.float64)
        for vid, oid_t in enumerate(active_orbs):
            s_val = 0.0
            for (iL, iR) in orbits[oid_t]:
                s_val += M1[uL, iL] * M1[uR, iR]
            row[vid] = s_val
        rhs_const = M1[uL, idx0] * M1[uR, idx0]
        is_zero = (wt_u < d_min_d) or (use_bipartite and (wt_comp[uL] == 0 or wt_comp[uR] == 0))
        if is_zero:
            A_eq_rows.append(row)
            b_eq_vals.append(-rhs_const)
        else:
            A_ub_rows.append(-row)
            b_ub_vals.append(rhs_const)

    res = linprog(
        c_obj,
        A_ub=np.array(A_ub_rows) if A_ub_rows else None,
        b_ub=np.array(b_ub_vals) if b_ub_vals else None,
        A_eq=np.array(A_eq_rows),
        b_eq=np.array(b_eq_vals),
        bounds=(0.0, None),
        method="highs",
    )
    if not res.success:
        return {"d": d, "d_min": d_min_p, "bipartite": use_bipartite, "status": res.message}
    F_opt = (w_comp[idx0] ** 2) - res.fun
    return {
        "d": d,
        "N": 2 * d,
        "d_min": d_min_p,
        "delta": round(d_min_p / (2.0 * d), 5),
        "bipartite": use_bipartite,
        "n_vars": n_vars,
        "F_opt": round(F_opt, 8),
        "F_root_d": round(F_opt ** (1.0 / d), 8),
    }


def main():
    t0 = time.time()
    s_primal, s_dual = get_exact_weights()
    print("=== Stage 26 Cycle 7 Endgame — Option 1b: 24-Perm Krawtchouk-Square, s_dual, & Bipartite LP ===", flush=True)
    print(f"  s_primal = {[round(x, 8) for x in s_primal]}", flush=True)
    print(f"  s_dual   = {[round(x, 8) for x in s_dual]}", flush=True)

    print("\n--- Part 1: Symmetric (delta_P = delta_D = delta) 3-Simplex Scan: PRIMAL s vs DUAL s_dual! ---", flush=True)
    sym_rows = []
    for delta in [0.190, 0.200, 0.205, 0.210, 0.215, 0.220, 0.224, 0.225, 0.230, 0.235, 0.23725, 0.250]:
        fp, pp, tp = scan_3simplex(s_primal, delta, delta, grid_n=32)
        fd, pd, td = scan_3simplex(s_dual, delta, delta, grid_n=32)
        best = min(fp, fd)
        who = "DUAL" if fd < fp else "PRIMAL"
        row = {
            "delta": delta,
            "primal_F_ub": round(fp, 6),
            "primal_p": pp,
            "primal_tag": tp,
            "dual_F_ub": round(fd, 6),
            "dual_p": pd,
            "dual_tag": td,
            "min_F_ub": round(best, 6),
            "winner": who,
            "peel_budget_7": round(-math.log(best) / math.log(7.0), 6) if best < 1.0 else 0.0,
            "peel_budget_2397": round(-math.log(best) / math.log(2.39758368), 6) if best < 1.0 else 0.0,
        }
        sym_rows.append(row)
        print(
            f"  delta={delta:.5f}: PRIMAL={fp:.6f} [{tp}] | DUAL={fd:.6f} [{td}] | MIN={best:.6f} ({who})  "
            f"[peel_7={row['peel_budget_7']:.5f}d, col_2.398={row['peel_budget_2397']:.5f}d]",
            flush=True,
        )

    print("\n--- Part 2: One-Sided Thresholds (ZERO Dual Assump vs ZERO Primal Assump!) ---", flush=True)
    onesided_rows = []
    for mode, dp_list in [
        ("primal_only_via_s_J", [0.30, 0.32, 0.33, 0.34, 0.35]),
        ("dual_only_via_s_dual_J", [0.28, 0.30, 0.32, 0.34, 0.35]),
        ("dual_only_via_s_kraw", [0.26, 0.28, 0.30, 0.32, 0.34, 0.36]),
        ("primal_only_via_s_dual_kraw", [0.26, 0.28, 0.30, 0.32, 0.34, 0.36]),
    ]:
        for d_val in dp_list:
            if mode == "primal_only_via_s_J":
                f, p, t = scan_3simplex(s_primal, d_val, 0.0, grid_n=32)
            elif mode == "dual_only_via_s_dual_J":
                f, p, t = scan_3simplex(s_dual, d_val, 0.0, grid_n=32)
            elif mode == "dual_only_via_s_kraw":
                f, p, t = scan_3simplex(s_primal, 0.0, d_val, grid_n=32)
            else:
                f, p, t = scan_3simplex(s_dual, 0.0, d_val, grid_n=32)
            onesided_rows.append({"mode": mode, "delta": d_val, "F_ub": round(f, 6), "p": p, "tag": t})
            print(f"  {mode:28s} delta={d_val:.3f}: F_ub={f:.6f}  p={p}  [{t}]", flush=True)

    print("\n--- Part 3: Exact Bipartite (L, R) 4-Class MacWilliams-Delsarte LP (d = 4, N = 8) ---", flush=True)
    bip_rows = []
    for d in [4]:
        for d_min in [2, 3, 4]:
            for use_bip in [False, True]:
                r = bipartite_delsarte_lp(d, d_min, d_min, s_primal, use_bipartite=use_bip)
                bip_rows.append(r)
                print(f"  d={d} (N={2*d}) d_min={d_min} (delta={d_min/(2*d):.4f}) bipartite={str(use_bip):5s}: {r}", flush=True)

    out = {
        "s_primal": s_primal,
        "s_dual": s_dual,
        "symmetric_scan": sym_rows,
        "onesided_scan": onesided_rows,
        "bipartite_lp": bip_rows,
        "elapsed_sec": round(time.time() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
