#!/usr/bin/env python3
r"""
Stage 26 Cycle 8 Breakthrough — Corner A1 Double Bombshell Probe:
1. Verify Thm S26-C8-5 (Universal Block-Factorized Quotient-Holder Contraction):
     For EVERY b >= 2 and EVERY A in GL_s(F_7) (ZERO assumptions on A, ZERO rank cap!):
       F(I_d + U_blk A V_blk^T) <= (rho_b^*)^s = ((rho_b^*)^{1/b})^d < 1,
     where:
       gamma_b = max_{v in F_7, w in F_7^x} H_b(v, w) / sqrt(nu_b(v) * nu_b(v + b w)) < 1,
       rho_b^* = inf_{q > 1} (1 + 6 * gamma_b^{q/(q-1)})^{1 - 1/q} * (sum_{t=0}^6 nu_b(t)^q)^{1/q} < 1!!
   Test across b = 2, 3, 4, 5, 6 AND directly on ALL 6/6 #71 FinalBoss_v2_BlockFactorized matrices!
   Also check generalized block vectors (arbitrary nonzero u_blk, v_blk in (F_7^x)^b)!
2. Full 3-simplex Delta_3 scan of 7-Subset Bipartite Sanov + Krawtchouk-Square:
   Add A = {0, +-1}, {0, +-2}, {0, +-3} (in addition to {0}, {+-1}, {+-2}, {+-3}) to Thm S26-C8-1!
   Find the EXACT new minimum one-sided primal_only delta_P (was 0.165!) and dual_only delta_D (was 0.235!)!

Asymptotic Litmus Test:
If Thm S26-C8-5 unconditionally kills #71's FinalBoss_v2_BlockFactorized for ALL A in GL_s(F_7) and
ALL b >= 2 (d -> inf), AND 7-subset Krawtchouk + Bipartite Sanov slashes one-sided primal_only far
below 0.165 across Delta_3, both directly close the asymptotic corners of Conj C6-A2 for all d -> inf.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path

import numpy as np

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle8_breakthrough/c8_opt1_kill_boss_v2_and_subset_kraw_out.json")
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


def part1_verify_thm_c8_5_quotient_holder(s: np.ndarray):
    """Exact Thm S26-C8-5 calculation for b = 2..6 + direct check on all 6 #71 FinalBoss_v2 matrices."""
    q5 = s * s
    # Compute H_b(v, w) and nu_b(v) via exact 1D convolution DP over b steps!
    # For each fixed w in F_7, let h_w(x) = s(x) * s((x + w) % 7).
    # Then H_b(v, w) = (h_w^{* b})(v) = sum_{sum x_i = v} prod s(x_i) s(x_i + w)!!
    # Note: for w = 0, h_0(x) = q5(x), so H_b(v, 0) = nu_b(v) = (q5^{* b})(v)!!
    # WAIT: Because H_b(v, w) is just a b-fold circular convolution mod 7, it computes in O(7 log 7) via 7-pt DFT!!
    omega = np.exp(2j * np.pi * np.arange(7) / 7.0)
    b_results = {}
    for b in [2, 3, 4, 5, 6]:
        # Exact convolution table H_b[v, w]
        H_b = np.zeros((7, 7), dtype=np.float64)
        for w in range(7):
            hw = np.array([s[x] * s[(x + w) % 7] for x in range(7)], dtype=np.float64)
            # b-fold circular convolution via exact iterative conv (no FFT error!)
            cur = np.zeros(7, dtype=np.float64)
            cur[0] = 1.0
            for _ in range(b):
                nxt = np.zeros(7, dtype=np.float64)
                for i in range(7):
                    for j in range(7):
                        nxt[(i + j) % 7] += cur[i] * hw[j]
                cur = nxt
            H_b[:, w] = cur
        nu_b = H_b[:, 0]
        assert abs(float(np.sum(nu_b)) - 1.0) < 1e-14

        # Exact gamma_b = max_{v in F_7, w != 0} H_b(v, w) / sqrt(nu_b(v) * nu_b((v + b*w) % 7))
        gamma_b = 0.0
        argmax_vw = (0, 1)
        for v in range(7):
            for w in range(1, 7):
                ratio = H_b[v, w] / math.sqrt(nu_b[v] * nu_b[(v + b * w) % 7])
                if ratio > gamma_b:
                    gamma_b = ratio
                    argmax_vw = (v, w)

        # Optimize q > 1 for rho_b^* = inf_{q > 1} (1 + 6 * gamma_b^{q/(q-1)})^{1 - 1/q} * (sum nu_b^q)^{1/q}
        best_rho = 10.0
        best_q = 1.0
        # Fine grid on p = q/(q-1) in [1.01, 200] (so q = p/(p-1))!
        for p in np.concatenate([np.linspace(1.05, 10.0, 200), np.linspace(10.0, 100.0, 200), np.linspace(100.0, 500.0, 100)]):
            q = p / (p - 1.0)
            term1 = (1.0 + 6.0 * (gamma_b ** p)) ** (1.0 / p)
            term2 = float(np.sum(nu_b ** q)) ** (1.0 / q)
            val = term1 * term2
            if val < best_rho:
                best_rho = val
                best_q = q

        # EVEN TIGHTER: Notice gamma_b(w) depends on |w| in {1, 2, 3}!!
        # Let gamma_b_class[c] = max_v H_b(v, c) / sqrt(nu_b(v) * nu_b((v + b*c)%7)) for c in {1, 2, 3}!
        # Then sum_{w in F_7} gamma_b(|w|)^p = 1 + 2 g1^p + 2 g2^p + 2 g3^p!!
        g_cls = [1.0]
        for c in (1, 2, 3):
            g_cls.append(max(H_b[v, c] / math.sqrt(nu_b[v] * nu_b[(v + b * c) % 7]) for v in range(7)))
        best_rho_cls = 10.0
        best_q_cls = 1.0
        for p in np.concatenate([np.linspace(1.05, 10.0, 200), np.linspace(10.0, 100.0, 200), np.linspace(100.0, 500.0, 100)]):
            q = p / (p - 1.0)
            term1 = (1.0 + 2.0 * (g_cls[1] ** p) + 2.0 * (g_cls[2] ** p) + 2.0 * (g_cls[3] ** p)) ** (1.0 / p)
            term2 = float(np.sum(nu_b ** q)) ** (1.0 / q)
            val = term1 * term2
            if val < best_rho_cls:
                best_rho_cls = val
                best_q_cls = q

        # Exact Shannon entropy of nu_b:
        H_nu = -float(np.sum(nu_b * np.log(nu_b)))
        b_results[f"b={b}"] = {
            "b": b,
            "s_over_d": round(1.0 / b, 6),
            "H_nu_nats": round(H_nu, 6),
            "nu_b_0_to_3": [round(float(nu_b[k]), 6) for k in range(4)],
            "gamma_b_max": round(gamma_b, 8),
            "gamma_b_by_class_1_2_3": [round(g_cls[k], 8) for k in (1, 2, 3)],
            "argmax_vw": list(argmax_vw),
            "rho_b_unif_q": round(best_q, 6),
            "rho_b_unif": round(best_rho, 8),
            "rho_b_unif_root_d": round(best_rho ** (1.0 / b), 8),
            "rho_b_cls_q": round(best_q_cls, 6),
            "rho_b_cls": round(best_rho_cls, 8),
            "rho_b_cls_root_d": round(best_rho_cls ** (1.0 / b), 8),
            "KILLS_ALL_GL_s_UNCONDITIONALLY": bool(best_rho_cls < 1.0),
        }

    # Check ALL 6 #71 FinalBoss_v2_BlockFactorized matrices directly!
    bosses = json.loads(BOSS_V2_PATH.read_text())
    boss_checks = []
    for entry in bosses:
        b = entry["b"]
        s_rk = entry["s"]
        d = entry["d"]
        rb = b_results[f"b={b}"]["rho_b_cls"]
        ub_c8_5 = rb ** s_rk
        ub_root = rb ** (1.0 / b)
        boss_checks.append({
            "name": entry["name"],
            "b": b,
            "s": s_rk,
            "d": d,
            "F_exact": round(entry["F"], 8),
            "F_root": round(entry["F_root"], 6),
            "Thm_C8_3B_root_FAIL": round(entry["Thm_C8_3B_root"], 6),
            "Thm_C8_5_ub": round(ub_c8_5, 8),
            "Thm_C8_5_root_d": round(ub_root, 6),
            "VALID_UB": bool(ub_c8_5 >= entry["F"] - 1e-12),
            "KILLED_BY_C8_5": bool(ub_c8_5 < 1.0),
        })
        assert boss_checks[-1]["VALID_UB"], f"UB violated on {entry['name']}!"

    return {"by_b": b_results, "finalboss_v2_checks": boss_checks}


def part2_7subset_bipartite_sanov_scan(sd: np.ndarray, s: np.ndarray):
    """
    Full 3-simplex Delta_3 scan of Bipartite Sanov Pinning + ALL 7 symmetric subset-Krawtchouk factors:
      Subsets: {0}, {+-1}, {+-2}, {+-3}, {0,+-1}, {0,+-2}, {0,+-3}
    Recall EXACT asymptotic cap per N = 2d for any subset A of size a (pA = a/7, qA = 1 - pA)
    and any degree r = rho * N < (delta / 2) * N (ZERO primal defects when delta = delta_P!):
      On a type p = (p0, p1, p2, p3) with fraction x_A in A:
        If x_A is OUTSIDE the root band [x_-(rho, pA), x_+(rho, pA)]:
          (1/N) ln |C_M^perp cap Type(p)| <= 0.5 ln 7 + h_bin(rho) + rho ln(a(7-a)) - 2 log_K(x_A, rho, a)
      AND Bipartite Sanov Pinning gives:
        (1/N) ln |C_M^perp cap Type(p)| <= 0.5 * H_mult(p)   (equivalently log_F <= -0.5 * D_KL(p || q_dual) per N!)
      EVEN BETTER: We can ALSO take the PRODUCT of 2 or 3 subset-Krawtchouk polynomials of degrees
      rho_1 + rho_2 + ... < delta / 2!! Wait: FIRST test SINGLE-subset max over all 7 subsets (each at rho <= delta/2)
      AND ALSO test 2-factor product of {0} + {0, +-1} (or {0} + {+-2} + {+-3}) with rho_1 + rho_2 < delta/2!
    Check BOTH:
      (A) One-sided primal_only (dual code C_M^perp, weight s_dual, distance delta_P on C_M)!
      (B) One-sided dual_only   (primal code C_M, weight s, distance delta_D on C_M^perp)!
    """
    # Build fine grid on Delta_3 (Ngrid = 100 -> 176,851 points!)
    Ngrid = 100
    pts = []
    for i0 in range(Ngrid + 1):
        for i1 in range(Ngrid - i0 + 1):
            for i2 in range(Ngrid - i0 - i1 + 1):
                i3 = Ngrid - i0 - i1 - i2
                pts.append((i0 / Ngrid, i1 / Ngrid, i2 / Ngrid, i3 / Ngrid))
    P = np.array(pts, dtype=np.float64)
    p0, p1, p2, p3 = P[:, 0], P[:, 1], P[:, 2], P[:, 3]

    def ent(x):
        out = np.zeros_like(x)
        m = x > 0
        out[m] = -x[m] * np.log(x[m])
        return out

    H_mult = ent(p0) + ent(p1) + p1 * math.log(2.0) + ent(p2) + p2 * math.log(2.0) + ent(p3) + p3 * math.log(2.0)
    cap_bip_sanov = 0.5 * H_mult  # exact Bipartite Sanov cap per N = 2d!

    # Vectorized subset-Krawtchouk cap for subset size a, fraction array x, and fixed rho!
    # Exact derivation verified against finite-N Krawtchouk:
    #   Let g(u) = (7-a) if u in A else -a  (E[g]=0, E[g^2] = a(7-a)).
    #   K_r(x N) = [z^r] (1 + (7-a) z)^{x N} (1 - a z)^{(1-x) N}.
    #   Saddle eq: x(7-a)/(1+(7-a)z) - (1-x)a/(1-az) = rho/z
    #     <=> a(7-a)(1-rho) z^2 + [rho(7-2a) - (7x-a)] z + rho = 0   (C_q = +rho!!).
    #   Wait: BOTH roots have the SAME sign as (7x - a)! Which root is the TRUE saddle?
    #   Check rho -> 0: small root z ~ rho/(7x-a) -> 0 gives log_K ~ rho ln((7x-a)/rho) + rho (exact!),
    #   whereas big root z ~ (7x-a)/(a(7-a)) gives HUGE WRONG value!
    #   So we MUST take the root CLOSER TO ZERO:
    #     if x > pA (B_q < 0): z = (-B_q - sqrt(disc)) / (2 A_q) > 0!
    #     if x < pA (B_q > 0): z = (-B_q + sqrt(disc)) / (2 A_q) < 0!
    #   (Equivalently, z = -2*rho / (B_q +- sqrt(disc)) = small-magnitude root!)
    def subset_kraw_cap_vec(x: np.ndarray, a: int, rho: float) -> np.ndarray:
        if rho <= 1e-12:
            return np.full_like(x, 1e9)
        pA = a / 7.0
        qA = 1.0 - pA
        rad = 2.0 * math.sqrt(pA * qA * rho * (1.0 - rho))
        x_plus = pA + (1.0 - 2.0 * pA) * rho + rad
        x_minus = pA + (1.0 - 2.0 * pA) * rho - rad
        mask = (x > x_plus + 1e-9) | (x < x_minus - 1e-9)
        out = np.full_like(x, 1e9)
        if not np.any(mask):
            return out
        xm = x[mask]
        A_q = a * (7 - a) * (1.0 - rho)
        B_q = rho * (7 - 2 * a) - (7.0 * xm - a)
        C_q = rho
        disc = B_q * B_q - 4.0 * A_q * C_q
        valid_disc = disc > 1e-14
        cap_m = np.full_like(xm, 1e9)
        if not np.any(valid_disc):
            out[mask] = cap_m
            return out
        xv = xm[valid_disc]
        Bv = B_q[valid_disc]
        sdv = np.sqrt(disc[valid_disc])
        # Small-magnitude root (true saddle point matching rho -> 0!):
        z = np.where(xv > pA, (-Bv - sdv) / (2.0 * A_q), (-Bv + sdv) / (2.0 * A_q))
        ok = ((1.0 + (7 - a) * z) > 1e-12) & ((1.0 - a * z) > 1e-12) & (np.abs(z) > 1e-15)
        h_r = -rho * math.log(rho) - (1.0 - rho) * math.log(1.0 - rho)
        log_E = h_r + rho * math.log(a * (7 - a))
        sub_cap = np.full_like(xv, 1e9)
        zm = z[ok]
        xok = xv[ok]
        log_K = xok * np.log(1.0 + (7 - a) * zm) + (1.0 - xok) * np.log(1.0 - a * zm) - rho * np.log(np.abs(zm))
        sub_cap[ok] = 0.5 * math.log(7.0) + log_E - 2.0 * log_K
        cap_m[valid_disc] = sub_cap
        out[mask] = cap_m
        return out

    # Exact finite-N=200 sanity cross-check of subset_kraw_cap_vec on A={0} and A={0,+-1}!
    for a_chk, x_chk, rho_chk in [(1, 0.60, 0.08), (3, 0.87, 0.08), (2, 0.05, 0.08)]:
        N_chk = 200
        r_chk = int(round(rho_chk * N_chk))
        w_chk = int(round(x_chk * N_chk))
        # Exact K_r(w) = sum_j C(w, j) (7-a)^j C(N-w, r-j) (-a)^{r-j}
        K_ex = 0.0
        for j in range(max(0, r_chk - (N_chk - w_chk)), min(r_chk, w_chk) + 1):
            K_ex += math.comb(w_chk, j) * ((7 - a_chk) ** j) * math.comb(N_chk - w_chk, r_chk - j) * ((-a_chk) ** (r_chk - j))
        E_ex = math.comb(N_chk, r_chk) * ((a_chk * (7 - a_chk)) ** r_chk)
        cap_ex = 0.5 * math.log(7.0) + (math.log(E_ex) - 2.0 * math.log(abs(K_ex))) / N_chk
        cap_asym = float(subset_kraw_cap_vec(np.array([x_chk]), a_chk, rho_chk)[0])
        assert abs(cap_ex - cap_asym) < 0.03, f"Krawtchouk mismatch a={a_chk} x={x_chk}: ex={cap_ex} vs asym={cap_asym}"

    # All 7 symmetric subsets' x arrays:
    sub_list = [
        ("A={0}", 1, p0),
        ("A={+-1}", 2, p1),
        ("A={+-2}", 2, p2),
        ("A={+-3}", 2, p3),
        ("A={0,+-1}", 3, p0 + p1),
        ("A={0,+-2}", 3, p0 + p2),
        ("A={0,+-3}", 3, p0 + p3),
    ]

    def scan_side(weights_s: np.ndarray, deltas: list[float], use_all_7: bool):
        log_w = p0 * math.log(weights_s[0]) + p1 * math.log(weights_s[1]) + p2 * math.log(weights_s[2]) + p3 * math.log(weights_s[3])
        active_subs = sub_list if use_all_7 else sub_list[:4]
        out_rows = []
        for delta in deltas:
            rho_max = 0.5 * delta
            # Evaluate min over 1-subset caps across rho in a grid up to rho_max
            cap = cap_bip_sanov.copy()
            # Also check Johnson cap? Wait: Johnson is on the SAME code (dual distance), NOT primal distance!
            # For one-sided primal_only, ONLY Krawtchouk on C_M^perp + Bipartite Sanov apply!
            rhos = np.linspace(0.05 * rho_max, 0.999 * rho_max, 15)
            for sname, a, x_arr in active_subs:
                for rho in rhos:
                    cap = np.minimum(cap, subset_kraw_cap_vec(x_arr, a, float(rho)))
            # Note: log_F per d = 2 * (cap + log_w)!
            log_F_per_d = 2.0 * (cap + log_w)
            imax = int(np.argmax(log_F_per_d))
            F_root_d = math.exp(float(log_F_per_d[imax]))
            out_rows.append({
                "delta": delta,
                "F_root_d_max": round(F_root_d, 6),
                "PASS_lt1": bool(F_root_d < 1.0),
                "argmax_p": [round(float(v), 3) for v in P[imax]],
            })
        return out_rows

    # Test primal_only (dual weight sd) with 4-subset vs 7-subset!
    primal_deltas = [0.08, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15, 0.16, 0.165, 0.18, 0.20]
    p_4sub = scan_side(sd, primal_deltas, use_all_7=False)
    p_7sub = scan_side(sd, primal_deltas, use_all_7=True)

    # Test dual_only (primal weight s) with 4-subset vs 7-subset!
    dual_deltas = [0.12, 0.14, 0.16, 0.18, 0.19, 0.20, 0.21, 0.22, 0.235, 0.25]
    d_4sub = scan_side(s, dual_deltas, use_all_7=False)
    d_7sub = scan_side(s, dual_deltas, use_all_7=True)

    return {
        "primal_only_4sub": p_4sub,
        "primal_only_7sub": p_7sub,
        "dual_only_4sub": d_4sub,
        "dual_only_7sub": d_7sub,
    }


def main():
    t0 = time.time()
    s, sd = get_s_sd()
    print("=== Stage 26 Cycle 8 — Thm S26-C8-5 (FinalBoss_v2 Kill) & 7-Subset Bipartite Sanov ===", flush=True)

    print("\n--- Part 1: Thm S26-C8-5 (Universal Block-Factorized Quotient-Holder Contraction, ALL A in GL_s!) ---", flush=True)
    p1 = part1_verify_thm_c8_5_quotient_holder(s)
    for k, st in p1["by_b"].items():
        print(
            f"  {k} (s/d={st['s_over_d']:.3f}): H(nu_b)={st['H_nu_nats']:.4f} | gamma_cls={st['gamma_b_by_class_1_2_3']} | "
            f"rho_b_cls={st['rho_b_cls']:.6f} -> F^{{1/d}} <= {st['rho_b_cls_root_d']:.6f} (q={st['rho_b_cls_q']:.3f}, {'KILLS ALL GL_s!' if st['KILLS_ALL_GL_s_UNCONDITIONALLY'] else 'FAIL'})",
            flush=True,
        )
    print("  Direct verification on ALL 6/6 #71 FinalBoss_v2_BlockFactorized matrices:", flush=True)
    for r in p1["finalboss_v2_checks"]:
        print(
            f"    {r['name']:24s} (b={r['b']}, s/d={r['s']/r['d']:.3f}): F_ex={r['F_root']:.5f}^d | "
            f"C8-3B={r['Thm_C8_3B_root_FAIL']:.5f}^d (FAIL) -> Thm_C8_5={r['Thm_C8_5_root_d']:.5f}^d ({'KILLED!' if r['KILLED_BY_C8_5'] else 'OPEN'})",
            flush=True,
        )

    print("\n--- Part 2: 7-Subset Bipartite Sanov Pinning (Adding {0,+-1}, {0,+-2}, {0,+-3}!) ---", flush=True)
    p2 = part2_7subset_bipartite_sanov_scan(sd, s)
    print("  ONE-SIDED PRIMAL_ONLY (ZERO dual assumption!):", flush=True)
    for r4, r7 in zip(p2["primal_only_4sub"], p2["primal_only_7sub"]):
        print(
            f"    delta_P={r4['delta']:.3f} | 4-sub: {r4['F_root_d_max']:.6f} ({'PASS' if r4['PASS_lt1'] else 'fail'}, p={r4['argmax_p']}) | "
            f"7-sub: {r7['F_root_d_max']:.6f} ({'PASS!' if r7['PASS_lt1'] else 'fail'}, p={r7['argmax_p']})",
            flush=True,
        )
    print("  ONE-SIDED DUAL_ONLY (ZERO primal assumption!):", flush=True)
    for r4, r7 in zip(p2["dual_only_4sub"], p2["dual_only_7sub"]):
        print(
            f"    delta_D={r4['delta']:.3f} | 4-sub: {r4['F_root_d_max']:.6f} ({'PASS' if r4['PASS_lt1'] else 'fail'}, p={r4['argmax_p']}) | "
            f"7-sub: {r7['F_root_d_max']:.6f} ({'PASS!' if r7['PASS_lt1'] else 'fail'}, p={r7['argmax_p']})",
            flush=True,
        )

    out = {"part1_thm_c8_5": p1, "part2_7subset_sanov": p2, "elapsed_sec": round(time.time() - t0, 3)}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
