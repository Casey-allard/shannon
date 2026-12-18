#!/usr/bin/env python3
r"""
Stage 26 Fused Cycle 6 — Blueprint 1A-1 LP Fold:
Fold the EXACT All-Types `V - V = V` PSD Cauchy-Schwarz + F_7^*-Orbit Shell Cap
  sum_v B[v] * K_n[v, u] <= vartheta(C_7)^n * U_PSD(u)   (100% LINEAR IN B[v]!!)
directly into the exact F_7^*-Invariant Complete-Weight MacWilliams-Delsarte LP (n = 3..14)!

Tests THREE critical asymptotic questions:
  (A) Does adding the exact V-V=V linear shell caps U_PSD(u) (both 1-param and exact finite-n radial!)
      push the LP optimum max |C|^{1/n} strictly below vartheta(C_7) = 3.317667 as n grows?
  (B) At |C| >= (1 - 1e-4) * opt (or near vartheta(C_7)), does max M_2(V) drop strictly below
      Thm S26-C2-2's forced 6th-moment floor 7^{-0.127900 n}?
  (C) With dual-distance peeling d_min(V) >= ceil(delta * n) (Blueprint 1A-1 dichotomy!),
      what happens to BOTH max |C|^{1/n} AND max M_2(V)?

Asymptotic Litmus Test:
If this succeeds, it moves the certified asymptotic corridor 3.258840750759 <= Theta(C_7) <= 3.317667207395
toward deterministic Theta_lin(C_7) < vartheta(C_7) across all n -> infinity by testing whether
exact V-V=V PSD shell caps folded into F_7^*-invariant MacWilliams-Delsarte LP break either
|C|^{1/n} < vartheta(C_7) or M_2(V) < 7^{-0.127900 n} asymptotically.

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 8T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle6_fused/c6_blueprint1a1_lp_fold_out.json")

U1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
Z1 = 1.0 + 2.0 * U1
TH7 = 7.0 / Z1
MU0 = 1.0 / Z1
MU1_2 = (2.0 * U1) / Z1
COS_K = [1.0, math.cos(2.0 * math.pi / 7.0), math.cos(4.0 * math.pi / 7.0), math.cos(6.0 * math.pi / 7.0)]
PHI7 = [(1.0 + 2.0 * U1 * c) / Z1 for c in COS_K]
HMU1 = [(1.0 + 2.0 * c) / 3.0 for c in COS_K]


def exact_radial_psd_cap(n0: int, n1: int, n2: int, n3: int) -> float:
    r"""
    EXACT finite-n radial-optimal V-V=V PSD cap U_PSD(n0,n1,n2,n3) (NON-ASYMPTOTIC, 100% VALID FOR EVERY n!):
      For S = V cap Type(n0,n1,n2,n3):
        sum_{v1,v2 in S} phi_7^{otimes n}(v1 - v2) = sum_{x in {-1,0,1}^n} mu_1^{otimes n}(x) |sum_{v in S} omega^{<v,x>}|^2
        <= |S| * (vartheta(C_7)^n / |C|).
      Split x by Hamming weight h = wt(x) in 0..n!
      By Cauchy-Schwarz on the fixed-weight sphere S_h = {x in {-1,0,1}^n : wt(x) = h}:
        sum_{x in S_h} |sum_{v in S} omega^{<v,x>}|^2 >= |S_h|^{-1} * |sum_{v in S} sum_{x in S_h} omega^{<v,x>}|^2
          = |S_h|^{-1} * |S|^2 * (K_h(n0,n1,n2,n3))^2,
      where K_h(n0,n1,n2,n3) = sum_{x in S_h} omega^{<v, x>} = [z^h] prod_{k=0}^3 (1 + 2 c_k z)^{n_k}
      (IDENTICAL for every v in Type(n0,n1,n2,n3)!!).
      Multiplying by mu_1(S_h) / |S_h| = mu0^{n-h} (u1/Z1)^h and summing over h = 0..n:
        sum_{x in {-1,0,1}^n} mu_1(x) |sum_{v in S} omega^{<v,x>}|^2
          >= |S|^2 * sum_{h=0}^n [ mu0^{n-h} (u1/Z1)^h / (C(n, h) 2^h) ] * (K_h)^2
          =  |S|^2 * sum_{h=0}^n [ (poly[h])^2 / P(H=h) ] !!
      where poly(z) = prod_{k=0}^3 (mu0 + mu1_2 * c_k * z)^{n_k} and P(H=h) = C(n, h) mu1_2^h mu0^{n-h}!!
      CHECK THAT IDENTITY!!
        poly[h] = mu0^{n-h} (2 u1 / Z1)^h * [z^h] prod (1 + c_k z)^{n_k} ...
        WAIT A SECOND!! CHECK THE FACTOR OF 2!!
        In K_h = sum_{x in S_h} omega^{<v, x>}: for each nonzero coord, x_j in {+1, -1} gives e^{+i theta} + e^{-i theta} = 2 cos(theta) = 2 c_k!
        So K_h = [z^h] prod (1 + 2 c_k z)^{n_k}!
        Multiply by mu_1(x) = mu0^{n-h} (u1/Z1)^h:
        mu_1(x) * K_h = mu0^{n-h} (u1/Z1)^h * [z^h] prod (1 + 2 c_k z)^{n_k}
                      = [z^h] prod (mu0 + 2 (u1/Z1) c_k z)^{n_k} = poly[h]!!
        AND what is P(H = h) = sum_{x in S_h} mu_1(x)?
        P(H = h) = C(n, h) 2^h * mu0^{n-h} (u1/Z1)^h = C(n, h) mu1_2^h mu0^{n-h}!!
        AND by Cauchy-Schwarz on S_h (where mu_1(x) is CONSTANT on S_h!!):
          sum_{x in S_h} mu_1(x) |F(x)|^2 >= (sum_{x in S_h} mu_1(x) F(x))^2 / (sum_{x in S_h} mu_1(x))
                                          = (|S| * poly[h])^2 / P(H = h)!!
      100% EXACT!! ZERO FACTOR-OF-2 ERRORS!!
      Wait: ALSO remember that for an F_7^*-ORBIT O = Type(n0,n1,n2,n3) U Type(n0,n2,n3,n1) U Type(n0,n3,n1,n2),
      since |V cap Type(n0,n1,n2,n3)| is the SAME for all 3 shifts (or 1 shift if n1=n2=n3):
        A_orbit(O) = (num_distinct_shifts) * |V cap Type(n0,n1,n2,n3)|
                  <= (num_distinct_shifts) * (vartheta^n / |C|) * min_{shift} U_PSD(shift)!!
      AND if any shift has n3 == 0, we ALSO have direct D_act cap (actually subsumed when summed, or exact:
      sum_{v in Type(n0,n1,n2,0)} phi_7(v) <= vartheta^n/|C| - 1 => |S| <= (vartheta^n/|C|) / phi_7(type)!)
    """
    n = n0 + n1 + n2 + n3
    shifts = [(n0, n1, n2, n3), (n0, n2, n3, n1), (n0, n3, n1, n2)]
    best = float("inf")
    for q in shifts:
        poly = np.array([1.0], dtype=np.float64)
        for k in range(4):
            fac = np.array([MU0, MU1_2 * COS_K[k]], dtype=np.float64)
            for _ in range(q[k]):
                poly = np.convolve(poly, fac)
        denom = 0.0
        for h in range(n + 1):
            ph = math.comb(n, h) * (MU1_2 ** h) * (MU0 ** (n - h))
            denom += (poly[h] ** 2) / ph
        cap = 1.0 / denom
        if q[3] == 0:
            cap_dact = 1.0 / ((PHI7[0] ** q[0]) * (PHI7[1] ** q[1]) * (PHI7[2] ** q[2]))
            cap = min(cap, cap_dact)
        if cap < best:
            best = cap
    return best


def build_f7star_orbit_macwilliams(n: int):
    types = []
    for n0 in range(n + 1):
        for n1 in range(n - n0 + 1):
            for n2 in range(n - n0 - n1 + 1):
                types.append((n0, n1, n2, n - n0 - n1 - n2))
    idx = {t: i for i, t in enumerate(types)}
    N_t = len(types)

    c1 = 2.0 * math.cos(2.0 * math.pi / 7.0)
    c2 = 2.0 * math.cos(4.0 * math.pi / 7.0)
    c3 = 2.0 * math.cos(6.0 * math.pi / 7.0)
    P_coeff = np.array([
        [1.0, 2.0, 2.0, 2.0],
        [1.0, c1,  c2,  c3],
        [1.0, c2,  c3,  c1],
        [1.0, c3,  c1,  c2],
    ], dtype=np.float64)

    dp = {(0, 0, 0, 0): {(0, 0, 0, 0): 1.0}}
    for deg in range(1, n + 1):
        new_dp = {}
        for m0 in range(deg + 1):
            for m1 in range(deg - m0 + 1):
                for m2 in range(deg - m0 - m1 + 1):
                    m3 = deg - m0 - m1 - m2
                    if m0 > 0:
                        parent, a = (m0 - 1, m1, m2, m3), 0
                    elif m1 > 0:
                        parent, a = (m0, m1 - 1, m2, m3), 1
                    elif m2 > 0:
                        parent, a = (m0, m1, m2 - 1, m3), 2
                    else:
                        parent, a = (m0, m1, m2, m3 - 1), 3
                    pdict = dp[parent]
                    nd = {}
                    for (j0, j1, j2, j3), val in pdict.items():
                        for b in range(4):
                            key = (j0 + (b == 0), j1 + (b == 1), j2 + (b == 2), j3 + (b == 3))
                            nd[key] = nd.get(key, 0.0) + val * P_coeff[a, b]
                    new_dp[(m0, m1, m2, m3)] = nd
        dp = new_dp

    K = np.zeros((N_t, N_t), dtype=np.float64)
    for ui, u in enumerate(types):
        for v, val in dp[u].items():
            K[ui, idx[v]] = val

    def canon_orbit(t):
        n0, n1, n2, n3 = t
        return min((n0, n1, n2, n3), (n0, n2, n3, n1), (n0, n3, n1, n2))

    orb_map = {}
    for i, t in enumerate(types):
        orb_map.setdefault(canon_orbit(t), []).append(i)
    orbs = sorted(orb_map.keys())
    N_o = len(orbs)
    orb_members = [orb_map[o] for o in orbs]

    # K_orb[r, c] = (1/|O_r|) * sum_{u in O_r} sum_{v in O_c} K[u, v]
    # Wait: if B_orb[r] = sum_{u in O_r} B[u], then each member u in O_r has B[u] = B_orb[r] / |O_r|,
    # and A_orb[c] = (1/|C|) * sum_{r} B_orb[r] * K_orb[r, c]!
    K_orb = np.zeros((N_o, N_o), dtype=np.float64)
    for r in range(N_o):
        u0 = orb_members[r][0]
        for c in range(N_o):
            K_orb[r, c] = sum(K[u0, v] for v in orb_members[c])
    return types, orbs, orb_members, K_orb


def solve_folded_lp(n: int, use_vv_psd: bool = True, dual_dmin: int = 1):
    types, orbs, orb_members, K_orb = build_f7star_orbit_macwilliams(n)
    N_o = len(orbs)
    zero_o = orbs.index((n, 0, 0, 0))

    # Primal edge-free: B_orb[r] = 0 for all nonzero orbits in {0,+-1}^n U {0,+-2}^n U {0,+-3}^n!
    # In canon_orbit, those are (n0, 0, 0, n3) with n3 >= 1!
    edge_o = [r for r, (n0, n1, n2, n3) in enumerate(orbs) if r != zero_o and (n1 == 0 and n2 == 0)]
    free_o = [r for r in range(N_o) if r != zero_o and r not in edge_o]

    # Dual zero constraints for 1 <= wt < dual_dmin
    dual_zero_c = [c for c, (n0, n1, n2, n3) in enumerate(orbs) if 1 <= (n - n0) < dual_dmin]

    # Dual PSD caps (for all nonzero dual orbits c):
    # A_orb[c] = (1/|C|) * sum_r B_orb[r] K_orb[r, c] <= |O_c| * (TH7^n / |C|) * U_PSD(o_c)
    # <=> sum_{r in free} B_orb[r] K_orb[r, c] <= |O_c| * TH7^n * U_PSD(o_c) - K_orb[zero_o, c] !!
    # (Remember B_orb[zero_o] = 1!)
    th7_n = TH7 ** n
    n_free = len(free_o)

    A_ub_rows = []
    b_ub_vals = []
    A_eq_rows = []
    b_eq_vals = []

    for c in range(N_o):
        if c == zero_o:
            continue
        row_c = K_orb[free_o, c]
        rhs0 = K_orb[zero_o, c]  # = |O_c| * |Type(o_c)| (number of vectors in orbit c)
        if c in dual_zero_c:
            A_eq_rows.append(row_c)
            b_eq_vals.append(-rhs0)
        else:
            # Dual nonnegativity: sum_{r in free} B_orb[r] K_orb[r, c] >= -rhs0
            A_ub_rows.append(-row_c)
            b_ub_vals.append(rhs0)
            if use_vv_psd:
                o = orbs[c]
                u_psd = exact_radial_psd_cap(*o)
                cap_rhs = len(orb_members[c]) * th7_n * u_psd
                # Only add if cap_rhs is tighter than total orbit size! (Always safe to add!)
                A_ub_rows.append(row_c)
                b_ub_vals.append(cap_rhs - rhs0)

    A_ub = np.array(A_ub_rows, dtype=np.float64)
    b_ub = np.array(b_ub_vals, dtype=np.float64)
    A_eq = np.array(A_eq_rows, dtype=np.float64) if A_eq_rows else None
    b_eq = np.array(b_eq_vals, dtype=np.float64) if b_eq_vals else None

    # 1. Maximize |C| = 1 + sum_{r in free} B_orb[r]
    c_obj = -np.ones(n_free, dtype=np.float64)
    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    if not res.success:
        return {"n": n, "use_vv_psd": use_vv_psd, "dual_dmin": dual_dmin, "status": res.message}

    B_orb = np.zeros(N_o, dtype=np.float64)
    B_orb[zero_o] = 1.0
    B_orb[free_o] = res.x
    opt_C = float(np.sum(B_orb))
    opt_root = opt_C ** (1.0 / n)

    # Compute A_orb and M_2(V) at opt!
    # Wait: M_2(V) = sum_{v in V \ {0}} hat(mu_1)(v)^2 = sum_{c != zero} A_orb[c] * avg_{t in O_c} hat(mu_1)(t)^2!
    A_orb = (B_orb @ K_orb) / opt_C
    m2_wt = np.zeros(N_o, dtype=np.float64)
    for c in range(N_o):
        if c == zero_o:
            continue
        vals = []
        for idx_t in orb_members[c]:
            t = types[idx_t]
            w = (HMU1[0] ** (2 * t[0])) * (HMU1[1] ** (2 * t[1])) * (HMU1[2] ** (2 * t[2])) * (HMU1[3] ** (2 * t[3]))
            vals.append(w)
        m2_wt[c] = float(np.mean(vals))
    M2_at_opt = float(np.sum(A_orb * m2_wt))

    # 2. Maximize M_2(V) subject to |C| >= (1 - 1e-3) * opt_C?
    # Note: M_2(V) = (1/|C|) sum_{c != 0} m2_wt[c] * (K_orb[0, c] + sum_{r in free} B_orb[r] K_orb[r, c])!
    # For fixed lower bound |C| >= C_lo, maximizing |C| * M_2(V) is LINEAR in B_orb!
    # Even better: maximize sum_{c != 0} m2_wt[c] * (sum_r B_orb[r] K_orb[r, c]) / opt_C subject to sum B >= 0.999 * opt_C!
    m2_coeff_B = (K_orb[free_o, :] @ m2_wt)
    m2_const = float(K_orb[zero_o, :] @ m2_wt)
    A_ub2 = np.vstack([A_ub, -np.ones((1, n_free), dtype=np.float64)])
    b_ub2 = np.append(b_ub, -(0.999 * opt_C - 1.0))
    res_m2 = linprog(-m2_coeff_B, A_ub=A_ub2, b_ub=b_ub2, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")
    max_M2 = None
    top_leak = []
    if res_m2.success:
        B2 = np.zeros(N_o, dtype=np.float64)
        B2[zero_o] = 1.0
        B2[free_o] = res_m2.x
        C2 = float(np.sum(B2))
        A2 = (B2 @ K_orb) / C2
        max_M2 = float(np.sum(A2 * m2_wt))
        contribs = A2 * m2_wt
        top_idx = np.argsort(-contribs)[:3]
        top_leak = [(list(orbs[i]), round(float(contribs[i] / max(max_M2, 1e-30)), 3)) for i in top_idx if contribs[i] > 1e-12]

    return {
        "n": n,
        "use_vv_psd": use_vv_psd,
        "dual_dmin": dual_dmin,
        "opt_root": round(opt_root, 6),
        "ratio_over_th7n": round(opt_C / th7_n, 5),
        "log7_M2_at_opt_over_n": round(math.log(max(M2_at_opt, 1e-300), 7.0) / n, 5),
        "max_log7_M2_over_n": round(math.log(max(max_M2, 1e-300), 7.0) / n, 5) if max_M2 is not None else None,
        "top_leak": top_leak,
    }


def main():
    t0 = time.time()
    print("=== Stage 26 Fused Cycle 6 — Blueprint 1A-1: V-V=V PSD Folded into F_7^*-Delsarte LP ===", flush=True)
    print("Target: opt_root < 3.317667 OR max_log7(M2)/n < -0.127900", flush=True)

    rows = []
    for n in [4, 5, 6, 7, 8, 9, 10, 11, 12]:
        r_plain = solve_folded_lp(n, use_vv_psd=False, dual_dmin=1)
        r_psd = solve_folded_lp(n, use_vv_psd=True, dual_dmin=1)
        dmin_cut = max(2, math.ceil(0.35 * n))
        r_psd_dm = solve_folded_lp(n, use_vv_psd=True, dual_dmin=dmin_cut)
        rows.append({"plain": r_plain, "vv_psd": r_psd, "vv_psd_dmin": r_psd_dm})
        print(
            f"  n={n:2d} | PLAIN: rt={r_plain['opt_root']:.6f} ratio={r_plain['ratio_over_th7n']:.5f} maxM2={r_plain['max_log7_M2_over_n']} "
            f"| +VV_PSD: rt={r_psd['opt_root']:.6f} ratio={r_psd['ratio_over_th7n']:.5f} maxM2={r_psd['max_log7_M2_over_n']} "
            f"| +dmin>={dmin_cut}: rt={r_psd_dm.get('opt_root')} maxM2={r_psd_dm.get('max_log7_M2_over_n')} leak={r_psd_dm.get('top_leak')}",
            flush=True,
        )

    out = {"rows": rows, "elapsed_sec": round(time.time() - t0, 3)}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
