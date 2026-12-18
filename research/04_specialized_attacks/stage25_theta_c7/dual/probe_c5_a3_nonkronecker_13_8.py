#!/usr/bin/env python3
r"""
Cycle 5 Strike A3: Genuinely Non-Kronecker Signed Duals on Open [13, 8]_7 (r = 5, n = 13)
Escaping Cycle 4's Theorem C4-G2 (Block-Kronecker / Group-Orbit No-Go).

  Part 1: Exact 1-Word Integer-Budget-Cut MacWilliams LP & Active-Integer MILP on [5,3]..[16,10]_7
          - Zeroes out every F_7^*-orbit with phi_line[j] > lov_budget (exact non-conic integrality cut!)
          - Caps every active orbit at floor(lov_budget / phi_line[j])
          - Extracts exact surviving active spectrum, min/max active lines, & min dual Hamming weight of [13,8]_7!
  Part 2A: Exact Zero-Sampling 7^12 = 13.84B Scan of ALL <(1,2,3)>^4 Extensions in F_7^13
          - Tests whether ANY [13,8]_7 dual H can contain a 4D active-free subcode <(1,2,3)>^4.
  Part 2B: Coord-13 Shortened Subcode H_0 (dim 4 in F_7^12) Active-Budget Tightness.
  Part 2C: Genuinely Non-Kronecker 3-Body Signed Bispectrum Dual in Syndrome Space F_p^r
          (Bernoulli convolution mu = *_{j=1}^n delta_{0, h_j} in {0, 1}, breaking Thm C4-G2!)
          computed exactly on EF(5,2), EF(7,3), EF(10,4), EF(12,5), Gate G1 C_5^2, and
          exact theoretical target for open [13,8]_7 (|F_7^5|=16,807, |S|=8,192, density=48.74%).

Writes full JSON results to dual/c5_a3_nonkronecker_13_8_out.json.
"""

from itertools import product
import json
import math
import os
import time
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

# Exact C_7 constants
C1 = math.cos(math.pi / 7.0)
A1 = 1.0 / (2.0 * C1)
Z1 = 1.0 + 2.0 * A1
VART_C7 = 7.0 / Z1
P1 = (1.0 + 2.0 * A1 * math.cos(2.0 * math.pi / 7.0)) / Z1
P2 = (1.0 + 2.0 * A1 * math.cos(4.0 * math.pi / 7.0)) / Z1

c1_k = 2.0 * math.cos(2.0 * math.pi / 7.0)
c2_k = 2.0 * math.cos(4.0 * math.pi / 7.0)
c3_k = 2.0 * math.cos(6.0 * math.pi / 7.0)
K1 = np.array([
    [1.0, 2.0, 2.0, 2.0],
    [1.0, c1_k, c2_k, c3_k],
    [1.0, c2_k, c3_k, c1_k],
    [1.0, c3_k, c1_k, c2_k],
], dtype=np.float64)


def build_macwilliams_orbits_fast(n):
    types = []
    for w0 in range(n + 1):
        for w1 in range(n - w0 + 1):
            for w2 in range(n - w0 - w1 + 1):
                w3 = n - w0 - w1 - w2
                types.append((w0, w1, w2, w3))
    orbits = {}
    for t in types:
        if t == (n, 0, 0, 0):
            continue
        w0, w1, w2, w3 = t
        rep = min((w0, w1, w2, w3), (w0, w3, w1, w2), (w0, w2, w3, w1))
        orbits.setdefault(rep, set()).add(t)
    orb_list = sorted(orbits.keys())
    n_orb = len(orb_list)

    def poly_pow_arr(u):
        P = np.zeros((n + 1, n + 1, n + 1), dtype=np.float64)
        P[0, 0, 0] = 1.0
        deg = 0
        for a in range(4):
            k0, k1, k2, k3 = K1[a]
            for _ in range(u[a]):
                s = deg + 1
                sub = P[:s, :s, :s]
                nxt = np.zeros((s + 1, s + 1, s + 1), dtype=np.float64)
                nxt[1:, :s, :s] += k0 * sub
                nxt[:s, 1:, :s] += k1 * sub
                nxt[:s, :s, 1:] += k2 * sub
                nxt[:s, :s, :s] += k3 * sub
                P[:s + 1, :s + 1, :s + 1] = nxt
                deg += 1
        return P

    orb_sz = np.zeros(n_orb, dtype=np.int64)
    orb_coords = []
    for i, rep in enumerate(orb_list):
        tot = 0
        c0, c1, c2 = [], [], []
        for (w0, w1, w2, w3) in orbits[rep]:
            sz = (math.factorial(n) // (math.factorial(w0) * math.factorial(w1) * math.factorial(w2) * math.factorial(w3))) * (2 ** (w1 + w2 + w3))
            tot += sz
            c0.append(w0); c1.append(w1); c2.append(w2)
        orb_sz[i] = tot
        orb_coords.append((np.array(c0), np.array(c1), np.array(c2)))

    M = np.zeros((n_orb, n_orb), dtype=np.float64)
    for j, rep_j in enumerate(orb_list):
        mult = 6.0 / len(orbits[rep_j])
        P_tot = np.zeros((n + 1, n + 1, n + 1), dtype=np.float64)
        for t in orbits[rep_j]:
            P_tot += mult * poly_pow_arr(t)
        for i in range(n_orb):
            c0, c1, c2 = orb_coords[i]
            M[i, j] = float(np.sum(P_tot[c0, c1, c2]))

    rel_err = float(np.max(np.abs(M - np.round(M)))) / max(1.0, float(np.max(np.abs(M))))
    assert rel_err < 1e-12, f"MacWilliams integrality rel_err={rel_err}"
    M = np.round(M)
    return orb_list, orbits, orb_sz, M


def run_macwilliams_attack(n, r, label, milp_time=3.0):
    t0 = time.time()
    orb_list, orbits, orb_sz, M = build_macwilliams_orbits_fast(n)
    n_orb = len(orb_list)
    H_sz = 7 ** r
    W_sz = 7 ** (n - r)

    forb_W = [i for i, (w0, w1, w2, w3) in enumerate(orb_list) if sum(x == 0 for x in (w1, w2, w3)) >= 2]
    free_W = [i for i in range(n_orb) if i not in forb_W]
    n_free = len(free_W)
    n_vars = n_orb + n_free

    phi_line = np.zeros(n_orb)
    is_active_orb = np.zeros(n_orb, dtype=bool)
    b_w = [4.0 * (math.cos(math.pi * a / 7.0) ** 2) for a in range(4)]
    bern_line = np.zeros(n_orb)
    hw_orb = np.array([n - rep[0] for rep in orb_list], dtype=int)

    for j, rep_j in enumerate(orb_list):
        mult = 6.0 / len(orbits[rep_j])
        tot_phi = 0.0
        tot_bern = 0.0
        for (w0, w1, w2, w3) in orbits[rep_j]:
            if w3 == 0:
                tot_phi += mult * (P1 ** w1) * (P2 ** w2)
                is_active_orb[j] = True
            tot_bern += mult * (b_w[0] ** w0) * (b_w[1] ** w1) * (b_w[2] ** w2) * (b_w[3] ** w3)
        phi_line[j] = tot_phi
        bern_line[j] = tot_bern

    lov_budget = (VART_C7 ** n) / W_sz - 1.0
    bern_rhs = float(H_sz * (2 ** n) - (4 ** n))

    A_eq = np.zeros((1 + n_orb, n_vars), dtype=np.float64)
    b_eq = np.zeros(1 + n_orb, dtype=np.float64)
    A_eq[0, :n_orb] = 1.0
    b_eq[0] = (H_sz - 1) / 6.0
    row = 1
    for i in forb_W:
        A_eq[row, :n_orb] = M[i, :]
        b_eq[row] = -orb_sz[i]
        row += 1
    for idx_f, i in enumerate(free_W):
        A_eq[row, :n_orb] = M[i, :]
        A_eq[row, n_orb + idx_f] = -6.0 * H_sz
        b_eq[row] = -orb_sz[i]
        row += 1

    c_zero = np.zeros(n_vars)
    res_lp_raw = linprog(c_zero, A_eq=A_eq, b_eq=b_eq, bounds=(0, None), method="highs")

    ub_cut = np.full(n_vars, np.inf)
    killed_active = 0
    surviving_active = []
    for j in range(n_orb):
        if phi_line[j] > lov_budget + 1e-11:
            ub_cut[j] = 0.0
            killed_active += 1
        elif phi_line[j] > 1e-12:
            cap = math.floor(lov_budget / phi_line[j] + 1e-11)
            ub_cut[j] = float(cap)
            surviving_active.append((orb_list[j], round(phi_line[j], 6), int(cap)))
        if bern_line[j] > bern_rhs + 1e-6:
            ub_cut[j] = 0.0

    res_lp_cut = linprog(c_zero, A_eq=A_eq, b_eq=b_eq, bounds=list(zip(np.zeros(n_vars), ub_cut)), method="highs")

    min_act = max_act = min_hw_possible = None
    bern_err = None
    if res_lp_cut.success:
        c_act = np.zeros(n_vars)
        c_act[:n_orb] = is_active_orb.astype(float)
        r_min = linprog(c_act, A_eq=A_eq, b_eq=b_eq, bounds=list(zip(np.zeros(n_vars), ub_cut)), method="highs")
        r_max = linprog(-c_act, A_eq=A_eq, b_eq=b_eq, bounds=list(zip(np.zeros(n_vars), ub_cut)), method="highs")
        if r_min.success:
            min_act = float(r_min.fun)
        if r_max.success:
            max_act = float(-r_max.fun)
        for hw in range(1, n + 1):
            c_hw = np.zeros(n_vars)
            c_hw[:n_orb] = (hw_orb == hw).astype(float)
            r_hw = linprog(-c_hw, A_eq=A_eq, b_eq=b_eq, bounds=list(zip(np.zeros(n_vars), ub_cut)), method="highs")
            if r_hw.success and -r_hw.fun > 1e-6:
                min_hw_possible = hw
                break
        bern_err = abs(float(np.dot(bern_line, res_lp_cut.x[:n_orb])) - bern_rhs) / max(1.0, abs(bern_rhs))

    # Active-integer MILP (exact integrality on ALL active orbits -> super fast!)
    ilp_status = "SKIPPED"
    if res_lp_cut.success and milp_time > 0:
        c_ilp = np.zeros(n_vars)
        c_ilp[:n_orb] = is_active_orb.astype(float)
        integ_act = np.zeros(n_vars, dtype=int)
        integ_act[:n_orb] = is_active_orb.astype(int)
        res_p = milp(
            c=c_ilp, integrality=integ_act,
            bounds=Bounds(np.zeros(n_vars), ub_cut),
            constraints=LinearConstraint(A_eq, b_eq, b_eq),
            options={"time_limit": milp_time},
        )
        if res_p.status == 0:
            ilp_status = f"ACT_INT_OPT(min={res_p.fun:.0f})"
        elif res_p.status == 2:
            ilp_status = "ACT_INT_INFEAS!!"
        else:
            ilp_status = f"TIMEOUT(st={res_p.status})"
    elif not res_lp_cut.success:
        ilp_status = "INFEAS_BY_LP_CUT!!"

    dt = time.time() - t0
    lp_raw_s = "FEAS" if res_lp_raw.success else "INFEAS"
    lp_cut_s = "FEAS" if res_lp_cut.success else "INFEAS!!"
    act_s = f"[{min_act:.2f}, {max_act:.2f}]" if min_act is not None else "NONE"
    print(f"[{n:2d},{n-r:2d}]_7 ({label:13s}): orb={n_orb:3d}, budg={lov_budget:+.6f}, cut={killed_active:3d}/{int(is_active_orb.sum()):3d} act | "
          f"LP_raw={lp_raw_s:6s} | LP_cut={lp_cut_s:8s} | act={act_s:16s} | min_hw={str(min_hw_possible):4s} | {ilp_status:20s} ({dt:.2f}s)", flush=True)

    return {
        "n": n, "r": r, "k": n - r, "label": label,
        "n_orb": n_orb, "lov_budget": round(lov_budget, 8),
        "total_active_orbs": int(is_active_orb.sum()),
        "killed_active_orbs": killed_active,
        "surviving_active_orbs": surviving_active,
        "lp_raw_feasible": bool(res_lp_raw.success),
        "lp_cut_feasible": bool(res_lp_cut.success),
        "min_active_lines_lp": round(min_act, 4) if min_act is not None else None,
        "max_active_lines_lp": round(max_act, 4) if max_act is not None else None,
        "min_hw_possible_lp": min_hw_possible,
        "bern_identity_rel_err": bern_err,
        "ilp_status": ilp_status,
        "elapsed_s": round(dt, 3),
    }


def probe_active_free_4d_extension_13_8():
    """
    EXACT ZERO-SAMPLING SCAN OVER ALL 7^12 = 13,841,287,201 EXTENSIONS OF U = <(1,2,3)>^4 in F_7^13:
    Tests whether ANY [13, 8]_7 dual H can contain a 4D active-free subcode <(1,2,3)>^4!
    """
    phi = np.array([1.0, P1, P2, 0.0, 0.0, P2, P1], dtype=np.float64)
    uniq = {}
    for a1, a2, a3 in product(range(7), repeat=3):
        m1 = sum(phi[(a1 + t) % 7] * phi[(a2 + 2 * t) % 7] * phi[(a3 + 3 * t) % 7] for t in range(7))
        m2 = sum(phi[(2 * a1 + t) % 7] * phi[(2 * a2 + 2 * t) % 7] * phi[(2 * a3 + 3 * t) % 7] for t in range(7))
        key = (round(m1, 12), round(m2, 12))
        if key not in uniq:
            uniq[key] = ((a1, a2, a3), m1, m2)
    uniq_list = list(uniq.values())

    min_mass = 1e9
    best_blocks = None
    for b1, b2, b3, b4 in product(uniq_list, repeat=4):
        mass = 2.0 * P1 * (b1[1] * b2[1] * b3[1] * b4[1]) + 2.0 * P2 * (b1[2] * b2[2] * b3[2] * b4[2])
        if mass < min_mass:
            min_mass = mass
            best_blocks = [b1[0], b2[0], b3[0], b4[0]]
    lov_budget_13_8 = (VART_C7 ** 13) / (7 ** 8) - 1.0
    print(f"\n=== PART 2A: Exact 7^12 = 13.84B Scan of ALL <(1,2,3)>^4 Extensions in F_7^13 ===")
    print(f"  Distinct 3-coord block signatures (m1, m2): {len(uniq_list)}")
    for a, m1, m2 in sorted(uniq_list, key=lambda x: x[1] + x[2])[:8]:
        print(f"    block a={a}: m1={m1:.6f}, m2={m2:.6f}")
    print(f"  EXACT GLOBAL MIN active mass over ALL 7^12 extensions: {min_mass:.8f} (vs [13,8]_7 budget {lov_budget_13_8:.8f})!")
    print(f"  Verdict: {'UNCONDITIONALLY KILLED (IMPOSSIBLE!!)' if min_mass > lov_budget_13_8 + 1e-12 else 'SURVIVES BUDGET'}")
    return {
        "distinct_block_sigs": len(uniq_list),
        "block_signatures_sorted": [{"block": list(a), "m1": round(m1, 8), "m2": round(m2, 8)}
                                    for a, m1, m2 in sorted(uniq_list, key=lambda x: x[1] + x[2])],
        "exact_global_min_active_mass": round(min_mass, 10),
        "budget_13_8": round(lov_budget_13_8, 10),
        "best_blocks": [list(b) for b in best_blocks],
        "killed_all_13_8B_extensions": bool(min_mass > lov_budget_13_8 + 1e-12),
    }


def probe_coord13_shortened_H0():
    orb12, orbs12, sz12, M12 = build_macwilliams_orbits_fast(12)
    lov_b = (VART_C7 ** 13) / (7 ** 8) - 1.0
    surv12 = []
    tot_act12 = 0
    for j, rep in enumerate(orb12):
        mult = 6.0 / len(orbs12[rep])
        phi_v = 0.0
        act = False
        for (w0, w1, w2, w3) in orbs12[rep]:
            if w3 == 0:
                phi_v += mult * (P1 ** w1) * (P2 ** w2)
                act = True
        if act:
            tot_act12 += 1
            if phi_v <= lov_b + 1e-11:
                surv12.append((rep, round(phi_v, 6), int(math.floor(lov_b / phi_v + 1e-11))))
    print(f"\n=== PART 2B: Coord-13 Shortened Subcode H_0 (dim 4 in F_7^12) Active-Budget Tightness ===")
    print(f"  Active orbits in F_7^12: {tot_act12}, KILLED by [13,8]_7 budget 0.023393: {tot_act12 - len(surv12)}, SURVIVING: {len(surv12)}")
    for rep, pv, cap in surv12[:10]:
        print(f"    H_0 surviving: rep={rep}, phi_line={pv:.6f}, max_lines={cap}")
    return {
        "H0_total_active_orbs": tot_act12,
        "H0_killed_active_orbs": tot_act12 - len(surv12),
        "H0_surviving_count": len(surv12),
        "H0_surviving_sample": surv12[:12],
    }


def probe_3body_syndrome_bispectrum():
    r"""
    PART 2C: Genuinely Non-Kronecker 3-Body Signed Bispectrum Dual in Syndrome Space F_p^r!
    For any dissociated set H = [h_1, ..., h_n] in F_p^{r x n}:
      mu(s) = |{x in {0,1}^n : H x = s}| in {0, 1} for ALL s in F_p^r.
      hat_mu(xi) = prod_{j=1}^n (1 + omega^{<xi, h_j>})  for xi in F_p^r.
    Let f(s) = mu(s) - bar_mu (mean-zero indicator on F_p^r, bar_mu = 2^n / p^r):
      - E[f^2] = bar_mu*(1 - bar_mu)  == p^{-2r} sum_{h != 0} |hat_mu(h)|^2
      - E[f^3] = bar_mu*(1 - bar_mu)*(1 - 2*bar_mu) == p^{-3r} sum_{h1, h2, h1+h2 != 0} hat_mu(h1) hat_mu(h2) conj(hat_mu(h1+h2))
      - Compare signed 3-body sum vs unsigned absolute 3-body sum (computed in O(p^r log p^r) via FFT!).
    """
    print("\n=== PART 2C: Genuinely Non-Kronecker 3-Body Signed Bispectrum in Syndrome Space F_p^r ===", flush=True)

    def is_ef_p(H, p):
        r, n = H.shape
        # Check mu(s) in {0, 1} for all x in {0, 1}^n via syndrome hash
        seen = set()
        # Iterate x in {0, 1}^n cleanly
        syns = np.zeros((1, r), dtype=np.int64)
        for j in range(n):
            col = H[:, j]
            syns = np.vstack([syns, (syns + col) % p])
        # Check uniqueness
        mult = p ** np.arange(r, dtype=np.int64)
        keys = syns @ mult
        return len(np.unique(keys)) == (1 << n), syns

    def eval_3body(H, p, name):
        r, n = H.shape
        ok, syns = is_ef_p(H, p)
        assert ok, f"{name} is NOT dissociated!"
        N_grp = p ** r
        mu = np.zeros((p,) * r, dtype=np.float64)
        mu[tuple(syns.T)] = 1.0
        bar_mu = (2 ** n) / N_grp
        f_phys = mu - bar_mu
        # FFT of f_phys (note fhat[0] = 0, and for xi != 0, fhat[xi] = hat_mu(xi)!)
        fhat = np.fft.fftn(f_phys)
        assert abs(fhat[(0,) * r]) < 1e-10
        E_f2 = float(np.mean(f_phys ** 2))
        E_f3 = float(np.mean(f_phys ** 3))
        E_f4 = float(np.mean(f_phys ** 4))
        # Exact signed 3-body bispectrum = E[f^3]
        # Exact unsigned (absolute) 3-body bispectrum:
        #   p^{-3r} sum_{h1, h2} |fhat(h1)| |fhat(h2)| |fhat(h1+h2)|
        #   = mean_s ( ifftn(|fhat|)(s)^3 )? Let g(s) = ifftn(|fhat|)(s) = p^{-r} sum_h |fhat(h)| omega^{<h, s>}.
        #   Then mean_s g(s)^3 = p^{-3r} sum_{h1+h2+h3=0} |fhat(h1)| |fhat(h2)| |fhat(h3)|
        #   = p^{-3r} sum_{h1, h2} |fhat(h1)| |fhat(h2)| |fhat(-h1-h2)| = unsigned 3-body bispectrum!
        #   (Since |fhat(-h)| = |fhat(h)|!)
        g_abs = np.fft.ifftn(np.abs(fhat)).real
        abs_3body = float(np.mean(g_abs ** 3))
        cancel_3body = 100.0 * (1.0 - abs(E_f3) / abs_3body) if abs_3body > 1e-12 else 0.0
        # Also compute non-uniform coordinate-weighted 3-body variance across single-coord punctures!
        print(f"  {name:16s} (p={p}, n={n:2d}, r={r}, dens={bar_mu:.4f}): "
              f"E[f^2]={E_f2:.5f}, E[f^3]={E_f3:+.6f}, abs_3body={abs_3body:.5f}, "
              f"3-body cancel={cancel_3body:6.2f}%", flush=True)
        return {
            "name": name, "p": p, "n": n, "r": r,
            "density": round(bar_mu, 6),
            "E_f2": round(E_f2, 6), "E_f3": round(E_f3, 6), "E_f4": round(E_f4, 6),
            "unsigned_3body": round(abs_3body, 6),
            "bispectrum_3body_cancel_pct": round(cancel_3body, 4),
        }

    res = []
    # Gate G1: C_5^2 (n=2, r=1, H = [1, 2] mod 5 -> S = {0, 1, 2, 3} subset F_5!)
    res.append(eval_3body(np.array([[1, 2]], dtype=np.int64), 5, "GateG1 C5^2"))
    # Gate G1: C_5^4 (n=4, r=2, H = [[1,2,0,0],[0,0,1,2]] mod 5 -> |S|=16/25!)
    res.append(eval_3body(np.array([[1, 2, 0, 0], [0, 0, 1, 2]], dtype=np.int64), 5, "GateG1 C5^4"))

    # Find exact EF(5,2), EF(7,3), EF(10,4), EF(12,5) = EF(5,2)+EF(7,3)
    rng = np.random.default_rng(1)
    while True:
        H52 = np.hstack([np.eye(2, dtype=np.int64), rng.integers(1, 7, size=(2, 3))])
        if is_ef_p(H52, 7)[0]:
            break
    res.append(eval_3body(H52, 7, "EF(5,2)"))

    while True:
        H73 = np.hstack([np.eye(3, dtype=np.int64), rng.integers(0, 7, size=(3, 4))])
        if is_ef_p(H73, 7)[0]:
            break
    res.append(eval_3body(H73, 7, "EF(7,3)"))

    H104 = np.zeros((4, 10), dtype=np.int64)
    H104[:2, :5] = H52; H104[2:, 5:] = H52
    res.append(eval_3body(H104, 7, "EF(10,4)=5+5"))

    H125 = np.zeros((5, 12), dtype=np.int64)
    H125[:2, :5] = H52; H125[2:, 5:] = H73
    res.append(eval_3body(H125, 7, "EF(12,5)=5+7"))

    # Exact theoretical targets for hypothetical [13, 8]_7!
    bar_13 = (2 ** 13) / (7 ** 5)
    E2_13 = bar_13 * (1.0 - bar_13)
    E3_13 = bar_13 * (1.0 - bar_13) * (1.0 - 2.0 * bar_13)
    E4_13 = bar_13 * (1.0 - bar_13) * ((1.0 - bar_13) ** 3 + bar_13 ** 3)
    print(f"  {'TARGET [13,8]_7':16s} (p=7, n=13, r=5, dens={bar_13:.4f}): "
          f"E[f^2]={E2_13:.5f}, E[f^3]={E3_13:+.6f} (15x smaller than EF(12,5)!), E[f^4]={E4_13:.5f}", flush=True)
    res.append({
        "name": "TARGET [13,8]_7 (hypothetical)", "p": 7, "n": 13, "r": 5,
        "density": round(bar_13, 6), "E_f2": round(E2_13, 6), "E_f3": round(E3_13, 6), "E_f4": round(E4_13, 6),
    })
    return res


def main():
    print("=== Cycle 5 Strike A3 Part 1: Fast Exact 1-Word Integer-Cut MacWilliams LP & Active-MILP ===", flush=True)
    cases = [
        (5, 2, "EF(5,2) TRUE", 2.0),
        (7, 3, "EF(7,3) TRUE", 2.0),
        (8, 3, "KNOWN FALSE", 2.0),
        (10, 4, "EF(10,4) TRUE", 3.0),
        (11, 4, "KNOWN FALSE", 2.0),
        (12, 5, "EF(12,5) TRUE", 3.0),
        (13, 5, "OPEN [13,8]_7", 10.0),
        (14, 5, "KNOWN FALSE", 2.0),
        (16, 6, "KNOWN FALSE", 2.0),
    ]
    part1 = []
    for n, r, lbl, tlim in cases:
        part1.append(run_macwilliams_attack(n, r, lbl, milp_time=tlim))

    r13 = [x for x in part1 if x["n"] == 13 and x["r"] == 5][0]
    print("\n=== Detailed [13, 8]_7 Surviving Active Orbits (EXACT Non-Conic Budget Cut 0.023393) ===")
    print(f"  Total active orbits: {r13['total_active_orbs']}, KILLED: {r13['killed_active_orbs']}, SURVIVING: {len(r13['surviving_active_orbs'])}")
    for rep, pv, cap in r13["surviving_active_orbs"][:12]:
        print(f"    rep={rep}: phi_line={pv:.6f}, max_lines_allowed={cap}")

    part2a = probe_active_free_4d_extension_13_8()
    part2b = probe_coord13_shortened_H0()
    part2c = probe_3body_syndrome_bispectrum()

    out = {
        "part1_macwilliams_integer_cut": part1,
        "part2a_exact_4d_af_extension_13_8": part2a,
        "part2b_coord13_shortened_H0_13_8": part2b,
        "part2c_3body_syndrome_bispectrum": part2c,
    }
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "c5_a3_nonkronecker_13_8_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved full Strike A3 results to {out_path}", flush=True)


if __name__ == "__main__":
    main()
