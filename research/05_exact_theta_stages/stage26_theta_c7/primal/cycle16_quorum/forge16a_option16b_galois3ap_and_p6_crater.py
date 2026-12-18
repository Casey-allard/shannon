#!/usr/bin/env python3
r"""
Stage 26 Cycle 16 Quorum — Hat 1 Option 16-B Adversarial X-Ray:
Exact Galois-Doubling Y_2 3-AP Annihilation + Crater-Conditioned 3-AP (`16-B1`)
& Trap-R325-G10-Immune p = 6 Crater-vs-All-4-Random-Cumulants + Even3/Odd3 Parity Audit (`16-B2`)
(`forge16a_option16b_galois3ap_and_p6_crater.py`, `primal-architect`, <= 7T CPU).

Mandatory Asymptotic Litmus Test:
  If this succeeds, it moves the certified asymptotic corridor
  `3.258840066218353 <= Theta(C_7) <= 3.317667207395` on the unrestricted nonlinear track
  (`Option 16-B`) by verifying `#259`'s exact Galois-doubling Y_2 3-AP annihilation law
  (plus crater-conditioned 3-AP coupling) AND `#257`/`#261`'s Trap-R325-G10-immune p = 6
  crater-vs-all-4-random-cumulants phase transition (`R_6^* = 3.30520638`) + exact Even3/Odd3
  degree-4 & degree-6 parity decomposition across 12 physical C_7 codes vs G1-PT, TOL_Rand,
  and greedy-L_{a_*}-smoothed TOL_Filt.

Strictly obeys Cycle 16 Unanimous Kill K16-1 (ZERO compute on Arm 2 Var > mu_2^2, raw Arm 1
TwoTemp-Gibbs, single-split Delta_{012}, raw p = 3 Even3/Odd3, or naive t = 1 p = 6).
"""

import json
import math
import os
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "7")

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum"
os.makedirs(OUT_BASE, exist_ok=True)
DEFENSIVE_ALERT_THRESHOLD = 3.258840750759

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
A_STAR = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
Z_A2 = 1.0 + 2.0 * A2
# Exact white-noise 2nd-moment coefficient a_2 = (1 + 2 A_2^2) / (1 + 2 A_2)^2
A2_WN_COEFF = (1.0 + 2.0 * (A2 ** 2)) / (Z_A2 ** 2)
B_WN_TH7 = (7.0 / TH7) * A2_WN_COEFF               # 0.77576934...
R6_STAR = (7.0 * (A2_WN_COEFF ** 3)) ** 0.25       # 3.30520638... in (3.25884075, 3.31766721)!
# Wait: verify R6_STAR formula!
# Crater base = R / 7. Gaussian 6th moment base = ( (7/R) * A2_WN_COEFF )^3 = 7^3 * A2_WN_COEFF^3 / R^3.
# Crossing: R / 7 = 7^3 * A2_WN_COEFF^3 / R^3  <=>  R^4 = 7^4 * A2_WN_COEFF^3  <=>  R = 7 * A2_WN_COEFF^{3/4}!!
R6_STAR_EXACT = 7.0 * (A2_WN_COEFF ** 0.75)        # Exact! Let's assert == 3.30520638!


def verify_c7_indep(coords):
    arr = np.array(coords, dtype=np.int64) % 7
    M, d = arr.shape
    assert len(set(map(tuple, arr.tolist()))) == M
    for i in range(M):
        diffs = (arr[i + 1:] - arr[i]) % 7
        adj = (diffs == 0) | (diffs == 1) | (diffs == 6)
        if np.any(np.all(adj, axis=1)):
            raise AssertionError(f"Dependent pair at {i}")
    return arr


def conv_prod_c7(ind, t_val):
    d = ind.ndim
    k1 = np.array([1.0, t_val, 0.0, 0.0, 0.0, 0.0, t_val])
    hk = np.fft.fft(k1).real
    fh = hk
    for _ in range(d - 1):
        fh = np.multiply.outer(fh, hk)
    return np.fft.ifftn(np.fft.fftn(ind) * fh).real


def build_tol_filt_d5(grid5, seed=20261501):
    rng = np.random.default_rng(seed)
    N5 = 7 ** 5
    ind = np.zeros((7,) * 5, dtype=np.float64)
    chosen = rng.choice(N5, size=400, replace=False)
    for cid in chosen:
        ind[tuple(int(x) for x in grid5[cid])] = 1.0
    cur_set = set(int(x) for x in chosen)
    for _ in range(80):
        La = conv_prod_c7(ind, A_STAR)
        c_list = list(cur_set)
        c_vals = np.array([La[tuple(int(x) for x in grid5[c])] for c in c_list])
        worst_c = c_list[int(np.argmax(c_vals))]
        cand_ids = [int(x) for x in rng.integers(0, N5, size=120) if int(x) not in cur_set]
        if not cand_ids:
            continue
        u_vals = np.array([La[tuple(int(x) for x in grid5[c])] for c in cand_ids])
        best_u = cand_ids[int(np.argmin(u_vals))]
        if u_vals.min() + 0.05 < c_vals.max():
            ind[tuple(int(x) for x in grid5[worst_c])] = 0.0
            ind[tuple(int(x) for x in grid5[best_u])] = 1.0
            cur_set.remove(worst_c)
            cur_set.add(best_u)
    return [grid5[c].tolist() for c in sorted(cur_set)]


def load_c7_and_controls():
    codes = []
    with open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json") as f:
        w3_d = json.load(f)
    w3 = w3_d["words"] if isinstance(w3_d, dict) and "words" in w3_d else w3_d
    codes.append(("C7^3_opt33", 3, [[int(z) % 7 for z in row] for row in w3], True))

    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json") as f:
        codes.append(("euler_d4_108", 4, json.load(f)["vertices"], True))

    grid5 = np.zeros((7 ** 5, 5), dtype=np.int64)
    idx5 = np.arange(7 ** 5, dtype=np.int64)
    for j in range(4, -1, -1):
        grid5[:, j] = idx5 % 7
        idx5 //= 7
    ef5 = None
    for a1 in range(1, 7):
        for a2 in range(1, 7):
            for b1 in range(1, 7):
                for b2 in range(1, 7):
                    H = np.array([[1, 0, 1, a1, a2], [0, 1, 2, b1, b2]], dtype=np.int64)
                    syn = (grid5 @ H.T) % 7
                    cw = grid5[(syn[:, 0] == 0) & (syn[:, 1] == 0)]
                    if int(np.sum(np.all(np.minimum(cw, 7 - cw) <= 1, axis=1))) == 1:
                        ef5 = cw.tolist(); break
                if ef5: break
            if ef5: break
        if ef5: break
    codes.append(("EF_5_3_7_astar", 5, ef5, True))

    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json") as f:
        for r in json.load(f)["adversarial_y2_forged"]:
            if r["name"] in ("AdvY2_QuietNL_d5_M325", "AdvY2_QuietNL_d5_M305", "AdvY2_MaxK10_Quiet_d5_M315", "AdvY2_MinM10_d4_M96"):
                codes.append((r["name"], r["d"], r["coords"], True))
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11a_galois_triad_and_mirror_atom.json") as f:
        for r in json.load(f)["adversarial_q1_q2_forged"]:
            codes.append((r["name"], r["d"], r["coords"], True))
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12a_option12a_subcube_and_z3_adversaries.json") as f:
        for r in json.load(f)["forged_option12a_adversaries"]:
            codes.append((r["name"], r["d"], r["coords"], True))

    rng_r = np.random.default_rng(20261400)
    codes.append(("TOL_Rand_d5_M400", 5, grid5[rng_r.choice(7 ** 5, size=400, replace=False)].tolist(), False))
    codes.append(("TOL_Filt_d5_M400", 5, build_tol_filt_d5(grid5), False))
    return codes


def analyze_16b(name, d, coords, must_ind):
    arr = verify_c7_indep(coords) if must_ind else (np.array(coords, dtype=np.int64) % 7)
    M = arr.shape[0]
    N7 = 7 ** d
    shape = (7,) * d
    ind = np.zeros(shape, dtype=np.float64)
    for row in arr:
        ind[tuple(int(x) for x in row)] = 1.0

    # Exact Y_2(u) and Fourier transform Y_2_hat(xi) = F_hat(xi) * hk_{A_2}(xi)
    F_hat = np.fft.fftn(ind)
    k_a2 = np.array([1.0, A2, 0.0, 0.0, 0.0, 0.0, A2])
    hk_a2 = np.fft.fft(k_a2).real
    hk_a2[2] = 0.0; hk_a2[5] = 0.0  # exact zero at +-2!
    fh_a2 = hk_a2
    for _ in range(d - 1):
        fh_a2 = np.multiply.outer(fh_a2, hk_a2)
    Y2_hat = F_hat * fh_a2
    Y2 = np.fft.ifftn(Y2_hat).real
    mu2 = float(M) * (Z_A2 ** d) / float(N7)
    assert abs(float(np.mean(Y2)) - mu2) < 1e-10

    # === Part A (16-B1): Exact Galois-Doubling Y_2 3-AP Annihilation & Crater-Conditioned 3-AP ===
    # Full 3-AP expectation: E_{x, u}[Y2(x-u) Y2(x) Y2(x+u)] = (1/7^{3d}) sum_xi Y2_hat(xi)^2 Y2_hat(-2 xi)
    idx_m2 = np.array([(-2 * j) % 7 for j in range(7)], dtype=np.int64)
    Y2_hat_m2 = Y2_hat
    F_hat_m2 = F_hat
    for ax in range(d):
        Y2_hat_m2 = np.take(Y2_hat_m2, idx_m2, axis=ax)
        F_hat_m2 = np.take(F_hat_m2, idx_m2, axis=ax)

    m3ap_full = float(np.sum((Y2_hat ** 2) * Y2_hat_m2).real) / float(N7 ** 3)

    # Verify #259 exact truncation to {0, +-3}^d: S_{013} cap tau_2^{-1}(S_{013}) == {0, +-3}!
    axes_g = np.meshgrid(*([np.arange(7, dtype=np.int64)] * d), indexing="ij")
    freq_cd = np.stack([np.minimum(g, 7 - g) for g in axes_g], axis=-1)
    mask_03 = np.all((freq_cd == 0) | (freq_cd == 3), axis=-1)
    m3ap_03_only = float(np.sum(np.where(mask_03, (Y2_hat ** 2) * Y2_hat_m2, 0.0)).real) / float(N7 ** 3)
    galois_trunc_err = abs(m3ap_full - m3ap_03_only)
    assert galois_trunc_err < 1e-10, f"Galois {0,+-3}^d truncation failed: {galois_trunc_err}"

    delta_3ap_rel = (m3ap_full - (mu2 ** 3)) / (mu2 ** 3)

    # Exact Crater-Conditioned 3-AP: E_{x in C, u}[Y2(x-u) Y2(x+u)] / mu_2^2
    # = (1 / (M * 7^{2d} * mu_2^2)) sum_xi Y2_hat(xi)^2 * F_hat(-2 xi)!
    m3ap_crater = float(np.sum((Y2_hat ** 2) * F_hat_m2).real) / (float(M) * float(N7 ** 2))
    delta_3ap_crater_rel = (m3ap_crater - (mu2 ** 2)) / (mu2 ** 2)

    # Check exact spatial verification on d <= 4 (direct loop over u!)
    spatial_check_err = None
    if d <= 4:
        s_tot = 0.0
        s_crat = 0.0
        for u_pt in np.ndindex(shape):
            yp = Y2
            ym = Y2
            for ax, s in enumerate(u_pt):
                if s != 0:
                    yp = np.roll(yp, -s, axis=ax)
                    ym = np.roll(ym, s, axis=ax)
            prod_pm = yp * ym
            s_tot += float(np.mean(Y2 * prod_pm))
            s_crat += float(np.sum(ind * prod_pm)) / float(M)
        spatial_check_err = max(abs(s_tot / N7 - m3ap_full) / (abs(m3ap_full) + 1.0), abs(s_crat / N7 - m3ap_crater) / (abs(m3ap_crater) + 1.0))
        assert spatial_check_err < 1e-11, f"Spatial 3-AP rel check mismatch: {spatial_check_err}"

    # === Part B (16-B2): Exact p = 2, 3, 4, 6 Moments & Even3/Odd3 Crater Decomposition ===
    is_dc = np.all(freq_cd == 0, axis=-1)
    n3_cnt = np.sum(freq_cd == 3, axis=-1)
    mask_even_nz = (~is_dc) & ((n3_cnt % 2) == 0)
    mask_odd = (n3_cnt % 2) == 1

    E_sp = np.fft.ifftn(np.where(mask_even_nz, Y2_hat, 0.0)).real / mu2
    O_sp = np.fft.ifftn(np.where(mask_odd, Y2_hat, 0.0)).real / mu2
    Z_sp = (Y2 / mu2) - 1.0
    assert float(np.max(np.abs((E_sp + O_sp) - Z_sp))) < 1e-11

    # Exact central moments mu_p = E[(Y2/mu2 - 1)^p]
    m2 = float(np.mean(Z_sp ** 2))
    m3 = float(np.mean(Z_sp ** 3))
    m4 = float(np.mean(Z_sp ** 4))
    m6 = float(np.mean(Z_sp ** 6))

    # Crater contribution to E[(Y2/mu2 - 1)^6]
    c_mask = (ind > 0.5)
    crater_m6_actual = float(np.sum((Z_sp[c_mask]) ** 6)) / float(N7)
    crater_m6_theory = (float(M) / float(N7)) * ((1.0 / mu2 - 1.0) ** 6)
    if must_ind:
        assert abs(crater_m6_actual - crater_m6_theory) < 1e-11

    # On-crater Even3 vs Odd3 balance! (On physical C, E_sp + O_sp = 1/mu2 - 1 ~ -1!)
    E_on_C_mean = float(np.mean(E_sp[c_mask]))
    O_on_C_mean = float(np.mean(O_sp[c_mask]))
    E_on_C_frac = E_on_C_mean / (1.0 / mu2 - 1.0)
    O_on_C_frac = O_on_C_mean / (1.0 / mu2 - 1.0)

    # Exact Gaussian 6th moment baseline 15 * m2^3 & i.i.d. random-set theoretical 6th moment at SAME rho = M/7^d!
    gauss_m6 = 15.0 * (m2 ** 3)
    rho = float(M) / float(N7)
    # Exact Bernoulli cumulant approximations at density rho:
    wn_k2 = ((1.0 / rho) * ((1.0 + 2.0 * A2 ** 2) / (Z_A2 ** 2)) ** d)
    wn_gauss_m6 = 15.0 * (wn_k2 ** 3)

    # Degree-4 & Degree-6 Even3/Odd3 parity-channel decompositions!
    # Note: E[O^3] == 0 identically (Thm F15-Y2-Parity-Skew); check E[O^5], E[E^3 O], etc.
    p4_ch = {
        "E4": float(np.mean(E_sp ** 4)),
        "6_E2O2": 6.0 * float(np.mean((E_sp ** 2) * (O_sp ** 2))),
        "O4": float(np.mean(O_sp ** 4)),
        "odd_cross_4E3O_4EO3": float(np.mean(4.0 * (E_sp ** 3) * O_sp + 4.0 * E_sp * (O_sp ** 3))),
    }
    assert abs(sum(p4_ch.values()) - m4) < 1e-10

    p6_ch = {
        "E6": float(np.mean(E_sp ** 6)),
        "15_E4O2": 15.0 * float(np.mean((E_sp ** 4) * (O_sp ** 2))),
        "15_E2O4": 15.0 * float(np.mean((E_sp ** 2) * (O_sp ** 4))),
        "O6": float(np.mean(O_sp ** 6)),
        "odd_cross_sum": float(np.mean(6.0 * (E_sp ** 5) * O_sp + 20.0 * (E_sp ** 3) * (O_sp ** 3) + 6.0 * E_sp * (O_sp ** 5))),
    }
    assert abs(sum(p6_ch.values()) - m6) < 1e-10

    return {
        "name": name, "d": d, "M": M, "rate": M ** (1.0 / d), "must_be_indep": must_ind,
        "mu2": mu2,
        "part_a_galois_3ap": {
            "m3ap_full": m3ap_full,
            "galois_03_trunc_err": galois_trunc_err,
            "delta_3ap_rel": delta_3ap_rel,
            "m3ap_crater": m3ap_crater,
            "delta_3ap_crater_rel": delta_3ap_crater_rel,
            "spatial_check_err": spatial_check_err,
        },
        "part_b_p6_crater_and_parity": {
            "m2": m2, "m3": m3, "m4": m4, "m6": m6,
            "crater_m6_actual": crater_m6_actual,
            "crater_m6_share_of_m6": crater_m6_actual / m6 if m6 > 0 else 0.0,
            "gauss_m6_15_m2_3": gauss_m6,
            "m6_over_gauss": m6 / gauss_m6 if gauss_m6 > 0 else 0.0,
            "crater_over_gauss": crater_m6_actual / gauss_m6 if gauss_m6 > 0 else 0.0,
            "wn_gauss_m6_theory": wn_gauss_m6,
            "crater_E_on_C_frac": E_on_C_frac,
            "crater_O_on_C_frac": O_on_C_frac,
            "p4_channels": p4_ch,
            "p6_channels": p6_ch,
            "O6_share_of_m6": p6_ch["O6"] / m6 if m6 > 0 else 0.0,
            "odd_cross_p6_share": p6_ch["odd_cross_sum"] / m6 if m6 > 0 else 0.0,
        },
    }


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 16 — Hat 1 Option 16-B Galois-Doubling 3-AP & p=6 Crater-vs-Cumulants X-Ray ===\n", flush=True)
    # Exact Trap-R325-G10-immune phase transition certification:
    assert abs(R6_STAR_EXACT - 3.30520638) < 1e-6
    crater_th7 = TH7 / 7.0
    c_k2_3 = B_WN_TH7 ** 3
    c_k2k4 = B_WN_TH7 * ((7.0 / TH7) ** 3) * (1.0 + 2.0 * (A2 ** 4)) / (Z_A2 ** 4)
    c_k3_2 = (((7.0 / TH7) ** 2) * (1.0 + 2.0 * (A2 ** 3)) / (Z_A2 ** 3)) ** 2
    c_k6 = ((7.0 / TH7) ** 5) * (1.0 + 2.0 * (A2 ** 6)) / (Z_A2 ** 6)
    assert max(c_k2_3, c_k2k4, c_k3_2, c_k6) < crater_th7
    print(f"Exact R_6^* = {R6_STAR_EXACT:.8f} in (3.25884075, {TH7:.8f})! At TH7: crater={crater_th7:.6f} > "
          f"ALL 4 random cumulants (k2^3={c_k2_3:.6f}, k2k4={c_k2k4:.6f}, k3^2={c_k3_2:.6f}, k6={c_k6:.6f})!\n", flush=True)

    codes = load_c7_and_controls()
    hdr = (
        f"  {'Code Name':32s} | {'d,M':6s} | {'d3AP%':>8s} | {'d3AP_C%':>8s} | "
        f"{'Crat/m6':7s} | {'m6/G6':6s} | {'E_C%':6s} | {'O_C%':6s} | {'O6/m6':6s} | {'OddX6':>7s}"
    )
    print(hdr, flush=True)
    print("  " + "-" * (len(hdr) - 2), flush=True)

    records = []
    max_c7_rate = 0.0
    for nm, d, coords, must_ind in codes:
        rec = analyze_16b(nm, d, coords, must_ind)
        records.append(rec)
        if must_ind:
            max_c7_rate = max(max_c7_rate, rec["rate"])
            assert rec["rate"] <= DEFENSIVE_ALERT_THRESHOLD
        pa = rec["part_a_galois_3ap"]
        pb = rec["part_b_p6_crater_and_parity"]
        print(
            f"  {nm:32s} | {d},{rec['M']:3d}  | {100*pa['delta_3ap_rel']:+7.3f}% | "
            f"{100*pa['delta_3ap_crater_rel']:+7.3f}% | {100*pb['crater_m6_share_of_m6']:6.2f}% | "
            f"{pb['m6_over_gauss']:6.2f} | {100*pb['crater_E_on_C_frac']:5.1f}% | "
            f"{100*pb['crater_O_on_C_frac']:5.1f}% | {100*pb['O6_share_of_m6']:5.1f}% | "
            f"{100*pb['odd_cross_p6_share']:+6.2f}%",
            flush=True,
        )

    out = {
        "cycle": 16,
        "module": "forge16a_option16b_galois3ap_and_p6_crater",
        "elapsed_sec": round(time.time() - t0, 3),
        "constants": {
            "TH7": TH7, "A2": A2, "A2_WN_COEFF": A2_WN_COEFF,
            "B_WN_TH7": B_WN_TH7, "R6_STAR_EXACT": R6_STAR_EXACT,
            "crater_base_at_TH7": crater_th7,
            "all4_random_cumulants_at_TH7": {
                "k2_cubed": c_k2_3, "k2_k4": c_k2k4, "k3_squared": c_k3_2, "k6": c_k6,
            },
        },
        "defensive_alert": bool(max_c7_rate > DEFENSIVE_ALERT_THRESHOLD),
        "max_c7_rate_seen": max_c7_rate,
        "codes": records,
    }
    out_path = os.path.join(OUT_BASE, "forge16a_option16b_galois3ap_and_p6_crater.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n[DONE] Saved {out_path} in {out['elapsed_sec']:.2f}s (max_c7_rate={max_c7_rate:.6f}, defensive_alert={out['defensive_alert']})", flush=True)


if __name__ == "__main__":
    main()
