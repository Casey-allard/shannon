#!/usr/bin/env python3
r"""
Stage 26 Cycle 17 Quorum — Hat 1 Option 17-B2 & 17-B3 Tensor-Stable Nonlinear X-Ray
& Liouville-Decay Algebraic-Norm Red-Team (`forge17a_option17b_tensor_stable_xray.py`, `<= 7T` CPU).

Mandatory Asymptotic Litmus Test:
  If this succeeds, it moves the certified asymptotic corridor
  `3.258840066218353 <= Theta(C_7) <= 3.317667207395` on the unrestricted nonlinear track
  (`Option 17-B2/B3`) by testing exact 100%-tensor-invariant nonlinear `Phi_{q_3}(C)`,
  additive energy `E(C)`, disjoint hypercube packing `A(C) = C + {0,1}^n` Galois 3-AP,
  AND exact tensor-stable `Phi_Lov(C)` + algebraic-norm Liouville floor
  `|P_x(t_1)-1| |P_x(t_2)-1| |P_x(t_3)-1| >= 1` + Width-4 `N_4` across 12 physical C_7 codes
  vs G1-PT (`C5^4_Product_I5x2`, `C5^4_NonProd_PrefixTree`), `TOL_Rand`, and `TOL_Filt`.

Strictly obeys Cycle 17 Unanimous Kills K17-1 & K17-2 (ZERO Y_2 m_2/m_6 upper-bound chasing,
ZERO circulant 3-tensor CVZ recompute).
"""

import json
import math
import os
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "7")

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle17_quorum"
os.makedirs(OUT_BASE, exist_ok=True)
DEFENSIVE_ALERT_THRESHOLD = 3.258840750759

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
# Exact 3 Galois conjugates of t^3 - 2t^2 - t + 1 = 0 on C_7:
T1_LOV = 1.0 / (2.0 * math.cos(math.pi / 7.0))          # +0.5549581320873712
T2_CONJ = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))  # -0.8019377358048383
T3_A2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))    # +2.246979603717467
# Verify exact cubic roots (Vieta: sum=2, pair-sum=-1, prod=-1!)
assert abs((T1_LOV + T2_CONJ + T3_A2) - 2.0) < 1e-13
assert abs((T1_LOV * T2_CONJ + T2_CONJ * T3_A2 + T3_A2 * T1_LOV) + 1.0) < 1e-13
assert abs((T1_LOV * T2_CONJ * T3_A2) + 1.0) < 1e-13

C5_T1_LOV = 1.0 / (2.0 * math.cos(math.pi / 5.0))       # 0.6180339887498949
COS_2PI_7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
Q3_7 = ((1.0 + 2.0 * COS_2PI_7) / 3.0) ** 2
COS_2PI_5 = np.array([math.cos(2.0 * math.pi * k / 5.0) for k in range(5)], dtype=np.float64)
Q3_5 = ((1.0 + 2.0 * COS_2PI_5) / 3.0) ** 2


def verify_cycle_indep(coords, mod_m):
    arr = np.array(coords, dtype=np.int64) % mod_m
    M, d = arr.shape
    assert len(set(map(tuple, arr.tolist()))) == M
    for i in range(M):
        diffs = (arr[i + 1:] - arr[i]) % mod_m
        adj = (diffs == 0) | (diffs == 1) | (diffs == mod_m - 1)
        if np.any(np.all(adj, axis=1)):
            raise AssertionError(f"Dependent pair in C_{mod_m}^{d} at {i}")
    return arr


def conv_prod_grid(ind, k1d):
    d = ind.ndim
    hk = np.fft.fft(k1d)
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
    k_lov = np.array([1.0, T1_LOV, 0.0, 0.0, 0.0, 0.0, T1_LOV])
    cur_set = set(int(x) for x in chosen)
    for _ in range(80):
        La = conv_prod_grid(ind, k_lov)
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


def load_all_codes():
    codes = []
    with open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k3_33.json") as f:
        w3_d = json.load(f)
    w3 = w3_d["words"] if isinstance(w3_d, dict) and "words" in w3_d else w3_d
    codes.append(("C7^3_opt33", 7, 3, [[int(z) % 7 for z in row] for row in w3], True))

    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json") as f:
        codes.append(("euler_d4_108", 7, 4, json.load(f)["vertices"], True))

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
    codes.append(("EF_5_3_7_astar", 7, 5, ef5, True))

    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame/forge10a_nonlinear_y2_cumulant_xray.json") as f:
        for r in json.load(f)["adversarial_y2_forged"]:
            if r["name"] in ("AdvY2_QuietNL_d5_M325", "AdvY2_QuietNL_d5_M305", "AdvY2_MaxK10_Quiet_d5_M315", "AdvY2_MinM10_d4_M96"):
                codes.append((r["name"], 7, r["d"], r["coords"], True))
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum/forge11a_galois_triad_and_mirror_atom.json") as f:
        for r in json.load(f)["adversarial_q1_q2_forged"]:
            codes.append((r["name"], 7, r["d"], r["coords"], True))
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle12_quorum/forge12a_option12a_subcube_and_z3_adversaries.json") as f:
        for r in json.load(f)["forged_option12a_adversaries"]:
            codes.append((r["name"], 7, r["d"], r["coords"], True))

    # C_5 controls (including single I_5 to verify EXACT tensor invariance I_5 vs I_5^2!)
    I5 = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    codes.append(("C5^2_I5_base", 5, 2, [list(a) for a in I5], True))
    codes.append(("C5^4_Product_I5x2", 5, 4, [list(a + b) for a in I5 for b in I5], True))
    shifts = [(0, 0), (1, 0), (2, 3), (3, 1), (4, 2)]
    flips = [1, 1, -1, 1, -1]
    c5_tree = [
        [a[0], a[1], (flips[idx_a] * bx + shifts[idx_a][0]) % 5, (by + shifts[idx_a][1]) % 5]
        for idx_a, a in enumerate(I5) for bx, by in I5
    ]
    codes.append(("C5^4_NonProd_PrefixTree", 5, 4, c5_tree, True))

    rng_r = np.random.default_rng(20261400)
    codes.append(("TOL_Rand_d5_M400", 7, 5, grid5[rng_r.choice(7 ** 5, size=400, replace=False)].tolist(), False))
    codes.append(("TOL_Filt_d5_M400", 7, 5, build_tol_filt_d5(grid5), False))
    return codes


def analyze_tensor_stable_17b(name, mod_m, d, coords, must_ind):
    arr = verify_cycle_indep(coords, mod_m) if must_ind else (np.array(coords, dtype=np.int64) % mod_m)
    M = arr.shape[0]
    Nm = mod_m ** d
    shape = (mod_m,) * d
    ind = np.zeros(shape, dtype=np.float64)
    for row in arr:
        ind[tuple(int(x) for x in row)] = 1.0

    F_hat = np.fft.fftn(ind)
    P_C = (np.abs(F_hat) ** 2) / float(M * M)  # P_C(0) == 1, sum P_C == Nm / M!

    # === Part A (17-B2): 100% Tensor-Invariant Phi_{q_3}(C), E(C), & A(C)=C+{0,1}^d Galois 3-AP ===
    q3_1d = Q3_7 if mod_m == 7 else Q3_5
    q3_nd = q3_1d
    for _ in range(d - 1):
        q3_nd = np.multiply.outer(q3_nd, q3_1d)
    phi_q3_pow = float(np.sum(P_C * q3_nd))
    phi_q3 = phi_q3_pow ** (1.0 / d)

    # Spatial check: E(C, B_1) = sum_u (1_C * 1_{B_1})(u)^2 -> Nm * E(C, B_1) / (M^2 * 3^{2d}) == phi_q3_pow!
    k_b1 = np.zeros(mod_m, dtype=np.float64); k_b1[0] = 1.0; k_b1[1] = 1.0; k_b1[-1] = 1.0
    cb1 = np.rint(conv_prod_grid(ind, k_b1)).astype(np.int64)
    phi_q3_spatial_pow = float(Nm) * float(np.sum(cb1.astype(np.float64) ** 2)) / float((M ** 2) * (9 ** d))
    assert abs(phi_q3_pow - phi_q3_spatial_pow) < 1e-11

    # Exact tensor-invariant additive energy E(C) = (sum P_C(xi)^2)^{1/d} = (Nm * E(C) / M^4)^{1/d}!
    # Wait: check normalization in #273: EF53 gives 2.1779 = (7^5 / 343^?) -> let's check sum P_C^2!
    # On linear EF53: P_C(xi) = 1 for 49 dual words, 0 else -> sum P_C^2 = 49 = 7^2 -> 49^{1/5} = 2.177906!! EXACT MATCH!!
    add_energy_rate = float(np.sum(P_C ** 2)) ** (1.0 / d)

    # Disjoint hypercube packing A(C) = C + {0, 1}^d
    k_01 = np.zeros(mod_m, dtype=np.float64); k_01[0] = 1.0; k_01[1] = 1.0
    a_mult = np.rint(conv_prod_grid(ind, k_01)).astype(np.int64)
    max_cube_occ = int(np.max(a_mult))
    a_ind = (a_mult > 0).astype(np.float64)
    a_density = float(np.mean(a_ind))
    if must_ind:
        assert max_cube_occ == 1 and abs(a_density - (M * (2 ** d)) / float(Nm)) < 1e-12

    # Galois-doubling 3-AP on A(C): S_3AP(A) / (Nm^2 * a_density^3)
    A_hat = np.fft.fftn(a_ind)
    idx_m2 = np.array([(-2 * j) % mod_m for j in range(mod_m)], dtype=np.int64)
    A_hat_m2 = A_hat
    for ax in range(d):
        A_hat_m2 = np.take(A_hat_m2, idx_m2, axis=ax)
    s3ap_A = float(np.sum((A_hat ** 2) * A_hat_m2).real) / float(Nm)
    s3ap_A_ratio = s3ap_A / (float(Nm) * float(Nm) * (a_density ** 3))

    # === Part B (17-B3): 100% Tensor-Stable Phi_Lov(C), Galois Algebraic-Norm Liouville Floor, & Width-4 N_4 ===
    t1 = T1_LOV if mod_m == 7 else C5_T1_LOV
    z1 = 1.0 + 2.0 * t1
    k_lov = np.zeros(mod_m, dtype=np.float64); k_lov[0] = 1.0; k_lov[1] = t1; k_lov[-1] = t1
    Y_lov = conv_prod_grid(ind, k_lov)
    mu_lov = float(M) * (z1 ** d) / float(Nm)
    phi_lov = float(np.mean((Y_lov / mu_lov) ** 2)) ** (1.0 / d)
    th_m = TH7 if mod_m == 7 else TH5
    rate = M ** (1.0 / d)
    if must_ind:
        assert phi_lov >= 1.0 - 1e-12 and phi_lov <= (th_m / rate) + 1e-11

    # Tensor-additive KL divergence (1/d) D_KL(u_C * nu_Lov || Unif)
    p_lov = np.maximum(Y_lov, 0.0) / float(np.sum(np.maximum(Y_lov, 0.0)))
    pos_l = p_lov > 1e-15
    dkl_lov_per_d = float(np.sum(p_lov[pos_l] * np.log(p_lov[pos_l] * Nm))) / float(d)

    # Exact Galois-Conjugate Algebraic-Norm Liouville Audit (C_7 physical codes!)
    liouville = None
    if mod_m == 7 and must_ind:
        k_t2 = np.array([1.0, T2_CONJ, 0.0, 0.0, 0.0, 0.0, T2_CONJ])
        k_t3 = np.array([1.0, T3_A2, 0.0, 0.0, 0.0, 0.0, T3_A2])
        P_t2 = conv_prod_grid(ind, k_t2)
        P_t3 = conv_prod_grid(ind, k_t3)
        off_c = (ind < 0.5)
        a1 = Y_lov[off_c] - 1.0
        a2 = P_t2[off_c] - 1.0
        a3 = P_t3[off_c] - 1.0
        norms = a1 * a2 * a3
        norm_int = np.rint(norms)
        max_int_err = float(np.max(np.abs(norms - norm_int)))
        assert max_int_err < 1e-7, f"Algebraic norm not integer on {name}: {max_int_err}"
        # NonPerronBarrier check: NO off-C observer has norm == 0 (i.e. Y_lov(x) != 1 for ALL x not in C!)
        min_abs_norm = int(np.min(np.abs(norm_int)))
        assert min_abs_norm >= 1, f"Found Y_lov(x) == 1 off C on {name}!"
        abs_a1 = np.abs(a1)
        liouv_floors = 1.0 / (np.abs(a2) * np.abs(a3))
        min_idx = int(np.argmin(abs_a1))
        # Also verify exact Subcube-Kraft P_x(1/2) <= 1!
        k_half = np.array([1.0, 0.5, 0.0, 0.0, 0.0, 0.0, 0.5])
        P_half = conv_prod_grid(ind, k_half)
        assert float(np.max(P_half)) <= 1.0 + 1e-11
        liouville = {
            "max_norm_int_err": max_int_err,
            "min_abs_int_norm_offC": min_abs_norm,
            "frac_unit_norm_eq_1": float(np.mean(np.abs(norm_int) == 1)),
            "min_abs_YLov_minus_1_offC": float(abs_a1[min_idx]),
            "liouville_floor_at_min_obs": float(liouv_floors[min_idx]),
            "median_abs_YLov_minus_1_offC": float(np.median(abs_a1)),
            "median_liouville_floor": float(np.median(liouv_floors)),
            "min_obs_ratio_actual_over_floor": float(abs_a1[min_idx] / liouv_floors[min_idx]),
        }

    # Exact Width-4 Box Discrepancy N_4 (C_7: sliding {0,1,2,3}^d; C_5: sliding {0,1,2}^d!)
    k_w = np.zeros(mod_m, dtype=np.float64)
    w_len = 4 if mod_m == 7 else 3
    k_w[:w_len] = 1.0
    Nw = np.rint(conv_prod_grid(ind, k_w)).astype(np.int64)
    max_Nw = int(np.max(Nw))
    max_Nw_root_d = max_Nw ** (1.0 / d)

    return {
        "name": name, "mod_m": mod_m, "d": d, "M": M, "rate": rate, "must_be_indep": must_ind,
        "part_a_17b2": {
            "phi_q3": phi_q3,
            "add_energy_rate": add_energy_rate,
            "max_cube_occ": max_cube_occ,
            "A_density": a_density,
            "A_s3ap_over_cubing": s3ap_A_ratio,
        },
        "part_b_17b3": {
            "phi_lov": phi_lov,
            "phi_lov_ub_th_over_R": th_m / rate,
            "dkl_lov_per_d": dkl_lov_per_d,
            "liouville_galois_norm": liouville,
            "max_Nw": max_Nw,
            "max_Nw_root_d": max_Nw_root_d,
        },
    }


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 17 — Hat 1 Option 17-B2/B3 Tensor-Stable Nonlinear & Liouville X-Ray ===\n", flush=True)
    codes = load_all_codes()
    hdr = (
        f"  {'Code Name':30s} | {'m,d,M':9s} | {'Phi_q3':7s} | {'E(C)':6s} | {'A_3AP':6s} | "
        f"{'Phi_Lov':7s} | {'KL/d':7s} | {'min|Y-1|':8s} | {'Flr@min':8s} | {'N4^1/d':6s}"
    )
    print(hdr, flush=True)
    print("  " + "-" * (len(hdr) - 2), flush=True)

    records = []
    max_c7_rate = 0.0
    for nm, mod_m, d, coords, must_ind in codes:
        rec = analyze_tensor_stable_17b(nm, mod_m, d, coords, must_ind)
        records.append(rec)
        if mod_m == 7 and must_ind:
            max_c7_rate = max(max_c7_rate, rec["rate"])
            assert rec["rate"] <= DEFENSIVE_ALERT_THRESHOLD
        pa = rec["part_a_17b2"]
        pb = rec["part_b_17b3"]
        lv = pb["liouville_galois_norm"]
        m1_s = f"{lv['min_abs_YLov_minus_1_offC']:8.5f}" if lv else "      --"
        fl_s = f"{lv['liouville_floor_at_min_obs']:8.5f}" if lv else "      --"
        print(
            f"  {nm:30s} | {mod_m},{d},{rec['M']:3d}  | {pa['phi_q3']:7.5f} | {pa['add_energy_rate']:6.4f} | "
            f"{pa['A_s3ap_over_cubing']:6.4f} | {pb['phi_lov']:7.5f} | {pb['dkl_lov_per_d']:7.5f} | "
            f"{m1_s} | {fl_s} | {pb['max_Nw_root_d']:6.4f}",
            flush=True,
        )

    # Verify EXACT tensor invariance I_5 vs I_5^2 AND C5^4_NonProd_PrefixTree Phi_Lov == 1.00000!
    r_i5 = next(r for r in records if r["name"] == "C5^2_I5_base")
    r_i52 = next(r for r in records if r["name"] == "C5^4_Product_I5x2")
    r_pt = next(r for r in records if r["name"] == "C5^4_NonProd_PrefixTree")
    assert abs(r_i5["part_a_17b2"]["phi_q3"] - r_i52["part_a_17b2"]["phi_q3"]) < 1e-12
    assert abs(r_i5["part_a_17b2"]["add_energy_rate"] - r_i52["part_a_17b2"]["add_energy_rate"]) < 1e-12
    assert abs(r_i5["part_b_17b3"]["phi_lov"] - 1.0) < 1e-12
    assert abs(r_i52["part_b_17b3"]["phi_lov"] - 1.0) < 1e-12
    assert abs(r_pt["part_b_17b3"]["phi_lov"] - 1.0) < 1e-12
    print("\n[PASS] Exact tensor invariance verified: I_5 == I_5^2 on Phi_q3, E(C), Phi_Lov == 1.00000 (and C5^4_NonProd_PrefixTree == 1.00000)!", flush=True)

    out = {
        "cycle": 17,
        "module": "forge17a_option17b_tensor_stable_xray",
        "elapsed_sec": round(time.time() - t0, 3),
        "constants": {
            "TH7": TH7, "T1_LOV": T1_LOV, "T2_CONJ": T2_CONJ, "T3_A2": T3_A2,
            "WIDTH4_F9B1_BOUND": 32.0 / 17.0,
        },
        "defensive_alert": bool(max_c7_rate > DEFENSIVE_ALERT_THRESHOLD),
        "max_c7_rate_seen": max_c7_rate,
        "codes": records,
    }
    out_path = os.path.join(OUT_BASE, "forge17a_option17b_tensor_stable_xray.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"[DONE] Saved {out_path} in {out['elapsed_sec']:.2f}s (max_c7_rate={max_c7_rate:.6f}, defensive_alert={out['defensive_alert']})", flush=True)


if __name__ == "__main__":
    main()
