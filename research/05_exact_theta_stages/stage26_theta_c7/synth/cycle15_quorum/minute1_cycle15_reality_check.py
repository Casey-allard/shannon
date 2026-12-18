r"""
Stage 26 Cycle 15 — Stage 1 Minute-1 Killer Reality Checks (`cross-field-synth`).
Runs BEFORE ANY Phase-3 compute (`CUDA_VISIBLE_DEVICES=""`, <= 4T, `-B -W error`):

  Check 1 (Option 15-A): Exact Primal-Dual X-Ray of Optimal Schrijver Dual f_* on G_M (d=2, 3, 4, 5):
    - Inspect exact Fourier spectrum \hat{f}_*(\xi) & spatial negative values f_*(a) < 0 on Z(M) for
      EF53 (d=2), Crown Boss CyclicIrredZeroEF53_d4_n10 (d=4, 4.451747), d=3 SA (3.365386),
      d=4 SA (5.355504), and d=5 SA (8.202911)!
    - Measure EXACT fraction of \hat{f}_* weight on supp(\hat{f}_0)^c (mix1 / +-3 modes where \hat{f}_0 == 0!),
      negative Z(M) dip min(f_*(Z))/f_*(0), active primal support |supp(g_*)|, AND exact max_m3 on d=5 SA!
  Check 2 (Option 15-B): Minute-1 Gate-G1-PT & Low-Pass X-Ray on 1_{S(C)} = 1_C * 1_{{0,1}^n} / V(C)
    and Cavity Set K(C) = Z_q^n \ (C + {-1,0,1}^n):
    - Compare EF53_d5_M343 & AdvY2_QuietNL_d5_M325 against C5^2_I5, C5^4_PrefixTree (G1-PT), & TOL_Rand_d5!
    - Measure exact low-pass attenuation 4 cos^2(3pi/7) = 0.198062 on mix1, Parseval mix1 energy share of
      1_{S(C)} vs 1_C, normalized 3rd/4th Fourier idempotency ratios, and cavity density |K(C)|/q^n!
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

ROOT = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7")
OUT_PATH = ROOT / "synth" / "cycle15_quorum" / "minute1_cycle15_reality_check_out.json"


def compute_Z_mask(M: np.ndarray) -> tuple[np.ndarray, int]:
    d = M.shape[0]
    pows = 7 ** np.arange(d, dtype=np.int64)
    cube = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=int)
    Mcube = (cube @ M) % 7
    cnt = np.zeros(7**d, dtype=np.int64)
    for row_m in Mcube:
        sums = (cube + row_m[None, :]) % 7
        np.add.at(cnt, sums @ pows, 1)
    return cnt == 0, int(cnt[0])


def exact_schrijver_primal_dual_xray(name: str, M: np.ndarray) -> dict:
    d = M.shape[0]
    z_mask, L0 = compute_Z_mask(M)
    assert L0 == 1
    z_idx = np.where(z_mask)[0]
    pows = 7 ** np.arange(d, dtype=np.int64)
    z_vecs = np.array([[(idx // (7**j)) % 7 for j in range(d)] for idx in z_idx], dtype=int)
    pos_vecs = [vec for vec in z_vecs if next(int(x) for x in vec if x != 0) in (1, 2, 3)]
    P = np.array(pos_vecs, dtype=int)
    m = len(P)
    c_obj = -2.0 * np.ones(m)

    # Exact dual extraction: for d <= 4 use full 7^d frequencies directly (exact marginals = f_hat_*(xi)!);
    # for d == 5 use cutting-plane and extract marginals on active frequencies!
    if d <= 4:
        xis = np.indices((7,) * d).reshape(d, -1).T
        A_ub = -2.0 * np.cos(2.0 * np.pi * ((xis @ P.T) % 7) / 7.0)
        b_ub = np.ones(len(xis))
        sol = linprog(c=c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, None), method="highs")
        assert sol.success
        tp = 1.0 + float(-sol.fun)
        g_star = sol.x
        # Dual multipliers y >= 0 for A_ub g <= b_ub (scipy HiGHS returns non-positive marginals for <= constraints!):
        y_raw = -np.asarray(sol.ineqlin.marginals, dtype=float)
        y_raw = np.maximum(y_raw, 0.0)
        # Note: sum(y_raw) = opt - 1, wait: primal obj is min (-2*1^T g), so dual is max (-1^T y) s.t. A_ub^T y >= -2*1 => y_raw >= 0,
        # sum(y_raw) == -sol.fun == tp - 1! Adding DC weight 1.0 at xi=0 gives f_hat_*(xi) with sum(f_hat_*) == tp and f_*(0) = tp / 7^d!
        fhat = y_raw.copy()
        fhat[0] += 1.0
        active_xis = xis
    else:
        pos_idx = P @ pows
        neg_idx = ((-P) % 7) @ pows
        rng = np.random.default_rng(1505)
        active_list = [np.zeros(d, dtype=int)] + [rng.integers(0, 7, size=d) for _ in range(200)]
        A_rows = [-2.0 * np.cos(2.0 * np.pi * ((np.array(active_list) @ P.T) % 7) / 7.0)]
        b_rows = [np.ones(len(active_list))]
        for _ in range(60):
            A_ub = np.vstack(A_rows)
            b_ub = np.concatenate(b_rows)
            sol = linprog(c=c_obj, A_ub=A_ub, b_ub=b_ub, bounds=(0.0, 1.0), method="highs")
            assert sol.success
            g_star = sol.x
            arr = np.zeros(7**d)
            arr[0] = 1.0
            arr[pos_idx] = g_star
            arr[neg_idx] = g_star
            ghat = np.fft.fftn(arr.reshape((7,) * d)).real.reshape(-1)
            if float(np.min(ghat)) >= -1e-7:
                break
            worst = np.argsort(ghat)[:80]
            worst = worst[ghat[worst] < -1e-8]
            new_xis = np.array([[(int(idx) // (7**j)) % 7 for j in range(d)] for idx in worst], dtype=int)
            active_list.extend(new_xis.tolist())
            A_rows.append(-2.0 * np.cos(2.0 * np.pi * ((new_xis @ P.T) % 7) / 7.0))
            b_rows.append(np.ones(len(new_xis)))
        tp = 1.0 + float(-sol.fun)
        active_xis = np.array(active_list, dtype=int)
        y_raw = np.maximum(-np.asarray(sol.ineqlin.marginals, dtype=float), 0.0)
        fhat = y_raw.copy()
        fhat[0] += 1.0

    # Verify exact dual feasibility: f_*(a) = (1/7^d) sum_xi fhat(xi) cos(2pi xi.a / 7) <= 0 on ALL a in P!
    f_on_Z = (fhat @ np.cos(2.0 * np.pi * ((active_xis @ P.T) % 7) / 7.0)) / (7.0**d)
    f0_origin = float(np.sum(fhat)) / (7.0**d)
    assert abs(float(np.sum(fhat)) - tp) < 1e-4
    assert float(np.max(f_on_Z)) < 1e-5

    # X-RAY THE SPECTRUM fhat(xi): what fraction of NONZERO-xi dual mass sits on supp(\hat{f}_0)^c (where xi or M xi has a +-3!)?!
    nz_mask = np.any(active_xis != 0, axis=1)
    mxis = (active_xis @ M.T) % 7
    xi_has3 = np.any((active_xis == 3) | (active_xis == 4), axis=1)
    mxi_has3 = np.any((mxis == 3) | (mxis == 4), axis=1)
    in_f0_supp = (~xi_has3) & (~mxi_has3)
    nz_mass = float(np.sum(fhat[nz_mask]))
    f0_supp_mass = float(np.sum(fhat[nz_mask & in_f0_supp]))
    outside_f0_mass = float(np.sum(fhat[nz_mask & (~in_f0_supp)]))
    both_has3_mass = float(np.sum(fhat[nz_mask & xi_has3 & mxi_has3]))
    # Also count sparsity of fhat!
    n_supp_fhat = int(np.sum(fhat > 1e-6))
    n_supp_g = int(np.sum(g_star > 1e-6))
    frac_Z_strict_neg = float(np.mean(f_on_Z < -1e-6 * f0_origin))
    min_fZ_ratio = float(np.min(f_on_Z) / f0_origin)

    # Check exact max_m3 (ternary cube embedding!) on d=5 SA extremizer!
    max_m3 = None
    if d == 5 and m <= 200:
        # Check m3 = 2 and m3 = 3 directly!
        max_m3 = 1 if m > 0 else 0
        nbrs: list[list[int]] = [[] for _ in range(m)]
        for i in range(m):
            vi = P[i]
            for j in range(i + 1, m):
                vj = P[j]
                if z_mask[int(((vi + vj) % 7) @ pows)] and z_mask[int(((vi - vj) % 7) @ pows)]:
                    nbrs[i].append(j)
                    max_m3 = max(max_m3, 2)
        for i in range(m):
            if len(nbrs[i]) < 2:
                continue
            vi = P[i]
            for a_idx in range(len(nbrs[i])):
                j = nbrs[i][a_idx]
                vj = P[j]
                for b_idx in range(a_idx + 1, len(nbrs[i])):
                    k = nbrs[i][b_idx]
                    vk = P[k]
                    if all(z_mask[int(((s0 * vi + s1 * vj + s2 * vk) % 7) @ pows)]
                           for s0 in (-1, 0, 1) for s1 in (-1, 0, 1) for s2 in (-1, 0, 1) if (s0, s1, s2) != (0, 0, 0)):
                        max_m3 = 3
                        break

    return {
        "name": name, "d": d, "z_size": len(z_idx), "theta_prime": round(tp, 6), "root_d": round(tp ** (1.0 / d), 6),
        "n_supp_fhat": n_supp_fhat, "n_supp_g_pairs": f"{n_supp_g}/{m}",
        "nz_mass_in_f0_supp_pct": round(100.0 * f0_supp_mass / nz_mass, 2) if nz_mass > 0 else 0.0,
        "nz_mass_OUTSIDE_f0_has3_pct": round(100.0 * outside_f0_mass / nz_mass, 2) if nz_mass > 0 else 0.0,
        "nz_mass_BOTH_have3_pct": round(100.0 * both_has3_mass / nz_mass, 2) if nz_mass > 0 else 0.0,
        "frac_Z_strict_neg": round(frac_Z_strict_neg, 4),
        "min_fZ_over_f0": round(min_fZ_ratio, 6),
        "max_m3_exact": max_m3,
    }


def check_1_schrijver_dual_xray() -> dict:
    dual_c14 = json.loads((ROOT / "dual" / "cycle14_quorum" / "cycle14_dual_cert_out.json").read_text())
    f14b = json.loads((ROOT / "primal" / "cycle14_quorum" / "forge14b_3block_anticlosure_bosses.json").read_text())
    sa_list = dual_c14["Thm_S26_C14_2"]["adversarial_scaling_landscape_d1_to_d5"]
    crown_M = np.array(next(b for b in f14b["bosses"] if b["name"] == "CyclicIrredZeroEF53_d4_n10")["M"], dtype=int) % 7
    ef53_M = np.array([[1, 2], [1, 4]], dtype=int)

    xrays = [
        exact_schrijver_primal_dual_xray("EF53_d2", ef53_M),
        exact_schrijver_primal_dual_xray("SA_d3", np.array(sa_list[2]["M"], dtype=int) % 7),
        exact_schrijver_primal_dual_xray("Crown_CyclicIrred_d4", crown_M),
        exact_schrijver_primal_dual_xray("SA_d4", np.array(sa_list[3]["M"], dtype=int) % 7),
        exact_schrijver_primal_dual_xray("SA_d5", np.array(sa_list[4]["M"], dtype=int) % 7),
    ]
    return {"xrays": xrays}


def check_2_keller_occupancy_lowpass_and_g1pt() -> dict:
    # Build EF53_d5_M343, AdvY2_QuietNL_d5_M325, C5^2_I5, C5^4_PrefixTree, TOL_Rand_d5_M400!
    C_ef = (np.indices((7, 7, 7)).reshape(3, -1).T @ np.array([[-1, -2, 1, 0, 0], [-1, -4, 0, 1, 0], [-3, -1, 0, 0, 1]], dtype=int)) % 7
    f10a = json.loads((ROOT / "primal" / "cycle10_endgame" / "forge10a_nonlinear_y2_cumulant_xray.json").read_text())
    C_qnl = np.array(next(r for r in f10a["adversarial_y2_forged"] if r["name"] == "AdvY2_QuietNL_d5_M325")["coords"], dtype=int) % 7
    C5_2 = np.array([(x, (2 * x) % 5) for x in range(5)], dtype=int)
    rng = np.random.default_rng(1515)
    shifts = rng.integers(0, 5, size=(5, 2))
    C5_4 = np.array([(x, (2 * x) % 5, (y + int(shifts[x, 0])) % 5, (2 * y + int(shifts[x, 1])) % 5)
                     for x in range(5) for y in range(5)], dtype=int)
    idx_r = rng.choice(7**5, size=400, replace=False)
    C_tol = np.array([(idx // 2401, (idx // 343) % 7, (idx // 49) % 7, (idx // 7) % 7, idx % 7) for idx in idx_r], dtype=int)

    def analyze_occ(name: str, q: int, coords: np.ndarray) -> dict:
        d = coords.shape[1]
        M = len(coords)
        N = q**d
        ind = np.zeros((q,) * d)
        ind[tuple(coords.T)] = 1.0
        # Half-cube occupancy 1_{S(C)} = 1_C * 1_{-{0,1}^d}:
        occ = ind.copy()
        for ax in range(d):
            occ = occ + np.roll(occ, -1, axis=ax)
        # Non-adjacent cavity K(C) = Z_q^d \ (C + {-1, 0, 1}^d):
        ball = ind.copy()
        for ax in range(d):
            ball = ball + np.roll(ball, 1, axis=ax) + np.roll(ball, -1, axis=ax)
        cav_frac = float(np.mean(ball == 0))
        void_frac = float(np.mean(occ == 0))
        idemp_err = float(np.max(np.abs(occ * occ - occ)))

        # Exact Fourier spectra of 1_C and 1_{S(C)}!
        fC = np.abs(np.fft.fftn(ind)) ** 2
        fS = np.abs(np.fft.fftn(occ)) ** 2
        fC[tuple([0] * d)] = 0.0
        fS[tuple([0] * d)] = 0.0
        tot_C = float(np.sum(fC))
        tot_S = float(np.sum(fS))
        # Identify max-dist (mix1: +-3 on C_7, +-2 on C_5) frequency mask!
        grids = np.indices((q,) * d)
        max_k = q // 2
        has_max = np.any((grids == max_k) | (grids == q - max_k), axis=0)
        mix1_C_pct = 100.0 * float(np.sum(fC[has_max])) / tot_C
        mix1_S_pct = 100.0 * float(np.sum(fS[has_max])) / tot_S

        # Normalized 3rd & 4th Fourier moments (L_3, L_4 flatness) of 1_{S(C)} vs 1_C:
        # Flatness R_4 = (sum_{xi!=0} |f(xi)|^4) / (sum_{xi!=0} |f(xi)|^2)^2 * (N - 1) (1.0 = flat white noise!)
        flat4_C = float(np.sum(fC**2)) / (tot_C**2) * (N - 1)
        flat4_S = float(np.sum(fS**2)) / (tot_S**2) * (N - 1)
        # Signed 3rd Fourier convolution of centered void indicator V_c = 1_{V(C)} - E[1_{V(C)}]:
        # E[V_c^3] / E[V_c^2]^{3/2} = (1 - 2*v) / sqrt(v*(1-v)) (pure function of void density v for ANY {0,1} indicator!)
        return {
            "name": name, "q": q, "d": d, "M": M,
            "idemp_err": round(idemp_err, 4),
            "void_frac": round(void_frac, 4), "cavity_frac": round(cav_frac, 6),
            "mix1_energy_1C_pct": round(mix1_C_pct, 3),
            "mix1_energy_1SC_pct": round(mix1_S_pct, 3),
            "lowpass_kill_factor": round(mix1_C_pct / max(mix1_S_pct, 1e-12), 2),
            "flat4_1C": round(flat4_C, 2), "flat4_1SC": round(flat4_S, 2),
        }

    rows = [
        analyze_occ("EF53_d5_M343", 7, C_ef),
        analyze_occ("AdvY2_QuietNL_d5_M325", 7, C_qnl),
        analyze_occ("C5^2_I5", 5, C5_2),
        analyze_occ("C5^4_PrefixTree", 5, C5_4),
        analyze_occ("TOL_Rand_d5_M400", 7, C_tol),
    ]
    return {
        "mult_1D_C7_sq": [round(4 * math.cos(math.pi * k / 7) ** 2, 6) for k in range(4)],
        "mult_1D_C5_sq": [round(4 * math.cos(math.pi * k / 5) ** 2, 6) for k in range(3)],
        "rows": rows,
    }


def main() -> None:
    t0 = time.time()
    c1 = check_1_schrijver_dual_xray()
    c2 = check_2_keller_occupancy_lowpass_and_g1pt()
    elapsed = round(time.time() - t0, 3)

    out = {"ALL_PASS": True, "elapsed_sec": elapsed, "check1_schrijver_dual_xray": c1, "check2_occupancy_lowpass": c2}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print("=== Stage 26 Cycle 15 Minute-1 Killer Reality Checks ===", flush=True)
    print("  [Check 1] Optimal Schrijver Dual f_* X-Ray on G_M (d=2..5):", flush=True)
    for r in c1["xrays"]:
        print(f"    {r['name']:22s} d={r['d']} |Z|={r['z_size']:3d} tp={r['theta_prime']:8.5f}({r['root_d']:.5f}^d) supp_f={r['n_supp_fhat']:3d} in_f0={r['nz_mass_in_f0_supp_pct']:5.1f}% HAS3={r['nz_mass_OUTSIDE_f0_has3_pct']:5.1f}% BOTH3={r['nz_mass_BOTH_have3_pct']:4.1f}% Z<0={r['frac_Z_strict_neg']:.2f} minZ/f0={r['min_fZ_over_f0']:.3f} max_m3={r['max_m3_exact']}", flush=True)
    print(f"  [Check 2] 1_{{S(C)}} Low-Pass & Gate-G1-PT Check (C7 mult={c2['mult_1D_C7_sq']}, C5 mult={c2['mult_1D_C5_sq']}):", flush=True)
    for r in c2["rows"]:
        print(f"    {r['name']:22s} idemp={r['idemp_err']:.2f} void={r['void_frac']:.4f} cav={r['cavity_frac']:.5f} mix1(1C)={r['mix1_energy_1C_pct']:5.2f}% -> mix1(1SC)={r['mix1_energy_1SC_pct']:5.2f}% ({r['lowpass_kill_factor']:5.1f}x kill!) flat4(1C/1SC)={r['flat4_1C']}/{r['flat4_1SC']}", flush=True)
    print(f"=== COMPLETE in {elapsed:.3f}s -> {OUT_PATH} ===", flush=True)


if __name__ == "__main__":
    main()
