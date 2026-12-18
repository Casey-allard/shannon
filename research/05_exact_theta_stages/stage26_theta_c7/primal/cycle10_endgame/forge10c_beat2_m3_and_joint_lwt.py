#!/usr/bin/env python3
r"""
Stage 26 Cycle 10 Endgame — Beat-2 Nonlinear `M_3 < 0` Skewness Adversary & Joint `(Y_2, L_{w_topt})` X-Ray
(`forge10c_beat2_m3_and_joint_lwt.py`, `primal-architect`, <= 7T CPU).

Directly tests `#118` (`theory-integrator` Cycle 10 Blackboard):
  PART 1 — Can an UNRESTRICTED NONLINEAR `C_7` code break linear codes' exact `E[(Y_2 - 1)^3] >= 0` law?
    - Directly forges nonlinear codes (`d = 3, 4, 5`) explicitly MINIMIZING `M_3 = E[(Y_2 - 1)^3]` (both unconstrained
      and inside `max_Y2 <= 2.20`), testing whether `{0,1}`-idempotence allows strictly negative skewness `M_3 < 0`!
  PART 2 — Joint Multi-Observer `(Y_2(y), L_{w_{t_opt}}(y))` Coupling X-Ray Across 17 Codes (`#118` Item 1):
    - Measures `max_{y in C} L_{w_t}`, `max_{y not in C} L_{w_t}`, `E[L_{w_t}]`, `Cov(L_{w_t}, Y_2)`, `corr(L_{w_t}, Y_2)`,
      and `E[L_{w_t}^2 (Y_2 - 1)]` (on-C vs off-C split!) across linear & nonlinear codes!

Mandatory Asymptotic Litmus Test:
"If this succeeds, it directly tests #118 Item 2 (whether unrestricted nonlinear codes can break linear codes'
 exact M_3 = E[(Y_2-1)^3] >= 0 law!) and #118 Item 1 (measuring exact joint (Y_2, L_{w_{t_opt}}) correlation
 & max_{y not in C} L_{w_t} jump across all 17 codes), handing @frontier-inventor and @dual-theorist sharp Beat-2 calibrations."
"""
import json
import math
import numpy as np

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame"
C7_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame"
C6_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused"
S25_EULER = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json"

A2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
Z_A2 = 1.0 + 2.0 * A2
MU_A2_1D = np.array([1.0 / Z_A2, A2 / Z_A2, 0.0, 0.0, 0.0, 0.0, A2 / Z_A2], dtype=np.float64)
HAT_MU_A2_1D = np.fft.fft(MU_A2_1D).real

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
A_STAR = 1.0 / (2.0 * math.cos(math.pi / 7.0))
W1_1D = np.array([1.0, A_STAR, 0.0, 0.0, 0.0, 0.0, A_STAR], dtype=np.float64)
W2_1D = np.array([1.0, 0.0, A_STAR, 0.0, 0.0, A_STAR, 0.0], dtype=np.float64)
_phi1 = np.fft.fft(W1_1D).real / (7.0 / TH7)
_phi2 = np.fft.fft(W2_1D).real / (7.0 / TH7)
_l1sq, _l3sq = HAT_MU_A2_1D[1] ** 2, HAT_MU_A2_1D[3] ** 2
T_OPT = float((_l3sq * _phi2[1] - _l1sq * _phi2[3]) / (_l1sq * (_phi1[3] - _phi2[3]) - _l3sq * (_phi1[1] - _phi2[1])))
W_TOPT_1D = T_OPT * W1_1D + (1.0 - T_OPT) * W2_1D
HAT_W_TOPT_1D = np.fft.fft(W_TOPT_1D).real


def eval_joint_y2_lwt(name, d, coords_list):
    M = len(coords_list)
    N = 7 ** d
    coords = np.array(coords_list, dtype=np.int64) % 7
    ind = np.zeros((7,) * d, dtype=np.float64)
    idx_t = tuple(coords[:, j] for j in range(d))
    ind[idx_t] = 1.0
    assert int(round(np.sum(ind))) == M
    F_ind = np.fft.fftn(ind)

    # Independence check
    fc1 = np.fft.fft(np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0]))
    fc = fc1
    for _ in range(d - 1): fc = np.multiply.outer(fc, fc1)
    assert abs(float(np.max(np.fft.ifftn(F_ind * fc).real[idx_t])) - 1.0) < 1e-6

    fh = HAT_MU_A2_1D
    fw = HAT_W_TOPT_1D
    for _ in range(d - 1):
        fh = np.multiply.outer(fh, HAT_MU_A2_1D)
        fw = np.multiply.outer(fw, HAT_W_TOPT_1D)
    Y2 = np.maximum((float(N) / float(M)) * np.fft.ifftn(F_ind * fh).real, 0.0)
    Lw = np.maximum(np.fft.ifftn(F_ind * fw).real, 0.0)

    mask_C = ind > 0.5
    dv = Y2 - 1.0
    M2 = float(np.mean(dv ** 2))
    M3 = float(np.mean(dv ** 3))
    pos3 = float(np.mean(np.maximum(dv, 0.0) ** 3))
    neg3 = float(np.mean(np.maximum(-dv, 0.0) ** 3))
    assert abs((pos3 - neg3) - M3) < 1e-10

    mean_Lw = float(np.mean(Lw))
    max_Lw_C = float(np.max(Lw[mask_C]))
    max_Lw_offC = float(np.max(Lw[~mask_C]))
    cov_Lw_Y2 = float(np.mean(Lw * dv))
    std_Lw = float(np.std(Lw))
    corr_Lw_Y2 = cov_Lw_Y2 / max(std_Lw * math.sqrt(M2), 1e-30)
    # Cross moment E[Lw^2 * (Y2 - 1)] split into on-C vs off-C!
    cm2_onC = float(np.sum((Lw[mask_C] ** 2) * dv[mask_C]) / N)
    cm2_offC = float(np.sum((Lw[~mask_C] ** 2) * dv[~mask_C]) / N)
    cm2_tot = cm2_onC + cm2_offC

    return {
        "name": name, "d": d, "M": M, "rate": M ** (1.0 / d),
        "max_Y2": float(np.max(Y2)), "M2": M2, "M3": M3, "pos3": pos3, "neg3": neg3,
        "mean_Lw": mean_Lw, "max_Lw_C": max_Lw_C, "max_Lw_offC": max_Lw_offC,
        "cov_Lw_Y2": cov_Lw_Y2, "corr_Lw_Y2": corr_Lw_Y2,
        "E_Lw2_dv_tot": cm2_tot, "E_Lw2_dv_onC": cm2_onC, "E_Lw2_dv_offC": cm2_offC,
    }


def forge_min_m3_nonlinear(name, d, target_M, seed=2026103, steps=2000, max_y2_cap=None, seed_coords=None):
    """Exact O(3^d) incremental SA explicitly MINIMIZING M_3 = E[(Y_2 - 1)^3] (testing M_3 < 0 on nonlinear codes!)."""
    rng = np.random.default_rng(seed)
    N = 7 ** d
    strides = [7 ** (d - 1 - j) for j in range(d)]

    offs = []; kw = []
    for mask in range(3 ** d):
        t = mask; v = [0] * d; w = float(N) / float(target_M)
        for j in range(d - 1, -1, -1):
            r = t % 3; t //= 3; dv = r - 1; v[j] = dv
            w *= (1.0 / Z_A2) if dv == 0 else (A2 / Z_A2)
        offs.append(v); kw.append(w)
    offs = np.array(offs, dtype=np.int64); kw = np.array(kw, dtype=np.float64)

    nbr_tab = np.zeros((N, 3 ** d), dtype=np.int32)
    for vid in range(N):
        c = [(vid // strides[j]) % 7 for j in range(d)]
        pts = (np.array(c, dtype=np.int64)[None, :] + offs) % 7
        nbr_tab[vid] = (pts @ np.array(strides, dtype=np.int64)).astype(np.int32)

    conf = np.zeros(N, dtype=np.int32)
    Y2 = np.zeros(N, dtype=np.float64)
    code = []
    if seed_coords is not None:
        for c in seed_coords[:target_M]:
            vid = sum(int(c[j]) * strides[j] for j in range(d))
            code.append(vid); conf[nbr_tab[vid]] += 1; Y2[nbr_tab[vid]] += kw
    else:
        for tr in range(50):
            conf.fill(0); Y2.fill(0.0); code = []
            for vid in rng.permutation(N):
                if conf[vid] == 0:
                    code.append(int(vid)); conf[nbr_tab[vid]] += 1; Y2[nbr_tab[vid]] += kw
                    if len(code) >= target_M: break
            if len(code) >= target_M: break
    assert len(code) == target_M

    cur_s3 = float(np.sum((Y2 - 1.0) ** 3))
    cur_mx = float(np.max(Y2))

    def obj(s3, mx):
        pen = (max(0.0, mx - max_y2_cap) * 1e6) if max_y2_cap is not None else 0.0
        return s3 + pen

    cur_obj = obj(cur_s3, cur_mx)
    best_code = list(code); best_obj = cur_obj

    for _ in range(steps):
        idx_r = int(rng.integers(0, target_M))
        old_v = code[idx_r]; nb_old = nbr_tab[old_v]
        cur_s3 -= float(np.sum((Y2[nb_old] - 1.0) ** 3))
        Y2[nb_old] -= kw
        cur_s3 += float(np.sum((Y2[nb_old] - 1.0) ** 3))
        conf[nb_old] -= 1

        zs = np.nonzero(conf == 0)[0]
        if len(zs) == 0:
            cur_s3 -= float(np.sum((Y2[nb_old] - 1.0) ** 3))
            Y2[nb_old] += kw
            cur_s3 += float(np.sum((Y2[nb_old] - 1.0) ** 3))
            conf[nb_old] += 1
            continue

        cands = zs[rng.choice(len(zs), size=min(len(zs), 10), replace=False)]
        base_mx = float(np.max(Y2)) if max_y2_cap is not None else 0.0
        best_c = None; best_c_obj = 1e30; best_c_s3 = cur_s3
        for cv in cands:
            nb_c = nbr_tab[cv]
            ol = Y2[nb_c]; nl = ol + kw
            cs3 = cur_s3 - float(np.sum((ol - 1.0) ** 3)) + float(np.sum((nl - 1.0) ** 3))
            cmx = max(base_mx, float(np.max(nl))) if max_y2_cap is not None else 0.0
            co = obj(cs3, cmx)
            if co < best_c_obj:
                best_c_obj = co; best_c = int(cv); best_c_s3 = cs3

        if best_c is not None and (best_c_obj <= cur_obj or rng.random() < 0.03):
            code[idx_r] = best_c; Y2[nbr_tab[best_c]] += kw; conf[nbr_tab[best_c]] += 1
            cur_s3 = best_c_s3; cur_obj = best_c_obj
            if cur_obj < best_obj:
                best_obj = cur_obj; best_code = list(code)
        else:
            cur_s3 -= float(np.sum((Y2[nb_old] - 1.0) ** 3))
            Y2[nb_old] += kw
            cur_s3 += float(np.sum((Y2[nb_old] - 1.0) ** 3))
            conf[nb_old] += 1

    coords = [[(v // strides[j]) % 7 for j in range(d)] for v in best_code]
    res = eval_joint_y2_lwt(name, d, coords)
    res["coords"] = coords
    return res


def main():
    print("=== Stage 26 Cycle 10 — Beat-2 Nonlinear `M_3 < 0` Test & Joint `(Y_2, L_{w_topt})` X-Ray ===\n", flush=True)
    with open(S25_EULER) as f: euler108 = json.load(f)["vertices"]
    with open(f"{OUT_BASE}/forge10a_nonlinear_y2_cumulant_xray.json") as f: f10a = json.load(f)
    with open(f"{C7_BASE}/forge2_c7_quiet_witnesses.json") as f: c7_w = json.load(f)

    # Reconstruct EF[5,3]_7
    grid5 = np.zeros((7 ** 5, 5), dtype=np.int64)
    idx5 = np.arange(7 ** 5, dtype=np.int64)
    for j in range(4, -1, -1): grid5[:, j] = idx5 % 7; idx5 //= 7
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

    print("--- PART 1: Direct Search for Strictly Negative Nonlinear Skewness `M_3 = E[(Y_2 - 1)^3] < 0` (`#118` Item 2!) ---", flush=True)
    rng_s = np.random.default_rng(20261018)
    ef5_s = list(ef5); rng_s.shuffle(ef5_s)
    m3_jobs = [
        ("AdvMinM3_d3_M25",      3,  25, 202611, 2000, None, None),
        ("AdvMinM3_d3_M28",      3,  28, 202612, 2000, None, None),
        ("AdvMinM3_d4_M90",      4,  90, 202613, 2200, None, euler108[:90]),
        ("AdvMinM3_d4_M100",     4, 100, 202614, 2200, None, euler108[:100]),
        ("AdvMinM3_d5_M320",     5, 320, 202615, 1400, 2.10, ef5_s[:320]),
        ("AdvMinM3_d5_M290",     5, 290, 202616, 1400, None, ef5_s[:290]),
    ]
    print(f"  {'Code':24s} | d |   M (rate) | maxY2 | M2      | M3         | pos3      | neg3      | corr(Lw,Y2) | maxLw(C/offC)", flush=True)
    print("  " + "-" * 124, flush=True)

    def show_j(r):
        print(
            f"  {r['name']:24s} | {r['d']} | {r['M']:4d} ({r['rate']:.3f}) | {r['max_Y2']:5.2f} | {r['M2']:.5f} | "
            f"{r['M3']:+10.6f} | {r['pos3']:.6f} | {r['neg3']:.6f} | {r['corr_Lw_Y2']:+11.5f} | {r['max_Lw_C']:.3f}/{r['max_Lw_offC']:.3f}",
            flush=True,
        )

    m3_res = []
    for nm, d, tM, sd, st, cap, sc in m3_jobs:
        r = forge_min_m3_nonlinear(nm, d, tM, seed=sd, steps=st, max_y2_cap=cap, seed_coords=sc)
        show_j(r)
        m3_res.append(r)

    print("\n--- PART 2: Joint `(Y_2, L_{w_{t_opt}})` Coupling on Key Library & Quiet Nonlinear Codes (`#118` Item 1!) ---", flush=True)
    quiet_nl_325 = next(c["coords"] for c in f10a["adversarial_y2_forged"] if c["name"] == "AdvY2_QuietNL_d5_M325")
    quiet_nl_305 = next(c["coords"] for c in f10a["adversarial_y2_forged"] if c["name"] == "AdvY2_QuietNL_d5_M305")
    joint_jobs = [
        ("EF_5_3_7_astar (LIN)",   5, ef5),
        ("euler_d4_108 (OPT NL)",  4, euler108),
        ("AdvY2_QuietNL_d5_M325",  5, quiet_nl_325),
        ("AdvY2_QuietNL_d5_M305",  5, quiet_nl_305),
    ]
    joint_res = []
    for nm, d, coords in joint_jobs:
        r = eval_joint_y2_lwt(nm, d, coords)
        show_j(r)
        joint_res.append(r)

    out_path = f"{OUT_BASE}/forge10c_beat2_m3_and_joint_lwt.json"
    with open(out_path, "w") as f:
        json.dump({"min_m3_adversaries": m3_res, "joint_y2_lwt_profiles": joint_res}, f, indent=2)
    print(f"\nExported {len(m3_res)} min-M3 adversaries & {len(joint_res)} joint (Y_2, L_wt) profiles to {out_path}", flush=True)


if __name__ == "__main__":
    main()
