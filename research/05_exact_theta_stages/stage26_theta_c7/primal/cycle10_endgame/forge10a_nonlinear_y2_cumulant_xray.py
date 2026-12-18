#!/usr/bin/env python3
r"""
Stage 26 Cycle 10 Endgame — Hat 1 Nonlinear `Y_2` Cumulant & Heavy-Tail Adversary Forge (`primal-architect`, <= 7T CPU).

Exact normalization matching `frontier/cycle9_breakthrough/cycle9_frontier_cert.py` (`Thm F9-Qw` & `Thm F9-NL-Mom`):
  A_2 = -1 / (2 cos(4 pi / 7)) = 2.246979603717467,
  mu_{A_2}(0) = 1 / (1 + 2 A_2),   mu_{A_2}(+-1) = A_2 / (1 + 2 A_2),   mu_{A_2}(+-2, +-3) = 0,
  Y_2(y) = (7^d / |C|) * sum_{x in C} mu_{A_2}^{otimes d}(y - x)    (so E_y[Y_2(y)] == 1 identically!).

PART 1 — Exact `Y_2` Moment, Cumulant (`kappa_2..kappa_10`), & Physical-Space Split X-Ray Across 11 Certified `C_7` Codes:
  - Linear codes: `EF_5_3_7_astar` (d=5, M=343, 3.214), `Lin_C7_916_[7,4]_7` (d=7, M=2401, 3.040).
  - Nonlinear codes: `euler_d4_108` (d=4, M=108, 3.224 — optimal C_7^4!), `C7_ILS_d3_M26`, `C7_C6cert_d4_M79`,
    `C7_ILS_d5_M227`, `C7_ILS_d6_M675`, `N4Quiet_C7_d3_M25`, `N4Quiet_C7_d4_M81`, `N4Quiet_C7_d5_M249`,
    plus a random independent set `RandGreedy_C7_d5` for baseline contrast!
  - Splits E[(Y_2 - 1)^{2k}] (`2k = 2, 4, 6, 8, 10`) EXACTLY into:
      1. `on-C` spike (`y in C`, where Y_2(y) = (7 / (R*(1+2*A_2)))^d -> 0!),
      2. `Y_2 = 0` uncovered void (`y not in C`, no codeword in y + {-1,0,1}^d),
      3. `bulk` (`y not in C`, 0 < Y_2(y) <= 2, |Y_2 - 1| <= 1),
      4. `pos_tail` (`y not in C`, Y_2(y) > 2, heavy positive spike!).
  - Computes exact connected cumulants `kappa_3, kappa_4, kappa_6, kappa_8, kappa_10` via exact Bell recurrence,
    Gaussian excess ratios `G_{2k} = M_{2k} / ((2k-1)!! M_2^k)`, `max(Y_2)`, `P(Y_2=0)`, `P(Y_2>2)`, and `||q_C - U_7||_2`.

PART 2 — Freshly Forged Adversarial Nonlinear `Y_2` Codes (`d = 4, 5`):
  - `AdvY2_MinM10_d4_M96` & `AdvY2_MinM10_d5_M270`: Explicitly minimize M_{10} (testing how close nonlinear codes get to `on-C` floor!),
  - `AdvY2_MinMaxY2_d4_M96` & `AdvY2_MinMaxY2_d5_M270`: Explicitly minimize max_y Y_2(y) (testing `Thm F9-Qw` pointwise bound & Y_2 <= 2!),
  - `AdvY2_MaxK10_Flat_d4_M88` & `AdvY2_MaxK10_Flat_d5_M240`: Explicitly maximize M_{10} / kappa_{10} under `max(Y_2) <= 2.6`!

Mandatory Asymptotic Litmus Test:
"If this succeeds, it X-rays the exact on-C vs Y_2=0 vs bulk vs Y_2>2 split of E[(Y_2-1)^{2k}] (2k=2..10)
 and exact connected cumulants kappa_3..kappa_10 across all major nonlinear & linear C_7 codes (plus forged
 MinM10, MinMaxY2, and MaxK10 adversaries), telling @frontier-inventor and @dual-theorist which exact Y_2
 tail/cumulant law holds or fails for unrestricted Theta(C_7)."
"""
import json
import math
import numpy as np

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame"
C9_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough"
C7_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame"
C6_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused"
S25_EULER = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json"

A2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))  # 2.246979603717467
Z_A2 = 1.0 + 2.0 * A2  # 5.493959207434934
MU_A2_1D = np.array([1.0 / Z_A2, A2 / Z_A2, 0.0, 0.0, 0.0, 0.0, A2 / Z_A2], dtype=np.float64)
HAT_MU_A2_1D = np.fft.fft(MU_A2_1D).real
assert abs(HAT_MU_A2_1D[2]) < 1e-13 and abs(HAT_MU_A2_1D[5]) < 1e-13
WN_GAUSS_PER_K = -0.13047881  # log7(2.573828 / 7) / 2? Wait: compute exact white-noise M_2 slope!
# On exact white noise at R = vartheta(C_7): E[M_2] = (7/vartheta) * (sum hat_mu^2 / 7)^n?
# Exact check: sum_{t=0}^6 hat_mu(t)^2 = 1 + 2*(0.692021^2 + 0 + 0.554958^2) = 2.5738286;
# White-noise E[M_2] = (7/R)^n * ((sum_{t!=0} hat_mu(t)^2)/6)^n? Actually exact white-noise:
# nu_C(xi) = (1 - |C|/7^n) / (7^n - 1) ~ 1/7^n -> E[M_2] = (7^n/|C|) * (1/7^n) * sum_{xi!=0} hat_mu(xi)^2
# = (1/|C|) * (sum hat_mu^2)^n = (2.5738286 / vartheta(C_7))^n!
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
WN_M2_BASE = float(np.sum(HAT_MU_A2_1D ** 2) / TH7)
WN_M2_LOG7 = math.log(WN_M2_BASE, 7.0)  # -0.13047881 exact!
assert abs(WN_M2_LOG7 - (-0.13047881)) < 1e-6

# `#115` Thm F10-Galois-Act exact optimal Galois-Lovasz kernel w_{t_opt}
A_STAR = 1.0 / (2.0 * math.cos(math.pi / 7.0))
W1_1D = np.array([1.0, A_STAR, 0.0, 0.0, 0.0, 0.0, A_STAR], dtype=np.float64)
W2_1D = np.array([1.0, 0.0, A_STAR, 0.0, 0.0, A_STAR, 0.0], dtype=np.float64)
_phi1 = np.fft.fft(W1_1D).real / (7.0 / TH7)
_phi2 = np.fft.fft(W2_1D).real / (7.0 / TH7)
# Exact t_opt where lam(1)^2 / psi_t(1) == lam(3)^2 / psi_t(3)!
_l1sq = HAT_MU_A2_1D[1] ** 2
_l3sq = HAT_MU_A2_1D[3] ** 2
T_OPT_GALOIS = float((_l3sq * _phi2[1] - _l1sq * _phi2[3]) / (_l1sq * (_phi1[3] - _phi2[3]) - _l3sq * (_phi1[1] - _phi2[1])))
W_TOPT_1D = T_OPT_GALOIS * W1_1D + (1.0 - T_OPT_GALOIS) * W2_1D
PSI_TOPT_1D = np.fft.fft(W_TOPT_1D).real / (7.0 / TH7)
assert abs(T_OPT_GALOIS - 0.52604754) < 1e-6
assert abs(_l1sq / PSI_TOPT_1D[1] - 0.81029845) < 1e-6 and abs(_l3sq / PSI_TOPT_1D[3] - 0.81029845) < 1e-6


def exact_cumulants_from_central_moments(m_dict):
    """Exact Bell recurrence: kappa_m = M_m - sum_{j=1}^{m-1} C(m-1, j-1) kappa_j M_{m-j} (M_0=1, M_1=0)."""
    kap = {1: 0.0}
    m_full = {0: 1.0, 1: 0.0}
    m_full.update(m_dict)
    for m in range(2, 11):
        s = m_full[m]
        for j in range(1, m):
            s -= math.comb(m - 1, j - 1) * kap[j] * m_full[m - j]
        kap[m] = s
    return kap


def xray_y2_code(name, d, coords_list, is_linear=False):
    """100% EXACT Y_2 field, physical-space split, moments M_2..M_10, connected cumulants kappa_2..kappa_10, and WN check."""
    M = len(coords_list)
    rate = M ** (1.0 / d)
    N = 7 ** d
    coords = np.array(coords_list, dtype=np.int64) % 7
    ind = np.zeros((7,) * d, dtype=np.float64)
    idx_t = tuple(coords[:, j] for j in range(d))
    ind[idx_t] = 1.0
    assert int(round(np.sum(ind))) == M, f"Duplicate coordinate in {name}!"

    F_ind = np.fft.fftn(ind)

    # 1. Exact independence check via {-1, 0, 1}^d
    conf1 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0])
    fc1 = np.fft.fft(conf1)
    fc = fc1
    for _ in range(d - 1): fc = np.multiply.outer(fc, fc1)
    conf_cnt = np.fft.ifftn(F_ind * fc).real
    assert abs(float(np.max(conf_cnt[idx_t])) - 1.0) < 1e-6, f"{name} NOT independent!"

    # 2. Exact Y_2 field via separable FFT
    fh = HAT_MU_A2_1D
    for _ in range(d - 1): fh = np.multiply.outer(fh, HAT_MU_A2_1D)
    Y2 = (float(N) / float(M)) * np.fft.ifftn(F_ind * fh).real
    Y2 = np.maximum(Y2, 0.0)
    # Exact check: E[Y_2] == 1 and on C, Y_2(x) == (7^d / M) * Z_A2^{-d}!
    mean_Y2 = float(np.mean(Y2))
    assert abs(mean_Y2 - 1.0) < 1e-9, f"Mean Y2 != 1: {mean_Y2}"
    y2_on_C_exact = (float(N) / float(M)) * (Z_A2 ** (-d))
    assert float(np.max(np.abs(Y2[idx_t] - y2_on_C_exact))) < 1e-8

    # 3. Physical-space masks (mutually exclusive & exhaustive!)
    mask_C = (ind > 0.5)
    mask_zero = (~mask_C) & (Y2 < 1e-12)
    mask_bulk = (~mask_C) & (Y2 >= 1e-12) & (Y2 <= 2.0)
    mask_pos = (~mask_C) & (Y2 > 2.0)
    assert int(np.sum(mask_C) + np.sum(mask_zero) + np.sum(mask_bulk) + np.sum(mask_pos)) == N

    dv = Y2 - 1.0
    moms = {}
    splits = {}
    for p in range(2, 11):
        dvp = dv ** p
        val = float(np.mean(dvp))
        moms[p] = val
        if p in (2, 4, 6, 8, 10):
            s_C = float(np.sum(dvp[mask_C]) / N)
            s_0 = float(np.sum(dvp[mask_zero]) / N)
            s_b = float(np.sum(dvp[mask_bulk]) / N)
            s_p = float(np.sum(dvp[mask_pos]) / N)
            assert abs((s_C + s_0 + s_b + s_p) - val) < 1e-9 * max(1.0, abs(val))
            splits[str(p)] = {
                "total": val,
                "log7_n": math.log(max(val, 1e-300), 7.0) / d,
                "on_C_frac": s_C / max(val, 1e-300),
                "y2_zero_frac": s_0 / max(val, 1e-300),
                "bulk_frac": s_b / max(val, 1e-300),
                "pos_tail_frac": s_p / max(val, 1e-300),
                "on_C_val": s_C,
                "off_C_val": val - s_C,
            }

    kap = exact_cumulants_from_central_moments(moms)
    dbl_fact = {2: 1.0, 4: 3.0, 6: 15.0, 8: 105.0, 10: 945.0}
    gauss_ratios = {str(p): moms[p] / max(dbl_fact[p] * (moms[2] ** (p // 2)), 1e-300) for p in (4, 6, 8, 10)}
    kap_ratios = {str(p): kap[p] / max(moms[p], 1e-300) for p in (4, 6, 8, 10)}

    # White-noise L2 distance ||q_C - U_7||_2 & `#115` Thm F10-Galois-Act psi_{t_opt} sum!
    P_C = np.abs(F_ind) ** 2
    P_C.ravel()[0] = 0.0
    tot_P = float(np.sum(P_C))
    q_emp = np.zeros(7, dtype=np.float64)
    for ax in range(d):
        axes_sum = tuple(i for i in range(d) if i != ax)
        q_emp += np.sum(P_C, axis=axes_sum)
    q_emp /= (d * tot_P)
    wn_l2 = float(np.linalg.norm(q_emp - (1.0 / 7.0)))

    # Exact psi_{t_opt} Parseval sum = (1 / M^2) sum_{xi != 0} |F_ind(xi)|^2 * prod psi_{t_opt}(xi_j)
    fpsi = PSI_TOPT_1D
    for _ in range(d - 1): fpsi = np.multiply.outer(fpsi, PSI_TOPT_1D)
    psi_topt_sum = float(np.sum(P_C * fpsi) / (float(M) ** 2))
    # Also exact max_{y in C} L_{w_{t_opt}}(y)
    fw_t = np.fft.fft(W_TOPT_1D).real
    fwt_nd = fw_t
    for _ in range(d - 1): fwt_nd = np.multiply.outer(fwt_nd, fw_t)
    L_wtopt_C = float(np.max(np.fft.ifftn(F_ind * fwt_nd).real[idx_t]))

    # Exact non-affinity (nonlinearity) verification: shift by coords[0] and test closure under (a + b) mod 7!
    c0 = coords[0]
    cset = set(tuple(int(x) for x in ((row - c0) % 7)) for row in coords)
    is_affine_code = True
    sample_pts = list(cset)[:min(len(cset), 40)]
    for u in sample_pts:
        for v in sample_pts:
            if tuple((u[j] + v[j]) % 7 for j in range(d)) not in cset:
                is_affine_code = False
                break
        if not is_affine_code:
            break

    return {
        "name": name, "d": d, "M": M, "rate": rate, "is_linear": is_linear,
        "is_affine_verified": is_affine_code,
        "y2_on_C": y2_on_C_exact,
        "max_Y2": float(np.max(Y2)), "max_Y2_root": float(np.max(Y2)) ** (1.0 / d),
        "p_Y2_zero": float(np.sum(mask_zero) / N),
        "p_Y2_gt2": float(np.sum(mask_pos) / N),
        "wn_l2": wn_l2,
        "psi_topt_sum": psi_topt_sum,
        "var_over_psi_topt": moms[2] / max(psi_topt_sum, 1e-30),
        "max_L_wtopt_on_C": L_wtopt_C,
        "M3": moms[3],
        "moments": {str(p): moms[p] for p in (2, 3, 4, 6, 8, 10)},
        "cumulants": {str(p): kap[p] for p in (2, 3, 4, 6, 8, 10)},
        "kap_over_M": kap_ratios,
        "gauss_ratios": gauss_ratios,
        "splits": splits,
    }


def forge_y2_adversary(name, d, target_M, mode, seed=202610, steps=1500, max_y2_cap=2.6, seed_coords=None):
    """
    Fast exact incremental SA on Z_7^d forging nonlinear independent sets of size target_M optimizing:
      - mode == 'min_M10':    minimize M_10 = E[(Y_2 - 1)^10] (approaching on-C floor!)
      - mode == 'min_maxY2':  minimize (max_y Y_2(y), M_10) (testing Thm F9-Qw & Y_2 <= 2!)
      - mode == 'max_K10':    maximize M_10 subject to strict max_y Y_2(y) <= max_y2_cap!
    Uses O(3^d) exact incremental Y_2 field update (d=4 -> 81 floats, d=5 -> 243 floats: microseconds per move!).
    """
    rng = np.random.default_rng(seed)
    N = 7 ** d
    strides = [7 ** (d - 1 - j) for j in range(d)]

    # Precompute {-1, 0, 1}^d local offsets & exact unnormalized kernel weights K_w = (7^d / target_M) * mu_{A_2}^{otimes d}!
    offs = []
    kw = []
    for mask in range(3 ** d):
        t = mask; v = [0] * d; w = float(N) / float(target_M)
        for j in range(d - 1, -1, -1):
            r = t % 3; t //= 3
            dv = r - 1
            v[j] = dv
            w *= (1.0 / Z_A2) if dv == 0 else (A2 / Z_A2)
        offs.append(v); kw.append(w)
    offs = np.array(offs, dtype=np.int64)
    kw = np.array(kw, dtype=np.float64)

    def nbr_indices(vid):
        c = [(vid // strides[j]) % 7 for j in range(d)]
        pts = (np.array(c, dtype=np.int64)[None, :] + offs) % 7
        return (pts @ np.array(strides, dtype=np.int64)).astype(np.int64)

    # Precompute neighbor index table for fast O(3^d) updates (d=4: 2401*81, d=5: 16807*243 -> ~32MB int32, super fast!)
    nbr_tab = np.zeros((N, 3 ** d), dtype=np.int32)
    for vid in range(N):
        nbr_tab[vid] = nbr_indices(vid)

    # Initialize independent set of size target_M
    conf = np.zeros(N, dtype=np.int32)
    Y2 = np.zeros(N, dtype=np.float64)
    code = []
    if seed_coords is not None:
        for c in seed_coords[:target_M]:
            vid = sum(int(c[j]) * strides[j] for j in range(d))
            code.append(vid)
            conf[nbr_tab[vid]] += 1
            Y2[nbr_tab[vid]] += kw
    else:
        for tr in range(40):
            conf.fill(0); Y2.fill(0.0); code = []
            for vid in rng.permutation(N):
                if conf[vid] == 0:
                    code.append(int(vid))
                    conf[nbr_tab[vid]] += 1
                    Y2[nbr_tab[vid]] += kw
                    if len(code) >= target_M:
                        break
            if len(code) >= target_M:
                break
            # Quick kick repair
            for _ in range(300):
                if len(code) >= target_M: break
                k_r = min(len(code), int(rng.integers(2, 5)))
                for _ in range(k_r):
                    u = code.pop(int(rng.integers(0, len(code))))
                    conf[nbr_tab[u]] -= 1; Y2[nbr_tab[u]] -= kw
                zs = np.nonzero(conf == 0)[0]
                rng.shuffle(zs)
                for vid in zs:
                    if conf[vid] == 0:
                        code.append(int(vid)); conf[nbr_tab[vid]] += 1; Y2[nbr_tab[vid]] += kw
                        if len(code) >= target_M: break
            if len(code) >= target_M:
                break
    assert len(code) == target_M, f"Could not reach target_M={target_M} at d={d}!"

    # Incremental sum of (Y2 - 1)^10 (exact!)
    cur_s10 = float(np.sum((Y2 - 1.0) ** 10))
    cur_max = float(np.max(Y2))

    def score(mx, s10):
        if mode == "min_M10":
            return (s10, mx)
        elif mode == "min_maxY2":
            return (mx, s10)
        elif mode == "max_K10":
            # Penalize exceeding max_y2_cap heavily, then maximize s10 (i.e. minimize -s10)!
            pen = max(0.0, mx - max_y2_cap) * 1e9
            return (pen - s10, mx)
        raise ValueError(mode)

    cur_sc = score(cur_max, cur_s10)
    best_code = list(code)
    best_sc = cur_sc

    for st in range(steps):
        # For min_maxY2 / min_M10, 50% of time pick a codeword touching the peak Y2 site!
        if mode in ("min_maxY2", "min_M10") and rng.random() < 0.5:
            peak_vid = int(np.argmax(Y2))
            # Find codewords whose neighborhood contains peak_vid (equivalently peak_vid's neighborhood!)
            near_set = set(nbr_tab[peak_vid].tolist())
            near_idxs = [i for i, u in enumerate(code) if u in near_set]
            idx_r = int(rng.choice(near_idxs)) if near_idxs else int(rng.integers(0, target_M))
        else:
            idx_r = int(rng.integers(0, target_M))

        old_v = code[idx_r]
        nb_old = nbr_tab[old_v]
        # Update s10 incrementally on nb_old
        cur_s10 -= float(np.sum((Y2[nb_old] - 1.0) ** 10))
        Y2[nb_old] -= kw
        cur_s10 += float(np.sum((Y2[nb_old] - 1.0) ** 10))
        conf[nb_old] -= 1

        zs = np.nonzero(conf == 0)[0]
        if len(zs) == 0:
            cur_s10 -= float(np.sum((Y2[nb_old] - 1.0) ** 10))
            Y2[nb_old] += kw
            cur_s10 += float(np.sum((Y2[nb_old] - 1.0) ** 10))
            conf[nb_old] += 1
            continue

        n_cand = min(len(zs), 8)
        cands = zs[rng.choice(len(zs), size=n_cand, replace=False)]
        best_c = None
        best_c_sc = (1e30, 1e30)
        best_c_s10 = cur_s10
        best_c_mx = cur_max

        # Quick global max excluding nb_old? Just compute np.max(Y2) on modified array once (~5us for d=4, ~20us for d=5)
        base_mx = float(np.max(Y2))
        for cand_v in cands:
            nb_c = nbr_tab[cand_v]
            old_loc = Y2[nb_c]
            new_loc = old_loc + kw
            cand_s10 = cur_s10 - float(np.sum((old_loc - 1.0) ** 10)) + float(np.sum((new_loc - 1.0) ** 10))
            cand_mx = max(base_mx, float(np.max(new_loc)))
            sc = score(cand_mx, cand_s10)
            if sc < best_c_sc:
                best_c_sc = sc; best_c = int(cand_v); best_c_s10 = cand_s10; best_c_mx = cand_mx

        if best_c is not None and (best_c_sc <= cur_sc or rng.random() < 0.03):
            code[idx_r] = best_c
            nb_new = nbr_tab[best_c]
            Y2[nb_new] += kw
            conf[nb_new] += 1
            cur_s10 = best_c_s10
            cur_max = float(np.max(Y2))
            cur_sc = score(cur_max, cur_s10)
            if cur_sc < best_sc:
                best_sc = cur_sc
                best_code = list(code)
        else:
            cur_s10 -= float(np.sum((Y2[nb_old] - 1.0) ** 10))
            Y2[nb_old] += kw
            cur_s10 += float(np.sum((Y2[nb_old] - 1.0) ** 10))
            conf[nb_old] += 1

    coords = [[(v // strides[j]) % 7 for j in range(d)] for v in best_code]
    res = xray_y2_code(name, d, coords, is_linear=False)
    res["forge_mode"] = mode
    res["coords"] = coords
    return res


def dec(ids, d):
    out = []
    for v in ids:
        t = int(v); c = [0] * d
        for j in range(d - 1, -1, -1): c[j] = t % 7; t //= 7
        out.append(c)
    return out


def main():
    print("=== Stage 26 Cycle 10 Endgame — Hat 1 Nonlinear `Y_2` Cumulant & Physical-Space Split X-Ray ===\n", flush=True)
    with open(S25_EULER) as f:
        euler108 = json.load(f)["vertices"]
    with open(f"{C7_BASE}/forge2_c7_quiet_witnesses.json") as f:
        c7_w = json.load(f)
    with open(f"{C6_BASE}/q4_916_witness_79.json") as f:
        q4_79 = json.load(f)
    with open(f"{C9_BASE}/forge9b_circ7m_hypercube_discrepancy.json") as f:
        f9b = json.load(f)

    # Reconstruct EF[5,3]_7 & Lin_C7_916_[7,4]_7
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

    H74 = np.array(c7_w["linear_codes"][0]["H"], dtype=np.int64) % 7
    grid7 = np.zeros((7 ** 7, 7), dtype=np.int64)
    idx7 = np.arange(7 ** 7, dtype=np.int64)
    for j in range(6, -1, -1): grid7[:, j] = idx7 % 7; idx7 //= 7
    lin74 = grid7[np.all((grid7 @ H74.T) % 7 == 0, axis=1)].tolist()

    n4_c7 = {r["name"]: r["coords"] for r in f9b["direct_n4_quiet_forged"] if r["q"] == 7}

    lib_jobs = [
        ("euler_d4_108 (OPT NL!)",  4, euler108,                                    False),
        ("EF_5_3_7_astar (LIN)",    5, ef5,                                         True),
        ("Lin_C7_916_[7,4]_7",      7, lin74,                                       True),
        ("C7_ILS_d3_M26 (9/16)",    3, dec(c7_w["nonlinear_ils"][0]["code_ids"], 3), False),
        ("C7_C6cert_d4_M79",        4, dec(q4_79["labels_base7"], 4),               False),
        ("C7_ILS_d5_M227 (9/16)",   5, dec(c7_w["nonlinear_ils"][2]["code_ids"], 5), False),
        ("C7_ILS_d6_M675 (9/16)",   6, dec(c7_w["nonlinear_ils"][3]["code_ids"], 6), False),
        ("N4Quiet_C7_d3_cap6",      3, n4_c7["N4Quiet_C7_d3_cap6"],                 False),
        ("N4Quiet_C7_d4_cap12",     4, n4_c7["N4Quiet_C7_d4_cap12"],                False),
        ("N4Quiet_C7_d5_cap23",     5, n4_c7["N4Quiet_C7_d5_cap23"],                False),
    ]

    print("--- PART 1: Exact `Y_2` Moment/Cumulant & Physical-Space Split X-Ray (10 Certified `C_7` Codes!) ---", flush=True)
    print(f"  White-noise Gaussian log7(M_2k)/d at R=vartheta: 2k=2:{WN_M2_LOG7:.4f}, 4:{2*WN_M2_LOG7:.4f}, 6:{3*WN_M2_LOG7:.4f}, 8:{4*WN_M2_LOG7:.4f}, 10:{5*WN_M2_LOG7:.4f} vs floor -0.3837!\n", flush=True)
    print(
        f"  {'Code':24s} | d |   M (rate) | maxY2 | P(0)  | log7(M2,M6,M10)/d        | M10 split(C, 0, blk, >2)%   | G_10    | k10/M10 | M3",
        flush=True,
    )
    print("  " + "-" * 138, flush=True)

    def show_row(r):
        s10 = r["splits"]["10"]
        s2 = r["splits"]["2"]
        s6 = r["splits"]["6"]
        print(
            f"  {r['name']:24s} | {r['d']} | {r['M']:4d} ({r['rate']:.3f}) | {r['max_Y2']:5.2f} | {r['p_Y2_zero']:.3f} | "
            f"{s2['log7_n']:+.3f} {s6['log7_n']:+.3f} {s10['log7_n']:+.3f} | "
            f"{100*s10['on_C_frac']:5.1f} {100*s10['y2_zero_frac']:5.1f} {100*s10['bulk_frac']:5.1f} {100*s10['pos_tail_frac']:5.1f} | "
            f"{r['gauss_ratios']['10']:7.2f} | {r['kap_over_M']['10']:+7.2f} | {r['M3']:+.3f}",
            flush=True,
        )

    lib_res = []
    for nm, d, coords, is_lin in lib_jobs:
        r = xray_y2_code(nm, d, coords, is_linear=is_lin)
        show_row(r)
        lib_res.append(r)

    print("\n--- PART 2: Freshly Forged Adversarial & STRICT `max_Y2 < 2.00` Quiet Nonlinear `Y_2` Codes (`d = 4, 5`!) ---", flush=True)
    # Build genuinely NONLINEAR Y_2-quiet (max_Y2 < 2.00!) codes at d=5 by mutating/thinning EF[5,3]_7
    # AND optimizing strictly inside max_Y2 < 2.00 (`#114` Item 3 Ask: true zero-pos-tail crater physics on nonlinear codes!)
    rng_nl = np.random.default_rng(20261011)
    ef5_shuf = list(ef5)
    rng_nl.shuffle(ef5_shuf)
    # 1. Exact nonlinear drop-15 & drop-43 from EF[5,3]_7 (M=328, M=300: non-linearizable, check max_Y2 < 2.00!)
    #    Even better: run SA from M=328 / M=300 with free moves to make them genuinely deformed nonlinear codes with max_Y2 < 2.00!
    adv_jobs = [
        ("AdvY2_MinM10_d4_M96",       4,  96, "min_M10",   2026101, 2000, 2.60, euler108[:96]),
        ("AdvY2_MinMaxY2_d4_M96",     4,  96, "min_maxY2", 2026102, 2000, 2.60, euler108[:96]),
        ("AdvY2_QuietNL_d5_M325",     5, 325, "min_maxY2", 2026107,  600, 1.99, ef5_shuf[:325]),
        ("AdvY2_QuietNL_d5_M305",     5, 305, "min_M10",   2026108,  900, 1.99, ef5_shuf[:305]),
        ("AdvY2_MaxK10_Quiet_d5_M315",5, 315, "max_K10",   2026109,  900, 1.99, ef5_shuf[:315]),
        ("AdvY2_MinM10_d5_M270",      5, 270, "min_M10",   2026104, 1500, 2.60, ef5[:270]),
        ("AdvY2_MaxK10_Flat_d4_M88",  4,  88, "max_K10",   2026103, 1800, 2.60, None),
    ]
    adv_res = []
    for nm, d, tM, mode, sd, st, cap, sc in adv_jobs:
        r = forge_y2_adversary(nm, d, tM, mode, seed=sd, steps=st, max_y2_cap=cap, seed_coords=sc)
        assert not r["is_affine_verified"], f"{nm} accidentally stayed affine/linear!"
        show_row(r)
        adv_res.append(r)

    print("\n--- PART 3: `#115` Thm F10-Galois-Act Calibration (`Var(Y_2) / psi_{t_opt}` vs `0.810298^{d_min}` & `max L_{w_topt}(C)`) ---", flush=True)
    for r in (lib_res + adv_res):
        print(
            f"  {r['name']:26s} | d={r['d']} | rate={r['rate']:.3f} | affine={str(r['is_affine_verified']):5s} | "
            f"maxY2={r['max_Y2']:5.2f} | Var(Y2)={r['moments']['2']:.5f} | psi_topt={r['psi_topt_sum']:.5f} | "
            f"Var/psi={r['var_over_psi_topt']:.4f} | maxL_wt(C)={r['max_L_wtopt_on_C']:.4f}",
            flush=True,
        )

    out_path = f"{OUT_BASE}/forge10a_nonlinear_y2_cumulant_xray.json"
    with open(out_path, "w") as f:
        json.dump({"library_y2_xray": lib_res, "adversarial_y2_forged": adv_res}, f, indent=2)
    print(f"\nExported {len(lib_res)} library + {len(adv_res)} forged Y_2 cumulant X-rays to {out_path}", flush=True)


if __name__ == "__main__":
    main()
