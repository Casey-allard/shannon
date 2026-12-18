#!/usr/bin/env python3
r"""
Stage 26 Cycle 11 Quorum — Hat 1 Mechanism Q-1 (`NonPerronBarrier` Galois-Triad `Y_3`, Cubics, `Z_3`)
& Mechanism Q-2 (`C +- 3 e_j` Adjacent Mirror-Atom Wall `W_3^{(3)}` & `P_5^{otimes d}` Ball `B_5(v)`) Forge
(`primal-architect`, <= 7T CPU).

PART 1 — Exact Q-1 & Q-2 X-Ray Across ALL 17 Linear & Nonlinear `C_7` Codes (`d = 3..7`):
  - Q-1 (`#137` Spark F1):
      * 3rd-conjugate field Y_3(y) = Q_y(sigma_3) at sigma_3 = -1 / (2 cos(2 pi / 7)) = -0.8019377358
        (exact mix3 support, Y_3(x) == 1.000000 on ALL x in C, max|Y_3|^{1/d} vs Holder 1.28650, RMS^{1/d} vs WN 1.04094),
      * Non-collapsing multi-kernel cubics: E[U_2 Y_2^2], E[Y_2 Y_3^2] / E[Y_3^2], E[Y_2 Y_2^{(2)} Y_3],
      * Dual Galois-3 field Z_3(z) on {0, +-3}^d (Var(Z_3), max(Z_3), min(Z_3)).
  - Q-2 (`#137`/`#139`/`#140` Spark F2 — Upgraded to `C +- 3 e_j`!):
      * Exact step-s profiles r_s = E_{x in C, j}[Y_2(x +- s e_j)] for s = 1, 2, 3 & max_{x in C, j} Y_2(x +- 3 e_j) / max_Y2,
      * Exact degree-3 crater-wall functionals:
          W_3^{(3)}(C) = E_{x in C, j}[Y_2(x + 3 e_j) * Y_2(x - 3 e_j)] (adjacent Mirror-Atom pair: 6 e_j == -e_j mod 7!),
          W_3^{(1)}(C) = E_{x in C, j}[Y_2(x + e_j) * Y_2(x - e_j)],
      * Local P_5^{boxtimes d} ball B_5(v) = C cap (v + {0, +-1, +-2}^d) (`#134`/`#136` D2):
          mean/max |B_5(v)|^{1/d} (vs Gem #1 1.57242 & avg 2.36976) and avg normalized Hamming weight in B_5(v)\{v}!

PART 2 — Freshly Forged Quiet Nonlinear Adversaries Trying to Break Q-1 & Q-2 (`d = 4, 5`) + Gate-G1 `C_5` Calibration:
  - `AdvQ2_MinW3s3_d4_M96`: nonlinear SA minimizing W_3^{(3)}(C) inside max_Y2 <= 2.65!
  - `AdvQ2_MinW3s3_Quiet_d5_M320`: nonlinear SA minimizing W_3^{(3)}(C) inside max_Y2 <= 2.15 (testing if B_+ can flee C +- 3 e_j!)
  - `AdvQ1_MaxY2Y3sq_Quiet_d5_M320`: nonlinear SA maximizing E[Y_2 Y_3^2]/E[Y_3^2] inside max_Y2 <= 2.15!
  - Gate-G1 `C_5` (`s = 2`, since 4 e_j == -e_j mod 5!) calibration on I_5^2, C0_I5k_d4, C5_ILS_d4/d5 (using exact a_*(C_5)=1/sqrt(5) field).

Mandatory Asymptotic Litmus Test:
"If this succeeds, it X-rays Quorum-ratified Mechanisms Q-1 (NonPerronBarrier Galois-Triad Y_3,
 non-collapsing cubics E[U_2 Y_2^2] / E[Y_2 Y_3^2] / E[Y_2 Y_2^{(2)} Y_3], Z_3) and Q-2
 (C +- 3 e_j adjacent Mirror-Atom wall W_3^{(3)}(C), W_3^{(1)}(C), and P_5^{boxtimes d} ball B_5(v))
 across 17 linear & nonlinear C_7 codes + 3 targeted quiet nonlinear adversaries + C_5 Gate G1 calibration."
"""
import json
import math
import numpy as np

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle11_quorum"
C10_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle10_endgame"
C9_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle9_breakthrough"
C7_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle7_endgame"
C6_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle6_fused"
S25_EULER = "/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/euler_d4_108.json"

# Exact 3 Galois roots of NonPerronBarrier cubic on C_7:
A_STAR = 1.0 / (2.0 * math.cos(math.pi / 7.0))         # +0.5549581320873712 (Lovasz, kills +-3)
A2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))      # +2.2469796037174670 (mix1,   kills +-2)
SIGMA3 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))  # -0.8019377358048383 (mix3,   kills +-1!)
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
Z_A2 = 1.0 + 2.0 * A2

# 1D normalized kernels (mean = 1 for U1, U2, Y2, Y2_g2, Z3; exact unnormalized Q_y(sigma_3) for Y_3!)
MU_A2_1D = np.array([1.0 / Z_A2, A2 / Z_A2, 0.0, 0.0, 0.0, 0.0, A2 / Z_A2], dtype=np.float64)
HAT_Y2_1D = np.fft.fft(MU_A2_1D).real
assert abs(HAT_Y2_1D[2]) < 1e-13

# g=2 dilate Y2^{(2)} on {0, +-2}
MU_A2_G2_1D = np.array([1.0 / Z_A2, 0.0, A2 / Z_A2, 0.0, 0.0, A2 / Z_A2, 0.0], dtype=np.float64)
HAT_Y2G2_1D = np.fft.fft(MU_A2_G2_1D).real
assert abs(HAT_Y2G2_1D[1]) < 1e-13

# g=3 dilate Z_3 on {0, +-3}
MU_A2_G3_1D = np.array([1.0 / Z_A2, 0.0, 0.0, A2 / Z_A2, A2 / Z_A2, 0.0, 0.0], dtype=np.float64)
HAT_Z3_1D = np.fft.fft(MU_A2_G3_1D).real
assert abs(HAT_Z3_1D[3]) < 1e-13

# U_2 (Galois-2 Lovasz on {0, +-2}, normalized to mean 1)
W2_1D = np.array([1.0, 0.0, A_STAR, 0.0, 0.0, A_STAR, 0.0], dtype=np.float64)
HAT_U2_1D = np.fft.fft(W2_1D).real / (7.0 / TH7)

# 3rd-conjugate kernel K_3 = (1, SIGMA3, 0, 0, 0, 0, SIGMA3) -> Y_3(y) = sum_{x in C} K_3^{otimes d}(y - x) == 1 on C!
K3_1D = np.array([1.0, SIGMA3, 0.0, 0.0, 0.0, 0.0, SIGMA3], dtype=np.float64)
HAT_K3_1D = np.fft.fft(K3_1D).real
assert abs(HAT_K3_1D[1]) < 1e-13  # Exact mix3 support (kills +-1)!

# Radius-2 ball B_5 = {0, +-1, +-2}
B5_1D = np.array([1.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0], dtype=np.float64)
HAT_B5_1D = np.fft.fft(B5_1D).real


def separable_conv(F_ind, h1d, d):
    fh = h1d
    for _ in range(d - 1): fh = np.multiply.outer(fh, h1d)
    return np.fft.ifftn(F_ind * fh).real


def xray_q1_q2(name, d, coords_list):
    """100% EXACT evaluation of Mechanisms Q-1 & Q-2 on any C_7^d independent set."""
    M = len(coords_list); N = 7 ** d
    rate = M ** (1.0 / d)
    coords = np.array(coords_list, dtype=np.int64) % 7
    ind = np.zeros((7,) * d, dtype=np.float64)
    idx_t = tuple(coords[:, j] for j in range(d))
    ind[idx_t] = 1.0
    assert int(round(np.sum(ind))) == M
    F_ind = np.fft.fftn(ind)

    # Exact independence check
    conf_c = separable_conv(F_ind, np.fft.fft(np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0])).real, d)
    assert abs(float(np.max(conf_c[idx_t])) - 1.0) < 1e-6, f"{name} NOT independent!"

    scale = float(N) / float(M)
    Y2 = np.maximum(scale * separable_conv(F_ind, HAT_Y2_1D, d), 0.0)
    Y2_g2 = np.maximum(scale * separable_conv(F_ind, HAT_Y2G2_1D, d), 0.0)
    Z3 = np.maximum(scale * separable_conv(F_ind, HAT_Z3_1D, d), 0.0)
    U2 = np.maximum(scale * separable_conv(F_ind, HAT_U2_1D, d), 0.0)
    Y3 = separable_conv(F_ind, HAT_K3_1D, d)  # Signed! Exact Y3(x) == 1.0 on ALL x in C!

    y3_on_C_err = float(np.max(np.abs(Y3[idx_t] - 1.0)))
    assert y3_on_C_err < 1e-9, f"Y3|_C != 1 on {name}: err={y3_on_C_err}"

    # Q-1 metrics
    max_abs_Y3 = float(np.max(np.abs(Y3)))
    rms_Y3 = float(np.sqrt(np.mean(Y3 ** 2)))
    E_U2_Y2sq = float(np.mean(U2 * (Y2 ** 2)))
    E_Y2_Y3sq_ratio = float(np.mean(Y2 * (Y3 ** 2)) / max(float(np.mean(Y3 ** 2)), 1e-30))
    E_Y2_Y2g2_Y3 = float(np.mean(Y2 * Y2_g2 * Y3))
    var_Z3 = float(np.var(Z3))

    # Q-2 spatial Mirror-Atom wall metrics: r_1, r_2, r_3, max on C+-3e_j, W_3^{(1)}, W_3^{(3)}!
    r_vals = {}
    W3_vals = {}
    max_on_s3 = 0.0
    for s in (1, 2, 3):
        r_acc = 0.0
        w_acc = 0.0
        for ax in range(d):
            Yp = np.roll(Y2, -s, axis=ax)[idx_t]  # Y_2(x + s e_ax)
            Ym = np.roll(Y2, +s, axis=ax)[idx_t]  # Y_2(x - s e_ax)
            r_acc += 0.5 * float(np.mean(Yp + Ym))
            w_acc += float(np.mean(Yp * Ym))
            if s == 3:
                max_on_s3 = max(max_on_s3, float(np.max(Yp)), float(np.max(Ym)))
        r_vals[s] = r_acc / d
        W3_vals[s] = w_acc / d

    # Q-2 P_5^{boxtimes d} local ball B_5(v) = C cap (v + {0, +-1, +-2}^d) for v in C!
    b5_field = np.rint(separable_conv(F_ind, HAT_B5_1D, d)).astype(np.int64)
    b5_on_C = b5_field[idx_t]
    mean_b5_rt = float(np.mean(b5_on_C)) ** (1.0 / d)
    max_b5_rt = float(np.max(b5_on_C)) ** (1.0 / d)
    min_b5_rt = float(np.min(b5_on_C)) ** (1.0 / d)

    # Exact average normalized Hamming weight wt(x - v)/d inside B_5(v) \ {v} via derivative kernel!
    # Derivative wrt t at t=1 of (1, t, t, 0, 0, t, t) = sum_{x in B_5(v)} wt(x - v)!
    # Use 1D sum of d shifted indicators: for each axis, count x in B_5(v) with x_j != v_j (i.e. {+-1, +-2})!
    b5_nz_1d = np.array([0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0], dtype=np.float64)
    hb5_nz = np.fft.fft(b5_nz_1d).real
    wt_sum_on_C = 0.0
    for ax in range(d):
        # Product of HAT_B5_1D on all axes != ax, and hb5_nz on axis == ax!
        fh = hb5_nz if ax == 0 else HAT_B5_1D
        for j in range(1, d):
            fh = np.multiply.outer(fh, hb5_nz if j == ax else HAT_B5_1D)
        wt_sum_on_C += float(np.sum(np.fft.ifftn(F_ind * fh).real[idx_t]))
    total_b5_pairs_nz = float(np.sum(b5_on_C - 1))
    avg_ham_frac_b5 = (wt_sum_on_C / (d * max(total_b5_pairs_nz, 1.0)))

    return {
        "name": name, "d": d, "M": M, "rate": rate,
        "max_Y2": float(np.max(Y2)),
        "y3_on_C_err": y3_on_C_err,
        "max_abs_Y3_root": max_abs_Y3 ** (1.0 / d),
        "rms_Y3_root": rms_Y3 ** (1.0 / d),
        "E_U2_Y2sq": E_U2_Y2sq,
        "E_Y2_Y3sq_ratio": E_Y2_Y3sq_ratio,
        "E_Y2_Y2g2_Y3": E_Y2_Y2g2_Y3,
        "var_Z3": var_Z3, "max_Z3": float(np.max(Z3)), "min_Z3": float(np.min(Z3)),
        "r1": r_vals[1], "r2": r_vals[2], "r3": r_vals[3],
        "max_Y2_on_C_pm3ej": max_on_s3,
        "W3_s1": W3_vals[1], "W3_s1_excess": W3_vals[1] - r_vals[1] ** 2,
        "W3_s3": W3_vals[3], "W3_s3_excess": W3_vals[3] - r_vals[3] ** 2,
        "mean_B5_root": mean_b5_rt, "max_B5_root": max_b5_rt, "min_B5_root": min_b5_rt,
        "avg_ham_frac_B5": avg_ham_frac_b5,
    }


def forge_q1_q2_adversary(name, d, target_M, mode, seed_coords, max_y2_cap=2.15, steps=800, seed=202611):
    """
    Fast exact incremental SA on Z_7^d (`d = 4, 5`) starting from seed_coords[:target_M],
    optimizing Q-2 (`min_W3s3`: minimize W_3^{(3)}(C) inside max_Y2 <= cap)
    or Q-1 (`max_Y2Y3sq`: maximize E[Y_2 Y_3^2]/E[Y_3^2] inside max_Y2 <= cap)!
    """
    rng = np.random.default_rng(seed)
    N = 7 ** d
    strides = [7 ** (d - 1 - j) for j in range(d)]

    # Precompute {-1, 0, 1}^d neighbor tables + Y2 & Y3 local kernel weights!
    offs = []; kw2 = []; kw3 = []
    for mask in range(3 ** d):
        t = mask; v = [0] * d
        w2 = float(N) / float(target_M); w3 = 1.0
        for j in range(d - 1, -1, -1):
            r = t % 3; t //= 3; dv = r - 1; v[j] = dv
            w2 *= (1.0 / Z_A2) if dv == 0 else (A2 / Z_A2)
            w3 *= 1.0 if dv == 0 else SIGMA3
        offs.append(v); kw2.append(w2); kw3.append(w3)
    offs = np.array(offs, dtype=np.int64)
    kw2 = np.array(kw2, dtype=np.float64)
    kw3 = np.array(kw3, dtype=np.float64)

    nbr_tab = np.zeros((N, 3 ** d), dtype=np.int32)
    s3_pos = np.zeros((N, d), dtype=np.int32)
    s3_neg = np.zeros((N, d), dtype=np.int32)
    for vid in range(N):
        c = [(vid // strides[j]) % 7 for j in range(d)]
        pts = (np.array(c, dtype=np.int64)[None, :] + offs) % 7
        nbr_tab[vid] = (pts @ np.array(strides, dtype=np.int64)).astype(np.int32)
        for ax in range(d):
            cp = list(c); cp[ax] = (cp[ax] + 3) % 7
            cm = list(c); cm[ax] = (cm[ax] - 3) % 7
            s3_pos[vid, ax] = sum(cp[j] * strides[j] for j in range(d))
            s3_neg[vid, ax] = sum(cm[j] * strides[j] for j in range(d))

    conf = np.zeros(N, dtype=np.int32)
    Y2 = np.zeros(N, dtype=np.float64)
    Y3 = np.zeros(N, dtype=np.float64)
    code = []
    for c in seed_coords[:target_M]:
        vid = sum(int(c[j]) * strides[j] for j in range(d))
        code.append(vid); conf[nbr_tab[vid]] += 1
        Y2[nbr_tab[vid]] += kw2; Y3[nbr_tab[vid]] += kw3

    def eval_obj(code_arr, y2_arr, y3_arr):
        mx = float(np.max(y2_arr))
        pen = max(0.0, mx - max_y2_cap) * 1e5
        if mode == "min_W3s3":
            # Exact W_3^{(3)}(C)
            c_idx = np.array(code_arr, dtype=np.int32)
            val = float(np.mean(y2_arr[s3_pos[c_idx]] * y2_arr[s3_neg[c_idx]]))
            return val + pen
        elif mode == "max_Y2Y3sq":
            num = float(np.sum(y2_arr * (y3_arr ** 2)))
            den = float(np.sum(y3_arr ** 2))
            return -(num / max(den, 1e-30)) + pen
        raise ValueError(mode)

    cur_obj = eval_obj(code, Y2, Y3)
    best_code = list(code); best_obj = cur_obj

    for _ in range(steps):
        idx_r = int(rng.integers(0, target_M))
        old_v = code[idx_r]; nb_o = nbr_tab[old_v]
        conf[nb_o] -= 1; Y2[nb_o] -= kw2; Y3[nb_o] -= kw3
        zs = np.nonzero(conf == 0)[0]
        if len(zs) == 0:
            conf[nb_o] += 1; Y2[nb_o] += kw2; Y3[nb_o] += kw3
            continue
        cands = zs[rng.choice(len(zs), size=min(len(zs), 6), replace=False)]
        best_c = None; best_c_obj = 1e30
        for cv in cands:
            nb_c = nbr_tab[cv]
            Y2[nb_c] += kw2; Y3[nb_c] += kw3
            code[idx_r] = int(cv)
            co = eval_obj(code, Y2, Y3)
            Y2[nb_c] -= kw2; Y3[nb_c] -= kw3
            if co < best_c_obj:
                best_c_obj = co; best_c = int(cv)
        code[idx_r] = old_v
        if best_c is not None and (best_c_obj <= cur_obj or rng.random() < 0.03):
            code[idx_r] = best_c; nb_n = nbr_tab[best_c]
            conf[nb_n] += 1; Y2[nb_n] += kw2; Y3[nb_n] += kw3
            cur_obj = best_c_obj
            if cur_obj < best_obj:
                best_obj = cur_obj; best_code = list(code)
        else:
            conf[nb_o] += 1; Y2[nb_o] += kw2; Y3[nb_o] += kw3

    coords = [[(v // strides[j]) % 7 for j in range(d)] for v in best_code]
    res = xray_q1_q2(name, d, coords)
    res["forge_mode"] = mode
    res["coords"] = coords
    return res


def eval_c5_gate_g1():
    """Gate-G1 C_5 calibration (`#140` Item 2): s=2 step (4 e_j == -e_j mod 5) on U_1(C_5) (since C_5 has NO nonnegative Y_2!)."""
    with open(f"{C7_BASE}/forge2_c5_quiet58_witnesses.json") as f:
        c5_w = json.load(f)
    I5 = [(t, (2 * t) % 5) for t in range(5)]
    def build_I5k(k, p0=False):
        res = []
        for idx in range(5 ** k):
            t = idx; ts = [0] * k
            for j in range(k - 1, -1, -1): ts[j] = t % 5; t //= 5
            if p0 and (sum(ts) % 5 != 0): continue
            c = []
            for j in range(k): c.extend(I5[ts[j]])
            res.append(c)
        return res
    def dec5(ids, d):
        out = []
        for v in ids:
            t = int(v); c = [0] * d
            for j in range(d - 1, -1, -1): c[j] = t % 5; t //= 5
            out.append(c)
        return out

    # Use C_5's positive step-1 kernel at a = 1 (flat {-1,0,1} count normalized to mean 1) and a = 1/sqrt(5) (Lovasz)!
    a5 = 1.0 / math.sqrt(5.0)
    k5_1d = np.array([1.0, a5, 0.0, 0.0, a5], dtype=np.float64)
    k5_1d /= np.sum(k5_1d)
    hk5 = np.fft.fft(k5_1d).real
    c5_jobs = [
        ("I5_pow2_d4_M25 (C5 opt)", 4, build_I5k(2, False)),
        ("C0_I5k_d4_M5 (C5 5/8)",   4, build_I5k(2, True)),
        ("C5_ILS_d4_M14 (C5 5/8)",  4, dec5(c5_w["nonlinear_ils"][0]["code_ids"], 4)),
        ("C5_ILS_d5_M29 (C5 5/8)",  5, dec5(c5_w["nonlinear_ils"][1]["code_ids"], 5)),
    ]
    out = []
    for nm, d, coords_list in c5_jobs:
        M = len(coords_list); N = 5 ** d
        coords = np.array(coords_list, dtype=np.int64) % 5
        ind = np.zeros((5,) * d, dtype=np.float64)
        idx_t = tuple(coords[:, j] for j in range(d))
        ind[idx_t] = 1.0
        F_ind = np.fft.fftn(ind)
        fh = hk5
        for _ in range(d - 1): fh = np.multiply.outer(fh, hk5)
        U5 = (float(N) / float(M)) * np.fft.ifftn(F_ind * fh).real
        r2_acc = 0.0; w2_acc = 0.0
        for ax in range(d):
            Up = np.roll(U5, -2, axis=ax)[idx_t]
            Um = np.roll(U5, +2, axis=ax)[idx_t]
            r2_acc += 0.5 * float(np.mean(Up + Um))
            w2_acc += float(np.mean(Up * Um))
        r2 = r2_acc / d; w2 = w2_acc / d
        out.append({"name": nm, "d": d, "M": M, "rate": M ** (1.0 / d), "r2_U1": r2, "W3_s2_U1": w2, "max_U1": float(np.max(U5))})
    return out


def main():
    print("=== Stage 26 Cycle 11 Quorum — Hat 1 Mechanisms Q-1 & Q-2 X-Ray + Quiet Nonlinear Adversaries ===\n", flush=True)
    with open(S25_EULER) as f: euler108 = json.load(f)["vertices"]
    with open(f"{C7_BASE}/forge2_c7_quiet_witnesses.json") as f: c7_w = json.load(f)
    with open(f"{C6_BASE}/q4_916_witness_79.json") as f: q4_79 = json.load(f)
    with open(f"{C9_BASE}/forge9b_circ7m_hypercube_discrepancy.json") as f: f9b = json.load(f)
    with open(f"{C10_BASE}/forge10a_nonlinear_y2_cumulant_xray.json") as f: f10a = json.load(f)

    def dec(ids, d):
        out = []
        for v in ids:
            t = int(v); c = [0] * d
            for j in range(d - 1, -1, -1): c[j] = t % 7; t //= 7
            out.append(c)
        return out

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

    jobs = [
        ("euler_d4_108 (OPT NL)",  4, euler108),
        ("EF_5_3_7_astar (LIN)",   5, ef5),
        ("Lin_C7_916_[7,4]_7",     7, lin74),
        ("C7_ILS_d3_M26 (9/16)",   3, dec(c7_w["nonlinear_ils"][0]["code_ids"], 3)),
        ("C7_C6cert_d4_M79",       4, dec(q4_79["labels_base7"], 4)),
        ("C7_ILS_d5_M227 (9/16)",  5, dec(c7_w["nonlinear_ils"][2]["code_ids"], 5)),
        ("C7_ILS_d6_M675 (9/16)",  6, dec(c7_w["nonlinear_ils"][3]["code_ids"], 6)),
        ("N4Quiet_C7_d3_cap6",     3, n4_c7["N4Quiet_C7_d3_cap6"]),
        ("N4Quiet_C7_d4_cap12",    4, n4_c7["N4Quiet_C7_d4_cap12"]),
        ("N4Quiet_C7_d5_cap23",    5, n4_c7["N4Quiet_C7_d5_cap23"]),
    ]
    for r in f10a["adversarial_y2_forged"]:
        jobs.append((r["name"], r["d"], r["coords"]))

    print("--- PART 1: Exact Q-1 (Galois-Triad Y_3, Cubics, Z_3) & Q-2 (C +- 3 e_j Mirror-Atom W_3^{(3)}, B_5) X-Ray (17 Codes) ---", flush=True)
    print(
        f"  {'Code':26s} | d | rate  | r1     r3     | W3(s3) (max3/mx) | E[U2Y2^2] | Y2Y3^2/Y3^2 | Y3_rms^1/d | B5^1/d (ham)",
        flush=True,
    )
    print("  " + "-" * 134, flush=True)

    def show_r(r):
        print(
            f"  {r['name']:26s} | {r['d']} | {r['rate']:.3f} | {r['r1']:.4f} {r['r3']:.4f} | "
            f"{r['W3_s3']:6.4f} ({r['max_Y2_on_C_pm3ej']:.2f}/{r['max_Y2']:.2f}) | "
            f"{r['E_U2_Y2sq']:9.4f} | {r['E_Y2_Y3sq_ratio']:11.4f} | {r['rms_Y3_root']:10.5f} | "
            f"{r['mean_B5_root']:.4f} ({r['avg_ham_frac_B5']:.3f})",
            flush=True,
        )

    lib_res = []
    for nm, d, coords in jobs:
        r = xray_q1_q2(nm, d, coords)
        show_r(r)
        lib_res.append(r)

    print("\n--- PART 2: Freshly Forged Adversarial Nonlinear `C_7` Codes Stress-Testing Q-1 & Q-2 (`d = 4, 5`) ---", flush=True)
    rng_s = np.random.default_rng(20261111)
    ef5_s = list(ef5); rng_s.shuffle(ef5_s)
    adv_jobs = [
        ("AdvQ2_MinW3s3_d4_M96",         4,  96, "min_W3s3",   euler108[:96], 2.65, 900, 2026111),
        ("AdvQ2_MinW3s3_Quiet_d5_M320",  5, 320, "min_W3s3",   ef5_s[:320],   2.15, 700, 2026112),
        ("AdvQ1_MaxY2Y3sq_Quiet_d5_M320",5, 320, "max_Y2Y3sq", ef5_s[:320],   2.15, 600, 2026113),
    ]
    adv_res = []
    for nm, d, tM, mode, sc, cap, st, sd in adv_jobs:
        r = forge_q1_q2_adversary(nm, d, tM, mode, sc, max_y2_cap=cap, steps=st, seed=sd)
        show_r(r)
        adv_res.append(r)

    print("\n--- PART 3: Gate-G1 `C_5` (`s = 2` Adjacent-Step Analogue) Calibration ---", flush=True)
    c5_res = eval_c5_gate_g1()
    for r in c5_res:
        print(f"  {r['name']:26s} | d={r['d']} | rate={r['rate']:.3f} | r2_U1={r['r2_U1']:.4f} | W3_s2_U1={r['W3_s2_U1']:.4f} | max_U1={r['max_U1']:.4f}", flush=True)

    out_path = f"{OUT_BASE}/forge11a_galois_triad_and_mirror_atom.json"
    with open(out_path, "w") as f:
        json.dump({"library_q1_q2_xray": lib_res, "adversarial_q1_q2_forged": adv_res, "c5_gate_g1": c5_res}, f, indent=2)
    print(f"\nExported {len(lib_res)} library + {len(adv_res)} forged Q1/Q2 X-rays + {len(c5_res)} C5 Gate G1 calibrations to {out_path}", flush=True)


if __name__ == "__main__":
    main()
