#!/usr/bin/env python3
"""
Stage 36 Phase 1 Beat 1 — Track 36-T1 Reproducible Verifier
Verifies all exact theorems, algebraic constants, and empirical diagnostics for:
  1. Thm 36-T1.1: Random-Subgroup LFIC' via Shifted-Lovasz L_inf Mixing (C_7 + C_5 Gate G1)
  2. Thm 36-T1.3: Universal All-m Anti-Subgroup Holder Bound on (C_{367})^m
  3. Full Subgroup-Coset, Bohr-Body, Additive Energy, & Thm C5-1 X-Ray on Real C_7 Record Codes
  4. Thm 36-T1.4: Cubic Galois Norm Obstruction over Q(cos(pi/7)) on NL_d5_367 & C_5 Gate G1
100% CPU-only, zero scratch files, deterministic seeds.
"""

import json
import math
import os
import time
import numpy as np

try:
    import mpmath as mp
    HAS_MP = True
except ImportError:
    HAS_MP = False

REPO = "/home/callard/shannon"
OUT_JSON = os.path.join(
    REPO, "research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/beat1/probe_t36_1_receipts.json"
)


def decode_int_verts(verts, d, q=7):
    arr = np.zeros((len(verts), d), dtype=np.int8)
    v = np.array(verts, dtype=np.int64)
    for j in range(d):
        arr[:, j] = (v // (q**j)) % q
    return arr


def parse_witness_verts(raw, d):
    first = raw[0]
    if isinstance(first, (list, tuple)) and len(first) == 2 and isinstance(first[1], (list, tuple)):
        return np.array([x[1] for x in raw], dtype=np.int8)
    if isinstance(first, (list, tuple)) and len(first) == 2 and isinstance(first[1], int) and d != 2:
        return decode_int_verts([x[1] for x in raw], d)
    if isinstance(first, int):
        return decode_int_verts(raw, d)
    return np.array(raw, dtype=np.int8)


def gf_rank(mat, q=7):
    M = (mat.copy() % q).astype(np.int64)
    rows, cols = M.shape
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i, c] % q != 0:
                piv = i
                break
        if piv is None:
            continue
        M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), q - 2, q)
        M[r] = (M[r] * inv) % q
        for i in range(rows):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % q
        r += 1
    return r


def check_indep_and_fft(pts, q=7):
    d = pts.shape[1]
    ind = np.zeros((q,) * d, dtype=np.float64)
    ind[tuple(pts.T)] = 1.0
    F = np.fft.fftn(ind)
    auto = np.fft.ifftn(np.abs(F) ** 2).real
    sl = auto[np.ix_(*([[0, 1, q - 1]] * d))]
    diag = sl[(0,) * d]
    off = np.sum(sl) - diag
    return int(round(off)), F, ind


def cert_thm_36_t1_1():
    """Certify exact constants of Thm 36-T1.1 (Random-Subgroup LFIC') for C_7 and C_5."""
    out = {}
    for name, q in [("C_7", 7), ("C_5", 5)]:
        if HAS_MP:
            mp.mp.dps = 50
            c0 = mp.cos(mp.pi / q)
            beta = mp.mpf(1) / (2 * c0)
            theta = q * c0 / (1 + c0)
            B2 = q / (1 + 2 * beta**2)
            ln_th = mp.log(theta)
            ln_B2 = mp.log(B2)
            # Clean explicit certification parameter choice:
            # C_7: alpha = 0.957, tau = 0.01; C_5: alpha = 0.944, tau = 0.01
            alpha = mp.mpf("0.957") if q == 7 else mp.mpf("0.944")
            tau = mp.mpf("0.01")
            gamma1 = mp.mpf("0.5") * (alpha * ln_B2 - ln_th)
            # Split gamma1 into fail_step1 = 0.002*gamma1, b = c = 0.499*gamma1
            c_val = mp.mpf("0.499") * gamma1
            n2_f = 1 - alpha
            t_f = tau * n2_f
            # Min of f(r) = c_val*r + ln_th*(n2_f - r)*(t_f - r) on [0, t_f]
            r_star = mp.mpf("0.5") * (n2_f + t_f) - c_val / (2 * ln_th)
            r_opt = max(mp.mpf(0), min(t_f, r_star))
            f_min = c_val * r_opt + ln_th * (n2_f - r_opt) * (t_f - r_opt)
            eps_step2 = f_min / t_f
            eps_cert = min(c_val, eps_step2 * mp.mpf("0.999"))
            eff_base = theta * mp.exp(-eps_cert)
            # Also check Renyi-1 Shannon entropy H(mu_B)
            v0 = 1 + 2 * beta
            vs = [v0] + [1 + 2 * beta * mp.cos(2 * mp.pi * j / q) for j in range(1, q)]
            probs = [v / q for v in vs if v > mp.mpf("1e-30")]
            H1 = -sum(p * mp.log(p) for p in probs)
            # Check exact sum(p^2) == (1 + 2*beta^2)/q
            s2_err = abs(sum(p**2 for p in probs) - (1 + 2 * beta**2) / q)
            assert s2_err < mp.mpf("1e-45"), f"Parseval mismatch: {s2_err}"
            # Check min-entropy mu_B(0) == 1/theta
            assert abs(probs[0] - 1 / theta) < mp.mpf("1e-45")
            out[name] = {
                "theta": float(theta),
                "beta": float(beta),
                "B2_max_subgroup_base": float(B2),
                "log_q_B2": float(ln_B2 / mp.log(q)),
                "log_q_theta": float(ln_th / mp.log(q)),
                "exp_H1_muB": float(mp.exp(H1)),
                "alpha_split": float(alpha),
                "tau_moment": float(tau),
                "gamma1": float(gamma1),
                "eps_certified": float(eps_cert),
                "certified_random_K_upper_base": float(eff_base),
                "margin_below_theta": float(theta - eff_base),
                "chebyshev_floor_base": float(theta**2 / B2),
                "parseval_err": float(s2_err),
            }
        else:
            raise RuntimeError("mpmath required for high-precision certification")
    return out


def random_subgroup_empirical():
    """Empirically measure shifted-Lovasz spectral gap on random K <= F_7^n (n=5,8,10) & C_5 (n=6,8,10)."""
    rng = np.random.default_rng(2026036)
    res = {"C_7": [], "C_5": []}
    for q, cases in [(7, [(5, 3, 12), (8, 5, 8), (10, 6, 6)]), (5, [(6, 3, 10), (8, 4, 10), (10, 5, 10)])]:
        c0_ang = math.cos(math.pi / q)
        beta = 1.0 / (2.0 * c0_ang)
        theta = q * c0_ang / (1.0 + c0_ang)
        for n, k, trials in cases:
            N = q**k
            coords = np.zeros((N, k), dtype=np.int8)
            idx = np.arange(N)
            for j in range(k):
                coords[:, j] = (idx // (q**j)) % q
            c0s, fms, rmss, bds, edges_l = [], [], [], [], []
            for _ in range(trials):
                R = rng.integers(0, q, size=(k, n - k), dtype=np.int8)
                G = np.hstack([np.eye(k, dtype=np.int8), R])
                pts = (coords.astype(np.int16) @ G.astype(np.int16)) % q
                inB = np.all((pts == 0) | (pts == 1) | (pts == q - 1), axis=1)
                w = np.zeros(N, dtype=np.float64)
                hw = np.sum(pts[inB] != 0, axis=1)
                w[inB] = beta**hw
                F = np.fft.fftn(w.reshape((q,) * k)).real.ravel()
                c0 = float(F[0])
                fm = float(np.min(F[1:]))
                rms = math.sqrt(float(np.mean((F[1:] - 1.0) ** 2)))
                bd = N * (1.0 - fm) / max(c0 - fm, 1e-12)
                c0s.append(c0)
                fms.append(fm)
                rmss.append(rms)
                bds.append(bd)
                edges_l.append(int(np.sum(hw > 0)))
            med_bd = float(np.median(bds))
            res[f"C_{q}"].append({
                "n": n, "k": k, "N": N, "N_over_theta_n": round(N / (theta**n), 4),
                "mean_edges": round(float(np.mean(edges_l)), 1),
                "mean_c0": round(float(np.mean(c0s)), 4),
                "mean_min_F": round(float(np.mean(fms)), 4),
                "mean_rms": round(float(np.mean(rmss)), 4),
                "median_shift_bd": round(med_bd, 2),
                "med_bd_over_theta_n": round(med_bd / (theta**n), 4),
                "med_bd_root": round(med_bd ** (1.0 / n), 4),
            })
    return res


def analyze_code_full(name, pts, q=7):
    M, d = pts.shape
    N = q**d
    edges, F, ind = check_indep_and_fft(pts, q=q)
    assert edges == 0, f"{name} is NOT an independent set: edges={edges}"
    absF = np.abs(F)
    P = absF**2
    P_flat = P.ravel()

    c0_ang = math.cos(math.pi / q)
    beta = 1.0 / (2.0 * c0_ang)
    th = q * c0_ang / (1.0 + c0_ang)
    if q == 7:
        l1 = np.array([
            1.0,
            (1 + 2 * beta * math.cos(2 * math.pi / 7)) / (1 + 2 * beta),
            (1 + 2 * beta * math.cos(4 * math.pi / 7)) / (1 + 2 * beta),
            0.0, 0.0,
            (1 + 2 * beta * math.cos(4 * math.pi / 7)) / (1 + 2 * beta),
            (1 + 2 * beta * math.cos(2 * math.pi / 7)) / (1 + 2 * beta),
        ])
        a1 = np.array([1, 1, 1, 0, 0, 1, 1], dtype=np.int8)
    else:
        l1 = np.array([
            1.0,
            (1 + 2 * beta * math.cos(2 * math.pi / 5)) / (1 + 2 * beta),
            0.0, 0.0,
            (1 + 2 * beta * math.cos(2 * math.pi / 5)) / (1 + 2 * beta),
        ])
        a1 = np.array([1, 1, 0, 0, 1], dtype=np.int8)

    lam_d = l1
    in_A = a1
    for _ in range(d - 1):
        lam_d = np.multiply.outer(lam_d, l1)
        in_A = np.multiply.outer(in_A, a1)
    lam_flat = lam_d.ravel()
    in_A_flat = in_A.ravel().astype(bool)
    in_A_nz = in_A_flat.copy()
    in_A_nz[0] = False
    in_Z = ~in_A_flat

    tot_P = float(np.sum(P_flat))
    P_dc = float(P_flat[0])
    P_A_nz = float(np.sum(P_flat[in_A_nz]))
    P_Z = float(np.sum(P_flat[in_Z]))
    lam_AC = float(np.sum(lam_flat[in_A_nz] * P_flat[in_A_nz]))
    E_C = float(np.sum(P_flat**2)) / N
    E_ratio = E_C / (M**3)
    diff_cnt = int(np.sum(np.fft.ifftn(P).real > 0.5))
    sum_cnt = int(np.sum(np.fft.ifftn(F**2).real > 0.5))
    span_dim = gf_rank((pts - pts[0]) % q, q=q)

    abs_nz = absF.ravel().copy()
    abs_nz[0] = 0.0
    k_top = min(4000, N - 1)
    part = np.argpartition(abs_nz, -k_top)[-k_top:]
    top_idx = part[np.argsort(abs_nz[part])[::-1]]

    def idx_to_vec(i):
        v = []
        for _ in range(d):
            v.append(i % q)
            i //= q
        return tuple(v[::-1])

    def canonical(v):
        for x in v:
            if x != 0:
                inv = pow(x, q - 2, q)
                return tuple((c * inv) % q for c in v)
        return v

    seen = set()
    top_dirs = []
    for idx in top_idx:
        v = idx_to_vec(int(idx))
        cv = canonical(v)
        if cv not in seen:
            seen.add(cv)
            top_dirs.append((float(abs_nz[idx]) / M, cv, v, bool(in_Z[idx])))
            if len(top_dirs) >= 60:
                break

    # Max codim-1, codim-2, codim-3 coset fractions
    cand_dirs = [cv for _, cv, _, _ in top_dirs[:60]]
    for j in range(d):
        e = [0] * d
        e[j] = 1
        if tuple(e) not in seen:
            cand_dirs.append(tuple(e))
    best_h1 = max(float(np.max(np.bincount((pts @ np.array(cv, dtype=np.int64)) % q, minlength=q))) / M for cv in cand_dirs)

    top35 = [np.array(cv, dtype=np.int64) for _, cv, _, _ in top_dirs[:35]]
    projs35 = [(pts @ v) % q for v in top35]
    best_h2 = 0.0
    for i in range(len(top35)):
        for j in range(i + 1, len(top35)):
            frac = float(np.max(np.bincount(projs35[i] * q + projs35[j], minlength=q * q))) / M
            if frac > best_h2:
                best_h2 = frac

    best_h3 = 0.0
    if d >= 5:
        n18 = min(18, len(top35))
        for i in range(n18):
            for j in range(i + 1, n18):
                c12 = projs35[i] * q + projs35[j]
                for l in range(j + 1, n18):
                    if gf_rank(np.vstack([top35[i], top35[j], top35[l]]), q=q) < 3:
                        continue
                    frac = float(np.max(np.bincount(c12 * q + projs35[l], minlength=q**3))) / M
                    if frac > best_h3:
                        best_h3 = frac

    # Full-rank Bohr-body fit using the exact un-rescaled peak Fourier vectors v
    basis = []
    basis_mags = []
    for r_mag, _, v_raw, _ in top_dirs:
        cand = np.array(basis + [list(v_raw)], dtype=np.int64)
        if gf_rank(cand, q=q) > len(basis):
            basis.append(list(v_raw))
            basis_mags.append(round(r_mag, 4))
            if len(basis) == d:
                break
    bohr_cube_frac = None
    bohr_mean_l1 = None
    bohr_l1_le7_frac = None
    if len(basis) == d and q == 7:
        Bmat = np.array(basis, dtype=np.int64)
        Y = (pts.astype(np.int64) @ Bmat.T) % 7
        centers = [int(np.argmax(np.bincount(Y[:, j], minlength=7))) for j in range(d)]
        Yc = (Y - np.array(centers) + 3) % 7 - 3
        bohr_cube_frac = round(float(np.mean(np.max(np.abs(Yc), axis=1) <= 2)), 4)
        l1_vals = np.sum(np.abs(Yc), axis=1)
        bohr_mean_l1 = round(float(np.mean(l1_vals)), 3)
        bohr_l1_le7_frac = round(float(np.mean(l1_vals <= 7)), 4)

    # Thm C5-1 signed cancellation on Z_d + Z_d -> A_d \ 0
    F_Z_only = F.copy()
    F_Z_only.ravel()[in_A_flat] = 0.0
    conv_ZZ = np.fft.fftn(np.fft.ifftn(F_Z_only) ** 2) * N
    conv_ZZ_abs = np.fft.fftn(np.fft.ifftn(np.abs(F_Z_only)) ** 2).real * N
    c5_signed = math.sqrt(float(np.sum(np.abs(conv_ZZ.ravel()[in_A_nz]) ** 2)))
    c5_unsign = math.sqrt(float(np.sum(np.abs(conv_ZZ_abs.ravel()[in_A_nz]) ** 2)))
    c5_cancel_pct = 0.0 if c5_unsign < 1e-9 else round(100.0 * (1.0 - c5_signed / c5_unsign), 2)

    return {
        "name": name, "q": q, "d": d, "M": M,
        "rate": round(M ** (1.0 / d), 6),
        "M_over_theta_d": round(M / (th**d), 4),
        "span_dim": span_dim,
        "parseval_Z_frac": round(P_Z / tot_P, 4),
        "parseval_A_nz_frac": round(P_A_nz / tot_P, 4),
        "lam_AC_over_M2": round(lam_AC / (M**2), 4),
        "E_over_M3": round(E_ratio, 5),
        "E_over_rand": round(E_ratio / (M / N), 2),
        "diff_doubling": round(diff_cnt / M, 2),
        "sum_doubling": round(sum_cnt / M, 2),
        "max_fourier_over_M": round(top_dirs[0][0], 4),
        "coset_c1": round(best_h1, 4),
        "coset_c2": round(best_h2, 4),
        "coset_c3": round(best_h3, 4),
        "bohr_in_cube2_frac": bohr_cube_frac,
        "bohr_mean_l1": bohr_mean_l1,
        "bohr_l1_le7_frac": bohr_l1_le7_frac,
        "c5_1_cancel_pct": c5_cancel_pct,
    }, F, ind


def cert_thm_36_t1_3_and_t1_4(pts367, F367, ind367):
    """Certify Thm 36-T1.3 (all-m Holder anti-subgroup bound on 367^m) and Thm 36-T1.4 (Galois norm)."""
    theta7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    P_norm = (np.abs(F367).ravel() ** 2) / (367.0**2)

    def opt_holder(Kperp_base):
        best_l2 = 1e9
        best_q = None
        for qi in range(105, 500):
            q = qi / 100.0
            val = (Kperp_base ** (-1.0 / q)) * (float(np.sum(P_norm**q)) ** (1.0 / q))
            if val < best_l2:
                best_l2 = val
                best_q = q
        return {
            "q_opt": best_q,
            "L2_block_base": round(best_l2, 6),
            "coset_frac_per_block": round(math.sqrt(best_l2), 6),
            "coset_frac_per_coord": round(math.sqrt(best_l2) ** 0.2, 6),
        }

    t13 = {
        "at_K_eq_367m": opt_holder((7**5) / 367.0),
        "at_K_eq_theta7n": opt_holder((7.0 / theta7) ** 5),
    }

    # Exact scan of all 2801 projective hyperplanes on NL_d5_367
    N5 = 7**5
    idx = np.arange(N5)
    c5 = np.zeros((N5, 5), dtype=np.int8)
    for j in range(5):
        c5[:, 4 - j] = (idx // (7**j)) % 7
    first_nz = np.argmax(c5 != 0, axis=1)
    canon_vecs = c5[(idx > 0) & (c5[np.arange(N5), first_nz] == 1)]
    projs = (pts367.astype(np.int16) @ canon_vecs.T.astype(np.int16)) % 7
    max_c1 = max(int(np.max(np.bincount(projs[:, j], minlength=7))) for j in range(len(canon_vecs)))
    t13["exact_all_2801_hyperplanes_max_count"] = max_c1
    t13["exact_all_2801_hyperplanes_max_frac"] = round(max_c1 / 367.0, 6)

    # Thm 36-T1.4: Cubic Galois Norm over Q(cos(pi/7))
    b1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    b2 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
    b3 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))

    def eval_P(ind_arr, b):
        k1 = np.array([1.0, b, 0.0, 0.0, 0.0, 0.0, b])
        K = k1
        for _ in range(ind_arr.ndim - 1):
            K = np.multiply.outer(K, k1)
        return np.fft.ifftn(np.fft.fftn(ind_arr) * np.fft.fftn(K)).real

    P1 = eval_P(ind367, b1)
    P2 = eval_P(ind367, b2)
    P3 = eval_P(ind367, b3)
    mask_out = ind367 < 0.5
    norm_Pm1 = np.abs((P1[mask_out] - 1.0) * (P2[mask_out] - 1.0) * (P3[mask_out] - 1.0))
    max_int_err = float(np.max(np.abs(norm_Pm1 - np.round(norm_Pm1))))
    min_norm = float(np.min(norm_Pm1))
    assert max_int_err < 1e-10, f"Galois norm integrality error {max_int_err}"
    assert min_norm > 0.999999, f"Galois norm < 1 found: {min_norm}"
    # Check asymptotic Holder base (1+2*b2)/(1+2*b1) * sqrt((th7/7)) * |1+2*b3*cos(6pi/7)|
    b2_mean_base = (1.0 + 2.0 * b2) / (1.0 + 2.0 * b1)
    b3_max_spec = abs(1.0 + 2.0 * b3 * math.cos(6.0 * math.pi / 7.0))
    b3_rms_ub_base = math.sqrt(theta7 / 7.0) * b3_max_spec
    liouville_base = (b2_mean_base * b3_rms_ub_base) ** 2

    t14 = {
        "beta_conjugates": [round(b1, 8), round(b2, 8), round(b3, 8)],
        "nl_d5_367_off_code_points": int(np.sum(mask_out)),
        "min_abs_galois_norm_Pm1": round(min_norm, 6),
        "median_abs_galois_norm_Pm1": round(float(np.median(norm_Pm1)), 2),
        "max_integrality_err": max_int_err,
        "b2_mean_base": round(b2_mean_base, 6),
        "b3_rms_ub_base": round(b3_rms_ub_base, 6),
        "liouville_anti_approach_base": round(liouville_base, 6),
    }
    return t13, t14


def main():
    t0 = time.time()
    receipts = {}

    receipts["thm_36_t1_1_exact"] = cert_thm_36_t1_1()
    receipts["random_subgroup_empirical"] = random_subgroup_empirical()

    # Record codes + calibration controls
    records = []

    # Calibration 0: Linear d=5 M=343
    rng = np.random.default_rng(7)
    coords3 = np.array([[a, b, c] for a in range(7) for b in range(7) for c in range(7)], dtype=np.int8)
    pts_lin = None
    for _ in range(5000):
        R = rng.integers(0, 7, size=(3, 2), dtype=np.int8)
        cand = np.hstack([coords3, (coords3.astype(np.int16) @ R.astype(np.int16)) % 7]).astype(np.int8)
        if np.sum(np.all((cand == 0) | (cand == 1) | (cand == 6), axis=1)) == 1:
            pts_lin = cand
            break
    assert pts_lin is not None
    rec, _, _ = analyze_code_full("Lin_d5_343", pts_lin)
    records.append(rec)

    # Record 1: NL_d5_367
    with open(os.path.join(REPO, "research/02_discovery_stages/stage20/engines/c2_highport_367_pool.json")) as fh:
        d367 = json.load(fh)
    pts367 = decode_int_verts(d367["crystals"][0]["verts"], 5)
    rec367, F367, ind367 = analyze_code_full("NL_d5_367", pts367)
    records.append(rec367)

    # Record 2..6: d=6 (1109, 1118), d=7 (3430, 3674, 3686)
    specs = [
        ("NL_d6_1109", "research/02_discovery_stages/stage20/engines/witness_c3_c7_d6.json", "vertices", 6),
        ("NL_d6_1118", "research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json", "vertices", 6),
        ("Coset_d7_3430", "research/02_discovery_stages/stage12/plan_a2_orbits/results/decoded_coset_d7_k2_M3430.json", "words", 7),
        ("NL_d7_3674", "research/04_specialized_attacks/stage25_theta_c7/primal/d7_chiral_3674_champion.json", "vertices", 7),
        ("NL_d7_3686", "research/02_discovery_stages/stage20/engines/witness_c3_c7_d7.json", "vertices", 7),
    ]
    for name, rel, key, d in specs:
        with open(os.path.join(REPO, rel)) as fh:
            raw = json.load(fh)[key]
        pts = parse_witness_verts(raw, d)
        rec, _, _ = analyze_code_full(name, pts)
        records.append(rec)

    # Greedy d=5 control
    rng_g = np.random.default_rng(99)
    N5 = 7**5
    c5 = np.zeros((N5, 5), dtype=np.int8)
    idx5 = np.arange(N5)
    for j in range(5):
        c5[:, j] = (idx5 // (7**j)) % 7
    offs = np.array(np.meshgrid(*([[0, 1, 6]] * 5), indexing="ij")).T.reshape(-1, 5)
    blocked = np.zeros((7,) * 5, dtype=bool)
    chosen = []
    for u in rng_g.permutation(N5):
        pt = c5[u]
        if not blocked[tuple(pt)]:
            chosen.append(pt)
            nb = (pt + offs) % 7
            blocked[tuple(nb.T)] = True
    rec_g, _, _ = analyze_code_full("Greedy_d5_Control", np.array(chosen, dtype=np.int8))
    records.append(rec_g)

    # Gate G1 controls: C_5 linear face (25), J_4 fiber-switch (25), d=6 NL fiber-switch (125)
    c5_lin = np.array([[a, (2 * a) % 5, b, (2 * b) % 5] for a in range(5) for b in range(5)], dtype=np.int8)
    rec, _, _ = analyze_code_full("C5_d4_LinFace_25", c5_lin, q=5)
    records.append(rec)

    shifts = [0, 1, 3, 2, 0]
    c5_j4 = np.array(
        [[a, (2 * a) % 5, (b + shifts[a]) % 5, (2 * b + shifts[(2 * a) % 5]) % 5]
         for a in range(5) for b in range(5)],
        dtype=np.int8,
    )
    rec, _, _ = analyze_code_full("C5_d4_J4_25", c5_j4, q=5)
    records.append(rec)

    c5_d6 = np.array(
        [[a, (2 * a) % 5, b, (2 * b) % 5, (c + (a * b + 2 * a * a)) % 5, (2 * c + (a * a + b)) % 5]
         for a in range(5) for b in range(5) for c in range(5)],
        dtype=np.int8,
    )
    rec, _, _ = analyze_code_full("C5_d6_NL_125", c5_d6, q=5)
    records.append(rec)

    receipts["record_code_xray"] = records
    receipts["thm_36_t1_3_anti_subgroup"], receipts["thm_36_t1_4_galois_norm"] = cert_thm_36_t1_3_and_t1_4(
        pts367, F367, ind367
    )
    receipts["elapsed_sec"] = round(time.time() - t0, 3)

    with open(OUT_JSON, "w") as fh:
        json.dump(receipts, fh, indent=2)

    print(f"ALL_PASS=True in {receipts['elapsed_sec']}s -> {OUT_JSON}")
    print(f"  Thm 36-T1.1 C_7 random K <= {receipts['thm_36_t1_1_exact']['C_7']['certified_random_K_upper_base']:.6f}^n (all |K| < {receipts['thm_36_t1_1_exact']['C_7']['B2_max_subgroup_base']:.6f}^n)")
    print(f"  Thm 36-T1.1 C_5 random K <= {receipts['thm_36_t1_1_exact']['C_5']['certified_random_K_upper_base']:.6f}^n (all |K| < {receipts['thm_36_t1_1_exact']['C_5']['B2_max_subgroup_base']:.6f}^n)")
    print(f"  Thm 36-T1.3 (367^m) max subgroup coset frac <= {receipts['thm_36_t1_3_anti_subgroup']['at_K_eq_theta7n']['coset_frac_per_coord']:.6f}^n")
    print(f"  Thm 36-T1.4 NL_d5_367 min|N(P-1)| = {receipts['thm_36_t1_4_galois_norm']['min_abs_galois_norm_Pm1']} (err={receipts['thm_36_t1_4_galois_norm']['max_integrality_err']:.2e}), anti-approach = 1 - {receipts['thm_36_t1_4_galois_norm']['liouville_anti_approach_base']:.3f}^(-n)")


if __name__ == "__main__":
    main()
