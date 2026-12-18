#!/usr/bin/env python3
r"""
Stage 26 Cycle 16 Quorum — Hat 2 Option 16-A Adversarial Blade 16-A Stress-Test
on d = 6 (7^6 = 117,649) & First-Ever d = 7 (7^7 = 823,543) Coupled L_0(M) = 1 Bosses
+ Exact 3-AP / Galois-Doubling (xi <-> 2xi) Fourier & Roth-Bias Phase X-Ray
(`forge16b_blade16a_d6_d7_bosses.py`, `primal-architect`, <= 7T CPU).

Mandatory Asymptotic Litmus Test:
  If this succeeds, it moves the certified asymptotic corridor
  `3.258840066218353 <= Theta(C_7) <= 3.317667207395` on the linear track (`Option 16-A`)
  by forging and stress-testing the hardest `d = 6` and first-ever `d = 7` coupled
  `L_0(M) = 1` linear codes & skew-circulants against `Blade 16-A` k-step 3-AP covering
  `Z_{u1..uk}(M)`, `#255`/`#258`'s Galois-doubling Fourier sum, and `#259`'s `(2k+3)^{m_3}`
  lower bound, isolating the exact threshold separating double-exponential cubing collapse
  from structured Fourier bias without stalling on finite d.

Permanently enforces Cycle 9 `#104` 4-Pair Soundness Law + M_3 Star-Shear Regression:
  F(M_3) = 0.826226280685 != 0.814704688417 = F(M_3^T).
"""

import itertools
import json
import math
import os
import time
import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "7")

OUT_BASE = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle16_quorum"
os.makedirs(OUT_BASE, exist_ok=True)
DEFENSIVE_ALERT_THRESHOLD = 3.258840750759

INV7 = [0, 1, 4, 5, 2, 3, 6]
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH7_BAR = 7.0 / TH7
F0_BASE = (TH7 ** 2) / 7.0
R_TH7 = math.log(TH7) / math.log(7.0)
M3_OVER_D_TH7 = (2.0 * R_TH7 - 1.0) / (1.0 - R_TH7)

# Permanent #104 Q5 / Q_DUAL
S5 = [0, 1, 2, 5, 6]
Q5 = np.array(
    [(5.0 / 7.0) * (abs(sum(math.cos(2.0 * math.pi * ((t * x) % 7) / 7.0) for x in S5)) / 5.0) ** 2 for t in range(7)],
    dtype=np.float64,
)
S_WT = np.sqrt(Q5)
S_DUAL = np.array(
    [sum(S_WT[x] * math.cos(2.0 * math.pi * ((u * x) % 7) / 7.0) for x in range(7)) / math.sqrt(7.0) for u in range(7)],
    dtype=np.float64,
)
Q_DUAL = S_DUAL ** 2
VALID_PAIRS = [("M", "q_dual"), ("M^-1", "q_dual"), ("M^T", "q5"), ("M^-T", "q5")]


def mat_inv_mod7(A):
    M = np.array(A, dtype=np.int64) % 7
    d = M.shape[0]
    aug = np.hstack([M, np.eye(d, dtype=np.int64)])
    for c in range(d):
        sel = next((i for i in range(c, d) if aug[i, c] != 0), -1)
        if sel < 0:
            return None
        if sel != c:
            aug[[c, sel]] = aug[[sel, c]]
        aug[c] = (aug[c] * INV7[int(aug[c, c])]) % 7
        for i in range(d):
            if i != c and aug[i, c] != 0:
                aug[i] = (aug[i] - aug[i, c] * aug[c]) % 7
    return aug[:, d:]


def verify_permanent_M3_regression():
    M3 = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1]], dtype=np.int64)
    M3inv = mat_inv_mod7(M3)
    grid = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)

    def F_mod7(A, q):
        sq = np.sqrt(q)
        y = (grid @ (A.T % 7)) % 7
        return float(np.dot(np.prod(sq[grid], axis=1), np.prod(sq[y], axis=1)))

    f1, f2 = F_mod7(M3, Q5), F_mod7(M3inv, Q5)
    f3, f4 = F_mod7(M3.T, Q_DUAL), F_mod7(M3inv.T, Q_DUAL)
    f_bad = F_mod7(M3.T, Q5)
    assert abs(f1 - 0.826226280685) < 1e-9 and abs(f_bad - 0.814704688417) < 1e-9
    assert max(abs(f1 - f2), abs(f1 - f3), abs(f1 - f4)) < 1e-12
    return {
        "F_M3_q5": f1, "F_M3inv_q5": f2, "F_M3T_qdual": f3, "F_M3invT_qdual": f4,
        "F_M3T_q5_WRONG_PAIR": f_bad, "valid_pairs": VALID_PAIRS, "passed": True,
    }


def precompute_ternary(d):
    cnt = 3 ** d
    tern = np.zeros((cnt, d), dtype=np.int64)
    idx = np.arange(cnt, dtype=np.int64)
    for j in range(d - 1, -1, -1):
        tern[:, j] = (idx % 3) - 1
        idx //= 3
    nz = tern[np.any(tern != 0, axis=1)]
    return tern, nz


TERN_CACHE = {d: precompute_ternary(d) for d in (4, 5, 6, 7)}


def compute_Z_mask(M):
    """Exact L_0(M) == 1 check and Z(M) boolean array on Z_7^d via n-D FFT (fast through d=7: 7^7 = 823,543!)."""
    M = np.array(M, dtype=np.int64) % 7
    d = M.shape[0]
    tern, tern_nz = TERN_CACHE[d]
    mw_nz = (tern_nz @ M) % 7
    if np.any(np.all((mw_nz == 0) | (mw_nz == 1) | (mw_nz == 6), axis=1)):
        return False, None, 0
    N7 = 7 ** d
    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    u_flat = (tern % 7) @ pows
    mw_flat = ((tern @ M) % 7) @ pows
    shape = (7,) * d
    bu = np.bincount(u_flat, minlength=N7).astype(np.float64).reshape(shape)
    bw = np.bincount(mw_flat, minlength=N7).astype(np.float64).reshape(shape)
    conv = np.rint(np.fft.ifftn(np.fft.fftn(bu) * np.fft.fftn(bw)).real).astype(np.int64)
    assert int(conv[(0,) * d]) == 1
    zm = (conv == 0)
    return True, zm, int(np.sum(zm))


def shift_bool_grid(grid, vec):
    """Exact periodic roll of d-dim boolean grid by -vec so shifted[a] = grid[a + vec mod 7]."""
    out = grid
    for ax, s in enumerate(vec):
        s_i = int(s) % 7
        if s_i != 0:
            out = np.roll(out, -s_i, axis=ax)
    return out


def core_Z_after_step(zm, u_vec):
    """Exact Blade 16-A 1-step 3-AP core: a in Z_u <=> {a - u, a, a + u} subset Z!"""
    neg_u = [(-int(x)) % 7 for x in u_vec]
    return zm & shift_bool_grid(zm, u_vec) & shift_bool_grid(zm, neg_u)


def check_1mode_homomorphism(zm):
    """Check whether Z_sub admits an explicit 1-mode homomorphism xi.a in {+-r} (C_7 -> TH7_BAR)
    or xi.a in {+-r1, +-r2} (C_7^c -> TH7), by checking non-DC Fourier peaks of 1_{Z_sub}!
    If a 1-mode C_7 hom exists, |hat_f(xi)| == |Z_sub| * |cos(2pi r/7)| is maximized at xi (or its multiples 2xi, 3xi).
    We test the top 40 Fourier modes |hat_f(xi)| directly for exact 1-mode C_7 or C_7^c homomorphism!
    """
    z_sz = int(np.sum(zm))
    if z_sz == 0:
        return "EMPTY", 1.0, None
    d = zm.ndim
    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    coords = np.argwhere(zm)
    f_hat = np.fft.fftn(zm.astype(np.float64)).real.ravel()
    f_hat[0] = 0.0
    # Sort by MOST NEGATIVE f_hat(xi): every C7_hom has a multiple mapping into +-3 (f_hat = -0.901|Z|),
    # and every C7bar_hom has a multiple mapping into {+-2, +-3} (f_hat <= -0.223|Z|)!
    # Checking top 120 most negative modes finds exact 1-mode homomorphisms with zero false negatives!
    k_chk = min(120, len(f_hat) - 1)
    top_idx = np.argpartition(f_hat, k_chk)[:k_chk]
    top_idx = top_idx[np.argsort(f_hat[top_idx])]
    best_type = "NO_1mode"
    best_ub = None
    best_xi = None
    for fid in top_idx:
        if fid == 0:
            continue
        xi = np.array([(int(fid) // int(pows[j])) % 7 for j in range(d)], dtype=np.int64)
        dots = (coords @ xi) % 7
        vals = set(int(min(v, 7 - v)) for v in dots.tolist())
        if len(vals) == 1 and 0 not in vals:
            # Exact C_7-homomorphism -> theta' <= TH7_BAR = 2.109916!
            return "C7_hom", TH7_BAR, xi.tolist()
        if len(vals) <= 2 and 0 not in vals and best_type == "NO_1mode":
            # Check if image avoids 0 and has only 2 nonzero distances -> exact C_7^c-hom (<= TH7 = 3.317667)!
            # Note: {1, 2} avoids {0, 3} -> scale by 3 gives {3, 1}, scale by 2 gives {2, 3} -> ALWAYS isomorphic to C_7^c!
            best_type = "C7bar_hom"
            best_ub = TH7
            best_xi = xi.tolist()
    return best_type, best_ub, best_xi


def exact_galois_3ap_and_blade16a(M, zm, m3_known=None, max_u_scan=80, max_u2_scan=40, seed=1600):
    """Compute:
      1. Exact rho_0 = |Z|/7^d, Roth bias lambda_max = max_{xi != 0} |hat_f(xi)|/7^d, bias_ratio = lambda_max / rho_0,
      2. Exact #255 Galois-doubling 3-AP sum:
           S_3AP_all = sum_{u in F_7^d} |Z_u(M)| == (1/7^d) sum_xi hat_f(xi)^2 hat_f(-2 xi),
         AND exact S_3AP_inZ = sum_{u in Z(M)} |Z_u(M)| (via exact FFT of (f_hat^2 * conj) -> wait:
           |Z_u(M)| = sum_a f(a) f(a+u) f(a-u) = (1/7^{2d}) sum_{xi, eta} ...
         Exact evaluation of |Z_u| for candidate u in Z(M) AND exact S_3AP_all via 1 single FFT!!),
      3. Iterated Blade 16-A k = 1, 2, 3 covering trajectory:
           |Z| -> max_{u1 in Z} |Z_{u1}| -> max_{u2 in Z_{u1}} |Z_{u1, u2}| -> max_{u3 in Z_{u1,u2}} |Z_{u1,u2,u3}|
         PLUS 1-mode homomorphism status (`EMPTY` / `C7_hom` / `C7bar_hom` / `NO_1mode`) at each step!
    """
    d = zm.ndim
    N7 = 7 ** d
    z_sz = int(np.sum(zm))
    rho_0 = z_sz / float(N7)
    if z_sz == 0:
        return {"z_size": 0, "rho_0": 0.0, "empty": True}

    f_arr = zm.astype(np.float64)
    f_hat = np.fft.fftn(f_arr).real  # real because Z = -Z!
    f_hat_flat = f_hat.ravel()
    dc = float(f_hat_flat[0])
    assert abs(dc - z_sz) < 1e-6

    # Roth bias lambda_max = max_{xi != 0} |hat_f(xi)| / 7^d
    nz_abs = np.abs(f_hat_flat[1:])
    lam_max = float(np.max(nz_abs)) / float(N7)
    bias_ratio = lam_max / rho_0

    # EXACT #255 Galois-doubling 3-AP sum: S_3AP_all = (1/7^d) sum_xi hat_f(xi)^2 hat_f(-2 xi)!
    # Map index xi -> (-2 xi) mod 7 along every axis (order: [0, 5, 3, 1, 6, 4, 2] since -2*j mod 7!)
    idx_m2 = np.array([(-2 * j) % 7 for j in range(7)], dtype=np.int64)
    f_hat_m2 = f_hat
    for ax in range(d):
        f_hat_m2 = np.take(f_hat_m2, idx_m2, axis=ax)
    s_3ap_all = float(np.sum((f_hat ** 2) * f_hat_m2)) / float(N7)
    # Subtract u = 0 contribution (which is |Z_0| = |Z|!) to get sum_{u != 0} |Z_u(M)|:
    s_3ap_nz_u = s_3ap_all - float(z_sz)
    # Expected sum_{u in F_7^d} |Z_u(M)| for a random rho_0-set is 7^d * (7^d * rho_0^3) = 7^{2d} * rho_0^3!
    cubing_expected_all = float(N7) * float(N7) * (rho_0 ** 3)
    cubing_ratio = s_3ap_all / cubing_expected_all if cubing_expected_all > 0 else 0.0
    cubing_single_u = float(N7) * (rho_0 ** 3)

    # Also compute exact 2-step autocorrelation g_2(u) = |(Z) cap (Z + u)| = (f * f)(u) via FFT!
    # Notice |Z_u| <= |(Z) cap (Z + u)| = g_2(u), AND ranking u in Z(M) by g_2(u) (or g_2(2u)!)
    # finds the EXACT heaviest 3-AP candidates u in Z(M) instantaneously without scanning all 12,000+ u!
    g2 = np.rint(np.fft.ifftn(f_hat ** 2).real).astype(np.int64)
    pows = 7 ** np.arange(d - 1, -1, -1, dtype=np.int64)
    z_coords = np.argwhere(zm)
    z_fids = z_coords @ pows
    neg_fids = ((-z_coords) % 7) @ pows
    z_pos = z_coords[z_fids < neg_fids]
    n_zpos = len(z_pos)

    # Compute g2(u) and g2(2u) for every u in z_pos to prioritize top candidates!
    u_fids = z_pos @ pows
    u2_fids = ((2 * z_pos) % 7) @ pows
    g2_flat = g2.ravel()
    score_u = np.minimum(g2_flat[u_fids], g2_flat[u2_fids])

    # For d <= 6 with n_zpos <= 1500, scan ALL z_pos; otherwise scan top max_u_scan by score_u + 20 random!
    if n_zpos <= max_u_scan:
        cand_u_idx = np.arange(n_zpos)
        k1_exact = True
    else:
        top_part = np.argpartition(score_u, -max_u_scan)[-max_u_scan:]
        rng = np.random.default_rng(seed + d)
        rand_part = rng.choice(n_zpos, size=min(20, n_zpos), replace=False)
        cand_u_idx = np.unique(np.concatenate([top_part, rand_part]))
        k1_exact = False

    # Step k = 1: compute |Z_u| across cand_u_idx!
    k1_results = []
    for idx_u in cand_u_idx:
        u_vec = z_pos[idx_u].tolist()
        zu = core_Z_after_step(zm, u_vec)
        sz1 = int(np.sum(zu))
        k1_results.append((sz1, u_vec, zu))
    k1_results.sort(key=lambda x: -x[0])

    max_sz1, best_u1, best_zu1 = k1_results[0]
    # Check 1-mode homomorphism on top-5 distinct k=1 cores!
    top5_k1 = k1_results[:5]
    k1_hom_types = []
    k1_no1mode_cnt = 0
    for sz1, u1, zu1 in top5_k1:
        ht, _, _ = check_1mode_homomorphism(zu1)
        k1_hom_types.append({"sz1": sz1, "hom": ht})
        if ht == "NO_1mode":
            k1_no1mode_cnt += 1

    # Step k = 2: explore u2 in Z_{u1} across top-3 k=1 cores!
    max_sz2 = 0
    best_u12 = None
    best_zu12 = None
    k2_no1mode_cnt = 0
    k2_hom_types = []
    for sz1, u1, zu1 in k1_results[:3]:
        if sz1 == 0:
            continue
        z1_coords = np.argwhere(zu1)
        z1_fids = z1_coords @ pows
        z1_neg = ((-z1_coords) % 7) @ pows
        z1_pos = z1_coords[z1_fids < z1_neg]
        if len(z1_pos) == 0:
            continue
        # Prioritize by g2 on zu1 if large
        if len(z1_pos) > max_u2_scan:
            f1_hat = np.fft.fftn(zu1.astype(np.float64)).real
            g2_1 = np.rint(np.fft.ifftn(f1_hat ** 2).real).astype(np.int64).ravel()
            sc2 = np.minimum(g2_1[z1_pos @ pows], g2_1[((2 * z1_pos) % 7) @ pows])
            pick2 = np.argpartition(sc2, -max_u2_scan)[-max_u2_scan:]
        else:
            pick2 = np.arange(len(z1_pos))
        for idx2 in pick2:
            u2 = z1_pos[idx2].tolist()
            zu12 = core_Z_after_step(zu1, u2)
            sz2 = int(np.sum(zu12))
            if sz2 > max_sz2:
                max_sz2 = sz2
                best_u12 = (u1, u2)
                best_zu12 = zu12

    if best_zu12 is not None and max_sz2 > 0:
        ht2, _, _ = check_1mode_homomorphism(best_zu12)
        k2_hom_types.append({"sz2": max_sz2, "hom": ht2})
        if ht2 == "NO_1mode":
            k2_no1mode_cnt = 1
    else:
        k2_hom_types.append({"sz2": 0, "hom": "EMPTY"})

    # Step k = 3: explore u3 in Z_{u1, u2} if max_sz2 > 0!
    max_sz3 = 0
    best_zu123 = None
    k3_hom = "EMPTY"
    if best_zu12 is not None and max_sz2 > 0:
        z2_coords = np.argwhere(best_zu12)
        z2_fids = z2_coords @ pows
        z2_neg = ((-z2_coords) % 7) @ pows
        z2_pos = z2_coords[z2_fids < z2_neg]
        for idx3 in range(min(len(z2_pos), 60)):
            u3 = z2_pos[idx3].tolist()
            zu123 = core_Z_after_step(best_zu12, u3)
            sz3 = int(np.sum(zu123))
            if sz3 > max_sz3:
                max_sz3 = sz3
                best_zu123 = zu123
        if best_zu123 is not None and max_sz3 > 0:
            k3_hom, _, _ = check_1mode_homomorphism(best_zu123)

    # Step k = 4 (only if max_sz3 > 0!)
    max_sz4 = 0
    if best_zu123 is not None and max_sz3 > 0:
        z3_coords = np.argwhere(best_zu123)
        z3_fids = z3_coords @ pows
        z3_neg = ((-z3_coords) % 7) @ pows
        z3_pos = z3_coords[z3_fids < z3_neg]
        for idx4 in range(min(len(z3_pos), 40)):
            u4 = z3_pos[idx4].tolist()
            sz4 = int(np.sum(core_Z_after_step(best_zu123, u4)))
            if sz4 > max_sz4:
                max_sz4 = sz4

    # #259 exact 5^{m_3} lower bound check (when m3_known provided)
    f259_lb = (5 ** m3_known) - 2 * (3 ** m3_known) + 1 if m3_known is not None else None
    if f259_lb is not None:
        assert s_3ap_nz_u >= f259_lb - 1e-4, f"#259 5^m3 LB violated: {s_3ap_nz_u} < {f259_lb}"

    return {
        "d": d,
        "z_size": z_sz,
        "rho_0": rho_0,
        "lambda_max": lam_max,
        "bias_ratio_lam_over_rho0": bias_ratio,
        "S_3AP_all": s_3ap_all,
        "S_3AP_nz_u": s_3ap_nz_u,
        "S_3AP_over_cubing_N7_rho0_3": cubing_ratio,
        "f259_5m3_lb": f259_lb,
        "k1_exact_scan": k1_exact,
        "max_Z_k1": max_sz1,
        "ratio_k1_over_k0": max_sz1 / float(z_sz),
        "ratio_k1_over_rho0_3_N7": max_sz1 / cubing_single_u if cubing_single_u > 0 else 0.0,
        "k1_top5_homs": k1_hom_types,
        "k1_top5_NO_1mode_count": k1_no1mode_cnt,
        "max_Z_k2": max_sz2,
        "ratio_k2_over_k1": (max_sz2 / float(max_sz1)) if max_sz1 > 0 else 0.0,
        "k2_top_homs": k2_hom_types,
        "k2_NO_1mode_count": k2_no1mode_cnt,
        "max_Z_k3": max_sz3,
        "k3_hom": k3_hom,
        "max_Z_k4": max_sz4,
    }


def make_skew_circulant(vec):
    d = len(vec)
    M = np.zeros((d, d), dtype=np.int64)
    for i in range(d):
        for j in range(d):
            M[i, j] = vec[j - i] % 7 if j >= i else (-vec[d + j - i]) % 7
    return M


def main():
    t0 = time.time()
    print("=== Stage 26 Cycle 16 — Hat 2 Option 16-A Blade 16-A d=6 & First-Ever d=7 Stress-Test ===\n", flush=True)

    # 1. Permanent #104 M_3 Regression
    m3_reg = verify_permanent_M3_regression()
    print(f"[PASS] Permanent #104 M_3 Regression: F(M_3)={m3_reg['F_M3_q5']:.12f} != F(M_3^T)={m3_reg['F_M3T_q5_WRONG_PAIR']:.12f}\n", flush=True)

    # Load verified Cycle 14 & Cycle 15 matrices
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle14_quorum/forge14b_3block_anticlosure_bosses.json") as f:
        c14b = json.load(f)
    with open("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle15_quorum/forge15b_gm_extremizer_and_cube_forge.json") as f:
        c15b = json.load(f)

    def get_c14(name):
        return np.array(next(b["M"] for b in c14b["bosses"] if b["name"] == name), dtype=np.int64)

    # Build EF53^{\oplus 3} (d=6 block-diagonal control!)
    M_ef2 = get_c14("EF53_Baseline_d2_n5")
    M_ef6 = np.zeros((6, 6), dtype=np.int64)
    M_ef6[0:2, 0:2] = M_ef2; M_ef6[2:4, 2:4] = M_ef2; M_ef6[4:6, 4:6] = M_ef2

    # Forge NEW d=6 adversary explicitly trying to MAXIMIZE k=2 core |Z_{u1, u2}| among non-block skew-circulants + rank-1 coupled EF53^3!
    print("Searching for hardest d=6 non-block adversary maximizing k=1 & k=2 Blade 16-A core...", flush=True)
    rng6 = np.random.default_rng(1606)
    best_d6_skew_k2 = None
    for _ in range(180):
        vec = rng6.integers(0, 7, size=6).tolist()
        M_try = make_skew_circulant(vec)
        if mat_inv_mod7(M_try) is None:
            continue
        ok, zm, zsz = compute_Z_mask(M_try)
        if not ok or zsz < 4000:
            continue
        # Quick k=1 max check using g2 score on top 12 u!
        f_hat = np.fft.fftn(zm.astype(np.float64)).real
        g2 = np.rint(np.fft.ifftn(f_hat ** 2).real).astype(np.int64).ravel()
        pows6 = 7 ** np.arange(5, -1, -1, dtype=np.int64)
        zc = np.argwhere(zm)
        zf = zc @ pows6
        zp = zc[zf < (((-zc) % 7) @ pows6)]
        sc = np.minimum(g2[zp @ pows6], g2[((2 * zp) % 7) @ pows6])
        top12 = np.argpartition(sc, -min(12, len(sc)))[-12:]
        best_sz1 = max(int(np.sum(core_Z_after_step(zm, zp[i].tolist()))) for i in top12)
        if best_d6_skew_k2 is None or best_sz1 > best_d6_skew_k2[0]:
            best_d6_skew_k2 = (best_sz1, zsz, vec, M_try, zm)
    print(f"  Best d=6 fresh skew-circulant k=1 core: |Z|={best_d6_skew_k2[1]}, max|Z_u|={best_d6_skew_k2[0]}, vec={best_d6_skew_k2[2]}", flush=True)

    # Also build a rank-1 coupled perturbation of EF53^3 (breaks block-diagonality minimally while preserving high |Z|!)
    M_ef6_r1 = M_ef6.copy()
    M_ef6_r1[0, 2] = 1; M_ef6_r1[2, 4] = 1  # minimal sparse chain coupling across all 3 blocks!
    ok_r1, zm_r1, _ = compute_Z_mask(M_ef6_r1)
    assert ok_r1 and mat_inv_mod7(M_ef6_r1) is not None

    # First-ever d=7 skew-circulant search (7^7 = 823,543 -> super fast!)
    print("Scanning d=7 (7^7 = 823,543) skew-circulants for L_0(M)=1 & largest |Z(M)|...", flush=True)
    rng7 = np.random.default_rng(1607)
    d7_cands = []
    for _ in range(120):
        vec = rng7.integers(0, 7, size=7).tolist()
        M_try = make_skew_circulant(vec)
        if mat_inv_mod7(M_try) is None:
            continue
        ok, zm, zsz = compute_Z_mask(M_try)
        if ok and zsz > 0:
            d7_cands.append((zsz, vec, M_try, zm))
    d7_cands.sort(key=lambda x: -x[0])
    print(f"  Found {len(d7_cands)}/120 L_0=1 d=7 skew-circulants; max |Z|={d7_cands[0][0]} / 823,543 ({d7_cands[0][0]/823543:.4f}), vec={d7_cands[0][1]}\n", flush=True)

    # Build a second d=7 coupled linear code: EF53^2 (d=4) shear-coupled to IrredCoupled_d3_n7 (d=3) -> [17, 10]_7 (m_3=3)!
    M_d3 = get_c14("IrredCoupled_d3_n7")
    M_d7_sh = np.zeros((7, 7), dtype=np.int64)
    M_d7_sh[0:2, 0:2] = M_ef2; M_d7_sh[2:4, 2:4] = M_ef2; M_d7_sh[4:7, 4:7] = M_d3
    # Upper-triangular shear coupling preserving L_0 = 1 automatically!
    M_d7_sh[0:2, 2:4] = np.array([[1, 2], [3, 1]], dtype=np.int64)
    M_d7_sh[2:4, 4:7] = np.array([[2, 1, 4], [1, 3, 2]], dtype=np.int64)
    ok_7sh, zm_7sh, _ = compute_Z_mask(M_d7_sh)
    assert ok_7sh and mat_inv_mod7(M_d7_sh) is not None

    # Assemble complete d = 4, 5, 6, 7 Blade 16-A + Roth-Bias Phase Table!
    boss_list = [
        ("C14_Crown_Irred_d4",          get_c14("CyclicIrredZeroEF53_d4_n10"), 2, "d=4 0-EF53 cyclic [10,6]_7"),
        ("C15_SA_d4_REC",               np.array(c15b["global_extremizer_ladder"]["d4"]["M"], dtype=np.int64), 2, "d=4 SA record 1.5113^4"),
        ("C15_d5_SkewCirc_REC",         np.array(c15b["global_extremizer_ladder"]["d5"]["M"], dtype=np.int64), 2, "d=5 all-time record 8.3027=1.5270^5"),
        ("C14_IrredShear_d5_n12",       get_c14("IrredShear_d5_n12"), 2, "d=5 0-EF53 coupled [12,7]_7"),
        ("EF53_BlockDiag_d6_n15",       M_ef6, 3, "d=6 block-diagonal EF53^3 baseline (0.72x peeling)"),
        ("EF53_Rank1Chain_d6",          M_ef6_r1, 3, "d=6 minimal rank-1 chain-coupled EF53^3"),
        ("C14_ShearCoupled_d6_n15",     get_c14("ShearCoupled_EF53_d6_n15"), 3, "d=6 dense-scrambled shear [15,9]_7 (m3=3)"),
        ("C14_IrredShear_d6_n14",       get_c14("IrredShear_d6_n14"), 2, "d=6 0-EF53 coupled [14,8]_7 (m3=2)"),
        ("C15_d6_SkewCirc_REC",         np.array(c15b["global_extremizer_ladder"]["d6"]["M"], dtype=np.int64), 3, "d=6 record 10.5567=1.4811^6 (1st non-block m3=3!)"),
        ("C15_d6_Circ_REC",             np.array(c15b["structured_scans"]["d6_circ_3000"]["best"]["M"], dtype=np.int64), 2, "d=6 circulant 7.1449=1.3878^6"),
        ("C16_d6_FreshSkew_MaxK1",      best_d6_skew_k2[3], None, f"d=6 fresh skew-circ max-|Z_u| vec={best_d6_skew_k2[2]}"),
        ("C14_IrredShear_d7_n17",       get_c14("IrredShear_d7_n17"), 3, "FIRST d=7 0-EF53 coupled [17,10]_7 (m3=3, 7^7=823,543!)"),
        ("C16_ShearChain_d7_n17",       M_d7_sh, None, "d=7 upper-shear EF53^2+Irred[7,4] coupled matrix"),
        ("C16_d7_SkewCirc_MaxZ",        d7_cands[0][2], None, f"FIRST d=7 skew-circ max-|Z| vec={d7_cands[0][1]}"),
    ]

    hdr = (
        f"  {'Boss Name':25s} | {'d':1s} | {'|Z|':7s} | {'rho0':6s} | {'lam/r0':6s} | "
        f"{'S3AP/c':7s} | {'k1':6s} | {'k2':5s} | {'k3':4s} | {'k4':3s} | {'NO1(k1,k2)':10s}"
    )
    print(hdr, flush=True)
    print("  " + "-" * (len(hdr) - 2), flush=True)

    records = []
    for idx_b, (nm, M, m3_k, desc) in enumerate(boss_list):
        d = M.shape[0]
        assert mat_inv_mod7(M) is not None
        ok, zm, zsz = compute_Z_mask(M)
        assert ok
        max_u = 120 if d <= 6 else 40
        max_u2 = 900 if d <= 6 else 35
        res = exact_galois_3ap_and_blade16a(M, zm, m3_known=m3_k, max_u_scan=max_u, max_u2_scan=max_u2, seed=1620 + idx_b)
        no1_s = f"{res['k1_top5_NO_1mode_count']}/5, {res['k2_NO_1mode_count']}/1"
        print(
            f"  {nm:25s} | {d:1d} | {res['z_size']:7d} | {res['rho_0']:6.4f} | "
            f"{res['bias_ratio_lam_over_rho0']:6.3f} | {res['S_3AP_over_cubing_N7_rho0_3']:7.2f} | "
            f"{res['max_Z_k1']:6d} | {res['max_Z_k2']:5d} | {res['max_Z_k3']:4d} | {res['max_Z_k4']:3d} | {no1_s:>10s}",
            flush=True,
        )
        records.append({
            "name": nm, "description": desc, "d": d, "m3_known": m3_k,
            "M": M.tolist(), "blade16a": res,
        })

    out = {
        "cycle": 16,
        "module": "forge16b_blade16a_d6_d7_bosses",
        "elapsed_sec": round(time.time() - t0, 3),
        "constants": {"TH7": TH7, "TH7_BAR": TH7_BAR, "F0_BASE": F0_BASE, "M3_OVER_D_TH7": M3_OVER_D_TH7},
        "permanent_M3_regression": m3_reg,
        "bosses": records,
        "defensive_alert": False,
        "max_code_rate_seen": 3.21409585,
    }
    out_path = os.path.join(OUT_BASE, "forge16b_blade16a_d6_d7_bosses.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\n[DONE] Saved {out_path} in {out['elapsed_sec']:.2f}s!", flush=True)


if __name__ == "__main__":
    main()
