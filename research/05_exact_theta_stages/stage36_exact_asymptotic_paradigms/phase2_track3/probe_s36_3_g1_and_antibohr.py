#!/usr/bin/env python3
"""
Stage 36 Phase 2 — Track 36-T3 (WP3.2 Part 1):
1. Mandatory Gate G1 (C_5) Fiber-Switch Crystal Audit:
   I_5^m, Twisted_C5, J_4, AsymS6, S_8, S_16 + Exact-Optimal Keyed-Shift C_5 (d=4,6,8).
   Measures exact max |f_hat|/M (all & stop-band Z_d), top-d stop-band Y in GL_d(F_5),
   and Dual Bohr [-1,1]^d capture (opt-shift & 0-param circular phase) + L1-Bohr.
2. Exact All-1,016-Orbits Census of ALL maximum 33-word codes in C_7^{box 3}:
   exact min/median/max of max|f_hat|/33 and Dual Bohr [-2,2]^3 capture across all 1,016 orbits!
3. Explicit Anti-Bohr / Fourier-Flattened High-Rate C_7^{4..7} Constructions:
   (A) Keyed-Shift codes (d=4..7, incl. d=7 M=3,670 [99.57% of record!] and M=3,564 [33 shifts])
   (B) Symmetric C_7 Fiber-Switch Switch(A, C1, C2) on C_7^2(10)->d=4(100) and C_7^3(33)->d=6(1089)
   (C) Direct Fourier-Flattening SA on C_7^4 (exact 108 & 105) and C_7^5 (exact 367, 360, 350).
"""

import json
import math
import os
import time
import itertools
import numpy as np

OUT_DIR = "/home/callard/shannon/research/05_exact_theta_stages/stage36_exact_asymptotic_paradigms/phase2_track3"
os.makedirs(OUT_DIR, exist_ok=True)


# ============================================================================
# UTILITIES: INDEPENDENCE, EXACT DFT, STOP-BAND Y EXTRACTION, DUAL BOHR CAPTURE
# ============================================================================

def verify_indep(pts, q):
    arr = np.asarray(pts, dtype=np.int16)
    M, d = arr.shape
    assert len(set(map(tuple, arr.tolist()))) == M, "Duplicate codewords!"
    # Fast vectorized pairwise check for M <= 5000
    chunk = 512
    for i in range(0, M, chunk):
        a = arr[i:i + chunk]
        # compare against arr[i:]
        b = arr[i:]
        diff = (a[:, None, :] - b[None, :, :]) % q
        cdist = np.minimum(diff, q - diff)
        conf = np.all(cdist <= 1, axis=2)
        # ignore diagonal and lower triangle within chunk
        for ii in range(a.shape[0]):
            conf[ii, :ii + 1] = False
        if np.any(conf):
            raise AssertionError(f"Conflict detected in code of size {M}, q={q}, d={d}!")
    return True


def exact_dft_abs(pts, q):
    arr = np.asarray(pts, dtype=np.int64)
    M, d = arr.shape
    grid = np.zeros((q,) * d, dtype=np.float64)
    grid[tuple(arr[:, k] for k in range(d))] = 1.0
    F = np.fft.fftn(grid)
    return F


def is_stopband(xi, q):
    sb = (q - 1) // 2  # 2 for q=5, 3 for q=7
    return any(v == sb or v == q - sb for v in xi)


def rank_mod_q(rows, q):
    """Exact rank over F_q (prime q)."""
    if not rows:
        return 0
    A = [list(r) for r in rows]
    m = len(A)
    n = len(A[0])
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i][c] % q != 0:
                piv = i
                break
        if piv is None:
            continue
        A[r], A[piv] = A[piv], A[r]
        inv = pow(int(A[r][c]) % q, q - 2, q)
        A[r] = [(v * inv) % q for v in A[r]]
        for i in range(r + 1, m):
            f = A[i][c] % q
            if f != 0:
                A[i] = [(A[i][j] - f * A[r][j]) % q for j in range(n)]
        r += 1
    return r


def extract_top_d_modes(F, q, stopband_only=True):
    """
    Extract top d linearly independent nonzero frequencies xi in F_q^d sorted by |F[xi]|.
    Matches the exact pipeline of BEAT1_T36_1 & BEAT2_DIAGNOSTIC_PROBES.
    """
    d = F.ndim
    M = float(np.real(F[(0,) * d]))
    mag = np.abs(F).ravel()
    # Sort indices descending
    order = np.argsort(-mag)
    sb_val = (q - 1) // 2
    rows = []
    mags = []
    phases = []
    cur_rank = 0
    shape = (q,) * d
    for idx in order:
        if idx == 0:
            continue
        xi = np.unravel_index(int(idx), shape)
        if stopband_only and not any(v == sb_val or v == q - sb_val for v in xi):
            continue
        # Canonicalize sign (avoid adding -xi)
        cand = rows + [list(xi)]
        if rank_mod_q(cand, q) > cur_rank:
            rows.append(list(xi))
            mags.append(float(mag[idx]) / M)
            # Note: numpy fftn uses exp(-2pi i xi.x / q), so arg(F[xi]) ~ -2pi mu / q
            ang = float(np.angle(F[xi]))
            phases.append(ang)
            cur_rank += 1
            if cur_rank == d:
                break
    return np.array(rows, dtype=np.int64), mags, phases


def bohr_capture_metrics(pts, Y, phases, q):
    """
    Measure Dual Bohr box capture in Y^{-1}(shift + [-r_box, r_box]^d)
    where r_box = (q - 3)//2 (r_box = 1 for C_5 [size 3^d], r_box = 2 for C_7 [size 5^d]).
    Computes BOTH optimal per-axis shift AND 0-parameter circular phase centering,
    plus L1-Bohr ball mean norm & quantiles.
    """
    arr = np.asarray(pts, dtype=np.int64)
    M, d = arr.shape
    r_box = (q - 3) // 2  # 1 for q=5, 2 for q=7
    box_side = 2 * r_box + 1  # 3 for q=5, 5 for q=7
    vol_frac = (box_side / float(q)) ** d

    # Yx mod q: M x d
    Yx = (arr @ Y.T) % q

    # 1) Optimal per-axis shift (for each axis j, maximize count in [-r_box, r_box] after shift)
    opt_shifts = []
    for j in range(d):
        col = Yx[:, j]
        best_s, best_cnt = 0, -1
        for s in range(q):
            centered = (col - s + q // 2) % q - (q // 2)
            cnt = int(np.sum(np.abs(centered) <= r_box))
            if cnt > best_cnt:
                best_cnt = cnt
                best_s = s
        opt_shifts.append(best_s)
    opt_shifts = np.array(opt_shifts, dtype=np.int64)
    Yc_opt = (Yx - opt_shifts[None, :] + q // 2) % q - (q // 2)
    cap_opt = float(np.mean(np.all(np.abs(Yc_opt) <= r_box, axis=1)))
    mean_l1_opt = float(np.mean(np.sum(np.abs(Yc_opt), axis=1)))
    l1_vals = np.sum(np.abs(Yc_opt), axis=1)

    # 2) Zero-parameter circular phase centering:
    # Since F[xi] = sum exp(-2pi i (xi.x)/q), phase(F[xi]) ~ -2pi (s_j) / q
    phase_shifts = np.array([int(round(-ang * q / (2.0 * math.pi))) % q for ang in phases], dtype=np.int64)
    Yc_ph = (Yx - phase_shifts[None, :] + q // 2) % q - (q // 2)
    cap_ph = float(np.mean(np.all(np.abs(Yc_ph) <= r_box, axis=1)))

    # Uniform random expected mean L1 per coord:
    # For q=5: (0+1+1+2+2)/5 = 6/5 = 1.2; for q=7: (0+1+1+2+2+3+3)/7 = 12/7 = 1.7143
    unif_mean_l1 = d * (sum(abs(v) for v in range(-(q // 2), q // 2 + 1)) / float(q))

    out = {
        "r_box": r_box,
        "box_vol_frac": vol_frac,
        "cap_opt_shift": cap_opt,
        "vol_enrichment_opt": cap_opt / vol_frac,
        "cap_0param_phase": cap_ph,
        "vol_enrichment_0param": cap_ph / vol_frac,
        "mean_l1_opt": mean_l1_opt,
        "unif_mean_l1": unif_mean_l1,
        "opt_shifts": opt_shifts.tolist(),
        "phase_shifts": phase_shifts.tolist(),
        "l1_capture": {
            f"L1<={r}": float(np.mean(l1_vals <= r))
            for r in range(max(1, d - 1), d + 3)
        },
    }
    return out


def analyze_code(name, pts, q, check_edges=True):
    if check_edges:
        verify_indep(pts, q)
    arr = np.asarray(pts, dtype=np.int64)
    M, d = arr.shape
    F = exact_dft_abs(arr, q)
    mag = np.abs(F) / float(M)
    mag_nz = mag.copy()
    mag_nz[(0,) * d] = 0.0
    max_all = float(mag_nz.max())

    # Stop-band mask: at least one coord in {sb, q-sb}
    sb = (q - 1) // 2
    # Build pass-band mask (all coords NOT in {sb, q-sb})
    pb_coords = [c for c in range(q) if c != sb and c != q - sb]
    pb_mask = np.zeros((q,) * d, dtype=bool)
    pb_mask[np.ix_(*([pb_coords] * d))] = True
    mag_sb = mag_nz.copy()
    mag_sb[pb_mask] = 0.0
    max_sb = float(mag_sb.max())

    # Additive energy E(C)/M^3
    E_over_M3 = float(np.sum(np.abs(F) ** 4)) / (float(q) ** d) / (float(M) ** 3)
    # Stop-band L2 share of nonzero energy
    tot_nz_l2 = float(np.sum(mag_nz ** 2))
    sb_l2 = float(np.sum(mag_sb ** 2))
    sb_l2_share = sb_l2 / tot_nz_l2 if tot_nz_l2 > 0 else 0.0

    # Extract top d stop-band modes (and also top d all-mode for comparison)
    Y_sb, mags_sb, ph_sb = extract_top_d_modes(F, q, stopband_only=True)
    bohr_sb = bohr_capture_metrics(arr, Y_sb, ph_sb, q)

    Y_all, mags_all, ph_all = extract_top_d_modes(F, q, stopband_only=False)
    bohr_all = bohr_capture_metrics(arr, Y_all, ph_all, q)

    return {
        "name": name,
        "q": q,
        "d": d,
        "M": M,
        "rate": M ** (1.0 / d),
        "max_fhat_all": max_all,
        "max_fhat_sb": max_sb,
        "E_over_M3": E_over_M3,
        "sb_l2_share": sb_l2_share,
        "top_d_sb_mags": [round(x, 6) for x in mags_sb],
        "Y_sb": Y_sb.tolist(),
        "bohr_sb": bohr_sb,
        "bohr_all_cap_opt": bohr_all["cap_opt_shift"],
    }


# ============================================================================
# BLOCK 1: MANDATORY GATE G1 (C_5) FIBER-SWITCH & KEYED CRYSTALS
# ============================================================================

def run_block1_gate_g1_c5():
    print("\n=== BLOCK 1: GATE G1 (C_5) FIBER-SWITCH & KEYED CRYSTALS ===", flush=True)
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/dual/c7_b_c5_4_gate_g1_out.json") as f:
        g1_data = json.load(f)

    I5 = [(i, (2 * i) % 5) for i in range(5)]
    I5_2 = [a + b for a in I5 for b in I5]
    I5_3 = [a + b for a in I5_2 for b in I5]
    I5_4 = [a + b for a in I5_2 for b in I5_2]

    # Twisted_C5 (d=4, M=25): s_0=2, s_{1..4}=3
    Tw4 = [(i, (2 * i) % 5, j, ((2 if i == 0 else 3) * j) % 5) for i in range(5) for j in range(5)]

    # Exact Stage 25 J_4 (d=4, M=25, L_inf=0.600)
    J4 = [tuple(p) for p in g1_data["part1_c5_4"]["J4_pts"]]

    def app5(pts, perm, signs, sh):
        return sorted(tuple((signs[k] * p[perm[k]] + sh[k]) % 5 for k in range(len(perm))) for p in pts)

    # Exact Stage 25 S_8 (d=8, M=625, L_inf=0.360)
    C1_4 = app5(J4, (0, 2, 1, 3), (1, 4, 1, 4), (2, 1, 4, 2))
    C2_4 = app5(J4, (0, 3, 1, 2), (1, 4, 1, 1), (0, 3, 4, 4))
    U1_4 = sorted(set(J4) & set(C1_4))
    U2_4 = sorted(set(J4) & set(C2_4))
    A1_4 = sorted(set(J4) - set(U1_4) - set(U2_4))
    R1_4 = sorted(set(C1_4) - set(U1_4))
    R2_4 = sorted(set(C2_4) - set(U2_4))
    S8 = sorted(
        [a + b for a in A1_4 for b in A1_4]
        + [u + w for u in U1_4 for w in R1_4]
        + [u + w for u in U2_4 for w in R2_4]
        + [z + v for v in U1_4 for z in R2_4]
        + [z + v for v in U2_4 for z in R1_4]
    )

    # AsymS6 = Switch(J_4, I_5): d=6, M=125
    # Recall J_4 has 5 fibers over first 2 coords? Build exact Keyed_C5_6 and Keyed_C5_8 (exact optimal M=125, 625!)
    rng = np.random.default_rng(2026036)

    # Exact-Optimal Keyed-Shift C_5^6 (M=125 = 5^3): C0 = I5_2 (d=4, M=25) keyed by T = I5 (d=2, M=5)
    # Better: C0 = J4 (d=4, M=25) keyed by T = I5 (d=2, M=5) -> 5 random shifts!
    # AND Keyed-Shift C_5^8 (M=625 = 5^4): C0 = J4 (d=4, M=25) keyed by T = J4 (d=4, M=25) -> 25 random shifts!
    sh_c5_6 = rng.integers(0, 5, size=(len(I5), 4))
    Keyed_C5_6 = [
        tuple((c[k] + int(sh_c5_6[u, k])) % 5 for k in range(4)) + t
        for u, t in enumerate(I5) for c in J4
    ]
    sh_c5_8 = rng.integers(0, 5, size=(len(J4), 4))
    Keyed_C5_8 = [
        tuple((c[k] + int(sh_c5_8[u, k])) % 5 for k in range(4)) + t
        for u, t in enumerate(J4) for c in J4
    ]
    # Also Keyed_I5_8: C0 = I5_2 keyed by T = I5_2 (25 random shifts)
    sh_i5_8 = rng.integers(0, 5, size=(len(I5_2), 4))
    Keyed_I5_8 = [
        tuple((c[k] + int(sh_i5_8[u, k])) % 5 for k in range(4)) + t
        for u, t in enumerate(I5_2) for c in I5_2
    ]

    # Also build exact 16D S_16 sample/exact marginal check (don't allocate 5^16 array; compute exact Bohr via S_16 points!)
    cfg16 = g1_data["part3_s8_s16"]["S16_config"]
    C1_8 = app5(S8, cfg16["perm"], cfg16["signs"], cfg16["sh1"])
    C2_8 = app5(S8, cfg16["perm"], cfg16["signs"], cfg16["sh2"])
    U1_8 = sorted(set(S8) & set(C1_8))
    U2_8 = sorted(set(S8) & set(C2_8))
    A1_8 = sorted(set(S8) - set(U1_8) - set(U2_8))
    R1_8 = sorted(set(C1_8) - set(U1_8))
    R2_8 = sorted(set(C2_8) - set(U2_8))
    # Verify S16 size = 625^2 = 390,625
    s16_size = len(A1_8)**2 + 2*len(U1_8)*len(R1_8) + 2*len(U2_8)*len(R2_8)
    assert s16_size == 390625

    res = {}
    for nm, pts in [
        ("C5_d4_I5_2", I5_2),
        ("C5_d4_Twisted", Tw4),
        ("C5_d4_J4", J4),
        ("C5_d6_I5_3", I5_3),
        ("C5_d6_Keyed_J4xI5", Keyed_C5_6),
        ("C5_d8_I5_4", I5_4),
        ("C5_d8_S8", S8),
        ("C5_d8_Keyed_I5xI5", Keyed_I5_8),
        ("C5_d8_Keyed_J4xJ4", Keyed_C5_8),
    ]:
        r = analyze_code(nm, pts, q=5, check_edges=True)
        res[nm] = r
        print(
            f"  {nm:20s} (d={r['d']}, M={r['M']:3d}): max|f|/M={r['max_fhat_sb']:.4f}, "
            f"E/M^3={r['E_over_M3']:.5f}, Bohr[-1,1]^d={100*r['bohr_sb']['cap_opt_shift']:5.2f}% "
            f"({r['bohr_sb']['vol_enrichment_opt']:.2f}x), 0-par={100*r['bohr_sb']['cap_0param_phase']:5.2f}%",
            flush=True,
        )

    # Exact S_16 top-16 marginal stop-band modes & exact [-1,1]^16 Bohr capture!
    # Recall S_16's exact L_inf = 0.323136 is attained strictly on marginal modes (xi, 0) & (0, eta)
    # because mixed_16D_UB = 0.191276 < 0.323136!
    F8 = exact_dft_abs(S8, 5)
    FC1_8 = exact_dft_abs(C1_8, 5)
    FC2_8 = exact_dft_abs(C2_8, 5)
    Fm16 = ((625.0 - 64.0) / 625.0) * F8 + (32.0 / 625.0) * (FC1_8 + FC2_8)
    # Top 8 linearly independent stop-band modes of Fm16 on first 8 coords + same on last 8 coords!
    Y8_s16, mags8_s16, ph8_s16 = extract_top_d_modes(Fm16, q=5, stopband_only=True)
    # Exact [-1,1]^16 Bohr capture on S_16 (block-diagonal Y16 = diag(Y8, Y8)!)
    # Because Y16 is block-diagonal, indicator of [-1,1]^16 factorizes across the 5 pieces of S_16!
    # Compute optimal per-axis shift on marginal S_16 distribution:
    # Marginal weights on Z_5^8: (561/625)*1_{S8} + (32/625)*(1_{C1_8} + 1_{C2_8})
    def box_count_8(pts_sub, Y8, shifts8):
        arr = np.asarray(pts_sub, dtype=np.int64)
        Yx = (arr @ Y8.T) % 5
        Yc = (Yx - shifts8[None, :] + 2) % 5 - 2
        return int(np.sum(np.all(np.abs(Yc) <= 1, axis=1)))

    # Optimal shifts for each of the 8 axes under exact S_16 marginal
    opt_sh8 = []
    for j in range(8):
        best_s, best_w = 0, -1.0
        for s in range(5):
            w = 0.0
            for pts_sub, wt in [(S8, 561.0), (C1_8, 32.0), (C2_8, 32.0)]:
                arr = np.asarray(pts_sub, dtype=np.int64)
                col = (arr @ Y8_s16[j]) % 5
                c = (col - s + 2) % 5 - 2
                w += wt * float(np.sum(np.abs(c) <= 1))
            if w > best_w:
                best_w = w
                best_s = s
        opt_sh8.append(best_s)
    opt_sh8 = np.array(opt_sh8, dtype=np.int64)
    c_A1 = box_count_8(A1_8, Y8_s16, opt_sh8)
    c_U1 = box_count_8(U1_8, Y8_s16, opt_sh8)
    c_U2 = box_count_8(U2_8, Y8_s16, opt_sh8)
    c_R1 = box_count_8(R1_8, Y8_s16, opt_sh8)
    c_R2 = box_count_8(R2_8, Y8_s16, opt_sh8)
    s16_in_box = c_A1 * c_A1 + 2 * c_U1 * c_R1 + 2 * c_U2 * c_R2
    s16_cap = s16_in_box / 390625.0
    s16_vol = (3.0 / 5.0) ** 16
    res["C5_d16_S16_exact"] = {
        "name": "C5_d16_S16_exact",
        "q": 5, "d": 16, "M": 390625, "rate": math.sqrt(5.0),
        "max_fhat_all": float(g1_data["part3_s8_s16"]["S16_full_16D_L_inf_exact"]),
        "max_fhat_sb": float(mags8_s16[0]),
        "top_8_marginal_mags": [round(x, 6) for x in mags8_s16],
        "Y8_block": Y8_s16.tolist(),
        "bohr_sb_16d_exact_count": s16_in_box,
        "bohr_sb_16d_cap_opt": s16_cap,
        "bohr_sb_16d_vol_frac": s16_vol,
        "bohr_sb_16d_enrichment": s16_cap / s16_vol,
    }
    print(
        f"  {'C5_d16_S16_exact':20s} (d=16, M=390625): max|f|/M={mags8_s16[0]:.6f}, "
        f"Bohr[-1,1]^16={100*s16_cap:6.3f}% ({s16_cap/s16_vol:.2f}x, vol={100*s16_vol:.4f}%)",
        flush=True,
    )
    return res


# ============================================================================
# BLOCK 2: EXHAUSTIVE ALL-1,016-ORBITS CENSUS OF EXACT MAXIMAL C_7^3 (33)
# ============================================================================

def decode_c7_cube_orbit_line(line):
    parts = line.strip().split()
    oid = int(parts[0])
    stab = int(parts[1])
    osize = int(parts[2])
    masks = [int(x, 16) for x in parts[3:10]]
    pts = []
    for x0, m in enumerate(masks):
        for bit in range(49):
            if (m >> bit) & 1:
                x1, x2 = divmod(bit, 7)
                pts.append((x0, x1, x2))
    assert len(pts) == 33
    return oid, stab, osize, pts


def run_block2_c7_cube_1016_census():
    print("\n=== BLOCK 2: EXHAUSTIVE ALL-1,016-ORBITS CENSUS OF C_7^3 (M=33) ===", flush=True)
    path = "/home/callard/shannon/search/upper/c7_cube_33_orbits.txt"
    max_sbs = []
    max_alls = []
    caps_opt = []
    caps_0p = []
    energies = []
    weights = []
    min_sb_rec = None
    max_sb_rec = None
    min_cap_rec = None
    max_cap_rec = None

    t0 = time.time()
    n_orbits = 0
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            oid, stab, osize, pts = decode_c7_cube_orbit_line(line)
            if n_orbits < 25:
                verify_indep(pts, 7)
            r = analyze_code(f"C7_d3_orb{oid}", pts, q=7, check_edges=False)
            n_orbits += 1
            max_sbs.append(r["max_fhat_sb"])
            max_alls.append(r["max_fhat_all"])
            caps_opt.append(r["bohr_sb"]["cap_opt_shift"])
            caps_0p.append(r["bohr_sb"]["cap_0param_phase"])
            energies.append(r["E_over_M3"])
            weights.append(osize)

            summary = {
                "oid": oid, "stab": stab, "osize": osize,
                "max_fhat_sb": r["max_fhat_sb"], "max_fhat_all": r["max_fhat_all"],
                "cap_opt": r["bohr_sb"]["cap_opt_shift"], "cap_0p": r["bohr_sb"]["cap_0param_phase"],
                "E_over_M3": r["E_over_M3"], "Y_sb": r["Y_sb"],
            }
            if min_sb_rec is None or r["max_fhat_sb"] < min_sb_rec["max_fhat_sb"]:
                min_sb_rec = summary
            if max_sb_rec is None or r["max_fhat_sb"] > max_sb_rec["max_fhat_sb"]:
                max_sb_rec = summary
            if min_cap_rec is None or r["bohr_sb"]["cap_opt_shift"] < min_cap_rec["cap_opt"]:
                min_cap_rec = summary
            if max_cap_rec is None or r["bohr_sb"]["cap_opt_shift"] > max_cap_rec["cap_opt"]:
                max_cap_rec = summary

    # Verify independence on extreme orbits explicitly!
    with open(path) as f:
        lines = [l for l in f if l.strip() and not l.startswith("#")]
    for rec in (min_sb_rec, max_sb_rec, min_cap_rec, max_cap_rec):
        _, _, _, pts = decode_c7_cube_orbit_line(lines[rec["oid"]])
        verify_indep(pts, 7)

    w = np.array(weights, dtype=np.float64)
    w /= w.sum()
    dt = time.time() - t0
    out = {
        "n_orbits": n_orbits,
        "total_33_sets": int(sum(weights)),
        "elapsed_s": round(dt, 3),
        "max_fhat_sb": {
            "min": float(np.min(max_sbs)),
            "weighted_mean": float(np.sum(w * np.array(max_sbs))),
            "median_orbit": float(np.median(max_sbs)),
            "max": float(np.max(max_sbs)),
        },
        "max_fhat_all": {
            "min": float(np.min(max_alls)),
            "weighted_mean": float(np.sum(w * np.array(max_alls))),
            "max": float(np.max(max_alls)),
        },
        "bohr_cap_opt": {
            "min": float(np.min(caps_opt)),
            "weighted_mean": float(np.sum(w * np.array(caps_opt))),
            "median_orbit": float(np.median(caps_opt)),
            "max": float(np.max(caps_opt)),
            "frac_orbits_ge_90pct": float(np.mean(np.array(caps_opt) >= 0.90)),
            "frac_orbits_ge_80pct": float(np.mean(np.array(caps_opt) >= 0.80)),
        },
        "extremes": {
            "min_sb_orbit": min_sb_rec,
            "max_sb_orbit": max_sb_rec,
            "min_cap_orbit": min_cap_rec,
            "max_cap_orbit": max_cap_rec,
        },
    }
    print(
        f"  Scanned {n_orbits} orbits ({sum(weights):,} optimal 33-sets) in {dt:.2f}s:\n"
        f"    max|f_hat|_sb/33: min={out['max_fhat_sb']['min']:.4f}, mean={out['max_fhat_sb']['weighted_mean']:.4f}, max={out['max_fhat_sb']['max']:.4f}\n"
        f"    Bohr[-2,2]^3 opt: min={100*out['bohr_cap_opt']['min']:.2f}%, mean={100*out['bohr_cap_opt']['weighted_mean']:.2f}%, max={100*out['bohr_cap_opt']['max']:.2f}%",
        flush=True,
    )
    return out


# ============================================================================
# BLOCK 3: ANTI-BOHR / FOURIER-FLATTENED HIGH-RATE C_7^{4..7} CONSTRUCTIONS
# ============================================================================

def load_c7_records():
    c2 = [(int((7 * k) // 10) % 7, int((21 * k) // 10) % 7) for k in range(10)]
    with open("/home/callard/shannon/search/upper/c7_cube_33_orbits.txt") as f:
        for line in f:
            if not line.startswith("#") and line.strip():
                _, _, _, c3 = decode_c7_cube_orbit_line(line)
                break
    def load_txt(p):
        out = []
        with open(p) as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith("#"):
                    continue
                ps = s.replace(",", " ").split()
                if all(v.lstrip("-").isdigit() for v in ps):
                    out.append(tuple(int(v) % 7 for v in ps))
        return out
    c4 = load_txt("/home/callard/shannon/research/02_discovery_stages/stage12/plan_a1_cont_md/seeds/seed_d4_108.txt")
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d5_chiral_367_champion.json") as f:
        d5j = json.load(f)
    c5 = [tuple(int(x) % 7 for x in row) for row in d5j["vertices"]]
    with open("/home/callard/shannon/research/04_specialized_attacks/stage25_theta_c7/primal/d6_chiral_1118_champion.json") as f:
        d6j = json.load(f)
    c6 = [tuple(int(x) % 7 for x in row) for row in d6j["vertices"]]
    with open("/home/callard/shannon/external/c7_proof_bundle/certificates/witness_k7_3686.json") as f:
        d7j = json.load(f)
    c7 = [tuple(int(x) % 7 for x in row) for row in d7j["words"]]
    return c2, c3, c4, c5, c6, c7


def build_symmetric_switch_c7(A, q=7, rng=None):
    """
    Build exact C_7 symmetric fiber-switch Switch(A, C1, C2) subset C_7^{box 2d} of size |A|^2!
    Search random Aut(C_7^d) copies C1, C2 maximizing disjoint overlap |U1|+|U2| and minimizing max|f|/M!
    """
    if rng is None:
        rng = np.random.default_rng(777)
    d = len(A[0])
    A_set = set(A)
    M = len(A)
    best = None

    # Pre-find a pool of Aut(C_7^d) copies with significant overlap with A
    # Aut(C_7^d) = S_d ltimes D_7^d (permutations, sign flips +/-1, translations mod 7)
    copies = []
    for _ in range(800):
        perm = rng.permutation(d)
        signs = rng.choice([-1, 1], size=d)
        sh = rng.integers(0, q, size=d)
        C = set(tuple((int(signs[k]) * p[perm[k]] + int(sh[k])) % q for k in range(d)) for p in A)
        U = A_set & C
        if max(2, M // 6) <= len(U) <= M // 2:
            copies.append((C, U, perm.tolist(), signs.tolist(), sh.tolist()))
        if len(copies) >= 120:
            break

    # Find pair (C1, C2) with disjoint U1, U2 and |U1| == |U2| (for clean M^2 formula:
    # wait: check if |U1| != |U2| STILL gives M^2!!
    # Check: (M - u1 - u2)^2 + 2 u1 (M - u1) + 2 u2 (M - u2)
    #      = M^2 - 2M(u1+u2) + u1^2 + 2 u1 u2 + u2^2 + 2 M u1 - 2 u1^2 + 2 M u2 - 2 u2^2
    #      = M^2 - (u1 - u2)^2!!
    # AHA!! EXACT M^2 happens IFF u1 == u2!! What a catch!)
    by_u = {}
    for item in copies:
        by_u.setdefault(len(item[1]), []).append(item)

    best_S = None
    best_score = 1e9
    best_meta = None
    # Sort u descending so we get largest switching fraction!
    for u in sorted(by_u.keys(), reverse=True):
        lst = by_u[u]
        if len(lst) < 2:
            continue
        checked = 0
        for i in range(len(lst)):
            C1, U1, p1, s1, sh1 = lst[i]
            for j in range(i + 1, len(lst)):
                C2, U2, p2, s2, sh2 = lst[j]
                if U1 & U2:
                    continue
                # Valid Switch(A, C1, C2) of exact size M^2!
                A1 = sorted(A_set - U1 - U2)
                R1 = sorted(C1 - U1)
                R2 = sorted(C2 - U2)
                U1s = sorted(U1)
                U2s = sorted(U2)
                # Fast marginal spectral check BEFORE building full 2d FFT!
                # Marginal of S on first d coords (and second d coords!) is identical:
                # ((M - 2u)/M)*A + (u/M)*(C1 + C2)! Wait: check exact marginal weights:
                # First coord has: A1 gets |A1|=M-2u; U1 gets |R1|=M-u; U2 gets |R2|=M-u;
                #                  R2 gets |U1|=u; R1 gets |U2|=u.
                # Total weight on x:
                #   x in A1: M-2u = (M-2u)
                #   x in U1: M-u = (M-2u) + u (from C1!)
                #   x in U2: M-u = (M-2u) + u (from C2!)
                #   x in R1: u (from C1!)
                #   x in R2: u (from C2!)
                # SO EXACT MARGINAL IS ((M-2u)/M)*1_A + (u/M)*(1_C1 + 1_C2)!!
                F_A = exact_dft_abs(A, q)
                F_1 = exact_dft_abs(list(C1), q)
                F_2 = exact_dft_abs(list(C2), q)
                Fm = ((M - 2 * u) / float(M)) * F_A + (u / float(M)) * (F_1 + F_2)
                am = np.abs(Fm) / float(M)
                am[(0,) * d] = 0.0
                score = float(am.max())
                if score < best_score:
                    best_score = score
                    best_S = (
                        [a + b for a in A1 for b in A1]
                        + [x + y for x in U1s for y in R1]
                        + [x + y for x in U2s for y in R2]
                        + [y + x for x in U1s for y in R2]
                        + [y + x for x in U2s for y in R1]
                    )
                    best_meta = {"u": u, "marginal_max": score, "M2": len(best_S)}
                checked += 1
                if checked >= 80:
                    break
            if checked >= 80:
                break
        if best_S is not None and u >= M // 4:
            break
    return best_S, best_meta


def build_keyed_c7(C0, T, rng, n_trials=20, allow_aut=True):
    """
    Build keyed-shift (and optionally Aut-rotated!) code {(Aut_u(c) + a_u, t_u)} in C_7^{N+s}.
    Returns best flattened code over n_trials random shift/aut assignments.
    """
    N = len(C0[0])
    s = len(T[0])
    # Precompute |T| random Aut+shift choices; evaluate fast via marginal / exact DFT for small N+s!
    # Wait: if N+s <= 6 (7^6 = 117,649), exact DFT takes 8ms; for N+s = 7 (7^7 = 823,543), ~80ms!
    best_pts = None
    best_l_inf = 1e9
    for tr in range(n_trials):
        pts = []
        for u, t in enumerate(T):
            sh = rng.integers(0, 7, size=N)
            if allow_aut:
                perm = rng.permutation(N)
                signs = rng.choice([-1, 1], size=N)
                for c in C0:
                    pts.append(tuple((int(signs[k]) * c[perm[k]] + int(sh[k])) % 7 for k in range(N)) + t)
            else:
                for c in C0:
                    pts.append(tuple((c[k] + int(sh[k])) % 7 for k in range(N)) + t)
        F = exact_dft_abs(pts, 7)
        mag = np.abs(F) / float(len(pts))
        mag[(0,) * (N + s)] = 0.0
        # Check bulk-touching max AND global max
        l_inf = float(mag.max())
        if l_inf < best_l_inf:
            best_l_inf = l_inf
            best_pts = pts
    return best_pts


def flatten_sa_c7(init_pts, target_size=None, steps=3000, seed=42):
    """
    Direct Fourier-Flattening Simulated Annealing ("Anti-Bohr Optimizer") on C_7^d!
    Maintains an EXACT independent set of fixed size M (starting from init_pts or dropping
    to target_size) and performs conflict-free 1-word swap moves specifically minimizing
    max_{xi != 0} |f_hat(xi)| / M via exact incremental DFT updates!
    """
    rng = np.random.default_rng(seed)
    pts = list(init_pts)
    d = len(pts[0])
    if target_size is not None and target_size < len(pts):
        idx_keep = rng.choice(len(pts), size=target_size, replace=False)
        pts = [pts[i] for i in idx_keep]
    M = len(pts)
    N = 7 ** d

    # Map tuple <-> flat index
    strides = [7 ** (d - 1 - k) for k in range(d)]
    def to_idx(p):
        s = 0
        for k in range(d):
            s += p[k] * strides[k]
        return s

    # Precompute neighbor list of 0 in C_7^d (size 3^d, including 0)
    nbr_offsets = list(itertools.product((-1, 0, 1), repeat=d))
    # Build lookup table of coordinates for all N vertices
    coords = np.zeros((N, d), dtype=np.int16)
    for idx in range(N):
        x = idx
        for k in range(d - 1, -1, -1):
            coords[idx, k] = x % 7
            x //= 7

    # Fast neighbor index table for d=4 (2401 x 81) or on-the-fly for d=5 (16807 x 243)
    nbr_arr = np.array(nbr_offsets, dtype=np.int16)  # (3^d, d)

    def get_nbr_indices(idx):
        p = coords[idx]
        nb = (p[None, :] + nbr_arr) % 7
        return nb @ np.array(strides, dtype=np.int64)

    # Track conflict count (number of codewords in closed neighborhood of each v)
    in_code = np.zeros(N, dtype=bool)
    conf_cnt = np.zeros(N, dtype=np.int16)
    code_indices = [to_idx(p) for p in pts]
    for ci in code_indices:
        in_code[ci] = True
        conf_cnt[get_nbr_indices(ci)] += 1

    # Exact initial DFT (complex128, flat length N)
    # Note: for incremental update, when swapping out u and swapping in v:
    #   F_new(xi) = F_old(xi) - exp(-2pi i (xi.u)/7) + exp(-2pi i (xi.v)/7)
    # Precompute 7-th roots of unity table
    omega = np.exp(-2j * np.pi * np.arange(7) / 7.0)
    # Build full character matrix? Wait: for d=4 (2401), 2401x2401 is 46MB (easy!);
    # for d=5 (16807), compute row on the fly via Kronecker outer product in ~0.08ms!
    grid = np.zeros((7,) * d, dtype=np.float64)
    for ci in code_indices:
        grid[tuple(coords[ci])] = 1.0
    F = np.fft.fftn(grid).ravel()

    def char_vec(idx):
        p = coords[idx]
        v = omega[(p[0] * np.arange(7)) % 7]
        for k in range(1, d):
            v = np.outer(v, omega[(p[k] * np.arange(7)) % 7]).ravel()
        return v

    # Objective: L_inf + tiny tie-break on L_12 smooth norm so gradient guides swaps!
    def obj(F_vec):
        mag = np.abs(F_vec[1:]) / float(M)
        linf = float(mag.max())
        # Smooth top-k mean (top 20) to guide SA even when max is tied
        l_smooth = float(np.mean(np.partition(mag, -20)[-20:]))
        return linf, linf + 0.15 * l_smooth

    cur_linf, cur_cost = obj(F)
    best_linf = cur_linf
    best_code = list(code_indices)

    accepted = 0
    for step in range(steps):
        # Pick random codeword u to vacate
        pos = int(rng.integers(0, M))
        u = code_indices[pos]
        nbs_u = get_nbr_indices(u)
        # Temporarily remove u
        conf_cnt[nbs_u] -= 1
        # Valid candidates v are all sites with conf_cnt == 0 (excluding u itself)!
        # Fast sample: check sites in nbs_u (local slides!) AND global free sites
        free = np.flatnonzero(conf_cnt == 0)
        # Remove u from free candidates
        if len(free) <= 1:
            conf_cnt[nbs_u] += 1
            continue
        # Sample up to 6 candidate replacements (mix of local & global) and pick best!
        k_cand = min(6, len(free))
        cands = rng.choice(free, size=k_cand, replace=False)
        cu = char_vec(u)
        F_minus = F - cu
        best_v = None
        best_v_cost = 1e9
        best_v_linf = 1e9
        best_F_new = None
        for v in cands:
            if v == u:
                continue
            F_try = F_minus + char_vec(v)
            li, co = obj(F_try)
            if co < best_v_cost:
                best_v_cost = co
                best_v_linf = li
                best_v = int(v)
                best_F_new = F_try

        if best_v is None:
            conf_cnt[nbs_u] += 1
            continue

        # Temperature schedule
        T_temp = 0.015 * ((0.0005 / 0.015) ** (step / float(max(1, steps - 1))))
        delta = best_v_cost - cur_cost
        if delta <= 0 or rng.random() < math.exp(-delta / T_temp):
            # Accept!
            in_code[u] = False
            in_code[best_v] = True
            conf_cnt[get_nbr_indices(best_v)] += 1
            code_indices[pos] = best_v
            F = best_F_new
            cur_cost = best_v_cost
            cur_linf = best_v_linf
            accepted += 1
            if cur_linf < best_linf:
                best_linf = cur_linf
                best_code = list(code_indices)
        else:
            # Reject
            conf_cnt[nbs_u] += 1

    final_pts = [tuple(int(x) for x in coords[ci]) for ci in best_code]
    verify_indep(final_pts, 7)
    return final_pts, {"accepted": accepted, "steps": steps, "best_linf": best_linf}


def run_block3_c7_antibohr():
    print("\n=== BLOCK 3: ANTI-BOHR / FOURIER-FLATTENED HIGH-RATE C_7^{4..7} ===", flush=True)
    c2, c3, c4, c5, c6, c7 = load_c7_records()
    rng = np.random.default_rng(36036)
    res = {}

    # Baseline records for direct side-by-side comparison
    for nm, pts in [
        ("Ref_C7_d4_108", c4),
        ("Ref_C7_d5_367", c5),
        ("Ref_C7_d6_1118", c6),
        ("Ref_C7_d7_3686", c7),
    ]:
        r = analyze_code(nm, pts, q=7, check_edges=True)
        res[nm] = r
        print(
            f"  [REF]  {nm:24s} (d={r['d']}, M={r['M']:4d}, rate={r['rate']:.4f}): "
            f"max|f|_sb={r['max_fhat_sb']:.4f}, Bohr[-2,2]^d={100*r['bohr_sb']['cap_opt_shift']:5.2f}% "
            f"({r['bohr_sb']['vol_enrichment_opt']:.2f}x)",
            flush=True,
        )

    # 3A: Keyed-Shift + Aut High-Rate Codes across d=4, 5, 6, 7
    keyed_specs = [
        ("Keyed_d4_10x10_M100", c2, c2, 25, True),
        ("Keyed_d5_33x10_M330", c3, c2, 15, True),
        ("Keyed_d6_33x33_M1089", c3, c3, 8, True),
        ("Keyed_d7_367x10_M3670", c5, c2, 4, True),
        ("Keyed_d7_108x33_M3564", c4, c3, 4, True),
    ]
    for nm, C0, T, ntr, use_aut in keyed_specs:
        pts = build_keyed_c7(C0, T, rng, n_trials=ntr, allow_aut=use_aut)
        r = analyze_code(nm, pts, q=7, check_edges=True)
        # Also compute bulk-touching max|fhat|/M (xi != 0 on first N coords!)
        N_blk = len(C0[0])
        F = exact_dft_abs(pts, 7)
        mag = np.abs(F) / float(len(pts))
        # Zero out tag-only slice xi_bulk == 0
        mag[(0,) * N_blk] = 0.0
        r["max_fhat_bulk_touching"] = float(mag.max())
        res[nm] = r
        print(
            f"  [KEY]  {nm:24s} (d={r['d']}, M={r['M']:4d}, rate={r['rate']:.4f}): "
            f"max|f|_sb={r['max_fhat_sb']:.4f} (bulk={r['max_fhat_bulk_touching']:.4f}), "
            f"Bohr[-2,2]^d={100*r['bohr_sb']['cap_opt_shift']:5.2f}% ({r['bohr_sb']['vol_enrichment_opt']:.2f}x)",
            flush=True,
        )

    # 3B: Exact Symmetric Fiber-Switch Switch(A, C1, C2) on C_7^2(10)->d=4(100) and C_7^3(33)->d=6(1089)
    for nm, base_code in [("SymSwitch_d4_10sq_M100", c2), ("SymSwitch_d6_33sq_M1089", c3)]:
        sw_pts, sw_meta = build_symmetric_switch_c7(base_code, q=7, rng=rng)
        assert sw_pts is not None, f"Failed to build symmetric switch for {nm}"
        r = analyze_code(nm, sw_pts, q=7, check_edges=True)
        r["switch_meta"] = sw_meta
        res[nm] = r
        print(
            f"  [SW]   {nm:24s} (d={r['d']}, M={r['M']:4d}, rate={r['rate']:.4f}): "
            f"max|f|_sb={r['max_fhat_sb']:.4f}, u={sw_meta['u']}, "
            f"Bohr[-2,2]^d={100*r['bohr_sb']['cap_opt_shift']:5.2f}% ({r['bohr_sb']['vol_enrichment_opt']:.2f}x)",
            flush=True,
        )

    # 3C: Direct Fourier-Flattening SA on C_7^4 (108, 105, 100) and C_7^5 (367, 360, 350)
    sa_specs = [
        ("FlatSA_d4_exact108", c4, 108, 4000, 101),
        ("FlatSA_d4_M105", c4, 105, 4000, 102),
        ("FlatSA_d4_M100", c4, 100, 4000, 103),
        ("FlatSA_d5_exact367", c5, 367, 1500, 201),
        ("FlatSA_d5_M360", c5, 360, 1500, 202),
        ("FlatSA_d5_M350", c5, 350, 1500, 203),
    ]
    for nm, init_c, tgt, st, sd in sa_specs:
        t0 = time.time()
        fpts, smeta = flatten_sa_c7(init_c, target_size=tgt, steps=st, seed=sd)
        r = analyze_code(nm, fpts, q=7, check_edges=True)
        r["sa_meta"] = smeta
        r["sa_elapsed_s"] = round(time.time() - t0, 2)
        # Save compact witness for FlatSA_d4_exact108 and FlatSA_d5_exact367 / M360 / M350
        if nm in ("FlatSA_d4_exact108", "FlatSA_d4_M105", "FlatSA_d5_exact367", "FlatSA_d5_M350"):
            r["witness_pts"] = [list(p) for p in fpts]
        res[nm] = r
        print(
            f"  [SA]   {nm:24s} (d={r['d']}, M={r['M']:4d}, rate={r['rate']:.4f}, {r['sa_elapsed_s']}s, acc={smeta['accepted']}): "
            f"max|f|_sb={r['max_fhat_sb']:.4f}, E/M^3={r['E_over_M3']:.4f}, "
            f"Bohr[-2,2]^d={100*r['bohr_sb']['cap_opt_shift']:5.2f}% ({r['bohr_sb']['vol_enrichment_opt']:.2f}x)",
            flush=True,
        )

    return res


def main():
    t0 = time.time()
    b1 = run_block1_gate_g1_c5()
    b2 = run_block2_c7_cube_1016_census()
    b3 = run_block3_c7_antibohr()

    out = {
        "block1_gate_g1_c5": b1,
        "block2_c7_cube_1016_census": b2,
        "block3_c7_antibohr": b3,
        "total_elapsed_s": round(time.time() - t0, 2),
    }
    out_path = os.path.join(OUT_DIR, "probe_s36_3_g1_and_antibohr_out.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nDONE in {out['total_elapsed_s']}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
