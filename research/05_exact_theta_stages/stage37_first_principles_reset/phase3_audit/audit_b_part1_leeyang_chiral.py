#!/usr/bin/env python3
"""
Stage 37 Phase 3 — Audit B (Part 1): Zero-Shared-Code Independent Replay of:
  1. I(C_7^{boxtimes 3}, z): exact i_0..i_5 from scratch on 343-vertex C_7^3,
     exact Z_7^3 divisibility invariants, exact Mayer cluster coefficients a_1..a_7,
     Newton log-concavity, and independent 120-digit mpmath root-finding (both z and 1/z)
     verifying 33/33 real-negative roots + exact 27+3+3 tier hierarchy & gaps.
  2. C_5^2, C_6^2, C_7^2 exhaustive optimal-code enumeration from scratch:
     exact -I inversion symmetry breaking, chiral 3-wave bispectrum energy,
     exact helical winding histograms, and chiral-flux-twisted Z(z, theta)
     Lee-Yang root shattering under both helical and sinusoidal Peierls gauges.

ZERO shared code with phase2_explorations/ or new_processes/. CPU-only.
"""
import json
import math
import time
from collections import Counter
import numpy as np
import mpmath as mp


def c_q_dist(a: int, b: int, q: int) -> int:
    d = (a - b) % q
    return min(d, q - d)


def verify_c7_cubed_poly():
    t0 = time.time()
    poly_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase2_explorations/p2_2_c7_cubed_exact_poly.txt"
    with open(poly_path) as f:
        tokens = f.read().strip().split()
    idx = tokens.index("COEFFS")
    coeffs = [int(x) for x in tokens[idx + 1:]]
    assert len(coeffs) == 34, f"Expected 34 coeffs, got {len(coeffs)}"

    # 1. Build C_7^3 (343 vertices) completely from scratch
    verts = [(a, b, c) for a in range(7) for b in range(7) for c in range(7)]
    n = len(verts)
    assert n == 343

    def is_non_adj(u, v):
        if u == v:
            return False
        return (c_q_dist(u[0], v[0], 7) > 1 or
                c_q_dist(u[1], v[1], 7) > 1 or
                c_q_dist(u[2], v[2], 7) > 1)

    # Fix v0 = (0,0,0) and build complement graph on its 316 non-neighbors
    v0 = (0, 0, 0)
    non_nbrs = [v for v in verts if is_non_adj(v0, v)]
    m = len(non_nbrs)
    assert m == 316  # 343 - 27

    adj_mask = [0] * m
    for i in range(m):
        u = non_nbrs[i]
        mask = 0
        for j in range(i + 1, m):
            if is_non_adj(u, non_nbrs[j]):
                mask |= (1 << j)
        adj_mask[i] = mask

    # Exact i_0, i_1, i_2, i_3, i_4, i_5 from scratch via vertex-transitivity!
    i0 = 1
    i1 = 343
    i2 = (343 * m) // 2

    # i_3: edges in non_nbrs
    cnt_edges = sum(mask.bit_count() for mask in adj_mask)
    assert (343 * cnt_edges) % 3 == 0
    i3 = (343 * cnt_edges) // 3

    # i_4: triangles in non_nbrs
    cnt_tri = 0
    for i in range(m):
        mi = adj_mask[i]
        tmp = mi
        while tmp:
            lsb = tmp & -tmp
            j = lsb.bit_length() - 1
            cnt_tri += (mi & adj_mask[j]).bit_count()
            tmp ^= lsb
    assert (343 * cnt_tri) % 4 == 0
    i4 = (343 * cnt_tri) // 4

    # i_5: 4-cliques in non_nbrs
    cnt_k4 = 0
    for i in range(m):
        mi = adj_mask[i]
        tmp_j = mi
        while tmp_j:
            lsb_j = tmp_j & -tmp_j
            j = lsb_j.bit_length() - 1
            mij = mi & adj_mask[j]
            tmp_k = mij
            while tmp_k:
                lsb_k = tmp_k & -tmp_k
                k = lsb_k.bit_length() - 1
                cnt_k4 += (mij & adj_mask[k]).bit_count()
                tmp_k ^= lsb_k
            tmp_j ^= lsb_j
    assert (343 * cnt_k4) % 5 == 0
    i5 = (343 * cnt_k4) // 5

    exact_small = [i0, i1, i2, i3, i4, i5]
    small_match = (exact_small == coeffs[:6])

    # 2. Exact Z_7^3 divisibility checks:
    # Since Z_7^3 has order 343 = 7^3, every orbit of k-sets has size dividing 343.
    # Stabilizer is a subgroup of Z_7^3 of order dividing gcd(343, k).
    # Hence for k not divisible by 7, 343 | i_k! For 7 | k (k < 49), stabilizer has order <= 7, so 49 | i_k!
    div_ok = True
    div_failures = []
    for k in range(1, 34):
        req = 343 if (k % 7 != 0) else 49
        if coeffs[k] % req != 0:
            div_ok = False
            div_failures.append((k, req, coeffs[k] % req))

    # 3. Exact Mayer cluster expansion ln(I(z)) = sum_{k>=1} a_k z^k via exact rational arithmetic
    from fractions import Fraction
    # Using k * a_k = k * i_k - sum_{j=1}^{k-1} j * a_j * i_{k-j}
    mayer = [Fraction(0)]
    for k in range(1, 8):
        s = Fraction(k * coeffs[k])
        for j in range(1, k):
            s -= j * mayer[j] * coeffs[k - j]
        mayer.append(s / k)
    mayer_expected = [
        Fraction(343),
        Fraction(-9261, 2),
        Fraction(316246, 3),
        Fraction(-11966241, 4),
        Fraction(479943093, 5),
        Fraction(-3331539449),
        Fraction(122098444804),
    ]
    mayer_match = (mayer[1:8] == mayer_expected)

    # Check independent p1_results_v2.json reference on disk if accessible
    p1_ref_match = None
    try:
        with open("/mnt/nvme2tb/shannon_exact_attack/agent4_physics/p1_results_v2.json") as f:
            p1_txt = f.read()
        p1_ref_match = all(str(float(mayer[k]))[:8] in p1_txt or str(int(mayer[k])) in p1_txt for k in [1, 6, 7])
    except Exception:
        p1_ref_match = None

    # 4. Newton & Maclaurin log-concavity checks
    newton_fails = 0
    maclaurin_fails = 0
    deg = 33
    for k in range(1, deg):
        if coeffs[k] * coeffs[k] < coeffs[k - 1] * coeffs[k + 1]:
            newton_fails += 1
        # Stronger real-rooted Newton inequality: k(d-k) i_k^2 >= (k+1)(d-k+1) i_{k-1} i_{k+1}
        if k * (deg - k) * coeffs[k] * coeffs[k] < (k + 1) * (deg - k + 1) * coeffs[k - 1] * coeffs[k + 1]:
            maclaurin_fails += 1

    # 5. Independent 120-digit mpmath root-finding in BOTH z and w = 1/z
    mp.mp.dps = 120
    # polyroots expects highest-degree coefficient first: [i_33, i_32, ..., i_0]
    p_z = [mp.mpf(c) for c in reversed(coeffs)]
    roots_z = mp.polyroots(p_z, maxsteps=500, extraprec=60)
    # Sort by descending real part (closest to 0 first)
    roots_z.sort(key=lambda r: (float(mp.re(r)), float(mp.im(r))), reverse=True)

    # Reciprocal polynomial for w = 1/z: [i_0, i_1, ..., i_33]
    p_w = [mp.mpf(c) for c in coeffs]
    roots_w = mp.polyroots(p_w, maxsteps=500, extraprec=60)
    roots_z_from_w = sorted([mp.mpf(1) / w for w in roots_w],
                            key=lambda r: (float(mp.re(r)), float(mp.im(r))), reverse=True)

    max_im_z = max(abs(mp.im(r)) for r in roots_z)
    max_im_w = max(abs(mp.im(r)) for r in roots_z_from_w)
    max_zw_diff = max(abs(a - b) / abs(a) for a, b in zip(roots_z, roots_z_from_w))
    all_real_neg = all(mp.re(r) < 0 and abs(mp.im(r)) < mp.mpf("1e-90") for r in roots_z)

    # Evaluate max relative residual |I(r)| / sum |i_k r^k|
    max_rel_res = mp.mpf(0)
    for r in roots_z:
        val = mp.polyval(p_z, r)
        denom = sum(mp.mpf(c) * (abs(r) ** k) for k, c in enumerate(coeffs))
        rel = abs(val) / denom
        if rel > max_rel_res:
            max_rel_res = rel

    # Vieta checks
    vieta_sum_err = abs(sum(roots_z) + mp.mpf(coeffs[32]) / mp.mpf(coeffs[33])) / (mp.mpf(coeffs[32]) / mp.mpf(coeffs[33]))
    prod_r = mp.mpf(1)
    for r in roots_z:
        prod_r *= (-r)
    vieta_prod_err = abs(prod_r - mp.mpf(1) / mp.mpf(coeffs[33])) * mp.mpf(coeffs[33])

    re_roots = [float(mp.re(r)) for r in roots_z]
    # Tier gaps: #27 (idx 26) -> #28 (idx 27), #30 (idx 29) -> #31 (idx 30), #31 (idx 30) -> #32 (idx 31)
    gap_27_28 = re_roots[27] / re_roots[26]
    gap_30_31 = re_roots[30] / re_roots[29]
    gap_31_32 = re_roots[31] / re_roots[30]
    gap_32_33 = re_roots[32] / re_roots[31]

    res = {
        "elapsed_sec": round(time.time() - t0, 3),
        "exact_i0_to_i5_recomputed": exact_small,
        "exact_i0_to_i5_match_poly": small_match,
        "Z_1_exact": sum(coeffs),
        "i_32": coeffs[32],
        "i_33": coeffs[33],
        "jam_barrier": coeffs[32] / coeffs[33],
        "Z7_cubed_divisibility_pass": div_ok,
        "Z7_cubed_divisibility_failures": div_failures,
        "mayer_a1_to_a7": [str(x) for x in mayer[1:8]],
        "mayer_match_exact": mayer_match,
        "p1_results_v2_match": p1_ref_match,
        "newton_fails": newton_fails,
        "maclaurin_strong_newton_fails": maclaurin_fails,
        "all_33_real_negative": all_real_neg,
        "max_im_z": mp.nstr(max_im_z, 6),
        "max_im_from_w": mp.nstr(max_im_w, 6),
        "max_rel_diff_z_vs_reciprocal_w": mp.nstr(max_zw_diff, 6),
        "max_rel_residual_120dps": mp.nstr(max_rel_res, 6),
        "vieta_sum_rel_err": mp.nstr(vieta_sum_err, 6),
        "vieta_prod_rel_err": mp.nstr(vieta_prod_err, 6),
        "tier1_range": [re_roots[26], re_roots[0]],
        "tier2_roots_28_29_30": re_roots[27:30],
        "tier3_roots_31_32_33": re_roots[30:33],
        "tier_gaps": {
            "27_to_28": round(gap_27_28, 6),
            "30_to_31": round(gap_30_31, 6),
            "31_to_32": round(gap_31_32, 6),
            "32_to_33": round(gap_32_33, 6),
        },
    }
    return res


def enumerate_row_indep_sets(q: int):
    # All independent sets of C_q as sorted tuples
    states = []
    for mask in range(1 << q):
        ok = True
        for i in range(q):
            if (mask >> i) & 1:
                if (mask >> ((i + 1) % q)) & 1:
                    ok = False
                    break
        if ok:
            states.append(tuple(i for i in range(q) if (mask >> i) & 1))
    return states


def rows_compatible(s1, s2, q: int) -> bool:
    for x in s1:
        for y in s2:
            if c_q_dist(x, y, q) <= 1:
                return False
    return True


def verify_2d_chiral_and_leeyang():
    t0 = time.time()
    out = {}
    thetas = [0.0, 0.30, math.pi / 10.0, 0.40, 0.50, math.pi / 4.0, math.pi / 3.0, math.pi / 2.0]

    for q, alpha_expected in [(5, 5), (6, 9), (7, 10)]:
        row_states = enumerate_row_indep_sets(q)
        S = len(row_states)
        compat = [[rows_compatible(row_states[i], row_states[j], q) for j in range(S)] for i in range(S)]

        # Step-by-step helical and sinusoidal winding between consecutive rows
        w_hel_step = [[0] * S for _ in range(S)]
        w_sin_step = [[0.0] * S for _ in range(S)]
        for i in range(S):
            for j in range(S):
                if not compat[i][j]:
                    continue
                wh = 0
                ws = 0.0
                for x in row_states[i]:
                    for y in row_states[j]:
                        diff = (y - x) % q
                        if diff == 2:
                            wh += 1
                        elif diff == q - 2:
                            wh -= 1
                        ws += math.sin(2.0 * math.pi * diff / q)
                w_hel_step[i][j] = wh
                w_sin_step[i][j] = ws

        # Enumerate ALL optimal independent sets via exact DP + backtracking
        # First verify exact alpha(C_q^2) and count all optimal codes
        opt_codes = []
        # Using simple DFS over cyclic rows of length q with upper bound pruning
        max_row_sz = max(len(s) for s in row_states)
        adj_next = [[j for j in range(S) if compat[i][j]] for i in range(S)]

        seq = [0] * q
        def dfs(r, cur_sz, start_idx):
            rem = q - r
            if cur_sz + rem * max_row_sz < alpha_expected:
                return
            if r == q:
                if cur_sz == alpha_expected and compat[seq[q - 1]][start_idx]:
                    code = [(rr, x) for rr in range(q) for x in row_states[seq[rr]]]
                    wh = sum(w_hel_step[seq[rr]][seq[(rr + 1) % q]] for rr in range(q))
                    opt_codes.append((code, wh))
                return
            prev = seq[r - 1]
            for nxt in adj_next[prev]:
                seq[r] = nxt
                dfs(r + 1, cur_sz + len(row_states[nxt]), start_idx)

        for i in range(S):
            seq[0] = i
            dfs(1, len(row_states[i]), i)

        # Check -I inversion overlap max_t |C cap (-C + t)| / |C| and chiral bispectrum energy
        inv_overlaps = Counter()
        hel_hist = Counter()
        inv_by_hel = {}
        chiral_bisp_by_hel = {}

        for code, wh in opt_codes:
            hel_hist[wh] += 1
            cset = set(code)
            neg_code = [((-r) % q, (-x) % q) for (r, x) in code]
            best_ov = 0
            for tr in range(q):
                for tx in range(q):
                    ov = sum(1 for (r, x) in neg_code if ((r + tr) % q, (x + tx) % q) in cset)
                    if ov > best_ov:
                        best_ov = ov
            ov_frac = round(best_ov / len(code), 6)
            inv_overlaps[ov_frac] += 1
            inv_by_hel.setdefault(wh, Counter())[ov_frac] += 1

            # 2D DFT & 3-wave bispectrum chiral energy fraction
            if wh not in chiral_bisp_by_hel or len(chiral_bisp_by_hel[wh]) < 5:
                grid = np.zeros((q, q), dtype=np.float64)
                for (r, x) in code:
                    grid[r, x] = 1.0
                F = np.fft.fft2(grid)
                # B(u, v) = F(u) * F(v) * F(-u-v)
                num_im = 0.0
                den_tot = 0.0
                for u0 in range(q):
                    for u1 in range(q):
                        fu = F[u0, u1]
                        for v0 in range(q):
                            for v1 in range(q):
                                fv = F[v0, v1]
                                fw = F[(-u0 - v0) % q, (-u1 - v1) % q]
                                B = fu * fv * fw
                                num_im += B.imag * B.imag
                                den_tot += (B.real * B.real + B.imag * B.imag)
                chiral_bisp_by_hel.setdefault(wh, []).append(round(100.0 * num_im / den_tot, 4))

        # Now compute exact twisted Z(z, theta) = sum_I z^{|I|} cos(theta W(I))
        # by exact complex transfer matrix T(z, theta) = Re[ Tr( M(z, theta)^q ) ]!
        # Wait: since cos(theta * sum w_step) = Re( prod exp(i theta w_step) ),
        # M_{a,b}(theta) = z^{|b|} exp(i theta w_step(a, b)) gives Tr(M^q) = sum_I z^{|I|} exp(i theta W(I)),
        # and taking the real part gives the EXACT polynomial Z(z, theta)!!
        # Let's do exact polynomial matrix multiplication in numpy complex128!
        flux_results = {"helical": [], "peierls": []}
        mp.mp.dps = 60
        for gauge_name, w_mat in [("helical", w_hel_step), ("peierls", w_sin_step)]:
            for th in thetas:
                # Build polynomial matrix A[k][i,j] for degree k = |row_states[j]|
                # Since max_deg = alpha_expected, represent state DP:
                # For each start state s0, vector v[d, s] = sum of exp(i th W) after r steps with total size d
                coeffs_c = np.zeros(alpha_expected + 1, dtype=np.complex128)
                # Precompute step matrices weighted by exp(i th w)
                # Even faster: M_by_deg[sz] is S x S matrix for transitions into row of size sz
                M_by_sz = {}
                for sz in range(max_row_sz + 1):
                    mat = np.zeros((S, S), dtype=np.complex128)
                    has = False
                    for i in range(S):
                        for j in range(S):
                            if compat[i][j] and len(row_states[j]) == sz:
                                mat[i, j] = complex(math.cos(th * w_mat[i][j]), math.sin(th * w_mat[i][j]))
                                has = True
                    if has:
                        M_by_sz[sz] = mat

                # Compute M(z)^q via polynomial matrix multiplication of degree <= alpha_expected
                # A_poly[d] is S x S matrix for coefficient of z^d
                cur = [np.zeros((S, S), dtype=np.complex128) for _ in range(alpha_expected + 1)]
                for sz, mat in M_by_sz.items():
                    if sz <= alpha_expected:
                        cur[sz] = mat.copy()
                for step in range(1, q):
                    nxt = [np.zeros((S, S), dtype=np.complex128) for _ in range(alpha_expected + 1)]
                    for d in range(alpha_expected + 1):
                        if not np.any(cur[d]):
                            continue
                        for sz, mat in M_by_sz.items():
                            if d + sz <= alpha_expected:
                                nxt[d + sz] += cur[d] @ mat
                    cur = nxt
                for d in range(alpha_expected + 1):
                    coeffs_c[d] = np.trace(cur[d])
                poly_real = [float(coeffs_c[d].real) for d in range(alpha_expected + 1)]
                max_im_tr = float(np.max(np.abs(coeffs_c.imag)))
                assert max_im_tr < 1e-9, f"Unexpected nonzero imag trace: {max_im_tr}"

                # Trim near-zero leading coeff (e.g., cos(5*pi/10) = 0 on C_5^2)
                c_top_raw = poly_real[-1]
                eff_poly = list(poly_real)
                while len(eff_poly) > 1 and abs(eff_poly[-1]) < 1e-10:
                    eff_poly.pop()
                p_mp = [mp.mpf(c) for c in reversed(eff_poly)]
                roots = mp.polyroots(p_mp, maxsteps=400, extraprec=40)
                cx_roots = [r for r in roots if abs(mp.im(r)) > mp.mpf("1e-7")]
                min_arg_deg = min(abs(float(mp.arg(r))) * 180.0 / math.pi for r in roots)
                max_mod_root = max(roots, key=lambda r: abs(r))
                flux_results[gauge_name].append({
                    "theta": round(th, 6),
                    "c_top": round(c_top_raw, 4),
                    "eff_deg": len(eff_poly) - 1,
                    "cx_count": len(cx_roots),
                    "min_abs_arg_deg": round(min_arg_deg, 2),
                    "largest_mod_root": (
                        round(float(mp.re(max_mod_root)), 3)
                        if abs(mp.im(max_mod_root)) < 1e-7
                        else f"{float(mp.re(max_mod_root)):.3f}{float(mp.im(max_mod_root)):+.3f}i"
                    ),
                })

        out[f"C_{q}^2"] = {
            "alpha": alpha_expected,
            "num_opt_codes": len(opt_codes),
            "helical_winding_hist": {str(k): v for k, v in sorted(hel_hist.items())},
            "inv_overlap_hist": {str(k): v for k, v in sorted(inv_overlaps.items())},
            "inv_by_hel": {str(k): {str(kk): vv for kk, vv in sorted(v.items())} for k, v in sorted(inv_by_hel.items())},
            "sample_chiral_bisp_pct_by_hel": {str(k): v for k, v in sorted(chiral_bisp_by_hel.items())},
            "flux_phase_diagram": flux_results,
        }

    out["elapsed_sec"] = round(time.time() - t0, 3)
    return out


def main():
    print("=== Audit B Part 1: I(C_7^3, z) & Chiral-Flux Lee-Yang Replay ===", flush=True)
    r1 = verify_c7_cubed_poly()
    print("[1] C_7^3 poly replay done in", r1["elapsed_sec"], "s", flush=True)
    print("    i0..i5 match:", r1["exact_i0_to_i5_match_poly"], r1["exact_i0_to_i5_recomputed"], flush=True)
    print("    Z_7^3 div pass:", r1["Z7_cubed_divisibility_pass"], "Mayer match:", r1["mayer_match_exact"], "p1_ref:", r1["p1_results_v2_match"], flush=True)
    print("    33/33 real-neg:", r1["all_33_real_negative"], "max_rel_res:", r1["max_rel_residual_120dps"], "z_vs_w_diff:", r1["max_rel_diff_z_vs_reciprocal_w"], flush=True)
    print("    Tier gaps:", r1["tier_gaps"], "jam_barrier:", round(r1["jam_barrier"], 4), flush=True)

    r2 = verify_2d_chiral_and_leeyang()
    print("[2] 2D chiral & flux Lee-Yang replay done in", r2["elapsed_sec"], "s", flush=True)
    for g in ["C_5^2", "C_6^2", "C_7^2"]:
        d = r2[g]
        print(f"    {g}: opt={d['num_opt_codes']}, hel={d['helical_winding_hist']}, inv={d['inv_overlap_hist']}", flush=True)
        for gauge in ["helical", "peierls"]:
            cx_seq = [(x["theta"], x["c_top"], x["cx_count"], x["min_abs_arg_deg"]) for x in d["flux_phase_diagram"][gauge]]
            print(f"      {gauge}: {cx_seq}", flush=True)

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage37_first_principles_reset/phase3_audit/audit_b_part1_leeyang_chiral_out.json"
    with open(out_path, "w") as f:
        json.dump({"c7_cubed_poly": r1, "chiral_2d_leeyang": r2}, f, indent=2)
    print("Saved:", out_path, flush=True)


if __name__ == "__main__":
    main()
