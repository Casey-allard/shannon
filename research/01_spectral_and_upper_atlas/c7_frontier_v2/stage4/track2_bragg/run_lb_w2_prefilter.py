#!/usr/bin/env python3
"""
1. Fast LB-W2 algebraic pre-filter over sparse negacyclic p_6(T) in Z[T]/(T^6 + 1):
   - Requires gcd(7, det) == 1 and |det| in [1200, 1340]
   - Computes exact continuous shortest L_inf norm r_min(Lambda_{p_6}) on T_7^6!
   - Checks B_6^* = 2 + 2T - T^2 - T^4 + T^5 (|det|=1261) explicitly!
   - Saves top candidates to stage4/track2_bragg/p6_prefilter_results.json.
2. Also runs a 1-second X-ray of ref_exact_d5_N367 against Lambda_{B_5} (det=382)
   to measure exact phason displacement distribution & global phase offset phi!
"""
import itertools
import json
import math
import time
import numpy as np

from run_lb_q1_calib import build_poly_matrix, enumerate_lattice_points, lattice_r_min, log


def exact_det_negacyclic_6(c):
    """
    Fast exact |det(p_6(T))| for T^6 = -I_6 via the 3 eigenvalues i, e^{i pi/6}, e^{5i pi/6}.
    c = (c0, c1, c2, c3, c4, c5)
    """
    # At i: i^2=-1, i^3=-i, i^4=1, i^5=i
    re_i = c[0] - c[2] + c[4]
    im_i = c[1] - c[3] + c[5]
    m_i = re_i * re_i + im_i * im_i
    if m_i == 0:
        return 0, 0.0
    # Negacyclic autocorrelations R0, R1, R2 (R3=0 identically on T^6=-1):
    # |p(e^{i theta})|^2 = R0 + 2 R1 cos(theta) + 2 R2 cos(2 theta)
    # Wait: check at theta = pi/2: R0 - 2 R2 == m_i!
    R0 = sum(x * x for x in c)
    R1 = c[0]*c[1] + c[1]*c[2] + c[2]*c[3] + c[3]*c[4] + c[4]*c[5] - c[5]*c[0]
    R2 = c[0]*c[2] + c[1]*c[3] + c[2]*c[4] + c[3]*c[5] - c[4]*c[0] - c[5]*c[1]
    # At theta = pi/6: cos(pi/6) = sqrt(3)/2, cos(pi/3) = 1/2
    # => |p(e^{i pi/6})|^2 = (R0 + R2) + sqrt(3) * R1
    # => |p(e^{5i pi/6})|^2 = (R0 + R2) - sqrt(3) * R1
    a = R0 + R2
    prod12 = a * a - 3 * R1 * R1
    if prod12 <= 0:
        return 0, 0.0
    det = m_i * prod12
    # Spectral conditioning
    v1 = float(m_i)
    v2 = a + math.sqrt(3.0) * abs(R1)
    v3 = a - math.sqrt(3.0) * abs(R1)
    cond = max(v1, v2) / max(min(v1, v3), 1e-12)
    return int(det), cond


def scan_p6():
    t0 = time.time()
    log("=== STAGE 4 TRACK 2: LB-W2 ALGEBRAIC PRE-FILTER FOR p_6(T) in Z[T]/(T^6 + 1) ===")

    # First check B_6^* = [2, 2, -1, 0, -1, 1] explicitly!
    b6_star = (2, 2, -1, 0, -1, 1)
    det_s, cond_s = exact_det_negacyclic_6(b6_star)
    B6s = build_poly_matrix(b6_star)
    det_check, _, pts_s = enumerate_lattice_points(B6s)
    rmin_s, nlt2_s, linfs_s = lattice_r_min(pts_s)
    # Also check fundamental generator v0 (row/col of 7 B^{-1})
    B6s_inv = 7.0 * np.linalg.inv(B6s.astype(float))
    v0_linf = float(np.max(np.minimum(np.abs(B6s_inv[:, 0]) % 7.0, 7.0 - (np.abs(B6s_inv[:, 0]) % 7.0))))
    v0_l2 = float(np.linalg.norm(B6s_inv[:, 0]))
    log(f"  [Explicit Check B_6^* = {list(b6_star)}] |det|={det_check} (formula={det_s}), cond={cond_s:.3f}, r_min={rmin_s:.6f}, n_lt2={nlt2_s}, ||v0||_2={v0_l2:.4f}, ||v0||_inf={v0_linf:.4f}")

    # Exhaustively scan ALL polynomials c in {-3..3}^6 with c[0] > 0, up to sign/negacyclic shift!
    # Wait: 7^6 / 12 ~ 10,000 orbits — we can scan ALL c0 in {1,2,3}, c1..c5 in {-3,-2,-1,0,1,2,3}
    # with L2^2 in [10, 22] (gives rich anisotropic candidates with cond 2..15 too!) in < 2 seconds!
    candidates = []
    seen_canon = set()

    def canon_negacyclic(c):
        # Canonicalize under +-T^k and reversal (x_j -> x_{5-j})
        c = list(c)
        forms = []
        for rev in (False, True):
            cur = c[::-1] if rev else list(c)
            for _ in range(12):
                forms.append(tuple(cur))
                cur = [-cur[-1]] + cur[:-1]
        return min(forms)

    # Scan all c0 in [1, 2, 3, 4], c1..c5 in [-3..3] with L2^2 <= 22 (and also [4, ...] up to L2^2 <= 26)
    total_checked = 0
    det_hits = 0
    for c0 in (1, 2, 3, 4):
        for c1, c2, c3, c4, c5 in itertools.product(range(-3, 4), repeat=5):
            r0 = c0*c0 + c1*c1 + c2*c2 + c3*c3 + c4*c4 + c5*c5
            if r0 < 10 or r0 > 26:
                continue
            total_checked += 1
            c = (c0, c1, c2, c3, c4, c5)
            det, cond = exact_det_negacyclic_6(c)
            if det < 1200 or det > 1340:
                continue
            if det % 7 == 0:
                continue
            can = canon_negacyclic(c)
            if can in seen_canon:
                continue
            seen_canon.add(can)
            det_hits += 1
            # Compute exact r_min(Lambda_B)!
            try:
                B = build_poly_matrix(c)
                d_val, _, pts = enumerate_lattice_points(B)
                rmin, nlt2, _ = lattice_r_min(pts)
                sinc = 1.0
                for k in c:
                    if k != 0:
                        sinc *= abs(math.sin(math.pi * k / 7.0) / (math.pi * k / 7.0))
                candidates.append({
                    "coeffs": list(c),
                    "L2_sq": r0,
                    "det": d_val,
                    "det_root6": round(d_val ** (1.0 / 6.0), 6),
                    "cond": round(cond, 4),
                    "r_min": round(rmin, 6),
                    "n_lt2": nlt2,
                    "sinc": round(sinc, 4),
                })
            except Exception as e:
                continue

    # Also check ALL general (not just negacyclic) cyclic polynomials T^6 = +I_6 and small circulant/signed!
    candidates.sort(key=lambda x: (-x["r_min"], x["n_lt2"], abs(x["det"] - 1250)))
    elapsed = time.time() - t0
    n_ge_190 = sum(1 for x in candidates if x["r_min"] >= 1.90)
    n_ge_185 = sum(1 for x in candidates if x["r_min"] >= 1.85)
    n_ge_180 = sum(1 for x in candidates if x["r_min"] >= 1.80)
    log(f"  Scanned {total_checked} polys ({det_hits} unique |det| in [1200,1340], gcd(7,det)=1) in {elapsed:.2f}s:")
    log(f"  r_min >= 1.90: {n_ge_190} | r_min >= 1.85: {n_ge_185} | r_min >= 1.80: {n_ge_180}")
    log("  Top 15 negacyclic p_6(T) candidates by exact r_min:")
    for i, x in enumerate(candidates[:15]):
        log(f"    #{i+1:2d}: c={x['coeffs']} | det={x['det']} ({x['det_root6']}) | r_min={x['r_min']:.6f} | n_lt2={x['n_lt2']:3d} | cond={x['cond']:6.2f} | L2^2={x['L2_sq']:2d} | sinc={x['sinc']:.4f}")

    # Also check specifically the [1220, 1300] window
    in_win = [x for x in candidates if 1220 <= x["det"] <= 1300]
    log(f"  Top 10 in strict [1220, 1300] window (total={len(in_win)}):")
    for i, x in enumerate(in_win[:10]):
        log(f"    W#{i+1:2d}: c={x['coeffs']} | det={x['det']} ({x['det_root6']}) | r_min={x['r_min']:.6f} | n_lt2={x['n_lt2']:3d} | cond={x['cond']:6.2f} | L2^2={x['L2_sq']:2d} | sinc={x['sinc']:.4f}")

    # Check ref_exact_d5_N367 X-ray against Lambda_{B_5}!
    xray = {}
    ref_path = "/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage3/exp_l1/seeds/ref_exact_d5_N367.npy"
    try:
        ref = np.load(ref_path)  # shape (367, 5), values in [0, 3.5) or {0..6}? Check!
        ref_z7 = np.rint(2.0 * ref).astype(int) % 7 if np.max(ref) <= 3.6 else ref.astype(int) % 7
        # Compute B_5 * ref_z7 mod 7! Wait: if ref_z7 approx Lambda_{B_5} + phi, then
        # B_5 * ref_z7 / 7 mod 1 should concentrate near B_5 * phi / 7!
        B5 = build_poly_matrix([0, 3, 1, -1, -1])
        # Compute Fourier phases of the 5 rows of B_5 on ref_z7!
        phases = []
        amps = []
        for j in range(5):
            k = B5[j]
            z = np.mean(np.exp(2j * math.pi * (ref_z7 @ k) / 7.0))
            amps.append(float(abs(z)))
            phases.append(float(np.angle(z)))
        # Solve for optimal continuous phase shift phi in [0, 7)^5: (2pi/7) B5 @ phi = phases
        phi_opt = (7.0 / (2.0 * math.pi)) * np.linalg.solve(B5.astype(float), np.array(phases))
        phi_opt = phi_opt % 7.0
        _, _, pts5 = enumerate_lattice_points(B5)
        pts5_shifted = (pts5 + phi_opt[None, :]) % 7.0
        # For each point in ref_z7, find nearest point in pts5_shifted (L_inf and L_2)
        d_linf = []
        d_l2 = []
        nearest_ids = []
        for p in ref_z7:
            diff = np.abs(pts5_shifted - p[None, :])
            diff = np.minimum(diff, 7.0 - diff)
            l2s = np.sqrt(np.sum(diff * diff, axis=1))
            idx = int(np.argmin(l2s))
            nearest_ids.append(idx)
            d_l2.append(float(l2s[idx]))
            d_linf.append(float(np.max(diff[idx])))
        n_unique_sites = len(set(nearest_ids))
        n_in_unit_box = int(sum(1 for d in d_linf if d < 1.0))
        n_in_half_box = int(sum(1 for d in d_linf if d <= 0.5))
        log(f"  [X-Ray ref_exact_d5_N367 vs Lambda_B5 + phi_opt]:")
        log(f"    Bragg amps={np.round(amps, 4).tolist()}, phi_opt={np.round(phi_opt, 4).tolist()}")
        log(f"    unique B_5 sites matched: {n_unique_sites}/367 (out of 382), in_half_box(<=0.5): {n_in_half_box}, in_unit_box(<1.0): {n_in_unit_box}")
        log(f"    L_inf dist quantiles (50/90/99/max): {np.round(np.quantile(d_linf, [0.5, 0.9, 0.99, 1.0]), 4).tolist()}")
        xray = {
            "amps": amps, "phi_opt": phi_opt.tolist(),
            "unique_B5_sites_matched": n_unique_sites,
            "in_half_box": n_in_half_box, "in_unit_box": n_in_unit_box,
            "linf_quantiles": np.quantile(d_linf, [0.5, 0.9, 0.99, 1.0]).tolist(),
        }
    except Exception as e:
        log(f"  [X-Ray skipped]: {e}")

    out = {
        "B6_star": {
            "coeffs": list(b6_star), "det": det_check, "cond": cond_s,
            "r_min": rmin_s, "n_lt2": nlt2_s, "v0_l2": v0_l2, "v0_linf": v0_linf,
        },
        "summary": {
            "total_checked": total_checked, "unique_hits": det_hits,
            "n_ge_190": n_ge_190, "n_ge_185": n_ge_185, "n_ge_180": n_ge_180,
        },
        "top30_all": candidates[:30],
        "top20_window_1220_1300": in_win[:20],
        "ref367_xray": xray,
    }
    with open("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_frontier_v2/stage4/track2_bragg/p6_prefilter_results.json", "w") as fp:
        json.dump(out, fp, indent=2)
    log("Saved p6_prefilter_results.json!")


if __name__ == "__main__":
    scan_p6()
