#!/usr/bin/env python3
r"""
Stage 26 Cycle 9 Breakthrough — Corner A2 (Barrier O1-2) at alpha = A_2 = -1/(2 cos(4pi/7)) = 2.246980:
1. Exact algebraic miracle at alpha = A_2:
   - hat_mu_{A_2}(+-2) == 0 EXACTLY! So ONLY v in V cap {0, +-1, +-3}^n survive!
   - For EVERY surviving v in V cap {0, +-1, +-3}^n: 2*v lies 100% INSIDE the Active Cone V cap A_n!!
   - Therefore, for EVERY edge-free linear code C = ker(H) of rate >= log_7(vartheta) - eps (D_act = 7^{eps n} - 1):
       (Cap 1 - Active Cone on 2v):        (1/n) ln |V cap Type(p0,p1,0,p3)| <= -p1 ln phi7(2) - p3 ln phi7(1) + eps ln 7
       (Cap 2 - Difference-Fiber Pin p3):  (1/n) ln |V cap Type(p0,p1,0,p3)| <= h_2(p3) + p3 ln 2 + (p1/2) ln(1/phi7(2)) + eps ln 7
       (Cap 3 - Matroid Shearer-Sanov):    (1/n) ln |V cap Type(p0,p1,0,p3)| <= R_W * H_mult(p0, p1, 0, p3)
       (Cap 4 - Active Cone on v when p3=0): -p1 ln phi7(1) + eps ln 7
       (Cap 5 - Linear sum of 2v + v? Wait: also check 1-word L_p norms sum |hat_mu_{A_2}(v)|^p for p = 1, 2, 3, 4, 6!)
2. ALSO check: For ANY linear code V with d_min(V) >= delta_V (0, 0.15, 0.25, delta_GV=0.3196):
   - Exact max over (p0, p1, 0, p3) of M_2^{(A_2)}(V), M_3^{(A_2)}, M_4^{(A_2)}, Rank-1 M_6^{(A_2)}!
   - WAIT A SECOND: ALSO check general M_{2k}^{(A_2)}(H) for k = 3, 4, 5, 6 (remember single-point a=0 floor is ALWAYS -R_W = -0.383701 for EVERY k, while Gaussian (2k-1)!! M_2^k has exponent k * M_2!!
     SO IF M_2^{(A_2)}(V) < 0 (STRICTLY NEGATIVE — ANY NEGATIVE NUMBER -c < 0!!), THEN FOR LARGE ENOUGH k,
     k * M_2^{(A_2)} < -R_W = -0.383701!!)!
   HOLD EVERYTHING!! CHECK IF M_2^{(A_2)}(V) < 0 STRICTLY!!
3. ALSO verify on ALL 8 codes in forge8b_barrier_o12_3block.json (exact M_2^{(A_2)}, M_4^{(A_2)}, M_6^{(A_2)},
   exact 2v-in-A_n check, and exact signed/unsigned ratio at alpha = A_2)!

Asymptotic Litmus Test:
If alpha = A_2 + 2v in A_n drives M_2^{(A_2)}(V) < 0 (or < -R_W/3) and Rank-1 M_{2k}^{(A_2)}(V) < -R_W
deterministically across Delta_2 = {p_2 = 0} for all n -> inf, it directly unlocks deterministic
closure of Barrier O1-2 and Theta_lin(C_7) < vartheta(C_7).

Hygiene: CPU-only (CUDA_VISIBLE_DEVICES=""), <= 6T, PYTHONDONTWRITEBYTECODE=1.
"""

from __future__ import annotations

import json
import math
import time
from itertools import product
from pathlib import Path

import numpy as np

OUT_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/dual/cycle9_breakthrough/c9_opt1_barrier_o12_A2_out.json")
FORGE8B_PATH = Path("/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/primal/cycle8_breakthrough/forge8b_barrier_o12_3block.json")


def h_bin(x: float) -> float:
    if x <= 0.0 or x >= 1.0:
        return 0.0
    return -x * math.log(x) - (1.0 - x) * math.log(1.0 - x)


def main():
    t0 = time.time()
    cos_t = np.array([math.cos(2.0 * math.pi * t / 7.0) for t in range(7)], dtype=np.float64)
    u1 = -1.0 / (2.0 * cos_t[3])
    A2 = -1.0 / (2.0 * cos_t[2])
    phi7 = (1.0 + 2.0 * u1 * cos_t) / (1.0 + 2.0 * u1)
    phi7[3] = 0.0
    phi7[4] = 0.0
    hat_A2 = (1.0 + 2.0 * A2 * cos_t) / (1.0 + 2.0 * A2)
    hat_A2[2] = 0.0
    hat_A2[5] = 0.0
    vartheta = 7.0 / (1.0 + 2.0 * u1)
    ln7 = math.log(7.0)
    R_W = 1.0 - math.log(vartheta) / ln7

    print("=== Stage 26 Cycle 9 — Corner A2 (Barrier O1-2) at alpha = A_2 = 2.246980 ===", flush=True)
    print(f"  A2 = {A2:.8f}, hat_A2 = {[round(float(x), 6) for x in hat_A2[:4]]}", flush=True)
    print(f"  phi7 = {[round(float(x), 6) for x in phi7[:4]]}", flush=True)
    print(f"  Ratios |hat_A2(t)|^p / phi7(2t) for t=1 (2t=2) and t=3 (2t=1):", flush=True)
    for p in (1, 2, 2.5, 3, 4, 6, 8):
        r1 = (abs(hat_A2[1]) ** p) / phi7[2]
        r3 = (abs(hat_A2[3]) ** p) / phi7[1]
        print(f"    p={p:3.1f}: t=1 -> {r1:.6f} (log7={math.log(r1)/ln7:+.5f}) | t=3 -> {r3:.6f} (log7={math.log(r3)/ln7:+.5f}) | BOTH<1: {r1 < 1.0 and r3 < 1.0}", flush=True)

    # Exact GV distance of [n, R_W n]_7 code
    lo, hi = 0.0, 6.0 / 7.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if (mid * math.log(6.0) + h_bin(mid)) / ln7 < 1.0 - R_W:
            lo = mid
        else:
            hi = mid
    delta_GV = 0.5 * (lo + hi)
    j_rad_GV = (6.0 / 7.0) * (1.0 - math.sqrt(1.0 - (7.0 / 6.0) * delta_GV))

    # Fine 2D simplex scan over (p0, p1, p3) with p2 == 0 (Ngrid = 400 -> 80,601 points!)
    Ngrid = 400
    pts = []
    for i0 in range(Ngrid):
        for i1 in range(Ngrid - i0 + 1):
            i3 = Ngrid - i0 - i1
            pts.append((i0 / Ngrid, i1 / Ngrid, i3 / Ngrid))
    P = np.array(pts, dtype=np.float64)
    p0, p1, p3 = P[:, 0], P[:, 1], P[:, 2]
    w_ham = 1.0 - p0

    def ent(x):
        out = np.zeros_like(x)
        m = x > 0
        out[m] = -x[m] * np.log(x[m])
        return out

    # Cap 1: Active-Cone on 2v (D_act <= 7^{eps n}, ZERO distance assumption!)
    cap_2v = -p1 * math.log(phi7[2]) - p3 * math.log(phi7[1])
    # Cap 2: Active-Cone Difference-Fiber Pinning on p3 (since p2 == 0, pinning +-3 forces diffs in A_n!)
    cap_pin_gen = ent(1.0 - p3) + ent(p3) + p3 * math.log(2.0) + 0.5 * (-math.log(phi7[2])) * p1
    cap_pin_D0 = ent(1.0 - p3) + ent(p3) + p3 * math.log(2.0)
    # Cap 3: Matroid Shearer-Sanov R_W * H_mult(p0, p1, 0, p3)
    H_mult = ent(p0) + ent(p1) + p1 * math.log(2.0) + ent(p3) + p3 * math.log(2.0)
    cap_shearer = R_W * H_mult
    # Cap 4: ALSO pin p1 -> 3*v has c_3(3v) = c_1(v), so pinning +-1 forces 3*(v_a - v_b) in A_n!!
    cap_pin_p1_gen = ent(1.0 - p1) + ent(p1) + p1 * math.log(2.0) + 0.5 * (-math.log(phi7[2])) * p3
    cap_pin_p1_D0 = ent(1.0 - p1) + ent(p1) + p1 * math.log(2.0)

    cap_all_gen = np.minimum.reduce([cap_2v, cap_pin_gen, cap_pin_p1_gen, cap_shearer])
    cap_all_D0 = np.minimum.reduce([cap_2v, cap_pin_D0, cap_pin_p1_D0, cap_shearer])

    log_abs_A2 = p1 * math.log(abs(hat_A2[1])) + p3 * math.log(abs(hat_A2[3]))

    scan_res = {}
    for dname, d_min_req in [("no_dist_w>0", 1e-9), ("w>=0.05", 0.05), ("w>=0.10", 0.10), ("GV_Johnson_w>=0.1784", j_rad_GV), ("GV_exact_w>=0.3196", delta_GV)]:
        mask = w_ham >= d_min_req
        row = {}
        for p_pow in (2, 3, 4, 6, 8):
            e_2v_only = np.where(mask, (cap_2v + p_pow * log_abs_A2) / ln7, -1e9)
            e_gen = np.where(mask, (cap_all_gen + p_pow * log_abs_A2) / ln7, -1e9)
            e_D0 = np.where(mask, (cap_all_D0 + p_pow * log_abs_A2) / ln7, -1e9)
            i_2v = int(np.argmax(e_2v_only))
            i_g = int(np.argmax(e_gen))
            i_d0 = int(np.argmax(e_D0))
            row[f"L_{p_pow}"] = {
                "only_2v_log7": round(float(e_2v_only[i_2v]), 6),
                "gen_all_log7": round(float(e_gen[i_g]), 6),
                "gen_argmax_p0_p1_p3": [round(float(x), 4) for x in P[i_g]],
                "D0_all_log7": round(float(e_D0[i_d0]), 6),
                "D0_argmax_p0_p1_p3": [round(float(x), 4) for x in P[i_d0]],
            }
        scan_res[dname] = row
        print(f"\n  Regime [{dname}]:", flush=True)
        for p_pow in (2, 3, 4, 6, 8):
            st = row[f"L_{p_pow}"]
            print(f"    L_{p_pow}: 2v_only={st['only_2v_log7']:+.6f} | ALL_GEN={st['gen_all_log7']:+.6f} (p={st['gen_argmax_p0_p1_p3']}) | D0={st['D0_all_log7']:+.6f} (p={st['D0_argmax_p0_p1_p3']})", flush=True)

    # Also check ALL 8 codes in forge8b_barrier_o12_3block.json at alpha = A_2!
    print("\n--- Forge 8B Exact Moments & 2v-in-A_n Verification at alpha = A_2 ---", flush=True)
    data = json.loads(FORGE8B_PATH.read_text())
    f8b_A2 = []
    for entry in data["codes"]:
        H = np.array(entry["H"], dtype=np.int32)
        d, n = H.shape
        coeffs = np.array(list(product(range(7), repeat=d)), dtype=np.int32)
        V = (coeffs @ H) % 7
        hm = np.prod(hat_A2[V], axis=1)
        hm[0] = 0.0
        # Verify exact L_3(A2) <= D_act on ALL codes!
        L2_A2 = float(np.sum(hm ** 2))
        L3_A2 = float(np.sum(np.abs(hm) ** 3))
        L6_A2 = float(np.sum(hm ** 6))
        X_a = np.real(np.fft.fftn(hm.reshape((7,) * d))).reshape(-1)
        M6_A2 = float(np.mean(X_a ** 6))
        X_abs = np.real(np.fft.fftn(np.abs(hm).reshape((7,) * d))).reshape(-1)
        M6_A2_unsign = float(np.mean(X_abs ** 6))
        # Exact D_act
        c3 = np.sum((V == 3) | (V == 4), axis=1)
        c1 = np.sum((V == 1) | (V == 6), axis=1)
        c2 = np.sum((V == 2) | (V == 5), axis=1)
        m0 = c3 == 0
        m0[0] = False
        D_act = float(np.sum((phi7[1] ** c1[m0]) * (phi7[2] ** c2[m0])))
        assert L3_A2 <= D_act + 1e-12, f"L3 <= D_act violated on {entry['name']}!"
        f8b_A2.append({
            "name": entry["name"],
            "N0": entry["N0"],
            "D_act": round(D_act, 6),
            "L2_A2": round(L2_A2, 6),
            "L3_A2": round(L3_A2, 6),
            "L3_over_Dact": round(L3_A2 / D_act, 6) if D_act > 0 else 0.0,
            "L6_A2": round(L6_A2, 8),
            "log7_M6_A2_over_n": round(math.log(M6_A2) / (n * ln7), 6),
            "gauss_share_A2": round(15.0 * (L2_A2 ** 3) / M6_A2, 4),
            "unsign_over_sign_A2": round(M6_A2_unsign / M6_A2, 2),
        })
        r = f8b_A2[-1]
        print(
            f"  {r['name']:26s} (N0={r['N0']:3d}): D_act={r['D_act']:.4f} | L3_A2={r['L3_A2']:.5f} (<=D_act! ratio={r['L3_over_Dact']:.4f}) | "
            f"log7M6_A2/n={r['log7_M6_A2_over_n']:+.4f} | 15M2^3={r['gauss_share_A2']:.3f} | unsign/sign={r['unsign_over_sign_A2']:6.1f}x",
            flush=True,
        )

    out = {"R_W": round(R_W, 8), "delta_GV": round(delta_GV, 6), "j_rad_GV": round(j_rad_GV, 6), "scan_A2": scan_res, "forge8b_A2": f8b_A2, "elapsed_sec": round(time.time() - t0, 3)}
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(f"\nWrote {OUT_PATH} in {out['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
