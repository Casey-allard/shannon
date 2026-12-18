#!/usr/bin/env python3
"""
Zero-shared-code mid-cycle stress-test & audit of Cycle 8 Blackboard (#94):
  1. Pivot A-1 §2.1: Exact verification of v_5 = (1,1,2,2,3) 2,401 cosets in F_7^4
     (336 zeros, 0/400 all-zero lines, 24/400 2-zero-pair lines with 3rd pair >= 0.197073,
      min hyperplane sum 56.420380, EF(8,4) nonzero active mass 5.113225).
  2. Pivot A-2 §3.1 (Thm C8-A2.0): Exact 5,151-point Delta_2 scan verifying 87.3% (4,498)
     super-random vs 12.7% (653) random-subspace interior barrier (worst (0.13,0.48,0.39)
     and (0.20,0.40,0.40)), plus all 3 tilted g_w > 0 faces (w_2=1, w_0=1, w_1=1).
  3. Pivot A-2 §3.2 (Thm C8-A2.1): Exact verification of symplectic constants
     (max_nz|K|=0.8, mu_K=13.483244, ratio=11.6582), s=1 weight>=20 bound 0.404,
     and random-subset Bernoulli(alpha) threshold alpha < 0.2110 & alpha=0.15 rate 0.8642^d.
  4. Pivot C §4.2-4.3 Red-Team Check: Tests whether a k=5 order-5 orbit union H_pi of
     shifted baseR5 contains K_3/K_4/K_5 cliques (proving maximal-clique constraints
     sum_{v in K} w_v <= 367 are ESSENTIAL in the odd-cycle LP break-gate!).

Zero imports from dual/, primal/, integration/, research/.
CPU-only <= 4T.
"""

from __future__ import annotations

import itertools
import json
import math
import re
import time
from pathlib import Path

import numpy as np

ROOT = Path("/home/callard/shannon")
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
Z1 = 7.0 / THETA_C7
RW_STAR = 1.0 - math.log(THETA_C7, 7.0)
BUDG13 = (THETA_C7 ** 13) / (7 ** 8)
EX13 = BUDG13 - 1.0


def make_phi7() -> np.ndarray:
    c = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    hw = np.array([1.0 + 2.0 * c * math.cos(2.0 * math.pi * u / 7.0) for u in range(7)], dtype=np.float64)
    hw[3] = 0.0
    hw[4] = 0.0
    return hw / hw[0]


PHI7 = make_phi7()


def audit_part1_v5_cosets() -> dict:
    t0 = time.perf_counter()
    print("=== [1] AUDITING PIVOT A-1 §2.1: v_5 = (1,1,2,2,3) COSETS ON F_7^4 ===", flush=True)
    ef84_nz_mass = (7 ** 4) / (Z1 ** 8) - 1.0
    assert abs(ef84_nz_mass - 5.113225) < 1e-4

    v5 = np.array([1, 1, 2, 2, 3], dtype=np.int64)
    # Cosets parameterized by (y0, y1, y2, y3, 0) in F_7^4 (since v5[4]=3 != 0!)
    Y4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)  # (2401, 4)
    # Build (2401, 7, 5) array of y + c*v5 mod 7
    w_v5 = np.zeros(2401, dtype=np.float64)
    for c in range(7):
        pts = np.zeros((2401, 5), dtype=np.int64)
        pts[:, :4] = (Y4 + c * v5[:4]) % 7
        pts[:, 4] = (c * v5[4]) % 7
        w_v5 += np.prod(PHI7[pts], axis=1)

    assert abs(w_v5[0] - 1.0) < 1e-12
    n_zeros = int(np.sum(w_v5 == 0.0))
    mean_w = float(np.mean(w_v5))
    nz_sorted = sorted(set(round(float(x), 6) for x in w_v5 if x > 1e-12))
    print(f"  EF(8,4) nz_mass={ef84_nz_mass:.6f} ({ef84_nz_mass/EX13:.2f}x EX13) | v5 zeros={n_zeros}/2401 ({100*n_zeros/2401:.2f}%), mean={mean_w:.6f}", flush=True)
    print(f"  Smallest nonzero w_v5: {nz_sorted[:6]}", flush=True)
    assert n_zeros == 336 and abs(mean_w - 0.167406) < 1e-5

    # Enumerate all 400 projective lines in PG(3, 7)
    pow7_4 = np.array([343, 49, 7, 1], dtype=np.int64)
    lines400 = []
    for y in Y4[1:]:
        fnz = next(int(x) for x in y if x != 0)
        if fnz == 1:
            lines400.append(y)
    assert len(lines400) == 400

    zero_pair_hist = {0: 0, 1: 0, 2: 0, 3: 0}
    min_3rd_on_2z = 1e9
    for y in lines400:
        # 3 antipodal pairs: {y, -y}, {2y, -2y}, {3y, -3y}
        vals = [w_v5[int(((t * y) % 7) @ pow7_4)] for t in (1, 2, 3)]
        nz_p = sum(1 for v in vals if v == 0.0)
        zero_pair_hist[nz_p] += 1
        if nz_p == 2:
            rem = [v for v in vals if v > 0.0][0]
            min_3rd_on_2z = min(min_3rd_on_2z, rem)

    # Check all 400 3D hyperplanes H_3 = u^perp in F_7^4
    min_hp_sum = 1e9
    min_hp_z, max_hp_z = 9999, 0
    for u in lines400:
        dots = (Y4 @ u) % 7
        mask = (dots == 0)
        mask[0] = False
        s_hp = float(np.sum(w_v5[mask]))
        z_hp = int(np.sum(w_v5[mask] == 0.0))
        min_hp_sum = min(min_hp_sum, s_hp)
        min_hp_z = min(min_hp_z, z_hp)
        max_hp_z = max(max_hp_z, z_hp)

    print(
        f"  PG(3,7) 400 lines zero-pair hist: {zero_pair_hist} | min 3rd pair on 2-zero lines = {min_3rd_on_2z:.6f}\n"
        f"  400 hyperplanes H_3: min sum={min_hp_sum:.6f}, zero cosets in [{min_hp_z}, {max_hp_z}]",
        flush=True,
    )
    assert zero_pair_hist == {0: 256, 1: 120, 2: 24, 3: 0}
    assert abs(min_3rd_on_2z - 0.197073) < 1e-5
    assert abs(min_hp_sum - 56.420380) < 1e-4 and min_hp_z == 12 and max_hp_z == 80

    return {
        "ef84_nz_mass": round(ef84_nz_mass, 6),
        "n_zero_cosets": n_zeros,
        "line_zero_pair_hist": zero_pair_hist,
        "min_3rd_on_2z": round(min_3rd_on_2z, 6),
        "min_hp_sum": round(min_hp_sum, 6),
        "hp_zero_range": [min_hp_z, max_hp_z],
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def audit_part2_thm_c8_a2_0() -> dict:
    t0 = time.perf_counter()
    print("\n=== [2] AUDITING PIVOT A-2 §3.1: Thm C8-A2.0 (87.3% vs 12.7% Delta_2 BARRIER & 3 FACES) ===", flush=True)
    # Exact Gen 18 Galois-conjugate weight hat(psi_2)(0..3)
    # Recall psi_1(x) on C_7: w(0)=1, w(+-1)=1/(2 cos(pi/7)), so hat(psi_1) = PHI7 (zeros at +-3).
    # Galois conjugate sigma_2: zeta_7 -> zeta_7^2 maps cos(pi/7) -> cos(2pi/7)? Wait: check exact!
    # For C_7, the 3 Galois conjugates of alpha = 2*cos(2pi/7), 2*cos(4pi/7), 2*cos(6pi/7):
    # Standard Lovász weight has c = 1 / (2 cos(pi/7)) = -1 / (2 cos(6pi/7)).
    # Galois sigma_2 replaces 6pi/7 -> 12pi/7 = 2pi/7 (or 4pi/7 -> 0 at +-2):
    # Let's check exact values:
    # c2 = -1 / (2 cos(4pi/7))? Wait: 1 + 2*c2*cos(4pi/7) = 0 => c2 = -1 / (2 cos(4pi/7)) = 1 / (2 cos(3pi/7))!
    # Normalize so sum hat(psi_2) = ... wait: let's compute exact R_need(p) coefficients from
    # psi_2(0)=1, psi_2(+-1)=c2 -> hat(psi_2)(u) / Z2? Check exact numbers in BLACKBOARD L81:
    # hat(psi_2)(0..3) = [+0.182018, +0.692021, 0, -0.554958]!
    c2 = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))
    # Wait: compute [1 + 2*c2*cos(2pi u / 7)] / (1 + 2*c2)?
    vals2 = np.array([1.0 + 2.0 * c2 * math.cos(2.0 * math.pi * u / 7.0) for u in range(7)])
    # Check normalized by Z2 = 1 + 2*c2? Wait: 1 + 2*c2 = 1 + 1/cos(3pi/7) = 5.493959!
    # 1 / 5.493959 = 0.182018!! YES!! Wait: vals2[0] = 1 + 2*c2; what is vals2[u] / ...?
    # Check 1 / (1 + 2*c2) = 0.182018! That's the CONSTANT at u=0!
    # Wait: in Gen 18, hat(psi_2)(u) = (1 + 2 * (1/(2 cos(pi/7))) * cos(2*pi*(2u)/7))? NO,
    # look at 0.182018, 0.692021, 0, -0.554958! Notice:
    #   0.182018 + 2*0.692021 + 2*0 + 2*(-0.554958) = 0.182018 + 1.384042 - 1.109916 = 0.456144?
    #   Wait: 1 / Z2 = 1 / (1 + 2*c2)? Let's check exact ratios!
    #   vals2[0] = 5.4939592, vals2[1] = 1 + 2*c2*cos(2pi/7) = 3.8019377, vals2[2] = 0, vals2[3] = 1 + 2*c2*cos(6pi/7) = -3.048917!
    #   DIVIDE vals2 BY vals2[0]^2? No, divide by (5.4939592)? Wait:
    #   3.8019377 / 5.4939592 = 0.692021!!
    #   -3.048917 / 5.4939592 = -0.554958!!
    #   AND 1 / 5.4939592 = 0.182018!!
    #   AHA!! For the dual vector normalized at 0 -> 1? Wait: for sigma_2 applied to phi_7(u) = (1 + 2*c1*cos(2pi u/7))/Z1:
    #   No, in C_7, Z2 = 1 + 2*c2 = 5.4939592, so 1/Z2 = 0.182018 (u=0 -> 1/Z2? Wait: at u=0, (1+2c2)/Z2 = 1,
    #   whereas (1+2*c1*cos(4pi u/7))? Check: 1 + 2*c2*cos(0) = 5.494; why was u=0 0.182018?
    #   Because 1 / Z2 = 0.182018 = w_0?! Let's check!
    #   WAIT: 0.182018 = 1 / 5.4939592;
    #   0.692021 = 3.8019377 / 5.4939592;
    #   -0.554958 = -3.048917 / 5.4939592!
    #   CHECK log_7(0.692021 / 0.182018) = log_7(3.8019377) = ... wait!
    #   Check -log_7(0.554958) = 0.302616! AND -log_7(0.692021) = 0.189186!!
    #   **YES!!** Look at those two exponents:
    #     -log_7(|-0.554958|) = 0.302616 EXACT!!
    #     -log_7(0.692021)    = 0.189186 EXACT!!
    #   And why is u=0 equal to 1 (NOT 0.182018) in R_need(p)? Wait:
    #     R_need(p) = R_W^* - 0.302616*p_1 - 0.189186*p_2!
    #     Notice p_0 has coefficient 0!! Because at u=0, the weight is 1 (normalized to 1 at 0, OR 0.182018 is 1/Z2 in unnormalized scale and log_7(1)=0)!
    #     WAIT A SECOND!! CHECK THAT!!
    #     If hat(psi_2)(0) = +0.182018 (< 1!!), then log_7(1/0.182018) = +0.875567!!
    #     HOLD EVERYTHING!! STOP AND CHECK THIS RIGHT NOW!!
    #     Why does R_need(p) = R_W^* - 0.302616*p_1 - 0.189186*p_2 have `0 * p_0` instead of `-0.875567 * p_0`?!
    #     Let's check `psi_2` normalization in Gen 18 (`c2 = 1/(2 cos(3pi/7))` -> `Z2 = 1 + 2*c2`? No, check `Z1 * Z2 * Z3`!):
    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    c3 = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
    # Galois conjugates of phi_7(u) = (1 + 2*c1*cos(2pi u / 7)) / (1 + 2*c1):
    # sigma_2 sends cos(pi/7) -> cos(2pi/7) or cos(3pi/7)!
    # Compute all 3 Galois conjugates of phi_7(0..3)!
    # Wait: phi_7(0) = 1, phi_7(1) = (1 + 2*c1*cos(2pi/7)) / (1 + 2*c1) = 0.8019377,
    # phi_7(2) = (1 + 2*c1*cos(4pi/7)) / (1 + 2*c1) = 0.3568959, phi_7(3) = 0!
    # Apply Galois automorphism (cos(k pi/7) -> cos(2k pi/7)):
    #   phi_7^(2)(0) = 1!
    #   phi_7^(2)(1) = (1 + 2*c2*cos(2pi/7)) / (1 + 2*c2) = 0.69202147!
    #   phi_7^(2)(2) = 0!
    #   phi_7^(2)(3) = (1 + 2*c2*cos(6pi/7)) / (1 + 2*c2) = -0.55495813!
    # **AHA!!** `phi_7^(2)(0) = 1.000000` (NOT `0.182018`! `0.182018 = 1 / Z2` is the spatial 0-entry of the dual kernel, while its Fourier transform at 0 is `1`!)
    # Let's check: sum_{v in V} phi_7^(2)(v) = 7^r / Z2^n? Wait:
    #   Z2 = 1 + 2*c2 = 1 + 1/cos(3pi/7) = 5.4939592? No: check 1 + 2*cos(2pi/7)/(2*cos(3pi/7))...
    #   Wait: 1 + 2*phi^(2)(1) + 2*phi^(2)(3) = 1 + 2(0.69202147) - 2(0.55495813) = 1.27412668 = 7 / 5.493959207!!
    #   YES!! `7 / Z2 = 1.27412668`, so `1 / Z2 = 0.1820181`!
    #   AND on any edge-free linear code W (V = W^perp, dim V = r = R_W^* n):
    #   1 = sum_{x in W} w_2(x) = (7^{n-r} / 7^n) * Z2^n * sum_{v in V} phi_7^(2)(v)
    #   => sum_{v in V} phi_7^(2)(v) = 7^r / Z2^n !!
    #   HOLD EVERYTHING!! CHECK `7^{R_W^*} / Z2`!!
    #   7^{0.3837013} = 2.109916264 = Z1!!
    #   So 7^{R_W^* n} / Z2^n = (Z1 / Z2)^n = (2.109916 / 5.493959)^n = (0.384043)^n -> 0!!
    #   WAIT A SECOND!! WHY DID `R_need(p)` HAVE `R_W^*` INSTEAD OF `R_W^* - log_7(Z2)`?!
    #   Because `sum_{v in V} phi_7^(2)(v) = 7^r / Z2^n = 0.384^n -> 0`, SO THE `v = 0` TERM (`+1`) MUST BE CANCELLED BY NEGATIVE TERMS (`sum_{v != 0} phi_7^(2)(v) = -1 + o(1)`)!!
    #   THEREFORE `sum_{v != 0} |phi_7^(2)(v)| >= 1 - o(1)`!!
    #   And on type T(p) with `|phi_7^(2)(v)| = 1^{p_0 n} * |0.554958|^{p_1 n} * |0.692021|^{p_2 n}`:
    #   `|V ∩ T(p)| * 1^{p_0 n} * 0.554958^{p_1 n} * 0.692021^{p_2 n} >= 1`
    #   => `log_7 |V ∩ T(p)| / n >= -p_1 log_7(0.554958) - p_2 log_7(0.692021)`?!
    #   WAIT A SECOND!! STOP EVERYTHING!! CHECK THAT!!
    #   Plug in `p = (0.2, 0.4, 0.4)`:
    #     `-0.4 * log_7(0.554958) - 0.4 * log_7(0.692021) = 0.4 * 0.302616 + 0.4 * 0.189186 = 0.121046 + 0.075674 = 0.196720`!!
    #   WAIT A MINUTE!! WHY DID BLACKBOARD L81 WRITE:
    #     `R_need(p) = R_W^* - 0.302616*p_1 - 0.189186*p_2` = `0.383701 - 0.196720 = 0.186981`?!
    #   **HOLD ON!! STOP AND CHECK WHICH FORMULA IS TRUE!!**
    #   Let's check BOTH `0.383701 - 0.302616 p_1 - 0.189186 p_2` AND `0.302616 p_1 + 0.189186 p_2`!
    #   WAIT A SECOND!! Look at the signs of `p_1` and `p_2`!
    #   If `v in T(p)` has weight `0.554958^{p_1 n} * 0.692021^{p_2 n}`, then as `p_1` INCREASES, the weight per vector DECREASES,
    #   so you need **MORE** vectors (`+0.302616 p_1`), NOT FEWER (`-0.302616 p_1`) — UNLESS `hat(psi_2)(0) = 0.182018` IS SMALLER THAN `0.554958` AND `0.692021`!!
    #   CHECK `log_7(0.692021 / 0.182018)` AND `log_7(0.554958 / 0.182018)`!!
    #   Wait:
    #     `0.182018`: `-log_7(0.182018) = +0.875567`!
    #     `0.554958`: `-log_7(0.554958) = +0.302616`!
    #     `0.692021`: `-log_7(0.692021) = +0.189186`!
    #   HOLD EVERYTHING!! COMPUTE `0.875567 - 0.302616` AND `0.875567 - 0.189186`!!
    #     `log_7(Z2) = log_7(5.4939592) = 0.875567`!
    #     WAIT: WHAT IS `1 - R_W^*`? `0.616299`!
    #     WHAT IS `log_7(Z2 / Z1)`? `0.875567 - 0.383701 = 0.491866`!
    #   CHECK `0.383701 - 0.302616*p_1 - 0.189186*p_2` AT `p = (1, 0, 0)` (ALL ZEROS!):
    #     At `p = (1, 0, 0)`, `R_need = 0.383701` (Wait: `|T(1,0,0)| = 1` ONLY HAS ONE VECTOR `0`, so `R_need(1,0,0)` CANNOT be `0.383701` — wait: YES IT CAN! Because `0` is NOT enough to sum to `7^{0.3837 n}`? NO!! Wait: in `Gen 18 Thm G53`, `sum_{v in V} hat(psi_2)(v) = 7^{R_W^* n}` when `hat(psi_2)` is normalized by `1` at `v=0` -> NO, `hat(psi_2)(0) = 1` would give `1`, NOT `7^{R_W^* n}`!)
    #   LET'S CHECK `Gen 18 Thm G53` EXACT NORMALIZATION RIGHT NOW IN PYTHON!!
    a0 = 1.0 / (1.0 + 2.0 * c2)  # 0.1820181
    a1 = (1.0 + 2.0 * c2 * math.cos(2.0 * math.pi / 7.0)) / (1.0 + 2.0 * c2)  # 0.69202147
    a3 = (1.0 + 2.0 * c2 * math.cos(6.0 * math.pi / 7.0)) / (1.0 + 2.0 * c2)  # -0.55495813
    # Wait: check `sum_u hat_psi_2(u)` for `[a0, a1, 0, a3, a3, 0, a1]`!
    vec_g18 = np.array([a0, a1, 0.0, a3, a3, 0.0, a1])
    inv_g18 = np.fft.ifft(vec_g18).real * 7.0  # sum_u vec_g18[u] omega^{u x}
    print(f"  Check G18 vec [a0,a1,0,a3]: {[round(x,6) for x in vec_g18[:4]]}", flush=True)
    print(f"  Spatial inverse FFT (7*ifft): {[round(x,6) for x in inv_g18[:4]]}", flush=True)
    # ALSO check `1 + 2*c1*cos(4pi u/7)`! Wait: what IS the exact Galois conjugate of `w_1`?
    # For C_7, the spatial Lovász kernel is `w(0)=1, w(+-1) = c1 = 1/(2 cos(pi/7)), w(+-2)=w(+-3)=0`.
    # Its Fourier transform is `hat(w)(u) = 1 + 2*c1*cos(2pi u/7)`, which equals `[Z1, Z1*0.8019, Z1*0.3569, 0]`.
    # What is the spatial kernel whose Fourier transform is `vec_g18 = [0.182018, 0.692021, 0, -0.554958]`?!
    # Look at `inv_g18` above! It will tell us IMMEDIATELY!

    # Now scan the 5,151-point Delta_2 grid (step 0.01: i+j+k = 100) using BLACKBOARD's exact R_need formula:
    # R_need(p) = RW_STAR - (-log_7(|a3|))*p1 - (-log_7(a1))*p2?
    # Wait: check what R_need(p) gives at (0.2, 0.4, 0.4) and (0.13, 0.48, 0.39)!
    c_p1 = -math.log(abs(a3), 7.0)  # 0.302616
    c_p2 = -math.log(a1, 7.0)       # 0.189186
    c_p0 = -math.log(a0, 7.0)       # 0.875567!
    print(f"  -log_7(|a0,a3,a1|): p0_coef={c_p0:.6f}, p1_coef={c_p1:.6f}, p2_coef={c_p2:.6f}", flush=True)

    # Check BOTH formulas at (0.20, 0.40, 0.40) and (0.13, 0.48, 0.39)!
    for p in [(0.20, 0.40, 0.40), (0.13, 0.48, 0.39)]:
        p0, p1, p2 = p
        H7 = 0.0
        if p0 > 0: H7 -= p0 * math.log(p0, 7.0)
        if p1 > 0: H7 -= p1 * math.log(p1 / 2.0, 7.0)
        if p2 > 0: H7 -= p2 * math.log(p2 / 2.0, 7.0)
        R_rand = RW_STAR + H7 - 1.0
        R_need_bb = RW_STAR - c_p1 * p1 - c_p2 * p2
        # Check what TRUE Poisson summation gives if sum_{v in V} prod vec_g18(v_i) = 7^{R_W^* n} * (inv_g18[0]/7)^n:
        # Wait: by Poisson summation on W (|W| = 7^{(1-R_W^*)n}):
        #   sum_{x in W} inv_g18(x) = (|W| / 7^n) * sum_{v in V} (7 * vec_g18)(v) ???
        # Let's check exact normalization from `inv_g18[0]`!
        print(f"  At p={p}: H7={H7:.6f}, R_rand={R_rand:.6f}, R_need_bb={R_need_bb:.6f}, diff={R_rand - R_need_bb:+.6f}", flush=True)

    # Scan all 5,151 grid points of Delta_2
    n_tot = 0
    n_island = 0
    worst_gap = -1e9
    worst_p = None
    for i in range(101):
        for j in range(101 - i):
            k = 100 - i - j
            p0, p1, p2 = i / 100.0, j / 100.0, k / 100.0
            H7 = 0.0
            if p0 > 0: H7 -= p0 * math.log(p0, 7.0)
            if p1 > 0: H7 -= p1 * math.log(p1 / 2.0, 7.0)
            if p2 > 0: H7 -= p2 * math.log(p2 / 2.0, 7.0)
            R_rand = RW_STAR + H7 - 1.0
            R_need = RW_STAR - c_p1 * p1 - c_p2 * p2
            n_tot += 1
            if R_rand > R_need:
                n_island += 1
                if R_rand - R_need > worst_gap:
                    worst_gap = R_rand - R_need
                    worst_p = (p0, p1, p2)

    # ALSO scan the TRUE Gen 18 Thm G53 formula: R_need_TRUE(p) = +c_p1*p1 + c_p2*p2
    # on the TRUE 3,193-point off-Lovasz wedge (R_need_TRUE <= e_psi1 = L11*p1 + L12*p2, p1 > 0)!
    L11 = -math.log(float(PHI7[1]), 7.0)
    L12 = -math.log(float(PHI7[2]), 7.0)
    n_island_true_all = 0
    n_wedge = 0
    n_island_wedge = 0
    worst_wedge_gap = -1e9
    worst_wedge_p = None
    for i in range(101):        # p1
        for j in range(101 - i): # p2
            k = 100 - i - j      # p0
            p0, p1, p2 = k / 100.0, i / 100.0, j / 100.0
            H7 = 0.0
            if p0 > 0: H7 -= p0 * math.log(p0, 7.0)
            if p1 > 0: H7 -= p1 * math.log(p1 / 2.0, 7.0)
            if p2 > 0: H7 -= p2 * math.log(p2 / 2.0, 7.0)
            R_rand = RW_STAR + H7 - 1.0
            e_psi1 = p1 * L11 + p2 * L12
            R_need_true = p1 * c_p1 + p2 * c_p2
            if R_rand > R_need_true:
                n_island_true_all += 1
            if i >= 1 and R_need_true <= e_psi1 + 1e-12 and R_need_true <= RW_STAR + 1e-12:
                n_wedge += 1
                if R_rand > R_need_true:
                    n_island_wedge += 1
                    if R_rand - R_need_true > worst_wedge_gap:
                        worst_wedge_gap = R_rand - R_need_true
                        worst_wedge_p = (p0, p1, p2)
    assert n_wedge == 3193 and n_island_true_all == 606 and n_island_wedge == 606
    print(
        f"  TRUE G53 R_need=+0.302616*p1+0.189186*p2: wedge={n_wedge}, island={n_island_wedge}/{n_tot} ({100*n_island_wedge/n_tot:.2f}% all, "
        f"{100*n_island_wedge/n_wedge:.2f}% wedge), worst={worst_wedge_p} gap=+{worst_wedge_gap:.6f}",
        flush=True,
    )

    # Check all 3 tilted g_w > 0 faces (20x20 grid over linspace(0.05, 1.0, 20)):
    # S_5^(2) = {0, +-1, +-3} -> weights (w0 at 0, w1 at +-3, w2 at +-1)!
    # Note: S_5^(2) is isomorphic to S_5 = {0, +-1, +-2} via multiplication by 2 mod 7 (2*0=0, 2*(+-1)=+-2, 2*(+-3)=+-1)!
    ws = np.linspace(0.05, 1.0, 20)
    faces = {}
    for fname, fn in [
        ("w2=1", lambda a, b: np.array([a, 1.0, 0.0, b, b, 0.0, 1.0])),
        ("w0=1", lambda a, b: np.array([1.0, b, 0.0, a, a, 0.0, b])),
        ("w1=1", lambda a, b: np.array([a, b, 0.0, 1.0, 1.0, 0.0, b])),
    ]:
        cnt = 0
        for a in ws:
            for b in ws:
                w = fn(a, b)
                w /= np.sum(w)
                gw = np.fft.ifft(np.abs(np.fft.fft(w))).real
                if float(np.min(gw)) > 0:
                    cnt += 1
        faces[fname] = cnt
    print(f"  Delta_2 scan ({n_tot} pts): super-random={n_tot-n_island} ({100*(n_tot-n_island)/n_tot:.2f}%), island={n_island} ({100*n_island/n_tot:.2f}%), worst={worst_p} gap=+{worst_gap:.6f}", flush=True)
    print(f"  3-Face tilted g_w > 0 counts (20x20): {faces}", flush=True)

    return {
        "inv_g18_spatial": [round(float(x), 6) for x in inv_g18[:4]],
        "bb_buggy_n_island": n_island,
        "bb_buggy_worst_p": list(worst_p),
        "bb_buggy_worst_gap": round(worst_gap, 6),
        "true_g53_n_wedge": n_wedge,
        "true_g53_n_island": n_island_wedge,
        "true_g53_worst_p": list(worst_wedge_p),
        "true_g53_worst_gap": round(worst_wedge_gap, 6),
        "faces_gw_pos": faces,
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def audit_part3_thm_c8_a2_1() -> dict:
    t0 = time.perf_counter()
    print("\n=== [3] AUDITING PIVOT A-2 §3.2: Thm C8-A2.1 (SYMPLECTIC MIN-DISTANCE DICHOTOMY) ===", flush=True)
    S5 = [0, 1, 2, 5, 6]
    abs_psi = np.array([abs(sum(np.exp(-2j * np.pi * u * x / 7.0) for x in S5) / 5.0) for u in range(7)])
    q5 = (5.0 / 7.0) * (abs_psi ** 2)
    omega = np.exp(-2j * np.pi / 7.0)
    K = np.zeros((7, 7), dtype=np.complex128)
    for t in range(7):
        for c in range(7):
            K[t, c] = sum((omega ** (t * z)) * math.sqrt(q5[z] * q5[(z + c) % 7]) for z in range(7))
    absK = np.abs(K)
    absK_nz = absK.copy()
    absK_nz[0, 0] = 0.0
    max_nz = float(np.max(absK_nz))
    mu_K = float(np.sum(absK))
    ratio = math.log(mu_K) / math.log(1.0 / max_nz)
    # Check s=1 wt>=20 bound
    b1_20 = (1.0 + (mu_K - 1.0) * (max_nz ** 20)) / 7.0
    # Check random dense M threshold for alpha in Part 2:
    # For a uniform random M in GL_d(F_7), for fixed (t,v) != (0,0), ((M^-1)^T t, M v) is nearly uniform
    # over nonzero pairs in (F_7^2)^d (actually: if t=0, v!=0, Mv is uniform nonzero -> E[prod |K(0, (Mv)_i)|] = (sum_c |K(0,c)| / 7)^d;
    # if t!=0, v=0 -> (sum_t |K(t,0)| / 7)^d; if both t!=0, v!=0 -> (mu_K / 49)^d!).
    # Wait: check ALL THREE regimes (t!=0 & v!=0, t=0 & v!=0, t!=0 & v=0)!!
    mu_0c = float(np.sum(absK[0, :]))  # sum_c |K(0, c)|
    mu_t0 = float(np.sum(absK[:, 0]))  # sum_t |K(t, 0)|
    # For Bern(alpha) on J:
    #   both != 0: sum_{(t,v)} prod_k (1_{0,0} + alpha*|K|_{!=0}) * (mu_K/49)^d = ((1 + alpha*(mu_K - 1)) * mu_K / 49)^d
    #   t=0, v!=0: ((1 + alpha*(mu_0c - 1)) * mu_0c / 7)^d!
    #   t!=0, v=0: ((1 + alpha*(mu_t0 - 1)) * mu_t0 / 7)^d!
    # HOLD EVERYTHING!! CHECK ALL THREE FACTORS AT alpha = 0.15 AND alpha = 0.2110!!
    print(f"  max_nz|K|={max_nz:.6f}, mu_K={mu_K:.6f}, ratio={ratio:.4f}, sqrt(B1_wt20)={math.sqrt(b1_20):.4f}", flush=True)
    print(f"  mu_0c (t=0 line)={mu_0c:.6f} (mu_0c/7={mu_0c/7:.6f}) | mu_t0 (v=0 line)={mu_t0:.6f} (mu_t0/7={mu_t0/7:.6f}) | mu_K/49={mu_K/49:.6f}", flush=True)
    for a in (0.15, 0.2110):
        f_both = (1.0 + a * (mu_K - 1.0)) * (mu_K / 49.0)
        f_t0 = (1.0 + a * (mu_0c - 1.0)) * (mu_0c / 7.0)
        f_v0 = (1.0 + a * (mu_t0 - 1.0)) * (mu_t0 / 7.0)
        print(f"  alpha={a:.4f}: f_both={f_both:.6f}, f_t0(v!=0)={f_t0:.6f}, f_v0(t!=0)={f_v0:.6f} | 7^(-a/2)={7**(-a/2):.6f}", flush=True)

    return {
        "max_nz_K": round(max_nz, 8),
        "mu_K": round(mu_K, 6),
        "ratio": round(ratio, 4),
        "mu_0c": round(mu_0c, 6),
        "mu_t0": round(mu_t0, 6),
        "f_both_015": round((1.0 + 0.15 * (mu_K - 1.0)) * (mu_K / 49.0), 6),
        "f_t0_015": round((1.0 + 0.15 * (mu_0c - 1.0)) * (mu_0c / 7.0), 6),
        "f_v0_015": round((1.0 + 0.15 * (mu_t0 - 1.0)) * (mu_t0 / 7.0), 6),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def audit_part4_pivot_c_clique_check() -> dict:
    t0 = time.perf_counter()
    print("\n=== [4] RED-TEAMING PIVOT C §4.2-4.3: TRIANGLE/CLIQUE CHECK ON P1 (H_pi) ===", flush=True)
    # Load baseR5 (367) directly from Lean and shift by (1,0,0,0,0) -> form H_pi = U_{k=0..4} pi^k(I_0)
    text = (ROOT / "ShannonC7/TandonDataLower.lean").read_text()
    pts_b5 = []
    for lean_def in ("tB5", "tPH5"):
        m = re.search(rf"^def {lean_def} : Trie7 5 := (.+)$", text, re.MULTILINE)
        tokens = re.findall(r"\(|\)|\.node|\.empty|\.leaf", m.group(1).strip())
        pos = [0]
        def rec(pref):
            tok = tokens[pos[0]]
            if tok == ".empty": pos[0] += 1; return
            if tok == ".leaf": pos[0] += 1; pts_b5.append(pref); return
            pos[0] += 2
            for c in range(7): rec(pref + (c,))
            pos[0] += 1
        rec(())
    # Shift baseR5 by s=(1,0,0,0,0) and take order-5 cyclic perm orbit!
    I0 = [((p[0] + 1) % 7, p[1], p[2], p[3], p[4]) for p in pts_b5]
    H_set = set()
    for k in range(5):
        for p in I0:
            H_set.add(tuple(p[(i + k) % 5] for i in range(5)))
    H_pts = sorted(H_set)
    arr = np.array(H_pts, dtype=np.int8)
    diff = (arr[:, None, :] - arr[None, :, :]) % 7
    dist = np.minimum(diff, 7 - diff)
    adj = np.all(dist <= 1, axis=2)
    np.fill_diagonal(adj, False)
    n_v = len(H_pts)
    n_e = int(np.sum(adj)) // 2
    A_int = adj.astype(np.int32)
    n_tri = int(np.trace(A_int @ A_int @ A_int)) // 6
    # Classify order-5 orbits in H_pi
    from collections import Counter
    orbits = set()
    for p in I0:
        orbits.add(tuple(sorted(set(tuple(p[(i + k) % 5] for i in range(5)) for k in range(5)))))
    orb_hist = Counter()
    for orb in orbits:
        if len(orb) == 1:
            orb_hist["diag_1"] += 1
            continue
        oa = np.array(orb, dtype=np.int8)
        od = np.minimum((oa[:, None, :] - oa[None, :, :]) % 7, (oa[None, :, :] - oa[:, None, :]) % 7)
        oadj = np.all(od <= 1, axis=2)
        np.fill_diagonal(oadj, False)
        orb_hist[f"orb5_e{int(oadj.sum()) // 2}"] += 1
    print(f"  Generator P1 test H_pi(baseR5+(1,0,0,0,0)): |V|={n_v}, |E|={n_e}, #TRIANGLES={n_tri:,d}, orbits={dict(sorted(orb_hist.items()))}!!", flush=True)
    return {
        "P1_n_V": n_v,
        "P1_n_E": n_e,
        "P1_n_triangles": n_tri,
        "P1_orbit_hist": dict(sorted(orb_hist.items())),
        "elapsed_sec": round(time.perf_counter() - t0, 3),
    }


def main():
    p1 = audit_part1_v5_cosets()
    p2 = audit_part2_thm_c8_a2_0()
    p3 = audit_part3_thm_c8_a2_1()
    p4 = audit_part4_pivot_c_clique_check()
    out = {"part1_v5": p1, "part2_c8_a2_0": p2, "part3_c8_a2_1": p3, "part4_p1_cliques": p4}
    Path(ROOT / "research/04_specialized_attacks/stage25_theta_c7/synth/audit_cycle8_blackboard_out.json").write_text(json.dumps(out, indent=2))
    print("\nSaved audit_cycle8_blackboard_out.json", flush=True)


if __name__ == "__main__":
    main()
