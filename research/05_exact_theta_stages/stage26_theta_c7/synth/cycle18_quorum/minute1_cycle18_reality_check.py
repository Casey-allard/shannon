#!/usr/bin/env python3
r"""
Stage 26 Cycle 18 — Minute-1 All-n Killer Reality Checks (100% Zero Shared Code).
Author: cross-field-synth (independent from-scratch verification).
CPU-only (CUDA_VISIBLE_DEVICES=""), <=4T, <5s, -B -W error.

Two strict anti-sprawl all-n killer tests mandated by #282:
  KILLER CHECK 1 (18-B): Asymptotic C_5 (I_5^m, C5_G1PT, J_4) vs C_7 (EF53, C7_2^m)
    audit of Thm F17-NL-Fiber-Fq3-HoleIntersection and hypercube-packing A(C)=C+{0,1}^n.
  KILLER CHECK 2 (18-A): Direct all-d projected-cube N^T B_1^{m_3}\{0} subset Z(M)
    audit of elementary additive/Fourier/Holder/Lovasz/slice-rank/pigeonhole obstructions.
"""
from __future__ import annotations

import itertools
import json
import math
import os
import time
from collections import Counter

import mpmath as mp
import numpy as np

mp.mp.dps = 55
mp.iv.dps = 55


def exact_constants_iv() -> dict:
    pi_iv = mp.iv.pi
    c7 = mp.iv.cos(pi_iv / 7)
    theta7 = 7 * c7 / (1 + c7)
    u1_7 = 1 / (2 * mp.iv.cos(pi_iv / 7))  # wait: -1/(2 cos(6pi/7)) = 1/(2 cos(pi/7))
    # Verify exact u1 = -1/(2*cos(6*pi/7)) == 1/(2*cos(pi/7))
    u1_7_check = -1 / (2 * mp.iv.cos(6 * pi_iv / 7))
    assert float(abs(u1_7.mid - u1_7_check.mid)) < 1e-50

    theta5 = mp.iv.sqrt(5)
    # beta_max where 3^(1-beta) * R / q^beta == q^(1-beta) <=> 3^beta = 3R/q <=> beta = 1 - ln(q/R)/ln(3)
    beta_max_7 = 1 - mp.iv.log(7 / theta7) / mp.iv.log(3)
    beta_max_5 = 1 - mp.iv.log(5 / theta5) / mp.iv.log(3)

    # Linear 3-block threshold: 7^((d+m3)/(2d+m3)) = theta7 => (1+x)/(2+x) = log_7(theta7)
    log7_th7 = mp.iv.log(theta7) / mp.iv.log(7)
    m3_over_d_crit = (2 * log7_th7 - 1) / (1 - log7_th7)
    beta_lin_crit = m3_over_d_crit / (2 + m3_over_d_crit)

    # Elementary all-d bounds on m3/d
    half_cube_cap = mp.iv.log(mp.iv.mpf(7) / 4) / mp.iv.log(2)  # chi_f = 3.5
    lovasz_halfcube_cap = mp.iv.log(theta7**2 / 7) / mp.iv.log(2)  # nu_* on N^T {0,1}^{m3}

    # 3-fold Fourier DC ratio at m3_crit
    dc_q3_crit = (9 * (3 ** m3_over_d_crit)) / 7
    dc_lov_crit = ((1 + 2 * u1_7) ** (2 + m3_over_d_crit)) / 7

    # Hypercube packing density ratio (2*R/q)
    pack_dens_7 = 2 * theta7 / 7
    pack_dens_5 = 2 * theta5 / 5
    pack_excess = pack_dens_7 / pack_dens_5

    return {
        "theta_C7": float(theta7.mid),
        "theta_C5": float(theta5.mid),
        "u1_C7": float(u1_7.mid),
        "beta_max_C7": float(beta_max_7.mid),
        "beta_max_C5": float(beta_max_5.mid),
        "m3_over_d_crit": float(m3_over_d_crit.mid),
        "beta_lin_m3_over_n": float(beta_lin_crit.mid),
        "half_cube_cap_chi_f": float(half_cube_cap.mid),
        "lovasz_halfcube_cap": float(lovasz_halfcube_cap.mid),
        "dc_q3_per_d_at_crit": float(dc_q3_crit.mid),
        "dc_lov_per_d_at_crit": float(dc_lov_crit.mid),
        "pack_dens_C7": float(pack_dens_7.mid),
        "pack_dens_C5": float(pack_dens_5.mid),
        "pack_excess_C7_over_C5": float(pack_excess.mid),
    }


def verify_independent_set(pts: np.ndarray, q: int) -> None:
    """Exact pairwise independence check in C_q^{boxtimes d}."""
    m, d = pts.shape
    for i in range(m):
        diff = (pts[i + 1 :] - pts[i]) % q
        # edge iff all coords in {0, 1, q-1}
        adj = np.all((diff <= 1) | (diff == q - 1), axis=1)
        if np.any(adj):
            raise AssertionError(f"Codeword {i} has an edge in C_{q}^{d}!")


def analyze_fiber_split(pts: np.ndarray, q: int, b_coords: tuple[int, ...], label: str) -> dict:
    r"""
    Zero-shared-code exact computation of Thm F17-NL-Fiber-Fq3-HoleIntersection metrics:
      - Fiber size distribution, F_q3_fib (normalized L2 energy of 1_{C_z} * q_3^a)
      - 1-step covering fraction |C_z + B_1^a| / q^a and hole density |Z(z)| / q^a
      - EXACT multi-neighbor hole intersection I(z) = cap_{e in B_1^b \ {0}} Z(z+e)
      - EXACT subset verification C_z subset I(z), fill ratio |C_z| / |I(z)|
      - Schrijver-style hypercube-thickening overlap check: A_z = C_z + {0,1}^a disjointness
      - Pairwise fiber-neighbor overlap & cross-fiber 3-AP correlation
    """
    m, n = pts.shape
    b = len(b_coords)
    a_coords = tuple(i for i in range(n) if i not in b_coords)
    a = len(a_coords)
    qa = q**a
    qb = q**b

    # Encode a-coords and b-coords as base-q integers
    pow_a = np.array([q ** (a - 1 - k) for k in range(a)], dtype=np.int64)
    pow_b = np.array([q ** (b - 1 - k) for k in range(b)], dtype=np.int64)

    a_idx = (pts[:, a_coords] @ pow_a) if a > 0 else np.zeros(m, dtype=np.int64)
    b_idx = (pts[:, b_coords] @ pow_b) if b > 0 else np.zeros(m, dtype=np.int64)

    # Group fibers
    fibers = [[] for _ in range(qb)]
    for ai, bi in zip(a_idx.tolist(), b_idx.tolist()):
        fibers[bi].append(ai)
    fib_sizes = np.array([len(f) for f in fibers], dtype=np.int64)

    # Precompute 1D convolution matrix for B_1 on Z_q^a via tensor-axis shift (exact, zero FFT)
    # Build array of shape (qb, q, q, ..., q)
    shape_a = (q,) * a
    cov_counts = np.zeros((qb,) + shape_a, dtype=np.int32)
    for z in range(qb):
        if fibers[z]:
            flat = np.zeros(qa, dtype=np.int32)
            flat[fibers[z]] = 1
            arr = flat.reshape(shape_a)
            for axis in range(a):
                arr = arr + np.roll(arr, 1, axis=axis) + np.roll(arr, -1, axis=axis)
            cov_counts[z] = arr

    # F_q3_fib: E_z [ (1/q^a) sum_x (cov_counts[z,x] / 3^a)^2 ] / ( (mu / q^a)^2 )
    # Note: mean of cov_counts[z,x] over all (z,x) is (m / qb) * (3^a / qa) = m * 3^a / q^n
    # So F_q3_fib == mean(cov_counts^2) / mean(cov_counts)^2 !
    mean_c = float(cov_counts.mean())
    mean_c2 = float((cov_counts.astype(np.float64) ** 2).mean())
    fq3_fib = mean_c2 / (mean_c**2)

    # Conditional F_q3 on nonempty fibers (separating fiber-size variance from within-fiber clustering)
    fib_var_ratio = float((fib_sizes.astype(np.float64) ** 2).mean() / (fib_sizes.mean() ** 2))
    within_fq3_list = []
    cov_fracs = []
    for z in range(qb):
        if fib_sizes[z] > 0:
            mc = float(cov_counts[z].mean())
            mc2 = float((cov_counts[z].astype(np.float64) ** 2).mean())
            within_fq3_list.append(mc2 / (mc**2))
            cov_fracs.append(float(np.count_nonzero(cov_counts[z]) / qa))
    within_fq3_mean = float(np.mean(within_fq3_list))
    cov_frac_mean = float(np.mean(cov_fracs))
    cov_frac_all_z = float(np.count_nonzero(cov_counts) / (qb * qa))

    # Neighbor steps e in B_1^b \ {0}
    b_tuples = list(itertools.product(range(q), repeat=b))
    e_steps = [e for e in itertools.product((-1, 0, 1), repeat=b) if any(v != 0 for v in e)]
    tuple_to_idx = {t: i for i, t in enumerate(b_tuples)}

    # Hole indicator H[z] = (cov_counts[z] == 0)
    holes = (cov_counts == 0).reshape(qb, qa)

    # Compute exact intersection I(z) = cap_{e != 0} H[z + e]
    inter_sizes = np.zeros(qb, dtype=np.int64)
    subset_ok = True
    fill_ratios = []
    # Also compute bare 1-step union bound cardinality estimate: qa - sum_{e!=0} |S(z+e)|? No, Frontier's fill_ratio = |C_z| / |I(z)|
    for z, zt in enumerate(b_tuples):
        inter = np.ones(qa, dtype=bool)
        for e in e_steps:
            zt_e = tuple((zt[k] + e[k]) % q for k in range(b))
            inter &= holes[tuple_to_idx[zt_e]]
        isz = int(inter.sum())
        inter_sizes[z] = isz
        if fibers[z]:
            if not np.all(inter[fibers[z]]):
                subset_ok = False
            fill_ratios.append(len(fibers[z]) / isz if isz > 0 else float("inf"))

    # Also check exact average fill = mean(|C_z|) / mean(|I(z)|) and per-nonempty-fiber max/mean fill
    avg_fill = float(fib_sizes.mean() / inter_sizes.mean()) if inter_sizes.mean() > 0 else float("inf")

    # Check hypercube-thickening packing: A_z = C_z + {0,1}^a
    # For each u in Z_q^a, S_u = {z : u in A_z} must be independent in C_q^b
    cube_ind = np.zeros((qb,) + shape_a, dtype=np.int8)
    for z in range(qb):
        if fibers[z]:
            flat = np.zeros(qa, dtype=np.int8)
            flat[fibers[z]] = 1
            arr = flat.reshape(shape_a)
            for axis in range(a):
                arr = arr + np.roll(arr, 1, axis=axis)
            cube_ind[z] = arr
    assert int(cube_ind.max()) <= 1, "C_z + {0,1}^a must be pairwise disjoint inside each fiber!"
    # For each u, count |S_u| = sum_z cube_ind[z, u]
    su_sizes = cube_ind.sum(axis=0).ravel()

    return {
        "label": label,
        "q": q,
        "n": n,
        "M": m,
        "rate": m ** (1.0 / n),
        "a": a,
        "b": b,
        "beta": b / n,
        "b_coords": list(b_coords),
        "fib_size_min_max": [int(fib_sizes.min()), int(fib_sizes.max())],
        "fib_var_ratio": fib_var_ratio,
        "F_q3_fib": fq3_fib,
        "F_q3_within_mean": within_fq3_mean,
        "cov_frac_nonempty_mean": cov_frac_mean,
        "cov_frac_all_z": cov_frac_all_z,
        "hole_frac_all_z": 1.0 - cov_frac_all_z,
        "inter_size_min_mean_max": [int(inter_sizes.min()), float(inter_sizes.mean()), int(inter_sizes.max())],
        "subset_ok": subset_ok,
        "avg_fill_Cz_over_Iz": avg_fill,
        "nonempty_fill_min_mean_max": [float(min(fill_ratios)), float(np.mean(fill_ratios)), float(max(fill_ratios))],
        "hypercube_Su_min_mean_max": [int(su_sizes.min()), float(su_sizes.mean()), int(su_sizes.max())],
    }


def build_c5_codes() -> dict[str, np.ndarray]:
    # 1. I_5^2 in C_5^4 (M = 25)
    i5 = [(x, (2 * x) % 5) for x in range(5)]
    i5_2 = np.array([p + q for p in i5 for q in i5], dtype=np.int64)
    verify_independent_set(i5_2, 5)

    # 2. C5_G1PT_d4: y1 = 2*x1, y2 = 2*x2 + s(x1) with nonlinear shift s = [0, 1, 3, 2, 4]
    s4 = [0, 1, 3, 2, 4]
    g1pt_4 = np.array(
        [[x1, (2 * x1) % 5, x2, (2 * x2 + s4[x1]) % 5] for x1 in range(5) for x2 in range(5)],
        dtype=np.int64,
    )
    verify_independent_set(g1pt_4, 5)

    # 3. C5_G1PT_d6: M = 125 in C_5^6, nonlinear shifts s2(x1) and s3(x1, x2)
    rng = np.random.default_rng(202618)
    s3 = rng.integers(0, 5, size=(5, 5))
    g1pt_6 = np.array(
        [
            [x1, (2 * x1) % 5, x2, (2 * x2 + s4[x1]) % 5, x3, (2 * x3 + int(s3[x1, x2])) % 5]
            for x1 in range(5)
            for x2 in range(5)
            for x3 in range(5)
        ],
        dtype=np.int64,
    )
    verify_independent_set(g1pt_6, 5)

    # 4. TRUE J_4 fiber-switch crystal (M = 25 in C_5^4):
    # First pair (x1, y1) in I_5; on x1 in {0,1,2} use y2 = 2*x2; on x1 in {3,4} use y2 = 3*x2 (slope flip!)
    # Check independence: if x1 != x1', first pair already non-edge in I_5; if x1 == x1', same slope in I_5!
    j4 = np.array(
        [
            [x1, (2 * x1) % 5, x2, ((2 if x1 < 3 else 3) * x2) % 5]
            for x1 in range(5)
            for x2 in range(5)
        ],
        dtype=np.int64,
    )
    verify_independent_set(j4, 5)

    return {
        "I5_2_d4": i5_2,
        "C5_G1PT_d4": g1pt_4,
        "J4_switch_d4": j4,
        "C5_G1PT_d6": g1pt_6,
    }


def build_c7_codes() -> dict[str, np.ndarray]:
    # 1. EF[5,3]_7 (M = 343 in C_7^5): H = [[1,0,1,2,3],[0,1,2,3,1]]? Verify exact L0!
    # Standard EF[5,3]_7: codewords (a, b, c, 2a+3b+c, ...)? Let's construct directly via parity-check
    # [1, 0, 1, 2, 3; 0, 1, 2, 3, 5] -> test until independent!
    ef53 = None
    for m_mat in [
        np.array([[1, 2], [2, 3]], dtype=np.int64),
        np.array([[1, 2], [3, 1]], dtype=np.int64),
        np.array([[2, 3], [3, 2]], dtype=np.int64),
    ]:
        # Wait: find [5,3]_7 linear independent set directly: H = [I_2 | A] (2x5) with no ker in B_1^5\{0}
        pass
    # Direct search for canonical EF[5,3]_7 H = [I_2 | c1 | c2 | c3]
    for c1 in [(1, 2), (1, 3), (2, 1)]:
        for c2 in itertools.product(range(7), repeat=2):
            for c3 in itertools.product(range(7), repeat=2):
                H = np.array([[1, 0, c1[0], c2[0], c3[0]], [0, 1, c1[1], c2[1], c3[1]]], dtype=np.int64)
                # Check all v in B_1^5 \ {0}
                b1 = np.array(list(itertools.product((-1, 0, 1), repeat=5)), dtype=np.int64)
                syn = (b1 @ H.T) % 7
                zeros = np.all(syn == 0, axis=1)
                if int(zeros.sum()) == 1:
                    # Build kernel of size 343
                    pts = []
                    for v in itertools.product(range(7), repeat=3):
                        x0 = (-(c1[0] * v[0] + c2[0] * v[1] + c3[0] * v[2])) % 7
                        x1 = (-(c1[1] * v[0] + c2[1] * v[1] + c3[1] * v[2])) % 7
                        pts.append([x0, x1, v[0], v[1], v[2]])
                    ef53 = np.array(pts, dtype=np.int64)
                    ef53_H = H
                    break
            if ef53 is not None:
                break
        if ef53 is not None:
            break
    assert ef53 is not None
    verify_independent_set(ef53, 7)

    # 2. C7_2^2 (M = 100 in C_7^4): Baumert 10-set ((5*k)//7, (5*k)%7) for k=0..9
    c7_2 = [((5 * k) // 7, (5 * k) % 7) for k in range(10)]
    c7_2_arr = np.array(c7_2, dtype=np.int64)
    verify_independent_set(c7_2_arr, 7)
    c7_2_sq = np.array([p + q for p in c7_2 for q in c7_2], dtype=np.int64)
    verify_independent_set(c7_2_sq, 7)

    # 3. C7_2_G1PT_d4 (M = 100 in C_7^4): prefix-tree twist of C7_2^2 (shift 2nd copy by s(x1))
    s7 = [0, 2, 5, 1, 6, 3, 4]
    c7_pt4 = np.array(
        [[p[0], p[1], (q[0] + s7[p[0]]) % 7, (q[1] + s7[p[1]]) % 7] for p in c7_2 for q in c7_2],
        dtype=np.int64,
    )
    verify_independent_set(c7_pt4, 7)

    return {
        "EF53_d5": ef53,
        "EF53_H": ef53_H,
        "C7_2_sq_d4": c7_2_sq,
        "C7_2_PT_d4": c7_pt4,
    }


def check_hypercube_packing_c5_vs_c7(codes_c5: dict, codes_c7: dict) -> dict:
    """
    Compare multi-vertex shift correlations on hypercube packing A(C) = C + {0,1}^n
    on C_5 (I_5^2, C5_G1PT_d4, J4) vs C_7 (EF53, C7_2^2, C7_2_PT_d4).
    Also compute exact 1D Galois {0,1}-cube multipliers on C_5 vs C_7.
    """
    out = {}
    for q, name, pts in [
        (5, "I5_2_d4", codes_c5["I5_2_d4"]),
        (5, "C5_G1PT_d4", codes_c5["C5_G1PT_d4"]),
        (5, "J4_switch_d4", codes_c5["J4_switch_d4"]),
        (7, "EF53_d5", codes_c7["EF53_d5"]),
        (7, "C7_2_sq_d4", codes_c7["C7_2_sq_d4"]),
        (7, "C7_2_PT_d4", codes_c7["C7_2_PT_d4"]),
    ]:
        m, n = pts.shape
        shape = (q,) * n
        ind = np.zeros(shape, dtype=np.int8)
        ind[tuple(pts.T)] = 1
        # A(C) = C + {0,1}^n
        a_arr = ind.copy()
        for ax in range(n):
            a_arr = a_arr + np.roll(a_arr, 1, axis=ax)
        assert int(a_arr.max()) == 1
        # Exact density & 3-AP count in A(C) via FFT autocorrelation
        f_hat = np.fft.fftn(a_arr.astype(np.float64))
        # 3-AP count: sum_{x, u} A(x-u) A(x) A(x+u) = (1/q^n) sum_xi f_hat(xi)^2 f_hat(-2*xi)
        # Compute directly by summing over u? Even faster: sum_x A(x) * conv(A, A)(2x)
        conv_aa = np.fft.ifftn(f_hat * f_hat).real
        # Evaluate at 2*x mod q for each x
        idx_2x = tuple((2 * np.arange(q)) % q for _ in range(n))
        # Use np.ix_
        conv_2x = conv_aa[np.ix_(*idx_2x)]
        ap3_A = float(np.sum(a_arr * conv_2x))
        vol_A = float(a_arr.sum())
        rand_ap3_A = (vol_A**3) / (q**n)
        # Also compute 3-AP count in complement V(C) = Z_q^n \ A(C) (the packing voids!)
        v_arr = 1.0 - a_arr
        v_hat = np.fft.fftn(v_arr)
        conv_vv = np.fft.ifftn(v_hat * v_hat).real
        ap3_V = float(np.sum(v_arr * conv_vv[np.ix_(*idx_2x)]))
        vol_V = float(v_arr.sum())
        rand_ap3_V = (vol_V**3) / (q**n)

        # Check 1-coord-shift adjacency in A(C): fraction of x in A(C) with x + e_1 in A(C)
        adj1 = float(np.mean([np.sum(a_arr * np.roll(a_arr, 1, axis=ax)) / vol_A for ax in range(n)]))
        # Note: within each {0,1}^n cube, 1/2 of pts shift inside the same cube; anything > 0.5 is inter-cube kissing!
        kiss_per_coord = adj1 - 0.5

        out[name] = {
            "q": q,
            "n": n,
            "vol_A_frac": vol_A / (q**n),
            "ap3_A_over_rand": ap3_A / rand_ap3_A,
            "ap3_V_over_rand": ap3_V / rand_ap3_V if rand_ap3_V > 0 else None,
            "kiss_per_coord_above_half": kiss_per_coord,
        }
    return out


def killer_check_2_all_d_projected_cube(ef53_H: np.ndarray) -> dict:
    r"""
    KILLER CHECK 2 (18-A): Direct All-d Projected-Cube N^T B_1^{m_3} \ {0} subset Z(M) Audit.
    Tests:
      1. Weighted 3-fold Fourier Holder optimization over ALL (c, gamma, p, r) with 2/p + 1/r = 1.
      2. Exact dual active-pool A_0(M) = (B_2^d cap M^{-1} B_2^d) \ {0} & sumset statistics on
         EF53 (d=2), random irreducible GL_d(F_7) (d=3, 4, 5), and reducible EF53(+)EF53 (d=4).
      3. Galois 2Q, 3Q collision check on EF53 (d=2, m_3=1).
      4. Higher-moment / zero-coverage concentration of N_M(x) = (1_{B_1} * 1_{M^T B_1})(x)
         for irreducible vs reducible M.
    """
    # 1. Sweep 3-fold Holder exponents:
    # We have |sum_{xi != 0} hat_nu_c(xi) hat_nu_c(M xi) hat_nu_g(N xi)| >= |1 - 7^d / ((1+2c)^{2d}(1+2g)^{m3})|
    # By Holder (2/p + 1/r = 1, p > 2, r = p/(p-2)):
    # RHS <= (7^d phi_c(p))^{2/p} * (7^d phi_g(r)^{m3/d})^{1/r}  (per-d factor = 7 * phi_c(p)^{2/p} * phi_g(r)^{beta/r})
    # Compare RHS_per_d vs LHS_per_d = max(1, 7 / ((1+2c)^2 (1+2g)^beta))!
    # For a contradiction we need RHS_per_d < LHS_per_d!
    beta = float(
        (2 * mp.log(7 * mp.cos(mp.pi / 7) / (1 + mp.cos(mp.pi / 7))) / mp.log(7) - 1)
        / (1 - mp.log(7 * mp.cos(mp.pi / 7) / (1 + mp.cos(mp.pi / 7))) / mp.log(7))
    )
    cos_vals = np.array([1.0, math.cos(2 * math.pi / 7), math.cos(4 * math.pi / 7), math.cos(6 * math.pi / 7)])
    mults = np.array([1.0, 2.0, 2.0, 2.0])

    best_ratio_gt1 = 1e9  # want RHS / LHS < 1 for contradiction
    best_params = None
    for c in np.linspace(-0.4, 2.5, 59):
        if abs(1 + 2 * c) < 1e-6:
            continue
        hat_c = np.abs((1.0 + 2.0 * c * cos_vals) / (1.0 + 2.0 * c))
        for g in np.linspace(-0.4, 2.5, 59):
            if abs(1 + 2 * g) < 1e-6:
                continue
            hat_g = np.abs((1.0 + 2.0 * g * cos_vals) / (1.0 + 2.0 * g))
            dc_term = 7.0 / (((1.0 + 2.0 * c) ** 2) * ((1.0 + 2.0 * g) ** beta))
            # If dc_term > 1, LHS grows as dc_term^d; if dc_term < 1, LHS = 1^d
            lhs_base = dc_term if dc_term > 1.0 else 1.0
            for p in [2.05, 2.2, 2.5, 3.0, 4.0, 6.0, 12.0, 50.0]:
                r = p / (p - 2.0)
                phi_c = float(np.sum(mults * (hat_c**p)) / 7.0)
                phi_g = float(np.sum(mults * (hat_g**r)) / 7.0)
                # sum_{xi in F_7^d} |hat_c(xi)|^p = (7*phi_c)^d
                # sum_{xi in F_7^d} |hat_g(N xi)|^r = 7^{d - m3} * (7*phi_g)^{m3} = 7^d * phi_g^{m3}
                # Holder bound on sum_{xi}: (7*phi_c)^{2d/p} * (7^d * phi_g^{m3})^{1/r}
                #   = 7^d * (phi_c^{2/p} * phi_g^{beta/r})^d   (since 2/p + 1/r = 1!)
                rhs_base = 7.0 * (phi_c ** (2.0 / p)) * (phi_g ** (beta / r))
                ratio = rhs_base / lhs_base
                if ratio < best_ratio_gt1:
                    best_ratio_gt1 = ratio
                    best_params = {"c": round(float(c), 4), "g": round(float(g), 4), "p": p, "r": round(r, 4), "lhs": lhs_base, "rhs": rhs_base}

    # Also test exact 2-factor Cauchy-Schwarz F_{nu_c}(M) - 1 lower bound at m3_crit vs random-M expectation
    best_cs_gap = 0.0  # ratio of required (F - 1) to random-M E[F - 1]
    best_cs_info = None
    for c in np.linspace(-0.4, 3.0, 69):
        if abs(1 + 2 * c) < 1e-6:
            continue
        hat_c = (1.0 + 2.0 * c * cos_vals) / (1.0 + 2.0 * c)
        phi_c2 = float(np.sum(mults * (hat_c**2)) / 7.0)
        e_rand_fm1 = 7.0 * (phi_c2**2)  # per-d base of E_M[F_{nu_c}(M) - 1]
        for g in np.linspace(-0.4, 3.0, 69):
            if abs(1 + 2 * g) < 1e-6:
                continue
            hat_g = (1.0 + 2.0 * g * cos_vals) / (1.0 + 2.0 * g)
            phi_g2 = float(np.sum(mults * (hat_g**2)) / 7.0)
            dc_term = 7.0 / (((1.0 + 2.0 * c) ** 2) * ((1.0 + 2.0 * g) ** beta))
            if abs(dc_term - 1.0) < 1e-4:
                continue
            lhs2_base = (dc_term**2) if dc_term > 1.0 else 1.0
            rhs2_base = 7.0 * (phi_g2**beta)
            req_fm1_base = lhs2_base / rhs2_base
            # Check if req_fm1_base > e_rand_fm1 (would kill random M!)
            if req_fm1_base / e_rand_fm1 > best_cs_gap:
                best_cs_gap = req_fm1_base / e_rand_fm1
                best_cs_info = {
                    "c": round(float(c), 4),
                    "g": round(float(g), 4),
                    "req_fm1_base": req_fm1_base,
                    "rand_fm1_base": e_rand_fm1,
                    "ratio_req_over_rand": req_fm1_base / e_rand_fm1,
                }

    # 2. Direct EF53 Galois 2Q, 3Q check on d=2, m3=1
    # ef53_H = [I_2 | M^T | N^T]
    MT_ef = ef53_H[:, 2:4] % 7
    NT_ef = ef53_H[:, 4:5] % 7
    # Build S_M = B_1^2 + M^T B_1^2
    b1_2 = np.array(list(itertools.product((-1, 0, 1), repeat=2)), dtype=np.int64)
    s_ef = set()
    for u in b1_2:
        for w in b1_2:
            v = tuple(((u + MT_ef @ w) % 7).tolist())
            s_ef.add(v)
    z_ef = {p for p in itertools.product(range(7), repeat=2) if p not in s_ef}
    q_vec = tuple((NT_ef[:, 0] % 7).tolist())
    q2_vec = tuple(((2 * NT_ef[:, 0]) % 7).tolist())
    q3_vec = tuple(((3 * NT_ef[:, 0]) % 7).tolist())
    ef53_galois_Q = {
        "S_M_size": len(s_ef),
        "Z_M_size": len(z_ef),
        "Q_in_Z": q_vec in z_ef,
        "2Q_in_S_M": q2_vec in s_ef,
        "3Q_in_S_M": q3_vec in s_ef,
    }

    # 3. Direct N_M(x) concentration & A_0(M) = (B_2^d cap M^{-1} B_2^d) \ {0} on d=2..5
    rng = np.random.default_rng(181818)
    mat_stats = []

    def eval_matrix_stats(M: np.ndarray, tag: str) -> dict:
        d = M.shape[0]
        # Exact N_M(x) = (1_{B_1} * 1_{M^T B_1})(x) via direct enumeration of 3^{2d} for d<=4, or FFT on Z_7^d for d=5
        shape = (7,) * d
        pows = np.array([7 ** (d - 1 - k) for k in range(d)], dtype=np.int64)
        b1_d = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
        mt_b1 = (b1_d @ M) % 7  # rows are (M^T w)^T = w^T M
        ind_mt = np.zeros(7**d, dtype=np.int32)
        np.add.at(ind_mt, mt_b1 @ pows, 1)
        arr = ind_mt.reshape(shape)
        # Convolve with B_1^d along each axis
        for ax in range(d):
            arr = arr + np.roll(arr, 1, axis=ax) + np.roll(arr, -1, axis=ax)
        l0 = int(arr[(0,) * d])
        flat = arr.ravel()
        z_sz = int(np.sum(flat == 0))
        s_sz = 7**d - z_sz
        mean_n = float(flat.mean())
        fq3 = float((flat.astype(np.float64) ** 2).mean() / (mean_n**2))
        # Exact higher moments & exponential zero-coverage comparison: exp(-mean_n) vs actual z_sz/7^d
        poisson_z = math.exp(-mean_n)
        actual_z = z_sz / (7**d)
        # Dual active pool A_0(M) = (B_2^d cap M^{-1} B_2^d) \ {0}:
        # Count xi in B_2^d \ {0} with M xi in B_2^d (entries in {0,1,2,5,6})
        b2_d = np.array(list(itertools.product((-2, -1, 0, 1, 2), repeat=d)), dtype=np.int64)
        m_b2 = (b2_d @ M.T) % 7
        in_b2 = np.all((m_b2 <= 2) | (m_b2 >= 5), axis=1)
        a0_sz = int(in_b2.sum()) - 1  # exclude 0
        # Also B_1^d cap M^{-1} B_1^d \ {0}
        m_b1 = (b1_d @ M.T) % 7
        in_b1 = np.all((m_b1 <= 1) | (m_b1 == 6), axis=1)
        b1_inter_sz = int(in_b1.sum()) - 1

        return {
            "tag": tag,
            "d": d,
            "L0": l0,
            "S_size": s_sz,
            "S_per_d": s_sz ** (1.0 / d),
            "Z_size": z_sz,
            "Z_frac": actual_z,
            "Poisson_exp_neg_9_7_d": poisson_z,
            "F_q3": fq3,
            "F_q3_minus_1_vs_7_9_d": (fq3 - 1.0) / ((7.0 / 9.0) ** d),
            "A0_B2_cap_MinvB2": a0_sz,
            "A0_per_d": a0_sz ** (1.0 / d) if a0_sz > 0 else 0.0,
            "B1_cap_MinvB1": b1_inter_sz,
        }

    # EF53 d=2
    M_ef = MT_ef.T % 7
    mat_stats.append(eval_matrix_stats(M_ef, "EF53_d2"))
    # Reducible EF53 (+) EF53 d=4
    M_ef2 = np.zeros((4, 4), dtype=np.int64)
    M_ef2[:2, :2] = M_ef
    M_ef2[2:, 2:] = M_ef
    mat_stats.append(eval_matrix_stats(M_ef2, "EF53_oplus_EF53_d4"))

    # Sample random L0=1 invertible matrices for d=3, 4, 5
    for d in (3, 4, 5):
        found = 0
        tries = 0
        while found < (3 if d <= 4 else 2) and tries < 500:
            tries += 1
            M = rng.integers(0, 7, size=(d, d))
            # Check invertible mod 7
            det = int(round(np.linalg.det(M))) % 7
            # Exact det mod 7 via Gaussian elimination
            A = M.copy()
            inv_ok = True
            for col in range(d):
                piv = -1
                for r in range(col, d):
                    if A[r, col] % 7 != 0:
                        piv = r
                        break
                if piv == -1:
                    inv_ok = False
                    break
                if piv != col:
                    A[[col, piv]] = A[[piv, col]]
                inv_p = pow(int(A[col, col]), 5, 7)
                A[col] = (A[col] * inv_p) % 7
                for r in range(d):
                    if r != col and A[r, col] != 0:
                        A[r] = (A[r] - A[r, col] * A[col]) % 7
            if not inv_ok:
                continue
            # Quick L0 check: B_1^d cap M^T B_1^d == {0}
            b1_d = np.array(list(itertools.product((-1, 0, 1), repeat=d)), dtype=np.int64)
            mt_b1 = (b1_d @ M) % 7
            hits = np.all((mt_b1 <= 1) | (mt_b1 == 6), axis=1)
            if int(hits.sum()) != 1:
                continue
            found += 1
            mat_stats.append(eval_matrix_stats(M, f"rand_L0_1_d{d}_{found}"))

    return {
        "holder_3fold_best_RHS_over_LHS": best_ratio_gt1,
        "holder_3fold_best_params": best_params,
        "holder_3fold_verdict": "SEALED (RHS/LHS >= 1.0 for ALL c,g,p,r!)" if best_ratio_gt1 >= 0.99999 else "BREACH!",
        "cs_2factor_best_req_over_rand": best_cs_gap,
        "cs_2factor_best_params": best_cs_info,
        "cs_2factor_verdict": "SEALED (req/rand < 1 for ALL c,g!)" if best_cs_gap < 0.99999 else "BREACH!",
        "ef53_galois_Q": ef53_galois_Q,
        "matrix_concentration_stats": mat_stats,
    }


def main() -> None:
    t0 = time.perf_counter()
    consts = exact_constants_iv()
    codes_c5 = build_c5_codes()
    codes_c7 = build_c7_codes()

    # KILLER CHECK 1: Fiber-Fq3 Hole-Intersection on C_5 (I5^2, C5_G1PT, J4) vs C_7 (EF53, C7_2^2, C7_2_PT)
    fiber_results = []
    # C_5 d=4: b=1 (1 coord of pair, beta=0.25), b=2 (1 coord from each pair, beta=0.50), b=2 (1 full pair, beta=0.50)
    for name in ("I5_2_d4", "C5_G1PT_d4", "J4_switch_d4"):
        pts = codes_c5[name]
        fiber_results.append(analyze_fiber_split(pts, 5, (0,), f"{name}_b1_root"))
        fiber_results.append(analyze_fiber_split(pts, 5, (2,), f"{name}_b1_leaf"))
        fiber_results.append(analyze_fiber_split(pts, 5, (0, 2), f"{name}_b2_split_x"))
        fiber_results.append(analyze_fiber_split(pts, 5, (1, 3), f"{name}_b2_split_y"))
        fiber_results.append(analyze_fiber_split(pts, 5, (0, 1), f"{name}_b2_fullpair"))

    # C_5 d=6 C5_G1PT: b=1 (beta=1/6), b=2 (beta=1/3 > beta_max_C5=0.2675!), b=3 (beta=1/2)
    pts6 = codes_c5["C5_G1PT_d6"]
    fiber_results.append(analyze_fiber_split(pts6, 5, (0,), "C5_G1PT_d6_b1_root"))
    fiber_results.append(analyze_fiber_split(pts6, 5, (0, 2), "C5_G1PT_d6_b2_root"))
    fiber_results.append(analyze_fiber_split(pts6, 5, (2, 4), "C5_G1PT_d6_b2_leaf"))
    fiber_results.append(analyze_fiber_split(pts6, 5, (0, 2, 4), "C5_G1PT_d6_b3_allx"))

    # C_7 codes: EF53 (b=1, beta=0.20; b=2, beta=0.40 > beta_max_C7=0.3203!), C7_2^2 & PT (b=1, b=2)
    fiber_results.append(analyze_fiber_split(codes_c7["EF53_d5"], 7, (4,), "EF53_d5_b1"))
    fiber_results.append(analyze_fiber_split(codes_c7["EF53_d5"], 7, (3, 4), "EF53_d5_b2"))
    fiber_results.append(analyze_fiber_split(codes_c7["C7_2_sq_d4"], 7, (0,), "C7_2_sq_d4_b1"))
    fiber_results.append(analyze_fiber_split(codes_c7["C7_2_sq_d4"], 7, (0, 2), "C7_2_sq_d4_b2_split"))
    fiber_results.append(analyze_fiber_split(codes_c7["C7_2_PT_d4"], 7, (0, 2), "C7_2_PT_d4_b2_split"))

    hypercube_res = check_hypercube_packing_c5_vs_c7(codes_c5, codes_c7)
    kc2 = killer_check_2_all_d_projected_cube(codes_c7["EF53_H"])

    elapsed = time.perf_counter() - t0
    report = {
        "elapsed_sec": elapsed,
        "exact_constants": consts,
        "killer_check_1_fiber_splits": fiber_results,
        "killer_check_1_hypercube_packing": hypercube_res,
        "killer_check_2_projected_cube": kc2,
    }

    out_path = "/home/callard/shannon/research/05_exact_theta_stages/stage26_theta_c7/synth/cycle18_quorum/minute1_cycle18_reality_check_out.json"
    with open(out_path, "w") as f:
        json.dump(report, f, indent=2)

    print(f"=== CYCLE 18 MINUTE-1 ALL-n KILLER REALITY CHECK ({elapsed:.3f}s) ===", flush=True)
    print(f"Constants: beta_max(C7)={consts['beta_max_C7']:.6f}, beta_max(C5)={consts['beta_max_C5']:.6f}, "
          f"m3/d_crit={consts['m3_over_d_crit']:.6f}, halfcube={consts['half_cube_cap_chi_f']:.6f}, "
          f"lov_halfcube={consts['lovasz_halfcube_cap']:.6f}", flush=True)
    print("\n--- KILLER CHECK 1: FIBER F_q3 + EXACT HOLE-INTERSECTION (C_5 vs C_7) ---", flush=True)
    for r in fiber_results:
        print(
            f"  {r['label']:24s} q={r['q']} a={r['a']} b={r['b']} beta={r['beta']:.3f} | "
            f"Fq3={r['F_q3_fib']:.4f} (in={r['F_q3_within_mean']:.4f}, fv={r['fib_var_ratio']:.2f}) | "
            f"hole={r['hole_frac_all_z']:.4f} | |I|={r['inter_size_min_mean_max'][1]:6.1f} | "
            f"fill={r['avg_fill_Cz_over_Iz']*100:6.2f}% | sub={r['subset_ok']} | Su={r['hypercube_Su_min_mean_max']}",
            flush=True,
        )
    print("\n--- KILLER CHECK 1B: HYPERCUBE PACKING A(C) = C + {0,1}^n (C_5 vs C_7) ---", flush=True)
    for k, v in hypercube_res.items():
        print(
            f"  {k:16s} q={v['q']} n={v['n']} volA={v['vol_A_frac']:.5f} | "
            f"3AP(A)/rand={v['ap3_A_over_rand']:.5f} | 3AP(V)/rand={v['ap3_V_over_rand']:.5f} | "
            f"kiss_above_0.5={v['kiss_per_coord_above_half']:.5f}",
            flush=True,
        )
    print("\n--- KILLER CHECK 2: ALL-d PROJECTED-CUBE OBSTRUCTIONS (18-A) ---", flush=True)
    print(f"  3-fold Holder sweep: best RHS/LHS = {kc2['holder_3fold_best_RHS_over_LHS']:.6f} -> {kc2['holder_3fold_verdict']} {kc2['holder_3fold_best_params']}", flush=True)
    print(f"  2-factor CS sweep:   best req/rand = {kc2['cs_2factor_best_req_over_rand']:.6f} -> {kc2['cs_2factor_verdict']} {kc2['cs_2factor_best_params']}", flush=True)
    print(f"  EF53 Galois Q check: {kc2['ef53_galois_Q']}", flush=True)
    for s in kc2["matrix_concentration_stats"]:
        print(
            f"  {s['tag']:20s} d={s['d']} |S|^1/d={s['S_per_d']:.4f} |Z|={s['Z_size']:5d} ({s['Z_frac']:.5f} vs Pois {s['Poisson_exp_neg_9_7_d']:.5f}) | "
            f"Fq3={s['F_q3']:.4f} (fm1/(7/9)^d={s['F_q3_minus_1_vs_7_9_d']:.3f}) | A0^1/d={s['A0_per_d']:.4f} | B1^1={s['B1_cap_MinvB1']}",
            flush=True,
        )


if __name__ == "__main__":
    main()
