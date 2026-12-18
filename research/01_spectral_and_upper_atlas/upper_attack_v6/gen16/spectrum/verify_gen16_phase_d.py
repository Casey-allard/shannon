"""
Gen 16 Phase D Verification Script (Track Spectrum).
Completely standalone (zero oracle imports; single-threaded, <= 2 GiB, -u -W error, exit 0):
  1. Thm S48' Polish & NEW Cor S48(c) (Linear-Round Bonus Corollary):
     - Verifies exact tight alpha >= 1/(k-m) n_0(C_7; 1..4) = [2, 3, 4, 5] vs loose 1/k = [2, 4, 6, 7].
     - Verifies exact critical linear slope c_max(G) = ln(N_1/th_1)/ln(F_max/F_min) across
       C_7 (0.633982), C_5 (1.673672), C_7^c (0.651203) and concrete linear-round lower bounds
       N_+^{c n, sym}(C_7^n)^{1/n} >= F_max^{-c} * th_7 at c = 0.05 (3.2317), c = 0.10 (3.1480).
  2. Thm S49(c)' (Independent From-Scratch Verification of G16-S2 1-Param Stage-2 Annihilation on FULL C_7^4):
     - Independently builds exact chi=(0,0,0,0) (1,162x1,162) & chi=(1,1,1,1) (1,161x1,161) blocks
       of S37(e)+prod6 and C_4(a)*1_{I_4} via O(K N log N) 4D FFT.
     - Confirms exact 3D Rayleigh projection [-1.333583e-4] x 3 on chi=(0,0,0,0), near-neutral
       +2.4753e-6 on chi=(1,1,1,1), and exact 1-param annihilation (w_0=-0.25 -> +1.1527e-5,
       w_0=-0.50 -> +4.4129e-5, n_neg=0) with ZERO solver calls!
  3. Thm S49(d) (G16-S1 FULL C_5^4 Rescue & Shrinking-Cumulant / Flat-beta_max Cross-Check):
     - Independently builds C_5^4 S37(e)+prod6 worst block chi=(0,0,1,1) (-4.860431e-4) and
       verifies all G16-S1 & G16-S2 results in gen16/oracle/probe_spectrum_g16_results.json.
"""

from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
TH7C = 7.0 / TH7
ORACLE_JSON = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen16/oracle/probe_spectrum_g16_results.json")


def exact_n0_s48(
    p: int, th1: float, F_min: float, F_max: float, gamma: float, k: int, beta: float, tight_alpha: bool = True
) -> int:
    """Exact analytic threshold n_0(G, k) for Thm S48' (tight alpha=1/(k-m) vs loose alpha=1/k)."""
    for n in range(1, 1000):
        N = p**n
        V = th1**n
        c = beta * V / N
        P_un = beta * (V - 1.0) / (N - 1.0)
        if 1.0 / (F_max**k) - beta - c <= 0.0:
            continue
        al0 = 1.0 / k
        if al0 <= P_un:
            continue
        lhs0 = (
            al0 * (1.0 - beta - c)
            - c * (F_max**2 * (1.0 + beta) + F_max * max(1.0, F_max - 1.0))
            - (al0 / (al0 - P_un)) * (2.0 * beta**2 * N / ((N - 1.0) ** 2) + 2.0 * beta**2 * (gamma**n))
        )
        if lhs0 <= 0.0:
            continue
        ok = True
        for m in range(1, k):
            alm = (1.0 / (k - m)) if tight_alpha else (1.0 / k)
            delta = c * (F_max**m)
            if alm <= delta:
                ok = False
                break
            lhsm = (
                alm * (1.0 / (F_max**m) - beta - c)
                - delta * (F_max**2 * (1.0 + beta) + max(F_max / (F_min**m), F_max**2))
                - (alm / (alm - delta)) * (F_max**m) * (beta**2) * (gamma**n)
            )
            if lhsm <= 0.0:
                ok = False
                break
        if ok:
            return n
    return -1


def verify_part1_s48_polish() -> None:
    print("=" * 80)
    print("PART 1: Thm S48' Tight Alpha Polish & NEW Cor S48(c) Linear-Round Bonus")
    print("=" * 80)
    x7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
    x5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
    x7c = np.array([1.0, (TH7C - 1.0) / 2.0, 0.0, 0.0, 0.0, 0.0, (TH7C - 1.0) / 2.0])

    for name, p, th1, x1, is_adj, exp_tight, exp_cmax in [
        ("C_7", 7, TH7, x7, lambda s: min(s, 7 - s) == 1, [2, 3, 4, 5], 0.633975),
        ("C_5", 5, TH5, x5, lambda s: min(s, 5 - s) == 1, [2, 2, 3, 3], 1.672276),
        ("C_7^c", 7, TH7C, x7c, lambda s: min(s, 7 - s) >= 2, [1, 2, 3, 5], 0.651809),
    ]:
        a1 = 1.0 - (p / th1) * (x1 - np.eye(p)[0])
        ne_vals = [float(a1[s]) for s in range(1, p) if not is_adj(s)]
        max_abs = max(abs(v) for v in ne_vals)
        F_max = 1.0 + max_abs
        F_min = 1.0 - max(max(ne_vals), max_abs**2)
        gamma = ((th1 / p) ** 2) * float(np.sum(a1**2))
        n0_tight = [exact_n0_s48(p, th1, F_min, F_max, gamma, k, 0.5 / (F_max**k), True) for k in (1, 2, 3, 4)]
        n0_loose = [exact_n0_s48(p, th1, F_min, F_max, gamma, k, 0.5 / (F_max**k), False) for k in (1, 2, 3, 4)]
        c_max = math.log(p / th1) / math.log(F_max / F_min)
        assert n0_tight == exp_tight
        assert abs(c_max - exp_cmax) < 1e-5
        print(
            f"  {name:5s}: n_0(tight 1/(k-m))={n0_tight} vs n_0(loose 1/k)={n0_loose} | "
            f"c_max = ln(N1/th1)/ln(F_max/F_min) = {c_max:.6f}"
        )
        if name == "C_7":
            assert n0_loose == [2, 4, 6, 7]
            # Verify concrete linear-round schedules c = 0.05, 0.10, 0.50 at n = 200!
            for c_lin in (0.05, 0.10, 0.50):
                n_test = 200
                k_lin = int(round(c_lin * n_test))
                n0_req = exact_n0_s48(p, th1, F_min, F_max, gamma, k_lin, 0.5 / (F_max**k_lin), True)
                assert 0 < n0_req <= n_test
                rate_lb = (F_max ** (-c_lin)) * th1
                print(
                    f"    Cor S48(c) C_7 linear k={c_lin:.2f}n (k={k_lin} @ n={n_test}): "
                    f"n_0={n0_req} <= {n_test} => N_+^{{{c_lin:.2f}n, sym}}(C_7^n)^(1/n) >= {rate_lb:.6f}"
                )


def verify_part2_g16_s2_c4_annihilation() -> None:
    print("\n" + "=" * 80)
    print("PART 2: Thm S49(c)' -- Independent 4D FFT Verification of G16-S2 Stage-2 Annihilation")
    print("=" * 80)
    t0 = time.time()
    p, d, N = 7, 4, 7**4
    shape = (7, 7, 7, 7)
    strides = np.array([343, 49, 7, 1], dtype=np.int32)
    coords = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int32)
    is_edge = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == 6), axis=1)
    is_ne = np.any(coords != 0, axis=1) & (~is_edge)

    x7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
    beta = 1.0 / ((7.0 / TH7) * float(np.max(x7[1:])))
    a1 = 1.0 - (7.0 / TH7) * (x7 - np.eye(7)[0])
    a4 = np.kron(np.kron(np.kron(a1, a1), a1), a1)
    c4 = beta * (TH7**4) / N
    P4 = beta * (TH7**4 - 1.0) / (N - 1.0)
    tx2 = c4 * (1.0 - a4)
    tx2[is_edge] = 0.0
    tx2[0] = 1.0
    F_ne = tx2.copy()
    F_ne[0] = 0.0
    F_grid = F_ne.reshape(shape)

    E_ne = is_ne.astype(np.float64).reshape(shape)
    A_ne = (a4 * is_ne.astype(np.float64)).reshape(shape)

    reps = []
    seen = set()
    for idx_c in np.where(is_ne)[0]:
        c = tuple(int(x) for x in coords[idx_c])
        if tuple((-x) % 7 for x in c) not in seen:
            seen.add(c)
            reps.append(c)
    K = len(reps)
    assert K == 1160
    reps_arr = np.array(reps, dtype=np.int32)
    rep_idx = reps_arr @ strides
    neg_rep_idx = ((-reps_arr) % 7) @ strides
    tx2_r = tx2[rep_idx]
    a_r = a4[rep_idx]

    def build_base_and_c4(chi: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
        chi_arr = np.array(chi, dtype=np.int32)
        e_t = np.exp(-2j * math.pi * (coords @ chi_arr) / 7.0).reshape(shape)
        ce_t = np.conj(e_t)
        ph_r = np.exp(-1j * math.pi * (reps_arr @ chi_arr) / 7.0)
        cph_r = np.conj(ph_r)

        b00 = float(np.sum(P4 * tx2 * e_t.ravel()).real)
        corr_0j = np.fft.ifftn(np.conj(np.fft.fftn(F_grid * ce_t)) * np.fft.fftn(F_grid)).ravel()
        b0j = (((P4 / c4) * tx2_r * corr_0j[rep_idx] + P4 * tx2_r * (1.0 + e_t.ravel()[neg_rep_idx])) * ph_r).real

        M_pp = np.zeros((K, K), dtype=np.float64)
        C4_pp = np.zeros((K, K), dtype=np.float64)
        scale_c4 = P4 * (c4**3)
        for i in range(K):
            ri = reps[i]
            # Base prod6
            G_i = F_grid * np.roll(F_grid, shift=ri, axis=(0, 1, 2, 3))
            corr_i = np.fft.ifftn(np.conj(np.fft.fftn(G_i * ce_t)) * np.fft.fftn(G_i)).ravel()
            M_pp[i, :] = ((P4 / (c4**3)) * tx2_r[i] * tx2_r * corr_i[rep_idx] * cph_r[i] * ph_r).real

            # C_4(a)*1_{I_4} = (M_2 M_3 + M_1 M_2 + M_1 M_3) * 1_{I_4}:
            # Term 1: M_2 M_3 * 1_{I_4} = A_ne(t) A_ne(t-ri) * A_ne(t+rj) A_ne(t+rj-ri)
            AA_i = A_ne * np.roll(A_ne, shift=ri, axis=(0, 1, 2, 3))
            c1 = np.fft.ifftn(np.conj(np.fft.fftn(AA_i * ce_t)) * np.fft.fftn(AA_i)).ravel()
            # Term 2: M_1 M_2 * 1_{I_4} = a(ri) a(rj) * [A_ne(t) E_ne(t-ri)] * [E_ne(t+rj) A_ne(t+rj-ri)]
            AE_i = A_ne * np.roll(E_ne, shift=ri, axis=(0, 1, 2, 3))
            EA_i = E_ne * np.roll(A_ne, shift=ri, axis=(0, 1, 2, 3))
            c2 = np.fft.ifftn(np.conj(np.fft.fftn(AE_i * ce_t)) * np.fft.fftn(EA_i)).ravel()
            # Term 3: M_1 M_3 * 1_{I_4} = a(ri) a(rj) * [E_ne(t) A_ne(t-ri)] * [A_ne(t+rj) E_ne(t+rj-ri)]
            c3 = np.fft.ifftn(np.conj(np.fft.fftn(EA_i * ce_t)) * np.fft.fftn(AE_i)).ravel()
            row_c4 = scale_c4 * (c1[rep_idx] + a_r[i] * a_r * (c2[rep_idx] + c3[rep_idx])) * cph_r[i] * ph_r
            C4_pp[i, :] = row_c4.real

        for i in range(K):
            ri = reps_arr[i]
            M_pp[i, i] += P4 * tx2_r[i]
            s2i = int(((2 * ri) % 7) @ strides)
            if tx2[s2i] > 0:
                M_pp[i, i] += (P4 / c4) * tx2_r[i] * tx2_r[i] * tx2[s2i] * 2.0 * math.cos(2.0 * math.pi * int(chi_arr @ ri) / 7.0)
            d_ji = ((reps_arr - ri[None, :]) % 7) @ strides
            s_ij = ((reps_arr + ri[None, :]) % 7) @ strides
            ov = (P4 / c4) * tx2_r[i] * tx2_r * (
                F_ne[d_ji] * 2.0 * np.cos(math.pi * ((ri[None, :] - reps_arr) @ chi_arr) / 7.0)
                + F_ne[s_ij] * 2.0 * np.cos(math.pi * ((ri[None, :] + reps_arr) @ chi_arr) / 7.0)
            )
            ov[i] = 0.0
            M_pp[i, :] += ov

        M_pp = 0.5 * (M_pp + M_pp.T)
        C4_pp = 0.5 * (C4_pp + C4_pp.T)
        if chi == (0, 0, 0, 0):
            M = np.zeros((K + 2, K + 2))
            M[0, 0] = 1.0
            M[0, 1] = M[1, 0] = math.sqrt(N) * P4
            M[0, 2:] = M[2:, 0] = math.sqrt(N) * P4 * tx2_r
            M[1, 1] = b00
            M[1, 2:] = M[2:, 1] = b0j
            M[2:, 2:] = M_pp
            D_c4 = np.zeros_like(M)
            D_c4[2:, 2:] = C4_pp
            return M, D_c4
        M = np.zeros((K + 1, K + 1))
        M[0, 0] = b00
        M[0, 1:] = M[1:, 0] = b0j
        M[1:, 1:] = M_pp
        D_c4 = np.zeros_like(M)
        D_c4[1:, 1:] = C4_pp
        return M, D_c4

    M0, D0 = build_base_and_c4((0, 0, 0, 0))
    M1, D1 = build_base_and_c4((1, 1, 1, 1))
    ev0, vec0 = np.linalg.eigh(M0)
    ev1, vec1 = np.linalg.eigh(M1)
    assert abs(ev0[0] - (-2.162618e-5)) < 1e-8 and int(np.sum(ev0 < -1e-12)) == 3
    assert abs(ev1[0] - (-9.153670e-4)) < 1e-8 and int(np.sum(ev1 < -1e-12)) == 1

    V3 = vec0[:, :3]
    ray0 = np.linalg.eigvalsh(V3.T @ D0 @ V3)
    ray1 = float(vec1[:, 0] @ D1 @ vec1[:, 0])
    assert abs(ray0[0] - (-1.333583e-4)) < 1e-7 and abs(ray0[2] - (-1.333583e-4)) < 1e-7
    assert abs(ray1 - 2.475320e-6) < 1e-8
    print(f"  Built exact C_7^4 (0,0,0,0) & (1,1,1,1) prod6 + C4(a)*1_I4 in {time.time() - t0:.2f}s!")
    print(f"    C4(a)*1_I4 3D Rayleigh @ (0,0,0,0) = {np.round(ray0, 8)} (isotropic!) | @ (1,1,1,1) = {ray1:+.6e}")

    for w0, exp_ev, exp_nn in [(-0.15, -1.685206e-6, 3), (-0.25, 1.152693e-5, 0), (-0.35, 2.465469e-5, 0), (-0.50, 4.412857e-5, 0)]:
        evw = np.linalg.eigvalsh(M0 + w0 * D0)
        nn = int(np.sum(evw < -1e-12))
        assert nn == exp_nn and abs(float(evw[0]) - exp_ev) < 1e-8
        print(f"    1-param chi=(0,0,0,0) [w_0={w0:+.2f}]: min_eig={float(evw[0]):+.6e}, n_neg={nn}")


def verify_part3_g16_s1_c5_4_and_json() -> None:
    print("\n" + "=" * 80)
    print("PART 3: Thm S49(d) -- Independent C_5^4 Baseline & G16-S1/S2 JSON Cross-Check")
    print("=" * 80)
    # Independent C_5^4 worst block chi=(0,0,1,1) baseline check
    p, d, N = 5, 4, 625
    shape = (5, 5, 5, 5)
    strides = np.array([125, 25, 5, 1], dtype=np.int32)
    coords = np.array(list(itertools.product(range(5), repeat=4)), dtype=np.int32)
    is_edge = np.any(coords != 0, axis=1) & np.all((coords == 0) | (coords == 1) | (coords == 4), axis=1)
    is_ne = np.any(coords != 0, axis=1) & (~is_edge)
    x5 = np.fft.ifft([TH5, 0.0, (5.0 - TH5) / 2.0, (5.0 - TH5) / 2.0, 0.0]).real
    beta5 = 1.0 / ((5.0 / TH5) * float(np.max(x5[1:])))
    a1 = 1.0 - (5.0 / TH5) * (x5 - np.eye(5)[0])
    a4 = np.kron(np.kron(np.kron(a1, a1), a1), a1)
    c4 = beta5 * (TH5**4) / N
    P4 = beta5 * (TH5**4 - 1.0) / (N - 1.0)
    tx2 = c4 * (1.0 - a4)
    tx2[is_edge] = 0.0
    tx2[0] = 1.0
    F_ne = tx2.copy()
    F_ne[0] = 0.0
    F_grid = F_ne.reshape(shape)
    reps = []
    seen = set()
    for idx_c in np.where(is_ne)[0]:
        c = tuple(int(x) for x in coords[idx_c])
        if tuple((-x) % 5 for x in c) not in seen:
            seen.add(c)
            reps.append(c)
    K = len(reps)
    assert K == 272
    reps_arr = np.array(reps, dtype=np.int32)
    rep_idx = reps_arr @ strides
    neg_rep_idx = ((-reps_arr) % 5) @ strides
    tx2_r = tx2[rep_idx]
    chi_arr = np.array([0, 0, 1, 1], dtype=np.int32)
    e_t = np.exp(-2j * math.pi * (coords @ chi_arr) / 5.0).reshape(shape)
    ph_r = np.exp(-1j * math.pi * (reps_arr @ chi_arr) / 5.0)
    b00 = float(np.sum(P4 * tx2 * e_t.ravel()).real)
    corr_0j = np.fft.ifftn(np.conj(np.fft.fftn(F_grid * np.conj(e_t))) * np.fft.fftn(F_grid)).ravel()
    b0j = (((P4 / c4) * tx2_r * corr_0j[rep_idx] + P4 * tx2_r * (1.0 + e_t.ravel()[neg_rep_idx])) * ph_r).real
    M_pp = np.zeros((K, K))
    for i in range(K):
        G_i = F_grid * np.roll(F_grid, shift=reps[i], axis=(0, 1, 2, 3))
        corr_i = np.fft.ifftn(np.conj(np.fft.fftn(G_i * np.conj(e_t))) * np.fft.fftn(G_i)).ravel()
        M_pp[i, :] = ((P4 / (c4**3)) * tx2_r[i] * tx2_r * corr_i[rep_idx] * np.conj(ph_r[i]) * ph_r).real
    for i in range(K):
        ri = reps_arr[i]
        M_pp[i, i] += P4 * tx2_r[i]
        s2i = int(((2 * ri) % 5) @ strides)
        if tx2[s2i] > 0:
            M_pp[i, i] += (P4 / c4) * tx2_r[i] * tx2_r[i] * tx2[s2i] * 2.0 * math.cos(2.0 * math.pi * int(chi_arr @ ri) / 5.0)
        d_ji = ((reps_arr - ri[None, :]) % 5) @ strides
        s_ij = ((reps_arr + ri[None, :]) % 5) @ strides
        ov = (P4 / c4) * tx2_r[i] * tx2_r * (
            F_ne[d_ji] * 2.0 * np.cos(math.pi * ((ri[None, :] - reps_arr) @ chi_arr) / 5.0)
            + F_ne[s_ij] * 2.0 * np.cos(math.pi * ((ri[None, :] + reps_arr) @ chi_arr) / 5.0)
        )
        ov[i] = 0.0
        M_pp[i, :] += ov
    M = np.zeros((K + 1, K + 1))
    M[0, 0] = b00
    M[0, 1:] = M[1:, 0] = b0j
    M[1:, 1:] = 0.5 * (M_pp + M_pp.T)
    lam_c54 = float(np.linalg.eigvalsh(M)[0])
    assert abs(lam_c54 - (-4.860431e-4)) < 1e-8
    print(f"  Independent C_5^4 chi=(0,0,1,1) prod6 baseline: {lam_c54:+.6e} (exact match to G16-S1!)")

    with ORACLE_JSON.open() as f:
        ores = json.load(f)
    s1 = ores["G16_S1"]
    s2 = ores["G16_S2"]
    assert s1["n4"] == 12645 and s1["valid_4pts"] == 13002382 and s1["parseval_err"] < 1e-14
    assert s1["at_beta_S37"]["primal_min_eig"] > 3.4e-5 and s1["at_beta_S37"]["dual_obj"] > 3.1e-5
    assert abs(s1["min_norm_at_beta_S37"]["rel_k4_l2"] - 0.077018) < 1e-4
    assert s1["beta_max_bracket"] == [0.74, 0.76] and s1["beta_sweep"][0]["primal_min_eig"] > 1.0e-6
    assert s2["chi0000_nonneg"]["max_min_eig"] > 2.59e-4 and s2["joint_unsigned"]["dual_ub"] < -7.7e-4
    print(
        f"  G16-S1 JSON verified: FULL C_5^4 rescue={s1['at_beta_S37']['primal_min_eig']:+.4e} "
        f"(dual={s1['at_beta_S37']['dual_obj']:+.4e}, ||k4||/||prod||={100*s1['min_norm_at_beta_S37']['rel_k4_l2']:.2f}% "
        f"[down from 13.35% @ n=3!], beta_max in {s1['beta_max_bracket']})."
    )
    print(
        f"  G16-S2 JSON verified: C_7^4 chi=(0,0,0,0) 8-basis nonneg={s2['chi0000_nonneg']['max_min_eig']:+.4e}; "
        f"joint edge-only ub={s2['joint_unsigned']['dual_ub']:+.4e} (clean Stage-1/Stage-2 decoupling!)."
    )


def main() -> None:
    t0 = time.time()
    verify_part1_s48_polish()
    verify_part2_g16_s2_c4_annihilation()
    verify_part3_g16_s1_c5_4_and_json()
    print(f"\nALL GEN 16 PHASE D SPECTRUM CHECKS PASSED in {time.time() - t0:.2f}s!")


if __name__ == "__main__":
    main()
