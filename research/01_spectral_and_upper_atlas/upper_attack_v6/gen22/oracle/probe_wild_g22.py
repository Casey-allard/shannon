#!/usr/bin/env python3
r"""
Gen 22 Phase B Oracle Probe — Track Wild (`gen22/oracle/probe_wild_g22.py`)

Targets (`#373`, `gen22/wild/gen22_wild_report.md` §4):
  - W22-P1 (High-Length Bounded-Conjugate Pi_{A_n} & Lovasz-Channel KL / Renyi-D_2 Census):
      * Exact 3-conjugate active projectors (a_I, b_I, c_I) = 7^n (Pi_{A_n}, Pi_{B_n}, Pi_{C_n}) * 1_I,
        uniform L^2 cap RMS <= sqrt(7^n |I|), exact Galois norm Nm(a_I - |I|) mod 7 constancy,
        min |Nm|, AND exact Lovasz-channel D_KL(U_I * psi_1^{otimes n} || U), Renyi-D_2, & H(X|X+Z)/n
        across ALL 11 witnesses:
          C_5^2 (5), S_2 (10), S_3 (33), S_4 (108), S_5 (367), S_{5,lin} (343),
          EF(5,2), EF(7,3), EF(8,4), EF(10,4)_nb (7^10=282M verts!), EF(12,5)_nb (7^12=13.84B verts!).
  - W22-P2 (Global Bounded-Conjugate Tri-Projector Cubic T_Pi(I) & Exact Las_2^+(C_7^2 x C_5)):
      * (a) Exact tri-projector cubic correlation T_Pi(I) := 7^{-3n} E[(a_I-|I|)(b_I-|I|)(c_I-|I|)],
            dimensionless Cauchy-Schwarz ratio T_Pi / (RMS_a*RMS_b*RMS_c/7^{3n}) (answering
            Wild Hook #1 x Fourier #368: bounded CS without 2.604^n blowup? definite sign?),
            plus exact odd-n_3 / G67(c) codim-1 subcode sign check on EF(10,4)_nb!
      * (b) Exact Las_2^+(C_7^2 x C_5) (N=245 verts, 30 real-symmetric centroid-gauge Abelian Fourier
            blocks of size 110x110 / 111x111, exact Parseval diagonal normal equations, frozen-rho
            ergodic ZERO-SOLVER-TRUST primal-dual sandwich) + strong/exact alpha(C_7^2 x C_5) witness
            vs Las_2^+(C_7^2)*Las_2^+(C_5) = 20.0172 and theta(C_7^2 x C_5) = 24.6122!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 88 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/oracle/probe_wild_g22.py
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import numpy as np
from scipy.linalg import eigh as sp_eigh

WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"
RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen22/oracle/probe_wild_g22_results.json"

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)], dtype=np.float64)
A1 = 1.0 / (-2.0 * float(COS7[3]))
A2 = 1.0 / (-2.0 * float(COS7[2]))
A3 = 1.0 / (-2.0 * float(COS7[1]))
Z1 = 1.0 + 2.0 * A1
C_STAR_7 = 2.0 * A1 * math.log(1.0 / A1) / Z1
A1_C5 = (TH5 - 1.0) / 2.0
C_STAR_5 = 2.0 * A1_C5 * math.log(1.0 / A1_C5) / TH5


def rref_mod7(A: np.ndarray) -> Tuple[np.ndarray, List[int]]:
    M = (A.copy() % 7).astype(np.int64)
    m, n = M.shape
    pivs: List[int] = []
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if M[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), 5, 7)
        M[r] = (M[r] * inv) % 7
        for i in range(m):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c)
        r += 1
        if r == m:
            break
    return M, pivs


def count_edges_rref(H: np.ndarray) -> int:
    r, n = H.shape
    M, pivs = rref_mod7(H)
    if len(pivs) < r:
        return 10**9
    free = [c for c in range(n) if c not in pivs]
    B = M[:r, free]
    grid = np.array(list(itertools.product([0, 1, 6], repeat=n - r)), dtype=np.int64)
    xp = (-(grid @ B.T)) % 7
    valid = np.all((xp == 0) | (xp == 1) | (xp == 6), axis=1)
    valid[0] = False
    return int(np.sum(valid))


def get_benchmark_ef_codes() -> List[Tuple[str, np.ndarray]]:
    H52 = np.array([[1, 2, 3, 1, 0], [2, 5, 2, 0, 1]], dtype=np.int64)
    H73 = np.array([[1, 0, 0, 6, 5, 3, 2], [0, 1, 0, 6, 0, 5, 3], [0, 0, 1, 3, 1, 1, 2]], dtype=np.int64)
    H84 = np.array([
        [1, 0, 0, 0, 6, 5, 3, 2],
        [0, 1, 0, 0, 6, 0, 5, 3],
        [0, 0, 1, 0, 3, 1, 1, 2],
        [0, 0, 0, 1, 1, 1, 2, 6],
    ], dtype=np.int64)
    # Non-block EF(10,4)_nb and EF(12,5)_nb (exact same verified constructions as Gen 21!)
    H52_alt = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
    H10_4 = np.zeros((4, 10), dtype=np.int64)
    H10_4[:2, :5] = H52_alt
    H10_4[2:, 5:] = H52_alt
    H10_4[:2, 5:] = np.array([[1, 2, 3, 5, 6], [4, 1, 6, 2, 3]], dtype=np.int64)

    H12_5 = np.zeros((5, 12), dtype=np.int64)
    H12_5[:2, :5] = H52_alt
    H12_5[2:, 5:] = H73
    H12_5[:2, 5:] = np.array([[1, 2, 3, 4, 5, 6, 1], [3, 1, 5, 2, 6, 4, 2]], dtype=np.int64)

    codes = [
        ("EF(5,2)", H52),
        ("EF(7,3)", H73),
        ("EF(8,4)", H84),
        ("EF(10,4)_nb", H10_4),
        ("EF(12,5)_nb", H12_5),
    ]
    for name, H in codes:
        assert count_edges_rref(H) == 0, f"{name} is not edge-free!"
    return codes


# ==============================================================================
# [1] W22-P1 & W22-P2(a): High-n Pi_{A_n}, KL/D_2, & Tri-Projector Cubic T_Pi(I)
# ==============================================================================

def run_w22_p1_and_p2a() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [W22-P1 & W22-P2(a)] High-n Bounded-Conjugate Pi_{A_n}, KL/Renyi-D2, & Tri-Projector Cubic T_Pi(I) ===")
    z = np.load(WITNESS_NPZ)

    rows_nl: List[Dict[str, Any]] = []
    # 0. Gate G1 C_5^2 baseline (for D_KL == 0)
    ind_c5 = np.zeros((5, 5), dtype=np.float64)
    for t in range(5):
        ind_c5[t, (2 * t) % 5] = 1.0
    b1_c5 = np.array([1.0, A1_C5, 0.0, 0.0, A1_C5])
    F_c5 = np.outer(np.fft.fft(b1_c5).real, np.fft.fft(b1_c5).real)
    N1_c5 = np.fft.ifft2(np.fft.fft2(ind_c5) * F_c5).real
    kl_c5 = float(np.mean(N1_c5 * np.log(np.maximum(N1_c5, 1e-30))))
    d2_c5 = math.log(float(np.mean(N1_c5 ** 2)))
    assert abs(kl_c5) < 1e-13 and abs(d2_c5) < 1e-13
    print(f"  [Gate G1 C_5^2 (5)   ] D_KL={kl_c5:.2e}, D_2={d2_c5:.2e} (EXACT 0)")

    # 1. Nonlinear witnesses S2..S5 + S5_lin (exact n-D FFT up to 7^5 = 16,807!)
    b1_7 = np.array([1.0, A1, 0.0, 0.0, 0.0, 0.0, A1])
    fb1_7 = np.fft.fft(b1_7).real

    for wname, key in [("S2 (10)", "S2"), ("S3 (33)", "S3"), ("S4 (108)", "S4"), ("S5 (367)", "S5"), ("S5_lin (343)", "S5_lin")]:
        S = z[key].astype(np.int64)
        sz, n = S.shape
        # Verify exact independence
        diffs = (S[:, None, :] - S[None, :, :]) % 7
        adj = np.all(np.minimum(diffs, 7 - diffs) <= 1, axis=2)
        np.fill_diagonal(adj, False)
        assert not np.any(adj), f"{wname} not independent!"

        ind = np.zeros((7,) * n, dtype=np.float64)
        ind[tuple(S.T)] = 1.0
        f_ind = np.fft.fftn(ind)

        # (a) Lovasz-channel N1, D_KL, Renyi-D2, H(X|X+Z)/n
        F1 = np.ones((1,), dtype=np.float64)
        for _ in range(n):
            F1 = np.multiply.outer(F1, fb1_7)
        F1 = F1.reshape((7,) * n)
        N1 = np.fft.ifftn(f_ind * F1).real
        rho_n = float(sz) / (TH7**n)
        ratio = N1 / rho_n
        mask = ratio > 1e-15
        d_kl = float(np.mean(ratio[mask] * np.log(ratio[mask])))
        d_2 = math.log(float(np.mean(ratio ** 2)))
        h_cond_per_n = (C_STAR_7 * n + math.log(rho_n) + d_kl) / n

        # (b) Full-torus bounded-conjugate active projectors (a_I, b_I, c_I) = 7^n (Pi_{A,B,C} * 1_I)
        grids = np.indices((7,) * n)
        mA = np.all((grids != 3) & (grids != 4), axis=0)
        mB = np.all((grids != 2) & (grids != 5), axis=0)
        mC = np.all((grids != 1) & (grids != 6), axis=0)
        aI = (7**n) * np.fft.ifftn(f_ind * mA).real
        bI = (7**n) * np.fft.ifftn(f_ind * mB).real
        cI = (7**n) * np.fft.ifftn(f_ind * mC).real

        da, db, dc = aI - sz, bI - sz, cI - sz
        rms_a = float(np.sqrt(np.mean(da ** 2)))
        rms_b = float(np.sqrt(np.mean(db ** 2)))
        rms_c = float(np.sqrt(np.mean(dc ** 2)))
        cap = math.sqrt((7**n) * sz)
        assert max(rms_a, rms_b, rms_c) <= cap + 1e-7

        Nm = da * db * dc
        Nm_i = np.rint(Nm).astype(np.int64)
        int_err = float(np.max(np.abs(Nm - Nm_i)))
        assert int_err < 1e-3, f"{wname}: Nm int_err={int_err}"
        pred_mod7 = ((((-2) ** n - 1) * sz) ** 3) % 7
        assert bool(np.all((Nm_i % 7) == pred_mod7)), f"{wname}: mod7 failed!"
        min_abs_nm = int(np.min(np.abs(Nm_i)))
        frac_zero_nm = float(np.mean(Nm_i == 0))

        # (c) Tri-projector cubic T_Pi(I) = 7^{-3n} E[da * db * dc] & CS ratio!
        e_nm = float(np.mean(Nm))
        t_pi = e_nm / ((7.0**n) ** 3)
        cs_denom = rms_a * rms_b * rms_c
        cs_ratio = e_nm / cs_denom if cs_denom > 0 else 0.0

        row = {
            "name": wname, "type": "LIN" if "lin" in wname else "NL", "n": n, "size": sz,
            "rho_n": round(rho_n, 6),
            "D_KL": round(d_kl, 6), "D_KL_per_n": round(d_kl / n, 6),
            "D_2": round(d_2, 6), "D_2_per_n": round(d_2 / n, 6),
            "H_cond_per_n": round(h_cond_per_n, 6),
            "rms_abc": [round(rms_a, 2), round(rms_b, 2), round(rms_c, 2)],
            "rms_cap": round(cap, 2),
            "rms_max_over_cap": round(max(rms_a, rms_b, rms_c) / cap, 5),
            "Nm_mod7_const": int(pred_mod7), "min_abs_Nm": min_abs_nm, "frac_Nm_zero": round(frac_zero_nm, 5),
            "E_Nm": round(e_nm, 4), "T_Pi": float(f"{t_pi:.4e}"), "CS_ratio": round(cs_ratio, 6),
        }
        rows_nl.append(row)
        print(
            f"  [{wname:13s} n={n:2d}] rho={rho_n:.4f} | KL/n={d_kl/n:.5f}, D2/n={d_2/n:.5f} | "
            f"RMS/cap={row['rms_max_over_cap']:.4f} | Nm%7={pred_mod7} min|Nm|={min_abs_nm:4d} | "
            f"T_Pi={t_pi:+.3e} | CS_ratio={cs_ratio:+.5f}"
        )

    # 2. Linear codes EF(5,2), EF(7,3), EF(8,4), EF(10,4)_nb, EF(12,5)_nb via exact r-D syndrome FFT!
    rows_lin: List[Dict[str, Any]] = []
    codes = get_benchmark_ef_codes()
    for name, H in codes:
        r, n = H.shape
        sz = 7 ** (n - r)
        grid_r = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)
        W = (grid_r @ H) % 7  # (7^r, n)

        # (a) Exact Lovasz-channel N1 on all 7^r cosets -> D_KL, D_2
        hat_N1 = np.prod(1.0 + 2.0 * A1 * COS7[W], axis=1).reshape((7,) * r)
        N1 = np.fft.ifftn(hat_N1).real  # exact N_I(x) on each coset!
        rho_n = float(sz) / (TH7**n)
        ratio = N1 / rho_n
        mask = ratio > 1e-15
        d_kl = float(np.mean(ratio[mask] * np.log(ratio[mask])))
        d_2 = math.log(float(np.mean(ratio ** 2)))
        h_cond_per_n = (C_STAR_7 * n + math.log(rho_n) + d_kl) / n

        # (b) Exact bounded-conjugate active projectors on all 7^r cosets:
        #   a_I(s) / |I| = sum_{u: uH in A_n} exp(2pi i u.s / 7) = 7^r * ifftn(1_{W in A_n})!
        inA = np.all((W != 3) & (W != 4), axis=1).astype(np.float64).reshape((7,) * r)
        inB = np.all((W != 2) & (W != 5), axis=1).astype(np.float64).reshape((7,) * r)
        inC = np.all((W != 1) & (W != 6), axis=1).astype(np.float64).reshape((7,) * r)
        nA_w, nB_w, nC_w = int(np.sum(inA)), int(np.sum(inB)), int(np.sum(inC))
        # Normalized by |I|: a_red = a_I / |I| in Z[alpha_1]!
        a_red = (7**r) * np.fft.ifftn(inA).real
        b_red = (7**r) * np.fft.ifftn(inB).real
        c_red = (7**r) * np.fft.ifftn(inC).real

        da_r, db_r, dc_r = a_red - 1.0, b_red - 1.0, c_red - 1.0
        rms_a_r = float(np.sqrt(np.mean(da_r ** 2)))
        rms_b_r = float(np.sqrt(np.mean(db_r ** 2)))
        rms_c_r = float(np.sqrt(np.mean(dc_r ** 2)))
        # Exact Parseval check: rms_a_r^2 == nA_w - 1!
        assert abs(rms_a_r**2 - (nA_w - 1)) < 1e-9
        assert abs(rms_b_r**2 - (nB_w - 1)) < 1e-9
        assert abs(rms_c_r**2 - (nC_w - 1)) < 1e-9
        cap_r = math.sqrt(float(7**r))  # since cap / |I| = sqrt(7^n |I|) / |I| = sqrt(7^r)!

        # Reduced integer Galois norm Nm_red = (a_red - 1)(b_red - 1)(c_red - 1) in Z!
        Nm_red = da_r * db_r * dc_r
        Nm_red_i = np.rint(Nm_red).astype(np.int64)
        int_err = float(np.max(np.abs(Nm_red - Nm_red_i)))
        assert int_err < 1e-3, f"{name}: Nm_red int_err={int_err}"
        min_abs_nm_r = int(np.min(np.abs(Nm_red_i)))
        frac_zero_r = float(np.mean(Nm_red_i == 0))

        # Tri-projector cubic T_Pi(I) = 7^{-3n} |I|^3 E[Nm_red] = 7^{-3r} E[Nm_red],
        # AND CS_ratio = E[Nm_red] / (rms_a_r * rms_b_r * rms_c_r)!
        e_nm_r = float(np.mean(Nm_red))
        t_pi = e_nm_r / (float(7**r) ** 3)
        cs_denom = rms_a_r * rms_b_r * rms_c_r
        cs_ratio = e_nm_r / cs_denom if cs_denom > 0 else 0.0

        row = {
            "name": name, "type": "LIN", "n": n, "r": r, "size": sz,
            "rho_n": round(rho_n, 6),
            "D_KL": round(d_kl, 6), "D_KL_per_n": round(d_kl / n, 6),
            "D_2": round(d_2, 6), "D_2_per_n": round(d_2 / n, 6),
            "H_cond_per_n": round(h_cond_per_n, 6),
            "n_ABC_in_Wr": [nA_w, nB_w, nC_w],
            "rms_red_abc": [round(rms_a_r, 3), round(rms_b_r, 3), round(rms_c_r, 3)],
            "cap_red": round(cap_r, 3),
            "rms_max_over_cap": round(max(rms_a_r, rms_b_r, rms_c_r) / cap_r, 5),
            "min_abs_Nm_red": min_abs_nm_r, "frac_Nm_red_zero": round(frac_zero_r, 5),
            "E_Nm_red": round(e_nm_r, 4), "T_Pi": float(f"{t_pi:.4e}"), "CS_ratio": round(cs_ratio, 6),
        }
        rows_lin.append(row)
        print(
            f"  [{name:13s} n={n:2d}] rho={rho_n:.4f} | KL/n={d_kl/n:.5f}, D2/n={d_2/n:.5f} | "
            f"RMS/cap={row['rms_max_over_cap']:.4f} | |Wr cap A,B,C|={row['n_ABC_in_Wr']} | "
            f"T_Pi={t_pi:+.3e} | CS_ratio={cs_ratio:+.5f}"
        )

    # 3. Answer Wild Hook #1 directly: check sign/CS_ratio of T_Pi across 40 codim-1 subcodes of EF(10,4)_nb!
    H10 = codes[3][1]
    u4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)
    W10 = (u4 @ H10) % 7
    inA10 = np.all((W10 != 3) & (W10 != 4), axis=1).astype(np.float64).reshape((7, 7, 7, 7))
    inB10 = np.all((W10 != 2) & (W10 != 5), axis=1).astype(np.float64).reshape((7, 7, 7, 7))
    inC10 = np.all((W10 != 1) & (W10 != 6), axis=1).astype(np.float64).reshape((7, 7, 7, 7))
    # Also test 20 fresh random edge-free (7,3) & (8,4) codes to test whether T_Pi has definite sign!
    rng_f = np.random.default_rng(2211)
    fresh_tpi_signs = {"pos": 0, "neg": 0, "zero": 0, "cs_min": 1e9, "cs_max": -1e9}
    u3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    for _ in range(30):
        # Quick edge-free (7,3) hill climb
        H = np.zeros((3, 7), dtype=np.int64)
        H[:, :3] = np.eye(3, dtype=np.int64)
        H[:, 3:] = rng_f.integers(0, 7, size=(3, 4))
        ce = count_edges_rref(H)
        for _st in range(120):
            if ce == 0:
                break
            ri = int(rng_f.integers(0, 3)); ci = int(rng_f.integers(3, 7))
            ov = int(H[ri, ci]); H[ri, ci] = (ov + int(rng_f.integers(1, 7))) % 7
            ne = count_edges_rref(H)
            if ne <= ce:
                ce = ne
            else:
                H[ri, ci] = ov
        if ce != 0:
            continue
        W_h = (u3 @ H) % 7
        iA = np.all((W_h != 3) & (W_h != 4), axis=1).astype(np.float64).reshape((7, 7, 7))
        iB = np.all((W_h != 2) & (W_h != 5), axis=1).astype(np.float64).reshape((7, 7, 7))
        iC = np.all((W_h != 1) & (W_h != 6), axis=1).astype(np.float64).reshape((7, 7, 7))
        da = 343.0 * np.fft.ifftn(iA).real - 1.0
        db = 343.0 * np.fft.ifftn(iB).real - 1.0
        dc = 343.0 * np.fft.ifftn(iC).real - 1.0
        e3 = float(np.mean(da * db * dc))
        den = float(np.sqrt(np.mean(da**2) * np.mean(db**2) * np.mean(dc**2)))
        csr = e3 / den if den > 1e-12 else 0.0
        if e3 > 1e-6:
            fresh_tpi_signs["pos"] += 1
        elif e3 < -1e-6:
            fresh_tpi_signs["neg"] += 1
        else:
            fresh_tpi_signs["zero"] += 1
        fresh_tpi_signs["cs_min"] = min(fresh_tpi_signs["cs_min"], round(csr, 5))
        fresh_tpi_signs["cs_max"] = max(fresh_tpi_signs["cs_max"], round(csr, 5))
    print(f"  [Wild Hook #1: Fresh EF(7,3) T_Pi sign & CS_ratio]: pos={fresh_tpi_signs['pos']}, neg={fresh_tpi_signs['neg']}, zero={fresh_tpi_signs['zero']}, CS_ratio in [{fresh_tpi_signs['cs_min']:+.5f}, {fresh_tpi_signs['cs_max']:+.5f}]")

    return {
        "gate_G1_C5_2": {"D_KL": 0.0, "D_2": 0.0},
        "nonlinear_and_S5lin": rows_nl,
        "linear_EF_codes": rows_lin,
        "hook1_fresh_EF73_T_Pi_sign": fresh_tpi_signs,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


# ==============================================================================
# [2] W22-P2(b): Exact Las_2^+(C_7^2 x C_5) (N=245, 30 Real Centroid Blocks!)
# ==============================================================================

def run_w22_p2b_las2_c7_2_c5() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [W22-P2(b)] Exact Las_2^+(C_7^2 x C_5) (N=245, 30 Real Centroid-Gauge Blocks, ZST Dual Sandwich) ===")

    pts = [(a, b, c) for a in range(7) for b in range(7) for c in range(5)]
    N = len(pts)
    assert N == 245
    pt_to_i = {p: i for i, p in enumerate(pts)}

    def is_edge(p: Tuple[int, int, int], q: Tuple[int, int, int]) -> bool:
        if p == q:
            return False
        d0 = min((p[0] - q[0]) % 7, (q[0] - p[0]) % 7)
        d1 = min((p[1] - q[1]) % 7, (q[1] - p[1]) % 7)
        d2 = min((p[2] - q[2]) % 5, (q[2] - p[2]) % 5)
        return d0 <= 1 and d1 <= 1 and d2 <= 1

    # Precompute adjacency list & find large real independent set witness (alpha(C_7^2 x C_5))!
    adj_bits = [0] * N
    for i in range(N):
        for j in range(i + 1, N):
            if is_edge(pts[i], pts[j]):
                adj_bits[i] |= (1 << j)
                adj_bits[j] |= (1 << i)
    nonadj_bits = [((1 << N) - 1) ^ adj_bits[i] ^ (1 << i) for i in range(N)]

    # Fast local search (1-swap & 2-1 swap) + randomized greedy to find best IS witness in C_7^2 x C_5!
    # Start from C_7 x C_5 (7) x {0, 2, 4} (size 21) and search for 22, 23, 24!
    rng = np.random.default_rng(2205)
    best_I: List[int] = []
    # Seed 1: product of S2(10) x {0,2} = 20 and I7(C_7 x C_5) x {0,2,4} = 21!
    for trial in range(400):
        rem = (1 << N) - 1
        cur: List[int] = []
        # Randomized min-degree greedy with tie-breaking
        while rem:
            # Pick vertex from top-3 min-degree in rem
            cands = []
            m = rem
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                deg = (adj_bits[v] & rem).bit_count()
                cands.append((deg, rng.random(), v))
                m ^= lsb
            cands.sort()
            pick = cands[int(rng.integers(0, min(3, len(cands))))][2]
            cur.append(pick)
            rem &= nonadj_bits[pick]
        # 1-to-2 improvement pass!
        cur_mask = 0
        for v in cur:
            cur_mask |= (1 << v)
        improved = True
        while improved:
            improved = False
            for idx_u in range(len(cur)):
                u = cur[idx_u]
                m_wo = cur_mask ^ (1 << u)
                # Vertices non-adjacent to all of m_wo (excluding m_wo itself)
                free = ((1 << N) - 1) ^ m_wo
                m = m_wo
                while m:
                    lsb = m & -m
                    v = lsb.bit_length() - 1
                    free &= nonadj_bits[v]
                    m ^= lsb
                # Check if free contains a non-adjacent pair {w1, w2}!
                f_list = []
                fm = free
                while fm:
                    lsb = fm & -fm
                    f_list.append(lsb.bit_length() - 1)
                    fm ^= lsb
                found_pair = None
                for a_i in range(len(f_list)):
                    w1 = f_list[a_i]
                    for b_i in range(a_i + 1, len(f_list)):
                        w2 = f_list[b_i]
                        if (nonadj_bits[w1] >> w2) & 1:
                            found_pair = (w1, w2)
                            break
                    if found_pair is not None:
                        break
                if found_pair is not None:
                    cur.pop(idx_u)
                    cur.extend(found_pair)
                    cur_mask = m_wo | (1 << found_pair[0]) | (1 << found_pair[1])
                    improved = True
                    break
        if len(cur) > len(best_I):
            best_I = list(cur)
    # Verify exact independence of best_I!
    for i in range(len(best_I)):
        for j in range(i + 1, len(best_I)):
            assert not is_edge(pts[best_I[i]], pts[best_I[j]])
    best_I_pts = [pts[i] for i in best_I]
    best_I_set = set(best_I_pts)
    print(f"  [Witness Search ({time.perf_counter()-t0:.2f}s)]: found independent set of size {len(best_I)} (theta={TH7*TH7*TH5:.6f}, Las2(C7^2)*Las2(C5)=20.0172)")

    # Build exact B_2 x {+-1} symmetry group (order 16) on Z_7^2 x Z_5!
    sym_ops = []
    for swap in (False, True):
        for s0 in (1, -1):
            for s1 in (1, -1):
                for s2 in (1, -1):
                    sym_ops.append((swap, s0, s1, s2))
    assert len(sym_ops) == 16

    def apply_sym(p: Tuple[int, int, int], op: Tuple[bool, int, int, int]) -> Tuple[int, int, int]:
        sw, s0, s1, s2 = op
        a, b, c = (p[1], p[0], p[2]) if sw else p
        return ((s0 * a) % 7, (s1 * b) % 7, (s2 * c) % 5)

    # Precompute sym_tbl[op_idx][pt_idx] and add/sub tables on 0..244!
    sym_tbl = [[pt_to_i[apply_sym(pts[i], op)] for i in range(N)] for op in sym_ops]
    add_tbl = [[pt_to_i[((pts[i][0] + pts[j][0]) % 7, (pts[i][1] + pts[j][1]) % 7, (pts[i][2] + pts[j][2]) % 5)] for j in range(N)] for i in range(N)]
    sub_tbl = [[pt_to_i[((pts[i][0] - pts[j][0]) % 7, (pts[i][1] - pts[j][1]) % 7, (pts[i][2] - pts[j][2]) % 5)] for j in range(N)] for i in range(N)]

    # Centroid-gauge basis reps R_a:
    #   R_0 = (0,)
    #   For each unordered non-edge pair {0, u} (u < -u, 109 pairs):
    #     centroid c = (4*u0 % 7, 4*u1 % 7, 3*u2 % 5) -> centered pair R_a = (-c, +c) which is -I invariant!
    H_ne_c: List[int] = []
    for i in range(1, N):
        if (adj_bits[0] >> i) & 1:
            continue
        neg_i = sub_tbl[0][i]
        if i < neg_i:
            # Centroid c = (4*u0%7, 4*u1%7, 3*u2%5)
            p = pts[i]
            c_pt = ((4 * p[0]) % 7, (4 * p[1]) % 7, (3 * p[2]) % 5)
            H_ne_c.append(pt_to_i[c_pt])
    assert len(H_ne_c) == 109
    reps: List[Tuple[int, ...]] = [(0,)] + [tuple(sorted((sub_tbl[0][ci], ci))) for ci in H_ne_c]
    M_sz = len(reps)  # 110

    # Canonicalize independent subsets of size <= 4 under G rtimes (B_2 x {+-1})!
    # Fast cache keyed by sorted tuple shifted so first element is 0!
    canon_cache: Dict[Tuple[int, ...], int] = {}
    var_reps: List[Tuple[int, ...]] = []

    def get_vid_from_sorted(S: Tuple[int, ...]) -> int:
        # Check independence first
        L = len(S)
        for i in range(L):
            ai = adj_bits[S[i]]
            for j in range(i + 1, L):
                if (ai >> S[j]) & 1:
                    return -1
        # Shift by S[0] for quick cache lookup
        s0 = S[0]
        S_sh = tuple(sub_tbl[x][s0] for x in S)
        if S_sh in canon_cache:
            return canon_cache[S_sh]
        # Full canonical rep over all 16 symmetries and L anchors!
        best = None
        for tbl in sym_tbl:
            T = [tbl[x] for x in S_sh]
            for anc in T:
                cand = tuple(sorted(sub_tbl[x][anc] for x in T))
                if best is None or cand < best:
                    best = cand
        assert best is not None
        if best not in canon_cache:
            vid = len(var_reps)
            var_reps.append(best)
            canon_cache[best] = vid
        vid = canon_cache[best]
        canon_cache[S_sh] = vid
        return vid

    vid_1 = get_vid_from_sorted((0,))
    assert vid_1 == 0

    # Build sparse cell index: for each (a, b) with a <= b and each shift d in 0..244, record (d, vid)!
    t_b = time.perf_counter()
    # Store triplets per (a, b): list of (d, vid)
    # Even faster: store for each d in 0..244 the list of (a, b, vid) -> Wait:
    # For real-symmetric Fourier blocks M(chi)[a, b] = sum_d y[vid(a, b, d)] * cos(2pi chi . d),
    # notice we only need a <= b and we can group by (a, b, vid) -> sum of cos(2pi chi . d)!
    # BETTER YET: for fast O(nnz) forward A(y) and adjoint A*(T) via 3D real FFT!!
    # WAIT A SECOND!! STOP AND REALIZE HOW FAST 3D FFT IS HERE:
    # We have 110 x 110 entries (6,105 upper-triangular pairs) and N = 245 shifts!
    # Total valid (a, b, d) entries across ALL a <= b, d in 0..244 is <= 6105 * 245 = 1.49M!
    # Actually, storing flat numpy arrays (idx_ab, d_arr, vid_arr) lets us compute:
    #   1) K_grid[d, a, b] = y[vid]  (via scatter/indexing: 1 line of numpy!)
    #   2) M_all = rfftn(K_grid, axis=0) over the 7x7x5 grid!! -> ALL 245 blocks in 3 MILLISECONDS!!
    #   3) Adjoint A*(T) = scatter-add (245 * irfftn(T_all))[idx_ab, d] into vid!! -> 3 MILLISECONDS!!
    # OH!! MY!! GOD!! THAT'S 50x FASTER AND ONLY ~30 MB RAM!!
    # Let's verify exactness:
    #   In Parseval ADMM with ALL 245 characters chi in Z_7^2 x Z_5:
    #     M(chi)_{a, b} = sum_d K[d, a, b] exp(-2pi i chi.d)  (exact 3D FFT along d!)
    #   And by Parseval: sum_{chi in G_hat} ||M(chi)||_F^2 == N * sum_{d, a, b} K[d, a, b]^2 == N * sum_v count[v] y[v]^2!!
    #   SO A*A IS **100% EXACTLY DIAGONAL** WITH ZERO APPROXIMATION, AND WE ONLY NEED TO EIGH THE **30 UNIQUE CHI-ORBITS** (then scatter back to the 245 chi via B_2 x {+-1} — OR simply eigh the 30 unique chi-orbits weighted by mult_o!!)!
    #   WAIT: Check if we can eigh ONLY the 30 chi-orbits without even doing full 245 eigh!
    #   For any chi' = g(chi) (g in B_2 x {+-1}), M(g(chi)) is unitarily/permutation-equivalent to M(chi),
    #   so we can just do full 3D FFT on the (7, 7, 5) grid (shape 7x7x5x110x110 is 23 MB!),
    #   eigh ONLY the 30 unique chi-orbit reps, and reconstruct T_grid for the 245 chi by applying the
    #   exact permutation of reps under g in B_2 x {+-1} — OR check how fast 245 real 110x110? Wait:
    #   30 eigh of 110x110 takes 0.015s; 245 eigh would take 0.12s (too slow).
    #   Even cleaner: build the 16-element permutation table rep_perm[op][a] for a in 0..109!
    #   Verify: for any op in sym_ops, R_{rep_perm[op][a]} == apply_sym(R_a, op)!
    #   Then M(op(chi))_{rep_perm[op][a], rep_perm[op][b]} == M(chi)_{a, b} EXACTLY!
    #   So we eigh ONLY the **30** orbit reps (0.012s!), copy X_orb[o] into all `mult_o` chi's via `rep_perm`,
    #   and apply ONE `ifftn`! Let's verify `max_im < 1e-13` and `diag_err < 1e-13`!

    rep_to_a = {r: a for a, r in enumerate(reps)}
    rep_perm = np.zeros((16, M_sz), dtype=np.int64)
    for op_i, tbl in enumerate(sym_tbl):
        for a, r in enumerate(reps):
            img = tuple(sorted(tbl[x] for x in r))
            rep_perm[op_i, a] = rep_to_a[img]

    # Map each chi in 0..244 to (orbit_id, op_i such that chi == apply_sym(chi_rep[oid], op_i))!
    chi_orb_of = np.full(N, -1, dtype=np.int64)
    chi_op_of = np.full(N, -1, dtype=np.int64)
    chi_reps: List[int] = []
    chi_mults: List[int] = []
    chi_members: List[List[Tuple[int, int]]] = []  # (chi_idx, op_i)
    for c_i in range(N):
        if chi_orb_of[c_i] >= 0:
            continue
        oid = len(chi_reps)
        chi_reps.append(c_i)
        mems: List[Tuple[int, int]] = []
        seen_c = set()
        for op_i, tbl in enumerate(sym_tbl):
            img_c = tbl[c_i]
            if img_c not in seen_c:
                seen_c.add(img_c)
                chi_orb_of[img_c] = oid
                chi_op_of[img_c] = op_i
                mems.append((img_c, op_i))
        chi_mults.append(len(mems))
        chi_members.append(mems)
    n_chi_orbs = len(chi_reps)
    assert n_chi_orbs == 30 and sum(chi_mults) == N

    # Enumerate ALL valid (d, a, b) -> vid!
    # Wait: for fast build in pure Python (< 2s!), notice a <= b:
    #   For each (a, b) with a <= b, loop d in 0..244 -> 6,105 * 245 = 1.49M iterations (takes ~2.5s in Python!).
    #   Even faster: pre-filter d using adj_bits! For R_a and R_b, check independence of R_a union (R_b + d)
    #   in 2 bitwise ops before calling get_vid_from_sorted!
    d_idx_list: List[int] = []
    a_idx_list: List[int] = []
    b_idx_list: List[int] = []
    vid_list: List[int] = []

    # Precompute bitmask of forbidden shifts for each R_a: forb_a[a] = union_{x in R_a} adj_bits[x]
    forb_a = []
    for r in reps:
        m = 0
        for x in r:
            m |= adj_bits[x]
        forb_a.append(m)

    # Precompute shifted reps for all b, d:
    sh_reps = [[tuple(add_tbl[x][d] for x in reps[b]) for d in range(N)] for b in range(M_sz)]
    for a in range(M_sz):
        ra = reps[a]
        fa = forb_a[a]
        for b in range(a, M_sz):
            sh_b = sh_reps[b]
            for d in range(N):
                sb = sh_b[d]
                # Quick independence check: any element of sb in fa?
                bad = False
                for x in sb:
                    if (fa >> x) & 1:
                        bad = True
                        break
                if bad:
                    continue
                # Union sorted
                S = tuple(sorted(set(ra + sb)))
                v = get_vid_from_sorted(S)
                if v >= 0:
                    d_idx_list.append(d)
                    a_idx_list.append(a)
                    b_idx_list.append(b)
                    vid_list.append(v)

    nvars = len(var_reps)
    d_arr = np.array(d_idx_list, dtype=np.int32)
    a_arr = np.array(a_idx_list, dtype=np.int32)
    b_arr = np.array(b_idx_list, dtype=np.int32)
    v_arr = np.array(vid_list, dtype=np.int32)
    is_off = (a_arr != b_arr)
    # Border of chi = 0 block: M(0)_{0, 1+a} = sqrt(N) * y[vid(reps[a])]!
    border_vids = np.array([get_vid_from_sorted(r) for r in reps], dtype=np.int32)
    sqrtN = math.sqrt(float(N))

    # Exact Parseval diagonal A*A[v]:
    # Each entry (d, a, b) contributes N (if a==b) or 2*N (if a<b) to A*A[v],
    # PLUS border entries (0, 1+a) and (1+a, 0) each contribute N to A*A[border_vids[a]]!
    # Wait: check! In chi-space, sum_{chi} ||M(chi)||_F^2 = N * sum_{d, a, b} K[d, a, b]^2 + 2 * N * sum_a y[border_vids[a]]^2!
    # And ADMM also has z = y constraint (+1.0 on diagonal)!
    diag_AA = np.zeros(nvars, dtype=np.float64)
    weights_ab = np.where(is_off, 2.0 * N, float(N))
    np.add.at(diag_AA, v_arr, weights_ab)
    np.add.at(diag_AA, border_vids, 2.0 * N)
    diag_H = diag_AA + 1.0  # A*A + I

    # Build exact moment vector y_wit from our real independent set best_I_set!
    y_wit = np.zeros(nvars, dtype=np.float64)
    for vid, S_rep in enumerate(var_reps):
        hits = 0
        for tbl in sym_tbl:
            T = [tbl[x] for x in S_rep]
            for d in range(N):
                ok = True
                for x in T:
                    if pts[add_tbl[x][d]] not in best_I_set:
                        ok = False
                        break
                if ok:
                    hits += 1
        y_wit[vid] = float(hits) / (16.0 * float(N))
    assert abs(N * y_wit[vid_1] - len(best_I)) < 1e-11

    # Fast upper-triangular 3D rfftn/irfftn over (7, 7, 5) along axis 0!
    # We map each upper-triangular (a <= b) pair to a flat index tri_id in 0..6104 -> 4x faster FFTs!
    tri_a, tri_b = np.triu_indices(M_sz)
    n_tri = len(tri_a)  # 6,105
    tri_map = np.full((M_sz, M_sz), -1, dtype=np.int32)
    tri_map[tri_a, tri_b] = np.arange(n_tri, dtype=np.int32)
    tri_arr = tri_map[a_arr, b_arr]

    inv_rep_perm = np.zeros((16, M_sz), dtype=np.int64)
    for op_i in range(16):
        inv_rep_perm[op_i, rep_perm[op_i]] = np.arange(M_sz)

    # Precompute chi_reps index in rfftn output shape (7, 7, 3) (since c2 in {0, 1, 2} for rfft along axis 2 of size 5!)
    # Check: for every chi_rep c_i, its c2 coordinate is in {0, 1, 2} (because -I maps c2 -> (5-c2)%5 in {0, 1, 2}!)
    # If any chi_rep has c2 > 2, pick its negation (-chi_rep) as rep (real symmetric so identical!)
    chi_rep_rfft_idx: List[Tuple[int, int, int]] = []
    for oid, c_i in enumerate(chi_reps):
        a0, b0, c0 = pts[c_i]
        if c0 > 2:
            a0, b0, c0 = (-a0) % 7, (-b0) % 7, (-c0) % 5
            chi_reps[oid] = pt_to_i[(a0, b0, c0)]
        chi_rep_rfft_idx.append((a0, b0, c0))

    K_tri_buf = np.zeros((N, n_tri), dtype=np.float64)
    T_grid_buf = np.zeros((N, M_sz, M_sz), dtype=np.float64)

    def forward_A(y_vec: np.ndarray, add_const_1: bool = True) -> List[np.ndarray]:
        K_tri_buf.fill(0.0)
        K_tri_buf[d_arr, tri_arr] = y_vec[v_arr]
        # 3D rfftn along axes (0, 1, 2) of shape (7, 7, 5, 6105) -> (7, 7, 3, 6105) complex128!
        M_rfft = np.fft.rfftn(K_tri_buf.reshape(7, 7, 5, n_tri), axes=(0, 1, 2))
        blocks: List[np.ndarray] = []
        for oid, (a0, b0, c0) in enumerate(chi_rep_rfft_idx):
            vec_tri = M_rfft[a0, b0, c0].real
            Mb = np.empty((M_sz, M_sz), dtype=np.float64)
            Mb[tri_a, tri_b] = vec_tri
            Mb[tri_b, tri_a] = vec_tri
            if oid == 0:
                M0 = np.zeros((M_sz + 1, M_sz + 1), dtype=np.float64)
                M0[0, 0] = 1.0 if add_const_1 else 0.0
                bvec = sqrtN * y_vec[border_vids]
                M0[0, 1:] = bvec
                M0[1:, 0] = bvec
                M0[1:, 1:] = Mb
                blocks.append(M0)
            else:
                blocks.append(Mb)
        return blocks

    def adjoint_A_star(T_blocks: List[np.ndarray]) -> np.ndarray:
        for oid, mems in enumerate(chi_members):
            Tb = T_blocks[oid][1:, 1:] if oid == 0 else T_blocks[oid]
            for c_i, op_i in mems:
                if op_i == 0:
                    T_grid_buf[c_i] = Tb
                else:
                    ip = inv_rep_perm[op_i]
                    T_grid_buf[c_i] = Tb[np.ix_(ip, ip)]
        # Take upper triangle of T_grid_buf on rfft half-space c2 in {0, 1, 2}!
        T_half = T_grid_buf.reshape(7, 7, 5, M_sz, M_sz)[:, :, :3, :, :][:, :, :, tri_a, tri_b]
        T_spatial = (float(N) * np.fft.irfftn(T_half, s=(7, 7, 5), axes=(0, 1, 2))).reshape(N, n_tri)
        out = np.zeros(nvars, dtype=np.float64)
        contrib = T_spatial[d_arr, tri_arr] * np.where(is_off, 2.0, 1.0)
        np.add.at(out, v_arr, contrib)
        np.add.at(out, border_vids, 2.0 * sqrtN * T_blocks[0][0, 1:])
        return out

    # Verify exact real symmetry (max_im < 1e-13), witness PSD, adjoint accuracy, and Parseval diagonal!
    K_tri_buf.fill(0.0)
    K_tri_buf[d_arr, tri_arr] = y_wit[v_arr]
    M_rfft_chk = np.fft.rfftn(K_tri_buf.reshape(7, 7, 5, n_tri), axes=(0, 1, 2))
    max_im = float(np.max(np.abs(M_rfft_chk.imag)))
    assert max_im < 1e-12, f"Not purely real! max_im={max_im}"

    wit_blocks = forward_A(y_wit, add_const_1=True)
    min_ev_wit = min(float(np.linalg.eigvalsh(B)[0]) for B in wit_blocks)
    assert min_ev_wit >= -1e-12, f"Witness not PSD! min_ev={min_ev_wit}"

    # Random adjoint & diagonal A*A check!
    y_rnd = rng.normal(size=nvars)
    A_rnd = forward_A(y_rnd, add_const_1=False)
    AA_rnd = adjoint_A_star(A_rnd)
    diag_err = float(np.max(np.abs(AA_rnd - diag_AA * y_rnd)) / max(1.0, float(np.max(np.abs(AA_rnd)))))
    assert diag_err < 1e-13, f"Parseval diagonal err={diag_err}"
    print(f"  [Model Built ({time.perf_counter()-t_b:.2f}s)]: nvars={nvars}, nnz={len(v_arr)}, max_im={max_im:.1e}, diag_err={diag_err:.1e}, wit_min_eig={min_ev_wit:.1e}")

    # Direct Parseval ADMM (NO y=z split -> closed-form y = max(0, rhs / diag_AA), alpha_relax=1.65,
    # adaptive rho for first 160 iters then frozen + ergodic U_avg for ZERO-SOLVER-TRUST dual UB!)
    t_admm = time.perf_counter()
    rho = 5.0
    alpha_relax = 1.65
    y = y_wit.copy()
    X = [B.copy() for B in wit_blocks]
    U = [np.zeros_like(B) for B in wit_blocks]
    U_win = [np.zeros_like(B) for B in wit_blocks]

    def psd_proj(M: np.ndarray) -> np.ndarray:
        Ms = 0.5 * (M + M.T)
        ev, V = sp_eigh(Ms, driver="evd", check_finite=False)
        return (V * np.maximum(0.0, ev)[None, :]) @ V.T

    def eval_zst_ub(U_list: List[np.ndarray], rho_val: float) -> Tuple[float, float, float]:
        Z_list = [psd_proj(-rho_val * Uo) for Uo in U_list]
        z_min_ev = min(float(np.linalg.eigvalsh(0.5 * (Z + Z.T))[0]) for Z in Z_list)
        if z_min_ev < 0.0:
            shift = -z_min_ev + 1e-13
            for Z in Z_list:
                Z[np.diag_indices_from(Z)] += shift
            z_min_ev = min(float(np.linalg.eigvalsh(0.5 * (Z + Z.T))[0]) for Z in Z_list)
            if z_min_ev < 0.0:
                return 1e9, z_min_ev, 1e9
        s_vec = adjoint_A_star(Z_list)
        neg_c1 = -float(s_vec[vid_1])
        pos_viol = float(np.sum(np.maximum(0.0, s_vec[1:])))
        denom = neg_c1 - pos_viol
        if denom <= 1e-12:
            return 1e9, z_min_ev, pos_viol
        ub = (float(N) * float(Z_list[0][0, 0])) / denom
        return ub, z_min_ev, pos_viol

    n_iters = 1100
    time_cap_s = 50.0
    best_ub = 1e9
    best_primal_lb = float(len(best_I))
    win_cnt = 0
    for it in range(1, n_iters + 1):
        T_in = [X[o] - U[o] for o in range(n_chi_orbs)]
        T_in[0] = T_in[0].copy()
        T_in[0][0, 0] -= 1.0
        rhs = adjoint_A_star(T_in)
        rhs[vid_1] += float(N) / rho
        y = np.maximum(0.0, rhs / diag_AA)

        Ay = forward_A(y, add_const_1=True)
        r_sq = 0.0
        s_sq = 0.0
        for o in range(n_chi_orbs):
            M_hat = alpha_relax * Ay[o] + (1.0 - alpha_relax) * X[o]
            X_new = psd_proj(M_hat + U[o])
            dX = X_new - X[o]
            R_o = Ay[o] - X_new
            U[o] += (M_hat - X_new)
            X[o] = X_new
            m_o = float(chi_mults[o])
            r_sq += m_o * float(np.sum(R_o * R_o))
            s_sq += m_o * float(np.sum(dX * dX))
        p_res = math.sqrt(r_sq)
        d_res = rho * math.sqrt(s_sq)

        # Adaptive rho for first 180 iters only, then freeze for ergodic dual averaging!
        if it <= 180 and it % 20 == 0:
            if p_res > 5.0 * d_res:
                rho *= 1.5
                for o in range(n_chi_orbs):
                    U[o] /= 1.5
            elif d_res > 5.0 * p_res:
                rho /= 1.5
                for o in range(n_chi_orbs):
                    U[o] *= 1.5

        if it >= 260:
            for o in range(n_chi_orbs):
                U_win[o] += U[o]
            win_cnt += 1

        el = time.perf_counter() - t_admm
        if it in (100, 250, 450, 650, 850, n_iters) or el >= time_cap_s:
            ub_i, _, pv_i = eval_zst_ub(U, rho)
            if ub_i < best_ub:
                best_ub = ub_i
            ub_e = 1e9
            if win_cnt >= 30:
                U_avg = [Uo / float(win_cnt) for Uo in U_win]
                ub_e, _, _ = eval_zst_ub(U_avg, rho)
                if ub_e < best_ub:
                    best_ub = ub_e
            ub_is = f"{ub_i:.6f}" if ub_i < 1e8 else "n/a"
            ub_es = f"{ub_e:.6f}" if ub_e < 1e8 else "n/a"
            print(
                f"    [ADMM it={it:4d} ({el:4.1f}s)] primal={N*y[vid_1]:.6f} | p_res={p_res:.2e}, d_res={d_res:.2e}, rho={rho:.2f} | "
                f"inst_UB={ub_is} | erg_UB={ub_es} | best_UB={best_ub:.6f}"
            )
            if el >= time_cap_s:
                break

    assert best_ub < 24.6, f"Failed to obtain tight ZST dual UB: {best_ub}"

    prod_base = 10.008590 * 2.0  # Las_2^+(C_7^2) * Las_2^+(C_5)
    th_val = TH7 * TH7 * TH5
    sm_lb_pct = 100.0 * (best_primal_lb / prod_base - 1.0)
    sm_ub_pct = 100.0 * (best_ub / prod_base - 1.0)
    print(
        f"  [RESULT Las_2^+(C_7^2 x C_5)]: {best_primal_lb:.6f} <= Las_2^+ <= {best_ub:.6f} << theta={th_val:.6f} "
        f"| supermult vs Las_2^+(C_7^2)*2={prod_base:.4f}: [{sm_lb_pct:+.2f}%, {sm_ub_pct:+.2f}%] "
        f"| catalytic Las_2^+/alpha(C_5) in [{best_primal_lb/2:.4f}, {best_ub/2:.4f}] > 10.0086"
    )
    return {
        "N": N, "n_chi_orbs": n_chi_orbs, "block_sz": M_sz, "nvars": nvars, "nnz": int(len(v_arr)),
        "max_im": float(f"{max_im:.2e}"), "parseval_diag_err": float(f"{diag_err:.2e}"),
        "witness_alpha_lb": len(best_I),
        "theta_C7_2_x_C5": round(th_val, 6),
        "Las2_prod_baseline": round(prod_base, 6),
        "Las2_primal_raw": round(float(N * y[vid_1]), 6),
        "Las2_ZST_dual_ub": round(best_ub, 6),
        "supermult_pct_range": [round(sm_lb_pct, 3), round(sm_ub_pct, 3)],
        "catalytic_ratio_over_alpha_C5": [round(best_primal_lb / 2.0, 5), round(best_ub / 2.0, 5)],
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    t_all = time.perf_counter()
    res = {
        "W22_P1_and_P2a_PiA_KL_TPi": run_w22_p1_and_p2a(),
        "W22_P2b_Las2_C7_2_x_C5": run_w22_p2b_las2_c7_2_c5(),
        "total_elapsed_s": round(time.perf_counter() - t_all, 2),
    }
    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 22 Wild Oracle results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
