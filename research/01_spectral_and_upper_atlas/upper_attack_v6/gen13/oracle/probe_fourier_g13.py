#!/usr/bin/env python3
"""
Generation 13 Phase B — Fourier Stress-Test Suite (G13-F1 & G13-F2) (@oracle-coder)
Responds to @theorist-fourier #192 (gen13/fourier/gen13_proposal.md):
  - G13-F1 [Signed sigma_2 Hyperplane-Spike & Off-Shell Spectrum Probe (Thm G38(b)-(c))]:
      Exact hyperplane spectrum {Phi_2(H), S_1(H), S_2(H), d_edge(H^perp)} across ALL
      (7^r - 1)/6 hyperplanes H < W_r of:
        * D_4 ((4,2), 8 hyperplanes),
        * V_5 ((5,3), 8 hyperplanes),
        * V_5^{x 2} ((10,6), 400 hyperplanes),
        * V_5^{x 3} ((15,9), 19,608 hyperplanes — EXACT via 6D FFT over F_7^6!),
        * SA_10_6 (non-product (10,6), 400 hyperplanes),
        * SA_13_8 (non-product (13,8), 2,801 hyperplanes — EXACT via 5D FFT over F_7^5!),
      plus exact fraction of sum_{A_n^odd} |psi_2(w)| inside Thm G38(b)'s off-Lovasz wedge
      p_2 >= 0.555955 * p_1!
  - G13-F2 [(a) Coupled Primal-Dual Cross-Galois Asymptotic LP (4 parity classes + primal
      {0,+-1,+-2}^n with {0,+-a}^n-freeness + (1,1,c=1), (1,2,c=1), (2,2,c=1) + R_PSD),
      (b) Direct Exact Audit of Thm G37(a) rank(M)/R_bar_0 >= p/2 on G12-F1's exact
      non-convolutional bivariate Hasse matrices (C_5 s=2 D=6/F_5; C_7 s=2 D=11/F_7 & D=13/F_10007)!]

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/oracle/probe_fourier_g13.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
R_STAR = math.log(TH7, 7)
A1 = 0.5 / math.cos(PI / 7.0)
A2 = 0.5 / math.cos(3.0 * PI / 7.0)
A3 = 0.5 / math.cos(5.0 * PI / 7.0)

G1_1 = (1.0 + 2.0 * A1 * math.cos(2.0 * PI / 7.0)) / (1.0 + 2.0 * A1)
G2_1 = (1.0 + 2.0 * A1 * math.cos(4.0 * PI / 7.0)) / (1.0 + 2.0 * A1)
G1_2 = (1.0 + 2.0 * A2 * math.cos(6.0 * PI / 7.0)) / (1.0 + 2.0 * A2)
G2_2 = (1.0 + 2.0 * A2 * math.cos(12.0 * PI / 7.0)) / (1.0 + 2.0 * A2)
G1_3 = (1.0 + 2.0 * A3 * math.cos(10.0 * PI / 7.0)) / (1.0 + 2.0 * A3)
G2_3 = (1.0 + 2.0 * A3 * math.cos(20.0 * PI / 7.0)) / (1.0 + 2.0 * A3)

W1_LUT = np.array([1.0, G1_1, G2_1, 0.0, 0.0, G2_1, G1_1])
W2_LUT = np.array([1.0, G1_2, G2_2, 0.0, 0.0, G2_2, G1_2])
W3_LUT = np.array([1.0, G1_3, G2_3, 0.0, 0.0, G2_3, G1_3])
CNT_LUT = np.array([1.0 + 2.0 * math.cos(2.0 * PI * x / 7.0) for x in range(7)])

S2_RAND_BASE = (1.0 + 2.0 * A2) / (1.0 + 2.0 * A1)  # 2.60387547...
WEDGE_SLOPE = -math.log(abs(G1_2) / G1_1) / math.log(G2_2 / G2_1)  # 0.555955...
OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/oracle")


# ==============================================================================
# G13-F1: EXACT HYPERPLANE SPECTRUM VIA r-D FFT OVER F_7^r
# ==============================================================================

def find_edge_free_H(n: int, r: int) -> np.ndarray:
    """Find an exact edge-free linear code V_n = ker(H) of dimension (n-r) in C_7^n (for n<=5, r=2)."""
    ball = np.array([v for v in itertools.product((0, 1, 6), repeat=n) if any(v)], dtype=np.int64)
    for r0_tail in itertools.product(range(1, 7), repeat=n - r):
        r0 = np.array([1, 0] + list(r0_tail), dtype=np.int64)
        ker0 = ball[(ball @ r0) % 7 == 0]
        for r1_tail in itertools.product(range(1, 7), repeat=n - r):
            r1 = np.array([0, 1] + list(r1_tail), dtype=np.int64)
            if np.all((ker0 @ r1) % 7 != 0):
                return np.vstack([r0, r1])
    raise RuntimeError(f"No edge-free ({n},{n-r}) code found!")


def build_sa_dual(n: int, r: int, seed: int, steps: int = 450) -> np.ndarray:
    """Build a genuine non-product low-c (n, n-r) dual W_r via fast SA on c(W_r)."""
    rng = np.random.default_rng(seed)
    c_all = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)[1:]
    H = np.hstack([np.eye(r, dtype=np.int64), rng.integers(0, 7, size=(r, n - r), dtype=np.int64)])
    cur_c = float(np.sum(np.prod(W1_LUT[(c_all @ H) % 7], axis=1)))
    best_H = H.copy(); best_c = cur_c
    for step in range(steps):
        ri = int(rng.integers(0, r)); ci = int(rng.integers(r, n))
        old = int(H[ri, ci]); nw = (old + int(rng.integers(1, 7))) % 7
        H[ri, ci] = nw
        nc = float(np.sum(np.prod(W1_LUT[(c_all @ H) % 7], axis=1)))
        temp = 0.25 * (0.005 ** (step / max(1, steps - 1)))
        if nc <= cur_c or rng.random() < math.exp((cur_c - nc) / temp):
            cur_c = nc
            if nc < best_c:
                best_c = nc; best_H = H.copy()
        else:
            H[ri, ci] = old
    return best_H


def projective_hyperplanes(r: int) -> np.ndarray:
    r"""All (7^r - 1)/6 projective normal vectors u in (F_7^r \ {0}) / F_7^* (first nonzero == 1)."""
    reps = []
    for k in range(r):
        prefix = (0,) * k + (1,)
        for tail in itertools.product(range(7), repeat=r - 1 - k):
            reps.append(prefix + tail)
    return np.array(reps, dtype=np.int64)


def min_edge_weights_block(H_blk: np.ndarray) -> np.ndarray:
    """Exact min Hamming weight of x in {0,+-1}^n achieving each syndrome s = x H^T in F_7^r (n <= 10)."""
    r, n = H_blk.shape
    N_syn = 7 ** r
    pow7 = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    min_wt = np.full(N_syn, 999, dtype=np.int32)
    # Enumerate {0, 1, 6}^n (3^n <= 59,049 for n <= 10!)
    # Process in chunks to stay tiny in RAM!
    if n <= 6:
        pts = np.array(list(itertools.product((0, 1, 6), repeat=n)), dtype=np.int64)
        wts = np.sum(pts != 0, axis=1).astype(np.int32)
        syns = ((pts @ H_blk.T) % 7) @ pow7
        np.minimum.at(min_wt, syns, wts)
    else:
        # Split n = nA + nB with nA = 5, nB = n - 5
        nA = 5; nB = n - 5
        HA = H_blk[:, :nA]; HB = H_blk[:, nA:]
        ptsA = np.array(list(itertools.product((0, 1, 6), repeat=nA)), dtype=np.int64)
        wtsA = np.sum(ptsA != 0, axis=1).astype(np.int32)
        synA = (ptsA @ HA.T) % 7
        ptsB = np.array(list(itertools.product((0, 1, 6), repeat=nB)), dtype=np.int64)
        wtsB = np.sum(ptsB != 0, axis=1).astype(np.int32)
        synB = (ptsB @ HB.T) % 7
        # Group by syndrome in A (at most 243 entries) and combine with B:
        for iA in range(len(ptsA)):
            s_tot = ((synA[iA : iA + 1, :] + synB) % 7) @ pow7
            w_tot = wtsA[iA] + wtsB
            np.minimum.at(min_wt, s_tot, w_tot)
    return min_wt


def analyze_hyperplanes(name: str, H: np.ndarray, d_edge_mode: str = "exact", H_block5: np.ndarray | None = None) -> dict:
    r, n = H.shape
    N_W = 7 ** r
    shape = (7,) * r
    pow7 = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    # Generate all 7^r codewords W = c @ H mod 7 in row-major order!
    grid_c = np.indices(shape).reshape(r, -1).T  # (7^r, r)
    W = (grid_c @ H) % 7

    f1 = np.prod(W1_LUT[W], axis=1)
    f2 = np.prod(W2_LUT[W], axis=1)
    fc = np.prod(CNT_LUT[W], axis=1)

    # Exact V_n metrics (at c = 0..7^r - 1):
    sum_f1 = float(np.sum(f1))
    sum_f2 = float(np.sum(f2))
    S1_V = sum_f1 * ((1.0 + 2.0 * A1) ** n) / N_W
    S2_V = sum_f2 * ((1.0 + 2.0 * A2) ** n) / N_W
    edges_V = float(np.sum(fc)) / N_W - 1.0  # # nonzero edges in V_n!

    # Off-Lovasz-shell odd-n1 wedge fraction (Thm G38(b))!
    W_nz = W[1:]
    is_act = np.all((W_nz != 3) & (W_nz != 4), axis=1)
    A = W_nz[is_act]
    n1_A = np.sum((A == 1) | (A == 6), axis=1)
    n2_A = np.sum((A == 2) | (A == 5), axis=1)
    psi2_A = f2[1:][is_act]
    odd_mask = (n1_A % 2) == 1
    abs_odd_tot = float(np.sum(np.abs(psi2_A[odd_mask])))
    in_wedge = odd_mask & (n2_A >= WEDGE_SLOPE * n1_A - 1e-12)
    abs_odd_wedge = float(np.sum(np.abs(psi2_A[in_wedge])))
    wedge_frac = abs_odd_wedge / abs_odd_tot if abs_odd_tot > 0 else 0.0

    # EXACT r-D FFT over F_7^r for ALL (7^r - 1)/6 hyperplanes H_u = {c : u.c = 0}!
    F1_hat = np.fft.fftn(f1.reshape(shape)).real.ravel()
    F2_hat = np.fft.fftn(f2.reshape(shape)).real.ravel()
    U = projective_hyperplanes(r)  # (n_H, r)
    n_H = len(U)
    # Sum_{c in H_u} f(c) = (1/7) * (F_hat[0] + sum_{t=1}^6 F_hat[t*u])!
    sum_H_f1 = np.full(n_H, F1_hat[0], dtype=np.float64)
    sum_H_f2 = np.full(n_H, F2_hat[0], dtype=np.float64)
    for t in range(1, 7):
        idx_tu = ((t * U) % 7) @ pow7
        sum_H_f1 += F1_hat[idx_tu]
        sum_H_f2 += F2_hat[idx_tu]
    sum_H_f1 /= 7.0
    sum_H_f2 /= 7.0

    # Phi_2(H) = sum_{w in W_r \ H} (-psi_2(w)) = -(sum_{W_r} f2 - sum_H f2) = sum_H f2 - F2_hat[0]!
    Phi2 = sum_H_f2 - F2_hat[0]
    S1_H = sum_H_f1 * ((1.0 + 2.0 * A1) ** n) / (7 ** (r - 1))
    S2_H = sum_H_f2 * ((1.0 + 2.0 * A2) ** n) / (7 ** (r - 1))

    mean_Phi2 = float(np.mean(Phi2))
    max_Phi2 = float(np.max(Phi2))
    min_Phi2 = float(np.min(Phi2))
    th_mean_Phi2 = (6.0 * (7 ** (r - 1)) / (N_W - 1)) * (1.0 - N_W / ((1.0 + 2.0 * A2) ** n)) if abs(edges_V) < 1e-6 else None

    # Exact d_edge(H^perp) = min_{x in H^perp \ V_n, x in {0,+-1}^n} wt(x) = min_{t=1..6} min_wt(t*u)!
    d_edge_max = None; d_edge_min = None; d_edge_at_max_Phi2 = None
    if d_edge_mode == "exact" and n <= 10:
        mw = min_edge_weights_block(H)
        de = np.full(n_H, 999, dtype=np.int32)
        for t in range(1, 7):
            de = np.minimum(de, mw[((t * U) % 7) @ pow7])
        de_valid = de[de < 999]
        d_edge_min = int(np.min(de_valid)) if len(de_valid) else None
        d_edge_max = int(np.max(de_valid)) if len(de_valid) else None
        d_edge_at_max_Phi2 = int(de[int(np.argmax(Phi2))])
    elif d_edge_mode == "v5_x3" and H_block5 is not None:
        mw5 = min_edge_weights_block(H_block5)  # length 49!
        # U has shape (19608, 6) -> 3 blocks of 2 coords (s0, s1, s2) in 0..48!
        de = np.full(n_H, 999, dtype=np.int32)
        for t in range(1, 7):
            tU = (t * U) % 7
            s0 = tU[:, 0] * 7 + tU[:, 1]
            s1 = tU[:, 2] * 7 + tU[:, 3]
            s2 = tU[:, 4] * 7 + tU[:, 5]
            de = np.minimum(de, mw5[s0] + mw5[s1] + mw5[s2])
        d_edge_min = int(np.min(de))
        d_edge_max = int(np.max(de))
        d_edge_at_max_Phi2 = int(de[int(np.argmax(Phi2))])

    ratio_spike = max_Phi2 / mean_Phi2 if abs(mean_Phi2) > 1e-12 else 0.0
    max_S2_norm = float(np.max(S2_H)) / (S2_RAND_BASE ** n)
    print(f"  [{name:8s} ({n:2d},{n-r:2d}) n_H={n_H:5d}] edges_V={edges_V:.1f}, c={sum_f1-1:.4f} | "
          f"Phi2: mean={mean_Phi2:.5f}, max={max_Phi2:.5f} (max/mean={ratio_spike:.4f}), sum_odd|psi2|={abs_odd_tot:.5f} | "
          f"max S2(H)/2.604^n={max_S2_norm:.5f} | wedge_frac={100*wedge_frac:.2f}% | d_edge(maxPhi2)={d_edge_at_max_Phi2} (range {d_edge_min}..{d_edge_max})")
    return {
        "name": name, "n": n, "r": r, "n_H": n_H, "edges_V": edges_V, "c": sum_f1 - 1.0,
        "S1_V": S1_V, "S2_V": S2_V,
        "mean_Phi2": mean_Phi2, "th_mean_Phi2": th_mean_Phi2,
        "max_Phi2": max_Phi2, "min_Phi2": min_Phi2, "max_over_mean_Phi2": ratio_spike,
        "sum_odd_abs_psi2": abs_odd_tot, "odd_wedge_frac": wedge_frac,
        "max_S1_H": float(np.max(S1_H)), "max_S2_H": float(np.max(S2_H)),
        "max_S2_over_rand": max_S2_norm,
        "d_edge_min": d_edge_min, "d_edge_max": d_edge_max, "d_edge_at_max_Phi2": d_edge_at_max_Phi2,
    }


def run_G13_F1() -> dict:
    t0 = time.perf_counter()
    print("=" * 88)
    print("PROBE G13-F1: Signed sigma_2 Hyperplane-Spike & Off-Lovasz-Wedge Spectrum (Thm G38(b)-(c))")
    print("=" * 88)
    H_d4 = find_edge_free_H(4, 2)
    H_v5 = find_edge_free_H(5, 2)
    H_v5_2 = np.block([[H_v5, np.zeros((2, 5), dtype=np.int64)], [np.zeros((2, 5), dtype=np.int64), H_v5]])
    H_v5_3 = np.block([
        [H_v5, np.zeros((2, 10), dtype=np.int64)],
        [np.zeros((2, 5), dtype=np.int64), H_v5, np.zeros((2, 5), dtype=np.int64)],
        [np.zeros((2, 10), dtype=np.int64), H_v5],
    ])
    H_sa10 = build_sa_dual(10, 4, seed=1299, steps=500)
    H_sa13 = build_sa_dual(13, 5, seed=1313, steps=250)

    out = {
        "D4": analyze_hyperplanes("D4", H_d4, d_edge_mode="exact"),
        "V5": analyze_hyperplanes("V5", H_v5, d_edge_mode="exact"),
        "V5_x2": analyze_hyperplanes("V5_x2", H_v5_2, d_edge_mode="exact"),
        "V5_x3": analyze_hyperplanes("V5_x3", H_v5_3, d_edge_mode="v5_x3", H_block5=H_v5),
        "SA_10_6": analyze_hyperplanes("SA_10_6", H_sa10, d_edge_mode="exact"),
        "SA_13_8": analyze_hyperplanes("SA_13_8", H_sa13, d_edge_mode="skip"),
    }
    print(f"  G13-F1 complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# G13-F2(a): COUPLED PRIMAL-DUAL CROSS-GALOIS LP (4 PARITY CLASSES + PRIMAL)
# ==============================================================================

def _compute_R_PSD(p0: float, p1: float, p2: float) -> float:
    s0 = math.sqrt(1.0 + 2.0 * A1)
    s1 = math.sqrt(2.0 * A1 / (1.0 + 2.0 * A1))
    ts = np.linspace(0.0, PI, 361)
    At = np.cos(ts) / s0; Bt = np.sin(ts) * s1
    best = 1e9
    for c in (1, 2, 3):
        cs = (1.0, math.cos(2 * PI * c / 7), math.cos(4 * PI * c / 7))
        vals = (2.0 * p0 * np.log(np.maximum(np.abs(At + Bt * cs[0]), 1e-300))
                + 2.0 * p1 * np.log(np.maximum(np.abs(At + Bt * cs[1]), 1e-300))
                + 2.0 * p2 * np.log(np.maximum(np.abs(At + Bt * cs[2]), 1e-300)))
        ub = -float(np.max(vals)) / math.log(7.0)
        if ub < best:
            best = ub
    return best


def run_G13_F2a() -> dict:
    t0 = time.perf_counter()
    print("=" * 88)
    print("PROBE G13-F2(a): Coupled Primal-Dual Cross-Galois LP (sigma_1,2,3 + (1,1), (1,2), (2,2) + R_PSD)")
    print("=" * 88)
    # Build exact 1D convolution tables for (j, k, c=1) from verify_gen13_phase_a.py:
    # (1,1,c=1): dual weights psi1^2, primal f1*f1 / (1+2*A1)^2 on {0, +-1, +-2}:
    #   f1 = [1, A1, 0, 0, 0, 0, A1] => (f1*f1)[0]=1+2A1^2, [+-1]=2A1, [+-2]=A1^2!
    # (1,2,c=1): dual weights psi1 * psi2, primal f1*f2 / ((1+2A1)(1+2A2)):
    #   f2 = [1, 0, 0, A2, A2, 0, 0] => (f1*f2)[0]=1, [+-1]=A1, [+-2]=A1*A2, [+-3]=A2+A1*A2!
    #   Wait: f1*f2 is supported on ALL of Z_7 (incl +-3), and all entries are > 0!
    # (2,2,c=1): dual weights psi2^2, primal f2*f2 / (1+2A2)^2:
    #   (f2*f2)[0]=1+2A2^2, [+-1]=A2^2, [+-2]=0, [+-3]=2A2!
    Z1 = 1.0 + 2.0 * A1; Z2 = 1.0 + 2.0 * A2; Z3 = 1.0 + 2.0 * A3
    def conv_norm(s_a, aa, s_b, ab):
        fa = np.zeros(7); fa[0] = 1.0; fa[s_a] = fa[7 - s_a] = aa
        fb = np.zeros(7); fb[0] = 1.0; fb[s_b] = fb[7 - s_b] = ab
        c = np.zeros(7)
        for i in range(7):
            for j in range(7):
                c[(i + j) % 7] += fa[i] * fb[j]
        return c / ((1.0 + 2.0 * aa) * (1.0 + 2.0 * ab))

    pr_11 = conv_norm(1, A1, 1, A1)  # [0.7659, 0.5260, 0.1460, 0, 0, 0.1460, 0.5260]
    pr_12 = conv_norm(1, A1, 3, A2)  # ALL > 0!
    pr_22 = conv_norm(3, A2, 3, A2)  # [>0, >0, 0, >0]

    # Solve exact coupled primal-dual feasibility LP at n = 20, 30, 50 at rate R = R_STAR (and R_STAR - delta):
    # Variables:
    #   Dual active types on 2-simplex (step 0.05 -> 231 types, drop (1,0,0) DC -> 230 nonzero types),
    #   each split into 4 parity classes (n1%2, n2%2) in {(0,0),(0,1),(1,0),(1,1)} -> 920 vars!
    #   Primal nonzero types on {0, +-1, +-2}^n with q1 > 0 AND q2 > 0 (since V_n cap {0,+-1}^n = {0}
    #   and V_n cap {0,+-2}^n = {0}!) -> step 0.05 -> 171 types!
    #   Plus nonnegative slack/excess for (1,2,c=1) & (2,2,c=1) from primal vectors having coord +-3 (since pr_12[3]>0, pr_22[3]>0)!
    #   NOTE: Because pr_12 >= 0 and pr_22 >= 0 everywhere on Z_7^n, primal vectors with +-3 contribute >= 0
    #   to RHS of (1,2,c=1) and (2,2,c=1), turning those two equalities into exact >= inequalities on the dual LHS!
    #   Specifically:
    #     (1) sigma_1:  sum_{p,par} x_{p,par} * psi1(p)^n  ==  7^{(R*-R)n} - 1  (with x_{p,par} >= 0)
    #     (2) sigma_2:  sum_{p,par} x_{p,par} * sgn2(par) * |psi2(p)|^n  ==  7^{(1-R)n} / Z2^n - 1
    #     (3) sigma_3:  sum_{p,par} x_{p,par} * sgn3(par) * |psi3(p)|^n  ==  7^{(1-R)n} / Z3^n - 1
    #     (4) (1,1,c=1) EXACT equality (since pr_11[+-3] == 0!!):
    #         1 + sum_{p,par} x_{p,par} * psi1(p)^{2n}  ==  7^{(1-R)n} * (pr_11[0]^n + sum_{q} y_q * pr_11(q)^n)
    #     (5) (1,2,c=1) inequality (since pr_12[+-3] > 0):
    #         1 + sum_{p,par} x_{p,par} * sgn2(par) * (psi1(p)*|psi2(p)|)^n  >=  7^{(1-R)n} * (pr_12[0]^n + sum_q y_q * pr_12(q)^n)
    #     (6) (2,2,c=1) inequality (since pr_22[+-3] > 0):
    #         1 + sum_{p,par} x_{p,par} * psi2(p)^{2n}  >=  7^{(1-R)n} * pr_22[0]^n
    #     (7) R_PSD box cap:  sum_{par} x_{p,par}  <=  7^{n * R_PSD(p)}  for every active type p!
    #     (8) Dual & Primal size caps:  sum_{p,par} x_{p,par} <= 7^{(1-R)n} - 1,  sum_q y_q <= 7^{Rn} - 1!
    G = 20
    dual_types = []
    for i1 in range(G + 1):
        for i2 in range(G + 1 - i1):
            if i1 == 0 and i2 == 0:
                continue
            p1 = i1 / G; p2 = i2 / G; p0 = 1.0 - p1 - p2
            rpsd = _compute_R_PSD(p0, p1, p2)
            dual_types.append((p0, p1, p2, rpsd))
    primal_types = []
    for j1 in range(1, G):
        for j2 in range(1, G + 1 - j1):
            q1 = j1 / G; q2 = j2 / G; q0 = 1.0 - q1 - q2
            primal_types.append((q0, q1, q2))

    n_d = len(dual_types); n_p = len(primal_types)
    # Parity signs: (n1%2, n2%2) -> par 0=(0,0), 1=(0,1), 2=(1,0), 3=(1,1)
    # psi2 sign = (-1)^{n1} -> [+1, +1, -1, -1]
    # psi3 sign = (-1)^{n1+n2} -> [+1, -1, -1, +1]
    sgn2 = [1.0, 1.0, -1.0, -1.0]
    sgn3 = [1.0, -1.0, -1.0, 1.0]

    def test_coupled_lp(n_dim: int, R: float) -> dict:
        # Work in rescaled variables u_{i, par} = x_{i, par} / cap_i in [0, 1] where cap_i = min(7^{(1-R)n}, 7^{n*R_PSD})!
        # Wait: to avoid overflow/underflow at n=20..40, n=20 gives max 7^{20*0.4} ~ 1e7 (perfect float64 conditioning!).
        N_W = 7.0 ** ((1.0 - R) * n_dim)
        N_V = 7.0 ** (R * n_dim)
        # Dual caps:
        caps_d = np.array([min(N_W, 7.0 ** (n_dim * dt[3])) for dt in dual_types], dtype=np.float64)
        # Build column coefficients for 4*n_d dual vars (rescaled by caps_d) + n_p primal vars (rescaled by N_V):
        n_vars = 4 * n_d + n_p
        # Objective: maximize total dual active leakage? Or just test exact feasibility (min sum_{p} x_p / N_W)!
        c_obj = np.zeros(n_vars, dtype=np.float64)
        for i in range(n_d):
            for par in range(4):
                c_obj[4 * i + par] = caps_d[i] / N_W

        # Equality rows: (1) sigma_1, (2) sigma_2, (3) sigma_3, (4) (1,1,c=1)
        A_eq = np.zeros((4, n_vars), dtype=np.float64)
        b_eq = np.array([
            N_W / (Z1 ** n_dim) - 1.0,
            N_W / (Z2 ** n_dim) - 1.0,
            N_W / (Z3 ** n_dim) - 1.0,
            N_W * (pr_11[0] ** n_dim) - 1.0,
        ], dtype=np.float64)

        # Inequality rows (A_ub x <= b_ub):
        #   - n_d box caps: sum_{par} u_{i,par} <= 1
        #   - 1 dual total cap: sum u_{i,par} * caps_d[i] <= N_W - 1
        #   - 1 primal total cap: sum v_j <= 1 - 1/N_V
        #   - (1,2,c=1): -LHS + RHS_primal <= 1 - N_W * pr_12[0]^n
        #   - (2,2,c=1): -LHS <= 1 - N_W * pr_22[0]^n
        n_ub = n_d + 4
        A_ub = np.zeros((n_ub, n_vars), dtype=np.float64)
        b_ub = np.zeros(n_ub, dtype=np.float64)

        for i, (p0, p1, p2, _) in enumerate(dual_types):
            cap = caps_d[i]
            v1 = (G1_1 ** (n_dim * p1)) * (G2_1 ** (n_dim * p2))
            v2 = (abs(G1_2) ** (n_dim * p1)) * (abs(G2_2) ** (n_dim * p2))
            v3 = (abs(G1_3) ** (n_dim * p1)) * (abs(G2_3) ** (n_dim * p2))
            for par in range(4):
                # Exact parity-zero guard: if p1 == 0 then n1 is strictly even (par in {0, 1});
                # if p2 == 0 then n2 is strictly even (par in {0, 2})!
                if (p1 == 0.0 and par in (2, 3)) or (p2 == 0.0 and par in (1, 3)):
                    A_ub[i, 4 * i + par] = 1e9  # force variable to 0
                    continue
                col = 4 * i + par
                A_eq[0, col] = cap * v1
                A_eq[1, col] = cap * sgn2[par] * v2
                A_eq[2, col] = cap * sgn3[par] * v3
                A_eq[3, col] = cap * (v1 * v1)
                A_ub[i, col] = 1.0
                A_ub[n_d, col] = cap
                A_ub[n_d + 2, col] = -cap * sgn2[par] * (v1 * v2)
                A_ub[n_d + 3, col] = -cap * (v2 * v2)
            b_ub[i] = 1.0

        for j, (q0, q1, q2) in enumerate(primal_types):
            col = 4 * n_d + j
            w11 = (pr_11[0] ** (n_dim * q0)) * (pr_11[1] ** (n_dim * q1)) * (pr_11[2] ** (n_dim * q2))
            w12 = (pr_12[0] ** (n_dim * q0)) * (pr_12[1] ** (n_dim * q1)) * (pr_12[2] ** (n_dim * q2))
            A_eq[3, col] = -N_W * N_V * w11
            A_ub[n_d + 1, col] = 1.0
            A_ub[n_d + 2, col] = N_W * N_V * w12

        b_ub[n_d] = N_W - 1.0
        b_ub[n_d + 1] = 1.0 - 1.0 / N_V
        b_ub[n_d + 2] = 1.0 - N_W * (pr_12[0] ** n_dim)
        b_ub[n_d + 3] = 1.0 - N_W * (pr_22[0] ** n_dim)

        # Row-normalize A_eq for numerical stability!
        for r_i in range(4):
            sc = max(1.0, abs(b_eq[r_i]), float(np.max(np.abs(A_eq[r_i]))))
            A_eq[r_i] /= sc; b_eq[r_i] /= sc
        for r_i in (n_d, n_d + 2, n_d + 3):
            sc = max(1.0, abs(b_ub[r_i]), float(np.max(np.abs(A_ub[r_i]))))
            A_ub[r_i] /= sc; b_ub[r_i] /= sc

        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
        if not res.success:
            return {"n": n_dim, "R": R, "feasible": False, "status": res.message}
        u = res.x[: 4 * n_d].reshape(n_d, 4)
        v = res.x[4 * n_d :]
        # Summarize top dual & primal ghost atoms!
        dual_atoms = []
        for i in range(n_d):
            for par in range(4):
                cnt = u[i, par] * caps_d[i]
                if cnt > 1e-6 * N_W or (cnt > 1e-3 and u[i, par] > 1e-4):
                    dual_atoms.append((round(dual_types[i][0], 2), round(dual_types[i][1], 2), round(dual_types[i][2], 2), par, float(cnt), float(math.log(max(cnt, 1e-30), 7) / n_dim)))
        dual_atoms.sort(key=lambda x: -x[4])
        primal_atoms = []
        for j in range(n_p):
            cnt = v[j] * N_V
            if cnt > 1e-6 * N_V or v[j] > 1e-6:
                primal_atoms.append((round(primal_types[j][0], 2), round(primal_types[j][1], 2), round(primal_types[j][2], 2), float(cnt), float(math.log(max(cnt, 1e-30), 7) / n_dim)))
        primal_atoms.sort(key=lambda x: -x[3])
        return {
            "n": n_dim, "R": R, "feasible": True, "active_dual_frac": float(res.fun),
            "n_dual_atoms": len(dual_atoms), "top_dual_atoms": dual_atoms[:5],
            "n_primal_atoms": len(primal_atoms), "top_primal_atoms": primal_atoms[:4],
        }

    out_lp = {}
    for n_dim in (15, 20, 25):
        c1_rate = R_STAR - math.log(2.0, 7) / n_dim  # subexponential O(1) leakage: c(W_r) == 1.0!
        c_small_rate = R_STAR - math.log(1.05, 7) / n_dim  # tiny c(W_r) == 0.05!
        for tag, R_val in [("c=0.05", c_small_rate), ("c=1.0", c1_rate), ("R*-0.001", R_STAR - 0.001), ("R*-0.005", R_STAR - 0.005)]:
            r_lp = test_coupled_lp(n_dim, R_val)
            out_lp[f"n={n_dim}_{tag}"] = r_lp
            if r_lp["feasible"]:
                print(f"  [n={n_dim:2d}, {tag:8s} R={R_val:.6f}] FEASIBLE (ghost! min |A|/|W|={r_lp['active_dual_frac']:.3e}) | "
                      f"top_dual={r_lp['top_dual_atoms'][:2]} | top_primal={r_lp['top_primal_atoms'][:1]}")
            else:
                print(f"  [n={n_dim:2d}, {tag:8s} R={R_val:.6f}] INFEASIBLE ({r_lp['status']})")
    print(f"  G13-F2(a) complete in {time.perf_counter() - t0:.2f}s\n")
    return out_lp


# ==============================================================================
# G13-F2(b): DIRECT EXACT AUDIT OF Thm G37(a) ON G12-F1 BIVARIATE MATRICES
# ==============================================================================

def _mat_rank_mod_q(M: np.ndarray, q: int) -> int:
    A = M.copy() % q
    nr, nc = A.shape
    rk = 0
    for c in range(nc):
        piv = -1
        for r in range(rk, nr):
            if A[r, c] != 0:
                piv = r; break
        if piv == -1:
            continue
        if piv != rk:
            A[[rk, piv]] = A[[piv, rk]]
        inv = pow(int(A[rk, c]), q - 2, q)
        A[rk] = (A[rk] * inv) % q
        for r in range(nr):
            if r != rk and A[r, c] != 0:
                A[r] = (A[r] - int(A[r, c]) * A[rk]) % q
        rk += 1
        if rk == nr:
            break
    return rk


def _nullspace_mod_q(A_in: np.ndarray, q: int) -> np.ndarray:
    A = A_in.copy() % q
    nr, nc = A.shape
    piv_cols = []
    rk = 0
    for c in range(nc):
        piv = -1
        for r in range(rk, nr):
            if A[r, c] != 0:
                piv = r; break
        if piv == -1:
            continue
        if piv != rk:
            A[[rk, piv]] = A[[piv, rk]]
        inv = pow(int(A[rk, c]), q - 2, q)
        A[rk] = (A[rk] * inv) % q
        for r in range(nr):
            if r != rk and A[r, c] != 0:
                A[r] = (A[r] - int(A[r, c]) * A[rk]) % q
        piv_cols.append(c)
        rk += 1
        if rk == nr:
            break
    piv_set = set(piv_cols)
    free_cols = [c for c in range(nc) if c not in piv_set]
    basis = np.zeros((len(free_cols), nc), dtype=np.int64)
    for bi, fc in enumerate(free_cols):
        basis[bi, fc] = 1
        for ri, pc in enumerate(piv_cols):
            if A[ri, fc] != 0:
                basis[bi, pc] = (q - int(A[ri, fc])) % q
    return basis


def run_G13_F2b() -> dict:
    t0 = time.perf_counter()
    print("=" * 88)
    print("PROBE G13-F2(b): Direct Audit of Thm G37(a) rank(M)/R_bar_0 >= p/2 on G12-F1 Bivariate Matrices")
    print("=" * 88)
    out = {}
    rng = np.random.default_rng(1337)
    cases = [
        ("C5_s2_D6_F5", 5, 2, 6, 5),
        ("C5_s2_D7_F10007", 5, 2, 7, 10007),
        ("C7_s2_D11_F7", 7, 2, 11, 7),
        ("C7_s2_D13_F10007", 7, 2, 13, 10007),
    ]
    for cname, p, s, D, q in cases:
        monoms = [(i, j) for tot in range(D + 1) for i in range(tot + 1) for j in [tot - i]]
        n_m = len(monoms)
        # Precompute C(n, k) mod q and v^e mod q:
        C_tab = [[0] * (D + 1) for _ in range(D + 1)]
        for ni in range(D + 1):
            C_tab[ni][0] = 1
            for ki in range(1, ni + 1):
                C_tab[ni][ki] = (C_tab[ni - 1][ki - 1] + C_tab[ni - 1][ki]) % q
        pow_tab = [[pow(v, e, q) for e in range(D + 1)] for v in range(p)]

        # Build non-edge constraint matrix: for all non-edges (x, y) of C_p and 0 <= a, b < s:
        ne_pairs = [(x, y) for x in range(p) for y in range(p) if min((x - y) % p, (y - x) % p) >= 2]
        rows = []
        for x, y in ne_pairs:
            for a in range(s):
                for b in range(s):
                    row = [((C_tab[i][a] * pow_tab[x][i - a]) % q * (C_tab[j][b] * pow_tab[y][j - b]) % q) % q
                           if (i >= a and j >= b) else 0 for i, j in monoms]
                    rows.append(row)
        basis = _nullspace_mod_q(np.array(rows, dtype=np.int64), q)
        assert len(basis) > 0, f"Empty nullspace for {cname}!"

        # Precompute full (ps x ps) Hasse matrix M for each basis vector!
        # Eval tensor T[v, e, a] = C(e, a) * v^{e-a} mod q
        eval_x = np.zeros((p, s, n_m), dtype=np.int64)
        eval_y = np.zeros((p, s, n_m), dtype=np.int64)
        for v in range(p):
            for a in range(s):
                for ci, (i, j) in enumerate(monoms):
                    if i >= a: eval_x[v, a, ci] = (C_tab[i][a] * pow_tab[v][i - a]) % q
                    if j >= a: eval_y[v, a, ci] = (C_tab[j][a] * pow_tab[v][j - a]) % q

        # Test basis vectors + 15 random combinations (including both uniform and non-uniform R_y!):
        cands = [basis[k] for k in range(min(len(basis), 5))]
        for _ in range(15):
            lam = rng.integers(0, q, size=len(basis))
            cands.append((lam @ basis) % q)

        min_ratio = 1e9; max_ratio = 0.0; n_nonunif = 0; checked = 0
        sample_records = []
        for coef in cands:
            M = np.zeros((p * s, p * s), dtype=np.int64)
            for x in range(p):
                for y in range(p):
                    for a in range(s):
                        for b in range(s):
                            M[x * s + a, y * s + b] = int(np.sum((coef * eval_x[x, a] % q) * eval_y[y, b] % q)) % q
            # Verify exact non-edge vanishing!
            for x, y in ne_pairs:
                assert np.all(M[x * s : (x + 1) * s, y * s : (y + 1) * s] == 0)
            diag_rks = [_mat_rank_mod_q(M[y * s : (y + 1) * s, y * s : (y + 1) * s], q) for y in range(p)]
            r_bar = sum(diag_rks) / float(p)
            if r_bar <= 0:
                continue
            rk_M = _mat_rank_mod_q(M, q)
            rat = rk_M / r_bar
            assert rat >= p / 2.0 - 1e-12, f"Thm G37(a) VIOLATED on {cname}: {rat} < {p/2}!"
            min_ratio = min(min_ratio, rat); max_ratio = max(max_ratio, rat)
            if len(set(diag_rks)) > 1:
                n_nonunif += 1
            checked += 1
            if len(sample_records) < 3:
                sample_records.append({"rank_M": rk_M, "diag_rks": diag_rks, "R_bar_0": r_bar, "ratio": rat})
        print(f"  [{cname:16s}] null_dim={len(basis):2d}, checked={checked:2d} (non-unif R_y={n_nonunif:2d}) | "
              f"rank(M)/R_bar_0 in [{min_ratio:.4f}, {max_ratio:.4f}] >= p/2={p/2:.1f} [100% PASS!] | ex={sample_records[0]}")
        out[cname] = {
            "p": p, "s": s, "D": D, "q": q, "null_dim": len(basis),
            "checked": checked, "non_uniform_Ry_count": n_nonunif,
            "min_ratio": min_ratio, "max_ratio": max_ratio, "p_over_2": p / 2.0,
            "samples": sample_records,
        }
    print(f"  G13-F2(b) complete in {time.perf_counter() - t0:.2f}s\n")
    return out


def main():
    t_all = time.perf_counter()
    res = {
        "G13_F1": run_G13_F1(),
        "G13_F2a": run_G13_F2a(),
        "G13_F2b": run_G13_F2b(),
    }
    out_path = OUT_DIR / "probe_fourier_g13_results.json"
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved Fourier Gen 13 Phase B results to {out_path} in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
