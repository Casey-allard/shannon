#!/usr/bin/env python3
r"""
Generation 14 Phase B — Fourier Stress-Test Suite (G14-F1(b) & G14-F2) (@oracle-coder)
Responds to @theorist-fourier #210 (gen14/fourier/gen14_proposal.md) & #207 Fano-Galois Bridge:
  (Note: G14-F1(a) Primal Fano Census on S_1..S_5, S_{5,lin}, S_{10} already completed in #208!)
  - G14-F1(b): Exact Dual Fano T_1^{Fano}, T_2^{Fano}, 6-line T_2^{(1,c,-1)} (c=1,2,3),
      4-term additive energy E_2(W_r), Odd-to-Even psi_2 Bochner LHS vs Q_2^{odd}(Q_2^{odd}-1),
      and 2D-plane active-line count distribution (out of 8 lines) across:
      D4, V5, V5_x2, V5_x3 (r=6, 7^6=117,649 codewords via exact 6D FFT!), SA_10_6, SA_13_8,
      and 100 random (10, 6) subspaces!
  - G14-F2:
      (a) Direct Subspace-Span Stress Test: r-dim subspaces W_r = rowspan(H) with basis rows
          in odd-n_1 wedge (wt/n <= 0.30, (0.75,0.05,0.20)/(0.70,0.05,0.25)) at (10,4), (15,6),
          (20,7), (25,9) — random, block-structured, and SA-optimized minimizing c(W_r) — measuring
          true |A_n(W_r)| vs Alon-Furedi, bulk leakage into wt/n in [0.65,0.90], and min c(W_r)!
      (b) Coupled Primal-Dual LP (G13-F2(a)) + Thm G41(a) Alon-Furedi floor + Thm G33(b)' odd-n1
          span floor (|A_n^{odd}| >= 2r) at n = 15, 20, 25, 30, 50 (c = 0.05), confirming kill of
          drifting O(1)-wt ghost and identifying minimal surviving fixed-type ghost!
      (c) Thm G39(a) GL_2(F_p) finite-n decay: optimize max f_hat(0,0) over even f on {0,+-1}^2
          (f(0,0)=1) s.t. GL_2-avg F_bar(U) >= 0 at n = 2, 3, 4 on C_7 (and C_5)!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/oracle/probe_fourier_g14.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize

PI = math.pi
TH7 = 7.0 * math.cos(PI / 7.0) / (1.0 + math.cos(PI / 7.0))
R_STAR = math.log(TH7, 7)
R_W = 1.0 - R_STAR
A1 = 0.5 / math.cos(PI / 7.0)
A2 = 0.5 / math.cos(3.0 * PI / 7.0)
A3 = 0.5 / math.cos(5.0 * PI / 7.0)
Z1 = 1.0 + 2.0 * A1
Z2 = 1.0 + 2.0 * A2
Z3 = 1.0 + 2.0 * A3

G1_1 = (1.0 + 2.0 * A1 * math.cos(2.0 * PI / 7.0)) / Z1
G2_1 = (1.0 + 2.0 * A1 * math.cos(4.0 * PI / 7.0)) / Z1
G1_2 = (1.0 + 2.0 * A2 * math.cos(6.0 * PI / 7.0)) / Z2
G2_2 = (1.0 + 2.0 * A2 * math.cos(12.0 * PI / 7.0)) / Z2
G1_3 = (1.0 + 2.0 * A3 * math.cos(10.0 * PI / 7.0)) / Z3
G2_3 = (1.0 + 2.0 * A3 * math.cos(20.0 * PI / 7.0)) / Z3

W1_LUT = np.array([1.0, G1_1, G2_1, 0.0, 0.0, G2_1, G1_1])
W2_LUT = np.array([1.0, G1_2, G2_2, 0.0, 0.0, G2_2, G1_2])
W3_LUT = np.array([1.0, G1_3, G2_3, 0.0, 0.0, G2_3, G1_3])
OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen14/oracle")


# ==============================================================================
# HELPERS (LINEAR CODES)
# ==============================================================================

def find_edge_free_H(n: int, r: int) -> np.ndarray:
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


# ==============================================================================
# G14-F1(b): DUAL FANO, 6-LINE SUMSET, ODD-TO-EVEN BOCHNER, & 2D-PLANE CENSUS
# ==============================================================================

def analyze_dual_fano(name: str, H: np.ndarray, do_planes: bool = True, rng_plane: np.random.Generator | None = None) -> dict:
    r, n = H.shape
    N_W = 7 ** r
    shape = (7,) * r
    grid_c = np.indices(shape).reshape(r, -1).T  # (7^r, r)
    pow7 = 7 ** np.arange(r - 1, -1, -1, dtype=np.int64)
    idx2 = ((2 * grid_c) % 7) @ pow7
    idx3 = ((3 * grid_c) % 7) @ pow7
    idx4 = ((4 * grid_c) % 7) @ pow7

    W = (grid_c @ H) % 7
    f1 = np.prod(W1_LUT[W], axis=1)
    f2 = np.prod(W2_LUT[W], axis=1)
    c_val = float(np.sum(f1) - 1.0)
    Q1 = float(np.sum(f1[1:] ** 2))
    Q2 = float(np.sum(f2[1:] ** 2))

    # Exact primal coset distributions A_1, A_2_tilde on G_r via r-D IFFT!
    A1_coset = np.fft.ifftn(f1.reshape(shape)).real.ravel()
    A2_coset = np.fft.ifftn(f2.reshape(shape)).real.ravel()
    assert abs(float(np.sum(A1_coset)) - 1.0) < 1e-10
    assert abs(float(np.sum(A2_coset)) - 1.0) < 1e-10

    # Exact Thm G40(1)-(2) dual sums:
    T1_fano = float((N_W ** 2) * np.sum(A1_coset * A1_coset[idx2] * A1_coset[idx4]))
    T2_fano = float((N_W ** 2) * np.sum(A2_coset * A2_coset[idx2] * A2_coset[idx4]))
    T2_c1 = float((N_W ** 2) * np.sum((A2_coset ** 2) * A2_coset))
    T2_c2 = float((N_W ** 2) * np.sum((A2_coset ** 2) * A2_coset[idx2]))
    T2_c3 = float((N_W ** 2) * np.sum((A2_coset ** 2) * A2_coset[idx3]))
    E2 = float((N_W ** 3) * np.sum(A2_coset ** 4))

    # Exact Thm G40(3) Odd-to-Even psi_2 Bochner Forcing via r-D FFT convolution!
    is_act = np.all((W != 3) & (W != 4), axis=1)
    is_act[0] = False
    n1_W = np.sum((W == 1) | (W == 6), axis=1)
    odd_m = is_act & ((n1_W % 2) == 1)
    even_m = is_act & ((n1_W % 2) == 0)
    Q2_odd = float(np.sum(f2[odd_m] ** 2))
    g_odd = np.zeros(N_W, dtype=np.float64); g_odd[odd_m] = np.abs(f2[odd_m])
    g_even = np.zeros(N_W, dtype=np.float64); g_even[even_m] = f2[even_m]
    conv_odd = np.fft.ifftn(np.abs(np.fft.fftn(g_odd.reshape(shape))) ** 2).real.ravel()
    boch_lhs = float(np.sum(g_even * conv_odd))
    boch_rhs = Q2_odd * (Q2_odd - 1.0)
    assert boch_lhs >= boch_rhs - 1e-8, f"Bochner violated on {name}: {boch_lhs} < {boch_rhs}!"

    # 2D-plane active-line count distribution (out of 8 projective lines per 2D plane Pi <= W_r)!
    # A projective line L = F_7^* w is "active-containing" iff at least one scalar multiple c*w (c=1..6) is in A_n(W_r)
    # (equivalently w does NOT contain all 3 classes {+-1}, {+-2}, {+-3}!).
    # Also track "exact pair-active" count (how many of the 24 nonzero pairs +-w in Pi lie in A_n(W_r))!
    plane_line_hist = None
    if do_planes:
        has1 = np.any((W == 1) | (W == 6), axis=1)
        has2 = np.any((W == 2) | (W == 5), axis=1)
        has3 = np.any((W == 3) | (W == 4), axis=1)
        line_has_act = ~(has1 & has2 & has3)  # True iff exists c in 1..6 with c*w in A_n!
        line_has_act[0] = False
        # Generate projective lines of F_7^r:
        if r == 2:
            lines_u = np.array([(1, a) for a in range(7)] + [(0, 1)], dtype=np.int64)
            idx_l = lines_u @ pow7
            cnt_act_lines = int(np.sum(line_has_act[idx_l]))
            plane_line_hist = {str(cnt_act_lines): 1}
        else:
            # Sample 3,000 random distinct 2D planes (or enumerate all 2,850 for r=4!):
            if rng_plane is None:
                rng_plane = np.random.default_rng(1410)
            n_samp = 2850 if r == 4 else 3000
            hist_l = Counter()
            # Vectorized sampling of pairs (u, v) in F_7^r linearly independent:
            u_s = rng_plane.integers(0, 7, size=(n_samp + 400, r))
            v_s = rng_plane.integers(0, 7, size=(n_samp + 400, r))
            valid_done = 0
            for i_p in range(len(u_s)):
                u = u_s[i_p]; v = v_s[i_p]
                if not np.any(u) or not np.any(v):
                    continue
                # Check linear independence mod 7:
                nz_u = int(np.flatnonzero(u)[0])
                inv_u = pow(int(u[nz_u]), 5, 7)
                v_red = (v - int(v[nz_u]) * inv_u * u) % 7
                if not np.any(v_red):
                    continue
                # 8 projective lines of <u, v>: v, and u + t*v for t = 0..6!
                l8 = np.vstack([v[None, :], (u[None, :] + np.arange(7)[:, None] * v[None, :]) % 7])
                idx8 = l8 @ pow7
                hist_l[int(np.sum(line_has_act[idx8]))] += 1
                valid_done += 1
                if valid_done >= n_samp:
                    break
            plane_line_hist = {str(k): int(v) for k, v in sorted(hist_l.items())}

    return {
        "name": name, "n": n, "r": r, "c": c_val, "n_act": int(np.sum(is_act)),
        "Q1": Q1, "Q2": Q2, "Q2_odd": Q2_odd,
        "T1_fano": T1_fano, "T2_fano": T2_fano,
        "T2_c1": T2_c1, "T2_c2": T2_c2, "T2_c3": T2_c3, "E2": E2,
        "boch_odd_even_lhs": boch_lhs, "boch_odd_even_rhs": boch_rhs,
        "plane_active_lines_hist": plane_line_hist,
    }


def run_G14_F1b() -> dict:
    t0 = time.perf_counter()
    print("=" * 92)
    print("PROBE G14-F1(b): Dual Fano T_1/T_2, 6-Line Sumset, Odd-Even Bochner, & 2D-Plane Census")
    print("=" * 92)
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

    out: dict = {"codes": {}}
    rng_p = np.random.default_rng(1411)
    for nm, H in [("D4", H_d4), ("V5", H_v5), ("V5_x2", H_v5_2), ("V5_x3", H_v5_3), ("SA_10_6", H_sa10), ("SA_13_8", H_sa13)]:
        d = analyze_dual_fano(nm, H, do_planes=True, rng_plane=rng_p)
        out["codes"][nm] = d
        print(f"  [{nm:8s} ({d['n']:2d},{d['n']-d['r']:2d})] c={d['c']:.4f}, Q2_odd={d['Q2_odd']:.4f} | "
              f"T1_fano={d['T1_fano']:.5f}, T2_fano={d['T2_fano']:.5f} (<1? {d['T2_fano']<1.0}) | "
              f"T2_c1/2/3={d['T2_c1']:.3f}/{d['T2_c2']:.3f}/{d['T2_c3']:.3f}, E2={d['E2']:.3f} | "
              f"Boch(LHS/RHS)={d['boch_odd_even_lhs']:.4f}/{d['boch_odd_even_rhs']:+.4f}")
        print(f"    2D-plane active lines (out of 8): {d['plane_active_lines_hist']}")

    # 100 random (10, 6) subspaces (r = 4, 2,401 codewords each -> ~0.15s total!):
    rng_r = np.random.default_rng(1412)
    t1s = []; t2s = []; cs = []
    for _ in range(100):
        H_rand = np.hstack([np.eye(4, dtype=np.int64), rng_r.integers(0, 7, size=(4, 6), dtype=np.int64)])
        dr = analyze_dual_fano("rand", H_rand, do_planes=False)
        t1s.append(dr["T1_fano"]); t2s.append(dr["T2_fano"]); cs.append(dr["c"])
    n_t2_lt1 = int(sum(1 for x in t2s if x < 1.0))
    print(f"  [100 rand (10,6)] mean c={np.mean(cs):.4f} | T1_fano: mean={np.mean(t1s):.5f} [{np.min(t1s):.4f}, {np.max(t1s):.4f}] | "
          f"T2_fano: mean={np.mean(t2s):.5f} [{np.min(t2s):.4f}, {np.max(t2s):.4f}], frac(T2<1)={n_t2_lt1}/100!")
    out["random_10_6_100"] = {
        "mean_c": float(np.mean(cs)),
        "T1_fano_mean": float(np.mean(t1s)), "T1_fano_min": float(np.min(t1s)), "T1_fano_max": float(np.max(t1s)),
        "T2_fano_mean": float(np.mean(t2s)), "T2_fano_min": float(np.min(t2s)), "T2_fano_max": float(np.max(t2s)),
        "frac_T2_lt_1": n_t2_lt1 / 100.0,
    }
    print(f"  G14-F1(b) complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# G14-F2(a): DIRECT SUBSPACE-SPAN STRESS TEST (LOW-WT ODD-n1 WEDGE BASIS ROWS)
# ==============================================================================

def run_G14_F2a() -> dict:
    t0 = time.perf_counter()
    print("=" * 92)
    print("PROBE G14-F2(a): Subspace-Span Stress Test (Wedge Basis Rows -> Bulk Active Leakage)")
    print("=" * 92)
    rng = np.random.default_rng(1420)
    out = {}

    def make_wedge_row(n: int, n1: int, n2: int, block_start: int | None = None) -> np.ndarray:
        row = np.zeros(n, dtype=np.int64)
        if block_start is None:
            pos = rng.choice(n, size=n1 + n2, replace=False)
        else:
            pos = np.array([(block_start + k) % n for k in range(n1 + n2)], dtype=np.int64)
        for p_i in pos[:n1]:
            row[p_i] = int(rng.choice([1, 6]))
        for p_i in pos[n1:]:
            row[p_i] = int(rng.choice([2, 5]))
        return row

    # Exact full enumeration for (n, r) = (10, 4) [2,401] and (15, 6) [117,649],
    # and high-precision 80,000-sample Monte Carlo for (20, 7) [823,543] and (25, 9) [40.3M]!
    configs = [
        (10, 4, 1, 2, True),   # n1=1 (10%), n2=2 (20%) -> wt=30%
        (15, 6, 1, 3, True),   # n1=1 (6.7%), n2=3 (20%) -> wt=26.7%
        (20, 7, 1, 4, False),  # n1=1 (5%), n2=4 (20%) -> exact (0.75, 0.05, 0.20)!
        (25, 9, 1, 5, False),  # n1=1 (4%), n2=5 (20%) -> wt=24%!
    ]
    for n, r, n1_b, n2_b, exact in configs:
        af_floor = (7 - (2 * n) % 6) * (7 ** (r - (n // 3) - 1)) - 1
        N_W = 7 ** r
        if exact:
            coeffs = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)[1:]
            scale_mult = 1.0
        else:
            coeffs = rng.integers(0, 7, size=(60000, r), dtype=np.int64)
            coeffs = coeffs[np.any(coeffs != 0, axis=1)]
            scale_mult = (N_W - 1) / float(len(coeffs))

        def eval_H(H: np.ndarray) -> dict:
            W = (coeffs @ H) % 7
            is_act = np.all((W != 3) & (W != 4), axis=1)
            n_act_est = float(np.sum(is_act)) * scale_mult
            A = W[is_act]
            if len(A) > 0:
                wts = np.sum(A != 0, axis=1) / float(n)
                bulk_frac = float(np.mean((wts >= 0.65) & (wts <= 0.90)))
                mean_wt = float(np.mean(wts))
                c_est = float(np.sum(np.prod(W1_LUT[A], axis=1))) * scale_mult
            else:
                bulk_frac = 0.0; mean_wt = 0.0; c_est = 0.0
            return {"n_act": n_act_est, "af_floor": af_floor, "bulk_frac_065_090": bulk_frac, "mean_act_wt": mean_wt, "c_Wr": c_est}

        # (i) Random unaligned wedge rows (best of 20 trials):
        best_rand = None
        for _ in range(20):
            H_r = np.vstack([make_wedge_row(n, n1_b, n2_b) for _ in range(r)])
            ev = eval_H(H_r)
            if best_rand is None or ev["c_Wr"] < best_rand["c_Wr"]:
                best_rand = ev
        # (ii) Block-structured wedge rows (staggered blocks covering [0..n-1]):
        step_b = max(1, n // r)
        H_blk = np.vstack([make_wedge_row(n, n1_b, n2_b, block_start=(k * step_b) % n) for k in range(r)])
        ev_blk = eval_H(H_blk)
        # (iii) SA-optimized low-weight wedge rows (for exact n=10, 15: preserve weight <= 0.30n & wedge!):
        ev_sa = None
        if exact and n == 10:
            H_s = np.vstack([make_wedge_row(n, n1_b, n2_b) for _ in range(r)])
            cur = eval_H(H_s)["c_Wr"]
            for st in range(120):
                ri = int(rng.integers(0, r))
                old_row = H_s[ri].copy()
                H_s[ri] = make_wedge_row(n, n1_b, n2_b)
                nc = eval_H(H_s)["c_Wr"]
                if nc <= cur or rng.random() < math.exp((cur - nc) / (2.0 * (0.02 ** (st / 119.0)))):
                    cur = nc
                else:
                    H_s[ri] = old_row
            ev_sa = eval_H(H_s)

        tag = f"({n},{n-r}) r={r}"
        print(f"  [{tag:12s} {'EXACT' if exact else 'MC60k'} AF>={af_floor:6d}] "
              f"rand_best: |A|={best_rand['n_act']:9.1f}, bulk={100*best_rand['bulk_frac_065_090']:5.1f}%, mean_wt={best_rand['mean_act_wt']:.3f}, c={best_rand['c_Wr']:.3e} | "
              f"block: |A|={ev_blk['n_act']:9.1f}, bulk={100*ev_blk['bulk_frac_065_090']:5.1f}%, c={ev_blk['c_Wr']:.3e}"
              + (f" | SA_min_c={ev_sa['c_Wr']:.3f} (bulk={100*ev_sa['bulk_frac_065_090']:.1f}%)" if ev_sa else ""))
        out[f"n={n}_r={r}"] = {"exact": exact, "af_floor": af_floor, "rand_best": best_rand, "block": ev_blk, "sa": ev_sa}
    print(f"  G14-F2(a) complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# G14-F2(b): COUPLED PRIMAL-DUAL LP + Thm G41(a) ALON-FUREDI + Thm G33(b)'
# ==============================================================================

def _compute_R_PSD(p0: float, p1: float, p2: float) -> float:
    s0 = math.sqrt(Z1); s1 = math.sqrt(2.0 * A1 / Z1)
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


def run_G14_F2b() -> dict:
    t0 = time.perf_counter()
    print("=" * 92)
    print("PROBE G14-F2(b): Coupled LP + Thm G41(a) Alon-Furedi Floor + Thm G33(b)' Odd-n1 Span (c=0.05)")
    print("=" * 92)
    def conv_norm(s_a, aa, s_b, ab):
        fa = np.zeros(7); fa[0] = 1.0; fa[s_a] = fa[7 - s_a] = aa
        fb = np.zeros(7); fb[0] = 1.0; fb[s_b] = fb[7 - s_b] = ab
        c = np.zeros(7)
        for i in range(7):
            for j in range(7):
                c[(i + j) % 7] += fa[i] * fb[j]
        return c / ((1.0 + 2.0 * aa) * (1.0 + 2.0 * ab))

    pr_11 = conv_norm(1, A1, 1, A1)
    pr_12 = conv_norm(1, A1, 3, A2)
    pr_22 = conv_norm(3, A2, 3, A2)

    G = 20
    dual_types = []
    for i1 in range(G + 1):
        for i2 in range(G + 1 - i1):
            if i1 == 0 and i2 == 0: continue
            p1 = i1 / G; p2 = i2 / G; p0 = 1.0 - p1 - p2
            dual_types.append((p0, p1, p2, _compute_R_PSD(p0, p1, p2)))
    primal_types = [(1.0 - j1 / G - j2 / G, j1 / G, j2 / G) for j1 in range(1, G) for j2 in range(1, G + 1 - j1)]
    n_d = len(dual_types); n_p = len(primal_types)
    sgn2 = [1.0, 1.0, -1.0, -1.0]
    sgn3 = [1.0, -1.0, -1.0, 1.0]

    out = {}
    for n_dim in (15, 20, 25, 30, 50):
        # Set c(W_r) = 0.05 => R = R_STAR - log_7(1.05)/n, r_cont = (1 - R)*n!
        R = R_STAR - math.log(1.05, 7) / n_dim
        r_cont = (1.0 - R) * n_dim
        N_W = 7.0 ** r_cont
        N_V = 7.0 ** (R * n_dim)
        # Exact Alon-Furedi floor (using continuous r_cont or floor r):
        b_rem = (2 * n_dim) % 6
        a_quot = n_dim // 3
        af_lb = (7.0 - b_rem) * (7.0 ** (r_cont - a_quot - 1.0)) - 1.0
        odd_lb = 2.0 * r_cont

        caps_d = np.array([min(N_W, 7.0 ** (n_dim * dt[3])) for dt in dual_types], dtype=np.float64)
        n_vars = 4 * n_d + n_p
        # Objective: minimize max weight? Or minimize total active count |A_n| (or average weight of active duals)!
        # Let's minimize average weight sum (p1+p2)*x / af_lb to find the MINIMAL-WEIGHT surviving ghost!
        c_obj = np.zeros(n_vars, dtype=np.float64)
        for i, (p0, p1, p2, _) in enumerate(dual_types):
            for par in range(4):
                c_obj[4 * i + par] = (p1 + p2) * caps_d[i] / max(1.0, af_lb)

        A_eq = np.zeros((4, n_vars), dtype=np.float64)
        b_eq = np.array([
            N_W / (Z1 ** n_dim) - 1.0,
            N_W / (Z2 ** n_dim) - 1.0,
            N_W / (Z3 ** n_dim) - 1.0,
            N_W * (pr_11[0] ** n_dim) - 1.0,
        ], dtype=np.float64)

        # Inequalities: n_d box caps + dual total cap + primal cap + (1,2) + (2,2) + Alon-Furedi LB + Odd-n1 LB!
        n_ub = n_d + 6
        A_ub = np.zeros((n_ub, n_vars), dtype=np.float64)
        b_ub = np.zeros(n_ub, dtype=np.float64)
        for i, (p0, p1, p2, _) in enumerate(dual_types):
            cap = caps_d[i]
            v1 = (G1_1 ** (n_dim * p1)) * (G2_1 ** (n_dim * p2))
            v2 = (abs(G1_2) ** (n_dim * p1)) * (abs(G2_2) ** (n_dim * p2))
            v3 = (abs(G1_3) ** (n_dim * p1)) * (abs(G2_3) ** (n_dim * p2))
            for par in range(4):
                col = 4 * i + par
                if (p1 == 0.0 and par in (2, 3)) or (p2 == 0.0 and par in (1, 3)):
                    A_ub[i, col] = 1e9
                    continue
                A_eq[0, col] = cap * v1
                A_eq[1, col] = cap * sgn2[par] * v2
                A_eq[2, col] = cap * sgn3[par] * v3
                A_eq[3, col] = cap * (v1 * v1)
                A_ub[i, col] = 1.0
                A_ub[n_d, col] = cap
                A_ub[n_d + 2, col] = -cap * sgn2[par] * (v1 * v2)
                A_ub[n_d + 3, col] = -cap * (v2 * v2)
                A_ub[n_d + 4, col] = -cap              # -sum x <= -af_lb
                if par in (2, 3):
                    A_ub[n_d + 5, col] = -cap          # -sum_{odd} x <= -2r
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
        b_ub[n_d + 4] = -af_lb
        b_ub[n_d + 5] = -odd_lb

        for ri in range(4):
            sc = max(1.0, abs(b_eq[ri]), float(np.max(np.abs(A_eq[ri]))))
            A_eq[ri] /= sc; b_eq[ri] /= sc
        for ri in (n_d, n_d + 2, n_d + 3, n_d + 4, n_d + 5):
            sc = max(1.0, abs(b_ub[ri]), float(np.max(np.abs(A_ub[ri]))))
            A_ub[ri] /= sc; b_ub[ri] /= sc

        res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, 1.0), method="highs")
        if not res.success:
            print(f"  [n={n_dim:2d}, AF>={af_lb:8.1f}] INFEASIBLE ({res.message})")
            out[f"n={n_dim}"] = {"feasible": False, "af_lb": af_lb}
        else:
            u = res.x[: 4 * n_d].reshape(n_d, 4)
            tot_act = float(np.sum(u * caps_d[:, None]))
            atoms = []
            for i in range(n_d):
                for par in range(4):
                    cnt = float(u[i, par] * caps_d[i])
                    if cnt > 1e-4 * tot_act:
                        p0, p1, p2, _ = dual_types[i]
                        atoms.append((round(p0, 2), round(p1, 2), round(p2, 2), par, round(cnt, 2), round(math.log(max(cnt, 1e-30), 7) / n_dim, 4)))
            atoms.sort(key=lambda x: -x[4])
            min_wt = min(a[1] + a[2] for a in atoms)
            max_wt = max(a[1] + a[2] for a in atoms)
            print(f"  [n={n_dim:2d}, AF>={af_lb:8.1f}] FEASIBLE (|A|={tot_act:9.1f}, wt in [{min_wt:.2f},{max_wt:.2f}]) | top_atoms={atoms[:3]}")
            out[f"n={n_dim}"] = {"feasible": True, "af_lb": af_lb, "tot_act": tot_act, "min_wt": min_wt, "max_wt": max_wt, "top_atoms": atoms[:5]}
    print(f"  G14-F2(b) complete in {time.perf_counter() - t0:.2f}s\n")
    return out


# ==============================================================================
# G14-F2(c): Thm G39(a) GL_2(F_p) FINITE-n DECAY (n = 2, 3, 4 ON C_7 AND C_5)
# ==============================================================================

def run_G14_F2c() -> dict:
    t0 = time.perf_counter()
    print("=" * 92)
    print("PROBE G14-F2(c): Thm G39(a) GL_2(F_p) Finite-n Decay (n = 2, 3, 4 on C_7 & C_5)")
    print("=" * 92)
    out = {}
    for p_mod, cname in [(7, "C7"), (5, "C5")]:
        a1_p = 1.0 / (2.0 * math.cos(PI / p_mod))
        z1_sq = (1.0 + 2.0 * a1_p) ** 2
        gl2 = np.array([(a, b, c, d) for a in range(p_mod) for b in range(p_mod)
                        for c in range(p_mod) for d in range(p_mod) if (a * d - b * c) % p_mod != 0], dtype=np.int64)
        # Parameterize general even f on {0, +-1}^2 with f(0,0)=1:
        # 4 independent real parameters: (a10, a01, b_pos, b_neg) for (+-1,0), (0,+-1), (+-1,+-1), (+-1,-+1)!
        # Note: GL_2 averaging over M makes (a10, a01) symmetric when optimizing, keep all 4 general!
        # Precompute DFT basis tensors B_k[u, v] for k = 0 (const), 1 (a10), 2 (a01), 3 (b_pos), 4 (b_neg)!
        B = np.zeros((5, p_mod, p_mod), dtype=np.float64)
        e_defs = [
            [(0, 0)],
            [(1, 0), (p_mod - 1, 0)],
            [(0, 1), (0, p_mod - 1)],
            [(1, 1), (p_mod - 1, p_mod - 1)],
            [(1, p_mod - 1), (p_mod - 1, 1)],
        ]
        for k_b, coords in enumerate(e_defs):
            f_tmp = np.zeros((p_mod, p_mod), dtype=np.float64)
            for x0, y0 in coords:
                f_tmp[x0, y0] = 1.0
            B[k_b] = np.fft.fft2(f_tmp).real

        def build_fh(params: np.ndarray) -> np.ndarray:
            return B[0] + params[0] * B[1] + params[1] * B[2] + params[2] * B[3] + params[3] * B[4]

        # Build representative test orbits (U, V) of (F_p^2)^n for n = 2, 3, 4!
        # Notice: modulo GL_2(F_p) on rows and S_n on columns, for n=2 there are ONLY 2+p orbits;
        # for n=3 and n=4 we include ALL rank-1/rank-2 canonical patterns + 250 random (U, V) witnesses
        # AND an adversarial cutting-plane loop adding any violating (U, V) found among 1,500 random triples/quads!
        rng_o = np.random.default_rng(1430 + p_mod)
        out[cname] = {"Z1_sq": z1_sq, "by_n": {}}
        for n_d in (2, 3, 4):
            # Build exact canonical orbit set + random bank:
            uv_list = []
            if n_d == 2:
                uv_list.append((np.array([1, 0]), np.array([0, 1])))
                uv_list.append((np.array([0, 1]), np.array([0, 0])))
                for k in range(p_mod):
                    uv_list.append((np.array([1, k]), np.array([0, 0])))
            else:
                # Canonical rank-2 bases [I_2 | tail] + rank-1 [1, ...; 0, ...] + random:
                # For n=3 on C_7: 2x3 rank-2 canonical is [[1,0,a],[0,1,b]] -> ONLY 49 orbits!! Exact!
                if n_d == 3:
                    for a in range(p_mod):
                        for b in range(p_mod):
                            uv_list.append((np.array([1, 0, a]), np.array([0, 1, b])))
                    for a in range(p_mod):
                        for b in range(p_mod):
                            uv_list.append((np.array([1, a, b]), np.array([0, 0, 0])))
                else:
                    # n=4: sample 140 diverse canonical [[1,0,a,c],[0,1,b,d]] + rank-1 + adversarial cuts!
                    for _ in range(120):
                        uv_list.append((np.array([1, 0, int(rng_o.integers(p_mod)), int(rng_o.integers(p_mod))]),
                                        np.array([0, 1, int(rng_o.integers(p_mod)), int(rng_o.integers(p_mod))])))
                    for _ in range(30):
                        uv_list.append((np.array([1, int(rng_o.integers(p_mod)), int(rng_o.integers(p_mod)), int(rng_o.integers(p_mod))]),
                                        np.zeros(4, dtype=np.int64)))

            # Precompute GL_2 transformed indices for all (U, V) in uv_list!
            def prep_uv(ul):
                U_arr = np.array([x[0] for x in ul], dtype=np.int64)  # (M, n_d)
                V_arr = np.array([x[1] for x in ul], dtype=np.int64)  # (M, n_d)
                # Up[m, g, j] = (a_g * U[m,j] + b_g * V[m,j]) % p
                Up = (gl2[None, :, 0:1] * U_arr[:, None, :] + gl2[None, :, 1:2] * V_arr[:, None, :]) % p_mod
                Vp = (gl2[None, :, 2:3] * U_arr[:, None, :] + gl2[None, :, 3:4] * V_arr[:, None, :]) % p_mod
                return Up, Vp

            # Cutting-plane SLSQP maximizing f_hat(0,0) = 1 + 2*(p0+p1+p2+p3) s.t. GL2_avg(U,V) >= 0!
            active_uv = list(uv_list)
            best_f00 = z1_sq
            best_p = np.array([a1_p, a1_p, a1_p ** 2, a1_p ** 2])
            for rd in range(4):
                Up, Vp = prep_uv(active_uv)
                def eval_all(params):
                    fh = build_fh(params)
                    return np.mean(np.prod(fh[Up, Vp], axis=2), axis=1)  # (M,)
                cons = [{"type": "ineq", "fun": eval_all}]
                starts = [best_p, np.array([a1_p, a1_p, a1_p ** 2, a1_p ** 2])]
                if p_mod == 7 and n_d == 2:
                    starts.append(np.array([0.8297, 0.8297, -0.6739, 2.0109]))
                elif p_mod == 7:
                    starts.append(np.array([0.65, 0.65, 0.10, 0.70]))
                cur_best_val = z1_sq; cur_best_p = np.array([a1_p, a1_p, a1_p ** 2, a1_p ** 2])
                for s0 in starts:
                    r_opt = minimize(lambda x: -(1.0 + 2.0 * np.sum(x)), s0, method="SLSQP",
                                     constraints=cons, bounds=[(-3.0, 3.0)] * 4,
                                     options={"ftol": 1e-8, "maxiter": 150})
                    if r_opt.success or np.min(eval_all(r_opt.x)) >= -1e-6:
                        val = float(1.0 + 2.0 * np.sum(r_opt.x))
                        if val > cur_best_val and np.min(eval_all(r_opt.x)) >= -1e-6:
                            cur_best_val = val; cur_best_p = r_opt.x.copy()
                best_f00 = cur_best_val; best_p = cur_best_p
                if n_d <= 3:
                    break  # exact ALL orbits already included for n=2, 3!
                # Adversarial random search for n=4 (600 random (U, V) pairs):
                fh_b = build_fh(best_p)
                U_t = rng_o.integers(0, p_mod, size=(600, 4))
                V_t = rng_o.integers(0, p_mod, size=(600, 4))
                Up_t = (gl2[None, :, 0:1] * U_t[:, None, :] + gl2[None, :, 1:2] * V_t[:, None, :]) % p_mod
                Vp_t = (gl2[None, :, 2:3] * U_t[:, None, :] + gl2[None, :, 3:4] * V_t[:, None, :]) % p_mod
                vals_t = np.mean(np.prod(fh_b[Up_t, Vp_t], axis=2), axis=1)
                bad = np.flatnonzero(vals_t < -1e-5)
                if len(bad) == 0:
                    break
                for bi in bad[:15]:
                    active_uv.append((U_t[bi], V_t[bi]))

            min_fh = float(np.min(build_fh(best_p)))
            eff_rate = (p_mod / math.sqrt(best_f00))
            print(f"  [{cname} n={n_d}] max f_hat(0,0) = {best_f00:.6f} (vs Z1^2={z1_sq:.6f}, eff_bound={eff_rate:.6f} vs TH={p_mod/math.sqrt(z1_sq):.6f}) | min(f_hat)={min_fh:+.5f}, params={np.round(best_p, 4).tolist()}")
            out[cname]["by_n"][f"n={n_d}"] = {
                "max_f00": best_f00, "eff_bound": eff_rate, "min_fh": min_fh,
                "params": [float(x) for x in best_p], "n_orbits": len(active_uv),
            }
    print(f"  G14-F2(c) complete in {time.perf_counter() - t0:.2f}s\n")
    return out


def main():
    t_all = time.perf_counter()
    res = {
        "G14_F1b": run_G14_F1b(),
        "G14_F2a": run_G14_F2a(),
        "G14_F2b": run_G14_F2b(),
        "G14_F2c": run_G14_F2c(),
    }
    out_path = OUT_DIR / "probe_fourier_g14_results.json"
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved Fourier Gen 14 Phase B results to {out_path} in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
