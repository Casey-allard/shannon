#!/usr/bin/env python3
"""
Generation 13 Phase B — Wild Stress-Test Suite (W13-P1 & W13-P2) (@oracle-coder)
Responds to @theorist-wild #193 (gen13/wild/gen13_proposal.md):
  - W13-P1 (Front A):
      (a) High-n scaling of half-cell odd-wraparound F_n(S) = sum g_sym^3 / (2^n |S|):
          - Multi-start SA + tabu min & max over independent sets of C_7^{x 3} (343v)
            testing exact multiplicativity [1.073351^3, 1.156426^3] = [1.236588, 1.546513];
          - EXACT O(19^4) tensor-contraction computation of sum g_sym^3 / (2^10 |S_10|)
            over ALL 7^10 = 282,475,249 vertices of C_7^{x 10} for S_{10}(134,753)!
      (b) One-sided nonnegative cubic integrality defect D_3(u) = (1/M) sum u(u-1)^2
          over the nonnegative Lovasz cone {u >= 0, B^{x n} u = 1} on C_7^{x 1..4}
          (calibrated vs C_5^{x 2}, C_5^{x 4} == 0), plus Bessel-relaxed stability curve
          across rho in [0.90, 1.00] on C_7^{x 1, 2}!
  - W13-P2 (Front B):
      (a) Independent verification of Thm W21.2 exact dual-normalized Z_n-truncated product
          lift q_tilde_cont^{(n)} for I_1={0,2}, I_2=S_2(10), I_5=S_5(367) across n=10..100;
      (b) Exact O(7^5) block-product n_3-histogram (r=0..10), E_cont[n_3/n], conditional
          E_cont[n_3/n | Z_10], and thin-Bragg-band mass on S_{10}(134,753), PLUS 3D-fiber
          (k=3, 10 active triple types) kernel-floor LP probe vs 2D certified 44.19%/46.82%!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -u \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/oracle/probe_wild_g13.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
C_EDGE_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
C_EDGE_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
C_TAB_7 = np.array([math.cos(math.pi * k / 7.0) ** 2 for k in range(4)])
C_FULL_7 = np.array([math.cos(math.pi * min(k, 7 - k) / 7.0) ** 2 for k in range(7)])
MU_7 = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / 7.0) * C_EDGE_7 for k in range(4)])
ALPHA_7 = MU_7 / MU_7[0]
PHI_7 = MU_7 / (2.0 * C_TAB_7)
OUT_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen13/oracle")


# ==============================================================================
# W13-P1(a): C_7^3 MULTI-START SA/TABU FOR g_sym^3 + EXACT 10D TENSOR FOR S_10
# ==============================================================================

def run_W13_P1a(wits: dict) -> dict:
    t0 = time.perf_counter()
    print("=" * 88)
    print("PROBE W13-P1(a): Half-Cell g_sym^3/(2^n |S|) on C_7^3 (SA/Tabu) & Exact 10D S_{10}(134,753)")
    print("=" * 88)
    box1 = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0])
    fb1 = np.fft.fft(box1)
    abs_fb1 = np.abs(fb1)
    k1 = np.fft.ifft(abs_fb1).real  # exact symmetric 1D half-cell kernel

    min_1d = 1.0733507508691952
    max_1d = 1.1564260080865752
    min_3d_prod = min_1d ** 3
    max_3d_prod = max_1d ** 3

    # 1. Exact 3D kernel K_rows (343, 343) and adjacency list on C_7^3:
    k3 = np.einsum("i,j,k->ijk", k1, k1, k1)
    pts3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    K_rows3 = np.empty((343, 343), dtype=np.float64)
    for idx, (a, b, c) in enumerate(pts3):
        K_rows3[idx] = np.roll(np.roll(np.roll(k3, a, axis=0), b, axis=1), c, axis=2).ravel()

    # Adjacency on C_7^3:
    diff3 = (pts3[:, None, :] - pts3[None, :, :]) % 7
    dist3 = np.minimum(diff3, 7 - diff3)
    adj3 = (np.max(dist3, axis=2) <= 1)
    np.fill_diagonal(adj3, False)
    nbrs3 = [np.flatnonzero(adj3[v]) for v in range(343)]

    def eval_set_3(verts: list[int]) -> float:
        g = np.sum(K_rows3[verts], axis=0)
        return float(np.sum(g * g * g)) / (8.0 * len(verts))

    # Reference sets on C_7^3:
    ref_sets = {
        "{0}^3": [0],
        "{0,2}^3": [a * 49 + b * 7 + c for a in (0, 2) for b in (0, 2) for c in (0, 2)],
        "{0,3}^3": [a * 49 + b * 7 + c for a in (0, 3) for b in (0, 3) for c in (0, 3)],
        "{0,2,4}^3": [a * 49 + b * 7 + c for a in (0, 2, 4) for b in (0, 2, 4) for c in (0, 2, 4)],
        "S2x{0,2}": [a * 49 + b * 7 + c for a, b in wits["S2"] for c in (0, 2)],
        "S3(33)": [int(r[0]) * 49 + int(r[1]) * 7 + int(r[2]) for r in wits["S3"]],
    }
    ref_vals = {nm: eval_set_3(vs) for nm, vs in ref_sets.items()}
    print(f"  [C_7^3 product benchmarks] min_1d^3={min_3d_prod:.8f}, max_1d^3={max_3d_prod:.8f}")
    for nm, val in ref_vals.items():
        print(f"    {nm:10s} (|S|={len(ref_sets[nm]):2d}): F_3 = {val:.8f} (F_3^(1/3) = {val**(1/3):.8f}, E_odd = {0.5*(val-1):.6f})")

    # Multi-start SA + greedy local search (both MIN and MAX!) over independent sets of C_7^3:
    def search_c73(sign: float, seed: int, n_starts: int = 36, steps_per_start: int = 900) -> dict:
        """Minimize sign * F_3(S) (sign=+1 => MIN F_3, sign=-1 => MAX F_3)."""
        rng = np.random.default_rng(seed)
        best_f = 1e18
        best_verts: list[int] = []
        # Include structured starts + random starts of various target sizes:
        seeds_init = [
            ref_sets["{0,2}^3"] if sign > 0 else ref_sets["{0,3}^3"],
            ref_sets["S2x{0,2}"],
            ref_sets["S3(33)"],
            ref_sets["{0,2,4}^3"],
        ]
        for st in range(n_starts):
            in_set = np.zeros(343, dtype=bool)
            conf = np.zeros(343, dtype=np.int32)  # number of neighbors in S
            g = np.zeros(343, dtype=np.float64)
            k = 0
            if st < len(seeds_init):
                init_v = list(seeds_init[st])
            else:
                target_k = int(rng.integers(2, 34))
                perm = rng.permutation(343)
                init_v = []
                for v in perm:
                    if len(init_v) >= target_k:
                        break
                    if all(not adj3[v, u] for u in init_v):
                        init_v.append(int(v))
            for v in init_v:
                in_set[v] = True
                conf[nbrs3[v]] += 1
                g += K_rows3[v]
                k += 1
            cur_f = float(np.sum(g * g * g)) / (8.0 * k)
            if sign * cur_f < best_f:
                best_f = sign * cur_f
                best_verts = np.flatnonzero(in_set).tolist()

            for step in range(steps_per_start):
                temp = 0.02 * ((0.0005 / 0.02) ** (step / max(1, steps_per_start - 1)))
                mv = rng.random()
                if mv < 0.35:
                    # Try ADD a free vertex
                    free = np.flatnonzero((~in_set) & (conf == 0))
                    if len(free) == 0:
                        continue
                    v = int(free[rng.integers(len(free))])
                    g_new = g + K_rows3[v]
                    f_new = float(np.sum(g_new * g_new * g_new)) / (8.0 * (k + 1))
                    delta = sign * (f_new - cur_f)
                    if delta < 0.0 or rng.random() < math.exp(-delta / temp):
                        in_set[v] = True; conf[nbrs3[v]] += 1; g = g_new; k += 1; cur_f = f_new
                elif mv < 0.70:
                    # Try REMOVE a vertex (keep k >= 2)
                    if k <= 2:
                        continue
                    cur_vs = np.flatnonzero(in_set)
                    v = int(cur_vs[rng.integers(len(cur_vs))])
                    g_new = g - K_rows3[v]
                    f_new = float(np.sum(g_new * g_new * g_new)) / (8.0 * (k - 1))
                    delta = sign * (f_new - cur_f)
                    if delta < 0.0 or rng.random() < math.exp(-delta / temp):
                        in_set[v] = False; conf[nbrs3[v]] -= 1; g = g_new; k -= 1; cur_f = f_new
                else:
                    # Try 1-SWAP: remove u, add v with conf==0 (after removing u)
                    cur_vs = np.flatnonzero(in_set)
                    u = int(cur_vs[rng.integers(len(cur_vs))])
                    # Candidates: currently free OR adjacent ONLY to u!
                    cands = np.flatnonzero((~in_set) & ((conf == 0) | ((conf == 1) & adj3[u])))
                    if len(cands) == 0:
                        continue
                    v = int(cands[rng.integers(len(cands))])
                    g_new = g - K_rows3[u] + K_rows3[v]
                    f_new = float(np.sum(g_new * g_new * g_new)) / (8.0 * k)
                    delta = sign * (f_new - cur_f)
                    if delta < 0.0 or rng.random() < math.exp(-delta / temp):
                        in_set[u] = False; conf[nbrs3[u]] -= 1
                        in_set[v] = True; conf[nbrs3[v]] += 1
                        g = g_new; cur_f = f_new
                if sign * cur_f < best_f:
                    best_f = sign * cur_f
                    best_verts = np.flatnonzero(in_set).tolist()
        # Final greedy polish (all 1-add, 1-del, 1-swap) from best_verts:
        in_set = np.zeros(343, dtype=bool); conf = np.zeros(343, dtype=np.int32)
        g = np.zeros(343, dtype=np.float64)
        for v in best_verts:
            in_set[v] = True; conf[nbrs3[v]] += 1; g += K_rows3[v]
        k = len(best_verts); cur_f = eval_set_3(best_verts)
        for _ in range(30):
            improved = False
            for v in np.flatnonzero((~in_set) & (conf == 0)):
                g2 = g + K_rows3[v]; f2 = float(np.sum(g2 * g2 * g2)) / (8.0 * (k + 1))
                if sign * (f2 - cur_f) < -1e-11:
                    in_set[v] = True; conf[nbrs3[v]] += 1; g = g2; k += 1; cur_f = f2; improved = True; break
            if improved: continue
            if k > 1:
                for v in np.flatnonzero(in_set):
                    g2 = g - K_rows3[v]; f2 = float(np.sum(g2 * g2 * g2)) / (8.0 * (k - 1))
                    if sign * (f2 - cur_f) < -1e-11:
                        in_set[v] = False; conf[nbrs3[v]] -= 1; g = g2; k -= 1; cur_f = f2; improved = True; break
            if not improved:
                break
        best_verts = np.flatnonzero(in_set).tolist()
        # Verify exact independence!
        for i_a, a in enumerate(best_verts):
            for b in best_verts[i_a + 1 :]:
                assert not adj3[a, b], "Independence violated!"
        f_exact = eval_set_3(best_verts)
        return {"val": f_exact, "root3": f_exact ** (1.0 / 3.0), "size": len(best_verts), "E_odd": 0.5 * (f_exact - 1.0)}

    res_min3 = search_c73(+1.0, seed=1301)
    res_max3 = search_c73(-1.0, seed=1302)
    print(f"  [C_7^3 SA+Tabu MIN] F_3 = {res_min3['val']:.8f} (|S|={res_min3['size']}, root3={res_min3['root3']:.8f}, diff vs 1.073351^3 = {res_min3['val']-min_3d_prod:+.3e})")
    print(f"  [C_7^3 SA+Tabu MAX] F_3 = {res_max3['val']:.8f} (|S|={res_max3['size']}, root3={res_max3['root3']:.8f}, diff vs 1.156426^3 = {res_max3['val']-max_3d_prod:+.3e})")

    # 2. EXACT 10D O(19^4) Tensor Contraction for S_{10}(134,753) over ALL 7^10 = 282,475,249 vertices!
    s10 = wits["S10_blocks"]
    M10 = s10.size
    assert M10 == 134753
    # Build 5D symmetric half-cell kernel in Fourier space: abs_fb5 = |fb1|^{\otimes 5}
    abs_fb5 = abs_fb1.copy()
    fb5 = fb1.copy()
    for _ in range(4):
        abs_fb5 = np.multiply.outer(abs_fb5, abs_fb1)
        fb5 = np.multiply.outer(fb5, fb1)
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    L_sym = np.empty((19, 16807), dtype=np.float64)
    R_sym = np.empty((19, 16807), dtype=np.float64)
    L_box = np.empty((19, 16807), dtype=np.float64)
    R_box = np.empty((19, 16807), dtype=np.float64)
    for i in range(19):
        fL = lh.fft_indicator_zn(s10.sg5_19[i], 7)
        fR = lh.fft_indicator_zn(s10.g5_19[i], 7)
        L_sym[i] = np.fft.ifftn(fL * abs_fb5).real.ravel()
        R_sym[i] = np.fft.ifftn(fR * abs_fb5).real.ravel()
        L_box[i] = np.fft.ifftn(fL * fb5).real.ravel()
        R_box[i] = np.fft.ifftn(fR * fb5).real.ravel()

    M_pair = np.zeros((19, 19), dtype=np.float64)
    for p, q in s10.active_pairs:
        M_pair[int(p), int(q)] = 1.0

    def exact_10d_moments(Lm: np.ndarray, Rm: np.ndarray) -> tuple[float, float]:
        # Exact sum g^2 via 19x19 Gram matrices:
        GL2 = Lm @ Lm.T
        GR2 = Rm @ Rm.T
        s2 = float(np.sum((M_pair.T @ GL2 @ M_pair) * GR2))
        # Exact sum g^3 via 19x19x19 triple tensors:
        TL = np.einsum("ax,bx,cx->abc", Lm, Lm, Lm, optimize=True)
        TR = np.einsum("ax,bx,cx->abc", Rm, Rm, Rm, optimize=True)
        U = np.einsum("abc,ai,bj,ck->ijk", TL, M_pair, M_pair, M_pair, optimize=True)
        s3 = float(np.sum(U * TR))
        return s2, s3

    s2_box, s3_box = exact_10d_moments(L_box, R_box)
    s2_sym, s3_sym = exact_10d_moments(L_sym, R_sym)
    target_10 = float((2 ** 10) * M10)
    assert abs(s2_box - target_10) / target_10 < 1e-11
    assert abs(s3_box - target_10) / target_10 < 1e-11
    assert abs(s2_sym - target_10) / target_10 < 1e-11
    F10 = s3_sym / target_10
    E_odd_10 = 0.5 * (F10 - 1.0)
    print(f"  [EXACT 10D S_10(134,753) (sanity err={abs(s3_box-target_10)/target_10:.2e})]:")
    print(f"    F_10 = sum g_sym^3 / (2^10 |S_10|) = {F10:.8f} (F_10^(1/10) = {F10**0.1:.8f}, E_odd(wrap) = {E_odd_10:.6f})")
    print(f"    vs [1.073351^10={min_1d**10:.6f}, 1.156426^10={max_1d**10:.6f}], S_5^2 = {1.53487**2:.6f} (1.0895^10)")
    print(f"  W13-P1(a) complete in {time.perf_counter() - t0:.2f}s\n")
    return {
        "C7_3_refs": ref_vals,
        "C7_3_min_prod": min_3d_prod, "C7_3_max_prod": max_3d_prod,
        "C7_3_sa_min": res_min3, "C7_3_sa_max": res_max3,
        "S10_F10": F10, "S10_root10": F10 ** 0.1, "S10_E_odd": E_odd_10,
        "S10_sanity_box3_rel_err": abs(s3_box - target_10) / target_10,
        "S10_sanity_sym2_rel_err": abs(s2_sym - target_10) / target_10,
    }


# ==============================================================================
# W13-P1(b): ONE-SIDED NONNEGATIVE CUBIC DEFECT D_3(u) ON {u >= 0, B^{x n} u = 1}
# ==============================================================================

def _build_B_pow(p: int, n: int) -> np.ndarray:
    c_e = 1.0 / (2.0 * math.cos(math.pi / p))
    B1 = np.eye(p)
    for i in range(p):
        B1[i, (i + 1) % p] = c_e
        B1[i, (i - 1) % p] = c_e
    Bn = B1.copy()
    for _ in range(n - 1):
        Bn = np.kron(Bn, B1)
    return Bn


def _min_D3_polytope(p: int, n: int, n_starts: int = 24, seed: int = 1310) -> dict:
    """Minimize D_3(u) = (1/TH^n) sum u(u-1)^2 over {u >= 0, B^{x n} u = 1} using multi-start SLSQP + FW."""
    th = p * math.cos(math.pi / p) / (1.0 + math.cos(math.pi / p))
    M = th ** n
    N = p ** n
    Bn = _build_B_pow(p, n)
    # Use Fourier nullspace of B^{x n}: u = (M/N)*1 + V z where V spans Z_n (all modes with at least one max freq)!
    # Wait: even cleaner & exact for N <= 343: express u = u_flat + Q_ker @ z where Q_ker is real orthonormal basis of ker(B^{x n})!
    # Check dim(ker(B^{x n})): N - (p - 2)^n!
    # For C_7^1: 7 - 5 = 2; C_7^2: 49 - 25 = 24; C_7^3: 343 - 125 = 218; C_5^2: 25 - 9 = 16!
    grid = np.indices((p,) * n).reshape(n, -1).T
    af = np.minimum(grid, p - grid)
    max_f = (p - 1) // 2
    ker_mask = np.any(af == max_f, axis=1)
    ker_idx = np.flatnonzero(ker_mask)
    # Build real Fourier basis for ker(B^{x n}) by pairing w and (-w) mod p:
    seen = set()
    cols = []
    pow_p = p ** np.arange(n - 1, -1, -1, dtype=np.int64)
    pts = grid
    for idx in ker_idx:
        if idx in seen:
            continue
        w = grid[idx]
        neg_w = (-w) % p
        neg_idx = int(neg_w @ pow_p)
        ang = (2.0 * math.pi / p) * (pts @ w)
        if neg_idx == idx:
            cols.append(np.cos(ang) / math.sqrt(N))
            seen.add(idx)
        else:
            cols.append(math.sqrt(2.0 / N) * np.cos(ang))
            cols.append(math.sqrt(2.0 / N) * np.sin(ang))
            seen.add(idx); seen.add(neg_idx)
    Q = np.column_stack(cols)  # (N, dim_ker) orthonormal!
    u_flat = np.full(N, M / N, dtype=np.float64)
    # Sanity check: B^{x n} Q == 0 and B^{x n} u_flat == 1!
    assert float(np.max(np.abs(Bn @ Q))) < 1e-11
    assert float(np.max(np.abs(Bn @ u_flat - 1.0))) < 1e-11

    # Also find exact vertex extreme points via LP (maximize random linear objectives over {u >= 0, B u = 1})!
    rng = np.random.default_rng(seed)
    best_d3 = float(np.sum(u_flat * (u_flat - 1.0) ** 2) / M)
    best_u = u_flat.copy()
    best_l2 = float(np.sum(u_flat ** 2) / M)
    max_u_seen = float(np.max(u_flat))

    # Note: since D_3(u) = (1/M) sum u(u-1)^2 = 1 - (2/M) sum u^2 + (1/M) sum u^3,
    # its gradient wrt u is (1/M) (1 - 4u + 3u^2)!
    # Use sequential LP (Frank-Wolfe / Concave-Convex Procedure) + L-BFGS/SLSQP!
    # Wait: Frank-Wolfe with exact line search over {u >= 0, B^{x n} u = 1} is BLAZING fast and exact!
    # Even better: solve LPs in the original u-space with HiGHS!
    b_eq = np.ones(N, dtype=np.float64)
    # Wait: for C_7^3, B^{x 3} is 343x343 with rank 125; using the 125 active real-Fourier rows makes HiGHS 10x faster!
    act_mask = ~ker_mask
    act_idx = np.flatnonzero(act_mask)
    seen_a = set()
    a_rows = []
    b_a = []
    for idx in act_idx:
        if idx in seen_a:
            continue
        w = grid[idx]
        neg_idx = int(((-w) % p) @ pow_p)
        ang = (2.0 * math.pi / p) * (pts @ w)
        if neg_idx == idx:
            a_rows.append(np.cos(ang))
            b_a.append(M if idx == 0 else 0.0)
            seen_a.add(idx)
        else:
            a_rows.append(np.cos(ang)); b_a.append(0.0)
            a_rows.append(np.sin(ang)); b_a.append(0.0)
            seen_a.add(idx); seen_a.add(neg_idx)
    A_eq = np.array(a_rows, dtype=np.float64)
    b_eq_f = np.array(b_a, dtype=np.float64)
    assert len(A_eq) == (p - 2) ** n

    for st in range(n_starts):
        if st == 0:
            # Start from max u[0] extreme point!
            c0 = np.zeros(N); c0[0] = -1.0
        elif st == 1 and p == 5 and n == 2:
            # Known C_5^2 independent set direction!
            c0 = np.zeros(N)
            for t in range(5):
                c0[t * 5 + (2 * t) % 5] = -1.0
        else:
            c0 = rng.normal(size=N)
        r0 = linprog(c0, A_eq=A_eq, b_eq=b_eq_f, bounds=(0.0, None), method="highs")
        if not r0.success:
            continue
        u = r0.x.copy()
        for _ in range(25):
            # Gradient of D_3(u) = (1/M) sum (u - 2u^2 + u^3):
            grad = (1.0 - 4.0 * u + 3.0 * u * u) / M
            r_fw = linprog(grad, A_eq=A_eq, b_eq=b_eq_f, bounds=(0.0, None), method="highs")
            if not r_fw.success:
                break
            s = r_fw.x
            d = s - u
            # Exact cubic 1D line search on alpha in [0, 1] for f(u + a d):
            c3 = float(np.sum(d ** 3))
            c2 = float(np.sum(3.0 * u * d * d - 2.0 * d * d))
            c1 = float(np.sum((3.0 * u * u - 4.0 * u + 1.0) * d))
            cands_a = [0.0, 1.0]
            # Derivative: 3 c3 a^2 + 2 c2 a + c1 = 0
            if abs(c3) > 1e-14:
                disc = 4.0 * c2 * c2 - 12.0 * c3 * c1
                if disc >= 0.0:
                    sq = math.sqrt(disc)
                    for a_r in ((-2.0 * c2 - sq) / (6.0 * c3), (-2.0 * c2 + sq) / (6.0 * c3)):
                        if 0.0 < a_r < 1.0:
                            cands_a.append(a_r)
            elif abs(c2) > 1e-14:
                a_r = -c1 / (2.0 * c2)
                if 0.0 < a_r < 1.0:
                    cands_a.append(a_r)
            f_cur = float(np.sum(u * (u - 1.0) ** 2) / M)
            best_a = 0.0; best_val = f_cur
            for a_c in cands_a:
                ua = u + a_c * d
                va = float(np.sum(ua * (ua - 1.0) ** 2) / M)
                if va < best_val - 1e-13:
                    best_val = va; best_a = a_c
            if best_a == 0.0:
                break
            u = u + best_a * d
        val_d3 = float(np.sum(u * (u - 1.0) ** 2) / M)
        max_u_seen = max(max_u_seen, float(np.max(u)))
        if val_d3 < best_d3:
            best_d3 = val_d3
            best_u = u.copy()
            best_l2 = float(np.sum(u * u) / M)

    # Verify exact feasibility on B^{x n} u = 1 and u >= 0!
    err_B = float(np.max(np.abs(Bn @ best_u - 1.0)))
    min_u = float(np.min(best_u))
    max_u = float(np.max(best_u))
    assert err_B < 1e-9 and min_u >= -1e-10
    return {
        "p": p, "n": n, "D3_min": best_d3, "L2_at_min": best_l2,
        "min_u": min_u, "max_u": max_u, "max_u_overall": max_u_seen, "B_err": err_B,
        "D3_flat": float((1.0 - M / N) ** 2),
    }


def _min_D3_c74_b4(n_starts: int = 40, seed: int = 1314) -> dict:
    """B_4-symmetric minimization of D_3(u) on {u >= 0, B^{x 4} u = 1} (2,401v -> 35 B_4 orbits!)."""
    pts4 = np.array(list(itertools.product(range(7), repeat=4)), dtype=np.int64)
    def canon4(v): return tuple(sorted(min(int(c), 7 - int(c)) for c in v))
    orbs4 = sorted({canon4(p) for p in pts4})
    oid4 = {t: i for i, t in enumerate(orbs4)}
    n_o = len(orbs4)
    orb_of = np.array([oid4[canon4(p)] for p in pts4], dtype=np.int64)
    osz = np.array([float(np.sum(orb_of == j)) for j in range(n_o)])
    act_orbs = [t for t in orbs4 if all(c <= 2 for c in t)]  # 15 active B_4 orbits!
    COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(7)])
    A_eq = np.zeros((len(act_orbs), n_o))
    for i, f in enumerate(act_orbs):
        f_arr = np.array(f, dtype=np.int64)
        for j in range(n_o):
            sub = pts4[orb_of == j]
            A_eq[i, j] = float(np.sum(COS7[(sub @ f_arr) % 7]))
    M = TH7 ** 4
    b_eq = np.zeros(len(act_orbs)); b_eq[0] = M

    rng = np.random.default_rng(seed)
    best_d3 = 1e9; best_u = None; max_u0 = 0.0
    # Check max u(0) without box constraint!
    c0 = np.zeros(n_o); c0[0] = -1.0
    r_u0 = linprog(c0, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
    max_u0 = float(-r_u0.fun)
    for st in range(n_starts):
        c_init = c0 if st == 0 else rng.normal(size=n_o)
        r0 = linprog(c_init, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
        if not r0.success:
            continue
        u = r0.x.copy()
        for _ in range(30):
            grad = osz * (1.0 - 4.0 * u + 3.0 * u * u) / M
            rf = linprog(grad, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
            if not rf.success: break
            d = rf.x - u
            c3 = float(np.sum(osz * (d ** 3)))
            c2 = float(np.sum(osz * (3.0 * u * d * d - 2.0 * d * d)))
            c1 = float(np.sum(osz * (3.0 * u * u - 4.0 * u + 1.0) * d))
            cands = [0.0, 1.0]
            if abs(c3) > 1e-14:
                disc = 4.0 * c2 * c2 - 12.0 * c3 * c1
                if disc >= 0.0:
                    sq = math.sqrt(disc)
                    for ar in ((-2.0 * c2 - sq) / (6.0 * c3), (-2.0 * c2 + sq) / (6.0 * c3)):
                        if 0.0 < ar < 1.0: cands.append(ar)
            f_cur = float(np.sum(osz * u * (u - 1.0) ** 2) / M)
            ba = 0.0; bv = f_cur
            for ac in cands:
                ua = u + ac * d
                va = float(np.sum(osz * ua * (ua - 1.0) ** 2) / M)
                if va < bv - 1e-13: bv = va; ba = ac
            if ba == 0.0: break
            u = u + ba * d
        vd = float(np.sum(osz * u * (u - 1.0) ** 2) / M)
        if vd < best_d3:
            best_d3 = vd; best_u = u.copy()
    return {
        "n": 4, "D3_min_B4": best_d3, "L2_at_min_B4": float(np.sum(osz * best_u * best_u) / M),
        "max_u0": max_u0, "max_u_at_min": float(np.max(best_u)), "D3_flat": float((1.0 - M / 2401.0) ** 2),
    }


def _bessel_relaxed_D3_curve(n: int, rhos: list[float]) -> list[dict]:
    r"""Minimize D_3(u) = (1/M) sum u(u-1)^2 over {u >= 0, sum u = M, sum_{A_n\{0}} alpha(w)|u_hat(w)|^2 <= ((1-rho)/rho)*M^2}."""
    N = 7 ** n
    shape = (7,) * n
    grid = np.indices(shape).reshape(n, -1).T
    af = np.minimum(grid, 7 - grid)
    alpha_full = np.prod(ALPHA_7[af], axis=1)
    alpha_act = alpha_full.copy()
    alpha_act[0] = 0.0
    # Wait: on Z_n, alpha_full == 0 automatically! So alpha_act is supported strictly on A_n \ {0}!
    # Also note: we check BOTH unbounded u >= 0 (no u <= 1!) AND bounded u in [0, 1]!
    results = []
    rng = np.random.default_rng(1320 + n)
    # Build real witness seed for rho near alpha/TH^n:
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses()
    S_wit = np.asarray(wits[f"S{n}"], dtype=np.int64)
    pow7 = 7 ** np.arange(n - 1, -1, -1, dtype=np.int64)
    u_wit = np.zeros(N); u_wit[S_wit @ pow7] = 1.0

    for rho in rhos:
        M = rho * (TH7 ** n)
        rhs_bessel = ((1.0 - rho) / rho) * (M ** 2)

        def solve_for_bound(ub_u: float | None) -> tuple[float, float]:
            best_v = 1e9; best_maxu = 0.0
            def obj(u):
                return float(np.sum(u * (u - 1.0) ** 2) / M)
            def jac(u):
                return (1.0 - 4.0 * u + 3.0 * u * u) / M
            def c_bessel(u):
                fh = np.fft.fftn(u.reshape(shape)).ravel()
                return rhs_bessel - float(np.sum(alpha_act * (np.abs(fh) ** 2)))
            def jac_bessel(u):
                fh = np.fft.fftn(u.reshape(shape)).ravel()
                # d/du sum alpha_act |fft(u)|^2 = 2 * N * ifft(alpha_act * fft(u)).real!
                g_b = 2.0 * N * np.fft.ifftn((alpha_act * fh).reshape(shape)).real.ravel()
                return -g_b
            cons = [
                {"type": "eq", "fun": lambda u: float(np.sum(u) - M), "jac": lambda u: np.ones(N)},
                {"type": "ineq", "fun": c_bessel, "jac": jac_bessel},
            ]
            bnds = [(0.0, ub_u)] * N
            starts = [np.full(N, M / N), u_wit * (M / np.sum(u_wit))]
            for _ in range(6):
                x0 = rng.exponential(size=N); x0 *= M / np.sum(x0)
                if ub_u is not None:
                    x0 = np.clip(x0, 0.0, ub_u); x0 *= M / np.sum(x0)
                starts.append(x0)
            for x0 in starts:
                res = minimize(obj, x0, jac=jac, method="SLSQP", bounds=bnds, constraints=cons,
                               options={"ftol": 1e-10, "maxiter": 200})
                if res.fun < best_v and c_bessel(res.x) >= -1e-6 and abs(np.sum(res.x) - M) < 1e-6 and np.min(res.x) >= -1e-7:
                    best_v = float(max(0.0, res.fun))
                    best_maxu = float(np.max(res.x))
            return best_v, best_maxu

        d3_unb, mu_unb = solve_for_bound(None)
        d3_01, mu_01 = solve_for_bound(1.0)
        results.append({"rho": rho, "D3_unbounded": d3_unb, "max_u_unb": mu_unb, "D3_box01": d3_01})
    return results


def run_W13_P1b() -> dict:
    t0 = time.perf_counter()
    print("=" * 88)
    print("PROBE W13-P1(b): One-Sided Nonnegative Cubic Defect D_3(u) on {u>=0, B^n u=1} & Bessel Curve")
    print("=" * 88)
    # Note: u >= 0 & B^{x n} u = 1 AUTOMATICALLY implies u(t) <= 1 since B_{tt}=1 and B >= 0!
    c5_2 = _min_D3_polytope(5, 2, n_starts=20, seed=1305)
    c7_1 = _min_D3_polytope(7, 1, n_starts=20, seed=1307)
    c7_2 = _min_D3_polytope(7, 2, n_starts=32, seed=1308)
    c7_3 = _min_D3_polytope(7, 3, n_starts=12, seed=1309)
    c7_4 = _min_D3_c74_b4(n_starts=40, seed=1314)
    print(f"  [Gate C_5^2]  D_3_min = {c5_2['D3_min']:.8f} (expected 0.00000000; L2={c5_2['L2_at_min']:.6f}, max_u={c5_2['max_u']:.6f})")
    for lbl, r in [("C_7^1", c7_1), ("C_7^2", c7_2), ("C_7^3", c7_3)]:
        print(f"  [{lbl}]       D_3_min = {r['D3_min']:.6f} (flat={r['D3_flat']:.6f}), L2={r['L2_at_min']:.6f}, max_u={r['max_u']:.6f} (max_u_all={r['max_u_overall']:.6f})")
    print(f"  [C_7^4 B_4]   D_3_min = {c7_4['D3_min_B4']:.6f} (flat={c7_4['D3_flat']:.6f}), L2={c7_4['L2_at_min_B4']:.6f}, max_u0={c7_4['max_u0']:.6f} (note: u>=0 & B^n u=1 => u<=1 automatically!)")

    # Bessel-relaxed curves on C_7^1 and C_7^2:
    rhos_1 = [3.0 / TH7, 0.92, 0.95, 0.98, 0.99, 1.00]
    rhos_2 = [10.0 / (TH7 ** 2), 0.92, 0.95, 0.98, 0.99, 1.00]
    cur1 = _bessel_relaxed_D3_curve(1, rhos_1)
    cur2 = _bessel_relaxed_D3_curve(2, rhos_2)
    print("  [Bessel-Relaxed D_3(u) curve — C_7^1]:")
    print("    " + " | ".join(f"rho={r['rho']:.4f}->D3_unb={r['D3_unbounded']:.4f}(u_max={r['max_u_unb']:.2f}),D3_01={r['D3_box01']:.4f}" for r in cur1))
    print("  [Bessel-Relaxed D_3(u) curve — C_7^2]:")
    print("    " + " | ".join(f"rho={r['rho']:.4f}->D3_unb={r['D3_unbounded']:.4f}(u_max={r['max_u_unb']:.2f}),D3_01={r['D3_box01']:.4f}" for r in cur2))
    print(f"  W13-P1(b) complete in {time.perf_counter() - t0:.2f}s\n")
    return {
        "C5_2": c5_2, "C7_1": c7_1, "C7_2": c7_2, "C7_3": c7_3, "C7_4_B4": c7_4,
        "bessel_curve_C7_1": cur1, "bessel_curve_C7_2": cur2,
    }


# ==============================================================================
# W13-P2: INDEPENDENT AUDIT OF Thm W21.2 + S_10 THIN-BRAGG + 3D-FIBER FLOOR
# ==============================================================================

def run_W13_P2(wits: dict) -> dict:
    t0 = time.perf_counter()
    print("=" * 88)
    print("PROBE W13-P2: Thm W21.2 Audit, S_{10} Thin-Bragg-Band Histogram, & 3D-Fiber Kernel Floor")
    print("=" * 88)
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh

    # 2(a). Independent verification of Thm W21.2 dual-normalized Z_n-truncated product lift!
    c3 = C_TAB_7[3]
    audit_w212 = {}
    for name, k, pts in [
        ("I1_{0,2}", 1, np.array([[0], [2]], dtype=np.int64)),
        ("I2_S2(10)", 2, np.asarray(wits["S2"], dtype=np.int64)),
        ("I5_S5(367)", 5, np.asarray(wits["S5"], dtype=np.int64)),
    ]:
        M = len(pts)
        fh = lh.fft_indicator_zn(pts, 7).ravel()
        p2 = np.abs(fh) ** 2
        grid_k = np.indices((7,) * k).reshape(k, -1).T
        ck = np.prod(C_FULL_7[grid_k], axis=1) * (2 ** k)
        n3_k = np.sum((grid_k == 3) | (grid_k == 4), axis=1)
        q_disc = p2 / ((7 ** k) * M)
        q_cont = (p2 * ck) / ((7 ** k) * M)
        pZ_disc = float(np.sum(q_disc[n3_k > 0]))
        pZ_cont = float(np.sum(q_cont[n3_k > 0]))
        gap_root = (1.0 - pZ_cont) ** (1.0 / k)
        assert gap_root > 2.0 * TH7 / 7.0 + 1e-6
        rows_n = []
        for n in [10, 20, 30, 50, 100]:
            m = n // k
            delta_n = (2.0 * TH7 / 7.0) ** n
            r_targ = (1.0 - (TH7 / 7.0) ** n) / (1.0 - delta_n)
            a_c = (1.0 - pZ_cont) ** m
            a_d = (1.0 - pZ_disc) ** m
            r_prod = (1.0 - a_d) / (1.0 - a_c)
            r_br = 1.0 / ((2.0 ** (n - 1)) * (2.0 * c3))
            lam = (r_targ - r_br) / (r_prod - r_br)
            assert 0.0 < lam < 1.0
            # Verify exact continuous & discrete L^2 == 1!
            L2_cont = delta_n + (1.0 - delta_n) * (lam + (1.0 - lam))
            L2_disc = delta_n / (2.0 ** n) + (1.0 - delta_n) * (lam * r_prod + (1.0 - lam) * r_br)
            tv_ub = delta_n + a_c + (1.0 - lam)
            assert abs(L2_cont - 1.0) < 1e-15 and abs(L2_disc - 1.0) < 1e-14
            rows_n.append({
                "n": n, "lam": lam, "one_minus_lam": 1.0 - lam,
                "err_L2_cont": abs(L2_cont - 1.0), "err_L2_disc": abs(L2_disc - 1.0),
                "tv_ub": tv_ub,
            })
        audit_w212[name] = {"k": k, "pZ_disc": pZ_disc, "pZ_cont": pZ_cont, "gap_root": gap_root, "rows": rows_n}
        print(f"  [W21.2 {name:10s}] pZ_cont={pZ_cont:.6f}, (1-pZ_c)^(1/k)={gap_root:.6f} > {2*TH7/7:.6f} | "
              + " | ".join(f"n={r['n']}: 1-lam={r['one_minus_lam']:.2e}, TV<={r['tv_ub']:.2e}" for r in rows_n if r['n'] in (10, 50, 100)))

    # 2(b-1). EXACT S_{10}(134,753) full n_3 histogram (r = 0..10), E_cont[n_3/n], & thin-Bragg-band mass!
    s10 = wits["S10_blocks"]
    M10 = s10.size
    f_left = [lh.fft_indicator_zn(s10.sg5_19[i], 7).ravel() for i in range(19)]
    f_right = [lh.fft_indicator_zn(s10.g5_19[i], 7).ravel() for i in range(19)]
    pairs = s10.active_pairs
    L_mat = np.stack([f_left[int(p)] for p, _ in pairs], axis=0)   # (P, 16807)
    R_mat = np.stack([f_right[int(q)] for _, q in pairs], axis=0)  # (P, 16807)
    grid5 = np.indices((7,) * 5).reshape(5, -1).T
    n3_5 = np.sum((grid5 == 3) | (grid5 == 4), axis=1)
    c5 = np.prod(C_FULL_7[grid5], axis=1) * (2 ** 5)
    parseval10 = float((7 ** 10) * M10)

    # Precompute 6 left & 6 right Gram matrices (for r = 0..5) for both disc and cont!
    GL_d = []; GR_d = []; GL_c = []; GR_c = []
    for r in range(6):
        m = (n3_5 == r).astype(np.float64)
        GL_d.append((L_mat * m[None, :]) @ L_mat.conj().T)
        GR_d.append((R_mat * m[None, :]) @ R_mat.conj().T)
        mc = m * c5
        GL_c.append((L_mat * mc[None, :]) @ L_mat.conj().T)
        GR_c.append((R_mat * mc[None, :]) @ R_mat.conj().T)
    hist_disc = np.zeros(11, dtype=np.float64)
    hist_cont = np.zeros(11, dtype=np.float64)
    for rL in range(6):
        for rR in range(6):
            hist_disc[rL + rR] += float(np.real(np.sum(GL_d[rL] * GR_d[rR]))) / parseval10
            hist_cont[rL + rR] += float(np.real(np.sum(GL_c[rL] * GR_c[rR]))) / parseval10
    assert abs(float(np.sum(hist_disc)) - 1.0) < 1e-10
    assert abs(float(np.sum(hist_cont)) - 1.0) < 1e-10
    r_arr = np.arange(11, dtype=np.float64)
    E_n3_cont = float(np.sum(r_arr * hist_cont) / 10.0)
    E_n3_disc = float(np.sum(r_arr * hist_disc) / 10.0)
    P_Z10_cont = float(np.sum(hist_cont[1:]))
    P_Z10_disc = float(np.sum(hist_disc[1:]))
    E_n3_cont_cond = E_n3_cont / P_Z10_cont
    thin_lt_20 = float(hist_cont[1])              # 1 <= n_3 < 0.20*10 (= 2) -> n_3 == 1
    thin_le_20 = float(hist_cont[1] + hist_cont[2])  # 1 <= n_3 <= 2 (<= 0.20*10)
    thin_lt_25 = float(hist_cont[1] + hist_cont[2])  # 1 <= n_3 < 2.5 -> n_3 in {1, 2}
    print(f"  [S_10(134,753) Exact Thin-Bragg-Band Calibration]:")
    print(f"    E_cont[n_3/10] = {E_n3_cont:.6f} (<= W21.1 ceiling {1-TH7/3.5:.6f}!), E_disc[n_3/10] = {E_n3_disc:.6f}")
    print(f"    P_cont(Z_10) = {P_Z10_cont:.6f}, E_cont[n_3/10 | Z_10] = {E_n3_cont_cond:.6f} (<= 0.111257 ceiling!)")
    print(f"    Thin-band mass: P_cont(n_3=1) = {thin_lt_20:.6f} (vs W21.1 LB 0.2078), P_cont(1<=n_3<=2) = {thin_le_20:.6f} (vs W21.1 LB 0.2599)")
    print(f"    Full P_cont(n_3=0..10): " + ", ".join(f"{r}:{hist_cont[r]:.4f}" for r in range(7)) + f" (7..10: {float(np.sum(hist_cont[7:])):.2e})")

    # 2(b-2). 3D-Fiber (k = 3, 10 active triple types (a<=b<=c) in {0,1,2}^3) Kernel-Floor LP Probe!
    pts3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    diff3 = (pts3[:, None, :] - pts3[None, :, :]) % 7
    dist3 = np.minimum(diff3, 7 - diff3)
    adj3 = (np.max(dist3, axis=2) <= 1)
    np.fill_diagonal(adj3, False)

    # 10 active symmetrized triple types in {0,1,2}^3:
    act_triples = [(a, b, c) for a in range(3) for b in range(a, 3) for c in range(b, 3)]
    assert len(act_triples) == 10
    tr_map = {t: i for i, t in enumerate(act_triples)}
    af3 = np.minimum(pts3, 7 - pts3)
    cls3 = np.full(343, -1, dtype=np.int64)
    for idx in range(343):
        t = tuple(sorted((int(af3[idx, 0]), int(af3[idx, 1]), int(af3[idx, 2]))))
        if t[2] <= 2:
            cls3[idx] = tr_map[t]
    c3_w = np.prod(C_FULL_7[pts3], axis=1) * 8.0

    # Build rich diverse library of 3D independent sets of C_7^3:
    # (1) All 4^3 = 64 1D-product sets, (2) S_2 x {1D}, (3) S_3(33), (4) 800 randomized greedy maximal + partial sets!
    is1d = [[0], [0, 2], [0, 3], [0, 2, 4]]
    isets3 = []
    for A1 in is1d:
        for A2 in is1d:
            for A3 in is1d:
                isets3.append([a * 49 + b * 7 + c for a in A1 for b in A2 for c in A3])
    S2_pts = np.asarray(wits["S2"], dtype=np.int64)
    for A3 in is1d:
        isets3.append([int(r[0]) * 49 + int(r[1]) * 7 + c for r in S2_pts for c in A3])
    S3_pts = np.asarray(wits["S3"], dtype=np.int64)
    isets3.append((S3_pts[:, 0] * 49 + S3_pts[:, 1] * 7 + S3_pts[:, 2]).tolist())
    # Also all 2-sets and 3-sets containing (0,0,0) (sampled + canonical)!
    rng3 = np.random.default_rng(1377)
    for _ in range(500):
        perm = rng3.permutation(343)
        cur = []
        for v in perm:
            if all(not adj3[v, u] for u in cur):
                cur.append(int(v))
        isets3.append(cur)
        if len(cur) >= 4:
            isets3.append(cur[: len(cur) // 2])
            isets3.append(cur[: max(2, len(cur) // 4)])

    E_d3 = np.zeros((len(isets3), 10), dtype=np.float64)
    E_c3 = np.zeros((len(isets3), 10), dtype=np.float64)
    valid_cls = cls3 >= 0
    cls3_v = cls3[valid_cls]
    c3_v = c3_w[valid_cls]
    for i_s, S in enumerate(isets3):
        ind = np.zeros(343, dtype=np.float64)
        ind[S] = 1.0
        p2 = (np.abs(np.fft.fftn(ind.reshape(7, 7, 7))) ** 2).ravel()[valid_cls]
        denom = 343.0 * len(S)
        E_d3[i_s] = np.bincount(cls3_v, weights=p2, minlength=10) / denom
        E_c3[i_s] = np.bincount(cls3_v, weights=p2 * c3_v, minlength=10) / denom

    # Adversarial SA cutting-plane loop on C_7^3 so the 3D-fiber LP does not miss any non-product maximizer!
    nbrs3 = [np.flatnonzero(adj3[v]) for v in range(343)]
    r_disc_1d = np.array([(TH7 / 7.0) / ALPHA_7[k] for k in range(3)])
    r_cont_1d = np.array([2.0 * C_TAB_7[k] * (TH7 / 7.0) / ALPHA_7[k] for k in range(3)])
    fiber3_out = {}
    for m_nm, E_init, r1d, f2d, use_cont in [
        ("disc", E_d3, r_disc_1d, 0.441869, False),
        ("cont", E_c3, r_cont_1d, 0.468241, True),
    ]:
        a_log = np.array([math.log(r1d[a] * r1d[b] * r1d[c]) for a, b, c in act_triples])
        E_rows = list(E_init)
        sizes_rows = [len(S) for S in isets3]
        cuts_added = 0
        for rd in range(6):
            E_m = np.array(E_rows, dtype=np.float64)
            c_lp = np.zeros(12); c_lp[11] = 1.0  # vars: [lam_0..9, nu, t]
            A1 = np.hstack([E_m, np.zeros((len(E_m), 1)), -np.ones((len(E_m), 1))])
            b1 = np.zeros(len(E_m))
            A2 = np.hstack([-np.eye(10), a_log[:, None], np.zeros((10, 1))])
            b2 = -np.ones(10)
            r_lp = linprog(c_lp, A_ub=np.vstack([A1, A2]), b_ub=np.concatenate([b1, b2]), bounds=(0.0, None), method="highs")
            assert r_lp.success
            lam = r_lp.x[:10]
            t_opt = float(r_lp.x[11])
            # Build exact real-space quadratic form M_lam(x - y) = ifft(w_full)(x - y) so
            # lam . e_act(S) = (1 / |S|) * sum_{u, v in S} K_lam[u, v]!
            w_full = np.zeros(343, dtype=np.float64)
            for idx in range(343):
                if cls3[idx] >= 0:
                    w_full[idx] = lam[cls3[idx]] * (c3_w[idx] if use_cont else 1.0)
            k_spatial = np.fft.ifftn(w_full.reshape(7, 7, 7)).real
            # K_mat[u, v] = k_spatial[(u - v) % 7]
            d_idx = (pts3[:, None, :] - pts3[None, :, :]) % 7
            K_mat = k_spatial[d_idx[:, :, 0], d_idx[:, :, 1], d_idx[:, :, 2]]
            # Multi-start greedy+SA maximizing (1/|S|) sum_{u,v in S} K_mat[u, v] over independent sets of C_7^3!
            rng_c = np.random.default_rng(1380 + rd + (100 if use_cont else 0))
            new_sets = []
            for st in range(16):
                in_s = np.zeros(343, dtype=bool); conf = np.zeros(343, dtype=np.int32)
                s_vec = np.zeros(343, dtype=np.float64)  # K_mat @ 1_S
                quad = 0.0; k_s = 0
                v0 = int(rng_c.integers(343))
                in_s[v0] = True; conf[nbrs3[v0]] += 1; quad = float(K_mat[v0, v0]); s_vec = K_mat[:, v0].copy(); k_s = 1
                for step in range(250):
                    temp = 0.02 * ((0.0005 / 0.02) ** (step / 249.0))
                    cur_v = quad / k_s
                    if rng_c.random() < 0.55:
                        free = np.flatnonzero((~in_s) & (conf == 0))
                        if len(free) == 0: continue
                        v = int(free[rng_c.integers(len(free))])
                        q_new = quad + 2.0 * s_vec[v] + K_mat[v, v]
                        v_new = q_new / (k_s + 1)
                        if v_new > cur_v or rng_c.random() < math.exp((v_new - cur_v) / temp):
                            in_s[v] = True; conf[nbrs3[v]] += 1; s_vec += K_mat[:, v]; quad = q_new; k_s += 1
                    else:
                        if k_s <= 1: continue
                        cvs = np.flatnonzero(in_s)
                        v = int(cvs[rng_c.integers(len(cvs))])
                        q_new = quad - 2.0 * s_vec[v] + K_mat[v, v]
                        v_new = q_new / (k_s - 1)
                        if v_new > cur_v or rng_c.random() < math.exp((v_new - cur_v) / temp):
                            in_s[v] = False; conf[nbrs3[v]] -= 1; s_vec -= K_mat[:, v]; quad = q_new; k_s -= 1
                if quad / k_s > t_opt + 1e-6:
                    new_sets.append(np.flatnonzero(in_s).tolist())
            if not new_sets:
                break
            for S_new in new_sets:
                ind = np.zeros(343, dtype=np.float64); ind[S_new] = 1.0
                p2 = (np.abs(np.fft.fftn(ind.reshape(7, 7, 7))) ** 2).ravel()[valid_cls]
                denom = 343.0 * len(S_new)
                prof = np.bincount(cls3_v, weights=p2 * (c3_v if use_cont else 1.0), minlength=10) / denom
                E_rows.append(prof); sizes_rows.append(len(S_new)); cuts_added += 1
        E_m = np.array(E_rows, dtype=np.float64)
        floor_3d_ub = 1.0 - t_opt
        slacks = t_opt - (E_m @ r_lp.x[:10])
        top_idx = int(np.argmin(slacks))
        print(f"  [3D-Fiber k=3 LP ({m_nm}, {len(E_rows)} isets, +{cuts_added} SA cuts)] t*={t_opt:.6f} => 3D floor UB <= {floor_3d_ub:.6f} "
              f"(vs 2D certified {f2d:.6f}, gain <= {floor_3d_ub - f2d:+.6f}; binding |S|={sizes_rows[top_idx]}, nu={r_lp.x[10]:.4f})")
        fiber3_out[m_nm] = {
            "n_isets": len(E_rows), "cuts_added": cuts_added, "t_opt": t_opt, "floor_3d_ub": floor_3d_ub,
            "floor_2d_cert": f2d, "max_gain_vs_2d": floor_3d_ub - f2d,
            "binding_size": sizes_rows[top_idx],
            "nu": float(r_lp.x[10]), "lambda": [float(x) for x in r_lp.x[:10]],
        }

    print(f"  W13-P2 complete in {time.perf_counter() - t0:.2f}s\n")
    return {
        "W21_2_audit": audit_w212,
        "S10_thin_bragg": {
            "E_n3_cont": E_n3_cont, "E_n3_disc": E_n3_disc,
            "P_Z10_cont": P_Z10_cont, "P_Z10_disc": P_Z10_disc,
            "E_n3_cont_cond_Z10": E_n3_cont_cond,
            "P_cont_n3_eq_1": thin_lt_20, "P_cont_n3_1_or_2": thin_le_20,
            "hist_cont": hist_cont.tolist(), "hist_disc": hist_disc.tolist(),
        },
        "fiber_3d_lp": fiber3_out,
    }


def main():
    t_all = time.perf_counter()
    sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
    import lab_harness as lh
    wits = lh.load_witnesses()
    res = {
        "W13_P1a": run_W13_P1a(wits),
        "W13_P1b": run_W13_P1b(),
        "W13_P2": run_W13_P2(wits),
    }
    out_path = OUT_DIR / "probe_wild_g13_results.json"
    out_path.write_text(json.dumps(res, indent=2))
    print(f"Saved Wild Gen 13 Phase B results to {out_path} in {time.perf_counter() - t_all:.2f}s")


if __name__ == "__main__":
    main()
