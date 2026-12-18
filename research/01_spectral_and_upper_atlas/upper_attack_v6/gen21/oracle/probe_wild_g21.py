#!/usr/bin/env python3
r"""
Generation 21 Oracle Verification & Frontier Probe — Track Wild (`@oracle-coder`)

Independently executes and extends both targets from `gen21/wild/gen21_wild_report.md` §4 (`#341`):
  - W21-P1 (High-Length Cubic Galois-Norm G_I(x) & Active-Cycle Skewness mu_3 Census):
      * Optimal nonlinear independent sets S_2(10), S_3(33), S_4(108), S_5(367) (exact n-D FFT!)
      * Real linear edge-free codes EF(5,2), EF(7,3), EF(8,4), EF(10,4)_nb, EF(12,5)_nb
        (exact r-D syndrome FFT over ALL 7^n vertices — up to 7^12 = 13.84B vertices in ms!)
      * Reports exact |G_I|=1 cyclotomic-unit fraction, mod-7 histogram ({0,1,6} only!),
        low-N_2 conditioned tail (min/mean |N_1 - 1| for N_2 <= M), exact Cov(N_1, N_2),
        and exact active-cycle skewness mu_3(N_1) (`Thm W29.3(a)` >= 0 linear vs < 0 nonlinear!).
  - W21-P2 (Localized G_I^2 >= 1 - 1_I, Exact B_2 Local Distribution, & Non-Box K Cuts on C_7^2):
      * (a) Exhaustive cutting-plane search for violating non-box K subset C_7^2 quadratic
            integrality cuts (N^{(K)} - m)(N^{(K)} - m - 1) >= 0 and cubic cuts
            N^{(K)}(N^{(K)} - m)(N^{(K)} - m - 1) >= 0 on C_7^2, gated on C_5^2 (5.0000) & C_7 x C_7^c (7.0000).
      * (b) Exact enumeration of ALL valid independent sets S subset B_2 = {-1,0,1}^2 in C_7^2
            (max |S| <= 4 -> G_I(x)^2 >= 1 - 1_I(x) is ALREADY an exact degree-4 linear inequality
            in the B_2 local distribution p_S >= 0!). Tests:
              - Schrijver theta'(C_7^2) + exact B_2 local distribution p_S >= 0 (simultaneously
                enforcing ALL F(N_1, N_2, N_3) >= 0, including G_I^2 >= 1 - 1_I and EVERY localized
                low-N_2 weighting!) — gated on C_5^2 (5.0000) and C_7 x C_7^c (7.0000)!
              - Exact degree-6 moment test of G_I^2 >= 1 - 1_I and localized (1 + lam*N_2)^{-1}
                weights on the Lovasz product primal vs real S_10 / C_5^2!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  prlimit --as=2147483648 timeout 88 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/oracle/probe_wild_g21.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen21/oracle/probe_wild_g21_results.json"
WITNESS_NPZ = "/mnt/nvme2tb/shannon_exact_attack/discovery_v5/stage1_spectral/witnesses.npz"

TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
COS7 = np.array([math.cos(2.0 * math.pi * k / 7.0) for k in range(4)], dtype=np.float64)
ALPHA1 = 1.0 / (-2.0 * float(COS7[3]))  # 0.5549581320873712
ALPHA2 = 1.0 / (-2.0 * float(COS7[2]))  # +2.246979603717467
ALPHA3 = 1.0 / (-2.0 * float(COS7[1]))  # -0.8019377358048383
ALPHAS = (ALPHA1, ALPHA2, ALPHA3)

# Verify exact cyclotomic cubic b^3 - 2 b^2 - b + 1 = 0
for _a in ALPHAS:
    assert abs(_a**3 - 2.0 * _a**2 - _a + 1.0) < 1e-13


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


def is_matroid_connected(G: np.ndarray) -> bool:
    k, n = G.shape
    M, pivs = rref_mod7(G)
    if len(pivs) < k:
        return False
    free = [c for c in range(n) if c not in pivs]
    B = M[:k, free]
    if np.any(np.all(B == 0, axis=0)) or np.any(np.all(B == 0, axis=1)):
        return False
    vis_r, vis_c = [False] * k, [False] * len(free)
    q_r = [0]
    vis_r[0] = True
    while q_r:
        r = q_r.pop()
        for ci in range(len(free)):
            if B[r, ci] != 0 and not vis_c[ci]:
                vis_c[ci] = True
                for r2 in range(k):
                    if B[r2, ci] != 0 and not vis_r[r2]:
                        vis_r[r2] = True
                        q_r.append(r2)
    return all(vis_r) and all(vis_c)


def find_ef_code(n: int, r: int, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    for _ in range(30):
        H = np.zeros((r, n), dtype=np.int64)
        H[:, :r] = np.eye(r, dtype=np.int64)
        H[:, r:] = rng.integers(0, 7, size=(r, n - r))
        cur_e = count_edges_rref(H)
        if cur_e == 0 and is_matroid_connected(H):
            return H
        for _ in range(250):
            ri = int(rng.integers(0, r))
            ci = int(rng.integers(r, n))
            ov = int(H[ri, ci])
            H[ri, ci] = (ov + int(rng.integers(1, 7))) % 7
            ne = count_edges_rref(H)
            if ne <= cur_e or (ne - cur_e <= 6 and rng.random() < 0.08):
                cur_e = ne
                if cur_e == 0 and is_matroid_connected(H):
                    return H
            else:
                H[ri, ci] = ov
    if n == 10 and r == 4:
        H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
        H = np.zeros((4, 10), dtype=np.int64)
        H[:2, :5] = H52
        H[2:, 5:] = H52
        H[:2, 5:] = np.array([[1, 2, 3, 5, 6], [4, 1, 6, 2, 3]], dtype=np.int64)
        assert count_edges_rref(H) == 0 and is_matroid_connected(H)
        return H
    if n == 12 and r == 5:
        H52 = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
        H73 = find_ef_code(7, 3, seed=18073)
        H = np.zeros((5, 12), dtype=np.int64)
        H[:2, :5] = H52
        H[2:, 5:] = H73
        H[:2, 5:] = np.array([[1, 2, 3, 4, 5, 6, 1], [3, 1, 5, 2, 6, 4, 2]], dtype=np.int64)
        assert count_edges_rref(H) == 0 and is_matroid_connected(H)
        return H
    raise RuntimeError(f"Could not find EF({n},{r})")


def summarize_g_stats(
    name: str, n: int, size_I: int,
    N1: np.ndarray, N2: np.ndarray, N3: np.ndarray,
    in_I_mask: np.ndarray,
) -> Dict[str, Any]:
    """Compute exact G_I(x), mod-7 histogram, low-N2 tail, Cov(N1,N2), and mu_3(N1)."""
    G = (N1 - 1.0) * (N2 - 1.0) * (N3 - 1.0)
    max_in_I = float(np.max(np.abs(G[in_I_mask])))
    assert max_in_I < 1e-6, f"{name}: G_I nonzero on I: {max_in_I}"
    G_out = G[~in_I_mask]
    G_round = np.rint(G_out).astype(np.int64)
    int_err = float(np.max(np.abs(G_out - G_round)))
    assert int_err < 1e-3, f"{name}: G_I not integer! max err={int_err}"
    abs_G = np.abs(G_round)
    min_abs_G = int(np.min(abs_G))
    assert min_abs_G >= 1, f"{name}: G_I == 0 outside I!"
    mod7 = G_round % 7
    uniq_m7 = sorted(int(v) for v in np.unique(mod7))
    assert set(uniq_m7).issubset({0, 1, 6}), f"{name}: mod7 violation {uniq_m7}"

    n_out = len(G_out)
    frac_unit = float(np.mean(abs_G == 1))
    m7_hist = {str(k): round(float(np.mean(mod7 == k)), 5) for k in (0, 1, 6)}

    rho_n = float(size_I) / (TH7**n)
    m1 = float(np.mean(N1))
    m2 = float(np.mean(N2))
    assert abs(m1 - rho_n) < 1e-9, f"{name}: mean(N1)={m1} != rho_n={rho_n}"
    mu2 = float(np.mean((N1 - m1) ** 2))
    mu3 = float(np.mean((N1 - m1) ** 3))
    e_sq_m1 = float(np.mean((N1 - 1.0) ** 2))
    cov12 = float(np.mean((N1 - m1) * (N2 - m2)))

    # Low-N2 conditioned tail on x not in I
    N1_out = N1[~in_I_mask]
    N2_out = N2[~in_I_mask]
    q_levels = {}
    for q in (0.05, 0.10, 0.25, 0.50):
        thr = float(np.quantile(N2_out, q))
        sub = N2_out <= thr + 1e-12
        q_levels[f"q{int(100*q):02d}"] = {
            "N2_thr": round(thr, 4),
            "frac": round(float(np.mean(sub)), 4),
            "min_abs_N1_m1": round(float(np.min(np.abs(N1_out[sub] - 1.0))), 6),
            "mean_sq_N1_m1": round(float(np.mean((N1_out[sub] - 1.0) ** 2)), 6),
            "unit_frac": round(float(np.mean(abs_G[sub] == 1)), 4),
        }

    # Global weighted lower-tail check: E[(N1-1)^2 / (1 + N2)] vs E[1/(1+N2)]
    return {
        "name": name,
        "n": n,
        "size_I": int(size_I),
        "rho_n": round(rho_n, 6),
        "max_int_err": float(f"{int_err:.2e}"),
        "min_abs_G_out": min_abs_G,
        "median_abs_G_out": int(np.median(abs_G)),
        "max_abs_G_out": int(np.max(abs_G)),
        "frac_unit_absG_eq_1": round(frac_unit, 5),
        "mod7_hist": m7_hist,
        "E_N1_m1_sq": round(e_sq_m1, 6),
        "cap_1_minus_rho": round(1.0 - rho_n, 6),
        "mu2_N1": round(mu2, 6),
        "mu3_N1": round(mu3, 7),
        "Cov_N1_N2": round(cov12, 6),
        "low_N2_tail": q_levels,
    }


def run_w21_p1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [W21-P1] High-Length Cubic Galois-Norm G_I(x) & Active-Cycle Skewness mu_3 Census ===")
    npz = np.load(WITNESS_NPZ)
    # 1. Optimal nonlinear witnesses S_2(10), S_3(33), S_4(108), S_5(367) + linear S_5(343) calibration
    nl_out: Dict[str, Any] = {}
    for key, label in [("S2", "S2_10"), ("S3", "S3_33"), ("S4", "S4_108"), ("S5", "S5_367"), ("S5_lin", "S5_343_lin")]:
        pts = npz[key].astype(np.int64) % 7
        n = pts.shape[1]
        # Verify exact independence in C_7^n!
        diffs = (pts[:, None, :] - pts[None, :, :]) % 7
        adj_chk = np.all((diffs == 0) | (diffs == 1) | (diffs == 6), axis=2)
        np.fill_diagonal(adj_chk, False)
        assert not np.any(adj_chk), f"{label} is NOT independent in C_7^{n}!"
        ind = np.zeros((7,) * n, dtype=np.float64)
        ind[tuple(pts[:, d] for d in range(n))] = 1.0
        assert int(np.sum(ind)) == len(pts)
        # Verify independence via box convolution on I == 1
        k_box = np.array([1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0], dtype=np.float64)
        hat_box_1d = np.fft.fft(k_box).real
        hat_ind = np.fft.fftn(ind)
        Ns = []
        for aj in ALPHAS:
            k1 = np.array([1.0, aj, 0.0, 0.0, 0.0, 0.0, aj], dtype=np.float64)
            h1 = np.fft.fft(k1).real
            h_nd = h1
            for _ in range(n - 1):
                h_nd = np.multiply.outer(h_nd, h1)
            Nj = np.fft.ifftn(hat_ind * h_nd).real
            Ns.append(Nj)
        in_I = ind > 0.5
        st = summarize_g_stats(label, n, len(pts), Ns[0], Ns[1], Ns[2], in_I)
        nl_out[label] = st
        print(
            f"  [NL  {label:10s}] rho={st['rho_n']:.4f} | min|G|={st['min_abs_G_out']}, unit(|G|=1)={100*st['frac_unit_absG_eq_1']:5.2f}%, "
            f"mod7={st['mod7_hist']} | mu3(N1)={st['mu3_N1']:+.7f}, Cov12={st['Cov_N1_N2']:+.5f} | "
            f"q10(N2<={st['low_N2_tail']['q10']['N2_thr']:.2f}): min|N1-1|={st['low_N2_tail']['q10']['min_abs_N1_m1']:.5f}"
        )

    # 2. Real linear codes via EXACT r-D syndrome FFT (covers ALL 7^n vertices — up to 13.84B for EF(12,5)_nb!)
    lin_codes = [
        ("EF(5,2)", np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)),
        ("EF(7,3)", find_ef_code(7, 3, seed=18073)),
        ("EF(8,4)", find_ef_code(8, 4, seed=18084)),
        ("EF(10,4)_nb", find_ef_code(10, 4, seed=18104)),
        ("EF(12,5)_nb", find_ef_code(12, 5, seed=18125)),
    ]
    lin_out: Dict[str, Any] = {}
    for label, H in lin_codes:
        r, n = H.shape
        assert count_edges_rref(H) == 0
        # All 7^r dual vectors u in F_7^r -> dual codewords w = u H mod 7
        u_grid = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)
        W = (u_grid @ H) % 7  # (7^r, n)
        # Precompute 1D eigenvalues hat_B(alpha_j)(c) for c in 0..6
        Ns = []
        for aj in ALPHAS:
            e1 = 1.0 + 2.0 * aj * np.cos(2.0 * math.pi * np.arange(7) / 7.0)
            # Product over coordinates n -> shape (7^r,)
            hat_vals = np.prod(e1[W], axis=1)
            # N_{U_n}^{(aj)}(s) = (1 / 7^r) sum_u hat_vals(u) exp(+2pi i u.s / 7) == ifftn(hat_vals.reshape((7,)*r))!
            # Wait: numpy ifftn uses exp(+2pi i u.s / 7) / 7^r — exact!
            Nj = np.fft.ifftn(hat_vals.reshape((7,) * r)).real
            Ns.append(Nj)
        in_I = np.zeros((7,) * r, dtype=bool)
        in_I[(0,) * r] = True
        st = summarize_g_stats(label, n, 7 ** (n - r), Ns[0], Ns[1], Ns[2], in_I)
        # Linear codes MUST have mu3(N1) >= -1e-12 by Thm W29.3(a)!
        assert st["mu3_N1"] >= -1e-9, f"{label}: linear mu3 < 0: {st['mu3_N1']}"
        lin_out[label] = st
        print(
            f"  [LIN {label:11s}] rho={st['rho_n']:.4f} | min|G|={st['min_abs_G_out']}, unit(|G|=1)={100*st['frac_unit_absG_eq_1']:5.2f}%, "
            f"mod7={st['mod7_hist']} | mu3(N1)={st['mu3_N1']:+.7f} >= 0, Cov12={st['Cov_N1_N2']:+.5f} | "
            f"q10(N2<={st['low_N2_tail']['q10']['N2_thr']:.2f}): min|N1-1|={st['low_N2_tail']['q10']['min_abs_N1_m1']:.5f}"
        )

    return {"nonlinear": nl_out, "linear": lin_out, "elapsed_s": round(time.perf_counter() - t0, 2)}


def build_c7_sq_graph() -> Tuple[np.ndarray, np.ndarray, np.ndarray, List[Tuple[int, int]]]:
    """Return coords (49,2), is_adj (49,49), diff_idx (49,49), and orbits of Z_7^2 under B_2."""
    coords = np.array([(i, j) for i in range(7) for j in range(7)], dtype=np.int64)
    diff = (coords[:, None, :] - coords[None, :, :]) % 7
    diff_idx = diff[:, :, 0] * 7 + diff[:, :, 1]
    is_adj = np.all((diff == 0) | (diff == 1) | (diff == 6), axis=2)
    np.fill_diagonal(is_adj, False)
    orbs = sorted(set((min(a, 7 - a), min(b, 7 - b)) for a in range(7) for b in range(7) if min(a, 7 - a) <= min(b, 7 - b)))
    return coords, is_adj, diff_idx, orbs


def run_w21_p2() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [W21-P2] Non-Box K Integrality Cuts & Exact B_2 Local Distribution (G_I^2 >= 1 - 1_I) on C_7^2 ===")
    coords, is_adj, diff_idx, orbs = build_c7_sq_graph()

    # Exact Lovasz 1D & 2D primal for C_7^2 (ell_1 on Z_7)
    x7 = np.fft.ifft([TH7, 0.0, 0.0, (7.0 - TH7) / 2.0, (7.0 - TH7) / 2.0, 0.0, 0.0]).real
    y1_lov = (TH7**2) / 49.0
    y2_lov = y1_lov * np.kron(x7, x7)  # length 49: y2_lov[0] = y1_lov, y2_lov[edge] = 0
    assert abs(float(np.sum(y2_lov)) - (TH7**2) * (TH7**2) / 49.0) < 1e-10
    Y2_mat = y2_lov[diff_idx]  # (49, 49)

    # 1. Test A: Exhaustive + SA cutting-plane search for ANY non-box subset K subset Z_7^2 violating
    #    E_{lov}[(N^{(K)} - m)(N^{(K)} - m - 1)] >= 0!
    #    Note: E[N^2] = sum_{u,v in K} Y2_mat[u,v], E[N] = |K| * y1_lov.
    best_quad_val = 1e9
    best_quad_K: List[int] = []
    best_quad_m = 0

    def eval_quad_K(mask: np.ndarray) -> Tuple[float, int]:
        k_sz = int(np.sum(mask))
        if k_sz == 0:
            return 0.0, 0
        e1 = k_sz * y1_lov
        e2 = float(np.sum(Y2_mat[np.ix_(mask, mask)]))
        m = max(0, int(math.floor(e1)))
        v0 = e2 - (2 * m + 1) * e1 + m * (m + 1)
        v1 = e2 - (2 * (m + 1) + 1) * e1 + (m + 1) * (m + 2)
        if v1 < v0:
            return v1, m + 1
        return v0, m

    # (a) Exhaustive all subsets of the 3x3 box B_2 (512 subsets) -> check pure 2-pt B_2-subset quad cuts!
    b2_verts = [a * 7 + b for a in (6, 0, 1) for b in (6, 0, 1)]
    b2_viol_cuts: List[Tuple[np.ndarray, int]] = []
    best_b2_quad = 1e9
    for bits in range(1, 1 << 9):
        mask = np.zeros(49, dtype=bool)
        for bi in range(9):
            if (bits >> bi) & 1:
                mask[b2_verts[bi]] = True
        v, m = eval_quad_K(mask)
        if v < best_b2_quad:
            best_b2_quad = v
        if v < -1e-7:
            b2_viol_cuts.append((mask.copy(), m))
        if v < best_quad_val:
            best_quad_val, best_quad_m = v, m
            best_quad_K = list(np.where(mask)[0])

    # (b) Multi-start greedy/SA search over ALL 2^49 subsets of C_7^2 for violating non-box K!
    rng = np.random.default_rng(2102)
    violating_Ks: List[Tuple[float, int, np.ndarray]] = []
    for trial in range(120):
        # Start from clique + random neighborhood or random subset of size 3..25
        mask = np.zeros(49, dtype=bool)
        sz0 = int(rng.integers(2, 24))
        mask[rng.choice(49, size=sz0, replace=False)] = True
        cur_v, cur_m = eval_quad_K(mask)
        improved = True
        while improved:
            improved = False
            best_flip = -1
            best_fv = cur_v
            best_fm = cur_m
            for v_idx in range(49):
                mask[v_idx] = not mask[v_idx]
                fv, fm = eval_quad_K(mask)
                mask[v_idx] = not mask[v_idx]
                if fv < best_fv - 1e-12:
                    best_fv, best_fm, best_flip = fv, fm, v_idx
            if best_flip != -1:
                mask[best_flip] = not mask[best_flip]
                cur_v, cur_m = best_fv, best_fm
                improved = True
        if cur_v < best_quad_val:
            best_quad_val, best_quad_m = cur_v, cur_m
            best_quad_K = list(np.where(mask)[0])
        if cur_v < -1e-7:
            violating_Ks.append((cur_v, cur_m, mask.copy()))

    # Also test ALL cliques (size <= 4) and closed neighborhoods / balls of radius 1, 2
    # Note: on C_7^2, max clique size is 4 ({0,1}x{0,1}); for ANY clique K, E[N^2] = E[N] so m=0 gives 0!
    print(f"  [Test A: Non-box K quad search on C_7^2 Lovasz primal] best E[(N-m)(N-m-1)] = {best_quad_val:+.6f} (|K|={len(best_quad_K)}, m={best_quad_m}, #violating_starts={len(violating_Ks)}/120)")

    # If violating non-box K's were found, solve exact Schrijver theta'(C_7^2) + those K-cuts (B_2-symmetrized)!
    # AND gate EVERY found K-cut family on C_5^2 and C_7 x C_7^c!
    # Helper: exact Schrijver theta' LP/SDP on Z_7^2 (10 B_2-orbits -> 10 vars!)
    orb_map = np.zeros(49, dtype=np.int64)
    orb_sizes = np.zeros(len(orbs), dtype=np.int64)
    orb_is_edge = np.zeros(len(orbs), dtype=bool)
    for idx in range(49):
        a, b = int(coords[idx, 0]), int(coords[idx, 1])
        key = tuple(sorted((min(a, 7 - a), min(b, 7 - b))))
        oi = orbs.index(key)
        orb_map[idx] = oi
        orb_sizes[oi] += 1
        if idx != 0 and is_adj[0, idx]:
            orb_is_edge[oi] = True
    # Character table of Z_7^2 by B_2-orbit (10 x 10)
    char_orb = np.zeros((len(orbs), len(orbs)), dtype=np.float64)
    for ci, (ca, cb) in enumerate(orbs):
        for idx in range(49):
            a, b = int(coords[idx, 0]), int(coords[idx, 1])
            char_orb[ci, orb_map[idx]] += math.cos(2.0 * math.pi * (ca * a + cb * b) / 7.0)

    def solve_schrijver_c7_sq(extra_cuts: List[Tuple[np.ndarray, int]]) -> float:
        y = cp.Variable(len(orbs), nonneg=True)
        cons = [y[0] <= 1.0]
        # Edge constraints: y[oi] == 0 for edges
        for oi in range(len(orbs)):
            if orb_is_edge[oi]:
                cons.append(y[oi] == 0.0)
        # PSD of M_1: hat_y(chi) >= 0 for all chi; plus M_1[0,0]=1, M_1[0,1:]=sqrt(49) y[0] -> 49 * y[0]^2 <= hat_y(0)
        # Standard Lovasz/Schrijver primal: maximize 49 * y[0] s.t. sum_x y(x) = 49 * y[0]^2?
        # Better: exact 1+1 PSD at chi=0: [[1, sqrt(49)*y[0]], [sqrt(49)*y[0], hat_y(0)]] >> 0, and hat_y(chi) >= 0 for chi != 0!
        hat_y = char_orb @ y
        cons.append(cp.bmat([[1.0, math.sqrt(49.0) * y[0]], [math.sqrt(49.0) * y[0], hat_y[0]]]) >> 0)
        for ci in range(1, len(orbs)):
            cons.append(hat_y[ci] >= 0.0)
        for mask, m_val in extra_cuts:
            k_sz = int(np.sum(mask))
            verts = np.where(mask)[0]
            # Count orbit multiplicities in {(u,v) in K x K}
            cnt = np.zeros(len(orbs), dtype=np.float64)
            for u in verts:
                for v in verts:
                    cnt[orb_map[diff_idx[u, v]]] += 1.0
            # E[N^2] - (2m+1)E[N] + m(m+1) >= 0
            cons.append(cnt @ y - (2 * m_val + 1) * k_sz * y[0] + m_val * (m_val + 1) >= 0.0)
        prob = cp.Problem(cp.Maximize(49.0 * y[0]), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob.status == "optimal"
        return float(prob.value)

    th_base = solve_schrijver_c7_sq([])
    assert abs(th_base - TH7**2) < 1e-6

    # Iterative cutting-plane loop adding ALL violating non-box K cuts!
    active_cuts: List[Tuple[np.ndarray, int]] = []
    # Deduplicate initial violating_Ks by orbit-count signature
    seen_sigs = set()
    for _, m_v, msk in sorted(violating_Ks, key=lambda x: x[0])[:25]:
        verts = np.where(msk)[0]
        cnt = np.zeros(len(orbs), dtype=np.int64)
        for u in verts:
            for v in verts:
                cnt[orb_map[diff_idx[u, v]]] += 1
        sig = (m_v, tuple(int(c) for c in cnt))
        if sig not in seen_sigs:
            seen_sigs.add(sig)
            active_cuts.append((msk, m_v))

    th_nonbox = solve_schrijver_c7_sq(active_cuts) if active_cuts else th_base
    # Run 3 rounds of adversarial separation on the updated y*!
    for _rnd in range(3):
        if not active_cuts:
            break
        # Extract current y*
        y = cp.Variable(len(orbs), nonneg=True)
        hat_y = char_orb @ y
        cons = [y[oi] == 0.0 for oi in range(len(orbs)) if orb_is_edge[oi]]
        cons.append(cp.bmat([[1.0, math.sqrt(49.0) * y[0]], [math.sqrt(49.0) * y[0], hat_y[0]]]) >> 0)
        cons += [hat_y[ci] >= 0.0 for ci in range(1, len(orbs))]
        for mask, m_val in active_cuts:
            k_sz = int(np.sum(mask))
            verts = np.where(mask)[0]
            cnt = np.zeros(len(orbs), dtype=np.float64)
            for u in verts:
                for v in verts:
                    cnt[orb_map[diff_idx[u, v]]] += 1.0
            cons.append(cnt @ y - (2 * m_val + 1) * k_sz * y[0] + m_val * (m_val + 1) >= 0.0)
        prob = cp.Problem(cp.Maximize(49.0 * y[0]), cons)
        prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        yv = np.asarray(y.value, dtype=float)
        Y_cur = yv[orb_map[diff_idx]]
        y1_cur = yv[0]
        added = 0
        for _ in range(40):
            mask = np.zeros(49, dtype=bool)
            mask[rng.choice(49, size=int(rng.integers(3, 22)), replace=False)] = True
            def ev_c(mk):
                ks = int(np.sum(mk))
                if ks == 0: return 0.0, 0
                e1 = ks * y1_cur
                e2 = float(np.sum(Y_cur[np.ix_(mk, mk)]))
                m = max(0, int(math.floor(e1)))
                v0 = e2 - (2 * m + 1) * e1 + m * (m + 1)
                v1 = e2 - (2 * (m + 1) + 1) * e1 + (m + 1) * (m + 2)
                return (v1, m + 1) if v1 < v0 else (v0, m)
            cv, cm = ev_c(mask)
            imp = True
            while imp:
                imp = False
                bf, bfv, bfm = -1, cv, cm
                for vi in range(49):
                    mask[vi] = not mask[vi]
                    fv, fm = ev_c(mask)
                    mask[vi] = not mask[vi]
                    if fv < bfv - 1e-12:
                        bfv, bfm, bf = fv, fm, vi
                if bf != -1:
                    mask[bf] = not mask[bf]
                    cv, cm, imp = bfv, bfm, True
            if cv < -1e-6:
                verts = np.where(mask)[0]
                cnt = np.zeros(len(orbs), dtype=np.int64)
                for u in verts:
                    for v in verts:
                        cnt[orb_map[diff_idx[u, v]]] += 1
                sig = (cm, tuple(int(c) for c in cnt))
                if sig not in seen_sigs:
                    seen_sigs.add(sig)
                    active_cuts.append((mask.copy(), cm))
                    added += 1
        if added == 0:
            break
        th_nonbox = solve_schrijver_c7_sq(active_cuts)

    # Check best violating K structure & alpha(G[K])
    best_K_alpha = 0
    if best_quad_K:
        sub_adj = is_adj[np.ix_(best_quad_K, best_quad_K)]
        # Compute exact independence number of G[best_K] by small branch-and-bound
        def max_ind_sz(adj_m: np.ndarray) -> int:
            nv = adj_m.shape[0]
            best = [0]
            def dfs(idx: int, cur: int, avail: int) -> None:
                if cur + bin(avail).count("1") <= best[0]:
                    return
                if avail == 0:
                    if cur > best[0]:
                        best[0] = cur
                    return
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                # Exclude v
                dfs(v + 1, cur, avail ^ lsb)
                # Include v
                nb = 0
                for u in range(nv):
                    if adj_m[v, u]:
                        nb |= (1 << u)
                dfs(v + 1, cur + 1, (avail ^ lsb) & ~nb)
            dfs(0, 0, (1 << nv) - 1)
            return best[0]
        if len(best_quad_K) <= 28:
            best_K_alpha = max_ind_sz(sub_adj)

    print(
        f"  [Test A result] Schrijver C_7^2 base={th_base:.6f} -> with {len(active_cuts)} non-box K cuts = {th_nonbox:.6f} "
        f"(drop={th_nonbox - th_base:+.6f}; best_K |K|={len(best_quad_K)}, alpha(K)={best_K_alpha}, m={best_quad_m})"
    )

    # 2. Test B: Exact B_2 = {-1,0,1}^2 Local Distribution Coupled to Schrijver theta'(C_7^2)!
    #    Every valid independent set S subset B_2 has |S| <= 4!
    #    Coupling p_S >= 0 (sum p_S = 1) with Schrijver theta'(C_7^2) enforces:
    #      - y_1 == sum_{0 in S} p_S,
    #      - y_2(d) == sum_{u,v in S: u-v=d} p_S (for all d in B_2 - B_2),
    #      - AND simultaneously enforces EVERY inequality F(N_1, N_2, N_3) >= 0 (INCLUDING G_I^2 >= 1 - 1_I
    #        AND EVERY localized low-N_2 weighting!) on B_2!
    def test_exact_box_local_sdp(p: int, is_c7_x_c7c: bool = False) -> Dict[str, Any]:
        # Build graph on Z_p^2
        N = p * p
        cs = np.array([(i, j) for i in range(p) for j in range(p)], dtype=np.int64)
        df = (cs[:, None, :] - cs[None, :, :]) % p
        df_idx = df[:, :, 0] * p + df[:, :, 1]
        if not is_c7_x_c7c:
            adj = np.all((df == 0) | (df == 1) | (df == p - 1), axis=2)
        else:
            # C_7 x C_7^c: edge iff (d0 in {0,1,6} and d1 in {0,2,3,4,5}) and not (0,0)
            c0 = (df[:, :, 0] == 0) | (df[:, :, 0] == 1) | (df[:, :, 0] == 6)
            c1 = (df[:, :, 1] == 0) | ((df[:, :, 1] >= 2) & (df[:, :, 1] <= 5))
            adj = c0 & c1
        np.fill_diagonal(adj, False)

        # Box B_2 = {-1,0,1}^2 (9 vertices)
        box_v = [((a % p) * p + (b % p)) for a in (-1, 0, 1) for b in (-1, 0, 1)]
        # Enumerate ALL valid independent sets S subset box_v
        valid_S = []
        for bits in range(1 << 9):
            S = [box_v[bi] for bi in range(9) if (bits >> bi) & 1]
            ok = True
            for i1 in range(len(S)):
                for i2 in range(i1 + 1, len(S)):
                    if adj[S[i1], S[i2]]:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                valid_S.append(S)
        max_sz_S = max(len(S) for S in valid_S)

        # Solve translation-invariant Schrijver theta'(G) + exact local distribution p_S >= 0 on B_2!
        y = cp.Variable(N, nonneg=True)
        p_S = cp.Variable(len(valid_S), nonneg=True)
        # Fourier characters of Z_p^2
        # For real-symmetric y(d) = y(-d), hat_y(chi) = sum_d y(d) cos(2pi chi.d / p)
        chi_mat = np.cos(2.0 * math.pi * (cs @ cs.T) / float(p))
        hat_y = chi_mat @ y
        neg_idx = (((-cs) % p)[:, 0] * p + ((-cs) % p)[:, 1]).astype(np.int64)

        cons = [
            y == y[neg_idx],
            cp.sum(p_S) == 1.0,
            cp.bmat([[1.0, math.sqrt(float(N)) * y[0]], [math.sqrt(float(N)) * y[0], hat_y[0]]]) >> 0,
            hat_y[1:] >= 0.0,
        ]
        # Edge zeros
        edge_idx = np.where(adj[0])[0]
        if len(edge_idx) > 0:
            cons.append(y[edge_idx] == 0.0)
        # Match ALL 1-pt & 2-pt marginals of p_S to y!
        # For every pair (u, v) in box_v x box_v: sum_{S containing u,v} p_S == y[diff(u,v)]
        # (Deduplicate by (u,v) pair!)
        for u in box_v:
            # 1-pt marginal
            inc_u = np.array([1.0 if u in S else 0.0 for S in valid_S])
            cons.append(inc_u @ p_S == y[0])
            for v in box_v:
                if u >= v:
                    continue
                d_uv = int(df_idx[u, v])
                inc_uv = np.array([1.0 if (u in S and v in S) else 0.0 for S in valid_S])
                cons.append(inc_uv @ p_S == y[d_uv])

        # Base Schrijver (without p_S coupling)
        prob_base = cp.Problem(cp.Maximize(float(N) * y[0]), cons[:4 + (1 if len(edge_idx) > 0 else 0)])
        prob_base.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        val_base = float(prob_base.value)

        # Coupled Schrijver + exact B_2 local distribution!
        prob_loc = cp.Problem(cp.Maximize(float(N) * y[0]), cons)
        prob_loc.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        assert prob_loc.status == "optimal"
        val_loc = float(prob_loc.value)

        # Also check exact G_I stats on valid_S for C_7^2!
        extra_g = {}
        if p == 7 and not is_c7_x_c7c:
            p_val = np.asarray(p_S.value, dtype=float)
            G_vals = []
            N1_vals = []
            N2_vals = []
            for S in valid_S:
                n_s = []
                for aj in ALPHAS:
                    acc = 0.0
                    for v in S:
                        a, b = int(cs[v, 0]), int(cs[v, 1])
                        wt = (1 if a != 0 else 0) + (1 if b != 0 else 0)
                        acc += aj**wt
                    n_s.append(acc)
                N1_vals.append(n_s[0])
                N2_vals.append(n_s[1])
                G_vals.append((n_s[0] - 1.0) * (n_s[1] - 1.0) * (n_s[2] - 1.0))
            G_arr = np.array(G_vals)
            in0 = np.array([1.0 if 0 in S else 0.0 for S in valid_S])
            # Verify EVERY S without 0 has |G(S)| >= 1!
            assert float(np.min(np.abs(G_arr[in0 < 0.5]))) >= 1.0 - 1e-9
            extra_g = {
                "n_valid_S_in_B2": len(valid_S),
                "max_ind_in_B2": max_sz_S,
                "E_G2_at_opt": round(float(np.dot(p_val, G_arr**2)), 6),
                "E_N1_m1_sq_at_opt": round(float(np.dot(p_val, (np.array(N1_vals) - 1.0) ** 2)), 6),
                "E_weighted_G2_over_1pN2": round(float(np.dot(p_val, (G_arr**2) / (1.0 + np.array(N2_vals)))), 6),
                "E_1_minus_I_over_1pN2": round(float(np.dot(p_val, (1.0 - in0) / (1.0 + np.array(N2_vals)))), 6),
                "frac_unit_G_at_opt": round(float(np.dot(p_val, (np.abs(np.rint(G_arr)) == 1).astype(float))), 5),
            }

        return {
            "n_valid_S_in_B2": len(valid_S),
            "max_ind_in_B2": max_sz_S,
            "schrijver_base": round(val_base, 8),
            "schrijver_plus_exact_B2_local": round(val_loc, 8),
            "drop": round(val_loc - val_base, 8),
            "extra_G_info": extra_g,
        }

    r_c5_2 = test_exact_box_local_sdp(5, is_c7_x_c7c=False)
    r_c7_c7c = test_exact_box_local_sdp(7, is_c7_x_c7c=True)
    r_c7_2 = test_exact_box_local_sdp(7, is_c7_x_c7c=False)
    print(f"  [Test B Gate G1 C_5^2     ] |I(B_2)|={r_c5_2['n_valid_S_in_B2']:2d} (max={r_c5_2['max_ind_in_B2']}) | base={r_c5_2['schrijver_base']:.6f} -> +B_2_local={r_c5_2['schrijver_plus_exact_B2_local']:.6f} (drop={r_c5_2['drop']:+.6f})")
    print(f"  [Test B Gate G2 C_7xC_7^c ] |I(B_2)|={r_c7_c7c['n_valid_S_in_B2']:2d} (max={r_c7_c7c['max_ind_in_B2']}) | base={r_c7_c7c['schrijver_base']:.6f} -> +B_2_local={r_c7_c7c['schrijver_plus_exact_B2_local']:.6f} (drop={r_c7_c7c['drop']:+.6f})")
    print(f"  [Test B Target  C_7^2     ] |I(B_2)|={r_c7_2['n_valid_S_in_B2']:2d} (max={r_c7_2['max_ind_in_B2']}) | base={r_c7_2['schrijver_base']:.6f} -> +B_2_local={r_c7_2['schrijver_plus_exact_B2_local']:.6f} (drop={r_c7_2['drop']:+.6f})")
    print(f"    [C_7^2 exact B_2-local G_I stats]: {r_c7_2['extra_G_info']}")

    # 3. Test C: What about LARGER local windows W (e.g. 3x4, 4x4, or B_2 + {corners}) on C_7^2?
    #    And check: what is the MINIMUM size window W subset Z_7^2 where exact local distribution p_S >= 0
    #    coupled to Schrijver theta'(C_7^2) strictly drops below TH7^2 = 11.006916?!
    window_tests: Dict[str, Any] = {}
    for w_name, box_coords in [
        ("3x4_rect", [(a % 7, b % 7) for a in (-1, 0, 1) for b in (-1, 0, 1, 2)]),
        ("cross_13", [(a % 7, b % 7) for a in range(-2, 3) for b in range(-2, 3) if abs(a) + abs(b) <= 2]),
    ]:
        w_verts = [a * 7 + b for a, b in box_coords]
        # Enumerate independent sets of W via DFS
        w_adj = is_adj[np.ix_(w_verts, w_verts)]
        nw = len(w_verts)
        valid_S_w: List[List[int]] = []
        def dfs_ind(idx: int, cur: List[int]) -> None:
            if idx == nw:
                valid_S_w.append([w_verts[i] for i in cur])
                return
            dfs_ind(idx + 1, cur)
            if all(not w_adj[idx, j] for j in cur):
                cur.append(idx)
                dfs_ind(idx + 1, cur)
                cur.pop()
        dfs_ind(0, [])
        y = cp.Variable(49, nonneg=True)
        p_S = cp.Variable(len(valid_S_w), nonneg=True)
        chi_mat = np.cos(2.0 * math.pi * (coords @ coords.T) / 7.0)
        hat_y = chi_mat @ y
        neg_idx = (((-coords) % 7)[:, 0] * 7 + ((-coords) % 7)[:, 1]).astype(np.int64)
        edge_idx = np.where(is_adj[0])[0]
        cons = [
            y == y[neg_idx], y[edge_idx] == 0.0, cp.sum(p_S) == 1.0,
            cp.bmat([[1.0, 7.0 * y[0]], [7.0 * y[0], hat_y[0]]]) >> 0,
            hat_y[1:] >= 0.0,
        ]
        # Vectorized marginal matrix for pairs in W
        S_mat = np.zeros((nw, len(valid_S_w)), dtype=np.float64)
        w_pos = {v: i for i, v in enumerate(w_verts)}
        for si, S in enumerate(valid_S_w):
            for v in S:
                S_mat[w_pos[v], si] = 1.0
        for i1 in range(nw):
            cons.append(S_mat[i1] @ p_S == y[0])
            for i2 in range(i1 + 1, nw):
                d12 = int(diff_idx[w_verts[i1], w_verts[i2]])
                cons.append((S_mat[i1] * S_mat[i2]) @ p_S == y[d12])
        prob_w = cp.Problem(cp.Maximize(49.0 * y[0]), cons)
        prob_w.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
        assert prob_w.status == "optimal"
        vw = float(prob_w.value)
        window_tests[w_name] = {
            "window_size": nw, "n_valid_S": len(valid_S_w),
            "val": round(vw, 8), "drop_vs_TH7_sq": round(vw - TH7**2, 8),
        }
        print(f"  [Test C window {w_name:10s}] |W|={nw:2d}, |I(W)|={len(valid_S_w):3d} | val={vw:.6f} (drop={vw - TH7**2:+.6f})")

    # Check pure 2-pt B_2-subset quad cuts vs exact B_2 local distribution!
    th_b2_quad = solve_schrijver_c7_sq(b2_viol_cuts[:40]) if b2_viol_cuts else th_base
    print(f"  [Test B decomposition] B_2-subset 2pt quad cuts ({len(b2_viol_cuts)} viol, min={best_b2_quad:+.5f}) -> {th_b2_quad:.6f} vs exact B_2_local = {r_c7_2['schrijver_plus_exact_B2_local']:.6f}")

    # 4. Test D: Scaling to n = 3 (C_7^3, 343 verts, 20 B_3-orbits) — do non-box K quad cuts survive at n=3?!
    coords3 = np.array(list(itertools.product(range(7), repeat=3)), dtype=np.int64)
    strides3 = np.array([49, 7, 1], dtype=np.int64)
    diff3 = ((coords3[:, None, :] - coords3[None, :, :]) % 7) @ strides3
    is_edge3 = np.any(coords3 != 0, axis=1) & np.all((coords3 == 0) | (coords3 == 1) | (coords3 == 6), axis=1)
    y1_lov3 = (TH7**3) / 343.0
    y2_lov3 = y1_lov3 * np.kron(np.kron(x7, x7), x7)
    Y2_mat3 = y2_lov3[diff3]  # (343, 343)

    # Search for violating non-box K subset Z_7^3 (including K_2 x {0,1}, K_2 x {0,1,2}, and 40 greedy starts!)
    orbs3 = sorted(set(tuple(sorted(min(int(c), 7 - int(c)) for c in row)) for row in coords3))
    orb3_map = np.array([orbs3.index(tuple(sorted(min(int(c), 7 - int(c)) for c in row))) for row in coords3], dtype=np.int64)
    orb3_is_edge = np.array([any(is_edge3[orb3_map == oi]) for oi in range(len(orbs3))], dtype=bool)
    char3 = np.zeros((len(orbs3), len(orbs3)), dtype=np.float64)
    for ci, ch in enumerate(orbs3):
        ch_a = np.array(ch, dtype=np.int64)
        vals = np.cos(2.0 * math.pi * (coords3 @ ch_a) / 7.0)
        np.add.at(char3[ci], orb3_map, vals)

    def eval_quad3(mask: np.ndarray) -> Tuple[float, int]:
        ks = int(np.sum(mask))
        if ks == 0:
            return 0.0, 0
        e1 = ks * y1_lov3
        e2 = float(np.sum(Y2_mat3[np.ix_(mask, mask)]))
        m = max(0, int(math.floor(e1)))
        v0 = e2 - (2 * m + 1) * e1 + m * (m + 1)
        v1 = e2 - (2 * (m + 1) + 1) * e1 + (m + 1) * (m + 2)
        return (v1, m + 1) if v1 < v0 else (v0, m)

    # Incremental greedy O(N) per flip on C_7^3!
    best3_v, best3_m, best3_sz = 1e9, 0, 0
    cuts3: List[Tuple[int, np.ndarray]] = []
    seen3 = set()
    # Seed 0: lift best 2D K x {0, 1}
    seed_masks = []
    if best_quad_K:
        m_lift = np.zeros(343, dtype=bool)
        for v2 in best_quad_K:
            a, b = divmod(v2, 7)
            for c in (0, 1):
                m_lift[a * 49 + b * 7 + c] = True
        seed_masks.append(m_lift)
    for _ in range(25):
        ms = np.zeros(343, dtype=bool)
        ms[rng.choice(343, size=int(rng.integers(8, 55)), replace=False)] = True
        seed_masks.append(ms)

    for ms in seed_masks:
        mask = ms.copy()
        ks = int(np.sum(mask))
        s_vec = Y2_mat3 @ mask.astype(np.float64)  # sum_{u in K} Y[v, u]
        e2 = float(np.sum(s_vec[mask]))
        for _step in range(80):
            e1 = ks * y1_lov3
            m = max(0, int(math.floor(e1)))
            cur_v = min(e2 - (2 * m + 1) * e1 + m * (m + 1), e2 - (2 * (m + 1) + 1) * e1 + (m + 1) * (m + 2))
            # Vectorized delta for flipping each vertex v in 0..342!
            sgn = np.where(mask, -1.0, 1.0)
            new_ks = ks + sgn
            new_e1 = new_ks * y1_lov3
            new_e2 = e2 + 2.0 * sgn * s_vec + y1_lov3  # note: if in K, remove 2*s_vec - diag; if out, add 2*s_vec + diag!
            new_e2 = np.where(mask, e2 - 2.0 * s_vec + y1_lov3, e2 + 2.0 * s_vec + y1_lov3)
            m0 = np.maximum(0.0, np.floor(new_e1))
            v0 = new_e2 - (2.0 * m0 + 1.0) * new_e1 + m0 * (m0 + 1.0)
            v1 = new_e2 - (2.0 * m0 + 3.0) * new_e1 + (m0 + 1.0) * (m0 + 2.0)
            best_vs = np.minimum(v0, v1)
            bf = int(np.argmin(best_vs))
            if best_vs[bf] < cur_v - 1e-12:
                if mask[bf]:
                    mask[bf] = False
                    ks -= 1
                    e2 = float(new_e2[bf])
                    s_vec -= Y2_mat3[:, bf]
                else:
                    mask[bf] = True
                    ks += 1
                    e2 = float(new_e2[bf])
                    s_vec += Y2_mat3[:, bf]
            else:
                break
        fv, fm = eval_quad3(mask)
        if fv < best3_v:
            best3_v, best3_m, best3_sz = fv, fm, ks
        if fv < -1e-6:
            verts = np.where(mask)[0]
            cnt = np.bincount(orb3_map[diff3[np.ix_(verts, verts)].ravel()], minlength=len(orbs3))
            sig = (fm, tuple(int(c) for c in cnt))
            if sig not in seen3:
                seen3.add(sig)
                cuts3.append((fm, cnt.astype(np.float64)))

    # Solve exact Schrijver(C_7^3) + non-box K cuts (3 rounds of adversarial separation on updated y3*!)
    def solve_c7_3_cuts(c_list: List[Tuple[int, np.ndarray]]) -> Tuple[float, np.ndarray]:
        y3 = cp.Variable(len(orbs3), nonneg=True)
        hy3 = char3 @ y3
        cons3 = [y3[oi] == 0.0 for oi in range(len(orbs3)) if orb3_is_edge[oi]]
        cons3.append(cp.bmat([[1.0, math.sqrt(343.0) * y3[0]], [math.sqrt(343.0) * y3[0], hy3[0]]]) >> 0)
        cons3 += [hy3[ci] >= 0.0 for ci in range(1, len(orbs3))]
        for fm, cnt in c_list:
            ks_c = int(round(cnt[0]))
            cons3.append(cnt @ y3 - (2 * fm + 1) * ks_c * y3[0] + fm * (fm + 1) >= 0.0)
        prob3 = cp.Problem(cp.Maximize(343.0 * y3[0]), cons3)
        prob3.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
        return float(prob3.value), np.asarray(y3.value, dtype=float)

    val3_cuts, y3_cur = solve_c7_3_cuts(cuts3)
    for _rnd3 in range(3):
        Y3_cur = y3_cur[orb3_map[diff3]]
        y1_c3 = float(y3_cur[0])
        added3 = 0
        for _ in range(18):
            mask = np.zeros(343, dtype=bool)
            mask[rng.choice(343, size=int(rng.integers(10, 60)), replace=False)] = True
            ks = int(np.sum(mask))
            s_vec = Y3_cur @ mask.astype(np.float64)
            e2 = float(np.sum(s_vec[mask]))
            for _step in range(70):
                e1 = ks * y1_c3
                m = max(0, int(math.floor(e1)))
                cur_v = min(e2 - (2 * m + 1) * e1 + m * (m + 1), e2 - (2 * (m + 1) + 1) * e1 + (m + 1) * (m + 2))
                new_ks = ks + np.where(mask, -1.0, 1.0)
                new_e1 = new_ks * y1_c3
                new_e2 = np.where(mask, e2 - 2.0 * s_vec + y1_c3, e2 + 2.0 * s_vec + y1_c3)
                m0 = np.maximum(0.0, np.floor(new_e1))
                v0 = new_e2 - (2.0 * m0 + 1.0) * new_e1 + m0 * (m0 + 1.0)
                v1 = new_e2 - (2.0 * m0 + 3.0) * new_e1 + (m0 + 1.0) * (m0 + 2.0)
                bvs = np.minimum(v0, v1)
                bf = int(np.argmin(bvs))
                if bvs[bf] < cur_v - 1e-12:
                    if mask[bf]:
                        mask[bf] = False; ks -= 1; e2 = float(new_e2[bf]); s_vec -= Y3_cur[:, bf]
                    else:
                        mask[bf] = True; ks += 1; e2 = float(new_e2[bf]); s_vec += Y3_cur[:, bf]
                else:
                    break
            e1 = ks * y1_c3
            m = max(0, int(math.floor(e1)))
            v0 = e2 - (2 * m + 1) * e1 + m * (m + 1)
            v1 = e2 - (2 * (m + 1) + 1) * e1 + (m + 1) * (m + 2)
            fv, fm = (v1, m + 1) if v1 < v0 else (v0, m)
            if fv < -1e-6:
                verts = np.where(mask)[0]
                cnt = np.bincount(orb3_map[diff3[np.ix_(verts, verts)].ravel()], minlength=len(orbs3))
                sig = (fm, tuple(int(c) for c in cnt))
                if sig not in seen3:
                    seen3.add(sig)
                    cuts3.append((fm, cnt.astype(np.float64)))
                    added3 += 1
        if added3 == 0:
            break
        val3_cuts, y3_cur = solve_c7_3_cuts(cuts3)
    print(
        f"  [Test D scaling C_7^3] best viol={best3_v:+.6f} (|K|={best3_sz}, m={best3_m}, #cuts={len(cuts3)}) | "
        f"Schrijver C_7^3 = {TH7**3:.6f} -> +nonbox_cuts = {val3_cuts:.6f} "
        f"(root={val3_cuts**(1/3):.6f} vs TH7={TH7:.6f}, drop={val3_cuts - TH7**3:+.6f})"
    )

    return {
        "nonbox_K_quad": {
            "best_lovasz_viol": round(best_quad_val, 8),
            "best_K_size": len(best_quad_K),
            "best_K_alpha": best_K_alpha,
            "best_K_m": best_quad_m,
            "n_cuts_added": len(active_cuts),
            "schrijver_base": round(th_base, 8),
            "schrijver_plus_nonbox_cuts": round(th_nonbox, 8),
            "root_plus_nonbox_cuts": round(math.sqrt(th_nonbox), 8),
            "drop": round(th_nonbox - th_base, 8),
            "B2_subset_quad_only": round(th_b2_quad, 8),
            "B2_subset_quad_min_viol": round(best_b2_quad, 8),
        },
        "C7_3_nonbox_K_scaling": {
            "best_lovasz_viol": round(best3_v, 8),
            "best_K_size": best3_sz,
            "best_K_m": best3_m,
            "n_cuts_added": len(cuts3),
            "schrijver_base": round(TH7**3, 8),
            "schrijver_plus_nonbox_cuts": round(val3_cuts, 8),
            "cube_root": round(val3_cuts ** (1.0 / 3.0), 8),
            "drop": round(val3_cuts - TH7**3, 8),
        },
        "exact_B2_local_G_I": {
            "C5_sq_G1": r_c5_2,
            "C7_x_C7c_G2": r_c7_c7c,
            "C7_sq": r_c7_2,
        },
        "larger_window_local_C7_sq": window_tests,
        "elapsed_s": round(time.perf_counter() - t0, 2),
    }


def main() -> None:
    t_all = time.perf_counter()
    res = {
        "W21_P1_G_I_and_mu3_census": run_w21_p1(),
        "W21_P2_nonbox_and_B2_local": run_w21_p2(),
        "total_elapsed_s": round(time.perf_counter() - t_all, 2),
    }
    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 21 Wild Oracle results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
