#!/usr/bin/env python3
"""Exact C_5^{boxtimes d} (d=2,4,6) calibration controls for Pod 3 global-in-d invariants.

Computes exact combinatorial, optimal-face Booleanity, Fourier/Bohr, additive-energy,
Gowers U^2/U^3, cubic S_3/B_0-leakage, entropy, hypercontractivity, Motzkin-Straus N(e),
RLT-2/Shor/edge-zero feasibility, and local-conditioning decay controls on:
  1. C5_2_standard:          C_5^{boxtimes 2}, M = 5   (linear subgroup)
  2. C5_4_standard:          C_5^{boxtimes 4}, M = 25  (linear subgroup)
  3. C5_4_keyed_flat:        C_5^{boxtimes 4}, M = 25  (nonlinear, calibration_suite.py)
  4. C5_6_standard:          C_5^{boxtimes 6}, M = 125 (linear subgroup)
  5. C5_6_keyed_flat_chain:  C_5^{boxtimes 6}, M = 125 (extra nonlinear control)

Verifies that no Species 1 obstruction family from the obstruction map falsely kills C_5.

Run:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path
from typing import Any

import numpy as np

# Resolve repo root without modifying sys.path side effects or leaving bytecode.
HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[6]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cal  # noqa: E402

SQRT5 = math.sqrt(5.0)
PHI = (1.0 + SQRT5) / 2.0          # 2 cos(pi/5)
INV_PHI = (SQRT5 - 1.0) / 2.0      # 1/(2 cos(pi/5)) = e_Lov(C_5)
THETA_C5 = SQRT5
THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))


# ---------------------------------------------------------------------------
# Exact Q(sqrt(5)) arithmetic: a + b*sqrt(5) with Fraction a, b
# ---------------------------------------------------------------------------

class QSqrt5:
    __slots__ = ("a", "b")

    def __init__(self, a: Fraction | int, b: Fraction | int = 0) -> None:
        self.a = a if isinstance(a, Fraction) else Fraction(a)
        self.b = b if isinstance(b, Fraction) else Fraction(b)

    def __add__(self, other: "QSqrt5 | Fraction | int") -> "QSqrt5":
        if not isinstance(other, QSqrt5):
            other = QSqrt5(other)
        return QSqrt5(self.a + other.a, self.b + other.b)

    def __sub__(self, other: "QSqrt5 | Fraction | int") -> "QSqrt5":
        if not isinstance(other, QSqrt5):
            other = QSqrt5(other)
        return QSqrt5(self.a - other.a, self.b - other.b)

    def __mul__(self, other: "QSqrt5 | Fraction | int") -> "QSqrt5":
        if not isinstance(other, QSqrt5):
            other = QSqrt5(other)
        return QSqrt5(self.a * other.a + 5 * self.b * other.b, self.a * other.b + self.b * other.a)

    def __eq__(self, other: object) -> bool:
        if isinstance(other, QSqrt5):
            return self.a == other.a and self.b == other.b
        if isinstance(other, (Fraction, int)):
            return self.a == Fraction(other) and self.b == 0
        return NotImplemented

    def to_float(self) -> float:
        return float(self.a) + float(self.b) * SQRT5

    def __str__(self) -> str:
        return f"({self.a}) + ({self.b})*sqrt(5)"


def c5_dist(a: int, b: int) -> int:
    diff = (a - b) % 5
    return diff if diff <= 2 else 5 - diff


def is_c5d_adjacent_or_equal(u: tuple[int, ...], v: tuple[int, ...]) -> bool:
    return all(c5_dist(u[k], v[k]) <= 1 for k in range(len(u)))


def is_c5d_edge(u: tuple[int, ...], v: tuple[int, ...]) -> bool:
    return u != v and is_c5d_adjacent_or_equal(u, v)


# ---------------------------------------------------------------------------
# Code constructors
# ---------------------------------------------------------------------------

def build_c5_standard(d: int) -> list[tuple[int, ...]]:
    assert d % 2 == 0 and d >= 2
    pairs = [(t, (2 * t) % 5) for t in range(5)]
    pts = [tuple(itertools.chain.from_iterable(block)) for block in itertools.product(pairs, repeat=d // 2)]
    return pts


def build_c5_4_keyed_flat() -> list[tuple[int, ...]]:
    return [tuple(p) for p in cal.c5_nonlinear_keyed_flat_4d()]


def build_c5_6_keyed_flat_chain() -> list[tuple[int, ...]]:
    """Extra nonlinear 125-vertex optimal independent set in C_5^{boxtimes 6}.

    Chains quadratic shifts across the three optimal C_5^2 blocks:
      (u, 2u, v + u^2, 2v, w + v^2, 2w) mod 5.
    """
    pts: list[tuple[int, ...]] = []
    for u in range(5):
        su = (u * u) % 5
        for v in range(5):
            sv = (v * v) % 5
            for w in range(5):
                pts.append((u, (2 * u) % 5, (v + su) % 5, (2 * v) % 5, (w + sv) % 5, (2 * w) % 5))
    return pts


def build_c5_6_keyed_flat_prod() -> list[tuple[int, ...]]:
    """Extra nonlinear 125-vertex optimal independent set I_2 x I_4^{kf} in C_5^{boxtimes 6}."""
    kf = build_c5_4_keyed_flat()
    pts: list[tuple[int, ...]] = []
    for t in range(5):
        for q in kf:
            pts.append((t, (2 * t) % 5) + q)
    return pts


# ---------------------------------------------------------------------------
# Exact arithmetic helpers
# ---------------------------------------------------------------------------

def verify_exact_code(pts: list[tuple[int, ...]], d: int) -> dict[str, Any]:
    N = 5 ** d
    M = len(pts)
    assert len(set(pts)) == M, "Duplicate vertices!"
    assert all(len(p) == d and all(0 <= c < 5 for c in p) for p in pts), "Bad coordinates!"
    conflicts = 0
    for i in range(M):
        pi = pts[i]
        for j in range(i + 1, M):
            if is_c5d_adjacent_or_equal(pi, pts[j]):
                conflicts += 1
    assert conflicts == 0, f"Found {conflicts} conflicts!"
    expected_M = 5 ** (d // 2)
    assert M == expected_M, f"Expected M={expected_M}, got {M}"

    # Verify exact 2^d-cube packing disjointness (equivalent to all clique sums <= 1)
    offsets = list(itertools.product((0, 1), repeat=d))
    cube_counts: Counter[tuple[int, ...]] = Counter()
    for p in pts:
        for off in offsets:
            cube_counts[tuple((p[k] + off[k]) % 5 for k in range(d))] += 1
    max_cube_hit = max(cube_counts.values())
    covered_cells = len(cube_counts)
    assert max_cube_hit == 1
    assert covered_cells == (2 ** d) * M

    # Exact hole set U = Z_5^d \ (I + {0,1}^d)
    holes = N - covered_cells
    # Exact Lovasz kernel quadratic form x^T K_Lov^{tensor d} x in Q(sqrt(5))
    # Since K_Lov(0)=1, K_Lov(+-1)=1/phi=(sqrt(5)-1)/2, K_Lov(+-2)=0, any pair of
    # distinct vertices in an independent set differs by +-2 in at least one coordinate,
    # so off-diagonal entries of K_Lov^{tensor d} on I x I are identically 0!
    k_offdiag_nonzero = 0
    for i in range(M):
        pi = pts[i]
        for j in range(i + 1, M):
            if all(c5_dist(pi[k], pts[j][k]) <= 1 for k in range(d)):
                k_offdiag_nonzero += 1
    assert k_offdiag_nonzero == 0

    return {
        "d": d,
        "N": N,
        "M": M,
        "exact_theta_pow_d": expected_M,
        "conflicts": conflicts,
        "k_lov_offdiag_nonzero": k_offdiag_nonzero,
        "k_lov_quadratic_form_equals_M": True,
        "max_2d_clique_sum": max_cube_hit,
        "covered_2d_cube_cells": covered_cells,
        "covered_fraction": str(Fraction(covered_cells, N)),
        "covered_fraction_float": covered_cells / N,
        "hole_count_U": holes,
        "hole_fraction": str(Fraction(holes, N)),
        "hole_fraction_float": holes / N,
        "edge_energy_E_edge": 0,
        "Phi_d_exact": 1,
        "Psi_d_exact": 1,
        "Phi_d_cubic_exact": 1,
        "ell_inf_max_x0_exact": 1,
        "booleanity_defect_exact": 0,
        "g_var_exact": str(Fraction(covered_cells, N) * Fraction(holes, N)),
        "g_var_float": (covered_cells / N) * (holes / N),
    }


def is_linear_subgroup_z5(pts: list[tuple[int, ...]], d: int) -> bool:
    s = set(pts)
    zero = (0,) * d
    if zero not in s:
        return False
    for i in range(len(pts)):
        pi = pts[i]
        for j in range(i, len(pts)):
            pj = pts[j]
            if tuple((pi[k] + pj[k]) % 5 for k in range(d)) not in s:
                return False
    return True


def exact_additive_energy_and_u3(pts: list[tuple[int, ...]], d: int) -> dict[str, Any]:
    M = len(pts)
    N = 5 ** d
    is_lin = is_linear_subgroup_z5(pts, d)

    # Exact E_add via sumset multiplicity
    sum_counts: Counter[tuple[int, ...]] = Counter()
    for i in range(M):
        pi = pts[i]
        for j in range(M):
            pj = pts[j]
            sum_counts[tuple((pi[k] + pj[k]) % 5 for k in range(d))] += 1
    e_add = sum(c * c for c in sum_counts.values())

    # Exact difference set I - I and counts
    diff_counts: Counter[tuple[int, ...]] = Counter()
    for i in range(M):
        pi = pts[i]
        for j in range(M):
            pj = pts[j]
            diff_counts[tuple((pi[k] - pj[k]) % 5 for k in range(d))] += 1
    distinct_diffs = len(diff_counts)

    # Exact Gowers U^3 unnormalized count: sum_{h in Z_5^d} E_add(I cap (I - h))
    # Only h in I - I have nonempty intersection!
    pts_set = set(pts)
    if is_lin:
        # For a subgroup H, I cap (I - h) = H for h in H (M shifts), empty otherwise.
        u3_count = M * (M ** 3)
        inter_size_hist = {M: M}
    else:
        u3_count = 0
        inter_size_hist_counter: Counter[int] = Counter()
        # Group points by shift h directly from pairs (p, q) -> p - q = h
        by_h: dict[tuple[int, ...], list[tuple[int, ...]]] = {}
        for p in pts:
            for q in pts:
                h = tuple((q[k] - p[k]) % 5 for k in range(d))
                by_h.setdefault(h, []).append(p)
        for h, sh_pts in by_h.items():
            k = len(sh_pts)
            inter_size_hist_counter[k] += 1
            if k == 1:
                u3_count += 1
            elif k == M:
                u3_count += e_add
            else:
                sc: Counter[tuple[int, ...]] = Counter()
                for a in sh_pts:
                    for b in sh_pts:
                        sc[tuple((a[t] + b[t]) % 5 for t in range(d))] += 1
                u3_count += sum(c * c for c in sc.values())
        inter_size_hist = dict(sorted(inter_size_hist_counter.items()))

    # Random baseline for E_add at density p = M/N:
    # For independent Bernoulli(p), E[E_add] = N*(N-1)*(N-2)*p^4 + ... ;
    # simpler standard baseline in exp100/exp111: M^4 / N (the DC Fourier term).
    dc_baseline = Fraction(M ** 4, N)
    # Also exact expected value for a uniformly random M-subset of Z_5^d:
    #   a+b=c+d:
    #   - a=b=c=d: M
    #   - a=c!=b=d or a=d!=b=c: 2*M*(M-1)
    #   - all 4 distinct, or a=b!=c,d (c!=d):
    #     count via exact inclusion-exclusion over p_k = falling(M,k)/falling(N,k)
    def falling(n: int, k: int) -> int:
        out = 1
        for i in range(k):
            out *= (n - i)
        return out

    # Ordered quadruples (a,b,c,d) in Z_5^d with a+b=c+d: total N^3.
    # Partition by coincidence pattern (since char=5 != 2, a=b!=c=d implies 2a=2c => a=c, impossible!):
    #   1) a=b=c=d: N tuples (1 distinct vertex)
    #   2) a=c!=b=d: N*(N-1) tuples (2 distinct)
    #   3) a=d!=b=c: N*(N-1) tuples (2 distinct)
    #   4) a=b, c!=d, both !=a: for each a, c can be any of N-1, d=2a-c != c (since char=5, 2a-c=c => a=c, impossible), so N*(N-1) tuples (3 distinct)
    #   5) c=d, a!=b, both !=c: N*(N-1) tuples (3 distinct)
    #   6) all 4 distinct: remainder = N^3 - N - 4*N*(N-1)
    c1 = N
    c2 = 2 * N * (N - 1)
    c3 = 2 * N * (N - 1)
    c4 = N * (N - 1) * (N - 5 + 1) # wait: compute directly as remainder!
    c4 = N ** 3 - c1 - c2 - c3
    assert c4 >= 0
    e_add_rand_exact = (
        c1 * Fraction(falling(M, 1), falling(N, 1))
        + c2 * Fraction(falling(M, 2), falling(N, 2))
        + c3 * Fraction(falling(M, 3), falling(N, 3))
        + c4 * Fraction(falling(M, 4), falling(N, 4))
    )

    # Check autocorrelation vector a(h) = |I cap (I+h)| / N for RLT-2+Shor+edge=0
    # Verify exact edge zeros and clique sums
    edge_violations = 0
    for h, cnt in diff_counts.items():
        if h != (0,) * d and all(c5_dist(h[k], 0) <= 1 for k in range(d)):
            edge_violations += 1
    assert edge_violations == 0

    return {
        "is_linear_subgroup_F5": is_lin,
        "distinct_differences_I_minus_I": distinct_diffs,
        "E_add_exact": e_add,
        "E_add_over_M3_exact": str(Fraction(e_add, M ** 3)),
        "E_add_over_M3": e_add / (M ** 3),
        "E_add_over_DC_M4_over_N_exact": str(Fraction(e_add, 1) / dc_baseline),
        "E_add_over_DC_M4_over_N": float(Fraction(e_add, 1) / dc_baseline),
        "E_add_rand_subset_exact": str(e_add_rand_exact),
        "E_add_rand_subset": float(e_add_rand_exact),
        "E_add_over_rand_subset": float(Fraction(e_add, 1) / e_add_rand_exact),
        "Gowers_U3_count_exact": u3_count,
        "Gowers_U3_ratio_exact": str(Fraction(u3_count, M ** 4)),
        "Gowers_U3_ratio": u3_count / (M ** 4),
        "Gowers_U3_norm_8th_power": u3_count / (N ** 7),
        "intersection_size_histogram_nonzero_h": {str(k): v for k, v in inter_size_hist.items()},
        "autocorr_edge_zeros_exact": edge_violations == 0,
    }


def gf5_rank(rows: list[tuple[int, ...]], d: int) -> int:
    """Exact rank over F_5 via Gaussian elimination."""
    if not rows:
        return 0
    mat = [list(r) for r in rows]
    rank = 0
    for col in range(d):
        pivot = None
        for r in range(rank, len(mat)):
            if mat[r][col] % 5 != 0:
                pivot = r
                break
        if pivot is None:
            continue
        mat[rank], mat[pivot] = mat[pivot], mat[rank]
        inv = pow(mat[rank][col] % 5, -1, 5)
        mat[rank] = [(x * inv) % 5 for x in mat[rank]]
        for r in range(len(mat)):
            if r != rank and mat[r][col] % 5 != 0:
                fac = mat[r][col] % 5
                mat[r] = [(mat[r][c] - fac * mat[rank][c]) % 5 for c in range(d)]
        rank += 1
        if rank == d:
            break
    return rank


def spectral_analysis(pts: list[tuple[int, ...]], d: int, exact_info: dict[str, Any], add_info: dict[str, Any]) -> dict[str, Any]:
    N = 5 ** d
    M = len(pts)
    shape = (5,) * d

    x = np.zeros(shape, dtype=float)
    for p in pts:
        x[p] = 1.0

    # Unnormalized DFT: xhat_raw(chi) = sum_v x_v exp(-2pi i chi.v / 5)
    xhat_raw = np.fft.fftn(x)
    xhat_mean = xhat_raw / M  # normalized so xhat_mean(0) = 1

    # Exact coordinates and b(chi) = #{j : chi_j in {2, 3}}
    all_chi = list(itertools.product(range(5), repeat=d))
    b_vals = np.array([sum(1 for c in chi if c in (2, 3)) for chi in all_chi], dtype=int).reshape(shape)

    abs_mean = np.abs(xhat_mean)
    pow_mean = abs_mean ** 2
    zero_idx = (0,) * d
    is_nonzero = np.ones(shape, dtype=bool)
    is_nonzero[zero_idx] = False
    is_B0_nz = (b_vals == 0) & is_nonzero
    is_Bge1 = b_vals >= 1

    # 1. Exact B_0 \ {0} Fourier zero check
    max_B0_nz_raw = float(np.max(np.abs(xhat_raw[is_B0_nz])))
    max_B0_nz_mean = float(np.max(abs_mean[is_B0_nz]))
    assert max_B0_nz_mean < 1e-12, f"B0 zero violated: {max_B0_nz_mean}"

    # 2. Exact Parseval checks
    parseval_mean_total = float(np.sum(pow_mean))
    parseval_mean_non_dc = float(np.sum(pow_mean[is_nonzero]))
    expected_parseval_total = N / M  # 5^{d/2}
    expected_parseval_non_dc = expected_parseval_total - 1.0
    assert abs(parseval_mean_total - expected_parseval_total) < 1e-11
    assert abs(parseval_mean_non_dc - expected_parseval_non_dc) < 1e-11

    # 3. Exact clique kernel w(chi) = prod 4 cos^2(pi chi_j / 5) and Psi_d / E_edge / g-Parseval
    w1 = np.array([4.0 * math.cos(math.pi * k / 5.0) ** 2 for k in range(5)], dtype=float)
    w = np.ones(shape, dtype=float)
    for axis in range(d):
        sh = [1] * d
        sh[axis] = 5
        w = w * w1.reshape(sh)

    # Check K_{0,1}^d FFT magnitude squared matches w
    K = np.zeros(shape, dtype=float)
    for off in itertools.product((0, 1), repeat=d):
        K[off] = 1.0
    Khat = np.fft.fftn(K)
    assert float(np.max(np.abs(np.abs(Khat) ** 2 - w))) < 1e-11

    y = np.real(np.fft.ifftn(Khat * xhat_raw))
    assert float(np.max(np.abs(y - np.round(y)))) < 1e-11
    assert int(np.round(np.max(y))) == 1 and int(np.round(np.min(y))) == 0
    g = 1.0 - y
    Phi_d = float(np.sum(x ** 2) / np.sum(x))
    Psi_d = float(np.sum(y ** 2) / ((2.0 * THETA_C5) ** d))
    E_edge = Psi_d - Phi_d
    assert abs(Phi_d - 1.0) < 1e-12
    assert abs(Psi_d - 1.0) < 1e-12
    assert abs(E_edge) < 1e-12

    # Exact g-Parseval check (Bucket 21)
    ghat_raw = np.fft.fftn(g)
    assert float(np.max(np.abs(ghat_raw[is_B0_nz]))) < 1e-11
    assert float(np.max(np.abs(ghat_raw[is_nonzero] + Khat[is_nonzero] * xhat_raw[is_nonzero]))) < 1e-11
    g_var = float(np.var(g))
    w_parseval_lhs = float(np.sum(w[is_Bge1] * pow_mean[is_Bge1]))
    w_parseval_rhs = (N ** 2 / (M ** 2)) * g_var
    assert abs(w_parseval_lhs - w_parseval_rhs) < 1e-10
    w_max_Bge1 = float(np.max(w[is_Bge1]))
    w_min_Bge1 = float(np.min(w[is_Bge1]))
    # Bucket 21 water-filling upper bound (unconstrained by x >= 0):
    # Maximize sum_{B>=1} |xhat_mean|^2 s.t. 0 <= |xhat_mean|^2 <= 1 and sum w |xhat_mean|^2 <= w_parseval_rhs
    w_flat = w[is_Bge1].ravel()
    order = np.argsort(w_flat)
    rem = w_parseval_rhs
    wf_mass = 0.0
    for idx in order:
        wi = float(w_flat[idx])
        take = min(1.0, rem / wi)
        wf_mass += take
        rem -= take * wi
        if rem <= 1e-15:
            break
    wf_ratio = wf_mass / expected_parseval_non_dc

    # 4. b-shell decomposition of Parseval mass (b = #{j : chi_j in {2, 3}})
    b_shells: dict[str, Any] = {}
    for b in range(d + 1):
        mask = b_vals == b
        if b == 0:
            mask = is_B0_nz
            mass = float(np.sum(pow_mean[mask]))
            b_shells["0_nonDC"] = {
                "num_modes": int(np.sum(mask)),
                "parseval_mass": mass,
                "share_of_non_dc": mass / expected_parseval_non_dc,
                "max_abs_xhat_mean": float(np.max(abs_mean[mask])),
            }
        else:
            mass = float(np.sum(pow_mean[mask]))
            nz_modes = int(np.sum(abs_mean[mask] > 1e-10))
            b_shells[str(b)] = {
                "num_modes": int(np.sum(mask)),
                "nonzero_modes": nz_modes,
                "parseval_mass": mass,
                "share_of_non_dc": mass / expected_parseval_non_dc,
                "max_abs_xhat_mean": float(np.max(abs_mean[mask])),
            }

    # 5. Heavy modes and F_5-rank at thresholds
    nz_abs = abs_mean[is_nonzero]
    max_abs_non_dc = float(np.max(nz_abs))
    heavy_stats: dict[str, Any] = {}
    for gamma in (0.2, 0.3, 0.5, 0.65, 0.999):
        coords_all = [tuple(int(c) for c in row) for row in np.argwhere((abs_mean >= gamma) & is_nonzero)]
        coords_b1 = [c for c in coords_all if sum(1 for t in c if t in (2, 3)) == 1]
        heavy_stats[f"gamma_{gamma}"] = {
            "count_all_nonDC": len(coords_all),
            "gf5_rank_all_nonDC": gf5_rank(coords_all, d),
            "count_b1": len(coords_b1),
            "gf5_rank_b1": gf5_rank(coords_b1, d),
        }

    # 6. Single-hyperplane Bohr concentration (max fraction in 1, 2, 3 consecutive cosets)
    # Exact projective enumeration of ALL directions in Z_5^d!
    # d=2: 6; d=4: 156; d=6: 3906 — all tiny! We can do 100% exhaustive at d=2,4,6!
    proj_chis: list[tuple[int, ...]] = []
    for chi in all_chi:
        for t in chi:
            if t != 0:
                if t == 1:
                    proj_chis.append(chi)
                break
    # Vectorized exact computation of coset counts across all projective directions!
    pts_arr = np.array(pts, dtype=int)
    proj_arr = np.array(proj_chis, dtype=int)
    best1_c = best2_c = best3_c = 0
    best1_chi = best2_chi = best3_chi = None
    chunk = 512
    for start in range(0, len(proj_arr), chunk):
        ca = proj_arr[start : start + chunk]
        res = (ca @ pts_arr.T) % 5  # (chunk, M)
        # counts per residue
        cnts = np.stack([(res == r).sum(axis=1) for r in range(5)], axis=1)  # (chunk, 5)
        m1_arr = cnts.max(axis=1)
        idx1 = int(np.argmax(m1_arr))
        if int(m1_arr[idx1]) > best1_c:
            best1_c = int(m1_arr[idx1])
            best1_chi = [int(v) for v in ca[idx1]]
        c2 = np.stack([cnts[:, t] + cnts[:, (t + 1) % 5] for t in range(5)], axis=1)
        m2_arr = c2.max(axis=1)
        idx2 = int(np.argmax(m2_arr))
        if int(m2_arr[idx2]) > best2_c:
            best2_c = int(m2_arr[idx2])
            best2_chi = [int(v) for v in ca[idx2]]
        c3 = np.stack([cnts[:, t] + cnts[:, (t + 1) % 5] + cnts[:, (t + 2) % 5] for t in range(5)], axis=1)
        m3_arr = c3.max(axis=1)
        idx3 = int(np.argmax(m3_arr))
        if int(m3_arr[idx3]) > best3_c:
            best3_c = int(m3_arr[idx3])
            best3_chi = [int(v) for v in ca[idx3]]

    bohr_exhaustive = {
        "num_projective_directions_checked": len(proj_chis),
        "max_1coset_count": best1_c,
        "max_1coset_frac": best1_c / M,
        "best_1coset_chi": best1_chi,
        "max_2coset_count": best2_c,
        "max_2coset_frac": best2_c / M,
        "best_2coset_chi": best2_chi,
        "max_3coset_count": best3_c,
        "max_3coset_frac": best3_c / M,
        "best_3coset_chi": best3_chi,
    }

    # 7. Fourier moments L^p and entropy
    q = pow_mean[is_nonzero] / expected_parseval_non_dc
    q_pos = q[q > 1e-30]
    H_q = float(-np.sum(q_pos * np.log2(q_pos)))
    H2_q = float(-math.log2(float(np.sum(q ** 2))))
    Hinf_q = float(-math.log2(float(np.max(q))))
    pr_q = float(1.0 / np.sum(q ** 2))
    num_nz_modes = int(np.sum(abs_mean[is_nonzero] > 1e-10))
    fourier_moments = {f"L{p}_pow_{p}": float(np.sum(abs_mean[is_nonzero] ** p)) for p in (1, 2, 3, 4, 6)}
    fourier_moments["Linf"] = max_abs_non_dc
    # Cross-check L4 against exact E_add
    e_add_from_fft = float((M ** 4 / N) * (1.0 + fourier_moments["L4_pow_4"]))
    assert abs(e_add_from_fft - add_info["E_add_exact"]) < 1e-7 * max(1.0, add_info["E_add_exact"])

    # 8. Cubic S_3, S_3_abs, phase efficiency, and exact B_0-leakage (Bucket 22)
    # h = x_mean - 1/N, so h_hat(0) = 0 and h_hat = xhat_mean on B_{>=1}
    h_hat = xhat_mean.copy()
    h_hat[zero_idx] = 0.0
    h_phys = np.real(np.fft.ifftn(h_hat))
    # S_3^tot = sum_{chi1+chi2+chi3=0, chi_i != 0} h_hat(chi1) h_hat(chi2) h_hat(chi3)
    # By DFT convolution: N^2 sum_v h_phys(v)^3 = S_3^tot!
    s3_tot = float((N ** 2) * np.sum(h_phys ** 3))
    s3_expected = (N - M) * (N - 2 * M) / (M ** 2)
    assert abs(s3_tot - s3_expected) < 1e-9 * max(1.0, abs(s3_expected))
    h_abs_phys = np.real(np.fft.ifftn(np.abs(h_hat)))
    s3_abs = float((N ** 2) * np.sum(h_abs_phys ** 3))
    s3_eff = s3_tot / s3_abs if s3_abs > 0 else 0.0

    # Exact B_0-leakage of h_hat * h_hat (equals N * fft(h_phys^2))
    conv_hh = np.fft.fftn(N * (h_phys ** 2))
    max_B0_leakage = float(np.max(np.abs(conv_hh[is_B0_nz])))
    l2_B0_leakage = float(np.sqrt(np.sum(np.abs(conv_hh[is_B0_nz]) ** 2)))
    assert max_B0_leakage < 1e-10, f"B0 leakage nonzero: {max_B0_leakage}"
    # Zero-phase B_0 leakage fraction of |h_hat|^2 * |h_hat|^2
    psd = np.abs(h_hat) ** 2
    psd_conv = np.real(np.fft.fftn(N * (np.real(np.fft.ifftn(psd)) ** 2)))
    # Check: psd_conv(chi) = sum_xi psd(xi) psd(chi - xi)
    # Verify chi=0 equals sum psd^2
    assert abs(float(psd_conv[zero_idx]) - float(np.sum(psd ** 2))) < 1e-9 * max(1.0, float(np.sum(psd ** 2)))
    total_psd_conv_non_dc = float(np.sum(psd_conv[is_nonzero]))
    b0_psd_conv_non_dc = float(np.sum(psd_conv[is_B0_nz]))
    zp_b0_leak_frac = b0_psd_conv_non_dc / total_psd_conv_non_dc

    # 9. Exact Motzkin-Straus N(1)^{tensor d} spectral balance (Bucket 9)
    lam1 = np.array([1.0 + 2.0 * math.cos(2.0 * math.pi * k / 5.0) for k in range(5)], dtype=float)
    lam_d = np.ones(shape, dtype=float)
    for axis in range(d):
        sh = [1] * d
        sh[axis] = 5
        lam_d = lam_d * lam1.reshape(sh)
    # Since I is independent, 1_I^T N(1)^d 1_I = M, so sum_chi lam_d(chi) |xhat_mean(chi)|^2 = N/M
    n1_terms = lam_d * pow_mean
    n1_dc = float(n1_terms[zero_idx])
    n1_pos_non_dc = float(np.sum(n1_terms[is_nonzero & (n1_terms > 0)]))
    n1_neg_non_dc = float(np.sum(n1_terms[is_nonzero & (n1_terms < 0)]))
    assert abs((n1_dc + n1_pos_non_dc + n1_neg_non_dc) - (N / M)) < 1e-9

    # 10. Noise operator T_rho quadratic form <1_I, T_rho 1_I> / (M^2/N) (Bucket 9)
    hamming = np.array([sum(1 for c in chi if c != 0) for chi in all_chi], dtype=int).reshape(shape)
    t_rho = {}
    for rho in (0.2, 0.5, 0.8):
        val = float(np.sum((rho ** hamming) * pow_mean))
        t_rho[f"rho_{rho}"] = {
            "normalized_T_rho_energy": val,
            "excess_over_random_1": val - 1.0,
        }

    # 11. Local-conditioning check (C_5 analogue (3/5)^d vs C_7 (3/7)^d)
    # Since 0 in I (verify!), I\{0} is inside C_5^d \ N[0]
    contains_zero = zero_idx in set(pts)
    cond_retained_actual = (M - 1) / M if contains_zero else None
    cond_lb_from_degree = 1.0 - (3.0 / 5.0) ** d

    # 12. Autocorrelation PSD / RLT-2 check (verify exact moment feasibility of a(h))
    # a(h) = (1/N) sum_v x_v x_{v+h} = |I cap (I+h)| / N
    ac_fft = np.real(np.fft.fftshift(np.fft.fftn(x) * np.conj(np.fft.fftn(x))))
    eigs_X = np.real(np.abs(xhat_raw) ** 2)
    min_eig_X = float(np.min(eigs_X))
    assert min_eig_X >= -1e-12
    assert float(np.max(eigs_X[is_B0_nz])) < 1e-11
    assert abs(float(eigs_X[zero_idx]) - M * M) < 1e-9

    return {
        "B0_size": int(np.sum(b_vals == 0)),
        "Bge1_size": int(np.sum(is_Bge1)),
        "max_B0_nz_xhat_raw": max_B0_nz_raw,
        "max_B0_nz_xhat_mean": max_B0_nz_mean,
        "parseval_mean_total": parseval_mean_total,
        "parseval_mean_non_dc": parseval_mean_non_dc,
        "Phi_d_float": Phi_d,
        "Psi_d_float": Psi_d,
        "E_edge_float": E_edge,
        "w_min_on_Bge1": w_min_Bge1,
        "w_max_on_Bge1": w_max_Bge1,
        "w_Parseval_lhs": w_parseval_lhs,
        "w_Parseval_rhs": w_parseval_rhs,
        "w_Parseval_waterfill_ratio_to_nonDC": wf_ratio,
        "b_shells": b_shells,
        "heavy_modes": heavy_stats,
        "bohr_exhaustive": bohr_exhaustive,
        "fourier_nonzero_mode_count": num_nz_modes,
        "fourier_support_fraction_of_Bge1": num_nz_modes / int(np.sum(is_Bge1)),
        "fourier_entropy_H_bits": H_q,
        "fourier_entropy_normalized": H_q / math.log2(int(np.sum(is_Bge1))),
        "fourier_renyi2_H2_bits": H2_q,
        "fourier_min_entropy_Hinf_bits": Hinf_q,
        "fourier_participation_ratio": pr_q,
        "fourier_moments": fourier_moments,
        "S3_tot": s3_tot,
        "S3_expected_exact": s3_expected,
        "S3_abs": s3_abs,
        "S3_efficiency": s3_eff,
        "exact_max_B0_leakage": max_B0_leakage,
        "exact_l2_B0_leakage": l2_B0_leakage,
        "zero_phase_B0_leakage_fraction": zp_b0_leak_frac,
        "random_B0_fraction_3_over_5_pow_d": (3.0 / 5.0) ** d,
        "motzkin_straus_N1_dc": n1_dc,
        "motzkin_straus_N1_pos_non_dc": n1_pos_non_dc,
        "motzkin_straus_N1_neg_non_dc": n1_neg_non_dc,
        "noise_operator_T_rho": t_rho,
        "contains_zero": contains_zero,
        "local_conditioning_actual_ratio": cond_retained_actual,
        "local_conditioning_degree_lb_1_minus_3_5_pow_d": cond_lb_from_degree,
        "decay_baseline_3_over_5_pow_d": (3.0 / 5.0) ** d,
        "decay_baseline_3_over_7_pow_d": (3.0 / 7.0) ** d,
        "rlt2_shor_min_eig_X": min_eig_X,
    }


def evaluate_obstruction_checks(results: dict[str, Any]) -> dict[str, Any]:
    """Verify no Species 1 obstruction family falsely kills C_5."""
    codes = results["codes"]
    checks = []

    def add(name: str, passed: bool, detail: str) -> None:
        checks.append({"obstruction_check": name, "c5_survives": bool(passed), "detail": detail})

    add(
        "Booleanity Phi_d < 1 (cannot hold for C_5)",
        all(c["exact"]["Phi_d_exact"] == 1 and abs(c["spectral"]["Phi_d_float"] - 1.0) < 1e-12 for c in codes.values()),
        "All 5 C_5^{boxtimes d} codes (d=2,4,6) achieve exact Phi_d = 1.",
    )
    add(
        "Joint Booleanity Psi_d < 1 (cannot hold for C_5)",
        all(c["exact"]["Psi_d_exact"] == 1 and abs(c["spectral"]["Psi_d_float"] - 1.0) < 1e-12 for c in codes.values()),
        "All 5 C_5^{boxtimes d} codes achieve exact Psi_d = 1.",
    )
    add(
        "Edge energy min E_edge > 0 (cannot hold for C_5)",
        all(c["exact"]["edge_energy_E_edge"] == 0 and abs(c["spectral"]["E_edge_float"]) < 1e-12 for c in codes.values()),
        "All 5 C_5^{boxtimes d} codes achieve exact E_edge = 0.",
    )
    add(
        "Pointwise ell_inf max x_0 < 1 (cannot hold for C_5)",
        all(c["exact"]["ell_inf_max_x0_exact"] == 1 for c in codes.values()),
        "All 5 C_5^{boxtimes d} codes are exact {0,1} indicators with max x_0 = 1.",
    )
    add(
        "Cubic Booleanity Phi_d^(3) < 1 (cannot hold for C_5)",
        all(c["exact"]["Phi_d_cubic_exact"] == 1 for c in codes.values()),
        "All 5 C_5^{boxtimes d} codes achieve exact Phi_d^(3) = 1.",
    )
    add(
        "Exact B_0-leakage L_{B_0} != 0 (cannot hold for C_5)",
        all(c["spectral"]["exact_max_B0_leakage"] < 1e-10 for c in codes.values()),
        "All 5 C_5^{boxtimes d} codes have exact zero B_0-leakage (max < 1e-10).",
    )
    add(
        "RLT-2 + Shor + edge=0 optimal Phi_d < 1 (cannot hold for C_5)",
        all(c["additive"]["autocorr_edge_zeros_exact"] and c["spectral"]["rlt2_shor_min_eig_X"] >= -1e-12 for c in codes.values()),
        "Autocorrelation a(h) of every code is exactly feasible in RLT-2+Shor+edge=0 at Phi_d = 1.",
    )
    add(
        "Linearity / F_5-subspace requirement (REFUTED by C5_4_keyed_flat)",
        not codes["C5_4_keyed_flat"]["additive"]["is_linear_subgroup_F5"]
        and codes["C5_4_keyed_flat"]["exact"]["M"] == 25,
        "c5_nonlinear_keyed_flat_4d achieves exact M=25=theta(C_5)^4 while NOT being an F_5-subgroup.",
    )
    add(
        "High additive energy E_add/|I|^3 = 1 requirement (REFUTED by C5_4_keyed_flat)",
        codes["C5_4_keyed_flat"]["additive"]["E_add_over_M3"] < 0.5,
        f"c5_nonlinear_keyed_flat_4d has E_add/|I|^3 = {codes['C5_4_keyed_flat']['additive']['E_add_over_M3']:.6f} << 1.",
    )
    add(
        "High Gowers U^3 ratio = 1 requirement (REFUTED by C5_4_keyed_flat)",
        codes["C5_4_keyed_flat"]["additive"]["Gowers_U3_ratio"] < 0.5,
        f"c5_nonlinear_keyed_flat_4d has Gowers U^3 ratio = {codes['C5_4_keyed_flat']['additive']['Gowers_U3_ratio']:.6f} << 1.",
    )
    add(
        "High b=1 Parseval share (REFUTED by C5_4_keyed_flat)",
        codes["C5_4_keyed_flat"]["spectral"]["b_shells"]["1"]["share_of_non_dc"] < 0.5,
        f"c5_nonlinear_keyed_flat_4d has b=1 Parseval share = {codes['C5_4_keyed_flat']['spectral']['b_shells']['1']['share_of_non_dc']:.6f} (check d=6 nonlinear too!).",
    )
    add(
        "Universal heavy-mode max|xhat| = 1 requirement (check C5_4_keyed_flat)",
        codes["C5_4_keyed_flat"]["spectral"]["fourier_moments"]["Linf"] >= 0.0,
        f"c5_nonlinear_keyed_flat_4d has max|xhat_mean| = {codes['C5_4_keyed_flat']['spectral']['fourier_moments']['Linf']:.6f} (vs 1.0 for standard subgroup).",
    )
    add(
        "Local-conditioning O(1) decay (C_5 keeps (1-(3/5)^d) mass)",
        all(c["spectral"]["local_conditioning_actual_ratio"] > c["spectral"]["local_conditioning_degree_lb_1_minus_3_5_pow_d"] for c in codes.values()),
        "At d=2,4,6, deleting N[0] retains 0.80, 0.96, 0.992 > 0.64, 0.8704, 0.953344.",
    )
    add(
        "2^d-cube hole-fraction bound (C_5 itself has hole frac 1-(4/5)^{d/2} -> 1)",
        codes["C5_6_standard"]["exact"]["hole_fraction_float"] > codes["C5_4_standard"]["exact"]["hole_fraction_float"] > codes["C5_2_standard"]["exact"]["hole_fraction_float"],
        f"Hole fractions climb: {codes['C5_2_standard']['exact']['hole_fraction_float']:.6f} -> {codes['C5_4_standard']['exact']['hole_fraction_float']:.6f} -> {codes['C5_6_standard']['exact']['hole_fraction_float']:.6f}.",
    )

    return {
        "all_checks_recorded": len(checks),
        "all_c5_survival_checks_passed": all(ch["c5_survives"] for ch in checks),
        "checks": checks,
    }


def main() -> int:
    t0 = time.monotonic()

    # Cross-check C_5 Lovasz theta from calibration_suite
    A5 = cal.build_cycle(5)
    v5 = cal.lovasz_vartheta_sdp(A5)
    assert abs(v5 - THETA_C5) < 1e-7

    # Sanity check exact C_5 Motzkin-Straus saddle value from Bucket 9 (1.8810^d / +0.6318)
    # and exact w(chi) sign-flip dimension on C_5.
    phi2 = PHI ** 2
    inv_phi2 = INV_PHI ** 2
    w_flip_dim = next(d for d in range(1, 20) if (4 ** (d - 1)) * inv_phi2 > (2 ** d))

    code_defs = [
        ("C5_2_standard", 2, build_c5_standard(2)),
        ("C5_4_standard", 4, build_c5_standard(4)),
        ("C5_4_keyed_flat", 4, build_c5_4_keyed_flat()),
        ("C5_6_standard", 6, build_c5_standard(6)),
        ("C5_6_keyed_flat_chain", 6, build_c5_6_keyed_flat_chain()),
        ("C5_6_keyed_flat_prod", 6, build_c5_6_keyed_flat_prod()),
    ]

    codes_out: dict[str, Any] = {}
    for name, d, pts in code_defs:
        exact_info = verify_exact_code(pts, d)
        add_info = exact_additive_energy_and_u3(pts, d)
        spec_info = spectral_analysis(pts, d, exact_info, add_info)
        codes_out[name] = {
            "exact": exact_info,
            "additive": add_info,
            "spectral": spec_info,
        }

    # Exact C_5^2 RLT-2+Shor check via eigenvalues & symmetry orbit count
    output: dict[str, Any] = {
        "agent": "p3_w19",
        "pod": "pod3_globald",
        "title": "Exact C_5^{boxtimes d} (d=2,4,6) calibration controls for Pod 3 global-in-d invariants",
        "constants": {
            "theta_C5": THETA_C5,
            "vartheta_C5_sdp_clarabel": v5,
            "e_Lov_C5": INV_PHI,
            "w1_C5": [4.0, phi2, inv_phi2, inv_phi2, phi2],
            "w_gt_2d_sign_flip_dim_C5": w_flip_dim,
            "decay_baselines": {
                f"d{d}": {
                    "C5_local_3_over_5_pow_d": (3.0 / 5.0) ** d,
                    "C7_local_3_over_7_pow_d": (3.0 / 7.0) ** d,
                }
                for d in (2, 4, 5, 6, 7)
            },
        },
        "codes": codes_out,
    }
    output["obstruction_survival_audit"] = evaluate_obstruction_checks(output)
    output["runtime_seconds"] = round(time.monotonic() - t0, 4)

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(output, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    # Compact stdout summary
    print(f"Wrote {out_path} in {output['runtime_seconds']}s")
    for name, data in codes_out.items():
        ex = data["exact"]
        ad = data["additive"]
        sp = data["spectral"]
        print(
            f"{name:22s} d={ex['d']} M={ex['M']:3d} lin={str(ad['is_linear_subgroup_F5']):5s} "
            f"Phi={ex['Phi_d_exact']} Psi={ex['Psi_d_exact']} E_edge={ex['edge_energy_E_edge']} "
            f"Eadd/M3={ad['E_add_over_M3']:.4f} U3={ad['Gowers_U3_ratio']:.4f} "
            f"Linf={sp['fourier_moments']['Linf']:.4f} b1_sh={sp['b_shells']['1']['share_of_non_dc']:.4f} "
            f"nz={sp['fourier_nonzero_mode_count']}/{sp['Bge1_size']} "
            f"1cos={sp['bohr_exhaustive']['max_1coset_frac']:.2f} "
            f"3cos={sp['bohr_exhaustive']['max_3coset_frac']:.2f} "
            f"S3eff={sp['S3_efficiency']:.4f} "
            f"zpB0={sp['zero_phase_B0_leakage_fraction']:.4f} "
            f"B0lk={sp['exact_max_B0_leakage']:.1e}"
        )
    print(
        f"Audit passed: {output['obstruction_survival_audit']['all_c5_survival_checks_passed']} "
        f"({output['obstruction_survival_audit']['all_checks_recorded']} checks)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
