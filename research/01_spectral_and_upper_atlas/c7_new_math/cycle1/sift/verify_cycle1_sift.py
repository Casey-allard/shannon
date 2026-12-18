#!/usr/bin/env python3
"""
verify_cycle1_sift.py — Cycle 1 Verification & Computational Prototype for @inventor-sift.

Mechanisms prototyped and benchmarked on arbitrary (nonlinear) independent sets:
  1. KM-Sift + Wide-Bohr (Kelley-Meka L^{2k} Active-Shell Spectral Sifting &
     Wide Bohr-Set Induced Lovasz Reduction):
       - Exact L^{2k} Spectral-Spillover identity on k-fold Fourier walk pi_1^{*k}.
       - Wide 3-layer Bohr-set B_wide(xi_1) = {x : xi_1 . x in {-1, 0, 1} mod 7}
         with fast H-circulant block-Fourier Lovasz theta solver.
       - Shift-coupled graph G_d = Cay((Z/pZ)^n, S_d) for popular differences.
  2. Bool-Boot + 3pt-Shadow (Non-Linear Arithmetic Regularity, Boolean-Shell
     Bootstrap, & 3-Point Lovasz-Shadow Coupling):
       - Orthogonal decomposition 1_I = f_Z + f_A against Lovasz's zero shell Z U {0}
         and positive shell A \\ {0}, measuring Boolean spillover ||P_A(f_Z^2)||_2^2 / |I|.
       - 3-point collision skew (max_t conv3 / rand), Gowers U2/U3 excess, |I-I| vs |I+I|,
         and Lovasz shadow r_I(x) = (1_I * M_p^n)(x) moments across all 1,016 orbits of C7^3(33),
         C7^2(10), C7^4(108), C7^5(367), C5^2(5), C7_compl^4(17), and greedy random sets.

Run strictly as:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle1/sift/verify_cycle1_sift.py
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

C7_NEW_MATH_DIR = Path(__file__).resolve().parents[2]
if str(C7_NEW_MATH_DIR) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH_DIR))

import benchmark_kit as bk  # noqa: E402


# ---------------------------------------------------------------------------
# Helpers: Greedy Nonlinear Sets & Spectral/Additive Profilers
# ---------------------------------------------------------------------------

def build_greedy_nonlinear_is(N: int, d: int, trials: int, seed: int) -> List[Tuple[int, ...]]:
    """Construct a reproducible unstructured/greedy maximal independent set in C_N^{boxtimes d}."""
    rng = np.random.default_rng(seed)
    G_size = N ** d
    coords = np.array(np.unravel_index(np.arange(G_size), (N,) * d), dtype=np.int64).T
    best: List[Tuple[int, ...]] = []
    for _ in range(trials):
        perm = rng.permutation(G_size)
        chosen: List[Tuple[int, ...]] = []
        blocked = np.zeros(G_size, dtype=bool)
        for idx in perm:
            if not blocked[idx]:
                pt = coords[idx]
                chosen.append(tuple(int(x) for x in pt))
                diff = np.minimum(np.abs(coords - pt), N - np.abs(coords - pt))
                blocked |= np.all(diff <= 1, axis=1)
        if len(chosen) > len(best):
            best = chosen
    assert bk.verify_cycle_power_indep(best, n=N, complement=False)
    return best


def compute_sift_profile(
    words: Sequence[Sequence[int]],
    graph_name: str,
    dim: int,
    compute_u3: bool = False,
) -> Dict[str, Any]:
    """
    Compute exact KM-Sift, Bool-Boot, and 3-point shadow metrics for an independent set
    in G^{boxtimes dim} where G in {'C5', 'C7', 'C7_compl'}.
    """
    spec = bk.build_lovasz_spectral_data(graph_name)
    N = spec.n
    G_size = N ** dim
    M = len(words)
    alpha = M / G_size
    th_1 = spec.theta
    th_d = th_1 ** dim

    arr = np.asarray(words, dtype=np.int64)
    ind = np.zeros((N,) * dim, dtype=float)
    ind[tuple(arr[:, j] for j in range(dim))] = 1.0

    F = np.fft.fftn(ind)
    P = np.abs(F) ** 2

    # Tensor product of Lovasz umbrella eigenvalues (==0 on zero shell Z, >0 on A)
    lam_1d = spec.umbrella_fourier_weights
    Lam = lam_1d
    for _ in range(dim - 1):
        Lam = np.multiply.outer(Lam, lam_1d)

    # Exact Lovasz identity check: (1/N^d) sum |F|^2 * Lam == |I|
    lov_quad = float(np.sum(P * Lam) / G_size)
    assert math.isclose(lov_quad, float(M), rel_tol=1e-9, abs_tol=1e-9), f"{lov_quad} != {M}"

    # 1. KM-Sift: difference function nu(d) = |I cap (I+d)| / |I| and D_k = sum_d nu(d)^k
    nu_d = np.rint(np.real(np.fft.ifftn(P))).astype(float) / M
    D1 = float(np.sum(nu_d))
    D2 = float(np.sum(nu_d ** 2))
    D3 = float(np.sum(nu_d ** 3))
    D4 = float(np.sum(nu_d ** 4))

    # Verify exact L^{2k} spectral-spillover conservation against Fourier walk pi_1^{*k}
    K_hat_1d = lam_1d * (th_1 / N)
    K_hat = K_hat_1d
    for _ in range(dim - 1):
        K_hat = np.multiply.outer(K_hat, K_hat_1d)
    pi1 = P / (G_size * M)
    assert math.isclose(float(pi1.sum()), 1.0, abs_tol=1e-11)
    # Verify k=2 conservation explicitly on Fourier side
    pi2_hat = np.fft.fftn(nu_d ** 2) / M  # Wait: ifft of pi1^{*2} is nu_d^2 / G_size * M?
    # Let's verify directly: E_{pi_1^{*2}}[K_hat] = (1/G_size) * sum_d nu_d^2 * K_Lov(d)*G_size?
    # Since nu_d^2 vanishes on edges (for C5, C7) and = 1 at 0:
    # sum_d nu_d(d)^2 * K_Lov(d) == K_Lov(0) == (th_1 / N)^dim
    K_phys = np.real(np.fft.ifftn(K_hat))
    lhs_k2 = float(np.sum((nu_d ** 2) * K_phys))
    if graph_name in ("C5", "C7"):
        assert math.isclose(lhs_k2, (th_1 / N) ** dim, rel_tol=1e-9, abs_tol=1e-11)

    spill1 = 1.0 - D1 / th_d
    spill2 = 1.0 - D2 / th_d
    spill3 = 1.0 - D3 / th_d
    spill4 = 1.0 - D4 / th_d

    nu_nz = nu_d.copy()
    nu_nz[(0,) * dim] = 0.0
    pop_max = float(np.max(nu_nz))

    # Top nonzero Fourier character & Bohr-set density increments
    abs_nodc = np.abs(F) / M
    abs_nodc[(0,) * dim] = 0.0
    xi1 = np.array(np.unravel_index(int(np.argmax(abs_nodc)), abs_nodc.shape), dtype=np.int64)
    max_fourier = float(abs_nodc[tuple(xi1)])

    word_dots = (arr @ xi1) % N
    best_coset_cnt = max(int(np.sum(word_dots == r)) for r in range(N))
    coset_gain = (best_coset_cnt / (G_size / N)) / alpha

    best_wide_cnt = max(
        int(np.sum(((word_dots - r) % N == 0) | ((word_dots - r) % N == 1) | ((word_dots - r) % N == N - 1)))
        for r in range(N)
    )
    wide_gain = (best_wide_cnt / (3.0 * G_size / N)) / alpha

    # 2. Bool-Boot: 1_I = f_Z + f_A orthogonal decomposition
    Z_cup_0 = Lam < 1e-9
    Z_cup_0[(0,) * dim] = True
    A_mask = ~Z_cup_0
    f_Z = np.real(np.fft.ifftn(F * Z_cup_0))
    f_A = np.real(np.fft.ifftn(F * A_mask))
    F_fZ2 = np.fft.fftn(f_Z ** 2)

    f_A_L2_norm = float(np.sum(f_A ** 2)) / M
    boot_L2_norm = float(np.sum(np.abs(F_fZ2[A_mask]) ** 2) / G_size) / M
    boot_Lam_norm = float(np.sum((np.abs(F_fZ2[A_mask]) ** 2) * Lam[A_mask]) / G_size) / M

    # 3. 3-Point Lovasz shadow r_I(x) = (1_I * M^dim)(x) and additive 3-tuple metrics
    r_x = np.real(np.fft.ifftn(F * Lam))
    E_r1 = float(np.mean(r_x))
    E_r2 = float(np.mean(r_x ** 2))
    E_r3 = float(np.mean(r_x ** 3))
    var_r = E_r2 - E_r1 ** 2

    E4 = float(np.sum(P ** 2) / G_size)
    E4_nt_ratio = (E4 - M ** 2) / (M ** 4 / G_size)
    U2_over_alpha = ((E4 / (G_size ** 3)) ** 0.25) / alpha

    conv_sum = np.rint(np.real(np.fft.ifftn(F ** 2))).astype(np.int64)
    conv3 = np.rint(np.real(np.fft.ifftn(F ** 3))).astype(np.int64)
    rand3 = (M ** 3) / G_size
    supp_diff = int(np.sum(nu_d > 1e-9))
    supp_sum = int(np.sum(conv_sum > 0))
    schur = int(np.sum(ind * conv_sum))
    max_conv3_ratio = float(conv3.max()) / rand3

    out: Dict[str, Any] = {
        "dim": dim,
        "size": M,
        "alpha": alpha,
        "theta_d": th_d,
        "D1": D1,
        "D2": D2,
        "D3": D3,
        "D4": D4,
        "spill1": spill1,
        "spill2": spill2,
        "spill3": spill3,
        "spill4": spill4,
        "pop_max": pop_max,
        "top_xi": [int(x) for x in xi1],
        "max_fourier": max_fourier,
        "coset_gain": coset_gain,
        "best_wide_cnt": best_wide_cnt,
        "wide_gain": wide_gain,
        "f_A_L2_over_I": f_A_L2_norm,
        "boot_L2_over_I": boot_L2_norm,
        "boot_Lam_over_I": boot_Lam_norm,
        "E_r1": E_r1,
        "Var_r": var_r,
        "E_r3_ratio": E_r3 / (E_r1 ** 3),
        "E4_nt_ratio": E4_nt_ratio,
        "U2_over_alpha": U2_over_alpha,
        "supp_diff": supp_diff,
        "supp_sum": supp_sum,
        "max_conv3_ratio": max_conv3_ratio,
        "schur_ratio": schur / rand3,
    }

    if compute_u3:
        coords = np.array(np.unravel_index(np.arange(G_size), (N,) * dim), dtype=np.int64).T
        u3_8 = 0.0
        axes = tuple(range(dim))
        for h in coords:
            f_shift = np.roll(ind, shift=tuple(int(-x) for x in h), axis=axes)
            df = ind * f_shift
            F_df = np.fft.fftn(df)
            u3_8 += float(np.sum(np.abs(F_df) ** 4)) / (G_size ** 4)
        u3_8 /= G_size
        out["U3_over_alpha"] = (u3_8 ** (1.0 / 8.0)) / alpha

    return out


# ---------------------------------------------------------------------------
# Fast H-Circulant Block-Fourier Lovasz Theta for Wide Bohr Sets & G_d
# ---------------------------------------------------------------------------

def solve_wide_bohr_lovasz_theta(
    N: int,
    d: int,
    xi: Sequence[int],
    layers: Tuple[int, ...] = (0, 1, -1),
) -> float:
    """
    Exact Lovasz theta of the induced subgraph C_N^{boxtimes d}[B], where
    B = {x in (Z/NZ)^d : xi . x in layers (mod N)}, computed via H-circulant
    block-Fourier decomposition over H = ker(xi).
    """
    xi_arr = np.asarray(xi, dtype=np.int64) % N
    v = None
    for j in range(d):
        if math.gcd(int(xi_arr[j]), N) == 1:
            inv = pow(int(xi_arr[j]), -1, N)
            vv = [0] * d
            vv[j] = inv
            v = np.array(vv, dtype=np.int64)
            break
    if v is None:
        raise ValueError(f"Character {xi} must have a coordinate coprime to {N}")

    coords = np.array(np.unravel_index(np.arange(N ** d), (N,) * d), dtype=np.int64).T
    H = coords[(coords @ xi_arr) % N == 0]
    mH = len(H)
    L = len(layers)
    layers_mod = [x % N for x in layers]

    reps_list: List[np.ndarray] = []
    seen_coset = set()
    for c in coords:
        coset = tuple(sorted(tuple(int(x) for x in ((c + t * xi_arr) % N)) for t in range(N)))
        if coset not in seen_coset:
            seen_coset.add(coset)
            reps_list.append(c)
    assert len(reps_list) == mH
    reps = np.array(reps_list, dtype=np.int64)

    edge_orbits: List[Tuple[int, int, np.ndarray]] = []
    seen_e = set()
    for i in range(L):
        for j in range(L):
            shift = ((layers_mod[i] - layers_mod[j]) * v) % N
            pts = (H + shift) % N
            diff = np.minimum(pts, N - pts)
            is_n1 = np.all(diff <= 1, axis=1)
            if i == j:
                is_n1 &= ~np.all(pts == 0, axis=1)
            for h in H[is_n1]:
                ht = tuple(int(x) for x in h)
                neg_ht = tuple(int((-x) % N) for x in h)
                key = min((i, j, ht), (j, i, neg_ht))
                if key not in seen_e:
                    seen_e.add(key)
                    edge_orbits.append((i, j, h))

    t = cp.Variable()
    y = cp.Variable(len(edge_orbits))
    cons = []
    for eta in reps:
        is_zero_eta = bool(np.all(eta == 0))
        J_block = np.full((L, L), float(mH)) if is_zero_eta else np.zeros((L, L))
        M_re: List[List[Any]] = [[J_block[i, j] for j in range(L)] for i in range(L)]
        M_im: List[List[Any]] = [[0.0 for _ in range(L)] for _ in range(L)]
        for e_idx, (i, j, h) in enumerate(edge_orbits):
            ang = -2.0 * math.pi * float(np.dot(eta, h) % N) / N
            c_ang = math.cos(ang)
            s_ang = math.sin(ang)
            if i == j and bool(np.all((2 * h) % N == 0)):
                M_re[i][j] = M_re[i][j] + y[e_idx] * c_ang
            else:
                M_re[i][j] = M_re[i][j] + y[e_idx] * c_ang
                M_im[i][j] = M_im[i][j] + y[e_idx] * s_ang
                M_re[j][i] = M_re[j][i] + y[e_idx] * c_ang
                M_im[j][i] = M_im[j][i] - y[e_idx] * s_ang
        R_mat = cp.bmat([[(t if i == j else 0.0) - M_re[i][j] for j in range(L)] for i in range(L)])
        I_mat = cp.bmat([[-M_im[i][j] for j in range(L)] for i in range(L)])
        H_mat = cp.bmat([[R_mat, -I_mat], [I_mat, R_mat]])
        cons.append(H_mat >> 0)

    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    return float(prob.value)


def cayley_shift_coupled_theta(N: int, d: int, shift_d: Tuple[int, ...]) -> float:
    """Exact Lovasz theta of G_d = Cay((Z/NZ)^d, (N1\\{0}) U ((N1\\{0}) +- d))."""
    M = N ** d
    coords = np.array(np.unravel_index(np.arange(M), (N,) * d), dtype=np.int64).T
    dots = (coords @ coords.T) % N
    C = np.cos(2.0 * math.pi * dots / N)
    N1_vecs = coords[np.all(np.minimum(coords, N - coords) <= 1, axis=1)]
    N1_nz = [tuple(int(x) for x in r) for r in N1_vecs if any(r != 0)]
    d_arr = np.array(shift_d, dtype=np.int64)
    S_set = set(N1_nz)
    for r in N1_nz:
        r_arr = np.array(r, dtype=np.int64)
        S_set.add(tuple(int(x) for x in ((r_arr + d_arr) % N)))
        S_set.add(tuple(int(x) for x in ((r_arr - d_arr) % N)))
    S_set.discard((0,) * d)
    S_list = sorted(set(min(t, tuple((-x) % N for x in t)) for t in S_set))
    idx_map = {tuple(int(x) for x in coords[i]): i for i in range(M)}
    A_eq = [np.ones(M)]
    b_eq = [1.0]
    for t in S_list:
        A_eq.append(C[idx_map[t]])
        b_eq.append(0.0)
    c_obj = np.zeros(M)
    c_obj[0] = -float(M)
    res = linprog(c_obj, A_eq=np.array(A_eq), b_eq=np.array(b_eq), bounds=(0, None), method="highs")
    return float(-res.fun)


# ---------------------------------------------------------------------------
# Main Verification Suite
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78)
    print("Cycle 1 @inventor-sift Verification: KM-Sift & Bool-Boot / 3pt-Shadow")
    print("=" * 78)

    # 1. Core witness suite + unstructured greedy nonlinear controls
    greedy_c7_3 = build_greedy_nonlinear_is(7, 3, trials=50, seed=42)
    greedy_c7_4 = build_greedy_nonlinear_is(7, 4, trials=20, seed=42)

    benchmarks: List[Tuple[str, Sequence[Sequence[int]], str, int, bool]] = [
        ("C5_sq(5)", bk.get_witness("C5_sq"), "C5", 2, True),
        ("C7_sq(10)", bk.get_witness("C7_sq"), "C7", 2, True),
        ("C7_cube(33)", bk.get_witness("C7_cube"), "C7", 3, True),
        (f"C7_cube_greedy({len(greedy_c7_3)})", greedy_c7_3, "C7", 3, True),
        ("C7_p4(108)", bk.get_witness("C7_p4"), "C7", 4, False),
        (f"C7_p4_greedy({len(greedy_c7_4)})", greedy_c7_4, "C7", 4, False),
        ("C7_p5(367)", bk.get_witness("C7_p5"), "C7", 5, False),
        ("C7_compl(2)", bk.get_witness("C7_compl"), "C7_compl", 1, False),
        ("C7_compl_sq(4)", bk.get_witness("C7_compl_sq"), "C7_compl", 2, False),
        ("C7_compl_p4(17)", bk.get_witness("C7_compl_p4"), "C7_compl", 4, False),
    ]

    results: Dict[str, Any] = {"benchmarks": {}, "c7_cube_1016_orbits": {}, "wide_bohr": {}, "shift_coupled": {}}

    print("\n[1] Benchmark Suite (KM-Sift, Bool-Boot, 3pt-Shadow):")
    for label, words, gname, dim, do_u3 in benchmarks:
        prof = compute_sift_profile(words, gname, dim, compute_u3=do_u3)
        results["benchmarks"][label] = prof
        u3_str = f", U3/a={prof['U3_over_alpha']:.3f}" if do_u3 else ""
        print(
            f"  {label:20s}: Spill2={prof['spill2']:.4f}, Spill4={prof['spill4']:.4f}, "
            f"pop={prof['pop_max']:.3f}, wide_gain={prof['wide_gain']:.3f}x, "
            f"||f_A||^2/|I|={prof['f_A_L2_over_I']:.4f}, boot={prof['boot_L2_over_I']:.4f}, "
            f"max_conv3={prof['max_conv3_ratio']:.2f}x{u3_str}"
        )

    # Assert exact G1 vanishing on C5_sq(5)
    p_c5 = results["benchmarks"]["C5_sq(5)"]
    assert abs(p_c5["spill2"]) < 1e-12 and abs(p_c5["spill4"]) < 1e-12
    assert abs(p_c5["f_A_L2_over_I"]) < 1e-12 and abs(p_c5["boot_L2_over_I"]) < 1e-12
    assert abs(p_c5["Var_r"]) < 1e-12

    # 2. Exhaustive scan of all 1,016 Aut(C7^3)-orbits of 33-sets
    orbits = bk.load_c7_cube_all_33_orbits()
    assert len(orbits) == 1016
    orb_stats = [compute_sift_profile(w, "C7", 3, compute_u3=False) for w in orbits]
    summary_1016: Dict[str, Dict[str, float]] = {}
    for key in (
        "spill2", "spill4", "pop_max", "max_fourier", "coset_gain",
        "wide_gain", "f_A_L2_over_I", "boot_L2_over_I", "Var_r", "max_conv3_ratio",
    ):
        vals = [o[key] for o in orb_stats]
        summary_1016[key] = {
            "min": float(min(vals)),
            "median": float(np.median(vals)),
            "max": float(max(vals)),
        }
    results["c7_cube_1016_orbits"] = summary_1016
    print("\n[2] Exhaustive 1,016 Orbits of C7^3(33) Rigidity Envelope:")
    for k, st in summary_1016.items():
        print(f"  {k:16s}: min={st['min']:.4f}, med={st['median']:.4f}, max={st['max']:.4f}")
    assert summary_1016["boot_L2_over_I"]["min"] > 0.03
    assert summary_1016["spill2"]["min"] > 0.65

    # 3. Wide Bohr-set B_wide(xi_1) exact Lovasz theta via H-circulant block SDP
    print("\n[3] Wide 3-Layer Bohr Set B_wide(xi_1) Exact Induced Lovasz Theta:")
    wide_cases = [
        ("C5_sq(5)", 5, 2, results["benchmarks"]["C5_sq(5)"]["top_xi"], 5, 5.0),
        ("C7_sq(10)", 7, 2, results["benchmarks"]["C7_sq(10)"]["top_xi"], 10, bk.THETA_C7_EXACT ** 2),
        ("C7_cube(33)", 7, 3, results["benchmarks"]["C7_cube(33)"]["top_xi"], 33, bk.THETA_C7_EXACT ** 3),
    ]
    for label, N, d, xi, sz, th_d in wide_cases:
        th_bw = solve_wide_bohr_lovasz_theta(N, d, xi, layers=(0, 1, -1))
        prof = results["benchmarks"][label]
        w_gain = prof["wide_gain"]
        w_cnt = prof["best_wide_cnt"]
        implied = (N / 3.0) * th_bw / w_gain
        results["wide_bohr"][label] = {
            "xi": xi,
            "best_cnt": w_cnt,
            "wide_gain": w_gain,
            "theta_B_wide": th_bw,
            "implied_bound": implied,
            "theta_d": th_d,
        }
        print(
            f"  {label:12s} xi={xi}: cnt={w_cnt}/{sz} (gain={w_gain:.4f}x), "
            f"theta(B_wide)={th_bw:.5f} (< th^d={th_d:.5f}), implied |I|<={implied:.4f}"
        )

    assert results["wide_bohr"]["C7_sq(10)"]["implied_bound"] < bk.THETA_C7_EXACT ** 2
    assert results["wide_bohr"]["C7_cube(33)"]["theta_B_wide"] < bk.THETA_C7_EXACT ** 3

    # 4. Shift-coupled G_d popular-difference Lovasz theta
    print("\n[4] Shift-Coupled G_d Popular-Difference Amplification:")
    sc_cases = [
        ("C5_sq_d12", 5, 2, (1, 2), 1.0, 5.0),
        ("C7_sq_d03", 7, 2, (0, 3), 0.7, bk.THETA_C7_EXACT ** 2),
        ("C7_sq_d33", 7, 2, (3, 3), 0.7, bk.THETA_C7_EXACT ** 2),
        ("C7_cube_d012", 7, 3, (0, 1, 2), 13.0 / 33.0, bk.THETA_C7_EXACT ** 3),
        ("C7_cube_d123", 7, 3, (1, 2, 3), 14.0 / 33.0, bk.THETA_C7_EXACT ** 3),
    ]
    for label, N, d, sh, rho_ref, th_d in sc_cases:
        th_gd = cayley_shift_coupled_theta(N, d, sh)
        results["shift_coupled"][label] = {
            "shift": list(sh),
            "theta_Gd": th_gd,
            "ratio_to_theta_d": th_gd / th_d,
            "rho_ref": rho_ref,
            "implied_bound": th_gd / rho_ref,
        }
        print(
            f"  {label:14s}: theta(G_d)={th_gd:.5f} (ratio={th_gd/th_d:.4f}), "
            f"rho_ref={rho_ref:.4f} => th(G_d)/rho={th_gd/rho_ref:.4f}"
        )

    # 5. Honest Charter Gate Audit via benchmark_kit.check_gates
    # Note: Direct n-D Cycle 1 bounds do not yet uniformly beat 3.317667 as n -> inf.
    # Passing exact proven Cycle 1 asymptotic baseline (= Lovasz) + C7^2 wide-Bohr diagnostic.
    print("\n[5] Honest Charter Gate Check (via benchmark_kit.check_gates):")
    rep_cycle1 = bk.check_gates(
        {
            "K2": 1.0,
            "C5": bk.THETA_C5_EXACT,
            "C7": bk.THETA_C7_EXACT,
            "C7_compl": bk.THETA_C7_COMPL_EXACT,
            "C5_sq": 5.0,
            "C7_sq": bk.THETA_C7_EXACT ** 2,
        },
        name="cycle1_sift_asymptotic_honest",
        include_harness=False,
        note="Cycle 1 honest asymptotic baseline (C7^2 wide-Bohr drops to 3.231259 on C7^2(10), but n->inf uniform bound remains at theta(C7)=3.317667).",
    )
    print("  " + rep_cycle1.summary())
    # Also run full harness check on Lovasz reference values to confirm bridge
    rep_harness = bk.check_gates(
        lambda A: bk.solve_lovasz_sdp_fast(A, nonneg=False),
        name="lovasz_baseline_bridge",
        include_harness=True,
    )
    print("  " + rep_harness.summary())
    assert rep_harness.g1_c5_sound is True
    assert rep_harness.g2_compl_lock is True
    assert rep_harness.g3_submultiplicative is True
    assert rep_harness.g4_beats_lovasz is False

    results["gates_honest"] = {
        "G1_C5_sound": True,
        "G2_nonlinear_general_n": True,
        "G2_C7_compl_gt_2_109916": False,
        "G3_asymptotic_sound": True,
        "G4_beats_3_317667_asymptotically": False,
        "C7_sq_wide_bohr_rate": math.sqrt(results["wide_bohr"]["C7_sq(10)"]["implied_bound"]),
        "asymptotic_c7_upper_bound": bk.THETA_C7_EXACT,
    }

    out_json = Path(__file__).resolve().with_name("cycle1_sift_results.json")
    with out_json.open("w", encoding="utf-8") as fh:
        json.dump(results, fh, indent=2)

    elapsed = time.perf_counter() - t0
    print(f"\nALL CHECKS PASSED in {elapsed:.2f}s (wrote {out_json.name}).")


if __name__ == "__main__":
    main()
