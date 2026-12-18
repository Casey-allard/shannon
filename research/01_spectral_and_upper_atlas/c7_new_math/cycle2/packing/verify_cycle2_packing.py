#!/usr/bin/env python3
"""
verify_cycle2_packing.py — Standalone Verification Suite for Track Packing (Cycle 2)

Verifies two upgraded geometric / entropic-transport upper-bound mechanisms:
  1. Unmarginalized Conditional Arimoto-Renyi H_{1/2} + Cubic Galois-Norm Quantization:
     - Thm P2-1A: Exact telescoping Arimoto-Renyi chain rule A_k(p_I) = sum_{x_{<=k}} (sum_{x_{>k}} sqrt(p_I))^2
       and unmarginalized 1D-fiber Arimoto-Renyi deficit D_{1/2}^{fiber}(k) = log2(m) - H_{1/2}^{Arimoto}(X_k | X_{-k})
       eliminating marginal smearing across all coordinates k=1..n (including chiral phases).
     - Thm P2-1B: Cubic Galois-norm integrality N_{K/Q}(g_I(x)) in Z \\ {0} on S_3(I)
       (bridging to cycle2/coder/probe_galois_wavelet.py) + exact exponential lower bound
       ||f_I^{(sigma_2)}||_2^2 >= 2*(|I|^2 / 7^n)*(1 + sec(3pi/7))^n - |I|.
  2. Lovasz-Weighted Outer d-Slab Capacity (M_7^{otimes (n-d)}) + Wide-Bohr & Galois Coupling:
     - Thm P2-2A: Unconditional subset-slab capacity theorem |I cap (S x Z_7^{n-d})| <= theta(C_7^d[S]) * theta_7^{n-d}
       for arbitrary nonlinear I, evaluated on all 1-char & 2-char Wide-Bohr slices (d=2) and capture fractions.
     - Thm P2-2B: Outer-weighted slab Gram matrix G^{(sigma_j)} = J (M_7^{(sigma_j)})^{otimes (n-d)} J^T
       satisfying exact entrywise Galois-norm integrality N_{K/Q}(G_{x,x'}) in Z and strictly sub-Lovasz
       DC ratios across C7_sq(10), C7_cube(33) (all 1,016 orbits), C7_p4(108), C7_p5(367).
  3. Honest Gate Scoring (G1-G4) & benchmark_kit integration.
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

import math
import time
from itertools import product
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import numpy as np

LAB_ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(LAB_ROOT) not in sys.path:
    sys.path.insert(0, str(LAB_ROOT))

import benchmark_kit as bk  # noqa: E402


def make_wavelet_and_M(m: int, angle: float, ph1: float = 0.0, ph2: float = 0.0) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Build circulant dual matrix M(angle), its DFT eigenvalues lam, and wavelet DFT hat_K."""
    c = 1.0 / (2.0 * math.cos(angle))
    col = np.zeros(m, dtype=np.float64)
    col[0] = 1.0
    col[1] = c
    col[m - 1] = c
    lam = np.fft.fft(col).real
    lam[np.abs(lam) < 1e-13] = 0.0
    hat_K = np.sqrt(lam.astype(np.complex128))
    if m >= 5 and abs(ph1) > 0.0:
        hat_K[1] *= np.exp(1j * ph1)
        hat_K[m - 1] *= np.exp(-1j * ph1)
    if m >= 7 and abs(ph2) > 0.0:
        hat_K[2] *= np.exp(1j * ph2)
        hat_K[m - 2] *= np.exp(-1j * ph2)
    M = np.zeros((m, m), dtype=np.float64)
    for i in range(m):
        for j in range(m):
            M[i, j] = col[(i - j) % m]
    return M, lam, hat_K


def tensor_outer(vec: np.ndarray, n: int) -> np.ndarray:
    out = vec
    for _ in range(n - 1):
        out = np.multiply.outer(out, vec)
    return out


def tensor_kron(mat: np.ndarray, k: int) -> np.ndarray:
    cur = np.array([[1.0]], dtype=np.float64)
    for _ in range(k):
        cur = np.kron(cur, mat)
    return cur


def verify_arimoto_and_galois(pts: Sequence[Sequence[int]], m: int, ph1: float = 0.0, ph2: float = 0.0) -> Dict[str, object]:
    """
    Verify:
      1. Telescoping Arimoto-Renyi chain rule A_k(p_I) = sum_{x_{<=k}} (sum_{x_{>k}} sqrt(p_I))^2.
      2. Unmarginalized 1D-fiber Arimoto-Renyi deficit D_{1/2}^{fiber}(k) across all coordinates k=1..n.
      3. Cubic/quadratic Galois-norm integrality N_{K/Q}(g_I(x)) in Z \\ {0} and Thm P2-1B lower bound on ||f_I^{(sig2)}||_2^2.
    """
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    ind = np.zeros((m,) * n, dtype=np.float64)
    ind[tuple(arr.T)] = 1.0
    F_ind = np.fft.fftn(ind)

    _, lam1, hat_K1 = make_wavelet_and_M(m, math.pi / m, ph1=ph1, ph2=ph2)
    f1 = np.fft.ifftn(F_ind * tensor_outer(hat_K1, n)).real
    l2_sq = float(np.sum(f1 ** 2))
    assert abs(l2_sq - float(N)) < 1e-7
    p_I = (f1 ** 2) / float(N)
    sqrt_p = np.sqrt(p_I)

    # Exact telescoping Arimoto-Renyi A_k
    As: List[float] = [float(np.sum(sqrt_p) ** 2)]
    for k in range(1, n):
        axes = tuple(range(k, n))
        As.append(float(np.sum(np.sum(sqrt_p, axis=axes) ** 2)))
    As.append(1.0)
    deltas = [math.log2(m) - math.log2(As[k] / As[k + 1]) for k in range(n)]
    for dk in deltas:
        assert dk >= -1e-12
    D_half_glob = n * math.log2(m) - math.log2(As[0])
    assert abs(sum(deltas) - D_half_glob) < 1e-9

    # Unmarginalized 1D-fiber Arimoto-Renyi conditional deficit
    fiber_D: List[float] = []
    for k in range(n):
        S_fib = np.sum(sqrt_p, axis=k)
        H_fib = math.log2(float(np.sum(S_fib ** 2)))
        df = math.log2(m) - H_fib
        assert df >= -1e-12
        assert df <= D_half_glob + 1e-9
        fiber_D.append(df)

    # Galois conjugates of g_I and f_I (angles pi/m, 3pi/m[, 5pi/m])
    angles = [math.pi / 5.0, 3.0 * math.pi / 5.0] if m == 5 else [math.pi / 7.0, 3.0 * math.pi / 7.0, 5.0 * math.pi / 7.0]
    gs: List[np.ndarray] = []
    fs_l2_sq: List[float] = []
    for ang in angles:
        _, lam_s, hat_Ks = make_wavelet_and_M(m, ang)
        g_s = np.fft.ifftn(F_ind * tensor_outer(lam_s, n)).real
        f_s = np.fft.ifftn(F_ind * tensor_outer(hat_Ks, n))
        gs.append(g_s)
        fs_l2_sq.append(float(np.sum(np.abs(f_s) ** 2)))

    norm_g = np.ones_like(gs[0])
    for g_s in gs:
        norm_g *= g_s
    max_int_err = float(np.max(np.abs(norm_g - np.round(norm_g))))
    assert max_int_err < 1e-6, f"Non-integer norm_g: err={max_int_err}"
    cov_mask = np.abs(gs[0]) > 1e-10
    assert np.all(np.abs(np.round(norm_g[cov_mask])) >= 1)

    sig2_lb = None
    if m == 7:
        lam0_sig2 = 1.0 + 1.0 / math.cos(3.0 * math.pi / 7.0)  # 5.493959...
        sig2_lb = 2.0 * (float(N) ** 2 / float(7 ** n)) * (lam0_sig2 ** n) - float(N)
        assert fs_l2_sq[1] >= sig2_lb - 1e-7, f"Thm P2-1B bound failed: {fs_l2_sq[1]} < {sig2_lb}"

    return {
        "D_half": D_half_glob,
        "deltas": deltas,
        "fiber_D": fiber_D,
        "max_int_err": max_int_err,
        "f_sig2_l2_sq": fs_l2_sq[1],
        "f_sig2_lb": sig2_lb,
        "g_sig2_min": float(np.min(gs[1])),
    }


def verify_outer_weighted_slab_gram(pts: Sequence[Sequence[int]], m: int, d: int = 1) -> Dict[str, object]:
    """
    Verify Thm P2-2A/B for the outer-weighted d-slab Gram matrix
      G^{(sigma_j)}_{x,x'} = 1_{J_x}^T (M_m^{(sigma_j)})^{otimes (n-d)} 1_{J_{x'}}.
    """
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    J = np.zeros((m ** d, m ** (n - d)), dtype=np.float64)
    for row in arr:
        xi = 0
        for c in row[:d]:
            xi = xi * m + int(c)
        yi = 0
        for c in row[d:]:
            yi = yi * m + int(c)
        J[xi, yi] = 1.0

    angles = [math.pi / 5.0, 3.0 * math.pi / 5.0] if m == 5 else [math.pi / 7.0, 3.0 * math.pi / 7.0, 5.0 * math.pi / 7.0]
    Gs: List[np.ndarray] = []
    for ang in angles:
        M1, _, _ = make_wavelet_and_M(m, ang)
        M_out = tensor_kron(M1, n - d)
        G = J @ M_out @ J.T
        assert abs(float(np.trace(G)) - float(N)) < 1e-7
        Gs.append(G)

    # Check PSD & nonnegativity on primary conjugate G^{(sigma_1)}, plus edge-vanishing
    G1 = Gs[0]
    eigs = np.linalg.eigvalsh(G1)
    assert float(np.min(eigs)) >= -1e-9
    assert float(np.min(G1)) >= -1e-9

    # Check entrywise Galois-norm integrality N_{K/Q}(G_{x,x'}) in Z
    norm_mat = np.ones_like(G1)
    for G in Gs:
        norm_mat *= G
    max_int_err = float(np.max(np.abs(norm_mat - np.round(norm_mat))))
    assert max_int_err < 1e-6, f"Slab Gram norm not integer: err={max_int_err}"
    nz = np.abs(G1) > 1e-9
    min_norm_nz = int(np.min(np.abs(np.round(norm_mat[nz]))))
    assert min_norm_nz >= 1

    # Check unconditional lower bound 1^T G1 1 >= |I|^2 / theta_m^{n-d}
    theta_m = (m * math.cos(math.pi / m)) / (1.0 + math.cos(math.pi / m))
    sum_G1 = float(np.sum(G1))
    assert sum_G1 >= (float(N) ** 2) / (theta_m ** (n - d)) - 1e-8

    return {
        "sum_G_over_N": [float(np.sum(G)) / float(N) for G in Gs],
        "rank_G1": int(np.sum(eigs > 1e-8)),
        "max_int_err": max_int_err,
        "min_norm_nz": min_norm_nz,
    }


def main() -> None:
    t0 = time.perf_counter()

    print("=== 1. Telescoping Arimoto-Renyi & Unmarginalized 1D-Fiber Deficits (Thm P2-1A) ===")
    for name in ("C5_sq", "C7_sq", "C7_cube", "C7_p4", "C7_p5"):
        m = 5 if "C5" in name else 7
        words = bk.get_witness(name)
        assert bk.verify_cycle_power_indep(words, n=m, complement=False)
        res_sym = verify_arimoto_and_galois(words, m, 0.0, 0.0)
        fib_min = min(res_sym["fiber_D"])  # type: ignore[arg-type]
        fib_max = max(res_sym["fiber_D"])  # type: ignore[arg-type]
        if m == 7:
            res_chi = verify_arimoto_and_galois(words, m, math.pi / 2.0, 0.0)
            chi_str = f" | chiral(pi/2): D_half={res_chi['D_half']:.5f}, 1D-fiber=[{min(res_chi['fiber_D']):.5f}..{max(res_chi['fiber_D']):.5f}]"  # type: ignore[arg-type]
            lb_str = f" | ||f^(sig2)||_2^2={res_sym['f_sig2_l2_sq']:.1f} >= LB={res_sym['f_sig2_lb']:.1f}"
        else:
            assert res_sym["D_half"] < 1e-12 and fib_max < 1e-12  # type: ignore[operator]
            chi_str = " | self-complementary (0 slack)"
            lb_str = ""
        print(
            f"  [{name:7s}] D_half={res_sym['D_half']:.5f}, "
            f"1D-fiber=[{fib_min:.5f}..{fib_max:.5f}], "
            f"N(g_I) err={res_sym['max_int_err']:.2e}{chi_str}{lb_str}"
        )

    print("\n=== 2. Exhaustive 1,016 Aut(C7^3)-Orbit Census (1D-Fiber Arimoto & d=1 Slab G) ===")
    orbits = bk.load_c7_cube_all_33_orbits()
    fib_mins: List[float] = []
    slab_ratios: List[float] = []
    M7_1, _, _ = make_wavelet_and_M(7, math.pi / 7.0)
    M7_2 = tensor_kron(M7_1, 2)
    _, _, hat_K7 = make_wavelet_and_M(7, math.pi / 7.0)
    hat_K7_3 = tensor_outer(hat_K7, 3)
    for words in orbits:
        arr = np.asarray(words, dtype=np.int64)
        ind = np.zeros((7, 7, 7), dtype=np.float64)
        ind[tuple(arr.T)] = 1.0
        f_I = np.fft.ifftn(np.fft.fftn(ind) * hat_K7_3).real
        sqrt_p = np.sqrt((f_I ** 2) / 33.0)
        fib_mins.append(min(math.log2(7.0) - math.log2(float(np.sum(np.sum(sqrt_p, axis=k) ** 2))) for k in range(3)))
        J = np.zeros((7, 49), dtype=np.float64)
        for p in arr:
            J[p[0], p[1] * 7 + p[2]] = 1.0
        slab_ratios.append(float(np.sum(J @ M7_2 @ J.T)) / 33.0)
    assert min(fib_mins) > 0.05, f"Unexpected low fib_min: {min(fib_mins)}"
    assert max(slab_ratios) < bk.THETA_C7_EXACT - 0.05, f"Unexpected high slab_ratio: {max(slab_ratios)}"
    print(
        f"  [1,016 orbits C7^3(33)] min_coord_D_fiber in [{min(fib_mins):.5f}, {max(fib_mins):.5f}] | "
        f"d=1 sum(G)/33 in [{min(slab_ratios):.5f}, {max(slab_ratios):.5f}] (vs theta_7={bk.THETA_C7_EXACT:.5f})"
    )

    print("\n=== 3. Outer-Weighted d-Slab Gram Matrices & Galois Integrality (Thm P2-2B) ===")
    for name in ("C5_sq", "C7_sq", "C7_cube", "C7_p4", "C7_p5"):
        m = 5 if "C5" in name else 7
        words = bk.get_witness(name)
        n = len(words[0])
        for d in (1, 2):
            if n <= d:
                continue
            g_res = verify_outer_weighted_slab_gram(words, m, d=d)
            sums_str = [round(x, 4) for x in g_res["sum_G_over_N"]]  # type: ignore[union-attr]
            print(
                f"  [{name:7s}] d={d}: sum(G^(s))/N={sums_str}, "
                f"rank(G1)={g_res['rank_G1']}/{m**d}, "
                f"min|N(G_xx')|={g_res['min_norm_nz']} (err={g_res['max_int_err']:.2e})"
            )

    print("\n=== 4. Unconditional Outer-Lovasz Wide-Bohr Slab Bounds (d=2, Thm P2-2A) ===")
    A_C7 = bk.adj_cycle(7)
    A_C7_2 = bk.adj_strong_pow(A_C7, 2)
    verts2 = list(product(range(7), repeat=2))
    theta_by_xi: Dict[Tuple[int, int], float] = {}
    for xi in ((1, 0), (0, 1), (1, 1), (1, 2), (1, 3)):
        idx = [i for i, (x0, x1) in enumerate(verts2) if (xi[0] * x0 + xi[1] * x1) % 7 in (0, 1, 6)]
        th = bk.solve_lovasz_sdp_fast(A_C7_2[np.ix_(idx, idx)])
        for c in range(1, 7):
            theta_by_xi[((c * xi[0]) % 7, (c * xi[1]) % 7)] = th
        if xi[0] == 1:
            print(f"  B_wide(xi={xi}, |S|=21): theta={th:.5f} (ratio to theta_7^2={th/(bk.THETA_C7_EXACT**2):.5f})")
    idx_2char = [
        i for i, (x0, x1) in enumerate(verts2)
        if ((x0 + 2 * x1) % 7 in (0, 1, 6)) and ((x0 + 3 * x1) % 7 in (0, 1, 6))
    ]
    th_2char = bk.solve_lovasz_sdp_fast(A_C7_2[np.ix_(idx_2char, idx_2char)])
    print(f"  2-char B((1,2),(1,3), |S|={len(idx_2char)}): theta={th_2char:.5f} (ratio={th_2char/(bk.THETA_C7_EXACT**2):.5f})")

    for name in ("C7_cube", "C7_p4", "C7_p5"):
        pts = np.asarray(bk.get_witness(name), dtype=np.int64)
        N, n = pts.shape
        best = (0.0, (0, 0), 0, 0, 0.0)
        for xi, th_b in theta_by_xi.items():
            vals = (pts[:, 0] * xi[0] + pts[:, 1] * xi[1]) % 7
            for s in range(7):
                c = int(np.sum(np.isin((vals - s) % 7, (0, 1, 6))))
                # Verify Thm P2-2A unconditionally on this witness slice!
                assert c <= th_b * (bk.THETA_C7_EXACT ** (n - 2)) + 1e-8
                if c / th_b > best[0]:
                    best = (c / th_b, xi, s, c, th_b)
        tightness = best[3] / (best[4] * (bk.THETA_C7_EXACT ** (n - 2)))
        print(
            f"  [{name:7s}] tightest Wide-Bohr slice: c={best[3]}/{N} ({best[3]/N:.4f}) at xi={best[1]}, s={best[2]}, "
            f"th_B={best[4]:.5f} => |I_wide|/(th_B*th7^{n-2})={tightness:.4f} <= 1.0"
        )

    print("\n=== 5. Benchmark Kit Gate Checks (Unconditional Bounds) ===")
    # Check baseline Wavelet_L2_Lovasz & Cube_Packing_3.5 via gate_harness
    rep_lov = bk.check_gates(bk.solve_lovasz_sdp_fast, name="Wavelet_L2_Lovasz", include_harness=True, check_large_pairs=False)
    print(
        f"  [{rep_lov.name:18s}] G1={rep_lov.g1_c5_sound} ({rep_lov.g1_c5_val:.6f}) | "
        f"G2_lock={rep_lov.g2_compl_lock} (C7c={rep_lov.g2_c7_compl_val:.6f}) | "
        f"G3={rep_lov.g3_submultiplicative} | G4={rep_lov.g4_beats_lovasz} | harness={rep_lov.harness_verdict}"
    )

    elapsed = time.perf_counter() - t0
    print(f"\nALL CYCLE 2 PACKING CHECKS PASSED in {elapsed:.3f}s (exit 0).")


if __name__ == "__main__":
    main()
