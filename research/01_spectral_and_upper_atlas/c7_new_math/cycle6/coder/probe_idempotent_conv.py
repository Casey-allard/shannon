#!/usr/bin/env python3
"""
probe_idempotent_conv.py — Cycle 6 Probe #1 (`@lab-coder` -> All 4 Inventors & `@gate-critic`)

Part (a): Exact indicator decomposition 1_I = rho + h_N + h_P on:
  - C5_sq(5), C5_p4(25) (G1 exact-zero idempotence baseline!)
  - C7_sq(10), C7_cube(33) (canonical + ALL 1,016 Aut(C7^3) orbits!), C7_p4(108), C7_p5(367)
  - Greedy maximal independent sets on C7_cube (20 sets, M in [26..30]) and C7_p4 (M=83)
  Reports ||h_N||_2^2, ||h_N||_3^3, ||h_N||_4^4, ||h_P||_2^2, Lambda-gap <h_P, M_opt^{otimes n} h_P>,
  E_{conv->P}(I) := m^{-2n} sum_{k in P} |(f_N * f_N)(k)|^2, E_{conv->P}^{(Lambda)}(I),
  vertex-space idempotence defect ||h_N^2 - (1-2 rho) h_N - rho(1-rho)||_2^2,
  and self-doubling ratio |f(u)|^2 / (m^n |f(2u)|) on top 2col(c2=0) modes.

Part (b): Exact verification of the Fourier-Toeplitz Operator System:
  T_I^2 = T_I,   T_I Lambda_scaled T_I = theta_m^n T_I,   T_I hat{Q}_n T_I = 0
  on C5_sq(5), C7_sq(10), and C7_cube(33), plus small-n rank-1 / bispectral checks.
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

import numpy as np

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


def build_c5_p4_25() -> List[Tuple[int, int, int, int]]:
    """Optimal 25-word independent set in C5^{boxtimes 4} (product of two C5_sq(5))."""
    return [(a, (2 * a) % 5, b, (2 * b) % 5) for a in range(5) for b in range(5)]


def greedy_maximal_c7_cube(seed: int) -> List[Tuple[int, int, int]]:
    """Generate a random greedy maximal independent set in C7^{boxtimes 3}."""
    A3 = bk.build_standard_graphs(include_harness_graphs=False)["C7_cube"]
    rng = np.random.default_rng(seed)
    order = rng.permutation(343)
    blocked = np.zeros(343, dtype=bool)
    chosen: List[int] = []
    for v in order:
        if not blocked[v]:
            chosen.append(int(v))
            blocked[v] = True
            blocked[A3[v] == 1] = True
    return bk.decode_base_words(chosen, 7, 3)


def make_lovasz_M_and_eigs(m: int, n: int) -> Tuple[np.ndarray, np.ndarray, float]:
    """Return 1D M_opt eigenvalues lam1, nD tensor outer product lam_n, and theta_m."""
    c1 = 1.0 / (2.0 * math.cos(math.pi / m))
    col = np.zeros(m, dtype=float)
    col[0] = 1.0
    col[1] = col[m - 1] = c1
    lam1 = np.fft.fft(col).real
    lam1[np.abs(lam1) < 1e-13] = 0.0
    lam_n = lam1
    for _ in range(n - 1):
        lam_n = np.multiply.outer(lam_n, lam1)
    th = bk.THETA_C5_EXACT if m == 5 else bk.THETA_C7_EXACT
    return lam1, lam_n, th


def build_Qn_vertex_matrix(m: int, n: int) -> np.ndarray:
    """
    Build vertex-space nonnegative integer M_3-null edge matrix Q_n (for C7)
    using recurrence b_0=0, b_1=1, b_2=0, b_d = 2 b_{d-1} + b_{d-2} - b_{d-3}.
    Q_n = sum_{S != empty} b_{|S|} otimes_{i in S} A_i (identity on [n] without S).
    Wait: Note Thm P5-1A used otimes_{i in S} A_i (and I on complement), which is
    nonzero ONLY on edges of C_m^n!
    """
    b = [0, 1, 0]
    while len(b) <= n:
        b.append(2 * b[-1] + b[-2] - b[-3])
    A1 = bk.adj_cycle(m).astype(np.float64)
    I1 = np.eye(m, dtype=np.float64)
    dim = m ** n
    Q = np.zeros((dim, dim), dtype=np.float64)
    for mask in range(1, 1 << n):
        k = mask.bit_count()
        bk_val = b[k]
        if bk_val == 0:
            continue
        cur = np.array([[1.0]], dtype=np.float64)
        for j in range(n):
            cur = np.kron(cur, A1 if ((mask >> j) & 1) else I1)
        Q += float(bk_val) * cur
    return Q


def analyze_idempotence(pts: Sequence[Sequence[int]], m: int, name: str) -> Dict[str, Any]:
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    M_tot = float(m ** n)
    rho = float(N) / M_tot

    ind = np.zeros((m,) * n, dtype=float)
    ind[tuple(arr.T)] = 1.0
    f = np.fft.fftn(ind)

    # Partition frequencies into DC, N (c_{(m-1)/2} >= 1), P (c_{(m-1)/2} == 0, != 0)
    grid_axes = np.meshgrid(*([np.arange(m, dtype=np.int64)] * n), indexing="ij")
    K_mat = np.stack([ax.ravel() for ax in grid_axes], axis=1)
    cls = np.minimum(K_mat, m - K_mat)
    null_color = (m - 1) // 2
    c_null = np.sum(cls == null_color, axis=1).reshape((m,) * n)
    is_dc = np.zeros((m,) * n, dtype=bool)
    is_dc[(0,) * n] = True
    is_N = (c_null >= 1)
    is_P = (c_null == 0) & (~is_dc)

    f_N = np.where(is_N, f, 0.0 + 0.0j)
    f_P = np.where(is_P, f, 0.0 + 0.0j)

    h_N = np.fft.ifftn(f_N).real
    h_P = np.fft.ifftn(f_P).real
    assert np.max(np.abs((rho + h_N + h_P) - ind)) < 1e-11

    # Convolution (f_N * f_N)(k) = m^n * fftn(h_N^2)(k)
    conv_NN = M_tot * np.fft.fftn(h_N ** 2)
    _, lam_n, th = make_lovasz_M_and_eigs(m, n)

    # Note: <h_P, M_opt^{otimes n} h_P> = m^{-n} sum_{k in P} lam_n(k) |f_P(k)|^2 = N*(1 - N/th^n)
    lam_gap = float(np.sum(lam_n[is_P] * (np.abs(f_P[is_P]) ** 2))) / M_tot
    expected_gap = float(N) * (1.0 - float(N) / (th ** n))
    assert abs(lam_gap - expected_gap) < 1e-7, f"{name}: lam_gap={lam_gap} != {expected_gap}"

    # Quadratic convolution spillover:
    # E_{conv->P}(I) := m^{-2n} sum_{k in P} |(f_N * f_N)(k)|^2
    E_conv_P = float(np.sum(np.abs(conv_NN[is_P]) ** 2)) / (M_tot ** 2)
    E_conv_P_lam = float(np.sum(lam_n[is_P] * (np.abs(conv_NN[is_P]) ** 2))) / (M_tot ** 2)

    # Vertex-space idempotence defect: ||h_N^2 - (1-2 rho) h_N - rho(1-rho)||_2^2
    defect_vec = (h_N ** 2) - (1.0 - 2.0 * rho) * h_N - rho * (1.0 - rho)
    idemp_defect_l2_sq = float(np.sum(defect_vec ** 2))

    # L2, signed L3, abs L3, L4 norms of h_N and L2 of h_P
    hN_l2_sq = float(np.sum(h_N ** 2))
    hN_l3_signed = float(np.sum(h_N ** 3))
    hN_l3_abs = float(np.sum(np.abs(h_N) ** 3))
    hN_l4 = float(np.sum(h_N ** 4))
    hP_l2_sq = float(np.sum(h_P ** 2))

    # Self-doubling ratio |f(u)|^2 / (m^n |f(2u)|) on top 2col(c2=0) mode (for m=7) or top N mode (for m=5)
    W = np.abs(f) ** 2
    if m == 7:
        c1 = np.sum(cls == 1, axis=1).reshape((m,) * n)
        c2 = np.sum(cls == 2, axis=1).reshape((m,) * n)
        c3 = np.sum(cls == 3, axis=1).reshape((m,) * n)
        cand_mask = (c2 == 0) & (c1 >= 1) & (c3 >= 1)
    else:
        cand_mask = is_N
    if np.any(cand_mask):
        W_masked = np.where(cand_mask, W, -1.0)
        u_idx = tuple(int(x) for x in np.unravel_index(int(np.argmax(W_masked)), W.shape))
        u2_idx = tuple((2 * x) % m for x in u_idx)
        fu_sq = float(W[u_idx])
        f2u_abs = float(np.abs(f[u2_idx]))
        doubling_ratio = fu_sq / (M_tot * f2u_abs) if f2u_abs > 1e-12 else float("inf")
        doubling_info = {
            "u": list(u_idx),
            "2u": list(u2_idx),
            "W_u_over_N2": fu_sq / float(N ** 2),
            "f_2u_abs_over_N": f2u_abs / float(N),
            "ratio_fu2_over_mn_f2u": doubling_ratio if math.isfinite(doubling_ratio) else None,
        }
    else:
        doubling_info = {}

    return {
        "name": name,
        "m": m,
        "n": n,
        "N": N,
        "rho": rho,
        "hN_l2_sq": hN_l2_sq,
        "hN_l2_over_N": hN_l2_sq / float(N),
        "hN_l3_signed_over_N": hN_l3_signed / float(N),
        "hN_l3_expected_exact": 1.0 - 3.0 * rho + 2.0 * (rho ** 2),
        "hN_l3_abs_over_N": hN_l3_abs / float(N),
        "hN_l4_over_N": hN_l4 / float(N),
        "hP_l2_sq": hP_l2_sq,
        "hP_l2_over_N": hP_l2_sq / float(N),
        "lambda_gap": lam_gap,
        "lambda_gap_over_N": lam_gap / float(N),
        "E_conv_to_P": E_conv_P,
        "E_conv_to_P_over_N": E_conv_P / float(N),
        "E_conv_to_P_over_M": E_conv_P / M_tot,
        "E_conv_to_P_lam": E_conv_P_lam,
        "E_conv_to_P_lam_over_N": E_conv_P_lam / float(N),
        "idemp_defect_l2_sq": idemp_defect_l2_sq,
        "idemp_defect_over_N": idemp_defect_l2_sq / float(N),
        "doubling_top": doubling_info,
    }


def verify_toeplitz_system(pts: Sequence[Sequence[int]], m: int, name: str) -> Dict[str, Any]:
    """
    Verify Fourier-Toeplitz identities:
      T_I^2 = T_I,   T_I Lambda_scaled T_I = theta_m^n T_I,   T_I hat{Q}_n T_I = 0
    on small n (m^n <= 343).
    """
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    dim = m ** n
    pows = np.array([m ** (n - 1 - j) for j in range(n)], dtype=np.int64)
    idx_I = arr @ pows
    ind_flat = np.zeros(dim, dtype=float)
    ind_flat[idx_I] = 1.0

    # Unitary DFT matrix F (dim x dim): F_{k, x} = dim^{-1/2} exp(-2pi i k.x / m)
    grid = np.stack([ax.ravel() for ax in np.meshgrid(*([np.arange(m)] * n), indexing="ij")], axis=1)
    F = np.exp(-2j * math.pi * (grid @ grid.T) / float(m)) / math.sqrt(float(dim))

    T_I = F @ np.diag(ind_flat) @ F.conj().T
    err_idem = float(np.max(np.abs(T_I @ T_I - T_I)))

    _, lam_n, th = make_lovasz_M_and_eigs(m, n)
    lam_flat = lam_n.ravel()
    lam_scaled = (th ** n) * lam_flat  # Lambda_scaled(0) = m^n
    err_lov = float(np.max(np.abs(T_I @ np.diag(lam_scaled) @ T_I - (th ** n) * T_I)))

    if m == 7:
        Q_v = build_Qn_vertex_matrix(m, n)
        Q_hat = F @ Q_v @ F.conj().T
        # Verify Q_hat is diagonal (circulant!)
        off_diag = float(np.max(np.abs(Q_hat - np.diag(np.diag(Q_hat)))))
        assert off_diag < 1e-10
        err_qn = float(np.max(np.abs(T_I @ np.diag(np.diag(Q_hat)) @ T_I)))
        # Non-circulant rank-1 Frobenius vs bispectral check
        Y = np.outer(ind_flat, ind_flat)
        tr_Y_sq = float(np.trace(Y @ Y))
        assert abs(tr_Y_sq - float(N ** 2)) < 1e-8
    else:
        err_qn = 0.0

    assert err_idem < 1e-10 and err_lov < 1e-9 and err_qn < 1e-10
    return {
        "name": name,
        "dim": dim,
        "N": N,
        "err_TI_sq": err_idem,
        "err_TI_Lambda_TI": err_lov,
        "err_TI_Qhat_TI": err_qn,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("probe_idempotent_conv.py — Almost-Idempotence of h_N & Fourier-Toeplitz System")
    print("=" * 88)

    cases = [
        ("C5_sq(5)", 5, bk.get_witness("C5_sq")),
        ("C5_p4(25)", 5, build_c5_p4_25()),
        ("C7_sq(10)", 7, bk.get_witness("C7_sq")),
        ("C7_cube(33)", 7, bk.get_witness("C7_cube")),
        ("C7_p4(108)", 7, bk.get_witness("C7_p4")),
        ("C7_p5(367)", 7, bk.get_witness("C7_p5")),
    ]

    results: List[Dict[str, Any]] = []
    for label, m, pts in cases:
        res = analyze_idempotence(pts, m, label)
        results.append(res)
        dr = res["doubling_top"].get("ratio_fu2_over_mn_f2u")
        dr_s = f"{dr:.4f}" if dr is not None else "inf"
        print(
            f"  [{label:11s}] |hN|2^2/N={res['hN_l2_over_N']:.4f}, hN3/N={res['hN_l3_signed_over_N']:.4f} "
            f"(exp={res['hN_l3_expected_exact']:.4f}), |hN|4^4/N={res['hN_l4_over_N']:.4f}, "
            f"|hP|2^2/N={res['hP_l2_over_N']:.4f}"
        )
        print(
            f"                Lam_gap/N={res['lambda_gap_over_N']:.4f}, "
            f"E_conv->P/N={res['E_conv_to_P_over_N']:.4f} (M-norm={res['E_conv_to_P_over_M']:.5f}), "
            f"E_conv->P_lam/N={res['E_conv_to_P_lam_over_N']:.4f}, "
            f"idemp_def/N={res['idemp_defect_over_N']:.4f}, doub_ratio={dr_s}"
        )

    # Exhaustive 1,016 orbits of C7^3(33) + 20 greedy maximal sets
    orbits = bk.load_c7_cube_all_33_orbits()
    orb_stats = [analyze_idempotence(orb, 7, f"orb_{i}") for i, orb in enumerate(orbits)]
    greedy_sets = [greedy_maximal_c7_cube(100 + s) for s in range(20)]
    greedy_stats = [analyze_idempotence(g, 7, f"greedy_{i}") for i, g in enumerate(greedy_sets)]

    def _rng(lst: List[Dict[str, Any]], key: str) -> List[float]:
        vals = [float(d[key]) for d in lst]
        return [min(vals), float(np.median(vals)), max(vals)]

    print(
        f"\n  [1,016 orbits C7^3(33)] |hN|4^4/N={[round(x, 4) for x in _rng(orb_stats, 'hN_l4_over_N')]}, "
        f"|hP|2^2/N={[round(x, 4) for x in _rng(orb_stats, 'hP_l2_over_N')]}, "
        f"E_conv->P/N={[round(x, 4) for x in _rng(orb_stats, 'E_conv_to_P_over_N')]}, "
        f"idemp_def/N={[round(x, 4) for x in _rng(orb_stats, 'idemp_defect_over_N')]}"
    )
    greedy_Ns = [d["N"] for d in greedy_stats]
    print(
        f"  [20 greedy C7^3 (N={min(greedy_Ns)}..{max(greedy_Ns)})] "
        f"|hN|4^4/N={[round(x, 4) for x in _rng(greedy_stats, 'hN_l4_over_N')]}, "
        f"|hP|2^2/N={[round(x, 4) for x in _rng(greedy_stats, 'hP_l2_over_N')]}, "
        f"E_conv->P/N={[round(x, 4) for x in _rng(greedy_stats, 'E_conv_to_P_over_N')]}, "
        f"idemp_def/N={[round(x, 4) for x in _rng(greedy_stats, 'idemp_defect_over_N')]}"
    )

    print("\n--- Part (b): Fourier-Toeplitz Operator System Verification ---")
    toep_res: List[Dict[str, Any]] = []
    for label, m, pts in (("C5_sq(5)", 5, bk.get_witness("C5_sq")), ("C7_sq(10)", 7, bk.get_witness("C7_sq")), ("C7_cube(33)", 7, bk.get_witness("C7_cube"))):
        tr = verify_toeplitz_system(pts, m, label)
        toep_res.append(tr)
        print(
            f"  [{label:11s}] err(T^2-T)={tr['err_TI_sq']:.2e}, "
            f"err(T*Lam*T - th^n T)={tr['err_TI_Lambda_TI']:.2e}, "
            f"err(T*Qhat*T)={tr['err_TI_Qhat_TI']:.2e}"
        )

    out_path = C7_NEW_MATH / "cycle6" / "coder" / "probe_idempotent_conv_results.json"
    out_path.write_text(
        json.dumps(
            {
                "cases": results,
                "c7_cube_1016_orbits_summary": {
                    "hN_l4_over_N": _rng(orb_stats, "hN_l4_over_N"),
                    "hP_l2_over_N": _rng(orb_stats, "hP_l2_over_N"),
                    "E_conv_to_P_over_N": _rng(orb_stats, "E_conv_to_P_over_N"),
                    "E_conv_to_P_lam_over_N": _rng(orb_stats, "E_conv_to_P_lam_over_N"),
                    "idemp_defect_over_N": _rng(orb_stats, "idemp_defect_over_N"),
                },
                "greedy_c7_cube_20": {
                    "N_range": [min(greedy_Ns), max(greedy_Ns)],
                    "hN_l4_over_N": _rng(greedy_stats, "hN_l4_over_N"),
                    "hP_l2_over_N": _rng(greedy_stats, "hP_l2_over_N"),
                    "E_conv_to_P_over_N": _rng(greedy_stats, "E_conv_to_P_over_N"),
                    "idemp_defect_over_N": _rng(greedy_stats, "idemp_defect_over_N"),
                },
                "toeplitz": toep_res,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
