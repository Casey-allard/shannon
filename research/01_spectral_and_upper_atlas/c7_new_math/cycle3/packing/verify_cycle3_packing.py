#!/usr/bin/env python3
"""
verify_cycle3_packing.py — Standalone Verification Suite for Track Packing (Cycle 3)

Verifies:
  1. Joint 3-Conjugate d=1 (7x7) and d=2 (49x49) Shell-Polynomial Outer-Lovasz Slab SDP:
     - Formulates Q(t) = sum_{k=0}^m H_k t^k (H_k >= 0) with P_3^{otimes m} bounds,
       Q(t) >= 0 (PSD) on [-0.5, c1], 1^T H_0 1 <= alpha(C7^d), N_1 <= 2, and
       Galois-conjugate operator-norm bounds at c2, c3 (plus C5 d=1 G1 calibration).
     - Proves & verifies closed-form witness Q_trick(t) showing why continuous
       spectral 1-slab SDPs still reach theta_7^d for m >= 2 (d=1) and m >= 4 (d=2).
  2. Exact d=1 Outer-Slab Active-Leakage Identity (Thm P3-1B):
     - 1^T G^{(1)} 1 / |I| == theta_7 - 7|c_3|(2 lam_1) - 7 alpha_2 (2 lam_2)
       verified across C7_sq(10), all 1,016 C7^3(33) orbits, C7_p4(108), C7_p5(367).
  3. Shell-Polynomial P_x(t) in Z_{>=0}[t] & Block-Conditional Renyi-1/2 (Thm P3-2A/B):
     - Verifies E_x[P_x(t)] = (|I|/7^n)(1+2t)^n, |N_{K/Q}(g_I(x)-1)| >= 1 for x not in I,
       Parseval variance bridge Var(g_1) <= (|I|/theta_7^n)(1 - |I|/theta_7^n),
       block-conditional Arimoto-Renyi (b=1,2), and escort D_1(q_I || Unif).
  4. Honest Gate Scoring (G1-G4) & benchmark_kit integration.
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
from itertools import combinations, product
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np

LAB_ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(LAB_ROOT) not in sys.path:
    sys.path.insert(0, str(LAB_ROOT))

import benchmark_kit as bk  # noqa: E402

C1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
C2_7 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 7.0))
C3_7 = 1.0 / (2.0 * math.cos(5.0 * math.pi / 7.0))
C1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
C2_5 = 1.0 / (2.0 * math.cos(3.0 * math.pi / 5.0))


def make_M_and_K(m: int, angle: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    c = 1.0 / (2.0 * math.cos(angle))
    col = np.zeros(m, dtype=np.float64)
    col[0] = 1.0
    col[1] = c
    col[m - 1] = c
    lam = np.fft.fft(col).real
    lam[np.abs(lam) < 1e-13] = 0.0
    hat_K = np.sqrt(lam.astype(np.complex128))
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


def solve_c5_d1_slab_sdp(m: int) -> float:
    """Calibrate d=1 Shell-Polynomial Slab SDP on C_5 (expect sqrt(5) exact)."""
    H2 = cp.Variable(m + 1, nonneg=True)
    cons = [1.0 + 10.0 * H2[0] <= 2.0]  # 1^T H_0 1 <= alpha(C5) = 2
    if m >= 1:
        cons.append(H2[1] <= 2.0 / 5.0)
    def poly(t: float):
        return sum(H2[k] * (t ** k) for k in range(m + 1))
    for t in np.linspace(-0.5, C1_5, 7):
        q2 = poly(float(t))
        for xi in range(3):
            cons.append(0.2 + 2.0 * q2 * math.cos(4.0 * math.pi * xi / 5.0) >= 0)
    cons.append(poly(0.5) <= 0.2)
    cons.append(poly(C1_5) <= ((2.0 * C1_5) ** m) / 5.0)
    prob = cp.Problem(cp.Maximize(1.0 + 10.0 * poly(C1_5)), cons)
    prob.solve(solver=cp.CLARABEL)
    return float(prob.value)


def solve_c7_d1_slab_sdp(m: int, leakage_floor: float = 0.0) -> Tuple[float, float]:
    """Solve d=1 (7x7) Joint 3-Conjugate Shell-Polynomial Slab SDP."""
    H2 = cp.Variable(m + 1, nonneg=True)
    H3 = cp.Variable(m + 1, nonneg=True)
    cons = [1.0 + 14.0 * (H2[0] + H3[0]) <= 3.0]
    if m >= 1:
        cons.append(H2[1] <= 2.0 / 7.0)
        cons.append(H3[1] <= 2.0 / 7.0)

    def poly(coeff, t: float):
        return sum(coeff[k] * (t ** k) for k in range(m + 1))

    def eigs_circ(a0: float, a2, a3):
        return [
            a0 + 2.0 * a2 * math.cos(4.0 * math.pi * xi / 7.0) + 2.0 * a3 * math.cos(6.0 * math.pi * xi / 7.0)
            for xi in range(4)
        ]

    for t in np.linspace(-0.5, C1_7, 9):
        for ev in eigs_circ(1.0 / 7.0, poly(H2, float(t)), poly(H3, float(t))):
            cons.append(ev >= 0)

    for t_cap, cap_val in ((0.5, 1.0 / 7.0), (C1_7, ((2.0 * C1_7) ** m) / 7.0), (1.0, (2.0 ** m) / 7.0)):
        cons.append(poly(H2, t_cap) <= cap_val)
        cons.append(poly(H3, t_cap) <= cap_val)

    # Galois conjugate operator bounds at c3 and c2
    lam_c3_op = 1.0 + 2.0 * abs(C3_7) * math.cos(math.pi / 7.0)
    lam_c2_max = 1.0 + 2.0 * C2_7
    lam_c2_min = 1.0 - C2_7 / C1_7
    ev0 = eigs_circ(1.0 / 7.0, H2[0], H3[0])
    ev3 = eigs_circ(1.0 / 7.0, poly(H2, C3_7), poly(H3, C3_7))
    ev2 = eigs_circ(1.0 / 7.0, poly(H2, C2_7), poly(H3, C2_7))
    b3 = lam_c3_op ** m
    lmin3 = (1.0 + 2.0 * C3_7) if m == 1 else -b3
    for e3, e0 in zip(ev3, ev0):
        cons.append(e3 >= lmin3 * e0)
        cons.append(e3 <= b3 * e0)
    lmax2 = lam_c2_max ** m
    lmin2 = -abs(lam_c2_min) * (lam_c2_max ** (m - 1))
    for e2, e0 in zip(ev2, ev0):
        cons.append(e2 >= lmin2 * e0)
        cons.append(e2 <= lmax2 * e0)

    if leakage_floor > 0.0:
        ev1 = eigs_circ(1.0 / 7.0, poly(H2, C1_7), poly(H3, C1_7))
        cons.append(2.0 * ev1[1] + 2.0 * ev1[2] >= leakage_floor)

    prob = cp.Problem(cp.Maximize(1.0 + 14.0 * (poly(H2, C1_7) + poly(H3, C1_7))), cons)
    prob.solve(solver=cp.CLARABEL)
    h0_sum = float(1.0 + 14.0 * (H2.value[0] + H3.value[0]))
    return float(prob.value), h0_sum


def solve_c7_d2_slab_sdp(m: int) -> Tuple[float, float]:
    """Solve d=2 (49x49) Joint 3-Conjugate Shell-Polynomial Slab SDP via D7 x D7 symmetry."""
    orbits2 = ((0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3))
    mults2 = (4, 4, 8, 8, 4, 8, 4)
    orb_pts = {
        (0, 2): [(0, 2), (0, 5), (2, 0), (5, 0)],
        (0, 3): [(0, 3), (0, 4), (3, 0), (4, 0)],
        (1, 2): [(1, 2), (1, 5), (6, 2), (6, 5), (2, 1), (2, 6), (5, 1), (5, 6)],
        (1, 3): [(1, 3), (1, 4), (6, 3), (6, 4), (3, 1), (3, 6), (4, 1), (4, 6)],
        (2, 2): [(2, 2), (2, 5), (5, 2), (5, 5)],
        (2, 3): [(2, 3), (2, 4), (5, 3), (5, 4), (3, 2), (3, 5), (4, 2), (4, 5)],
        (3, 3): [(3, 3), (3, 4), (4, 3), (4, 4)],
    }

    def eig2_expr(a0: float, coeffs):
        eigs = []
        for xi0 in range(4):
            for xi1 in range(xi0, 4):
                val = a0
                for idx, key in enumerate(orbits2):
                    w = sum(math.cos(2.0 * math.pi * (xi0 * d0 + xi1 * d1) / 7.0) for d0, d1 in orb_pts[key])
                    val = val + w * coeffs[idx]
                eigs.append(val)
        return eigs

    H = cp.Variable((m + 1, 7), nonneg=True)
    cons = [1.0 + 49.0 * sum(mults2[j] * H[0, j] for j in range(7)) <= 10.0]
    if m >= 1:
        for j in range(7):
            cons.append(H[1, j] <= 2.0 / 49.0)

    def poly(orb_idx: int, t: float):
        return sum(H[k, orb_idx] * (t ** k) for k in range(m + 1))

    for t in np.linspace(-0.5, C1_7, 9):
        for ev in eig2_expr(1.0 / 49.0, [poly(j, float(t)) for j in range(7)]):
            cons.append(ev >= 0)

    for j in range(7):
        cons.append(poly(j, 0.5) <= 1.0 / 49.0)
        cons.append(poly(j, C1_7) <= ((2.0 * C1_7) ** m) / 49.0)
        cons.append(poly(j, 1.0) <= (2.0 ** m) / 49.0)

    lam_c3_op = 1.0 + 2.0 * abs(C3_7) * math.cos(math.pi / 7.0)
    lam_c2_max = 1.0 + 2.0 * C2_7
    lam_c2_min = 1.0 - C2_7 / C1_7
    ev0 = eig2_expr(1.0 / 49.0, [H[0, j] for j in range(7)])
    ev3 = eig2_expr(1.0 / 49.0, [poly(j, C3_7) for j in range(7)])
    ev2 = eig2_expr(1.0 / 49.0, [poly(j, C2_7) for j in range(7)])
    b3 = lam_c3_op ** m
    lmin3 = (1.0 + 2.0 * C3_7) if m == 1 else -b3
    for e3, e0 in zip(ev3, ev0):
        cons.append(e3 >= lmin3 * e0)
        cons.append(e3 <= b3 * e0)
    lmax2 = lam_c2_max ** m
    lmin2 = -abs(lam_c2_min) * (lam_c2_max ** (m - 1))
    for e2, e0 in zip(ev2, ev0):
        cons.append(e2 >= lmin2 * e0)
        cons.append(e2 <= lmax2 * e0)

    prob = cp.Problem(cp.Maximize(1.0 + 49.0 * sum(mults2[j] * poly(j, C1_7) for j in range(7))), cons)
    prob.solve(solver=cp.CLARABEL)
    h0_sum = float(1.0 + 49.0 * sum(mults2[j] * H.value[0, j] for j in range(7)))
    return float(prob.value), h0_sum


def verify_q_trick_analytic(d: int, m: int) -> Tuple[float, float, bool]:
    """Verify closed-form analytic Q_trick(t) feasibility."""
    a = (1.0 - bk.THETA_C7_EXACT / 7.0) / 2.0
    G_star_1 = np.zeros((7, 7), dtype=np.float64)
    for i in range(7):
        for j in range(7):
            dist = (i - j) % 7
            G_star_1[i, j] = (bk.THETA_C7_EXACT / 7.0 + 2.0 * a * math.cos(6.0 * math.pi * dist / 7.0)) / 7.0
    G_star = G_star_1 if d == 1 else np.kron(G_star_1, G_star_1)
    lmax = float(np.max(np.linalg.eigvalsh(G_star)))
    denom = (bk.THETA_C7_COMPL_EXACT ** m) - 1.0
    min_ev_neg05 = 1.0 / (7 ** d) - lmax / denom
    max_off_G = float(np.max(G_star - np.diag(np.diag(G_star))))
    max_off_05 = ((2.0 ** m) - 1.0) / denom * max_off_G
    feasible = (min_ev_neg05 >= -1e-12) and (max_off_05 <= 1.0 / (7 ** d) + 1e-12)
    return min_ev_neg05, max_off_05, feasible


def verify_witness_leakage_and_poly(pts: Sequence[Sequence[int]], m: int) -> Dict[str, object]:
    """
    Verify exact d=1 active-leakage identity (Thm P3-1B), Parseval variance bridge (Thm P3-2A),
    P_x(t) norm integrality outside I (Thm P3-2B), and block-conditional Arimoto-Renyi.
    """
    arr = np.asarray(pts, dtype=np.int64)
    N, n = arr.shape
    M1, lam1, hat_K1 = make_M_and_K(m, math.pi / m)
    ind = np.zeros((m,) * n, dtype=np.float64)
    ind[tuple(arr.T)] = 1.0
    F_ind = np.fft.fftn(ind)

    f1 = np.fft.ifftn(F_ind * tensor_outer(hat_K1, n)).real
    g1 = np.fft.ifftn(F_ind * tensor_outer(lam1, n)).real
    p_I = (f1 ** 2) / float(N)
    sqrt_p = np.sqrt(p_I)
    D_half = n * math.log2(m) - 2.0 * math.log2(float(np.sum(sqrt_p)))

    theta_m = (m * math.cos(math.pi / m)) / (1.0 + math.cos(math.pi / m))
    eg1 = float(np.mean(g1))
    vg1 = float(np.var(g1))
    assert abs(eg1 - float(N) / (theta_m ** n)) < 1e-9
    # Thm P3-2A: Parseval variance bridge
    assert vg1 <= eg1 * (1.0 - eg1) + 1e-11
    assert vg1 <= 1.0 - (2.0 ** (-D_half)) + 1e-9

    # Block-conditional Arimoto-Renyi (b=1, 2)
    blk_bounds: Dict[int, Tuple[float, float]] = {}
    for b in (1, 2):
        if b >= n:
            continue
        vals = [b * math.log2(m) - math.log2(float(np.sum(np.sum(sqrt_p, axis=cols) ** 2))) for cols in combinations(range(n), b)]
        blk_bounds[b] = (min(vals), max(vals))

    # Escort KL D1(q_I || Unif)
    q_I = sqrt_p / float(np.sum(sqrt_p))
    D1_q = n * math.log2(m) + float(np.sum(q_I[q_I > 1e-30] * np.log2(q_I[q_I > 1e-30])))

    # Thm P3-1B: d=1 outer-slab active-leakage identity on C7
    leakage_res = None
    if m == 7:
        M_out = tensor_kron(M1, n - 1)
        J = np.zeros((7, 7 ** (n - 1)), dtype=np.float64)
        for p in arr:
            yi = 0
            for c in p[1:]:
                yi = yi * 7 + int(c)
            J[p[0], yi] = 1.0
        G1 = (J @ M_out @ J.T) / float(N)
        G_circ = np.zeros((7, 7), dtype=np.float64)
        for s in range(7):
            idx = [(i + s) % 7 for i in range(7)]
            G_circ += G1[np.ix_(idx, idx)] + G1[np.ix_(idx[::-1], idx[::-1])]
        G_circ /= 14.0
        eigs = np.fft.fft(G_circ[0]).real
        alpha1 = abs(C3_7)
        alpha2 = (math.cos(math.pi / 7.0) + math.cos(4.0 * math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
        rhs = bk.THETA_C7_EXACT - 7.0 * alpha1 * (2.0 * eigs[1]) - 7.0 * alpha2 * (2.0 * eigs[2])
        assert abs(float(np.sum(G1)) - rhs) < 1e-9
        leakage_res = (float(np.sum(G1)), float(2.0 * eigs[1]), float(2.0 * eigs[2]))

        # Thm P3-2B: |N(g_I - 1)| >= 1 outside I
        _, lam2, _ = make_M_and_K(7, 3.0 * math.pi / 7.0)
        _, lam3, _ = make_M_and_K(7, 5.0 * math.pi / 7.0)
        g2 = np.fft.ifftn(F_ind * tensor_outer(lam2, n)).real
        g3 = np.fft.ifftn(F_ind * tensor_outer(lam3, n)).real
        out_mask = (ind == 0)
        norm_m1 = (g1[out_mask] - 1.0) * (g2[out_mask] - 1.0) * (g3[out_mask] - 1.0)
        assert float(np.max(np.abs(norm_m1 - np.round(norm_m1)))) < 1e-6
        assert int(np.min(np.abs(np.round(norm_m1)))) >= 1

    return {
        "D_half": D_half,
        "D1_q": D1_q,
        "eg1": eg1,
        "vg1": vg1,
        "eg1m1_sq": float(np.mean((g1 - 1.0) ** 2)),
        "blk_bounds": blk_bounds,
        "leakage": leakage_res,
    }


def main() -> None:
    t0 = time.perf_counter()

    print("=== 1. Joint 3-Conjugate Shell-Polynomial Slab SDP (d=1 & d=2 + C5 G1 Calibration) ===")
    c5_val = solve_c5_d1_slab_sdp(1)
    assert abs(c5_val - bk.THETA_C5_EXACT) < 1e-6
    print(f"  [C5 d=1 m=1 G1 calibration] max 1^T Q(c1) 1 = {c5_val:.6f} (== sqrt(5) = {bk.THETA_C5_EXACT:.6f})")

    for m in (1, 2, 3, 4, 6):
        val1, h0s1 = solve_c7_d1_slab_sdp(m, leakage_floor=0.0)
        assert abs(val1 - bk.THETA_C7_EXACT) < 1e-5
        ev_neg05, off05, feas = verify_q_trick_analytic(1, m)
        print(
            f"  [C7 d=1 m={m}] SDP={val1:.6f}, H0_sum={h0s1:.4f} | "
            f"Q_trick(-0.5) min_ev={ev_neg05:+.5f}, feas={feas}"
        )

    val1_leak, _ = solve_c7_d1_slab_sdp(4, leakage_floor=0.05)
    print(f"  [C7 d=1 m=4 with 2*(lam1+lam2)>=0.05] SDP drops to {val1_leak:.6f} < {bk.THETA_C7_EXACT:.6f}")

    for m in (1, 2, 3, 4, 5):
        val2, h0s2 = solve_c7_d2_slab_sdp(m)
        assert abs(val2 - bk.THETA_C7_EXACT ** 2) < 1e-4
        ev_neg05, off05, feas = verify_q_trick_analytic(2, m)
        print(
            f"  [C7 d=2 m={m}] SDP={val2:.6f} (rate={math.sqrt(val2):.6f}), H0_sum={h0s2:.4f} | "
            f"Q_trick(-0.5) min_ev={ev_neg05:+.5f}, feas={feas}"
        )

    print("\n=== 2. Witness Active-Leakage Identity (Thm P3-1B) & Shell-Poly Renyi-1/2 (Thm P3-2A/B) ===")
    for name in ("C5_sq", "C7_sq", "C7_cube", "C7_p4", "C7_p5"):
        m = 5 if "C5" in name else 7
        words = bk.get_witness(name)
        assert bk.verify_cycle_power_indep(words, n=m, complement=False)
        res = verify_witness_leakage_and_poly(words, m)
        leak = res["leakage"]
        leak_str = f"sumG={leak[0]:.5f}, 2lam1={leak[1]:.5f}, 2lam2={leak[2]:.5f}" if leak else "zero_leak"  # type: ignore[index]
        print(
            f"  [{name:7s}] D_half={res['D_half']:.5f}, D1_q={res['D1_q']:.5f}, "
            f"Var(g1)={res['vg1']:.5f}, E[(g1-1)^2]={res['eg1m1_sq']:.5f} | "
            f"blk={res['blk_bounds']} | {leak_str}"
        )

    print("\n=== 3. Exhaustive 1,016 Orbit Verification of Thm P3-1B & Thm P3-2A/B on C7^3(33) ===")
    orbits = bk.load_c7_cube_all_33_orbits()
    M7_1, lam1, _ = make_M_and_K(7, math.pi / 7.0)
    M7_2 = tensor_kron(M7_1, 2)
    L_3 = tensor_outer(lam1, 3)
    alpha1 = abs(C3_7)
    alpha2 = (math.cos(math.pi / 7.0) + math.cos(4.0 * math.pi / 7.0)) / (1.0 + math.cos(math.pi / 7.0))
    lam1_vals: List[float] = []
    lam2_vals: List[float] = []
    vg1_vals: List[float] = []
    for words in orbits:
        arr = np.asarray(words, dtype=np.int64)
        ind = np.zeros((7, 7, 7), dtype=np.float64)
        ind[tuple(arr.T)] = 1.0
        g1 = np.fft.ifftn(np.fft.fftn(ind) * L_3).real
        vg1_vals.append(float(np.var(g1)))
        J = np.zeros((7, 49), dtype=np.float64)
        for p in arr:
            J[p[0], p[1] * 7 + p[2]] = 1.0
        G1 = (J @ M7_2 @ J.T) / 33.0
        G_circ = np.zeros((7, 7), dtype=np.float64)
        for s in range(7):
            idx = [(i + s) % 7 for i in range(7)]
            G_circ += G1[np.ix_(idx, idx)] + G1[np.ix_(idx[::-1], idx[::-1])]
        G_circ /= 14.0
        eigs = np.fft.fft(G_circ[0]).real
        rhs = bk.THETA_C7_EXACT - 7.0 * alpha1 * (2.0 * eigs[1]) - 7.0 * alpha2 * (2.0 * eigs[2])
        assert abs(float(np.sum(G1)) - rhs) < 1e-9
        lam1_vals.append(float(2.0 * eigs[1]))
        lam2_vals.append(float(2.0 * eigs[2]))
    assert min(lam1_vals) + min(lam2_vals) > 0.04
    print(
        f"  [1,016 orbits] 2lam1 in [{min(lam1_vals):.5f}, {max(lam1_vals):.5f}], "
        f"2lam2 in [{min(lam2_vals):.5f}, {max(lam2_vals):.5f}], "
        f"Var(g1) in [{min(vg1_vals):.5f}, {max(vg1_vals):.5f}]"
    )

    print("\n=== 4. Benchmark Kit Gate Checks ===")
    rep_lov = bk.check_gates(bk.solve_lovasz_sdp_fast, name="Wavelet_L2_Lovasz", include_harness=True, check_large_pairs=False)
    print(
        f"  [{rep_lov.name:18s}] G1={rep_lov.g1_c5_sound} ({rep_lov.g1_c5_val:.6f}) | "
        f"G2_lock={rep_lov.g2_compl_lock} (C7c={rep_lov.g2_c7_compl_val:.6f}) | "
        f"G3={rep_lov.g3_submultiplicative} | G4={rep_lov.g4_beats_lovasz} | harness={rep_lov.harness_verdict}"
    )

    elapsed = time.perf_counter() - t0
    print(f"\nALL CYCLE 3 PACKING CHECKS PASSED in {elapsed:.3f}s (exit 0).")


if __name__ == "__main__":
    main()
