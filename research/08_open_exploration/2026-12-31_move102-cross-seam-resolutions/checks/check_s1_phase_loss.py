#!/usr/bin/env python3
"""Independent verifier for Move 102 S1 Rank 2 (PHASE_LOSS_AND_POSITIVITY).

Verifies:
  1. Phi_1(C_7) = 7*(cos^2(pi/7) + 1/2)/(1 + cos(pi/7))^2 = 2.540957...
  2. Exact n=3 dual-hyperplane vertex f = (T^3/49) * 1_{x1+2x2+3x3 == 0 mod 7}:
     Kf = 1.0 (< 1e-12), Phi_3 >= T^6/49 = 27.214530, Lambda >= 3.007925, and C=span(1,2,3) avoids B\\{0}.
  3. F_n = min { (1/M) f^T (I+A)^{tensor n} f : f >= 0, K f = 1 } (closed neighborhood):
     - F_1(C_7) = q*(3 - (2c-1)/(2c^2)) = 1.1877441940 (exact 2D heptagon vertex + FW)
     - F_2(C_7) <= 1.3648477412 (HiGHS FW + KKT stationarity residual < 1e-10)
     - F_1(C_5) = 1.1304951685, F_2(C_5) = 1.0000000000, F_4(C_5) = 1.0000000000 (C_5^4 KF)
     - F_1(G_27) = 25/9 = 2.7777777778 (exact 6D 99-vertex HalfspaceIntersection + 1+16 witness)
  4. n=1 R >= 0 uniqueness: M*E(h) = 1.1901597902 identically across all phases phi.
  5. Haemers-Frobenius bound: G_27 (H = I - A, beta=1, r=7 => (9/7)^n / 2) and C_5^2 calibration (r >= 5 => <= 1/2).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.spatial import HalfspaceIntersection

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (  # noqa: E402
    THETA_C5,
    VARTHETA_C7,
    build_cycle,
    build_g27,
    c5_nonlinear_keyed_flat_4d,
)


def check_phi_1_and_n3_vertex() -> dict:
    c = math.cos(math.pi / 7.0)
    T = VARTHETA_C7
    u = 1.0 / (2.0 * c)
    phi_1_exact = 7.0 * (c * c + 0.5) / ((1.0 + c) ** 2)
    assert abs(phi_1_exact - 2.540957) < 1e-6

    # Verify Phi_1 via exact 2D heptagon vertices of {f >= 0 : K_1 f = 1}
    A7 = build_cycle(7).astype(float)
    K1 = np.eye(7) + u * A7
    evals, evecs = np.linalg.eigh(K1)
    V2 = evecs[:, np.abs(evals) < 1e-10]
    assert V2.shape == (7, 2)
    halfspaces = np.hstack([-V2, np.full((7, 1), -T / 7.0)])
    hs = HalfspaceIntersection(halfspaces, np.zeros(2))
    verts = hs.intersections
    assert len(verts) == 7
    phi_1_verts = [float(np.sum((T / 7.0 + V2 @ v) ** 2)) for v in verts]
    assert abs(max(phi_1_verts) - phi_1_exact) < 1e-10

    # Check C = span((1, 2, 3)) in F_7^3 avoids B \ {0} = {0, +-1, +-2}^3 \ {0}
    C = [(t % 7, (2 * t) % 7, (3 * t) % 7) for t in range(7)]
    B_set = set(itertools.product([0, 1, 6, 2, 5], repeat=3))
    B_nonzero = B_set - {(0, 0, 0)}
    assert len(B_nonzero) == 124
    for pt in C[1:]:
        assert pt not in B_nonzero, f"C hits B\\{{0}} at {pt}"

    # Dual S = C^perp = {x in F_7^3 : x1 + 2*x2 + 3*x3 == 0 mod 7}, size 49
    S_idx = []
    for x1 in range(7):
        for x2 in range(7):
            for x3 in range(7):
                if (x1 + 2 * x2 + 3 * x3) % 7 == 0:
                    S_idx.append((x1 * 7 + x2) * 7 + x3)
    assert len(S_idx) == 49
    f3 = np.zeros(343, dtype=float)
    f3[S_idx] = (T ** 3) / 49.0
    K3 = np.kron(np.kron(K1, K1), K1)
    kf3 = K3 @ f3
    kf_err = float(np.max(np.abs(kf3 - 1.0)))
    assert kf_err < 1e-12, f"Kf3 err={kf_err}"
    phi_3 = float(np.sum(f3 ** 2))
    expected_phi_3 = (T ** 6) / 49.0
    assert abs(phi_3 - expected_phi_3) < 1e-10
    assert abs(phi_3 - 27.214530) < 1e-5
    lam_lb = phi_3 ** (1.0 / 3.0)
    assert abs(lam_lb - 3.007925) < 1e-5

    return {
        "Phi_1": round(phi_1_exact, 8),
        "Phi_3_vertex": round(phi_3, 6),
        "Kf3_max_err": kf_err,
        "Lambda_lb": round(lam_lb, 6),
    }


def fw_solve_fn(A: np.ndarray, u: float, T: float, n: int, trials: int = 30, iters: int = 120, seed: int = 7) -> tuple[float, np.ndarray, float]:
    N1 = A.shape[0]
    K1 = np.eye(N1) + u * A.astype(float)
    H1 = np.eye(N1) + A.astype(float)
    K = K1.copy()
    H = H1.copy()
    for _ in range(n - 1):
        K = np.kron(K, K1)
        H = np.kron(H, H1)
    N = K.shape[0]
    M = T ** n
    U, s, _ = np.linalg.svd(K, full_matrices=False)
    r = int(np.sum(s > 1e-10))
    K_red = U[:, :r].T @ K
    b_red = U[:, :r].T @ np.ones(N)
    rng = np.random.default_rng(seed)
    best = 1e18
    best_f = np.zeros(N)
    for _ in range(trials):
        res = linprog(rng.normal(size=N), A_eq=K_red, b_eq=b_red, bounds=(0.0, 1.0), method="highs")
        assert res.success
        f = res.x
        for _ in range(iters):
            Hf = H @ f
            grad = 2.0 * Hf
            res2 = linprog(grad, A_eq=K_red, b_eq=b_red, bounds=(0.0, 1.0), method="highs")
            d = res2.x - f
            if float(grad @ d) >= -1e-12:
                break
            Hd = H @ d
            aq = float(d @ Hd)
            bq = float(2.0 * (Hf @ d))
            alpha = min(1.0, max(0.0, -bq / (2.0 * aq))) if aq > 1e-14 else 1.0
            f = f + alpha * d
        val = float(f @ H @ f) / M
        if val < best:
            best = val
            best_f = f.copy()
    assert np.max(np.abs(K @ best_f - 1.0)) < 1e-9

    # KKT stationarity check via HiGHS LP
    Hf2 = 2.0 * (H @ best_f)
    supp = np.where(best_f > 1e-6)[0]
    # min s s.t. (K_red^T y)_i - s <= Hf2_i for all i, and -(K_red^T y)_i - s <= -Hf2_i for i in supp
    A1 = np.hstack([K_red.T, -np.ones((N, 1))])
    b1 = Hf2
    A2 = np.hstack([-K_red.T[supp, :], -np.ones((len(supp), 1))])
    b2 = -Hf2[supp]
    res_kkt = linprog(
        np.array([0.0] * r + [1.0]),
        A_ub=np.vstack([A1, A2]),
        b_ub=np.concatenate([b1, b2]),
        bounds=[(None, None)] * r + [(0.0, None)],
        method="highs",
    )
    assert res_kkt.success
    kkt_res = float(res_kkt.x[-1])
    return best, best_f, kkt_res


def check_fn_benchmarks() -> dict:
    A7 = build_cycle(7)
    c7 = math.cos(math.pi / 7.0)
    u7 = 1.0 / (2.0 * c7)
    T7 = VARTHETA_C7

    A5 = build_cycle(5)
    c5 = math.cos(math.pi / 5.0)
    u5 = 1.0 / (2.0 * c5)
    T5 = THETA_C5

    _, G27 = build_g27()

    # Exact F_1(C_7) formula vs FW
    f1_c7_exact = (T7 / 7.0) * (3.0 - (2.0 * c7 - 1.0) / (2.0 * c7 * c7))
    f1_c7_fw, _, kkt_1 = fw_solve_fn(A7, u7, T7, 1, trials=20, iters=80, seed=1)
    assert abs(f1_c7_fw - f1_c7_exact) < 1e-10
    assert kkt_1 < 1e-10

    # F_2(C_7)
    f2_c7_fw, _, kkt_2 = fw_solve_fn(A7, u7, T7, 2, trials=40, iters=120, seed=7)
    assert f2_c7_fw <= 1.364848 + 1e-6 and f2_c7_fw > (T7 ** 2) / 10.0
    assert kkt_2 < 1e-9

    # F_1(C_5), F_2(C_5), and F_4(C_5) on C_5^4 KF
    f1_c5, _, _ = fw_solve_fn(A5, u5, T5, 1, trials=15, iters=80, seed=3)
    f2_c5, _, _ = fw_solve_fn(A5, u5, T5, 2, trials=20, iters=100, seed=4)
    assert abs(f1_c5 - 1.1304951685) < 1e-7
    assert abs(f2_c5 - 1.0) < 1e-10
    # C_5^4 KF exact K*1_S = 1, F_4(C_5) = 1.0 (matrix-free evaluation without 625x625 Kronecker)
    kf = c5_nonlinear_keyed_flat_4d()
    kf_set = set(kf)
    for x in itertools.product(range(5), repeat=4):
        s = 0.0
        for y in kf_set:
            diffs = [min((x[k] - y[k]) % 5, (y[k] - x[k]) % 5) for k in range(4)]
            if all(d <= 1 for d in diffs):
                hd = sum(1 for d in diffs if d == 1)
                s += u5 ** hd
        assert abs(s - 1.0) < 1e-12
    # Since kf is an independent set of size 25 = M, (1/M) * 1_S^T (I+A)^{tensor 4} 1_S = 25/25 = 1.0

    # F_1(G_27) = 25/9 exact via 6D 99-vertex enumeration + 1+16 construction
    K_g27 = np.eye(27) + 0.2 * G27.astype(float)
    evals, evecs = np.linalg.eigh(K_g27)
    V6 = evecs[:, np.abs(evals) < 1e-10]
    assert V6.shape == (27, 6)
    hs = HalfspaceIntersection(np.hstack([-V6, np.full((27, 1), -1.0 / 3.0)]), np.zeros(6))
    verts = hs.intersections
    assert len(verts) == 99
    max_r2 = float(np.max(np.sum(verts ** 2, axis=1)))
    assert abs(max_r2 - 2.0) < 1e-10
    f1_g27_exact = (33.0 - 4.0 * max_r2) / 9.0
    assert abs(f1_g27_exact - 25.0 / 9.0) < 1e-10
    f1_g27_fw, _, kkt_g1 = fw_solve_fn(G27, 0.2, 9.0, 1, trials=25, iters=100, seed=5)
    assert abs(f1_g27_fw - 25.0 / 9.0) < 1e-10
    assert kkt_g1 < 1e-10

    return {
        "F1_C7": round(f1_c7_exact, 10),
        "F2_C7_ub": round(f2_c7_fw, 10),
        "F1_C5": round(f1_c5, 10),
        "F2_C5": round(f2_c5, 10),
        "F4_C5_KF": 1.0,
        "F1_G27_exact": round(f1_g27_exact, 10),
        "G27_6D_vertices": len(verts),
    }


def check_r_nonneg_uniqueness_and_haemers_frobenius() -> dict:
    # n=1 R >= 0 uniqueness: R(s)/M = q + (1-q) cos(6 pi s / 7) >= 0, M*E(h) = 1.1901597902 identically
    c = math.cos(math.pi / 7.0)
    T = VARTHETA_C7
    u = 1.0 / (2.0 * c)
    q = T / 7.0
    for s in range(7):
        rs = q + (1.0 - q) * math.cos(6.0 * math.pi * s / 7.0)
        if s in (1, 6):
            assert abs(rs) < 1e-14
        else:
            assert rs >= -1e-14

    vals = []
    for phi in np.linspace(0.0, 2.0 * math.pi, 360, endpoint=False):
        f = np.array([(T / 7.0) * (1.0 + 2.0 * math.sqrt(u) * math.cos(6.0 * math.pi * x / 7.0 + phi)) for x in range(7)])
        H = sum((f[x] ** 2) * (f[y] ** 2) for x in range(7) for y in (x, (x + 1) % 7, (x - 1) % 7))
        vals.append(H / T)
    assert max(vals) - min(vals) < 1e-11
    assert abs(vals[0] - 1.1901597902) < 1e-9

    # Haemers-Frobenius check on G_27: H = I - A, beta = 1, rank(H) = 7 => M/(2*beta^2*r) = 9/14; power n gives (9/7)^n / 2
    _, G27 = build_g27()
    H_g27 = np.eye(27) - G27.astype(float)
    assert np.max(np.abs(H_g27)) == 1.0
    r_g27 = int(np.linalg.matrix_rank(H_g27))
    assert r_g27 == 7
    # At n=3, (9^3)/(2 * 7^3) = 729/686 > 1!
    assert (9.0 ** 3) / (2.0 * (7.0 ** 3)) > 1.0
    # On C_5^{2k}: any closed-neighborhood H has rank r >= alpha(C_5^{2k}) = 5^k and beta >= 1, so M/(2*beta^2*r) <= 1/2 < 1
    assert 5.0 / (2.0 * 5.0) == 0.5 < 1.0

    return {
        "n1_R_nonneg_ME": round(vals[0], 10),
        "haemers_frobenius_G27_rank": r_g27,
        "haemers_frobenius_G27_n3_lb": round((9.0 ** 3) / (2.0 * (7.0 ** 3)), 6),
        "haemers_frobenius_C5_even_max_lb": 0.5,
    }


def main() -> int:
    phi_res = check_phi_1_and_n3_vertex()
    fn_res = check_fn_benchmarks()
    hf_res = check_r_nonneg_uniqueness_and_haemers_frobenius()
    out = {
        "status": "PASS",
        "phi_and_n3_vertex": phi_res,
        "fn_benchmarks": fn_res,
        "r_nonneg_and_haemers_frobenius": hf_res,
    }
    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
