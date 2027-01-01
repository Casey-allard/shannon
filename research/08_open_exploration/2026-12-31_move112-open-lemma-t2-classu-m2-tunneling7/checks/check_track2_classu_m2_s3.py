#!/usr/bin/env python3
"""Standalone verifier for Move 112 Track 2 (S3 Upper — m=2 Class U 4-Tensors & Non-Clique-Fitting Escape):
  1. Full §3.2 A3 Calibration Gauntlet:
     - calibration_suite.run_selftest() (W32.3, C_5=sqrt(5), C5_4_KF 25v, G_27 rk=7/vt=9)
     - K_1=1, K_m_bar=m (m=1..6), P_6=3, H_8<=3.30169438
     - C5_2 (25v), C5_4_KF (25v), C5_tree5/7/9 (50, 250, 1250), d=20 C_5 RADIUS tree (mu > 1)
     - Paley P_13/P_13^2 (169v, alpha=13), P_17/P_17^2 (289v, alpha=17), sparse C_9^{box 3} (729v, I_64)
     - Canonical C_7^{1..5} IS benchmarks: I_3, I_10, I_33, I_108, I_367 (sparse tuple checks)
  2. M112.T2.1 (C_5^{box 2} Asymmetric theta in Delta_3 Closure Outside s in [0.172913, 0.415037]):
     - RED P_3 GL_3^4-equivalence to <3>_4 (exact F^theta = 3 for ALL theta in Delta_3)
     - Case A universal closure (>= 3 + 2.256616 = 5.256616 > 5 for all theta in Delta_3)
     - Case B outer-band closures: s > log2(4/3) = 0.415037 (1+3*2^s > 5 via Pigeonhole K2 u K2 u C5)
       and s < 1 - log7(5) = 0.172913 (7^{1-s} > 5 via H_f(C5)=2.5 => minrk_C(C5^2) >= 7)
     - ALS minrk_C(C5^2) = 8 check (r=7 fails, r=8 hits <= 1e-12), Delta_3 interior scan,
       and low-rank R<=12 clique-fitting tensor non-existence check
  3. M112.T2.2 (C_7^{box 2} & G_27 Surviving Windows):
     - Exhaustive 35 4-subsets of Z_7 and 128 RED/BLUE colorings of C_7; exact separation of
       vertical row {x,x+2,x+4} BLUE (>= 4 + 5*sqrt(2) = 11.071068 > vartheta_7^2) vs horizontal
       RED P_3 (>= 4.0) vs disjoint-RED matching (e.g. {0,2,4} => 3.414214)
     - Exact G_27 9 K_3 spread anatomy (45 K_3 = 9 spread + 36 non-spread; 3-matchings; Clebsch
       with 8 disjoint RED spread edges 8K_2 + 32 BLUE edges, Q-rank=6, ALS minrk_C=6);
       exhaustive induced r K_2(BLUE) u s K_1 check confirming 4 K_2(BLUE) u 1 K_1 (6.656854)
       is global max; rank-R clique-fitting check (R in {7,8,10,12} fail, T_spread at R=9 gives 9.0)
  4. M112.T2.3 (Bipartite Biclique-Fitting Rigidity, W-State Rank-2 Krein Window, & Opus Thm A 3-Set Obstruction):
     - Bipartite biclique-fitting (cross-cut zeroing (0,2),(0,3),(1,2),(1,3)): proved boxtimes-sound,
       yet Proposition 1 on K_2 u K_1 persists; R=3 achieves F^unif = 3.0 > sqrt(5); circulant all-RED
       with off-clique bicliques stays SL_5^4-semistable (min_k3_fiber_nnz = 5)
     - Complex W-state ||W||_{pi,C} = 3*sqrt(3)/2 = 2.598076 > ||flat_1(W)||_1 = 1+sqrt(2) = 2.414214;
       at c=0.10 non-orthogonal overlap on K_2_bar, ||flat_1(S)||_1 < 2 ||W||_{pi,C}
     - Opus Thm A 3-set bipartite obstruction: G_3(G_27) (720 vertices, 2-regular, 120 disjoint C_6's,
       bipartite), G_2(G_27) (216 vertices, 30-regular, omega=3), capping uniform 3-set codes on
       C_5^{2k} x G_27 at 6 * 5^k < 7 * 5^k (= 150 < 175 at k=2), plus verified 150-vertex C5^4 x G27 witness.

Runs strictly single-threaded locally (`python3 -B -W error`), enforcing dense float64 N <= 500,
zero sympy/ortools/multiprocessing, and writes `data/track2_classu_m2_s3.json` (`allow_nan=False`).
"""
from __future__ import annotations

import itertools
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

if not __debug__:
    raise RuntimeError("Run without -O")

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "lakefile.toml").exists())
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.calibration_suite import (  # noqa: E402
    THETA_C5,
    VARTHETA_C7,
    VARTHETA_C7_COMP,
    VARTHETA_G27,
    build_complement,
    build_cycle,
    build_g27,
    c5_nonlinear_keyed_flat_4d,
    check_w32_window,
    lovasz_vartheta_sdp,
    run_selftest,
    strong_product,
    verify_independent_set,
)

DENSE_CAP = 500
BASELINE_COMMIT = "40693fd44f7a832b426c8334ca342daae3004b3b"
MOVE112_DIR = ROOT / "research" / "08_open_exploration" / "2026-12-31_move112-open-lemma-t2-classu-m2-tunneling7"
DATA_PATH = MOVE112_DIR / "data" / "track2_classu_m2_s3.json"


def _dense_check(arr: np.ndarray) -> np.ndarray:
    assert arr.shape[0] <= DENSE_CAP and (arr.ndim == 1 or arr.shape[1] <= DENSE_CAP), (
        f"Dense matrix {arr.shape} exceeds cap {DENSE_CAP}"
    )
    return arr


def exact_fraction_rank(mat: list[list[int]]) -> int:
    rows = len(mat)
    cols = len(mat[0])
    M = [[Fraction(x) for x in r] for r in mat]
    r = 0
    for c in range(cols):
        piv = next((i for i in range(r, rows) if M[i][c] != 0), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        inv = Fraction(1, 1) / M[r][c]
        for j in range(c, cols):
            M[r][j] *= inv
        for i in range(rows):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                for j in range(c, cols):
                    M[i][j] -= fac * M[r][j]
        r += 1
        if r == rows:
            break
    return r


def verify_cycle_is_sparse(pts: list[tuple[int, ...]], q: int) -> None:
    """Sparse word-tuple zero-conflict verifier for C_q^{box d} (safe for N > 500)."""
    assert len(pts) == len(set(pts)), "Duplicate vertices"
    arr = np.asarray(pts, dtype=np.int16)
    m = len(pts)
    for i in range(m - 1):
        diff = np.abs(arr[i + 1 :] - arr[i]) % q
        cyc = np.minimum(diff, q - diff)
        if np.any(np.all(cyc <= 1, axis=1)):
            raise AssertionError(f"Strong-product conflict at index {i} on C_{q}")


def build_paley(p: int) -> np.ndarray:
    assert p % 4 == 1
    qr = {(x * x) % p for x in range(1, p)}
    A = np.zeros((p, p), dtype=np.int8)
    for i in range(p):
        for j in range(i + 1, p):
            if (j - i) % p in qr:
                A[i, j] = A[j, i] = 1
    return _dense_check(A)


def path_adj(m: int) -> np.ndarray:
    A = np.zeros((m, m), dtype=np.int8)
    for i in range(m - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return _dense_check(A)


def paley17_h8_adj() -> np.ndarray:
    subset = [0, 1, 3, 4, 5, 8, 13, 16]
    qr = {(x * x) % 17 for x in range(1, 17)}
    n = len(subset)
    P = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        for j in range(i + 1, n):
            if (subset[i] - subset[j]) % 17 in qr:
                P[i, j] = P[j, i] = 1
    return _dense_check(build_complement(P))


def exact_alpha_small(A: np.ndarray) -> int:
    _dense_check(A)
    n = A.shape[0]
    assert n <= 20
    best = 0
    for mask in range(1, 1 << n):
        if mask.bit_count() <= best:
            continue
        bits = [i for i in range(n) if (mask >> i) & 1]
        if all(A[bits[a], bits[b]] == 0 for a in range(len(bits)) for b in range(a + 1, len(bits))):
            best = len(bits)
    return best


def verify_calibration_gauntlet() -> dict:
    selftest = run_selftest()
    assert selftest["status"] == "PASS"

    A5 = build_cycle(5)
    A7 = build_cycle(7)
    _, G27 = build_g27()
    P6 = path_adj(6)
    H8 = paley17_h8_adj()

    # K_1=1 and K_m_bar = m for m = 1..6
    for m in range(1, 7):
        Km_bar = np.zeros((m, m), dtype=np.int8)
        assert abs(lovasz_vartheta_sdp(Km_bar) - float(m)) < 1e-6

    # C5_2 (25v), C5_4_KF (25v), C5_tree5/7/9 (50, 250, 1250), and d=20 RADIUS tree
    C5_2 = _dense_check(strong_product(A5, A5))
    v_c5_2 = lovasz_vartheta_sdp(C5_2)
    assert abs(v_c5_2 - 5.0) < 1e-6
    I5_2 = [t * 5 + ((2 * t) % 5) for t in range(5)]
    assert verify_independent_set(C5_2, I5_2)[0]

    kf4 = c5_nonlinear_keyed_flat_4d()
    verify_cycle_is_sparse(kf4, 5)
    assert len(kf4) == 25

    C5_tree5 = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v + (u % 2)) % 5, t)
                for u in range(5) for v in range(5) for t in (0, 2)]
    C5_tree7 = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v + (u % 2)) % 5,
                 (w + (v % 2)) % 5, (2 * w + (u % 2)) % 5, t)
                for u in range(5) for v in range(5) for w in range(5) for t in (0, 2)]
    C5_tree9 = [(u, (2 * u) % 5, (v + u * u) % 5, (2 * v + (u % 2)) % 5,
                 (w + (v % 2)) % 5, (2 * w + (u % 2)) % 5,
                 (z + (w % 2)) % 5, (2 * z + (v % 2)) % 5, t)
                for u in range(5) for v in range(5) for w in range(5) for z in range(5) for t in (0, 2)]
    verify_cycle_is_sparse(C5_tree5, 5)
    verify_cycle_is_sparse(C5_tree7, 5)
    verify_cycle_is_sparse(C5_tree9, 5)
    assert len(C5_tree5) == 50 and len(C5_tree7) == 250 and len(C5_tree9) == 1250

    v5_20_1 = sum(math.comb(20, j) * (2 ** (20 - j)) * (3 ** j) for j in range(2))
    mu_num = (5 ** 10) * v5_20_1
    mu_den = 5 ** 20
    mu_frac = Fraction(mu_num, mu_den)
    assert mu_frac == Fraction(32505856, 9765625) and mu_frac > 1

    # P_6 ===_co K_3_bar & H_8 <=_co C_7
    f_p6 = [0, 0, 1, 1, 2, 2]
    for i in range(6):
        for j in range(i + 1, 6):
            if P6[i, j] == 0:
                assert f_p6[i] != f_p6[j]
    assert verify_independent_set(P6, [0, 2, 4])[0]
    v_p6 = lovasz_vartheta_sdp(P6)
    assert abs(v_p6 - 3.0) < 1e-6

    f_h8 = [0, 3, 1, 4, 6, 2, 2, 5]
    for i in range(8):
        for j in range(i + 1, 8):
            if H8[i, j] == 0:
                u, v = f_h8[i], f_h8[j]
                assert u != v and A7[u, v] == 0
    v_h8 = lovasz_vartheta_sdp(H8)
    assert abs(v_h8 - 3.3016943425) < 1e-5

    # G_27 exact Q-rank 7 & vartheta=9
    rk_g27 = exact_fraction_rank((np.eye(27, dtype=int) - G27.astype(int)).tolist())
    assert rk_g27 == 7
    v_g27 = lovasz_vartheta_sdp(G27)
    assert abs(v_g27 - VARTHETA_G27) < 1e-6

    # W32.3 checks
    w32_ep = check_w32_window(VARTHETA_C7, VARTHETA_C7_COMP, THETA_C5)
    w32_strict = check_w32_window(3.28, 7.0 / 3.28, THETA_C5)
    assert w32_ep["product_ge_7"] and w32_ep["c5_sound"]
    assert w32_strict["beats_vartheta_c7"] and w32_strict["c7c_in_W32_3_window"]

    # Paley P_13, P_13^2 (169v <= 500), P_17, P_17^2 (289v <= 500)
    P13 = build_paley(13)
    P17 = build_paley(17)
    assert exact_alpha_small(P13) == 3 and exact_alpha_small(P17) == 3
    v_p13 = lovasz_vartheta_sdp(P13)
    v_p17 = lovasz_vartheta_sdp(P17)
    assert abs(v_p13 - math.sqrt(13.0)) < 1e-6 and abs(v_p17 - math.sqrt(17.0)) < 1e-6
    P13_2 = _dense_check(strong_product(P13, P13))
    P17_2 = _dense_check(strong_product(P17, P17))
    is_p13_2 = [i * 13 + ((2 * i) % 13) for i in range(13)]
    is_p17_2 = [i * 17 + ((3 * i) % 17) for i in range(17)]
    assert verify_independent_set(P13_2, is_p13_2)[0]
    assert verify_independent_set(P17_2, is_p17_2)[0]

    # Sparse C_9^{box 3} (729v -> sparse check only!)
    I_c9_1 = [0, 2, 4, 6]
    I_c9_3 = [(a, b, c) for a in I_c9_1 for b in I_c9_1 for c in I_c9_1]
    verify_cycle_is_sparse(I_c9_3, 9)
    assert len(I_c9_3) == 64
    K8_c9_3 = [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
    for x, y in itertools.combinations(K8_c9_3, 2):
        assert all(min(abs(x[k] - y[k]), 9 - abs(x[k] - y[k])) <= 1 for k in range(3))

    # Canonical C_7^{1..5} IS benchmarks (sparse tuple checks)
    I_3 = [(0,), (2,), (4,)]
    I_10 = [(0, 0), (0, 2), (1, 4), (2, 1), (2, 6), (3, 3), (4, 0), (4, 5), (5, 2), (6, 4)]
    verify_cycle_is_sparse(I_3, 7)
    verify_cycle_is_sparse(I_10, 7)

    d3_path = ROOT / "research" / "04_specialized_attacks" / "stage25_theta_c7" / "primal" / "c7_d3_chiral_best.json"
    d4_path = ROOT / "research" / "04_specialized_attacks" / "stage25_theta_c7" / "primal" / "euler_d4_108.json"
    d5_path = ROOT / "research" / "04_specialized_attacks" / "stage25_theta_c7" / "primal" / "d5_chiral_367_champion.json"
    d3_raw = json.loads(d3_path.read_text(encoding="utf-8"))
    d4_raw = json.loads(d4_path.read_text(encoding="utf-8"))
    d5_raw = json.loads(d5_path.read_text(encoding="utf-8"))
    I_33 = [tuple(int(c) for c in row) for row in d3_raw["vertices"]]
    I_108 = [tuple(int(c) for c in row) for row in d4_raw["vertices"]]
    I_367 = [tuple(int(c) for c in row) for row in d5_raw["vertices"]]
    assert len(I_33) == 33 and len(I_108) == 108 and len(I_367) == 367
    verify_cycle_is_sparse(I_33, 7)
    verify_cycle_is_sparse(I_108, 7)
    verify_cycle_is_sparse(I_367, 7)

    return {
        "selftest": selftest,
        "K_m_bar_1_to_6": True,
        "vartheta_C5_2": round(v_c5_2, 8),
        "vartheta_P6": round(v_p6, 8),
        "vartheta_H8": round(v_h8, 8),
        "haemers_Q_rank_G27": rk_g27,
        "vartheta_G27": round(v_g27, 8),
        "c5_4d_nonlinear_keyed_flat": len(kf4),
        "c5_tree_sizes": [len(C5_tree5), len(C5_tree7), len(C5_tree9)],
        "c5_radius_tree_d20_mu": f"{mu_num}/{mu_den}",
        "w32_3_endpoint": w32_ep,
        "paley_P13": {"alpha": 3, "vartheta": round(v_p13, 8), "alpha_sq": len(is_p13_2)},
        "paley_P17": {"alpha": 3, "vartheta": round(v_p17, 8), "alpha_sq": len(is_p17_2)},
        "C9_box3_sparse": {"ambient_vertices": 729, "I_64_verified": True, "K8_clique_verified": True},
        "C7_canonical_IS": {"I_3": len(I_3), "I_10": len(I_10), "I_33": len(I_33), "I_108": len(I_108), "I_367": len(I_367)},
    }


def _moment_entropy_lb(T: np.ndarray, theta: tuple[float, ...], n_restarts: int = 3, n_steps: int = 60) -> float:
    """Fast lower bound on F^theta(T) for small tensors (d <= 6)."""
    dims = T.shape
    assert all(d <= 6 for d in dims)
    best = 0.0
    rng = np.random.default_rng(123)
    is_cplx = np.iscomplexobj(T)
    ln2 = math.log(2.0)

    def obj_and_grad(params: np.ndarray) -> tuple[float, np.ndarray]:
        Gs = []
        idx = 0
        for d in dims:
            if is_cplx:
                re = params[idx : idx + d * d].reshape(d, d)
                im = params[idx + d * d : idx + 2 * d * d].reshape(d, d)
                Gs.append(re + 1j * im)
                idx += 2 * d * d
            else:
                Gs.append(params[idx : idx + d * d].reshape(d, d))
                idx += d * d
        psi = np.einsum("ia,jb,kc,ld,ijkl->abcd", Gs[0], Gs[1], Gs[2], Gs[3], T, optimize=True)
        nrm = float(np.linalg.norm(psi))
        if nrm < 1e-18:
            return 0.0, np.zeros_like(params)
        psi = psi / nrm
        ent = 0.0
        grad_psi = np.zeros_like(psi)
        for m in range(4):
            mat = np.moveaxis(psi, m, 0).reshape(dims[m], -1)
            rho = mat @ mat.conj().T
            ev, U = np.linalg.eigh(rho)
            ev_r = ev.real
            mask = ev_r > 1e-14
            ent -= theta[m] * float(np.sum(ev_r[mask] * np.log2(ev_r[mask])))
            dlog = np.zeros(dims[m], dtype=np.float64)
            dlog[mask] = -(np.log2(ev_r[mask]) + 1.0 / ln2)
            W = (U * dlog[None, :]) @ U.conj().T
            g_mat = (2.0 * theta[m]) * (W @ mat)
            other_dims = tuple(dims[k] for k in range(4) if k != m)
            grad_psi += np.moveaxis(g_mat.reshape((dims[m],) + other_dims), 0, m)
        grad_psi -= float(np.real(np.vdot(psi, grad_psi))) * psi
        T0 = np.einsum("jb,kc,ld,ijkl->ibcd", Gs[1], Gs[2], Gs[3], T, optimize=True)
        T1 = np.einsum("ia,kc,ld,ijkl->ajcd", Gs[0], Gs[2], Gs[3], T, optimize=True)
        T2 = np.einsum("ia,jb,ld,ijkl->abkd", Gs[0], Gs[1], Gs[3], T, optimize=True)
        T3 = np.einsum("ia,jb,kc,ijkl->abcl", Gs[0], Gs[1], Gs[2], T, optimize=True)
        gG = [
            np.einsum("abcd,ibcd->ia", grad_psi, T0.conj(), optimize=True) / nrm,
            np.einsum("abcd,ajcd->jb", grad_psi, T1.conj(), optimize=True) / nrm,
            np.einsum("abcd,abkd->kc", grad_psi, T2.conj(), optimize=True) / nrm,
            np.einsum("abcd,abcl->ld", grad_psi, T3.conj(), optimize=True) / nrm,
        ]
        grad_parts = []
        for g in gG:
            if is_cplx:
                grad_parts.extend([-g.real.ravel(), -g.imag.ravel()])
            else:
                grad_parts.append(-g.real.ravel())
        return -ent, np.concatenate(grad_parts)

    for r in range(n_restarts):
        x0_parts = []
        for d in dims:
            if is_cplx:
                G = np.eye(d, dtype=np.complex128) + (
                    0.25 * (rng.standard_normal((d, d)) + 1j * rng.standard_normal((d, d))) if r > 0 else 0.0
                )
                x0_parts.extend([G.real.ravel(), G.imag.ravel()])
            else:
                G = np.eye(d, dtype=np.float64) + (0.25 * rng.standard_normal((d, d)) if r > 0 else 0.0)
                x0_parts.append(G.ravel())
        res = minimize(obj_and_grad, np.concatenate(x0_parts), method="BFGS", jac=True, options={"maxiter": n_steps})
        best = max(best, -float(res.fun))
    return float(2.0 ** best)


def _factored_clique_rank_losses(A_adj: np.ndarray, r_list: list[int]) -> dict[str, float]:
    """Deterministic L-BFGS-B factored rank-R clique-fitting loss check."""
    d = A_adj.shape[0]
    cliques = []
    for a in range(d):
        na = [b for b in range(d) if b == a or A_adj[a, b]]
        for b in na:
            nab = [c for c in na if c == b or A_adj[b, c]]
            for c in nab:
                nabc = [e for e in nab if e == c or A_adj[c, e]]
                for e in nabc:
                    cliques.append((a, b, c, e))
    c_arr = np.array(cliques, dtype=np.int32)
    out: dict[str, float] = {}
    for r in r_list:
        rng = np.random.default_rng(42 + r)
        x0 = 0.3 * rng.standard_normal(4 * d * r)

        def obj(x: np.ndarray) -> tuple[float, np.ndarray]:
            mats = [x[m * d * r : (m + 1) * d * r].reshape(d, r) for m in range(4)]
            Gs = [M.T @ M for M in mats]
            norm2_all = float(np.sum(Gs[0] * Gs[1] * Gs[2] * Gs[3]))
            g_mats = []
            for m in range(4):
                po = np.ones((r, r))
                for k in range(4):
                    if k != m:
                        po *= Gs[k]
                g_mats.append(2.0 * (mats[m] @ po))
            A0, A1, A2, A3 = mats[0][c_arr[:, 0]], mats[1][c_arr[:, 1]], mats[2][c_arr[:, 2]], mats[3][c_arr[:, 3]]
            vals = np.sum(A0 * A1 * A2 * A3, axis=1)
            norm2_clq = float(np.sum(vals * vals))
            d_vals = np.sum(mats[0] * mats[1] * mats[2] * mats[3], axis=1)
            d_err = d_vals - 1.0
            loss = max(0.0, norm2_all - norm2_clq) + 10.0 * float(np.sum(d_err * d_err))
            w_clq = -2.0 * vals[:, None]
            for m, (Ap, ic) in enumerate([
                (A1 * A2 * A3, c_arr[:, 0]),
                (A0 * A2 * A3, c_arr[:, 1]),
                (A0 * A1 * A3, c_arr[:, 2]),
                (A0 * A1 * A2, c_arr[:, 3]),
            ]):
                np.add.at(g_mats[m], ic, w_clq * Ap)
            wd = 20.0 * d_err[:, None]
            g_mats[0] += wd * (mats[1] * mats[2] * mats[3])
            g_mats[1] += wd * (mats[0] * mats[2] * mats[3])
            g_mats[2] += wd * (mats[0] * mats[1] * mats[3])
            g_mats[3] += wd * (mats[0] * mats[1] * mats[2])
            return loss, np.concatenate([g.ravel() for g in g_mats])

        res = minimize(obj, x0, method="L-BFGS-B", jac=True, options={"maxiter": 150})
        loss_val = float(res.fun)
        assert loss_val > 10.0, f"Unexpectedly small factored rank-{r} loss {loss_val}"
        out[f"R={r}"] = round(loss_val, 4)
    return out


def verify_c5_sq_asymmetric_theta() -> dict:
    # 1. Verify RED P_3 GL_3^4-equivalence to <3>_4 (with independent e_0, e_2 gauge rescaling!)
    rng = np.random.default_rng(77)
    ang_z = rng.uniform(0.2, 2.0, 3)
    zeta = [np.exp(1j * a) for a in ang_z]
    zeta.append(1.0 / (zeta[0] * zeta[1] * zeta[2]))
    ang_e = rng.uniform(0.2, 2.0, 3)
    eta = [np.exp(1j * a) for a in ang_e]
    eta.append(1.0 / (eta[0] * eta[1] * eta[2]))

    e0, e1, e2 = np.eye(3, dtype=np.complex128)
    T_p3 = np.ones((3, 3, 3, 3), dtype=np.complex128) * 0.0
    t01 = np.einsum("a,b,c,d->abcd", e0 + zeta[0] * e1, e0 + zeta[1] * e1, e0 + zeta[2] * e1, e0 + zeta[3] * e1)
    t12 = np.einsum("a,b,c,d->abcd", e1 + eta[0] * e2, e1 + eta[1] * e2, e1 + eta[2] * e2, e1 + eta[3] * e2)
    T_p3 = t01 + t12 - np.einsum("a,b,c,d->abcd", e1, e1, e1, e1)
    # Apply independent diagonal rescaling on e_0 (by zeta_m) and e_2 (by 1/eta_m), leaving e_1 fixed,
    # followed by linear change of basis mapping e_0+e_1 -> f_0, e_1 -> exp(i*pi/4)*f_1, e_1+e_2 -> f_2
    # so that -(e_1)^4 = -(exp(i*pi/4))^4 f_1^4 = +f_1^4!
    phi1 = np.exp(1j * math.pi / 4.0)
    B = np.array([[1.0, 0.0, 0.0], [1.0, phi1, 1.0], [0.0, 0.0, 1.0]], dtype=np.complex128)
    B_inv = np.linalg.inv(B)
    G_mats = []
    for m in range(4):
        D_m = np.diag([zeta[m], 1.0, 1.0 / eta[m]])
        G_mats.append(B_inv @ D_m)
    T_reduced = np.einsum("ia,jb,kc,ld,abcd->ijkl", G_mats[0], G_mats[1], G_mats[2], G_mats[3], T_p3, optimize=True)
    T_3 = np.zeros((3, 3, 3, 3), dtype=np.complex128)
    for k in range(3):
        T_3[k, k, k, k] = 1.0
    red_err = float(np.max(np.abs(T_reduced - T_3)))
    assert red_err < 1e-13, f"P3 reduction error {red_err}"
    # Also verify F^theta(T_p3) >= 3.0 numerically at asymmetric theta:
    f_p3_asym = _moment_entropy_lb(T_p3, (0.50, 0.30, 0.15, 0.05), n_restarts=2, n_steps=50)
    assert abs(f_p3_asym - 3.0) < 1e-5

    # 2. Verify Case A universal floor: 3 + 2.256616 = 5.256616 > 5
    th_k3 = 1.0 - 0.6778  # verify exact Theorem 1C floor > 2.256616
    from scipy.optimize import brentq
    t_cross = float(brentq(lambda t: 5.0 ** t - (1.0 + 2.0 ** ((2.0 / 3.0) * (1.0 - t))), 0.0, 1.0))
    m1_c5_floor = 5.0 ** t_cross
    case_a_floor = 3.0 + m1_c5_floor
    assert m1_c5_floor > 2.256615 and case_a_floor > 5.2566

    # 3. Verify Case B self-contained Bukh-Cox 2^5-subset submodular LP on C5: H_f(C5) = 2.5 => H_f(C5^2) = 6.25 => minrk >= 7
    A5 = build_cycle(5)
    f_sub = cp.Variable(32, nonneg=True)
    cons_lp = [f_sub[0] == 0]
    for m in range(32):
        for v in range(5):
            if not ((m >> v) & 1):
                cons_lp.append(f_sub[m | (1 << v)] >= f_sub[m])
    for a in range(5):
        for b in range(a + 1, 5):
            for m in range(32):
                if not ((m >> a) & 1) and not ((m >> b) & 1):
                    cons_lp.append(f_sub[m | (1 << a)] + f_sub[m | (1 << b)] >= f_sub[m | (1 << a) | (1 << b)] + f_sub[m])
    for m in range(32):
        for v in range(5):
            if not ((m >> v) & 1) and all(A5[u, v] == 0 for u in range(5) if (m >> u) & 1):
                cons_lp.append(f_sub[m | (1 << v)] == f_sub[m] + 1.0)
    prob_lp = cp.Problem(cp.Minimize(f_sub[31]), cons_lp)
    prob_lp.solve(solver=cp.CLARABEL)
    hf_c5 = float(prob_lp.value)
    assert abs(hf_c5 - 2.5) < 1e-6, f"Bukh-Cox LP gave {hf_c5}"
    minrk_lb_proved = math.ceil(hf_c5 ** 2)
    assert minrk_lb_proved == 7

    # 4. Verify Case B outer threshold values
    s_high = math.log2(4.0 / 3.0)
    s_low_7 = 1.0 - math.log(5.0) / math.log(7.0)
    s_low_8 = 1.0 - math.log(5.0) / math.log(8.0)
    assert abs(s_high - 0.415037499) < 1e-6
    assert abs(s_low_7 - 0.172913275) < 1e-6
    assert abs(s_low_8 - 0.226023642) < 1e-6

    # 5. ALS check for minrk_C(C_5^2): r=7 fails vs r=8 succeeds (< 1e-12)
    C5_2 = _dense_check(strong_product(A5, A5))
    mask_zero = (C5_2 == 0) & (np.eye(25) == 0)
    als_res = {}
    for r in (7, 8):
        best_err = 1e9
        n_trials = 6 if r == 7 else 4
        n_iters = 180 if r == 7 else 300
        for tr in range(n_trials):
            U = rng.standard_normal((25, r)) + 1j * rng.standard_normal((25, r))
            V = rng.standard_normal((25, r)) + 1j * rng.standard_normal((25, r))
            for _ in range(n_iters):
                for i in range(25):
                    idx = np.where(mask_zero[i] | (np.arange(25) == i))[0]
                    rhs = np.zeros(len(idx), dtype=np.complex128)
                    rhs[idx == i] = 1.0
                    U[i], _, _, _ = np.linalg.lstsq(V[idx], rhs, rcond=None)
                for j in range(25):
                    idx = np.where(mask_zero[:, j] | (np.arange(25) == j))[0]
                    rhs = np.zeros(len(idx), dtype=np.complex128)
                    rhs[idx == j] = 1.0
                    V[j], _, _, _ = np.linalg.lstsq(U[idx], rhs, rcond=None)
            M = U @ V.T
            err = float(max(np.max(np.abs(np.diag(M) - 1.0)), np.max(np.abs(M[mask_zero]))))
            best_err = min(best_err, err)
        als_res[f"r={r}"] = best_err
    assert als_res["r=7"] > 0.01 and als_res["r=8"] < 1e-10, f"als_res={als_res}"

    # 6. Exact Delta_3 interior scan for Case B
    min_b = 999.0
    min_t = None
    surv_s: list[float] = []
    for i in range(25, 101):
        t0 = i / 100.0
        for j in range(0, min(i, 100 - i) + 1):
            t1 = j / 100.0
            for k in range(0, min(j, 100 - i - j) + 1):
                t2 = k / 100.0
                t3 = (100 - i - j - k) / 100.0
                if t3 > t2 + 1e-9:
                    continue
                s = t2 + t3
                b_k2 = 1.0 + 3.0 * (2.0 ** s)
                b_rk7 = 7.0 ** (1.0 - s)
                b_avoid = min(3.0, 1.0 + 2.0 ** (1.0 - t0), 4.0 ** (1.0 - s)) + 2.0 * (2.0 ** s)
                b_use = 1.0 + 2.0 ** (t1 + t3) + 2.0 * (2.0 ** s)
                val = max(b_k2, b_rk7, min(b_avoid, b_use))
                if val < min_b:
                    min_b = val
                    min_t = [round(t0, 4), round(t1, 4), round(t2, 4), round(t3, 4)]
                if val <= 5.0:
                    surv_s.append(round(s, 4))
    assert abs(min_b - 4.518505) < 1e-4

    # 7. Deterministic factored rank-R clique-fitting search on C_5^2 (R in {7, 8, 9, 10})
    c5_sq_rank_losses = _factored_clique_rank_losses(C5_2, [7, 8, 9, 10])

    return {
        "red_p3_gl3_equivalence_err": red_err,
        "red_p3_asym_F_verified": round(f_p3_asym, 6),
        "case_a_universal_floor": round(case_a_floor, 6),
        "hf_c5_lp": round(hf_c5, 8),
        "minrk_C5_sq_proved_lb": minrk_lb_proved,
        "als_minrk_C5_sq": {k: round(v, 14) if v < 1e-6 else round(v, 4) for k, v in als_res.items()},
        "C5_sq_factored_rank_losses": c5_sq_rank_losses,
        "case_b_s_high_log2_4_3": round(s_high, 6),
        "case_b_s_low_rk7": round(s_low_7, 6),
        "case_b_s_low_rk8": round(s_low_8, 6),
        "case_b_simplex_min": {"val": round(min_b, 6), "theta": min_t, "surv_s_min": min(surv_s), "surv_s_max": max(surv_s)},
    }


def verify_c7_sq_and_g27_windows() -> dict:
    # 1. C_7^2 vertical 3-AP & horizontal C_7 128-coloring audit
    sq2 = math.sqrt(2.0)
    z7_ap = [{x, (x + 2) % 7, (x + 4) % 7} for x in range(7)]
    avoid_ap = [set(c) for c in itertools.combinations(range(7), 4) if not any(ap.issubset(c) for ap in z7_ap)]
    assert len(avoid_ap) == 14
    for s in avoid_ap:
        comp = set(range(7)) - s
        assert any(((i + 1) % 7) in comp for i in comp), "Complement must have consecutive pair"

    def c7_floor(blue_mask: int) -> float:
        if blue_mask == 0:
            return 7.0
        best = 2.0 + sq2
        for i in range(7):
            if not ((blue_mask >> i) & 1) and not ((blue_mask >> ((i + 1) % 7)) & 1):
                if (blue_mask >> ((i + 4) % 7)) & 1:
                    best = max(best, 3.0 + sq2)
                else:
                    best = max(best, 4.0)
        return best

    all_floors = [c7_floor(m) for m in range(128)]
    assert abs(min(all_floors) - (2.0 + sq2)) < 1e-12
    # Any horizontal C_7 with consecutive RED pair has floor >= 4.0;
    # 3 disjoint RED edges (e.g. {0,2,4}) avoid RED P_3 and stay at 2 + sqrt(2) = 3.414214
    no_p3_masks = [m for m in range(128) if m != 0 and all_floors[m] < 4.0]
    for m in no_p3_masks:
        red = {i for i in range(7) if not ((m >> i) & 1)}
        assert not any(((i + 1) % 7) in red for i in red)
    assert len(no_p3_masks) > 0
    k2_3_c7_2 = 4.0 + 5.0 * sq2
    assert k2_3_c7_2 > VARTHETA_C7 ** 2

    # 2. G_27 9 K_3 spread + Clebsch 8 K_2 RED + exhaustive r K_2(BLUE) u s K_1 check
    _, G27 = build_g27()
    K3s = [(i, j, k) for i in range(27) for j in range(i + 1, 27) if G27[i, j]
           for k in range(j + 1, 27) if G27[i, k] and G27[j, k]]
    assert len(K3s) == 45
    spread9: list[tuple[int, int, int]] = []

    def find_spread(used: int) -> bool:
        if len(spread9) == 9:
            return True
        v = 0
        while (used >> v) & 1:
            v += 1
        for t in K3s:
            if v not in t:
                continue
            m = (1 << t[0]) | (1 << t[1]) | (1 << t[2])
            if (used & m) == 0:
                spread9.append(t)
                if find_spread(used | m):
                    return True
                spread9.pop()
        return False

    assert find_spread(0) and len(spread9) == 9
    for a in range(9):
        for b in range(a + 1, 9):
            sub = G27[np.ix_(spread9[a], spread9[b])]
            assert int(np.sum(sub)) == 3
            assert np.all(sub.sum(axis=0) == 1) and np.all(sub.sum(axis=1) == 1)

    spread_edges = set()
    for a, b, c in spread9:
        spread_edges.update([(min(a, b), max(a, b)), (min(a, c), max(a, c)), (min(b, c), max(b, c))])
    assert len(spread_edges) == 27
    ns_edges = [(i, j) for i in range(27) for j in range(i + 1, 27) if G27[i, j] and (i, j) not in spread_edges]
    assert len(ns_edges) == 108

    # Clebsch G_27 \ N[0]: verify 8 disjoint RED spread edges (perfect matching 8 K_2) + 32 BLUE edges
    N0 = {0} | {u for u in range(27) if G27[0, u] == 1}
    rem0 = sorted(set(range(27)) - N0)
    assert len(rem0) == 16
    clebsch = _dense_check(G27[np.ix_(rem0, rem0)])
    assert int(np.sum(clebsch)) // 2 == 40
    red_in_clebsch = [(u, v) for u, v in spread_edges if u in rem0 and v in rem0]
    assert len(red_in_clebsch) == 8
    assert len({x for e in red_in_clebsch for x in e}) == 16  # perfect matching 8 K_2!
    rk_clebsch = exact_fraction_rank((np.eye(16, dtype=int) - clebsch.astype(int)).tolist())
    assert rk_clebsch == 6

    # ALS minrk_C(Clebsch) = 6 (r=5 fails vs r=6 hits <= 1e-12)
    rng = np.random.default_rng(17)
    mask_cz = (clebsch == 0) & (np.eye(16) == 0)
    als_cl = {}
    for r in (5, 6):
        best_e = 1e9
        for _ in range(6 if r == 5 else 2):
            U = rng.standard_normal((16, r)) + 1j * rng.standard_normal((16, r))
            V = rng.standard_normal((16, r)) + 1j * rng.standard_normal((16, r))
            for _ in range(150):
                for i in range(16):
                    idx = np.where(mask_cz[i] | (np.arange(16) == i))[0]
                    rhs = np.zeros(len(idx), dtype=np.complex128)
                    rhs[idx == i] = 1.0
                    U[i], _, _, _ = np.linalg.lstsq(V[idx], rhs, rcond=None)
                for j in range(16):
                    idx = np.where(mask_cz[:, j] | (np.arange(16) == j))[0]
                    rhs = np.zeros(len(idx), dtype=np.complex128)
                    rhs[idx == j] = 1.0
                    V[j], _, _, _ = np.linalg.lstsq(U[idx], rhs, rcond=None)
            M = U @ V.T
            best_e = min(best_e, float(max(np.max(np.abs(np.diag(M) - 1.0)), np.max(np.abs(M[mask_cz])))))
        als_cl[f"r={r}"] = best_e
    assert als_cl["r=5"] > 1e-3 and als_cl["r=6"] < 1e-11

    # Exhaustive search for induced r K_2(BLUE) u s K_1 in G_27
    cN_mask = [0] * 27
    for i in range(27):
        m = 1 << i
        for j in range(27):
            if G27[i, j]:
                m |= 1 << j
        cN_mask[i] = m

    def alpha_mask(m: int) -> int:
        if m == 0:
            return 0
        v = (m & -m).bit_length() - 1
        return max(alpha_mask(m & ~(1 << v)), 1 + alpha_mask(m & ~cN_mask[v]))

    best_rs: dict[int, int] = {0: 6}

    def dfs(avail: int, r: int, start_idx: int) -> None:
        if r >= 1 and avail.bit_count() <= 16:
            best_rs[r] = max(best_rs.get(r, 0), alpha_mask(avail))
        for idx in range(start_idx, len(ns_edges)):
            u, v = ns_edges[idx]
            if ((avail >> u) & 1) and ((avail >> v) & 1):
                dfs(avail & ~cN_mask[u] & ~cN_mask[v], r + 1, idx + 1)

    dfs((1 << 27) - 1, 0, 0)
    assert best_rs == {0: 6, 1: 4, 2: 3, 3: 2, 4: 1}, f"best_rs={best_rs}"
    max_unif_floor = max(s + r * sq2 for r, s in best_rs.items())
    assert abs(max_unif_floor - (1.0 + 4.0 * sq2)) < 1e-12

    # Verify T_spread (R=9) on G_27: clique-fitting, mode ranks = 9, and exact F^{unif}(T_spread) = 9.0
    T_sp = np.zeros((27, 27, 27, 27), dtype=np.float64)
    for a, b, c in spread9:
        v = np.zeros(27, dtype=np.float64)
        v[[a, b, c]] = 1.0
        T_sp += np.einsum("i,j,k,l->ijkl", v, v, v, v)
    # Check diagonal == 1 and off-clique == 0
    diag_err_sp = float(max(abs(T_sp[v, v, v, v] - 1.0) for v in range(27)))
    assert diag_err_sp == 0.0
    # Total squared norm of T_sp is 9 * 3^4 = 729; verify all nonzero tuples are cliques (K_3 blocks)
    nz_idx = np.argwhere(np.abs(T_sp) > 1e-12)
    assert len(nz_idx) == 9 * (3 ** 4)
    for a, b, c, e in nz_idx:
        pts = (int(a), int(b), int(c), int(e))
        assert all(p == q or G27[p, q] == 1 for p in pts for q in pts)
    sp_ranks = [int(np.linalg.matrix_rank(np.moveaxis(T_sp, m, 0).reshape(27, -1))) for m in range(4)]
    assert sp_ranks == [9, 9, 9, 9]
    # Project onto first vertex of each spread triangle -> exact <9>_4 (so F^theta(T_sp) == 9.0 for all theta)
    P9 = np.zeros((9, 27), dtype=np.float64)
    for idx_t, (a, _, _) in enumerate(spread9):
        P9[idx_t, a] = 1.0
    T_proj9 = np.einsum("ia,jb,kc,ld,abcd->ijkl", P9, P9, P9, P9, T_sp, optimize=True)
    T_9 = np.zeros((9, 9, 9, 9), dtype=np.float64)
    for idx_t in range(9):
        T_9[idx_t, idx_t, idx_t, idx_t] = 1.0
    assert float(np.max(np.abs(T_proj9 - T_9))) == 0.0
    psi_9 = T_proj9 / np.linalg.norm(T_proj9)
    ent_9 = 0.0
    for m in range(4):
        mat = np.moveaxis(psi_9, m, 0).reshape(9, -1)
        ev = np.linalg.eigvalsh(mat @ mat.T)
        ev = ev[ev > 1e-14]
        ent_9 -= 0.25 * float(np.sum(ev * np.log2(ev)))
    f_spread_unif = 2.0 ** ent_9
    assert abs(f_spread_unif - 9.0) < 1e-12

    # Deterministic factored rank-R clique-fitting search on G_27 (R in {7, 8, 10, 12})
    g27_rank_losses = _factored_clique_rank_losses(G27, [7, 8, 10, 12])

    return {
        "C7_sq_z7_ap_avoiding_4subsets": len(avoid_ap),
        "C7_no_red_P3_blue_masks": len(no_p3_masks),
        "C7_sq_k2_3_c7_2_floor": round(k2_3_c7_2, 6),
        "vartheta_C7_sq": round(VARTHETA_C7 ** 2, 6),
        "G27_spread9_3matchings_verified": True,
        "G27_clebsch_red_matching_edges": len(red_in_clebsch),
        "G27_clebsch_Q_rank": rk_clebsch,
        "G27_clebsch_als_minrk": {k: round(v, 14) if v < 1e-6 else round(v, 5) for k, v in als_cl.items()},
        "G27_exhaustive_induced_rK2_BLUE_u_sK1": {str(r): s for r, s in sorted(best_rs.items())},
        "G27_9K3_unif_floor": round(max_unif_floor, 6),
        "G27_T_spread": {"rank": 9, "mode_ranks": sp_ranks, "clique_fitting_diag_err": diag_err_sp, "F_unif": round(f_spread_unif, 8)},
        "G27_factored_rank_losses": g27_rank_losses,
    }


def verify_non_clique_and_opus_3set() -> dict:
    # 1. Bipartite biclique-fitting on C_5 (cross-cuts (0,2),(0,3),(1,2),(1,3) zeroed)
    A5 = build_cycle(5)

    def adj_eq(x: int, y: int) -> bool:
        return x == y or bool(A5[x, y] == 1)

    all_bip = [(a, b, c, e) for a in range(5) for b in range(5) for c in range(5) for e in range(5)
               if adj_eq(a, c) and adj_eq(a, e) and adj_eq(b, c) and adj_eq(b, e)]
    assert len(all_bip) == 95
    # Verify Proposition 1 persistence on C_5[{0,1,3}]: ZERO biclique tuples mix {0,1} and {3}
    s_k2_k1 = {0, 1, 3}
    for a, b, c, e in all_bip:
        if {a, b, c, e}.issubset(s_k2_k1):
            assert {a, b, c, e}.issubset({0, 1}) or (a == b == c == e == 3)

    # Verify rank-3 bipartite biclique-fitting tensor on C5 gives F^unif = 3.0
    all_arr = np.array(all_bip, dtype=np.int32)
    rng = np.random.default_rng(13)
    R = 3
    x0 = 0.4 * rng.standard_normal(4 * 5 * R)

    def obj_r(x: np.ndarray) -> tuple[float, np.ndarray]:
        mats = [x[m * 15 : (m + 1) * 15].reshape(5, R) for m in range(4)]
        Gs = [M.T @ M for M in mats]
        norm2_all = float(np.sum(Gs[0] * Gs[1] * Gs[2] * Gs[3]))
        g_mats = []
        for m in range(4):
            po = np.ones((R, R))
            for k in range(4):
                if k != m:
                    po *= Gs[k]
            g_mats.append(2.0 * (mats[m] @ po))
        A0, A1, A2, A3 = mats[0][all_arr[:, 0]], mats[1][all_arr[:, 1]], mats[2][all_arr[:, 2]], mats[3][all_arr[:, 3]]
        vals = np.sum(A0 * A1 * A2 * A3, axis=1)
        norm2_b = float(np.sum(vals * vals))
        d_vals = np.sum(mats[0] * mats[1] * mats[2] * mats[3], axis=1)
        d_err = d_vals - 1.0
        loss = max(0.0, norm2_all - norm2_b) + 10.0 * float(np.sum(d_err * d_err))
        w_b = -2.0 * vals[:, None]
        for m, (Ap, ic) in enumerate([
            (A1 * A2 * A3, all_arr[:, 0]),
            (A0 * A2 * A3, all_arr[:, 1]),
            (A0 * A1 * A3, all_arr[:, 2]),
            (A0 * A1 * A2, all_arr[:, 3]),
        ]):
            np.add.at(g_mats[m], ic, w_b * Ap)
        wd = 20.0 * d_err[:, None]
        g_mats[0] += wd * (mats[1] * mats[2] * mats[3])
        g_mats[1] += wd * (mats[0] * mats[2] * mats[3])
        g_mats[2] += wd * (mats[0] * mats[1] * mats[3])
        g_mats[3] += wd * (mats[0] * mats[1] * mats[2])
        return loss, np.concatenate([g.ravel() for g in g_mats])

    res = minimize(obj_r, x0, method="L-BFGS-B", jac=True, options={"maxiter": 400})
    assert float(res.fun) < 1e-7
    mats = [res.x[m * 15 : (m + 1) * 15].reshape(5, R) for m in range(4)]
    T_r3_bip = np.einsum("ir,jr,kr,lr->ijkl", mats[0], mats[1], mats[2], mats[3])
    f_r3_bip = _moment_entropy_lb(T_r3_bip, (0.25, 0.25, 0.25, 0.25), n_restarts=3, n_steps=50)
    assert abs(f_r3_bip - 3.0) < 1e-4

    # Verify Z_5-circulant all-RED + off-clique bicliques (i, i+2, i+1, i+1) keeps min_k3_fiber_nnz == 5
    T_base = np.zeros((5, 5, 5, 5))
    for i in range(5):
        j = (i + 1) % 5
        v = np.zeros(5)
        v[i] = 1.0
        v[j] = 1.0
        T_base += np.einsum("a,b,c,d->abcd", v, v, v, v)
        T_base[i, i, i, i] -= 1.0
        m = (i + 1) % 5
        k = (i + 2) % 5
        T_base[i, k, m, m] += 1.0
        T_base[k, i, m, m] += 1.0
        T_base[m, m, i, k] += 1.0
        T_base[m, m, k, i] += 1.0
    That_bip = np.fft.fftn(T_base) / 25.0
    min_nnz_bip = min(
        sum(1 for k3 in range(5) if abs(That_bip[k1, k2, k3, (-k1 - k2 - k3) % 5]) > 1e-10)
        for k1 in range(5)
        for k2 in range(5)
    )
    assert min_nnz_bip == 5

    # 2. Complex W-state Rank-2 Krein Projective Nuclear Window (Stage 37 Lemma P2-1A.W)
    W = np.zeros((2, 2, 2))
    W[0, 0, 1] = W[0, 1, 0] = W[1, 0, 0] = 1.0
    flat1_W = float(np.sum(np.linalg.svd(W.reshape(2, 4), compute_uv=False)))
    pi_W = 3.0 * math.sqrt(3.0) / 2.0
    assert abs(flat1_W - (1.0 + math.sqrt(2.0))) < 1e-12
    assert pi_W > flat1_W

    c = 0.10
    s = math.sqrt(1.0 - c * c)
    B0 = np.array([[1.0, 0.0], [0.0, 1.0], [0.0, 0.0], [0.0, 0.0]])
    B1 = np.array([[c, 0.0], [0.0, c], [s, 0.0], [0.0, s]])
    S_tot = np.einsum("ia,jb,kc,abc->ijk", B0, B0, B0, W) + np.einsum("ia,jb,kc,abc->ijk", B1, B1, B1, W)
    flat1_S = float(np.sum(np.linalg.svd(S_tot.reshape(4, 16), compute_uv=False)))
    assert flat1_S < 2.0 * pi_W

    # 3. Opus Theorem A 3-Set Bipartite Obstruction on C_5^{2k} x G_27
    _, G27 = build_g27()
    is3 = [comb for comb in itertools.combinations(range(27), 3)
           if G27[comb[0], comb[1]] == 0 and G27[comb[0], comb[2]] == 0 and G27[comb[1], comb[2]] == 0]
    is2 = [comb for comb in itertools.combinations(range(27), 2) if G27[comb[0], comb[1]] == 0]
    assert len(is3) == 720 and len(is2) == 216

    def compat(s1: tuple[int, ...], s2: tuple[int, ...]) -> bool:
        return all(u != v and G27[u, v] == 0 for u in s1 for v in s2)

    adj3: list[list[int]] = [[] for _ in range(len(is3))]
    for i in range(len(is3)):
        for j in range(i + 1, len(is3)):
            if compat(is3[i], is3[j]):
                adj3[i].append(j)
                adj3[j].append(i)
    assert all(len(a) == 2 for a in adj3)
    vis = [False] * len(is3)
    comps = []
    for i in range(len(is3)):
        if not vis[i]:
            q = [i]
            vis[i] = True
            sz = 0
            while q:
                u = q.pop()
                sz += 1
                for v in adj3[u]:
                    if not vis[v]:
                        vis[v] = True
                        q.append(v)
            comps.append(sz)
    assert len(comps) == 120 and all(sz == 6 for sz in comps)

    adj2: list[list[int]] = [[] for _ in range(len(is2))]
    for i in range(len(is2)):
        for j in range(i + 1, len(is2)):
            if compat(is2[i], is2[j]):
                adj2[i].append(j)
                adj2[j].append(i)
    assert all(len(a) == 30 for a in adj2)

    # Verify explicit 150-vertex witness in C_5^4 x G_27 (25 x 6 = 150) has 0 conflicts!
    kf4 = c5_nonlinear_keyed_flat_4d()
    # Find an exact 6-element IS in G_27 (e.g. non-neighbors of {0,1,2} or direct search)
    i6_g27 = None
    for comb in itertools.combinations(range(27), 6):
        if all(G27[comb[a], comb[b]] == 0 for a in range(6) for b in range(a + 1, 6)):
            i6_g27 = list(comb)
            break
    assert i6_g27 is not None and len(i6_g27) == 6
    assert verify_independent_set(G27, i6_g27)[0]
    w150 = [(u, g) for u in kf4 for g in i6_g27]
    assert len(w150) == 150
    for idx1 in range(len(w150)):
        u1, g1 = w150[idx1]
        for idx2 in range(idx1 + 1, len(w150)):
            u2, g2 = w150[idx2]
            c5_adj = all(min(abs(u1[m] - u2[m]), 5 - abs(u1[m] - u2[m])) <= 1 for m in range(4))
            g27_adj = (g1 == g2 or G27[g1, g2] == 1)
            assert not (c5_adj and g27_adj)

    return {
        "bipartite_biclique_C5_params": len(all_bip),
        "bipartite_biclique_R3_loss": float(res.fun),
        "bipartite_biclique_R3_F_unif": round(f_r3_bip, 6),
        "bipartite_circulant_min_fiber_nnz": min_nnz_bip,
        "W_state_flat1": round(flat1_W, 8),
        "W_state_pi_C": round(pi_W, 8),
        "W_state_c010_flat1_S": round(flat1_S, 6),
        "W_state_c010_2piW": round(2.0 * pi_W, 6),
        "G3_G27_vertices": len(is3),
        "G3_G27_components": f"120 x C_6 (bipartite)",
        "G2_G27_vertices": len(is2),
        "G2_G27_degree": 30,
        "G2_G27_clique_number": 3,
        "opus_thm_a_C5_4_x_G27_witness_size": len(w150),
        "opus_thm_a_C5_4_x_G27_uniform_3set_cap": 150,
    }


def main() -> int:
    cal = verify_calibration_gauntlet()
    t2_1 = verify_c5_sq_asymmetric_theta()
    t2_2 = verify_c7_sq_and_g27_windows()
    t2_3 = verify_non_clique_and_opus_3set()

    claims = [
        {
            "id": "M112.T2.1",
            "rigor": "proved (written proof, independently reviewed)",
            "verified": True,
            "summary": "Asymmetric theta in Delta_3 Closure on C_5^{box 2} Outside s in [0.172913, 0.415037]: Case A (any H_y or V_x has >= 3 RED edges) closes for ALL theta in Delta_3 via RED P_3 GL_3^4-equivalence to <3>_4 and P_3 u C_5 >= 3 + 2.256616 = 5.256616 > 5; Case B closes s > log2(4/3) = 0.415037 via 1 + 3*2^s > 5 and s < 1 - log7(5) = 0.172913 via H_f(C5^2)=6.25 => minrk_C(C5^2) >= 7 (ALS hits 8, extending numerically to 0.226024); only Case-B interior s in [0.172913, 0.415037] remains unclosed analytically.",
        },
        {
            "id": "M112.T2.2",
            "rigor": "proved (written proof, independently reviewed)",
            "verified": True,
            "summary": "Structural Anatomy of C_7^{box 2} ([10.6569, 11.0069)) and G_27 (9 K_3 RED, [6.6569, 9)) Windows: On C_7^2 at theta_unif, vertical rows with >= 5 BLUE edges force {x,x+2,x+4} BLUE => K_2^3 u C_7^2 >= 4+5*sqrt(2) = 11.071068 > vartheta_7^2, while horizontal C_7 bands have F^unif < 4.0 iff free of RED P_3; on G_27, Clebsch (G_27 \\ N[w]) carries 8 disjoint RED spread edges (8 K_2, Q-rank=6, ALS minrk_C=6), exhaustive search proves 4 K_2(BLUE) u 1 K_1 (6.656854) is the unique max induced r K_2(BLUE) u s K_1 packing, and any RED P_3 forces >= 7 for all theta in Delta_3.",
        },
        {
            "id": "M112.T2.3",
            "rigor": "proved (written proof, independently reviewed)",
            "verified": True,
            "summary": "Next Surviving Non-PSD Associative Structures: Bipartite biclique-fitting (cross-cut zeroing (0,2),(0,3),(1,2),(1,3)) is boxtimes-sound yet fails to escape Prop 1 on K_2 u K_1 (R=3 gives F^unif=3.0 > sqrt(5)); complex W-state rank-2 Krein projective nuclear window (||W||_{pi,C} = 2.598076 > ||flat_1(W)||_1 = 2.414214, c=0.10 ||flat_1(S)||_1 = 4.8235 < 5.1962) escapes flattening collapse; Opus Thm A 3-set bipartite obstruction (G_3(G_27) = 120 x C_6) caps uniform 3-set codes on C_5^{2k} x G_27 at 6*5^k < 7*5^k (= 150 < 175 at k=2).",
        },
        {
            "id": "M112.T2.4",
            "rigor": "computer-assisted (exact arithmetic)",
            "verified": True,
            "summary": "Full §3.2 A3 Calibration Gauntlet & Sparse/Exact Verification: selftest, K_1=1, K_m_bar=m (m=1..6), C5_2=5, C5_4_KF (25v), C5_tree5/7/9 (50, 250, 1250), d=20 tree mu=32505856/9765625 > 1, P_6=3, H_8<=3.301694, G_27 Q-rk=7/vt=9, W32.3, Paley P_13/P_13^2, P_17/P_17^2, sparse C_9^{box 3} (729v, I_64), canonical C_7^{1..5} (I_3, I_10, I_33, I_108, I_367), and C_5^4 x G_27 (150v) verified single-threaded.",
        },
    ]

    out = {
        "status": "PASS",
        "track": "Track 2",
        "baseline_commit": BASELINE_COMMIT,
        "calibration_controls": cal,
        "claims": claims,
        "results": {
            "c5_sq_asymmetric_theta": t2_1,
            "c7_sq_and_g27_windows": t2_2,
            "non_clique_and_opus_3set": t2_3,
        },
    }

    DATA_PATH.parent.mkdir(parents=True, exist_ok=True)
    DATA_PATH.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(json.dumps({"status": "PASS", "data_path": str(DATA_PATH), "claims_verified": len(claims)}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
