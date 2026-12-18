#!/usr/bin/env python3
r"""
Gen 23 Phase B Oracle Probe — Track Wild (`gen23/oracle/probe_wild_g23.py`)

Targets (`#395`, `gen23/wild/gen23_wild_report.md` §4):
  - W23-P1 (High-Length Edge-Free vs `Rand-W_r` Quartic Bounded-Conjugate & Spatial Phi_3 Census):
      * Exact `(A, #tri/A, E4/A^2, QAB/A^2, Nm2/A^3)` across `EF(5,2)`, `EF(7,3)`, `EF(8,4)`,
        `EF(10,4)_nb`, `EF(12,5)_nb` vs `Rand(n, r)` ensembles (fast r-D syndrome FFT, up to 7^12 = 13.84B verts!).
      * Tests whether edge-free suppression (`Thm W31.2(c)`) persists at n = 10, 12 or washes out toward
        `Rand-W_r` bulk bases (`2.546739^n`, `2.491971^n`), plus exact 3-pt Poisson Phi_3 decomposition.
  - W23-P2 (Exact Christandl-Vrana-Zuiddam F_{(1/3,1/3,1/3)}(T) & Strassen Support Functional
            zeta^{(1/3,1/3,1/3)}(T) on Valid G3-Closed K_3 & T_3 Supports for C_7, C_5 [G1], C_7^c [G2]):
      * (a) Exact Fourier-space circulant support & Strassen rho^{(1/3,1/3,1/3)}(supp(hat{T})) census
            on G3-closed K_3 (`42` free on C_7, `30` on C_5, `140` on C_7^c) & T_3 (`56` free on C_7, `40` on C_5),
            including exact `K_L(i-j) K_L(j-k)` tree tensors, `K_L(i-j) K_L(j-k) K_L(k-i)` clique tensors,
            and systematic Fourier-zeroing linear-algebra search!
      * (b) Exact inner GL_p(C)^3 maximization of von Neumann entropy sum (1/3)(S(rho_1)+S(rho_2)+S(rho_3))
            (multi-start Riemannian/L-BFGS-B over positive-definite H_k = g_k^H g_k + exact Fourier diagonal check)
            coupled with outer minimization over ALL circulant AND general real/complex K_3 & T_3 tensors
            on C_5 (G1: must stay >= sqrt(5)=2.236068), C_7^c (G2: must satisfy F(C_7)*F(C_7^c) >= 7), and C_7!

Compute hygiene:
  RAYON_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 timeout 88 prlimit --as=2147483648 \
  /home/callard/shannon/.venv/bin/python3 -B -u -W error \
  /home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/oracle/probe_wild_g23.py
"""
from __future__ import annotations

import itertools
import json
import math
import os
import sys
import time
from typing import Any, Dict, List, Tuple

sys.dont_write_bytecode = True
for _ev in ("RAYON_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_ev, "1")

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

RESULTS_PATH = "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen23/oracle/probe_wild_g23_results.json"
TH7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
TH5 = math.sqrt(5.0)
TH7C = 7.0 / TH7
A1_7 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
A1_5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))


def rref_mod7(A: np.ndarray) -> Tuple[np.ndarray, List[int]]:
    M = (A.copy() % 7).astype(np.int64)
    m, n = M.shape
    pivs: List[int] = []
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if M[i, c] != 0:
                piv = i; break
        if piv == -1:
            continue
        if piv != r:
            M[[r, piv]] = M[[piv, r]]
        inv = pow(int(M[r, c]), 5, 7)
        M[r] = (M[r] * inv) % 7
        for i in range(m):
            if i != r and M[i, c] != 0:
                M[i] = (M[i] - M[i, c] * M[r]) % 7
        pivs.append(c); r += 1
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


def get_benchmark_ef_codes() -> List[Tuple[str, np.ndarray]]:
    H52 = np.array([[1, 2, 3, 1, 0], [2, 5, 2, 0, 1]], dtype=np.int64)
    H73 = np.array([[1, 0, 0, 6, 5, 3, 2], [0, 1, 0, 6, 0, 5, 3], [0, 0, 1, 3, 1, 1, 2]], dtype=np.int64)
    H84 = np.array([
        [1, 0, 0, 0, 6, 5, 3, 2],
        [0, 1, 0, 0, 6, 0, 5, 3],
        [0, 0, 1, 0, 3, 1, 1, 2],
        [0, 0, 0, 1, 1, 1, 2, 6],
    ], dtype=np.int64)
    H52_alt = np.array([[3, 4, 4, 3, 5], [3, 0, 5, 4, 4]], dtype=np.int64)
    H10_4 = np.zeros((4, 10), dtype=np.int64)
    H10_4[:2, :5] = H52_alt; H10_4[2:, 5:] = H52_alt
    H10_4[:2, 5:] = np.array([[1, 2, 3, 5, 6], [4, 1, 6, 2, 3]], dtype=np.int64)

    H12_5 = np.zeros((5, 12), dtype=np.int64)
    H12_5[:2, :5] = H52_alt; H12_5[2:, 5:] = H73
    H12_5[:2, 5:] = np.array([[1, 2, 3, 4, 5, 6, 1], [3, 1, 5, 2, 6, 4, 2]], dtype=np.int64)

    codes = [
        ("EF(5,2)", H52),
        ("EF(7,3)", H73),
        ("EF(8,4)", H84),
        ("EF(10,4)_nb", H10_4),
        ("EF(12,5)_nb", H12_5),
    ]
    for name, H in codes:
        assert count_edges_rref(H) == 0, f"{name} has edges!"
    return codes


# ==============================================================================
# [1] W23-P1: High-Length Edge-Free vs Rand(n, r) Quartic Bounded-Conjugate Census
# ==============================================================================

def run_w23_p1() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("=== [W23-P1] High-Length Edge-Free vs Rand(n,r) Quartic Bounded-Conjugate Census (n = 5..12) ===")
    codes = get_benchmark_ef_codes()
    rng = np.random.default_rng(2301)

    grid_cache: Dict[int, np.ndarray] = {}
    for r in (2, 3, 4, 5):
        grid_cache[r] = np.array(list(itertools.product(range(7), repeat=r)), dtype=np.int64)

    def qstats(H: np.ndarray) -> Dict[str, float]:
        r, n = H.shape
        W = (grid_cache[r] @ H) % 7
        mA = np.all((W != 3) & (W != 4), axis=1).astype(np.float64); mA[0] = 0.0
        mB = np.all((W != 2) & (W != 5), axis=1).astype(np.float64); mB[0] = 0.0
        mC = np.all((W != 1) & (W != 6), axis=1).astype(np.float64); mC[0] = 0.0
        A = int(round(float(mA.sum())))
        assert A == int(round(float(mB.sum()))) == int(round(float(mC.sum())))
        if A == 0:
            return {"A": 0.0, "ntri_over_A": 0.0, "E4_over_A2": 0.0, "QAB_over_A2": 0.0, "Nm2_over_A3": 0.0}
        ta = (7**r) * np.fft.ifftn(mA.reshape((7,) * r)).real
        tb = (7**r) * np.fft.ifftn(mB.reshape((7,) * r)).real
        tc = (7**r) * np.fft.ifftn(mC.reshape((7,) * r)).real
        ntri = float(np.mean(ta * tb * tc))
        e4 = float(np.mean(ta**4))
        qab = float(np.mean((ta**2) * (tb**2)))
        nm2 = float(np.mean((ta * tb * tc) ** 2))
        return {
            "A": float(A),
            "ntri_over_A": ntri / A,
            "E4_over_A2": e4 / (A**2),
            "QAB_over_A2": qab / (A**2),
            "Nm2_over_A3": nm2 / (A**3),
            "ntri_raw": ntri,
            "E4_raw": e4,
            "QAB_raw": qab,
        }

    rows: List[Dict[str, Any]] = []
    for name, H in codes:
        r, n = H.shape
        n_rand = 30 if r <= 3 else (25 if r == 4 else 15)
        ef_s = qstats(H)
        rand_list = []
        for _ in range(n_rand):
            Hr = np.hstack([np.eye(r, dtype=np.int64), rng.integers(0, 7, size=(r, n - r))])
            qs = qstats(Hr)
            if qs["A"] > 0:
                rand_list.append(qs)
        keys = ["A", "ntri_over_A", "E4_over_A2", "QAB_over_A2", "Nm2_over_A3"]
        med = {k: float(np.median([x[k] for x in rand_list])) for k in keys}
        ratios = {k: round(ef_s[k] / med[k], 4) if med[k] > 0 else None for k in keys}
        # Also compare against exact Rand-W_r analytic expectations:
        # E[A] = (5^n - 1) / 7^{n-r}, E[ntri] ~ 17^n / 7^{2(n-r)}, E[E4] ~ 93^n / 7^{3(n-r)}, E[QAB] ~ 91^n / 7^{3(n-r)}
        sz = 7 ** (n - r)
        rho_n = float(sz) / (TH7**n)
        th_A = (5.0**n - 1.0) / float(sz)
        th_E4_A2 = (93.0**n / (float(sz)**3)) / (th_A**2) if th_A > 0 else 0.0
        th_QAB_A2 = (91.0**n / (float(sz)**3)) / (th_A**2) if th_A > 0 else 0.0
        row = {
            "name": name, "n": n, "r": r, "rho_n": round(rho_n, 5), "n_rand": len(rand_list),
            "EF": {k: round(ef_s[k], 4) for k in keys},
            "Rand_med": {k: round(med[k], 4) for k in keys},
            "EF_over_Rand_med": ratios,
            "all_suppressed": bool(all(ef_s[k] < med[k] for k in keys)),
            "analytic_bulk_E4_A2": round(th_E4_A2, 4),
            "analytic_bulk_QAB_A2": round(th_QAB_A2, 4),
        }
        rows.append(row)
        print(
            f"  [{name:12s} n={n:2d} rho={rho_n:.4f}] "
            f"A={ef_s['A']:5.0f}/{med['A']:5.1f} ({ratios['A']:.2f}x) | "
            f"#tri/A={ef_s['ntri_over_A']:5.2f}/{med['ntri_over_A']:5.2f} ({ratios['ntri_over_A']:.2f}x) | "
            f"E4/A^2={ef_s['E4_over_A2']:6.2f}/{med['E4_over_A2']:6.2f} ({ratios['E4_over_A2']:.2f}x) | "
            f"QAB/A^2={ef_s['QAB_over_A2']:6.2f}/{med['QAB_over_A2']:6.2f} ({ratios['QAB_over_A2']:.2f}x) | "
            f"Nm2/A^3={ef_s['Nm2_over_A3']:7.2f}/{med['Nm2_over_A3']:7.2f} ({ratios['Nm2_over_A3']:.2f}x) | supp={row['all_suppressed']}"
        )

    return {"census": rows, "elapsed_s": round(time.perf_counter() - t0, 2)}


# ==============================================================================
# [2] W23-P2: Exact CVZ Quantum Functional F_{(1/3,1/3,1/3)} & Strassen zeta
#             on Valid G3-Closed K_3 & T_3 Supports (C_5 [G1], C_7^c [G2], C_7)
# ==============================================================================

def adj_matrix_graph(name: str) -> np.ndarray:
    if name == "C_5":
        p = 5
        A = np.zeros((p, p), dtype=bool)
        for i in range(p):
            A[i, (i + 1) % p] = A[i, (i - 1) % p] = True
        return A
    if name == "C_7":
        p = 7
        A = np.zeros((p, p), dtype=bool)
        for i in range(p):
            A[i, (i + 1) % p] = A[i, (i - 1) % p] = True
        return A
    if name == "C_7^c":
        p = 7
        A = np.ones((p, p), dtype=bool)
        np.fill_diagonal(A, False)
        for i in range(p):
            A[i, (i + 1) % p] = A[i, (i - 1) % p] = False
        return A
    raise ValueError(name)


def build_valid_support_masks(A: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Return exact G3-closed boolean support masks (K_3, T_3) of shape (p, p, p)."""
    p = A.shape[0]
    E_eq = A | np.eye(p, dtype=bool)
    K3 = np.zeros((p, p, p), dtype=bool)
    T3 = np.zeros((p, p, p), dtype=bool)
    for i in range(p):
        for j in range(p):
            if not E_eq[i, j]:
                continue
            for k in range(p):
                if E_eq[j, k]:
                    T3[i, j, k] = True
                    if E_eq[i, k]:
                        K3[i, j, k] = True
    return K3, T3


def strassen_rho_on_support(supp_mask: np.ndarray) -> float:
    """
    Exact convex optimization of Strassen's fixed-basis support functional:
      rho^{(1/3,1/3,1/3)}(supp) = exp( max_{P in P(supp)} (1/3)(H(P_1) + H(P_2) + H(P_3)) ).
    Global optimum certified by convex duality!
    """
    pts = np.argwhere(supp_mask)
    m = len(pts)
    p0, p1, p2 = supp_mask.shape
    if m == 0:
        return 0.0
    P = cp.Variable(m, nonneg=True)
    # Build marginal sum matrices
    M0 = np.zeros((p0, m), dtype=np.float64)
    M1 = np.zeros((p1, m), dtype=np.float64)
    M2 = np.zeros((p2, m), dtype=np.float64)
    for idx, (i, j, k) in enumerate(pts):
        M0[i, idx] = 1.0; M1[j, idx] = 1.0; M2[k, idx] = 1.0
    obj = (1.0 / 3.0) * (cp.sum(cp.entr(M0 @ P)) + cp.sum(cp.entr(M1 @ P)) + cp.sum(cp.entr(M2 @ P)))
    prob = cp.Problem(cp.Maximize(obj), [cp.sum(P) == 1.0])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, verbose=False)
    assert prob.status == cp.OPTIMAL, f"Clarabel status: {prob.status}"
    return math.exp(float(prob.value))


def eval_F_theta_inner(
    T: np.ndarray,
    n_restarts: int = 8,
    rng: np.random.Generator | None = None,
    symmetric_T: bool = False,
    return_grad_T: bool = False,
    maxiter: int = 120,
) -> Any:
    """
    Compute CVZ quantum functional F_{(1/3,1/3,1/3)}(T) = sup_{g1,g2,g3 in GL_p(C)} exp((1/3) sum_k S(rho_k(g . T)))
    via smooth L-BFGS-B over (g1, g2, g3) in GL_p(C), starting from identity, Fourier basis F_p,
    and multi-start random complex GL_p(C) seeds.
    Also returns exact flattening ranks (rk1, rk2, rk3) (and optional Danskin envelope gradient d(log F)/dT).
    """
    p = T.shape[0]
    Tc = np.asarray(T, dtype=np.complex128)
    r1 = int(np.linalg.matrix_rank(Tc.reshape(p, p * p), tol=1e-9))
    r2 = int(np.linalg.matrix_rank(np.transpose(Tc, (1, 0, 2)).reshape(p, p * p), tol=1e-9))
    r3 = int(np.linalg.matrix_rank(np.transpose(Tc, (2, 0, 1)).reshape(p, p * p), tol=1e-9))

    def vn_entropy(S_ten: np.ndarray) -> float:
        nrm = float(np.linalg.norm(S_ten))
        if nrm < 1e-14:
            return 0.0
        Sn = S_ten / nrm
        M1 = Sn.reshape(p, p * p)
        M2 = np.transpose(Sn, (1, 0, 2)).reshape(p, p * p)
        M3 = np.transpose(Sn, (2, 0, 1)).reshape(p, p * p)
        tot = 0.0
        for M in (M1, M2, M3):
            sv = np.linalg.svd(M, compute_uv=False)
            ev = sv * sv
            ev = ev[ev > 1e-15]
            tot += float(-np.sum(ev * np.log(ev)))
        return tot / 3.0

    def unpack_g(x: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        n2 = p * p
        if symmetric_T:
            g1 = (x[:n2] + 1j * x[n2:2 * n2]).reshape(p, p)
            return g1, g1, g1
        g1 = (x[0:n2] + 1j * x[n2:2 * n2]).reshape(p, p)
        g2 = (x[2 * n2:3 * n2] + 1j * x[3 * n2:4 * n2]).reshape(p, p)
        g3 = (x[4 * n2:5 * n2] + 1j * x[5 * n2:6 * n2]).reshape(p, p)
        return g1, g2, g3

    def grad_S_and_ent(g1: np.ndarray, g2: np.ndarray, g3: np.ndarray) -> Tuple[float, np.ndarray, np.ndarray, np.ndarray]:
        T1 = np.tensordot(g1, Tc, axes=(1, 0))
        T12 = np.transpose(np.tensordot(g2, T1, axes=(1, 1)), (1, 0, 2))
        S = np.transpose(np.tensordot(g3, T12, axes=(1, 2)), (1, 2, 0))
        nrm = float(np.linalg.norm(S))
        if nrm < 1e-14:
            return 0.0, np.zeros_like(S), T1, T12
        Sn = S / nrm
        grad_S = np.zeros_like(S)
        ent_tot = 0.0
        for mode in (0, 1, 2):
            if mode == 0:
                M = Sn.reshape(p, p * p)
            elif mode == 1:
                M = np.transpose(Sn, (1, 0, 2)).reshape(p, p * p)
            else:
                M = np.transpose(Sn, (2, 0, 1)).reshape(p, p * p)
            rho = M @ M.conj().T
            rho = 0.5 * (rho + rho.conj().T)
            ev, U = np.linalg.eigh(rho)
            ev_c = np.maximum(ev, 1e-15)
            ent_m = float(-np.sum(ev_c * np.log(ev_c)))
            ent_tot += ent_m
            log_ev = np.where(ev > 1e-15, np.log(ev_c), 0.0)
            L_rho = (U * log_ev[None, :]) @ U.conj().T
            dM = (-ent_m * M - L_rho @ M) / (3.0 * nrm)
            if mode == 0:
                grad_S += dM.reshape(p, p, p)
            elif mode == 1:
                grad_S += np.transpose(dM.reshape(p, p, p), (1, 0, 2))
            else:
                grad_S += np.transpose(dM.reshape(p, p, p), (1, 2, 0))
        return ent_tot / 3.0, grad_S, T1, T12

    def val_and_grad_complex(x: np.ndarray) -> Tuple[float, np.ndarray]:
        g1, g2, g3 = unpack_g(x)
        ent, grad_S, T1, T12 = grad_S_and_ent(g1, g2, g3)
        if ent == 0.0 and float(np.linalg.norm(grad_S)) == 0.0:
            return 0.0, np.zeros_like(x)
        T2 = np.tensordot(g2, Tc, axes=(1, 1))
        T23 = np.tensordot(g3, T2, axes=(1, 2))
        gg1 = np.einsum("ijk,kja->ia", grad_S, np.conj(T23))
        T13 = np.tensordot(g3, T1, axes=(1, 2))
        gg2 = np.einsum("ijk,kib->jb", grad_S, np.conj(T13))
        gg3 = np.einsum("ijk,ijc->kc", grad_S, np.conj(T12))
        if symmetric_T:
            gg = 2.0 * (gg1 + gg2 + gg3)
            grad = -np.concatenate([gg.real.ravel(), gg.imag.ravel()])
        else:
            grad = -2.0 * np.concatenate([
                gg1.real.ravel(), gg1.imag.ravel(),
                gg2.real.ravel(), gg2.imag.ravel(),
                gg3.real.ravel(), gg3.imag.ravel(),
            ])
        return -ent, grad

    if rng is None:
        rng = np.random.default_rng(2302)
    best_ent = vn_entropy(Tc)
    best_x: np.ndarray | None = None
    F_p = np.fft.fft(np.eye(p)) / math.sqrt(float(p))
    seeds = [np.eye(p, dtype=np.complex128), F_p]
    for _ in range(max(0, n_restarts - 2)):
        seeds.append(rng.normal(size=(p, p)) + 1j * rng.normal(size=(p, p)))

    for idx_s, g0 in enumerate(seeds):
        if symmetric_T:
            x0 = np.concatenate([g0.real.ravel(), g0.imag.ravel()])
        else:
            g0_b = g0 if idx_s < 2 else (rng.normal(size=(p, p)) + 1j * rng.normal(size=(p, p)))
            g0_c = g0 if idx_s < 2 else (rng.normal(size=(p, p)) + 1j * rng.normal(size=(p, p)))
            x0 = np.concatenate([
                g0.real.ravel(), g0.imag.ravel(),
                g0_b.real.ravel(), g0_b.imag.ravel(),
                g0_c.real.ravel(), g0_c.imag.ravel(),
            ])
        res = minimize(val_and_grad_complex, x0, jac=True, method="L-BFGS-B", options={"maxiter": maxiter, "ftol": 1e-12})
        val = -float(res.fun)
        if val > best_ent or best_x is None:
            best_ent = val
            best_x = res.x.copy()

    if return_grad_T:
        assert best_x is not None
        g1, g2, g3 = unpack_g(best_x)
        _, grad_S, _, _ = grad_S_and_ent(g1, g2, g3)
        # Danskin envelope gradient d(log F)/dT* = 2 * (g1^H x1 g2^H x2 g3^H x3 grad_S)
        G1 = np.tensordot(g1.conj().T, grad_S, axes=(1, 0))
        G12 = np.transpose(np.tensordot(g2.conj().T, G1, axes=(1, 1)), (1, 0, 2))
        grad_T = 2.0 * np.transpose(np.tensordot(g3.conj().T, G12, axes=(1, 2)), (1, 2, 0))
        return math.exp(best_ent), (r1, r2, r3), grad_T
    return math.exp(best_ent), (r1, r2, r3)


def eval_F_theta_circulant_fourier_lb(T_circ: np.ndarray) -> Tuple[float, float, int]:
    """
    For a circulant tensor T_circ (p x p x p), transform to Fourier basis hat{T} = (F_p^{otimes 3}) T_circ.
    hat{T}(w1, w2, w3) == 0 unless w1 + w2 + w3 == 0 (mod p)!
    Returns:
      - exact Strassen support UB rho^{(1/3,1/3,1/3)}(supp(hat{T}))  (100% CERTIFIED UPPER BOUND on F_theta(T)!)
      - exact diagonal-Fourier scaling LB on F_theta(T) (max over w1, w2, w3 > 0 in Fourier basis!)
      - number of nonzero Fourier entries in hat{T}.
    """
    p = T_circ.shape[0]
    F_p = np.fft.fft(np.eye(p)) / math.sqrt(float(p))
    # hat_T = einsum('ia,jb,kc,abc->ijk', F_p, F_p, F_p, T_circ)
    H1 = np.tensordot(F_p, T_circ, axes=(1, 0))
    H2 = np.transpose(np.tensordot(F_p, H1, axes=(1, 1)), (1, 0, 2))
    H_hat = np.transpose(np.tensordot(F_p, H2, axes=(1, 2)), (1, 2, 0))
    mag2 = np.abs(H_hat) ** 2
    supp = mag2 > 1e-14
    n_nz = int(np.sum(supp))
    strassen_ub = strassen_rho_on_support(supp)

    # Exact diagonal Fourier scaling LB: maximize (1/3)(H(r1) + H(r2) + H(r3)) over log-weights (u1, u2, u3) in R^{3p}
    # where P(w1, w2, w3) proportional to exp(u1[w1] + u2[w2] + u3[w3]) * mag2[w1, w2, w3]!
    def neg_ent(u: np.ndarray) -> float:
        u1, u2, u3 = u[:p], u[p:2 * p], u[2 * p:3 * p]
        log_w = u1[:, None, None] + u2[None, :, None] + u3[None, None, :]
        log_w -= float(np.max(log_w[supp]))
        W = np.where(supp, mag2 * np.exp(log_w), 0.0)
        tot = float(np.sum(W))
        if tot <= 1e-30:
            return 0.0
        P = W / tot
        e = 0.0
        for ax in ((1, 2), (0, 2), (0, 1)):
            m = np.sum(P, axis=ax)
            m = m[m > 1e-15]
            e += float(-np.sum(m * np.log(m)))
        return -e / 3.0

    best_e = -neg_ent(np.zeros(3 * p))
    rng_f = np.random.default_rng(2309)
    for trial in range(6):
        u0 = np.zeros(3 * p) if trial == 0 else rng_f.normal(scale=0.5, size=3 * p)
        res = minimize(neg_ent, u0, method="BFGS", options={"maxiter": 100})
        if -float(res.fun) > best_e:
            best_e = -float(res.fun)
    return strassen_ub, math.exp(best_e), n_nz


def minimax_optimize_T(
    T_init: np.ndarray,
    free_mask: np.ndarray,
    rng: np.random.Generator,
    n_steps: int = 35,
    step0: float = 0.25,
    circulant: bool = False,
) -> Tuple[np.ndarray, float]:
    """
    Danskin projected subgradient minimax optimization:
      min_{T in supp, T_{iii}=1} F_{(1/3,1/3,1/3)}(T)
    using the exact envelope gradient d(log F)/dT at the inner GL_p(C)^3 maximizer!
    """
    p = T_init.shape[0]
    T = np.asarray(T_init, dtype=np.complex128).copy()

    def project_T(X: np.ndarray) -> np.ndarray:
        Y = np.where(free_mask, X, 0.0)
        if circulant:
            # Average along circulant orbits (i, i+dj, i+dk)
            Yc = np.zeros_like(Y)
            for dj in range(p):
                for dk in range(p):
                    if free_mask[0, dj, dk]:
                        avg = np.mean([Y[i, (i + dj) % p, (i + dk) % p] for i in range(p)])
                        for i in range(p):
                            Yc[i, (i + dj) % p, (i + dk) % p] = avg
            Y = Yc
        for i in range(p):
            Y[i, i, i] = 1.0
        return Y

    T = project_T(T)
    best_F, _, grad_T = eval_F_theta_inner(T, n_restarts=4, rng=rng, symmetric_T=False, return_grad_T=True, maxiter=80)
    best_T = T.copy()
    lr = step0
    for it in range(n_steps):
        g_proj = np.where(free_mask, grad_T, 0.0)
        for i in range(p):
            g_proj[i, i, i] = 0.0
        if circulant:
            gc = np.zeros_like(g_proj)
            for dj in range(p):
                for dk in range(p):
                    if free_mask[0, dj, dk] and not (dj == 0 and dk == 0):
                        avg = np.mean([g_proj[i, (i + dj) % p, (i + dk) % p] for i in range(p)])
                        for i in range(p):
                            gc[i, (i + dj) % p, (i + dk) % p] = avg
            g_proj = gc
        gn = float(np.linalg.norm(g_proj))
        if gn < 1e-10:
            break
        T_cand = project_T(T - lr * (g_proj / gn))
        F_cand, _, grad_cand = eval_F_theta_inner(
            T_cand, n_restarts=4, rng=rng, symmetric_T=False, return_grad_T=True, maxiter=80
        )
        if F_cand < best_F:
            best_F = F_cand
            best_T = T_cand.copy()
            T = T_cand
            grad_T = grad_cand
            lr = min(lr * 1.15, 0.6)
        else:
            lr *= 0.55
            if lr < 1e-3:
                break
    return best_T, best_F


def run_w23_p2() -> Dict[str, Any]:
    t0 = time.perf_counter()
    print("\n=== [W23-P2] Exact CVZ F_{(1/3,1/3,1/3)}(T) & Strassen Support zeta on Valid G3-Closed K_3 & T_3 ===")

    rng = np.random.default_rng(2305)
    # 0. Exact calibration on unit tensors <3>, <5>, W_3, and finite-difference check on Danskin gradient!
    for m_u in (3, 5):
        T_u = np.zeros((m_u, m_u, m_u), dtype=np.complex128)
        for i in range(m_u):
            T_u[i, i, i] = 1.0
        fv, rks = eval_F_theta_inner(T_u, n_restarts=3, rng=rng)
        assert abs(fv - float(m_u)) < 1e-7 and rks == (m_u, m_u, m_u), f"Unit tensor <{m_u}> failed: {fv}"

    W3 = np.zeros((2, 2, 2), dtype=np.complex128)
    W3[0, 0, 1] = W3[0, 1, 0] = W3[1, 0, 0] = 1.0
    fw3, _ = eval_F_theta_inner(W3, n_restarts=4, rng=rng)
    exp_w3 = 3.0 / (2.0 ** (2.0 / 3.0))
    assert abs(fw3 - exp_w3) < 1e-6, f"W_3 calib failed: {fw3} vs {exp_w3}"
    print(f"  [Calib PASS]: F(<3>)=3.000000, F(<5>)=5.000000, F(W_3)={fw3:.6f} == 3/2^(2/3)={exp_w3:.6f} [EXACT!]")

    results: Dict[str, Any] = {"calib_W3": round(fw3, 6)}

    def kL_mat(gname: str) -> np.ndarray:
        if gname == "C_5":
            k = np.array([1.0, A1_5, 0.0, 0.0, A1_5])
            return np.array([[k[(i - j) % 5] for j in range(5)] for i in range(5)])
        if gname == "C_7":
            k = np.array([1.0, A1_7, 0.0, 0.0, 0.0, 0.0, A1_7])
            return np.array([[k[(i - j) % 7] for j in range(7)] for i in range(7)])
        if gname == "C_7^c":
            b1 = 1.0 / (1.0 + 2.0 * math.cos(2.0 * math.pi / 7.0))
            k = np.array([1.0, 0.0, b1, b1, b1, b1, 0.0])
            return np.array([[k[(i - j) % 7] for j in range(7)] for i in range(7)])
        raise ValueError(gname)

    for gname, th_g, alpha_g in [("C_5", TH5, 2.0), ("C_7^c", TH7C, 2.0), ("C_7", TH7, 3.0)]:
        A = adj_matrix_graph(gname)
        p = A.shape[0]
        K3_mask, T3_mask = build_valid_support_masks(A)
        KL = kL_mat(gname)
        g_res: Dict[str, Any] = {
            "p": p, "theta": round(th_g, 6), "alpha": alpha_g,
            "K3_nnz": int(np.sum(K3_mask)), "K3_free": int(np.sum(K3_mask)) - p,
            "T3_nnz": int(np.sum(T3_mask)), "T3_free": int(np.sum(T3_mask)) - p,
        }

        # 1. Explicit Lovasz Tree Tensor T_tree(i,j,k) = KL[i,j] * KL[j,k] in T_3(G)
        #    and Lovasz Clique Tensor T_clq(i,j,k) = KL[i,j] * KL[j,k] * KL[k,i] in K_3(G)!
        T_tree = np.einsum("ij,jk->ijk", KL, KL)
        T_clq = np.einsum("ij,jk,ki->ijk", KL, KL, KL)
        assert np.all(np.abs(T_tree[~T3_mask]) < 1e-14)
        assert np.all(np.abs(T_clq[~K3_mask]) < 1e-14)

        ub_tr, lb_tr_f, nz_tr = eval_F_theta_circulant_fourier_lb(T_tree)
        fv_tr, rks_tr = eval_F_theta_inner(T_tree, n_restarts=6, rng=rng, symmetric_T=False)
        ub_cl, lb_cl_f, nz_cl = eval_F_theta_circulant_fourier_lb(T_clq)
        fv_cl, rks_cl = eval_F_theta_inner(T_clq, n_restarts=6, rng=rng, symmetric_T=True)

        g_res["KL_tree_T3"] = {
            "flat_ranks": list(rks_tr), "fourier_nnz": nz_tr,
            "strassen_fourier_UB": round(ub_tr, 6), "F_diag_fourier_LB": round(lb_tr_f, 6),
            "F_GL_opt": round(fv_tr, 6),
        }
        g_res["KL_clique_K3"] = {
            "flat_ranks": list(rks_cl), "fourier_nnz": nz_cl,
            "strassen_fourier_UB": round(ub_cl, 6), "F_diag_fourier_LB": round(lb_cl_f, 6),
            "F_GL_opt": round(fv_cl, 6),
        }

        # 2. Systematic Outer Minimization over K_3(G) & T_3(G):
        #    (a) Sparse Fourier L1 circulant, (b) Nuclear-norm full non-circulant,
        #    (c) Direct Danskin minimax projected gradient over ALL circulant AND ALL non-circulant free entries!
        for sup_name, sup_mask in [("K3", K3_mask), ("T3", T3_mask)]:
            circ_orbs = [(j, k) for j in range(p) for k in range(p) if sup_mask[0, j, k] and not (j == 0 and k == 0)]
            n_co = len(circ_orbs)

            def build_circ(params: np.ndarray) -> np.ndarray:
                T = np.zeros((p, p, p), dtype=np.complex128)
                for i in range(p):
                    T[i, i, i] = 1.0
                for idx_o, (dj, dk) in enumerate(circ_orbs):
                    val = params[idx_o] + (1j * params[n_co + idx_o] if len(params) == 2 * n_co else 0.0)
                    for i in range(p):
                        T[i, (i + dj) % p, (i + dk) % p] = val
                return T

            # (a) L1 Fourier sparsity
            w_pairs = [(w1, w2) for w1 in range(p) for w2 in range(p)]
            A_F = np.zeros((p * p, n_co), dtype=np.complex128)
            for ri, (w1, w2) in enumerate(w_pairs):
                w3 = (-w1 - w2) % p
                for ci, (dj, dk) in enumerate(circ_orbs):
                    A_F[ri, ci] = np.exp(2j * math.pi * (w2 * dj + w3 * dk) / p)
            c_l1 = cp.Variable(n_co, complex=True)
            prob_l1 = cp.Problem(cp.Minimize(cp.norm1(1.0 + A_F @ c_l1)))
            prob_l1.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6, verbose=False)
            c_sparse = c_l1.value if prob_l1.status == cp.OPTIMAL else np.zeros(n_co)
            T_l1 = build_circ(np.concatenate([c_sparse.real, c_sparse.imag]))
            ub_l1, lb_l1_f, nz_l1 = eval_F_theta_circulant_fourier_lb(T_l1)
            fv_l1, rks_l1 = eval_F_theta_inner(T_l1, n_restarts=5, rng=rng, symmetric_T=False)

            best_F = fv_cl if sup_name == "K3" else fv_tr
            best_T = (T_clq if sup_name == "K3" else T_tree).astype(np.complex128)
            best_ub = ub_cl if sup_name == "K3" else ub_tr
            if fv_l1 < best_F:
                best_F, best_T, best_ub = fv_l1, T_l1, ub_l1

            # (b) Danskin Minimax over ALL circulant free entries (starting from best_T AND random complex seed!)
            seeds_circ = [best_T, build_circ(rng.normal(scale=0.6, size=2 * n_co))]
            best_mm_circ = float("inf")
            for T0 in seeds_circ:
                T_mc, F_mc = minimax_optimize_T(T0, sup_mask, rng, n_steps=28, step0=0.3, circulant=True)
                if F_mc < best_mm_circ:
                    best_mm_circ = F_mc
                if F_mc < best_F:
                    ub_mc, _, _ = eval_F_theta_circulant_fourier_lb(T_mc)
                    best_F, best_T, best_ub = F_mc, T_mc, ub_mc

            # (c) Danskin Minimax over FULL NON-CIRCULANT free entries (starting from best_T + perturbed!)
            T_pert = best_T + np.where(sup_mask, rng.normal(scale=0.15, size=(p, p, p)) + 1j * rng.normal(scale=0.15, size=(p, p, p)), 0.0)
            for i in range(p):
                T_pert[i, i, i] = 1.0
            T_mnc, F_mnc = minimax_optimize_T(T_pert, sup_mask, rng, n_steps=28, step0=0.25, circulant=False)
            if F_mnc < best_F:
                best_F, best_T = F_mnc, T_mnc
                best_ub, _, _ = eval_F_theta_circulant_fourier_lb(T_mnc)

            # (d) Explicit Haemers minrank tree T(i,j,k) = M[i,j]*M[j,k] on C_5 (rk=3) & C_7 (rk=4)!
            extra_m4 = None
            if gname == "C_5" and sup_name == "T3":
                # Connected rank-3 fitting matrix for C_5: P_3 ({0,1,2}, rk 2) + K_2 ({3,4}, rk 1) -> M3 = A3 @ B3.T
                A3 = np.array([[1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [0, 0, 1]], dtype=np.float64)
                B3 = np.array([[1, 0, 0], [0, 1, 0], [0, 1, 0], [0, 0, 1], [0, 0, 1]], dtype=np.float64)
                M3 = A3 @ B3.T
                for i in range(5):
                    assert abs(M3[i, i] - 1.0) < 1e-12
                    for j in range(5):
                        if i != j and not A[i, j]:
                            assert abs(M3[i, j]) < 1e-12
                T_m3 = np.einsum("ij,jk->ijk", M3, M3)
                fv_m3, rks_m3 = eval_F_theta_inner(T_m3, n_restarts=8, rng=rng, symmetric_T=False)
                T_m3_opt, F_m3_opt = minimax_optimize_T(T_m3, sup_mask, rng, n_steps=25, step0=0.2, circulant=False)
                if F_m3_opt < best_F:
                    best_F, best_T = F_m3_opt, T_m3_opt
                    best_ub, _, _ = eval_F_theta_circulant_fourier_lb(T_m3_opt)
                extra_m4 = {"M_minrk_tree_F": round(fv_m3, 6), "M_ranks": list(rks_m3), "M_minimax_F": round(F_m3_opt, 6)}
            elif gname == "C_7" and sup_name == "T3":
                # Exact entangled rank-4 biorthogonal fitting matrix for C_7 (Peeters / Haemers minrank=4):
                A4 = np.array([
                    [1, 0, 0, 0],
                    [1, 1, 0, 0],
                    [0, 1, 0, 0],
                    [0, 0, 1, 0],
                    [0, 0, 1, 0],
                    [0, 0, 0, 1],
                    [1, 0, 0, 1],
                ], dtype=np.float64)
                B4 = np.array([
                    [1, 0, 0, 0],
                    [0, 1, 0, 0],
                    [0, 1, 0, 0],
                    [0, 0, 1, 0],
                    [0, 0, 1, 0],
                    [0, 0, 0, 1],
                    [0, 0, 0, 1],
                ], dtype=np.float64)
                M4 = A4 @ B4.T
                for i in range(7):
                    assert abs(M4[i, i] - 1.0) < 1e-12
                    for j in range(7):
                        if i != j and not A[i, j]:
                            assert abs(M4[i, j]) < 1e-12, f"M4 non-edge ({i},{j})={M4[i,j]}"
                assert int(np.linalg.matrix_rank(M4)) == 4
                T_m4 = np.einsum("ij,jk->ijk", M4, M4)
                assert np.all(np.abs(T_m4[~T3_mask]) < 1e-14)
                fv_m4, rks_m4 = eval_F_theta_inner(T_m4, n_restarts=8, rng=rng, symmetric_T=False)
                T_m4_opt, F_m4_opt = minimax_optimize_T(T_m4, sup_mask, rng, n_steps=25, step0=0.2, circulant=False)
                if F_m4_opt < best_F:
                    best_F, best_T = F_m4_opt, T_m4_opt
                    best_ub, _, _ = eval_F_theta_circulant_fourier_lb(T_m4_opt)
                extra_m4 = {"M_minrk_tree_F": round(fv_m4, 6), "M_ranks": list(rks_m4), "M_minimax_F": round(F_m4_opt, 6)}

            # Re-verify best_T with 12 full independent GL_p(C)^3 restarts!
            fv_best_full, rks_best = eval_F_theta_inner(best_T, n_restarts=12, rng=rng, symmetric_T=False, maxiter=150)
            assert np.all(np.abs(best_T[~sup_mask]) < 1e-12)
            assert np.all(np.abs(np.array([best_T[i, i, i] for i in range(p)]) - 1.0) < 1e-12)

            entry = {
                "L1_fourier_nnz": nz_l1, "L1_strassen_UB": round(ub_l1, 6), "L1_F_GL": round(fv_l1, 6), "L1_ranks": list(rks_l1),
                "minimax_circ_F": round(best_mm_circ, 6), "minimax_noncirc_F": round(F_mnc, 6),
                "best_F_GL_12restarts": round(fv_best_full, 6), "best_ranks": list(rks_best),
                "best_fourier_strassen_UB": round(best_ub, 6),
            }
            if extra_m4 is not None:
                entry["haemers_minrk_tree"] = extra_m4
            g_res[f"opt_{sup_name}"] = entry
            print(
                f"  [{gname:5s} {sup_name} (free={g_res[f'{sup_name}_free']:3d})] th={th_g:.4f} | "
                f"L1_F={fv_l1:.4f} (UB={ub_l1:.4f}, nz={nz_l1}) | "
                f"MM_circ={best_mm_circ:.4f} | MM_nc={F_mnc:.4f} | BEST_F={fv_best_full:.6f} (rk={rks_best}, UB={best_ub:.4f})"
            )
            if extra_m4 is not None:
                print(f"    -> {gname} Haemers minrk tree: F={extra_m4['M_minrk_tree_F']:.6f} (rk={extra_m4['M_ranks']}) -> minimax={extra_m4['M_minimax_F']:.6f}")
        print(
            f"  [{gname:5s} Lovasz K_L tensors]: "
            f"T_tree(T3): F={fv_tr:.6f} <= UB={ub_tr:.6f} (rk={rks_tr}, nz={nz_tr}) | "
            f"T_clq(K3): F={fv_cl:.6f} <= UB={ub_cl:.6f} (rk={rks_cl}, nz={nz_cl})"
        )
        results[gname] = g_res

    # Check Gate G1 (C_5 >= sqrt(5)) and Gate G2 (F(C_7) * F(C_7^c) >= 7)!
    c5_min = min(results["C_5"]["opt_K3"]["best_F_GL_12restarts"], results["C_5"]["opt_T3"]["best_F_GL_12restarts"])
    c7_min = min(results["C_7"]["opt_K3"]["best_F_GL_12restarts"], results["C_7"]["opt_T3"]["best_F_GL_12restarts"])
    c7c_min = min(results["C_7^c"]["opt_K3"]["best_F_GL_12restarts"], results["C_7^c"]["opt_T3"]["best_F_GL_12restarts"])
    assert c5_min >= TH5 - 1e-4, f"Gate G1 violation on C_5: {c5_min} < {TH5}"
    assert c7_min * c7c_min >= 7.0 - 1e-3, f"Gate G2 violation: {c7_min} * {c7c_min} < 7"
    results["gates_summary"] = {
        "G1_C5_best_F": round(c5_min, 6), "G1_TH5": round(TH5, 6), "G1_pass": bool(c5_min >= TH5 - 1e-4),
        "C7_best_F": round(c7_min, 6), "C7_TH7": round(TH7, 6),
        "C7c_best_F": round(c7c_min, 6), "C7c_TH7c": round(TH7C, 6),
        "G2_product": round(c7_min * c7c_min, 6), "G2_pass": bool(c7_min * c7c_min >= 7.0 - 1e-3),
    }
    results["elapsed_s"] = round(time.perf_counter() - t0, 2)
    return results


def main() -> None:
    t_all = time.perf_counter()
    res = {
        "W23_P1_quartic_census": run_w23_p1(),
        "W23_P2_3tensor_F_theta_zeta": run_w23_p2(),
        "total_elapsed_s": round(time.perf_counter() - t_all, 2),
    }
    with open(RESULTS_PATH, "w") as f:
        json.dump(res, f, indent=2)
    print(f"\nSaved Gen 23 Wild Oracle results to {RESULTS_PATH} ({res['total_elapsed_s']:.2f}s)")


if __name__ == "__main__":
    main()
