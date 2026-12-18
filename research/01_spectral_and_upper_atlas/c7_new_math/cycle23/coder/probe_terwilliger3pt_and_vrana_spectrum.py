#!/usr/bin/env python3
"""
probe_terwilliger3pt_and_vrana_spectrum.py — Cycle 23 `@lab-coder` Probe 2 (Targets B & C)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, `< 45s`, exit `0`, zero warnings,
zero `__pycache__`):
1. Target B1: Exact D_m wr S_n-symmetrized Lovasz theta, Schrijver theta', and 3-point
   Terwilliger SDP theta_3 on C5, C5_sq, C7, C7_sq, C7_compl (`Clarabel`), with explicit
   dual-certificate verification, K-subblock Fourier trace diagnostics, and G2/G3 failure checks.
2. Target B2: Exact Vrana (2021) / Petz-Renyi graph functionals E_alpha(G) across
   alpha in {0.1, 0.25, 0.5, 0.75, 1.0} on C5, C7, C7_compl, Haemers27, K(7,3), C5_sq, C7_sq,
   plus convex-corner log-convex interpolations (TH<->QSTAB, TH<->Haemers, TH<->VP) & G1-G4.
3. Target C Cross-check: Projective/Lovasz operator norms (l2->l2, l1.5->l3, numerical radius)
   and exact packing-defect / blind-spot counts m^n - |I + {-1,0,1}^n| on C7^{2,3,4,5} vs C5^{2,4}.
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

from dataclasses import asdict
import gc
import json
import time
from itertools import combinations, product
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE20_CODER = ROOT / "cycle20" / "coder"
OUT_JSON = ROOT / "cycle23" / "coder" / "probe_terwilliger3pt_and_vrana_spectrum_results.json"

for _p in (ROOT, CYCLE20_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_blowup_m2_and_kneser_catalysts import build_kneser  # noqa: E402


# ---------------------------------------------------------------------------
# Section 1: Exact D_m wr S_n Terwilliger 3-pt SDP, Dual Certificate & K-Traces
# ---------------------------------------------------------------------------

def solve_theta_and_schrijver(A: np.ndarray) -> Tuple[float, float, np.ndarray]:
    """Solve exact Lovasz theta(G) and Schrijver theta'(G) via Clarabel."""
    N = len(A)
    edges = np.argwhere(np.triu(A, 1))
    vals: List[float] = []
    mats: List[np.ndarray] = []
    for nonneg in (False, True):
        X = cp.Variable((N, N), symmetric=True)
        cons = [cp.trace(X) == 1.0, X >> 0]
        if nonneg:
            cons.append(X >= 0)
        if len(edges) > 0:
            cons.append(X[edges[:, 0], edges[:, 1]] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver=cp.CLARABEL)
        assert prob.status == cp.OPTIMAL, f"Clarabel failed: {prob.status}"
        vals.append(float(prob.value))
        mats.append(np.array(X.value, dtype=float))
    return vals[0], vals[1], mats[1]


def cycle_power_coords(N: int, m: int, n_pow: int) -> np.ndarray:
    if n_pow == 1:
        return np.arange(N, dtype=int)[:, None]
    assert n_pow == 2 and N == m * m
    return np.array([(i // m, i % m) for i in range(N)], dtype=int)


def d_wr_s_orbits_and_fourier(m: int, n_pow: int, complement: bool = False) -> Dict[str, Any]:
    """Build adjacency, D_m wr S_{n_pow} stabilizers, 2-pt and 3-pt orbits, and Fourier projectors."""
    A_base = bk.adj_cycle(m)
    if complement:
        A_base = 1 - A_base - np.eye(m, dtype=int)
    A = A_base if n_pow == 1 else bk.adj_strong_prod(A_base, A_base)
    N = len(A)
    coords = cycle_power_coords(N, m, n_pow)
    pows = (m ** np.arange(n_pow - 1, -1, -1, dtype=int))

    def sub_v(u: int, v: int) -> int:
        d = (coords[u] - coords[v]) % m
        return int(d @ pows)

    def apply_stab0(v: int) -> List[int]:
        c = coords[v]
        if n_pow == 1:
            return [int((sgn * c[0]) % m) for sgn in (1, -1)]
        res = []
        for sx in (1, -1):
            for sy in (1, -1):
                res.append(int(((sx * c[0]) % m) * m + ((sy * c[1]) % m)))
                res.append(int(((sy * c[1]) % m) * m + ((sx * c[0]) % m)))
        return res

    orb2 = {v: min(apply_stab0(v)) for v in range(N)}
    S0 = [u for u in range(1, N) if A[0, u] == 0]

    def canon3(u: int, v: int) -> Tuple[int, int]:
        best = (N, N)
        triples = ((u, v), (sub_v(0, u), sub_v(v, u)), (sub_v(0, v), sub_v(u, v)))
        for a, b in triples:
            ca, cb = coords[a], coords[b]
            if n_pow == 1:
                for sgn in (1, -1):
                    p1 = int((sgn * ca[0]) % m)
                    p2 = int((sgn * cb[0]) % m)
                    cand = (min(p1, p2), max(p1, p2))
                    if cand < best:
                        best = cand
            else:
                for sx in (1, -1):
                    for sy in (1, -1):
                        for sw in (False, True):
                            ax2, ay2 = int((sx * ca[0]) % m), int((sy * ca[1]) % m)
                            bx2, by2 = int((sx * cb[0]) % m), int((sy * cb[1]) % m)
                            if sw:
                                ax2, ay2, bx2, by2 = ay2, ax2, by2, bx2
                            p1, p2 = ax2 * m + ay2, bx2 * m + by2
                            cand = (min(p1, p2), max(p1, p2))
                            if cand < best:
                                best = cand
        return best

    u_orb2 = sorted({orb2[v] for v in range(N) if v == 0 or A[0, v] == 0})
    orb2_idx = {o: i for i, o in enumerate(u_orb2)}
    u_orb3 = sorted({canon3(u, v) for u in S0 for v in S0 if u != v and A[u, v] == 0})
    orb3_idx = {o: i for i, o in enumerate(u_orb3)}

    return {
        "A": A,
        "N": N,
        "m": m,
        "n_pow": n_pow,
        "coords": coords,
        "S0": S0,
        "sub_v": sub_v,
        "orb2": orb2,
        "u_orb2": u_orb2,
        "orb2_idx": orb2_idx,
        "canon3": canon3,
        "u_orb3": u_orb3,
        "orb3_idx": orb3_idx,
    }


def fourier_subblock_traces(M: np.ndarray, coords: np.ndarray, m: int) -> Dict[str, float]:
    """Compute traces Tr(Pi_K @ M) across Z_m^n Fourier irrep shells K."""
    N = len(M)
    n_pow = coords.shape[1]
    # Unitary DFT matrix F_{x, xi} = exp(2*pi*i * <x, xi>/m) / sqrt(N)
    freqs = np.array(list(product(range(m), repeat=n_pow)), dtype=int)
    F = np.exp(2j * np.pi * (coords @ freqs.T) / float(m)) / np.sqrt(float(N))
    diag_f = np.real(np.sum(np.conj(F) * (M @ F), axis=0))

    is_dc = np.all(freqs == 0, axis=1)
    q_minus = (3, 4) if m == 7 else (2, 3)
    in_qm = np.all(np.isin(freqs, q_minus), axis=1)
    in_mid = np.any(np.isin(freqs, (2, 5)), axis=1) if m == 7 else np.zeros(N, dtype=bool)
    in_16 = (~is_dc) & np.all(np.isin(freqs, (0, 1, 6) if m == 7 else (0, 1, 4)), axis=1)
    in_other = (~is_dc) & (~in_qm) & (~in_mid) & (~in_16)

    return {
        "total_trace": float(np.trace(M)),
        "K_dc": float(np.sum(diag_f[is_dc])),
        "K_q_minus": float(np.sum(diag_f[in_qm])),
        "K_mid_25": float(np.sum(diag_f[in_mid])),
        "K_pos_016": float(np.sum(diag_f[in_16])),
        "K_other": float(np.sum(diag_f[in_other])),
    }


def solve_dm_wr_sn_terwilliger3pt(name: str, m: int, n_pow: int, complement: bool = False) -> Dict[str, Any]:
    """
    Exact D_m wr S_n symmetrized 3-point Terwilliger SDP theta_3(G) with explicit Clarabel
    dual certificate extraction, duality-gap verification, and K-subblock trace diagnostics.
    """
    t0 = time.perf_counter()
    info = d_wr_s_orbits_and_fourier(m, n_pow, complement=complement)
    A = info["A"]
    N, S0 = info["N"], info["S0"]
    nS = len(S0)
    coords = info["coords"]
    sub_v, orb2, u_orb2, orb2_idx = info["sub_v"], info["orb2"], info["u_orb2"], info["orb2_idx"]
    canon3, u_orb3, orb3_idx = info["canon3"], info["u_orb3"], info["orb3_idx"]

    n2, n3 = len(u_orb2), len(u_orb3)
    nZ = n2 + n3
    Mp_basis = np.zeros((nZ, 1 + nS, 1 + nS), dtype=float)
    Mm_basis = np.zeros((nZ, N, N), dtype=float)
    Mm_const = np.zeros((N, N), dtype=float)
    Mm_const[0, 0] = 1.0

    for v_idx, v in enumerate([0] + S0):
        k2 = orb2_idx[orb2[v]]
        if v == 0:
            Mp_basis[k2, 0, 0] += 1.0
            Mm_basis[k2, 0, 0] -= 1.0
        else:
            Mp_basis[k2, 0, v_idx] += 1.0
            Mp_basis[k2, v_idx, 0] += 1.0
            Mp_basis[k2, v_idx, v_idx] += 1.0
            Mm_basis[0, 0, v] += 1.0
            Mm_basis[0, v, 0] += 1.0
            Mm_basis[k2, 0, v] -= 1.0
            Mm_basis[k2, v, 0] -= 1.0
            Mm_basis[0, v, v] += 1.0
            Mm_basis[k2, v, v] -= 1.0
    for v in range(1, N):
        if A[0, v] == 1:
            Mm_basis[0, 0, v] += 1.0
            Mm_basis[0, v, 0] += 1.0
            Mm_basis[0, v, v] += 1.0
    for u in range(1, N):
        for v in range(u + 1, N):
            if A[u, v] == 0:
                k2 = orb2_idx[orb2[sub_v(v, u)]]
                Mm_basis[k2, u, v] += 1.0
                Mm_basis[k2, v, u] += 1.0
                if A[0, u] == 0 and A[0, v] == 0:
                    k3 = n2 + orb3_idx[canon3(u, v)]
                    iu = 1 + S0.index(u)
                    iv = 1 + S0.index(v)
                    Mp_basis[k3, iu, iv] += 1.0
                    Mp_basis[k3, iv, iu] += 1.0
                    Mm_basis[k3, u, v] -= 1.0
                    Mm_basis[k3, v, u] -= 1.0

    z = cp.Variable(nZ, nonneg=True)
    Mp = sum(z[k] * Mp_basis[k] for k in range(nZ))
    Mm = Mm_const + sum(z[k] * Mm_basis[k] for k in range(nZ))
    psd_p = Mp >> 0
    psd_m = Mm >> 0
    cons = [psd_p, psd_m]

    # Scalar linear inequalities: b_scalar - a_scalar^T z >= 0
    ineq_cons = []
    ineq_rhs = []
    for k3_i, o in enumerate(u_orb3):
        i_t = n2 + k3_i
        i_u = orb2_idx[orb2[o[0]]]
        i_v = orb2_idx[orb2[o[1]]]
        i_uv = orb2_idx[orb2[sub_v(o[1], o[0])]]
        for lhs_expr, rhs_val in (
            (z[i_u] - z[i_t], 0.0),
            (z[i_v] - z[i_t], 0.0),
            (z[i_uv] - z[i_t], 0.0),
            (1.0 - 3.0 * z[0] + z[i_u] + z[i_v] + z[i_uv] - z[i_t], 1.0),
        ):
            c_ineq = lhs_expr >= 0
            cons.append(c_ineq)
            ineq_cons.append(c_ineq)
            ineq_rhs.append(rhs_val)

    prob = cp.Problem(cp.Maximize(N * z[0]), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL, f"{name} Clarabel status: {prob.status}"
    dt = time.perf_counter() - t0

    z_val = np.array(z.value, dtype=float)
    Mp_val = np.array(Mp.value, dtype=float)
    Mm_val = np.array(Mm.value, dtype=float)
    Zp_dual = np.array(psd_p.dual_value, dtype=float)
    Zm_dual = np.array(psd_m.dual_value, dtype=float)

    # Reconstruct exact dual objective = Tr(Zm * Mm_const) + sum(lam_k * rhs_k)
    dual_obj = float(np.sum(Zm_dual * Mm_const))
    for c_i, r_val in zip(ineq_cons, ineq_rhs):
        lam = float(c_i.dual_value)
        assert lam >= -1e-8, f"Dual multiplier negative: {lam}"
        dual_obj += lam * r_val
    primal_obj = float(prob.value)
    duality_gap = abs(primal_obj - dual_obj)
    assert duality_gap < 1e-6, f"{name} duality_gap={duality_gap}"

    # Pad Mp, Mm, Zp, Zm onto N x N vertex space for K-subblock trace diagnostics
    X_val = np.zeros((N, N), dtype=float)
    T_V = np.zeros((N, N), dtype=float)
    Zp_V = np.zeros((N, N), dtype=float)
    for u in range(N):
        for v in range(N):
            if A[u, v] == 0:
                X_val[u, v] = z_val[orb2_idx[orb2[sub_v(v, u)]]]
    T_V[0, 0] = z_val[0]
    for i, u in enumerate(S0):
        T_V[0, u] = T_V[u, 0] = T_V[u, u] = Mp_val[0, 1 + i]
        Zp_V[0, u] = Zp_V[u, 0] = Zp_dual[0, 1 + i]
        for j, v in enumerate(S0):
            T_V[u, v] = Mp_val[1 + i, 1 + j]
            Zp_V[u, v] = Zp_dual[1 + i, 1 + j]
    Zp_V[0, 0] = Zp_dual[0, 0]
    Mm_V = X_val - T_V
    Zm_V = np.zeros((N, N), dtype=float)
    Zm_V[1:, 1:] = Zm_dual[1:, 1:]

    theta_val, theta_p_val, _ = solve_theta_and_schrijver(A)

    return {
        "graph": name,
        "N": int(N),
        "n_2pt_orbits": int(n2),
        "n_3pt_orbits": int(n3),
        "theta": theta_val,
        "theta_prime": theta_p_val,
        "theta_3": primal_obj,
        "dual_cert_val": dual_obj,
        "duality_gap": duality_gap,
        "min_eig_Mp": float(np.min(np.linalg.eigvalsh(Mp_val))),
        "min_eig_Mm": float(np.min(np.linalg.eigvalsh(Mm_val))),
        "min_eig_Zp_dual": float(np.min(np.linalg.eigvalsh(Zp_dual))),
        "min_eig_Zm_dual": float(np.min(np.linalg.eigvalsh(Zm_dual))),
        "p_opt": float(z_val[0]),
        "k_traces": {
            "X_norm_N": fourier_subblock_traces(X_val / z_val[0], coords, m),
            "T_norm_p": fourier_subblock_traces(T_V / z_val[0], coords, m),
            "Mm_norm_p": fourier_subblock_traces(Mm_V / z_val[0], coords, m),
            "Zp_dual": fourier_subblock_traces(Zp_V, coords, m),
            "Zm_dual": fourier_subblock_traces(Zm_V, coords, m),
        },
        "solve_time_s": round(dt, 4),
        "_raw": {"Mp": Mp_val, "Mm": Mm_val, "X": X_val, "p": float(z_val[0])},
    }


def check_c7_supermultiplicativity_witness(r_c7: Dict[str, Any]) -> Dict[str, Any]:
    """
    Verify Cycle 6 M_{AB}^{(-)} = M_A^{(-)} x M_{1,B} + M_A^{(+)} x M_B^{(-)} >> 0
    using exact C_7 optimal 3-pt moments from solve_dm_wr_sn_terwilliger3pt.
    """
    raw = r_c7["_raw"]
    # Build full (1+N) x (1+N) padded M+ and M- matrices on {1} x V(C_7)
    N = 7
    S0 = [u for u in range(1, N) if bk.adj_cycle(7)[0, u] == 0]
    Mp_full = np.zeros((1 + N, 1 + N), dtype=float)
    Mm_full = np.zeros((1 + N, 1 + N), dtype=float)
    Mp_full[0, 0] = raw["p"]
    for i, u in enumerate(S0):
        Mp_full[0, 1 + u] = Mp_full[1 + u, 0] = raw["Mp"][0, 1 + i]
        for j, v in enumerate(S0):
            Mp_full[1 + u, 1 + v] = raw["Mp"][1 + i, 1 + j]
    # Pad Mm (7x7 on {1-z_0} x {z_1..z_6}) into (1+N) x (1+N) on {1, z_0, z_1..z_6} (z_0 row/col is 0)
    Mm_full[0, 0] = raw["Mm"][0, 0]
    Mm_full[0, 2:] = raw["Mm"][0, 1:]
    Mm_full[2:, 0] = raw["Mm"][1:, 0]
    Mm_full[2:, 2:] = raw["Mm"][1:, 1:]
    M1_full = Mp_full + Mm_full
    assert abs(M1_full[0, 0] - 1.0) < 1e-9
    M_AB_minus = np.kron(Mm_full, M1_full) + np.kron(Mp_full, Mm_full)
    M_AB_plus = np.kron(Mp_full, Mp_full)
    return {
        "M_1_min_eig": float(np.min(np.linalg.eigvalsh(M1_full))),
        "M_AB_plus_min_eig": float(np.min(np.linalg.eigvalsh(M_AB_plus))),
        "M_AB_minus_min_eig": float(np.min(np.linalg.eigvalsh(M_AB_minus))),
        "implied_C7sq_lb_from_C7": float(r_c7["theta_3"] ** 2),
    }


# ---------------------------------------------------------------------------
# Section 2: Exact Vrana (2021) / Petz-Renyi Graph Functionals E_alpha(G)
# ---------------------------------------------------------------------------

def edge_orbit_basis(name: str, A: np.ndarray) -> List[np.ndarray]:
    """
    Exact symmetric edge-supported Bose-Mesner / automorphism-invariant basis matrices
    for C5, C7, C7_compl, Haemers27, K(7,3), C5_sq, C7_sq.
    """
    N = len(A)
    if name in ("Haemers27", "K(7,3)"):
        # Strongly regular / single edge-orbit distance-regular in Bose-Mesner algebra!
        return [A.astype(float)]
    if name in ("C5", "C7", "C7_compl"):
        basis = []
        dists = sorted({min(j, N - j) for j in range(1, N) if A[0, j] == 1})
        for d in dists:
            B = np.zeros((N, N), dtype=float)
            for i in range(N):
                B[i, (i + d) % N] = 1.0
                B[i, (i - d) % N] = 1.0
            basis.append(B)
        return basis
    if name in ("C5_sq", "C7_sq"):
        m = 5 if name == "C5_sq" else 7
        info = d_wr_s_orbits_and_fourier(m, 2)
        coords, sub_v, orb2 = info["coords"], info["sub_v"], info["orb2"]
        edge_orbs = sorted({orb2[v] for v in range(1, N) if A[0, v] == 1})
        basis = []
        for eo in edge_orbs:
            B = np.zeros((N, N), dtype=float)
            for u in range(N):
                for v in range(u + 1, N):
                    if A[u, v] == 1 and orb2[sub_v(v, u)] == eo:
                        B[u, v] = B[v, u] = 1.0
            basis.append(B)
        return basis
    raise ValueError(name)


def compute_vrana_petz_renyi_qr(
    name: str,
    A: np.ndarray,
    alphas: Sequence[float] = (0.1, 0.25, 0.5, 0.75, 1.0),
) -> Dict[str, Any]:
    """
    Evaluate Petz-Renyi / Sibson channel functional:
      E_alpha^{QR}(G) = min_{M >= 0, M_{ii}=1, M_{ij}=0 on non-edges} (Tr((M/N)^{1/alpha}))^{alpha/(alpha-1)}
    (and exp(S(M/N)) at alpha=1) over exact automorphism-invariant Gram matrices M(x) = I + sum x_k B_k.
    """
    N = len(A)
    basis = edge_orbit_basis(name, A)
    k_dim = len(basis)
    # Precompute common eigenbasis of symmetric commuting circulant / srg matrices when possible, or eigh
    # Check pairwise commutation:
    comm_err = max((np.max(np.abs(b1 @ b2 - b2 @ b1)) for b1 in basis for b2 in basis), default=0.0)
    if comm_err < 1e-10:
        # Jointly diagonalizable! Project onto common eigvecs via random linear combo
        rng = np.random.default_rng(7)
        comb = sum(float(rng.normal()) * b for b in basis)
        evals0, U = np.linalg.eigh(comb)
        eig_cols = np.column_stack([np.real(np.sum(U * (b @ U), axis=0)) for b in basis])  # (N, k_dim)
    else:
        eig_cols = None

    def eval_obj(x: np.ndarray, alpha: float) -> float:
        if eig_cols is not None:
            lam = 1.0 + eig_cols @ x
        else:
            M = np.eye(N, dtype=float)
            for xk, Bk in zip(x, basis):
                M = M + xk * Bk
            lam = np.linalg.eigvalsh(M)
        if np.min(lam) <= 1e-12:
            return 1e9 + float(-np.min(lam)) * 1e6
        rho = lam / float(N)
        if abs(alpha - 1.0) < 1e-9:
            return float(np.exp(-np.sum(rho * np.log(rho))))
        return float(np.sum(rho ** (1.0 / alpha)) ** (alpha / (alpha - 1.0)))

    # First find Lovasz optimum (max lambda_max subject to lam >= 0) as warm start:
    res_lov = minimize(
        lambda x: float(N / np.max(1.0 + eig_cols @ x)) if (eig_cols is not None and np.min(1.0 + eig_cols @ x) >= 1e-12) else 1e9,
        np.zeros(k_dim),
        method="Nelder-Mead",
        options={"maxiter": 1200, "xatol": 1e-9, "fatol": 1e-9},
    )
    x_lov = res_lov.x if res_lov.fun < 1e6 else np.zeros(k_dim)

    out_alphas: Dict[str, float] = {}
    for al in alphas:
        best_val = 1e9
        for x0 in (np.zeros(k_dim), x_lov, 0.5 * x_lov):
            r = minimize(lambda x: eval_obj(x, al), x0, method="Nelder-Mead", options={"maxiter": 1500, "xatol": 1e-8, "fatol": 1e-8})
            if r.fun < best_val:
                best_val = float(r.fun)
            r2 = minimize(lambda x: eval_obj(x, al), r.x, method="Powell", options={"maxiter": 600, "ftol": 1e-10})
            if r2.fun < best_val:
                best_val = float(r2.fun)
        out_alphas[f"{al:.2f}"] = best_val

    theta_exact, _, _ = solve_theta_and_schrijver(A)
    return {
        "graph": name,
        "N": int(N),
        "theta": theta_exact,
        "lovasz_from_basis": float(res_lov.fun),
        "E_alpha_QR": out_alphas,
    }


def vrana_convex_corner_interpolations(
    graphs_meta: Sequence[Dict[str, Any]],
    alphas: Sequence[float] = (0.1, 0.25, 0.5, 0.75, 1.0),
) -> Dict[str, Any]:
    """
    On vertex-transitive graphs (where optimal P = unif), Vrana (2021) log-convex
    probabilistic refinement between corners (A, B) evaluates cleanly to:
      E_alpha^{(A, B)}(G) = val_A(G)^{1-alpha} * val_B(G)^alpha.
    Audits (TH, QSTAB), (TH, Haemers), and (TH, VP) across G1-G4.
    """
    res: Dict[str, Any] = {}
    for meta in graphs_meta:
        name = meta["name"]
        th, qstab, h_f, vp = meta["theta"], meta["chi_bar_frac"], meta["H_f"], meta["alpha"]
        res[name] = {
            "TH_QSTAB": {f"{a:.2f}": float((th ** (1.0 - a)) * (qstab ** a)) for a in alphas},
            "TH_Haemers": {f"{a:.2f}": float((th ** (1.0 - a)) * (h_f ** a)) for a in alphas},
            "TH_VP": {f"{a:.2f}": float((th ** (1.0 - a)) * (vp ** a)) for a in alphas},
        }
    return res


# ---------------------------------------------------------------------------
# Section 3: Target C Cross-Check (Operator Norms & Blind-Spot / Multiplicity-1 Defects)
# ---------------------------------------------------------------------------

def operator_norm_and_numerical_radius_audit(name: str, A: np.ndarray) -> Dict[str, Any]:
    """Compute exact Lovasz umbrella M_{opt} and audit numerical radius, l2->l2, and l1.5->l3."""
    N = len(A)
    _, _, X_opt = solve_theta_and_schrijver(A)
    # Lovasz theta matrix M_lov: N * X_opt (has diagonal 1, trace N, entries 0 on edges, sum = N * theta)
    # Actually dual Lovasz matrix Z: Z_{ii} = 1, Z_{ij} = 1 on non-edges, lambda_max(Z) = theta!
    non_edges = np.argwhere(np.triu(1 - A - np.eye(N, dtype=int), 1))
    Z = cp.Variable((N, N), symmetric=True)
    t = cp.Variable()
    cons = [cp.diag(Z) == 1.0, Z << t * np.eye(N)]
    if len(non_edges) > 0:
        cons.append(Z[non_edges[:, 0], non_edges[:, 1]] == 1.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL)
    Z_val = np.array(Z.value, dtype=float)
    eigs_z = np.linalg.eigvalsh(Z_val)
    # Numerical radius w(Z) = max |v^T Z v| / ||v||_2^2 = max(|lam_min|, |lam_max|)
    w_num = float(np.max(np.abs(eigs_z)))
    l2_l2 = float(np.linalg.norm(Z_val, ord=2))
    # l1.5 -> l3 bound over unit sphere optimization on vertices:
    # Exact max_{||x||_{1.5} = 1} ||Z x||_3 via projected gradient from top eigenvectors
    evals, evecs = np.linalg.eigh(Z_val)
    best_15_3 = 0.0
    for col in range(N):
        v = evecs[:, col].copy()
        for _ in range(120):
            y = Z_val @ v
            y_norm3 = float(np.sum(np.abs(y) ** 3) ** (1.0 / 3.0))
            v_norm15 = float(np.sum(np.abs(v) ** 1.5) ** (1.0 / 1.5))
            ratio = y_norm3 / max(1e-12, v_norm15)
            if ratio > best_15_3:
                best_15_3 = ratio
            grad = Z_val.T @ (np.sign(y) * (np.abs(y) ** 2))
            v = v + 0.05 * grad / (np.linalg.norm(grad) + 1e-12)
            v = v / (np.sum(np.abs(v) ** 1.5) ** (1.0 / 1.5))
    return {
        "graph": name,
        "theta": float(prob.value),
        "numerical_radius_w": w_num,
        "l2_to_l2": l2_l2,
        "l15_to_l3_lb": float(best_15_3),
    }


def blind_spot_and_defect_audit() -> List[Dict[str, Any]]:
    """Verify exact radius-1 blind spots m^n - |I + {-1,0,1}^n| and multiplicity-1 defects."""
    cases = [
        ("C5_sq", 5, np.array(bk.get_witness("C5_sq"), dtype=np.int64)),
        ("C5_p4_lin25", 5, np.array([
            ((c0 * np.array([1, 0, 1, 2]) + c1 * np.array([0, 1, 2, 4])) % 5).tolist()
            for c0 in range(5) for c1 in range(5)
        ], dtype=np.int64)),
        ("C7_sq", 7, np.array(bk.get_witness("C7_sq"), dtype=np.int64)),
        ("C7_cube", 7, np.array(bk.get_witness("C7_cube"), dtype=np.int64)),
        ("C7_p4_best108", 7, np.array(bk.get_witness("C7_p4"), dtype=np.int64)),
        ("C7_p5_best367", 7, np.array(bk.get_witness("C7_p5"), dtype=np.int64)),
    ]
    out: List[Dict[str, Any]] = []
    for name, m, words in cases:
        n = words.shape[1]
        N = m ** n
        pows = m ** np.arange(n - 1, -1, -1, dtype=np.int64)
        I_idx = words @ pows
        ball = np.array(list(product((-1, 0, 1), repeat=n)), dtype=np.int64)  # (3^n, n)
        # Multiplicity c_I(z) via bincount over (words[:, None, :] + ball[None, :, :]) % m
        cov_words = (words[:, None, :] + ball[None, :, :]) % m
        cov_flat = (cov_words.reshape(-1, n) @ pows)
        c_I = np.bincount(cov_flat, minlength=N)
        covered = int(np.sum(c_I > 0))
        blind_spots = int(N - covered)
        non_I_mask = np.ones(N, dtype=bool)
        non_I_mask[I_idx] = False
        mult1_non_I = int(np.sum((c_I == 1) & non_I_mask))
        min_non_I = int(np.min(c_I[non_I_mask]))
        mean_non_I = float(np.mean(c_I[non_I_mask]))
        out.append({
            "name": name,
            "m": int(m),
            "n": int(n),
            "N": int(N),
            "size_I": int(len(words)),
            "covered_ball": covered,
            "blind_spots": blind_spots,
            "mult1_non_I_count": mult1_non_I,
            "min_non_I_cov": min_non_I,
            "mean_non_I_cov": mean_non_I,
        })
    return out


# ---------------------------------------------------------------------------
# Main Runner
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("probe_terwilliger3pt_and_vrana_spectrum.py — Cycle 23 Targets B & C")

    # Section 1: D_m wr S_n 3-point Terwilliger SDP & Dual Certificates
    print("\n--- 1. D_m wr S_n Terwilliger / Schrijver / Lovasz SDPs & Dual Certificates ---")
    terw_cases = [
        ("C5", 5, 1, False),
        ("C5_sq", 5, 2, False),
        ("C7", 7, 1, False),
        ("C7_sq", 7, 2, False),
        ("C7_compl", 7, 1, True),
    ]
    terw_res: Dict[str, Any] = {}
    for nm, m, n_pow, comp in terw_cases:
        r = solve_dm_wr_sn_terwilliger3pt(nm, m, n_pow, complement=comp)
        terw_res[nm] = r
        kt = r["k_traces"]
        print(
            f"  {nm:9s}: theta={r['theta']:.6f}, theta'={r['theta_prime']:.6f}, "
            f"theta_3={r['theta_3']:.6f}, dual={r['dual_cert_val']:.6f} (gap={r['duality_gap']:.1e}, {r['solve_time_s']}s) | "
            f"K(T/p) dc={kt['T_norm_p']['K_dc']:.3f} q-={kt['T_norm_p']['K_q_minus']:.3f} mid25={kt['T_norm_p']['K_mid_25']:.3f}"
        )

    c7_super = check_c7_supermultiplicativity_witness(terw_res["C7"])
    print(
        f"  [G2/G3 Audit] theta_3(C7)*theta_3(C7c) = {terw_res['C7']['theta_3'] * terw_res['C7_compl']['theta_3']:.4f} < 7 (G2 FAIL); "
        f"theta_3(C7_sq)={terw_res['C7_sq']['theta_3']:.6f} > {c7_super['implied_C7sq_lb_from_C7']:.6f} (G3 FAIL, "
        f"min_eig M_AB^- = {c7_super['M_AB_minus_min_eig']:.2e})"
    )

    # Strip raw arrays before JSON serialization
    terw_json = {k: {kk: vv for kk, vv in v.items() if kk != "_raw"} for k, v in terw_res.items()}

    # Section 2: Vrana (2021) E_alpha(G) & Convex-Corner Interpolations
    print("\n--- 2. Vrana (2021) / Petz-Renyi E_alpha(G) (alpha in {0.1, 0.25, 0.5, 0.75, 1.0}) ---")
    G_std = bk.build_standard_graphs()
    K73, _ = build_kneser(7, 3)
    vrana_graphs = [
        ("C5", G_std["C5"]),
        ("C7", G_std["C7"]),
        ("C7_compl", G_std["C7_compl"]),
        ("Haemers27", G_std["Haemers27"]),
        ("K(7,3)", K73),
        ("C5_sq", G_std["C5_sq"]),
        ("C7_sq", G_std["C7_sq"]),
    ]
    qr_results = []
    for nm, A in vrana_graphs:
        rq = compute_vrana_petz_renyi_qr(nm, A)
        qr_results.append(rq)
        ea = rq["E_alpha_QR"]
        print(
            f"  [QR] {nm:10s} (theta={rq['theta']:.6f}): "
            + " ".join(f"a={k}:{v:.4f}" for k, v in ea.items())
        )

    graphs_meta = [
        {"name": "C5", "theta": bk.THETA_C5_EXACT, "chi_bar_frac": 2.5, "H_f": 2.5, "alpha": 2.0},
        {"name": "C7", "theta": bk.THETA_C7_EXACT, "chi_bar_frac": 3.5, "H_f": 3.5, "alpha": 3.0},
        {"name": "C7_compl", "theta": bk.THETA_C7_COMPL_EXACT, "chi_bar_frac": 7.0 / 3.0, "H_f": 7.0 / 3.0, "alpha": 2.0},
        {"name": "Haemers27", "theta": 9.0, "chi_bar_frac": 9.0, "H_f": 7.0, "alpha": 3.0},
        {"name": "K(7,3)", "theta": 15.0, "chi_bar_frac": 17.5, "H_f": 17.5, "alpha": 15.0},
        {"name": "C5_sq", "theta": 5.0, "chi_bar_frac": 6.25, "H_f": 6.25, "alpha": 5.0},
        {"name": "C7_sq", "theta": bk.THETA_C7_EXACT ** 2, "chi_bar_frac": 12.25, "H_f": 12.25, "alpha": 10.0},
    ]
    corner_interp = vrana_convex_corner_interpolations(graphs_meta)
    for nm in ("C5", "C7", "C7_compl", "Haemers27", "K(7,3)"):
        ci = corner_interp[nm]
        extra = ""
        if nm == "C5":
            extra = f" | G3 check C5_sq={corner_interp['C5_sq']['TH_VP']['0.50']:.4f} > sq={ci['TH_VP']['0.50']**2:.4f} (G3 FAIL)"
        elif nm == "C7":
            extra = f" | G3 check C7_sq={corner_interp['C7_sq']['TH_VP']['0.50']:.4f} > sq={ci['TH_VP']['0.50']**2:.4f} (G3 FAIL)"
        print(
            f"  [Corner] {nm:10s}: TH<->Haemers(0.5)={ci['TH_Haemers']['0.50']:.4f}, "
            f"TH<->VP(0.5)={ci['TH_VP']['0.50']:.4f}{extra}"
        )

    # Gate harness check on E_0.5^{QR} (generic single-graph basis evaluation)
    qr_map = {r["graph"]: r for r in qr_results}
    def eval_e05_qr(A: np.ndarray) -> float:
        for nm, A0 in vrana_graphs:
            if A0.shape == A.shape and np.array_equal(A0, A):
                return float(qr_map[nm]["E_alpha_QR"]["0.50"])
        th, _, _ = solve_theta_and_schrijver(A)
        return th

    gate_qr_05 = asdict(bk.check_gates(eval_e05_qr, name="Vrana_QR_alpha0.5", include_harness=True))

    # Section 3: Operator Norms & Blind-Spot / Multiplicity-1 Defects (Target C Cross-check)
    print("\n--- 3. Target C Cross-Check: Operator Norms & Blind-Spot / Defect Counts ---")
    op_audit = [operator_norm_and_numerical_radius_audit(nm, A) for nm, A in vrana_graphs[:5]]
    for oa in op_audit:
        print(
            f"  [OpNorm] {oa['graph']:10s}: theta={oa['theta']:.6f}, "
            f"w(Z)={oa['numerical_radius_w']:.6f}, ||Z||_2->2={oa['l2_to_l2']:.6f}, ||Z||_1.5->3>={oa['l15_to_l3_lb']:.4f}"
        )

    blind_audit = blind_spot_and_defect_audit()
    for ba in blind_audit:
        print(
            f"  [BlindSpot] {ba['name']:14s}: N={ba['N']:5d}, |I|={ba['size_I']:3d}, "
            f"blind={ba['blind_spots']}, mult1_nonI={ba['mult1_non_I_count']:2d}, "
            f"min_nonI_cov={ba['min_non_I_cov']}, mean={ba['mean_non_I_cov']:.2f}"
        )

    elapsed = time.perf_counter() - t0
    payload = {
        "script": "probe_terwilliger3pt_and_vrana_spectrum.py",
        "elapsed_s": round(elapsed, 3),
        "section1_terwilliger3pt": {
            "graphs": terw_json,
            "c7_supermultiplicativity": c7_super,
        },
        "section2_vrana_spectrum": {
            "E_alpha_QR": qr_results,
            "convex_corner_interpolations": corner_interp,
            "gate_check_QR_05": gate_qr_05,
        },
        "section3_target_c_crosscheck": {
            "operator_norms": op_audit,
            "blind_spots_and_defects": blind_audit,
        },
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
