#!/usr/bin/env python3
"""High-precision verification of exact low-rank signed Clique3(C5), Clique3(C7), Clique3(Cbar7).

Specifically checks whether the 1e-4 tail singular values found in deep_check.py
collapse to exact machine precision (~1e-13) — AND computes exact quotient-space
Kempf-Ness quantum functionals F^theta(T) in C^{r1} x C^{r2} x C^{r3}!
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    C = 1 - A - np.eye(n, dtype=np.int8)
    return C.astype(np.int8)


def is_clique_tuple(A: np.ndarray, tup: tuple[int, ...]) -> bool:
    for a in range(len(tup)):
        for b in range(a + 1, len(tup)):
            u, v = tup[a], tup[b]
            if u != v and A[u, v] == 0:
                return False
    return True


def entropy_e(p: np.ndarray) -> float:
    p = np.asarray(p, dtype=float)
    p = p[p > 1e-15]
    return float(-np.sum(p * np.log(p)))


def compress_and_kempf_ness(
    T: np.ndarray,
    target_ranks: tuple[int, int, int],
    theta: tuple[float, float, float] = (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0),
    n_steps: int = 300,
    seed: int = 0,
    n_restarts: int = 4,
) -> dict:
    """Project T directly onto top-r_m left singular subspaces and run GL^3 Kempf-Ness."""
    S0 = T.astype(np.complex128).copy()
    for mode, r in enumerate(target_ranks):
        perm = [mode] + [m for m in range(3) if m != mode]
        M = np.transpose(S0, perm).reshape(S0.shape[mode], -1)
        U, _, _ = np.linalg.svd(M, full_matrices=False)
        Ur = U[:, :r]
        S0 = np.tensordot(Ur.conj().T, S0, axes=([1], [mode]))
        S0 = np.moveaxis(S0, 0, mode)

    th1, th2, th3 = theta
    rng = np.random.default_rng(seed)
    upper = float(math.prod(r ** t for r, t in zip(target_ranks, theta)))

    def marginals(X: np.ndarray):
        r1, r2, r3 = X.shape
        M1 = X.reshape(r1, r2 * r3)
        M2 = np.transpose(X, (1, 0, 2)).reshape(r2, r1 * r3)
        M3 = np.transpose(X, (2, 0, 1)).reshape(r3, r1 * r2)
        nrm2 = float(np.real(np.vdot(X, X)))
        return (M1 @ M1.conj().T) / nrm2, (M2 @ M2.conj().T) / nrm2, (M3 @ M3.conj().T) / nrm2

    best_F = -1.0
    best_dev = float("inf")
    for rep in range(n_restarts):
        S = S0.copy()
        if rep > 0:
            for mode in range(3):
                r = S.shape[mode]
                G = rng.normal(size=(r, r)) + 1j * rng.normal(size=(r, r))
                S = np.tensordot(np.eye(r) + 0.3 * G, S, axes=([1], [mode]))
                S = np.moveaxis(S, 0, mode)
        S /= np.linalg.norm(S)
        r1, r2, r3 = marginals(S)
        vc = sum(th * entropy_e(np.maximum(np.linalg.eigvalsh(rm), 0.0)) for th, rm in zip(theta, (r1, r2, r3)))
        eta = 0.3
        for _ in range(n_steps):
            mats = []
            for rm, th in zip((r1, r2, r3), theta):
                ev, ec = np.linalg.eigh(rm)
                r = rm.shape[0]
                step_e = np.exp(-eta * th * (r * ev - 1.0)) if th > 0 else np.ones_like(ev)
                mats.append((ec * step_e) @ ec.conj().T)
            Sn = S
            for mode, A in enumerate(mats):
                Sn = np.tensordot(A, Sn, axes=([1], [mode]))
                Sn = np.moveaxis(Sn, 0, mode)
            nrm = np.linalg.norm(Sn)
            if not math.isfinite(nrm) or nrm < 1e-14:
                eta *= 0.5
                continue
            Sn /= nrm
            mns = marginals(Sn)
            vn = sum(th * entropy_e(np.maximum(np.linalg.eigvalsh(rm), 0.0)) for th, rm in zip(theta, mns))
            if vn >= vc - 1e-14:
                S, vc, (r1, r2, r3) = Sn, vn, mns
                eta = min(eta * 1.15, 3.0)
            else:
                eta *= 0.5
                if eta < 1e-8:
                    break
        Fv = float(math.exp(vc))
        dev = max(float(np.linalg.norm(rm - np.eye(rm.shape[0]) / rm.shape[0])) for rm in (r1, r2, r3))
        if Fv > best_F:
            best_F = Fv
            best_dev = dev
    return {
        "target_ranks": list(target_ranks),
        "theta": list(theta),
        "F_quantum_lower": best_F,
        "F_rank_upper": upper,
        "gap": upper - best_F,
        "marginal_dev": best_dev,
        "saturated": bool(upper - best_F < 1e-5),
    }


def polish_clique3_rank(A: np.ndarray, target_rank: int, use_complex: bool = False, seed: int = 1) -> dict:
    """High-precision factorization minimization: directly fit T_{ijk} = sum U V W^T?
    No — fit low-rank subspace projectors: sum_{m=1..3} ||(I - Q_m Q_m^H) T_(m)||_F^2,
    OR direct SVD tail energy with L-BFGS-B + tight gtol/ftol!
    """
    n = A.shape[0]
    free_idx = [
        (i, j, k)
        for i in range(n)
        for j in range(n)
        for k in range(n)
        if is_clique_tuple(A, (i, j, k)) and not (i == j == k)
    ]
    m = len(free_idx)
    fi = np.array([t[0] for t in free_idx], dtype=int)
    fj = np.array([t[1] for t in free_idx], dtype=int)
    fk = np.array([t[2] for t in free_idx], dtype=int)

    def make_T(x: np.ndarray) -> np.ndarray:
        T = np.zeros((n, n, n), dtype=np.complex128 if use_complex else float)
        for i in range(n):
            T[i, i, i] = 1.0
        T[fi, fj, fk] = (x[:m] + 1j * x[m:]) if use_complex else x
        return T

    # Analytic gradient of sum_mode sum_{k >= r} sigma_k^2 = sum_mode Tr(M M^H) - top-r?
    # Even simpler and exact: minimize ||T_(m) - U_m C_m||_F^2 is smooth using fixed-basis alternating
    # least squares (ALS)! WAIT: EXACT ALS on the linear constraints T_diag=1, T_nonclique=0!
    rng = np.random.default_rng(seed)
    T = np.zeros((n, n, n), dtype=np.complex128 if use_complex else float)
    for i in range(n):
        T[i, i, i] = 1.0
    if use_complex:
        T[fi, fj, fk] = rng.normal(scale=0.5, size=m) + 1j * rng.normal(scale=0.5, size=m)
    else:
        T[fi, fj, fk] = rng.normal(scale=0.5, size=m)

    # Alternating projections between:
    #   Set 1 (affine): Clique3(G) with T_{iii} = 1, T_{nonclique} = 0
    #   Set 2 (manifold): Tucker multilinear rank <= (r, r, r) via HOSVD truncation!
    # Wait: combine AP with tiny Anderson/relaxation for super-fast convergence to 1e-13!
    best_rel_tail = float("inf")
    best_T = None
    for restart in range(6):
        rng_r = np.random.default_rng(seed * 100 + restart)
        T = np.zeros((n, n, n), dtype=np.complex128 if use_complex else float)
        for i in range(n):
            T[i, i, i] = 1.0
        T[fi, fj, fk] = (
            rng_r.normal(scale=0.8, size=m) + 1j * rng_r.normal(scale=0.8, size=m)
            if use_complex
            else rng_r.normal(scale=0.8, size=m)
        )
        # Keep free mask
        mask_free = np.zeros((n, n, n), dtype=bool)
        mask_free[fi, fj, fk] = True
        for it in range(1500):
            # HOSVD truncate to (target_rank, target_rank, target_rank)
            S = T.copy()
            Us = []
            for mode in range(3):
                perm = [mode] + [q for q in range(3) if q != mode]
                M = np.transpose(S, perm).reshape(n, n * n)
                U, sv, _ = np.linalg.svd(M, full_matrices=False)
                Us.append(U[:, :target_rank])
            # Reconstruct projected tensor T_proj = (P1 x P2 x P3) T
            Tp = T
            for mode in range(3):
                Pm = Us[mode] @ Us[mode].conj().T
                Tp = np.tensordot(Pm, Tp, axes=([1], [mode]))
                Tp = np.moveaxis(Tp, 0, mode)
            # Project back to affine Clique3(G) set
            # Compute relative error ||T - Tp||_F / ||T||_F
            rel = float(np.linalg.norm(T - Tp) / max(np.linalg.norm(T), 1e-12))
            if rel < best_rel_tail:
                best_rel_tail = rel
                best_T = T.copy()
            if rel < 1e-12:
                break
            # Enforce affine constraint with slight over-relaxation
            T_next = np.zeros_like(T)
            for i in range(n):
                T_next[i, i, i] = 1.0
            T_next[fi, fj, fk] = Tp[fi, fj, fk]
            T = T_next

    svs = []
    for mode in range(3):
        perm = [mode] + [q for q in range(3) if q != mode]
        M = np.transpose(best_T, perm).reshape(n, n * n)
        sv = np.linalg.svd(M, compute_uv=False)
        svs.append([float(s) for s in sv])

    # Check exact diagonal-slice Haemers matrix rank too!
    M_diag = np.array([[best_T[i, j, j] for j in range(n)] for i in range(n)])
    sv_diag = [float(s) for s in np.linalg.svd(M_diag, compute_uv=False)]

    # Check exact spectral rank-projected Kempf-Ness F_1/3 and asymmetric F^theta!
    r_tup = (target_rank, target_rank, target_rank)
    qf_sym = compress_and_kempf_ness(best_T, r_tup, (1 / 3, 1 / 3, 1 / 3), n_steps=300, seed=10, n_restarts=4)
    qf_asym = compress_and_kempf_ness(best_T, r_tup, (0.5, 0.25, 0.25), n_steps=300, seed=11, n_restarts=3)

    # Check symmetry / rank-1 / CP-rank clues: check if T_{ijk} is actually symmetric or chiral!
    sym_diff = float(np.max(np.abs(best_T - np.transpose(best_T, (1, 0, 2)))))
    return {
        "target_rank": target_rank,
        "complex": use_complex,
        "best_rel_proj_error": best_rel_tail,
        "exact_achieved": bool(best_rel_tail < 1e-10),
        "sv_mode1": svs[0],
        "sv_mode2": svs[1],
        "sv_mode3": svs[2],
        "sv_diag_slice_haemers": sv_diag,
        "symmetry_diff_12": sym_diff,
        "F_1_3_quotient": qf_sym,
        "F_50_25_25_quotient": qf_asym,
    }


def main() -> int:
    t0 = time.monotonic()
    C5 = cycle(5)
    C7 = cycle(7)
    C7b = complement(C7)

    out = {
        "C5_rank3_real": polish_clique3_rank(C5, target_rank=3, use_complex=False, seed=1),
        "C7_rank4_real": polish_clique3_rank(C7, target_rank=4, use_complex=False, seed=2),
        "C7_rank4_complex": polish_clique3_rank(C7, target_rank=4, use_complex=True, seed=3),
        "Cbar7_rank3_real": polish_clique3_rank(C7b, target_rank=3, use_complex=False, seed=4),
        "Cbar7_rank3_complex": polish_clique3_rank(C7b, target_rank=3, use_complex=True, seed=5),
    }
    elapsed = time.monotonic() - t0
    out["runtime_seconds"] = round(elapsed, 4)
    p = Path(__file__).resolve().parent / "rank4_clique3_output.json"
    p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {p} in {elapsed:.3f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
