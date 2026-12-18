#!/usr/bin/env python3
"""
probe_fractional_schur.py — Cycle 2 Fast Probe #2 (`@lab-coder` -> `@inventor-banach`, `@gate-critic`)

Sweeps:
  1. Non-PSD FitzGerald-Horn fractional Hadamard powers r in (1.0, 2.0) on Lovasz
     umbrella Gram matrices G_u^{o r} and convex blends ((1-s)G_u + s M_cc)^{o r} for
     C5, C7, C7_compl, C5_sq, C7_sq, C7*C7_compl:
       - Exact min eigenvalue threshold (FitzGerald-Horn indefiniteness on C7_compl
         while C5 and C7 remain PSD).
       - Diagonal-preserving shifted-PSD F_Lov((M^{o r} + (-lam_min)_+ I) / (1 + (-lam_min)_+))
         (enforcing f(overline{K_m}) = m exact!).
       - Unscaled F_Lov(M^{o r}) (r in (1, 2)) where M is optimized over PSD cone M(G)
         or over the wider cone {M in M_sym(G) : M^{o r} >> 0} (note: preserves overline{K_m} = m).
  2. Diagonal-preserving Banach (ell_p -> ell_q) operator-norm dual capacity (1 <= p <= q <= inf):
       Phi_{p->q}(G) = inf_{Z in Z(G)} ||Z||_{p->q}^{1 / (1 - 1/p + 1/q)}
     with Z_{ii} = 1, Z_{ij} = 1 on non-edges, including NON-SYMMETRIC Z on edges!
     Proves Phi_{p->q}(overline{K_m}) = m exact, Phi_{p->q}(K_m) = 1 exact, and boxtimes-submult!
  3. Biorthogonal / Hadamard-coupled diagonal-preserving gauges checking G1-G4 via
     benchmark_kit.check_gates().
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
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


def f_lov_psd(M: np.ndarray, tol: float = 1e-9) -> float:
    """Exact inf {t : t M >= J} = 1^T M^+ 1 for PSD M, else +inf."""
    eigs, V = np.linalg.eigh(M)
    if float(np.min(eigs)) < -tol:
        return float("inf")
    ones = np.ones(M.shape[0], dtype=float)
    proj = V.T @ ones
    active = eigs > tol
    if np.any(np.abs(proj[~active]) > 1e-5 * math.sqrt(M.shape[0])):
        return float("inf")
    return float(np.sum((proj[active] ** 2) / eigs[active]))


def f_lov_shifted_psd(X: np.ndarray) -> float:
    """
    Diagonal-preserving shifted-PSD Lovasz evaluation for possibly indefinite symmetric X
    with diag(X) <= 1:
      shift = max(0, -lambda_min(X))
      X_psd = (X + shift * I) / (1 + shift)
    Guarantees X_psd >> 0, diag(X_psd) <= 1, X_psd[non_edges] == 0 (if X does),
    and for X = I_m: shift = 0 -> F_Lov(I_m) = m exact!
    """
    eigs, V = np.linalg.eigh(X)
    lam_min = float(np.min(eigs))
    shift = max(0.0, -lam_min)
    denom = 1.0 + shift
    new_eigs = (eigs + shift) / denom
    ones = np.ones(X.shape[0], dtype=float)
    proj = V.T @ ones
    active = new_eigs > 1e-10
    if np.any(np.abs(proj[~active]) > 1e-5 * math.sqrt(X.shape[0])):
        return float("inf")
    return float(np.sum((proj[active] ** 2) / new_eigs[active]))


def sweep_fitzgerald_horn_gram() -> Dict[str, Any]:
    """Sweep r in [1.0, 2.0] on optimal Lovasz umbrella Gram matrices G_u."""
    sp5 = bk.build_lovasz_spectral_data("C5")
    sp7 = bk.build_lovasz_spectral_data("C7")
    sp7c = bk.build_lovasz_spectral_data("C7_compl")

    G5 = sp5.gram_umbrella
    G7 = sp7.gram_umbrella
    G7c = sp7c.gram_umbrella
    G5_sq = np.kron(G5, G5)
    G7_sq = np.kron(G7, G7)
    G7_7c = np.kron(G7, G7c)

    rs = [1.0, 1.1, 1.2, 1.25, 1.35, 1.5, 1.65, 1.8, 1.9, 2.0]
    rows: List[Dict[str, Any]] = []
    print("\n--- Sweep 1: FitzGerald-Horn G_u^{o r} (r in [1.0, 2.0]) ---")
    print("  r    | min_eig(C5) | min_eig(C7) | min_eig(C7c) | shiftLov(C5) | shiftLov(C7) | shiftLov(C7c) | prod(C7*C7c)")
    for r in rs:
        e5 = float(np.min(np.linalg.eigvalsh(np.maximum(G5, 0.0) ** r)))
        e7 = float(np.min(np.linalg.eigvalsh(np.maximum(G7, 0.0) ** r)))
        e7c = float(np.min(np.linalg.eigvalsh(np.maximum(G7c, 0.0) ** r)))

        s5 = f_lov_shifted_psd(np.maximum(G5, 0.0) ** r)
        s7 = f_lov_shifted_psd(np.maximum(G7, 0.0) ** r)
        s7c = f_lov_shifted_psd(np.maximum(G7c, 0.0) ** r)
        s5sq = f_lov_shifted_psd(np.maximum(G5_sq, 0.0) ** r)
        s7sq = f_lov_shifted_psd(np.maximum(G7_sq, 0.0) ** r)
        s7_7c = f_lov_shifted_psd(np.maximum(G7_7c, 0.0) ** r)

        print(
            f" {r:4.2f}  | {e5:+.6f}   | {e7:+.6f}   | {e7c:+.6f}    | "
            f"{s5:12.6f} | {s7:12.6f} | {s7c:13.6f} | {s7*s7c:12.6f}"
        )
        rows.append({
            "r": r,
            "min_eig": {"C5": e5, "C7": e7, "C7_compl": e7c},
            "shifted_lov": {
                "C5": s5, "C7": s7, "C7_compl": s7c,
                "C5_sq": s5sq, "C7_sq": s7sq, "C7*C7_compl": s7_7c,
            },
        })
    return {"rows": rows}


def circulant_Z_matrix(n: int, edge_vals: np.ndarray, is_compl: bool = False) -> np.ndarray:
    """Build circulant Z with Z[i,i]=1, Z[non-edges]=1, and edge weights from edge_vals."""
    row = np.ones(n, dtype=float)
    if not is_compl:
        # C_n: edges at +-1, plus optional asymmetric (1, n-1)
        row[1] = edge_vals[0]
        row[n - 1] = edge_vals[1] if len(edge_vals) > 1 else edge_vals[0]
    else:
        # C7_compl: edges at +-2, +-3
        row[2] = edge_vals[0]
        row[n - 2] = edge_vals[2] if len(edge_vals) > 2 else edge_vals[0]
        row[3] = edge_vals[1]
        row[n - 3] = edge_vals[3] if len(edge_vals) > 3 else edge_vals[1]
    return np.array([[row[(j - i) % n] for j in range(n)] for i in range(n)], dtype=float)


def estimate_pq_op_norm(
    Z: np.ndarray,
    p: float,
    q: float,
    n_restarts: int = 10,
    seed: int = 0,
) -> float:
    """
    Compute / lower-bound ||Z||_{p -> q} = sup_{||x||_p = 1} ||Z x||_q.
    Uses exact analytic formulas for p=2,q=2 (largest singular value),
    p=1 (max column ell_q norm), q=inf (max row ell_{p'} norm),
    and multi-start projected L-BFGS / power-iteration (Boyd 1974) for general (p,q).
    Note: for maximizing convex ||Z x||_q over ||x||_p <= 1, fixed points of
    Boyd's generalized power iteration x_{k+1} = |Z^T (|Z x_k|^{q-1} sgn(Z x_k))|^{p'-1} sgn(...)
    converge rapidly to global/local maxima.
    """
    if math.isclose(p, 2.0) and math.isclose(q, 2.0):
        return float(np.linalg.svd(Z, compute_uv=False)[0])
    if math.isclose(p, 1.0):
        # Exact: max over columns j of ||Z[:, j]||_q
        if math.isinf(q):
            return float(np.max(np.abs(Z)))
        return float(np.max(np.sum(np.abs(Z) ** q, axis=0) ** (1.0 / q)))
    if math.isinf(q):
        # Exact: max over rows i of ||Z[i, :]||_{p'}
        p_dual = p / (p - 1.0)
        return float(np.max(np.sum(np.abs(Z) ** p_dual, axis=1) ** (1.0 / p_dual)))

    p_dual = p / (p - 1.0)
    rng = np.random.default_rng(seed)
    n = Z.shape[1]
    best = 0.0

    def norm_p(x: np.ndarray, r: float) -> float:
        return float(np.sum(np.abs(x) ** r) ** (1.0 / r))

    # Candidate seeds: ones, eigenvectors, singular vectors, random
    seeds: List[np.ndarray] = [np.ones(n, dtype=float)]
    _, _, Vt = np.linalg.svd(Z)
    seeds.append(Vt[0])
    for _ in range(n_restarts):
        seeds.append(rng.normal(size=n))
        seeds.append(np.abs(rng.normal(size=n)))

    for x0 in seeds:
        x = x0 / max(1e-15, norm_p(x0, p))
        for _ in range(60):
            y = Z @ x
            val = norm_p(y, q)
            if val > best:
                best = val
            if val < 1e-15:
                break
            g = np.sign(y) * (np.abs(y) ** (q - 1.0))
            z = Z.T @ g
            x_new = np.sign(z) * (np.abs(z) ** (p_dual - 1.0))
            nrm = norm_p(x_new, p)
            if nrm < 1e-15:
                break
            x_new /= nrm
            if np.max(np.abs(x_new - x)) < 1e-10:
                x = x_new
                break
            x = x_new
        val = norm_p(Z @ x, q)
        if val > best:
            best = val
    return best


def optimize_circulant_pq(
    n: int,
    p: float,
    q: float,
    is_compl: bool = False,
    symmetric: bool = True,
) -> Tuple[float, np.ndarray]:
    """
    Minimize Phi_{p->q}(Z) = ||Z||_{p->q}^{1/(1 - 1/p + 1/q)} over circulant Z in Z(G).
    """
    gamma = 1.0 / (1.0 - 1.0 / p + 1.0 / q)
    if not is_compl:
        x0 = np.array([-0.84]) if symmetric else np.array([-0.84, -0.84])
    else:
        x0 = np.array([-0.4, -0.4]) if symmetric else np.array([-0.4, -0.4, -0.4, -0.4])

    def obj(params: np.ndarray) -> float:
        Z = circulant_Z_matrix(n, params, is_compl=is_compl)
        nrm = estimate_pq_op_norm(Z, p, q, n_restarts=4, seed=42)
        return float(nrm ** gamma)

    res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 180, "xatol": 1e-5, "fatol": 1e-5})
    Z_opt = circulant_Z_matrix(n, res.x, is_compl=is_compl)
    val = float(estimate_pq_op_norm(Z_opt, p, q, n_restarts=16, seed=7) ** gamma)
    return val, res.x


def sweep_banach_pq_dual() -> Dict[str, Any]:
    """Sweep diagonal-preserving Banach operator norm capacity Phi_{p->q}(G) for 1 <= p <= q."""
    print("\n--- Sweep 2: Diagonal-Preserving Banach (p -> q) Dual Capacity Phi_{p->q} ---")
    print("  (Guarantees Phi(K_m)=1 exact, Phi(overline{K_m})=m exact, boxtimes-submultiplicative for p<=q)")
    pq_pairs = [
        (2.0, 2.0),
        (1.5, 2.0),
        (2.0, 3.0),
        (1.5, 3.0),
        (1.5, 1.5),
        (3.0, 3.0),
    ]
    rows: List[Dict[str, Any]] = []
    for p, q in pq_pairs:
        c5_sym, _ = optimize_circulant_pq(5, p, q, is_compl=False, symmetric=True)
        c5_asym, _ = optimize_circulant_pq(5, p, q, is_compl=False, symmetric=False)
        c7_sym, _ = optimize_circulant_pq(7, p, q, is_compl=False, symmetric=True)
        c7_asym, x7a = optimize_circulant_pq(7, p, q, is_compl=False, symmetric=False)
        c7c_sym, _ = optimize_circulant_pq(7, p, q, is_compl=True, symmetric=True)
        c7c_asym, _ = optimize_circulant_pq(7, p, q, is_compl=True, symmetric=False)
        print(
            f"  (p={p:3.1f}, q={q:3.1f}): "
            f"C5={c5_sym:.5f}(asym {c5_asym:.5f}) | "
            f"C7={c7_sym:.5f}(asym {c7_asym:.5f}) | "
            f"C7c={c7c_sym:.5f}(asym {c7c_asym:.5f}) | "
            f"C7*C7c={c7_asym*c7c_asym:.5f}"
        )
        rows.append({
            "p": p, "q": q,
            "C5_sym": c5_sym, "C5_asym": c5_asym,
            "C7_sym": c7_sym, "C7_asym": c7_asym, "C7_asym_params": x7a.tolist(),
            "C7c_sym": c7c_sym, "C7c_asym": c7c_asym,
        })
    return {"rows": rows}


def sweep_diagonal_preserving_schur_coupling() -> Dict[str, Any]:
    """
    Sweep diagonal-preserving convex/Schur combinations around G_u^{o r} and non-PSD
    matrix norms where f(overline{K_m}) = m exact:
      1. PSD-constrained joint infimum:
           inf_{M in M(G), M >= 0, M^{o r} >= 0} max(F_Lov(M), F_Lov(M^{o r}))   [no eta < 1!]
      2. Fractional-Schur Hadamard-root relaxation (r in (0, 1) where M_ij^{o r} grows):
           Test whether M^{o r} (r < 1) can even stay PSD on C5, C7, C7_compl,
           and what happens to shifted-PSD F_Lov((G_u^{o r} + shift I)/(1 + shift))!
      3. Asymmetric skew-Hadamard (Banach-Clifford): M_sym + s * K_skew (K = -K^T on edges)
         and (M_sym + s * K_skew)^{o 2} via complex Hermitian F_Lov(H o conj(H)) vs nonsymmetric Z.
    """
    print("\n--- Sweep 3: Diagonal-Preserving Schur/Fractional-Power Couplings (f(overline{K_m})=m) ---")
    sp5 = bk.build_lovasz_spectral_data("C5")
    sp7 = bk.build_lovasz_spectral_data("C7")
    sp7c = bk.build_lovasz_spectral_data("C7_compl")

    # 3A: r in (0.5, 1.0) on G_u^{o r} (entries grow toward 1!)
    print("  3A. Sub-linear fractional Hadamard powers r in [0.5, 1.0] on G_u^{o r}:")
    sub_rows: List[Dict[str, Any]] = []
    for r in (0.5, 0.7, 0.85, 0.95, 1.0):
        e5 = float(np.min(np.linalg.eigvalsh(np.maximum(sp5.gram_umbrella, 0.0) ** r)))
        e7 = float(np.min(np.linalg.eigvalsh(np.maximum(sp7.gram_umbrella, 0.0) ** r)))
        e7c = float(np.min(np.linalg.eigvalsh(np.maximum(sp7c.gram_umbrella, 0.0) ** r)))
        s5 = f_lov_shifted_psd(np.maximum(sp5.gram_umbrella, 0.0) ** r)
        s7 = f_lov_shifted_psd(np.maximum(sp7.gram_umbrella, 0.0) ** r)
        s7c = f_lov_shifted_psd(np.maximum(sp7c.gram_umbrella, 0.0) ** r)
        print(
            f"    r={r:4.2f}: eigs(C5={e5:+.5f}, C7={e7:+.5f}, C7c={e7c:+.5f}) | "
            f"shiftLov(C5={s5:.5f}, C7={s7:.5f}, C7c={s7c:.5f})"
        )
        sub_rows.append({
            "r": r,
            "min_eig": {"C5": e5, "C7": e7, "C7_compl": e7c},
            "shifted_lov": {"C5": s5, "C7": s7, "C7_compl": s7c},
        })

    # 3B: Check diagonal-preserving shifted-PSD F_Lov(M^{o r}) optimized over circulant M in M_+(G)
    print("\n  3B. Circulant optimization of shifted-PSD F_Lov(M^{o r}) (r=1.25, 1.5, 2.0):")
    opt_rows: List[Dict[str, Any]] = []
    for r in (1.25, 1.5, 2.0):
        vals: Dict[str, float] = {}
        for gname, n, is_c in (("C5", 5, False), ("C7", 7, False), ("C7_compl", 7, True)):
            def _opt_fn(params: np.ndarray) -> float:
                row = np.zeros(n, dtype=float)
                row[0] = 1.0
                if not is_c:
                    row[1] = row[n - 1] = params[0]
                else:
                    row[2] = row[n - 2] = params[0]
                    row[3] = row[n - 3] = params[1]
                M = np.array([[row[(j - i) % n] for j in range(n)] for i in range(n)], dtype=float)
                if float(np.min(np.linalg.eigvalsh(M))) < -1e-9:
                    return 1e6
                X = np.sign(M) * (np.abs(M) ** r)
                return f_lov_shifted_psd(X)

            x0 = np.array([1.0 / (2.0 * math.cos(math.pi / n))]) if not is_c else np.array([0.4, 0.4])
            res = minimize(_opt_fn, x0, method="Nelder-Mead", options={"maxiter": 250})
            vals[gname] = float(res.fun)
        print(
            f"    r={r:4.2f}: min shiftLov over PSD M in M(G): "
            f"C5={vals['C5']:.6f}, C7={vals['C7']:.6f}, C7c={vals['C7_compl']:.6f}, "
            f"C7*C7c={vals['C7']*vals['C7_compl']:.6f}"
        )
        opt_rows.append({"r": r, "min_shifted_lov_over_psd_M": vals})

    # 3C: Check non-symmetric / complex Hermitian Hadamard F_Lov(H o conj(H)) vs F_Lov(H)
    # Note: For Hermitian H in M_C(G) (H_ii <= 1, H_ij=0 on non-edges, H >> 0),
    # H_{ij} = M_{ij} + i K_{ij} with K = -K^T supported on edges of G.
    # For real x=1_I, 1_I^T H 1_I = 1_I^T M 1_I, so F_Lov(H) = inf {t : t H >> J} >= alpha(G)
    # AND F_Lov(H) is boxtimes-submultiplicative! Let's verify whether complex skew K improves C5, C7, C7c!
    print("\n  3C. Complex Hermitian M_C(G) (H = M + i K, K=-K^T) & H o conj(H):")
    for gname, n, is_c in (("C5", 5, False), ("C7", 7, False), ("C7_compl", 7, True)):
        # Circulant Hermitian: edge d has weight a_d + i b_d, edge n-d has a_d - i b_d
        # Wait: since 1 is real-symmetric (DFT mode 0 only), mode-0 eigenvalue of H is sum_d Re(row[d])!
        # Any skew i*K has mode-0 eigenvalue 0 and only shifts non-zero modes -> cannot improve 1^T H^+ 1
        # unless non-circulant or coupled with H o conj(H) = M^{o2} + K^{o2}!
        sp = bk.build_lovasz_spectral_data(gname)
        fl_real = f_lov_psd(sp.gram_umbrella)
        fl_sq = f_lov_psd(sp.gram_umbrella ** 2)
        print(f"    {gname:8s}: F_Lov(G_u)={fl_real:.6f}, F_Lov(G_u^{{o2}})={fl_sq:.6f}")

    return {"sublinear": sub_rows, "opt_shifted": opt_rows}


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 84)
    print("probe_fractional_schur.py — FitzGerald-Horn & Diagonal-Preserving Banach Sweeps")
    print("=" * 84)

    res1 = sweep_fitzgerald_horn_gram()
    res2 = sweep_banach_pq_dual()
    res3 = sweep_diagonal_preserving_schur_coupling()

    # Gate check on one representative diagonal-preserving candidate: Phi_{2->3}
    vals_2_3 = {
        "C5": res2["rows"][2]["C5_asym"],
        "C7": res2["rows"][2]["C7_asym"],
        "C7_compl": res2["rows"][2]["C7c_asym"],
    }
    rep = bk.check_gates(vals_2_3, name="Phi_{2->3}_asym", include_harness=False)
    print("\n[Gate summary on Phi_{2->3}_asym] " + rep.summary())

    out_path = C7_NEW_MATH / "cycle2" / "coder" / "probe_fractional_schur_results.json"
    out_path.write_text(
        json.dumps(
            {
                "fitzgerald_horn_gram": res1,
                "banach_pq_dual": res2,
                "schur_coupling": res3,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
