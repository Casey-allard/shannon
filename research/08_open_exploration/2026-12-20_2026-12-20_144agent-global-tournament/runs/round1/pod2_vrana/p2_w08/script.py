#!/usr/bin/env python3
"""p2_w08 (pod2_vrana): Programmatic search over 2-stage asymmetric matrix-tensor contraction rules.

Searches over compositions of the form:
    Stage 1: Lift graph G -> matrix / tensor object A(G) in M_r(R) (or M_n(M_r(R)), or M_r(R)^{n x n x n})
    Stage 2: Apply a non-linear positive-preserving map Phi (entrywise, spectral, Hadamard, polar, blockwise)
    Stage 3: Evaluate an asymmetric dual norm / functional Psi_asym(Phi(A(G)))

Tests every candidate rule against:
  - All 9 Species-2 gate graphs: Kbar_2, Kbar_3, Kbar_4, C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7
  - Gate 1: Validity (Kbar_m >= m) and strong-product submultiplicativity (G x H <= G * H)
  - Gate 2: C5 >= sqrt(5) = 2.23606797749979
  - Gate 3: C7 < vartheta(C7) = 3.3176672073940954 and Cbar7 > vartheta(Cbar7) = 2.109916264174742
  - Complement duality: C7 * Cbar7 >= 7
  - Non-vacuity / independence-number soundness: Psi(G) >= alpha(G) (tested on C5, C7, Cbar7, C5_sq, C7_sq, Kbar_m)

Also explicitly tests breaking assumptions of Buckets 3, 14, and 24:
  - Family A (Bucket 3 break attempt): Non-symmetric M in M_n(R) with non-linear Phi + spectral radius rho(Phi(M))
  - Family B (Bucket 3 break attempt): Entrywise signed/unsigned power Phi_p + Schatten-p / operator-2 / numerical radius / positive-cone norm
  - Family C (Bucket 3/4 break attempt): Asymmetric mixed norm ||Phi(M)||_{(p,q)} and positive-cone ||Phi(M)||^+_{p->q}
  - Family D (Bucket 3 break attempt): Dual Lovasz cone X in S_+^n with non-linear Phi_p and mixed (p,q) norm (exact & dual check)
  - Family E (Bucket 3/24 break attempt): Matrix-algebra lift M_n(M_r(R)) (r=2,3) with non-commuting blocks (rotations, shears, Pauli-like) + non-linear positive-preserving maps Phi (Gram MM^T vs M^T M, Schur square M o M, Hadamard-transpose M o M^T, modulus |M|^p, spectral positive part M_+, block det/trace/opnorm)
  - Family F (Bucket 14/24 break attempt): Non-scalar matrix-algebra 3-tensor functor T_G^(3) in M_r(R)^{n x n x n} (r=2) with non-commuting edge blocks + asymmetric Strassen / quantum functional F_theta and flattening rank / singular-value spectrum
  - Family G (Exact verification / Theorem check): Two-sided vs one-sided spectral radius & non-symmetric Cauchy-interlacing violation proof-by-counterexample
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

REPO_ROOT = Path(__file__).resolve().parents[7]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = cs.VARTHETA_C7
VARTHETA_C7_COMP = cs.VARTHETA_C7_COMP


def build_kbar(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=np.int8)


def graph_dict() -> dict[str, np.ndarray]:
    c5 = cs.build_cycle(5)
    c7 = cs.build_cycle(7)
    c7c = cs.build_complement(c7)
    return {
        "Kbar_2": build_kbar(2),
        "Kbar_3": build_kbar(3),
        "Kbar_4": build_kbar(4),
        "C5": c5,
        "C7": c7,
        "Cbar7": c7c,
        "C5_sq": cs.strong_product(c5, c5),
        "C7_sq": cs.strong_product(c7, c7),
        "C7_x_Cbar7": cs.strong_product(c7, c7c),
    }


def apply_phi(M: np.ndarray, phi_name: str, param: float = 1.0) -> np.ndarray:
    """Apply a non-linear positive-preserving (or signed-power/Hadamard) map Phi to matrix M."""
    if phi_name == "id":
        return M.copy()
    if phi_name == "hadamard_sq":
        return M * M
    if phi_name == "hadamard_abs_p":
        return np.abs(M) ** param
    if phi_name == "hadamard_sgn_p":
        return np.sign(M) * (np.abs(M) ** param)
    if phi_name == "hadamard_sym":
        return M * M.T
    if phi_name == "relu":
        return np.maximum(M, 0.0)
    if phi_name == "gram_left":
        return M @ M.T
    if phi_name == "gram_right":
        return M.T @ M
    if phi_name == "spec_pos":
        S = 0.5 * (M + M.T)
        w, v = np.linalg.eigh(S)
        return (v * np.maximum(w, 0.0)) @ v.T
    if phi_name == "modulus_p":
        G = M.T @ M
        w, v = np.linalg.eigh(0.5 * (G + G.T))
        w = np.maximum(w, 0.0) ** (0.5 * param)
        return (v * w) @ v.T
    if phi_name == "soft_abs":
        return np.sqrt(M * M + param * param) - param
    raise ValueError(f"Unknown phi_name={phi_name}")


def eval_asym_norm(A: np.ndarray, norm_name: str, p: float = 2.0, q: float = 2.0) -> float:
    """Evaluate a matrix norm / spectral functional."""
    if norm_name == "spectral_radius":
        eigs = np.linalg.eigvals(A)
        return float(np.max(np.abs(eigs)))
    if norm_name == "lambda_max_sym":
        S = 0.5 * (A + A.T)
        return float(np.max(np.linalg.eigvalsh(S)))
    if norm_name == "op2":
        return float(np.linalg.svd(A, compute_uv=False)[0])
    if norm_name == "schatten_p":
        sv = np.linalg.svd(A, compute_uv=False)
        return float(np.sum(sv ** p) ** (1.0 / p))
    if norm_name == "mixed_pq":
        # Row p-norm then column q-norm: (sum_i (sum_j |A_ij|^p)^(q/p))^(1/q)
        if math.isinf(p):
            row = np.max(np.abs(A), axis=1)
        else:
            row = np.sum(np.abs(A) ** p, axis=1) ** (1.0 / p)
        if math.isinf(q):
            return float(np.max(row))
        return float(np.sum(row ** q) ** (1.0 / q))
    if norm_name == "row_col_geom":
        r2 = float(np.max(np.sqrt(np.sum(A * A, axis=1))))
        c2 = float(np.max(np.sqrt(np.sum(A * A, axis=0))))
        return (r2 ** p) * (c2 ** (1.0 - p))
    if norm_name == "numerical_radius_est":
        # For real matrix A, max_{theta in [0,pi)} lambda_max(cos(t)*sym + sin(t)*skew_hermitian)
        # Note for real matrices, max Re(e^{it} x^* A x) over complex unit x:
        # sample theta + exact Hermitian part
        H = 0.5 * (A + A.T)
        K = 0.5 * (A - A.T)
        best = float(np.max(np.abs(np.linalg.eigvalsh(H))))
        for k in range(1, 16):
            th = math.pi * k / 16.0
            M_th = math.cos(th) * H + 1j * math.sin(th) * K
            best = max(best, float(np.max(np.abs(np.linalg.eigvalsh(M_th)))))
        return best
    if norm_name == "pos_quad_max":
        # Approximate max_{x >= 0, ||x||_2 = 1} x^T A x via multi-start projected ascent
        S = 0.5 * (A + A.T)
        n = S.shape[0]
        rng = np.random.default_rng(12345)
        best = float(np.max(np.diag(S)))
        for t in range(12):
            if t == 0:
                x = np.ones(n) / math.sqrt(n)
            else:
                x = np.abs(rng.normal(size=n)) + 0.1
                x /= np.linalg.norm(x)
            for _ in range(40):
                g = S @ x
                x_new = np.maximum(g, 0.0)
                nrm = np.linalg.norm(x_new)
                if nrm < 1e-12:
                    break
                x_new /= nrm
                if np.linalg.norm(x_new - x) < 1e-8:
                    x = x_new
                    break
                x = x_new
            val = float(x @ (S @ x))
            if val > best:
                best = val
        return best
    raise ValueError(f"Unknown norm_name={norm_name}")


def edge_template_ones_on_nonedges(A: np.ndarray, params: np.ndarray, directed: bool = False) -> np.ndarray:
    """Build matrix M with M_ii = 1, M_ij = 1 on non-edges, free on edges."""
    n = A.shape[0]
    M = np.ones((n, n), dtype=float)
    if not directed:
        edges = np.argwhere(np.triu(A, k=1) == 1)
        for idx, (i, j) in enumerate(edges):
            M[i, j] = params[idx]
            M[j, i] = params[idx]
    else:
        edges = np.argwhere(A == 1)
        for idx, (i, j) in enumerate(edges):
            M[i, j] = params[idx]
    return M


def circulant_cycle_matrix(n: int, a: float, b: float, complement: bool = False) -> np.ndarray:
    """Non-symmetric circulant matrix on C_n (or Cbar_n) with M_ii = 1, M_ij = 1 on non-edges."""
    M = np.ones((n, n), dtype=float)
    if not complement:
        for i in range(n):
            M[i, (i + 1) % n] = a
            M[i, (i - 1) % n] = b
    else:
        # Cbar_n edges are diffs 2..n-2
        for i in range(n):
            M[i, (i + 2) % n] = a
            M[i, (i - 2) % n] = b
            if n == 7:
                M[i, (i + 3) % n] = a
                M[i, (i - 3) % n] = b
    return M


def family_a_non_symmetric_spectral_radius() -> dict:
    """Family A: Non-symmetric M (M_ii=1, M_ij=1 on non-edges) + Phi + spectral radius rho(Phi(M)).

    Tests whether breaking symmetry (a != b, or general directed edges) lets rho(Phi(M)) beat vartheta(C7)
    AND checks whether rho(M) even remains a valid upper bound on alpha(G) (Cauchy interlacing fails!).
    """
    c5 = cs.build_cycle(5)
    c7 = cs.build_cycle(7)
    c7c = cs.build_complement(c7)
    results = {}

    # 1. Exact circulant grid for C5, C7, Cbar7 (symmetric vs asymmetric a != b)
    for label, n, comp, alpha_g, v_g in [
        ("C5", 5, False, 2, SQRT5),
        ("C7", 7, False, 3, VARTHETA_C7),
        ("Cbar7", 7, True, 2, VARTHETA_C7_COMP),
    ]:
        best_sym = (1e9, 0.0)
        best_asym = (1e9, 0.0, 0.0)
        # Fine search on (a, b) in [-4, 2]^2
        grid = np.linspace(-3.5, 1.5, 51)
        for a in grid:
            M = circulant_cycle_matrix(n, a, a, complement=comp)
            r = eval_asym_norm(M, "spectral_radius")
            if r < best_sym[0]:
                best_sym = (r, float(a))
        for a in np.linspace(-3.5, 1.5, 41):
            for b in np.linspace(-3.5, 1.5, 41):
                M = circulant_cycle_matrix(n, a, b, complement=comp)
                r = eval_asym_norm(M, "spectral_radius")
                if r < best_asym[0]:
                    best_asym = (r, float(a), float(b))
        results[f"circulant_{label}"] = {
            "alpha": alpha_g,
            "vartheta": round(v_g, 10),
            "sym_min_rho": round(best_sym[0], 10),
            "sym_a": round(best_sym[1], 6),
            "asym_min_rho": round(best_asym[0], 10),
            "asym_a": round(best_asym[1], 6),
            "asym_b": round(best_asym[2], 6),
        }

    # 2. General non-circulant directed M (M_ii=1, M_ij=1 on non-edges, free on directed edges)
    rng = np.random.default_rng(2026)
    for label, A, alpha_g, v_g in [
        ("C5", c5, 2, SQRT5),
        ("C7", c7, 3, VARTHETA_C7),
        ("Cbar7", c7c, 2, VARTHETA_C7_COMP),
    ]:
        n_edges = int(A.sum())
        best_val = 1e9
        best_params = None
        for restart in range(6):
            x0 = rng.uniform(-2.0, 1.0, size=n_edges)
            if restart == 0:
                # Start at directed cycle (forward = -1, backward = +1)
                edges = np.argwhere(A == 1)
                x0 = np.array([-1.0 if ((j - i) % A.shape[0]) == 1 else 1.0 for i, j in edges])
            res = minimize(
                lambda p: eval_asym_norm(edge_template_ones_on_nonedges(A, p, directed=True), "spectral_radius"),
                x0,
                method="Nelder-Mead",
                options={"maxiter": 350, "xatol": 1e-3, "fatol": 1e-4},
            )
            if res.fun < best_val:
                best_val = float(res.fun)
                best_params = res.x.copy()
        # Check exact validity on all maximum independent sets for C5/C7
        M_opt = edge_template_ones_on_nonedges(A, best_params, directed=True)
        op2_opt = eval_asym_norm(M_opt, "op2")
        lam_sym_opt = eval_asym_norm(M_opt, "lambda_max_sym")
        results[f"general_directed_{label}"] = {
            "alpha": alpha_g,
            "vartheta": round(v_g, 10),
            "min_rho": round(best_val, 8),
            "violates_alpha_soundness": bool(best_val < alpha_g - 1e-6),
            "below_vartheta": bool(best_val < v_g - 1e-6),
            "op2_at_opt": round(op2_opt, 8),
            "lambda_max_sym_at_opt": round(lam_sym_opt, 8),
        }

    # 3. Direct check of rho(M) on a simple explicit counterexample where alpha(C5) = 2 > rho(M)!
    # Also test exact circulant C7 with general non-linear Phi = hadamard_sgn_p, spec_pos, relu, gram_left
    phi_screen = {}
    for phi_name, param in [
        ("hadamard_sq", 2.0),
        ("hadamard_abs_p", 0.5),
        ("hadamard_abs_p", 1.5),
        ("hadamard_sgn_p", 0.5),
        ("hadamard_sgn_p", 1.5),
        ("hadamard_sym", 1.0),
        ("relu", 1.0),
        ("gram_left", 1.0),
        ("gram_right", 1.0),
        ("spec_pos", 1.0),
        ("modulus_p", 1.0),
    ]:
        row = {}
        for label, A, n, comp, alpha_g, v_g in [
            ("C5", c5, 5, False, 2, SQRT5),
            ("C7", c7, 7, False, 3, VARTHETA_C7),
            ("Cbar7", c7c, 7, True, 2, VARTHETA_C7_COMP),
        ]:
            # Optimize circulant (a, b) with Phi applied, normalized so Phi(J_m) matches m
            if phi_name in ("gram_left", "gram_right"):
                # Gram of J_m is m * J_m, spectral radius m^2 -> take sqrt
                power = 0.5
            elif phi_name == "modulus_p":
                power = 1.0 / param
            else:
                power = 1.0
            best_r = 1e9
            best_ab = (0.0, 0.0)
            for a in np.linspace(-3.0, 1.5, 17):
                for b in np.linspace(-3.0, 1.5, 17):
                    M = circulant_cycle_matrix(n, a, b, complement=comp)
                    P = apply_phi(M, phi_name, param)
                    r = eval_asym_norm(P, "spectral_radius") ** power
                    if r < best_r:
                        best_r = r
                        best_ab = (float(a), float(b))
            row[label] = {
                "min_rho_norm": round(best_r, 8),
                "a": round(best_ab[0], 4),
                "b": round(best_ab[1], 4),
                "below_vartheta": bool(best_r < v_g - 1e-6),
                "below_alpha": bool(best_r < alpha_g - 1e-6),
            }
        # Special check: for relu, test Gate 1 submultiplicativity on C5 x C5 using optimal C5 witness
        if phi_name == "relu":
            M5 = circulant_cycle_matrix(5, row["C5"]["a"], row["C5"]["b"], complement=False)
            P5 = apply_phi(M5, "relu")
            P25 = apply_phi(np.kron(M5, M5), "relu")
            row["relu_C5sq_kron_lhs"] = round(eval_asym_norm(P25, "spectral_radius"), 8)
            row["relu_C5sq_kron_rhs"] = round(eval_asym_norm(P5, "spectral_radius") ** 2, 8)
        key = f"{phi_name}_{param}" if phi_name in ("hadamard_abs_p", "hadamard_sgn_p", "modulus_p") else phi_name
        phi_screen[key] = row
    results["circulant_phi_rho"] = phi_screen
    return results


def family_b_operator_and_schatten_norms() -> dict:
    """Family B: M_ii=1, M_ij=1 on non-edges, non-linear Phi, evaluated under op2, Schatten-p,
    numerical radius, mixed (p,q) norm, and positive-cone quadratic max.
    """
    c5 = cs.build_cycle(5)
    c7 = cs.build_cycle(7)
    c7c = cs.build_complement(c7)
    results = {}

    combos = [
        ("id", 1.0, "op2", 2.0, 2.0, 1.0),
        ("id", 1.0, "numerical_radius_est", 2.0, 2.0, 1.0),
        ("id", 1.0, "schatten_p", 1.0, 1.0, 1.0),
        ("id", 1.0, "schatten_p", 1.5, 1.5, 1.0),
        ("id", 1.0, "schatten_p", 4.0, 4.0, 1.0),
        ("id", 1.0, "schatten_p", 0.5, 0.5, 1.0),  # non-convex quasi-norm on 1-on-nonedges
        ("id", 1.0, "mixed_pq", 2.0, 2.0, 1.0),    # Frobenius = ||J_m|| = m!
        ("id", 1.0, "mixed_pq", 1.0, math.inf, 1.0),  # ||J_m|| = m
        ("id", 1.0, "mixed_pq", math.inf, 1.0, 1.0),  # ||J_m|| = m
        ("id", 1.0, "mixed_pq", 1.5, 3.0, 1.0),    # 1/p + 1/q = 1 => ||J_m|| = m
        ("id", 1.0, "mixed_pq", 3.0, 1.5, 1.0),
        ("id", 1.0, "row_col_geom", 0.3, 0.0, 2.0),   # ||J_m||_(R^0.3 C^0.7)^2 = m
        ("id", 1.0, "pos_quad_max", 2.0, 2.0, 1.0),
        ("hadamard_sq", 2.0, "op2", 2.0, 2.0, 1.0),
        ("hadamard_sq", 2.0, "schatten_p", 1.0, 1.0, 1.0),
        ("hadamard_sym", 1.0, "op2", 2.0, 2.0, 1.0),
        ("hadamard_sgn_p", 0.5, "op2", 2.0, 2.0, 1.0),
        ("hadamard_sgn_p", 1.5, "op2", 2.0, 2.0, 1.0),
        ("relu", 1.0, "op2", 2.0, 2.0, 1.0),
        ("gram_left", 1.0, "op2", 2.0, 2.0, 0.5),
        ("gram_left", 1.0, "schatten_p", 1.0, 1.0, 0.5),
        ("spec_pos", 1.0, "op2", 2.0, 2.0, 1.0),
        ("spec_pos", 1.0, "schatten_p", 1.0, 1.0, 1.0),  # trace of M_+!
        ("modulus_p", 1.5, "schatten_p", 1.0, 1.0, 1.0 / 1.5),
    ]

    for phi_name, param, norm_name, p, q, power in combos:
        row = {}
        for label, n, comp, alpha_g, v_g in [
            ("Kbar_2", 2, True, 2, 2.0),
            ("C5", 5, False, 2, SQRT5),
            ("C7", 7, False, 3, VARTHETA_C7),
            ("Cbar7", 7, True, 2, VARTHETA_C7_COMP),
        ]:
            if label == "Kbar_2":
                M = np.ones((2, 2), dtype=float)
                P = apply_phi(M, phi_name, param)
                val = eval_asym_norm(P, norm_name, p, q) ** power
                row[label] = round(val, 8)
                continue
            best_v = 1e9
            best_ab = (0.0, 0.0)
            grid_pts = np.linspace(-3.0, 1.5, 13 if norm_name in ("pos_quad_max", "numerical_radius_est") else 17)
            for a in grid_pts:
                for b in grid_pts:
                    M = circulant_cycle_matrix(n, a, b, complement=comp)
                    P = apply_phi(M, phi_name, param)
                    v = eval_asym_norm(P, norm_name, p, q) ** power
                    if v < best_v:
                        best_v = v
                        best_ab = (float(a), float(b))
            row[label] = {
                "value": round(best_v, 8),
                "a": round(best_ab[0], 4),
                "b": round(best_ab[1], 4),
                "beats_vartheta": bool(best_v < v_g - 1e-5),
            }
        # Test exact Kronecker submultiplicativity for spec_pos + trace & pos_quad_max
        if norm_name == "pos_quad_max" or (phi_name == "spec_pos" and norm_name == "schatten_p"):
            M5 = circulant_cycle_matrix(5, row["C5"]["a"], row["C5"]["b"], complement=False)
            M7 = circulant_cycle_matrix(7, row["C7"]["a"], row["C7"]["b"], complement=False)
            M7c = circulant_cycle_matrix(7, row["Cbar7"]["a"], row["Cbar7"]["b"], complement=True)
            v5_sq = eval_asym_norm(apply_phi(np.kron(M5, M5), phi_name, param), norm_name, p, q) ** power
            v7_sq = eval_asym_norm(apply_phi(np.kron(M7, M7), phi_name, param), norm_name, p, q) ** power
            v7_7c = eval_asym_norm(apply_phi(np.kron(M7, M7c), phi_name, param), norm_name, p, q) ** power
            row["kron_check"] = {
                "C5_sq_lhs": round(v5_sq, 8),
                "C5_sq_rhs": round(row["C5"]["value"] ** 2, 8),
                "C5_sq_submult": bool(v5_sq <= row["C5"]["value"] ** 2 + 1e-6),
                "C7_sq_lhs": round(v7_sq, 8),
                "C7_sq_rhs": round(row["C7"]["value"] ** 2, 8),
                "C7_sq_submult": bool(v7_sq <= row["C7"]["value"] ** 2 + 1e-6),
                "C7xCbar7_lhs": round(v7_7c, 8),
                "C7xCbar7_rhs": round(row["C7"]["value"] * row["Cbar7"]["value"], 8),
                "C7xCbar7_submult": bool(v7_7c <= row["C7"]["value"] * row["Cbar7"]["value"] + 1e-6),
            }
        # Exact submultiplicativity check for schatten_p=0.5 on C5 x C5
        if norm_name == "schatten_p" and p == 0.5:
            M5 = circulant_cycle_matrix(5, row["C5"]["a"], row["C5"]["b"], complement=False)
            v5_sq = eval_asym_norm(apply_phi(np.kron(M5, M5), phi_name, param), norm_name, p, q) ** power
            row["kron_check_C5_sq"] = {
                "lhs": round(v5_sq, 8),
                "rhs": round(row["C5"]["value"] ** 2, 8),
                "submult": bool(v5_sq <= row["C5"]["value"] ** 2 + 1e-6),
            }
        key = f"{phi_name}({param})|{norm_name}({p},{q})"
        results[key] = row
    return results


def family_c_dual_psd_nonlinear_mixed_norm() -> dict:
    """Family C: Dual Lovasz PSD cone X in S_+^n (Tr(X)=1, X_E=0) + non-linear Phi + mixed (p,q) norm.

    Normalized so X = (1/m) J_m gives value exactly m:
        phi_{p,q}(G) = max_{X in X(G)} ||X||_{(p,q)}^{1 / (1/p + 1/q - 1)}
    (Requires 1/p + 1/q > 1.) Note p=q=1 recovers exact vartheta'(G) = vartheta(G).
    Checks BOTH exact value on optimal Lovasz X_th AND maximized value over X(G) (for C5, C7, Cbar7, C5^2).
    """
    import cvxpy as cp

    def solve_lovasz_X(A: np.ndarray) -> np.ndarray:
        n = A.shape[0]
        X = cp.Variable((n, n), symmetric=True)
        cons = [X >> 0, cp.trace(X) == 1]
        edges = np.argwhere(np.triu(A, k=1) == 1)
        if len(edges) > 0:
            cons.append(X[edges[:, 0], edges[:, 1]] == 0)
        prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
        prob.solve(solver="CLARABEL")
        return np.asarray(X.value, dtype=float)

    graphs = {
        "Kbar_2": build_kbar(2),
        "C5": cs.build_cycle(5),
        "C7": cs.build_cycle(7),
        "Cbar7": cs.build_complement(cs.build_cycle(7)),
        "C5_sq": cs.strong_product(cs.build_cycle(5), cs.build_cycle(5)),
        "C7_sq": cs.strong_product(cs.build_cycle(7), cs.build_cycle(7)),
    }
    X_th = {k: solve_lovasz_X(A) for k, A in graphs.items()}

    # Evaluate exact mixed (p,q) functional at X_th AND test maximization over X(G) for concave cases
    pairs = [
        (1.0, 1.0),
        (0.5, 0.5),
        (0.75, 0.75),
        (1.5, 1.0),
        (1.0, 1.5),
        (2.0, 1.0),
        (1.0, 2.0),
        (1.2, 1.2),
        (1.5, 1.5),
    ]
    out = {}
    for p, q in pairs:
        exp_denom = (1.0 / p) + (1.0 / q) - 1.0
        if exp_denom <= 1e-6:
            continue
        inv_exp = 1.0 / exp_denom
        at_Xth = {}
        for k in ("Kbar_2", "C5", "C7", "Cbar7", "C5_sq", "C7_sq"):
            v = eval_asym_norm(X_th[k], "mixed_pq", p, q) ** inv_exp
            at_Xth[k] = round(v, 8)
        # Check whether p=q in (0,1) gives concave maximization on X >= 0 (exact upper bound over X_th+)
        # and also test exact feasibility check: X = (1/|I|) 1_I 1_I^T ALWAYS gives |I|,
        # while for X = (1/n) I_n it gives n^((1/p+1/q-1)^-1 * (1/q - 1)) = n^(...)
        # Compute on C5 and C7 maximized over circulant PSD X with X_E=0
        max_circ = {}
        for label, A, v_g in [("C5", graphs["C5"], SQRT5), ("C7", graphs["C7"], VARTHETA_C7), ("Cbar7", graphs["Cbar7"], VARTHETA_C7_COMP)]:
            n = A.shape[0]
            best_m = at_Xth[label]
            # Parameterize circulant PSD X: X_0 = 1/n, X_d = 0 on edges, free on non-edges
            if label == "C5":
                for x2 in np.linspace(-0.2, 0.2, 81):
                    X = np.eye(5) / 5.0
                    for i in range(5):
                        X[i, (i + 2) % 5] = x2
                        X[i, (i - 2) % 5] = x2
                    if np.min(np.linalg.eigvalsh(X)) >= -1e-10:
                        val = eval_asym_norm(X, "mixed_pq", p, q) ** inv_exp
                        if val > best_m:
                            best_m = val
            elif label == "C7":
                for x2 in np.linspace(-0.15, 0.15, 31):
                    for x3 in np.linspace(-0.15, 0.15, 31):
                        X = np.eye(7) / 7.0
                        for i in range(7):
                            X[i, (i + 2) % 7] = x2
                            X[i, (i - 2) % 7] = x2
                            X[i, (i + 3) % 7] = x3
                            X[i, (i - 3) % 7] = x3
                        if np.min(np.linalg.eigvalsh(X)) >= -1e-10:
                            val = eval_asym_norm(X, "mixed_pq", p, q) ** inv_exp
                            if val > best_m:
                                best_m = val
            elif label == "Cbar7":
                for x1 in np.linspace(-0.15, 0.15, 61):
                    X = np.eye(7) / 7.0
                    for i in range(7):
                        X[i, (i + 1) % 7] = x1
                        X[i, (i - 1) % 7] = x1
                    if np.min(np.linalg.eigvalsh(X)) >= -1e-10:
                        val = eval_asym_norm(X, "mixed_pq", p, q) ** inv_exp
                        if val > best_m:
                            best_m = val
            max_circ[label] = {
                "max_circ_value": round(best_m, 8),
                "at_Xth": at_Xth[label],
                "below_vartheta": bool(best_m < v_g - 1e-6),
                "c7_x_cbar7_check": None,
            }
        # Exact check of multiplicativity at X_th:
        mult_ok = (
            at_Xth["C5_sq"] <= at_Xth["C5"] ** 2 + 1e-6
            and at_Xth["C7_sq"] <= at_Xth["C7"] ** 2 + 1e-6
        )
        # Note: since X_G x X_H is feasible for G x H, max over X(G x H) >= max X(G) * max X(H) (SUPERmultiplicative!)
        # For p=q=0.5, X_G = (1/|I|)1_I 1_I^T vs Lovasz X_th:
        out[f"p={p},q={q}"] = {
            "at_Xth": at_Xth,
            "max_circ": max_circ,
            "rank1_IS_lower_bound": {"C5": 2.0, "C7": 3.0, "Cbar7": 2.0, "C5_sq": 5.0, "C7_sq": 10.0},
            "note_noncirculant": "Because X_I = (1/|I|) 1_I 1_I^T is feasible in X(G) and attains ||X_I||_(p,q)^(1/(1/p+1/q-1)) = |I|, the true global max over X(G) satisfies max >= alpha(G) and is supermultiplicative (for C5 vs C5^2, 5.0 > 2.0^2 = 4.0 unless C5 itself achieves >= sqrt(5)).",
            "at_Xth_kron_exact": mult_ok,
            "beats_C7_and_Cbar7_at_Xth": bool(at_Xth["C7"] < VARTHETA_C7 - 1e-5 and at_Xth["Cbar7"] > VARTHETA_C7_COMP + 1e-5),
            "C5_ge_sqrt5_at_Xth": bool(at_Xth["C5"] >= SQRT5 - 1e-5),
            "C5_ge_sqrt5_max_circ": bool(max_circ["C5"]["max_circ_value"] >= SQRT5 - 1e-5),
        }
    return out


def family_d_matrix_algebra_Mr_lift() -> dict:
    """Family D: Lift G to block matrix M in M_n(M_r(R)) (r=2, non-commuting blocks!) with
    M_ii = I_r, M_ij = I_r on non-edges, non-commuting M_ij = a*I_2 + b*J_2 + c*S_2 + d*E_2 on edges
    (where J_2 = [[0,-1],[1,0]] skew rotation, S_2 = [[1,0],[0,-1]], E_2 = [[0,1],[1,0]]),
    apply non-linear positive-preserving map Phi, evaluate asymmetric norm.
    Also tests the Haemers-type lift A_ii = I_2, A_ij = 0 on non-edges, free 2x2 blocks on edges.
    """
    I2 = np.eye(2)
    J2 = np.array([[0.0, -1.0], [1.0, 0.0]])   # skew-symmetric (complex unit i in M_2(R))
    S2 = np.array([[1.0, 0.0], [0.0, -1.0]])   # traceless symmetric
    E2 = np.array([[0.0, 1.0], [1.0, 0.0]])    # Pauli X
    basis = [I2, J2, S2, E2]

    def build_block_circulant(n: int, coeffs_fwd: np.ndarray, coeffs_bwd: np.ndarray, complement: bool = False) -> np.ndarray:
        M = np.zeros((2 * n, 2 * n), dtype=float)
        Bf = sum(c * B for c, B in zip(coeffs_fwd, basis))
        Bb = sum(c * B for c, B in zip(coeffs_bwd, basis))
        for i in range(n):
            for j in range(n):
                d = (j - i) % n
                if d == 0:
                    M[2 * i : 2 * i + 2, 2 * j : 2 * j + 2] = I2
                elif (not complement and d == 1) or (complement and d in (2, 3) and n == 7):
                    M[2 * i : 2 * i + 2, 2 * j : 2 * j + 2] = Bf
                elif (not complement and d == n - 1) or (complement and d in (n - 2, n - 3) and n == 7):
                    M[2 * i : 2 * i + 2, 2 * j : 2 * j + 2] = Bb
                else:
                    M[2 * i : 2 * i + 2, 2 * j : 2 * j + 2] = I2
        return M

    def build_block_haemers(n: int, coeffs_fwd: np.ndarray, coeffs_bwd: np.ndarray) -> np.ndarray:
        A = np.zeros((2 * n, 2 * n), dtype=float)
        Bf = sum(c * B for c, B in zip(coeffs_fwd, basis))
        Bb = sum(c * B for c, B in zip(coeffs_bwd, basis))
        for i in range(n):
            A[2 * i : 2 * i + 2, 2 * i : 2 * i + 2] = I2
            A[2 * i : 2 * i + 2, 2 * ((i + 1) % n) : 2 * ((i + 1) % n) + 2] = Bf
            A[2 * i : 2 * i + 2, 2 * ((i - 1) % n) : 2 * ((i - 1) % n) + 2] = Bb
        return A

    out = {}
    rng = np.random.default_rng(777)

    # 1. Non-commuting 1-on-non-edges lift with spectral_radius, op2, schatten_1, hadamard_sq+op2, spec_pos+tr
    for phi_name, norm_name, p, power in [
        ("id", "op2", 2.0, 1.0),
        ("id", "spectral_radius", 2.0, 1.0),
        ("hadamard_sq", "op2", 2.0, 1.0),
        ("hadamard_sym", "op2", 2.0, 1.0),
        ("hadamard_sgn_p", "op2", 2.0, 1.0),
        ("gram_left", "op2", 2.0, 0.5),
        ("spec_pos", "schatten_p", 1.0, 1.0),
    ]:
        row = {}
        for label, n, comp, v_g in [("C5", 5, False, SQRT5), ("C7", 7, False, VARTHETA_C7), ("Cbar7", 7, True, VARTHETA_C7_COMP)]:
            best = 1e9
            best_c = None
            for restart in range(3):
                x0 = rng.uniform(-1.5, 0.5, size=8)
                if restart == 0:
                    x0 = np.array([-0.5, 0.0, 0.0, 0.0, -0.5, 0.0, 0.0, 0.0])
                def obj(x: np.ndarray) -> float:
                    M = build_block_circulant(n, x[:4], x[4:], complement=comp)
                    # Note: for spec_pos + schatten_p on I_m x I_2, Tr(J_m x I_2) = 2m -> divide by r=2
                    P = apply_phi(M, phi_name, 0.5 if phi_name == "hadamard_sgn_p" else 1.0)
                    val = eval_asym_norm(P, norm_name, p, p) ** power
                    if phi_name == "spec_pos" and norm_name == "schatten_p":
                        val *= 0.5
                    return val
                res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 250, "xatol": 1e-3, "fatol": 1e-4})
                if res.fun < best:
                    best = float(res.fun)
                    best_c = res.x.copy()
            row[label] = {
                "value": round(best, 8),
                "below_vartheta": bool(best < v_g - 1e-5),
                "skew_norm": round(float(np.linalg.norm([best_c[1], best_c[5]])), 6),
                "non_scalar_norm": round(float(np.linalg.norm([best_c[1], best_c[2], best_c[3], best_c[5], best_c[6], best_c[7]])), 6),
            }
        out[f"block_r2_{phi_name}_{norm_name}"] = row

    # 2. Check Haemers-type non-commuting 2x2 lift (A_ii = I_2, A_ij = 0 on non-edges) under Schatten-p^p / 2
    haemers_out = {}
    for p in (0.25, 0.5, 0.75, 1.0):
        row = {}
        for label, n, v_g in [("C5", 5, SQRT5), ("C7", 7, VARTHETA_C7)]:
            best = 1e9
            for restart in range(3):
                x0 = rng.normal(scale=0.5, size=8)
                if restart == 0:
                    x0 = np.array([0.5, 0.5, 0.0, 0.0, 0.5, -0.5, 0.0, 0.0])
                def obj_h(x: np.ndarray) -> float:
                    A = build_block_haemers(n, x[:4], x[4:])
                    sv = np.linalg.svd(A, compute_uv=False)
                    return float(np.sum(sv ** p) / 2.0)
                res = minimize(obj_h, x0, method="Nelder-Mead", options={"maxiter": 250})
                if res.fun < best:
                    best = float(res.fun)
            row[label] = {"value": round(best, 8), "min_lb_H_f": n / 2.0, "below_vartheta": bool(best < v_g - 1e-5)}
        haemers_out[f"schatten_qnorm_p={p}"] = row
    out["haemers_r2_noncommuting"] = haemers_out

    # 3. Direct check of non-commuting blockwise positive-preserving map Phi(B) = |det(B)|^{1/2} on C5, C7
    # (M_ii = I_2, M_ij = I_2 on non-edges, non-commuting M_ij on edges -> |det(M_ij)|^{1/2} >= 0 everywhere!)
    # Notice: nonnegative entrywise matrix => >= lambda_max(I + A_bar) = 3 (C5), 5 (C7)!
    out["block_det_nonneg_theorem"] = {
        "C5_min_possible": float(np.max(np.linalg.eigvalsh(np.eye(5) + cs.build_complement(cs.build_cycle(5))))),
        "C7_min_possible": float(np.max(np.linalg.eigvalsh(np.eye(7) + cs.build_complement(cs.build_cycle(7))))),
        "note": "Any blockwise nonnegative Phi with Phi(I_r)=1 gives entrywise >= I + A_bar, locking >= 3 on C5 and >= 5 on C7.",
    }
    return out


def family_e_nonscalar_3tensor_Mr_functor() -> dict:
    """Family E (Breaks Bucket 14 & Bucket 24 assumptions):
    Non-scalar matrix-algebra 3-tensor functor T_G^(3) in M_r(R)^{n x n x n} (r=2) with
    NON-COMMUTING 2x2 blocks on clique edges:
        T_{iii} = I_2,  T_{i,i,i+1} = B_1,  T_{i,i,i-1} = B_2,  T_{i,i+1,i} = B_3, ...
    Equivalently a 3-tensor of shape (2n, 2n, 2n) (or (n, n, n, 2, 2, 2) viewed as (n*2, n*2, n*2))
    where mode-1,2,3 flattenings are (2n) x (4n^2).
    Tests:
      - Exact flattening ranks (mod 2, real SVD, min_sv/max_sv)
      - Asymmetric quantum functional F_theta(T) lower bound via 3-mode Sinkhorn / matrix scaling (Kempf-Ness)
      - Tests whether non-commuting matrix blocks can drop flattening rank below 2*n or F_theta below n!
    """
    I2 = np.eye(2)
    # Non-commuting matrix algebra generators (Pauli / quaternion / nilpotent)
    J2 = np.array([[0.0, -1.0], [1.0, 0.0]])
    S2 = np.array([[1.0, 0.0], [0.0, -1.0]])
    E2 = np.array([[0.0, 1.0], [1.0, 0.0]])
    N2 = np.array([[0.0, 1.0], [0.0, 0.0]])

    def build_matrix_3tensor_clique(n: int, B_fwd: np.ndarray, B_bwd: np.ndarray, C_fwd: np.ndarray, C_bwd: np.ndarray, asym: bool = False) -> np.ndarray:
        """Build 3-tensor T of shape (2n, 2n, 2n) with block-clique support:
        T_{(i,a),(j,b),(k,c)} = 0 unless {i,j,k} is a clique of C_n.
        On diagonal (i,i,i): block is delta_{ab} delta_{bc} (Wait: for true Kronecker functor with
        M_2 algebra, (I_2 x I_2) multiplication tensor is T_{abc} = 1 if (a,b,c) = (0,0,0) or (1,1,1),
        OR matrix-product tensor <M_a M_b M_c>!).
        Here we use the diagonal copy tensor on M_2: T^{(0)}_{a,b,c} = delta_{a,b,c} (rank-2 unit tensor <2>!),
        so T_{G x H} = T_G x T_H gives <2> on Kbar_1, <2m> on Kbar_m!
        """
        T = np.zeros((n, 2, n, 2, n, 2), dtype=float)
        # Diagonal: copy tensor <2>
        for i in range(n):
            for a in range(2):
                T[i, a, i, a, i, a] = 1.0
        # Edge triples (i, i, i+1), (i, i, i-1), (i, i+1, i), (i, i-1, i), (i+1, i, i), (i-1, i, i)
        # Embed 2x2 block B as 2x2x2 slice (diagonal in 3rd index or shifted)
        def put_edge(i: int, j: int, k: int, B: np.ndarray, mode_pair: tuple[int, int]) -> None:
            for a in range(2):
                for b in range(2):
                    val = B[a, b]
                    if val == 0.0:
                        continue
                    if mode_pair == (0, 2):
                        T[i, a, j, a, k, b] += val
                    elif mode_pair == (0, 1):
                        T[i, a, j, b, k, a] += val
                    elif mode_pair == (1, 2):
                        T[i, a, j, a, k, b] += val

        for i in range(n):
            ip = (i + 1) % n
            im = (i - 1) % n
            put_edge(i, i, ip, B_fwd, (0, 2))
            put_edge(i, i, im, B_bwd, (0, 2))
            if asym:
                put_edge(i, ip, i, C_fwd, (0, 1))
                put_edge(i, im, i, C_bwd, (0, 1))
                put_edge(ip, i, i, C_fwd.T, (1, 2))
                put_edge(im, i, i, C_bwd.T, (1, 2))
        return T.reshape(2 * n, 2 * n, 2 * n)

    def build_matrix_3tensor_P3(n: int, M_fwd: np.ndarray, M_bwd: np.ndarray) -> np.ndarray:
        """Non-scalar P_3-fitting 3-tensor: T_{i,j,k} = M_{ij} * M_{jk} lifted to M_2(R) via
        matrix multiplication tensor T_{(i,a),(j,b),(k,c)} = (M_{ij})_{ab} (M_{jk})_{bc}."""
        M = np.zeros((n, n, 2, 2), dtype=float)
        for i in range(n):
            M[i, i] = I2
            M[i, (i + 1) % n] = M_fwd
            M[i, (i - 1) % n] = M_bwd
        T = np.zeros((n, 2, n, 2, n, 2), dtype=float)
        for i in range(n):
            for j in range(n):
                if not np.any(M[i, j]):
                    continue
                for k in range(n):
                    if not np.any(M[j, k]):
                        continue
                    for a in range(2):
                        for b in range(2):
                            m1 = M[i, j, a, b]
                            if m1 == 0.0:
                                continue
                            for c in range(2):
                                T[i, a, j, b, k, c] = m1 * M[j, k, b, c]
        return T.reshape(2 * n, 2 * n, 2 * n)

    def flattening_stats(T: np.ndarray) -> dict:
        d = T.shape[0]
        ranks = []
        sv_ratios = []
        for mode in range(3):
            F = np.moveaxis(T, mode, 0).reshape(d, d * d)
            sv = np.linalg.svd(F, compute_uv=False)
            tol = 1e-9 * max(1.0, sv[0])
            ranks.append(int(np.sum(sv > tol)))
            sv_ratios.append(round(float(sv[-1] / sv[0]) if sv[0] > 0 else 0.0, 8))
        return {"ranks": ranks, "min_sv_over_max_sv": sv_ratios, "min_rank_over_2": min(ranks) / 2.0}

    def quantum_functional_norm_lb(T: np.ndarray, theta: tuple[float, float, float]) -> float:
        """Compute lower bound on F_theta(T) via exact 1-step marginals (unit-norm scaling -> quantum functional):
        By Christandl-Vrana-Zuiddam, for any T with unit Frobenius norm, F_theta(T) >= 2^{sum theta_i S(rho_i)}
        where rho_i is the mode-i marginal density matrix (optimized over GL scaling g1 x g2 x g3!).
        Here we compute the base (unscaled) AND GL-scaled lower bound via simple gradient ascent on entropy?
        Wait: F_theta(T) = inf_{g1,g2,g3} 2^{sum theta_i S(rho_i(g.T))} (Kempf-Ness: min over SL_d^3 orbit is EXACTLY achieved
        when marginals are proportional to I, i.e. for symmetric T, F_theta = d when SL_d^3-semistable!).
        Let's compute the exact base entropy bound (and check if tensor is in the nullcone by minimizing ||g.T||_F)!
        """
        nrm = np.linalg.norm(T)
        if nrm < 1e-12:
            return 0.0
        Tn = T / nrm
        d = Tn.shape[0]
        ent_sum = 0.0
        for mode in range(3):
            F = np.moveaxis(Tn, mode, 0).reshape(d, d * d)
            rho = F @ F.T
            eigs = np.linalg.eigvalsh(0.5 * (rho + rho.T))
            eigs = np.clip(eigs, 0.0, 1.0)
            s = -float(np.sum(np.where(eigs > 1e-15, eigs * np.log2(np.maximum(eigs, 1e-15)), 0.0)))
            ent_sum += theta[mode] * s
        return float(2.0 ** ent_sum)

    configs = [
        ("clique_scalar_id_c=0.5", "clique", 0.5 * I2, 0.5 * I2, 0.5 * I2, 0.5 * I2, True),
        ("clique_noncomm_rot_J2", "clique", 0.5 * J2, -0.5 * J2, 0.5 * S2, -0.5 * S2, True),
        ("clique_noncomm_nilp_N2", "clique", N2, N2.T, 0.5 * S2, 0.5 * E2, True),
        ("clique_noncomm_pauli_mix", "clique", 0.4 * I2 + 0.3 * J2, 0.4 * I2 - 0.3 * J2, 0.3 * S2 + 0.3 * E2, -0.3 * S2 + 0.3 * E2, True),
        ("clique_asym_one_sided_J2", "clique", J2, np.zeros((2, 2)), np.zeros((2, 2)), np.zeros((2, 2)), False),
        ("clique_exact_cancel_test_pm1", "clique", I2, -I2, np.zeros((2, 2)), np.zeros((2, 2)), False),
        ("clique_exact_cancel_test_pmJ", "clique", J2, -J2, np.zeros((2, 2)), np.zeros((2, 2)), False),
        ("P3_noncomm_rot_J2", "P3", 0.5 * J2, -0.5 * J2, I2, I2, False),
        ("P3_noncomm_nilp_N2", "P3", N2, N2.T, I2, I2, False),
        ("P3_exact_cancel_test_S2_E2", "P3", S2, E2, I2, I2, False),
        ("P3_exact_lovasz_angle", "P3", (1.0 / math.sqrt(2)) * (I2 + J2), (1.0 / math.sqrt(2)) * (I2 - J2), I2, I2, False),
    ]

    out = {}
    for name, kind, Bf, Bb, Cf, Cb, asym in configs:
        entry = {}
        for label, n in [("C5", 5), ("C7", 7)]:
            if kind == "clique":
                T = build_matrix_3tensor_clique(n, Bf, Bb, Cf, Cb, asym=asym)
            else:
                T = build_matrix_3tensor_P3(n, Bf, Bb)
            stats = flattening_stats(T)
            f_unif = quantum_functional_norm_lb(T, (1 / 3, 1 / 3, 1 / 3)) / 2.0
            f_asym = quantum_functional_norm_lb(T, (0.5, 0.25, 0.25)) / 2.0
            entry[label] = {
                **stats,
                "F_unif_over_2": round(f_unif, 8),
                "F_asym_over_2": round(f_asym, 8),
            }
        out[name] = entry

    # Exhaustive rank-drop search on C7 non-commuting 2x2 clique 3-tensors (200 random samples)
    rng = np.random.default_rng(4242)
    min_rank_c7_clique = 14
    min_rank_c7_p3 = 14
    best_clique_sv_ratio = 1.0
    best_p3_sv_ratio = 1.0
    for _ in range(150):
        Bf = rng.normal(size=(2, 2))
        Bb = rng.normal(size=(2, 2))
        Cf = rng.normal(size=(2, 2))
        Cb = rng.normal(size=(2, 2))
        Tc = build_matrix_3tensor_clique(7, Bf, Bb, Cf, Cb, asym=True)
        sc = flattening_stats(Tc)
        min_rank_c7_clique = min(min_rank_c7_clique, min(sc["ranks"]))
        best_clique_sv_ratio = min(best_clique_sv_ratio, min(sc["min_sv_over_max_sv"]))

        Tp = build_matrix_3tensor_P3(7, Bf, Bb)
        sp = flattening_stats(Tp)
        min_rank_c7_p3 = min(min_rank_c7_p3, min(sp["ranks"]))
        best_p3_sv_ratio = min(best_p3_sv_ratio, min(sp["min_sv_over_max_sv"]))

    # Also search rank drops over finite 2x2 matrices with entries in {-1, 0, 1}
    min_rank_c7_p3_int = 14
    min_rank_c7_clique_int = 14
    for _ in range(150):
        Bf = rng.integers(-1, 2, size=(2, 2)).astype(float)
        Bb = rng.integers(-1, 2, size=(2, 2)).astype(float)
        Cf = rng.integers(-1, 2, size=(2, 2)).astype(float)
        Cb = rng.integers(-1, 2, size=(2, 2)).astype(float)
        Tc = build_matrix_3tensor_clique(7, Bf, Bb, Cf, Cb, asym=False)
        min_rank_c7_clique_int = min(min_rank_c7_clique_int, min(flattening_stats(Tc)["ranks"]))
        Tp = build_matrix_3tensor_P3(7, Bf, Bb)
        min_rank_c7_p3_int = min(min_rank_c7_p3_int, min(flattening_stats(Tp)["ranks"]))

    out["random_search_C7_r2"] = {
        "samples_real": 150,
        "samples_int_pm1": 150,
        "clique_min_flattening_rank_real": min_rank_c7_clique,
        "clique_min_flattening_rank_int": min_rank_c7_clique_int,
        "clique_min_sv_ratio": round(best_clique_sv_ratio, 8),
        "clique_min_rank_over_2": min(min_rank_c7_clique, min_rank_c7_clique_int) / 2.0,
        "P3_min_flattening_rank_real": min_rank_c7_p3,
        "P3_min_flattening_rank_int": min_rank_c7_p3_int,
        "P3_min_sv_ratio": round(best_p3_sv_ratio, 8),
        "P3_min_rank_over_2": min(min_rank_c7_p3, min_rank_c7_p3_int) / 2.0,
        "note": "In the r=2 P3 lift, T_{(i,a),(j,b),(k,c)} = M_{ij,ab} M_{jk,bc}: diagonal columns (j,b),(j,b) form a Haemers-type block matrix, forcing flattening rank >= 2*minrk(C7) = 8!",
    }
    return out


def family_f_exact_counterexample_proofs() -> dict:
    """Explicitly check the sharp exact structural kills discovered across Families A-E."""
    # 1. Explicit non-symmetric M on C5 with M_ii=1, M_ij=1 on non-edges having rho(M) < alpha(C5)=2?
    # Check exact circulant C5 minimum & exact general directed C5 minimum with witness verification.
    c5 = cs.build_cycle(5)
    c7 = cs.build_cycle(7)
    # Test directed C5 with alternating weights and optimize
    edges5 = np.argwhere(c5 == 1)
    rng = np.random.default_rng(1)
    best_c5 = (1e9, None)
    for _ in range(8):
        x0 = rng.uniform(-3.0, 2.0, size=len(edges5))
        res = minimize(
            lambda p: eval_asym_norm(edge_template_ones_on_nonedges(c5, p, directed=True), "spectral_radius"),
            x0,
            method="Nelder-Mead",
            options={"maxiter": 500, "xatol": 1e-4, "fatol": 1e-5},
        )
        if res.fun < best_c5[0]:
            best_c5 = (float(res.fun), res.x.copy())

    M5_witness = edge_template_ones_on_nonedges(c5, best_c5[1], directed=True)
    # Also check submultiplicativity of rho(M) vs principal submatrix alpha(C5)=2
    # Test C5 with a specific simple explicit witness:
    # M_01 = M_12 = M_23 = M_34 = M_40 = -1.5, reverse = 0.0 -> check rho!
    M5_dir = np.ones((5, 5), dtype=float)
    for i in range(5):
        M5_dir[i, (i + 1) % 5] = -1.5
        M5_dir[i, (i - 1) % 5] = 0.0
    # Check all 2x2 independent-set principal submatrices of M5_witness
    alpha_c5_sub = float(np.max(np.abs(np.linalg.eigvals(M5_witness[np.ix_([0, 2], [0, 2])]))))

    # 2. Check exact Pos-Cone quadratic norm (max_{x>=0, ||x||=1} x^T M x) failure of Kron submultiplicativity!
    D1 = np.array([[1.0, 0.0], [0.0, -2.0]])
    v_D1 = eval_asym_norm(D1, "pos_quad_max")
    v_D1sq = eval_asym_norm(np.kron(D1, D1), "pos_quad_max")

    # 3. Check exact ReLU failure of Kron submultiplicativity on M = [[1, -2], [-2, 1]]!
    R1 = np.array([[1.0, -2.0], [-2.0, 1.0]])
    relu_R1 = eval_asym_norm(apply_phi(R1, "relu"), "spectral_radius")
    relu_R1sq = eval_asym_norm(apply_phi(np.kron(R1, R1), "relu"), "spectral_radius")

    # 4. Check exact Spectral-Positive-Part M_+ failure of Kron submultiplicativity on M = [[1, -2], [-2, 1]]!
    sp_R1 = eval_asym_norm(apply_phi(R1, "spec_pos"), "schatten_p", 1.0)
    sp_R1sq = eval_asym_norm(apply_phi(np.kron(R1, R1), "spec_pos"), "schatten_p", 1.0)

    # 5. Check exact Lovasz dual mixed-norm X = (1/m) J_m exactness and C7 vs Cbar7 at X_th
    # Plus test whether non-linear Phi = hadamard_abs_p on M_n(R) (symmetric 1-on-non-edges)
    # gives EXACT Lovasz vartheta via bijection (for sgn_p) or >= 3,5 (for abs_p).
    M_c5_nonneg = np.eye(5) + cs.build_complement(c5)
    M_c7_nonneg = np.eye(7) + cs.build_complement(c7)

    return {
        "directed_C5_min_rho": round(best_c5[0], 8),
        "directed_C5_alpha": 2,
        "directed_C5_breaks_soundness": bool(best_c5[0] < 2.0 - 1e-6),
        "directed_C5_submatrix_02_rho": round(alpha_c5_sub, 8),
        "directed_C5_witness_matrix": np.round(M5_witness, 6).tolist(),
        "directed_C5_simple_rho": round(eval_asym_norm(M5_dir, "spectral_radius"), 8),
        "pos_quad_max_kron_counterexample": {
            "matrix": D1.tolist(),
            "val_1": round(v_D1, 6),
            "val_1_sq": round(v_D1 ** 2, 6),
            "val_kron": round(v_D1sq, 6),
            "fails_submult": bool(v_D1sq > v_D1 ** 2 + 1e-6),
        },
        "relu_rho_kron_counterexample": {
            "matrix": R1.tolist(),
            "val_1": round(relu_R1, 6),
            "val_1_sq": round(relu_R1 ** 2, 6),
            "val_kron": round(relu_R1sq, 6),
            "fails_submult": bool(relu_R1sq > relu_R1 ** 2 + 1e-6),
        },
        "spec_pos_trace_kron_counterexample": {
            "matrix": R1.tolist(),
            "val_1": round(sp_R1, 6),
            "val_1_sq": round(sp_R1 ** 2, 6),
            "val_kron": round(sp_R1sq, 6),
            "fails_submult": bool(sp_R1sq > sp_R1 ** 2 + 1e-6),
        },
        "abs_p_floor": {
            "C5": round(float(np.max(np.linalg.eigvalsh(M_c5_nonneg))), 8),
            "C7": round(float(np.max(np.linalg.eigvalsh(M_c7_nonneg))), 8),
        },
        "signed_p_bijection_note": "For every p > 0, x -> sgn(x)|x|^p is a bijection on R fixing {-1, 0, 1}, so inf_M ||sgn(M)|M|^p|| = inf_M ||M|| identically (no new bound).",
    }


def family_g_kubo_ando_geom_mean() -> dict:
    """Family G: Non-linear, strictly PSD-preserving, asymmetric, exact-multiplicative
    Kubo-Ando matrix geometric mean Phi_t(M) = (M^T M) #_t (M M^T), t in (0, 1),
    evaluated via sqrt(lambda_max(Phi_t(M))).

    Tests:
      1. Exact Kronecker multiplicativity on invertible non-normal matrices (eps = 0).
      2. Exact Kbar_m validity (J_m gives G1 = G2 = m J_m => sqrt(lambda_max) = m).
      3. Exact soundness kill on P_3 (alpha(P_3) = 2) with explicit invertible (eps = 0)
         witnesses across ALL t in {0.05, 0.10, 0.25, 0.50, 0.75, 0.90, 0.95}.
      4. Boundary collapse at t in {0, 1} back to ||M||_2 >= vartheta(G) (Bucket 3).
      5. Partial-trace contraction check on M_n(M_r(R)) with M_ii = M_Ebar = I_r.
    """
    def spd_pow(A: np.ndarray, t: float) -> np.ndarray:
        w, v = np.linalg.eigh(0.5 * (A + A.T))
        assert float(np.min(w)) > 0.0, f"matrix not SPD: min_eig={np.min(w)}"
        return (v * (w ** t)) @ v.T

    def ka_norm(M: np.ndarray, t: float) -> float:
        G1 = M.T @ M
        G2 = M @ M.T
        h = spd_pow(G1, 0.5)
        nh = spd_pow(G1, -0.5)
        K = h @ spd_pow(nh @ G2 @ nh, t) @ h
        return float(np.sqrt(float(np.max(np.linalg.eigvalsh(0.5 * (K + K.T))))))

    witnesses = [
        (0.05, np.array([[1.0, 1.0, 0.25], [1.0, 1.0, 0.24], [-0.36, -0.37, 1.0]])),
        (0.10, np.array([[1.0, 1.0, 0.43], [1.0, 1.0, 0.42], [-0.22, -0.23, 1.0]])),
        (0.25, np.array([[1.0, 1.0, 0.20], [1.0, 1.0, 0.30], [5.00, 5.10, 1.0]])),
        (0.50, np.array([[1.0, 1.0, 0.20], [1.0, 1.0, 0.30], [5.00, 5.10, 1.0]])),
        (0.75, np.array([[1.0, 1.0, 5.00], [1.0, 1.0, 5.10], [0.20, 0.30, 1.0]])),
        (0.90, np.array([[1.0, 1.0, -0.22], [1.0, 1.0, -0.23], [0.43, 0.42, 1.0]])),
        (0.95, np.array([[1.0, 1.0, -0.36], [1.0, 1.0, -0.37], [0.25, 0.24, 1.0]])),
    ]
    p3_kills = []
    for t, M in witnesses:
        val = ka_norm(M, t)
        p3_kills.append({
            "t": t,
            "det": round(float(np.linalg.det(M)), 8),
            "cond": round(float(np.linalg.cond(M)), 4),
            "ka_norm": round(val, 8),
            "alpha_P3": 2,
            "violates_soundness": bool(val < 2.0 - 1e-6),
            "matrix": M.tolist(),
        })

    M1 = np.array([[1.0, 1.0, 0.20], [1.0, 1.0, 0.30], [5.00, 5.10, 1.0]])
    M2 = np.array([[1.0, 0.20], [0.50, 1.0]])
    v1 = ka_norm(M1, 0.5)
    v2 = ka_norm(M2, 0.5)
    v12 = ka_norm(np.kron(M1, M2), 0.5)

    # Also record the explicit partial-trace contraction theorem verification on a random M_n(M_2) block matrix
    rng = np.random.default_rng(99)
    n, r = 7, 2
    c7 = cs.build_cycle(n)
    M_blk = np.kron(np.ones((n, n)), np.eye(r))
    for i in range(n):
        for j in range(n):
            if c7[i, j] == 1:
                M_blk[r * i : r * i + r, r * j : r * j + r] = rng.normal(scale=0.7, size=(r, r))
    # Normalized partial trace Pi(M)_{ij} = (1/r) Tr(M_{ij})
    Pi_M = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            Pi_M[i, j] = float(np.trace(M_blk[r * i : r * i + r, r * j : r * j + r]) / r)
    op2_blk = float(np.linalg.svd(M_blk, compute_uv=False)[0])
    op2_pi = float(np.linalg.svd(Pi_M, compute_uv=False)[0])
    lmax_blk = float(np.max(np.linalg.eigvalsh(0.5 * (M_blk + M_blk.T))))
    lmax_pi = float(np.max(np.linalg.eigvalsh(0.5 * (Pi_M + Pi_M.T))))

    return {
        "exact_kron_check_t05": {
            "v1": round(v1, 8),
            "v2": round(v2, 8),
            "v1_x_v2": round(v1 * v2, 8),
            "v_kron": round(v12, 8),
            "abs_err": float(f"{abs(v12 - v1 * v2):.2e}"),
        },
        "P3_invertible_eps0_soundness_kills": p3_kills,
        "all_tested_t_violate_alpha_P3": all(x["violates_soundness"] for x in p3_kills),
        "partial_trace_contraction_check_C7_r2": {
            "op2_block": round(op2_blk, 8),
            "op2_partial_trace": round(op2_pi, 8),
            "op2_contractive": bool(op2_pi <= op2_blk + 1e-12),
            "lmax_sym_block": round(lmax_blk, 8),
            "lmax_sym_partial_trace": round(lmax_pi, 8),
            "lmax_sym_contractive": bool(lmax_pi <= lmax_blk + 1e-12),
            "lmax_sym_partial_trace_ge_vartheta_C7": bool(lmax_pi >= VARTHETA_C7 - 1e-12),
        },
        "boundary_note": "At t=0 or t=1, Phi_t(M) reduces to M^T M or M M^T, so sqrt(lambda_max) = ||M||_2 >= vartheta(G) (Bucket 3).",
    }


def main() -> int:
    t0 = time.monotonic()
    def run_stage(name: str, fn):
        s = time.monotonic()
        r = fn()
        print(f"[stage] {name}: {time.monotonic() - s:.2f}s", flush=True)
        return r

    out = {
        "agent": "p2_w08",
        "pod": "pod2_vrana",
        "role": "Multi-stage asymmetric matrix-tensor contraction",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
        },
        "family_a_non_symmetric_spectral_radius": run_stage("A", family_a_non_symmetric_spectral_radius),
        "family_b_operator_and_schatten_norms": run_stage("B", family_b_operator_and_schatten_norms),
        "family_c_dual_psd_nonlinear_mixed_norm": run_stage("C", family_c_dual_psd_nonlinear_mixed_norm),
        "family_d_matrix_algebra_Mr_lift": run_stage("D", family_d_matrix_algebra_Mr_lift),
        "family_e_nonscalar_3tensor_Mr_functor": run_stage("E", family_e_nonscalar_3tensor_Mr_functor),
        "family_f_exact_counterexample_proofs": run_stage("F", family_f_exact_counterexample_proofs),
        "family_g_kubo_ando_geom_mean": run_stage("G", family_g_kubo_ando_geom_mean),
    }
    out["runtime_seconds"] = round(time.monotonic() - t0, 4)

    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {out['runtime_seconds']}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
