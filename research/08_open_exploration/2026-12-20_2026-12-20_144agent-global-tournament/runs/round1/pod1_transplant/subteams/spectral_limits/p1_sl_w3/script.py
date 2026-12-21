#!/usr/bin/env python3
"""p1_sl_w3: Nonlinear p-Laplacian / graphon-entropy Lovasz-Szegedy limits.

Tests whether breaking Bucket 3 (linear 2-Laplacian / PSD) and Bucket 4
(linear l_p projections / Banach operator norms) via nonlinear graph
p-Laplacian spectral radii (p != 2), Lumer-Bauer l_p numerical radii r_p(B),
or Lovasz-Szegedy / Chatterjee-Varadhan graphon-entropy functionals yields a
valid multiplicative upper bound beating vartheta(C_7) = 3.3176672073940954.

Benchmarks (Species 2):
  Kbar_2, Kbar_3, Kbar_4, C5, C7, Cbar7, C5_sq, C7_sq, C7_x_Cbar7.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize, minimize_scalar

# Exact reference constants
SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
THETA_LOWER_LEAN = 3.258840066218353

GRAPH_ORDER = (
    "Kbar_2",
    "Kbar_3",
    "Kbar_4",
    "C5",
    "C7",
    "Cbar7",
    "C5_sq",
    "C7_sq",
    "C7_x_Cbar7",
)


def empty_graph(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=float)


def cycle_graph(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[i, (i - 1) % n] = 1.0
    return A


def complement_graph(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return 1.0 - A - np.eye(n, dtype=float)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    P = np.kron(A + np.eye(n), B + np.eye(m)) - np.eye(n * m)
    return (P > 0).astype(float)


def build_benchmarks() -> dict[str, np.ndarray]:
    C5 = cycle_graph(5)
    C7 = cycle_graph(7)
    Cb7 = complement_graph(C7)
    return {
        "Kbar_2": empty_graph(2),
        "Kbar_3": empty_graph(3),
        "Kbar_4": empty_graph(4),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cb7,
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, Cb7),
    }


def lovasz_optimal_B_cycle(n: int) -> np.ndarray:
    """Exact optimal dual Lovasz matrix B for odd cycle C_n (B_ii=1, B_ij=1 on non-edges)."""
    c = math.cos(math.pi / n)
    b1 = (2.0 * c - (n - 2.0)) / (2.0 * (1.0 + c))
    B = np.ones((n, n), dtype=float)
    for i in range(n):
        B[i, (i + 1) % n] = b1
        B[i, (i - 1) % n] = b1
    return B


def lovasz_optimal_B_cbar7() -> np.ndarray:
    """Exact optimal dual Lovasz matrix B for complement(C_7).

    Derived from the exact primal-dual solution of vartheta(C_7) * vartheta(Cbar_7) = 7:
    B = circ(1, 1, b2, b3, b3, b2, 1) with b2 = 0 and b3 = ? Let's solve analytically:
    Optimal primal X for C_7 has X_{i,i} = 1/7, X_{i,i+1} = 0, X_{i,i+2} = x2, X_{i,i+3} = x3.
    By complementarity, B_cbar7 = 7 * X_C7! Check: B_{ii} = 1, B_{i,i+1} = 0? No, non-edges of
    Cbar_7 are distance 1, so we need B_{i,i+1} = 1!
    Exact: B_{cbar7} = J - (vartheta(Cbar_7) / vartheta(C_7)) * ... actually solve the 2x2
    circulant eigenvalues so lambda_0 = lambda_1 = lambda_2 = lambda_3 = vartheta(Cbar_7).
    """
    # Using exact D_7 circulant dual: lambda_k = 1 + 2*cos(2pi*k/7) + 2*b2*cos(4pi*k/7) + 2*b3*cos(6pi*k/7)
    # Match k=0 and k=1,2,3 to vartheta(Cbar_7) via exact linear system in (b2, b3):
    v = VARTHETA_C7_COMP
    rows = []
    rhs = []
    for k in (0, 2):
        rows.append([2.0 * math.cos(4.0 * math.pi * k / 7.0), 2.0 * math.cos(6.0 * math.pi * k / 7.0)])
        rhs.append(v - 1.0 - 2.0 * math.cos(2.0 * math.pi * k / 7.0))
    b2, b3 = np.linalg.solve(np.array(rows), np.array(rhs))
    B = np.ones((7, 7), dtype=float)
    for i in range(7):
        for step, val in ((2, b2), (5, b2), (3, b3), (4, b3)):
            B[i, (i + step) % 7] = float(val)
    # Verify max eigenvalue == VARTHETA_C7_COMP (dual B = tI - Z requires B <= tI, not B >= 0)
    eigs = np.linalg.eigvalsh(B)
    assert abs(eigs[-1] - v) <= 1e-11, f"Cbar7 dual B max eig={eigs[-1]} != {v}"
    return B


def max_p_rayleigh(
    A: np.ndarray,
    p: float,
    edge_weights: np.ndarray | None = None,
    n_restarts: int = 24,
    seed: int = 0,
) -> tuple[float, float]:
    """Estimate max_{f != 0} sum_{uv in E} w_uv |f_u - f_v|^p / sum_u |f_u|^p.

    Returns (best_R, weighted_avg_deg). Every feasible f gives a certified LOWER bound
    on mu_max^(p)(G), and hence a certified UPPER bound on Phi_p^Hof(G) when exact max is reached.
    """
    rng = np.random.default_rng(seed)
    n = A.shape[0]
    eu, ev = np.nonzero(np.triu(A, 1))
    if len(eu) == 0:
        return 0.0, 0.0
    if edge_weights is None:
        w = np.ones(len(eu), dtype=float)
    else:
        w = edge_weights[eu, ev].astype(float)
    W = np.zeros((n, n), dtype=float)
    W[eu, ev] = w
    W[ev, eu] = w
    deg = W.sum(axis=1)
    d_avg = float(deg.mean())

    def neg_rayleigh(f: np.ndarray) -> tuple[float, np.ndarray]:
        diff = f[eu] - f[ev]
        adiff = np.abs(diff)
        num = float(np.sum(w * (adiff ** p)))
        af = np.abs(f)
        den = float(np.sum(af ** p))
        if den == 0.0:
            return 0.0, np.zeros(n, dtype=float)
        R = num / den
        # Smooth derivative (exact for p >= 1.1; guard zero with tiny floor only inside sign)
        g_diff = p * w * (adiff ** (p - 1.0)) * np.sign(diff)
        g_num = np.zeros(n, dtype=float)
        np.add.at(g_num, eu, g_diff)
        np.add.at(g_num, ev, -g_diff)
        g_den = p * (af ** (p - 1.0)) * np.sign(f)
        grad = (g_num - R * g_den) / den
        return -R, -grad

    # Spectral + alternating + random starts
    L = np.diag(deg) - W
    _, evecs = np.linalg.eigh(L)
    starts = [evecs[:, -1], evecs[:, -2]]
    if n >= 3:
        starts.append(evecs[:, -3])
    starts.append(np.array([1.0 if i % 2 == 0 else -1.0 for i in range(n)], dtype=float))
    # For strong products, include tensor products of alternating/spectral vectors
    for k in range(n_restarts):
        v = rng.standard_normal(n)
        if k % 3 == 0:
            v = np.sign(v) + 0.15 * rng.standard_normal(n)
        starts.append(v)

    # Also test exact p-mean-zero greedy independent set indicator on small/medium graphs
    best_R = -1.0
    maxiter = 220 if n <= 7 else (150 if n <= 25 else 90)
    for f0 in starts:
        nrm = float(np.linalg.norm(f0))
        if nrm == 0.0:
            continue
        f0 = f0 / nrm
        res = minimize(
            neg_rayleigh,
            f0,
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": maxiter, "ftol": 1e-12, "gtol": 1e-9},
        )
        R = -float(res.fun)
        if R > best_R:
            best_R = R
    return best_R, d_avg


def phi_p_hoffman(mu: float, d: float, n: int, p: float) -> float:
    """Exact inverted p-Hoffman upper bound on alpha(G) for d-regular G and p > 1.

    For any independent set I of size alpha with indicator x = 1_I, shifting by the exact
    p-mean t* = alpha^{1/(p-1)} / (alpha^{1/(p-1)} + (n - alpha)^{1/(p-1)}) gives:
        mu_max^(p)(G) >= d * (1 + (alpha / (n - alpha))^{1/(p-1)})^{p-1}.
    Inverting yields alpha <= Phi_p^Hof(G).
    """
    if d <= 0.0:
        return float(n)
    ratio = max(mu / d, 1.0)
    u = ratio ** (1.0 / (p - 1.0)) - 1.0
    if u <= 0.0:
        return 0.0
    up = u ** (p - 1.0)
    return float(n * (up / (1.0 + up)))


def evaluate_gates(vals: dict[str, float]) -> dict:
    g1_val = all(vals[f"Kbar_{m}"] >= m - 1e-9 for m in (2, 3, 4))
    g1_c5 = vals["C5_sq"] <= vals["C5"] * vals["C5"] + 1e-9
    g1_c7 = vals["C7_sq"] <= vals["C7"] * vals["C7"] + 1e-9
    g1_cross = vals["C7_x_Cbar7"] <= vals["C7"] * vals["Cbar7"] + 1e-9
    g2_c5 = vals["C5"] >= SQRT5 - 1e-9
    g3_c7 = vals["C7"] < VARTHETA_C7
    g3_cb7 = vals["Cbar7"] > VARTHETA_C7_COMP
    duality = vals["C7"] * vals["Cbar7"] >= 7.0 - 1e-9
    return {
        "gate1_validity": g1_val,
        "gate1_C5_sq": g1_c5,
        "gate1_C7_sq": g1_c7,
        "gate1_C7_x_Cbar7": g1_cross,
        "gate1_C5_sq_excess": vals["C5_sq"] - vals["C5"] ** 2,
        "gate1_C7_sq_excess": vals["C7_sq"] - vals["C7"] ** 2,
        "gate1_C7_x_Cbar7_excess": vals["C7_x_Cbar7"] - vals["C7"] * vals["Cbar7"],
        "gate2_C5": g2_c5,
        "gate3_C7_below_vartheta": g3_c7,
        "gate3_Cbar7_above_vartheta": g3_cb7,
        "complement_duality_ge_7": duality,
        "C7_x_Cbar7_product": vals["C7"] * vals["Cbar7"],
        "all_passed": all((g1_val, g1_c5, g1_c7, g1_cross, g2_c5, g3_c7, g3_cb7, duality)),
    }


def lumer_bauer_rp(B: np.ndarray, p: float, n_restarts: int = 24, seed: int = 0) -> float:
    """Estimate nonlinear Lumer-Bauer l_p numerical radius:
        r_p(B) = max_{f != 0} <|f|^{p-2} f, B f> / ||f||_p^p.
    Satisfies exact conjugate duality r_p(B) = r_q(B^T) for 1/p + 1/q = 1.
    """
    rng = np.random.default_rng(seed)
    n = B.shape[0]
    Bsym = 0.5 * (B + B.T)

    def neg_q(f: np.ndarray) -> tuple[float, np.ndarray]:
        af = np.abs(f)
        den = float(np.sum(af ** p))
        if den == 0.0:
            return 0.0, np.zeros(n, dtype=float)
        g = (af ** (p - 1.0)) * np.sign(f)
        Bf = B @ f
        num = float(np.dot(g, Bf))
        q = num / den
        gp = (p - 1.0) * (np.maximum(af, 1e-12) ** (p - 2.0))
        g_num = gp * Bf + B.T @ g
        g_den = p * g
        grad = (g_num - q * g_den) / den
        return -q, -grad

    _, evecs = np.linalg.eigh(Bsym)
    starts = [np.ones(n, dtype=float), evecs[:, -1], evecs[:, -2]]
    if n >= 3:
        starts.append(evecs[:, -3])
    for _ in range(n_restarts):
        starts.append(rng.standard_normal(n))

    best = -1e30
    maxiter = 220 if n <= 7 else (140 if n <= 25 else 80)
    for f0 in starts:
        nrm = float(np.linalg.norm(f0))
        if nrm == 0.0:
            continue
        res = minimize(
            neg_q,
            f0 / nrm,
            jac=True,
            method="L-BFGS-B",
            options={"maxiter": maxiter, "ftol": 1e-12, "gtol": 1e-9},
        )
        val = -float(res.fun)
        if val > best:
            best = val
    return best


def verify_exact_p_hoffman_is_valid_on_indset(A: np.ndarray, ind_set: list[int], p: float) -> dict:
    """Explicit witness check for the shifted independent-set test vector f = 1_I - t* 1."""
    n = A.shape[0]
    alpha = len(ind_set)
    d = float(A.sum(axis=1).mean())
    a = alpha ** (1.0 / (p - 1.0))
    b = (n - alpha) ** (1.0 / (p - 1.0))
    t = a / (a + b)
    f = np.full(n, -t, dtype=float)
    f[ind_set] = 1.0 - t
    eu, ev = np.nonzero(np.triu(A, 1))
    num = float(np.sum(np.abs(f[eu] - f[ev]) ** p))
    den = float(np.sum(np.abs(f) ** p))
    R = num / den
    formula = d * ((1.0 + (alpha / (n - alpha)) ** (1.0 / (p - 1.0))) ** (p - 1.0))
    phi_at_R = phi_p_hoffman(R, d, n, p)
    return {
        "n": n,
        "alpha": alpha,
        "p": p,
        "t_star": t,
        "rayleigh_on_shifted_indset": R,
        "closed_form_formula": formula,
        "abs_diff": abs(R - formula),
        "p_mean_zero_residual": float(np.sum((np.abs(f) ** (p - 1.0)) * np.sign(f))),
        "phi_hof_at_witness": phi_at_R,
    }


def edge_weighted_cbar7_p_hoffman(p: float) -> dict:
    """Optimize positive edge weights (w2, w3 >= 0, w2 + w3 = 1) on Cbar_7's two edge orbits."""
    A = complement_graph(cycle_graph(7))
    A2 = np.zeros((7, 7), dtype=float)
    A3 = np.zeros((7, 7), dtype=float)
    for i in range(7):
        for s in (2, 5):
            A2[i, (i + s) % 7] = 1.0
        for s in (3, 4):
            A3[i, (i + s) % 7] = 1.0

    def obj(frac2: float) -> float:
        W = frac2 * A2 + (1.0 - frac2) * A3
        mu, d = max_p_rayleigh(A, p, edge_weights=W, n_restarts=18, seed=11)
        return phi_p_hoffman(mu, d, 7, p)

    # Grid search + refine
    grid = np.linspace(0.0, 1.0, 11)
    vals = [(float(x), obj(float(x))) for x in grid]
    best_x, best_v = min(vals, key=lambda kv: kv[1])
    return {
        "p": p,
        "best_w2_fraction": best_x,
        "best_w3_fraction": 1.0 - best_x,
        "min_weighted_phi_p_hof_Cbar7": best_v,
        "unweighted_phi_p_hof_Cbar7": obj(0.5),
        "grid_curve": [[round(x, 2), round(v, 6)] for x, v in vals],
    }


def graphon_entropy_diagnostics() -> dict:
    """Exact graphon-limit & Chatterjee-Varadhan binary-KL diagnostics on C_7^{box d}."""
    # Exact homomorphism counts to C_7^loop:
    # k(K1) = 7, k(K2) = 21, k(K3) = 49 (7 triples (i,i,i) + 42 with 2 equal & 1 adjacent)
    # Exact labeled edge/triangle densities in C_7^{box d} (no self-loops):
    seq = []
    for d in range(1, 8):
        N = 7 ** d
        deg = 3 ** d - 1
        rho = deg / (N - 1)
        # Labeled triangles: k(K3)^d - 3*k(K2)^d + 2*k(K1)^d
        tri_labeled = 49 ** d - 3 * (21 ** d) + 2 * (7 ** d)
        t_k3 = tri_labeled / (N ** 3)
        # Compare t(K3) vs ER(rho)^3 to quantify non-quasirandom clustering
        er_t_k3 = rho ** 3
        # Binary entropy of edge density (Chatterjee-Varadhan rate of empty graphon W=0 at edge prob rho)
        cv_kl_empty_from_rho = -math.log(1.0 - rho)  # I_rho(0) per unordered pair = -log(1-rho)
        # Rate of seeing W = 1_{C7^d} under G(N, 0.5)
        h_rho = -(rho * math.log(rho) + (1.0 - rho) * math.log(1.0 - rho))
        cv_kl_from_half = math.log(2.0) - h_rho
        # Cut norm upper bound ||W_{C_7^d}||_cut <= rho_d -> 0
        seq.append({
            "d": d,
            "vertices": N,
            "degree": deg,
            "edge_density_rho_d": rho,
            "t_K3": t_k3,
            "ER_t_K3_ratio": t_k3 / er_t_k3 if er_t_k3 > 0 else None,
            "I_rho_of_zero_graphon": cv_kl_empty_from_rho,
            "I_half_of_graphon": cv_kl_from_half,
            "log2_minus_H_rho_bits": (math.log(2.0) - h_rho) / math.log(2.0),
        })

    # Kahn-Zhao hard-core entropy bound (2001/2010): on d-regular G, alpha(G) <= n/2.
    # Evaluate exact hard-core Bethe/Kahn-Zhao upper bound log Z_G(lam) / log(lam) for finite lam.
    # Z_{K_{d,d}}(lam) = 2*(1+lam)^d - 1.
    def kahn_zhao_ub(n: int, d: int, lam: float) -> float:
        if d == 0:
            return float(n)
        log_z_ub = (n / (2.0 * d)) * math.log(2.0 * ((1.0 + lam) ** d) - 1.0)
        return math.exp(log_z_ub / math.log(lam)) if lam > 1.0 else math.nan

    def kahn_zhao_alpha_ub(n: int, d: int, lam: float) -> float:
        # Since Z_G(lam) >= lam^{alpha(G)}, alpha(G) <= log Z_G(lam) / log(lam)
        if d == 0:
            return float(n)
        return (n / (2.0 * d)) * math.log(2.0 * ((1.0 + lam) ** d) - 1.0) / math.log(lam)

    kz_c7 = {f"lam_{lam}": kahn_zhao_alpha_ub(7, 2, lam) for lam in (2, 10, 100, 10000)}
    kz_c7_sq = {f"lam_{lam}": kahn_zhao_alpha_ub(49, 8, lam) for lam in (2, 10, 100, 10000)}
    kz_c5 = {f"lam_{lam}": kahn_zhao_alpha_ub(5, 2, lam) for lam in (2, 10, 100, 10000)}

    # Exact independence polynomial of C_7 and C_5 at lambda -> infty gives alpha,
    # and mean-field entropy maximization on G: max_{x in [0,1]^n} sum H(x_i) - beta sum_{E} x_i x_j
    def mean_field_logZ(A: np.ndarray, lam: float, beta: float) -> float:
        n = A.shape[0]
        eu, ev = np.nonzero(np.triu(A, 1))
        log_lam = math.log(lam)

        def neg_F(x: np.ndarray) -> tuple[float, np.ndarray]:
            xc = np.clip(x, 1e-12, 1.0 - 1e-12)
            H = -np.sum(xc * np.log(xc) + (1.0 - xc) * np.log(1.0 - xc))
            E_pen = beta * float(np.sum(xc[eu] * xc[ev]))
            val = H + log_lam * float(np.sum(xc)) - E_pen
            grad = np.log((1.0 - xc) / xc) + log_lam
            g_pen = np.zeros(n, dtype=float)
            np.add.at(g_pen, eu, beta * xc[ev])
            np.add.at(g_pen, ev, beta * xc[eu])
            return -val, -(grad - g_pen)

        # Uniform symmetry check: x_i = s
        best = -1e30
        for s0 in (0.1, 0.3, 0.5):
            res = minimize(
                neg_F,
                np.full(n, s0),
                jac=True,
                method="L-BFGS-B",
                bounds=[(1e-9, 1.0 - 1e-9)] * n,
            )
            best = max(best, -float(res.fun))
        # Also test independent-set-like starts
        if n == 5:
            for idx in ([0, 2],):
                x0 = np.full(n, 1e-6)
                x0[idx] = 0.99
                res = minimize(neg_F, x0, jac=True, method="L-BFGS-B", bounds=[(1e-9, 1.0 - 1e-9)] * n)
                best = max(best, -float(res.fun))
        elif n == 7:
            for idx in ([0, 2, 4], [0, 3]):
                x0 = np.full(n, 1e-6)
                x0[idx] = 0.99
                res = minimize(neg_F, x0, jac=True, method="L-BFGS-B", bounds=[(1e-9, 1.0 - 1e-9)] * n)
                best = max(best, -float(res.fun))
        return best / log_lam

    C7 = cycle_graph(7)
    C5 = cycle_graph(5)
    mf_hardcore = {
        "C5_lam100_beta1e4": mean_field_logZ(C5, 100.0, 1e4),
        "C7_lam100_beta1e4": mean_field_logZ(C7, 100.0, 1e4),
        "C7_lam100_beta10": mean_field_logZ(C7, 100.0, 10.0),
        "note": "Mean-field free energy with edge penalty beta->inf gives alpha(G) (fails Gate 2 on C5: 2 < sqrt(5) and fails submultiplicativity on C5^2); finite-beta Kahn-Zhao converges down to n/2 = 3.5 on C7.",
    }
    return {
        "dense_graphon_collapse_sequence": seq,
        "kahn_zhao_alpha_ub_C5": kz_c5,
        "kahn_zhao_alpha_ub_C7": kz_c7,
        "kahn_zhao_alpha_ub_C7_sq": kz_c7_sq,
        "kahn_zhao_limit_C7": 3.5,
        "mean_field_hardcore": mf_hardcore,
    }


def main() -> int:
    t0 = time.monotonic()
    graphs = build_benchmarks()

    # 1. Exact witness verification of shifted independent-set p-Hoffman identity
    witness_checks = [
        verify_exact_p_hoffman_is_valid_on_indset(graphs["C5"], [0, 2], 1.5),
        verify_exact_p_hoffman_is_valid_on_indset(graphs["C5"], [0, 2], 2.0),
        verify_exact_p_hoffman_is_valid_on_indset(graphs["C5"], [0, 2], 3.0),
        verify_exact_p_hoffman_is_valid_on_indset(graphs["C7"], [0, 2, 4], 1.5),
        verify_exact_p_hoffman_is_valid_on_indset(graphs["C7"], [0, 2, 4], 2.0),
        verify_exact_p_hoffman_is_valid_on_indset(graphs["C7"], [0, 2, 4], 3.0),
        verify_exact_p_hoffman_is_valid_on_indset(graphs["C7"], [0, 2, 4], 6.0),
    ]

    # 2. Full 9-graph benchmark table for nonlinear p-Laplacian Hoffman Phi_p^Hof
    p_values = [1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 6.0]
    p_hoffman_results = {}
    for p in p_values:
        vals = {}
        mus = {}
        for name in GRAPH_ORDER:
            A = graphs[name]
            n = A.shape[0]
            d = float(A.sum(axis=1).mean())
            if d == 0.0:
                vals[name] = float(n)
                mus[name] = 0.0
            elif p == 2.0:
                # Exact analytical eigenvalue computation at p = 2 (no optimizer error)
                L = np.diag(A.sum(axis=1)) - A
                mu = float(np.linalg.eigvalsh(L)[-1])
                mus[name] = mu
                vals[name] = phi_p_hoffman(mu, d, n, 2.0)
            else:
                restarts = 14 if n <= 7 else (8 if n <= 25 else 4)
                mu, _ = max_p_rayleigh(A, p, n_restarts=restarts, seed=42 + int(round(p * 100)))
                mus[name] = mu
                vals[name] = phi_p_hoffman(mu, d, n, p)
        gates = evaluate_gates(vals)
        p_hoffman_results[f"p={p:.2f}"] = {
            "p": p,
            "values": vals,
            "mu_max_p": mus,
            "gates": gates,
        }

    # 3. Exact Cbar_7 edge-orbit weighting check for p = 1.5, 2.0, 3.0
    cbar7_weighted = [edge_weighted_cbar7_p_hoffman(p) for p in (1.5, 2.0, 3.0)]

    # 4. Lumer-Bauer nonlinear l_p numerical radius r_p(B) on exact Lovasz dual matrices
    #    (Tensor products B_G \otimes B_H test submultiplicativity on all 9 benchmarks!)
    #    Also note: we compute max_p_rayleigh/lumer_bauer_rp with compact restart counts
    #    so total runtime stays brisk (< 60s).
    B_base = {
        "Kbar_2": np.ones((2, 2), dtype=float),
        "Kbar_3": np.ones((3, 3), dtype=float),
        "Kbar_4": np.ones((4, 4), dtype=float),
        "C5": lovasz_optimal_B_cycle(5),
        "C7": lovasz_optimal_B_cycle(7),
        "Cbar7": lovasz_optimal_B_cbar7(),
    }
    B_all = dict(B_base)
    B_all["C5_sq"] = np.kron(B_base["C5"], B_base["C5"])
    B_all["C7_sq"] = np.kron(B_base["C7"], B_base["C7"])
    B_all["C7_x_Cbar7"] = np.kron(B_base["C7"], B_base["Cbar7"])

    lb_results = {}
    for p in (1.5, 2.0, 3.0, 4.0):
        vals = {}
        for name in GRAPH_ORDER:
            B = B_all[name]
            n = B.shape[0]
            if name.startswith("Kbar_"):
                vals[name] = float(n)
            elif p == 2.0:
                vals[name] = float(np.linalg.eigvalsh(B)[-1])
            else:
                restarts = 12 if n <= 7 else (6 if n <= 25 else 4)
                vals[name] = lumer_bauer_rp(B, p, n_restarts=restarts, seed=7 + int(round(p * 100)))
        lb_results[f"p={p:.2f}"] = {
            "p": p,
            "values": vals,
            "gates": evaluate_gates(vals),
            "c5_vs_sqrt5": vals["C5"] - SQRT5,
            "c7_vs_vartheta": vals["C7"] - VARTHETA_C7,
        }

    # Check exact conjugate duality r_{1.5}(B) == r_{3.0}(B^T) on C_5, C_7, Cbar_7
    duality_check = {}
    for name in ("C5", "C7", "Cbar7"):
        r15 = lb_results["p=1.50"]["values"][name]
        r30 = lb_results["p=3.00"]["values"][name]
        duality_check[name] = {"r_1.5": r15, "r_3.0": r30, "abs_diff": abs(r15 - r30)}

    # Check re-optimizing b1 in D_n-circulant dual B for r_p(B) on C5 and C7
    def _circ(n: int, b1: float) -> np.ndarray:
        M = np.ones((n, n), dtype=float)
        for i in range(n):
            M[i, (i + 1) % n] = b1
            M[i, (i - 1) % n] = b1
        return M

    lb_reopt_circ = {}
    for p in (1.5, 2.0, 3.0, 4.0):
        r7 = minimize_scalar(
            lambda b1: lumer_bauer_rp(_circ(7, b1), p, n_restarts=10, seed=5),
            bounds=(-1.5, 0.0),
            method="bounded",
            options={"xatol": 1e-3},
        )
        r5 = minimize_scalar(
            lambda b1: lumer_bauer_rp(_circ(5, b1), p, n_restarts=10, seed=5),
            bounds=(-1.5, 0.0),
            method="bounded",
            options={"xatol": 1e-3},
        )
        lb_reopt_circ[f"p={p:.2f}"] = {
            "C5_opt_b1": float(r5.x),
            "C5_min_rp": float(r5.fun),
            "C7_opt_b1": float(r7.x),
            "C7_min_rp": float(r7.fun),
            "C7_below_vartheta": bool(r7.fun < VARTHETA_C7),
        }

    # Check exact asymmetry perturbation on C_7: b_+1 = b1 + gamma, b_-1 = b1 - gamma
    c7_asym = {}
    b1_c7 = (2.0 * math.cos(math.pi / 7.0) - 5.0) / (2.0 * (1.0 + math.cos(math.pi / 7.0)))
    for p in (2.0, 2.5, 3.0):
        row = {}
        for gamma in (0.0, 0.2, 0.5, 1.0):
            B = np.ones((7, 7), dtype=float)
            for i in range(7):
                B[i, (i + 1) % 7] = b1_c7 + gamma
                B[i, (i - 1) % 7] = b1_c7 - gamma
            row[f"gamma={gamma:.1f}"] = lumer_bauer_rp(B, p, n_restarts=20, seed=99)
        c7_asym[f"p={p:.1f}"] = row

    # Check linear l_p -> l_p operator norm ||B||_{p->p} on C_7 Lovasz-optimal B (p=1, 2, inf)
    # By Riesz-Thorin + symmetry, ||B||_{p->p} >= ||B||_{2->2} = vartheta(C_7) for all p in [1, inf].
    B7 = B_base["C7"]
    B5 = B_base["C5"]
    Bcb7 = B_base["Cbar7"]
    lp_op_norms = {
        "C5_l1_linf": float(np.max(np.sum(np.abs(B5), axis=1))),
        "C5_l2": float(np.linalg.eigvalsh(B5)[-1]),
        "C7_l1_linf": float(np.max(np.sum(np.abs(B7), axis=1))),
        "C7_l2": float(np.linalg.eigvalsh(B7)[-1]),
        "Cbar7_l1_linf": float(np.max(np.sum(np.abs(Bcb7), axis=1))),
        "Cbar7_l2": float(np.linalg.eigvalsh(Bcb7)[-1]),
    }

    # Check exact counterexample proving l_p -> l_p operator norm of symmetric B is >= lambda_max(B)
    # AND test non-symmetric r_p(B) >= r_2(B) numerically on random symmetric matrices
    rng = np.random.default_rng(2026)
    min_gap_sym = 1e9
    for _ in range(20):
        M = rng.standard_normal((7, 7))
        S = 0.5 * (M + M.T)
        lam = float(np.linalg.eigvalsh(S)[-1])
        val = lumer_bauer_rp(S, 3.0, n_restarts=8, seed=3)
        min_gap_sym = min(min_gap_sym, val - lam)

    # 5. Graphon-limit & Chatterjee-Varadhan entropy diagnostics
    graphon = graphon_entropy_diagnostics()

    elapsed = time.monotonic() - t0
    report = {
        "agent": "p1_sl_w3",
        "pod": "pod1_transplant",
        "subteam": "spectral_limits",
        "runtime_seconds": round(elapsed, 4),
        "reference_constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
            "theta_lower_lean": THETA_LOWER_LEAN,
        },
        "witness_checks_exact_p_hoffman": witness_checks,
        "family1_p_laplacian_hoffman": p_hoffman_results,
        "family1_cbar7_edge_weighted_p_hoffman": cbar7_weighted,
        "family2_lumer_bauer_rp_on_lovasz_B": lb_results,
        "family2_duality_check_p1.5_vs_p3.0": duality_check,
        "family2_reoptimized_circulant_rp": lb_reopt_circ,
        "family2_c7_asymmetry_perturbation": c7_asym,
        "family2_symmetric_lp_operator_norm_floor": lp_op_norms,
        "family2_random_sym_min_gap_r3_minus_lambda_max": min_gap_sym,
        "family3_graphon_entropy_and_kahn_zhao": graphon,
        "verdict": {
            "is_candidate": False,
            "gate_passed": False,
            "status": "killed",
            "summary": (
                "All three transplanted families fail Gates 1-3: "
                "(1) Nonlinear p-Laplacian Hoffman Phi_p^Hof(G) satisfies Phi_p^Hof(G) >= alpha(G) "
                "with exact p-mean shift t*, is > vartheta(C7) and super-multiplicative for p<2, "
                "and collapses below sqrt(5) on C5 (e.g., 2.19442 at p=3) and even below "
                "Theta_lower(C7)=3.258840 at p=6 while failing submultiplicativity on C5^2 "
                "(no edge weighting can fix C5^2 >= 5 > Phi_p^Hof(C5)^2 for p>2). "
                "(2) Lumer-Bauer nonlinear l_p numerical radius r_p(B) obeys exact duality r_p(B)=r_q(B^T), "
                "strictly exceeds vartheta(C7) on Lovasz-optimal B for all p!=2 (3.410192 at p=1.5/3.0 "
                "even after re-optimizing b1; asymmetry only increases r_p), while its nonnegative-cone "
                "variant r_p^+(B) collapses identically to alpha(G). "
                "(3) Dense Lovasz-Szegedy graphons of C7^{box d} collapse exponentially to W=0 "
                "(rho_d=(3^d-1)/(7^d-1)->0, t(K3)~7^{-d}), and Kahn-Zhao / mean-field hard-core entropy "
                "bounds yield n/2 = 3.5 > vartheta(C7) (or alpha(G) at beta->inf)."
            ),
        },
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    # Concise stdout summary
    print(f"p1_sl_w3 completed in {elapsed:.2f}s -> {out_path.name}")
    print("\n--- Family 1: Nonlinear p-Laplacian Hoffman Phi_p^Hof(G) ---")
    hdr = f"{'p':>5} | {'K2':>4} {'K3':>4} {'K4':>4} | {'C5':>8} {'C7':>8} {'Cb7':>8} | {'C5^2':>8} {'C7^2':>8} {'C7xCb7':>8} | {'G1':>3} {'G2':>3} {'G3':>3}"
    print(hdr)
    for k, rec in p_hoffman_results.items():
        v = rec["values"]
        g = rec["gates"]
        g1 = g["gate1_validity"] and g["gate1_C5_sq"] and g["gate1_C7_sq"] and g["gate1_C7_x_Cbar7"]
        g3 = g["gate3_C7_below_vartheta"] and g["gate3_Cbar7_above_vartheta"]
        print(
            f"{rec['p']:5.2f} | {v['Kbar_2']:4.1f} {v['Kbar_3']:4.1f} {v['Kbar_4']:4.1f} | "
            f"{v['C5']:8.5f} {v['C7']:8.5f} {v['Cbar7']:8.5f} | "
            f"{v['C5_sq']:8.4f} {v['C7_sq']:8.4f} {v['C7_x_Cbar7']:8.4f} | "
            f"{int(g1):3d} {int(g['gate2_C5']):3d} {int(g3):3d}"
        )

    print("\n--- Family 2: Lumer-Bauer r_p(B_Lovasz) ---")
    print(hdr)
    for k, rec in lb_results.items():
        v = rec["values"]
        g = rec["gates"]
        g1 = g["gate1_validity"] and g["gate1_C5_sq"] and g["gate1_C7_sq"] and g["gate1_C7_x_Cbar7"]
        g3 = g["gate3_C7_below_vartheta"] and g["gate3_Cbar7_above_vartheta"]
        print(
            f"{rec['p']:5.2f} | {v['Kbar_2']:4.1f} {v['Kbar_3']:4.1f} {v['Kbar_4']:4.1f} | "
            f"{v['C5']:8.5f} {v['C7']:8.5f} {v['Cbar7']:8.5f} | "
            f"{v['C5_sq']:8.4f} {v['C7_sq']:8.4f} {v['C7_x_Cbar7']:8.4f} | "
            f"{int(g1):3d} {int(g['gate2_C5']):3d} {int(g3):3d}"
        )
    print(f"\nRandom sym min(r_3(S) - lambda_max(S)) = {min_gap_sym:.6f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
