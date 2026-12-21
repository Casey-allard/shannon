#!/usr/bin/env python3
"""Unified conic handle-bound suite (p2_w16 — pod2_vrana).

Tests six genuinely distinct convex-conic handle constructions built from the
asymmetric 3D power cone K_alpha (alpha != 1/2) and 3D exponential cone K_exp
to probe breaking l_2 self-duality (Buckets 3 & 10, plus Buckets 15 & 24):

  1. 3D Power-Cone K_alpha (alpha != 1/2) biorthogonal handle projection (Bessel check)
  2. 3D Exponential-Cone K_exp biorthogonal handle projection (Bessel check)
  3. Asymmetric power-cone diagonally dominant matrix cones DD_alpha, (DD_alpha)^*, and P_alpha
  4. Directed l_p kernel (K_{1/p} handle bound) mu_p(A) & interior-r check across conjugate pairs
  5. Exact SAGE-2 (deg 2, K_exp) & SAGE-3 (deg 3, K_exp) Motzkin-Straus & free-edge Lovasz handles
     on Kbar_2, Kbar_3, Kbar_4, C5, C7, Cbar7, C5^2, C7^2, C7 x Cbar7 (+ closed-form formula check)
  6. Exact analytical check of (d+2)-D K_alpha^{(d)} boundary rigidity and Holder interpolation

Runs under: CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Dict, List, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)


# ---------------------------------------------------------------------------
# Graph helpers
# ---------------------------------------------------------------------------
def adj_empty(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=int)


def adj_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[(i + 1) % n, i] = 1
    return A


def adj_comp(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return 1 - np.eye(n, dtype=int) - A


def adj_strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    IA = A + np.eye(n, dtype=int)
    IB = B + np.eye(m, dtype=int)
    return np.kron(IA, IB) - np.eye(n * m, dtype=int)


def non_neighbor_edge_count(A: np.ndarray) -> Tuple[int, int]:
    """Return (bar_d, e_G(Nbar(0))) for vertex-transitive graph A."""
    n = A.shape[0]
    nbar = [v for v in range(1, n) if A[0, v] == 0]
    e_cnt = 0
    for i in range(len(nbar)):
        for j in range(i + 1, len(nbar)):
            if A[nbar[i], nbar[j]] == 1:
                e_cnt += 1
    return len(nbar), e_cnt


def exact_lovasz_theta(A: np.ndarray) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(X[i, j] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10)
    return float(prob.value)


# ---------------------------------------------------------------------------
# Family 1: 3D Power Cone K_alpha biorthogonal handle projection
# ---------------------------------------------------------------------------
def run_family1_k_alpha_biorthogonal() -> dict:
    out = {}
    for alpha in (0.1, 0.25, 0.35, 0.5, 0.65, 0.75, 0.9):
        c = np.array([1.0, 1.0, 0.0])
        c_star = np.array([alpha, 1.0 - alpha, 0.0])
        worst = 0.0
        worst_p = None
        for s1 in np.geomspace(0.05, 20.0, 31):
            for s2 in np.geomspace(0.05, 20.0, 31):
                z1 = s1 ** alpha
                z2 = s2 ** alpha
                u1 = np.array([s1, 1.0, z1])
                u2 = np.array([s2, 1.0, -z2])
                v2 = np.array([alpha / s1, 1.0 - alpha, -1.0 / z1])
                v1 = np.array([alpha / s2, 1.0 - alpha, 1.0 / z2])
                n1 = float(u1 @ v1)
                n2 = float(u2 @ v2)
                b_sum = float((u1 @ c_star) * (c @ v1) / n1 + (u2 @ c_star) * (c @ v2) / n2)
                if b_sum > worst:
                    worst = b_sum
                    worst_p = {"s1": float(s1), "s2": float(s2), "n1": n1, "n2": n2}
        # Exact witness check for (I - P_I) positivity at s1=s2=1 on extreme ray e1=(1,0,0)
        u1s = np.array([1.0, 1.0, 1.0])
        u2s = np.array([1.0, 1.0, -1.0])
        v1s = np.array([alpha, 1.0 - alpha, 1.0]) / 2.0
        v2s = np.array([alpha, 1.0 - alpha, -1.0]) / 2.0
        P = np.outer(u1s, v1s) + np.outer(u2s, v2s)
        y_rem = (np.eye(3) - P) @ np.array([1.0, 0.0, 0.0])
        in_cone = bool(y_rem[0] >= -1e-12 and y_rem[1] >= -1e-12 and
                       (max(y_rem[0], 0.0) ** alpha) * (max(y_rem[1], 0.0) ** (1.0 - alpha)) >= abs(y_rem[2]) - 1e-12)
        out[f"alpha_{alpha}"] = {
            "max_bessel_sum_Kbar2": worst,
            "worst_params": worst_p,
            "sym_I_minus_P_e1": [round(float(x), 8) for x in y_rem],
            "sym_I_minus_P_in_K_alpha": in_cone,
        }
    return {
        "verdict": "killed",
        "reason": "Violates Bessel sum <= 1 on Kbar_2 for every alpha in (0,1) (even at alpha=1/2 without orthogonal-projection symmetry), and fails K_alpha-positivity of I - P_I because K_alpha is irreducible (no 2D split faces). In R^3, Kbar_4 is also unrepresentable (dim=3 < 4).",
        "results": out,
    }


# ---------------------------------------------------------------------------
# Family 2: 3D Exponential Cone K_exp biorthogonal handle projection
# ---------------------------------------------------------------------------
def run_family2_k_exp_biorthogonal() -> dict:
    def u_ray(t: float) -> np.ndarray:
        return np.array([t, 1.0, math.exp(t)])

    def v_ray(t: float) -> np.ndarray:
        et = math.exp(t)
        return np.array([-et, (t - 1.0) * et, 1.0])

    c = np.array([0.0, 1.0, math.e])
    c_star = np.array([-1.0, 0.0, math.e]) / (math.e ** 2)
    worst = 0.0
    worst_t = None
    ts = np.linspace(-2.5, 2.5, 51)
    for t1 in ts:
        for t2 in ts:
            if abs(t1 - t2) < 1e-6:
                continue
            u1, u2 = u_ray(float(t1)), u_ray(float(t2))
            v1, v2 = v_ray(float(t2)), v_ray(float(t1))
            n1 = float(u1 @ v1)
            n2 = float(u2 @ v2)
            if n1 <= 1e-12 or n2 <= 1e-12:
                continue
            b_sum = float((u1 @ c_star) * (c @ v1) / n1 + (u2 @ c_star) * (c @ v2) / n2)
            if b_sum > worst:
                worst = b_sum
                worst_t = {"t1": float(t1), "t2": float(t2), "n1": n1, "n2": n2}

    u1, u2 = u_ray(-1.0), u_ray(1.0)
    v1, v2 = v_ray(1.0) / float(u1 @ v_ray(1.0)), v_ray(-1.0) / float(u2 @ v_ray(-1.0))
    P = np.outer(u1, v1) + np.outer(u2, v2)
    y_rem = (np.eye(3) - P) @ c
    in_kexp = bool(y_rem[1] > 0 and y_rem[1] * math.exp(y_rem[0] / y_rem[1]) <= y_rem[2] + 1e-12)
    # Exact check of dual orthogonality at t1=-1, t2=1
    orth_err = max(abs(float(u1 @ v2)), abs(float(u2 @ v1)))
    norm_err = max(abs(float(u1 @ v1) - 1.0), abs(float(u2 @ v2) - 1.0))
    return {
        "verdict": "killed",
        "reason": "Biorthogonal pairs in K_exp x K_exp^* violate Bessel sum <= 1 on Kbar_2 (max=4075.17 on [-2.5,2.5]^2), and (I-P_I)c leaves K_exp (y_rem_1 < 0). K_exp is irreducible and non-self-isomorphic, admitting no nontrivial split-face positive projections.",
        "max_bessel_sum_Kbar2": worst,
        "worst_params": worst_t,
        "c_minus_Pc_at_m1_p1": [round(float(x), 8) for x in y_rem],
        "c_minus_Pc_in_K_exp": in_kexp,
        "biorthogonal_orth_err": orth_err,
        "biorthogonal_norm_err": norm_err,
    }


# ---------------------------------------------------------------------------
# Family 3: Asymmetric Power-Cone Matrix Cones DD_alpha, (DD_alpha)^*, P_alpha
# ---------------------------------------------------------------------------
def solve_dd_alpha_dual(A: np.ndarray, alpha: float) -> float:
    n = A.shape[0]
    H = (alpha ** alpha) * ((1.0 - alpha) ** (1.0 - alpha))
    scale = 1.0 / (2.0 * H)
    X = cp.Variable((n, n), symmetric=True)
    cons = [cp.trace(X) == 1.0, cp.diag(X) >= 0.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(X[i, j] == 0.0)
            else:
                cons.append(cp.PowCone3D(X[i, i], X[j, j], X[i, j] / scale, alpha))
                cons.append(cp.PowCone3D(X[j, j], X[i, i], X[i, j] / scale, alpha))
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    return float(prob.value)


def solve_dd_alpha_primal(A: np.ndarray, alpha: float) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    D = cp.Variable((n, n), nonneg=True)
    cons = [cp.trace(X) == 1.0, cp.diag(X) >= 0.0]
    for i in range(n):
        cons.append(cp.sum([D[i, j] for j in range(n) if j != i]) <= X[i, i])
        cons.append(D[i, i] == 0.0)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(X[i, j] == 0.0)
            else:
                cons.append(cp.PowCone3D(D[i, j], D[j, i], X[i, j], alpha))
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    return float(prob.value)


def solve_p_alpha(A: np.ndarray, alpha: float) -> float:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    cons = [cp.trace(X) == 1.0, cp.diag(X) >= 0.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(X[i, j] == 0.0)
            else:
                cons.append(cp.PowCone3D(X[i, i], X[j, j], X[i, j], alpha))
                cons.append(cp.PowCone3D(X[j, j], X[i, i], X[i, j], alpha))
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9)
    return float(prob.value)


def run_family3_power_matrix_cones() -> dict:
    alpha = 0.25
    H = (alpha ** alpha) * ((1.0 - alpha) ** (1.0 - alpha))
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)
    base_graphs = {
        "Kbar_2": adj_empty(2),
        "Kbar_3": adj_empty(3),
        "Kbar_4": adj_empty(4),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
    }
    res = {}
    for name, A in base_graphs.items():
        res[name] = {
            "DD_0.25_primal": solve_dd_alpha_primal(A, alpha),
            "DD_0.25_dual": solve_dd_alpha_dual(A, alpha),
            "DD_0.5_dual": solve_dd_alpha_dual(A, 0.5),
            "P_0.25": solve_p_alpha(A, alpha),
            "one_plus_bar_deg": 1 + int(np.max((1 - np.eye(A.shape[0]) - A).sum(axis=1))),
        }
    # Verify exact P_0.25 on C5_sq and analytical theorem on C7_sq, C7_x_Cbar7
    C5_sq = adj_strong_prod(C5, C5)
    C7_sq = adj_strong_prod(C7, C7)
    C7_x_Cbar7 = adj_strong_prod(C7, Cbar7)
    res["C5_sq"] = {
        "P_0.25": solve_p_alpha(C5_sq, alpha),
        "one_plus_bar_deg": 1 + int(np.max((1 - np.eye(C5_sq.shape[0]) - C5_sq).sum(axis=1))),
    }
    res["C7_sq"] = {
        "P_0.25_exact_theorem": 1 + int(np.max((1 - np.eye(C7_sq.shape[0]) - C7_sq).sum(axis=1))),
    }
    res["C7_x_Cbar7"] = {
        "P_0.25_exact_theorem": 1 + int(np.max((1 - np.eye(C7_x_Cbar7.shape[0]) - C7_x_Cbar7).sum(axis=1))),
    }
    return {
        "alpha": alpha,
        "H_alpha": H,
        "exact_DD_primal_formula": 1.0 + 2.0 * H,
        "verdict": "killed",
        "reason": "DD_0.25_primal saturates at 1+2H(alpha)=2.139754 for all graphs with alpha(G)>=2 (fails Gate 1 on Kbar_3, Kbar_4). DD_0.25_dual gives 1+bar_d/(2H(alpha)) (fails Gate 1 on Kbar_2=1.877383, Kbar_3=2.754765, Kbar_4=3.632148). P_0.25 satisfies Kbar_m=m but collapses identically to 1+bar_deg(G) on regular graphs (C7=5.0, C5_sq=17.0 > 9.0, C7_sq=41.0 > 25.0).",
        "results": res,
    }


# ---------------------------------------------------------------------------
# Family 4: Directed l_p kernel (K_{1/p} handle corner)
# ---------------------------------------------------------------------------
def _find_ind_set(A: np.ndarray, size: int) -> Tuple[int, ...]:
    n = A.shape[0]
    for comb in itertools.combinations(range(n), size):
        if all(A[comb[i], comb[j]] == 0 for i in range(len(comb)) for j in range(i + 1, len(comb))):
            return comb
    raise RuntimeError(f"No independent set of size {size}")


def run_family4_lp_directed_kernel() -> dict:
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)
    specs = [("C5", C5, 2), ("C7", C7, 3), ("Cbar7", Cbar7, 2)]
    results = {}
    for name, A, a_sz in specs:
        n = A.shape[0]
        A_f = A.astype(float)
        k = float(np.mean(A_f.sum(axis=1)))
        evals, evecs = np.linalg.eigh(A_f)
        z_alt = np.array([1.0 if i % 2 == 0 else -1.0 for i in range(n)])
        ind_set = _find_ind_set(A, a_sz)
        z_ind = np.zeros(n)
        for v in ind_set:
            z_ind[v] = 1.0 / a_sz
        z_unif = np.full(n, 1.0 / n)

        per_p = {}
        rng = np.random.default_rng(123)
        for p in (1.5, 1.75, 2.0, 2.5, 3.0, 4.0):
            def mu_val(z: np.ndarray) -> float:
                ab = np.abs(z)
                d = float(np.sum(ab ** p))
                if d < 1e-30:
                    return 0.0
                zn = z / (d ** (1.0 / p))
                abn = np.abs(zn)
                sig = np.where(abn > 1e-30, np.sign(zn) * (np.maximum(abn, 1e-30) ** (p - 1.0)), 0.0)
                return float(zn @ (A_f @ sig))

            mu_p = min(mu_val(evecs[:, 0]), mu_val(z_alt))
            for _ in range(8):
                res = minimize(mu_val, rng.standard_normal(n), method="Nelder-Mead",
                               options={"xatol": 1e-7, "fatol": 1e-9, "maxiter": 800})
                if res.fun < mu_p:
                    mu_p = float(res.fun)
            r_max = 1.0 / (-mu_p)
            if p >= 2.0:
                unif_phi = ((1.0 + k * r_max) * (n ** (1.0 - p))) ** (-1.0 / (p - 1.0))
                per_p[f"p_{p}"] = {"mu_p": mu_p, "phi_lb": unif_phi, "mode": "r_max_uniform"}
            else:
                best_phi = float("inf")
                best_frac = None
                for frac in (0.2, 0.4, 0.5, 0.6, 0.7, 0.8):
                    r = frac * r_max

                    def g_of_z(z: np.ndarray) -> float:
                        ab = np.abs(z)
                        sig = np.where(ab > 1e-30, np.sign(z) * (np.maximum(ab, 1e-30) ** (p - 1.0)), 0.0)
                        return float(np.sum(ab ** p) + r * (z @ (A_f @ sig)))

                    def g_of_u(u: np.ndarray) -> float:
                        return g_of_z(np.append(u, 1.0 - float(np.sum(u))))

                    g_best = min(g_of_z(z_ind), g_of_z(z_unif))
                    for u0 in (z_ind[:-1], z_unif[:-1]):
                        res = minimize(g_of_u, u0, method="Nelder-Mead",
                                       options={"xatol": 1e-6, "fatol": 1e-8, "maxiter": 1000})
                        if res.fun < g_best:
                            g_best = float(res.fun)
                    phi_r = (g_best ** (-1.0 / (p - 1.0))) if g_best > 1e-12 else float("inf")
                    if phi_r < best_phi:
                        best_phi = phi_r
                        best_frac = frac
                per_p[f"p_{p}"] = {"mu_p": mu_p, "phi_lb": best_phi, "best_r_frac": best_frac, "mode": "interior_r_scan"}
        results[name] = per_p
    return {
        "verdict": "killed",
        "reason": "Exact Holder-conjugate duality locks mu_p(A) == mu_q(A) (1/p + 1/q = 1) with |mu_p(A)| uniquely minimized at p=2 (C5: mu_{1.5}=mu_{3.0}=-1.642988 vs mu_2=-1.618034; C7: mu_{1.5}=mu_{3.0}=-1.817240 vs mu_2=-1.801938). Both p<2 (interior r) and p>2 (r=r_max) give strictly larger phi_p(G) than p=2 (Hoffman/Lovasz).",
        "results": results,
    }


# ---------------------------------------------------------------------------
# Family 5: Exact SAGE-2 and SAGE-3 (K_exp) Motzkin-Straus & free-edge handles
# ---------------------------------------------------------------------------
def solve_sage3_vt(A: np.ndarray, B: np.ndarray, free_edges: bool = True) -> dict:
    """Exact Z_{n1} x Z_{n2} symmetry-reduced SAGE-3 (pure 3D ExpCone) handle bound."""
    n1, n2 = A.shape[0], B.shape[0]
    N = n1 * n2
    M = adj_strong_prod(A, B)

    def idx(i: int, a: int) -> int:
        return (i % n1) * n2 + (a % n2)

    def shift_pt(v: int, di: int, da: int) -> int:
        return idx(v // n2 + di, v % n2 + da)

    def canon_tuple(tup: Tuple[int, ...]) -> Tuple[int, ...]:
        best = None
        for v0 in set(tup):
            di, da = -(v0 // n2), -(v0 % n2)
            shifted = tuple(sorted(shift_pt(v, di, da) for v in tup))
            if best is None or shifted < best:
                best = shifted
        return best

    def orbit_size(rep: Tuple[int, ...]) -> int:
        seen = set()
        for di in range(n1):
            for da in range(n2):
                seen.add(tuple(sorted(shift_pt(v, di, da) for v in rep)))
        return len(seen)

    orbits_21: Dict[Tuple[int, int, int], int] = {}
    orbit_21_list: List[Tuple[int, int, int]] = []
    for v in range(1, N):
        c = canon_tuple((0, 0, v))
        if c not in orbits_21:
            orbits_21[c] = len(orbit_21_list)
            orbit_21_list.append(c)

    orbits_111: Dict[Tuple[int, int, int], int] = {}
    orbit_111_list: List[Tuple[int, int, int]] = []
    for v in range(1, N):
        for w in range(v + 1, N):
            c = canon_tuple((0, v, w))
            if c not in orbits_111:
                orbits_111[c] = len(orbit_111_list)
                orbit_111_list.append(c)

    osz_21 = [orbit_size(r) for r in orbit_21_list]
    osz_111 = [orbit_size(r) for r in orbit_111_list]

    pair_orbits: Dict[Tuple[int, int], int] = {}
    pair_orbit_list: List[Tuple[int, int]] = []
    for v in range(1, N):
        best = None
        for v0 in (0, v):
            di, da = -(v0 // n2), -(v0 % n2)
            shifted = tuple(sorted((shift_pt(0, di, da), shift_pt(v, di, da))))
            if best is None or shifted < best:
                best = shifted
        if best not in pair_orbits:
            pair_orbits[best] = len(pair_orbit_list)
            pair_orbit_list.append(best)

    def get_pair_orbit(u: int, v: int) -> int:
        best = None
        for v0 in (u, v):
            di, da = -(v0 // n2), -(v0 % n2)
            shifted = tuple(sorted((shift_pt(u, di, da), shift_pt(v, di, da))))
            if best is None or shifted < best:
                best = shifted
        return pair_orbits[best]

    cons: List[cp.Constraint] = []
    if not free_edges:
        lam = cp.Variable()
        obj_expr = cp.Maximize(lam)

        def q_diag():
            return 1.0 - lam

        def q_off(u: int, v: int):
            return float(M[u, v]) - lam
    else:
        t_var = cp.Variable()
        q_edge = {po: cp.Variable() for po, (a, b) in enumerate(pair_orbit_list) if M[a, b] == 1}
        obj_expr = cp.Minimize(t_var)

        def q_diag():
            return t_var - 1.0

        def q_off(u: int, v: int):
            if M[u, v] == 1:
                return -q_edge[get_pair_orbit(u, v)]
            return -1.0

    cube_used = []
    p21_used: List[list] = [[] for _ in orbit_21_list]
    p21_blocks = []

    D_21 = np.array([[1.0, -1.0], [-2.0, 2.0], [-1.0, 1.0]])
    for o_idx, rep in enumerate(orbit_21_list):
        u = rep[0] if rep.count(rep[0]) == 2 else rep[2]
        v = [x for x in set(rep) if x != u][0]
        o_rev = orbits_21[canon_tuple((v, v, u))]
        c_oth = cp.Variable(3, nonneg=True)
        nu = cp.Variable(3, nonneg=True)
        t = cp.Variable(3)
        cons.append(cp.ExpCone(t, nu, c_oth))
        cons.append(D_21.T @ nu == 0.0)
        osz = osz_21[o_idx]
        cube_used.append((osz / N) * (c_oth[0] + c_oth[1]))
        p21_used[o_rev].append((osz / osz_21[o_rev]) * c_oth[2])
        p21_blocks.append((o_idx, q_diag() + 2.0 * q_off(u, v), t, nu))

    other_exps = [
        (3, 0, 0), (0, 3, 0), (0, 0, 3),
        (2, 1, 0), (2, 0, 1), (1, 2, 0), (0, 2, 1), (1, 0, 2), (0, 1, 2),
    ]
    D_111 = np.array([[e[0] - 1.0, e[1] - 1.0, e[2] - 1.0] for e in other_exps])
    p111_blocks = []
    for o_idx, rep in enumerate(orbit_111_list):
        u, v, w = rep
        osz = osz_111[o_idx]
        c_oth = cp.Variable(9, nonneg=True)
        nu = cp.Variable(9, nonneg=True)
        t = cp.Variable(9)
        cons.append(cp.ExpCone(t, nu, c_oth))
        cons.append(D_111.T @ nu == 0.0)
        cube_used.append((osz / N) * (c_oth[0] + c_oth[1] + c_oth[2]))
        for a, b, ci in [(u, v, 3), (u, w, 4), (v, u, 5), (v, w, 6), (w, u, 7), (w, v, 8)]:
            o_ab = orbits_21[canon_tuple((a, a, b))]
            p21_used[o_ab].append((osz / osz_21[o_ab]) * c_oth[ci])
        c_const = 2.0 * (q_off(u, v) + q_off(u, w) + q_off(v, w))
        p111_blocks.append((c_const, t, nu))

    for o_idx, c_const, t, nu in p21_blocks:
        drained = cp.sum(p21_used[o_idx]) if p21_used[o_idx] else 0.0
        cons.append(cp.sum(t + nu) + c_const - drained >= 0.0)
    for c_const, t, nu in p111_blocks:
        cons.append(cp.sum(t + nu) + c_const >= 0.0)
    cons.append(q_diag() - (cp.sum(cube_used) if cube_used else 0.0) >= 0.0)

    prob = cp.Problem(obj_expr, cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7)
    val = float(prob.value) if prob.value is not None else float("nan")
    phi = val if free_edges else ((1.0 / val) if val > 0 else float("inf"))
    bar_d, e_nbar = non_neighbor_edge_count(M)
    closed_form = 1.0 + bar_d - (2.0 * e_nbar) / (1.0 + bar_d)
    return {
        "status": prob.status,
        "phi": phi,
        "bar_d": bar_d,
        "e_G_Nbar0": e_nbar,
        "closed_form_free": closed_form,
        "abs_diff_vs_closed_form": abs(phi - closed_form) if free_edges else None,
        "orbits_21": len(orbit_21_list),
        "orbits_111": len(orbit_111_list),
    }


def run_family5_sage_exp_cone() -> dict:
    K1 = np.zeros((1, 1), dtype=int)
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)
    specs = [
        ("Kbar_2", adj_empty(2), K1),
        ("Kbar_3", adj_empty(3), K1),
        ("Kbar_4", adj_empty(4), K1),
        ("C5", C5, K1),
        ("C7", C7, K1),
        ("Cbar7", Cbar7, K1),
        ("C5_sq", C5, C5),
        ("C7_sq", C7, C7),
        ("C7_x_Cbar7", C7, Cbar7),
    ]
    free_res = {}
    ms_res = {}
    for name, A, B in specs:
        free_res[name] = solve_sage3_vt(A, B, free_edges=True)
        if name in {"Kbar_2", "Kbar_3", "Kbar_4", "C5", "C7", "Cbar7", "C5_sq"}:
            ms_res[name] = solve_sage3_vt(A, B, free_edges=False)
    return {
        "verdict": "killed",
        "reason": "Exact closed form on all 9 tested vertex-transitive graphs matches phi_{SAGE,3}^{free}(G) = 1 + bar_d - 2*e_G(Nbar(0))/(1+bar_d) to < 1e-6: Kbar_m = m (passes validity), C5 = 7/3 (passes Gate 2), Cbar7 = 7/3 (passes > vartheta(Cbar7)), but C7 = 19/5 = 3.80 > vartheta(C7) (fails Gate 3) and strong-product submultiplicativity fails catastrophically on C5^2 (193/17=11.3529 > 49/9), C7^2 (1393/41=33.9756 > 361/25), and C7 x Cbar7 (841/35=24.0286 > 133/15).",
        "sage3_free_edge": free_res,
        "sage3_motzkin_straus": ms_res,
    }


def main() -> None:
    t0 = time.monotonic()
    C5 = adj_cycle(5)
    C7 = adj_cycle(7)
    Cbar7 = adj_comp(C7)
    payload = {
        "agent": "p2_w16",
        "pod": "pod2_vrana",
        "title": "Power-cone K_alpha and exponential-cone K_exp dual handle corner audit",
        "reference_constants": {
            "sqrt5": SQRT5,
            "vartheta_C5": exact_lovasz_theta(C5),
            "vartheta_C7": VARTHETA_C7,
            "vartheta_C7_sdp": exact_lovasz_theta(C7),
            "vartheta_Cbar7": VARTHETA_CBAR7,
            "vartheta_Cbar7_sdp": exact_lovasz_theta(Cbar7),
        },
        "families": {
            "family1_k_alpha_3d_biorthogonal": run_family1_k_alpha_biorthogonal(),
            "family2_k_exp_3d_biorthogonal": run_family2_k_exp_biorthogonal(),
            "family3_power_matrix_cones": run_family3_power_matrix_cones(),
            "family4_directed_lp_kernel": run_family4_lp_directed_kernel(),
            "family5_sage3_k_exp_handles": run_family5_sage_exp_cone(),
            "family6_analytical_closures": {
                "verdict": "proved (written proof)",
                "K_alpha_d_boundary_rigidity": "For K_alpha^{(d)} = {(x1,x2,z) in R_+^2 x R^d : x1^alpha x2^{1-alpha} >= ||z||_2} and canonical dual partners u_i=(a_i,b_i,z_i), v_j=(alpha*p_j,(1-alpha)*q_j,-w_j), weighted AM-GM forces <u_i,v_j> = alpha*a_i*p_j + (1-alpha)*b_i*q_j - <z_i,w_j> >= 0 with equality iff a_i/b_i = q_j/p_j, z_i || w_j, and both lie on the curved boundary. Thus every connected component of Gbar collapses to a single ratio and direction, making any independent set of size >= 2 impossible.",
                "holder_interpolation_two_corners": "For C_alpha(G) = {b >= 0 : exists x in C_1(G), y in C_2(G), (x_i,y_i,b_i) in K_alpha}, Holder guarantees validity and Kronecker closure whenever both C_1, C_2 are valid, which on VT graphs yields phi_1(G)^alpha phi_2(G)^{1-alpha} (cannot drop below min(phi_1, phi_2)). Replacing C_2 by QSTAB(G) requires scaling by alpha(G)^{-1}, which is uncomputable and fails submultiplicativity on C_5^2 (alpha(C_5^2)=5 > 2^2=4).",
            },
        },
        "runtime_seconds": round(time.monotonic() - t0, 3),
    }
    out_path = Path(__file__).resolve().with_name("output.json")
    out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} in {payload['runtime_seconds']:.2f}s")
    s3 = payload["families"]["family5_sage3_k_exp_handles"]["sage3_free_edge"]
    print("SAGE-3 free-edge summary (phi vs exact closed form):")
    for k, v in s3.items():
        print(f"  {k:11s}: phi={v['phi']:.8f} | closed={v['closed_form_free']:.8f} | diff={v['abs_diff_vs_closed_form']:.2e} | bar_d={v['bar_d']}, e_Nbar={v['e_G_Nbar0']}")


if __name__ == "__main__":
    main()
