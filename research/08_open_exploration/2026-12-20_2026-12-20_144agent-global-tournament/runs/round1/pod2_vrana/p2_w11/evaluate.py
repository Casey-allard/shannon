#!/usr/bin/env python3
"""60-second gate evaluator for p2_w11 candidate: weighted symmetric degree-3
clique tensor T_G(a) at a = 1.75 with simplex-min functional phi_3^{min}(G; T).

WARNING: Passing verify_candidate.py means eligible for adversarial verification,
NOT a proof of general-graph submultiplicativity or Theta(C_7) < vartheta(C_7).
See README.md for the exact finite-d bifurcation table a_crit(d) (d=1..6),
the C_19 uniform-formula breakdown, and the graph-level p_{G x H} kill.
"""
from __future__ import annotations

import json
import math

import numpy as np
from scipy.optimize import minimize

A_WEIGHT = 1.75


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def build_complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_empty(m: int) -> np.ndarray:
    return np.zeros((m, m), dtype=np.int8)


def make_sym_tensor3(A: np.ndarray, a: float = A_WEIGHT) -> np.ndarray:
    """T[i,i,i] = 1; T[i,i,j] = T[i,j,i] = T[j,i,i] = a/3 for {i,j} in E; 0 otherwise."""
    n = A.shape[0]
    T = np.zeros((n, n, n), dtype=np.float64)
    c = a / 3.0
    for i in range(n):
        T[i, i, i] = 1.0
        for j in range(n):
            if A[i, j] == 1:
                T[i, i, j] = c
                T[i, j, i] = c
                T[j, i, i] = c
    return T


def phi3_single(T: np.ndarray, seed: int = 0, n_restarts: int = 16) -> float:
    n = T.shape[0]

    def vg(x: np.ndarray) -> tuple[float, np.ndarray]:
        v1 = np.einsum("ijk,j,k->i", T, x, x, optimize=True)
        return float(np.dot(x, v1)), 3.0 * v1

    rng = np.random.default_rng(seed)
    starts = [np.full(n, 1.0 / n, dtype=np.float64)]
    for sz in (1, 2, 3):
        if sz <= n:
            idx = rng.choice(n, size=sz, replace=False)
            x0 = np.zeros(n, dtype=np.float64)
            x0[idx] = 1.0 / sz
            starts.append(x0)
    for _ in range(n_restarts):
        starts.append(rng.dirichlet(np.full(n, rng.choice([0.25, 0.7, 1.5]))))

    best_v = vg(starts[0])[0]
    bounds = [(0.0, 1.0)] * n
    cons = {"type": "eq", "fun": lambda x: float(np.sum(x) - 1.0), "jac": lambda x: np.ones(n)}
    for x0 in starts:
        res = minimize(
            vg, x0, method="SLSQP", jac=True, bounds=bounds, constraints=cons,
            options={"ftol": 1e-13, "maxiter": 200},
        )
        xc = np.clip(res.x, 0.0, None)
        s = float(np.sum(xc))
        if s > 0.0:
            xc /= s
            vc = vg(xc)[0]
            if vc < best_v:
                best_v = vc
    return float(best_v ** -0.5)


def phi3_tensor_product(T1: np.ndarray, T2: np.ndarray, seed: int = 0, n_restarts: int = 16) -> float:
    """Exact tensor-product evaluation phi_3^{min}(T1 otimes T2) on Delta_{n1 * n2}."""
    n1, n2 = T1.shape[0], T2.shape[0]
    n = n1 * n2

    def vg(z: np.ndarray) -> tuple[float, np.ndarray]:
        Z = z.reshape(n1, n2)
        g = np.zeros((n1, n2), dtype=np.float64)
        for a in range(n2):
            ZM = Z @ T2[a].T
            K = Z @ ZM.T
            g[:, a] = np.einsum("ijk,jk->i", T1, K, optimize=True)
        return float(np.sum(Z * g)), 3.0 * g.ravel()

    rng = np.random.default_rng(seed)
    starts = [np.full(n, 1.0 / n, dtype=np.float64)]
    for sz in (1, 2, 3, 5, 7, 10):
        if sz <= n:
            idx = rng.choice(n, size=sz, replace=False)
            x0 = np.zeros(n, dtype=np.float64)
            x0[idx] = 1.0 / sz
            starts.append(x0)
    # Include worst Fourier perturbation cos(3*theta) x 1
    ang1 = np.arange(n1) * 2.0 * math.pi / n1
    vm = np.cos(3.0 * ang1)
    vm /= np.linalg.norm(vm)
    zp = np.clip(np.outer(1.0 / n1 + 0.12 * vm, np.full(n2, 1.0 / n2)).ravel(), 0.0, None)
    starts.append(zp / zp.sum())
    for _ in range(n_restarts):
        starts.append(rng.dirichlet(np.full(n, rng.choice([0.2, 0.5, 1.2]))))

    best_v = vg(starts[0])[0]
    bounds = [(0.0, 1.0)] * n
    cons = {"type": "eq", "fun": lambda x: float(np.sum(x) - 1.0), "jac": lambda x: np.ones(n)}
    for x0 in starts:
        res = minimize(
            vg, x0, method="SLSQP", jac=True, bounds=bounds, constraints=cons,
            options={"ftol": 1e-13, "maxiter": 200},
        )
        xc = np.clip(res.x, 0.0, None)
        s = float(np.sum(xc))
        if s > 0.0:
            xc /= s
            vc = vg(xc)[0]
            if vc < best_v:
                best_v = vc
    return float(best_v ** -0.5)


def main() -> None:
    T_K2 = make_sym_tensor3(build_empty(2))
    T_K3 = make_sym_tensor3(build_empty(3))
    T_K4 = make_sym_tensor3(build_empty(4))
    T_C5 = make_sym_tensor3(build_cycle(5))
    C7 = build_cycle(7)
    T_C7 = make_sym_tensor3(C7)
    T_Cbar7 = make_sym_tensor3(build_complement(C7))

    out = {
        "species": "species2",
        "candidate_id": "p2_w11_sym_deg3_clique_tensor_a175",
        "parameters": {"degree": 3, "a_edge": A_WEIGHT, "b_triangle": 0.0, "c_nonedge": 0.0},
        "values": {
            "Kbar_2": phi3_single(T_K2, seed=1),
            "Kbar_3": phi3_single(T_K3, seed=2),
            "Kbar_4": phi3_single(T_K4, seed=3),
            "C5": phi3_single(T_C5, seed=4),
            "C7": phi3_single(T_C7, seed=5),
            "Cbar7": phi3_single(T_Cbar7, seed=6),
            "C5_sq": phi3_tensor_product(T_C5, T_C5, seed=7),
            "C7_sq": phi3_tensor_product(T_C7, T_C7, seed=8),
            "C7_x_Cbar7": phi3_tensor_product(T_C7, T_Cbar7, seed=9),
        },
        "notes": (
            "Evaluated using exact tensor-product T_G otimes T_H on product graphs. "
            "Numerical survival at a=1.75 is tested through d=6 (C_7^6, M=1109), NOT proved "
            "for all d or all graphs; see README.md for the shrinking bifurcation curve "
            "a_crit(d): 1.8608 (d=1), 1.8027 (d=2), 1.797 (d=4), 1.782 (d=5)."
        ),
    }
    print(json.dumps(out, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
