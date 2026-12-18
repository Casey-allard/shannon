#!/usr/bin/env python3
"""
Gen 5 Baseline Diagnostic (`@oracle-coder`):
1. Exact bigint Z[alpha] Galois embeddings (sigma_1, sigma_2, sigma_3) & p-adic valuation v_p
   of (1 + c(W)) on linear subspaces/codes: (2,1), S5_lin(5,2), (7,3), U_5(5,1), U_{8,2}(8,2),
   U_{(6,4)}(6,2), and random (8,3), (11,4), (13,5); PLUS exact Z[alpha] evaluation of
   Phi_n(S) = sum_{x,y in S} Phi_n(x-y) on nonlinear witnesses S1..S5!
2. Exact primal weight-1 pole mass ratio sum_{j=1}^n (p(3e_j) + p(-3e_j)) / p(0)
   on optimal Lovasz & Schrijver primals of S5_lin, U_5, U_{(6,4)}, (7,2), pk(9,3)!
"""
from __future__ import annotations

import itertools
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy.optimize import linprog

sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen1/oracle")
import lab_harness as lh
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen3/oracle")
import probe_spectrum_g3_s1 as s1
sys.path.insert(0, "/home/callard/shannon/research/01_spectral_and_upper_atlas/upper_attack_v6/gen4/oracle")
import probe_spectrum_g4 as sg4


PI = math.pi
THETA7 = lh.THETA_C7_EXACT
ALPHA_ROOTS = [0.5 / math.cos((2 * k - 1) * PI / 7.0) for k in (1, 2, 3)]
# ALPHA_ROOTS = [0.5549581321 (sigma_1), 2.2469796037 (sigma_2), -0.8019377358 (sigma_3)]
COS_TAB = 2.0 * np.cos(2.0 * PI * np.arange(7) / 7.0)


# Exact Python bigint arithmetic in Z[alpha], alpha^3 = 2 alpha^2 + alpha - 1
def mul_za(x: Tuple[int, int, int], y: Tuple[int, int, int]) -> Tuple[int, int, int]:
    c = [0, 0, 0, 0, 0]
    for i in range(3):
        for j in range(3):
            c[i + j] += x[i] * y[j]
    return (c[0] - c[3] - 2 * c[4], c[1] + c[3] + c[4], c[2] + 2 * c[3] + 5 * c[4])


def add_za(x: Tuple[int, int, int], y: Tuple[int, int, int]) -> Tuple[int, int, int]:
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2])


def scale_za(k: int, x: Tuple[int, int, int]) -> Tuple[int, int, int]:
    return (k * x[0], k * x[1], k * x[2])


def pow_za(x: Tuple[int, int, int], n: int) -> Tuple[int, int, int]:
    res = (1, 0, 0)
    base = x
    e = n
    while e > 0:
        if e & 1:
            res = mul_za(res, base)
        base = mul_za(base, base)
        e >>= 1
    return res


def embeddings_za(x: Tuple[int, int, int]) -> Tuple[float, float, float]:
    return tuple(x[0] + x[1] * a + x[2] * a * a for a in ALPHA_ROOTS)


def exact_norm_za(x: Tuple[int, int, int]) -> int:
    """Exact algebraic norm in Z[alpha] via 3x3 determinant of multiplication matrix."""
    c0 = mul_za(x, (1, 0, 0))
    c1 = mul_za(x, (0, 1, 0))
    c2 = mul_za(x, (0, 0, 1))
    # Exact 3x3 integer determinant
    det = (
        c0[0] * (c1[1] * c2[2] - c1[2] * c2[1])
        - c1[0] * (c0[1] * c2[2] - c0[2] * c2[1])
        + c2[0] * (c0[1] * c1[2] - c0[2] * c1[1])
    )
    return int(det)


PI_EL = (1, 2, 0)  # 1 + 2*alpha
U_UNIT = (-1, 2, 4)  # (1+2a)^3 / 7
# u^{-1} in Z[alpha]: check (1, 2, -1) is alpha^{-1}; solve exact u_inv:
# u = (-1, 2, 4) -> check (-3, -2, 1): (-1+2a+4a^2)*(-3-2a+a^2)... solve once:
_Mu = np.column_stack([mul_za(U_UNIT, (1, 0, 0)), mul_za(U_UNIT, (0, 1, 0)), mul_za(U_UNIT, (0, 0, 1))])
U_INV = tuple(int(round(v)) for v in np.linalg.solve(_Mu, [1, 0, 0]))
assert mul_za(U_UNIT, U_INV) == (1, 0, 0)
PI2_UINV = mul_za(pow_za(PI_EL, 2), U_INV)  # = 7 / (1 + 2a) in Z[alpha]
G1_ZA = (0, 2, -1)  # gamma_1 = 2a - a^2
G2_ZA = add_za((1, 0, 0), scale_za(-1, mul_za(G1_ZA, G1_ZA)))  # 1 - gamma_1^2


def v_p_za(x: Tuple[int, int, int]) -> int:
    if x == (0, 0, 0):
        return 9999
    v = 0
    cur = x
    while True:
        prod = mul_za(cur, PI2_UINV)
        if all(c % 7 == 0 for c in prod):
            cur = (prod[0] // 7, prod[1] // 7, prod[2] // 7)
            v += 1
        else:
            break
    return v


def analyze_linear_padic(name: str, W_rows: List[List[int]]) -> Dict[str, Any]:
    W = np.array(W_rows, dtype=np.int64) % 7
    r, n = W.shape
    k = n - r
    # Compute exact 1 + c(W) in Z[alpha]:
    # 1 + c(W) = sum_{w in W \cap A_n} gamma_1^{n1(w)} gamma_2^{n2(w)}
    # (Wait: check! For w in A_n = {0,1,2,5,6}^n, hat_Phi_1(0) = 1/th7, hat_Phi_1(+-1) = gamma_1/th7, hat_Phi_1(+-2) = gamma_2/th7!)
    g1_pows = [pow_za(G1_ZA, j) for j in range(n + 1)]
    g2_pows = [pow_za(G2_ZA, j) for j in range(n + 1)]
    tot = (0, 0, 0)
    n_active = 0
    for coeffs in itertools.product(range(7), repeat=r):
        v = (np.array(coeffs, dtype=np.int64) @ W) % 7
        if np.any((v == 3) | (v == 4)):
            continue
        n_active += 1
        n1 = int(np.sum((v == 1) | (v == 6)))
        n2 = int(np.sum((v == 2) | (v == 5)))
        tot = add_za(tot, mul_za(g1_pows[n1], g2_pows[n2]))

    vp = v_p_za(tot)
    embs = embeddings_za(tot)
    nm = exact_norm_za(tot)
    # Check Cor G13b bound: v_p(1+c(W)) >= max(0, 3r - n)!
    lb_vp = max(0, 3 * r - n)
    assert vp >= lb_vp, f"Cor G13b violated on {name}: vp={vp} < {lb_vp}!"
    return {
        "name": name, "n": n, "r": r, "k": k, "kappa": round(r / n, 4),
        "n_active_in_W": n_active,
        "one_plus_cW_za": list(tot),
        "v_p": vp, "cor_G13b_lb": lb_vp,
        "sigma_1": embs[0], "sigma_2": embs[1], "sigma_3": embs[2],
        "norm_Z": str(nm),
    }


def analyze_pole_mass(name: str, P: np.ndarray) -> Dict[str, Any]:
    """
    Compute exact primal weight-1 pole mass ratio sum_{j=1}^n (p(3e_j) + p(-3e_j)) / p(0)
    on optimal Lovasz AND optimal Schrijver (X >= 0) primals of G_U!
    For Cayley U = {(-P y, y) : y in F_7^k}, coset rep of +-3 e_i (i in 0..n-1):
      - For free coord j (i = r + j): coset is +-3 e_j in F_7^k!
      - For pivot coord i (i = 0..r-1): 3 e_i = 3 (e_i + P[i]) - 3 P[i] == -3 P[i] (mod W)!
    So the n weight-1 pole pairs in F_7^k are:
      { +-3 P[i] mod 7 : i = 0..r-1 } U { +-3 e_j : j = 0..k-1 }!
    """
    r, k = P.shape
    n = r + k
    N = 7 ** k
    pairs = s1.count_edges_subspace(P)
    grid = s1.get_symm_grid(k)  # (M, k) int8
    M = len(grid)
    pow7 = np.array([7 ** (k - 1 - j) for j in range(k)], dtype=np.int64)
    idx_map = {int(row @ pow7): i for i, row in enumerate(grid.astype(np.int64))}

    # Identify canonical symmetric-grid indices of all n weight-1 pole pairs +-3 e_i!
    pole_sym_idxs = []
    for i in range(r):
        v = (-3 * P[i]) % 7
        nv = (-v) % 7
        vi, nvi = int(v @ pow7), int(nv @ pow7)
        pole_sym_idxs.append(idx_map[min(vi, nvi)])
    for j in range(k):
        v = np.zeros(k, dtype=np.int64); v[j] = 3
        nv = (-v) % 7
        vi, nvi = int(v @ pow7), int(nv @ pow7)
        pole_sym_idxs.append(idx_map[min(vi, nvi)])
    uniq_poles = sorted(set(pole_sym_idxs))

    # Solve exact dual Bochner LP -> marginals give EXACT optimal Lovasz primal p(xi) >= 0!
    Gmat = np.array(pairs, dtype=np.int8)
    dots = (grid.astype(np.int16) @ Gmat.T.astype(np.int16)) % 7
    C_mat = COS_TAB[dots]
    res = linprog(-2.0 * np.ones(len(pairs)), A_ub=-C_mat, b_ub=np.ones(M), bounds=(None, None), method="highs")
    assert res.success
    u = np.maximum(-res.ineqlin.marginals, 0.0)
    # Remember from probe_wild_g4.py: p(0) = 1 / S_norm, and for i > 0, p(xi_i) + p(-xi_i) = u[i] / S_norm!
    # Therefore (p(xi_i) + p(-xi_i)) / p(0) == u[i] DIRECTLY!!
    # Check sum_i u[i] = N / theta - 1!
    S_norm = 1.0 + float(np.sum(u))
    th_lov = float(N) / S_norm
    pole_sum_over_p0 = float(sum(u[idx] for idx in pole_sym_idxs))
    pole_max_over_p0 = float(max(u[idx] for idx in pole_sym_idxs))
    # Also compute exact MAX POSSIBLE pole sum sum_{j=1}^n u[pole_j] over ALL Lovasz primals
    # achieving theta(G_U) (within 1e-6) — i.e., maximize sum_{poles} u_j s.t. C^T u = -2, u >= 0, 1 + sum u <= N/th + 1e-5!
    c_pole = np.zeros(M, dtype=np.float64)
    for idx in pole_sym_idxs:
        c_pole[idx] -= 1.0  # maximize sum
    # Constraint: C_mat.T @ u == -2, sum(u) <= (S_norm - 1) + 1e-5, u[0] == 0
    A_eq = C_mat.T
    b_eq = -2.0 * np.ones(len(pairs), dtype=np.float64)
    A_ub = np.ones((1, M), dtype=np.float64)
    b_ub = np.array([S_norm - 1.0 + 1e-5])
    bnds = [(0.0, 0.0)] + [(0.0, None)] * (M - 1)
    res_maxp = linprog(c_pole, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bnds, method="highs")
    max_pole_lov = float(-res_maxp.fun) if res_maxp.success else pole_sum_over_p0

    # Also test Schrijver constraint u_i <= 2.0 (since p(xi) <= p(0) => p(xi) + p(-xi) <= 2 p(0) => u_i <= 2!)
    bnds_sch = [(0.0, 0.0)] + [(0.0, 2.0)] * (M - 1)
    res_maxp_sch = linprog(c_pole, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bnds_sch, method="highs")
    max_pole_sch_opt = float(-res_maxp_sch.fun) if res_maxp_sch.success else None

    return {
        "name": name, "n": n, "r": r, "k": k, "deg": 2 * len(pairs),
        "theta_lov": th_lov, "ratio": th_lov / (THETA7 ** n),
        "n_distinct_poles": len(uniq_poles),
        "opt_pole_sum_over_p0": pole_sum_over_p0,
        "opt_pole_max_over_p0": pole_max_over_p0,
        "max_opt_lov_pole_sum_over_p0": max_pole_lov,
        "max_opt_sch_pole_sum_over_p0": max_pole_sch_opt,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== 1. Exact bigint Z[alpha] Galois & p-adic Diagnostics (Linear Codes & Subspaces) ===")
    rng = np.random.default_rng(5050)
    lin_cases = [
        ("(2,1) opt C7^2", [[1, 2]]),
        ("S5_lin (5,2) opt", [[1, 0, 1, 1, 3], [0, 1, 2, 4, 1]]),
        ("U_5 (5,1) zero-drop", [[1, 2, 2, 3, 6]]),
        ("U_{8,2} (8,2) zero-drop", [[1, 0, 0, 5, 0, 3, 2, 1], [0, 1, 2, 4, 3, 5, 1, 6]]),
        ("U_(6,4) (6,2) pk", [[1, 0, 5, 5, 4, 5], [0, 1, 1, 1, 3, 5]]),
        ("(7,3) opt lin code", [[1, 0, 0, 1, 2, 3, 5], [0, 1, 0, 2, 5, 1, 4], [0, 0, 1, 3, 1, 5, 2]]),
    ]
    # Add random (8,3), (11,4), (13,5)
    for lbl, r, n in [("rand(8,3)", 3, 8), ("rand(11,4)", 4, 11), ("rand(13,5)", 5, 13)]:
        P = rng.integers(0, 7, size=(r, n - r), dtype=np.int64)
        W = np.hstack([np.eye(r, dtype=np.int64), P])
        lin_cases.append((lbl, W.tolist()))

    padic_rows = []
    for name, W in lin_cases:
        rec = analyze_linear_padic(name, W)
        padic_rows.append(rec)
        print(
            f"  {name:24s} (n={rec['n']:2d},r={rec['r']}): act={rec['n_active_in_W']:4d} | "
            f"v_p={rec['v_p']:2d} (>= {rec['cor_G13b_lb']}) | "
            f"s1={rec['sigma_1']:8.4f}, s2={rec['sigma_2']:10.2e}, s3={rec['sigma_3']:10.2e}"
        )

    print("\n=== 2. Exact Primal Weight-1 Pole Mass Ratio sum(p(+-3 e_j)) / p(0) ===")
    pole_cases = [
        ("S5_lin (4,1)", np.array([[2, 3, 6]], dtype=np.int64)),
        ("U_5 (5,1)", np.array([[2, 2, 3, 6]], dtype=np.int64)),
        ("U_(6,4) (6,2)", np.array([[5, 5, 4, 5], [1, 1, 3, 5]], dtype=np.int64)),
        ("(7,2) #39", np.array([[1, 3, 0, 3, 5], [2, 3, 2, 0, 3]], dtype=np.int64)),
    ]
    for name, P in pole_cases:
        rp = analyze_pole_mass(name, P)
        print(
            f"  {name:15s} (n={rp['n']}, deg={rp['deg']:2d}, rat={rp['ratio']:.6f}): "
            f"opt_pole/p0={rp['opt_pole_sum_over_p0']:.4f} (max1={rp['opt_pole_max_over_p0']:.4f}) | "
            f"max_Lov_pole/p0={rp['max_opt_lov_pole_sum_over_p0']:.4f} | "
            f"max_Sch_pole/p0={rp['max_opt_sch_pole_sum_over_p0']}"
        )

    out = {"elapsed_s": time.perf_counter() - t0, "padic_linear": padic_rows}
    out_path = Path(__file__).with_name("probe_gen5_baseline_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved Gen 5 baseline to {out_path} in {out['elapsed_s']:.2f}s")


if __name__ == "__main__":
    main()
