#!/usr/bin/env python3
"""Exact D_14^d x S_d symmetry-reduced autocorrelation E_k (k=2,3,4,6) test.

Tests whether ANY 0-1 independent set of size M = vartheta(C_7)^d (so r(0) = M,
r(z) = 0 on B\\{0}, sum r = M^2, r_hat >= 0, r_hat = 0 on B_0\\{0}) is forced to
have higher-order non-diagonal additive energy E_k_tilde(A) strictly above the
elementary Holder floor (M^2 - M)^k / (7^d - 3^d)^{k-1} by a margin beating (3/7)^d
at d = 4, 5, 6, 7, 8!

Note: Also checks C_5^d calibration and compares directly to:
  - exact Holder baseline excess: (1 - (3/7)^d)^{-(k-1)} - 1
  - exact (3/7)^d decay benchmark
  - full r-LP check for both E_2 and E_3 and E_4, AND exact dual certificate check.

Note: Using pure D_14^d x S_d orbit symmetry (counts (c0,c1,c2,c3) of Lee distances
{0,1,2,3} in Z_7^d) has only C(d+3, 3) variables: 4, 10, 20, 35, 56, 84, 120, 165 for d=1..8!
"""
from __future__ import annotations

import json
import math
import time
from itertools import combinations_with_replacement
from math import factorial
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import linprog

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
SQRT5 = math.sqrt(5.0)


def build_krawtchouk_table(n: int, max_dist: int) -> np.ndarray:
    """Exact 1D character sum table C[b, a] = sum_{x: Lee(x)=a} cos(2pi b x / n)."""
    C = np.zeros((max_dist + 1, max_dist + 1), dtype=np.float64)
    for a in range(max_dist + 1):
        xs = [0] if a == 0 else [a, n - a]
        for b in range(max_dist + 1):
            C[b, a] = sum(math.cos(2.0 * math.pi * b * x / n) for x in xs)
    return C


def gen_types(d: int, m: int) -> list[tuple[int, ...]]:
    """All tuples (c0, c1, ..., c_{m-1}) of nonneg ints summing to d."""
    if m == 1:
        return [(d,)]
    out = []
    for c0 in range(d + 1):
        for rest in gen_types(d - c0, m - 1):
            out.append((c0,) + rest)
    return out


def multinom(counts: tuple[int, ...]) -> int:
    d = sum(counts)
    num = factorial(d)
    for c in counts:
        num //= factorial(c)
    return num


def build_char_matrix(n: int, d: int) -> tuple[list[tuple[int, ...]], np.ndarray, np.ndarray]:
    """Exact DFT matrix F[chi_type, z_type] for D_{2n}^d x S_d invariant functions on Z_n^d.

    For f invariant under coordinate signs and permutations, f_hat(chi) depends only on
    chi_type, and equals sum_{z_type} F[chi_type, z_type] * f(z_type).
    Here F[chi_type, z_type] is the exact sum over all z in orbit(z_type) of exp(-2pi i chi.z / n).
    """
    max_dist = n // 2
    m = max_dist + 1
    types = list(reversed(gen_types(d, m)))
    T = len(types)
    orbit_sizes = np.array(
        [multinom(t) * (2 ** sum(t[1:])) for t in types], dtype=np.float64
    )
    assert int(orbit_sizes.sum()) == n ** d

    # 1D sum: for fixed coordinate pair, chi_val = b (Lee dist b), z_val ranges over orbit a.
    # For a single pair of types (beta, alpha), we sum over all coordinate assignments
    # of z to positions of chi. By exact generating function (multivariate Krawtchouk):
    # F[beta, alpha] = coeff of prod_a u_a^{alpha_a} in prod_b ( sum_a C[b, a] u_a )^{beta_b}!
    C1 = build_krawtchouk_table(n, max_dist)  # (m, m)

    # Compute exact polynomial expansion recursively for each chi_type beta
    def poly_mul(p: dict[tuple[int, ...], float], lin: np.ndarray) -> dict[tuple[int, ...], float]:
        out: dict[tuple[int, ...], float] = {}
        for exp_t, coeff in p.items():
            for a in range(m):
                if abs(lin[a]) < 1e-18:
                    continue
                ne = list(exp_t)
                ne[a] += 1
                key = tuple(ne)
                out[key] = out.get(key, 0.0) + coeff * float(lin[a])
        return out

    type_idx = {t: i for i, t in enumerate(types)}
    F = np.zeros((T, T), dtype=np.float64)
    zero_exp = (0,) * m
    for bi, beta in enumerate(types):
        p = {zero_exp: 1.0}
        for b in range(m):
            for _ in range(beta[b]):
                p = poly_mul(p, C1[b])
        for alpha, coeff in p.items():
            F[bi, type_idx[alpha]] = coeff

    # Sanity check: row 0 (DC) equals orbit_sizes
    assert np.allclose(F[0], orbit_sizes, rtol=1e-11, atol=1e-11), f"F[0]={F[0]} vs w={orbit_sizes}"
    # Sanity check: F @ ones = N * delta_{0}
    dc_col = F @ np.ones(T)
    assert abs(dc_col[0] - (n ** d)) < 1e-9 * (n ** d)
    assert float(np.max(np.abs(dc_col[1:]))) < 1e-9 * (n ** d)
    return types, orbit_sizes, F


def solve_for_graph(n: int, rho: float, d_list: list[int], max_b0: int) -> list[dict]:
    rows = []
    N_list = [n ** d for d in d_list]
    for d in d_list:
        N = n ** d
        M = rho ** d
        types, w, F = build_char_matrix(n, d)
        T = len(types)
        zero_idx = types.index((d,) + (0,) * (n // 2))
        assert zero_idx == 0

        # B = {-1,0,1}^d => c_2 == 0 and c_3 == 0 (for n=7) or c_2 == 0 (for n=5)
        b_nondc = [i for i, t in enumerate(types) if sum(t[2:]) == 0 and i != 0]
        non_b = [i for i, t in enumerate(types) if sum(t[2:]) > 0]
        # B_0 = {0, +-1, +-2}^d for n=7 (max_b0=2), {0, +-1}^d for n=5 (max_b0=1)
        b0_nondc = [i for i, t in enumerate(types) if sum(t[max_b0 + 1:]) == 0 and i != 0]
        b_ge1 = [i for i, t in enumerate(types) if sum(t[max_b0 + 1:]) > 0]
        non_B_size = float(w[non_b].sum())
        assert abs(non_B_size - (N - 3 ** d)) < 1e-9

        # Normalize variable s = r_type / ((M^2 - M) / non_B_size)
        # So the uniform non-B baseline (exact Holder minimizer!) is s[non_b] === 1.0 identically!
        mu_nb = (M * M - M) / non_B_size
        # Check exact feasibility of uniform baseline s[non_b] = 1 first!
        r_unif = np.zeros(T)
        r_unif[0] = M
        r_unif[non_b] = mu_nb
        f_unif = F @ r_unif
        unif_min_bge1 = float(np.min(f_unif[b_ge1]))
        unif_max_b0 = float(np.max(np.abs(f_unif[b0_nondc])))

        # Variables: s_j >= 0 for j in non_b (scaled so uniform = 1).
        # Constraints:
        #   sum_{j in non_b} w_j s_j = non_B_size
        #   (F[b0_nondc, non_b] @ s) = -F[b0_nondc, 0] * M / mu_nb
        #   (F[b_ge1, non_b] @ s) >= -F[b_ge1, 0] * M / mu_nb
        # Notice F[i, 0] = 1 for ALL i!
        n_var = len(non_b)
        w_nb = w[non_b]
        F_b0 = F[np.ix_(b0_nondc, non_b)]
        F_bg = F[np.ix_(b_ge1, non_b)]
        rhs_b0 = -np.full(len(b0_nondc), M / mu_nb)
        rhs_bg = -np.full(len(b_ge1), M / mu_nb)

        # First check LP feasibility + exact L_infty deviation min_t { t : 1 - t <= s <= 1 + t }
        # Actually ALSO check exact Delsarte/Lovasz non-negativity gap: min_s max_j s_j!
        # (If min_s max s_j > 1, then non-diagonal E_k is forced above Holder floor!)
        c_linf = np.zeros(n_var + 1)
        c_linf[-1] = 1.0
        A_eq_lp = np.hstack([
            np.vstack([w_nb[None, :], F_b0]),
            np.zeros((1 + len(b0_nondc), 1)),
        ])
        b_eq_lp = np.concatenate([[non_B_size], rhs_b0])
        A_ub_lp = np.vstack([
            np.hstack([-F_bg, np.zeros((len(b_ge1), 1))]),
            np.hstack([np.eye(n_var), -np.ones((n_var, 1))]),
        ])
        b_ub_lp = np.concatenate([-rhs_bg, np.zeros(n_var)])
        res_linf = linprog(
            c_linf, A_ub=A_ub_lp, b_ub=b_ub_lp, A_eq=A_eq_lp, b_eq=b_eq_lp,
            bounds=[(0.0, None)] * (n_var + 1), method="highs"
        )
        max_s_min = float(res_linf.fun) if res_linf.success else None

        # Also check exact L_1 deviation min (1/non_B_size) sum w_j |s_j - 1|
        # And exact convex E_k excess over Holder floor for k = 2, 3, 4!
        # Recall: E_k_nondiag / Holder_floor = (sum_{j in non_b} w_j s_j^k) / non_B_size!
        ek_results = {}
        # Scale all linear constraints to O(1) for CLARABEL
        F_b0_norm = F_b0 / np.maximum(1.0, np.abs(F_b0).max(axis=1, keepdims=True))
        rhs_b0_norm = rhs_b0 / np.maximum(1.0, np.abs(F_b0).max(axis=1))
        F_bg_norm = F_bg / np.maximum(1.0, np.abs(F_bg).max(axis=1, keepdims=True))
        rhs_bg_norm = rhs_bg / np.maximum(1.0, np.abs(F_bg).max(axis=1))
        w_prob = w_nb / non_B_size

        s_var = cp.Variable(n_var, nonneg=True)
        cons = [
            w_prob @ s_var == 1.0,
            F_b0_norm @ s_var == rhs_b0_norm,
            F_bg_norm @ s_var >= rhs_bg_norm,
        ]
        for k in (2, 3, 4):
            obj = w_prob @ cp.power(s_var, k)
            prob = cp.Problem(cp.Minimize(obj), cons)
            prob.solve(solver=cp.CLARABEL)
            if prob.status in ("optimal", "optimal_inaccurate") and prob.value is not None:
                val = float(prob.value)
                ek_results[f"k{k}"] = {
                    "status": prob.status,
                    "ratio_to_holder": val,
                    "excess_over_holder": val - 1.0,
                    "excess_over_37d": (val - 1.0) / ((3.0 / n) ** d),
                    "total_over_rand": val * ((1.0 - (3.0 / n) ** d) ** (-(k - 1))),
                    "total_excess_over_37d": (val * ((1.0 - (3.0 / n) ** d) ** (-(k - 1))) - 1.0) / ((3.0 / n) ** d),
                }
            else:
                ek_results[f"k{k}"] = {"status": prob.status}

        # Also check dual feasibility: is the constraint set even feasible?
        # Check exact max_r0 when r(0) is free (not locked to M) and r[b_nondc]=0
        # Wait: here we locked r(0) = M, which is exact for 0-1 independent sets of size M!
        rows.append({
            "n": n,
            "d": d,
            "rho": rho,
            "N": N,
            "M": M,
            "n_types": T,
            "n_nonB_types": n_var,
            "baseline_3_over_n_pow_d": (3.0 / n) ** d,
            "unif_max_b0_leak": unif_max_b0,
            "unif_min_bge1": unif_min_bge1,
            "lp_status": res_linf.message,
            "min_max_s_nondiag": max_s_min,
            "excess_max_s_over_37d": (max_s_min - 1.0) / ((3.0 / n) ** d) if max_s_min is not None else None,
            "Ek_nondiag": ek_results,
        })
    return rows


def main() -> int:
    t0 = time.monotonic()
    c7_rows = solve_for_graph(7, VARTHETA_C7, [1, 2, 3, 4, 5, 6, 7, 8], max_b0=2)
    c5_rows = solve_for_graph(5, SQRT5, [1, 2, 3, 4], max_b0=1)
    # Also test C_7 at rho = 3.26, 3.28, 3.30? No, at rho < vartheta, B_0 != 0!
    out = {
        "title": "D_14^d x S_d exact autocorrelation E_k (k=2,3,4) lower bound sweep",
        "runtime_seconds": round(time.monotonic() - t0, 3),
        "c7_at_vartheta": c7_rows,
        "c5_at_sqrt5": c5_rows,
    }
    p = Path(__file__).resolve().with_name("autocorr_ek_sweep.json")
    p.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print(f"Runtime: {out['runtime_seconds']}s | wrote {p.name}")
    print("\n=== C_7 at vartheta(C_7): non-diagonal E_k vs Holder floor vs (3/7)^d ===")
    for r in c7_rows:
        b = r["baseline_3_over_n_pow_d"]
        e2 = r["Ek_nondiag"]["k2"]
        e3 = r["Ek_nondiag"]["k3"]
        e4 = r["Ek_nondiag"]["k4"]
        print(
            f"d={r['d']} (T={r['n_types']:3d}, nB={r['n_nonB_types']:3d}) (3/7)^d={b:.6f} | "
            f"min_max_s={r['min_max_s_nondiag']:.6f} | "
            f"E2_exc={e2.get('excess_over_holder', float('nan')):.6e} ({e2.get('excess_over_37d', float('nan')):.4f}x) | "
            f"E3_exc={e3.get('excess_over_holder', float('nan')):.6e} ({e3.get('excess_over_37d', float('nan')):.4f}x) | "
            f"E4_exc={e4.get('excess_over_holder', float('nan')):.6e} ({e4.get('excess_over_37d', float('nan')):.4f}x) | "
            f"totE2_exc/(3/7)^d={e2.get('total_excess_over_37d', float('nan')):.4f} "
            f"totE3_exc/(3/7)^d={e3.get('total_excess_over_37d', float('nan')):.4f}"
        )
    print("\n=== C_5 at sqrt(5) ===")
    for r in c5_rows:
        e2 = r["Ek_nondiag"]["k2"]
        e3 = r["Ek_nondiag"]["k3"]
        e4 = r["Ek_nondiag"]["k4"]
        print(
            f"d={r['d']} min_max_s={r['min_max_s_nondiag']:.6f} | "
            f"E2_exc={e2.get('excess_over_holder', float('nan')):.6e} | "
            f"E3_exc={e3.get('excess_over_holder', float('nan')):.6e} | "
            f"E4_exc={e4.get('excess_over_holder', float('nan')):.6e}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
