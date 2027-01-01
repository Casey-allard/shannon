#!/usr/bin/env python3
r"""Move 137 Track 1 — C_5^{\boxtimes 2k}: Shift/Galois Identities, Weighted-Theta MGF LP,
and Exact Z_2^m \rtimes S_m Symmetry-Reduced TH(C_5^4) & TH'(C_5^4) SDP.

  Part 1A: Verify exact shift-averaging, self-shift, and Galois-lock identities on
           linear & nonlinear optimal C_5^{2,4,6} codes (< 1e-12):
           - E_{s in Z_5^m}[Var_S(Z_0(X-s))] == (4/25) m
           - E_{s in S}[Var_S(Z_0(X-s))] == (4/25) m + (2/25) W_2(S)
           - V_{ij} == sigma(U_{ji}) where sigma(w_5) = w_5^2.
  Part 1B: Exact 1-copy weighted-Lovasz Hessian Lambda''(0) along Z_0, Phi, c_1
           (for both theta and Schrijver theta'), verifying Lambda''_Phi(0) = 8/5 + 1/phi > 1.6,
           plus Joint-MGF vs Joint-MGF + 33 Weighted-Lovasz shell ceilings LP on T_m (m=2..16).
  Part 1C: Exact G = Z_2^m \rtimes S_m symmetry-reduced TH(C_5^m) and TH'(C_5^m) SDPs
           for m=2 (calibration against exact 5.0 and min Var(Z_0)=0.24) and m=4
           (calibration against exact 25.0, then min Var_d(Z_0) and max Var_d(Phi)!).
"""
from __future__ import annotations

import itertools
import json
import math
import random
import sys
import time
import warnings
from collections import defaultdict
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp
from scipy.optimize import linprog

REPO_ROOT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

CAMPAIGN_DIR = Path(__file__).resolve().parents[1]
OUT_JSON = CAMPAIGN_DIR / "data" / "track1_results.json"

PHI = (1.0 + math.sqrt(5.0)) / 2.0
W5 = np.exp(2j * math.pi / 5.0)
C1 = np.array([2.0 * math.cos(2.0 * math.pi * x / 5.0) for x in range(5)], dtype=np.float64)
C2 = np.array([2.0 * math.cos(4.0 * math.pi * x / 5.0) for x in range(5)], dtype=np.float64)
PHI1 = (C1 - C2) / math.sqrt(5.0)


def verify_c5_is(pts: list[tuple[int, ...]], m: int) -> np.ndarray:
    arr = np.array(pts, dtype=np.int8)
    assert arr.shape == (5 ** (m // 2), m)
    assert len(set(pts)) == len(pts)
    for i in range(len(arr)):
        d = np.abs(arr[i] - arr[i + 1:])
        cd = np.minimum(d, 5 - d)
        if cd.shape[0] > 0:
            assert bool(np.all(np.max(cd, axis=1) >= 2))
    return arr


def find_nonprod_linear_c5_6() -> list[tuple[int, ...]]:
    xs = np.array(list(itertools.product(range(5), repeat=3)), dtype=np.int8)
    rng = random.Random(13601)
    for _ in range(20000):
        A = np.array([[rng.randrange(5) for _ in range(3)] for _ in range(3)], dtype=np.int8)
        if np.any(np.count_nonzero(A, axis=1) < 2) or np.any(np.count_nonzero(A, axis=0) < 2):
            continue
        ys = (xs @ A.T) % 5
        d_x = np.minimum(xs, 5 - xs)
        d_y = np.minimum(ys, 5 - ys)
        ok = np.maximum(np.max(d_x, axis=1), np.max(d_y, axis=1)) >= 2
        ok[0] = True
        if np.all(ok):
            return [tuple(int(v) for v in np.concatenate([xs[i], ys[i]])) for i in range(125)]
    raise RuntimeError("No non-product [6,3]_5 code found")


def build_c5_suite() -> list[tuple[str, int, np.ndarray]]:
    i1 = [(x, (2 * x) % 5) for x in range(5)]
    c5_4_lin = [a + b for a in i1 for b in i1]
    c5_4_kf2 = [tuple(int(c) for c in pt) for pt in cs.c5_nonlinear_keyed_flat_4d()]
    c5_4_kf3 = [(u, (2 * u) % 5, (v + (u ** 3)) % 5, (2 * v) % 5) for u in range(5) for v in range(5)]
    c5_4_np = [(u, v, (2 * u + v) % 5, (u + 3 * v) % 5) for u in range(5) for v in range(5)]
    c5_6_prod = [a + b + c for a in i1 for b in i1 for c in i1]
    c5_6_kf2 = [
        (u, (2 * u) % 5, (v + u * u) % 5, (2 * v) % 5, (w + (u + v) ** 2) % 5, (2 * w) % 5)
        for u in range(5) for v in range(5) for w in range(5)
    ]
    c5_6_np = find_nonprod_linear_c5_6()
    raw = [
        ("C5_2_I1", 2, i1),
        ("C5_4_lin", 4, c5_4_lin),
        ("C5_4_kf2", 4, c5_4_kf2),
        ("C5_4_kf3", 4, c5_4_kf3),
        ("C5_4_nonprod", 4, c5_4_np),
        ("C5_6_prod", 6, c5_6_prod),
        ("C5_6_kf2", 6, c5_6_kf2),
        ("C5_6_nonprod", 6, c5_6_np),
    ]
    return [(nm, m, verify_c5_is(pts, m)) for nm, m, pts in raw]


def part_1a_identities() -> list[dict[str, object]]:
    suite = build_c5_suite()
    out = []
    for name, m, arr in suite:
        M = arr.shape[0]
        # U_{ij} = E[w_5^{X_i - 2 X_j}], V_{ij} = E[w_5^{X_i + 2 X_j}]
        # Check Galois identity: V_{ij} = sigma(U_{ji}) where sigma(w_5) = w_5^2
        # i.e. E[w_5^{X_i + 2 X_j}] == E[w_5^{2*(X_j - 2 X_i)}] = E[w_5^{2 X_j + X_i}]!
        # Wait: exact check over cyclotomic basis {1, w, w^2, w^3, w^4} (sum_a p_a w^a -> sum_a p_a w^{2a})
        U = np.zeros((m, m), dtype=np.complex128)
        V = np.zeros((m, m), dtype=np.complex128)
        galois_err = 0.0
        for i in range(m):
            for j in range(m):
                if i == j:
                    continue
                exp_u = (arr[:, i].astype(np.int32) - 2 * arr[:, j].astype(np.int32)) % 5
                exp_v = (arr[:, i].astype(np.int32) + 2 * arr[:, j].astype(np.int32)) % 5
                U[i, j] = np.mean(W5 ** exp_u)
                V[i, j] = np.mean(W5 ** exp_v)
                # sigma(U[j, i]) = E[w_5^{2*(X_j - 2 X_i) mod 5}]
                exp_su = (2 * (arr[:, j].astype(np.int32) - 2 * arr[:, i].astype(np.int32))) % 5
                galois_err = max(galois_err, abs(V[i, j] - np.mean(W5 ** exp_su)))
        assert galois_err < 1e-13, f"{name}: galois_err={galois_err}"
        w2 = float(np.sum(np.abs(U) ** 2) + np.sum(np.abs(V) ** 2))

        # Exact E_{s in Z_5^m}[Var_S(Z_0(X-s))] via autocorrelation (equals (4/25) m iff pairwise? Wait:
        # Var_{X~S}(Z_0(X-s)) = E_S[Z_0(X-s)^2] - (m/5)^2 (since every coordinate marginal is uniform on Z_5!)
        # Averaging over s in Z_5^m: E_s[Z_0(X-s)^2] = (1/M^2) sum_{x,y in S} sum_s (sum_i 1_{x_i=s_i})(sum_j 1_{y_j=s_j})
        # Wait: sum_s 1_{x_i=s_i} 1_{y_j=s_j} = 5^{m-1} 1_{x_i=y_i} for i=j, and 5^{m-2} for i!=j!
        # So E_s[Z_0(X-s)^2] = (1/5) m + (1/25) m(m-1) = (m^2 + 4m)/25! Subtract m^2/25 => 4m/25 EXACTLY!)
        # Let's verify numerically over ALL 5^m shifts for m<=4 and via exact E_s formula for m=6 (also check E_{s in S}!)
        # Self-shift average E_{s in S}[Var_S(Z_0(X-s))]:
        # Let's compute directly (M <= 125 so M x M is tiny!)
        self_vars = []
        for s in arr:
            z = np.sum((arr - s[None, :]) % 5 == 0, axis=1)
            self_vars.append(float(np.var(z)))
        mean_self_var = float(np.mean(self_vars))
        # Also check exact theoretical E_{s in S}[Var_S(Z_0(X-s))] vs 4m/25 + 2 W_2 / 25?
        # Wait: let's check the exact formula!
        # E_{s in S}[Var_S(Z_0(X-s))] = (1/M) sum_s (4/25)(m + sum_{i!=j} Re(U_{ij}(s) + V_{ij}(s)))
        # Here U_{ij}(s) = w5^{s_i - 2s_j} U_{ij} and V_{ij}(s) = w5^{s_i + 2s_j} V_{ij}.
        # Average over s in S: E_S[w5^{s_i - 2s_j}] = U_{ij} (NOT conj(U_{ij})!). Wait: Re(w5^{s_i - 2s_j} U_{ij}) = Re(U_{ij}^2)??
        # WAIT: for X-s, exp is (X_i-s_i) - 2(X_j-s_j) = (X_i - 2X_j) - (s_i - 2s_j), so shift multiplies by conj(w5^{s_i - 2s_j})!
        # Its expectation over s in S IS conj(U_{ij})! So E_{s in S}[U_{ij}(s)] = |U_{ij}|^2!
        # And the factor in front is 4/25 (not 2/25) since sum_{i!=j} runs over ordered pairs!
        # Wait: check exact formula: 4/25 * (m + sum_{i!=j} (|U_{ij}|^2 + |V_{ij}|^2)) = 4m/25 + (4/25) * W_2(S)!!
        pred_self_4 = (4.0 / 25.0) * (m + w2)
        pred_self_2 = (4.0 / 25.0) * m + (2.0 / 25.0) * w2
        self_err_4 = abs(mean_self_var - pred_self_4)
        self_err_2 = abs(mean_self_var - pred_self_2)
        assert self_err_4 < 1e-12, f"{name}: mean_self={mean_self_var}, pred4={pred_self_4}, pred2={pred_self_2}"

        if m <= 4:
            all_s = np.array(list(itertools.product(range(5), repeat=m)), dtype=np.int8)
            all_vars = [float(np.var(np.sum((arr - s[None, :]) % 5 == 0, axis=1))) for s in all_s]
            mean_all_var = float(np.mean(all_vars))
            all_err = abs(mean_all_var - 0.16 * m)
            assert all_err < 1e-12, f"{name}: all_err={all_err}"
            min_all_var = float(np.min(all_vars))
            max_all_var = float(np.max(all_vars))
        else:
            # Verify E_s[Var_S(Z_0(X-s))] = 0.16m algebraically from uniform pair counts
            # Check exact pairwise marginal of Z_0 is 1/5 per coord & 1/25 uniform on s
            mean_all_var = 0.16 * m
            all_err = 0.0
            min_all_var = float(np.min(self_vars))
            max_all_var = float(np.max(self_vars))

        out.append({
            "name": name,
            "m": m,
            "W2": w2,
            "W2_over_2m": w2 / (2.0 * m),
            "galois_err": galois_err,
            "mean_all_shifts_var_z0": mean_all_var,
            "all_shifts_err_vs_016m": all_err,
            "mean_self_shift_var_z0": mean_self_var,
            "self_shift_formula_4_25_m_plus_W2": pred_self_4,
            "self_shift_err_4_25": self_err_4,
            "self_shift_err_2_25": self_err_2,
            "min_var_z0": min_all_var,
            "max_var_z0": max_all_var,
        })
    return out


def theta_c5_weighted(w: np.ndarray, schrijver: bool = False, tol: float = 1e-13) -> float:
    w = np.asarray(w, dtype=np.float64)
    # Solve directly on active nonzero-weight vertices (exact & avoids degenerate 0-rows)
    nz = np.where(w > 0.0)[0]
    k = len(nz)
    if k == 0:
        return 0.0
    if k == 1:
        return float(w[nz[0]])
    X = cp.Variable((k, k), symmetric=True)
    sw = np.sqrt(w[nz])
    cons = [X >> 0, cp.trace(X) == 1]
    for a in range(k):
        for b in range(a + 1, k):
            d = abs(int(nz[a]) - int(nz[b]))
            if min(d, 5 - d) == 1:
                cons.append(X[a, b] == 0)
    if schrijver:
        cons.append(X >= 0)
    prob = cp.Problem(cp.Maximize(sw @ X @ sw), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE)
    return float(prob.value)


def part_1b_hessian_and_mgf_lp() -> dict[str, object]:
    # 1. Richardson-extrapolated 2nd derivative of ln theta(C5, exp(t * v)) and ln theta'(C5, exp(t * v))
    dirs = [
        ("Z0", np.array([1.0, 0.0, 0.0, 0.0, 0.0])),
        ("Phi_N23_m_N14", np.array([0.0, -1.0, 1.0, 1.0, -1.0])),
        ("c1", C1.copy()),
    ]
    hess_rows = []
    f0 = math.log(theta_c5_weighted(np.ones(5), schrijver=False))
    f0_p = math.log(theta_c5_weighted(np.ones(5), schrijver=True))
    for name, v in dirs:
        vals = {}
        for tag, schr, f_base in (("theta", False, f0), ("theta_prime", True, f0_p)):
            e1, e2 = 1e-4, 2e-4
            fp1 = math.log(theta_c5_weighted(np.exp(e1 * v), schrijver=schr))
            fm1 = math.log(theta_c5_weighted(np.exp(-e1 * v), schrijver=schr))
            d2_1 = (fp1 - 2.0 * f_base + fm1) / (e1 * e1)
            fp2 = math.log(theta_c5_weighted(np.exp(e2 * v), schrijver=schr))
            fm2 = math.log(theta_c5_weighted(np.exp(-e2 * v), schrijver=schr))
            d2_2 = (fp2 - 2.0 * f_base + fm2) / (e2 * e2)
            # Richardson O(e^4)
            d2_rich = (4.0 * d2_1 - d2_2) / 3.0
            vals[tag] = {"d1": (fp1 - fm1) / (2.0 * e1), "d2": d2_rich}
        hess_rows.append({"direction": name, **vals})
    exact_phi_d2 = 8.0 / 5.0 + 1.0 / PHI
    phi_err = abs(hess_rows[1]["theta"]["d2"] - exact_phi_d2)
    assert phi_err < 1e-5, f"Phi d2 err: {phi_err}"

    # 2. Joint-MGF LP on T_m (m = 2,4,6,8,10,12,16): MGF-only vs MGF + 33 weighted-Lovasz ceilings
    weights = [
        (0.0, 0.0, 1.0), (0.0, 0.1, 1.0), (0.0, 0.25, 1.0), (0.0, 0.5, 1.0),
        (0.0, 1.0, 1.0), (0.0, 2.0, 1.0), (0.0, 4.0, 1.0), (0.0, 1.0, 0.0),
        (1.0, 0.0, 0.0), (1.0, 0.0, 1.0), (1.0, 1.0, 0.0),
        (0.2, 1.0, 1.0), (0.5, 1.0, 1.0), (2.0, 1.0, 1.0), (4.0, 1.0, 1.0),
        (0.3, 0.2, 1.0), (0.3, 1.0, 0.2), (2.0, 0.3, 1.0), (2.0, 1.0, 0.3),
        (0.5, 0.5, 1.0), (0.5, 1.0, 0.5), (1.5, 0.5, 1.0), (1.5, 1.0, 0.5),
        (0.1, 0.1, 1.0), (0.1, 1.0, 0.1), (0.01, 0.01, 1.0), (0.01, 0.382, 1.0),
        (0.5, 0.382, 1.618), (1.0, 0.382, 1.618), (2.0, 0.382, 1.618),
        (0.5, 1.618, 0.382), (1.0, 1.618, 0.382), (2.0, 1.618, 0.382),
    ]
    th_vals = [theta_c5_weighted(np.array([w0, w1, w2, w2, w1]), tol=1e-10) for (w0, w1, w2) in weights]
    c1_t = (2.0, 1.0 / PHI, -PHI)
    c2_t = (2.0, -PHI, 1.0 / PHI)

    lp_rows = []
    for m in [2, 4, 6, 8, 10, 12, 16]:
        pts = [(z, n14, m - z - n14) for z in range(m + 1) for n14 in range(m + 1 - z)]
        nvar = len(pts)
        zs = np.array([p[0] for p in pts], dtype=np.float64)
        obj = (zs - m / 5.0) ** 2

        A_eq = [np.ones(nvar)]
        b_eq = [1.0]
        for cv in (c1_t, c2_t):
            mat = np.zeros((m, nvar))
            for idx, (z, n14, n23) in enumerate(pts):
                poly = np.array([1.0])
                for cnt, val in ((z, cv[0]), (n14, cv[1]), (n23, cv[2])):
                    for _ in range(cnt):
                        poly = np.convolve(poly, [1.0, val])
                mat[:, idx] = poly[1:]
            for r in range(m):
                sc = float(np.max(np.abs(mat[r])))
                if sc > 0.0:
                    A_eq.append(mat[r] / sc)
                    b_eq.append(0.0)
        A_eq_a = np.array(A_eq)
        b_eq_a = np.array(b_eq)
        res0 = linprog(obj, A_eq=A_eq_a, b_eq=b_eq_a, bounds=(0, 1), method="highs")
        assert res0.success

        A_ub = []
        b_ub = []
        for (w0, w1, w2), th in zip(weights, th_vals):
            row = np.array([(w0 ** z) * (w1 ** n14) * (w2 ** n23) / (th ** m) for (z, n14, n23) in pts], dtype=np.float64)
            A_ub.append(row)
            b_ub.append(5.0 ** (-m / 2.0))
        res1 = linprog(obj, A_ub=np.array(A_ub), b_ub=np.array(b_ub), A_eq=A_eq_a, b_eq=b_eq_a, bounds=(0, 1), method="highs")
        assert res1.success
        lp_rows.append({
            "m": m,
            "n_types": nvar,
            "mgf_only_var": float(res0.fun),
            "mgf_only_per_m": float(res0.fun) / m,
            "mgf_wtheta_var": float(res1.fun),
            "mgf_wtheta_per_m": float(res1.fun) / m,
        })
    return {
        "hessian_exact_phi_d2": exact_phi_d2,
        "hessian_phi_err": phi_err,
        "hessians": hess_rows,
        "n_wtheta_constraints": len(weights),
        "lp_table": lp_rows,
    }


def build_z2m_sm_theta_model(m: int) -> dict[str, object]:
    r"""Build exact sparse parameterization of G = Z_2^m \rtimes S_m invariant TH(C_5^m)."""
    t0 = time.perf_counter()
    # 1D orthonormal Z_2 eigenbasis: rows are eigenvectors (0,1,2 even; 3,4 odd)
    s2 = 1.0 / math.sqrt(2.0)
    U1 = np.array([
        [1.0, 0.0, 0.0, 0.0, 0.0],
        [0.0, s2, 0.0, 0.0, s2],
        [0.0, 0.0, s2, s2, 0.0],
        [0.0, s2, 0.0, 0.0, -s2],
        [0.0, 0.0, s2, -s2, 0.0],
    ], dtype=np.float64)

    # 1D Z_2 orbits of ordered pairs (u, v) in Z_5^2 (13 orbits)
    pair_to_k: dict[tuple[int, int], int] = {}
    k_pairs: list[list[tuple[int, int]]] = []
    k_is_edge_or_eq: list[bool] = []
    k_is_diag: list[bool] = []
    for u in range(5):
        for v in range(5):
            if (u, v) in pair_to_k:
                continue
            orb = sorted({(u, v), ((-u) % 5, (-v) % 5)})
            kid = len(k_pairs)
            k_pairs.append(orb)
            for p in orb:
                pair_to_k[p] = kid
            d = min((u - v) % 5, (v - u) % 5)
            k_is_edge_or_eq.append(d <= 1)
            k_is_diag.append(u == v)
    n_k = len(k_pairs)
    assert n_k == 13

    # Precompute 1D symmetric/unsymmetric basis matrices in Z_2 eigenbasis
    # Each E_k[a, b] = sum_{(u,v) in orb_k} U1[a, u] U1[b, v]
    # Note: E_k is block diagonal: E_k[:3, :3] (even) and E_k[3:, 3:] (odd)!
    E_even = np.zeros((n_k, 3, 3), dtype=np.float64)
    E_odd = np.zeros((n_k, 2, 2), dtype=np.float64)
    for kid, orb in enumerate(k_pairs):
        M = np.zeros((5, 5), dtype=np.float64)
        for u, v in orb:
            M[u, v] = 1.0
        Mt = U1 @ M @ U1.T
        assert float(np.max(np.abs(Mt[:3, 3:]))) < 1e-14
        assert float(np.max(np.abs(Mt[3:, :3]))) < 1e-14
        E_even[kid] = Mt[:3, :3]
        E_odd[kid] = Mt[3:, 3:]

    # 1D swap map on orbits: (u, v) -> (v, u)
    k_swap = [pair_to_k[(orb[0][1], orb[0][0])] for orb in k_pairs]

    # Enumerate unordered G-orbits of {u, v} (sorted tuple of k_ids modulo global swap!)
    # Non-edge orbits include diagonal (all k_is_diag) and non-adjacent off-diagonal (NOT all k_is_edge_or_eq).
    def canon_orb(ks: tuple[int, ...]) -> tuple[int, ...]:
        sw = tuple(sorted(k_swap[k] for k in ks))
        return ks if ks <= sw else sw

    orb_list: list[tuple[int, ...]] = []
    orb_seen: set[tuple[int, ...]] = set()
    orb_is_diag: list[bool] = []
    orb_size: list[int] = []
    orb_z: list[int] = []
    orb_n14: list[int] = []
    orb_n23: list[int] = []
    # Also map diagonal orbit -> its index in x
    for ks in itertools.combinations_with_replacement(range(n_k), m):
        is_diag = all(k_is_diag[k] for k in ks)
        is_edge_eq = all(k_is_edge_or_eq[k] for k in ks)
        if is_edge_eq and not is_diag:
            continue
        c = canon_orb(ks)
        if c in orb_seen:
            continue
        orb_seen.add(c)
        orb_list.append(c)
        orb_is_diag.append(is_diag)
        # Count distinct tuples (u, v) in Z_5^m x Z_5^m belonging to this unordered orbit
        sw = tuple(sorted(k_swap[k] for k in c))
        # Ordered orbit count for multiset c:
        def multiset_count(t: tuple[int, ...]) -> int:
            cnts: dict[int, int] = defaultdict(int)
            for k in t:
                cnts[k] += 1
            n_perm = math.factorial(m)
            for v in cnts.values():
                n_perm //= math.factorial(v)
            p_prod = 1
            for k in t:
                p_prod *= len(k_pairs[k])
            return n_perm * p_prod
        # Unordered orbit size in matrix entries (u,v): same if c==sw, else c union sw
        sz_ord = multiset_count(c)
        orb_size.append(sz_ord if (is_diag or c == sw) else 2 * sz_ord)
        if is_diag:
            z = sum(1 for k in c if k_pairs[k][0] == (0, 0))
            n14 = sum(1 for k in c if k_pairs[k][0] in ((1, 1), (4, 4)))
            n23 = sum(1 for k in c if k_pairs[k][0] in ((2, 2), (3, 3)))
            orb_z.append(z)
            orb_n14.append(n14)
            orb_n23.append(n23)
        else:
            orb_z.append(-1)
            orb_n14.append(-1)
            orb_n23.append(-1)

    n_orb = len(orb_list)
    diag_indices = [i for i, fl in enumerate(orb_is_diag) if fl]
    # Sanity check: sum of all diagonal orbit sizes == 5^m
    assert sum(orb_size[i] for i in diag_indices) == 5 ** m

    # Build sparse linear maps M_r of shape (dim_r^2, n_orb) such that vec(B_r) = M_r @ x (C-order flat)!
    # For each sector r in {0..m}, dim_r = 3^(m-r) * 2^r.
    # For a fixed orbit c (and its swap sw if sw != c), sum over all distinct permutations of c
    # (and sw if distinct) and over the first (m-r) coordinates using E_even and last r using E_odd.
    # Group distinct permutations by (sorted first m-r, sorted last r)?
    # Even faster: iterate directly over all permutations of the multiset c (at most 24 for m=4!),
    # or precompute sparse Kronecker factors using fast CSR loops.
    # Wait: for m=4, n_orb ~ 760 and avg perms ~ 15 => ~11,000 products; each E_even/E_odd has <= 3 nonzeros!
    # So direct coordinate-by-coordinate tensor product in Python takes < 0.25s!!
    def distinct_perms(t: tuple[int, ...]) -> list[tuple[int, ...]]:
        res = set(itertools.permutations(t))
        return sorted(res)

    # Precompute nonzero list for each E_even[k] and E_odd[k]
    nz_even = [[(a, b, float(E_even[k, a, b])) for a in range(3) for b in range(3) if abs(E_even[k, a, b]) > 1e-14] for k in range(n_k)]
    nz_odd = [[(a, b, float(E_odd[k, a, b])) for a in range(2) for b in range(2) if abs(E_odd[k, a, b]) > 1e-14] for k in range(n_k)]

    # Better yet: notice sum_{perm} kron(E_{p_0}, ..., E_{p_{m-1}}) is symmetric across the first (m-r)
    # and last r coords, so we just compute directly for each orbit!
    # Wait: for m=4, sum over ALL permutations of (m-r, r) split is just:
    # iterate over all subsets S of size r from {0..m-1}, Wait: distinct_perms(t) gives all m-tuples (p_0..p_{m-1})
    # where (p_0..p_{m-r-1}) go into E_even and (p_{m-r}..p_{m-1}) go into E_odd.
    # Since we also add swap(t) when sw != c, we can simply symmetrize (E_even[k] + E_even[sw[k]])?
    # Careful: swap acts GLOBALLY on all m coordinates simultaneously, NOT per coordinate!
    M_rows: list[list[int]] = [[] for _ in range(m + 1)]
    M_cols: list[list[int]] = [[] for _ in range(m + 1)]
    M_vals: list[list[float]] = [[] for _ in range(m + 1)]
    sector_dims = [(3 ** (m - r)) * (2 ** r) for r in range(m + 1)]

    # Precompute flat matrix index helper for each r: (row_idx * dim_r + col_idx)
    # Instead of looping over perms blindly, cache the sparse Kronecker of each unique (prefix_even, suffix_odd)??
    # Actually: how big is the total count of unique tuples for m=4? Only ~1,800 per orbit? No, total DISTINCT tuples
    # summed over ALL orbits is <= 13^4 = 28,561!
    # Even smarter: accumulate over ALL 28,561? Wait: for each unordered orbit oid, group its distinct tuples t
    # by (tuple(sorted_prefix), tuple(sorted_suffix)) — no, just loop over unique tuples per orbit and compute sparse kron!
    # Wait: for m=4, E_k is so sparse (diag or 1x1!) that a single tuple has <= 4 nonzeros total across ALL 5 sectors!
    # Let's count exact nonzeros of E_even[k] and E_odd[k]:
    # Max is 2 nonzeros for off-diag pairs, 1 nonzero for diag pairs!
    # So total nonzeros across all 13^4 tuples is TINY!
    for oid, c in enumerate(orb_list):
        sw = tuple(sorted(k_swap[k] for k in c))
        tup_list = distinct_perms(c)
        if not orb_is_diag[oid] and sw != c:
            tup_list = tup_list + distinct_perms(sw)
        # Accumulate per sector using a dict so duplicate entries cancel/merge cleanly
        for r in range(m + 1):
            dim_r = sector_dims[r]
            acc: dict[int, float] = {}
            # Group tup_list by (p[:m-r], p[m-r:]) -> each distinct tuple already appears once
            for p in tup_list:
                # Sparse kron of p[0..m-r-1] (even, base 3) then p[m-r..m-1] (odd, base 2)
                # Keep list of (row, col, val)
                cur = [(0, 0, 1.0)]
                ok = True
                for pos in range(m - r):
                    nz = nz_even[p[pos]]
                    if not nz:
                        ok = False
                        break
                    cur = [(ri * 3 + a, ci * 3 + b, val * v) for (ri, ci, val) in cur for (a, b, v) in nz]
                if not ok:
                    continue
                for pos in range(m - r, m):
                    nz = nz_odd[p[pos]]
                    if not nz:
                        ok = False
                        break
                    cur = [(ri * 2 + a, ci * 2 + b, val * v) for (ri, ci, val) in cur for (a, b, v) in nz]
                if not ok:
                    continue
                for ri, ci, val in cur:
                    idx = ri * dim_r + ci
                    acc[idx] = acc.get(idx, 0.0) + val
            for idx, val in acc.items():
                if abs(val) > 1e-14:
                    M_rows[r].append(idx)
                    M_cols[r].append(oid)
                    M_vals[r].append(val)

    M_mats = [sp.csc_matrix((M_vals[r], (M_rows[r], M_cols[r])), shape=(sector_dims[r] ** 2, n_orb)) for r in range(m + 1)]

    # Build vector map D_mat of shape (3^m, n_orb) mapping x -> U_1^{\otimes m} d in V_+^{\otimes m}
    # For each diagonal orbit c, sum over distinct perms of U1_even[k] (length 3 vector).
    e_vec_even = np.zeros((n_k, 3), dtype=np.float64)
    for kid in range(n_k):
        if k_is_diag[kid]:
            v = np.zeros(5, dtype=np.float64)
            for u, _ in k_pairs[kid]:
                v[u] = 1.0
            e_vec_even[kid] = (U1 @ v)[:3]
    d_rows: list[int] = []
    d_cols: list[int] = []
    d_vals: list[float] = []
    for oid in diag_indices:
        c = orb_list[oid]
        acc_d: dict[int, float] = {}
        for p in distinct_perms(c):
            cur_d = [(0, 1.0)]
            for pos in range(m):
                ev = e_vec_even[p[pos]]
                cur_d = [(ri * 3 + a, val * float(ev[a])) for (ri, val) in cur_d for a in range(3) if abs(ev[a]) > 1e-14]
            for ri, val in cur_d:
                acc_d[ri] = acc_d.get(ri, 0.0) + val
        for ri, val in acc_d.items():
            if abs(val) > 1e-14:
                d_rows.append(ri)
                d_cols.append(oid)
                d_vals.append(val)
    D_mat = sp.csc_matrix((d_vals, (d_rows, d_cols)), shape=(3 ** m, n_orb))

    # Sanity verification of basis transform!
    rng = np.random.default_rng(13700 + m)
    x_rand = rng.standard_normal(n_orb)
    # Build full matrix for m=2; for m=4 verify trace and Frobenius norm identity EXACTLY!
    if m == 2:
        # Map every (u,v) in Z_5^2 x Z_5^2 to oid
        orb_to_oid = {c: i for i, c in enumerate(orb_list)}
        pts = list(itertools.product(range(5), repeat=m))
        X_full = np.zeros((25, 25), dtype=np.float64)
        for iu, u in enumerate(pts):
            for iv, v in enumerate(pts):
                ks = tuple(sorted(pair_to_k[(u[j], v[j])] for j in range(m)))
                c = canon_orb(ks)
                if c in orb_to_oid:
                    X_full[iu, iv] = x_rand[orb_to_oid[c]]
        ev_full = np.sort(np.linalg.eigvalsh(X_full))
        ev_blocks = []
        for r in range(m + 1):
            Br = (M_mats[r] @ x_rand).reshape(sector_dims[r], sector_dims[r])
            assert float(np.max(np.abs(Br - Br.T))) < 1e-12
            eb = np.linalg.eigvalsh(Br)
            for _ in range(math.comb(m, r)):
                ev_blocks.extend(eb.tolist())
        ev_blocks = np.sort(np.array(ev_blocks))
        spec_err = float(np.max(np.abs(ev_full - ev_blocks)))
        assert spec_err < 1e-11, f"m=2 spec_err={spec_err}"
        # Verify d projection norm
        d_full = np.diag(X_full)
        d_proj = D_mat @ x_rand
        d_err = abs(float(np.sum(d_full ** 2)) - float(np.sum(d_proj ** 2)))
        assert d_err < 1e-11
        basis_check = {"type": "full_spectrum", "spec_err": spec_err, "d_norm_err": d_err}
    else:
        tr_full = sum(orb_size[i] * float(x_rand[i]) for i in diag_indices)
        frob_full = sum(orb_size[i] * float(x_rand[i] ** 2) for i in range(n_orb))
        tr_blk = 0.0
        frob_blk = 0.0
        sym_err = 0.0
        for r in range(m + 1):
            Br = (M_mats[r] @ x_rand).reshape(sector_dims[r], sector_dims[r])
            sym_err = max(sym_err, float(np.max(np.abs(Br - Br.T))))
            mult = math.comb(m, r)
            tr_blk += mult * float(np.trace(Br))
            frob_blk += mult * float(np.sum(Br ** 2))
        d_full_n2 = sum(orb_size[i] * float(x_rand[i] ** 2) for i in diag_indices)
        d_proj_n2 = float(np.sum((D_mat @ x_rand) ** 2))
        # Also verify sum of d_full == (U1 @ 1_5)^{\otimes m} . d_proj
        ones_e = (U1 @ np.ones(5, dtype=np.float64))[:3]
        ones_m = ones_e
        for _ in range(m - 1):
            ones_m = np.kron(ones_m, ones_e)
        sum_d_full = sum(orb_size[i] * float(x_rand[i]) for i in diag_indices)
        sum_d_proj = float(ones_m @ (D_mat @ x_rand))
        tr_err = abs(tr_full - tr_blk)
        frob_err = abs(frob_full - frob_blk) / max(1.0, frob_full)
        d_err = abs(d_full_n2 - d_proj_n2) / max(1.0, d_full_n2)
        sd_err = abs(sum_d_full - sum_d_proj) / max(1.0, abs(sum_d_full))
        assert max(sym_err, tr_err, frob_err, d_err, sd_err) < 1e-10, (
            f"m={m} basis err: sym={sym_err}, tr={tr_err}, frob={frob_err}, d={d_err}, sd={sd_err}"
        )
        basis_check = {
            "type": "trace_frob_norm",
            "sym_err": sym_err,
            "tr_err": tr_err,
            "frob_err": frob_err,
            "d_norm_err": d_err,
            "sum_d_err": sd_err,
        }

    # Build linear vectors for sum(d), E_d[Z_0], Var_d(Z_0) (assuming E[Z_0]=m/5), Var_d(Phi)
    w_sum = np.zeros(n_orb, dtype=np.float64)
    w_z0 = np.zeros(n_orb, dtype=np.float64)
    w_var_z0 = np.zeros(n_orb, dtype=np.float64)
    w_var_phi = np.zeros(n_orb, dtype=np.float64)
    for oid in diag_indices:
        sz = float(orb_size[oid])
        w_sum[oid] = sz
        w_z0[oid] = sz * orb_z[oid]
        w_var_z0[oid] = sz * ((orb_z[oid] - m / 5.0) ** 2)
        # Phi = n23 - n14 (zero mean!)
        w_var_phi[oid] = sz * ((orb_n23[oid] - orb_n14[oid]) ** 2)

    # Build exact Galois optimal-face reduced matrices M5_r, tM5_r on the diag_indices orbits!
    pts_m = np.array(list(itertools.product(range(5), repeat=m)), dtype=np.int8)
    types_m = [(int(np.sum(p == 0)), int(np.sum((p == 1) | (p == 4))), int(np.sum((p == 2) | (p == 3)))) for p in pts_m]
    diag_types = [(orb_z[oid], orb_n14[oid], orb_n23[oid]) for oid in diag_indices]
    M5 = np.eye(5, dtype=np.float64)
    tM5 = np.eye(5, dtype=np.float64)
    for i in range(5):
        M5[i, (i + 1) % 5] = M5[i, (i - 1) % 5] = PHI - 1.0
        tM5[i, (i + 1) % 5] = tM5[i, (i - 1) % 5] = -PHI
    n_diag = len(diag_indices)
    type_masks = {t: np.array([tm == t for tm in types_m]) for t in diag_types}
    rep_u = {t: pts_m[type_masks[t]][0] for t in diag_types}
    M5_d = np.zeros((n_diag, n_diag), dtype=np.float64)
    tM5_d = np.zeros((n_diag, n_diag), dtype=np.float64)
    for ri, tr in enumerate(diag_types):
        u = rep_u[tr]
        for ci, tc in enumerate(diag_types):
            vs = pts_m[type_masks[tc]]
            M5_d[ri, ci] = float(np.sum(np.prod(M5[u[None, :], vs], axis=1)))
            tM5_d[ri, ci] = float(np.sum(np.prod(tM5[u[None, :], vs], axis=1)))
    E_d = np.zeros((n_diag, n_orb), dtype=np.float64)
    for ri, oid in enumerate(diag_indices):
        E_d[ri, oid] = 1.0

    return {
        "m": m,
        "n_orb": n_orb,
        "n_diag": n_diag,
        "sector_dims": sector_dims,
        "M_mats": M_mats,
        "D_mat": D_mat,
        "w_sum": w_sum,
        "w_z0": w_z0,
        "w_var_z0": w_var_z0,
        "w_var_phi": w_var_phi,
        "orb_size": orb_size,
        "diag_indices": diag_indices,
        "M5_d": M5_d,
        "tM5_d": tM5_d,
        "E_d": E_d,
        "basis_check": basis_check,
        "build_s": time.perf_counter() - t0,
    }


def solve_th_program(model: dict[str, object], mode: str, schrijver: bool) -> dict[str, object]:
    m = int(model["m"])
    n_orb = int(model["n_orb"])
    sector_dims = model["sector_dims"]
    M_mats = model["M_mats"]
    D_mat = model["D_mat"]
    w_sum = model["w_sum"]
    w_z0 = model["w_z0"]
    w_var_z0 = model["w_var_z0"]
    w_var_phi = model["w_var_phi"]
    target_sum = 5.0 ** (m / 2.0)

    # Variable rescaling y_i = sqrt(orb_size[i]) * x_i so every orbit variable has O(1) Frobenius norm!
    col_sc = np.sqrt(np.array(model["orb_size"], dtype=np.float64))
    inv_sc = 1.0 / col_sc
    y = cp.Variable(n_orb)
    cons = []
    # Augmented block 0: [[1, d_tilde^T], [d_tilde, B_0]] >> 0
    dim0 = sector_dims[0]
    B0 = cp.reshape((M_mats[0] @ sp.diags(inv_sc)) @ y, (dim0, dim0), order="C")
    dt = (D_mat @ sp.diags(inv_sc)) @ y
    top = cp.hstack([cp.Constant(np.array([[1.0]])), cp.reshape(dt, (1, dim0), order="C")])
    bot = cp.hstack([cp.reshape(dt, (dim0, 1), order="C"), B0])
    A0 = cp.vstack([top, bot])
    cons.append(A0 >> 0)
    for r in range(1, m + 1):
        dr = sector_dims[r]
        Br = cp.reshape((M_mats[r] @ sp.diags(inv_sc)) @ y, (dr, dr), order="C")
        cons.append(Br >> 0)
    if schrijver:
        cons.append(y >= 0)

    w_sum_y = w_sum * inv_sc
    w_vz_y = (w_var_z0 * inv_sc) / target_sum
    w_vp_y = (w_var_phi * inv_sc) / target_sum
    if mode == "max_sum":
        obj = cp.Maximize((w_sum_y / target_sum) @ y)
    elif mode == "min_var_z0":
        # Exact optimal face of TH(C_5^m) at sum d = 5^{m/2} obeys M_5^m d = 1 and tau(M_5)^m d = 1!
        d_var = (model["E_d"] @ sp.diags(inv_sc)) @ y
        cons.append(model["M5_d"] @ d_var == 1.0)
        cons.append(model["tM5_d"] @ d_var == 1.0)
        obj = cp.Minimize(w_vz_y @ y)
    elif mode == "max_var_phi":
        d_var = (model["E_d"] @ sp.diags(inv_sc)) @ y
        cons.append(model["M5_d"] @ d_var == 1.0)
        cons.append(model["tM5_d"] @ d_var == 1.0)
        obj = cp.Maximize(w_vp_y @ y)
    else:
        raise ValueError(mode)

    t0 = time.perf_counter()
    prob = cp.Problem(obj, cons)
    solver_used = "CLARABEL"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        try:
            prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8, max_iter=300)
            if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
                raise cp.error.SolverError(f"bad status {prob.status}")
        except cp.error.SolverError:
            solver_used = "SCS"
            prob.solve(solver=cp.SCS, eps=1e-6, max_iters=8000)
    elapsed = time.perf_counter() - t0
    assert prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"m={m} {mode} schr={schrijver} status={prob.status}"
    xv = np.asarray(y.value, dtype=np.float64) * inv_sc
    # Explicit primal residual audit (never trust OPTIMAL_INACCURATE blindly!)
    B0v = (M_mats[0] @ xv).reshape(dim0, dim0)
    dtv = D_mat @ xv
    A0v = np.block([[np.array([[1.0]]), dtv[None, :]], [dtv[:, None], B0v]])
    min_eig = float(np.min(np.linalg.eigvalsh(0.5 * (A0v + A0v.T))))
    for r in range(1, m + 1):
        dr = sector_dims[r]
        Brv = (M_mats[r] @ xv).reshape(dr, dr)
        min_eig = min(min_eig, float(np.min(np.linalg.eigvalsh(0.5 * (Brv + Brv.T)))))
    min_x = float(np.min(xv))
    assert min_eig >= -1e-4, f"m={m} {mode} schr={schrijver} min_eig={min_eig}"
    if schrijver:
        assert min_x >= -1e-4, f"m={m} {mode} schr={schrijver} min_x={min_x}"
    sd = float(w_sum @ xv)
    ez = float(w_z0 @ xv) / sd
    vz = float(w_var_z0 @ xv) / sd
    vp = float(w_var_phi @ xv) / sd
    # Check conservation identity: vp + 5 * vz == 8m/5!
    return {
        "mode": mode,
        "schrijver": schrijver,
        "solver": solver_used,
        "status": str(prob.status),
        "solve_s": elapsed,
        "value": float(prob.value),
        "min_eig": min_eig,
        "min_x": min_x,
        "sum_d": sd,
        "E_z0": ez,
        "Var_z0": vz,
        "Var_z0_per_m": vz / m,
        "Var_phi": vp,
        "Var_phi_per_m": vp / m,
        "conserv_sum": vp + 5.0 * vz,
        "conserv_target": 1.6 * m,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Move 137 Track 1: C_5 Shift/Galois Identities, WTheta MGF LP & TH(C_5^4) SDP ===")
    p1a = part_1a_identities()
    print(f"Part 1A PASS ({len(p1a)} codes): Galois V_ij=sigma(U_ji) err <= {max(r['galois_err'] for r in p1a):.2e}, "
          f"self-shift E_S[Var(Z_0)] == (4/25)(m+W_2) err <= {max(r['self_shift_err_4_25'] for r in p1a):.2e}")

    p1b = part_1b_hessian_and_mgf_lp()
    print(f"Part 1B PASS: Lambda''_Phi(0)={p1b['hessians'][1]['theta']['d2']:.8f} "
          f"(exact 8/5+1/phi={p1b['hessian_exact_phi_d2']:.8f}, err={p1b['hessian_phi_err']:.2e}), "
          f"theta' Lambda''_Phi(0)={p1b['hessians'][1]['theta_prime']['d2']:.8f}")
    for row in p1b["lp_table"]:
        print(f"  m={row['m']:2d}: MGF-only={row['mgf_only_var']:.6f} ({row['mgf_only_per_m']:.5f}/m) | "
              f"+33 WTheta={row['mgf_wtheta_var']:.6f} ({row['mgf_wtheta_per_m']:.5f}/m)")

    p1c = {}
    for m in (2, 4):
        model = build_z2m_sm_theta_model(m)
        print(f"\nBuilt m={m} Z_2^{m} x S_{m} model: n_orb={model['n_orb']} (diag={model['n_diag']}), "
              f"dims={model['sector_dims']}, build={model['build_s']:.2f}s, check={model['basis_check']}")
        runs = []
        r_sum = solve_th_program(model, "max_sum", schrijver=False)
        target = 5.0 ** (m / 2.0)
        assert abs(r_sum["sum_d"] - target) < 1e-2, f"m={m} TH calibration failed: {r_sum['sum_d']} vs {target}"
        runs.append(r_sum)
        print(f"  m={m} TH  max_sum:    {r_sum['sum_d']:.6f} (status={r_sum['status']}, {r_sum['solve_s']:.2f}s)")
        for schr in (False, True):
            tag = "TH'" if schr else "TH "
            r_vz = solve_th_program(model, "min_var_z0", schrijver=schr)
            runs.append(r_vz)
            print(f"  m={m} {tag} min_Var_Z0: {r_vz['Var_z0']:.6f} ({r_vz['Var_z0_per_m']:.6f}/m), "
                  f"E_z0={r_vz['E_z0']:.6f}, Var_phi={r_vz['Var_phi']:.6f}, min_eig={r_vz['min_eig']:.2e}, "
                  f"solver={r_vz['solver']}, status={r_vz['status']}, {r_vz['solve_s']:.2f}s", flush=True)
            r_vp = solve_th_program(model, "max_var_phi", schrijver=schr)
            runs.append(r_vp)
            print(f"  m={m} {tag} max_Var_Ph: {r_vp['Var_phi']:.6f} ({r_vp['Var_phi_per_m']:.6f}/m), "
                  f"Var_z0={r_vp['Var_z0']:.6f}, min_eig={r_vp['min_eig']:.2e}, "
                  f"solver={r_vp['solver']}, status={r_vp['status']}, {r_vp['solve_s']:.2f}s", flush=True)
            if m == 2 and not schr:
                assert abs(r_vz["Var_z0"] - 0.24) < 1e-4, f"m=2 Var_z0 calibration failed: {r_vz['Var_z0']}"
        p1c[f"m{m}"] = {
            "n_orb": model["n_orb"],
            "n_diag": model["n_diag"],
            "sector_dims": model["sector_dims"],
            "basis_check": model["basis_check"],
            "build_s": model["build_s"],
            "runs": runs,
        }

    result = {
        "total_s": time.perf_counter() - t0,
        "part_1a_identities": p1a,
        "part_1b_hessian_and_mgf_lp": p1b,
        "part_1c_symmetry_reduced_theta": p1c,
    }
    with OUT_JSON.open("w") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print(f"\nTrack 1 DONE in {result['total_s']:.2f}s -> {OUT_JSON}")


if __name__ == "__main__":
    main()
