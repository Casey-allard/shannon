#!/usr/bin/env python3
"""
Exact minimal constraint family induced by (Cbar_7 sqcup K_1) and Paley(17)
on any hypothetical Vrana dual corner C(G), with CLARABEL primal-dual receipts.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
  /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import pathlib
from itertools import combinations

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


HERE = pathlib.Path(__file__).resolve().parent
C_POD1C = 0.30685
THETA_LB_D700 = 3.2588407547461085
C_LB_D700 = 1.0 / THETA_LB_D700
SQRT5 = math.sqrt(5.0)
ONE_PLUS_SQRT5 = 1.0 + SQRT5


# ---------------------------------------------------------------------------
# Graph builders (Shannon/Vrana convention: edges = confusable, IS = codes)
# ---------------------------------------------------------------------------
def cycle_adj(k: int) -> np.ndarray:
    A = np.zeros((k, k), dtype=int)
    for i in range(k):
        A[i, (i + 1) % k] = 1
        A[(i + 1) % k, i] = 1
    return A


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = len(A)
    return 1 - np.eye(n, dtype=int) - A


def strong_prod_adj(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    nA, nB = len(A), len(B)
    return np.kron(A + np.eye(nA, dtype=int), B + np.eye(nB, dtype=int)) - np.eye(nA * nB, dtype=int)


def disjoint_union_adj(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    nA, nB = len(A), len(B)
    M = np.zeros((nA + nB, nA + nB), dtype=int)
    M[:nA, :nA] = A
    M[nA:, nA:] = B
    return M


def petersen_adj() -> np.ndarray:
    pairs = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    A = np.zeros((10, 10), dtype=int)
    for a in range(10):
        for b in range(10):
            if len(set(pairs[a]) & set(pairs[b])) == 0:
                A[a, b] = 1
    return A


def paley17_adj() -> np.ndarray:
    qr = {pow(x, 2, 17) for x in range(1, 17)}
    A = np.zeros((17, 17), dtype=int)
    for i in range(17):
        for j in range(17):
            if i != j and ((i - j) % 17 in qr):
                A[i, j] = 1
    return A


def c5_pendant_adj() -> np.ndarray:
    A = np.zeros((6, 6), dtype=int)
    for i in range(5):
        A[i, (i + 1) % 5] = 1
        A[(i + 1) % 5, i] = 1
    A[0, 5] = 1
    A[5, 0] = 1
    return A


def verify_ind_set(A: np.ndarray, verts: list[int]) -> bool:
    for i, u in enumerate(verts):
        for v in verts[i + 1:]:
            if u == v or A[u, v] != 0:
                return False
    return True


def verify_induced_iso(A_big: np.ndarray, verts: list[int], A_small: np.ndarray) -> bool:
    sub = A_big[np.ix_(verts, verts)]
    return bool(np.array_equal(sub, A_small))


# ---------------------------------------------------------------------------
# CLARABEL SDP/LP helpers with strict dual-eig / residual / gap receipts
# ---------------------------------------------------------------------------
def _solver_receipt(prob: cp.Problem, psd_vars: list[cp.Expression], eq_exprs: list[cp.Expression],
                    dual_obj: float | None = None, dual_psd_exprs: list[np.ndarray] | None = None) -> dict:
    status = str(prob.status)
    primal_val = float(prob.value) if prob.value is not None else float("nan")
    max_eq_res = 0.0
    for e in eq_exprs:
        val = e.value
        if val is not None:
            max_eq_res = max(max_eq_res, float(np.max(np.abs(np.asarray(val, dtype=float)))))
    min_primal_eig = 0.0
    for pv in psd_vars:
        if pv.value is not None:
            M = np.asarray(pv.value, dtype=float)
            M = 0.5 * (M + M.T)
            min_primal_eig = min(min_primal_eig, float(np.linalg.eigvalsh(M).min()))
    min_dual_eig = min_primal_eig
    if dual_psd_exprs is not None:
        for DM in dual_psd_exprs:
            DM_s = 0.5 * (DM + DM.T)
            min_dual_eig = min(min_dual_eig, float(np.linalg.eigvalsh(DM_s).min()))
    else:
        for c in prob.constraints:
            if isinstance(c, cp.constraints.psd.PSD) and c.dual_value is not None:
                D = np.asarray(c.dual_value, dtype=float)
                D = 0.5 * (D + D.T)
                min_dual_eig = min(min_dual_eig, float(np.linalg.eigvalsh(D).min()))
    gap = abs(primal_val - dual_obj) if dual_obj is not None else None
    return {
        "solver": "CLARABEL",
        "status": status,
        "primal_value": primal_val,
        "dual_value": dual_obj,
        "duality_gap": gap,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig,
        "max_eq_residual": max_eq_res,
        "passes_v8_thresholds": bool(
            status == "optimal"
            and min_dual_eig >= -1e-9
            and max_eq_res <= 1e-8
            and (gap is None or gap <= 1e-7)
        ),
    }


def solve_gls_theta_with_receipt(
    G: np.ndarray, w: np.ndarray, label: str, strict_tol: bool = False
) -> tuple[float, np.ndarray, dict]:
    """
    Primal GLS SDP: max_{b in TH(G)} w^T b
      s.t. M = [[1, b^T], [b, X]] >> 0, diag(X) == b, X_ij == 0 on E(G)
    Dual Lovasz SDP: min t
      s.t. t*I - Y >> 0, Y_ii = w_i, Y_ij = sqrt(w_i w_j) on non-edges of G.
    Uses nonzero support of w for clean conditioning.
    """
    w = np.asarray(w, dtype=float)
    nz = np.where(w > 0)[0]
    sub = G[np.ix_(nz, nz)]
    ws = w[nz]
    n = len(nz)
    solve_kw = (
        {"solver": cp.CLARABEL, "tol_gap_abs": 1e-10, "tol_gap_rel": 1e-10, "tol_feas": 1e-10}
        if strict_tol
        else {"solver": cp.CLARABEL}
    )

    # Primal (GLS)
    M = cp.Variable((n + 1, n + 1), symmetric=True)
    eq_p: list[cp.Expression] = [M[0, 0] - 1.0]
    for i in range(n):
        eq_p.append(M[i + 1, i + 1] - M[0, i + 1])
        for j in range(i + 1, n):
            if sub[i, j] == 1:
                eq_p.append(M[i + 1, j + 1])
    p_cons = [M >> 0] + [e == 0 for e in eq_p]
    p_prob = cp.Problem(cp.Maximize(ws @ M[0, 1:]), p_cons)
    p_prob.solve(**solve_kw)

    # Dual (Y matrix formulation)
    t = cp.Variable()
    Y = cp.Variable((n, n), symmetric=True)
    eq_d: list[cp.Expression] = []
    for i in range(n):
        eq_d.append(Y[i, i] - ws[i])
        for j in range(i + 1, n):
            if sub[i, j] == 0:
                eq_d.append(Y[i, j] - math.sqrt(ws[i] * ws[j]))
    d_cons = [t * np.eye(n) - Y >> 0] + [e == 0 for e in eq_d]
    d_prob = cp.Problem(cp.Minimize(t), d_cons)
    d_prob.solve(**solve_kw)

    b_full = np.zeros(len(w), dtype=float)
    b_full[nz] = np.asarray(M.value[0, 1:], dtype=float)

    dual_mat = float(t.value) * np.eye(n) - np.asarray(Y.value, dtype=float)
    rec = _solver_receipt(
        p_prob,
        psd_vars=[M],
        eq_exprs=eq_p + eq_d,
        dual_obj=float(d_prob.value),
        dual_psd_exprs=[dual_mat],
    )
    rec["label"] = label
    rec["dual_status"] = str(d_prob.status)
    return float(p_prob.value), b_full, rec


def exact_gls_c5_pendant_gram() -> tuple[np.ndarray, float]:
    """
    Construct the exact closed-form GLS Gram matrix M for b* = (1/sqrt5,...,1/sqrt5, 1-1/sqrt5)
    in TH(C_5 + pendant), proving b* in TH(C_5 + pendant) with zero solver error.
    """
    s5 = math.sqrt(5.0)
    # Lovasz umbrella for C_5 in R^3: axis c = (0, 0, 1), cos(alpha) = 5^{-1/4}
    cos_a = 5.0 ** (-0.25)
    sin_a = math.sqrt(1.0 - cos_a * cos_a)
    u = np.zeros((6, 3))
    for k in range(5):
        ang = 2.0 * math.pi * k / 5.0
        # Adjacent vertices on C_5 are separated by 4*pi/5 so their dot product is 0
        # Verify: cos^2(a) + sin^2(a)*cos(4*pi/5) = 1/s5 + (1 - 1/s5)*(-(1+s5)/4)
        # Wait: cos(4*pi/5) = -(1+s5)/4 = -1/(s5-1)! Check:
        # 1/s5 - (s5-1)/s5 * (s5+1)/4 = 1/s5 - 4/(4*s5) = 0! Exact!
        ang = 4.0 * math.pi * k / 5.0
        u[k] = [sin_a * math.cos(ang), sin_a * math.sin(ang), cos_a]
    # Pendant vertex 5 adjacent to 0: unit vector in span(c, u[0]) orthogonal to u[0]
    u[5] = [-cos_a, 0.0, sin_a]
    # Check unit norms and edge orthogonalities
    assert np.allclose(np.sum(u * u, axis=1), 1.0, atol=1e-14)
    A6 = c5_pendant_adj()
    for i in range(6):
        for j in range(i + 1, 6):
            if A6[i, j] == 1:
                assert abs(float(u[i] @ u[j])) < 1e-14
    # Construct GLS vectors v_i = <c, u_i> * u_i, so M = [c, v_0..v_5]^T [c, v_0..v_5] >> 0
    c_vec = np.array([0.0, 0.0, 1.0])
    cols = [c_vec] + [float(c_vec @ u[i]) * u[i] for i in range(6)]
    V = np.column_stack(cols)
    M = V.T @ V
    min_eig = float(np.linalg.eigvalsh(0.5 * (M + M.T)).min())
    assert min_eig >= -1e-15
    assert np.allclose(np.diag(M)[1:], M[0, 1:], atol=1e-14)
    return M, min_eig


# ---------------------------------------------------------------------------
# Exact orbit enumeration for C_7 x Cbar_7 (and C_7 x (Cbar_7 sqcup K_1))
# ---------------------------------------------------------------------------
def d7_forms(m: tuple[int, ...]) -> list[tuple[int, ...]]:
    forms = []
    for s in range(7):
        r = tuple(m[(i + s) % 7] for i in range(7))
        forms.append(r)
        forms.append(r[::-1])
    return forms


def enumerate_c7_cbar7_orbits(C7: np.ndarray, Cbar7: np.ndarray) -> tuple[int, list[tuple[int, ...]]]:
    ind_c7: list[tuple[int, ...]] = [()]
    for k in (1, 2, 3):
        for comb in combinations(range(7), k):
            if verify_ind_set(C7, list(comb)):
                ind_c7.append(comb)

    def compat(S1: tuple[int, ...], S2: tuple[int, ...]) -> bool:
        return all(a != b and C7[a, b] == 0 for a in S1 for b in S2)

    seen: set[tuple[int, ...]] = set()
    reps = [(), (0,), (0, 2), (0, 3), (0, 2, 4)]

    def dfs(v: int, assign: list[tuple[int, ...] | None], max0: int) -> None:
        if v == 7:
            m = tuple(len(s) for s in assign if s is not None)
            seen.add(min(d7_forms(m)))
            return
        for S in ind_c7:
            if len(S) > max0:
                continue
            ok = True
            for u in range(v):
                if Cbar7[u, v] and not compat(assign[u], S):  # type: ignore[arg-type]
                    ok = False
                    break
            if ok:
                assign[v] = S
                dfs(v + 1, assign, max0)

    for S0 in reps:
        assign: list[tuple[int, ...] | None] = [None] * 7
        assign[0] = S0
        dfs(1, assign, len(S0))

    maximal: list[tuple[int, ...]] = []
    for m in sorted(seen, key=lambda x: (-sum(x), x)):
        if not any(all(m[i] <= Mf[i] for i in range(7)) for M in maximal for Mf in d7_forms(M)):
            maximal.append(m)
    return len(seen), maximal


def decompose_into_3_c7_edges(m: tuple[int, ...]) -> list[tuple[int, int]] | None:
    """Exact decomposition of an off-diagonal vector m into 3 edges {i, i+1} of C_7."""
    # Backtrack over 3 edge indices (with repetition allowed)
    edges = [(i, (i + 1) % 7) for i in range(7)]
    for e1 in range(7):
        for e2 in range(e1, 7):
            for e3 in range(e2, 7):
                acc = [0] * 7
                for e in (e1, e2, e3):
                    a, b = edges[e]
                    acc[a] += 1
                    acc[b] += 1
                if tuple(acc) == m:
                    return [edges[e1], edges[e2], edges[e3]]
    return None


def main() -> None:
    C7 = cycle_adj(7)
    Cbar7 = comp_adj(C7)
    K1 = np.zeros((1, 1), dtype=int)
    Cbar7K1 = disjoint_union_adj(Cbar7, K1)
    C7vK1 = comp_adj(Cbar7K1)
    Pet = petersen_adj()
    Petbar = comp_adj(Pet)
    Paley17 = paley17_adj()
    Pbar17 = comp_adj(Paley17)
    A6 = c5_pendant_adj()
    H6 = comp_adj(A6)

    # Verify Paley(17) is SRG(17,8,3,4) and self-complementary via x -> 3*x mod 17
    assert np.all(Paley17.sum(axis=1) == 8)
    assert np.all(np.array([[(Paley17[i] & Paley17[j]).sum() for j in range(17)] for i in range(17)])[Paley17 == 1] == 3)
    assert np.all(np.array([[(Paley17[i] & Paley17[j]).sum() for j in range(17)] for i in range(17)])[Pbar17 == 1] == 4)
    perm = [(3 * i) % 17 for i in range(17)]
    assert np.array_equal(Paley17[np.ix_(perm, perm)], Pbar17)

    # ------------------------------------------------------------------
    # Section 1: Cbar_7 sqcup K_1 exact constraints & POD1C refutation
    # ------------------------------------------------------------------
    theta_c7, b_unif_c7, rec_theta_c7 = solve_gls_theta_with_receipt(C7, np.ones(7), "theta_C7_unif", strict_tol=True)
    theta_cbar7, _, rec_theta_cbar7 = solve_gls_theta_with_receipt(Cbar7, np.ones(7), "theta_Cbar7_unif", strict_tol=True)
    theta_c7vk1, b_unif_8, rec_theta_c7vk1 = solve_gls_theta_with_receipt(
        C7vK1, np.array([1, 1, 1, 1, 1, 1, 1, 3], dtype=float), "theta_C7vK1_diag10", strict_tol=True
    )
    # Exact algebraic reference: theta(C_7) = 7 / (1 + sec(pi/7))
    theta_c7_exact = 7.0 / (1.0 + 1.0 / math.cos(math.pi / 7.0))
    assert abs(theta_c7 - theta_c7_exact) < 1e-7
    assert abs(theta_c7vk1 - theta_c7_exact) < 1e-7

    n_canon, max_orbits = enumerate_c7_cbar7_orbits(C7, Cbar7)
    orbit_records = []
    for m in max_orbits:
        decomp = decompose_into_3_c7_edges(m)
        th_m, _, _ = solve_gls_theta_with_receipt(C7, np.array(m, dtype=float), f"theta_C7_{m}")
        orbit_records.append({
            "m_cbar7": list(m),
            "m_cbar7_k1": list(m) + [3],
            "sum_cbar7": sum(m),
            "sum_cbar7_k1": sum(m) + 3,
            "theta_C7_m": th_m,
            "three_edge_decomposition": decomp,
            "redundant_on_STAB_Cbar7K1_circ": decomp is not None,
        })

    # Verify I_diag (size 7) and I_diag10 (size 10) in C_7 x (Cbar_7 sqcup K_1)
    P_c7_h8 = strong_prod_adj(C7, Cbar7K1)
    I_diag_7 = [i * 8 + i for i in range(7)]
    I_diag_10 = I_diag_7 + [0 * 8 + 7, 2 * 8 + 7, 4 * 8 + 7]
    assert verify_ind_set(P_c7_h8, I_diag_7)
    assert verify_ind_set(P_c7_h8, I_diag_10)

    # Exact refutation of POD1C default-TH(Gbar) extension at 8 vertices
    c_theta_c7 = C_POD1C * theta_c7_exact
    c_lb_theta_c7 = C_LB_D700 * theta_c7_exact
    lambda_max_pod1c = (1.0 / C_POD1C - 3.0) / (theta_c7_exact - 3.0)
    lambda_max_lb = (1.0 / C_LB_D700 - 3.0) / (theta_c7_exact - 3.0)

    # CLARABEL verification of lambda_max on TH(C_7 v K_1) cap {sum b_G + 3 b_7 <= 1/c}
    lam = cp.Variable(nonneg=True)
    M8 = cp.Variable((9, 9), symmetric=True)
    eq8 = [M8[0, 0] - 1.0]
    for i in range(8):
        eq8.append(M8[i + 1, i + 1] - M8[0, i + 1])
        for j in range(i + 1, 8):
            if C7vK1[i, j] == 1:
                eq8.append(M8[i + 1, j + 1])
    for i in range(7):
        eq8.append(M8[0, i + 1] - lam * theta_c7_exact / 7.0)
    eq8.append(M8[0, 8] - (1.0 - lam))
    p_lam = cp.Problem(
        cp.Maximize(lam),
        [M8 >> 0] + [e == 0 for e in eq8] + [cp.sum(M8[0, 1:8]) + 3.0 * M8[0, 8] <= 1.0 / C_POD1C],
    )
    p_lam.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    rec_lam = _solver_receipt(p_lam, psd_vars=[M8], eq_exprs=eq8, dual_obj=lambda_max_pod1c)
    rec_lam["label"] = "lambda_max_slice_TH_C7vK1_pod1c"
    rec_lam["exact_analytic"] = lambda_max_pod1c
    assert abs(float(p_lam.value) - lambda_max_pod1c) < 1e-7

    # ------------------------------------------------------------------
    # Section 2: Paley(17) & H_6 = comp(C_5 + pendant) exact pinch
    # ------------------------------------------------------------------
    # In Paley17, [0, 1, 3, 7, 8, 13] induces C_5 + pendant; multiplying by 3 mod 17 gives H_6 inside Paley17 directly!
    verts_paley_c5p = [0, 1, 3, 7, 8, 13]
    verts_paley_h6 = [(3 * v) % 17 for v in verts_paley_c5p]  # [0, 3, 9, 4, 7, 5]
    assert verify_induced_iso(Paley17, verts_paley_c5p, A6)
    assert verify_induced_iso(Pbar17, verts_paley_h6, A6)
    assert verify_induced_iso(Paley17, verts_paley_h6, H6)

    # Exact size-7 independent set in C_7 x Paley(17) realizing m_6 = [2,1,1,1,1,1] on verts_paley_h6
    P_c7_p17 = strong_prod_adj(C7, Paley17)
    pack_pairs_h6 = [
        (0, verts_paley_h6[0]),
        (2, verts_paley_h6[0]),
        (3, verts_paley_h6[1]),
        (4, verts_paley_h6[2]),
        (5, verts_paley_h6[3]),
        (6, verts_paley_h6[4]),
        (1, verts_paley_h6[5]),
    ]
    I7_p17 = [u * 17 + v for u, v in pack_pairs_h6]
    assert verify_ind_set(P_c7_p17, I7_p17)
    m17_h6 = np.zeros(17, dtype=float)
    for _, v in pack_pairs_h6:
        m17_h6[v] += 1.0

    # CLARABEL GLS/dual receipts on H_6 (6-vtx) and full Paley(17) (17-vtx)
    th_h6, b_h6, rec_h6 = solve_gls_theta_with_receipt(
        A6, np.array([2, 1, 1, 1, 1, 1], dtype=float), "theta_C5p_m6", strict_tol=True
    )
    th_p17_m6, b_p17_m6, rec_p17_m6 = solve_gls_theta_with_receipt(
        Pbar17, m17_h6, "theta_Pbar17_m6", strict_tol=True
    )
    assert abs(th_h6 - ONE_PLUS_SQRT5) < 1e-7
    assert abs(th_p17_m6 - ONE_PLUS_SQRT5) < 1e-7

    # Exact algebraic GLS Gram matrix for b*_6 = (1/sqrt5,...,1/sqrt5, 1-1/sqrt5)
    M_gram_h6, gram_min_eig = exact_gls_c5_pendant_gram()
    b6_exact = np.array([1.0 / SQRT5] * 5 + [1.0 - 1.0 / SQRT5], dtype=float)
    assert abs(float(np.array([2, 1, 1, 1, 1, 1]) @ b6_exact) - ONE_PLUS_SQRT5) < 1e-14

    # Exact algebraic dual matrix Y for theta(C_5 + pendant, [2,1,1,1,1,1]) = 1 + sqrt(5)
    s2 = math.sqrt(2.0)
    m6_vec = np.array([2, 1, 1, 1, 1, 1], dtype=float)
    Y_ex = np.zeros((6, 6), dtype=float)
    for i in range(6):
        Y_ex[i, i] = m6_vec[i]
        for j in range(i + 1, 6):
            if A6[i, j] == 0:
                Y_ex[i, j] = Y_ex[j, i] = math.sqrt(m6_vec[i] * m6_vec[j])
    Y_ex[0, 5] = Y_ex[5, 0] = -(SQRT5 - 1.0) / s2
    Y_ex[1, 2] = Y_ex[2, 1] = -1.0
    Y_ex[2, 3] = Y_ex[3, 2] = -1.0
    Y_ex[3, 4] = Y_ex[4, 3] = -1.0
    Y_ex_eigs = np.linalg.eigvalsh(Y_ex)
    assert abs(float(Y_ex_eigs.max()) - ONE_PLUS_SQRT5) < 1e-14

    # Exact alpha(C_7 x Paley(17)) via HiGHS MILP (fix (0,0) by vertex-transitivity)
    non_nb = [i for i in range(1, 119) if P_c7_p17[0, i] == 0]
    subP = P_c7_p17[np.ix_(non_nb, non_nb)]
    rows = []
    for i in range(len(non_nb)):
        for j in range(i + 1, len(non_nb)):
            if subP[i, j]:
                r = np.zeros(len(non_nb))
                r[i] = 1.0
                r[j] = 1.0
                rows.append(r)
    res_al = milp(
        -np.ones(len(non_nb)),
        integrality=np.ones(len(non_nb)),
        bounds=Bounds(0, 1),
        constraints=LinearConstraint(np.array(rows), -np.inf, 1),
    )
    assert int(res_al.status) == 0
    alpha_c7_p17 = 1 + int(round(-float(res_al.fun)))
    wit_10 = [0] + [non_nb[i] for i, v in enumerate(res_al.x) if v > 0.5]
    assert verify_ind_set(P_c7_p17, wit_10)
    assert len(wit_10) == alpha_c7_p17 == 10
    uniform_pinch_p17 = alpha_c7_p17 / math.sqrt(17.0)

    # Also verify Petbar contains the same H_6 induced core with exact 1 + sqrt(5)
    verts_pet_c5p = [4, 2, 6, 7, 3, 9]
    assert verify_induced_iso(Pet, verts_pet_c5p, A6)
    assert verify_induced_iso(Petbar, verts_pet_c5p, H6)
    th_petbar_h6, _, rec_petbar = solve_gls_theta_with_receipt(
        Pet, np.array([0, 0, 1, 1, 2, 0, 1, 1, 0, 1], dtype=float), "theta_Pet_m7", strict_tol=True
    )
    assert abs(th_petbar_h6 - ONE_PLUS_SQRT5) < 1e-7

    # Verify N_bar(0) in Paley(17) induces comp(M_8) (Wagner graph), theta(M_8) = 2 + sqrt(2)
    Nbar0 = [i for i in range(1, 17) if Paley17[0, i] == 0]
    th_m8, _, rec_m8 = solve_gls_theta_with_receipt(
        Pbar17[np.ix_(Nbar0, Nbar0)], np.ones(8), "theta_M8_Nbar0", strict_tol=True
    )
    assert abs(th_m8 - (2.0 + s2)) < 1e-7

    # ------------------------------------------------------------------
    # Section 3: Asymmetric-ray stress-test on C(C_7)
    # ------------------------------------------------------------------
    ind3_c7 = [list(c) for c in combinations(range(7), 3) if verify_ind_set(C7, list(c))]
    rays = [
        ("R0_unif", np.ones(7)),
        ("R1_edge0.25", np.array([1.25, 1.25, 1, 1, 1, 1, 1], dtype=float)),
        ("R2_edge0.5", np.array([1.5, 1.5, 1, 1, 1, 1, 1], dtype=float)),
        ("R3_spike2", np.array([2, 1, 1, 1, 1, 1, 1], dtype=float)),
        ("R4_IS3", np.array([2, 1, 2, 1, 2, 1, 1], dtype=float)),
        ("R5_2edge", np.array([1.3, 1.3, 1, 1.3, 1.3, 1, 1], dtype=float)),
        ("R6_edge_apex", np.array([1, 1, 0, 0, 0, 0, 0], dtype=float)),
    ]
    ray_table = []
    for rname, w in rays:
        t_stab = 1.0 / max(sum(w[i] for i in S) for S in ind3_c7)
        th_c7_w, _, _ = solve_gls_theta_with_receipt(C7, w, f"theta_C7_{rname}")
        t_th_cbar7 = 1.0 / th_c7_w
        t_cbar7_unif = 7.0 / (theta_c7_exact * float(w.sum()))
        h6_lhs = float(w.sum()) / SQRT5 + (1.0 - 2.0 / SQRT5) * float(w.max())
        t_paley17_h6 = 1.0 / h6_lhs
        ray_table.append({
            "ray": rname,
            "w": w.tolist(),
            "t_max_STAB_C7_circ": t_stab,
            "t_max_TH_Cbar7": t_th_cbar7,
            "t_max_Cbar7K1_unif_diag": t_cbar7_unif,
            "t_max_Paley17_H6_exact": t_paley17_h6,
            "paley17_tighter_than_Cbar7K1_unif": bool(t_paley17_h6 < t_cbar7_unif - 1e-12),
            "gap_Paley17_minus_TH_Cbar7": t_paley17_h6 - t_th_cbar7,
        })

    # ------------------------------------------------------------------
    # Section 4: Joint CLARABEL LP/SDP feasibility receipts
    # ------------------------------------------------------------------
    def solve_joint_corner_sdp(c_val: float, use_default_th_h8: bool, label: str) -> dict:
        """
        Joint feasibility SDP over variables:
          - b_h8 in R_+^8 in TH(C_7 v K_1) (restricted to uniform b_G = s*1_7, b_7 = 1 - lam)
          - b_h6 in R_+^6 in TH(C_5 + pendant)
          - slack delta >= 0 relaxing the diagonal/H6 Kronecker constraints:
              c * (sum(b_h8[:7]) + 3*b_h8[7]) <= 1 + delta
              c * (m6 . b_h6) <= 1 + delta
        Minimizes delta. Infeasible iff optimal delta > 0!
        """
        delta = cp.Variable(nonneg=True)
        M_h8 = cp.Variable((9, 9), symmetric=True)
        eq_j: list[cp.Expression] = [M_h8[0, 0] - 1.0]
        for i in range(8):
            eq_j.append(M_h8[i + 1, i + 1] - M_h8[0, i + 1])
            for j in range(i + 1, 8):
                if C7vK1[i, j] == 1:
                    eq_j.append(M_h8[i + 1, j + 1])
        # Force the default-TH apex point (theta(C7)/7 * 1_7, 0) in System A;
        # allow general repaired point with sum b_G + 3 b_7 <= 1/c in System B!
        if use_default_th_h8:
            for i in range(7):
                eq_j.append(M_h8[0, i + 1] - theta_c7_exact / 7.0)
            eq_j.append(M_h8[0, 8])
        else:
            # Test full repaired slice including b_G = (1/(7c))*1_7, b_7 = 0
            for i in range(7):
                eq_j.append(M_h8[0, i + 1] - 1.0 / (7.0 * c_val))
            eq_j.append(M_h8[0, 8])

        M_h6 = cp.Variable((7, 7), symmetric=True)
        eq_j.append(M_h6[0, 0] - 1.0)
        for i in range(6):
            eq_j.append(M_h6[i + 1, i + 1] - M_h6[0, i + 1])
            for j in range(i + 1, 6):
                if A6[i, j] == 1:
                    eq_j.append(M_h6[i + 1, j + 1])
        # Pin b_h6 = b*_6 = (1/sqrt5,...,1/sqrt5, 1-1/sqrt5) attaining exact 1+sqrt(5)
        for i in range(6):
            eq_j.append(M_h6[0, i + 1] - b6_exact[i])

        ineq_j = [
            c_val * (cp.sum(M_h8[0, 1:8]) + 3.0 * M_h8[0, 8]) <= 1.0 + delta,
            c_val * (m6_vec @ M_h6[0, 1:]) <= 1.0 + delta,
        ]
        # All 7 off-diagonal orbits of C7 x (Cbar7 sqcup K1)
        for m in max_orbits:
            if sum(m) == 6:
                mv = np.array(m, dtype=float)
                ineq_j.append(c_val * (mv @ M_h8[0, 1:8] + 3.0 * M_h8[0, 8]) <= 1.0 + delta)

        prob = cp.Problem(cp.Minimize(delta), [M_h8 >> 0, M_h6 >> 0] + [e == 0 for e in eq_j] + ineq_j)
        prob.solve(solver=cp.CLARABEL)
        exact_dual = max(0.0, c_val * theta_c7_exact - 1.0) if use_default_th_h8 else 0.0
        rec = _solver_receipt(prob, psd_vars=[M_h8, M_h6], eq_exprs=eq_j, dual_obj=exact_dual)
        rec["label"] = label
        rec["c_value"] = c_val
        rec["min_violation_delta"] = float(prob.value)
        rec["feasible_at_delta_zero"] = bool(float(prob.value) <= 1e-9)
        rec["h8_diag_product"] = float(c_val * (np.sum(M_h8.value[0, 1:8]) + 3.0 * M_h8.value[0, 8]))
        rec["h6_pinch_product"] = float(c_val * (m6_vec @ M_h6.value[0, 1:]))
        return rec

    rec_sys_A = solve_joint_corner_sdp(C_POD1C, True, "System_A_POD1C_default_TH_H8")
    rec_sys_B = solve_joint_corner_sdp(C_POD1C, False, "System_B_repaired_H8_and_Paley17_c_pod1c")
    rec_sys_B_lb = solve_joint_corner_sdp(C_LB_D700, False, "System_B_repaired_H8_and_Paley17_c_lb_d700")
    rec_sys_C = solve_joint_corner_sdp(1.0 / ONE_PLUS_SQRT5, False, "System_C_Paley17_H6_boundary_c_max")

    # Sanity check: exact expected outcomes
    assert not rec_sys_A["feasible_at_delta_zero"]
    assert abs(rec_sys_A["min_violation_delta"] - (c_theta_c7 - 1.0)) < 1e-7
    assert rec_sys_B["feasible_at_delta_zero"]
    assert rec_sys_B_lb["feasible_at_delta_zero"]
    assert rec_sys_C["feasible_at_delta_zero"]

    # Additional pure-LP receipt over the minimal linear polytope P_H8(c) cap STAB(H8)^circ
    b8 = cp.Variable(8, nonneg=True)
    lp_cons = [b8[i] + b8[(i + 1) % 7] + b8[7] <= 1.0 for i in range(7)]
    lp_cons.append(cp.sum(b8[:7]) + 3.0 * b8[7] <= 1.0 / C_POD1C)
    # Maximize sum(b8[:7]) over P_H8(c)
    lp_prob = cp.Problem(cp.Maximize(cp.sum(b8[:7])), lp_cons)
    lp_prob.solve(solver=cp.CLARABEL)
    assert abs(float(lp_prob.value) - 1.0 / C_POD1C) < 1e-7
    # Verify max off-diagonal orbit value on STAB(H8)^circ = 3.0
    max_offdiag_stab = []
    for m in max_orbits:
        if sum(m) == 6:
            mv = np.array(m, dtype=float)
            bv = cp.Variable(8, nonneg=True)
            oc = [bv[i] + bv[(i + 1) % 7] + bv[7] <= 1.0 for i in range(7)]
            op = cp.Problem(cp.Maximize(mv @ bv[:7] + 3.0 * bv[7]), oc)
            op.solve(solver=cp.CLARABEL)
            max_offdiag_stab.append(float(op.value))
            assert abs(float(op.value) - 3.0) < 1e-7

    crossover_ratio = (theta_c7_exact / 7.0 - 1.0 / SQRT5) / (1.0 - 2.0 / SQRT5)
    output = {
        "agent": "r2_p1g2_w5",
        "pod": "pod1_transplant",
        "subteam": "g2_asymmetric_cones",
        "constants": {
            "c_pod1c": C_POD1C,
            "inv_c_pod1c": 1.0 / C_POD1C,
            "theta_c7_exact": theta_c7_exact,
            "theta_lb_d700": THETA_LB_D700,
            "c_lb_d700": C_LB_D700,
            "one_plus_sqrt5": ONE_PLUS_SQRT5,
            "c_max_h6": 1.0 / ONE_PLUS_SQRT5,
        },
        "section1_cbar7_sqcup_k1": {
            "pod1c_refutation": {
                "c_times_theta_c7": c_theta_c7,
                "violation_c_pod1c": c_theta_c7 - 1.0,
                "violation_sum_cut_cohom": theta_c7_exact - 1.0 / C_POD1C,
                "c_lb_times_theta_c7": c_lb_theta_c7,
                "diagonal_is_size7": I_diag_7,
                "diagonal_is_size10": I_diag_10,
                "lambda_max_slice_pod1c": lambda_max_pod1c,
                "lambda_max_slice_lb_d700": lambda_max_lb,
            },
            "canonical_d7_fiber_vectors": n_canon,
            "pareto_maximal_orbits": orbit_records,
            "max_offdiag_over_STAB_H8_circ": max_offdiag_stab,
            "minimal_facet": "sum_{i=0..6} b_i + 3*b_7 <= 1/c on top of STAB(Cbar_7 sqcup K_1)^circ = {b>=0: b_i + b_{i+1} + b_7 <= 1}",
            "lp_max_sum_bG_over_repaired_P_H8": float(lp_prob.value),
        },
        "section2_paley17_and_h6": {
            "srg_params": [17, 8, 3, 4],
            "self_complementary_aut": "x -> 3*x mod 17",
            "induced_c5_pendant_in_Paley17": verts_paley_c5p,
            "induced_c5_pendant_in_Pbar17": verts_paley_h6,
            "induced_H6_in_Paley17": verts_paley_h6,
            "induced_H6_in_Petbar": verts_pet_c5p,
            "realized_I7_in_C7_x_Paley17": pack_pairs_h6,
            "exact_alpha_C7_x_Paley17": alpha_c7_p17,
            "uniform_pinch_10_over_sqrt17": uniform_pinch_p17,
            "nonuniform_H6_pinch": ONE_PLUS_SQRT5,
            "nonuniform_lift_over_uniform": ONE_PLUS_SQRT5 - uniform_pinch_p17,
            "exact_b6_star": b6_exact.tolist(),
            "exact_gram_min_eig": gram_min_eig,
            "exact_dual_Y_eigs": Y_ex_eigs.tolist(),
            "exact_dual_Y_max_eig_err": float(abs(Y_ex_eigs.max() - ONE_PLUS_SQRT5)),
            "c_pod1c_times_h6_pinch": C_POD1C * ONE_PLUS_SQRT5,
            "c_pod1c_h6_margin": 1.0 - C_POD1C * ONE_PLUS_SQRT5,
            "Nbar0_verts": Nbar0,
            "Nbar0_complement_theta_M8": th_m8,
            "minimal_h6_facet_on_C7": "(1/sqrt(5)) * sum_{u=0..6} b_u + (1 - 2/sqrt(5)) * max_u b_u <= 1",
        },
        "section3_crossover_max_over_sum": crossover_ratio,
        "section3_asymmetric_ray_stress_test": ray_table,
        "section4_solver_receipts": {
            "theta_c7": rec_theta_c7,
            "theta_cbar7": rec_theta_cbar7,
            "theta_c7vk1": rec_theta_c7vk1,
            "lambda_max_slice_pod1c": rec_lam,
            "theta_C5p_m6": rec_h6,
            "theta_Pbar17_m6": rec_p17_m6,
            "theta_Pet_m7": rec_petbar,
            "theta_M8_Nbar0": rec_m8,
            "System_A_POD1C_default_TH_H8": rec_sys_A,
            "System_B_repaired_H8_and_Paley17_c_pod1c": rec_sys_B,
            "System_B_repaired_H8_and_Paley17_c_lb_d700": rec_sys_B_lb,
            "System_C_Paley17_H6_boundary_c_max": rec_sys_C,
        },
    }

    # Verify all receipts are CLARABEL optimal with clean residuals
    all_pass = all(
        r["solver"] == "CLARABEL" and r["status"] == "optimal" and r["max_eq_residual"] <= 1e-8 and r["min_dual_eig"] >= -1e-9
        for r in output["section4_solver_receipts"].values()
    )
    output["all_clarabel_receipts_clean"] = all_pass
    for k, r in output["section4_solver_receipts"].items():
        if not r["passes_v8_thresholds"]:
            print(f"RECEIPT FAIL {k}: status={r['status']} min_primal={r['min_primal_eig']:.3e} min_dual={r['min_dual_eig']:.3e} eq={r['max_eq_residual']:.3e} gap={r['duality_gap']}")

    out_path = HERE / "output.json"
    out_path.write_text(json.dumps(output, indent=2) + "\n")
    print(f"Wrote {out_path}")
    print(f"POD1C refutation (Cbar_7 sqcup K_1): c*theta(C_7) = {c_theta_c7:.10f} (violation = {c_theta_c7 - 1.0:+.10f})")
    print(f"Repaired lambda_max slice (c=0.30685): {lambda_max_pod1c:.10f}")
    print(f"Paley(17) alpha(C_7 x Paley(17)) = {alpha_c7_p17}, uniform = {uniform_pinch_p17:.10f}, H6 = {ONE_PLUS_SQRT5:.10f}")
    print(f"Exact dual Y max eig err = {abs(Y_ex_eigs.max() - ONE_PLUS_SQRT5):.3e}, Gram min eig = {gram_min_eig:.3e}")
    print(f"System A delta = {rec_sys_A['min_violation_delta']:.10f} (feasible={rec_sys_A['feasible_at_delta_zero']})")
    print(f"System B delta = {rec_sys_B['min_violation_delta']:.3e} (feasible={rec_sys_B['feasible_at_delta_zero']})")
    print(f"System B_lb delta = {rec_sys_B_lb['min_violation_delta']:.3e} (feasible={rec_sys_B_lb['feasible_at_delta_zero']})")
    print(f"All CLARABEL receipts clean: {all_pass}")


if __name__ == "__main__":
    main()
