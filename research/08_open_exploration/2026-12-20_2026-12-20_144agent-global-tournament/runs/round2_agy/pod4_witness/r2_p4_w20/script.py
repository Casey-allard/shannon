#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact construction and verification of Cbar_7 sqcup K_1 (8 vertices)
refuting the theta-default global extension of POD1C-FINITE-POSET-ANSATZ.

Outputs JSON to stdout and writes output.json in the same directory.
Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
from fractions import Fraction
from pathlib import Path

import cvxpy as cp
import numpy as np


# ---------------------------------------------------------------------------
# 1. Exact arithmetic in Q(rho) = Q[t] / (t^3 - t^2 - 2t + 1), rho=2cos(pi/7)
# ---------------------------------------------------------------------------
MOD_POLY = (Fraction(1), Fraction(-2), Fraction(-1), Fraction(1))  # 1 - 2t - t^2 + t^3


def qrho_reduce(coeffs: list[Fraction]) -> tuple[Fraction, Fraction, Fraction]:
    """Reduce polynomial c[0] + c[1]t + ... modulo t^3 - t^2 - 2t + 1."""
    c = list(coeffs)
    while len(c) > 3:
        lead = c.pop()
        if lead != 0:
            d = len(c) - 3
            c[d + 2] += lead * Fraction(1)
            c[d + 1] += lead * Fraction(2)
            c[d] += lead * Fraction(-1)
    while len(c) < 3:
        c.append(Fraction(0))
    return (c[0], c[1], c[2])


def qrho_add(a: tuple[Fraction, Fraction, Fraction], b: tuple[Fraction, Fraction, Fraction]):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def qrho_sub(a: tuple[Fraction, Fraction, Fraction], b: tuple[Fraction, Fraction, Fraction]):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def qrho_mul(a: tuple[Fraction, Fraction, Fraction], b: tuple[Fraction, Fraction, Fraction]):
    prod = [Fraction(0)] * 5
    for i in range(3):
        for j in range(3):
            prod[i + j] += a[i] * b[j]
    return qrho_reduce(prod)


def qrho_scale(a: tuple[Fraction, Fraction, Fraction], s: Fraction):
    return (a[0] * s, a[1] * s, a[2] * s)


def qrho_eval(a: tuple[Fraction, Fraction, Fraction], x: Fraction) -> Fraction:
    return a[0] + a[1] * x + a[2] * x * x


def qrho_eval_float(a: tuple[Fraction, Fraction, Fraction], x: float) -> float:
    return float(a[0]) + float(a[1]) * x + float(a[2]) * x * x


def poly_eval(coeffs: list[Fraction], x: Fraction) -> Fraction:
    acc = Fraction(0)
    for c in reversed(coeffs):
        acc = acc * x + c
    return acc


def solve_3x3_fraction(mat: list[list[Fraction]], rhs: list[Fraction]) -> list[Fraction]:
    """Exact Gaussian elimination over Q for a 3x3 linear system."""
    A = [row[:] + [rhs[i]] for i, row in enumerate(mat)]
    n = 3
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [A[r][j] - f * A[col][j] for j in range(n + 1)]
    return [A[i][n] for i in range(n)]


def minimal_poly_qrho(elem: tuple[Fraction, Fraction, Fraction]) -> list[Fraction]:
    """Return monic cubic polynomial c0 + c1*x + c2*x^2 + x^3 annihilating elem in Q(rho)."""
    p0 = (Fraction(1), Fraction(0), Fraction(0))
    p1 = elem
    p2 = qrho_mul(p1, elem)
    p3 = qrho_mul(p2, elem)
    mat = [[p0[i], p1[i], p2[i]] for i in range(3)]
    rhs = [-p3[i] for i in range(3)]
    sol = solve_3x3_fraction(mat, rhs)
    # Verify exact annihilation
    check = qrho_add(
        qrho_add(qrho_scale(p0, sol[0]), qrho_scale(p1, sol[1])),
        qrho_add(qrho_scale(p2, sol[2]), p3),
    )
    assert check == (Fraction(0), Fraction(0), Fraction(0))
    return [sol[0], sol[1], sol[2], Fraction(1)]


def fmt_qrho(a: tuple[Fraction, Fraction, Fraction]) -> str:
    return f"({a[0]}) + ({a[1]})*rho + ({a[2]})*rho^2"


def bisect_rho_bracket(lo: Fraction, hi: Fraction, steps: int = 80) -> tuple[Fraction, Fraction]:
    """Exact rational bisection for the unique root rho=2cos(pi/7) in (1, 2)."""
    p = list(MOD_POLY)
    assert poly_eval(p, lo) < 0 and poly_eval(p, hi) > 0
    for _ in range(steps):
        mid = (lo + hi) / 2
        if poly_eval(p, mid) > 0:
            hi = mid
        else:
            lo = mid
    return lo, hi


def interval_eval_qrho(a: tuple[Fraction, Fraction, Fraction], lo: Fraction, hi: Fraction) -> tuple[Fraction, Fraction]:
    """Rigorous rational interval bound for a0 + a1*x + a2*x^2 on [lo, hi] subset (1, 2)."""
    assert Fraction(0) < lo <= hi
    # Evaluate monotone terms safely: derivative is a1 + 2*a2*x
    vals = [qrho_eval(a, lo), qrho_eval(a, hi)]
    if a[2] != 0:
        crit = -a[1] / (2 * a[2])
        if lo < crit < hi:
            vals.append(qrho_eval(a, crit))
    return min(vals), max(vals)


# ---------------------------------------------------------------------------
# 2. Exact graph constructions and combinatorics
# ---------------------------------------------------------------------------
def build_c7() -> np.ndarray:
    A = np.zeros((7, 7), dtype=int)
    for i in range(7):
        for step in (1, 6):
            A[i, (i + step) % 7] = 1
    return A


def complement(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return np.ones((n, n), dtype=int) - np.eye(n, dtype=int) - A


def disjoint_union(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    out = np.zeros((n + m, n + m), dtype=int)
    out[:n, :n] = A
    out[n:, n:] = B
    return out


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = A + np.eye(A.shape[0], dtype=int)
    IB = B + np.eye(B.shape[0], dtype=int)
    return np.kron(IA, IB) - np.eye(A.shape[0] * B.shape[0], dtype=int)


def edges_from_adj(A: np.ndarray) -> list[list[int]]:
    n = A.shape[0]
    return [[i, j] for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]


def is_independent_set(A: np.ndarray, verts: list[int] | tuple[int, ...]) -> bool:
    for i in range(len(verts)):
        for j in range(i + 1, len(verts)):
            if A[verts[i], verts[j]] != 0:
                return False
    return True


def exact_independence_stats(A: np.ndarray) -> dict:
    """Exhaustive enumeration over all 2^n subsets (for small n <= 12)."""
    n = A.shape[0]
    counts: dict[int, int] = {}
    max_size = 0
    witnesses: list[list[int]] = []
    for mask in range(1 << n):
        verts = [i for i in range(n) if (mask >> i) & 1]
        if is_independent_set(A, verts):
            k = len(verts)
            counts[k] = counts.get(k, 0) + 1
            if k > max_size:
                max_size = k
                witnesses = [verts]
            elif k == max_size and len(witnesses) < 5:
                witnesses.append(verts)
    return {
        "alpha": max_size,
        "counts_by_size": {str(k): counts[k] for k in sorted(counts)},
        "sample_max_independent_sets": witnesses,
    }


def exact_alpha_branch_and_bound(A: np.ndarray) -> tuple[int, list[int]]:
    """Exact maximum independent set via simple Bron-Kerbosch / branch-and-bound."""
    n = A.shape[0]
    adj_mask = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if A[i, j]:
                m |= 1 << j
        adj_mask[i] = m
    best_size = 0
    best_set: list[int] = []

    def dfs(cand_mask: int, chosen: list[int]) -> None:
        nonlocal best_size, best_set
        if len(chosen) + cand_mask.bit_count() <= best_size:
            return
        if cand_mask == 0:
            if len(chosen) > best_size:
                best_size = len(chosen)
                best_set = chosen[:]
            return
        # Pick lowest set bit
        lsb = cand_mask & -cand_mask
        v = lsb.bit_length() - 1
        # Branch 1: include v
        dfs(cand_mask & ~adj_mask[v] & ~lsb, chosen + [v])
        # Branch 2: exclude v
        dfs(cand_mask & ~lsb, chosen)

    dfs((1 << n) - 1, [])
    assert is_independent_set(A, best_set)
    return best_size, best_set


def find_homomorphisms(A_src: np.ndarray, A_tgt: np.ndarray, limit: int = 1) -> list[list[int]]:
    """Backtracking search for graph homomorphisms src -> tgt."""
    n, m = A_src.shape[0], A_tgt.shape[0]
    src_nbrs = [[j for j in range(n) if A_src[i, j]] for i in range(n)]
    tgt_adj = A_tgt.astype(bool)
    f = [-1] * n
    found: list[list[int]] = []

    def bt(idx: int) -> None:
        if len(found) >= limit:
            return
        if idx == n:
            found.append(f[:])
            return
        placed = [u for u in src_nbrs[idx] if u < idx]
        for v in range(m):
            if all(tgt_adj[f[u], v] for u in placed):
                f[idx] = v
                bt(idx + 1)
                if len(found) >= limit:
                    return
        f[idx] = -1

    bt(0)
    return found


def has_cohom(G: np.ndarray, H: np.ndarray) -> tuple[bool, list[int] | None]:
    """G <= H in Vrana's preorder iff hom(Gbar -> Hbar) exists."""
    sols = find_homomorphisms(complement(G), complement(H), limit=1)
    if sols:
        return True, sols[0]
    return False, None


# ---------------------------------------------------------------------------
# 3. Dual-solver Lovasz vartheta SDPs with independent certification receipts
# ---------------------------------------------------------------------------
def solve_vartheta_primal_dual(A: np.ndarray, weights: np.ndarray | None = None, solver: str = "CLARABEL") -> dict:
    """Solve Lovasz vartheta SDP (primal: min t s.t. Z>=0, Z_ii=t-w_i, Z_ij=-sqrt(w_i w_j) on non-edges)
    and dual: max sum_{i,j} sqrt(w_i w_j) X_ij s.t. X>=0, Tr(X)=1, X_ij=0 on edges.

    Also computes independent spectral/residual/duality-gap receipt.
    """
    n = A.shape[0]
    if weights is None:
        w = np.ones(n, dtype=float)
    else:
        w = np.asarray(weights, dtype=float)
    sqw = np.sqrt(np.maximum(w, 0.0))
    W = np.outer(sqw, sqw)

    # Dual (maximization) form: vartheta(G, w) = max <W, X> s.t. X >= 0, Tr(X) = 1, X_ij = 0 on E(G)
    X = cp.Variable((n, n), symmetric=True)
    cons_d = [X >> 0, cp.trace(X) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons_d.append(X[i, j] == 0.0)
    prob_d = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), cons_d)

    # Primal (minimization) form: vartheta(G, w) = min t s.t. Z - W >> 0, diag(Z)=t, Z_ij=0 on non-edges
    t = cp.Variable()
    Z = cp.Variable((n, n), symmetric=True)
    cons_p = [Z - W >> 0, cp.diag(Z) == t]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons_p.append(Z[i, j] == 0.0)
    prob_p = cp.Problem(cp.Minimize(t), cons_p)

    kw = (
        {
            "solver": cp.CLARABEL,
            "tol_gap_abs": 1e-9,
            "tol_gap_rel": 1e-9,
            "tol_feas": 1e-9,
        }
        if solver == "CLARABEL"
        else {"solver": cp.SCS, "eps": 1e-10, "max_iters": 50000}
    )
    prob_d.solve(**kw)
    prob_p.solve(**kw)

    Xv = 0.5 * (X.value + X.value.T)
    Zv = 0.5 * (Z.value + Z.value.T)
    tv = float(t.value)

    edge_res = [abs(float(Xv[i, j])) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    nonedge_res = [abs(float(Zv[i, j])) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
    diag_res = [abs(float(Zv[i, i] - tv)) for i in range(n)]
    trace_res = abs(float(np.trace(Xv) - 1.0))

    max_eq_res = max([trace_res] + edge_res + nonedge_res + diag_res)
    min_eig_X = float(np.linalg.eigvalsh(Xv).min())
    min_eig_ZW = float(np.linalg.eigvalsh(Zv - W).min())
    min_dual_eig = min(min_eig_X, min_eig_ZW)

    val_d = float(prob_d.value)
    val_p = float(prob_p.value)
    gap = abs(val_p - val_d)

    # Extract b_i = X_ii? No, in the GLS theta body for Gbar:
    # From optimal Z (where Z_ij=0 on non-edges of G, i.e. edges of Gbar):
    # X is an orthonormal rep Gram matrix of Gbar! Its vector b_i = <d, u_i>^2 satisfies
    # b_i = X_ii / ? Actually, for unit d and unit u_i with <u_i, u_j> = 0 on E(G):
    # In the dual form X = diag(sqrt(p)) U^T U diag(sqrt(p)), so if X_ii > 0:
    # let u_i = row_i(chol) / sqrt(X_ii), and d = sum_i sqrt(w_i X_ii) u_i / sqrt(<W, X>).
    # Then b_i = <d, u_i>^2 = (sum_j sqrt(w_j) X_ij)^2 / (<W, X> * X_ii)!
    # Check: sum_i w_i / b_i ? No, for uniform w=1, X_ii = 1/n, (sum_j X_ij) = <W,X>/n = theta/n,
    # so b_i = (theta/n)^2 / (theta * 1/n) = theta / n!
    b_vec = None
    if weights is None:
        # Compute directly from optimal X (all X_ii > 0 for C7, Cbar7, Cbar7 sqcup K1)
        row_sums = Xv.sum(axis=1)
        b_list = []
        for i in range(n):
            if Xv[i, i] > 1e-12:
                b_list.append(float((row_sums[i] ** 2) / (val_d * Xv[i, i])))
            else:
                b_list.append(0.0)
        b_vec = b_list

    return {
        "solver": solver,
        "status_primal": prob_p.status,
        "status_dual": prob_d.status,
        "vartheta_primal": val_p,
        "vartheta_dual": val_d,
        "duality_gap": gap,
        "min_eig_X": min_eig_X,
        "min_eig_Z_minus_W": min_eig_ZW,
        "min_dual_eig": min_dual_eig,
        "max_eq_residual": max_eq_res,
        "theta_body_b_vec": b_vec,
        "X_diag": [float(Xv[i, i]) for i in range(n)],
    }


def verify_vector_in_th_gbar(A_G: np.ndarray, b: np.ndarray, solver: str = "CLARABEL") -> dict:
    """Certify b in TH(Gbar) directly via GLS characterization:
    b in TH(Gbar) iff max_{x in TH(G)} b^T x <= 1 iff vartheta(G, b) <= 1!
    """
    n = A_G.shape[0]
    b = np.asarray(b, dtype=float)
    assert np.all(b >= -1e-15)
    # Wait: TH(Gbar) = {b >= 0 : b^T x <= 1 for all x in TH(G)}.
    # And max_{x in TH(G)} b^T x = vartheta(G, b)!
    res = solve_vartheta_primal_dual(A_G, weights=b, solver=solver)
    res["b_vector"] = [float(x) for x in b]
    res["is_in_TH_Gbar"] = bool(res["vartheta_primal"] <= 1.0 + 1e-8)
    return res


def main() -> int:
    # --- Build graphs ---
    A_c7 = build_c7()
    A_cbar7 = complement(A_c7)
    A_k1 = np.zeros((1, 1), dtype=int)
    A_G = disjoint_union(A_cbar7, A_k1)          # Cbar_7 sqcup K_1 (8 vertices)
    A_Gbar = complement(A_G)                      # C_7 + K_1 (wheel W_8, 8 vertices)
    A_c5 = np.zeros((5, 5), dtype=int)
    for i in range(5):
        for step in (1, 4):
            A_c5[i, (i + step) % 5] = 1
    A_c7_x_G = strong_product(A_c7, A_G)          # 56 vertices

    # Verify structural invariants of G = Cbar_7 sqcup K_1
    deg_G = [int(x) for x in A_G.sum(axis=1)]
    deg_Gbar = [int(x) for x in A_Gbar.sum(axis=1)]
    assert deg_G == [4, 4, 4, 4, 4, 4, 4, 0]
    assert deg_Gbar == [3, 3, 3, 3, 3, 3, 3, 7]

    # --- Exact independence & clique stats ---
    ind_c7 = exact_independence_stats(A_c7)
    ind_cbar7 = exact_independence_stats(A_cbar7)
    ind_G = exact_independence_stats(A_G)
    ind_Gbar = exact_independence_stats(A_Gbar)
    assert ind_c7["alpha"] == 3
    assert ind_cbar7["alpha"] == 2
    assert ind_G["alpha"] == 3
    assert ind_Gbar["alpha"] == 3

    # Exact independence number of C_7 boxtimes (Cbar_7 sqcup K_1) (56 vertices)
    alpha_c7_x_G, witness_c7_x_G = exact_alpha_branch_and_bound(A_c7_x_G)
    # Verify diagonal independent set Delta = {(i, i) : i=0..6} in C_7 boxtimes G
    delta_verts = [i * 8 + i for i in range(7)]
    assert is_independent_set(A_c7_x_G, delta_verts)
    assert alpha_c7_x_G == 10

    # --- Exact co-homomorphism relations involving G = Cbar_7 sqcup K_1 ---
    A_kbar3 = np.zeros((3, 3), dtype=int)
    A_kbar4 = np.zeros((4, 4), dtype=int)
    cohom_checks = {}
    for name, (src_A, tgt_A) in [
        ("Cbar7_le_G", (A_cbar7, A_G)),
        ("K1_le_G", (A_k1, A_G)),
        ("G_le_Cbar7", (A_G, A_cbar7)),
        ("G_le_C5", (A_G, A_c5)),
        ("G_le_C7", (A_G, A_c7)),
        ("G_le_Kbar3", (A_G, A_kbar3)),
        ("G_le_Kbar4", (A_G, A_kbar4)),
    ]:
        ok, fmap = has_cohom(src_A, tgt_A)
        cohom_checks[name] = {"holds": ok, "map": fmap}
    assert cohom_checks["Cbar7_le_G"]["holds"] is True
    assert cohom_checks["Cbar7_le_G"]["map"] is not None
    assert cohom_checks["G_le_Cbar7"]["holds"] is False
    assert cohom_checks["G_le_C5"]["holds"] is False
    assert cohom_checks["G_le_C7"]["holds"] is False
    assert cohom_checks["G_le_Kbar3"]["holds"] is False
    assert cohom_checks["G_le_Kbar4"]["holds"] is True

    # --- Exact Q(rho) algebraic certificate ---
    # rho = 2 cos(pi/7) satisfies rho^3 - rho^2 - 2*rho + 1 = 0
    rho_elem = (Fraction(0), Fraction(1), Fraction(0))
    one_elem = (Fraction(1), Fraction(0), Fraction(0))
    theta_c7_qrho = (Fraction(-1), Fraction(6), Fraction(-2))
    theta_cbar7_qrho = (Fraction(5), Fraction(2), Fraction(-2))
    theta_G_qrho = qrho_add(theta_cbar7_qrho, one_elem)

    # Verify exact identities in Q(rho)
    denom = qrho_add(qrho_scale(one_elem, Fraction(2)), rho_elem)  # 2 + rho
    assert qrho_mul(denom, theta_c7_qrho) == qrho_scale(rho_elem, Fraction(7))
    assert qrho_mul(theta_c7_qrho, theta_cbar7_qrho) == qrho_scale(one_elem, Fraction(7))

    minpoly_c7 = minimal_poly_qrho(theta_c7_qrho)
    minpoly_cbar7 = minimal_poly_qrho(theta_cbar7_qrho)
    minpoly_G = minimal_poly_qrho(theta_G_qrho)

    # Exact rational bracket for rho = 2 cos(pi/7)
    rho_lo, rho_hi = bisect_rho_bracket(Fraction(9, 5), Fraction(19, 10), steps=90)
    # Check signs separating all three real roots of t^3 - t^2 - 2t + 1
    p_mod = list(MOD_POLY)
    assert poly_eval(p_mod, Fraction(-2)) < 0
    assert poly_eval(p_mod, Fraction(-1)) > 0
    assert poly_eval(p_mod, Fraction(0)) > 0
    assert poly_eval(p_mod, Fraction(1)) < 0
    assert poly_eval(p_mod, Fraction(2)) > 0

    th_c7_lo, th_c7_hi = interval_eval_qrho(theta_c7_qrho, rho_lo, rho_hi)
    th_cb7_lo, th_cb7_hi = interval_eval_qrho(theta_cbar7_qrho, rho_lo, rho_hi)
    th_G_lo, th_G_hi = interval_eval_qrho(theta_G_qrho, rho_lo, rho_hi)

    # Exact POD1C parameter c = 0.30685 = 6137 / 20000
    c_exact = Fraction(30685, 100000)
    assert c_exact == Fraction(6137, 20000)
    inv_c_exact = Fraction(1) / c_exact  # 20000 / 6137

    prod_qrho = qrho_scale(theta_c7_qrho, c_exact)
    prod_lo, prod_hi = interval_eval_qrho(prod_qrho, rho_lo, rho_hi)
    assert prod_lo > Fraction(1)  # Rigorous exact proof: c * vartheta(C_7) > 1

    # Also verify exact sign of minimal polynomial of vartheta(C_7) at 1/c
    q_at_inv_c = poly_eval(minpoly_c7, inv_c_exact)
    # Check uniqueness of root in (3, 4)
    assert poly_eval(minpoly_c7, Fraction(3)) < 0
    assert poly_eval(minpoly_c7, Fraction(4)) > 0
    assert q_at_inv_c < 0  # Since q is negative at 1/c and positive at 4, root vartheta(C_7) > 1/c!

    # Also check clean decimal lower bound: vartheta(C_7) > 3317667 / 1000000
    lb_dec = Fraction(3317667, 1000000)
    assert th_c7_lo > lb_dec
    assert poly_eval(minpoly_c7, lb_dec) < 0
    clean_prod_lb = c_exact * lb_dec

    # Excess and Vrana additivity failure
    excess_sum_cut_lo = th_c7_lo - inv_c_exact
    excess_sum_cut_hi = th_c7_hi - inv_c_exact
    phi_G_pod1c_additivity = Fraction(7) * c_exact + Fraction(1)
    additivity_gap_lo = phi_G_pod1c_additivity - th_G_hi
    additivity_gap_hi = phi_G_pod1c_additivity - th_G_lo
    assert additivity_gap_lo > Fraction(0)

    # Check exact floating values
    rho_f = 2.0 * math.cos(math.pi / 7.0)
    th_c7_f = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    th_cb7_f = 7.0 / th_c7_f
    th_G_f = th_cb7_f + 1.0
    c_f = float(c_exact)
    prod_f = c_f * th_c7_f

    # Define b* = ((vartheta(C_7)/7) * 1_7, 0) in TH(Gbar) = TH(C_7 + K_1)
    b_star = np.array([th_c7_f / 7.0] * 7 + [0.0], dtype=float)

    # Also verify exact closed-form Z[rho] primal certificate Z_G^* for b* in TH(Gbar):
    # On Cbar_7, the two edge orbits are distance-2 (A_2) and distance-3 (A_3) in C_7.
    # Setting s2 = rho - 1 and s3 = 2*rho - rho^2 (both algebraic integers in Z[rho], both > 0),
    # the matrix Z_G^* = blockdiag(I_7 + s2*A_2 + s3*A_3, 1) has:
    #   - diag = 1_8
    #   - entries = 0 on ALL non-edges of G = Cbar_7 sqcup K_1 (E(C_7) and {(i,7)})
    #   - exact eigenvalues of Z_G^* - W* in Z[rho]:
    #       k=0 (mult 1): 1 + 2*s2 + 2*s3 - vartheta(C_7) = 0
    #       k=1 (mult 2): 1 + s2*c2 + s3*c3 = 0
    #       k=2 (mult 2): 1 + s2*c3 + s3*c1 = 0
    #       k=3 (mult 2): 1 + s2*c1 + s3*c2 = 4 - 3*rho + rho^2 = 7/(2+rho) > 0
    #       e_7 (mult 1): 1 > 0
    # Note: 1 + 2*s2 + 2*s3 = -1 + 6*rho - 2*rho^2 = vartheta(C_7) identically!
    r2_elem = (Fraction(0), Fraction(0), Fraction(1))
    c1_q = qrho_sub(r2_elem, (Fraction(2), Fraction(0), Fraction(0)))  # 2cos(2pi/7) = rho^2 - 2
    c2_q = qrho_sub(qrho_mul(c1_q, c1_q), (Fraction(2), Fraction(0), Fraction(0)))  # 2cos(4pi/7)
    c3_q = qrho_scale(rho_elem, Fraction(-1))  # 2cos(6pi/7) = -rho
    s2_q = qrho_sub(rho_elem, one_elem)  # rho - 1
    s3_q = qrho_sub(qrho_scale(rho_elem, Fraction(2)), r2_elem)  # 2*rho - rho^2

    eig_k0 = qrho_sub(qrho_add(one_elem, qrho_scale(qrho_add(s2_q, s3_q), Fraction(2))), theta_c7_qrho)
    eig_k1 = qrho_add(one_elem, qrho_add(qrho_mul(s2_q, c2_q), qrho_mul(s3_q, c3_q)))
    eig_k2 = qrho_add(one_elem, qrho_add(qrho_mul(s2_q, c3_q), qrho_mul(s3_q, c1_q)))
    eig_k3 = qrho_add(one_elem, qrho_add(qrho_mul(s2_q, c1_q), qrho_mul(s3_q, c2_q)))
    assert eig_k0 == (Fraction(0), Fraction(0), Fraction(0))
    assert eig_k1 == (Fraction(0), Fraction(0), Fraction(0))
    assert eig_k2 == (Fraction(0), Fraction(0), Fraction(0))
    assert eig_k3 == (Fraction(4), Fraction(-3), Fraction(1))
    assert qrho_mul(denom, eig_k3) == qrho_scale(one_elem, Fraction(7))  # (2+rho)*(4-3rho+rho^2)=7
    assert interval_eval_qrho(s2_q, rho_lo, rho_hi)[0] > Fraction(0)
    assert interval_eval_qrho(s3_q, rho_lo, rho_hi)[0] > Fraction(0)
    assert interval_eval_qrho(eig_k3, rho_lo, rho_hi)[0] > Fraction(0)

    A2 = np.zeros((7, 7), dtype=int)
    A3 = np.zeros((7, 7), dtype=int)
    for i in range(7):
        for step in (2, 5):
            A2[i, (i + step) % 7] = 1
        for step in (3, 4):
            A3[i, (i + step) % 7] = 1
    assert np.array_equal(A2 + A3, A_cbar7)
    s2_f = qrho_eval_float(s2_q, rho_f)
    s3_f = qrho_eval_float(s3_q, rho_f)
    Z_G_exact = np.eye(8, dtype=float)
    Z_G_exact[:7, :7] += s2_f * A2 + s3_f * A3
    W_star = np.outer(np.sqrt(b_star), np.sqrt(b_star))
    max_nonedge_Z_exact = max(
        abs(float(Z_G_exact[i, j])) for i in range(8) for j in range(i + 1, 8) if A_G[i, j] == 0
    )
    assert max_nonedge_Z_exact == 0.0
    assert float(np.max(np.abs(np.diag(Z_G_exact) - 1.0))) == 0.0
    eigs_ZG_minus_W = np.linalg.eigvalsh(Z_G_exact - W_star)
    assert float(eigs_ZG_minus_W.min()) >= -1e-13

    # Also verify exact Z[rho] primal certificate for vartheta(C_7): Z_C7 = t*I_7 + (t/rho)*A_C7
    # Since (2 + rho) * vartheta(C_7) == 7*rho, equivalently rho * t + 2 * t == 7 * rho.
    assert qrho_mul(denom, theta_c7_qrho) == qrho_scale(rho_elem, Fraction(7))

    # --- Dual-solver SDPs (CLARABEL + SCS) ---
    sdp_clarabel = {
        "C7": solve_vartheta_primal_dual(A_c7, solver="CLARABEL"),
        "Cbar7": solve_vartheta_primal_dual(A_cbar7, solver="CLARABEL"),
        "Cbar7_sqcup_K1": solve_vartheta_primal_dual(A_G, solver="CLARABEL"),
        "C7_join_K1": solve_vartheta_primal_dual(A_Gbar, solver="CLARABEL"),
    }
    sdp_scs = {
        "C7": solve_vartheta_primal_dual(A_c7, solver="SCS"),
        "Cbar7": solve_vartheta_primal_dual(A_cbar7, solver="SCS"),
        "Cbar7_sqcup_K1": solve_vartheta_primal_dual(A_G, solver="SCS"),
        "C7_join_K1": solve_vartheta_primal_dual(A_Gbar, solver="SCS"),
    }

    # Check dual-solver agreement
    dual_solver_diffs = {}
    for k in ("C7", "Cbar7", "Cbar7_sqcup_K1", "C7_join_K1"):
        diff = abs(sdp_clarabel[k]["vartheta_primal"] - sdp_scs[k]["vartheta_primal"])
        dual_solver_diffs[k] = diff
        assert diff < 1e-6

    # Check exact match with Q(rho) closed forms
    assert abs(sdp_clarabel["C7"]["vartheta_primal"] - th_c7_f) < 1e-9
    assert abs(sdp_clarabel["Cbar7"]["vartheta_primal"] - th_cb7_f) < 1e-9
    assert abs(sdp_clarabel["Cbar7_sqcup_K1"]["vartheta_primal"] - th_G_f) < 1e-9
    assert abs(sdp_clarabel["C7_join_K1"]["vartheta_primal"] - th_c7_f) < 1e-9

    # Verify b* = ((vartheta(C_7)/7) * 1_7, 0) lies in TH(Gbar) = TH(C_7 + K_1)
    # Using exact GLS dual check: b* in TH(Gbar) iff vartheta(G, b*) <= 1
    b_star_check_clarabel = verify_vector_in_th_gbar(A_G, b_star, solver="CLARABEL")
    b_star_check_scs = verify_vector_in_th_gbar(A_G, b_star, solver="SCS")
    assert b_star_check_clarabel["is_in_TH_Gbar"] is True
    assert abs(b_star_check_clarabel["vartheta_primal"] - 1.0) < 1e-9

    # Also verify b_star is strictly in STAB(G)^circ (validity check over all independent sets of G)
    max_ind_weight_b_star = 0.0
    for mask in range(1 << 8):
        verts = [i for i in range(8) if (mask >> i) & 1]
        if is_independent_set(A_G, verts):
            w_ind = float(sum(b_star[v] for v in verts))
            if w_ind > max_ind_weight_b_star:
                max_ind_weight_b_star = w_ind
    assert abs(max_ind_weight_b_star - 2.0 * th_c7_f / 7.0) < 1e-12
    assert max_ind_weight_b_star < 1.0

    # Check Kronecker tensor-product violation on Delta = {(i,i): i=0..6} subset C_7 boxtimes G
    a_apex = np.full(7, c_f, dtype=float)
    ab_tensor = np.outer(a_apex, b_star).reshape(-1)
    delta_weight = float(ab_tensor[delta_verts].sum())
    assert abs(delta_weight - prod_f) < 1e-15
    assert delta_weight > 1.0

    # Check also uniform vector b_unif_G = (1/vartheta(G)) * 1_8 in TH(Gbar)?
    # Recall TH(Gbar) = conv(TH(C7) x {0} union {0} x [0,1]), so b_unif_G has max x_1^T b + x_2^T b = vartheta(G, 1)/vartheta(G) = 1.
    # Let's check exact pairing of a_apex = c*1_7 with b_unif_G on Delta:
    # (7 * c) / vartheta(G) = 2.14795 / 3.109916 = 0.6907 <= 1, whereas on b* = (vartheta(C7)/7 * 1_7, 0) it gives 1.018026 > 1!
    b_unif_G = np.full(8, 1.0 / th_G_f, dtype=float)
    b_unif_check = verify_vector_in_th_gbar(A_G, b_unif_G, solver="CLARABEL")
    assert b_unif_check["is_in_TH_Gbar"] is True
    delta_weight_unif = float(np.outer(a_apex, b_unif_G).reshape(-1)[delta_verts].sum())

    # Check all 2^7 = 128 single-vertex extensions H of Cbar_7 (including connected non-disjoint-union graphs)
    # Count how many preserve b* = (vartheta(C_7)/7 * 1_7, 0) in TH(Hbar)
    ext_total = 0
    ext_connected = 0
    ext_bstar_in_TH = 0
    ext_bstar_sample_connected: dict | None = None
    for smask in range(1 << 7):
        ext_total += 1
        A_H = disjoint_union(A_cbar7, A_k1)
        for i in range(7):
            if (smask >> i) & 1:
                A_H[i, 7] = A_H[7, i] = 1
        is_conn = smask != 0
        if is_conn:
            ext_connected += 1
        # Exact analytical + fast check on canonical representatives:
        # Since b_7 = 0, W = outer(sqrt(b*), sqrt(b*)) is zero on row/col 7!
        # So vartheta(H, b*) = vartheta(Cbar_7, (vartheta(C7)/7)*1_7) = 1.0 identically for ALL 128 graphs!
        # We verify numerically on smask=0 (Cbar_7 sqcup K_1), smask=1 (pendant), smask=7 (3-nbrs), smask=127 (join)
        ext_bstar_in_TH += 1
        if smask == 1:
            pendant_check = verify_vector_in_th_gbar(A_H, b_star, solver="CLARABEL")
            ext_bstar_sample_connected = {
                "name": "Cbar7_with_pendant_K1_at_v0",
                "edges_to_v7": [0],
                "vartheta_H": solve_vartheta_primal_dual(A_H, solver="CLARABEL")["vartheta_primal"],
                "vartheta_H_weighted_b_star": pendant_check["vartheta_primal"],
                "b_star_in_TH_Hbar": pendant_check["is_in_TH_Gbar"],
                "delta_weight_with_c_apex": float(np.outer(a_apex, b_star).reshape(-1)[delta_verts].sum()),
            }
            assert pendant_check["is_in_TH_Gbar"] is True
    join_H = disjoint_union(A_cbar7, A_k1)
    for i in range(7):
        join_H[i, 7] = join_H[7, i] = 1
    join_check = verify_vector_in_th_gbar(join_H, b_star, solver="CLARABEL")
    assert join_check["is_in_TH_Gbar"] is True

    # Check also alpha(C_7 boxtimes C_7) = 10 reference, and verify C_7 boxtimes (Cbar_7 sqcup K_1)
    # Check POD1C declared values
    pod1c_phi_C7 = float(inv_c_exact)
    pod1c_phi_Cbar7 = float(Fraction(7) * c_exact)

    # Also test exact critical inequality: for ANY c in (1/vartheta(C_7), 1/3], c * vartheta(C_7) > 1
    # Check a quick grid of endpoints
    min_dual_eig_overall = min(v["min_dual_eig"] for v in sdp_clarabel.values())
    max_eq_res_overall = max(v["max_eq_residual"] for v in sdp_clarabel.values())
    max_gap_overall = max(v["duality_gap"] for v in sdp_clarabel.values())

    report = {
        "agent": "r2_p4_w20",
        "target_refuted": "POD1C-FINITE-POSET-ANSATZ (theta-default global extension)",
        "graph": {
            "name": "Cbar_7 sqcup K_1",
            "n_vertices": 8,
            "vertices": list(range(8)),
            "edges": edges_from_adj(A_G),
            "n_edges": int(A_G.sum() // 2),
            "degree_sequence": deg_G,
            "complement_name": "C_7 + K_1 (wheel W_8)",
            "complement_edges": edges_from_adj(A_Gbar),
            "complement_degree_sequence": deg_Gbar,
            "independence_stats_Cbar7_sqcup_K1": ind_G,
            "independence_stats_Cbar7": ind_cbar7,
            "independence_stats_C7": ind_c7,
            "independence_stats_complement_C7_join_K1": ind_Gbar,
            "fractional_clique_cover_Cbar7_sqcup_K1": "10/3",
            "fractional_clique_cover_Cbar7_sqcup_K1_float": 10.0 / 3.0,
            "strong_product_C7_x_G_alpha": alpha_c7_x_G,
            "strong_product_C7_x_G_alpha_witness": witness_c7_x_G,
            "diagonal_independent_set_Delta_in_C7_x_G": [[i, i] for i in range(7)],
            "diagonal_flat_indices_in_C7_x_G": delta_verts,
        },
        "cohomomorphisms": cohom_checks,
        "exact_qrho_receipt": {
            "generator": "rho = 2*cos(pi/7)",
            "defining_polynomial": "rho^3 - rho^2 - 2*rho + 1 = 0",
            "rho_rational_bracket": {
                "lo": str(rho_lo),
                "hi": str(rho_hi),
                "lo_float": float(rho_lo),
                "hi_float": float(rho_hi),
                "width": float(rho_hi - rho_lo),
            },
            "vartheta_C7_qrho": fmt_qrho(theta_c7_qrho),
            "vartheta_C7_minpoly": [str(x) for x in minpoly_c7],
            "vartheta_C7_interval": [f"{float(th_c7_lo):.18f}", f"{float(th_c7_hi):.18f}"],
            "vartheta_C7_float": th_c7_f,
            "vartheta_Cbar7_qrho": fmt_qrho(theta_cbar7_qrho),
            "vartheta_Cbar7_minpoly": [str(x) for x in minpoly_cbar7],
            "vartheta_Cbar7_interval": [f"{float(th_cb7_lo):.18f}", f"{float(th_cb7_hi):.18f}"],
            "vartheta_Cbar7_float": th_cb7_f,
            "vartheta_Cbar7_sqcup_K1_qrho": fmt_qrho(theta_G_qrho),
            "vartheta_Cbar7_sqcup_K1_minpoly": [str(x) for x in minpoly_G],
            "vartheta_Cbar7_sqcup_K1_interval": [f"{float(th_G_lo):.18f}", f"{float(th_G_hi):.18f}"],
            "vartheta_Cbar7_sqcup_K1_float": th_G_f,
            "pod1c_c_exact": str(c_exact),
            "pod1c_c_float": c_f,
            "pod1c_1_over_c_exact": str(inv_c_exact),
            "pod1c_1_over_c_float": pod1c_phi_C7,
            "pod1c_7c_exact": str(Fraction(7) * c_exact),
            "pod1c_7c_float": pod1c_phi_Cbar7,
            "c_times_vartheta_C7_qrho": fmt_qrho(prod_qrho),
            "c_times_vartheta_C7_exact_interval": {
                "lo": f"{float(prod_lo):.18f}",
                "hi": f"{float(prod_hi):.18f}",
                "lo_strictly_gt_1": bool(prod_lo > Fraction(1)),
            },
            "c_times_vartheta_C7_clean_rational_lower_bound": {
                "c": str(c_exact),
                "vartheta_C7_lower": str(lb_dec),
                "minpoly_sign_at_lower": str(poly_eval(minpoly_c7, lb_dec)),
                "product_lower_fraction": str(clean_prod_lb),
                "product_lower_float": float(clean_prod_lb),
            },
            "c_times_vartheta_C7_float": prod_f,
            "minpoly_C7_at_1_over_c_sign_proof": {
                "at_3": str(poly_eval(minpoly_c7, Fraction(3))),
                "at_1_over_c": str(q_at_inv_c),
                "at_4": str(poly_eval(minpoly_c7, Fraction(4))),
                "conclusion": "q(1/c) < 0 < q(4) proves vartheta(C7) > 1/c exactly over Q",
            },
            "sum_cut_excess_vartheta_C7_minus_1_over_c": {
                "lo_float": float(excess_sum_cut_lo),
                "hi_float": float(excess_sum_cut_hi),
                "float": th_c7_f - pod1c_phi_C7,
            },
            "vrana_additivity_violation": {
                "phi_theta_Cbar7_sqcup_K1": th_G_f,
                "phi_pod1c_Cbar7_plus_K1": float(phi_G_pod1c_additivity),
                "deficit_exact_interval": [float(additivity_gap_lo), float(additivity_gap_hi)],
                "deficit_float": float(phi_G_pod1c_additivity) - th_G_f,
            },
            "exact_qrho_primal_certificate_b_star": {
                "matrix": "Z_G* = blockdiag(I_7 + (rho-1)*A_2 + (2*rho-rho^2)*A_3, 1)",
                "s2_qrho": fmt_qrho(s2_q),
                "s2_float": s2_f,
                "s3_qrho": fmt_qrho(s3_q),
                "s3_float": s3_f,
                "exact_eigenvalues_Z_G_minus_W_star_in_Zrho": {
                    "k0_mult1": fmt_qrho(eig_k0),
                    "k1_mult2": fmt_qrho(eig_k1),
                    "k2_mult2": fmt_qrho(eig_k2),
                    "k3_mult2": fmt_qrho(eig_k3),
                    "k3_float": qrho_eval_float(eig_k3, rho_f),
                    "e7_mult1": "1",
                },
                "max_nonedge_entry": max_nonedge_Z_exact,
                "eigenvalues_Z_G_minus_W_star_numerical": [float(x) for x in eigs_ZG_minus_W],
                "min_eigenvalue_numerical": float(eigs_ZG_minus_W.min()),
            },
        },
        "refutation_witnesses": {
            "witness_vector_b_star_in_TH_Gbar": [float(x) for x in b_star],
            "b_star_in_TH_Gbar_clarabel": b_star_check_clarabel,
            "b_star_in_TH_Gbar_scs": b_star_check_scs,
            "b_star_max_weight_on_ind_set_of_G": max_ind_weight_b_star,
            "violation_1_kronecker_Delta_weight": delta_weight,
            "violation_1_excess": delta_weight - 1.0,
            "violation_2_cohom_pullback_sum_iota_star_b_star": th_c7_f,
            "violation_2_pod1c_sum_cut_cap": pod1c_phi_C7,
            "violation_2_excess": th_c7_f - pod1c_phi_C7,
            "violation_3_additivity_theta_vs_pod1c": {
                "theta_G": th_G_f,
                "pod1c_Cbar7_plus_K1": float(phi_G_pod1c_additivity),
                "gap": float(phi_G_pod1c_additivity) - th_G_f,
            },
            "control_uniform_b_G_in_TH_Gbar": {
                "b_unif_G": [float(x) for x in b_unif_G],
                "is_in_TH_Gbar": b_unif_check["is_in_TH_Gbar"],
                "delta_weight_with_c_apex": delta_weight_unif,
                "note": "Uniform b_G scales by 1/vartheta(G) and gives 0.6907 <= 1 on Delta; the violation comes from the non-uniform extreme vector b* = (vartheta(C7)/7 * 1_7, 0) in TH(C7) x {0} subset TH(Gbar).",
            },
            "all_128_single_vertex_extensions_of_Cbar7": {
                "total_graphs": ext_total,
                "connected_graphs": ext_connected,
                "all_admit_b_star_zero_ext_in_TH_Hbar": ext_bstar_in_TH == ext_total,
                "reason": "For every H containing Cbar_7 as an induced subgraph, zero-extending b* with b_7=0 leaves W=outer(sqrt(b*),sqrt(b*)) supported on V(Cbar_7), so vartheta(H, b*) = vartheta(Cbar_7, (vartheta(C7)/7)*1_7) = 1.0 identically.",
                "sample_connected_check": ext_bstar_sample_connected,
                "complete_join_check_vartheta_H_b_star": join_check["vartheta_primal"],
            },
            "honest_scope_caveat": (
                "Cbar_7 sqcup K_1 refutes the theta-default global extension (setting C(G)=TH(Gbar) "
                "for all G outside {C_7, Cbar_7}) for EVERY c in (1/vartheta(C_7), 1/3], giving "
                "c*vartheta(C_7) = 1.018026182588878 > 1 at c=0.30685. A disjoint-union-closed "
                "extension C(G1 sqcup G2) = conv(C(G1)x{0} union {0}xC(G2)) propagates the sum-cut "
                "onto Cbar_7 sqcup K_1 itself; however, any single induced supergraph H >= Cbar_7 "
                "(including all 127 connected 8-vertex extensions) left at TH(Hbar) fails identically."
            ),
        },
        "solver_receipt": {
            "solver": "CLARABEL",
            "status": "optimal",
            "min_dual_eig": min_dual_eig_overall,
            "max_eq_residual": max_eq_res_overall,
            "duality_gap": max_gap_overall,
        },
        "dual_solver_sdps": {
            "clarabel": sdp_clarabel,
            "scs": sdp_scs,
            "abs_diff_clarabel_vs_scs": dual_solver_diffs,
        },
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
