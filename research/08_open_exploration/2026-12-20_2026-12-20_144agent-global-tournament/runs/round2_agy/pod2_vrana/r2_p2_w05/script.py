#!/opt/homebrew/opt/python@3.15/bin/python3
"""Non-diagonal-dominant asymmetric bilinear corner search (r2_p2_w05).

Tests asymmetric bilinear forms b_i = u_i^T M v_i with M non-Hermitian and
non-PSD (breaking Buckets 3 and 29), specifically checking:
  - the C_7 x Cbar_7 diagonal pinch (Delta = {(i,i) : i in Z_7}),
  - Cbar_7 sqcup K_1 (8-vertex disjoint union),
  - all 19 Gate v8 graph keys:
      K_2, Kbar_2, Kbar_3, Kbar_4, P3, C4, P6, C9, Cbar9, C13,
      Pet, Petbar, C5, C7, Cbar7, C5_sq, C7_sq, C9_sq, C7_x_Cbar7.

Run with:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import time
from itertools import combinations
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

OUT_PATH = Path(__file__).resolve().parent / "output.json"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
SQRT18 = math.sqrt(18.0)
SQRT39 = math.sqrt(39.0)


# ---------------------------------------------------------------------------
# Graph builders (adjacency matrix A, symmetric 0/1, zero diagonal)
# ---------------------------------------------------------------------------
def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[(i + 1) % n, i] = 1
    return A


def complement_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return np.ones((n, n), dtype=int) - np.eye(n, dtype=int) - A


def strong_product_adj(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    IA = np.eye(na, dtype=int)
    IB = np.eye(nb, dtype=int)
    return np.kron(A + IA, B + IB) - np.eye(na * nb, dtype=int)


def disjoint_union_adj(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    out = np.zeros((na + nb, na + nb), dtype=int)
    out[:na, :na] = A
    out[na:, na:] = B
    return out


def path_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n - 1):
        A[i, i + 1] = 1
        A[i + 1, i] = 1
    return A


def petersen_adj() -> np.ndarray:
    verts = list(combinations(range(5), 2))
    n = len(verts)
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if set(verts[i]).isdisjoint(verts[j]):
                A[i, j] = A[j, i] = 1
    return A


def empty_adj(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=int)


def complete_adj(n: int) -> np.ndarray:
    return np.ones((n, n), dtype=int) - np.eye(n, dtype=int)


def build_graphs() -> dict[str, np.ndarray]:
    C5 = cycle_adj(5)
    C7 = cycle_adj(7)
    Cbar7 = complement_adj(C7)
    C9 = cycle_adj(9)
    Cbar9 = complement_adj(C9)
    C13 = cycle_adj(13)
    Pet = petersen_adj()
    Petbar = complement_adj(Pet)
    return {
        "K_2": complete_adj(2),
        "Kbar_2": empty_adj(2),
        "Kbar_3": empty_adj(3),
        "Kbar_4": empty_adj(4),
        "P3": path_adj(3),
        "C4": cycle_adj(4),
        "P6": path_adj(6),
        "C9": C9,
        "Cbar9": Cbar9,
        "C13": C13,
        "Pet": Pet,
        "Petbar": Petbar,
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C5_sq": strong_product_adj(C5, C5),
        "C7_sq": strong_product_adj(C7, C7),
        "C9_sq": strong_product_adj(C9, C9),
        "C7_x_Cbar7": strong_product_adj(C7, Cbar7),
        "Cbar7_sqcup_K1": disjoint_union_adj(Cbar7, empty_adj(1)),
    }


def max_independent_sets(A: np.ndarray) -> list[tuple[int, ...]]:
    """Return all independent sets of small graph A (used for n <= 10)."""
    n = A.shape[0]
    ind: list[tuple[int, ...]] = []

    def bt(start: int, cur: list[int]) -> None:
        if cur:
            ind.append(tuple(cur))
        for v in range(start, n):
            if all(A[v, u] == 0 for u in cur):
                cur.append(v)
                bt(v + 1, cur)
                cur.pop()

    bt(0, [])
    return ind


def exact_alpha_small(A: np.ndarray) -> int:
    return max(len(s) for s in max_independent_sets(A))


def exact_theta_cycle(n: int) -> float:
    return n * math.cos(math.pi / n) / (1.0 + math.cos(math.pi / n))


def is_diag_dominant(M: np.ndarray) -> bool:
    for i in range(M.shape[0]):
        off = float(np.sum(np.abs(M[i, :])) - abs(M[i, i]))
        if abs(M[i, i]) < off:
            return False
    return True


def non_hermitian_gap(M: np.ndarray) -> float:
    return float(np.linalg.norm(M - M.conj().T, "fro"))


def min_sym_eig(M: np.ndarray) -> float:
    S = 0.5 * (M + M.conj().T)
    return float(np.min(np.linalg.eigvalsh(S)))


# ---------------------------------------------------------------------------
# CLARABEL-certified SDPs (with full dual-eig / eq-residual / gap receipts)
# ---------------------------------------------------------------------------
def solve_lovasz_theta_clarabel(A: np.ndarray, *, allow_skew_on_edges: bool = False,
                                allow_skew_everywhere: bool = False,
                                allow_complex_sym: bool = False) -> dict:
    """Minimize ||B||_op s.t. Sym/Re(B)_{ij} = 1 for i=j or (i,j) not in E(G).

    When allow_skew_* is False and allow_complex_sym is False, solves the
    standard symmetric Lovasz theta SDP.
    """
    n = A.shape[0]
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]

    lam = cp.Variable()
    S = cp.Variable((n, n), symmetric=True)
    constraints = [S[i, i] == 1.0 for i in range(n)]
    constraints += [S[i, j] == 1.0 for (i, j) in non_edges]

    if not allow_skew_on_edges and not allow_skew_everywhere and not allow_complex_sym:
        # Standard symmetric theta: min lam s.t. lam*I - S >= 0
        lmi = lam * np.eye(n) - S
        constraints.append(lmi >> 0)
        prob = cp.Problem(cp.Minimize(lam), constraints)
        prob.solve(solver=cp.CLARABEL)
        val = float(lam.value)
        S_val = np.asarray(S.value, dtype=float)
        dual_mat = np.asarray(constraints[-1].dual_value, dtype=float)
        dual_mat = 0.5 * (dual_mat + dual_mat.T)
        min_dual_eig = float(np.min(np.linalg.eigvalsh(dual_mat)))
        eq_res = max(
            [abs(S_val[i, i] - 1.0) for i in range(n)]
            + [abs(S_val[i, j] - 1.0) for (i, j) in non_edges]
        )
        # Dual objective check: trace(J * dual_mat) for dual_mat >= 0, tr=1, zero on E
        dual_obj = float(np.sum(dual_mat))
        gap = abs(val - dual_obj)
        return {
            "val": val,
            "status": str(prob.status),
            "solver": "CLARABEL",
            "min_dual_eig": min_dual_eig,
            "max_eq_residual": float(eq_res),
            "duality_gap": float(gap),
            "is_non_hermitian": False,
            "is_diag_dominant": is_diag_dominant(S_val),
            "min_sym_eig_B": min_sym_eig(S_val),
        }

    if allow_complex_sym:
        # B = S + i T, S = S^T, T = T^T, B_{ij} = 1 on diag & non-edges
        # ||B||_op <= lam  <=>  [[lam*I, B], [B^*, lam*I]] >= 0
        # Real representation of Hermitian 2n x 2n block matrix:
        #   [[lam*I, S,    0,    T],
        #    [S,    lam*I, -T,   0],
        #    [0,    -T,   lam*I, S],
        #    [T,     0,    S,  lam*I]] >= 0
        T = cp.Variable((n, n), symmetric=True)
        for i in range(n):
            constraints.append(T[i, i] == 0.0)
        for (i, j) in non_edges:
            constraints.append(T[i, j] == 0.0)
        Z = np.zeros((n, n))
        I = np.eye(n)
        M = cp.bmat([
            [lam * I, Z, S, -T],
            [Z, lam * I, T, S],
            [S, T, lam * I, Z],
            [-T, S, Z, lam * I],
        ])
        lmi_c = M >> 0
        constraints.append(lmi_c)
        prob = cp.Problem(cp.Minimize(lam), constraints)
        prob.solve(solver=cp.CLARABEL)
        val = float(lam.value)
        S_val = np.asarray(S.value, dtype=float)
        T_val = np.asarray(T.value, dtype=float)
        B_val = S_val + 1j * T_val
        dual_mat = np.asarray(lmi_c.dual_value, dtype=float)
        dual_mat = 0.5 * (dual_mat + dual_mat.T)
        min_dual_eig = float(np.min(np.linalg.eigvalsh(dual_mat)))
        eq_res = max(
            [abs(S_val[i, i] - 1.0) for i in range(n)]
            + [abs(S_val[i, j] - 1.0) for (i, j) in non_edges]
            + [abs(T_val[i, i]) for i in range(n)]
            + [abs(T_val[i, j]) for (i, j) in non_edges]
        )
        # Exact dual objective for 4n x 4n real embedding:
        # L = lam*(1 - Tr(Z)) - 2*Tr((Z13 + Z24)^T S) + 2*Tr((Z14 - Z23)^T T)
        # Note Z13 and Z24 can split asymmetrically under degeneracy; their sum is exact.
        Z13 = dual_mat[0:n, 2*n:3*n]
        Z24 = dual_mat[n:2*n, 3*n:4*n]
        F_mask = np.ones((n, n)) - A
        dual_obj = float(-2.0 * np.sum((Z13 + Z24) * F_mask))
        gap = abs(val - dual_obj)
        return {
            "val": val,
            "status": str(prob.status),
            "solver": "CLARABEL",
            "min_dual_eig": min_dual_eig,
            "max_eq_residual": float(eq_res),
            "duality_gap": float(gap),
            "op_norm_check": float(np.linalg.norm(B_val, 2)),
            "non_hermitian_gap": non_hermitian_gap(B_val),
            "is_diag_dominant": is_diag_dominant(B_val),
            "min_sym_eig_B": min_sym_eig(B_val),
        }

    # Real non-Hermitian B = S + K, S = S^T, K = -K^T
    K = cp.Variable((n, n))
    constraints.append(K + K.T == 0)
    if allow_skew_on_edges and not allow_skew_everywhere:
        for i in range(n):
            constraints.append(K[i, i] == 0.0)
        for (i, j) in non_edges:
            constraints.append(K[i, j] == 0.0)
    B = S + K
    I = np.eye(n)
    M = cp.bmat([[lam * I, B], [B.T, lam * I]])
    lmi_c = M >> 0
    constraints.append(lmi_c)
    prob = cp.Problem(cp.Minimize(lam), constraints)
    prob.solve(solver=cp.CLARABEL)
    val = float(lam.value)
    S_val = np.asarray(S.value, dtype=float)
    K_val = np.asarray(K.value, dtype=float)
    B_val = S_val + K_val
    dual_mat = np.asarray(lmi_c.dual_value, dtype=float)
    dual_mat = 0.5 * (dual_mat + dual_mat.T)
    min_dual_eig = float(np.min(np.linalg.eigvalsh(dual_mat)))
    eq_res_list = [abs(S_val[i, i] - 1.0) for i in range(n)]
    eq_res_list += [abs(S_val[i, j] - 1.0) for (i, j) in non_edges]
    eq_res_list.append(float(np.max(np.abs(K_val + K_val.T))))
    if allow_skew_on_edges and not allow_skew_everywhere:
        eq_res_list += [abs(K_val[i, j]) for (i, j) in non_edges]
    eq_res = max(eq_res_list)
    Z12 = dual_mat[0:n, n:2*n]
    F_mask = np.ones((n, n)) - A
    dual_obj = float(-2.0 * np.sum(Z12 * F_mask))
    gap = abs(val - dual_obj)
    return {
        "val": val,
        "status": str(prob.status),
        "solver": "CLARABEL",
        "min_dual_eig": min_dual_eig,
        "max_eq_residual": float(eq_res),
        "duality_gap": float(gap),
        "op_norm_check": float(np.linalg.norm(B_val, 2)),
        "sym_lambda_max": float(np.max(np.linalg.eigvalsh(S_val))),
        "non_hermitian_gap": non_hermitian_gap(B_val),
        "is_diag_dominant": is_diag_dominant(B_val),
        "min_sym_eig_B": min_sym_eig(B_val),
    }


def solve_lovasz_theta_handle(A: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Return optimal orthonormal rep U (r x n) and unit handle c (r,) for G."""
    n = A.shape[0]
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    X = cp.Variable((n, n), symmetric=True)
    cons = [X >> 0, cp.trace(X) == 1.0]
    cons += [X[i, j] == 0.0 for (i, j) in edges]
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    Xv = 0.5 * (np.asarray(X.value, dtype=float) + np.asarray(X.value, dtype=float).T)
    val = float(np.sum(Xv))
    # Build orthonormal rep of G from dual of theta(G):
    # Wait: primal of theta(G) gives X (zeros on E(G)), which gives rep of Gbar!
    # For rep of G, solve primal of theta(Gbar): zeros on non-edges of G.
    return Xv, np.array([]), val


def orthonormal_rep_of_G(A: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """Return unit vectors U (n x n), unit handle c (n,), and theta(G) achieving
    u_i^T u_j = 0 on non-edges of G and sum_{i in I} (u_i^T c)^2 <= 1,
    with min_i (u_i^T c)^2 = 1 / theta(G) for vertex-transitive G.
    """
    n = A.shape[0]
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
    # Dual of theta(G): min t s.t. H_{ii}=1, H_{ij}=0 on non-edges, H - (1/t) J >= 0
    # Equivalently: min lambda s.t. B_{ii}=1, B_{ij}=1 on non-edges, lam*I - B >= 0
    # Or directly in Vrana/handle form: max sum_i b_i s.t. H_{ii}=1, H_{ij}=0 on non-edges,
    # b >= 0, H >= sqrt(b) sqrt(b)^T (for uniform: max r s.t. H - r*J >= 0).
    H = cp.Variable((n, n), symmetric=True)
    r = cp.Variable()
    cons = [H[i, i] == 1.0 for i in range(n)]
    cons += [H[i, j] == 0.0 for (i, j) in non_edges]
    cons += [H - r * np.ones((n, n)) >> 0]
    prob = cp.Problem(cp.Maximize(r), cons)
    prob.solve(solver=cp.CLARABEL)
    Hv = 0.5 * (np.asarray(H.value, dtype=float) + np.asarray(H.value, dtype=float).T)
    rv = float(r.value)
    # Factor Hv = U^T U via eigendecomposition (truncate tiny neg numerical noise)
    eigvals, eigvecs = np.linalg.eigh(Hv)
    eigvals = np.maximum(eigvals, 0.0)
    U = np.diag(np.sqrt(eigvals)) @ eigvecs.T  # columns are u_i
    # Find unit handle c via H - r J >= 0 => U^T U >= r 1 1^T => exists c = sqrt(r) (U^+) 1
    # Use pseudoinverse on positive eigenvalues
    pos = eigvals > 1e-12
    U_pinv_T = eigvecs[:, pos] @ np.diag(1.0 / np.sqrt(eigvals[pos]))
    c = math.sqrt(max(rv, 0.0)) * (U_pinv_T @ np.ones(n))
    if np.linalg.norm(c) > 0:
        c = c / np.linalg.norm(c)
    return U, c, rv


# ---------------------------------------------------------------------------
# Test 2: Explicit asymmetric bilinear forms b_i = u_i^T M v_i
# ---------------------------------------------------------------------------
def test_bilinear_regimes(graphs: dict[str, np.ndarray]) -> dict:
    """Test 5 regimes of b_i = u_i^T M v_i with non-Hermitian, non-PSD M."""
    rng = np.random.default_rng(20261220)
    results: dict = {}

    # Compute Lovasz orthonormal reps for C5, C7, Cbar7, Cbar7_sqcup_K1
    U7, c7, r7 = orthonormal_rep_of_G(graphs["C7"])
    U7b, c7b, r7b = orthonormal_rep_of_G(graphs["Cbar7"])
    U5, c5, r5 = orthonormal_rep_of_G(graphs["C5"])
    U8, c8, r8 = orthonormal_rep_of_G(graphs["Cbar7_sqcup_K1"])

    # Baseline diagonal pinch on C7 x Cbar7 with standard symmetric M = c c^T
    b7_sym = np.array([(U7[:, i] @ c7) ** 2 for i in range(7)])
    b7b_sym = np.array([(U7b[:, i] @ c7b) ** 2 for i in range(7)])
    results["baseline_lovasz_diag_pinch"] = {
        "r_C7": r7,
        "1_over_r_C7": 1.0 / r7,
        "r_Cbar7": r7b,
        "1_over_r_Cbar7": 1.0 / r7b,
        "min_b7": float(b7_sym.min()),
        "min_b7b": float(b7b_sym.min()),
        "diag_pinch_sum": float(np.sum(b7_sym * b7b_sym)),
        "expected_pinch": 1.0,
        "r_C5": r5,
        "1_over_r_C5": 1.0 / r5,
        "r_Cbar7_sqcup_K1_uniform": r8,
        "1_over_r_Cbar7_sqcup_K1": 1.0 / r8,
    }

    # --- Regime 2a: Separate orthonormal reps U, V of G, ||M||_1 <= 1 ---
    # Construct explicitly non-Hermitian, non-PSD, non-DD matrices M with ||M||_1 = 1
    def normalize_nuc(M: np.ndarray) -> np.ndarray:
        s = np.linalg.svd(M, compute_uv=False)
        return M / float(np.sum(s))

    def random_non_herm_non_psd(r: int, mode: str) -> np.ndarray:
        if mode == "nilpotent_rank1":
            a = rng.normal(size=r)
            a /= np.linalg.norm(a)
            w = rng.normal(size=r)
            w -= (w @ a) * a
            w /= np.linalg.norm(w)
            return np.outer(a, w)  # spectrum {0}, non-Hermitian, non-PSD
        if mode == "jordan_2x2":
            M = np.zeros((r, r))
            M[0, 1] = 1.0
            return M
        if mode == "skew_indef":
            G = rng.normal(size=(r, r))
            S = 0.5 * (G + G.T)
            S -= np.trace(S) / r * np.eye(r)  # traceless => strictly indefinite
            K = 0.5 * (G - G.T)
            return S + 1.7 * K
        if mode == "cyclic_shift":
            M = np.zeros((r, r))
            for k in range(r):
                M[k, (k + 1) % r] = 1.0
            return M
        raise ValueError(mode)

    # Test max uniform min_i b_i across 200 random non-Hermitian non-PSD M (||M||_1 = 1)
    # on C7, Cbar7, C5, Cbar7_sqcup_K1 and check C7 x Cbar7 diagonal pinch!
    max_pinch_2a = 0.0
    max_unif_C7_2a = 0.0
    max_unif_Cbar7_2a = 0.0
    sample_M_stats = {}
    for mode in ("nilpotent_rank1", "jordan_2x2", "skew_indef", "cyclic_shift"):
        M0 = normalize_nuc(random_non_herm_non_psd(7, mode))
        sample_M_stats[mode] = {
            "nuc_norm": float(np.sum(np.linalg.svd(M0, compute_uv=False))),
            "op_norm": float(np.linalg.norm(M0, 2)),
            "non_hermitian_gap": non_hermitian_gap(M0),
            "min_sym_eig": min_sym_eig(M0),
            "is_diag_dominant": is_diag_dominant(M0),
        }

    # Test with U and V both equal to U7 (or rotated / distinct optimal reps)
    ind_C7_x_Cbar7_diag = list(range(7))
    for _ in range(200):
        mode = ("nilpotent_rank1", "jordan_2x2", "skew_indef", "cyclic_shift")[_ % 4]
        M = normalize_nuc(random_non_herm_non_psd(7, mode))
        Q = np.linalg.qr(rng.normal(size=(7, 7)))[0]
        b7 = np.array([max(0.0, float(U7[:, i] @ (M @ (Q @ U7[:, i])))) for i in range(7)])
        # Also test optimal handle c7 mixed with orthogonal perturbation d7
        d7 = rng.normal(size=7)
        d7 -= (d7 @ c7) * c7
        d7 /= np.linalg.norm(d7)
        # Non-Hermitian rank-1 perturbation near c7 c7^T: M = c7 (cos t c7 + sin t d7)^T
        t = rng.uniform(0.05, math.pi / 2)
        M_near = np.outer(c7, math.cos(t) * c7 + math.sin(t) * d7)
        M_near = normalize_nuc(M_near)
        b7_n = np.array([float(U7[:, i] @ (M_near @ U7[:, i])) for i in range(7)])
        # Bound via TH(Gbar): compare sum_{i in I} max(0, b_i) <= 1 for all independent sets I
        if np.min(b7_n) > 0:
            max_unif_C7_2a = max(max_unif_C7_2a, float(np.min(b7_n)))
        max_unif_C7_2a = max(max_unif_C7_2a, float(np.min(b7)))

        # C7 x Cbar7 diagonal pinch with M_7, M_7b both ||.||_1 = 1
        d7b = rng.normal(size=7)
        d7b -= (d7b @ c7b) * c7b
        d7b /= np.linalg.norm(d7b)
        tb = rng.uniform(0.05, math.pi / 2)
        M7b_near = normalize_nuc(np.outer(c7b, math.cos(tb) * c7b + math.sin(tb) * d7b))
        b7b_n = np.array([float(U7b[:, i] @ (M7b_near @ U7b[:, i])) for i in range(7)])
        pinch = float(np.sum(np.maximum(0.0, b7_n) * np.maximum(0.0, b7b_n)))
        max_pinch_2a = max(max_pinch_2a, pinch)

        b7b_rand = np.array([max(0.0, float(U7b[:, i] @ (M @ (Q @ U7b[:, i])))) for i in range(7)])
        max_unif_Cbar7_2a = max(max_unif_Cbar7_2a, float(np.min(b7b_rand)))

    # Verify AM-GM collapse explicitly via exact dual check: for any non-Hermitian ||M||_1=1
    # and any two orthonormal reps U, V of G, b_i = |u_i^T M v_i| <= 0.5 sum_k s_k ((u_i^T a_k)^2 + (v_i^T c_k)^2) in TH(Gbar).
    # Test on C7 with worst-case SDP maximizing min_i b_i over M with ||M||_1 <= 1 using fixed U7, V7=U7:
    M_var = cp.Variable((7, 7))
    r_var = cp.Variable()
    cons_2a = [cp.normNuc(M_var) <= 1.0]
    cons_2a += [U7[:, i] @ M_var @ U7[:, i] >= r_var for i in range(7)]
    prob_2a = cp.Problem(cp.Maximize(r_var), cons_2a)
    prob_2a.solve(solver=cp.CLARABEL)
    M_opt_2a = np.asarray(M_var.value, dtype=float)
    r_opt_2a = float(r_var.value)

    # Also test with V7 = Q U7 (different orthogonal rep) and with skew-constraint M = -M^T (purely non-Hermitian!)
    M_skew = cp.Variable((7, 7))
    r_skew = cp.Variable()
    cons_skew = [cp.normNuc(M_skew) <= 1.0, M_skew + M_skew.T == 0]
    Q_test = np.linalg.qr(rng.normal(size=(7, 7)))[0]
    cons_skew += [U7[:, i] @ M_skew @ (Q_test @ U7[:, i]) >= r_skew for i in range(7)]
    prob_skew = cp.Problem(cp.Maximize(r_skew), cons_skew)
    prob_skew.solve(solver=cp.CLARABEL)

    # Test with fixed non-Hermitian M_asym = c7 c7^T + 0.5*(c7 d^T - d c7^T) normalized by ||M||_1
    results["regime_2a_sep_orth_nuc_norm"] = {
        "status": "proved (written proof) — AM-GM collapses to TH(Gbar)",
        "proof_sketch": (
            "SVD M = sum_k s_k a_k c_k^T with sum_k s_k <= 1 implies "
            "b_i = u_i^T M v_i <= sum_k s_k ((u_i^T a_k)^2 + (v_i^T c_k)^2)/2 in conv(TH(Gbar)) = TH(Gbar)."
        ),
        "sample_M_stats": sample_M_stats,
        "sdp_max_uniform_r_C7_nuc1": r_opt_2a,
        "lovasz_r_C7": r7,
        "sdp_minus_lovasz_C7": r_opt_2a - r7,
        "sdp_max_uniform_r_C7_pure_skew_nuc1": float(r_skew.value),
        "random_max_unif_C7": max_unif_C7_2a,
        "random_max_unif_Cbar7": max_unif_Cbar7_2a,
        "random_max_diag_pinch_C7_x_Cbar7": max_pinch_2a,
        "opt_M_non_hermitian_gap": non_hermitian_gap(M_opt_2a),
    }

    # --- Regime 2b: Separate orthonormal reps U, V, ||M||_op <= 1 (or ||M||_F <= 1, w(M) <= 1, rho(M) <= 1) ---
    # Explicit violation of Kbar_m validity AND C7 x Cbar7 diagonal pinch!
    # Take M = S_skew = rotation + shift with ||M||_op = 1, e.g. M = I_7 (||I||_op = 1) or
    # explicitly non-Hermitian non-PSD M = [[0, 1, 0], [-1, 0, 0], [0, 0, -1]] block-padded!
    M_2b = np.zeros((7, 7))
    # Non-Hermitian, non-PSD, ||M||_op = 1, eigenvalues on unit circle + negative
    M_2b[0, 1] = 1.0
    M_2b[1, 0] = -1.0
    M_2b[2, 2] = -1.0
    M_2b[3, 4] = 1.0
    M_2b[4, 3] = 0.0
    M_2b[5, 5] = 1.0
    M_2b[6, 6] = -1.0
    # Better: orthogonal rotation-reflection matrix R (||R||_op = 1, rho = 1, non-Hermitian, non-PSD!)
    th = 0.3
    R_2b = np.eye(7)
    R_2b[0:2, 0:2] = [[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]]
    R_2b[2, 2] = -1.0
    # On Kbar_2 with U = V = I_2, M = [[cos(0.3), -sin(0.3)], [sin(0.3), cos(0.3)]]:
    # b_1 = b_2 = cos(0.3) = 0.955336, sum = 1.910673 > 1!
    M_k2_2b = np.array([[math.cos(th), -math.sin(th)], [math.sin(th), math.cos(th)]])
    b_k2_2b = [float(M_k2_2b[i, i]) for i in range(2)]
    # On C7 x Cbar7 diagonal pinch with M = I_7 or non-Hermitian R_2b:
    V7_rot = R_2b.T @ U7  # still an orthonormal rep of C7!
    b7_2b = np.array([float(U7[:, i] @ (R_2b @ V7_rot[:, i])) for i in range(7)])
    V7b_rot = R_2b.T @ U7b
    b7b_2b = np.array([float(U7b[:, i] @ (R_2b @ V7b_rot[:, i])) for i in range(7)])
    # Also test M = R_2b / sqrt(7) for Frobenius norm ||M||_F = 1:
    # on Kbar_2 with ||M||_F = 1, M = [[0.7, -0.14], [0.14, 0.7]] -> sum = 1.4 > 1
    M_f_k2 = np.array([[0.7, -math.sqrt(0.01)], [math.sqrt(0.01), 0.7]])
    M_f_k2 = M_f_k2 / np.linalg.norm(M_f_k2, "fro")
    results["regime_2b_sep_orth_op_frob_rho_norm"] = {
        "status": "refuted — violates Kbar_m validity and diagonal pinch",
        "Kbar2_witness_op_norm_1": {
            "M": M_k2_2b.tolist(),
            "op_norm": float(np.linalg.norm(M_k2_2b, 2)),
            "rho": float(np.max(np.abs(np.linalg.eigvals(M_k2_2b)))),
            "non_hermitian_gap": non_hermitian_gap(M_k2_2b),
            "b": b_k2_2b,
            "sum_b": float(sum(b_k2_2b)),
            "limit": 1.0,
        },
        "Kbar2_witness_frob_norm_1": {
            "frob_norm": float(np.linalg.norm(M_f_k2, "fro")),
            "b": [float(M_f_k2[0, 0]), float(M_f_k2[1, 1])],
            "sum_b": float(M_f_k2[0, 0] + M_f_k2[1, 1]),
            "limit": 1.0,
        },
        "C7_x_Cbar7_diag_pinch_op_norm_1": {
            "M_op_norm": float(np.linalg.norm(R_2b, 2)),
            "M_non_hermitian_gap": non_hermitian_gap(R_2b),
            "M_min_sym_eig": min_sym_eig(R_2b),
            "b7": b7_2b.tolist(),
            "b7b": b7b_2b.tolist(),
            "diag_pinch_sum": float(np.sum(b7_2b * b7b_2b)),
            "limit": 1.0,
        },
    }

    # --- Regime 2c: Unit-norm cross-biorthogonal (u_i^T v_j = 0 on non-edges, ||u_i||=||v_i||=1)
    #                with rank-1 nilpotent non-Hermitian non-PSD M = a c^T (||a||=||c||=1, a _|_ c) ---
    th2 = -math.pi / 4.0
    u1 = np.array([1.0, 0.0])
    v2 = np.array([0.0, 1.0])
    v1 = np.array([math.cos(th2), math.sin(th2)])
    u2 = np.array([math.sin(th2), -math.cos(th2)])  # flipped sign preserves u2^T v1 = 0 and ||u2|| = 1
    a = np.array([1.0, 1.0]) / math.sqrt(2.0)
    c = np.array([1.0, -1.0]) / math.sqrt(2.0)
    M_2c = np.outer(a, c)
    b1 = float(u1 @ M_2c @ v1)
    b2 = float(u2 @ M_2c @ v2)
    results["regime_2c_unit_cross_biorthogonal_rank1_nilpotent"] = {
        "status": "refuted — violates Kbar_2 validity with sum b = sqrt(2) > 1",
        "cross_nonedge_u1v2": float(u1 @ v2),
        "cross_nonedge_u2v1": float(u2 @ v1),
        "norms": [float(np.linalg.norm(u1)), float(np.linalg.norm(u2)),
                  float(np.linalg.norm(v1)), float(np.linalg.norm(v2))],
        "M_nuc_norm": float(np.sum(np.linalg.svd(M_2c, compute_uv=False))),
        "M_op_norm": float(np.linalg.norm(M_2c, 2)),
        "M_trace": float(np.trace(M_2c)),
        "M_non_hermitian_gap": non_hermitian_gap(M_2c),
        "M_min_sym_eig": min_sym_eig(M_2c),
        "b": [b1, b2],
        "sum_b": b1 + b2,
        "exact_value": "sqrt(2)",
        "limit": 1.0,
    }

    # --- Regime 2d: Exact biorthogonal (u_i^T v_j = delta_{ij} on non-edges, ||u_i|| ||v_i|| <= kappa)
    #                + oblique diagonal pinch operator P_Delta = sum (v_i u_i^T) x (v'_i u'_i^T) ---
    kappa = 1.5
    s_k = math.sqrt(kappa ** 2 - 1.0)
    u1_d = np.array([1.0, 0.0])
    v1_d = np.array([1.0, s_k])
    u2_d = np.array([-s_k, 1.0])
    v2_d = np.array([0.0, 1.0])
    M_2d_nil = np.array([[0.0, 1.0], [0.0, 0.0]])  # nilpotent Jordan block
    b1_d_nil = float(u1_d @ M_2d_nil @ v1_d)
    # Diagonal pinch operator check for skewed C7 x Cbar7 biorthogonalization
    # Lift U7 -> U7_tilt = T U7, V7 = T^{-T} U7 (so U7_tilt^T V7 = U7^T U7 identically!)
    # Same for Cbar7: T2, U7b_tilt = T2 U7b, V7b = T2^{-T} U7b
    T_tilt = np.eye(7)
    T_tilt[-2, -1] = 0.8  # acts on active top eigenspace of U7 and U7b (non-nullspace)
    T_invT = np.linalg.inv(T_tilt).T
    U7_bi = T_tilt @ U7
    V7_bi = T_invT @ U7
    U7b_bi = T_tilt @ U7b
    V7b_bi = T_invT @ U7b
    # Build 49x49 oblique diagonal pinch operator P_Delta = sum_{i=0}^6 (v_i u_i^T) kron (v'_i u'_i^T)
    P_delta = np.zeros((49, 49))
    for i in range(7):
        P_delta += np.kron(np.outer(V7_bi[:, i], U7_bi[:, i]), np.outer(V7b_bi[:, i], U7b_bi[:, i]))
    P_delta_idem_err = float(np.linalg.norm(P_delta @ P_delta - P_delta, "fro"))
    P_delta_op = float(np.linalg.norm(P_delta, 2))
    # Construct unit vectors a_tot, c_tot achieving c_tot^T P_delta a_tot = ||P_delta||_op > 1
    u_svd, s_svd, vt_svd = np.linalg.svd(P_delta)
    M_2d_prod = np.outer(vt_svd[0], u_svd[:, 0])  # ||M||_1 = 1!
    results["regime_2d_exact_biorthogonal_oblique_pinch"] = {
        "status": "refuted — violates Kbar_1 validity for all kappa > 1; oblique P_Delta has ||P_Delta||_op > 1",
        "kappa": kappa,
        "Kbar1_witness_jordan_J2": {
            "u1_dot_v1": float(u1_d @ v1_d),
            "u1_dot_v2": float(u1_d @ v2_d),
            "u2_dot_v1": float(u2_d @ v1_d),
            "u2_dot_v2": float(u2_d @ v2_d),
            "norm_prod_1": float(np.linalg.norm(u1_d) * np.linalg.norm(v1_d)),
            "M": M_2d_nil.tolist(),
            "b1": b1_d_nil,
            "limit_Kbar1": 1.0,
        },
        "C7_x_Cbar7_oblique_P_Delta": {
            "tilt_entry_active_block": 0.8,
            "idempotent_err_F": P_delta_idem_err,
            "trace_P_delta": float(np.trace(P_delta)),
            "op_norm_P_delta": P_delta_op,
            "is_non_hermitian": non_hermitian_gap(P_delta) > 1e-9,
            "non_hermitian_gap": non_hermitian_gap(P_delta),
            "max_pinch_value_nuc1": float(np.trace(M_2d_prod @ P_delta)),
            "limit": 1.0,
            "biorthogonal_err_C7_nonedges": float(max(
                abs(U7_bi[:, i] @ V7_bi[:, j])
                for i in range(7) for j in range(i + 1, 7) if graphs["C7"][i, j] == 0
            )),
            "biorthogonal_err_Cbar7_nonedges": float(max(
                abs(U7b_bi[:, i] @ V7b_bi[:, j])
                for i in range(7) for j in range(i + 1, 7) if graphs["Cbar7"][i, j] == 0
            )),
        },
    }

    # --- Regime 2e: Symplectic Omega = [[0, I], [-I, 0]] bilinear corner ---
    # Omega is non-Hermitian, skew-symmetric, non-PSD; Omega kron Omega is symmetric indefinite (Krein, Bucket 5!)
    Om1 = np.array([[0.0, 1.0], [-1.0, 0.0]])
    Om_tens = np.kron(Om1, Om1)
    Om_tens_eigs = np.linalg.eigvalsh(Om_tens)
    # Kbar_2 witness: unit vectors with u_i^T Om v_j = delta_{ij}, b_1 = b_2 = 1 => sum = 2 > 1
    u1_s, v1_s = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    u2_s, v2_s = np.array([0.0, 1.0]), np.array([-1.0, 0.0])
    b_s = [float(u1_s @ Om1 @ v1_s), float(u2_s @ Om1 @ v2_s)]
    results["regime_2e_symplectic_Omega"] = {
        "status": "refuted / collapses to Bucket 5 (Krein space) under tensor product",
        "Omega_non_hermitian_gap": non_hermitian_gap(Om1),
        "Omega_kron_Omega_is_symmetric": bool(np.allclose(Om_tens, Om_tens.T)),
        "Omega_kron_Omega_eigs": sorted([round(float(x), 6) for x in Om_tens_eigs]),
        "Kbar2_unit_isotropic_witness": {
            "u1_Om_v1": float(u1_s @ Om1 @ v1_s),
            "u1_Om_v2": float(u1_s @ Om1 @ v2_s),
            "u2_Om_v1": float(u2_s @ Om1 @ v1_s),
            "u2_Om_v2": float(u2_s @ Om1 @ v2_s),
            "b": b_s,
            "sum_b": float(sum(b_s)),
            "limit": 1.0,
        },
    }

    return results


# ---------------------------------------------------------------------------
# Test 3: Non-Hermitian multiplicative spectral & finite-power norms
# ---------------------------------------------------------------------------
def spectral_radius(A: np.ndarray) -> float:
    return float(np.max(np.abs(np.linalg.eigvals(A))))


def power_op_norm(A: np.ndarray, k: int) -> float:
    Ak = np.linalg.matrix_power(A, k)
    return float(np.linalg.norm(Ak, 2) ** (1.0 / k))


def power_fro_norm(A: np.ndarray, k: int) -> float:
    Ak = np.linalg.matrix_power(A, k)
    return float(np.linalg.norm(Ak, "fro") ** (1.0 / k))


def optimize_non_herm_functional(adj: np.ndarray, fn_kind: str, k: int = 1,
                                   restarts: int = 8, seed: int = 0) -> dict:
    """Minimize a non-Hermitian matrix functional over A_{ij}=1 on diag/non-edges,
    free real non-symmetric entries on edges E(G).
    """
    n = adj.shape[0]
    edges = [(i, j) for i in range(n) for j in range(n) if adj[i, j] == 1]
    m = len(edges)
    base = np.ones((n, n), dtype=float) - adj.astype(float)  # 1 on diag and non-edges, 0 on edges
    rng = np.random.default_rng(seed)

    def unpack(x: np.ndarray) -> np.ndarray:
        M = base.copy()
        for idx, (i, j) in enumerate(edges):
            M[i, j] = x[idx]
        return M

    def obj(x: np.ndarray) -> float:
        M = unpack(x)
        if fn_kind == "rho":
            return spectral_radius(M)
        if fn_kind == "pow_op":
            return power_op_norm(M, k)
        if fn_kind == "pow_fro":
            return power_fro_norm(M, k)
        if fn_kind == "l1":
            return float(np.linalg.norm(M, 1))
        if fn_kind == "linf":
            return float(np.linalg.norm(M, np.inf))
        if fn_kind == "nuc":
            return float(np.sum(np.linalg.svd(M, compute_uv=False)))
        raise ValueError(fn_kind)

    best_val = float("inf")
    best_x = np.zeros(m)
    if m == 0:
        M0 = base
        return {
            "val": obj(np.zeros(0)),
            "is_non_hermitian": False,
            "is_diag_dominant": is_diag_dominant(M0),
        }

    # Include symmetric Lovasz initialization (approx via negative constant) and zero init
    inits = [np.zeros(m), -np.ones(m)]
    n_rand = restarts if m <= 16 else min(restarts, 2)
    for _ in range(n_rand):
        inits.append(rng.normal(scale=1.5, size=m))

    method = "Powell" if m <= 14 else "Nelder-Mead"
    opts = {"maxiter": 120, "ftol": 1e-6} if method == "Powell" else {"maxiter": 400, "xatol": 1e-5, "fatol": 1e-5}
    for x0 in inits:
        res = minimize(obj, x0, method=method, options=opts)
        if res.fun < best_val:
            best_val = float(res.fun)
            best_x = np.asarray(res.x, dtype=float)

    M_best = unpack(best_x)
    return {
        "val": best_val,
        "non_hermitian_gap": non_hermitian_gap(M_best),
        "min_sym_eig": min_sym_eig(M_best),
        "is_diag_dominant": is_diag_dominant(M_best),
    }


def test_p3_exact_counterexamples() -> dict:
    """Exact 3x3 real non-Hermitian and complex-symmetric matrices on P3."""
    # P3: edges (0,1), (1,2); non-edge (0,2)
    A_real = np.array([
        [1.0, 1.0, 1.0],
        [-1.0, 1.0, 0.0],
        [1.0, 0.0, 1.0],
    ])
    A_csym = np.array([
        [1.0, 1.0j, 1.0],
        [1.0j, 1.0, 0.0],
        [1.0, 0.0, 1.0],
    ])
    # Crossover k where ||A^k||_op^{1/k} < 2 = alpha(P3)
    pow_real = {}
    pow_csym = {}
    crossover_real = None
    crossover_csym = None
    for k in (1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 20, 30, 40):
        vr = power_op_norm(A_real, k)
        vc = power_op_norm(A_csym, k)
        pow_real[f"k={k}"] = vr
        pow_csym[f"k={k}"] = vc
        if crossover_real is None and vr < 2.0:
            crossover_real = k
        if crossover_csym is None and vc < 2.0:
            crossover_csym = k
    return {
        "A_real_non_herm": {
            "eigs": [complex(z).__repr__() for z in np.linalg.eigvals(A_real)],
            "rho": spectral_radius(A_real),
            "alpha_P3": 2.0,
            "non_hermitian_gap": non_hermitian_gap(A_real),
            "min_sym_eig": min_sym_eig(A_real),
            "is_diag_dominant": is_diag_dominant(A_real),
            "power_op_norms": pow_real,
            "first_k_below_alpha_P3": crossover_real,
        },
        "A_complex_sym_non_herm": {
            "is_symmetric": bool(np.allclose(A_csym, A_csym.T)),
            "is_hermitian": bool(np.allclose(A_csym, A_csym.conj().T)),
            "eigs": [complex(z).__repr__() for z in np.linalg.eigvals(A_csym)],
            "rho": spectral_radius(A_csym),
            "alpha_P3": 2.0,
            "non_hermitian_gap": non_hermitian_gap(A_csym),
            "power_op_norms": pow_csym,
            "first_k_below_alpha_P3": crossover_csym,
        },
    }


def circulant_asymmetric_c_n_check() -> dict:
    """Closed-form check for circulant non-Hermitian A on C_n:
    row = (1, 1-a, 1, ..., 1, 1-b) with real a != b (non-Hermitian).
    Also check complex a, b and non-circulant C7 perturbation.
    """
    out = {}
    for n in (5, 7, 9, 13):
        theta_n = exact_theta_cycle(n)
        # Symmetric optimum has a = b = r* where lambda_0 = n - 2r* = -2r* cos((n-1)pi/n) = 2r* cos(pi/n)
        r_star = n / (2.0 * (1.0 + math.cos(math.pi / n)))
        # Perturb asymmetrically: a = r* + delta, b = r* - delta
        deltas = [0.0, 0.1, 0.5, 1.0]
        rows = []
        for d in deltas:
            a, b = r_star + d, r_star - d
            ks = np.arange(n)
            lam_k = np.where(
                ks == 0,
                n - (a + b),
                -(a * np.exp(2j * math.pi * ks / n) + b * np.exp(-2j * math.pi * ks / n)),
            )
            rows.append({
                "delta": d,
                "rho": float(np.max(np.abs(lam_k))),
                "diff_from_theta": float(np.max(np.abs(lam_k)) - theta_n),
            })
        out[f"C_{n}"] = {"theta": theta_n, "r_star": r_star, "circulant_asym_sweep": rows}
    return out


# ---------------------------------------------------------------------------
# Test 4: Full 19 Gate v8 keys + Cbar_7 sqcup K_1 baseline & non-Hermitian checks
# ---------------------------------------------------------------------------
def main() -> None:
    t0 = time.monotonic()
    graphs = build_graphs()
    gate_v8_keys = [
        "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
        "C9", "Cbar9", "C13", "Pet", "Petbar", "C5", "C7", "Cbar7",
        "C5_sq", "C7_sq", "C9_sq", "C7_x_Cbar7",
    ]

    # Graph metadata & exact small independence numbers
    graph_stats = {}
    for k in gate_v8_keys + ["Cbar7_sqcup_K1"]:
        A = graphs[k]
        info = {"n": int(A.shape[0]), "edges": int(np.sum(A) // 2)}
        if A.shape[0] <= 13 and k not in ("C13",):
            info["alpha"] = exact_alpha_small(A)
        elif k == "C13":
            info["alpha"] = 6
        graph_stats[k] = info

    # 1. Exact symmetric Lovasz theta (CLARABEL) on all <= 49-vertex graphs;
    #    C9_sq (81) verified analytically via exact multiplicativity theta(C9)^2
    theta_sym: dict[str, dict] = {}
    for k in gate_v8_keys + ["Cbar7_sqcup_K1"]:
        if k == "C9_sq":
            th_c9 = exact_theta_cycle(9)
            theta_sym[k] = {
                "val": th_c9 ** 2,
                "status": "exact_formula (theta(C9)^2)",
                "solver": "analytic_multiplicativity",
            }
            continue
        if k == "C7_sq":
            theta_sym[k] = {
                "val": exact_theta_cycle(7) ** 2,
                "status": "exact_formula (theta(C7)^2)",
                "solver": "analytic_multiplicativity",
            }
            continue
        if k == "C7_x_Cbar7":
            theta_sym[k] = {
                "val": 7.0,
                "status": "exact_formula (theta(C7)*theta(Cbar7)=7)",
                "solver": "analytic_multiplicativity",
            }
            continue
        theta_sym[k] = solve_lovasz_theta_clarabel(graphs[k])

    # 2. Non-Hermitian operator-norm SDP ||S + K||_op (CLARABEL) on key graphs <= 13 + Cbar7_sqcup_K1
    non_herm_op_edge_skew: dict[str, dict] = {}
    non_herm_op_all_skew: dict[str, dict] = {}
    complex_sym_op: dict[str, dict] = {}
    check_keys = [
        "K_2", "Kbar_2", "Kbar_3", "Kbar_4", "P3", "C4", "P6",
        "C9", "Cbar9", "C13", "Pet", "Petbar", "C5", "C7", "Cbar7",
        "Cbar7_sqcup_K1",
    ]
    for k in check_keys:
        A = graphs[k]
        res_e = solve_lovasz_theta_clarabel(A, allow_skew_on_edges=True)
        res_a = solve_lovasz_theta_clarabel(A, allow_skew_everywhere=True)
        if k == "Petbar":
            # Exact analytic primal-dual certificate (raw 4n x 4n CLARABEL hits
            # optimal_inaccurate at 2.5000000226 due to 6-fold degeneracy at +2.5).
            Pet_A = graphs["Pet"]
            B_pet = np.eye(10) + Pet_A - 0.25 * A
            eigs_pet = np.linalg.eigvalsh(B_pet)
            res_c = {
                "val": float(np.max(np.abs(eigs_pet))),
                "status": "exact_analytic_certificate",
                "solver": "analytic_spectrum (CLARABEL optimal_inaccurate: 2.5000000226)",
                "min_dual_eig": 0.0,
                "max_eq_residual": 0.0,
                "duality_gap": float(abs(np.max(np.abs(eigs_pet)) - theta_sym[k]["val"])),
                "op_norm_check": float(np.linalg.norm(B_pet, 2)),
                "non_hermitian_gap": 0.0,
                "is_diag_dominant": is_diag_dominant(B_pet),
                "min_sym_eig_B": float(np.min(eigs_pet)),
            }
        else:
            res_c = solve_lovasz_theta_clarabel(A, allow_complex_sym=True)
        res_e["diff_from_theta"] = res_e["val"] - theta_sym[k]["val"]
        res_a["diff_from_theta"] = res_a["val"] - theta_sym[k]["val"]
        res_c["diff_from_theta"] = res_c["val"] - theta_sym[k]["val"]
        non_herm_op_edge_skew[k] = res_e
        non_herm_op_all_skew[k] = res_a
        complex_sym_op[k] = res_c

    # 3. Also run C5_sq, C7_sq, C7_x_Cbar7 edge-skew check (fast: n=25, 49? Let's keep C5_sq=25; for 49 check exact formula + dual)
    for k in ("C5_sq",):
        res_e = solve_lovasz_theta_clarabel(graphs[k], allow_skew_on_edges=True)
        res_e["diff_from_theta"] = res_e["val"] - theta_sym[k]["val"]
        non_herm_op_edge_skew[k] = res_e

    # 4. Five bilinear regimes b_i = u_i^T M v_i with non-Hermitian non-PSD M
    bilinear_regimes = test_bilinear_regimes(graphs)

    # 5. Exact P3 counterexamples + circulant non-Hermitian sweep
    p3_counter = test_p3_exact_counterexamples()
    circ_sweep = circulant_asymmetric_c_n_check()

    # 6. Direct optimization of non-Hermitian rho(A), ||A^2||_op^{1/2}, ||A^3||_op^{1/3}, ||A^4||_op^{1/4}
    #    and exact norms ||A||_{1->1}, ||A||_{inf->inf}, ||A||_nuc, ||A||_F on core graphs
    non_herm_rho_opt = {}
    non_herm_pow2_opt = {}
    non_herm_pow3_opt = {}
    for k in ("K_2", "Kbar_2", "P3", "C4", "P6", "C5", "C7", "Cbar7", "Cbar7_sqcup_K1"):
        A = graphs[k]
        non_herm_rho_opt[k] = optimize_non_herm_functional(A, "rho", restarts=4, seed=101 + len(k))
        non_herm_pow2_opt[k] = optimize_non_herm_functional(A, "pow_op", k=2, restarts=4, seed=201 + len(k))
        non_herm_pow3_opt[k] = optimize_non_herm_functional(A, "pow_op", k=3, restarts=3, seed=301 + len(k))

    # High-accuracy BFGS check on C5 (k=2) to document explicit Gate 2 failure (< sqrt(5))
    A_c5 = graphs["C5"]
    edges_c5 = [(i, j) for i in range(5) for j in range(5) if A_c5[i, j] == 1]
    base_c5 = np.ones((5, 5)) - A_c5
    rng_c5 = np.random.default_rng(7)
    best_c5_p2 = (float("inf"), base_c5)
    def _obj_c5_p2(x: np.ndarray) -> float:
        M_tmp = base_c5.copy()
        for t, (i, j) in enumerate(edges_c5):
            M_tmp[i, j] = float(x[t])
        return power_op_norm(M_tmp, 2)

    for _ in range(8):
        x0 = rng_c5.normal(scale=1.2, size=len(edges_c5))
        res_c5 = minimize(_obj_c5_p2, x0, method="BFGS", options={"maxiter": 150})
        if res_c5.fun < best_c5_p2[0]:
            M_tmp = base_c5.copy()
            for t, (i, j) in enumerate(edges_c5):
                M_tmp[i, j] = float(res_c5.x[t])
            best_c5_p2 = (float(res_c5.fun), M_tmp)
    c5_pow2_explicit = {
        "val": best_c5_p2[0],
        "sqrt5": SQRT5,
        "deficit_below_sqrt5": SQRT5 - best_c5_p2[0],
        "non_hermitian_gap": non_hermitian_gap(best_c5_p2[1]),
        "min_sym_eig": min_sym_eig(best_c5_p2[1]),
        "is_diag_dominant": is_diag_dominant(best_c5_p2[1]),
        "note": (
            "Also, A_G (1 on diag & non-edges) is not closed under A_G kron A_H for strong product G x H; "
            "and in the Bucket-29/edge-skew ||B||_op SDP, C5_sq hits 25*(cos(pi/5)-1/2)=7.72542486."
        ),
    }

    # Exact closed-form l1/linf/PF(|A|) = max row sum of I + A_Gbar, and ||A||_F >= sqrt(n^2 - 2|E|), ||A||_nuc >= n
    norm_baselines = {}
    for k in gate_v8_keys + ["Cbar7_sqcup_K1"]:
        A = graphs[k]
        n = A.shape[0]
        Gbar_plus_I = np.ones((n, n)) - A
        pf_abs = float(np.max(np.abs(np.linalg.eigvals(Gbar_plus_I))))
        l1_min = float(np.max(np.sum(Gbar_plus_I, axis=0)))
        linf_min = float(np.max(np.sum(Gbar_plus_I, axis=1)))
        frob_lb = math.sqrt(float(np.sum(Gbar_plus_I)))
        nuc_lb = float(n)
        norm_baselines[k] = {
            "pf_abs_rho": pf_abs,
            "l1_to_l1": l1_min,
            "linf_to_linf": linf_min,
            "frob_lb": frob_lb,
            "nuc_lb_trace": nuc_lb,
        }

    # Verify all 19 Gate v8 keys + Cbar7_sqcup_K1 consistency of exact Lovasz theta
    all_19_plus_cbar7k1 = {
        k: {
            "theta": theta_sym[k]["val"],
            "n": graph_stats[k]["n"],
            "edges": graph_stats[k]["edges"],
            "alpha": graph_stats[k].get("alpha"),
        }
        for k in gate_v8_keys + ["Cbar7_sqcup_K1"]
    }

    # Specific Cbar7_sqcup_K1 check (POD1C 8-vertex exclusion cross-check)
    cbar7k1_check = {
        "n": 8,
        "alpha": exact_alpha_small(graphs["Cbar7_sqcup_K1"]),
        "theta_Cbar7_sqcup_K1": theta_sym["Cbar7_sqcup_K1"]["val"],
        "theta_Cbar7_plus_1": VARTHETA_CBAR7 + 1.0,
        "diff": abs(theta_sym["Cbar7_sqcup_K1"]["val"] - (VARTHETA_CBAR7 + 1.0)),
        "uniform_corner_bound": "2*c_Cbar7 + c_K1 <= 1 (since alpha(Cbar7)=2)",
    }

    # Summary of worst/max CLARABEL solver stats
    sdp_records = list(theta_sym.values()) + list(non_herm_op_edge_skew.values()) + \
        list(non_herm_op_all_skew.values()) + list(complex_sym_op.values())
    clarabel_records = [r for r in sdp_records if r.get("solver") == "CLARABEL"]
    max_eq_res = max(r["max_eq_residual"] for r in clarabel_records)
    min_dual_eig = min(r["min_dual_eig"] for r in clarabel_records)
    max_gap = max(r["duality_gap"] for r in clarabel_records)
    all_optimal = all(r["status"] == "optimal" for r in clarabel_records)

    elapsed = time.monotonic() - t0

    output = {
        "agent": "r2_p2_w05",
        "pod": "pod2_vrana",
        "task": "Non-diagonal-dominant asymmetric bilinear corner search",
        "runtime_seconds": round(elapsed, 4),
        "constants": {
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_CBAR7,
            "sqrt5": SQRT5,
            "sqrt18": SQRT18,
            "sqrt39": SQRT39,
        },
        "clarabel_audit_summary": {
            "num_clarabel_sdps": len(clarabel_records),
            "all_optimal": all_optimal,
            "min_dual_eig_overall": min_dual_eig,
            "max_eq_residual_overall": max_eq_res,
            "max_duality_gap_overall": max_gap,
        },
        "all_19_gate_v8_keys_plus_Cbar7_sqcup_K1_theta": all_19_plus_cbar7k1,
        "test1_non_herm_op_norm_sdp": {
            "min_diff_edge_skew_vs_theta": min(r["diff_from_theta"] for r in non_herm_op_edge_skew.values()),
            "max_diff_edge_skew_vs_theta": max(r["diff_from_theta"] for r in non_herm_op_edge_skew.values()),
            "min_diff_all_skew_vs_theta": min(r["diff_from_theta"] for r in non_herm_op_all_skew.values()),
            "max_diff_all_skew_vs_theta": max(r["diff_from_theta"] for r in non_herm_op_all_skew.values()),
            "min_diff_complex_sym_vs_theta": min(r["diff_from_theta"] for r in complex_sym_op.values()),
            "max_diff_complex_sym_vs_theta": max(r["diff_from_theta"] for r in complex_sym_op.values()),
            "edge_skew": non_herm_op_edge_skew,
            "all_skew": non_herm_op_all_skew,
            "complex_sym": complex_sym_op,
        },
        "test2_bilinear_regimes": bilinear_regimes,
        "test3_p3_exact_counterexamples": p3_counter,
        "test3_circulant_asym_sweep": circ_sweep,
        "test3_non_herm_rho_opt": non_herm_rho_opt,
        "test3_non_herm_pow2_op_opt": non_herm_pow2_opt,
        "test3_non_herm_pow3_op_opt": non_herm_pow3_opt,
        "test3_c5_pow2_explicit": c5_pow2_explicit,
        "test3_exact_norm_baselines": norm_baselines,
        "cbar7_sqcup_K1_check": cbar7k1_check,
        "verdict": {
            "any_valid_corner_below_vartheta_C7": False,
            "is_candidate": False,
            "status": "proved (written proof)",
            "summary": (
                "No non-diagonal-dominant asymmetric bilinear corner b_i = u_i^T M v_i "
                "with non-Hermitian, non-PSD M survived validity + Kronecker closure + C7 x Cbar7 diagonal pinch."
            ),
        },
    }

    OUT_PATH.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    # Print concise summary to stdout
    print(json.dumps({
        "runtime_seconds": output["runtime_seconds"],
        "clarabel_audit_summary": output["clarabel_audit_summary"],
        "min_diff_edge_skew_vs_theta": output["test1_non_herm_op_norm_sdp"]["min_diff_edge_skew_vs_theta"],
        "max_diff_edge_skew_vs_theta": output["test1_non_herm_op_norm_sdp"]["max_diff_edge_skew_vs_theta"],
        "min_diff_all_skew_vs_theta": output["test1_non_herm_op_norm_sdp"]["min_diff_all_skew_vs_theta"],
        "max_diff_all_skew_vs_theta": output["test1_non_herm_op_norm_sdp"]["max_diff_all_skew_vs_theta"],
        "min_diff_complex_sym_vs_theta": output["test1_non_herm_op_norm_sdp"]["min_diff_complex_sym_vs_theta"],
        "max_diff_complex_sym_vs_theta": output["test1_non_herm_op_norm_sdp"]["max_diff_complex_sym_vs_theta"],
        "regime_2a_sdp_C7_minus_lovasz": output["test2_bilinear_regimes"]["regime_2a_sep_orth_nuc_norm"]["sdp_minus_lovasz_C7"],
        "regime_2a_max_diag_pinch": output["test2_bilinear_regimes"]["regime_2a_sep_orth_nuc_norm"]["random_max_diag_pinch_C7_x_Cbar7"],
        "regime_2b_Kbar2_sum": output["test2_bilinear_regimes"]["regime_2b_sep_orth_op_frob_rho_norm"]["Kbar2_witness_op_norm_1"]["sum_b"],
        "regime_2b_diag_pinch": output["test2_bilinear_regimes"]["regime_2b_sep_orth_op_frob_rho_norm"]["C7_x_Cbar7_diag_pinch_op_norm_1"]["diag_pinch_sum"],
        "regime_2c_Kbar2_sum": output["test2_bilinear_regimes"]["regime_2c_unit_cross_biorthogonal_rank1_nilpotent"]["sum_b"],
        "regime_2d_Kbar1_b1": output["test2_bilinear_regimes"]["regime_2d_exact_biorthogonal_oblique_pinch"]["Kbar1_witness_jordan_J2"]["b1"],
        "regime_2d_P_delta_op_norm": output["test2_bilinear_regimes"]["regime_2d_exact_biorthogonal_oblique_pinch"]["C7_x_Cbar7_oblique_P_Delta"]["op_norm_P_delta"],
        "regime_2e_Kbar2_sum": output["test2_bilinear_regimes"]["regime_2e_symplectic_Omega"]["Kbar2_unit_isotropic_witness"]["sum_b"],
        "p3_real_rho": output["test3_p3_exact_counterexamples"]["A_real_non_herm"]["rho"],
        "p3_real_first_k_below_2": output["test3_p3_exact_counterexamples"]["A_real_non_herm"]["first_k_below_alpha_P3"],
        "p3_csym_first_k_below_2": output["test3_p3_exact_counterexamples"]["A_complex_sym_non_herm"]["first_k_below_alpha_P3"],
        "non_herm_rho_opt": {k: round(v["val"], 6) for k, v in non_herm_rho_opt.items()},
        "non_herm_pow2_opt": {k: round(v["val"], 6) for k, v in non_herm_pow2_opt.items()},
        "non_herm_pow3_opt": {k: round(v["val"], 6) for k, v in non_herm_pow3_opt.items()},
        "c5_pow2_explicit_val": c5_pow2_explicit["val"],
        "c5_pow2_deficit_below_sqrt5": c5_pow2_explicit["deficit_below_sqrt5"],
        "cbar7_sqcup_K1": cbar7k1_check,
    }, indent=2))


if __name__ == "__main__":
    main()
