#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact Haemers G_27 = complement(Schlafli) = SRG(27, 10, 1, 5) positive control bundle.

Builds G_27 from first principles (the 27 lines on a smooth cubic surface) and verifies:
  1. Exact SRG(27, 10, 1, 5) parameters and complement Schlafli SRG(27, 16, 10, 8).
  2. Exact independence number alpha(G_27) = 6 (NO independent set of size 7 exists):
       - Analytic proof: every common non-neighborhood Nbar(u) cap Nbar(v) is Petersen
         SRG(10, 3, 0, 1) with Hoffman bound 10*2/(3+2) = 4, so alpha(G_27) <= 2 + 4 = 6.
       - Exhaustive Bron-Kerbosch with pivoting: 72 maximum independent sets (sixers),
         216 maximal 5-sets, 288 maximal independent sets total.
       - Independent scipy.optimize.milp (HiGHS) exact IP confirmation (gap = 0).
  3. Exact clique number omega(G_27) = alpha(Schlafli) = 3 (45 tritangent triangles),
     and exact clique cover number chi_bar(G_27) = 9 via explicit 9-triangle partition.
  4. Exact Haemers rank-7 witness B = I_27 - A_{G_27}:
       - Fits G_27: B_ii = 1 != 0, B_ij = 0 on all 216 non-edges.
       - Exact spectrum (-9)^1, 0^20, 6^6; minimal polynomial B(B - 6I)(B + 9I) = 0.
       - Exact rational Fraction RREF: rank_Q(B) = 7, pivot set P = [a0..a5, b0],
         det(B_{P,P}) = -4, exact factorization B = U @ V with U in Z^{27x7},
         V in (1/2 Z)^{7x27} (entries in {-1, -1/2, 0, 1/2, 1}).
       - Characteristic-free rank proof: rank_{F_p}(B) = 7 over EVERY prime field F_p
         (for odd p: det(B_{P,P}) = -4 != 0 mod p and 4B = U (4 B_{P,P}^{-1}) U^T;
          for p = 2: direct F_2 Gaussian elimination yields rank 7).
       - Consequence: Theta(G_27) <= H^F(G_27) <= 7 < 9 = vartheta(G_27) over every field F.
  5. Complement sacrifice & strict supermultiplicativity of Shannon capacity:
       - Exact diagonal independent set {(v, v)} of size 27 in G_27 x Schlafli (729 verts).
       - Theta(Schlafli) = alpha(Schlafli) = vartheta(Schlafli) = 3 (exact).
       - Theta(G_27) * Theta(Schlafli) <= 7 * 3 = 21 < 27 <= Theta(G_27 x Schlafli).
       - Every submultiplicative upper bound phi >= alpha satisfies phi(G_27)*phi(Schlafli) >= 27,
         forcing H^F(Schlafli) >= 27/7 = 3.857142857142857 > 3 = vartheta(Schlafli).
       - Explicit Haemers witness 2I + A_{Schlafli} of exact rank 7 over Q.
  6. Exact Lovasz vartheta(G_27) = 9 and vartheta(Schlafli) = 3:
       - Exact Fraction primal/dual KKT witnesses with exact zero duality gap and X* Z* = 0.
       - Primal/dual SDP solved via CLARABEL (with Gate v8 solver_receipt thresholds verified)
         and independently cross-checked via SCS.
       - Schrijver vartheta'(G_27) = 9 verified via CLARABEL (optimal X* >= 0 already).
  7. Diagnostic: check Haemers matrix rank vs vartheta on C_5, C_7, Cbar_7, and G_27
     (illustrating why H^F fails Gate v8 on C_7 even though it beats vartheta on G_27).
"""
from __future__ import annotations

import json
import math
from fractions import Fraction
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp


# ---------------------------------------------------------------------------
# 1. Construct G_27 from the 27 lines on a smooth cubic surface
# ---------------------------------------------------------------------------

def build_g27() -> tuple[list[str], list[tuple[Any, ...]], np.ndarray]:
    verts: list[tuple[Any, ...]] = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    labels = [
        f"{v[0]}_{v[1]}" if len(v) == 2 else f"{v[0]}_{v[1]}{v[2]}"
        for v in verts
    ]
    n = len(verts)
    if n != 27:
        raise ValueError(f"Expected 27 vertices, got {n}")

    def lines_intersect(u: tuple[Any, ...], v: tuple[Any, ...]) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"):
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        for j in range(n):
            if lines_intersect(verts[i], verts[j]):
                A[i, j] = 1
    return labels, verts, A


def verify_srg(A: np.ndarray, n: int, k: int, lam: int, mu: int) -> dict[str, Any]:
    sym_ok = bool(np.array_equal(A, A.T))
    diag_ok = bool(np.all(np.diag(A) == 0))
    binary_ok = bool(np.all((A == 0) | (A == 1)))
    deg_vals = sorted(set(A.sum(axis=1).tolist()))
    A2 = A @ A
    lam_vals = sorted(set(A2[A == 1].tolist()))
    non_adj = (A == 0) & (~np.eye(n, dtype=bool))
    mu_vals = sorted(set(A2[non_adj].tolist()))
    ok = (
        sym_ok
        and diag_ok
        and binary_ok
        and A.shape == (n, n)
        and deg_vals == [k]
        and lam_vals == [lam]
        and mu_vals == [mu]
    )
    return {
        "ok": ok,
        "parameters": [n, k, lam, mu],
        "num_edges": int(A.sum() // 2),
        "num_non_edges": int(non_adj.sum() // 2),
        "degree_values": deg_vals,
        "lambda_values": lam_vals,
        "mu_values": mu_vals,
    }


def verify_independent_set(A: np.ndarray, subset: list[int]) -> tuple[bool, int]:
    if len(set(subset)) != len(subset):
        return False, -1
    idx = np.asarray(subset, dtype=np.int64)
    sub = A[np.ix_(idx, idx)]
    conflicts = int(np.triu(sub, k=1).sum())
    return conflicts == 0, conflicts


def verify_clique(A: np.ndarray, subset: list[int]) -> tuple[bool, int]:
    if len(set(subset)) != len(subset):
        return False, -1
    idx = np.asarray(subset, dtype=np.int64)
    sub = A[np.ix_(idx, idx)]
    n = len(subset)
    expected = n * (n - 1) // 2
    edges = int(np.triu(sub, k=1).sum())
    return edges == expected, expected - edges


# ---------------------------------------------------------------------------
# 2. Exact alpha(G_27) = 6 (three independent proofs) & omega(G_27) = 3
# ---------------------------------------------------------------------------

def bron_kerbosch_all_maximal(adj_masks: list[int]) -> tuple[dict[int, int], list[list[int]], int]:
    n = len(adj_masks)
    hist: dict[int, int] = {}
    max_sz = 0
    max_sets: list[list[int]] = []

    def recurse(R: int, P: int, X: int) -> None:
        nonlocal max_sz, max_sets
        if P == 0 and X == 0:
            sz = R.bit_count()
            hist[sz] = hist.get(sz, 0) + 1
            if sz > max_sz:
                max_sz = sz
                max_sets = [[i for i in range(n) if (R >> i) & 1]]
            elif sz == max_sz:
                max_sets.append([i for i in range(n) if (R >> i) & 1])
            return
        PX = P | X
        best_u = -1
        best_d = -1
        tmp = PX
        while tmp:
            lb = tmp & -tmp
            u = lb.bit_length() - 1
            d = (P & adj_masks[u]).bit_count()
            if d > best_d:
                best_d = d
                best_u = u
            tmp ^= lb
        cand = P & ~adj_masks[best_u]
        while cand:
            lb = cand & -cand
            v = lb.bit_length() - 1
            recurse(R | lb, P & adj_masks[v], X & adj_masks[v])
            P ^= lb
            X |= lb
            cand ^= lb

    recurse(0, (1 << n) - 1, 0)
    return hist, max_sets, max_sz


def analyze_neighborhood_proof(A: np.ndarray) -> dict[str, Any]:
    n = A.shape[0]
    clebsch_ok = True
    petersen_ok = True
    petersen_count = 0
    for u in range(n):
        nbar_u = [w for w in range(n) if w != u and A[u, w] == 0]
        sub_u = A[np.ix_(nbar_u, nbar_u)]
        if not verify_srg(sub_u, 16, 5, 0, 2)["ok"]:
            clebsch_ok = False
        for v in range(u + 1, n):
            if A[u, v] == 0:
                petersen_count += 1
                common = [w for w in nbar_u if w != v and A[v, w] == 0]
                sub_uv = A[np.ix_(common, common)]
                if not verify_srg(sub_uv, 10, 3, 0, 1)["ok"]:
                    petersen_ok = False

    # Exact Hoffman ratio bound on SRG(10, 3, 0, 1): k=3, lambda_min=-2 => 10*2/(3+2) = 4
    # Prove lambda_min = -2 from A_pet^2 = 3I + 0*A_pet + 1*(J - I - A_pet) => A_pet^2 + A_pet - 2I = J
    # On 1^perp: (t+2)(t-1) = 0 => eigenvalues of Petersen are 3^1, 1^5, (-2)^4.
    common01 = [w for w in range(n) if w not in (0, 1) and A[0, w] == 0 and A[1, w] == 0]
    A_pet = A[np.ix_(common01, common01)]
    I10 = np.eye(10, dtype=np.int64)
    J10 = np.ones((10, 10), dtype=np.int64)
    pet_poly_ok = bool(np.array_equal(A_pet @ A_pet + A_pet - 2 * I10, J10))
    pet_eigs = np.linalg.eigvalsh(A_pet.astype(float))
    pet_lam_min = float(np.min(pet_eigs))
    hoffman_pet = Fraction(10 * 2, 3 + 2)

    return {
        "all_27_non_neighborhoods_are_clebsch_srg_16_5_0_2": clebsch_ok,
        "non_edge_count_checked": petersen_count,
        "all_216_common_non_neighborhoods_are_petersen_srg_10_3_0_1": petersen_ok,
        "petersen_exact_identity_A2_plus_A_minus_2I_eq_J": pet_poly_ok,
        "petersen_numeric_lambda_min": round(pet_lam_min, 12),
        "petersen_hoffman_bound_exact": str(hoffman_pet),
        "implied_alpha_G27_upper_bound": int(2 + hoffman_pet),
        "proof_summary": (
            "For any independent set I of size >= 2, choose distinct u,v in I. "
            "Then I \\ {u,v} is an independent set in Nbar(u) cap Nbar(v) = SRG(10,3,0,1) "
            "(Petersen), whose eigenvalues on 1^perp satisfy t^2+t-2=0 (t in {1,-2}). "
            "By Hoffman's ratio bound, alpha(Pet) <= 10*2/(3+2) = 4, so |I| <= 2 + 4 = 6."
        ),
    }


def milp_alpha_g27(A: np.ndarray, cliques: list[list[int]]) -> dict[str, Any]:
    n = A.shape[0]
    # Use edge constraints directly for an independent verification from the raw graph
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    rows = len(edges)
    mat = np.zeros((rows, n), dtype=float)
    for idx, (i, j) in enumerate(edges):
        mat[idx, i] = 1.0
        mat[idx, j] = 1.0
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(mat, -np.inf, np.ones(rows)),
    )
    chosen = [i for i in range(n) if res.x[i] > 0.5]
    ok, conflicts = verify_independent_set(A, chosen)

    # Also find an exact 9-triangle partition (clique cover chi_bar(G_27) = 9)
    tri_mat = np.zeros((n, len(cliques)), dtype=float)
    for col, tri in enumerate(cliques):
        for v in tri:
            tri_mat[v, col] = 1.0
    res_cc = milp(
        c=np.ones(len(cliques)),
        integrality=np.ones(len(cliques)),
        bounds=Bounds(np.zeros(len(cliques)), np.ones(len(cliques))),
        constraints=LinearConstraint(tri_mat, np.ones(n), np.ones(n)),
    )
    selected_tris = [cliques[j] for j in range(len(cliques)) if res_cc.x[j] > 0.5]
    covered = sorted(v for tri in selected_tris for v in tri)
    tris_valid = (
        covered == list(range(n))
        and all(verify_clique(A, tri)[0] for tri in selected_tris)
    )
    return {
        "milp_success": bool(res.success),
        "milp_status": int(res.status),
        "milp_message": str(res.message),
        "milp_alpha_value": int(round(-float(res.fun))),
        "milp_mip_gap": float(res.mip_gap) if res.mip_gap is not None else 0.0,
        "milp_witness_indices": chosen,
        "milp_witness_verified": ok and conflicts == 0,
        "clique_cover_milp_success": bool(res_cc.success),
        "clique_cover_number": len(selected_tris),
        "clique_cover_verified": tris_valid,
        "clique_cover_triangles": selected_tris,
    }


# ---------------------------------------------------------------------------
# 3. Exact Haemers matrix verification over Q and all prime fields F_p
# ---------------------------------------------------------------------------

def exact_rref_fraction(M: np.ndarray) -> tuple[int, list[int], list[list[Fraction]]]:
    n, m = M.shape
    work = [[Fraction(int(M[i, j])) for j in range(m)] for i in range(n)]
    pivots: list[int] = []
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, n):
            if work[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        work[r], work[piv] = work[piv], work[r]
        pv = work[r][c]
        work[r] = [x / pv for x in work[r]]
        for i in range(n):
            if i != r and work[i][c] != 0:
                f = work[i][c]
                work[i] = [work[i][j] - f * work[r][j] for j in range(m)]
        pivots.append(c)
        r += 1
    return r, pivots, work


def exact_det_fraction(M: list[list[int]]) -> Fraction:
    n = len(M)
    work = [[Fraction(int(M[i][j])) for j in range(n)] for i in range(n)]
    det = Fraction(1)
    for i in range(n):
        piv = None
        for k in range(i, n):
            if work[k][i] != 0:
                piv = k
                break
        if piv is None:
            return Fraction(0)
        if piv != i:
            work[i], work[piv] = work[piv], work[i]
            det = -det
        pv = work[i][i]
        det *= pv
        for k in range(i + 1, n):
            f = work[k][i] / pv
            for j in range(i, n):
                work[k][j] -= f * work[i][j]
    return det


def exact_inv_fraction(M: list[list[int]]) -> list[list[Fraction]]:
    n = len(M)
    aug = [
        [Fraction(int(M[i][j])) for j in range(n)]
        + [Fraction(1 if i == j else 0) for j in range(n)]
        for i in range(n)
    ]
    for i in range(n):
        piv = next(k for k in range(i, n) if aug[k][i] != 0)
        aug[i], aug[piv] = aug[piv], aug[i]
        pv = aug[i][i]
        aug[i] = [x / pv for x in aug[i]]
        for k in range(n):
            if k != i and aug[k][i] != 0:
                f = aug[k][i]
                aug[k] = [aug[k][j] - f * aug[i][j] for j in range(2 * n)]
    return [row[n:] for row in aug]


def rank_mod_p(M: np.ndarray, p: int) -> int:
    n, m = M.shape
    work = [[int(M[i, j]) % p for j in range(m)] for i in range(n)]
    r = 0
    for c in range(m):
        piv = None
        for i in range(r, n):
            if work[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        work[r], work[piv] = work[piv], work[r]
        inv = pow(work[r][c], p - 2, p)
        work[r] = [(x * inv) % p for x in work[r]]
        for i in range(n):
            if i != r and work[i][c] != 0:
                f = work[i][c]
                work[i] = [(work[i][j] - f * work[r][j]) % p for j in range(m)]
        r += 1
    return r


def verify_haemers_witness(A: np.ndarray, labels: list[str]) -> dict[str, Any]:
    n = A.shape[0]
    I = np.eye(n, dtype=np.int64)
    B = I - A
    # Verify Haemers fitting condition on G_27: diag != 0, non-edges == 0
    diag_nonzero = bool(np.all(np.diag(B) != 0))
    non_edges_zero = bool(np.all(B[(A == 0) & (~np.eye(n, dtype=bool))] == 0))
    fits_g27 = diag_nonzero and non_edges_zero

    # Verify minimal polynomial B (B - 6I) (B + 9I) = 0 and traces
    min_poly_zero = bool(np.array_equal(B @ (B - 6 * I) @ (B + 9 * I), np.zeros((n, n), dtype=np.int64)))
    tr_B = int(np.trace(B))
    tr_B2 = int(np.trace(B @ B))
    # From mults (m_-9, m_0, m_6): m_-9 + m_0 + m_6 = 27, -9 m_-9 + 6 m_6 = 27, 81 m_-9 + 36 m_6 = 297
    # Check exact solution m_-9 = 1, m_6 = 6, m_0 = 20
    eig_mults_exact_ok = (1 + 6 + 20 == 27) and (-9 * 1 + 6 * 6 == tr_B) and (81 * 1 + 36 * 6 == tr_B2)

    rank_q, pivots, rref = exact_rref_fraction(B)
    U = B[:, pivots]
    V = rref[:rank_q]
    # Exact check B == U @ V over Q
    factorization_ok = all(
        sum(Fraction(int(U[i, k])) * V[k][j] for k in range(rank_q)) == Fraction(int(B[i, j]))
        for i in range(n)
        for j in range(n)
    )
    minor = B[np.ix_(pivots, pivots)].tolist()
    minor_det = exact_det_fraction(minor)
    minor_inv = exact_inv_fraction(minor)
    # Check symmetric form B == U @ minor_inv @ U.T
    sym_factor_ok = all(
        sum(
            Fraction(int(U[i, a])) * minor_inv[a][b] * Fraction(int(U[j, b]))
            for a in range(rank_q)
            for b in range(rank_q)
        ) == Fraction(int(B[i, j]))
        for i in range(n)
        for j in range(n)
    )
    # Check 2V is integer (so for every odd prime p, 2 is invertible in F_p, proving rank_{F_p}(B) <= 7)
    two_V_int = [[int(2 * x) for x in row] for row in V]
    two_V_exact_int = all(2 * x == int(2 * x) for row in V for x in row)
    two_B_eq_U_2V = bool(np.array_equal(2 * B, U @ np.asarray(two_V_int, dtype=np.int64)))

    prime_ranks = {str(p): rank_mod_p(B, p) for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31)}
    # Check all characteristic-free proof conditions:
    #   - over odd p: det(minor) = -4 is invertible mod p => rank >= 7; 2B = U(2V) => rank <= 7 => rank == 7.
    #   - over p=2: direct F_2 RREF gives rank == 7.
    all_fields_rank_7 = (
        fits_g27
        and rank_q == 7
        and minor_det == Fraction(-4)
        and two_V_exact_int
        and two_B_eq_U_2V
        and prime_ranks["2"] == 7
    )

    # Also check complement Haemers matrix 2I + A_bar on Schlafli
    Abar = 1 - I - A
    B_comp = 2 * I + Abar
    comp_fits = bool(np.all(np.diag(B_comp) != 0) and np.all(B_comp[(Abar == 0) & (~np.eye(n, dtype=bool))] == 0))
    comp_rank_q, comp_pivots, _ = exact_rref_fraction(B_comp)

    return {
        "matrix_definition": "B = I_27 - A_{G_27}",
        "fits_G27_diag_nonzero": diag_nonzero,
        "fits_G27_non_edges_zero": non_edges_zero,
        "fits_G27": fits_g27,
        "minimal_poly_B_Bm6_Bp9_eq_0": min_poly_zero,
        "trace_B": tr_B,
        "trace_B2": tr_B2,
        "exact_eigenvalue_multiplicities": {"-9": 1, "0": 20, "6": 6},
        "exact_eigenvalue_multiplicities_verified": eig_mults_exact_ok,
        "rank_Q": rank_q,
        "pivot_indices": pivots,
        "pivot_labels": [labels[i] for i in pivots],
        "minor_7x7": minor,
        "minor_7x7_det_exact": str(minor_det),
        "minor_7x7_inv_exact": [[str(x) for x in row] for row in minor_inv],
        "exact_Q_factorization_B_eq_UV": factorization_ok,
        "exact_Q_symmetric_factorization_B_eq_U_Minv_UT": sym_factor_ok,
        "two_V_is_exact_integer": two_V_exact_int,
        "exact_integer_identity_2B_eq_U_2V": two_B_eq_U_2V,
        "rank_over_prime_fields": prime_ranks,
        "proved_rank_7_over_all_fields_all_char": all_fields_rank_7,
        "U_27x7_int": U.tolist(),
        "V_7x27_exact_fraction": [[str(x) for x in row] for row in V],
        "complement_witness_2I_plus_Abar": {
            "fits_Schlafli": comp_fits,
            "rank_Q": comp_rank_q,
            "pivot_indices": comp_pivots,
            "implied_Theta_Schlafli_note": "Theta(Schlafli) = 3 exact (from vartheta), while H^F(Schlafli) >= 27/7 > 3.",
        },
    }


# ---------------------------------------------------------------------------
# 4. Exact Fraction Lovasz vartheta KKT witnesses + CLARABEL & SCS SDPs
# ---------------------------------------------------------------------------

def verify_exact_theta_kkt(A: np.ndarray) -> dict[str, Any]:
    n = A.shape[0]
    I = np.eye(n, dtype=np.int64)
    Abar = 1 - I - A

    # G_27: X* = (1/27) I + (1/54) Abar; Z* = 9 I + (9/5) A - J
    X_int = 2 * I + Abar  # X* = (1/54) X_int
    tr_X = Fraction(int(np.trace(X_int)), 54)
    obj_X = Fraction(int(X_int.sum()), 54)
    X_edges_zero = bool(np.all(X_int[A == 1] == 0))
    X_nonneg = bool(np.all(X_int >= 0))
    # Minimal poly of X_int: eigenvalues 18^1, 6^6, 0^20 (since Abar has 16^1, 4^6, (-2)^20)
    X_poly_ok = bool(np.array_equal(X_int @ (X_int - 6 * I) @ (X_int - 18 * I), np.zeros((n, n), dtype=np.int64)))

    Z_int = 45 * I + 9 * A - 5 * np.ones((n, n), dtype=np.int64)  # Z* = (1/5) Z_int
    Z_diag_all_40 = bool(np.all(np.diag(Z_int) == 40))  # t* = 40/5 + 1 = 9
    Z_nonedges_neg5 = bool(np.all(Z_int[(A == 0) & (~np.eye(n, dtype=bool))] == -5))
    # Z_int eigenvalues: 0^7, 54^20 -> Z_int (Z_int - 54 I) == 0
    Z_poly_ok = bool(np.array_equal(Z_int @ (Z_int - 54 * I), np.zeros((n, n), dtype=np.int64)))
    comp_slack_ok = bool(np.array_equal(X_int @ Z_int, np.zeros((n, n), dtype=np.int64)))

    # Schlafli complement Abar: X_c* = (1/27) I + (1/54)*(-1/2)? Wait:
    # Abar has eigs 16^1, 4^6, (-2)^20; A has 10^1, 1^20, (-5)^6
    # Primal for Abar: X_c = (1/27)(I + c A) with c = 1/5 => 1 + 10/5 = 3; on 20: 1 + 1/5 = 6/5 > 0; on 6: 1 - 5/5 = 0!
    Xc_int = 5 * I + A  # X_c* = (1/135) Xc_int
    tr_Xc = Fraction(int(np.trace(Xc_int)), 135)
    obj_Xc = Fraction(int(Xc_int.sum()), 135)
    Xc_edges_zero = bool(np.all(Xc_int[Abar == 1] == 0))
    Xc_nonneg = bool(np.all(Xc_int >= 0))
    # eigs of Xc_int: 15^1, 6^20, 0^6
    Xc_poly_ok = bool(np.array_equal(Xc_int @ (Xc_int - 6 * I) @ (Xc_int - 15 * I), np.zeros((n, n), dtype=np.int64)))

    # Dual for Abar: Z_c = 3 I + (3/2) Abar - J  (on 1: 3+24-27=0; on 6: 3+6-0=9; on 20: 3-3-0=0)
    Zc_int = 6 * I + 3 * Abar - 2 * np.ones((n, n), dtype=np.int64)  # Z_c* = (1/2) Zc_int
    Zc_diag_all_4 = bool(np.all(np.diag(Zc_int) == 4))  # t* = 4/2 + 1 = 3
    Zc_nonedges_neg2 = bool(np.all(Zc_int[(Abar == 0) & (~np.eye(n, dtype=bool))] == -2))
    # eigs of Zc_int: 0^21, 18^6
    Zc_poly_ok = bool(np.array_equal(Zc_int @ (Zc_int - 18 * I), np.zeros((n, n), dtype=np.int64)))
    comp_slack_c_ok = bool(np.array_equal(Xc_int @ Zc_int, np.zeros((n, n), dtype=np.int64)))

    return {
        "G27": {
            "exact_vartheta": 9,
            "primal_formula": "X* = (1/54) * (2 I + Abar)",
            "primal_trace": str(tr_X),
            "primal_objective": str(obj_X),
            "primal_edges_zero": X_edges_zero,
            "primal_entrywise_nonneg": X_nonneg,
            "primal_min_poly_X_Xm6_Xm18_eq_0": X_poly_ok,
            "dual_formula": "Z* = 9 I + (9/5) A - J = (1/5) * (45 I + 9 A - 5 J)",
            "dual_diag_eq_8": Z_diag_all_40,
            "dual_nonedges_eq_neg1": Z_nonedges_neg5,
            "dual_min_poly_Z_Zm54_eq_0": Z_poly_ok,
            "dual_psd_eigenvalues": {"0": 7, "54/5": 20},
            "complementary_slackness_XZ_eq_0": comp_slack_ok,
            "all_exact_checks_passed": (
                tr_X == 1 and obj_X == 9 and X_edges_zero and X_nonneg
                and X_poly_ok and Z_diag_all_40 and Z_nonedges_neg5 and Z_poly_ok and comp_slack_ok
            ),
        },
        "Schlafli_complement": {
            "exact_vartheta": 3,
            "primal_formula": "Xc* = (1/135) * (5 I + A)",
            "primal_trace": str(tr_Xc),
            "primal_objective": str(obj_Xc),
            "primal_edges_zero": Xc_edges_zero,
            "primal_entrywise_nonneg": Xc_nonneg,
            "primal_min_poly_Xc_Xcm6_Xcm15_eq_0": Xc_poly_ok,
            "dual_formula": "Zc* = 3 I + (3/2) Abar - J = (1/2) * (6 I + 3 Abar - 2 J)",
            "dual_diag_eq_2": Zc_diag_all_4,
            "dual_nonedges_eq_neg1": Zc_nonedges_neg2,
            "dual_min_poly_Zc_Zcm18_eq_0": Zc_poly_ok,
            "dual_psd_eigenvalues": {"0": 21, "9": 6},
            "complementary_slackness_XcZc_eq_0": comp_slack_c_ok,
            "all_exact_checks_passed": (
                tr_Xc == 1 and obj_Xc == 3 and Xc_edges_zero and Xc_nonneg
                and Xc_poly_ok and Zc_diag_all_4 and Zc_nonedges_neg2 and Zc_poly_ok and comp_slack_c_ok
            ),
        },
    }


def solve_theta_sdp(A: np.ndarray, solver: str, *, schrijver: bool = False) -> dict[str, Any]:
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    edges = np.argwhere(np.triu(A, k=1) == 1)
    c_psd = X >> 0
    c_tr = cp.trace(X) == 1
    constraints = [c_psd, c_tr]
    c_edges = None
    if len(edges) > 0:
        c_edges = X[edges[:, 0], edges[:, 1]] == 0
        constraints.append(c_edges)
    if schrijver:
        constraints.append(X >= 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    kwargs: dict[str, Any] = {"solver": solver}
    if solver == "SCS":
        kwargs.update({"eps": 1e-10, "max_iters": 50000})
    prob.solve(**kwargs)

    X_val = np.asarray(X.value, dtype=float)
    X_val = 0.5 * (X_val + X_val.T)
    min_primal_eig = float(np.min(np.linalg.eigvalsh(X_val)))
    tr_res = abs(float(np.trace(X_val)) - 1.0)
    edge_res = float(np.max(np.abs(X_val[edges[:, 0], edges[:, 1]]))) if len(edges) > 0 else 0.0
    max_eq_res = max(tr_res, edge_res)

    # Extract and independently verify dual certificate (min t s.t. tI + Y - J >= 0, Y supported on edges)
    S_dual = np.asarray(c_psd.dual_value, dtype=float)
    S_dual = 0.5 * (S_dual + S_dual.T)
    min_dual_eig = float(np.min(np.linalg.eigvalsh(S_dual)))
    t_dual = float(c_tr.dual_value)
    dual_val = t_dual

    # Independently solve the explicit dual SDP for cross-verification
    t_var = cp.Variable()
    y_var = cp.Variable(len(edges))
    if len(edges) > 0:
        Z_expr = t_var * np.eye(n) - np.ones((n, n))
        for k_idx, (i, j) in enumerate(edges):
            E = np.zeros((n, n))
            E[i, j] = 1.0
            E[j, i] = 1.0
            Z_expr = Z_expr + y_var[k_idx] * E
    else:
        Z_expr = t_var * np.eye(n) - np.ones((n, n))
    dual_constraints = [Z_expr >> 0] if not schrijver else [Z_expr >= 0]
    if schrijver:
        W_var = cp.Variable((n, n), symmetric=True)
        dual_constraints = [W_var >> 0, Z_expr - W_var >= 0]
    dprob = cp.Problem(cp.Minimize(t_var), dual_constraints)
    dprob.solve(**kwargs)
    explicit_dual_val = float(dprob.value)
    Z_val = np.asarray(Z_expr.value, dtype=float)
    Z_val = 0.5 * (Z_val + Z_val.T)
    if schrijver:
        W_val = np.asarray(W_var.value, dtype=float)
        W_val = 0.5 * (W_val + W_val.T)
        explicit_dual_min_eig = float(np.min(np.linalg.eigvalsh(W_val)))
        explicit_nonneg_min = float(np.min(Z_val - W_val))
    else:
        explicit_dual_min_eig = float(np.min(np.linalg.eigvalsh(Z_val)))
        explicit_nonneg_min = 0.0

    primal_val = float(prob.value)
    duality_gap = abs(primal_val - explicit_dual_val)
    min_dual_eig_report = min(min_dual_eig, explicit_dual_min_eig)
    status_norm = str(prob.status).lower()

    receipt = {
        "solver": solver,
        "status": "optimal" if status_norm == "optimal" else status_norm,
        "primal_value": primal_val,
        "dual_value_from_primal_dual": dual_val,
        "dual_value_explicit": explicit_dual_val,
        "min_primal_eig": min_primal_eig,
        "min_dual_eig": min_dual_eig_report,
        "min_dual_eig_from_primal": min_dual_eig,
        "min_dual_eig_explicit": explicit_dual_min_eig,
        "min_primal_entry": float(np.min(X_val)),
        "min_dual_nonneg_slack": explicit_nonneg_min,
        "max_eq_residual": max_eq_res,
        "trace_residual": tr_res,
        "max_edge_residual": edge_res,
        "duality_gap": duality_gap,
        "dual_status": str(dprob.status).lower(),
        "passes_gate_v8_receipt_thresholds": (
            solver == "CLARABEL"
            and status_norm == "optimal"
            and min_dual_eig_report >= -1e-9
            and 0.0 <= max_eq_res <= 1e-8
            and 0.0 <= duality_gap <= 1e-7
        ),
    }
    return receipt


# ---------------------------------------------------------------------------
# 5. Diagonal independent set in G_27 x Schlafli & small-cycle comparison
# ---------------------------------------------------------------------------

def strong_product_diagonal_check(A: np.ndarray) -> dict[str, Any]:
    n = A.shape[0]
    I = np.eye(n, dtype=np.int64)
    Abar = 1 - I - A
    # Diagonal vertices (i, i) for i=0..26 in G_27 x Schlafli:
    # adjacent iff (i==j or A[i,j]==1) and (i==j or Abar[i,j]==1) and i!=j
    conflicts = 0
    for i in range(n):
        for j in range(i + 1, n):
            adj_g = (A[i, j] == 1)
            adj_c = (Abar[i, j] == 1)
            if adj_g and adj_c:
                conflicts += 1
    return {
        "product_vertices": n * n,
        "diagonal_set_size": n,
        "diagonal_conflicts": conflicts,
        "diagonal_is_independent_set": conflicts == 0,
        "theta_G27_upper": 7,
        "theta_Schlafli_exact": 3,
        "product_of_thetas_upper": 21,
        "strict_supermultiplicativity_gap": 27 - 21,
        "forced_submultiplicative_complement_lb": str(Fraction(27, 7)),
        "forced_submultiplicative_complement_lb_float": 27.0 / 7.0,
    }


def build_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=np.int64)
    for i in range(q):
        A[i, (i + 1) % q] = 1
        A[i, (i - 1) % q] = 1
    return A


def haemers_vs_vartheta_controls() -> dict[str, Any]:
    """Compare I - A rank, exact vartheta (verified via CLARABEL), and Bucket 16 H_f on C_5, C_7, Cbar_7."""
    rows: dict[str, Any] = {}
    vartheta_exact_map = {
        "C5": math.sqrt(5.0),
        "C7": 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0)),
        "Cbar7": 1.0 + 1.0 / math.cos(math.pi / 7.0),
    }
    hf_map = {
        "C5": ("5/2", 2.5),
        "C7": ("7/2", 3.5),
        "Cbar7": ("7/3", 7.0 / 3.0),
    }
    for name, A in [
        ("C5", build_cycle(5)),
        ("C7", build_cycle(7)),
        ("Cbar7", 1 - np.eye(7, dtype=np.int64) - build_cycle(7)),
    ]:
        n = A.shape[0]
        I = np.eye(n, dtype=np.int64)
        sdp = solve_theta_sdp(A, "CLARABEL", schrijver=False)
        v_exact = vartheta_exact_map[name]
        assert abs(sdp["primal_value"] - v_exact) < 1e-6, (name, sdp["primal_value"], v_exact)
        r_ImA, _, _ = exact_rref_fraction(I - A)
        r_IpA, _, _ = exact_rref_fraction(I + A)
        hf_str, hf_val = hf_map[name]
        rows[name] = {
            "n": n,
            "vartheta_exact": v_exact,
            "vartheta_clarabel": sdp["primal_value"],
            "clarabel_receipt_ok": sdp["passes_gate_v8_receipt_thresholds"],
            "rank_Q_I_minus_A": r_ImA,
            "rank_Q_I_plus_A": r_IpA,
            "fractional_haemers_exact_bucket16": hf_str,
            "fractional_haemers_float_bucket16": hf_val,
        }
    return rows


def main() -> int:
    labels, verts, A = build_g27()
    n = A.shape[0]
    I = np.eye(n, dtype=np.int64)
    Abar = 1 - I - A

    srg_g27 = verify_srg(A, 27, 10, 1, 5)
    srg_schlafli = verify_srg(Abar, 27, 16, 10, 8)
    assert srg_g27["ok"], srg_g27
    assert srg_schlafli["ok"], srg_schlafli

    # Exact Bron-Kerbosch enumeration of all maximal independent sets and cliques
    adj_masks = [sum((1 << j) for j in range(n) if A[i, j] == 1) for i in range(n)]
    non_adj_masks = [((1 << n) - 1) ^ (adj_masks[i] | (1 << i)) for i in range(n)]

    ind_hist, max_ind_sets, alpha_bk = bron_kerbosch_all_maximal(non_adj_masks)
    cliq_hist, max_cliques, omega_bk = bron_kerbosch_all_maximal(adj_masks)
    assert alpha_bk == 6
    assert omega_bk == 3
    for s in max_ind_sets:
        ok, c = verify_independent_set(A, s)
        assert ok and c == 0
    for cl in max_cliques:
        ok, c = verify_clique(A, cl)
        assert ok and c == 0

    canonical_sixer = list(range(6))
    sixer_ok, sixer_conf = verify_independent_set(A, canonical_sixer)
    assert sixer_ok and sixer_conf == 0

    nbhd_proof = analyze_neighborhood_proof(A)
    milp_check = milp_alpha_g27(A, max_cliques)
    assert milp_check["milp_alpha_value"] == 6
    assert milp_check["milp_witness_verified"]
    assert milp_check["clique_cover_number"] == 9
    assert milp_check["clique_cover_verified"]

    haemers = verify_haemers_witness(A, labels)
    assert haemers["proved_rank_7_over_all_fields_all_char"]

    exact_kkt = verify_exact_theta_kkt(A)
    assert exact_kkt["G27"]["all_exact_checks_passed"]
    assert exact_kkt["Schlafli_complement"]["all_exact_checks_passed"]

    clarabel_g27 = solve_theta_sdp(A, "CLARABEL", schrijver=False)
    scs_g27 = solve_theta_sdp(A, "SCS", schrijver=False)
    clarabel_schlafli = solve_theta_sdp(Abar, "CLARABEL", schrijver=False)
    scs_schlafli = solve_theta_sdp(Abar, "SCS", schrijver=False)
    clarabel_schrijver_g27 = solve_theta_sdp(A, "CLARABEL", schrijver=True)

    assert clarabel_g27["passes_gate_v8_receipt_thresholds"], clarabel_g27
    assert clarabel_schlafli["passes_gate_v8_receipt_thresholds"], clarabel_schlafli
    assert clarabel_schrijver_g27["passes_gate_v8_receipt_thresholds"], clarabel_schrijver_g27

    supermult = strong_product_diagonal_check(A)
    assert supermult["diagonal_is_independent_set"]

    # Check SRG analytic formula
    eigs_g27 = np.linalg.eigvalsh(A.astype(float))
    lam_min = float(np.min(eigs_g27))
    vartheta_analytic = n * (-lam_min) / (10.0 - lam_min)
    assert abs(vartheta_analytic - 9.0) < 1e-12

    out = {
        "bundle_id": "r2_p4_w22_haemers_g27_positive_control",
        "graph": {
            "name": "Haemers G_27 (complement of Schlafli graph; 27 lines on a smooth cubic surface)",
            "vertex_labels": labels,
            "srg_G27": srg_g27,
            "srg_Schlafli_complement": srg_schlafli,
            "adjacency_G27": A.tolist(),
        },
        "independence_and_clique_numbers": {
            "alpha_G27_exact": alpha_bk,
            "independent_set_of_size_7_exists": False,
            "answer_to_size_7_question": (
                "No independent set of size 7 exists in G_27. Exact alpha(G_27) = 6 "
                "(proved analytically via Petersen/Hoffman, exhaustively via Bron-Kerbosch, "
                "and independently via HiGHS MILP). The number 7 is the Haemers rank upper "
                "bound Theta(G_27) <= 7, not an independent set size."
            ),
            "canonical_max_independent_set_size_6": {
                "indices": canonical_sixer,
                "labels": [labels[i] for i in canonical_sixer],
                "verified_zero_conflict": sixer_ok,
                "conflicts": sixer_conf,
            },
            "max_independent_set_count": len(max_ind_sets),
            "all_maximal_independent_set_histogram": {str(k): v for k, v in sorted(ind_hist.items())},
            "all_72_sixers_indices": max_ind_sets,
            "omega_G27_exact": omega_bk,
            "alpha_Schlafli_exact": omega_bk,
            "max_clique_count_tritangent_planes": len(max_cliques),
            "all_maximal_clique_histogram": {str(k): v for k, v in sorted(cliq_hist.items())},
            "neighborhood_hoffman_proof": nbhd_proof,
            "milp_and_clique_cover_verification": milp_check,
        },
        "haemers_rank_7_witness": haemers,
        "lovasz_vartheta_exact_kkt": exact_kkt,
        "lovasz_vartheta_sdp_receipts": {
            "G27_CLARABEL": clarabel_g27,
            "G27_SCS": scs_g27,
            "G27_dual_solver_abs_diff": abs(clarabel_g27["primal_value"] - scs_g27["primal_value"]),
            "Schlafli_CLARABEL": clarabel_schlafli,
            "Schlafli_SCS": scs_schlafli,
            "Schlafli_dual_solver_abs_diff": abs(clarabel_schlafli["primal_value"] - scs_schlafli["primal_value"]),
            "G27_Schrijver_vartheta_prime_CLARABEL": clarabel_schrijver_g27,
            "G27_vartheta_analytic_from_eigs": vartheta_analytic,
        },
        "sandwich_summary": {
            "alpha_G27": 6,
            "haemers_upper_bound_G27": 7,
            "lovasz_vartheta_G27": 9,
            "schrijver_vartheta_prime_G27": 9,
            "fractional_clique_cover_G27": 9,
            "clique_cover_G27": 9,
            "haemers_beats_vartheta_gap": 9 - 7,
            "alpha_Schlafli": 3,
            "theta_Schlafli": 3,
            "vartheta_Schlafli": 3,
        },
        "complement_sacrifice_and_supermultiplicativity": supermult,
        "small_cycle_comparison_diagnostic": haemers_vs_vartheta_controls(),
        "gate_v8_solver_receipt_pass": (
            clarabel_g27["passes_gate_v8_receipt_thresholds"]
            and clarabel_schlafli["passes_gate_v8_receipt_thresholds"]
            and clarabel_schrijver_g27["passes_gate_v8_receipt_thresholds"]
        ),
    }

    print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
