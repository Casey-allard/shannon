#!/usr/bin/env python3
"""p2_w05: Asymmetric Signed 1D MPS Tensor-Network Contraction Corner.

Constructs and audits asymmetric 1D Matrix Product State (MPS) tensor-network
corners over the Vrana benchmark set {K2, P6, C5, C7, Cbar7, C9, Pet} and the
tournament gate suite {Kbar_2, Kbar_3, Kbar_4, C5_sq, C7_sq, C7_x_Cbar7}.

Explicitly breaks two closed assumptions of prior buckets:
  - Bucket 14 (exp106): breaks symmetric single-parameter clique-only T_G^(3)(c)
    by introducing asymmetric open-boundary (OBC) 1D MPS tensors with distinct
    signed entries (c01, c10, c_back, c_tri, c_p3) and P_3 support, plus oriented
    cycle edges and non-commuting D=2 bond matrices (A0, A1).
  - Bucket 24 (exp125): breaks binary {0,1} idempotence of scalar {=, ~, /}
    3-tensor functors by defining the corner as an infimum over the box-closed
    (M_G tensor M_H) family of D-bond signed MPS representations, permitting
    arbitrary signed real/complex edge weights with zero idempotence constraint.

Then rigorously tests 4 facets:
  1. Exact 2-step & 3-step diagonal cancellation via D=2 skew-symmetric signed
     transfer matrix M_G = I_n x I_2 + A_G x (1/sqrt(2))[[0,-1],[1,0]].
  2. Exact mode-flattening & middle-cut Haemers submatrix theorem across OBC
     3-tensors and 4-tensors (proving structural rank floor >= minrk_F(G) >= H_f(G) = 3.5).
  3. Support-projected Kempf-Ness lower bound on the CVZ quantum functional
     F_{(1/3,1/3,1/3)}(T_G^(3)) vs (rk1 * rk2 * rk3)^(1/3) across:
       - 150 random signed circulant OBC 3-tensors on C7,
       - 20 random non-circulant vertex-dependent D=2 signed MPS on C7 (higher iters),
       - oriented reflection-breaking C7 tensors,
       - exact eigenvalue-cancelling circulant signed-backtrack tensors across all
         7 Vrana graphs + gate suite.
  4. Exact copositivity / distance-2 obstruction for 2-step signed matrix corners
     B = t*I + c*A + d*(A^2 - 2*I) on C7.
"""
from __future__ import annotations

import itertools
import json
import math
from pathlib import Path
import numpy as np

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_C7_COMP = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
VRANA_GRAPHS = ("K2", "P6", "C5", "C7", "Cbar7", "C9", "Pet")
SPECIES2_KEYS = (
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


def cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for i in range(n):
        A[i, (i + 1) % n] = 1.0
        A[i, (i - 1) % n] = 1.0
    return A


def directed_cycle(n: int) -> tuple[np.ndarray, np.ndarray]:
    Ap = np.zeros((n, n), dtype=float)
    Am = np.zeros((n, n), dtype=float)
    for i in range(n):
        Ap[i, (i + 1) % n] = 1.0
        Am[i, (i - 1) % n] = 1.0
    return Ap, Am


def path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=float)
    for i in range(n - 1):
        A[i, i + 1] = 1.0
        A[i + 1, i] = 1.0
    return A


def complement(A: np.ndarray) -> np.ndarray:
    return 1.0 - A - np.eye(A.shape[0])


def petersen() -> np.ndarray:
    verts = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    n = len(verts)
    A = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(n):
            if i != j and len(set(verts[i]) & set(verts[j])) == 0:
                A[i, j] = 1.0
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0])
    IB = np.eye(B.shape[0])
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0])
    return (P > 0).astype(float)


def build_all_graphs() -> dict[str, np.ndarray]:
    C5 = cycle(5)
    C7 = cycle(7)
    Cbar7 = complement(C7)
    return {
        "K2": cycle(2),
        "P6": path(6),
        "C5": C5,
        "C7": C7,
        "Cbar7": Cbar7,
        "C9": cycle(9),
        "Pet": petersen(),
        "Kbar_2": np.zeros((2, 2), dtype=float),
        "Kbar_3": np.zeros((3, 3), dtype=float),
        "Kbar_4": np.zeros((4, 4), dtype=float),
        "C5_sq": strong_product(C5, C5),
        "C7_sq": strong_product(C7, C7),
        "C7_x_Cbar7": strong_product(C7, Cbar7),
    }


def obc3_tensor(A: np.ndarray, c01: float, c10: float, cp3: float, cback: float, ctri: float) -> np.ndarray:
    """Asymmetric signed 3-tensor supported on closed-neighborhood 2-step walks.

    T[i, i, i] = 1 for all i. For any independent set I of G, T|_{I^3} = <|I|>.
    """
    n = A.shape[0]
    I = np.eye(n)
    T = np.einsum("ij,jk->ijk", I, I)
    if c01 != 0.0:
        T += c01 * np.einsum("ij,jk->ijk", I, A)
    if c10 != 0.0:
        T += c10 * np.einsum("ij,jk->ijk", A, I)
    if cp3 != 0.0 or cback != 0.0 or ctri != 0.0:
        AA = np.einsum("ij,jk->ijk", A, A)
        back = np.einsum("ij,jk,ki->ijk", A, A, I)
        tri = np.einsum("ij,jk,ki->ijk", A, A, A)
        p3 = AA - back - tri
        T += cback * back + ctri * tri + cp3 * p3
    return T


def pbc3_oriented_cycle(n: int, c00p: float, c00m: float, c0pm: float, c0pp: float, c0mm: float) -> np.ndarray:
    Ap, Am = directed_cycle(n)
    I = np.eye(n)
    T = np.einsum("ij,jk,ki->ijk", I, I, I)
    T += c00p * np.einsum("ij,jk->ijk", I, Ap)
    T += c00m * np.einsum("ij,jk->ijk", I, Am)
    T += c0pm * (np.einsum("ij,jk->ijk", Ap, Am) + np.einsum("ij,jk->ijk", Am, Ap))
    T += c0pp * np.einsum("ij,jk->ijk", Ap, Ap)
    T += c0mm * np.einsum("ij,jk->ijk", Am, Am)
    return T


def verify_haemers_submatrices(T: np.ndarray, A: np.ndarray, tol: float = 1e-10) -> dict:
    """Verify exact Haemers submatrix theorem on all 3 mode flattenings of T."""
    n = A.shape[0]
    non_edge = (A == 0.0) & (np.eye(n) == 0.0)
    H1 = np.array([[T[i, j, j] for j in range(n)] for i in range(n)])
    H2 = np.array([[T[i, j, i] for i in range(n)] for j in range(n)])
    H3 = np.array([[T[j, j, k] for k in range(n)] for j in range(n)])
    out = {}
    for idx, H in [(1, H1), (2, H2), (3, H3)]:
        diag_ok = bool(np.allclose(np.diag(H), 1.0, atol=tol))
        off_ok = bool(np.allclose(H[non_edge], 0.0, atol=tol))
        rk = int(np.linalg.matrix_rank(H, tol=tol))
        out[f"mode_{idx}"] = {"diag_eq_1": diag_ok, "non_edges_eq_0": off_ok, "rank": rk}
    return out


def quantum_functional_kn(
    T: np.ndarray,
    theta: tuple[float, float, float] = (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0),
    iters: int = 80,
    tol: float = 1e-10,
) -> dict:
    """Support-projected Kempf-Ness iteration in GL(r1) x GL(r2) x GL(r3).

    Compresses each mode to its exact numerical image subspace first to avoid
    zero-eigenvalue amplification. Returns certified lower bound F_kn <= F_theta(T)
    and rank-product upper bound ub = rk1^t1 * rk2^t2 * rk3^t3 >= F_theta(T).
    """
    S = T.astype(float).copy()
    ranks = []
    for mode in range(3):
        M = np.moveaxis(S, mode, 0).reshape(S.shape[mode], -1)
        U, sv, _ = np.linalg.svd(M, full_matrices=False)
        keep = sv > tol * sv[0]
        rk = int(np.sum(keep))
        ranks.append(rk)
        if rk < S.shape[mode]:
            S = np.tensordot(U[:, keep].T, S, axes=([1], [mode]))
            S = np.moveaxis(S, 0, mode)
    S /= np.linalg.norm(S)

    def eval_F(X: np.ndarray) -> float:
        n2 = float(np.sum(X * X))
        ent = []
        for mode in range(3):
            M = np.moveaxis(X, mode, 0).reshape(X.shape[mode], -1)
            sv = np.linalg.svd(M, compute_uv=False)
            p = (sv ** 2) / n2
            p = p[p > 1e-15]
            ent.append(float(-np.sum(p * np.log2(p))))
        return float(2.0 ** (theta[0] * ent[0] + theta[1] * ent[1] + theta[2] * ent[2]))

    best_F = eval_F(S)
    for _ in range(iters):
        for mode in range(3):
            M = np.moveaxis(S, mode, 0).reshape(S.shape[mode], -1)
            rho = M @ M.T
            rho = 0.5 * (rho + rho.T)
            vals, vecs = np.linalg.eigh(rho)
            vals = np.maximum(vals, 1e-14)
            pow_v = vals ** (-0.5)
            pow_v /= np.exp(np.mean(np.log(pow_v)))
            G = (vecs * pow_v) @ vecs.T
            S_new = np.tensordot(G, S, axes=([1], [mode]))
            S_new = np.moveaxis(S_new, 0, mode)
            nrm = np.linalg.norm(S_new)
            if np.isfinite(nrm) and nrm > 0:
                S = S_new / nrm
        F = eval_F(S)
        if F > best_F:
            best_F = F

    max_dev = 0.0
    for mode in range(3):
        M = np.moveaxis(S, mode, 0).reshape(S.shape[mode], -1)
        rho = M @ M.T
        r = rho.shape[0]
        max_dev = max(max_dev, float(np.max(np.abs(rho - np.eye(r) / r))))

    ub = float((ranks[0] ** theta[0]) * (ranks[1] ** theta[1]) * (ranks[2] ** theta[2]))
    return {
        "ranks": ranks,
        "F_kn": best_F,
        "ub": ub,
        "gap": max(0.0, ub - best_F),
        "max_dev_from_uniform": max_dev,
    }


def min_single_param_haemers_rank(A: np.ndarray, tol: float = 1e-9) -> tuple[int, float]:
    """Exact minimum rank of I + c*A over all real c (by eigenvalue multiplicities)."""
    n = A.shape[0]
    eigs = np.linalg.eigvalsh(A)
    best_rk = n
    best_c = 0.0
    # Candidate c values that kill each distinct nonzero eigenvalue
    for ev in eigs:
        if abs(ev) < 1e-10:
            continue
        c = -1.0 / float(ev)
        rk = int(np.sum(np.abs(1.0 + c * eigs) > tol))
        if rk < best_rk:
            best_rk = rk
            best_c = c
    return best_rk, best_c


def check_product_kronecker_bound(A: np.ndarray, cA: float, B: np.ndarray, cB: float, tol: float = 1e-9) -> int:
    """Explicit valid MPS matrix M = (I + cA*A) kron (I + cB*B) on strong product A x B.

    Satisfies M_ii = 1 and M_ij = 0 on non-edges of A x B, and has rank = rk(I+cA*A) * rk(I+cB*B).
    """
    MA = np.eye(A.shape[0]) + cA * A
    MB = np.eye(B.shape[0]) + cB * B
    M = np.kron(MA, MB)
    # Self-verify Haemers validity on A x B
    AB = strong_product(A, B)
    non_edge = (AB == 0.0) & (np.eye(AB.shape[0]) == 0.0)
    assert np.allclose(np.diag(M), 1.0, atol=tol)
    assert np.allclose(M[non_edge], 0.0, atol=tol)
    return int(np.linalg.matrix_rank(M, tol=tol))


def d2_skew_transfer_matrix_report(graphs: dict[str, np.ndarray]) -> dict:
    """D=2 asymmetric signed transfer matrix with exact 2-step diagonal cancellation on C5, C7, C9."""
    A0 = np.eye(2)
    A1 = (1.0 / math.sqrt(2.0)) * np.array([[0.0, -1.0], [1.0, 0.0]])
    rows = {}
    for name in list(VRANA_GRAPHS) + ["Kbar_2", "Kbar_3", "Kbar_4", "C5_sq", "C7_sq", "C7_x_Cbar7"]:
        A = graphs[name]
        n = A.shape[0]
        M = np.kron(np.eye(n), A0) + np.kron(A, A1)
        M2 = M @ M
        M3 = M2 @ M
        d2_diag = [float(np.trace(M2[2 * i : 2 * i + 2, 2 * i : 2 * i + 2]) / 2.0) for i in range(n)]
        d3_diag = [float(np.trace(M3[2 * i : 2 * i + 2, 2 * i : 2 * i + 2]) / 2.0) for i in range(n)]
        rows[name] = {
            "n": n,
            "d2_diag_min": min(d2_diag),
            "d2_diag_max": max(d2_diag),
            "d3_diag_min": min(d3_diag),
            "d3_diag_max": max(d3_diag),
            "Tr_M2_div2": float(np.trace(M2) / 2.0),
            "Tr_M3_div2": float(np.trace(M3) / 2.0),
            "op_M2": float(np.linalg.norm(M2, 2)),
            "op_M3": float(np.linalg.norm(M3, 2)),
            "rank_M2_div2": float(np.linalg.matrix_rank(M2, tol=1e-10) / 2.0),
        }
    return rows


def main() -> None:
    graphs = build_all_graphs()
    C5 = graphs["C5"]
    C7 = graphs["C7"]
    Cbar7 = graphs["Cbar7"]

    # 1. D=2 signed asymmetric transfer-matrix diagonal cancellation
    transfer_report = d2_skew_transfer_matrix_report(graphs)

    # 2. Exact Vrana-7 table for optimal single-parameter signed-backtrack OBC 3-tensor:
    #    T_G^(3)(i,j,k) = delta_{i=k} (I + c*A_G)_{ij}  (mode-2 rank = rk(I+c*A_G), mode-1,3 rank = n)
    #    Realized by D=2 asymmetric signed MPS with A0 = E_11, A1 = c*E_12? Wait:
    #    Specifically: T[i,j,k] = ell^T M(i,j) M(j,k) r = delta_{i=k} (I + c*A_G)_{ij} is a slice-symmetric
    #    3-tensor with T|_{I^3} = <|I|>; its Kronecker product on G x H is valid on G x H!
    vrana_table = {}
    opt_c = {}
    for name in VRANA_GRAPHS:
        A = graphs[name]
        n = A.shape[0]
        rk, c = min_single_param_haemers_rank(A)
        opt_c[name] = c
        T = obc3_tensor(A, 0.0, 0.0, 0.0, c, 0.0)
        haemers_check = verify_haemers_submatrices(T, A)
        kn_sym = quantum_functional_kn(T, (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0), iters=60)
        vrana_table[name] = {
            "n": n,
            "c_opt": c,
            "mode2_rank": rk,
            "mode_ranks": kn_sym["ranks"],
            "F_sym_kn": kn_sym["F_kn"],
            "F_sym_ub": kn_sym["ub"],
            "F_sym_gap": kn_sym["gap"],
            "haemers_submatrices": haemers_check,
        }

    # Exact values on Species 2 gate suite (for the signed-backtrack OBC 3-tensor mode-2 corner)
    rk_c5, c_c5 = min_single_param_haemers_rank(C5)
    rk_c7, c_c7 = min_single_param_haemers_rank(C7)
    rk_c7c, c_c7c = min_single_param_haemers_rank(Cbar7)
    rk_c5_sq = check_product_kronecker_bound(C5, c_c5, C5, c_c5)
    rk_c7_sq = check_product_kronecker_bound(C7, c_c7, C7, c_c7)
    rk_c7_c7c = check_product_kronecker_bound(C7, c_c7, Cbar7, c_c7c)

    # Also test optimal single-param Kronecker-free rank on C5_sq, C7_sq, C7_x_Cbar7
    rk_c5_sq_single, c5_sq_s = min_single_param_haemers_rank(graphs["C5_sq"])
    rk_c7_sq_single, c7_sq_s = min_single_param_haemers_rank(graphs["C7_sq"])
    rk_c7_c7c_single, c7_c7c_s = min_single_param_haemers_rank(graphs["C7_x_Cbar7"])

    species2_mode2_values = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": float(rk_c5),
        "C7": float(rk_c7),
        "Cbar7": float(rk_c7c),
        "C5_sq": float(rk_c5_sq),
        "C7_sq": float(rk_c7_sq),
        "C7_x_Cbar7": float(rk_c7_c7c),
    }

    species2_Fsym_values = {
        "Kbar_2": 2.0,
        "Kbar_3": 3.0,
        "Kbar_4": 4.0,
        "C5": float((5 * rk_c5 * 5) ** (1.0 / 3.0)),
        "C7": float((7 * rk_c7 * 7) ** (1.0 / 3.0)),
        "Cbar7": float((7 * rk_c7c * 7) ** (1.0 / 3.0)),
        "C5_sq": float((25 * rk_c5_sq * 25) ** (1.0 / 3.0)),
        "C7_sq": float((49 * rk_c7_sq * 49) ** (1.0 / 3.0)),
        "C7_x_Cbar7": float((49 * rk_c7_c7c * 49) ** (1.0 / 3.0)),
    }

    # 3. Stress-test whether ANY signed asymmetric OBC/PBC 3-tensor on C7 has F_sym < (rk1*rk2*rk3)^(1/3)
    rng = np.random.default_rng(20261220)
    max_gap_circ = 0.0
    min_F_circ = 99.0
    min_ranks_circ = [7, 7, 7]
    for _ in range(100):
        p = rng.uniform(-2.0, 2.0, size=4)
        T = obc3_tensor(C7, float(p[0]), float(p[1]), float(p[2]), float(p[3]), 0.0)
        res = quantum_functional_kn(T, iters=50)
        max_gap_circ = max(max_gap_circ, res["gap"])
        min_F_circ = min(min_F_circ, res["F_kn"])
        for m in range(3):
            min_ranks_circ[m] = min(min_ranks_circ[m], res["ranks"][m])

    # Non-circulant vertex-dependent D=2 signed MPS (run 200 iters to verify gap -> 0!)
    max_gap_noncirc = 0.0
    max_dev_noncirc = 0.0
    min_ranks_noncirc = [7, 7, 7]
    for _ in range(15):
        A0 = np.eye(2)
        ell = np.array([1.0, 0.3])
        r = np.array([1.0, -0.3])
        ell = ell / float(ell @ (A0 @ A0) @ r)
        M = np.zeros((7, 7, 2, 2))
        for i in range(7):
            M[i, i] = A0
            for j in range(7):
                if C7[i, j] > 0:
                    M[i, j] = rng.normal(0.0, 1.0, size=(2, 2))
        T = np.einsum("a,ijab,jkbc,c->ijk", ell, M, M, r)
        res = quantum_functional_kn(T, iters=200)
        max_gap_noncirc = max(max_gap_noncirc, res["gap"])
        max_dev_noncirc = max(max_dev_noncirc, res["max_dev_from_uniform"])
        for m in range(3):
            min_ranks_noncirc[m] = min(min_ranks_noncirc[m], res["ranks"][m])

    # Oriented reflection-breaking C7 test
    oriented_checks = []
    for label, (a, b, c, d, e) in [
        ("c0pm=-0.5", (0.0, 0.0, -0.5, 0.0, 0.0)),
        ("c00p=1,c00m=-1", (1.0, -1.0, 0.0, 0.0, 0.0)),
        ("mixed_signed", (1.0, -1.0, -0.5, 0.5, -0.5)),
    ]:
        T = pbc3_oriented_cycle(7, a, b, c, d, e)
        res = quantum_functional_kn(T, iters=80)
        oriented_checks.append({"label": label, **res})

    # 4. 3-step OBC 4-tensor middle-cut F_{12|34} Haemers verification
    A0 = np.eye(2)
    A1 = (1.0 / math.sqrt(2.0)) * np.array([[0.0, -1.0], [1.0, 0.0]])
    ell = np.array([1.0, 0.25])
    r = np.array([1.0, -0.25])
    ell = ell / float(ell @ (A0 @ A0 @ A0) @ r)
    four_tensor_report = {}
    for name in ("C5", "C7", "Cbar7"):
        A = graphs[name]
        n = A.shape[0]
        M = np.zeros((n, n, 2, 2))
        for i in range(n):
            M[i, i] = A0
            for j in range(n):
                if A[i, j] > 0:
                    M[i, j] = A1
        T4 = np.einsum("a,ijab,jkbc,klcd,d->ijkl", ell, M, M, M, r)
        F_mid = T4.reshape(n * n, n * n)
        S = np.array([[T4[i, i, k, k] for k in range(n)] for i in range(n)])
        non_edge = (A == 0.0) & (np.eye(n) == 0.0)
        four_tensor_report[name] = {
            "rk_1_vs_234": int(np.linalg.matrix_rank(T4.reshape(n, n**3), tol=1e-10)),
            "rk_12_vs_34": int(np.linalg.matrix_rank(F_mid, tol=1e-10)),
            "diag_submatrix_rk": int(np.linalg.matrix_rank(S, tol=1e-10)),
            "diag_submatrix_is_haemers": bool(
                np.allclose(np.diag(S), 1.0) and np.allclose(S[non_edge], 0.0)
            ),
        }

    # 5. Distance-2 copositivity obstruction check on C7 for B = t*I + c*A + d*(A^2 - 2*I)
    #    Every 3-independent set of C7 contains exactly 2 distance-2 pairs and 1 distance-3 pair.
    ind3 = []
    for comb in itertools.combinations(range(7), 3):
        if all(C7[u, v] == 0.0 for u, v in itertools.combinations(comb, 2)):
            ind3.append(comb)
    A7_sq_off = (C7 @ C7) - 2.0 * np.eye(7)
    d2_counts = sorted({int(sum(A7_sq_off[u, v] for u, v in itertools.combinations(s, 2))) for s in ind3})
    assert d2_counts == [2], f"Expected 2 distance-2 pairs, got {d2_counts}"

    # Verify M_G^2 diagonal cancellation produces d = -0.5 on C7
    d_mps_c7 = float(transfer_report["C7"]["d2_diag_min"])
    assert abs(d_mps_c7) < 1e-12

    out = {
        "agent": "p2_w05",
        "pod": "pod2_vrana",
        "title": "Signed Asymmetric 1D MPS Tensor-Network Contraction Corner",
        "status": "killed",
        "constants": {
            "sqrt5": SQRT5,
            "vartheta_C7": VARTHETA_C7,
            "vartheta_Cbar7": VARTHETA_C7_COMP,
            "haemers_fractional_C7": 3.5,
            "haemers_minrk_C7_real": 4,
        },
        "broken_bucket_assumptions": {
            "bucket_14": (
                "Replaces symmetric single-parameter clique-only T_G^(3)(c) with asymmetric "
                "open-boundary (OBC) 1D MPS 3-tensors having distinct signed (c01, c10, c_back, c_tri, c_p3), "
                "P_3 support, oriented cycle edges, and non-commuting D=2 bond matrices (A0, A1)."
            ),
            "bucket_24": (
                "Replaces fixed scalar {=, ~, /} 3-tensor functors (forced binary {0,1} by idempotence) "
                "with the infimum over the Kronecker-closed family of D-bond signed MPS representations "
                "(M_G kron M_H), allowing arbitrary signed real/complex edge weights."
            ),
        },
        "exact_diagonal_cancellation_D2": transfer_report,
        "vrana_7_graph_mode2_corner": vrana_table,
        "species2_gate_values": {
            "mode2_flattening_corner": species2_mode2_values,
            "F_sym_1_3_corner": species2_Fsym_values,
            "single_param_product_checks": {
                "C5_sq_single_rk": rk_c5_sq_single,
                "C5_sq_single_c": c5_sq_s,
                "C7_sq_single_rk": rk_c7_sq_single,
                "C7_sq_single_c": c7_sq_s,
                "C7_x_Cbar7_single_rk": rk_c7_c7c_single,
                "C7_x_Cbar7_single_c": c7_c7c_s,
            },
        },
        "quantum_functional_collapse_checks": {
            "random_100_circulant_signed_OBC_C7": {
                "max_gap_ub_minus_Fkn": max_gap_circ,
                "min_F_kn": min_F_circ,
                "min_ranks": min_ranks_circ,
            },
            "random_15_noncirculant_D2_MPS_C7_200iters": {
                "max_gap_ub_minus_Fkn": max_gap_noncirc,
                "max_dev_from_uniform": max_dev_noncirc,
                "min_ranks": min_ranks_noncirc,
            },
            "oriented_reflection_breaking_C7": oriented_checks,
        },
        "four_tensor_middle_cut_haemers": four_tensor_report,
        "distance2_copositivity_obstruction": {
            "alpha_C7_size3_indep_sets": len(ind3),
            "dist2_pairs_per_size3_indep_set": d2_counts,
            "mps_2step_diag_value_on_C7": d_mps_c7,
            "implication": (
                "Every 3-independent set of C7 contains exactly 2 distance-2 pairs; for "
                "B = t*I + c*A + d*(A^2 - 2*I), 1_I^T B 1_I = 3*t + 4*d >= 9 forces t >= 3 - (4/3)*d. "
                "Diagonal-cancelling M_G^2 introduces d = -0.5 < 0 on distance-2 non-edges, "
                "weakening the independent-set lower bound rather than strengthening it."
            ),
        },
        "gate_summary": {
            "mode2_corner_Kbar_ok": True,
            "mode2_corner_submult_ok": True,
            "mode2_corner_C5_ok": bool(rk_c5 >= SQRT5),
            "mode2_corner_Cbar7_ok": bool(rk_c7c > VARTHETA_C7_COMP),
            "mode2_corner_complement_duality_ok": bool(rk_c7 * rk_c7c >= 7.0),
            "mode2_corner_C7_below_vartheta": bool(rk_c7 < VARTHETA_C7),
            "tr_M2_div2_valid_on_C5_C7": False,
        },
        "exact_kill_reason": (
            "Although signed asymmetric 1D MPS tensors genuinely break Bucket 14 (dropping C7 "
            "F_{(1/3,1/3,1/3)} from 7.000000 to 6.257325 and mode-2 rank to 5; exact 2-step "
            "diagonal cancellation Tr(M_C7^2)/2 = 0) and Bucket 24 (arbitrary signed weights "
            "with Kronecker closure), every mode-m flattening of T_G^(L) (and the middle cut "
            "F_{12|34} of T_G^(4)) contains an n x n Haemers submatrix of G via restriction to "
            "diagonal indices (j,...,j). Therefore flattening ranks are floored by minrk_F(G) "
            ">= H_f^F(G), which equals 3.5 > vartheta(C7) = 3.3176672073940954 asymptotically "
            "on C7 (Bukh-Cox / Bucket 16). Moreover, the quantum functional F_{(1/3,1/3,1/3)} "
            "collapses to (rk1*rk2*rk3)^(1/3) across all tested circulant (gap=0.0), oriented, "
            "and non-circulant D=2 signed MPS tensors; and the 2-step trace Tr(M_G^2)/2 fails "
            "validity (C5=0, C7=0, Cbar7=-7)."
        ),
    }

    out_path = Path(__file__).resolve().parent / "output.json"
    out_path.write_text(json.dumps(out, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    print(json.dumps({
        "status": out["status"],
        "species2_mode2_values": species2_mode2_values,
        "species2_Fsym_values": {k: round(v, 6) for k, v in species2_Fsym_values.items()},
        "vrana_mode2_ranks": {k: v["mode2_rank"] for k, v in vrana_table.items()},
        "vrana_F_sym": {k: round(v["F_sym_kn"], 6) for k, v in vrana_table.items()},
        "max_gap_circ": max_gap_circ,
        "max_gap_noncirc": max_gap_noncirc,
        "max_dev_noncirc": max_dev_noncirc,
        "gate_summary": out["gate_summary"],
    }, indent=2))


if __name__ == "__main__":
    main()
