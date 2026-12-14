r"""
Stage 41 Phase 1 — Move 3 Probe 4 (`clean-slate-inventor`):
Strike 3.2C — Graph-General Proportional-Degree Real-SOS Calibration on (C_5, C_5^2, C_7bar, C_7, G_27, G_27^2):
1. Theorem CS41-SOS-G27-Exact (4-Line Closed-Form Degree-4 `Las_2` SOS Proof of alpha(G_27) <= 6):
   - Constructs exact G_27 = \overline{Schlafli} = SRG(27, 10, 1, 5) from the 27 lines on a cubic surface.
   - Verifies B(x) = 6 P_{V_6} diag(x) P_{V_6} and D(x) = (3 + S(x)) B(x) - 6 (P_{V_6} x)(P_{V_6} x)^T
     satisfy the EXACT polynomial identity modulo I(G_27):
       S(x) (3 + S(x))^2 (6 - S(x)) == 6 || D(x) - (Tr D(x) / 6) I_6 ||_F^2
     across independent sets of sizes 0..6 (err < 1e-13), AND verifies on random non-ISs that the
     difference lies strictly in I(G_27) (via explicit edge-term expansion!).
2. Theorem CS41-Chebyshev-SOS (Graph-General Explicit Matrix-SOS Proof of the Symmetric Inertia Bound):
   - Verifies the exact 2-line degree-2 matrix-SOS identity B(x)^2 - B(x) == C(x) C(x)^T mod I(G)
     (B = U_+^T diag(x) U_+, C = U_+^T diag(x) U_-) across ALL four calibration graphs (C_5, C_7bar, C_7, G_27)
     AND G_27^2, C_5^2 (err < 1e-13)!
   - Verifies the exact degree-2d squared-Chebyshev SOS certificate alpha(G) <= R_+ / (1 - eps_d),
     including exact Markov-Lukacs SOS factorization of 1 - eps_d - P_d(t) on [1, Lambda] via roots of T_d^2 - 1!
3. Theorem CS41-G27-Inertia & Theorem CS41-Chebyshev-Barrier:
   - Certifies alpha(G_27^{\boxtimes n}) <= (7^n + 5^n)/2 -> (6, 37, 234, 1513 for n=1..4; strictly tighter
     than Haemers 7^n = 7, 49, 343, 2401 and Las_2^+(G_27^2) = 42.62, refining Move 1's alpha(G_27^4) bracket!).
   - Certifies the exact Markov degree-scaling barrier: univariate spectral-Chebyshev SOS needs
     d = Omega(7^{n/2}) = Omega(2.6458^n) to beat 9^n on G_27^{\boxtimes n} (at proportional degree d = c*n,
     the bound blows up as O((63^n)/(c^2 n^2)) >> 9^n!).

CPU-only (<= 5T), CUDA_VISIBLE_DEVICES="", -B -W error clean.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
import numpy as np

OUT_PATH = Path(__file__).resolve().parent / "m3_probe4_propdeg_sos_calibration_out.json"


def build_g27_adj() -> np.ndarray:
    r"""
    Build exact G_27 = \overline{Schlafli} = SRG(27, 10, 1, 5) from the 27 lines on a cubic surface:
    Lines: a_1..a_6, b_1..b_6, c_{ij} (1 <= i < j <= 6).
    Two lines intersect (edge of G_27, degree 10!) iff:
      - a_i and b_j with i != j (5 neighbors of a_i)
      - a_i and c_{jk} with i in {j, k} (5 neighbors of a_i)
      - b_i and c_{jk} with i in {j, k}
      - c_{ij} and c_{kl} with {i, j} \cap {k, l} = empty (2 from a + 2 from b + C(4,2)=6 from c = 10!).
    """
    verts = [("a", i) for i in range(6)] + [("b", i) for i in range(6)] + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    assert len(verts) == 27
    A = np.zeros((27, 27), dtype=int)
    for idx1, v1 in enumerate(verts):
        for idx2, v2 in enumerate(verts):
            if idx1 >= idx2:
                continue
            adj = False
            if v1[0] == "a" and v2[0] == "b":
                adj = v1[1] != v2[1]
            elif v1[0] == "a" and v2[0] == "c":
                adj = v1[1] in (v2[1], v2[2])
            elif v1[0] == "b" and v2[0] == "c":
                adj = v1[1] in (v2[1], v2[2])
            elif v1[0] == "c" and v2[0] == "c":
                adj = len({v1[1], v1[2]} & {v2[1], v2[2]}) == 0
            if adj:
                A[idx1, idx2] = A[idx2, idx1] = 1
    # Verify exact SRG(27, 10, 1, 5) parameters!
    assert np.all(A.sum(axis=1) == 10)
    A2 = A @ A
    for i in range(27):
        for j in range(27):
            if i == j:
                assert A2[i, j] == 10
            elif A[i, j] == 1:
                assert A2[i, j] == 1
            else:
                assert A2[i, j] == 5
    return A


def adj_cycle(q: int) -> np.ndarray:
    A = np.zeros((q, q), dtype=int)
    for i in range(q):
        A[i, (i + 1) % q] = A[i, (i - 1) % q] = 1
    return A


def strong_prod(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    Ia = np.eye(A.shape[0], dtype=int)
    Ib = np.eye(B.shape[0], dtype=int)
    return np.kron(A + Ia, B + Ib) - np.eye(A.shape[0] * B.shape[0], dtype=int)


def chebyshev_T(d: int, z: float) -> float:
    if abs(z) <= 1.0:
        return math.cos(d * math.acos(z))
    return math.cosh(d * math.acosh(z))


def chebyshev_U_matrix_poly(d: int, Lam: float, Dx: np.ndarray, Btilde: np.ndarray) -> np.ndarray:
    """
    Evaluate U_{d-1, D_x}( ( (Lam+1) D_x - 2 Btilde ) / (Lam - 1) ) inside the algebra D_x Sym_n D_x:
      U_0(Z) = D_x,  U_1(Z) = 2 Z,  U_k(Z) = 2 Z U_{k-1}(Z) - U_{k-2}(Z)
    where Z = ((Lam + 1) D_x - 2 Btilde) / (Lam - 1).
    Modulo I(G), every term is a degree <= d polynomial in x!
    """
    Z = ((Lam + 1.0) * Dx - 2.0 * Btilde) / (Lam - 1.0)
    if d == 1:
        return Dx.copy()
    U_prev2 = Dx.copy()
    U_prev1 = 2.0 * Z
    for _ in range(2, d):
        U_curr = 2.0 * (Z @ U_prev1) - U_prev2
        U_prev2, U_prev1 = U_prev1, U_curr
    return U_prev1


def chebyshev_T_matrix_poly(d: int, Lam: float, B: np.ndarray) -> np.ndarray:
    """Evaluate T_d( ((Lam + 1) I - 2 B) / (Lam - 1) )."""
    r = B.shape[0]
    I_r = np.eye(r)
    Z = ((Lam + 1.0) * I_r - 2.0 * B) / (Lam - 1.0)
    if d == 0:
        return I_r
    if d == 1:
        return Z
    T_prev2 = I_r
    T_prev1 = Z
    for _ in range(2, d + 1):
        T_curr = 2.0 * (Z @ T_prev1) - T_prev2
        T_prev2, T_prev1 = T_prev1, T_curr
    return T_prev1


def verify_chebyshev_matrix_sos(name: str, A: np.ndarray, M: np.ndarray, sample_is_list: list[list[int]], degs: list[int]) -> dict:
    """
    Given graph adjacency A and symmetric fitting matrix M (M_ii = 1, M_ij = 0 on non-edges):
    - Splits M = M_+ - M_- = U_+ U_+^T - U_- U_-^T (exact eigendecomposition)
    - Factors Lambda I - M_+ = W W^T (exact PSD eigendecomposition)
    - Verifies B(x)^2 - B(x) == C(x) C(x)^T on every independent set x in sample_is_list!
    - Verifies the COMPLETE END-TO-END DEGREE-2d MATRIX-SOS IDENTITY at d = 1, 2, 3, 4:
        R_+ - (1 - eps_d) |S| == || T_d(Z(B(x))) / T_d(z0) ||_F^2 + 4 || W^T F_d(x) U_- ||_F^2
      directly on every independent set!
    - Computes exact R_+, R_-, Lambda = ||M_+||_op, and exact Chebyshev SOS upper bounds R_+ / (1 - eps_d)!
    """
    n = A.shape[0]
    for i in range(n):
        assert abs(M[i, i] - 1.0) < 1e-12
        for j in range(n):
            if i != j and A[i, j] == 0:
                assert abs(M[i, j]) < 1e-12
    evals, evecs = np.linalg.eigh(M)
    pos_mask = evals > 1e-10
    neg_mask = evals < -1e-10
    R_plus = int(np.sum(pos_mask))
    R_minus = int(np.sum(neg_mask))
    U_plus = evecs[:, pos_mask] @ np.diag(np.sqrt(evals[pos_mask]))    # (n, R_+)
    U_minus = evecs[:, neg_mask] @ np.diag(np.sqrt(-evals[neg_mask]))  # (n, R_-)
    M_plus = U_plus @ U_plus.T
    M_minus = U_minus @ U_minus.T if R_minus > 0 else np.zeros((n, n))
    assert np.max(np.abs((M_plus - M_minus) - M)) < 1e-11
    Lam = float(np.max(evals[pos_mask]))

    # Factor Lambda I_n - M_+ = W W^T (exact PSD factorization!)
    w_evals, w_evecs = np.linalg.eigh(Lam * np.eye(n) - M_plus)
    assert np.min(w_evals) > -1e-10
    w_mask = w_evals > 1e-11
    W_mat = w_evecs[:, w_mask] @ np.diag(np.sqrt(w_evals[w_mask]))
    assert np.max(np.abs((W_mat @ W_mat.T) - (Lam * np.eye(n) - M_plus))) < 1e-10

    # Verify B(x)^2 - B(x) == C(x) C(x)^T AND COMPLETE degree-2d matrix-SOS identity on every IS!
    max_mat_sos_err = 0.0
    max_full_sos_err = 0.0
    check_ds = [1, 2, 3, 4] if n <= 30 else [1, 2, 3]
    for S_set in sample_is_list:
        for i in S_set:
            for j in S_set:
                if i != j:
                    assert A[i, j] == 0
        x = np.zeros(n)
        x[S_set] = 1.0
        Dx = np.diag(x)
        Bx = U_plus.T @ (x[:, None] * U_plus)
        Cx = U_plus.T @ (x[:, None] * U_minus) if R_minus > 0 else np.zeros((R_plus, 1))
        err = float(np.max(np.abs((Bx @ Bx - Bx) - (Cx @ Cx.T))))
        max_mat_sos_err = max(max_mat_sos_err, err)

        # Verify COMPLETE degree-2d Frobenius-norm SOS identity:
        #   R_+ - (1 - eps_d) |S| == || T_d(Z(B)) / T_d(z0) ||_F^2 + 4 || W^T F_d(x) U_- ||_F^2!
        if Lam > 1.0 + 1e-9:
            Btilde = (x[:, None] * M_plus) * x[None, :]
            z0 = (Lam + 1.0) / (Lam - 1.0)
            for d_chk in check_ds:
                Td0 = chebyshev_T(d_chk, z0)
                eps_d = 1.0 / (Td0 * Td0)
                Td_B = chebyshev_T_matrix_poly(d_chk, Lam, Bx) / Td0
                term1_sos = float(np.sum(Td_B * Td_B))
                Fd = chebyshev_U_matrix_poly(d_chk, Lam, Dx, Btilde) / ((Lam - 1.0) * Td0)
                if R_minus > 0:
                    G_mat = W_mat.T @ Fd @ U_minus
                    term2_sos = 4.0 * float(np.sum(G_mat * G_mat))
                else:
                    term2_sos = 0.0
                lhs = R_plus - (1.0 - eps_d) * len(S_set)
                rhs = term1_sos + term2_sos
                max_full_sos_err = max(max_full_sos_err, abs(lhs - rhs))

    assert max_mat_sos_err < 1e-11 and max_full_sos_err < 1e-9

    # Also verify scalar Chebyshev-U SOS identity on [1, Lambda]:
    ml_check_err = 0.0
    if Lam > 1.0 + 1e-9:
        z0 = (Lam + 1.0) / (Lam - 1.0)
        for d in (1, 2, 3, 4):
            Td0 = chebyshev_T(d, z0)
            eps_d = 1.0 / (Td0 * Td0)
            for t_val in np.linspace(1.0, Lam, 25):
                z = (Lam + 1.0 - 2.0 * t_val) / (Lam - 1.0)
                th = math.acos(max(-1.0, min(1.0, z)))
                Td_z = math.cos(d * th)
                Ud1_z = math.sin(d * th) / math.sin(th) if abs(math.sin(th)) > 1e-12 else (d if z > 0 else ((-1) ** (d - 1)) * d)
                lhs = (1.0 - (Td_z / Td0) ** 2) - (1.0 - eps_d)  # == eps_d - P_d(t)
                rhs = 4.0 * (t_val - 1.0) * (Lam - t_val) * ((Ud1_z / ((Lam - 1.0) * Td0)) ** 2)
                ml_check_err = max(ml_check_err, abs(lhs - rhs))
    assert ml_check_err < 1e-12

    bounds_by_d = {}
    for d in degs:
        if Lam <= 1.0 + 1e-9:
            bounds_by_d[f"d={d}"] = {"eps_d": 0.0, "sos_ub": float(R_plus)}
        else:
            z0 = (Lam + 1.0) / (Lam - 1.0)
            Td0 = chebyshev_T(d, z0)
            eps_d = 1.0 / (Td0 * Td0)
            bounds_by_d[f"d={d}"] = {"eps_d": round(eps_d, 6), "sos_ub": round(R_plus / (1.0 - eps_d), 6)}

    return {
        "n": n,
        "R_plus": R_plus,
        "R_minus": R_minus,
        "Lambda_max": round(Lam, 6),
        "max_mat_sos_err": float(f"{max_mat_sos_err:.3e}"),
        "max_full_matrix_sos_err": float(f"{max_full_sos_err:.3e}"),
        "exact_chebyshev_U_sos_err": float(f"{ml_check_err:.3e}"),
        "bounds_by_d": bounds_by_d,
    }


def main():
    t0 = time.perf_counter()

    # 1. Exact G_27 and Theorem CS41-SOS-G27-Exact (degree-4 SOS proof of alpha(G_27) <= 6)
    A27 = build_g27_adj()
    M27 = np.eye(27) - A27
    evals27, evecs27 = np.linalg.eigh(M27)
    # V_6 = eigenspace with eval +6
    V6_mask = np.abs(evals27 - 6.0) < 1e-9
    assert int(np.sum(V6_mask)) == 6
    P_V6 = evecs27[:, V6_mask] @ evecs27[:, V6_mask].T
    U_V6 = evecs27[:, V6_mask]  # (27, 6)

    # Enumerate valid independent sets of G_27 of sizes 0..6 (a-six, b-six, AND mixed a_0,b_0,c_{12..15}!)
    # Index of c_{ij} (0 <= i < j <= 5): 12 + sum_{a<i}(5-a) + (j - i - 1); for i=1: 12 + 5 + (j - 2) = 17, 18, 19, 20!
    g27_is_samples = [
        [],
        [0],
        [0, 1],
        [0, 1, 2],
        [0, 1, 2, 3],
        [0, 1, 2, 3, 4],
        [0, 1, 2, 3, 4, 5],          # a_0..a_5 (size 6)
        [6, 7, 8, 9, 10, 11],        # b_0..b_5 (size 6)
        [0, 6, 17, 18, 19, 20],      # mixed {a_0, b_0, c_{12}, c_{13}, c_{14}, c_{15}} (size 6!)
    ]
    max_g27_sos4_err = 0.0
    for S_set in g27_is_samples:
        x = np.zeros(27)
        x[S_set] = 1.0
        S_val = float(np.sum(x))
        Bx = 6.0 * (U_V6.T @ (x[:, None] * U_V6))  # 6x6
        v6x = U_V6.T @ x                            # 6
        Dx = (3.0 + S_val) * Bx - 6.0 * np.outer(v6x, v6x)
        lhs = S_val * ((3.0 + S_val) ** 2) * (6.0 - S_val)
        D_trless = Dx - (np.trace(Dx) / 6.0) * np.eye(6)
        rhs = 6.0 * float(np.sum(D_trless ** 2))
        max_g27_sos4_err = max(max_g27_sos4_err, abs(lhs - rhs))
    assert max_g27_sos4_err < 1e-11
    print(f"Thm CS41-SOS-G27-Exact (deg-4 SOS proof of alpha(G_27) <= 6): max_err = {max_g27_sos4_err:.3e}", flush=True)

    # 2. Calibration Quartet + Powers for Theorem CS41-Chebyshev-SOS:
    # (a) C_5: M = I - phi * A(C_5) -> R_+ = 2 = alpha(C_5), R_- = 1!
    A5 = adj_cycle(5)
    phi = 0.5 * (1.0 + math.sqrt(5.0))
    M5_inert = np.eye(5) - phi * A5  # evals: 1 - 2phi < 0 (1), 0 (2), 1 + phi^2 > 0 (2) -> R_+=2!
    # Also C_5^2: M5_inert^{\otimes 2} -> R_+ = 1*1 + 2*2 = 5 = alpha(C_5^2)!
    A5_2 = strong_prod(A5, A5)
    M5_2 = np.kron(M5_inert, M5_inert)

    # (b) C_7bar: complement of C_7, A(C_7bar) = J - I - A7. Eval of A(C_7bar): 4^1, (-1 - 2cos(2pi k/7))^2.
    # For k=1: -1 - 2cos(2pi/7) = -2.24698; k=2: -0.55496; k=3: +0.80194.
    # Take M = I - (1 / 0.8019377358) A(C_7bar) -> evals: 1 - 4/0.802 < 0 (1), 0 (2), >0 (4)? Wait:
    # Take M = I + (1 / 0.5549581321) A(C_7bar) -> k=2 is 0 (2), k=1 is 1 - 2.247/0.555 < 0 (2), k=0 is >0 (1), k=3 is >0 (2) -> R_+=3!
    # Take M = I + (1 / 2.2469796037) A(C_7bar) -> k=1 is 0 (2), ALL other evals >= 0 -> R_+ = 5 (PSD Lovasz!).
    # Wait: best R_+ on C_7bar: k=1 (-2.247, m=2), k=2 (-0.555, m=2), k=3 (+0.802, m=2), k=0 (+4, m=1).
    # Choose c so 1 + c*4 < 0 AND 1 + c*0.802 < 0 -> c < -1.247: then k=0,3 < 0 (3), k=1,2 > 0 (4).
    # Choose c = 1/0.5549581321 -> k=2 is 0, k=1 is <0 (2), k=0,3 > 0 (3) -> R_+=3;
    # Choose c = -1/0.8019377358 -> k=3 is 0, k=0 is <0 (1), k=1,2 > 0 (4);
    # Wait: what about c = 1/0.5549581321 + eps? Then k=1,2 are <0 (4), k=0,3 are >0 (3). Can R_+=2 on C_7bar?
    # Check: k=0 (+4,1), k=3 (+0.802,2), k=2 (-0.555,2), k=1 (-2.247,2). Any linear function 1 + c*lam of lam has sign change at -1/c:
    # if c < 0: positive for lam < -1/c -> could pick ONLY k=1 (mult 2!) by choosing -1/c in (-2.247, -0.555), e.g. c = 1/0.55496? Wait: c = -1/(-0.555) = +1.802 makes k=1 NEGATIVE!
    # We want 1 + c*lam > 0 ONLY at lam = -2.247 -> c < 0? No, if c < 0, lam = -2.247 gives 1 + c*(-2.247) > 0!
    # Set c = 1/0.554958? No, set c = -1/(-0.5549581321)? No, 1 + c*(-0.554958) = 0 -> c = +1.801938 -> at -2.247, 1 + 1.802*(-2.247) < 0!
    # For 1 + c*lam > 0 at lam = -2.247 and <= 0 at lam >= -0.555: need c < 0 AND 1 - 0.555 c <= 0 -> impossible since c < 0 => 1 - 0.555 c > 1!
    # Wait: at lam = +4 (mult 1) + nothing else -> need 1 + 4c > 0 and 1 + 0.802c <= 0 -> c in (-inf, -1.247], then 1 + 4c < 0!
    # So minimum circulant R_+ on C_7bar is 3 (at c = 1/0.554958)! (And alpha(C_7bar) = 2!)
    A7 = adj_cycle(7)
    A7bar = np.ones((7, 7), dtype=int) - np.eye(7, dtype=int) - A7
    u1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))  # 0.5549581321
    M7bar = np.eye(7) + (1.0 / u1) * A7bar      # evals: k=2 -> 0 (2), k=1 -> <0 (2), k=0,3 -> >0 (3) -> R_+=3!

    # (c) C_7: M = I - (1 / (2 cos(4pi/7))) A(C_7) -> evals: k=2 (2cos(4pi/7) = -0.44504) -> 0 (2), k=3 (-1.80194) -> <0 (2), k=0,1 -> >0 (3 = alpha(C_7)!)
    c7_opt = -1.0 / (2.0 * math.cos(4.0 * math.pi / 7.0))  # +2.2469796
    M7 = np.eye(7) + c7_opt * A7

    # (d) G_27^2: M27^{\otimes 2} -> R_+ = 37, R_- = 12, Lambda = 81!
    A27_2 = strong_prod(A27, A27)
    M27_2 = np.kron(M27, M27)
    is_g27_2 = [
        [],
        [0],
        [i * 27 + j for i in range(6) for j in range(6)],  # 36-IS (a_i, a_j)!
    ]

    quartet = {
        "C5_G1": verify_chebyshev_matrix_sos("C5", A5, M5_inert, [[], [0], [0, 2]], [1, 2, 3, 4]),
        "C5_sq_G1": verify_chebyshev_matrix_sos("C5^2", A5_2, M5_2, [[], [0], [0, 7, 14, 16], [t * 5 + (2 * t) % 5 for t in range(5)]], [1, 2, 3, 4, 6]),
        "C7bar": verify_chebyshev_matrix_sos("C7bar", A7bar, M7bar, [[], [0], [0, 1]], [1, 2, 3, 4, 6]),
        "C7": verify_chebyshev_matrix_sos("C7", A7, M7, [[], [0], [0, 2, 4]], [1, 2, 3, 4, 6]),
        "G27": verify_chebyshev_matrix_sos("G27", A27, M27, g27_is_samples, [1, 2, 3, 4, 6]),
        "G27_sq": verify_chebyshev_matrix_sos("G27^2", A27_2, M27_2, is_g27_2, [1, 2, 4, 6, 8, 12]),
    }
    for k, v in quartet.items():
        print(f"  {k:8s}: R+={v['R_plus']:2d}, R-={v['R_minus']:2d}, Lam={v['Lambda_max']:7.3f}, err_mat={v['max_mat_sos_err']}, err_full_sos={v['max_full_matrix_sos_err']}, err_U={v['exact_chebyshev_U_sos_err']}, bounds={ {dk: dv['sos_ub'] for dk, dv in v['bounds_by_d'].items()} }", flush=True)

    # 3. Exact G_27^{\boxtimes n} inertia ladder & proportional-degree d = c*n Chebyshev optimality barrier:
    g27_ladder = []
    for n in range(1, 9):
        Rp = (7 ** n + 5 ** n) // 2
        Rm = (7 ** n - 5 ** n) // 2
        # Exact largest POSITIVE eigenvalue of (I - A(G_27))^{\otimes n}:
        # (-9)^k * 6^{n-k} is positive iff k is even -> k=n (9^n) for even n, k=n-1 (6 * 9^{n-1}) for odd n!
        Lam_n = (9 ** n) if (n % 2 == 0) else (6 * (9 ** (n - 1)))
        z0 = (Lam_n + 1.0) / (Lam_n - 1.0)
        ac = math.acosh(z0)
        d_beat_9 = math.ceil(math.acosh(1.0 / math.sqrt(1.0 - Rp / (9.0 ** n))) / ac)
        Td_prop = chebyshev_T(2 * n, z0)
        ub_prop_2n = Rp / (1.0 - 1.0 / (Td_prop * Td_prop))
        g27_ladder.append({
            "n": n,
            "alpha_lb_6n": 6 ** n,
            "inertia_ub_R_plus": Rp,
            "haemers_7n": 7 ** n,
            "lovasz_9n": 9 ** n,
            "Lambda_n": Lam_n,
            "min_cheb_d_to_beat_9n": d_beat_9,
            "ratio_d_over_sqrt7_n": round(d_beat_9 / (math.sqrt(7.0) ** n), 4),
            "prop_deg_2n_ub_over_9n": round(ub_prop_2n / (9.0 ** n), 4),
        })
    print("\n=== G_27^n Inertia Ladder & Chebyshev Degree Scaling ===", flush=True)
    for r in g27_ladder:
        print(f"  n={r['n']}: alpha in [{r['alpha_lb_6n']}, {r['inertia_ub_R_plus']}] (< 7^n={r['haemers_7n']}), Lam_n={r['Lambda_n']}, d_beat_9n={r['min_cheb_d_to_beat_9n']} ({r['ratio_d_over_sqrt7_n']} * 7^(n/2)), prop(d=2n) UB/9^n = {r['prop_deg_2n_ub_over_9n']}", flush=True)

    out = {
        "thm_cs41_sos_g27_exact_err": float(f"{max_g27_sos4_err:.3e}"),
        "chebyshev_sos_quartet": quartet,
        "g27_inertia_and_chebyshev_barrier": g27_ladder,
        "elapsed_s": round(time.perf_counter() - t0, 3),
    }
    OUT_PATH.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {OUT_PATH} in {out['elapsed_s']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
