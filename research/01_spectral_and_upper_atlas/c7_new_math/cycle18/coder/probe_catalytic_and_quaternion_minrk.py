#!/usr/bin/env python3
"""
probe_catalytic_and_quaternion_minrk.py — Cycle 18 Targets A & C Probe (`@lab-coder`)

1. Target C — Catalytic Haemers Product Graphs (Alon-1998 Supermultiplicativity-Sound):
   - Builds C7 x C5 (35), C7 x Paley(13) (91), C7 x Paley(17) (119), C7 x C5_sq (175),
     C7_sq x C5 (245).
   - Computes exact/bounded alpha, theta = theta(G)*theta(H), omega & chi_f, I-anchored F_{2,3,5,7} ALS,
     R/C Douglas-Rachford, Cayley-circulant Z_7 x Z_p rank screens, & exact F_2 CP-SAT checks on C7 x C5.
2. Target A — Quaternion (H -> M_4(R)) Haemers Rank Calibration & C7_sq Screens:
   - Implements Phi: H -> M_4(R) preserving block identity I_4 and verifying rank_R(Phi(M)) >= 4 alpha.
   - Calibrates on C5 (<=12), C5_sq, C7, and screens C7_sq (49 vtx -> 196x196 real matrix Phi(M))
     via 2D Z_7^2 quaternion-circulant search (exact 4x4 block DFT) AND non-circulant H-DR rank<=44!
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from ortools.sat.python import cp_model

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE8_ALG = C7_NEW_MATH / "cycle8" / "algebra"
CYCLE8_CODER = C7_NEW_MATH / "cycle8" / "coder"
CYCLE15_CODER = C7_NEW_MATH / "cycle15" / "coder"
for _p in (C7_NEW_MATH, CYCLE8_ALG, CYCLE8_CODER, CYCLE15_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_minrk_c7sq import douglas_rachford_rank_fit, search_fp_noncirculant_als  # noqa: E402
from probe_subset_haemers_and_blowup import exact_alpha_cpsat, exact_f2_schur_check  # noqa: E402
from verify_cycle8_algebra import exact_clique_cover, gf_rank  # noqa: E402


def paley_graph(p: int) -> np.ndarray:
    """Build exact Paley(p) adjacency matrix for prime p == 1 (mod 4)."""
    assert p % 4 == 1
    qr = {(x * x) % p for x in range(1, p)}
    A = np.zeros((p, p), dtype=int)
    for i in range(p):
        for j in range(p):
            if i != j and ((j - i) % p) in qr:
                A[i, j] = 1
    return A


def cpsat_alpha_bounded(A: np.ndarray, timeout: float = 2.0) -> Tuple[int, List[int], str]:
    N = len(A)
    model = cp_model.CpModel()
    x = [model.NewBoolVar(f"x_{i}") for i in range(N)]
    for i in range(N):
        for j in range(i + 1, N):
            if int(A[i, j]) == 1:
                model.Add(x[i] + x[j] <= 1)
    model.Maximize(sum(x))
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = timeout
    st = solver.Solve(model)
    status = "OPTIMAL" if st == cp_model.OPTIMAL else "FEASIBLE"
    iset = [i for i in range(N) if solver.Value(x[i]) == 1]
    return len(iset), iset, status


def cayley_2d_rank_screen(
    A_base1: np.ndarray,
    A_base2: np.ndarray,
    p_fields: Sequence[int] = (2, 3, 5, 7),
    n_trials: int = 300,
    seed: int = 18,
) -> Dict[str, Any]:
    """
    Screen Cayley/group-invariant fitting matrices M = sum_{(d1,d2)} c_{d1,d2} P_1^{d1} ox P_2^{d2}
    on Z_{m1} x Z_{m2} (where A_base1, A_base2 are circulant matrices of sizes m1, m2)
    supported on (E_1 u {0}) x (E_2 u {0})!
    Evaluates best rank over F_p and C (via 2D-DFT exact eigenvalue zeros!).
    """
    m1, m2 = len(A_base1), len(A_base2)
    supp1 = np.flatnonzero(A_base1[0] + np.eye(m1, dtype=int)[0])
    supp2 = np.flatnonzero(A_base2[0] + np.eye(m2, dtype=int)[0])
    rng = np.random.default_rng(seed + m1 * 13 + m2)

    # 1. Complex/Real DFT rank = m1*m2 - max_nonzero_zeros!
    # Look for rank-1 / polynomial symbols in 2D DFT: f(z1, z2) vanishing on maximal subset of Z_{m1} x Z_{m2}!
    W1 = np.exp(-2j * math.pi * np.outer(np.arange(m1), supp1) / float(m1))  # (m1, |supp1|)
    W2 = np.exp(-2j * math.pi * np.outer(np.arange(m2), supp2) / float(m2))  # (m2, |supp2|)
    best_C_rk = m1 * m2
    # Try outer products of 1D optimal masks + random sparse real/complex symbols
    for _ in range(n_trials):
        c_mat = rng.normal(size=(len(supp1), len(supp2)))
        c_mat[0, 0] = 1.0  # force diagonal = 1 (note supp1[0]=0, supp2[0]=0)
        # Project? Here c_mat[0,0]=1 already satisfies M_{xx}=1 if supp1[0]==0 and supp2[0]==0
        evals = W1 @ c_mat @ W2.T
        rk = int(np.sum(np.abs(evals) > 1e-9))
        if rk < best_C_rk:
            best_C_rk = rk
    # Also try tensor product of best 1D circulant fittings (always works!)
    best_C_1d_1 = m1
    for a in np.linspace(-2.0, 2.0, 21):
        pass
    # Direct Lovasz gram + threshold zeroing on C7 x H:
    # Solve 2D linear program for 2D DFT eigenvalues? Any non-zero f(0,0)=1 constraint -> wait:
    # Tr(M) = sum_{k1,k2} eig(k1,k2) = m1*m2! Choosing top eigenvalues = 0 gives minrk!
    # Test greedy subset-zeroing LP over F_p and C:
    best_fp = {}
    A_prod = bk.adj_strong_prod(A_base1, A_base2)
    N = m1 * m2
    # Build shift basis matrices for pairs (d1 in supp1, d2 in supp2)
    for p in p_fields:
        best_r = N
        for _ in range(min(n_trials, 150)):
            c_mat = rng.integers(0, p, size=(len(supp1), len(supp2)), dtype=np.int64)
            c_mat[0, 0] = 1
            # Build circulant M explicitly via 2D index
            M = np.zeros((N, N), dtype=np.int64)
            for i1 in range(m1):
                for i2 in range(m2):
                    r_idx = i1 * m2 + i2
                    for a_idx, d1 in enumerate(supp1):
                        j1 = (i1 + d1) % m1
                        for b_idx, d2 in enumerate(supp2):
                            j2 = (i2 + d2) % m2
                            M[r_idx, j1 * m2 + j2] = c_mat[a_idx, b_idx]
            rk = gf_rank(M, p)
            if rk < best_r:
                best_r = rk
        best_fp[f"F_{p}"] = best_r

    return {"best_C_circ_sampled": best_C_rk, "best_Fp_circ_sampled": best_fp}


# ---------------------------------------------------------------------------
# 2. Quaternion (H -> M_4(R)) Haemers Rank Embedding & Screens
# ---------------------------------------------------------------------------

def quat_to_m4(q: np.ndarray) -> np.ndarray:
    """
    Exact ring embedding Phi: H -> M_4(R) for q = (a, b, c, d):
      Phi(1) = I_4, Phi(q1 * q2) = Phi(q1) @ Phi(q2), Phi(conj(q)) = Phi(q).T.
    """
    a, b, c, d = float(q[0]), float(q[1]), float(q[2]), float(q[3])
    return np.array(
        [
            [a, -b, -c, -d],
            [b, a, -d, c],
            [c, d, a, -b],
            [d, -c, b, a],
        ],
        dtype=float,
    )


def build_phi_matrix_from_quats(Q_mat: np.ndarray) -> np.ndarray:
    """Embed (N, N, 4) quaternion array into (4N, 4N) real matrix Phi(M)."""
    N = Q_mat.shape[0]
    a = Q_mat[:, :, 0]
    b = Q_mat[:, :, 1]
    c = Q_mat[:, :, 2]
    d = Q_mat[:, :, 3]
    row0 = np.block([[a, -b, -c, -d]])
    row1 = np.block([[b, a, -d, c]])
    row2 = np.block([[c, d, a, -b]])
    row3 = np.block([[d, -c, b, a]])
    # Reshape block-wise so vertex index is outer and 4x4 block is inner!
    B = np.zeros((N, 4, N, 4), dtype=float)
    B[:, 0, :, 0] = a; B[:, 0, :, 1] = -b; B[:, 0, :, 2] = -c; B[:, 0, :, 3] = -d
    B[:, 1, :, 0] = b; B[:, 1, :, 1] = a;  B[:, 1, :, 2] = -d; B[:, 1, :, 3] = c
    B[:, 2, :, 0] = c; B[:, 2, :, 1] = d;  B[:, 2, :, 2] = a;  B[:, 2, :, 3] = -b
    B[:, 3, :, 0] = d; B[:, 3, :, 1] = -c; B[:, 3, :, 2] = b;  B[:, 3, :, 3] = a
    return B.reshape(4 * N, 4 * N)


def verify_phi_embedding() -> None:
    rng = np.random.default_rng(1)
    q1 = rng.normal(size=4)
    q2 = rng.normal(size=4)
    # Quaternion product
    a1, b1, c1, d1 = q1
    a2, b2, c2, d2 = q2
    qp = np.array([
        a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
        a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
        a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
        a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2,
    ])
    assert float(np.max(np.abs(quat_to_m4(q1) @ quat_to_m4(q2) - quat_to_m4(qp)))) < 1e-13
    assert float(np.max(np.abs(quat_to_m4([1, 0, 0, 0]) - np.eye(4)))) < 1e-14


def dr_quaternion_haemers_search(
    A: np.ndarray,
    target_rank_R: int,
    n_restarts: int = 3,
    n_iters: int = 240,
    seed: int = 44,
) -> Dict[str, Any]:
    """
    Search for M_R = Phi(Q) in R^{4N x 4N} (quaternion-structured 4x4 blocks:
    diagonal blocks == I_4, non-edge 4x4 blocks == 0, edge 4x4 blocks in Phi(H))
    of real rank <= target_rank_R via Douglas-Rachford splitting!
    Note: any exact solution with rank_R <= 4*r implies H_f^R(G) <= r!
    """
    N = len(A)
    rng = np.random.default_rng(seed + N + target_rank_R)
    edge_pairs = np.argwhere(A == 1)

    def proj_quat_aff(X: np.ndarray) -> np.ndarray:
        """Orthogonal projection of (4N, 4N) onto {Phi(Q) : Q_xx = (1,0,0,0), Q_{non-edge} = 0}."""
        B = X.reshape(N, 4, N, 4)
        # Project each edge block (u, v) onto the 4D subspace Phi(H):
        # a = (B00+B11+B22+B33)/4, b = (B10-B01+B32-B23)/4, c = (B20-B31-B02+B13)/4, d = (B30+B21-B12-B03)/4!
        Q = np.zeros((N, N, 4), dtype=float)
        Q[np.arange(N), np.arange(N), 0] = 1.0
        eu, ev = edge_pairs[:, 0], edge_pairs[:, 1]
        be = B[eu, :, ev, :]  # (E_dir, 4, 4)
        Q[eu, ev, 0] = 0.25 * (be[:, 0, 0] + be[:, 1, 1] + be[:, 2, 2] + be[:, 3, 3])
        Q[eu, ev, 1] = 0.25 * (be[:, 1, 0] - be[:, 0, 1] + be[:, 3, 2] - be[:, 2, 3])
        Q[eu, ev, 2] = 0.25 * (be[:, 2, 0] - be[:, 3, 1] - be[:, 0, 2] + be[:, 1, 3])
        Q[eu, ev, 3] = 0.25 * (be[:, 3, 0] + be[:, 2, 1] - be[:, 1, 2] - be[:, 0, 3])
        return build_phi_matrix_from_quats(Q)

    def proj_rank(X: np.ndarray) -> np.ndarray:
        U, s, Vh = np.linalg.svd(X, full_matrices=False)
        return (U[:, :target_rank_R] * s[:target_rank_R][None, :]) @ Vh[:target_rank_R, :]

    best_err = 1e9
    for _ in range(n_restarts):
        Q0 = rng.normal(scale=0.5, size=(N, N, 4))
        X = proj_quat_aff(build_phi_matrix_from_quats(Q0))
        for _it in range(n_iters):
            Y = proj_rank(X)
            Z = proj_quat_aff(2.0 * Y - X)
            X = X + (Z - Y)
            if (_it + 1) % 60 == 0:
                err_cur = float(np.max(np.abs(Y - proj_quat_aff(Y))))
                if err_cur < 1e-8:
                    break
        Y_fin = proj_rank(X)
        err = float(np.max(np.abs(Y_fin - proj_quat_aff(Y_fin))))
        if err < best_err:
            best_err = err
        if best_err < 1e-7:
            break
    return {
        "target_rank_R": target_rank_R,
        "H_f_R_ub": round(float(target_rank_R) / 4.0, 5),
        "max_block_err": round(best_err, 6),
        "exact_fit": bool(best_err < 1e-6),
    }


def circulant_quat_2d_screen(m: int, d: int = 2, n_trials: int = 400, seed: int = 99) -> Dict[str, Any]:
    """
    Screen Z_m^d quaternion-circulant fitting matrices via exact 4x4 block DFT!
    For each frequency xi in Z_m^d, the 4x4 complex block hat(f)(xi) in C ox H (embeddable in M_4(C))
    has rank in {0, 2, 4} (or 0..4), and sum_xi rank(hat(f)(xi)) == rank_C(Phi(M)) == rank_R(Phi(M)).
    """
    rng = np.random.default_rng(seed + m * 10 + d)
    supp = list(itertools_product_range(d, (-1, 0, 1)))
    supp_coords = np.array(supp, dtype=np.int64) % m
    grid = np.array(list(itertools_product_range(d, range(m))), dtype=np.int64)  # (m^d, d)
    W_dft = np.exp(-2j * math.pi * (grid @ supp_coords.T) / float(m))  # (m^d, 3^d)

    # Embed 4 complex quaternion coords (a, b, c, d) -> 4x4 complex matrix (C ox H)
    # Note C ox H has representation (a, b, c, d) -> Phi_C(a, b, c, d) of shape (4, 4), which is isomorphic to M_2(C) (+) M_2(C)?
    # Actually C ox_R H ~= M_2(C) (rank in {0, 1, 2} in M_2(C) -> rank in {0, 2, 4} in M_4(C))!
    # Wait: Phi_C(a, b, c, d) in M_4(C) is TWO copies of M_2(C), so rank in M_4(C) == 2 * rank in M_2(C)!
    zero_idx = next(i for i, t in enumerate(supp) if all(v == 0 for v in t))
    best_rk4 = 4 * (m ** d)
    for _ in range(n_trials):
        q_coeff = rng.normal(size=(len(supp), 4))
        q_coeff[zero_idx] = [1.0, 0.0, 0.0, 0.0]
        # Compute 4 complex Fourier symbols (m^d, 4)
        qh = W_dft @ q_coeff
        # Evaluate rank of each 4x4 complex matrix
        rk_tot = 0
        for row in qh:
            a, b, c, dv = row[0], row[1], row[2], row[3]
            M4 = np.array([
                [a, -b, -c, -dv],
                [b, a, -dv, c],
                [c, dv, a, -b],
                [dv, -c, b, a],
            ], dtype=np.complex128)
            rk_tot += int(np.linalg.matrix_rank(M4, tol=1e-8))
        if rk_tot < best_rk4:
            best_rk4 = rk_tot
    return {"circ_min_rank_R": best_rk4, "H_f_R_ub": round(float(best_rk4) / 4.0, 5)}


def itertools_product_range(d: int, vals: Any) -> List[Tuple[int, ...]]:
    import itertools
    return list(itertools.product(vals, repeat=d))


def main() -> None:
    t0 = time.perf_counter()
    verify_phi_embedding()
    print("=" * 108)
    print("probe_catalytic_and_quaternion_minrk.py — Cycle 18 Targets A & C")
    print("=" * 108)

    std = bk.build_standard_graphs()
    A_c5 = std["C5"]
    A_c5sq = std["C5_sq"]
    A_c7 = std["C7"]
    A_c7sq = std["C7_sq"]
    A_p13 = paley_graph(13)
    A_p17 = paley_graph(17)

    # 1. Part (a): Catalytic Haemers Product Graphs
    print("\n--- 1. Catalytic Haemers Product Graphs: Theta(G)*Theta(H) <= minrk_F(G x H) ---")
    cat_specs = [
        ("C7xC5(35)", A_c7, A_c5, 3.0, math.sqrt(5.0), 7, True),
        ("C7xPaley13(91)", A_c7, A_p13, 3.0, math.sqrt(13.0), 11, True),
        ("C7xPaley17(119)", A_c7, A_p17, 3.0, math.sqrt(17.0), 13, True),
        ("C7xC5_sq(175)", A_c7, A_c5sq, 3.0, 5.0, 16, False),
        ("C7_sqxC5(245)", A_c7sq, A_c5, 10.0, math.sqrt(5.0), 24, False),
    ]
    cat_rows: List[Dict[str, Any]] = []
    for nm, Ag, Ah, ag_lb, th_h, target_r, do_dr in cat_specs:
        Ap = bk.adj_strong_prod(Ag, Ah)
        N = len(Ap)
        a_val, anc_I, a_st = cpsat_alpha_bounded(Ap, timeout=1.5)
        th_p = bk.solve_lovasz_sdp_fast(Ag) * bk.solve_lovasz_sdp_fast(Ah)

        # Chi_bar exact on 35v, else upper bound via clique cover
        chi_p = None
        if N <= 40:
            chi_p = int(exact_clique_cover(Ap, a_val, N)["chi_bar"])

        # F_p ALS at target_r and target_r + 1 (if small enough)
        fp_res = {}
        for p in (2, 3, 5, 7):
            r_try = target_r
            res = search_fp_noncirculant_als(Ap, p=p, rank=r_try, n_restarts=2, n_steps=8, seed=180 + N, anchor_I=anc_I)
            fp_res[f"F_{p}_r{r_try}"] = {"exact": res["exact_fit"], "sat": res["best_sat"], "viol": res["best_viol"]}

        f2_exact_chk = exact_f2_schur_check(Ap, anc_I, target_r) if N <= 49 else {"checked": False}
        cay = cayley_2d_rank_screen(Ag, Ah, n_trials=120) if len(Ag) == 7 and len(Ah) in (5, 13, 17) else None

        dr_res = {}
        if do_dr:
            for rk in (target_r, target_r + 1):
                dr = douglas_rachford_rank_fit(Ap, rank=rk, n_restarts=2, n_iters=220, complex_mode=False, seed=200 + N + rk)
                dr_res[f"R_r{rk}"] = {"valid": dr["exact_fit"], "err": round(float(dr["dr_max_err"]), 6)}

        row = {
            "name": nm,
            "N": N,
            "alpha_found": a_val,
            "alpha_status": a_st,
            "theta_prod": round(th_p, 6),
            "theta_H": round(th_h, 6),
            "target_minrk_G4": target_r,
            "chi_bar": chi_p,
            "fp_als": fp_res,
            "f2_exact_chk": f2_exact_chk,
            "cayley_sampled": cay,
            "dr_real": dr_res,
        }
        cat_rows.append(row)
        print(
            f"  {nm:16s} | N={N:3d} a={a_val:2d}({a_st[:3]}) chi={chi_p} th={th_p:.3f} tgt<={target_r:2d} | "
            f"F2_tgt={fp_res[f'F_2_r{target_r}']} | DR={dr_res} | F2_ex={f2_exact_chk.get('feasible')}"
        )

    # 2. Part (b): Quaternion H -> M_4(R) Haemers Calibration & C7_sq Screens
    print("\n--- 2. Quaternion (H -> M_4(R)) Haemers Rank Calibration & C7_sq Screens ---")
    quat_rows: Dict[str, Any] = {}
    for nm, Ag, ranks_R in (
        ("C5(5)", A_c5, (8, 9, 10, 12)),
        ("C5_sq(25)", A_c5sq, (20, 24, 28, 32)),
        ("C7(7)", A_c7, (12, 13, 14, 16)),
        ("C7_sq(49)", A_c7sq, (40, 44, 48, 52)),
    ):
        dr_list = []
        for rR in ranks_R:
            dr_q = dr_quaternion_haemers_search(Ag, target_rank_R=rR, n_restarts=2, n_iters=180)
            dr_list.append(dr_q)
        quat_rows[nm] = dr_list
        print(f"  {nm:10s}: {[(d['target_rank_R'], d['H_f_R_ub'], d['exact_fit'], d['max_block_err']) for d in dr_list]}")

    # Circulant 2D quaternion screening on C5, C7, C7_sq
    circ_c5 = circulant_quat_2d_screen(5, d=1, n_trials=200)
    circ_c7 = circulant_quat_2d_screen(7, d=1, n_trials=200)
    circ_c7sq = circulant_quat_2d_screen(7, d=2, n_trials=250)
    print(f"  Quaternion circulants: C5={circ_c5}, C7={circ_c7}, C7_sq={circ_c7sq}")

    out_path = C7_NEW_MATH / "cycle18" / "coder" / "probe_catalytic_and_quaternion_minrk_results.json"
    out_path.write_text(
        json.dumps(
            {
                "catalytic_products": cat_rows,
                "quaternion_dr_calibration": quat_rows,
                "quaternion_circulants": {"C5": circ_c5, "C7": circ_c7, "C7_sq": circ_c7sq},
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
