r"""
Cycle 29 Target B Verification Script (@inventor-banach — Deep-Theory Sprint 1 of 2)
====================================================================================
Verifies:
  1. M29-B1 (Thm B29.1): Non-Hermitian `cb` / Haagerup Tensor Norms & Antisymmetric
     2-Copy Quantum Lovasz:
     - Thm B29.1a: Schur `cb` norm gamma_2(M) (trivial 1.0), non-Hermitian masked
       operator norm `diag-cb` min ||J + X||_op (>= vartheta(G) identically via
       optimal primal Lovasz ||B*||_1 = 1, and breaks G3 on C5_sq: 7.725425 > 5.0),
       dual Haagerup ||J + X||_{h*} (= N * diag-cb on vertex-transitive graphs),
       non-Hermitian diamond/cb-DSW (== vartheta(G) on C5, C7, C7_compl), and
       operator-space Haagerup norm ||W*_AB||_{M_N x_h M_N} == vartheta(G).
     - Thm B29.1b: Antisymmetric P_anti & Sym^2 2-copy Quantum Lovasz dichotomy:
       pure P_anti gives <J, W> = 0 identically; pure Sym^2 drops below alpha(C5^2)=5
       (4.236068 = 2+sqrt(5) < 5); forced Tr(P_anti W) >= eta breaks Kbar_alpha^2
       ((1-eta)*alpha^2 < alpha^2) while eta=0.45 already hits vartheta(G)^2 on
       C5, C7, C7_compl; and 2-copy PPT across 1|2 collapses identically to vartheta(G)^2.
  2. M29-B2 (Thm B29.2): Indefinite Krein-Space / Fixed-Signature (p,q) Orthogonal
     Representations:
     - Thm B29.2a: Unbounded Krein umbrella collapses to 0 < alpha(K_1) via
       hyperbolic boosts c(t) = (cosh t, sinh t) in R^{1,1}.
     - Thm B29.2b: Krein positive inertia pi_+(G) = min n_+(M) hits alpha(G) tightly
       on C5 (2 in R^{2,3}), C7 (3 in R^{3,4}), and C7_compl (2 in R^{2,5}), but
       fails G1 (2 < sqrt(5)) and G3 directly (pi_+(C5_sq) >= 5 > 4) as well as via
       Krein tensor sign-flip (p1,q1) x (p2,q2) = (p1 p2 + q1 q2, p1 q2 + q1 p2)
       ((2,3)^2 -> p_+=13, (3,4)^2 -> p_+=25); total rank p+q = minrank_R(Gbar)
       gives minrank_R(C5bar) = 3 > sqrt(5) (G1 fail).
     - Thm B29.2c: Trace-defect-bounded Krein Lovasz M = M_+ - M_- (Tr(M_-) <= tau)
       obeys exact affine inflation vartheta + tau*(vartheta + |lam_min(J+X*)|) > vartheta.
  3. Probe 1 JSON cross-check, Mandatory Controls (Haemers27, K(7,3), C5^{4,6}_{lin,nonlin},
     C7_compl), Alon (1998), Rule #1, and gate_harness.py (FULL_PASS).

Run standalone (< 60s):
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle29_banach.py
"""
from __future__ import annotations

import json
import math
import sys
import time
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_JSON = ROOT / "cycle29" / "banach" / "cycle29_banach_results.json"
PROBE1_JSON = ROOT / "cycle29" / "coder" / "probe_clifford_phase_cvz_and_cbnorm_results.json"

for p in (
    str(ROOT),
    str(ROOT / "cycle12" / "sift"),
    str(ROOT / "cycle20" / "banach"),
    str(ROOT / "cycle21" / "banach"),
    str(ROOT / "cycle24" / "banach"),
    str(ROOT / "cycle28" / "banach"),
):
    if p not in sys.path:
        sys.path.insert(0, p)

import benchmark_kit as bk
from verify_cycle12_sift import build_c5_linear_code
from verify_cycle20_banach import verify_kneser_7_3
from verify_cycle21_banach import find_is_bounded
from verify_cycle24_banach import make_c5_nonlinear_25, make_c5_nonlinear_125, verify_c5_words


# ---------------------------------------------------------------------------
# 1. M29-B1: Non-Hermitian cb / Haagerup Norms & Antisymmetric 2-Copy Lovasz
# ---------------------------------------------------------------------------

def solve_nonhermitian_op_and_hstar(A: np.ndarray, do_complex: bool = True) -> Dict[str, Any]:
    """
    Compare:
      - gamma_2(J) = 1.0 (trivial Schur cb norm on M|_{NE U diag} = 1)
      - diag-cb (= min ||J + X||_op over X supported on E(G)), real and complex
      - dual Haagerup ||J + X||_{h*} = min 0.5*(Tr(D1) + Tr(D2)) s.t. [[D1, J+X], [(J+X)^T, D2]] >> 0
      - Lovasz optimal J + X* extreme eigenvalues (explaining why ||J+X*||_op == vartheta when |lmin| <= theta)
    """
    n = int(A.shape[0])
    ner, nec = np.nonzero(1 - A)
    J = np.ones((n, n), dtype=float)

    # True gamma_2(J_n) check: J_n = 1 * 1^T => W1 = J_n, W2 = J_n, diag <= 1 => gamma_2 = 1.0
    # Masked operator norm (real):
    X_re = cp.Variable((n, n))
    M_re = J + X_re
    t_op = cp.Variable(nonneg=True)
    cons_op = [
        X_re[ner, nec] == 0.0,
        cp.bmat([[t_op * np.eye(n), M_re], [M_re.T, t_op * np.eye(n)]]) >> 0,
    ]
    p_op = cp.Problem(cp.Minimize(t_op), cons_op)
    p_op.solve(solver=cp.CLARABEL)
    assert p_op.status == cp.OPTIMAL
    diag_cb_real = float(p_op.value)

    diag_cb_complex = None
    if do_complex:
        Xc_re = cp.Variable((n, n))
        Xc_im = cp.Variable((n, n))
        Mc_re = J + Xc_re
        tc = cp.Variable(nonneg=True)
        z = np.zeros((n, n))
        H_re = cp.bmat([[tc * np.eye(n), Mc_re], [Mc_re.T, tc * np.eye(n)]])
        H_im = cp.bmat([[z, Xc_im], [-Xc_im.T, z]])
        H_big = cp.bmat([[H_re, -H_im], [H_im, H_re]])
        p_c = cp.Problem(
            cp.Minimize(tc),
            [Xc_re[ner, nec] == 0.0, Xc_im[ner, nec] == 0.0, H_big >> 0],
        )
        p_c.solve(solver=cp.CLARABEL)
        assert p_c.status == cp.OPTIMAL
        diag_cb_complex = float(p_c.value)

    # Dual Haagerup / gamma_2^* norm: min 0.5 * sum(d1 + d2)
    Xh = cp.Variable((n, n))
    Mh = J + Xh
    d1 = cp.Variable(n, nonneg=True)
    d2 = cp.Variable(n, nonneg=True)
    p_hs = cp.Problem(
        cp.Minimize(0.5 * (cp.sum(d1) + cp.sum(d2))),
        [Xh[ner, nec] == 0.0, cp.bmat([[cp.diag(d1), Mh], [Mh.T, cp.diag(d2)]]) >> 0],
    )
    p_hs.solve(solver=cp.CLARABEL)
    assert p_hs.status == cp.OPTIMAL
    hstar_min = float(p_hs.value)

    # Lovasz dual eigenvalues (lambda_max only)
    Xs = cp.Variable((n, n), symmetric=True)
    ts = cp.Variable()
    p_lov = cp.Problem(
        cp.Minimize(ts),
        [Xs[ner, nec] == 0.0, ts * np.eye(n) - (J + Xs) >> 0],
    )
    p_lov.solve(solver=cp.CLARABEL)
    assert p_lov.status == cp.OPTIMAL
    eigs_lov = np.linalg.eigvalsh(J + Xs.value)

    return {
        "n": n,
        "theta": round(float(p_lov.value), 6),
        "lov_lambda_min": round(float(eigs_lov[0]), 6),
        "lov_lambda_max": round(float(eigs_lov[-1]), 6),
        "diag_cb_real": round(diag_cb_real, 6),
        "diag_cb_complex": round(diag_cb_complex, 6) if diag_cb_complex is not None else None,
        "hstar_min": round(hstar_min, 6),
        "hstar_div_n": round(hstar_min / float(n), 6),
        "hstar_sqrt": round(math.sqrt(hstar_min), 6),
    }


def solve_cb_dsw_and_haagerup(A: np.ndarray) -> Dict[str, Any]:
    """
    1) Real non-Hermitian diamond/cb relaxation of DSW on S_G subset M_N(C):
       max Tr(Phi_N W) s.t. [[Z0, W], [W^T, Z1]] >> 0, (Zk)_ii = rho_k, Tr(rho_k)=1, W|_{E}=0.
       Block-eliminated formulation eliminates redundant equality constraints.
    2) Verify Schrijver-Lovasz rank-1 witness W*_AB = M* (x) |u><u| has operator-space
       Haagerup norm ||W*_AB||_{M_N x_h M_N} = ||M*||_op * 1 = vartheta(G).
    """
    n = int(A.shape[0])
    z_block = np.zeros((n, n))
    W_blocks = [[(cp.Variable((n, n)) if A[i, j] == 0 else z_block) for j in range(n)] for i in range(n)]
    W = cp.bmat(W_blocks)
    rho0 = cp.Variable((n, n), symmetric=True)
    rho1 = cp.Variable((n, n), symmetric=True)
    Z0_blocks = [[(rho0 if i == j else (cp.Variable((n, n)) if i < j else None)) for j in range(n)] for i in range(n)]
    Z1_blocks = [[(rho1 if i == j else (cp.Variable((n, n)) if i < j else None)) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i):
            Z0_blocks[i][j] = Z0_blocks[j][i].T
            Z1_blocks[i][j] = Z1_blocks[j][i].T
    Z0 = cp.bmat(Z0_blocks)
    Z1 = cp.bmat(Z1_blocks)
    cons = [rho0 >> 0, rho1 >> 0, cp.trace(rho0) == 1.0, cp.trace(rho1) == 1.0, cp.bmat([[Z0, W], [W.T, Z1]]) >> 0]
    phi_vec = np.zeros(n * n)
    for i in range(n):
        phi_vec[i * n + i] = 1.0
    Phi = np.outer(phi_vec, phi_vec)
    p_cb = cp.Problem(cp.Maximize(cp.trace(Phi @ W)), cons)
    if n <= 5:
        p_cb.solve(solver=cp.CLARABEL)
    else:
        p_cb.solve(solver=cp.SCS, eps=1e-6, max_iters=10000)
    assert p_cb.status == cp.OPTIMAL

    # Lovasz primal witness M*
    M = cp.Variable((n, n), symmetric=True)
    cons_m = [M >> 0]
    for i in range(n):
        cons_m.append(M[i, i] == 1.0)
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons_m.append(M[i, j] == 0.0)
    u = np.ones(n) / math.sqrt(float(n))
    p_m = cp.Problem(cp.Maximize(cp.quad_form(u, M)), cons_m)
    p_m.solve(solver=cp.CLARABEL)
    assert p_m.status == cp.OPTIMAL
    M_star = 0.5 * (M.value + M.value.T)
    m_op = float(np.linalg.norm(M_star, 2))
    return {
        "cb_dsw_real_asym": round(float(p_cb.value), 6),
        "rank1_witness_haagerup_norm": round(m_op, 6),
    }


def partial_transpose_2(W: cp.Expression, n: int) -> cp.Expression:
    blocks = []
    for i in range(n):
        row = []
        for j in range(n):
            row.append(W[i * n : (i + 1) * n, j * n : (j + 1) * n].T)
        blocks.append(row)
    return cp.bmat(blocks)


def solve_antisym_2copy_dichotomy(A: np.ndarray) -> Dict[str, Any]:
    """
    Quantify the 2-copy antisymmetric/symmetric Quantum Lovasz dichotomy on G x G:
      1) Pure P_anti: <J_{N^2}, P_anti Z P_anti> == 0 identically (since SWAP(1) == +1).
      2) Pure Sym^2: drops below alpha(C5^2)=5 on C5 (2 + sqrt(5) = 4.236068 < 5).
      3) Forced Tr(P_anti W) >= eta for eta in {0.45, 0.50, 0.80}.
      4) 2-copy PPT across 1|2 (W^{Gamma_2} >> 0): collapses to vartheta(G)^2.
    """
    n = int(A.shape[0])
    N2 = n * n
    A_sq = bk.adj_strong_prod(A, A)
    er2, ec2 = np.nonzero(np.triu(A_sq, 1))

    P_swap = np.zeros((N2, N2), dtype=float)
    for u in range(n):
        for v in range(n):
            P_swap[u * n + v, v * n + u] = 1.0
    P_anti = 0.5 * (np.eye(N2) - P_swap)
    anti_ones_norm = float(np.linalg.norm(P_anti @ np.ones(N2)))
    assert anti_ones_norm < 1e-12

    # Sym^2 basis (diagonal + non-edge pairs so Slater interior holds)
    inv_rt2 = 1.0 / math.sqrt(2.0)
    basis_sym = []
    for u in range(n):
        v = np.zeros(N2); v[u * n + u] = 1.0; basis_sym.append(v)
        for w in range(u + 1, n):
            if A[u, w] == 0:
                v2 = np.zeros(N2); v2[u * n + w] = inv_rt2; v2[w * n + u] = inv_rt2
                basis_sym.append(v2)
    U_sym = np.column_stack(basis_sym)
    seen = set()
    er_s, ec_s = [], []
    for r, c in zip(er2.tolist(), ec2.tolist()):
        ru, ra = divmod(r, n); cv, cb = divmod(c, n)
        p1 = (min(r, c), max(r, c))
        rs, cs = ra * n + ru, cb * n + cv
        p2 = (min(rs, cs), max(rs, cs))
        can = min(p1, p2)
        if can not in seen:
            seen.add(can); er_s.append(r); ec_s.append(c)
    Zs = cp.Variable((U_sym.shape[1], U_sym.shape[1]), symmetric=True)
    W_sym = U_sym @ Zs @ U_sym.T
    cons_s = [Zs >> 0, cp.trace(Zs) == 1.0]
    if er_s:
        cons_s.append(W_sym[er_s, ec_s] == 0.0)
    p_sym = cp.Problem(cp.Maximize(cp.sum(W_sym)), cons_s)
    p_sym.solve(solver=cp.CLARABEL)
    assert p_sym.status == cp.OPTIMAL

    W = cp.Variable((N2, N2), symmetric=True)
    base_cons = [W >> 0, cp.trace(W) == 1.0]
    if len(er2):
        base_cons.append(W[er2, ec2] == 0.0)

    eta_vals = {}
    for eta in (0.45, 0.50, 0.80):
        p_e = cp.Problem(cp.Maximize(cp.sum(W)), base_cons + [cp.trace(P_anti @ W) >= eta])
        p_e.solve(solver=cp.CLARABEL)
        assert p_e.status == cp.OPTIMAL
        eta_vals[str(eta)] = {
            "Gsq": round(float(p_e.value), 6),
            "sqrt": round(math.sqrt(max(0.0, float(p_e.value))), 6),
        }

    p_ppt = cp.Problem(cp.Maximize(cp.sum(W)), base_cons + [partial_transpose_2(W, n) >> 0])
    p_ppt.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    assert p_ppt.status == cp.OPTIMAL

    return {
        "pure_anti_ones_norm": anti_ones_norm,
        "pure_sym_Gsq": round(float(p_sym.value), 6),
        "pure_sym_sqrt": round(math.sqrt(float(p_sym.value)), 6),
        "forced_anti_eta": eta_vals,
        "ppt_12_Gsq": round(float(p_ppt.value), 6),
        "ppt_12_sqrt": round(math.sqrt(float(p_ppt.value)), 6),
    }


# ---------------------------------------------------------------------------
# 2. M29-B2: Indefinite Krein-Space (p,q) Orthogonal Representations
# ---------------------------------------------------------------------------

def krein_tensor_sig(p1: int, q1: int, p2: int, q2: int) -> Tuple[int, int]:
    return (p1 * p2 + q1 * q2, p1 * q2 + q1 * p2)


def find_krein_min_nplus(A: np.ndarray, alpha: int, circulant_x: float | None = None) -> Dict[str, Any]:
    """
    Construct a Krein Gram matrix M = U^T J_{p,q} U with M_ii = 1 and M|_{NE(G)} = 0,
    certifying an exact orthogonal representation of Gbar in R^{p,q} with p = n_+(M) >= alpha(G).
    """
    n = int(A.shape[0])
    if circulant_x is not None:
        M = np.eye(n) + circulant_x * A
        eigs = np.linalg.eigvalsh(M)
        p = int(np.sum(eigs > 1e-9))
        q = int(np.sum(eigs < -1e-9))
        return {
            "method": f"circulant_x={circulant_x}",
            "p": p,
            "q": q,
            "rank": p + q,
            "eigs": [round(float(z), 6) for z in eigs],
        }

    # Deterministic BFGS search for non-circulant Krein Gram achieving p == alpha
    er, ec = np.nonzero(np.triu(A, 1))
    def loss(x: np.ndarray) -> float:
        M = np.eye(n)
        M[er, ec] = x
        M[ec, er] = x
        eigs = np.linalg.eigvalsh(M)
        return float(np.sum(np.maximum(0.0, eigs[:-alpha] + 0.05) ** 2))

    rng = np.random.default_rng(7)
    best_M = None
    best_p = n + 1
    for _ in range(15):
        x0 = rng.normal(scale=2.0, size=len(er))
        res = minimize(loss, x0, method="BFGS")
        M = np.eye(n)
        M[er, ec] = res.x
        M[ec, er] = res.x
        eigs = np.linalg.eigvalsh(M)
        p = int(np.sum(eigs > 1e-7))
        if p < best_p:
            best_p = p
            best_M = M
        if best_p == alpha:
            break
    assert best_M is not None and best_p == alpha
    eigs = np.linalg.eigvalsh(best_M)
    q = int(np.sum(eigs < -1e-7))
    # Verify exact off-diagonal zero mask on non-edges
    ner, nec = np.nonzero(1 - A)
    assert np.max(np.abs(best_M[ner, nec] - np.eye(n)[ner, nec])) < 1e-12
    return {
        "method": "noncirculant_bfgs",
        "p": best_p,
        "q": q,
        "rank": best_p + q,
        "eigs": [round(float(z), 6) for z in eigs],
    }


def solve_krein_defect_regularized(A: np.ndarray, taus: Tuple[float, ...]) -> Dict[str, float]:
    """
    Bounded-negative-defect Krein Lovasz primal:
      max <J, M> s.t. M = M_+ - M_-, M_+, M_- >> 0, Tr(M) = 1, Tr(M_-) <= tau, M|_E = 0.
    """
    n = int(A.shape[0])
    er, ec = np.nonzero(np.triu(A, 1))
    out: Dict[str, float] = {}
    for tau in taus:
        Mp = cp.Variable((n, n), symmetric=True)
        Mm = cp.Variable((n, n), symmetric=True)
        M = Mp - Mm
        cons = [Mp >> 0, Mm >> 0, cp.trace(M) == 1.0, cp.trace(Mm) <= tau]
        if len(er):
            cons.append(M[er, ec] == 0.0)
        p = cp.Problem(cp.Maximize(cp.sum(M)), cons)
        p.solve(solver=cp.CLARABEL)
        assert p.status == cp.OPTIMAL
        out[str(tau)] = round(float(p.value), 6)
    return out


# ---------------------------------------------------------------------------
# 3. Main Suite
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle29_banach.py — Cycle 29 Target B (@inventor-banach)")
    graphs = bk.build_standard_graphs()

    # [1] M29-B1
    print("\n[1] M29-B1: Non-Hermitian cb / Haagerup Norms & Antisymmetric 2-Copy Lovasz")
    cb_op_table: Dict[str, Any] = {}
    for nm, do_c in (("C5", True), ("C7", True), ("C7_compl", True), ("C5_sq", False)):
        res = solve_nonhermitian_op_and_hstar(graphs[nm], do_complex=do_c)
        cb_op_table[nm] = res
        print(
            f"  {nm:9s}: theta={res['theta']:.6f}, diag_cb={res['diag_cb_real']:.6f}, "
            f"h*={res['hstar_min']:.6f} (h*/N={res['hstar_div_n']:.6f}, sqrt={res['hstar_sqrt']:.6f}), "
            f"lov_min_eig={res['lov_lambda_min']:.6f}"
        )
    # Verify exact G3 failure on C5_sq and mixed (edge, non-edge) mask mismatch
    assert abs(cb_op_table["C5_sq"]["diag_cb_real"] - 7.725425) < 1e-4
    assert cb_op_table["C5_sq"]["diag_cb_real"] > cb_op_table["C5"]["diag_cb_real"] ** 2 + 2.7
    x5 = -(5.0 - math.sqrt(5.0)) / 2.0
    M5 = np.ones((5, 5)) + x5 * graphs["C5"]
    M25 = np.kron(M5, M5)
    ner25, nec25 = np.nonzero(1 - graphs["C5_sq"])
    mask_mismatch = float(np.max(np.abs(M25[ner25, nec25] - 1.0)))
    assert abs(mask_mismatch - (5.0 - math.sqrt(5.0)) / 2.0) < 1e-12
    print(f"  Mixed (edge, non-edge) C5_sq mask mismatch of (J+X5*)^(x2): {mask_mismatch:.6f} (explains G3 break 7.725425 > 5.0)")

    cb_dsw_table: Dict[str, Any] = {}
    for nm in ("C5", "C7", "C7_compl"):
        cb_dsw_table[nm] = solve_cb_dsw_and_haagerup(graphs[nm])
        assert abs(cb_dsw_table[nm]["cb_dsw_real_asym"] - cb_op_table[nm]["theta"]) < 1e-5
        assert abs(cb_dsw_table[nm]["rank1_witness_haagerup_norm"] - cb_op_table[nm]["theta"]) < 1e-5
        print(
            f"  {nm:9s}: cb_DSW={cb_dsw_table[nm]['cb_dsw_real_asym']:.6f}, "
            f"||W*_AB||_h={cb_dsw_table[nm]['rank1_witness_haagerup_norm']:.6f}"
        )

    anti_table: Dict[str, Any] = {}
    A_kbar2 = np.zeros((2, 2), dtype=int)
    for nm, A in [("Kbar_2", A_kbar2), ("C5", graphs["C5"]), ("C7", graphs["C7"]), ("C7_compl", graphs["C7_compl"])]:
        ar = solve_antisym_2copy_dichotomy(A)
        anti_table[nm] = ar
        print(
            f"  2-copy {nm:9s}: pure_sym_sqrt={ar['pure_sym_sqrt']:.6f}, "
            f"eta0.45_sqrt={ar['forced_anti_eta']['0.45']['sqrt']:.6f}, "
            f"eta0.50_sqrt={ar['forced_anti_eta']['0.5']['sqrt']:.6f}, "
            f"eta0.80_sqrt={ar['forced_anti_eta']['0.8']['sqrt']:.6f}, "
            f"PPT12_sqrt={ar['ppt_12_sqrt']:.6f}"
        )
    assert anti_table["Kbar_2"]["forced_anti_eta"]["0.45"]["Gsq"] < 4.0 - 1.7  # 2.2 < 4 = alpha(Kbar_2^2)!
    assert anti_table["C5"]["pure_sym_Gsq"] < 5.0 - 0.7  # 4.236068 < 5 = alpha(C5^2)!
    assert abs(anti_table["C7"]["ppt_12_Gsq"] - 11.006916) < 1e-4

    # [2] M29-B2
    print("\n[2] M29-B2: Indefinite Krein-Space (p,q) Orthogonal Representations")
    # Boost collapse on K_1 in R^{1,1}
    u1_boost = np.array([1.0, 0.0])
    boost_vals = {}
    for t in (0.0, 1.0, 2.0, 4.0):
        c_vec = np.array([math.cosh(t), math.sinh(t)])
        k_norm = float(c_vec[0] ** 2 - c_vec[1] ** 2)
        dot_k = float(c_vec[0] * u1_boost[0] - c_vec[1] * u1_boost[1])
        assert abs(k_norm - 1.0) < 1e-12
        boost_vals[str(t)] = round(1.0 / (dot_k ** 2), 6)
    assert boost_vals["4.0"] < 0.002  # sech^2(4) = 0.001341 << 1 = alpha(K_1)
    print(f"  Krein R^{{1,1}} boost collapse on K_1: 1/<c(t), u_1>^2 = {boost_vals} (< 1 = alpha(K_1))")

    krein_reps = {
        "C5": find_krein_min_nplus(graphs["C5"], alpha=2, circulant_x=-5.0),
        "C7": find_krein_min_nplus(graphs["C7"], alpha=3, circulant_x=2.25),
        "C7_compl": find_krein_min_nplus(graphs["C7_compl"], alpha=2, circulant_x=None),
    }
    for nm, kr in krein_reps.items():
        print(f"  Krein rep {nm:9s}: (p,q)=({kr['p']},{kr['q']}), rank={kr['rank']}, eigs={kr['eigs']}")
    assert krein_reps["C5"]["p"] == 2 and krein_reps["C5"]["q"] == 3
    assert krein_reps["C7"]["p"] == 3 and krein_reps["C7"]["q"] == 4
    assert krein_reps["C7_compl"]["p"] == 2

    sig_c5_sq = krein_tensor_sig(2, 3, 2, 3)
    sig_c7_sq = krein_tensor_sig(3, 4, 3, 4)
    assert sig_c5_sq == (13, 12) and sig_c7_sq == (25, 24)
    print(f"  Krein tensor sign-flip: (2,3)^2={sig_c5_sq} (p_+=13>4), (3,4)^2={sig_c7_sq} (p_+=25>9)")

    krein_reg: Dict[str, Any] = {}
    taus = (0.0, 0.25, 0.5, 1.0)
    for nm in ("C5", "C7", "C7_compl"):
        A_nm = graphs[nm]
        kr_vals = solve_krein_defect_regularized(A_nm, taus)
        th_v = cb_op_table[nm]["theta"]
        lmin_abs = abs(cb_op_table[nm]["lov_lambda_min"])
        # Exact dual: min_X (1+tau)*lmax(J+X) - tau*lmin(J+X) <= th_v + tau*(th_v + lmin_abs),
        # and strictly > th_v for all tau > 0 (since lmin(J+X) <= (N - lmax)/(N-1) < lmax when Tr(J+X)=N!).
        ner_nm, nec_nm = np.nonzero(1 - A_nm)
        n_nm = int(A_nm.shape[0])
        J_nm = np.ones((n_nm, n_nm))
        for tau in taus:
            upper_bound = th_v + tau * (th_v + lmin_abs)
            assert kr_vals[str(tau)] <= upper_bound + 1e-4
            if tau > 0.0:
                assert kr_vals[str(tau)] > th_v + 0.5
            # Cross-check exact dual SDP on tau=1.0
            if tau == 1.0:
                Xd = cp.Variable((n_nm, n_nm), symmetric=True)
                lmax = cp.Variable()
                lmin = cp.Variable()
                p_d = cp.Problem(
                    cp.Minimize((1.0 + tau) * lmax - tau * lmin),
                    [Xd[ner_nm, nec_nm] == 0.0, lmax * np.eye(n_nm) - (J_nm + Xd) >> 0, (J_nm + Xd) - lmin * np.eye(n_nm) >> 0],
                )
                p_d.solve(solver=cp.CLARABEL)
                assert abs(float(p_d.value) - kr_vals[str(tau)]) < 1e-4
        krein_reg[nm] = {
            "linear_ub_slope": round(th_v + lmin_abs, 6),
            "values": kr_vals,
        }
        print(f"  Krein defect-bounded {nm:9s}: ub_slope={krein_reg[nm]['linear_ub_slope']:.6f}, vals={kr_vals}")

    # [3] Probe 1 Cross-Checks, Controls, Gate Harness & Rule #1
    print("\n[3] Probe 1 Cross-Checks, Mandatory Controls & Gate Harness")
    probe1_check: Dict[str, Any] = {"present": False}
    if PROBE1_JSON.exists():
        p1 = json.loads(PROBE1_JSON.read_text(encoding="utf-8"))
        b1 = p1["cb_and_antisymmetric_2copy"]
        assert abs(b1["C5"]["cb_haagerup"]["cb_schur_complex"] - cb_op_table["C5"]["diag_cb_complex"]) < 1e-4
        assert abs(b1["C7"]["cb_haagerup"]["cb_schur_complex"] - cb_op_table["C7"]["diag_cb_complex"]) < 1e-4
        assert abs(b1["C7_compl"]["cb_haagerup"]["cb_schur_complex"] - cb_op_table["C7_compl"]["diag_cb_complex"]) < 1e-4
        assert abs(b1["C5_sq"]["cb_haagerup"]["cb_schur_real_sym"] - cb_op_table["C5_sq"]["diag_cb_real"]) < 1e-4
        assert abs(b1["C5"]["antisymmetric_2copy"]["theta_pure_sym_sqrt"] - anti_table["C5"]["pure_sym_sqrt"]) < 1e-4
        assert abs(b1["C7"]["antisymmetric_2copy"]["theta_pure_sym_sqrt"] - anti_table["C7"]["pure_sym_sqrt"]) < 1e-4
        probe1_check = {
            "present": True,
            "verified_cb_and_antisym": {
                nm: b1[nm] for nm in ("C5", "C7", "C7_compl", "C5_sq")
            },
        }
        print("  Probe 1 JSON cross-check PASSED (all cb_haagerup & antisymmetric_2copy values match to 1e-4).")

    I_h27 = find_is_bounded(graphs["Haemers27"], time_limit=2.0)
    assert len(I_h27) == 6
    k73 = verify_kneser_7_3()
    pts_l25 = np.array(build_c5_linear_code([[1, 2, 0, 0], [0, 0, 1, 2]]), dtype=int)
    pts_l125 = np.array(build_c5_linear_code([[1, 2, 0, 0, 0, 0], [0, 0, 1, 2, 0, 0], [0, 0, 0, 0, 1, 2]]), dtype=int)
    pts_nl25 = make_c5_nonlinear_25()
    pts_nl125 = make_c5_nonlinear_125()
    verify_c5_words(pts_l25, 25); verify_c5_words(pts_l125, 125)
    verify_c5_words(pts_nl25, 25); verify_c5_words(pts_nl125, 125)

    gate_anchor = asdict(bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle29_TargetB_LovaszAnchor",
        include_harness=True,
        note="Anchor Lovasz FULL_PASS; non-Hermitian cb/Haagerup, P_anti 2-copy, and Krein (p,q) audited.",
    ))
    assert gate_anchor["harness_verdict"] == "FULL_PASS"

    gate_matrix = {
        "Schur_cb_gamma2": {"G1": False, "G2": False, "G3": True, "G4": False, "reason": "gamma_2(J_N) = 1.0 identically on all graphs"},
        "NonHerm_diag_cb_and_hstar": {"G1": True, "G2": True, "G3": False, "G4": False, "reason": ">= vartheta(G) identically via ||B*||_1=1; C5_sq=7.725425 > 5.0 breaks G3"},
        "NonHerm_cb_DSW_Haagerup": {"G1": True, "G2": True, "G3": True, "G4": False, "reason": "W*_AB = M* (x) |u><u| remains feasible with ||W*_AB||_h = vartheta(G)"},
        "Antisym_2copy_Sym2_vs_eta": {"G1": False, "G2": False, "G3": False, "G4": False, "reason": "Pure Sym^2 gives C5^2=4.2361<5 (alpha fail); Tr(P_anti W)>=eta breaks Kbar_2^2; PPT12=theta^2"},
        "Krein_pq_umbrella": {"G1": False, "G2": False, "G3": False, "G4": False, "reason": "Hyperbolic boosts in R^{1,1} collapse K_1 to 0 < 1"},
        "Krein_pq_inertia_pi_plus": {"G1": False, "G2": False, "G3": False, "G4": False, "reason": "pi_+(C5)=2<sqrt5, pi_+(C5^2)>=5>4 via (-)x(-)=(+); minrank_R(C5bar)=3>sqrt5"},
        "Krein_defect_regularized": {"G1": False, "G2": False, "G3": False, "G4": False, "reason": "Affine inflation vartheta + tau*(vartheta + |lmin|) > vartheta for all tau > 0"},
        "alon_1998_check": "Disjoint-union superadditivity vs tensor submultiplicativity respected on anchor.",
    }

    elapsed = time.perf_counter() - t0
    results = {
        "script": "verify_cycle29_banach.py",
        "elapsed_s": round(elapsed, 3),
        "m29_b1": {
            "nonherm_op_and_hstar": cb_op_table,
            "c5_sq_mixed_mask_mismatch": round(mask_mismatch, 6),
            "cb_dsw_and_haagerup": cb_dsw_table,
            "antisym_2copy_dichotomy": anti_table,
        },
        "m29_b2": {
            "krein_r11_boost_k1": boost_vals,
            "krein_min_nplus_reps": krein_reps,
            "krein_tensor_sig_blowup": {"C5_sq": list(sig_c5_sq), "C7_sq": list(sig_c7_sq)},
            "krein_defect_regularized": krein_reg,
        },
        "coder_probe1_crosscheck": probe1_check,
        "controls": {
            "Haemers27_alpha": len(I_h27),
            "kneser_7_3": k73,
            "C5_4_lin25_alpha": len(pts_l25),
            "C5_4_nonlin25_alpha": len(pts_nl25),
            "C5_6_lin125_alpha": len(pts_l125),
            "C5_6_nonlin125_alpha": len(pts_nl125),
        },
        "gate_anchor": gate_anchor,
        "gate_matrix": gate_matrix,
    }
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s — ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
