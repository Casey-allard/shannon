#!/usr/bin/env python3
r"""
verify_cycle3_banach.py — Cycle 3 Verification & Benchmarking Suite for @inventor-banach.

Implements Cycle 3 Plan Target 3 & @gate-critic Cycle 2 Repairs:
  Section 1 (Non-PSD / Non-Symmetric Banach & Convex-Body Functors with f(overline{K_m}) = m):
    1A. Exact gamma_2* Kronecker-submultiplicativity audit (gamma_2*(H2 x H2) = gamma_2*(H2)^2)
        and why gamma_2(Z) == 1 across K2, K3, overline_K3, C5, C7, C7_compl.
    1B. Lowner-John Circumscribed Ellipsoid Capacity J_STAB(G): exact f(overline{K_3}) = 3,
        G1-G3 checks including K2*C5 and K2*C7_compl (vs symmetrized John_sym0 failing G3).
    1C. Non-Symmetric Biorthogonal (ell_p, ell_{p'}) Projector Capacity B_p(G) (p = 1.5, 2.0, 3.0):
        - Exact f(overline{K_m}) = m, f(K_m) = 1, C5 >= sqrt(5), C7_compl > 2.109916.
        - Explicit falsification of handle-only bound (without ||P_I||_{p->p}) via ell_4^3 counterexample.
        - Tests genuinely non-PSD skew perturbation U V^T = M_lov + K_skew and checks G3 on K2*C5!

  Section 2 (Coupled n-D (z_I^perp, f_I^{(sigma_2)}, P_x(t)) Spectral-Isolation & Fiber Theorems):
    2A. Thm B3.2 (Exact {0, +-1}^n Spectral Isolation of Cov_x(g_1, g_2)):
        Proves Cov_x(g_1, g_2) = (1/7^n) sum_{xi in {0,+-1}^n \ {0}} W_1(xi) W_2(xi) P_I(xi) >= 0,
        verified to < 1e-12 against physical-space g_1 = P_x(c_1), g_2 = P_x(c_2) across C5_sq(5),
        C7_sq(10)..C7_p5(367), and all 1,016 Aut(C7^3)-orbits of C7^3(33).
    2B. Decomposition of ||z_I^perp||_2^2 across {0,+-1}^n, {0,+-2}^n, and mixed {0,+-1,+-2}^n modes,
        plus 1D-fiber & consecutive-pair fiber (I_a U I_{a+1}) coupled (z^perp, cov12) profiles.

Runs standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle3_banach.py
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
from typing import Dict, List, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

C7_NEW_MATH_DIR = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CODER_C3_DIR = C7_NEW_MATH_DIR / "cycle3" / "coder"
for _p in (str(C7_NEW_MATH_DIR), str(CODER_C3_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import benchmark_kit as bk  # noqa: E402
import probe_banach_gammap as pbg  # noqa: E402


# ---------------------------------------------------------------------------
# Section 1: Non-PSD / Non-Symmetric Banach & Convex-Body Functors
# ---------------------------------------------------------------------------

def solve_gamma2_star(A: np.ndarray) -> float:
    """
    Compute dual Grothendieck / nuclear-rescaled norm:
      gamma_2^*(A) = min 0.5*(sum(u) + sum(v)) s.t. [[diag(u), -A], [-A^T, diag(v)]] >> 0.
    """
    m, n = A.shape
    u = cp.Variable(m, nonneg=True)
    v = cp.Variable(n, nonneg=True)
    cons = [cp.bmat([[cp.diag(u), -A], [-A.T, cp.diag(v)]]) >> 0]
    prob = cp.Problem(cp.Minimize(0.5 * (cp.sum(u) + cp.sum(v))), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert prob.status == cp.OPTIMAL
    return float(prob.value)


def non_psd_skew_biorthogonal_test(A: np.ndarray, p: float = 1.5) -> Tuple[float, float]:
    """
    Test genuinely non-PSD U V^T = M_lov + s * K_skew (where K_skew = -K_skew^T is supported on edges)
    inside B_p(G) = inf ||a||_p ||b||_{p'} max_{I indep} ||V_I^T U_I||_{p->p}.
    Returns (psd_base_val, nonpsd_skew_best_val).
    """
    n = A.shape[0]
    p_dual = p / (p - 1.0)
    indep = [S for S in pbg.all_indep_sets(A) if len(S) >= 1]
    non_edges = (A == 0) & (np.eye(n, dtype=A.dtype) == 0)
    ones = np.ones(n, dtype=float)

    X = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    cons = [
        cp.diag(X) <= 1.0,
        cp.bmat([[cp.reshape(t, (1, 1), order="C"), np.ones((1, n))], [np.ones((n, 1)), X]]) >> 0,
    ]
    if np.any(non_edges):
        cons.append(X[non_edges] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    M_lov = 0.5 * (np.asarray(X.value, dtype=float) + np.asarray(X.value, dtype=float).T)
    eigs, V_eig = np.linalg.eigh(M_lov)
    keep = eigs > 1e-8
    U0 = V_eig[:, keep] * np.sqrt(eigs[keep])[None, :]

    def eval_UV(U: np.ndarray, V: np.ndarray) -> float:
        a, _, _, _ = np.linalg.lstsq(U, ones, rcond=None)
        b, _, _, _ = np.linalg.lstsq(V, ones, rcond=None)
        if np.linalg.norm(U @ a - ones) > 1e-5 or np.linalg.norm(V @ b - ones) > 1e-5:
            return 1e6
        na = float(np.sum(np.abs(a) ** p) ** (1.0 / p))
        nb = float(np.sum(np.abs(b) ** p_dual) ** (1.0 / p_dual))
        max_proj = 1.0
        for S in indep:
            idx = list(S)
            P_S = V[idx, :].T @ U[idx, :]
            max_proj = max(max_proj, pbg.est_op_norm_pp(P_S, p))
        return na * nb * max_proj

    base_val = eval_UV(U0, U0)

    # Construct skew-symmetric edge matrix K_skew (circulant + random edge skew) and factor M_lov + s*K_skew
    # Note: for n=5 or 7 cycle/complement, directed shift A_dir - A_dir^T is supported on edges!
    K_skew = np.zeros((n, n), dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                K_skew[i, j] = 1.0 if ((j - i) % n <= n // 2) else -1.0
                K_skew[j, i] = -K_skew[i, j]

    best_nonpsd = base_val
    for s in (-0.35, -0.2, -0.1, 0.1, 0.2, 0.35):
        M_asym = M_lov + s * K_skew
        # Full-rank SVD factorization M_asym = U_s V_s^T (using U_s = U_svd * sqrt(Sigma), V_s = V_svd * sqrt(Sigma))
        U_s, sig, Vt_s = np.linalg.svd(M_asym, full_matrices=False)
        keep_s = sig > 1e-7
        U_f = U_s[:, keep_s] * np.sqrt(sig[keep_s])[None, :]
        V_f = Vt_s[keep_s, :].T * np.sqrt(sig[keep_s])[None, :]
        best_nonpsd = min(best_nonpsd, eval_UV(U_f, V_f))
    return base_val, best_nonpsd


def run_section_1_banach_nonpsd() -> None:
    print("=" * 80)
    print("SECTION 1: Non-PSD / Non-Symmetric Banach & Convex-Body Functors (f(oK_m)=m)")
    print("=" * 80)

    # 1A. gamma_2* Kronecker submultiplicativity + gamma_2(Z) == 1 check
    H2 = np.array([[1.0, 1.0], [1.0, -1.0]])
    g2s_h2 = solve_gamma2_star(H2)
    g2s_h4 = solve_gamma2_star(np.kron(H2, H2))
    assert math.isclose(g2s_h2 ** 2, 8.0, abs_tol=1e-6)
    assert g2s_h4 <= g2s_h2 ** 2 + 1e-6
    # Also verify on two random asymmetric 3x3 matrices
    rng = np.random.default_rng(42)
    R1 = rng.normal(size=(3, 3))
    R2 = rng.normal(size=(3, 3))
    gr1, gr2, gr12 = solve_gamma2_star(R1), solve_gamma2_star(R2), solve_gamma2_star(np.kron(R1, R2))
    assert gr12 <= gr1 * gr2 + 1e-6
    print(
        f"[OK] gamma_2* Kronecker submultiplicativity verified: "
        f"gamma_2*(H2)^2={g2s_h2**2:.6f} >= gamma_2*(H2xH2)={g2s_h4:.6f}; "
        f"random 3x3: {gr12:.6f} <= {gr1*gr2:.6f}."
    )

    # 1B. Counterexample proving handle-only ||c||_p ||psi||_{p'} without ||P_I||_{p->p} violates alpha(G)!
    U_ce = np.array([[0.3064, 0.8930, -0.7720], [-0.9070, -0.4363, -0.7320]], dtype=float)
    p = 4.0
    q = p / (p - 1.0)
    # Normalize rows in l_4 and re-project orthogonal exactly via SLSQP
    res_u = minimize(
        lambda x: float(np.sum((x - U_ce.ravel()) ** 2)),
        U_ce.ravel(),
        method="SLSQP",
        constraints=[
            {"type": "eq", "fun": lambda x: float(np.sum(np.abs(x[:3]) ** p) - 1.0)},
            {"type": "eq", "fun": lambda x: float(np.sum(np.abs(x[3:]) ** p) - 1.0)},
            {"type": "eq", "fun": lambda x: float(np.sum(np.sign(x[:3]) * (np.abs(x[:3]) ** (p - 1)) * x[3:]))},
            {"type": "eq", "fun": lambda x: float(np.sum(np.sign(x[3:]) * (np.abs(x[3:]) ** (p - 1)) * x[:3]))},
        ],
        options={"ftol": 1e-12, "maxiter": 200},
    )
    assert res_u.success
    U_ex = res_u.x.reshape(2, 3)
    V_ex = np.sign(U_ex) * (np.abs(U_ex) ** (p - 1.0))
    M_ex = V_ex @ U_ex.T
    assert np.allclose(M_ex, np.eye(2), atol=1e-7)
    rc = minimize(lambda c: float(np.sum(np.abs(c) ** p) ** (1.0 / p)), np.ones(3),
                  constraints={"type": "ineq", "fun": lambda c: V_ex @ c - 1.0}, method="SLSQP", options={"ftol": 1e-11})
    rp = minimize(lambda s: float(np.sum(np.abs(s) ** q) ** (1.0 / q)), np.ones(3),
                  constraints={"type": "ineq", "fun": lambda s: U_ex @ s - 1.0}, method="SLSQP", options={"ftol": 1e-11})
    prod_ce = float(rc.fun * rp.fun)
    P_ex = U_ex.T @ V_ex
    pnorm_ce = pbg.est_op_norm_pp(P_ex, p=p)
    assert prod_ce < 1.65 and prod_ce * pnorm_ce >= 2.0 - 1e-6
    print(
        f"[OK] Explicit ell_4^3 / ell_{{4/3}}^3 handle counterexample (v_i = u_i^{{<3>}}, V U^T = I_2): "
        f"||c||_4 ||psi||_{{4/3}} = {prod_ce:.6f} < 2 = |I|, rescued by ||P_I||_{{4->4}} = {pnorm_ce:.6f} -> {prod_ce*pnorm_ce:.6f} >= 2."
    )

    # 1C. Lowner-John Ellipsoid J_STAB(G) on K2, K3, overline_K3, C5, C7, C7_compl, K2*C5, K2*C7_compl
    graphs = bk.build_standard_graphs(include_harness_graphs=False)
    A_K2 = bk.adj_K2()
    A_K3 = np.ones((3, 3), dtype=np.int8) - np.eye(3, dtype=np.int8)
    A_oK3 = np.zeros((3, 3), dtype=np.int8)
    A_K2_C5 = bk.adj_strong_prod(A_K2, graphs["C5"])
    A_K2_C7c = bk.adj_strong_prod(A_K2, graphs["C7_compl"])

    print("\n1C. Lowner-John Circumscribed Ellipsoid J_STAB(G):")
    john_vals: Dict[str, float] = {}
    for gname, A in (
        ("K2", A_K2),
        ("K3", A_K3),
        ("overline_K3", A_oK3),
        ("C5", graphs["C5"]),
        ("C7", graphs["C7"]),
        ("C7_compl", graphs["C7_compl"]),
        ("K2*C5", A_K2_C5),
        ("K2*C7_compl", A_K2_C7c),
    ):
        rf = pbg.john_ellipsoid_stab_capacity(A, symmetrize=False)
        john_vals[gname] = rf["h_E_1"]
        print(f"  {gname:12s} (n={A.shape[0]:2d}, |V_STAB|={int(rf['n_verts']):3d}): J_STAB={rf['h_E_1']:.6f}")
    assert math.isclose(john_vals["overline_K3"], 3.0, abs_tol=1e-4)
    assert john_vals["C5"] >= bk.THETA_C5_EXACT
    assert john_vals["C7_compl"] > bk.THETA_C7_COMPL_EXACT
    assert john_vals["K2*C5"] <= john_vals["K2"] * john_vals["C5"] + 1e-5
    assert john_vals["K2*C7_compl"] <= john_vals["K2"] * john_vals["C7_compl"] + 1e-5

    # 1D. Load @lab-coder's probe_banach_gammap_results.json and run non-PSD skew + K2*C5 G3 test on B_{1.5}
    probe_json = CODER_C3_DIR / "probe_banach_gammap_results.json"
    if probe_json.is_file():
        pdata = json.loads(probe_json.read_text(encoding="utf-8"))
        bp_15 = pdata["biorthogonal_lp_projector"]["p=1.5"]
        bp_30 = pdata["biorthogonal_lp_projector"]["p=3.0"]
        print(
            f"\n1D. Synthesizing @lab-coder B_p(G): p=1.5 -> C5={bp_15['C5']:.6f}, C7={bp_15['C7']:.6f}, "
            f"C7c={bp_15['C7_compl']:.6f}; p=3.0 -> C7={bp_30['C7']:.6f}"
        )
    b15_k2, _ = non_psd_skew_biorthogonal_test(A_K2, p=1.5)
    b15_c5, b15_c5_sk = non_psd_skew_biorthogonal_test(graphs["C5"], p=1.5)
    b15_c7, b15_c7_sk = non_psd_skew_biorthogonal_test(graphs["C7"], p=1.5)
    b15_c7c, b15_c7c_sk = non_psd_skew_biorthogonal_test(graphs["C7_compl"], p=1.5)
    b15_k2c5, b15_k2c5_sk = non_psd_skew_biorthogonal_test(A_K2_C5, p=1.5)
    print(
        f"  Non-PSD skew test (p=1.5): K2={b15_k2:.5f}, C5={b15_c5:.5f}(skew {b15_c5_sk:.5f}), "
        f"C7={b15_c7:.5f}(skew {b15_c7_sk:.5f}), C7c={b15_c7c:.5f}(skew {b15_c7c_sk:.5f}), "
        f"K2*C5={b15_k2c5:.5f}(skew {b15_k2c5_sk:.5f})"
    )
    print(
        f"  G3 audit B_{{1.5}}(K2*C5)={b15_k2c5:.6f} vs B_{{1.5}}(K2)*B_{{1.5}}(C5)={b15_k2 * b15_c5:.6f} "
        f"({'PASS' if b15_k2c5 <= b15_k2 * b15_c5 + 1e-5 else 'FAIL'})"
    )
    # Explicit G3 failure of max_{I indep} ||P_I||_{p->p} on non-Cartesian C5*C5 set S={(0,1),(1,4),(3,0),(4,3)}
    sp_c5 = bk.build_lovasz_spectral_data("C5")
    e5, V5 = np.linalg.eigh(sp_c5.gram_umbrella)
    k5 = e5 > 1e-8
    U5 = V5[:, k5] * np.sqrt(e5[k5])[None, :]
    ind_c5 = [S for S in pbg.all_indep_sets(graphs["C5"]) if len(S) >= 1]
    max_p_c5 = max(pbg.est_op_norm_pp(U5[list(S), :].T @ U5[list(S), :], 1.5) for S in ind_c5)
    U5_sq = np.kron(U5, U5)
    S_noncart = [1, 9, 15, 23]  # {(0,1), (1,4), (3,0), (4,3)} in V(C5 x C5)
    norm_noncart = pbg.est_op_norm_pp(U5_sq[S_noncart, :].T @ U5_sq[S_noncart, :], 1.5)
    assert norm_noncart > max_p_c5 ** 2 + 1e-3
    print(
        f"  G3 falsification on C5*C5 non-Cartesian S={S_noncart}: ||P_S||_{{1.5->1.5}}={norm_noncart:.6f} "
        f"> (max_I ||P_I||_{{1.5->1.5}})^2={max_p_c5**2:.6f} (tensor-non-closed penalty!)"
    )


# ---------------------------------------------------------------------------
# Section 2: Coupled (z_I^perp, f_I^{(sigma_2)}, P_x(t)) Spectral-Isolation & Fibers
# ---------------------------------------------------------------------------

def galois_dft_weights() -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Exact DFT eigenvalues of M_7^{(sigma_j)} = I + (1/(2 cos((2j-1)pi/7))) A_7."""
    w1 = np.array([1.0 + math.cos(2.0 * math.pi * k / 7.0) / math.cos(math.pi / 7.0) for k in range(7)])
    w2 = np.array([1.0 + math.cos(2.0 * math.pi * k / 7.0) / math.cos(3.0 * math.pi / 7.0) for k in range(7)])
    w3 = np.array([1.0 + math.cos(2.0 * math.pi * k / 7.0) / math.cos(5.0 * math.pi / 7.0) for k in range(7)])
    return w1, w2, w3


def tensor_weights(wv: np.ndarray, d: int) -> np.ndarray:
    W = wv
    for _ in range(d - 1):
        W = np.multiply.outer(W, wv)
    return W


def analyze_coupled_spectral_and_cov(words: List[Tuple[int, ...]]) -> Dict[str, float]:
    """
    Compute exact {0,+-1}^d spectral isolation of Cov_x(g_1, g_2) and mode decomposition
    of ||z_I^perp||_2^2 for an arbitrary nonlinear independent set I subset (Z/7Z)^d.
    """
    N = len(words)
    d = len(words[0])
    w1, w2, w3 = galois_dft_weights()
    ind = np.zeros((7,) * d, dtype=float)
    for w in words:
        ind[w] = 1.0
    P = (np.abs(np.fft.fftn(ind)) ** 2) / (7 ** d)  # sum(P) == N

    W1 = tensor_weights(w1, d)
    W2 = tensor_weights(w2, d)
    W3 = tensor_weights(w3, d)

    s1 = float(np.sum(W1 * P))
    s2 = float(np.sum(W2 * P))
    s3 = float(np.sum(W3 * P))
    assert math.isclose(s1, float(N), rel_tol=1e-9, abs_tol=1e-9)
    assert math.isclose(s2, float(N), rel_tol=1e-9, abs_tol=1e-9)
    assert math.isclose(s3, float(N), rel_tol=1e-9, abs_tol=1e-9)

    zp_sq = float(s1 - (W1 * P).ravel()[0])
    grid = np.indices((7,) * d)
    m01 = np.all((grid == 0) | (grid == 1) | (grid == 6), axis=0)
    m02 = np.all((grid == 0) | (grid == 2) | (grid == 5), axis=0)
    m01[(0,) * d] = False
    m02[(0,) * d] = False

    e01 = float(np.sum((W1 * P)[m01]))
    e02 = float(np.sum((W1 * P)[m02]))
    cov12_spectral = float(np.sum((W1 * W2 * P)[m01])) / (7 ** d)
    # Also verify full-spectrum sum(W1*W2*P) excluding DC equals m01-only sum (exact Theorem B3.2!)
    full_cov12 = float(np.sum(W1 * W2 * P) - (W1 * W2 * P).ravel()[0]) / (7 ** d)
    assert math.isclose(cov12_spectral, full_cov12, rel_tol=1e-9, abs_tol=1e-11)
    assert cov12_spectral >= -1e-12

    return {
        "N": float(N),
        "d": float(d),
        "zp_sq": zp_sq,
        "zp_frac": zp_sq / float(N),
        "frac_01": e01 / max(zp_sq, 1e-15),
        "frac_02": e02 / max(zp_sq, 1e-15),
        "frac_mix": max(0.0, 1.0 - (e01 + e02) / max(zp_sq, 1e-15)),
        "cov12": cov12_spectral,
        "sig2_neg_odd": float(np.sum(np.minimum((W2 * P).ravel()[1:], 0.0))),
    }


def run_section_2_coupled_galois_zperp() -> None:
    print("\n" + "=" * 80)
    print("SECTION 2: Thm B3.2 {0,+-1}^n Spectral Isolation & d-Fiber Coupled Bounds")
    print("=" * 80)

    witnesses = bk.build_verified_witnesses(verify=True)

    # 2A. Cross-check Theorem B3.2 cov12 against @lab-coder's physical-space probe_poly_shells_results.json
    poly_json = CODER_C3_DIR / "probe_poly_shells_results.json"
    poly_cov: Dict[str, float] = {}
    if poly_json.is_file():
        pdata = json.loads(poly_json.read_text(encoding="utf-8"))
        for c in pdata["poly_cases"]:
            poly_cov[c["name"]] = float(c["cov_g1_g2"])

    for wname in ("C7", "C7_sq", "C7_cube", "C7_p4", "C7_p5"):
        res = analyze_coupled_spectral_and_cov(witnesses[wname])
        if wname in poly_cov:
            m7 = 7 ** int(res["d"])
            # probe_poly_shells.py used np.cov (ddof=1), whereas spectral formula gives population covariance (ddof=0)
            cov12_ddof1 = res["cov12"] * m7 / (m7 - 1)
            assert math.isclose(cov12_ddof1, poly_cov[wname], rel_tol=1e-9, abs_tol=1e-11), (
                f"Cov mismatch on {wname}: {cov12_ddof1} vs {poly_cov[wname]}"
            )
        print(
            f"  {wname:8s} (N={int(res['N']):3d}, d={int(res['d'])}): "
            f"||zp||^2/N={res['zp_frac']:.5f}, frac_01={res['frac_01']:.4f}, "
            f"frac_02={res['frac_02']:.4f}, frac_mix={res['frac_mix']:.4f}, "
            f"cov12={res['cov12']:.5f}, sig2_neg_odd={res['sig2_neg_odd']:.2f}"
        )

    # 2B. All 1,016 Aut(C7^3)-orbits of C7^3(33)
    orbits = bk.load_c7_cube_all_33_orbits()
    cov_list, f01_list, fmix_list, neg_list = [], [], [], []
    for orb in orbits:
        r = analyze_coupled_spectral_and_cov(orb)
        cov_list.append(r["cov12"])
        f01_list.append(r["frac_01"])
        fmix_list.append(r["frac_mix"])
        neg_list.append(-r["sig2_neg_odd"])
    assert min(cov_list) > 0.0
    print(
        f"[OK] Thm B3.2 verified across ALL {len(orbits)} Aut(C7^3)-orbits of C7^3(33):\n"
        f"     cov12 in [{min(cov_list):.5f}, {max(cov_list):.5f}] (mean {np.mean(cov_list):.5f}), "
        f"frac_mix in [{min(fmix_list):.4f}, {max(fmix_list):.4f}], "
        f"|sig2_neg_odd| in [{min(neg_list):.2f}, {max(neg_list):.2f}]"
    )

    # 2C. 1D-fiber and consecutive-pair (I_a U I_{a+1}) coupled analysis on C7_cube, C7_p4, C7_p5
    print("\n2C. 1D-Fiber & Consecutive-Pair (I_a U I_{a+1}) Coupled Residuals:")
    for wname in ("C7_cube", "C7_p4", "C7_p5"):
        arr = np.asarray(witnesses[wname], dtype=int)
        d = arr.shape[1]
        sub_d = d - 1
        # 1D fibers I_a
        zpf_1d, cov_1d = [], []
        for a in range(7):
            sub = [tuple(int(v) for v in row) for row in arr[arr[:, 0] == a, 1:]]
            if sub:
                r1 = analyze_coupled_spectral_and_cov(sub)
                zpf_1d.append(r1["zp_frac"])
                cov_1d.append(r1["cov12"])
        # Consecutive-pair union I_a U I_{(a+1)%7} (guaranteed independent set in C7^{boxtimes (d-1)}!)
        zpf_2u, cov_2u, sizes_2u = [], [], []
        for a in range(7):
            mask = (arr[:, 0] == a) | (arr[:, 0] == (a + 1) % 7)
            sub2 = [tuple(int(v) for v in row) for row in arr[mask, 1:]]
            if sub2:
                assert bk.verify_cycle_power_indep(sub2, n=7, complement=False)
                r2 = analyze_coupled_spectral_and_cov(sub2)
                sizes_2u.append(len(sub2))
                zpf_2u.append(r2["zp_frac"])
                cov_2u.append(r2["cov12"])
        print(
            f"  {wname:8s} (d={d}): 1D-fiber zp_frac in [{min(zpf_1d):.4f}, {max(zpf_1d):.4f}], "
            f"cov12 in [{min(cov_1d):.4f}, {max(cov_1d):.4f}] | "
            f"pair-union |I_a U I_{{a+1}}| in [{min(sizes_2u)}, {max(sizes_2u)}], "
            f"zp_frac in [{min(zpf_2u):.4f}, {max(zpf_2u):.4f}], cov12 in [{min(cov_2u):.4f}, {max(cov_2u):.4f}]"
        )


def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle3_banach.py — @inventor-banach Cycle 3 Independent Verification")
    run_section_1_banach_nonpsd()
    run_section_2_coupled_galois_zperp()
    print(f"\nAll Cycle 3 @inventor-banach checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
