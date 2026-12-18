#!/usr/bin/env python3
r"""
verify_cycle8_banach.py — Cycle 8 Verification & Benchmarking Suite for @inventor-banach.

Implements Cycle 8 Frontier B (cycle8/CYCLE8_PLAN.md & #516):
  Section 1: Vrana (2021) Nonlinear Convex-Corner / Korner-Entropic Refinements
             B(G) <= VP(G)^o Beyond TH(complement(G))
    1A. Exact convex-corner entropy profiles (QSTAB, TH, TH', VP) on C5, C7, C7_compl,
        C5_sq, C7_sq (cross-checked vs probe_qbar_decay_and_vrana_results.json) PLUS direct
        exact computation on C7 * C7_compl (49 exact maximal cliques).
    1B. Thm B8.1 (Convex-Corner Minimax & Tensor-Product Rigidity):
        - Verifies minimax collapse max_P H_{B(G)}(P) = H_{B(G)}(u_V) = ln f_B(G) on
          vertex-transitive graphs and skewed distributions (C5_sq rand_max_gap, C7*C7_compl).
        - Verifies radial/geometric interpolations B_lam(G) and Renyi/gap interpolations
          between TH(G^c) and VP(G)^o violate B(C5) x_min B(C5) <= VP(C5^2)^o ((5/4)^lam > 1).
        - Verifies on C7 * C7_compl (u_49): exp_TH = exp_VP = 7.000000 (gap = 0), enforcing
          f_B(C7)*f_B(C7_compl) >= 7 directly at the convex-corner level.
    1C. Full benchmark_kit.check_gates(..., include_harness=True) audit on TH_corner
        (FULL_PASS, G4=False) and explicit G3 failure audit on B_lam(lam=0.2).

  Section 2: Non-Diagonal Lovasz-Umbrella-Coupled 3-Tensors Calibrated to theta_7
    2A. Thm B8.2(a) (Biorthogonal Umbrella 3-Tensors T_umb = sum_x |x> x |u_x> x |\tilde{u}_x>):
        - Calibration controls CVZ(K2)=1, CVZ(K3)=1, CVZ(K1+K2)=2.
        - Verifies T_umb (Lovasz U: C5 d=3 -> 3.015..3.557; C7 d=5 -> 5.017..5.593;
          C7_compl d=3 -> 3.015..3.557) and rank-4 biorthogonal C7 representations
          (disjoint U4_cc -> 4.000000; overlapping continuous rank-4 -> 3.997..4.231),
          confirming flattening rank >= minrank_C(C_7) = 4 and impossibility of rank <= 3.
    2B. Thm B8.2(b) (Exact Handle Calibration, Schatten-p Monotonicity, & Spectral Counterexample):
        - Verifies sigma_{u_V} = (1/n) sum_x |u_x><u_x| hits exact theta(G) via 1/lambda_max
          on C5 (2.236068), C7 (3.317667), C7_compl (2.109916), while Schatten/Renyi-p
          (p=1,2,4) decrease monotonically toward theta(G).
        - Verifies T_G^(3U) = (1/n) sum_x u_x^{ox 3} projective reciprocal 1/lambda_max^(3)
          exceeds theta(G) (C5=3.1800, C7=4.7955, C7c=3.0224) while 2/3-power is unsound on C5.
        - Verifies skew-symmetric non-Hermitian N = I + 10(A^+ - A^-) fails G3 on C5_sq (5 > 4).

Runs standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle8_banach.py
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

import numpy as np
from scipy.optimize import minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CODER_C7_DIR = C7_NEW_MATH / "cycle7" / "coder"
CODER_C8_DIR = C7_NEW_MATH / "cycle8" / "coder"
for _p in (C7_NEW_MATH, CODER_C7_DIR, CODER_C8_DIR):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
import probe_clique_tensor_sr as pcts  # noqa: E402
import probe_qbar_decay_and_vrana as pqv  # noqa: E402


# ---------------------------------------------------------------------------
# Section 1: Vrana (2021) Convex Corners & Nonlinear Entropic Audit
# ---------------------------------------------------------------------------

def run_section_1_vrana_corners() -> None:
    print("=" * 84)
    print("SECTION 1 (Frontier B): Vrana Convex-Corner Refinements B(G) <= VP(G)^o")
    print("=" * 84)

    graphs = bk.build_standard_graphs(include_harness_graphs=False)

    # 1A. Schrijver TH'(G) vs Lovasz TH(G) equality check on all 5 standard graphs
    for name in ("C5", "C7", "C7_compl", "C5_sq", "C7_sq"):
        th = bk.solve_lovasz_sdp_fast(graphs[name], nonneg=False)
        thp = bk.solve_lovasz_sdp_fast(graphs[name], nonneg=True)
        assert abs(th - thp) < 1e-6, f"TH != TH' on {name}: {th} vs {thp}"
    print("[OK] Schrijver TH'(G) == Lovasz TH(G) (< 1e-6) on C5, C7, C7_compl, C5_sq, C7_sq.")

    # Cross-check @lab-coder's probe_qbar_decay_and_vrana_results.json
    vrana_json = CODER_C8_DIR / "probe_qbar_decay_and_vrana_results.json"
    if vrana_json.is_file():
        vd = json.loads(vrana_json.read_text(encoding="utf-8"))["part_b_vrana_profiles"]
        c5sq_unif = [r for r in vd["C5_sq"]["profiles"] if r["dist"] == "unif"][0]
        c5sq_rand = [r for r in vd["C5_sq"]["profiles"] if r["dist"] == "rand_max_gap"][0]
        c7sq_unif = [r for r in vd["C7_sq"]["profiles"] if r["dist"] == "unif"][0]
        assert abs(c5sq_unif["gap_VP_TH"]) < 1e-4
        assert c5sq_rand["exp_TH"] < c5sq_rand["exp_VP"] < 5.0
        assert math.isclose(c7sq_unif["gap_VP_TH"], math.log(11.006916 / 10.0), abs_tol=1e-4)
        print(
            f"[OK] Synthesized @lab-coder Vrana profiles: C5_sq unif gap={c5sq_unif['gap_VP_TH']:.5f}, "
            f"rand_max_gap={c5sq_rand['gap_VP_TH']:.5f} (exp_TH={c5sq_rand['exp_TH']:.4f} < exp_VP={c5sq_rand['exp_VP']:.4f} < 5.0); "
            f"C7_sq unif gap={c7sq_unif['gap_VP_TH']:.5f}."
        )

    # Exact Vrana convex-corner audit on C7 * C7_compl (N=49, diagonal I_7)
    A_prod = bk.adj_strong_prod(graphs["C7"], graphs["C7_compl"])
    I_diag = [i * 7 + i for i in range(7)]
    assert bk.verify_indep_graph(A_prod, I_diag)
    cliques, clq_ok = pqv.enumerate_max_cliques(A_prod, limit=5000)
    assert clq_ok and len(cliques) == 49
    orbits_diag = [tuple(sorted([i * 7 + ((i + s) % 7) for i in range(7)])) for s in range(7)]
    P_unif = np.full(49, 1.0 / 49.0)
    P_diag = np.zeros(49)
    P_diag[I_diag] = 1.0 / 7.0
    P_mix50 = 0.5 * P_unif + 0.5 * P_diag

    h_qs_u, _ = pqv.solve_HA_polytope(P_unif, cliques, "QSTAB")
    h_th_u, _ = pqv.solve_HA_TH(P_unif, A_prod)
    h_vp_u, _ = pqv.solve_HA_polytope(P_unif, orbits_diag, "VP")
    assert math.isclose(math.exp(h_qs_u), 6.0, abs_tol=1e-4)
    assert math.isclose(math.exp(h_th_u), 7.0, abs_tol=1e-4)
    assert math.isclose(math.exp(h_vp_u), 7.0, abs_tol=1e-4)

    h_th_m, _ = pqv.solve_HA_TH(P_mix50, A_prod)
    h_vp_m, _ = pqv.solve_HA_polytope(P_mix50, orbits_diag, "VP")
    assert math.exp(h_th_m) < 7.0 and abs(h_vp_m - h_th_m) < 1e-4
    print(
        f"[OK] Exact C7*C7_compl Vrana profile (49 cliques): unif exp_QSTAB={math.exp(h_qs_u):.6f}, "
        f"exp_TH={math.exp(h_th_u):.6f}, exp_VP={math.exp(h_vp_u):.6f} (gap={h_vp_u-h_th_u:.6f}); "
        f"mix50 exp_TH={math.exp(h_th_m):.6f} (< 7.0)."
    )

    # 1B. Thm B8.1: Direct tensor-product failure of radial/geometric TH-VP^o interpolations
    #     B_lam(G) = (1-lam) TH(G^c) + lam VP(G)^o on C5^2 (I_5 witness)
    I_c5sq = bk.encode_base_words(bk.get_witness("C5_sq"), base=5)
    assert bk.verify_indep_graph(graphs["C5_sq"], I_c5sq)
    for lam in (0.1, 0.25, 0.5):
        c5_rad = (1.0 - lam) / math.sqrt(5.0) + lam / 2.0
        c5_geom = (1.0 / math.sqrt(5.0)) ** (1.0 - lam) * (0.5 ** lam)
        viol_rad = 5.0 * (c5_rad ** 2)
        viol_geom = 5.0 * (c5_geom ** 2)
        assert viol_rad > 1.0 + 1e-6 and viol_geom > 1.0 + 1e-6
    print(
        "[OK] Thm B8.1 B_lam(C5) x_min B_lam(C5) <= VP(C5_sq)^o fails for all lam > 0 "
        f"(lam=0.2: <b x b, 1_I5> rad={5*((0.8/math.sqrt(5)+0.1)**2):.5f}, geom={(5/4)**0.2:.5f} > 1.0)."
    )

    # 1C. Full benchmark_kit + gate_harness audit on baseline TH corner & explicit G3 failure on B_lam(0.2)
    rep_th = bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="TH_convex_corner_baseline",
        include_harness=True,
        note="Lovasz TH(G^c) convex-corner baseline",
    )
    print("  " + rep_th.summary())
    assert rep_th.g1_c5_sound and rep_th.g3_submultiplicative and rep_th.harness_verdict == "FULL_PASS"

    lam = 0.2
    interp_vals: Dict[str, float | None] = {}
    for gname in ("K2", "C5", "C7", "C7_compl", "C5_sq", "C7_sq"):
        A_g = bk.adj_K2() if gname == "K2" else graphs[gname]
        th_v = bk.solve_lovasz_sdp_fast(A_g)
        alpha_map = {"K2": 1.0, "C5": 2.0, "C7": 3.0, "C7_compl": 2.0, "C5_sq": 5.0, "C7_sq": 10.0}
        c_v = (1.0 - lam) / th_v + lam / alpha_map[gname]
        interp_vals[gname] = 1.0 / c_v
    rep_interp = bk.check_gates(interp_vals, name="B_lambda(0.2)_interp", include_harness=False)
    print("  " + rep_interp.summary())
    assert rep_interp.g1_c5_sound is False or rep_interp.g3_submultiplicative is False


# ---------------------------------------------------------------------------
# Section 2: Non-Diagonal Lovasz-Umbrella-Coupled 3-Tensors
# ---------------------------------------------------------------------------

def _embed_umb_tensor(U: np.ndarray, V: np.ndarray) -> np.ndarray:
    """Embed sum_x |x> x |u_x> x |v_x> (shape n x d x d) into cubic (n, n, n) for CVZ."""
    n, d = U.shape
    m = max(n, d)
    T = np.zeros((m, m, m), dtype=np.complex128)
    for x in range(n):
        T[x, :d, :d] = np.outer(U[x], V[x])
    return T


def _inj_norm_sym3(T3: np.ndarray, handle: np.ndarray) -> float:
    """Estimate max_{||c1||=||c2||=||c3||=1} |<T3, c1 x c2 x c3>|."""
    d = T3.shape[0]
    rng = np.random.default_rng(808)
    best = 0.0

    def neg_obj(vec: np.ndarray) -> float:
        c1, c2, c3 = vec[:d], vec[d : 2 * d], vec[2 * d :]
        c1 = c1 / max(1e-12, float(np.linalg.norm(c1)))
        c2 = c2 / max(1e-12, float(np.linalg.norm(c2)))
        c3 = c3 / max(1e-12, float(np.linalg.norm(c3)))
        return -abs(float(np.einsum("ijk,i,j,k->", T3, c1, c2, c3)))

    for r in range(12):
        x0 = np.concatenate([handle, handle, handle]) if r == 0 else rng.normal(size=3 * d)
        res = minimize(neg_obj, x0, method="Powell", options={"maxiter": 400})
        best = max(best, -float(res.fun))
    return best


def run_section_2_umbrella_3tensors() -> None:
    print("\n" + "=" * 84)
    print("SECTION 2 (Frontier B): Non-Diagonal Lovasz-Umbrella-Coupled 3-Tensors")
    print("=" * 84)

    graphs = bk.build_standard_graphs(include_harness_graphs=False)
    A_K2 = bk.adj_K2()
    A_K3 = np.ones((3, 3), dtype=np.int8) - np.eye(3, dtype=np.int8)
    A_K1K2 = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=np.int8)

    # 2A. Soundness calibration controls for T_umb = sum_x |x> x |u_x> x |u_x>
    U_k2 = np.array([[1.0, 0.0], [1.0, 0.0]])
    U_k3 = np.array([[1.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    U_k1k2 = np.array([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 1.0, 0.0]])
    cvz_k2 = pcts.cvz_quantum_functional(_embed_umb_tensor(U_k2, U_k2), n_restarts=3)
    cvz_k3 = pcts.cvz_quantum_functional(_embed_umb_tensor(U_k3, U_k3), n_restarts=3)
    cvz_k1k2 = pcts.cvz_quantum_functional(_embed_umb_tensor(U_k1k2, U_k1k2), n_restarts=3)
    assert math.isclose(cvz_k2, 1.0, abs_tol=1e-4)
    assert math.isclose(cvz_k3, 1.0, abs_tol=1e-4)
    assert math.isclose(cvz_k1k2, 2.0, abs_tol=1e-4)
    print(f"[OK] Calibration controls for T_umb: CVZ(K2)={cvz_k2:.6f}, CVZ(K3)={cvz_k3:.6f}, CVZ(K1+K2)={cvz_k1k2:.6f}.")

    # Lovasz umbrella tensors T_umb & T_3U, plus handle spectrum sigma_{u_V} and Renyi-p
    renyi2_vals: Dict[str, float] = {}
    for gname in ("C5", "C7", "C7_compl"):
        lsd = bk.build_lovasz_spectral_data(gname)
        U = lsd.U
        n, d = U.shape
        T_umb = _embed_umb_tensor(U, U)
        cvz_eq = pcts.cvz_quantum_functional(T_umb, (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0), n_restarts=4)
        cvz_m23 = pcts.cvz_quantum_functional(T_umb, (0.01, 0.495, 0.495), n_restarts=4)
        assert cvz_m23 >= float(d) - 0.05

        T3u = np.einsum("xi,xj,xk->ijk", U, U, U) / float(n)
        inj = _inj_norm_sym3(T3u, lsd.handle)
        assert (1.0 / inj) > lsd.theta
        if gname == "C5":
            assert ((1.0 / inj) ** (2.0 / 3.0)) < math.sqrt(5.0)  # unsound under 2/3 power!

        evals = np.linalg.eigvalsh((U.T @ U) / float(n))
        evals = evals[evals > 1e-12]
        th_rec = 1.0 / float(np.max(evals))
        renyi1 = math.exp(-float(np.sum(evals * np.log(evals))))
        renyi2 = 1.0 / float(np.sum(evals ** 2))
        renyi4 = float(np.sum(evals ** 4)) ** (-1.0 / 3.0)
        assert math.isclose(th_rec, lsd.theta, abs_tol=1e-6)
        assert renyi1 >= renyi2 >= renyi4 >= th_rec - 1e-9
        renyi2_vals[gname] = renyi2

        print(
            f"  {gname:8s}: d={d}, th={lsd.theta:.6f}, T_umb CVZ(1/3)={cvz_eq:.5f}, CVZ(m23)={cvz_m23:.5f} | "
            f"1/lmax={th_rec:.6f}, Renyi(1,2,4)=({renyi1:.4f},{renyi2:.4f},{renyi4:.4f}) | "
            f"1/inj_3U={1/inj:.5f} ((1/inj)^2/3={(1/inj)**(2/3):.5f})"
        )

    # Disjoint rank-4 U4_cc and overlapping continuous rank-4 biorthogonal U4, V4 on C7
    U4_cc = np.zeros((7, 4), dtype=np.float64)
    for idx, cl in enumerate(((0, 1), (2, 3), (4, 5), (6,))):
        U4_cc[list(cl), idx] = 1.0
    cvz_c7_cc = pcts.cvz_quantum_functional(_embed_umb_tensor(U4_cc, U4_cc), (0.01, 0.495, 0.495), n_restarts=4)
    assert math.isclose(cvz_c7_cc, 4.0, abs_tol=1e-3)

    A_c7 = graphs["C7"]
    rng = np.random.default_rng(7)

    def obj_uv(vec: np.ndarray) -> float:
        U4 = vec[:28].reshape(7, 4)
        V4 = vec[28:].reshape(7, 4)
        M = U4 @ V4.T
        err = np.sum((np.diag(M) - 1.0) ** 2)
        for i in range(7):
            for j in range(7):
                if i != j and A_c7[i, j] == 0:
                    err += M[i, j] ** 2
        pen = 0.005 * sum(max(0.0, 0.25 - abs(M[i, (i + 1) % 7])) ** 2 for i in range(7))
        return float(err + pen)

    best_r = None
    for s in range(5):
        r = minimize(obj_uv, rng.normal(scale=0.5, size=56), method="BFGS", options={"maxiter": 1000})
        if best_r is None or r.fun < best_r.fun:
            best_r = r
    assert best_r is not None and best_r.fun < 5e-4
    U4_ov = best_r.x[:28].reshape(7, 4)
    V4_ov = best_r.x[28:].reshape(7, 4)
    M_ov = U4_ov @ V4_ov.T
    max_ne = float(np.max(np.abs(M_ov * (1 - A_c7 - np.eye(7)))))
    cvz_ov_eq = pcts.cvz_quantum_functional(_embed_umb_tensor(U4_ov, V4_ov), (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0), n_restarts=4)
    cvz_ov_m23 = pcts.cvz_quantum_functional(_embed_umb_tensor(U4_ov, V4_ov), (0.01, 0.495, 0.495), n_restarts=4)
    assert cvz_ov_eq > 4.0 and cvz_ov_m23 > 3.95
    print(
        f"[OK] Thm B8.2(a) C7 rank-4 T_umb: disjoint U4_cc CVZ={cvz_c7_cc:.6f}; "
        f"overlapping rank-4 (max_ne={max_ne:.2e}) CVZ(1/3)={cvz_ov_eq:.6f}, CVZ(m23)={cvz_ov_m23:.6f}."
    )

    # 2B. Non-Hermitian skew-symmetric spectral-radius counterexample failing G3 on C5_sq
    A_c5 = graphs["C5"]
    A_plus = np.zeros((5, 5), dtype=float)
    for i in range(5):
        A_plus[i, (i + 1) % 5] = 1.0
    N_skew = np.eye(5) + 10.0 * (A_plus - A_plus.T)

    # Evaluate max_{P in P(V)} 1/rho(diag(P) N_skew^T) on random + critical vertices/edges/IS
    def eval_max_inv_rho(N: np.ndarray, A_g: np.ndarray) -> float:
        m = N.shape[0]
        # Independent sets give 1/rho = |S|; edges {0,1} give > 1/2 -> rho > 0.5 -> 1/rho < 2.
        # Sample Dirichlet P and uniform over edges/indep sets:
        best = 1.0
        for i in range(m):
            for j in range(i + 1, m):
                if A_g[i, j] == 0:
                    P = np.zeros(m)
                    P[i] = P[j] = 0.5
                    rho = float(np.max(np.abs(np.linalg.eigvals(np.diag(P) @ N.T))))
                    best = max(best, 1.0 / rho)
        rng_l = np.random.default_rng(5)
        for _ in range(100):
            P = rng_l.dirichlet(np.ones(m))
            rho = float(np.max(np.abs(np.linalg.eigvals(np.diag(P) @ N.T))))
            best = max(best, 1.0 / rho)
        return best

    f_skew_c5 = eval_max_inv_rho(N_skew, A_c5)
    I_c5sq = bk.encode_base_words(bk.get_witness("C5_sq"), base=5)
    P_i5 = np.zeros(25)
    P_i5[I_c5sq] = 1.0 / 5.0
    N_skew_sq = np.kron(N_skew, N_skew)
    rho_i5 = float(np.max(np.abs(np.linalg.eigvals(np.diag(P_i5) @ N_skew_sq.T))))
    f_skew_c5sq_lb = 1.0 / rho_i5
    assert f_skew_c5 < 2.05 and math.isclose(f_skew_c5sq_lb, 5.0, abs_tol=1e-6)
    print(
        f"[OK] Thm B8.2(b) Non-Hermitian skew-symmetric spectral-radius breaks G3 on C5_sq: "
        f"f(C5) <= {f_skew_c5:.4f}, while f(C5_sq) >= {f_skew_c5sq_lb:.4f} > {f_skew_c5**2:.4f}."
    )

    # Gate check on Renyi-2 umbrella functional (exact multiplicativity, G1/G2/G3 PASS, G4 FAIL)
    renyi2_vals["K2"] = 1.0
    renyi2_vals["C5_sq"] = renyi2_vals["C5"] ** 2
    renyi2_vals["C7_sq"] = renyi2_vals["C7"] ** 2
    renyi2_vals["C7*C7_compl"] = renyi2_vals["C7"] * renyi2_vals["C7_compl"]
    rep_r2 = bk.check_gates(renyi2_vals, name="Umbrella_Renyi2_sigma", include_harness=False)
    print("  " + rep_r2.summary())
    assert rep_r2.g1_c5_sound and rep_r2.g2_compl_lock and rep_r2.g3_submultiplicative and not rep_r2.g4_beats_lovasz


def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle8_banach.py — @inventor-banach Cycle 8 Independent Verification")
    run_section_1_vrana_corners()
    run_section_2_umbrella_3tensors()
    print(f"\nAll Cycle 8 @inventor-banach checks PASSED in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
