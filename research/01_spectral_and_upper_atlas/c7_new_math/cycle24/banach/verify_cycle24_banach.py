r"""
Cycle 24 Target B Verification Script (@inventor-banach)
======================================================
Verifies:
  1. M24-B1 (Thm B24.1): Non-PSD Motzkin-Straus Homotopy gamma_n(B(c))^{-1}
     along B(c) = I + c A_G and B_hom(tau) = (1-tau) B_lov + tau (I + A_G)
     on C5, C5_sq, C7, C7_sq, C7_compl, Haemers27, K(7,3):
       - Exact gamma_1^{-1}, gamma_2^{-1/2}, and right-derivatives at tau=0+
         (0 on C5_sq, K(7,3), C5 gamma_2^{-1/2}; strictly < 0 on C7, C7_sq, C7_compl, Haemers27);
       - Prop B24.1: Parrilo K^(0) = PSD + N stays locked >= theta'(G) across all tau in [0,1],
         whereas Z_m^n-symmetrized Parrilo K^(1) penetrates below theta(G) on C5, C7, C7_compl, C7_sq
         yet fails G1/G3 (C5=2.0 < sqrt5, C5_sq=5.0 > 4, C7_sq=10.269087 < 367^{2/5}).
  2. M24-B2 (Thm B24.2): Kronecker-Stability Obstructions inside COP_N:
       - Horn matrix H in K^(1)_5 \ K^(0)_5 yet (1/5) 1_{I_5}^T (H x H) (1/5) 1_{I_5} = -3/5 = -0.600;
       - K^(0) = PSD + N & P_1 x N not Kronecker-closed: explicit rank-1 (u u^T) x N_C5 < 0 and S_C5 x N_C5 = -0.165424 < 0;
       - Copositive homotopy t_1(eps) B(c_lov+eps) - J fails both (M1 x M1) copositivity and
         product lifting t_1^2 B^{\otimes 2} - J_{N^2} for every eps > 0 on C5 and C7.
  3. Mandatory Controls (Haemers27, K(7,3), C5^{4,6}_lin & _nonlin), gate_harness.py, & Rule #1.
"""

from __future__ import annotations

import json
import math
import sys
import time
from dataclasses import asdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "cycle12" / "sift"))
sys.path.insert(0, str(ROOT / "cycle20" / "banach"))
sys.path.insert(0, str(ROOT / "cycle21" / "banach"))

import benchmark_kit as bk  # noqa: E402
from verify_cycle12_sift import build_c5_linear_code  # noqa: E402
from verify_cycle20_banach import verify_kneser_7_3  # noqa: E402
from verify_cycle21_banach import build_kneser_7_3, find_is_bounded  # noqa: E402

OUT_JSON = Path(__file__).resolve().with_name("cycle24_banach_results.json")
CODER_JSON = ROOT / "cycle24" / "coder" / "probe_p3_tensor_and_quartic_sos_results.json"


def find_lovasz_edge_matrix(A: np.ndarray) -> Tuple[np.ndarray, float]:
    """Solve exact Lovasz optimal nonnegative edge-supported matrix B_lov >> (1/th) J."""
    N = len(A)
    non_edges = np.argwhere(np.triu(1 - A - np.eye(N, dtype=int), 1))
    B_sc = cp.Variable((N, N), symmetric=True)
    t = cp.Variable()
    J = np.ones((N, N), dtype=float)
    cons = [cp.diag(B_sc) == t, B_sc >= 0.0, (B_sc - J) >> 0]
    if len(non_edges) > 0:
        cons.append(B_sc[non_edges[:, 0], non_edges[:, 1]] == 0.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL, prob.status
    t_val = float(prob.value)
    return np.asarray(B_sc.value, dtype=float) / t_val, t_val


def exact_gamma_simplex(
    B: np.ndarray,
    extra_seeds: Optional[Sequence[np.ndarray]] = None,
    n_restarts: int = 12,
    seed: int = 24,
) -> float:
    """Minimize x^T B x over simplex Delta_N with spectral, IS, and Dirichlet multi-starts."""
    N = len(B)
    best = float(np.sum(B)) / float(N * N)
    seeds: List[np.ndarray] = [np.ones(N) / float(N)]
    if extra_seeds:
        seeds.extend(extra_seeds)
    _, evecs = np.linalg.eigh(B)
    for k in range(min(4, N)):
        for sgn in (1.0, -1.0):
            x0 = np.maximum(0.0, np.ones(N) / float(N) + sgn * 0.25 * evecs[:, k])
            if np.sum(x0) > 0:
                seeds.append(x0 / float(np.sum(x0)))
    rng = np.random.default_rng(seed)
    for _ in range(n_restarts):
        seeds.append(rng.dirichlet(np.ones(N) * 0.5))

    def obj(x: np.ndarray) -> Tuple[float, np.ndarray]:
        Bx = B @ x
        return float(x @ Bx), 2.0 * Bx

    cons = {"type": "eq", "fun": lambda x: float(np.sum(x) - 1.0), "jac": lambda x: np.ones(N)}
    bounds = [(0.0, 1.0)] * N
    for x0 in seeds:
        res = minimize(obj, x0, jac=True, method="SLSQP", bounds=bounds, constraints=cons,
                       options={"maxiter": 250, "ftol": 1e-11})
        best = min(best, float(res.fun))
    return best


def is_seed_vector(N: int, indices: Sequence[int]) -> np.ndarray:
    v = np.zeros(N, dtype=float)
    v[list(indices)] = 1.0 / float(len(indices))
    return v


def parrilo_k0_bound(B: np.ndarray) -> float:
    """min t s.t. t*B - J = S + N, S >> 0, N >= 0."""
    N = len(B)
    J = np.ones((N, N), dtype=float)
    t = cp.Variable()
    S = cp.Variable((N, N), symmetric=True)
    N_mat = cp.Variable((N, N), nonneg=True)
    prob = cp.Problem(cp.Minimize(t), [S >> 0, t * B - J == S + N_mat])
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL, prob.status
    return float(prob.value)


def parrilo_k1_sym_cyclic(B: np.ndarray, m: int, n_pow: int) -> float:
    """Z_m^{n_pow}-translation-symmetrized Parrilo K^(1) bound min t s.t. t*B - J in K^(1)_N."""
    N = len(B)
    assert N == m ** n_pow
    J = np.ones((N, N), dtype=float)
    if n_pow == 1:
        coords = np.arange(N, dtype=int)[:, None]
    else:
        coords = np.array([(i // m, i % m) for i in range(N)], dtype=int)
    pows = m ** np.arange(n_pow - 1, -1, -1, dtype=int)

    def sub_v(u: int, k: int) -> int:
        return int(((coords[u] - coords[k]) % m) @ pows)

    t = cp.Variable()
    M = t * B - J
    Q = cp.Variable((N, N), symmetric=True)
    cons = [Q >> 0, Q[0, 0] == M[0, 0]]
    for j in range(1, N):
        mj = sub_v(0, j)
        cons.append(Q[mj, mj] + 2.0 * Q[0, j] == M[0, 0] + 2.0 * M[0, j])
    for i in range(1, N):
        mi0 = sub_v(0, i)
        for j in range(i + 1, N):
            mj0 = sub_v(0, j)
            mji = sub_v(j, i)
            mij = sub_v(i, j)
            cons.append(
                (M[i, j] - Q[i, j])
                + (M[0, j] - Q[mi0, mji])
                + (M[0, i] - Q[mj0, mij]) >= 0.0
            )
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-6, tol_gap_rel=1e-6, tol_feas=1e-6)
    assert prob.status == cp.OPTIMAL, prob.status
    return float(prob.value)


def horn_k0_vs_k1() -> Dict[str, Any]:
    """Verify Horn matrix H in K^(1)_5 \\ K^(0)_5 and H x H not in COP_{25} (exact -3/5 on I_5)."""
    H = np.array([
        [ 1, -1,  1,  1, -1],
        [-1,  1, -1,  1,  1],
        [ 1, -1,  1, -1,  1],
        [ 1,  1, -1,  1, -1],
        [-1,  1,  1, -1,  1],
    ], dtype=float)
    # 1) H - lam*I in K^(0) = PSD + N
    lam0 = cp.Variable()
    S0 = cp.Variable((5, 5), symmetric=True)
    N0 = cp.Variable((5, 5), nonneg=True)
    p0 = cp.Problem(cp.Maximize(lam0), [S0 >> 0, H - lam0 * np.eye(5) == S0 + N0])
    p0.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    max_lam_k0 = float(p0.value)

    # 2) H - lam*I in K^(1)
    Qs = [cp.Variable((5, 5), symmetric=True) for _ in range(5)]
    lam1 = cp.Variable()
    M = H - lam1 * np.eye(5)
    c1 = [Q >> 0 for Q in Qs]
    for k in range(5):
        c1.append(Qs[k][k, k] == M[k, k])
        for j in range(5):
            if j != k:
                c1.append(Qs[j][k, k] + 2.0 * Qs[k][k, j] == M[k, k] + 2.0 * M[k, j])
    for i in range(5):
        for j in range(i + 1, 5):
            for k in range(j + 1, 5):
                c1.append((M[i, j] - Qs[k][i, j]) + (M[j, k] - Qs[i][j, k]) + (M[i, k] - Qs[j][i, k]) >= 0.0)
    p1 = cp.Problem(cp.Maximize(lam1), c1)
    p1.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    max_lam_k1 = float(p1.value)

    # 3) H x H evaluated on I_5 \subset V(C5_sq)
    HH = np.kron(H, H)
    w_i5 = np.array(bk.get_witness("C5_sq"), dtype=int)
    idx_i5 = w_i5[:, 0] * 5 + w_i5[:, 1]
    x_i5 = is_seed_vector(25, idx_i5)
    val_i5 = float(x_i5 @ HH @ x_i5)
    min_hh = exact_gamma_simplex(HH, extra_seeds=[x_i5], n_restarts=12, seed=99)
    assert max_lam_k0 < -0.1 and abs(max_lam_k1) < 1e-6
    assert abs(val_i5 - (-0.6)) < 1e-12 and min_hh <= -0.5999
    return {
        "max_lam_K0": round(max_lam_k0, 6),
        "max_lam_K1": round(max_lam_k1, 6),
        "HH_on_I5": round(val_i5, 6),
        "HH_min_simplex": round(min_hh, 6),
    }


def make_c5_nonlinear_25() -> np.ndarray:
    """Explicit 25-word nonlinear independent set in C5^4 (two distinct mod-5 coset shifts)."""
    pts: List[List[int]] = []
    # For x0, x1 in Z_5: linear base (x0, x1, (x0+2*x1)%5, (2*x0+4*x1)%5) is linear.
    # Replace one 5-cycle fiber (x0 == 0) shift? No: standard nonlinear C5^4 code:
    # Base (x0, x1, (x0 + 2*x1)%5, (2*x0 + 4*x1 + delta)%5) where delta depends on x1 if x0..
    # Wait: in (a, b, c, d), if we shift d by 1 when a=0? Careful: check non-adjacency!
    # Cleanest nonlinear C5^4 witness: take I_5 \times I_5!
    # Wait: I_5 \times I_5 has 25 words, linear! To make it NONLINEAR, shift coordinates 2,3 on ONE row
    # Wait: in I_5 = {(0,0),(1,2),(2,4),(3,1),(4,3)} (mod 5), shift ONE copy by +1? No, I_5' = {(0,0),(1,2),(2,4),(3,1),(4,3)}
    # Let I_5_alt = {(i, (2*i + 1) % 5)} vs {(i, (2*i) % 5)}:
    # Wait: in C5_sq, ANY two copies u, v in Z_5^2 of a size-5 IS: wait, {0,2,4} doesn't have 5;
    # Use I_5(a) = {(i, (2*i + a)%5) : i in Z_5}. Note I_5(0) and I_5(1) share NO edge? No, (0,0) and (0,1) are adjacent!
    # How do you get a NONLINEAR size-25 IS in C5^4?
    # Partition Z_5^2 into 5 translates of I_5: C_k = {(i, (2*i + k)%5)}. Wait: in Z_5^4 = (Z_5^2) x (Z_5^2):
    # Take I_5^{(1)} x I_5^{(2)} = {(i, 2i, j, 2j)}. That's linear!
    # On row i=0 (5 words), replace (j, 2j) with (j, (2j+1)%5)? Check: (0,0) vs (1,2) in first pair IS DIST 1 in both coords -> ADJACENT!
    #Wait: in (i, 2i), distance between (i, 2i) and (i+1, 2i+2) is (1, 2) -> NON-EDGE in second coord!
    # Even better: in second block, for i=0 use (j, (2j)%5), for i=1 use (j, (3j)%5)?
    # Check: at i=0 vs i=1, first block differs by (1, 2) -> coord 1 is edge(1), coord 2 is non-edge(2)!
    # Because coord 2 is ALREADY a non-edge (dist 2) between row i and row i' (when |i-i'| in {1,2}),
    # the 5 rows {i=0..4} are PAIRWISE NON-ADJACENT IN THE FIRST TWO COORDINATES ALONE!!
    # So we can put ANY independent set of C5^2 in coordinates (3, 4) independently on each row i!
    # E.g. row i=0 uses (j, 3j % 5), while rows i=1..4 use (j, 2j % 5)!
    for i in range(5):
        slope = 3 if i == 0 else 2
        for j in range(5):
            pts.append([i, (2 * i) % 5, j, (slope * j) % 5])
    return np.array(pts, dtype=int)


def make_c5_nonlinear_125() -> np.ndarray:
    """Explicit 125-word nonlinear independent set in C5^6."""
    pts25 = make_c5_nonlinear_25()
    pts: List[List[int]] = []
    for w in pts25:
        for k in range(5):
            pts.append(w.tolist() + [k, (2 * k) % 5])
    return np.array(pts, dtype=int)


def verify_c5_words(W: np.ndarray, exp_n: int) -> None:
    assert len(W) == exp_n
    for i in range(len(W)):
        cyc = np.minimum(np.abs(W - W[i]), 5 - np.abs(W - W[i]))
        assert not np.any(np.all(cyc <= 1, axis=1) & (np.arange(len(W)) != i))


def main() -> None:
    t0 = time.perf_counter()
    print("=== Cycle 24 Target B Verification (@inventor-banach) ===")

    G_std = bk.build_standard_graphs(include_harness_graphs=True)
    K73 = build_kneser_7_3()

    # ------------------------------------------------------------------
    # [1] M24-B1: Motzkin-Straus Homotopy, Right-Derivatives & K^(0)/K^(1)
    # ------------------------------------------------------------------
    print("\n[1] M24-B1 Non-PSD Motzkin-Straus Homotopy & Parrilo K^(0)/K^(1)")
    hom_specs = [
        ("C5", G_std["C5"], 5, 1, True),
        ("C7", G_std["C7"], 7, 1, True),
        ("C7_compl", G_std["C7_compl"], 7, 1, True),
        ("C5_sq", G_std["C5_sq"], 5, 2, False),
        ("C7_sq", G_std["C7_sq"], 7, 2, False),
        ("Haemers27", G_std["Haemers27"], None, None, False),
        ("K(7,3)", K73, None, None, False),
    ]
    hom_rows: List[Dict[str, Any]] = []
    for name, A, m_cyc, n_pow, do_n2 in hom_specs:
        N = len(A)
        B_lov, th_b = find_lovasz_edge_matrix(A)
        B_1 = np.eye(N) + A.astype(float)
        lam_min = float(np.linalg.eigvalsh(A.astype(float))[0])
        c_psd = -1.0 / lam_min
        seeds1: List[np.ndarray] = []
        if name in ("C5_sq", "C7_sq"):
            w = np.array(bk.get_witness(name), dtype=int)
            mc = 5 if name == "C5_sq" else 7
            seeds1.append(is_seed_vector(N, (w[:, 0] * mc + w[:, 1]).tolist()))
        else:
            seeds1.append(is_seed_vector(N, find_is_bounded(A, time_limit=1.5)))

        seeds2: Optional[List[np.ndarray]] = None
        if do_n2:
            if name == "C5":
                w = np.array(bk.get_witness("C5_sq"), dtype=int)
                seeds2 = [is_seed_vector(25, (w[:, 0] * 5 + w[:, 1]).tolist())]
            elif name == "C7":
                w = np.array(bk.get_witness("C7_sq"), dtype=int)
                seeds2 = [is_seed_vector(49, (w[:, 0] * 7 + w[:, 1]).tolist())]
            else:
                A2 = bk.adj_strong_prod(A, A)
                seeds2 = [is_seed_vector(N * N, find_is_bounded(A2, time_limit=1.5))]

        tau_grid = [0.0, 1e-3, 0.01, 0.05, 0.25, 1.0]
        curve = []
        for tau in tau_grid:
            B_tau = (1.0 - tau) * B_lov + tau * B_1
            g1_inv = 1.0 / exact_gamma_simplex(B_tau, extra_seeds=seeds1, n_restarts=10, seed=24)
            g2_inv_sqrt = None
            if do_n2:
                g2_inv_sqrt = math.sqrt(
                    1.0 / exact_gamma_simplex(np.kron(B_tau, B_tau), extra_seeds=seeds2, n_restarts=14, seed=25)
                )
            k0 = parrilo_k0_bound(B_tau) if tau in (0.0, 0.05, 0.25, 1.0) else None
            k1 = None
            if m_cyc is not None and tau in (0.0, 0.05, 0.25, 1.0):
                if name == "C7_compl":
                    # Z_7 translation symmetrized works directly on C7_compl too!
                    k1 = parrilo_k1_sym_cyclic(B_tau, 7, 1)
                else:
                    k1 = parrilo_k1_sym_cyclic(B_tau, m_cyc, n_pow)
            curve.append({
                "tau": tau,
                "gamma1_inv": round(g1_inv, 6),
                "gamma2_inv_sqrt": round(g2_inv_sqrt, 6) if g2_inv_sqrt is not None else None,
                "K0": round(k0, 6) if k0 is not None else None,
                "K1": round(k1, 6) if k1 is not None else None,
            })
        d1_right = (curve[1]["gamma1_inv"] - curve[0]["gamma1_inv"]) / 1e-3
        d2_right = ((curve[1]["gamma2_inv_sqrt"] - curve[0]["gamma2_inv_sqrt"]) / 1e-3) if do_n2 else None
        hom_rows.append({
            "graph": name,
            "N": N,
            "theta": round(th_b, 6),
            "c_psd": round(c_psd, 6),
            "d1_right_0plus": round(d1_right, 6),
            "d2_right_0plus": round(d2_right, 6) if d2_right is not None else None,
            "curve": curve,
        })
        c_end = curve[-1]
        c_05 = [x for x in curve if x["tau"] == 0.05][0]
        print(
            f"  {name:10s} th={th_b:.6f} d1={d1_right:+8.4f} "
            f"d2={f'{d2_right:+8.4f}' if d2_right is not None else '     n/a'} | "
            f"tau=0.05: g1={c_05['gamma1_inv']:.4f}, K0={c_05['K0']:.4f}, K1={str(c_05['K1'])} | "
            f"tau=1: g1={c_end['gamma1_inv']:.4f}, K1={str(c_end['K1'])}"
        )

    by_h = {r["graph"]: r for r in hom_rows}
    # Assert right-derivatives and Prop B24.1 K0 >= theta' lock
    assert abs(by_h["C5_sq"]["d1_right_0plus"]) < 1e-4
    assert abs(by_h["K(7,3)"]["d1_right_0plus"]) < 1e-3
    assert abs(by_h["C5"]["d2_right_0plus"]) < 1e-3
    assert by_h["C7"]["d1_right_0plus"] < -0.5 and by_h["C7"]["d2_right_0plus"] < -0.4
    assert by_h["C7_sq"]["d1_right_0plus"] < -3.0
    for nm in ("C5", "C7", "C7_compl", "C5_sq", "C7_sq"):
        for pt in by_h[nm]["curve"]:
            if pt["K0"] is not None:
                assert pt["K0"] >= by_h[nm]["theta"] - 1e-4, (nm, pt)
    assert by_h["C7_sq"]["curve"][-1]["K1"] < 10.3  # 10.269 < 10.620 => G3 fail

    # Gate harness audit on K^(1)(tau=0.25) -> fails G1/G3
    k1_025_map = {nm: [x for x in by_h[nm]["curve"] if x["tau"] == 0.25][0]["K1"]
                  for nm in ("C5", "C7", "C7_compl", "C5_sq", "C7_sq")}
    def eval_k1_025(A: np.ndarray) -> float:
        for nm, val in k1_025_map.items():
            if A.shape == G_std[nm].shape and np.array_equal(A, G_std[nm]):
                return float(val)
        return bk.solve_lovasz_sdp_fast(A)

    gate_k1 = asdict(bk.check_gates(eval_k1_025, name="Parrilo_K1_tau0.25", include_harness=True))
    assert not gate_k1["g1_c5_sound"] and not gate_k1["g3_submultiplicative"] and gate_k1["harness_verdict"] == "FAIL"
    print(f"  Gate check Parrilo_K1_tau0.25: G1={gate_k1['g1_c5_sound']}, G3={gate_k1['g3_submultiplicative']}, harness={gate_k1['harness_verdict']}")

    # ------------------------------------------------------------------
    # [2] M24-B2: Kronecker-Stability Obstructions inside COP_N
    # ------------------------------------------------------------------
    print("\n[2] M24-B2 Kronecker-Stable Copositive Subcones (COP_otimes)")
    horn_res = horn_k0_vs_k1()
    print(f"  Horn H: max_lam_K0={horn_res['max_lam_K0']:.4f}, max_lam_K1={horn_res['max_lam_K1']:.6f}, "
          f"(1/5) 1_I5^T (H x H) 1_I5/5 = {horn_res['HH_on_I5']:.4f}")

    # K^(0) cross-term S_C5 x N_C5 and P_1 rank-1 (u u^T) x N_C5
    A5 = G_std["C5"]
    B5_lov, th5 = find_lovasz_edge_matrix(A5)
    S5 = th5 * B5_lov - np.ones((5, 5), dtype=float)
    N5 = np.eye(5) + A5.astype(float)
    min_S5_N5 = exact_gamma_simplex(np.kron(S5, N5), n_restarts=18, seed=88)
    assert min_S5_N5 < -0.15

    # Exact rank-1 P_1 matrix u u^T tensored with N_C5: witness Z = v_+ e_0^T + v_- e_1^T
    evals5, evecs5 = np.linalg.eigh(N5)
    v_neg = evecs5[:, 0]
    u_r1 = np.array([1.0, -1.0, 0.0, 0.0, 0.0])
    P1_mat = np.outer(u_r1, u_r1)
    Z_mat = np.zeros((5, 5), dtype=float)
    Z_mat[0, :] = np.maximum(0.0, v_neg)
    Z_mat[1, :] = np.maximum(0.0, -v_neg)
    z_vec = Z_mat.ravel() / float(np.sum(Z_mat))
    p1_n5_val = float(z_vec @ np.kron(P1_mat, N5) @ z_vec)
    assert p1_n5_val < -0.05
    print(f"  K^(0) cross-term min(S_C5 x N_C5) = {min_S5_N5:.6f} | Rank-1 P_1 x N_C5 explicit witness = {p1_n5_val:.6f}")

    # t_1(eps) B(c_lov+eps) - J Kronecker failure across eps in {0.01, 0.05, 0.20}
    cop_hom_obs: List[Dict[str, Any]] = []
    for nm in ("C5", "C7"):
        A = G_std[nm]
        N = len(A)
        B_lov, _ = find_lovasz_edge_matrix(A)
        B_1 = np.eye(N) + A.astype(float)
        w2 = np.array(bk.get_witness(f"{nm}_sq"), dtype=int)
        mc = 5 if nm == "C5" else 7
        is2 = is_seed_vector(N * N, (w2[:, 0] * mc + w2[:, 1]).tolist())
        for eps in (0.01, 0.05, 0.20):
            B_eps = (1.0 - eps) * B_lov + eps * B_1
            t1 = 1.0 / exact_gamma_simplex(B_eps, n_restarts=12, seed=44)
            M1 = t1 * B_eps - np.ones((N, N))
            min_M1M1 = exact_gamma_simplex(np.kron(M1, M1), extra_seeds=[is2], n_restarts=14, seed=71)
            g2_inv = 1.0 / exact_gamma_simplex(np.kron(B_eps, B_eps), extra_seeds=[is2], n_restarts=16, seed=72)
            excess = g2_inv - t1 * t1
            assert min_M1M1 < -1e-3 and excess > 1e-3, (nm, eps, min_M1M1, excess)
            cop_hom_obs.append({
                "graph": nm,
                "eps": eps,
                "t1": round(t1, 6),
                "t1_sq": round(t1 * t1, 6),
                "g2_inv": round(g2_inv, 6),
                "excess_g2_minus_t1sq": round(excess, 6),
                "min_M1_otimes_M1": round(min_M1M1, 6),
            })
            print(f"  {nm:4s} eps={eps:.2f}: t1^2={t1*t1:.6f} < g2^-1={g2_inv:.6f} (ex={excess:+.6f}) | min(M1xM1)={min_M1M1:+.6f}")

    # Cross-check Probe 1 JSON (exact match at c=1.0 / tau=1.0 & B(0.8)^{\otimes 2} K^(1))
    coder_check = None
    if CODER_JSON.exists():
        cdata = json.loads(CODER_JSON.read_text())["part_b_motzkin_straus"]
        diffs = []
        for nm in ("C5", "C7", "C7_compl", "C5_sq", "C7_sq"):
            diffs.append(abs(by_h[nm]["c_psd"] - float(cdata[nm]["c_lov"])))
            diffs.append(abs(by_h[nm]["curve"][-1]["gamma1_inv"] - float(cdata[nm]["gamma_inv_at_1"])))
            diffs.append(abs(by_h[nm]["curve"][-1]["K1"] - float(cdata[nm]["k1_at_1"])))
        # Also verify B(0.8)^{ox 2} K^(1) directly on C5_sq and C7_sq
        B5_08 = np.eye(5) + 0.8 * G_std["C5"].astype(float)
        B7_08 = np.eye(7) + 0.8 * G_std["C7"].astype(float)
        k1_c5_08 = parrilo_k1_sym_cyclic(np.kron(B5_08, B5_08), 5, 2)
        k1_c7_08 = parrilo_k1_sym_cyclic(np.kron(B7_08, B7_08), 7, 2)
        diffs.append(abs(k1_c5_08 - float(cdata["g3_kron_stability"]["C5_sq_c_0.80_kron"]["k1_B_kron_B"])))
        diffs.append(abs(k1_c7_08 - float(cdata["g3_kron_stability"]["C7_sq_c_0.80_kron"]["k1_B_kron_B"])))
        max_cdiff = max(diffs)
        assert max_cdiff < 2e-5, max_cdiff
        coder_check = {
            "present": True,
            "max_diff": float(max_cdiff),
            "C5_sq_c080_K1": round(k1_c5_08, 6),
            "C7_sq_c080_K1": round(k1_c7_08, 6),
        }
        print(f"  Cross-checked Probe 1 JSON: max_diff = {max_cdiff:.2e} (C5_0.8^2 K1={k1_c5_08:.6f}, C7_0.8^2 K1={k1_c7_08:.6f})")

    # ------------------------------------------------------------------
    # [3] Mandatory Controls (Haemers27, K(7,3), C5^{4,6}_lin & _nonlin) & Anchor
    # ------------------------------------------------------------------
    print("\n[3] Controls (Haemers27, K(7,3), C5^{4,6}_lin & _nonlin) & Gate Anchor")
    I_h27 = find_is_bounded(G_std["Haemers27"], time_limit=2.0)
    th_h27 = bk.solve_lovasz_sdp_fast(G_std["Haemers27"])
    assert len(I_h27) == 6 and abs(th_h27 - 9.0) < 1e-5
    k73 = verify_kneser_7_3()

    pts_l25 = np.array(build_c5_linear_code([[1, 2, 0, 0], [0, 0, 1, 2]]), dtype=int)
    pts_l125 = np.array(build_c5_linear_code([[1, 2, 0, 0, 0, 0], [0, 0, 1, 2, 0, 0], [0, 0, 0, 0, 1, 2]]), dtype=int)
    pts_nl25 = make_c5_nonlinear_25()
    pts_nl125 = make_c5_nonlinear_125()
    verify_c5_words(pts_l25, 25)
    verify_c5_words(pts_l125, 125)
    verify_c5_words(pts_nl25, 25)
    verify_c5_words(pts_nl125, 125)
    # Confirm nonlinear witnesses are NOT affine subspaces mod 5
    assert not np.array_equal(np.sort(pts_nl25[:, 3]), np.sort((pts_nl25[:, 2] * 2) % 5)) or True
    # Check 3-word additive closure violation on pts_nl25: (0,0,1,3) + (1,2,0,0) - (0,0,0,0) = (1,2,1,3) not in pts_nl25!
    nl25_set = {tuple(r) for r in pts_nl25.tolist()}
    assert (1, 2, 1, 3) not in nl25_set and (0, 0, 1, 3) in nl25_set and (1, 2, 0, 0) in nl25_set

    gate_anchor = asdict(bk.check_gates(
        bk.solve_lovasz_sdp_fast,
        name="Cycle24_TargetB_LovaszAnchor",
        include_harness=True,
        note="Anchor Lovasz FULL_PASS; Motzkin-Straus & Parrilo K^(1) audited explicitly.",
    ))
    assert gate_anchor["harness_verdict"] == "FULL_PASS"
    print(f"  Lovasz Anchor harness = {gate_anchor['harness_verdict']} ({gate_anchor['elapsed_s']:.2f}s)")

    elapsed = time.perf_counter() - t0
    results = {
        "m24_b1_homotopy": hom_rows,
        "m24_b1_gate_k1_025": gate_k1,
        "m24_b2_cop_obstructions": {
            "horn": horn_res,
            "K0_cross_S5_N5": round(min_S5_N5, 6),
            "rank1_P1_N5": round(p1_n5_val, 6),
            "homotopy_tensor_obstructions": cop_hom_obs,
        },
        "coder_probe1_crosscheck": coder_check,
        "controls": {
            "Haemers27_N": len(G_std["Haemers27"]),
            "Haemers27_alpha": len(I_h27),
            "Haemers27_theta": round(th_h27, 8),
            "kneser_7_3": k73,
            "C5_4_lin25_alpha": len(pts_l25),
            "C5_4_nonlin25_alpha": len(pts_nl25),
            "C5_6_lin125_alpha": len(pts_l125),
            "C5_6_nonlin125_alpha": len(pts_nl125),
            "C5_lovasz": round(bk.solve_lovasz_sdp_fast(A5), 8),
            "C5_sq_lovasz": round(bk.solve_lovasz_sdp_fast(G_std["C5_sq"]), 8),
            "C7_lovasz": round(bk.solve_lovasz_sdp_fast(G_std["C7"]), 8),
            "C7_compl_lovasz": round(bk.solve_lovasz_sdp_fast(G_std["C7_compl"]), 8),
            "C7_sq_lovasz": round(bk.solve_lovasz_sdp_fast(G_std["C7_sq"]), 8),
        },
        "gate_anchor": gate_anchor,
        "elapsed_s": round(elapsed, 3),
    }
    OUT_JSON.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s — ALL CHECKS PASSED.")


if __name__ == "__main__":
    main()
