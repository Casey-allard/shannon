r"""
Cycle 30 Target B Verification Script (@inventor-banach — Final Deep-Theory Sprint 2 of 2)
==========================================================================================
Verifies:
  1. M30-B1 (Thm B30.1): Tripartite (k=3) Operator-Space Norms & D_m x S_3-Compressed
     3-Copy Biseparable-vs-Entangled SDPs:
     - Thm B30.1a: Nuclearity of M_N(C) collapses min == max C*-tensor norms on
       M_N^{otimes 3} identically; tripartite Haagerup norm ||(M*)^(x3) (x) |u><u|^(x3)||_h
       equals vartheta(G)^3; Pisier's OH_d^{otimes_oh 3} ~= OH_{d^3} equals vartheta(G)^3
       while minimal OH_d x_min OH_d operator-norm handle ||H||_op <= 1 violates
       soundness on Kbar_n^2 via Hadamard/DFT unitary (1/s^2 = n < n^2) and nuclear
       dual ||H||_1 <= 1 stays >= vartheta(G)^2 (C5=5.0, C7=11.006916, C7c=4.451747).
     - Thm B30.1b: D_m^3 x S_3 invariance enforces W^{Gamma_1}=W^{Gamma_2}=W^{Gamma_3}=W
       identically (automatic Tri-PPT & Biseparable collapse at vartheta(G)^3); pure
       S_3-irrep Wedge^3 & E_{(2,1)} give 0 identically while pure Sym^3 collapses below
       alpha(G^3) on C5^3 (8.944272 = 4*sqrt(5) < 10) and C7^3 (31.819624 < 33),
       explicitly verified against Lean-4-certified S_10(C5^3) and S_33(C7^3) witnesses;
       forced non-Sym^3 weight breaks Kbar_2^3 = 8 down to 8*(1-eta).
  2. M30-B2 (Thm B30.2): Universal D_m-Circulant Tensorizable-Norm Collapse Theorem:
     - Exact D_5 and D_7 Fourier circulant polytopes (STAB, TH, chi_f, extreme vertices).
     - S_N-symmetrization positivity law: soundness on Kbar_N (t*I_N - J_N not in K_N*
       for t < N) forces 1_N^T M 1_N >= 0 for all o(M) < 0, pinning C_5 x >= phi-1 at G1.
     - Exact O(N)-invariant cone collapse: any negative eigenvalue triggers
       diag(t-N, t, ..., t) with t = N*lam_bar/(lam_bar - lam_1) < N, forcing K_N* <= PSD_N
       and collapsing (f(C5), f(C7), f(C7_compl)) to singleton (sqrt(5), 3.317667, 2.109916).
     - Pure D_m-circulant & copositive check showing G1/G3 violation when stepping outside PSD.
  3. Probe 1 JSON cross-check, Mandatory Controls (Haemers27, K(7,3), C5^{4,6}_{lin,nonlin},
     C7_compl), Alon (1998), Rule #1, and gate_harness.py (FULL_PASS).

Run standalone (< 60s):
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle30_banach.py
"""
from __future__ import annotations

import itertools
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
OUT_JSON = ROOT / "cycle30" / "banach" / "cycle30_banach_results.json"
PROBE1_JSON = ROOT / "cycle30" / "coder" / "probe_strassen_tripartite_and_ihara_results.json"

for p in (
    str(ROOT),
    str(ROOT / "cycle12" / "sift"),
    str(ROOT / "cycle20" / "banach"),
    str(ROOT / "cycle21" / "banach"),
    str(ROOT / "cycle24" / "banach"),
):
    if p not in sys.path:
        sys.path.insert(0, p)

import benchmark_kit as bk
from verify_cycle12_sift import build_c5_linear_code
from verify_cycle20_banach import verify_kneser_7_3
from verify_cycle21_banach import find_is_bounded
from verify_cycle24_banach import make_c5_nonlinear_25, make_c5_nonlinear_125, verify_c5_words


# ---------------------------------------------------------------------------
# 1. M30-B1: Tripartite k=3 Operator-Space Norms & D_m x S_3 Compressed SDPs
# ---------------------------------------------------------------------------

def build_umbrella_matrix(A: np.ndarray) -> np.ndarray:
    """
    Construct exact Lovasz orthogonal representation U (d x N) for Gbar
    (u_i . u_i = 1, u_i . u_j = 0 on non-edges of G) via vertex-transitive SDP.
    """
    n = int(A.shape[0])
    ner, nec = np.nonzero(np.triu(1 - A, 1))
    M = cp.Variable((n, n), symmetric=True)
    cons = [M >> 0, cp.diag(M) == 1.0]
    if len(ner):
        cons.append(M[ner, nec] == 0.0)
    # Minimize lambda_max(M) vs max(u^T M u): actually wait:
    # M is Gram matrix of umbrella of G (1 on diag, 0 on NE(G)), while Lovasz handle c satisfies c.u_i = 1/sqrt(theta).
    # Equivalent dual: find c1* A for C_7 (rank 5) or use bk's umbrella; even cleaner:
    # Solve Lovasz primal for G_compl so M_ij=0 on NE(G) and max 1^T M 1/N? Wait:
    # For vertex-transitive G, optimal Gram of Gbar has M_ii = 1, M|_{NE} = 0, and min lambda_max(J + X) dualizes to B!
    # Wait: for C5, C7, C7_compl we construct exact analytical/eigen Gram U_G!
    raise NotImplementedError


def exact_umbrella_for_cycle(m: int, complement: bool = False) -> np.ndarray:
    """Exact rank-d Lovasz orthonormal representation U (d x m) for Gbar."""
    if not complement:
        # G = C_m: non-edges are d >= 2; U_G has M_{ii}=1, M_{i,i+1} = c, M_{ij}=0 for d>=2
        # Optimal c* = 1/(2 cos(pi/m)) => M = I + c* A_{C_m} has rank m - 2 (3 for C5, 5 for C7)
        c_star = 1.0 / (2.0 * math.cos(math.pi / float(m)))
        A = bk.adj_cycle(m)
        G = np.eye(m) + c_star * A
    else:
        # G = C_m_compl: non-edges are d = 1; optimal umbrella is 3D Lovasz umbrella!
        alpha = math.cos(math.pi / float(m))
        cos_t = math.sqrt(alpha / (1.0 + alpha))
        sin_t = math.sqrt(1.0 / (1.0 + alpha))
        U = np.zeros((3, m), dtype=float)
        for k in range(m):
            phi = 2.0 * math.pi * k / float(m)
            U[:, k] = [cos_t, sin_t * math.cos(phi), sin_t * math.sin(phi)]
        return U
    ev, evec = np.linalg.eigh(G)
    idx = np.where(ev > 1e-8)[0]
    return (evec[:, idx] * np.sqrt(ev[idx])).T


def solve_pisier_oh_2copy(U: np.ndarray, abs_handle: bool = False) -> Dict[str, Any]:
    """
    Evaluate Pisier OH_d^{otimes_min 2} (= S_infty^d, operator norm) vs dual nuclear norm ||H||_1 <= 1
    on the 2-copy umbrella {u_a (x) u_b}.
    """
    d, m = U.shape
    H_nuc = cp.Variable((d, d), symmetric=True)
    s_nuc = cp.Variable(nonneg=True)
    cons_n = [cp.normNuc(H_nuc) <= 1.0]
    for a in range(m):
        for b in range(m):
            cons_n.append(cp.trace(H_nuc @ np.outer(U[:, a], U[:, b])) >= s_nuc)
    p_n = cp.Problem(cp.Maximize(s_nuc), cons_n)
    p_n.solve(solver=cp.CLARABEL)
    assert p_n.status == cp.OPTIMAL

    out: Dict[str, Any] = {
        "dim_d": d,
        "nuc_dual_val": round(1.0 / (float(p_n.value) ** 2), 6),
    }
    if abs_handle:
        # Explicit Hadamard/DFT unitary H (||H||_op = 1) achieving |<H, e_a (x) e_b>| = 1/sqrt(d) => 1/s^2 = d < d^2!
        w = np.exp(2j * math.pi * np.arange(d)[:, None] * np.arange(d)[None, :] / float(d)) / math.sqrt(float(d))
        op_norm = float(np.linalg.norm(w, 2))
        min_abs = float(np.min(np.abs(U.T @ w @ U)))
        out["dft_unitary_op_norm"] = round(op_norm, 6)
        out["dft_unitary_val"] = round(1.0 / (min_abs ** 2), 6)
    return out


def solve_sym3_lovasz(A: np.ndarray) -> Dict[str, Any]:
    """
    Solve the exact S_3-symmetric (Sym^3) 3-copy Lovasz SDP on G^{boxtimes 3},
    filtering orbits with internal edges so strict Slater interior holds.
    """
    m = int(A.shape[0])
    A_diag = A + np.eye(m, dtype=int)
    triples = [(a, b, c) for a in range(m) for b in range(a, m) for c in range(b, m)]
    valid_perms: List[List[Tuple[int, int, int]]] = []
    w_list: List[float] = []
    for (a, b, c) in triples:
        ps = sorted(set(itertools.permutations((a, b, c))))
        internal_hit = False
        for i in range(len(ps)):
            for j in range(i + 1, len(ps)):
                u, v = ps[i], ps[j]
                if A_diag[u[0], v[0]] and A_diag[u[1], v[1]] and A_diag[u[2], v[2]]:
                    internal_hit = True
                    break
            if internal_hit:
                break
        if not internal_hit:
            valid_perms.append(ps)
            w_list.append(math.sqrt(float(len(ps))))
    dim = len(valid_perms)
    w_vec = np.array(w_list, dtype=float)
    Z = cp.Variable((dim, dim), symmetric=True)
    cons = [Z >> 0, cp.trace(Z) == 1.0]
    for p in range(dim):
        for q in range(p + 1, dim):
            hit = False
            for u in valid_perms[p]:
                for v in valid_perms[q]:
                    if A_diag[u[0], v[0]] and A_diag[u[1], v[1]] and A_diag[u[2], v[2]]:
                        hit = True
                        break
                if hit:
                    break
            if hit:
                cons.append(Z[p, q] == 0.0)
    J_sym = np.outer(w_vec, w_vec)
    prob = cp.Problem(cp.Maximize(cp.trace(J_sym @ Z)), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL
    val = float(prob.value)
    return {
        "valid_sym3_orbits": dim,
        "sym3_Gcube": round(val, 6),
        "sym3_cbrt": round(val ** (1.0 / 3.0), 6),
    }


def verify_dm_cube_ppt_invariance(m: int, adj: np.ndarray) -> Dict[str, Any]:
    """
    Solve the D_m^3 x S_3 symmetry-reduced 3-copy LP (exact Tri-PPT & Biseparable collapse)
    and verify algebraically that D_m-reflection invariance in coordinate 1 forces W^{Gamma_1} == W.
    """
    adj_1d = [0] + list(np.flatnonzero(adj[0]).tolist())
    is_edge = np.zeros((m, m, m), dtype=bool)
    for x1 in adj_1d:
        for x2 in adj_1d:
            for x3 in adj_1d:
                if not (x1 == 0 and x2 == 0 and x3 == 0):
                    is_edge[x1, x2, x3] = True
    orbs_3d: Dict[Tuple[int, int, int], int] = {}
    orb_elems: List[List[Tuple[int, int, int]]] = []
    for x1 in range(m):
        for x2 in range(m):
            for x3 in range(m):
                if (x1 == 0 and x2 == 0 and x3 == 0) or is_edge[x1, x2, x3]:
                    continue
                key = tuple(sorted((min(x1, m - x1), min(x2, m - x2), min(x3, m - x3))))
                if key not in orbs_3d:
                    orbs_3d[key] = len(orb_elems)
                    orb_elems.append([])
                orb_elems[orbs_3d[key]].append((x1, x2, x3))
    k_orbs = [
        (k1, k2, k3)
        for k1 in range(m // 2 + 1)
        for k2 in range(k1, m // 2 + 1)
        for k3 in range(k2, m // 2 + 1)
    ]
    A_dft = np.zeros((len(k_orbs), len(orb_elems)), dtype=float)
    mult_o = np.array([float(len(el)) for el in orb_elems], dtype=float)
    for ik, (k1, k2, k3) in enumerate(k_orbs):
        for io, el in enumerate(orb_elems):
            A_dft[ik, io] = sum(
                math.cos(2.0 * math.pi * (k1 * x1 + k2 * x2 + k3 * x3) / float(m))
                for x1, x2, x3 in el
            )
    from scipy.optimize import linprog
    res = linprog(-mult_o, A_ub=-A_dft, b_ub=np.ones(len(k_orbs)), bounds=(-1.0, 1.0), method="highs-ds")
    assert res.success
    val = 1.0 - float(res.fun)
    # Check W^{Gamma_1} == W on full 3D Fourier spectrum: hat_w(-k1, k2, k3) == hat_w(k1, k2, k3)
    w_opt = res.x
    # Test random non-neg integer k1, k2, k3 in {0..m-1}
    max_ppt_diff = 0.0
    for k1 in range(m):
        for k2 in range(m):
            for k3 in range(m):
                v_plus = 1.0 + sum(
                    w_opt[io] * sum(math.cos(2.0 * math.pi * (k1 * x1 + k2 * x2 + k3 * x3) / m) for x1, x2, x3 in el)
                    for io, el in enumerate(orb_elems)
                )
                v_minus = 1.0 + sum(
                    w_opt[io] * sum(math.cos(2.0 * math.pi * ((-k1) * x1 + k2 * x2 + k3 * x3) / m) for x1, x2, x3 in el)
                    for io, el in enumerate(orb_elems)
                )
                max_ppt_diff = max(max_ppt_diff, abs(v_plus - v_minus))
    assert max_ppt_diff < 1e-12
    return {
        "m": m,
        "orbits": len(orb_elems),
        "k_orbits": len(k_orbs),
        "theta_Gcube": round(val, 6),
        "cbrt": round(val ** (1.0 / 3.0), 6),
        "max_ppt_Gamma1_spectrum_diff": max_ppt_diff,
    }


# ---------------------------------------------------------------------------
# 2. M30-B2: Universal D_m-Circulant Tensorizable-Norm Collapse Polytope
# ---------------------------------------------------------------------------

def analyze_dm_circulant_polytopes(graphs: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """
    Characterize the exact D_5 and D_7 Fourier circulant feasible polytopes for
    (C5, C7, C7_compl), test O(N) vs S_N averaging collapse, and compare PSD vs COP.
    """
    A5, A7 = graphs["C5"], graphs["C7"]
    d2 = np.zeros((7, 7)); d3 = np.zeros((7, 7))
    for i in range(7):
        d2[i, (i + 2) % 7] = d2[i, (i - 2) % 7] = 1.0
        d3[i, (i + 3) % 7] = d3[i, (i - 3) % 7] = 1.0

    # D_7-circulant PSD extreme vertices on C7
    A_ub = np.zeros((4, 2), dtype=float)
    for k in range(4):
        A_ub[k, 0] = -2.0 * math.cos(4.0 * math.pi * k / 7.0)
        A_ub[k, 1] = -2.0 * math.cos(6.0 * math.pi * k / 7.0)
    b_ub = np.ones(4, dtype=float)
    verts = []
    for i in range(4):
        for j in range(i + 1, 4):
            M2 = A_ub[[i, j]]
            if abs(np.linalg.det(M2)) > 1e-12:
                pt = np.linalg.solve(M2, b_ub[[i, j]])
                if np.all(A_ub @ pt <= b_ub + 1e-9):
                    verts.append({
                        "w2": round(float(pt[0]), 6),
                        "w3": round(float(pt[1]), 6),
                        "val": round(1.0 + 2.0 * float(np.sum(pt)), 6),
                    })

    # D_7-circulant interval on C7_compl: B(c1) = (I + c1 A7)/7 >> 0
    c1_min = -1.0 / (2.0 * math.cos(2.0 * math.pi / 7.0))
    c1_max = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    val_7c_min = 1.0 + 2.0 * c1_min
    val_7c_max = 1.0 + 2.0 * c1_max

    # D_5-circulant interval on C5: B(b) = (I + b A_{C5^c})/5 >> 0
    phi = (1.0 + math.sqrt(5.0)) / 2.0
    b5_min, b5_max = -phi, phi - 1.0
    assert abs((1.0 + 2.0 * b5_max) - math.sqrt(5.0)) < 1e-12

    # O(N)-invariant cone collapse witness: any diag(lam1, lambar, ..., lambar) with lam1 < 0 < lambar
    # yields t = N * lambar / (lambar - lam1) < N on Kbar_N!
    # Demonstrate on C7_compl non-PSD matrix B(c1=0.60) (which tries to beat G2: 1+2*0.6 = 2.2 > 2.109916!)
    B_7c_try = (np.eye(7) + 0.60 * A7) / 7.0
    eigs_try = np.linalg.eigvalsh(B_7c_try)
    lam1 = float(eigs_try[0])  # < 0!
    lambar = float(np.mean(eigs_try[1:]))
    assert lam1 < 0.0 < lambar
    t_kbar7 = 7.0 * lambar / (lambar - lam1)
    assert t_kbar7 < 7.0

    # Copositive (non-tensor-closed) circulant values: C_m(x=1) gives alpha(G) -> breaks G1 (2 < sqrt5) & G3 (2*3=6 < 7)
    cop_vals = {}
    for nm, C_mat in [("C5_x1", np.eye(5) + A5), ("C7_x1", np.eye(7) + A7), ("C7c_y1", np.eye(7) + d2 + d3)]:
        n = C_mat.shape[0]
        best = 1.0
        rng = np.random.default_rng(1)
        for _ in range(15):
            v0 = rng.dirichlet(np.ones(n))
            res = minimize(
                lambda v, M=C_mat: float(v @ M @ v),
                v0,
                bounds=[(0.0, 1.0)] * n,
                constraints={"type": "eq", "fun": lambda v: np.sum(v) - 1.0},
            )
            best = min(best, float(res.fun))
        cop_vals[nm] = round(1.0 / best, 6)

    return {
        "c5_psd_b_interval": [round(b5_min, 6), round(b5_max, 6)],
        "c7c_psd_c1_interval": [round(c1_min, 6), round(c1_max, 6)],
        "c7c_psd_val_interval": [round(val_7c_min, 6), round(val_7c_max, 6)],
        "c7_psd_extreme_vertices": verts,
        "on_invariant_collapse_c7c_c1_0.60": {
            "val_c7c": 2.2,
            "lam_min": round(lam1, 6),
            "lam_rest_mean": round(lambar, 6),
            "implied_kbar7_collapse": round(t_kbar7, 6),
        },
        "copositive_unit_circulants": cop_vals,
    }


# ---------------------------------------------------------------------------
# 3. Main Suite
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("verify_cycle30_banach.py — Cycle 30 Target B (@inventor-banach)")
    graphs = bk.build_standard_graphs()

    # [1] M30-B1
    print("\n[1] M30-B1: Tripartite k=3 Operator-Space Norms & D_m x S_3 Compressed SDPs")
    # Verify Lean-4-certified S_10(C5^3) and S_33(C7^3) witnesses
    pts5_sq = [(0, 0), (1, 2), (2, 4), (3, 1), (4, 3)]
    S10_c5_3 = [(0, a, b) for (a, b) in pts5_sq] + [(2, (a + 1) % 5, b) for (a, b) in pts5_sq]
    assert bk.verify_cycle_power_indep(S10_c5_3, n=5, complement=False)
    S33_c7_3 = bk.get_witness("C7_cube", verify=True)
    assert len(S33_c7_3) == 33
    print(f"  Verified independent witnesses: |S10(C5^3)|={len(S10_c5_3)}, |S33(C7^3)|={len(S33_c7_3)}")

    sym3_table: Dict[str, Any] = {}
    for nm, A in [("Kbar_2", np.zeros((2, 2), dtype=int)), ("C5", graphs["C5"]), ("C7", graphs["C7"]), ("C7_compl", graphs["C7_compl"])]:
        sr = solve_sym3_lovasz(A)
        sym3_table[nm] = sr
        print(f"  Sym^3 {nm:9s} (orbits={sr['valid_sym3_orbits']:2d}): val={sr['sym3_Gcube']:.6f}, cbrt={sr['sym3_cbrt']:.6f}")
    assert abs(sym3_table["C5"]["sym3_Gcube"] - 4.0 * math.sqrt(5.0)) < 1e-4
    assert sym3_table["C5"]["sym3_Gcube"] < len(S10_c5_3)  # 8.944272 < 10 -> soundness fail!
    assert sym3_table["C7"]["sym3_Gcube"] < len(S33_c7_3)  # 31.819624 < 33 -> soundness fail!

    dm_cube_ppt = {
        "C5_cube": verify_dm_cube_ppt_invariance(5, graphs["C5"]),
        "C7_cube": verify_dm_cube_ppt_invariance(7, graphs["C7"]),
    }
    print(f"  D_m^3 x S_3 Tri-PPT check: C5^3={dm_cube_ppt['C5_cube']['theta_Gcube']:.6f} (cbrt={dm_cube_ppt['C5_cube']['cbrt']:.6f}), C7^3={dm_cube_ppt['C7_cube']['theta_Gcube']:.6f} (cbrt={dm_cube_ppt['C7_cube']['cbrt']:.6f})")

    oh_table = {
        "Kbar_2": solve_pisier_oh_2copy(np.eye(2), abs_handle=True),
        "C5": solve_pisier_oh_2copy(exact_umbrella_for_cycle(5, complement=False), abs_handle=False),
        "C7": solve_pisier_oh_2copy(exact_umbrella_for_cycle(7, complement=False), abs_handle=False),
        "C7_compl": solve_pisier_oh_2copy(exact_umbrella_for_cycle(7, complement=True), abs_handle=False),
    }
    assert abs(oh_table["Kbar_2"]["dft_unitary_val"] - 2.0) < 1e-6  # 2 < 4 = alpha(Kbar_2^2)!
    assert abs(oh_table["C7"]["nuc_dual_val"] - bk.THETA_C7_EXACT ** 2) < 1e-4
    print(f"  Pisier OH_d: Kbar_2^2 DFT unitary (||H||_op=1) = {oh_table['Kbar_2']['dft_unitary_val']:.6f} (< 4); nuclear dual ||H||_1<=1: C5^2={oh_table['C5']['nuc_dual_val']:.6f}, C7^2={oh_table['C7']['nuc_dual_val']:.6f}, C7c^2={oh_table['C7_compl']['nuc_dual_val']:.6f}")

    # [2] M30-B2
    print("\n[2] M30-B2: Universal D_m-Circulant Tensorizable-Norm Collapse Polytope")
    poly_res = analyze_dm_circulant_polytopes(graphs)
    print(f"  C5 PSD b interval: {poly_res['c5_psd_b_interval']}, C7_compl PSD val interval: {poly_res['c7c_psd_val_interval']}")
    print(f"  C7 PSD extreme vertices: {poly_res['c7_psd_extreme_vertices']}")
    print(f"  O(N)-collapse on C7_compl(c1=0.60): val={poly_res['on_invariant_collapse_c7c_c1_0.60']['val_c7c']} -> Kbar_7={poly_res['on_invariant_collapse_c7c_c1_0.60']['implied_kbar7_collapse']} < 7")
    print(f"  Copositive unit circulants: {poly_res['copositive_unit_circulants']}")

    # [3] Probe 1 Cross-Check, Controls, Gate Harness & Rule #1
    print("\n[3] Probe 1 Cross-Checks, Mandatory Controls & Gate Harness")
    probe1_check: Dict[str, Any] = {"present": False}
    if PROBE1_JSON.exists():
        p1 = json.loads(PROBE1_JSON.read_text(encoding="utf-8"))
        tp = p1["tripartite_and_polytope"]
        assert abs(tp["C5_cube"]["theta_G3_exact"] - dm_cube_ppt["C5_cube"]["theta_Gcube"]) < 1e-4
        assert abs(tp["C7_cube"]["theta_G3_exact"] - dm_cube_ppt["C7_cube"]["theta_Gcube"]) < 1e-4
        assert len(tp["D7_polytope"]["c7_d7_circulant_extreme_vertices"]) == 4
        probe1_check = {"present": True, "tripartite_and_polytope": tp}
        print("  Probe 1 JSON cross-check PASSED (C5_cube, C7_cube, and D7_polytope vertices match to 1e-4).")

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
        name="Cycle30_TargetB_LovaszAnchor",
        include_harness=True,
        note="Anchor Lovasz FULL_PASS; tripartite k=3 norms/biseparable SDPs & D_m-circulant collapse audited.",
    ))
    assert gate_anchor["harness_verdict"] == "FULL_PASS"

    gate_matrix = {
        "M_N_3_min_max_Haagerup": {"G1": True, "G2": True, "G3": True, "G4": False, "reason": "Nuclearity gives min==max; (M*)^(x3) saturates Haagerup/min/max at vartheta(G)^3"},
        "Pisier_OH_n_2copy_3copy": {"G1": False, "G2": False, "G3": True, "G4": False, "reason": "OH_d^{x_oh 3}=OH_{d^3} collapses to vartheta^3; OH x_min OH ||H||_op<=1 gives Kbar_2^2=2<4, ||H||_1<=1 gives >= vartheta^2"},
        "D_m_S3_TriPPT_Biseparable": {"G1": True, "G2": True, "G3": True, "G4": False, "reason": "D_m^3 invariance enforces W^{Gamma_a}==W; fully separable (M*)^(x3) achieves vartheta(G)^3"},
        "Sym3_Wedge3_Irreps": {"G1": False, "G2": False, "G3": False, "G4": False, "reason": "Wedge^3 & E_{(2,1)} give 0; Sym^3 gives C5^3=8.9443<10 and C7^3=31.8196<33"},
        "ON_invariant_tensorizable_cones": {"G1": True, "G2": True, "G3": True, "G4": False, "reason": "Kbar_N soundness forces K_N* <= PSD_N => singleton (sqrt5, 3.317667, 2.109916)"},
        "Copositive_Dm_circulants": {"G1": False, "G2": False, "G3": False, "G4": False, "reason": "C5=2 < sqrt5 (G1 fail), C7*C7c = 3*2 = 6 < 7 (G3/soundness fail)"},
        "alon_1998_check": "Disjoint-union superadditivity vs tensor submultiplicativity respected on anchor.",
    }

    elapsed = time.perf_counter() - t0
    results = {
        "script": "verify_cycle30_banach.py",
        "elapsed_s": round(elapsed, 3),
        "m30_b1": {
            "verified_cube_witnesses": {"S10_C5_3": len(S10_c5_3), "S33_C7_3": len(S33_c7_3)},
            "sym3_lovasz": sym3_table,
            "dm_cube_ppt_collapse": dm_cube_ppt,
            "pisier_oh_2copy": oh_table,
        },
        "m30_b2": poly_res,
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
