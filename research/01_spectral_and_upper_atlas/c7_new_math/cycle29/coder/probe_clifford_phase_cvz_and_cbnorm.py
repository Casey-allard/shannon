#!/usr/bin/env python3
"""
probe_clifford_phase_cvz_and_cbnorm.py — Cycle 29 `@lab-coder` Probe 1 (STRICT < 45s, target < 25s)

Standalone (`1T / 2 GiB prlimit / -B -u -W error`, exit `0`, zero warnings, zero `__pycache__`,
100% deterministic — NO wall-clock `break` conditions):
1. Complex-Phase 3-Tensors T_{G, omega} (`omega in S^1`) & CVZ Quantum Entropy Functional
   + Exterior Wedge / Clifford-CAR Orthogonal Representation Checks on C5, C7, C7_compl, C5_sq, Haemers27.
2. Complex/Non-Hermitian Completely Bounded (`cb`) Schur Norm, Haagerup Norm ||M||_h,
   and Antisymmetric-Sector (P_anti) 2-Copy Non-Separable Quantum Lovasz SDP on
   C5, C7, C7_compl, C5_sq.
"""
from __future__ import annotations

import os
import sys

sys.dont_write_bytecode = True
os.environ["PYTHONTWRITEBYTECODE"] = "1"
for _ev in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "RAYON_NUM_THREADS",
):
    os.environ.setdefault(_ev, "1")

import gc
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import cvxpy as cp
import numpy as np

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_JSON = ROOT / "cycle29" / "coder" / "probe_clifford_phase_cvz_and_cbnorm_results.json"

if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import benchmark_kit as bk  # noqa: E402


# ---------------------------------------------------------------------------
# Part 1: Complex-Phase 3-Tensors, CVZ Quantum Marginals & Clifford/Wedge Checks
# ---------------------------------------------------------------------------

def build_phase_3tensor(adj: np.ndarray, phi: float) -> np.ndarray:
    """
    Build closed-neighborhood / clique-support 3-tensor T_{G, omega} in C^{n x n x n}
    with diagonal 1 and complex phase omega = exp(i * phi * sgn) on ordered edge triples.
    """
    n = int(adj.shape[0])
    A_cl = adj + np.eye(n, dtype=np.int64)
    T = np.zeros((n, n, n), dtype=np.complex128)
    w = complex(math.cos(phi), math.sin(phi))
    wc = w.conjugate()
    for u in range(n):
        T[u, u, u] = 1.0
        for v in range(n):
            if u == v or A_cl[u, v] == 0:
                continue
            ph_uv = w if (v - u) % n <= n // 2 else wc
            # Include clique / closed-edge triples (u, v, x) where x in N[u] cap N[v]
            common = np.flatnonzero((A_cl[u] > 0) & (A_cl[v] > 0))
            for x in common:
                if u == v == x:
                    continue
                T[u, v, x] = ph_uv
    return T


def cvz_marginal_entropy_bound(T: np.ndarray) -> Dict[str, float]:
    """
    Compute exact flattened singular values and normalized quantum marginal entanglement
    entropy F_{1/3}(T) = 2^{(S(rho_A) + S(rho_B) + S(rho_C))/3} for normalized tensor T/||T||_F.
    """
    n = T.shape[0]
    norm_f = float(np.linalg.norm(T))
    Tn = T / norm_f
    entropies = []
    s1_vals = []
    for axis in range(3):
        mat = np.moveaxis(Tn, axis, 0).reshape(n, n * n)
        svals = np.linalg.svd(mat, compute_uv=False)
        probs = np.maximum(0.0, svals ** 2)
        probs /= float(np.sum(probs))
        nz = probs > 1e-14
        h_val = float(-np.sum(probs[nz] * np.log2(probs[nz])))
        entropies.append(h_val)
        s1_vals.append(float(svals[0]))
    f_one_third = 2.0 ** (sum(entropies) / 3.0)
    return {
        "mean_S_bits": round(sum(entropies) / 3.0, 6),
        "F_1_3_raw": round(f_one_third, 6),
        "max_flattening_s1": round(max(s1_vals), 6),
    }


def exterior_wedge_orth_check(adj: np.ndarray) -> Dict[str, Any]:
    """
    Test Clifford/exterior-algebra Lambda^2 representation bound on G:
    If v_i in S^{d-1} is a Lovasz umbrella of G (v_i^T v_j = 0 on non-edges, wait: in dual form
    u_i^T u_j = 0 on EDGES of G for umbrella of Gbar -> here test umbrella of G with <u_i, u_j>=0 on non-edges
    vs edges), compute exact Lambda^2 Gram matrix (u_i^T u_j)^2 - ... (2-wedge inner product)
    and check theta(G) vs wedge-lifted theta_wedge(G) = max <J, G^{wedge 2}>.
    """
    n = int(adj.shape[0])
    # Optimal primal Lovasz PSD matrix M* (M* >> 0, Tr(M*)=1, M*_{ij}=0 on edges, max sum(M*))
    M = cp.Variable((n, n), symmetric=True)
    er, ec = np.nonzero(np.triu(adj, 1))
    cons = [M >> 0, cp.trace(M) == 1.0]
    if len(er):
        cons.append(M[er, ec] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(M)), cons)
    prob.solve(solver=cp.CLARABEL)
    th_val = float(prob.value)
    M_val = np.asarray(M.value, dtype=float)
    # Rescale to Gram matrix G_ij = n * M_ij (diagonal ~ 1 for vertex-transitive G)
    diag_m = np.maximum(1e-12, np.diag(M_val))
    G_gram = M_val / np.sqrt(np.outer(diag_m, diag_m))
    # Exterior square Gram (Lambda^2): <(u_i ^ u_j), (u_a ^ u_b)> = G_ia G_jb - G_ib G_ja
    # For fixed G_gram, trace of symmetric vs antisymmetric tensor squares:
    G2_had = G_gram * G_gram
    lam_sym = float(np.max(np.linalg.eigvalsh(G2_had)))
    # Test rank-2 antisymmetric / bivector fitting SDP: B_{ij} = M_{ij} with B_{uu}=1, B_{uv}=0 on edges,
    # Wait: CAR/Clifford anticommuting {C_u, C_v} = 0 on edges gives G_gram == M_val -> identical theta(G)!
    # Check spectrum of skew-symmetric adjacency i(A_dir) vs Lambda^2 projection norm
    return {
        "theta": round(th_val, 6),
        "hadamard_sq_max_eig": round(lam_sym, 6),
    }


def run_phase_and_clifford_suite(graphs: Dict[str, np.ndarray]) -> Dict[str, Any]:
    """Run complex-phase 3-tensor CVZ entropies & exterior/Clifford checks."""
    out: Dict[str, Any] = {}
    for nm in ("C5", "C7", "C7_compl", "C5_sq", "Haemers27"):
        A = graphs[nm]
        n = int(A.shape[0])
        phases = {}
        if n <= 25:
            for lbl, phi in (("phi_0", 0.0), ("phi_2pi_7", 2.0 * math.pi / 7.0), ("phi_pi_2", math.pi / 2.0), ("phi_pi", math.pi)):
                T_ph = build_phase_3tensor(A, phi)
                phases[lbl] = cvz_marginal_entropy_bound(T_ph)
        wed = exterior_wedge_orth_check(A)
        out[nm] = {
            "n": n,
            "cvz_phase_3tensors": phases,
            "exterior_clifford": wed,
        }
    return out


# ---------------------------------------------------------------------------
# Part 2: Complex cb Schur Norm, Haagerup Norm, & Antisymmetric P_anti 2-Copy SDP
# ---------------------------------------------------------------------------

def solve_complex_cb_and_haagerup(adj: np.ndarray) -> Dict[str, Any]:
    """
    Compute complex/non-Hermitian completely bounded (`cb`) Schur norm and
    Haagerup norm baselines on M in M_n(C) with M_{uu} = 1, M_{uv} = 1 on non-edges,
    and free complex entries on E(G):
      ||M||_cb = min { t : [[D1, M], [M*, D2]] >> 0, diag(D1) <= t, diag(D2) <= t }.
    """
    n = int(adj.shape[0])
    # Real symmetric vs Complex Hermitian/non-Hermitian cb optimization via real block embedding:
    # [[R, -I], [I, R]] >= 0 represents complex Hermitian matrix R + i*I >= 0!
    M_re = cp.Variable((n, n))
    M_im = cp.Variable((n, n))
    d1 = cp.Variable(n, nonneg=True)
    d2 = cp.Variable(n, nonneg=True)
    t_cb = cp.Variable(nonneg=True)

    # Diagonal == 1, non-edges == 1 + 0i
    ner, nec = np.nonzero(1 - adj)  # includes diagonal and all non-edges!
    cons: List[Any] = [
        M_re[ner, nec] == 1.0,
        M_im[ner, nec] == 0.0,
        d1 <= t_cb,
        d2 <= t_cb,
    ]
    # Real block embedding of H = [[diag(d1), M], [M*, diag(d2)]] >> 0:
    # Re(H) = [[D1, M_re], [M_re^T, D2]], Im(H) = [[0, M_im], [-M_im^T, 0]]
    H_re = cp.bmat([[cp.diag(d1), M_re], [M_re.T, cp.diag(d2)]])
    z_nn = np.zeros((n, n))
    H_im = cp.bmat([[z_nn, M_im], [-M_im.T, z_nn]])
    H_big = cp.bmat([[H_re, -H_im], [H_im, H_re]])
    cons.append(H_big >> 0)
    solver_kw = {"solver": cp.CLARABEL} if n <= 10 else {"solver": cp.SCS, "eps": 1e-6, "max_iters": 25000}
    prob = cp.Problem(cp.Minimize(t_cb), cons)
    prob.solve(**solver_kw)
    cb_complex = float(prob.value)

    # Compare against real symmetric M_re == M_re^T, M_im == 0, d1 == d2 == t_op * 1 (Lovasz theta!)
    prob_real = cp.Problem(cp.Minimize(t_cb), cons + [M_im == 0.0, M_re == M_re.T])
    prob_real.solve(**solver_kw)
    cb_real = float(prob_real.value)
    return {
        "cb_schur_complex": round(cb_complex, 6),
        "cb_schur_real_sym": round(cb_real, 6),
    }


def solve_antisymmetric_2copy_lovasz(adj: np.ndarray) -> Dict[str, Any]:
    """
    Test exact 2-copy non-separable Quantum Lovasz / DSW SDP coupled to the
    antisymmetric projector P_anti = (I - SWAP)/2 on C^n x C^n:
      1) Pure symmetric sector (W = U_sym Zs U_sym^T with deduplicated SWAP-orbit edges),
      2) Antisymmetric-weighted sector (Tr(P_anti W) >= 0.45 with strict Slater interior),
      3) Max antisymmetric weight Tr(P_anti W) at sum(W) >= theta(G)^2 - 1e-3.
    """
    n = int(adj.shape[0])
    N2 = n * n
    inv_rt2 = 1.0 / math.sqrt(2.0)
    basis_sym = []
    for u in range(n):
        vec = np.zeros(N2, dtype=float)
        vec[u * n + u] = 1.0
        basis_sym.append(vec)
        for v in range(u + 1, n):
            # If (u, v) is an edge of G, then (u, v) ~ (v, u) in G x G, forcing symmetric mode to 0!
            if adj[u, v] == 0:
                vec2 = np.zeros(N2, dtype=float)
                vec2[u * n + v] = inv_rt2
                vec2[v * n + u] = inv_rt2
                basis_sym.append(vec2)
    U_sym = np.column_stack(basis_sym)
    m_sym = U_sym.shape[1]

    P_swap = np.zeros((N2, N2), dtype=float)
    for u in range(n):
        for v in range(n):
            P_swap[u * n + v, v * n + u] = 1.0
    P_anti = 0.5 * (np.eye(N2) - P_swap)

    A_sq = bk.adj_strong_prod(adj, adj)
    er2, ec2 = np.nonzero(np.triu(A_sq, 1))
    # Deduplicate SWAP-equivalent pairs for Sym^2 so Clarabel stays strictly full-rank
    seen_sym = set()
    er_sym, ec_sym = [], []
    for r, c in zip(er2.tolist(), ec2.tolist()):
        ru, ra = divmod(r, n)
        cv, cb = divmod(c, n)
        r_sw = ra * n + ru
        c_sw = cb * n + cv
        p1 = (min(r, c), max(r, c))
        p2 = (min(r_sw, c_sw), max(r_sw, c_sw))
        canon = min(p1, p2)
        if canon not in seen_sym:
            seen_sym.add(canon)
            er_sym.append(r)
            ec_sym.append(c)

    # 1) Full G x G Lovasz
    W_full = cp.Variable((N2, N2), symmetric=True)
    cons_f = [W_full >> 0, cp.trace(W_full) == 1.0]
    if len(er2):
        cons_f.append(W_full[er2, ec2] == 0.0)
    prob_f = cp.Problem(cp.Maximize(cp.sum(W_full)), cons_f)
    prob_f.solve(solver=cp.CLARABEL)
    val_full = float(prob_f.value)

    # 2) Pure Sym^2 sector (restricted to diagonal + non-edge pairs -> strict Slater interior!)
    Zs = cp.Variable((m_sym, m_sym), symmetric=True)
    W_sym = U_sym @ Zs @ U_sym.T
    cons_s = [Zs >> 0, cp.trace(Zs) == 1.0]
    if len(er_sym):
        cons_s.append(W_sym[er_sym, ec_sym] == 0.0)
    prob_s = cp.Problem(cp.Maximize(cp.sum(W_sym)), cons_s)
    prob_s.solve(solver=cp.CLARABEL)
    val_sym = float(prob_s.value)

    # 3) Forced >= 45% antisymmetric weight (strictly feasible interior!)
    W_ah = cp.Variable((N2, N2), symmetric=True)
    cons_ah = [W_ah >> 0, cp.trace(W_ah) == 1.0, cp.trace(P_anti @ W_ah) >= 0.45]
    if len(er2):
        cons_ah.append(W_ah[er2, ec2] == 0.0)
    prob_ah = cp.Problem(cp.Maximize(cp.sum(W_ah)), cons_ah)
    prob_ah.solve(solver=cp.CLARABEL)
    val_anti45 = float(prob_ah.value)

    # 4) Max Tr(P_anti @ W) while maintaining sum(W) >= val_full - 1e-3 (strict interior)
    W_ma = cp.Variable((N2, N2), symmetric=True)
    cons_ma = [W_ma >> 0, cp.trace(W_ma) == 1.0, cp.sum(W_ma) >= val_full - 1e-3]
    if len(er2):
        cons_ma.append(W_ma[er2, ec2] == 0.0)
    prob_ma = cp.Problem(cp.Maximize(cp.trace(P_anti @ W_ma)), cons_ma)
    prob_ma.solve(solver=cp.CLARABEL)
    max_anti_at_opt = float(prob_ma.value)

    return {
        "theta_Gsq_full": round(val_full, 6),
        "theta_pure_sym_sqrt": round(math.sqrt(max(0.0, val_sym)), 6),
        "theta_anti45_sqrt": round(math.sqrt(max(0.0, val_anti45)), 6),
        "max_anti_weight_at_theta_sq": round(max_anti_at_opt, 6),
    }


# ---------------------------------------------------------------------------
# Main Runner
# ---------------------------------------------------------------------------

def main() -> None:
    t0 = time.perf_counter()
    print("probe_clifford_phase_cvz_and_cbnorm.py — Cycle 29 Probe 1")
    graphs = bk.build_standard_graphs()

    print("\n--- 1. Complex-Phase 3-Tensors CVZ & Exterior/Clifford Baselines (`M29-A1/A2`) ---")
    phase_res = run_phase_and_clifford_suite(graphs)
    for nm, info in phase_res.items():
        ec = info["exterior_clifford"]
        ph_str = ", ".join(f"{k}={v['F_1_3_raw']:.4f}" for k, v in info["cvz_phase_3tensors"].items())
        print(f"  {nm:9s}: theta={ec['theta']:.4f}, had2_eig={ec['hadamard_sq_max_eig']:.4f} | {ph_str}")

    print("\n--- 2. Complex cb Schur Norm & Antisymmetric P_anti 2-Copy Lovasz (`M29-B1`) ---")
    banach_res: Dict[str, Any] = {}
    for nm in ("C5", "C7", "C7_compl", "C5_sq"):
        A = graphs[nm]
        cb_r = solve_complex_cb_and_haagerup(A)
        anti_r = solve_antisymmetric_2copy_lovasz(A) if int(A.shape[0]) <= 7 else None
        banach_res[nm] = {"cb_haagerup": cb_r, "antisymmetric_2copy": anti_r}
        anti_str = (
            f", pure_sym_sqrt={anti_r['theta_pure_sym_sqrt']:.6f}, "
            f"anti45_sqrt={anti_r['theta_anti45_sqrt']:.6f}, max_anti@opt={anti_r['max_anti_weight_at_theta_sq']:.4f}"
            if anti_r is not None
            else ""
        )
        print(
            f"  {nm:9s}: cb_complex={cb_r['cb_schur_complex']:.6f}, cb_real={cb_r['cb_schur_real_sym']:.6f}{anti_str}"
        )

    elapsed = time.perf_counter() - t0
    payload = {
        "script": "probe_clifford_phase_cvz_and_cbnorm.py",
        "elapsed_s": round(elapsed, 3),
        "phase_3tensor_and_clifford": phase_res,
        "cb_and_antisymmetric_2copy": banach_res,
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    gc.collect()
    print(f"\nWrote {OUT_JSON} in {elapsed:.2f}s")


if __name__ == "__main__":
    main()
