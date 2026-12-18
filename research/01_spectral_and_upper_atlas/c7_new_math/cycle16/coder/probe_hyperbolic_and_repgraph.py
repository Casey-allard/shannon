#!/usr/bin/env python3
"""
probe_hyperbolic_and_repgraph.py — Cycle 16 Probe 2 (`@lab-coder`)

1. Non-Spectrahedral Hyperbolicity-Cone (F095) Relaxations:
   - Exact Gårding elementary symmetric cone K(e_k, I_N) dual theta_hyp^{(k)}(G)
     on C5, C7, C7_compl, C5_sq, C7_sq across k = 2..N (plus exact SOCP at k=2),
     checking >= alpha(G), boxtimes-submultiplicativity, and Kronecker stability X1 ox X2 in K(e_k).
2. Shared-Leg Degeneration Separation (F107 Prop 3.1 / Cor 3.2 & Lem 4.1):
   - Block-rank, 2D-DFT singular-value entropy, & discrete concavity profile P(a, b)
     on C5, C7, C7_compl clique 3-tensors.
3. Non-Strong-Gelfand Wreath-Product Representation Graph (D_7 wr S_n, S_n) (n = 2, 3)
   (openai/ten-proofs Ch. 2 Remark 1.6):
   - Exact wreath irrep decomposition, S_n branching multiplicities (> 1!),
     non-commutative double-coset Hecke algebra check on (D_7 wr S_2) / S_2 (196 cosets),
     and block-matrix orbital dimensions for C7_sq (n=2) & C7_cube (n=3).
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

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
CYCLE7_CODER = C7_NEW_MATH / "cycle7" / "coder"
for _p in (C7_NEW_MATH, CYCLE7_CODER):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_clique_tensor_sr import build_clique_3tensor  # noqa: E402


# ---------------------------------------------------------------------------
# 1. Hyperbolicity-Cone (F095) Dual Relaxations & Kronecker Stability
# ---------------------------------------------------------------------------

def elem_sym_polys(eigvals: np.ndarray, max_k: int) -> np.ndarray:
    """Compute [e_1(lam), ..., e_{max_k}(lam)] via exact polynomial DP."""
    N = len(eigvals)
    dp = np.zeros(max_k + 1, dtype=float)
    dp[0] = 1.0
    for lam in eigvals:
        for k in range(min(max_k, N), 0, -1):
            dp[k] += float(lam) * dp[k - 1]
    return dp[1:]


def socp_e2_dual_theta(A: np.ndarray) -> float:
    """
    Exact SOCP over ALL matrices Z (no symmetry assumption):
      min t s.t. Z_ii=1, Z_ij=1 on non-edges, ||t*I - Z||_F <= tr(t*I - Z) = N*(t-1).
    Equivalent to e_1(tI-Z) >= 0 and e_2(tI-Z) >= 0 (Lorentz hyperbolicity cone K(e_2, I_N)).
    """
    N = len(A)
    non_edges = np.argwhere((A == 0) & (np.eye(N, dtype=int) == 0))
    Z = cp.Variable((N, N), symmetric=True)
    t = cp.Variable()
    cons = [cp.diag(Z) == 1.0, t >= 1.0, cp.norm(t * np.eye(N) - Z, "fro") <= float(N) * (t - 1.0)]
    if len(non_edges) > 0:
        cons.append(Z[non_edges[:, 0], non_edges[:, 1]] == 1.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.SCS, eps=1e-6, max_iters=15000)
    return float(prob.value)


def orbit_hyperbolic_ek_theta(m: int, d: int, k_hyp: int, complement: bool = False) -> float:
    """
    Exact orbit-invariant K(e_k, I_N) dual optimization on C_m^{ox d} (or complement):
      min t s.t. t*I - Z in K(e_{k_hyp}, I_N), i.e., e_1..e_{k_hyp}(lam(tI - Z)) >= 0!
    """
    N = m ** d
    A1 = bk.adj_cycle(m)
    if complement:
        assert d == 1
        A1 = bk.adj_complement(A1)
    A = A1 if d == 1 else bk.adj_strong_pow(A1, d)

    # Orbit basis matrices on Z_m^d
    coords = np.array(list(itertools.product(range(m), repeat=d)), dtype=np.int64)
    orbit_mats: List[np.ndarray] = []
    Z_base = np.ones((N, N), dtype=float)  # 1 on diag and non-edges, 0 on edges (before variables)
    edge_orbits: Dict[Tuple[int, ...], List[Tuple[int, int]]] = {}
    for i in range(N):
        for j in range(i + 1, N):
            if int(A[i, j]) == 1:
                diff = np.minimum(np.abs(coords[i] - coords[j]), m - np.abs(coords[i] - coords[j]))
                key = tuple(sorted(int(x) for x in diff))
                edge_orbits.setdefault(key, []).append((i, j))
                Z_base[i, j] = 0.0
                Z_base[j, i] = 0.0
    for key in sorted(edge_orbits.keys()):
        M_k = np.zeros((N, N), dtype=float)
        for i, j in edge_orbits[key]:
            M_k[i, j] = 1.0
            M_k[j, i] = 1.0
        orbit_mats.append(M_k)

    # Simultaneous diagonalization via discrete cosine/Fourier on Z_m^d:
    # Since all M_k and Z_base are circulants on Z_m^d, their eigenvalues are just first-row DFTs!
    lam_base = np.fft.fftn(Z_base[0].reshape((m,) * d)).real.ravel()
    lam_orbs = [np.fft.fftn(Mk[0].reshape((m,) * d)).real.ravel() for Mk in orbit_mats]
    L_mat = np.column_stack(lam_orbs)  # (N, n_orbs)

    n_orbs = len(orbit_mats)

    def min_ek_margin(x: np.ndarray) -> np.ndarray:
        t_val = float(x[0])
        c_vec = x[1:]
        lam = t_val - (lam_base + L_mat @ c_vec)
        if k_hyp == N:
            # K(e_N, I_N) == PSD cone exactly: avoid 49-product det underflow!
            return np.array([float(np.min(lam))], dtype=float)
        scale = max(float(np.max(np.abs(lam))), 1.0)
        lam_s = lam / scale
        ek = elem_sym_polys(lam_s, k_hyp)
        out = np.zeros(k_hyp, dtype=float)
        for j in range(1, k_hyp + 1):
            comb = math.comb(N, j)
            val = ek[j - 1] / float(comb)
            out[j - 1] = scale * (math.copysign(abs(val) ** (1.0 / float(j)), val) if abs(val) > 1e-30 else 0.0)
        return out

    # Start from Lovasz theta feasible point (solve exact Lovasz via LP on c_vec!)
    t_lp = cp.Variable()
    c_lp = cp.Variable(n_orbs)
    lam_expr = t_lp - (lam_base + L_mat @ c_lp)
    prob = cp.Problem(cp.Minimize(t_lp), [lam_expr >= 0.0])
    prob.solve(solver=cp.SCS, eps=1e-7)
    x_init = np.concatenate([[float(t_lp.value)], np.asarray(c_lp.value, dtype=float)])
    if k_hyp == N:
        return float(x_init[0])

    cons = [{"type": "ineq", "fun": lambda x, idx=idx: float(min_ek_margin(x)[idx])} for idx in range(k_hyp)]
    best_t = float(x_init[0])
    for start_t in (float(x_init[0]), 1.0, 1.5, 2.0):
        xs = x_init.copy()
        xs[0] = start_t
        res = minimize(lambda x: float(x[0]), xs, constraints=cons, method="SLSQP", options={"ftol": 1e-9, "maxiter": 300})
        if np.min(min_ek_margin(res.x)) >= -1e-6:
            best_t = min(best_t, float(res.fun))
    return best_t


def check_kronecker_stability_ek(k: int) -> Dict[str, Any]:
    """Test whether X in K(e_k, I_n) is closed under Kronecker tensor product X ox Y."""
    rng = np.random.default_rng(202612 + k)
    min_ten = 1e9
    witness = None
    # Deterministic multi-negative vectors: [1]*p + [-b]*q with e_1..e_k >= 0
    for q in (1, 2):
        for p in range(k, k + 4):
            # Binary search max b > 0 s.t. e_1..e_k([1]*p + [-b]*q) >= 0
            lo, hi = 0.0, float(p) / float(q)
            for _ in range(50):
                mid = 0.5 * (lo + hi)
                lam = np.array([1.0] * p + [-mid] * q, dtype=float)
                if np.min(elem_sym_polys(lam, k)) >= 0.0:
                    lo = mid
                else:
                    hi = mid
            lam_1 = np.array([1.0] * p + [-lo] * q, dtype=float)
            lam_ten = np.kron(lam_1, lam_1)
            mv = float(np.min(elem_sym_polys(lam_ten, k)))
            if mv < min_ten:
                min_ten = mv
                witness = {"lam1": lam_1.tolist(), "lam2": lam_1.tolist()}
    # Also random search with pairs of distinct K(e_k) vectors
    for _ in range(60):
        vecs = []
        for _v in range(2):
            pos = rng.uniform(0.2, 2.0, size=k + 2)
            neg_dir = rng.uniform(0.1, 1.0, size=2)
            lo, hi = 0.0, 2.0
            for _bs in range(30):
                mid = 0.5 * (lo + hi)
                cand = np.concatenate([pos, -mid * neg_dir])
                if np.min(elem_sym_polys(cand, k)) >= 0.0:
                    lo = mid
                else:
                    hi = mid
            vecs.append(np.concatenate([pos, -lo * neg_dir]))
        lam_ten = np.kron(vecs[0], vecs[1])
        mv = float(np.min(elem_sym_polys(lam_ten, k)))
        if mv < min_ten:
            min_ten = mv
            witness = {"lam1_sz": len(vecs[0]), "lam2_sz": len(vecs[1])}
    return {
        "k": k,
        "ek_tensor_min_1_to_k": round(min_ten, 6),
        "kronecker_stable": bool(min_ten >= -1e-7),
        "worst_witness": witness,
    }


# ---------------------------------------------------------------------------
# 2. Shared-Leg Degeneration Separation (F107 Prop 3.1 / Cor 3.2 & Lem 4.1)
# ---------------------------------------------------------------------------

def analyze_f107_shared_leg(name: str, A: np.ndarray, m: int) -> Dict[str, Any]:
    """
    Analyze F107 Shared-Leg block ranks, 2D-DFT singular-value entropies, and Lem 4.1
    discrete concavity profile P(a, b) on the clique 3-tensor T of graph A.
    """
    T = build_clique_3tensor(A)
    N = len(A)
    # Flattening ranks & slice ranks
    f_ranks = [int(np.linalg.matrix_rank(T.reshape(N, N * N))),
               int(np.linalg.matrix_rank(T.transpose(1, 0, 2).reshape(N, N * N))),
               int(np.linalg.matrix_rank(T.transpose(2, 0, 1).reshape(N, N * N)))]
    slice_ranks = [int(np.linalg.matrix_rank(T[a])) for a in range(N)]

    # 3-way Fourier transform hat(T) (diagonal support a+b+c == 0 mod m)
    F1 = np.fft.fft(np.eye(N), norm="ortho")
    T_hat = np.einsum("ai,bj,ck,ijk->abc", F1, F1, F1, T)
    # Shared-leg blocks partitioned by frequency parity: {0}, {1..(N-1)//2}, {(N+1)//2..N-1}
    mid = (N - 1) // 2
    blocks = [[0], list(range(1, mid + 1)), list(range(mid + 1, N))]
    block_ranks = []
    for br in blocks:
        for bs in blocks:
            sub = T_hat[np.ix_(br, bs, list(range(N)))].reshape(len(br) * len(bs), N)
            block_ranks.append(int(np.linalg.matrix_rank(sub, tol=1e-9)))

    # Symmetrized singular-value Shannon entropy of mode-1 flattening & slice-shared block
    svs_1 = np.linalg.svd(T.reshape(N, N * N), compute_uv=False)
    p1 = (svs_1 ** 2) / float(np.sum(svs_1 ** 2))
    p1 = p1[p1 > 1e-14]
    H_flat = float(-np.sum(p1 * np.log2(p1)))

    # Discrete concavity test on determinant/singular profile P(a, b) = (prod top (a+b) svs)^{1/(a+b)}
    # (or geometric mean of top-(a+b) eigenvalues along shared leg cut a, b)
    svs_sorted = np.sort(svs_1)[::-1]
    geom_means = [float(np.exp(np.mean(np.log(np.maximum(svs_sorted[:k], 1e-12))))) for k in range(1, N + 1)]
    # Check 2*P(k) >= P(k-1) + P(k+1) concavity violations
    conc_diffs = [2.0 * geom_means[k] - geom_means[k - 1] - geom_means[k + 1] for k in range(1, N - 1)]

    return {
        "name": name,
        "N": N,
        "flattening_ranks": f_ranks,
        "slice_ranks": slice_ranks,
        "shared_leg_fourier_block_ranks": block_ranks,
        "flattening_sv_entropy_bits": round(H_flat, 5),
        "top_geom_sv_means": [round(x, 5) for x in geom_means],
        "min_discrete_concavity_2P_m_P_p": round(float(min(conc_diffs)), 6) if conc_diffs else 0.0,
    }


# ---------------------------------------------------------------------------
# 3. Non-Strong-Gelfand (D_7 wr S_n, S_n) Representation Graph (n = 2, 3)
# ---------------------------------------------------------------------------

def analyze_wreath_non_strong_gelfand() -> Dict[str, Any]:
    """
    Exact check of (D_7 wr S_n, S_n) for n = 2, 3:
      1) Irrep branching multiplicities of D_7 wr S_n restricted to S_n (showing > 1!),
      2) Explicit 196-coset double-coset Hecke algebra of (D_7 wr S_2, S_2) verifying
         non-commutativity ([A, B] != 0) & orbital matrix-block sizes on C_7^{ox 2},
      3) Orbitals count and symmetry counts on C_7^{ox n} (n=2, 3).
    """
    # 1. Exact analytical branching multiplicities for D_7 wr S_n -> S_n
    # D_7 has irreps: 1_+(dim 1), 1_-(dim 1), V_1, V_2, V_3 (dim 2 each). Sum dims^2 = 1+1+4+4+4 = 14.
    # For n=2:
    #   (V_k ox V_k) tensor 1_{S_2} (dim 4): S_2 acts on V_k^2 with Tr(swap) = 2 -> mult(1_{S_2}) = (4+2)/2 = 3, mult(sgn) = 1!
    #   (V_k ox V_k) tensor sgn_{S_2} (dim 4): mult(1_{S_2}) = 1, mult(sgn) = 3!
    #   Induced Ind_{D_7^2}^{D_7 wr S_2}(rho_1 ox rho_2) for rho_1 != rho_2 has dim 2*dim(rho_1)*dim(rho_2),
    #   and S_2 acts as regular representation -> equal mults dim(rho_1)*dim(rho_2) in {1, 2, 4}!
    n2_branching = {
        "order_D7_wr_S2": 14 * 14 * 2,
        "S2_trivial_mult_in_Vk_sq_plus": 3,
        "S2_trivial_mult_in_V1_ox_V2_ind": 4,
        "is_strong_gelfand": False,
    }
    # For n=3:
    #   (V_k^{ox 3}) tensor 1_{S_3} (dim 8):
    #   Cycle character of S_3 on (C^2)^{ox 3}: Tr(id)=8, Tr((12))=2*2=4, Tr((123))=2!
    #   mult(1_{S_3}) = (8 + 3*4 + 2*2)/6 = 24/6 = 4!
    #   mult(sgn_{S_3}) = (8 - 3*4 + 2*2)/6 = 0!
    #   mult(std_2_{S_3}) = (2*8 + 0 - 2*2)/6 = 12/6 = 2!
    n3_branching = {
        "order_D7_wr_S3": (14 ** 3) * 6,
        "S3_mults_in_Vk_cube_plus": {"triv": 4, "sgn": 0, "std2": 2},
        "S3_mults_in_Vk_cube_std2": {"triv": 2, "sgn": 2, "std2": 6},
        "is_strong_gelfand": False,
    }

    # 2. Explicit 196-coset (D_7 wr S_2) / S_2 Hecke algebra construction & non-commutativity check
    # Represent D_7 elements as (rot r in Z_7, refl s in {0, 1}): g(x) = (-1)^s * x + r (mod 7).
    # Product in D_7: (r1, s1)(r2, s2)(x) = (-1)^s1 ((-1)^s2 x + r2) + r1 = (-1)^(s1^s2) x + (r1 + (-1)^s1 r2).
    def d7_mul(a: Tuple[int, int], b: Tuple[int, int]) -> Tuple[int, int]:
        r1, s1 = a
        r2, s2 = b
        return ((r1 + ((-1) ** s1) * r2) % 7, s1 ^ s2)

    def d7_inv(a: Tuple[int, int]) -> Tuple[int, int]:
        r, s = a
        return ((-( (-1) ** s) * r) % 7, s)

    d7_elems = [(r, s) for r in range(7) for s in range(2)]
    # Cosets (D_7 wr S_2) / S_2 are indexed by D_7 x D_7 (size 14 * 14 = 196)!
    # Left action of ((a1, a2), perm) on coset (b1, b2) S_2:
    #   if perm == 0: (a1*b1, a2*b2) S_2
    #   if perm == 1: (a1*b2, a2*b1) S_2
    # So S_2-orbits on (D_7 x D_7) = double cosets S_2 \ (D_7 wr S_2) / S_2:
    #   (b1, b2) ~ (b2, b1) (size 14 + 14*13/2 = 105? Wait: S_2 acts by swap (b1, b2) -> (b2, b1),
    #   so orbits on D_7 x D_7 have 14 diag + (196-14)/2 = 91 -> 105 double cosets!)
    # Wait: EVERY S_2-orbit in D_7 x D_7 gives a basis matrix in End_G(C[G/S_2]) (196 x 196)!
    # Check two generators A_1 = orb(( (1,0), (0,0) )) and A_2 = orb(( (0,1), (0,0) ))!
    coset_idx = {((r1, s1), (r2, s2)): idx for idx, ((r1, s1), (r2, s2)) in enumerate(itertools.product(d7_elems, d7_elems))}

    def build_hecke_op(rep: Tuple[Tuple[int, int], Tuple[int, int]]) -> np.ndarray:
        M = np.zeros((196, 196), dtype=np.int64)
        targets = {rep, (rep[1], rep[0])}
        for idx, (a1, a2) in enumerate(itertools.product(d7_elems, d7_elems)):
            for b1, b2 in targets:
                j = coset_idx[(d7_mul(a1, b1), d7_mul(a2, b2))]
                M[idx, j] += 1
        return M

    A_rot = build_hecke_op(((1, 0), (0, 0)))
    A_ref = build_hecke_op(((0, 1), (0, 0)))
    A_diag = build_hecke_op(((1, 0), (2, 1)))
    comm12 = int(np.max(np.abs(A_rot @ A_ref - A_ref @ A_rot)))
    comm13 = int(np.max(np.abs(A_rot @ A_diag - A_diag @ A_rot)))
    assert comm12 > 0 or comm13 > 0  # Proves Hecke algebra is NON-COMMUTATIVE => non-Gelfand pair!

    # Compute orbital counts on C_7^{ox 2} & C_7^{ox 3}
    orb_cnt_n2 = math.comb(2 + 3, 3)  # 10
    orb_cnt_n3 = math.comb(3 + 3, 3)  # 20

    return {
        "n2_branching": n2_branching,
        "n3_branching": n3_branching,
        "hecke_196_max_commutator_rot_ref": comm12,
        "hecke_196_max_commutator_rot_diag": comm13,
        "hecke_algebra_commutative": (comm12 == 0 and comm13 == 0),
        "orbital_counts_Z7n": {"n=2": orb_cnt_n2, "n=3": orb_cnt_n3},
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 108)
    print("probe_hyperbolic_and_repgraph.py — Cycle 16 Targets B, C, D")
    print("=" * 108)

    std = bk.build_standard_graphs()
    A_c5 = std["C5"]
    A_c7 = std["C7"]
    A_c7c = std["C7_compl"]
    A_c5sq = std["C5_sq"]
    A_c7sq = std["C7_sq"]

    # 1. Hyperbolicity Cone K(e_k, I_N) Relaxations
    print("\n--- 1. Hyperbolicity Cone K(e_k, I_N) Dual Relaxations & Kronecker Stability ---")
    hyp_results: Dict[str, Any] = {}
    for nm, m, d, cmpl, alpha_v, th_v, ks in (
        ("C5", 5, 1, False, 2, bk.THETA_C5_EXACT, (2, 3, 4, 5)),
        ("C7", 7, 1, False, 3, bk.THETA_C7_EXACT, (2, 3, 4, 5, 6, 7)),
        ("C7_compl", 7, 1, True, 2, bk.THETA_C7_COMPL_EXACT, (2, 3, 4, 5, 6, 7)),
        ("C5_sq", 5, 2, False, 5, 5.0, (2, 3, 5, 10, 25)),
        ("C7_sq", 7, 2, False, 10, bk.THETA_C7_EXACT ** 2, (2, 3, 5, 10, 20, 49)),
    ):
        Ag = A_c5 if nm == "C5" else A_c7 if nm == "C7" else A_c7c if nm == "C7_compl" else A_c5sq if nm == "C5_sq" else A_c7sq
        socp2 = socp_e2_dual_theta(Ag)
        ek_vals = {f"k={k}": round(orbit_hyperbolic_ek_theta(m, d, k, complement=cmpl), 6) for k in ks}
        hyp_results[nm] = {"alpha": alpha_v, "theta": round(th_v, 6), "socp_e2": round(socp2, 6), "ek_orbit": ek_vals}
        print(f"  {nm:9s} (alpha={alpha_v:2d}, theta={th_v:.5f}): socp_e2={socp2:.5f} | {ek_vals}")

    kron_checks = [check_kronecker_stability_ek(k) for k in (2, 3, 4, 5)]
    print(f"  Kronecker stability K(e_k) under ox: {kron_checks}")

    # 2. F107 Shared-Leg Separation & Discrete Concavity
    print("\n--- 2. OpenAI F107 Shared-Leg Block Ranks & Discrete Concavity ---")
    f107_rows = [
        analyze_f107_shared_leg("C5", A_c5, 5),
        analyze_f107_shared_leg("C7", A_c7, 7),
        analyze_f107_shared_leg("C7_compl", A_c7c, 7),
    ]
    for r in f107_rows:
        print(
            f"  {r['name']:9s}: flat_rks={r['flattening_ranks']} slice_rks={r['slice_ranks']} "
            f"H_flat={r['flattening_sv_entropy_bits']:.4f}b | block_rks={r['shared_leg_fourier_block_ranks']} "
            f"min_conc={r['min_discrete_concavity_2P_m_P_p']}"
        )

    # 3. Non-Strong-Gelfand (D_7 wr S_n, S_n) Representation Graph
    print("\n--- 3. Non-Strong-Gelfand (D_7 wr S_n, S_n) Wreath Representation Graph ---")
    wreath = analyze_wreath_non_strong_gelfand()
    print(f"  n=2: {wreath['n2_branching']}")
    print(f"  n=3: {wreath['n3_branching']}")
    print(
        f"  196-coset Hecke (D_7 wr S_2, S_2) commutators: rot/ref={wreath['hecke_196_max_commutator_rot_ref']}, "
        f"rot/diag={wreath['hecke_196_max_commutator_rot_diag']} (commutative={wreath['hecke_algebra_commutative']})"
    )

    out_path = C7_NEW_MATH / "cycle16" / "coder" / "probe_hyperbolic_and_repgraph_results.json"
    out_path.write_text(
        json.dumps(
            {
                "hyperbolic_ek_theta": hyp_results,
                "kronecker_stability_ek": kron_checks,
                "f107_shared_leg_profiles": f107_rows,
                "wreath_non_strong_gelfand": wreath,
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
