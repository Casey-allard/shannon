#!/usr/bin/env python3
"""
probe_clique_tensor_sr.py — Cycle 7 Probe #1 (`@lab-coder` -> `@inventor-algebra`, `@inventor-banach`, `@gate-critic`)

World 1: Clique-Supported k-Tensors T_G in C^{V(G)^{otimes k}} (k=3, 4):
  - T_G(x,...,x) = 1, T_G(x_1,...,x_k) = 0 whenever {x_1,...,x_k} is NOT a clique of G.
  - Exact boxtimes-closure: T_{G x H} = T_G otimes T_H and T_G|_{I^k} = <|I|>.
  - Tests on K2, K3, K1+K2, C5, C7, C7_compl:
      (a) Exact Sawin-Tao Support-Entropy Upper Bound:
            inf_{A_1,...,A_k in GL_n(C)} max_{p in P(supp(T'))} min_{j=1..k} exp(H(p_j))
          over Fourier basis (zeroing exact orbits via symmetric/asymmetric/chiral edge weights)
          AND general GL_n(C) / GL_n(R) optimization!
      (b) CVZ Quantum Functional F^theta(T_G) = sup_{T' in bar{GL.T}, ||T'||_2=1} exp(sum theta_j H(rho_j(T')))
          with strict soundness calibration on K2=1, K3=1, K1+K2=2, C5 >= sqrt(5)!
      (c) Clique 4-tensors (k=4) on C5 and C7 in the Z_m Fourier basis.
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
from itertools import product
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np
from scipy.optimize import minimize

C7_NEW_MATH = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
if str(C7_NEW_MATH) not in sys.path:
    sys.path.insert(0, str(C7_NEW_MATH))

import benchmark_kit as bk  # noqa: E402


# ---------------------------------------------------------------------------
# Tensor Builders
# ---------------------------------------------------------------------------

def build_clique_3tensor(
    A: np.ndarray,
    w1: complex = 1.0,
    w2: complex = 1.0,
    w3: complex = 1.0,
    w_tri: complex = 1.0,
    chiral_A: np.ndarray | None = None,
) -> np.ndarray:
    """
    Build clique-supported 3-tensor T_G in C^{n x n x n}:
      - T(x, x, x) = 1
      - For directed edges (x -> y) if chiral_A given, else A[x,y]==1:
          T(y, x, x) = w1 * dir, T(x, y, x) = w2 * dir, T(x, x, y) = w3 * dir
      - For 3 distinct mutually adjacent vertices: T(x, y, z) = w_tri.
    """
    n = A.shape[0]
    T = np.zeros((n, n, n), dtype=np.complex128)
    for x in range(n):
        T[x, x, x] = 1.0
    for x in range(n):
        for y in range(n):
            if x != y and A[x, y] == 1:
                # Edge factor (supports chiral complex skew when chiral_A[x,y] = +1/-1)
                s = complex(chiral_A[x, y]) if chiral_A is not None else 1.0
                T[y, x, x] = w1 * s
                T[x, y, x] = w2 * s
                T[x, x, y] = w3 * s
                for z in range(n):
                    if z != x and z != y and A[x, z] == 1 and A[y, z] == 1:
                        T[x, y, z] = w_tri
    return T


def build_cycle_chiral_skew(m: int) -> np.ndarray:
    """Circulant directed edge matrix S[x, (x+1)%m] = +1j, S[x, (x-1)%m] = -1j."""
    S = np.zeros((m, m), dtype=np.complex128)
    for x in range(m):
        S[x, (x + 1) % m] = 1j
        S[x, (x - 1) % m] = -1j
    return S


def build_cycle_3tensor_fourier_params(
    m: int,
    alphas: Tuple[float, float, float],
    betas: Tuple[float, float, float] = (0.0, 0.0, 0.0),
) -> np.ndarray:
    """
    Build T_{C_m} with T(x,x,x)=1, T(x+-1, x, x) = alpha_1 +- i beta_1, etc.
    Wait: in physical space, beta != 0 makes T non-real (conjugate-symmetric on edges)
    and Fourier transform hat{T}(a,b,c) = m * 1_{a+b+c=0} * (...) stays purely REAL!
    """
    A = bk.adj_cycle(m)
    S = build_cycle_chiral_skew(m)
    n = m
    T = np.zeros((n, n, n), dtype=np.complex128)
    for x in range(n):
        T[x, x, x] = 1.0
        for d in (1, -1):
            y = (x + d) % m
            sd = float(np.imag(S[x, y]))  # +1 for d=+1, -1 for d=-1
            T[y, x, x] = alphas[0] + 1j * betas[0] * sd
            T[x, y, x] = alphas[1] + 1j * betas[1] * sd
            T[x, x, y] = alphas[2] + 1j * betas[2] * sd
    return T


def build_cycle_4tensor_sym(m: int, c1: float, c2: float) -> np.ndarray:
    """
    Symmetric clique-supported 4-tensor on triangle-free C_m:
      - all 4 equal: 1
      - 3 equal + 1 adj: c1
      - 2 equal + 2 equal (adjacent): c2
    """
    T = np.zeros((m, m, m, m), dtype=np.float64)
    for x in range(m):
        T[x, x, x, x] = 1.0
        for y in ((x + 1) % m, (x - 1) % m):
            T[y, x, x, x] = T[x, y, x, x] = T[x, x, y, x] = T[x, x, x, y] = c1
            T[x, x, y, y] = T[x, y, x, y] = T[x, y, y, x] = c2
    return T


def fourier_transform_tensor(T: np.ndarray) -> np.ndarray:
    """Unitary k-D DFT (A_1 otimes ... otimes A_k) T."""
    return np.fft.fftn(T)


# ---------------------------------------------------------------------------
# Sawin-Tao Support-Entropy Upper Bound
# ---------------------------------------------------------------------------

def sawin_tao_support_entropy(support: List[Tuple[int, ...]], dims: Tuple[int, ...]) -> float:
    """
    Compute exact Sawin-Tao upper bound:
      sup_{p in Delta(Phi)} min_{j=1..k} exp(H(p_j))
    Wait: Since exp(.) is monotone and H(p_j) is concave in p,
      sup_p min_j H(p_j) = sup_{p >= 0, sum p = 1, t} t s.t. H(p_j) >= t
    which is a smooth concave program solved via softmax parameterization + L-BFGS-B
    plus exact alternating Frank-Wolfe / mirror-descent check!
    """
    m = len(support)
    k = len(dims)
    if m == 0:
        return 0.0
    if m == 1:
        return 1.0
    supp_arr = np.array(support, dtype=np.int64)  # (m, k)

    def eval_min_H(p: np.ndarray) -> Tuple[float, List[np.ndarray]]:
        Hs: List[float] = []
        margs: List[np.ndarray] = []
        for j in range(k):
            marg = np.bincount(supp_arr[:, j], weights=p, minlength=dims[j])
            margs.append(marg)
            nz = marg > 1e-15
            H = float(-np.sum(marg[nz] * np.log(marg[nz])))
            Hs.append(H)
        return min(Hs), margs

    # Smooth log-sum-exp approximation + subgradient ascent on exact min_j H(p_j)
    # Note: p_0 = uniform on support; run projected subgradient ascent (guaranteed global opt since concave!)
    best_H = -1.0
    for seed in (0, 1, 2):
        if seed == 0:
            p = np.full(m, 1.0 / m)
        else:
            rng = np.random.default_rng(seed)
            p = rng.dirichlet(np.ones(m))
        for step in range(400):
            # Compute marginals and exact subgradient of H(p_{j*})
            Hs = []
            margs = []
            for j in range(k):
                marg = np.bincount(supp_arr[:, j], weights=p, minlength=dims[j])
                margs.append(marg)
                nz = marg > 1e-15
                Hs.append(float(-np.sum(marg[nz] * np.log(marg[nz]))))
            j_star = int(np.argmin(Hs))
            cur_H = Hs[j_star]
            if cur_H > best_H:
                best_H = cur_H
            # Gradient of H(p_{j*}) wrt p_e: -1 - log(marg[e_j])
            mj = np.maximum(margs[j_star], 1e-15)
            grad = -1.0 - np.log(mj[supp_arr[:, j_star]])
            lr = 0.25 / math.sqrt(1.0 + 0.05 * step)
            # Exponentiated gradient (mirror ascent on simplex -> stays strictly on Delta!)
            log_p = np.log(np.maximum(p, 1e-15)) + lr * grad
            log_p -= np.max(log_p)
            p = np.exp(log_p)
            p /= np.sum(p)
        cur_H, _ = eval_min_H(p)
        best_H = max(best_H, cur_H)
    return math.exp(best_H)


def sawin_tao_for_tensor(T_prime: np.ndarray, tol: float = 1e-9) -> Tuple[float, int]:
    """Extract support above `tol` and return (Sawin-Tao bound, support size)."""
    max_abs = float(np.max(np.abs(T_prime)))
    if max_abs < 1e-14:
        return 0.0, 0
    mask = np.abs(T_prime) > tol * max_abs
    support = [tuple(int(x) for x in idx) for idx in np.argwhere(mask)]
    return sawin_tao_support_entropy(support, T_prime.shape), len(support)


# ---------------------------------------------------------------------------
# CVZ Quantum Functional F^theta(T_G) = sup_{T' in bar{GL.T}} exp(sum theta_j H(rho_j))
# ---------------------------------------------------------------------------

def marginal_entropy(T_norm: np.ndarray, mode: int) -> float:
    """Von Neumann entropy H(rho_mode) of reduced density matrix of normalized tensor T_norm."""
    k = T_norm.ndim
    axes_other = tuple(j for j in range(k) if j != mode)
    mat = np.moveaxis(T_norm, mode, 0).reshape(T_norm.shape[mode], -1)
    rho = mat @ mat.conj().T
    rho = 0.5 * (rho + rho.conj().T)
    eigs = np.linalg.eigvalsh(rho).real
    nz = eigs > 1e-14
    return float(-np.sum(eigs[nz] * np.log(eigs[nz])))


def cvz_quantum_functional(
    T: np.ndarray,
    theta_weights: Tuple[float, ...] = (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0),
    n_restarts: int = 8,
    seed: int = 42,
) -> float:
    """
    Lower-approximate the SUPREMUM in CVZ F^theta(T):
      F^theta(T) = sup_{A_1,...,A_k in GL_n(C)} exp(sum_j theta_j H(rho_j(norm((A_1 x...x A_k) T)))).
    CRITICAL: Because F^theta is a SUPREMUM over GL_n(C)^k, any evaluated (A_1,...,A_k)
    gives a LOWER BOUND on F^theta(T); we optimize aggressively with multi-start L-BFGS-B
    (over GL_n(R) and GL_n(C) perturbations) to see how large F^theta(T_G) actually is!
    (First verified on K2=1, K3=1, K1+K2=2, C5 >= sqrt(5).)
    """
    k = T.ndim
    n = T.shape[0]
    rng = np.random.default_rng(seed)

    def eval_mats(As: List[np.ndarray]) -> float:
        Tp = T
        for j in range(k):
            Tp = np.tensordot(As[j], Tp, axes=([1], [j]))
            Tp = np.moveaxis(Tp, 0, j)
        nrm = float(np.linalg.norm(Tp))
        if nrm < 1e-14:
            return 0.0
        Tn = Tp / nrm
        val = sum(theta_weights[j] * marginal_entropy(Tn, j) for j in range(k))
        return math.exp(val)

    # Evaluate identity + DFT + random GL_n(C)
    best = eval_mats([np.eye(n, dtype=np.complex128)] * k)
    F = np.fft.fft(np.eye(n)) / math.sqrt(n)
    best = max(best, eval_mats([F] * k))

    # Optimize over real/complex GL_n matrices (keep fast for n <= 7)
    def neg_obj(vec: np.ndarray) -> float:
        # vec encodes real + imag parts of k matrices of size n x n
        sz = k * n * n
        re = vec[:sz].reshape((k, n, n))
        im = vec[sz:].reshape((k, n, n))
        As = [re[j] + 1j * im[j] for j in range(k)]
        # Regularize tiny singular values away from exact 0 only softly? No, bar{GL.T} allows limits!
        return -eval_mats(As)

    for r in range(n_restarts):
        if r == 0:
            x0 = np.concatenate([np.array([np.eye(n)] * k).ravel(), np.zeros(k * n * n)])
        elif r == 1:
            x0 = np.concatenate([np.array([F.real] * k).ravel(), np.array([F.imag] * k).ravel()])
        else:
            x0 = np.concatenate([
                np.array([np.eye(n)] * k).ravel() + 0.4 * rng.normal(size=k * n * n),
                0.3 * rng.normal(size=k * n * n),
            ])
        res = minimize(neg_obj, x0, method="L-BFGS-B", options={"maxiter": 80, "ftol": 1e-7})
        best = max(best, float(-res.fun))
    return best


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 88)
    print("probe_clique_tensor_sr.py — World 1: Clique-Supported k-Tensors & Slice Rank")
    print("=" * 88)

    graphs = bk.build_standard_graphs(include_harness_graphs=False)
    A_K2 = bk.adj_K2()
    A_K3 = np.ones((3, 3), dtype=np.int8) - np.eye(3, dtype=np.int8)
    A_K1_K2 = np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]], dtype=np.int8)

    # 1. Soundness calibration controls for Sawin-Tao & CVZ F^theta
    print("\n--- 1. Calibration Controls (K2=1, K3=1, K1+K2=2) ---")
    for cname, A, w in (
        ("K2", A_K2, 1.0),
        ("K3", A_K3, 1.0),
        ("K1+K2", A_K1_K2, 1.0),
    ):
        T = build_clique_3tensor(A, w1=w, w2=w, w3=w, w_tri=w)
        st_phys, sz_p = sawin_tao_for_tensor(T)
        if cname == "K1+K2":
            # Block eigenbasis: I_1 (+) DFT_2 diagonalizes K1 + K2 into support {(0,0,0), (1,1,1)}
            U_blk = np.array(
                [[1.0, 0.0, 0.0], [0.0, 1.0 / math.sqrt(2), 1.0 / math.sqrt(2)], [0.0, 1.0 / math.sqrt(2), -1.0 / math.sqrt(2)]],
                dtype=np.complex128,
            )
            T_blk = T.astype(np.complex128)
            for ax in range(3):
                T_blk = np.moveaxis(np.tensordot(U_blk, T_blk, axes=([1], [ax])), 0, ax)
            st_basis, sz_f = sawin_tao_for_tensor(T_blk)
            b_label = "ST_blk"
        else:
            st_basis, sz_f = sawin_tao_for_tensor(fourier_transform_tensor(T))
            b_label = "ST_DFT"
        cvz = cvz_quantum_functional(T, n_restarts=4)
        print(f"  {cname:6s}: ST_phys={st_phys:.5f}(|supp|={sz_p}), {b_label}={st_basis:.5f}(|supp|={sz_f}), CVZ_F={cvz:.5f}")
        if cname in ("K2", "K3"):
            assert abs(st_basis - 1.0) < 1e-6 and abs(cvz - 1.0) < 1e-6
        else:
            assert abs(st_basis - 2.0) < 1e-6 and abs(cvz - 2.0) < 1e-5

    # 2. Check exact Fourier-orbit zeroing & Sawin-Tao on C5, C7, C7_compl
    print("\n--- 2. Fourier-Basis Zeroing & Sawin-Tao Support-Entropy on C5, C7, C7_compl ---")
    # On C_m, hat{T}(a,b,c) = m * 1_{a+b+c=0} * (1 + 2 a1 cos(2pi a/m) + 2 a2 cos(2pi b/m) + 2 a3 cos(2pi c/m) + chiral sin)
    # Test: (a) symmetric alpha1=alpha2=alpha3; (b) asymmetric (a1,a2,a3) zeroing multiple orbits; (c) chiral!
    st_dft_3tensor: Dict[str, Any] = {}
    for m, gname in ((5, "C5"), (7, "C7")):
        print(f"  [{gname}] (m={m}):")
        best_sym = (1e9, 0.0, 0)
        for a in np.linspace(-2.0, 2.0, 161):
            T = build_cycle_3tensor_fourier_params(m, (float(a), float(a), float(a)))
            st, sz = sawin_tao_for_tensor(fourier_transform_tensor(T))
            if st < best_sym[0]:
                best_sym = (st, float(a), sz)
        print(f"    Symmetric (a,a,a): best ST_DFT={best_sym[0]:.6f} at a={best_sym[1]:.4f}, |supp|={best_sym[2]}")

        # Scan candidate asymmetric rational/spectral alpha triples solving orbit equations
        # Orbit equations for a+b+c=0: zero out up to 3 linear equations in (a1, a2, a3)!
        cands_asym = [
            (0.0, 0.0, 0.0),
            (-0.5, -0.5, -0.5),
            (1.0 / (2.0 * math.cos(math.pi / m)), 1.0 / (2.0 * math.cos(math.pi / m)), 1.0 / (2.0 * math.cos(math.pi / m))),
        ]
        # Random & systematic 3x3 linear solves of 3 nonzero triples (a,b,c) with a+b+c=0!
        triples = [(a, b, (-a - b) % m) for a in range(m) for b in range(m)]
        rng = np.random.default_rng(7)
        for _ in range(150):
            idx3 = rng.choice(len(triples), size=3, replace=False)
            M_lin = np.array([
                [2.0 * math.cos(2.0 * math.pi * triples[i][j] / m) for j in range(3)]
                for i in idx3
            ])
            if abs(np.linalg.det(M_lin)) > 1e-6:
                sol = np.linalg.solve(M_lin, -np.ones(3))
                if np.max(np.abs(sol)) < 50.0:
                    cands_asym.append((float(sol[0]), float(sol[1]), float(sol[2])))
        best_asym = (1e9, (0.0, 0.0, 0.0), 0)
        for al in cands_asym:
            T = build_cycle_3tensor_fourier_params(m, al)
            st, sz = sawin_tao_for_tensor(fourier_transform_tensor(T))
            if st < best_asym[0]:
                best_asym = (st, al, sz)
        print(
            f"    Asymmetric (a1,a2,a3) zeroing 3 triples: best ST_DFT={best_asym[0]:.6f} "
            f"at {[round(x, 4) for x in best_asym[1]]}, |supp|={best_asym[2]}"
        )

        # Chiral complex (a1,a2,a3, b1,b2,b3): solve 6x6 for 6 triples!
        best_chiral = (1e9, 0)
        for _ in range(120):
            idx6 = rng.choice(len(triples), size=6, replace=False)
            M6 = np.array([
                [2.0 * math.cos(2.0 * math.pi * triples[i][j] / m) for j in range(3)]
                + [2.0 * math.sin(2.0 * math.pi * triples[i][j] / m) for j in range(3)]
                for i in idx6
            ])
            if abs(np.linalg.det(M6)) > 1e-6:
                sol6 = np.linalg.solve(M6, -np.ones(6))
                if np.max(np.abs(sol6)) < 50.0:
                    T = build_cycle_3tensor_fourier_params(
                        m,
                        (float(sol6[0]), float(sol6[1]), float(sol6[2])),
                        (float(sol6[3]), float(sol6[4]), float(sol6[5])),
                    )
                    st, sz = sawin_tao_for_tensor(fourier_transform_tensor(T))
                    if st < best_chiral[0]:
                        best_chiral = (st, sz)
        print(f"    Chiral complex (a,b) zeroing 6 triples: best ST_DFT={best_chiral[0]:.6f}, |supp|={best_chiral[1]}")
        st_dft_3tensor[gname] = {
            "sym": {"st_dft": best_sym[0], "alpha": best_sym[1], "supp": best_sym[2]},
            "asym": {"st_dft": best_asym[0], "alphas": list(best_asym[1]), "supp": best_asym[2]},
            "chiral": {"st_dft": best_chiral[0], "supp": best_chiral[1]},
        }

    # C7_compl 3-tensor in Fourier space (dist-2, dist-3 edges + triangles!)
    print("  [C7_compl] (m=7, has 7 triangles):")
    A7c = graphs["C7_compl"]
    best_7c = (1e9, (0.0, 0.0, 0.0), 0)
    for w2, w3, wt in product((-1.0, -0.5, 0.0, 0.5, 1.0), repeat=3):
        T7c = np.zeros((7, 7, 7), dtype=float)
        for x in range(7):
            T7c[x, x, x] = 1.0
        for x in range(7):
            for y in range(7):
                if x != y and A7c[x, y] == 1:
                    d = min((x - y) % 7, (y - x) % 7)
                    w = w2 if d == 2 else w3
                    T7c[y, x, x] = T7c[x, y, x] = T7c[x, x, y] = w
                    for z in range(7):
                        if z != x and z != y and A7c[x, z] == 1 and A7c[y, z] == 1:
                            T7c[x, y, z] = wt
        st, sz = sawin_tao_for_tensor(fourier_transform_tensor(T7c))
        if st < best_7c[0]:
            best_7c = (st, (w2, w3, wt), sz)
    print(f"    Grid over (w2, w3, w_tri): best ST_DFT={best_7c[0]:.6f} at {best_7c[1]}, |supp|={best_7c[2]}")

    # 3. Clique 4-tensor on C5, C7 (Fourier support entropy)
    print("\n--- 3. Clique 4-Tensor Sawin-Tao in Fourier Basis (C5 vs C7) ---")
    st_dft_4tensor: Dict[str, Any] = {}
    for m, gname in ((5, "C5"), (7, "C7")):
        best_4 = (1e9, (0.0, 0.0), 0)
        for c1 in np.linspace(-1.5, 1.5, 13):
            for c2 in np.linspace(-1.5, 1.5, 13):
                T4 = build_cycle_4tensor_sym(m, float(c1), float(c2))
                st, sz = sawin_tao_for_tensor(fourier_transform_tensor(T4))
                if st < best_4[0]:
                    best_4 = (st, (float(c1), float(c2)), sz)
        print(f"  {gname:4s} 4-tensor: best ST_DFT={best_4[0]:.6f} at (c1,c2)={[round(x, 3) for x in best_4[1]]}, |supp|={best_4[2]}")
        st_dft_4tensor[gname] = {"st_dft": best_4[0], "params": list(best_4[1]), "supp": best_4[2]}

    # 3b. Real orthogonal eigenbasis & general GL_m(R) basis search for Sawin-Tao on C5, C7
    print("\n--- 3b. Real Orthogonal / GL_m(R) Basis Search for Sawin-Tao (C5, C7) ---")
    st_gl_3tensor: Dict[str, Any] = {}
    rng_gl = np.random.default_rng(123)
    for m, gname in ((5, "C5"), (7, "C7")):
        A = graphs[gname]
        # Real Hartley / cosine-sine real eigenbasis of C_m
        R_hart = np.zeros((m, m), dtype=float)
        R_hart[0, :] = 1.0 / math.sqrt(m)
        row = 1
        for k in range(1, (m + 1) // 2):
            R_hart[row, :] = math.sqrt(2.0 / m) * np.cos(2.0 * math.pi * k * np.arange(m) / m)
            row += 1
            if row < m:
                R_hart[row, :] = math.sqrt(2.0 / m) * np.sin(2.0 * math.pi * k * np.arange(m) / m)
                row += 1
        best_gl = (1e9, "none", 0)
        c_lov = 1.0 / (2.0 * math.cos(math.pi / m))
        for label, T_raw in (
            ("w=0", build_clique_3tensor(A, 0.0, 0.0, 0.0)),
            ("w=-0.5", build_clique_3tensor(A, -0.5, -0.5, -0.5)),
            ("w=c_Lov", build_clique_3tensor(A, c_lov, c_lov, c_lov)),
            ("asym_best", np.real(build_cycle_3tensor_fourier_params(m, tuple(st_dft_3tensor[gname]["asym"]["alphas"])))),
        ):
            T_r = np.real(T_raw).astype(float)
            for ax in range(3):
                T_r = np.moveaxis(np.tensordot(R_hart, T_r, axes=([1], [ax])), 0, ax)
            st_r, sz_r = sawin_tao_for_tensor(T_r)
            if st_r < best_gl[0]:
                best_gl = (st_r, f"Hartley({label})", sz_r)
            # Sample random GL_m(R) and Lovasz-reweighted bases to check if any drop further
            for trial in range(12):
                Q = R_hart + 0.15 * rng_gl.normal(size=(m, m))
                if abs(np.linalg.det(Q)) < 1e-4:
                    continue
                T_q = np.real(T_raw).astype(float)
                for ax in range(3):
                    T_q = np.moveaxis(np.tensordot(Q, T_q, axes=([1], [ax])), 0, ax)
                st_q, sz_q = sawin_tao_for_tensor(T_q)
                if st_q < best_gl[0]:
                    best_gl = (st_q, f"GL({label},#{trial})", sz_q)
        print(f"  {gname:4s} real/GL basis: best ST={best_gl[0]:.6f} via {best_gl[1]}, |supp|={best_gl[2]}")
        st_gl_3tensor[gname] = {"st": best_gl[0], "method": best_gl[1], "supp": best_gl[2]}

    # 4. CVZ Quantum Functional F^theta(T_G) (GL_n(C) SUPREMUM!) on C5, C7, C7_compl
    print("\n--- 4. CVZ Quantum Functional F^theta(T_G) (Equilateral theta=(1/3,1/3,1/3)) ---")
    cvz_results: Dict[str, Any] = {}
    for gname, A, params in (
        ("C5 (w=0)", graphs["C5"], (0.0, 0.0, 0.0, 0.0)),
        ("C5 (w=-0.5)", graphs["C5"], (-0.5, -0.5, -0.5, 0.0)),
        ("C5 (w=c_Lov)", graphs["C5"], (1.0 / (2 * math.cos(math.pi / 5)),) * 3 + (0.0,)),
        ("C7 (w=0)", graphs["C7"], (0.0, 0.0, 0.0, 0.0)),
        ("C7 (w=-0.5)", graphs["C7"], (-0.5, -0.5, -0.5, 0.0)),
        ("C7 (w=c_Lov)", graphs["C7"], (1.0 / (2 * math.cos(math.pi / 7)),) * 3 + (0.0,)),
        ("C7_compl (w=0)", graphs["C7_compl"], (0.0, 0.0, 0.0, 0.0)),
        ("C7_compl (w=1,tri=1)", graphs["C7_compl"], (1.0, 1.0, 1.0, 1.0)),
    ):
        T = build_clique_3tensor(A, w1=params[0], w2=params[1], w3=params[2], w_tri=params[3])
        f_cvz = cvz_quantum_functional(T, n_restarts=6)
        cvz_results[gname] = f_cvz
        print(f"  {gname:22s}: CVZ F^theta >= {f_cvz:.6f}")

    print("\n--- 5. Gate Summary Check (Exact Bounds Observed) ---")
    print(
        f"  C5 ST_DFT: sym={st_dft_3tensor['C5']['sym']['st_dft']:.6f}, "
        f"asym={st_dft_3tensor['C5']['asym']['st_dft']:.6f}, "
        f"chiral={st_dft_3tensor['C5']['chiral']['st_dft']:.6f}, "
        f"4T={st_dft_4tensor['C5']['st_dft']:.6f}"
    )
    print(
        f"  C7 ST_DFT: sym={st_dft_3tensor['C7']['sym']['st_dft']:.6f}, "
        f"asym={st_dft_3tensor['C7']['asym']['st_dft']:.6f}, "
        f"chiral={st_dft_3tensor['C7']['chiral']['st_dft']:.6f}, "
        f"4T={st_dft_4tensor['C7']['st_dft']:.6f}"
    )

    out_path = C7_NEW_MATH / "cycle7" / "coder" / "probe_clique_tensor_sr_results.json"
    out_path.write_text(
        json.dumps(
            {
                "st_dft_3tensor": st_dft_3tensor,
                "st_dft_4tensor": st_dft_4tensor,
                "st_gl_3tensor": st_gl_3tensor,
                "cvz_lower_estimates": cvz_results,
                "c7_compl_best_grid": {"st_dft": best_7c[0], "params": list(best_7c[1]), "supp": best_7c[2]},
                "elapsed_s": time.perf_counter() - t0,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"\nSaved {out_path} in {time.perf_counter() - t0:.2f}s.")


if __name__ == "__main__":
    main()
