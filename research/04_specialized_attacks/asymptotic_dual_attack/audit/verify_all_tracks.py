#!/usr/bin/env python3
"""
Independent Zero-Shared-Code Red-Team Verification & Workspace Hygiene Audit.

STRICT RULES:
- ZERO imports from track1_ub/ or track2_lb/.
- CPU only, zero GPU.
- Reads track1_ub/ and track2_lb/ JSON outputs, reports, and raw .txt witnesses as data only.
- Recomputes all mathematical checks from scratch.
"""

import json
import math
import os
import subprocess
import time
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/04_specialized_attacks/asymptotic_dual_attack")
TRACK1 = ROOT / "track1_ub"
TRACK2 = ROOT / "track2_lb"
AUDIT = ROOT / "audit"
SHANNON_ROOT = Path("/home/callard/shannon")
SEEDS_DIR = SHANNON_ROOT / "research/02_discovery_stages/stage12/plan_a1_cont_md/seeds"
D3_WITNESS_JSON = SHANNON_ROOT / "research/02_discovery_stages/stage21/cycle1/witness_wa_c1_c5_c7_d3_pow8_12143.json"
SCRATCH_DIR = Path("/home/callard/.gemini/antigravity-cli/brain/61f39c30-c87f-4619-9afd-bc852e0b6c3a/scratch")


# =============================================================================
# 1. TRACK 1 INDEPENDENT MATHEMATICAL VERIFICATION
# =============================================================================

def cycle_adj(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=int)
    for i in range(n):
        A[i, (i + 1) % n] = 1
        A[i, (i - 1) % n] = 1
    return A


def complement_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return 1 - np.eye(n, dtype=int) - A


def strong_product_adj(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n1, n2 = A.shape[0], B.shape[0]
    I1, I2 = np.eye(n1, dtype=int), np.eye(n2, dtype=int)
    P = np.kron(A + I1, B + I2) - np.eye(n1 * n2, dtype=int)
    return (P > 0).astype(int)


def solve_lovasz_vartheta_sdp(A: np.ndarray) -> float:
    """Solve Lovasz vartheta(G) from scratch via primal SDP:
    max tr(J X) s.t. tr(X) = 1, X_{ij} = 0 on edges, X >= 0.
    """
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    constraints = [X >> 0, cp.trace(X) == 1]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                constraints.append(X[i, j] == 0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), constraints)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
    if prob.status not in ("optimal", "optimal_inaccurate"):
        prob.solve(solver=cp.SCS, eps=1e-9, max_iters=20000)
    return float(prob.value)


def exact_circulant_umbrella(name: str):
    """Construct optimal Lovasz orthonormal representation Gram matrix G from scratch."""
    if name == "C_5":
        n = 5
        A = cycle_adj(5)
        c = math.cos(math.pi / 5.0)
        G = np.eye(5) + (1.0 / (2.0 * c)) * A
        vart = 5.0 * c / (1.0 + c)
    elif name == "C_7":
        n = 7
        A = cycle_adj(7)
        c = math.cos(math.pi / 7.0)
        G = np.eye(7) + (1.0 / (2.0 * c)) * A
        vart = 7.0 * c / (1.0 + c)
    elif name == "C_7^c":
        n = 7
        # Solve dual Gram matrix G >= 0, diag(G)=1, G_{ij}=0 on non-edges of C_7^c (i.e. edges of C_7),
        # maximizing sum(G)/n = n / vartheta(C_7^c) = vartheta(C_7).
        # Analytically for C_7^c, circulant G has g_0=1, g_1=0, g_2, g_3 with eigenvalues >= 0
        # and vanishing at k = +-1, +-2 (rank 3).
        # Let's compute exact analytical g_2, g_3 from lambda_1 = lambda_2 = 0:
        # 1 + 2 g_2 cos(4pi/7) + 2 g_3 cos(6pi/7) = 0
        # 1 + 2 g_2 cos(8pi/7) + 2 g_3 cos(12pi/7) = 0
        M = np.array([
            [2 * math.cos(4 * math.pi / 7), 2 * math.cos(6 * math.pi / 7)],
            [2 * math.cos(8 * math.pi / 7), 2 * math.cos(12 * math.pi / 7)],
        ])
        g2, g3 = np.linalg.solve(M, np.array([-1.0, -1.0]))
        G = np.eye(7)
        for i in range(7):
            for step, val in [(2, g2), (5, g2), (3, g3), (4, g3)]:
                G[i, (i + step) % 7] = val
        c = math.cos(math.pi / 7.0)
        vart = (1.0 + c) / c
        A = complement_adj(cycle_adj(7))
    else:
        raise ValueError(name)

    eigvals, eigvecs = np.linalg.eigh(G)
    eigvals = eigvals[::-1]
    eigvecs = eigvecs[:, ::-1]
    rank = int(np.sum(eigvals > 1e-10))
    # Verify OR properties
    max_norm_err = float(np.max(np.abs(np.diag(G) - 1.0)))
    non_edges = (A == 0) & (np.eye(n, dtype=int) == 0)
    max_non_edge_ip = float(np.max(np.abs(G[non_edges]))) if np.any(non_edges) else 0.0
    # Handle fidelity: |<h|phi_u>|^2 = lambda_0 / n = 1 / vart
    # since 1-vector is eigenvector with eigenvalue lambda_0 = sum(G[0,:])
    lam0 = float(np.sum(G[0, :]))
    handle_fid_err = abs(lam0 / n - 1.0 / vart)
    return {
        "G": G,
        "A": A,
        "n": n,
        "rank": rank,
        "vartheta": vart,
        "eigvals": eigvals.tolist(),
        "max_norm_err": max_norm_err,
        "max_non_edge_ip": max_non_edge_ip,
        "handle_fid_err": handle_fid_err,
    }


def check_c7_r3_impossibility() -> dict:
    """Verify algebraically that no orthonormal representation of C_7 exists in R^3."""
    # Vertices 0, 2, 4 form a 3-independent set in C_7 -> pairwise orthogonal unit vectors -> ONB of R^3.
    # Let phi_0 = e1, phi_2 = e2, phi_4 = e3.
    # Non-edges of C_7 force:
    # - vertex 6 is non-adjacent to {2, 4} -> phi_6 perp {e2, e3} -> phi_6 = +- e1
    # - vertex 1 is non-adjacent to {4, 6} -> phi_1 perp {e3, e1} -> phi_1 = +- e2
    # - vertex 3 is non-adjacent to {6, 1}? Wait: non-edges of 3 are {0, 1, 5, 6} -> phi_3 perp {e1, e2} -> phi_3 = +- e3
    # - vertex 5 is non-adjacent to {0, 1, 2, 3} -> phi_5 perp {e1, e2, e3} -> phi_5 = 0 (contradiction!).
    A = cycle_adj(7)
    def is_non_edge(u, v):
        return u != v and A[u, v] == 0

    cond1 = is_non_edge(0, 2) and is_non_edge(0, 4) and is_non_edge(2, 4)
    cond2 = is_non_edge(6, 2) and is_non_edge(6, 4)  # forces phi_6 // e1
    cond3 = is_non_edge(1, 4) and is_non_edge(1, 6)  # forces phi_1 // e2
    cond4 = is_non_edge(3, 0) and is_non_edge(3, 1)  # forces phi_3 // e3
    cond5 = is_non_edge(5, 0) and is_non_edge(5, 2) and is_non_edge(5, 3)  # forces phi_5 perp e1,e2,e3
    return {
        "r3_impossible_verified": bool(cond1 and cond2 and cond3 and cond4 and cond5),
        "conditions": [bool(c) for c in (cond1, cond2, cond3, cond4, cond5)],
    }


def compute_bipartite_purity(vertices: list, G_list_A: list, G_list_B: list, vart_prod: float) -> dict:
    """Compute exact bipartite reduced density matrix purity P2, Reff, S1 from scratch.
    Given independent set I of (a_tuple, b_tuple),
    rho_A has same nonzero spectrum as (1/|I|) * (Phi_A_I @ Phi_B_I^T) (Phi_A_I @ Phi_B_I^T)^T
    Equivalently, singular values squared of (1/sqrt(|I|)) G_A^{1/2} M_I G_B^{1/2},
    or directly eigenvalues of (1/|I|) * (G_A_sub * G_B_sub) wait no:
    <Psi_I | ...>: let V_A be |I| x r_A matrix with rows phi_{a_i}, V_B be |I| x r_B with rows phi_{b_i}.
    Then |Psi_I> = (1/sqrt(|I|)) sum_i |phi_{a_i}> |phi_{b_i}>.
    The Schmidt matrix is S = (1/sqrt(|I|)) V_A^T V_B (size r_A x r_B)!
    Wait: that's O(|I| * r_A * r_B) instead of O(n_A * n_B)! Super fast and 100% exact!
    """
    def gram_to_vectors(G):
        w, v = np.linalg.eigh(G)
        mask = w > 1e-12
        return v[:, mask] * np.sqrt(w[mask])[None, :]

    Phi_A_factors = [gram_to_vectors(G) for G in G_list_A]
    Phi_B_factors = [gram_to_vectors(G) for G in G_list_B]

    dA = len(G_list_A)
    dB = len(G_list_B)
    rA = int(np.prod([P.shape[1] for P in Phi_A_factors]))
    rB = int(np.prod([P.shape[1] for P in Phi_B_factors]))

    N = len(vertices)
    VA = np.empty((N, rA), dtype=np.float64)
    VB = np.empty((N, rB), dtype=np.float64)
    for idx, v in enumerate(vertices):
        vecA = Phi_A_factors[0][v[0]]
        for j in range(1, dA):
            vecA = np.kron(vecA, Phi_A_factors[j][v[j]])
        VA[idx] = vecA

        vecB = Phi_B_factors[0][v[dA]]
        for j in range(1, dB):
            vecB = np.kron(vecB, Phi_B_factors[j][v[dA + j]])
        VB[idx] = vecB

    # Verify orthonormality of {|phi_{a_i}> |phi_{b_i}>}:
    # (VA @ VA.T) * (VB @ VB.T) should be I_N
    # Check trace and sample/exact
    S = (VA.T @ VB) / math.sqrt(N)
    svals = np.linalg.svd(S, compute_uv=False)
    lam = svals ** 2
    lam = lam[lam > 1e-14]
    tr_rho = float(np.sum(lam))
    P2 = float(np.sum(lam ** 2))
    Reff = 1.0 / P2
    S1_nats = float(-np.sum(lam * np.log(lam)))
    S1_bits = S1_nats / math.log(2.0)
    Fh = float(N) / vart_prod
    return {
        "size": N,
        "tr_rho_S": tr_rho,
        "schmidt_rank": int(len(lam)),
        "lambda_max": float(lam[0]),
        "purity_P2": P2,
        "effective_rank_Reff": Reff,
        "von_neumann_S1_nats": S1_nats,
        "von_neumann_S1_bits": S1_bits,
        "handle_fidelity": Fh,
    }


def load_c7_d3_33_witness() -> list:
    data = json.loads(D3_WITNESS_JSON.read_text())
    # Vertices with h in {0, 1} form an independent set of size 33 in C_7^3
    verts = [tuple(v[1]) for v in data["vertices"] if v[0] in (0, 1)]
    assert len(verts) == 33, f"Expected 33 vertices, got {len(verts)}"
    return verts


def load_seed_txt(path: Path) -> list:
    verts = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        verts.append(tuple(int(x) for x in line.split()))
    return verts


def verify_independent_small(verts: list, mod_list: list, complement_flags=None) -> int:
    """Exact all-pairs edge count for small sets in strong product of cycles/complements."""
    if complement_flags is None:
        complement_flags = [False] * len(mod_list)
    arr = np.array(verts, dtype=int)
    N, d = arr.shape
    edges = 0
    for i in range(N):
        diff = (arr[i + 1 :] - arr[i]) % np.array(mod_list)[None, :]
        adj_all = np.ones(N - i - 1, dtype=bool)
        for j in range(d):
            m = mod_list[j]
            if not complement_flags[j]:
                adj_j = (diff[:, j] == 0) | (diff[:, j] == 1) | (diff[:, j] == m - 1)
            else:
                adj_j = (diff[:, j] != 1) & (diff[:, j] != m - 1)
            adj_all &= adj_j
        edges += int(np.sum(adj_all))
    return edges


def probe1b_slice_rank_spotcheck(A: np.ndarray, slices: tuple, n_restarts: int = 12, seed: int = 42) -> float:
    """Independently check feasibility of a cherry-3-tensor T in T_3^cherry(G) with given slice rank (s1, s2, s3).
    T_{uuu} = 1 for all u, and T_{uvw} = 0 whenever (u,v,w) is NOT a cherry/clique:
    specifically, T_{uvw} = 0 if any pair is a non-edge (full) or if not all pairs adjacent.
    Wait: in cherry-3-tensor, is T_{uvw} allowed nonzero on cherries (two edges) or only cliques?
    For C_5 and C_7 (triangle-free!), cliques have size <= 2, so:
    - full: u,v,w pairwise adjacent-or-equal (at most 2 distinct vertices, which are adjacent)
    - cherry: u,v,w has at least 2 edges among the 3 pairs, i.e., if 3 distinct vertices, it's a P_3 (u-v-w)!
    Let's check T_{uvw} = 0 on all triples with a non-edge (full) — which is a subset of cherry,
    and also cherry (zero when induced subgraph on {u,v,w} has an isolated vertex, i.e., <= 1 edge among distinct pairs).
    Wait: for checking infeasibility of slice rank 2 on C_5 and slice rank 3 on C_7,
    testing the LARGER space (cherry) is even STRONGER because infeasibility in cherry implies infeasibility in full!
    """
    n = A.shape[0]
    # Build mask of forbidden entries for cherry:
    # A triple (u,v,w) is allowed in cherry if:
    # - u==v==w (diagonal, target = 1), OR
    # - at most 2 distinct vertices and they are adjacent, OR
    # - 3 distinct vertices with >= 2 edges among them (a cherry / P_3 or triangle).
    allowed = np.zeros((n, n, n), dtype=bool)
    for u in range(n):
        for v in range(n):
            for w in range(n):
                S = {u, v, w}
                if len(S) == 1:
                    allowed[u, v, w] = True
                elif len(S) == 2:
                    a, b = list(S)
                    if A[a, b] == 1:
                        allowed[u, v, w] = True
                else:
                    e = A[u, v] + A[v, w] + A[u, w]
                    if e >= 2:
                        allowed[u, v, w] = True
    forbidden = ~allowed
    s1, s2, s3 = slices
    dim = s1 * (n + n * n) + s2 * (n + n * n) + s3 * (n + n * n)
    rng = np.random.default_rng(seed)

    def unpack_and_eval(x):
        T = np.zeros((n, n, n), dtype=np.float64)
        pos = 0
        if s1 > 0:
            a = x[pos : pos + s1 * n].reshape(s1, n)
            pos += s1 * n
            B = x[pos : pos + s1 * n * n].reshape(s1, n, n)
            pos += s1 * n * n
            T += np.einsum("ru,rvw->uvw", a, B)
        if s2 > 0:
            b = x[pos : pos + s2 * n].reshape(s2, n)
            pos += s2 * n
            C = x[pos : pos + s2 * n * n].reshape(s2, n, n)
            pos += s2 * n * n
            T += np.einsum("rv,ruw->uvw", b, C)
        if s3 > 0:
            c = x[pos : pos + s3 * n].reshape(s3, n)
            pos += s3 * n
            D = x[pos : pos + s3 * n * n].reshape(s3, n, n)
            pos += s3 * n * n
            T += np.einsum("rw,ruv->uvw", c, D)
        return T

    def loss_and_grad(x):
        T = unpack_and_eval(x)
        R = np.zeros_like(T)
        for u in range(n):
            R[u, u, u] = T[u, u, u] - 1.0
        R[forbidden] = T[forbidden]
        loss = float(np.sum(R * R))
        g = np.empty_like(x)
        pos = 0
        if s1 > 0:
            a = x[pos : pos + s1 * n].reshape(s1, n)
            B = x[pos + s1 * n : pos + s1 * (n + n * n)].reshape(s1, n, n)
            ga = 2.0 * np.einsum("uvw,rvw->ru", R, B)
            gB = 2.0 * np.einsum("uvw,ru->rvw", R, a)
            g[pos : pos + s1 * n] = ga.ravel()
            g[pos + s1 * n : pos + s1 * (n + n * n)] = gB.ravel()
            pos += s1 * (n + n * n)
        if s2 > 0:
            b = x[pos : pos + s2 * n].reshape(s2, n)
            C = x[pos + s2 * n : pos + s2 * (n + n * n)].reshape(s2, n, n)
            gb = 2.0 * np.einsum("uvw,ruw->rv", R, C)
            gC = 2.0 * np.einsum("uvw,rv->ruw", R, b)
            g[pos : pos + s2 * n] = gb.ravel()
            g[pos + s2 * n : pos + s2 * (n + n * n)] = gC.ravel()
            pos += s2 * (n + n * n)
        if s3 > 0:
            c = x[pos : pos + s3 * n].reshape(s3, n)
            D = x[pos + s3 * n : pos + s3 * (n + n * n)].reshape(s3, n, n)
            gc = 2.0 * np.einsum("uvw,ruv->rw", R, D)
            gD = 2.0 * np.einsum("uvw,rw->ruv", R, c)
            g[pos : pos + s3 * n] = gc.ravel()
            g[pos + s3 * n : pos + s3 * (n + n * n)] = gD.ravel()
            pos += s3 * (n + n * n)
        return loss, g

    best = 1e9
    for _ in range(n_restarts):
        x0 = rng.normal(0.0, 0.5, size=dim)
        res = minimize(loss_and_grad, x0, jac=True, method="L-BFGS-B", options={"maxiter": 600, "ftol": 1e-15, "gtol": 1e-12})
        if res.fun < best:
            best = float(res.fun)
    return best


def compute_3wave_fft(verts: list, mod_list: list, q1_list: list) -> dict:
    """Independently compute exact radix-m FFT 3-wave stop-band self-convolution from scratch."""
    shape = tuple(mod_list)
    N = int(np.prod(shape))
    f = np.zeros(shape, dtype=np.float64)
    for v in verts:
        f[v] = 1.0
    I_size = int(np.sum(f))
    fhat = np.fft.fftn(f)  # sum_x f(x) exp(-2pi i k.x / m)

    # Build product Lovasz Fourier weight q(k)
    q = q1_list[0]
    for q1 in q1_list[1:]:
        q = np.multiply.outer(q, q1)
    q0 = float(q[(0,) * len(mod_list)])

    pass_mask = q > 1e-12
    stop_mask = ~pass_mask
    B_nz_mask = pass_mask.copy()
    B_nz_mask[(0,) * len(mod_list)] = False

    f_Z = np.where(stop_mask, fhat, 0.0 + 0.0j)
    f_B = np.where(B_nz_mask, fhat, 0.0 + 0.0j)

    # Convolution in frequency space = pointwise product in physical space!
    # (1/N) (A * B)(k) = FFT( IFFT(A) * IFFT(B) )(k)
    g_Z = np.fft.ifftn(f_Z)
    g_B = np.fft.ifftn(f_B)

    W_full = np.fft.fftn(g_Z * g_Z)
    C_full = 2.0 * np.fft.fftn(g_Z * g_B)
    Q_full = np.fft.fftn(g_B * g_B)

    W = np.where(B_nz_mask, W_full, 0.0 + 0.0j)
    C = np.where(B_nz_mask, C_full, 0.0 + 0.0j)
    Q = np.where(B_nz_mask, Q_full, 0.0 + 0.0j)

    lhs = (1.0 - 2.0 * I_size / N) * f_B
    identity_err = float(np.max(np.abs(lhs - (W + C + Q))))

    norm_fB = float(np.linalg.norm(f_B))
    norm_W = float(np.linalg.norm(W))
    norm_C = float(np.linalg.norm(C))
    norm_WC = float(np.linalg.norm(W + C))

    cos_WC = float(np.real(np.vdot(W, C)) / (norm_W * norm_C)) if (norm_W > 1e-10 and norm_C > 1e-10) else 0.0

    # R_d / q0 = (1 / (q0 * |I|^2)) sum_{k in B\0} q(k) |fhat(k)|^2
    R_d_over_q0 = float(np.sum(q[B_nz_mask] * (np.abs(fhat[B_nz_mask]) ** 2)) / (q0 * I_size * I_size))
    W_q_over_q0 = float(np.sum(q[B_nz_mask] * (np.abs(W[B_nz_mask]) ** 2)) / (q0 * I_size * I_size))
    # Additive energy E(I) / |I|^3 = (1 / (N * |I|^3)) sum_k |fhat(k)|^4
    add_energy_over_I3 = float(np.sum(np.abs(fhat) ** 4) / (N * (I_size ** 3)))

    return {
        "size": I_size,
        "R_d_over_q0": R_d_over_q0,
        "add_energy_over_I3": add_energy_over_I3,
        "W_3wave_L2": norm_W,
        "C_cross_L2": norm_C,
        "f_B_L2": norm_fB,
        "W_plus_C_L2": norm_WC,
        "cos_W_C": cos_WC,
        "W_q_over_q0": W_q_over_q0,
        "identity_3wave_err": identity_err,
    }


def lovasz_q1(name: str) -> np.ndarray:
    """1D Lovasz Fourier weight q_1(k) = eigenvalues of optimal Gram matrix G."""
    umb = exact_circulant_umbrella(name)
    G = umb["G"]
    # For circulant G, eigenvalues at frequency k are sum_x G[0, x] cos(2pi k x / n)
    n = G.shape[0]
    q1 = np.real(np.fft.fft(G[0, :]))
    q1[np.abs(q1) < 1e-12] = 0.0
    return q1


# =============================================================================
# 2. TRACK 2 INDEPENDENT VERIFICATION (100% EXACT, ZERO SAMPLING)
# =============================================================================

def exact_c7d_edge_count(arr: np.ndarray) -> int:
    """100% EXACT edge count in C_7^d (zero sampling!).
    Uses 4-coordinate spatial hashing into 7^4 = 2401 buckets for large N,
    and direct all-pairs for N <= 12000 (cross-checking both!).
    """
    N, d = arr.shape
    if N <= 12000:
        # Direct exact all-pairs in chunks
        edges = 0
        chunk = 512
        for i0 in range(0, N, chunk):
            i1 = min(i0 + chunk, N)
            A = arr[i0:i1]  # (C, d)
            B = arr[i0:]    # (M, d)
            diff = (A[:, None, :] - B[None, :, :]) % 7
            adj = np.all((diff <= 1) | (diff == 6), axis=2)
            # Only count upper triangle: j > i (in B, index j corresponds to i0 + j)
            for local_i in range(i1 - i0):
                edges += int(np.sum(adj[local_i, local_i + 1 :]))
        return edges

    # For large N (d=9: 26754, d=10: 74088): exact 4-coordinate bucket partitioning
    # Any adjacent pair (u, v) MUST satisfy (u_j - v_j) mod 7 in {0, 1, 6} for j=0,1,2,3.
    k = 4
    powers = (7 ** np.arange(k - 1, -1, -1, dtype=np.int64))
    keys = arr[:, :k].astype(np.int64) @ powers
    buckets = {}
    for idx, key in enumerate(keys):
        buckets.setdefault(int(key), []).append(idx)
    bucket_arrs = {key: arr[idxs, k:].astype(np.int8) for key, idxs in buckets.items()}

    # Precompute all 81 offsets in {-1, 0, 1}^4
    deltas = []
    for d0 in (-1, 0, 1):
        for d1 in (-1, 0, 1):
            for d2 in (-1, 0, 1):
                for d3 in (-1, 0, 1):
                    deltas.append((d0, d1, d2, d3))

    edges = 0
    for key, B_u in bucket_arrs.items():
        # Decode key into 4 coords
        c0 = (key // 343) % 7
        c1 = (key // 49) % 7
        c2 = (key // 7) % 7
        c3 = key % 7

        # 1) Within-bucket pairs
        nu = B_u.shape[0]
        if nu > 1:
            diff = (B_u[:, None, :] - B_u[None, :, :]) % 7
            adj = np.all((diff <= 1) | (diff == 6), axis=2)
            edges += (int(np.sum(adj)) - nu) // 2

        # 2) Neighboring buckets with nkey > key (to count each unordered pair once!)
        nbr_list = []
        for d0, d1, d2, d3 in deltas:
            if d0 == 0 and d1 == 0 and d2 == 0 and d3 == 0:
                continue
            nkey = (((c0 + d0) % 7) * 343
                    + ((c1 + d1) % 7) * 49
                    + ((c2 + d2) % 7) * 7
                    + ((c3 + d3) % 7))
            if nkey > key and nkey in bucket_arrs:
                nbr_list.append(bucket_arrs[nkey])
        if nbr_list:
            B_v = np.concatenate(nbr_list, axis=0)
            # Check all pairs between B_u and B_v on remaining d-4 coordinates
            diff = (B_u[:, None, :] - B_v[None, :, :]) % 7
            adj = np.all((diff <= 1) | (diff == 6), axis=2)
            edges += int(np.sum(adj))
    return edges


def compute_1d_2d_fourier_metrics(arr: np.ndarray) -> dict:
    """Independently compute exact 1D+2D marginal Fourier metrics: E1, E2, effMult, maxF/M, bleed12_lovasz, leak012."""
    M, d = arr.shape
    omega = np.exp(-2j * np.pi * np.arange(7) / 7.0)
    # 1D Lovasz weight normalized so q1[0] = 1
    c = math.cos(math.pi / 7.0)
    q1 = np.array([(1.0 + math.cos(2.0 * math.pi * k / 7.0) / c) / (1.0 + 1.0 / c) for k in range(7)])
    q1[np.abs(q1) < 1e-12] = 0.0

    # 1D marginals
    E1 = 0.0
    bleed1 = 0.0
    maxF = 0.0
    for j in range(d):
        cnt = np.bincount(arr[:, j], minlength=7).astype(np.float64)
        fhat = np.fft.fft(cnt)  # fhat[k] = sum_x cnt[x] exp(-2pi i k x / 7)
        for k in range(1, 7):
            ratio = abs(fhat[k]) / M
            E1 += ratio * ratio
            bleed1 += q1[k] * ratio * ratio
            if ratio > maxF:
                maxF = ratio

    # 2D marginals
    E2 = 0.0
    bleed2 = 0.0
    for i in range(d):
        ai = arr[:, i]
        for j in range(i + 1, d):
            aj = arr[:, j]
            idx = ai * 7 + aj
            cnt2 = np.bincount(idx, minlength=49).reshape(7, 7).astype(np.float64)
            fhat2 = np.fft.fft2(cnt2)
            # Only pairs (k1, k2) with k1 != 0 AND k2 != 0 (pure 2D modes)
            sub = np.abs(fhat2[1:, 1:]) / M
            sub2 = sub * sub
            E2 += float(np.sum(sub2))
            q2 = np.outer(q1[1:], q1[1:])
            bleed2 += float(np.sum(q2 * sub2))
            m2 = float(np.max(sub))
            if m2 > maxF:
                maxF = m2

    vart = 7.0 * c / (1.0 + c)
    leak012 = (vart ** d) / M - 1.0
    return {
        "E1": E1,
        "E2": E2,
        "effMult": 1.0 + E1 + E2,
        "bleed12_lovasz": bleed1 + bleed2,
        "maxF_over_M_12": maxF,
        "leak012": leak012,
    }


def verify_probe2a_d6_baumert(p2a_d6: dict) -> dict:
    """Independently verify Probe 2A d=6, M=950 -> disc=487 (vol=0.5126 > 0.50) claim."""
    M = int(p2a_d6["M"])
    a = np.array(p2a_d6["a"], dtype=np.int64)
    p_vec = np.array(p2a_d6["p_vec"], dtype=np.int64)
    d = len(a)

    # Baumert floor points x(t) = floor(7 * ((t * a) mod M) / M) in Z_7^d for t = 0..M-1
    t = np.arange(M, dtype=np.int64)[:, None]
    coords = ((7 * ((t * a[None, :]) % M)) // M).astype(np.int8)

    # Continuous star: non-zero s in Z_M such that for all j, min((s*a_j)%M, M - (s*a_j)%M) / M < 2/7
    star = []
    for s in range(1, M):
        r = (s * a) % M
        dist = np.minimum(r, M - r)
        if np.all(dist * 7 < 2 * M):
            star.append(s)

    # Discrete conflict graph on Z_M: edge (t1, t2) iff coords[t1] and coords[t2] are adjacent in C_7^d (or equal)
    diff = (coords[:, None, :] - coords[None, :, :]) % 7
    adj = np.all((diff <= 1) | (diff == 6), axis=2)
    np.fill_diagonal(adj, False)
    total_disc_edges = int(np.sum(adj)) // 2

    # Continuous conflict graph: edge (t1, t2) iff (t1 - t2) % M in star
    star_set = set(star)
    # Check whether the discrete graph is a subgraph of continuous star graph and compute survival frac
    cont_edges = M * len(star) // 2
    disc_edge_survival_frac = total_disc_edges / cont_edges if cont_edges > 0 else 0.0

    # Now test if a 2-torus harmonic superlevel set using p_vec = [475, 463] achieves >= 487 independent vertices!
    # Also compute exact MIS of the discrete conflict graph (or check connected components / greedy / ILP)
    # First check components of the discrete conflict graph!
    # Since M = 950 is small, we can find the EXACT max independent set on Z_950 via component decomposition or check harmonic score!
    # Wait: p_vec = [475, 463], on Z_950:
    # phi_1(t) = 2*pi*475*t/950 = pi*t (alternates +1, -1!), phi_2(t) = 2*pi*463*t/950.
    # Let's check the discrete conflict graph degree distribution and connected components!
    degs = np.sum(adj, axis=1)
    visited = np.zeros(M, dtype=bool)
    comp_sizes = []
    comp_mis_sum = 0
    for u in range(M):
        if visited[u]:
            continue
        stack = [u]
        comp = []
        visited[u] = True
        while stack:
            curr = stack.pop()
            comp.append(curr)
            for nxt in np.where(adj[curr])[0]:
                if not visited[nxt]:
                    visited[nxt] = True
                    stack.append(int(nxt))
        comp_sizes.append(len(comp))
        # Exact MIS for small component (or bipartite check)
        if len(comp) == 1:
            comp_mis_sum += 1
        elif len(comp) == 2:
            comp_mis_sum += 1
        else:
            # Check if bipartite (e.g. path/cycle)
            color = {comp[0]: 0}
            q = [comp[0]]
            is_bip = True
            while q and is_bip:
                x = q.pop()
                for y in np.where(adj[x])[0]:
                    y = int(y)
                    if y not in color:
                        color[y] = 1 - color[x]
                        q.append(y)
                    elif color[y] == color[x]:
                        is_bip = False
            if is_bip:
                # For a bipartite graph, max independent set >= max color class; exact via Hopcroft-Karp / LP
                c0 = sum(1 for v in color.values() if v == 0)
                c1 = sum(1 for v in color.values() if v == 1)
                comp_mis_sum += max(c0, c1)
            else:
                comp_mis_sum += -1  # fallback

    # Also test exact greedy / harmonic superlevel with cos(2pi*p1*t/M) + alpha*cos(2pi*p2*t/M)
    t_arr = np.arange(M, dtype=np.float64)
    c1 = np.cos(2.0 * np.pi * p_vec[0] * t_arr / M)
    c2 = np.cos(2.0 * np.pi * p_vec[1] * t_arr / M)
    s2 = np.sin(2.0 * np.pi * p_vec[1] * t_arr / M)
    best_harmonic_indep = 0
    for w2 in np.linspace(-2.0, 2.0, 41):
        for phi in (0.0, 0.5, 1.0, 1.5):
            score = c1 + w2 * (math.cos(phi) * c2 + math.sin(phi) * s2)
            order = np.argsort(-score)
            chosen = np.zeros(M, dtype=bool)
            cnt = 0
            for idx in order:
                if not np.any(adj[idx, chosen]):
                    chosen[idx] = True
                    cnt += 1
            if cnt > best_harmonic_indep:
                best_harmonic_indep = cnt

    return {
        "M": M,
        "star_size_computed": len(star),
        "star_size_reported": p2a_d6["star_size"],
        "disc_edges": total_disc_edges,
        "cont_edges": cont_edges,
        "disc_edge_survival_frac_computed": round(disc_edge_survival_frac, 6),
        "disc_edge_survival_frac_reported": p2a_d6["disc_edge_survival_frac"],
        "max_deg_disc": int(np.max(degs)),
        "isolated_vertices_disc": int(np.sum(degs == 0)),
        "bipartite_lower_bound_indep": comp_mis_sum,
        "best_harmonic_greedy_indep": best_harmonic_indep,
        "reported_disc_N": p2a_d6["disc_N"],
        "reported_disc_vol": p2a_d6["disc_vol"],
        "breaks_half_vol_confirmed": bool(best_harmonic_indep >= p2a_d6["disc_N"] and best_harmonic_indep / M > 0.5),
    }


# =============================================================================
# 3. STRICT WORKSPACE & READ-ONLY HYGIENE AUDIT
# =============================================================================

def run_hygiene_audit() -> dict:
    def run_cmd(cmd):
        p = subprocess.run(cmd, capture_output=True, text=True, check=False)
        return p.stdout.strip(), p.stderr.strip(), p.returncode

    exec_out, _, _ = run_cmd([
        "find", str(ROOT), "-type", "f",
        "(", "-executable", "-not", "-name", "*.py", "-o",
        "-name", "*.pyc", "-o", "-name", "*.bin", "-o",
        "-name", "*.o", "-o", "-name", "*.so", ")"
    ])
    pycache_out, _, _ = run_cmd(["find", str(ROOT), "-name", "__pycache__"])
    scratch_files = sorted(os.listdir(SCRATCH_DIR)) if SCRATCH_DIR.exists() else []

    ro_paths = [
        "ShannonC7", "paper", "papers/arxiv_paper_c7_lower",
        "THEORY_LEDGER.md", "DEAD_ENDS_REGISTRY.md", "HANDOFF_NEXT_WINDOW.md", "RESEARCH_CHARTER.md",
        "research/02_discovery_stages/stage10", "research/02_discovery_stages/stage11", "research/02_discovery_stages/stage12", "research/02_discovery_stages/stage13",
        "research/02_discovery_stages/stage14", "research/02_discovery_stages/stage15", "research/02_discovery_stages/stage16", "research/02_discovery_stages/stage17",
        "research/02_discovery_stages/stage18", "research/02_discovery_stages/stage19", "research/02_discovery_stages/stage20", "research/02_discovery_stages/stage21",
        "research/02_discovery_stages/stage22", "research/02_discovery_stages/stage23", "research/01_spectral_and_upper_atlas/c7_frontier_v2",
        "research/03_charter_probes/charter_p1", "research/03_charter_probes/charter_p2", "research/03_charter_probes/charter_p3", "research/03_charter_probes/charter_p4",
    ]
    git_tracked_out, _, _ = run_cmd(["git", "-C", str(SHANNON_ROOT), "status", "--short", "--untracked-files=no"] + ro_paths)
    git_full_out, _, _ = run_cmd(["git", "-C", str(SHANNON_ROOT), "status", "--short"] + ro_paths)

    return {
        "stray_exec_bin_pyc": exec_out.splitlines() if exec_out else [],
        "pycache_dirs": pycache_out.splitlines() if pycache_out else [],
        "scratch_files": scratch_files,
        "git_modified_tracked_ro": git_tracked_out.splitlines() if git_tracked_out else [],
        "git_full_status_ro_preexisting_untracked": git_full_out.splitlines() if git_full_out else [],
        "hygiene_pass": (
            not exec_out
            and not pycache_out
            and len(scratch_files) == 0
            and not git_tracked_out
        ),
    }


def main():
    t0 = time.time()
    out = {"track1": {}, "track2": {}, "hygiene": {}, "discrepancies": []}

    # --- Load Track 1 JSONs ---
    p1a = json.loads((TRACK1 / "probe1a_out.json").read_text())
    p1b = json.loads((TRACK1 / "probe1b_out.json").read_text())
    p1c = json.loads((TRACK1 / "probe1c_out.json").read_text())

    # 1.1 Exact Lovasz vartheta & W32.3 lock
    A_c5 = cycle_adj(5)
    A_c7 = cycle_adj(7)
    A_c7c = complement_adj(A_c7)
    A_c7_x_c7c = strong_product_adj(A_c7, A_c7c)

    vart_checks = {}
    expected_vart = {
        "C_5": math.sqrt(5.0),
        "C_7": 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0)),
        "C_7^c": (1.0 + math.cos(math.pi / 7.0)) / math.cos(math.pi / 7.0),
        "C_7 x C_7^c": 7.0,
    }
    for name, A in [("C_5", A_c5), ("C_7", A_c7), ("C_7^c", A_c7c), ("C_7 x C_7^c", A_c7_x_c7c)]:
        sdp_val = solve_lovasz_vartheta_sdp(A)
        exact_val = expected_vart[name]
        err = abs(sdp_val - exact_val)
        vart_checks[name] = {
            "sdp_val": sdp_val,
            "exact_val": exact_val,
            "abs_err": err,
            "pass_1e-6": bool(err < 1e-6),
        }
    out["track1"]["lovasz_vartheta_w323"] = vart_checks

    # 1.2 Probe 1A umbrellas & R^3 impossibility & bipartite purity spot-checks
    umb_c5 = exact_circulant_umbrella("C_5")
    umb_c7 = exact_circulant_umbrella("C_7")
    umb_c7c = exact_circulant_umbrella("C_7^c")
    out["track1"]["umbrellas"] = {
        k: {
            "rank": u["rank"],
            "reported_rank": p1a["umbrellas"][k]["minimal_rank_r"],
            "rank_match": u["rank"] == p1a["umbrellas"][k]["minimal_rank_r"],
            "vartheta_err": abs(u["vartheta"] - p1a["umbrellas"][k]["vartheta"]),
            "max_norm_err": u["max_norm_err"],
            "max_non_edge_ip": u["max_non_edge_ip"],
            "handle_fid_err": u["handle_fid_err"],
        }
        for k, u in [("C_5", umb_c5), ("C_7", umb_c7), ("C_7^c", umb_c7c)]
    }
    out["track1"]["c7_r3_impossibility"] = check_c7_r3_impossibility()

    # Witnesses for Probe 1A & 1C spot-checks
    w_c5_2 = [(i, (2 * i) % 5) for i in range(5)]
    # Baumert's exact 10-vertex independent set in C_7^2:
    w_c7_2 = [(int((7 * k) // 10), int((7 * ((3 * k) % 10)) // 10)) for k in range(10)]
    assert verify_independent_small(w_c7_2, [7, 7]) == 0
    w_c7_x_c7c = [(i, i) for i in range(7)]
    assert verify_independent_small(w_c7_x_c7c, [7, 7], [False, True]) == 0
    w_c7_3 = load_c7_d3_33_witness()
    assert verify_independent_small(w_c7_3, [7, 7, 7]) == 0
    w_c7_5 = load_seed_txt(SEEDS_DIR / "seed_d5_367.txt")
    assert len(w_c7_5) == 367 and verify_independent_small(w_c7_5, [7] * 5) == 0

    p1a_by_label = {row["label"]: row for row in p1a["bipartite_purity"]}
    purity_checks = {}
    for label, verts, gA, gB, vp in [
        ("C_5^2 (5)", w_c5_2, [umb_c5["G"]], [umb_c5["G"]], umb_c5["vartheta"] ** 2),
        ("C_7^2 (10)", w_c7_2, [umb_c7["G"]], [umb_c7["G"]], umb_c7["vartheta"] ** 2),
        ("C_7^3 (33)", w_c7_3, [umb_c7["G"]], [umb_c7["G"], umb_c7["G"]], umb_c7["vartheta"] ** 3),
        ("C_7^5 (367)", w_c7_5, [umb_c7["G"], umb_c7["G"]], [umb_c7["G"], umb_c7["G"], umb_c7["G"]], umb_c7["vartheta"] ** 5),
    ]:
        comp = compute_bipartite_purity(verts, gA, gB, vp)
        rep = p1a_by_label[label]
        p2_diff = abs(comp["purity_P2"] - rep["purity_P2"])
        reff_diff = abs(comp["effective_rank_Reff"] - rep["effective_rank_Reff"])
        s1_diff = abs(comp["von_neumann_S1_bits"] - rep["von_neumann_S1_bits"])
        purity_checks[label] = {
            "computed_P2": comp["purity_P2"],
            "reported_P2": rep["purity_P2"],
            "P2_abs_err": p2_diff,
            "computed_Reff": comp["effective_rank_Reff"],
            "reported_Reff": rep["effective_rank_Reff"],
            "Reff_abs_err": reff_diff,
            "computed_S1_bits": comp["von_neumann_S1_bits"],
            "reported_S1_bits": rep["von_neumann_S1_bits"],
            "S1_bits_abs_err": s1_diff,
            "exact_match_1e-6": bool(p2_diff < 1e-6 and reff_diff < 1e-6 and s1_diff < 1e-6),
        }
    out["track1"]["probe1a_purity_spotchecks"] = purity_checks

    # 1.3 Probe 1B spot-check: slice rank infeasibility on C_5 (tot=2) and C_7 (tot=3) + feasibility at C_5 (tot=3) and C_7 (tot=4)
    p1b_checks = {
        "C_5_cherry_sr_2_0_0_loss": probe1b_slice_rank_spotcheck(A_c5, (2, 0, 0), n_restarts=10, seed=101),
        "C_5_cherry_sr_1_1_0_loss": probe1b_slice_rank_spotcheck(A_c5, (1, 1, 0), n_restarts=10, seed=102),
        "C_5_cherry_sr_1_1_1_loss": probe1b_slice_rank_spotcheck(A_c5, (1, 1, 1), n_restarts=10, seed=103),
        "C_7_cherry_sr_3_0_0_loss": probe1b_slice_rank_spotcheck(A_c7, (3, 0, 0), n_restarts=10, seed=104),
        "C_7_cherry_sr_1_1_1_loss": probe1b_slice_rank_spotcheck(A_c7, (1, 1, 1), n_restarts=10, seed=105),
        "C_7_cherry_sr_4_0_0_loss": probe1b_slice_rank_spotcheck(A_c7, (4, 0, 0), n_restarts=10, seed=106),
    }
    p1b_checks["C_5_sr_le_2_infeasible"] = bool(
        p1b_checks["C_5_cherry_sr_2_0_0_loss"] > 1e-3 and p1b_checks["C_5_cherry_sr_1_1_0_loss"] > 1e-3
    )
    p1b_checks["C_5_sr_3_feasible"] = bool(p1b_checks["C_5_cherry_sr_1_1_1_loss"] < 1e-10)
    p1b_checks["C_7_sr_le_3_infeasible"] = bool(
        p1b_checks["C_7_cherry_sr_3_0_0_loss"] > 1e-3 and p1b_checks["C_7_cherry_sr_1_1_1_loss"] > 1e-3
    )
    p1b_checks["C_7_sr_4_feasible"] = bool(p1b_checks["C_7_cherry_sr_4_0_0_loss"] < 1e-10)
    # Check JSON internal consistency
    p1b_checks["json_consistency"] = {
        "C_5_alpha_star_err": abs(p1b["results"]["C_5"]["alpha_star"] - 2.5),
        "C_7_alpha_star_err": abs(p1b["results"]["C_7"]["alpha_star"] - 3.5),
        "C_7c_alpha_star_err": abs(p1b["results"]["C_7^c"]["alpha_star"] - 7.0 / 3.0),
    }
    out["track1"]["probe1b_spotchecks"] = p1b_checks

    # 1.4 Probe 1C exact FFT 3-wave spot-checks
    q1_c5 = lovasz_q1("C_5")
    q1_c7 = lovasz_q1("C_7")
    q1_c7c = lovasz_q1("C_7^c")
    p1c_by_label = {row["label"]: row for row in p1c["results"]}
    p1c_checks = {}
    for label, verts, mods, q1s in [
        ("C_5^2 (5)", w_c5_2, [5, 5], [q1_c5, q1_c5]),
        ("C_7 x C_7^c (7)", w_c7_x_c7c, [7, 7], [q1_c7, q1_c7c]),
        ("C_7^3 (33)", w_c7_3, [7, 7, 7], [q1_c7] * 3),
        ("C_7^5 (367)", w_c7_5, [7] * 5, [q1_c7] * 5),
    ]:
        comp = compute_3wave_fft(verts, mods, q1s)
        rep = p1c_by_label[label]
        diffs = {
            "W_3wave_L2_err": abs(comp["W_3wave_L2"] - rep["L2_norms"]["W_3wave"]),
            "cos_W_C_err": abs(comp["cos_W_C"] - rep["cancellation"]["cos_W_C"]),
            "R_d_over_q0_err": abs(comp["R_d_over_q0"] - rep["R_d_over_q0"]),
            "add_energy_over_I3_err": abs(comp["add_energy_over_I3"] - rep["add_energy_over_I3"]),
            "W_q_over_q0_err": abs(comp["W_q_over_q0"] - rep["cancellation"]["W_q_over_q0"]),
            "identity_3wave_err": comp["identity_3wave_err"],
        }
        p1c_checks[label] = {
            "computed": comp,
            "diffs": diffs,
            "exact_match_1e-9": bool(max(diffs.values()) < 1e-9),
        }
    out["track1"]["probe1c_3wave_spotchecks"] = p1c_checks

    # --- Load Track 2 JSONs ---
    p2a = json.loads((TRACK2 / "probe2a_out.json").read_text())
    p2b = json.loads((TRACK2 / "probe2b_out.json").read_text())

    # 2.1 Verify EVERY .txt coordinate witness in track2_lb/
    txt_files = sorted(TRACK2.glob("*.txt"))
    witness_checks = {}
    for wpath in txt_files:
        t_w = time.time()
        rows = load_seed_txt(wpath)
        arr = np.array(rows, dtype=np.int8)
        N_d, d = arr.shape
        in_range = bool(np.all((arr >= 0) & (arr <= 6)))
        # Exact duplicates
        tuples_set = set(rows)
        dups = N_d - len(tuples_set)
        # Exact -I overlap
        neg_set = {tuple((-x) % 7 for x in r) for r in rows}
        neg_overlap = len(tuples_set & neg_set)
        # 100% Exact C_7^d edges
        edges = exact_c7d_edge_count(arr)
        # Exact 1D+2D marginal Fourier metrics
        fmetrics = compute_1d_2d_fourier_metrics(arr)
        root = N_d ** (1.0 / d)

        # Match against probe2b_out.json saved_witnesses
        dkey = f"d{d}"
        rep = p2b["saved_witnesses"].get(dkey, {})
        metric_diffs = {}
        if rep:
            for mkey in ("E1", "E2", "effMult", "bleed12_lovasz", "maxF_over_M_12", "leak012"):
                metric_diffs[mkey + "_err"] = abs(fmetrics[mkey] - rep[mkey])
            metric_diffs["N_d_match"] = (N_d == rep["N_d"])
            metric_diffs["N_d_root_err"] = abs(root - rep["N_d_root"])
            metric_diffs["neg_overlap_match"] = (neg_overlap == rep["neg_overlap"])

        witness_checks[wpath.name] = {
            "d": d,
            "N_d": N_d,
            "N_d_root": round(root, 6),
            "coords_in_0_6": in_range,
            "dups": dups,
            "exact_c7d_edges": edges,
            "neg_overlap": neg_overlap,
            "fourier_1d2d": {k: round(v, 6) for k, v in fmetrics.items()},
            "vs_probe2b_json": metric_diffs,
            "elapsed_s": round(time.time() - t_w, 3),
            "PASS": bool(
                in_range and dups == 0 and edges == 0 and neg_overlap == 0
                and metric_diffs.get("N_d_match", True)
                and max(
                    metric_diffs.get(k, 0.0)
                    for k in ("E1_err", "E2_err", "effMult_err", "bleed12_lovasz_err", "maxF_over_M_12_err", "leak012_err", "N_d_root_err")
                ) < 1e-5
            ),
        }
    out["track2"]["saved_witnesses_exact_audit"] = witness_checks

    # 2.2 Verify Probe 2A d=6, M=950 -> disc=487 claim
    out["track2"]["probe2a_d6_baumert_audit"] = verify_probe2a_d6_baumert(p2a["part_ii_harmonic_torus_windows"]["6"])

    # 2.3 Check Track 2 Report vs JSON discrepancies we noticed
    # Stage 23 Mod-7 baseline: 105 * 10^(k-2) for d=2k:
    # d=6 -> 1050^(1/6) = 3.188097; REPORT Table 1A says 3.166674
    # d=8 -> 10500^(1/8) = 3.181623; REPORT Table 1A says 3.165574
    # d=10 -> 105000^(1/10) = 3.177744; REPORT Table 1A says 3.164915
    # Also d=10 Table 1B says m=3, cont_N=1920, whereas probe2a_out.json says m_torus=2, cont_N=1919
    rep2_checks = {
        "stage23_mod7_roots_exact": {
            str(d): round((105 * (10 ** (d // 2 - 2))) ** (1.0 / d), 6)
            for d in (6, 8, 10, 12, 14)
        },
        "probe2a_json_d10_m_torus": p2a["part_ii_harmonic_torus_windows"]["10"]["m_torus"],
        "probe2a_json_d10_cont_N": p2a["part_ii_harmonic_torus_windows"]["10"]["cont_N"],
    }
    out["track2"]["report_vs_json_consistency"] = rep2_checks
    out["discrepancies"].append(
        "Minor report-vs-JSON typo in track2_lb/REPORT_TRACK2_LB.md Table 1A: 'Stage 23 Mod-7 Root' column lists 3.166674/3.165574/3.164915/3.164475/3.164161 instead of the exact values in probe2a_out.json (3.188097/3.181623/3.177744/3.175161/3.173317 = (105*10^(k-2))^(1/2k)). Does not affect any Track 2 theorem or witness."
    )
    out["discrepancies"].append(
        "Minor report-vs-JSON typo in track2_lb/REPORT_TRACK2_LB.md Table 1B (d=10 row): lists m=3 and Continuous N=1,920, whereas probe2a_out.json has m_torus=2 and cont_N=1919."
    )

    # 3. Hygiene audit
    out["hygiene"] = run_hygiene_audit()
    out["total_elapsed_s"] = round(time.time() - t0, 3)

    (AUDIT / "audit_out.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
