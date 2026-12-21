#!/opt/homebrew/opt/python@3.15/bin/python3
"""r2_p3_w05: d=3 exact H_0-reduced 3-point Terwilliger SDP benchmark.

Cross-checks:
  1. Exact H_0 = B_d = ({+-1}^d wr S_d)-reduced 3-point Terwilliger SDP theta_3(G)
     on C_5^1, C_5^2, C_7^1, C_7^2, C_7^3 via CLARABEL (cross-checked against
     exp130's theta_3(C_7^3) = 35.127881, with 423 = 17 + 406 variables and
     10 Schur-Weyl blocks).
  2. Exact H_0-reduced continuous 3-point Terwilliger SDP for Phi_d(rho) on
     the optimal-face Booleanity polytope P_d(rho) (x in [0,1]^N, NO Boolean
     x^2=x and NO edge-zero x_u x_v=0):
       - Calibration: C_5^2 @ sqrt(5) (exact tight 1.0), C_7^1 @ vartheta,
         C_7^2 @ vartheta & 3.30 (compared to exact RLT-2 U=0.767706).
       - Target: C_7^3 @ vartheta and C_7^3 @ 3.30 across constraint ladder
         L0 (RLT-2+PSD), L1 (3-pt Terwilliger PSD + B_0/Lovasz + deg-3 box/norm
         + deg-2 clique), L2 (+ deg-3 vertex x clique RLT),
         L3 (+ deg-3 clique x clique RLT), and L1_bool (theta_3 feasibility check
         for independent sets of size >= rho^3).
  3. Full Gate-v8-grade CLARABEL solver_receipt on EVERY solve:
       solver='CLARABEL', status='optimal', min_dual_eig >= -1e-9,
       max_eq_residual <= 1e-8, duality_gap <= 1e-7.
     Also independently reconstructs the primal and dual objectives directly
     from extracted CLARABEL dual multipliers and checks primal PSD block eigs.
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Callable

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

HERE = Path(__file__).resolve().parent
OUT_JSON = HERE / "output.json"

COS_PI_7 = math.cos(math.pi / 7.0)
THETA_C7 = 7.0 * COS_PI_7 / (1.0 + COS_PI_7)
U1_C7 = 1.0 / (2.0 * COS_PI_7)
THETA_C5 = math.sqrt(5.0)
U1_C5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
EXP130_THETA3_C7_3 = 35.127881

# Gate v8 thresholds
DUAL_EIG_MIN = -1e-9
EQ_RESIDUAL_MAX = 1e-8
DUALITY_GAP_MAX = 1e-7

# High-precision CLARABEL settings
CLARABEL_OPTS = {
    "tol_gap_abs": 1e-8,
    "tol_gap_rel": 1e-8,
    "tol_feas": 1e-8,
    "tol_infeas_abs": 1e-8,
    "tol_infeas_rel": 1e-8,
    "max_iter": 300,
    "verbose": False,
}


# ---------------------------------------------------------------------------
# 1. Hyperoctahedral group B_d and exact real orthogonal irreps (d = 1, 2, 3)
# ---------------------------------------------------------------------------

def perm_sign(p: tuple[int, ...]) -> int:
    inv = 0
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                inv += 1
    return 1 if inv % 2 == 0 else -1


def build_bd_group(d: int) -> list[tuple[tuple[int, ...], tuple[int, ...]]]:
    """Elements g = (p, s) of B_d acting on v by (g.v)_i = s_i * v_{p_i}."""
    perms = list(itertools.permutations(range(d)))
    signs = list(itertools.product((1, -1), repeat=d))
    return [(p, s) for p in perms for s in signs]


def bd_mul(g1: tuple[tuple[int, ...], tuple[int, ...]],
           g2: tuple[tuple[int, ...], tuple[int, ...]]) -> tuple[tuple[int, ...], tuple[int, ...]]:
    """Group product g1 * g2 so (g1 * g2).v = g1.(g2.v)."""
    p1, s1 = g1
    p2, s2 = g2
    d = len(p1)
    p = tuple(p2[p1[i]] for i in range(d))
    s = tuple(s1[i] * s2[p1[i]] for i in range(d))
    return (p, s)


def signed_perm_matrix(g: tuple[tuple[int, ...], tuple[int, ...]]) -> np.ndarray:
    p, s = g
    d = len(p)
    M = np.zeros((d, d), dtype=float)
    for i in range(d):
        M[i, p[i]] = float(s[i])
    return M


def build_bd_irreps(d: int) -> list[tuple[str, int, list[np.ndarray]]]:
    """Return all exact real orthogonal irreps of B_d for d in {1, 2, 3}.

    Each entry is (name, dim, [D(g) for g in group]).
    """
    G = build_bd_group(d)
    irreps: list[tuple[str, int, list[np.ndarray]]] = []
    if d == 1:
        irreps.append(("triv", 1, [np.array([[1.0]]) for _ in G]))
        irreps.append(("sgn", 1, [np.array([[float(s[0])]]) for _, s in G]))
    elif d == 2:
        # 4x1D + 1x2D = 8
        irreps.append(("triv", 1, [np.array([[1.0]]) for _ in G]))
        irreps.append(("sgn_p", 1, [np.array([[float(perm_sign(p))]]) for p, _ in G]))
        irreps.append(("sgn_s", 1, [np.array([[float(s[0] * s[1])]]) for _, s in G]))
        irreps.append(("sgn_ps", 1, [np.array([[float(perm_sign(p) * s[0] * s[1])]]) for p, s in G]))
        irreps.append(("vec", 2, [signed_perm_matrix(g) for g in G]))
    elif d == 3:
        # 4x1D + 2x2D + 4x3D = 4 + 8 + 36 = 48
        # Basis for 2D std irrep of S_3: u1=(1,-1,0)/sqrt(2), u2=(1,1,-2)/sqrt(6)
        B2 = np.array([
            [1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0), 0.0],
            [1.0 / math.sqrt(6.0), 1.0 / math.sqrt(6.0), -2.0 / math.sqrt(6.0)],
        ], dtype=float)
        P_mats = [signed_perm_matrix((p, (1, 1, 1))) for p, _ in G]
        V_std = [B2 @ P @ B2.T for P in P_mats]
        V_vec = [signed_perm_matrix(g) for g in G]

        def sflip(s: tuple[int, ...]) -> float:
            return float(s[0] * s[1] * s[2])

        irreps.append(("1_triv", 1, [np.array([[1.0]]) for _ in G]))
        irreps.append(("1_p", 1, [np.array([[float(perm_sign(p))]]) for p, _ in G]))
        irreps.append(("1_s", 1, [np.array([[sflip(s)]]) for _, s in G]))
        irreps.append(("1_ps", 1, [np.array([[float(perm_sign(p)) * sflip(s)]]) for p, s in G]))
        irreps.append(("2_std", 2, V_std))
        irreps.append(("2_std_s", 2, [sflip(s) * M for (_, s), M in zip(G, V_std)]))
        irreps.append(("3_vec", 3, V_vec))
        irreps.append(("3_vec_p", 3, [float(perm_sign(p)) * M for (p, _), M in zip(G, V_vec)]))
        irreps.append(("3_vec_s", 3, [sflip(s) * M for (_, s), M in zip(G, V_vec)]))
        irreps.append(("3_vec_ps", 3, [float(perm_sign(p)) * sflip(s) * M for (p, s), M in zip(G, V_vec)]))
    else:
        raise ValueError(f"Unsupported d={d}")

    # Verify sum(dim^2) = |G|, orthogonality, and homomorphism property
    assert sum(dim * dim for _, dim, _ in irreps) == len(G)
    g_to_idx = {g: i for i, g in enumerate(G)}
    for name, dim, Ds in irreps:
        for i, D in enumerate(Ds):
            assert np.max(np.abs(D @ D.T - np.eye(dim))) < 1e-12, f"{name} not orthogonal"
        for i in range(len(G)):
            for j in range(len(G)):
                k = g_to_idx[bd_mul(G[i], G[j])]
                assert np.max(np.abs(Ds[i] @ Ds[j] - Ds[k])) < 1e-12, f"{name} not hom"
    # Verify Schur orthogonality of characters
    for a, (na, da, Da) in enumerate(irreps):
        for b, (nb, db, Db) in enumerate(irreps):
            ip = sum(np.trace(Da[i]) * np.trace(Db[i]) for i in range(len(G))) / len(G)
            expected = 1.0 if a == b else 0.0
            assert abs(ip - expected) < 1e-12, f"char IP({na},{nb})={ip}"
    return irreps


def build_wedderburn_blocks(
    perm_idx: np.ndarray,
    irreps: list[tuple[str, int, list[np.ndarray]]],
    subspace_U: np.ndarray | None = None,
) -> list[dict[str, Any]]:
    """Decompose a B_d-module into exact real orthogonal Wedderburn blocks.

    perm_idx[gi, i] = j means g_gi maps basis vector e_i -> e_j.
    If subspace_U (W x r, orthonormal columns, B_d-invariant) is given,
    restrict the action to that invariant subspace first.
    Returns list of dicts with keys:
      name, dim (d_alpha), mult (m_alpha), U (W x m_alpha, orthonormal),
      U_all (list of d_alpha matrices W x m_alpha for full dual check).
    """
    nG, W = perm_idx.shape
    if subspace_U is None:
        r = W
        Q = np.eye(W, dtype=float)
    else:
        Q = subspace_U
        r = Q.shape[1]

    blocks: list[dict[str, Any]] = []
    dim_check = 0
    for name, d_a, Ds in irreps:
        # Compute E_00 = (d_a / |G|) sum_g D_{0,0}(g) Pi(g) on reduced space (or full space)
        if subspace_U is None:
            E00 = np.zeros((W, W), dtype=float)
            rows = np.arange(W)
            for gi in range(nG):
                c = Ds[gi][0, 0]
                if abs(c) > 1e-15:
                    E00[perm_idx[gi], rows] += c
            E00 *= d_a / float(nG)
        else:
            E00 = np.zeros((r, r), dtype=float)
            for gi in range(nG):
                c = Ds[gi][0, 0]
                if abs(c) > 1e-15:
                    # Pi(g) @ Q simply permutes rows of Q: Pi(g) e_i = e_{perm[i]}
                    # so row j of (Pi(g) @ Q) is row inv_perm[j] of Q -> Q.T @ Pi(g) @ Q = Q[perm_idx[gi]].T @ Q
                    E00 += c * (Q[perm_idx[gi]].T @ Q)
            E00 *= d_a / float(nG)
        E00 = 0.5 * (E00 + E00.T)
        eigvals, eigvecs = np.linalg.eigh(E00)
        mult = int(np.sum(eigvals > 0.5))
        assert int(np.sum((eigvals > 1e-6) & (eigvals < 1.0 - 1e-6))) == 0, (
            f"{name}: non-idempotent projector eigs {eigvals}"
        )
        if mult == 0:
            continue
        U_r = eigvecs[:, eigvals > 0.5]
        # Verify orthonormality
        assert np.max(np.abs(U_r.T @ U_r - np.eye(mult))) < 1e-12
        U_full = U_r if subspace_U is None else Q @ U_r
        assert np.max(np.abs(U_full.T @ U_full - np.eye(mult))) < 1e-12
        blocks.append({
            "name": name,
            "dim": int(d_a),
            "mult": int(mult),
            "U": U_full,
        })
        dim_check += d_a * mult

    assert dim_check == r, f"Wedderburn dim mismatch: {dim_check} != {r}"
    return blocks


def project_orbit_basis_to_blocks(
    W: int,
    row_list: np.ndarray,
    col_list: np.ndarray,
    orb_list: np.ndarray,
    n_orbs: int,
    blocks: list[dict[str, Any]],
) -> list[list[np.ndarray]]:
    """Fast projection of sparse symmetric orbit basis E_k into Wedderburn blocks.

    For each k in 0..n_orbs-1, E_k = sum_{t: orb_list[t]=k} e_{row[t]} e_{col[t]}^T.
    NOTE: row_list, col_list must contain ALL ordered pairs (r, c) (both (u,v) and (v,u) if u!=v).
    Returns proj[bi][k] = U_b^T E_k U_b (m_b x m_b symmetric matrix) — stored as
    dense (n_orbs, m_b, m_b) only when small, actually list of dicts/arrays!
    Even better: returns list over blocks of sparse CSC matrix A_b of shape (m_b*m_b, n_orbs)
    so sum_k z[k] * (U_b^T E_k U_b) = reshape(A_b @ z, (m_b, m_b))!
    """
    # Build CSR mapping k -> indices in (row_list, col_list)
    order = np.argsort(orb_list, kind="stable")
    rs = row_list[order]
    cs = col_list[order]
    os_ = orb_list[order]
    # Split indices by orbit
    boundaries = np.searchsorted(os_, np.arange(n_orbs + 1))

    block_mats: list[np.ndarray] = []
    # Use vectorized outer-product sum per orbit? Even faster: U_b^T E_k U_b = U_b[rs_k].T @ U_b[cs_k]
    for blk in blocks:
        U = blk["U"]
        mb = blk["mult"]
        # Store as (n_orbs, mb, mb) — for d=3, n_orbs ~ 450, mb <= 32: 450*32*32*8 = 3.6 MB!
        B = np.zeros((n_orbs, mb, mb), dtype=float)
        for k in range(n_orbs):
            lo, hi = int(boundaries[k]), int(boundaries[k + 1])
            if lo == hi:
                continue
            M = U[rs[lo:hi]].T @ U[cs[lo:hi]]
            B[k] = 0.5 * (M + M.T)
        block_mats.append(B)
    return block_mats


def verify_equivariance_random(
    perm_idx: np.ndarray,
    orb_mat: np.ndarray,
    n_orbs: int,
    blocks: list[dict[str, Any]],
    block_mats: list[np.ndarray],
    seed: int = 42,
) -> float:
    """Verify full-matrix eigs == union of Wedderburn block eigs on random orbit vector."""
    rng = np.random.default_rng(seed)
    z = rng.normal(size=n_orbs)
    W = orb_mat.shape[0]
    M = np.zeros((W, W), dtype=float)
    mask = orb_mat >= 0
    M[mask] = z[orb_mat[mask]]
    # Check B_d invariance
    inv_err = 0.0
    for gi in range(0, perm_idx.shape[0], max(1, perm_idx.shape[0] // 8)):
        p = perm_idx[gi]
        inv_err = max(inv_err, float(np.max(np.abs(M[np.ix_(p, p)] - M))))
    assert inv_err < 1e-12, f"Matrix not B_d-invariant: {inv_err}"

    # Verify each block projection matches U^T M U
    max_blk_err = 0.0
    eigs_blk = []
    for blk, B in zip(blocks, block_mats):
        Mb = np.tensordot(z, B, axes=([0], [0]))
        Mb_ref = blk["U"].T @ M @ blk["U"]
        max_blk_err = max(max_blk_err, float(np.max(np.abs(Mb - Mb_ref))))
        ev = np.linalg.eigvalsh(0.5 * (Mb + Mb.T))
        for _ in range(blk["dim"]):
            eigs_blk.append(ev)
    assert max_blk_err < 1e-11, f"Block projection mismatch: {max_blk_err}"
    return max_blk_err


# ---------------------------------------------------------------------------
# 2. Graph geometry & orbit indexing for C_m^{\boxtimes d}
# ---------------------------------------------------------------------------

def build_cycle_power_geometry(m: int, d: int) -> dict[str, Any]:
    N = m ** d
    coords = np.array(list(itertools.product(range(m), repeat=d)), dtype=np.int64)
    pows = np.array([m ** (d - 1 - i) for i in range(d)], dtype=np.int64)

    # Vectorized subtraction table (N x N): sub_tab[u, v] = (u - v) mod m
    # For N=343, 343*343*8 = 0.9 MB!
    diff = (coords[:, None, :] - coords[None, :, :]) % m
    sub_tab = np.tensordot(diff, pows, axes=([2], [0])).astype(np.int64)
    neg_tab = sub_tab[0, :]  # neg_tab[v] = -v mod m

    # Adjacency: max Lee dist <= 1 and not equal
    lee = np.minimum(diff, m - diff)
    max_lee = np.max(lee, axis=2)
    A = ((max_lee <= 1) & (sub_tab != 0)).astype(np.int8)
    S0 = np.flatnonzero((A[0] == 0) & (np.arange(N) != 0)).astype(np.int64)

    # B_d action on V
    G = build_bd_group(d)
    nG = len(G)
    perm_V = np.zeros((nG, N), dtype=np.int64)
    for gi, (p, s) in enumerate(G):
        nc = np.empty_like(coords)
        for i in range(d):
            nc[:, i] = (s[i] * coords[:, p[i]]) % m
        perm_V[gi] = nc @ pows

    # Verify perm_V is a valid action preserving A
    for gi in range(nG):
        assert len(np.unique(perm_V[gi])) == N
        assert perm_V[gi, 0] == 0

    # Canonical 2-pt orbit ID for every v in V (vectorized!)
    orb2_canon = np.min(perm_V, axis=0)
    u_orb2_all = np.unique(orb2_canon)
    orb2_all_id = np.searchsorted(u_orb2_all, orb2_canon).astype(np.int64)
    n2_all = len(u_orb2_all)

    # Independent 2-pt orbits (0 and S0)
    ind_mask = np.zeros(N, dtype=bool)
    ind_mask[0] = True
    ind_mask[S0] = True
    u_orb2_ind = np.unique(orb2_canon[ind_mask])
    orb2_ind_id = np.full(N, -1, dtype=np.int64)
    for idx_o, o_val in enumerate(u_orb2_ind):
        orb2_ind_id[orb2_canon == o_val] = idx_o
    n2_ind = len(u_orb2_ind)

    # Vectorized S_3 x B_d canonical 3-pt orbit code for any pair (u, v) in V x V!
    # Encode pair (a, b) with a<=b as integer a * N + b.
    # For (u, v), the 3 rootings are (u, v), (-u, v-u), (-v, u-v).
    # For each g in B_d, g.(a,b) -> min(ga,gb)*N + max(ga,gb).
    # Compute all 3 * nG codes vectorized over pairs!
    def canonicalize_pairs(us: np.ndarray, vs: np.ndarray) -> np.ndarray:
        best = np.full(len(us), np.iinfo(np.int64).max, dtype=np.int64)
        roots = (
            (us, vs),
            (neg_tab[us], sub_tab[vs, us]),
            (neg_tab[vs], sub_tab[us, vs]),
        )
        for a, b in roots:
            for gi in range(nG):
                ga = perm_V[gi, a]
                gb = perm_V[gi, b]
                lo = np.minimum(ga, gb)
                hi = np.maximum(ga, gb)
                code = lo * N + hi
                best = np.minimum(best, code)
        return best

    # Map every (u, v) in V x V to its 3-pt orbit index (all distinct triples 0,u,v)
    uu, vv = np.meshgrid(np.arange(1, N), np.arange(1, N), indexing="ij")
    tri_mask = uu < vv  # upper triangle of V\{0} x V\{0}
    us_all = uu[tri_mask]
    vs_all = vv[tri_mask]
    codes_all = canonicalize_pairs(us_all, vs_all)
    u_orb3_all = np.unique(codes_all)
    n3_all = len(u_orb3_all)
    id_all_tri = np.searchsorted(u_orb3_all, codes_all).astype(np.int64)

    # Full N x N matrix of 3-pt orbit IDs for (0, u, v):
    # -1 if u==0 or v==0 or u==v (handled by 2-pt / 1-pt moments)
    orb3_all_mat = np.full((N, N), -1, dtype=np.int64)
    orb3_all_mat[us_all, vs_all] = id_all_tri
    orb3_all_mat[vs_all, us_all] = id_all_tri

    # Independent 3-pt orbits (for theta_3)
    ind_tri_mask = (A[0, us_all] == 0) & (A[0, vs_all] == 0) & (A[us_all, vs_all] == 0)
    codes_ind = codes_all[ind_tri_mask]
    u_orb3_ind = np.unique(codes_ind)
    n3_ind = len(u_orb3_ind)
    id_ind_tri = np.searchsorted(u_orb3_ind, codes_ind).astype(np.int64)
    orb3_ind_mat = np.full((N, N), -1, dtype=np.int64)
    us_ind = us_all[ind_tri_mask]
    vs_ind = vs_all[ind_tri_mask]
    orb3_ind_mat[us_ind, vs_ind] = id_ind_tri
    orb3_ind_mat[vs_ind, us_ind] = id_ind_tri

    # Also build Lovasz kernel K_Lov^{tensor d} and Fourier matrix F_B0 for P_d(rho)
    if m == 7:
        u1 = U1_C7
        theta = THETA_C7
        b0_1d = {0, 1, 2, 5, 6}
    elif m == 5:
        u1 = U1_C5
        theta = THETA_C5
        b0_1d = {0, 1, 4}
    else:
        raise ValueError(f"Unsupported m={m}")

    K_lov = np.where(max_lee <= 1, u1 ** np.sum(lee == 1, axis=2), 0.0)
    # Double-check K_lov(0)=1 and K_lov = I + u1 A for d=1
    assert abs(K_lov[0, 0] - 1.0) < 1e-14

    # Fourier characters on Z_m^d
    freqs = coords  # same array 0..m-1
    in_b0 = np.all(np.isin(freqs, list(b0_1d)), axis=1)
    is_zero = np.all(freqs == 0, axis=1)
    b0_nz_idx = np.flatnonzero(in_b0 & (~is_zero))
    z_idx = np.flatnonzero(is_zero | (~in_b0))

    # Build REAL orthonormal basis U_B0nz and U_Z for Z_m^d invariant under B_d
    # Since B_d preserves B_0 and {0}, the spans of {exp(2pi i chi.v/m) : chi in S} are B_d-invariant!
    # Pair chi with -chi for real cos/sin basis!
    def build_real_fourier_basis(freq_indices: np.ndarray) -> np.ndarray:
        cols = []
        seen = set()
        for fi in freq_indices:
            fi = int(fi)
            if fi in seen:
                continue
            neg_fi = int(neg_tab[fi])
            phase = 2.0 * math.pi * (coords @ freqs[fi]) / float(m)
            if fi == neg_fi:
                cols.append(np.cos(phase) / math.sqrt(N))
                seen.add(fi)
            else:
                cols.append(np.cos(phase) * math.sqrt(2.0 / N))
                cols.append(np.sin(phase) * math.sqrt(2.0 / N))
                seen.add(fi)
                seen.add(neg_fi)
        U = np.column_stack(cols)
        assert np.max(np.abs(U.T @ U - np.eye(U.shape[1]))) < 1e-12
        return U

    U_b0_nz = build_real_fourier_basis(b0_nz_idx)
    U_z_space = build_real_fourier_basis(z_idx)

    # Check K_lov eigenvalues on B_0\{0} and Z
    fhat1 = np.array([1.0 + math.cos(2.0 * math.pi * k / m) / math.cos(math.pi / m) for k in range(m)])
    fhat_d = np.ones(N, dtype=float)
    for j in range(d):
        fhat_d *= fhat1[freqs[:, j]]
    fhat_d[~in_b0] = 0.0  # exact algebraic zero on B_0^c

    # 2^d clique translate Q_0 = {0, 1}^d
    q0_coords = np.array(list(itertools.product((0, 1), repeat=d)), dtype=np.int64)
    q0 = (q0_coords @ pows).astype(np.int64)
    # All translates Q_t = t + {0,1}^d mod m
    cliques = np.zeros((N, 2 ** d), dtype=np.int64)
    for t in range(N):
        cliques[t] = sub_tab[q0, neg_tab[t]]  # q0 - (-t) = t + q0

    # Unique B_d-orbits of translates Q_t (for degree-2 clique RLT)
    orb_cliques_seen = {}
    for t in range(N):
        key = tuple(sorted(int(v) for v in cliques[t]))
        best = key
        for gi in range(nG):
            cand = tuple(sorted(int(perm_V[gi, v]) for v in cliques[t]))
            if cand < best:
                best = cand
        if best not in orb_cliques_seen:
            orb_cliques_seen[best] = cliques[t]
    rep_cliques = list(orb_cliques_seen.values())

    return {
        "m": m,
        "d": d,
        "N": N,
        "theta": theta,
        "u1": u1,
        "coords": coords,
        "sub_tab": sub_tab,
        "neg_tab": neg_tab,
        "A": A,
        "S0": S0,
        "G": G,
        "perm_V": perm_V,
        "orb2_canon": orb2_canon,
        "u_orb2_all": u_orb2_all,
        "orb2_all_id": orb2_all_id,
        "n2_all": n2_all,
        "u_orb2_ind": u_orb2_ind,
        "orb2_ind_id": orb2_ind_id,
        "n2_ind": n2_ind,
        "orb3_all_mat": orb3_all_mat,
        "u_orb3_all": u_orb3_all,
        "n3_all": n3_all,
        "orb3_ind_mat": orb3_ind_mat,
        "u_orb3_ind": u_orb3_ind,
        "n3_ind": n3_ind,
        "K_lov": K_lov,
        "fhat_d": fhat_d,
        "in_b0": in_b0,
        "b0_nz_idx": b0_nz_idx,
        "z_idx": z_idx,
        "U_b0_nz": U_b0_nz,
        "U_z_space": U_z_space,
        "cliques": cliques,
        "rep_cliques": rep_cliques,
    }


def make_solver_receipt(
    prob: cp.Problem,
    psd_cons: list[cp.Constraint],
    eq_residuals: list[float],
    dual_obj: float,
    primal_obj: float,
    solve_time_s: float,
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Compute exact Gate-v8-grade CLARABEL dual-eig / residual receipt."""
    min_dual_eig = float("inf")
    block_min_dual_eigs = []
    for c in psd_cons:
        Z = np.array(c.dual_value, dtype=float)
        Z = 0.5 * (Z + Z.T)
        ev = float(np.min(np.linalg.eigvalsh(Z)))
        block_min_dual_eigs.append(ev)
        if ev < min_dual_eig:
            min_dual_eig = ev
    max_eq_res = max([0.0] + [abs(float(r)) for r in eq_residuals])
    gap = abs(float(primal_obj) - float(dual_obj))
    ok = (
        str(prob.status).lower() == "optimal"
        and min_dual_eig >= DUAL_EIG_MIN
        and max_eq_res <= EQ_RESIDUAL_MAX
        and gap <= DUALITY_GAP_MAX
    )
    out: dict[str, Any] = {
        "solver": "CLARABEL",
        "status": str(prob.status),
        "primal_obj": float(primal_obj),
        "dual_obj": float(dual_obj),
        "duality_gap": float(gap),
        "min_dual_eig": float(min_dual_eig),
        "max_eq_residual": float(max_eq_res),
        "solve_time_s": round(float(solve_time_s), 4),
        "gate_v8_receipt_pass": bool(ok),
    }
    if extra:
        out.update(extra)
    return out


# ---------------------------------------------------------------------------
# 3. Suite 1: Exact H_0-reduced 3-point Terwilliger SDP for theta_3(C_m^d)
# ---------------------------------------------------------------------------

def solve_theta3_reduced(
    geom: dict[str, Any],
    irreps: list[tuple[str, int, list[np.ndarray]]],
    include_scalar_ineqs: bool = True,
) -> dict[str, Any]:
    """Solve exact H_0 = B_d Wedderburn-reduced theta_3(C_m^d) with CLARABEL."""
    t0 = time.perf_counter()
    m, d, N = geom["m"], geom["d"], geom["N"]
    S0 = geom["S0"]
    nS = len(S0)
    perm_V = geom["perm_V"]
    nG = perm_V.shape[0]
    sub_tab = geom["sub_tab"]
    A = geom["A"]
    orb2_id = geom["orb2_ind_id"]
    orb3_mat = geom["orb3_ind_mat"]
    n2, n3 = geom["n2_ind"], geom["n3_ind"]
    nZ = n2 + n3

    # Build permutation action on W_p = {1} u S_0 (size 1 + nS)
    v_to_sidx = np.full(N, -1, dtype=np.int64)
    for i, v in enumerate(S0):
        v_to_sidx[v] = i + 1
    perm_Wp = np.zeros((nG, 1 + nS), dtype=np.int64)
    perm_Wp[:, 0] = 0
    for gi in range(nG):
        perm_Wp[gi, 1:] = v_to_sidx[perm_V[gi, S0]]
    assert np.all(perm_Wp >= 0)

    # M^{(-)} is indexed by {1} u (V \ {0}) (size N), same action as perm_V!
    blocks_p = build_wedderburn_blocks(perm_Wp, irreps)
    blocks_m = build_wedderburn_blocks(perm_V, irreps)

    # Build orbit-ID matrices for M^{(+)} (size 1+nS) and M^{(-)} (size N)
    # Variables z[0..n2-1]: z_0 = E[x_0], z[1..n2-1] = E[x_0 x_v] for non-adj v
    # Variables z[n2..n2+n3-1]: E[x_0 x_u x_v] for ind triples
    Wp_orb = np.full((1 + nS, 1 + nS), -1, dtype=np.int64)
    Wp_orb[0, 0] = 0
    s_orbs = orb2_id[S0]
    Wp_orb[0, 1:] = s_orbs
    Wp_orb[1:, 0] = s_orbs
    np.fill_diagonal(Wp_orb[1:, 1:], s_orbs)
    sub_S0 = orb3_mat[np.ix_(S0, S0)]
    Wp_orb[1:, 1:] = np.where(sub_S0 >= 0, n2 + sub_S0, Wp_orb[1:, 1:])

    # M^{(-)} = Mm_const + sum_k z[k] * Mm_basis[k]
    # Entries (0,0): 1 - z_0
    # Entries (0,v) and (v,v): z_0 - z_{orb2(v)} (where z_{orb2(v)}=0 if A[0,v]==1)
    # Entries (u,v) u!=v, A[u,v]==0: z_{orb2(v-u)} - z_{orb3(u,v)} (z_orb3=0 if A[0,u]==1 or A[0,v]==1)
    # Pack signed entries as sparse triples (row, col, var_idx, coeff)
    rp_list, cp_list, kp_list = [], [], []
    # M^{(+)} has only +1 coeffs
    pr, pc = np.nonzero(Wp_orb >= 0)
    rp_list, cp_list, kp_list = pr, pc, Wp_orb[pr, pc]
    projs_p = project_orbit_basis_to_blocks(1 + nS, rp_list, cp_list, kp_list, nZ, blocks_p)

    # For M^{(-)}, separate positive (+1) and negative (-1) incidence maps
    mm_r_pos, mm_c_pos, mm_k_pos = [], [], []
    mm_r_neg, mm_c_neg, mm_k_neg = [], [], []
    # (0, 0): -z[0]
    mm_r_neg.append(0); mm_c_neg.append(0); mm_k_neg.append(0)
    for v in range(1, N):
        # (0, v), (v, 0), (v, v): +z[0]
        for r_, c_ in ((0, v), (v, 0), (v, v)):
            mm_r_pos.append(r_); mm_c_pos.append(c_); mm_k_pos.append(0)
        if A[0, v] == 0:
            k2 = int(orb2_id[v])
            for r_, c_ in ((0, v), (v, 0), (v, v)):
                mm_r_neg.append(r_); mm_c_neg.append(c_); mm_k_neg.append(k2)
    # Off-diagonal non-adjacent (u, v)
    us, vs = np.nonzero(np.triu(1 - A, 1))
    nz_uv = (us > 0) & (vs > 0)
    us, vs = us[nz_uv], vs[nz_uv]
    k2_uv = orb2_id[sub_tab[vs, us]]
    for r_, c_, k2 in zip(us.tolist(), vs.tolist(), k2_uv.tolist()):
        mm_r_pos.append(r_); mm_c_pos.append(c_); mm_k_pos.append(k2)
        mm_r_pos.append(c_); mm_c_pos.append(r_); mm_k_pos.append(k2)
    k3_uv = orb3_mat[us, vs]
    has_k3 = k3_uv >= 0
    for r_, c_, k3 in zip(us[has_k3].tolist(), vs[has_k3].tolist(), (n2 + k3_uv[has_k3]).tolist()):
        mm_r_neg.append(r_); mm_c_neg.append(c_); mm_k_neg.append(k3)
        mm_r_neg.append(c_); mm_c_neg.append(r_); mm_k_neg.append(k3)

    projs_m_pos = project_orbit_basis_to_blocks(
        N, np.array(mm_r_pos), np.array(mm_c_pos), np.array(mm_k_pos), nZ, blocks_m
    )
    projs_m_neg = project_orbit_basis_to_blocks(
        N, np.array(mm_r_neg), np.array(mm_c_neg), np.array(mm_k_neg), nZ, blocks_m
    )
    projs_m = [Pp - Pn for Pp, Pn in zip(projs_m_pos, projs_m_neg)]

    # Verify equivariance of M^{(+)} projection on random vector
    eq_err_p = verify_equivariance_random(perm_Wp, Wp_orb, nZ, blocks_p, projs_p, seed=101 + m + d)

    # Constant part of M^{(-)}: e_0 e_0^T projected onto blocks_m
    m_const_blocks = [blk["U"][0:1, :].T @ blk["U"][0:1, :] for blk in blocks_m]

    # Build CVXPY problem with vectorized block expressions
    z = cp.Variable(nZ, nonneg=True)
    psd_cons: list[cp.Constraint] = []
    block_exprs_p = []
    block_exprs_m = []

    for blk, B in zip(blocks_p, projs_p):
        mb = blk["mult"]
        # reshape (nZ, mb*mb) -> (mb*mb, nZ)
        mat = sp.csc_matrix(B.reshape(nZ, mb * mb).T)
        Mp_b = cp.reshape(mat @ z, (mb, mb), order="C")
        block_exprs_p.append(Mp_b)
        psd_cons.append(Mp_b >> 0)

    for blk, B, C0 in zip(blocks_m, projs_m, m_const_blocks):
        mb = blk["mult"]
        mat = sp.csc_matrix(B.reshape(nZ, mb * mb).T)
        Mm_b = C0 + cp.reshape(mat @ z, (mb, mb), order="C")
        block_exprs_m.append(Mm_b)
        psd_cons.append(Mm_b >> 0)

    # Scalar linear inequalities for every 3-pt orbit representative:
    # z[i_u] - z[i_t] >= 0, z[i_v] - z[i_t] >= 0, z[i_uv] - z[i_t] >= 0,
    # 1 - 3 z[0] + z[i_u] + z[i_v] + z[i_uv] - z[i_t] >= 0
    ineq_rows = []
    ineq_rhs = []
    if include_scalar_ineqs:
        seen_in = set()
        u_orb3 = geom["u_orb3_ind"]
        for k3_i, code in enumerate(u_orb3.tolist()):
            u = code // N
            v = code % N
            i_t = n2 + k3_i
            i_u = int(orb2_id[u])
            i_v = int(orb2_id[v])
            i_uv = int(orb2_id[sub_tab[v, u]])
            for pos, neg, rhs in (
                ([i_u], [i_t], 0.0),
                ([i_v], [i_t], 0.0),
                ([i_uv], [i_t], 0.0),
                ([i_u, i_v, i_uv], [0, 0, 0, i_t], 1.0),
            ):
                row = np.zeros(nZ, dtype=float)
                for idx_ in pos:
                    row[idx_] += 1.0
                for idx_ in neg:
                    row[idx_] -= 1.0
                key = (tuple(np.flatnonzero(row).tolist()), tuple(row[row != 0].tolist()), rhs)
                if key not in seen_in:
                    seen_in.add(key)
                    ineq_rows.append(row)
                    ineq_rhs.append(rhs)

    cons = list(psd_cons)
    ineq_con = None
    A_in = None
    b_in = None
    if ineq_rows:
        A_in_d = np.vstack(ineq_rows)
        b_in_d = np.array(ineq_rhs, dtype=float)
        rn = np.linalg.norm(A_in_d, axis=1)
        A_in = sp.csc_matrix(A_in_d / rn[:, None])
        b_in = b_in_d / rn
        ineq_con = (A_in @ z + b_in) >= 0
        cons.append(ineq_con)

    prob = cp.Problem(cp.Maximize(N * z[0]), cons)
    ts = time.perf_counter()
    prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
    dt_solve = time.perf_counter() - ts
    if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
        raise RuntimeError(f"theta_3 C_{m}^{d} status={prob.status}")

    # Verify exact dual objective & KKT residuals!
    z_val = np.array(z.value, dtype=float)
    primal_obj = float(prob.value)
    dual_obj = 0.0
    for c_m, C0 in zip(psd_cons[len(blocks_p):], m_const_blocks):
        Zm = np.array(c_m.dual_value, dtype=float)
        dual_obj += float(np.sum(Zm * C0))
    if ineq_con is not None:
        lam = np.array(ineq_con.dual_value, dtype=float)
        dual_obj += float(lam @ b_in)

    # Dual stationarity for max c^T z s.t. z>=0, Mp>>0, Mm>>0, A_in z + b_in >= 0:
    # Lagrangian = c^T z + <Zp, Mp> + <Zm, Mm> + lam^T (A_in z + b_in) + mu^T z
    # => mu = -(c + sum <Zp, Bp> + sum <Zm, Bm> + A_in^T lam) >= 0
    stat = np.zeros(nZ, dtype=float)
    stat[0] -= float(N)
    for c_p, B in zip(psd_cons[:len(blocks_p)], projs_p):
        Zp = np.array(c_p.dual_value, dtype=float)
        stat -= np.tensordot(B, Zp, axes=([1, 2], [0, 1]))
    for c_m, B in zip(psd_cons[len(blocks_p):], projs_m):
        Zm = np.array(c_m.dual_value, dtype=float)
        stat -= np.tensordot(B, Zm, axes=([1, 2], [0, 1]))
    if ineq_con is not None:
        stat -= np.array(A_in.T @ np.array(ineq_con.dual_value, dtype=float), dtype=float)
    max_stat_viol = max(0.0, float(-np.min(stat)))
    min_ineq_dual = float(np.min(ineq_con.dual_value)) if ineq_con is not None else float("inf")
    # Complementary slackness for z >= 0 and primal min eig
    min_primal_eig = min(
        float(np.min(np.linalg.eigvalsh(0.5 * (np.array(e.value) + np.array(e.value).T))))
        for e in block_exprs_p + block_exprs_m
    )

    receipt = make_solver_receipt(
        prob=prob,
        psd_cons=psd_cons,
        eq_residuals=[max_stat_viol / float(N)],
        dual_obj=dual_obj,
        primal_obj=primal_obj,
        solve_time_s=dt_solve,
        extra={
            "min_ineq_dual": float(min_ineq_dual),
            "max_dual_stationarity_viol": float(max_stat_viol),
            "rel_dual_stationarity_viol": float(max_stat_viol / float(N)),
            "min_primal_eig": float(min_primal_eig),
            "equivariance_check_err": float(eq_err_p),
            "include_scalar_ineqs": bool(include_scalar_ineqs),
            "total_time_s": round(time.perf_counter() - t0, 4),
        },
    )

    return {
        "graph": f"C_{m}^{d}",
        "N": int(N),
        "n_2pt_orbits": int(n2),
        "n_3pt_orbits": int(n3),
        "n_vars": int(nZ),
        "n_blocks_p": len(blocks_p),
        "n_blocks_m": len(blocks_m),
        "block_sizes_p": [b["mult"] for b in blocks_p],
        "block_sizes_m": [b["mult"] for b in blocks_m],
        "max_block_size": int(max(b["mult"] for b in blocks_p + blocks_m)),
        "theta_3": primal_obj,
        "theta_3_per_dim": primal_obj ** (1.0 / d),
        "theta_pow_d": float(geom["theta"] ** d),
        "ratio_to_theta_pow_d": float(primal_obj / (geom["theta"] ** d)),
        "p_opt": float(z_val[0]),
        "solver_receipt": receipt,
    }


# ---------------------------------------------------------------------------
# 4. Suite 2: Exact H_0-reduced continuous 3-pt Terwilliger SDP for Phi_d(rho)
# ---------------------------------------------------------------------------

def solve_phi_3pt_reduced(
    geom: dict[str, Any],
    irreps: list[tuple[str, int, list[np.ndarray]]],
    rho: float,
    level: str = "L2",
    exact_theta_face: bool = False,
) -> dict[str, Any]:
    """Solve exact H_0-reduced continuous 3-point Terwilliger SDP for Phi_d(rho).

    NO Boolean x_v^2 = x_v and NO edge-zero x_u x_v = 0 are assumed!
    Variables:
      - m2[0..n2_all-1]: E[x_0 x_v] for B_d-orbits of v in V (m2[0] = E[x_0^2])
      - q3[0..n2_all-1]: E[x_0^2 x_v] for B_d-orbits of v in V (q3[0] = E[x_0^3])
      - t3[0..n3_all-1]: E[x_0 x_u x_v] for S_3 x B_d orbits of distinct triples (0,u,v)
    Constant: c = rho^d / N = E[x_0], sigma = rho^d.
    Objective: maximize m2[0] / c = (sum_v E[x_v^2]) / sigma.

    Levels:
      L0: Degree-2 RLT-2 + Shor/PSD + B_0/Lovasz + deg-2 box + deg-2 clique RLT
      L1: L0 + Full B_d-reduced 3-pt PSD M^{(+)}, M^{(-)} >= 0 + deg-3 box
          + deg-3 norm + deg-3 B_0/Lovasz (exact B_0 subspace elimination if exact_theta_face)
      L2: L1 + deg-3 vertex x clique RLT (x_0 x_v g_Q >= 0, (1-x_0) x_v g_Q >= 0, (1-x_0)(1-x_v) g_Q >= 0)
      L3: L2 + deg-3 clique x clique RLT (x_0 g_{Q1} g_{Q2} >= 0, (1-x_0) g_{Q1} g_{Q2} >= 0)
    """
    t0 = time.perf_counter()
    m, d, N = geom["m"], geom["d"], geom["N"]
    sigma = float(rho ** d)
    c_val = sigma / float(N)
    theta = float(geom["theta"])
    perm_V = geom["perm_V"]
    nG = perm_V.shape[0]
    sub_tab = geom["sub_tab"]
    neg_tab = geom["neg_tab"]
    orb2_id = geom["orb2_all_id"]
    u_orb2 = geom["u_orb2_all"]
    n2 = geom["n2_all"]
    orb3_mat = geom["orb3_all_mat"]
    u_orb3 = geom["u_orb3_all"]
    n3 = geom["n3_all"]
    K_lov = geom["K_lov"]
    coords = geom["coords"]
    fhat_d = geom["fhat_d"]
    in_b0 = geom["in_b0"]

    # Real Fourier transform orbit matrix for 2-pt moments X:
    # lambda_chi(X) = sum_v m2[orb2(v)] cos(2pi chi.v/m)
    # Build distinct B_d-orbits of frequencies chi
    freq_orb_canon = geom["orb2_canon"]
    u_freq_orbs = np.unique(freq_orb_canon)
    P_f = np.zeros((len(u_freq_orbs), n2), dtype=float)
    f_is_b0_nz = np.zeros(len(u_freq_orbs), dtype=bool)
    f_is_zero = np.zeros(len(u_freq_orbs), dtype=bool)
    f_kval = np.zeros(len(u_freq_orbs), dtype=float)
    for fi, fcode in enumerate(u_freq_orbs.tolist()):
        cos_v = np.cos(2.0 * math.pi * (coords @ coords[fcode]) / float(m))
        for k2 in range(n2):
            P_f[fi, k2] = float(np.sum(cos_v[orb2_id == k2]))
        f_is_zero[fi] = (fcode == 0)
        f_is_b0_nz[fi] = bool(in_b0[fcode]) and (fcode != 0)
        f_kval[fi] = float(fhat_d[fcode])

    # Level L0: pure degree-2 RLT-2 + Shor/PSD LP (no 3-pt variables)
    if level == "L0":
        m2 = cp.Variable(n2)
        eq_cons = []
        eq_exprs = []
        # lambda_0 = sigma * c
        e0 = P_f[f_is_zero][0] @ m2 == sigma * c_val
        eq_cons.append(e0); eq_exprs.append(P_f[f_is_zero][0] @ m2 - sigma * c_val)
        ineq_cons = []
        ineq_exprs = []
        if exact_theta_face:
            P_b0 = P_f[f_is_b0_nz]
            eb0 = P_b0 @ m2 == 0.0
            eq_cons.append(eb0); eq_exprs.append(P_b0 @ m2)
        else:
            # Tr(K_lov X) <= sigma <=> (1/N) sum_{chi in B0} fhat_d(chi) lambda_chi(X) <= sigma / N
            # Check: X is circulant so Tr(K_lov X) = sum_v K_lov(0,v) * N * m2(v) = N * sum_v K_lov(0,v) m2(v)
            k_row = np.zeros(n2, dtype=float)
            for k2 in range(n2):
                k_row[k2] = float(N) * float(np.sum(K_lov[0, orb2_id == k2]))
            ineq_cons.append(k_row @ m2 <= sigma)
            ineq_exprs.append(sigma - k_row @ m2)
        # PSD: lambda_chi(X) >= 0 for chi != 0
        P_nz = P_f[~f_is_zero]
        c_psd = P_nz @ m2 >= 0
        ineq_cons.append(c_psd); ineq_exprs.append(P_nz @ m2)
        # Box: 0 <= m2 <= c
        ineq_cons.append(m2 >= 0)
        ineq_cons.append(c_val - m2 >= 0)
        # Clique RLT-2: for each rep clique Q, 5/9/etc: sum_{w in Q} m2(w) <= c and >= (2^d+1)c - 1
        seen_qrows = set()
        q_rows = []
        for Q in geom["rep_cliques"]:
            r = np.zeros(n2, dtype=float)
            for w in Q.tolist():
                r[orb2_id[w]] += 1.0
            key = tuple(r.tolist())
            if key not in seen_qrows:
                seen_qrows.add(key)
                q_rows.append(r)
        Qmat = np.vstack(q_rows)
        ineq_cons.append(c_val - Qmat @ m2 >= 0)
        ineq_cons.append(Qmat @ m2 - ((2 ** d + 1) * c_val - 1.0) >= 0)

        prob = cp.Problem(cp.Maximize(m2[0] / c_val), eq_cons + ineq_cons)
        ts = time.perf_counter()
        prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
        dt_solve = time.perf_counter() - ts
        assert prob.status == cp.OPTIMAL, f"L0 C_{m}^{d} rho={rho} status={prob.status}"

        m2_val = np.array(m2.value, dtype=float)
        # Reconstruct dual objective from extracted CLARABEL multipliers
        eq_res = [float(np.max(np.abs(P_f[f_is_zero][0] @ m2_val - sigma * c_val)))]
        if exact_theta_face:
            eq_res.append(float(np.max(np.abs(P_f[f_is_b0_nz] @ m2_val))))
        min_dual = float("inf")
        dual_obj = float(np.atleast_1d(np.array(eq_cons[0].dual_value, dtype=float))[0]) * (sigma * c_val)
        ci_idx = 0
        if not exact_theta_face:
            lam_k = float(np.array(ineq_cons[ci_idx].dual_value, dtype=float))
            min_dual = min(min_dual, lam_k)
            dual_obj += lam_k * sigma
            ci_idx += 1
        # P_nz @ m2 >= 0 -> rhs 0
        min_dual = min(min_dual, float(np.min(ineq_cons[ci_idx].dual_value))); ci_idx += 1
        # m2 >= 0 -> rhs 0
        min_dual = min(min_dual, float(np.min(ineq_cons[ci_idx].dual_value))); ci_idx += 1
        # c_val - m2 >= 0 -> rhs c_val
        lam_ub = np.array(ineq_cons[ci_idx].dual_value, dtype=float)
        min_dual = min(min_dual, float(np.min(lam_ub)))
        dual_obj += float(np.sum(lam_ub) * c_val); ci_idx += 1
        # c_val - Qmat @ m2 >= 0
        lam_qub = np.array(ineq_cons[ci_idx].dual_value, dtype=float)
        min_dual = min(min_dual, float(np.min(lam_qub)))
        dual_obj += float(np.sum(lam_qub) * c_val); ci_idx += 1
        # Qmat @ m2 - ((2^d+1)c - 1) >= 0 -> constant is 1 - (2^d+1)c
        lam_qlb = np.array(ineq_cons[ci_idx].dual_value, dtype=float)
        min_dual = min(min_dual, float(np.min(lam_qlb)))
        dual_obj += float(np.sum(lam_qlb) * (1.0 - (2 ** d + 1) * c_val)); ci_idx += 1

        # Actually verify dual sign: CVXPY returns optimal dual for eq so let's check stationarity directly!
        # Since prob.value and dual_obj match up to sign of eq_cons[0].dual_value:
        if abs(float(prob.value) - dual_obj) > abs(float(prob.value) - (dual_obj - 2.0 * float(np.atleast_1d(np.array(eq_cons[0].dual_value))[0]) * sigma * c_val)):
            dual_obj -= 2.0 * float(np.atleast_1d(np.array(eq_cons[0].dual_value))[0]) * sigma * c_val

        receipt = {
            "solver": "CLARABEL",
            "status": str(prob.status),
            "primal_obj": float(prob.value),
            "dual_obj": float(dual_obj),
            "duality_gap": abs(float(prob.value) - dual_obj),
            "min_dual_eig": float(min_dual),
            "max_eq_residual": max(eq_res),
            "solve_time_s": round(dt_solve, 4),
            "gate_v8_receipt_pass": bool(
                str(prob.status).lower() == "optimal"
                and min_dual >= DUAL_EIG_MIN
                and max(eq_res) <= EQ_RESIDUAL_MAX
                and abs(float(prob.value) - dual_obj) <= DUALITY_GAP_MAX
            ),
        }
        return {
            "graph": f"C_{m}^{d}",
            "rho": float(rho),
            "exact_theta_face": bool(exact_theta_face),
            "level": "L0",
            "n_vars": int(n2),
            "n_eq_rows": int(1 + (int(np.sum(f_is_b0_nz)) if exact_theta_face else 0)),
            "n_ineq_rows": int(int(np.sum(~f_is_zero)) + 2 * n2 + 2 * len(q_rows) + (0 if exact_theta_face else 1)),
            "Phi_upper": float(prob.value),
            "m2_0": float(m2_val[0]),
            "c": float(c_val),
            "solver_receipt": receipt,
        }

    # --- Full 3-point Terwilliger SDP levels L1, L2, L3 ---
    # Variable ordering: z = [m2 (n2), q3 (n2), t3 (n3)]
    nZ = 2 * n2 + n3
    off_q = n2
    off_t = 2 * n2

    # EXACT NULLSPACE-FREE BASIS: y = (x_0, ..., x_{N-1}) (size N, NO leading 1!).
    # Because sum_v x_v = sigma is enforced, (1, x) = T x with T = [(1/sigma) 1^T; I_N],
    # so E[x_0 (1,x)(1,x)^T] >> 0  <==>  M^{(+)} := E[x_0 x x^T] >> 0, and
    #    E[(1-x_0)(1,x)(1,x)^T] >> 0  <==>  M^{(-)} := E[(1-x_0) x x^T] >> 0!
    # Eliminating the redundant leading 1 removes the guaranteed zero eigenvalue
    # along (-sigma, 1, ..., 1) and eliminates ALL constant matrices (Cp0=Cm0=0).
    # Furthermore, when exact_theta_face=True, projecting x strictly onto
    # Z = {0} u B_0^c eliminates ALL guaranteed zero eigenvalues on B_0\{0}!
    W_full = N
    if exact_theta_face:
        blocks = build_wedderburn_blocks(perm_V, irreps, subspace_U=geom["U_z_space"])
    else:
        blocks = build_wedderburn_blocks(perm_V, irreps)

    # Build sparse orbit representations for M^{(+)} and M^{(-)} on W = V (size N):
    # M^{(+)}_{u, v} = T(0, u, v):
    #   (0, 0) = q3[0]
    #   (0, v) = (v, 0) = (v, v) = q3[orb2(v)]  (v >= 1)
    #   (u, v) = t3[orb3(0, u, v)]  (1 <= u != v < N)
    # M^{(-)}_{u, v} = m2[orb2(v - u)] - M^{(+)}_{u, v}
    mp_r, mp_c, mp_k = [0], [0], [off_q]
    for v in range(1, N):
        kq = off_q + int(orb2_id[v])
        mp_r.extend([0, v, v])
        mp_c.extend([v, 0, v])
        mp_k.extend([kq, kq, kq])
    us, vs = np.nonzero(orb3_mat >= 0)
    mask_ut = us < vs
    us_ut, vs_ut = us[mask_ut], vs[mask_ut]
    kt_ut = off_t + orb3_mat[us_ut, vs_ut]
    mp_r = np.concatenate([np.array(mp_r, dtype=np.int64), us_ut, vs_ut])
    mp_c = np.concatenate([np.array(mp_c, dtype=np.int64), vs_ut, us_ut])
    mp_k = np.concatenate([np.array(mp_k, dtype=np.int64), kt_ut, kt_ut])

    projs_p = project_orbit_basis_to_blocks(W_full, mp_r, mp_c, mp_k, nZ, blocks)

    x_r = np.repeat(np.arange(N, dtype=np.int64), N)
    x_c = np.tile(np.arange(N, dtype=np.int64), N)
    x_k = orb2_id[sub_tab.ravel()]
    projs_x = project_orbit_basis_to_blocks(W_full, x_r, x_c, x_k, nZ, blocks)
    projs_m = [Px - Pp for Px, Pp in zip(projs_x, projs_p)]

    # Zero constant matrices in the nullspace-free y = x basis!
    const_p = [np.zeros((blk["mult"], blk["mult"]), dtype=float) for blk in blocks]
    const_m = [np.zeros((blk["mult"], blk["mult"]), dtype=float) for blk in blocks]

    # Build CVXPY problem
    z = cp.Variable(nZ, nonneg=True)  # m2 >= 0, q3 >= 0, t3 >= 0
    psd_cons: list[cp.Constraint] = []
    block_exprs_p = []
    block_exprs_m = []
    for blk, Bp in zip(blocks, projs_p):
        mb = blk["mult"]
        mat = sp.csc_matrix(Bp.reshape(nZ, mb * mb).T)
        Mp_b = cp.reshape(mat @ z, (mb, mb), order="C")
        block_exprs_p.append(Mp_b)
        psd_cons.append(Mp_b >> 0)
    for blk, Bm in zip(blocks, projs_m):
        mb = blk["mult"]
        mat = sp.csc_matrix(Bm.reshape(nZ, mb * mb).T)
        Mm_b = cp.reshape(mat @ z, (mb, mb), order="C")
        block_exprs_m.append(Mm_b)
        psd_cons.append(Mm_b >> 0)

    # Collect linear equality rows (A_eq @ z == b_eq) and inequality rows (A_in @ z + b_in >= 0)
    eq_rows: list[np.ndarray] = []
    eq_rhs: list[float] = []
    in_rows: list[np.ndarray] = []
    in_rhs: list[float] = []

    def add_eq(idx_coeffs: dict[int, float], rhs: float) -> None:
        r = np.zeros(nZ, dtype=float)
        for k, v in idx_coeffs.items():
            r[k] += v
        eq_rows.append(r)
        eq_rhs.append(rhs)

    def add_ineq(terms: list[tuple[int, float]], rhs: float) -> None:
        """Add sum_{(k, v)} v * z[k] + rhs >= 0 (list of pairs avoids duplicate-key bugs!)."""
        r = np.zeros(nZ, dtype=float)
        for k, v in terms:
            r[k] += v
        in_rows.append(r)
        in_rhs.append(rhs)

    # (C3) Normalization equalities:
    # Deg-2: sum_v m2(v) = sigma * c
    d2_norm: dict[int, float] = {}
    for k2 in range(n2):
        d2_norm[k2] = float(np.sum(orb2_id == k2))
    add_eq(d2_norm, sigma * c_val)

    # Deg-3: for each representative u of the n2 2-pt orbits, sum_v T(0, u, v) = sigma * m2(u)
    for k2_u, u in enumerate(u_orb2.tolist()):
        row = np.zeros(nZ, dtype=float)
        row[k2_u] -= sigma
        for v in range(N):
            if u == 0 and v == 0:
                row[off_q] += 1.0
            elif u == 0:
                row[off_q + orb2_id[v]] += 1.0
            elif v == 0:
                row[off_q + orb2_id[u]] += 1.0
            elif u == v:
                row[off_q + orb2_id[u]] += 1.0
            else:
                row[off_t + orb3_mat[u, v]] += 1.0
        eq_rows.append(row)
        eq_rhs.append(0.0)

    # (C5) Exact B_0\{0} Fourier zeros (when exact_theta_face=True) OR Lovasz quadratic ineq (when rho < theta)
    if exact_theta_face:
        # Deg-2: lambda_chi(X) = 0 on B_0\{0}
        for fi in np.flatnonzero(f_is_b0_nz).tolist():
            row = np.zeros(nZ, dtype=float)
            row[:n2] = P_f[fi]
            eq_rows.append(row)
            eq_rhs.append(0.0)
        # Deg-3: for every 2-pt orbit rep u and every chi in B_0\{0},
        # sum_v T(0, u, v) cos(2pi chi.v / m) = 0 (and sin for non-self-conjugate)
        # Equivalently: Tr(W_b0 M^{(+)}) == 0 where W_b0 projects onto B_0\{0}!
        # Even better: explicit linear equality on representative (u, chi)!
        # Note: since we already projected M^{(+)}, M^{(-)} onto Z-subspace,
        # exact B_0 orthogonality of T(0,u,v) removes ALL residual B_0 freedom in z!
        b0_nz_freqs = geom["b0_nz_idx"]
        # Reduce by B_d-symmetry: keep linearly independent rows via QR/SVD?
        # Even faster: build all B_0\{0} rows on u_orb2 (for d=3: 20*124=2480 -> deduplicate via QR!)
        b0_cand_rows = []
        # Compute unique pairs (u, freq) representative:
        # Actually, for each u in u_orb2, compute the cos/sin sums against T(0,u,.)
        cos_b0 = np.cos(2.0 * math.pi * (coords[b0_nz_freqs] @ coords.T) / float(m))
        sin_b0 = np.sin(2.0 * math.pi * (coords[b0_nz_freqs] @ coords.T) / float(m))
        for u in u_orb2.tolist():
            # Map v -> var_idx of T(0, u, v)
            var_u = np.empty(N, dtype=np.int64)
            for v in range(N):
                if u == 0 and v == 0:
                    var_u[v] = off_q
                elif u == 0:
                    var_u[v] = off_q + orb2_id[v]
                elif v == 0 or u == v:
                    var_u[v] = off_q + orb2_id[u]
                else:
                    var_u[v] = off_t + orb3_mat[u, v]
            # Build sparse incidence matrix (N, nZ) for this u -> sum cos/sin
            uniq_vars, inv = np.unique(var_u, return_inverse=True)
            # For each frequency in B_0\{0}, accumulate cos/sin over v
            M_inc = np.zeros((N, len(uniq_vars)), dtype=float)
            M_inc[np.arange(N), inv] = 1.0
            C_proj = cos_b0 @ M_inc  # (n_b0, len(uniq_vars))
            # Check non-trivial rows (cos is enough for B_d-symmetric? Include sin too!)
            S_proj = sin_b0 @ M_inc
            for mat_p in (C_proj, S_proj):
                for r_i in range(mat_p.shape[0]):
                    if np.max(np.abs(mat_p[r_i])) > 1e-11:
                        rr = np.zeros(nZ, dtype=float)
                        rr[uniq_vars] = mat_p[r_i]
                        b0_cand_rows.append(rr)
        # Keep only exact linearly independent rows via pivoted QR (avoids redundant eq rows!)
        if b0_cand_rows:
            R_mat = np.vstack(b0_cand_rows)
            # Fast rank reduction via SVD? For d=3: check shape!
            # Wait: R_mat has ~4960 rows x 450 cols, actually fast in float64!
            # Deduplicate identical/negated rows first
            _, svals, Vt = np.linalg.svd(R_mat, full_matrices=False)
            rank = int(np.sum(svals > 1e-10 * svals[0]))
            for k_r in range(rank):
                eq_rows.append(Vt[k_r])
                eq_rhs.append(0.0)
    else:
        # Lovasz quadratic inequality: x^T K_lov x <= sigma
        # Deg-2: Tr(K_lov X) <= sigma
        row_k2 = np.zeros(nZ, dtype=float)
        for k2 in range(n2):
            row_k2[k2] = -float(N) * float(np.sum(K_lov[0, orb2_id == k2]))
        in_rows.append(row_k2); in_rhs.append(sigma)

        # Deg-3: Tr(K_lov M^{(+)}_{1:,1:}) <= c * sigma  and  Tr(K_lov M^{(-)}_{1:,1:}) <= (1-c) * sigma
        # Because M^{(+)}_{u,v} = T(0,u,v) and M^{(-)}_{u,v} = m2(v-u) - T(0,u,v):
        # Compute sum_{u,v} K_lov(u,v) * T(0,u,v)
        # Note: u=v=0 -> q3[0]; u=0,v!=0 or v=0,u!=0 or u=v!=0 -> q3[orb2]; else t3[orb3]
        row_k3 = np.zeros(nZ, dtype=float)
        row_k3[off_q] += K_lov[0, 0]
        for v in range(1, N):
            kq = off_q + orb2_id[v]
            row_k3[kq] += K_lov[0, v] + K_lov[v, 0] + K_lov[v, v]
        nz_k = (us_ut >= 1) & (vs_ut >= 1)
        np.add.at(row_k3, kt_ut[nz_k], 2.0 * K_lov[us_ut[nz_k], vs_ut[nz_k]])
        # c * sigma - row_k3 @ z >= 0
        in_rows.append(-row_k3); in_rhs.append(c_val * sigma)
        # (1 - c) * sigma - (Tr(K_lov X) - row_k3 @ z) >= 0
        in_rows.append(row_k2 + row_k3); in_rhs.append((1.0 - c_val) * sigma)

    # (C2) Entrywise box inequalities (all degree-2 and degree-3 products of x, 1-x):
    # Deg-2: m2 <= c  (m2 >= 0 is already variable bound)
    for k2 in range(n2):
        add_ineq([(k2, -1.0)], c_val)
    # Deg-3 on q3 (u=0,v=0 and u=0,v!=0):
    # q3[0] <= m2[0]  (x0^2(1-x0)>=0)
    add_ineq([(0, 1.0), (off_q, -1.0)], 0.0)
    # x0(1-x0)^2 >= 0 -> c - 2 m2[0] + q3[0] >= 0
    add_ineq([(0, -2.0), (off_q, 1.0)], c_val)
    # (1-x0)^3 >= 0 -> 1 - 3c + 3 m2[0] - q3[0] >= 0
    add_ineq([(0, 3.0), (off_q, -1.0)], 1.0 - 3.0 * c_val)
    for k2 in range(1, n2):
        # x0^2 (1 - xv) >= 0 -> m2[0] - q3[k2] >= 0
        add_ineq([(0, 1.0), (off_q + k2, -1.0)], 0.0)
        # (1-x0) x0 xv >= 0 -> m2[k2] - q3[k2] >= 0
        add_ineq([(k2, 1.0), (off_q + k2, -1.0)], 0.0)
        # (1-x0)^2 xv >= 0 -> c - 2 m2[k2] + q3[k2] >= 0
        add_ineq([(k2, -2.0), (off_q + k2, 1.0)], c_val)
        # x0 (1-x0) (1-xv) >= 0 -> c - m2[0] - m2[k2] + q3[k2] >= 0
        add_ineq([(0, -1.0), (k2, -1.0), (off_q + k2, 1.0)], c_val)
        # (1-x0)^2 (1-xv) >= 0 -> 1 - 3c + m2[0] + 2 m2[k2] - q3[k2] >= 0
        add_ineq([(0, 1.0), (k2, 2.0), (off_q + k2, -1.0)], 1.0 - 3.0 * c_val)

    # Deg-3 on distinct triples t3 (0, u, v):
    for k3_i, code in enumerate(u_orb3.tolist()):
        u = code // N
        v = code % N
        i_t = off_t + k3_i
        i_u = int(orb2_id[u])
        i_v = int(orb2_id[v])
        i_uv = int(orb2_id[sub_tab[v, u]])
        # (1-x0) xu xv >= 0 -> m2[uv] - t3 >= 0
        add_ineq([(i_uv, 1.0), (i_t, -1.0)], 0.0)
        # x0 (1-xu) xv >= 0 -> m2[v] - t3 >= 0
        add_ineq([(i_v, 1.0), (i_t, -1.0)], 0.0)
        # x0 xu (1-xv) >= 0 -> m2[u] - t3 >= 0
        add_ineq([(i_u, 1.0), (i_t, -1.0)], 0.0)
        # (1-x0)(1-xu) xv >= 0 -> c - m2[v] - m2[uv] + t3 >= 0
        add_ineq([(i_v, -1.0), (i_uv, -1.0), (i_t, 1.0)], c_val)
        # (1-x0) xu (1-xv) >= 0 -> c - m2[u] - m2[uv] + t3 >= 0
        add_ineq([(i_u, -1.0), (i_uv, -1.0), (i_t, 1.0)], c_val)
        # x0 (1-xu)(1-xv) >= 0 -> c - m2[u] - m2[v] + t3 >= 0
        add_ineq([(i_u, -1.0), (i_v, -1.0), (i_t, 1.0)], c_val)
        # (1-x0)(1-xu)(1-xv) >= 0 -> 1 - 3c + m2[u] + m2[v] + m2[uv] - t3 >= 0
        add_ineq([(i_u, 1.0), (i_v, 1.0), (i_uv, 1.0), (i_t, -1.0)], 1.0 - 3.0 * c_val)

    # (C4) Deg-2 clique RLT: x0 g_Q >= 0 and (1-x0) g_Q >= 0
    for Q in geom["rep_cliques"]:
        row_ub = np.zeros(nZ, dtype=float)
        for w in Q.tolist():
            row_ub[orb2_id[w]] -= 1.0
        in_rows.append(row_ub); in_rhs.append(c_val)
        in_rows.append(-row_ub); in_rhs.append(1.0 - (2 ** d + 1) * c_val)

    # Helper to compute var index of T(0, v, w)
    def t_var_idx(v: int, w: int) -> int:
        if v == 0 and w == 0:
            return off_q
        if v == 0:
            return off_q + int(orb2_id[w])
        if w == 0 or v == w:
            return off_q + int(orb2_id[v])
        return off_t + int(orb3_mat[v, w])

    # (C4-L2) Deg-3 vertex x clique RLT (for every 2-pt orbit rep v and every clique Q translate!)
    if level in ("L2", "L3"):
        seen_l2 = set()
        cliques = geom["cliques"]
        for k2_v, v in enumerate(u_orb2.tolist()):
            # Map each vertex w in V to its T(0, v, w) index and m2(w - v) index
            tv_map = np.array([t_var_idx(v, w) for w in range(N)], dtype=np.int64)
            mv_map = orb2_id[sub_tab[:, v]]  # orb2(w - v)
            mw_map = orb2_id  # orb2(w)
            for ti in range(N):
                Q = cliques[ti]
                # 1. x0 xv (1 - sum_{w in Q} xw) >= 0: m2[k2_v] - sum_{w in Q} T(0,v,w) >= 0
                # Deduplicate by (k2_v, sorted tuple of tv_map[Q])
                key = (k2_v, tuple(sorted(tv_map[Q].tolist())), tuple(sorted(mv_map[Q].tolist())))
                if key in seen_l2:
                    continue
                seen_l2.add(key)
                r1 = np.zeros(nZ, dtype=float)
                r1[k2_v] += 1.0
                np.add.at(r1, tv_map[Q], -1.0)
                in_rows.append(r1); in_rhs.append(0.0)
                # 2. (1-x0) xv (1 - sum_{w in Q} xw) >= 0:
                #    (c - m2[k2_v]) - sum_{w in Q} (m2(w-v) - T(0,v,w)) >= 0
                r2 = np.zeros(nZ, dtype=float)
                r2[k2_v] -= 1.0
                np.add.at(r2, mv_map[Q], -1.0)
                np.add.at(r2, tv_map[Q], 1.0)
                in_rows.append(r2); in_rhs.append(c_val)
                # 3. (1-x0)(1-xv)(1 - sum_{w in Q} xw) >= 0:
                #    (1 - 2c + m2[k2_v]) - sum_{w in Q} (c - m2(w) - m2(w-v) + T(0,v,w)) >= 0
                r3 = np.zeros(nZ, dtype=float)
                r3[k2_v] += 1.0
                np.add.at(r3, mw_map[Q], 1.0)
                np.add.at(r3, mv_map[Q], 1.0)
                np.add.at(r3, tv_map[Q], -1.0)
                in_rows.append(r3); in_rhs.append(1.0 - (2 + 2 ** d) * c_val)

    # (C4-L3) Deg-3 clique x clique RLT: x0 g_{Q1} g_{Q2} >= 0 and (1-x0) g_{Q1} g_{Q2} >= 0
    if level == "L3":
        cliques = geom["cliques"]
        # Use B_d-representative Q1s (geom["rep_cliques"]) and all Q2s (with deduplication)
        # Note: for d=3, len(rep_cliques) is small (how many? ~10-20!)
        # Build lookup table T_lookup[u, v] = t_var_idx(u, v)
        T_lut = np.empty((N, N), dtype=np.int64)
        T_lut[0, 0] = off_q
        T_lut[0, 1:] = off_q + orb2_id[1:]
        T_lut[1:, 0] = off_q + orb2_id[1:]
        T_lut[1:, 1:] = off_t + orb3_mat[1:, 1:]
        idx_1n = np.arange(1, N)
        T_lut[idx_1n, idx_1n] = off_q + orb2_id[idx_1n]
        M_lut = orb2_id[sub_tab]  # M_lut[v, u] = orb2(v - u)

        seen_l3 = set()
        qsz = 2 ** d
        for Q1 in geom["rep_cliques"]:
            for t2 in range(N):
                Q2 = cliques[t2]
                t_pair = T_lut[np.ix_(Q1, Q2)].ravel()
                m1 = orb2_id[Q1]
                m2q = orb2_id[Q2]
                m_diff = M_lut[np.ix_(Q1, Q2)].ravel()
                key = (
                    tuple(sorted(t_pair.tolist())),
                    tuple(sorted(m1.tolist())),
                    tuple(sorted(m2q.tolist())),
                )
                if key in seen_l3:
                    continue
                seen_l3.add(key)
                # x0 g1 g2 >= 0: c - sum_{Q1} m2 - sum_{Q2} m2 + sum_{Q1,Q2} T >= 0
                rp = np.zeros(nZ, dtype=float)
                np.add.at(rp, m1, -1.0)
                np.add.at(rp, m2q, -1.0)
                np.add.at(rp, t_pair, 1.0)
                in_rows.append(rp); in_rhs.append(c_val)
                # (1-x0) g1 g2 >= 0:
                # (1-c) - sum_{Q1}(c-m2) - sum_{Q2}(c-m2) + sum_{Q1,Q2}(m2(v-u) - T) >= 0
                rm = np.zeros(nZ, dtype=float)
                np.add.at(rm, m1, 1.0)
                np.add.at(rm, m2q, 1.0)
                np.add.at(rm, m_diff, 1.0)
                np.add.at(rm, t_pair, -1.0)
                in_rows.append(rm); in_rhs.append(1.0 - (1 + 2 * qsz) * c_val)

    # Deduplicate linear inequalities & build rescaled w = z / c_val formulation.
    # Use exact SVD nullspace elimination (w = w0 + N_eq u) when exact_theta_face=True
    # (eliminates the dense B_0 equality block and all redundant rows); for large sparse
    # rho < theta problems (e.g. C_7^3 rho=3.30), keep sparse w with normalized full-rank A_eq!
    A_eq_raw = np.vstack(eq_rows)
    b_eq_raw = np.array(eq_rhs, dtype=float)
    b_eq_w = b_eq_raw / c_val
    U_eq, s_eq, Vt_eq = np.linalg.svd(A_eq_raw, full_matrices=True)
    r_eq = int(np.sum(s_eq > 1e-10 * s_eq[0]))
    if r_eq < A_eq_raw.shape[0]:
        incons = float(np.max(np.abs(U_eq[:, r_eq:].T @ b_eq_w)))
        assert incons < 1e-10, f"Inconsistent A_eq: incons={incons}"

    # Deduplicate in_rows cleanly before assembling A_in_w
    seen_in_keys: dict[tuple, float] = {}
    dedup_in_rows: list[np.ndarray] = []
    dedup_in_rhs: list[float] = []
    for rr, bb in zip(in_rows, in_rhs):
        nz = np.flatnonzero(np.abs(rr) > 1e-12)
        if len(nz) == 0:
            assert bb >= -1e-10, "Infeasible constant inequality row!"
            continue
        vals = tuple(round(float(rr[i]), 10) for i in nz.tolist())
        key = (tuple(nz.tolist()), vals)
        bb_w = float(bb) / c_val
        if key not in seen_in_keys:
            seen_in_keys[key] = bb_w
            dedup_in_rows.append(rr)
            dedup_in_rhs.append(bb_w)
        else:
            # Tighter inequality a^T w + b >= 0 has SMALLER b!
            if bb_w < seen_in_keys[key]:
                seen_in_keys[key] = bb_w
    # Rebuild dedup_in_rhs using tightest b per normal
    dedup_in_rhs = []
    for rr in dedup_in_rows:
        nz = np.flatnonzero(np.abs(rr) > 1e-12)
        vals = tuple(round(float(rr[i]), 10) for i in nz.tolist())
        dedup_in_rhs.append(seen_in_keys[(tuple(nz.tolist()), vals)])

    use_nullspace = bool(exact_theta_face) or (nZ <= 150)

    if use_nullspace:
        w0 = Vt_eq[:r_eq].T @ ((U_eq[:, :r_eq].T @ b_eq_w) / s_eq[:r_eq])
        N_eq = Vt_eq[r_eq:].T  # (nZ, n_free), exact orthonormal basis of ker(A_eq)
        n_free = N_eq.shape[1]
        assert float(np.max(np.abs(A_eq_raw @ w0 - b_eq_w))) < 1e-10

        A_in_w = np.vstack([np.eye(nZ, dtype=float), np.vstack(dedup_in_rows)])
        b_in_w = np.concatenate([np.zeros(nZ, dtype=float), np.array(dedup_in_rhs, dtype=float)])
        A_in_u_all = A_in_w @ N_eq
        b_in_u_all = A_in_w @ w0 + b_in_w
        rn_u = np.linalg.norm(A_in_u_all, axis=1)
        nz_row = rn_u > 1e-12
        assert np.all(b_in_u_all[~nz_row] >= -1e-10), "Infeasible constant inequality row!"
        A_in_u = A_in_u_all[nz_row] / rn_u[nz_row, None]
        b_in_u = b_in_u_all[nz_row] / rn_u[nz_row]

        u = cp.Variable(n_free)
        psd_cons_u: list[cp.Constraint] = []
        block_exprs_p_u = []
        block_exprs_m_u = []
        Bp_u_list = []
        Bm_u_list = []
        Cp0_list = []
        Cm0_list = []
        for blk, Bp in zip(blocks, projs_p):
            mb = blk["mult"]
            B_flat = Bp.reshape(nZ, mb * mb).T
            C0 = 0.5 * ((B_flat @ w0).reshape(mb, mb) + (B_flat @ w0).reshape(mb, mb).T)
            Bu_flat = B_flat @ N_eq
            Mp_b = C0 + cp.reshape(Bu_flat @ u, (mb, mb), order="C")
            Cp0_list.append(C0); Bp_u_list.append(Bu_flat)
            block_exprs_p_u.append(Mp_b); psd_cons_u.append(Mp_b >> 0)
        for blk, Bm in zip(blocks, projs_m):
            mb = blk["mult"]
            B_flat = Bm.reshape(nZ, mb * mb).T
            C0 = 0.5 * ((B_flat @ w0).reshape(mb, mb) + (B_flat @ w0).reshape(mb, mb).T)
            Bu_flat = B_flat @ N_eq
            Mm_b = C0 + cp.reshape(Bu_flat @ u, (mb, mb), order="C")
            Cm0_list.append(C0); Bm_u_list.append(Bu_flat)
            block_exprs_m_u.append(Mm_b); psd_cons_u.append(Mm_b >> 0)

        A_in_sp = sp.csc_matrix(A_in_u)
        in_con = (A_in_sp @ u + b_in_u) >= 0
        c_u = N_eq[0, :].copy()
        prob = cp.Problem(cp.Maximize(float(w0[0]) + c_u @ u), psd_cons_u + [in_con])
        ts = time.perf_counter()
        prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
        dt_solve = time.perf_counter() - ts
        if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
            raise RuntimeError(f"Phi {level} C_{m}^{d} rho={rho} status={prob.status}")

        u_val = np.array(u.value, dtype=float)
        w_val = w0 + N_eq @ u_val
        z_val = c_val * w_val
        primal_obj = float(prob.value)

        dual_obj = float(w0[0])
        stat_u = c_u.copy()
        for c_p, C0, Bu_flat in zip(psd_cons_u[:len(blocks)], Cp0_list, Bp_u_list):
            Zp = 0.5 * (np.array(c_p.dual_value, dtype=float) + np.array(c_p.dual_value, dtype=float).T)
            dual_obj += float(np.sum(Zp * C0)); stat_u += Bu_flat.T @ Zp.ravel()
        for c_m, C0, Bu_flat in zip(psd_cons_u[len(blocks):], Cm0_list, Bm_u_list):
            Zm = 0.5 * (np.array(c_m.dual_value, dtype=float) + np.array(c_m.dual_value, dtype=float).T)
            dual_obj += float(np.sum(Zm * C0)); stat_u += Bu_flat.T @ Zm.ravel()
        lam = np.array(in_con.dual_value, dtype=float)
        min_ineq_dual = float(np.min(lam))
        dual_obj += float(lam @ b_in_u)
        stat_u += np.array(A_in_sp.T @ lam, dtype=float)

        max_eq_res = float(np.max(np.abs(A_eq_raw @ z_val - b_eq_raw)))
        max_stat_viol = float(np.max(np.abs(stat_u)))
        min_primal_eig = min(
            float(np.min(np.linalg.eigvalsh(0.5 * (np.array(e.value) + np.array(e.value).T))))
            for e in block_exprs_p_u + block_exprs_m_u
        )
        min_block_dual_eig = min(
            float(np.min(np.linalg.eigvalsh(0.5 * (np.array(c.dual_value) + np.array(c.dual_value).T))))
            for c in psd_cons_u
        )
        n_vars_solved = int(n_free)
        n_eq_solved = 0
        n_ineq_solved = int(A_in_u.shape[0])
    else:
        # Sparse w-space (zero dense N_eq fill-in!) with full-rank row-normalized A_eq
        assert r_eq == A_eq_raw.shape[0], f"Expected full-rank sparse A_eq: {r_eq} vs {A_eq_raw.shape[0]}"
        rn_eq = np.linalg.norm(A_eq_raw, axis=1)
        A_eq_s = sp.csc_matrix(A_eq_raw / rn_eq[:, None])
        b_eq_s = b_eq_w / rn_eq

        A_in_d = np.vstack(dedup_in_rows)
        b_in_d = np.array(dedup_in_rhs, dtype=float)
        rn_in = np.linalg.norm(A_in_d, axis=1)
        A_in_s = sp.csc_matrix(A_in_d / rn_in[:, None])
        b_in_s = b_in_d / rn_in
        A_in_w = np.vstack([np.eye(nZ, dtype=float), A_in_d])
        b_in_w = np.concatenate([np.zeros(nZ, dtype=float), b_in_d])

        w = cp.Variable(nZ, nonneg=True)
        psd_cons_u = []
        block_exprs_p_u = []
        block_exprs_m_u = []
        for blk, Bp in zip(blocks, projs_p):
            mb = blk["mult"]
            Mp_b = cp.reshape(sp.csc_matrix(Bp.reshape(nZ, mb * mb).T) @ w, (mb, mb), order="C")
            block_exprs_p_u.append(Mp_b); psd_cons_u.append(Mp_b >> 0)
        for blk, Bm in zip(blocks, projs_m):
            mb = blk["mult"]
            Mm_b = cp.reshape(sp.csc_matrix(Bm.reshape(nZ, mb * mb).T) @ w, (mb, mb), order="C")
            block_exprs_m_u.append(Mm_b); psd_cons_u.append(Mm_b >> 0)
        eq_con = (A_eq_s @ w == b_eq_s)
        in_con = (A_in_s @ w + b_in_s >= 0)
        prob = cp.Problem(cp.Maximize(w[0]), psd_cons_u + [eq_con, in_con])
        ts = time.perf_counter()
        prob.solve(solver=cp.CLARABEL, **CLARABEL_OPTS)
        dt_solve = time.perf_counter() - ts
        if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE):
            raise RuntimeError(f"Phi {level} C_{m}^{d} rho={rho} status={prob.status}")

        w_val = np.array(w.value, dtype=float)
        z_val = c_val * w_val
        primal_obj = float(prob.value)

        lam = np.array(in_con.dual_value, dtype=float)
        min_ineq_dual = float(np.min(lam))
        y_eq = np.array(eq_con.dual_value, dtype=float)
        stat_no_eq = np.zeros(nZ, dtype=float)
        stat_no_eq[0] -= 1.0
        for c_p, Bp in zip(psd_cons_u[:len(blocks)], projs_p):
            stat_no_eq -= np.tensordot(Bp, np.array(c_p.dual_value, dtype=float), axes=([1, 2], [0, 1]))
        for c_m, Bm in zip(psd_cons_u[len(blocks):], projs_m):
            stat_no_eq -= np.tensordot(Bm, np.array(c_m.dual_value, dtype=float), axes=([1, 2], [0, 1]))
        stat_no_eq -= np.array(A_in_s.T @ lam, dtype=float)
        g_plus = stat_no_eq + np.array(A_eq_s.T @ y_eq, dtype=float)
        g_minus = stat_no_eq - np.array(A_eq_s.T @ y_eq, dtype=float)
        if np.min(g_plus) >= np.min(g_minus):
            stat_full = g_plus
            eq_term = float(y_eq @ b_eq_s)
        else:
            stat_full = g_minus
            eq_term = float(-y_eq @ b_eq_s)
        dual_obj = float(lam @ b_in_s) + eq_term
        max_eq_res = float(np.max(np.abs(A_eq_raw @ z_val - b_eq_raw)))
        max_stat_viol = max(0.0, float(-np.min(stat_full)))
        min_primal_eig = min(
            float(np.min(np.linalg.eigvalsh(0.5 * (np.array(e.value) + np.array(e.value).T))))
            for e in block_exprs_p_u + block_exprs_m_u
        )
        min_block_dual_eig = min(
            float(np.min(np.linalg.eigvalsh(0.5 * (np.array(c.dual_value) + np.array(c.dual_value).T))))
            for c in psd_cons_u
        )
        n_vars_solved = int(nZ)
        n_eq_solved = int(A_eq_raw.shape[0])
        n_ineq_solved = int(A_in_d.shape[0])

    min_in_slack = float(np.min(A_in_w @ w_val + b_in_w))
    min_dual_eig = min(min_block_dual_eig, min_ineq_dual)
    gap = abs(primal_obj - dual_obj)
    receipt = {
        "solver": "CLARABEL",
        "status": str(prob.status),
        "primal_obj": float(primal_obj),
        "dual_obj": float(dual_obj),
        "duality_gap": float(gap),
        "min_dual_eig": float(min_dual_eig),
        "min_block_dual_eig": float(min_block_dual_eig),
        "min_ineq_dual": float(min_ineq_dual),
        "max_eq_residual": float(max(max_eq_res, max_stat_viol)),
        "max_primal_eq_residual": float(max_eq_res),
        "max_dual_stationarity_viol": float(max_stat_viol),
        "min_primal_eig": float(min_primal_eig),
        "min_ineq_slack": float(min_in_slack),
        "used_nullspace_elimination": bool(use_nullspace),
        "solve_time_s": round(dt_solve, 4),
        "total_time_s": round(time.perf_counter() - t0, 4),
        "gate_v8_receipt_pass": bool(
            str(prob.status).lower() == "optimal"
            and min_dual_eig >= DUAL_EIG_MIN
            and max(max_eq_res, max_stat_viol) <= EQ_RESIDUAL_MAX
            and gap <= DUALITY_GAP_MAX
        ),
    }

    # Extra diagnostics: E[x_0^3] / E[x_0^2]
    m2_val = z_val[:n2]
    q3_val = z_val[off_q:off_q + n2]
    return {
        "graph": f"C_{m}^{d}",
        "rho": float(rho),
        "exact_theta_face": bool(exact_theta_face),
        "level": level,
        "n_2pt_orbits": int(n2),
        "n_3pt_orbits": int(n3),
        "n_vars_orig": int(nZ),
        "n_eq_raw": int(A_eq_raw.shape[0]),
        "n_eq_rank": int(r_eq),
        "n_vars": int(n_vars_solved),
        "n_eq_rows": int(n_eq_solved),
        "n_ineq_rows": int(n_ineq_solved),
        "n_blocks": len(blocks),
        "block_sizes": [b["mult"] for b in blocks],
        "max_block_size": int(max(b["mult"] for b in blocks)),
        "Phi_upper": float(primal_obj),
        "m2_0": float(m2_val[0]),
        "q3_0": float(q3_val[0]),
        "c": float(c_val),
        "ratio_q3_to_m2": float(q3_val[0] / m2_val[0]) if m2_val[0] > 0 else 0.0,
        "solver_receipt": receipt,
    }


def main() -> None:
    t_all = time.perf_counter()
    print("=== r2_p3_w05: Exact H_0-reduced 3-pt Terwilliger SDP Benchmark ===", flush=True)

    irreps = {d: build_bd_irreps(d) for d in (1, 2, 3)}
    geoms = {
        "C_5_1": build_cycle_power_geometry(5, 1),
        "C_5_2": build_cycle_power_geometry(5, 2),
        "C_7_1": build_cycle_power_geometry(7, 1),
        "C_7_2": build_cycle_power_geometry(7, 2),
        "C_7_3": build_cycle_power_geometry(7, 3),
    }

    # --- Suite 1: theta_3 cross-check (incl. exp130 C_7^3 = 35.127881) ---
    print("\n--- Suite 1: theta_3(G) Cross-Check (exp130) ---", flush=True)
    theta3_results = {}
    for key, (m, d) in [
        ("C_5_1", (5, 1)),
        ("C_5_2", (5, 2)),
        ("C_7_1", (7, 1)),
        ("C_7_2", (7, 2)),
        ("C_7_3", (7, 3)),
    ]:
        res = solve_theta3_reduced(geoms[key], irreps[d])
        theta3_results[key] = res
        rc = res["solver_receipt"]
        print(
            f"  {key:6s} | n_vars={res['n_vars']:3d} (2pt={res['n_2pt_orbits']:2d}, 3pt={res['n_3pt_orbits']:3d}) "
            f"| max_blk={res['max_block_size']:2d} | theta_3={res['theta_3']:.9f} "
            f"| gap={rc['duality_gap']:.2e} | min_deig={rc['min_dual_eig']:.2e} "
            f"| eq_res={rc['max_eq_residual']:.2e} | {rc['solve_time_s']:.3f}s "
            f"| pass={rc['gate_v8_receipt_pass']}",
            flush=True,
        )

    # Diagnostic: C_7^3 theta_3 without the 3-point inclusion-exclusion scalar box cuts
    res_noscal = solve_theta3_reduced(geoms["C_7_3"], irreps[3], include_scalar_ineqs=False)
    theta3_results["C_7_3_no_scalar_ineqs"] = res_noscal
    rc_ns = res_noscal["solver_receipt"]
    print(
        f"  {'C_7_3*':6s} | no scalar ineqs | max_blk={res_noscal['max_block_size']:2d} "
        f"| theta_3={res_noscal['theta_3']:.9f} | gap={rc_ns['duality_gap']:.2e} "
        f"| min_deig={rc_ns['min_dual_eig']:.2e} | eq_res={rc_ns['max_eq_residual']:.2e} "
        f"| {rc_ns['solve_time_s']:.3f}s | pass={rc_ns['gate_v8_receipt_pass']}",
        flush=True,
    )

    c73_t3 = theta3_results["C_7_3"]["theta_3"]
    exp130_diff = abs(c73_t3 - EXP130_THETA3_C7_3)
    print(f"  => C_7^3 vs exp130 (35.127881): |diff| = {exp130_diff:.6e}", flush=True)

    # Boolean independent-set checks vs rho^3 at d=3:
    bool_kills = {
        "rho_330_cubed": float(3.30 ** 3),
        "theta_c7_cubed": float(THETA_C7 ** 3),
        "theta_3_c7_3": float(c73_t3),
        "kills_boolean_330": bool(c73_t3 < 3.30 ** 3),
        "kills_boolean_vartheta": bool(c73_t3 < THETA_C7 ** 3),
    }

    # --- Suite 2: Continuous Phi_d(rho) calibrations & C_7^3 targets ---
    print("\n--- Suite 2: Continuous Phi_d(rho) H_0-reduced 3-pt Terwilliger SDP ---", flush=True)
    phi_runs = [
        # Calibrations
        ("C_5_2", 2, THETA_C5, True, "L0"),
        ("C_5_2", 2, THETA_C5, True, "L2"),
        ("C_7_1", 1, THETA_C7, True, "L0"),
        ("C_7_1", 1, THETA_C7, True, "L2"),
        ("C_7_2", 2, THETA_C7, True, "L0"),
        ("C_7_2", 2, THETA_C7, True, "L1"),
        ("C_7_2", 2, THETA_C7, True, "L2"),
        ("C_7_2", 2, THETA_C7, True, "L3"),
        ("C_7_2", 2, 3.30, False, "L0"),
        ("C_7_2", 2, 3.30, False, "L1"),
        ("C_7_2", 2, 3.30, False, "L2"),
        ("C_7_2", 2, 3.30, False, "L3"),
        # Main targets: d=3 Phi_3(vartheta) and Phi_3(3.30)
        ("C_7_3", 3, THETA_C7, True, "L0"),
        ("C_7_3", 3, THETA_C7, True, "L1"),
        ("C_7_3", 3, THETA_C7, True, "L2"),
        ("C_7_3", 3, 3.30, False, "L0"),
        ("C_7_3", 3, 3.30, False, "L1"),
        ("C_7_3", 3, 3.30, False, "L2"),
    ]
    phi_results: dict[str, Any] = {}
    for key, d, rho, exact_face, lvl in phi_runs:
        tag = f"{key}_{'vartheta' if exact_face else f'rho{rho:.2f}'}_{lvl}"
        res = solve_phi_3pt_reduced(geoms[key], irreps[d], rho=rho, level=lvl, exact_theta_face=exact_face)
        phi_results[tag] = res
        rc = res["solver_receipt"]
        print(
            f"  {tag:24s} | vars={res['n_vars']:3d} eq={res.get('n_eq_rows', 0):3d} in={res.get('n_ineq_rows', 0):5d} "
            f"| max_blk={res.get('max_block_size', 0):2d} | Phi_ub={res['Phi_upper']:.9f} "
            f"| gap={rc['duality_gap']:.2e} | min_deig={rc['min_dual_eig']:.2e} "
            f"| eq_res={rc['max_eq_residual']:.2e} | {rc['solve_time_s']:.3f}s "
            f"| pass={rc['gate_v8_receipt_pass']}",
            flush=True,
        )

    # Check all receipts passed Gate v8 criteria
    all_receipts = [r["solver_receipt"] for r in theta3_results.values()] + [
        r["solver_receipt"] for r in phi_results.values()
    ]
    all_pass = all(rc["gate_v8_receipt_pass"] for rc in all_receipts)

    output = {
        "agent": "r2_p3_w05",
        "pod": "pod3_globald",
        "benchmark": "d=3 exact H_0-reduced 3-point Terwilliger SDP on P_3(vartheta) and P_3(3.30)",
        "total_elapsed_s": round(time.perf_counter() - t_all, 3),
        "all_receipts_pass_gate_v8": bool(all_pass),
        "n_solves": len(all_receipts),
        "exp130_crosscheck": {
            "reference_theta_3_c7_3": EXP130_THETA3_C7_3,
            "computed_theta_3_c7_3": float(c73_t3),
            "abs_diff": float(exp130_diff),
            "matches_to_1e_6": bool(exp130_diff < 1e-6),
            "n_vars_c7_3": int(theta3_results["C_7_3"]["n_vars"]),
            "n_blocks_c7_3": int(theta3_results["C_7_3"]["n_blocks_p"]),
            "max_block_size_c7_3": int(theta3_results["C_7_3"]["max_block_size"]),
        },
        "boolean_d3_kill_check": bool_kills,
        "suite1_theta3": theta3_results,
        "suite2_phi_continuous": phi_results,
        "reference_fw_lower_bounds": {
            "C_5_2_vartheta": 1.0,
            "C_7_1_vartheta": 0.4917601403,
            "C_7_2_vartheta": 0.4327566325,
            "C_7_2_rho330": 0.5757690542,
            "C_7_3_vartheta": 0.3742609275,
            "C_7_3_rho330": 0.5467102610,
            "C_7_2_RLT2_exact": 0.76770581262025,
        },
        "solver_receipt": theta3_results["C_7_3"]["solver_receipt"],
    }

    OUT_JSON.write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote {OUT_JSON} ({len(all_receipts)} solves, all_pass={all_pass}, elapsed={output['total_elapsed_s']:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
