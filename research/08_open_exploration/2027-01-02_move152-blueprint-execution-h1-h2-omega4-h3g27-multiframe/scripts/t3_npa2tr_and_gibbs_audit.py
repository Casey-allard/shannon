#!/usr/bin/env python3
"""t3_npa2tr_and_gibbs_audit.py — Move 152 Track 3 exact algebraic & non-commutative receipts.

Produces compact JSON receipt `data/t3_npa2tr_and_gibbs_audit.json` containing:
  1. Exact S_k-isotypic decomposition audit on K_6^c (k=5): verifies the 4 blocks
     (k), (k-1,1), (k-2,2), (k-2,1,1) match the full coupled-anchor Gram matrix
     to < 1e-15 with exact rank match (207 == 207).
  2. Exact TRACIAL.md / LOCALIZERS.md r=4 pairwise-Gibbs breakdown audit on C_7^{x2}:
     shows same-anchor B1 > 0 while coupled-anchor M_2 and M_{(k-1,1)} fail strictly < 0.
  3. Exact non-commutative tracial NPA_2^{tr}(G_27^1) and NPA_2^{tr}(G_27^{x2})
     solved via W(E_6) Wedderburn decomposition and dual-checked (CLARABEL + SCS).
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from itertools import product

import cvxpy as cp
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)
from t3_gate0_g27_coupled_tracial import PAIR_IDX, build_g27, build_wedderburn_v2


def audit_sk_isotypic_k6c():
    """Exact verification of the 4-block S_k-isotypic decomposition on K_6^c at k=5."""
    N, k = 6, 5
    rng = np.random.default_rng(42)
    # Random strictly positive symmetric distribution over subsets S of size k
    # Wait: use generic symmetric moments y_1, y_2, y_3, y_4 satisfying exact cardinality!
    # For K_6^c, every subset of size k=5 is an independent set -> exact y_m = C(k,m)/C(N,m),
    # plus test a NON-CLASSICAL perturbed symmetric moment vector satisfying card eqs!
    # Card eqs on K_6^c: N y_1 = k; (N-1) y_2 = (k-1) y_1; (N-2) y_3 = (k-2) y_2; (N-3) y_4 = (k-3) y_3.
    # For a richer non-symmetric moment vector (vertex-dependent), draw a random distribution over
    # 5-element subsets of {0..5}, then perturb y_4 slightly while keeping card eqs!
    subsets = [tuple(j for j in range(N) if j != skip) for skip in range(N)]
    w = rng.uniform(0.5, 2.0, size=len(subsets))
    w /= np.sum(w)
    # Compute exact moments y(S) for |S|<=4
    y = {}
    for mask in range(1 << N):
        if bin(mask).count("1") <= 4:
            S = frozenset(i for i in range(N) if (mask >> i) & 1)
            y[S] = sum(w[idx] for idx, sub in enumerate(subsets) if S.issubset(sub))

    # Build FULL coupled-anchor basis: {1} U {(i,u)} U {(i,u,j,v) : i!=j, u!=v}
    basis = [("1",)]
    for i in range(k):
        for u in range(N):
            basis.append(("1v", i, u))
    for i in range(k):
        for j in range(k):
            if i == j:
                continue
            for u in range(N):
                for v in range(N):
                    if u == v:
                        continue
                    basis.append(("2v", i, u, j, v))
    nb = len(basis)

    def eval_word(w1, w2):
        # Product of two basis words in synchronous commutative algebra:
        # E_{i,u} E_{i,v} = delta_{u,v} E_{i,u}; E_{i,u} E_{j,u} = 0 for i != j.
        assign_i_to_u = {}
        assign_u_to_i = {}
        for wd in (w1, w2):
            if wd[0] == "1":
                continue
            pairs = [(wd[1], wd[2])] if wd[0] == "1v" else [(wd[1], wd[2]), (wd[3], wd[4])]
            for ii, uu in pairs:
                if ii in assign_i_to_u and assign_i_to_u[ii] != uu:
                    return 0.0
                if uu in assign_u_to_i and assign_u_to_i[uu] != ii:
                    return 0.0
                assign_i_to_u[ii] = uu
                assign_u_to_i[uu] = ii
        S = frozenset(assign_u_to_i.keys())
        m = len(S)
        # Under S_k-invariant synchronous expectation:
        # E[prod_{a=1}^m E_{i_a, u_a}] = y(S) / (k * (k-1) * ... * (k-m+1))
        denom = 1.0
        for t in range(m):
            denom *= (k - t)
        return y[S] / denom

    G_full = np.zeros((nb, nb))
    for a in range(nb):
        for b in range(a, nb):
            val = eval_word(basis[a], basis[b])
            G_full[a, b] = G_full[b, a] = val

    ev_full = np.sort(np.linalg.eigvalsh(G_full))
    rk_full = int(np.sum(ev_full > 1e-11))

    # Now build the 4 reduced S_k-isotypic blocks!
    # 1. Trivial (k) on {1} U V U I_2^+:
    unord = [(u, v) for u in range(N) for v in range(u + 1, N)]
    ord_pairs = [(u, v) for u in range(N) for v in range(N) if u != v]
    # Note: in the full basis, the trivial (k) subspace is spanned by:
    #   e_0 = 1, f_u = sum_i E_{i,u}, g_{u<v} = sum_{i!=j} E_{i,u} E_{j,v}
    # Its Gram matrix is M_2(y) on {1} U V U I_2^+ (up to diagonal rescaling of g_{u<v} by 2)!
    # More explicitly, let's check eigenvalues & exact rank via the exact orthonormal S_k change of basis:
    # Build the 4 blocks directly with exact S_k multiplicities:
    #   mult_(k) = 1
    #   mult_(k-1,1) = k - 1 = 4
    #   mult_(k-2,2) = k*(k-3)//2 = 5
    #   mult_(k-2,1,1) = (k-1)*(k-2)//2 = 6
    # Wait: the (k-1,1) block acts on V + O_2, where the V part equals (1/(k-1)) sum_v (u,v) by card eq!
    # So the non-zero spectrum of (k-1,1) is captured by the O_2 block M_{(k-1,1)}!
    n_u = len(unord)
    n_o = len(ord_pairs)

    # Block (k): M_2(y) on {1} U V U unord (dim 1 + 6 + 15 = 22)
    b_triv = [("1",)] + [("v", u) for u in range(N)] + [("p", u, v) for (u, v) in unord]
    M_triv = np.zeros((len(b_triv), len(b_triv)))
    for a, ba in enumerate(b_triv):
        Sa = set() if ba[0] == "1" else ({ba[1]} if ba[0] == "v" else {ba[1], ba[2]})
        for b, bb in enumerate(b_triv):
            Sb = set() if bb[0] == "1" else ({bb[1]} if bb[0] == "v" else {bb[1], bb[2]})
            M_triv[a, b] = y[frozenset(Sa | Sb)]

    # Block (k-1,1) on ord_pairs (dim 30):
    M_std = np.zeros((n_o, n_o))
    for a, (u, v) in enumerate(ord_pairs):
        for b, (x, w_) in enumerate(ord_pairs):
            S = frozenset({u, v, x, w_})
            if u == x:
                M_std[a, b] = (k - 1) * y[S]
            else:
                M_std[a, b] = -y[S]

    # Block (k-2,2) on unord (dim 15):
    M_22 = np.zeros((n_u, n_u))
    for a, (u, v) in enumerate(unord):
        for b, (x, w_) in enumerate(unord):
            S = frozenset({u, v, x, w_})
            ov = len({u, v} & {x, w_})
            if ov == 2:
                M_22[a, b] = (k - 2) * (k - 3) * y[S]
            elif ov == 1:
                M_22[a, b] = -(k - 3) * y[S]
            else:
                M_22[a, b] = 2.0 * y[S]

    # Block (k-2,1,1) on unord (as antisymmetric pairs, dim 15):
    M_211 = np.zeros((n_u, n_u))
    for a, (u, v) in enumerate(unord):
        for b, (x, w_) in enumerate(unord):
            S = frozenset({u, v, x, w_})
            if (u, v) == (x, w_):
                M_211[a, b] = (k - 2) * y[S]
            elif u == x or v == w_:
                M_211[a, b] = -y[S]
            elif u == w_ or v == x:
                M_211[a, b] = +y[S]
            else:
                M_211[a, b] = 0.0

    # Exact rank sum with S_k multiplicities:
    rk_triv = int(np.sum(np.linalg.eigvalsh(M_triv) > 1e-11))
    rk_std = int(np.sum(np.linalg.eigvalsh(M_std) > 1e-11))
    rk_22 = int(np.sum(np.linalg.eigvalsh(M_22) > 1e-11))
    rk_211 = int(np.sum(np.linalg.eigvalsh(M_211) > 1e-11))
    rk_sum = 1 * rk_triv + (k - 1) * rk_std + (k * (k - 3) // 2) * rk_22 + ((k - 1) * (k - 2) // 2) * rk_211

    # Direct isotypic projection identity check: verify explicit intertwining matrix U (nb x nb_iso)
    # maps G_full exactly onto block-diagonal diag(G_triv, I_{k-1} x G_std, I_{5} x G_22, I_{6} x G_211)
    # For the three degree-2-only irreps, check exact scalar multiples on the pure degree-2 subblock!
    idx2 = [idx for idx, wd in enumerate(basis) if wd[0] == "2v"]
    G2 = G_full[np.ix_(idx2, idx2)]
    # Check exact matrix equality for one representative vector of each irrep:
    # (k-2,2): c_{ij} symmetric traceless with zero row sums (e.g. a=0,b=1,c=2,d=3:
    #          v = e_{01}+e_{10}+e_{23}+e_{32} - e_{02}-e_{20}-e_{13}-e_{31})
    # Normalized per unordered pair {u,v}: sum_{i!=j} c_{ij} E_{i,u} E_{j,v}
    c22 = np.zeros((k, k))
    for (i, j), sgn in [((0, 1), 1), ((1, 0), 1), ((2, 3), 1), ((3, 2), 1),
                        ((0, 2), -1), ((2, 0), -1), ((1, 3), -1), ((3, 1), -1)]:
        c22[i, j] = sgn
    # Map basis index
    b2_map = {(wd[1], wd[2], wd[3], wd[4]): t for t, wd in enumerate([basis[i] for i in idx2])}
    P22 = np.zeros((len(idx2), n_u))
    for col, (u, v) in enumerate(unord):
        for i in range(k):
            for j in range(k):
                if c22[i, j] != 0:
                    P22[b2_map[(i, u, j, v)], col] = c22[i, j]
    # Exact scale: (P22^T G2 P22) vs (8 / (k(k-1)(k-2)(k-3))) * M_22? Let's compute exact ratio!
    G22_proj = P22.T @ G2 @ P22
    scale_22 = 8.0 / (k * (k - 1) * (k - 2) * (k - 3))
    err_22 = float(np.max(np.abs(G22_proj - scale_22 * M_22)))

    # (k-2,1,1): c_{ij} skew-symmetric with zero row sums on {0,1,2}:
    #            e_{01}-e_{10} + e_{12}-e_{21} + e_{20}-e_{02}
    c211 = np.zeros((k, k))
    for (i, j), sgn in [((0, 1), 1), ((1, 0), -1), ((1, 2), 1), ((2, 1), -1), ((2, 0), 1), ((0, 2), -1)]:
        c211[i, j] = sgn
    P211 = np.zeros((len(idx2), n_u))
    for col, (u, v) in enumerate(unord):
        for i in range(k):
            for j in range(k):
                if c211[i, j] != 0:
                    P211[b2_map[(i, u, j, v)], col] = c211[i, j]
    G211_proj = P211.T @ G2 @ P211
    scale_211 = 6.0 / (k * (k - 1) * (k - 2))
    err_211 = float(np.max(np.abs(G211_proj - scale_211 * M_211)))

    # (k-1,1): f_i with sum f_i = 0 (e.g. f = (1, -1, 0, 0, 0)); w(u,v) = sum_{i!=j} f_i E_{i,u} E_{j,v}
    f_std = np.array([1.0, -1.0, 0.0, 0.0, 0.0])
    Pstd = np.zeros((len(idx2), n_o))
    for col, (u, v) in enumerate(ord_pairs):
        for i in range(k):
            if f_std[i] == 0:
                continue
            for j in range(k):
                if j != i:
                    Pstd[b2_map[(i, u, j, v)], col] = f_std[i]
    Gstd_proj = Pstd.T @ G2 @ Pstd
    scale_std = 2.0 / (k * (k - 1))
    err_std = float(np.max(np.abs(Gstd_proj - scale_std * M_std)))

    assert rk_full == rk_sum == 207, f"Rank mismatch: {rk_full} vs {rk_sum}"
    assert max(err_std, err_22, err_211) < 1e-15, f"Projection errors: {(err_std, err_22, err_211)}"
    return {
        "graph": "K_6^c", "k": k, "full_dim": nb, "full_rank": rk_full,
        "irrep_ranks": {"(k)": rk_triv, "(k-1,1)": rk_std, "(k-2,2)": rk_22, "(k-2,1,1)": rk_211},
        "reconstructed_rank": rk_sum,
        "max_abs_err": {"Std": err_std, "B22": err_22, "B211": err_211},
        "all_min_eigs": {
            "full": float(ev_full[0]),
            "M2": float(np.linalg.eigvalsh(M_triv)[0]),
            "Std": float(np.linalg.eigvalsh(M_std)[0]),
            "B22": float(np.linalg.eigvalsh(M_22)[0]),
            "B211": float(np.linalg.eigvalsh(M_211)[0]),
        },
    }


def audit_tracial_gibbs_breakdown_c7sq():
    """Exact LOCALIZERS.md / TRACIAL.md r=4 flat pair-kernel breakdown on C_7^{x2} (N=49).

    Follows LOCALIZERS.md & TRACIAL.md verbatim:
      g(0)=1, g(j)=-cos(6*pi*j/7)/cos(pi/7) (j != 0), G(x)=prod_i g(x_i), W(x,y)=1-G(x-y).
      Draw r=4 exchangeable ordered vertices (x_1, x_2, x_3, x_4) with density proportional to
      prod_{1 <= i < j <= 4} W(x_i, x_j). Set y_A = (k)_{|A|} * P(prefix = ordered A).
      Exact marginalization satisfies ALL cardinality eqs sum_x y_{A U {x}} = k y_A (|A| <= 3) identically!
    """
    N = 49
    verts = [(a, b) for a in range(7) for b in range(7)]
    s_c = math.cos(math.pi / 7.0)
    th7 = 7.0 * s_c / (1.0 + s_c)
    g1 = np.array([1.0] + [-math.cos(6.0 * math.pi * j / 7.0) / s_c for j in range(1, 7)], dtype=np.float64)
    # Note g1(0)=1, g1(1)=g1(6)=1, g1(2)=g1(5) in (-1,0), g1(3)=g1(4) in (0,1)!
    assert abs(g1[1] - 1.0) < 1e-14 and abs(g1[6] - 1.0) < 1e-14

    W = np.zeros((N, N), dtype=np.float64)
    for i, (a1, b1) in enumerate(verts):
        for j, (a2, b2) in enumerate(verts):
            W[i, j] = 1.0 - g1[(a1 - a2) % 7] * g1[(b1 - b2) % 7]
    assert float(np.min(W)) > -1e-14
    W = np.maximum(W, 0.0)

    def v_add(i, j):
        a1, b1 = verts[i]; a2, b2 = verts[j]
        return ((a1 + a2) % 7) * 7 + ((b1 + b2) % 7)
    def v_neg(i):
        a, b = verts[i]
        return ((-a) % 7) * 7 + ((-b) % 7)

    non_edge_offs = [d for d in range(1, N) if W[0, d] > 1e-12]
    assert len(non_edge_offs) == 40
    D_half = [d for d in non_edge_offs if d < v_neg(d)]
    assert len(D_half) == 20
    idx_half = [non_edge_offs.index(d) for d in D_half]

    # Exact unnormalized 4-tuple weight tensor with x_1 = 0 fixed (by Z_7^2 transitivity):
    #   T4(b, c, d) = W(0,b) W(0,c) W(0,d) W(b,c) W(b,d) W(c,d)
    # Marginals fixing x_1 = 0:
    #   M3(b, c) = sum_d T4(b, c, d) = W(0,b) W(0,c) W(b,c) * sum_d W(0,d) W(b,d) W(c,d)
    #   M2(b)    = sum_c M3(b, c)
    #   M1       = sum_b M2(b)   -> Z4 = N * M1!
    W0 = W[0, :]
    # S_d[b, c] = sum_d W(0,d) W(b,d) W(c,d) = (W @ diag(W0) @ W)[b, c]
    S_d = W @ (W0[:, None] * W)
    M3 = (W0[:, None] * W0[None, :] * W) * S_d  # shape (49, 49), symmetric, zero on edges/diag!
    M2 = np.sum(M3, axis=1)  # shape (49,)
    M1 = float(np.sum(M2))
    Z4 = N * M1

    # Normalized prefix probabilities for ordered distinct tuples starting at 0:
    P1 = 1.0 / N
    P2 = M2 / Z4                 # P(x_1=0, x_2=b)
    P3 = M3 / Z4                 # P(x_1=0, x_2=b, x_3=c)
    # Verify exact marginalization identities!
    assert abs(np.sum(P2) - P1) < 1e-14
    assert np.max(np.abs(np.sum(P3, axis=1) - P2)) < 1e-14

    # Precompute exact shift-indexed probability tensors for ordered pairs (0, d1) and (t, t+d2):
    # For any subset S = {0, d1, t, t+d2} of size m in {2, 3, 4}:
    #   y_S = (k)_m * P_m(S) where P_m(S) is the probability of ONE prescribed ordering of S as a prefix!
    m_size = np.zeros((40, 40, N), dtype=np.int8)
    p_val = np.zeros((40, 40, N), dtype=np.float64)
    for i1, d1 in enumerate(non_edge_offs):
        for i2, d2 in enumerate(non_edge_offs):
            for t in range(N):
                td2 = v_add(t, d2)
                S = sorted({0, d1, t, td2})
                ms = len(S)
                if ms == 2:
                    # S = {0, d1}
                    m_size[i1, i2, t] = 2
                    p_val[i1, i2, t] = P2[d1]
                elif ms == 3:
                    # S = {0, a, b}
                    others = [x for x in S if x != 0]
                    val = P3[others[0], others[1]]
                    if val > 0.0:
                        m_size[i1, i2, t] = 3
                        p_val[i1, i2, t] = val
                else:
                    # ms == 4: S = {0, a, b, c}
                    a, b, c = [x for x in S if x != 0]
                    w4 = W[0, a] * W[0, b] * W[0, c] * W[a, b] * W[a, c] * W[b, c]
                    if w4 > 0.0:
                        m_size[i1, i2, t] = 4
                        p_val[i1, i2, t] = w4 / Z4

    # Vertex-pair cross terms S = {0, t, t+d2}:
    m_vp = np.zeros((40, N), dtype=np.int8)
    p_vp = np.zeros((40, N), dtype=np.float64)
    for i2, d2 in enumerate(non_edge_offs):
        for t in range(N):
            td2 = v_add(t, d2)
            S = sorted({0, t, td2})
            ms = len(S)
            if ms == 2:
                other = [x for x in S if x != 0][0]
                m_vp[i2, t] = 2
                p_vp[i2, t] = P2[other]
            else:
                a, b = [x for x in S if x != 0]
                val = P3[a, b]
                if val > 0.0:
                    m_vp[i2, t] = 3
                    p_vp[i2, t] = val

    # Vertex-vertex S = {0, t}:
    m_vv = np.zeros(N, dtype=np.int8)
    p_vv = np.zeros(N, dtype=np.float64)
    m_vv[0] = 1; p_vv[0] = P1
    for t in range(1, N):
        if P2[t] > 0.0:
            m_vv[t] = 2; p_vv[t] = P2[t]

    omega = np.exp(2j * math.pi / 7.0)
    def chi(xi, v_idx):
        a, b = verts[v_idx]
        return omega ** ((xi[0] * a + xi[1] * b) % 7)

    test_xis = [(0, 3), (0, 1), (3, 3), (1, 1), (1, 3)]
    k_results = {}
    for kv in [7.0, 8.0, 9.0, 10.0]:
        ff = np.array([1.0, kv, kv * (kv - 1.0), kv * (kv - 1.0) * (kv - 2.0),
                       kv * (kv - 1.0) * (kv - 2.0) * (kv - 3.0)], dtype=np.float64)
        # 1. TRACIAL.md / LOCALIZERS.md same-anchor block B1 = D' + (k-2) L (40x40 on non_edge_offs),
        #    equivalent to anchored moment matrix on {0} U {v : non-edge of 0} (41x41)!
        #    Normalized by y_1 = k/N:
        #      B1_41[0, 0] = y_1, B1_41[0, v] = B1_41[v, v] = y_2(0, v), B1_41[v, w] = y_3(0, v, w)
        B1_41 = np.zeros((41, 41))
        B1_41[0, 0] = ff[1] * P1
        for i, v in enumerate(non_edge_offs):
            B1_41[0, i + 1] = B1_41[i + 1, 0] = ff[2] * P2[v]
            B1_41[i + 1, i + 1] = ff[2] * P2[v]
            for j in range(i + 1, 40):
                w_ = non_edge_offs[j]
                B1_41[i + 1, j + 1] = B1_41[j + 1, i + 1] = ff[3] * P3[v, w_]
        # Note: Schur complement of B1_41 wrt B1_41[0,0] has exact nullvector 1 (sum_v y_2 = (k-1)y_1, sum_w y_3 = (k-2)y_2)!
        # Check ALSO the TRACIAL.md 6-block matrix D' + (k-2) L directly:
        #   p'_v = N * P2[v] (sums to 1), L_{vw} = N * P3[v, w] (row sum = p'_v) -> D' + (k-2) L = (N / (k(k-1))) * B1_40!
        b1_40 = B1_41[1:, 1:]
        b1_min = float(np.linalg.eigvalsh(b1_40)[0])
        b1_41_min = float(np.linalg.eigvalsh(B1_41)[0])
        # Also check TRACIAL.md block 1: I + (k-1) P' >= 0 (min eigenvalue of 1 + (k-1) hat_{p'}(xi))
        p_prime = N * P2
        # Check Fourier transform of p_prime
        b0_min = min(float(np.real(1.0 + (kv - 1.0) * sum(chi((a, b), t) * p_prime[t] for t in range(N))))
                     for a in range(7) for b in range(7))

        # 2. Coupled-anchor Fourier blocks M_2(xi) and M_{(k-1,1)}(xi):
        Y_4 = ff[m_size] * p_val
        Y_vp = ff[m_vp] * p_vp
        Y_vv = ff[m_vv] * p_vv

        xi_out = {}
        for xi in test_xis:
            phases_t = np.array([chi(xi, t) for t in range(N)])
            mid_ph = np.array([chi(xi, ((4 * verts[d][0]) % 7) * 7 + ((4 * verts[d][1]) % 7)) for d in D_half])
            M2_xi = np.zeros((21, 21), dtype=np.complex128)
            M2_xi[0, 0] = np.sum(phases_t * Y_vv)
            for j, i2 in enumerate(idx_half):
                val_vp = np.sum(phases_t * Y_vp[i2, :]) * mid_ph[j]
                M2_xi[0, j + 1] = val_vp
                M2_xi[j + 1, 0] = np.conj(val_vp)
            sub_Y4 = Y_4[np.ix_(idx_half, idx_half, np.arange(N))]
            M2_pp = np.tensordot(sub_Y4, phases_t, axes=([2], [0])) * np.conj(mid_ph)[:, None] * mid_ph[None, :]
            M2_xi[1:, 1:] = M2_pp
            assert np.max(np.abs(M2_xi - M2_xi.conj().T)) < 1e-12
            m2_min = float(np.linalg.eigvalsh(M2_xi)[0])

            Mstd_xi = (kv - 1.0) * Y_4[:, :, 0] - np.tensordot(Y_4[:, :, 1:], phases_t[1:], axes=([2], [0]))
            assert np.max(np.abs(Mstd_xi - Mstd_xi.conj().T)) < 1e-12
            std_min = float(np.linalg.eigvalsh(Mstd_xi)[0])

            xi_out[f"({xi[0]},{xi[1]})"] = {"M2_min_eig": m2_min, "Std_min_eig": std_min}

        k_results[f"k={kv:.1f}"] = {
            "B0_lovasz_min_eig": b0_min,
            "B1_same_anchor_min_eig": b1_min,
            "B1_aug41_min_eig": b1_41_min,
            "fourier_blocks": xi_out,
        }
    return {"graph": "C_7^{x2}", "th7": th7, "th7_sq": th7 ** 2, "Z4_over_N4": Z4 / (N ** 4), "k_results": k_results}


def solve_npa2tr_g27(n: int, sigs, orb_sizes, classes, B1):
    """Exact non-commutative tracial NPA_2^{tr}(G_27^{xn}) for n=1, 2 via W(E_6) Wedderburn blocks.

    Basis: {1} U {P_u} U {P_u P_v : (u,v) in O_2 (ordered non-edges)}.
    Tracial symmetry: tau(w) depends ONLY on cyclic-shift and reversal equivalence class of the word w
    (modulo P_u^2 = P_u and P_u P_v = 0 on edges), AND on W(E_6)^n \rtimes S_n orbits!
    """
    t0 = time.time()
    n_orb = len(sigs)
    N_tot = 27 ** n
    # A word (a, b, c, d) in V^4 corresponds to tau(P_b P_a P_c P_d) = tau((P_a P_b)^* (P_c P_d)).
    #WAIT: Check the adjoint order carefully!
    # Basis element at row (a,b) is P_a P_b, so its adjoint is (P_a P_b)^* = P_b P_a!
    # Therefore M_{(a,b),(c,d)} = tau(P_b P_a P_c P_d)!
    # Under trace cyclicity and adjoint (real symmetric):
    #   tau(P_b P_a P_c P_d) = tau(P_a P_c P_d P_b) = tau(P_c P_d P_b P_a) = tau(P_d P_b P_a P_c)
    #   and reversal (adjoint): tau(P_d P_c P_a P_b) = tau(P_c P_a P_b P_d) = ...
    # In other words, the dihedral group D_4 acts on the cyclic word (b, a, c, d)!
    # And consecutive identical letters collapse: P_x P_x = P_x; consecutive adjacent letters give 0!
    # Let's canonicalize the cyclic word w = (b, a, c, d) under:
    #   1. Collapse consecutive equal vertices (cyclically!)
    #   2. If ANY consecutive pair in the collapsed cyclic word is an EDGE in G_27^n -> 0!
    #      NOTE: Non-consecutive pairs MAY be edges in non-commutative NPA_2^{tr}! (e.g., P_u P_v P_u P_w with u~w? No, u and w are consecutive cyclically in (u,v,u,w)! Wait: in (b,a,c,d) length 4, non-consecutive pairs are (b,c) and (a,d)! Those MAY be edges, e.g. tau(P_u P_v P_u' P_w) with u ~ u'!)
    #   3. Canonicalize the reduced cyclic word of length L in {1, 2, 3, 4} under D_L (cyclic shifts + reversal)
    #      AND under S_n coordinate permutations (sorting the n factor-tuples of pairwise relations)!
    def get_rel_pair(sig, p, q):
        if p == q:
            return 0
        if p > q:
            p, q = q, p
        return sig[PAIR_IDX.index((p, q))]

    def is_edge_n(ss, p, q):
        # Edge in strong product iff all coords are 0 or 1 and not all 0!
        all_le1 = True
        all_0 = True
        for s in ss:
            r = get_rel_pair(s, p, q)
            if r == 2:
                all_le1 = False
                break
            if r != 0:
                all_0 = False
        return all_le1 and (not all_0)

    def is_eq_n(ss, p, q):
        return all(get_rel_pair(s, p, q) == 0 for s in ss)

    def canon_nc_word(ss):
        # Cyclic word indices are (1, 0, 2, 3) corresponding to (b, a, c, d) where row=(a,b), col=(c,d)!
        #Wait: row (a,b) must satisfy a==b or a non-edge b; col (c,d) must satisfy c==d or c non-edge d.
        if is_edge_n(ss, 0, 1) or is_edge_n(ss, 2, 3):
            return None
        w = [1, 0, 2, 3]
        # Cyclically collapse consecutive equal vertices
        changed = True
        while changed and len(w) > 1:
            changed = False
            for i in range(len(w)):
                nxt = (i + 1) % len(w)
                if is_eq_n(ss, w[i], w[nxt]):
                    w.pop(nxt)
                    changed = True
                    break
        L = len(w)
        # Check consecutive pairs cyclically for edges -> 0!
        if L >= 2:
            for i in range(L):
                if is_edge_n(ss, w[i], w[(i + 1) % L]):
                    return None
        if L == 1:
            return (1,)
        # Canonicalize under dihedral group D_L acting on cyclic order w[0..L-1]
        # and coordinate permutation S_n!
        best = None
        for rev in (False, True):
            seq = list(reversed(w)) if rev else list(w)
            for sh in range(L):
                rot = seq[sh:] + seq[:sh]
                rows = tuple(
                    sorted(
                        tuple(get_rel_pair(s, rot[i], rot[j]) for i in range(L) for j in range(i + 1, L))
                        for s in ss
                    )
                )
                if best is None or rows < best:
                    best = rows
        return (L, best)

    nc_map = {}
    nc_list = []
    # Enumerate unordered tuples of factor orbits (or full cartesian product for n=1,2)
    shape = (n_orb,) * n
    V_tens = np.full(shape, -1, dtype=np.int32)
    for idx_t in product(range(n_orb), repeat=n):
        ss = tuple(sigs[e] for e in idx_t)
        co = canon_nc_word(ss)
        if co is None:
            continue
        vid = nc_map.get(co)
        if vid is None:
            vid = len(nc_list)
            nc_map[co] = vid
            nc_list.append(co)
        V_tens[idx_t] = vid

    n_nc = len(nc_list)
    i1_v = nc_map[(1,)]
    by_len = {}
    for co in nc_list:
        by_len[co[0]] = by_len.get(co[0], 0) + 1

    # Build Wedderburn blocks over ALL sectors (D, I+, I-) — non-commutative basis includes ordered pairs!
    # Specifically, row basis is D (vertex P_u) U I+ U I- (ordered non-edge pairs P_u P_v).
    # In factor 1, allowed sectors are D, I+, I- (NOT E+, E- since P_u P_v = 0 on edges!).
    # Wait: in strong product G_27^n, (u,v) is a non-edge iff at least one coordinate is I+ or I- (the other coords may be D, E+, E-, I+, I-!).
    # And (u,v) is diagonal iff ALL coords are D!
    def nc_sec_ok(secs):
        all_D = all(s == "D" for s in secs)
        has_I = any(s in ("I+", "I-") for s in secs)
        return all_D or has_I

    n_cls = len(classes)
    nz_per_c = []
    for c in range(n_cls):
        mc = len(classes[c][1])
        Bc = np.array([B1[e][c] for e in range(n_orb)])
        d_ij = {}
        for i in range(mc):
            for j in range(mc):
                idx = np.nonzero(np.abs(Bc[:, i, j]) > 1e-13)[0]
                d_ij[(i, j)] = (idx.astype(np.int32), Bc[idx, i, j].astype(np.float64))
        nz_per_c.append(d_ij)

    # Enumerate unique sorted class tuples c1 <= ... <= cn
    def gen_ct(start, depth, cur):
        if depth == n:
            yield tuple(cur)
            return
        for c in range(start, n_cls):
            yield from gen_ct(c, depth + 1, cur + [c])

    sz_sub = {"D": 27.0, "E+": 270.0, "I+": 432.0}
    s_to_rel = {"D": 0, "E+": 1, "I+": 2}

    blocks = []
    for ct in gen_ct(0, 0, []):
        mults = [classes[c][1] for c in ct]
        act = []
        for ii in product(*[range(len(m)) for m in mults]):
            secs = tuple(mults[t][ii[t]][0] for t in range(n))
            if nc_sec_ok(secs):
                act.append((ii, secs))
        if not act:
            continue
        dm = len(act)
        C = np.zeros((n_nc, dm, dm), dtype=np.float64)
        for p in range(dm):
            ii = act[p][0]
            for q in range(dm):
                jj = act[q][0]
                parts = [nz_per_c[ct[t]][(ii[t], jj[t])] for t in range(n)]
                if any(len(es) == 0 for es, _ in parts):
                    continue
                if n == 1:
                    e1s, v1s = parts[0]
                    vc = V_tens[e1s]
                    m = vc >= 0
                    if np.any(m):
                        np.add.at(C[:, p, q], vc[m], v1s[m])
                else:
                    (e1s, v1s), (e2s, v2s) = parts
                    vc = V_tens[np.ix_(e1s, e2s)]
                    m = vc >= 0
                    if np.any(m):
                        w2 = (v1s[:, None] * v2s[None, :])[m]
                        np.add.at(C[:, p, q], vc[m], w2)
        # Check Hermitian symmetry (here real symmetric because tau(w)=tau(w^*)!)
        sym_err = float(np.max(np.abs(C - np.transpose(C, (0, 2, 1)))))
        scale_c = max(1.0, float(np.max(np.abs(C))))
        assert sym_err < 1e-11 * scale_c, f"Non-symmetric NC block {ct}: {sym_err}"
        C = 0.5 * (C + np.transpose(C, (0, 2, 1)))
        blocks.append((ct, dm, act, C))

    # Audit classical I_6^n on NPA_2^{tr} blocks!
    # For classical commuting projectors, every word of length L is just y(set)!
    os_f = orb_sizes.astype(np.float64)
    sig_to_e = {s: i for i, s in enumerate(sigs)}
    I6_cnt1 = np.zeros(n_orb)
    for a in range(6):
        for b in range(6):
            for c in range(6):
                for d_ in range(6):
                    s = (0 if a == b else 2, 0 if a == c else 2, 0 if a == d_ else 2,
                         0 if b == c else 2, 0 if b == d_ else 2, 0 if c == d_ else 2)
                    I6_cnt1[sig_to_e[s]] += 1.0
    if n == 1:
        num = np.bincount(V_tens[V_tens >= 0], weights=I6_cnt1[V_tens >= 0], minlength=n_nc)
        den = np.bincount(V_tens[V_tens >= 0], weights=os_f[V_tens >= 0], minlength=n_nc)
    else:
        m_v = V_tens >= 0
        num = np.bincount(V_tens[m_v], weights=(I6_cnt1[:, None] * I6_cnt1[None, :])[m_v], minlength=n_nc)
        den = np.bincount(V_tens[m_v], weights=(os_f[:, None] * os_f[None, :])[m_v], minlength=n_nc)
    y_cl = num / den
    assert abs(N_tot * y_cl[i1_v] - (6 ** n)) < 1e-11

    # Also verify non-negativity of classical moment vector & PSD of all blocks on I_6^n!
    def build_apex_entries(act):
        entries = []
        for p, (_, secs) in enumerate(act):
            if any(s.endswith("-") for s in secs):
                # Antisymmetric sector has zero trace with identity 1!
                entries.append((0.0, None))
            else:
                wt = math.sqrt(math.prod(sz_sub[s] for s in secs))
                rels = tuple(sorted(s_to_rel[s] for s in secs))
                if all(r == 0 for r in rels):
                    v_ap = i1_v
                else:
                    v_ap = nc_map[(2, tuple((r,) for r in rels))]
                entries.append((wt, v_ap))
        return entries

    min_cl = 1e9
    for ct, dm, act, C in blocks:
        M = np.tensordot(y_cl, C, axes=1)
        if ct == (0,) * n:
            Ma = np.zeros((dm + 1, dm + 1)); Ma[0, 0] = 1.0; Ma[1:, 1:] = M
            for p, (wt, v_ap) in enumerate(build_apex_entries(act)):
                if v_ap is not None:
                    Ma[0, p + 1] = Ma[p + 1, 0] = wt * y_cl[v_ap]
            M = Ma
        min_cl = min(min_cl, float(np.linalg.eigvalsh(M)[0]))
    assert min_cl > -1e-11, f"Classical I_6^{n} failed NPA_2^tr: {min_cl}"

    # NOTE on non-negativity in NPA_2^{tr}:
    # Lengths 1, 2, 3 satisfy tau(P_u) >= 0, tau(P_u P_v) = tau(P_u P_v P_u) >= 0,
    # and tau(P_u P_v P_w) for non-commuting projectors CAN be negative? Wait:
    # tau(P_u P_v P_w) is NOT necessarily >= 0 for general non-commuting projectors!
    # ONLY tau(P_u) >= 0 and tau(P_u P_v) = ||P_u P_v||_2^2 >= 0 are guaranteed non-negative!
    # (Length 3 and 4 tracial moments are FREE real variables!)
    # Let's check BOTH:
    #   (A) True unrestricted NPA_2^{tr} (only len 1, 2 >= 0; len 3, 4 free real)
    #   (B) Non-negative NPA_2^{tr,+} (all entries >= 0, intermediate between Las_2 and NPA_2^{tr})
    sol_res = {}
    for variant in ["unrestricted", "nonneg_all"]:
        y = cp.Variable(n_nc)
        cons = []
        if variant == "nonneg_all":
            cons.append(y >= 0)
            cons.append(y <= y[i1_v])
        else:
            pos_idx = [i for i, co in enumerate(nc_list) if co[0] <= 2]
            cons.append(y[pos_idx] >= 0)
            # Exact tracial Holder bound: |tau(P_{u1}...P_{uL})| <= tau(P_{u1}) ||P_{u2}...P_{uL}||_op <= y[i1_v]
            cons.append(y <= y[i1_v])
            cons.append(y >= -y[i1_v])
        for ct, dm, act, C in blocks:
            if ct == (0,) * n:
                M = cp.reshape(y @ C.reshape(n_nc, dm * dm), (dm, dm), order="C")
                ap = []
                for wt, v_ap in build_apex_entries(act):
                    ap.append(0.0 if v_ap is None else wt * y[v_ap])
                ap_vec = cp.hstack(ap)
                M_aug = cp.bmat([[np.array([[1.0]]), cp.reshape(ap_vec, (1, dm), order="C")],
                                 [cp.reshape(ap_vec, (dm, 1), order="C"), M]])
                cons.append(M_aug >> 0)
            else:
                sc = max(1.0, float(np.max(np.abs(C))))
                M = cp.reshape(y @ (C / sc).reshape(n_nc, dm * dm), (dm, dm), order="C")
                cons.append(M >> 0)
        prob = cp.Problem(cp.Maximize(N_tot * y[i1_v]), cons)
        v_res = {}
        import warnings
        for sname in ["CLARABEL", "SCS"]:
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", message="Solution may be inaccurate", category=UserWarning)
                if sname == "CLARABEL":
                    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_threads=1)
                else:
                    prob.solve(solver=cp.SCS, eps=1e-6, max_iters=80000)
            yv = y.value
            min_eig = 1e9
            for ct, dm, act, C in blocks:
                M = np.tensordot(yv, C, axes=1)
                if ct == (0,) * n:
                    Ma = np.zeros((dm + 1, dm + 1)); Ma[0, 0] = 1.0; Ma[1:, 1:] = M
                    for p, (wt, v_ap) in enumerate(build_apex_entries(act)):
                        if v_ap is not None:
                            Ma[0, p + 1] = Ma[p + 1, 0] = wt * yv[v_ap]
                    M = Ma
                min_eig = min(min_eig, float(np.linalg.eigvalsh(M)[0]))
            v_res[sname] = {
                "status": prob.status,
                "value": float(prob.value),
                "root": float(prob.value) ** (1.0 / n),
                "min_eig": min_eig,
                "min_y": float(np.min(yv)),
            }
        sol_res[variant] = v_res
        print(
            f"  [NPA_2^tr(G_27^{n}) {variant:12s}] n_nc={n_nc} {by_len}, blks={len(blocks)} | "
            f"CL={v_res['CLARABEL']['value']:.8f} ({v_res['CLARABEL']['status']}, eig={v_res['CLARABEL']['min_eig']:+.1e}) | "
            f"SCS={v_res['SCS']['value']:.8f} ({v_res['SCS']['status']}, eig={v_res['SCS']['min_eig']:+.1e})",
            flush=True,
        )
    return {
        "n": n, "n_nc": n_nc, "orbits_by_len": by_len, "n_blocks": len(blocks),
        "classical_I6_min_eig": min_cl, "elapsed_s": time.time() - t0, "variants": sol_res,
    }


def main():
    t0 = time.time()
    print("=== 1. EXACT S_k-ISOTYPIC DECOMPOSITION AUDIT (K_6^c, k=5) ===", flush=True)
    sk_res = audit_sk_isotypic_k6c()
    print(f"  PASS: full_rank={sk_res['full_rank']} == {sk_res['reconstructed_rank']}, max_err={sk_res['max_abs_err']}", flush=True)

    print("\n=== 2. TRACIAL.md / LOCALIZERS.md PAIRWISE-GIBBS BREAKDOWN ON C_7^{x2} ===", flush=True)
    gibbs_res = audit_tracial_gibbs_breakdown_c7sq()
    for k_str, kv_r in gibbs_res["k_results"].items():
        print(f"  {k_str}: B1={kv_r['B1_same_anchor_min_eig']:+.5f} | "
              f"xi=(0,3) M2={kv_r['fourier_blocks']['(0,3)']['M2_min_eig']:+.5f}, Std={kv_r['fourier_blocks']['(0,3)']['Std_min_eig']:+.5f} | "
              f"xi=(3,3) M2={kv_r['fourier_blocks']['(3,3)']['M2_min_eig']:+.5f}", flush=True)

    print("\n=== 3. EXACT NON-COMMUTATIVE NPA_2^{tr}(G_27^1, G_27^{x2}) ===", flush=True)
    N, A, R = build_g27()
    sigs, orb_sizes, _, classes, B1 = build_wedderburn_v2(N, A, R)
    npa1 = solve_npa2tr_g27(1, sigs, orb_sizes, classes, B1)
    npa2 = solve_npa2tr_g27(2, sigs, orb_sizes, classes, B1)

    out_path = os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        "data",
        "t3_npa2tr_and_gibbs_audit.json",
    )
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump({
            "elapsed_s": time.time() - t0,
            "sk_isotypic_audit": sk_res,
            "tracial_gibbs_breakdown_c7sq": gibbs_res,
            "npa2tr_g27_pow1": npa1,
            "npa2tr_g27_pow2": npa2,
        }, f, indent=2)
    print(f"\nSaved {out_path} ({time.time()-t0:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
