#!/opt/homebrew/opt/python@3.15/bin/python3
"""Exact H_0-reduced 3-point Terwilliger SDP for continuous P_d(rho) on C_q^{boxtimes d}.

Valid upper bound on Phi_d(rho) = max_{x in P_d(rho)} (sum_v x_v^2) / rho^d.
Every constraint is rigorously valid for ALL continuous x in P_d(rho):
  - x in [0, 1]^{Z_q^d}
  - sum_v x_v = sigma := rho^d
  - x^T K_Lov^{otimes d} x <= sigma  (exact equality at rho = vartheta(C_q), giving B_0\\{0} zeros)
  - sum_{u in v + {0,1}^d} x_u <= 1  for all v in Z_q^d

Note: NO binary/independent-set constraints (x^2 = x or edge = 0) are imposed in the
continuous P_d(rho) relaxation.
"""
from __future__ import annotations

import itertools
import math
import time
from collections import Counter
from typing import Dict, List, Tuple

import numpy as np
import scipy.sparse as sp

from terwilliger_core import TerwilligerAlgebra, _canon_1d_c2, _norm_q


def lovasz_theta(q: int) -> float:
    return q * math.cos(math.pi / q) / (1.0 + math.cos(math.pi / q))


def lovasz_kernel_1d(q: int) -> np.ndarray:
    """K_Lov(0)=1, K_Lov(+-1)=1/(2 cos(pi/q)), else 0."""
    u1 = 1.0 / (2.0 * math.cos(math.pi / q))
    K = np.zeros(q, dtype=float)
    K[0] = 1.0
    K[1] = u1
    K[q - 1] = u1
    return K


def build_exact_spatial_data(ta: TerwilligerAlgebra):
    """Build exact linear constraint matrices in (a, t) space:
      a: length n_v  (E[x_0 x_v] for v in vertex orbit o)
      t: length n_triples (E[x_0 x_v x_w] for (0,v,w) in S_3-symmetric triple orbit tau)

    Uses fast combinatorial multiset counting (no N^2 loops for d=4 unless small).
    """
    q, d, N = ta.q, ta.d, ta.N
    n_v, n_t = ta.n_v, ta.n_triples
    r_max = (q - 1) // 2

    # 1. Exact vertex-orbit Fourier matrix P_fourier[ko, vo] = sum_{v in orbit vo} cos(2pi k.v / q)
    # Representative for each vertex orbit ko is just the sorted tuple ko itself!
    V_reps = ta.v_orbits
    # Group coords for fast 1D cos table
    cos1 = np.cos(2.0 * np.pi * np.arange(q)[:, None] * np.arange(q)[None, :] / q)

    P_fourier = np.zeros((n_v, n_v), dtype=float)
    # Sum over all signed permutations of each orbit vo:
    # A vector v has orbit vo iff sorting norm_q(v) gives vo.
    # For each vo, generate all distinct vectors in orbit vo (max size for d=4 is 2^4 * 4! = 384!).
    v_orbit_members: List[List[Tuple[int, ...]]] = []
    for vo in V_reps:
        mem_set = set()
        for p in set(itertools.permutations(vo)):
            # all sign flips of nonzero coords
            choices = [(0,) if x == 0 else (x, q - x) for x in p]
            for vec in itertools.product(*choices):
                mem_set.add(vec)
        v_orbit_members.append(sorted(mem_set))
    assert sum(len(m) for m in v_orbit_members) == N
    for io, mem in enumerate(v_orbit_members):
        assert len(mem) == int(ta.v_sizes[io])

    for ik, k in enumerate(V_reps):
        for io, mem in enumerate(v_orbit_members):
            s = 0.0
            for v in mem:
                dot = sum(k[j] * v[j] for j in range(d)) % q
                s += cos1[0, 0] if dot == 0 else math.cos(2.0 * math.pi * dot / q)
            P_fourier[ik, io] = s

    # B_0 = {0, +-1, ..., +-(r_max-1)}^d (modes avoiding +-r_max)
    b0_eq_idx = [ik for ik, k in enumerate(V_reps) if ik != 0 and all(x != r_max for x in k)]

    # 2. Exact 1D Lovasz kernel K_Lov^{otimes d} aggregated by vertex orbit
    K1 = lovasz_kernel_1d(q)
    K_v = np.zeros(n_v, dtype=float)
    for io, mem in enumerate(v_orbit_members):
        s = 0.0
        for v in mem:
            prod = 1.0
            for x in v:
                prod *= K1[x]
            s += prod
        K_v[io] = s

    # 3. Map each triple orbit tau -> its 3 edge vertex-orbits (orb(v), orb(w), orb(w-v))
    # Since tau is S_3-symmetric, the multiset {orb(v), orb(w), orb(w-v)} is constant on tau!
    # Wait: for a fixed multiset ms = (a_1, ..., a_d), all permutations give the same 3 vertex orbits!
    c2_v = [a[0] for a in ta.c2_orbits]
    c2_w = [a[1] for a in ta.c2_orbits]
    c2_dv = [(_norm_q(a[0], q), _norm_q(a[1], q), _norm_q(a[1] - a[0], q)) for a in ta.c2_orbits]

    triple_edge_orbs: List[Tuple[int, int, int]] = []
    for tid, ms in enumerate(ta.triple_orbits):
        d1 = tuple(sorted(c2_v[a] for a in ms))
        d1 = tuple(sorted(_norm_q(x, q) for x in d1))
        d2 = tuple(sorted(_norm_q(c2_w[a], q) for a in ms))
        d3 = tuple(sorted(_norm_q(c2_w[a] - c2_v[a], q) for a in ms))
        triple_edge_orbs.append((ta.v_idx[d1], ta.v_idx[d2], ta.v_idx[d3]))

    # 4. Exact Sum-RLT-3 rows: for each vertex orbit vo (rep v_o),
    #    sum_{w in V} t(0, v_o, w) = sigma * a[vo].
    #    Equivalently, sum_{tau} C_sum[vo, tau] * t[tau] = sigma * a[vo],
    #    where C_sum[vo, tau] = #{w in V : (0, v_o, w) in tau}!
    #    Notice by H_0-symmetry:
    #    v_sizes[vo] * C_sum[vo, tau] = #{(v,w) in V^2 : orb(v)=vo, (0,v,w) in tau}.
    sum3_rows = np.zeros((n_v, n_t), dtype=float)
    d_fact = math.factorial(d)
    for tid, ms_list in enumerate(ta.orbit_multisets):
        for ms in ms_list:
            cnt = Counter(ms)
            mult = d_fact
            for c_val in cnt.values():
                mult //= math.factorial(c_val)
            prod_sz = 1
            for a_idx in ms:
                prod_sz *= int(ta.c2_sizes[a_idx])
            vo = ta.v_idx[tuple(sorted(_norm_q(c2_v[a_idx], q) for a_idx in ms))]
            sum3_rows[vo, tid] += mult * prod_sz
    # Divide each row by v_sizes[vo]
    sum3_rows /= ta.v_sizes[:, None]
    # Sanity check: row sums of sum3_rows must equal N!
    assert np.allclose(sum3_rows.sum(axis=1), N, atol=1e-10)

    # 5. Exact Lovasz-3 row: sum_{v,w in V} K(w-v) t(0,v,w) <= sigma * c
    lov3_row = np.zeros(n_t, dtype=float)
    for tid, ms_list in enumerate(ta.orbit_multisets):
        for ms in ms_list:
            cnt = Counter(ms)
            mult = d_fact
            for c_val in cnt.values():
                mult //= math.factorial(c_val)
            prod_sz = 1
            k_prod = 1.0
            for a_idx in ms:
                prod_sz *= int(ta.c2_sizes[a_idx])
                dv = (c2_w[a_idx] - c2_v[a_idx]) % q
                k_prod *= K1[dv]
            lov3_row[tid] += mult * prod_sz * k_prod
    # Verify total weight equals N * sum_v K(v) = N * (K1.sum())^d
    assert abs(float(lov3_row.sum()) - N * (float(K1.sum()) ** d)) < 1e-8

    # Also Lovasz-3 absent row: sum_{v,w} K(w-v) (a[orb(w-v)] - t(0,v,w)) <= sigma * (1-c)
    # Note sum_{v,w} K(w-v) a[orb(w-v)] = N * (K_v @ a)!
    # So absent row is: N * (K_v @ a) - (lov3_row @ t) <= sigma * (1-c).

    # 6. Clique-RLT-2 and Clique x Clique-RLT-2 (on a)
    Q_vecs = list(itertools.product((0, 1), repeat=d))
    L = 2 ** d
    c2_seen = set()
    c2_rows = []
    for u in Q_vecs:
        # Actually clique translates u + {0,1}^d containing 0 are -u + {0,1}^d for u in {0,1}^d.
        # For general translates w + {0,1}^d (all w in Z_q^d):
        pass
    for w in itertools.product(range(q), repeat=d):
        r = np.zeros(n_v, dtype=float)
        for eps in Q_vecs:
            v = tuple((w[j] + eps[j]) % q for j in range(d))
            vo = ta.v_idx[tuple(sorted(_norm_q(x, q) for x in v))]
            r[vo] += 1.0
        key = tuple(int(round(z)) for z in r)
        if key not in c2_seen:
            c2_seen.add(key)
            c2_rows.append(r)
    C2_mat = np.array(c2_rows, dtype=float)

    # Clique x Clique-RLT-2: sum_{u in Q_1, v in Q_2} a[orb(v-u)] >= 2*L*c - 1
    # Since Q_1 = {0,1}^d and Q_2 = w + {0,1}^d, delta = w + (eps2 - eps1) where eps2 - eps1 in {-1,0,1}^d
    # with weight w_diff(z) = 2^{#{j : z_j == 0}}!
    cxc_seen = set()
    cxc_rows = []
    # Precompute diff weights on {-1,0,1}^d
    diff_weights = []
    for dz in itertools.product((-1, 0, 1), repeat=d):
        wt = 2 ** sum(1 for x in dz if x == 0)
        diff_weights.append((dz, wt))
    # Only need w in canonical vertex-orbit reps (since Q_1 is H_0-symmetric around 0.5*1!)
    # Wait: w + {0,1}^d is invariant under H_0 iff we keep all w up to sign/perm around 0 ->
    # enumerate all V_reps (or all w for d<=3, and all V_reps + shifts for d=4).
    # For d=4, there are 2401 translates w; checking all 2401 takes < 0.05s!
    for w in itertools.product(range(q), repeat=d):
        r = np.zeros(n_v, dtype=float)
        for dz, wt in diff_weights:
            v = tuple((w[j] + dz[j]) % q for j in range(d))
            vo = ta.v_idx[tuple(sorted(_norm_q(x, q) for x in v))]
            r[vo] += wt
        key = tuple(int(round(z)) for z in r)
        if key not in cxc_seen:
            cxc_seen.add(key)
            cxc_rows.append(r)
    CxC_mat = np.array(cxc_rows, dtype=float)
    assert np.allclose(CxC_mat.sum(axis=1), L * L)

    # 7. Exact Clique-RLT-3 rows:
    #    For every vertex orbit vo (rep v_o) and every clique translate Q = w + {0,1}^d:
    #      sum_{u in Q} t(0, v_o, u) <= a[vo]
    #      sum_{u in Q} (a[orb(u - v_o)] - t(0, v_o, u)) <= c - a[vo]
    #    Wait: for d=4, 35 * 2401 = 84,035 raw pairs, deduplicated by exact row vector!
    #    We should build this as a sparse matrix!
    #    Also note: for a fixed vo, if we deduplicate by (vo, sparse_row_tuple),
    #    let's first check how fast and how many unique rows exist for d=1,2,3,4!
    #    Use a fast 1D lookup table: c2_lut[v, w] = c2_idx(canon(v, w)).
    c2_lut = np.zeros((q, q), dtype=np.int32)
    for v in range(q):
        for w in range(q):
            c2_lut[v, w] = ta.c2_idx[_canon_1d_c2(v, w, q)]

    # Fast mapping from unsorted d-tuple of c2 indices -> triple_id via sorted key
    # (for d=4, len(ms_to_triple) = 20,475!)
    ms_to_t = ta.ms_to_triple

    return {
        "P_fourier": P_fourier,
        "b0_eq_idx": b0_eq_idx,
        "K_v": K_v,
        "K1": K1,
        "triple_edge_orbs": triple_edge_orbs,
        "sum3_rows": sum3_rows,
        "lov3_row": lov3_row,
        "C2_mat": C2_mat,
        "CxC_mat": CxC_mat,
        "c2_lut": c2_lut,
        "v_orbit_members": v_orbit_members,
        "L": L,
    }


def build_clique3_sparse(ta: TerwilligerAlgebra, sp_data: dict, max_per_v: int | None = None):
    """Build exact sparse Clique-RLT-3 rows:
      sum_{u in w + {0,1}^d} t(0, v_o, u) <= a[vo]
      sum_{u in w + {0,1}^d} (a[orb(u - v_o)] - t(0, v_o, u)) <= c - a[vo]
    Returns (T_mat, A_rhs_idx, A_diff_mat):
      - T_mat @ t <= a[A_rhs_idx]
      - A_diff_mat @ a - T_mat @ t <= c - a[A_rhs_idx]
    Deduplicated cleanly!
    """
    q, d = ta.q, ta.d
    c2_lut = sp_data["c2_lut"]
    ms_to_t = ta.ms_to_triple
    Q_vecs = list(itertools.product((0, 1), repeat=d))
    L = len(Q_vecs)

    # Precompute all translations w in Z_q^d as array (N, d)
    W = np.array(list(itertools.product(range(q), repeat=d)), dtype=np.int32)
    Q_arr = np.array(Q_vecs, dtype=np.int32)  # (L, d)

    # Wait: for Clique-RLT-3 on (0, v_o, u), each clique Q = w + {0,1}^d only depends
    # on its coordinate-wise pair {w_j, w_j + 1} mod q!
    # Also by symmetry of v_o: if we pick only v_o (one rep per vertex orbit),
    # for d=4, there are 35 vertex orbits x 2401 cliques = 84,035 rows.
    # For a fixed v_o, permuting identical coords of v_o and flipping coords where v_o[j]==0
    # maps cliques to identical rows!
    rows_t_data: List[float] = []
    rows_t_r: List[int] = []
    rows_t_c: List[int] = []
    rows_a_idx: List[int] = []
    # Also track sum_{u in Q} a[orb(u - v_o)] = C2 row for clique (w - v_o) + {0,1}^d!
    c2_row_map = {}
    for idx_r, r in enumerate(sp_data["C2_mat"]):
        c2_row_map[tuple(int(round(x)) for x in r)] = idx_r
    rows_c2_idx: List[int] = []

    seen_rows = set()
    row_id = 0
    for vo, rep in enumerate(ta.v_orbits):
        rep_arr = np.array(rep, dtype=np.int32)
        # Precompute 1D c2 index for each coord j and each u_j in 0..q-1
        c2_coord = np.array([c2_lut[rep[j], :] for j in range(d)], dtype=np.int32)  # (d, q)
        # Precompute clique vertices: for each w, u = (w[:,None,:] + Q_arr[None,:,:]) % q -> (N, L, d)
        # Even faster: for fixed v_o, compute (q, 2) pairs per coord and combine? Just vectorized numpy!
        U = (W[:, None, :] + Q_arr[None, :, :]) % q  # (N, L, d)
        # Gather c2 indices per coord -> (N, L, d)
        C2_vals = np.empty((ta.N, L, d), dtype=np.int32)
        for j in range(d):
            C2_vals[:, :, j] = c2_coord[j, U[:, :, j]]
        # Sort along last axis to look up triple_id
        C2_vals.sort(axis=2)
        # Also compute C2 row key for (w - v_o)
        # Precompute v_orb(u - v_o) for each w, u -> just index directly
        # Actually group by (w - v_o) orbit? Wait, just build rows for all w in W
        # deduplicated by Counter(t_ids)!
        w_seen = set()
        # Use Python tuples for fast dict lookup
        flat = C2_vals.reshape(ta.N * L, d).tolist()
        tids_all = np.array([ms_to_t[tuple(row)] for row in flat], dtype=np.int32).reshape(ta.N, L)
        tids_all.sort(axis=1)
        # Wait: if we also need the exact C2 row index for u - v_o, notice that
        # u - v_o in w - v_o + {0,1}^d ONLY depends on sorted(norm_q(w_j - v_o[j]))... wait,
        # depends on the pair {w_j - v_o[j], w_j - v_o[j] + 1}!
        # For each w_j, map to pair key min(norm_q(x), norm_q(x+1)) or just compute directly:
        for wi in range(ta.N):
            t_row = tuple(tids_all[wi].tolist())
            if t_row in w_seen:
                continue
            w_seen.add(t_row)
            # Compute C2 row index for (w - rep)
            c2_cnt = [0] * ta.n_v
            w_shift = ((W[wi] - rep_arr) % q)
            for eps in Q_vecs:
                u_s = tuple(sorted(_norm_q(int(w_shift[j]) + eps[j], q) for j in range(d)))
                c2_cnt[ta.v_idx[u_s]] += 1
            c2_id = c2_row_map[tuple(c2_cnt)]
            # Deduplicate across (t_row, c2_id) - vo is fixed
            cnt = Counter(t_row)
            for tid, mult in cnt.items():
                rows_t_r.append(row_id)
                rows_t_c.append(tid)
                rows_t_data.append(float(mult))
            rows_a_idx.append(vo)
            rows_c2_idx.append(c2_id)
            row_id += 1
            if max_per_v is not None and len(w_seen) >= max_per_v:
                break

    T_mat = sp.csr_matrix((rows_t_data, (rows_t_r, rows_t_c)), shape=(row_id, ta.n_triples))
    return T_mat, np.array(rows_a_idx, dtype=np.int32), np.array(rows_c2_idx, dtype=np.int32)


def build_block_projection_matrices(ta: TerwilligerAlgebra) -> Tuple[List[sp.csc_matrix], List[sp.csc_matrix]]:
    r"""Build EXACT sparse matrices mapping:
      t (n_triples) -> svec(M_b)  for each block b = (k, lam, mu, size)
      a (n_v)       -> svec(X_b)  for each block b

    Here svec uses upper-triangular row-major order (i <= j) with NO sqrt(2) scaling
    (we reshape back or enforce PSD directly via symmetric matrix reconstruction in CVXPY,
    wait: enforcing PSD on symmetric matrix M_b uses triu indices (i<=j)!).
    Actually, return upper-triangular (i, j) pairs + sparse map L_b of shape (m*(m+1)//2, n_triples).

    Algorithm (EXACT and FAST even for d=4!):
    For each k in 0..d, let n = d - k.
    The canonical parity sector is eps_k = (+^n, -^k), with basis dimension
    D_k = d_plus^n * d_minus^k.
    Notice:
      For ANY triple orbit tau, the matrix E_tau restricted to eps_k is:
        E_tau|_{eps_k} = sum_{u, v} E_tau[u, v] |u><v|
      where u = (u_+, u_-), v = (v_+, v_-).
    Even faster: compute the EXACT spatial-to-block basis change in 1D!
    Let M_k = Q_k^T (U_1^T)^{\otimes d} E_tau (U_1)^{\otimes d} Q_k.
    Instead of projecting 3,669 matrices one by one:
    Compute, for each block b = (k, lam, mu), the list of matrices via the
    EXACT tensor-product contraction over the 25 1D orbits!
    """
    q, d = ta.q, ta.d
    d_p, d_m = ta.d_plus, ta.d_minus

    # Build combined single-copy projectors U_p = U1[:, :d_p] (q x d_p), U_m = U1[:, d_p:] (q x d_m)
    U_p = ta.U1[:, :d_p]
    U_m = ta.U1[:, d_p:]

    # For each k in 0..d:
    # We map spatial pair (v_spatial, w_spatial) in Z_q^d x Z_q^d directly to triple_id!
    # Wait: for d=4, there are 2401 x 2401 = 5.76M pairs, which we DO NOT need to materialize all at once!
    # Instead, use the 1D basis matrices A1_plus (25 x 4 x 4) and A1_minus (25 x 3 x 3),
    # and the exact multiset-orbit decomposition!
    # For each n in 0..d, precompute P_plus[n][lam][ms] = Q_{+,n,lam}^T (sum_{dist perms of ms} kron(A_p^+)) Q_{+,n,lam}.
    # WAIT: for d=4, n=4, #multisets of size 4 from 25 is 20,475, which is slow to loop in Python!
    # INSTEAD, use the FAST **4-mode matrix multiply** for each block b:
    # Better yet! For a fixed k, note that each 1D matrix A1_plus[alpha] is (4,4) and A1_minus[alpha] is (3,3),
    # and Q_+ has shape (4^n, m_lam), Q_- has shape (3^k, m_mu).
    # For each sorted pair of indices (r, s) with 0 <= r <= s < m_b:
    # What is entry (r, s) of B_b(E_tau)?
    #   (B_b(E_tau))_{r, s} = <q_r, E_tau|_{eps_k} q_s> = sum_{(x,y) in V^2 : orb(0,x,y)=tau} W_r(x) W_s(y)!
    # where W_r = (U_p^{\otimes n} otimes U_m^{\otimes k}) q_r!
    # WHOA!! CHECK THAT FOR d=4!!
    # W_r is a vector in R^{2401} (for each column r of Q_b)!
    # Wait: computing W_r^T E_tau W_s for ALL r <= s (10,491 pairs) over 2401^2 would be 10,491 * 5.76M — too slow!
    # Wait: **NO**, we know **ONLY** the canonical `eps_k` basis in `R^{d_p^n d_m^k}` has dimension at most `256`!
    # For each of the 16 entries `(i_j, j_j)` of `V_+ x V_+`, `A_alpha^+[i_j, j_j]` is nonzero for AT MOST 2 alphas!
    # Let's check the EXACT algorithm using **multi-index Tucker transform** on the 4-way tensor!
    # Even simpler: for any `b = (k, lam, mu)`:
    #   (B_b(E_tau))_{r, s} = sum_{u, v} Q_{b}[u, r] Q_{b}[v, s] * E_tau^{(k)}[u, v]
    # where E_tau^{(k)}[u, v] = sum_{alpha: orb(alpha)=tau} prod_{j=1}^n A^+_{alpha_j}[u_j, v_j] prod_{j=n+1}^d A^-_{alpha_j}[u_j, v_j]!
    # And **E_tau^{(k)} is a tensor of shape `(d_p^n d_m^k, d_p^n d_m^k)` — MAX `256 x 256` = 65,536!!**
    # AND for each `(u, v)`, how many `alpha` tuples contribute? At most `2^d = 16`!!
    # Total work across ALL `k = 0..4` is ONLY:
    #   (65536 + 36864 + 20736 + 11664 + 6561) * 16 = **2.26M elementary ops** (~0.2 seconds in NumPy)!!
    # Wait: even better, for each `k`, build the sparse matrix `H_k` of shape `(D_k^2, n_triples)` mapping
    #   `t -> vec(M_k)`!!
    # Let's check the size of `H_k` for `d=4`:
    #   k=0: 65,536 rows x <=16 nnz/row = <= 1M nnz!
    #   k=1: 36,864 rows x <=16 nnz/row = <= 590k nnz!
    #   k=2: 20,736 rows x <=16 nnz/row = <= 330k nnz!
    #   k=3: 11,664 rows x <=16 nnz/row = <= 187k nnz!
    #   k=4:  6,561 rows x <=16 nnz/row = <= 105k nnz!
    # Then for each block `b = (k, lam, mu)` of size `m_b`, the exact linear map
    #   `t -> vec(M_b)` is literally:
    #   `L_b = (Q_b^T otimes Q_b^T) @ H_k`!!
    # WAIT — AND FOR `X`: `a (n_v) -> vec(X_b)` is identically `(Q_b^T otimes Q_b^T) @ H_X_k`!
    # OH!! THAT IS PURE GENIUS!
    # Even better: we ONLY keep `vec(M_b)` in the `t` direction where we contract `(Q_b^T otimes Q_b^T)`
    # against `H_k` — wait: for `k=0, max_b=60`, `H_0` has `65,536` rows, and `Q_b` is `256 x 60`,
    # so doing `Q_b^T @ M_k @ Q_b` in **matrix form** for the **65,536** basis? No, do it in the **DUAL / sparse** way!
    # For each `b`, we compute `L_b` by processing `H_k` in chunks or directly via sparse matrix multiply!
    # Let's check: `m_b*(m_b+1)/2` for `m_b=60` is `1,830`, and `n_triples=3,669`.
    # A dense matrix of shape `(1830, 3669)` is only 53 MB — and across all 19 blocks,
    # total `sum(m_b*(m_b+1)/2) * 3669 * 8` bytes = `300 MB`, or much less if sparse!
    # Actually, let's check **Parameterization B (direct `M_k` or `M_b` block vars)** too!

    L_t_blocks: List[np.ndarray] = []
    L_a_blocks: List[np.ndarray] = []
    H_t_by_k: List[sp.csr_matrix] = []
    H_a_by_k: List[sp.csr_matrix] = []

    # Precompute 1D nonzero lists for A1_plus, A1_minus, E1_plus, E1_minus
    def sparse_1d_table(mats: List[np.ndarray]):
        dim = mats[0].shape[0]
        tbl = []
        for i in range(dim):
            row = []
            for j in range(dim):
                nz = []
                for a_idx, M in enumerate(mats):
                    val = M[i, j]
                    if abs(val) > 1e-13:
                        nz.append((a_idx, float(val)))
                row.append(nz)
            tbl.append(row)
        return tbl

    Ap_tbl = sparse_1d_table(ta.A1_plus)
    Am_tbl = sparse_1d_table(ta.A1_minus)
    Ep_tbl = sparse_1d_table(ta.E1_plus)
    Em_tbl = sparse_1d_table(ta.E1_minus)

    # Also build fast lookup for sorted tuples of length d of c2_idx -> triple_id
    # and sorted tuples of length d of r in 0..d_p-1 -> v_idx
    ms_to_t = ta.ms_to_triple
    v_idx = ta.v_idx

    for k in range(d + 1):
        n = d - k
        D_k = (d_p ** n) * (d_m ** k)
        # Enumerate all basis indices u = (u_p, u_m)
        # Coordinate basis order: np.kron order (index 0 is slowest)
        # Build 1D index tensors for each coord j: shapes (D_k,)
        dims_list = [d_p] * n + [d_m] * k
        # Use direct numpy Kronecker/tensor construction for H_t_k!
        # Even faster: build per-pair list via Cartesian product of 1D nz entries!
        # For each pair (i_j, j_j) in coord j, we have a list of (alpha, coeff) of len <= 2.
        # Compute recursively by Kronecker-like expansion of (row_idx, alpha_list, coeff)!
        # Start with single empty state:
        # Actually build H_k in coordinate order using numpy arrays for speed!
        if d == 0:
            continue
        # For each coord type (+ or -), build flat arrays (dim^2, max_nz)
        # Build H_t_k via broadcasting over coordinates!
        def build_Hk(tbl_p, tbl_m, map_fn, n_cols):
            # Build flat list of (row, col, val) efficiently using numpy arrays
            # Start with 1D sparse representation per coord:
            # For coord type +: u_flat (dim^2,), entries [(a, v)]
            def pack_tbl(tbl, dim):
                # returns (dim*dim,) lists of (alpha, val) padded to max_nz
                max_nz = max(len(tbl[i][j]) for i in range(dim) for j in range(dim))
                alphas = np.full((dim * dim, max_nz), -1, dtype=np.int32)
                vals = np.zeros((dim * dim, max_nz), dtype=float)
                for i in range(dim):
                    for j in range(dim):
                        for s, (a, v) in enumerate(tbl[i][j]):
                            alphas[i * dim + j, s] = a
                            vals[i * dim + j, s] = v
                return alphas, vals, max_nz

            ap_a, ap_v, ap_m = pack_tbl(tbl_p, d_p)
            am_a, am_v, am_m = pack_tbl(tbl_m, d_m)

            # We need to combine n copies of '+' and k copies of '-'.
            # Map (i_0,...,i_{d-1}, j_0,...,j_{d-1}) to flat matrix index (i * D_k + j).
            # Build in chunks of rows i to keep memory small? No, for d=4, D_k^2 <= 65,536!
            # Generate all (i, j) coordinates vectorized:
            i_coords = np.array(list(itertools.product(*[range(dm) for dm in dims_list])), dtype=np.int32)  # (D_k, d)
            # Loop over i in blocks if D_k > 64 to keep peak RAM tiny
            rows_all = []
            cols_all = []
            vals_all = []
            # Precompute packed lookup for each coord position j
            coord_a = [ap_a] * n + [am_a] * k
            coord_v = [ap_v] * n + [am_v] * k
            coord_dim = dims_list
            # Precompute stride for each j in flattened (i_0..i_{d-1})
            # For fixed (i, j), expand the <= 2^d choices!
            j_all = i_coords  # same grid
            # Precompute pair index p_j[i, j] = i_j * dim_j + j_j
            # Chunk over i_idx
            chunk = 16 if D_k > 64 else D_k
            for i0 in range(0, D_k, chunk):
                i1 = min(i0 + chunk, D_k)
                ni = i1 - i0
                # For each (ii, jj), track active (alpha_tuples, prod_val)
                # Build vectorized over (ni * D_k) pairs
                # Expand iteratively over j = 0..d-1
                # Current arrays have shape (M, j) for alphas, (M,) for vals, (M,) for r_idx
                ic = i_coords[i0:i1]  # (ni, d)
                base_r = (np.arange(i0, i1, dtype=np.int32)[:, None] * D_k + np.arange(D_k, dtype=np.int32)[None, :]).reshape(-1)
                cur_r = base_r
                cur_v = np.ones(ni * D_k, dtype=float)
                cur_a = np.empty((ni * D_k, d), dtype=np.int32)
                for j in range(d):
                    dim_j = coord_dim[j]
                    pj = (ic[:, None, j] * dim_j + j_all[None, :, j]).reshape(-1)
                    # Wait: cur_r may have expanded! Track original pair index in base array instead.
                    break
                # Clean recursive expansion using base pair index p_orig:
                cur_orig = np.arange(ni * D_k, dtype=np.int32)
                cur_v = np.ones(ni * D_k, dtype=float)
                cur_a = np.empty((ni * D_k, d), dtype=np.int32)
                for j in range(d):
                    dim_j = coord_dim[j]
                    pj_base = (ic[:, None, j] * dim_j + j_all[None, :, j]).reshape(-1)
                    pj = pj_base[cur_orig]
                    aj = coord_a[j][pj]   # (M, max_nz)
                    vj = coord_v[j][pj]   # (M, max_nz)
                    # Keep only valid entries (aj >= 0)
                    mask = aj >= 0
                    idx_m, slot_m = np.nonzero(mask)
                    new_orig = cur_orig[idx_m]
                    new_v = cur_v[idx_m] * vj[idx_m, slot_m]
                    new_a = np.empty((len(idx_m), d), dtype=np.int32)
                    if j > 0:
                        new_a[:, :j] = cur_a[idx_m, :j]
                    new_a[:, j] = aj[idx_m, slot_m]
                    cur_orig = new_orig
                    cur_v = new_v
                    cur_a = new_a
                # Sort cur_a along axis 1 and map to column index!
                cur_a.sort(axis=1)
                cols = map_fn(cur_a)
                rows_all.append(base_r[cur_orig])
                cols_all.append(cols)
                vals_all.append(cur_v)

            rr = np.concatenate(rows_all)
            cc = np.concatenate(cols_all)
            vv = np.concatenate(vals_all)
            H = sp.csr_matrix((vv, (rr, cc)), shape=(D_k * D_k, n_cols))
            H.sum_duplicates()
            H.eliminate_zeros()
            return H

        # Fast tuple lookup arrays for map_fn
        def map_t(arr):
            # arr shape (M, d), sorted ints in 0..n_c2-1
            return np.array([ms_to_t[tuple(r)] for r in arr.tolist()], dtype=np.int32)

        def map_a(arr):
            return np.array([v_idx[tuple(r)] for r in arr.tolist()], dtype=np.int32)

        H_t_k = build_Hk(Ap_tbl, Am_tbl, map_t, ta.n_triples)
        H_a_k = build_Hk(Ep_tbl, Em_tbl, map_a, ta.n_v)
        H_t_by_k.append(H_t_k)
        H_a_by_k.append(H_a_k)

    # Note: we do NOT need to materialize dense L_b for all blocks at once if large;
    # return H_t_by_k, H_a_by_k, and block info — we can compute B_b directly or build sparse/dense L_b!
    return H_t_by_k, H_a_by_k


def test_verification():
    """Verify exact equivalence between H_0-reduced blocks and FULL N x N matrices!"""
    rng = np.random.default_rng(42)
    for q, d in [(5, 1), (5, 2), (7, 1), (7, 2)]:
        ta = TerwilligerAlgebra(q, d)
        H_t_by_k, H_a_by_k = build_block_projection_matrices(ta)

        # Random symmetric t and a
        t_rand = rng.normal(size=ta.n_triples)
        a_rand = rng.normal(size=ta.n_v)

        # Build FULL N x N matrices M_full and X_full
        V = list(itertools.product(range(q), repeat=d))
        M_full = np.zeros((ta.N, ta.N), dtype=float)
        X_full = np.zeros((ta.N, ta.N), dtype=float)
        c2_lut = np.zeros((q, q), dtype=np.int32)
        for v in range(q):
            for w in range(q):
                c2_lut[v, w] = ta.c2_idx[_canon_1d_c2(v, w, q)]
        for i, v in enumerate(V):
            for j, w in enumerate(V):
                ms = tuple(sorted(int(c2_lut[v[s], w[s]]) for s in range(d)))
                M_full[i, j] = t_rand[ta.ms_to_triple[ms]]
                dv = tuple(sorted(_norm_q(w[s] - v[s], q) for s in range(d)))
                X_full[i, j] = a_rand[ta.v_idx[dv]]

        # Compare eigenvalues (including multiplicities!) of FULL matrices vs Wedderburn blocks!
        eigs_M_full = np.sort(np.linalg.eigvalsh(M_full))
        eigs_X_full = np.sort(np.linalg.eigvalsh(X_full))

        from terwilliger_core import sym_dim
        eigs_M_blk = []
        eigs_X_blk = []
        for k, lam, mu, m_sz in ta.blocks:
            n = d - k
            D_k = (ta.d_plus ** n) * (ta.d_minus ** k)
            Mk = (H_t_by_k[k] @ t_rand).reshape(D_k, D_k)
            Xk = (H_a_by_k[k] @ a_rand).reshape(D_k, D_k)
            Q = np.kron(ta.Q_plus[n][lam], ta.Q_minus[k][mu])
            Mb = 0.5 * (Q.T @ Mk @ Q + (Q.T @ Mk @ Q).T)
            Xb = 0.5 * (Q.T @ Xk @ Q + (Q.T @ Xk @ Q).T)
            mult = math.comb(d, k) * sym_dim(lam) * sym_dim(mu)
            em = np.linalg.eigvalsh(Mb)
            ex = np.linalg.eigvalsh(Xb)
            for _ in range(mult):
                eigs_M_blk.extend(em.tolist())
                eigs_X_blk.extend(ex.tolist())
        eigs_M_blk = np.sort(eigs_M_blk)
        eigs_X_blk = np.sort(eigs_X_blk)
        err_M = float(np.max(np.abs(eigs_M_full - eigs_M_blk)))
        err_X = float(np.max(np.abs(eigs_X_full - eigs_X_blk)))
        print(f"VERIFY q={q}, d={d}: max_eig_err(M)={err_M:.3e}, max_eig_err(X)={err_X:.3e}")
        assert err_M < 1e-11 and err_X < 1e-11

    # Timing test on q=7, d=3 and d=4!
    for d in (3, 4):
        t0 = time.perf_counter()
        ta = TerwilligerAlgebra(7, d)
        H_t_by_k, H_a_by_k = build_block_projection_matrices(ta)
        dt = time.perf_counter() - t0
        nnz_t = sum(H.nnz for H in H_t_by_k)
        nnz_a = sum(H.nnz for H in H_a_by_k)
        print(f"BUILD q=7, d={d}: time={dt:.2f}s, sum_nnz(H_t)={nnz_t}, sum_nnz(H_a)={nnz_a}")
        # Verify symmetry of H_t_by_k @ t_rand and exact spectrum against d=3?
        t_rand = rng.normal(size=ta.n_triples)
        for k in range(d + 1):
            n = d - k
            D_k = (ta.d_plus ** n) * (ta.d_minus ** k)
            Mk = (H_t_by_k[k] @ t_rand).reshape(D_k, D_k)
            asym = float(np.max(np.abs(Mk - Mk.T)))
            assert asym < 1e-12, (d, k, asym)
        print(f"   q=7, d={d}: all {d+1} sector matrices symmetric (err < 1e-12)!")


if __name__ == "__main__":
    test_verification()
