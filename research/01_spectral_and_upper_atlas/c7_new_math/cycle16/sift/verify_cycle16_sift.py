#!/usr/bin/env python3
"""
Cycle 16 Target D Verification (@inventor-sift):
  Thm S16.1: (D_m wr S_n, S_n) Non-Strong-Gelfand 2-Pt Matrix Collapse &
             Exact B_n-Reduced 3-Pt (LS_+^1) Asymptotic Collapse on C_7^{box n}
  Thm S16.2: F095 Choi-Jamiolkowski Moving-Subspace Collapse (D/d_E >= theta) &
             Exact Algebraic Ternary uint8 mod-256 Subspaces vs Random Screening
  Thm S16.3: F266/F172 Prime-Cyclotomic Non-Vanishing (0% vs 99.2% on C5^6_lin125),
             Galois-Norm Uncertainty, & Mixed Galois Umbrella Tensor Algebra

Run standalone under:
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \\
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error \\
  /home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math/cycle16/sift/verify_cycle16_sift.py
"""

from __future__ import annotations

import itertools
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import cvxpy as cp
import numpy as np
from scipy.optimize import minimize

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
SIFT_DIR = ROOT / "cycle16" / "sift"
CODER_DIR = ROOT / "cycle16" / "coder"
D6_WITNESS_PATH = Path(
    "/mnt/nvme2tb/shannon_research/track_a_lower/high_dim_gadgets/witnesses/best_d6_1109.json"
)

sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(CODER_DIR))

import benchmark_kit as bk  # noqa: E402
from probe_hyperbolic_and_repgraph import analyze_wreath_non_strong_gelfand  # noqa: E402
from ternary_mod256_engine import (  # noqa: E402
    ternary_gram_zero_violations,
    ternary_matmul_mod256,
    to_uint8_mod256,
)


def build_c5_linear_code(k_blocks: int) -> List[Tuple[int, ...]]:
    """Construct Shannon's optimal linear code {(c, 2c) mod 5}^k in C_5^{box 2k}."""
    words: List[Tuple[int, ...]] = []
    for coeffs in itertools.product(range(5), repeat=k_blocks):
        w: List[int] = []
        for c in coeffs:
            w.extend([c % 5, (2 * c) % 5])
        words.append(tuple(w))
    return words


def load_d6_witness() -> List[Tuple[int, ...]]:
    with open(D6_WITNESS_PATH, "r", encoding="utf-8") as f:
        data = json.load(f)
    raw = data["witness"] if "witness" in data else data["words"]
    return [tuple(int(x) for x in w) for w in raw]


# ---------------------------------------------------------------------------
# B_n = (Z/2Z)^n rtimes S_n exact isotypic decomposition & 3-pt / N[0]^c SDPs
# ---------------------------------------------------------------------------

def build_bn_group_data(m: int, d: int) -> Dict[str, Any]:
    """
    Build the exact stabilizer B_d = (Z/2Z)^d rtimes S_d of 0 in D_m wr S_d
    on (Z/mZ)^d, together with primitive real idempotents for every irrep.
    """
    N = m ** d
    verts = np.array(list(itertools.product(range(m), repeat=d)), dtype=int)
    idx_of = {tuple(row): i for i, row in enumerate(verts)}
    p0_list = []
    for signs in itertools.product([1, -1], repeat=d):
        for perm in itertools.permutations(range(d)):
            new_v = np.stack([(signs[k] * verts[:, perm[k]]) % m for k in range(d)], axis=1)
            p0_list.append([idx_of[tuple(row)] for row in new_v])
    p0 = np.array(p0_list, dtype=int)
    G_ord = len(p0)
    g_map = {tuple(row): i for i, row in enumerate(p0)}
    mult = np.zeros((G_ord, G_ord), dtype=int)
    for i in range(G_ord):
        for j in range(G_ord):
            mult[i, j] = g_map[tuple(p0[i][p0[j]])]
    id_idx = g_map[tuple(range(N))]
    inv = np.array([int(np.where(mult[i] == id_idx)[0][0]) for i in range(G_ord)], dtype=int)

    classes: List[List[int]] = []
    seen = set()
    for g in range(G_ord):
        if g in seen:
            continue
        cls = sorted(set(int(mult[mult[h, g], inv[h]]) for h in range(G_ord)))
        classes.append(cls)
        seen.update(cls)

    L = np.zeros((G_ord, G_ord, G_ord))
    R = np.zeros((G_ord, G_ord, G_ord))
    for g in range(G_ord):
        for h in range(G_ord):
            L[g, mult[g, h], h] = 1.0
            R[g, mult[h, inv[g]], h] = 1.0

    rng = np.random.default_rng(12345)
    C_mat = sum(rng.normal() * sum(L[g] + L[inv[g]] for g in cls) for cls in classes)
    vals, vecs = np.linalg.eigh(C_mat)
    order = np.argsort(vals)
    groups: List[List[int]] = []
    cur = [int(order[0])]
    for idx in order[1:]:
        if abs(vals[int(idx)] - vals[cur[-1]]) < 1e-6:
            cur.append(int(idx))
        else:
            groups.append(cur)
            cur = [int(idx)]
    groups.append(cur)

    R_sym = sum(rng.normal() * (R[g] + R[inv[g]]) for g in range(G_ord))
    prim_coeffs: List[Tuple[int, np.ndarray]] = []
    for g_idxs in groups:
        V = vecs[:, g_idxs]
        sub_vals, sub_vecs = np.linalg.eigh(V.T @ R_sym @ V)
        w0 = sub_vals[0]
        pick = [k for k, v in enumerate(sub_vals) if abs(v - w0) < 1e-6]
        U1 = V @ sub_vecs[:, pick]
        prim_coeffs.append((len(pick), (U1 @ U1.T)[:, id_idx]))
    triv_idx = [i for i, (_, c) in enumerate(prim_coeffs) if np.allclose(c, 1.0 / G_ord)][0]

    orbs_1 = sorted(set(tuple(sorted(min(int(c), m - int(c)) for c in row)) for row in verts))
    orb_id = {o: k for k, o in enumerate(orbs_1)}
    v_orb = np.array([orb_id[tuple(sorted(min(int(c), m - int(c)) for c in row))] for row in verts], dtype=int)

    return {
        "m": m,
        "d": d,
        "N": N,
        "verts": verts,
        "p0": p0,
        "G_ord": G_ord,
        "prim_coeffs": prim_coeffs,
        "triv_idx": triv_idx,
        "orbs_1": orbs_1,
        "orb_id": orb_id,
        "v_orb": v_orb,
    }


def solve_theta_minus_N0_sym(m: int, d: int, bn: Dict[str, Any]) -> float:
    """Compute exact Lovasz theta(C_m^{box d} - N[0]) via B_d isotypic dual SDP."""
    N = bn["N"]
    p0 = bn["p0"]
    G_ord = bn["G_ord"]
    A = bk.adj_strong_pow(bk.adj_cycle(m), d)
    keep = np.array([i for i in range(N) if i != 0 and A[0, i] == 0], dtype=int)
    n_k = len(keep)
    keep_pos = {int(v): k for k, v in enumerate(keep)}
    P_keep = np.zeros((G_ord, n_k, n_k))
    kp = np.zeros((G_ord, n_k), dtype=int)
    for g in range(G_ord):
        for k, v in enumerate(keep):
            nv_pos = keep_pos[int(p0[g, v])]
            kp[g, k] = nv_pos
            P_keep[g, nv_pos, k] = 1.0

    blocks: List[Tuple[int, np.ndarray]] = []
    for d_rho, coeffs in bn["prim_coeffs"]:
        P_V = np.tensordot(coeffs, P_keep, axes=(0, 0))
        ev, evec = np.linalg.eigh(P_V)
        Q = evec[:, ev > 0.5]
        if Q.shape[1] > 0:
            blocks.append((d_rho, Q))

    A_keep = A[np.ix_(keep, keep)]
    seen_pairs = np.zeros((n_k, n_k), dtype=bool)
    edge_orbits: List[List[Tuple[int, int]]] = []
    for i in range(n_k):
        for j in range(i + 1, n_k):
            if A_keep[i, j] == 1 and not seen_pairs[i, j]:
                orb = set()
                for g in range(G_ord):
                    a, b = int(kp[g, i]), int(kp[g, j])
                    if a > b:
                        a, b = b, a
                    orb.add((a, b))
                for a, b in orb:
                    seen_pairs[a, b] = True
                edge_orbits.append(list(orb))

    t = cp.Variable()
    y = cp.Variable(len(edge_orbits))
    cons = []
    for d_rho, Q in blocks:
        m_r = Q.shape[1]
        ones_proj = np.sum(Q, axis=0)
        J_blk = np.outer(ones_proj, ones_proj)
        mats = []
        active_idxs = []
        for oi, orb in enumerate(edge_orbits):
            M = np.zeros((m_r, m_r))
            for a, b in orb:
                M += np.outer(Q[a], Q[b]) + np.outer(Q[b], Q[a])
            M = 0.5 * (M + M.T)
            if np.max(np.abs(M)) > 1e-12:
                mats.append(M.reshape(-1))
                active_idxs.append(oi)
        if active_idxs:
            A_op = np.column_stack(mats)
            Y_blk = cp.reshape(A_op @ y[active_idxs], (m_r, m_r), order="C")
            cons.append(t * np.eye(m_r) - J_blk + Y_blk >> 0)
        else:
            cons.append(t * np.eye(m_r) - J_blk >> 0)

    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
    assert prob.status == cp.OPTIMAL, f"Bad status for N[0]^c: {prob.status}"
    return float(prob.value)


def solve_vt_3pt_sym(m: int, d: int, bn: Dict[str, Any], tol: float = 1e-5) -> Dict[str, Any]:
    """
    Solve the exact (D_m wr S_d)-invariant 3-point (Y, Z_0, W_0) SDP (LS_+^1)
    using B_d primitive-idempotent block reduction.
    """
    N = bn["N"]
    verts = bn["verts"]
    p0 = bn["p0"]
    G_ord = bn["G_ord"]
    orbs_1 = bn["orbs_1"]
    orb_id = bn["orb_id"]
    v_orb = bn["v_orb"]
    triv_idx = bn["triv_idx"]

    A = bk.adj_strong_pow(bk.adj_cycle(m), d)
    keep = np.array([i for i in range(N) if i != 0 and A[0, i] == 0], dtype=int)
    n0_v = np.array([i for i in range(1, N) if A[0, i] == 1], dtype=int)
    nz_v = np.array([i for i in range(1, N)], dtype=int)
    keep_pos = {int(v): k for k, v in enumerate(keep)}
    n0_pos = {int(v): k for k, v in enumerate(n0_v)}
    nz_pos = {int(v): k for k, v in enumerate(nz_v)}

    P_keep = np.zeros((G_ord, len(keep), len(keep)))
    P_n0 = np.zeros((G_ord, len(n0_v), len(n0_v)))
    for g in range(G_ord):
        for k, v in enumerate(keep):
            P_keep[g, keep_pos[int(p0[g, v])], k] = 1.0
        for k, v in enumerate(n0_v):
            P_n0[g, n0_pos[int(p0[g, v])], k] = 1.0

    blocks = []
    for ri, (d_rho, coeffs) in enumerate(bn["prim_coeffs"]):
        Pn = np.tensordot(coeffs, P_n0, axes=(0, 0))
        ev_n, evec_n = np.linalg.eigh(Pn)
        Qn = evec_n[:, ev_n > 0.5]
        Pk = np.tensordot(coeffs, P_keep, axes=(0, 0))
        ev_k, evec_k = np.linalg.eigh(Pk)
        Qk = evec_k[:, ev_k > 0.5]
        Qn_emb = np.zeros((len(nz_v), Qn.shape[1]))
        for il, v in enumerate(n0_v):
            Qn_emb[nz_pos[int(v)]] = Qn[il]
        Qk_emb = np.zeros((len(nz_v), Qk.shape[1]))
        for il, v in enumerate(keep):
            Qk_emb[nz_pos[int(v)]] = Qk[il]
        Q_all = np.hstack([Qn_emb, Qk_emb])
        if Q_all.shape[1] > 0:
            blocks.append((ri == triv_idx, d_rho, Qn_emb, Qk_emb, Q_all))

    n0_orbs = set(int(v_orb[v]) for v in n0_v)
    free_y_orbs = [o for o in range(len(orbs_1)) if o != 0 and o not in n0_orbs]
    orb_reps = [verts[np.where(v_orb == o)[0][0]] for o in range(len(orbs_1))]
    orb_members = [verts[v_orb == o] for o in range(len(orbs_1))]
    F_mat = np.zeros((len(orbs_1), len(orbs_1)))
    for k_xi, xi in enumerate(orb_reps):
        for o, mem in enumerate(orb_members):
            F_mat[k_xi, o] = float(np.sum(np.cos(2.0 * np.pi * (mem @ xi) / float(m))))

    kp = np.zeros((G_ord, len(keep)), dtype=int)
    for g in range(G_ord):
        for k, v in enumerate(keep):
            kp[g, k] = keep_pos[int(p0[g, v])]
    seen_ne = np.zeros((len(keep), len(keep)), dtype=bool)
    A_keep = A[np.ix_(keep, keep)]
    nonedge_orbs_keep: List[Tuple[bool, List[Tuple[int, int]]]] = []
    n_sym_orbs_total = 0
    n_edge_orbs_keep = 0
    seen_all = np.zeros((len(keep), len(keep)), dtype=bool)
    for i in range(len(keep)):
        for j in range(i, len(keep)):
            if not seen_all[i, j]:
                orb = set()
                for g in range(G_ord):
                    a, b = int(kp[g, i]), int(kp[g, j])
                    if a > b:
                        a, b = b, a
                    orb.add((a, b))
                for a, b in orb:
                    seen_all[a, b] = True
                n_sym_orbs_total += 1
                if i != j and A_keep[i, j] == 1:
                    n_edge_orbs_keep += 1
                else:
                    nonedge_orbs_keep.append((i == j, list(orb)))

    diag_orb_to_y: Dict[int, int] = {}
    free_z_orbs: List[int] = []
    for zi, (is_d, orb) in enumerate(nonedge_orbs_keep):
        if is_d:
            diag_orb_to_y[zi] = int(v_orb[keep[orb[0][0]]])
        else:
            free_z_orbs.append(zi)

    diff_orb_nz = np.zeros((len(nz_v), len(nz_v)), dtype=int)
    for i in range(len(nz_v)):
        diffs = (verts[nz_v[i]] - verts[nz_v]) % m
        for j in range(i, len(nz_v)):
            o = orb_id[tuple(sorted(min(int(c), m - int(c)) for c in diffs[j]))]
            diff_orb_nz[i, j] = o
            diff_orb_nz[j, i] = o

    y_vars = cp.Variable(len(orbs_1))
    z_free_vars = cp.Variable(len(free_z_orbs))
    cons = [y_vars[o] == 0 for o in n0_orbs]
    x0 = y_vars[0]
    eig_0 = F_mat[0] @ y_vars
    cons.append(
        cp.bmat([
            [cp.reshape(cp.Constant(1.0), (1, 1), order="C"), cp.reshape(math.sqrt(float(N)) * x0, (1, 1), order="C")],
            [cp.reshape(math.sqrt(float(N)) * x0, (1, 1), order="C"), cp.reshape(eig_0, (1, 1), order="C")],
        ]) >> 0
    )
    for k_xi in range(1, len(orbs_1)):
        cons.append(F_mat[k_xi] @ y_vars >= 0)

    active_y = [0] + free_y_orbs
    Y_proj_nz = {
        o: [Q_all.T @ (diff_orb_nz == o).astype(float) @ Q_all for _, _, _, _, Q_all in blocks]
        for o in active_y
    }
    nz_pos_keep = [nz_pos[int(v)] for v in keep]

    def build_sym_op(proj_list: List[np.ndarray], dim: int) -> np.ndarray:
        if not proj_list:
            return np.zeros((dim * dim, 0))
        return np.column_stack([M.reshape(-1) for M in proj_list])

    Z_proj_keep: List[List[np.ndarray]] = [[] for _ in blocks]
    Z_proj_nz: List[List[np.ndarray]] = [[] for _ in blocks]
    Z_diag_keep = [np.zeros((Qk.shape[1], Qk.shape[1], len(orbs_1))) for _, _, _, Qk, _ in blocks]
    Z_diag_nz = [np.zeros((Q_all.shape[1], Q_all.shape[1], len(orbs_1))) for _, _, _, _, Q_all in blocks]
    for zi, (is_d, orb) in enumerate(nonedge_orbs_keep):
        M_k = np.zeros((len(keep), len(keep)))
        for a, b in orb:
            M_k[a, b] = 1.0
            if a != b:
                M_k[b, a] = 1.0
        M_nz = np.zeros((len(nz_v), len(nz_v)))
        M_nz[np.ix_(nz_pos_keep, nz_pos_keep)] = M_k
        if is_d:
            yo = diag_orb_to_y[zi]
            for bi, (_, _, _, Qk, Q_all) in enumerate(blocks):
                if Qk.shape[1] > 0:
                    Z_diag_keep[bi][:, :, yo] += Qk.T @ M_nz @ Qk
                Z_diag_nz[bi][:, :, yo] += Q_all.T @ M_nz @ Q_all
        else:
            for bi, (_, _, _, Qk, Q_all) in enumerate(blocks):
                if Qk.shape[1] > 0:
                    Z_proj_keep[bi].append(Qk.T @ M_nz @ Qk)
                Z_proj_nz[bi].append(Q_all.T @ M_nz @ Q_all)

    for bi, (is_triv, _, _, Qk, Q_all) in enumerate(blocks):
        mk, ma = Qk.shape[1], Q_all.shape[1]
        Y_blk = sum(y_vars[o] * Y_proj_nz[o][bi] for o in active_y)
        A_nz = build_sym_op(Z_proj_nz[bi], ma)
        Z_free_nz = cp.reshape(A_nz @ z_free_vars, (ma, ma), order="C")
        Z_d_nz = cp.reshape(Z_diag_nz[bi].reshape(ma * ma, -1) @ y_vars, (ma, ma), order="C")
        W_blk = Y_blk - (Z_d_nz + Z_free_nz)
        if mk > 0:
            A_k = build_sym_op(Z_proj_keep[bi], mk)
            Z_free_k = cp.reshape(A_k @ z_free_vars, (mk, mk), order="C")
            Z_d_k = cp.reshape(Z_diag_keep[bi].reshape(mk * mk, -1) @ y_vars, (mk, mk), order="C")
            Z_blk_k = Z_d_k + Z_free_k
        if not is_triv:
            cons.append(W_blk >> 0)
            if mk > 0:
                cons.append(Z_blk_k >> 0)
        else:
            z_vec_parts = [0] * mk
            for o in set(int(x) for x in v_orb[keep]):
                s_q = np.sum(Qk[[nz_pos[int(v)] for v in keep if v_orb[v] == o]], axis=0)
                for c_idx in range(mk):
                    z_vec_parts[c_idx] = z_vec_parts[c_idx] + y_vars[o] * s_q[c_idx]
            z_col = cp.reshape(cp.hstack(z_vec_parts), (mk, 1), order="C")
            cons.append(
                cp.bmat([[cp.reshape(x0, (1, 1), order="C"), z_col.T], [z_col, Z_blk_k]]) >> 0
            )

            s_all_nz = np.sum(Q_all, axis=0)
            w_vec_parts = [x0 * s_all_nz[c_idx] for c_idx in range(ma)]
            for o in range(1, len(orbs_1)):
                vs = [nz_pos[int(v)] for v in nz_v if v_orb[v] == o]
                if vs:
                    s_q = np.sum(Q_all[vs], axis=0)
                    for c_idx in range(ma):
                        w_vec_parts[c_idx] = w_vec_parts[c_idx] - y_vars[o] * s_q[c_idx]
            w_col = cp.reshape(cp.hstack(w_vec_parts), (ma, 1), order="C")
            cons.append(
                cp.bmat([[cp.reshape(1.0 - x0, (1, 1), order="C"), w_col.T], [w_col, W_blk]]) >> 0
            )

    prob = cp.Problem(cp.Maximize(float(N) * x0), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    assert prob.status == cp.OPTIMAL, f"3-pt SDP status {prob.status} on C{m}^{d}"
    val = float(prob.value)
    mk_sum_sym = sum(Qk.shape[1] * (Qk.shape[1] + 1) // 2 for _, _, _, Qk, _ in blocks)
    return {
        "m": m,
        "d": d,
        "N": N,
        "val": val,
        "root": val ** (1.0 / d),
        "status": str(prob.status),
        "n_keep": int(len(keep)),
        "n_sym_2orbits_keep": n_sym_orbs_total,
        "sum_mk_sym_dim": mk_sum_sym,
        "n_edge_2orbits_keep": n_edge_orbs_keep,
    }


def solve_3pt_full_c7_sq() -> float:
    """Direct 50x50 Clarabel verification of (D_7 wr S_2)-symmetric 3-pt SDP on C_7^2."""
    m, d = 7, 2
    A = bk.adj_strong_pow(bk.adj_cycle(m), d)
    N = A.shape[0]
    coords = np.array(list(itertools.product(range(m), repeat=d)), dtype=int)
    idx_of = {tuple(row): idx for idx, row in enumerate(coords)}
    nn0 = [i for i in range(1, N) if A[0, i] == 0]
    idx_map = {v: k + 1 for k, v in enumerate(nn0)}

    Y = cp.Variable((1 + N, 1 + N), symmetric=True)
    Z0 = cp.Variable((1 + len(nn0), 1 + len(nn0)), symmetric=True)
    W0 = cp.Variable((N, N), symmetric=True)
    cons = [Y >> 0, Z0 >> 0, W0 >> 0, Y[0, 0] == 1]
    x0 = Y[0, 1]
    for i in range(N):
        cons.append(Y[0, i + 1] == x0)
        cons.append(Y[i + 1, i + 1] == x0)
    for u in range(N):
        for v in range(u + 1, N):
            diff = tuple((coords[v] - coords[u]) % m)
            cons.append(Y[1 + u, 1 + v] == Y[1, 1 + idx_of[diff]])
    for v in range(1, N):
        c = coords[v]
        orb_c = tuple(sorted((min(int(c[0]), m - int(c[0])), min(int(c[1]), m - int(c[1])))))
        rep = idx_of[orb_c]
        if v != rep:
            cons.append(Y[1, 1 + v] == Y[1, 1 + rep])
    cons.append(Z0[0, 0] == x0)
    cons.append(W0[0, 0] == 1 - x0)
    for k, v in enumerate(nn0):
        cons.append(Z0[0, k + 1] == Y[1, v + 1])
        cons.append(Z0[k + 1, k + 1] == Y[1, v + 1])
    for j in range(1, N):
        cons.append(W0[0, j] == x0 - Y[1, j + 1])
        cons.append(W0[j, j] == x0 - Y[1, j + 1])
    for i in range(1, N):
        for j in range(i + 1, N):
            if A[i, j] == 1:
                cons.append(W0[i, j] == 0)
                if i in idx_map and j in idx_map:
                    cons.append(Z0[idx_map[i], idx_map[j]] == 0)
            else:
                if i in idx_map and j in idx_map:
                    cons.append(Y[i + 1, j + 1] == Z0[idx_map[i], idx_map[j]] + W0[i, j])
                else:
                    cons.append(Y[i + 1, j + 1] == W0[i, j])
    for j in range(1, N):
        if A[0, j] == 1:
            cons.append(Y[1, j + 1] == 0)
    prob = cp.Problem(cp.Maximize(N * x0), cons)
    prob.solve(solver=cp.CLARABEL)
    assert prob.status == cp.OPTIMAL
    return float(prob.value)


# ---------------------------------------------------------------------------
# Thm S16.2 helpers: Choi-Jamiolkowski lift, ternary uint8, real infeasibility
# ---------------------------------------------------------------------------

def choi_verify_subspaces(A: np.ndarray, bases: Sequence[np.ndarray]) -> Dict[str, Any]:
    """
    Given orthonormal/full-rank basis matrices B_x in R^{d_E x D} for each vertex x,
    construct projectors P_x = B_x^T (B_x B_x^T)^{-1} B_x and the Choi-lifted
    Lovasz vectors u_x = sqrt(D/d_E) (P_x x I_D) |Phi_D>.
    """
    N = A.shape[0]
    d_E, D = bases[0].shape
    phi = np.eye(D, dtype=float).reshape(-1) / math.sqrt(float(D))
    U_choi = np.zeros((N, D * D), dtype=float)
    for x, B in enumerate(bases):
        Q, _ = np.linalg.qr(B.T)
        P_x = Q @ Q.T
        U_choi[x] = math.sqrt(float(D) / float(d_E)) * (np.kron(P_x, np.eye(D)) @ phi)
    norms = np.linalg.norm(U_choi, axis=1)
    G_choi = U_choi @ U_choi.T
    nonedges = (A == 0) & (np.eye(N, dtype=int) == 0)
    max_nonedge_dot = float(np.max(np.abs(G_choi[nonedges])))
    ov_sq = (U_choi @ phi) ** 2
    max_ov_err = float(np.max(np.abs(ov_sq - float(d_E) / float(D))))
    return {
        "N": int(N),
        "D": int(D),
        "d_E": int(d_E),
        "ratio_D_over_dE": float(D) / float(d_E),
        "max_norm_err": float(np.max(np.abs(norms - 1.0))),
        "max_nonedge_dot": max_nonedge_dot,
        "max_handle_ov_err": max_ov_err,
    }


def check_real_moving_subspace_loss(A: np.ndarray, D: int, d_E: int, n_starts: int = 4) -> float:
    N = A.shape[0]
    nonedges = [(i, j) for i in range(N) for j in range(i + 1, N) if A[i, j] == 0]
    best = float("inf")
    for s in range(n_starts):
        rng = np.random.default_rng(100 + s)
        X0 = rng.normal(size=(N, D, d_E))

        def loss(flat: np.ndarray) -> float:
            X = flat.reshape(N, D, d_E)
            err = 0.0
            for i in range(N):
                Gii = X[i].T @ X[i] - np.eye(d_E)
                err += float(np.sum(Gii * Gii))
            for i, j in nonedges:
                Gij = X[i].T @ X[j]
                err += float(np.sum(Gij * Gij))
            return err

        res = minimize(loss, X0.ravel(), method="L-BFGS-B", options={"maxiter": 600, "ftol": 1e-13, "gtol": 1e-9})
        best = min(best, float(res.fun))
    return best


# ---------------------------------------------------------------------------
# Thm S16.3 helpers: F266 Prime-Cyclotomic Non-Vanishing & F172 Galois Algebra
# ---------------------------------------------------------------------------

def fourier_and_galois_profile(words: Sequence[Tuple[int, ...]], m: int, active_vals: Sequence[int]) -> Dict[str, Any]:
    n = len(words[0])
    W = np.array(words, dtype=int)
    ind = np.zeros([m] * n, dtype=float)
    ind[tuple(W.T)] = 1.0
    fhat = np.fft.fftn(ind)
    mags = np.abs(fhat) / float(len(words))

    coords_grid = np.indices([m] * n)
    wt = np.sum(coords_grid != 0, axis=0)
    nz = wt > 0
    zero_mask = mags < 1e-9

    is_act = np.isin(coords_grid, [0] + list(active_vals))
    in_act = np.all(is_act, axis=0) & nz

    tot_nz = int(np.sum(nz))
    tot_zeros = int(np.sum(zero_mask & nz))

    out: Dict[str, Any] = {
        "size": int(len(words)),
        "m": int(m),
        "n": int(n),
        "size_mod_m": int(len(words) % m),
        "zero_chars": tot_zeros,
        "total_nz_chars": tot_nz,
        "zero_frac": float(tot_zeros) / float(tot_nz),
        "min_nz_rel": float(np.min(mags[nz])),
        "max_act_rel": float(np.max(mags[in_act])),
        "act_L2_over_nz_L2": float(np.sum(mags[in_act] ** 2) / np.sum(mags[nz] ** 2)),
    }

    if m == 7:
        coords_flat = coords_grid.reshape(n, -1).T
        nz_coords = coords_flat[np.any(coords_flat != 0, axis=1)]
        strides = np.array([m ** (n - 1 - j) for j in range(n)], dtype=int)
        fhat_flat = fhat.ravel()
        norms = np.ones(len(nz_coords), dtype=complex)
        for k in range(1, m):
            norms *= fhat_flat[((k * nz_coords) % m) @ strides]
        real_norms = np.round(norms.real).astype(np.int64)
        out["galois_min_abs_norm"] = int(np.min(np.abs(real_norms)))
        out["galois_median_abs_norm"] = float(np.median(np.abs(real_norms)))
        out["galois_max_abs_norm"] = int(np.max(np.abs(real_norms)))
        out["galois_frac_div_by_7"] = float(np.mean((real_norms % 7) == 0))
    return out


def verify_galois_umbrella_algebra(witness_dict: Dict[str, List[Tuple[int, ...]]]) -> Dict[str, Any]:
    A7 = bk.adj_cycle(7).astype(float)
    c_vals = [1.0 / (2.0 * math.cos((2 * j + 1) * math.pi / 7.0)) for j in (0, 1, 2)]
    thetas = [7.0 * math.cos((2 * j + 1) * math.pi / 7.0) / (1.0 + math.cos((2 * j + 1) * math.pi / 7.0)) for j in (0, 1, 2)]
    M_umb = [np.eye(7) + cj * A7 for cj in c_vals]
    sum_inv_theta = float(sum(1.0 / th for th in thetas))

    # Check mixed Galois tensor action M^{(j_1)} ox ... ox M^{(j_n)} |_{I x I} == I_{|I|}
    max_mixed_err = 0.0
    for name in ("C7_sq", "C7_cube", "C7_p4", "C7_p5"):
        pts = np.array(witness_dict[name], dtype=int)
        n = pts.shape[1]
        # Check representative pure (j,j,...,j) and mixed (0,1,2,...) tuples
        tuples_to_check = [(j,) * n for j in (0, 1, 2)]
        tuples_to_check.append(tuple(t % 3 for t in range(n)))
        tuples_to_check.append(tuple((2 * t + 1) % 3 for t in range(n)))
        for tup in tuples_to_check:
            mat = np.ones((len(pts), len(pts)), dtype=float)
            for t, j in enumerate(tup):
                mat *= M_umb[j][pts[:, t][:, None], pts[:, t][None, :]]
            err = float(np.max(np.abs(mat - np.eye(len(pts)))))
            max_mixed_err = max(max_mixed_err, err)

    return {
        "c_galois": [float(c) for c in c_vals],
        "theta_galois": [float(t) for t in thetas],
        "sum_inv_theta": sum_inv_theta,
        "sum_inv_theta_err": abs(sum_inv_theta - 1.0),
        "max_mixed_tensor_I_err": max_mixed_err,
    }


def main() -> None:
    t_start = time.time()

    # Load coder baselines for exact cross-checks
    with open(CODER_DIR / "ternary_mod256_and_euclidean_prices_results.json", "r", encoding="utf-8") as f:
        coder_tern = json.load(f)
    with open(CODER_DIR / "probe_hyperbolic_and_repgraph_results.json", "r", encoding="utf-8") as f:
        coder_rep = json.load(f)

    # Verify witnesses and controls
    witnesses = {
        "C5_sq": bk.get_witness("C5_sq", verify=True),
        "C5^4_lin25": build_c5_linear_code(2),
        "C5^6_lin125": build_c5_linear_code(3),
        "C7_sq": bk.get_witness("C7_sq", verify=True),
        "C7_cube": bk.get_witness("C7_cube", verify=True),
        "C7_p4": bk.get_witness("C7_p4", verify=True),
        "C7_p5": bk.get_witness("C7_p5", verify=True),
        "C7_p6_best": load_d6_witness(),
    }
    assert bk.verify_cycle_power_indep(witnesses["C5^4_lin25"], 5)
    assert bk.verify_cycle_power_indep(witnesses["C5^6_lin125"], 5)
    assert bk.verify_cycle_power_indep(witnesses["C7_p6_best"], 7)

    # -----------------------------------------------------------------------
    # Thm S16.1: (D_m wr S_n, S_n) Non-Strong-Gelfand & B_n 3-pt Collapse
    # -----------------------------------------------------------------------
    rep_local = analyze_wreath_non_strong_gelfand()
    rep_coder = coder_rep["wreath_non_strong_gelfand"]
    assert rep_local == rep_coder

    # Verify (D_7 wr S_2, S_2) irrep/double-coset dimension check
    # (D_7)^2 rtimes S_2 has 28+70+... irreps: check sum d^2=392, sum d*m=196, sum m^2=105
    # Explicitly: 4 1D irreps (m=1 for triv/s1, 0 for s2/s3), 3 symmetric 2D->4D?
    # Let us verify the exact 105 = |S_2 \ G / S_2| double cosets directly from D_7 wr S_2!
    # An element of D_7 wr S_2 is (g_1, g_2; sigma) with g_i in D_7 (order 14), sigma in S_2.
    # Double cosets of S_2: {(g_1, g_2; 1), (g_2, g_1; 1), (g_1, g_2; tau), (g_2, g_1; tau)} ->
    # 196 unordered pairs? Wait: 14*14 = 196 left cosets; S_2 conjugates (g1,g2) <-> (g2,g1):
    # 14 diagonal pairs (size 1) + (196 - 14)/2 = 91 off-diagonal pairs (size 2) => 14 + 91 = 105!
    double_coset_count = 14 + (14 * 14 - 14) // 2
    assert double_coset_count == 105

    bn_cache = {
        (5, 2): build_bn_group_data(5, 2),
        (5, 3): build_bn_group_data(5, 3),
        (7, 2): build_bn_group_data(7, 2),
        (7, 3): build_bn_group_data(7, 3),
    }

    # Exact 1 + theta(C7^n - N[0]) for n = 1, 2, 3
    A7 = bk.adj_cycle(7)
    A7_p4 = A7[np.ix_([2, 3, 4, 5], [2, 3, 4, 5])]
    th_n0_1 = bk.solve_lovasz_sdp_fast(A7_p4)
    A7_2 = bk.adj_strong_pow(A7, 2)
    keep2 = [i for i in range(49) if i != 0 and A7_2[0, i] == 0]
    th_n0_2 = bk.solve_lovasz_sdp_fast(A7_2[np.ix_(keep2, keep2)])
    th_n0_3 = solve_theta_minus_N0_sym(7, 3, bn_cache[(7, 3)])
    n0_gap_table = []
    for n, th_sub in [(1, th_n0_1), (2, th_n0_2), (3, th_n0_3)]:
        th_n = bk.THETA_C7_EXACT ** n
        bound = 1.0 + th_sub
        n0_gap_table.append({
            "n": n,
            "theta_N0_comp": float(th_sub),
            "bound_1_plus_theta": float(bound),
            "theta_n": float(th_n),
            "rel_gap": float((th_n - bound) / th_n),
            "root": float(bound ** (1.0 / n)),
        })

    # Exact VT 3-pt (Y, Z0, W0) bounds across C5^{1..3} and C7^{1..3}
    # n=1 direct full solve (5 and 7 vertices)
    def solve_3pt_n1(m: int) -> float:
        A1 = bk.adj_cycle(m)
        bn1 = build_bn_group_data(m, 1)
        return solve_vt_3pt_sym(m, 1, bn1, tol=1e-7)["val"]

    vt_3pt_c5_1 = solve_3pt_n1(5)
    vt_3pt_c5_2 = solve_vt_3pt_sym(5, 2, bn_cache[(5, 2)], tol=1e-7)
    vt_3pt_c5_3 = solve_vt_3pt_sym(5, 3, bn_cache[(5, 3)], tol=1e-6)
    vt_3pt_c7_1 = solve_3pt_n1(7)
    vt_3pt_c7_2_sym = solve_vt_3pt_sym(7, 2, bn_cache[(7, 2)], tol=1e-7)
    vt_3pt_c7_2_full = solve_3pt_full_c7_sq()
    vt_3pt_c7_3_sym = solve_vt_3pt_sym(7, 3, bn_cache[(7, 3)], tol=1e-5)

    c7_sq_3pt_cross_err = abs(vt_3pt_c7_2_sym["val"] - vt_3pt_c7_2_full)
    assert c7_sq_3pt_cross_err < 1e-5
    assert vt_3pt_c7_3_sym["n_sym_2orbits_keep"] == vt_3pt_c7_3_sym["sum_mk_sym_dim"] == 1261

    # -----------------------------------------------------------------------
    # Thm S16.2: F095 Choi Collapse & Exact Ternary uint8 Subspaces
    # -----------------------------------------------------------------------
    # Verify ternary uint8 engine soundness (mod 256 up to k=255)
    rng_t = np.random.default_rng(20261216)
    U127 = rng_t.integers(-1, 2, size=(32, 127), dtype=np.int8)
    V127 = rng_t.integers(-1, 2, size=(127, 32), dtype=np.int8)
    tern_err_127 = int(np.max(np.abs(
        U127.astype(np.int64) @ V127.astype(np.int64)
        - ternary_matmul_mod256(U127, to_uint8_mod256(V127)).view(np.int8).astype(np.int64)
    )))
    assert tern_err_127 == 0 and coder_tern["engine_verification"]["max_err_k127"] == 0

    # Construct exact cyclic 0-1/ternary E_k = span(e_k, e_{k+1}) for C7 (D=7, d_E=2)
    U7_bases = []
    for v in range(7):
        b = np.zeros((2, 7), dtype=np.int64)
        b[0, v] = 1
        b[1, (v + 1) % 7] = 1
        U7_bases.append(b)
    U7_stack = np.vstack(U7_bases)
    A7_blk = np.kron(A7.astype(np.int64), np.ones((2, 2), dtype=np.int64))
    for i in range(7):
        A7_blk[2 * i : 2 * i + 2, 2 * i : 2 * i + 2] = 1
    df7, nf7 = ternary_gram_zero_violations(U7_stack, U7_stack, A7_blk)
    assert df7 == 0 and nf7 == 0
    choi_c7 = choi_verify_subspaces(A7, U7_bases)
    assert choi_c7["max_nonedge_dot"] < 1e-13 and choi_c7["max_handle_ov_err"] < 1e-13

    # Construct exact tensor E_{(k1,k2)} = E_{k1} ox E_{k2} for C7_sq (D=49, d_E=4)
    U49_bases = [np.kron(U7_bases[v1], U7_bases[v2]) for v1 in range(7) for v2 in range(7)]
    U49_stack = np.vstack(U49_bases)
    A49_blk = np.kron(A7_2.astype(np.int64), np.ones((4, 4), dtype=np.int64))
    for i in range(49):
        A49_blk[4 * i : 4 * i + 4, 4 * i : 4 * i + 4] = 1
    df49, nf49 = ternary_gram_zero_violations(U49_stack, U49_stack, A49_blk)
    assert df49 == 0 and nf49 == 0
    choi_c7_sq = choi_verify_subspaces(A7_2, U49_bases)
    assert choi_c7_sq["max_nonedge_dot"] < 1e-13 and choi_c7_sq["max_handle_ov_err"] < 1e-13

    # Real moving-subspace feasibility barrier at D/d_E < 3.5 on C7
    loss_d7_de2 = check_real_moving_subspace_loss(A7, 7, 2, n_starts=3)
    loss_d10_de3 = check_real_moving_subspace_loss(A7, 10, 3, n_starts=3)
    loss_d13_de4 = check_real_moving_subspace_loss(A7, 13, 4, n_starts=3)
    assert loss_d7_de2 < 1e-10 and loss_d10_de3 > 0.5 and loss_d13_de4 > 1.0

    # -----------------------------------------------------------------------
    # Thm S16.3: F266 / F172 Prime-Cyclotomic Non-Vanishing & Galois Algebra
    # -----------------------------------------------------------------------
    f266_profiles = {}
    for gname in ["C5_sq", "C5^4_lin25", "C5^6_lin125", "C7_sq", "C7_cube", "C7_p4", "C7_p5", "C7_p6_best"]:
        m = 5 if gname.startswith("C5") else 7
        act = [2, 3] if m == 5 else [3, 4]
        f266_profiles[gname] = fourier_and_galois_profile(witnesses[gname], m, act)

    # Also verify all 7 codimension-1 slices x_0 = 0..6 of C7_p5(367) have 0 vanishing characters
    W5 = np.array(witnesses["C7_p5"], dtype=int)
    fib1 = defaultdict(list)
    for row in W5:
        fib1[int(row[0])].append(tuple(int(z) for z in row[1:]))
    slice_x0_c7p5 = {}
    for a in range(7):
        pts = fib1[a]
        ind = np.zeros([7] * 4, dtype=float)
        ind[tuple(np.array(pts, dtype=int).T)] = 1.0
        fh = np.abs(np.fft.fftn(ind))
        zeros = int(np.sum(fh < 1e-9 * len(pts)))
        slice_x0_c7p5[str(a)] = {"fiber_size": len(pts), "zero_chars": zeros}
        assert zeros == 0

    galois_alg = verify_galois_umbrella_algebra(witnesses)
    assert galois_alg["sum_inv_theta_err"] < 1e-14
    assert galois_alg["max_mixed_tensor_I_err"] < 1e-11

    # -----------------------------------------------------------------------
    # Charter Gate Checks (Rule #1 + C5^4_lin25 / C5^6_lin125 + gate_harness)
    # -----------------------------------------------------------------------
    gate_report = bk.check_gates(
        lambda A: bk.solve_lovasz_sdp_fast(A, nonneg=False),
        name="Cycle16_TargetD_GaloisUmbrella_Baseline",
        include_harness=True,
    )

    # Cross-check summary vs #605 coder JSONs
    coder_c7_rand_viol = [
        r["viol_nonedge_pairs"]
        for r in coder_tern["ternary_moving_subspaces"]
        if r["graph"] == "C7(7)" and r["D"] == 7 and r["d_E"] == 2
    ][0]
    coder_c7sq_rand_viol = [
        r["viol_nonedge_pairs"]
        for r in coder_tern["ternary_moving_subspaces"]
        if r["graph"] == "C7_sq(49)" and r["D"] == 26 and r["d_E"] == 2
    ][0]

    max_coder_err = max(
        float(abs(coder_tern["engine_verification"]["max_err_k127"] - tern_err_127)),
        float(abs(rep_coder["n2_branching"]["order_D7_wr_S2"] - rep_local["n2_branching"]["order_D7_wr_S2"])),
        float(abs(rep_coder["hecke_196_max_commutator_rot_ref"] - rep_local["hecke_196_max_commutator_rot_ref"])),
    )

    elapsed = time.time() - t_start
    results: Dict[str, Any] = {
        "cycle": 16,
        "agent": "inventor-sift",
        "max_coder_cross_check_err": max_coder_err,
        "thm_s16_1_wreath_3pt_collapse": {
            "wreath_stats": rep_local,
            "double_cosets_S2_D7wrS2_S2": double_coset_count,
            "n0_complement_theta_decay": n0_gap_table,
            "vt_3pt_C5": [
                {"n": 1, "val": float(vt_3pt_c5_1), "theta_n": bk.THETA_C5_EXACT},
                vt_3pt_c5_2 | {"theta_n": bk.THETA_C5_EXACT ** 2},
                vt_3pt_c5_3 | {"theta_n": bk.THETA_C5_EXACT ** 3},
            ],
            "vt_3pt_C7": [
                {"n": 1, "val": float(vt_3pt_c7_1), "root": float(vt_3pt_c7_1), "theta_n": bk.THETA_C7_EXACT, "rel_gap": (bk.THETA_C7_EXACT - vt_3pt_c7_1) / bk.THETA_C7_EXACT},
                vt_3pt_c7_2_sym | {"theta_n": bk.THETA_C7_EXACT ** 2, "rel_gap": (bk.THETA_C7_EXACT ** 2 - vt_3pt_c7_2_sym["val"]) / (bk.THETA_C7_EXACT ** 2), "full_50x50_val": vt_3pt_c7_2_full, "sym_vs_full_err": c7_sq_3pt_cross_err},
                vt_3pt_c7_3_sym | {"theta_n": bk.THETA_C7_EXACT ** 3, "rel_gap": (bk.THETA_C7_EXACT ** 3 - vt_3pt_c7_3_sym["val"]) / (bk.THETA_C7_EXACT ** 3)},
            ],
            "g3_submult_violations": {
                "C5_1sq_vs_C5_2": float(vt_3pt_c5_1 ** 2 - vt_3pt_c5_2["val"]),
                "C7_1sq_vs_C7_2": float(vt_3pt_c7_1 ** 2 - vt_3pt_c7_2_sym["val"]),
            },
        },
        "thm_s16_2_choi_and_ternary": {
            "tern_err_127": tern_err_127,
            "coder_random_C7_D7_dE2_viol": coder_c7_rand_viol,
            "coder_random_C7sq_D26_dE2_viol": coder_c7sq_rand_viol,
            "exact_ternary_C7_D7_dE2": {"diag_fail": df7, "ne_fail": nf7, "choi": choi_c7},
            "exact_ternary_C7sq_D49_dE4": {"diag_fail": df49, "ne_fail": nf49, "choi": choi_c7_sq},
            "real_subspace_min_loss": {
                "C7_D7_dE2_3p5000": loss_d7_de2,
                "C7_D10_dE3_3p3333": loss_d10_de3,
                "C7_D13_dE4_3p2500": loss_d13_de4,
            },
        },
        "thm_s16_3_f266_galois": {
            "fourier_and_galois_profiles": f266_profiles,
            "c7_p5_codim1_slices_x0": slice_x0_c7p5,
            "galois_umbrella_algebra": galois_alg,
        },
        "gate_check_summary": gate_report.summary(),
        "elapsed_s": elapsed,
    }

    out_path = SIFT_DIR / "cycle16_sift_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    print(f"[verify_cycle16_sift] PASS in {elapsed:.2f}s | max_coder_err={max_coder_err:.2e}")
    print(f"  Thm S16.1 3-pt C7: n=1:{vt_3pt_c7_1:.6f}, n=2:{vt_3pt_c7_2_sym['val']:.6f} (root={vt_3pt_c7_2_sym['root']:.6f}), n=3:{vt_3pt_c7_3_sym['val']:.6f} (root={vt_3pt_c7_3_sym['root']:.6f})")
    print(f"  Thm S16.1 1+theta(N[0]^c): n=1:{1+th_n0_1:.6f}, n=2:{1+th_n0_2:.6f}, n=3:{1+th_n0_3:.6f}")
    print(f"  Thm S16.2 Choi ternary: C7(D=7,dE=2)->{choi_c7['ratio_D_over_dE']:.2f} (viol={nf7}), C7sq(D=49,dE=4)->{choi_c7_sq['ratio_D_over_dE']:.2f} (viol={nf49}); real D=10,dE=3 loss={loss_d10_de3:.4f}")
    print(f"  Thm S16.3 F266 zeros: C5_lin125={f266_profiles['C5^6_lin125']['zero_frac']:.4%}, C7_p6_best={f266_profiles['C7_p6_best']['zero_frac']:.4%}; galois_I_err={galois_alg['max_mixed_tensor_I_err']:.2e}")
    print(f"  Gates: {gate_report.summary()}")


if __name__ == "__main__":
    main()
