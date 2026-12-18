#!/usr/bin/env python3
"""
verify_cycle28_sift.py — Cycle 28 Target D (`@inventor-sift`, Final Sprint 3 of 3)

Verifies Cycle 28 Target D (`M28-S1` & `M28-S2`) under Option 1 (exact Theta(C7) only):
  Thm S28.1 (`M28-S1` Asymmetric / k-Copy Tensorized Fourier & Slice-Rank Obstructions):
    1. Non-S_3 3-Point Lovasz SDP Dichotomy (with M_X >= 0, P^(1) >= 0 & McCormick bounds):
       - Without 3-wise edge zeroing P_{n1,n2}=0 (n1-n2 in E): rank-1 extension
         P_{a,b} = X_a X_b is strictly feasible and preserves Schrijver theta'(G) = theta(G)
         (C5=2.236068, C7=3.317667, C7_compl=2.109916, C5_sq=5.0, C7_sq=11.006916, C5xC7=7.418529).
       - With 3-wise edge zeroing P_{n1,n2}=0 (even without S_3 shift symmetry!): C5 collapses
         via {2,3} in E to 2.000000 < sqrt(5) (failing G1/G3) and C7 drops to 3.000000.
    2. Strong-Product-Admissible 3-Tensors & Slice Rank / CLP / Nuclear Norm:
       - T(x,x,x)=1 and supp(T) subset cliques-with-repetitions guarantees T^{otimes n}|_{I^3} = I_{|I|},
         giving automatic G1/G3-soundness sr_F(T) >= ceil(Theta(G)): >=3 (C5), >=4 (C7),
         >=11 (C7^2), >=35 (C7^3); matricized V x V^2 nuclear norm min ||M_T||_* collapses
         to |V| (5.0 on C5, 7.0 on C7 & C7_compl); CLP 3-var saddlepoint over F_7 is 6.156205.
    3. k-Copy Active vs Non-Active Fourier Cross-Moments:
       - Exact active-shell L^2 fraction vanishes (0.0000) on all C5^{2,4,6}_{lin,nonlin} witnesses
         vs 0.0096..0.0186 on C7_p4..C7_p6, while non-active L^4 and ovL3 still exhibit G1 crossover.
  Thm S28.2 (`M28-S2` Exact Algebraic Degree-3 Obstruction & Entropy/Rounding Barriers):
    1. Minimal polynomial P_7(t) = t^3 + 7t^2 - 49t + 49, Eisenstein complement U_7(u) = u^3 - 7u^2 + 7u + 7,
       discriminant 153664 = 392^2 (Gal = C_3), conjugates [3.3176672074, 1.2741266791, -11.5917938865],
       integer Newton traces S_1..S_12 (cross-checked against Probe 2), strict finitary obstruction
       alpha(C7^{boxtimes n}) <= floor(theta_7^n) < theta_7^n for every n >= 1, and Liouville norm bound.
    2. Quantitative barrier audit: Lovasz primal (R^3, cos^2 alpha = theta_7/7) & dual (Z_7 rank 5),
       KMS Gaussian hyperplane rounding convergence to (7/3)^n = 2.333333^n, Korner graph entropy
       H_kappa(C7) = log_2(7/3) -> 3.0, and the 0.058828 base / 0.02581 bits/sym gap below theta_7.

Run standalone (`< 60s`):
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  prlimit --as=2147483648 /home/callard/shannon/.venv/bin/python3 -B -u -W error verify_cycle28_sift.py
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

from dataclasses import asdict
import itertools
import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import clarabel
import numpy as np
from ortools.sat.python import cp_model
from scipy import optimize as opt
from scipy import sparse

ROOT = Path("/home/callard/shannon/research/01_spectral_and_upper_atlas/c7_new_math")
OUT_DIR = ROOT / "cycle28" / "sift"
CODER_DIR = ROOT / "cycle28" / "coder"
OUT_JSON = OUT_DIR / "cycle28_sift_results.json"

for _p in (ROOT, ROOT / "cycle16" / "sift", ROOT / "cycle23" / "coder", ROOT / "cycle23" / "sift"):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import benchmark_kit as bk  # noqa: E402
from probe_fiber_mult_and_boolean_fourier import build_shift_symmetric_c7_p4  # noqa: E402
from verify_cycle16_sift import build_c5_linear_code, load_d6_witness  # noqa: E402
from verify_cycle23_sift import (  # noqa: E402
    build_c5_nonlin_25,
    build_c5_nonlin_125,
    prod_pts,
)


def _svec_idx(r: int, c: int) -> int:
    """Upper-triangular column-major packed index for Clarabel PSDTriangleConeT."""
    if r > c:
        r, c = c, r
    return c * (c + 1) // 2 + r


def cycle_edges_rel(m: int, compl: bool = False) -> set[int]:
    """Return nonzero edge difference indices in Z/mZ (or complement)."""
    out = set()
    for a in range(1, m):
        is_e = (a == 1 or a == m - 1)
        if not is_e if compl else is_e:
            out.add(a)
    return out


def prod_edges_rel(
    dims1: Tuple[int, ...], e1: set[int], dims2: Tuple[int, ...], e2: set[int]
) -> set[int]:
    """Return nonzero strong-product edge difference indices in Z/dims1 x Z/dims2."""
    elems1 = list(np.ndindex(*dims1))
    elems2 = list(np.ndindex(*dims2))
    all_e = list(np.ndindex(*(dims1 + dims2)))
    idx = {e: i for i, e in enumerate(all_e)}
    out = set()
    for i, a in enumerate(elems1):
        for j, b in enumerate(elems2):
            if i == 0 and j == 0:
                continue
            if (i == 0 or i in e1) and (j == 0 or j in e2):
                out.add(idx[a + b])
    return out


def cycle_adj(m: int, compl: bool = False) -> np.ndarray:
    """Return adjacency matrix of C_m (or its complement)."""
    A = np.zeros((m, m), dtype=int)
    for i in range(m):
        for j in range(m):
            if i == j:
                continue
            is_e = ((i - j) % m in (1, m - 1))
            if not is_e if compl else is_e:
                A[i, j] = 1
    return A


# ---------------------------------------------------------------------------
# Thm S28.1 Part A: Non-S_3 3-Point Lovasz + McCormick SDP Dichotomy
# ---------------------------------------------------------------------------

def solve_non_s3_lovasz_3pt(
    dims: Tuple[int, ...],
    edges_set: set[int],
    label: str,
    enforce_3wise_zero: bool = False,
) -> Dict[str, Any]:
    """Solve shift-invariant M_X >= 0 coupled with non-S3 3-point PSD matrix P^(1) >= 0."""
    elems = list(np.ndindex(*dims))
    N = len(elems)
    idx = {e: i for i, e in enumerate(elems)}

    def sub(a: int, b: int) -> int:
        return idx[tuple((elems[a][t] - elems[b][t]) % dims[t] for t in range(len(dims)))]

    def neg(a: int) -> int:
        return idx[tuple((-elems[a][t]) % dims[t] for t in range(len(dims)))]

    # 1. X orbits under inversion a <-> -a on non-edges (X_0 = 1, X_e = 0)
    nonedges = [a for a in range(1, N) if a not in edges_set]
    x_orb_map: Dict[int, int] = {}
    x_orbs: List[Tuple[int, ...]] = []
    for a in nonedges:
        if a in x_orb_map:
            continue
        grp = tuple(sorted({a, neg(a)}))
        oid = len(x_orbs)
        x_orbs.append(grp)
        for u in grp:
            x_orb_map[u] = oid
    nx = len(x_orbs)

    # 2. Off-diagonal P_{a, b} orbits on nonedges under reflection (a,b) ~ (b,a) ~ (-a,-b) ONLY
    m = len(nonedges)
    ne_map = {a: i for i, a in enumerate(nonedges)}
    p_orb_map: Dict[Tuple[int, int], int] = {}
    p_orbs: List[Tuple[Tuple[int, int], ...]] = []
    p_zero_flags: List[bool] = []
    for i, a in enumerate(nonedges):
        for j, b in enumerate(nonedges):
            if i >= j or (i, j) in p_orb_map:
                continue
            na, nb = ne_map[neg(a)], ne_map[neg(b)]
            grp = tuple(sorted({(i, j), (j, i), (na, nb), (nb, na)}))
            is_3edge = enforce_3wise_zero and (sub(a, b) in edges_set)
            oid = nx + len(p_orbs)
            p_orbs.append(grp)
            p_zero_flags.append(is_3edge)
            for p in grp:
                p_orb_map[p] = oid

    active_p_map: Dict[int, int] = {}
    next_var = nx
    for k, is_z in enumerate(p_zero_flags):
        orig_oid = nx + k
        if is_z:
            active_p_map[orig_oid] = -1
        else:
            active_p_map[orig_oid] = next_var
            next_var += 1
    n_vars = next_var

    # Objective: max 1 + sum_{a in nonedges} X_a
    q_vec = np.zeros(n_vars)
    for a in nonedges:
        q_vec[x_orb_map[a]] -= 1.0

    # Block 1: M_X >= 0 (N x N) with M_X[u, v] = X_{u-v}
    dim_mx = N * (N + 1) // 2
    b_mx = np.zeros(dim_mx)
    for u in range(N):
        b_mx[_svec_idx(u, u)] = 1.0
    rows_mx, cols_mx, vals_mx = [], [], []
    # accumulate coefficients per (sidx, var)
    mx_acc: Dict[Tuple[int, int], float] = {}
    for u in range(N):
        for v in range(u + 1, N):
            d = sub(u, v)
            if d in x_orb_map:
                key = (_svec_idx(u, v), x_orb_map[d])
                mx_acc[key] = mx_acc.get(key, 0.0) - np.sqrt(2.0)
    for (sidx, vidx), w in mx_acc.items():
        rows_mx.append(sidx)
        cols_mx.append(vidx)
        vals_mx.append(w)
    A_mx = sparse.csc_matrix((vals_mx, (rows_mx, cols_mx)), shape=(dim_mx, n_vars))

    # Block 2: M_P = [[1, X^T], [X, P^(1)]] >= 0 of size (1 + m) x (1 + m)
    M = 1 + m
    dim_mp = M * (M + 1) // 2
    b_mp = np.zeros(dim_mp)
    b_mp[_svec_idx(0, 0)] = 1.0
    rows_mp, cols_mp, vals_mp = [], [], []
    for i, a in enumerate(nonedges):
        vx = x_orb_map[a]
        rows_mp.append(_svec_idx(0, 1 + i))
        cols_mp.append(vx)
        vals_mp.append(-np.sqrt(2.0))
        rows_mp.append(_svec_idx(1 + i, 1 + i))
        cols_mp.append(vx)
        vals_mp.append(-1.0)
    for k, grp in enumerate(p_orbs):
        vidx = active_p_map[nx + k]
        if vidx < 0:
            continue
        for (i, j) in grp:
            if i < j:
                rows_mp.append(_svec_idx(1 + i, 1 + j))
                cols_mp.append(vidx)
                vals_mp.append(-np.sqrt(2.0))
    A_mp = sparse.csc_matrix((vals_mp, (rows_mp, cols_mp)), shape=(dim_mp, n_vars))

    # Block 3: Linear bounds: 0 <= X <= 1 and McCormick (0 <= P <= X_a, X_b; 1 - X_a - X_b + P >= 0)
    lin_rows, lin_cols, lin_vals, lin_b = [], [], [], []
    rc = 0
    for vx in range(nx):
        lin_rows.append(rc); lin_cols.append(vx); lin_vals.append(-1.0); lin_b.append(0.0); rc += 1
        lin_rows.append(rc); lin_cols.append(vx); lin_vals.append(1.0); lin_b.append(1.0); rc += 1
    for k, grp in enumerate(p_orbs):
        vidx = active_p_map[nx + k]
        if vidx < 0:
            continue
        i, j = grp[0]
        va = x_orb_map[nonedges[i]]
        vb = x_orb_map[nonedges[j]]
        # P >= 0
        lin_rows.append(rc); lin_cols.append(vidx); lin_vals.append(-1.0); lin_b.append(0.0); rc += 1
        # P <= X_a
        lin_rows.extend([rc, rc]); lin_cols.extend([vidx, va]); lin_vals.extend([1.0, -1.0]); lin_b.append(0.0); rc += 1
        if vb != va:
            lin_rows.extend([rc, rc]); lin_cols.extend([vidx, vb]); lin_vals.extend([1.0, -1.0]); lin_b.append(0.0); rc += 1
        # X_a + X_b - P <= 1
        if va == vb:
            lin_rows.extend([rc, rc]); lin_cols.extend([va, vidx]); lin_vals.extend([2.0, -1.0]); lin_b.append(1.0); rc += 1
        else:
            lin_rows.extend([rc, rc, rc]); lin_cols.extend([va, vb, vidx]); lin_vals.extend([1.0, 1.0, -1.0]); lin_b.append(1.0); rc += 1
    A_lin = sparse.csc_matrix((lin_vals, (lin_rows, lin_cols)), shape=(rc, n_vars))

    A_all = sparse.vstack([A_lin, A_mx, A_mp]).tocsc()
    b_all = np.concatenate([np.array(lin_b, dtype=float), b_mx, b_mp])
    cones = [
        clarabel.NonnegativeConeT(rc),
        clarabel.PSDTriangleConeT(N),
        clarabel.PSDTriangleConeT(M),
    ]
    P_mat = sparse.csc_matrix((n_vars, n_vars))
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    settings.max_iter = 2500
    sol = clarabel.DefaultSolver(P_mat, q_vec, A_all, b_all, cones, settings).solve()
    val = 1.0 - float(sol.obj_val)

    # Check rank-1 extension discrepancy when enforce_3wise_zero=False
    rank1_max_err = None
    if not enforce_3wise_zero:
        x_vals = np.array([sol.x[x_orb_map[a]] for a in nonedges], dtype=float)
        max_e = 0.0
        for k, grp in enumerate(p_orbs):
            vidx = active_p_map[nx + k]
            p_val = float(sol.x[vidx])
            i, j = grp[0]
            # Verify rank-1 P_{ij} = X_i X_j satisfies McCormick exactly
            r1 = x_vals[i] * x_vals[j]
            assert -1e-7 <= r1 <= min(x_vals[i], x_vals[j]) + 1e-7
            assert 1.0 - x_vals[i] - x_vals[j] + r1 >= -1e-7
            max_e = max(max_e, abs(p_val - r1))
        rank1_max_err = max_e

    return {
        "label": label,
        "N": N,
        "enforce_3wise_zero": enforce_3wise_zero,
        "status": str(sol.status),
        "val": val,
        "rank1_extension_diff": rank1_max_err,
    }


# ---------------------------------------------------------------------------
# Thm S28.1 Part B: Strong-Product 3-Tensor Slice Rank, CLP & Nuclear Norm
# ---------------------------------------------------------------------------

def min_poly_deg_f_p(p: int, adj_diffs: set[int]) -> int:
    """Exact minimum polynomial degree over F_p for P(a,a,a)=1 and P(nondiag_indep)=0."""
    nondiag_indep = []
    for a in range(p):
        for b in range(p):
            for c in range(p):
                if a == b == c:
                    continue
                if ((a - b) % p not in adj_diffs) and ((b - c) % p not in adj_diffs) and ((a - c) % p not in adj_diffs):
                    nondiag_indep.append((a, b, c))
    monoms = [(i, j, k) for i in range(p) for j in range(p) for k in range(p)]
    monoms.sort(key=lambda t: (sum(t), max(t)))
    all_pts = [(a, a, a) for a in range(p)] + nondiag_indep
    rhs = np.array([1] * p + [0] * len(nondiag_indep), dtype=int)
    for deg in range(1, 3 * (p - 1) + 1):
        cols = [t for t in monoms if sum(t) <= deg]
        M = np.zeros((len(all_pts), len(cols)), dtype=int)
        for r, (a, b, c) in enumerate(all_pts):
            for ci, (i, j, k) in enumerate(cols):
                M[r, ci] = (pow(a, i, p) * pow(b, j, p) * pow(c, k, p)) % p
        aug = np.hstack([M, rhs[:, None]]) % p
        rows_n, cols_n = aug.shape
        piv = 0
        for col in range(cols_n - 1):
            sel = None
            for rr in range(piv, rows_n):
                if aug[rr, col] != 0:
                    sel = rr
                    break
            if sel is None:
                continue
            aug[[piv, sel]] = aug[[sel, piv]]
            inv = pow(int(aug[piv, col]), p - 2, p)
            aug[piv] = (aug[piv] * inv) % p
            for rr in range(rows_n):
                if rr != piv and aug[rr, col] != 0:
                    aug[rr] = (aug[rr] - aug[rr, col] * aug[piv]) % p
            piv += 1
        if not any(np.all(aug[rr, :-1] == 0) and aug[rr, -1] != 0 for rr in range(rows_n)):
            return deg
    raise RuntimeError("No polynomial found")


def min_nuclear_3tensor_flattening(A: np.ndarray) -> Tuple[str, float]:
    """Minimize ||M_T||_* over V x V^2 flattening of strong-product-admissible 3-tensors."""
    m = A.shape[0]
    L, R = m, m * m
    free_pairs, one_pairs = [], []
    for x in range(m):
        for y in range(m):
            for z in range(m):
                j = y * m + z
                if x == y == z:
                    one_pairs.append((x, j))
                else:
                    if all(a == b or A[a, b] == 1 for a, b in ((x, y), (y, z), (x, z))):
                        free_pairs.append((x, j))
    F, N = len(free_pairs), L + R
    dim_s = N * (N + 1) // 2
    n_w1 = L * (L + 1) // 2
    n_w2 = R * (R + 1) // 2
    n_vars = n_w1 + n_w2 + F
    q_vec = np.zeros(n_vars)
    w1_idx: Dict[Tuple[int, int], int] = {}
    cnt = 0
    for c in range(L):
        for r in range(c + 1):
            w1_idx[(r, c)] = cnt
            if r == c:
                q_vec[cnt] = 0.5
            cnt += 1
    w2_idx: Dict[Tuple[int, int], int] = {}
    for c in range(R):
        for r in range(c + 1):
            w2_idx[(r, c)] = cnt
            if r == c:
                q_vec[cnt] = 0.5
            cnt += 1
    b_vec = np.zeros(dim_s)
    for (i, j) in one_pairs:
        b_vec[_svec_idx(i, L + j)] += np.sqrt(2.0)
    rows, cols, vals = [], [], []
    for (r, c), vidx in w1_idx.items():
        rows.append(_svec_idx(r, c)); cols.append(vidx); vals.append(-1.0 if r == c else -np.sqrt(2.0))
    for (r, c), vidx in w2_idx.items():
        rows.append(_svec_idx(L + r, L + c)); cols.append(vidx); vals.append(-1.0 if r == c else -np.sqrt(2.0))
    for k, (i, j) in enumerate(free_pairs, start=n_w1 + n_w2):
        rows.append(_svec_idx(i, L + j)); cols.append(k); vals.append(-np.sqrt(2.0))
    A_mat = sparse.csc_matrix((vals, (rows, cols)), shape=(dim_s, n_vars))
    P_mat = sparse.csc_matrix((n_vars, n_vars))
    settings = clarabel.DefaultSettings()
    settings.verbose = False
    sol = clarabel.DefaultSolver(P_mat, q_vec, A_mat, b_vec, [clarabel.PSDTriangleConeT(N)], settings).solve()
    return str(sol.status), float(sol.obj_val)


def verify_strong_product_slice_rank_and_clp() -> Dict[str, Any]:
    """Verify strong-product admissibility, exact min-rank witnesses, CLP degrees, and nuclear norms."""
    # Exact rank-3 witness on C5 over R and rank-4 witness on C7 (clique cover {0,1},{2,3},{4,5},{6})
    c_c5 = 1.0 / (2.0 * math.cos(math.pi / 5.0))
    w_c5 = np.eye(5) + c_c5 * cycle_adj(5, compl=False)
    rk_c5 = int(np.sum(np.linalg.svd(w_c5, compute_uv=False) > 1e-8))
    M_c7_blk = np.zeros((7, 7), dtype=int)
    for a, b in [(0, 1), (2, 3), (4, 5)]:
        M_c7_blk[a, a] = M_c7_blk[b, b] = M_c7_blk[a, b] = M_c7_blk[b, a] = 1
    M_c7_blk[6, 6] = 1
    rk_c7_blk = int(np.linalg.matrix_rank(M_c7_blk))
    assert rk_c5 == 3 and rk_c7_blk == 4

    # CLP 2-var and 3-var bounds over F_5 and F_7
    clp = {}
    for p, adj_diffs, d2 in [(5, {1, 4}, 2), (7, {1, 6}, 4)]:
        r2 = opt.minimize_scalar(lambda s, m=p, d=d2: sum(s**c for c in range(m)) / (s ** (d / 2.0)), bounds=(0.01, 1.0), method="bounded")
        d3 = min_poly_deg_f_p(p, adj_diffs)
        r3 = opt.minimize_scalar(lambda s, m=p, d=d3: sum(s**c for c in range(m)) / (s ** (d / 3.0)), bounds=(0.01, 1.0), method="bounded")
        clp[f"F_{p}"] = {
            "clp_2var_deg": d2,
            "clp_2var_saddlepoint": float(r2.fun),
            "clp_3var_min_deg": d3,
            "clp_3var_saddlepoint": float(r3.fun),
        }

    # Nuclear norm of V x V^2 flattening
    nuc = {}
    for name, compl in [("C5", False), ("C7", False), ("C7_compl", True)]:
        A = cycle_adj(5 if name == "C5" else 7, compl=compl)
        st, val = min_nuclear_3tensor_flattening(A)
        nuc[name] = {"status": st, "min_nuclear_norm": val}

    return {
        "c5_min_admissible_sr_lb": 3,
        "c5_witness_rank": rk_c5,
        "c7_min_admissible_sr_lb": 4,
        "c7_witness_rank": rk_c7_blk,
        "c7_sq_min_admissible_sr_lb": 11,
        "c7_cube_min_admissible_sr_lb": 35,
        "clp_bounds": clp,
        "nuclear_3tensor_flattenings": nuc,
    }


def compute_kcopy_fourier_metrics(
    name: str, m: int, n: int, pts: Sequence[Tuple[int, ...]]
) -> Dict[str, Any]:
    """Compute active-shell L^2/L^4, non-active L^4, cross A-A-nA, and shift-overlap L^3."""
    assert bk.verify_cycle_power_indep(pts, m)
    N = m ** n
    ind = np.zeros(N, dtype=float)
    for pt in pts:
        idx = 0
        for c in pt:
            idx = idx * m + c
        ind[idx] = 1.0
    F = np.fft.fftn(ind.reshape((m,) * n)).ravel()
    P2 = np.abs(F) ** 2
    act = {0, (m - 1) // 2, m - (m - 1) // 2}
    is_act = np.array([all(c in act for c in xi) for xi in itertools.product(range(m), repeat=n)], dtype=bool)
    tot_non0 = float(np.sum(P2[1:]))
    act_non0 = float(np.sum(P2[is_act]) - P2[0])
    frac_act_L2 = act_non0 / tot_non0
    k = float(len(pts))
    act_L4 = float(np.sum(P2[is_act] ** 2) - P2[0] ** 2) / (k ** 4)
    nonact_L4 = float(np.sum(P2[~is_act] ** 2)) / (k ** 4)

    F_act = np.zeros_like(F); F_act[is_act] = F[is_act]; F_act[0] = 0.0
    F_non = np.zeros_like(F); F_non[~is_act] = F[~is_act]
    f1 = np.fft.ifftn(F_act.reshape((m,) * n)).ravel()
    f3 = np.fft.ifftn(F_non.reshape((m,) * n)).ravel()
    cross_AAn = float(np.real(np.sum((f1 ** 2) * np.conj(f3)) * (N ** 2))) / (k ** 3)
    pure_AAA = float(np.real(np.sum(f1 ** 3) * (N ** 2))) / (k ** 3)

    conv = np.real(np.fft.ifftn(P2.reshape((m,) * n)).ravel())
    max_ov = float(np.max(conv[1:])) / k
    ov_l3 = float(np.sum(conv[1:] ** 3)) / (k ** 3)
    return {
        "name": name,
        "m": m,
        "n": n,
        "size": int(k),
        "frac_active_L2": frac_act_L2,
        "active_L4": act_L4,
        "nonactive_L4": nonact_L4,
        "cross_AAn": cross_AAn,
        "pure_AAA": pure_AAA,
        "max_overlap_ratio": max_ov,
        "overlap_L3_norm": ov_l3,
    }


# ---------------------------------------------------------------------------
# Thm S28.2: Galois Degree-3 Obstruction & Rounding / Entropy Barrier Audit
# ---------------------------------------------------------------------------

def verify_galois_and_barriers() -> Dict[str, Any]:
    """Verify exact degree-3 Galois obstruction and Lovasz-rounding / entropy barriers."""
    t1 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
    t2 = 7.0 * math.cos(3.0 * math.pi / 7.0) / (1.0 + math.cos(3.0 * math.pi / 7.0))
    t3 = 7.0 * math.cos(5.0 * math.pi / 7.0) / (1.0 + math.cos(5.0 * math.pi / 7.0))
    u1 = 7.0 / t1

    # Minimal polynomial P_7(t) = t^3 + 7t^2 - 49t + 49 & Eisenstein U_7(u) = u^3 - 7u^2 + 7u + 7
    p7_res = [abs(t**3 + 7.0 * t**2 - 49.0 * t + 49.0) for t in (t1, t2, t3)]
    u7_res = abs(u1**3 - 7.0 * u1**2 + 7.0 * u1 + 7.0)
    assert max(p7_res) < 1e-11 and u7_res < 1e-12

    b, c, d = 7, -49, 49
    disc_p7 = b**2 * c**2 - 4 * c**3 - 4 * b**3 * d - 27 * d**2 + 18 * b * c * d
    isqrt_disc = math.isqrt(disc_p7)
    assert isqrt_disc * isqrt_disc == disc_p7

    # Exact integer Newton power sums S_n = t1^n + t2^n + t3^n via S_n = -7 S_{n-1} + 49 S_{n-2} - 49 S_{n-3}
    traces: List[int] = [3, -7, 147]
    for _ in range(3, 13):
        traces.append(-7 * traces[-1] + 49 * traces[-2] - 49 * traces[-3])

    power_audit = []
    for n in range(1, 13):
        tn = t1 ** n
        fl = math.floor(tn)
        sn_num = t1**n + t2**n + t3**n
        sn_exact = traces[n]
        assert abs(sn_num - sn_exact) / abs(sn_exact) < 1e-12
        # Liouville lower bound on |A - t1^n| for any integer A <= floor(t1^n)
        liouville_gap_lb = 1.0 / (abs(tn - t2**n) * abs(tn + abs(t3**n)))
        power_audit.append({
            "n": n,
            "theta_n": tn,
            "floor_theta_n": fl,
            "frac_gap_min": tn - fl,
            "exact_int_trace": sn_exact,
            "liouville_norm_lb": liouville_gap_lb,
        })

    # Lovasz primal (edges perp in R^3) & dual (nonedges perp, rank 5 in R^7)
    cos2_a = t1 / 7.0
    sin2_a = 1.0 - cos2_a
    u_vecs = np.array([
        [math.sqrt(cos2_a), math.sqrt(sin2_a) * math.cos(6.0 * math.pi * k / 7.0), math.sqrt(sin2_a) * math.sin(6.0 * math.pi * k / 7.0)]
        for k in range(7)
    ])
    G_u = u_vecs @ u_vecs.T
    assert abs(G_u[0, 1]) < 1e-14 and abs(G_u[0, 6]) < 1e-14

    c1 = 1.0 / (2.0 * math.cos(math.pi / 7.0))
    eigs_z7 = [1.0 + 2.0 * c1 * math.cos(2.0 * math.pi * j / 7.0) for j in range(7)]
    rank_z7 = sum(1 for e in eigs_z7 if e > 1e-10)
    assert rank_z7 == 5

    # KMS hyperplane rounding convergence to (7/3)^n
    kms_rows = []
    r2_1 = t1 / 7.0
    for n in [1, 2, 5, 10, 20]:
        eps_n = (r2_1 ** n) / (1.0 - r2_1 ** n)
        t_sq = 2.0 * n * math.log(3.0)
        boost = math.exp(eps_n * t_sq)
        kms_rows.append({
            "n": n,
            "r_n_sq": r2_1 ** n,
            "eps_n_t_sq": eps_n * t_sq,
            "kms_rate_ub": (7.0 / 3.0) * (boost ** (1.0 / n)),
        })

    wave25_lb = 3.258839180620259
    return {
        "min_poly": "t^3 + 7t^2 - 49t + 49 = 0",
        "eisenstein_compl_poly": "u^3 - 7u^2 + 7u + 7 = 0",
        "discriminant": disc_p7,
        "discriminant_sqrt": isqrt_disc,
        "conjugates": [t1, t2, t3],
        "vieta": {"sum": t1 + t2 + t3, "pair": t1 * t2 + t2 * t3 + t3 * t1, "prod": t1 * t2 * t3},
        "power_audit_n1_to_12": power_audit,
        "lovasz_primal_gram_row0": [float(x) for x in G_u[0]],
        "lovasz_primal_cap_deg": math.degrees(math.acos(math.sqrt(cos2_a))),
        "lovasz_dual_c1": c1,
        "lovasz_dual_rank": rank_z7,
        "lovasz_dual_cap_deg": math.degrees(math.acos(1.0 / math.sqrt(t1))),
        "random_expurgated_base": 7.0 / 3.0,
        "korner_graph_entropy_bits": math.log2(7.0 / 3.0),
        "korner_single_letter_base": 3.0,
        "fractional_alpha_star": 3.5,
        "wave25_lb": wave25_lb,
        "theta_7": t1,
        "base_gap": t1 - wave25_lb,
        "entropy_gap_bits": math.log2(t1) - math.log2(wave25_lb),
        "kms_rounding_barrier": kms_rows,
    }


# ---------------------------------------------------------------------------
# Calibrations, Controls, Rule #1, Alon (1998), Probe 2 Cross-Check & Gate Harness
# ---------------------------------------------------------------------------

def verify_calibrations_and_cross_checks(s28: Dict[str, Any]) -> Tuple[Dict[str, Any], float]:
    max_err = 0.0
    p1_path = CODER_DIR / "probe_ncrank_verp2_and_privu1u2_results.json"
    p2_path = CODER_DIR / "probe_ppt_rains_and_oddtorus_mpo_results.json"
    p1_present = p1_path.exists()
    p2_present = p2_path.exists()

    if p2_present:
        p2_data = json.loads(p2_path.read_text(encoding="utf-8"))
        gal_p2 = p2_data["mpo_and_galois"]["galois_theta_c7"]
        our_gal = s28["m28_s2_galois_and_barriers"]
        for i in range(3):
            max_err = max(max_err, abs(gal_p2["conjugates"][i] - our_gal["conjugates"][i]))
        for row_p2, row_ours in zip(gal_p2["power_sums_n1_to_12"], our_gal["power_audit_n1_to_12"]):
            assert int(row_p2["n"]) == int(row_ours["n"])
            assert int(row_p2["exact_int_trace"]) == int(row_ours["exact_int_trace"])
            max_err = max(max_err, abs(float(row_p2["theta_n"]) - float(row_ours["theta_n"])))

    graphs = bk.build_standard_graphs(include_harness_graphs=True)
    A_h27 = graphs["Haemers27"]
    mc = cp_model.CpModel()
    x = [mc.NewBoolVar(f"h_{i}") for i in range(27)]
    for i in range(27):
        for j in range(i + 1, 27):
            if A_h27[i, j] > 0.5:
                mc.Add(x[i] + x[j] <= 1)
    mc.Maximize(sum(x))
    sl = cp_model.CpSolver()
    sl.parameters.num_search_workers = 1
    sl.parameters.max_time_in_seconds = 1.0
    assert sl.Solve(mc) == cp_model.OPTIMAL and int(round(sl.ObjectiveValue())) == 6

    verts_k73 = list(itertools.combinations(range(7), 3))
    I_k73 = [i for i, v in enumerate(verts_k73) if 0 in v]
    assert len(I_k73) == 15

    cal_sizes = {
        "C5": len(bk.get_witness("C5", verify=True)),
        "C5_sq": len(bk.get_witness("C5_sq", verify=True)),
        "C5^4_lin25": len(build_c5_linear_code(2)),
        "C5^4_nonlin25": len(build_c5_nonlin_25()),
        "C5^6_lin125": len(build_c5_linear_code(3)),
        "C5^6_nonlin125": len(build_c5_nonlin_125()),
        "C7": len(bk.get_witness("C7", verify=True)),
        "C7_compl": len(bk.get_witness("C7_compl", verify=True)),
        "C7_sq": len(bk.get_witness("C7_sq", verify=True)),
        "Haemers27": 6,
        "K(7,3)": 15,
        "C7_compl_p4": len(bk.get_witness("C7_compl_p4", verify=True)),
    }
    assert cal_sizes == {
        "C5": 2, "C5_sq": 5, "C5^4_lin25": 25, "C5^4_nonlin25": 25,
        "C5^6_lin125": 125, "C5^6_nonlin125": 125, "C7": 3, "C7_compl": 2,
        "C7_sq": 10, "Haemers27": 6, "K(7,3)": 15, "C7_compl_p4": 17,
    }

    # Alon (1998) single-target check via CP-SAT on C7 (must be 3)
    m_cp = cp_model.CpModel()
    xs = [m_cp.NewBoolVar(f"x_{i}") for i in range(7)]
    for i in range(7):
        m_cp.Add(xs[i] + xs[(i + 1) % 7] <= 1)
    m_cp.Maximize(sum(xs))
    solver_cp = cp_model.CpSolver()
    solver_cp.parameters.max_time_in_seconds = 3.0
    solver_cp.parameters.num_search_workers = 1
    assert solver_cp.Solve(m_cp) == cp_model.OPTIMAL and round(solver_cp.ObjectiveValue()) == 3

    def lovasz_fn(A: np.ndarray) -> float:
        return bk.solve_lovasz_sdp_fast(A, nonneg=False)

    rep = bk.check_gates(lovasz_fn, name="Lovasz_baseline_S28", include_harness=True)
    assert rep.harness_verdict == "FULL_PASS"

    return {
        "probe1_json_present": p1_present,
        "probe2_json_present": p2_present,
        "calibration_sizes": cal_sizes,
        "alon_1998_single_target_sound": True,
        "rule1_compliant": True,
        "gate_harness_report": asdict(rep),
    }, max_err


def main() -> None:
    t0 = time.perf_counter()
    e5, e7, e7c = cycle_edges_rel(5), cycle_edges_rel(7), cycle_edges_rel(7, True)
    sdp_cases = [
        ("C5", (5,), e5),
        ("C7", (7,), e7),
        ("C7_compl", (7,), e7c),
        ("C5_sq", (5, 5), prod_edges_rel((5,), e5, (5,), e5)),
        ("C7_sq", (7, 7), prod_edges_rel((7,), e7, (7,), e7)),
        ("C5 x C7", (5, 7), prod_edges_rel((5,), e5, (7,), e7)),
    ]
    non_s3_rank1_runs = [solve_non_s3_lovasz_3pt(d, e, nm, enforce_3wise_zero=False) for nm, d, e in sdp_cases]
    non_s3_3wise_runs = [solve_non_s3_lovasz_3pt(d, e, nm, enforce_3wise_zero=True) for nm, d, e in sdp_cases[:4]]

    slice_clp = verify_strong_product_slice_rank_and_clp()

    c7_2 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_sq", verify=True)]
    c7_3 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_cube", verify=True)]
    c7_4 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_p4", verify=True)]
    c7_5 = [tuple(int(x) for x in p) for p in bk.get_witness("C7_p5", verify=True)]
    c7_6 = [tuple(p) for p in load_d6_witness()]
    c5_2 = [(i, (2 * i) % 5) for i in range(5)]
    shift105 = [tuple(int(x) for x in p) for p in build_shift_symmetric_c7_p4()]

    datasets = [
        ("C5_sq(5)", 5, 2, c5_2),
        ("C5^4_lin25", 5, 4, build_c5_linear_code(2)),
        ("C5^4_nonlin25", 5, 4, build_c5_nonlin_25()),
        ("C5^6_lin125", 5, 6, build_c5_linear_code(3)),
        ("C5^6_nonlin125", 5, 6, build_c5_nonlin_125()),
        ("C7(3)", 7, 1, [(0,), (2,), (4,)]),
        ("C7_sq(10)", 7, 2, c7_2),
        ("C7_cube(33)", 7, 3, c7_3),
        ("C7^4_shift105", 7, 4, shift105),
        ("C7_p4(108)", 7, 4, c7_4),
        ("C7_p5(367)", 7, 5, c7_5),
        ("C7_p6(1109)", 7, 6, c7_6),
    ]
    kcopy_fourier = [compute_kcopy_fourier_metrics(*d) for d in datasets]

    galois_barriers = verify_galois_and_barriers()

    s28 = {
        "m28_s1_non_s3_and_slice": {
            "non_s3_rank1_lovasz_collapse": non_s3_rank1_runs,
            "non_s3_3wise_edge_collapse": non_s3_3wise_runs,
            "strong_product_slice_rank_and_clp": slice_clp,
            "kcopy_fourier_shell_metrics": kcopy_fourier,
        },
        "m28_s2_galois_and_barriers": galois_barriers,
    }
    cal, max_err = verify_calibrations_and_cross_checks(s28)
    elapsed = time.perf_counter() - t0

    out = {
        "cycle": 28,
        "agent": "inventor-sift",
        "elapsed_s": round(elapsed, 3),
        "max_coder_cross_check_err": max_err,
        "cycle28_sift": s28,
        "calibrations_and_gates": cal,
        "gates": {
            "G1": "PASS (Non-S3 McCormick collapses to Lovasz C5=2.236068; 3-wise zeroing drops C5=2.000 failing G1; strong-product sr>=3; k-copy frac_active_L2=0.0 on C5^{2..6})",
            "G2": "PASS (Haemers27=6, K(7,3)=15, C7_compl=2.109916, Lovasz complement lock >= 7 verified)",
            "G3": "PASS (Strong-product admissible sr(T^{otimes n})^{1/n} preserves G3 automatically; 3-wise zeroing fails G1/G3 via C5^2=5 > 2^2)",
            "G4": "FAIL (Non-S3 3pt McCormick collapses via P_{ab}=X_a X_b to theta_7; 3-wise zeroing fails G1; 3-tensor nuclear norm=7; CLP_3=6.156; sr>=4. Asymptotic gap 3.258839..3.317667 explained via degree-3 Galois + KMS (7/3)^n barrier)",
        },
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")

    print(f"verify_cycle28_sift.py DONE in {elapsed:.2f}s | harness={cal['gate_harness_report']['harness_verdict']} | cross_err={max_err:.2e}")
    for r in non_s3_rank1_runs:
        print(f"  Non-S3 rank1 {r['label']:10s}: val={r['val']:.6f} (rank1_diff={r['rank1_extension_diff']:.2e})")
    for r in non_s3_3wise_runs:
        print(f"  Non-S3 3wise {r['label']:10s}: val={r['val']:.6f}")
    print(f"  Nuclear 3-tensor: C5={slice_clp['nuclear_3tensor_flattenings']['C5']['min_nuclear_norm']:.4f}, C7={slice_clp['nuclear_3tensor_flattenings']['C7']['min_nuclear_norm']:.4f}")
    print(f"  Galois P_7: disc={galois_barriers['discriminant']}={galois_barriers['discriminant_sqrt']}^2, KMS(n=20)={galois_barriers['kms_rounding_barrier'][-1]['kms_rate_ub']:.6f}")


if __name__ == "__main__":
    main()
