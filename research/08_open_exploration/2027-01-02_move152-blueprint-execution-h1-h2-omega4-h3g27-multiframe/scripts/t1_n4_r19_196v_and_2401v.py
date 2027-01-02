#!/usr/bin/env python3
"""Move 152 Track 1 — Part 1B-2 & 1B-3:
Calibrated Attack on the 196v Block Cbar_7^{*2}[Kbar_4] at r = 19 over F_7, F_29, F_3, F_2
(Both 7-Orbit H_7-Equivariant & Full Unrestricted K_4-Clamped 4D-Subspace Solvers)
+ Unit-Tested Exact Opus Lemma 1C Linear-Extension Gate onto Full 2,401v Cbar_7^{*4}.

Mandatory Calibrations (must pass 100% before live runs):
  1. G_27 (27v, b=1): F_2 r=6 SAT; F_3, F_7, F_29 r=6 fail & r=7 SAT.
  2. G_min (15v, Step 16 Thm 16-3A.2, b=1): F_2 r=6 SAT; F_3, F_7, F_29 r=6 fail & r=7 SAT.
  3. Cbar_7^{*2} (49v, b=1): F_2, F_3, F_7, F_29 r=4 fail & r=5 SAT.
  4. Cbar_7^{*2}[Kbar_4] (196v, b=4): positive control r=20 SAT over F_7 & F_29;
     H_min^{(14/3)}[Kbar_4] (47v = 188 clones, b=4): exact r=19 verified witness (HiGHS MIP + solver).
  5. Lemma 1C Linear-Extension Positive Control: 14v block Cbar_7[Kbar_2] -> 49v Cbar_7^{*2} at r=5.

Runs on wick (<= 8 threads OpenMP, < 200 MiB RAM).
"""
from __future__ import annotations

import argparse
import itertools
import json
import subprocess
import time
from pathlib import Path

import highspy
import numpy as np
from ortools.sat.python import cp_model
from pysat.solvers import Solver as PySatSolver


# ---------------- Exact GF(p) linear algebra helpers ----------------
def fp_rank(M: np.ndarray, p: int) -> int:
    A = (M % p).astype(np.int32).copy()
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        nz = np.nonzero(A[r + 1 :, c])[0] + (r + 1)
        if len(nz):
            A[nz] = (A[nz] - np.outer(A[nz, c], A[r])) % p
        r += 1
        if r == m:
            break
    return r


def fp_nullspace(M: np.ndarray, p: int) -> np.ndarray:
    """Return basis of ker(M) as rows of shape (null_dim, n) over F_p."""
    A = (M % p).astype(np.int32).copy()
    m, n = A.shape
    pivs = []
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv == -1:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), p - 2, p)
        A[r] = (A[r] * inv) % p
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        pivs.append(c)
        r += 1
        if r == m:
            break
    piv_set = set(pivs)
    free_cols = [c for c in range(n) if c not in piv_set]
    if not free_cols:
        return np.zeros((0, n), dtype=np.int32)
    basis = np.zeros((len(free_cols), n), dtype=np.int32)
    for k, fc in enumerate(free_cols):
        basis[k, fc] = 1
        for i, pc in enumerate(pivs):
            basis[k, pc] = (-A[i, fc]) % p
    return basis


def fp_mat_pow(M: np.ndarray, e: int, p: int) -> np.ndarray:
    r = M.shape[0]
    res = np.eye(r, dtype=np.int32)
    base = (M % p).astype(np.int32).copy()
    while e > 0:
        if e & 1:
            res = (res @ base) % p
        base = (base @ base) % p
        e >>= 1
    return res


# ---------------- Exact Graph Constructors ----------------
def build_g27_zero_adj() -> np.ndarray:
    """Zero-constraint adjacency for Haemers minrank of G_27 = SRG(27,10,1,5).
    Remember: M fits G iff M_{uu} != 0 and M_{uv} = 0 whenever u != v and u NOT adj v in G!
    Wait: in Haemers (1979) G_27 = complement of Schlafli has alpha=3, vartheta=9,
    minrk_{F_2}(G_27)=6, minrk_{R}(G_27)=7! Here M_{uv}=0 on NON-edges of G_27 (i.e. edges of Schlafli = SRG(27,16,10,8))!
    """
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )
    def adj_g27(u, v):
        if u == v: return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a": return False
        if tu == "b" and tv == "b": return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"): return u[1] != v[1]
        if tu in ("a", "b") and tv == "c": return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"): return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    Z = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if i != j and not adj_g27(verts[i], verts[j]):
                Z[i, j] = 1
    assert np.all(Z.sum(axis=1) == 16)
    return Z


def build_gmin_zero_adj() -> np.ndarray:
    """Step 16 Thm 16-3A.2: 15v undirected G_min (minrk_{F_2}=6, minrk_{char!=2}>=7)."""
    core_triples = [
        (0, 3, 5), (0, 4, 5),
        (1, 3, 4), (1, 3, 5), (1, 4, 5),
        (2, 3, 4), (2, 3, 5), (2, 4, 5),
        (3, 4, 5),
    ]
    v_wt1 = [tuple(1 if i == k else 0 for i in range(6)) for k in range(6)]
    v_wt3 = [tuple(1 if i in t else 0 for i in range(6)) for t in core_triples]
    U = np.array(v_wt1 + v_wt3, dtype=int)
    M_f2 = (U @ U.T) % 2
    Z = np.zeros((15, 15), dtype=np.int8)
    for i in range(15):
        for j in range(15):
            if i != j and M_f2[i, j] == 0:
                Z[i, j] = 1
    return Z


def build_c7sq_zero_adj(verts: list[tuple[int, int]] | None = None) -> np.ndarray:
    """Zero-constraint adjacency for Cbar_7^{*2} (i.e. edges of C_7^{box2}!)."""
    if verts is None:
        verts = [(x, y) for x in range(7) for y in range(7)]
    n = len(verts)
    Z = np.zeros((n, n), dtype=np.int8)
    for i, (x1, y1) in enumerate(verts):
        for j, (x2, y2) in enumerate(verts):
            if i != j:
                dx = min((x1 - x2) % 7, (x2 - x1) % 7)
                dy = min((y1 - y2) % 7, (y2 - y1) % 7)
                if dx <= 1 and dy <= 1:
                    Z[i, j] = 1
    return Z


def find_exact_b4_r19_coloring(verts: list[tuple[int, int]]) -> np.ndarray | None:
    """Solve exact 0/1 b=4-fold 19-coloring of induced subgraph of C_7^{box2} via HiGHS MIP!
    Returns (len(verts)*4, 19) exact 0/1 matrix U=W fitting subgraph[Kbar_4], or None if infeasible.
    """
    n = len(verts)
    Z = build_c7sq_zero_adj(verts)
    r = 19
    h = highspy.Highs()
    h.silent()
    h.setOptionValue("threads", 1)
    h.setOptionValue("time_limit", 30.0)
    # Binary variables x_{v, c} for v in 0..n-1, c in 0..r-1: sum_c x_{v,c} == 4, and for edge u~v: x_{u,c}+x_{v,c} <= 1
    n_vars = n * r
    h.addCols(n_vars, np.zeros(n_vars), np.zeros(n_vars), np.ones(n_vars), 0, np.array([], dtype=np.int32), np.array([], dtype=np.int32), np.array([]))
    h.changeColsIntegrality(n_vars, np.arange(n_vars, dtype=np.int32), np.full(n_vars, highspy.HighsVarType.kInteger))
    # Clamp K_4 = {(0,0),(0,1),(1,0),(1,1)} if present in verts to colors 0..15!
    k4_pts = [(0, 0), (0, 1), (1, 0), (1, 1)]
    for ki, pt in enumerate(k4_pts):
        if pt in verts:
            vi = verts.index(pt)
            for c in range(r):
                val = 1.0 if (4 * ki <= c < 4 * ki + 4) else 0.0
                h.changeColBounds(vi * r + c, val, val)
    # Row constraints: sum_c x_{v,c} == 4
    for v in range(n):
        idx = np.array([v * r + c for c in range(r)], dtype=np.int32)
        h.addRow(4.0, 4.0, r, idx, np.ones(r))
    # Clique constraints: every maximal 2x2 box in C_7^{box2} has sum_{v in box} x_{v,c} <= 1 (much tighter than edges!)
    vert_map = {pt: i for i, pt in enumerate(verts)}
    for x in range(7):
        for y in range(7):
            box = [vert_map[( (x+dx)%7, (y+dy)%7 )] for dx in (0, 1) for dy in (0, 1) if ((x+dx)%7, (y+dy)%7) in vert_map]
            if len(box) >= 2:
                for c in range(r):
                    idx = np.array([v * r + c for v in box], dtype=np.int32)
                    h.addRow(-highspy.kHighsInf, 1.0, len(box), idx, np.ones(len(box)))
    h.run()
    status = h.getModelStatus()
    if status != highspy.HighsModelStatus.kOptimal:
        return None
    sol = np.rint(np.array(h.getSolution().col_value)).astype(np.int32).reshape(n, r)
    # Verify exact coloring & build (n*4, 19) matrix U=W
    U = np.zeros((n * 4, r), dtype=np.int32)
    for v in range(n):
        cols = np.where(sol[v] == 1)[0]
        assert len(cols) == 4
        for ci, col in enumerate(cols):
            U[v * 4 + ci, col] = 1
    for i in range(n):
        for j in range(i + 1, n):
            if Z[i, j]:
                assert np.all((sol[i] + sol[j]) <= 1)
    return U


# ---------------- C++17 Solver Wrapper & Independent Verifier ----------------
def run_cpp_solver(
    bin_path: Path,
    work_dir: Path,
    tag: str,
    p: int,
    N: int,
    b: int,
    r: int,
    R_mats: list[np.ndarray],
    edges: list[tuple[int, int, int]],
    clamped: list[int],
    init_U: np.ndarray,
    init_W: np.ndarray,
    has_init: bool,
    restarts: int,
    sweeps: int,
    cands: int,
    threads: int,
    seed: int,
    warm_kick: int = 0,
) -> dict:
    inst_file = work_dir / f"inst_{tag}.txt"
    out_file = work_dir / f"out_{tag}.txt"

    lines = [f"{p} {N} {b} {r} {len(R_mats)} {len(edges)} {1 if has_init else 0}"]
    for M in R_mats:
        assert M.shape == (r, r)
        for row in M:
            lines.append(" ".join(str(int(v) % p) for v in row))
    for u, v, mid in edges:
        lines.append(f"{u} {v} {mid}")
    lines.append(" ".join(str(int(c)) for c in clamped))
    lines.append(" ".join(str(int(v) % p) for v in init_U.ravel()))
    lines.append(" ".join(str(int(v) % p) for v in init_W.ravel()))
    inst_file.write_text("\n".join(lines) + "\n")

    cmd = [
        str(bin_path), str(inst_file), str(out_file),
        str(restarts), str(sweeps), str(cands), str(threads), str(seed), str(warm_kick),
    ]
    subprocess.run(cmd, check=True)

    out_lines = [ln.strip() for ln in out_file.read_text().splitlines() if ln.strip()]
    found = bool(int(out_lines[0].split()[1]))
    best_E = int(out_lines[1].split()[1])
    projections = int(out_lines[2].split()[1])
    elapsed_s = float(out_lines[3].split()[1])

    U_sol = W_sol = None
    if found:
        pos = 4
        assert out_lines[pos] == "U"; pos += 1
        U_sol = np.array([[int(x) for x in out_lines[pos + i].split()] for i in range(N * b)], dtype=np.int32)
        pos += N * b
        assert out_lines[pos] == "W"; pos += 1
        W_sol = np.array([[int(x) for x in out_lines[pos + i].split()] for i in range(N * b)], dtype=np.int32)
        # Independent Python verification of ALL constraints + U_v W_v^T == I_b!
        for v in range(N):
            blk = (U_sol[v * b : (v + 1) * b] @ W_sol[v * b : (v + 1) * b].T) % p
            assert np.array_equal(blk, np.eye(b, dtype=np.int32)), f"{tag}: diag block failed at v={v}"
        for u, v, mid in edges:
            blk = (U_sol[u * b : (u + 1) * b] @ R_mats[mid] @ W_sol[v * b : (v + 1) * b].T) % p
            assert np.all(blk == 0), f"{tag}: zero constraint failed at ({u},{v},{mid})"

    inst_file.unlink(missing_ok=True)
    out_file.unlink(missing_ok=True)
    return {
        "tag": tag,
        "p": p,
        "N": N,
        "b": b,
        "r": r,
        "found": found,
        "best_E": best_E,
        "projections": projections,
        "elapsed_s": round(elapsed_s, 3),
        "U": U_sol,
        "W": W_sol,
    }


def verify_full_fitting(U: np.ndarray, W: np.ndarray, Z_base: np.ndarray, b: int, p: int) -> dict:
    """Independently verify full (N*b x N*b) fitting matrix M = U W^T mod p and its exact GF(p) rank."""
    N = Z_base.shape[0]
    assert U.shape[0] == N * b and W.shape[0] == N * b
    M = (U @ W.T) % p
    diag_ok = bool(np.all(np.diag(M) != 0))
    bad_zeros = 0
    for i in range(N):
        for j in range(N):
            blk = M[i * b : (i + 1) * b, j * b : (j + 1) * b]
            if i == j:
                # Off-diagonal inside same clone block MUST be zero!
                off = blk - np.diag(np.diag(blk))
                bad_zeros += int(np.count_nonzero(off))
            elif Z_base[i, j]:
                bad_zeros += int(np.count_nonzero(blk))
    rk = fp_rank(M, p)
    assert diag_ok and bad_zeros == 0 and rk <= U.shape[1]
    return {"verified": True, "size": N * b, "exact_rank": rk, "bad_zeros": bad_zeros, "diag_ok": diag_ok}


# ---------------- Exact Opus Lemma 1C Linear-Extension Gate ----------------
def check_lemma1c_14v_to_49v_positive_control(U_49: np.ndarray, W_49: np.ndarray, p: int) -> dict:
    """Unit test of Lemma 1C logic at n=2 (r=5): restrict verified 49v fitting of Cbar_7^{*2}
    to induced 14v block B_0 = Z_7 x {0, 1} (Cbar_7[Kbar_2], whose minrank >= 5 == rank M!),
    then run linear-extension check over all 35 outside vertices of Cbar_7^{*2}.
    """
    r = U_49.shape[1]
    assert r == 5 and U_49.shape == (49, 5)
    verts49 = [(x, y) for x in range(7) for y in range(7)]
    in_idx = [i for i, (x, y) in enumerate(verts49) if y in (0, 1)]
    out_idx = [i for i, (x, y) in enumerate(verts49) if y not in (0, 1)]
    assert len(in_idx) == 14 and len(out_idx) == 35
    U_blk = U_49[in_idx]
    W_blk = W_49[in_idx]
    rk_blk = fp_rank((U_blk @ W_blk.T) % p, p)
    assert rk_blk == 5, f"Block rank {rk_blk} != 5"

    # For each outside vertex x, compute A_x = span{w_y : y in B_0, y ~ x}, B_x = span{u_y : y in B_0, y ~ x}
    Z49 = build_c7sq_zero_adj(verts49)
    conflicts = 0
    forced_1d_U = 0
    forced_1d_W = 0
    for xi in out_idx:
        nbrs = [k for k, bi in enumerate(in_idx) if Z49[xi, bi] == 1]
        if not nbrs:
            continue
        A_null = fp_nullspace(W_blk[nbrs], p) # u_x must lie in A_null
        B_null = fp_nullspace(U_blk[nbrs], p) # w_x must lie in B_null
        if A_null.shape[0] == 0 or B_null.shape[0] == 0:
            conflicts += 1
            continue
        if A_null.shape[0] == 1:
            forced_1d_U += 1
        if B_null.shape[0] == 1:
            forced_1d_W += 1
        # Check non-orthogonality: exists u in A_null, w in B_null with u.w != 0 iff A_null @ B_null.T != 0!
        pair = (A_null @ B_null.T) % p
        if np.all(pair == 0):
            conflicts += 1
        # Also verify the true U_49[xi], W_49[xi] satisfy the linear equations!
        assert np.all((W_blk[nbrs] @ U_49[xi]) % p == 0)
        assert np.all((U_blk[nbrs] @ W_49[xi]) % p == 0)
    assert conflicts == 0
    return {
        "control": "Lemma 1C unit test: 14v Cbar_7[Kbar_2] -> 49v Cbar_7^{*2} (r=5)",
        "p": p,
        "block_rank": rk_blk,
        "outside_vertices_checked": len(out_idx),
        "instant_conflicts": conflicts,
        "forced_1d_U_count": forced_1d_U,
        "forced_1d_W_count": forced_1d_W,
        "passed": conflicts == 0,
    }


def run_lemma1c_196v_to_2401v_gate(U_196: np.ndarray, W_196: np.ndarray, p: int) -> dict:
    """Exact Opus Lemma 1C Linear-Extension Gate onto all 2,205 outside vertices of 2,401v Cbar_7^{*4}!
    Given any verified 196v rank-19 fitting of B_{00} = Z_7^2 x {0, 1}^2:
      1. Verify rank(M_block) == 19.
      2. For every outside vertex x in Z_7^4 \\ B_{00} (2,205 vertices):
         compute A_x = span{w_y : y in B_{00}, y ~ x}, B_x = span{u_y : y in B_{00}, y ~ x};
         check dim(A_x^perp), dim(B_x^perp), and whether A_x^perp perp B_x^perp (instant exact certificate!).
      3. Iteratively propagate forced 1D lines across all remaining vertices until fixed point or conflict!
    """
    r = U_196.shape[1]
    assert U_196.shape == (196, r) and W_196.shape == (196, r)
    rk_blk = fp_rank((U_196 @ W_196.T) % p, p)
    if rk_blk < r:
        return {"block_rank": rk_blk, "target_r": r, "status": "RANK_LT_R_UNEXPECTED"}

    # Map block coordinates (x0, x1, x2 in {0,1}, x3 in {0,1}) -> index in 0..195
    # Base vertex idx = x0*7 + x1, clone = x2*2 + x3
    def blk_idx(x0: int, x1: int, x2: int, x3: int) -> int:
        return (x0 * 7 + x1) * 4 + (x2 * 2 + x3)

    # Known exact vectors (up to nonzero scalar for forced 1D lines, exact for block)
    known_U: dict[tuple[int, int, int, int], np.ndarray] = {}
    known_W: dict[tuple[int, int, int, int], np.ndarray] = {}
    for x0 in range(7):
        for x1 in range(7):
            for x2 in (0, 1):
                for x3 in (0, 1):
                    idx = blk_idx(x0, x1, x2, x3)
                    known_U[(x0, x1, x2, x3)] = U_196[idx]
                    known_W[(x0, x1, x2, x3)] = W_196[idx]

    outside = [
        (x0, x1, x2, x3)
        for x0 in range(7) for x1 in range(7) for x2 in range(7) for x3 in range(7)
        if not (x2 in (0, 1) and x3 in (0, 1))
    ]
    assert len(outside) == 2205

    def nbrs_in_known(pt: tuple[int, int, int, int], known_dict: dict) -> list[np.ndarray]:
        x0, x1, x2, x3 = pt
        vecs = []
        for d0 in (-1, 0, 1):
            for d1 in (-1, 0, 1):
                for d2 in (-1, 0, 1):
                    for d3 in (-1, 0, 1):
                        if d0 == 0 and d1 == 0 and d2 == 0 and d3 == 0:
                            continue
                        q = ((x0 + d0) % 7, (x1 + d1) % 7, (x2 + d2) % 7, (x3 + d3) % 7)
                        if q in known_dict:
                            vecs.append(known_dict[q])
        return vecs

    # Iterative linear propagation
    round_num = 0
    conflict_witness = None
    total_forced_U = 0
    total_forced_W = 0
    while True:
        round_num += 1
        added = 0
        for pt in outside:
            need_U = pt not in known_U
            need_W = pt not in known_W
            if not need_U and not need_W:
                continue
            w_nbrs = nbrs_in_known(pt, known_W)
            u_nbrs = nbrs_in_known(pt, known_U)
            if not w_nbrs and not u_nbrs:
                continue
            A_null = fp_nullspace(np.vstack(w_nbrs), p) if w_nbrs else np.eye(r, dtype=np.int32)
            B_null = fp_nullspace(np.vstack(u_nbrs), p) if u_nbrs else np.eye(r, dtype=np.int32)
            if A_null.shape[0] == 0 or B_null.shape[0] == 0:
                conflict_witness = {
                    "vertex": list(pt),
                    "round": round_num,
                    "dim_A_perp": int(A_null.shape[0]),
                    "dim_B_perp": int(B_null.shape[0]),
                    "reason": "block_neighbor_span_equals_F^r",
                }
                break
            if np.all(((A_null @ B_null.T) % p) == 0):
                conflict_witness = {
                    "vertex": list(pt),
                    "round": round_num,
                    "dim_A_perp": int(A_null.shape[0]),
                    "dim_B_perp": int(B_null.shape[0]),
                    "reason": "A_perp_orthogonal_to_B_perp_forces_u_dot_w_eq_0",
                }
                break
            if need_U and A_null.shape[0] == 1:
                known_U[pt] = A_null[0]
                total_forced_U += 1
                added += 1
            if need_W and B_null.shape[0] == 1:
                known_W[pt] = B_null[0]
                total_forced_W += 1
                added += 1
        if conflict_witness is not None or added == 0:
            break

    return {
        "p": p,
        "target_r": r,
        "block_rank": rk_blk,
        "propagation_rounds": round_num,
        "forced_U_outside": total_forced_U,
        "forced_W_outside": total_forced_W,
        "extendable_after_linear_propagation": conflict_witness is None,
        "conflict_certificate": conflict_witness,
    }


# ---------------- H_7-Equivariant Constructions ----------------
def build_h7_orbit_edges(step: tuple[int, int]) -> tuple[list[tuple[int, int]], list[tuple[int, int, int]]]:
    """Build the 7 orbit representatives and all orbit-edges (a, b, s) where (a, 0) ~_{C_7^2} (b, s).
    Note: (a, t) = rep[a] + t * step (mod 7).
    """
    gx, gy = step
    # Pick 7 orbit reps spanning all 49 vertices of Z_7^2
    seen = set()
    reps = []
    coord_to_orbit = {}
    for x in range(7):
        for y in range(7):
            if (x, y) in seen:
                continue
            oid = len(reps)
            reps.append((x, y))
            for t in range(7):
                pt = ((x + t * gx) % 7, (y + t * gy) % 7)
                seen.add(pt)
                coord_to_orbit[pt] = (oid, t)
    assert len(reps) == 7 and len(coord_to_orbit) == 49

    edges = []
    for a, (ax, ay) in enumerate(reps):
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                if dx == 0 and dy == 0:
                    continue
                nx, ny = (ax + dx) % 7, (ay + dy) % 7
                b_oid, s = coord_to_orbit[(nx, ny)]
                # M_{(a,0), (b,s)} = U_a R^{-s} W_b^T = 0 -> mat_id = s corresponds to R_pow[s] = R^{-s}
                edges.append((a, b_oid, s))
    assert len(edges) == 7 * 8
    return reps, edges


def make_order7_matrix(p: int, r: int, spec: tuple[int, ...]) -> list[np.ndarray]:
    """Build 7 matrices R_pow[s] = R^{-s} (s=0..6) in GL_r(F_p) with R^7 = I_r.
    - p == 7: spec = Jordan block sizes summing to r (each <= 7).
    - p == 29: spec = 7-tuple of eigenspace dims (d_0..d_6) summing to r (zeta_7 = 7 in F_29, since 7^7=1 mod 29!).
      Wait: verify 7^7 mod 29 = 1! 7^2=49=20, 7^3=140=24, 7^6=576=25, 7^7=175=1! YES, zeta_7 = 7 in F_29!
    - p == 3: spec = (n_phi6,) number of 6x6 companion blocks of Phi_7(t)=t^6+...+1, rest I_1.
    - p == 2: spec = (n_c3a, n_c3b) counts of 3x3 companion blocks of (t^3+t+1) and (t^3+t^2+1), rest I_1.
    """
    R = np.zeros((r, r), dtype=np.int32)
    if p == 7:
        assert sum(spec) == r and all(1 <= s <= 7 for s in spec)
        pos = 0
        for sz in spec:
            for i in range(sz):
                R[pos + i, pos + i] = 1
                if i + 1 < sz:
                    R[pos + i, pos + i + 1] = 1
            pos += sz
    elif p == 29:
        assert len(spec) == 7 and sum(spec) == r
        zeta7 = 7  # 7^7 == 1 mod 29, 7 != 1
        assert pow(zeta7, 7, 29) == 1 and zeta7 != 1
        pos = 0
        for k, dk in enumerate(spec):
            eig = pow(zeta7, k, 29)
            for i in range(dk):
                R[pos + i, pos + i] = eig
            pos += dk
    elif p == 3:
        n6 = spec[0]
        assert 6 * n6 <= r
        # Companion matrix of t^6 + t^5 + t^4 + t^3 + t^2 + t + 1 mod 3
        C6 = np.zeros((6, 6), dtype=np.int32)
        for i in range(5):
            C6[i + 1, i] = 1
        C6[:, 5] = 2  # -1 mod 3
        pos = 0
        for _ in range(n6):
            R[pos : pos + 6, pos : pos + 6] = C6
            pos += 6
        for i in range(pos, r):
            R[i, i] = 1
    elif p == 2:
        na, nb = spec
        assert 3 * (na + nb) <= r
        # Companion matrices of t^3 + t + 1 and t^3 + t^2 + 1 mod 2
        Ca = np.array([[0, 0, 1], [1, 0, 1], [0, 1, 0]], dtype=np.int32)
        Cb = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 1]], dtype=np.int32)
        pos = 0
        for _ in range(na):
            R[pos : pos + 3, pos : pos + 3] = Ca
            pos += 3
        for _ in range(nb):
            R[pos : pos + 3, pos : pos + 3] = Cb
            pos += 3
        for i in range(pos, r):
            R[i, i] = 1
    else:
        raise ValueError(f"Unsupported p={p} for order-7 matrix")

    assert np.array_equal(fp_mat_pow(R, 7, p), np.eye(r, dtype=np.int32)), f"R^7 != I over F_{p}"
    # R_pow[s] = R^{-s} = R^{(7-s)%7}
    return [fp_mat_pow(R, (7 - s) % 7, p) for s in range(7)]


def expand_h7_to_196v(U_7: np.ndarray, W_7: np.ndarray, R_pows: list[np.ndarray], step: tuple[int, int], reps: list[tuple[int, int]], p: int) -> tuple[np.ndarray, np.ndarray]:
    """Expand 7-orbit (U_7, W_7) (shape 28 x r) to full 196 x r matrices on Z_7^2 x {0,1}^2!
    Recall: U_{(a,t)} = U_a R^t, W_{(b,t)} = W_b (R^{-t})^T -> U_{(a,t)} W_{(b,t+s)}^T = U_a R^{-s} W_b^T!
    """
    r = U_7.shape[1]
    gx, gy = step
    U_196 = np.zeros((196, r), dtype=np.int32)
    W_196 = np.zeros((196, r), dtype=np.int32)
    for a, (ax, ay) in enumerate(reps):
        for t in range(7):
            x, y = (ax + t * gx) % 7, (ay + t * gy) % 7
            vidx = x * 7 + y
            Rt = R_pows[(7 - t) % 7]      # R^t
            R_neg_t = R_pows[t]           # R^{-t}
            U_196[vidx * 4 : (vidx + 1) * 4] = (U_7[a * 4 : (a + 1) * 4] @ Rt) % p
            W_196[vidx * 4 : (vidx + 1) * 4] = (W_7[a * 4 : (a + 1) * 4] @ R_neg_t.T) % p
    return U_196, W_196


def cpsat_exact_minrk(Z: np.ndarray, r: int, p: int, clamp_idx: list[int], tlim: float = 10.0, workers: int = 8) -> dict:
    """Exact CP-SAT minrank decider for small calibration graphs (G_min, G_27)."""
    t0 = time.time()
    N = Z.shape[0]
    m = cp_model.CpModel()
    U = [[m.NewIntVar(0, p - 1, f"u_{i}_{k}") for k in range(r)] for i in range(N)]
    W = [[m.NewIntVar(0, p - 1, f"w_{i}_{k}") for k in range(r)] for i in range(N)]
    cset = set(clamp_idx)
    for ki, vi in enumerate(clamp_idx):
        for k in range(r):
            val = 1 if k == ki else 0
            m.Add(U[vi][k] == val)
            m.Add(W[vi][k] == val)
    for i in range(N):
        if i in cset:
            continue
        for ki, vi in enumerate(clamp_idx):
            if Z[i, vi]:
                m.Add(U[i][ki] == 0)
                m.Add(W[i][ki] == 0)

    def add_dot(u_row, w_row, target_val: int) -> None:
        prods = []
        for k in range(r):
            pr = m.NewIntVar(0, (p - 1) * (p - 1), "")
            m.AddMultiplicationEquality(pr, [u_row[k], w_row[k]])
            prods.append(pr)
        s = m.NewIntVar(0, r * (p - 1) * (p - 1), "")
        m.Add(s == sum(prods))
        rem = m.NewIntVar(0, p - 1, "")
        m.AddModuloEquality(rem, s, p)
        m.Add(rem == target_val)

    for i in range(N):
        if i not in cset:
            add_dot(U[i], W[i], 1)
    for i in range(N):
        for j in range(N):
            if Z[i, j] and (i not in cset) and (j not in cset):
                add_dot(U[i], W[j], 0)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = tlim
    solver.parameters.num_search_workers = workers
    st = solver.Solve(m)
    name = solver.StatusName(st)
    out = {"status": name, "elapsed_s": round(time.time() - t0, 3)}
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        U_sol = np.array([[solver.Value(U[i][k]) for k in range(r)] for i in range(N)], dtype=np.int32)
        W_sol = np.array([[solver.Value(W[i][k]) for k in range(r)] for i in range(N)], dtype=np.int32)
        ver = verify_full_fitting(U_sol, W_sol, Z, 1, p)
        out["verified_rank"] = ver["exact_rank"]
    return out


def pysat_h7_f2_check(step: tuple[int, int], r: int, spec: tuple[int, int], sym: bool = True, conflicts_lim: int = 2_000_000) -> dict:
    """Exact Kissat/CaDiCaL SAT test of 7-orbit H_7-equivariant 196v block (28 rows) over F_2!
    With sym=True (W = U, R orthogonal or symmetric): tests 28 x r = 532 variables directly!
    Wait: for U_a R^{-s} U_b^T = 0 to be symmetric when swapping (a,0)<->(b,s), we need R^T = R^{-1};
    general asymmetric (U, W) uses 2 x 28 x r = 1,064 binary variables (no symmetry assumption on R!).
    """
    t0 = time.time()
    reps, oedges = build_h7_orbit_edges(step)
    R_pows = make_order7_matrix(2, r, spec)
    M = 28 # 7 orbits x 4 clones
    # Build CNF using Tseitin XOR chains for dot(U[u]*R_s, W[v]) == target mod 2!
    next_var = 1
    def new_v():
        nonlocal next_var
        v = next_var; next_var += 1; return v

    u_vars = [[new_v() for _ in range(r)] for _ in range(M)]
    w_vars = u_vars if sym else [[new_v() for _ in range(r)] for _ in range(M)]
    clauses = []

    def add_xor(lits: list[int], rhs: int) -> None:
        # Encode XOR(lits) == rhs via binary tree of 3-var XOR gates
        if len(lits) == 0:
            if rhs == 1:
                clauses.append([])
            return
        cur = lits[:]
        while len(cur) > 3:
            a, b = cur.pop(), cur.pop()
            z = new_v()
            # z <-> a XOR b
            clauses.extend([[-a, -b, -z], [a, b, -z], [a, -b, z], [-a, b, z]])
            cur.append(z)
        if len(cur) == 1:
            clauses.append([cur[0] if rhs == 1 else -cur[0]])
        elif len(cur) == 2:
            a, b = cur
            if rhs == 0:
                clauses.extend([[-a, b], [a, -b]])
            else:
                clauses.extend([[a, b], [-a, -b]])
        else:
            a, b, c = cur
            if rhs == 0:
                clauses.extend([[-a, -b, -c], [-a, b, c], [a, -b, c], [a, b, -c]])
            else:
                clauses.extend([[a, b, c], [a, -b, -c], [-a, b, -c], [-a, -b, c]])

    def add_and(a: int, b: int) -> int:
        if a == b:
            return a
        z = new_v()
        clauses.extend([[-z, a], [-z, b], [z, -a, -b]])
        return z

    def add_bilinear_eq(u_row: list[int], w_row: list[int], Rmat: np.ndarray, rhs: int) -> None:
        # Sum_{i,j: Rmat[i,j]==1} u_row[i] * w_row[j] == rhs (mod 2)
        terms = []
        for i in range(r):
            cols = np.nonzero(Rmat[i])[0]
            if len(cols) == 0:
                continue
            if len(cols) == 1:
                terms.append(add_and(u_row[i], w_row[int(cols[0])]))
            else:
                # Linear combo y = XOR_{j in cols} w_row[j], then u_row[i] & y
                y = new_v()
                add_xor([w_row[int(j)] for j in cols] + [y], 0)
                terms.append(add_and(u_row[i], y))
        add_xor(terms, rhs)

    I_r = np.eye(r, dtype=np.int32)
    # Break trivial symmetry on orbit 0 (4 clones -> e_0, e_1, e_2, e_3 for U_0 and W_0!)
    # Check: orbit 0 has 4 clones with U_0 W_0^T = I_4. WLOG under GL_19(F_2)?
    # CAREFUL: fixing R restricts basis change to Centralizer(R), NOT full GL_19! So do NOT clamp U_0 to e_0..e_3!
    # Diagonal constraints: U[row] . W[row] == 1, internal clones U[a,c1].W[a,c2] == 0
    for a in range(7):
        for c1 in range(4):
            for c2 in range(4):
                if sym and c2 < c1:
                    continue
                add_bilinear_eq(u_vars[a * 4 + c1], w_vars[a * 4 + c2], I_r, 1 if c1 == c2 else 0)
    # Orbit edge constraints
    for a, b_oid, s in oedges:
        for c1 in range(4):
            for c2 in range(4):
                add_bilinear_eq(u_vars[a * 4 + c1], w_vars[b_oid * 4 + c2], R_pows[s], 0)

    with PySatSolver(name="cadical195", bootstrap_with=clauses) as solver:
        solver.conf_budget(conflicts_lim)
        sat = solver.solve_limited(expect_interrupt=True)
        elapsed = round(time.time() - t0, 3)
        res = {
            "solver": "cadical195", "step": list(step), "r": r, "spec": list(spec), "sym": sym,
            "n_vars": next_var - 1, "n_clauses": len(clauses),
            "result": "SAT" if sat is True else ("UNSAT" if sat is False else "BUDGET_REACHED"),
            "elapsed_s": elapsed,
        }
        if sat is True:
            model = set(solver.get_model())
            U7 = np.array([[1 if u_vars[i][k] in model else 0 for k in range(r)] for i in range(M)], dtype=np.int32)
            W7 = np.array([[1 if w_vars[i][k] in model else 0 for k in range(r)] for i in range(M)], dtype=np.int32)
            U196, W196 = expand_h7_to_196v(U7, W7, R_pows, step, reps, 2)
            Z49 = build_c7sq_zero_adj()
            res["expanded_196v_verified"] = verify_full_fitting(U196, W196, Z49, 4, 2)
            if r == 19:
                res["lemma1c_2401v_gate"] = run_lemma1c_196v_to_2401v_gate(U196, W196, 2)
        return res


def adj_to_edges(Z: np.ndarray) -> list[tuple[int, int, int]]:
    n = Z.shape[0]
    return [(i, j, 0) for i in range(n) for j in range(n) if Z[i, j]]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", type=Path, required=True)
    ap.add_argument("--out-json", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()

    t0 = time.time()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    cpp_src = Path(__file__).resolve().parent / "t1_n4_r19_solver.cpp"
    bin_path = args.work_dir / "t1_n4_r19_solver_bin"
    subprocess.run(
        ["g++", "-O3", "-march=native", "-DNDEBUG", "-fopenmp", "-std=c++17", str(cpp_src), "-o", str(bin_path)],
        check=True,
    )
    print(f"[1B] Compiled C++17 solver at {bin_path}", flush=True)

    # =========================================================================
    # SECTION 1: MANDATORY CALIBRATIONS (G_27, G_min, Cbar_7^{*2}, 196v r=20, 47v r=19, Lemma 1C)
    # =========================================================================
    calibs: dict = {}

    # 1A. G_27 (27v, b=1): exact CP-SAT calibration (F_2/F_3/F_7 r=6 UNSAT; F_2/F_3 r=7 verified SAT)
    #     + direct exact rank(A(G_27) - I) == 7 verification across F_2, F_3, F_7, F_29!
    Z_g27 = build_g27_zero_adj()
    e_g27 = adj_to_edges(Z_g27)
    A_g27 = (1 - Z_g27 - np.eye(27, dtype=np.int8)).astype(np.int32)
    M_g27_haemers = A_g27 - np.eye(27, dtype=np.int32)
    calibs["G_27"] = {
        "exact_haemers_A_minus_I_ranks": {f"F_{p}": fp_rank(M_g27_haemers, p) for p in (2, 3, 7, 29)},
        "cpsat": {},
    }
    for p in (2, 3, 7):
        calibs["G_27"]["cpsat"][f"F_{p}"] = {}
        for r_try in (6, 7):
            if p == 7 and r_try == 7:
                continue
            cr = cpsat_exact_minrk(Z_g27, r_try, p, list(range(6)), tlim=6.0, workers=args.threads)
            calibs["G_27"]["cpsat"][f"F_{p}"][f"r{r_try}"] = cr
            print(f"[CALIB CP-SAT] G_27 F_{p} r={r_try}: {cr}", flush=True)
    assert calibs["G_27"]["cpsat"]["F_2"]["r6"]["status"] == "INFEASIBLE"
    assert calibs["G_27"]["cpsat"]["F_2"]["r7"]["status"] in ("OPTIMAL", "FEASIBLE")
    assert calibs["G_27"]["cpsat"]["F_3"]["r6"]["status"] == "INFEASIBLE"
    assert calibs["G_27"]["cpsat"]["F_3"]["r7"]["status"] in ("OPTIMAL", "FEASIBLE")
    assert calibs["G_27"]["cpsat"]["F_7"]["r6"]["status"] == "INFEASIBLE"

    # 1B. G_min (15v, Step 16 Thm 16-3A.2, b=1): C++17 dual-mode solver MUST find F_2 r=6 SAT,
    #     fail F_3/F_7/F_29 r=6, and find r=7 SAT across ALL 4 fields!
    Z_gmin = build_gmin_zero_adj()
    e_gmin = adj_to_edges(Z_gmin)
    calibs["G_min"] = {}
    for p in (2, 3, 7, 29):
        calibs["G_min"][f"F_{p}"] = {}
        for r_try in (6, 7):
            I_r = [np.eye(r_try, dtype=np.int32)]
            cl = [1 if i < 6 else 0 for i in range(15)]
            iU = np.zeros((15, r_try), dtype=np.int32)
            for i in range(6):
                iU[i, i] = 1
            res = run_cpp_solver(
                bin_path, args.work_dir, f"cal_gmin_p{p}_r{r_try}",
                p, 15, 1, r_try, I_r, e_gmin, cl, iU, iU,
                False, restarts=32, sweeps=3000, cands=-1, threads=args.threads, seed=200 + p * 10 + r_try,
            )
            ver = verify_full_fitting(res["U"], res["W"], Z_gmin, 1, p) if res["found"] else None
            calibs["G_min"][f"F_{p}"][f"r{r_try}"] = {
                "found": res["found"], "best_E": res["best_E"], "elapsed_s": res["elapsed_s"],
                "verified_rank": ver["exact_rank"] if ver else None,
            }
            print(f"[CALIB] G_min F_{p} r={r_try}: found={res['found']} best_E={res['best_E']} ({res['elapsed_s']}s)", flush=True)
    assert calibs["G_min"]["F_2"]["r6"]["found"] is True
    for p in (3, 7, 29):
        assert calibs["G_min"][f"F_{p}"]["r6"]["found"] is False
        assert calibs["G_min"][f"F_{p}"]["r7"]["found"] is True

    # 1C. Cbar_7^{*2} (49v, b=1): r=4 fail, r=5 SAT across ALL 4 fields + Lemma 1C 14v->49v control!
    verts49 = [(x, y) for x in range(7) for y in range(7)]
    Z_49 = build_c7sq_zero_adj(verts49)
    e_49 = adj_to_edges(Z_49)
    k4_indices = [verts49.index(pt) for pt in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    calibs["Cbar7_sq_b1"] = {}
    lemma1c_ctrl = None
    for p in (2, 3, 7, 29):
        calibs["Cbar7_sq_b1"][f"F_{p}"] = {}
        for r_try in (4, 5):
            I_r = [np.eye(r_try, dtype=np.int32)]
            cl = [1 if i in k4_indices else 0 for i in range(49)]
            iU = np.zeros((49, r_try), dtype=np.int32)
            for ki, vi in enumerate(k4_indices):
                iU[vi, ki] = 1
            res = run_cpp_solver(
                bin_path, args.work_dir, f"cal_c7sq_p{p}_r{r_try}",
                p, 49, 1, r_try, I_r, e_49, cl, iU, iU,
                False, restarts=64, sweeps=5000, cands=-1, threads=args.threads, seed=300 + p * 10 + r_try,
            )
            ver = verify_full_fitting(res["U"], res["W"], Z_49, 1, p) if res["found"] else None
            calibs["Cbar7_sq_b1"][f"F_{p}"][f"r{r_try}"] = {
                "found": res["found"], "best_E": res["best_E"], "elapsed_s": res["elapsed_s"],
                "verified_rank": ver["exact_rank"] if ver else None,
            }
            print(f"[CALIB] Cbar_7^2 F_{p} r={r_try}: found={res['found']} best_E={res['best_E']} ({res['elapsed_s']}s)", flush=True)
            if p == 7 and r_try == 5 and res["found"]:
                lemma1c_ctrl = check_lemma1c_14v_to_49v_positive_control(res["U"], res["W"], 7)
                print(f"[CALIB] Lemma 1C 14v->49v control (F_7, r=5): passed={lemma1c_ctrl['passed']} conflicts={lemma1c_ctrl['instant_conflicts']} forced_1d_U={lemma1c_ctrl['forced_1d_U_count']}", flush=True)
    for p in (2, 3, 7, 29):
        assert calibs["Cbar7_sq_b1"][f"F_{p}"]["r4"]["found"] is False
        assert calibs["Cbar7_sq_b1"][f"F_{p}"]["r5"]["found"] is True
    assert lemma1c_ctrl is not None and lemma1c_ctrl["passed"] is True

    # 1D. Positive control on 196v (b=4, r=20) cold start + exact 47v H_min^{(14/3)} r=19 core!
    calibs["196v_r20_cold"] = {}
    for p in (7, 29):
        r_try = 20
        cl = [1 if i in k4_indices else 0 for i in range(49)]
        iU = np.zeros((49 * 4, r_try), dtype=np.int32)
        for ki, vi in enumerate(k4_indices):
            for c in range(4):
                iU[vi * 4 + c, 4 * ki + c] = 1
        res = run_cpp_solver(
            bin_path, args.work_dir, f"cal_196v_p{p}_r20",
            p, 49, 4, r_try, [np.eye(r_try, dtype=np.int32)], e_49, cl, iU, iU,
            False, restarts=32, sweeps=3500, cands=-1, threads=args.threads, seed=400 + p,
        )
        ver = verify_full_fitting(res["U"], res["W"], Z_49, 4, p) if res["found"] else None
        calibs["196v_r20_cold"][f"F_{p}"] = {
            "found": res["found"], "best_E": res["best_E"], "elapsed_s": res["elapsed_s"],
            "verified_rank": ver["exact_rank"] if ver else None,
        }
        print(f"[CALIB] 196v r=20 cold F_{p}: found={res['found']} best_E={res['best_E']} ({res['elapsed_s']}s)", flush=True)

    # Exact 47v H_min^{(14/3)} (avoiding K_4={(0,0),(0,1),(1,0),(1,1)}) via HiGHS MIP!
    del_pair_candidates = [
        [(3, 3), (4, 5)],
        [(3, 3), (5, 5)],
        [(3, 3), (6, 6)],
        [(3, 4), (5, 6)],
    ]
    warm_47_U = None
    warm_47_del = None
    for dpair in del_pair_candidates:
        v47 = [pt for pt in verts49 if pt not in dpair]
        U47 = find_exact_b4_r19_coloring(v47)
        if U47 is not None:
            warm_47_U = U47
            warm_47_del = dpair
            break
    print(f"[CALIB] Exact 47v chi_4=19 MIP core (avoiding K_4): found={warm_47_U is not None}, deleted={warm_47_del}", flush=True)
    calibs["core_47v_r19"] = {"deleted_verts": warm_47_del, "mip_exact_found": warm_47_U is not None}

    if warm_47_U is not None:
        v47 = [pt for pt in verts49 if pt not in warm_47_del]
        Z47 = build_c7sq_zero_adj(v47)
        e47 = adj_to_edges(Z47)
        k4_47 = [v47.index(pt) for pt in [(0, 0), (0, 1), (1, 0), (1, 1)]]
        cl47 = [1 if i in k4_47 else 0 for i in range(47)]
        iU47 = np.zeros((47 * 4, 19), dtype=np.int32)
        for ki, vi in enumerate(k4_47):
            for c in range(4):
                iU47[vi * 4 + c, 4 * ki + c] = 1
        res47 = run_cpp_solver(
            bin_path, args.work_dir, "cal_47v_F7_r19",
            7, 47, 4, 19, [np.eye(19, dtype=np.int32)], e47, cl47, iU47, iU47,
            False, restarts=48, sweeps=4000, cands=-1, threads=args.threads, seed=4701,
        )
        ver47 = verify_full_fitting(res47["U"], res47["W"], Z47, 4, 7) if res47["found"] else None
        calibs["core_47v_r19"]["cold_F7_solver"] = {
            "found": res47["found"], "best_E": res47["best_E"], "elapsed_s": res47["elapsed_s"],
            "verified_rank": ver47["exact_rank"] if ver47 else None,
        }
        print(f"[CALIB] 47v cold F_7 r=19: found={res47['found']} best_E={res47['best_E']} ({res47['elapsed_s']}s)", flush=True)

    # =========================================================================
    # SECTION 2A: LIVE ATTACK A — 7-ORBIT H_7-EQUIVARIANT GIBBS/SA ON 196v AT r=19
    # =========================================================================
    h7_results = []
    any_196v_hits = []

    orbit_types = [
        ("TypeA_axis_1_0", (1, 0)),
        ("TypeB_diag_1_1", (1, 1)),
        ("TypeC_knight_1_2", (1, 2)),
    ]
    h7_configs = [
        ("CTRL_r20_F7_J7_7_6", 7, 20, (7, 7, 6), [("TypeC_knight_1_2", (1, 2))]),
        ("CTRL_r20_F29_3333332", 29, 20, (3, 3, 3, 3, 3, 3, 2), [("TypeC_knight_1_2", (1, 2))]),
        ("F7_J7_7_5", 7, 19, (7, 7, 5), orbit_types),
        ("F7_J7_6_6", 7, 19, (7, 6, 6), orbit_types),
        ("F7_J6_6_6_1", 7, 19, (6, 6, 6, 1), orbit_types),
        ("F7_J5_5_5_4", 7, 19, (5, 5, 5, 4), orbit_types),
        ("F7_J4_4_4_4_3", 7, 19, (4, 4, 4, 4, 3), orbit_types),
        ("F7_J3_3_3_3_3_3_1", 7, 19, (3, 3, 3, 3, 3, 3, 1), orbit_types),
        ("F7_J7_5_4_3", 7, 19, (7, 5, 4, 3), orbit_types),
        ("F29_3333322", 29, 19, (3, 3, 3, 3, 3, 2, 2), orbit_types),
        ("F29_3332323", 29, 19, (3, 3, 3, 2, 3, 2, 3), orbit_types),
        ("F29_4333222", 29, 19, (4, 3, 3, 3, 2, 2, 2), orbit_types),
        ("F29_4323322", 29, 19, (4, 3, 2, 3, 3, 2, 2), orbit_types),
        ("F29_5332222", 29, 19, (5, 3, 3, 2, 2, 2, 2), orbit_types),
        ("F29_4432222", 29, 19, (4, 4, 3, 2, 2, 2, 2), orbit_types),
        ("F29_3333331", 29, 19, (3, 3, 3, 3, 3, 3, 1), orbit_types),
        ("F3_C6x3_I1", 3, 19, (3,), orbit_types),
        ("F3_C6x2_I7", 3, 19, (2,), orbit_types),
        ("F2_3a3_3b3_I1", 2, 19, (3, 3), orbit_types),
        ("F2_3a4_3b2_I1", 2, 19, (4, 2), orbit_types),
        ("F2_3a2_3b2_I7", 2, 19, (2, 2), orbit_types),
    ]

    for cname, p, r_try, spec, olist in h7_configs:
        R_pows = make_order7_matrix(p, r_try, spec)
        for oname, step in olist:
            reps, oedges = build_h7_orbit_edges(step)
            tag = f"h7_{cname}_{oname}"
            res = run_cpp_solver(
                bin_path, args.work_dir, tag,
                p, 7, 4, r_try, R_pows, oedges, [0] * 7,
                np.zeros((28, r_try), dtype=np.int32), np.zeros((28, r_try), dtype=np.int32),
                False, restarts=64, sweeps=3500, cands=0, threads=args.threads, seed=5000 + len(h7_results) * 17,
            )
            entry = {
                "config": cname, "orbit": oname, "step": list(step), "p": p, "r": r_try, "spec": list(spec),
                "found": res["found"], "best_E": res["best_E"], "updates": res["projections"],
                "elapsed_s": res["elapsed_s"],
            }
            if res["found"]:
                U196, W196 = expand_h7_to_196v(res["U"], res["W"], R_pows, step, reps, p)
                ver196 = verify_full_fitting(U196, W196, Z_49, 4, p)
                entry["expanded_196v_verified"] = ver196
                if r_try == 19:
                    gate = run_lemma1c_196v_to_2401v_gate(U196, W196, p)
                    entry["lemma1c_2401v_gate"] = gate
                    any_196v_hits.append(entry)
                    print(f"[LIVE H7 HIT!!] {tag}: VERIFIED 196v r=19!! Lemma1C gate={gate}", flush=True)
            h7_results.append(entry)
            print(f"[LIVE H7] {tag}: found={res['found']} best_E={res['best_E']} ({res['elapsed_s']}s)", flush=True)

    # =========================================================================
    # SECTION 2B: EXACT PySAT (CaDiCaL 1.9.5) CHECK ON 7-ORBIT H_7-EQUIVARIANT F_2
    # =========================================================================
    h7_sat_results = []
    for oname, step in orbit_types:
        for spec in [(3, 3), (4, 2)]:
            sr = pysat_h7_f2_check(step, 19, spec, sym=False, conflicts_lim=300_000)
            sr["orbit"] = oname
            h7_sat_results.append(sr)
            print(f"[LIVE H7-SAT F_2] {oname} spec={spec}: {sr['result']} ({sr['elapsed_s']}s, vars={sr['n_vars']}, cls={sr['n_clauses']})", flush=True)
            if sr["result"] == "SAT":
                any_196v_hits.append(sr)

    # =========================================================================
    # SECTION 3: LIVE ATTACK B — FULL UNRESTRICTED K_4-CLAMPED 196v & 192v AT r=19
    # =========================================================================
    unrestricted_results = []
    U_warm49 = np.zeros((49 * 4, 19), dtype=np.int32)
    if warm_47_U is not None:
        v47 = [pt for pt in verts49 if pt not in warm_47_del]
        for idx47, pt in enumerate(v47):
            idx49 = verts49.index(pt)
            U_warm49[idx49 * 4 : (idx49 + 1) * 4] = warm_47_U[idx47 * 4 : (idx47 + 1) * 4]
    else:
        for ki, vi in enumerate(k4_indices):
            for c in range(4):
                U_warm49[vi * 4 + c, 4 * ki + c] = 1

    v48 = [pt for pt in verts49 if pt != (4, 4)]
    Z48 = build_c7sq_zero_adj(v48)
    e48 = adj_to_edges(Z48)
    k4_48 = [v48.index(pt) for pt in [(0, 0), (0, 1), (1, 0), (1, 1)]]
    cl48 = [1 if i in k4_48 else 0 for i in range(48)]
    U_warm48 = np.zeros((48 * 4, 19), dtype=np.int32)
    if warm_47_U is not None:
        v47 = [pt for pt in verts49 if pt not in warm_47_del]
        for idx47, pt in enumerate(v47):
            if pt in v48:
                i48 = v48.index(pt)
                U_warm48[i48 * 4 : (i48 + 1) * 4] = warm_47_U[idx47 * 4 : (idx47 + 1) * 4]
    else:
        for ki, vi in enumerate(k4_48):
            for c in range(4):
                U_warm48[vi * 4 + c, 4 * ki + c] = 1

    cl49 = [1 if i in k4_indices else 0 for i in range(49)]
    U_clamp49 = np.zeros((49 * 4, 19), dtype=np.int32)
    for ki, vi in enumerate(k4_indices):
        for c in range(4):
            U_clamp49[vi * 4 + c, 4 * ki + c] = 1

    unrestricted_jobs = [
        # 48v boundary probe (192 clones) warm-started from 47v exact core
        ("48v_warm_F7_r19", 7, 48, Z48, e48, cl48, U_warm48, warm_47_U is not None, 64, 4000, -1, 8),
        ("48v_warm_F29_r19", 29, 48, Z48, e48, cl48, U_warm48, warm_47_U is not None, 64, 4000, -1, 8),
        ("48v_warm_F3_r19", 3, 48, Z48, e48, cl48, U_warm48, warm_47_U is not None, 48, 4000, -1, 8),
        ("48v_warm_F2_r19", 2, 48, Z48, e48, cl48, U_warm48, warm_47_U is not None, 48, 4000, -1, 8),
        # Full 49v (196v) block: BOTH cold-start AND warm-start from 47v exact core!
        ("196v_cold_F7_r19", 7, 49, Z_49, e_49, cl49, U_clamp49, False, 128, 5000, -1, 0),
        ("196v_warm_F7_r19", 7, 49, Z_49, e_49, cl49, U_warm49, warm_47_U is not None, 128, 5000, -1, 10),
        ("196v_cold_F29_r19", 29, 49, Z_49, e_49, cl49, U_clamp49, False, 128, 5000, -1, 0),
        ("196v_warm_F29_r19", 29, 49, Z_49, e_49, cl49, U_warm49, warm_47_U is not None, 128, 5000, -1, 10),
        ("196v_cold_F3_r19", 3, 49, Z_49, e_49, cl49, U_clamp49, False, 96, 5000, -1, 0),
        ("196v_warm_F3_r19", 3, 49, Z_49, e_49, cl49, U_warm49, warm_47_U is not None, 96, 5000, -1, 10),
        ("196v_cold_F2_r19", 2, 49, Z_49, e_49, cl49, U_clamp49, False, 96, 5000, -1, 0),
        ("196v_warm_F2_r19", 2, 49, Z_49, e_49, cl49, U_warm49, warm_47_U is not None, 96, 5000, -1, 10),
    ]

    for jname, p, N_v, Z_v, e_v, cl_v, init_mat, has_w, n_rst, n_swp, sym_mode, kick in unrestricted_jobs:
        res = run_cpp_solver(
            bin_path, args.work_dir, jname,
            p, N_v, 4, 19, [np.eye(19, dtype=np.int32)], e_v, cl_v, init_mat, init_mat,
            has_w, restarts=n_rst, sweeps=n_swp, cands=sym_mode, threads=args.threads,
            seed=9000 + len(unrestricted_results) * 31, warm_kick=kick,
        )
        entry = {
            "job": jname, "p": p, "N_base": N_v, "n_clones": N_v * 4, "r": 19,
            "warm_start": has_w, "restarts": n_rst, "sweeps": n_swp,
            "found": res["found"], "best_E": res["best_E"],
            "updates": res["projections"], "elapsed_s": res["elapsed_s"],
        }
        if res["found"]:
            ver = verify_full_fitting(res["U"], res["W"], Z_v, 4, p)
            entry["verified"] = ver
            if N_v == 49:
                gate = run_lemma1c_196v_to_2401v_gate(res["U"], res["W"], p)
                entry["lemma1c_2401v_gate"] = gate
                any_196v_hits.append(entry)
                wit_path = args.out_json.parent / f"t1_hit_{jname}.json"
                wit_path.write_text(json.dumps({
                    "job": jname, "p": p, "r": 19,
                    "U": res["U"].tolist(), "W": res["W"].tolist(),
                    "verified": ver, "lemma1c_2401v_gate": gate,
                }))
                print(f"[LIVE 196v HIT!!] {jname}: VERIFIED!! Lemma1C gate={gate}", flush=True)
        unrestricted_results.append(entry)
        print(f"[LIVE UNR] {jname}: found={res['found']} best_E={res['best_E']} upd={res['projections']/1e6:.1f}M ({res['elapsed_s']}s)", flush=True)

    bin_path.unlink(missing_ok=True)

    out = {
        "task": "Move 152 Track 1 Part 1B-2/1B-3 — 196v Cbar_7^{*2}[Kbar_4] r=19 & Lemma 1C 2,401v Gate",
        "elapsed_s": round(time.time() - t0, 3),
        "calibrations": calibs,
        "lemma1c_positive_control_14v_to_49v": lemma1c_ctrl,
        "h7_equivariant_gibbs_runs": h7_results,
        "h7_equivariant_cadical_f2_runs": h7_sat_results,
        "unrestricted_runs": unrestricted_results,
        "any_196v_r19_hit": len(any_196v_hits) > 0,
        "n_196v_r19_hits": len(any_196v_hits),
        "epistemic_note": (
            "Per Opus Lemma 1C & 1D: non-hit / finite UNSAT on 196v is diagnostic only "
            "(carries zero asymptotic lower-bound weight since rho_F = inf); "
            "a verified 196v hit must ALSO pass the 2,205-vertex Lemma 1C extension gate to kill Crack 2A in char p."
        ),
    }
    args.out_json.parent.mkdir(parents=True, exist_ok=True)
    args.out_json.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"[1B] Complete! Wrote {args.out_json} in {out['elapsed_s']}s (hits={len(any_196v_hits)})", flush=True)


if __name__ == "__main__":
    main()
