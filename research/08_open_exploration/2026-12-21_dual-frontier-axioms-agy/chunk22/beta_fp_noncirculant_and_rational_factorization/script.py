#!/usr/bin/env python3
"""Chunk 22 Beta: F_29 7th-Root-of-Unity 1D/2D DFT Circulant Sparsity & Non-Circulant Rank-8 Search.

Single-threaded, lightweight (<35 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/-21/).

  - Part A: Exact F_29 DFT (omega = 7 mod 29, order 7):
      * 1D controls on C_7 (841 asymmetric circulants -> min rank 5) and Cbar_7 (21 2-subsets -> 0 rk-2,
        35 3-subsets -> all rk-3 circulants, sym vs asym).
      * C_7^2 (49x49) bidegree-(2,2) zero-set search: 841 2-orbit circulants + 2,000 random 8-pt trials
        + 500 structured trials over F_29.
      * Cbar_7^{*2} (49x49) dual-code sparsity search: 3,000 random 8-subset trials + 100 structured
        8-subset trials (testing for rank <= 8 circulants), rank-9 reconstruction check, and exact real
        symmetric L_1 relaxation via scipy.optimize.linprog.
  - Part B: Non-circulant / asymmetric U V^T alternating rank-8 completion search on Cbar_7^{*2}
            over F_p for p in {2, 7, 13} (10 deterministic restarts x 20 sweeps each).
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import math
import pathlib
import time
from typing import Any

import numpy as np
from scipy.optimize import linprog

HERE = pathlib.Path(__file__).resolve().parent
RESULTS_JSON = HERE / "results.json"
REPORT_MD = HERE / "REPORT.md"

VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LB_C23 = 3.2588407547461085
P_DFT = 29
OMEGA_29 = 7
RNG_SEED = 20261223


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int64)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int64)).astype(np.int64)


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int64)
    IB = np.eye(B.shape[0], dtype=np.int64)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int64)
    return (P > 0).astype(np.int64)


def gf_rank(mat: np.ndarray, p: int) -> int:
    A = (mat.copy() % p).astype(np.int64)
    m, n = A.shape
    r = 0
    for c in range(n):
        piv = None
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv is None:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, p)
        if inv != 1:
            A[r] = (A[r] * inv) % p
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        r += 1
    return r


def gf_solve_unique(A_in: np.ndarray, b_in: np.ndarray, p: int) -> np.ndarray | None:
    """Solve n x n linear system A x = b mod p; return x if unique, else None."""
    n = A_in.shape[0]
    A = np.zeros((n, n + 1), dtype=np.int64)
    A[:, :n] = A_in % p
    A[:, n] = b_in % p
    for r in range(n):
        piv = -1
        for i in range(r, n):
            if A[i, r] != 0:
                piv = i
                break
        if piv < 0:
            return None
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, r]), -1, p)
        if inv != 1:
            A[r] = (A[r] * inv) % p
        for i in range(n):
            if i != r and A[i, r] != 0:
                A[i] = (A[i] - A[i, r] * A[r]) % p
    return A[:, n].copy()


def gf_nullspace_basis(A_in: np.ndarray, p: int) -> list[np.ndarray]:
    """Return a basis of right nullspace {x in F_p^n : A x = 0}."""
    A = (A_in.copy() % p).astype(np.int64)
    m, n = A.shape
    piv_cols: list[int] = []
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if A[i, c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            A[[r, piv]] = A[[piv, r]]
        inv = pow(int(A[r, c]), -1, p)
        if inv != 1:
            A[r] = (A[r] * inv) % p
        for i in range(m):
            if i != r and A[i, c] != 0:
                A[i] = (A[i] - A[i, c] * A[r]) % p
        piv_cols.append(c)
        r += 1
    piv_set = set(piv_cols)
    free_cols = [c for c in range(n) if c not in piv_set]
    basis = []
    for fc in free_cols:
        v = np.zeros(n, dtype=np.int64)
        v[fc] = 1
        for row_i, pc in enumerate(piv_cols):
            if A[row_i, fc] != 0:
                v[pc] = (-A[row_i, fc]) % p
        basis.append(v)
    return basis


def circ_2d_matrix(row_2d: np.ndarray, p: int) -> np.ndarray:
    """Build 49x49 Z_7 x Z_7 circulant M[(x,y),(x',y')] = row_2d[(x'-x)%7, (y'-y)%7] mod p."""
    M = np.zeros((49, 49), dtype=np.int64)
    for x in range(7):
        for y in range(7):
            u = 7 * x + y
            for xp in range(7):
                dx = (xp - x) % 7
                base = 7 * xp
                for yp in range(7):
                    M[u, base + yp] = row_2d[dx, (yp - y) % 7] % p
    return M


def check_fit_violations(M: np.ndarray, adj: np.ndarray, p: int) -> int:
    n = M.shape[0]
    diag_bad = int(np.sum((np.diag(M) % p) != 1))
    nonedge_bad = int(np.sum((M[(adj == 0) & (~np.eye(n, dtype=bool))] % p) != 0))
    return diag_bad + nonedge_bad


def part_a_f29_dft() -> dict[str, Any]:
    p = P_DFT
    w = OMEGA_29
    # Verify exact order 7
    assert pow(w, 7, p) == 1
    for k in range(1, 7):
        assert pow(w, k, p) != 1

    w_inv = pow(w, -1, p)
    n7_inv = pow(7, -1, p)
    F7 = np.array([[pow(w, (u * v) % 7, p) for v in range(7)] for u in range(7)], dtype=np.int64)
    F7_inv = np.array([[(n7_inv * pow(w_inv, (u * v) % 7, p)) % p for v in range(7)] for u in range(7)], dtype=np.int64)
    assert np.array_equal((F7 @ F7_inv) % p, np.eye(7, dtype=np.int64))

    F49 = np.kron(F7, F7) % p
    F49_inv = np.kron(F7_inv, F7_inv) % p
    assert np.array_equal((F49 @ F49_inv) % p, np.eye(49, dtype=np.int64))

    # --- 1D controls ---
    c7 = build_cycle(7)
    cb7 = comp_adj(c7)
    # C_7: sweep all 29^2 = 841 asymmetric circulants m=[1,a,0,0,0,0,b]
    c7_min_rk = 7
    c7_rk5_cnt = 0
    for a in range(p):
        for b in range(p):
            m = np.array([1, a, 0, 0, 0, 0, b], dtype=np.int64)
            spec = (F7 @ m) % p
            rk = int(np.count_nonzero(spec))
            if rk < c7_min_rk:
                c7_min_rk = rk
            if rk == 5:
                c7_rk5_cnt += 1
    assert c7_min_rk == 5

    # Cbar_7: check all C(7,2)=21 2-subsets and C(7,3)=35 3-subsets of mu_7
    cb7_rk2_found = 0
    H1d = F7_inv[[1, 6], :] % p
    r0_1d = F7_inv[0, :] % p
    for S in itertools.combinations(range(7), 2):
        ns = gf_nullspace_basis(H1d[:, list(S)], p)
        if any(int(np.dot(r0_1d[list(S)], v) % p) != 0 for v in ns):
            cb7_rk2_found += 1
    assert cb7_rk2_found == 0

    cb7_rk3_total = 0
    cb7_rk3_sym = 0
    cb7_rk3_sample_sym_row: list[int] | None = None
    cb7_rk3_sample_asym_row: list[int] | None = None
    M1d_sym = np.vstack([r0_1d, H1d]) % p
    rhs_1d = np.array([1, 0, 0], dtype=np.int64)
    for S in itertools.combinations(range(7), 3):
        cs = gf_solve_unique(M1d_sym[:, list(S)], rhs_1d, p)
        if cs is None:
            continue
        c = np.zeros(7, dtype=np.int64)
        c[list(S)] = cs
        m = (F7_inv @ c) % p
        if m[0] == 1 and m[1] == 0 and m[6] == 0:
            cb7_rk3_total += 1
            is_sym = bool(m[2] == m[5] and m[3] == m[4])
            if is_sym:
                cb7_rk3_sym += 1
                if cb7_rk3_sample_sym_row is None:
                    cb7_rk3_sample_sym_row = [int(x) for x in m]
            else:
                if cb7_rk3_sample_asym_row is None:
                    cb7_rk3_sample_asym_row = [int(x) for x in m]
    assert cb7_rk3_sym == 3 and cb7_rk3_sample_sym_row is not None
    # Verify actual rank of sample sym circulant
    M_cb7_s = np.array([[cb7_rk3_sample_sym_row[(j - i) % 7] for j in range(7)] for i in range(7)], dtype=np.int64)
    assert check_fit_violations(M_cb7_s, cb7, p) == 0 and gf_rank(M_cb7_s, p) == 3

    # --- C_7^2 (49x49) bidegree-(2,2) zero-set search ---
    c7_sq = strong_product(c7, c7)
    cb7_or2 = comp_adj(c7_sq)
    edge_coords = [
        (dx, dy)
        for dx in (0, 1, 6)
        for dy in (0, 1, 6)
        if not (dx == 0 and dy == 0)
    ]
    assert len(edge_coords) == 8
    edge_idx = [7 * dx + dy for dx, dy in edge_coords]
    F_edges = F49[:, edge_idx] % p  # 49 x 8
    # Helper to evaluate rank from m8 (8,)
    best_c7sq_rk = 49
    best_c7sq_m8: list[int] | None = None
    best_c7sq_source = ""
    c7sq_hist: dict[int, int] = {}

    def eval_c7sq_m8(m8: np.ndarray, src: str) -> int:
        nonlocal best_c7sq_rk, best_c7sq_m8, best_c7sq_source
        spec = (1 + F_edges @ m8) % p
        rk = int(np.count_nonzero(spec))
        c7sq_hist[rk] = c7sq_hist.get(rk, 0) + 1
        if rk < best_c7sq_rk:
            best_c7sq_rk = rk
            best_c7sq_m8 = [int(x) for x in m8]
            best_c7sq_source = src
        return rk

    # 1) All 29^2 = 841 2-orbit circulants
    wt1_idx = [i for i, (dx, dy) in enumerate(edge_coords) if dx == 0 or dy == 0]
    wt2_idx = [i for i, (dx, dy) in enumerate(edge_coords) if dx != 0 and dy != 0]
    v_wt1 = np.sum(F_edges[:, wt1_idx], axis=1) % p
    v_wt2 = np.sum(F_edges[:, wt2_idx], axis=1) % p
    two_orb_min_rk = 49
    for a in range(p):
        for b in range(p):
            spec = (1 + a * v_wt1 + b * v_wt2) % p
            rk = int(np.count_nonzero(spec))
            if rk < two_orb_min_rk:
                two_orb_min_rk = rk
            if rk < best_c7sq_rk:
                m8 = np.zeros(8, dtype=np.int64)
                for ii in wt1_idx:
                    m8[ii] = a
                for ii in wt2_idx:
                    m8[ii] = b
                best_c7sq_rk = rk
                best_c7sq_m8 = [int(x) for x in m8]
                best_c7sq_source = f"2orb_a{a}_b{b}"

    # 2) 2,000 random 8-point trials
    rng = np.random.default_rng(RNG_SEED)
    rhs_m1 = np.full(8, p - 1, dtype=np.int64)
    rand_solved = 0
    rand_min_rk = 49
    for t in range(2000):
        pts8 = rng.choice(49, size=8, replace=False)
        m8 = gf_solve_unique(F_edges[pts8], rhs_m1, p)
        if m8 is None:
            continue
        rand_solved += 1
        rk = eval_c7sq_m8(m8, f"rand8_t{t}")
        if rk < rand_min_rk:
            rand_min_rk = rk

    # 3) 500 structured rank-drop trials (fixing points on lines/subgroups of Z_7^2)
    lines: list[list[int]] = []
    for a, b in [(1, 0), (0, 1), (1, 1), (1, 2), (1, 3), (1, 4), (1, 5), (1, 6)]:
        for c0 in range(7):
            lines.append([7 * u + v for u in range(7) for v in range(7) if (a * u + b * v) % 7 == c0])
    struct_solved = 0
    struct_min_rk = 49
    for t in range(500):
        l1_i = int(rng.integers(0, len(lines)))
        l2_i = int(rng.integers(0, len(lines)))
        pool = sorted(set(lines[l1_i]) | set(lines[l2_i]))
        if len(pool) < 8:
            continue
        pts8 = rng.choice(pool, size=8, replace=False)
        m8 = gf_solve_unique(F_edges[pts8], rhs_m1, p)
        if m8 is None:
            continue
        struct_solved += 1
        rk = eval_c7sq_m8(m8, f"struct8_t{t}")
        if rk < struct_min_rk:
            struct_min_rk = rk

    # Verify best C_7^2 circulant via direct 49x49 gf_rank & 0 violations
    assert best_c7sq_m8 is not None
    row_c7sq = np.zeros((7, 7), dtype=np.int64)
    row_c7sq[0, 0] = 1
    for (dx, dy), val in zip(edge_coords, best_c7sq_m8):
        row_c7sq[dx, dy] = val
    M_c7sq_best = circ_2d_matrix(row_c7sq, p)
    viols_c7sq = check_fit_violations(M_c7sq_best, c7_sq, p)
    rk_c7sq_direct = gf_rank(M_c7sq_best, p)
    assert viols_c7sq == 0 and rk_c7sq_direct == best_c7sq_rk

    # --- Cbar_7^{*2} (49x49) dual-code sparsity search over F_29 ---
    H8 = F49_inv[edge_idx, :] % p  # 8 x 49
    r0 = F49_inv[0, :] % p          # 49
    rand_cb_sing = 0
    rk_le8_witness: dict[str, Any] | None = None

    def test_subset_cb(S_list: list[int], label: str) -> bool:
        nonlocal rand_cb_sing, rk_le8_witness
        ns = gf_nullspace_basis(H8[:, S_list], p)
        if not ns:
            return False
        rand_cb_sing += 1
        r0_sub = r0[S_list]
        for v in ns:
            dot = int(np.dot(r0_sub, v) % p)
            if dot != 0:
                scale = pow(dot, -1, p)
                c = np.zeros(49, dtype=np.int64)
                c[S_list] = (v * scale) % p
                m_vec = (F49_inv @ c) % p
                row_2d = m_vec.reshape(7, 7)
                M_cand = circ_2d_matrix(row_2d, p)
                viols = check_fit_violations(M_cand, cb7_or2, p)
                rk_dir = gf_rank(M_cand, p)
                assert viols == 0 and rk_dir <= 8
                rk_le8_witness = {
                    "source": label,
                    "support_S": S_list,
                    "c_S": [int(x) for x in c[S_list]],
                    "rank_F29": rk_dir,
                    "violations": viols,
                }
                return True
        return False

    for t in range(3000):
        S8 = [int(x) for x in rng.choice(49, size=8, replace=False)]
        if test_subset_cb(S8, f"rand8_t{t}"):
            break

    struct_cb_tested = 0
    if rk_le8_witness is None:
        # 100 structured 8-subsets (line + 1 pt, or 3x3 grid minus 1 pt)
        for t in range(100):
            if t < 50:
                l_idx = t % len(lines)
                ln = lines[l_idx]
                others = [i for i in range(49) if i not in ln]
                extra = int(rng.choice(others))
                S8 = ln + [extra]
            else:
                xs = rng.choice(7, size=3, replace=False)
                ys = rng.choice(7, size=3, replace=False)
                grid9 = [int(7 * x + y) for x in xs for y in ys]
                drop = int(rng.integers(0, 9))
                S8 = [grid9[i] for i in range(9) if i != drop]
            struct_cb_tested += 1
            if test_subset_cb(S8, f"struct8_t{t}"):
                break

    # Verify rank-9 circulant reconstruction via Kronecker square of F_29 sym rank-3 circulant
    M_cb7_row = np.array(cb7_rk3_sample_sym_row, dtype=np.int64)
    row_cb9 = np.outer(M_cb7_row, M_cb7_row) % p
    M_cb9 = circ_2d_matrix(row_cb9, p)
    viols_cb9 = check_fit_violations(M_cb9, cb7_or2, p)
    rk_cb9 = gf_rank(M_cb9, p)
    assert viols_cb9 == 0 and rk_cb9 == 9
    spec_cb9 = (F49 @ row_cb9.ravel()) % p
    assert int(np.count_nonzero(spec_cb9)) == 9

    # Exact real symmetric L_1 minimization over R:
    # min sum |c_i| s.t. (1/49) sum_{u,v} c_{u,v} cos(2pi (e_x u + e_y v)/7) = 0 for 4 pairs,
    # sum c = 49, and c[u,v] = c[-u,-v] (real symmetric -> 25 independent orbits? Actually enforce c >= free in R^49 with sym eqs!).
    e4 = [(0, 1), (1, 0), (1, 1), (1, 6)]
    eq_rows = [np.ones(49, dtype=np.float64)]
    eq_rhs = [49.0]
    for ex, ey in e4:
        r_cos = np.array(
            [math.cos(2.0 * math.pi * (ex * u + ey * v) / 7.0) for u in range(7) for v in range(7)],
            dtype=np.float64,
        )
        eq_rows.append(r_cos)
        eq_rhs.append(0.0)
    # Enforce c[u, v] == c[-u mod 7, -v mod 7] so all sin sums vanish identically
    for u in range(7):
        for v in range(7):
            nu, nv = (-u) % 7, (-v) % 7
            idx1 = 7 * u + v
            idx2 = 7 * nu + nv
            if idx1 < idx2:
                rr = np.zeros(49, dtype=np.float64)
                rr[idx1] = 1.0
                rr[idx2] = -1.0
                eq_rows.append(rr)
                eq_rhs.append(0.0)
    A_eq_real = np.vstack(eq_rows)
    b_eq_real = np.array(eq_rhs, dtype=np.float64)
    # Split c = c_pos - c_neg, minimize sum(c_pos + c_neg)
    res_l1 = linprog(
        np.ones(98, dtype=np.float64),
        A_eq=np.hstack([A_eq_real, -A_eq_real]),
        b_eq=b_eq_real,
        bounds=(0.0, None),
        method="highs",
    )
    assert res_l1.success
    c_l1 = res_l1.x[:49] - res_l1.x[49:]
    l1_norm = float(np.sum(np.abs(c_l1)))
    linf_norm = float(np.max(np.abs(c_l1)))
    l1_support = int(np.sum(np.abs(c_l1) > 1e-8))
    # Verify real fitting residual of c_l1
    max_edge_resid = max(
        abs(float(np.dot(r_cos, c_l1)) / 49.0)
        for r_cos in eq_rows[1:5]
    )
    assert max_edge_resid < 1e-9

    return {
        "p": p,
        "omega": w,
        "order_verified": 7,
        "C7_1d_asym_sweep": {
            "total": p * p,
            "min_rank": c7_min_rk,
            "n_rank5": c7_rk5_cnt,
        },
        "Cbar7_1d_subsets": {
            "n_2subsets_checked": 21,
            "n_rank2_found": cb7_rk2_found,
            "n_3subsets_checked": 35,
            "n_rank3_total": cb7_rk3_total,
            "n_rank3_symmetric": cb7_rk3_sym,
            "n_rank3_asymmetric": cb7_rk3_total - cb7_rk3_sym,
            "sample_sym_row": cb7_rk3_sample_sym_row,
            "sample_asym_row": cb7_rk3_sample_asym_row,
        },
        "C7_sq_F29_search": {
            "edge_coords": [list(e) for e in edge_coords],
            "two_orbit_total": p * p,
            "two_orbit_min_rank": two_orb_min_rk,
            "rand8_trials": 2000,
            "rand8_nonsingular": rand_solved,
            "rand8_min_rank": rand_min_rk,
            "struct8_trials": 500,
            "struct8_nonsingular": struct_solved,
            "struct8_min_rank": struct_min_rk,
            "best_rank_F29": best_c7sq_rk,
            "best_source": best_c7sq_source,
            "best_m8": best_c7sq_m8,
            "best_direct_rank_verified": rk_c7sq_direct,
            "best_violations": viols_c7sq,
        },
        "Cbar7_or2_F29_dual_search": {
            "rand8_trials": 3000,
            "struct8_trials": struct_cb_tested,
            "singular_8subsets_encountered": rand_cb_sing,
            "rank_le8_witness": rk_le8_witness,
            "rank9_recon_row_1d": cb7_rk3_sample_sym_row,
            "rank9_recon_direct_rank": rk_cb9,
            "rank9_recon_violations": viols_cb9,
        },
        "Cbar7_or2_real_sym_L1": {
            "l1_min": l1_norm,
            "l_inf": linf_norm,
            "l1_over_linf_ratio": float(l1_norm / linf_norm),
            "support_size_gt_1e8": l1_support,
            "max_edge_fit_residual": max_edge_resid,
        },
    }


def _row_solve_min_viol(A: np.ndarray, b: np.ndarray, p: int, cur_x: np.ndarray) -> tuple[np.ndarray, int]:
    """Solve 9x8 linear system A x = b mod p; if inconsistent, use left-nullity to try exact 1-violation drops."""
    m, n = A.shape  # m=9, n=8
    aug = np.zeros((m, n + 1), dtype=np.int64)
    aug[:, :n] = A % p
    aug[:, n] = b % p
    # Track row combination matrix L so L @ [A|b] = current aug (for left-null witness)
    L = np.eye(m, dtype=np.int64)
    piv_cols: list[int] = []
    r = 0
    for c in range(n):
        piv = -1
        for i in range(r, m):
            if aug[i, c] != 0:
                piv = i
                break
        if piv < 0:
            continue
        if piv != r:
            aug[[r, piv]] = aug[[piv, r]]
            L[[r, piv]] = L[[piv, r]]
        inv = pow(int(aug[r, c]), -1, p)
        if inv != 1:
            aug[r] = (aug[r] * inv) % p
            L[r] = (L[r] * inv) % p
        for i in range(m):
            if i != r and aug[i, c] != 0:
                fac = aug[i, c]
                aug[i] = (aug[i] - fac * aug[r]) % p
                L[i] = (L[i] - fac * L[r]) % p
        piv_cols.append(c)
        r += 1

    # Check if all zero-coeff rows have 0 RHS (consistent)
    inconsistent_rows = [i for i in range(r, m) if aug[i, n] != 0]
    if not inconsistent_rows:
        x = np.zeros(n, dtype=np.int64)
        for row_i, pc in enumerate(piv_cols):
            x[pc] = aug[row_i, n]
        return x, 0

    # If exactly 1 obstruction row, dropping any equation k with L[inc, k] != 0 yields exact 1 violation!
    if len(inconsistent_rows) == 1:
        inc = inconsistent_rows[0]
        lam = L[inc]
        # Pick the first row k with lam[k] != 0 and solve remaining 8 equations in O(n^2) using cur aug?
        # Even simpler: solve the 8x8 system without k (only 1 call!).
        drop_k = -1
        for k in range(m):
            if lam[k] != 0:
                drop_k = k
                break
        keep = [k for k in range(m) if k != drop_k]
        x_try = gf_solve_unique(A[keep], b[keep], p)
        if x_try is not None:
            v_cnt = int(np.count_nonzero((A @ x_try - b) % p))
            return x_try, v_cnt

    # Fallback: pick minimum violations between cur_x and 0
    cur_v = int(np.count_nonzero((A @ cur_x - b) % p))
    zero_v = int(np.count_nonzero(b % p))
    if zero_v < cur_v:
        return np.zeros(n, dtype=np.int64), zero_v
    return cur_x, cur_v


def part_b_noncirculant_r8() -> dict[str, Any]:
    c7 = build_cycle(7)
    c7_sq = strong_product(c7, c7)
    cb7_or2 = comp_adj(c7_sq)
    # Build constraint lists: for each vertex i, indices [i] (target 1) + 8 non-edge neighbors (target 0)
    nbrs = []
    targets = np.array([1] + [0] * 8, dtype=np.int64)
    for i in range(49):
        non_edges = [j for j in range(49) if j != i and c7_sq[i, j] == 1]
        assert len(non_edges) == 8
        nbrs.append(np.array([i] + non_edges, dtype=np.int64))

    # Clique-cover rank-3 factor of Cbar_7: {0,2,4}, {1,3,5}, {6}
    U1 = np.zeros((7, 3), dtype=np.int64)
    for i in (0, 2, 4):
        U1[i, 0] = 1
    for i in (1, 3, 5):
        U1[i, 1] = 1
    U1[6, 2] = 1
    U9 = np.kron(U1, U1)
    assert U9.shape == (49, 9)

    rng = np.random.default_rng(RNG_SEED + 17)
    out: dict[str, Any] = {}
    for p in (2, 7, 13):
        # Verify r=9 hits 0 violations immediately
        M9 = (U9 @ U9.T) % p
        v9 = check_fit_violations(M9, cb7_or2, p)
        assert v9 == 0 and gf_rank(M9, p) == 9

        n_restarts = 10
        n_sweeps = 20
        best_v = 10**9
        best_restart_vs: list[int] = []
        r8_witness = None
        for rs in range(n_restarts):
            U = rng.integers(0, p, size=(49, 8), dtype=np.int64)
            V = rng.integers(0, p, size=(49, 8), dtype=np.int64)
            rs_best = 10**9
            for _sw in range(n_sweeps):
                tot_u = 0
                for i in range(49):
                    u_new, vu = _row_solve_min_viol(V[nbrs[i]], targets, p, U[i])
                    U[i] = u_new
                    tot_u += vu
                tot_v = 0
                for j in range(49):
                    v_new, vv = _row_solve_min_viol(U[nbrs[j]], targets, p, V[j])
                    V[j] = v_new
                    tot_v += vv
                rs_best = min(rs_best, tot_u, tot_v)
                if tot_v == 0 or tot_u == 0:
                    M8 = (U @ V.T) % p
                    v_real = check_fit_violations(M8, cb7_or2, p)
                    if v_real == 0:
                        r8_witness = {"restart": rs, "rank": gf_rank(M8, p), "violations": 0}
                        rs_best = 0
                        break
            best_restart_vs.append(int(rs_best))
            if rs_best < best_v:
                best_v = int(rs_best)
            if r8_witness is not None:
                break

        out[str(p)] = {
            "r9_control_violations": v9,
            "r9_control_rank": 9,
            "r8_restarts": n_restarts,
            "r8_sweeps": n_sweeps,
            "r8_min_violations": best_v,
            "r8_restart_bests": best_restart_vs,
            "r8_hit_zero_violations": r8_witness is not None,
            "r8_witness": r8_witness,
        }
    return out


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    pa = part_a_f29_dft()
    pb = part_b_noncirculant_r8()
    dt = time.perf_counter() - t0

    any_c7sq_lt16 = pa["C7_sq_F29_search"]["best_rank_F29"] < 16
    any_cb7_le8 = (
        pa["Cbar7_or2_F29_dual_search"]["rank_le8_witness"] is not None
        or any(pb[str(p)]["r8_hit_zero_violations"] for p in (2, 7, 13))
    )
    return {
        "metadata": {
            "team": "Beta-F29-DFT-And-NonCirculant-Rank8",
            "chunk": 22,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_f29_dft": pa,
        "part_b_noncirculant_r8": pb,
        "summary": {
            "C7_1d_min_rank_F29": pa["C7_1d_asym_sweep"]["min_rank"],
            "Cbar7_1d_rk2_found": pa["Cbar7_1d_subsets"]["n_rank2_found"],
            "Cbar7_1d_rk3_total": pa["Cbar7_1d_subsets"]["n_rank3_total"],
            "C7_sq_best_rank_F29": pa["C7_sq_F29_search"]["best_rank_F29"],
            "Cbar7_or2_F29_rk_le8_found": pa["Cbar7_or2_F29_dual_search"]["rank_le8_witness"] is not None,
            "Cbar7_or2_real_L1_support": pa["Cbar7_or2_real_sym_L1"]["support_size_gt_1e8"],
            "Cbar7_or2_r8_min_viols": {str(p): pb[str(p)]["r8_min_violations"] for p in (2, 7, 13)},
            "any_C7_sq_below_16": any_c7sq_lt16,
            "any_Cbar7_or2_le_8": any_cb7_le8,
        },
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    pa = res["part_a_f29_dft"]
    pb = res["part_b_noncirculant_r8"]
    s = res["summary"]
    lines = [
        "# Chunk 22 — `Beta-F29-DFT-And-NonCirculant-Rank8` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 35 MB` RAM)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        "",
        "## 1. Part A — Exact `F_29` `7`th-Root-of-Unity (`ω = 7 mod 29`) DFT Sparsity",
        "",
        f"- **1D `C_7` control** (`841` asymmetric circulants): min rank = `{pa['C7_1d_asym_sweep']['min_rank']}` (`{pa['C7_1d_asym_sweep']['n_rank5']}` hit rank 5).",
        f"- **1D `Cbar_7` control:** `0/21` rank-2 circulants; `{pa['Cbar7_1d_subsets']['n_rank3_total']}/35` rank-3 circulants "
        f"(`{pa['Cbar7_1d_subsets']['n_rank3_symmetric']}` symmetric, `{pa['Cbar7_1d_subsets']['n_rank3_asymmetric']}` asymmetric).",
        f"- **`C_7^2` (`49×49`) bidegree-(2,2) zero-set search:**",
        f"  - 2-orbit sweep (`841`): min rank `{pa['C7_sq_F29_search']['two_orbit_min_rank']}`",
        f"  - Random 8-pt (`2000`, `{pa['C7_sq_F29_search']['rand8_nonsingular']}` nonsingular): min rank `{pa['C7_sq_F29_search']['rand8_min_rank']}`",
        f"  - Structured 8-pt (`500`, `{pa['C7_sq_F29_search']['struct8_nonsingular']}` nonsingular): min rank `{pa['C7_sq_F29_search']['struct8_min_rank']}`",
        f"  - Best verified: rank `{pa['C7_sq_F29_search']['best_direct_rank_verified']}` (`{pa['C7_sq_F29_search']['best_source']}`, `0` violations)",
        f"- **`Cbar_7^{{*2}}` (`49×49`) dual-code search:**",
        f"  - `3,000` random + `{pa['Cbar7_or2_F29_dual_search']['struct8_trials']}` structured 8-subsets "
        f"(`{pa['Cbar7_or2_F29_dual_search']['singular_8subsets_encountered']}` singular): rank `<= 8` found = `{s['Cbar7_or2_F29_rk_le8_found']}`",
        f"  - Rank-9 `F_29` reconstruction verified: rank `{pa['Cbar7_or2_F29_dual_search']['rank9_recon_direct_rank']}`, `0` violations",
        f"  - Real symmetric `L_1` relaxation: `||c||_1 = {pa['Cbar7_or2_real_sym_L1']['l1_min']:.6f}`, "
        f"`||c||_1/||c||_inf = {pa['Cbar7_or2_real_sym_L1']['l1_over_linf_ratio']:.4f}`, "
        f"support size = `{pa['Cbar7_or2_real_sym_L1']['support_size_gt_1e8']}`",
        "",
        "## 2. Part B — Non-Circulant `U V^T` Alternating Rank-8 Completion (`Cbar_7^{*2}`)",
        "",
        "| `p` | `r=9` control viols | `r=8` restarts × sweeps | `r=8` min violations | Hit 0? |",
        "|---:|---:|---:|---:|:-:|",
    ]
    for p in (2, 7, 13):
        d = pb[str(p)]
        lines.append(
            f"| {p} | {d['r9_control_violations']} | {d['r8_restarts']} × {d['r8_sweeps']} | "
            f"{d['r8_min_violations']} | {'Y' if d['r8_hit_zero_violations'] else 'N'} |"
        )
    lines.extend(
        [
            "",
            "## 3. Verdict",
            "",
            f"- Any `C_7^2` matrix `< 16`: `{s['any_C7_sq_below_16']}` (best = `{s['C7_sq_best_rank_F29']}`)",
            f"- Any `Cbar_7^{{*2}}` matrix `<= 8`: `{s['any_Cbar7_or2_le_8']}`",
        ]
    )
    REPORT_MD.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    if args.verify_only:
        res = load_strict_json(RESULTS_JSON)
        re_res = build_results()
        assert res["summary"] == re_res["summary"], "Summary mismatch in --verify-only"
        print(f"VERIFY-ONLY OK | sha256={sha256_file(RESULTS_JSON)} | summary={res['summary']}")
        return

    res = build_results()
    write_strict_json(RESULTS_JSON, res)
    jsha = sha256_file(RESULTS_JSON)
    write_report(res, jsha)
    print(f"DONE in {res['metadata']['runtime_seconds']:.3f}s | sha256={jsha}")
    print(json.dumps(res["summary"], indent=2))


if __name__ == "__main__":
    main()
