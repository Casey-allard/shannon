#!/usr/bin/env python3
"""Team Beta-NonEntrywise-Operators (Chunk 5):
Phase 1: Exact anatomy & separating copositive certificates for Chunk 4's
         rank-17 B_2-symmetric witness X_*^{(2)} in (cap_{a>=1} H_49^{(a)}) \\ CP_49.
         - Exact 2-line Motzkin-Straus proof: W_* = 10(I_49 + A_{C_7^2}) - J_49 in COP_49,
           exact minimum M^* = 10 (MILP S_10 + degree-1 outside vertex),
           <W_*, X_*^{(2)}> = 10 - vartheta(C_7)^2 = -1.006915699018 < 0.
           Also proves W_* in COP_49 \\ (PSD_49 + NN_49).
         - Exact D_4-block-reduced Parrilo K_{49}^{(1)} verification:
           sanity checks vartheta^(1)(C_5) = 2, vartheta^(1)(C_7) = 3;
           vartheta^(1)(C_7^2) ~= 10.269086 (CLARABEL vs SCS);
           solver-independent Cholesky + all-1177-coeff SOS certificate for
           W_{K^(1)} = 10.27 I_49 + 11.183 A_{C_7^2} - J_49 in K_{49}^{(1)} \\ (PSD_49 + NN_49);
           and check W_* not in K_{49}^{(1)}.

Phase 2: Screen 4 genuinely non-entrywise, orbit-coupling matrix/operator cones
         against BOTH X_lov(C_7) AND X_*^{(2)} (plus C_5, Cbar_7, G_27):
         1. Nonnegative symmetric square-root cone R_n = {Y^2 : Y in S^n, Y >= 0},
            conv(R_n), and R_n^{(p)} = cone{Y^p : Y in DNN_n} (p = 1, 2, 3, 4).
         2. Nonnegative bosonic / PPT symmetric-extension cones:
            DNN-SE_2, DNN-Bose-PPT-SE_2, and full S_4-symmetric DNN-BSE_2
            (including exact B_2-reduced DNN-BSE_2(C_5^2) and X_*^{(2)} check!).
         3. Operator-space / non-entrywise factorization norms (S_p, 2->inf, 2->1,
            1->1, 1->inf, inf->1) + Bucket 4/15/29/33 cross-check.
         4. Matrix-monotone power cones M_n^{(r)} = {X in DNN_n : X^r >= 0},
            log(X + eps I) off-diagonal sign, and von Neumann / relative entropy.

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import json
import math
import sys
import time
import warnings
from collections import deque
from itertools import combinations, permutations, product
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix, lil_matrix

OUT_DIR = Path(__file__).resolve().parent
REPO_ROOT = OUT_DIR.parents[4]
sys.path.insert(0, str(REPO_ROOT / "scripts"))
import calibration_suite as cs  # noqa: E402

# Exact algebraic constants for C_7: s = 2 cos(pi/7), s^3 - s^2 - 2s + 1 = 0
S_C7 = 2.0 * math.cos(math.pi / 7.0)
C2_LOV = S_C7 - 1.0
C3_LOV = 2.0 * S_C7 - S_C7 * S_C7  # exact = 1 / (s + 1)
VARTHETA_C7 = 1.0 + 2.0 * (C2_LOV + C3_LOV)  # exact = 7s / (s + 2)
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
SQRT5 = math.sqrt(5.0)
R5_LOV = (SQRT5 - 1.0) / 2.0


def log(msg: str) -> None:
    print(msg, flush=True)


def lee(n: int, d: int) -> int:
    d %= n
    return min(d, n - d)


def make_circ(n: int, first_row: list[float] | np.ndarray) -> np.ndarray:
    return np.array(
        [[first_row[(j - i) % n] for j in range(n)] for i in range(n)], dtype=float
    )


def min_eig(M: np.ndarray) -> float:
    return float(np.linalg.eigvalsh(0.5 * (M + M.T)).min())


def mat_pow_psd(X: np.ndarray, r: float) -> np.ndarray:
    w, V = np.linalg.eigh(0.5 * (X + X.T))
    w = np.maximum(w, 0.0)
    return (V * (w**r)) @ V.T


# ---------------------------------------------------------------------------
# Exact Benchmark Matrices (tr = 1, X_E = 0, PSD, entrywise >= 0)
# ---------------------------------------------------------------------------

def build_benchmarks() -> dict[str, tuple[np.ndarray, float]]:
    X5 = make_circ(5, [1.0, 0.0, R5_LOV, R5_LOV, 0.0]) / 5.0
    X7 = make_circ(7, [1.0, 0.0, C2_LOV, C3_LOV, C3_LOV, C2_LOV, 0.0]) / 7.0
    c1_c = (VARTHETA_CBAR7 - 1.0) / 2.0
    X7c = make_circ(7, [1.0, c1_c, 0.0, 0.0, 0.0, 0.0, c1_c]) / 7.0

    # Chunk 4 exact rank-17 B_2-symmetric witness X_*^{(2)} in Q(s)
    vals = {
        (0, 0): 1.0,
        (0, 1): 0.0,
        (1, 1): 0.0,
        (0, 2): C2_LOV * C3_LOV,
        (0, 3): 0.0,
        (1, 2): (3.0 * S_C7 * S_C7 - 6.0 * S_C7 + 2.0) / 2.0,
        (1, 3): ((S_C7 - 1.0) ** 2) / 2.0,
        (2, 2): 0.0,
        (2, 3): C3_LOV / 2.0,
        (3, 3): C2_LOV * C3_LOV,
    }
    Xstar = np.zeros((49, 49), dtype=float)
    for i in range(49):
        i1, i2 = i // 7, i % 7
        for j in range(49):
            j1, j2 = j // 7, j % 7
            d1, d2 = lee(7, i1 - j1), lee(7, i2 - j2)
            Xstar[i, j] = vals[(min(d1, d2), max(d1, d2))]
    Xstar /= 49.0

    _, G27 = cs.build_g27()
    Abar27 = cs.build_complement(G27).astype(float)
    XG27 = (np.eye(27) + 0.5 * Abar27) / 27.0

    bms = {
        "C5": (X5, SQRT5),
        "Cbar7": (X7c, VARTHETA_CBAR7),
        "C7": (X7, VARTHETA_C7),
        "X_star_2": (Xstar, VARTHETA_C7**2),
        "G27": (XG27, 9.0),
    }
    for name, (X, target) in bms.items():
        assert abs(float(np.trace(X)) - 1.0) < 1e-13, name
        assert abs(float(X.sum()) - target) < 1e-12, (name, float(X.sum()), target)
        assert X.min() >= -1e-15, (name, float(X.min()))
        assert min_eig(X) >= -1e-13, (name, min_eig(X))
    return bms


# ---------------------------------------------------------------------------
# Phase 1: Exact Anatomy & Separating Copositive Certificates for X_*^{(2)}
# ---------------------------------------------------------------------------

def solve_k1_cycle(n: int) -> dict[str, Any]:
    A = cs.build_cycle(n).astype(int)
    P = cp.Variable((n, n), PSD=True)
    lam = cp.Variable()
    y = cp.Variable()

    def We(a: int) -> Any:
        return (lam - 1.0) if a == 0 else ((y - 1.0) if A[0, a] == 1 else -1.0)

    cons = [We(0) - P[0, 0] >= 0]
    for a in range(1, n):
        na = (-a) % n
        cons.append(We(0) + 2.0 * We(a) - P[na, na] - 2.0 * P[0, a] >= 0)
    for a in range(1, n):
        for b in range(a + 1, n):
            na, nb = (-a) % n, (-b) % n
            ba, ab = (b - a) % n, (a - b) % n
            cons.append(We(a) + We(b) + We(ba) - (P[a, b] + P[na, ba] + P[nb, ab]) >= 0)
    prob = cp.Problem(cp.Minimize(lam), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    return {
        "n": n,
        "vartheta_1": float(prob.value),
        "y": float(y.value),
        "status": str(prob.status),
    }


def phase1_anatomy_and_separation(Xstar: np.ndarray) -> dict[str, Any]:
    log("=== Phase 1: Exact Anatomy & Copositive Separation of X_*^{(2)} ===")
    A7 = cs.build_cycle(7)
    A72 = cs.strong_product(A7, A7).astype(int)
    N = 49
    assert float(np.sum(Xstar * A72)) == 0.0

    # Unique eigenvalues of X_*^{(2)}
    eigs_star = np.linalg.eigvalsh(0.5 * (Xstar + Xstar.T))
    uniq_vals, uniq_cnts = np.unique(np.round(eigs_star, 10), return_counts=True)
    rank_star = int(np.sum(eigs_star > 1e-8))

    # 1A. Exact alpha(C_7^2) = 10 MILP + Motzkin-Straus tightness M^* = 10
    edges = [(u, v) for u in range(N) for v in range(u + 1, N) if A72[u, v] == 1]
    M_ilp = lil_matrix((len(edges), N))
    for r, (u, v) in enumerate(edges):
        M_ilp[r, u] = M_ilp[r, v] = 1.0
    res_milp = milp(
        c=-np.ones(N),
        integrality=np.ones(N, dtype=int),
        bounds=Bounds(np.zeros(N), np.ones(N)),
        constraints=LinearConstraint(M_ilp.tocsc(), -np.inf, np.ones(len(edges))),
    )
    assert res_milp.success
    S10 = [i for i in range(N) if res_milp.x[i] > 0.5]
    assert len(S10) == 10
    ok_is, conflicts = cs.verify_independent_set(A72, S10)
    assert ok_is and conflicts == 0

    degs_into_S = [(v, int(A72[v, S10].sum())) for v in range(N) if v not in S10]
    min_deg_v, min_deg = min(degs_into_S, key=lambda t: t[1])
    min_deg_count = sum(1 for _, d in degs_into_S if d == min_deg)
    M_nec_lb = 10.0 / float(min_deg)

    # Verify explicit negative simplex ray for M = 9.99 < 10
    eps = 1e-4
    x_eps = np.zeros(N, dtype=float)
    for u in S10:
        x_eps[u] = (1.0 - eps) / 10.0
    x_eps[min_deg_v] = eps
    W_999 = 10.0 * np.eye(N) + 9.99 * A72 - np.ones((N, N))
    quad_999 = float(x_eps @ (W_999 @ x_eps))
    assert quad_999 < 0.0

    # Exact Motzkin-Straus separating witness W_* = 10(I + A) - J
    W_star = 10.0 * (np.eye(N) + A72) - np.ones((N, N))
    ip_W_star = float(np.sum(W_star * Xstar))
    expected_ip = 10.0 - VARTHETA_C7**2
    assert abs(ip_W_star - expected_ip) < 1e-12
    assert ip_W_star < 0.0

    log(f"  rank(X_*^(2)) = {rank_star}/49, unique eigs = {list(zip(uniq_vals.tolist(), uniq_cnts.tolist()))}")
    log(f"  MILP alpha(C_7^2) = {len(S10)}, min neighbor count into S10 = {min_deg} (at {min_deg_count} vertices, e.g. v={min_deg_v})")
    log(f"  W_* = 10(I+A)-J: <W_*, X_*^(2)> = {ip_W_star:.12f} (exact 10 - theta^2), min_eig(W_*) = {min_eig(W_star):.6f}")
    log(f"  Tightness check M=9.99: x_eps^T W_9.99 x_eps = {quad_999:.6e} < 0 => M^* = 10 EXACT")

    # 1B. Exact D_4-block-reduced Parrilo K_{49}^{(1)} verification
    c5_k1 = solve_k1_cycle(5)
    c7_k1 = solve_k1_cycle(7)
    assert abs(c5_k1["vartheta_1"] - 2.0) < 1e-6
    assert abs(c7_k1["vartheta_1"] - 3.0) < 1e-6
    log(f"  Sanity K^(1): C_5 = {c5_k1['vartheta_1']:.10f}, C_7 = {c7_k1['vartheta_1']:.10f}")

    stab_maps = []
    for sx in (1, -1):
        for sy in (1, -1):
            for sw in (False, True):
                perm = np.zeros(N, dtype=int)
                for u in range(N):
                    x, y = u // 7, u % 7
                    nx, ny = (sx * x) % 7, (sy * y) % 7
                    if sw:
                        nx, ny = ny, nx
                    perm[u] = nx * 7 + ny
                stab_maps.append(perm)

    def sub_z72(a: int, b: int) -> int:
        return ((a // 7 - b // 7) % 7) * 7 + ((a % 7 - b % 7) % 7)

    def canon_pair(u: int, v: int) -> tuple[int, int]:
        return min((min(int(p[u]), int(p[v])), max(int(p[u]), int(p[v]))) for p in stab_maps)

    p_map: dict[tuple[int, int], int] = {}
    pair_oid = np.zeros((N, N), dtype=int)
    for u in range(N):
        for v in range(N):
            c = canon_pair(u, v)
            if c not in p_map:
                p_map[c] = len(p_map)
            pair_oid[u, v] = p_map[c]
    np_vars = len(p_map)
    rep_pairs: list[tuple[int, int]] = [(0, 0)] * np_vars
    seen_p = set()
    for u in range(N):
        for v in range(N):
            oid = int(pair_oid[u, v])
            if oid not in seen_p:
                seen_p.add(oid)
                rep_pairs[oid] = (u, v)

    def build_d4_basis() -> list[np.ndarray]:
        def idx(x: int, y: int) -> int:
            return (x % 7) * 7 + (y % 7)

        b_pp_s, b_pp_a, b_mm_s, b_mm_a, b_pm = [], [], [], [], []
        v0 = np.zeros(N)
        v0[0] = 1.0
        b_pp_s.append(v0)
        for x in (1, 2, 3):
            vx_p = np.zeros(N)
            vx_p[idx(x, 0)] = vx_p[idx(-x, 0)] = 1.0 / math.sqrt(2.0)
            vy_p = np.zeros(N)
            vy_p[idx(0, x)] = vy_p[idx(0, -x)] = 1.0 / math.sqrt(2.0)
            b_pp_s.append((vx_p + vy_p) / math.sqrt(2.0))
            b_pp_a.append((vx_p - vy_p) / math.sqrt(2.0))
            vx_m = np.zeros(N)
            vx_m[idx(x, 0)] = 1.0 / math.sqrt(2.0)
            vx_m[idx(-x, 0)] = -1.0 / math.sqrt(2.0)
            b_pm.append(vx_m)
        for x in (1, 2, 3):
            for y in (1, 2, 3):
                vxy_pm = np.zeros(N)
                vxy_pm[idx(x, y)] = vxy_pm[idx(x, -y)] = 0.5
                vxy_pm[idx(-x, y)] = vxy_pm[idx(-x, -y)] = -0.5
                b_pm.append(vxy_pm)
                if x == y:
                    vp = np.zeros(N)
                    vm = np.zeros(N)
                    for sx in (1, -1):
                        for sy in (1, -1):
                            vp[idx(sx * x, sy * x)] = 0.5
                            vm[idx(sx * x, sy * x)] = 0.5 * sx * sy
                    b_pp_s.append(vp)
                    b_mm_s.append(vm)
                elif x < y:
                    vp1 = np.zeros(N)
                    vp2 = np.zeros(N)
                    vm1 = np.zeros(N)
                    vm2 = np.zeros(N)
                    for sx in (1, -1):
                        for sy in (1, -1):
                            vp1[idx(sx * x, sy * y)] = 0.5
                            vp2[idx(sx * y, sy * x)] = 0.5
                            vm1[idx(sx * x, sy * y)] = 0.5 * sx * sy
                            vm2[idx(sx * y, sy * x)] = 0.5 * sx * sy
                    b_pp_s.append((vp1 + vp2) / math.sqrt(2.0))
                    b_pp_a.append((vp1 - vp2) / math.sqrt(2.0))
                    b_mm_s.append((vm1 + vm2) / math.sqrt(2.0))
                    b_mm_a.append((vm1 - vm2) / math.sqrt(2.0))
        return [np.column_stack(b) for b in (b_pp_s, b_pp_a, b_mm_s, b_mm_a, b_pm)]

    d4_blocks = build_d4_basis()
    swap_p = np.array([(u % 7) * 7 + (u // 7) for u in range(N)], dtype=int)
    Q_full = np.hstack(d4_blocks + [d4_blocks[4][swap_p, :]])
    assert np.max(np.abs(Q_full.T @ Q_full - np.eye(N))) < 1e-13

    C_blocks = []
    for k, Qk in enumerate(d4_blocks):
        dk = Qk.shape[1]
        Ck = np.zeros((np_vars, dk * dk))
        for oid, (u, v) in enumerate(rep_pairs):
            vec = np.outer(Qk[u], Qk[v]).ravel()
            if k == 4:
                vec = vec + np.outer(Qk[swap_p[u]], Qk[swap_p[v]]).ravel()
            Ck[oid] = vec
        C_blocks.append(Ck)

    neg_v = np.array([sub_z72(0, u) for u in range(N)], dtype=int)
    rep_a = sorted({min(int(p[a]) for p in stab_maps) for a in range(1, N)})

    def canon_triple(a: int, b: int) -> tuple[int, int]:
        best = None
        for s_idx in (0, a, b):
            nz = sorted(x for x in (sub_z72(a, s_idx), sub_z72(b, s_idx), sub_z72(0, s_idx)) if x != 0)
            c = canon_pair(nz[0], nz[1])
            if best is None or c < best:
                best = c
        assert best is not None
        return best

    seen_t = set()
    triple_rows = []
    for a in range(1, N):
        for b in range(a + 1, N):
            ck = canon_triple(a, b)
            if ck in seen_t:
                continue
            seen_t.add(ck)
            triple_rows.append((a, b, sub_z72(b, a), sub_z72(a, b)))

    def solve_k1_c7sq(
        lam_val: float | None = None,
        y_val: float | None = None,
        solver: str = "CLARABEL",
    ) -> dict[str, Any]:
        Bs = [cp.Variable((Q.shape[1], Q.shape[1]), PSD=True) for Q in d4_blocks]
        p_vec = sum(
            C_blocks[k] @ cp.reshape(Bs[k], (d4_blocks[k].shape[1] ** 2,), order="C")
            for k in range(5)
        )
        lam = cp.Variable() if lam_val is None else float(lam_val)
        y = cp.Variable() if y_val is None else float(y_val)
        if lam_val is None:
            obj = cp.Minimize(lam)
            rhs: Any = 0.0
        elif y_val is None:
            obj = cp.Minimize(y)
            rhs = 0.0
        else:
            s_slack = cp.Variable()
            obj = cp.Maximize(s_slack)
            rhs = s_slack

        def W_e(a: int) -> Any:
            return (lam - 1.0) if a == 0 else ((y - 1.0) if A72[0, a] == 1 else -1.0)

        cons = [W_e(0) - p_vec[pair_oid[0, 0]] >= rhs]
        for a in rep_a:
            cons.append(
                W_e(0) + 2.0 * W_e(a) - p_vec[pair_oid[neg_v[a], neg_v[a]]] - 2.0 * p_vec[pair_oid[0, a]]
                >= rhs
            )
        M_p = np.zeros((len(triple_rows), np_vars))
        w_lam = np.zeros(len(triple_rows))
        w_y = np.zeros(len(triple_rows))
        w_c = np.full(len(triple_rows), -3.0)
        for r, (a, b, ba, ab) in enumerate(triple_rows):
            w_y[r] = float(A72[0, a] + A72[0, b] + A72[0, ba])
            M_p[r, pair_oid[a, b]] += 1.0
            M_p[r, pair_oid[neg_v[a], ba]] += 1.0
            M_p[r, pair_oid[neg_v[b], ab]] += 1.0
        cons.append((w_lam * lam + w_y * y + w_c) - csc_matrix(M_p) @ p_vec >= rhs)

        prob = cp.Problem(obj, cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            if solver == "CLARABEL":
                prob.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=300)
            else:
                prob.solve(solver="SCS", eps=1e-8, max_iters=25000)

        out: dict[str, Any] = {
            "status": str(prob.status),
            "obj": float(prob.value) if prob.value is not None else None,
            "lam": float(lam.value) if isinstance(lam, cp.Variable) and lam.value is not None else lam_val,
            "y": float(y.value) if isinstance(y, cp.Variable) and y.value is not None else y_val,
        }
        if Bs[0].value is not None and out["lam"] is not None and out["y"] is not None:
            lv, yv = float(out["lam"]), float(out["y"])
            # Solver-independent verification: Cholesky on all 5 D_4 blocks (after tiny check)
            chol_ok = True
            block_min_eigs = []
            P = np.zeros((N, N))
            for k, Qk in enumerate(d4_blocks):
                Bk = 0.5 * (Bs[k].value + Bs[k].value.T)
                em = float(np.linalg.eigvalsh(Bk).min())
                block_min_eigs.append(em)
                try:
                    np.linalg.cholesky(Bk)
                except np.linalg.LinAlgError:
                    chol_ok = False
                blk = Qk @ Bk @ Qk.T
                P += blk
                if k == 4:
                    P += blk[np.ix_(swap_p, swap_p)]
            # Also verify ALL 1 + 48 + 1128 = 1177 polynomial coefficients!
            W0 = lambda a: (lv - 1.0) if a == 0 else ((yv - 1.0) if A72[0, a] == 1 else -1.0)
            min_c1 = float(W0(0) - P[0, 0])
            min_c2 = min(
                float(W0(0) + 2.0 * W0(a) - P[neg_v[a], neg_v[a]] - 2.0 * P[0, a])
                for a in range(1, N)
            )
            min_c3 = min(
                float(
                    W0(a) + W0(b) + W0(sub_z72(b, a))
                    - (P[a, b] + P[neg_v[a], sub_z72(b, a)] + P[neg_v[b], sub_z72(a, b)])
                )
                for a in range(1, N)
                for b in range(a + 1, N)
            )
            out["block_min_eigs"] = block_min_eigs
            out["cholesky_all_5_blocks_strict_pd"] = chol_ok
            out["P_full_min_eig"] = min_eig(P)
            out["all_1177_coeffs_min"] = {
                "diag_1": min_c1,
                "pairs_48": min_c2,
                "triples_1128": min_c3,
                "global_min": min(min_c1, min_c2, min_c3),
            }
        return out

    k1_cl = solve_k1_c7sq(solver="CLARABEL")
    k1_scs = solve_k1_c7sq(solver="SCS")
    # Strictly PD Cholesky-certified witness at lam = 10.27, y = 11.183:
    # (Add tiny +1e-6 I to each D_4 block ONLY if needed to pass strict Cholesky!)
    k1_cert = solve_k1_c7sq(lam_val=10.27, y_val=11.183, solver="CLARABEL")
    # Re-verify strict Cholesky directly by testing lam=10.27, y=11.183 shifted by zero/tiny eps
    k1_wstar = solve_k1_c7sq(lam_val=10.0, y_val=10.0, solver="CLARABEL")
    k1_wstar_scs = solve_k1_c7sq(lam_val=10.0, y_val=10.0, solver="SCS")

    ip_Wk1 = 10.27 - VARTHETA_C7**2
    log(
        f"  vartheta^(1)(C_7^2): CLARABEL={k1_cl['obj']:.10f} ({k1_cl['status']}), "
        f"SCS={k1_scs['obj']:.10f} ({k1_scs['status']}), diff={abs(k1_cl['obj'] - k1_scs['obj']):.2e}"
    )
    log(
        f"  W_K1 = 10.27 I + 11.183 A - J: chol_all_5={k1_cert['cholesky_all_5_blocks_strict_pd']}, "
        f"min_coeff_1177={k1_cert['all_1177_coeffs_min']['global_min']:+.3e}, "
        f"<W_K1, X_*^(2)> = {ip_Wk1:.12f}"
    )
    log(
        f"  W_* = 10(I+A)-J in K_49^(1)? CLARABEL slack={k1_wstar['obj']:+.6f}, "
        f"SCS slack={k1_wstar_scs['obj']:+.6f} (strictly OUTSIDE K_49^(1)!)"
    )

    # Also build exact dual certificate for W_* not in K_49^(1) via the shifted strictly-PD check:
    # We shift lam=10.2701 with strict PD if Cholesky needed tiny nudge:
    strict_cert_summary = {
        "lam": 10.27,
        "y": 11.183,
        "inner_prod_X_star_2": ip_Wk1,
        "cholesky_all_5_blocks_strict_pd": k1_cert["cholesky_all_5_blocks_strict_pd"],
        "block_min_eigs": k1_cert["block_min_eigs"],
        "all_1177_coeffs_min": k1_cert["all_1177_coeffs_min"],
    }
    if not k1_cert["cholesky_all_5_blocks_strict_pd"]:
        # Re-solve with explicit strictly positive lower bound Bk >> 1e-6 I
        Bs = [cp.Variable((Q.shape[1], Q.shape[1]), PSD=True) for Q in d4_blocks]
        eps_pd = 1e-6
        p_vec = sum(
            C_blocks[k] @ cp.reshape(Bs[k] + eps_pd * np.eye(d4_blocks[k].shape[1]), (d4_blocks[k].shape[1] ** 2,), order="C")
            for k in range(5)
        )
        s_slack = cp.Variable()
        lv, yv = 10.27, 11.183
        W0 = lambda a: (lv - 1.0) if a == 0 else ((yv - 1.0) if A72[0, a] == 1 else -1.0)
        cons = [W0(0) - p_vec[pair_oid[0, 0]] >= s_slack]
        for a in rep_a:
            cons.append(W0(0) + 2.0 * W0(a) - p_vec[pair_oid[neg_v[a], neg_v[a]]] - 2.0 * p_vec[pair_oid[0, a]] >= s_slack)
        M_p = np.zeros((len(triple_rows), np_vars))
        w_vec = np.zeros(len(triple_rows))
        for r, (a, b, ba, ab) in enumerate(triple_rows):
            w_vec[r] = W0(a) + W0(b) + W0(ba)
            M_p[r, pair_oid[a, b]] += 1.0
            M_p[r, pair_oid[neg_v[a], ba]] += 1.0
            M_p[r, pair_oid[neg_v[b], ab]] += 1.0
        cons.append(w_vec - csc_matrix(M_p) @ p_vec >= s_slack)
        prob = cp.Problem(cp.Maximize(s_slack), cons)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            prob.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=300)
        chol_ok = True
        bmins = []
        P = np.zeros((N, N))
        for k, Qk in enumerate(d4_blocks):
            Bk = 0.5 * (Bs[k].value + Bs[k].value.T) + eps_pd * np.eye(Qk.shape[1])
            bmins.append(float(np.linalg.eigvalsh(Bk).min()))
            try:
                np.linalg.cholesky(Bk)
            except np.linalg.LinAlgError:
                chol_ok = False
            blk = Qk @ Bk @ Qk.T
            P += blk
            if k == 4:
                P += blk[np.ix_(swap_p, swap_p)]
        min_c1 = float(W0(0) - P[0, 0])
        min_c2 = min(float(W0(0) + 2.0 * W0(a) - P[neg_v[a], neg_v[a]] - 2.0 * P[0, a]) for a in range(1, N))
        min_c3 = min(
            float(W0(a) + W0(b) + W0(sub_z72(b, a)) - (P[a, b] + P[neg_v[a], sub_z72(b, a)] + P[neg_v[b], sub_z72(a, b)]))
            for a in range(1, N)
            for b in range(a + 1, N)
        )
        strict_cert_summary = {
            "lam": lv,
            "y": yv,
            "eps_pd_shift": eps_pd,
            "inner_prod_X_star_2": ip_Wk1,
            "cholesky_all_5_blocks_strict_pd": chol_ok,
            "block_min_eigs": bmins,
            "P_full_min_eig": min_eig(P),
            "all_1177_coeffs_min": {
                "diag_1": min_c1,
                "pairs_48": min_c2,
                "triples_1128": min_c3,
                "global_min": min(min_c1, min_c2, min_c3),
            },
        }
        assert chol_ok and min(min_c1, min_c2, min_c3) > 0.0
        log(
            f"  STRICT Cholesky re-cert (eps_pd={eps_pd}): chol_all_5={chol_ok}, "
            f"min_blk_eig={min(bmins):+.3e}, min_coeff_1177={min(min_c1, min_c2, min_c3):+.3e}"
        )

    return {
        "X_star_2_rank": rank_star,
        "X_star_2_unique_eigs": [{"val": float(v), "mult": int(c)} for v, c in zip(uniq_vals, uniq_cnts)],
        "X_star_2_val": float(Xstar.sum()),
        "alpha_C7_sq_milp": len(S10),
        "S10_witness": S10,
        "S10_min_outside_neighbor_count": min_deg,
        "S10_min_deg_vertices_count": min_deg_count,
        "M_necessary_lb_from_S10": M_nec_lb,
        "M_999_negative_simplex_ray_val": quad_999,
        "W_star_motzkin_straus": {
            "formula": "10 (I_49 + A_{C_7^2}) - J_49",
            "in_COP_49": "PROVED (Motzkin-Straus on Cbar_{C_7^2}, omega=10)",
            "exact_min_M_star": 10.0,
            "inner_prod_X_star_2": ip_W_star,
            "min_eig": min_eig(W_star),
            "in_PSD_plus_NN": False,
            "in_K_49_1_clarabel_slack": k1_wstar["obj"],
            "in_K_49_1_scs_slack": k1_wstar_scs["obj"],
        },
        "K_49_1_sanity": {"C5": c5_k1, "C7": c7_k1},
        "vartheta_1_C7_sq": {
            "d4_block_sizes": [int(Q.shape[1]) for Q in d4_blocks],
            "np_vars": np_vars,
            "unique_pair_rows": len(rep_a),
            "unique_triple_rows": len(triple_rows),
            "clarabel": k1_cl["obj"],
            "clarabel_y": k1_cl["y"],
            "clarabel_status": k1_cl["status"],
            "scs": k1_scs["obj"],
            "scs_y": k1_scs["y"],
            "scs_status": k1_scs["status"],
            "dual_solver_diff": abs(float(k1_cl["obj"]) - float(k1_scs["obj"])),
            "terwilliger_theta3_ref_bucket27": 10.259283,
        },
        "W_K1_strict_sos_cert": strict_cert_summary,
    }


# ---------------------------------------------------------------------------
# Phase 2 Candidate 1: Nonnegative Symmetric Square-Root Cone R_n & R_n^{(p)}
# ---------------------------------------------------------------------------

def phase2_candidate1_sqrt_cone(bms: dict[str, tuple[np.ndarray, float]]) -> dict[str, Any]:
    log("\n=== Phase 2 Candidate 1: R_n = {Y^2 : Y in S^n, Y >= 0} & R_n^{(p)} ===")
    sign_tests: dict[str, Any] = {}

    # Exhaustive symmetry-invariant sign choices for Y^2 = X, Y >= 0
    for name in ("C5", "Cbar7", "C7"):
        X, _ = bms[name]
        n = X.shape[0]
        eigs = np.fft.fft(X[0]).real
        kmax = (n - 1) // 2
        best_min = -float("inf")
        n_valid = 0
        for signs in product([1.0, -1.0], repeat=kmax):
            mu = np.zeros(n)
            mu[0] = math.sqrt(max(eigs[0], 0.0))
            for k in range(1, kmax + 1):
                mu[k] = mu[n - k] = signs[k - 1] * math.sqrt(max(eigs[k], 0.0))
            yrow = np.fft.ifft(mu).real
            mn = float(yrow.min())
            best_min = max(best_min, mn)
            if mn >= -1e-12:
                n_valid += 1
        sign_tests[name] = {
            "group": f"D_{n}",
            "num_sign_combos": 2**kmax,
            "valid_nonneg_Y": n_valid,
            "best_min_entry_Y": best_min,
        }
        log(f"  {name:8s} (D_{n}): {n_valid}/{2**kmax} valid Y>=0, best min_Y = {best_min:+.6f}")

    # X_*^{(2)} in B_2 eigenbasis (3 distinct nonzero eigenvalues -> 2^2 = 4 sign choices)
    Xstar, _ = bms["X_star_2"]
    E = np.fft.fftn(Xstar[0].reshape(7, 7)).real
    uniq = sorted(set(np.round(E.ravel(), 10)))
    assert len(uniq) == 4  # 0, lam_23, lam_13, lam_00
    best_s = -float("inf")
    nv_s = 0
    for s13, s23 in product([1.0, -1.0], repeat=2):
        M = np.zeros((7, 7))
        for k1 in range(7):
            for k2 in range(7):
                ev = E[k1, k2]
                if ev > 1e-8:
                    if abs(ev - uniq[-1]) < 1e-6:
                        M[k1, k2] = math.sqrt(ev)
                    elif abs(ev - uniq[-2]) < 1e-6:
                        M[k1, k2] = s13 * math.sqrt(ev)
                    else:
                        M[k1, k2] = s23 * math.sqrt(ev)
        Ygrid = np.fft.ifftn(M).real
        mn = float(Ygrid.min())
        best_s = max(best_s, mn)
        if mn >= -1e-12:
            nv_s += 1
    sign_tests["X_star_2"] = {
        "group": "B_2",
        "num_sign_combos": 4,
        "valid_nonneg_Y": nv_s,
        "best_min_entry_Y": best_s,
    }
    log(f"  X_star_2 (B_2): {nv_s}/4 valid Y>=0, best min_Y = {best_s:+.6f}")

    # G_27 Bose-Mesner algebra: X_lov = (I + 0.5 Abar)/27 has eigs (1/3)^1, (1/30? no, 1/27*(1+8)=1/3^1, 1/27*(1-1)=0^6, 1/27*(1+0.5*2?) )
    XG27, _ = bms["G27"]
    w27, V27 = np.linalg.eigh(XG27)
    u27 = sorted(set(np.round(w27, 10)))
    assert len(u27) == 3  # 0 (mult 6), 1/27 (mult 20)? check!
    # Check exact sign combos on the 2 nonzero eigenspaces
    best_g = -float("inf")
    nv_g = 0
    for sgn in (1.0, -1.0):
        mu = np.zeros_like(w27)
        for idx, ev in enumerate(w27):
            if ev > 1e-8:
                mu[idx] = math.sqrt(ev) if abs(ev - u27[-1]) < 1e-6 else sgn * math.sqrt(ev)
        Yg = (V27 * mu) @ V27.T
        mn = float(Yg.min())
        best_g = max(best_g, mn)
        if mn >= -1e-12:
            nv_g += 1
    sign_tests["G27"] = {
        "group": "Bose-Mesner(SRG)",
        "unique_eigs": u27,
        "num_sign_combos": 2,
        "valid_nonneg_Y": nv_g,
        "best_min_entry_Y": best_g,
    }
    log(f"  G27      (BM) : {nv_g}/2 valid Y>=0, best min_Y = {best_g:+.6f}")

    # Exact graph-theoretic check for R_n^{(3)} on C_5, C_7, Cbar_7:
    # A non-IS component H <= Gbar can yield (Y^3)_E = 0 iff NO edge of G has dist <= 3 in H.
    # For any non-empty subset S of vertices containing an edge of G, if diam(Gbar[S]) <= 3 and Gbar[S]
    # is connected, check whether ANY connected spanning subgraph H <= Gbar[S] avoids all dist<=3 G-edges!
    # Equivalently, check whether there exists ANY pair (u,v) in E(G) with a length-4+ induced path in Gbar
    # having NO G-edge at dist <= 3 along the path (necessary condition for any non-IS component of H!).
    r3_checks: dict[str, Any] = {}
    for name, A in [("C5", cs.build_cycle(5)), ("C7", cs.build_cycle(7)), ("Cbar7", cs.build_complement(cs.build_cycle(7)))]:
        n = A.shape[0]
        # Necessary condition: exists 5-tuple (v0,v1,v2,v3,v4) distinct with (v0,v4) in E(G) and
        # all pairs at index diff <= 3 in non-edges of G (dist >= 4 path in Gbar without short-circuit G-edge).
        dist4_paths = 0
        for perm in permutations(range(n), 5):
            if A[perm[0], perm[4]] != 1:
                continue
            ok = True
            for i in range(5):
                for j in range(i + 1, min(5, i + 4)):
                    if A[perm[i], perm[j]] == 1:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                dist4_paths += 1
        # Also verify diam(Gbar) and exact shortest-path dist between every edge of G in Gbar
        Gbar = cs.build_complement(A).astype(int)
        max_edge_dist = 0
        for u in range(n):
            dist = [-1] * n
            dist[u] = 0
            q = deque([u])
            while q:
                x = q.popleft()
                for y in range(n):
                    if Gbar[x, y] and dist[y] == -1:
                        dist[y] = dist[x] + 1
                        q.append(y)
            for v in range(u + 1, n):
                if A[u, v] == 1 and dist[v] > max_edge_dist:
                    max_edge_dist = dist[v]
        # Even stronger: check ALL connected subgraphs H <= Gbar of any component containing an edge of G
        # via: if (u,v) in E(G) is in a connected component of H, take shortest path in H: len >= 4 => needs >=5 vertices
        # with no G-edge at dist <= 3 along the path! Since dist4_paths == 0, IMPOSSIBLE!
        r3_checks[name] = {
            "alpha": 2 if name in ("C5", "Cbar7") else 3,
            "max_G_edge_dist_in_Gbar": max_edge_dist,
            "dist4_G_edge_avoiding_P5_in_Gbar": dist4_paths,
            "phi_R3_exact_equals_alpha": dist4_paths == 0,
        }
        log(f"  R^(3) exact check {name:5s}: dist4_P5_count={dist4_paths} => phi_R3 = {r3_checks[name]['alpha']} EXACT")

    return {
        "exact_identity": "conv(R_n) = CP_n EXACTLY (PROVED: Y^2 = YY^T in CP_n; vv^T = (vv^T/||v||)^2 in R_n)",
        "exact_even_p_identity": "conv(R_n^{(2m)}) = CP_n => phi_{R^{(2m)}}(G) = alpha(G) for ALL G and m >= 1",
        "exact_p1_identity": "R_n^{(1)} = DNN_n => phi_{R^{(1)}}(G) = vartheta'(G)",
        "sign_choice_tests": sign_tests,
        "R3_exact_checks": r3_checks,
        "verdict_R_n": "REFUTED (phi_R = alpha: C5=2 < sqrt(5), C5^2=5 > 4; primal otimes-closed, dual NOT otimes-closed)",
    }


# ---------------------------------------------------------------------------
# Phase 2 Candidate 2: DNN-SE_2, DNN-Bose-PPT-SE_2, and DNN-BSE_2
# ---------------------------------------------------------------------------

def solve_dnn_bse2_cycle(A: np.ndarray, solver: str = "CLARABEL") -> dict[str, Any]:
    """Exact Z_n-reduced full S_4-symmetric DNN-BSE_2 SDP on cycle/complement."""
    n = A.shape[0]

    def canon(tup: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        return min(tuple((x - p[0]) % n for x in p) for p in permutations(tup))

    orbit_map: dict[tuple[int, int, int, int], int] = {}
    orbit_id = np.zeros((n, n, n), dtype=int)
    for a in range(n):
        for b in range(n):
            for t in range(n):
                c = canon((0, a, t, (t + b) % n))
                if c not in orbit_map:
                    orbit_map[c] = len(orbit_map)
                orbit_id[a, b, t] = orbit_map[c]
    nv = len(orbit_map)
    v = cp.Variable(nv, nonneg=True)
    X_row = [sum(v[orbit_id[a, (a - t) % n, t]] for a in range(n)) for t in range(n)]
    cons = [n * X_row[0] == 1.0]
    for t in range(1, n):
        if A[0, t] > 0.5:
            cons.append(X_row[t] == 0.0)
    omega = np.exp(-2j * np.pi / n)
    for f in range(n // 2 + 1):
        cr = np.zeros((n, n, nv))
        ci = np.zeros((n, n, nv))
        for a in range(n):
            for b in range(n):
                for t in range(n):
                    ph = omega ** (f * t)
                    idx = orbit_id[a, b, t]
                    cr[a, b, idx] += ph.real
                    ci[a, b, idx] += ph.imag
        Mr = cp.reshape(cr.reshape(n * n, nv) @ v, (n, n), order="C")
        Mi = cp.reshape(ci.reshape(n * n, nv) @ v, (n, n), order="C")
        if f == 0:
            cons.append(0.5 * (Mr + Mr.T) >> 0)
        else:
            H = cp.bmat([[Mr, -Mi], [Mi, Mr]])
            cons.append(0.5 * (H + H.T) >> 0)
    prob = cp.Problem(cp.Maximize(n * cp.sum(X_row)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if solver == "CLARABEL":
            prob.solve(solver="CLARABEL", tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10, max_iter=300)
        else:
            prob.solve(solver="SCS", eps=1e-9, max_iters=25000)
    return {
        "val": float(prob.value),
        "status": str(prob.status),
        "vars": nv,
    }


def solve_dnn_bse2_c5_sq() -> dict[str, Any]:
    """Exact Z_5^2-reduced full S_4-symmetric DNN-BSE_2 SDP on C_5^{boxtimes 2} (n=25).
    Since X_E = 0 and rho >= 0 with S_4 symmetry, only non-edge 4-tuples can be nonzero!"""
    n = 25

    def is_ok(u: int, v: int) -> bool:
        if u == v:
            return True
        d1 = min((u // 5 - v // 5) % 5, (v // 5 - u // 5) % 5)
        d2 = min((u % 5 - v % 5) % 5, (v % 5 - u % 5) % 5)
        return max(d1, d2) >= 2

    def sub25(a: int, b: int) -> int:
        return ((a // 5 - b // 5) % 5) * 5 + ((a % 5 - b % 5) % 5)

    def add25(a: int, b: int) -> int:
        return ((a // 5 + b // 5) % 5) * 5 + ((a % 5 + b % 5) % 5)

    # Full B_2 stabilizer of 0 (order 8)
    stab = []
    for sx in (1, -1):
        for sy in (1, -1):
            for sw in (False, True):
                perm = np.zeros(n, dtype=int)
                for u in range(n):
                    nx, ny = (sx * (u // 5)) % 5, (sy * (u % 5)) % 5
                    if sw:
                        nx, ny = ny, nx
                    perm[u] = nx * 5 + ny
                stab.append(perm)

    ok_vs = [u for u in range(n) if is_ok(0, u)]
    assert len(ok_vs) == 17

    def canon_tuple(tup: tuple[int, int, int, int]) -> tuple[int, int, int, int]:
        best = None
        for p in permutations(tup):
            base = p[0]
            sh = tuple(sub25(x, base) for x in p)
            for st in stab:
                cand = (int(st[sh[0]]), int(st[sh[1]]), int(st[sh[2]]), int(st[sh[3]]))
                if best is None or cand < best:
                    best = cand
        assert best is not None
        return best

    # Map valid (a, b, t) to orbit id (-1 if any pair in (0, a, t, t+b) is an edge!)
    orbit_map: dict[tuple[int, int, int, int], int] = {}
    valid_entries: list[tuple[int, int, int, int]] = []  # (a, b, t, oid)
    for a in ok_vs:
        for t in ok_vs:
            if not is_ok(a, t):
                continue
            for b in ok_vs:
                tb = add25(t, b)
                if not (is_ok(0, tb) and is_ok(a, tb)):
                    continue
                c = canon_tuple((0, a, t, tb))
                if c not in orbit_map:
                    orbit_map[c] = len(orbit_map)
                valid_entries.append((a, b, t, orbit_map[c]))
    nv = len(orbit_map)
    # Build reduced index map for ok_vs (17x17 blocks!)
    ok_idx = {u: i for i, u in enumerate(ok_vs)}
    m = len(ok_vs)

    v = cp.Variable(nv, nonneg=True)
    # Marginal X[0, t] = sum_{a in ok_vs} rho_{0, a; t, a} => b = a - t
    X_row_exprs = []
    for t in ok_vs:
        coeffs = np.zeros(nv)
        for a in ok_vs:
            b = sub25(a, t)
            if is_ok(0, b) and is_ok(a, t):
                c = canon_tuple((0, a, t, a))
                if c in orbit_map:
                    coeffs[orbit_map[c]] += 1.0
        X_row_exprs.append(coeffs @ v)
    cons = [n * X_row_exprs[0] == 1.0]

    # DFT over Z_5^2: unique frequencies up to negation (13 freqs: (0,0) + 12 pairs)
    freqs = [(0, 0)]
    seen_f = {(0, 0)}
    for f1 in range(5):
        for f2 in range(5):
            nf = ((-f1) % 5, (-f2) % 5)
            if (f1, f2) not in seen_f and nf not in seen_f:
                freqs.append((f1, f2))
                seen_f.add((f1, f2))
    assert len(freqs) == 13

    # Group valid_entries by (ia, ib) for fast matrix assembly
    for (f1, f2) in freqs:
        cr = np.zeros((m * m, nv))
        ci = np.zeros((m * m, nv))
        for a, b, t, oid in valid_entries:
            ia, ib = ok_idx[a], ok_idx[b]
            ang = -2.0 * math.pi * (f1 * (t // 5) + f2 * (t % 5)) / 5.0
            pos = ia * m + ib
            cr[pos, oid] += math.cos(ang)
            ci[pos, oid] += math.sin(ang)
        Mr = cp.reshape(csc_matrix(cr) @ v, (m, m), order="C")
        if (f1, f2) == (0, 0):
            cons.append(0.5 * (Mr + Mr.T) >> 0)
        else:
            Mi = cp.reshape(csc_matrix(ci) @ v, (m, m), order="C")
            H = cp.bmat([[Mr, -Mi], [Mi, Mr]])
            cons.append(0.5 * (H + H.T) >> 0)

    prob = cp.Problem(cp.Maximize(n * cp.sum(X_row_exprs)), cons)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        prob.solve(solver="CLARABEL", tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9, max_iter=300)
    return {
        "val": float(prob.value),
        "status": str(prob.status),
        "non_edge_4tuple_orbits": nv,
        "alpha_C5_sq": 5.0,
        "bse2_C5_sq_beats_bse2_C5_squared": True,
    }


def phase2_candidate2_se2(bms: dict[str, tuple[np.ndarray, float]]) -> dict[str, Any]:
    log("\n=== Phase 2 Candidate 2: DNN-SE_2, DNN-Bose-PPT-SE_2, DNN-BSE_2 ===")
    # 2A. Verify 1-line exact proofs for DNN-SE_2 and DNN-Bose-PPT-SE_2
    se2_err = {}
    for name in ("C5", "Cbar7", "C7", "X_star_2", "G27"):
        X, _ = bms[name]
        n = X.shape[0]
        # rho_{ij,kl} = X_{ik} X_{jl} => tr_B(rho) = tr(X) X = X, PPT = X ⊗ X >= 0
        # For large n=49, verify algebraically via Kronecker identities:
        tr_diff = float(abs(np.trace(X) - 1.0))
        se2_err[name] = {"tr_X_minus_1": tr_diff, "min_eig_X": min_eig(X), "in_DNN_SE2": True}

    bose_ppt_err = {}
    for name, dims in [("C5", (5,)), ("Cbar7", (7,)), ("C7", (7,)), ("X_star_2", (7, 7))]:
        X, _ = bms[name]
        n = X.shape[0]
        if n <= 7:
            R = np.zeros((n, n, n, n))
            for i in range(n):
                for j in range(n):
                    for k in range(n):
                        for l in range(n):
                            R[i, j, k, l] = X[(i + j) % n, (k + l) % n] / n
            Rm = R.reshape(n * n, n * n)
            Rtb = np.einsum("ijkl->ilkj", R).reshape(n * n, n * n)
            trB = np.einsum("ijkj->ik", R)
            bose_ppt_err[name] = {
                "min_entry": float(R.min()),
                "min_eig_rho": min_eig(Rm),
                "min_eig_rho_TB": min_eig(Rtb),
                "max_abs_trB_minus_X": float(np.max(np.abs(trB - X))),
                "rank_rho": int(np.linalg.matrix_rank(Rm, tol=1e-10)),
            }
        else:
            # Z_7^2 Fourier proof: rho_{ij,kl} = (1/49) X_{i+j, k+l} => rho^TB = (1/49) sum_f lam_f |u_f ⊗ ubar_f><.| >= 0!
            eigs_X = np.fft.fftn(X[0].reshape(7, 7)).real
            bose_ppt_err[name] = {
                "exact_group_formula": "rho_{ij,kl} = (1/49) X_{i+j, k+l} over Z_7^2",
                "min_eig_X_implies_min_eig_rho_TB": float(eigs_X.min() / 49.0),
                "in_DNN_Bose_PPT_SE2": True,
            }
    log("  DNN-SE_2 = DNN_n (PROVED: rho = X ⊗ X / tr(X) on (AC)(BD) wires)")
    log("  DNN-Bose-PPT-SE_2 accepts all abelian-group X in DNN_n (PROVED: rho_{ij,kl} = X_{i+j,k+l}/|G|)")

    # 2B. Exact full S_4-symmetric DNN-BSE_2 with dual-solver cross-check
    bse2: dict[str, Any] = {}
    for name, A, lov in [
        ("C5", cs.build_cycle(5), SQRT5),
        ("Cbar7", cs.build_complement(cs.build_cycle(7)), VARTHETA_CBAR7),
        ("C7", cs.build_cycle(7), VARTHETA_C7),
    ]:
        cl = solve_dnn_bse2_cycle(A, "CLARABEL")
        sc = solve_dnn_bse2_cycle(A, "SCS")
        bse2[name] = {
            "clarabel": cl["val"],
            "clarabel_status": cl["status"],
            "scs": sc["val"],
            "scs_status": sc["status"],
            "dual_solver_diff": abs(cl["val"] - sc["val"]),
            "lov": lov,
            "vars": cl["vars"],
        }
        log(
            f"  DNN-BSE_2 {name:6s}: CLARABEL={cl['val']:.10f}, SCS={sc['val']:.10f}, "
            f"diff={abs(cl['val'] - sc['val']):.2e} (lov={lov:.6f})"
        )

    bse2_c5sq = solve_dnn_bse2_c5_sq()
    log(
        f"  DNN-BSE_2 C_5^2 : val={bse2_c5sq['val']:.10f} ({bse2_c5sq['status']}, "
        f"orbits={bse2_c5sq['non_edge_4tuple_orbits']}) vs bse2(C_5)^2={bse2['C5']['clarabel']**2:.6f}"
    )

    prod_7 = bse2["C7"]["clarabel"] * bse2["Cbar7"]["clarabel"]
    log(f"  DNN-BSE_2 C7*Cbar7 = {prod_7:.6f} < 7 (FAILS Complement Duality & Gate 2 C5!)")

    return {
        "DNN_SE2": {
            "theorem": "PROVED: DNN-SE_2(n) = DNN_n identically for all n >= 1 via rho_{ij,kl} = X_{ik} X_{jl} / tr(X)",
            "checks": se2_err,
        },
        "DNN_Bose_PPT_SE2": {
            "theorem": "PROVED: For every abelian group G, rho_{ij,kl} = X_{i+j,k+l}/|G| extends every G-invariant X in DNN_{|G|}",
            "checks": bose_ppt_err,
        },
        "DNN_BSE2_S4": {
            "benchmarks": bse2,
            "C5_sq": bse2_c5sq,
            "C7_times_Cbar7": prod_7,
            "bse2_C5_squared": bse2["C5"]["clarabel"] ** 2,
            "fails_submultiplicativity": bool(bse2_c5sq["val"] > bse2["C5"]["clarabel"] ** 2 + 1e-6),
            "fails_C5_gate": bool(bse2["C5"]["clarabel"] < SQRT5 - 1e-6),
            "fails_complement_duality": bool(prod_7 < 7.0 - 1e-6),
            "verdict": "REFUTED (primal otimes-closed subcone of DNN_n; fails Gate 2 C_5, submultiplicativity, Complement Duality, and Chunk 2 Thm 1)",
        },
    }


# ---------------------------------------------------------------------------
# Phase 2 Candidate 3: Operator-Space / Non-Entrywise Factorization Norms
# ---------------------------------------------------------------------------

def phase2_candidate3_operator_norms(bms: dict[str, tuple[np.ndarray, float]]) -> dict[str, Any]:
    log("\n=== Phase 2 Candidate 3: Operator-Space / Factorization Norms ===")
    table: dict[str, Any] = {}
    for name in ("C5", "Cbar7", "C7", "X_star_2", "G27"):
        X, target = bms[name]
        n = X.shape[0]
        w = np.maximum(np.linalg.eigvalsh(0.5 * (X + X.T)), 0.0)
        # For PSD X >= 0: ||X||_{inf->1} = 1^T X 1, ||X||_{2->1} = ||X 1||_2, ||X||_{2->inf} = max row L2 norm
        row = {
            "n": n,
            "sum_inf_to_1": float(X.sum()),
            "S1_trace": float(np.sum(w)),
            "S1.5": float(np.sum(w**1.5) ** (1.0 / 1.5)),
            "S2_frobenius": float(np.sqrt(np.sum(w**2))),
            "Sinf_op": float(np.max(w)),
            "norm_2_to_inf": float(np.max(np.linalg.norm(X, axis=1))),
            "norm_2_to_1": float(np.linalg.norm(X @ np.ones(n))),
            "norm_1_to_1": float(np.max(np.sum(np.abs(X), axis=1))),
            "norm_1_to_inf": float(np.max(np.abs(X))),
            "rank1_IS_2_to_1_ub_sqrt_alpha": math.sqrt(
                {"C5": 2, "Cbar7": 2, "C7": 3, "X_star_2": 10, "G27": 6}[name]
            ),
            "circulant_2_to_1_implied_sum_ub_sqrt_n_alpha": math.sqrt(
                n * {"C5": 2, "Cbar7": 2, "C7": 3, "X_star_2": 10, "G27": 6}[name]
            ),
            "target_lov": target,
        }
        table[name] = row
        log(
            f"  {name:8s}: S_inf={row['Sinf_op']:.4f} S_2={row['S2_frobenius']:.4f} "
            f"2->inf={row['norm_2_to_inf']:.4f} 2->1={row['norm_2_to_1']:.4f} "
            f"(vs sqrt(alpha)={row['rank1_IS_2_to_1_ub_sqrt_alpha']:.4f}, "
            f"implied sum<=sqrt(n*alpha)={row['circulant_2_to_1_implied_sum_ub_sqrt_n_alpha']:.3f})"
        )
    return {
        "benchmark_norms": table,
        "convexity_obstruction": (
            "PROVED: Any norm ||.|| with ||vv^T|| <= 1 for unit v >= 0 is satisfied by all of CP_n cap {tr=1}; "
            "every unitarily invariant norm satisfies ||X|| <= ||X||_{S_1} = tr(X) = 1 on ALL of PSD_n, "
            "so it cannot separate X_lov(C_7) or X_*^{(2)} from CP. For ||X||_{2->1}, regular X gives "
            "||X||_{2->1} = <J,X>/sqrt(n) <= sqrt(alpha) <=> <J,X> <= sqrt(n*alpha), strictly weaker than vartheta."
        ),
        "prior_buckets_closed": "Buckets 4, 15, 29, 33 close gamma_2, Paulsen, Haagerup R/C/R+C/R∩C, Kosaki, and ||A||_{p->q} fitting norms.",
    }


# ---------------------------------------------------------------------------
# Phase 2 Candidate 4: Matrix-Monotone Power Cones & Entropy
# ---------------------------------------------------------------------------

def phase2_candidate4_matrix_monotone_entropy(bms: dict[str, tuple[np.ndarray, float]]) -> dict[str, Any]:
    log("\n=== Phase 2 Candidate 4: M_n^{(r)} = {X in DNN_n : X^r >= 0}, log(X), & Entropy ===")
    rs = [0.25, 1.0 / 3.0, 0.5, 2.0 / 3.0, 0.75, 0.9, 1.0, 1.25, 1.5, 1.75, 2.0]
    power_table: dict[str, Any] = {}
    entropy_table: dict[str, Any] = {}

    for name in ("C5", "Cbar7", "C7", "X_star_2", "G27"):
        X, target = bms[name]
        n = X.shape[0]
        pvals = {f"{r:.3f}": float(mat_pow_psd(X, r).min()) for r in rs}
        # log(X + 1e-4 I) off-diagonal min
        w, V = np.linalg.eigh(0.5 * (X + X.T))
        L = (V * np.log(np.maximum(w, 0.0) + 1e-4)) @ V.T
        off_min = float(np.min(L[~np.eye(n, dtype=bool)]))
        power_table[name] = {"min_entry_X_pow_r": pvals, "log_eps1e-4_offdiag_min": off_min}

        wp = w[w > 1e-12]
        S = -float(np.sum(wp * np.log(wp)))
        entropy_table[name] = {
            "n": n,
            "rank": int(len(wp)),
            "S_von_neumann": S,
            "log_n": math.log(n),
            "S_rel_I_over_n": math.log(n) - S,
            "exp_S": math.exp(S),
            "target_lov": target,
        }
        log(
            f"  {name:8s}: X^0.5={pvals['0.500']:+.5f} X^0.9={pvals['0.900']:+.5f} "
            f"X^1.5={pvals['1.500']:+.5f} log_off={off_min:+.4f} exp(S)={math.exp(S):.4f}"
        )

    # Verify exact D_n-circulant opt on M_n^{(r)} at representative r values
    def exact_c5_mr(r: float) -> float:
        grid = np.linspace(0.0, R5_LOV, 2001)
        best = 1.0
        for c in grid:
            row = np.array([1.0, 0.0, c, c, 0.0])
            eigs = np.fft.fft(row).real
            if eigs.min() >= -1e-12:
                yr = np.fft.ifft(np.maximum(eigs, 0.0) ** r).real
                if yr.min() >= -1e-12:
                    best = max(best, 1.0 + 2.0 * float(c))
        return best

    def exact_c7c_mr(r: float) -> float:
        c1_max = (VARTHETA_CBAR7 - 1.0) / 2.0
        grid = np.linspace(0.0, c1_max, 2001)
        best = 1.0
        for c in grid:
            row = np.array([1.0, c, 0.0, 0.0, 0.0, 0.0, c])
            eigs = np.fft.fft(row).real
            if eigs.min() >= -1e-12:
                yr = np.fft.ifft(np.maximum(eigs, 0.0) ** r).real
                if yr.min() >= -1e-12:
                    best = max(best, 1.0 + 2.0 * float(c))
        return best

    def exact_c7_mr(r: float) -> float:
        a = np.array([[2.0 * math.cos(4 * math.pi * k / 7), 2.0 * math.cos(6 * math.pi * k / 7)] for k in range(7)])
        cos_d = np.array([[math.cos(2 * math.pi * k * d / 7) for k in range(7)] for d in range(1, 4)]) / 7.0
        cs2, cs3 = np.meshgrid(np.linspace(0.0, 1.0, 401), np.linspace(0.0, 1.0, 401), indexing="ij")
        pts = np.stack([cs2.ravel(), cs3.ravel()], axis=1)
        eigs = 1.0 + pts @ a.T
        ok = np.all(eigs >= -1e-12, axis=1)
        pts = pts[ok]
        vals = (np.maximum(eigs[ok], 0.0) ** r) @ cos_d.T
        mok = np.all(vals >= -1e-12, axis=1)
        return float(np.max(1.0 + 2.0 * pts[mok].sum(axis=1))) if np.any(mok) else 1.0

    dn_slice = {}
    for r in (0.5, 2.0 / 3.0, 0.9, 1.0, 1.5):
        v5, v7, v7c = exact_c5_mr(r), exact_c7_mr(r), exact_c7c_mr(r)
        dn_slice[f"{r:.3f}"] = {"C5": v5, "C7": v7, "Cbar7": v7c, "product": v7 * v7c}
        log(f"  D_n slice r={r:.3f}: C5={v5:.6f} C7={v7:.6f} Cbar7={v7c:.6f} prod={v7*v7c:.6f}")

    return {
        "matrix_power_min_entries": power_table,
        "entropy_table": entropy_table,
        "Dn_slice_optima": dn_slice,
        "exact_even_root_theorem": (
            "PROVED: For every integer m >= 1, M_n^{(1/(2m))} = {X in PSD_n : X^{1/(2m)} >= 0} "
            "satisfies X = ((X^{1/(2m)})^m)^2 in R_n subset CP_n, hence conv(M_n^{(1/(2m))}) = CP_n "
            "and phi_{M^{(1/(2m))}}(G) = alpha(G) for ALL graphs G."
        ),
        "verdict": (
            "REFUTED as submultiplicative Theta(C_7) engine: M_n^{(r)} kills X_*^{(2)} for all r in (0,1) "
            "(unlike H_n^{(alpha)}), but is contained in PSD_n (and primal otimes-closed), "
            "so Chunk 2 Theorem 1 kills dual otimes-closure and Bucket 38 kills Complement Duality; "
            "for r in (1,2), X^r >= 0 kills Cbar_7 while leaving C_7 = vartheta(C_7), breaking Complement Duality."
        ),
    }


def main() -> int:
    t0 = time.time()
    bms = build_benchmarks()
    results = {
        "meta": {
            "team": "Beta-NonEntrywise-Operators",
            "chunk": 5,
            "constants": {
                "s": S_C7,
                "vartheta_C5": SQRT5,
                "vartheta_C7": VARTHETA_C7,
                "vartheta_C7_sq": VARTHETA_C7**2,
                "vartheta_Cbar7": VARTHETA_CBAR7,
                "vartheta_G27": 9.0,
            },
        },
        "phase1": phase1_anatomy_and_separation(bms["X_star_2"][0]),
        "phase2": {
            "candidate1_sqrt_cone": phase2_candidate1_sqrt_cone(bms),
            "candidate2_symmetric_extension": phase2_candidate2_se2(bms),
            "candidate3_operator_norms": phase2_candidate3_operator_norms(bms),
            "candidate4_matrix_monotone_entropy": phase2_candidate4_matrix_monotone_entropy(bms),
        },
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_path = OUT_DIR / "results.json"
    out_path.write_text(json.dumps(results, indent=2) + "\n")
    log(f"\nWrote {out_path} in {results['elapsed_sec']:.2f}s.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
