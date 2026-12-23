#!/usr/bin/env python3
"""Move 5 Part 2: Cycle24A hetGao/Vec4 cocycle ceiling and H x Hbar x C_7 transfer JSR.

All computations run single-threaded, sequentially, with small graphs (<= 343 verts).
"""

from __future__ import annotations

import itertools
import json
import math
import time
import warnings
from pathlib import Path

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[2]
LR1P4_PATH = (
    REPO_ROOT
    / "research/08_open_exploration/2026-12-19_meshulam-scaling-and-c24a-d700"
    / "checks/bridge_out/lr1p4_final_summary.json"
)
OUT_PATH = HERE / "part2_results.json"

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C24A_RECORD = 3.258840754748926697751510405924

LETTERS7 = ("B", "N", "A", "D", "O", "H", "V")
IDX7 = {ch: i for i, ch in enumerate(LETTERS7)}
SIGMA6_IDX = (0, 1, 2, 3, 5, 6)
SIGMA7_PERM = (0, 1, 3, 2, 4, 6, 5)
SIGMA6_PERM = (0, 1, 3, 2, 5, 4)

SEP_PAIRS = (
    ("B", "O"), ("B", "H"), ("B", "V"),
    ("N", "A"), ("N", "D"), ("N", "O"), ("N", "H"), ("N", "V"),
    ("A", "D"), ("A", "H"), ("D", "V"),
)
SEP7 = np.zeros((7, 7), dtype=bool)
for _a, _b in SEP_PAIRS:
    i, j = IDX7[_a], IDX7[_b]
    SEP7[i, j] = True
    SEP7[j, i] = True
H7_ADJ = (~SEP7) & (~np.eye(7, dtype=bool))
H6_ADJ = H7_ADJ[np.ix_(SIGMA6_IDX, SIGMA6_IDX)]

R5_INT = (359, 322, 19, 26, 8, 8, 8)
R10A_TARGET = (129601, 105709, 16744, 12236, 5152, 5152, 5152)

S3B_DICT = {
    "B": (
        "BBB", "BHA", "NAV", "NDH", "NVD", "ABH", "AHN", "AHD", "DBV",
        "DVN", "DVD", "HND", "HDN", "HDD", "VNA", "VAB", "VDA",
    ),
    "N": ("BVD", "NNN", "NVA", "ANH", "ADH", "AHN", "DNV", "DDH", "DHN", "HVD"),
    "A": ("NBA", "NAN", "ABB", "AAV", "AHA"),
    "D": ("NBD", "NDN", "DBB", "DAV", "DHA"),
    "O": (),
    "H": ("NNH", "NHN", "HNN", "HVV"),
    "V": ("NNV", "NVN", "VNN", "VVV"),
}
C2_LIST = ("BB", "NV", "AH", "DV", "HD", "VN", "VA")


def log_big_int(x: int) -> float:
    if x.bit_length() > 900:
        sh = x.bit_length() - 500
        return math.log(float(x >> sh)) + sh * math.log(2.0)
    return math.log(float(x))


def het_gao_int(L: tuple[int, ...], R: tuple[int, ...], J: int, Q: int) -> tuple[int, ...]:
    """Exact prop:hetgao with symmetric left input J_H = J_V = (Q, J - Q)."""
    J_in = J - Q
    LB, LN, LA, LD, LO, LH, LV = L
    RB, RN, RA, RD, RO, RH, RV = R
    QB = LB * RB + LH * RD + LV * RA + LD * RV + LA * RH
    QN = LN * RN + Q * (RD + RA)
    QA = LA * RN + J_in * RD
    QD = LD * RN + J_in * RA
    QO = LO * RN + LN * RO
    QH = LH * RN + LN * RV
    QV = LV * RN + LN * RH
    return (QB, QN, QA, QD, QO, QH, QV)


def s2a_int(L: tuple[int, ...], R: tuple[int, ...]) -> tuple[int, ...]:
    LB, LN, LA, LD, LO, LH, LV = L
    RB, RN, RA, RD, RO, RH, RV = R
    return (
        LB * RB + LH * RD + LV * RA + LD * RV + LA * RH,
        LN * RN + (LA + LD) * (RA + RD),
        LA * RN + LN * RD,
        LD * RN + LN * RA,
        LO * RN + LN * RO,
        LH * RN + LN * RV,
        LV * RN + LN * RH,
    )


def solve_weighted_lovasz(adj: np.ndarray, w_norm: np.ndarray) -> dict:
    n = adj.shape[0]
    sq = np.sqrt(np.maximum(w_norm, 0.0))
    W = np.outer(sq, sq)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i, j]]

    X = cp.Variable((n, n), symmetric=True)
    p_cons = [X >> 0, cp.trace(X) == 1.0]
    for i, j in edges:
        p_cons.append(X[i, j] == 0.0)
    p_prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), p_cons)

    t = cp.Variable()
    y = cp.Variable(len(edges))
    D = t * np.eye(n) - W
    for k, (i, j) in enumerate(edges):
        E = np.zeros((n, n))
        E[i, j] = 1.0
        E[j, i] = 1.0
        D = D + y[k] * E
    d_prob = cp.Problem(cp.Minimize(t), [D >> 0])

    with warnings.catch_warnings(record=True) as ws:
        warnings.simplefilter("always")
        p_prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
        d_prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-11, tol_gap_rel=1e-11, tol_feas=1e-11)
        n_warn = len(ws)
    p_val = float(p_prob.value)
    d_val = float(d_prob.value)
    D_val = 0.5 * (D.value + D.value.T)
    dual_min_eig = float(np.linalg.eigvalsh(D_val).min())
    gap = abs(d_val - p_val)
    assert gap < 1e-8 and dual_min_eig >= -1e-8
    return {"primal": p_val, "dual": d_val, "gap": gap, "dual_min_eig": dual_min_eig, "n_warn": n_warn}


def analyze_cycle24a_hetgao() -> dict:
    raw = json.loads(LR1P4_PATH.read_text())
    upstream = json.loads(raw["upstream_verify_stdout"])
    side = upstream["side"]

    shared_rows = []
    prev_J = None
    prev_Q = None
    for k in range(2, 10):
        J_k, Q_k = int(side[f"shared{k}"][0]), int(side[f"shared{k}"][1])
        d_k = 5 * k
        rJ = math.exp(log_big_int(J_k) / d_k)
        rQ = math.exp(log_big_int(Q_k) / d_k)
        q_frac = math.exp(log_big_int(Q_k) - log_big_int(J_k))
        row = {
            "k": k,
            "d": d_k,
            "J": str(J_k),
            "Q": str(Q_k),
            "J_rate": rJ,
            "Q_rate": rQ,
            "q_avoid_frac": q_frac,
            "step_J_ratio_root5": (J_k / prev_J) ** 0.2 if prev_J else None,
            "step_Q_ratio_root5": (Q_k / prev_Q) ** 0.2 if prev_Q else None,
        }
        shared_rows.append(row)
        prev_J, prev_Q = J_k, Q_k

    # Verify R10A = s2a(R5^sigma, R5)
    R5_sig = tuple(R5_INT[SIGMA7_PERM[i]] for i in range(7))
    R10A = s2a_int(R5_sig, R5_INT)
    assert R10A == R10A_TARGET, f"R10A mismatch: {R10A} != {R10A_TARGET}"

    # Build exact Cycle24A hetGao tower: R_10^c24 = R10A, then R_{5(k+1)} = hetGao(R_{5k}, R5, J_k, Q_k)
    tower = []
    cur = R10A
    d_cur = 10
    for k in range(2, 11):
        w_norm = np.array([float(x) / float(cur[0]) for x in cur], dtype=np.float64)
        log_w0 = log_big_int(cur[0])
        th7 = solve_weighted_lovasz(H7_ADJ, w_norm)
        th7_rate = math.exp((log_w0 + math.log(th7["primal"])) / d_cur)
        c2_val = sum(cur[IDX7[wd[0]]] * cur[IDX7[wd[1]]] for wd in C2_LIST)
        c2_rate = math.exp(log_big_int(c2_val) / (2 * d_cur))
        s3b_B = sum(cur[IDX7[wd[0]]] * cur[IDX7[wd[1]]] * cur[IDX7[wd[2]]] for wd in S3B_DICT["B"])
        s3b_rate = math.exp(log_big_int(s3b_B) / (3 * d_cur))
        tower.append({
            "d": d_cur,
            "weights": [str(x) for x in cur],
            "B_rate": math.exp(log_w0 / d_cur),
            "C2_rate": c2_rate,
            "S3b_B_rate": s3b_rate,
            "theta_w_H7_rate": th7_rate,
            "gap": th7["gap"],
        })
        if k <= 9:
            J_k, Q_k = int(side[f"shared{k}"][0]), int(side[f"shared{k}"][1])
            cur = het_gao_int(cur, R5_INT, J_k, Q_k)
            d_cur += 5

    # Exact Vec_4 convolution matrix eigenvalues for arbitrary b = (b0,b1,b2,b3)
    # C(b) has eigenvalues b0+b1+b2+b3, b1+b2, b2-b1, b1+b2+b3
    # Numerical asymptotic check of hetGao recurrence with R5 fixed up to d=500
    RB, RN, RA, RD, RO, RH, RV = [float(x) for x in R5_INT]
    T_R5 = np.array([
        [RB, 0,  RA, RD, 0,  RD, RA],
        [0,  RN, 0,  0,  0,  0,  0],
        [0,  0,  RN, 0,  0,  0,  0],
        [0,  0,  0,  RN, 0,  0,  0],
        [0,  RO, 0,  0,  RN, 0,  0],
        [0,  RV, 0,  0,  0,  RN, 0],
        [0,  RH, 0,  0,  0,  0,  RN],
    ], dtype=np.float64)
    # Wait: check row 0 of T_R5: Q_B = L_B*R_B + L_A*R_H + L_D*R_V + L_H*R_D + L_V*R_A
    T_R5[0, 2] = RH
    T_R5[0, 3] = RV
    T_R5[0, 5] = RD
    T_R5[0, 6] = RA
    hom_eigs = sorted([float(np.real(e)) for e in np.linalg.eigvals(T_R5)], reverse=True)
    # Double-check T_R5 matches het_gao_int(L, R5, 0, 0)
    L_test = (11, 13, 17, 19, 23, 29, 31)
    assert np.allclose(T_R5 @ np.array(L_test, dtype=np.float64), np.array(het_gao_int(L_test, R5_INT, 0, 0), dtype=np.float64))

    asym_tests = []
    for lam_J in (3.258665, 3.258841, 3.28, THETA_C7):
        q_fix = 0.36468  # shared9 avoiding fraction
        # Normalize step by lam_J^5 to prevent overflow
        lam5 = lam_J ** 5
        Tn = T_R5 / lam5
        f_vec = np.array([0.0, q_fix * (RD + RA), (1.0 - q_fix) * RD, (1.0 - q_fix) * RA, 0.0, 0.0, 0.0]) / lam5
        # Initial state at d=50 normalized by lam_J^50
        x = np.array([1.0, 0.5, 0.2, 0.2, 0.05, 0.05, 0.05], dtype=np.float64)
        d_sim = 50
        snaps = {}
        for _ in range(90):  # up to d=500
            x = Tn @ x + f_vec
            d_sim += 5
            if d_sim in (100, 200, 350, 500):
                snaps[str(d_sim)] = lam_J * (float(x[0]) ** (1.0 / d_sim))
        # Exact steady-state fixed point x* = (I - Tn)^{-1} f_vec (since rho(Tn) = 359/lam_J^5 < 1!)
        x_star = np.linalg.solve(np.eye(7) - Tn, f_vec)
        asym_tests.append({
            "lam_J": lam_J,
            "rho_T_over_lam5": float(359.0 / lam5),
            "x_star_B": float(x_star[0]),
            "effective_rate_by_d": snaps,
            "asymptotic_limit": lam_J,
        })

    # Verify Vec4 eigenvalue identity on a test vector
    b_t = (3.0, 5.0, 11.0, 17.0)
    C_b = np.array([
        [sum(b_t), b_t[0], b_t[0], b_t[0]],
        [0.0, b_t[2], b_t[1], 0.0],
        [0.0, b_t[1], b_t[2], 0.0],
        [0.0, b_t[3], b_t[3], b_t[1] + b_t[2] + b_t[3]],
    ])
    c_eigs = sorted([float(np.real(e)) for e in np.linalg.eigvals(C_b)])
    c_eigs_exact = sorted([sum(b_t), b_t[1] + b_t[2], b_t[2] - b_t[1], b_t[1] + b_t[2] + b_t[3]])
    assert np.allclose(c_eigs, c_eigs_exact)

    return {
        "shared2_to_shared9": shared_rows,
        "R10A_verified_exact": True,
        "hetgao_tower_d10_to_d50": tower,
        "T_R5_homogeneous_eigs": hom_eigs,
        "T_R5_max_eig_root5": 359.0 ** 0.2,
        "vec4_eigenvalues_verified": True,
        "asymptotic_hetgao_tests": asym_tests,
    }


def make_graph(name: str) -> tuple[np.ndarray, list[tuple[int, ...]]]:
    """Return (adj, automorphisms) for P4, C5, H6, C7."""
    if name == "P4":
        n = 4
        adj = np.zeros((n, n), dtype=bool)
        for u in range(n - 1):
            adj[u, u + 1] = adj[u + 1, u] = True
    elif name == "C5":
        n = 5
        adj = np.zeros((n, n), dtype=bool)
        for u in range(n):
            adj[u, (u + 1) % n] = adj[(u + 1) % n, u] = True
    elif name == "H6":
        n = 6
        adj = H6_ADJ.copy()
    elif name == "C7":
        n = 7
        adj = np.zeros((n, n), dtype=bool)
        for u in range(n):
            adj[u, (u + 1) % n] = adj[(u + 1) % n, u] = True
    else:
        raise ValueError(name)

    auts = []
    for p in itertools.permutations(range(n)):
        ok = True
        for i in range(n):
            for j in range(i + 1, n):
                if adj[i, j] != adj[p[i], p[j]]:
                    ok = False
                    break
            if not ok:
                break
        if ok:
            auts.append(p)
    return adj, auts


def maximal_cliques_bk(adj: np.ndarray) -> list[tuple[int, ...]]:
    n = adj.shape[0]
    nbrs = [set(np.flatnonzero(adj[i]).tolist()) for i in range(n)]
    out: list[tuple[int, ...]] = []

    def bk(R: set[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & nbrs[v]))
        for v in list(P - nbrs[u]):
            bk(R | {v}, P & nbrs[v], X & nbrs[v])
            P.remove(v)
            X.add(v)

    bk(set(), set(range(n)), set())
    return out


def strong_product_adj(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    na, nb = A.shape[0], B.shape[0]
    # Strong product closed adjacency: (I+A) kron (I+B) - I
    CA = A | np.eye(na, dtype=bool)
    CB = B | np.eye(nb, dtype=bool)
    C = np.kron(CA, CB)
    np.fill_diagonal(C, False)
    return C


def exact_alpha(adj: np.ndarray) -> int:
    n = adj.shape[0]
    cliques = maximal_cliques_bk(adj)
    rr, cc = [], []
    for k, cl in enumerate(cliques):
        for v in cl:
            rr.append(k)
            cc.append(v)
    A = csc_matrix((np.ones(len(rr)), (rr, cc)), shape=(len(cliques), n))
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(A, -np.inf, np.ones(len(cliques))),
        options={"presolve": True},
    )
    assert res.status == 0, f"alpha MILP failed: {res.status}"
    return int(round(-res.fun))


def spectral_radius(M: np.ndarray) -> float:
    return float(np.max(np.abs(np.linalg.eigvals(M))))


def verify_gh_is(adj_gh: np.ndarray, n: int, triples: list[tuple[int, int, int]]) -> None:
    idxs = [(u * n + v) * 7 + x for u, v, x in triples]
    assert len(idxs) == len(set(idxs)), "duplicate vertex in G_H IS"
    for i in range(len(idxs)):
        for j in range(i + 1, len(idxs)):
            assert not adj_gh[idxs[i], idxs[j]], f"G_H conflict: {triples[i]} vs {triples[j]}"


def solve_global_clique_polytope_jsr_ub(
    cliques_h: list[tuple[int, ...]],
    cliques_hbar: list[tuple[int, ...]],
    n: int,
    alpha_hc7: int,
    alpha_hbarc7: int,
    tol: float = 1e-8,
) -> dict:
    """Exact global dual LP proof of JSR <= gamma over ALL M in clique-product polytope P_LP(H).

    Constraints A m <= b (m_{v,u} at index v*n + u, all m >= 0):
      1) sum_{u in K, v in K'} m_{v,u} <= 3  for all K in cliques_h, K' in cliques_hbar
      2) sum_u m_{v,u} <= alpha(H ⊠ C7)     for all v
      3) sum_v m_{v,u} <= alpha(Hbar ⊠ C7)  for all u
    Dual certificate for given gamma:
      v in [1, 1e4]^n, y^{(r)} >= 0 (r=0..n-1) s.t.
      (A^T y^{(r)})_{r', u} >= v_u if r' == r else 0
      b^T y^{(r)} <= gamma * v_r.
    By weak LP duality, for EVERY M in P_LP(H), (M v)_r <= b^T y^{(r)} <= gamma * v_r.
    """
    cons_rows: list[list[tuple[int, float]]] = []
    b_list: list[float] = []
    for K in cliques_h:
        for Kp in cliques_hbar:
            cons_rows.append([(v * n + u, 1.0) for u in K for v in Kp])
            b_list.append(3.0)
    for v in range(n):
        cons_rows.append([(v * n + u, 1.0) for u in range(n)])
        b_list.append(float(alpha_hc7))
    for u in range(n):
        cons_rows.append([(v * n + u, 1.0) for v in range(n)])
        b_list.append(float(alpha_hbarc7))

    m_c = len(cons_rows)
    b = np.array(b_list, dtype=np.float64)
    n_vars = n + n * m_c  # [v (0..n-1), y^{(0)}, ..., y^{(n-1)}]

    # Build sparse A_lp x <= ub_lp
    # First: for each r, u, r':  v_u*delta_{r,r'} - sum_{k: (r',u) in cons_rows[k]} y^{(r)}_k <= 0
    # Only include pairs (r', u) when r' == r (since y >= 0 makes other pairs automatically >= 0!).
    entry_to_cons: list[list[int]] = [[] for _ in range(n * n)]
    for k, row in enumerate(cons_rows):
        for idx, _ in row:
            entry_to_cons[idx].append(k)

    rr, cc, vv = [], [], []
    ub_list = []
    r_cnt = 0
    for r in range(n):
        for u in range(n):
            rr.append(r_cnt)
            cc.append(u)
            vv.append(1.0)
            for k in entry_to_cons[r * n + u]:
                rr.append(r_cnt)
                cc.append(n + r * m_c + k)
                vv.append(-1.0)
            ub_list.append(0.0)
            r_cnt += 1

    # Template for gamma rows: b^T y^{(r)} - gamma * v_r <= 0
    base_rr, base_cc, base_vv = list(rr), list(cc), list(vv)
    base_ub = list(ub_list)
    gamma_row_start = r_cnt
    for r in range(n):
        for k in range(m_c):
            if b[k] != 0.0:
                base_rr.append(r_cnt)
                base_cc.append(n + r * m_c + k)
                base_vv.append(b[k])
        base_ub.append(0.0)
        r_cnt += 1

    lb = np.zeros(n_vars, dtype=np.float64)
    lb[:n] = 1.0
    ub_var = np.full(n_vars, np.inf, dtype=np.float64)
    ub_var[:n] = 1e4
    bounds = Bounds(lb, ub_var)
    c_obj = np.zeros(n_vars, dtype=np.float64)
    c_obj[:n] = 1.0

    def check_gamma(gamma: float) -> tuple[bool, np.ndarray | None, np.ndarray | None, float]:
        rr2 = list(base_rr)
        cc2 = list(base_cc)
        vv2 = list(base_vv)
        for r in range(n):
            rr2.append(gamma_row_start + r)
            cc2.append(r)
            vv2.append(-gamma)
        A_sp = csc_matrix((vv2, (rr2, cc2)), shape=(r_cnt, n_vars))
        res = milp(
            c=c_obj,
            integrality=np.zeros(n_vars, dtype=int),
            bounds=bounds,
            constraints=LinearConstraint(A_sp, -np.inf, np.array(base_ub, dtype=np.float64)),
            options={"presolve": True},
        )
        if res.status != 0 or res.x is None:
            return False, None, None, math.inf
        x = res.x
        v_sol = x[:n]
        Y_sol = x[n:].reshape((n, m_c))
        # Exact certified upper bound for this (v, Y):
        # Compute max_r b^T y^{(r)} / v_r only after ensuring A^T y^{(r)} >= v (with exact ratio scaling)
        ratios = []
        for r in range(n):
            aty = np.zeros(n, dtype=np.float64)
            for k in range(m_c):
                yk = Y_sol[r, k]
                if yk > 0:
                    for idx, _ in cons_rows[k]:
                        if idx // n == r:
                            aty[idx % n] += yk
            min_scale = float(np.min(aty / v_sol))
            if min_scale <= 0.0:
                return False, None, None, math.inf
            eff_b = float(b @ Y_sol[r]) / min_scale
            ratios.append(eff_b / float(v_sol[r]))
        return True, v_sol, Y_sol, max(ratios)

    hi = float(max(alpha_hc7, alpha_hbarc7))
    ok_hi, v_best, Y_best, cert_hi = check_gamma(hi)
    assert ok_hi, "Global LP should be feasible at alpha(H x C7)"
    lo = 0.0
    for _ in range(45):
        if hi - lo <= tol * max(1.0, hi):
            break
        mid = 0.5 * (lo + hi)
        ok, vs, ys, cr = check_gamma(mid)
        if ok:
            hi, v_best, Y_best, cert_hi = min(mid, cr), vs, ys, cr
        else:
            lo = mid
    return {
        "n_constraints": m_c,
        "alpha_H_C7": alpha_hc7,
        "alpha_Hbar_C7": alpha_hbarc7,
        "gamma_ub": float(cert_hi),
        "v": v_best.tolist(),
        "Y_shape": [n, m_c],
        "b": b.tolist(),
        "cons_rows": [[idx for idx, _ in row] for row in cons_rows],
        "Y": Y_best.tolist(),
    }


def solve_lyapunov_ub(mats: list[np.ndarray], lo_init: float, hi_init: float, tol: float = 1e-8) -> dict:
    d = mats[0].shape[0]
    def check_gamma(gamma: float):
        g2 = gamma * gamma
        P = cp.Variable((d, d), symmetric=True)
        cons = [P >> np.eye(d)]
        for M in mats:
            cons.append(g2 * P - M.T @ P @ M >> 0)
        prob = cp.Problem(cp.Minimize(cp.trace(P)), cons)
        with warnings.catch_warnings(record=True):
            warnings.simplefilter("always")
            try:
                prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
            except Exception:
                return False, None, -1.0, -1.0
        if prob.status not in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE) or P.value is None:
            return False, None, -1.0, -1.0
        Pv = 0.5 * (P.value + P.value.T)
        p_min = float(np.linalg.eigvalsh(Pv).min())
        lmi_min = min(float(np.linalg.eigvalsh(g2 * Pv - M.T @ Pv @ M).min()) for M in mats)
        return (p_min >= 1.0 - 1e-6 and lmi_min >= -1e-6), Pv, p_min, lmi_min

    hi = hi_init
    ok_hi, P_hi, pm_hi, lm_hi = check_gamma(hi)
    tries = 0
    while not ok_hi and tries < 12:
        hi *= 1.5
        ok_hi, P_hi, pm_hi, lm_hi = check_gamma(hi)
        tries += 1
    if not ok_hi:
        return {"feasible": False, "gamma_ub": None}
    lo = lo_init
    for _ in range(40):
        if hi - lo <= tol * max(1.0, hi):
            break
        mid = 0.5 * (lo + hi)
        ok, Pv, pm, lm = check_gamma(mid)
        if ok:
            hi, P_hi, pm_hi, lm_hi = mid, Pv, pm, lm
        else:
            lo = mid
    gc = hi * (1.0 + 1e-7)
    ok_c, P_c, pm_c, lm_c = check_gamma(gc)
    if not ok_c:
        gc, P_c, pm_c, lm_c = hi, P_hi, pm_hi, lm_hi
    return {
        "feasible": True,
        "gamma_ub": float(gc),
        "P_min_eig": float(pm_c),
        "lmi_min_eig": float(lm_c),
        "P": P_c.tolist(),
    }


def solve_conic_lp_ub(mats: list[np.ndarray], step: int = 1, v_hi: float = 1e6, tol: float = 1e-9) -> dict:
    d = mats[0].shape[0]
    prods = mats if step == 1 else [A @ B for A in mats for B in mats]
    rr, cc = [], []
    for k, P in enumerate(prods):
        for i in range(d):
            for j in range(d):
                if P[i, j] != 0.0 or i == j:
                    rr.append(k * d + i)
                    cc.append(j)
    rr_a, cc_a = np.array(rr, dtype=int), np.array(cc, dtype=int)
    m_rows = len(prods) * d
    ub = np.zeros(m_rows)
    bounds = Bounds(np.ones(d), np.full(d, v_hi))
    c_obj = np.ones(d)

    def check_g(gamma: float):
        gs = gamma ** step
        vals = [prods[r // d][r % d, c] - (gs if (r % d) == c else 0.0) for r, c in zip(rr_a, cc_a)]
        A = csc_matrix((vals, (rr_a, cc_a)), shape=(m_rows, d))
        res = milp(c=c_obj, integrality=np.zeros(d, dtype=int), bounds=bounds,
                   constraints=LinearConstraint(A, -np.inf, ub), options={"presolve": True})
        if res.status != 0 or res.x is None:
            return False, None, math.inf
        v = res.x
        return True, v, max(float(np.max((P @ v) / v)) for P in prods) ** (1.0 / step)

    lo = max(spectral_radius(P) ** (1.0 / step) for P in prods)
    hi = max(float(np.max(np.sum(P, axis=1))) ** (1.0 / step) for P in prods)
    ok_hi, v_best, r_best = check_g(hi * (1.0 + 1e-12))
    if not ok_hi:
        return {"feasible": False, "gamma_ub": None}
    hi = max(hi, r_best)
    for _ in range(50):
        if hi - lo <= tol * max(1.0, hi):
            break
        mid = 0.5 * (lo + hi)
        ok, vs, rs = check_g(mid)
        if ok:
            hi, v_best, r_best = min(mid, rs), vs, rs
        else:
            lo = mid
    exact_r = max(float(np.max((P @ v_best) / v_best)) for P in prods) ** (1.0 / step)
    return {"feasible": True, "step": step, "gamma_ub": float(exact_r), "v": v_best.tolist()}


def analyze_graph_transfer(name: str, rng: np.random.Generator) -> dict:
    t0 = time.perf_counter()
    H_adj, auts = make_graph(name)
    n = H_adj.shape[0]
    Hbar_adj = (~H_adj) & (~np.eye(n, dtype=bool))
    C7_adj = np.zeros((7, 7), dtype=bool)
    for x in range(7):
        C7_adj[x, (x + 1) % 7] = C7_adj[(x + 1) % 7, x] = True

    cliques_h = maximal_cliques_bk(H_adj)
    cliques_hbar = maximal_cliques_bk(Hbar_adj)
    cliques_c7 = [(x, (x + 1) % 7) for x in range(7)]

    # Build strong product G_H = H ⊠ Hbar ⊠ C_7
    gh_adj = strong_product_adj(strong_product_adj(H_adj, Hbar_adj), C7_adj)
    n_verts = n * n * 7
    assert gh_adj.shape[0] == n_verts

    # Clique constraints for G_H
    cliques_gh = [
        [(u * n + v) * 7 + x for u in K for v in Kp for x in Kc]
        for K in cliques_h for Kp in cliques_hbar for Kc in cliques_c7
    ]
    rr, cc = [], []
    for k, cl in enumerate(cliques_gh):
        for idx in cl:
            rr.append(k)
            cc.append(idx)
    A_gh = csc_matrix((np.ones(len(rr)), (rr, cc)), shape=(len(cliques_gh), n_verts))
    ub_gh = np.ones(len(cliques_gh))

    # Exact alphas for global LP
    alpha_hc7 = exact_alpha(strong_product_adj(H_adj, C7_adj))
    alpha_hbarc7 = exact_alpha(strong_product_adj(Hbar_adj, C7_adj))
    global_lp = solve_global_clique_polytope_jsr_ub(cliques_h, cliques_hbar, n, alpha_hc7, alpha_hbarc7)

    # Harvest independent sets I in I(G_H) via MILP
    queries: list[tuple[str, np.ndarray]] = []
    queries.append(("uniform", np.ones((n, n))))
    queries.append(("diag_I", np.eye(n) * 3.0 + 0.1))
    queries.append(("shift_1", np.roll(np.eye(n), 1, axis=0) * 3.0 + 0.1))
    queries.append(("shift_2", np.roll(np.eye(n), 2, axis=0) * 3.0 + 0.1))
    # Anti-diagonal for path symmetry
    queries.append(("antidiag", np.fliplr(np.eye(n)) * 3.0 + 0.1))
    # Asymmetric rank-1 queries
    for q_i in range(18 if n <= 6 else 12):
        a = np.exp(rng.uniform(-1.8, 1.8, size=n))
        b = np.exp(rng.uniform(-1.8, 1.8, size=n))
        queries.append((f"rand_r1_{q_i}", np.outer(a, b)))
    # Non-rank-1 sparse cyclic biases to probe non-Perron switching matrices
    for q_i in range(6):
        W = rng.uniform(0.0, 1.0, size=(n, n)) ** 2
        queries.append((f"rand_mat_{q_i}", W))

    time_lim = 5.0 if n == 7 else 10.0
    witnesses: dict[tuple[int, ...], tuple[str, list[tuple[int, int, int]], np.ndarray, bool]] = {}
    n_optimal = 0
    n_subopt = 0
    for qname, W in queries:
        obj = np.zeros(n_verts, dtype=np.float64)
        for u in range(n):
            for v in range(n):
                wvu = W[v, u]
                base = (u * n + v) * 7
                for x in range(7):
                    obj[base + x] = wvu
        res = milp(
            c=-obj,
            integrality=np.ones(n_verts, dtype=int),
            bounds=Bounds(np.zeros(n_verts), np.ones(n_verts)),
            constraints=LinearConstraint(A_gh, -np.inf, ub_gh),
            options={"presolve": True, "time_limit": time_lim},
        )
        is_opt = (res.status == 0)
        if is_opt:
            n_optimal += 1
        else:
            n_subopt += 1
        if res.x is None:
            continue
        sol = np.flatnonzero(res.x > 0.5).tolist()
        triples = []
        M = np.zeros((n, n), dtype=np.int64)
        for idx in sol:
            x = idx % 7
            uv = idx // 7
            v = uv % n
            u = uv // n
            triples.append((u, v, x))
            M[v, u] += 1
        verify_gh_is(gh_adj, n, triples)
        key = tuple(M.ravel().tolist())
        if key not in witnesses:
            witnesses[key] = (qname, triples, M, is_opt)

    # Close matrices under Aut(H) conjugation: M' = P_pi M P_pi^T
    base_items = list(witnesses.values())
    all_mats_dict: dict[tuple[int, ...], tuple[str, np.ndarray, list[tuple[int, int, int]]]] = {}
    for qname, triples, M, _ in base_items:
        for pi in auts:
            # P_pi maps u -> pi[u], so M'[pi[v], pi[u]] = M[v, u]
            Mp = np.zeros((n, n), dtype=np.int64)
            for v in range(n):
                for u in range(n):
                    Mp[pi[v], pi[u]] = M[v, u]
            k = tuple(Mp.ravel().tolist())
            if k not in all_mats_dict:
                tp = [(pi[u], pi[v], x) for u, v, x in triples]
                all_mats_dict[k] = (f"{qname}_aut", Mp, tp)

    # Also store base (unconjugated) witnesses ranked by spectral radius
    ranked = sorted(
        [(lbl, M, tp, spectral_radius(M.astype(np.float64))) for lbl, M, tp in all_mats_dict.values()],
        key=lambda t: (t[3], int(t[1].sum())),
        reverse=True,
    )
    # Deduplicate by spectral radius / matrix for compact top subset
    top_base = sorted(
        [(qname, M, triples, spectral_radius(M.astype(np.float64)), is_opt) for qname, triples, M, is_opt in base_items],
        key=lambda t: (t[3], int(t[1].sum())),
        reverse=True,
    )

    mats_all_f = [t[1].astype(np.float64) for t in ranked]
    max_single = ranked[0][3]

    # Exact L=2 across top 24 (Aut-closed) matrices
    sub24 = mats_all_f[:min(24, len(mats_all_f))]
    best_L2 = max_single
    best_L2_word = [0]
    for i in range(len(sub24)):
        for j in range(i, len(sub24)):
            r = spectral_radius(sub24[i] @ sub24[j]) ** 0.5
            if r > best_L2:
                best_L2 = r
                best_L2_word = [i, j]

    # Exact L<=4 across top 8 (Aut-closed) matrices
    sub8 = mats_all_f[:min(8, len(mats_all_f))]
    best_L4 = best_L2
    best_L4_word = best_L2_word
    for L in (2, 3, 4):
        for w in itertools.product(range(len(sub8)), repeat=L):
            if any(x < w[0] for x in w[1:]):
                continue
            P = sub8[w[0]]
            for idx in w[1:]:
                P = P @ sub8[idx]
            r = spectral_radius(P) ** (1.0 / L)
            if r > best_L4 + 1e-12:
                best_L4 = r
                best_L4_word = list(w)

    # Certified JSR upper bounds on the top-16 Aut-closed harvested set
    cert_k = min(16, len(mats_all_f))
    mats_cert = mats_all_f[:cert_k]
    lo_c = max(best_L2, best_L4)
    hi_c = max(float(np.max(np.sum(M, axis=1))) for M in mats_cert)
    lyap = solve_lyapunov_ub(mats_cert, lo_init=lo_c, hi_init=hi_c)
    lp1 = solve_conic_lp_ub(mats_cert, step=1)
    lp2 = solve_conic_lp_ub(mats_cert[:min(8, cert_k)], step=2)

    elapsed = time.perf_counter() - t0
    print(
        f"[G_{name}] |V|={n_verts:3d} | |Aut|={len(auts):2d} | base={len(base_items):2d} (opt={n_optimal}, sub={n_subopt}) "
        f"| aut_cls={len(ranked):3d} | max_rho={max_single:.6f} | L2={best_L2:.6f} | L4={best_L4:.6f} "
        f"| lp1={lp1['gamma_ub']:.6f} | lyap={lyap['gamma_ub'] if lyap['feasible'] else None} "
        f"| global_LP={global_lp['gamma_ub']:.6f} | {elapsed:.2f}s"
    )
    # Save top-6 Aut-closed witnesses + best base witnesses (for verifier zero-conflict replay)
    saved_witnesses = [
        {"label": lbl, "rho": r, "M": M.tolist(), "triples": [list(t) for t in tp]}
        for lbl, M, tp, r in ranked[:min(6, len(ranked))]
    ]
    return {
        "graph": name,
        "n": n,
        "n_verts_GH": n_verts,
        "n_cliques_GH": len(cliques_gh),
        "n_auts": len(auts),
        "n_queries": len(queries),
        "n_milp_optimal": n_optimal,
        "n_milp_suboptimal": n_subopt,
        "n_base_distinct_mats": len(base_items),
        "n_aut_closed_mats": len(ranked),
        "alpha_H_C7": alpha_hc7,
        "alpha_Hbar_C7": alpha_hbarc7,
        "max_single_rho": max_single,
        "max_single_M": ranked[0][1].tolist(),
        "best_L2_rho": best_L2,
        "best_L2_word": best_L2_word,
        "best_L4_top8_rho": best_L4,
        "best_L4_top8_word": best_L4_word,
        "switching_gain_vs_single": best_L4 - max_single,
        "harvested_lyapunov_ub": lyap,
        "harvested_conic_lp1_ub": lp1,
        "harvested_conic_lp2_top8_ub": lp2,
        "global_clique_polytope_lp_ub": global_lp,
        "top_base_summary": [
            {"qname": q, "rho": r, "nnz_sum": int(M.sum()), "is_optimal": ok, "M": M.tolist()}
            for q, M, _, r, ok in top_base[:6]
        ],
        "saved_witnesses": saved_witnesses,
        "elapsed_sec": round(elapsed, 3),
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Part 2A: Cycle24A (d=700) hetGao / Vec_4 cocycle analysis ===")
    c24a = analyze_cycle24a_hetgao()
    for row in c24a["shared2_to_shared9"]:
        print(
            f"  shared{row['k']} d={row['d']:2d} | J^(1/d)={row['J_rate']:.8f} | "
            f"Q^(1/d)={row['Q_rate']:.8f} | q={row['q_avoid_frac']:.6f}"
        )
    print("  Cycle24A hetGao tower:")
    for row in c24a["hetgao_tower_d10_to_d50"]:
        print(
            f"    d={row['d']:2d} | B={row['B_rate']:.8f} | C2={row['C2_rate']:.8f} | "
            f"S3b={row['S3b_B_rate']:.8f} | th_w(H7)={row['theta_w_H7_rate']:.8f}"
        )

    print("=== Part 2B: Graph-level transfer matrices H ⊠ Hbar ⊠ C_7 (k=1) ===")
    rng = np.random.default_rng(20261223)
    graphs = {}
    for gname in ("P4", "C5", "H6", "C7"):
        graphs[gname] = analyze_graph_transfer(gname, rng)

    elapsed = time.perf_counter() - t0
    any_gt_3 = any(g["max_single_rho"] > 3.0 + 1e-9 or g["best_L4_top8_rho"] > 3.0 + 1e-9 for g in graphs.values())
    any_beat_c24a = any(g["best_L4_top8_rho"] > C24A_RECORD for g in graphs.values())
    payload = {
        "theta_C7": THETA_C7,
        "c24a_record": C24A_RECORD,
        "elapsed_sec": round(elapsed, 3),
        "any_graph_k1_jsr_gt_3": bool(any_gt_3),
        "any_graph_k1_jsr_gt_c24a": bool(any_beat_c24a),
        "cycle24a_hetgao": c24a,
        "graph_transfer_k1": graphs,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    print(f"[DONE] Wrote {OUT_PATH} in {elapsed:.2f}s | any_gt_3={any_gt_3} | any_beat_c24a={any_beat_c24a}")


if __name__ == "__main__":
    main()
