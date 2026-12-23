#!/usr/bin/env python3
"""Move 5 Part 1: Weighted Lovasz ceilings, Gamma_2 binary substitution JSR, and S3b dynamics.

All computations run single-threaded, sequentially, with small matrices (<= 216 vars).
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
from scipy.optimize import LinearConstraint, Bounds, milp
from scipy.sparse import csc_matrix

HERE = Path(__file__).resolve().parent
OUT_PATH = HERE / "part1_results.json"

THETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
C24A_RECORD = 3.258840754748926697751510405924
C23_RECORD = 3.258840754746108517194270523056

LETTERS7 = ("B", "N", "A", "D", "O", "H", "V")
IDX7 = {ch: i for i, ch in enumerate(LETTERS7)}
SIGMA6_IDX = (0, 1, 2, 3, 5, 6)  # B, N, A, D, H, V
LETTERS6 = tuple(LETTERS7[i] for i in SIGMA6_IDX)
IDX6 = {ch: i for i, ch in enumerate(LETTERS6)}

# Involution sigma: fixes B, N, O; swaps A<->D, H<->V
SIGMA7_PERM = (0, 1, 3, 2, 4, 6, 5)
SIGMA6_PERM = (0, 1, 3, 2, 5, 4)

# 11 unordered separated pairs on Sigma_7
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

# Conflict graph H_7: edges are distinct non-separated pairs
H7_ADJ = (~SEP7) & (~np.eye(7, dtype=bool))
SEP6 = SEP7[np.ix_(SIGMA6_IDX, SIGMA6_IDX)]
H6_ADJ = H7_ADJ[np.ix_(SIGMA6_IDX, SIGMA6_IDX)]

# Exact combinatorial tables from papers/arxiv_paper_c7_lower_v2/main.tex
S2A_DICT = {
    "B": ("BB", "HD", "VA", "DV", "AH"),
    "N": ("NN", "AA", "AD", "DA", "DD"),
    "A": ("AN", "ND"),
    "D": ("DN", "NA"),
    "O": ("ON", "NO"),
    "H": ("HN", "NV"),
    "V": ("VN", "NH"),
}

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

C21_LIST = (
    "BBB", "BAV", "BDH", "NNH", "NHN", "NHA", "NVD", "ANV", "AHA", "AVN", "AVD",
    "DNH", "DHB", "HBA", "HAN", "HAD", "HHV", "VNN", "VND", "VDN", "VDD",
)

K4A_LIST = (
    "BBBB", "BNVB", "BAHB", "BDVB", "BHNB", "BHDB", "BVAB", "NBBV",
    "NNVH", "NAVH", "NDHH", "NHNH", "NHAH", "NVDV", "ABBV", "ANHH",
    "AAVH", "ADHH", "AHAH", "AVNH", "AVDH", "DBBH", "DNVV", "DAVV",
    "DDHV", "DHNV", "DHAV", "DVDV", "HBBA", "HNVD", "HAHD", "HAVN",
    "HDHN", "HDVD", "HHNN", "HHND", "HHAN", "HHDD", "HVAD", "HVDN",
    "VBBN", "VBBD", "VNVN", "VNVA", "VAHA", "VDVA", "VHDA", "VVNA", "VVAA",
)

# Lean-certified weight vectors (B, N, A, D, O, H, V) from Wave26Lower.lean / main.tex
ANCHORS = [
    ("R5", 5, (359, 322, 19, 26, 8, 8, 8)),
    ("R10A", 10, (129601, 105709, 16744, 12236, 5152, 5152, 5152)),
    ("R15JJ", 15, (46990439, 35275258, 8180458, 5978027, 2504616, 2504616, 2504616)),
    ("G30", 30, (2278627390226881, 1414663096557563, 434677138174778, 596172021025100, 177038271018336, 177038271018336, 177038271018336)),
    ("R40", 40, (305564702669106036481, 173163274405857354631, 90485703077848268788, 66124167633812196422, 26172418934562312832, 26172418934562312832, 26172418934562312832)),
    ("R55", 55, (15095006132130513456436466279, 7756416602590035449322890546, 3621363284625776170915774755, 4960316593082396501799764986, 1380537163061282577916726312, 1380537163061282577916726312, 1380537163061282577916726312)),
    ("R75", 75, (275393380062379167515397396275745368759, 134268205017348437979723829051990313366, 68260236504875820949185434962533571071, 94373154584569393168771671947248531226, 25509179255762471292038591454462328344, 25509179255762471292038591454462328344, 25509179255762471292038591454462328344)),
    ("R170", 170, (1567093918821808249112370358137206686582410045904584673667787594589329356596144374681473, 318731932543456034936053075258510337065917412290364705017392671847041774715142750281308, 657418583407783571910633204287150048714526123696596664302592029838505369616188140575545, 650524887809819680029679216443283897764977084799933891001791289486854373167784364657996, 0, 94538693264576410133347222530304199118697746780232463834336925967329445337509533560544, 94538693264576410133347222530304199118697746780232463834336925967329445337509533560544)),
]


def words_sep(u: str, v: str) -> bool:
    return any(SEP7[IDX7[a], IDX7[b]] for a, b in zip(u, v))


def check_code(name: str, words: tuple[str, ...]) -> None:
    for i in range(len(words)):
        for j in range(i + 1, len(words)):
            assert words_sep(words[i], words[j]), f"{name} violation: {words[i]} vs {words[j]}"


def check_subst(name: str, table: dict[str, tuple[str, ...]]) -> None:
    for a in LETTERS7:
        ws = table[a]
        for i in range(len(ws)):
            for j in range(i + 1, len(ws)):
                assert words_sep(ws[i], ws[j]), f"{name}[{a}] internal violation: {ws[i]} vs {ws[j]}"
    for i, a in enumerate(LETTERS7):
        for j, b in enumerate(LETTERS7):
            if SEP7[i, j]:
                for u in table[a]:
                    for v in table[b]:
                        assert words_sep(u, v), f"{name} cross violation {a} sep {b}: {u} vs {v}"


def solve_weighted_lovasz(adj: np.ndarray, w_norm: np.ndarray) -> dict:
    """Solve primal and dual weighted Lovasz theta_w(G; w_norm) with CLARABEL."""
    n = adj.shape[0]
    sq = np.sqrt(np.maximum(w_norm, 0.0))
    W = np.outer(sq, sq)
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i, j]]

    n_warn = 0
    # Primal: max <W, X> s.t. Tr(X) = 1, X_ij = 0 on edges, X >= 0
    X = cp.Variable((n, n), symmetric=True)
    p_cons = [X >> 0, cp.trace(X) == 1.0]
    for i, j in edges:
        p_cons.append(X[i, j] == 0.0)
    p_prob = cp.Problem(cp.Maximize(cp.sum(cp.multiply(W, X))), p_cons)

    # Dual: min t s.t. t I - W + sum y_e E_e >> 0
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

    assert p_prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"primal status {p_prob.status}"
    assert d_prob.status in (cp.OPTIMAL, cp.OPTIMAL_INACCURATE), f"dual status {d_prob.status}"
    p_val = float(p_prob.value)
    d_val = float(d_prob.value)
    D_val = D.value
    D_val = 0.5 * (D_val + D_val.T)
    dual_min_eig = float(np.linalg.eigvalsh(D_val).min())
    X_val = 0.5 * (X.value + X.value.T)
    primal_min_eig = float(np.linalg.eigvalsh(X_val).min())
    gap = abs(d_val - p_val)
    assert gap < 1e-8, f"Lovasz gap too large: {gap}"
    assert dual_min_eig >= -1e-8, f"dual_min_eig too negative: {dual_min_eig}"
    return {
        "primal": p_val,
        "dual": d_val,
        "gap": gap,
        "primal_min_eig": primal_min_eig,
        "dual_min_eig": dual_min_eig,
        "n_solver_warnings": n_warn,
        "p_status": str(p_prob.status),
        "d_status": str(d_prob.status),
    }


def maximal_cliques_bron_kerbosch(adj: np.ndarray) -> list[tuple[int, ...]]:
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


def build_gamma2() -> tuple[np.ndarray, list[tuple[int, int, int]], list[list[int]]]:
    """Build Gamma_2 = H6_bar ⊠ H6 ⊠ H6 (216 vertices) and its maximal clique cover."""
    verts = [(a, b, c) for a in range(6) for b in range(6) for c in range(6)]
    n = len(verts)
    assert n == 216
    adj = np.zeros((n, n), dtype=bool)
    for i in range(n):
        a1, b1, c1 = verts[i]
        for j in range(i + 1, n):
            a2, b2, c2 = verts[j]
            ok_a = (a1 == a2) or SEP6[a1, a2]
            ok_b = (b1 == b2) or H6_ADJ[b1, b2]
            ok_c = (c1 == c2) or H6_ADJ[c1, c2]
            if ok_a and ok_b and ok_c:
                adj[i, j] = True
                adj[j, i] = True

    cliques_a = maximal_cliques_bron_kerbosch(SEP6)
    cliques_b = maximal_cliques_bron_kerbosch(H6_ADJ)
    cliques_g2: list[list[int]] = []
    for ca in cliques_a:
        for cb in cliques_b:
            for cc in cliques_b:
                cliques_g2.append([a * 36 + b * 6 + c for a in ca for b in cb for c in cc])

    # Sanity check: every edge of Gamma_2 is covered by at least one maximal clique
    covered = np.zeros((n, n), dtype=bool)
    for cl in cliques_g2:
        for u in cl:
            for v in cl:
                if u != v:
                    covered[u, v] = True
    assert np.array_equal(covered, adj), "Gamma_2 clique cover mismatch!"
    return adj, verts, cliques_g2


def verify_gamma2_is(adj: np.ndarray, triples: list[tuple[int, int, int]]) -> None:
    idxs = [a * 36 + b * 6 + c for a, b, c in triples]
    assert len(idxs) == len(set(idxs)), "duplicate triple in Gamma_2 IS"
    for i in range(len(idxs)):
        for j in range(i + 1, len(idxs)):
            assert not adj[idxs[i], idxs[j]], f"Gamma_2 conflict: {triples[i]} vs {triples[j]}"


def triples_to_matrix(triples: list[tuple[int, int, int]], w6: np.ndarray) -> np.ndarray:
    M = np.zeros((6, 6), dtype=np.float64)
    for a, b, c in triples:
        M[a, b] += w6[c]
    return M


def is_s2a_like_triangular(triples: list[tuple[int, int, int]]) -> dict:
    has_B_out = any(a != 0 and b == 0 for a, b, _ in triples)
    has_B_in = any(a == 0 and b == 0 for a, b, _ in triples)
    out_from_B = sorted({(LETTERS6[a], LETTERS6[b], LETTERS6[c]) for a, b, c in triples if b == 0})
    return {
        "has_colB_offdiag": bool(has_B_out),
        "has_BB_diag": bool(has_B_in),
        "colB_entries": ["".join(x) for x in out_from_B],
    }


def solve_gamma2_milp(
    A_csc: csc_matrix,
    ub_vec: np.ndarray,
    obj_vec: np.ndarray,
) -> tuple[list[tuple[int, int, int]], float]:
    n = obj_vec.shape[0]
    res = milp(
        c=-obj_vec,
        integrality=np.ones(n, dtype=int),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(A_csc, -np.inf, ub_vec),
        options={"presolve": True},
    )
    assert res.status == 0, f"Gamma_2 MILP failed: status={res.status} msg={res.message}"
    sol = np.flatnonzero(res.x > 0.5).tolist()
    triples = [(idx // 36, (idx % 36) // 6, idx % 6) for idx in sol]
    return triples, float(obj_vec[sol].sum())


def spectral_radius(M: np.ndarray) -> float:
    return float(np.max(np.abs(np.linalg.eigvals(M))))


def cyclic_product_lb(mats: list[np.ndarray], max_len: int = 4) -> dict:
    """Exact max_{1<=L<=max_len} max_{|w|=L} rho(M_w)^{1/L} over mats."""
    k = len(mats)
    best_overall = 0.0
    best_word: tuple[int, ...] = ()
    by_len: dict[str, dict] = {}
    for L in range(1, max_len + 1):
        best_L = 0.0
        word_L: tuple[int, ...] = ()
        # Deduplicate cyclic rotations by fixing w[0] <= min(w)
        # (fast enough for k<=12, L<=4; exact for all words!)
        if L == 1:
            for i in range(k):
                r = spectral_radius(mats[i])
                if r > best_L:
                    best_L, word_L = r, (i,)
        else:
            for w in itertools.product(range(k), repeat=L):
                m0 = w[0]
                if any(x < m0 for x in w[1:]):
                    continue
                P = mats[w[0]]
                for idx in w[1:]:
                    P = P @ mats[idx]
                r = spectral_radius(P) ** (1.0 / L)
                if r > best_L:
                    best_L, word_L = r, w
        by_len[str(L)] = {"rho_1_over_L": best_L, "word": list(word_L)}
        if best_L > best_overall:
            best_overall = best_L
            best_word = word_L
    return {"best_lb": best_overall, "best_word": list(best_word), "by_len": by_len}


def solve_lyapunov_ub(mats: list[np.ndarray], lo_init: float, hi_init: float, tol: float = 1e-8) -> dict:
    """Binary search for certified common quadratic Lyapunov norm: P >= I, gamma^2 P >= M_i^T P M_i."""
    d = mats[0].shape[0]
    def check_gamma(gamma: float) -> tuple[bool, np.ndarray | None, float, float]:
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
        ok = (p_min >= 1.0 - 1e-6) and (lmi_min >= -1e-6)
        return ok, Pv, p_min, lmi_min

    # Expand hi if needed
    hi = hi_init
    ok_hi, P_hi, pmin_hi, lmimin_hi = check_gamma(hi)
    tries = 0
    while not ok_hi and tries < 15:
        hi *= 1.5
        ok_hi, P_hi, pmin_hi, lmimin_hi = check_gamma(hi)
        tries += 1
    if not ok_hi:
        return {"feasible": False, "gamma_ub": None}

    lo = lo_init
    # Binary search
    for _ in range(45):
        if hi - lo <= tol * max(1.0, hi):
            break
        mid = 0.5 * (lo + hi)
        ok, Pv, pmin, lmimin = check_gamma(mid)
        if ok:
            hi, P_hi, pmin_hi, lmimin_hi = mid, Pv, pmin, lmimin
        else:
            lo = mid
    # Add tiny safety margin and re-verify
    gamma_cert = hi * (1.0 + 1e-7)
    ok_c, P_c, pmin_c, lmimin_c = check_gamma(gamma_cert)
    if not ok_c:
        gamma_cert, P_c, pmin_c, lmimin_c = hi, P_hi, pmin_hi, lmimin_hi
    return {
        "feasible": True,
        "gamma_ub": float(gamma_cert),
        "P": P_c.tolist(),
        "P_min_eig": float(pmin_c),
        "lmi_min_eig": float(lmimin_c),
    }


def solve_conic_lp_ub(mats: list[np.ndarray], step: int = 1, v_hi: float = 1e6, tol: float = 1e-9) -> dict:
    """Weighted l_inf conic norm LP: v in [1, v_hi]^d s.t. (prod_step) v <= gamma^step v."""
    d = mats[0].shape[0]
    if step == 1:
        prods = mats
    elif step == 2:
        prods = [A @ B for A in mats for B in mats]
    else:
        raise ValueError("step must be 1 or 2")

    # Build sparse constraint matrix for (P - g_step I) v <= 0
    rows_base = []
    cols_base = []
    for k, P in enumerate(prods):
        for i in range(d):
            for j in range(d):
                if P[i, j] != 0.0 or i == j:
                    rows_base.append(k * d + i)
                    cols_base.append(j)
    rows_arr = np.array(rows_base, dtype=int)
    cols_arr = np.array(cols_base, dtype=int)
    m_rows = len(prods) * d
    ub = np.zeros(m_rows, dtype=np.float64)
    bounds = Bounds(np.ones(d), np.full(d, v_hi))
    c_zero = np.ones(d, dtype=np.float64)

    def check_g(gamma: float) -> tuple[bool, np.ndarray | None, float]:
        gs = gamma ** step
        vals = [
            (prods[r // d][r % d, c] - (gs if (r % d) == c else 0.0))
            for r, c in zip(rows_arr, cols_arr)
        ]
        A = csc_matrix((vals, (rows_arr, cols_arr)), shape=(m_rows, d))
        res = milp(
            c=c_zero,
            integrality=np.zeros(d, dtype=int),
            bounds=bounds,
            constraints=LinearConstraint(A, -np.inf, ub),
            options={"presolve": True},
        )
        if res.status != 0 or res.x is None:
            return False, None, math.inf
        v = res.x
        max_ratio = max(float(np.max((P @ v) / v)) for P in prods)
        return True, v, max_ratio ** (1.0 / step)

    lo = max(spectral_radius(P) ** (1.0 / step) for P in prods)
    hi = max(float(np.max(np.sum(P, axis=1))) ** (1.0 / step) for P in prods)
    ok_hi, v_hi_sol, r_hi = check_g(hi * (1.0 + 1e-12))
    if not ok_hi:
        return {"feasible": False, "gamma_ub": None}
    hi = max(hi, r_hi)
    for _ in range(55):
        if hi - lo <= tol * max(1.0, hi):
            break
        mid = 0.5 * (lo + hi)
        ok, v_sol, r_sol = check_g(mid)
        if ok:
            hi, v_hi_sol, r_hi = min(mid, r_sol), v_sol, r_sol
        else:
            lo = mid
    exact_ratio = max(float(np.max((P @ v_hi_sol) / v_hi_sol)) for P in prods) ** (1.0 / step)
    return {
        "feasible": True,
        "step": step,
        "gamma_ub": float(exact_ratio),
        "v": v_hi_sol.tolist(),
        "v_cond": float(np.max(v_hi_sol) / np.min(v_hi_sol)),
    }


def analyze_gamma2_family(
    name: str,
    d_step: int,
    w7_int: tuple[int, ...],
    triples_list: list[tuple[str, list[tuple[int, int, int]]]],
    save_witnesses: bool = False,
) -> dict:
    w6_raw = np.array([float(w7_int[i]) / float(w7_int[0]) for i in SIGMA6_IDX], dtype=np.float64)
    w6_sig = w6_raw[list(SIGMA6_PERM)]
    log_scale = math.log(float(w7_int[0]))

    mats_norm: list[np.ndarray] = []
    meta: list[dict] = []
    seen_keys: set[tuple[int, ...]] = set()
    for label, trips in triples_list:
        for orient_name, wvec in (("id", w6_raw), ("sig", w6_sig)):
            M = triples_to_matrix(trips, wvec)
            key = tuple(np.round(M.ravel() * 1e10).astype(np.int64).tolist())
            if key in seen_keys:
                continue
            seen_keys.add(key)
            r_norm = spectral_radius(M)
            rate = math.exp((log_scale + math.log(r_norm)) / d_step) if r_norm > 0 else 0.0
            mats_norm.append(M)
            meta.append({
                "label": f"{label}_{orient_name}",
                "rho_norm": r_norm,
                "rate": rate,
                "row_sum_max": float(np.max(np.sum(M, axis=1))),
                "tri_info": is_s2a_like_triangular(trips),
            })

    # Rank matrices by single-matrix rho (then row_sum_max)
    order = sorted(range(len(meta)), key=lambda i: (meta[i]["rho_norm"], meta[i]["row_sum_max"]), reverse=True)
    mats_all = [mats_norm[i] for i in order]
    meta_all = [meta[i] for i in order]

    # Top subset for L<=4 product enumeration (exact for top 8 distinct matrices)
    top_k = min(8, len(mats_all))
    mats_top = mats_all[:top_k]
    prod_top = cyclic_product_lb(mats_top, max_len=4)
    # Full L=2 check across ALL harvested matrices
    best_L2_all = 0.0
    best_L2_word: tuple[int, ...] = ()
    for i in range(len(mats_all)):
        for j in range(i, len(mats_all)):
            r = spectral_radius(mats_all[i] @ mats_all[j]) ** 0.5
            if r > best_L2_all:
                best_L2_all, best_L2_word = r, (i, j)

    def to_rate(val_norm: float | None) -> float | None:
        if val_norm is None or val_norm <= 0:
            return None
        return math.exp((log_scale + math.log(val_norm)) / d_step)

    # Certified JSR upper bounds on the FULL top-12 (or all if <= 16) harvested switching set
    cert_k = min(16, len(mats_all))
    mats_cert = mats_all[:cert_k]
    lo_cert = max(best_L2_all, prod_top["best_lb"])
    hi_cert = max(float(np.max(np.sum(M, axis=1))) for M in mats_cert)
    lyap = solve_lyapunov_ub(mats_cert, lo_init=lo_cert, hi_init=hi_cert)
    lp1 = solve_conic_lp_ub(mats_cert, step=1)
    lp2 = solve_conic_lp_ub(mats_cert[:min(8, cert_k)], step=2)

    out = {
        "name": name,
        "d_step": d_step,
        "n_distinct_mats": len(mats_all),
        "n_cert_mats": cert_k,
        "top_single_matrices": meta_all[:10],
        "max_single_rho_rate": meta_all[0]["rate"],
        "best_L2_all_rate": to_rate(best_L2_all),
        "best_L2_all_word": [meta_all[i]["label"] for i in best_L2_word],
        "prod_top8": {
            "top_labels": [meta_all[i]["label"] for i in range(top_k)],
            "best_lb_rate": to_rate(prod_top["best_lb"]),
            "best_word": list(prod_top["best_word"]),
            "by_len_rates": {k: to_rate(v["rho_1_over_L"]) for k, v in prod_top["by_len"].items()},
            "by_len_words": {k: v["word"] for k, v in prod_top["by_len"].items()},
        },
        "lyapunov_ub": {
            "feasible": lyap["feasible"],
            "gamma_norm": lyap.get("gamma_ub"),
            "rate_ub": to_rate(lyap.get("gamma_ub")),
            "P_min_eig": lyap.get("P_min_eig"),
            "lmi_min_eig": lyap.get("lmi_min_eig"),
            "P": lyap.get("P"),
        },
        "conic_lp1_ub": {
            "feasible": lp1["feasible"],
            "gamma_norm": lp1.get("gamma_ub"),
            "rate_ub": to_rate(lp1.get("gamma_ub")),
            "v_cond": lp1.get("v_cond"),
            "v": lp1.get("v"),
        },
        "conic_lp2_top8_ub": {
            "feasible": lp2["feasible"],
            "gamma_norm": lp2.get("gamma_ub"),
            "rate_ub": to_rate(lp2.get("gamma_ub")),
            "v_cond": lp2.get("v_cond"),
            "v": lp2.get("v"),
        },
        "cert_mats_labels": [meta_all[i]["label"] for i in range(cert_k)],
        "cert_mats_norm": [M.tolist() for M in mats_cert],
    }
    if save_witnesses:
        out["saved_substitutions"] = [
            {"label": lbl, "triples": [list(t) for t in trips]} for lbl, trips in triples_list
        ]
    return out


def s3b_eval_float(w1: np.ndarray, w2: np.ndarray, w3: np.ndarray) -> np.ndarray:
    out = np.zeros(6, dtype=np.float64)
    for a_i, ch in enumerate(LETTERS6):
        s = 0.0
        for wd in S3B_DICT[ch]:
            s += w1[IDX6[wd[0]]] * w2[IDX6[wd[1]]] * w3[IDX6[wd[2]]]
        out[a_i] = s
    return out


def s3b_eval_int(w1: tuple[int, ...], w2: tuple[int, ...], w3: tuple[int, ...]) -> tuple[int, ...]:
    out = []
    for ch in LETTERS6:
        s = 0
        for wd in S3B_DICT[ch]:
            s += w1[IDX6[wd[0]]] * w2[IDX6[wd[1]]] * w3[IDX6[wd[2]]]
        out.append(s)
    return tuple(out)


def s3b_slot_matrix(slot: int, wA: np.ndarray, wB: np.ndarray) -> np.ndarray:
    M = np.zeros((6, 6), dtype=np.float64)
    for a_i, ch in enumerate(LETTERS6):
        for wd in S3B_DICT[ch]:
            idx = [IDX6[c] for c in wd]
            if slot == 0:
                M[a_i, idx[0]] += wA[idx[1]] * wB[idx[2]]
            elif slot == 1:
                M[a_i, idx[1]] += wA[idx[0]] * wB[idx[2]]
            else:
                M[a_i, idx[2]] += wA[idx[0]] * wB[idx[1]]
    return M


def analyze_s3b_family(name: str, d0: int, w7_int: tuple[int, ...]) -> dict:
    w6_int = tuple(w7_int[i] for i in SIGMA6_IDX)
    w6_raw = np.array([float(x) / float(w6_int[0]) for x in w6_int], dtype=np.float64)
    w6_sig = w6_raw[list(SIGMA6_PERM)]
    d_step = 2 * d0
    log_scale = 2.0 * math.log(float(w6_int[0]))

    mats: list[np.ndarray] = []
    labels: list[str] = []
    meta: list[dict] = []
    for slot in (0, 1, 2):
        for oA, wA in (("id", w6_raw), ("sig", w6_sig)):
            for oB, wB in (("id", w6_raw), ("sig", w6_sig)):
                M = s3b_slot_matrix(slot, wA, wB)
                lbl = f"s{slot}_{oA}_{oB}"
                r = spectral_radius(M)
                rate = math.exp((log_scale + math.log(r)) / d_step)
                mats.append(M)
                labels.append(lbl)
                meta.append({"label": lbl, "rho_norm": r, "rate": rate})

    def to_rate(val_norm: float | None) -> float | None:
        if val_norm is None or val_norm <= 0:
            return None
        return math.exp((log_scale + math.log(val_norm)) / d_step)

    # All 12 matrices: L<=4? 12^4 / 4 = 5184 products, super fast!
    prod12 = cyclic_product_lb(mats, max_len=4)
    lyap = solve_lyapunov_ub(mats, lo_init=prod12["best_lb"], hi_init=max(float(np.max(np.sum(M, axis=1))) for M in mats))
    lp1 = solve_conic_lp_ub(mats, step=1)
    lp2 = solve_conic_lp_ub(mats, step=2)

    # Nonlinear degree-3 iteration (stationary AND greedy orientation-switching)
    def run_nl(greedy: bool, steps: int = 12) -> list[dict]:
        w = w6_raw.copy()
        log_s = math.log(float(w6_int[0]))
        d_cur = d0
        hist = []
        for t in range(1, steps + 1):
            ws = w[list(SIGMA6_PERM)]
            if not greedy:
                nxt = s3b_eval_float(w, w, w)
                best_tag = "id_id_id"
            else:
                best_val = -1.0
                nxt = None
                best_tag = ""
                for o1, w1 in (("id", w), ("sig", ws)):
                    for o2, w2 in (("id", w), ("sig", ws)):
                        for o3, w3 in (("id", w), ("sig", ws)):
                            cand = s3b_eval_float(w1, w2, w3)
                            if cand[0] > best_val:
                                best_val = cand[0]
                                nxt = cand
                                best_tag = f"{o1}_{o2}_{o3}"
            mx = float(nxt[0])
            log_s = 3.0 * log_s + math.log(mx)
            w = nxt / mx
            d_cur *= 3
            hist.append({
                "t": t,
                "d": d_cur,
                "choice": best_tag,
                "rate_B": math.exp(log_s / d_cur),
                "w_ratio": [round(float(x), 8) for x in w],
            })
        return hist

    nl_stat = run_nl(greedy=False, steps=12)
    nl_greedy = run_nl(greedy=True, steps=12)

    # Exact integer verification for t=1, 2
    wt_int = w6_int
    int_checks = []
    for t in (1, 2):
        wt_int = s3b_eval_int(wt_int, wt_int, wt_int)
        d_cur = d0 * (3 ** t)
        log_b = math.log(wt_int[0])
        # Compute accurate log for big ints via bit_length scaling
        b_int = wt_int[0]
        if b_int.bit_length() > 900:
            shift = b_int.bit_length() - 500
            log_b = math.log(float(b_int >> shift)) + shift * math.log(2.0)
        rate_int = math.exp(log_b / d_cur)
        int_checks.append({"t": t, "d": d_cur, "rate_B_int": rate_int, "digits": len(str(b_int))})

    return {
        "name": name,
        "d0": d0,
        "d_step": d_step,
        "labels": labels,
        "mats_norm": [M.tolist() for M in mats],
        "single_rates": sorted(meta, key=lambda x: x["rate"], reverse=True),
        "prod12": {
            "best_lb_rate": to_rate(prod12["best_lb"]),
            "best_word": prod12["best_word"],
            "best_word_labels": [labels[i] for i in prod12["best_word"]],
            "by_len_rates": {k: to_rate(v["rho_1_over_L"]) for k, v in prod12["by_len"].items()},
            "by_len_words": {k: v["word"] for k, v in prod12["by_len"].items()},
        },
        "lyapunov_ub": {
            "feasible": lyap["feasible"],
            "gamma_norm": lyap.get("gamma_ub"),
            "rate_ub": to_rate(lyap.get("gamma_ub")),
            "P_min_eig": lyap.get("P_min_eig"),
            "lmi_min_eig": lyap.get("lmi_min_eig"),
            "P": lyap.get("P"),
        },
        "conic_lp1_ub": {
            "feasible": lp1["feasible"],
            "gamma_norm": lp1.get("gamma_ub"),
            "rate_ub": to_rate(lp1.get("gamma_ub")),
            "v_cond": lp1.get("v_cond"),
            "v": lp1.get("v"),
        },
        "conic_lp2_ub": {
            "feasible": lp2["feasible"],
            "gamma_norm": lp2.get("gamma_ub"),
            "rate_ub": to_rate(lp2.get("gamma_ub")),
            "v_cond": lp2.get("v_cond"),
            "v": lp2.get("v"),
        },
        "nl_stationary_limit": nl_stat[-1]["rate_B"],
        "nl_greedy_limit": nl_greedy[-1]["rate_B"],
        "nl_stationary_hist": nl_stat,
        "nl_greedy_hist": nl_greedy,
        "exact_int_checks": int_checks,
    }


def main() -> None:
    t0 = time.perf_counter()
    # 1. Verify all exact combinatorial tables
    check_subst("s2a", S2A_DICT)
    check_subst("S3b", S3B_DICT)
    check_code("C2", C2_LIST)
    check_code("C21", C21_LIST)
    check_code("K4a", K4A_LIST)
    print("[OK] All 5 tables verified (0 separation violations): s2a(20), S3b(45), C2(7), C21(21), K4a(49)")

    # 2. Weighted Lovasz ceilings theta_w(H_7; w)^{1/d} and theta_w(H_6; w)^{1/d}
    ceilings = []
    for name, d, w7_int in ANCHORS:
        w7_norm = np.array([float(x) / float(w7_int[0]) for x in w7_int], dtype=np.float64)
        w6_norm = w7_norm[list(SIGMA6_IDX)]
        log_w0 = math.log(float(w7_int[0]))
        th7 = solve_weighted_lovasz(H7_ADJ, w7_norm)
        th6 = solve_weighted_lovasz(H6_ADJ, w6_norm)
        rate7 = math.exp((log_w0 + math.log(th7["primal"])) / d)
        rate6 = math.exp((log_w0 + math.log(th6["primal"])) / d)
        rate_B = math.exp(log_w0 / d)
        # Exact C2 rate
        c2_val = sum(w7_int[IDX7[wd[0]]] * w7_int[IDX7[wd[1]]] for wd in C2_LIST)
        if c2_val.bit_length() > 900:
            sh = c2_val.bit_length() - 500
            log_c2 = math.log(float(c2_val >> sh)) + sh * math.log(2.0)
        else:
            log_c2 = math.log(float(c2_val))
        rate_c2 = math.exp(log_c2 / (2 * d))
        row = {
            "name": name,
            "d": d,
            "rate_B": rate_B,
            "rate_C2": rate_c2,
            "theta_w_H7_rate": rate7,
            "theta_w_H6_rate": rate6,
            "H7_sdp": th7,
            "H6_sdp": th6,
        }
        ceilings.append(row)
        print(
            f"  {name:6s} d={d:3d} | B={rate_B:.8f} | C2={rate_c2:.8f} | "
            f"th_w(H6)={rate6:.8f} | th_w(H7)={rate7:.8f} | gap={th7['gap']:.2e}"
        )

    # 3. Gamma_2 binary substitution space & MILP harvesting
    g2_adj, g2_verts, g2_cliques = build_gamma2()
    print(f"[OK] Gamma_2 built: 216 verts, {int(g2_adj.sum() // 2)} edges, {len(g2_cliques)} maximal cliques")

    # Seed triples with s2a and its symmetry conjugates
    def s2a_triples(l_sig: bool = False, r_sig: bool = False, out_sig: bool = False, swap: bool = False):
        trips = []
        for a6, ch in enumerate(LETTERS6):
            for wd in S2A_DICT[ch]:
                b6, c6 = IDX6[wd[0]], IDX6[wd[1]]
                if swap:
                    b6, c6 = c6, b6
                aa = SIGMA6_PERM[a6] if out_sig else a6
                bb = SIGMA6_PERM[b6] if l_sig else b6
                cc = SIGMA6_PERM[c6] if r_sig else c6
                trips.append((aa, bb, cc))
        return sorted(trips)

    harvested: dict[tuple[tuple[int, int, int], ...], str] = {}
    for lbl, kwargs in (
        ("s2a", {}),
        ("s2a_Lsig", {"l_sig": True}),
        ("s2a_Rsig", {"r_sig": True}),
        ("s2a_Osig", {"out_sig": True}),
        ("s2a_T", {"swap": True}),
        ("s2a_T_Rsig", {"swap": True, "r_sig": True}),
    ):
        tr = s2a_triples(**kwargs)
        verify_gamma2_is(g2_adj, tr)
        harvested[tuple(tr)] = lbl

    # Build sparse clique constraint matrix once
    rr, cc = [], []
    for k, cl in enumerate(g2_cliques):
        for v in cl:
            rr.append(k)
            cc.append(v)
    A_g2 = csc_matrix((np.ones(len(rr)), (rr, cc)), shape=(len(g2_cliques), 216))
    ub_g2 = np.ones(len(g2_cliques))

    rng = np.random.default_rng(20261223)
    target_anchors = ["R5", "R15JJ", "R40", "R75", "R170"]
    anchor_map = {n: (d, w) for n, d, w in ANCHORS}
    n_non_tri = 0
    for aname in target_anchors:
        _, w7_int = anchor_map[aname]
        w6_raw = np.array([float(w7_int[i]) / float(w7_int[0]) for i in SIGMA6_IDX])
        w6_sig = w6_raw[list(SIGMA6_PERM)]
        # Build (u, v) queries: uniform, Perron-like, and seeded random
        uv_list = [(np.ones(6), np.ones(6)), (w6_raw.copy(), w6_raw.copy())]
        # Perron iterations from s2a
        M0 = triples_to_matrix(s2a_triples(), w6_raw)
        u_p, v_p = np.ones(6), np.ones(6)
        for _ in range(5):
            u_p = M0.T @ u_p
            u_p = u_p / (u_p.max() + 1e-30)
            v_p = M0 @ v_p
            v_p = v_p / (v_p.max() + 1e-30)
            uv_list.append((u_p.copy(), v_p.copy()))
        for _ in range(10):
            u_r = np.exp(rng.uniform(-2.0, 2.0, size=6))
            v_r = np.exp(rng.uniform(-2.0, 2.0, size=6))
            uv_list.append((u_r, v_r))
        # Also test weight vectors biased strongly against B-diagonal to hunt non-triangular substitutions
        for _ in range(4):
            u_r = np.array([0.01, 1.0, 1.0, 1.0, 1.0, 1.0]) * np.exp(rng.uniform(-1.0, 1.0, size=6))
            v_r = np.array([1.0, 0.01, 0.01, 0.01, 0.01, 0.01]) * np.exp(rng.uniform(-1.0, 1.0, size=6))
            uv_list.append((u_r, v_r))

        for q_idx, (u, v) in enumerate(uv_list):
            for o_tag, wvec in (("id", w6_raw), ("sig", w6_sig)):
                obj = np.zeros(216, dtype=np.float64)
                for a in range(6):
                    for b in range(6):
                        uv = u[a] * v[b]
                        for c in range(6):
                            obj[a * 36 + b * 6 + c] = uv * wvec[c]
                trips, _ = solve_gamma2_milp(A_g2, ub_g2, obj)
                verify_gamma2_is(g2_adj, trips)
                key = tuple(trips)
                if key not in harvested:
                    lbl = f"milp_{aname}_{o_tag}_{q_idx}"
                    harvested[key] = lbl
                    if is_s2a_like_triangular(trips)["has_colB_offdiag"]:
                        n_non_tri += 1

    print(f"[OK] Harvested {len(harvested)} distinct valid Gamma_2 binary substitutions (non-triangular colB_offdiag: {n_non_tri})")
    triples_list = [(lbl, list(tr)) for tr, lbl in harvested.items()]

    # Analyze Gamma_2 JSR families for R5 and R170
    g2_R5 = analyze_gamma2_family("Gamma2_R5", 5, anchor_map["R5"][1], triples_list, save_witnesses=True)
    g2_R170 = analyze_gamma2_family("Gamma2_R170", 170, anchor_map["R170"][1], triples_list, save_witnesses=False)
    for g in (g2_R5, g2_R170):
        print(
            f"[Gamma2] {g['name']}: {g['n_distinct_mats']} distinct mats | "
            f"max_single={g['max_single_rho_rate']:.8f} | L2_all={g['best_L2_all_rate']:.8f} | "
            f"prod_top8={g['prod_top8']['best_lb_rate']:.8f} | "
            f"lyap_ub={g['lyapunov_ub']['rate_ub']:.8f} | "
            f"lp1_ub={g['conic_lp1_ub']['rate_ub']:.8f} | "
            f"lp2_ub={g['conic_lp2_top8_ub']['rate_ub']:.8f}"
        )

    # 4. S3b linearized switching families and nonlinear degree-3 iteration
    s3b_R5 = analyze_s3b_family("S3b_R5", 5, anchor_map["R5"][1])
    s3b_R170 = analyze_s3b_family("S3b_R170", 170, anchor_map["R170"][1])
    s3b_nl_summary = []
    for name, d, w7_int in ANCHORS:
        s3a = analyze_s3b_family(f"S3b_{name}", d, w7_int)
        s3b_nl_summary.append({
            "name": name,
            "d0": d,
            "single_max_rate": s3a["single_rates"][0]["rate"],
            "prod12_lb_rate": s3a["prod12"]["best_lb_rate"],
            "lyap_ub_rate": s3a["lyapunov_ub"]["rate_ub"],
            "lp1_ub_rate": s3a["conic_lp1_ub"]["rate_ub"],
            "lp2_ub_rate": s3a["conic_lp2_ub"]["rate_ub"],
            "nl_stationary_limit": s3a["nl_stationary_limit"],
            "nl_greedy_limit": s3a["nl_greedy_limit"],
            "exact_int_checks": s3a["exact_int_checks"],
        })
        print(
            f"[S3b] {name:6s} d0={d:3d} | single={s3a['single_rates'][0]['rate']:.8f} | "
            f"prod12={s3a['prod12']['best_lb_rate']:.8f} | lp1={s3a['conic_lp1_ub']['rate_ub']:.8f} | "
            f"nl_stat={s3a['nl_stationary_limit']:.8f} | nl_greedy={s3a['nl_greedy_limit']:.8f}"
        )

    # Flag if anything strictly exceeds C24A_RECORD
    any_beat = (
        g2_R5["prod_top8"]["best_lb_rate"] > C24A_RECORD
        or g2_R170["prod_top8"]["best_lb_rate"] > C24A_RECORD
        or s3b_R5["prod12"]["best_lb_rate"] > C24A_RECORD
        or s3b_R170["prod12"]["best_lb_rate"] > C24A_RECORD
        or any(r["nl_greedy_limit"] > C24A_RECORD for r in s3b_nl_summary)
    )

    elapsed = time.perf_counter() - t0
    payload = {
        "theta_C7": THETA_C7,
        "c23_record": C23_RECORD,
        "c24a_record": C24A_RECORD,
        "elapsed_sec": round(elapsed, 3),
        "any_rate_beats_c24a": bool(any_beat),
        "n_gamma2_harvested": len(harvested),
        "n_gamma2_non_triangular_colB_offdiag": n_non_tri,
        "lovasz_ceilings": ceilings,
        "gamma2_R5": g2_R5,
        "gamma2_R170": g2_R170,
        "s3b_R5": s3b_R5,
        "s3b_R170": s3b_R170,
        "s3b_all_anchors_summary": s3b_nl_summary,
    }
    OUT_PATH.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n")
    print(f"[DONE] Wrote {OUT_PATH} in {elapsed:.2f}s | any_beat_c24a={any_beat}")


if __name__ == "__main__":
    main()
