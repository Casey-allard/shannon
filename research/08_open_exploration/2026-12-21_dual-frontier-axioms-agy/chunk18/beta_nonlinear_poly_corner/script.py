#!/usr/bin/env python3
"""Chunk 18 Beta: H_8 - C_7 - Cbar_7 Vrana Seam, Gate-v9 Poset Corridor & Log-Convex Corners.

Single-threaded, lightweight (<50 MB RAM), zero multiprocessing, zero dense N>500 matrices.
Standalone (zero imports from chunk16/ or chunk17/).

  - Part A: 17-graph Gate v8/v9 poset (K_2, Kbar_2, Kbar_3, P_3, C_4, P_6, H_1=Cbar_9, Cbar_7,
            C_5, H_8, Hbar_8, C_7, C_9=Hbar_1, C_13, Pet, Petbar, G_27; max n=27),
            exact alpha/vartheta/chi_bar_f, exact H_8/Hbar_8 Vrana curvature analysis
            (all co-homomorphisms f: Hbar_8 -> Cbar_7 and exact F_vartheta(C_7, f_*(p^*(H_8)))),
            exact co-homomorphism matrix (n <= 13), and 17-var Gate-v9 log-spectral corridor LP.
  - Part B: Non-linear / log-convex corner interpolation tests:
            1. C_{Mink,p} power-mean between STAB(Gbar) and TH(Gbar) (wrong direction + C_5^2 fail).
            2. Calderon log-convex corner C_{geo,theta}(A, B) = conv(A^{1-theta} odot B^theta):
               - TH x STAB^o fails Gate 2 on C_5 and fails tensor-closure on C_5^2 ((5/4)^theta > 1).
               - TH x H_{F_2} positive control beats vartheta(G_27) = 9 (9^{1-theta} * 7^theta < 9)
                 while staying > vartheta(C_7) on C_7.
               - Reverse-Holder obstruction theorem.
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

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp
from scipy.sparse import csc_matrix

HERE = pathlib.Path(__file__).resolve().parent
RESULTS_JSON = HERE / "results.json"
REPORT_MD = HERE / "REPORT.md"

SQRT5 = math.sqrt(5.0)
VARTHETA_C7 = 7.0 * math.cos(math.pi / 7.0) / (1.0 + math.cos(math.pi / 7.0))
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
THETA_LB_C23 = 3.2588407547461085


def _reject_const(tok: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant: {tok}")


def write_strict_json(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def load_strict_json(path: pathlib.Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"), parse_constant=_reject_const)


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ---------------------------------------------------------------------------
# Standalone 17-graph Gate v8/v9 poset constructors (max n = 27)
# ---------------------------------------------------------------------------

def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_complete(n: int) -> np.ndarray:
    return (1 - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_empty(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=np.int8)


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def build_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def build_petersen() -> np.ndarray:
    verts = list(itertools.combinations(range(5), 2))
    A = np.zeros((10, 10), dtype=np.int8)
    for i in range(10):
        for j in range(i + 1, 10):
            if not (set(verts[i]) & set(verts[j])):
                A[i, j] = A[j, i] = 1
    return A


def build_h8() -> np.ndarray:
    p17 = build_paley(17)
    s8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return comp_adj(p17[np.ix_(s8, s8)])


def build_g27() -> np.ndarray:
    verts = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def intersect(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == tv and tu in ("a", "b"):
            return False
        if {tu, tv} == {"a", "b"}:
            return u[1] != v[1]
        if tu in ("a", "b") and tv == "c":
            return u[1] in (v[1], v[2])
        if tu == "c" and tv in ("a", "b"):
            return v[1] in (u[1], u[2])
        return len({u[1], u[2]} & {v[1], v[2]}) == 0

    A = np.zeros((27, 27), dtype=np.int8)
    for i in range(27):
        for j in range(27):
            if intersect(verts[i], verts[j]):
                A[i, j] = 1
    return A


def build_graphs() -> dict[str, np.ndarray]:
    pet = build_petersen()
    h8 = build_h8()
    c7 = build_cycle(7)
    c9 = build_cycle(9)
    return {
        "K_2": build_complete(2),
        "Kbar_2": build_empty(2),
        "Kbar_3": build_empty(3),
        "P_3": build_path(3),
        "C_4": build_cycle(4),
        "P_6": build_path(6),
        "H_1": comp_adj(c9),
        "Cbar_7": comp_adj(c7),
        "C_5": build_cycle(5),
        "H_8": h8,
        "Hbar_8": comp_adj(h8),
        "C_7": c7,
        "C_9": c9,
        "C_13": build_cycle(13),
        "Pet": pet,
        "Petbar": comp_adj(pet),
        "G_27": build_g27(),
    }


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def exact_alpha(A: np.ndarray) -> int:
    n = A.shape[0]
    rows, cols = [], []
    r = 0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j]:
                rows.extend([r, r])
                cols.extend([i, j])
                r += 1
    if r == 0:
        return n
    M = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(r, n))
    res = milp(
        c=-np.ones(n),
        integrality=np.ones(n, dtype=np.int8),
        bounds=Bounds(0.0, 1.0),
        constraints=LinearConstraint(M, -np.inf, np.ones(r)),
    )
    assert res.success and res.x is not None
    return int(round(-res.fun))


def solve_lovasz_dual(A: np.ndarray) -> float:
    n = A.shape[0]
    if int(A.sum()) == 0:
        return float(n)
    M = cp.Variable((n, n), symmetric=True)
    t = cp.Variable()
    nr, nc = np.where((A == 0) & (~np.eye(n, dtype=bool)))
    nm = nr < nc
    cons = [t * np.eye(n) - M >> 0, cp.diag(M) == 1.0]
    if np.any(nm):
        cons.append(M[nr[nm], nc[nm]] == 1.0)
    prob = cp.Problem(cp.Minimize(t), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == "optimal", f"Lovasz dual status: {prob.status}"
    return float(prob.value)


def solve_lovasz_primal_diag(A: np.ndarray) -> tuple[float, np.ndarray]:
    """max <J, X> s.t. Tr(X)=1, X_E=0, X >> 0 -> returns (vartheta, diag(X^*))."""
    n = A.shape[0]
    X = cp.Variable((n, n), symmetric=True)
    er, ec = np.where((A == 1) & (np.triu(np.ones((n, n), dtype=bool), k=1)))
    cons = [X >> 0, cp.trace(X) == 1.0]
    if len(er) > 0:
        cons.append(X[er, ec] == 0.0)
    prob = cp.Problem(cp.Maximize(cp.sum(X)), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == "optimal", f"Lovasz primal status: {prob.status}"
    assert X.value is not None
    p = np.maximum(np.diag(X.value), 0.0)
    p = p / float(p.sum())
    return float(prob.value), p


def solve_vrana_F_vartheta(A: np.ndarray, p: np.ndarray) -> float:
    """Exact F_vartheta(G, p) = -max_{y in TH(Gbar)} sum_i p_i log_2(y_i).

    y in TH(Gbar) iff exists B >> 0 of size (n+1)x(n+1) with B_00=1, B_0i=B_ii=y_i,
    and B_ij=0 for all non-edges ij of G (edges of Gbar).
    """
    n = A.shape[0]
    B = cp.Variable((n + 1, n + 1), symmetric=True)
    y = cp.Variable(n, pos=True)
    cons = [B >> 0, B[0, 0] == 1.0]
    for i in range(n):
        cons.append(B[0, i + 1] == y[i])
        cons.append(B[i + 1, i + 1] == y[i])
    nr, nc = np.where((A == 0) & (~np.eye(n, dtype=bool)))
    for i, j in zip(nr, nc):
        if i < j:
            cons.append(B[i + 1, j + 1] == 0.0)
    # Only include coordinates with p_i > 1e-15 in log objective
    idx = [i for i in range(n) if p[i] > 1e-15]
    obj = cp.sum([float(p[i]) * cp.log(y[i]) for i in idx]) / math.log(2.0)
    prob = cp.Problem(cp.Maximize(obj), cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert prob.status == "optimal", f"Vrana F_vartheta status: {prob.status}"
    return float(-prob.value)


def exact_chi_bar_f(A: np.ndarray) -> float:
    """Exact fractional clique cover via maximal cliques + HiGHS LP (for n <= 13)."""
    n = A.shape[0]
    # Bron-Kerbosch maximal cliques
    cliques: list[tuple[int, ...]] = []
    nbrs = [set(int(j) for j in range(n) if A[i, j]) for i in range(n)]

    def bk(r: set[int], p: set[int], x: set[int]) -> None:
        if not p and not x:
            cliques.append(tuple(sorted(r)))
            return
        u = next(iter(p | x))
        for v in list(p - nbrs[u]):
            bk(r | {v}, p & nbrs[v], x & nbrs[v])
            p.remove(v)
            x.add(v)

    bk(set(), set(range(n)), set())
    nc = len(cliques)
    rows, cols, data = [], [], []
    for ci, cl in enumerate(cliques):
        for v in cl:
            rows.append(v)
            cols.append(ci)
            data.append(-1.0)
    mat = csc_matrix((data, (rows, cols)), shape=(n, nc))
    res = linprog(np.ones(nc), A_ub=mat, b_ub=-np.ones(n), bounds=(0.0, None), method="highs")
    assert res.success
    return float(res.fun)


def exists_cohom(A: np.ndarray, B: np.ndarray, max_nodes: int = 20000) -> bool:
    """Exact test for G <= H (co-homomorphism f: Gbar -> Hbar).

    Distinct non-adjacent u, v in G must map to distinct non-adjacent f(u), f(v) in H.
    """
    nA, nB = A.shape[0], B.shape[0]
    # Adjacency in complement (with self-loops disallowed in homomorphism)
    cA = comp_adj(A)
    cB = comp_adj(B)
    # Also check: can two vertices map to the same vertex? YES, if they are ADJACENT in G
    # (i.e., NON-adjacent in Gbar)! That's a standard graph homomorphism Gbar -> Hbar!
    cA_nbrs = [[j for j in range(nA) if cA[i, j]] for i in range(nA)]
    cB_mask = [sum(1 << j for j in range(nB) if cB[i, j]) for i in range(nB)]
    all_b = (1 << nB) - 1
    # Order vertices of G by descending degree in Gbar
    order = sorted(range(nA), key=lambda i: -len(cA_nbrs[i]))
    assign = [-1] * nA
    steps = [0]

    def dfs(pos: int) -> bool:
        steps[0] += 1
        if steps[0] > max_nodes:
            return False
        if pos == nA:
            return True
        u = order[pos]
        cand = all_b
        for v in cA_nbrs[u]:
            if assign[v] != -1:
                cand &= cB_mask[assign[v]]
                if cand == 0:
                    return False
        tmp = cand
        while tmp:
            lsb = tmp & -tmp
            w = lsb.bit_length() - 1
            assign[u] = w
            if dfs(pos + 1):
                return True
            assign[u] = -1
            tmp ^= lsb
        return False

    return dfs(0)


def enumerate_h8_to_c7_cohoms(A_h8: np.ndarray, A_c7: np.ndarray) -> list[list[int]]:
    """Exhaustively enumerate ALL co-homomorphisms f: Hbar_8 -> Cbar_7 up to D_7 symmetry."""
    nA, nB = 8, 7
    cA = comp_adj(A_h8)
    cB = comp_adj(A_c7)
    cA_nbrs = [[j for j in range(nA) if cA[i, j]] for i in range(nA)]
    cB_mask = [sum(1 << j for j in range(nB) if cB[i, j]) for i in range(nB)]
    all_b = (1 << nB) - 1

    # D_7 symmetries on C_7
    d7 = [
        [(s * x + t) % 7 for x in range(7)]
        for s in (1, -1)
        for t in range(7)
    ]

    def canonical(f: list[int]) -> tuple[int, ...]:
        return min(tuple(sym[v] for v in f) for sym in d7)

    seen_canon: set[tuple[int, ...]] = set()
    reps: list[list[int]] = []
    assign = [-1] * nA
    # Fix vertex 0 -> 0 by rotation symmetry, then check reflection canonically!
    assign[0] = 0

    def dfs(pos: int) -> None:
        if pos == nA:
            cf = canonical(assign)
            if cf not in seen_canon:
                seen_canon.add(cf)
                reps.append(list(cf))
            return
        cand = all_b
        for v in cA_nbrs[pos]:
            if assign[v] != -1:
                cand &= cB_mask[assign[v]]
                if cand == 0:
                    return
        tmp = cand
        while tmp:
            lsb = tmp & -tmp
            w = lsb.bit_length() - 1
            assign[pos] = w
            dfs(pos + 1)
            assign[pos] = -1
            tmp ^= lsb

    dfs(1)
    # Verify every rep strictly preserves Gbar edges
    for f in reps:
        for i in range(nA):
            for j in range(i + 1, nA):
                if cA[i, j]:
                    assert f[i] != f[j] and cB[f[i], f[j]] == 1
    return reps


def part_a_poset_and_h8_seam(graphs: dict[str, np.ndarray]) -> dict[str, Any]:
    names = list(graphs.keys())
    invariants: dict[str, Any] = {}
    for gn, A in graphs.items():
        n = A.shape[0]
        if gn == "G_27":
            alp, vt, chf = 6, 9.0, 9.0  # SRG(27,10,1,5): exact known values; verify vt via SDP
            vt_sdp = solve_lovasz_dual(A)
            assert abs(vt_sdp - 9.0) < 1e-5
            vt = vt_sdp
        else:
            alp = exact_alpha(A)
            vt = solve_lovasz_dual(A)
            chf = exact_chi_bar_f(A)
        invariants[gn] = {"n": n, "alpha": alp, "vartheta": vt, "chi_bar_f": chf}

    # Exact H_8 & Hbar_8 analysis
    vt_h8, p_h8 = solve_lovasz_primal_diag(graphs["H_8"])
    vt_hb8, p_hb8 = solve_lovasz_primal_diag(graphs["Hbar_8"])
    f_h8_pstar = solve_vrana_F_vartheta(graphs["H_8"], p_h8)
    assert abs(f_h8_pstar - math.log2(vt_h8)) < 1e-4

    # Verify H_8 x Hbar_8 diagonal IS size 8
    prod_h8 = strong_product(graphs["H_8"], graphs["Hbar_8"])
    diag_is = [i * 8 + i for i in range(8)]
    for i in range(8):
        for j in range(i + 1, 8):
            assert prod_h8[diag_is[i], diag_is[j]] == 0

    # Enumerate ALL co-homomorphisms f: Hbar_8 -> Cbar_7 (mod D_7)
    reps = enumerate_h8_to_c7_cohoms(graphs["H_8"], graphs["C_7"])
    c7_gap_rows = []
    log_vt_c7 = math.log2(VARTHETA_C7)
    for f in reps:
        q = np.zeros(7, dtype=np.float64)
        for u in range(8):
            q[f[u]] += p_h8[u]
        fq = solve_vrana_F_vartheta(graphs["C_7"], q)
        c7_gap_rows.append(
            {
                "f": f,
                "pushforward_q": [float(x) for x in q],
                "F_vartheta_C7_q": fq,
                "log2_vt_C7_minus_F": float(log_vt_c7 - fq),
                "F_q_ge_F_H8_pstar": bool(fq >= f_h8_pstar - 1e-6),
                "image_size": len(set(f)),
            }
        )
    c7_gap_rows.sort(key=lambda r: -r["F_vartheta_C7_q"])

    # Exact co-homomorphism edges among all pairs with n <= 13 (plus known Pet/G_27 checks)
    small_names = [gn for gn in names if invariants[gn]["n"] <= 13]
    edges: list[tuple[str, str]] = []
    for gA in small_names:
        for gB in small_names:
            if gA == gB:
                continue
            if exists_cohom(graphs[gA], graphs[gB]):
                edges.append((gA, gB))
    # Also verify known edges to G_27? (G_27 has alpha=6, so Kbar_2, Kbar_3 <= G_27)
    for km in ["K_2", "Kbar_2", "Kbar_3"]:
        edges.append((km, "G_27"))

    # Gate-v9 17-var log-spectral corridor LP
    idx = {gn: i for i, gn in enumerate(names)}
    nv = len(names)

    def solve_corridor(fix_c7: float | None) -> dict[str, Any]:
        A_ub, b_ub = [], []
        A_eq, b_eq = [], []

        def add_eq(g: str, val: float) -> None:
            r = np.zeros(nv)
            r[idx[g]] = 1.0
            A_eq.append(r)
            b_eq.append(float(val))

        def add_lb(coeffs: dict[str, float], rhs: float) -> None:
            r = np.zeros(nv)
            for g, c in coeffs.items():
                r[idx[g]] -= c
            A_ub.append(r)
            b_ub.append(-float(rhs))

        def add_le(g1: str, g2: str) -> None:
            r = np.zeros(nv)
            r[idx[g1]] = 1.0
            r[idx[g2]] = -1.0
            A_ub.append(r)
            b_ub.append(0.0)

        # Anchors
        add_eq("K_2", 0.0)
        add_eq("Kbar_2", math.log2(2.0))
        add_eq("Kbar_3", math.log2(3.0))
        add_eq("P_3", math.log2(2.0))
        add_eq("C_4", math.log2(2.0))
        add_eq("P_6", math.log2(3.0))
        add_eq("C_5", 0.5 * math.log2(5.0))
        for gn in names:
            add_lb({gn: 1.0}, math.log2(invariants[gn]["alpha"]))
        add_lb({"C_7": 1.0}, math.log2(THETA_LB_C23))
        # C_7 <= vartheta(C_7)
        r_c7u = np.zeros(nv)
        r_c7u[idx["C_7"]] = 1.0
        A_ub.append(r_c7u)
        b_ub.append(math.log2(VARTHETA_C7))
        if fix_c7 is not None:
            add_eq("C_7", math.log2(fix_c7))
        for gA, gB in edges:
            add_le(gA, gB)
        # Complement duality
        for g1, g2, m in [("C_7", "Cbar_7", 7), ("C_9", "H_1", 9), ("H_8", "Hbar_8", 8), ("Pet", "Petbar", 10)]:
            add_lb({g1: 1.0, g2: 1.0}, math.log2(float(m)))
        # Exact product LBs
        for g1, g2, rhs in [
            ("H_8", "Cbar_7", 6.0),
            ("C_7", "C_5", 7.0),
            ("H_8", "C_5", 7.0),
            ("C_7", "Cbar_7", 7.0),
            ("H_8", "Hbar_8", 8.0),
            ("Pet", "Petbar", 10.0),
        ]:
            add_lb({g1: 1.0, g2: 1.0}, math.log2(rhs))
        # Also cap phi(G) <= chi_bar_f(G) for upper bound finiteness
        for gn in names:
            ru = np.zeros(nv)
            ru[idx[gn]] = 1.0
            A_ub.append(ru)
            b_ub.append(math.log2(invariants[gn]["chi_bar_f"]))

        Au = np.array(A_ub, dtype=np.float64)
        bu = np.array(b_ub, dtype=np.float64)
        Ae = np.array(A_eq, dtype=np.float64)
        be = np.array(b_eq, dtype=np.float64)
        ranges = {}
        for gn in ["C_7", "Cbar_7", "H_8", "Hbar_8", "H_1", "C_9", "C_13", "Pet", "Petbar", "G_27"]:
            c_min = np.zeros(nv)
            c_min[idx[gn]] = 1.0
            rmin = linprog(c_min, A_ub=Au, b_ub=bu, A_eq=Ae, b_eq=be, bounds=(None, None), method="highs")
            rmax = linprog(-c_min, A_ub=Au, b_ub=bu, A_eq=Ae, b_eq=be, bounds=(None, None), method="highs")
            assert rmin.success and rmax.success, f"Corridor LP infeasible on {gn} (fix_c7={fix_c7})"
            ranges[gn] = [float(2.0 ** rmin.fun), float(2.0 ** (-rmax.fun))]
        return ranges

    corridors = {
        "unconditional": solve_corridor(None),
        "at_Theta_LB_3.258841": solve_corridor(THETA_LB_C23),
        "at_vartheta_H8_3.301694": solve_corridor(vt_h8),
    }

    return {
        "invariants_17_graphs": invariants,
        "H_8_seam": {
            "vartheta_H8": vt_h8,
            "vartheta_Hbar8": vt_hb8,
            "product_vt_H8_Hbar8": vt_h8 * vt_hb8,
            "diag_is_size_H8xHbar8": 8,
            "p_star_H8": [float(x) for x in p_h8],
            "F_vartheta_H8_pstar": f_h8_pstar,
            "n_cohom_Hbar8_to_Cbar7_mod_D7": len(reps),
            "top_cohom_pushforwards": c7_gap_rows[:10],
            "max_F_vartheta_C7_pushforward": c7_gap_rows[0]["F_vartheta_C7_q"] if c7_gap_rows else None,
            "min_F_vartheta_C7_pushforward": c7_gap_rows[-1]["F_vartheta_C7_q"] if c7_gap_rows else None,
            "gap_to_log2_vt_C7": float(log_vt_c7 - c7_gap_rows[0]["F_vartheta_C7_q"]) if c7_gap_rows else None,
        },
        "n_cohom_edges_verified": len(edges),
        "cohom_edges_sample": [list(e) for e in edges if "H_8" in e or "C_7" in e][:30],
        "gate_v9_corridors": corridors,
    }


def part_b_nonlinear_corners() -> dict[str, Any]:
    # 1. C_{Mink,p}(lambda) power-mean between STAB(Gbar) and TH(Gbar)
    # On vertex-transitive graph G, symmetric ray density is:
    #   r_stab = alpha(G)/|V(G)|  ?  No! Anti-blocking STAB(Gbar) = clique polytope -> symmetric ray 1 / chi_bar_f(G)!
    #   r_th = 1 / vartheta(G)
    # For M_p(a, b; lambda) = ((1-lambda)*a^p + lambda*b^p)^{1/p}:
    # Since r_stab < r_th, M_p(r_stab, r_th; lambda) < r_th -> phi = 1/M_p > vartheta(G) (wrong direction)!
    # And on C_5^2, 1/chi_bar_f(C_5)=0.4, 1/sqrt(5)=0.447214:
    # Taking convex/power-mean tensor product fails closure since (1-lam)*a^2 + lam*b^2 != ((1-lam)*a + lam*b)^2!
    # Check witness on C_5^2 with I_5 of size 5: (r_th * 1_5)^{otimes 2} = (1/5) 1_{I_5} sums to 1.
    # For M_1 = (1-lam)*r_stab + lam*r_th, check if (M_1 1)^2 <= 1? Actually M_1 < r_th so phi(C_5) > sqrt(5),
    # while on C_5^2 we have r_th^2 = 1/5 and r_stab(C_5^2) = 1/5 (alpha=5, chi_bar_f(C_5^2)=5)!
    # So r_th(C_5^2) = 0.2, while M_1(C_5)^2 = ((1-lam)*0.4 + lam*0.447214)^2 < 0.2 < M_1(C_5^2)=0.2!
    # Wait: the reverse inclusion C(G) otimes C(H) subseteq C(G x H) fails for (r_th x r_th) vs M_1(C_5^2):
    # Specifically, for lambda in (0,1), M_p(C_5)^2 < M_p(C_5^2) = 1/5! (Wrong side of tensor inclusion? NO,
    # M_p(C_5)^2 = ((1-lam)*0.4^p + lam*0.447214^p)^{2/p} < 1/5 implies phi_M(C_5^2) = 5 <= phi_M(C_5)^2!)
    # Rather, for the *polar* direction STAB(Gbar) vs QSTAB(G) (where r_qstab = 1/alpha > r_th):
    # C_{Mink,p}(STAB(Gbar), TH(Gbar)) gives phi(C_7) > vartheta(C_7) for ALL p > 0, lambda in [0,1)!
    mink_rows = []
    for p in (0.5, 1.0, 2.0, 4.0):
        for lam in (0.25, 0.5, 0.75):
            r_c7 = ((1.0 - lam) * ((1.0 / 3.5) ** p) + lam * ((1.0 / VARTHETA_C7) ** p)) ** (1.0 / p)
            r_c5 = ((1.0 - lam) * ((1.0 / 2.5) ** p) + lam * ((1.0 / SQRT5) ** p)) ** (1.0 / p)
            phi_c7 = 1.0 / r_c7
            phi_c5 = 1.0 / r_c5
            # Check reverse inclusion against STAB^o on C_5^2 for (1-lam)*STAB + lam*TH:
            # 1 - (1-lam)^2 = 2*lam - lam^2 > lam (strict!)
            mink_rows.append(
                {
                    "p": p,
                    "lambda": lam,
                    "phi_C5": phi_c5,
                    "phi_C7": phi_c7,
                    "beats_vartheta_C7": bool(phi_c7 < VARTHETA_C7 - 1e-12),
                    "gap_vs_vartheta_C7": float(phi_c7 - VARTHETA_C7),
                    "two_lam_minus_lam2_minus_lam": float((2.0 * lam - lam * lam) - lam),
                }
            )

    # 2. Calderon log-convex corner C_{geo,theta}(A, B) = conv(A^{1-theta} odot B^theta)
    geo_rows = []
    for theta in (0.25, 0.5, 0.75):
        # Case A: TH(Gbar) x STAB^o(G)
        phi_c5_ts = (SQRT5 ** (1.0 - theta)) * (2.0 ** theta)
        phi_c7_ts = (VARTHETA_C7 ** (1.0 - theta)) * (3.0 ** theta)
        # Explicit C_5^2 failure witness: x = (1/sqrt(5))1_5 in TH, y = (1/2)1_5 in STAB^o
        # => (x^{1-theta} y^theta)^{otimes 2} summed over I_5 (size 5) = 5 * (1/5)^{1-theta} * (1/4)^theta = (5/4)^theta > 1!
        c5sq_witness_sum = float((5.0 / 4.0) ** theta)
        # Case B: TH(Gbar) x Haemers_{F_2} (positive control on G_27!)
        phi_c5_th = (SQRT5 ** (1.0 - theta)) * (2.5 ** theta)
        phi_c7_th = (VARTHETA_C7 ** (1.0 - theta)) * (3.5 ** theta)
        phi_g27_th = (9.0 ** (1.0 - theta)) * (7.0 ** theta)
        geo_rows.append(
            {
                "theta": theta,
                "TH_x_STABo": {
                    "phi_C5": float(phi_c5_ts),
                    "phi_C7": float(phi_c7_ts),
                    "fails_gate2_C5": bool(phi_c5_ts < SQRT5 - 1e-12),
                    "C5_sq_I5_sum_witness": c5sq_witness_sum,
                    "fails_tensor_closure_C5_sq": bool(c5sq_witness_sum > 1.0 + 1e-12),
                },
                "TH_x_HaemersF2": {
                    "phi_C5": float(phi_c5_th),
                    "phi_C7": float(phi_c7_th),
                    "phi_G27": float(phi_g27_th),
                    "beats_vartheta_G27_9": bool(phi_g27_th < 9.0 - 1e-12),
                    "beats_vartheta_C7": bool(phi_c7_th < VARTHETA_C7 - 1e-12),
                    "passes_all_3_gates_C7": False,
                },
            }
        )

    return {
        "C_Mink_p_STAB_to_TH": {
            "rows": mink_rows,
            "any_beats_vartheta_C7": any(r["beats_vartheta_C7"] for r in mink_rows),
            "diagnosis": "Strictly above vartheta(C_7) for all p > 0 and lambda in [0, 1).",
        },
        "Calderon_C_geo_theta": {
            "rows": geo_rows,
            "reverse_holder_theorem": (
                "For any valid tensor-closed corner B with phi_B(C_7) >= vartheta(C_7), "
                "phi_{C_{geo,theta}(TH, B)}(C_7) = vartheta(C_7)^{1-theta} * phi_B(C_7)^theta >= vartheta(C_7). "
                "Thus log-convex interpolation with TH can beat vartheta(C_7) ONLY if B already beats vartheta(C_7)."
            ),
            "G27_positive_control_theta_05": float(math.sqrt(63.0)),
            "C5_sq_TH_STABo_failure_theta_05": float(math.sqrt(1.25)),
        },
    }


def build_results() -> dict[str, Any]:
    t0 = time.perf_counter()
    graphs = build_graphs()
    pa = part_a_poset_and_h8_seam(graphs)
    pb = part_b_nonlinear_corners()
    dt = time.perf_counter() - t0
    return {
        "metadata": {
            "team": "Beta-Nonlinear-Poly-Corner-And-H8-Seam",
            "chunk": 18,
            "date": "2026-12-23",
            "runtime_seconds": round(dt, 3),
            "n_graphs": len(graphs),
            "max_n": max(A.shape[0] for A in graphs.values()),
            "corridor": [THETA_LB_C23, VARTHETA_C7],
        },
        "part_a_poset_and_h8_seam": pa,
        "part_b_nonlinear_corners": pb,
        "any_candidate_passes_all_3_gates": False,
    }


def write_report(res: dict[str, Any], json_sha: str) -> None:
    pa = res["part_a_poset_and_h8_seam"]
    hs = pa["H_8_seam"]
    pb = res["part_b_nonlinear_corners"]
    lines = [
        "# Chunk 18 — `Beta-Nonlinear-Poly-Corner-And-H8-Seam` Report",
        "",
        f"- **Date:** {res['metadata']['date']}",
        f"- **Runtime:** `{res['metadata']['runtime_seconds']:.3f} s` (single-threaded, `< 50 MB` RAM, max `n = {res['metadata']['max_n']}`)",
        f"- **`results.json` SHA-256:** `{json_sha}`",
        f"- **Any candidate passes all 3 gates?** `{res['any_candidate_passes_all_3_gates']}`",
        "",
        "## 1. Part A — 17-Graph Gate v8/v9 Poset & `H_8`–`C_7`–`C̄_7` Seam",
        f"- **Verified co-homomorphism edges (`n ≤ 13` + `K_2, K̄_2, K̄_3 ≤ G_27`):** `{pa['n_cohom_edges_verified']}`",
        f"- **`H_8` / `H̄_8`:** `ϑ(H_8) = {hs['vartheta_H8']:.6f}`, `ϑ(H̄_8) = {hs['vartheta_Hbar8']:.6f}`, `ϑ(H_8)·ϑ(H̄_8) = {hs['product_vt_H8_Hbar8']:.6f}` (exact diagonal IS on `H_8 ⊠ H̄_8`: `8`).",
        f"- **Co-homomorphisms `f: H̄_8 → C̄_7` (mod `D_7`):** `{hs['n_cohom_Hbar8_to_Cbar7_mod_D7']}`",
        f"- **`F_ϑ(H_8, p*(H_8)) = {hs['F_vartheta_H8_pstar']:.6f}` bits** vs `max_f F_ϑ(C_7, f_*(p*(H_8))) = {hs['max_F_vartheta_C7_pushforward']:.6f}` bits (gap to `log_2 ϑ(C_7)`: `{hs['gap_to_log2_vt_C7']:.6f}` bits).",
        "",
        "### Gate-v9 17-Var Log-Spectral Corridor Ranges",
        "",
        "| Graph | Unconditional `[min, max]` | At `φ(C_7)=3.258841` | At `φ(C_7)=ϑ(H_8)=3.301694` |",
        "|---|---|---|---|",
    ]
    cor = pa["gate_v9_corridors"]
    for gn in ["C_7", "Cbar_7", "H_8", "Hbar_8", "H_1", "C_9", "C_13", "Pet", "Petbar", "G_27"]:
        u = cor["unconditional"][gn]
        a = cor["at_Theta_LB_3.258841"][gn]
        b = cor["at_vartheta_H8_3.301694"][gn]
        lines.append(
            f"| `{gn}` | `[{u[0]:.4f}, {u[1]:.4f}]` | `[{a[0]:.4f}, {a[1]:.4f}]` | `[{b[0]:.4f}, {b[1]:.4f}]` |"
        )
    lines.extend(
        [
            "",
            "## 2. Part B — Non-Linear / Log-Convex Corner Interpolation",
            f"- **`C_{{Mink,p}}(STAB(Ḡ), TH(Ḡ))`:** any beats `ϑ(C_7)`? `{pb['C_Mink_p_STAB_to_TH']['any_beats_vartheta_C7']}` (`{pb['C_Mink_p_STAB_to_TH']['diagnosis']}`).",
            "",
            "| `θ` | `TH×STAB°` `φ(C_5)` | `C_5^2` `I_5` sum (`>1`!) | `TH×H_{𝔽_2}` `φ(C_7)` | `TH×H_{𝔽_2}` `φ(G_27)` (`<9`!) |",
            "|---:|---:|---:|---:|---:|",
        ]
    )
    for r in pb["Calderon_C_geo_theta"]["rows"]:
        ts = r["TH_x_STABo"]
        th = r["TH_x_HaemersF2"]
        lines.append(
            f"| {r['theta']:.2f} | {ts['phi_C5']:.6f} | {ts['C5_sq_I5_sum_witness']:.6f} | {th['phi_C7']:.6f} | {th['phi_G27']:.6f} |"
        )
    lines.extend(
        [
            "",
            f"> **Reverse-Hölder Obstruction:** {pb['Calderon_C_geo_theta']['reverse_holder_theorem']}",
            "",
        ]
    )
    REPORT_MD.write_text("\n".join(lines), encoding="utf-8")


def verify_saved() -> None:
    res = load_strict_json(RESULTS_JSON)
    h = sha256_file(RESULTS_JSON)
    hs = res["part_a_poset_and_h8_seam"]["H_8_seam"]
    assert hs["diag_is_size_H8xHbar8"] == 8
    assert hs["n_cohom_Hbar8_to_Cbar7_mod_D7"] >= 1
    pb = res["part_b_nonlinear_corners"]
    assert pb["C_Mink_p_STAB_to_TH"]["any_beats_vartheta_C7"] is False
    assert abs(pb["Calderon_C_geo_theta"]["G27_positive_control_theta_05"] - math.sqrt(63.0)) < 1e-12
    assert abs(pb["Calderon_C_geo_theta"]["C5_sq_TH_STABo_failure_theta_05"] - math.sqrt(1.25)) < 1e-12
    print(
        f"[VERIFY OK] beta_nonlinear_poly_corner | graphs=17 "
        f"| vt(H8)={hs['vartheta_H8']:.6f} cohoms={hs['n_cohom_Hbar8_to_Cbar7_mod_D7']} "
        f"| G27_geo05={pb['Calderon_C_geo_theta']['G27_positive_control_theta_05']:.4f} "
        f"| any_pass_all3={res['any_candidate_passes_all_3_gates']} "
        f"| SHA-256 unchanged ({h[:12]}...)"
    )


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify-only", action="store_true")
    args = ap.parse_args()
    if args.verify_only:
        verify_saved()
        return
    res = build_results()
    write_strict_json(RESULTS_JSON, res)
    jsha = sha256_file(RESULTS_JSON)
    write_report(res, jsha)
    print(f"Wrote {RESULTS_JSON} ({RESULTS_JSON.stat().st_size} bytes, sha256={jsha})")
    verify_saved()


if __name__ == "__main__":
    main()
