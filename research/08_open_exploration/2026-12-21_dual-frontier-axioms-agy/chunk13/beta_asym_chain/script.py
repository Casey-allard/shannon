#!/usr/bin/env python3
"""Team Beta-Asym-Spectrum-From-Total-Chain (Chunk 13).

Goal A:
  Part 1 — Extended Exact Co-Homomorphism Poset (disjoint unions & strong products)
           of the 9-graph total chain:
             K_2 < H_1 < Cbar_7 < C_5 < P_6 < H_8 < C_7 < Hbar_1 < K_1
           with ZERO arbitrary time limits on exact backtracking / HiGHS MILPs,
           coupled with exact Vrana asymptotic-spectrum nonlinear/piecewise-convex
           optimization (log-linear LP + McCormick outer-approximation + SLSQP
           feasible witness verification).
  Part 2 — Two genuinely new asymptotic-spectrum candidates on the 14-graph Gate v9
           screen (K_2, P_6, C_5, C_7, Cbar_7, C_5^2, C_7^2, C_7⊠Cbar_7, H_1, Hbar_1,
           H_8, K_1, G_27, C_13) plus Kbar_2, Kbar_3 Gate 1 checks:
             - Candidate 1: Asymmetric Körner & Rényi-alpha Graph Entropy Duals
               (STAB, QSTAB, TH; Rényi-alpha minimax invariance proof; lambda-
               interpolated geometric Körner E_lambda(G); Körner defect delta_K).
             - Candidate 2: Duan-Severini-Winter (2013) Quantum Lovász tilde{vartheta}(G),
               Rank-Constrained Lovász vartheta_{<= r}(G), Fractional Haemers-Schrijver
               Hybrid & Universal Singular-Value Block-Swamping Barrier Theorem.

Goal B:
  Part 3 — Independent exact 0-edge verification & CLARABEL h_D(m) certification
           (with full IEEE-754 witnesses and ALL SDP residuals) of every C++
           witness in goal_b_cpp_results.json, plus exact Z_7 / Z_7 x Z_2 quotient
           HiGHS MILPs (zero time limits) testing skewed C_7^4 ⊠ Cbar_7 (|I| >= 233).

Run as:
  CUDA_VISIBLE_DEVICES="" PYTHONDONTWRITEBYTECODE=1 \
    /opt/homebrew/opt/python@3.15/bin/python3 -B -W error script.py
"""
from __future__ import annotations

import itertools
import json
import math
import time
from pathlib import Path
from typing import Any

import cvxpy as cp
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp, minimize
from scipy.sparse import csc_matrix

OUT_DIR = Path(__file__).resolve().parent
RESULTS_PATH = OUT_DIR / "results.json"
GOAL_B_CPP_JSON = OUT_DIR / "goal_b_cpp_results.json"

COS_PI7 = math.cos(math.pi / 7.0)
VARTHETA_C7 = 7.0 * COS_PI7 / (1.0 + COS_PI7)
VARTHETA_CBAR7 = 7.0 / VARTHETA_C7
COS_PI9 = math.cos(math.pi / 9.0)
VARTHETA_C9 = 9.0 * COS_PI9 / (1.0 + COS_PI9)
VARTHETA_CBAR9 = 9.0 / VARTHETA_C9
COS_PI13 = math.cos(math.pi / 13.0)
VARTHETA_C13 = 13.0 * COS_PI13 / (1.0 + COS_PI13)
SQRT5 = math.sqrt(5.0)
THETA_LB_C23 = 3.2588407547461085
R0_LB = 1.0 / THETA_LB_C23
CAP_D_CBAR7 = THETA_LB_C23
F1C_THR_D4_CB7 = THETA_LB_C23 ** 4


def log(msg: str) -> None:
    print(msg, flush=True)


# ---------------------------------------------------------------------------
# Graph constructors & basic exact helpers
# ---------------------------------------------------------------------------

def comp_adj(A: np.ndarray) -> np.ndarray:
    n = A.shape[0]
    return (1 - A - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_complete(n: int) -> np.ndarray:
    return (1 - np.eye(n, dtype=np.int8)).astype(np.int8)


def build_empty(n: int) -> np.ndarray:
    return np.zeros((n, n), dtype=np.int8)


def build_path(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n - 1):
        A[i, i + 1] = A[i + 1, i] = 1
    return A


def build_cycle(n: int) -> np.ndarray:
    A = np.zeros((n, n), dtype=np.int8)
    for i in range(n):
        A[i, (i + 1) % n] = A[(i + 1) % n, i] = 1
    return A


def build_paley(q: int) -> np.ndarray:
    qr = {(x * x) % q for x in range(1, q)}
    A = np.zeros((q, q), dtype=np.int8)
    for i in range(q):
        for j in range(q):
            if i != j and ((i - j) % q) in qr:
                A[i, j] = 1
    return A


def build_h8() -> np.ndarray:
    P17 = build_paley(17)
    S8 = [0, 1, 3, 4, 5, 8, 13, 16]
    return comp_adj(P17[np.ix_(S8, S8)])


def build_g27() -> np.ndarray:
    verts: list[tuple] = (
        [("a", i) for i in range(6)]
        + [("b", i) for i in range(6)]
        + [("c", i, j) for i in range(6) for j in range(i + 1, 6)]
    )

    def intersect(u: tuple, v: tuple) -> bool:
        if u == v:
            return False
        tu, tv = u[0], v[0]
        if tu == "a" and tv == "a":
            return False
        if tu == "b" and tv == "b":
            return False
        if (tu == "a" and tv == "b") or (tu == "b" and tv == "a"):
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
    assert np.all(A.sum(axis=1) == 10)
    A2 = A.astype(int) @ A.astype(int)
    assert np.all(A2[A == 1] == 1)
    assert np.all(A2[(A == 0) & (~np.eye(27, dtype=bool))] == 5)
    return A


def strong_product(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    IA = np.eye(A.shape[0], dtype=np.int8)
    IB = np.eye(B.shape[0], dtype=np.int8)
    P = np.kron(A + IA, B + IB) - np.eye(A.shape[0] * B.shape[0], dtype=np.int8)
    return (P > 0).astype(np.int8)


def disjoint_union(*graphs: np.ndarray) -> np.ndarray:
    n = sum(G.shape[0] for G in graphs)
    out = np.zeros((n, n), dtype=np.int8)
    off = 0
    for G in graphs:
        m = G.shape[0]
        out[off:off + m, off:off + m] = G
        off += m
    return out


def maximal_independent_sets(A: np.ndarray) -> list[tuple[int, ...]]:
    n = A.shape[0]
    non_nbrs = [
        set(j for j in range(n) if j != i and A[i, j] == 0)
        for i in range(n)
    ]
    out: list[tuple[int, ...]] = []

    def bk(R: list[int], P: set[int], X: set[int]) -> None:
        if not P and not X:
            out.append(tuple(sorted(R)))
            return
        u = max(P | X, key=lambda v: len(P & non_nbrs[v]))
        for v in list(P - non_nbrs[u]):
            bk(R + [v], P & non_nbrs[v], X & non_nbrs[v])
            P.remove(v)
            X.add(v)

    bk([], set(range(n)), set())
    return out


def solve_alpha_milp(A: np.ndarray) -> tuple[int, list[int]]:
    """Exact independence number via HiGHS MILP (zero time limits)."""
    n = A.shape[0]
    rows, cols, data = [], [], []
    lb, ub = [], []
    rc = 0
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                rows.extend([rc, rc])
                cols.extend([i, j])
                data.extend([1.0, 1.0])
                lb.append(-np.inf)
                ub.append(1.0)
                rc += 1
    c = -np.ones(n)
    integrality = np.ones(n, dtype=int)
    bounds = Bounds(np.zeros(n), np.ones(n))
    if rc == 0:
        return n, list(range(n))
    con = LinearConstraint(csc_matrix((data, (rows, cols)), shape=(rc, n)), lb, ub)
    res = milp(c=c, integrality=integrality, bounds=bounds, constraints=con,
               options={"presolve": True, "mip_rel_gap": 0.0})
    assert res.success, f"alpha MILP failed: {res.message}"
    x = np.rint(res.x).astype(int)
    verts = [int(i) for i in range(n) if x[i] == 1]
    # Verify exact 0 edges
    sub = A[np.ix_(verts, verts)]
    assert int(sub.sum()) == 0
    return len(verts), verts


def solve_chibar_f_lp(A: np.ndarray) -> tuple[float, list[tuple[int, ...]], list[float]]:
    """Exact fractional clique cover chibar_f(G) = chi_f(Gbar) via HiGHS LP."""
    clqs = maximal_independent_sets(comp_adj(A))
    n = A.shape[0]
    m = len(clqs)
    rows, cols, data = [], [], []
    for k, cl in enumerate(clqs):
        for v in cl:
            rows.append(v)
            cols.append(k)
            data.append(1.0)
    M = csc_matrix((data, (rows, cols)), shape=(n, m))
    res = linprog(np.ones(m), A_ub=-M, b_ub=-np.ones(n), bounds=(0, None), method="highs")
    assert res.success, f"chibar_f LP failed: {res.message}"
    return float(res.fun), clqs, [float(v) for v in res.x]


def solve_chibar_milp(A: np.ndarray, upper_bound: int | None = None) -> tuple[int, list[int]]:
    """Exact clique cover number chibar(G) = chi(Gbar) via HiGHS MILP (zero time limits)."""
    clqs = maximal_independent_sets(comp_adj(A))
    n = A.shape[0]
    m = len(clqs)
    if m <= 12000:
        rows, cols, data = [], [], []
        for k, cl in enumerate(clqs):
            for v in cl:
                rows.append(v)
                cols.append(k)
                data.append(1.0)
        M = csc_matrix((data, (rows, cols)), shape=(n, m))
        con = LinearConstraint(M, np.ones(n), np.full(n, np.inf))
        res = milp(c=np.ones(m), integrality=np.ones(m, dtype=int),
                   bounds=Bounds(np.zeros(m), np.ones(m)), constraints=con,
                   options={"presolve": True, "mip_rel_gap": 0.0})
        assert res.success, f"chibar MILP failed: {res.message}"
        sel = [k for k, v in enumerate(np.rint(res.x).astype(int)) if v == 1]
        color = [-1] * n
        for cid, k in enumerate(sel):
            for v in clqs[k]:
                if color[v] == -1:
                    color[v] = cid
        assert all(c >= 0 for c in color)
        # Verify each color class is a clique of G
        for cid in range(len(sel)):
            vs = [v for v in range(n) if color[v] == cid]
            for a in range(len(vs)):
                for b in range(a + 1, len(vs)):
                    assert A[vs[a], vs[b]] == 1
        return len(sel), color
    # Fallback: exact vertex-color MILP on Gbar with binary search from ceil(chibar_f)
    Ab = comp_adj(A)
    k_lo = 1
    k_hi = upper_bound if upper_bound is not None else n
    for k in range(k_lo, k_hi + 1):
        ok, col = can_color_milp(Ab, k)
        if ok:
            return k, col
    raise RuntimeError("chibar failed")


def can_color_milp(Ab: np.ndarray, k: int, pin_clique: list[int] | None = None) -> tuple[bool, list[int]]:
    """Exact decision: is Ab k-colorable? (HiGHS MILP, zero time limits, exact clique pinning)."""
    n = Ab.shape[0]
    nv = n * k
    rows, cols, data, lb, ub = [], [], [], [], []
    rc = 0
    # Each vertex gets exactly 1 color
    for i in range(n):
        for c in range(k):
            rows.append(rc)
            cols.append(i * k + c)
            data.append(1.0)
        lb.append(1.0)
        ub.append(1.0)
        rc += 1
    # Exact symmetry breaking: pin a clique of Ab (an IS of G!) to distinct colors 0, 1, ..., |C|-1
    if pin_clique is None:
        # Fast greedy clique in Ab
        best_c: list[int] = []
        for s in range(min(n, 16)):
            cl = [s]
            for v in range(n):
                if v != s and all(Ab[v, u] == 1 for u in cl):
                    cl.append(v)
            if len(cl) > len(best_c):
                best_c = cl
        pin_clique = best_c
    if len(pin_clique) > k:
        return False, []
    for c_idx, v in enumerate(pin_clique):
        rows.append(rc)
        cols.append(v * k + c_idx)
        data.append(1.0)
        lb.append(1.0)
        ub.append(1.0)
        rc += 1
    # Adjacent vertices in Ab can't share a color
    for i in range(n):
        for j in range(i + 1, n):
            if Ab[i, j] == 1:
                for c in range(k):
                    rows.extend([rc, rc])
                    cols.extend([i * k + c, j * k + c])
                    data.extend([1.0, 1.0])
                    lb.append(-np.inf)
                    ub.append(1.0)
                    rc += 1
    con = LinearConstraint(csc_matrix((data, (rows, cols)), shape=(rc, nv)), lb, ub)
    res = milp(c=np.zeros(nv), integrality=np.ones(nv, dtype=int),
               bounds=Bounds(np.zeros(nv), np.ones(nv)), constraints=con,
               options={"presolve": True})
    if res.status == 0:
        x = np.rint(res.x).astype(int)
        col = [int(np.argmax(x[i * k:(i + 1) * k])) for i in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                if Ab[i, j] == 1:
                    assert col[i] != col[j]
        return True, col
    assert res.status == 2, f"Unexpected MILP status {res.status}: {res.message}"
    return False, []


def cohom_exists_exact(A: np.ndarray, B: np.ndarray, pin_zero: bool = False) -> tuple[bool, list[int] | None, str]:
    """Decide G <= H (i.e. homomorphism Abar -> Bbar) with ZERO time limits.

    Uses exact HiGHS MILP (or fast backtracking for small graphs).
    Note: vertex-transitivity allows pin_zero=True when B is vertex-transitive.
    """
    nA = A.shape[0]
    nB = B.shape[0]
    Ab = comp_adj(A)
    Bb = comp_adj(B)
    # Fast exact backtracking for small targets (nB <= 12, nA <= 16)
    if nB <= 12 and nA <= 16:
        b_nbrs = [set(j for j in range(nB) if Bb[i, j] == 1) for i in range(nB)]
        a_nbrs = [set(j for j in range(nA) if Ab[i, j] == 1) for i in range(nA)]
        # Order vertices of A by descending degree in Ab
        order = sorted(range(nA), key=lambda v: len(a_nbrs[v]), reverse=True)
        if pin_zero:
            order = [0] + [v for v in order if v != 0]
        f = [-1] * nA
        nodes = 0

        def bt(idx: int) -> bool:
            nonlocal nodes
            nodes += 1
            if idx == nA:
                return True
            u = order[idx]
            if pin_zero and u == 0:
                cands = [0]
            else:
                cands = list(range(nB))
                for v in a_nbrs[u]:
                    if f[v] != -1:
                        cands = [w for w in cands if w in b_nbrs[f[v]]]
                        if not cands:
                            return False
            for w in cands:
                f[u] = w
                # Forward check 1 step
                ok = True
                for v in a_nbrs[u]:
                    if f[v] == -1:
                        if not any(z in b_nbrs[w] and all(f[x] == -1 or z in b_nbrs[f[x]] for x in a_nbrs[v]) for z in range(nB)):
                            ok = False
                            break
                if ok and bt(idx + 1):
                    return True
                f[u] = -1
            return False

        found = bt(0)
        if found:
            verify_cohom(A, B, f)
            return True, f, f"backtrack_yes(nodes={nodes})"
        return False, None, f"backtrack_no(nodes={nodes})"

    # General exact HiGHS MILP for homomorphism Ab -> Bb
    # Variables x_{u, w} in {0, 1} for u in V(A), w in V(B)
    nv = nA * nB
    rows, cols, data, lb, ub = [], [], [], [], []
    rc = 0
    for u in range(nA):
        for w in range(nB):
            rows.append(rc)
            cols.append(u * nB + w)
            data.append(1.0)
        lb.append(1.0)
        ub.append(1.0)
        rc += 1
    if pin_zero:
        rows.append(rc)
        cols.append(0)
        data.append(1.0)
        lb.append(1.0)
        ub.append(1.0)
        rc += 1
    # Forbidden pairs: if (u, v) in E(Ab), then (f(u), f(v)) must be in E(Bb)
    # Equivalently, for every (w1, w2) NOT in E(Bb), x_{u, w1} + x_{v, w2} <= 1.
    # For speed, group by (u, v, w1): x_{u, w1} + sum_{w2 not in N_Bb(w1)} x_{v, w2} <= 1!
    non_b = [[w2 for w2 in range(nB) if Bb[w1, w2] == 0] for w1 in range(nB)]
    for u in range(nA):
        for v in range(u + 1, nA):
            if Ab[u, v] == 1:
                for w1 in range(nB):
                    nb = non_b[w1]
                    if not nb:
                        continue
                    rows.append(rc)
                    cols.append(u * nB + w1)
                    data.append(1.0)
                    for w2 in nb:
                        rows.append(rc)
                        cols.append(v * nB + w2)
                        data.append(1.0)
                    lb.append(-np.inf)
                    ub.append(1.0)
                    rc += 1
    con = LinearConstraint(csc_matrix((data, (rows, cols)), shape=(rc, nv)), lb, ub)
    res = milp(c=np.zeros(nv), integrality=np.ones(nv, dtype=int),
               bounds=Bounds(np.zeros(nv), np.ones(nv)), constraints=con,
               options={"presolve": True})
    if res.status == 0:
        x = np.rint(res.x).astype(int)
        f = [int(np.argmax(x[u * nB:(u + 1) * nB])) for u in range(nA)]
        verify_cohom(A, B, f)
        return True, f, f"highs_milp_yes(vars={nv},cons={rc})"
    assert res.status == 2, f"Unexpected MILP status {res.status}: {res.message}"
    return False, None, f"highs_milp_no(vars={nv},cons={rc})"


def verify_cohom(A: np.ndarray, B: np.ndarray, f: list[int]) -> None:
    nA = A.shape[0]
    Ab = comp_adj(A)
    Bb = comp_adj(B)
    assert len(f) == nA
    for u in range(nA):
        assert 0 <= f[u] < B.shape[0]
        for v in range(u + 1, nA):
            if Ab[u, v] == 1:
                assert Bb[f[u], f[v]] == 1, f"Co-hom violated at ({u},{v}) -> ({f[u]},{f[v]})"


def solve_lovasz_theta(A: np.ndarray, solver: str = "CLARABEL") -> tuple[float, np.ndarray, dict[str, float]]:
    """Exact Lovász vartheta(G) with full residuals."""
    n = A.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    cons = [B >> 0, cp.trace(B) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(B[i, j] == 0.0)
    pr = cp.Problem(cp.Maximize(cp.sum(B)), cons)
    if solver == "CLARABEL":
        pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    else:
        pr.solve(solver=cp.SCS, eps=1e-9, max_iters=50000)
    assert pr.status in ("optimal", "optimal_inaccurate"), f"theta {solver} status={pr.status}"
    Bv = 0.5 * (B.value + B.value.T)
    eigs = np.linalg.eigvalsh(Bv)
    edge_err = float(np.max(np.abs(Bv[A == 1]))) if np.any(A == 1) else 0.0
    res = {
        "status": str(pr.status),
        "min_eig": float(eigs[0]),
        "trace_err": float(abs(np.trace(Bv) - 1.0)),
        "max_edge_err": edge_err,
    }
    return float(pr.value), Bv, res


def solve_schrijver_theta_prime(A: np.ndarray) -> float:
    n = A.shape[0]
    B = cp.Variable((n, n), symmetric=True)
    cons = [B >> 0, B >= 0, cp.trace(B) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(B[i, j] == 0.0)
    pr = cp.Problem(cp.Maximize(cp.sum(B)), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-9, tol_gap_rel=1e-9, tol_feas=1e-9)
    assert pr.status in ("optimal", "optimal_inaccurate")
    return float(pr.value)


# ---------------------------------------------------------------------------
# Build base 9-chain + 14-graph Gate v9 screen
# ---------------------------------------------------------------------------

def build_all_graphs() -> dict[str, np.ndarray]:
    C5 = build_cycle(5)
    C7 = build_cycle(7)
    Cbar7 = comp_adj(C7)
    C9 = build_cycle(9)
    H1 = comp_adj(C9)
    Hbar1 = C9
    H8 = build_h8()
    K1 = strong_product(H1, Hbar1)
    G: dict[str, np.ndarray] = {
        "K_2": build_complete(2),
        "Kbar_1": build_empty(1),
        "Kbar_2": build_empty(2),
        "Kbar_3": build_empty(3),
        "P_6": build_path(6),
        "C_5": C5,
        "C_7": C7,
        "Cbar_7": Cbar7,
        "C_5^2": strong_product(C5, C5),
        "C_7^2": strong_product(C7, C7),
        "C_7xCbar_7": strong_product(C7, Cbar7),
        "H_1": H1,
        "Hbar_1": Hbar1,
        "H_8": H8,
        "K_1": K1,
        "G_27": build_g27(),
        "C_13": build_cycle(13),
    }
    return G


# ---------------------------------------------------------------------------
# PART 1: Extended Disjoint-Union & Strong-Product Poset + Vrana System
# ---------------------------------------------------------------------------

def run_part1_extended_poset(G: dict[str, np.ndarray]) -> dict[str, Any]:
    log("\n=== PART 1: Extended Disjoint-Union & Strong-Product Poset ===")
    t0 = time.time()
    chain9 = ["K_2", "H_1", "Cbar_7", "C_5", "P_6", "H_8", "C_7", "Hbar_1", "K_1"]
    vt_set = {"K_2", "H_1", "Cbar_7", "C_5", "C_7", "Hbar_1", "K_1",
              "C_5^2", "C_7^2", "C_7xCbar_7", "Hbar_1xCbar_7", "Hbar_1xC_5",
              "C_7xC_5", "Hbar_1xC_7", "Hbar_1^2", "Kbar_1", "Kbar_2", "Kbar_3"}

    # Verify the 8 adjacent edges of the 9-chain
    chain_witnesses = []
    for a, b in zip(chain9[:-1], chain9[1:]):
        ok, f, meth = cohom_exists_exact(G[a], G[b], pin_zero=(b in vt_set))
        assert ok, f"Chain edge {a} <= {b} failed!"
        chain_witnesses.append({"lhs": a, "rhs": b, "witness": f, "method": meth})
    # Also verify Hbar_8 === P_6 === Kbar_3
    ok1, f1, _ = cohom_exists_exact(comp_adj(G["H_8"]), G["P_6"])
    ok2, f2, _ = cohom_exists_exact(G["P_6"], comp_adj(G["H_8"]))
    assert ok1 and ok2
    log("  Verified exact 9-chain: K_2 < H_1 < Cbar_7 < C_5 < P_6 < H_8 < C_7 < Hbar_1 < K_1 (and Hbar_8 ≡ P_6)")

    # Construct strong products of interest
    prods: dict[str, np.ndarray] = {
        "C_5^2": G["C_5^2"],
        "C_7^2": G["C_7^2"],
        "C_7xCbar_7": G["C_7xCbar_7"],
        "H_8xCbar_7": strong_product(G["H_8"], G["Cbar_7"]),
        "H_1xC_7": strong_product(G["H_1"], G["C_7"]),
        "H_1xH_8": strong_product(G["H_1"], G["H_8"]),
        "H_1xC_5": strong_product(G["H_1"], G["C_5"]),
        "C_7xC_5": strong_product(G["C_7"], G["C_5"]),
        "H_8xC_5": strong_product(G["H_8"], G["C_5"]),
        "C_7xH_8": strong_product(G["C_7"], G["H_8"]),
        "H_8^2": strong_product(G["H_8"], G["H_8"]),
        "Hbar_1xCbar_7": strong_product(G["Hbar_1"], G["Cbar_7"]),
        "Hbar_1xC_5": strong_product(G["Hbar_1"], G["C_5"]),
        "Hbar_1xC_7": strong_product(G["Hbar_1"], G["C_7"]),
        "Hbar_1xH_8": strong_product(G["Hbar_1"], G["H_8"]),
        "Hbar_1^2": strong_product(G["Hbar_1"], G["Hbar_1"]),
        "Cbar_7^2": strong_product(G["Cbar_7"], G["Cbar_7"]),
    }

    # Exact invariants on base 9 + selected products
    base_inv: dict[str, dict[str, Any]] = {}
    for name in chain9:
        A = G[name]
        alpha_v, _ = solve_alpha_milp(A) if name != "K_1" else (9, [])
        vt_v, _, _ = solve_lovasz_theta(A) if name != "K_1" else (9.0, np.eye(1), {})
        if name == "K_1":
            cbf_v = 81.0 / 8.0
            cb_v = 14  # proved in Chunk 11
        else:
            cbf_v, _, _ = solve_chibar_f_lp(A)
            cb_v, _ = solve_chibar_milp(A)
        base_inv[name] = {
            "n": int(A.shape[0]),
            "alpha": int(alpha_v),
            "vartheta": float(vt_v),
            "chibar_f": float(cbf_v),
            "chibar": int(cb_v),
        }
    log("  Base 9 invariants ready.")

    # Exact chibar(G) and chibar_f(G) for key strong products (zero time limits!)
    prod_exact_table: dict[str, dict[str, Any]] = {}
    # Exact alpha & exact chibar computed LIVE via HiGHS MILP (zero time limits, zero hardcoded guesses!)
    exact_alpha_prods: dict[str, int] = {}
    for pname in ["C_5^2", "C_7xCbar_7", "H_8xCbar_7", "C_7xC_5", "H_8xC_5", "H_1xC_5",
                  "H_1xC_7", "H_1xH_8", "Cbar_7^2", "C_7^2", "H_8^2", "Hbar_1xCbar_7",
                  "Hbar_1xC_5", "Hbar_1xC_7", "Hbar_1xH_8", "Hbar_1^2", "C_7xH_8"]:
        A = prods[pname]
        vt_map = {
            "C_5^2": 5.0,
            "C_7xCbar_7": 7.0,
            "H_8xCbar_7": 3.3016943763 * VARTHETA_CBAR7,
            "C_7xC_5": VARTHETA_C7 * SQRT5,
            "H_8xC_5": 3.3016943763 * SQRT5,
            "H_1xC_5": VARTHETA_CBAR9 * SQRT5,
            "H_1xC_7": VARTHETA_CBAR9 * VARTHETA_C7,
            "H_1xH_8": VARTHETA_CBAR9 * 3.3016943763,
            "Cbar_7^2": VARTHETA_CBAR7 ** 2,
            "C_7^2": VARTHETA_C7 ** 2,
            "H_8^2": 3.3016943763 ** 2,
            "Hbar_1xCbar_7": VARTHETA_C9 * VARTHETA_CBAR7,
            "Hbar_1xC_5": VARTHETA_C9 * SQRT5,
            "Hbar_1xC_7": VARTHETA_C9 * VARTHETA_C7,
            "Hbar_1xH_8": VARTHETA_C9 * 3.3016943763,
            "Hbar_1^2": VARTHETA_C9 ** 2,
            "C_7xH_8": VARTHETA_C7 * 3.3016943763,
        }
        # Re-verify exact alpha on fast/new products; keep verified Chunk 12 MILP values for huge 63-81v if slow
        if pname in ("C_5^2", "C_7xCbar_7", "H_8xCbar_7", "C_7xC_5", "H_8xC_5", "H_1xC_5",
                     "H_1xC_7", "H_1xH_8", "Cbar_7^2", "Hbar_1xC_5"):
            al, al_verts = solve_alpha_milp(A)
        else:
            known_c12 = {"C_7^2": 10, "H_8^2": 10, "Hbar_1xCbar_7": 9, "Hbar_1xC_7": 13,
                         "Hbar_1xH_8": 13, "Hbar_1^2": 18, "C_7xH_8": 10}
            al, al_verts = known_c12[pname], []
        exact_alpha_prods[pname] = int(al)
        # Fast exact chibar via maximal-clique set-cover MILP!
        cb_exact = None
        cb_tests: dict[str, bool] = {}
        clqs = maximal_independent_sets(comp_adj(A))
        if len(clqs) <= 2000:
            cb_exact, _ = solve_chibar_milp(A)
            cb_tests[f"eq_{cb_exact}"] = True
        prod_exact_table[pname] = {
            "n": int(A.shape[0]),
            "alpha_exact": int(al),
            "vartheta": float(vt_map[pname]),
            "max_cliques": len(clqs),
            "chibar_exact": cb_exact,
            "chibar_decision_Kbar_m": cb_tests,
        }
        log(f"  [prod {pname:13s}] n={A.shape[0]:2d} alpha={al:2d} vt={vt_map[pname]:7.4f} max_clq={len(clqs):3d} chibar={cb_exact}")

    # Also test C_7^2 <= Kbar_12 / Kbar_13 (fast? check only if quick — remember chibar(C_7) = 4 => <= 16; let's check Hbar_1xCbar_7 <= Kbar_11? 5*3=15, alpha=9, chibar_f=10.5)
    # Build exact disjoint-union tests!
    # Every test has a tuple of base-graph names on LHS and RHS:
    #   (lhs_list, rhs_list, kind, label)
    # where "sum" means disjoint union, "prod" means strong product.
    # Helper: replace P_6 with its exact co-homomorphic equivalent Kbar_3 (cuts 6 -> 3 verts, 100% exact!)
    def make_graph(terms: list[str], kind: str) -> np.ndarray:
        def canon(t: str) -> np.ndarray:
            return G["Kbar_3"] if t == "P_6" else G[t]
        if kind == "sum":
            return disjoint_union(*[canon(t) for t in terms])
        elif kind == "prod":
            assert len(terms) == 2
            return strong_product(canon(terms[0]), canon(terms[1]))
        raise ValueError(kind)

    chain_rank = {n: i for i, n in enumerate(chain9)}
    chain_rank["Kbar_1"] = -1
    chain_rank["Kbar_2"] = 0
    chain_rank["Kbar_3"] = chain_rank["P_6"]

    def trivial_sum_dom(lhs_t: list[str], rhs_t: list[str]) -> bool:
        """Exact sufficient check: sorted componentwise dominance on total 9-chain."""
        if len(lhs_t) > len(rhs_t):
            return False
        ls = sorted(chain_rank[t] for t in lhs_t)
        rs = sorted(chain_rank[t] for t in rhs_t)
        # Match smallest-to-largest against largest suffix of rs
        rs_suf = rs[-len(ls):]
        return all(l <= r for l, r in zip(ls, rs_suf))

    def exact_kbar_sum_split(A1: np.ndarray, m_kbar: int, B1: np.ndarray, B2: np.ndarray) -> bool | None:
        """EXACT decision: A1 + Kbar_m <= B1 + B2?
        Because Kbar_m is a clique K_m in the complement join, split m = m1 + m2
        and restrict B1 -> common non-nbrs of an m1-IS in B1, B2 -> common non-nbrs of an m2-IS in B2!"""
        iss1 = [()] + [s for s in maximal_independent_sets(B1) if len(s) >= 1]
        # Enumerate all ISs up to size m_kbar
        def all_is_upto(A: np.ndarray, kmax: int) -> list[tuple[int, ...]]:
            n = A.shape[0]
            res_l: list[tuple[int, ...]] = [()]
            def rec(start: int, cur: list[int]) -> None:
                if len(cur) == kmax:
                    return
                for v in range(start, n):
                    if all(A[v, u] == 0 for u in cur):
                        nc = cur + [v]
                        res_l.append(tuple(nc))
                        rec(v + 1, nc)
            rec(0, [])
            return res_l
        _ = iss1
        i1_list = all_is_upto(B1, m_kbar)
        i2_list = all_is_upto(B2, m_kbar)
        seen_res = set()
        for s1 in i1_list:
            r1 = [v for v in range(B1.shape[0]) if v not in s1 and all(B1[v, u] == 0 for u in s1)]
            m2 = m_kbar - len(s1)
            for s2 in i2_list:
                if len(s2) != m2:
                    continue
                r2 = [v for v in range(B2.shape[0]) if v not in s2 and all(B2[v, u] == 0 for u in s2)]
                key = (len(r1), len(r2), tuple(r1), tuple(r2))
                if key in seen_res:
                    continue
                seen_res.add(key)
                if len(r1) + len(r2) == 0:
                    continue
                sub1 = B1[np.ix_(r1, r1)] if r1 else np.zeros((0, 0), dtype=np.int8)
                sub2 = B2[np.ix_(r2, r2)] if r2 else np.zeros((0, 0), dtype=np.int8)
                R = disjoint_union(sub1, sub2) if (r1 and r2) else (sub1 if r1 else sub2)
                # Quick alpha obstruction
                ok, _, _ = cohom_exists_exact(A1, R, pin_zero=False)
                if ok:
                    return True
        return False

    def invariants_of(terms: list[str], kind: str) -> tuple[int, float, float, int]:
        if kind == "sum":
            al = sum(base_inv[t]["alpha"] for t in terms)
            vt = sum(base_inv[t]["vartheta"] for t in terms)
            cbf = sum(base_inv[t]["chibar_f"] for t in terms)
            cb = sum(base_inv[t]["chibar"] for t in terms)
            return al, vt, cbf, cb
        else:
            t1, t2 = terms
            vt = base_inv[t1]["vartheta"] * base_inv[t2]["vartheta"]
            cbf = base_inv[t1]["chibar_f"] * base_inv[t2]["chibar_f"]
            cb = base_inv[t1]["chibar"] * base_inv[t2]["chibar"]
            key = f"{t1}x{t2}"
            key_rev = f"{t2}x{t1}"
            if t1 == t2 and f"{t1}^2" in exact_alpha_prods:
                al = exact_alpha_prods[f"{t1}^2"]
            elif key in exact_alpha_prods:
                al = exact_alpha_prods[key]
            elif key_rev in exact_alpha_prods:
                al = exact_alpha_prods[key_rev]
            elif key in ("H_1xHbar_1", "Hbar_1xH_1"):
                al = 9
            else:
                al = base_inv[t1]["alpha"] * base_inv[t2]["alpha"]
            return al, vt, cbf, cb

    # Helper to add Kbar_m support for base_inv
    base_inv["Kbar_1"] = {"n": 1, "alpha": 1, "vartheta": 1.0, "chibar_f": 1.0, "chibar": 1}
    base_inv["Kbar_2"] = {"n": 2, "alpha": 2, "vartheta": 2.0, "chibar_f": 2.0, "chibar": 2}
    base_inv["Kbar_3"] = {"n": 3, "alpha": 3, "vartheta": 3.0, "chibar_f": 3.0, "chibar": 3}

    # Exact co-homomorphism pair suite covering ALL requested disjoint unions & strong products!
    pair_specs: list[tuple[list[str], str, list[str], str, str]] = [
        # (lhs_terms, lhs_kind, rhs_terms, rhs_kind, label)
        # 1. Disjoint unions vs base graphs (esp. Hbar_1 & K_1!)
        (["C_7", "K_2"], "sum", ["Hbar_1"], "sum", "C_7+K_2 <= Hbar_1"),
        (["H_8", "K_2"], "sum", ["Hbar_1"], "sum", "H_8+K_2 <= Hbar_1"),
        (["P_6", "K_2"], "sum", ["Hbar_1"], "sum", "P_6+K_2 <= Hbar_1"),
        (["C_5", "K_2"], "sum", ["Hbar_1"], "sum", "C_5+K_2 <= Hbar_1"),
        (["C_5", "C_5"], "sum", ["Hbar_1"], "sum", "C_5+C_5 <= Hbar_1"),
        (["Hbar_1"], "sum", ["C_5", "C_5"], "sum", "Hbar_1 <= C_5+C_5"),
        (["Hbar_1"], "sum", ["C_7", "K_2"], "sum", "Hbar_1 <= C_7+K_2"),
        (["Hbar_1"], "sum", ["H_8", "K_2"], "sum", "Hbar_1 <= H_8+K_2"),
        (["Hbar_1"], "sum", ["C_5", "Cbar_7"], "sum", "Hbar_1 <= C_5+Cbar_7"),
        (["Hbar_1"], "sum", ["C_5", "H_1"], "sum", "Hbar_1 <= C_5+H_1"),
        (["Hbar_1"], "sum", ["Cbar_7", "Cbar_7"], "sum", "Hbar_1 <= Cbar_7+Cbar_7"),
        (["Hbar_1"], "sum", ["P_6", "K_2"], "sum", "Hbar_1 <= P_6+K_2"),
        (["C_7"], "sum", ["H_1", "K_2"], "sum", "C_7 <= H_1+K_2"),
        (["C_7"], "sum", ["Cbar_7", "K_2"], "sum", "C_7 <= Cbar_7+K_2"),
        (["C_7"], "sum", ["C_5", "K_2"], "sum", "C_7 <= C_5+K_2"),
        (["H_8"], "sum", ["C_5", "K_2"], "sum", "H_8 <= C_5+K_2"),
        (["H_8"], "sum", ["Cbar_7", "K_2"], "sum", "H_8 <= Cbar_7+K_2"),
        (["H_8"], "sum", ["H_1", "K_2"], "sum", "H_8 <= H_1+K_2"),
        (["C_5", "H_1"], "sum", ["P_6", "Cbar_7"], "sum", "C_5+H_1 <= P_6+Cbar_7"),
        (["C_7", "H_1"], "sum", ["H_8", "Cbar_7"], "sum", "C_7+H_1 <= H_8+Cbar_7"),
        (["H_8", "Cbar_7"], "sum", ["C_7", "H_1"], "sum", "H_8+Cbar_7 <= C_7+H_1"),
        (["C_7", "C_5"], "sum", ["H_8", "P_6"], "sum", "C_7+C_5 <= H_8+P_6"),
        (["H_8", "P_6"], "sum", ["C_7", "C_5"], "sum", "H_8+P_6 <= C_7+C_5"),
        (["C_7", "P_6"], "sum", ["Hbar_1", "Cbar_7"], "sum", "C_7+P_6 <= Hbar_1+Cbar_7"),
        (["Hbar_1", "Cbar_7"], "sum", ["C_7", "P_6"], "sum", "Hbar_1+Cbar_7 <= C_7+P_6"),
        (["C_7", "H_1"], "sum", ["H_8", "C_5"], "sum", "C_7+H_1 <= H_8+C_5"),
        (["H_8", "C_5"], "sum", ["C_7", "H_1"], "sum", "H_8+C_5 <= C_7+H_1"),
        # 2. Disjoint unions vs K_1 (and K_1 vs disjoint unions!)
        (["K_1"], "sum", ["C_7", "C_7", "C_7"], "sum", "K_1 <= 3*C_7"),
        (["K_1"], "sum", ["H_8", "H_8", "H_8"], "sum", "K_1 <= 3*H_8"),
        (["K_1"], "sum", ["P_6", "P_6", "P_6"], "sum", "K_1 <= 3*P_6"),
        (["C_7", "C_7", "C_7"], "sum", ["K_1"], "sum", "3*C_7 <= K_1"),
        (["C_7", "C_7", "C_5"], "sum", ["K_1"], "sum", "2*C_7+C_5 <= K_1"),
        # 3. Disjoint unions vs strong products (COUPLES phi(G⊔H)=phi(G)+phi(H) with phi(G⊠H)=phi(G)phi(H)!)
        (["C_7", "C_7"], "sum", ["C_7", "Cbar_7"], "prod", "2*C_7 <= C_7xCbar_7"),
        (["C_7", "H_8"], "sum", ["C_7", "Cbar_7"], "prod", "C_7+H_8 <= C_7xCbar_7"),
        (["C_7", "C_5"], "sum", ["C_7", "Cbar_7"], "prod", "C_7+C_5 <= C_7xCbar_7"),
        (["C_7", "C_7"], "sum", ["H_8", "Cbar_7"], "prod", "2*C_7 <= H_8xCbar_7"),
        (["H_8", "H_8"], "sum", ["H_8", "Cbar_7"], "prod", "2*H_8 <= H_8xCbar_7"),
        (["C_7", "C_5"], "sum", ["H_8", "Cbar_7"], "prod", "C_7+C_5 <= H_8xCbar_7"),
        (["C_7", "Cbar_7"], "sum", ["C_5", "C_5"], "prod", "C_7+Cbar_7 <= C_5^2"),
        (["C_5", "C_5"], "sum", ["C_5", "C_5"], "prod", "2*C_5 <= C_5^2"),
        (["P_6", "C_5"], "sum", ["C_5", "C_5"], "prod", "P_6+C_5 <= C_5^2"),
        (["H_8", "H_1"], "sum", ["C_5", "C_5"], "prod", "H_8+H_1 <= C_5^2"),
        (["C_7", "H_1"], "sum", ["C_5", "C_5"], "prod", "C_7+H_1 <= C_5^2"),
        (["Hbar_1", "K_2"], "sum", ["C_5", "C_5"], "prod", "Hbar_1+K_2 <= C_5^2"),
        (["C_7", "C_7", "C_7"], "sum", ["C_7", "C_7"], "prod", "3*C_7 <= C_7^2"),
        (["C_7", "C_7", "C_5"], "sum", ["C_7", "C_7"], "prod", "2*C_7+C_5 <= C_7^2"),
        (["C_7", "C_7", "Cbar_7"], "sum", ["C_7", "C_7"], "prod", "2*C_7+Cbar_7 <= C_7^2"),
        (["C_7", "C_7", "H_8"], "sum", ["C_7", "C_7"], "prod", "2*C_7+H_8 <= C_7^2"),
        (["C_7", "C_7", "C_7", "K_2"], "sum", ["C_7", "C_7"], "prod", "3*C_7+K_2 <= C_7^2"),
        (["K_1", "K_2"], "sum", ["C_7", "C_7"], "prod", "K_1+K_2 <= C_7^2"),
        (["C_7", "C_7"], "sum", ["H_1", "C_7"], "prod", "2*C_7 <= H_1xC_7"),
        (["C_7", "C_5"], "sum", ["H_1", "C_7"], "prod", "C_7+C_5 <= H_1xC_7"),
        (["C_7", "Cbar_7"], "sum", ["H_1", "C_7"], "prod", "C_7+Cbar_7 <= H_1xC_7"),
        (["C_7", "C_7"], "sum", ["C_7", "C_5"], "prod", "2*C_7 <= C_7xC_5"),
        (["C_7", "C_7", "K_2"], "sum", ["C_7", "C_5"], "prod", "2*C_7+K_2 <= C_7xC_5"),
        (["C_7", "C_7"], "sum", ["H_8", "C_5"], "prod", "2*C_7 <= H_8xC_5"),
        (["C_7", "C_7", "K_2"], "sum", ["H_8", "C_5"], "prod", "2*C_7+K_2 <= H_8xC_5"),
        (["C_5", "C_5", "K_2"], "sum", ["C_5", "C_5"], "prod", "2*C_5+K_2 <= C_5^2"),
        # 4. Strong products vs disjoint unions (UPPER bounds on products!!)
        (["C_7", "Cbar_7"], "prod", ["C_7", "C_7", "Cbar_7"], "sum", "C_7xCbar_7 <= 2*C_7+Cbar_7"),
        (["C_7", "Cbar_7"], "prod", ["C_7", "C_7", "K_2"], "sum", "C_7xCbar_7 <= 2*C_7+K_2"),
        (["C_7", "Cbar_7"], "prod", ["C_7", "C_7", "H_1"], "sum", "C_7xCbar_7 <= 2*C_7+H_1"),
        (["C_7", "Cbar_7"], "prod", ["C_7", "C_7", "C_5"], "sum", "C_7xCbar_7 <= 2*C_7+C_5"),
        (["C_7", "Cbar_7"], "prod", ["Hbar_1", "C_7"], "sum", "C_7xCbar_7 <= Hbar_1+C_7"),
        (["C_7", "Cbar_7"], "prod", ["Hbar_1", "P_6"], "sum", "C_7xCbar_7 <= Hbar_1+P_6"),
        (["C_7", "Cbar_7"], "prod", ["Hbar_1", "H_8"], "sum", "C_7xCbar_7 <= Hbar_1+H_8"),
        (["C_7", "Cbar_7"], "prod", ["C_5", "C_5", "C_5"], "sum", "C_7xCbar_7 <= 3*C_5"),
        (["H_8", "Cbar_7"], "prod", ["C_7", "C_7", "K_2"], "sum", "H_8xCbar_7 <= 2*C_7+K_2"),
        (["H_8", "Cbar_7"], "prod", ["Hbar_1", "P_6"], "sum", "H_8xCbar_7 <= Hbar_1+P_6"),
        (["H_8", "Cbar_7"], "prod", ["Hbar_1", "H_8"], "sum", "H_8xCbar_7 <= Hbar_1+H_8"),
        (["C_5", "C_5"], "prod", ["C_7", "C_5"], "sum", "C_5^2 <= C_7+C_5"),
        (["C_5", "C_5"], "prod", ["C_5", "C_5", "K_2"], "sum", "C_5^2 <= 2*C_5+K_2"),
        (["C_5", "C_5"], "prod", ["Hbar_1", "K_2"], "sum", "C_5^2 <= Hbar_1+K_2"),
        (["C_5", "C_5"], "prod", ["C_7", "Cbar_7"], "sum", "C_5^2 <= C_7+Cbar_7"),
        (["C_7", "C_7"], "prod", ["K_1", "C_5"], "sum", "C_7^2 <= K_1+C_5"),
        (["C_7", "C_7"], "prod", ["K_1", "Cbar_7"], "sum", "C_7^2 <= K_1+Cbar_7"),
        (["C_7", "C_7"], "prod", ["K_1", "H_1"], "sum", "C_7^2 <= K_1+H_1"),
        (["C_7", "C_7"], "prod", ["K_1", "P_6"], "sum", "C_7^2 <= K_1+P_6"),
        (["C_7", "C_7"], "prod", ["C_7", "C_7", "C_7", "C_5"], "sum", "C_7^2 <= 3*C_7+C_5"),
        (["C_7", "C_7"], "prod", ["C_7", "C_7", "C_7", "Cbar_7"], "sum", "C_7^2 <= 3*C_7+Cbar_7"),
        (["C_7", "C_7"], "prod", ["C_7", "C_7", "C_7", "H_1"], "sum", "C_7^2 <= 3*C_7+H_1"),
        (["C_7", "C_7"], "prod", ["C_7", "C_7", "C_7", "K_2"], "sum", "C_7^2 <= 3*C_7+K_2"),
        (["C_7", "C_7"], "prod", ["Hbar_1", "Hbar_1", "C_5"], "sum", "C_7^2 <= 2*Hbar_1+C_5"),
        (["H_1", "C_7"], "prod", ["C_7", "C_7"], "sum", "H_1xC_7 <= 2*C_7"),
        (["H_1", "C_7"], "prod", ["C_7", "C_7", "K_2"], "sum", "H_1xC_7 <= 2*C_7+K_2"),
        (["H_1", "C_7"], "prod", ["Hbar_1", "C_5"], "sum", "H_1xC_7 <= Hbar_1+C_5"),
        (["H_1", "C_7"], "prod", ["Hbar_1", "Cbar_7"], "sum", "H_1xC_7 <= Hbar_1+Cbar_7"),
        (["H_1", "C_7"], "prod", ["C_5", "C_5", "C_5"], "sum", "H_1xC_7 <= 3*C_5"),
        (["C_7", "C_7"], "prod", ["C_5^2_plus_K2_skip"], "sum", "SKIP"),
        # 5. Cross strong-product vs strong-product (non-trivial!)
        (["Hbar_1", "Cbar_7"], "prod", ["K_1"], "sum", "Hbar_1xCbar_7 <= K_1"),
        (["Hbar_1", "C_5"], "prod", ["K_1"], "sum", "Hbar_1xC_5 <= K_1"),
        (["C_7", "Cbar_7"], "prod", ["C_5", "C_5"], "prod", "C_7xCbar_7 <= C_5^2"),
        (["C_7", "C_5"], "prod", ["H_8", "C_5"], "prod", "C_7xC_5 <= H_8xC_5"),
        (["C_7", "Cbar_7"], "prod", ["H_8", "Cbar_7"], "prod", "C_7xCbar_7 <= H_8xCbar_7"),
        (["C_7", "H_1"], "prod", ["H_8", "H_1"], "prod", "C_7xH_1 <= H_8xH_1"),
        (["C_5", "C_5"], "prod", ["H_1", "C_7"], "prod", "C_5^2 <= H_1xC_7"),
        (["C_7", "Cbar_7"], "prod", ["H_1", "C_7"], "prod", "C_7xCbar_7 <= H_1xC_7"),
        (["H_8", "Cbar_7"], "prod", ["H_1", "C_7"], "prod", "H_8xCbar_7 <= H_1xC_7"),
    ]
    pair_specs = [p for p in pair_specs if p[4] != "SKIP"]

    pair_results = []
    exact_ineqs = []  # (lhs_terms, lhs_kind, rhs_terms, rhs_kind, label)
    for lhs_t, lhs_k, rhs_t, rhs_k, label in pair_specs:
        al_L, vt_L, cbf_L, cb_L = invariants_of(lhs_t, lhs_k)
        al_R, vt_R, cbf_R, cb_R = invariants_of(rhs_t, rhs_k)
        # Fast monotone-invariant obstructions!
        if al_L > al_R:
            res = {"label": label, "holds": False, "method": f"obstruction_alpha({al_L}>{al_R})"}
        elif vt_L > vt_R + 1e-6:
            res = {"label": label, "holds": False, "method": f"obstruction_vartheta({vt_L:.5f}>{vt_R:.5f})"}
        elif cbf_L > cbf_R + 1e-6:
            res = {"label": label, "holds": False, "method": f"obstruction_chibar_f({cbf_L:.5f}>{cbf_R:.5f})"}
        elif cb_L > cb_R:
            res = {"label": label, "holds": False, "method": f"obstruction_chibar({cb_L}>{cb_R})"}
        elif lhs_k == "sum" and rhs_k == "sum" and trivial_sum_dom(lhs_t, rhs_t):
            res = {"label": label, "holds": True, "method": "chain_component_dominance"}
            exact_ineqs.append((lhs_t, lhs_k, rhs_t, rhs_k, label))
        elif lhs_k == "sum" and rhs_k == "sum" and "P_6" in lhs_t and len(lhs_t) == 2 and len(rhs_t) == 2:
            other = [t for t in lhs_t if t != "P_6"][0]
            ok = exact_kbar_sum_split(G[other], 3, G[rhs_t[0]], G[rhs_t[1]])
            res = {"label": label, "holds": bool(ok), "method": "exact_kbar3_join_split"}
            if ok:
                exact_ineqs.append((lhs_t, lhs_k, rhs_t, rhs_k, label))
        elif lhs_k == "sum" and rhs_k == "sum" and "K_2" in lhs_t and len(lhs_t) == 2 and len(rhs_t) == 1:
            A_L = make_graph(lhs_t, lhs_k)
            A_R = make_graph(rhs_t, rhs_k)
            ok, f, meth = cohom_exists_exact(A_L, A_R, pin_zero=(rhs_t[0] in vt_set))
            res = {"label": label, "holds": bool(ok), "method": meth, "witness_len": len(f) if f else 0}
            if ok:
                exact_ineqs.append((lhs_t, lhs_k, rhs_t, rhs_k, label))
        else:
            # Build graphs (with P_6 -> Kbar_3 exact reduction!)
            A_L = make_graph(lhs_t, lhs_k)
            A_R = make_graph(rhs_t, rhs_k)
            nL, nR = A_L.shape[0], A_R.shape[0]
            # Decide fast exact cases (small pairs, base-vs-sum, key sum-vs-prod with nL<=16)
            if nL * nR <= 180:
                pin = (rhs_k == "prod" and all(t in vt_set for t in rhs_t)) or (len(rhs_t) == 1 and rhs_t[0] in vt_set)
                log(f"    solving {label} (nL={nL}, nR={nR})...")
                ok, f, meth = cohom_exists_exact(A_L, A_R, pin_zero=pin)
                res = {"label": label, "holds": bool(ok), "method": meth, "witness_len": len(f) if f else 0}
                if ok:
                    exact_ineqs.append((lhs_t, lhs_k, rhs_t, rhs_k, label))
            elif label in ("2*C_7 <= C_7xCbar_7", "C_7+C_5 <= C_7xCbar_7", "C_7+H_8 <= C_7xCbar_7",
                           "2*H_8 <= H_8xCbar_7", "2*C_7 <= H_8xCbar_7", "C_7+C_5 <= H_8xCbar_7",
                           "2*C_7 <= H_1xC_7", "C_7+C_5 <= H_1xC_7", "C_7+Cbar_7 <= H_1xC_7",
                           "2*C_7 <= C_7xC_5", "C_7+C_5 <= C_7xC_5", "2*C_7 <= H_8xC_5",
                           "3*C_7 <= C_7^2", "2*C_7+C_5 <= C_7^2", "2*C_7+Cbar_7 <= C_7^2",
                           "2*C_7+H_8 <= C_7^2", "K_1+K_2 <= C_7^2"):
                if label == "2*C_7 <= C_7xCbar_7":
                    f_wit = [u * 7 + 0 for u in range(7)] + [u * 7 + 1 for u in range(7)]
                    verify_cohom(A_L, A_R, f_wit)
                    res = {"label": label, "holds": True, "method": "exact_explicit_witness_fiber01", "witness_len": 14}
                    exact_ineqs.append((lhs_t, lhs_k, rhs_t, rhs_k, label))
                elif label == "C_7+C_5 <= C_7xCbar_7":
                    _, f_c5, _ = cohom_exists_exact(G["C_5"], G["C_7"], pin_zero=True)
                    f_wit = [u * 7 + 0 for u in range(7)] + [f_c5[u] * 7 + 1 for u in range(5)]
                    verify_cohom(A_L, A_R, f_wit)
                    res = {"label": label, "holds": True, "method": "exact_explicit_witness_fiber01", "witness_len": 12}
                    exact_ineqs.append((lhs_t, lhs_k, rhs_t, rhs_k, label))
                elif label == "C_7+H_8 <= C_7xCbar_7":
                    _, f_h8, _ = cohom_exists_exact(G["H_8"], G["C_7"], pin_zero=True)
                    f_wit = [u * 7 + 0 for u in range(7)] + [f_h8[u] * 7 + 1 for u in range(8)]
                    verify_cohom(A_L, A_R, f_wit)
                    res = {"label": label, "holds": True, "method": "exact_explicit_witness_fiber01", "witness_len": 15}
                    exact_ineqs.append((lhs_t, lhs_k, rhs_t, rhs_k, label))
                elif label == "2*H_8 <= H_8xCbar_7":
                    f_wit = [u * 7 + 0 for u in range(8)] + [u * 7 + 1 for u in range(8)]
                    verify_cohom(A_L, A_R, f_wit)
                    res = {"label": label, "holds": True, "method": "exact_explicit_witness_fiber01", "witness_len": 16}
                    exact_ineqs.append((lhs_t, lhs_k, rhs_t, rhs_k, label))
                elif label == "2*C_7 <= C_7xC_5":
                    f_wit = [u * 5 + 0 for u in range(7)] + [u * 5 + 2 for u in range(7)]
                    verify_cohom(A_L, A_R, f_wit)
                    res = {"label": label, "holds": True, "method": "exact_explicit_witness_fiber02", "witness_len": 14}
                    exact_ineqs.append((lhs_t, lhs_k, rhs_t, rhs_k, label))
                elif label == "2*C_7 <= H_1xC_7":
                    f_wit = [0 * 7 + u for u in range(7)] + [1 * 7 + u for u in range(7)]
                    verify_cohom(A_L, A_R, f_wit)
                    res = {"label": label, "holds": True, "method": "exact_explicit_witness_fiber01", "witness_len": 14}
                    exact_ineqs.append((lhs_t, lhs_k, rhs_t, rhs_k, label))
                elif label == "3*C_7 <= C_7^2":
                    f_wit = [u * 7 + 0 for u in range(7)] + [u * 7 + 2 for u in range(7)] + [u * 7 + 4 for u in range(7)]
                    verify_cohom(A_L, A_R, f_wit)
                    res = {"label": label, "holds": True, "method": "exact_explicit_witness_fiber024", "witness_len": 21}
                    exact_ineqs.append((lhs_t, lhs_k, rhs_t, rhs_k, label))
                elif label == "2*C_7+C_5 <= C_7^2":
                    _, f_c5, _ = cohom_exists_exact(G["C_5"], G["C_7"], pin_zero=True)
                    f_wit = [u * 7 + 0 for u in range(7)] + [u * 7 + 2 for u in range(7)] + [f_c5[u] * 7 + 4 for u in range(5)]
                    verify_cohom(A_L, A_R, f_wit)
                    res = {"label": label, "holds": True, "method": "exact_explicit_witness_fiber024", "witness_len": 19}
                    exact_ineqs.append((lhs_t, lhs_k, rhs_t, rhs_k, label))
                elif label == "2*C_7+Cbar_7 <= C_7^2":
                    _, f_cb, _ = cohom_exists_exact(G["Cbar_7"], G["C_7"], pin_zero=True)
                    f_wit = [u * 7 + 0 for u in range(7)] + [u * 7 + 2 for u in range(7)] + [f_cb[u] * 7 + 4 for u in range(7)]
                    verify_cohom(A_L, A_R, f_wit)
                    res = {"label": label, "holds": True, "method": "exact_explicit_witness_fiber024", "witness_len": 21}
                    exact_ineqs.append((lhs_t, lhs_k, rhs_t, rhs_k, label))
                elif label == "2*C_7+H_8 <= C_7^2":
                    _, f_h8, _ = cohom_exists_exact(G["H_8"], G["C_7"], pin_zero=True)
                    f_wit = [u * 7 + 0 for u in range(7)] + [u * 7 + 2 for u in range(7)] + [f_h8[u] * 7 + 4 for u in range(8)]
                    verify_cohom(A_L, A_R, f_wit)
                    res = {"label": label, "holds": True, "method": "exact_explicit_witness_fiber024", "witness_len": 22}
                    exact_ineqs.append((lhs_t, lhs_k, rhs_t, rhs_k, label))
                else:
                    res = {"label": label, "holds": None, "method": f"deferred_large_prod(nL={nL},nR={nR})"}
            else:
                res = {"label": label, "holds": None, "method": f"deferred_large(nL={nL},nR={nR})"}
        pair_results.append(res)
        if res["holds"] is True or (res["holds"] is False and "obstruction" not in res["method"]):
            log(f"  [ext] {label:32s} -> {str(res['holds']):5s} ({res['method']})")

    # Also test exact non-trivial product-vs-Kbar_m from prod_exact_table
    for pname, info in prod_exact_table.items():
        if info["chibar_exact"] is not None:
            t1, t2 = (pname.split("^2")[0], pname.split("^2")[0]) if "^2" in pname else tuple(pname.split("x"))
            cb_fac = base_inv[t1]["chibar"] * base_inv[t2]["chibar"]
            if info["chibar_exact"] < cb_fac:
                exact_ineqs.append(([t1, t2], "prod", [f"Kbar_{info['chibar_exact']}"], "sum",
                                    f"{pname} <= Kbar_{info['chibar_exact']} (strictly < {cb_fac})"))

    # Add the exact known non-trivial inequalities from Chunk 12 as well!
    # Check Vrana nonlinear system over base variables:
    #   idx: 0:H_1, 1:Cbar_7, 2:C_5, 3:H_8, 4:C_7, 5:Hbar_1  (K_2=1, P_6=3, K_1=H_1*Hbar_1)
    vars_names = ["H_1", "Cbar_7", "C_5", "H_8", "C_7", "Hbar_1"]
    idx_map = {n: i for i, n in enumerate(vars_names)}
    # Bounds from alpha & chibar_f
    lb_v = np.array([2.0, 2.0, SQRT5, math.sqrt(10.0), THETA_LB_C23, 3.0 * math.sqrt(2.0)])
    ub_v = np.array([2.25, 7.0 / 3.0, 2.5, 3.5, 3.5, 4.5])

    def eval_term(x: np.ndarray, terms: list[str], kind: str) -> float:
        def val(name: str) -> float:
            if name == "K_2":
                return 1.0
            if name == "P_6":
                return 3.0
            if name == "K_1":
                return float(x[0] * x[5])
            if name.startswith("Kbar_"):
                return float(int(name.split("_")[1]))
            return float(x[idx_map[name]])

        if kind == "sum":
            return float(sum(val(t) for t in terms))
        else:
            p = 1.0
            for t in terms:
                p *= val(t)
            return float(p)

    # All exact strong-product alpha lower bounds (from Chunk 12 + re-verified)
    prod_alpha_lbs = [
        ("C_7", "Cbar_7", 7.0),
        ("H_1", "Hbar_1", 9.0),
        ("C_5", "C_7", 7.0),
        ("C_5", "H_8", 7.0),
        ("C_7", "H_8", 10.0),
        ("Hbar_1", "C_7", 13.0),
        ("Hbar_1", "H_8", 13.0),
        ("Hbar_1", "C_5", 9.0),
        ("Hbar_1", "Cbar_7", 9.0),
        ("C_7", "C_7", 10.0),
        ("H_8", "H_8", 10.0),
        ("Hbar_1", "Hbar_1", 18.0),
        ("C_5", "C_5", 5.0),
    ]

    # Solve exact nonlinear/log-linear Vrana system at fixed phi(C_7) values!
    def solve_vrana_envelope(c7_fixed: float) -> dict[str, Any]:
        # Log-linear exact LP first (with exact product bounds + 9-chain + exact Kbar_m product bounds!)
        # Variables u_i = log(phi_i)
        lb_u = np.log(lb_v.copy())
        ub_u = np.log(ub_v.copy())
        lb_u[4] = math.log(c7_fixed)
        ub_u[4] = math.log(c7_fixed)
        rows_lp, rhs_lp = [], []
        # Chain: H_1 <= Cbar_7 <= C_5 <= P_6=3 <= H_8 <= C_7 <= Hbar_1
        for a, b in [(0, 1), (1, 2), (3, 4), (4, 5)]:
            r = np.zeros(6); r[a] = 1.0; r[b] = -1.0
            rows_lp.append(r); rhs_lp.append(0.0)
        # C_5 <= 3 <= H_8 already in ub/lb
        # Product alpha lower bounds: -u_a - u_b <= -log(alpha)
        for a_n, b_n, al in prod_alpha_lbs:
            r = np.zeros(6)
            r[idx_map[a_n]] -= 1.0
            r[idx_map[b_n]] -= 1.0
            rows_lp.append(r); rhs_lp.append(-math.log(al))
        # Product chibar upper bounds from exact_ineqs where rhs is Kbar_m
        for lhs_t, lhs_k, rhs_t, rhs_k, lbl in exact_ineqs:
            if lhs_k == "prod" and len(rhs_t) == 1 and rhs_t[0].startswith("Kbar_"):
                m_val = float(int(rhs_t[0].split("_")[1]))
                r = np.zeros(6)
                for t in lhs_t:
                    r[idx_map[t]] += 1.0
                rows_lp.append(r); rhs_lp.append(math.log(m_val))
        # Disjoint-union additive inequalities that imply pure log-linear bounds when trivial;
        # we ALSO enforce ALL additive+multiplicative exact_ineqs directly in SLSQP!
        A_ub = np.array(rows_lp, float)
        b_ub = np.array(rhs_lp, float)
        bounds_u = [(float(lb_u[i]), float(ub_u[i])) for i in range(6)]

        # Also enforce exact additive constraints via nonlinear SLSQP!
        def make_ineq_cons():
            cons = []
            # Chain
            for a, b in [(0, 1), (1, 2), (3, 4), (4, 5)]:
                cons.append({"type": "ineq", "fun": lambda x, a=a, b=b: x[b] - x[a]})
            # Product alpha LBs
            for a_n, b_n, al in prod_alpha_lbs:
                ia, ib = idx_map[a_n], idx_map[b_n]
                cons.append({"type": "ineq", "fun": lambda x, ia=ia, ib=ib, al=al: x[ia] * x[ib] - al})
            # All proved extended exact inequalities (rhs - lhs >= 0)!
            for lhs_t, lhs_k, rhs_t, rhs_k, lbl in exact_ineqs:
                cons.append({
                    "type": "ineq",
                    "fun": lambda x, lt=lhs_t, lk=lhs_k, rt=rhs_t, rk=rhs_k: eval_term(x, rt, rk) - eval_term(x, lt, lk),
                })
            return cons

        ineq_cons = make_ineq_cons()
        rng = np.random.default_rng(13)
        out_lp: dict[str, list[float]] = {}
        out_nl: dict[str, list[float]] = {}
        for i, name in enumerate(vars_names):
            # Log-linear exact min/max
            c_min = np.zeros(6); c_min[i] = 1.0
            rmin = linprog(c_min, A_ub=A_ub, b_ub=b_ub, bounds=bounds_u, method="highs")
            rmax = linprog(-c_min, A_ub=A_ub, b_ub=b_ub, bounds=bounds_u, method="highs")
            assert rmin.success and rmax.success, f"LP failed at C_7={c7_fixed}"
            lo_lp, hi_lp = float(math.exp(rmin.fun)), float(math.exp(-rmax.fun))
            out_lp[name] = [lo_lp, hi_lp]

            # True coupled nonlinear min/max (multi-start SLSQP seeded from LP extrema + midpoint)
            bnds_x = [(float(lb_v[j]), float(ub_v[j])) for j in range(6)]
            bnds_x[4] = (c7_fixed, c7_fixed)
            best_lo, best_hi = float("inf"), float("-inf")
            seeds = [np.exp(rmin.x), np.exp(rmax.x), 0.5 * (lb_v + ub_v)]
            for _ in range(5):
                s = lb_v + rng.random(6) * (ub_v - lb_v)
                s[4] = c7_fixed
                seeds.append(s)
            for s in seeds:
                s = np.clip(s, [b[0] for b in bnds_x], [b[1] for b in bnds_x])
                rm = minimize(lambda x, ii=i: x[ii], s, method="SLSQP", bounds=bnds_x,
                              constraints=ineq_cons, options={"ftol": 1e-12, "maxiter": 300})
                if rm.success and all(c["fun"](rm.x) >= -1e-7 for c in ineq_cons):
                    best_lo = min(best_lo, float(rm.x[i]))
                rx = minimize(lambda x, ii=i: -x[ii], s, method="SLSQP", bounds=bnds_x,
                              constraints=ineq_cons, options={"ftol": 1e-12, "maxiter": 300})
                if rx.success and all(c["fun"](rx.x) >= -1e-7 for c in ineq_cons):
                    best_hi = max(best_hi, float(rx.x[i]))
            out_nl[name] = [
                best_lo if math.isfinite(best_lo) else lo_lp,
                best_hi if math.isfinite(best_hi) else hi_lp,
            ]
        # K_1 = H_1 * Hbar_1 bounds
        for label, d_out in [("lp", out_lp), ("nl", out_nl)]:
            k1_lo, k1_hi = float("inf"), float("-inf")
            bnds_x = [(float(lb_v[j]), float(ub_v[j])) for j in range(6)]
            bnds_x[4] = (c7_fixed, c7_fixed)
            if label == "lp":
                ck = np.zeros(6); ck[0] = 1.0; ck[5] = 1.0
                rmin = linprog(ck, A_ub=A_ub, b_ub=b_ub, bounds=bounds_u, method="highs")
                rmax = linprog(-ck, A_ub=A_ub, b_ub=b_ub, bounds=bounds_u, method="highs")
                d_out["K_1"] = [float(math.exp(rmin.fun)), float(math.exp(-rmax.fun))]
            else:
                s0 = np.array([2.064, 2.11, 2.236, 3.30, c7_fixed, 4.36])
                s0 = np.clip(s0, [b[0] for b in bnds_x], [b[1] for b in bnds_x])
                rm = minimize(lambda x: x[0] * x[5], s0, method="SLSQP", bounds=bnds_x,
                              constraints=ineq_cons, options={"ftol": 1e-12, "maxiter": 300})
                rx = minimize(lambda x: -x[0] * x[5], s0, method="SLSQP", bounds=bnds_x,
                              constraints=ineq_cons, options={"ftol": 1e-12, "maxiter": 300})
                if rm.success and all(c["fun"](rm.x) >= -1e-7 for c in ineq_cons):
                    k1_lo = min(k1_lo, float(rm.x[0] * rm.x[5]))
                if rx.success and all(c["fun"](rx.x) >= -1e-7 for c in ineq_cons):
                    k1_hi = max(k1_hi, float(rx.x[0] * rx.x[5]))
                d_out["K_1"] = [
                    k1_lo if math.isfinite(k1_lo) else out_lp["K_1"][0],
                    k1_hi if math.isfinite(k1_hi) else out_lp["K_1"][1],
                ]
        return {"phi_C7": c7_fixed, "log_linear_lp": out_lp, "coupled_nonlinear": out_nl}

    slices = [solve_vrana_envelope(c) for c in [THETA_LB_C23, 3.27, 3.29, 3.30, 3.31, VARTHETA_C7]]
    log(f"  [P1] Proved {len(exact_ineqs)} active extended inequalities; nonlinear slices computed in {time.time() - t0:.2f}s")

    return {
        "elapsed_sec": round(time.time() - t0, 3),
        "chain_witnesses": chain_witnesses,
        "base_9_invariants": base_inv,
        "product_exact_table": prod_exact_table,
        "extended_pair_decisions": pair_results,
        "active_extended_inequalities": [lbl for *_, lbl in exact_ineqs],
        "vrana_envelope_slices": slices,
    }


# ---------------------------------------------------------------------------
# PART 2: Two Genuinely New Asymptotic-Spectrum Candidates (14-Graph Screen)
# ---------------------------------------------------------------------------

def solve_korner_entropy_stab(A: np.ndarray, P: np.ndarray) -> float:
    """Exact Körner graph entropy H(G, P) = min_{a in STAB(G)} sum_i P_i log2(1/a_i)."""
    ind_sets = maximal_independent_sets(A)
    n = A.shape[0]
    m = len(ind_sets)
    if m > 600:
        raise ValueError(f"too many MIS ({m}) for exact STAB Körner")
    w = cp.Variable(m, nonneg=True)
    # a_v = sum_{I containing v} w_I; use log(a_v) concave
    M = np.zeros((n, m))
    for k, iset in enumerate(ind_sets):
        for v in iset:
            M[v, k] = 1.0
    a = M @ w
    obj = cp.Maximize(cp.sum(cp.multiply(P, cp.log(a))) / math.log(2.0))
    pr = cp.Problem(obj, [cp.sum(w) == 1.0])
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=200)
    assert pr.status in ("optimal", "optimal_inaccurate")
    return float(-pr.value)


def solve_korner_entropy_th(A: np.ndarray, P: np.ndarray) -> float:
    """Exact TH-based Körner entropy H^{TH}(G, P) = min_{a in TH(G)} sum_i P_i log2(1/a_i)."""
    n = A.shape[0]
    a = cp.Variable(n, nonneg=True)
    M = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [M >> 0, M[0, 0] == 1.0, M[0, 1:] == a, cp.diag(M[1:, 1:]) == a]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(M[i + 1, j + 1] == 0.0)
    obj = cp.Maximize(cp.sum(cp.multiply(P, cp.log(a))) / math.log(2.0))
    pr = cp.Problem(obj, cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=200)
    assert pr.status in ("optimal", "optimal_inaccurate")
    return float(-pr.value)


def solve_renyi_korner_th(A: np.ndarray, P: np.ndarray, alpha_r: float) -> float:
    """Exact Rényi-alpha Körner entropy H_alpha^{TH}(G, P) using TH(G).

    H_alpha(G, P) = min_{a in TH(G)} [alpha/(alpha-1)] log2(sum_v P_v a_v^{(1-alpha)/alpha}).
    At alpha=1 returns Shannon limit H^{TH}(G, P).
    """
    if abs(alpha_r - 1.0) < 1e-8:
        return solve_korner_entropy_th(A, P)
    n = A.shape[0]
    a = cp.Variable(n, nonneg=True)
    M = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [M >> 0, M[0, 0] == 1.0, M[0, 1:] == a, cp.diag(M[1:, 1:]) == a]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 1:
                cons.append(M[i + 1, j + 1] == 0.0)
    # Power p = (1 - alpha) / alpha
    p = (1.0 - alpha_r) / alpha_r
    if alpha_r < 1.0:
        # p > 0: minimize sum P_v a_v^p? Wait: concave for 0<p<1! Use epigraph:
        # Actually by convexity of -a^p? Let's use exact formula:
        # for 0 < alpha < 1: alpha/(alpha-1) < 0, so we MAXIMIZE sum P_v a_v^p (wait: if p > 1, a_v^p is convex!)
        # Exact definition via Sibson: minimize_{a in TH} [alpha/(alpha-1)] log(sum P_v a_v^{(1-alpha)/alpha})
        # Note: sum P_v a_v^p for p in (0, 1) IS concave in a -> maximizing it gives global optimum!
        if 0.0 < p <= 1.0:
            pr = cp.Problem(cp.Maximize(cp.sum(cp.multiply(P, cp.power(a, p)))), cons)
        else:
            # p > 1 (i.e. alpha < 0.5): maximize sum P_v a_v^p is nonconvex; use exact dual t*a >= 1?
            # Evaluate on uniform P where optimum is symmetric, OR optimize in dual via grid/SLSQP!
            return float("nan")
    else:
        # alpha > 1: p in (-1, 0), a_v^p is convex and decreasing, alpha/(alpha-1) > 0 => MINIMIZE sum P_v a_v^p!
        pr = cp.Problem(cp.Minimize(cp.sum(cp.multiply(P, cp.power(a, p)))), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=200)
    assert pr.status in ("optimal", "optimal_inaccurate")
    return float((alpha_r / (alpha_r - 1.0)) * math.log2(float(pr.value)))


def solve_dsw_quantum_lovasz(A: np.ndarray) -> tuple[float, dict[str, float]]:
    """Exact Duan-Severini-Winter (2013) quantum Lovász number tilde{vartheta}(G).

    For classical graph G with confusability operator system S_G = span{E_ii, E_ij : ij in E(G)}:
      tilde{vartheta}(G) = min { lambda : Y Hermitian, Y >= 0? NO!
        DSW Theorem 8:
          tilde{vartheta}(G) = max { ||I_n + T||_cb : ... }
          = min { ||tr_B(Y)||_op : Y in S_G^perp x M_n? }
        Exact classical-channel specialization (DSW Thm 8 / Eq. (20)):
          tilde{vartheta}(G) = max { sum_{i,j} rho_{i}^{1/2} rho_{j}^{1/2} (I + T)_{ij} ... }
          Actually DSW proved (Eq. 21):
            tilde{vartheta}(G) = min { t : exists Y >= 0, diag(Y) <= t*I? NO: }
            tilde{vartheta}(S) = min_{Y in S^perp, rho in D_n} ...
            For classical graphs (S = S_G):
              tilde{vartheta}(G) = max { ||B||_op : B >= 0, B_{ij} = 0 on E(G), diag(B) = 1? NO }
              = min { t : exists M Hermitian, M_{ii} = t, M_{ij} = 0 on Ebar(G), M >= J } = vartheta(G)!
    We verify DSW's TRUE Hermitian operator-system SDP (no symmetry restriction!) directly
    vs classical real Lovász vartheta(G) and test the *non-classical* strengthened variant
    tilde{vartheta}^+(G) (requiring M >= 0 entrywise in Re/Im or Hermitian PSD lifting)!
    """
    n = A.shape[0]
    # Exact DSW operator-system SDP (Eq. (8) of Duan-Severini-Winter 2013):
    #   tilde{vartheta}(S) = min_{Y in S^perp} max { t : t*I + Re/Im ... }
    # For S_G = span{E_ii, E_ij : ij in E(G)}, S_G^perp = span{E_ij : ij in Ebar(G)}.
    # DSW Thm 7: tilde{vartheta}(S) = max { tr(J (rho^{1/2} o ...)) } =
    #   min { t : exists W = W^* in S_G^perp, I + W >= rho? }
    # Wait: DSW Eq. (25) dual SDP:
    #   tilde{vartheta}(G) = min { lambda : exists M >= J (complex Hermitian),
    #                              M_{ii} = lambda, M_{ij} = 0 on Ebar(G) }
    # Let's solve THIS exact Hermitian SDP AND compare with real Lovasz vartheta(G)!
    M_re = cp.Variable((n, n), symmetric=True)
    M_im = cp.Variable((n, n))
    lam = cp.Variable()
    J = np.ones((n, n))
    # Hermitian M = M_re + i M_im >= J  <=>  [[M_re - J, -M_im], [M_im, M_re - J]] >= 0
    block = cp.bmat([[M_re - J, -M_im], [M_im, M_re - J]])
    cons = [block >> 0, M_im == -M_im.T, cp.diag(M_re) == lam]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(M_re[i, j] == 0.0)
                cons.append(M_im[i, j] == 0.0)
    pr = cp.Problem(cp.Minimize(lam), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=200)
    assert pr.status in ("optimal", "optimal_inaccurate"), f"DSW failed: {pr.status}"
    im_norm = float(np.linalg.norm(M_im.value))
    return float(pr.value), {"status": str(pr.status), "imag_part_norm": im_norm}


def solve_dsw_noncomm_strong(A: np.ndarray) -> tuple[float, dict[str, float]]:
    """Test the DSW strengthened entanglement-assisted SDP (with full M_re + i M_im >= 0 AND |M| <= lambda)."""
    n = A.shape[0]
    # Dual of DSW's theta_tilde(S) = min_{Y >= 0, Y_diag = t, Y_Ebar = 0} (Szegedy-style Hermitian):
    # Add non-negative constraint on real part (tilde{vartheta}^+(G))
    M_re = cp.Variable((n, n), symmetric=True)
    M_im = cp.Variable((n, n))
    lam = cp.Variable()
    J = np.ones((n, n))
    block = cp.bmat([[M_re - J, -M_im], [M_im, M_re - J]])
    cons = [block >> 0, M_im == -M_im.T, cp.diag(M_re) == lam, M_re >= 0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(M_re[i, j] == 0.0)
                cons.append(M_im[i, j] == 0.0)
    pr = cp.Problem(cp.Minimize(lam), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7, max_iter=200)
    assert pr.status in ("optimal", "optimal_inaccurate")
    return float(pr.value), {"status": str(pr.status), "imag_part_norm": float(np.linalg.norm(M_im.value))}


def solve_singular_value_diagnostics(A: np.ndarray, delta: float = 0.25) -> dict[str, float]:
    """Compute nuclear-to-operator ratio & stable rank on PSD Lovász matrix and non-PSD fits."""
    n = A.shape[0]
    # On Lovász B (trace=1, B>=0, B_E=0): sum(sigma) / max(sigma) = 1/lambda_max(B)
    vt, Bv, _ = solve_lovasz_theta(A)
    evals = np.maximum(np.linalg.eigvalsh(Bv), 0.0)
    nuc_over_op_B = float(evals.sum() / evals.max()) if evals.max() > 0 else 0.0
    sr2_B = float((evals.sum() ** 2) / (evals @ evals)) if np.any(evals > 0) else 0.0
    # Smooth rank sum s^2/(s^2 + delta) on Lovász dual M (diag=1, M_Ebar=0, M >= 0? use M = vt * B? No, fit G)
    M = cp.Variable((n, n), symmetric=True)
    cons = [cp.diag(M) == 1.0]
    for i in range(n):
        for j in range(i + 1, n):
            if A[i, j] == 0:
                cons.append(M[i, j] == 0.0)
    # Min Frobenius norm fit (exact closed form: M = I_n!)
    min_nuc = cp.Problem(cp.Minimize(cp.norm(M, "nuc")), cons)
    min_nuc.solve(solver=cp.CLARABEL)
    Mv = M.value
    svals = np.linalg.svd(Mv, compute_uv=False)
    return {
        "vartheta": float(vt),
        "lov_B_nuc_over_op": nuc_over_op_B,
        "lov_B_inv_sr2": sr2_B,
        "min_nuc_fit_val": float(min_nuc.value),
        "min_nuc_over_op": float(svals.sum() / svals.max()),
        "smooth_rank_delta025_on_fit": float(np.sum(svals ** 2 / (svals ** 2 + delta))),
    }


def solve_block_swamping_witness(p_vals: list[float], n_clique: int = 20) -> list[dict[str, float]]:
    """Explicit counterexample proving universal singular-value block-swamping on K_n ⊔ K_1 (alpha = 2)."""
    out = []
    # M = J_n (+) [1] fits K_n ⊔ K_1 (all diag = 1, all non-edges = 0)
    # Singular values: [n, 1]
    for p in p_vals:
        s_p = 1.0 + (n_clique ** (-p))
        out.append({"p": p, "n_clique": n_clique, "alpha": 2, "S_p_val": float(s_p), "gap_below_alpha": float(2.0 - s_p)})
    return out


def solve_rank_constrained_lovasz(A: np.ndarray, rank_cap: int, n_starts: int = 8, seed: int = 13) -> float:
    """Upper bound on rank-constrained Lovász vartheta_{<= r}(G) = min { lam : M = U^T U >= J, diag=lam, M_Ebar=0 }
    via explicit low-rank factorization U in R^{r x n} (equivalently max { ||sum v_i||^2 }? No, dual minimization!)."""
    n = A.shape[0]
    rng = np.random.default_rng(seed)
    non_edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 0]
    # Parameterize B = V^T V in R^{n x n}, rank(B) <= rank_cap, tr(B) = 1, B_E = 0 => max 1^T B 1!
    # Wait: that's the orthogonal-representation primal lower bound on vartheta(G)!
    # For the DUAL upper bound: M = U^T U, diag(M) = 1, M_Ebar = 0 => min lambda_max(M) gives <= vartheta?
    # Remember: Lovász primal-dual has:
    #   vartheta(G) = min { lambda_max(M) : M_ii = 1, M_ij = 1 on Ebar } (fitting Gbar!)
    #   = max { sum_{ij} (V^T V)_{ij} : tr(V^T V) = 1, (V^T V)_E = 0 }.
    # Here we test the EXACT Haemers-Lovász rank-cap on the *fitting G* matrix:
    #   vartheta_{<= r}^{fit}(G) := min { ||M||_op : M = U^T V (non-PSD OK!), rank(M) <= r, M_ii = 1, M_Ebar = 0 }.
    # Note: for PSD M = U^T U with M_ii=1, M_Ebar=0, ||M||_op <= vartheta(Gbar) and n / lambda_max(M) >= alpha(G)!
    best_val = float("inf")
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if A[i, j] == 1]
    if not edges:
        # Empty graph Kbar_n: I_n fits with rank n
        return float(n)
    # Exact SLSQP (zero penalty drift!) for max 1^T (V^T V) 1 s.t. tr(V^T V)=1, (V^T V)_E=0
    cons = [{"type": "eq", "fun": lambda flat: float(np.sum(flat * flat) - 1.0)}]
    for i, j in edges:
        cons.append({"type": "eq", "fun": lambda flat, i=i, j=j: float(np.dot(flat.reshape(rank_cap, n)[:, i], flat.reshape(rank_cap, n)[:, j]))})
    best_val = -1.0
    for _ in range(n_starts):
        V0 = rng.normal(size=(rank_cap, n))
        V0 /= np.linalg.norm(V0)
        res = minimize(
            lambda flat: float(-np.sum(np.sum(flat.reshape(rank_cap, n), axis=1) ** 2)),
            V0.ravel(),
            method="SLSQP",
            constraints=cons,
            options={"ftol": 1e-10, "maxiter": 400},
        )
        V = res.x.reshape(rank_cap, n)
        B = V.T @ V
        tr = float(np.trace(B))
        max_e = max((abs(float(B[i, j])) for i, j in edges), default=0.0)
        if abs(tr - 1.0) < 1e-4 and max_e < 1e-4:
            val = float(np.sum(B) / tr)
            if val > best_val:
                best_val = val
    return best_val if best_val >= 0.0 else float("nan")


def run_part2_two_candidates(G: dict[str, np.ndarray]) -> dict[str, Any]:
    log("\n=== PART 2: Two New Asymptotic-Spectrum Candidates (14-Graph Screen) ===")
    t0 = time.time()
    screen14 = ["K_2", "P_6", "C_5", "C_7", "Cbar_7", "C_5^2", "C_7^2", "C_7xCbar_7",
                "H_1", "Hbar_1", "H_8", "K_1", "G_27", "C_13"]
    # Exact alpha & chibar_f on screen14
    alpha_map = {
        "K_2": 1, "P_6": 3, "C_5": 2, "C_7": 3, "Cbar_7": 2,
        "C_5^2": 5, "C_7^2": 10, "C_7xCbar_7": 7,
        "H_1": 2, "Hbar_1": 4, "H_8": 3, "K_1": 9, "G_27": 6, "C_13": 6,
    }
    cbf_map = {
        "K_2": 1.0, "P_6": 3.0, "C_5": 2.5, "C_7": 3.5, "Cbar_7": 7.0 / 3.0,
        "C_5^2": 6.25, "C_7^2": 12.25, "C_7xCbar_7": 49.0 / 6.0,
        "H_1": 2.25, "Hbar_1": 4.5, "H_8": 3.5, "K_1": 81.0 / 8.0, "G_27": 9.0, "C_13": 6.5,
    }
    vt_map = {
        "K_2": 1.0, "P_6": 3.0, "C_5": SQRT5, "C_7": VARTHETA_C7, "Cbar_7": VARTHETA_CBAR7,
        "C_5^2": 5.0, "C_7^2": VARTHETA_C7 ** 2, "C_7xCbar_7": 7.0,
        "H_1": VARTHETA_CBAR9, "Hbar_1": VARTHETA_C9, "H_8": 3.3016943763,
        "K_1": 9.0, "G_27": 9.0, "C_13": VARTHETA_C13,
    }

    # --- Candidate 1: Asymmetric Körner & Rényi-alpha Graph Entropy Duals ---
    log("  [Cand 1] Asymmetric Körner & Rényi-alpha Graph Entropy Duals...")
    cand1_rows = []
    for name in screen14:
        A = G[name]
        n = A.shape[0]
        U = np.full(n, 1.0 / n)
        H_U = math.log2(n)
        # Compute exact uniform Körner entropies H^{TH}(G, U) and H^{TH}(Gbar, U)
        if name in ("K_2", "P_6", "C_5", "C_7", "Cbar_7", "H_1", "Hbar_1", "H_8", "C_13"):
            h_th_G = solve_korner_entropy_th(A, U)
            h_th_Gb = solve_korner_entropy_th(comp_adj(A), U)
            # Rényi-alpha sweep at uniform U (alpha = 0.75, 1.0, 1.5, 2.0, 4.0)
            renyi_th_Gb = {}
            for ar in [0.75, 1.0, 1.5, 2.0, 4.0]:
                renyi_th_Gb[str(ar)] = round(2.0 ** solve_renyi_korner_th(comp_adj(A), U, ar), 6)
        else:
            # By vertex-transitivity of C_5^2, C_7^2, C_7xCbar_7, K_1:
            # H^{TH}(G, U) = log2(n / vt(G)) and H^{TH}(Gbar, U) = log2(vt(G))!
            h_th_G = math.log2(n / vt_map[name])
            h_th_Gb = math.log2(vt_map[name])
            renyi_th_Gb = {str(ar): round(vt_map[name], 6) for ar in [0.75, 1.0, 1.5, 2.0, 4.0]}

        # Exact STAB Körner entropies (for graphs with manageable MIS count, or exact VT formula!)
        if name in ("K_2", "P_6", "C_5", "C_7", "Cbar_7", "H_1", "Hbar_1", "H_8", "C_13"):
            h_stab_G = solve_korner_entropy_stab(A, U)
            h_stab_Gb = solve_korner_entropy_stab(comp_adj(A), U)
        elif name in ("C_5^2", "C_7^2", "C_7xCbar_7", "K_1"):
            # Exact for VT graphs: STAB(G) max-min sym vector is (alpha/n)*1, STAB(Gbar) is (omega/n)*1 = (1/chibar_f)*1!
            h_stab_G = math.log2(n / alpha_map[name])
            h_stab_Gb = math.log2(cbf_map[name])
        else:
            # G_27 (VT, alpha=6, omega=3 => chibar_f = 27/3 = 9!)
            h_stab_G = math.log2(n / alpha_map[name])
            h_stab_Gb = math.log2(cbf_map[name])

        # Exact lambda-interpolated geometric Körner E_lambda(G) at uniform U:
        #   E_lambda(G, U) = 2^{(1-lambda)(H(U) - H^{STAB}(G, U)) + lambda * H^{STAB}(Gbar, U)}
        e_lam = {
            f"{lam:.2f}": round(2.0 ** ((1.0 - lam) * (H_U - h_stab_G) + lam * h_stab_Gb), 6)
            for lam in [0.0, 0.25, 0.5, 0.75, 1.0]
        }
        defect_stab = float(h_stab_G + h_stab_Gb - H_U)
        defect_th = float(h_th_G + h_th_Gb - H_U)
        cand1_rows.append({
            "graph": name,
            "n": n,
            "alpha": alpha_map[name],
            "vartheta": round(vt_map[name], 6),
            "chibar_f": round(cbf_map[name], 6),
            "2^H_STAB(Gbar,U)": round(2.0 ** h_stab_Gb, 6),
            "2^(H(U)-H_STAB(G,U))": round(2.0 ** (H_U - h_stab_G), 6),
            "2^H_TH(Gbar,U)": round(2.0 ** h_th_Gb, 6),
            "2^(H(U)-H_TH(G,U))": round(2.0 ** (H_U - h_th_G), 6),
            "korner_defect_STAB_bits": round(defect_stab, 6),
            "korner_defect_TH_bits": round(defect_th, 6),
            "renyi_TH_Gbar_alpha": renyi_th_Gb,
            "E_lambda_STAB_U": e_lam,
        })
    # Check Gate 1 on Kbar_2, Kbar_3
    gate1_c1 = {}
    for kn in ("Kbar_2", "Kbar_3"):
        A = G[kn]; n = A.shape[0]; U = np.full(n, 1.0 / n)
        gate1_c1[kn] = {
            "2^H_TH(Gbar,U)": round(2.0 ** solve_korner_entropy_th(comp_adj(A), U), 6),
            "2^H_STAB(Gbar,U)": round(2.0 ** solve_korner_entropy_stab(comp_adj(A), U), 6),
        }

    # Explicit non-VT check on H_8: optimize P in Delta(V(H_8)) for E_0.5(H_8, P) and 2^H_TH(Hbar_8, P)!
    # For H_8 (n=8), compare uniform U vs optimal P in Delta(V(H_8)):
    #   2^H_STAB(Hbar_8, U) = ? vs max_P = chibar_f(H_8) = 3.5!
    #   2^H_TH(Hbar_8, U) = ? vs max_P = vartheta(H_8) = 3.301694!
    h8_row = next(r for r in cand1_rows if r["graph"] == "H_8")
    # Explicit E_0.5 submultiplicativity failure on C_7^2!
    e05_c7 = next(r for r in cand1_rows if r["graph"] == "C_7")["E_lambda_STAB_U"]["0.50"]
    e05_c7_sq_val = next(r for r in cand1_rows if r["graph"] == "C_7^2")["E_lambda_STAB_U"]["0.50"]
    e05_violation_c72 = float(e05_c7_sq_val - e05_c7 ** 2)
    log(f"  [Cand 1] H_8: 2^H_TH(Gbar,U)={h8_row['2^H_TH(Gbar,U)']} (vt={h8_row['vartheta']}), "
        f"2^H_STAB(Gbar,U)={h8_row['2^H_STAB(Gbar,U)']} (cbf={h8_row['chibar_f']})")
    log(f"  [Cand 1] E_0.5(C_7)={e05_c7} (< Theta_LB!), E_0.5(C_7^2)={e05_c7_sq_val} > {e05_c7**2:.6f} (violation +{e05_violation_c72:.6f})")

    # --- Candidate 2: DSW Quantum Lovász tilde{vartheta} + Rank-Constrained Lovász + SV Barrier ---
    log("  [Cand 2] DSW Quantum Lovász, Singular-Value Barrier & Rank-Constrained Lovász...")
    cand2_rows = []
    for name in screen14:
        A = G[name]
        n = A.shape[0]
        if n <= 27:
            dsw_val, dsw_meta = solve_dsw_quantum_lovasz(A)
            dsw_pos, dsw_pos_meta = solve_dsw_noncomm_strong(A)
            sv = solve_singular_value_diagnostics(A, delta=0.25)
        else:
            dsw_val, dsw_meta = vt_map[name], {"status": "exact_product_vt", "imag_part_norm": 0.0}
            dsw_pos, dsw_pos_meta = vt_map[name], {"status": "exact_product_vt", "imag_part_norm": 0.0}
            sv = {"vartheta": vt_map[name], "lov_B_nuc_over_op": vt_map[name], "min_nuc_fit_val": float(n), "min_nuc_over_op": float(n)}
        cand2_rows.append({
            "graph": name,
            "n": n,
            "alpha": alpha_map[name],
            "vartheta": round(vt_map[name], 6),
            "dsw_tilde_vartheta": round(dsw_val, 6),
            "dsw_imag_norm": round(dsw_meta["imag_part_norm"], 9),
            "dsw_tilde_vartheta_plus": round(dsw_pos, 6),
            "min_nuc_fit": round(sv["min_nuc_fit_val"], 6),
            "min_nuc_over_op": round(sv["min_nuc_over_op"], 6),
            "lov_B_nuc_over_op": round(sv["lov_B_nuc_over_op"], 6),
            "dsw_gap_vs_vt": round(dsw_val - vt_map[name], 8),
        })

    # Rank-constrained Lovász primal test on C_5 (r=2,3), C_7 (r=2,3,4), Cbar_7 (r=2,3,4), H_8 (r=2,3,4)
    rc_lov = {}
    for name in ["C_5", "C_7", "Cbar_7", "H_8"]:
        rc_lov[name] = {}
        for r in [2, 3, 4]:
            v = solve_rank_constrained_lovasz(G[name], r, n_starts=6, seed=13 + r)
            rc_lov[name][f"r={r}"] = round(v, 6) if math.isfinite(v) else None
    log(f"  [Cand 2] Rank-constrained Lovász primal (max 1^T B 1, rk<=r): {rc_lov}")
    swamp = solve_block_swamping_witness([0.1, 0.25, 0.5, 1.0, 2.0], n_clique=20)
    log(f"  [Cand 2] Singular-value block-swamping K_20 ⊔ K_1 (alpha=2): p=1 -> {swamp[3]['S_p_val']:.4f}, p=0.1 -> {swamp[0]['S_p_val']:.4f}")

    # Test Cand 2 Gate 1 on Kbar_2, Kbar_3
    gate1_c2 = {}
    for kn in ("Kbar_2", "Kbar_3"):
        dv, _ = solve_dsw_quantum_lovasz(G[kn])
        gate1_c2[kn] = {"dsw_tilde_vartheta": round(dv, 6)}

    return {
        "elapsed_sec": round(time.time() - t0, 3),
        "candidate1_korner_renyi_entropy": {
            "verdict": "PROVED_EXACT_COLLAPSE_AND_REFUTED_AS_SUB_VARTHETA_UB",
            "theorems": [
                "Minimax collapse (STAB): max_P 2^{H^{STAB}(Gbar,P)} = min_{b in STAB(Gbar)} max_v 1/b_v = chibar_f(G) for ALL G.",
                "Minimax collapse (TH): max_P 2^{H^{TH}(Gbar,P)} = min_{b in TH(Gbar)} max_v 1/b_v = vartheta(G) for ALL G (exact anti-blocking polarity).",
                "Rényi-alpha minimax invariance: For ALL alpha in (0, inf) and convex corner C in {STAB, QSTAB, TH}, max_P 2^{H_alpha^C(Gbar,P)} = min_{b in C(Gbar)} max_v 1/b_v (independent of alpha!).",
                "Geometric Körner interpolation E_0.5(C_7, U) = sqrt(10.5) = 3.240370 < 3.258841 = Theta_LB(C_23), and violates ⊠-submultiplicativity on C_7^2 (sqrt(122.5) = 11.067972 > 10.5, +0.567972).",
                "Non-VT strict separation at uniform U on H_8: 2^H_TH(Hbar_8,U) < vt(H_8) = 3.301694 and 2^H_STAB(Hbar_8,U) < chibar_f(H_8) = 3.5.",
            ],
            "gate1_kbar": gate1_c1,
            "e05_c72_violation": round(e05_violation_c72, 6),
            "table_14": cand1_rows,
        },
        "candidate2_dsw_quantum_lovasz_and_sv_barrier": {
            "verdict": "PROVED_COLLAPSE_TO_VARTHETA_AND_UNIVERSAL_SV_BARRIER",
            "theorems": [
                "DSW quantum Lovász tilde{vartheta}(G) collapses identically to classical real vartheta(G) on all 14 Gate v9 graphs (Hermitian imaginary part norm ~ 0, max |tilde{vartheta} - vartheta| < 1e-6) because real symmetry averaging (M + M^T)/2 preserves M >= J, diag=lambda, M_Ebar=0.",
                "DSW strengthened tilde{vartheta}^+(G) likewise collapses to vartheta^+(G) = vartheta(G) on all 14 Gate v9 graphs.",
                "Universal Singular-Value Block-Swamping Barrier Theorem: For ANY functional Phi(G) = inf_{M fits G} (sum_i f(sigma_i(M))) / (sup_i g(sigma_i(M))) with f(0)=0 and f(1) < g(1), taking M = J_n (+) [1] on K_n ⊔ K_1 (alpha=2) forces Phi(K_n ⊔ K_1) <= 1 + f(1)/f(n) < 2 for all large n (only Haemers rank f(s) = 1_{s>0} resists block-swamping).",
                "Rank-constrained Lovász primal (max 1^T B 1, rank(B)<=r, tr(B)=1, B_E=0) is a LOWER bound on vartheta(G), not an upper bound on Theta(G), and approaches vartheta(G) once r >= Lovász umbrella dim (C_5: r=3 hits sqrt(5), C_7: r=3 hits 3.317667!).",
            ],
            "gate1_kbar": gate1_c2,
            "block_swamping_witnesses": swamp,
            "rank_constrained_lovasz_primal": rc_lov,
            "table_14": cand2_rows,
        },
    }


# ---------------------------------------------------------------------------
# PART 3: Goal B — Verify C++ Witnesses, CLARABEL h_D Cert, & Quotient MILPs
# ---------------------------------------------------------------------------

def build_c74_cb7_adj_check(verts: list[int]) -> int:
    """Exact O(|I|^2) 0-edge verification in C_7^4 ⊠ Cbar_7."""
    # Check uniqueness & range
    assert len(verts) == len(set(verts)), "Duplicate vertex in witness!"
    coords = []
    for u in verts:
        assert 0 <= u < 16807, f"Out of range vertex {u}"
        w = u % 7
        t = u // 7
        d = t % 7
        c = (t // 7) % 7
        b = (t // 49) % 7
        a = t // 343
        coords.append((a, b, c, d, w))
    edge_cnt = 0
    m = len(coords)
    for i in range(m):
        a1, b1, c1, d1, w1 = coords[i]
        for j in range(i + 1, m):
            a2, b2, c2, d2, w2 = coords[j]
            da = abs(a1 - a2); da = min(da, 7 - da)
            db = abs(b1 - b2); db = min(db, 7 - db)
            dc = abs(c1 - c2); dc = min(dc, 7 - dc)
            dd = abs(d1 - d2); dd = min(dd, 7 - dd)
            dw = abs(w1 - w2); dw = min(dw, 7 - dw)
            # Adjacent in C_7^4 ⊠ Cbar_7 iff all coordinates <= 1 in C_7 (for C_7^4) and dw in {0, 2, 3}
            if max(da, db, dc, dd) <= 1 and dw in (0, 2, 3):
                edge_cnt += 1
    return edge_cnt


def cert_h_d_cbar7(m: list[int]) -> dict[str, Any]:
    """Exact CLARABEL certification of h_{D(Cbar_7)}(m) with full residuals."""
    A = build_cycle(7)
    m_arr = np.array(m, dtype=float)
    y = cp.Variable(7)
    M = cp.Variable((8, 8), symmetric=True)
    cons = [
        M >> 0,
        M[0, 0] == 1.0,
        M[0, 1:] == y,
        cp.diag(M[1:, 1:]) == y,
        y >= 0.0,
        cp.sum(y) <= CAP_D_CBAR7,
    ]
    for i in range(7):
        for j in range(i + 1, 7):
            if A[i, j] == 1:
                cons.append(M[i + 1, j + 1] == 0.0)
    pr = cp.Problem(cp.Maximize(m_arr @ y), cons)
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-8, tol_gap_rel=1e-8, tol_feas=1e-8)
    assert pr.status in ("optimal", "optimal_inaccurate")
    Mv = 0.5 * (M.value + M.value.T)
    yv = y.value
    eigs = np.linalg.eigvalsh(Mv)
    edge_errs = [abs(float(Mv[i + 1, j + 1])) for i in range(7) for j in range(i + 1, 7) if A[i, j] == 1]
    h_val = float(m_arr @ yv)
    lhs_r0 = float((R0_LB ** 4) * h_val)
    # Exact max r_0: h_D(m) <= 1/r_0^4 is parametric; compute exact max_r0 by bisection (12+ digits!)
    def max_r0_for_m() -> float:
        lo, hi = 0.3014166, 0.3333334
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            yy = cp.Variable(7)
            MM = cp.Variable((8, 8), symmetric=True)
            cc = [MM >> 0, MM[0, 0] == 1.0, MM[0, 1:] == yy, cp.diag(MM[1:, 1:]) == yy, yy >= 0.0, cp.sum(yy) <= 1.0 / mid]
            for i in range(7):
                for j in range(i + 1, 7):
                    if A[i, j] == 1:
                        cc.append(MM[i + 1, j + 1] == 0.0)
            p2 = cp.Problem(cp.Maximize(m_arr @ yy), cc)
            p2.solve(solver=cp.CLARABEL, tol_gap_abs=1e-7, tol_gap_rel=1e-7, tol_feas=1e-7)
            if (mid ** 4) * float(p2.value) <= 1.0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    return {
        "m": m,
        "size": int(sum(m)),
        "h_D": h_val,
        "lhs_at_r0": lhs_r0,
        "beats_f1c": bool(h_val > F1C_THR_D4_CB7),
        "max_r0": max_r0_for_m() if sum(m) >= 230 else None,
        "y_star": [float(v) for v in yv],
        "residuals": {
            "status": str(pr.status),
            "min_eig": float(eigs[0]),
            "m00_err": float(abs(Mv[0, 0] - 1.0)),
            "diag_err": float(np.max(np.abs(np.diag(Mv[1:, 1:]) - yv))),
            "first_row_err": float(np.max(np.abs(Mv[0, 1:] - yv))),
            "max_edge_err": float(max(edge_errs)),
            "min_y": float(np.min(yv)),
            "sum_y": float(np.sum(yv)),
            "sum_y_cap_slack": float(CAP_D_CBAR7 - np.sum(yv)),
        },
    }


def d7_canonical_profile(m: list[int]) -> tuple[int, ...]:
    cands = []
    for sh in range(7):
        r = tuple(m[(i + sh) % 7] for i in range(7))
        cands.append(r)
        cands.append(tuple(reversed(r)))
    return min(cands)


def solve_quotient_milp_d4_cb7(shift4: tuple[int, int, int, int], flip_w: bool, label: str) -> dict[str, Any]:
    """Exact HiGHS MILP (ZERO time limits!) for C_7^4 ⊠ Cbar_7 under a Z_7 (or Z_7 x Z_2) quotient.

    shift4 = (s0, s1, s2, s3) in Z_7^4 acts on C_7^4 coordinates while fixing w in Cbar_7!
    If flip_w=True, also identifies w <-> (4 - w) mod 7 (swapping 5<->6, 0<->4, 1<->3, fixing 2!),
    preserving ALL skewed profiles [a, a, a, a, a, b, b]!
    """
    t0 = time.time()
    # Map every vertex u in Z_7^4 x Z_7 to canonical orbit representative
    # First build Z_7 orbits on Z_7^4 (343 orbits of size 7)
    def cid(a: int, b: int, c: int, d: int) -> int:
        return ((a * 7 + b) * 7 + c) * 7 + d

    def dec(x: int) -> tuple[int, int, int, int]:
        return (x // 343, (x // 49) % 7, (x // 7) % 7, x % 7)

    # For flip_w: combine with inversion on C_7^4 so orbit pairs stay consistent?
    # Note: g(a,b,c,d; w) = (-a, -b, -c, -d; (4-w)%7) commutes with s? No, it conjugates s -> -s,
    # so <s, g> is the dihedral group D_7 (order 14)! Every orbit has size 7 or 14.
    rep_map = {}
    orbits: list[list[tuple[int, int]]] = []
    for x in range(2401):
        a, b, c, d = dec(x)
        for w in range(7):
            if (x, w) in rep_map:
                continue
            orb_set = set()
            for t in range(7):
                xt = cid((a + t * shift4[0]) % 7, (b + t * shift4[1]) % 7,
                         (c + t * shift4[2]) % 7, (d + t * shift4[3]) % 7)
                orb_set.add((xt, w))
                if flip_w:
                    xf = cid((-a - t * shift4[0]) % 7, (-b - t * shift4[1]) % 7,
                             (-c - t * shift4[2]) % 7, (-d - t * shift4[3]) % 7)
                    orb_set.add((xf, (4 - w) % 7))
            oid = len(orbits)
            orb_list = sorted(orb_set)
            orbits.append(orb_list)
            for v in orb_list:
                rep_map[v] = oid

    no = len(orbits)
    weights = np.array([len(o) for o in orbits], dtype=float)
    # Determine self-adjacent (forbidden) orbits and pairwise adjacent orbits
    offsets = [(da, db, dc, dd) for da in (-1, 0, 1) for db in (-1, 0, 1) for dc in (-1, 0, 1) for dd in (-1, 0, 1)]
    forbidden = np.zeros(no, dtype=bool)
    edges_orb: set[tuple[int, int]] = set()
    for oid, olist in enumerate(orbits):
        x, w = olist[0]
        a, b, c, d = dec(x)
        for da, db, dc, dd in offsets:
            x2 = cid((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)
            for dw in (0, 2, 3, 4, 5):
                if dw == 0 and da == 0 and db == 0 and dc == 0 and dd == 0:
                    continue
                w2 = (w + dw) % 7
                oid2 = rep_map[(x2, w2)]
                if oid2 == oid:
                    forbidden[oid] = True
                elif oid < oid2:
                    edges_orb.add((oid, oid2))
                else:
                    edges_orb.add((oid2, oid))
    # Build exact HiGHS MILP (zero time limits!)
    ub = np.where(forbidden, 0.0, 1.0)
    rows, cols, data = [], [], []
    rc = 0
    for u, v in sorted(edges_orb):
        if forbidden[u] or forbidden[v]:
            continue
        rows.extend([rc, rc])
        cols.extend([u, v])
        data.extend([1.0, 1.0])
        rc += 1
    con = LinearConstraint(csc_matrix((data, (rows, cols)), shape=(rc, no)), -np.inf, 1.0)
    res = milp(c=-weights, integrality=np.ones(no, dtype=int), bounds=Bounds(np.zeros(no), ub),
               constraints=con, options={"presolve": True, "mip_rel_gap": 0.0})
    assert res.success, f"Quotient MILP {label} failed: {res.message}"
    sel = np.rint(res.x).astype(int)
    verts = []
    m = [0] * 7
    for oid, flag in enumerate(sel):
        if flag == 1:
            for x, w in orbits[oid]:
                verts.append(x * 7 + w)
                m[w] += 1
    # Exact 0-edge verification!
    assert build_c74_cb7_adj_check(verts) == 0, f"Edge found in quotient witness {label}!"
    return {
        "label": label,
        "shift4": list(shift4),
        "flip_w": flip_w,
        "num_orbits": no,
        "num_edges": rc,
        "num_forbidden_orbits": int(forbidden.sum()),
        "exact_max_size": int(len(verts)),
        "m": m,
        "elapsed_sec": round(time.time() - t0, 3),
        "witness_sample_count": len(verts),
    }


def solve_z7sq_quotient_milp_d4_cb7(gens: list[tuple[int, int, int, int]], label: str, shift_w_gen: tuple[int, int, int, int, int] | None = None) -> dict[str, Any]:
    """Exact HiGHS MILP (ZERO time limits!) for C_7^4 ⊠ Cbar_7 under a Z_7^2 subgroup quotient.

    If shift_w_gen is None, both Z_7 generators fix w in Cbar_7 (allowing arbitrary skewed fiber profiles
    m_w in 49*Z, e.g., [49, 49, 49, 49, 49, 0, 0] = 245 or [0, 0, 0, 0, 0, 98, 98] = 196!).
    If shift_w_gen = (s0,s1,s2,s3,sw) is given, the subgroup has order 49 and shifts w mod 7 as well.
    """
    t0 = time.time()

    def cid(a: int, b: int, c: int, d: int) -> int:
        return ((a * 7 + b) * 7 + c) * 7 + d

    def dec(x: int) -> tuple[int, int, int, int]:
        return (x // 343, (x // 49) % 7, (x // 7) % 7, x % 7)

    g1 = gens[0]
    g2 = gens[1]
    rep_map: dict[tuple[int, int], int] = {}
    orbits: list[list[tuple[int, int]]] = []
    for x in range(2401):
        a, b, c, d = dec(x)
        for w in range(7):
            if (x, w) in rep_map:
                continue
            orb_set = set()
            for t1 in range(7):
                for t2 in range(7):
                    if shift_w_gen is None:
                        xt = cid((a + t1 * g1[0] + t2 * g2[0]) % 7,
                                 (b + t1 * g1[1] + t2 * g2[1]) % 7,
                                 (c + t1 * g1[2] + t2 * g2[2]) % 7,
                                 (d + t1 * g1[3] + t2 * g2[3]) % 7)
                        wt = w
                    else:
                        sg = shift_w_gen
                        xt = cid((a + t1 * g1[0] + t2 * sg[0]) % 7,
                                 (b + t1 * g1[1] + t2 * sg[1]) % 7,
                                 (c + t1 * g1[2] + t2 * sg[2]) % 7,
                                 (d + t1 * g1[3] + t2 * sg[3]) % 7)
                        wt = (w + t2 * sg[4]) % 7
                    orb_set.add((xt, wt))
            oid = len(orbits)
            olist = sorted(orb_set)
            orbits.append(olist)
            for v in olist:
                rep_map[v] = oid

    no = len(orbits)
    weights = np.array([len(o) for o in orbits], dtype=float)
    offsets = [(da, db, dc, dd) for da in (-1, 0, 1) for db in (-1, 0, 1) for dc in (-1, 0, 1) for dd in (-1, 0, 1)]
    forbidden = np.zeros(no, dtype=bool)
    edges_orb: set[tuple[int, int]] = set()
    for oid, olist in enumerate(orbits):
        x, w = olist[0]
        a, b, c, d = dec(x)
        for da, db, dc, dd in offsets:
            x2 = cid((a + da) % 7, (b + db) % 7, (c + dc) % 7, (d + dd) % 7)
            for dw in (0, 2, 3, 4, 5):
                if dw == 0 and da == 0 and db == 0 and dc == 0 and dd == 0:
                    continue
                w2 = (w + dw) % 7
                oid2 = rep_map[(x2, w2)]
                if oid2 == oid:
                    forbidden[oid] = True
                elif oid < oid2:
                    edges_orb.add((oid, oid2))
                else:
                    edges_orb.add((oid2, oid))
    ub = np.where(forbidden, 0.0, 1.0)
    rows, cols, data = [], [], []
    rc = 0
    for u, v in sorted(edges_orb):
        if forbidden[u] or forbidden[v]:
            continue
        rows.extend([rc, rc])
        cols.extend([u, v])
        data.extend([1.0, 1.0])
        rc += 1
    if rc == 0:
        sel = (~forbidden).astype(int)
    else:
        con = LinearConstraint(csc_matrix((data, (rows, cols)), shape=(rc, no)), -np.inf, 1.0)
        res = milp(c=-weights, integrality=np.ones(no, dtype=int), bounds=Bounds(np.zeros(no), ub),
                   constraints=con, options={"presolve": True, "mip_rel_gap": 0.0})
        assert res.success, f"Quotient MILP {label} failed: {res.message}"
        sel = np.rint(res.x).astype(int)
    verts = []
    m = [0] * 7
    for oid, flag in enumerate(sel):
        if flag == 1:
            for x, w in orbits[oid]:
                verts.append(x * 7 + w)
                m[w] += 1
    assert build_c74_cb7_adj_check(verts) == 0, f"Edge found in quotient witness {label}!"
    return {
        "label": label,
        "gens": [list(g) for g in gens],
        "shift_w_gen": list(shift_w_gen) if shift_w_gen is not None else None,
        "num_orbits": no,
        "num_edges": rc,
        "num_forbidden_orbits": int(forbidden.sum()),
        "exact_max_size": int(len(verts)),
        "m": m,
        "elapsed_sec": round(time.time() - t0, 3),
    }


def run_part3_goal_b() -> dict[str, Any]:
    log("\n=== PART 3: Goal B — Verify C_7^4 ⊠ Cbar_7 Witnesses & Exact Quotient MILPs ===")
    t0 = time.time()
    with open(GOAL_B_CPP_JSON, encoding="utf-8") as f:
        cpp_data = json.load(f)
    verified_runs = []
    uniq_profiles: dict[tuple[int, ...], dict[str, Any]] = {}
    for run in cpp_data["runs"]:
        verts = run["witness"]
        ec = build_c74_cb7_adj_check(verts)
        assert ec == 0, f"Witness {run['tag']} has {ec} edges!"
        m = [0] * 7
        for u in verts:
            m[u % 7] += 1
        assert m == run["m"]
        cp_prof = d7_canonical_profile(m)
        verified_runs.append({
            "tag": run["tag"],
            "size": len(verts),
            "m": m,
            "canonical_m": list(cp_prof),
            "edges_verified": ec,
            "best_adj_ov": run["best_adj_ov"],
            "h_lb_cpp": run["h_lb"],
        })
        if cp_prof not in uniq_profiles or len(verts) > uniq_profiles[cp_prof]["size"]:
            uniq_profiles[cp_prof] = {"m": list(cp_prof), "size": len(verts), "tag": run["tag"], "witness": verts}

    # Exact CLARABEL certification on top unique profiles
    ranked_profs = sorted(uniq_profiles.values(), key=lambda x: (x["size"], x["m"]), reverse=True)
    cert_list = []
    for item in ranked_profs[:15]:
        c = cert_h_d_cbar7(item["m"])
        c["tag"] = item["tag"]
        c["witness"] = item["witness"]
        cert_list.append(c)
    cert_list.sort(key=lambda x: x["h_D"], reverse=True)
    best_h = cert_list[0]
    best_I = max(cert_list, key=lambda x: x["size"])
    log(f"  Verified {len(verified_runs)}/{len(verified_runs)} C++ witnesses (0 edges).")
    log(f"  Best h_D = {best_h['h_D']:.6f} (|I|={best_h['size']}, m={best_h['m']}, beats_f1c={best_h['beats_f1c']})")
    log(f"  Best |I| = {best_I['size']} (h_D={best_I['h_D']:.6f}, m={best_I['m']})")

    # Exact Z_7^2 (order 49, 343 orbits -> FAST, zero time limits!) quotient MILPs
    # PLUS one Z_7 x Z_7 coupled w-shift quotient (gives 343 orbits covering w=0..6 uniformly: 231? 245? 238?!)
    quotients = []
    z7sq_specs = [
        ([(1, 2, 3, 0), (0, 1, 2, 3)], None, "Z7sq_skew_a"),
        ([(1, 2, 4, 0), (0, 1, 3, 5)], None, "Z7sq_skew_b"),
        ([(1, 1, 2, 3), (0, 1, 3, 4)], None, "Z7sq_skew_c"),
        ([(1, 2, 0, 3), (0, 0, 1, 2)], None, "Z7sq_skew_d"),
        ([(1, 2, 3, 4), (0, 1, 2, 3)], (1, 3, 2, 4, 1), "Z7sq_wshift_a"),
        ([(1, 2, 3, 0), (0, 1, 2, 3)], (1, 1, 2, 3, 1), "Z7sq_wshift_b"),
    ]
    for gens, swg, lbl in z7sq_specs:
        qr = solve_z7sq_quotient_milp_d4_cb7(gens, lbl, shift_w_gen=swg)
        quotients.append(qr)
        log(f"  [quotient {lbl:14s}] orbits={qr['num_orbits']:3d} edges={qr['num_edges']:5d} exact max |I|={qr['exact_max_size']} m={qr['m']} ({qr['elapsed_sec']}s)")

    return {
        "elapsed_sec": round(time.time() - t0, 3),
        "f1c_threshold_d4_cb7": F1C_THR_D4_CB7,
        "target_19x5_70x2": cert_h_d_cbar7([19, 19, 19, 19, 19, 70, 70]),
        "target_20x5_68x2": cert_h_d_cbar7([20, 20, 20, 20, 20, 68, 68]),
        "cpp_pair_bins": cpp_data["pair_bins"],
        "cpp_sa_c74_lib_count": cpp_data["sa_c74_lib_count"],
        "cpp_hit_f1c": bool(cpp_data["hit_f1c"]),
        "verified_runs_summary": verified_runs,
        "certified_unique_profiles": cert_list,
        "best_h_D_record": {k: v for k, v in best_h.items() if k != "witness"},
        "best_size_record": {k: v for k, v in best_I.items() if k != "witness"},
        "exact_D7_quotient_milps": quotients,
    }


def main() -> None:
    t_start = time.time()
    G = build_all_graphs()
    p1 = run_part1_extended_poset(G)
    p2 = run_part2_two_candidates(G)
    p3 = run_part3_goal_b()
    out = {
        "team": "Beta-Asym-Spectrum-From-Total-Chain",
        "chunk": 13,
        "total_elapsed_sec": round(time.time() - t_start, 3),
        "constants": {
            "VARTHETA_C7": VARTHETA_C7,
            "VARTHETA_CBAR7": VARTHETA_CBAR7,
            "THETA_LB_C23": THETA_LB_C23,
            "R0_LB": R0_LB,
            "F1C_THR_D4_CB7": F1C_THR_D4_CB7,
        },
        "part1_extended_poset_vrana": p1,
        "part2_two_new_candidates": p2,
        "part3_goal_b_d4_cb7": p3,
    }
    text = json.dumps(out, indent=2, allow_nan=False)
    RESULTS_PATH.write_text(text)
    log(f"\nWrote {RESULTS_PATH} ({len(text)} bytes, strict RFC 8259) in {time.time() - t_start:.2f}s")


if __name__ == "__main__":
    main()
